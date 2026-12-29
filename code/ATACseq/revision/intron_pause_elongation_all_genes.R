#!/usr/bin/env Rscript
# =============================================================================
#  INTRONIC "PAUSING-LIKE" ANALYSIS FROM rRNA-DEPLETED RNA-seq
#  WT vs Rai1 KO day-7 iNeurons | linked to ATAC-CONCORDANT and -DISCORDANT genes
# =============================================================================
#
#  WHAT THIS SCRIPT DOES
#  ---------------------
#  Intronic reads in rRNA-depleted RNA-seq report on nascent transcription.
#  For every gene and sample an INTRONIC PAUSING INDEX is computed:
#
#       iPI = (intronic read density in the 5' proximal intronic window)
#             ---------------------------------------------------------
#             (intronic read density in the downstream gene-body introns)
#
#  Differential iPI (KO vs WT) is tested with a DESeq2 condition x region
#  interaction model. Genes are then stratified two ways:
#
#    (1) four groups: Concordant open / Concordant closed /
#                     Discordant open / Discordant closed           (Fig 1-4)
#    (2) pooled:      All more open / All more closed, ignoring
#                     concordance                                   (Fig 5)
#
#  Every group is compared with "Other genes" (no peak in any of the four sets).
#  Concordant vs discordant (same direction) and open vs closed (pooled) are
#  also compared directly.
#
#  GROUP ASSIGNMENT RULES
#  ----------------------
#    Four-group analysis: a gene in more than one of the four peak sets is
#      ambiguous and excluded from group plots and statistics.
#    Pooled analysis: a gene is excluded only if it has BOTH an open and a
#      closed peak. A gene with concordant-open + discordant-open peaks counts
#      as "open".
#    gene_group_assignment.csv records the membership of every gene.
#
#  CAVEATS
#  -------
#  1. iPI is a PROXY. It can also reflect slow early elongation, loss of
#     processivity or splicing kinetics. Validate with Pol II ChIP / PRO-seq.
#  2. Interpret differential iPI within a gene, not absolute iPI between genes.
#  3. The library must be strand-specific.
#  4. Check hits in a genome browser (Fig 3).
#
#  HOW TO RUN
#  ----------
#  1. Check the CONFIG section, especially the CONCORDANT BED paths.
#  2. From the repo root:
#       Rscript code/ATACseq/revision/intron_pause_elongation_concordant_discordant.R
#     (on a compute node, or through a copy of your sbatch file)
#
#  INPUT FILES
#  -----------
#  (a) SAMPLE_SHEET csv with columns: sample, condition, bam, rsem (rsem optional)
#  (b) GTF_FILE: the same Ensembl 109 GTF used for STAR/RSEM
#  (c) Four peak BEDs: concordant and discordant, open and closed
#  (d) Optional BLACKLIST_BED
# =============================================================================

pkgs <- c("GenomicRanges", "GenomicAlignments", "Rsamtools", "rtracklayer",
          "GenomeInfoDb", "IRanges", "S4Vectors", "DESeq2", "tximport")
missing_pkgs <- pkgs[!(pkgs %in% installed.packages()[, "Package"])]
if (length(missing_pkgs) > 0) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install(missing_pkgs, update = FALSE, ask = FALSE)
}
if (!requireNamespace("BRGenomics", quietly = TRUE)) {
  if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
  remotes::install_github("mdeber/BRGenomics", upgrade = "never")
}

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomicAlignments)
  library(Rsamtools)
  library(rtracklayer)
  library(BRGenomics)
  library(DESeq2)
  library(ggplot2)
  library(patchwork)
})
has_ggrepel <- requireNamespace("ggrepel", quietly = TRUE)
set.seed(1)

# =============================================================================
# 1. CONFIG
# =============================================================================

## ---- Input files (relative to the repo root) --------------------------------
SAMPLE_SHEET <- "data/ATACseq/intronic_pausing/samples.csv"
GTF_FILE     <- "/nfs/turbo/umms-siwase/GENOME/HG38/Homo_sapiens.GRCh38.109.gtf.gz"

DISC_DIR <- "results/ATACseq/RNA_correlation/motifs_discordant"
CONC_DIR <- "results/ATACseq/RNA_correlation/motifs"   
PEAK_BEDS <- c(
  conc_open   = file.path(CONC_DIR, "concordant_up_peaks.bed"),   
  conc_closed = file.path(CONC_DIR, "concordant_down_peaks.bed"),
  disc_open   = file.path(DISC_DIR, "discordant_open_peaks.bed"),
  disc_closed = file.path(DISC_DIR, "discordant_closed_peaks.bed"))

BLACKLIST_BED <- NULL
OUT_DIR   <- "results/ATACseq/RNA_correlation/intronic_pausing_all_genes"
# Reuses the reads already extracted by the discordant-only script. Delete the
# cache if BAMs, GTF, biotypes, intron trimming, MAPQ or strandedness change.
CACHE_DIR <- "results/ATACseq/RNA_correlation/intronic_pausing_all_genes/cache"

## ---- Labels -------------------------------------------------------------
CONTROL_LABEL   <- "WT"
TREATMENT_LABEL <- "KO"
GROUP_OTHER <- "Other genes"
SET_LABELS <- c(conc_open   = "Concordant: more open",
                conc_closed = "Concordant: more closed",
                disc_open   = "Discordant: more open",
                disc_closed = "Discordant: more closed")
POOL_OPEN   <- "All: more open"
POOL_CLOSED <- "All: more closed"

## ---- Library / alignment ------------------------------------------------
PAIRED_END           <- TRUE
LIBRARY_STRANDEDNESS <- "reverse"
MIN_MAPQ             <- 255

## ---- Genes / introns ----------------------------------------------------
GENE_BIOTYPES       <- c("protein_coding", "lncRNA")
INTRON_END_TRIM_BP  <- 25
MIN_INTRON_PIECE_BP <- 100
MIN_TOTAL_INTRON_BP <- 700

## ---- iPI windows (intron space) -----------------------------------------
PROX_WINDOW_BP <- 1000
BODY_START_BP  <- 1000
BODY_END_BP    <- 30000
PSEUDOCOUNT    <- 0.5

## ---- Filters ------------------------------------------------------------
MIN_PROX_COUNT_TOTAL <- 5
MIN_BODY_COUNT_TOTAL <- 5
PADJ_CUTOFF          <- 0.1

## ---- Peak -> gene -------------------------------------------------------
PEAK_MAX_DIST    <- 10000
PEAK_GENE_COLUMN <- NULL    # NULL = nearest TSS, or "gene_id" / "gene_name" if BED column 4 holds them

## ---- Profiles / tracks --------------------------------------------------
ABS_BIN_BP    <- 500
ABS_MAX_BP    <- 30000
REL_NBINS     <- 60
MIN_READS_REL <- 5
GENES_TO_PLOT <- c("BDNF", "RAI1", "ZNF726", "RELN")
N_AUTO_GENES_PER_GROUP <- 3
TRACK_BIN_BP        <- 250
MIN_BIN_INTRON_FRAC <- 0.4

## ---- Compute ------------------------------------------------------------
N_CORES     <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))
REUSE_CACHE <- FALSE

## ---- Colours ------------------------------------------------------------
COND_COLS  <- setNames(c("#4D4D4D", "#C0392B"), c(CONTROL_LABEL, TREATMENT_LABEL))
GROUP_COLS <- setNames(c("grey70", "#CC79A7", "#009E73", "#E69F00", "#0072B2"),
                       c(GROUP_OTHER, SET_LABELS))
POOL_COLS  <- setNames(c("grey70", "#D55E00", "#56B4E9"),
                       c(GROUP_OTHER, POOL_OPEN, POOL_CLOSED))

# =============================================================================
# 2. HELPER FUNCTIONS
# =============================================================================
msg <- function(...) message(format(Sys.time(), "[%H:%M:%S] "), ...)

# Fail within seconds (not after the GTF import) if an input is missing
needed <- c(SAMPLE_SHEET, GTF_FILE, PEAK_BEDS, BLACKLIST_BED)
if (any(!file.exists(needed)))
  stop("Input file(s) not found:\n  ", paste(needed[!file.exists(needed)], collapse = "\n  "))
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(CACHE_DIR, recursive = TRUE, showWarnings = FALSE)

# Remove 'mask' from stranded ranges x while keeping x$gene_id on each piece
subtract_keep_ids <- function(x, mask) {
  x0  <- granges(x)
  res <- GenomicRanges::setdiff(x0, mask)
  ov  <- findOverlaps(res, x0)
  qs <- S4Vectors::queryHits(ov); ss <- S4Vectors::subjectHits(ov)
  st <- pmax(start(res)[qs], start(x0)[ss])
  en <- pmin(end(res)[qs],   end(x0)[ss])
  ok <- st <= en
  GRanges(seqnames(x0)[ss][ok], IRanges(st[ok], en[ok]),
          strand = strand(x0)[ss][ok], gene_id = x$gene_id[ss][ok])
}

# "Pure intron" annotation: inside exactly one gene, not covered by any exon
build_intron_space <- function(gtf_file, biotypes, trim_bp, min_piece_bp,
                               min_total_bp, blacklist_file = NULL) {
  msg("Importing GTF (this takes a minute) ...")
  gtf <- rtracklayer::import(gtf_file)
  gtf <- GenomeInfoDb::keepStandardChromosomes(gtf, pruning.mode = "coarse")
  all_genes <- gtf[gtf$type == "gene"]
  all_exons <- gtf[gtf$type == "exon"]
  if (!"gene_name" %in% names(mcols(all_genes))) all_genes$gene_name <- NA_character_
  gene_name <- ifelse(is.na(all_genes$gene_name), all_genes$gene_id, all_genes$gene_name)

  sel <- all_genes$gene_biotype %in% biotypes
  gene_tbl <- data.table(
    gene_id = all_genes$gene_id[sel], gene_name = gene_name[sel],
    biotype = all_genes$gene_biotype[sel],
    chr = as.character(seqnames(all_genes))[sel],
    start = start(all_genes)[sel], end = end(all_genes)[sel],
    strand = as.character(strand(all_genes))[sel])
  gene_tbl[, tss := ifelse(strand == "+", start, end)]

  g0 <- granges(all_genes); g0$gene_id <- all_genes$gene_id
  d  <- GenomicRanges::disjoin(granges(g0))
  d  <- d[countOverlaps(d, g0) == 1]
  ov <- findOverlaps(d, g0); ov <- ov[order(S4Vectors::queryHits(ov))]
  d$gene_id <- g0$gene_id[S4Vectors::subjectHits(ov)]
  d  <- d[d$gene_id %in% gene_tbl$gene_id]

  exon_mask <- GenomicRanges::reduce(granges(all_exons))
  pieces <- subtract_keep_ids(d, exon_mask)

  if (!is.null(blacklist_file)) {
    bl <- rtracklayer::import(blacklist_file)
    suppressWarnings(try(GenomeInfoDb::seqlevelsStyle(bl) <- GenomeInfoDb::seqlevelsStyle(pieces)[1], silent = TRUE))
    bl <- granges(bl)
    bl2 <- c(`strand<-`(bl, value = "+"), `strand<-`(bl, value = "-"))
    pieces <- subtract_keep_ids(pieces, bl2)
  }

  pieces <- pieces[width(pieces) >= 2 * trim_bp + min_piece_bp]
  start(pieces) <- start(pieces) + trim_bp
  end(pieces)   <- end(pieces)   - trim_bp

  itbl <- data.table(gene_id = pieces$gene_id, chr = as.character(seqnames(pieces)),
                     start = start(pieces), end = end(pieces),
                     strand = as.character(strand(pieces)), width = width(pieces))
  itbl[, ord := ifelse(strand == "+", start, -end)]
  setorder(itbl, gene_id, ord)
  itbl[, cum_start := cumsum(width) - width, by = gene_id]
  itbl[, L := sum(width), by = gene_id]
  itbl <- itbl[L >= min_total_bp]
  gene_tbl <- gene_tbl[gene_id %in% itbl$gene_id]

  pieces_gr <- GRanges(itbl$chr, IRanges(itbl$start, itbl$end), strand = itbl$strand,
                       gene_id = itbl$gene_id, cum_start = itbl$cum_start)
  ex <- granges(all_exons); ex$gene_id <- all_exons$gene_id
  all_sel <- all_genes[sel]
  tss_gr <- GRanges(seqnames(all_sel),
                    IRanges(ifelse(strand(all_sel) == "+", start(all_sel), end(all_sel)), width = 1),
                    strand = strand(all_sel))
  tss_gr$gene_id <- all_sel$gene_id
  list(itbl = itbl, pieces_gr = pieces_gr, gene_tbl = gene_tbl,
       exons = ex[ex$gene_id %in% gene_tbl$gene_id], tss_gr = tss_gr)
}

# Intron-space window [a, b) per gene -> genomic ranges
make_window_gr <- function(itbl, a_by_gene, b_by_gene) {
  a  <- a_by_gene[itbl$gene_id]; b <- b_by_gene[itbl$gene_id]
  lo <- pmax(itbl$cum_start, a); hi <- pmin(itbl$cum_start + itbl$width, b)
  ok <- which(lo < hi)
  d <- itbl[ok]; lo <- lo[ok]; hi <- hi[ok]
  plus <- d$strand == "+"
  gs <- ifelse(plus, d$start + (lo - d$cum_start), d$end - (hi - d$cum_start) + 1L)
  ge <- ifelse(plus, d$start + (hi - d$cum_start) - 1L, d$end - (lo - d$cum_start))
  GRanges(d$chr, IRanges(as.integer(gs), as.integer(ge)), strand = d$strand, gene_id = d$gene_id)
}

# Midpoints of unspliced fragments lying fully within pure introns
import_intronic_midpoints <- function(bam, introns_gr, paired, strandedness, min_mapq, ncores) {
  bf   <- BamFile(bam)
  si   <- GenomeInfoDb::seqinfo(bf)
  chrs <- intersect(GenomeInfoDb::seqlevelsInUse(introns_gr), GenomeInfoDb::seqlevels(si))
  if (length(chrs) == 0) stop("No overlapping chromosome names between BAM and GTF: ", bam)
  chr_len <- GenomeInfoDb::seqlengths(si)
  flag <- scanBamFlag(isUnmappedQuery = FALSE, isSecondaryAlignment = FALSE,
                      isNotPassingQualityControls = FALSE, isSupplementaryAlignment = FALSE,
                      isPaired = if (paired) TRUE else NA,
                      isProperPair = if (paired) TRUE else NA)
  per_chr <- function(chr) {
    param <- ScanBamParam(flag = flag, mapqFilter = min_mapq,
                          which = GRanges(chr, IRanges(1, chr_len[[chr]])))
    if (paired) {
      al <- readGAlignmentPairs(bam, param = param, strandMode = 1L)
      if (length(al) == 0) return(GRanges())
      al   <- al[njunc(al) == 0]
      frag <- granges(al, use.mcols = FALSE, on.discordant.seqnames = "drop")
    } else {
      al <- readGAlignments(bam, param = param)
      if (length(al) == 0) return(GRanges())
      al   <- al[njunc(al) == 0]
      frag <- granges(al, use.mcols = FALSE)
    }
    if (strandedness == "reverse") frag <- BiocGenerics::invertStrand(frag)
    frag <- frag[overlapsAny(frag, introns_gr, type = "within")]
    resize(frag, 1, fix = "center")
  }
  res <- parallel::mclapply(chrs, per_chr, mc.cores = ncores)
  mid <- do.call(c, unname(res))
  dt <- data.table(seqnames = as.character(seqnames(mid)), pos = start(mid),
                   strand = as.character(strand(mid)))[, .(score = .N), by = .(seqnames, pos, strand)]
  out <- GRanges(dt$seqnames, IRanges(dt$pos, width = 1L), strand = dt$strand,
                 score = dt$score, seqinfo = seqinfo(mid))
  sort(out)
}

count_by_gene <- function(reads, win_gr, genes, ncores) {
  cnt <- BRGenomics::getCountsByRegions(reads, win_gr, ncores = ncores)
  out <- tapply(cnt, factor(win_gr$gene_id, levels = genes), sum)
  out[is.na(out)] <- 0
  as.numeric(out)
}
len_by_gene <- function(win_gr, genes) {
  out <- tapply(width(win_gr), factor(win_gr$gene_id, levels = genes), sum)
  out[is.na(out)] <- 0
  as.numeric(out)
}

read_peaks <- function(f) {
  ln <- readLines(f); ln <- ln[!grepl("^(track|browser|#)", ln) & nzchar(ln)]
  x  <- fread(text = ln, header = FALSE, sep = "\t", fill = TRUE)
  gr <- GRanges(x$V1, IRanges(x$V2 + 1L, x$V3))
  if (ncol(x) >= 4) gr$name <- as.character(x$V4)
  suppressWarnings(try(GenomeInfoDb::seqlevelsStyle(gr) <- "NCBI", silent = TRUE))
  gr
}
peaks_to_genes <- function(peaks, tss_gr, gene_tbl, max_dist, gene_col = NULL) {
  if (!is.null(gene_col)) {
    key <- if (gene_col == "gene_id") gene_tbl$gene_id else gene_tbl$gene_name
    return(unique(gene_tbl$gene_id[key %in% peaks$name]))
  }
  h <- distanceToNearest(peaks, tss_gr, ignore.strand = TRUE)
  h <- h[mcols(h)$distance <= max_dist]
  unique(tss_gr$gene_id[S4Vectors::subjectHits(h)])
}

bin_sample_reads <- function(reads, pieces_gr, genes_keep, Lg) {
  ov <- findOverlaps(reads, pieces_gr)
  q <- S4Vectors::queryHits(ov); s <- S4Vectors::subjectHits(ov)
  gid  <- pieces_gr$gene_id[s]
  keep <- gid %in% genes_keep
  q <- q[keep]; s <- s[keep]; gid <- gid[keep]
  pos  <- start(reads)[q]
  plus <- as.character(strand(pieces_gr))[s] == "+"
  off  <- ifelse(plus, pos - start(pieces_gr)[s], end(pieces_gr)[s] - pos)
  dt <- data.table(gene_id = gid, coord = pieces_gr$cum_start[s] + off, n = reads$score[q])
  dt[, L := Lg[gene_id]]
  list(
    abs = dt[coord < ABS_MAX_BP, .(n = sum(n)), by = .(gene_id, bin = as.integer(coord %/% ABS_BIN_BP))],
    rel = dt[, .(n = sum(n)), by = .(gene_id, bin = pmin(as.integer(floor(coord / L * REL_NBINS)), REL_NBINS - 1L))])
}

theme_pub <- function() theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"))

# Test group g against group ref (delta iPI shift and fraction significant)
compare_groups <- function(df, g, ref) {
  x <- df[group == g]; y <- df[group == ref]
  up <- function(d) sum(d$padj < PADJ_CUTOFF & d$delta_log2_iPI > 0, na.rm = TRUE)
  dn <- function(d) sum(d$padj < PADJ_CUTOFF & d$delta_log2_iPI < 0, na.rm = TRUE)
  ok <- nrow(x) > 0 && nrow(y) > 0
  fish <- function(f) if (ok) fisher.test(matrix(c(f(x), nrow(x) - f(x), f(y), nrow(y) - f(y)), 2))$p.value else NA_real_
  data.table(group = g, reference = ref, n = nrow(x), n_reference = nrow(y),
             median_delta = median(x$delta_log2_iPI), median_delta_reference = median(y$delta_log2_iPI),
             wilcox_p = if (ok) wilcox.test(x$delta_log2_iPI, y$delta_log2_iPI)$p.value else NA_real_,
             n_up = up(x), n_down = dn(x), fisher_p_up = fish(up), fisher_p_down = fish(dn))
}

# =============================================================================
# 3. SAMPLE SHEET + ANNOTATION
# =============================================================================
ss <- fread(SAMPLE_SHEET)
stopifnot(all(c("sample", "condition", "bam") %in% names(ss)))
stopifnot(all(ss$condition %in% c(CONTROL_LABEL, TREATMENT_LABEL)))
ss[, condition := factor(condition, levels = c(CONTROL_LABEL, TREATMENT_LABEL))]
samples <- ss$sample
if (min(table(ss$condition)) < 2)
  warning("Fewer than 2 replicates in a condition: DESeq2 differential testing will not be valid.")

msg("Building intron annotation ...")
ann <- build_intron_space(GTF_FILE, GENE_BIOTYPES, INTRON_END_TRIM_BP, MIN_INTRON_PIECE_BP,
                          MIN_TOTAL_INTRON_BP, BLACKLIST_BED)
itbl <- ann$itbl; pieces_gr <- ann$pieces_gr; gene_tbl <- ann$gene_tbl
genes <- gene_tbl$gene_id
Lg <- unique(itbl[, .(gene_id, L)]); Lg <- setNames(Lg$L, Lg$gene_id)
msg(length(genes), " genes with >= ", MIN_TOTAL_INTRON_BP, " bp of pure intron")

zero    <- setNames(rep(0, length(genes)), genes)
prox_gr <- make_window_gr(itbl, zero, zero + PROX_WINDOW_BP)
body_gr <- make_window_gr(itbl, zero + BODY_START_BP, pmin(Lg[genes], BODY_END_BP))
prox_len <- len_by_gene(prox_gr, genes); body_len <- len_by_gene(body_gr, genes)

# =============================================================================
# 4. EXTRACT INTRONIC READS AND COUNT
# =============================================================================
reads_list <- list()
for (i in seq_len(nrow(ss))) {
  s <- ss$sample[i]; cache <- file.path(CACHE_DIR, paste0(s, "_intronic_midpoints.rds"))
  if (REUSE_CACHE && file.exists(cache)) { reads_list[[s]] <- readRDS(cache); next }
  msg("Reading ", s, " ...")
  r <- import_intronic_midpoints(ss$bam[i], pieces_gr, PAIRED_END, LIBRARY_STRANDEDNESS, MIN_MAPQ, N_CORES)
  saveRDS(r, cache); reads_list[[s]] <- r
}

msg("Counting reads in windows ...")
prox_mat <- sapply(reads_list, count_by_gene, win_gr = prox_gr, genes = genes, ncores = N_CORES)
body_mat <- sapply(reads_list, count_by_gene, win_gr = body_gr, genes = genes, ncores = N_CORES)
tot_mat  <- sapply(reads_list, count_by_gene, win_gr = pieces_gr, genes = genes, ncores = N_CORES)
rownames(prox_mat) <- rownames(body_mat) <- rownames(tot_mat) <- genes

keep <- rowSums(prox_mat) >= MIN_PROX_COUNT_TOTAL & rowSums(body_mat) >= MIN_BODY_COUNT_TOTAL &
  prox_len > 0 & body_len > 0
genes_pass <- genes[keep]
msg(length(genes_pass), " genes pass count filters")
lib_M <- colSums(tot_mat[genes_pass, , drop = FALSE]) / 1e6

# =============================================================================
# 5. ATAC GROUPS (four-way and pooled)
# =============================================================================
peak_genes <- lapply(PEAK_BEDS, function(f)
  peaks_to_genes(read_peaks(f), ann$tss_gr, gene_tbl, PEAK_MAX_DIST, PEAK_GENE_COLUMN))
member <- sapply(peak_genes, function(x) genes %in% x)   # genes x 4 logical matrix
rownames(member) <- genes

# Four groups: exactly one set, otherwise ambiguous (NA)
n_sets <- rowSums(member)
gene_group <- setNames(rep(GROUP_OTHER, length(genes)), genes)
for (k in names(SET_LABELS)) gene_group[member[, k] & n_sets == 1] <- SET_LABELS[[k]]
gene_group[n_sets > 1] <- NA
group_levels <- c(GROUP_OTHER, unname(SET_LABELS))

# Pooled: ambiguous only if both directions are present
is_open   <- member[, "conc_open"]   | member[, "disc_open"]
is_closed <- member[, "conc_closed"] | member[, "disc_closed"]
pool_group <- setNames(rep(GROUP_OTHER, length(genes)), genes)
pool_group[is_open & !is_closed] <- POOL_OPEN
pool_group[is_closed & !is_open] <- POOL_CLOSED
pool_group[is_open & is_closed]  <- NA
pool_levels <- c(GROUP_OTHER, POOL_OPEN, POOL_CLOSED)

fwrite(data.table(gene_id = genes, gene_name = gene_tbl$gene_name, as.data.table(member),
                  group = gene_group, pooled_group = pool_group, passes_filter = keep),
       file.path(OUT_DIR, "gene_group_assignment.csv"))
report <- function(label, g) msg(label, ": ", paste(names(table(g, useNA = "ifany")),
                                 table(g, useNA = "ifany"), collapse = " | "), "  (NA = ambiguous)")
report("Four groups", gene_group[genes_pass])
report("Pooled", pool_group[genes_pass])

# =============================================================================
# 6. PER-SAMPLE iPI
# =============================================================================
pi_mat <- ((prox_mat + PSEUDOCOUNT) / prox_len) / ((body_mat + PSEUDOCOUNT) / body_len)
pi_mat <- pi_mat[genes_pass, , drop = FALSE]
cond   <- ss$condition
mean_log2pi <- function(cc) rowMeans(log2(pi_mat[, cond == cc, drop = FALSE]))
pi_ctrl <- mean_log2pi(CONTROL_LABEL); pi_trt <- mean_log2pi(TREATMENT_LABEL)

# =============================================================================
# 7. DIFFERENTIAL iPI (DESeq2 interaction) AND GROUP STATISTICS
# =============================================================================
n <- length(samples)
cm <- cbind(prox_mat[genes_pass, , drop = FALSE], body_mat[genes_pass, , drop = FALSE])
cd <- data.frame(sample = rep(samples, 2),
                 condition = factor(rep(as.character(cond), 2), levels = c(CONTROL_LABEL, TREATMENT_LABEL)),
                 region = factor(rep(c("prox", "body"), each = n), levels = c("body", "prox")))
colnames(cm) <- rownames(cd) <- paste(cd$sample, cd$region, sep = "__")
dds <- DESeqDataSetFromMatrix(round(cm), cd, design = ~ condition + region + condition:region)
sf  <- estimateSizeFactorsForMatrix(body_mat[genes_pass, , drop = FALSE])
sizeFactors(dds) <- rep(sf, 2)
dds <- tryCatch(DESeq(dds, quiet = TRUE),
                error = function(e) DESeq(dds, quiet = TRUE, fitType = "local"))
coef_name <- paste0("condition", TREATMENT_LABEL, ".regionprox")
stopifnot(coef_name %in% resultsNames(dds))
res <- as.data.frame(results(dds, name = coef_name))

res_tbl <- data.table(gene_id = rownames(res), res)
setnames(res_tbl, "log2FoldChange", "delta_log2_iPI")
res_tbl[, `:=`(gene_name = gene_tbl$gene_name[match(gene_id, gene_tbl$gene_id)],
               group = gene_group[gene_id], pooled_group = pool_group[gene_id],
               mean_log2_iPI_ctrl = pi_ctrl[gene_id], mean_log2_iPI_trt = pi_trt[gene_id],
               intron_len_bp = Lg[gene_id])]
setorder(res_tbl, pvalue)
fwrite(res_tbl, file.path(OUT_DIR, "differential_intronic_pausing_index.csv"))
fwrite(data.table(gene_id = genes_pass, as.data.table(pi_mat)), file.path(OUT_DIR, "iPI_per_sample.csv"))

# One plotting table per grouping; 'group' holds the grouping in use
make_plot_df <- function(column, levels) {
  d <- copy(res_tbl)
  d[, group := d[[column]]]
  d <- d[!is.na(group) & !is.na(delta_log2_iPI)]
  d[, group := factor(group, levels = levels)]
  d[, sig := "ns"]
  d[which(padj < PADJ_CUTOFF & delta_log2_iPI > 0), sig := "up"]
  d[which(padj < PADJ_CUTOFF & delta_log2_iPI < 0), sig := "down"]
  d
}
plot_df <- make_plot_df("group", group_levels)
pool_df <- make_plot_df("pooled_group", pool_levels)

stats4 <- rbindlist(c(
  lapply(unname(SET_LABELS), function(g) compare_groups(plot_df, g, GROUP_OTHER)),
  list(compare_groups(plot_df, SET_LABELS[["conc_open"]],   SET_LABELS[["disc_open"]]),
       compare_groups(plot_df, SET_LABELS[["conc_closed"]], SET_LABELS[["disc_closed"]]))))
stats_pool <- rbindlist(list(compare_groups(pool_df, POOL_OPEN,   GROUP_OTHER),
                             compare_groups(pool_df, POOL_CLOSED, GROUP_OTHER),
                             compare_groups(pool_df, POOL_OPEN,   POOL_CLOSED)))
stats4[, wilcox_padj_BH := p.adjust(wilcox_p, "BH")]
stats_pool[, wilcox_padj_BH := p.adjust(wilcox_p, "BH")]
print(stats4); print(stats_pool)
fwrite(stats4, file.path(OUT_DIR, "group_statistics.csv"))
fwrite(stats_pool, file.path(OUT_DIR, "group_statistics_open_vs_closed.csv"))

# =============================================================================
# 8. METAPROFILES
# =============================================================================
msg("Building metaprofiles ...")
binned <- lapply(reads_list, bin_sample_reads, pieces_gr = pieces_gr, genes_keep = genes_pass, Lg = Lg)

# Scaled per-gene profiles are independent of the grouping, so compute once
rel_base <- rbindlist(lapply(samples, function(s) {
  grid <- CJ(gene_id = genes_pass, bin = 0:(REL_NBINS - 1))
  grid <- merge(grid, binned[[s]]$rel, by = c("gene_id", "bin"), all.x = TRUE); grid[is.na(n), n := 0]
  grid[, tot := sum(n), by = gene_id]
  grid[, `:=`(frac = ifelse(tot > 0, n / tot * REL_NBINS, NA_real_), sample = s)]
}))
ok_genes <- rel_base[, .(ok = all(tot >= MIN_READS_REL)), by = gene_id][ok == TRUE, gene_id]
rel_base <- rel_base[gene_id %in% ok_genes]

summ <- function(dt, y, by) dt[, .(mean = mean(get(y), na.rm = TRUE), lo = min(get(y), na.rm = TRUE),
                                   hi = max(get(y), na.rm = TRUE)), by = by]

make_profiles <- function(grouping, levels) {
  in_group <- lapply(levels, function(g) intersect(genes_pass, names(grouping)[which(grouping == g)]))
  names(in_group) <- levels
  lab <- setNames(sprintf("%s (n=%d)", levels, lengths(in_group)), levels)

  nb_abs <- ABS_MAX_BP %/% ABS_BIN_BP
  cov_bp <- lapply(in_group, function(gg) vapply(0:(nb_abs - 1), function(k)
    sum(pmax(0, pmin(Lg[gg], (k + 1) * ABS_BIN_BP) - k * ABS_BIN_BP)), numeric(1)))
  prof_abs <- rbindlist(lapply(samples, function(s) rbindlist(lapply(levels, function(g) {
    x <- binned[[s]]$abs[gene_id %in% in_group[[g]], .(n = sum(n)), by = bin]
    full <- merge(data.table(bin = 0:(nb_abs - 1)), x, by = "bin", all.x = TRUE); full[is.na(n), n := 0]
    full[, `:=`(dens = ifelse(cov_bp[[g]] > 0, n / cov_bp[[g]] * 1e3 / lib_M[s], NA_real_),
                sample = s, group = lab[[g]], x = (bin + 0.5) * ABS_BIN_BP / 1e3)]
  }))))
  prof_abs[, condition := as.character(ss$condition[match(sample, ss$sample)])]

  rel <- copy(rel_base)
  rel[, group := grouping[gene_id]]
  rel <- rel[!is.na(group)]
  rel_n <- rel[, .(n = uniqueN(gene_id)), by = group]
  prof_rel <- rel[, .(frac = mean(frac, na.rm = TRUE), ngenes = uniqueN(gene_id)), by = .(sample, group, bin)]
  prof_rel[, `:=`(condition = as.character(ss$condition[match(sample, ss$sample)]),
                  x = (bin + 0.5) / REL_NBINS * 100)]
  prof_rel[, group_lab := sprintf("%s (n=%d)", group, rel_n$n[match(group, rel_n$group)])]
  prof_rel[, group_lab := factor(group_lab, levels = unique(group_lab[order(match(group, levels))]))]

  sm_abs <- summ(prof_abs, "dens", c("group", "condition", "x"))
  sm_abs[, group := factor(group, levels = unname(lab))]
  list(abs = prof_abs, rel = prof_rel, sm_abs = sm_abs,
       sm_rel = summ(prof_rel, "frac", c("group_lab", "condition", "x")))
}
prof4     <- make_profiles(gene_group, group_levels)
prof_pool <- make_profiles(pool_group, pool_levels)
fwrite(prof4$abs, file.path(OUT_DIR, "metaprofile_absolute.csv"))
fwrite(prof4$rel, file.path(OUT_DIR, "metaprofile_scaled.csv"))
fwrite(prof_pool$abs, file.path(OUT_DIR, "metaprofile_absolute_open_vs_closed.csv"))
fwrite(prof_pool$rel, file.path(OUT_DIR, "metaprofile_scaled_open_vs_closed.csv"))

# =============================================================================
# 9. NASCENT (intronic) vs MATURE (exonic, RSEM) CHANGE
# =============================================================================
nasc_tbl <- NULL
rsem_files <- if ("rsem" %in% names(ss)) as.character(ss$rsem) else character(0)
rsem_ok <- length(rsem_files) > 0 && all(!is.na(rsem_files) & nzchar(rsem_files) & file.exists(rsem_files))
if (!rsem_ok) msg("No RSEM files in sample sheet: skipping intronic vs exonic comparison (Fig 4).")
if (rsem_ok) {
  msg("DESeq2 on RSEM (exonic) and intronic counts ...")
  tm <- round(tot_mat[genes_pass, , drop = FALSE])
  ddi <- DESeqDataSetFromMatrix(tm, data.frame(condition = cond, row.names = samples), ~ condition)
  ddi <- ddi[rowSums(counts(ddi)) >= 30, ]; ddi <- DESeq(ddi, quiet = TRUE)
  ri <- as.data.table(as.data.frame(results(ddi, contrast = c("condition", TREATMENT_LABEL, CONTROL_LABEL))), keep.rownames = "gene_id")
  files <- setNames(rsem_files, samples)
  txi <- tximport::tximport(files, type = "rsem", txIn = FALSE, txOut = FALSE)
  txi$length[txi$length == 0] <- 1
  dde <- DESeqDataSetFromTximport(txi, data.frame(condition = cond, row.names = samples), ~ condition)
  dde <- dde[rowSums(counts(dde)) >= 30, ]; dde <- DESeq(dde, quiet = TRUE)
  re <- as.data.table(as.data.frame(results(dde, contrast = c("condition", TREATMENT_LABEL, CONTROL_LABEL))), keep.rownames = "gene_id")
  nasc_tbl <- merge(ri[, .(gene_id, intronic_log2FC = log2FoldChange, intronic_padj = padj)],
                    re[, .(gene_id, exonic_log2FC = log2FoldChange, exonic_padj = padj)], by = "gene_id")
  nasc_tbl <- merge(nasc_tbl, res_tbl[, .(gene_id, gene_name, group, pooled_group, delta_log2_iPI, padj)], by = "gene_id")
  fwrite(nasc_tbl, file.path(OUT_DIR, "intronic_vs_exonic_log2FC.csv"))
}

# =============================================================================
# 10. FIGURES
# =============================================================================
msg("Plotting ...")
lab_up   <- paste("Higher iPI in", TREATMENT_LABEL)
lab_down <- paste("Lower iPI in",  TREATMENT_LABEL)
xlab_d   <- sprintf("delta log2 iPI (%s vs %s)", TREATMENT_LABEL, CONTROL_LABEL)
ylim_b   <- quantile(res_tbl$delta_log2_iPI, c(0.01, 0.99), na.rm = TRUE)
save_fig <- function(fig, name, w, h) {
  ggsave(file.path(OUT_DIR, paste0(name, ".pdf")), fig, width = w, height = h)
  ggsave(file.path(OUT_DIR, paste0(name, ".png")), fig, width = w, height = h, dpi = 300)
}
wrap_lab <- function(x) sub(": ", ":\n", x)

# Volcano, violin, per-gene scatter and fraction significant for one grouping
differential_panels <- function(df, stats, cols) {
  levels <- levels(df$group)
  vs_other <- stats[reference == GROUP_OTHER]

  pA <- ggplot(df, aes(delta_log2_iPI, -log10(padj))) +
    geom_point(data = df[group == GROUP_OTHER], aes(colour = sig), size = 0.7, alpha = 0.5) +
    geom_point(data = df[group != GROUP_OTHER], aes(fill = group), shape = 21, size = 1.8, colour = "black", stroke = 0.3) +
    scale_colour_manual(values = c(up = "#C0392B", down = "#2E86C1", ns = "grey80"),
                        labels = c(up = lab_up, down = lab_down, ns = "n.s."), name = NULL) +
    scale_fill_manual(values = cols[-1], name = "ATAC group") +
    geom_hline(yintercept = -log10(PADJ_CUTOFF), linetype = 2, colour = "grey50") +
    geom_vline(xintercept = 0, colour = "grey50") +
    labs(x = xlab_d, y = "-log10 adj. p", title = "Differential intronic pausing index") + theme_pub()
  lab_genes <- df[group != GROUP_OTHER & padj < PADJ_CUTOFF][order(padj)][, head(.SD, 5), by = group]
  if (has_ggrepel && nrow(lab_genes))
    pA <- pA + ggrepel::geom_text_repel(data = lab_genes, aes(label = gene_name), size = 2.8,
                                        max.overlaps = 30, min.segment.length = 0)

  ann_b <- data.table(group = factor(vs_other$group, levels = levels),
                      label = sprintf("p=%s\nmedian=%.2f", signif(vs_other$wilcox_p, 2), vs_other$median_delta))
  n_by <- table(df$group)
  pB <- ggplot(df, aes(group, delta_log2_iPI, fill = group)) +
    geom_violin(scale = "width", alpha = 0.6, colour = NA) +
    geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white") +
    geom_hline(yintercept = 0, linetype = 2) +
    geom_text(data = ann_b, aes(y = ylim_b[2], label = label), size = 2.8, vjust = 1) +
    scale_fill_manual(values = cols, guide = "none") + coord_cartesian(ylim = ylim_b) +
    scale_x_discrete(labels = function(x) sprintf("%s\n(n=%d)", wrap_lab(x), as.integer(n_by[x]))) +
    labs(x = NULL, y = xlab_d, title = "By ATAC group (p: Wilcoxon vs other genes)") + theme_pub()

  pC <- ggplot(df[order(group != GROUP_OTHER)],
               aes(mean_log2_iPI_ctrl, mean_log2_iPI_trt, colour = group, alpha = group != GROUP_OTHER)) +
    geom_point(size = 0.9) + geom_abline(linetype = 2) +
    scale_alpha_manual(values = c(`FALSE` = 0.3, `TRUE` = 0.9), guide = "none") +
    scale_colour_manual(values = cols, name = NULL) +
    labs(x = paste("mean log2 iPI,", CONTROL_LABEL), y = paste("mean log2 iPI,", TREATMENT_LABEL),
         title = "Per-gene iPI") + theme_pub()

  frac_df <- df[, .(up = mean(sig == "up"), down = mean(sig == "down")), by = group]
  frac_df <- melt(frac_df, id.vars = "group", variable.name = "dir", value.name = "frac")
  frac_df[, p := ifelse(dir == "up",
                        vs_other$fisher_p_up[match(group, vs_other$group)],
                        vs_other$fisher_p_down[match(group, vs_other$group)])]
  frac_df[, frac := ifelse(dir == "down", -frac, frac)]
  pD <- ggplot(frac_df, aes(group, frac, fill = dir)) + geom_col(width = 0.6) + geom_hline(yintercept = 0) +
    geom_text(data = frac_df[!is.na(p)], aes(label = paste0("p=", signif(p, 2)),
              vjust = ifelse(dir == "up", -0.4, 1.3)), size = 2.6) +
    scale_fill_manual(values = c(up = "#C0392B", down = "#2E86C1"),
                      labels = c(up = lab_up, down = lab_down), name = NULL) +
    scale_x_discrete(labels = wrap_lab) +
    scale_y_continuous(labels = function(x) scales::percent(abs(x)), expand = expansion(mult = 0.12)) +
    labs(x = NULL, y = sprintf("%% genes (padj < %s)", PADJ_CUTOFF), title = "Significant changes per group",
         subtitle = "p: Fisher vs other genes") + theme_pub()
  list(volcano = pA, violin = pB, scatter = pC, fraction = pD)
}

# Absolute and scaled metaprofile panels for one grouping
profile_panels <- function(pr, ncol) {
  a <- ggplot(pr$sm_abs, aes(x, mean, colour = condition, fill = condition)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.2, colour = NA) + geom_line(linewidth = 0.8) +
    geom_vline(xintercept = PROX_WINDOW_BP / 1e3, linetype = 2, colour = "grey40") +
    facet_wrap(~group, ncol = ncol) +
    scale_colour_manual(values = COND_COLS, name = NULL) + scale_fill_manual(values = COND_COLS, name = NULL) +
    labs(x = "Distance from 5' end of intronic sequence (kb)", y = "Intronic reads per kb per million",
         title = "Intronic read density, 5' -> 3'") + theme_pub()
  b <- ggplot(pr$sm_rel, aes(x, mean, colour = condition, fill = condition)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.2, colour = NA) + geom_line(linewidth = 0.8) +
    geom_hline(yintercept = 1, linetype = 3) +
    facet_wrap(~group_lab, ncol = ncol) +
    scale_colour_manual(values = COND_COLS, name = NULL) + scale_fill_manual(values = COND_COLS, name = NULL) +
    labs(x = "Relative position along concatenated introns, 5' -> 3' (%)",
         y = "Fraction of gene's intronic reads (1 = uniform)",
         title = "Gene-normalised, length-scaled profile") + theme_pub()
  list(abs = a, rel = b)
}

## ---- Fig 1 and 2: four groups ------------------------------------------------
d4 <- differential_panels(plot_df, stats4, GROUP_COLS)
fig1 <- (d4$volcano | d4$violin) / (d4$scatter | d4$fraction) + plot_annotation(tag_levels = "A")
save_fig(fig1, "Fig1_differential_pausing_index", 15, 11)

p4 <- profile_panels(prof4, ncol = 3)
fig2 <- p4$abs / p4$rel + plot_annotation(tag_levels = "A")
save_fig(fig2, "Fig2_intronic_read_metaprofiles", 13, 13)

## ---- Fig 3: gene tracks ------------------------------------------------------
plot_gene_track <- function(gid) {
  g <- gene_tbl[gene_id == gid]
  starts <- seq(g$start, g$end, by = TRACK_BIN_BP)
  bins <- GRanges(g$chr, IRanges(starts, pmin(starts + TRACK_BIN_BP - 1L, g$end)), strand = g$strand)
  pcs  <- pieces_gr[pieces_gr$gene_id == gid]
  ov   <- findOverlaps(bins, pcs, ignore.strand = TRUE)
  qh <- S4Vectors::queryHits(ov); sh <- S4Vectors::subjectHits(ov)
  w  <- pmin(end(bins)[qh], end(pcs)[sh]) - pmax(start(bins)[qh], start(pcs)[sh]) + 1L
  intr_bp <- as.numeric(tapply(w, factor(qh, levels = seq_along(bins)), sum)); intr_bp[is.na(intr_bp)] <- 0
  mid <- (start(bins) + end(bins)) / 2
  xtx <- if (g$strand == "+") (mid - g$start) / 1e3 else (g$end - mid) / 1e3
  dt <- rbindlist(lapply(samples, function(s) {
    hits <- findOverlaps(bins, reads_list[[s]])
cnt <- as.numeric(tapply(reads_list[[s]]$score[S4Vectors::subjectHits(hits)],
                         factor(S4Vectors::queryHits(hits), levels = seq_along(bins)), sum))
cnt[is.na(cnt)] <- 0
    data.table(sample = s, condition = as.character(ss$condition[ss$sample == s]), x = xtx, intr_bp = intr_bp,
               dens = ifelse(intr_bp >= MIN_BIN_INTRON_FRAC * TRACK_BIN_BP, cnt / intr_bp * 1e3 / lib_M[s], NA_real_))
  }))
  dt <- dt[!is.na(dens)]
  dm <- dt[, .(dens = mean(dens)), by = .(condition, x)]
  ex <- reduce(ann$exons[ann$exons$gene_id == gid])
  tr <- function(gr) {
    a <- if (g$strand == "+") (start(gr) - g$start) / 1e3 else (g$end - end(gr)) / 1e3
    b <- if (g$strand == "+") (end(gr) - g$start) / 1e3 else (g$end - start(gr)) / 1e3
    data.frame(xmin = a, xmax = b)
  }
  pw <- tr(prox_gr[prox_gr$gene_id == gid])
  p <- ggplot() +
    geom_rect(data = pw, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf), fill = "goldenrod", alpha = 0.25) +
    geom_line(data = dt, aes(x, dens, group = sample, colour = condition), alpha = 0.35, linewidth = 0.3) +
    geom_line(data = dm, aes(x, dens, colour = condition), linewidth = 0.9) +
    scale_colour_manual(values = COND_COLS, name = NULL) +
    labs(y = "Intronic reads / kb / M", x = NULL, title = sprintf("%s (%s, %s strand)", g$gene_name, gid, g$strand),
         subtitle = sprintf("delta log2 iPI = %.2f, padj = %s; group: %s",
                            res_tbl[gene_id == gid, delta_log2_iPI], signif(res_tbl[gene_id == gid, padj], 2),
                            ifelse(is.na(gene_group[[gid]]), "multiple ATAC sets", gene_group[[gid]])),
         caption = "Yellow = proximal window (intron space). Exonic bins blank.") +
    theme_pub() + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  pe <- ggplot(tr(ex)) + geom_rect(aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = 1), fill = "grey30") +
    geom_hline(yintercept = 0.5, colour = "grey30") +
    labs(x = "Distance from TSS along transcript direction (kb)", y = NULL) + theme_pub() +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid = element_blank())
  xr <- range(c(dt$x, tr(ex)$xmin, tr(ex)$xmax))
  (p + coord_cartesian(xlim = xr)) / (pe + coord_cartesian(xlim = xr)) + plot_layout(heights = c(5, 1))
}
auto <- res_tbl[!is.na(group) & group != GROUP_OTHER & !is.na(padj)][order(-abs(delta_log2_iPI))][
  , head(.SD[padj < 0.25], N_AUTO_GENES_PER_GROUP), by = group]$gene_id
user <- gene_tbl$gene_id[gene_tbl$gene_name %in% GENES_TO_PLOT & gene_tbl$gene_id %in% genes_pass]
track_ids <- unique(c(user, auto))
if (length(track_ids)) {
  pdf(file.path(OUT_DIR, "Fig3_gene_tracks.pdf"), width = 9, height = 5)
  for (gid in track_ids) print(plot_gene_track(gid))
  dev.off()
}

## ---- Fig 4: nascent vs mature, four groups -----------------------------------
# if (!is.null(nasc_tbl)) {
#   nt <- nasc_tbl[!is.na(group) & is.finite(intronic_log2FC) & is.finite(exonic_log2FC)]
#   nt[, group := factor(group, levels = group_levels)]
#   cors <- nt[, .(rho = cor(exonic_log2FC, intronic_log2FC, method = "spearman"), n = .N), by = group]
#   setorder(cors, group)
#   cors[, lab := sprintf("%s (n=%d, rho=%.2f)", group, n, rho)]
#   nt[, group_lab := factor(cors$lab[match(group, cors$group)], levels = cors$lab)]
#   p4a <- ggplot(nt[!is.na(delta_log2_iPI)],
#                 aes(exonic_log2FC, intronic_log2FC, colour = pmax(pmin(delta_log2_iPI, 1.5), -1.5))) +
#     geom_hline(yintercept = 0, colour = "grey60") + geom_vline(xintercept = 0, colour = "grey60") +
#     geom_abline(linetype = 2) + geom_point(size = 0.8, alpha = 0.7) + facet_wrap(~group_lab, ncol = 3) +
#     scale_colour_gradient2(low = "#2E86C1", mid = "grey85", high = "#C0392B", name = "delta log2 iPI") +
#     labs(x = sprintf("Exonic (mature mRNA) log2FC %s/%s", TREATMENT_LABEL, CONTROL_LABEL),
#          y = "Intronic (nascent) log2FC", title = "Transcription vs steady-state RNA change") + theme_pub()
#   p4b <- ggplot(nt[!is.na(delta_log2_iPI)], aes(delta_log2_iPI, exonic_log2FC - intronic_log2FC, colour = group)) +
#     geom_hline(yintercept = 0, colour = "grey60") + geom_vline(xintercept = 0, colour = "grey60") +
#     geom_point(size = 0.8, alpha = 0.6) + geom_smooth(method = "lm", se = FALSE, linewidth = 0.6) +
#     scale_colour_manual(values = GROUP_COLS, name = NULL) + coord_cartesian(xlim = ylim_b) +
#     labs(x = xlab_d, y = "Exonic - intronic log2FC (>0: mRNA up relative to transcription)",
#          title = "Does iPI change relate to RNA buffering?") + theme_pub()
#   fig4 <- p4a / p4b + plot_annotation(tag_levels = "A")
#   save_fig(fig4, "Fig4_nascent_vs_mature", 12, 12)
# }

## ---- Fig 5: pooled open vs closed (concordant + discordant) -----------------
d2 <- differential_panels(pool_df, stats_pool, POOL_COLS)
p2 <- profile_panels(prof_pool, ncol = 3)
ovc <- stats_pool[group == POOL_OPEN & reference == POOL_CLOSED]
fig5 <- (d2$volcano | d2$violin) / (d2$scatter | d2$fraction) / p2$abs / p2$rel +
  plot_layout(heights = c(1.4, 1.4, 1, 1)) +
  plot_annotation(
    tag_levels = "A",
    title = "More open vs more closed (concordant + discordant pooled)",
    subtitle = sprintf("Open vs closed directly: Wilcoxon p = %s; Fisher p (higher iPI) = %s; Fisher p (lower iPI) = %s",
                       signif(ovc$wilcox_p, 2), signif(ovc$fisher_p_up, 2), signif(ovc$fisher_p_down, 2)))
save_fig(fig5, "Fig5_open_vs_closed", 13, 18)

writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
msg("Done. Results in: ", normalizePath(OUT_DIR))