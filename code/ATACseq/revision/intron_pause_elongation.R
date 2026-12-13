#!/usr/bin/env Rscript
# =============================================================================
#  INTRONIC "PAUSING-LIKE" ANALYSIS FROM rRNA-DEPLETED RNA-seq
#  WT vs Rai1 KO day-7 iNeurons   |   linked to ATAC-discordant genes
# =============================================================================
#
#  WHAT THIS SCRIPT DOES
#  ---------------------
#  rRNA-depleted (total) RNA-seq captures nascent, not-yet-spliced pre-mRNA, so
#  reads that fall fully inside introns are a readout of ongoing transcription.
#  The 5'->3' distribution of those intronic reads along a gene reports on how
#  Pol II is distributed along it:
#
#     * Pol II that accumulates near the 5' end (slow release / pausing /
#       slow early elongation) -> intronic signal piles up in the most 5'
#       intronic sequence relative to the rest of the gene body.
#     * Pol II that is processive and released efficiently -> intronic signal
#       is flatter (or declines only slowly) along the gene.
#
#  We therefore compute, for every gene and sample, an INTRONIC PAUSING INDEX
#
#       iPI = (intronic read density in the 5' proximal intronic window)
#             ---------------------------------------------------------
#             (intronic read density in the downstream gene-body introns)
#
#  and test for DIFFERENTIAL iPI between WT and KO with a DESeq2 interaction
#  model (condition x region), the same logic used for differential pausing
#  analysis of PRO-seq data. Genes are then stratified by ATAC discordance.
#
#  Uses: BRGenomics (read -> counts), GenomicRanges/GenomicAlignments/Rsamtools
#  (BAM + annotation handling), DESeq2 + tximport (statistics, RSEM input),
#  ggplot2 + patchwork (figures).
#
#  !!! IMPORTANT CAVEATS (read before interpreting) !!!
#  ---------------------------------------------------
#  1. This is a PROXY. True promoter-proximal pausing (+30..+60 bp from the TSS,
#     in exon 1 / the first intron) cannot be resolved by RNA-seq; PRO-seq /
#     NET-seq / Pol II ChIP-seq would be needed. Here "iPI" measures 5'-biased
#     accumulation of nascent intronic signal, which can also reflect slow
#     early elongation, premature termination / loss of processivity, and
#     co-transcriptional splicing/intron-decay kinetics. Treat hits as
#     "pausing-like" and validate orthogonally (Pol II / NELF / SPT5 ChIP,
#     PRO-seq, or 4sU-seq).
#  2. Interpret DIFFERENTIAL iPI (KO vs WT within the same gene), not absolute
#     iPI between genes - gene length, intron architecture and expression
#     strongly influence absolute values but cancel in the within-gene contrast.
#  3. Library MUST be strand-specific (NEBNext UltraExpress is dUTP/"reverse").
#     Without strand information intronic reads cannot be separated from
#     antisense / overlapping-gene transcription.
#  4. Intron retention, stable intronic RNAs and unannotated transcripts also
#     create intronic reads. Overlapping genes are masked, and only reads
#     fully inside introns are used, but check hits in genome browser (Fig 3).
#
#  HOW TO RUN
#  ----------
#  1. Edit the CONFIG section (paths, labels, parameters).
#  2. From the repo root: sbatch code/ATACseq/revision/intron_pause_elongation.sbatch
#     (or Rscript code/ATACseq/revision/intron_pause_elongation.R on a compute node)
#  Reads are extracted once per sample and cached (REUSE_CACHE = TRUE), so
#  changing window sizes / groups / plots later takes minutes, not hours.
#
#  INPUT FILES REQUIRED
#  --------------------
#  (a) SAMPLE_SHEET csv with columns:   sample, condition, bam, rsem
#        sample    unique name, e.g. WT_1, WT_2, KO_1, KO_2
#        condition WT / KO (labels set in CONFIG)
#        bam       STAR genomic coordinate-sorted BAM (Aligned.sortedByCoord.out.bam)
#                  with an index (.bai) next to it. NOT the toTranscriptome BAM.
#        rsem      RSEM <sample>.genes.results (optional but needed for Fig 4)
#  (b) GTF_FILE: Ensembl 109 GRCh38 GTF - the same one used for STAR/RSEM.
#  (c) ATAC_OPEN_BED / ATAC_CLOSED_BED: discordant peaks (GRCh38; "chr1" or "1"
#      naming both fine). Optionally with gene ID/symbol in column 4.
#  (d) Optional: BLACKLIST_BED (repeats / ENCODE blacklist) to mask from introns.
#
#  INSTALL (once)
#  --------------
# install XML and RCurl to load rtracklayer on greatlakes

# install.packages(c("data.table","ggplot2","patchwork","ggrepel","BiocManager"))

pkgs <- c(
  "GenomicRanges", "GenomicAlignments",
  "Rsamtools", "rtracklayer", "GenomeInfoDb", "IRanges", "S4Vectors", "DESeq2",
  "tximport"
)

missing_pkgs <- pkgs[!(pkgs %in% installed.packages()[, "Package"])]

if (length(missing_pkgs) > 0) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
  }
  BiocManager::install(missing_pkgs, update = FALSE, ask = FALSE)
}

# install brgenomics from github
if (!requireNamespace("BRGenomics", quietly = TRUE)) {
  if (!requireNamespace("remotes", quietly = TRUE)) {
    install.packages("remotes")
  }
  remotes::install_github("mdeber/BRGenomics", upgrade = "never")
}

# =============================================================================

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
# 1. CONFIG  --------------------------------------------------------------
# =============================================================================

## ---- Input files -----------------------------------------------------------
## Relative paths assume the working directory is the 2025_rai1_hNeuron_public_atac repo root.
SAMPLE_SHEET    <- "data/ATACseq/intronic_pausing/samples.csv"   # iNeuron day 7 WT vs KO, 4 reps each
GTF_FILE        <- "/nfs/turbo/umms-siwase/GENOME/HG38/Homo_sapiens.GRCh38.109.gtf.gz"
ATAC_OPEN_BED   <- "results/ATACseq/RNA_correlation/motifs_discordant/discordant_open_peaks.bed"
ATAC_CLOSED_BED <- "results/ATACseq/RNA_correlation/motifs_discordant/discordant_closed_peaks.bed"
BLACKLIST_BED   <- NULL            # e.g. "hg38-blacklist.v2.bed" or an intronic repeat bed; NULL = skip
OUT_DIR         <- "results/ATACseq/RNA_correlation/intronic_pausing"

## ---- Experiment labels -----------------------------------------------------
CONTROL_LABEL   <- "WT"            # reference condition (must match sample sheet)
TREATMENT_LABEL <- "KO"            # comparison condition (use a syntactically valid name)
GROUP_OPEN      <- "Discordant: more open"
GROUP_CLOSED    <- "Discordant: more closed"
GROUP_OTHER     <- "Other genes"

## ---- Library / alignment properties (CHECK THESE) ---------------------------
PAIRED_END      <- TRUE
# "reverse": read 1 is antisense to the RNA (dUTP; NEBNext Ultra II/UltraExpress
#            directional, Illumina TruSeq Stranded). Matches RSEM --strandedness reverse.
# "forward": read 1 is sense. (Unstranded libraries are NOT supported.)
# Verify with RSeQC infer_experiment.py or the RSEM strandedness you used.
LIBRARY_STRANDEDNESS <- "reverse"
MIN_MAPQ        <- 255             # 255 = STAR unique mappers. Use 10-30 for other aligners.

## ---- Which genes / which introns -------------------------------------------
GENE_BIOTYPES   <- "protein_coding"
INTRON_END_TRIM_BP <- 25           # trim this many bp off each intron end (avoids junction mis-mapping)
MIN_INTRON_PIECE_BP <- 100         # drop intronic pieces shorter than this (after trimming)
MIN_TOTAL_INTRON_BP <- 2000        # genes need at least this much analysable intronic sequence

## ---- Pausing-index windows (defined in "intron space") ----------------------
# Introns of each gene are concatenated in 5'->3' transcription order, ignoring
# exons ("intron space"). Position 0 = first intronic base after the first
# retained exon.
PROX_WINDOW_BP  <- 1000            # proximal window = intron-space [0, PROX_WINDOW_BP)
BODY_START_BP   <- 1000            # gene-body window starts here (>= PROX_WINDOW_BP; add a gap if desired)
BODY_END_BP     <- 30000           # gene-body window ends here (or at the end of the gene's introns)
PSEUDOCOUNT     <- 0.5             # for per-sample iPI values (not used by DESeq2)

## ---- Gene filters -----------------------------------------------------------
MIN_PROX_COUNT_TOTAL <- 10         # summed over all samples
MIN_BODY_COUNT_TOTAL <- 10
PADJ_CUTOFF     <- 0.1

## ---- ATAC peak -> gene assignment -------------------------------------------
PEAK_MAX_DIST   <- 10000          # bp to nearest TSS to assign a peak to a gene
PEAK_GENE_COLUMN <- NULL           # NULL = nearest TSS. Or "gene_id" / "gene_name" if BED column 4 holds gene IDs/symbols.

## ---- Metaprofiles -----------------------------------------------------------
ABS_BIN_BP      <- 500             # bin size for absolute-distance profile
ABS_MAX_BP      <- 30000           # profile length (intron space) for absolute profile
REL_NBINS       <- 60              # number of bins for the scaled (0-100 %) profile
MIN_READS_REL   <- 10              # min intronic reads/gene/sample to enter the scaled profile

## ---- Gene tracks (Fig 3) ----------------------------------------------------
GENES_TO_PLOT   <- c("BDNF", "RAI1", "ZNF726", "RELN")             # gene symbols, e.g. c("RAI1","STMN2"); auto-picked genes are added
N_AUTO_GENES_PER_GROUP <- 3        # top genes per discordant group (by |delta iPI|)
TRACK_BIN_BP    <- 250
MIN_BIN_INTRON_FRAC <- 0.4         # a track bin needs this fraction intronic to be drawn

## ---- Compute ----------------------------------------------------------------
N_CORES         <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))  # set 1 on Windows
REUSE_CACHE     <- TRUE

## ---- Plot colours -----------------------------------------------------------
COND_COLS  <- setNames(c("#4D4D4D", "#C0392B"), c(CONTROL_LABEL, TREATMENT_LABEL))
GROUP_COLS <- setNames(c("grey70", "#E69F00", "#0072B2"), c(GROUP_OTHER, GROUP_OPEN, GROUP_CLOSED))

# =============================================================================
# 2. HELPER FUNCTIONS  -----------------------------------------------------
# =============================================================================
dir.create(file.path(OUT_DIR, "cache"), recursive = TRUE, showWarnings = FALSE)
msg <- function(...) message(format(Sys.time(), "[%H:%M:%S] "), ...)

# ---- 2.1 Build "pure intron" annotation -------------------------------------
# Intronic bases we trust: inside a gene body, not covered by ANY annotated exon
# (any isoform, any biotype), and not inside a region where >=2 genes overlap on
# the same strand. Intronic reads from such bases cannot come from mature mRNA
# or from a neighbouring gene's exon on the same strand.
subtract_keep_ids <- function(x, mask) {
  # Remove 'mask' from stranded ranges x while keeping x$gene_id on each piece.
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

  # 1) pieces of gene body covered by exactly one gene (any biotype, same strand)
  g0 <- granges(all_genes); g0$gene_id <- all_genes$gene_id
  d  <- GenomicRanges::disjoin(granges(g0))
  d  <- d[countOverlaps(d, g0) == 1]
  ov <- findOverlaps(d, g0); ov <- ov[order(S4Vectors::queryHits(ov))]
  d$gene_id <- g0$gene_id[S4Vectors::subjectHits(ov)]
  d  <- d[d$gene_id %in% gene_tbl$gene_id]

  # 2) subtract all exons
  exon_mask <- GenomicRanges::reduce(granges(all_exons))
  pieces <- subtract_keep_ids(d, exon_mask)

  # 3) optional blacklist (both strands)
  if (!is.null(blacklist_file)) {
    bl <- rtracklayer::import(blacklist_file)
    suppressWarnings(try(GenomeInfoDb::seqlevelsStyle(bl) <- GenomeInfoDb::seqlevelsStyle(pieces)[1], silent = TRUE))
    bl <- granges(bl)
    bl2 <- c(`strand<-`(bl, value = "+"), `strand<-`(bl, value = "-"))
    pieces <- subtract_keep_ids(pieces, bl2)
  }

  # 4) trim ends, drop tiny pieces
  pieces <- pieces[width(pieces) >= 2 * trim_bp + min_piece_bp]
  start(pieces) <- start(pieces) + trim_bp
  end(pieces)   <- end(pieces)   - trim_bp

  # 5) order pieces 5'->3' within gene and compute "intron-space" offsets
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
  list(itbl = itbl, pieces_gr = pieces_gr, gene_tbl = gene_tbl,
       exons = ex[ex$gene_id %in% gene_tbl$gene_id],
       tss_gr = {
         all_sel <- all_genes[sel]
         t <- GRanges(seqnames(all_sel), IRanges(ifelse(strand(all_sel) == "+", start(all_sel), end(all_sel)), width = 1),
                      strand = strand(all_sel))
         t$gene_id <- all_sel$gene_id; t })
}

# Convert an intron-space window [a, b) (per gene) into genomic ranges.
# a_by_gene / b_by_gene: named numeric vectors (names = gene_id).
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

# ---- 2.2 Extract intronic fragment midpoints from a BAM ----------------------
# Keeps only fragments that (i) are unspliced (no N in CIGAR), and (ii) lie fully
# within a pure intron on the correct strand. Each fragment is reduced to its
# midpoint (width 1) so that BRGenomics' per-region counting is unambiguous.
# Reading is done chromosome by chromosome to limit memory (BAM must be indexed).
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
    # strandMode 1 / single-end gives the strand of read 1. For dUTP libraries
    # read 1 is antisense to the RNA, so flip to obtain the RNA strand.
    if (strandedness == "reverse") frag <- BiocGenerics::invertStrand(frag)
    frag <- frag[overlapsAny(frag, introns_gr, type = "within")]
    resize(frag, 1, fix = "center")
  }
  res <- parallel::mclapply(chrs, per_chr, mc.cores = ncores)
  mid <- do.call(c, unname(res))
  # Collapse identical midpoints to one range with score = count. makeGRangesBRG
  # requires disjoint input, so duplicates must be collapsed first.
  dt <- data.table(seqnames = as.character(seqnames(mid)), pos = start(mid),
                   strand = as.character(strand(mid)))[, .(score = .N), by = .(seqnames, pos, strand)]
  out <- GRanges(dt$seqnames, IRanges(dt$pos, width = 1L), strand = dt$strand,
                 score = dt$score, seqinfo = seqinfo(mid))
  sort(out)
}

# Sum BRGenomics counts over each gene's window pieces -> one value per gene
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

# ---- 2.3 ATAC peak files -> gene sets ----------------------------------------
read_peaks <- function(f) {
  ln <- readLines(f); ln <- ln[!grepl("^(track|browser|#)", ln) & nzchar(ln)]
  x  <- fread(text = ln, header = FALSE, sep = "\t", fill = TRUE)
  gr <- GRanges(x$V1, IRanges(x$V2 + 1L, x$V3))          # BED is 0-based
  if (ncol(x) >= 4) gr$name <- as.character(x$V4)
  suppressWarnings(try(GenomeInfoDb::seqlevelsStyle(gr) <- "NCBI", silent = TRUE))  # chr1 -> 1 (Ensembl)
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

# ---- 2.4 Bin reads along intron space (for metaprofiles) ---------------------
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

theme_pub <- function() theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(),
                                                         strip.background = element_rect(fill = "grey95"))

# =============================================================================
# 3. SAMPLE SHEET + ANNOTATION  --------------------------------------------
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

# PI windows (genomic pieces) -------------------------------------------------
zero  <- setNames(rep(0, length(genes)), genes)
prox_gr <- make_window_gr(itbl, zero, zero + PROX_WINDOW_BP)
body_gr <- make_window_gr(itbl, zero + BODY_START_BP, pmin(Lg[genes], BODY_END_BP))
prox_len <- len_by_gene(prox_gr, genes); body_len <- len_by_gene(body_gr, genes)

# =============================================================================
# 4. EXTRACT INTRONIC READS AND COUNT  -------------------------------------
# =============================================================================
reads_list <- list()
for (i in seq_len(nrow(ss))) {
  s <- ss$sample[i]; cache <- file.path(OUT_DIR, "cache", paste0(s, "_intronic_midpoints.rds"))
  if (REUSE_CACHE && file.exists(cache)) { reads_list[[s]] <- readRDS(cache); next }
  msg("Reading ", s, " ...")
  r <- import_intronic_midpoints(ss$bam[i], pieces_gr, PAIRED_END, LIBRARY_STRANDEDNESS, MIN_MAPQ, N_CORES)
  saveRDS(r, cache); reads_list[[s]] <- r
}

msg("Counting reads in windows ...")
prox_mat <- sapply(reads_list, count_by_gene, win_gr = prox_gr, genes = genes, ncores = N_CORES)
body_mat <- sapply(reads_list, count_by_gene, win_gr = body_gr, genes = genes, ncores = N_CORES)
tot_mat  <- sapply(reads_list, count_by_gene, win_gr = pieces_gr, genes = genes, ncores = N_CORES)  # all intron space
rownames(prox_mat) <- rownames(body_mat) <- rownames(tot_mat) <- genes

keep <- rowSums(prox_mat) >= MIN_PROX_COUNT_TOTAL & rowSums(body_mat) >= MIN_BODY_COUNT_TOTAL &
  prox_len > 0 & body_len > 0
genes_pass <- genes[keep]
msg(length(genes_pass), " genes pass count filters")
lib_M <- colSums(tot_mat[genes_pass, , drop = FALSE]) / 1e6   # intronic reads (millions) per sample, for normalisation

# =============================================================================
# 5. ATAC-DISCORDANCE GROUPS  ----------------------------------------------
# =============================================================================
open_genes   <- peaks_to_genes(read_peaks(ATAC_OPEN_BED),   ann$tss_gr, gene_tbl, PEAK_MAX_DIST, PEAK_GENE_COLUMN)
closed_genes <- peaks_to_genes(read_peaks(ATAC_CLOSED_BED), ann$tss_gr, gene_tbl, PEAK_MAX_DIST, PEAK_GENE_COLUMN)
both <- intersect(open_genes, closed_genes)          # genes with both kinds of peak are ambiguous -> excluded
open_genes <- setdiff(open_genes, both); closed_genes <- setdiff(closed_genes, both)
gene_group <- setNames(rep(GROUP_OTHER, length(genes)), genes)
gene_group[genes %in% open_genes]   <- GROUP_OPEN
gene_group[genes %in% closed_genes] <- GROUP_CLOSED
gene_group[genes %in% both]         <- NA                 # excluded from group plots
group_levels <- c(GROUP_OTHER, GROUP_OPEN, GROUP_CLOSED)
msg("Analysed genes per group: ", paste(names(table(gene_group[genes_pass])), table(gene_group[genes_pass]), collapse = " | "))

# =============================================================================
# 6. PER-SAMPLE INTRONIC PAUSING INDEX  ------------------------------------
# =============================================================================
# iPI = (proximal density) / (body density), densities = reads per bp (with pseudocount).
# > 1 means more intronic signal in the 5' window than in the downstream body.
pi_mat <- ((prox_mat + PSEUDOCOUNT) / prox_len) / ((body_mat + PSEUDOCOUNT) / body_len)
pi_mat <- pi_mat[genes_pass, , drop = FALSE]
cond   <- ss$condition
mean_log2pi <- function(cc) rowMeans(log2(pi_mat[, cond == cc, drop = FALSE]))
pi_ctrl <- mean_log2pi(CONTROL_LABEL); pi_trt <- mean_log2pi(TREATMENT_LABEL)

# =============================================================================
# 7. DIFFERENTIAL iPI WITH DESeq2 (condition x region interaction)  --------
# =============================================================================
# Each sample contributes two "libraries" per gene: proximal counts and body
# counts. Model: ~ condition + region + condition:region. The interaction
# coefficient is log2[(prox/body)_KO / (prox/body)_WT] = delta log2 iPI.
# A single size factor per sample (from body counts) is applied to both regions,
# so only the proximal:body RATIO is tested.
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
               group = gene_group[gene_id],
               mean_log2_iPI_ctrl = pi_ctrl[gene_id], mean_log2_iPI_trt = pi_trt[gene_id],
               intron_len_bp = Lg[gene_id])]
setorder(res_tbl, pvalue)
fwrite(res_tbl, file.path(OUT_DIR, "differential_intronic_pausing_index.csv"))
fwrite(data.table(gene_id = genes_pass, as.data.table(pi_mat)), file.path(OUT_DIR, "iPI_per_sample.csv"))

# ---- Group-level statistics --------------------------------------------------
# Wilcoxon: is delta iPI in a discordant group shifted relative to all other genes?
# Fisher: is the fraction of genes with significantly increased iPI enriched?
plot_df <- res_tbl[!is.na(group) & !is.na(delta_log2_iPI)]
plot_df[, group := factor(group, levels = group_levels)]
stat_rows <- lapply(c(GROUP_OPEN, GROUP_CLOSED), function(g) {
  x <- plot_df[group == g]; y <- plot_df[group == GROUP_OTHER]
  up <- function(d) sum(d$padj < PADJ_CUTOFF & d$delta_log2_iPI > 0, na.rm = TRUE)
  dn <- function(d) sum(d$padj < PADJ_CUTOFF & d$delta_log2_iPI < 0, na.rm = TRUE)
  data.table(group = g, n = nrow(x), median_delta = median(x$delta_log2_iPI),
             wilcox_p = wilcox.test(x$delta_log2_iPI, y$delta_log2_iPI)$p.value,
             n_up = up(x), n_down = dn(x),
             fisher_p_up   = fisher.test(matrix(c(up(x), nrow(x) - up(x), up(y), nrow(y) - up(y)), 2))$p.value,
             fisher_p_down = fisher.test(matrix(c(dn(x), nrow(x) - dn(x), dn(y), nrow(y) - dn(y)), 2))$p.value)
})
group_stats <- rbindlist(stat_rows); print(group_stats)
fwrite(group_stats, file.path(OUT_DIR, "group_statistics.csv"))

# =============================================================================
# 8. METAPROFILES (5'->3' intronic read distribution)  ---------------------
# =============================================================================
msg("Building metaprofiles ...")
binned <- lapply(reads_list, bin_sample_reads, pieces_gr = pieces_gr, genes_keep = genes_pass, Lg = Lg)
genes_in_group <- lapply(group_levels, function(g) intersect(genes_pass, names(gene_group)[which(gene_group == g)]))
names(genes_in_group) <- group_levels
group_lab <- sapply(group_levels, function(g) sprintf("%s (n=%d)", g, length(genes_in_group[[g]])))

## 8a. Absolute-distance profile: density vs distance from the 5' end of intron space.
##     density = reads / analysable intronic bp in that bin, per million intronic reads.
##     Because shorter genes drop out at larger distances, coverage is normalised by
##     the bp actually available in each bin.
nb_abs <- ABS_MAX_BP %/% ABS_BIN_BP
cov_bp <- lapply(genes_in_group, function(gg) vapply(0:(nb_abs - 1), function(k)
  sum(pmax(0, pmin(Lg[gg], (k + 1) * ABS_BIN_BP) - k * ABS_BIN_BP)), numeric(1)))
prof_abs <- rbindlist(lapply(samples, function(s) rbindlist(lapply(group_levels, function(g) {
  x <- binned[[s]]$abs[gene_id %in% genes_in_group[[g]], .(n = sum(n)), by = bin]
  full <- merge(data.table(bin = 0:(nb_abs - 1)), x, by = "bin", all.x = TRUE); full[is.na(n), n := 0]
  full[, `:=`(dens = ifelse(cov_bp[[g]] > 0, n / cov_bp[[g]] * 1e3 / lib_M[s], NA_real_),
              sample = s, group = group_lab[g], x = (bin + 0.5) * ABS_BIN_BP / 1e3)]
}))))
prof_abs[, condition := as.character(ss$condition[match(sample, ss$sample)])]

## 8b. Scaled profile: each gene's introns are stretched to 0-100 %; each gene's
##     profile is converted to "fraction of its intronic reads per bin" (x REL_NBINS, so
##     1 = uniform) so that every gene has equal weight. Genes must have enough
##     reads in ALL samples. A downward slope = signal enriched 5' (co-transcriptional
##     signal decay / pausing-like / loss of processivity).
rel_all <- rbindlist(lapply(samples, function(s) {
  x <- binned[[s]]$rel
  grid <- CJ(gene_id = genes_pass, bin = 0:(REL_NBINS - 1))
  grid <- merge(grid, x, by = c("gene_id", "bin"), all.x = TRUE); grid[is.na(n), n := 0]
  grid[, tot := sum(n), by = gene_id]
  grid[, `:=`(frac = ifelse(tot > 0, n / tot * REL_NBINS, NA_real_), sample = s)]
}))
ok_genes <- rel_all[, .(ok = all(tot >= MIN_READS_REL)), by = .(gene_id, sample)][, .(ok = all(ok)), by = gene_id][ok == TRUE, gene_id]
rel_all <- rel_all[gene_id %in% ok_genes]
rel_all[, group := gene_group[gene_id]]
prof_rel <- rel_all[!is.na(group), .(frac = mean(frac, na.rm = TRUE), ngenes = uniqueN(gene_id)), by = .(sample, group, bin)]
prof_rel[, `:=`(condition = as.character(ss$condition[match(sample, ss$sample)]),
                x = (bin + 0.5) / REL_NBINS * 100)]
rel_n <- rel_all[!is.na(group), .(n = uniqueN(gene_id)), by = group]
prof_rel[, group_lab := sprintf("%s (n=%d)", group, rel_n$n[match(group, rel_n$group)])]
prof_rel[, group_lab := factor(group_lab, levels = unique(group_lab[order(match(group, group_levels))]))]

summ <- function(dt, y, by) dt[, .(mean = mean(get(y), na.rm = TRUE), lo = min(get(y), na.rm = TRUE),
                                     hi = max(get(y), na.rm = TRUE)), by = by]
sm_abs <- summ(prof_abs, "dens", c("group", "condition", "x"))
sm_abs[, group := factor(group, levels = group_lab)]
sm_rel <- summ(prof_rel, "frac", c("group_lab", "condition", "x"))
fwrite(prof_abs, file.path(OUT_DIR, "metaprofile_absolute.csv")); fwrite(prof_rel, file.path(OUT_DIR, "metaprofile_scaled.csv"))

# =============================================================================
# 9. NASCENT (intronic) vs MATURE (exonic, RSEM) EXPRESSION CHANGE  ---------
# =============================================================================
# For discordance: is the gene's TRANSCRIPTION (intronic reads) changing in line with
# chromatin accessibility, while steady-state mRNA (exonic) is not? That would point to
# post-transcriptional buffering (RNA stability/processing) rather than a lack of
# transcriptional response.
nasc_tbl <- NULL
# fread reads an all-empty rsem column as logical NA, so coerce before checking.
rsem_files <- if ("rsem" %in% names(ss)) as.character(ss$rsem) else character(0)
rsem_ok <- length(rsem_files) > 0 && all(!is.na(rsem_files) & nzchar(rsem_files) & file.exists(rsem_files))
if (!rsem_ok) msg("No RSEM files in sample sheet: skipping intronic vs exonic comparison (Fig 4).")
if (rsem_ok) {
  msg("DESeq2 on RSEM (exonic) and intronic counts ...")
  # intronic (nascent) LFC
  tm <- round(tot_mat[genes_pass, , drop = FALSE])
  ddi <- DESeqDataSetFromMatrix(tm, data.frame(condition = cond, row.names = samples), ~ condition)
  ddi <- ddi[rowSums(counts(ddi)) >= 30, ]; ddi <- DESeq(ddi, quiet = TRUE)
  ri <- as.data.table(as.data.frame(results(ddi, contrast = c("condition", TREATMENT_LABEL, CONTROL_LABEL))), keep.rownames = "gene_id")
  # exonic (mature) LFC from RSEM expected counts
  files <- setNames(rsem_files, samples)
  txi <- tximport::tximport(files, type = "rsem", txIn = FALSE, txOut = FALSE)
  txi$length[txi$length == 0] <- 1                      # known RSEM/tximport quirk
  dde <- DESeqDataSetFromTximport(txi, data.frame(condition = cond, row.names = samples), ~ condition)
  dde <- dde[rowSums(counts(dde)) >= 30, ]; dde <- DESeq(dde, quiet = TRUE)
  re <- as.data.table(as.data.frame(results(dde, contrast = c("condition", TREATMENT_LABEL, CONTROL_LABEL))), keep.rownames = "gene_id")
  nasc_tbl <- merge(ri[, .(gene_id, intronic_log2FC = log2FoldChange, intronic_padj = padj)],
                    re[, .(gene_id, exonic_log2FC = log2FoldChange, exonic_padj = padj)], by = "gene_id")
  nasc_tbl <- merge(nasc_tbl, res_tbl[, .(gene_id, gene_name, group, delta_log2_iPI, padj)], by = "gene_id")
  nasc_tbl[, group := factor(group, levels = group_levels)]
  fwrite(nasc_tbl, file.path(OUT_DIR, "intronic_vs_exonic_log2FC.csv"))
}

# =============================================================================
# 10. FIGURES  ----------------------------------------------------------------
# =============================================================================
msg("Plotting ...")
plot_df[, sig := fifelse(padj < PADJ_CUTOFF & delta_log2_iPI > 0, "up",
                         fifelse(padj < PADJ_CUTOFF & delta_log2_iPI < 0, "down", "ns"))]
lab_up   <- paste("Higher iPI in", TREATMENT_LABEL)
lab_down <- paste("Lower iPI in",  TREATMENT_LABEL)
xlab_d   <- sprintf("delta log2 iPI (%s vs %s)", TREATMENT_LABEL, CONTROL_LABEL)

## ---- Fig 1: differential intronic pausing index ----------------------------
# A: volcano. Right = more 5'-proximal intronic signal in KO (more pausing-like).
# B: delta iPI by ATAC-discordance group (Wilcoxon vs all other genes).
# C: mean log2 iPI WT vs KO per gene (off-diagonal = changed).
# D: fraction of genes with significant increase / decrease per group.
pA <- ggplot(plot_df[order(group != GROUP_OTHER)], aes(delta_log2_iPI, -log10(padj))) +
  geom_point(data = plot_df[group == GROUP_OTHER], aes(colour = sig), size = 0.7, alpha = 0.5) +
  geom_point(data = plot_df[group != GROUP_OTHER], aes(fill = group), shape = 21, size = 1.8, colour = "black", stroke = 0.3) +
  scale_colour_manual(values = c(up = "#C0392B", down = "#2E86C1", ns = "grey80"),
                      labels = c(up = lab_up, down = lab_down, ns = "n.s."), name = NULL) +
  scale_fill_manual(values = GROUP_COLS[-1], name = "ATAC group") +
  geom_hline(yintercept = -log10(PADJ_CUTOFF), linetype = 2, colour = "grey50") + geom_vline(xintercept = 0, colour = "grey50") +
  labs(x = xlab_d, y = "-log10 adj. p", title = "Differential intronic pausing index") + theme_pub()
lab_genes <- plot_df[group != GROUP_OTHER & padj < PADJ_CUTOFF][order(padj)][, head(.SD, 5), by = group]
if (has_ggrepel && nrow(lab_genes))
  pA <- pA + ggrepel::geom_text_repel(data = lab_genes, aes(label = gene_name), size = 2.8, max.overlaps = 30, min.segment.length = 0)

ylim_b <- quantile(plot_df$delta_log2_iPI, c(0.01, 0.99), na.rm = TRUE)
ann_b <- data.table(group = factor(group_stats$group, levels = group_levels),
                    label = sprintf("p=%s\nmedian=%.2f", signif(group_stats$wilcox_p, 2), group_stats$median_delta))
pB <- ggplot(plot_df, aes(group, delta_log2_iPI, fill = group)) +
  geom_violin(scale = "width", alpha = 0.6, colour = NA) + geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white") +
  geom_hline(yintercept = 0, linetype = 2) + geom_text(data = ann_b, aes(y = ylim_b[2], label = label), size = 3, vjust = 1) +
  scale_fill_manual(values = GROUP_COLS, guide = "none") + coord_cartesian(ylim = ylim_b) +
  scale_x_discrete(labels = function(x) sprintf("%s\n(n=%d)", x, table(plot_df$group)[x])) +
  labs(x = NULL, y = xlab_d, title = "By ATAC-discordance group") + theme_pub()

pC <- ggplot(plot_df[order(group != GROUP_OTHER)], aes(mean_log2_iPI_ctrl, mean_log2_iPI_trt, colour = group, alpha = group != GROUP_OTHER)) +
  geom_point(size = 0.9) + geom_abline(linetype = 2) + scale_alpha_manual(values = c(`FALSE` = 0.3, `TRUE` = 0.9), guide = "none") +
  scale_colour_manual(values = GROUP_COLS, name = NULL) +
  labs(x = paste("mean log2 iPI,", CONTROL_LABEL), y = paste("mean log2 iPI,", TREATMENT_LABEL), title = "Per-gene iPI") + theme_pub()

frac_df <- plot_df[, .(up = mean(sig == "up"), down = mean(sig == "down")), by = group]
frac_df <- melt(frac_df, id.vars = "group", variable.name = "dir", value.name = "frac")
frac_df[, frac := ifelse(dir == "down", -frac, frac)]
pD <- ggplot(frac_df, aes(group, frac, fill = dir)) + geom_col(width = 0.6) + geom_hline(yintercept = 0) +
  scale_fill_manual(values = c(up = "#C0392B", down = "#2E86C1"), labels = c(up = lab_up, down = lab_down), name = NULL) +
  scale_y_continuous(labels = function(x) scales::percent(abs(x))) +
  labs(x = NULL, y = "% genes (padj < cutoff)", title = "Significant changes per group",
       subtitle = sprintf("Fisher vs other: up p=%s/%s, down p=%s/%s (open/closed)",
                          signif(group_stats$fisher_p_up[1], 2), signif(group_stats$fisher_p_up[2], 2),
                          signif(group_stats$fisher_p_down[1], 2), signif(group_stats$fisher_p_down[2], 2))) +
  theme_pub() + theme(axis.text.x = element_text(angle = 20, hjust = 1))
fig1 <- (pA | pB) / (pC | pD) + plot_annotation(tag_levels = "A")
ggsave(file.path(OUT_DIR, "Fig1_differential_pausing_index.pdf"), fig1, width = 12, height = 10)
ggsave(file.path(OUT_DIR, "Fig1_differential_pausing_index.png"), fig1, width = 12, height = 10, dpi = 300)

## ---- Fig 2: 5'->3' intronic read location -----------------------------------
# Top: absolute distance from the start of intron space (dashed line = end of
#      the proximal window). Peak at 0 that decays = 5'-accumulated nascent signal.
# Bottom: introns scaled 0-100 %; value 1 = uniform. Steeper negative slope in KO
#      than WT = more 5'-biased signal. Ribbon = min-max across replicates.
p2a <- ggplot(sm_abs, aes(x, mean, colour = condition, fill = condition)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.2, colour = NA) + geom_line(linewidth = 0.8) +
  geom_vline(xintercept = PROX_WINDOW_BP / 1e3, linetype = 2, colour = "grey40") +
  facet_wrap(~group, nrow = 1) + scale_colour_manual(values = COND_COLS, name = NULL) + scale_fill_manual(values = COND_COLS, name = NULL) +
  labs(x = "Distance from 5' end of intronic sequence (kb)", y = "Intronic reads per kb per million",
       title = "Intronic read density, 5' -> 3'") + theme_pub()
p2b <- ggplot(sm_rel, aes(x, mean, colour = condition, fill = condition)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.2, colour = NA) + geom_line(linewidth = 0.8) +
  geom_hline(yintercept = 1, linetype = 3) +
  facet_wrap(~group_lab, nrow = 1) + scale_colour_manual(values = COND_COLS, name = NULL) + scale_fill_manual(values = COND_COLS, name = NULL) +
  labs(x = "Relative position along concatenated introns, 5' -> 3' (%)", y = "Fraction of gene's intronic reads (1 = uniform)",
       title = "Gene-normalised, length-scaled profile") + theme_pub()
fig2 <- p2a / p2b + plot_annotation(tag_levels = "A")
ggsave(file.path(OUT_DIR, "Fig2_intronic_read_metaprofiles.pdf"), fig2, width = 13, height = 8)
ggsave(file.path(OUT_DIR, "Fig2_intronic_read_metaprofiles.png"), fig2, width = 13, height = 8, dpi = 300)

## ---- Fig 3: per-gene tracks (intronic reads, 5'->3', transcription left->right) ----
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
  xtx <- if (g$strand == "+") (mid - g$start) / 1e3 else (g$end - mid) / 1e3   # kb from TSS, along transcription
  dt <- rbindlist(lapply(samples, function(s) {
    cnt <- BRGenomics::getCountsByRegions(reads_list[[s]], bins, ncores = 1)
    data.table(sample = s, condition = as.character(ss$condition[ss$sample == s]), x = xtx, intr_bp = intr_bp,
               dens = ifelse(intr_bp >= MIN_BIN_INTRON_FRAC * TRACK_BIN_BP, cnt / intr_bp * 1e3 / lib_M[s], NA_real_))
  }))
  dt <- dt[!is.na(dens)]
  dm <- dt[, .(dens = mean(dens)), by = .(condition, x)]
  # exons and proximal window (in transcription coordinates)
  ex <- reduce(ann$exons[ann$exons$gene_id == gid])
  tr <- function(gr) { a <- if (g$strand == "+") (start(gr) - g$start) / 1e3 else (g$end - end(gr)) / 1e3
                       b <- if (g$strand == "+") (end(gr) - g$start) / 1e3 else (g$end - start(gr)) / 1e3
                       data.frame(xmin = a, xmax = b) }
  pw <- tr(prox_gr[prox_gr$gene_id == gid])
  p <- ggplot() +
    geom_rect(data = pw, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf), fill = "goldenrod", alpha = 0.25) +
    geom_line(data = dt, aes(x, dens, group = sample, colour = condition), alpha = 0.35, linewidth = 0.3) +
    geom_line(data = dm, aes(x, dens, colour = condition), linewidth = 0.9) +
    scale_colour_manual(values = COND_COLS, name = NULL) +
    labs(y = "Intronic reads / kb / M", x = NULL, title = sprintf("%s (%s, %s strand)", g$gene_name, gid, g$strand),
         subtitle = sprintf("delta log2 iPI = %.2f, padj = %s; group: %s",
                            res_tbl[gene_id == gid, delta_log2_iPI], signif(res_tbl[gene_id == gid, padj], 2), gene_group[[gid]]),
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

## ---- Fig 4: nascent (intronic) vs mature (exonic) change -------------------------
# Points on the diagonal: mRNA changes are explained by transcription changes.
# Off-diagonal (e.g. intronic unchanged/up but exonic down) suggests post-transcriptional
# regulation. Colour = delta iPI, linking pausing-like changes to the transcription output.
if (!is.null(nasc_tbl)) {
  nt <- nasc_tbl[is.finite(intronic_log2FC) & is.finite(exonic_log2FC)]
  cors <- nt[, .(rho = cor(exonic_log2FC, intronic_log2FC, method = "spearman"), n = .N), by = group]
  nt[, group_lab := sprintf("%s (n=%d, rho=%.2f)", group, cors$n[match(group, cors$group)], cors$rho[match(group, cors$group)])]
  p4a <- ggplot(nt[!is.na(delta_log2_iPI)], aes(exonic_log2FC, intronic_log2FC, colour = pmax(pmin(delta_log2_iPI, 1.5), -1.5))) +
    geom_hline(yintercept = 0, colour = "grey60") + geom_vline(xintercept = 0, colour = "grey60") + geom_abline(linetype = 2) +
    geom_point(size = 0.8, alpha = 0.7) + facet_wrap(~group_lab) +
    scale_colour_gradient2(low = "#2E86C1", mid = "grey85", high = "#C0392B", name = "delta log2 iPI") +
    labs(x = sprintf("Exonic (mature mRNA) log2FC %s/%s", TREATMENT_LABEL, CONTROL_LABEL),
         y = "Intronic (nascent) log2FC", title = "Transcription vs steady-state RNA change") + theme_pub()
  p4b <- ggplot(nt[!is.na(delta_log2_iPI)], aes(delta_log2_iPI, exonic_log2FC - intronic_log2FC, colour = group)) +
    geom_hline(yintercept = 0, colour = "grey60") + geom_vline(xintercept = 0, colour = "grey60") +
    geom_point(size = 0.8, alpha = 0.6) + geom_smooth(method = "lm", se = FALSE, linewidth = 0.6) +
    scale_colour_manual(values = GROUP_COLS, name = NULL) + coord_cartesian(xlim = ylim_b) +
    labs(x = xlab_d, y = "Exonic - intronic log2FC (>0: mRNA up relative to transcription)",
         title = "Does iPI change relate to RNA buffering?") + theme_pub()
  fig4 <- p4a / p4b + plot_annotation(tag_levels = "A")
  ggsave(file.path(OUT_DIR, "Fig4_nascent_vs_mature.pdf"), fig4, width = 11, height = 10)
  ggsave(file.path(OUT_DIR, "Fig4_nascent_vs_mature.png"), fig4, width = 11, height = 10, dpi = 300)
}

writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
msg("Done. Results in: ", normalizePath(OUT_DIR))

