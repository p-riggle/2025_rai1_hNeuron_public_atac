#!/usr/bin/env Rscript
# =====================================================================================
# Rai1 KO vs WT: PCA, WT-trajectory PC1 gene clustering, and KO/WT z-score boxplots
#
#   1. PCA of all samples (uncorrected and batch-corrected)
#   2. Top N PC1 genes from the WT-only trajectory -> k-means -> line plot
#   3. Rai1 KO vs WT z-score boxplot for the genes of each k-means cluster
#   4. Rai1 KO vs WT z-score boxplot for mouse orthologs of human cortical neuron cluster genes
#
# Usage: Rscript 1_PCA_trajectoryclustering_boxplot.R [counts.tsv] [outdir]
# (everything else is configured in the CONFIG block below)
# Needs: DESeq2, limma, ggplot2, dplyr, tibble, tidyr, patchwork
#        optional: biomaRt (ORTHO_METHOD = "biomart"), readxl (if F_HUMAN is .xlsx)
# Steps 3 and 4 z-score from a TPM spreadsheet (F_TPM) by default; see "TPM-based z-scoring"
# in CONFIG to switch either step back to VST values.
# =====================================================================================
# BiocManager::install("biomaRt")
BiocManager::install(c("clusterProfiler", "org.Mm.eg.db"))

suppressPackageStartupMessages({
  library(DESeq2); library(limma); library(ggplot2)
  library(dplyr); library(tibble); library(tidyr); library(patchwork)
})
#suppressPackageStartupMessages({ library(clusterProfiler); library(org.Mm.eg.db) })

## =====================================================================================
## CONFIG  (edit here)
## =====================================================================================
# ---- file paths ----
F_COUNT <- "data/mouse_vs_human/gene_expected_count.tsv"   # RSEM expected counts (gene_id + samples)
F_HUMAN <- "results/cn_rnaseq/cluster/sep/mh_ko_2026.04.13.txt"# human spreadsheet (.tsv/.csv/.xlsx): gene, cluster, ...
F_ORTHO <- NA   # only for ORTHO_METHOD = "file": table with columns human_symbol, mouse_ensembl
F_ANNOT <- NA   # only for ORTHO_METHOD = "case": tsv with columns gene_id, gene_name (mouse symbols)
OUTDIR  <- "results/mouse_vs_human/invitro/4_PCA_boxplots_zscore_alltimepoints"

# command line overrides: Rscript script.R counts.tsv outdir
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) F_COUNT <- args[1]
if (length(args) >= 2) OUTDIR  <- args[2]

# ---- sample selection ----
MAX_HUBBARD_DAY <- 24              # set to 15 to drop Hubbard d24, d29, d36
DROP_SAMPLES    <- character(0)     # any extra sample (column) names to exclude

# ---- PCA / filtering ----
N_TOP_PCA   <- 500   # most variable genes used for PCA
MIN_COUNT   <- 10     # gene filter: >= MIN_COUNT counts in >= MIN_SAMPLES samples
MIN_SAMPLES <- 3

# ---- WT trajectory (step 2) ----
USE_BATCH_CORRECTED <- TRUE   # TRUE = batch-corrected VST for steps 2-4, FALSE = uncorrected VST
TRAJECTORY_DATASETS <- c("kasper_wt", "kasper_rai1", "hubbard")  # WT samples from these datasets define PC1
N_PC1_GENES <- 300            # top genes by |PC1 loading|
K_CLUSTERS  <- 2              # k-means clusters

# ---- human -> mouse (step 4) ----
HUMAN_CLUSTER <- 3            # cluster of increasing human genes in the spreadsheet
ORTHO_METHOD  <- "biomart"    # "biomart" | "file" | "case" (case = match symbols ignoring case)
ONE2ONE_ONLY  <- TRUE         # biomart: keep only one-to-one orthologs

# ---- colours / shapes ----
# Day colours are assigned in order of timepoint (earliest -> latest):
# grey, blue, purple, red, then orange, gold, green, brown
DAY_PALETTE <- c("grey60", "cornflowerblue", "purple3", "red3",
                 "darkorange", "gold2", "forestgreen", "saddlebrown")
DATASET_BG  <- c(kasper_wt = "#fad492", kasper_rai1 = "#b3e7aa", hubbard = "#a8c4dd")  # square backgrounds
GENO_SHAPE  <- c(WT = 1, KO = 4)      # WT = open circle (O), KO = X
BG_SIZE <- 7; FG_SIZE <- 3.6

# ---- GO config ----
GO_ONTOLOGY      <- "CC"    # cellular component
GO_PADJ_CUTOFF   <- 0.05    # BH-adjusted p-value cutoff for terms
GO_TOP_TERMS     <- 5       # max terms shown per cluster (ranked by p.adjust)
GO_N_GENES_SHOWN <- 4       # genes listed under each GO term in the figure
GO_MIN_GS        <- 10      # min / max GO term size
GO_MAX_GS        <- 500
GO_SIMPLIFY      <- FALSE   # TRUE = collapse redundant GO terms (clusterProfiler::simplify)

# ---- TPM-based z-scoring  ----
# Expression matrix used to z-score the Kasper Rai1 samples for the KO vs WT boxplots.
# "tpm" = TPM spreadsheet (F_TPM); "vst" = the (batch-corrected / uncorrected) VST values as before.
F_TPM                   <- "data/mouse_vs_human/gene_TPM.tsv"  # tab-separated: gene_id column (versioned Ensembl IDs OK) + one column per sample
ZSCORE_SOURCE_CLUSTERS  <- "tpm"   # step 3: WT-trajectory cluster boxplots
ZSCORE_SOURCE_ORTHOLOGS <- "tpm"   # step 4: mouse-ortholog boxplot
TPM_LOG2                <- TRUE    # TRUE = z-score log2(TPM + TPM_PSEUDOCOUNT); FALSE = z-score raw TPM
TPM_PSEUDOCOUNT         <- 0
ZSCORE_SCOPE            <- "all_pca_samples"  # "all_pca_samples" = z-score each gene across EVERY sample in the PCA
                                              #   (Kasper WT, Kasper Rai1 KO/WT, Hubbard up to MAX_HUBBARD_DAY / DROP_SAMPLES);
                                              # "rai1_only" = z-score across the Kasper Rai1 samples only (previous behaviour)
TPM_BATCH_CORRECT       <- TRUE    # batch-correct (dataset) the log2 TPM before z-scoring, same design as the VST correction
                                   # (requires TPM_LOG2 = TRUE). Only used when ZSCORE_SOURCE_* = "tpm".
# ZSCORE_SCOPE only sets which samples define each gene's mean and SD. The Rai1 KO vs WT
# boxes are always shown and are the only ones tested; the other WT timepoints are optional:
SHOW_OTHER_WT     <- TRUE                        # TRUE = also draw the other WT timepoints next to the Rai1 boxes
                                                 # (needs ZSCORE_SOURCE_* = "tpm" and ZSCORE_SCOPE = "all_pca_samples")
OTHER_WT_DATASETS <- c("kasper_wt", "hubbard")   # which WT datasets to draw; drop one to hide it
                                                 # (Hubbard days beyond MAX_HUBBARD_DAY are already excluded)
BOX_COLOURS <- c(`Kasper WT` = "#fad492", `Hubbard WT` = "#a8c4dd",   # same dataset colours as the PCA backgrounds
                 `Rai1 WT` = "grey70", `Rai1 KO` = "firebrick")
# Genes and samples are matched to the count matrix by Ensembl ID (version suffix ignored) and
# by column name, so the TPM file may have extra genes/samples. Only genes that passed the
# count filter are used, so the gene universe is identical for TPM and VST.

set.seed(1)
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

## =====================================================================================
## 1. Load counts, build metadata from column names, subset samples
## =====================================================================================
cnt <- as.matrix(read.delim(F_COUNT, check.names = FALSE, row.names = 1))

meta <- tibble(sample = colnames(cnt)) %>%
  mutate(
    day      = as.numeric(sub(".*_d(\\d+)$", "\\1", sample)),
    dataset  = case_when(
      grepl("^hubbard",     sample) ~ "hubbard",
      grepl("^kasper_rai1", sample) ~ "kasper_rai1",   # rai1ko_* and rai1wt_* clones
      TRUE                          ~ "kasper_wt"),
    genotype = ifelse(grepl("rai1ko", sample), "KO", "WT"),
    group    = paste0(genotype, "_d", day)
  ) %>%
  column_to_rownames("sample")
meta <- meta[colnames(cnt), ]

keep_s <- !(meta$dataset == "hubbard" & meta$day > MAX_HUBBARD_DAY) &
          !(rownames(meta) %in% DROP_SAMPLES)
cnt  <- cnt[, keep_s, drop = FALSE]
meta <- meta[keep_s, , drop = FALSE]
meta$dataset  <- droplevels(factor(meta$dataset, levels = c("kasper_wt", "kasper_rai1", "hubbard")))
meta$genotype <- factor(meta$genotype, levels = c("WT", "KO"))
print(table(meta$dataset, meta$group))

## day colours by rank of timepoint (so grey/blue/purple/red stay the first four timepoints)
all_days  <- sort(unique(meta$day))
pal       <- if (length(all_days) <= length(DAY_PALETTE)) DAY_PALETTE else
             colorRampPalette(DAY_PALETTE)(length(all_days))
day_cols  <- setNames(pal[seq_along(all_days)], as.character(all_days))

## =====================================================================================
## 2. Filter + variance-stabilise
## =====================================================================================
cnt  <- round(cnt)
cnt  <- cnt[rowSums(cnt >= MIN_COUNT) >= MIN_SAMPLES, ]
message(sprintf("%d genes kept after filtering", nrow(cnt)))

dds <- DESeqDataSetFromMatrix(cnt, colData = meta, design = ~ 1)
vsd <- assay(vst(dds, blind = TRUE))

## =====================================================================================
## 3. Batch correction (batch = dataset, protect genotype x day group)
## =====================================================================================
# Hubbard d0/d4/d8 overlap Kasper WT d0/d4/d8, and Kasper WT d8/d12 overlap the Rai1 WT
# clones, so all dataset terms are estimable. Hubbard-only late days (d15+) are protected
# by the group term, so they are not distorted.
design <- model.matrix(~ group, data = meta)
if (nlevels(meta$dataset) > 1) {
  bmat <- model.matrix(~ dataset, data = meta)[, -1, drop = FALSE]
  rk   <- qr(cbind(design, bmat))$rank
  message("Rank of design+batch: ", rk, " of ", ncol(design) + ncol(bmat))
  if (rk < ncol(design) + ncol(bmat))
    warning("Some batch terms are not estimable and will be left uncorrected.")
  vsd_bc <- removeBatchEffect(vsd, batch = meta$dataset, design = design)
} else {
  message("Only one dataset present: no batch correction applied.")
  vsd_bc <- vsd
}

## =====================================================================================
## 4. PCA helpers
## =====================================================================================
run_pca <- function(mat, n_top = N_TOP_PCA) {
  v   <- apply(mat, 1, var)
  sel <- names(sort(v, decreasing = TRUE))[seq_len(min(n_top, length(v)))]
  p   <- prcomp(t(mat[sel, ]), center = TRUE, scale. = FALSE)
  npc <- min(6, ncol(p$x))
  list(pca = p,
       scores = as_tibble(p$x[, 1:npc], rownames = "sample") %>%
         left_join(rownames_to_column(meta, "sample"), by = "sample"),
       varexp = 100 * p$sdev^2 / sum(p$sdev^2))
}

# colour = day; shape = genotype (WT = O, KO = X); square background = dataset
plot_pca <- function(res, title, pcs = c(1, 2)) {
  xs <- paste0("PC", pcs[1]); ys <- paste0("PC", pcs[2])
  sc <- res$scores %>% mutate(day_f = factor(day, levels = all_days))
  ggplot(sc, aes(.data[[xs]], .data[[ys]])) +
    geom_point(aes(fill = dataset), shape = 22, size = BG_SIZE, colour = "grey60", stroke = 0.3) +
    geom_point(aes(colour = day_f, shape = genotype), size = FG_SIZE, stroke = 1.3) +
    scale_fill_manual(values = DATASET_BG, name = "Dataset", drop = FALSE) +
    scale_colour_manual(values = day_cols, name = "Day") +
    scale_shape_manual(values = GENO_SHAPE, name = "Genotype") +
    guides(colour = guide_legend(override.aes = list(shape = 16, size = 3)),
           fill   = guide_legend(override.aes = list(size = 5))) +
    labs(title = title,
         x = sprintf("%s (%.1f%%)", xs, res$varexp[pcs[1]]),
         y = sprintf("%s (%.1f%%)", ys, res$varexp[pcs[2]])) +
    theme_bw(base_size = 12)
}

## =====================================================================================
## STEP 1. PCA of all samples
## =====================================================================================
pca_raw <- run_pca(vsd)
pca_bc  <- run_pca(vsd_bc)

ggsave(file.path(OUTDIR, "pca_raw_vs_batchcorrected.pdf"),
       plot_pca(pca_raw, "Uncorrected") + plot_pca(pca_bc, "Batch-corrected (dataset)") +
         plot_layout(guides = "collect"), width = 14, height = 6)
ggsave(file.path(OUTDIR, "pca_PC1_PC3.pdf"),
       plot_pca(pca_raw, "Uncorrected", c(1, 3)) + plot_pca(pca_bc, "Batch-corrected", c(1, 3)) +
         plot_layout(guides = "collect"), width = 14, height = 6)
write.csv(pca_raw$scores, file.path(OUTDIR, "pca_scores_raw.csv"), row.names = FALSE)
write.csv(pca_bc$scores,  file.path(OUTDIR, "pca_scores_batchcorrected.csv"), row.names = FALSE)

scree <- bind_rows(
  tibble(PC = 1:10, var = pca_raw$varexp[1:10], set = "Uncorrected"),
  tibble(PC = 1:10, var = pca_bc$varexp[1:10],  set = "Batch-corrected"))
ggsave(file.path(OUTDIR, "scree.pdf"),
       ggplot(scree, aes(factor(PC), var, fill = set)) + geom_col(position = "dodge") +
         labs(x = "PC", y = "% variance", fill = NULL) + theme_bw(), width = 6, height = 4)

## =====================================================================================
## STEP 2. Top PC1 genes from the WT-only trajectory -> k-means -> line plot
## =====================================================================================
expr <- if (USE_BATCH_CORRECTED) vsd_bc else vsd
message("Steps 2-4 use ", if (USE_BATCH_CORRECTED) "BATCH-CORRECTED" else "UNCORRECTED", " expression")

wt_samples <- rownames(meta)[meta$genotype == "WT" & meta$dataset %in% TRAJECTORY_DATASETS]
meta_wt    <- meta[wt_samples, ]
wt_expr    <- expr[, wt_samples]

pca_wt <- run_pca(wt_expr)
ggsave(file.path(OUTDIR, "pca_WT_only.pdf"), plot_pca(pca_wt, "WT samples only"), width = 7.5, height = 6)

top_genes <- names(sort(abs(pca_wt$pca$rotation[, "PC1"]), decreasing = TRUE))[seq_len(N_PC1_GENES)]

# mean expression per day across WT samples, then z-score each gene across days
days     <- sort(unique(meta_wt$day))
day_mean <- sapply(days, function(d) rowMeans(wt_expr[top_genes, meta_wt$day == d, drop = FALSE]))
colnames(day_mean) <- days
z_day <- t(scale(t(day_mean)))
z_day <- z_day[complete.cases(z_day), , drop = FALSE]

km <- kmeans(z_day, centers = K_CLUSTERS, nstart = 50)

# order clusters by correlation with day and label them increasing / decreasing
cl_cor  <- sapply(seq_len(K_CLUSTERS), function(k) cor(colMeans(z_day[km$cluster == k, , drop = FALSE]), days))
cl_rank <- order(cl_cor, decreasing = TRUE)
cl_lab  <- sapply(seq_along(cl_rank), function(i) {
  k <- cl_rank[i]
  sprintf("Cluster %d (%s, n=%d)", i, ifelse(cl_cor[k] > 0, "increasing", "decreasing"), sum(km$cluster == k))
})
cluster_of <- setNames(factor(cl_lab[match(km$cluster, cl_rank)], levels = cl_lab), rownames(z_day))

clusters_df <- tibble(gene_id = names(cluster_of), cluster = cluster_of,
                      PC1_loading = pca_wt$pca$rotation[names(cluster_of), "PC1"])
write.csv(clusters_df, file.path(OUTDIR, "wt_pc1_top_genes_clusters.csv"), row.names = FALSE)

line_df <- as_tibble(z_day, rownames = "gene_id") %>%
  pivot_longer(-gene_id, names_to = "day", values_to = "z") %>%
  mutate(day = as.numeric(day), cluster = cluster_of[gene_id])

p_line <- ggplot(line_df, aes(day, z, group = gene_id)) +
  geom_line(alpha = 0.15, colour = "grey40") +
  stat_summary(aes(group = cluster), fun = mean, geom = "line", linewidth = 1.6, colour = "firebrick") +
  facet_wrap(~ cluster) +
  scale_x_continuous(breaks = days) +
  labs(x = "Day", y = "z-score (mean expression per day)",
       title = sprintf("Top %d WT PC1 genes (%s)", N_PC1_GENES,
                       if (USE_BATCH_CORRECTED) "batch-corrected" else "uncorrected")) +
  theme_bw(base_size = 12)
ggsave(file.path(OUTDIR, "wt_pc1_genes_kmeans_lineplot.pdf"), p_line, width = 4 * K_CLUSTERS + 1, height = 4.2)

## =====================================================================================
## STEPS 3 & 4 helpers: Rai1 KO vs WT z-scores (Kasper Rai1 dataset only)
## =====================================================================================
# Z-scores are computed per gene (VST: across the Kasper Rai1 samples; TPM: across the samples set by
# ZSCORE_SCOPE, by default every sample in the PCA), then only the Kasper Rai1 samples are kept and
# the clones are averaged per genotype x day so every point in the boxplot is one gene.
rai1_samples <- rownames(meta)[meta$dataset == "kasper_rai1"]
z_rai1_vst <- t(scale(t(expr[, rai1_samples])))

# TPM z-scores (only built if requested). Rows are named like rownames(expr) so gene_ids from
# the clusters / ortholog tables match directly.
z_rai1_tpm <- NULL
z_tpm_all  <- NULL   # z-scores for all PCA samples (filled below when scope = "all_pca_samples")
if (any(c(ZSCORE_SOURCE_CLUSTERS, ZSCORE_SOURCE_ORTHOLOGS) == "tpm")) {
  tpm <- as.matrix(read.delim(F_TPM, check.names = FALSE, row.names = 1))
  if (!ZSCORE_SCOPE %in% c("all_pca_samples", "rai1_only")) stop("ZSCORE_SCOPE must be 'all_pca_samples' or 'rai1_only'")
  # samples that define the z-score: every sample used in the PCA (columns of expr, i.e. after the
  # Hubbard day cutoff / DROP_SAMPLES), or the Rai1 samples only
  z_samples <- if (ZSCORE_SCOPE == "all_pca_samples") colnames(expr) else rai1_samples
  miss_s <- setdiff(z_samples, colnames(tpm))
  if (length(miss_s)) stop("Samples missing from TPM file: ", paste(miss_s, collapse = ", "))
  ix <- match(sub("\\..*$", "", rownames(expr)), sub("\\..*$", "", rownames(tpm)))
  message(sprintf("TPM: %d of %d filtered genes found in %s", sum(!is.na(ix)), nrow(expr), F_TPM))
  tpm_z <- tpm[ix[!is.na(ix)], z_samples, drop = FALSE]
  rownames(tpm_z) <- rownames(expr)[!is.na(ix)]
  if (TPM_LOG2) tpm_z <- log2(tpm_z + TPM_PSEUDOCOUNT)

  # batch correction of the TPM values with the same dataset batch / group design as the VST
  tpm_bc_done <- FALSE
  if (TPM_BATCH_CORRECT && ZSCORE_SCOPE == "all_pca_samples" && nlevels(meta$dataset) > 1) {
    if (!TPM_LOG2) stop("TPM_BATCH_CORRECT needs TPM_LOG2 = TRUE (batch correction must be done on a log scale)")
    stopifnot(identical(colnames(tpm_z), rownames(meta)))
    tpm_z <- removeBatchEffect(tpm_z, batch = meta$dataset, design = design)
    tpm_bc_done <- TRUE
  } else if (TPM_BATCH_CORRECT && ZSCORE_SCOPE == "rai1_only") {
    message("TPM_BATCH_CORRECT ignored: with ZSCORE_SCOPE = 'rai1_only' all samples are one dataset (a constant shift removed by z-scoring).")
  }
  message(sprintf("TPM z-scores: %d samples (%s), %s", ncol(tpm_z), ZSCORE_SCOPE,
                  ifelse(tpm_bc_done, "batch-corrected", "not batch-corrected")))

  z_tpm_all <- t(scale(t(tpm_z)))      # genes with zero variance become NaN and are dropped downstream
  z_rai1_tpm <- z_tpm_all[, rai1_samples, drop = FALSE]   # boxplots show Rai1 KO / WT clones only
  write.csv(as.data.frame(z_tpm_all) %>% rownames_to_column("gene_id"),
            file.path(OUTDIR, "tpm_zscores_all_samples.csv"), row.names = FALSE)
}
zscore_label <- function(src) {
  if (src == "tpm") sprintf("z-score of %s%s\n(across %s)",
                            ifelse(TPM_LOG2, sprintf("log2(TPM+%g)", TPM_PSEUDOCOUNT), "TPM"),
                            ifelse(TPM_BATCH_CORRECT && ZSCORE_SCOPE == "all_pca_samples" && TPM_LOG2, ", batch-corrected", ""),
                            ifelse(ZSCORE_SCOPE == "all_pca_samples", "all PCA samples", "Kasper Rai1 samples"))
  else "z-score of VST expression (across Kasper Rai1 samples)"
}
get_z <- function(src) {
  if (src == "tpm") z_rai1_tpm else if (src == "vst") z_rai1_vst
  else stop("ZSCORE_SOURCE must be 'tpm' or 'vst', got: ", src)
}

ko_wt_table <- function(gene_df, src) {   # gene_df: gene_id, cluster; src: "tpm" | "vst"
  z_rai1 <- get_z(src)
  g <- intersect(gene_df$gene_id, rownames(z_rai1))
  as_tibble(z_rai1[g, , drop = FALSE], rownames = "gene_id") %>%
    pivot_longer(-gene_id, names_to = "sample", values_to = "z") %>%
    left_join(rownames_to_column(meta, "sample"), by = "sample") %>%
    group_by(gene_id, genotype, day) %>%
    summarise(z = mean(z, na.rm = TRUE), .groups = "drop") %>%
    filter(is.finite(z)) %>%
    left_join(gene_df, by = "gene_id")
}

# Per-gene z-scores of the other WT samples (Kasper WT time course, Hubbard), averaged over
# replicates per dataset x day. Uses the same z-scores as the Rai1 samples (all PCA samples).
ko_wt_other_wt_table <- function(gene_df, src) {
  if (!SHOW_OTHER_WT) return(NULL)
  if (src != "tpm" || is.null(z_tpm_all) || ZSCORE_SCOPE != "all_pca_samples") {
    message("SHOW_OTHER_WT skipped: needs ZSCORE_SOURCE = 'tpm' and ZSCORE_SCOPE = 'all_pca_samples'")
    return(NULL)
  }
  s <- rownames(meta)[meta$genotype == "WT" & meta$dataset %in% intersect(OTHER_WT_DATASETS, c("kasper_wt", "hubbard")) &
                      rownames(meta) %in% colnames(z_tpm_all)]
  g <- intersect(gene_df$gene_id, rownames(z_tpm_all))
  as_tibble(z_tpm_all[g, s, drop = FALSE], rownames = "gene_id") %>%
    pivot_longer(-gene_id, names_to = "sample", values_to = "z") %>%
    left_join(rownames_to_column(meta, "sample"), by = "sample") %>%
    group_by(gene_id, dataset, day) %>%
    summarise(z = mean(z, na.rm = TRUE), .groups = "drop") %>%
    filter(is.finite(z)) %>%
    mutate(plot_group = ifelse(dataset == "hubbard", "Hubbard WT", "Kasper WT")) %>%
    left_join(gene_df, by = "gene_id")
}

ko_wt_plot <- function(tab, title, src, tab_other = NULL) {
  # statistics: Rai1 KO vs WT clones only (unchanged by the extra WT timepoints)
  # Statistics: Rai1 KO vs WT clones only
# BH correction performed separately within each cluster

stats <- tab %>%
  pivot_wider(names_from = genotype, values_from = z) %>%
  filter(!is.na(KO), !is.na(WT)) %>%
  group_by(cluster, day) %>%
  summarise(
    n_genes = n(),
    median_KO_minus_WT = median(KO - WT),
    p_wilcox_paired = suppressWarnings(
      wilcox.test(KO, WT, paired = TRUE)$p.value
    ),
    .groups = "drop"
  ) %>%
  group_by(cluster) %>%
  mutate(
    p_adj = p.adjust(p_wilcox_paired, method = "BH"),
    label = sprintf("FDR = %.2g", p_adj)
  ) %>%
  ungroup()

  plot_tab <- tab %>% mutate(plot_group = ifelse(genotype == "KO", "Rai1 KO", "Rai1 WT")) %>%
    select(gene_id, cluster, day, z, plot_group)
  if (!is.null(tab_other))
    plot_tab <- bind_rows(plot_tab, tab_other %>% select(gene_id, cluster, day, z, plot_group))
  grp_levels <- c("Kasper WT", "Hubbard WT", "Rai1 WT", "Rai1 KO")
  plot_tab$plot_group <- factor(plot_tab$plot_group, levels = grp_levels[grp_levels %in% plot_tab$plot_group])
  day_lv <- sort(unique(plot_tab$day))
  plot_tab$day_f <- factor(plot_tab$day, levels = day_lv)
  stats$day_f    <- factor(stats$day,    levels = day_lv)

  p <- ggplot(plot_tab, aes(day_f, z, fill = plot_group)) +
    geom_hline(yintercept = 0, linetype = "dotted", colour = "grey50") +
    geom_boxplot(outlier.shape = NA, width = 0.8, alpha = 0.85,
                 position = position_dodge2(preserve = "single")) +
    geom_text(data = stats, aes(day_f, Inf, label = label),
              inherit.aes = FALSE, vjust = 1.4, size = 3) +
    facet_wrap(~ cluster) +
    scale_fill_manual(values = BOX_COLOURS, name = NULL) +
    labs(x = "Day", y = zscore_label(src), title = title,
         caption = paste0("Each point = one gene (mean of replicates/clones). ",
                          "p-values: paired Wilcoxon, Rai1 KO vs Rai1 WT clones only.",
                          if (!is.null(tab_other)) " Other WT groups shown for reference (no test)." else "")) +
    theme_bw(base_size = 12)
  n_panels <- nlevels(factor(plot_tab$cluster))
  list(plot = p, stats = stats, width = max(5.5, (0.7 * length(day_lv) + 1.5) * n_panels + 1.5))
}

## =====================================================================================
## STEP 3. KO vs WT z-score boxplot for each WT-trajectory cluster
## =====================================================================================
res3 <- ko_wt_plot(ko_wt_table(clusters_df, ZSCORE_SOURCE_CLUSTERS),
                   "Rai1 KO vs WT: WT PC1-trajectory gene clusters", ZSCORE_SOURCE_CLUSTERS,
                   ko_wt_other_wt_table(clusters_df, ZSCORE_SOURCE_CLUSTERS))
ggsave(file.path(OUTDIR, "rai1_ko_vs_wt_trajectory_clusters_boxplot.pdf"),
       res3$plot, width = res3$width, height = 4.8)
write.csv(res3$stats, file.path(OUTDIR, "rai1_ko_vs_wt_trajectory_clusters_stats.csv"), row.names = FALSE)

## =====================================================================================
## STEP 4. KO vs WT z-score boxplot for mouse orthologs of human "increasing" genes
## =====================================================================================
read_table_any <- function(f) {
  if (grepl("\\.xlsx?$", f, ignore.case = TRUE)) {
    if (!requireNamespace("readxl", quietly = TRUE)) stop("Install readxl to read ", f)
    as.data.frame(readxl::read_excel(f))
  } else if (grepl("\\.csv$", f, ignore.case = TRUE)) {
    read.csv(f, check.names = FALSE)
  } else {
    read.delim(f, check.names = FALSE)   # a header one field shorter than the rows -> first column = row names
  }
}

human <- read_table_any(F_HUMAN)
h_genes <- unique(as.character(human$gene[as.character(human$cluster) == as.character(HUMAN_CLUSTER)]))
message(length(h_genes), " human genes in cluster ", HUMAN_CLUSTER)

expr_ids <- setNames(rownames(expr), sub("\\..*$", "", rownames(expr)))   # unversioned -> matrix rowname

get_orthologs <- function(h_genes) {
  if (ORTHO_METHOD == "biomart") {
    if (!requireNamespace("biomaRt", quietly = TRUE)) stop("Install biomaRt or set ORTHO_METHOD")
    cache <- file.path(OUTDIR, "human_mouse_orthologs_biomart.csv")
    if (file.exists(cache)) {
      bm <- read.csv(cache)
    } else {
      mart <- biomaRt::useEnsembl("ensembl", dataset = "hsapiens_gene_ensembl")
      bm_feat <- biomaRt::getBM(
        attributes = c("ensembl_gene_id", "hgnc_symbol"),
        filters = "hgnc_symbol",
        values = h_genes,
        mart = mart
      )
      bm_hom <- biomaRt::getBM(
        attributes = c("ensembl_gene_id",
                       "mmusculus_homolog_ensembl_gene",
                       "mmusculus_homolog_orthology_type"),
        filters = "ensembl_gene_id",
        values = unique(bm_feat$ensembl_gene_id),
        mart = mart
      )
      bm <- merge(bm_feat, bm_hom, by = "ensembl_gene_id")
      write.csv(bm, cache, row.names = FALSE)
    }
    bm <- bm %>% filter(mmusculus_homolog_ensembl_gene != "")
    if (ONE2ONE_ONLY) bm <- bm %>% filter(mmusculus_homolog_orthology_type == "ortholog_one2one")
    tibble(human_symbol = bm$hgnc_symbol, mouse_base = bm$mmusculus_homolog_ensembl_gene)
  } else if (ORTHO_METHOD == "file") {
    o <- read_table_any(F_ORTHO)
    tibble(human_symbol = o$human_symbol, mouse_base = sub("\\..*$", "", o$mouse_ensembl)) %>%
      filter(human_symbol %in% h_genes)
  } else if (ORTHO_METHOD == "case") {
    a <- read_table_any(F_ANNOT)
    tibble(human_symbol = h_genes[match(toupper(a$gene_name), toupper(h_genes))],
           mouse_base = sub("\\..*$", "", a$gene_id)) %>% filter(!is.na(human_symbol))
  } else stop("Unknown ORTHO_METHOD: ", ORTHO_METHOD)
}

ortho <- get_orthologs(h_genes) %>%
  mutate(gene_id = expr_ids[mouse_base]) %>%
  distinct(human_symbol, mouse_base, .keep_all = TRUE)
write.csv(ortho, file.path(OUTDIR, "human_cluster_mouse_orthologs.csv"), row.names = FALSE)

ortho_in <- ortho %>% filter(!is.na(gene_id)) %>% distinct(gene_id)
message(sprintf("%d human genes -> %d mouse orthologs -> %d present in filtered expression matrix",
                length(h_genes), n_distinct(ortho$mouse_base), nrow(ortho_in)))

lab4 <- sprintf("Mouse orthologs of human cluster %s (n=%d)", HUMAN_CLUSTER, nrow(ortho_in))
ortho_df <- ortho_in %>% mutate(cluster = factor(lab4))
res4 <- ko_wt_plot(ko_wt_table(ortho_df, ZSCORE_SOURCE_ORTHOLOGS),
                   "Rai1 KO vs WT: orthologs of genes increasing in human cortical neurons",
                   ZSCORE_SOURCE_ORTHOLOGS,
                   ko_wt_other_wt_table(ortho_df, ZSCORE_SOURCE_ORTHOLOGS))
ggsave(file.path(OUTDIR, "rai1_ko_vs_wt_human_cluster_orthologs_boxplot.pdf"),
       res4$plot, width = res4$width, height = 4.8)
write.csv(res4$stats, file.path(OUTDIR, "rai1_ko_vs_wt_human_cluster_orthologs_stats.csv"), row.names = FALSE)

## =====================================================================================
## STEP 5. GO cellular component enrichment of the WT-trajectory cluster 1 and 2 genes
## =====================================================================================
# Needs: BiocManager::install(c("clusterProfiler", "org.Mm.eg.db"))

strip_ver <- function(x) sub("\\..*$", "", x)
go_universe <- unique(strip_ver(rownames(expr)))                 # all genes passing the expression filter
pc1_abs <- setNames(abs(pca_wt$pca$rotation[, "PC1"]), strip_ver(rownames(pca_wt$pca$rotation)))

go_list <- lapply(levels(clusters_df$cluster), function(cl) {
  g   <- unique(strip_ver(clusters_df$gene_id[clusters_df$cluster == cl]))
  ego <- enrichGO(gene = g, universe = go_universe, OrgDb = org.Mm.eg.db, keyType = "ENSEMBL",
                  ont = GO_ONTOLOGY, pAdjustMethod = "BH", pvalueCutoff = GO_PADJ_CUTOFF,
                  qvalueCutoff = 1, minGSSize = GO_MIN_GS, maxGSSize = GO_MAX_GS)
  if (is.null(ego) || nrow(as.data.frame(ego)) == 0) return(NULL)
  if (GO_SIMPLIFY) ego <- simplify(ego)
  res <- as.data.frame(ego)
  res$cluster <- cl
  res
})
go_res <- bind_rows(go_list)

if (nrow(go_res) == 0) {
  message("No significant GO ", GO_ONTOLOGY, " terms for any cluster.")
} else {
  # first N genes per term: the term's cluster genes ranked by |PC1 loading| in the WT PCA
  all_ids <- unique(unlist(strsplit(go_res$geneID, "/")))
  sym     <- suppressMessages(mapIds(org.Mm.eg.db, keys = all_ids, column = "SYMBOL",
                                     keytype = "ENSEMBL", multiVals = "first"))
  sym[is.na(sym)] <- names(sym)[is.na(sym)]
  first_genes <- function(geneID) {
    ids <- strsplit(geneID, "/")[[1]]
    ids <- ids[order(-pc1_abs[ids])]
    paste(sym[head(ids, GO_N_GENES_SHOWN)], collapse = ", ")
  }

  go_plot_df <- go_res %>%
    mutate(cluster = factor(cluster, levels = levels(clusters_df$cluster)),
           GeneRatioNum = sapply(strsplit(GeneRatio, "/"), function(v) as.numeric(v[1]) / as.numeric(v[2])),
           genes_shown = sapply(geneID, first_genes),
           label = paste0(Description, "\n(", genes_shown, ")"),
           key = paste(cluster, ID)) %>%
    group_by(cluster) %>% slice_min(p.adjust, n = GO_TOP_TERMS, with_ties = FALSE) %>% ungroup() %>%
    arrange(cluster, GeneRatioNum) %>%
    mutate(key = factor(key, levels = key))

  write.csv(go_res %>% mutate(genes_shown = sapply(geneID, first_genes)),
            file.path(OUTDIR, sprintf("go_%s_trajectory_clusters.csv", GO_ONTOLOGY)), row.names = FALSE)

  p_go <- ggplot(go_plot_df, aes(GeneRatioNum, key, size = Count, colour = p.adjust)) +
    geom_point() +
    facet_grid(cluster ~ ., scales = "free_y", space = "free_y") +
    scale_y_discrete(labels = setNames(go_plot_df$label, as.character(go_plot_df$key))) +
    scale_colour_gradient(low = "firebrick", high = "dodgerblue3", name = "p.adjust") +
    scale_size_continuous(name = "Gene count") +
    labs(x = "Gene ratio", y = NULL,
         title = sprintf("GO %s enrichment of WT PC1-trajectory genes", GO_ONTOLOGY),
         caption = sprintf("Genes shown: first %d per term, ranked by |PC1 loading|", GO_N_GENES_SHOWN)) +
    theme_bw(base_size = 11) +
    theme(axis.text.y = element_text(size = 8, lineheight = 0.9))
  ggsave(file.path(OUTDIR, sprintf("go_%s_trajectory_clusters_dotplot.pdf", GO_ONTOLOGY)),
         p_go, width = 9, height = max(4, 0.55 * nrow(go_plot_df) + 2))
}

sessionInfo()