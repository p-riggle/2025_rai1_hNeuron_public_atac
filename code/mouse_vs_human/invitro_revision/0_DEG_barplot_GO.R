#!/usr/bin/env Rscript
# =============================================================================
# DESeq2 differential expression: KO vs WT at day 8 and day 12
# + up/down barplot + GO Cellular Component enrichment (up and down genes)
#
# Design: ~ condition, where condition = genotype_timepoint (e.g. ko_d8, wt_d12)
#         (no genotype x time interaction term)
# Contrasts: ko_d8 vs wt_d8, ko_d12 vs wt_d12  (positive log2FC = higher in KO)
#
# Usage:  Rscript deseq2_ko_vs_wt_d8_d12.R
# Edit only the CONFIG section below.
# =============================================================================

# ------------------------------- CONFIG --------------------------------------
cfg <- list(
  # Input / output
  counts_file = "data/mouse_vs_human/gene_expected_count.tsv",   # RSEM gene-level expected counts
  out_dir     = "results/mouse_vs_human/invitro/0_DEG_barplot_GO",

  # Explicit list of samples used for the ENTIRE analysis (all others are ignored)
  samples = c(
    "kasper_rai1ko_clone2_d8",  "kasper_rai1ko_clone4_d8",  "kasper_rai1ko_clone6_d8",
    "kasper_rai1ko_clone2_d12", "kasper_rai1ko_clone4_d12", "kasper_rai1ko_clone6_d12",
    "kasper_rai1wt_clone1_d8",  "kasper_rai1wt_clone5_d8",  "kasper_rai1wt_clone8_d8",
    "kasper_rai1wt_clone1_d12", "kasper_rai1wt_clone5_d12", "kasper_rai1wt_clone8_d12"
  ),

  # Regex (matched against sample names) used to assign genotype
  ko_pattern  = "rai1ko",
  wt_pattern  = "rai1wt",

  # Timepoints to compare (must match the "_d<number>" suffix in sample names)
  timepoints  = c(8, 12),

  # Pre-filtering: keep genes with >= min_count total reads in >= min_samples samples
  min_count   = 0,
  min_samples = 2,

  # Significance / effect size thresholds for calling up / down genes
  pval_cutoff = 0.05,
  use_padj    = TRUE,    # FALSE = raw p-value; TRUE = adjusted p-value
  lfc_cutoff  = 0,        # |log2FC| > this

  # Optional: apply apeglm/normal shrinkage to the LFCs (leave FALSE
  # since the log2FC threshold is applied to the results)
  shrink_lfc  = FALSE,

  # GO analysis
  run_go      = TRUE,
  orgdb       = "org.Mm.eg.db",   # mouse; use org.Hs.eg.db for human
  go_ont      = "CC",             # Cellular Component
  go_key_type = "ENSEMBL",        # IDs are ENSMUSG..., version suffix is stripped
  go_pcut     = 0.05,             # enrichment p/q cutoff
  go_padj_method = "BH",
  go_min_gs   = 2,
  go_max_gs   = 500,
  go_top_n    = 5,               # terms shown in each dotplot
  use_all_tested_as_universe = TRUE,

  # Plot colors
  col_up      = "#FFD700",        # yellow
  col_down    = "#1f2e93"         # blue
)
# -----------------------------------------------------------------------------

# ---- Packages ---------------------------------------------------------------
need_bioc <- c("DESeq2", "clusterProfiler", cfg$orgdb)
need_cran <- c("ggplot2", "dplyr", "readr", "tibble")

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
for (p in need_cran) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
for (p in need_bioc) if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p, ask = FALSE, update = FALSE)

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(tibble)
  if (cfg$run_go) {
    library(clusterProfiler)
    library(cfg$orgdb, character.only = TRUE)
  }
})

dir.create(cfg$out_dir, showWarnings = FALSE, recursive = TRUE)
go_dir <- file.path(cfg$out_dir, "GO_CC")
if (cfg$run_go) dir.create(go_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Load counts ------------------------------------------------------------
message("Reading counts: ", cfg$counts_file)
raw <- read_tsv(cfg$counts_file, show_col_types = FALSE)
counts <- as.data.frame(raw)
rownames(counts) <- counts$gene_id
counts$gene_id <- NULL

# ---- Build sample metadata from column names --------------------------------
missing_samples <- setdiff(cfg$samples, colnames(counts))
if (length(missing_samples) > 0) {
  stop("Samples not found in counts file: ", paste(missing_samples, collapse = ", "))
}

meta <- tibble(sample = cfg$samples) %>%
  mutate(
    day      = suppressWarnings(as.numeric(sub(".*_d([0-9]+)$", "\\1", sample))),
    genotype = case_when(
      grepl(cfg$ko_pattern, sample) ~ "ko",
      grepl(cfg$wt_pattern, sample) ~ "wt",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(genotype), day %in% cfg$timepoints) %>%
  mutate(
    condition = paste0(genotype, "_d", day)
  )

# Contrast levels (WT first so it is the reference)
cond_levels <- as.vector(rbind(paste0("wt_d", cfg$timepoints),
                               paste0("ko_d", cfg$timepoints)))
meta$condition <- factor(meta$condition, levels = cond_levels)
meta <- as.data.frame(meta)
rownames(meta) <- meta$sample

message("Samples used:")
print(table(meta$condition))
write_csv(meta, file.path(cfg$out_dir, "sample_metadata_used.csv"))

# Sanity check: every condition needs >= 2 samples
if (any(table(meta$condition) < 2)) {
  stop("At least one condition has fewer than 2 samples; check the patterns in cfg.")
}

# ---- DESeq2 -----------------------------------------------------------------
# RSEM expected counts are non-integer -> round
mat <- round(as.matrix(counts[, meta$sample]))
mode(mat) <- "integer"

dds <- DESeqDataSetFromMatrix(countData = mat, colData = meta, design = ~ condition)

keep <- rowSums(counts(dds) >= cfg$min_count) >= cfg$min_samples
dds  <- dds[keep, ]
message(sum(keep), " genes kept after filtering (of ", length(keep), ")")

dds <- DESeq(dds)

# Normalized counts + PCA for QC
write_csv(as_tibble(counts(dds, normalized = TRUE), rownames = "gene_id"),
          file.path(cfg$out_dir, "normalized_counts.csv"))
vsd <- vst(dds, blind = TRUE)
# PCA computed directly with prcomp on the top 500 most variable genes
# (avoids plotPCA(), whose arguments differ between DESeq2 versions)
vmat <- assay(vsd)
top  <- head(order(apply(vmat, 1, var), decreasing = TRUE), 500)
pc   <- prcomp(t(vmat[top, ]))
pv   <- round(100 * summary(pc)$importance[2, 1:2])
pca  <- data.frame(PC1 = pc$x[, 1], PC2 = pc$x[, 2],
                   condition = meta[colnames(vmat), "condition"],
                   sample = colnames(vmat))
p_pca <- ggplot(pca, aes(PC1, PC2, color = condition)) +
  geom_point(size = 3) +
  xlab(paste0("PC1: ", pv[1], "% variance")) +
  ylab(paste0("PC2: ", pv[2], "% variance")) +
  theme_bw(base_size = 13)
ggsave(file.path(cfg$out_dir, "PCA.pdf"), p_pca, width = 6.5, height = 5, dpi = 300)

# ---- Contrasts: KO vs WT at each timepoint ----------------------------------
res_list <- list()
for (tp in cfg$timepoints) {
  ko <- paste0("ko_d", tp)
  wt <- paste0("wt_d", tp)
  nm <- paste0("d", tp)
  message("Contrast: ", ko, " vs ", wt)

  res <- results(dds, contrast = c("condition", ko, wt))
  if (cfg$shrink_lfc) {
    res <- lfcShrink(dds, contrast = c("condition", ko, wt), res = res, type = "ashr")
  }
  tab <- as_tibble(as.data.frame(res), rownames = "gene_id") %>%
    mutate(gene_id_noversion = sub("\\..*$", "", gene_id))
  res_list[[nm]] <- tab
  write_csv(tab, file.path(cfg$out_dir, paste0("DESeq2_", ko, "_vs_", wt, ".csv")))
}

# ---- Call up / down genes ---------------------------------------------------
sig_col <- if (cfg$use_padj) "padj" else "pvalue"

call_dir <- function(tab) {
  tab %>%
    mutate(direction = case_when(
      !is.na(.data[[sig_col]]) & .data[[sig_col]] < cfg$pval_cutoff & log2FoldChange >  cfg$lfc_cutoff ~ "Up",
      !is.na(.data[[sig_col]]) & .data[[sig_col]] < cfg$pval_cutoff & log2FoldChange < -cfg$lfc_cutoff ~ "Down",
      TRUE ~ "NS"
    ))
}
res_list <- lapply(res_list, call_dir)

for (nm in names(res_list)) {
  write_csv(filter(res_list[[nm]], direction != "NS"),
            file.path(cfg$out_dir, paste0("DEGs_", nm, ".csv")))
}

# ---- Barplot: number of up / down genes per timepoint -----------------------
counts_df <- bind_rows(lapply(names(res_list), function(nm) {
  res_list[[nm]] %>%
    filter(direction != "NS") %>%
    count(direction) %>%
    mutate(timepoint = nm)
})) %>%
  tidyr::complete(timepoint = names(res_list), direction = c("Down", "Up"),
                  fill = list(n = 0)) %>%
  mutate(direction = factor(direction, levels = c("Down", "Up")),
         timepoint = factor(timepoint, levels = names(res_list)))

write_csv(counts_df, file.path(cfg$out_dir, "DEG_counts.csv"))

thr_lab <- paste0(if (cfg$use_padj) "padj" else "p", " < ", cfg$pval_cutoff,
                  ", |log2FC| > ", cfg$lfc_cutoff)

p_bar <- ggplot(counts_df, aes(x = timepoint, y = n, fill = direction)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7, color = "black") +
  geom_text(aes(label = n), position = position_dodge(width = 0.8), vjust = -0.4, size = 4) +
  scale_fill_manual(values = c(Down = cfg$col_down, Up = cfg$col_up)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Timepoint", y = "Number of genes",
       title = "DEGs: KO vs WT", subtitle = thr_lab, fill = NULL) +
  theme_classic(base_size = 14)

ggsave(file.path(cfg$out_dir, "DEG_barplot.pdf"), p_bar, width = 5.5, height = 5)

# ---- GO Cellular Component enrichment ---------------------------------------
if (cfg$run_go) {
  for (nm in names(res_list)) {
    tab <- res_list[[nm]]
    universe <- if (cfg$use_all_tested_as_universe) {
      unique(tab$gene_id_noversion[!is.na(tab$pvalue)])
    } else NULL

    for (dir_name in c("Up", "Down")) {
      genes <- unique(tab$gene_id_noversion[tab$direction == dir_name])
      tag <- paste0(nm, "_", dir_name)
      message("GO ", cfg$go_ont, " for ", tag, " (", length(genes), " genes)")

      if (length(genes) < 5) {
        message("  too few genes, skipping")
        next
      }

      ego <- tryCatch(
        enrichGO(gene          = genes,
                 universe      = universe,
                 OrgDb         = get(cfg$orgdb),
                 keyType       = cfg$go_key_type,
                 ont           = cfg$go_ont,
                 pAdjustMethod = cfg$go_padj_method,
                 pvalueCutoff  = cfg$go_pcut,
                 qvalueCutoff  = cfg$go_pcut,
                 minGSSize     = cfg$go_min_gs,
                 maxGSSize     = cfg$go_max_gs,
                 readable      = TRUE),
        error = function(e) { message("  enrichGO failed: ", e$message); NULL })

      if (is.null(ego) || nrow(as.data.frame(ego)) == 0) {
        message("  no significant GO terms")
        next
      }

      write_csv(as_tibble(as.data.frame(ego)),
                file.path(go_dir, paste0("GO_", cfg$go_ont, "_", tag, ".csv")))

      p_go <- dotplot(ego, showCategory = cfg$go_top_n) +
        ggtitle(paste0("GO ", cfg$go_ont, ": ", dir_name, " in KO vs WT, ", nm)) +
        theme(axis.text.y = element_text(size = 10))
      ggsave(file.path(go_dir, paste0("GO_", cfg$go_ont, "_", tag, "_dotplot.pdf")),
             p_go, width = 8, height = 6, dpi = 300)
    }
  }
}

message("Done. Results in: ", normalizePath(cfg$out_dir))