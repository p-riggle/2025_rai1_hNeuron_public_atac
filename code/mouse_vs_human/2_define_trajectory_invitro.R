#!/usr/bin/env Rscript
# 1_define_trajectory_modules.R
#
# Replaces: 1_deseq2_kasper_january.R, 2_clustering_pc1genes_kasper_january(2).R, 3_GO_*_kasper_january.R
#
# Defines monotonically INCREASING (and DECREASING) differentiation-trajectory genes from an
# independent WT time course (Kasper Phf14 129-B13, d0/4/8/12) and runs GO on them.
# The Rai1 KO / WT clones are NOT used to pick genes, so script 2 tests them on genes chosen
# without them (the old workflow picked genes using the same WT d8/d12 clones it later used as control).
#
# Input : combined RSEM tables from the snakemake pipeline (combine_counts/)
# Output: <outdir>/modules.tsv, vst_kasper.rds (read by script 2), diagnostic plots, GO tables

suppressPackageStartupMessages({
  library(DESeq2); library(limma); library(dplyr); library(tibble); library(tidyr)
  library(ggplot2)
})

#only uncomment if running GO
#suppressPackageStartupMessages({
#   library(clusterProfiler); library(org.Mm.eg.db)
#})

## ---- settings ---------------------------------------------------------------------------------
root <- "data/mouse_vs_human" # move required data from 2025_rai1_hNeuron greatlakes to the root 
cfg <- list(
  count_file    = file.path(root, "gene_expected_count.tsv"),
  meta_file     = file.path(root, "sample_metadata.tsv"),
  annot_file    = file.path(root, "gene_annotation.tsv"),
  outdir        = "results/mouse_vs_human/invitro/2_trajectory",
  train_dataset = "kasper_phf14",   # WT time course used to DEFINE modules
  test_dataset  = "kasper_rai1",    # KO/WT clones, only used in script 2
  min_count     = 10, min_samples = 3,   # expression filter (counts >= min_count in >= min_samples samples)
  tol           = 0,  # largest allowed dip between consecutive time points (VST ~ log2 units)
  min_rise      = 1,     # required total change first -> last day (1 = 2-fold)
  fdr           = 0.05,  # limma linear-trend FDR
  run_go        = FALSE
)
dir.create(cfg$outdir, recursive = TRUE, showWarnings = FALSE)
strip_ver <- function(x) sub("\\.\\d+$", "", x)

## ---- load -------------------------------------------------------------------------------------
cnt   <- as.matrix(read.delim(cfg$count_file, row.names = 1, check.names = FALSE))
meta  <- read.delim(cfg$meta_file, stringsAsFactors = FALSE)
annot <- read.delim(cfg$annot_file, stringsAsFactors = FALSE)
meta  <- meta[match(colnames(cnt), meta$sample), ]
stopifnot(!anyNA(meta$sample))

# Kasper samples only (same lab / protocol / single-end); Hubbard is left out of this analysis
use  <- meta$dataset %in% c(cfg$train_dataset, cfg$test_dataset)
cnt  <- round(cnt[, use]); meta <- meta[use, ]
keep <- rowSums(cnt >= cfg$min_count) >= cfg$min_samples
message(sum(keep), " genes pass the expression filter")

# VST on the Kasper samples together, blind to genotype/day so it is on one common scale
dds <- DESeqDataSetFromMatrix(cnt[keep, ], colData = data.frame(row.names = meta$sample), design = ~ 1)
vsd <- assay(vst(dds, blind = TRUE))

## ---- monotone genes from the independent WT time course --------------------------------------
tr <- meta %>% filter(dataset == cfg$train_dataset, genotype == "WT")
x  <- vsd[, tr$sample]
days <- sort(unique(tr$day))

fit <- eBayes(lmFit(x, model.matrix(~ day, tr)))
tt  <- topTable(fit, coef = "day", number = Inf, sort.by = "none")   # logFC = VST change per day

gm <- sapply(days, function(d) rowMeans(x[, tr$day == d, drop = FALSE]))
colnames(gm) <- paste0("d", days)
steps <- gm[, -1, drop = FALSE] - gm[, -ncol(gm), drop = FALSE]      # change between consecutive days
total <- gm[, ncol(gm)] - gm[, 1]

direction <- case_when(
  rowSums(steps < -cfg$tol) == 0 & total >=  cfg$min_rise & tt$logFC > 0 & tt$adj.P.Val < cfg$fdr ~ "increasing",
  rowSums(steps >  cfg$tol) == 0 & total <= -cfg$min_rise & tt$logFC < 0 & tt$adj.P.Val < cfg$fdr ~ "decreasing",
  TRUE ~ NA_character_)

# Sanity check against the old approach: where do module genes sit on PC1 of the WT time course?
top_var <- names(sort(apply(x, 1, var), decreasing = TRUE))[seq_len(min(2000, nrow(x)))]
pc  <- prcomp(t(x[top_var, ]), center = TRUE, scale. = FALSE)
pc1 <- pc$rotation[, 1]; if (cor(pc$x[, 1], tr$day) < 0) pc1 <- -pc1
message(sprintf("PC1 explains %.1f%% of variance in the training WT time course", 100 * pc$sdev[1]^2 / sum(pc$sdev^2)))
pc1_rank <- match(rownames(x), names(sort(abs(pc1), decreasing = TRUE)))

mods <- tibble(gene_id = rownames(x), direction = direction, slope_per_day = tt$logFC,
               adj_p = tt$adj.P.Val, total_change = total, pc1_loading = unname(pc1[rownames(x)]),
               pc1_rank = pc1_rank) %>%
  bind_cols(as_tibble(gm)) %>%
  mutate(gene_id_nover = strip_ver(gene_id)) %>%
  left_join(annot, by = "gene_id") %>%
  filter(!is.na(direction)) %>%
  arrange(direction, desc(abs(slope_per_day)))

print(table(mods$direction))
stopifnot(nrow(mods) > 0)
message(sprintf("%.0f%% of module genes are among the top-2000 variable genes (PC1 loading available)",
                100 * mean(!is.na(mods$pc1_rank))))

write.table(mods, file.path(cfg$outdir, "modules.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Diagnostic: per-gene z-scored group means, median in red
g  <- gm[mods$gene_id, , drop = FALSE]
zg <- (g - rowMeans(g)) / apply(g, 1, sd)
plot_df <- as_tibble(zg, rownames = "gene_id") %>%
  pivot_longer(-gene_id, names_to = "day", values_to = "z") %>%
  mutate(day = as.numeric(sub("d", "", day))) %>%
  left_join(select(mods, gene_id, direction), by = "gene_id")
p <- ggplot(plot_df, aes(day, z, group = gene_id)) +
  geom_line(alpha = 0.05) +
  stat_summary(aes(group = 1), fun = median, geom = "line", colour = "firebrick", linewidth = 1.2) +
  facet_wrap(~ direction) + scale_x_continuous(breaks = days) +
  labs(x = "Day", y = "z-score (VST group mean)", title = "Trajectory modules (Phf14 WT time course)") +
  theme_bw()
ggsave(file.path(cfg$outdir, "module_lineplots.pdf"), p, width = 8, height = 4)

# Save the VST matrix and metadata for script 2
saveRDS(list(vsd = vsd, meta = meta, cfg = cfg), file.path(cfg$outdir, "vst_kasper.rds"))

## ---- GO enrichment (background = expressed genes, not all genes in the genome) ----------------
if (cfg$run_go) {
  sets     <- split(mods$gene_id_nover, mods$direction)
  universe <- unique(strip_ver(rownames(vsd)))
  for (ont in c("BP", "CC")) {
    ego <- tryCatch(
      compareCluster(sets, fun = "enrichGO", OrgDb = org.Mm.eg.db, keyType = "ENSEMBL", ont = ont,
                     universe = universe, pAdjustMethod = "BH", pvalueCutoff = 0.05,
                     qvalueCutoff = 0.2, readable = TRUE),
      error = function(e) { message("GO ", ont, " failed: ", conditionMessage(e)); NULL })
    res <- if (is.null(ego)) data.frame() else as.data.frame(ego)
    if (nrow(res) > 0) {
      write.csv(res, file.path(cfg$outdir, sprintf("GO_%s_modules.csv", ont)), row.names = FALSE)
      ggsave(file.path(cfg$outdir, sprintf("GO_%s_dotplot.pdf", ont)),
             dotplot(ego, showCategory = 8, title = paste("GO", ont)), width = 7, height = 8)
    } else message("No enriched GO ", ont, " terms")
  }
}
sessionInfo()