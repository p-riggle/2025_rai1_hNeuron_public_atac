#!/usr/bin/env Rscript
# 2_define_trajectory_cn.R
#
# Human counterpart of code/mouse_vs_human/2_define_trajectory_invitro.R for the dual-SMAD
# cortical neuron (cn_rnaseq) RAI1 time course.
#
# Defines monotonically INCREASING and DECREASING differentiation-trajectory genes from the WT
# time course (d0/20/34/60) with the same rules as the mouse script (limma linear trend FDR, total
# change >= min_rise, no step against the direction larger than tol), and runs GO on them.
#
# The mouse script picks genes from an independent WT series (Kasper Phf14). Here the only WT
# series is the WT control of the KO experiment, so to avoid selecting genes on the same samples
# that are later used as the comparison, modules are ALSO defined leave-one-replicate-out (LORO):
# fold r uses WT samples with rep != r and is applied in script 3 only to samples with rep == r.
#   modules.tsv       : all WT samples (for interpretation / GO / plotting)
#   modules_loro.rds  : per-fold modules + VST + metadata (read by script 3)
#
# Run from the project root: Rscript code/cn_rnaseq/acceleration/2_define_trajectory_cn.R

suppressPackageStartupMessages({
  library(DESeq2); library(limma); library(dplyr); library(tibble); library(tidyr); library(ggplot2)
})

cfg <- list(
  dataset     = "cn_rnaseq",
  label       = "Dual-SMAD cortical neurons",
  indir       = "data/cn_rnaseq/acceleration",
  outdir      = "results/cn_rnaseq/acceleration/2_trajectory",
  min_count   = 10, min_samples = 3,
  tol         = 0.25,  # largest allowed dip between consecutive time points (VST ~ log2 units)
  min_rise    = 1,     # required total change first -> last day (1 = 2-fold)
  fdr         = 0.05,
  go_keytype  = "SYMBOL",   # gene_id in this dataset is an HGNC symbol
  run_go      = TRUE
)
dir.create(cfg$outdir, recursive = TRUE, showWarnings = FALSE)

## ---- load + VST (all samples, blind, one common scale) ------------------------------------------
cnt   <- as.matrix(read.delim(file.path(cfg$indir, "gene_expected_count.tsv"), row.names = 1, check.names = FALSE))
meta  <- read.delim(file.path(cfg$indir, "sample_metadata.tsv"), stringsAsFactors = FALSE)
annot <- read.delim(file.path(cfg$indir, "gene_annotation.tsv"), stringsAsFactors = FALSE)
meta  <- meta[match(colnames(cnt), meta$sample), ]
stopifnot(!anyNA(meta$sample))

cnt  <- round(cnt)
keep <- rowSums(cnt >= cfg$min_count) >= cfg$min_samples
message(sum(keep), " genes pass the expression filter")
dds <- DESeqDataSetFromMatrix(cnt[keep, ], colData = data.frame(row.names = meta$sample), design = ~ 1)
vsd <- assay(vst(dds, blind = TRUE))

## ---- monotone module definition (same rules as the mouse script) --------------------------------
define_modules <- function(x, tr) {
  days <- sort(unique(tr$day))
  fit  <- eBayes(lmFit(x, model.matrix(~ day, tr)))
  tt   <- topTable(fit, coef = "day", number = Inf, sort.by = "none")
  gm   <- sapply(days, function(d) rowMeans(x[, tr$day == d, drop = FALSE]))
  colnames(gm) <- paste0("d", days)
  steps <- gm[, -1, drop = FALSE] - gm[, -ncol(gm), drop = FALSE]
  total <- gm[, ncol(gm)] - gm[, 1]
  direction <- case_when(
    rowSums(steps < -cfg$tol) == 0 & total >=  cfg$min_rise & tt$logFC > 0 & tt$adj.P.Val < cfg$fdr ~ "increasing",
    rowSums(steps >  cfg$tol) == 0 & total <= -cfg$min_rise & tt$logFC < 0 & tt$adj.P.Val < cfg$fdr ~ "decreasing",
    TRUE ~ NA_character_)
  tibble(gene_id = rownames(x), direction = direction, slope_per_day = tt$logFC,
         adj_p = tt$adj.P.Val, total_change = total) %>%
    bind_cols(as_tibble(gm)) %>%
    filter(!is.na(direction))
}

wt <- meta %>% filter(genotype == "WT")

# Full WT time course
mods <- define_modules(vsd[, wt$sample], wt) %>%
  left_join(annot, by = "gene_id") %>%
  arrange(direction, desc(abs(slope_per_day)))
print(table(mods$direction))
stopifnot(nrow(mods) > 0)
write.table(mods, file.path(cfg$outdir, "modules.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Leave-one-replicate-out folds
folds <- sort(unique(meta$rep))
mods_loro <- setNames(lapply(folds, function(r) {
  tr <- filter(wt, rep != r)
  define_modules(vsd[, tr$sample], tr) %>% select(gene_id, direction)
}), paste0("rep", folds))
loro_n <- bind_rows(lapply(names(mods_loro), function(f) count(mods_loro[[f]], direction) %>% mutate(fold = f)))
print(as.data.frame(loro_n))
jac <- sapply(mods_loro, function(m) {
  a <- paste(m$gene_id, m$direction); b <- paste(mods$gene_id, mods$direction)
  length(intersect(a, b)) / length(union(a, b))
})
message("Jaccard overlap of LORO modules with full modules: ", paste(round(jac, 2), collapse = ", "))
write.csv(loro_n, file.path(cfg$outdir, "modules_loro_sizes.csv"), row.names = FALSE)

saveRDS(list(vsd = vsd, meta = meta, modules = mods, modules_loro = mods_loro, cfg = cfg),
        file.path(cfg$outdir, "modules_loro.rds"))

## ---- diagnostic: z-scored WT group means, median in red -----------------------------------------
days <- sort(unique(wt$day))
gm_cols <- paste0("d", days)
g  <- as.matrix(mods[, gm_cols])
zg <- (g - rowMeans(g)) / apply(g, 1, sd)
plot_df <- as_tibble(zg) %>% mutate(gene_id = mods$gene_id, direction = mods$direction) %>%
  pivot_longer(all_of(gm_cols), names_to = "day", values_to = "z") %>%
  mutate(day = as.numeric(sub("d", "", day)))
p <- ggplot(plot_df, aes(day, z, group = gene_id)) +
  geom_line(alpha = 0.05) +
  stat_summary(aes(group = 1), fun = median, geom = "line", colour = "firebrick", linewidth = 1.2) +
  facet_wrap(~ direction) + scale_x_continuous(breaks = days) +
  labs(x = "Day", y = "z-score (VST group mean)", title = paste("Trajectory modules -", cfg$label, "WT")) +
  theme_bw()
ggsave(file.path(cfg$outdir, "module_lineplots.pdf"), p, width = 8, height = 4)

## ---- GO enrichment (background = expressed genes) -----------------------------------------------
if (cfg$run_go && !requireNamespace("clusterProfiler", quietly = TRUE)) {
  message("clusterProfiler not installed: skipping GO")
} else if (cfg$run_go) {
  suppressPackageStartupMessages({ library(clusterProfiler); library(org.Hs.eg.db) })
  sets     <- split(mods$gene_id, mods$direction)
  universe <- rownames(vsd)
  for (ont in c("BP", "CC")) {
    ego <- tryCatch(
      compareCluster(sets, fun = "enrichGO", OrgDb = org.Hs.eg.db, keyType = cfg$go_keytype, ont = ont,
                     universe = universe, pAdjustMethod = "BH", pvalueCutoff = 0.05,
                     qvalueCutoff = 0.2, readable = cfg$go_keytype != "SYMBOL"),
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
