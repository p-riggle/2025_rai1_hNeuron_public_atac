#!/usr/bin/env Rscript
# 1_PCA_pseudoday_cn.R
#
# Human counterpart of code/mouse_vs_human/1_PCA_rai1_invitro_pseudoday.R for the dual-SMAD
# cortical neuron (cn_rnaseq) RAI1 time course (WT / het / KO; d0, d20, d34, d60).
#
# Differences from the mouse script:
#  * One dataset (one lab, one batch), so there is no batch correction.
#  * The WT time course is part of the same experiment (there is no independent WT series
#    like Kasper Phf14), so the pseudo-day regression is fitted with leave-one-replicate-out:
#    each WT sample is predicted by a model that did not see it. Without this, WT would be
#    predicted more accurately than KO/het just because it was the training data.
#  * Het is kept as a third genotype (dose response).
#  * Acceleration is also reported as % of the WT time course (delta_day / (last - first day))
#    so that it can be compared with the mouse (12-day) course.
#
# Run from the project root: Rscript code/cn_rnaseq/acceleration/1_PCA_pseudoday_cn.R

suppressPackageStartupMessages({
  library(DESeq2); library(ggplot2); library(dplyr); library(tibble); library(tidyr); library(patchwork)
})

cfg <- list(
  dataset   = "cn_rnaseq",
  label     = "Dual-SMAD cortical neurons",
  indir     = "data/cn_rnaseq/acceleration",
  outdir    = "results/cn_rnaseq/acceleration/1_PCA",
  n_top     = 2000,   # most variable genes used for PCA
  n_pc      = 3,      # PCs used to predict day (4 time points -> keep the model small)
  min_count = 10, min_samples = 3
)
dir.create(cfg$outdir, recursive = TRUE, showWarnings = FALSE)
geno_cols <- c(WT = "grey30", RAI1_HET = "darkorange", RAI1_KO = "firebrick")
set.seed(1)

## ---- 1. Load ------------------------------------------------------------------------------------
cnt  <- as.matrix(read.delim(file.path(cfg$indir, "gene_expected_count.tsv"), row.names = 1, check.names = FALSE))
meta <- read.delim(file.path(cfg$indir, "sample_metadata.tsv"), stringsAsFactors = FALSE)
meta <- meta[match(colnames(cnt), meta$sample), ]
stopifnot(!anyNA(meta$sample))
meta$genotype <- factor(meta$genotype, levels = names(geno_cols))
days <- sort(unique(meta$day)); span <- diff(range(days))
print(table(meta$genotype, meta$day))

## ---- 2. Filter + VST ----------------------------------------------------------------------------
cnt  <- round(cnt)
keep <- rowSums(cnt >= cfg$min_count) >= cfg$min_samples
message(sum(keep), " genes kept after filtering")
dds <- DESeqDataSetFromMatrix(cnt[keep, ], colData = data.frame(row.names = meta$sample), design = ~ 1)
vsd <- assay(vst(dds, blind = TRUE))

## ---- 3. PCA -------------------------------------------------------------------------------------
v   <- apply(vsd, 1, var)
sel <- names(sort(v, decreasing = TRUE))[seq_len(min(cfg$n_top, length(v)))]
pca <- prcomp(t(vsd[sel, ]), center = TRUE, scale. = FALSE)
varexp <- 100 * pca$sdev^2 / sum(pca$sdev^2)
scores <- as_tibble(pca$x[, 1:6], rownames = "sample") %>% left_join(meta, by = "sample")

plot_pca <- function(pcs) {
  xs <- paste0("PC", pcs[1]); ys <- paste0("PC", pcs[2])
  ggplot(scores, aes(.data[[xs]], .data[[ys]], colour = factor(day), shape = genotype)) +
    geom_point(size = 3.5, stroke = 1) +
    scale_shape_manual(values = c(WT = 16, RAI1_HET = 17, RAI1_KO = 4)) +
    scale_colour_viridis_d(name = "Day") +
    labs(title = cfg$label, x = sprintf("%s (%.1f%%)", xs, varexp[pcs[1]]),
         y = sprintf("%s (%.1f%%)", ys, varexp[pcs[2]])) +
    theme_bw(base_size = 12)
}
ggsave(file.path(cfg$outdir, "pca.pdf"), plot_pca(c(1, 2)) + plot_pca(c(1, 3)) + plot_layout(guides = "collect"),
       width = 12, height = 5)
ggsave(file.path(cfg$outdir, "scree.pdf"),
       ggplot(tibble(PC = 1:10, var = varexp[1:10]), aes(factor(PC), var)) + geom_col() +
         labs(x = "PC", y = "% variance") + theme_bw(), width = 5, height = 4)
write.csv(scores, file.path(cfg$outdir, "pca_scores.csv"), row.names = FALSE)

## ---- 4. Pseudo-day (leave-one-replicate-out) ----------------------------------------------------
# Fold r: fit day ~ PC1..PCn on WT samples with rep != r, predict every sample with rep == r.
pcs <- paste0("PC", seq_len(cfg$n_pc))
scores$pseudo_day <- NA_real_
for (r in sort(unique(scores$rep))) {
  fit <- lm(reformulate(pcs, "day"), data = filter(scores, genotype == "WT", rep != r))
  idx <- scores$rep == r
  scores$pseudo_day[idx] <- predict(fit, newdata = scores[idx, ])
}
pd <- scores %>% mutate(delta_day = pseudo_day - day, delta_pct_course = 100 * delta_day / span)
write.csv(pd, file.path(cfg$outdir, "pseudo_day.csv"), row.names = FALSE)

p_pd <- ggplot(pd, aes(factor(day), pseudo_day, colour = genotype)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, position = position_dodge(0.75)) +
  geom_point(position = position_dodge(0.75), size = 2) +
  geom_hline(yintercept = days, linetype = "dotted", colour = "grey60") +
  scale_colour_manual(values = geno_cols) +
  labs(x = "Actual day", y = "PC-predicted day (pseudo-day)",
       title = paste(cfg$label, "- transcriptional age"),
       caption = "WT predicted leave-one-replicate-out") + theme_bw(base_size = 12)
ggsave(file.path(cfg$outdir, "pseudo_day.pdf"), p_pd, width = 7, height = 4.5)

## ---- 5. Stats: each mutant vs WT at each day ----------------------------------------------------
vs_wt <- function(df, value) {
  grid <- distinct(filter(df, genotype != "WT"), genotype, day) %>% arrange(genotype, day)
  bind_rows(lapply(seq_len(nrow(grid)), function(i) {
    mut <- df[[value]][df$genotype == grid$genotype[i] & df$day == grid$day[i]]
    wt  <- df[[value]][df$genotype == "WT" & df$day == grid$day[i]]
    tibble(genotype = as.character(grid$genotype[i]), day = grid$day[i],
           n_mut = length(mut), n_wt = length(wt), mean_WT = mean(wt), mean_mut = mean(mut),
           diff = mean(mut) - mean(wt), p_ttest = t.test(mut, wt)$p.value)
  }))
}
stats <- vs_wt(pd, "pseudo_day") %>%
  mutate(diff_pct_course = 100 * diff / span, dataset = cfg$dataset,
         p_adj = p.adjust(p_ttest, "BH"))
print(as.data.frame(stats))
write.csv(stats, file.path(cfg$outdir, "pseudo_day_stats.csv"), row.names = FALSE)

# Per-PC shifts (is PC1, the differentiation axis, shifted in mutants?)
pc_stats <- bind_rows(lapply(c("PC1", "PC2", "PC3"), function(p) mutate(vs_wt(pd, p), PC = p)))
write.csv(pc_stats, file.path(cfg$outdir, "pc_mut_vs_wt_stats.csv"), row.names = FALSE)

ld <- as_tibble(pca$rotation[, 1:3], rownames = "gene_id") %>%
  left_join(read.delim(file.path(cfg$indir, "gene_annotation.tsv")), by = "gene_id")
write.csv(ld %>% arrange(desc(abs(PC1))), file.path(cfg$outdir, "pca_loadings.csv"), row.names = FALSE)

sessionInfo()
