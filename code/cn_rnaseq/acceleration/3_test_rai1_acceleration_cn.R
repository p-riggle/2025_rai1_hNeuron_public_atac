#!/usr/bin/env Rscript
# 3_test_rai1_acceleration_cn.R
#
# Tests whether RAI1 KO (and het) dual-SMAD cortical neurons are transcriptionally ahead of (or
# behind) WT along the WT differentiation trajectory defined in script 2.
#
# For each leave-one-replicate-out fold r (modules from WT rep != r, applied to samples with rep == r):
#   * each module gene is z-scaled with the mean/sd of the training WT samples
#   * maturation score = mean z(increasing genes) - mean z(decreasing genes)
#   * module pseudo-day = the score mapped back onto the training-WT day axis by piecewise-linear
#     inverse interpolation of the WT day means (linear extrapolation beyond the first/last day)
# Every sample (including WT) is therefore scored with genes that were not selected using it.
#
# Read-outs (mutant vs WT at each day):
#   maturation score, up/down sub-scores, module pseudo-day, delta as % of the WT time course,
#   and gene-level concordance (are increasing genes higher and decreasing genes lower in mutant?).
#   acceleration_summary.csv uses species-neutral units for the mouse vs human comparison.
# Note: d0 is undifferentiated hESC; a shift there is a baseline difference, not acceleration.
#
# Run from the project root: Rscript code/cn_rnaseq/acceleration/3_test_rai1_acceleration_cn.R

suppressPackageStartupMessages({
  library(dplyr); library(tibble); library(tidyr); library(ggplot2); library(patchwork)
})

cfg <- list(
  dataset = "cn_rnaseq",
  label   = "Dual-SMAD cortical neurons",
  species = "human",
  infile  = "results/cn_rnaseq/acceleration/2_trajectory/modules_loro.rds",
  outdir  = "results/cn_rnaseq/acceleration/3_acceleration"
)
dir.create(cfg$outdir, recursive = TRUE, showWarnings = FALSE)
geno_cols <- c(WT = "grey30", RAI1_HET = "darkorange", RAI1_KO = "firebrick")

obj  <- readRDS(cfg$infile)
vsd  <- obj$vsd
meta <- obj$meta
days <- sort(unique(meta$day)); span <- diff(range(days))

## ---- score samples fold by fold -------------------------------------------------------------------
# Inverse of the piecewise-linear WT curve (score -> day). cummax keeps the curve monotone.
score_to_day <- function(s, wt_days, wt_means) {
  y <- cummax(wt_means) + seq_along(wt_means) * 1e-9
  inner <- approx(y, wt_days, xout = s, rule = 2)$y
  n <- length(y)
  lo <- wt_days[1] + (s - y[1]) * (wt_days[2] - wt_days[1]) / (y[2] - y[1])
  hi <- wt_days[n] + (s - y[n]) * (wt_days[n] - wt_days[n - 1]) / (y[n] - y[n - 1])
  ifelse(s < y[1], lo, ifelse(s > y[n], hi, inner))
}

scored <- list(); gene_level <- list()
for (f in names(obj$modules_loro)) {
  r    <- as.integer(sub("rep", "", f))
  m    <- obj$modules_loro[[f]]
  tr   <- meta %>% filter(genotype == "WT", rep != r)
  te   <- meta %>% filter(rep == r)
  up   <- m$gene_id[m$direction == "increasing"]
  down <- m$gene_id[m$direction == "decreasing"]

  mu <- rowMeans(vsd[m$gene_id, tr$sample]); sdv <- apply(vsd[m$gene_id, tr$sample], 1, sd)
  z  <- (vsd[m$gene_id, , drop = FALSE] - mu) / sdv
  sc <- tibble(sample = colnames(z),
               up_score   = colMeans(z[up, , drop = FALSE]),
               down_score = colMeans(z[down, , drop = FALSE])) %>%
    mutate(score = up_score - down_score)

  wt_curve <- sc %>% filter(sample %in% tr$sample) %>% left_join(tr, by = "sample") %>%
    group_by(day) %>% summarise(score = mean(score), .groups = "drop") %>% arrange(day)

  scored[[f]] <- sc %>% filter(sample %in% te$sample) %>% left_join(te, by = "sample") %>%
    mutate(module_pseudo_day = score_to_day(score, wt_curve$day, wt_curve$score),
           fold = f, n_up = length(up), n_down = length(down))

  # Gene level: held-out mutant rep r vs held-out WT rep r, signed so that + = "more mature"
  sgn <- ifelse(m$direction == "increasing", 1, -1)
  for (d in days) {
    wt_s <- te$sample[te$genotype == "WT" & te$day == d]
    for (g in setdiff(unique(te$genotype), "WT")) {
      mu_s <- te$sample[te$genotype == g & te$day == d]
      if (length(wt_s) == 0 || length(mu_s) == 0) next
      diff <- rowMeans(vsd[m$gene_id, mu_s, drop = FALSE]) - rowMeans(vsd[m$gene_id, wt_s, drop = FALSE])
      gene_level[[length(gene_level) + 1]] <- tibble(fold = f, genotype = g, day = d,
        gene_id = m$gene_id, direction = m$direction, signed_diff = diff * sgn)
    }
  }
}
pd <- bind_rows(scored) %>%
  mutate(genotype = factor(genotype, levels = names(geno_cols)),
         delta_day = module_pseudo_day - day, delta_pct_course = 100 * delta_day / span)
write.csv(pd, file.path(cfg$outdir, "module_scores.csv"), row.names = FALSE)

## ---- mutant vs WT at each day ---------------------------------------------------------------------
vs_wt <- function(df, value) {
  grid <- distinct(filter(df, genotype != "WT"), genotype, day) %>% arrange(genotype, day)
  bind_rows(lapply(seq_len(nrow(grid)), function(i) {
    mut <- df[[value]][df$genotype == grid$genotype[i] & df$day == grid$day[i]]
    wt  <- df[[value]][df$genotype == "WT" & df$day == grid$day[i]]
    tibble(metric = value, genotype = as.character(grid$genotype[i]), day = grid$day[i],
           n_mut = length(mut), n_wt = length(wt), mean_WT = mean(wt), mean_mut = mean(mut),
           diff = mean(mut) - mean(wt),
           p_ttest = tryCatch(t.test(mut, wt)$p.value, error = function(e) NA_real_))
  }))
}
stats <- bind_rows(lapply(c("score", "up_score", "down_score", "module_pseudo_day"), vs_wt, df = pd)) %>%
  group_by(metric) %>% mutate(p_adj = p.adjust(p_ttest, "BH")) %>% ungroup()
print(as.data.frame(stats))
write.csv(stats, file.path(cfg$outdir, "acceleration_stats.csv"), row.names = FALSE)

# Overall genotype effect on maturation score across differentiated days, adjusted for day
fit <- lm(score ~ genotype + factor(day), data = filter(pd, day > min(days)))
overall <- as_tibble(summary(fit)$coefficients, rownames = "term") %>% filter(grepl("^genotype", term))
print(overall)
write.csv(overall, file.path(cfg$outdir, "overall_genotype_effect_differentiated_days.csv"), row.names = FALSE)

## ---- gene-level concordance -----------------------------------------------------------------------
gl <- bind_rows(gene_level)
concord <- gl %>% group_by(genotype, day, fold) %>%
  summarise(mean_signed = mean(signed_diff), frac_concordant = mean(signed_diff > 0), .groups = "drop") %>%
  group_by(genotype, day) %>%
  summarise(mean_signed_diff = mean(mean_signed), frac_concordant = mean(frac_concordant),
            p_folds = tryCatch(t.test(mean_signed)$p.value, error = function(e) NA_real_),
            n_folds = n(), .groups = "drop")
print(as.data.frame(concord))
write.csv(concord, file.path(cfg$outdir, "gene_level_concordance.csv"), row.names = FALSE)

## ---- species-neutral summary for the mouse vs human comparison -----------------------------------
summ <- stats %>% filter(metric == "module_pseudo_day") %>%
  transmute(dataset = cfg$dataset, species = cfg$species, genotype, day,
            frac_course = (day - min(days)) / span,
            delta_pseudo_day = diff, delta_pct_course = 100 * diff / span, p_ttest, p_adj) %>%
  left_join(select(concord, genotype, day, frac_concordant), by = c("genotype", "day"))
write.csv(summ, file.path(cfg$outdir, "acceleration_summary.csv"), row.names = FALSE)

## ---- plots ----------------------------------------------------------------------------------------
box <- function(y, ylab) {
  ggplot(pd, aes(factor(day), .data[[y]], colour = genotype)) +
    geom_boxplot(outlier.shape = NA, width = 0.6, position = position_dodge(0.75)) +
    geom_point(position = position_dodge(0.75), size = 1.8) +
    scale_colour_manual(values = geno_cols) + labs(x = "Actual day", y = ylab) + theme_bw(base_size = 11)
}
p1 <- box("score", "Maturation score (up - down)")
p2 <- box("module_pseudo_day", "Module pseudo-day") +
  geom_hline(yintercept = days, linetype = "dotted", colour = "grey60")
p3 <- box("up_score", "Increasing-gene score")
p4 <- box("down_score", "Decreasing-gene score")
ggsave(file.path(cfg$outdir, "acceleration_scores.pdf"),
       (p1 + p2) / (p3 + p4) + plot_layout(guides = "collect") +
         plot_annotation(title = paste(cfg$label, "- RAI1 vs WT on the WT trajectory"),
                         caption = "Leave-one-replicate-out module scoring"),
       width = 11, height = 8)

p5 <- ggplot(gl, aes(factor(day), signed_diff, fill = genotype)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_boxplot(outlier.shape = NA, position = position_dodge(0.8)) +
  coord_cartesian(ylim = quantile(gl$signed_diff, c(0.02, 0.98))) +
  facet_wrap(~ direction) + scale_fill_manual(values = geno_cols) +
  labs(x = "Day", y = "Mutant - WT (VST), signed: + = more mature",
       title = "Gene-level shift of trajectory genes") + theme_bw(base_size = 11)
ggsave(file.path(cfg$outdir, "gene_level_concordance.pdf"), p5, width = 9, height = 4.5)

sessionInfo()
