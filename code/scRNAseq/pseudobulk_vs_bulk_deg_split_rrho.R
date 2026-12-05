# ============================================================================
# pseudobulk_vs_bulk_deg_split_rrho.R
# ----------------------------------------------------------------------------
# Purpose
#   Follow-up to Fig2 of pseudobulk_vs_bulk_concordance.R (log2FC of the
#   all-cell scRNA-seq pseudobulk vs bulk RNA-seq, d20/d60, HET/KO vs WT).
#   In Fig2 the all-gene cloud is dominated by genes with no true genotype
#   effect, whose log2FCs are noise on both platforms; this pulls r and the OLS
#   slope toward 0. Three complementary analyses:
#
#   (a) DE-class split. Genes are classified by where they are DE (DESeq2
#       padj < 0.05): bulk only / pseudobulk only / both. Each class is shown in
#       its own column, and for each class we report the proportion of genes
#       whose log2FC has the same sign on both platforms (exact binomial test
#       vs 0.5, Clopper-Pearson 95% CI). Classes are NOT pooled into a single
#       regression: selecting on significance in one dataset inflates that
#       dataset's |log2FC| (winner's curse), so slopes within a class are
#       expected to be < 1 even under perfect agreement; the sign test is not
#       affected by this. "All bulk DEGs" and "all pseudobulk DEGs" (overlapping
#       sets) are also reported in the table.
#
#   (c) Rank correlation and errors-in-variables fits. Spearman rho (95% CI,
#       Fisher z with SE = sqrt(1.06/(n-3))) and, beside OLS, a Deming fit,
#       which allows for noise on BOTH axes. OLS of y on a noisy x is biased
#       toward 0 (regression dilution). Two Deming variants:
#         * TLS: error-variance ratio delta = 1 (orthogonal regression).
#         * Deming: delta = median(lfcSE_sc^2) / median(lfcSE_bulk^2) over the
#           genes of the panel, i.e. the ratio of the platforms' typical
#           sampling variances of log2FC.
#       Slope CIs: 1,000 bootstrap resamples of genes (percentile). Genes are
#       not independent, so these CIs are approximate (too narrow).
#       Caveat: Deming assumes y and x measure the SAME true effect plus noise;
#       real platform differences (cell loss in dissociation, probe vs read
#       capture) are not noise, so neither slope is an "agreement" estimate on
#       its own. Spearman rho and the sign test are the primary numbers.
#
#   (d) Rank-rank hypergeometric overlap (RRHO2-style; Plaisier et al. 2010,
#       Cahill et al. 2018). Threshold-free. Each platform's genes are ranked by
#       sign(log2FC) * -log10(p) (most up in mutant first). For every pair of
#       rank thresholds (i, j) on a grid, the overlap of the two gene lists
#       within each quadrant is tested by a one-sided hypergeometric test
#       (enrichment):
#         up/up      : bulk ranks 1..i  vs pseudobulk ranks 1..j
#         down/down  : bulk ranks i..N  vs pseudobulk ranks j..N
#         up/down, down/up : the discordant quadrants.
#       The quadrant boundaries are the sign changes of each ranking (as in
#       RRHO2). Heatmap value = -log10(p) of enrichment. Orientation is chosen
#       to match the scatter: x = bulk, right = up in mutant; y = pseudobulk,
#       top = up in mutant. Concordant signal is top-right (up/up) and
#       bottom-left (down/down). Benjamini-Yekutieli adjustment over all grid
#       cells (RRHO2 default) is reported for the best cell of each quadrant.
#       Genes in the best up/up and down/down overlaps are written to a table.
#
# Inputs (all inside this repository)
#   * data/scRNAseq/iwaselab/dds_d20, dds_d60
#       DESeqDataSets from code/scRNAseq/6_pseudobulk.R. Their raw counts are
#       the `cts` matrix (AggregateExpression by orig.ident x cell_type) split
#       by day. Summing the columns of each sample over cell types gives the
#       all-cell pseudobulk used for Fig2. (The `cts` file itself is not in the
#       repository.) Gene counts and Pearson r per panel are logged so they can
#       be checked against Fig2.
#   * results/cn_rnaseq/deseq2/rstbl_d{20,60}_wt.vs.{het,ko}.txt
#       Published bulk DESeq2 results; log2FoldChange = log2(mutant / WT).
#
# Pseudobulk DE is redone exactly as in pseudobulk_vs_bulk_concordance.R:
#   design ~ conditions (day_genotype, all 12 samples), betaPrior = TRUE, and the
#   log2FC comparison keeps genes with >= 10 total counts in the contrast's
#   samples and a finite log2FC on both platforms.
#
# Outputs: results/scRNAseq/pseudobulk_vs_bulk/deg_split_rrho/
#   figures/Fig2a_deg_class_scatter.{pdf,png}
#   figures/Fig2b_sign_concordance.{pdf,png}
#   figures/Fig2c_rrho.{pdf,png}
#   tables/*.csv, run_parameters_and_sessionInfo.txt
#
# Usage (from the repository root):
#   module load R/4.4.0
#   Rscript code/scRNAseq/pseudobulk_vs_bulk_deg_split_rrho.R
# Runtime ~2 min, < 4 GB RAM.
# ============================================================================

CONFIG <- list(
  dds_paths = c(d20 = "data/scRNAseq/iwaselab/dds_d20", d60 = "data/scRNAseq/iwaselab/dds_d60"),
  bulk_deseq_paths = c(
    d20_het = "results/cn_rnaseq/deseq2/rstbl_d20_wt.vs.het.txt",
    d20_ko  = "results/cn_rnaseq/deseq2/rstbl_d20_wt.vs.ko.txt",
    d60_het = "results/cn_rnaseq/deseq2/rstbl_d60_wt.vs.het.txt",
    d60_ko  = "results/cn_rnaseq/deseq2/rstbl_d60_wt.vs.ko.txt"
  ),
  out_dir = "results/scRNAseq/pseudobulk_vs_bulk/deg_split_rrho",
  days      = c("d20", "d60"),
  contrasts = list(het = c("het", "wt"), ko = c("ko", "wt")),   # c(test, reference)
  min_total_counts_deseq = 10,
  deseq_beta_prior = TRUE,
  padj_cutoff  = 0.05,
  conf_level   = 0.95,
  n_boot       = 1000,
  rrho_n_grid  = 100,      # grid steps per axis (step ~ N / 100 genes)
  random_seed  = 42,
  lfc_axis_limit = 4,
  base_size    = 8,
  class_colors = c("All genes" = "grey35", "Bulk only" = "#1F77B4",
                   "Pseudobulk only" = "#E3B505", "Both" = "#1f6f1f"),
  png_dpi = 300
)

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

log_msg <- function(...) cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), sprintf(...)))
fig_dir <- file.path(CONFIG$out_dir, "figures")
tab_dir <- file.path(CONFIG$out_dir, "tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
save_plot <- function(p, name, width, height) {
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = width, height = height, device = cairo_pdf)
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = width, height = height, dpi = CONFIG$png_dpi)
}
save_tbl <- function(df, name) write_csv(df, file.path(tab_dir, paste0(name, ".csv")))
theme_pub <- function() {
  theme_classic(base_size = CONFIG$base_size) +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
          plot.title = element_text(face = "bold"), plot.caption = element_text(hjust = 0, size = 6))
}

# ============================================================================
# STATISTICS HELPERS
# ============================================================================
# Deming slope for error-variance ratio delta = var(err_y) / var(err_x).
deming_fit <- function(x, y, delta) {
  sxx <- var(x); syy <- var(y); sxy <- cov(x, y)
  d <- syy - delta * sxx
  b <- (d + sqrt(d^2 + 4 * delta * sxy^2)) / (2 * sxy)
  c(slope = b, intercept = mean(y) - b * mean(x))
}

boot_ci <- function(x, y, fun, n_boot) {
  n <- length(x)
  bs <- replicate(n_boot, { i <- sample.int(n, n, replace = TRUE); fun(x[i], y[i]) })
  unname(quantile(bs, c((1 - CONFIG$conf_level) / 2, 1 - (1 - CONFIG$conf_level) / 2), na.rm = TRUE))
}

set_stats <- function(x, y, delta) {
  n <- length(x)
  zq <- qnorm(1 - (1 - CONFIG$conf_level) / 2)
  agree <- sum(sign(x) == sign(y) & sign(x) != 0)
  bt <- if (n > 0) binom.test(agree, n, p = 0.5, conf.level = CONFIG$conf_level) else NULL
  out <- tibble(n = n, n_sign_agree = agree,
                sign_concordance = if (n > 0) agree / n else NA_real_,
                sign_ci_low  = if (n > 0) bt$conf.int[1] else NA_real_,
                sign_ci_high = if (n > 0) bt$conf.int[2] else NA_real_,
                sign_binom_p = if (n > 0) bt$p.value else NA_real_)
  if (n < 5) return(out)
  rho <- suppressWarnings(cor(x, y, method = "spearman"))
  se  <- sqrt(1.06 / (n - 3))
  sp  <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
  ols <- coef(lm(y ~ x))
  tls <- deming_fit(x, y, 1)
  dem <- deming_fit(x, y, delta)
  bind_cols(out, tibble(
    pearson_r = cor(x, y),
    spearman_rho = rho,
    spearman_ci_low = tanh(atanh(rho) - zq * se), spearman_ci_high = tanh(atanh(rho) + zq * se),
    spearman_p = sp$p.value,
    ols_slope = unname(ols[2]), ols_intercept = unname(ols[1]),
    tls_slope = unname(tls["slope"]), tls_intercept = unname(tls["intercept"]),
    deming_delta = delta,
    deming_slope = unname(dem["slope"]), deming_intercept = unname(dem["intercept"])
  )) %>% mutate(
    ols_slope_ci_low = NA_real_, ols_slope_ci_high = NA_real_,
    deming_slope_ci_low = NA_real_, deming_slope_ci_high = NA_real_
  ) %>% {
    ci_o <- boot_ci(x, y, function(a, b) coef(lm(b ~ a))[2], CONFIG$n_boot)
    ci_d <- boot_ci(x, y, function(a, b) deming_fit(a, b, delta)["slope"], CONFIG$n_boot)
    mutate(., ols_slope_ci_low = ci_o[1], ols_slope_ci_high = ci_o[2],
           deming_slope_ci_low = ci_d[1], deming_slope_ci_high = ci_d[2])
  }
}

# ============================================================================
# 1. ALL-CELL PSEUDOBULK FROM THE PER-CELL-TYPE COUNTS
# ============================================================================
log_msg("Building all-cell pseudobulk from dds_d20 / dds_d60")
sc_counts <- do.call(cbind, lapply(CONFIG$dds_paths, function(p) {
  m <- counts(readRDS(p))
  smp <- sub("_.*$", "", colnames(m))              # "day20-het-rep1_gRG" -> "day20-het-rep1"
  agg <- t(rowsum(t(m), group = smp))               # sum over cell types
  agg[, sort(colnames(agg))]
}))
stopifnot(ncol(sc_counts) == 12)
sc_meta <- tibble(label = colnames(sc_counts)) %>%
  mutate(day = sub("^day([0-9]+)-.*", "d\\1", label),
         genotype = sub("^day[0-9]+-([a-z]+)-.*", "\\1", label),
         conditions = paste(day, genotype, sep = "_"))
log_msg("Pseudobulk: %d genes x %d samples (%s)", nrow(sc_counts), ncol(sc_counts),
        paste(sc_meta$label, collapse = ", "))

coldata <- as.data.frame(sc_meta %>% mutate(conditions = factor(conditions)))
rownames(coldata) <- coldata$label
dds_sc <- DESeqDataSetFromMatrix(sc_counts[, coldata$label], colData = coldata, design = ~ conditions)
dds_sc <- DESeq(dds_sc, betaPrior = CONFIG$deseq_beta_prior, quiet = TRUE)

read_bulk <- function(path) {
  df <- utils::read.table(path, header = TRUE, sep = "\t", quote = "\"", check.names = FALSE,
                          stringsAsFactors = FALSE, comment.char = "")
  tibble(gene = rownames(df), bulk_baseMean = df$baseMean, bulk_log2fc = df$log2FoldChange,
         bulk_lfcSE = df$lfcSE, bulk_pvalue = df$pvalue, bulk_padj = df$padj)
}

lfc <- bind_rows(lapply(CONFIG$days, function(d) bind_rows(lapply(names(CONFIG$contrasts), function(cn) {
  ct <- CONFIG$contrasts[[cn]]
  res <- results(dds_sc, contrast = c("conditions", paste0(d, "_", ct[1]), paste0(d, "_", ct[2])),
                 alpha = CONFIG$padj_cutoff)
  used <- coldata$label[coldata$conditions %in% paste0(d, "_", ct)]
  sc_df <- tibble(gene = rownames(res), sc_baseMean = res$baseMean, sc_log2fc = res$log2FoldChange,
                  sc_lfcSE = res$lfcSE, sc_pvalue = res$pvalue, sc_padj = res$padj,
                  sc_total_counts = rowSums(sc_counts[rownames(res), used]))
  read_bulk(CONFIG$bulk_deseq_paths[[paste0(d, "_", cn)]]) %>%
    inner_join(sc_df, by = "gene") %>%
    mutate(day = d, contrast = paste(toupper(ct[1]), "vs", toupper(ct[2])))
})))) %>%
  mutate(panel = factor(paste(day, contrast), levels = c("d20 HET vs WT", "d20 KO vs WT",
                                                         "d60 HET vs WT", "d60 KO vs WT"))) %>%
  filter(sc_total_counts >= CONFIG$min_total_counts_deseq, is.finite(bulk_log2fc), is.finite(sc_log2fc)) %>%
  mutate(bulk_de = !is.na(bulk_padj) & bulk_padj < CONFIG$padj_cutoff,
         sc_de   = !is.na(sc_padj) & sc_padj < CONFIG$padj_cutoff,
         de_class = case_when(bulk_de & sc_de ~ "Both", bulk_de ~ "Bulk only",
                              sc_de ~ "Pseudobulk only", TRUE ~ "Neither"))

# Reproduction check against Fig2 (n and Pearson r printed on each panel).
chk <- lfc %>% group_by(panel) %>%
  summarise(n = n(), pearson_r = cor(bulk_log2fc, sc_log2fc),
            n_bulk_deg = sum(bulk_de), n_sc_deg = sum(sc_de), n_both = sum(bulk_de & sc_de), .groups = "drop")
log_msg("Check vs Fig2 (expected n = 16105/15758/16787/16746, r = 0.09/0.18/0.08/0.15):")
print(as.data.frame(chk), digits = 3)
save_tbl(lfc, "log2fc_per_gene_with_de_class")

# ============================================================================
# 2. (a) + (c): PER-CLASS STATISTICS
# ============================================================================
log_msg("Per-class statistics (%d bootstrap resamples per set)", CONFIG$n_boot)
set.seed(CONFIG$random_seed)
deltas <- lfc %>% group_by(panel) %>%
  summarise(delta = median(sc_lfcSE^2, na.rm = TRUE) / median(bulk_lfcSE^2, na.rm = TRUE), .groups = "drop")
set_defs <- list(
  "All genes"        = function(df) df,
  "All bulk DEGs"    = function(df) filter(df, bulk_de),
  "All pseudobulk DEGs" = function(df) filter(df, sc_de),
  "Bulk only"        = function(df) filter(df, de_class == "Bulk only"),
  "Pseudobulk only"  = function(df) filter(df, de_class == "Pseudobulk only"),
  "Both"             = function(df) filter(df, de_class == "Both"),
  "Neither"          = function(df) filter(df, de_class == "Neither")
)
class_stats <- bind_rows(lapply(levels(lfc$panel), function(pn) {
  df <- filter(lfc, panel == pn)
  dl <- deltas$delta[deltas$panel == pn]
  bind_rows(lapply(names(set_defs), function(s) {
    sub <- set_defs[[s]](df)
    set_stats(sub$bulk_log2fc, sub$sc_log2fc, dl) %>% mutate(panel = pn, gene_set = s, .before = 1)
  }))
}))
save_tbl(class_stats, "deg_class_concordance_stats")
print(as.data.frame(class_stats %>% select(panel, gene_set, n, sign_concordance, sign_binom_p,
                                           spearman_rho, ols_slope, tls_slope, deming_delta, deming_slope)),
      digits = 3)

# ---- Fig 2a: scatter, rows = contrast, columns = gene class ----
col_levels <- c("All genes", "Bulk only", "Pseudobulk only", "Both")
lim <- CONFIG$lfc_axis_limit
pin <- function(df) df %>% mutate(off = abs(bulk_log2fc) > lim | abs(sc_log2fc) > lim,
                                  x = pmin(pmax(bulk_log2fc, -lim), lim), y = pmin(pmax(sc_log2fc, -lim), lim))
bg <- tidyr::crossing(pin(lfc) %>% select(panel, x, y), column = factor(col_levels, levels = col_levels))
fg <- pin(lfc) %>% filter(de_class != "Neither") %>%      # "All genes" column: grey only
  mutate(column = factor(de_class, levels = col_levels))
st <- class_stats %>% filter(gene_set %in% col_levels) %>%
  mutate(column = factor(gene_set, levels = col_levels), panel = factor(panel, levels = levels(lfc$panel)))
lines <- bind_rows(
  st %>% transmute(panel, column, fit = "OLS", slope = ols_slope, intercept = ols_intercept),
  st %>% transmute(panel, column, fit = "Deming", slope = deming_slope, intercept = deming_intercept)
) %>% filter(is.finite(slope))
st$label <- with(st, ifelse(n >= 5, sprintf(
  "n = %s\nsign agree = %.0f%% (p = %s)\nrho = %.2f [%.2f, %.2f]\nslope OLS = %.2f, Deming = %.2f",
  format(n, big.mark = ","), 100 * sign_concordance, format.pval(sign_binom_p, digits = 2, eps = 1e-16),
  spearman_rho, spearman_ci_low, spearman_ci_high, ols_slope, deming_slope),
  sprintf("n = %d", n)))

p_a <- ggplot() +
  geom_hline(yintercept = 0, linewidth = 0.2, color = "grey50") +
  geom_vline(xintercept = 0, linewidth = 0.2, color = "grey50") +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.3, color = "grey30", linetype = "dotted") +
  geom_point(data = bg, aes(x, y), color = "grey80", size = 0.15, alpha = 0.3, stroke = 0) +
  geom_point(data = fg, aes(x, y, color = column, shape = off), size = 0.5, alpha = 0.7, stroke = 0.3) +
  geom_abline(data = lines, aes(slope = slope, intercept = intercept, linetype = fit), linewidth = 0.4) +
  geom_text(data = st, aes(x = -Inf, y = Inf, label = label), hjust = -0.03, vjust = 1.1,
            size = 1.6, lineheight = 0.9) +
  scale_color_manual(values = CONFIG$class_colors, guide = "none") +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 2), guide = "none") +
  scale_linetype_manual(values = c(OLS = "dashed", Deming = "solid"), name = "Fit") +
  facet_grid(panel ~ column) +
  coord_cartesian(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
  labs(x = expression("Bulk RNA-seq " * log[2] * "FC"), y = expression("scRNA-seq pseudobulk " * log[2] * "FC"),
       title = "Genotype effects by DE class (DESeq2 padj < 0.05)",
       caption = paste0(
         "Grey: all genes passing the Fig2 filter (repeated in each column). Coloured: genes of the column's class. ",
         "Dotted: identity.\nsign agree: % with the same direction on both platforms, exact binomial test vs 50%. ",
         "rho: Spearman [95% CI].\nDeming: errors-in-variables fit, error-variance ratio = median(lfcSE_sc^2)/median(lfcSE_bulk^2) ",
         "per contrast. Open triangles: |log2FC| > ", lim, ", drawn at the axis limit.\n",
         "Slopes within a DE class are biased toward 0 by selection on significance; compare the sign agreement, not the slopes.")) +
  theme_pub() + theme(legend.position = "bottom")
save_plot(p_a, "Fig2a_deg_class_scatter", 8.5, 8.8)

# ---- Fig 2b: sign concordance summary ----
sc_lv <- c("All genes", "All bulk DEGs", "All pseudobulk DEGs", "Bulk only", "Pseudobulk only", "Both", "Neither")
p_b <- class_stats %>% filter(n > 0) %>%
  mutate(gene_set = factor(gene_set, levels = rev(sc_lv)), panel = factor(panel, levels = levels(lfc$panel))) %>%
  ggplot(aes(sign_concordance, gene_set)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "grey50", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = sign_ci_low, xmax = sign_ci_high), height = 0.25, linewidth = 0.3) +
  geom_point(size = 1.4) +
  geom_text(aes(x = 1.02, label = format(n, big.mark = ",")), hjust = 0, size = 1.8, color = "grey30") +
  facet_wrap(~panel, nrow = 1) +
  scale_x_continuous(limits = c(0, 1.2), breaks = seq(0, 1, 0.25), labels = scales::percent) +
  labs(x = "Same log2FC direction on both platforms", y = NULL,
       title = "Direction agreement between bulk and pseudobulk",
       caption = "Point: proportion of genes with the same sign; bars: 95% Clopper-Pearson CI; dashed: chance (50%). Numbers: genes in the set.") +
  theme_pub()
save_plot(p_b, "Fig2b_sign_concordance", 8.5, 2.6)

# ============================================================================
# 3. (d) RRHO
# ============================================================================
log_msg("RRHO (%d x %d grid per contrast)", CONFIG$rrho_n_grid, CONFIG$rrho_n_grid)
rrho_one <- function(df, n_grid) {
  df <- df %>% filter(is.finite(bulk_pvalue), is.finite(sc_pvalue))
  N <- nrow(df)
  m1 <- sign(df$bulk_log2fc) * -log10(df$bulk_pvalue)
  m2 <- sign(df$sc_log2fc)   * -log10(df$sc_pvalue)
  # rank 1 = most up in mutant; ties broken by |log2FC|
  r1 <- order(order(-m1, -df$bulk_log2fc)); r2 <- order(order(-m2, -df$sc_log2fc))
  split1 <- sum(m1 > 0); split2 <- sum(m2 > 0)
  steps <- unique(round(seq(1, N, length.out = n_grid)))
  # cnt[a, b] = #genes with r1 <= steps[a] and r2 <= steps[b]  (2-D cumulative count)
  b1 <- findInterval(r1 - 1e-9, steps) + 1; b2 <- findInterval(r2 - 1e-9, steps) + 1
  tab <- matrix(0, length(steps), length(steps))
  ok <- b1 <= length(steps) & b2 <= length(steps)
  tt <- table(factor(b1[ok], seq_along(steps)), factor(b2[ok], seq_along(steps)))
  tab[] <- tt
  cnt <- t(apply(apply(tab, 2, cumsum), 1, cumsum))   # top-i x top-j overlap
  grid <- expand.grid(a = seq_along(steps), b = seq_along(steps))
  grid$i <- steps[grid$a]; grid$j <- steps[grid$b]
  uu <- cnt[cbind(grid$a, grid$b)]                    # top i (bulk) & top j (sc)
  # Overlaps for the other quadrants from inclusion-exclusion; "bottom" = ranks > i.
  # Gene counts at step a are exactly i (ranks are a permutation of 1..N).
  ud <- grid$i - uu                                  # bulk top i, sc ranks > j
  du <- grid$j - uu                                  # bulk ranks > i, sc top j
  dd <- N - grid$i - grid$j + uu                      # bulk ranks > i, sc ranks > j
  lp <- function(k, n1, n2) -phyper(k - 1, n1, N - n1, n2, lower.tail = FALSE, log.p = TRUE) / log(10)
  q1 <- ifelse(grid$i <= split1, "up", "down"); q2 <- ifelse(grid$j <= split2, "up", "down")
  grid$quadrant <- paste0(q1, "/", q2)
  grid$overlap <- with(grid, ifelse(quadrant == "up/up", uu, ifelse(quadrant == "down/down", dd,
                                    ifelse(quadrant == "up/down", ud, du))))
  n1 <- ifelse(q1 == "up", grid$i, N - grid$i); n2 <- ifelse(q2 == "up", grid$j, N - grid$j)
  grid$size_bulk <- n1; grid$size_sc <- n2
  grid$expected <- n1 * n2 / N
  grid$mlog10p <- ifelse(n1 > 0 & n2 > 0, lp(grid$overlap, n1, n2), 0)
  p <- pmin(1, 10^(-grid$mlog10p))
  grid$mlog10p_by <- -log10(p.adjust(p, "BY"))
  # Store gene membership info for the best cells
  attr(grid, "genes") <- list(gene = df$gene, r1 = r1, r2 = r2, N = N, split1 = split1, split2 = split2)
  grid
}

rrho <- lapply(setNames(levels(lfc$panel), levels(lfc$panel)), function(pn)
  rrho_one(filter(lfc, panel == pn), CONFIG$rrho_n_grid))

rrho_best <- bind_rows(lapply(names(rrho), function(pn) {
  g <- rrho[[pn]]
  g %>% group_by(quadrant) %>% slice_max(mlog10p, n = 1, with_ties = FALSE) %>% ungroup() %>%
    transmute(panel = pn, quadrant, bulk_rank_threshold = i, sc_rank_threshold = j,
              n_bulk_list = size_bulk, n_sc_list = size_sc, overlap, expected,
              fold_enrichment = overlap / expected, max_mlog10p = mlog10p, mlog10p_BY = mlog10p_by,
              N_genes = attr(g, "genes")$N)
}))
save_tbl(rrho_best, "rrho_best_cell_per_quadrant")
print(as.data.frame(rrho_best %>% select(panel, quadrant, n_bulk_list, n_sc_list, overlap, expected,
                                         fold_enrichment, max_mlog10p, mlog10p_BY)), digits = 3)

# Genes in the best concordant overlaps
rrho_genes <- bind_rows(lapply(names(rrho), function(pn) {
  info <- attr(rrho[[pn]], "genes")
  b <- rrho_best %>% filter(panel == pn)
  uu <- b %>% filter(quadrant == "up/up"); dd <- b %>% filter(quadrant == "down/down")
  bind_rows(
    tibble(panel = pn, quadrant = "up/up",
           gene = info$gene[info$r1 <= uu$bulk_rank_threshold & info$r2 <= uu$sc_rank_threshold]),
    tibble(panel = pn, quadrant = "down/down",
           gene = info$gene[info$r1 > dd$bulk_rank_threshold & info$r2 > dd$sc_rank_threshold]))
})) %>% left_join(lfc %>% mutate(panel = as.character(panel)) %>%
                    select(panel, gene, bulk_log2fc, bulk_padj, sc_log2fc, sc_padj), by = c("panel", "gene"))
save_tbl(rrho_genes, "rrho_best_overlap_genes")

# ---- Fig 2c: RRHO heatmaps ----
# Plot coordinates: x = bulk, right = up in mutant  -> x = N - i
#                   y = pseudobulk, top = up        -> y = N - j
rrho_df <- bind_rows(lapply(names(rrho), function(pn) {
  g <- rrho[[pn]]; info <- attr(g, "genes")
  g %>% mutate(panel = pn, N = info$N, xs = 1 - i / info$N, ys = 1 - j / info$N,
               split_x = 1 - info$split1 / info$N, split_y = 1 - info$split2 / info$N)
})) %>% mutate(panel = factor(panel, levels = levels(lfc$panel)))
splits <- rrho_df %>% distinct(panel, split_x, split_y)
best_pts <- rrho_best %>% mutate(panel = factor(panel, levels = levels(lfc$panel))) %>%
  left_join(rrho_df %>% distinct(panel, N), by = "panel") %>%
  mutate(xs = 1 - bulk_rank_threshold / N, ys = 1 - sc_rank_threshold / N,
         label = sprintf("%d genes\n(%.1fx)", overlap, fold_enrichment))
vmax <- max(rrho_df$mlog10p)
p_c <- ggplot(rrho_df, aes(xs, ys, fill = mlog10p)) +
  geom_raster(interpolate = FALSE) +
  geom_vline(data = splits, aes(xintercept = split_x), color = "white", linewidth = 0.3) +
  geom_hline(data = splits, aes(yintercept = split_y), color = "white", linewidth = 0.3) +
  geom_point(data = best_pts, aes(xs, ys), inherit.aes = FALSE, shape = 4, size = 1, color = "white") +
  geom_text(data = best_pts, aes(xs, ys, label = label), inherit.aes = FALSE, size = 1.6, color = "white",
            vjust = -0.3, lineheight = 0.85) +
  scale_fill_viridis_c(option = "turbo", name = expression(-log[10] * " p"), limits = c(0, vmax)) +
  facet_wrap(~panel, nrow = 1) +
  scale_x_continuous(breaks = c(0.05, 0.95), labels = c("down", "up"), expand = c(0, 0)) +
  scale_y_continuous(breaks = c(0.05, 0.95), labels = c("down", "up"), expand = c(0, 0)) +
  coord_equal() +
  labs(x = "Bulk RNA-seq rank (signed -log10 p)", y = "Pseudobulk rank (signed -log10 p)",
       title = "Rank-rank hypergeometric overlap (RRHO2-style)",
       caption = paste0("Genes ranked by sign(log2FC) x -log10(p) on each platform. Colour: -log10 hypergeometric p of over-enrichment ",
                        "for the gene lists from the axis edge to the threshold\nin each quadrant. White lines: sign change of each ranking. ",
                        "Concordant overlap: top-right (up/up) and bottom-left (down/down). x: best cell per quadrant ",
                        "(overlap, fold over expected).")) +
  theme_pub() + theme(axis.ticks = element_blank())
save_plot(p_c, "Fig2c_rrho", 8.5, 3.0)

# ============================================================================
writeLines(c(capture.output(str(CONFIG)), "", capture.output(sessionInfo())),
           file.path(CONFIG$out_dir, "run_parameters_and_sessionInfo.txt"))
log_msg("Done. Outputs in %s", CONFIG$out_dir)
