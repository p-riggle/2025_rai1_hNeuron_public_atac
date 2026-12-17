# =============================================================================
# PC1 gene k-means clustering (ENCODE WT cortex) + Rai1 cKO vs WT comparison
# (Huang et al.)  -- configurable version of the 2_clustering_ENCODE_jan.R script
#
# Purpose (unchanged):
#   1. Read z-scored FPKM of the top PC1 genes (ENCODE WT cortex time course)
#   2. K-means cluster the genes, plot per-cluster line plots 
#   3. For each cluster, compare WT vs Rai1 cKO 3-wk cortex expression in the
#      Huang data with a statistical test
#
# Everything you normally need to change is in the CONFIG block below.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(cluster)   # silhouette (only used if CONFIG$run_k_diagnostics = TRUE)
})

# ------------------------------- CONFIG --------------------------------------
CONFIG <- list(
  # ---- input files ----
  pc1_file    = "data/mouse_vs_human/invivo/encode_pc1_top300_genes_FPKM_zscore.tsv",
  huang_file  = "data/mouse_vs_human/invivo/cleaned_huang_data.csv",

  # ---- output ----
  out_dir     = "results/mouse_vs_human/invivo/2_clustering_ENCODE_lineplot_boxplot",
  out_prefix  = "",            # optional prefix for all output file names
  plot_width  = 12, plot_height = 9, dpi = 300,   # line plot size
  box_width   = 12,  box_height  = 9,              # boxplot size

  # ---- PC1 table layout ----
  gene_id_col      = "ensembl_id",
  sample_col_regex = "^FPKM_p",             # columns holding the time points
  day_regex        = "^FPKM_p",             # removed from column name -> numeric day
  expected_n_genes = 300,                   # NULL to skip the check
  strip_version    = TRUE,                  # ENSG00000.12 -> ENSG00000 before matching

  # ---- k-means ----
  k             = 2,
  seed          = 20,
  nstart        = 1000,
  iter_max      = 100,                      # original 20 can end unconverged
  relabel_by_size = TRUE,                   # cluster 1 = largest (stable labels)
  run_k_diagnostics = FALSE,                # elbow + silhouette for k = 2..k_max
  k_max         = 8,

  # ---- line plot ----
  genotype_label = "WT",
  line_color     = "#7b7b7b",
  show_gene_lines = TRUE,                   # grey per-gene traces
  gene_line_alpha = 0.1,

  # ---- Huang WT vs KO comparison ----
  huang_gene_col = "gene_id",
  wt_col         = "WT_ctx",                # FPKM columns
  ko_col         = "KO_ctx",
  clusters_to_test = NULL,                  # NULL = all clusters, or e.g. c(1, 2)
  pseudocount    = 0,                       # log2(FPKM + pseudocount)
  min_fpkm_any   = 0,                       # keep genes with max(WT, KO) > this
  drop_nonfinite = TRUE,                    # drop genes with NA/Inf/non-numeric/negative values (reported)
  # what is PLOTTED: "log2_fpkm" or "zscore_pooled". The test always uses
  # paired log2(FPKM + pseudocount), regardless of this setting.
  plot_value     = "zscore_pooled",
  # z-score reference (only WT_ctx and KO_ctx are ever used; striatum is ignored):
  #   "all_genes" = mean/SD of log2 FPKM over every gene in the Huang table
  #                 (both genotypes pooled); cluster-independent, recommended
  #   "cluster"   = mean/SD over just the genes in the cluster being plotted
  zscore_scope   = "all_genes",
  p_adjust_method = "holm",                 # across clusters tested
  alpha          = 0.05,
  box_colors     = c(WT = "#7b7b7b", KO = "#bd6565"),
  box_title      = "p21 RAI1 cKO mouse ctx"
)
# -----------------------------------------------------------------------------


stopifnot(CONFIG$plot_value %in% c("log2_fpkm", "zscore_pooled"))
dir.create(CONFIG$out_dir, showWarnings = FALSE, recursive = TRUE)
out_path <- function(name) file.path(CONFIG$out_dir, paste0(CONFIG$out_prefix, name))
clean_id <- function(x) if (CONFIG$strip_version) sub("\\.\\d+$", "", x) else x

# ------------------------------ 1. LOAD PC1 DATA -----------------------------
pc1 <- read.table(CONFIG$pc1_file, header = TRUE, sep = "\t",
                  check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(CONFIG$gene_id_col %in% names(pc1))
pc1[[CONFIG$gene_id_col]] <- clean_id(pc1[[CONFIG$gene_id_col]])
stopifnot(!anyDuplicated(pc1[[CONFIG$gene_id_col]]))

sample_cols <- grep(CONFIG$sample_col_regex, names(pc1), value = TRUE)
stopifnot(length(sample_cols) >= 3)
days <- as.numeric(sub(CONFIG$day_regex, "", sample_cols))
stopifnot(!anyNA(days))
# order time points chronologically
sample_cols <- sample_cols[order(days)]
days        <- sort(days)

mat <- as.matrix(pc1[, sample_cols])
rownames(mat) <- pc1[[CONFIG$gene_id_col]]

if (!is.null(CONFIG$expected_n_genes))
  stopifnot("Unexpected number of genes" = nrow(mat) == CONFIG$expected_n_genes)
stopifnot("NA values present" = !anyNA(mat))

# Sanity check: input is supposed to be per-gene z-scored across time points
row_mean <- apply(mat, 1, mean); row_sd <- apply(mat, 1, sd)
if (max(abs(row_mean)) > 1e-3 || max(abs(row_sd - 1)) > 1e-3)
  warning("Input rows do not look like per-gene z-scores (mean 0, sd 1). ",
          "K-means will then be driven by expression level, not shape.")
if (any(is.na(row_sd) | row_sd == 0))
  stop("Genes with zero variance across time points cannot be z-scored/clustered.")

# --------------------------- 2. K-MEANS CLUSTERING ---------------------------
if (CONFIG$run_k_diagnostics) {
  set.seed(CONFIG$seed)
  ks <- 2:CONFIG$k_max
  diag <- lapply(ks, function(kk) {
    km <- kmeans(mat, centers = kk, nstart = CONFIG$nstart, iter.max = CONFIG$iter_max)
    sil <- mean(silhouette(km$cluster, dist(mat))[, 3])
    data.frame(k = kk, tot_withinss = km$tot.withinss, mean_silhouette = sil)
  }) %>% bind_rows()
  print(diag)
  write.table(diag, out_path("kmeans_k_diagnostics.tsv"), sep = "\t",
              quote = FALSE, row.names = FALSE)
}

set.seed(CONFIG$seed)
kclust <- kmeans(mat, centers = CONFIG$k, nstart = CONFIG$nstart,
                 iter.max = CONFIG$iter_max)
if (kclust$ifault != 0) warning("kmeans reported ifault = ", kclust$ifault,
                                " (possible non-convergence); raise iter_max.")

cl <- kclust$cluster
if (CONFIG$relabel_by_size) {
  ord <- order(table(cl), decreasing = TRUE)         # largest cluster -> 1
  remap <- setNames(seq_along(ord), names(table(cl))[ord])
  cl <- unname(remap[as.character(cl)]) |> setNames(names(kclust$cluster))
  kclust$centers <- kclust$centers[as.integer(names(remap)), , drop = FALSE]
  rownames(kclust$centers) <- seq_len(nrow(kclust$centers))
}
cat("\nGenes per cluster:\n"); print(table(cl))
cat("Silhouette (mean):",
    round(mean(silhouette(cl, dist(mat))[, 3]), 3), "\n")

# centers plot
centers_long <- as.data.frame(kclust$centers) %>%
  rownames_to_column("cluster") %>%
  pivot_longer(-cluster, names_to = "timepoint", values_to = "Zscore") %>%
  mutate(timepoint = factor(timepoint, levels = sample_cols))
p_centers <- ggplot(centers_long, aes(timepoint, Zscore, color = cluster, group = cluster)) +
  geom_line(linewidth = 1.5) + geom_point(size = 3) + theme_minimal() +
  labs(title = "K-means cluster centers", x = "Timepoint", y = "Z-score")
ggsave(out_path("kmeans_centers.pdf"), p_centers, width = 8, height = 5)

# ------------------------- 3. LONG-FORMAT CLUSTER TABLE ----------------------
traits <- data.frame(sample = sample_cols, day = days,
                     genotype = CONFIG$genotype_label)

mk <- as.data.frame(mat) %>%
  rownames_to_column("ensembl_id") %>%
  mutate(cluster = cl[ensembl_id]) %>%
  pivot_longer(all_of(sample_cols), names_to = "sample", values_to = "z") %>%
  left_join(traits, by = "sample")

write.table(mk, out_path("mk_ENCODE_WTctx_pc1_clusterdataframe.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ------------------------------ 4. LINE PLOT (7B) ----------------------------
lp <- ggplot(mk, aes(day, z, group = genotype)) +
  { if (CONFIG$show_gene_lines)
      geom_line(aes(group = ensembl_id), color = "grey",
                alpha = CONFIG$gene_line_alpha) } +
  geom_line(stat = "summary", fun = "median", linewidth = 1.0,
            aes(col = genotype)) +
  scale_color_manual(values = setNames(CONFIG$line_color, CONFIG$genotype_label)) +
  scale_x_continuous(minor_breaks = NULL, breaks = days) +
  xlab("Time") + ylab("Expression (z-score)") +
  facet_grid(cols = vars(cluster)) +
  theme(panel.background = element_rect(fill = NA, color = NA),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black"))
ggsave(out_path("ENCODE_cluster_lineplot_Fig7B.pdf"), lp,
       width = CONFIG$plot_width, height = CONFIG$plot_height, dpi = CONFIG$dpi)

# --------------------- 5. HUANG WT vs KO PER CLUSTER (7D) --------------------
huang <- read.csv(CONFIG$huang_file, stringsAsFactors = FALSE)
need <- c(CONFIG$huang_gene_col, CONFIG$wt_col, CONFIG$ko_col)
stopifnot(all(need %in% names(huang)))
huang <- huang[, need]
names(huang) <- c("gene_id", "WT", "KO")
huang$gene_id <- clean_id(huang$gene_id)
stopifnot(!anyDuplicated(huang$gene_id))

# Force numeric and screen for anything that would break log2 / z-scoring:
# text entries, NA, Inf, negative values. (A single Inf makes the pooled mean
# and SD non-finite, which silently empties every boxplot.)
huang$WT <- suppressWarnings(as.numeric(as.character(huang$WT)))
huang$KO <- suppressWarnings(as.numeric(as.character(huang$KO)))
huang$WT <- suppressWarnings(as.numeric(as.character(huang$WT)))
huang$KO <- suppressWarnings(as.numeric(as.character(huang$KO)))
# also flag genes whose log2(x + pseudocount) would be -Inf (i.e. zeros when
# pseudocount = 0); with a pseudocount > 0 this adds nothing new
bad <- !is.finite(huang$WT) | !is.finite(huang$KO) |
       (!is.na(huang$WT) & huang$WT < 0) | (!is.na(huang$KO) & huang$KO < 0) |
       (!is.na(huang$WT) & (huang$WT + CONFIG$pseudocount) <= 0) |
       (!is.na(huang$KO) & (huang$KO + CONFIG$pseudocount) <= 0)
if (any(bad)) {
  message(sum(bad), " Huang gene(s) have non-numeric, NA, NaN, Inf, negative ",
          "or (with this pseudocount) un-loggable zero WT/KO values:")
  print(head(huang[bad, ], 10))
  if (CONFIG$drop_nonfinite) {
    message("Dropping them (CONFIG$drop_nonfinite = TRUE).")
    huang <- huang[!bad, ]
  } else stop("Fix or remove these genes, or set drop_nonfinite = TRUE.")
}

stopifnot(CONFIG$zscore_scope %in% c("all_genes", "cluster"))
# reference values for z-scoring: Rai1 cortex WT + KO only, expressed genes
ref <- huang[pmax(huang$WT, huang$KO) > CONFIG$min_fpkm_any, ]
ref_log <- log2(c(ref$WT, ref$KO) + CONFIG$pseudocount)

clusters_to_test <- if (is.null(CONFIG$clusters_to_test)) sort(unique(cl)) else CONFIG$clusters_to_test
gene_cluster <- tibble(gene_id = names(cl), cluster = unname(cl))

results <- list()
for (cc in clusters_to_test) {
  genes_cc <- gene_cluster$gene_id[gene_cluster$cluster == cc]
  d <- huang %>% filter(gene_id %in% genes_cc)
  n_found <- nrow(d)
  d <- d %>% filter(pmax(WT, KO) > CONFIG$min_fpkm_any)
  cat(sprintf("\nCluster %s: %d genes in PC1 set, %d found in Huang, %d after expression filter\n",
              cc, length(genes_cc), n_found, nrow(d)))
  if (nrow(d) < 5) { warning("Cluster ", cc, ": too few genes to test."); next }

  d <- d %>% mutate(WT_log = log2(WT + CONFIG$pseudocount),
                    KO_log = log2(KO + CONFIG$pseudocount),
                    log2FC = KO_log - WT_log)

  # Paired test: the same genes are measured in both genotypes, so the
  # correct test is a Wilcoxon signed-rank test on per-gene differences.
  wt <- wilcox.test(d$KO_log, d$WT_log, paired = TRUE, conf.int = TRUE)

  results[[as.character(cc)]] <- data.frame(
    cluster = cc, n_genes = nrow(d),
    median_log2FC_KO_vs_WT = median(d$log2FC),
    hodges_lehmann_shift   = unname(wt$estimate),
    ci_low = wt$conf.int[1], ci_high = wt$conf.int[2],
    V = unname(wt$statistic), p_value = wt$p.value)

  # values to plot
  if (CONFIG$plot_value == "log2_fpkm") {
    d$WT_plot <- d$WT_log; d$KO_plot <- d$KO_log
    ylab <- paste0("log2(FPKM + ", CONFIG$pseudocount, ")")
  } else {
    # one shared mean/sd across both genotypes so real shifts stay visible
    allv <- if (CONFIG$zscore_scope == "all_genes") ref_log else c(d$WT_log, d$KO_log)
    mu <- mean(allv); s <- sd(allv)
    if (!is.finite(mu) || !is.finite(s) || s == 0)
      stop("Z-score mean/SD is not usable (mean = ", mu, ", sd = ", s,
           "). Check the Huang WT/KO columns for non-numeric or Inf values.")
    cat(sprintf("Cluster %s z-score reference (%s): mean = %.3f, sd = %.3f\n",
                cc, CONFIG$zscore_scope, mu, s))
    d$WT_plot <- (d$WT_log - mu) / s; d$KO_plot <- (d$KO_log - mu) / s
    ylab <- "Z-score (pooled WT + KO)"
  }
  plot_df <- d %>%
    pivot_longer(c(WT_plot, KO_plot), names_to = "Genotype", values_to = "value") %>%
    mutate(Genotype = factor(sub("_plot", "", Genotype), levels = c("WT", "KO")))

  bp <- ggplot(plot_df, aes(Genotype, value, fill = Genotype)) +
    geom_boxplot(color = "#333333", outlier.alpha = 0.5) +
    scale_fill_manual(values = CONFIG$box_colors) +
    theme_minimal() +
    labs(title = paste0(CONFIG$box_title, " (cluster ", cc, ", n = ", nrow(d), ")"),
         x = "Genotype", y = ylab) +
    theme(text = element_text(size = 14))
  ggsave(out_path(sprintf("boxplot_cluster%s_Huang_Fig7D.pdf", cc)), bp,
         width = CONFIG$box_width, height = CONFIG$box_height, dpi = CONFIG$dpi)
}

res <- bind_rows(results)
if (nrow(res) > 0) {
  res$p_adj <- p.adjust(res$p_value, method = CONFIG$p_adjust_method)
  res$significant <- res$p_adj < CONFIG$alpha
  cat("\nWT vs KO (paired Wilcoxon signed-rank, log2 FPKM):\n"); print(res)
  write.table(res, out_path("Huang_WT_vs_KO_cluster_tests.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
}

writeLines(capture.output(sessionInfo()), out_path("sessionInfo.txt"))
# end of script
