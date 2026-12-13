#!/usr/bin/env Rscript
# PCA of Kasper Phf14 WT, Kasper Rai1 KO/WT, and Hubbard WT RNA-seq (RSEM expected counts)
# Compares PCA without and with batch correction, and estimates a transcriptional
# "pseudo-day" for Rai1 KO samples to assess developmental acceleration.
#
# Usage: Rscript pca_rai1_acceleration.R gene_expected_count.tsv [gene_annotation.tsv] [outdir]
# Needs: DESeq2, limma, ggplot2, ggrepel, dplyr, tibble, tidyr, patchwork

suppressPackageStartupMessages({
  library(DESeq2); library(limma); library(ggplot2); library(ggrepel)
  library(dplyr); library(tibble); library(tidyr); library(patchwork)
})

args    <- commandArgs(trailingOnly = TRUE)
f_count <- ifelse(length(args) >= 1, args[1], "data/mouse_vs_human/gene_expected_count.tsv")
f_annot <- ifelse(length(args) >= 2, args[2], NA)
outdir  <- ifelse(length(args) >= 3, args[3], "results/mouse_vs_human/invitro/3_rai1_acceleration")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

N_TOP <- 500   # most variable genes used for PCA
set.seed(1)

## ---- 1. Load counts and build sample metadata from the column names -------------
cnt <- read.delim(f_count, check.names = FALSE, row.names = 1)
cnt <- as.matrix(cnt)

meta <- tibble(sample = colnames(cnt)) %>%
  mutate(
    day      = as.numeric(sub(".*_d(\\d+)$", "\\1", sample)),
    dataset  = case_when(
      grepl("^hubbard",        sample) ~ "hubbard",
      grepl("^kasper_rai1",    sample) ~ "kasper_rai1",
      TRUE                             ~ "kasper_phf14"),
    genotype = ifelse(grepl("rai1ko", sample), "RAI1_KO", "WT"),
    group    = paste(genotype, paste0("d", day), sep = "_")
  ) %>%
  column_to_rownames("sample")
meta <- meta[colnames(cnt), ]
meta$dataset <- factor(meta$dataset, levels = c("kasper_phf14", "kasper_rai1", "hubbard"))
print(table(meta$dataset, meta$group))

## ---- 2. Filter + variance-stabilise ---------------------------------------------
cnt <- round(cnt)                       # some RSEM expected counts are fractional
keep <- rowSums(cnt >= 10) >= 3         # >=10 counts in >=3 samples
cnt  <- cnt[keep, ]
message(sprintf("%d genes kept after filtering", nrow(cnt)))

dds <- DESeqDataSetFromMatrix(cnt, colData = meta, design = ~ 1)
vsd <- assay(vst(dds, blind = TRUE))    # log2-like scale, size-factor normalised

## ---- 3. Batch correction --------------------------------------------------------
# Batch = dataset. Biology to protect = genotype x day group.
# The design is given FIRST so limma assigns shared variance to biology. Because
# Hubbard days (15-36) do not overlap any Kasper day, the Hubbard batch term is
# collinear with the group term and is NOT estimable: it is returned as NA and set
# to 0, i.e. Hubbard is left uncorrected. The Kasper Phf14 vs Kasper Rai1 batch IS
# estimable because both contain WT d8 and d12.
design <- model.matrix(~ group, data = meta)
bmat   <- model.matrix(~ dataset, data = meta)[, -1, drop = FALSE]
qrk <- qr(cbind(design, bmat))
message("Rank of design+batch: ", qrk$rank, " of ", ncol(design) + ncol(bmat))
est <- colnames(cbind(design, bmat))[qrk$pivot[seq_len(qrk$rank)]]
message("Batch terms estimable: ",
        paste(intersect(colnames(bmat), est), collapse = ", "))
message("Batch terms NOT estimable (left uncorrected): ",
        paste(setdiff(colnames(bmat), est), collapse = ", "))

vsd_bc <- removeBatchEffect(vsd, batch = NULL, covariates = bmat, design = design)

## ---- 4. PCA helper --------------------------------------------------------------
run_pca <- function(mat, n_top = N_TOP) {
  v   <- apply(mat, 1, var)
  sel <- names(sort(v, decreasing = TRUE))[seq_len(min(n_top, length(v)))]
  p   <- prcomp(t(mat[sel, ]), center = TRUE, scale. = FALSE)
  list(pca = p,
       scores = as_tibble(p$x[, 1:6], rownames = "sample") %>% left_join(rownames_to_column(meta, "sample"), by = "sample"),
       varexp = 100 * p$sdev^2 / sum(p$sdev^2))
}

plot_pca <- function(res, title, pcs = c(1, 2)) {
  xs <- paste0("PC", pcs[1]); ys <- paste0("PC", pcs[2])
  ggplot(res$scores, aes(.data[[xs]], .data[[ys]],
                         colour = factor(day), shape = dataset, fill = factor(day))) +
    geom_point(aes(size = genotype == "RAI1_KO"), stroke = 1) +
    scale_shape_manual(values = c(kasper_phf14 = 21, kasper_rai1 = 22, hubbard = 24)) +
    scale_size_manual(values = c(`FALSE` = 3, `TRUE` = 4.5), guide = "none") +
    geom_point(data = filter(res$scores, genotype == "RAI1_KO"),
               colour = "black", shape = 4, size = 2.2) +   # black X marks Rai1 KO
    scale_colour_viridis_d(name = "Day") + scale_fill_viridis_d(name = "Day") +
    labs(title = title,
         x = sprintf("%s (%.1f%%)", xs, res$varexp[pcs[1]]),
         y = sprintf("%s (%.1f%%)", ys, res$varexp[pcs[2]]),
         caption = "X = Rai1 KO") +
    theme_bw(base_size = 12)
}

pca_raw <- run_pca(vsd)
pca_bc  <- run_pca(vsd_bc)

p_raw <- plot_pca(pca_raw, "Uncorrected")
p_bc  <- plot_pca(pca_bc,  "Batch-corrected (dataset)")
ggsave(file.path(outdir, "pca_raw_vs_batchcorrected.pdf"),
       p_raw + p_bc + plot_layout(guides = "collect"), width = 13, height = 5.5)

# PC1 vs PC3 as well, in case PC2 is mostly batch
ggsave(file.path(outdir, "pca_PC1_PC3.pdf"),
       plot_pca(pca_raw, "Uncorrected", c(1, 3)) + plot_pca(pca_bc, "Batch-corrected", c(1, 3)) +
         plot_layout(guides = "collect"), width = 13, height = 5.5)

write.csv(pca_raw$scores, file.path(outdir, "pca_scores_raw.csv"), row.names = FALSE)
write.csv(pca_bc$scores,  file.path(outdir, "pca_scores_batchcorrected.csv"), row.names = FALSE)

# Scree plot
scree <- bind_rows(
  tibble(PC = 1:10, var = pca_raw$varexp[1:10], set = "Uncorrected"),
  tibble(PC = 1:10, var = pca_bc$varexp[1:10],  set = "Batch-corrected"))
ggsave(file.path(outdir, "scree.pdf"),
       ggplot(scree, aes(factor(PC), var, fill = set)) + geom_col(position = "dodge") +
         labs(x = "PC", y = "% variance") + theme_bw(), width = 6, height = 4)

## ---- 5. Developmental acceleration: pseudo-day of Rai1 KO samples ---------------
# Train a regression of day on the top PCs using WT samples only, then predict the
# day of every sample. KO samples predicted older than their true day (relative to
# WT clones at the same day) indicate accelerated differentiation.
# Done on both the raw and batch-corrected PCA. Train on Kasper WT only (d0-d12) so the
# predictor is not driven by Hubbard; Hubbard WT is shown as an out-of-range check.
N_PC <- 5
pseudo_day <- function(res, label) {
  sc <- res$scores
  pcs <- paste0("PC", 1:N_PC)
  train <- sc %>% filter(genotype == "WT", dataset != "hubbard")
  fit <- lm(reformulate(pcs, "day"), data = train)
  sc$pseudo_day <- predict(fit, newdata = sc)
  sc$pca <- label
  sc
}
pd <- bind_rows(pseudo_day(pca_raw, "Uncorrected"), pseudo_day(pca_bc, "Batch-corrected"))
write.csv(pd, file.path(outdir, "pseudo_day.csv"), row.names = FALSE)

pd_rai1 <- pd %>% filter(dataset == "kasper_rai1") %>%
  mutate(delta_day = pseudo_day - day)

p_pd <- ggplot(pd_rai1, aes(factor(day), pseudo_day, colour = genotype)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, position = position_dodge(0.7)) +
  geom_point(position = position_dodge(0.7), size = 2.5) +
  geom_hline(yintercept = c(8, 12), linetype = "dotted", colour = "grey60") +
  facet_wrap(~ pca) +
  scale_colour_manual(values = c(WT = "grey30", RAI1_KO = "firebrick")) +
  labs(x = "Actual day", y = "PC-predicted day (pseudo-day)",
       title = "Transcriptional age of Rai1 KO vs WT clones") + theme_bw(base_size = 12)
ggsave(file.path(outdir, "pseudo_day_rai1.pdf"), p_pd, width = 8, height = 4.5)

# Stats: KO vs WT pseudo-day at each day (clones are the replicates, n = 3 per group)
stats <- pd_rai1 %>%
  group_by(pca, day) %>%
  summarise(mean_WT = mean(pseudo_day[genotype == "WT"]),
            mean_KO = mean(pseudo_day[genotype == "RAI1_KO"]),
            diff    = mean_KO - mean_WT,
            p_ttest = t.test(pseudo_day[genotype == "RAI1_KO"],
                             pseudo_day[genotype == "WT"])$p.value,
            .groups = "drop")
print(as.data.frame(stats))
write.csv(stats, file.path(outdir, "pseudo_day_stats.csv"), row.names = FALSE)

# Per-PC KO-WT comparison (e.g. is PC1 shifted in KO at each day?)
pc_stats <- pd %>% filter(dataset == "kasper_rai1") %>%
  pivot_longer(PC1:PC3, names_to = "PC", values_to = "score") %>%
  group_by(pca, PC, day) %>%
  summarise(diff = mean(score[genotype == "RAI1_KO"]) - mean(score[genotype == "WT"]),
            p_ttest = t.test(score[genotype == "RAI1_KO"], score[genotype == "WT"])$p.value,
            .groups = "drop")
write.csv(pc_stats, file.path(outdir, "pc_ko_vs_wt_stats.csv"), row.names = FALSE)

# Top loadings of PC1/PC2 (batch-corrected) for interpretation
ld <- as_tibble(pca_bc$pca$rotation[, 1:3], rownames = "gene_id")
if (!is.na(f_annot) && file.exists(f_annot)) {
  ld <- left_join(ld, read.delim(f_annot), by = "gene_id")
}
write.csv(ld %>% arrange(desc(abs(PC1))), file.path(outdir, "pca_loadings_batchcorrected.csv"), row.names = FALSE)

sessionInfo()