# iNeuron RNA-seq: DESeq2 (~conditions) + LFC shrinkage with type = "normal"
# Het/KO vs WT at d0, d3, d7.
#
# Usage:
#   Interactive: edit the CONFIG block below and source the script.
#   Command line: Rscript R2_ineuron_shrunk_deseq2.R <base_dir> [count_file] [out_subdir]
#     e.g. Rscript R2_ineuron_shrunk_deseq2.R /path/to/project
#
# All input/output paths are built from `base_dir`, so you only change one value (base_dir 2025_rai1_hNeuron_public_atac)

#if (!require("BiocManager", quietly = TRUE))
#    install.packages("BiocManager")
#
#BiocManager::install("DESeq2")


suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(dplyr)
  library(openxlsx)
})

# ============================ CONFIG ============================
args <- commandArgs(trailingOnly = TRUE)

cfg <- list(
  base_dir   = if (length(args) >= 1) args[1] else ".",            # project root
  count_file = if (length(args) >= 2) args[2] else "data/ineuron/gene_expected_count.annot.txt",  # relative to base_dir (or absolute)
  out_subdir = if (length(args) >= 3) args[3] else "results/ineuron/revision/deseq2_shrunk",               # relative to base_dir

  # Column handling (indices refer to numeric columns AFTER removing gene_id).
  # Set reorder_cols / drop_cols to NULL to skip.
  reorder_cols = c(1,12,23,31,5:8,18:21,32:35,9:13,22:26,36,2:4,14:17,27:30),
  drop_cols    = c(20, 23),   # applied after reordering

  # One label per column, in the final column order. Format: Rai1.<geno>_d<day>
  conditions = c(
    rep("Rai1.wt_d0", 4),  rep("Rai1.wt_d3", 4),  rep("Rai1.wt_d7", 4),
    rep("Rai1.het_d0", 4), rep("Rai1.het_d3", 4), rep("Rai1.het_d7", 4),
    rep("Rai1.ko_d0", 4),  rep("Rai1.ko_d3", 4),  rep("Rai1.ko_d7", 4)
  ),

  ref_genotype = "wt",
  genotypes    = c("het", "ko"),
  days         = c("d0", "d3", "d7"),

  alpha        = 0.05,
  lfc_cut      = 0,       # 0 = padj only (as in original); set to 1 for |shrunk log2FC| > 1
  min_count    = 10,      # prefilter: keep genes with >= min_count in >= min_samples samples
  min_samples  = 3,
  annotate     = FALSE,    # add SYMBOL/ENTREZID via org.Hs.eg.db (set FALSE to skip)
  orgdb        = "org.Hs.eg.db"
)
# ================================================================

resolve <- function(p) if (grepl("^(/|~|[A-Za-z]:)", p)) p else file.path(cfg$base_dir, p)
count_path <- resolve(cfg$count_file)
outdir     <- resolve(cfg$out_subdir)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
message("Base dir : ", normalizePath(cfg$base_dir))
message("Counts   : ", count_path)
message("Output   : ", outdir)

# ---- Load counts ----
count <- read.delim(count_path, check.names = FALSE)
colnames(count) <- gsub(".expected_count", "", colnames(count))
rownames(count) <- count$gene_id
count$gene_id <- NULL
count <- count[, sapply(count, is.numeric)]
count <- round(count)

if (!is.null(cfg$reorder_cols)) count <- count[, cfg$reorder_cols]
if (!is.null(cfg$drop_cols))    count <- count[, -cfg$drop_cols]
stopifnot("conditions length must equal number of count columns" =
            length(cfg$conditions) == ncol(count))
message("Samples used: ", paste(colnames(count), collapse = ", "))

# ---- Design ----
design <- data.frame(row.names = colnames(count), conditions = cfg$conditions)
design$genotype <- sub("^Rai1\\.([a-z]+)_d.*", "\\1", design$conditions)
design$day      <- sub("^Rai1\\.[a-z]+_(d[0-9]+)$", "\\1", design$conditions)
print(design)

# ---- DESeq2 (design = ~conditions) ----
# betaPrior must be FALSE (default) because lfcShrink(type = "normal") applies the shrinkage itself.
dds <- DESeqDataSetFromMatrix(countData = count, colData = design, design = ~ conditions)
dds <- dds[rowSums(counts(dds) >= cfg$min_count) >= cfg$min_samples, ]
message("Genes tested: ", nrow(dds))
dds <- DESeq(dds)
saveRDS(dds, file.path(outdir, "dds.rds"))

# ---- PCA ----
vsd <- vst(dds, blind = TRUE)
pca_data <- plotPCA(vsd, intgroup = c("genotype", "day"), returnData = TRUE)
pv <- round(100 * attr(pca_data, "percentVar"))
pca_data$day <- factor(sub("d", "", pca_data$day), levels = sub("d", "", cfg$days))
pca <- ggplot(pca_data, aes(PC1, PC2, shape = genotype, color = day)) +
  geom_point(size = 4) +
  scale_shape_manual(values = c(wt = 1, het = 2, ko = 4)) +
  scale_color_manual(values = c("0" = "lightblue", "3" = "cyan", "7" = "red")) +
  xlab(paste0("PC1: ", pv[1], "% variance")) +
  ylab(paste0("PC2: ", pv[2], "% variance")) +
  ggtitle("PCA Plot of RNA-seq Data") +
  theme_classic(base_size = 10)
ggsave(file.path(outdir, "pca.pdf"), pca, width = 6, height = 4.5, units = "in")

# ---- Annotation helper ----
annotate_df <- function(df) {
  if (!isTRUE(cfg$annotate)) return(df)
  if (!requireNamespace(cfg$orgdb, quietly = TRUE)) {
    message(cfg$orgdb, " not installed; skipping annotation."); return(df)
  }
  library(cfg$orgdb, character.only = TRUE)
  db <- get(cfg$orgdb)
  ids <- sub("\\..*$", "", df$gene_id)   # strip Ensembl version suffix if present
  df$symbol   <- mapIds(db, keys = ids, column = "SYMBOL",   keytype = "ENSEMBL", multiVals = "first")
  df$entrezid <- mapIds(db, keys = ids, column = "ENTREZID", keytype = "ENSEMBL", multiVals = "first")
  df
}

# ---- Contrasts: <geno> vs WT at each day, normal shrinkage ----
res_tables <- list()
summary_rows <- list()

for (day in cfg$days) {
  for (g in cfg$genotypes) {
    num <- paste0("Rai1.", g, "_", day)
    den <- paste0("Rai1.", cfg$ref_genotype, "_", day)
    name <- paste0(day, "_", cfg$ref_genotype, ".vs.", g)

    res     <- results(dds, contrast = c("conditions", num, den), alpha = cfg$alpha)
    res_shr <- lfcShrink(dds, contrast = c("conditions", num, den), res = res, type = "normal")

    df <- data.frame(gene_id = rownames(res),
                     baseMean = res$baseMean,
                     log2FoldChange = res$log2FoldChange,          # unshrunk MLE
                     log2FC_shrunk = res_shr$log2FoldChange,       # "normal" shrinkage
                     lfcSE_shrunk = res_shr$lfcSE,
                     stat = res$stat,
                     pvalue = res$pvalue,
                     padj = res$padj)
    df <- annotate_df(df)
    df <- df[order(df$padj), ]
    res_tables[[name]] <- df

    write.table(df, file.path(outdir, paste0("rstbl_", name, ".txt")),
                sep = "\t", quote = FALSE, row.names = FALSE)

    sig  <- !is.na(df$padj) & df$padj < cfg$alpha & abs(df$log2FC_shrunk) > cfg$lfc_cut
    summary_rows[[name]] <- data.frame(
      comparison = name, day = day,
      genotype = ifelse(g == "het", "Heterozygous", "Homozygous"),
      Up   = sum(sig & df$log2FC_shrunk > 0),
      Down = sum(sig & df$log2FC_shrunk < 0))
    message(name, ": up = ", summary_rows[[name]]$Up, ", down = ", summary_rows[[name]]$Down)
  }
}

# ---- DE gene counts: table + bar plot ----
deg <- do.call(rbind, summary_rows)
write.csv(deg, file.path(outdir, "degene_counts.csv"), row.names = FALSE)

deg_long <- rbind(
  data.frame(deg[, c("day", "genotype")], direction = "Up",   gene_n = deg$Up),
  data.frame(deg[, c("day", "genotype")], direction = "Down", gene_n = deg$Down))
deg_long$day <- factor(deg_long$day, levels = cfg$days)

bar <- ggplot(deg_long, aes(day, gene_n, fill = direction)) +
  geom_bar(stat = "identity") +
  facet_grid(. ~ genotype) +
  scale_y_continuous(labels = function(x) format(x, big.mark = ",")) +
  labs(x = "Days in culture", y = "Number of genes", fill = "Direction") +
  theme_classic(base_size = 10)
ggsave(file.path(outdir, "degene_n_bar.pdf"), bar, width = 6, height = 4, units = "in")

# ---- Excel workbook (one tab per comparison) ----
wb <- createWorkbook()
for (nm in names(res_tables)) {
  addWorksheet(wb, nm)
  writeData(wb, nm, res_tables[[nm]])
}
saveWorkbook(wb, file.path(outdir, "degene_list.xlsx"), overwrite = TRUE)

# ---- MA plots using shrunken LFC ----
ma_all <- do.call(rbind, lapply(names(res_tables), function(nm) {
  d <- res_tables[[nm]]; d$comparison <- nm; d
}))
ma_all <- ma_all[!is.na(ma_all$padj), ]
ma_all$sig <- ma_all$padj < cfg$alpha & abs(ma_all$log2FC_shrunk) > cfg$lfc_cut
ma_plot <- ggplot(ma_all, aes(log10(baseMean + 1), log2FC_shrunk, color = sig)) +
  geom_point(size = 0.4, alpha = 0.5) +
  scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "firebrick"), name = paste0("padj<", cfg$alpha)) +
  facet_wrap(~ comparison, ncol = 2) +
  coord_cartesian(ylim = c(-4, 4)) +
  labs(x = "log10 mean normalized counts", y = "log2 fold change (shrunk, normal)") +
  theme_classic(base_size = 10)
ggsave(file.path(outdir, "MA_plots.pdf"), ma_plot, width = 7, height = 9, units = "in")

writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
message("Done. Outputs in: ", outdir)

