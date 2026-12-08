#!/usr/bin/env Rscript
# 0_prepare_data_cn.R
#
# Human counterpart of the mouse data prep (data/mouse_vs_human/*). Builds the three input tables
# used by scripts 1-3 for the dual-SMAD cortical neuron (cn_rnaseq) RAI1 time course:
#   gene_expected_count.tsv, sample_metadata.tsv, gene_annotation.tsv
#
# Design: WT / RAI1 het / RAI1 KO, d0 (hESC) / d20 / d34 / d60, 4 replicates each (RSEM expected counts).
# As in code/cn_rnaseq/deseq2/s1_deseq2.r, Rai1-het_d34_rep1 and Rai1-het_d60_rep4 are removed.
#
# Run from the project root (2025_rai1_hNeuron_public_atac):
#   Rscript code/cn_rnaseq/acceleration/0_prepare_data_cn.R

suppressPackageStartupMessages({ library(dplyr); library(tibble) })

f_count <- "../symlink_rai1_hesc/first_submission/data/cn_rnaseq/blueberry_output/combine_counts/gene_expected_count.txt"
outdir  <- "data/cn_rnaseq/acceleration"
drop_samples <- c("Rai1-het_d34_rep1", "Rai1-het_d60_rep4")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

raw <- read.delim(f_count, check.names = FALSE)
colnames(raw) <- sub("\\|expected_count$", "", colnames(raw))
stopifnot(!anyDuplicated(raw$gene_id))
cnt <- as.matrix(raw[, -1]); rownames(cnt) <- raw$gene_id
cnt <- cnt[, !colnames(cnt) %in% drop_samples]

geno_label <- c(wt = "WT", het = "RAI1_HET", ko = "RAI1_KO")
meta <- tibble(original_id = colnames(cnt)) %>%
  mutate(g        = sub("^Rai1-([a-z]+)_d.*", "\\1", original_id),
         day      = as.numeric(sub(".*_d(\\d+)_rep.*", "\\1", original_id)),
         rep      = as.integer(sub(".*_rep(\\d+)$", "\\1", original_id)),
         dataset  = "cn_rnaseq",
         genotype = unname(geno_label[g]),
         sample   = sprintf("cn_rai1%s_rep%d_d%d", g, rep, day)) %>%
  arrange(factor(genotype, c("WT", "RAI1_HET", "RAI1_KO")), day, rep) %>%
  select(sample, dataset, genotype, day, rep, original_id)
stopifnot(!anyNA(meta$genotype), !anyNA(meta$day))

cnt <- cnt[, meta$original_id]; colnames(cnt) <- meta$sample
print(table(meta$genotype, meta$day))

# Gene IDs in this table are already HGNC symbols
annot <- tibble(gene_id = rownames(cnt), gene_name = rownames(cnt))

write.table(data.frame(gene_id = rownames(cnt), cnt, check.names = FALSE),
            file.path(outdir, "gene_expected_count.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(meta,  file.path(outdir, "sample_metadata.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(annot, file.path(outdir, "gene_annotation.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message(nrow(cnt), " genes x ", ncol(cnt), " samples written to ", outdir)
