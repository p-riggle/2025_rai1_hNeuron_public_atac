#!/usr/bin/env Rscript
# 0_prepare_data_ineuron.R
#
# Human counterpart of the mouse data prep (data/mouse_vs_human/*). Builds the three input tables
# used by scripts 1-3 for the NGN2 iNeuron RAI1 time course:
#   gene_expected_count.tsv, sample_metadata.tsv, gene_annotation.tsv
#
# Design: WT / RAI1 het / RAI1 KO, d0 / d3 / d7, 4 replicates each (RSEM expected counts, Ensembl IDs).
#
# Genotype labels: the core-facility sample descriptions (DemuxStats "iN<geno>day<d>s<n>") are
# mislabelled. The source of truth is code/ineuron/deseq2/S1_ineurons_deseq2.R, which re-orders the
# count columns and then assigns wt/het/ko labels by position. That re-ordering and labelling is
# reproduced here exactly.
#
# Run from the project root (2025_rai1_hNeuron_public_atac):
#   Rscript code/ineuron/acceleration/0_prepare_data_ineuron.R

suppressPackageStartupMessages({ library(dplyr); library(tibble) })

f_count <- "../symlink_rai1_hesc/first_submission/data/ineuron/RNAseq_analysis_11876-BZ/counts/gene_expected_count.annot.txt"
outdir  <- "data/ineuron/acceleration"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

raw <- read.delim(f_count, check.names = FALSE)
stopifnot(!anyDuplicated(raw$gene_id))

# S1's sapply(is.numeric) filter leaves exactly the 36 sample columns in file order
# (verified: entrezgene_id is not numeric), and S1 indexes them in that order.
id_cols <- grep("^11876-BZ-\\d+$", colnames(raw), value = TRUE)
stopifnot(length(id_cols) == 36)

s1_order  <- id_cols[c(1, 12, 23, 31, 5:8, 18:21, 32:35, 9:13, 22:26, 36, 2:4, 14:17, 27:30)][-c(20, 23)]
s1_labels <- rep(c("wt_d0", "wt_d3", "wt_d7", "het_d0", "het_d3", "het_d7", "ko_d0", "ko_d3", "ko_d7"), each = 4)
stopifnot(length(s1_order) == 36, !anyDuplicated(s1_order))

geno_label <- c(wt = "WT", het = "RAI1_HET", ko = "RAI1_KO")
meta <- tibble(original_id = s1_order, lab = s1_labels) %>%
  mutate(g        = sub("_d\\d+$", "", lab),
         day      = as.numeric(sub(".*_d", "", lab)),
         dataset  = "ineuron",
         genotype = unname(geno_label[g])) %>%
  group_by(lab) %>% mutate(rep = row_number()) %>% ungroup() %>%
  mutate(sample = sprintf("ineuron_rai1%s_rep%d_d%d", g, rep, day)) %>%
  select(sample, dataset, genotype, day, rep, original_id)

cnt <- as.matrix(raw[, meta$original_id]); rownames(cnt) <- raw$gene_id
colnames(cnt) <- meta$sample
print(table(meta$genotype, meta$day))
print(as.data.frame(meta[, c("sample", "original_id")]))

annot <- tibble(gene_id = raw$gene_id, gene_name = raw$external_gene_name, entrez_id = raw$entrezgene_id)

write.table(data.frame(gene_id = rownames(cnt), cnt, check.names = FALSE),
            file.path(outdir, "gene_expected_count.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(meta,  file.path(outdir, "sample_metadata.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(annot, file.path(outdir, "gene_annotation.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message(nrow(cnt), " genes x ", ncol(cnt), " samples written to ", outdir)
