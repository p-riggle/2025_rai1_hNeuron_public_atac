
############################################################
# Rai1 iNeuron RNA-seq
# Factorial DESeq2 analysis: Genotype x Time
#
# Genotypes: WT, HET, KO
# Time points: d0, d3, d7
# Replicates: 4 per condition
#
# Main analyses:
# 1. PCA visualization
# 2. Genotype x time interaction test (LRT)
# 3. Six genotype comparisons against WT
# 4. Upregulated/downregulated gene counts
# 5. Export results to Excel and text files
############################################################


############################
# 1. Load packages
############################

library(DESeq2)
library(dplyr)
library(ggplot2)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(openxlsx)


############################
# 2. Import gene count data
############################

count <- read.delim(
  "data/ineuron/gene_expected_count.annot.txt",
  check.names = FALSE
)

# Remove expected_count from sample names
colnames(count) <- gsub(
  "\\.expected_count",
  "",
  colnames(count)
)

# Set gene IDs as row names
rownames(count) <- count$gene_id
count$gene_id <- NULL

# Keep numeric columns only
count <- count[, sapply(count, is.numeric), drop = FALSE]

# Round estimated counts to integers
count <- round(count)

# Check count matrix
str(count)
head(count)


############################
# 3. Reorder samples
############################

# This reproduces the sample ordering
# from your original DESeq2 script.

count <- count[, c(
  1, 12, 23, 31,
  5:8,
  18:21,
  32:35,
  9:13,
  22:26,
  36,
  2:4,
  14:17,
  27:30
)]

# Remove the two duplicate columns
count <- count[, -c(20, 23), drop = FALSE]

# Verify sample numbers and names
print(colnames(count))

if (ncol(count) != 36) {
  stop("Expected 36 samples after reordering. Check sample columns.")
}

if (anyDuplicated(colnames(count))) {
  stop("Duplicate sample names detected. Check sample ordering.")
}

if (anyDuplicated(rownames(count))) {
  stop("Duplicate gene IDs detected. Check the count file.")
}


############################
# 4. Create experimental design
############################

# Each condition has four biological replicates.

conditions <- c(

  # WT
  rep("Rai1.wt_d0", 4),
  rep("Rai1.wt_d3", 4),
  rep("Rai1.wt_d7", 4),

  # HET
  rep("Rai1.het_d0", 4),
  rep("Rai1.het_d3", 4),
  rep("Rai1.het_d7", 4),

  # KO
  rep("Rai1.ko_d0", 4),
  rep("Rai1.ko_d3", 4),
  rep("Rai1.ko_d7", 4)
)

design <- data.frame(
  row.names = colnames(count),
  conditions = conditions
)

# Extract genotype
design$genotype <- sub(
  "^Rai1\\.([a-z]+)_d[0-9]+$",
  "\\1",
  design$conditions
)

# Extract differentiation day
design$day <- sub(
  "^Rai1\\.[a-z]+_d([0-9]+)$",
  "\\1",
  design$conditions
)

# Convert variables into factors
# WT and day 0 are the reference levels.

design$genotype <- factor(
  design$genotype,
  levels = c("wt", "het", "ko")
)

design$day <- factor(
  design$day,
  levels = c("0", "3", "7")
)

# Inspect experimental design
print(design)

# Check number of replicates per condition
print(table(design$genotype, design$day))

# Make sure count columns and metadata match
stopifnot(
  identical(colnames(count), rownames(design))
)


############################
# 5. Create DESeq2 dataset
############################

# Remove genes with very low counts.
# Retain genes with at least 10 counts
# in at least 4 samples.

keep <- rowSums(count >= 10) >= 4

count_filtered <- count[keep, ]

cat("Genes before filtering:", nrow(count), "\n")
cat("Genes after filtering:", nrow(count_filtered), "\n")


############################
# 6. Factorial DESeq2 design
############################

# Model:
# Expression ~ Genotype + Day + Genotype:Day

dds <- DESeqDataSetFromMatrix(
  countData = count_filtered,
  colData = design,
  design = ~ genotype + day + genotype:day
)

# Run Wald test
dds_run <- DESeq(dds)

# Examine model coefficients
resultsNames(dds_run)


############################
# 7. PCA analysis
############################

# Variance stabilizing transformation
# blind = FALSE uses the experimental design
# when estimating the dispersion trend.

vsd <- vst(
  dds_run,
  blind = FALSE
)

# Extract PCA data
PCA_data <- plotPCA(
  vsd,
  intgroup = c("genotype", "day"),
  returnData = TRUE
)

# Percentage of variance explained
percentVar <- round(
  100 * attr(PCA_data, "percentVar")
)

# Define genotype shapes
shape_mapping <- c(
  "wt" = 16,
  "het" = 17,
  "ko" = 15
)

# Define day colors
color_mapping <- c(
  "0" = "lightblue",
  "3" = "cyan",
  "7" = "red"
)

# Generate PCA plot
pca_plot <- ggplot(
  PCA_data,
  aes(
    x = PC1,
    y = PC2,
    shape = genotype,
    color = day
  )
) +
  geom_point(size = 4) +

  scale_shape_manual(
    values = shape_mapping,
    labels = c(
      "wt" = "WT",
      "het" = "HET",
      "ko" = "KO"
    )
  ) +

  scale_color_manual(
    values = color_mapping,
    labels = c(
      "0" = "Day 0",
      "3" = "Day 3",
      "7" = "Day 7"
    )
  ) +

  labs(
    title = "PCA of Rai1 iNeuron RNA-seq",
    x = paste0("PC1: ", percentVar[1], "% variance"),
    y = paste0("PC2: ", percentVar[2], "% variance"),
    shape = "Genotype",
    color = "Differentiation day"
  ) +

  theme_classic() +

  theme(
    text = element_text(
      family = "Helvetica",
      size = 10
    ),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 8),
    legend.position = "right"
  )

print(pca_plot)

ggsave(
  "results/ineuron/revision/deseq2_factorial/pca_genotype_time.pdf",
  plot = pca_plot,
  width = 7,
  height = 5,
  units = "in"
)


############################
# 8. Genotype x time interaction test
############################

# The interaction test asks:
#
# Does the effect of genotype on gene expression
# change across differentiation time?
#
# Full model:
# ~ genotype + day + genotype:day
#
# Reduced model:
# ~ genotype + day
#
# LRT tests whether adding the interaction
# significantly improves the model.

dds_lrt <- DESeq(
  dds,
  test = "LRT",
  reduced = ~ genotype + day
)

interaction_results <- results(
  dds_lrt,
  alpha = 0.05
)

# View interaction results
summary(interaction_results)

# Order by adjusted p-value
interaction_results <- interaction_results[
  order(interaction_results$padj),
]

# Export interaction results
interaction_table <- as.data.frame(
  interaction_results
)

interaction_table$gene_id <- rownames(
  interaction_table
)

# Add Entrez IDs
interaction_table$entrezid <- mapIds(
  org.Hs.eg.db,
  keys = sub("\\.[0-9]+$", "", interaction_table$gene_id),
  column = "ENTREZID",
  keytype = "ENSEMBL",
  multiVals = "first"
)

write.table(
  interaction_table,
  file = "results/ineuron/revision/deseq2_factorial/interaction_results.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Number of significant interaction genes
significant_interactions <- subset(
  interaction_table,
  !is.na(padj) & padj < 0.05
)

cat(
  "Significant genotype x time interaction genes:",
  nrow(significant_interactions),
  "\n"
)


############################
# 9. Six genotype comparisons
############################

# These comparisons determine whether HET or KO
# differs from WT at each individual time point.
#
# At day 0:
# Genotype coefficient alone.
#
# At day 3 and day 7:
# Genotype coefficient + corresponding
# genotype x time interaction coefficient.

coef_names <- resultsNames(dds_run)

print(coef_names)

# Function to identify interaction coefficients
get_interaction_coef <- function(genotype, day) {

  target <- paste0(
    "genotype", genotype, ".day", day
  )

  matches <- which(coef_names == target)

  if (length(matches) != 1) {
    stop(
      paste(
        "Could not uniquely identify coefficient:",
        target,
        "\nCheck resultsNames(dds_run)."
      )
    )
  }

  coef_names[matches]
}


# Function to perform genotype comparisons
get_genotype_result <- function(genotype, day) {

  main_coef <- paste0(
    "genotype_", genotype, "_vs_wt"
  )

  if (!main_coef %in% coef_names) {
    stop(paste("Missing coefficient:", main_coef))
  }

  if (day == "0") {

    # At reference day 0, genotype main effect
    # directly represents mutant versus WT.

    result <- results(
      dds_run,
      name = main_coef,
      alpha = 0.05
    )

  } else {

    # At day 3 or day 7, combine the genotype
    # coefficient with the interaction coefficient.

    interaction_coef <- get_interaction_coef(
      genotype,
      day
    )

    result <- results(
      dds_run,
      contrast = list(
        c(main_coef, interaction_coef)
      ),
      alpha = 0.05
    )
  }

  return(result)
}


# Perform all six comparisons

rstbl_d0_wt.vs.het <- get_genotype_result("het", "0")
rstbl_d0_wt.vs.ko  <- get_genotype_result("ko", "0")

rstbl_d3_wt.vs.het <- get_genotype_result("het", "3")
rstbl_d3_wt.vs.ko  <- get_genotype_result("ko", "3")

rstbl_d7_wt.vs.het <- get_genotype_result("het", "7")
rstbl_d7_wt.vs.ko  <- get_genotype_result("ko", "7")


############################
# 10. Export differential expression tables
############################

restable_list <- list(
  d0_wt.vs.het = rstbl_d0_wt.vs.het,
  d0_wt.vs.ko = rstbl_d0_wt.vs.ko,
  d3_wt.vs.het = rstbl_d3_wt.vs.het,
  d3_wt.vs.ko = rstbl_d3_wt.vs.ko,
  d7_wt.vs.het = rstbl_d7_wt.vs.het,
  d7_wt.vs.ko = rstbl_d7_wt.vs.ko
)

# Create Excel workbook
wb <- createWorkbook()

for (nm in names(restable_list)) {

  restable <- as.data.frame(restable_list[[nm]])

  restable$gene_id <- rownames(restable)

  restable$entrezid <- mapIds(
    org.Hs.eg.db,
    keys = sub("\\.[0-9]+$", "", restable$gene_id),
    column = "ENTREZID",
    keytype = "ENSEMBL",
    multiVals = "first"
  )

  # Write individual text file
  write.table(
    restable,
    file = paste0(
      "results/ineuron/revision/deseq2_factorial/",
      nm,
      ".txt"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  # Add worksheet
  addWorksheet(wb, nm)

  writeData(
    wb,
    sheet = nm,
    x = restable
  )
}

saveWorkbook(
  wb,
  "results/ineuron/revision/deseq2_factorial/DEG_results_genotype_time.xlsx",
  overwrite = TRUE
)


############################
# 11. Identify upregulated and downregulated genes
############################

# Significance threshold:
# Adjusted p-value < 0.05

# Positive log2FC = higher expression in mutant
# Negative log2FC = lower expression in mutant

up_list <- list()
down_list <- list()

for (nm in names(restable_list)) {

  res <- as.data.frame(restable_list[[nm]])

  up_list[[nm]] <- subset(
    res,
    !is.na(padj) &
      padj < 0.05 &
      log2FoldChange > 0
  )

  down_list[[nm]] <- subset(
    res,
    !is.na(padj) &
      padj < 0.05 &
      log2FoldChange < 0
  )
}


############################
# 12. Count differentially expressed genes
############################

degene_n <- data.frame(
  comparison = names(restable_list),

  genotype = c(
    "Heterozygous",
    "Homozygous",
    "Heterozygous",
    "Homozygous",
    "Heterozygous",
    "Homozygous"
  ),

  day = c(
    "d0", "d0",
    "d3", "d3",
    "d7", "d7"
  ),

  up = sapply(up_list, nrow),

  down = sapply(down_list, nrow)
)

print(degene_n)


############################
# 13. Generate DE gene bar plot
############################

# Convert to long format
degene_long <- bind_rows(

  data.frame(
    genotype = degene_n$genotype,
    day = degene_n$day,
    direction = "Upregulated",
    gene_n = degene_n$up
  ),

  data.frame(
    genotype = degene_n$genotype,
    day = degene_n$day,
    direction = "Downregulated",
    gene_n = degene_n$down
  )

)

degene_long$day <- factor(
  degene_long$day,
  levels = c("d0", "d3", "d7")
)

degene_long$genotype <- factor(
  degene_long$genotype,
  levels = c("Heterozygous", "Homozygous")
)

bar_plot <- ggplot(
  degene_long,
  aes(
    x = day,
    y = gene_n,
    fill = direction
  )
) +

  geom_bar(
    stat = "identity",
    position = "stack"
  ) +

  facet_grid(. ~ genotype) +

  scale_y_continuous(
    labels = function(x) format(
      x,
      big.mark = ","
    )
  ) +

  labs(
    title = "Differentially Expressed Genes",
    x = "Days in culture",
    y = "Number of genes",
    fill = "Direction"
  ) +

  theme_classic() +

  theme(
    text = element_text(
      family = "Helvetica",
      size = 10
    ),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 8)
  )

print(bar_plot)

ggsave(
  "results/ineuron/revision/deseq2_factorial/DEG_counts_barplot.pdf",
  plot = bar_plot,
  width = 7,
  height = 4.5,
  units = "in"
)


############################
# 14. Export interaction results to Excel
############################

interaction_wb <- createWorkbook()

addWorksheet(
  interaction_wb,
  "All_interactions"
)

writeData(
  interaction_wb,
  "All_interactions",
  interaction_table
)

addWorksheet(
  interaction_wb,
  "Significant_interactions"
)

writeData(
  interaction_wb,
  "Significant_interactions",
  significant_interactions
)

saveWorkbook(
  interaction_wb,
  "results/ineuron/deseq2/revision/interaction_results.xlsx",
  overwrite = TRUE
)


############################
# 15. Final summary
############################

cat("\n")
cat("====================================\n")
cat("DESeq2 ANALYSIS COMPLETED\n")
cat("====================================\n")

cat("\nSamples analyzed:", ncol(count_filtered), "\n")

cat(
  "\nSignificant genotype x time interactions:",
  nrow(significant_interactions),
  "\n"
)

cat("\nDifferential expression gene counts:\n")

print(degene_n)

cat("\nOutput directory:\n")
cat("results/ineuron/deseq2/revision/\n")

cat("\n====================================\n")
