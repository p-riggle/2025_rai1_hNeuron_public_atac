# ============================================================
# TF EXPRESSION ANALYSIS: FOUR MOTIF ENRICHMENT CATEGORIES
#
# Jobs:
# 1. Concordant up
# 2. Concordant down
# 3. Discordant up
# 4. Discordant down
#
# Each job selects its own top 10 TFs and generates barplots
# of WT vs KO at d3 and d7.
# ============================================================


# ============================================================
# 1. CONFIGURATION
# ============================================================
# run from rai1_hesc in GL

IN_DIR <- "2025_rai1_hNeuron_public_atac"

OUT_DIR <- "2025_rai1_hNeuron_public_atac/results/ATACseq/RNA_correlation/TF_Expression_barplots"

EXPRESSION_FILE <- "data/ineuron/gene_TPM.annot.txt"

# discordant_up means the GENE is UP; chromatin closed.
MOTIF_FILES <- c(
  "concordant_up"   = "results/ATACseq/RNA_correlation/motifs/volcano/up_vs_background_known_motifs_parsed.csv",
  "concordant_down" = "results/ATACseq/RNA_correlation/motifs/volcano/down_vs_background_known_motifs_parsed.csv",
  "discordant_up"   = "results/ATACseq/RNA_correlation/motifs_discordant/volcano/closed_vs_background_known_motifs_parsed.csv",
  "discordant_down" = "results/ATACseq/RNA_correlation/motifs_discordant/volcano/open_vs_background_known_motifs_parsed.csv"
)

TOP_N <- 10

MOTIF_COLUMN <- "motif"
PVALUE_COLUMN <- "pvalue"
GENE_COLUMN <- "external_gene_name"

GENOTYPE_ORDER <- c("wt", "ko")
DAY_ORDER <- c("d3", "d7")

SAMPLE_PATTERN <- "^(wt|het|ko)_(d[0-9]+)_s([0-9]+)$"

PLOT_WIDTH <- 5
PLOT_HEIGHT <- 4

TF_NAME_MAP <- c(
  "HNF6"    = "ONECUT1",
  "HNF6B"   = "ONECUT2",
  "CUX2"    = "CUX2",
  "ZIC3"    = "ZIC3",
  "ZIC2"    = "ZIC2",
  "JUN-AP1" = "JUN",
  "FOSL2"   = "FOSL2",
  "CUX1"    = "CUX1"
)

# ============================================================
# 2. LOAD LIBRARIES
# ============================================================

library(tidyverse)
library(readxl)
library(ggplot2)
library(gridExtra)


# ============================================================
# 3. CREATE OUTPUT DIRECTORY
# ============================================================

dir.create(
  OUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 4. FUNCTION TO READ INPUT FILES
# ============================================================

read_input <- function(filepath) {

  if (!file.exists(filepath)) {
    stop("File not found: ", filepath)
  }

  extension <- tolower(
    tools::file_ext(filepath)
  )

  if (extension %in% c("xlsx", "xls")) {

    data <- read_excel(filepath)

  } else if (extension == "csv") {

    data <- read.csv(
      filepath,
      check.names = FALSE
    )

  } else if (extension %in% c("txt", "tsv")) {

    data <- read.delim(
      filepath,
      check.names = FALSE
    )

  } else {

    stop("Unsupported file format: ", extension)

  }

  return(as.data.frame(data))

}


# ============================================================
# 5. READ AND CLEAN TPM EXPRESSION DATA
# ============================================================

expression_path <- file.path(
  IN_DIR,
  EXPRESSION_FILE
)

tpm <- read_input(expression_path)

# Check annotation columns

annotation_columns <- c(
  "gene_id",
  "entrezgene_id",
  "external_gene_name",
  "description"
)

if (!all(annotation_columns %in% colnames(tpm))) {
  stop("Expected TPM annotation columns were not found.")
}

# ------------------------------------------------------------
# Original sample reordering
# ------------------------------------------------------------

# The input file has 36 sample columns.
# Their original order is:
# 11876-BZ-1, 11876-BZ-10, ..., 11876-BZ-19,
# 11876-BZ-2, 11876-BZ-20, ..., etc.
#
# This permutation reproduces the original column ordering
# from the previous expression plotting script.
#
# The original script selected repeated columns and removed
# the duplicate positions 24 and 27. The permutation below
# represents the resulting 36 unique sample columns.

sample_columns <- colnames(tpm)[
  !colnames(tpm) %in% annotation_columns
]

if (length(sample_columns) != 36) {
  stop(
    "Expected 36 TPM sample columns, but found ",
    length(sample_columns)
  )
}

sample_order <- c(
  1, 12, 23, 31,
  5:8,
  18:21,
  32:35,
  9:11,
  13,
  22,
  24:26,
  36,
  2:4,
  14:17,
  27:30
)

# Reorder sample columns

tpm <- tpm %>%
  select(
    all_of(annotation_columns),
    all_of(sample_columns[sample_order])
  )

# ------------------------------------------------------------
# Rename sample columns using original naming convention
# ------------------------------------------------------------

new_colnames <- c(

  "wt_d0_s1", "wt_d0_s2", "wt_d0_s3", "wt_d0_s4",

  "wt_d3_s1", "wt_d3_s2", "wt_d3_s3", "wt_d3_s4",

  "wt_d7_s1", "wt_d7_s2", "wt_d7_s3", "wt_d7_s4",

  "het_d0_s1", "het_d0_s2", "het_d0_s3", "het_d0_s4",

  "het_d3_s1", "het_d3_s2", "het_d3_s3", "het_d3_s4",

  "het_d7_s1", "het_d7_s2", "het_d7_s3", "het_d7_s4",

  "ko_d0_s1", "ko_d0_s2", "ko_d0_s3", "ko_d0_s4",

  "ko_d3_s1", "ko_d3_s2", "ko_d3_s3", "ko_d3_s4",

  "ko_d7_s1", "ko_d7_s2", "ko_d7_s3", "ko_d7_s4"

)

colnames(tpm)[5:40] <- new_colnames

# Check final column names

cat("\nCleaned TPM sample columns:\n")
print(colnames(tpm)[5:40])

# Use official gene symbols for matching

tpm <- tpm %>%
  mutate(
    gene_symbol = toupper(
      as.character(external_gene_name)
    )
  )


# ============================================================
# 6. RESHAPE TPM DATA INTO LONG FORMAT
# ============================================================

expression_long <- tpm %>%

  pivot_longer(

    cols = all_of(new_colnames),

    names_to = c(
      "genotype",
      "day",
      "replicate"
    ),

    names_pattern = "(wt|het|ko)_(d[0-9]+)_s([0-9]+)",

    values_to = "TPM"

  ) %>%

  # Keep only the genotypes and days to be plotted

  filter(
    genotype %in% GENOTYPE_ORDER,
    day %in% DAY_ORDER
  ) %>%

  mutate(

    TPM = as.numeric(TPM),

    genotype = factor(
      genotype,
      levels = GENOTYPE_ORDER
    ),

    day = factor(
      day,
      levels = DAY_ORDER
    )

  )


# ============================================================
# 7. DEFINE COLOR SCHEME
# ============================================================

my_colors <- c(
  "wt"  = "#7b7b7b",
  "ko"  = "#bd6565"
)


# ============================================================
# 8. TF NAME MAPPING FUNCTION
# ============================================================

map_tf_name <- function(tf_name) {

  map_names <- toupper(
    names(TF_NAME_MAP)
  )

  match_index <- match(
    tf_name,
    map_names
  )

  if (!is.na(match_index)) {

    return(
      unname(TF_NAME_MAP[match_index])
    )

  }

  return(tf_name)

}


# ============================================================
# 9. FUNCTION TO PLOT TF EXPRESSION
# ============================================================

plot_TF_expression <- function(gene_name) {

  gene_data <- expression_long %>%

    filter(
      gene_symbol == toupper(gene_name),
      !is.na(TPM)
    )

  if (nrow(gene_data) == 0) {

    message(
      "Skipping ",
      gene_name,
      ": no expression data."
    )

    return(NULL)

  }

  # Calculate mean and SEM

  gene_summary <- gene_data %>%

    group_by(
      genotype,
      day
    ) %>%

    summarize(

      mean_TPM = mean(TPM, na.rm = TRUE),

      sem_TPM = sd(TPM, na.rm = TRUE) /
        sqrt(sum(!is.na(TPM))),

      .groups = "drop"

    ) %>%

    mutate(

      upper = mean_TPM + sem_TPM,

      lower = pmax(
        0,
        mean_TPM - sem_TPM
      )

    )

  # Plot

  dodge_width <- 0.8

  p <- ggplot(

    gene_summary,

    aes(
      x = day,
      y = mean_TPM,
      fill = genotype,
      group = genotype
    )

  ) +

    # Bars show the mean

    geom_col(
      position = position_dodge(width = dodge_width),
      width = 0.7,
      color = "black",
      linewidth = 0.4
    ) +

    # Error bars show mean +/- SEM

    geom_errorbar(

      aes(
        ymin = lower,
        ymax = upper
      ),

      position = position_dodge(width = dodge_width),
      width = 0.2,
      linewidth = 0.5

    ) +

    # Individual replicate points

    geom_point(

      data = gene_data,

      aes(
        x = day,
        y = TPM,
        fill = genotype
      ),

      inherit.aes = FALSE,

      position = position_jitterdodge(
        jitter.width = 0.15,
        jitter.height = 0,
        dodge.width = dodge_width
      ),

      shape = 21,
      color = "black",
      size = 1.8,
      show.legend = FALSE

    ) +

    scale_fill_manual(
      values = my_colors
    ) +

    scale_x_discrete(
      limits = DAY_ORDER
    ) +

    # Start bars at zero

    scale_y_continuous(
      expand = expansion(mult = c(0, 0.08))
    ) +

    labs(

      title = gene_name,

      x = "Differentiation Day",

      y = "Expression (TPM)",

      fill = "Genotype"

    ) +

    theme_classic(
      base_size = 12
    ) +

    theme(

      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 14
      ),

      axis.title = element_text(
        face = "bold"
      ),

      legend.position = "bottom"

    )

  return(p)

}


# ============================================================
# 10. MAIN ANALYSIS FUNCTION
# ============================================================

run_TF_analysis <- function(job_name, motif_filename) {

  cat("\n\n")
  cat("============================================\n")
  cat("RUNNING:", job_name, "\n")
  cat("============================================\n")

  # Create separate output directory

  job_out <- file.path(
    OUT_DIR,
    job_name
  )

  dir.create(
    job_out,
    recursive = TRUE,
    showWarnings = FALSE
  )

  # ----------------------------------------------------------
  # A. Read motif spreadsheet
  # ----------------------------------------------------------

  motif_path <- file.path(
    IN_DIR,
    motif_filename
  )

  motif_data <- read_input(motif_path)

  required_columns <- c(
    MOTIF_COLUMN,
    PVALUE_COLUMN
  )

  if (!all(required_columns %in% colnames(motif_data))) {

    stop(
      "Missing required motif columns in ",
      motif_filename
    )

  }

  # ----------------------------------------------------------
  # B. Select top 10 motifs by p-value
  # ----------------------------------------------------------

  motif_data[[PVALUE_COLUMN]] <-
    as.numeric(motif_data[[PVALUE_COLUMN]])

  top_motifs <- motif_data %>%

    filter(
      !is.na(.data[[PVALUE_COLUMN]])
    ) %>%

    arrange(
      .data[[PVALUE_COLUMN]]
    ) %>%

    slice_head(
      n = TOP_N
    ) %>%

    mutate(

      motif_name = as.character(
        .data[[MOTIF_COLUMN]]
      ),

      TF_original = sub(
        "\\(.*",
        "",
        motif_name
      ),

      TF_original = toupper(
        trimws(TF_original)
      )

    )

  # ----------------------------------------------------------
  # C. Extract TF gene symbols
  # ----------------------------------------------------------

  top_motifs$TF_gene <- vapply(

    top_motifs$TF_original,

    map_tf_name,

    FUN.VALUE = character(1)

  )

  # Exclude unknown motifs

  top_motifs <- top_motifs %>%

    filter(

      !grepl(
        "UNKNOWN",
        TF_gene,
        ignore.case = TRUE
      ),

      TF_gene != ""

    )

  # ----------------------------------------------------------
  # D. Match TF genes to TPM expression data
  # ----------------------------------------------------------

  available_genes <- unique(
    expression_long$gene_symbol
  )

  top_motifs <- top_motifs %>%

    mutate(

      matched_gene = TF_gene %in% available_genes

    )

  matched_tfs <- top_motifs %>%

    filter(matched_gene)

  # Save motif matching results

  write.csv(

    top_motifs,

    file.path(
      job_out,
      "Top10_TF_Motif_Matches.csv"
    ),

    row.names = FALSE

  )

  # Print matching results

  cat("\nMatched TFs:\n")
  print(matched_tfs$TF_gene)

  cat("\nUnmatched TFs:\n")

  print(
    top_motifs$TF_gene[
      !top_motifs$matched_gene
    ]
  )

  if (nrow(matched_tfs) == 0) {

    warning(
      "No TF genes matched in ",
      job_name
    )

    return(NULL)

  }

  # ----------------------------------------------------------
  # E. Generate individual expression plots
  # ----------------------------------------------------------

  tf_genes <- unique(
    matched_tfs$TF_gene
  )

  tf_plots <- lapply(
    tf_genes,
    plot_TF_expression
  )

  names(tf_plots) <- tf_genes

  tf_plots <- tf_plots[
    !vapply(
      tf_plots,
      is.null,
      logical(1)
    )
  ]

  # ----------------------------------------------------------
  # F. Save individual PDF plots
  # ----------------------------------------------------------

  for (gene in names(tf_plots)) {

    ggsave(

      filename = file.path(
        job_out,
        paste0(
          "TF_expression_",
          gene,
          ".pdf"
        )
      ),

      plot = tf_plots[[gene]],

      width = PLOT_WIDTH,

      height = PLOT_HEIGHT

    )

  }

  # ----------------------------------------------------------
  # G. Generate combined PDF
  # ----------------------------------------------------------

  if (length(tf_plots) > 0) {

    combined_plot <- marrangeGrob(

      grobs = unname(tf_plots),

      nrow = 2,

      ncol = 2,

      top = paste(
        "TF Expression:",
        gsub("_", " ", job_name)
      )

    )

    ggsave(

      filename = file.path(
        job_out,
        "Combined_TF_Expression.pdf"
      ),

      plot = combined_plot,

      width = 10,

      height = 8

    )

  }

  # ----------------------------------------------------------
  # H. Save expression data
  # ----------------------------------------------------------

  tf_expression_results <- expression_long %>%

    filter(
      gene_symbol %in% toupper(tf_genes)
    )

  write.csv(

    tf_expression_results,

    file.path(
      job_out,
      "Top10_TF_Expression_Data.csv"
    ),

    row.names = FALSE

  )

  # ----------------------------------------------------------
  # I. Completion summary
  # ----------------------------------------------------------

  cat("\nCompleted:", job_name, "\n")

  cat(
    "Number of motifs:",
    nrow(top_motifs),
    "\n"
  )

  cat(
    "Matched TFs:",
    length(tf_genes),
    "\n"
  )

  cat(
    "Plots generated:",
    length(tf_plots),
    "\n"
  )

  return(

    data.frame(

      job = job_name,

      top_motifs = nrow(top_motifs),

      matched_TFs = length(tf_genes),

      plots_generated = length(tf_plots)

    )

  )

}


# ============================================================
# 11. RUN ALL FOUR ANALYSES
# ============================================================

job_results <- list()

for (job in names(MOTIF_FILES)) {

  job_results[[job]] <- tryCatch(

    run_TF_analysis(

      job_name = job,

      motif_filename = MOTIF_FILES[[job]]

    ),

    error = function(e) {

      message(
        "ERROR in ",
        job,
        ": ",
        e$message
      )

      NULL

    }

  )

}


# ============================================================
# 12. SAVE OVERALL SUMMARY
# ============================================================

job_results <- Filter(
  Negate(is.null),
  job_results
)

if (length(job_results) > 0) {

  summary_table <- bind_rows(
    job_results
  )

  write.csv(

    summary_table,

    file.path(
      OUT_DIR,
      "Four_Job_TF_Analysis_Summary.csv"
    ),

    row.names = FALSE

  )

  cat("\n\n")
  cat("============================================\n")
  cat("ALL ANALYSES COMPLETED\n")
  cat("============================================\n")

  print(summary_table)

} else {

  cat("\nNo jobs completed successfully.\n")

}

cat("\nOutput directory:", OUT_DIR, "\n")