# Per-replicate cell type proportions (%) by timepoint and genotype
library(tidyverse)

setwd("/nfs/turbo/umms-siwase/PARIS/rai1_hesc")

# Input is read-only from the symlink; output goes to the public repo
in_csv  <- "symlink_rai1_hesc/results/scRNAseq/4_celltype/celltype_proportions.csv"
out_pdf <- "2025_rai1_hNeuron_public_atac/results/scRNAseq/4_celltype/barplot_celltype_proportion_replicates.pdf"

# Same colors as 5_assign_celltype.R (barplot_celltype_proportion_day_split.pdf)
my_cell_colors <- c(
  "NPC-G2/M" = "hotpink",
  "Neuron"   = "dodgerblue",
  "Mes-WT"   = "forestgreen",
  "Mes-KO"   = "yellowgreen",
  "NPC-G1"   = "purple",
  "gRG"      = "orangered",
  "IPC"      = "gold"
)

df <- read.csv(in_csv) %>%
  mutate(
    Percentage = Proportion * 100,
    Genotype   = factor(Genotype, levels = c("wt", "het", "ko"), labels = c("WT", "Het", "KO")),
    Timepoint  = factor(Timepoint, levels = c("day20", "day60"), labels = c("d20", "d60")),
    Replicate  = sub(".*_(rep[0-9]+)$", "\\1", Sample)
  )

p <- ggplot(df, aes(x = Replicate, y = Percentage, fill = CellType)) +
  geom_col() +
  scale_fill_manual(values = my_cell_colors) +
  facet_grid(~ Timepoint + Genotype) +
  scale_y_continuous(limits = c(0, 100.1), breaks = seq(0, 100, 20), expand = c(0, 0)) +
  labs(title = "Cell Type Proportions per Replicate by Timepoint and Genotype",
       x = "Replicate", y = "Percentage (%)", fill = "Cell type") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p)

ggsave(out_pdf, plot = p, width = 10, height = 6, units = "in")
