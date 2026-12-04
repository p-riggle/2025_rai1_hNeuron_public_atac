#!/usr/bin/env Rscript
# Side-by-side volcano plots of HOMER knownResults.txt for DISCORDANT open vs closed peaks
# X-axis: only positive values (log2 fold enrichment >= 0)
# y = -log10(p-value)
#
# Open   = peak more open in KO, gene down in KO
# Closed = peak less open in KO, gene up in KO
#
# Usage:  Rscript atac_discordant_homer_known_volcano_sidebyside.R [homer_dir] [out_dir]
# Needs:  ggplot2, ggrepel, dplyr, readr, patchwork

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(dplyr)
  library(readr)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
HOMER_DIR <- if (length(args) >= 1) args[1] else
  "results/ATACseq/RNA_correlation/motifs_discordant"
OUT_DIR   <- if (length(args) >= 2) args[2] else file.path(HOMER_DIR, "volcano")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

SETS <- c(open_vs_background   = "More open in KO, gene down",
          closed_vs_background = "Less open in KO, gene up")
DESC <- list(
  open_vs_background   = c(fg = "open peaks",   bg = "background"),
  closed_vs_background = c(fg = "closed peaks", bg = "background")
)
COLS <- setNames(c("firebrick", "steelblue", "grey75"), c(unname(SETS), "Not significant"))

Q_CUT      <- 0.05   # Benjamini q-value threshold for "significant"
FC_CUT     <- 0.25   # |log2 FC| threshold for coloring
N_LABEL    <- 10     # label top N motifs per plot
PSEUDO_PCT <- 0.1    # pseudocount added to percentages to avoid log(0)

read_known <- function(path) {
  d <- read_tsv(path, skip = 1, col_names = FALSE, show_col_types = FALSE,
                col_types = cols(.default = col_character()))
  stopifnot(ncol(d) >= 9)
  d <- d[, 1:9]
  names(d) <- c("motif", "consensus", "pvalue", "logp", "qvalue",
                "n_target", "pct_target", "n_bg", "pct_bg")
  d %>%
    mutate(
      logp       = as.numeric(logp),
      qvalue     = as.numeric(qvalue),
      pct_target = as.numeric(sub("%", "", pct_target)),
      pct_bg     = as.numeric(sub("%", "", pct_bg)),
      neglog10p  = -logp / log(10),
      log2fc     = log2((pct_target + PSEUDO_PCT) / (pct_bg + PSEUDO_PCT)),
      label      = sub("/.*$", "", motif)
    )
}

d <- bind_rows(lapply(names(SETS), function(r) {
  f <- file.path(HOMER_DIR, r, "knownResults.txt")
  if (!file.exists(f)) stop("Missing: ", f)
  read_known(f) %>%
    mutate(
      run = r,
      set = SETS[[r]],
      sig = qvalue < Q_CUT & abs(log2fc) >= FC_CUT,
      grp = factor(ifelse(sig, set, "Not significant"), levels = names(COLS))
    )
}))

# Parsed tables, for looking up individual motifs
for (r in names(SETS))
  write.csv(select(filter(d, run == r), -run, -set, -grp),
            file.path(OUT_DIR, paste0(r, "_known_motifs_parsed.csv")), row.names = FALSE)

plots <- lapply(names(SETS), function(run) {
  d_subset <- filter(d, .data$run == .env$run)
  lab <- d_subset %>%
    filter(sig) %>%
    arrange(desc(neglog10p)) %>%
    distinct(label, .keep_all = TRUE) %>%
    slice_head(n = N_LABEL)
  ds <- DESC[[run]]
  message(SETS[[run]], ": ", sum(d_subset$sig), " significant motifs (q < ", Q_CUT,
          ", |log2FC| >= ", FC_CUT, ")")

  ggplot(d_subset, aes(log2fc, neglog10p, color = grp)) +
    geom_vline(xintercept = FC_CUT, linetype = "dashed", color = "grey60", linewidth = 0.3) +
    geom_vline(xintercept = 0, linetype = "solid", color = "grey40", linewidth = 0.5) +
    geom_point(data = filter(d_subset, !sig), alpha = 0.5, size = 1.5, color = "grey75") +
    geom_point(data = filter(d_subset, sig),  alpha = 0.85, size = 2) +
    geom_text_repel(data = lab, aes(label = label),
                    size = 3, max.overlaps = Inf,
                    box.padding = 0.4, min.segment.length = 0,
                    show.legend = FALSE,
                    segment.color = "grey50", segment.size = 0.3) +
    scale_color_manual(values = COLS, name = NULL, drop = FALSE) +
    scale_x_continuous(limits = c(0, NA)) +  # only positive enrichment
    labs(
      title = SETS[[run]],
      x = paste0("log2 fold enrichment (% ", ds["fg"], " / % ", ds["bg"], ")"),
      y = expression(-log[10](italic(P)))
    ) +
    theme_classic(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      legend.position = "bottom",
      plot.title = element_text(face = "bold", hjust = 0.5)
    )
})

combined <- plots[[1]] + plots[[2]] +
  plot_layout(ncol = 2) &
  theme(legend.position = "none")
combined <- combined +
  plot_annotation(
    title = "HOMER known motifs: Discordant peaks vs background (positive enrichment only)",
    caption = sprintf("Colored: q < %g and log2 fold enrichment >= %g; grey: not significant", Q_CUT, FC_CUT),
    theme = theme(plot.title = element_text(size = 14, face = "bold", hjust = 0.5))
  )

ggsave(file.path(OUT_DIR, "sidebyside_open_closed_volcano_positive_xaxis.pdf"),
       combined, width = 14, height = 6)
ggsave(file.path(OUT_DIR, "sidebyside_open_closed_volcano_positive_xaxis.png"),
       combined, width = 14, height = 6, dpi = 300)

message("Done. Output in ", OUT_DIR)
