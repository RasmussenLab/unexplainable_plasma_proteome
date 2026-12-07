# File:    plot_abundance_by_correlation.R
# Purpose: Supplementary Figure 1c and 1d, relative abundance rank and below-LOD percentage for
#          targets with versus without an Olink-SomaScan correlation.
# Inputs:  results/abundance_by_correlation.csv (written by abundance_by_correlation.py)
# Usage:   Rscript scripts/plot_abundance_by_correlation.R
# Outputs: results/abundance_rank_R.pdf, results/below_lod_by_correlation_R.pdf

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(readr)
})

MAIN <- "#901b1e"
SECOND <- "grey"

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[1] else file.path(dirname(dirname(
  normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))))
res <- file.path(root, "results")

base_theme <- theme_bw() +
  theme(axis.text = element_text(size = 15, color = "black"),
        axis.title = element_text(size = 15, color = "black"),
        legend.position = "none",
        panel.grid.minor = element_blank())

dat <- read_csv(file.path(res, "abundance_by_correlation.csv"), show_col_types = FALSE) %>%
  mutate(group = factor(ifelse(soma_olink_correlated, "Correlated", "No correlation"),
                        levels = c("No correlation", "Correlated")))

panel <- function(df, yvar, ylab) {
  df <- filter(df, !is.na(.data[[yvar]]))
  n <- df %>% count(group)
  ggplot(df, aes(x = group, y = .data[[yvar]], fill = group)) +
    geom_violin(colour = NA, alpha = 0.55, width = 0.85, scale = "width", adjust = 1.3) +
    geom_boxplot(width = 0.16, outlier.size = 0.5, outlier.alpha = 0.4,
                 fill = "white", colour = "black") +
    scale_fill_manual(values = c(`No correlation` = MAIN, Correlated = SECOND)) +
    scale_x_discrete(labels = paste0(n$group, "\n(n = ", format(n$n, big.mark = ",", trim = TRUE), ")")) +
    labs(x = NULL, y = ylab) +
    base_theme
}

p_rank <- panel(dat, "abundance_rank_olink", "Relative abundance rank (Olink)")
ggsave(file.path(res, "abundance_rank_R.pdf"), p_rank, width = 6, height = 6)

p_lod <- panel(dat, "below_lod_pct", "Samples below LOD [%]")
ggsave(file.path(res, "below_lod_by_correlation_R.pdf"), p_lod, width = 6, height = 6)

cat("Figures written to:\n",
    file.path(res, "abundance_rank_R.pdf"), "\n",
    file.path(res, "below_lod_by_correlation_R.pdf"), "\n", sep = "")
