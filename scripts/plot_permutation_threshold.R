# File:    plot_permutation_threshold.R
# Purpose: Supplementary figure panels for the permutation test and the threshold
#          sensitivity grid, in the manuscript's house style.
# Style:   theme_classic() throughout (as used for the main figures), axis text 15pt black,
#          and the main-figure palette: #901b1e as the primary colour, grey as the secondary.
# Inputs:  results/permutation_null_distribution.csv  (written by permutation_intersection.py)
#          results/threshold_sensitivity.csv          (written by threshold_sensitivity.py)
# Usage:   Rscript scripts/plot_permutation_threshold.R
# Outputs: results/permutation_null_distribution_R.pdf
#          results/threshold_sensitivity_R.pdf

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(readr); library(scales)
})

MAIN  <- "#901b1e"   # primary colour of the main figures
SECOND <- "grey"     # secondary colour of the main figures

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[1] else file.path(dirname(dirname(
  normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))))
res <- file.path(root, "results")

base_theme <- theme_classic() +
  theme(axis.text = element_text(size = 15, color = "black"),
        axis.title = element_text(size = 15, color = "black"),
        plot.title = element_text(size = 15, color = "black"))

# ---- 1. permutation null distribution ---------------------------------------------
null_df <- read_csv(file.path(res, "permutation_null_distribution.csv"),
                    show_col_types = FALSE)
observed <- unique(null_df$observed_intersection)
n_perm <- sum(null_df$n_permutations)
null_mean <- sum(null_df$intersection_size * null_df$n_permutations) / n_perm

p_perm <- ggplot(null_df, aes(x = intersection_size, y = n_permutations)) +
  geom_col(fill = SECOND, width = 0.9) +
  geom_vline(xintercept = observed, colour = MAIN, linewidth = 1) +
  annotate("text", x = observed, y = max(null_df$n_permutations) * 0.95,
           label = paste0("observed = ", observed), colour = MAIN,
           hjust = 1.1, size = 5) +
  annotate("text", x = null_mean, y = max(null_df$n_permutations),
           label = paste0("null mean = ", round(null_mean, 1)), colour = "black",
           hjust = -0.15, vjust = 0.4, size = 5) +
  # bars sit on the axis; headroom only at the far end
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  scale_x_continuous(breaks = pretty_breaks(n = 8),
                     expand = expansion(mult = c(0.02, 0.10))) +
  labs(x = "Triple-intersection size per permutation",
       y = paste0("Permutations (n = ", comma(n_perm), ")")) +
  base_theme

ggsave(file.path(res, "permutation_null_distribution_R.pdf"), p_perm,
       width = 7, height = 5)

# ---- 2. threshold sensitivity grid --------------------------------------------------
thr <- read_csv(file.path(res, "threshold_sensitivity.csv"), show_col_types = FALSE) %>%
  distinct(var_cutoff, corr_cutoff, intersection_size, is_published_cutoff) %>%
  # label colour is decided up front so the tile fill never swallows the number
  mutate(dark_tile = intersection_size > mean(range(intersection_size)))

p_thr <- ggplot(thr, aes(x = factor(corr_cutoff), y = factor(var_cutoff),
                         fill = intersection_size)) +
  geom_tile(colour = "white", linewidth = 1.2) +
  # mark the cutoff used in the manuscript without adding a second colour
  geom_tile(data = filter(thr, is_published_cutoff),
            colour = "black", linewidth = 1.2, fill = NA) +
  geom_text(aes(label = intersection_size, colour = dark_tile),
            size = 5, show.legend = FALSE) +
  scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white")) +
  scale_fill_gradient(low = "white", high = MAIN, name = "Targets in\nintersection") +
  labs(x = "Absolute Spearman correlation cutoff",
       y = "Residual variance cutoff") +
  coord_fixed() +
  base_theme +
  theme(legend.title = element_text(size = 13, color = "black"),
        legend.text = element_text(size = 13, color = "black"))

ggsave(file.path(res, "threshold_sensitivity_R.pdf"), p_thr, width = 7, height = 5.5)

cat("Figures written to:\n",
    file.path(res, "permutation_null_distribution_R.pdf"), "\n",
    file.path(res, "threshold_sensitivity_R.pdf"), "\n", sep = "")
cat("observed =", observed, "| null mean =", round(null_mean, 2),
    "| intersection range =", min(thr$intersection_size), "-",
    max(thr$intersection_size), "\n")
