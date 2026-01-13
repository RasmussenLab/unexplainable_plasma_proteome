#!/usr/bin/env Rscript
# Custom plotting for GO:CC results

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(tidyr)
})

# Read the GO results
data_dir <- file.path(getwd(), "data")
results_file <- file.path(data_dir, "go_cc_enrichment_results.csv")

if (!file.exists(results_file)) {
  stop("GO results file not found: ", results_file)
}

cat("Reading GO:CC enrichment results...\n")
go_results <- read_csv(results_file, show_col_types = FALSE)

# Parse gene ratios
go_results <- go_results %>%
  mutate(
    GeneRatio_num = as.numeric(sub("/.*", "", GeneRatio)),
    GeneRatio_denom = as.numeric(sub(".*/", "", GeneRatio)),
    GeneRatio_frac = GeneRatio_num / GeneRatio_denom,
    BgRatio_num = as.numeric(sub("/.*", "", BgRatio)),
    BgRatio_denom = as.numeric(sub(".*/", "", BgRatio)),
    BgRatio_frac = BgRatio_num / BgRatio_denom,
    FoldEnrichment = GeneRatio_frac / BgRatio_frac
  )

# Select top terms by nominal p-value
top_n <- 25
go_top <- go_results %>%
  arrange(pvalue) %>%
  head(top_n) %>%
  mutate(Description = factor(Description, levels = rev(Description)))

cat("Plotting top", nrow(go_top), "GO:CC terms...\n")

# Create output directory
plot_dir <- file.path(data_dir, "go_cc_plots")
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

# 1. Horizontal bar plot with nominal p-values
p1 <- ggplot(go_top, aes(x = -log10(pvalue), y = Description)) +
  geom_bar(stat = "identity", fill = "#4575b4", alpha = 0.8) +
  theme_minimal(base_size = 11) +
  labs(
    title = "GO:CC Enrichment Analysis - Core Proteins",
    subtitle = sprintf("Top %d terms by nominal p-value (n=37 core genes mapped)", nrow(go_top)),
    x = "-log10(p-value)",
    y = NULL
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10, color = "gray40"),
    axis.text.y = element_text(size = 9),
    panel.grid.major.y = element_blank()
  )

ggsave(
  file.path(plot_dir, "go_cc_barplot_nominal_pval.png"),
  p1,
  width = 10,
  height = 8,
  dpi = 300
)

# 2. Dot plot with gene count and fold enrichment
p2 <- ggplot(go_top, aes(x = FoldEnrichment, y = Description)) +
  geom_point(aes(size = GeneRatio_num, color = -log10(pvalue)), alpha = 0.8) +
  scale_color_gradient(low = "#fee0d2", high = "#de2d26", name = "-log10(p)") +
  scale_size_continuous(name = "Gene Count", range = c(2, 10)) +
  theme_minimal(base_size = 11) +
  labs(
    title = "GO:CC Enrichment - Dot Plot",
    subtitle = sprintf("Top %d terms (nominal p-value)", nrow(go_top)),
    x = "Fold Enrichment",
    y = NULL
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10, color = "gray40"),
    axis.text.y = element_text(size = 9),
    panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3),
    legend.position = "right"
  )

ggsave(
  file.path(plot_dir, "go_cc_dotplot_fold_enrichment.png"),
  p2,
  width = 11,
  height = 8,
  dpi = 300
)

# 3. Combined plot: p-value vs fold enrichment
p3 <- ggplot(go_top, aes(x = FoldEnrichment, y = -log10(pvalue))) +
  geom_point(aes(size = GeneRatio_num, color = FoldEnrichment), alpha = 0.7) +
  geom_text(
    data = go_top %>% head(10),
    aes(label = Description),
    hjust = -0.05,
    size = 3,
    color = "gray20"
  ) +
  scale_color_gradient2(
    low = "#4575b4", mid = "#fee090", high = "#d73027",
    midpoint = median(go_top$FoldEnrichment),
    name = "Fold\nEnrichment"
  ) +
  scale_size_continuous(name = "Gene Count", range = c(3, 12)) +
  theme_minimal(base_size = 11) +
  labs(
    title = "GO:CC Terms: Enrichment vs Significance",
    subtitle = sprintf("Top %d terms (nominal p-value)", nrow(go_top)),
    x = "Fold Enrichment",
    y = "-log10(p-value)"
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10, color = "gray40"),
    legend.position = "right",
    panel.grid = element_line(color = "gray90", linewidth = 0.3)
  ) +
  expand_limits(x = c(0, max(go_top$FoldEnrichment) * 1.5))

ggsave(
  file.path(plot_dir, "go_cc_scatter_enrichment_vs_pval.png"),
  p3,
  width = 14,
  height = 8,
  dpi = 300
)

# 4. Gene count heatmap-style plot
go_for_heatmap <- go_results %>%
  arrange(pvalue) %>%
  head(30)

p4 <- ggplot(go_for_heatmap, aes(x = 1, y = reorder(Description, -pvalue))) +
  geom_tile(aes(fill = -log10(pvalue)), color = "white", linewidth = 0.5) +
  geom_text(aes(label = GeneRatio_num), color = "white", fontface = "bold", size = 3) +
  scale_fill_gradient(low = "#deebf7", high = "#3182bd", name = "-log10(p)") +
  theme_minimal(base_size = 10) +
  labs(
    title = "GO:CC Terms Ranked by Significance",
    subtitle = "Number shows genes in each term",
    x = NULL,
    y = NULL
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10, color = "gray40"),
    axis.text.x = element_blank(),
    axis.text.y = element_text(size = 8),
    panel.grid = element_blank(),
    legend.position = "right"
  )

ggsave(
  file.path(plot_dir, "go_cc_tile_ranked.png"),
  p4,
  width = 10,
  height = 10,
  dpi = 300
)

cat("\nPlots saved to:", plot_dir, "\n")
cat("- go_cc_barplot_nominal_pval.png\n")
cat("- go_cc_dotplot_fold_enrichment.png\n")
cat("- go_cc_scatter_enrichment_vs_pval.png\n")
cat("- go_cc_tile_ranked.png\n")

# Print summary statistics
cat("\nSummary Statistics:\n")
cat("- Total GO:CC terms found:", nrow(go_results), "\n")
cat("- Terms with nominal p < 0.01:", sum(go_results$pvalue < 0.01), "\n")
cat("- Terms with nominal p < 0.05:", sum(go_results$pvalue < 0.05), "\n")
cat("- Terms with adjusted p < 0.05:", sum(go_results$p.adjust < 0.05), "\n")
cat("\nTop 5 enriched terms:\n")
print(go_top %>% 
  select(Description, GeneRatio, pvalue, FoldEnrichment) %>% 
  head(5))

cat("\nDone!\n")
