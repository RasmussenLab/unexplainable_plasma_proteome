#!/usr/bin/env Rscript
# File: go_cc_analysis.R
# Purpose: Perform GO:BP enrichment analysis on core proteins vs background
# Usage: Rscript go_cc_analysis.R [--data-dir /path/to/data] [--infile annotated_file.xlsx]

# Load required libraries
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(readxl)
  library(dplyr)
  library(ggplot2)
  library(enrichplot)
})

# Parse command line arguments
args <- commandArgs(trailingOnly = TRUE)
data_dir <- NULL
infile <- "olink_assay_summary_evidence_inaccuracies_annotated_with_evidence.xlsx"

i <- 1
while (i <= length(args)) {
  if (args[i] == "--data-dir") {
    data_dir <- args[i + 1]
    i <- i + 2
  } else if (args[i] == "--infile") {
    infile <- args[i + 1]
    i <- i + 2
  } else {
    i <- i + 1
  }
}

# Determine data directory
if (is.null(data_dir)) {
  # Default to ./data relative to current working directory
  data_dir <- file.path(getwd(), "data")
}

if (!dir.exists(data_dir)) {
  stop("Data directory not found: ", data_dir)
}

# Read the annotated file
input_path <- file.path(data_dir, infile)
if (!file.exists(input_path)) {
  stop("Input file not found: ", input_path)
}

cat("Reading annotated file:", input_path, "\n")
df <- read_excel(input_path)

# Identify columns
if (!"core_all_true" %in% names(df)) {
  stop("Column 'core_all_true' not found in input file")
}

# Try to find gene symbol column - prioritize Assay/target columns
gene_col <- NULL
for (col_name in c("Assay", "assay", "Target", "target", "Gene", "gene", "gene_symbol")) {
  if (col_name %in% names(df)) {
    gene_col <- col_name
    break
  }
}

if (is.null(gene_col)) {
  # List available columns to help debug
  cat("Available columns:", paste(names(df), collapse=", "), "\n")
  stop("No gene symbol column found. Tried: Assay, assay, Target, target, Gene, gene, gene_symbol")
}

cat("Using gene symbol column:", gene_col, "\n")

# Clean and prepare data
df <- df %>%
  mutate(
    gene_clean = toupper(trimws(as.character(.data[[gene_col]]))),
    core_all_true = as.logical(core_all_true)
  ) %>%
  filter(gene_clean != "", !is.na(gene_clean), gene_clean != "NA")

# Extract core proteins and background
core_genes <- df %>%
  filter(core_all_true == TRUE) %>%
  pull(gene_clean) %>%
  unique()

background_genes <- df %>%
  pull(gene_clean) %>%
  unique()

cat("\nDataset summary:\n")
cat("- Total proteins (background):", length(background_genes), "\n")
cat("- Core proteins (query):", length(core_genes), "\n")
cat("- Other proteins:", length(background_genes) - length(core_genes), "\n")

if (length(core_genes) == 0) {
  stop("No core proteins found in the dataset")
}

# Perform GO:BP enrichment analysis directly with gene symbols
cat("\nPerforming GO:BP enrichment analysis using gene symbols...\n")
ego_cc <- enrichGO(
  gene = core_genes,
  universe = background_genes,
  OrgDb = org.Hs.eg.db,
  keyType = "SYMBOL",
  ont = c("BP", "CC", "MF"),
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  readable = FALSE  # Already have readable symbols
)

cat("- Core genes submitted:", length(core_genes), "\n")
cat("- Background genes submitted:", length(background_genes), "\n")

# Check results
if (is.null(ego_cc) || nrow(ego_cc@result) == 0) {
  cat("\nNo significant GO:BP terms found (p < 0.05, q < 0.2)\n")
  cat("Trying with more relaxed cutoffs...\n")
  
  ego_cc <- enrichGO(
    gene = core_genes,
    universe = background_genes,
    OrgDb = org.Hs.eg.db,
    keyType = "SYMBOL",
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.1,
    qvalueCutoff = 0.5,
    readable = FALSE
  )
}

# Display results
if (!is.null(ego_cc) && nrow(ego_cc@result) > 0) {
  cat("\nEnrichment results:\n")
  cat("- Total significant GO:BP terms:", nrow(ego_cc@result), "\n\n")
  
  # Print top 10 results
  top_results <- head(ego_cc@result, 10)
  print(top_results[, c("ID", "Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust", "qvalue")])
  
  # Save full results
  output_csv <- file.path(data_dir, "go_bp_enrichment_results.csv")
  write.csv(ego_cc@result, output_csv, row.names = FALSE)
  cat("\nFull results saved to:", output_csv, "\n")
  
  # Create output directory for plots
  plot_dir <- file.path(data_dir, "go_bp_plots")
  dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)
  
  # Generate visualizations
  cat("\nGenerating visualizations...\n")
  
  # Filter to significant results for plotting
  sig_results <- ego_cc@result %>%
    filter(p.adjust < 0.05) %>%
    arrange(p.adjust)
  
  if (nrow(sig_results) == 0) {
    cat("No terms with p.adjust < 0.05 for visualization. Using all results with p < 0.05...\n")
    sig_results <- ego_cc@result %>%
      filter(pvalue < 0.05) %>%
      arrange(pvalue)
  }
  
  n_to_show <- min(20, nrow(sig_results))
  
  if (nrow(sig_results) == 0) {
    cat("No significant results to plot.\n")
  } else {
    # 1. Dot plot
    cat("- Creating dot plot...\n")
    tryCatch({
      p1 <- dotplot(ego_cc, showCategory = n_to_show) +
        ggtitle("GO:CC Enrichment - Core Proteins") +
        theme(axis.text.y = element_text(size = 10))
      ggsave(
        file.path(plot_dir, "go_cc_dotplot.png"),
        p1,
        width = 10,
        height = max(6, n_to_show * 0.3),
        dpi = 300
      )
    }, error = function(e) {
      cat("  Warning: Could not create dotplot:", e$message, "\n")
    })
    
    # 2. Bar plot
    cat("- Creating bar plot...\n")
    tryCatch({
      p2 <- barplot(ego_cc, showCategory = n_to_show) +
        ggtitle("GO:CC Enrichment - Core Proteins")
      ggsave(
        file.path(plot_dir, "go_cc_barplot.png"),
        p2,
        width = 10,
        height = max(6, n_to_show * 0.3),
        dpi = 300
      )
    }, error = function(e) {
      cat("  Warning: Could not create barplot:", e$message, "\n")
    })
  }
  
  # 3. Gene-concept network (if not too many terms)
  if (nrow(ego_cc@result) <= 10 && nrow(ego_cc@result) > 0) {
    cat("- Creating gene-concept network...\n")
    tryCatch({
      p3 <- cnetplot(ego_cc, categorySize = "pvalue", foldChange = NULL, showCategory = 5)
      ggsave(
        file.path(plot_dir, "go_bp_cnetplot.png"),
        p3,
        width = 12,
        height = 10,
        dpi = 300
      )
    }, error = function(e) {
      cat("  Warning: Could not create cnetplot:", e$message, "\n")
    })
  }
  
  # 4. Enrichment map (if we have enough terms)
  if (nrow(ego_cc@result) >= 2) {
    cat("- Creating enrichment map...\n")
    tryCatch({
      ego_cc_sim <- pairwise_termsim(ego_cc)
      p4 <- emapplot(ego_cc_sim, showCategory = 20)
      ggsave(
        file.path(plot_dir, "go_bp_emapplot.png"),
        p4,
        width = 12,
        height = 10,
        dpi = 300
      )
    }, error = function(e) {
      cat("  Warning: Could not create emapplot:", e$message, "\n")
    })
  }
  
  # 5. UpSet plot (if we have enough terms)
  if (nrow(ego_cc@result) >= 3) {
    cat("- Creating UpSet plot...\n")
    tryCatch({
      p5 <- upsetplot(ego_cc, n = min(15, nrow(ego_cc@result)))
      ggsave(
        file.path(plot_dir, "go_bp_upsetplot.png"),
        p5,
        width = 12,
        height = 8,
        dpi = 300
      )
    }, error = function(e) {
      cat("  Warning: Could not create upsetplot:", e$message, "\n")
    })
  }
  
  cat("\nPlots saved to:", plot_dir, "\n")
  
} else {
  cat("\nNo significant GO:BP terms found even with relaxed cutoffs.\n")
  cat("This may indicate that core proteins are not enriched in specific biological processes.\n")
}

cat("\nAnalysis complete!\n")
