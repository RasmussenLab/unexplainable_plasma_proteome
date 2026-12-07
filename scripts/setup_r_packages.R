#!/usr/bin/env Rscript
# Installs the R packages used by pqtl_overlap_and_plots.Rmd and
# plot_permutation_threshold.R.

options(repos = c(CRAN = "https://cloud.r-project.org"))

cran <- c("tidyverse", "scales", "ggupset", "ggpointdensity", "ggrepel",
          "ggpubr", "VennDiagram", "UpSetR", "pheatmap", "corrplot", "remotes")
bioc <- c("fgsea")

for (pkg in cran) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
for (pkg in bioc) {
  if (!requireNamespace(pkg, quietly = TRUE)) BiocManager::install(pkg, update = FALSE, ask = FALSE)
}

# genoppi is not on CRAN
if (!requireNamespace("genoppi", quietly = TRUE)) remotes::install_github("lagelab/Genoppi")
