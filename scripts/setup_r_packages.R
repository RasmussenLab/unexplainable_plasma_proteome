#!/usr/bin/env Rscript
# Script to install required R packages for GO analysis

cat("Installing required R packages...\n")

# Set CRAN mirror
options(repos = c(CRAN = "https://cloud.r-project.org"))

# List of required packages
cran_packages <- c("dplyr", "ggplot2", "readxl")
bioc_packages <- c("clusterProfiler", "org.Hs.eg.db", "enrichplot")

# Install CRAN packages
cat("\nInstalling CRAN packages...\n")
for (pkg in cran_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    cat("Installing", pkg, "...\n")
    install.packages(pkg, dependencies = TRUE)
  } else {
    cat(pkg, "is already installed.\n")
  }
}

# Install BiocManager if needed
if (!require("BiocManager", quietly = TRUE)) {
  cat("\nInstalling BiocManager...\n")
  install.packages("BiocManager")
}

# Install Bioconductor packages
cat("\nInstalling Bioconductor packages...\n")
for (pkg in bioc_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    cat("Installing", pkg, "...\n")
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
  } else {
    cat(pkg, "is already installed.\n")
  }
}

cat("\nAll packages installed successfully!\n")
