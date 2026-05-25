# environment.R
# Run this once to install all required R packages

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install(c(
  "TCGAbiolinks",
  "DESeq2",
  "SummarizedExperiment"
), ask = FALSE)

install.packages(c(
  "survival",
  "survminer",
  "ggplot2",
  "dplyr",
  "tibble",
  "ggrepel"
))

cat("All packages installed successfully.\n")
