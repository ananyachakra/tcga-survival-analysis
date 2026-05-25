# 02_normalize.R
# Normalizes filtered counts using DESeq2 VST
# Output: VST-normalized matrix for ML + raw counts object for DESeq2 DE analysis

library(DESeq2)

cat("Loading filtered counts and clinical data...\n")
counts <- read.csv("data/processed/counts_filtered.csv", row.names = 1)
clinical <- readRDS("data/processed/clinical_clean.rds")

# Fix sample name format (dots to dashes)
colnames(counts) <- gsub(".", "-", colnames(counts), fixed=TRUE)

# Align samples — keep only samples present in both
shared_samples <- intersect(colnames(counts), rownames(clinical))
counts <- counts[, shared_samples]
clinical <- clinical[shared_samples, ]

cat("Shared samples:", length(shared_samples), "\n")

# Build DESeq2 object
dds <- DESeqDataSetFromMatrix(
  countData = round(counts),
  colData   = clinical,
  design    = ~ survival_group
)

# Filter genes with rowSums >= 10
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]
cat("Genes after DESeq2 filter:", nrow(dds), "\n")

# VST normalization
cat("Running VST normalization...\n")
vst_data <- vst(dds, blind = TRUE)
vst_matrix <- assay(vst_data)

# Save outputs
saveRDS(dds,        "data/processed/dds.rds")
saveRDS(vst_matrix, "data/processed/vst_matrix.rds")
write.csv(vst_matrix, "data/processed/vst_matrix.csv")

cat("DESeq2 object saved:  data/processed/dds.rds\n")
cat("VST matrix saved:     data/processed/vst_matrix.csv\n")
cat("Normalization complete. Proceed to deseq2_analysis.R\n")
