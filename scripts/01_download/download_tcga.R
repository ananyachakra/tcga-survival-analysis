# 01_download_tcga.R
# Downloads TCGA-LUAD RNA-seq counts and clinical data from GDC
# Run this first before any other script

library(TCGAbiolinks)
library(SummarizedExperiment)
library(dplyr)

# ── 1. Query RNA-seq expression data ─────────────────────────────────────────
query_exp <- GDCquery(
  project = "TCGA-LUAD",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"
)

GDCdownload(query_exp, method = "api", files.per.chunk = 10,
            directory = "data/raw/")

exp_data <- GDCprepare(query_exp, directory = "data/raw/")

# ── 2. Extract count matrix ───────────────────────────────────────────────────
count_matrix <- assay(exp_data, "unstranded")

# Save raw counts
saveRDS(count_matrix, "data/processed/raw_counts.rds")
write.csv(count_matrix, "data/processed/raw_counts.csv")

cat("Count matrix dimensions:", dim(count_matrix), "\n")
cat("Samples:", ncol(count_matrix), "\n")
cat("Genes:", nrow(count_matrix), "\n")

# ── 3. Extract and clean clinical metadata ────────────────────────────────────
clinical <- colData(exp_data) %>%
  as.data.frame() %>%
  select(
    barcode,
    vital_status,
    days_to_death,
    days_to_last_follow_up,
    ajcc_pathologic_stage,
    age_at_index,
    gender
  ) %>%
  mutate(
    # Overall survival in days (use death if known, else last follow-up)
    os_days = ifelse(!is.na(days_to_death), days_to_death, days_to_last_follow_up),
    os_event = ifelse(vital_status == "Dead", 1, 0),
    # Binary survival group: < 24 months vs >= 24 months
    survival_group = ifelse(os_days < 730, "short", "long")
  ) %>%
  filter(!is.na(os_days), os_days > 0)

# Save clinical data
saveRDS(clinical, "data/processed/clinical_clean.rds")
write.csv(clinical, "data/processed/clinical_clean.csv", row.names = FALSE)

cat("\nClinical samples after filtering:", nrow(clinical), "\n")
cat("Short-term survivors (<24mo):", sum(clinical$survival_group == "short"), "\n")
cat("Long-term survivors (>=24mo):", sum(clinical$survival_group == "long"), "\n")
