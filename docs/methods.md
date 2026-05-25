# Methods

## Study Design

This is a retrospective observational analysis using publicly available tumor RNA-seq data from TCGA-LUAD. The primary research question is: **can gene expression profiles from primary lung adenocarcinoma tumors predict 2-year overall survival?**

Patients are classified as short-term survivors (overall survival < 24 months) or long-term survivors (≥ 24 months). This binary cutoff is clinically motivated — 2-year survival is a standard landmark used in oncology outcome reporting.

---

## Data Acquisition

Data downloaded from the NCI Genomic Data Commons (GDC) using the `TCGAbiolinks` R package (Colaprico et al., 2016). Queries limited to:
- Project: TCGA-LUAD
- Sample type: Primary Tumor
- Data type: Gene Expression Quantification (HTSeq counts)
- Workflow: HTSeq-Counts

Clinical data merged on TCGA barcode. Samples excluded if missing overall survival time or vital status.

---

## Preprocessing

- Genes with fewer than 10 counts in more than 90% of samples removed
- Remaining counts normalized using DESeq2 variance-stabilizing transformation (VST)
- VST-normalized values used for all downstream ML; raw counts used for DESeq2 DE analysis

---

## Differential Expression

`DESeq2` v1.40+ used to compare short- vs. long-term survivors. Design formula: `~ survival_group`. Wald test used for significance testing. Results filtered to adjusted p-value < 0.05 and |log2FoldChange| > 1.

---

## Survival Analysis

Top 10 upregulated and top 10 downregulated genes selected by adjusted p-value. For each gene, samples split into high/low expression groups at the median. Kaplan-Meier curves generated with `survminer`. Log-rank test used to assess significance of stratification.

---

## Machine Learning

**Feature selection**: Top 50 genes ranked by DESeq2 adjusted p-value used as input features.

**Models tested**:
- Logistic Regression (L2 regularization)
- Random Forest (100 estimators)

**Evaluation**: 5-fold stratified cross-validation. Metrics reported: AUC-ROC, accuracy, precision, recall, F1.

**Preprocessing**: VST-normalized expression values scaled with `StandardScaler` prior to logistic regression. No scaling applied for random forest.

---

## Reproducibility

All scripts are fully reproducible from raw GDC download. Random seeds set to 42 throughout. R session info saved to `docs/session_info.txt` upon pipeline completion.

---

## References

- Colaprico A, et al. TCGAbiolinks: an R/Bioconductor package for integrative analysis of TCGA data. *Nucleic Acids Research*, 2016.
- Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 2014.
- Kassambara A, et al. survminer: Drawing Survival Curves using 'ggplot2'. R package, 2021.
