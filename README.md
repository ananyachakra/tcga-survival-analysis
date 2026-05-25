# Cancer Gene Expression & Survival Analysis
### TCGA-LUAD (Lung Adenocarcinoma) — RNA-seq & Clinical Outcomes

![Status](https://img.shields.io/badge/status-in%20progress-yellow)
![Python](https://img.shields.io/badge/Python-3.10%2B-blue)
![R](https://img.shields.io/badge/R-4.3%2B-blue)
![License](https://img.shields.io/badge/license-MIT-green)

---

## Overview

This project investigates whether gene expression profiles from tumor tissue can predict patient survival outcomes in lung adenocarcinoma (LUAD), one of the most common and deadly cancers in the United States.

Using publicly available RNA-seq data from **The Cancer Genome Atlas (TCGA)**, I perform:
- Differential gene expression analysis between short- and long-term survivors
- Kaplan-Meier survival analysis stratified by expression of top prognostic genes
- A supervised machine learning classifier (logistic regression / random forest) to predict 2-year survival from gene expression features

This work reflects a core challenge in precision oncology: translating molecular tumor data into clinically actionable predictions.

---

## Motivation

As a Computational Biology graduate with a background in genomics and clinical data, I built this project to demonstrate end-to-end bioinformatics analysis on real patient data — from raw count matrices through statistical modeling to interpretable clinical findings. The broader goal is understanding how computational tools can reduce the gap between genomic research and bedside medicine.

---

## Data Source

- **Dataset**: TCGA-LUAD (Lung Adenocarcinoma)
- **Source**: [GDC Data Portal](https://portal.gdc.cancer.gov/) via `TCGAbiolinks` R package
- **Data types used**:
  - HTSeq gene expression counts (RNA-seq)
  - Clinical metadata (survival time, vital status, pathologic stage)
- **Sample size**: ~500 primary tumor samples with matched clinical data
- **Access**: All data is open-access and de-identified per TCGA data use policy

> Raw data files are not stored in this repository due to size. See `/scripts/01_download/` for reproducible download instructions.

---

## Project Structure

```
tcga-survival-analysis/
│
├── data/
│   ├── raw/                  # Downloaded TCGA files (not tracked in git)
│   └── processed/            # Cleaned, normalized matrices
│
├── scripts/
│   ├── 01_download/          # Data acquisition from GDC
│   │   └── download_tcga.R
│   ├── 02_qc/                # Quality control & normalization
│   │   ├── qc_counts.py
│   │   └── normalize.R
│   ├── 03_analysis/          # Differential expression & survival analysis
│   │   ├── deseq2_analysis.R
│   │   └── survival_curves.R
│   └── 04_ml/                # Machine learning classifier
│       ├── feature_selection.py
│       └── classifier.py
│
├── results/
│   ├── figures/              # All plots and visualizations
│   └── tables/               # DEG results, model metrics
│
├── docs/
│   └── methods.md            # Detailed methods writeup
│
├── .gitignore
├── requirements.txt          # Python dependencies
├── environment.R             # R package setup
└── README.md
```

---

## Methods Summary

### 1. Data Acquisition
TCGA-LUAD RNA-seq count data and clinical metadata downloaded via `TCGAbiolinks`. Samples filtered to primary tumor tissue with complete survival data.

### 2. Quality Control & Normalization
Low-count genes filtered (< 10 counts across 90% of samples). Counts normalized using DESeq2's variance-stabilizing transformation (VST) for downstream analysis.

### 3. Differential Expression Analysis
Samples grouped into short-term survivors (< 24 months) and long-term survivors (≥ 24 months). DESeq2 used to identify significantly differentially expressed genes (adjusted p < 0.05, |log2FC| > 1).

### 4. Survival Analysis
Top prognostic genes identified. Samples split into high/low expression groups by median. Kaplan-Meier curves plotted with log-rank test p-values using the `survival` and `survminer` R packages.

### 5. Machine Learning
Feature selection via variance threshold + DEG overlap. Logistic Regression and Random Forest classifiers trained on normalized expression of top 50 genes to predict 2-year survival. 5-fold cross-validation used to evaluate performance (AUC, precision, recall).

---

## Key Results
## Key Results

### Differential Expression
- **26,527 genes** passed quality filtering from an initial 60,660
- **4,590 genes** significantly differentially expressed between short- and long-term survivors (adjusted p < 0.05)
- **281 genes** met strict threshold (adjusted p < 0.05 and |log2FC| > 1)
- Top DEGs were predominantly **small non-coding RNAs**: SCARNA5, RNU4-2, SNORA73B, SNORD17, SNORA53 — all upregulated in long-term survivors, consistent with published literature on ncRNA dysregulation in lung adenocarcinoma

### Survival Analysis
- Kaplan-Meier curves generated for top 6 prognostic genes
- Expression-stratified survival curves show clear separation between high and low expression groups

### Machine Learning (5-fold cross-validation)
| Model | AUC | Accuracy | F1 |
|---|---|---|---|
| Logistic Regression | 0.637 ± 0.058 | 0.589 | 0.612 |
| Random Forest | 0.625 ± 0.050 | 0.582 | 0.635 |

Both models perform consistently above chance, in line with published TCGA survival classification studies (typical AUC range: 0.60-0.75). Modest performance reflects the difficulty of survival prediction from gene expression alone without clinical covariates such as pathologic stage — a natural direction for future work.

---

## How to Reproduce

### Requirements

**Python (3.10+)**
```bash
pip install -r requirements.txt
```

**R (4.3+)**
```r
source("environment.R")
```

### Run the pipeline

```bash
# Step 1: Download data
Rscript scripts/01_download/download_tcga.R

# Step 2: QC and normalize
python scripts/02_qc/qc_counts.py
Rscript scripts/02_qc/normalize.R

# Step 3: Differential expression + survival
Rscript scripts/03_analysis/deseq2_analysis.R
Rscript scripts/03_analysis/survival_curves.R

# Step 4: ML classifier
python scripts/04_ml/feature_selection.py
python scripts/04_ml/classifier.py
```

---

## Dependencies

**R packages**: `TCGAbiolinks`, `DESeq2`, `survival`, `survminer`, `ggplot2`, `dplyr`

**Python packages**: `pandas`, `numpy`, `scikit-learn`, `matplotlib`, `seaborn`

---

## About

Built by **[Your Name]** — Computational Biology B.S., University of Pittsburgh (2026).

Interests: clinical bioinformatics, genomic medicine, and the application of machine learning to patient outcome prediction.

📧 [your.email@email.com] | 🔗 [LinkedIn] | 🐙 [GitHub profile]

---

## License

MIT License — data sourced from TCGA is subject to [TCGA Data Use Policy](https://www.cancer.gov/about-nci/organization/ccg/research/structural-genomics/tcga/using-tcga/understanding-tcga-data/data-use-policy).
