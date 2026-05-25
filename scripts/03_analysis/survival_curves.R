# 03_survival_curves.R
# Kaplan-Meier survival curves for top prognostic genes

library(survival)
library(survminer)
library(dplyr)
library(ggplot2)

cat("Loading data...\n")
vst_matrix <- readRDS("data/processed/vst_matrix.rds")
clinical    <- readRDS("data/processed/clinical_clean.rds")
top_degs    <- read.csv("results/tables/top50_DEGs.csv")

# Align samples
shared <- intersect(colnames(vst_matrix), rownames(clinical))
vst_matrix <- vst_matrix[, shared]
clinical    <- clinical[shared, ]

# Top 6 genes to plot
top_genes <- top_degs$gene_id[1:6]

plots <- list()

for (gene in top_genes) {
  if (!gene %in% rownames(vst_matrix)) next

  expr <- vst_matrix[gene, ]
  med  <- median(expr)

  surv_df <- clinical %>%
    mutate(
      expression_group = ifelse(expr > med, "High", "Low"),
      os_days  = os_days,
      os_event = os_event
    )

  fit <- survfit(Surv(os_days, os_event) ~ expression_group, data = surv_df)

  p <- ggsurvplot(
    fit,
    data          = surv_df,
    pval          = TRUE,
    pval.method   = TRUE,
    conf.int      = TRUE,
    risk.table    = TRUE,
    palette       = c("#E53935", "#1E88E5"),
    title         = paste("Overall Survival by", gene, "Expression"),
    xlab          = "Days",
    ylab          = "Survival Probability",
    legend.labs   = c("High expression", "Low expression"),
    ggtheme       = theme_minimal()
  )

  plots[[gene]] <- p

  filename <- paste0("results/figures/KM_", gene, ".png")
  ggsave(filename, plot = print(p), width = 8, height = 7, dpi = 150)
  cat("Saved:", filename, "\n")
}

cat("\nAll Kaplan-Meier plots saved to results/figures/\n")
cat("Analysis complete. Proceed to ML scripts.\n")
