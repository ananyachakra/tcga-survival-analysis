# 03_deseq2_analysis.R
# Differential expression: short-term vs long-term survivors
# Produces volcano plot and top DEG table

library(DESeq2)
library(ggplot2)
library(dplyr)

cat("Running DESeq2 differential expression analysis...\n")
dds <- readRDS("data/processed/dds.rds")

# ── Run DESeq2 ────────────────────────────────────────────────────────────────
dds <- DESeq(dds)
res <- results(dds,
               contrast  = c("survival_group", "short", "long"),
               alpha     = 0.05)

res_df <- as.data.frame(res) %>%
  tibble::rownames_to_column("gene_id") %>%
  arrange(padj) %>%
  filter(!is.na(padj))

# Summary
cat("\nDESeq2 results summary:\n")
cat("Total genes tested:", nrow(res_df), "\n")
cat("Significant (padj < 0.05):", sum(res_df$padj < 0.05, na.rm = TRUE), "\n")
cat("Upregulated in short-survivors:", sum(res_df$padj < 0.05 & res_df$log2FoldChange > 1, na.rm = TRUE), "\n")
cat("Downregulated in short-survivors:", sum(res_df$padj < 0.05 & res_df$log2FoldChange < -1, na.rm = TRUE), "\n")

# ── Volcano plot ──────────────────────────────────────────────────────────────
res_df <- res_df %>%
  mutate(
    sig      = padj < 0.05 & abs(log2FoldChange) > 1,
    direction = case_when(
      sig & log2FoldChange > 1  ~ "Up in short-survivors",
      sig & log2FoldChange < -1 ~ "Up in long-survivors",
      TRUE                       ~ "Not significant"
    ),
    neg_log10_padj = -log10(padj + 1e-300)
  )

top_genes <- res_df %>% filter(sig) %>% slice_head(n = 15)

volcano <- ggplot(res_df, aes(x = log2FoldChange, y = neg_log10_padj, color = direction)) +
  geom_point(alpha = 0.5, size = 0.8) +
  geom_point(data = top_genes, size = 2, alpha = 1) +
  ggrepel::geom_text_repel(
    data = top_genes,
    aes(label = gene_id),
    size = 2.5, max.overlaps = 20
  ) +
  scale_color_manual(values = c(
    "Up in short-survivors" = "#E53935",
    "Up in long-survivors"  = "#1E88E5",
    "Not significant"       = "grey70"
  )) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  labs(
    title    = "Differential Expression: Short vs Long-Term Survivors",
    subtitle = "TCGA-LUAD | DESeq2 | Wald test",
    x        = "log2 Fold Change (short / long)",
    y        = "-log10(adjusted p-value)",
    color    = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top")

ggsave("results/figures/volcano_plot.png", volcano,
       width = 9, height = 7, dpi = 150)

# ── Save results ──────────────────────────────────────────────────────────────
write.csv(res_df, "results/tables/deseq2_results.csv", row.names = FALSE)

top50 <- res_df %>% filter(sig) %>% slice_head(n = 50)
write.csv(top50, "results/tables/top50_DEGs.csv", row.names = FALSE)

cat("\nVolcano plot saved: results/figures/volcano_plot.png\n")
cat("Full results saved: results/tables/deseq2_results.csv\n")
cat("Top 50 DEGs saved:  results/tables/top50_DEGs.csv\n")
cat("Proceed to survival_curves.R\n")
