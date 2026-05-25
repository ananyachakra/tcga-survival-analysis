# 02_qc_counts.py
# Quality control on raw count matrix before normalization
# Filters low-count genes and flags low-quality samples

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import os

os.makedirs("results/figures", exist_ok=True)
os.makedirs("results/tables", exist_ok=True)

print("Loading raw counts...")
counts = pd.read_csv("data/processed/raw_counts.csv", index_col=0)
print(f"Raw matrix: {counts.shape[0]} genes x {counts.shape[1]} samples")

# ── 1. Filter low-count genes ─────────────────────────────────────────────────
# Keep genes with >= 10 counts in at least 10% of samples
min_samples = int(0.10 * counts.shape[1])
gene_filter = (counts >= 10).sum(axis=1) >= min_samples
counts_filtered = counts[gene_filter]

print(f"\nAfter low-count filter: {counts_filtered.shape[0]} genes retained")
print(f"Genes removed: {counts.shape[0] - counts_filtered.shape[0]}")

# ── 2. Library size QC ────────────────────────────────────────────────────────
lib_sizes = counts_filtered.sum(axis=0)

fig, axes = plt.subplots(1, 2, figsize=(12, 5))

axes[0].hist(lib_sizes / 1e6, bins=40, color="#2196F3", edgecolor="white")
axes[0].set_xlabel("Library size (millions of reads)")
axes[0].set_ylabel("Number of samples")
axes[0].set_title("Library Size Distribution")
axes[0].axvline(lib_sizes.mean() / 1e6, color="red", linestyle="--",
                label=f"Mean: {lib_sizes.mean()/1e6:.1f}M")
axes[0].legend()

# Flag samples with very low library size (< 2 std below mean)
low_threshold = lib_sizes.mean() - 2 * lib_sizes.std()
low_quality = lib_sizes[lib_sizes < low_threshold]
print(f"\nLow-quality samples flagged (lib size < {low_threshold/1e6:.1f}M): {len(low_quality)}")

# Log10 counts per gene distribution
log_means = np.log10(counts_filtered.mean(axis=1) + 1)
axes[1].hist(log_means, bins=60, color="#4CAF50", edgecolor="white")
axes[1].set_xlabel("log10(mean count + 1)")
axes[1].set_ylabel("Number of genes")
axes[1].set_title("Gene Expression Distribution (post-filter)")

plt.tight_layout()
plt.savefig("results/figures/qc_library_sizes.png", dpi=150, bbox_inches="tight")
plt.close()
print("\nQC plot saved: results/figures/qc_library_sizes.png")

# ── 3. Save filtered counts ───────────────────────────────────────────────────
counts_filtered.to_csv("data/processed/counts_filtered.csv")

# Save QC summary
qc_summary = pd.DataFrame({
    "sample": lib_sizes.index,
    "library_size": lib_sizes.values,
    "low_quality_flag": lib_sizes.values < low_threshold
})
qc_summary.to_csv("results/tables/qc_summary.csv", index=False)

print(f"\nFiltered counts saved: data/processed/counts_filtered.csv")
print(f"QC summary saved: results/tables/qc_summary.csv")
print("\nQC complete. Proceed to normalize.R")
