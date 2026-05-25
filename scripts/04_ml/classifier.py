# 04_classifier.py
# Predicts 2-year survival from gene expression using Logistic Regression & Random Forest
# Uses top 50 DEGs as features

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.preprocessing import StandardScaler, LabelEncoder
from sklearn.model_selection import StratifiedKFold, cross_validate
from sklearn.metrics import roc_auc_score, RocCurveDisplay, classification_report
import warnings
warnings.filterwarnings("ignore")

SEED = 42
np.random.seed(SEED)

print("Loading data...")
vst = pd.read_csv("data/processed/vst_matrix.csv", index_col=0)
clinical = pd.read_csv("data/processed/clinical_clean.csv", index_col=0)
top_degs = pd.read_csv("results/tables/top50_DEGs.csv")

# ── Align and build feature matrix ────────────────────────────────────────────
shared = list(set(vst.columns) & set(clinical.index))
vst = vst[shared]
clinical = clinical.loc[shared]

# Features: top 50 DEGs that are in the VST matrix
feature_genes = [g for g in top_degs["gene_id"].tolist() if g in vst.index][:50]
X = vst.loc[feature_genes].T  # samples x genes
y = (clinical["survival_group"] == "short").astype(int)  # 1 = short, 0 = long

print(f"Feature matrix: {X.shape[0]} samples x {X.shape[1]} genes")
print(f"Class balance — short-survivors: {y.sum()} | long-survivors: {(y==0).sum()}")

# ── Cross-validation ──────────────────────────────────────────────────────────
cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=SEED)

models = {
    "Logistic Regression": LogisticRegression(
        C=0.1, max_iter=1000, random_state=SEED, class_weight="balanced"
    ),
    "Random Forest": RandomForestClassifier(
        n_estimators=100, random_state=SEED, class_weight="balanced"
    )
}

results = {}

for name, model in models.items():
    print(f"\nTraining {name}...")

    if name == "Logistic Regression":
        scaler = StandardScaler()
        X_input = pd.DataFrame(scaler.fit_transform(X), columns=X.columns, index=X.index)
    else:
        X_input = X

    cv_results = cross_validate(
        model, X_input, y,
        cv=cv,
        scoring=["roc_auc", "accuracy", "f1", "precision", "recall"],
        return_train_score=False
    )

    results[name] = {
        "AUC":       cv_results["test_roc_auc"].mean(),
        "AUC_std":   cv_results["test_roc_auc"].std(),
        "Accuracy":  cv_results["test_accuracy"].mean(),
        "F1":        cv_results["test_f1"].mean(),
        "Precision": cv_results["test_precision"].mean(),
        "Recall":    cv_results["test_recall"].mean(),
    }

    print(f"  AUC:      {results[name]['AUC']:.3f} ± {results[name]['AUC_std']:.3f}")
    print(f"  Accuracy: {results[name]['Accuracy']:.3f}")
    print(f"  F1:       {results[name]['F1']:.3f}")

# ── Save metrics table ────────────────────────────────────────────────────────
metrics_df = pd.DataFrame(results).T.round(3)
metrics_df.to_csv("results/tables/model_performance.csv")
print("\nModel metrics saved: results/tables/model_performance.csv")

# ── Feature importance (Random Forest) ───────────────────────────────────────
rf = RandomForestClassifier(n_estimators=100, random_state=SEED, class_weight="balanced")
rf.fit(X, y)

importance_df = pd.DataFrame({
    "gene": X.columns,
    "importance": rf.feature_importances_
}).sort_values("importance", ascending=False).head(20)

importance_df.to_csv("results/tables/feature_importance.csv", index=False)

fig, ax = plt.subplots(figsize=(8, 6))
sns.barplot(data=importance_df, x="importance", y="gene",
            palette="Blues_r", ax=ax)
ax.set_title("Top 20 Genes by Random Forest Feature Importance")
ax.set_xlabel("Mean Decrease in Impurity")
ax.set_ylabel("Gene")
plt.tight_layout()
plt.savefig("results/figures/feature_importance.png", dpi=150, bbox_inches="tight")
plt.close()

print("Feature importance plot saved: results/figures/feature_importance.png")
print("\nML pipeline complete.")
print("Review results/tables/model_performance.csv and update README with final metrics.")
