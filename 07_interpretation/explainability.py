"""Explain the discovery-fitted 13-gene logistic model.

Permutation importance and SHAP are calculated on the discovery cohort.
They describe association with the PAM50 label, not a biological cause.
The held-out cohort is not read.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import shap
from sklearn.inspection import permutation_importance
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "02_data"))

from brca_audit.config import load_config
from brca_audit.datasets import load_xy, predefined_panels
from brca_audit.metrics import LABELS


def main() -> None:
    figure_dir = ROOT / "07_interpretation" / "figures"
    table_dir = ROOT / "07_interpretation" / "tables"
    figure_dir.mkdir(parents=True, exist_ok=True)
    table_dir.mkdir(parents=True, exist_ok=True)
    config = load_config(ROOT)
    expression, labels, _meta = load_xy("discovery")
    genes = predefined_panels()[13]
    x_values = expression[genes]
    model = Pipeline(
        [
            ("scale", StandardScaler()),
            ("model", LogisticRegression(C=1.0, solver="lbfgs", max_iter=2000, class_weight="balanced")),
        ]
    )
    model.fit(x_values, labels)
    coefficients = pd.DataFrame(model.named_steps["model"].coef_, index=model.classes_, columns=genes)
    coefficients.to_csv(table_dir / "l2_logistic_coefficients.csv")

    importance = permutation_importance(
        model,
        x_values,
        labels,
        scoring="f1_macro",
        n_repeats=20,
        random_state=int(config["cv_seed"]),
        n_jobs=1,
    )
    permutation = pd.DataFrame(
        {
            "gene_symbol": genes,
            "permutation_importance_mean": importance.importances_mean,
            "permutation_importance_sd": importance.importances_std,
        }
    ).sort_values("permutation_importance_mean", ascending=False)
    permutation.to_csv(table_dir / "permutation_importance.csv", index=False)

    scaled = model.named_steps["scale"].transform(x_values)
    x_values.corr().to_csv(table_dir / "candidate_correlation.csv")
    masker = shap.maskers.Independent(scaled, max_samples=scaled.shape[0])
    explainer = shap.LinearExplainer(model.named_steps["model"], masker)
    shap_values = np.asarray(explainer.shap_values(scaled))
    if shap_values.ndim == 3 and shap_values.shape[0] == len(LABELS):
        by_class = shap_values
    elif shap_values.ndim == 3 and shap_values.shape[2] == len(model.classes_):
        order = [list(model.classes_).index(label) for label in LABELS]
        by_class = np.transpose(shap_values[:, :, order], (2, 0, 1))
    else:
        raise ValueError(f"unexpected SHAP array shape {shap_values.shape}")
    mean_abs = pd.DataFrame(np.abs(by_class).mean(axis=1), index=LABELS, columns=genes)
    mean_abs.loc["mean_across_subtypes"] = mean_abs.mean(axis=0)
    mean_abs.to_csv(table_dir / "shap_mean_absolute.csv")

    limma_path = ROOT / "04_biomarker_selection" / "tables" / "candidate_four_subtype_tests.csv"
    limma = pd.read_csv(limma_path)
    comparison = permutation.merge(limma[["gene_symbol", "moderated_F", "fdr_four_subtypes"]], on="gene_symbol")
    comparison["shap_mean_abs"] = comparison["gene_symbol"].map(mean_abs.loc["mean_across_subtypes"])
    comparison["limma_rank"] = comparison["moderated_F"].rank(ascending=False)
    comparison["permutation_rank"] = comparison["permutation_importance_mean"].rank(ascending=False)
    comparison["shap_rank"] = comparison["shap_mean_abs"].rank(ascending=False)
    comparison.to_csv(table_dir / "limma_versus_predictive_importance.csv", index=False)

    figure, axis = plt.subplots(figsize=(8, 4.8))
    axis.barh(permutation["gene_symbol"][::-1], permutation["permutation_importance_mean"][::-1], color="#0072B2")
    axis.set_xlabel("Drop in discovery macro F1 after permutation")
    axis.set_title("Permutation importance of the predefined 13 genes")
    figure.tight_layout()
    figure.savefig(figure_dir / "permutation_importance.png", dpi=300)
    figure.savefig(figure_dir / "permutation_importance.pdf")
    plt.close(figure)
    print(comparison.sort_values("permutation_rank").to_string(index=False))


if __name__ == "__main__":
    main()
