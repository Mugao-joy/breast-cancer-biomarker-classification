"""Discovery-cohort statistical baselines for the predefined 13-gene panel.

The held-out cohort is not read. Cross-validation folds are written so the
R multinomial model can use the same partitions.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.base import clone
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
from sklearn.dummy import DummyClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "02_data"))

from brca_audit.config import load_config
from brca_audit.datasets import load_xy, predefined_panels
from brca_audit.metrics import LABELS, classification_scores, confusion_frame, per_class_scores, summarize_folds

RESULT_DIR = ROOT / "05_statistical_model" / "results"
FIGURE_DIR = ROOT / "05_statistical_model" / "figures"


def logistic(unpenalized: bool, c_value: float = 1.0) -> Pipeline:
    # sklearn 1.8+ uses C=inf for an unpenalized model and the default L2 penalty otherwise.
    model = LogisticRegression(
        C=np.inf if unpenalized else c_value,
        solver="lbfgs",
        max_iter=2000,
        class_weight="balanced",
    )
    return Pipeline([("scale", StandardScaler()), ("model", model)])


def model_zoo() -> dict:
    return {
        "majority_dummy": DummyClassifier(strategy="most_frequent"),
        "stratified_dummy": DummyClassifier(strategy="stratified", random_state=20261201),
        "unpenalized_logistic": logistic(True),
        "l2_logistic": logistic(False, 1.0),
        "lda": Pipeline(
            [
                ("scale", StandardScaler()),
                ("model", LinearDiscriminantAnalysis()),
            ]
        ),
    }


def cross_validate(name: str, estimator, x_values: np.ndarray, y_values: np.ndarray, cv) -> tuple[pd.DataFrame, np.ndarray]:
    predictions = np.empty(len(y_values), dtype=object)
    rows = []
    for fold, (train_index, test_index) in enumerate(cv.split(x_values, y_values), start=1):
        fitted = clone(estimator)
        fitted.fit(x_values[train_index], y_values[train_index])
        predicted = fitted.predict(x_values[test_index])
        predictions[test_index] = predicted
        rows.append({"model": name, "fold": fold, **classification_scores(y_values[test_index], predicted)})
    return pd.DataFrame(rows), predictions


def main() -> None:
    RESULT_DIR.mkdir(parents=True, exist_ok=True)
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    config = load_config(ROOT)
    seed = int(config["cv_seed"])
    expression, labels, _meta = load_xy("discovery")
    genes = predefined_panels()[13]
    x_values = expression[genes].to_numpy(dtype=float)
    y_values = labels.to_numpy()
    cv = StratifiedKFold(n_splits=int(config["cv_folds"]), shuffle=True, random_state=seed)
    fold_table = pd.DataFrame({"sample_id": expression.index, "subtype": y_values, "fold": 0})
    for fold, (_train_index, test_index) in enumerate(cv.split(x_values, y_values), start=1):
        fold_table.loc[fold_table.index[test_index], "fold"] = fold
    fold_table.to_csv(RESULT_DIR / "discovery_folds.csv", index=False)

    fold_rows = []
    summaries = []
    oof = {}
    for name, estimator in model_zoo().items():
        scores, predictions = cross_validate(name, estimator, x_values, y_values, cv)
        fold_rows.append(scores)
        oof[name] = predictions
        summary = {"model": name, **summarize_folds(scores)}
        summaries.append(summary)
        print(f"{name}: macro F1 {summary['macro_f1_mean']:.3f}")
        confusion_frame(y_values, predictions).to_csv(RESULT_DIR / f"oof_confusion_{name}.csv")
        per_class_scores(y_values, predictions).to_csv(RESULT_DIR / f"oof_per_class_{name}.csv", index=False)

    pd.concat(fold_rows, ignore_index=True).to_csv(RESULT_DIR / "baseline_fold_scores.csv", index=False)
    summary_table = pd.DataFrame(summaries)
    summary_table.to_csv(RESULT_DIR / "baseline_summary.csv", index=False)

    fitted = logistic("l2", 1.0)
    fitted.fit(x_values, y_values)
    coefficients = pd.DataFrame(
        fitted.named_steps["model"].coef_,
        index=fitted.named_steps["model"].classes_,
        columns=genes,
    )
    coefficients.to_csv(RESULT_DIR / "l2_logistic_coefficients_discovery.csv")

    figure, axis = plt.subplots(figsize=(8, 4.5))
    axis.bar(summary_table["model"], summary_table["macro_f1_mean"], color="#0072B2")
    axis.errorbar(
        summary_table["model"],
        summary_table["macro_f1_mean"],
        yerr=summary_table["macro_f1_sd"],
        fmt="none",
        ecolor="black",
        capsize=3,
    )
    axis.set_ylabel("Discovery cross-validated macro F1")
    axis.set_title("Statistical baselines on the 13 predefined genes")
    axis.tick_params(axis="x", rotation=25)
    figure.tight_layout()
    figure.savefig(FIGURE_DIR / "baseline_macro_f1.png", dpi=300)
    figure.savefig(FIGURE_DIR / "baseline_macro_f1.pdf")
    plt.close(figure)

    luminal = np.isin(y_values, ["Luminal A", "Luminal B"])
    binary_labels = ["Luminal A", "Luminal B"]
    proliferation = ["MKI67", "CCNB1", "AURKA"]
    hormone = ["ESR1", "PGR", "FOXA1", "GATA3"]
    binary_rows = []
    binary_cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=seed)
    for panel_name, panel_genes in {
        "proliferation": proliferation,
        "hormone_and_lineage": hormone,
        "predefined_13": genes,
    }.items():
        panel_x = expression.loc[:, panel_genes].to_numpy(dtype=float)[luminal]
        panel_y = y_values[luminal]
        fold_scores = []
        for fold, (train_index, test_index) in enumerate(binary_cv.split(panel_x, panel_y), start=1):
            fitted = clone(logistic(False, 1.0))
            fitted.fit(panel_x[train_index], panel_y[train_index])
            predicted = fitted.predict(panel_x[test_index])
            fold_scores.append(
                {
                    "model": panel_name,
                    "fold": fold,
                    **classification_scores(panel_y[test_index], predicted, labels=binary_labels),
                }
            )
        binary_rows.append(
            {
                "panel": panel_name,
                "contrast": "Luminal A vs Luminal B",
                **summarize_folds(pd.DataFrame(fold_scores)),
            }
        )
    pd.DataFrame(binary_rows).to_csv(RESULT_DIR / "luminal_a_vs_b_panels.csv", index=False)


if __name__ == "__main__":
    main()
