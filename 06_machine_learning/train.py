"""Nested cross-validation of flexible models on the predefined 13 genes.

All tuning stays inside the discovery cohort. The held-out cohort is not read.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.base import clone
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GridSearchCV, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import LinearSVC

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "02_data"))

from brca_audit.config import load_config
from brca_audit.datasets import load_xy, predefined_panels
from brca_audit.metrics import classification_scores, confusion_frame, summarize_folds

RESULT_DIR = ROOT / "06_machine_learning" / "results"


def estimators(seed: int) -> dict:
    return {
        "l2_logistic": (
            Pipeline(
                [
                    ("scale", StandardScaler()),
                    (
                        "model",
                        LogisticRegression(
                            solver="lbfgs",
                            max_iter=2000,
                            class_weight="balanced",
                        ),
                    ),
                ]
            ),
            {"model__C": [0.1, 1.0, 10.0]},
        ),
        "linear_svc": (
            Pipeline(
                [
                    ("scale", StandardScaler()),
                    ("model", LinearSVC(class_weight="balanced", dual="auto", max_iter=5000)),
                ]
            ),
            {"model__C": [0.1, 1.0, 10.0]},
        ),
        "random_forest": (
            RandomForestClassifier(
                n_estimators=300,
                class_weight="balanced_subsample",
                random_state=seed,
                n_jobs=1,
            ),
            {"max_depth": [4, 8, None], "min_samples_leaf": [1, 5]},
        ),
        "hist_gradient_boosting": (
            HistGradientBoostingClassifier(
                random_state=seed,
                class_weight="balanced",
                max_iter=200,
            ),
            {"learning_rate": [0.05, 0.1], "max_depth": [3, 6]},
        ),
    }


def nested_cv(name, estimator, grid, x_values, y_values, seed, n_splits):
    outer = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    predictions = np.empty(len(y_values), dtype=object)
    rows = []
    for fold, (train_index, test_index) in enumerate(outer.split(x_values, y_values), start=1):
        inner = StratifiedKFold(n_splits=3, shuffle=True, random_state=seed)
        search = GridSearchCV(
            clone(estimator),
            grid,
            scoring="f1_macro",
            cv=inner,
            n_jobs=1,
            refit=True,
        )
        search.fit(x_values[train_index], y_values[train_index])
        predicted = search.predict(x_values[test_index])
        predictions[test_index] = predicted
        rows.append(
            {
                "model": name,
                "fold": fold,
                "best_params": str(search.best_params_),
                **classification_scores(y_values[test_index], predicted),
            }
        )
        print(f"{name} fold {fold}: macro F1 {rows[-1]['macro_f1']:.3f} params {search.best_params_}")
    return pd.DataFrame(rows), predictions


def main() -> None:
    RESULT_DIR.mkdir(parents=True, exist_ok=True)
    config = load_config(ROOT)
    seed = int(config["cv_seed"])
    expression, labels, _meta = load_xy("discovery")
    genes = predefined_panels()[13]
    x_values = expression[genes].to_numpy(dtype=float)
    y_values = labels.to_numpy()
    fold_rows = []
    for name, (estimator, grid) in estimators(seed).items():
        scores, predictions = nested_cv(
            name, estimator, grid, x_values, y_values, seed, int(config["cv_folds"])
        )
        fold_rows.append(scores)
        confusion_frame(y_values, predictions).to_csv(RESULT_DIR / f"nested_confusion_{name}.csv")
    folds = pd.concat(fold_rows, ignore_index=True)
    folds.to_csv(RESULT_DIR / "nested_cv_fold_scores.csv", index=False)
    summaries = []
    for name, group in folds.groupby("model"):
        summaries.append({"model": name, **summarize_folds(group)})
    pd.DataFrame(summaries).to_csv(RESULT_DIR / "nested_cv_summary.csv", index=False)


if __name__ == "__main__":
    main()
