"""Shared classification metrics.

Macro F1, balanced accuracy, and subtype order are defined once so every
model comparison uses the same calculation.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    confusion_matrix,
    f1_score,
    precision_score,
    recall_score,
    roc_auc_score,
)

LABELS = ["Luminal A", "Luminal B", "HER2-enriched", "Basal-like"]


def classification_scores(y_true, y_pred, labels: list[str] | None = None) -> dict[str, float]:
    labels = LABELS if labels is None else labels
    return {
        "accuracy": float(accuracy_score(y_true, y_pred)),
        "balanced_accuracy": float(balanced_accuracy_score(y_true, y_pred)),
        "macro_f1": float(f1_score(y_true, y_pred, average="macro", labels=labels, zero_division=0)),
        "macro_precision": float(
            precision_score(y_true, y_pred, average="macro", labels=labels, zero_division=0)
        ),
        "macro_recall": float(recall_score(y_true, y_pred, average="macro", labels=labels, zero_division=0)),
    }


def per_class_scores(y_true, y_pred) -> pd.DataFrame:
    precision = precision_score(y_true, y_pred, average=None, labels=LABELS, zero_division=0)
    recall = recall_score(y_true, y_pred, average=None, labels=LABELS, zero_division=0)
    f1 = f1_score(y_true, y_pred, average=None, labels=LABELS, zero_division=0)
    matrix = confusion_matrix(y_true, y_pred, labels=LABELS)
    return pd.DataFrame(
        {
            "subtype": LABELS,
            "precision": precision,
            "recall": recall,
            "f1": f1,
            "support": matrix.sum(axis=1),
        }
    )


def confusion_frame(y_true, y_pred) -> pd.DataFrame:
    matrix = confusion_matrix(y_true, y_pred, labels=LABELS)
    return pd.DataFrame(matrix, index=LABELS, columns=LABELS)


def summarize_folds(fold_scores: pd.DataFrame) -> dict[str, float]:
    summary = {}
    for metric in ("accuracy", "balanced_accuracy", "macro_f1", "macro_precision", "macro_recall"):
        values = fold_scores[metric].to_numpy(dtype=float)
        mean = float(np.mean(values))
        sd = float(np.std(values, ddof=1)) if len(values) > 1 else 0.0
        # Interval across cross-validation folds, not a patient-level confidence interval.
        t_critical = 2.776 if len(values) == 5 else 1.96
        half_width = t_critical * sd / np.sqrt(len(values)) if len(values) > 1 else 0.0
        summary[f"{metric}_mean"] = mean
        summary[f"{metric}_sd"] = sd
        summary[f"{metric}_fold_interval_low"] = mean - half_width
        summary[f"{metric}_fold_interval_high"] = mean + half_width
    return summary


def multiclass_roc_auc(y_true, probabilities: np.ndarray) -> float:
    # Probability columns are in LABELS order. roc_auc_score requires that order to be sorted.
    column_order = np.argsort(LABELS)
    return float(
        roc_auc_score(
            y_true,
            probabilities[:, column_order],
            multi_class="ovr",
            average="macro",
            labels=sorted(LABELS),
        )
    )
