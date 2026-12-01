"""Compare predefined and data-driven panels inside discovery cross-validation.

Feature selection for data-driven panels is fit on the training portion of
each fold. The held-out cohort is not read.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "02_data"))

from brca_audit.config import load_config
from brca_audit.datasets import load_xy, pam50_symbols, predefined_panels
from brca_audit.metrics import classification_scores, per_class_scores, summarize_folds


def classifier() -> Pipeline:
    return Pipeline(
        [
            ("scale", StandardScaler()),
            (
                "model",
                LogisticRegression(
                    C=1.0,
                    solver="lbfgs",
                    max_iter=2000,
                    class_weight="balanced",
                ),
            ),
        ]
    )


def evaluate_fixed_panel(name, genes, expression, labels, cv) -> tuple[dict, pd.DataFrame, pd.DataFrame]:
    x_values = expression[genes].to_numpy(dtype=float)
    y_values = labels.to_numpy()
    rows = []
    predictions = np.empty(len(y_values), dtype=object)
    for fold, (train_index, test_index) in enumerate(cv.split(x_values, y_values), start=1):
        model = classifier()
        model.fit(x_values[train_index], y_values[train_index])
        predicted = model.predict(x_values[test_index])
        predictions[test_index] = predicted
        rows.append({"panel": name, "fold": fold, **classification_scores(y_values[test_index], predicted)})
    scores = pd.DataFrame(rows)
    by_class = per_class_scores(y_values, predictions)
    by_class.insert(0, "panel", name)
    summary = {
        "panel": name,
        "n_genes": len(genes),
        "selection": "predefined",
        "genes": ";".join(genes),
        **summarize_folds(scores),
    }
    return summary, scores, by_class


def evaluate_selected_panel(name, expression, labels, genes, k, cv) -> tuple[dict, pd.DataFrame, pd.DataFrame]:
    x_values = expression[genes].to_numpy(dtype=float)
    y_values = labels.to_numpy()
    rows = []
    selections = []
    predictions = np.empty(len(y_values), dtype=object)
    for fold, (train_index, test_index) in enumerate(cv.split(x_values, y_values), start=1):
        selector = SelectKBest(f_classif, k=k)
        selector.fit(x_values[train_index], y_values[train_index])
        chosen = [gene for gene, keep in zip(genes, selector.get_support()) if keep]
        model = classifier()
        model.fit(x_values[train_index][:, selector.get_support()], y_values[train_index])
        predicted = model.predict(x_values[test_index][:, selector.get_support()])
        predictions[test_index] = predicted
        rows.append({"panel": name, "fold": fold, **classification_scores(y_values[test_index], predicted)})
        for gene in chosen:
            selections.append({"panel": name, "fold": fold, "gene_symbol": gene})
    scores = pd.DataFrame(rows)
    by_class = per_class_scores(y_values, predictions)
    by_class.insert(0, "panel", name)
    summary = {
        "panel": name,
        "n_genes": k,
        "selection": "training_fold_f_classif",
        "genes": "",
        **summarize_folds(scores),
    }
    return summary, scores, pd.DataFrame(selections), by_class


def main() -> None:
    result_dir = ROOT / "06_machine_learning" / "results"
    figure_dir = ROOT / "06_machine_learning" / "figures"
    result_dir.mkdir(parents=True, exist_ok=True)
    figure_dir.mkdir(parents=True, exist_ok=True)
    config = load_config(ROOT)
    cv = StratifiedKFold(n_splits=int(config["cv_folds"]), shuffle=True, random_state=int(config["cv_seed"]))
    expression, labels, _meta = load_xy("discovery")
    full_expression, full_labels, _full_meta = load_xy("discovery", genes="all")
    summaries = []
    fold_rows = []
    selection_rows = []
    class_rows = []
    for size, genes in predefined_panels().items():
        summary, scores, by_class = evaluate_fixed_panel(f"predefined_{size}", genes, expression, labels, cv)
        summaries.append(summary)
        fold_rows.append(scores)
        class_rows.append(by_class)
        print(f"predefined {size}: macro F1 {summary['macro_f1_mean']:.3f}")

    non_pam50_predefined = [
        gene
        for gene in predefined_panels()[13]
        if gene not in pam50_symbols()
    ]
    summary, scores, by_class = evaluate_fixed_panel(
        "predefined_non_pam50", non_pam50_predefined, expression, labels, cv
    )
    summaries.append(summary)
    fold_rows.append(scores)
    class_rows.append(by_class)

    pam50_present = [gene for gene in sorted(pam50_symbols()) if gene in full_expression.columns]
    summary, scores, by_class = evaluate_fixed_panel("pam50_reference", pam50_present, full_expression, full_labels, cv)
    summaries.append(summary)
    fold_rows.append(scores)
    class_rows.append(by_class)
    print(f"PAM50 reference ({len(pam50_present)}): macro F1 {summary['macro_f1_mean']:.3f}")

    all_genes = full_expression.columns.tolist()
    outside_pam50 = [gene for gene in all_genes if gene not in pam50_symbols()]
    for pool_name, pool in (("data_driven_all_genes", all_genes), ("data_driven_non_pam50", outside_pam50)):
        for k in (3, 5, 10, 15, 20, 50, 200):
            if k > len(pool):
                continue
            summary, scores, selected, by_class = evaluate_selected_panel(
                f"{pool_name}_{k}", full_expression, full_labels, pool, k, cv
            )
            summaries.append(summary)
            fold_rows.append(scores)
            selection_rows.append(selected)
            class_rows.append(by_class)
            print(f"{pool_name} {k}: macro F1 {summary['macro_f1_mean']:.3f}")

    pd.DataFrame(summaries).to_csv(result_dir / "panel_size_summary.csv", index=False)
    pd.concat(fold_rows, ignore_index=True).to_csv(result_dir / "panel_size_fold_scores.csv", index=False)
    if selection_rows:
        pd.concat(selection_rows, ignore_index=True).to_csv(result_dir / "panel_gene_selections.csv", index=False)
    pd.concat(class_rows, ignore_index=True).to_csv(result_dir / "panel_per_class.csv", index=False)

    plot_data = pd.DataFrame(summaries)
    figure, axis = plt.subplots(figsize=(7.5, 4.8))
    series = (
        (["data_driven_all_genes_3", "data_driven_all_genes_5", "data_driven_all_genes_10", "data_driven_all_genes_15", "data_driven_all_genes_20", "data_driven_all_genes_50", "data_driven_all_genes_200"], "Univariate selection, all genes", "#0072B2"),
        (["data_driven_non_pam50_3", "data_driven_non_pam50_5", "data_driven_non_pam50_10", "data_driven_non_pam50_15", "data_driven_non_pam50_20", "data_driven_non_pam50_50", "data_driven_non_pam50_200"], "Univariate selection outside PAM50", "#D55E00"),
        (["predefined_3", "predefined_5", "predefined_10", "predefined_13"], "Predefined biological panel", "#009E73"),
    )
    for names, label, color in series:
        subset = plot_data[plot_data["panel"].isin(names)]
        axis.errorbar(
            subset["n_genes"],
            subset["macro_f1_mean"],
            yerr=subset["macro_f1_sd"],
            fmt="-o",
            color=color,
            capsize=3,
            label=label,
        )
    pam50_row = plot_data[plot_data["panel"] == "pam50_reference"]
    axis.errorbar(
        pam50_row["n_genes"],
        pam50_row["macro_f1_mean"],
        yerr=pam50_row["macro_f1_sd"],
        fmt="D",
        color="#CC79A7",
        capsize=3,
        label="PAM50 50-gene reference",
    )
    axis.set_xlabel("Number of genes")
    axis.set_ylabel("Discovery cross-validated macro F1")
    axis.set_title("Panel size and discovery classification performance")
    axis.legend(frameon=False)
    figure.tight_layout()
    figure.savefig(figure_dir / "panel_size_macro_f1.png", dpi=300)
    figure.savefig(figure_dir / "panel_size_macro_f1.pdf")
    plt.close(figure)


if __name__ == "__main__":
    main()
