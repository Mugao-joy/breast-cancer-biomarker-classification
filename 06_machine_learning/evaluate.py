"""Score the prespecified comparisons once on the held-out cohort.

Run only after finalize_selection.py. This script does not change the
selected model or panel size.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.dummy import DummyClassifier
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GridSearchCV, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "02_data"))
sys.path.insert(0, str(ROOT / "06_machine_learning"))

from brca_audit.config import load_config
from brca_audit.datasets import load_xy, pam50_symbols, predefined_panels
from brca_audit.metrics import (
    LABELS,
    classification_scores,
    confusion_frame,
    multiclass_roc_auc,
    per_class_scores,
)
from train import estimators


def aligned_probabilities(model, features) -> np.ndarray:
    estimator = model.named_steps["model"] if isinstance(model, Pipeline) else model
    probabilities = model.predict_proba(features)
    order = [list(estimator.classes_).index(label) for label in LABELS]
    return probabilities[:, order]


def fit_predict(name: str, model, train_x, train_y, test_x, test_y) -> dict:
    model.fit(train_x, train_y)
    predicted = model.predict(test_x)
    row = {"comparison": name, **classification_scores(test_y, predicted)}
    if hasattr(model, "predict_proba"):
        row["macro_ovr_auc"] = multiclass_roc_auc(test_y, aligned_probabilities(model, test_x))
    confusion_frame(test_y, predicted).to_csv(RESULT_DIR / f"heldout_confusion_{name}.csv")
    per_class_scores(test_y, predicted).to_csv(RESULT_DIR / f"heldout_per_class_{name}.csv", index=False)
    return row


def logistic() -> Pipeline:
    return Pipeline(
        [
            ("scale", StandardScaler()),
            ("model", LogisticRegression(C=1.0, solver="lbfgs", max_iter=2000, class_weight="balanced")),
        ]
    )


def selected_genes(pool: list[str], train_x: pd.DataFrame, train_y: pd.Series, k: int) -> list[str]:
    selector = SelectKBest(f_classif, k=k)
    selector.fit(train_x[pool].to_numpy(dtype=float), train_y.to_numpy())
    return [gene for gene, keep in zip(pool, selector.get_support()) if keep]


RESULT_DIR = ROOT / "06_machine_learning" / "results"
FIGURE_DIR = ROOT / "06_machine_learning" / "figures"


def main() -> None:
    RESULT_DIR.mkdir(parents=True, exist_ok=True)
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    specification = json.loads((RESULT_DIR / "final_specification.json").read_text(encoding="utf-8"))
    config = load_config(ROOT)
    discovery_x, discovery_y, _discovery_meta = load_xy("discovery", genes="all")
    heldout_x, heldout_y, _heldout_meta = load_xy("heldout", genes="all")
    heldout_x = heldout_x[discovery_x.columns]
    rows = []
    gene_lists = []

    rows.append(
        fit_predict(
            "majority_dummy",
            DummyClassifier(strategy="most_frequent"),
            discovery_x.iloc[:, :1],
            discovery_y,
            heldout_x.iloc[:, :1],
            heldout_y,
        )
    )

    predefined = predefined_panels()[13]
    rows.append(
        fit_predict(
            "l2_logistic_predefined_13",
            logistic(),
            discovery_x[predefined],
            discovery_y,
            heldout_x[predefined],
            heldout_y,
        )
    )
    gene_lists.append({"comparison": "l2_logistic_predefined_13", "gene_symbol": ";".join(predefined)})

    selected_name = specification["selected_model"]
    if selected_name != "l2_logistic":
        estimator, grid = estimators(int(config["cv_seed"]))[selected_name]
        search = GridSearchCV(
            estimator,
            grid,
            scoring="f1_macro",
            cv=StratifiedKFold(n_splits=3, shuffle=True, random_state=int(config["cv_seed"])),
            n_jobs=1,
            refit=True,
        )
        rows.append(
            fit_predict(
                f"selected_{selected_name}",
                search,
                discovery_x[predefined],
                discovery_y,
                heldout_x[predefined],
                heldout_y,
            )
        )

    for comparison, k, pool in (
        (
            "data_driven_all_genes",
            int(specification["data_driven_k"]),
            discovery_x.columns.tolist(),
        ),
        (
            "data_driven_non_pam50",
            int(specification["non_pam50_k"]),
            [gene for gene in discovery_x.columns if gene not in pam50_symbols()],
        ),
    ):
        genes = selected_genes(pool, discovery_x, discovery_y, k)
        rows.append(
            fit_predict(
                comparison,
                logistic(),
                discovery_x[genes],
                discovery_y,
                heldout_x[genes],
                heldout_y,
            )
        )
        for gene in genes:
            gene_lists.append({"comparison": comparison, "gene_symbol": gene})

    pam50_genes = [gene for gene in sorted(pam50_symbols()) if gene in discovery_x.columns]
    rows.append(
        fit_predict(
            "pam50_reference",
            logistic(),
            discovery_x[pam50_genes],
            discovery_y,
            heldout_x[pam50_genes],
            heldout_y,
        )
    )
    for gene in pam50_genes:
        gene_lists.append({"comparison": "pam50_reference", "gene_symbol": gene})

    results = pd.DataFrame(rows)
    results.to_csv(RESULT_DIR / "heldout_comparison.csv", index=False)
    pd.DataFrame(gene_lists).to_csv(RESULT_DIR / "heldout_gene_lists.csv", index=False)
    print(results.to_string(index=False))

    figure, axis = plt.subplots(figsize=(8, 4.5))
    axis.bar(results["comparison"], results["macro_f1"], color="#0072B2")
    axis.set_ylabel("Held-out macro F1")
    axis.set_title("One held-out evaluation of the prespecified comparisons")
    axis.tick_params(axis="x", rotation=25)
    figure.tight_layout()
    figure.savefig(FIGURE_DIR / "heldout_macro_f1.png", dpi=300)
    figure.savefig(FIGURE_DIR / "heldout_macro_f1.pdf")
    plt.close(figure)


if __name__ == "__main__":
    main()
