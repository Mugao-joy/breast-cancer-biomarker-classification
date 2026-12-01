"""Choose the model family and panel sizes from discovery scores only.

This script does not read the held-out cohort and does not refit models.
The parsimony rule is fixed here before the scores are interpreted:

If the highest discovery mean macro F1 is less than 0.01 above a simpler
model, keep the simpler model. Among data-driven panel sizes, keep the
smallest panel whose mean macro F1 is within 0.01 of the best size.
That margin is a reporting rule, not a non-inferiority test.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "02_data"))

from brca_audit.config import load_config

SIMPLICITY = [
    "majority_dummy",
    "lda",
    "unpenalized_logistic",
    "l2_logistic",
    "linear_svc",
    "random_forest",
    "hist_gradient_boosting",
]


def choose_simplest(scores: dict[str, float], margin: float) -> str:
    best = max(scores.values())
    within_margin = [name for name in SIMPLICITY if name in scores and best - scores[name] < margin]
    return within_margin[0]


def choose_smallest_panel(table: pd.DataFrame, prefix: str, margin: float) -> pd.Series:
    subset = table[table["panel"].str.startswith(prefix)].copy()
    best = subset["macro_f1_mean"].max()
    eligible = subset[best - subset["macro_f1_mean"] < margin]
    return eligible.sort_values(["n_genes", "macro_f1_mean"]).iloc[0]


def main() -> None:
    config = load_config(ROOT)
    margin = float(config["simpler_model_margin"])
    baseline = pd.read_csv(ROOT / "05_statistical_model" / "results" / "baseline_summary.csv")
    nested = pd.read_csv(ROOT / "06_machine_learning" / "results" / "nested_cv_summary.csv")
    panels = pd.read_csv(ROOT / "06_machine_learning" / "results" / "panel_size_summary.csv")
    scores = {}
    for table in (baseline, nested):
        for _, row in table.iterrows():
            if row["model"] == "stratified_dummy":
                continue
            scores[row["model"]] = float(row["macro_f1_mean"])
    selected_model = choose_simplest(scores, margin)
    all_gene_panel = choose_smallest_panel(panels, "data_driven_all_genes_", margin)
    non_pam50_panel = choose_smallest_panel(panels, "data_driven_non_pam50_", margin)
    selections = pd.read_csv(ROOT / "06_machine_learning" / "results" / "panel_gene_selections.csv")
    stability_rows = []
    for panel_name in (all_gene_panel["panel"], non_pam50_panel["panel"]):
        chosen = selections[selections["panel"] == panel_name]
        counts = chosen.groupby("gene_symbol").size()
        for gene, count in counts.items():
            stability_rows.append(
                {
                    "panel": panel_name,
                    "gene_symbol": gene,
                    "folds_selected": int(count),
                    "fold_frequency": float(count) / chosen["fold"].nunique(),
                }
            )
    pd.DataFrame(stability_rows).sort_values(
        ["panel", "fold_frequency", "gene_symbol"], ascending=[True, False, True]
    ).to_csv(ROOT / "06_machine_learning" / "results" / "panel_selection_stability.csv", index=False)

    specification = {
        "selection_metric": "discovery_cv_macro_f1",
        "simpler_model_margin": margin,
        "selected_model": selected_model,
        "model_scores": scores,
        "data_driven_panel": all_gene_panel["panel"],
        "data_driven_k": int(all_gene_panel["n_genes"]),
        "data_driven_macro_f1_mean": float(all_gene_panel["macro_f1_mean"]),
        "non_pam50_panel": non_pam50_panel["panel"],
        "non_pam50_k": int(non_pam50_panel["n_genes"]),
        "non_pam50_macro_f1_mean": float(non_pam50_panel["macro_f1_mean"]),
        "heldout_used_for_selection": False,
    }
    destination = ROOT / "06_machine_learning" / "results" / "final_specification.json"
    destination.write_text(json.dumps(specification, indent=2), encoding="utf-8")
    print(json.dumps(specification, indent=2))


if __name__ == "__main__":
    main()
