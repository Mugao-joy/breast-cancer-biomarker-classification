"""Load the processed cohort without changing the locked sample split."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from brca_audit.config import find_project_root, load_config, resolve
from brca_audit.metrics import LABELS


def processed_dir(root: Path | None = None) -> Path:
    return (root or find_project_root()) / "02_data" / "processed"


def load_metadata(split: str, root: Path | None = None) -> pd.DataFrame:
    if split not in {"discovery", "heldout"}:
        raise ValueError("split must be 'discovery' or 'heldout'")
    meta = pd.read_csv(processed_dir(root) / f"{split}_metadata.csv", dtype=str)
    if split == "discovery" and not meta["cohort"].eq("discovery_train").all():
        raise ValueError("discovery metadata contains a sample outside the discovery cohort")
    if split == "heldout" and not meta["cohort"].eq("heldout_test").all():
        raise ValueError("held-out metadata contains a sample outside the held-out cohort")
    return meta


def load_expression(split: str, candidate_only: bool = False, root: Path | None = None) -> pd.DataFrame:
    """Return expression with samples in rows and genes in columns."""
    name = f"{split}_{'candidates' if candidate_only else 'expression'}.tsv"
    table = pd.read_csv(processed_dir(root) / name, sep="\t", index_col=0)
    return table.T


def load_xy(split: str, genes: list[str] | None | str = None, root: Path | None = None):
    meta = load_metadata(split, root)
    if genes == "all":
        expression = load_expression(split, candidate_only=False, root=root)
        genes = list(expression.columns)
    elif genes is None:
        expression = load_expression(split, candidate_only=True, root=root)
        genes = list(expression.columns)
    else:
        expression = load_expression(split, candidate_only=False, root=root)
        missing = [gene for gene in genes if gene not in expression.columns]
        if missing:
            raise ValueError(f"genes absent from the processed matrix: {missing}")
        expression = expression[genes]
    expression = expression.loc[meta["sample_id"]]
    labels = pd.Series(meta["pam50_label_standard"].to_numpy(), index=expression.index, name="subtype")
    unknown = set(labels) - set(LABELS)
    if unknown:
        raise ValueError(f"unexpected subtype labels: {sorted(unknown)}")
    return expression, labels, meta


def candidate_table(root: Path | None = None) -> pd.DataFrame:
    config = load_config(root)
    table = pd.read_csv(resolve(config, "biomarkers_path"))
    return table.sort_values("predefined_panel_order")


def predefined_panels(root: Path | None = None) -> dict[int, list[str]]:
    ordered = candidate_table(root)["gene_symbol"].tolist()
    panels = {}
    for size in (3, 5, 10, 13):
        if size <= len(ordered):
            panels[size] = ordered[:size]
    if len(ordered) not in panels:
        panels[len(ordered)] = ordered
    return panels


def pam50_symbols(root: Path | None = None) -> set[str]:
    config = load_config(root)
    table = pd.read_csv(resolve(config, "pam50_reference_path"))
    return set(table["gene_symbol"]).union(set(table["pcr_id"]))
