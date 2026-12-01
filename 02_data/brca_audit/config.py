"""Load analysis.yaml and the small cohort tables."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import yaml


def parse_bool_column(values: pd.Series) -> pd.Series:
    """Parse true/false from YAML-backed CSV without treating 'false' as true."""
    if values.dtype == bool:
        return values
    mapped = values.astype(str).str.strip().str.lower().map({"true": True, "false": False})
    if mapped.isna().any():
        bad = values.loc[mapped.isna()].unique().tolist()
        raise ValueError(f"expected true/false values, found {bad}")
    return mapped.astype(bool)


def find_project_root(start: Path | None = None) -> Path:
    """Walk upward until 02_data/config/analysis.yaml is found."""
    here = (start or Path(__file__)).resolve()
    for candidate in [here, *here.parents]:
        if (candidate / "02_data" / "config" / "analysis.yaml").is_file():
            return candidate
    raise FileNotFoundError("Could not find 02_data/config/analysis.yaml from " + str(here))


def load_config(project_root: Path | None = None) -> dict:
    root = project_root or find_project_root()
    with (root / "02_data" / "config" / "analysis.yaml").open(encoding="utf-8") as handle:
        config = yaml.safe_load(handle)
    config["_project_root"] = root
    return config


def resolve(config: dict, key: str) -> Path:
    return config["_project_root"] / config[key]


def load_subtype_map(config: dict) -> pd.DataFrame:
    table = pd.read_csv(resolve(config, "subtype_map_path"))
    required = {"raw_label", "standard_label", "in_four_class_analysis", "interpretation"}
    missing = required - set(table.columns)
    if missing:
        raise ValueError(f"subtype map is missing columns: {sorted(missing)}")
    table["in_four_class_analysis"] = parse_bool_column(table["in_four_class_analysis"])
    if table["raw_label"].duplicated().any():
        raise ValueError("subtype map contains duplicate raw labels")
    return table


def load_biomarkers(config: dict) -> pd.DataFrame:
    table = pd.read_csv(resolve(config, "biomarkers_path"))
    if table["gene_symbol"].duplicated().any():
        raise ValueError("biomarker config contains duplicate gene symbols")
    return table


def load_pam50_reference(config: dict) -> pd.DataFrame:
    table = pd.read_csv(resolve(config, "pam50_reference_path"))
    if len(table) != 50:
        raise ValueError(f"PAM50 reference table has {len(table)} rows; expected 50")
    return table
