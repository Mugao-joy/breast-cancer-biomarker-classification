"""Validate raw-file integrity, cohort partitions, and processed exports.

Run from the repository root:

    uv run python 02_data/data_validation.py
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "02_data"))

from brca_audit.audit import file_md5
from brca_audit.config import load_config, resolve


def fail(message: str) -> None:
    print("FAIL:", message)
    raise SystemExit(1)


def main() -> None:
    config = load_config(ROOT)
    expression = resolve(config, "expression_path")
    subtypes = resolve(config, "subtypes_path")
    if file_md5(expression) != config["expression_md5"]:
        fail("expression checksum does not match the published GDC manifest")
    if file_md5(subtypes) != config["subtypes_md5"]:
        fail("subtype checksum does not match the published GDC manifest")

    inventory_path = resolve(config, "python_tables_dir") / "sample_inventory.csv"
    if not inventory_path.exists():
        fail("sample inventory is missing; run 02_data/run_dataset_audit.py first")

    import pandas as pd

    inventory = pd.read_csv(inventory_path, dtype=str)
    included = inventory.loc[inventory["inclusion_status"] == "included"]
    if not set(included["pam50_label_raw"]) <= {"LumA", "LumB", "Her2", "Basal"}:
        fail("included samples contain a subtype outside the four-class question")
    if set(included["tissue_type"]) != {"tumor"}:
        fail("included samples are not all primary tumors")
    train = set(included.loc[included["cohort"] == "discovery_train", "patient_id"])
    test = set(included.loc[included["cohort"] == "heldout_test", "patient_id"])
    if train & test:
        fail("a patient is in both discovery and held-out partitions")
    if len(train) + len(test) != included["patient_id"].nunique():
        fail("an included patient has no cohort assignment")

    processed = ROOT / "02_data" / "processed"
    discovery_meta = processed / "discovery_metadata.csv"
    heldout_meta = processed / "heldout_metadata.csv"
    if discovery_meta.exists() and heldout_meta.exists():
        discovery = pd.read_csv(discovery_meta, dtype=str)
        heldout = pd.read_csv(heldout_meta, dtype=str)
        if set(discovery["patient_id"]) & set(heldout["patient_id"]):
            fail("processed discovery and held-out metadata share a patient")
        if set(discovery["sample_id"]) != set(
            included.loc[included["cohort"] == "discovery_train", "sample_id"]
        ):
            fail("processed discovery samples do not match the locked cohort")
        if set(heldout["sample_id"]) != set(
            included.loc[included["cohort"] == "heldout_test", "sample_id"]
        ):
            fail("processed held-out samples do not match the locked cohort")
        for name, meta in (("discovery", discovery), ("heldout", heldout)):
            matrix = processed / f"{name}_expression.tsv"
            if not matrix.exists():
                fail(f"missing {matrix.name}")
            header = matrix.open(encoding="utf-8").readline().rstrip("\n").split("\t")
            if set(header[1:]) != set(meta["sample_id"]):
                fail(f"{name} expression columns do not match its metadata")
    print(
        f"Validation passed: {len(train)} discovery patients, "
        f"{len(test)} held-out patients, raw checksums unchanged."
    )


if __name__ == "__main__":
    main()
