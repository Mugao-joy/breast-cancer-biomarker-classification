"""Checks for the processed discovery and held-out matrices."""

from pathlib import Path

import pandas as pd
import pytest

from brca_audit.config import find_project_root

ROOT = find_project_root()
PROCESSED = ROOT / "02_data" / "processed"


@pytest.mark.skipif(not (PROCESSED / "discovery_metadata.csv").exists(), reason="preprocessing has not been run")
def test_processed_partitions_match_the_locked_inventory():
    inventory = pd.read_csv(ROOT / "02_data" / "tables" / "audit" / "sample_inventory.csv", dtype=str)
    discovery = pd.read_csv(PROCESSED / "discovery_metadata.csv", dtype=str)
    heldout = pd.read_csv(PROCESSED / "heldout_metadata.csv", dtype=str)
    assert set(discovery["patient_id"]).isdisjoint(set(heldout["patient_id"]))
    assert set(discovery["sample_id"]) == set(
        inventory.loc[inventory["cohort"] == "discovery_train", "sample_id"]
    )
    assert set(heldout["sample_id"]) == set(
        inventory.loc[inventory["cohort"] == "heldout_test", "sample_id"]
    )
    log = pd.read_csv(PROCESSED / "preprocessing_log.csv")
    recentred = log.loc[log["item"] == "recentred", "value"].iloc[0]
    assert recentred == "no"


def test_candidate_panel_order_is_unique_and_complete():
    candidates = pd.read_csv(ROOT / "04_biomarker_selection" / "candidate_biomarkers.csv")
    assert candidates["predefined_panel_order"].is_unique
    assert list(candidates.sort_values("predefined_panel_order")["gene_symbol"][:3]) == [
        "ESR1",
        "ERBB2",
        "KRT5",
    ]
