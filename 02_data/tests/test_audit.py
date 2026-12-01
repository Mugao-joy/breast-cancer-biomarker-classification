"""Checks against the TCGA files and the audit outputs."""

import hashlib
from pathlib import Path

import pandas as pd
import pytest

from brca_audit.audit import run_audit
from brca_audit.config import find_project_root, load_config, resolve

ROOT = find_project_root()


def _md5(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


@pytest.fixture(scope="module")
def audit_metrics():
    return run_audit(ROOT)


def test_raw_files_match_published_gdc_checksums():
    config = load_config(ROOT)
    expression = resolve(config, "expression_path")
    subtypes = resolve(config, "subtypes_path")
    assert _md5(expression) == config["expression_md5"]
    assert _md5(subtypes) == config["subtypes_md5"]
    assert expression.stat().st_size == int(config["expression_bytes"])
    assert subtypes.stat().st_size == int(config["subtypes_bytes"])


def test_sample_identifiers_align_and_are_unique():
    config = load_config(ROOT)
    subtypes = pd.read_csv(resolve(config, "subtypes_path"), sep="\t")
    with resolve(config, "expression_path").open(encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
    expression_samples = header[1:]
    assert header[0] == "NAME"
    assert len(expression_samples) == len(set(expression_samples))
    assert subtypes["Sample"].is_unique
    assert set(expression_samples) == set(subtypes["Sample"])
    assert set(subtypes["PAM50"]) <= {"LumA", "LumB", "Her2", "Basal", "Normal"}


def test_audit_outputs_match_independent_alignment(audit_metrics):
    assert audit_metrics["expression_md5_matches_gdc_manifest"] is True
    assert audit_metrics["subtypes_md5_matches_gdc_manifest"] is True
    assert audit_metrics["n_expression_only"] == 0
    assert audit_metrics["n_subtypes_only"] == 0
    assert audit_metrics["n_samples_in_both"] == audit_metrics["n_subtype_rows"]
    assert audit_metrics["n_duplicate_gene_symbols"] == 0
    assert audit_metrics["n_duplicate_sample_rows"] == 0
    assert audit_metrics["n_unassigned_conflict"] == 0
    assert audit_metrics["receptor_status_present"] is False
    assert audit_metrics["external_validation_dataset_present"] is False


def test_cohort_file_has_no_expression_features_or_patient_leakage(audit_metrics):
    inventory = pd.read_csv(ROOT / "02_data" / "tables" / "audit" / "sample_inventory.csv")
    assert "ESR1" not in inventory.columns
    included = inventory.loc[inventory["inclusion_status"] == "included"]
    assert set(included["pam50_label_raw"]) <= {"LumA", "LumB", "Her2", "Basal"}
    assert set(included["tissue_type"]) == {"tumor"}
    train = set(included.loc[included["cohort"] == "discovery_train", "patient_id"])
    test = set(included.loc[included["cohort"] == "heldout_test", "patient_id"])
    assert train.isdisjoint(test)
    assert len(train) + len(test) == included["patient_id"].nunique()
    assert not (ROOT / "02_data" / "tables" / "audit" / "model_features.csv").exists()
    assert audit_metrics["n_discovery_train"] + audit_metrics["n_heldout_test"] == audit_metrics["n_included"]


def _as_bool(values: pd.Series) -> pd.Series:
    if values.dtype == bool:
        return values
    return values.astype(str).str.lower().map({"true": True, "false": False}).astype(bool)


def test_candidate_and_pam50_checks_agree_with_the_gene_column(audit_metrics):
    genes = pd.read_csv(
        ROOT / "02_data" / "BRCA.exp.547.med.txt",
        sep="\t",
        usecols=[0],
    ).iloc[:, 0].astype(str)
    gene_set = set(genes)
    candidates = pd.read_csv(ROOT / "02_data" / "tables" / "audit" / "candidate_gene_presence.csv")
    assert _as_bool(candidates["expected_matches_reference"]).all()
    observed = set(candidates.loc[_as_bool(candidates["present_in_expression"]), "gene_symbol"])
    assert observed == set(candidates["gene_symbol"]).intersection(gene_set)
    pam50 = pd.read_csv(ROOT / "02_data" / "tables" / "audit" / "pam50_gene_presence.csv")
    assert len(pam50) == 50
    either = pam50["gene_symbol"].isin(gene_set) | pam50["pcr_id"].isin(gene_set)
    reported = _as_bool(pam50["either_identifier_in_matrix"])
    assert either.reset_index(drop=True).equals(reported.reset_index(drop=True))
    assert audit_metrics["n_candidate_genes_present"] == int(_as_bool(candidates["present_in_expression"]).sum())


def test_r_audit_agrees_when_it_has_been_executed(audit_metrics):
    summary_path = ROOT / "02_data" / "tables" / "audit_r" / "dataset_summary.csv"
    if not summary_path.exists():
        pytest.skip("R audit has not been executed in this environment")
    summary = pd.read_csv(summary_path).set_index("item")["value"]
    for item in (
        "n_genes",
        "n_expression_samples",
        "n_subtype_rows",
        "n_missing_values",
        "n_included",
        "n_excluded",
        "n_candidate_genes_present",
        "n_pam50_either_identifier_present",
        "n_unique_patients",
    ):
        assert int(float(summary.loc[item])) == int(audit_metrics[item])


def test_audit_does_not_change_raw_checksums(audit_metrics):
    config = load_config(ROOT)
    assert _md5(resolve(config, "expression_path")) == config["expression_md5"]
    assert _md5(resolve(config, "subtypes_path")) == config["subtypes_md5"]
    assert audit_metrics["n_genes"] > 0
