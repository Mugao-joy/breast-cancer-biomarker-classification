"""Cohort assignment rules, independent of the expression matrix."""

import pandas as pd

from brca_audit.cohort import TRAIN, TEST, assign_cohorts, n_test_for


def _samples():
    rows = []
    labels = {"LumA": 10, "LumB": 5, "Her2": 4, "Basal": 6, "Normal": 2}
    patient_number = 0
    for label, count in labels.items():
        for _ in range(count):
            patient = f"TCGA-AA-{patient_number:04d}"
            patient_number += 1
            rows.append(
                {
                    "sample_id": patient + "-01A-11R-A034-07",
                    "patient_id": patient,
                    "tissue_type": "tumor",
                    "pam50_label_raw": label,
                }
            )
    paired_patient = "TCGA-AA-PAIR"
    rows.append(
        {
            "sample_id": paired_patient + "-01A-11R-A034-07",
            "patient_id": paired_patient,
            "tissue_type": "tumor",
            "pam50_label_raw": "LumA",
        }
    )
    rows.append(
        {
            "sample_id": paired_patient + "-11A-11R-A034-07",
            "patient_id": paired_patient,
            "tissue_type": "tumor-adjacent normal",
            "pam50_label_raw": "Normal",
        }
    )
    return pd.DataFrame(rows)


def test_split_keeps_patients_intact_and_excludes_non_analysis_samples():
    assigned = assign_cohorts(
        _samples(),
        analysis_raw_labels={"LumA", "LumB", "Her2", "Basal"},
        include_tissue_type="tumor",
        seed=20261201,
        test_fraction=0.20,
    )
    included = assigned.loc[assigned["inclusion_status"] == "included"]
    train_patients = set(included.loc[included["cohort"] == TRAIN, "patient_id"])
    test_patients = set(included.loc[included["cohort"] == TEST, "patient_id"])
    assert train_patients.isdisjoint(test_patients)
    assert (included["cohort"].isin([TRAIN, TEST])).all()
    excluded = assigned.loc[assigned["inclusion_status"] == "excluded"]
    assert set(excluded["pam50_label_raw"]) == {"Normal"}
    assert set(excluded["exclusion_reason"]) == {
        "non_primary_tumor",
        "subtype_outside_four_class_question",
    }
    paired_patient = assigned.loc[assigned["patient_id"] == "TCGA-AA-PAIR"]
    assert paired_patient["cohort"].nunique() == 2
    assert set(paired_patient["cohort"]) == {TRAIN, "excluded"} or set(paired_patient["cohort"]) == {
        TEST,
        "excluded",
    }


def test_each_subtype_contributes_to_both_cohorts():
    assigned = assign_cohorts(
        _samples(),
        analysis_raw_labels={"LumA", "LumB", "Her2", "Basal"},
        include_tissue_type="tumor",
        seed=20261201,
        test_fraction=0.20,
    )
    included = assigned.loc[assigned["inclusion_status"] == "included"]
    for label, group in included.groupby("pam50_label_raw"):
        n_patients = group["patient_id"].nunique()
        n_test = group.loc[group["cohort"] == TEST, "patient_id"].nunique()
        assert n_test == n_test_for(n_patients, 0.20), label


def test_same_seed_is_deterministic():
    kwargs = dict(
        analysis_raw_labels={"LumA", "LumB", "Her2", "Basal"},
        include_tissue_type="tumor",
        seed=20261201,
        test_fraction=0.20,
    )
    first = assign_cohorts(_samples(), **kwargs)
    second = assign_cohorts(_samples(), **kwargs)
    pd.testing.assert_frame_equal(first, second)
