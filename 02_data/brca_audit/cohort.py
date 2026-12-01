"""Cohort rules and the single authoritative discovery/held-out split.

The split is patient-level and stratified by the raw PAM50 label. Ranking uses
SHA-256 so the assignment does not depend on Python's random-number generator
and can be re-implemented in another language from this description:

1. Keep a sample only when tissue_type equals the configured primary-tumor
   value and the raw PAM50 label is marked for the four-class analysis.
2. Group included samples by patient. A patient with more than one included
   subtype is not assigned and is reported as a conflict.
3. Within each subtype, rank patients by SHA-256 of
   "{seed}|{raw_label}|{patient_id}" using the first 12 hexadecimal digits.
4. Assign the lowest n_test ranks to heldout_test. n_test is round-half-up of
   n_patients * test_fraction, then clamped so that a subtype with at least two
   patients contributes at least one patient to each side.
5. Every included sample from a patient receives that patient's cohort.
   Excluded samples stay in cohort "excluded" and are never used as features.
"""

from __future__ import annotations

import hashlib
import math

import pandas as pd

INCLUDED = "included"
EXCLUDED = "excluded"
TRAIN = "discovery_train"
TEST = "heldout_test"
CONFLICT = "unassigned_conflict"
REASON_NON_PRIMARY = "non_primary_tumor"
REASON_SUBTYPE = "subtype_outside_four_class_question"
REASON_CONFLICT = "conflicting_subtype_within_patient"


def assignment_rank(seed: int, raw_label: str, patient_id: str) -> int:
    payload = f"{seed}|{raw_label}|{patient_id}".encode("utf-8")
    return int(hashlib.sha256(payload).hexdigest()[:12], 16)


def n_test_for(n_patients: int, test_fraction: float) -> int:
    if n_patients <= 1:
        return 0
    n_test = int(math.floor(n_patients * test_fraction + 0.5))
    return min(max(n_test, 1), n_patients - 1)


def assign_cohorts(
    samples: pd.DataFrame,
    analysis_raw_labels: set[str],
    include_tissue_type: str,
    seed: int,
    test_fraction: float,
) -> pd.DataFrame:
    """Return a copy with inclusion_status, exclusion_reason, and cohort."""
    required = {"sample_id", "patient_id", "tissue_type", "pam50_label_raw"}
    missing = required - set(samples.columns)
    if missing:
        raise ValueError(f"sample table is missing columns: {sorted(missing)}")

    assigned = samples.copy()
    is_primary = assigned["tissue_type"].eq(include_tissue_type)
    in_analysis = assigned["pam50_label_raw"].isin(analysis_raw_labels)
    include = is_primary & in_analysis

    assigned["inclusion_status"] = EXCLUDED
    assigned["exclusion_reason"] = ""
    assigned["cohort"] = EXCLUDED
    assigned.loc[~is_primary, "exclusion_reason"] = REASON_NON_PRIMARY
    assigned.loc[is_primary & ~in_analysis, "exclusion_reason"] = REASON_SUBTYPE
    assigned.loc[include, "inclusion_status"] = INCLUDED
    assigned.loc[include, "exclusion_reason"] = ""
    assigned.loc[include, "cohort"] = "unassigned"

    included = assigned.loc[include]
    subtype_count = included.groupby("patient_id")["pam50_label_raw"].nunique()
    conflict_patients = set(subtype_count[subtype_count > 1].index)
    conflict_rows = include & assigned["patient_id"].isin(conflict_patients)
    assigned.loc[conflict_rows, "cohort"] = CONFLICT
    assigned.loc[conflict_rows, "exclusion_reason"] = REASON_CONFLICT

    assignable = included.loc[~included["patient_id"].isin(conflict_patients)]
    patient_label = (
        assignable.groupby("patient_id")["pam50_label_raw"].first().sort_index()
    )
    test_patients: set[str] = set()
    train_patients: set[str] = set()
    for raw_label, patient_ids in patient_label.groupby(patient_label):
        ordered = sorted(
            patient_ids.index,
            key=lambda patient_id: (
                assignment_rank(seed, str(raw_label), patient_id),
                patient_id,
            ),
        )
        n_test = n_test_for(len(ordered), test_fraction)
        test_patients.update(ordered[:n_test])
        train_patients.update(ordered[n_test:])

    if test_patients & train_patients:
        raise RuntimeError("a patient was assigned to both discovery and held-out cohorts")

    assigned.loc[
        include & assigned["patient_id"].isin(train_patients), "cohort"
    ] = TRAIN
    assigned.loc[include & assigned["patient_id"].isin(test_patients), "cohort"] = TEST
    return assigned
