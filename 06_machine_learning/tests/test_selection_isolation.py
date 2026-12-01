"""Feature selection must ignore rows that are outside the training fold."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from sklearn.feature_selection import SelectKBest, f_classif


def test_pipeline_scaler_ignores_rows_outside_the_training_slice():
    from sklearn.linear_model import LogisticRegression
    from sklearn.pipeline import Pipeline
    from sklearn.preprocessing import StandardScaler

    features = np.array([[0.0], [0.0], [100.0], [100.0]])
    labels = np.array(["Luminal A", "Luminal B", "Luminal A", "Luminal B"])
    pipeline = Pipeline(
        [
            ("scale", StandardScaler()),
            ("model", LogisticRegression(max_iter=200)),
        ]
    )
    pipeline.fit(features[:2], labels[:2])
    assert abs(pipeline.named_steps["scale"].mean_[0]) < 1e-8


def test_select_k_best_ignores_rows_outside_the_training_slice():
    generator = np.random.default_rng(20261201)
    features = generator.normal(size=(40, 6))
    labels = np.array(["Luminal A"] * 20 + ["Luminal B"] * 20)
    features[:20, 0] += 3
    first = SelectKBest(f_classif, k=1).fit(features[:30], labels[:30])
    altered = features.copy()
    altered[30:, 0] -= 100
    second = SelectKBest(f_classif, k=1).fit(altered[:30], labels[:30])
    assert np.array_equal(first.get_support(), second.get_support())


@pytest.mark.skipif(
    not Path("05_statistical_model/results/discovery_folds.csv").exists(),
    reason="discovery folds are written by baseline_models.py",
)
def test_discovery_folds_do_not_cross_the_heldout_patients():
    root_tables = pd.read_csv("02_data/processed/discovery_metadata.csv", dtype=str)
    heldout = pd.read_csv("02_data/processed/heldout_metadata.csv", dtype=str)
    folds = pd.read_csv("05_statistical_model/results/discovery_folds.csv", dtype=str)
    assert set(folds["sample_id"]) == set(root_tables["sample_id"])
    assert set(root_tables["patient_id"]).isdisjoint(set(heldout["patient_id"]))
    assert folds["fold"].nunique() == 5
