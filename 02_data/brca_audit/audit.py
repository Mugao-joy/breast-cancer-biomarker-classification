"""Audit of the TCGA-BRCA 547 expression and PAM50 files.

This module reads the raw files and writes tables and figures. It does not
normalize expression, test subtypes, select a final biomarker panel, or fit a
classifier.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from brca_audit.cohort import assign_cohorts
from brca_audit.config import (
    find_project_root,
    load_biomarkers,
    load_config,
    load_pam50_reference,
    load_subtype_map,
    parse_bool_column,
    resolve,
)

TCGA_SAMPLE_TYPE = {
    "01": "primary solid tumor",
    "06": "metastatic",
    "11": "solid tissue normal",
}


def file_md5(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def parse_tcga_barcode(barcode: str) -> dict:
    parts = str(barcode).split("-")
    if len(parts) != 7 or parts[0] != "TCGA":
        raise ValueError(f"unexpected TCGA barcode: {barcode}")
    sample_field, analyte_field = parts[3], parts[4]
    if len(sample_field) < 3 or not sample_field[:2].isdigit():
        raise ValueError(f"unexpected sample field in barcode: {barcode}")
    if len(analyte_field) < 3 or not analyte_field[:2].isdigit():
        raise ValueError(f"unexpected analyte field in barcode: {barcode}")
    sample_type_code = sample_field[:2]
    return {
        "sample_id": barcode,
        "patient_id": "-".join(parts[:3]),
        "sample_type_code": sample_type_code,
        "sample_type_name": TCGA_SAMPLE_TYPE.get(sample_type_code, "unlisted TCGA code"),
        "vial": sample_field[2:],
        "portion": analyte_field[:2],
        "analyte": analyte_field[2:],
        "plate": parts[5],
        "center_code": parts[6],
    }


def load_subtypes(path: Path) -> pd.DataFrame:
    table = pd.read_csv(path, sep="\t")
    expected = ["Sample", "Type", "Siglust", "PAM50"]
    if list(table.columns) != expected:
        raise ValueError(f"unexpected subtype columns: {list(table.columns)}")
    table = table.rename(
        columns={
            "Sample": "sample_id",
            "Type": "tissue_type",
            "Siglust": "sigclust_cluster",
            "PAM50": "pam50_label_raw",
        }
    )
    return table


def load_expression(path: Path) -> pd.DataFrame:
    expression = pd.read_csv(path, sep="\t", index_col=0)
    expression.index.name = "gene_symbol"
    if expression.index.duplicated().any():
        duplicates = expression.index[expression.index.duplicated()].unique().tolist()
        raise ValueError(f"duplicate gene symbols: {duplicates[:10]}")
    if expression.columns.duplicated().any():
        raise ValueError("expression file contains duplicate sample columns")
    return expression


def classify_gene_symbol(symbol: str) -> str:
    text = str(symbol)
    if text.startswith("LOC") and text[3:].isdigit():
        return "locus_symbol"
    if "orf" in text.lower():
        return "open_reading_frame_symbol"
    if text.isupper() and text.replace("-", "").isalnum():
        return "uppercase_symbol"
    return "other_symbol"


def robust_flags(values: np.ndarray, threshold: float) -> tuple[np.ndarray, float, float]:
    center = float(np.median(values))
    mad = float(np.median(np.abs(values - center)))
    if mad == 0:
        return np.zeros(len(values), dtype=bool), center, mad
    return np.abs(values - center) > threshold * mad, center, mad


def write_figures(
    figure_dir: Path,
    expression: np.ndarray,
    sample_medians: np.ndarray,
    gene_medians: np.ndarray,
    missing_fraction: np.ndarray,
    inventory: pd.DataFrame,
    sample_seed: int,
    sample_size: int,
) -> None:
    figure_dir.mkdir(parents=True, exist_ok=True)
    finite = expression[np.isfinite(expression)]
    generator = np.random.default_rng(sample_seed)
    draw_size = min(sample_size, finite.size)
    drawn = generator.choice(finite, size=draw_size, replace=False)

    figure, axis = plt.subplots(figsize=(8, 4.5))
    axis.hist(drawn, bins=80, color="#0072B2", edgecolor="none")
    axis.axvline(0, color="#333333", linewidth=1)
    axis.set_xlabel("Expression value (published median-centered units)")
    axis.set_ylabel("Count in random sample of measured values")
    axis.set_title("Distribution of gene-expression values")
    figure.tight_layout()
    figure.savefig(figure_dir / "expression_value_distribution.png", dpi=150)
    plt.close(figure)

    figure, axis = plt.subplots(figsize=(8, 4.5))
    axis.hist(gene_medians, bins=40, color="#009E73", edgecolor="none")
    axis.set_xlabel("Median expression of each gene across samples")
    axis.set_ylabel("Number of genes")
    axis.set_title("Check of gene-wise median centering")
    figure.tight_layout()
    figure.savefig(figure_dir / "gene_median_distribution.png", dpi=150)
    plt.close(figure)

    figure, axis = plt.subplots(figsize=(8, 4.5))
    axis.hist(sample_medians, bins=40, color="#E69F00", edgecolor="none")
    axis.set_xlabel("Median expression within each sample")
    axis.set_ylabel("Number of samples")
    axis.set_title("Sample-level expression location")
    figure.tight_layout()
    figure.savefig(figure_dir / "sample_median_distribution.png", dpi=150)
    plt.close(figure)

    figure, axis = plt.subplots(figsize=(8, 4.5))
    axis.hist(missing_fraction, bins=40, color="#D55E00", edgecolor="none")
    axis.set_xlabel("Fraction of genes missing in the sample")
    axis.set_ylabel("Number of samples")
    axis.set_title("Missing expression measurements by sample")
    figure.tight_layout()
    figure.savefig(figure_dir / "missingness_by_sample.png", dpi=150)
    plt.close(figure)

    counts = (
        inventory.groupby(["pam50_label_standard", "tissue_type"], observed=True)
        .size()
        .unstack(fill_value=0)
    )
    figure, axis = plt.subplots(figsize=(8, 4.5))
    counts.plot(kind="bar", stacked=True, ax=axis, colormap="viridis")
    axis.set_xlabel("PAM50 label")
    axis.set_ylabel("Number of samples")
    axis.set_title("Samples by PAM50 label and tissue type")
    axis.legend(title="Tissue type", frameon=False)
    figure.tight_layout()
    figure.savefig(figure_dir / "subtype_sample_counts.png", dpi=150)
    plt.close(figure)


def run_audit(project_root: Path | None = None) -> dict:
    config = load_config(project_root or find_project_root())
    root = config["_project_root"]
    expression_path = resolve(config, "expression_path")
    subtypes_path = resolve(config, "subtypes_path")
    table_dir = resolve(config, "python_tables_dir")
    figure_dir = resolve(config, "python_figures_dir")
    table_dir.mkdir(parents=True, exist_ok=True)

    expression_md5 = file_md5(expression_path)
    subtypes_md5 = file_md5(subtypes_path)
    subtype_map = load_subtype_map(config)
    biomarkers = load_biomarkers(config)
    pam50 = load_pam50_reference(config)
    subtypes = load_subtypes(subtypes_path)
    expression = load_expression(expression_path)

    barcodes = [parse_tcga_barcode(sample_id) for sample_id in subtypes["sample_id"]]
    barcode_table = pd.DataFrame(barcodes)
    inventory = subtypes.merge(barcode_table, on="sample_id", how="left", validate="one_to_one")
    label_lookup = subtype_map.set_index("raw_label")["standard_label"]
    inventory["pam50_label_standard"] = inventory["pam50_label_raw"].map(label_lookup)
    if inventory["pam50_label_standard"].isna().any():
        unknown = sorted(inventory.loc[inventory["pam50_label_standard"].isna(), "pam50_label_raw"].unique())
        raise ValueError(f"unmapped PAM50 labels: {unknown}")

    analysis_labels = set(
        subtype_map.loc[subtype_map["in_four_class_analysis"], "raw_label"]
    )
    inventory = assign_cohorts(
        inventory,
        analysis_raw_labels=analysis_labels,
        include_tissue_type=str(config["include_tissue_type"]),
        seed=int(config["cohort_seed"]),
        test_fraction=float(config["test_fraction"]),
    )

    expression_samples = set(expression.columns)
    subtype_samples = set(inventory["sample_id"])
    if expression_samples != subtype_samples:
        raise ValueError(
            "expression columns and subtype samples do not match: "
            f"{len(expression_samples - subtype_samples)} expression-only, "
            f"{len(subtype_samples - expression_samples)} subtype-only"
        )
    patient_counts = inventory.groupby("patient_id").size()
    multi_patients = set(patient_counts[patient_counts > 1].index)
    paired_notes = []
    for patient_id, group in inventory.groupby("patient_id"):
        if len(group) == 1:
            continue
        paired_notes.append(
            {
                "patient_id": patient_id,
                "n_samples": int(len(group)),
                "sample_ids": ";".join(group["sample_id"]),
                "tissue_types": ";".join(group["tissue_type"]),
                "pam50_labels": ";".join(group["pam50_label_raw"]),
                "cohorts": ";".join(group["cohort"]),
            }
        )
    paired = pd.DataFrame(paired_notes)
    inventory["patient_has_multiple_samples"] = inventory["patient_id"].isin(multi_patients)

    values = expression.to_numpy(dtype="float64")
    missing_by_sample = np.isnan(values).sum(axis=0)
    missing_by_gene = np.isnan(values).sum(axis=1)
    sample_medians = np.nanmedian(values, axis=0)
    gene_medians = np.nanmedian(values, axis=1)
    finite = values[np.isfinite(values)]
    median_flags, median_center, median_mad = robust_flags(
        sample_medians, float(config["sample_median_mad_threshold"])
    )
    missing_fraction = missing_by_sample / values.shape[0]
    missing_flags = missing_fraction > float(config["missing_fraction_flag"])

    sample_qc = pd.DataFrame(
        {
            "sample_id": expression.columns,
            "n_missing_genes": missing_by_sample.astype(int),
            "missing_fraction": missing_fraction,
            "sample_median": sample_medians,
            "flag_high_missingness": missing_flags,
            "flag_extreme_sample_median": median_flags,
        }
    )
    sample_qc["qc_flag"] = sample_qc["flag_high_missingness"] | sample_qc["flag_extreme_sample_median"]
    sample_qc = sample_qc.merge(
        inventory[
            [
                "sample_id",
                "patient_id",
                "tissue_type",
                "pam50_label_raw",
                "inclusion_status",
                "cohort",
            ]
        ],
        on="sample_id",
        how="left",
        validate="one_to_one",
    )

    gene_symbols = pd.Series(expression.index.astype(str), name="gene_symbol")
    symbol_class = gene_symbols.map(classify_gene_symbol)
    gene_classes = (
        symbol_class.value_counts()
        .rename_axis("symbol_class")
        .reset_index(name="n_genes")
    )
    other_genes = gene_symbols.loc[symbol_class.eq("other_symbol")]

    biomarker_report = biomarkers.copy()
    biomarker_report["present_in_expression"] = biomarker_report["gene_symbol"].isin(gene_symbols)
    pam50_symbols = set(pam50["gene_symbol"]).union(set(pam50["pcr_id"]))
    biomarker_report["present_in_pam50_reference"] = biomarker_report["gene_symbol"].isin(pam50_symbols)
    biomarker_report["expected_in_pam50"] = parse_bool_column(biomarker_report["expected_in_pam50"])
    biomarker_report["expected_matches_reference"] = (
        biomarker_report["expected_in_pam50"] == biomarker_report["present_in_pam50_reference"]
    )

    pam50_report = pam50.copy()
    pam50_report["gene_symbol_in_matrix"] = pam50_report["gene_symbol"].isin(gene_symbols)
    pam50_report["pcr_id_in_matrix"] = pam50_report["pcr_id"].isin(gene_symbols)
    pam50_report["either_identifier_in_matrix"] = (
        pam50_report["gene_symbol_in_matrix"] | pam50_report["pcr_id_in_matrix"]
    )

    gene_missing = pd.DataFrame(
        {"gene_symbol": expression.index, "n_missing_samples": missing_by_gene.astype(int)}
    )
    gene_missing = gene_missing.loc[gene_missing["n_missing_samples"] > 0].sort_values(
        ["n_missing_samples", "gene_symbol"], ascending=[False, True]
    )

    subtype_distribution = (
        inventory.groupby(
            ["pam50_label_raw", "pam50_label_standard", "tissue_type"], observed=True
        )
        .size()
        .reset_index(name="n_samples")
        .sort_values(["pam50_label_raw", "tissue_type"])
    )
    sigclust_distribution = (
        inventory.groupby(["sigclust_cluster", "pam50_label_raw"], observed=True)
        .size()
        .reset_index(name="n_samples")
        .sort_values(["sigclust_cluster", "pam50_label_raw"])
    )
    plate_counts = (
        inventory.groupby(["plate", "tissue_type"], observed=True)
        .size()
        .reset_index(name="n_samples")
        .sort_values(["n_samples", "plate"], ascending=[False, True])
    )
    inclusion_summary = (
        inventory.groupby(
            ["inclusion_status", "exclusion_reason", "cohort", "tissue_type", "pam50_label_raw"],
            observed=True,
        )
        .size()
        .reset_index(name="n_samples")
        .sort_values("n_samples", ascending=False)
    )

    tissue_code_agreement = (
        inventory.groupby(["tissue_type", "sample_type_code", "sample_type_name"], observed=True)
        .size()
        .reset_index(name="n_samples")
    )

    metrics = {
        "n_genes": int(expression.shape[0]),
        "n_expression_samples": int(expression.shape[1]),
        "n_subtype_rows": int(len(inventory)),
        "n_samples_in_both": int(len(expression_samples & subtype_samples)),
        "n_expression_only": int(len(expression_samples - subtype_samples)),
        "n_subtypes_only": int(len(subtype_samples - expression_samples)),
        "n_duplicate_gene_symbols": int(expression.index.duplicated().sum()),
        "n_duplicate_sample_rows": int(inventory["sample_id"].duplicated().sum()),
        "n_unique_patients": int(inventory["patient_id"].nunique()),
        "n_patients_with_multiple_samples": int(len(multi_patients)),
        "n_missing_values": int(np.isnan(values).sum()),
        "n_nonfinite_values": int((~np.isfinite(values) & ~np.isnan(values)).sum()),
        "n_zero_values": int(np.nansum(values == 0)),
        "n_negative_values": int(np.nansum(values < 0)),
        "expression_min": float(np.min(finite)),
        "expression_max": float(np.max(finite)),
        "expression_mean": float(np.mean(finite)),
        "expression_median": float(np.median(finite)),
        "expression_q25": float(np.quantile(finite, 0.25)),
        "expression_q75": float(np.quantile(finite, 0.75)),
        "n_genes_with_any_missing": int((missing_by_gene > 0).sum()),
        "n_samples_with_any_missing": int((missing_by_sample > 0).sum()),
        "fraction_genes_with_exact_zero_median": float(np.mean(gene_medians == 0)),
        "gene_median_of_gene_medians": float(np.median(gene_medians)),
        "max_abs_gene_median": float(np.max(np.abs(gene_medians))),
        "sample_median_of_sample_medians": float(median_center),
        "sample_median_mad": float(median_mad),
        "n_qc_flagged_samples": int(sample_qc["qc_flag"].sum()),
        "n_included": int((inventory["inclusion_status"] == "included").sum()),
        "n_excluded": int((inventory["inclusion_status"] == "excluded").sum()),
        "n_discovery_train": int((inventory["cohort"] == "discovery_train").sum()),
        "n_heldout_test": int((inventory["cohort"] == "heldout_test").sum()),
        "n_unassigned_conflict": int((inventory["cohort"] == "unassigned_conflict").sum()),
        "n_candidate_genes": int(len(biomarker_report)),
        "n_candidate_genes_present": int(biomarker_report["present_in_expression"].sum()),
        "n_candidate_genes_in_pam50": int(biomarker_report["present_in_pam50_reference"].sum()),
        "n_pam50_reference_genes": int(len(pam50_report)),
        "n_pam50_either_identifier_present": int(pam50_report["either_identifier_in_matrix"].sum()),
        "n_unique_plates": int(inventory["plate"].nunique()),
        "n_analyte_codes": int(inventory["analyte"].nunique()),
        "expression_md5": expression_md5,
        "subtypes_md5": subtypes_md5,
        "expression_md5_matches_gdc_manifest": expression_md5 == config["expression_md5"],
        "subtypes_md5_matches_gdc_manifest": subtypes_md5 == config["subtypes_md5"],
        "expression_bytes": expression_path.stat().st_size,
        "subtypes_bytes": subtypes_path.stat().st_size,
        "batch_metadata_file_present": False,
        "receptor_status_present": False,
        "external_validation_dataset_present": False,
        "cohort_seed": int(config["cohort_seed"]),
        "test_fraction": float(config["test_fraction"]),
    }

    inventory.sort_values("sample_id").to_csv(table_dir / "sample_inventory.csv", index=False)
    sample_qc.sort_values("sample_id").to_csv(table_dir / "sample_qc.csv", index=False)
    subtype_distribution.to_csv(table_dir / "subtype_distribution.csv", index=False)
    sigclust_distribution.to_csv(table_dir / "sigclust_by_subtype.csv", index=False)
    inclusion_summary.to_csv(table_dir / "inclusion_exclusion_summary.csv", index=False)
    gene_missing.to_csv(table_dir / "missing_values_by_gene.csv", index=False)
    sample_qc.loc[sample_qc["n_missing_genes"] > 0, ["sample_id", "n_missing_genes", "missing_fraction"]].sort_values(
        ["n_missing_genes", "sample_id"], ascending=[False, True]
    ).to_csv(table_dir / "missing_values_by_sample.csv", index=False)
    gene_classes.to_csv(table_dir / "gene_identifier_classes.csv", index=False)
    pd.DataFrame({"gene_symbol": other_genes}).to_csv(table_dir / "other_gene_identifiers.csv", index=False)
    biomarker_report.to_csv(table_dir / "candidate_gene_presence.csv", index=False)
    pam50_report.to_csv(table_dir / "pam50_gene_presence.csv", index=False)
    plate_counts.to_csv(table_dir / "plate_counts.csv", index=False)
    tissue_code_agreement.to_csv(table_dir / "tissue_type_barcode_agreement.csv", index=False)
    if paired.empty:
        paired = pd.DataFrame(
            columns=["patient_id", "n_samples", "sample_ids", "tissue_types", "pam50_labels", "cohorts"]
        )
    paired.sort_values("patient_id").to_csv(table_dir / "patients_with_multiple_samples.csv", index=False)
    pd.DataFrame({"item": list(metrics.keys()), "value": list(metrics.values())}).to_csv(
        table_dir / "dataset_summary.csv", index=False
    )

    write_figures(
        figure_dir,
        values,
        sample_medians,
        gene_medians,
        missing_fraction,
        inventory,
        int(config["distribution_sample_seed"]),
        int(config["distribution_sample_size"]),
    )
    print(json.dumps(metrics, indent=2))
    print(f"Wrote tables to {table_dir.relative_to(root)}")
    print(f"Wrote figures to {figure_dir.relative_to(root)}")
    return metrics


def main() -> None:
    run_audit(find_project_root())


if __name__ == "__main__":
    main()
