# Dataset audit

This note records what the two raw files contain. The audit does not normalize expression, test subtype differences, or train a model. Those steps are in the later folders. The raw files were not modified, and their MD5 checksums match the published GDC manifest.

Python and base R produced the same sample counts, missing-value count, inclusion decisions, and PAM50 gene-presence count.

## Dataset identity

| Item | Finding |
|---|---|
| Dataset | TCGA-BRCA 547-sample expression matrix and PAM50/SigClust calls from the 2012 TCGA breast cancer publication |
| Publication | The Cancer Genome Atlas Network. Comprehensive molecular portraits of human breast tumours. *Nature*. 2012;490:61–70. doi:10.1038/nature11412 |
| Distribution page | [NCI GDC publication page for BRCA 2012](https://gdc.cancer.gov/about-data/publications/brca_2012) |
| Accession used here | No separate GEO or ArrayExpress accession is stored in the files. The files are the publication matrices named on the GDC page. |
| Local expression checksum | MD5 `07bb1fcbf92ce9e4468d0e3c0117f2c0`, 78,821,903 bytes. Matches the GDC open-access manifest. |
| Local subtype checksum | MD5 `8c76a476c5b6f4f8deec017c876db156`, 24,782 bytes. Matches the GDC open-access manifest. |
| Second cohort in this repository | None. METABRIC or another external cohort was not downloaded. |

The GDC page describes `BRCA.exp.547.med.txt` as the full expression set of 522 primary tumors, 3 metastatic tumors, and 22 tumor-adjacent normal samples, median-centered by gene. The local file has that exact composition.

## Measurement technology and scale

This is Agilent custom 244K microarray gene-level expression, not RNA-seq. The Nature supplementary methods state that Agilent arrays were processed to gene-level data and that the 522 tumors, 3 metastases, and 22 tumor-adjacent normals were combined and gene-median-centered. The same supplement states that samples were subtyped with the 50-gene PAM50 predictor and that the PAM50 calls were used for the publication's analyses.

The matrix itself supports that description:

- 17,814 genes by 547 samples.
- Every gene has a median of exactly 0 across samples. The maximum absolute gene median is 0.
- Values are continuous, from −11.841 to 14.0395. The overall median is 0, the mean is 0.0305, and the quartiles are −0.3655 and 0.3825.
- 4,861,753 values are negative and 19,174 are exact zeros.
- There are no infinite values.

A negative value here means "below the gene's median in this cohort," not a negative count. The scale is the published centered expression measure. It is not a raw count, TPM, or FPKM matrix. DESeq2 and edgeR are for count data and are not appropriate for this file. A later differential-expression analysis can use limma, which is designed for microarray expression on a continuous scale. The matrix has already been centered once, using all 547 samples. Centering it again on the full cohort would repeat that adjustment and would also use the future held-out samples.

## Expression matrix

File: `02_data/BRCA.exp.547.med.txt`

| Property | Result |
|---|---|
| Format | Tab-separated text |
| Orientation | Genes in rows, samples in columns |
| Row identifier | `NAME`, a gene symbol |
| Dimensions | 17,814 genes × 547 samples |
| Duplicate gene symbols | 0 |
| Duplicate sample columns | 0 |
| Missing cells | 1,570 (498 genes and 290 samples have at least one missing value) |
| Largest gene gap | `LCE1B`, missing in 18 samples |
| Largest sample gap | `TCGA-BH-A0HU-01A-11R-A034-07`, missing 57 of 17,814 genes (0.32%) |

The identifiers are gene symbols, not Ensembl, Entrez, or probe IDs. Their classes are:

| Symbol class | Genes |
|---|---:|
| Uppercase gene-symbol-like | 16,447 |
| Open-reading-frame symbols | 1,026 |
| `LOC` followed by digits | 254 |
| Other legacy identifiers | 87 |

The 87 other identifiers include clone-like names such as `RP11-217H1.1`, predicted identifiers such as `hCG_1990170`, and mixed-case names such as `Rgr`. No identifier conversion was performed. Ambiguous legacy names remain recorded in `02_data/tables/audit/other_gene_identifiers.csv`.

## Subtype and sample file

File: `02_data/BRCA.547.PAM50.SigClust.Subtypes.txt`

547 rows, one per sample, and 4 columns. There are no duplicate sample IDs and no missing labels.

| Column in the file | Meaning used in this project |
|---|---|
| `Sample` | TCGA aliquot barcode |
| `Type` | Tissue type written by the publication: `tumor`, `tumor-adjacent normal`, or `metastatic` |
| `Siglust` | Integer SigClust class. The header spelling is `Siglust`; the publication name is SigClust. |
| `PAM50` | PAM50 class as published: `LumA`, `LumB`, `Her2`, `Basal`, or `Normal` |

The standardized names used from here on are Luminal A, Luminal B, HER2-enriched, Basal-like, and Normal-like. `Her2` in this file is the PAM50 HER2-enriched molecular class. These two files do not contain HER2 immunohistochemistry, HER2 FISH, or ERBB2 copy number. They also do not contain estrogen-receptor or progesterone-receptor assay results, and they do not contain a triple-negative label. Basal-like is therefore not a triple-negative label in this project.

PAM50 assignment, as described by the 2012 paper and by Parker et al. (J Clin Oncol. 2009; doi:10.1200/JCO.2008.18.1370), is a nearest-centroid classifier trained on expression of 50 genes. The publication used those PAM50 calls as its subtype classification. The labels are expression-derived labels, not an independent clinical assay.

### Tissue type and barcode code

Every barcode has the seven TCGA fields. The sample-type code agrees with the tissue column in all 547 rows:

| Tissue column | Barcode code | TCGA meaning | Samples |
|---|---|---|---:|
| tumor | 01 | Primary solid tumor | 522 |
| tumor-adjacent normal | 11 | Solid tissue normal | 22 |
| metastatic | 06 | Metastatic | 3 |

Every sample has analyte code `R` (RNA) and center code `07`. There is no separate batch, clinical, or receptor-status file.

### Class distribution

| PAM50 label | Primary tumor | Tumor-adjacent normal | Metastatic | Total |
|---|---:|---:|---:|---:|
| Luminal A | 231 | 0 | 1 | 232 |
| Luminal B | 127 | 0 | 2 | 129 |
| Basal-like | 98 | 0 | 0 | 98 |
| HER2-enriched | 58 | 0 | 0 | 58 |
| Normal-like | 8 | 22 | 0 | 30 |

The eight primary tumors labeled Normal-like match the publication's statement that only eight tumors were normal-like. The same PAM50 word, `Normal`, is also used for all 22 adjacent-normal samples. Those 22 samples are adjacent tissue, not a fifth malignant subtype.

SigClust has 14 integer values, from −13 through 0. Several values are enriched for one PAM50 class, and several luminal values contain both Luminal A and Luminal B. The cross-tabulation is in `02_data/tables/audit/sigclust_by_subtype.csv`. SigClust is retained as published metadata. It is not the classification target.

## Sample and patient alignment

All 547 expression columns match all 547 subtype rows. No sample is present in only one file.

The patient identifier is the first three barcode fields, `TCGA-TSS-participant`.

| Patient structure | Count |
|---|---:|
| Unique patients | 522 |
| Patients with one sample | 497 |
| Patients with exactly two samples | 25 |
| Patients with more than two samples | 0 |

The 25 paired patients are:

- 22 patients with a primary tumor and a tumor-adjacent normal sample.
- 3 patients with a primary tumor and a metastatic sample.

For each metastatic pair, the primary and the metastasis carry the same PAM50 label: Luminal A for `TCGA-E2-A15E`, and Luminal B for `TCGA-E2-A15A` and `TCGA-E2-A15K`. No patient has two included primary tumors. There is no second dataset, so there is no cross-dataset patient overlap to check.

## Candidate genes and PAM50 overlap

All 13 predefined candidate symbols are present under those exact names.

| Gene | Category | In the expression matrix | In the PAM50 reference |
|---|---|---|---|
| ESR1 | Estrogen signalling | Yes | Yes |
| PGR | Progesterone signalling | Yes | Yes |
| ERBB2 | HER2 signalling | Yes | Yes |
| GRB7 | HER2 signalling | Yes | Yes |
| MKI67 | Proliferation | Yes | Yes |
| CCNB1 | Proliferation | Yes | Yes |
| AURKA | Proliferation | Yes | No |
| FOXA1 | Luminal differentiation | Yes | Yes |
| GATA3 | Luminal differentiation | Yes | No |
| KRT5 | Basal characteristics | Yes | Yes |
| KRT14 | Basal characteristics | Yes | Yes |
| KRT17 | Basal characteristics | Yes | Yes |
| EGFR | Basal characteristics | Yes | Yes |

The PAM50 reference used for this check is the 50-row UNC annotation at <https://genome-publications.bioinf.unc.edu/PAM50/PAM50_R/pam50_annotation.txt>. All 50 genes are represented in the matrix. Two historical assay identifiers are not themselves column names: `CDCA1` is present as `NUF2`, and `KNTC2` is present as `NDC80`. `ORC6L` is present under that symbol.

This overlap is the central circularity risk. PAM50 labels were assigned from expression, and 11 of the 13 biological candidates are members of the gene set that defines those labels. A model that uses those genes to recover PAM50 labels can reproduce the existing classifier. AURKA and GATA3 are the two predefined candidates outside that gene set. The comparison of panels that include PAM50 genes with panels that exclude them is in `06_machine_learning/model_comparison.md`. The audit itself does not rank genes.

## Batch information

No batch manifest was supplied. The barcode plate field is the only technical grouping available. There are 12 plates, with 2 to 90 samples each (`A040` has 2; `A034` has 90). Every sample shares center code `07`, so submitting center cannot explain differences within this file. Plate was not used to assign the held-out split. On the discovery cohort, plate is associated with the subtype counts, but it is not the axis of the expression PCA. That check is in `03_exploration/exploration_findings.md`. Plate was left out of the limma model because the plate-by-subtype table is sparse.

## Descriptive quality flags

Two screening rules were applied to describe the matrix. They did not remove any sample.

- A sample is flagged for missingness when more than 1% of its genes are missing. No sample meets that rule. The largest gap is 0.32%.
- A sample is flagged when its median expression is more than three median absolute deviations from the median of all sample medians. The center is 0 and the MAD is 0.025875, so the cutoff is about 0.078. Fifteen samples fall just outside it, with sample medians between about −0.097 and 0.086.

These 15 shifts are small on a scale whose values run from −12 to 14. They are listed in `02_data/tables/audit/sample_qc.csv`. Fourteen are primary tumors and one is adjacent normal. One flagged primary tumor, `TCGA-A8-A094-01A-11R-A00Z-07`, is in the held-out cohort. The flag did not move it there: the split does not use expression values.

The missingness and median rules were estimated on all 547 samples for this description. If a later phase uses a QC exclusion rule, that rule has to be fit on the discovery samples only.

## Inclusion, exclusion, and the held-out cohort

Nothing was deleted from the raw files. The analysis cohort is a column in `02_data/tables/audit/sample_inventory.csv`.

A sample is included when its tissue type is `tumor` and its raw PAM50 label is `LumA`, `LumB`, `Her2`, or `Basal`. Every other sample remains in the inventory with an explicit reason.

| Decision | Samples | Reason |
|---|---:|---|
| Included primary tumors | 514 | Luminal A 231, Luminal B 127, Basal-like 98, HER2-enriched 58 |
| Excluded | 22 | Tumor-adjacent normal tissue |
| Excluded | 3 | Metastatic samples |
| Excluded | 8 | Primary tumors with PAM50 Normal-like |
| Total | 547 | |

The included samples were split by patient and by PAM50 label. Within each label, patients are ranked by SHA-256 of `20261201|raw label|patient id`. The lowest ranks, using round-half-up of 20% and keeping at least one patient on each side, form the held-out set. The seed and fraction are in `02_data/config/analysis.yaml`. The implementation is `02_data/brca_audit/cohort.py`.

| PAM50 label | Discovery | Held-out | Included |
|---|---:|---:|---:|
| Luminal A | 185 | 46 | 231 |
| Luminal B | 102 | 25 | 127 |
| Basal-like | 78 | 20 | 98 |
| HER2-enriched | 46 | 12 | 58 |
| Total | 411 | 103 | 514 |

No patient has an included sample in both discovery and held-out data. There were no within-patient subtype conflicts among included samples. Four held-out patients also have an excluded adjacent-normal sample: `TCGA-A7-A13F`, `TCGA-BH-A0BJ`, `TCGA-BH-A0BS`, and `TCGA-BH-A18U`. Those normal profiles must not be added to the discovery set later.

This split is an internal holdout of one publication cohort. It is not external validation.

## Leakage and circularity

1. The published gene medians were subtracted using all 547 samples, including samples now assigned to the held-out set and samples excluded as normal or metastatic. That dependence is already in the released file. The pre-centered matrix is not in the repository, so it cannot be recalculated from training samples only.
2. The subtype labels come from PAM50, and all 50 PAM50 genes are in the expression matrix.
3. Eleven predefined candidate genes belong to PAM50. Two do not: AURKA and GATA3.
4. The held-out 103 samples are assigned and are not to be used for gene selection, QC exclusion rules, or model choice.
5. Global descriptive statistics in this audit used the whole matrix. They did not rank genes by subtype.
6. The inventory stores identifiers and labels. It does not store expression values, and no model-feature file was created.
7. No receptor-status proxy was created.

## Suitability for the research question

The files can support the research question inside this cohort: whether a small, biologically chosen gene panel separates Luminal A, Luminal B, HER2-enriched, and Basal-like PAM50 classes. The sample alignment is exact, the four classes are present, and the candidate genes are measurable.

The files cannot support these stronger claims:

- clinical validation or diagnostic performance
- validation in an independent study
- a claim that the result is independent of the PAM50 gene set
- a comparison with HER2-positive or triple-negative receptor status
- a count-based RNA-seq analysis

Luminal A is the largest included class (231) and HER2-enriched is the smallest (58). Accuracy alone would be a poor summary of a later model.

## Figures and tables

Python figures, in `02_data/figures/audit/`:

- `expression_value_distribution.png` — a seeded sample of 100,000 measured values. The mass is around zero and both tails are populated.
- `gene_median_distribution.png` — all 17,814 gene medians lie on zero.
- `sample_median_distribution.png` — sample medians cluster near zero but are not all exactly zero, which is what gene-wise rather than sample-wise centering looks like.
- `missingness_by_sample.png` — missingness is sparse.
- `subtype_sample_counts.png` — the four tumor classes and the mixed Normal-like group.

R wrote a second set under `02_data/figures/audit_r/` and `02_data/tables/audit_r/`. The R script checks inclusion status against the Python inventory. The check reported agreement for every sample.

The authoritative discovery and held-out assignment is the Python file `02_data/tables/audit/sample_inventory.csv`. Identifier columns such as `sample_type_code` should be read as text so that `01` and `06` keep their leading zeros.

## How to reproduce

From the repository root, after `uv sync --group dev`:

```bash
uv run python 02_data/run_dataset_audit.py
Rscript 02_data/data_audit.R
```

The R audit uses base R. It does not install packages. The discovery and held-out assignment it checks is `02_data/tables/audit/sample_inventory.csv`.
