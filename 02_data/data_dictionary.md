# Data dictionary and preprocessing decisions

This note describes the files used by every later phase. The two raw matrices were not modified.

## Provenance

The expression and subtype files are the TCGA Breast Invasive Carcinoma 2012 publication matrices distributed by the Genomic Data Commons:

- page: https://gdc.cancer.gov/about-data/publications/brca_2012
- publication: The Cancer Genome Atlas Network. Comprehensive molecular portraits of human breast tumours. *Nature*. 2012;490:61–70. doi:10.1038/nature11412
- expression MD5 `07bb1fcbf92ce9e4468d0e3c0117f2c0`, 78,821,903 bytes
- subtype MD5 `8c76a476c5b6f4f8deec017c876db156`, 24,782 bytes

`02_data/data_validation.py` checks those checksums before trusting the processed files.

The measurements are gene-level summaries from a custom Agilent 244K microarray. They are not RNA-seq counts, TPM, or FPKM. In the published file every gene has a median of exactly 0 across all 547 samples, so the matrix is gene-median-centred. Values run from about −11.84 to 14.04. The original publication does not provide the pre-centred intensities in this repository, so the centering cannot be undone.

## What was excluded, and why

The classification question concerns four PAM50 classes in primary tumors: Luminal A, Luminal B, HER2-enriched, and Basal-like.

| Group | Samples | Decision |
| --- | ---: | --- |
| Primary tumor, one of the four classes | 514 | Included |
| Tumor-adjacent normal | 22 | Excluded from the classifier; kept in the inventory |
| Metastatic sample | 3 | Excluded; each has a matching primary tumor |
| Primary tumor labeled PAM50 Normal | 8 | Excluded because Normal-like is outside the four-class question |

PAM50 `Her2` is the intrinsic subtype. This file has no HER2 immunohistochemistry, FISH, or ERBB2 copy-number result. Basal-like is not the same thing as triple-negative breast cancer. Those clinical categories are not in these two files.

## Cohort split

Python owns the split in `02_data/brca_audit/cohort.py`. Patients are ranked by a SHA-256 digest of `20261201|raw PAM50 label|patient id`. Within each subtype, the lowest 20% of ranks, with ordinary half-up rounding, go to the held-out partition. A subtype is not allowed to put every patient on one side when it has at least two patients.

| Partition | Patients / samples | Luminal A | Luminal B | HER2-enriched | Basal-like |
| --- | ---: | ---: | ---: | ---: | ---: |
| Discovery | 411 | 185 | 102 | 46 | 78 |
| Held-out | 103 | 46 | 25 | 12 | 20 |

No included patient has two samples, so the patient rule and the sample rule coincide for the classifier. Four held-out patients also have an excluded adjacent-normal profile. Those normal profiles stay out of discovery. The held-out split is an internal partition of the same publication cohort. It is not an external validation dataset.

## Processed metadata columns

`sample_metadata.csv`, `discovery_metadata.csv`, and `heldout_metadata.csv` contain:

| Column | Meaning |
| --- | --- |
| `sample_id` | TCGA barcode. Read it as text. |
| `patient_id` | First three barcode fields. |
| `tissue_type` | `tumor`, `adjacent_normal`, or `metastatic`, derived from the sample-type code. |
| `sample_type_code` | TCGA code such as `01`, `06`, or `11`. Stored as text so the leading zero is kept. |
| `plate` | Plate field of the barcode. |
| `pam50_label_raw` | Label as published: `LumA`, `LumB`, `Her2`, `Basal`, or `Normal`. |
| `pam50_label_standard` | `Luminal A`, `Luminal B`, `HER2-enriched`, `Basal-like`, or `Normal-like`. |
| `sigclust_cluster` | Integer from the published SigClust column. It is not the classification target. |
| `inclusion_status` | `included` or `excluded`. |
| `exclusion_reason` | Blank for included samples. |
| `cohort` | `discovery_train`, `heldout_test`, or `excluded`. |

## Expression matrices

| File | Contents |
| --- | --- |
| `discovery_expression.tsv` | 17,814 genes by 411 discovery samples |
| `heldout_expression.tsv` | The same genes by 103 held-out samples |
| `discovery_candidates.tsv` | The 13 predefined genes, discovery samples |
| `heldout_candidates.tsv` | The same 13 genes, held-out samples |
| `discovery_imputation_medians.csv` | Gene median used to fill missing values |

Genes are rows and samples are columns. The unit is the published centered expression value. It is not a count and not a log2 fold change.

## Preprocessing decisions

1. Raw files were copied into the processed matrices. They were not edited.
2. No second centering was applied. After removing the 33 excluded samples, gene medians on the 514 included samples move away from zero (maximum absolute median 0.473). A new gene-wise constant, even if fit on discovery only, would not undo the fact that the original median used the held-out and excluded samples. It also would not change a mean contrast or an intercept model. Recentering was therefore not done.
3. Genes with more than 20% missing values in discovery would have been dropped. None met that rule, so all 17,814 genes remain.
4. Remaining missing values were replaced by the discovery gene median. That median was then applied to the held-out matrix. Discovery had 1,009 imputed values and the held-out matrix had 439. The other missing cells in the raw file were in the 33 excluded samples.
5. QC flags from the audit were recorded and were not used as exclusions. The flag threshold had been estimated on all 547 samples, so it is not a valid filter to apply after seeing the whole cohort.
6. Plate is stored for exploration. It is not a covariate in the primary differential-expression model because several plate-by-subtype cells are empty and one discovery plate has only two samples. The TCGA center code is `07` for every sample, so center cannot be studied inside this file.
7. The only random seed used for the split and later models is `20261201`, stored in `02_data/config/analysis.yaml`.

## Limitation that remains

Any model trained on this matrix can partly learn the original full-cohort centering and the PAM50 labelling programme. Those two limitations are scientific boundaries. They are not removed by the imputation step.
