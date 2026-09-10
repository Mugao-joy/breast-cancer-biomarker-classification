# Dataset Summary

## Research Question

> **Can a small panel of biologically meaningful gene-expression biomarkers distinguish molecular subtypes of breast cancer?**

We are using the **TCGA-BRCA** dataset to investigate this question. The goal is not to build a clinical-grade diagnostic or use AI for its own sake. Statistical and machine-learning methods will be used only if they help answer the biological question.

---

## What We Found

We are working with two files:

* `BRCA.547.PAM50.SigClust.Subtypes.txt` — sample metadata and PAM50 subtype labels
* `BRCA.exp.547.med.txt` — gene-expression matrix

### Sample metadata

The subtype file contains **547 samples**:

* 522 tumor
* 22 tumor-adjacent normal
* 3 metastatic

There are five PAM50 labels:

| Subtype | Samples |
| ------- | ------: |
| LumA    |     232 |
| LumB    |     129 |
| Basal   |      98 |
| Her2    |      58 |
| Normal  |      30 |

The `Normal` label requires caution: 22 of these samples are tumor-adjacent normal tissue, while 8 are primary tumors that were still assigned the PAM50 `Normal` label. Therefore, we will **not automatically treat `Normal` as a healthy control group**.

### Gene expression

The expression matrix contains:

* **17,814 genes**
* **547 samples**
* genes as rows and samples as columns
* HGNC gene symbols as identifiers
* no duplicate genes
* sparse missing values (~0.016% of all measurements)

The values are continuous and include negative values, with a median around zero. The dataset is described as **median-centered**, rather than containing raw sequencing counts. The exact preprocessing and normalization will be verified from the original dataset documentation before analysis.

---

## Current Dataset Plan

For the primary classification analysis, we expect to focus on the four major breast cancer molecular subtypes:

* Luminal A
* Luminal B
* HER2
* Basal

The tumor-adjacent normal samples and the samples labelled PAM50 `Normal` will not be treated as a fifth cancer subtype.

The 3 metastatic samples will be inspected before making a final inclusion/exclusion decision.

---

## Important Gaps

Before analysing the data, we still need to establish:

1. Exactly how the PAM50 labels were generated.
2. Exactly how the expression data were processed and normalized.
3. Whether all sample identifiers match correctly between the two files.
4. How the three metastatic samples should be handled.
5. Which genes qualify as **biologically meaningful biomarkers** for our study.

The final point is particularly important. We do not want to simply search thousands of genes and select whichever ones produce the best classification performance.

---

## How We Will Navigate the Gaps

Our workflow will be:

**Biological reasoning**
→ identify a small candidate biomarker panel

**Dataset verification**
→ confirm sample types, labels and preprocessing

**Data preparation**
→ clean and structure the selected data without altering the raw files

**Exploratory analysis**
→ investigate whether candidate biomarkers show subtype-related patterns

**Statistical analysis**
→ determine whether the observed differences are meaningful

**Classification**
→ test whether a small biomarker panel can distinguish subtypes

**Machine learning**
→ compare simple models and determine whether additional complexity actually improves classification

**Biological interpretation**
→ connect findings back to known breast cancer biology

**Validation and limitations**
→ assess generalisability and clearly distinguish dataset-level findings from clinical conclusions

An independent dataset such as METABRIC may later be considered for external validation.

---

## Guiding Principle

> **The biology drives the analysis; the technology supports the question.**

We will use AI and machine learning where they provide useful analytical value, rather than treating AI as the objective of the project.
