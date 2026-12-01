# Breast cancer molecular-subtype biomarkers

Can a small set of biologically meaningful gene-expression biomarkers distinguish Luminal A, Luminal B, HER2-enriched, and Basal-like breast cancer?

Intrinsic subtypes of breast cancer were described from expression arrays and later formalized by the PAM50 nearest-centroid classifier. This study asks whether a short list of genes from estrogen signalling, HER2 signalling, basal keratins, and proliferation carries that subtype signal, and whether a flexible classifier improves on penalized logistic regression. It is a study of subtype labels in one published cohort. It is not a detection system or a treatment model. PAM50 HER2-enriched is an expression class, not HER2 immunohistochemistry, and Basal-like is not a synonym for triple-negative breast cancer.

## Dataset

The two raw matrices in `02_data` are the TCGA Breast Invasive Carcinoma 2012 publication files:

https://gdc.cancer.gov/about-data/publications/brca_2012

The Cancer Genome Atlas Network. Comprehensive molecular portraits of human breast tumours. *Nature*. 2012;490:61–70. doi:10.1038/nature11412.

They are gene-level summaries from a custom Agilent 244K microarray, 17,814 genes by 547 samples, already median-centred by gene. They are not RNA-seq counts. Checksums are checked by `02_data/data_validation.py`. Do not edit the raw files. Provenance and the cohort rules are in `02_data/dataset_audit.md` and `02_data/data_dictionary.md`.

Of 547 samples, 514 primary tumors are in the four classes of interest. Adjacent-normal samples, metastases, and Normal-like primary tumors stay in the inventory and out of the classifier. A patient-level split, seed `20261201`, keeps 411 tumors for discovery and 103 for one internal held-out evaluation.

## Methods

1. Audit the matrices in Python and base R, and lock one patient-level split.
2. Impute missing values with discovery gene medians. Do not centre the matrix again.
3. Explore the discovery cohort and test the 13 predefined genes with limma.
4. Fit majority, discriminant, and logistic baselines, including one multinomial model in R, on the same folds.
5. Compare linear SVM, random forest, and gradient boosting with nested cross-validation. Select a more complex model only if discovery macro F1 rises by at least 0.01.
6. Compare predefined panels, ANOVA-selected panels, a panel outside PAM50, and the 50 PAM50 genes. Feature selection stays inside the training fold.
7. Score the saved specification once on the held-out tumors, then rank the 13 genes by permutation importance and SHAP.

Macro F1 is the selection metric. The held-out split is not an external cohort.

## Repository

| Path | Contents |
| --- | --- |
| `01_understanding/` | Research question and hypothesis |
| `02_data/` | Raw matrices, audit, split, preprocessing, shared code |
| `03_exploration/` | Discovery plots and findings |
| `04_biomarker_selection/` | Candidate list, limma tests, biomarker note |
| `05_statistical_model/` | Logistic and discriminant baselines |
| `06_machine_learning/` | Nested cross-validation, panel size, held-out scores |
| `07_interpretation/` | Importance, limitations, and the research report |

`02_data/brca_audit/` and `02_data/r_common.R` are shared because every stage must use the same split and the same metric definitions.

## Environment

The analyses were run with Python 3.12 and R 4.6.2. Python requires 3.11 or newer. R packages are recorded in `renv.lock` (ggplot2, pheatmap, limma, nnet). Install [uv](https://docs.astral.sh/uv/) and R, then from the repository root:

```bash
uv sync --group dev
Rscript -e "renv::restore()"
```

`.Rprofile` activates renv. On Windows, if `Rscript` is not on `PATH`, use the full path, for example `C:\Program Files\R\R-4.6.2\bin\Rscript.exe`. In PowerShell, `r` is not the R program. If the system R library is not writable, renv installs into `renv/library`, which is not committed.

## Reproduce

Run these commands from the repository root. `evaluate.py` is the first script that reads the held-out expression, and it does so only after `finalize_selection.py` has saved the discovery decision.

```bash
uv run python 02_data/run_dataset_audit.py
Rscript 02_data/data_audit.R
Rscript 02_data/preprocessing.R
uv run python 02_data/data_validation.py
Rscript 03_exploration/exploratory_analysis.R
Rscript 04_biomarker_selection/differential_expression.R
uv run python 05_statistical_model/baseline_models.py
Rscript 05_statistical_model/logistic_regression.R
uv run python 06_machine_learning/train.py
uv run python 06_machine_learning/panel_size_experiment.py
uv run python 06_machine_learning/finalize_selection.py
uv run python 06_machine_learning/evaluate.py
uv run python 07_interpretation/explainability.py
uv run pytest
```

## Findings

On the discovery folds, L2 logistic regression reaches mean macro F1 0.883 with the 13 predefined genes, 0.881 with 10 genes, and 0.822 with 5. The 50 PAM50 genes reach 0.921. Random forest reaches 0.891, which is below the 0.01 margin, so the logistic model is kept.

On the 103 held-out tumors the 13-gene model has macro F1 0.811. The PAM50 reference has 0.882. A 50-gene panel that excludes PAM50 genes has 0.786, against 0.154 for a majority classifier. Luminal A and Luminal B are the main confusion. Proliferation genes separate that pair more than ESR1, FOXA1, PGR, and GATA3.

The panel-size figure is [06_machine_learning/figures/panel_size_macro_f1.png](06_machine_learning/figures/panel_size_macro_f1.png). The discovery PCA is [03_exploration/figures/pca_by_subtype.png](03_exploration/figures/pca_by_subtype.png). The full write-up is [07_interpretation/final_research_report.md](07_interpretation/final_research_report.md).

## Limitations

Eleven of the thirteen candidate genes belong to PAM50, and the labels were assigned by PAM50. Genes outside that list can still follow the same expression programmes. The published matrix was median-centred using all 547 samples, including the held-out tumors, and that centering cannot be undone. The held-out split is the same study. No receptor status or treatment data are in these files. The full list is [07_interpretation/limitations.md](07_interpretation/limitations.md).

## References

- Perou CM, et al. Molecular portraits of human breast tumours. *Nature*. 2000;406:747–752. PMID 10963602.
- Sørlie T, et al. Gene expression patterns of breast carcinomas distinguish tumor subclasses with clinical implications. *Proc Natl Acad Sci USA*. 2001;98:10869–10874. doi:10.1073/pnas.191367098.
- Nielsen TO, et al. Immunohistochemical and clinical characterization of the basal-like subtype of invasive breast carcinoma. *Clin Cancer Res*. 2004;10:5367–5374. PMID 15328174.
- Parker JS, et al. Supervised risk predictor of breast cancer based on intrinsic subtypes. *J Clin Oncol*. 2009;27:1160–1167. doi:10.1200/JCO.2008.18.1370. PMID 19204204.
- The Cancer Genome Atlas Network. *Nature*. 2012;490:61–70. doi:10.1038/nature11412.
