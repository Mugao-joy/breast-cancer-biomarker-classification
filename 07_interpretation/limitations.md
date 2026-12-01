# Limitations

These limits apply to every result in the project. They are properties of the data and the labels, not problems that a different classifier would remove.

1. The subtype labels were assigned by PAM50, a nearest-centroid expression classifier. Eleven of the thirteen predefined genes are PAM50 genes. Classifying the labels from those genes partly reconstructs the labelling rule. The 50-gene PAM50 model is the most direct version of that reconstruction. It is not independent clinical validation.

2. Genes outside PAM50 can still be correlated with the PAM50 expression programme. The 50-gene non-PAM50 model reached a held-out macro F1 of 0.786, compared with 0.882 for the PAM50 genes and 0.154 for a majority classifier. The remaining performance is real in this cohort and is still not evidence of an independent assay.

3. The published matrix was gene-median-centred using all 547 samples, including the held-out tumors and the excluded normal and metastatic samples. The pre-centred intensities are not in this repository. A second centering step would not undo that. The leakage is small relative to the subtype differences, and it cannot be removed here.

4. The held-out partition is a 20% patient-level split of the same TCGA publication cohort. It is not an external dataset. No METABRIC or other cohort was analyzed.

5. The files contain no immunohistochemistry, FISH, ERBB2 copy number, stage, or treatment. PAM50 HER2-enriched is not HER2-positive disease, and Basal-like is not triple-negative disease.

6. Normal-like primary tumors, adjacent-normal samples, and the three metastases were excluded from the classifier. The results do not describe those groups.

7. Plate is associated with the subtype counts. It was not included in the limma model because the plate-by-subtype table is sparse. The PCA plot does not show plate as the main axis. A residual plate effect is still possible.

8. Genome-wide FDR values are discovery results. They were not used to choose the predictive panel, and they were not cross-validated. With 411 samples, thousands of genes are significant. Significance is not a reason to put a gene in a small panel.

9. Logistic coefficients, permutation importance, and SHAP values are conditional associations in a fitted model. They are not causes of a subtype.

10. The 0.01 margin used to prefer a simpler model or a smaller ANOVA panel was set before looking at the scores. It is not an equivalence or non-inferiority margin. The predefined 10-gene and 13-gene panels are close. That is a description, not a formal equivalence claim.

11. The data-driven selector was a univariate ANOVA F test. Another selector could choose different genes. The comparison says that this selector, inside the training folds, did not beat the predefined biological panel at small sizes.

12. The random forest had a slightly higher discovery macro F1 than L2 logistic regression and was not selected because the difference was below 0.01. It was deliberately not scored on the held-out set.

13. Class sizes are unequal. HER2-enriched has 46 discovery and 12 held-out tumors. Per-class held-out estimates for that class are noisy.

14. No multiple-testing correction was applied across the several models and panel sizes. The held-out evaluation was protected by being run once against a saved specification, not by a family-wise error rate.
