# Interpretation findings

## Question for this phase

Which of the thirteen predefined genes actually change the L2 logistic model's discovery predictions, and do those rankings agree with the limma tests?

The explanation uses the model fitted on all 411 discovery tumors. The held-out tumors were not used to rank genes.

## Two different questions

limma asks whether the subtype means differ when each gene is examined on its own. Permutation importance asks how much discovery macro F1 falls when that gene is scrambled after the other twelve genes are already in the model. SHAP describes the same fitted linear model on the standardized genes. A gene can have a tiny p value and still add little once a correlated gene is present. Neither quantity is a causal effect.

## Agreement

FOXA1 and ESR1 lead both lists. FOXA1 has the largest limma F statistic, 808, and the largest permutation drop, 0.229 macro F1. ESR1 is second on both (F = 454; permutation drop 0.138). Mean absolute SHAP is highest for ESR1 (1.081) and then FOXA1 (0.711). GATA3 is third by limma F and by SHAP, and fifth by permutation. The luminal transcription factors and ESR1 dominate the fitted model, which matches the separation of Basal-like tumors from the other classes.

The proliferation genes sit in the middle of the permutation ranking: CCNB1 third (0.078), MKI67 seventh (0.043), and AURKA eighth (0.040). They are not the largest contributors to the four-class model because basal-like, HER2-enriched, and Luminal B tumors all have relatively high proliferation. Their specific value, shown in the statistical phase, is the Luminal A versus Luminal B contrast.

## Disagreement

ERBB2 has a highly significant four-group limma test (F = 96, FDR far below 0.05) and the smallest permutation importance (0.007, with a repeat SD of 0.008). GRB7, which is also high in HER2-enriched tumors, ranks sixth (0.047). Their discovery correlation is 0.816. Once GRB7 is in the model, scrambling ERBB2 removes little additional information. The boxplots still show that ERBB2 itself is high in HER2-enriched tumors. Low conditional importance does not mean the gene is biologically irrelevant.

The same pattern appears among the keratins. KRT5 and KRT17 correlate at 0.888, and KRT5 and KRT14 at 0.842. KRT14 has a higher permutation rank than KRT5 even though KRT5 has the clearer basal-like mean. EGFR has the fourth-largest limma F and only the eleventh permutation rank.

ESR1 and FOXA1 correlate at 0.752, and FOXA1 and GATA3 at 0.792. Their importances are all high rather than one replacing the others. Correlation reduces unique importance. It does not force one gene to zero when each still carries some distinct signal.

## Class-specific reading

The discovery coefficients, which are conditional log-odds on standardized genes, point in the same broad directions as the boxplots for the large contrasts: Basal-like has negative ESR1 and FOXA1 coefficients and a positive KRT5 coefficient; HER2-enriched has positive ERBB2 and GRB7 coefficients; Luminal A has a negative MKI67 coefficient. The HER2-enriched coefficient for FOXA1 is positive even though the HER2-enriched boxplot is not high. That coefficient is what remains after ESR1 and the basal genes are accounted for. It should not be quoted as the subtype's expression level.

## What the held-out errors add

On the 103 held-out tumors the 13-gene model confuses Luminal A and Luminal B more than any other pair, and it rarely confuses Basal-like tumors with luminal tumors. That is the same boundary the proliferation genes address. The held-out result was not used to drop or add a gene.

## Run

```powershell
uv run python 07_interpretation/explainability.py
```

The tables are `tables/permutation_importance.csv`, `tables/shap_mean_absolute.csv`, and `tables/limma_versus_predictive_importance.csv`. The figure is `figures/permutation_importance.pdf`.
