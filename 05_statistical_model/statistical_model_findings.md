# Statistical model findings

## Question for this phase

On the predefined 13 genes, is a simple statistical classifier already able to recover the four PAM50 labels in the discovery cohort, and do proliferation genes separate Luminal A from Luminal B better than the hormone and lineage genes?

The held-out cohort was not used.

## Methods

All models use the same five discovery folds. The folds are stratified by subtype, shuffled, and seeded with `20261201`. They are saved in `results/discovery_folds.csv`. R uses those exact fold assignments.

Python models, in `baseline_models.py`:

- a majority-class dummy, which always predicts Luminal A
- a stratified dummy, which predicts at the observed class frequencies
- multinomial logistic regression with no penalty, after standardizing genes inside each training fold
- L2-penalized multinomial logistic regression with `C = 1` and class weights inversely related to class frequency
- linear discriminant analysis on the same standardized genes

R fits one weighted multinomial logistic regression with `nnet::multinom` on the same folds. Weights are inverse class frequencies, scaled to a mean of 1. R does not standardize the genes. The two logistic models are therefore related but not identical.

The reported interval is a t interval across the five fold scores, using the five-fold critical value 2.776. It describes fold-to-fold variation. It is not a confidence interval for a new patient.

The Luminal A versus Luminal B comparison restricts the discovery samples to those two classes and uses binary macro F1. Three gene sets are compared with the same L2 logistic model: MKI67, CCNB1, and AURKA; ESR1, PGR, FOXA1, and GATA3; and all 13 genes.

Run the Python baselines first, then the R model:

```powershell
uv run python 05_statistical_model/baseline_models.py
& "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" 05_statistical_model/logistic_regression.R
```

## Four-class discovery results

| Model | Macro F1 mean | Fold SD | Fold interval | Balanced accuracy |
| --- | ---: | ---: | --- | ---: |
| Majority dummy | 0.155 | 0.001 | 0.154 to 0.156 | 0.250 |
| Stratified dummy | 0.259 | 0.020 | 0.235 to 0.284 | 0.258 |
| LDA | 0.853 | 0.029 | 0.817 to 0.889 | 0.853 |
| Unpenalized logistic | 0.865 | 0.044 | 0.810 to 0.919 | 0.875 |
| L2 logistic | 0.883 | 0.021 | 0.857 to 0.910 | 0.892 |

Pooled out-of-fold L2 logistic performance, which is one prediction per discovery tumor, is accuracy 0.895 and the per-class F1 values are Luminal A 0.925, Luminal B 0.829, HER2-enriched 0.812, and Basal-like 0.968. The out-of-fold counts are:

| Actual \ predicted | Luminal A | Luminal B | HER2-enriched | Basal-like |
| --- | ---: | ---: | ---: | ---: |
| Luminal A | 166 | 17 | 2 | 0 |
| Luminal B | 8 | 87 | 7 | 0 |
| HER2-enriched | 0 | 4 | 39 | 3 |
| Basal-like | 0 | 0 | 2 | 76 |

Luminal A and Luminal B are the main confusion. Basal-like tumors are rarely confused with either luminal class. HER2-enriched tumors are sometimes called Luminal B or Basal-like, but not Luminal A in this out-of-fold table.

The R multinomial model has out-of-fold accuracy 0.883 and macro F1 0.863. Its recalls are Luminal A 0.897, Luminal B 0.824, HER2-enriched 0.804, and Basal-like 0.974. The same tumors are difficult in both languages: Luminal A versus Luminal B, and a smaller HER2-enriched boundary. The Python L2 model is a little higher, which is expected because it standardizes predictors and uses a penalty. The agreement is about the biology of the errors, not about the third decimal place.

## Luminal A versus Luminal B

| Gene set | Macro F1 mean | Balanced accuracy | Accuracy |
| --- | ---: | ---: | ---: |
| Proliferation: MKI67, CCNB1, AURKA | 0.830 | 0.841 | 0.840 |
| Hormone and lineage: ESR1, PGR, FOXA1, GATA3 | 0.606 | 0.612 | 0.627 |
| All 13 predefined genes | 0.914 | 0.923 | 0.920 |

The proliferation set carries most of the separation between these two luminal classes. The hormone and lineage set is weaker, which matches the limma result that ESR1 and FOXA1 do not differ between them. Adding the other predefined genes improves the binary result further. This was estimated inside discovery cross-validation. It is not a held-out result.

## Coefficients

The L2 coefficients are for genes that were standardized on the whole discovery cohort for this one explanatory fit. Cross-validated predictions above did the standardization inside each training fold. A coefficient is the conditional log-odds association after the other twelve genes are in the model. It is not the marginal mean difference from limma, and it is not a causal effect.

The directions that agree with the marginal biology are a negative ESR1 and FOXA1 coefficient for Basal-like, a positive KRT5 coefficient for Basal-like, a positive ERBB2 and GRB7 coefficient for HER2-enriched, and a negative MKI67 coefficient for Luminal A. Some coefficients do not match the boxplots. FOXA1 has a large positive HER2-enriched coefficient even though the HER2-enriched boxplot is not high. That happens because the coefficient is adjusted for ESR1 and the basal genes. Conditional coefficients should not be read as "this subtype expresses the gene."

## Assumptions and limitations

Logistic regression assumes a linear log-odds in the standardized genes and no perfect separation. The classes are separable enough that the unpenalized model is less stable across folds than the L2 model (fold SD 0.044 versus 0.021). LDA additionally assumes a shared covariance. Both are reasonable baselines. Neither corrects the PAM50 circularity: eleven of the genes helped define the labels. A macro F1 near 0.88 means the 13-gene panel restates the PAM50 classes well inside this cohort. It does not mean the panel has been validated as a new clinical assay.

Class imbalance is handled with class weights and with macro F1. The majority dummy scores 0.155 macro F1 because it never predicts the three smaller classes.

## How this informs the next phase

A penalized linear model is already a strong baseline. A more flexible model has to beat this discovery macro F1 by a prespecified margin of 0.01 before it replaces the L2 logistic model. Panel-size comparisons should use the same folds and should keep feature selection inside the training fold. The held-out cohort stays unused until that selection is saved.
