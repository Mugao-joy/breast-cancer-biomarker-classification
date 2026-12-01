# Model comparison

## Question for this phase

Does a more flexible classifier improve on the L2 logistic baseline, and how many genes are needed before a small panel stops gaining discovery macro F1?

Selection used only the discovery cohort. The held-out scores at the end of this note were calculated once, after the model and the panel sizes had been written to `results/final_specification.json`.

## Discovery model selection

The same five stratified folds were used for every model. Tuned models had an inner three-fold search. The selection metric was mean macro F1. A more complex model replaced a simpler one only when its mean was at least 0.01 higher. That margin is a parsimony rule, not a non-inferiority test.

| Model | Discovery macro F1 | Fold SD |
| --- | ---: | ---: |
| Majority dummy | 0.155 | 0.001 |
| LDA | 0.853 | 0.029 |
| Unpenalized logistic | 0.865 | 0.044 |
| Linear SVM | 0.876 | 0.026 |
| HistGradientBoosting | 0.880 | 0.044 |
| L2 logistic | 0.883 | 0.021 |
| Random forest | 0.891 | 0.031 |

The random forest is 0.008 above the L2 logistic model. That is below the 0.01 margin, so the selected model remains L2 logistic regression. Gradient boosting and the linear SVM did not exceed the logistic model. No deep-learning model was trained: the discovery cohort has 411 samples, and the linear baseline was already strong.

The random forest was not scored on the held-out cohort. Scoring an unselected model on the test set would have been a second chance to choose it.

## Panel size, discovery cross-validation

Every panel used L2 logistic regression with `C = 1`, so the comparison is about the genes rather than about a second tuning step. Data-driven genes were chosen by a one-way ANOVA F statistic inside each training fold.

| Panel | Genes | Discovery macro F1 | Fold SD |
| --- | ---: | ---: | ---: |
| Predefined biological panel | 3 | 0.749 | 0.060 |
| Predefined biological panel | 5 | 0.822 | 0.027 |
| Predefined biological panel | 10 | 0.881 | 0.035 |
| Predefined biological panel | 13 | 0.883 | 0.021 |
| GATA3 and AURKA only | 2 | 0.682 | 0.062 |
| ANOVA, all genes | 3 | 0.665 | 0.031 |
| ANOVA, all genes | 5 | 0.722 | 0.035 |
| ANOVA, all genes | 10 | 0.777 | 0.032 |
| ANOVA, all genes | 15 | 0.781 | 0.057 |
| ANOVA, all genes | 20 | 0.805 | 0.044 |
| ANOVA, all genes | 50 | 0.857 | 0.060 |
| ANOVA, all genes | 200 | 0.874 | 0.058 |
| ANOVA, genes outside PAM50 | 50 | 0.853 | 0.072 |
| ANOVA, genes outside PAM50 | 200 | 0.852 | 0.063 |
| PAM50 reference | 50 | 0.921 | 0.053 |

The figure is `figures/panel_size_macro_f1.pdf`.

The predefined 10-gene panel is 0.002 below the predefined 13-gene panel. Both are above the 200-gene ANOVA panel. The ANOVA panel is not a failure of data-driven selection in general. It is univariate, so it can pick correlated genes and miss a combination that covers estrogen signalling, HER2 signalling, basal keratin, and proliferation. The biological panel was built to cover those programmes.

Within the ANOVA panels, the parsimony rule kept 200 genes for the all-gene pool, because no smaller size was within 0.01 of 0.874. For genes outside PAM50, 50 and 200 genes were within 0.01 of each other (0.853 and 0.852), so the smaller panel was kept. Of the genes that entered at least one training fold, 150 of 260 all-gene selections and 38 of 65 non-PAM50 selections were chosen in all five folds. The final held-out gene list was refit on all 411 discovery tumors after the size had been chosen. GATA3 is in that 50-gene non-PAM50 list. AURKA is not.

Out-of-fold F1 by subtype for the main panels:

| Panel | Luminal A | Luminal B | HER2-enriched | Basal-like |
| --- | ---: | ---: | ---: | ---: |
| Predefined 3 | 0.719 | 0.602 | 0.755 | 0.922 |
| Predefined 5 | 0.849 | 0.727 | 0.776 | 0.941 |
| Predefined 10 | 0.925 | 0.829 | 0.816 | 0.955 |
| Predefined 13 | 0.925 | 0.829 | 0.812 | 0.968 |
| GATA3 and AURKA | 0.829 | 0.615 | 0.427 | 0.861 |
| ANOVA, 200 genes | 0.909 | 0.778 | 0.822 | 0.981 |
| ANOVA, 50 genes outside PAM50 | 0.893 | 0.751 | 0.788 | 0.981 |
| PAM50 50 | 0.937 | 0.857 | 0.887 | 0.994 |

Basal-like tumors are the easiest class at every panel size. Luminal B is the hardest. Two non-PAM50 genes do not recover the HER2-enriched class (F1 0.427).

## One held-out evaluation

The internal held-out cohort has 103 tumors. These numbers were not used to change the model or the gene lists.

| Comparison | Accuracy | Balanced accuracy | Macro F1 | Macro OVR AUC |
| --- | ---: | ---: | ---: | ---: |
| Majority dummy | 0.447 | 0.250 | 0.154 | 0.500 |
| L2 logistic, predefined 13 | 0.825 | 0.812 | 0.811 | 0.965 |
| ANOVA, 200 genes, refit on discovery | 0.893 | 0.847 | 0.874 | 0.982 |
| ANOVA, 50 genes outside PAM50 | 0.806 | 0.758 | 0.786 | 0.963 |
| L2 logistic, PAM50 50 | 0.903 | 0.878 | 0.882 | 0.989 |

The predefined 13-gene model drops from a discovery mean of 0.883 to a held-out macro F1 of 0.811. Its held-out counts are:

| Actual \ predicted | Luminal A | Luminal B | HER2-enriched | Basal-like |
| --- | ---: | ---: | ---: | ---: |
| Luminal A | 40 | 5 | 1 | 0 |
| Luminal B | 6 | 17 | 2 | 0 |
| HER2-enriched | 0 | 3 | 9 | 0 |
| Basal-like | 0 | 0 | 1 | 19 |

Eleven of the 71 luminal tumors are swapped between Luminal A and Luminal B. Basal-like recall is 0.95. This agrees with the discovery confusion pattern, at a lower absolute macro F1.

The 50-gene PAM50 model has the highest held-out macro F1, 0.882. The 50-gene model that is forbidden from using PAM50 genes still reaches 0.786, far above the majority baseline of 0.154, and below the PAM50 reference. That gap is the quantitative trace of circularity that this cohort can support. It is not a proof that the non-PAM50 genes are biologically independent of the PAM50 programme. GATA3, luminal-associated genes such as AGR2, TFF3, and XBP1, proliferation genes such as BUB1, MCM10, and TTK, and KRT16 are in the non-PAM50 list. They can correlate with the same programmes PAM50 measures.

## What this phase does not show

It does not show that 10 genes are statistically equivalent to 50. No equivalence margin was defined. It does not show that a random forest would be worse on new patients, because the forest was not evaluated on the held-out split. It does not show clinical validity. There is no second cohort.

## How to run

```powershell
uv run python 06_machine_learning/train.py
uv run python 06_machine_learning/panel_size_experiment.py
uv run python 06_machine_learning/finalize_selection.py
uv run python 06_machine_learning/evaluate.py
```

`evaluate.py` must stay last. Running it again reprints the same comparison only if the specification and the seed are unchanged. It should not be used to try another model.
