# Exploration findings

## Question for this phase

Before testing individual genes or training a classifier, do the discovery tumors separate by the published PAM50 subtype in the expression matrix, and is that pattern obviously a plate or missing-data artifact?

Only the 411 discovery tumors were used. The held-out tumors were not plotted and were not used to choose genes.

## What was done

`03_exploration/exploratory_analysis.R` reads the imputed discovery matrix and the discovery metadata.

- Subtype counts are a bar chart.
- Missingness is the number of missing genes in the published matrix, before imputation. Samples with no missing genes are plotted as zero.
- Principal components use the 2,000 most variable discovery genes. Centering and scaling for PCA are fit on those discovery samples.
- Sample correlation uses the 500 most variable genes and Ward clustering.
- The 13 candidate genes are shown as boxplots in the original centered units and as a row-scaled heatmap. Row scaling is only a display choice.
- Plate is compared with subtype by a chi-square test with 5,000 simulated replicates, because many plate-by-subtype cells are small.

Run from the repository root:

```powershell
& "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" 03_exploration/exploratory_analysis.R
```

On Ubuntu, `Rscript 03_exploration/exploratory_analysis.R` from the repository root is the same command. `renv` activates from `.Rprofile`.

## Results

The discovery cohort is unbalanced: 185 Luminal A, 102 Luminal B, 78 Basal-like, and 46 HER2-enriched.

PC1 accounts for 15.4% of the variance among the 2,000 genes, PC2 for 7.6%, and PC3 for 4.6%. Basal-like tumors form a group on the positive side of PC1. Luminal A and Luminal B overlap on the negative side. HER2-enriched tumors sit mostly between those groups and also overlap the luminal cloud. The first two components therefore show a basal-versus-luminal axis, not four cleanly separated clusters. Most of the variance is still outside PC1 and PC2.

Twelve discovery samples had been flagged in the audit because their sample median was far from zero. They remain in the analysis. The flag was descriptive.

The plate-by-subtype count test gives a chi-square statistic of 52.0 and a simulated p value of 0.0072 from 5,000 replicates seeded with `20261201`. That means the subtype mix is not the same on every plate. Plate A040 contributes only two discovery samples, and several subtype-by-plate cells are zero, so this p value is a description of the counts rather than a reason to put plate in the mean model. On the PCA plot colored by plate, plates are mixed through both the luminal cloud and the basal-like cloud. PC1 is not a single-plate axis.

The candidate boxplots, still in centered expression units, show the expected biological directions:

- ESR1, PGR, FOXA1, and GATA3 are high in both luminal classes and low in Basal-like tumors. FOXA1 has almost the same discovery mean in Luminal A and Luminal B (both about 0.25).
- ERBB2 and GRB7 are high in HER2-enriched tumors. The HER2-enriched mean of ERBB2 is about 2.09, compared with about 0.17 in Luminal A and −0.65 in Basal-like.
- MKI67, CCNB1, and AURKA are low in Luminal A and higher in Luminal B, HER2-enriched, and Basal-like tumors.
- KRT5, KRT14, KRT17, and EGFR are highest in Basal-like tumors. Luminal B is lower than Luminal A for the three keratins, so a Luminal A versus Luminal B difference in those genes is not evidence that Luminal A is basal-like.

## What this does and does not show

The plots support the biological reading that basal-like tumors differ strongly from luminal tumors in this matrix, and that Luminal A and Luminal B are close except on proliferation-associated genes. They do not show that the labels were assigned independently of these genes. Eleven of the thirteen candidates are PAM50 genes, and the labels themselves came from a PAM50 centroid classifier. A visible cluster can be a restatement of that classifier.

The plots also do not show clinical receptor status, a treatment effect, or a batch correction. Plate is associated with the subtype counts, but it does not form the main PCA axis.

## How this informs the next phase

Differential expression should test the pairwise directions seen here, especially Luminal A versus Luminal B, without using those p values to choose the predictive panel. The panel order was written down before this exploration was interpreted. Plate stays out of the primary mean model because the plate table is too sparse.
