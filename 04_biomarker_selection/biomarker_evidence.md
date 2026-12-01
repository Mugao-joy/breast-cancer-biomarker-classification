# Biomarker evidence

## Question for this phase

Do the thirteen biologically nominated genes differ among the four PAM50 subtypes in the discovery cohort, and how many of them are already part of the PAM50 gene set that produced the labels?

The predictive panel was not chosen from these p values. The gene order in `candidate_biomarkers.csv` was fixed before this script was run.

## Why limma

The matrix contains continuous, already centered microarray values. limma fits a linear model to those values and moderates the gene-wise variance. It is appropriate for this measurement. DESeq2 and edgeR are for counts. They were not used.

The model is `~ 0 + subtype` on the 411 discovery tumors. Plate is not a covariate: one discovery plate has two samples and several plate-by-subtype cells are empty. The six contrasts are every pair among Luminal A, Luminal B, HER2-enriched, and Basal-like. Benjamini–Hochberg adjustment is applied inside each contrast. A four-group moderated F test is also reported.

limma's column `logFC` was renamed `mean_difference`. On this matrix it is a difference of means in centered expression units. It is not an RNA-seq log2 fold change.

Run:

```powershell
& "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" 04_biomarker_selection/differential_expression.R
```

## PAM50 membership

Eleven of the thirteen candidates are PAM50 genes: ESR1, ERBB2, KRT5, MKI67, FOXA1, PGR, GRB7, CCNB1, KRT14, KRT17, and EGFR. GATA3 and AURKA are not PAM50 genes. All fifty PAM50 reference symbols, using the UNC annotation's gene symbol or PCR identifier, are present in the matrix. CDCA1 is represented by NUF2 and KNTC2 by NDC80.

A classifier that uses the eleven PAM50 genes is partly reconstructing the rule that labeled the samples. That is circularity, not independent biomarker discovery. GATA3 and AURKA can still be correlated with the PAM50 programme even though they are outside the list.

## Candidate differences

Discovery means below are centered expression. A positive limma difference is the first-named subtype minus the second.

Luminal A versus Luminal B is the comparison that the biology suggested would be hardest. ESR1 does not distinguish them (difference −0.201, 95% interval −0.522 to 0.120, raw p = 0.219, FDR = 0.353). FOXA1 is essentially identical (difference 0.001, raw p = 0.995). ERBB2, GRB7, and GATA3 are also not significant at FDR 0.05 in this pair.

The proliferation genes do distinguish them. Luminal A is lower than Luminal B for MKI67 (difference −1.189, interval −1.384 to −0.994), CCNB1 (−1.104, −1.262 to −0.946), and AURKA (−1.119, −1.280 to −0.959). All three have FDR far below 0.05. PGR is higher in Luminal A (difference 1.177, interval 0.740 to 1.613, FDR = 3.1×10⁻⁶). The basal keratins are also higher in Luminal A than in Luminal B, but the Basal-like means are higher still. Luminal B is the low-keratin luminal class in this cohort. That should not be read as Luminal A resembling Basal-like tumors.

HER2-enriched tumors are higher than Luminal A for ERBB2 (Luminal A minus HER2-enriched = −1.918, FDR well below 0.05) and GRB7 (−2.064). ESR1 is much higher in Luminal A than in HER2-enriched (difference 3.904) and higher than in Basal-like tumors (difference 5.758).

Basal-like tumors are lower than Luminal A for ESR1, PGR, FOXA1, and GATA3, and higher for KRT5, KRT17, and EGFR. The FOXA1 Luminal A minus Basal-like difference is 6.179. GATA3, which is not a PAM50 gene, has the same direction (difference 3.890 versus Basal-like, FDR far below 0.05).

The four-group moderated F test is significant for every candidate after genome-wide FDR control. FOXA1 has the largest F statistic among the thirteen (F = 808), then ESR1 (F = 454) and GATA3 (F = 333). A large F means the four subtype means differ. It does not say which pair differs, and it does not measure predictive importance after the other genes are included.

## Genome-wide context

Thousands of genes have FDR below 0.05 in every contrast. The counts at FDR 0.05, and at FDR 0.05 with an absolute mean difference of at least 0.5, are:

| Contrast | FDR < 0.05 | Also absolute difference ≥ 0.5 |
| --- | ---: | ---: |
| Luminal A vs Luminal B | 6,255 | 1,244 |
| Luminal A vs HER2-enriched | 7,703 | 2,543 |
| Luminal A vs Basal-like | 12,212 | 5,390 |
| Luminal B vs HER2-enriched | 5,067 | 1,681 |
| Luminal B vs Basal-like | 10,762 | 4,675 |
| HER2-enriched vs Basal-like | 7,650 | 3,369 |

The 0.5 cutoff is a descriptive magnitude filter for this table. It was not used to pick genes. With 411 samples, small differences are statistically detectable. A significant p value is not, by itself, evidence that a gene belongs in a small predictive panel.

## Literature used

These sources were checked and are the ones used to justify the candidates. Gene-specific papers that were not re-checked are not cited.

- Perou CM, et al. Molecular portraits of human breast tumours. *Nature*. 2000;406:747–752. PMID 10963602. The intrinsic luminal, HER2-enriched, and basal-like patterns were described from expression arrays.
- Sørlie T, et al. Gene expression patterns of breast carcinomas distinguish tumor subclasses with clinical implications. *Proc Natl Acad Sci USA*. 2001;98:10869–10874. doi:10.1073/pnas.191367098. The basal-like class was high for KRT5 and KRT17, and the ERBB2 class was high for ERBB2 and GRB7.
- Nielsen TO, et al. Immunohistochemical and clinical characterization of the basal-like subtype of invasive breast carcinoma. *Clin Cancer Res*. 2004;10:5367–5374. PMID 15328174. Basal cytokeratins and EGFR were studied by immunohistochemistry. ER and HER2 staining were not treated as a sufficient surrogate for intrinsic subtype.
- Slamon DJ, et al. Human breast cancer: correlation of relapse and survival with amplification of the HER-2/neu oncogene. *Science*. 1987;235:177–182. PMID 3798106. This is the clinical amplification literature for ERBB2. The present matrix does not contain copy number.
- Parker JS, et al. Supervised risk predictor of breast cancer based on intrinsic subtypes. *J Clin Oncol*. 2009;27:1160–1167. doi:10.1200/JCO.2008.18.1370. PMID 19204204. PAM50 is a nearest-centroid expression classifier. The paper reports that ER and HER2 status are not accurate surrogates for intrinsic subtype.
- The Cancer Genome Atlas Network. *Nature*. 2012;490:61–70. doi:10.1038/nature11412. Source of this matrix and these PAM50 labels.

MKI67, CCNB1, AURKA, FOXA1, GATA3, and PGR are interpreted here through those subtype papers and through the measurements in this cohort. A separate primary paper for each gene was not re-verified, so none is cited.

## What cannot be concluded

A significant mean difference does not mean the gene causes the subtype. It does not mean the gene would separate subtypes that had been labeled by a method other than PAM50. The genome-wide tests are discovery-only; they were not repeated as a feature-selection step inside cross-validation. Data-driven selection for prediction is done later, inside training folds.

## How this informs the next phase

The statistical models should start from the predefined 13-gene panel and from the two genes outside PAM50, rather than from the thousands of FDR-significant genes. Luminal A versus Luminal B should be examined with the proliferation genes and, separately, with the hormone and lineage genes. The comparison has to be predictive, not only a mean difference.
