# Can a small gene-expression panel distinguish breast-cancer molecular subtypes?

## Abstract

This study asked whether a small set of biologically motivated genes can recover the four main PAM50 molecular subtypes in the TCGA breast-cancer 2012 microarray cohort, and whether a flexible classifier improves on a penalized logistic model. The analysis used 514 primary tumors labeled Luminal A, Luminal B, HER2-enriched, or Basal-like. A patient-level split kept 411 tumors for discovery and 103 for one internal held-out evaluation. The matrix is already gene-median-centred, so it was not centred again. Missing values were filled with discovery gene medians.

On the discovery folds, an L2 logistic model using 13 predefined genes had mean macro F1 0.883. Ten of those genes reached 0.881, and five reached 0.822. A 50-gene PAM50 reference reached 0.921. A univariate selector restricted to genes outside PAM50 reached 0.853 at 50 genes. Random forest was 0.008 above the logistic model, below a prespecified 0.01 margin, so the logistic model was kept. On the held-out tumors the same 13-gene model had macro F1 0.811. The PAM50 reference had 0.882, and the 50-gene non-PAM50 panel had 0.786. Luminal A and Luminal B were the main confusion. Proliferation genes separated those two classes more than ESR1, FOXA1, PGR, and GATA3.

The results support a biological reading of the subtype programmes inside this cohort. They do not validate a new clinical assay. The labels came from PAM50, eleven of the thirteen genes belong to PAM50, and the held-out samples are from the same study.

## Introduction

Breast tumors with a similar appearance under the microscope can have different expression programmes. Those programmes are the molecular subtypes used in this project: Luminal A, Luminal B, HER2-enriched, and Basal-like. The practical research question is not whether another algorithm can detect cancer. Every sample in the classifier is already a tumor with a subtype label. The question is whether a short list of genes, chosen because of their biology, carries enough of that subtype signal to distinguish the four classes, and whether a more complicated model is needed.

## Biological background

Perou and colleagues described intrinsic expression portraits that separated luminal, HER2-related, and basal-like tumors (PMID 10963602). Sørlie and colleagues reported high KRT5 and KRT17 in the basal-like class and high ERBB2 and GRB7 in the ERBB2 class (doi:10.1073/pnas.191367098). Nielsen and colleagues studied basal cytokeratins and EGFR and warned that estrogen-receptor and HER2 staining are not a sufficient surrogate for intrinsic subtype (PMID 15328174). Parker and colleagues put this framework into the PAM50 nearest-centroid classifier and made the same point about receptor status (doi:10.1200/JCO.2008.18.1370, PMID 19204204). ERBB2 amplification itself has a longer clinical literature (PMID 3798106), but this project has no copy-number data.

The thirteen candidates were chosen to cover those programmes: ESR1 and PGR for hormone signalling; ERBB2 and GRB7 for the HER2-related programme; FOXA1 and GATA3 for luminal transcription; MKI67, CCNB1, and AURKA for proliferation; and KRT5, KRT14, KRT17, and EGFR for basal-like biology. GATA3 and AURKA are not PAM50 genes. The other eleven are.

## Research questions

The primary question is whether a small set of biologically meaningful expression biomarkers can distinguish the four subtypes. The secondary question is whether statistical and machine-learning methods improve that classification. Both questions are about the expression labels in this cohort.

## Hypothesis

The prespecified expectation was that a panel covering estrogen signalling, HER2 signalling, basal keratins, and proliferation would beat a majority classifier, and that proliferation genes would matter more than ESR1 and FOXA1 for Luminal A versus Luminal B. A model allowed to use the PAM50 genes was expected to have an advantage. Genes outside PAM50 were expected to retain some correlated signal. The hypothesis is stated in `01_understanding/research_hypothesis.md`. It is not a claim about treatment or diagnosis.

## Dataset description

The expression file `02_data/BRCA.exp.547.med.txt` and the subtype file `02_data/BRCA.547.PAM50.SigClust.Subtypes.txt` are the TCGA Breast Invasive Carcinoma 2012 publication matrices (doi:10.1038/nature11412; https://gdc.cancer.gov/about-data/publications/brca_2012). Checksums match the public manifest. The assay is a custom Agilent 244K microarray summarized to 17,814 gene symbols. It is not an RNA-seq count matrix.

The expression file has genes in rows and 547 samples in columns. Every gene median across those 547 samples is zero, so the published values are gene-median-centred. The subtype file has 547 matching sample identifiers and the columns Sample, Type, Siglust, and PAM50. SigClust is not the classification target.

Of the 547 samples, 514 are primary tumors in one of the four classes: 231 Luminal A, 127 Luminal B, 98 Basal-like, and 58 HER2-enriched. Twenty-two adjacent-normal samples, three metastases, and eight primary tumors labeled Normal-like were inventoried and then excluded. Normal-like is a real PAM50 class. It was left out because the question names the other four classes. No included patient has more than one sample in the classifier. The three metastases match the subtype of their primary tumor and were still excluded so that the classifier sees primary tumors only.

The discovery split is 411 tumors (185, 102, 78, and 46). The held-out split is 103 (46, 25, 20, and 12). Patients do not cross the split. The split is internal.

## Materials and methods

Python and R shared one configuration, `02_data/config/analysis.yaml`, and one cohort assignment. The seed was `20261201`. R performed the expression preparation, the exploratory plots, the limma tests, and one multinomial logistic model. Python performed the audit, the cross-validation, the panel-size experiment, the held-out scoring, and the permutation and SHAP explanations.

Discovery evaluation used five stratified folds. Tuned models used an inner three-fold search. Macro F1 was the selection metric. A more complex model, or a larger ANOVA panel, was preferred only when the discovery mean macro F1 rose by at least 0.01. Fold intervals use the t critical value 2.776 across five folds. They are not patient-level confidence intervals.

The held-out evaluation was run after `06_machine_learning/results/final_specification.json` had been saved. It compared a majority classifier, the 13-gene L2 logistic model, a 200-gene ANOVA panel, a 50-gene ANOVA panel outside PAM50, and the 50 PAM50 genes. The random forest was not in that list because it had not been selected.

## Data preprocessing

Raw files were not edited. No second centering was applied. After the 33 excluded samples are removed, gene medians on the remaining tumors are no longer exactly zero. Replacing them with a new constant would not undo the original centering, which had used the held-out samples. Genes were not filtered: none was missing in more than 20% of discovery tumors. The discovery gene median filled 1,009 discovery values and 439 held-out values. Details and column definitions are in `02_data/data_dictionary.md`.

## Exploratory analysis

Discovery PCA on the 2,000 most variable genes puts Basal-like tumors on the positive side of PC1. Luminal A and Luminal B overlap. HER2-enriched tumors lie between and among them. PC1 is 15.4% of the variance and PC2 is 7.6%, so subtype is visible and is not the whole matrix. Plates are mixed across that plot. A seeded simulation test finds a plate-by-subtype count association (chi-square 52.0, simulated p = 0.0072). Plate was not added to the mean model because several plate-by-subtype cells are empty. The candidate boxplots show high ESR1, PGR, FOXA1, and GATA3 in luminal tumors, high ERBB2 and GRB7 in HER2-enriched tumors, low proliferation genes in Luminal A, and high basal keratins and EGFR in Basal-like tumors. Figures are in `03_exploration/figures/`.

## Differential-expression analysis

limma was used because the values are continuous and already centered. The reported difference is a difference of means, not an RNA-seq fold change. In Luminal A versus Luminal B, ESR1 and FOXA1 are not significant (ESR1 difference −0.201, raw p = 0.219; FOXA1 difference 0.001, raw p = 0.995). MKI67, CCNB1, and AURKA are lower in Luminal A, with differences near −1.1 and confidence intervals that exclude zero. PGR is higher in Luminal A. ERBB2 and GRB7 are higher in HER2-enriched tumors than in Luminal A. ESR1, FOXA1, and GATA3 are much lower in Basal-like tumors. Every candidate has a four-group FDR below 0.05. Thousands of other genes do too. Those genome-wide p values were not used to pick the predictive panel.

## Biomarker selection

The predictive comparisons were specified before the p values were interpreted.

Experiment A is the predefined panel, nested as the first 3, 5, 10, and 13 genes of the biological order. It includes PAM50 genes.

Experiment B has two parts. The only predefined genes outside PAM50 are GATA3 and AURKA. A larger non-PAM50 panel had to be chosen inside the training folds. The ANOVA rule kept 50 genes.

Experiment C is the ANOVA panel chosen from all genes, inside the training folds. The rule kept 200 genes because smaller sizes were more than 0.01 below the 200-gene score.

Experiment D is the 50-gene PAM50 reference, plus the larger ANOVA panel as a high-dimensional comparator. A genome-wide unpenalized logistic model was not fit, because there are far more genes than tumors.

## Statistical modelling

On the 13 genes, discovery macro F1 was 0.155 for a majority classifier, 0.853 for linear discriminant analysis, 0.865 for unpenalized logistic regression, and 0.883 for L2 logistic regression. The R multinomial model, on the same folds and without standardization, had out-of-fold macro F1 0.863 and the same difficult boundary between Luminal A and Luminal B.

In a discovery analysis restricted to the two luminal classes, proliferation genes alone had macro F1 0.830. ESR1, PGR, FOXA1, and GATA3 had 0.606. All 13 genes had 0.914. The luminal pair is separable, and the proliferation measurements do most of that work. This does not mean the hormone genes are unimportant for the four-class problem. They are the main contrast with Basal-like tumors.

## Machine-learning methodology

The flexible models were a linear support-vector machine, a random forest, and histogram gradient boosting, each tuned inside the discovery folds. No XGBoost model and no neural network were added. Standardization and ANOVA selection were fit on the training side of each fold. Class weights were balanced. The held-out matrix was not an input to training, tuning, or panel selection.

## Results

The random forest reached discovery macro F1 0.891, the gradient-boosting model 0.880, and the linear SVM 0.876. None cleared the logistic model by the 0.01 margin. The selected classifier is L2 logistic regression.

Discovery macro F1 for the predefined panel was 0.749 at 3 genes, 0.822 at 5, 0.881 at 10, and 0.883 at 13. The PAM50 reference was 0.921. The ANOVA panel was 0.665 at 3 genes and 0.874 at 200. At every small size, the biological panel was higher than the univariate selector. GATA3 and AURKA alone reached 0.682 and were weak for HER2-enriched tumors, whose out-of-fold F1 was 0.427.

The single held-out evaluation gave macro F1 0.154 for the majority classifier, 0.811 for the 13 predefined genes, 0.874 for the 200 ANOVA genes, 0.786 for 50 genes outside PAM50, and 0.882 for the PAM50 reference. Macro one-versus-rest AUC values were 0.965, 0.982, 0.963, and 0.989 for the four fitted models. The 13-gene held-out score is lower than its discovery mean. That drop is reported rather than repaired by choosing a different model.

Held-out per-class F1 for the 13-gene model was 0.870 for Luminal A, 0.680 for Luminal B, 0.720 for HER2-enriched, and 0.974 for Basal-like. Five Luminal A tumors were called Luminal B, and six Luminal B tumors were called Luminal A. Nineteen of 20 Basal-like tumors were correct.

## Biological interpretation

The expression patterns agree with the subtype literature. Basal-like tumors are low for ESR1, FOXA1, and GATA3 and high for the basal keratins and EGFR. HER2-enriched tumors are high for ERBB2 and GRB7. Luminal A is the low-proliferation luminal class. Permutation of the fitted 13-gene model ranks FOXA1 and ESR1 first. CCNB1 is the highest-ranked proliferation gene. ERBB2 is last, despite a clear boxplot difference, because it correlates 0.816 with GRB7. KRT5 correlates 0.888 with KRT17. A significant marginal test and a small conditional importance answer different questions. Neither one says that the gene caused the subtype.

GATA3, which is outside PAM50, behaves like the luminal transcription programme in both the boxplots and the model. Its presence in the data-driven non-PAM50 list is expected if that list is recovering the same biology by correlation.

## Discussion

A small biological panel can distinguish these four labels inside this cohort. Most of the gain is present by 5 to 10 genes. Going from 10 to 13 predefined genes changes discovery macro F1 by 0.002. The 50 PAM50 genes remain higher, particularly on the held-out split (0.882 versus 0.811). The honest summary is that a short biological panel recovers a large part of the PAM50 signal, and the full PAM50 set recovers more. This is not an equivalence result.

Machine learning did not improve on penalized logistic regression by the margin set in advance. The subtype signal in these particular genes is largely linear once the genes have been standardized.

The luminal A versus luminal B result should be stated carefully. They are the most often confused pair, and they are still separable. A proliferation panel is much more informative for that pair than the hormone and lineage panel. Both statements are supported. The study did not assume the confusion before seeing the confusion matrices, but the candidate list did include proliferation genes because that distinction is part of the PAM50 model. The good performance of those genes is therefore also part of the circularity.

The non-PAM50 result is the best available check. Removing the PAM50 genes lowers held-out macro F1 from 0.882 to 0.786. Performance does not fall to the majority baseline. The genes that replace PAM50 are luminal, proliferation, and keratin-related genes. Reproducing the labels without the original gene list is not the same thing as discovering an independent biomarker.

## Limitations

The full list is in `07_interpretation/limitations.md`. The three that most affect the wording of the conclusion are PAM50 circularity, the irreversible full-cohort median centering, and the absence of any external cohort. Receptor status and treatment response were not measured. Plate is an unresolved but secondary technical factor. Coefficients and importances are not causal.

## Future research directions

A useful next study would label subtypes by a method that does not use these expression genes, or it would test the fixed 13-gene panel in an independent cohort such as METABRIC without choosing the genes again. Copy number or immunohistochemistry could separate ERBB2 amplification from the expression programme. A multivariate feature selector, still trained inside discovery folds, could be compared with the univariate ANOVA used here. None of those datasets were added to this project.

## Conclusion

In this TCGA microarray cohort, a predefined panel of about 10 biologically meaningful genes recovers most of the four-class PAM50 signal that a penalized logistic model can find, and five genes already carry a large part of it. The genes with the strongest conditional influence are FOXA1 and ESR1. Proliferation genes are what separate Luminal A from Luminal B. A random forest and gradient boosting do not improve on the logistic model enough to replace it under the prespecified rule.

Part of that success is circular, because the labels and eleven of the genes come from PAM50. A 50-gene panel outside PAM50 still classifies well above a majority rule and below the PAM50 gene set. The results support the known biology of luminal, HER2-enriched, and basal-like expression programmes. They do not justify a clinical test, a treatment recommendation, or a claim that the panel has been independently validated.

## References

- Perou CM, et al. Molecular portraits of human breast tumours. *Nature*. 2000;406:747–752. PMID 10963602.
- Sørlie T, et al. Gene expression patterns of breast carcinomas distinguish tumor subclasses with clinical implications. *Proc Natl Acad Sci USA*. 2001;98:10869–10874. doi:10.1073/pnas.191367098.
- Nielsen TO, et al. Immunohistochemical and clinical characterization of the basal-like subtype of invasive breast carcinoma. *Clin Cancer Res*. 2004;10:5367–5374. PMID 15328174.
- Slamon DJ, et al. Human breast cancer: correlation of relapse and survival with amplification of the HER-2/neu oncogene. *Science*. 1987;235:177–182. PMID 3798106.
- Parker JS, et al. Supervised risk predictor of breast cancer based on intrinsic subtypes. *J Clin Oncol*. 2009;27:1160–1167. doi:10.1200/JCO.2008.18.1370. PMID 19204204.
- The Cancer Genome Atlas Network. Comprehensive molecular portraits of human breast tumours. *Nature*. 2012;490:61–70. doi:10.1038/nature11412.
- PAM50 gene annotation used to confirm gene membership: https://genome-publications.bioinf.unc.edu/PAM50/PAM50_R/pam50_annotation.txt

Gene-specific papers for MKI67, CCNB1, AURKA, FOXA1, GATA3, and PGR were not re-checked and are not cited. Those genes are interpreted through the subtype papers above and through the measurements in this cohort.
