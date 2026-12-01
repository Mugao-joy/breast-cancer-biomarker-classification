# Research hypothesis

The question in `research_question.md` is whether a small set of biologically meaningful expression genes can distinguish Luminal A, Luminal B, HER2-enriched, and Basal-like breast tumors, and whether a statistical or machine-learning model improves that distinction.

The working hypothesis for the analyses in this repository is more specific.

The four classes differ along programmes that are already described in the intrinsic-subtype literature: estrogen and luminal transcription, ERBB2 and GRB7, basal keratins and EGFR, and proliferation. A panel that covers those programmes should separate the classes better than a majority classifier. Within the luminal classes, proliferation genes should contribute more than ESR1 and FOXA1, because those two genes are expected to be high in both Luminal A and Luminal B.

A second hypothesis concerns circularity. If the labels were produced by PAM50, a model that is allowed to use PAM50 genes should have an advantage. Genes outside that list may still separate the classes because they correlate with the same programmes. That result would support a biological correlation. It would not show that the panel is an independent diagnostic test.

These hypotheses are about the published TCGA microarray cohort. They are not hypotheses about screening, treatment selection, or receptor status, none of which are measured in the two analysis files.
