# Pairwise subtype comparisons on the discovery cohort only.
# limma is used because the measurements are continuous centered expression,
# not RNA-seq counts. The limma column logFC is renamed: it is a difference
# of means on the published expression scale, not an RNA-seq log fold change.
#
# Run from the repository root:
#   Rscript 04_biomarker_selection/differential_expression.R

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- if (length(file_arg) == 1) {
  dirname(normalizePath(sub("^--file=", "", file_arg), winslash = "/", mustWork = TRUE))
} else {
  normalizePath("04_biomarker_selection", winslash = "/", mustWork = TRUE)
}
source(file.path(dirname(script_dir), "02_data", "r_common.R"))

if (!requireNamespace("limma", quietly = TRUE)) {
  stop("limma is not installed. Install bioc::limma with renv before this script.")
}
library(limma)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
}

root <- project_root_from_script()
cfg <- load_project_config(root)
figure_dir <- file.path(root, "04_biomarker_selection", "figures")
table_dir <- file.path(root, "04_biomarker_selection", "tables")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

expr <- read_expression_tsv(file.path(root, "02_data", "processed", "discovery_expression.tsv"))
meta <- read_metadata(file.path(root, "02_data", "processed", "discovery_metadata.csv"))
meta <- meta[match(colnames(expr), meta$sample_id), , drop = FALSE]
if (any(meta$cohort != "discovery_train")) {
  stop("Differential expression received a sample outside the discovery cohort")
}

subtype <- factor(meta$pam50_label_standard, levels = analysis_subtype_levels)
design <- model.matrix(~0 + subtype)
colnames(design) <- c("LumA", "LumB", "Her2", "Basal")
contrast_matrix <- makeContrasts(
  LumA_vs_LumB = LumA - LumB,
  LumA_vs_Her2 = LumA - Her2,
  LumA_vs_Basal = LumA - Basal,
  LumB_vs_Her2 = LumB - Her2,
  LumB_vs_Basal = LumB - Basal,
  Her2_vs_Basal = Her2 - Basal,
  levels = design
)
fit <- eBayes(contrasts.fit(lmFit(expr, design), contrast_matrix))

candidates <- read.csv(file.path(root, cfg$biomarkers_path), stringsAsFactors = FALSE)
pam50 <- read.csv(file.path(root, cfg$pam50_reference_path), stringsAsFactors = FALSE)
pam50_symbols <- unique(c(pam50$gene_symbol, pam50$pcr_id))

contrast_names <- colnames(contrast_matrix)
candidate_rows <- list()
contrast_summaries <- list()
for (contrast_name in contrast_names) {
  result <- topTable(fit, coef = contrast_name, number = Inf, sort.by = "none", confint = TRUE)
  result$gene_symbol <- rownames(result)
  result$contrast <- contrast_name
  names(result)[names(result) == "logFC"] <- "mean_difference"
  result$in_predefined_panel <- result$gene_symbol %in% candidates$gene_symbol
  result$in_pam50_reference <- result$gene_symbol %in% pam50_symbols
  write.csv(result, file.path(table_dir, paste0(contrast_name, ".csv")), row.names = FALSE)
  contrast_summaries[[contrast_name]] <- data.frame(
    contrast = contrast_name,
    n_genes = nrow(result),
    n_fdr_0.05 = sum(result$adj.P.Val < 0.05),
    n_fdr_0.05_and_abs_difference_0.5 = sum(result$adj.P.Val < 0.05 & abs(result$mean_difference) >= 0.5),
    stringsAsFactors = FALSE
  )
  candidate_rows[[contrast_name]] <- result[result$in_predefined_panel, , drop = FALSE]
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    plot_data <- result
    plot_data$highlight <- ifelse(plot_data$in_predefined_panel, "Predefined candidate", "Other gene")
    volcano <- ggplot(plot_data, aes(x = mean_difference, y = -log10(P.Value), color = highlight)) +
      geom_point(size = 0.7, alpha = 0.7) +
      scale_color_manual(values = c("Predefined candidate" = "#D55E00", "Other gene" = "#9E9E9E")) +
      labs(
        title = paste("Discovery contrast:", gsub("_", " ", contrast_name)),
        x = "Mean difference in centered expression",
        y = expression(-log[10]("raw p-value"))
      ) +
      theme_bw(base_size = 12) +
      theme(legend.title = element_blank())
    ggsave(file.path(figure_dir, paste0("volcano_", contrast_name, ".png")), volcano, width = 7.5, height = 5.2, dpi = 300)
    ggsave(file.path(figure_dir, paste0("volcano_", contrast_name, ".pdf")), volcano, width = 7.5, height = 5.2)
  }
}

candidate_results <- do.call(rbind, candidate_rows)
write.csv(candidate_results, file.path(table_dir, "candidate_pairwise_results.csv"), row.names = FALSE)
write.csv(do.call(rbind, contrast_summaries), file.path(table_dir, "contrast_summary.csv"), row.names = FALSE)

f_test <- topTable(fit, number = Inf, sort.by = "none")
f_test$gene_symbol <- rownames(f_test)
f_test <- f_test[, c("gene_symbol", "F", "P.Value", "adj.P.Val")]
names(f_test) <- c("gene_symbol", "moderated_F", "raw_p_four_subtypes", "fdr_four_subtypes")
candidate_overall <- merge(candidates, f_test, by = "gene_symbol", all.x = TRUE, sort = FALSE)
candidate_overall <- candidate_overall[order(candidate_overall$predefined_panel_order), , drop = FALSE]
write.csv(candidate_overall, file.path(table_dir, "candidate_four_subtype_tests.csv"), row.names = FALSE)
print(candidate_overall[, c("gene_symbol", "moderated_F", "raw_p_four_subtypes", "fdr_four_subtypes")])
message("Differential-expression tables written to ", table_dir)
