# Discovery-cohort exploration. The held-out samples are not read.
# Run from the repository root after 02_data/preprocessing.R:
#   Rscript 03_exploration/exploratory_analysis.R

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- if (length(file_arg) == 1) {
  dirname(normalizePath(sub("^--file=", "", file_arg), winslash = "/", mustWork = TRUE))
} else {
  normalizePath("03_exploration", winslash = "/", mustWork = TRUE)
}
source(file.path(dirname(script_dir), "02_data", "r_common.R"))

required <- c("ggplot2", "pheatmap")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Missing R packages: ", paste(missing, collapse = ", "), ". Install them with renv before this script.")
}
library(ggplot2)
library(pheatmap)

root <- project_root_from_script()
cfg <- load_project_config(root)
figure_dir <- file.path(root, "03_exploration", "figures")
table_dir <- file.path(root, "03_exploration", "tables")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

message("Loading discovery expression...")
expr <- read_expression_tsv(file.path(root, "02_data", "processed", "discovery_expression.tsv"))
meta <- read_metadata(file.path(root, "02_data", "processed", "discovery_metadata.csv"))
if (!identical(colnames(expr), meta$sample_id)) {
  meta <- meta[match(colnames(expr), meta$sample_id), , drop = FALSE]
}
if (any(meta$cohort != "discovery_train")) {
  stop("Exploration input contains a sample outside the discovery cohort")
}

candidates <- read.csv(file.path(root, cfg$biomarkers_path), stringsAsFactors = FALSE)
candidates <- candidates[order(candidates$predefined_panel_order), , drop = FALSE]
qc <- read.csv(file.path(root, cfg$python_tables_dir, "sample_qc.csv"), stringsAsFactors = FALSE)

subtype_counts <- as.data.frame(table(Subtype = meta$pam50_label_standard), stringsAsFactors = FALSE)
names(subtype_counts)[2] <- "n_samples"
write.csv(subtype_counts, file.path(table_dir, "discovery_subtype_counts.csv"), row.names = FALSE)

save_png_pdf(file.path(figure_dir, "discovery_subtype_counts"), 7, 4.5, function() {
  barplot(
    subtype_counts$n_samples,
    names.arg = subtype_counts$Subtype,
    col = subtype_colors[subtype_counts$Subtype],
    ylab = "Discovery samples",
    xlab = "PAM50 molecular subtype",
    main = "Discovery cohort by molecular subtype",
    las = 1
  )
})

gene_variance <- apply(expr, 1, var)
n_variable <- as.integer(cfg$pca_variable_genes)
variable_genes <- names(sort(gene_variance, decreasing = TRUE))[seq_len(n_variable)]
pca <- prcomp(t(expr[variable_genes, , drop = FALSE]), center = TRUE, scale. = TRUE)
variance_explained <- pca$sdev^2 / sum(pca$sdev^2)
pca_table <- data.frame(
  sample_id = rownames(pca$x),
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  PC3 = pca$x[, 3],
  stringsAsFactors = FALSE
)
pca_table <- merge(pca_table, meta[, c("sample_id", "pam50_label_standard", "plate")], by = "sample_id")
pca_table$qc_flag <- pca_table$sample_id %in% qc$sample_id[qc$qc_flag %in% c(TRUE, "True", "true")]
write.csv(pca_table, file.path(table_dir, "discovery_pca_coordinates.csv"), row.names = FALSE)
write.csv(
  data.frame(component = paste0("PC", seq_along(variance_explained)), variance_fraction = variance_explained),
  file.path(table_dir, "pca_variance.csv"),
  row.names = FALSE
)

plot_pca <- function(color_column, title, color_scale) {
  ggplot(pca_table, aes(x = PC1, y = PC2, color = .data[[color_column]])) +
    geom_point(size = 2, alpha = 0.85) +
    color_scale +
    labs(
      title = title,
      x = sprintf("PC1 (%.1f%% of variance)", 100 * variance_explained[1]),
      y = sprintf("PC2 (%.1f%% of variance)", 100 * variance_explained[2])
    ) +
    theme_bw(base_size = 12) +
    theme(legend.title = element_blank())
}

ggsave(
  file.path(figure_dir, "pca_by_subtype.png"),
  plot_pca("pam50_label_standard", "Discovery PCA colored by PAM50 subtype", scale_color_manual(values = subtype_colors)),
  width = 8, height = 5.5, dpi = 300
)
ggsave(
  file.path(figure_dir, "pca_by_subtype.pdf"),
  plot_pca("pam50_label_standard", "Discovery PCA colored by PAM50 subtype", scale_color_manual(values = subtype_colors)),
  width = 8, height = 5.5
)
ggsave(
  file.path(figure_dir, "pca_by_plate.png"),
  plot_pca("plate", "Discovery PCA colored by TCGA plate", scale_color_discrete()),
  width = 8, height = 5.5, dpi = 300
)
ggsave(
  file.path(figure_dir, "pca_by_plate.pdf"),
  plot_pca("plate", "Discovery PCA colored by TCGA plate", scale_color_discrete()),
  width = 8, height = 5.5
)

candidate_long <- do.call(rbind, lapply(candidates$gene_symbol, function(gene) {
  data.frame(
    gene_symbol = gene,
    expression = expr[gene, ],
    subtype = meta$pam50_label_standard,
    stringsAsFactors = FALSE
  )
}))
candidate_long$gene_symbol <- factor(candidate_long$gene_symbol, levels = candidates$gene_symbol)
write.csv(candidate_long, file.path(table_dir, "candidate_expression_long.csv"), row.names = FALSE)
candidate_plot <- ggplot(candidate_long, aes(x = subtype, y = expression, fill = subtype)) +
  geom_boxplot(outlier.size = 0.4, linewidth = 0.3) +
  facet_wrap(~gene_symbol, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = subtype_colors) +
  labs(
    title = "Predefined candidate genes in the discovery cohort",
    x = NULL,
    y = "Centered expression"
  ) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "none")
ggsave(file.path(figure_dir, "candidate_boxplots.png"), candidate_plot, width = 11, height = 8, dpi = 300)
ggsave(file.path(figure_dir, "candidate_boxplots.pdf"), candidate_plot, width = 11, height = 8)

sample_annotation <- data.frame(
  Subtype = meta$pam50_label_standard,
  row.names = meta$sample_id
)
correlation_genes <- names(sort(gene_variance, decreasing = TRUE))[seq_len(500)]
sample_correlation <- cor(expr[correlation_genes, , drop = FALSE])
pheatmap(
  sample_correlation,
  annotation_col = sample_annotation,
  annotation_colors = list(Subtype = subtype_colors),
  show_rownames = FALSE,
  show_colnames = FALSE,
  clustering_method = "ward.D2",
  main = "Discovery sample correlation, 500 most variable genes",
  filename = file.path(figure_dir, "sample_correlation_heatmap.png"),
  width = 8,
  height = 7
)
pheatmap(
  sample_correlation,
  annotation_col = sample_annotation,
  annotation_colors = list(Subtype = subtype_colors),
  show_rownames = FALSE,
  show_colnames = FALSE,
  clustering_method = "ward.D2",
  main = "Discovery sample correlation, 500 most variable genes",
  filename = file.path(figure_dir, "sample_correlation_heatmap.pdf"),
  width = 8,
  height = 7
)

candidate_order <- meta$sample_id[order(meta$pam50_label_standard)]
pheatmap(
  expr[candidates$gene_symbol, candidate_order, drop = FALSE],
  annotation_col = sample_annotation,
  annotation_colors = list(Subtype = subtype_colors),
  cluster_cols = FALSE,
  cluster_rows = TRUE,
  show_colnames = FALSE,
  scale = "row",
  main = "Candidate genes ordered by subtype (row-scaled for display)",
  filename = file.path(figure_dir, "candidate_heatmap.png"),
  width = 8,
  height = 5
)
pheatmap(
  expr[candidates$gene_symbol, candidate_order, drop = FALSE],
  annotation_col = sample_annotation,
  annotation_colors = list(Subtype = subtype_colors),
  cluster_cols = FALSE,
  cluster_rows = TRUE,
  show_colnames = FALSE,
  scale = "row",
  main = "Candidate genes ordered by subtype (row-scaled for display)",
  filename = file.path(figure_dir, "candidate_heatmap.pdf"),
  width = 8,
  height = 5
)

missingness <- read.csv(
  file.path(root, cfg$python_tables_dir, "missing_values_by_sample.csv"),
  stringsAsFactors = FALSE
)
missing_plot <- data.frame(sample_id = meta$sample_id, subtype = meta$pam50_label_standard, stringsAsFactors = FALSE)
missing_plot <- merge(missing_plot, missingness, by = "sample_id", all.x = TRUE)
missing_plot$n_missing_genes[is.na(missing_plot$n_missing_genes)] <- 0
write.csv(missing_plot, file.path(table_dir, "discovery_missingness.csv"), row.names = FALSE)
save_png_pdf(file.path(figure_dir, "discovery_missingness"), 7.5, 4.8, function() {
  boxplot(
    n_missing_genes ~ subtype,
    data = missing_plot,
    col = subtype_colors[levels(factor(missing_plot$subtype, levels = analysis_subtype_levels))],
    ylab = "Genes missing before imputation",
    xlab = "PAM50 molecular subtype",
    main = "Discovery missingness in the published matrix",
    las = 1
  )
})

plate_table <- as.data.frame.matrix(table(Plate = meta$plate, Subtype = meta$pam50_label_standard))
write.csv(plate_table, file.path(table_dir, "plate_by_subtype.csv"))
set.seed(20261201)
plate_test <- chisq.test(table(meta$plate, meta$pam50_label_standard), simulate.p.value = TRUE, B = 5000)
qc_in_discovery <- sum(pca_table$qc_flag)
summary_metrics <- data.frame(
  item = c(
    "n_discovery",
    "pc1_variance_fraction",
    "pc2_variance_fraction",
    "pc3_variance_fraction",
    "plate_chi_square",
    "plate_simulated_p",
    "n_qc_flagged_discovery_samples",
    "n_variable_genes_for_pca"
  ),
  value = c(
    nrow(meta),
    variance_explained[1],
    variance_explained[2],
    variance_explained[3],
    unname(plate_test$statistic),
    plate_test$p.value,
    qc_in_discovery,
    n_variable
  ),
  stringsAsFactors = FALSE
)
write.csv(summary_metrics, file.path(table_dir, "exploration_summary.csv"), row.names = FALSE)
print(summary_metrics)
message("Exploration figures written to ", figure_dir)
