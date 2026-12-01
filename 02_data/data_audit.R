# Base-R audit of the raw matrices.
#
# This script does not modify the raw files or assign the held-out split.
# The split is owned by 02_data/brca_audit/cohort.py. When the Python
# inventory exists, this script checks that its inclusion rules agree.

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- if (length(file_arg) == 1) {
  dirname(normalizePath(sub("^--file=", "", file_arg), winslash = "/", mustWork = TRUE))
} else {
  normalizePath("02_data", winslash = "/", mustWork = TRUE)
}
source(file.path(script_dir, "r_common.R"))

as_flag <- function(values) {
  normalized <- tolower(trimws(as.character(values)))
  if (any(!normalized %in% c("true", "false"))) {
    stop("Expected true/false values")
  }
  normalized == "true"
}

parse_barcode <- function(barcode) {
  parts <- strsplit(barcode, "-", fixed = TRUE)[[1]]
  if (length(parts) != 7 || parts[[1]] != "TCGA") {
    stop("Unexpected TCGA barcode: ", barcode)
  }
  sample_field <- parts[[4]]
  analyte_field <- parts[[5]]
  data.frame(
    sample_id = barcode,
    patient_id = paste(parts[1:3], collapse = "-"),
    sample_type_code = substr(sample_field, 1, 2),
    vial = substring(sample_field, 3),
    portion = substr(analyte_field, 1, 2),
    analyte = substring(analyte_field, 3),
    plate = parts[[6]],
    center_code = parts[[7]],
    stringsAsFactors = FALSE
  )
}

root <- project_root_from_script()
cfg <- load_project_config(root)
expression_path <- file.path(root, cfg$expression_path)
subtypes_path <- file.path(root, cfg$subtypes_path)
table_dir <- file.path(root, cfg$r_tables_dir)
figure_dir <- file.path(root, cfg$r_figures_dir)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

subtypes <- read.delim(subtypes_path, stringsAsFactors = FALSE, check.names = FALSE)
expected_columns <- c("Sample", "Type", "Siglust", "PAM50")
if (!identical(names(subtypes), expected_columns)) {
  stop("Unexpected subtype columns: ", paste(names(subtypes), collapse = ", "))
}
names(subtypes) <- c("sample_id", "tissue_type", "sigclust_cluster", "pam50_label_raw")

message("Reading expression matrix...")
expression <- read.delim(
  expression_path,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  na.strings = c("", "NA", "NaN"),
  quote = ""
)
gene_symbols <- expression[[1]]
values <- as.matrix(expression[, -1, drop = FALSE])
storage.mode(values) <- "double"
rownames(values) <- gene_symbols
if (anyDuplicated(gene_symbols) > 0) {
  stop("Duplicate gene symbols")
}
if (anyDuplicated(colnames(values)) > 0) {
  stop("Duplicate expression sample columns")
}

barcodes <- do.call(rbind, lapply(subtypes$sample_id, parse_barcode))
inventory <- merge(subtypes, barcodes, by = "sample_id", sort = FALSE)
subtype_map <- read.csv(file.path(root, cfg$subtype_map_path), stringsAsFactors = FALSE)
subtype_map$in_four_class_analysis <- as_flag(subtype_map$in_four_class_analysis)
inventory$pam50_label_standard <- subtype_map$standard_label[
  match(inventory$pam50_label_raw, subtype_map$raw_label)
]
if (anyNA(inventory$pam50_label_standard)) {
  stop("Unmapped PAM50 label")
}

analysis_labels <- subtype_map$raw_label[subtype_map$in_four_class_analysis]
is_primary <- inventory$tissue_type == cfg$include_tissue_type
in_analysis <- inventory$pam50_label_raw %in% analysis_labels
inventory$inclusion_status <- ifelse(is_primary & in_analysis, "included", "excluded")
inventory$exclusion_reason <- ifelse(
  !is_primary,
  "non_primary_tumor",
  ifelse(is_primary & !in_analysis, "subtype_outside_four_class_question", "")
)

expression_samples <- colnames(values)
overlap <- length(intersect(expression_samples, inventory$sample_id))
if (overlap != length(expression_samples) || overlap != nrow(inventory)) {
  stop("Expression samples and subtype samples do not match exactly")
}

gene_medians <- apply(values, 1, median, na.rm = TRUE)
sample_medians <- apply(values, 2, median, na.rm = TRUE)
missing_by_gene <- rowSums(is.na(values))
missing_by_sample <- colSums(is.na(values))
finite <- values[is.finite(values)]

biomarkers <- read.csv(file.path(root, cfg$biomarkers_path), stringsAsFactors = FALSE)
biomarkers$present_in_expression <- biomarkers$gene_symbol %in% gene_symbols
pam50 <- read.csv(file.path(root, cfg$pam50_reference_path), stringsAsFactors = FALSE)
pam50$gene_symbol_in_matrix <- pam50$gene_symbol %in% gene_symbols
pam50$pcr_id_in_matrix <- pam50$pcr_id %in% gene_symbols
pam50$either_identifier_in_matrix <- pam50$gene_symbol_in_matrix | pam50$pcr_id_in_matrix

metrics <- data.frame(
  item = c(
    "n_genes",
    "n_expression_samples",
    "n_subtype_rows",
    "n_samples_in_both",
    "n_missing_values",
    "n_negative_values",
    "n_zero_values",
    "expression_min",
    "expression_max",
    "expression_median",
    "fraction_genes_with_exact_zero_median",
    "max_abs_gene_median",
    "n_included",
    "n_excluded",
    "n_candidate_genes_present",
    "n_pam50_either_identifier_present",
    "n_unique_patients",
    "n_patients_with_multiple_samples"
  ),
  value = c(
    nrow(values),
    ncol(values),
    nrow(inventory),
    overlap,
    sum(is.na(values)),
    sum(finite < 0),
    sum(finite == 0),
    min(finite),
    max(finite),
    median(finite),
    mean(gene_medians == 0),
    max(abs(gene_medians)),
    sum(inventory$inclusion_status == "included"),
    sum(inventory$inclusion_status == "excluded"),
    sum(biomarkers$present_in_expression),
    sum(pam50$either_identifier_in_matrix),
    length(unique(inventory$patient_id)),
    sum(table(inventory$patient_id) > 1)
  ),
  stringsAsFactors = FALSE
)

write.csv(metrics, file.path(table_dir, "dataset_summary.csv"), row.names = FALSE)
write.csv(inventory, file.path(table_dir, "sample_inclusion.csv"), row.names = FALSE)
write.csv(biomarkers, file.path(table_dir, "candidate_gene_presence.csv"), row.names = FALSE)
write.csv(pam50, file.path(table_dir, "pam50_gene_presence.csv"), row.names = FALSE)
subtype_counts <- as.data.frame(table(
  pam50_label_raw = inventory$pam50_label_raw,
  tissue_type = inventory$tissue_type
), stringsAsFactors = FALSE)
names(subtype_counts)[names(subtype_counts) == "Freq"] <- "n_samples"
write.csv(subtype_counts, file.path(table_dir, "subtype_distribution.csv"), row.names = FALSE)

python_cohort <- file.path(root, cfg$python_tables_dir, "sample_inventory.csv")
if (file.exists(python_cohort)) {
  python_inventory <- read.csv(python_cohort, stringsAsFactors = FALSE)
  blank_as_empty <- function(values) {
    values <- as.character(values)
    values[is.na(values)] <- ""
    values
  }
  comparison <- merge(
    inventory[, c("sample_id", "inclusion_status", "exclusion_reason")],
    python_inventory[, c("sample_id", "inclusion_status", "exclusion_reason")],
    by = "sample_id",
    suffixes = c("_r", "_python")
  )
  disagreement <- comparison$inclusion_status_r != comparison$inclusion_status_python |
    blank_as_empty(comparison$exclusion_reason_r) != blank_as_empty(comparison$exclusion_reason_python)
  write.csv(comparison[disagreement, , drop = FALSE], file.path(table_dir, "inclusion_disagreements.csv"), row.names = FALSE)
  if (any(disagreement)) {
    stop("R and Python inclusion decisions disagree")
  }
  message("R and Python inclusion decisions agree for all samples.")
}

png(file.path(figure_dir, "expression_value_distribution.png"), width = 1200, height = 700, res = 150)
set.seed(as.integer(cfg$distribution_sample_seed))
draw_size <- min(as.integer(cfg$distribution_sample_size), length(finite))
hist(
  sample(finite, draw_size),
  breaks = 80,
  col = "#0072B2",
  border = NA,
  main = "Distribution of gene-expression values",
  xlab = "Expression value (published median-centered units)",
  ylab = "Count in random sample of measured values"
)
abline(v = 0)
dev.off()

png(file.path(figure_dir, "gene_median_distribution.png"), width = 1200, height = 700, res = 150)
hist(
  gene_medians,
  breaks = 40,
  col = "#009E73",
  border = NA,
  main = "Check of gene-wise median centering",
  xlab = "Median expression of each gene across samples",
  ylab = "Number of genes"
)
dev.off()

png(file.path(figure_dir, "subtype_sample_counts.png"), width = 1200, height = 700, res = 150)
counts <- table(inventory$pam50_label_standard, inventory$tissue_type)
barplot(
  counts,
  beside = FALSE,
  legend.text = TRUE,
  args.legend = list(x = "topright", bty = "n", title = "PAM50 label"),
  main = "Samples by tissue type and PAM50 label",
  ylab = "Number of samples",
  xlab = "Tissue type"
)
dev.off()

message("Wrote R audit tables to ", table_dir)
print(metrics)
