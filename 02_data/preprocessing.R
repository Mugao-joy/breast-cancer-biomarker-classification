# Prepare the discovery and held-out expression matrices.
#
# The published matrix is already gene-median-centred on all 547 samples.
# This script does not centre it again. The only learned adjustment is
# gene-wise median imputation, estimated on the discovery samples and then
# applied to the held-out samples. Raw files are not modified.
#
# Run from the repository root after the Python audit:
#   Rscript 02_data/preprocessing.R

source_common <- function() {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  script_dir <- if (length(file_arg) == 1) {
    dirname(normalizePath(sub("^--file=", "", file_arg), winslash = "/", mustWork = TRUE))
  } else {
    normalizePath("02_data", winslash = "/", mustWork = TRUE)
  }
  source(file.path(script_dir, "r_common.R"))
}
source_common()

root <- project_root_from_script()
cfg <- load_project_config(root)
processed_dir <- file.path(root, "02_data", "processed")
dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)

inventory <- read.csv(
  file.path(root, cfg$python_tables_dir, "sample_inventory.csv"),
  stringsAsFactors = FALSE,
  colClasses = c(sample_type_code = "character")
)
message("Reading the raw expression matrix...")
raw <- read.delim(
  file.path(root, cfg$expression_path),
  check.names = FALSE,
  stringsAsFactors = FALSE,
  na.strings = c("", "NA", "NaN"),
  quote = ""
)
gene_symbols <- raw[[1]]
if (anyDuplicated(gene_symbols) > 0) {
  stop("Duplicate gene symbols in the raw expression matrix")
}
values <- as.matrix(raw[, -1, drop = FALSE])
storage.mode(values) <- "double"
rownames(values) <- gene_symbols
if (!setequal(colnames(values), inventory$sample_id)) {
  stop("Raw expression columns do not match the audit inventory")
}

metadata_columns <- c(
  "sample_id", "patient_id", "tissue_type", "sample_type_code", "plate",
  "pam50_label_raw", "pam50_label_standard", "sigclust_cluster",
  "inclusion_status", "exclusion_reason", "cohort"
)
write.csv(inventory[, metadata_columns], file.path(processed_dir, "sample_metadata.csv"), row.names = FALSE)

discovery_meta <- inventory[inventory$cohort == "discovery_train", , drop = FALSE]
heldout_meta <- inventory[inventory$cohort == "heldout_test", , drop = FALSE]
if (length(intersect(discovery_meta$patient_id, heldout_meta$patient_id)) > 0) {
  stop("Discovery and held-out metadata share a patient")
}
write.csv(discovery_meta[, metadata_columns], file.path(processed_dir, "discovery_metadata.csv"), row.names = FALSE)
write.csv(heldout_meta[, metadata_columns], file.path(processed_dir, "heldout_metadata.csv"), row.names = FALSE)

discovery <- values[, discovery_meta$sample_id, drop = FALSE]
heldout <- values[, heldout_meta$sample_id, drop = FALSE]
missing_fraction <- rowMeans(is.na(discovery))
gene_median <- apply(discovery, 1, median, na.rm = TRUE)
threshold <- as.numeric(cfg$discovery_missing_fraction_exclude)
exclude <- missing_fraction > threshold | !is.finite(gene_median)
excluded_genes <- data.frame(
  gene_symbol = rownames(discovery)[exclude],
  discovery_missing_fraction = missing_fraction[exclude],
  reason = ifelse(
    !is.finite(gene_median[exclude]),
    "no observed discovery values",
    "discovery missing fraction above the configured threshold"
  ),
  stringsAsFactors = FALSE
)
write.csv(excluded_genes, file.path(processed_dir, "genes_excluded_for_missingness.csv"), row.names = FALSE)

keep <- !exclude
discovery_kept <- discovery[keep, , drop = FALSE]
heldout_kept <- heldout[keep, , drop = FALSE]
medians <- gene_median[keep]

impute_with_discovery_medians <- function(mat, medians) {
  missing_cells <- which(is.na(mat), arr.ind = TRUE)
  if (nrow(missing_cells) > 0) {
    mat[missing_cells] <- medians[missing_cells[, 1]]
  }
  if (anyNA(mat)) {
    stop("Imputation left missing values")
  }
  mat
}

discovery_imputed <- impute_with_discovery_medians(discovery_kept, medians)
heldout_imputed <- impute_with_discovery_medians(heldout_kept, medians)
write.csv(
  data.frame(gene_symbol = names(medians), discovery_median = as.numeric(medians)),
  file.path(processed_dir, "discovery_imputation_medians.csv"),
  row.names = FALSE
)

write_matrix <- function(mat, path) {
  write.table(mat, path, sep = "\t", quote = FALSE, col.names = NA)
}

write_matrix(discovery_imputed, file.path(processed_dir, "discovery_expression.tsv"))
write_matrix(heldout_imputed, file.path(processed_dir, "heldout_expression.tsv"))

candidates <- read.csv(file.path(root, cfg$biomarkers_path), stringsAsFactors = FALSE)
missing_candidates <- setdiff(candidates$gene_symbol, rownames(discovery_imputed))
if (length(missing_candidates) > 0) {
  stop("Candidate genes absent after preprocessing: ", paste(missing_candidates, collapse = ", "))
}
write_matrix(discovery_imputed[candidates$gene_symbol, , drop = FALSE], file.path(processed_dir, "discovery_candidates.tsv"))
write_matrix(heldout_imputed[candidates$gene_symbol, , drop = FALSE], file.path(processed_dir, "heldout_candidates.tsv"))

included_ids <- inventory$sample_id[inventory$inclusion_status == "included"]
included_gene_medians <- apply(values[, included_ids, drop = FALSE], 1, median, na.rm = TRUE)
log_rows <- data.frame(
  item = c(
    "n_discovery_samples",
    "n_heldout_samples",
    "n_genes_input",
    "n_genes_retained",
    "n_genes_excluded",
    "n_discovery_values_imputed",
    "n_heldout_values_imputed",
    "max_abs_gene_median_on_included_samples_before_imputation",
    "recentred",
    "imputation"
  ),
  value = c(
    ncol(discovery_imputed),
    ncol(heldout_imputed),
    nrow(values),
    nrow(discovery_imputed),
    sum(exclude),
    sum(is.na(discovery_kept)),
    sum(is.na(heldout_kept)),
    max(abs(included_gene_medians[is.finite(included_gene_medians)])),
    "no",
    "gene median estimated on discovery samples and applied to discovery and held-out samples"
  ),
  stringsAsFactors = FALSE
)
write.csv(log_rows, file.path(processed_dir, "preprocessing_log.csv"), row.names = FALSE)
print(log_rows)
message("Wrote processed matrices to ", processed_dir)
