# Shared readers. Later stages source this file so they use one project root,
# one config parser, and one subtype order.

find_project_root <- function(start) {
  candidate <- normalizePath(start, winslash = "/", mustWork = TRUE)
  repeat {
    config_path <- file.path(candidate, "02_data", "config", "analysis.yaml")
    if (file.exists(config_path)) {
      return(candidate)
    }
    parent <- dirname(candidate)
    if (identical(parent, candidate)) {
      stop("Could not find 02_data/config/analysis.yaml from ", start)
    }
    candidate <- parent
  }
}

project_root_from_script <- function() {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg) == 1) {
    script_path <- normalizePath(sub("^--file=", "", file_arg), winslash = "/", mustWork = TRUE)
    return(find_project_root(dirname(script_path)))
  }
  find_project_root(getwd())
}

read_flat_yaml <- function(path) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  lines <- lines[!grepl("^\\s*#", lines)]
  lines <- trimws(lines)
  lines <- lines[nzchar(lines)]
  keys <- sub(":.*", "", lines)
  values <- sub("^[^:]+:\\s*", "", lines)
  values <- sub("\\s+#.*$", "", values)
  values <- sub('^"(.*)"$', "\\1", values)
  stats::setNames(as.list(values), keys)
}

load_project_config <- function(root) {
  read_flat_yaml(file.path(root, "02_data", "config", "analysis.yaml"))
}

subtype_colors <- c(
  "Luminal A" = "#0072B2",
  "Luminal B" = "#56B4E9",
  "HER2-enriched" = "#CC79A7",
  "Basal-like" = "#D55E00",
  "Normal-like" = "#009E73"
)

analysis_subtype_levels <- c("Luminal A", "Luminal B", "HER2-enriched", "Basal-like")

read_expression_tsv <- function(path) {
  table <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, row.names = 1)
  values <- suppressWarnings(as.numeric(as.matrix(table)))
  if (anyNA(values)) {
    stop("Non-numeric expression values in ", path)
  }
  matrix(values, nrow = nrow(table), dimnames = dimnames(table))
}

read_metadata <- function(path) {
  meta <- read.csv(path, stringsAsFactors = FALSE, colClasses = c(sample_type_code = "character"))
  meta$pam50_label_standard <- factor(meta$pam50_label_standard, levels = analysis_subtype_levels)
  meta
}

save_png_pdf <- function(stem, width, height, draw) {
  png(paste0(stem, ".png"), width = width, height = height, units = "in", res = 300)
  draw()
  dev.off()
  pdf(paste0(stem, ".pdf"), width = width, height = height)
  draw()
  dev.off()
}
