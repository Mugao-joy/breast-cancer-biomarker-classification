# Multinomial logistic regression in R on the same discovery folds as Python.
# The held-out cohort is not read.
#
# Run after 05_statistical_model/baseline_models.py:
#   Rscript 05_statistical_model/logistic_regression.R

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- if (length(file_arg) == 1) {
  dirname(normalizePath(sub("^--file=", "", file_arg), winslash = "/", mustWork = TRUE))
} else {
  normalizePath("05_statistical_model", winslash = "/", mustWork = TRUE)
}
source(file.path(dirname(script_dir), "02_data", "r_common.R"))
library(nnet)

root <- project_root_from_script()
result_dir <- file.path(root, "05_statistical_model", "results")
expr <- t(read_expression_tsv(file.path(root, "02_data", "processed", "discovery_candidates.tsv")))
folds <- read.csv(file.path(result_dir, "discovery_folds.csv"), stringsAsFactors = FALSE)
if (!identical(rownames(expr), folds$sample_id)) {
  expr <- expr[folds$sample_id, , drop = FALSE]
}
folds$subtype <- factor(folds$subtype, levels = analysis_subtype_levels)
predictions <- character(nrow(folds))
fold_scores <- list()
for (fold in sort(unique(folds$fold))) {
  test_rows <- folds$fold == fold
  train <- data.frame(subtype = folds$subtype[!test_rows], expr[!test_rows, , drop = FALSE], check.names = FALSE)
  frequencies <- table(train$subtype)
  weights <- as.numeric(1 / frequencies[train$subtype])
  weights <- weights / mean(weights)
  fitted <- multinom(subtype ~ ., data = train, weights = weights, trace = FALSE, maxit = 300)
  predicted <- predict(fitted, newdata = data.frame(expr[test_rows, , drop = FALSE], check.names = FALSE))
  predictions[test_rows] <- as.character(predicted)
  actual <- folds$subtype[test_rows]
  fold_scores[[as.character(fold)]] <- data.frame(
    fold = fold,
    accuracy = mean(predicted == actual),
    stringsAsFactors = FALSE
  )
}
out <- data.frame(
  sample_id = folds$sample_id,
  actual = as.character(folds$subtype),
  predicted = predictions,
  stringsAsFactors = FALSE
)
write.csv(out, file.path(result_dir, "r_multinom_oof_predictions.csv"), row.names = FALSE)
write.csv(do.call(rbind, fold_scores), file.path(result_dir, "r_multinom_fold_accuracy.csv"), row.names = FALSE)
classes <- analysis_subtype_levels
confusion <- as.data.frame.matrix(table(Actual = factor(out$actual, levels = classes), Predicted = factor(out$predicted, levels = classes)))
write.csv(confusion, file.path(result_dir, "r_multinom_oof_confusion.csv"))
per_class <- data.frame(
  subtype = classes,
  recall = diag(as.matrix(confusion)) / rowSums(confusion),
  stringsAsFactors = FALSE
)
write.csv(per_class, file.path(result_dir, "r_multinom_recall.csv"), row.names = FALSE)
message("R multinomial out-of-fold accuracy: ", mean(out$actual == out$predicted))
print(per_class)
