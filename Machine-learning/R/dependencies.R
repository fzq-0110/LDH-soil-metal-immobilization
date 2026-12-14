required_packages <- function(analysis, workers = 1L) {
  common <- c("readxl", "digest", "ggplot2")
  if (analysis == "imputation-sensitivity") {
    return(c(common, "mice", "openxlsx", "randomForest"))
  }
  model <- c("writexl", "caret", "recipes", "rBayesianOptimization",
    "randomForest", "xgboost", "gbm", "glmnet", "earth", "kernlab", "kknn",
    "dplyr", "tidyr", "fastshap")
  parallel <- if (workers > 1L) c("doParallel", "foreach")
  unique(c(common, model, parallel))
}

package_info <- function(analysis, workers) {
  packages <- required_packages(analysis, workers)
  version <- vapply(packages, function(p) as.character(utils::packageVersion(p)),
    character(1L))
  data.frame(Package = packages, Version = unname(version))
}

check_packages <- function(analysis, workers) {
  packages <- required_packages(analysis, workers)
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "),
    ". See README.md for installation.")
}
