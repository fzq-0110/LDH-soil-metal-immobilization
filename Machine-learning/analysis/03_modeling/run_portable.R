# Launch the unmodified 03 archive with its historically available model set.
script <- Sys.getenv("LDH_ARCHIVED_MODELING_FILE")
if (!file.exists(script)) stop("Archived modeling script is missing.")
expressions <- parse(script, encoding = "UTF-8")

run_sensitivity_with_error_log <- function(expression) {
  original <- get("predict_fit", envir = .GlobalEnv)
  failures <- list()
  guarded_prediction <- function(fit, newdata) {
    tryCatch({
      if (inherits(fit, "train") && inherits(fit$finalModel, "try-error"))
        stop(paste(as.character(fit$finalModel), collapse = " "))
      original(fit, newdata)
    }, error = function(error) {
      key_only <- get0("ft", envir = .GlobalEnv, inherits = FALSE)
      strategy <- if (!is.null(key_only) && identical(fit, key_only)) {
        "KeyVariablesObservedOnly"
      } else {
        get0("strat", envir = .GlobalEnv, inherits = FALSE, ifnotfound = "unknown")
      }
      fold <- get0("j", envir = .GlobalEnv, inherits = FALSE, ifnotfound = NA_integer_)
      failures[[length(failures) + 1L]] <<- data.frame(Strategy = strategy,
        Fold = fold, Validation_Rows = nrow(newdata), Error = conditionMessage(error))
      logmsg("SECTION08 prediction failed: ", strategy, " fold=", fold, " ",
             conditionMessage(error))
      rep(NA_real_, nrow(newdata))
    })
  }

  assign("predict_fit", guarded_prediction, envir = .GlobalEnv)
  on.exit(assign("predict_fit", original, envir = .GlobalEnv))
  eval(expression, envir = .GlobalEnv)
  if (length(failures))
    write_csv(do.call(rbind, failures), "08_Imputation_Sensitivity_FailedFolds.csv")
}

for (expression in expressions) {
  is_sensitivity <- is.call(expression) && identical(expression[[1]], as.name("if")) &&
    identical(expression[[2]], quote(CFG$run_imputation_sensitivity))
  if (is_sensitivity) {
    run_sensitivity_with_error_log(expression)
  } else {
    eval(expression, envir = .GlobalEnv)
  }
  if (is.call(expression) && identical(expression[[1]], as.name("source")) &&
      identical(expression[[2]], as.name("runtime_file")) && Sys.getenv("LDH_WORKERS") == "1") {
    LDH_start_parallel <- LDH_start_parallel_base
  }
  if (is.call(expression) && identical(expression[[1]], as.name("<-")) &&
      identical(expression[[2]], as.name("CFG"))) {
    # LightGBM was skipped in the three archived runs because it was unavailable.
    CFG$models <- setdiff(CFG$models, "LightGBM")
  }
}
