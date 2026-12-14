#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
usage <- paste(
  "Usage: Rscript --vanilla run_analysis.R",
  "<modeling|imputation-sensitivity> <as|cd|pb>",
  "<unimputed.xlsx> <new-output-dir> <workers> [--quick]"
)
if (!length(args) || identical(args, "--help")) {
  cat(usage, "\n")
  quit(status = 0L)
}
if (!length(args) %in% 5:6 ||
    !args[1] %in% c("modeling", "imputation-sensitivity") ||
    !tolower(args[2]) %in% c("as", "cd", "pb") ||
    (length(args) == 6L && args[6] != "--quick")) stop(usage)

entry <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
root <- dirname(normalizePath(entry, winslash = "/", mustWork = TRUE))
source(file.path(root, "R", "dependencies.R"), encoding = "UTF-8")

analysis <- args[1]
metal <- tolower(args[2])
input <- normalizePath(args[3], winslash = "/", mustWork = TRUE)
if (dir.exists(input) || tolower(tools::file_ext(input)) != "xlsx")
  stop("Supply an original, unimputed .xlsx workbook.")
workers <- suppressWarnings(as.integer(args[5]))
if (!grepl("^[1-9][0-9]*$", args[5]) || is.na(workers))
  stop("Workers must be a positive integer.")
quick <- length(args) == 6L
check_packages(analysis, workers)
if (file.exists(args[4]) || !dir.create(args[4], recursive = TRUE))
  stop("Choose a new output directory: ", args[4])
output <- normalizePath(args[4], winslash = "/", mustWork = TRUE)
scratch <- file.path(output, "tmp")
if (!dir.create(scratch)) stop("Could not create temporary directory: ", scratch)

module <- if (analysis == "modeling") "03_modeling" else "01_imputation"
code <- file.path(root, "analysis", module)
archived <- file.path(code, "run.R")
runner <- if (analysis == "modeling") file.path(code, "run_portable.R") else archived
runtime <- file.path(code, "server_runtime.R")
sheet <- Sys.getenv("LDH_SHEET", unset = "Sheet1")
outcome <- Sys.getenv("LDH_OUTCOME", unset = "RR")
article <- Sys.getenv("LDH_ARTICLE_COL", unset = "ID")
if (!article %in% c("ID", "Article_ID") || !outcome %in% c("RR", "IE"))
  stop("Use ID or Article_ID for publications and RR or IE for the outcome.")

manifest <- c(Analysis = analysis, Metal = metal, Input_Name = basename(input),
  Input_MD5 = unname(tools::md5sum(input)), Sheet = sheet, Outcome = outcome,
  Publication_Field = article, Workers_Requested = workers,
  Quick_Check = quick, R_Version = as.character(getRversion()))
write.csv(data.frame(Key = names(manifest), Value = unlist(manifest)),
          file.path(output, "run_manifest.csv"), row.names = FALSE)
write.csv(package_info(analysis, workers), file.path(output, "dependencies.csv"),
          row.names = FALSE)

Sys.setenv(TMPDIR = scratch, TMP = scratch, TEMP = scratch,
  LDH_METAL = metal, LDH_INPUT_FILE = input, LDH_OUTPUT_ROOT = output,
  LDH_SCRIPT_FILE = archived, LDH_RUNTIME_FILE = runtime,
  LDH_ARCHIVED_MODELING_FILE = archived,
  LDH_WORKERS = workers, LDH_REQUESTED_WORKERS = workers,
  LDH_EFFECTIVE_WORKERS_FILE = file.path(output, "modeling_workers.csv"),
  LDH_SHEET = sheet, LDH_OUTCOME = outcome, LDH_ARTICLE_COL = article,
  LDH_QUICK_CHECK = as.integer(quick), LDH_RESUME = "0",
  LDH_PARALLEL = as.integer(workers > 1L),
  LDH_PARALLEL_IMPUTATION = as.integer(workers > 1L),
  OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
  RCPP_PARALLEL_NUM_THREADS = "1")
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
log <- file.path(output, "run.log")
status <- system2(rscript, c("--vanilla", shQuote(runner)), stdout = log, stderr = log)
writeLines(paste("Exit status", status), file.path(output, "run_status.txt"))
if (!identical(as.integer(status), 0L)) stop("Analysis failed. See ", log)
cat("Completed. Outputs in", output, "\n")
