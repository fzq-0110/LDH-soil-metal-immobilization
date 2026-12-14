# LDHs server helper: paths, reproducible CV RNG, parallel backend, timing, cache.
# This file is sourced by 01/02/03; R >= 4.3 recommended.

LDH_getenv <- function(name, default = "") {
  x <- Sys.getenv(name, unset = "")
  if (nzchar(x)) x else default
}
LDH_flag <- function(name, default = TRUE) {
  raw <- tolower(LDH_getenv(name, if (default) "true" else "false"))
  raw %in% c("1", "true", "yes", "on")
}
LDH_int <- function(name, default) {
  x <- suppressWarnings(as.integer(LDH_getenv(name, as.character(default))))
  if (length(x) != 1L || is.na(x) || x < 1L) as.integer(default) else x
}
LDH_file_path <- LDH_getenv("LDH_SCRIPT_FILE", "")
if (!nzchar(LDH_file_path)) {
  src_args <- grep("^--file=", commandArgs(trailingOnly=FALSE),value=TRUE)
  if (length(src_args)) LDH_file_path <- normalizePath(sub("^--file=", "",src_args[[1L]]),mustWork=FALSE)
}
LDH_resuming <- LDH_flag("LDH_RESUME", TRUE)
LDH_parallel_enabled <- LDH_flag("LDH_PARALLEL", TRUE)
LDH_cache_root <- ""
LDH_cache_signature <- ""
LDH_cluster <- NULL

LDH_log <- function(...) {
  z <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste0(..., collapse=""))
  cat(z, "\n")
  invisible(z)
}
LDH_time <- function(label, expr) {
  start <- proc.time()[["elapsed"]]
  LDH_log("START ", label)
  on.exit(LDH_log("END   ", label, " | elapsed_s=", round(proc.time()[["elapsed"]]-start, 2)))
  force(expr)
}
LDH_script_md5 <- function() {
  if (nzchar(LDH_file_path) && file.exists(LDH_file_path)) unname(tools::md5sum(LDH_file_path)) else "manual-source"
}
LDH_data_md5 <- function(path) {
  if (!file.exists(path)) stop("输入文件不存在: ", path)
  unname(tools::md5sum(path))
}
LDH_versions <- function(pkgs = c("caret", "recipes", "randomForest", "xgboost", "lightgbm", "rBayesianOptimization", "mice")) {
  vapply(pkgs, function(p) {
    if (requireNamespace(p, quietly=TRUE)) as.character(utils::packageVersion(p)) else "not_installed"
  }, character(1))
}
LDH_init_cache <- function(output_dir, input_file, configuration) {
  if (!requireNamespace("digest", quietly=TRUE)) {
    stop("需要 digest 包计算数据与配置指纹。请先运行 install.packages('digest')")
  }
  LDH_cache_root <<- file.path(output_dir, "_checkpoint_cache")
  dir.create(LDH_cache_root, recursive=TRUE, showWarnings=FALSE)
  LDH_cache_signature <<- digest::digest(list(
    input_md5=LDH_data_md5(input_file),
    script_md5=LDH_script_md5(),
    runtime_md5=if (nzchar(Sys.getenv("LDH_RUNTIME_FILE", "")) &&
                    file.exists(Sys.getenv("LDH_RUNTIME_FILE")))
                  unname(tools::md5sum(Sys.getenv("LDH_RUNTIME_FILE"))) else "manual-source",
    configuration=configuration,
    R_version=as.character(getRversion()),
    packages=LDH_versions(),
    implementation="LDH-server-20261122-v1"
  ), algo="xxhash64")
  LDH_log("Cache signature: ", LDH_cache_signature, " | resume=", LDH_resuming)
  invisible(LDH_cache_signature)
}
LDH_cache_path <- function(task) {
  if (!nzchar(LDH_cache_root) || !nzchar(LDH_cache_signature)) stop("必须先调用 LDH_init_cache()")
  task <- gsub("[^a-zA-Z0-9_.-]", "_", task)
  file.path(LDH_cache_root, paste0(LDH_cache_signature, "__", task, ".rds"))
}
LDH_cache_eval <- function(task, expr, validate = NULL) {
  path <- LDH_cache_path(task)
  if (LDH_resuming && file.exists(path)) {
    value <- tryCatch(readRDS(path), error=function(e) e)
    valid <- !inherits(value,"error") && (is.null(validate) || isTRUE(tryCatch(validate(value),error=function(e) FALSE)))
    if (valid) {
      LDH_log("RESUME ", task)
      return(value)
    }
    LDH_log("INVALID CACHE (recompute): ", task)
  }
  result <- LDH_time(task, force(expr))
  # Write atomically; incomplete files never count as a completed task.
  temp <- tempfile(pattern="ldh_cache_", tmpdir=dirname(path), fileext=".tmp")
  tryCatch({
    saveRDS(result, temp, compress=FALSE)
    if (!file.rename(temp, path)) stop("cannot atomically rename checkpoint")
  }, error=function(e) LDH_log("WARN checkpoint could not be saved for ", task, ": ", conditionMessage(e)))
  if (file.exists(temp)) unlink(temp)
  result
}
LDH_cv_seeds <- function(k, seed, n_models=512L) {
  # caret requires a fixed seed vector for EACH resample plus final fit.
  # Seed generation restores global RNG state; stable across worker count.
  prior <- if (exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)) get(".Random.seed", .GlobalEnv) else NULL
  on.exit({
    if (is.null(prior)) { if (exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)) rm(".Random.seed", envir=.GlobalEnv) }
    else assign(".Random.seed", prior, envir=.GlobalEnv)
  })
  set.seed(as.integer(seed) %% .Machine$integer.max)
  lapply(seq_len(as.integer(k)+1L), function(z) sample.int(.Machine$integer.max, n_models))
}
LDH_start_parallel <- function() {
  if (!LDH_parallel_enabled) {
    if (requireNamespace("foreach", quietly=TRUE)) foreach::registerDoSEQ()
    LDH_log("Parallel disabled by LDH_PARALLEL=0")
    return(invisible(FALSE))
  }
  if (!requireNamespace("doParallel", quietly=TRUE) || !requireNamespace("foreach", quietly=TRUE)) {
    LDH_log("Parallel backend unavailable: install doParallel and foreach. Continuing serially")
    return(invisible(FALSE))
  }
  sched <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "")))
  detected <- suppressWarnings(parallel::detectCores(logical=FALSE))
  cpu_limit <- if (is.finite(sched) && sched >= 1L) sched else if (is.finite(detected)) detected else 4L
  workers <- LDH_int("LDH_WORKERS", max(1L, min(4L,cpu_limit-1L)))
  workers <- max(1L, min(workers,cpu_limit))
  if (workers < 2L) {foreach::registerDoSEQ(); LDH_log("Single worker: sequential backend"); return(invisible(FALSE))}
  LDH_cluster <<- tryCatch(parallel::makePSOCKcluster(workers), error=function(e) {
    LDH_log("PSOCK startup failed (falling back to serial): ", conditionMessage(e)); NULL
  })
  if (is.null(LDH_cluster)) {foreach::registerDoSEQ(); return(invisible(FALSE))}
  doParallel::registerDoParallel(LDH_cluster)
  LDH_log("PSOCK parallel backend active, workers=", foreach::getDoParWorkers())
  invisible(TRUE)
}
LDH_stop_parallel <- function() {
  if (!is.null(LDH_cluster)) {
    try(parallel::stopCluster(LDH_cluster), silent=TRUE)
    LDH_cluster <<- NULL
  }
  if (requireNamespace("foreach", quietly=TRUE)) foreach::registerDoSEQ()
  invisible(NULL)
}
LDH_runtime_script_dir <- function() {
  x <- grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE)
  if (length(x)) dirname(normalizePath(sub("^--file=", "", x[[1L]]), mustWork=FALSE)) else getwd()
}

# Orchestration-only capacity fallback: preserve algorithms and per-fold RNG.
LDH_start_parallel_base <- LDH_start_parallel
LDH_start_parallel <- function() {
  initial <- LDH_int("LDH_WORKERS",64L)
  user_requested <- LDH_int("LDH_REQUESTED_WORKERS",64L)
  candidates <- unique(c(initial, if(initial>32L)32L else initial))
  for(w in candidates) {
    Sys.setenv(LDH_WORKERS=as.character(w))
    ans <- tryCatch(LDH_start_parallel_base(),error=function(e) {
      LDH_log("Worker pool ",w," startup error: ",conditionMessage(e));FALSE
    })
    effective <- if(requireNamespace("foreach",quietly=TRUE))foreach::getDoParWorkers() else 1L
    if(isTRUE(ans) && effective==w) {
      target <- Sys.getenv("LDH_EFFECTIVE_WORKERS_FILE",unset="")
      if(nzchar(target))utils::write.csv(data.frame(
        Metal=Sys.getenv("LDH_METAL"),Requested=user_requested,
        Attempt=w,Effective=effective,NativeThreads=1L,Time=as.character(Sys.time())),
        target,row.names=FALSE)
      LDH_log("CONFIRMED worker pool: requested=",user_requested," effective=",effective)
      return(invisible(TRUE))
    }
    LDH_stop_parallel()
    LDH_log("Pool startup did not achieve ",w," workers; trying next allowed capacity")
  }
  stop("Neither requested nor fallback worker pool could start; no silent serial execution")
}
