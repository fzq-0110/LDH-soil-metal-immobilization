# Joint publication-level bootstrap for APD and PV.
# Historical response field RR represents IE; internal identifiers are kept for compatibility.
# See README.md for original settings, input requirements, and execution sequence.

# Standalone addon. Original functions copied verbatim from both supplied scripts.
# No original top-level analysis is executed.

analyze_numeric_variables <- function(data, numeric_vars, target_var,
                                      loess_span = 0.75,
                                      loess_peak_threshold = 0.75,
                                      wkde_n = 512,
                                      wkde_central_mass = 0.85) {

  results <- list()

  for (var in numeric_vars) {
    cat(sprintf("  Analyzing variable: %s\n", var))

    temp_data <- data[!is.na(data[[var]]) & !is.na(data[[target_var]]), ]

    if (nrow(temp_data) < 10) {
      cat(sprintf("    Warning: %s has fewer than 10 valid observations; skipping\n", var))
      next
    }

    loess_results <- perform_loess_analysis(
      temp_data, var, target_var,
      peak_threshold = loess_peak_threshold,
      span = loess_span
    )

    wkde_results <- perform_weighted_kde_analysis(
      temp_data, var, target_var,
      n = wkde_n,
      central_mass = wkde_central_mass
    )

    basic_stats <- list(
      mean = mean(temp_data[[var]], na.rm = TRUE),
      median = median(temp_data[[var]], na.rm = TRUE),
      sd = sd(temp_data[[var]], na.rm = TRUE),
      min = min(temp_data[[var]], na.rm = TRUE),
      max = max(temp_data[[var]], na.rm = TRUE),
      n = nrow(temp_data)
    )

    final_range <- compute_final_optimal_range(
      data = temp_data,
      var = var,
      target_var = target_var,
      loess_results = loess_results,
      wkde_results = wkde_results
    )

    results[[var]] <- list(
      loess_analysis = loess_results,
      wkde_analysis = wkde_results,
      basic_stats = basic_stats,
      final_optimal_range = final_range
    )
  }

  return(results)
}

compute_final_optimal_range <- function(data, var, target_var,
                                        loess_results, wkde_results) {

  ranges <- list()

  if (!is.null(loess_results) &&
      is.finite(loess_results$optimal_range_start) &&
      is.finite(loess_results$optimal_range_end) &&
      loess_results$optimal_range_start >= 0 &&
      loess_results$optimal_range_end >= 0 &&
      loess_results$optimal_range_start <= loess_results$optimal_range_end) {
    ranges[["LOESS"]] <- c(loess_results$optimal_range_start, loess_results$optimal_range_end)
  }

  if (!is.null(wkde_results) &&
      is.finite(wkde_results$optimal_range_start) &&
      is.finite(wkde_results$optimal_range_end) &&
      wkde_results$optimal_range_start >= 0 &&
      wkde_results$optimal_range_end >= 0 &&
      wkde_results$optimal_range_start <= wkde_results$optimal_range_end) {
    ranges[["WKDE"]] <- c(wkde_results$optimal_range_start, wkde_results$optimal_range_end)
  }

  if (length(ranges) == 0) {
    return(list(
      union_min = NA_real_, union_max = NA_real_, union_intervals = NA_character_,
      top_intervals = NA_character_,
      final_min = NA_real_, final_max = NA_real_,
      support_count = 0, strategy = "NO_DATA",
      sources = NA_character_,
      rr_min = NA_real_, rr_q25 = NA_real_, rr_median = NA_real_,
      rr_mean = NA_real_, rr_q75 = NA_real_, rr_max = NA_real_,
      n_union = 0, n_top25 = 0,
      top_pct_used = NA_real_,
      rr_threshold_used = NA_real_
    ))
  }

  mat <- do.call(rbind, ranges)
  colnames(mat) <- c("start", "end")
  mat <- mat[order(mat[, "start"]), , drop = FALSE]

  union_min <- min(mat[, "start"], na.rm = TRUE)
  union_max <- max(mat[, "end"], na.rm = TRUE)

  merged <- list()
  cur_start <- mat[1, "start"]
  cur_end <- mat[1, "end"]
  if (nrow(mat) > 1) {
    for (i in 2:nrow(mat)) {
      s <- mat[i, "start"]
      e <- mat[i, "end"]

      if (s <= cur_end) {
        cur_end <- max(cur_end, e)
      } else {
        merged[[length(merged) + 1]] <- c(cur_start, cur_end)
        cur_start <- s
        cur_end <- e
      }
    }
  }
  merged[[length(merged) + 1]] <- c(cur_start, cur_end)

  union_intervals <- paste(
    vapply(merged, function(z) sprintf("%.6f-%.6f", z[1], z[2]), character(1)),
    collapse = "; "
  )

  x <- data[[var]]
  y <- data[[target_var]]
  ok <- is.finite(x) & is.finite(y)
  in_union <- rep(FALSE, length(x))
  for (seg in merged) {
    in_union <- in_union | (x >= seg[1] & x <= seg[2])
  }
  idx_union <- which(ok & in_union)

  if (length(idx_union) == 0) {
    return(list(
      union_min = as.numeric(union_min),
      union_max = as.numeric(union_max),
      union_intervals = union_intervals,
      top_intervals = NA_character_,
      final_min = NA_real_, final_max = NA_real_,
      support_count = length(ranges),
      strategy = "UNION_NO_DATA",
      sources = paste(names(ranges), collapse = ","),
      rr_min = NA_real_, rr_q25 = NA_real_, rr_median = NA_real_,
      rr_mean = NA_real_, rr_q75 = NA_real_, rr_max = NA_real_,
      n_union = 0, n_top25 = 0,
      top_pct_used = NA_real_,
      rr_threshold_used = NA_real_
    ))
  }

  rr_union <- data[[target_var]][idx_union]
  var_union <- data[[var]][idx_union]

  n_union <- length(rr_union)
  top_pct_used <- if (n_union < 30) 0.40 else 0.25
  rr_quantile_cut <- 1 - top_pct_used

  rr_threshold <- stats::quantile(rr_union, rr_quantile_cut, na.rm = TRUE, type = 7)

  idx_top <- which(rr_union >= rr_threshold)
  var_top <- var_union[idx_top]
  rr_top <- rr_union[idx_top]

  top_intervals <- NA_character_
  if (length(var_top) > 0) {
    top_segs <- list()
    for (seg in merged) {
      in_seg <- var_top >= seg[1] & var_top <= seg[2]
      if (any(in_seg)) {
        top_segs[[length(top_segs) + 1]] <- c(min(var_top[in_seg], na.rm = TRUE), max(var_top[in_seg], na.rm = TRUE))
      }
    }
    if (length(top_segs) > 0) {
      top_intervals <- paste(
        vapply(top_segs, function(z) sprintf("%.6f-%.6f", z[1], z[2]), character(1)),
        collapse = "; "
      )
    }
  }

  if (length(var_top) > 0) {
    final_min <- min(var_top, na.rm = TRUE)
    final_max <- max(var_top, na.rm = TRUE)
    strategy <- if (isTRUE(all.equal(top_pct_used, 0.40))) "UNION_TOP40PCT" else "UNION_TOP25PCT"
  } else {
    final_min <- union_min
    final_max <- union_max
    strategy <- "UNION_FALLBACK"
  }

  rr_min <- if (length(rr_top)) min(rr_top, na.rm = TRUE) else NA_real_
  rr_q25 <- if (length(rr_top)) stats::quantile(rr_top, 0.25, na.rm = TRUE, type = 7) else NA_real_
  rr_median <- if (length(rr_top)) stats::median(rr_top) else NA_real_
  rr_mean <- if (length(rr_top)) mean(rr_top) else NA_real_
  rr_q75 <- if (length(rr_top)) stats::quantile(rr_top, 0.75, na.rm = TRUE, type = 7) else NA_real_
  rr_max <- if (length(rr_top)) max(rr_top) else NA_real_

  return(list(
    union_min = as.numeric(union_min),
    union_max = as.numeric(union_max),
    union_intervals = union_intervals,
    top_intervals = top_intervals,
    final_min = as.numeric(final_min),
    final_max = as.numeric(final_max),
    support_count = length(ranges),
    strategy = strategy,
    sources = paste(names(ranges), collapse = ","),
    rr_min = as.numeric(rr_min),
    rr_q25 = as.numeric(rr_q25),
    rr_median = as.numeric(rr_median),
    rr_mean = as.numeric(rr_mean),
    rr_q75 = as.numeric(rr_q75),
    rr_max = as.numeric(rr_max),
    n_union = n_union,

    n_top25 = length(rr_top),
    top_pct_used = as.numeric(top_pct_used),
    rr_threshold_used = as.numeric(rr_threshold)
  ))
}

perform_loess_analysis <- function(data, var, target_var, peak_threshold = 0.75, span = 0.75) {
  tryCatch({

    loess_model <- loess(as.formula(paste(target_var, "~", var)), data = data, span = span)

    var_range <- seq(min(data[[var]], na.rm = TRUE), max(data[[var]], na.rm = TRUE), length.out = 200)
    predictions <- predict(loess_model, newdata = data.frame(setNames(list(var_range), var)))

    pred_data <- data.frame(x = var_range, y = as.numeric(predictions))
    pred_data <- pred_data[is.finite(pred_data$y) & is.finite(pred_data$x), , drop = FALSE]

    peak_y <- max(pred_data$y, na.rm = TRUE)
    peak_x <- pred_data$x[which.max(pred_data$y)]

    optimal_subset <- pred_data[pred_data$y >= peak_y * peak_threshold, , drop = FALSE]
    optimal_range_start <- suppressWarnings(min(optimal_subset$x, na.rm = TRUE))
    optimal_range_end <- suppressWarnings(max(optimal_subset$x, na.rm = TRUE))

    in_pred <- pred_data$x >= optimal_range_start & pred_data$x <= optimal_range_end
    pred_rr <- pred_data$y[in_pred & is.finite(pred_data$y)]
    pred_rr_min <- if (length(pred_rr)) min(pred_rr, na.rm = TRUE) else NA
    pred_rr_median <- if (length(pred_rr)) median(pred_rr, na.rm = TRUE) else NA
    pred_rr_mean <- if (length(pred_rr)) mean(pred_rr, na.rm = TRUE) else NA
    pred_rr_max <- if (length(pred_rr)) max(pred_rr, na.rm = TRUE) else NA

    in_obs <- data[[var]] >= optimal_range_start & data[[var]] <= optimal_range_end
    obs_rr_vec <- data[[target_var]][in_obs & is.finite(data[[target_var]])]
    obs_rr_min <- if (length(obs_rr_vec)) min(obs_rr_vec, na.rm = TRUE) else NA
    obs_rr_median <- if (length(obs_rr_vec)) median(obs_rr_vec, na.rm = TRUE) else NA
    obs_rr_mean <- if (length(obs_rr_vec)) mean(obs_rr_vec, na.rm = TRUE) else NA
    obs_rr_max <- if (length(obs_rr_vec)) max(obs_rr_vec, na.rm = TRUE) else NA
    obs_rr_n <- sum(!is.na(obs_rr_vec))

    return(list(
      loess_span = span,
      loess_peak_threshold = peak_threshold,
      peak_variable_value = peak_x,
      peak_effect_value = peak_y,
      optimal_range_start = optimal_range_start,
      optimal_range_end = optimal_range_end,
      predictions = pred_data,

      pred_rr_in_range_min = pred_rr_min,
      pred_rr_in_range_median = pred_rr_median,
      pred_rr_in_range_mean = pred_rr_mean,
      pred_rr_in_range_max = pred_rr_max,
      obs_rr_in_range_min = obs_rr_min,
      obs_rr_in_range_median = obs_rr_median,
      obs_rr_in_range_mean = obs_rr_mean,
      obs_rr_in_range_max = obs_rr_max,
      obs_rr_in_range_n = obs_rr_n
    ))
  }, error = function(e) {
    cat(sprintf("    Warning: LOESS failed for %s: %s\n", var, e$message))
    return(NULL)
  })
}

perform_weighted_kde_analysis <- function(data, var, target_var, n = 512, central_mass = 0.85) {
  tryCatch({

    weights <- pmax(0, data[[target_var]])
    if (sum(weights, na.rm = TRUE) == 0) {
      stop("All weights are zero; weighted analysis unavailable")
    }

    kde <- density(data[[var]], weights = weights / sum(weights, na.rm = TRUE), na.rm = TRUE, n = n)

    mode_x <- kde$x[which.max(kde$y)]

    cum_density <- cumsum(kde$y) * (kde$x[2] - kde$x[1])
    alpha <- (1 - central_mass) / 2
    lower_bound_idx <- which.min(abs(cum_density - alpha))
    upper_bound_idx <- which.min(abs(cum_density - (1 - alpha)))

    optimal_range_start <- kde$x[lower_bound_idx]
    optimal_range_end <- kde$x[upper_bound_idx]

    in_obs <- data[[var]] >= optimal_range_start & data[[var]] <= optimal_range_end
    obs_rr_vec <- data[[target_var]][in_obs & is.finite(data[[target_var]])]
    obs_rr_min <- if (length(obs_rr_vec)) min(obs_rr_vec, na.rm = TRUE) else NA
    obs_rr_median <- if (length(obs_rr_vec)) median(obs_rr_vec, na.rm = TRUE) else NA
    obs_rr_mean <- if (length(obs_rr_vec)) mean(obs_rr_vec, na.rm = TRUE) else NA
    obs_rr_max <- if (length(obs_rr_vec)) max(obs_rr_vec, na.rm = TRUE) else NA
    obs_rr_n <- sum(!is.na(obs_rr_vec))

    return(list(
      wkde_n = n,
      wkde_central_mass = central_mass,
      mode_variable_value = mode_x,
      optimal_range_start = optimal_range_start,
      optimal_range_end = optimal_range_end,
      density_data = data.frame(x = kde$x, y = kde$y),

      obs_rr_in_range_min = obs_rr_min,
      obs_rr_in_range_median = obs_rr_median,
      obs_rr_in_range_mean = obs_rr_mean,
      obs_rr_in_range_max = obs_rr_max,
      obs_rr_in_range_n = obs_rr_n
    ))
  }, error = function(e) {
    cat(sprintf("    Warning: weighted KDE failed for %s: %s\n", var, e$message))
    return(NULL)
  })
}

addon_prepare_data <- function(input_path, sheet_name, target_var) {
  if (!file.exists(input_path)) stop("Input file not found: ", input_path)
  dat <- readxl::read_excel(input_path, sheet = sheet_name)
  dat <- as.data.frame(dat, check.names = FALSE)
  if (!target_var %in% names(dat)) stop("Response column not found: ", target_var)
  dat <- dat[!is.na(dat[[target_var]]), , drop = FALSE]

  for (col in names(dat)) {
    if (col == target_var) next
    if (is.character(dat[[col]]) || is.factor(dat[[col]])) {
      test_numeric <- suppressWarnings(as.numeric(as.character(dat[[col]])))
      if (length(test_numeric) > 0 && sum(!is.na(test_numeric)) / length(test_numeric) > 0.5) {
        dat[[col]] <- test_numeric
      } else {
        dat[[col]] <- as.factor(dat[[col]])
      }
    }
  }
  dat
}

addon_parse_intervals <- function(x) {
  empty <- matrix(numeric(0), ncol = 2, dimnames = list(NULL, c("Lower", "Upper")))
  if (length(x) == 0 || is.null(x) || is.na(x[1]) || !nzchar(trimws(as.character(x[1]))) || identical(trimws(as.character(x[1])), "NA")) return(empty)
  parts <- trimws(strsplit(as.character(x[1]), ";", fixed = TRUE)[[1]])
  out <- list()
  pattern <- "^\\s*([-+]?(?:[0-9]*\\.)?[0-9]+(?:[eE][-+]?[0-9]+)?)\\s*-\\s*([-+]?(?:[0-9]*\\.)?[0-9]+(?:[eE][-+]?[0-9]+)?)\\s*$"
  for (part in parts) {
    mm <- regmatches(part, regexec(pattern, part, perl = TRUE))[[1]]
    if (length(mm) == 3) {
      lo <- suppressWarnings(as.numeric(mm[2]))
      hi <- suppressWarnings(as.numeric(mm[3]))
      if (is.finite(lo) && is.finite(hi) && lo <= hi) out[[length(out) + 1]] <- c(lo, hi)
    }
  }
  if (length(out) == 0) return(empty)
  ans <- do.call(rbind, out)
  colnames(ans) <- c("Lower", "Upper")
  ans
}

addon_intersect_interval_sets <- function(a, b) {
  empty <- matrix(numeric(0), ncol = 2, dimnames = list(NULL, c("Lower", "Upper")))
  if (is.null(a) || is.null(b) || nrow(a) == 0 || nrow(b) == 0) return(empty)
  out <- list()
  for (i in seq_len(nrow(a))) {
    for (j in seq_len(nrow(b))) {
      lo <- max(a[i, 1], b[j, 1])
      hi <- min(a[i, 2], b[j, 2])
      if (is.finite(lo) && is.finite(hi) && lo < hi) out[[length(out) + 1]] <- c(lo, hi)
    }
  }
  if (length(out) == 0) return(empty)
  z <- do.call(rbind, out)
  z <- z[order(z[, 1]), , drop = FALSE]
  colnames(z) <- c("Lower", "Upper")
  z
}

# ===================== NEW: joint publication bootstrap =====================
# User settings: use the exact non-imputed soil datasets used for Table S20.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript 03_joint_publication_bootstrap.R input results/joint_bootstrap")
DATA_DIR <- args[1]
INPUT_FILES <- c(As=file.path(DATA_DIR,"as-soil_only.xlsx"),
                 Cd=file.path(DATA_DIR,"cd-soil_only.xlsx"),
                 Pb=file.path(DATA_DIR,"pb-soil_only.xlsx"))
OUTPUT_ROOT <- args[2]
B <- 1000L                 # Change to 50L for a technical smoke test only.
SEED <- 42L
MIN_VALID_RATE <- 0.80
ADDON_ID_COL <- "ID"
METALS <- c("As", "Cd", "Pb")
VARS <- c(APD="Average_Pore_Diameter", PV="Pore_Volume")
stopifnot(B >= 1L, all(names(INPUT_FILES) == METALS))
for (pkg in c("readxl", "writexl")) {
  if (!requireNamespace(pkg, quietly=TRUE)) install.packages(pkg)
}
if (!all(file.exists(INPUT_FILES))) stop("Missing input file(s): ", paste(INPUT_FILES[!file.exists(INPUT_FILES)], collapse="; "))
run_dir <- file.path(OUTPUT_ROOT, paste0("B", B, "_", format(Sys.time(), "%Y%m%d_%H%M%S")))
if (dir.exists(run_dir)) stop("Output folder already exists: ", run_dir)
dir.create(run_dir, recursive=TRUE)

# Same preprocessing as the original addon. Check publication IDs before sampling.
dat <- setNames(lapply(METALS, function(m) {
  d <- addon_prepare_data(INPUT_FILES[[m]], "Sheet1", "RR")
  if (!all(c(ADDON_ID_COL, "RR", unname(VARS)) %in% names(d))) stop(m, ": missing required columns")
  if (!all(vapply(d[c("RR", unname(VARS))], is.numeric, logical(1)))) stop(m, ": RR/APD/PV must be numeric")
  if ("HMs" %in% names(d) && any(tolower(trimws(as.character(d$HMs))) != tolower(m), na.rm=TRUE)) stop(m, ": HMs disagrees with file label")
  d <- d[is.finite(d$RR), , drop=FALSE]
  d$ID <- trimws(as.character(d$ID))
  if (any(is.na(d$ID) | !nzchar(d$ID))) stop(m, ": missing publication IDs; resolve before analysis")
  d
}), METALS)
ids <- sort(unique(unlist(lapply(dat, function(d) d$ID), use.names=FALSE)))
K <- length(ids)
if (K < 2L) stop("Too few publications")
# Same ID must mean the same publication in all three inputs. Never renumber by metal.
# For the teacher's requested full-pool design, all publications with valid IE are eligible,
# including those with missing APD/PV. Filter predictors AFTER cluster sampling.
index <- lapply(dat, function(d) split(seq_len(nrow(d)), factor(d$ID, levels=ids), drop=FALSE))
base_counts <- expand.grid(Metal=METALS, Predictor=names(VARS), stringsAsFactors=FALSE)
base_counts$n <- base_counts$k <- NA_integer_
base_counts$Top_Intervals <- NA_character_
base_counts$Expected_n <- c(100L,331L,87L,113L,356L,102L)
base_counts$Expected_k <- c(10L,20L,11L,10L,22L,15L)
base_counts$Expected_range <- c("1.940000-8.454000","3.220000-33.360000","3.082000-10.990000",
                                "0.009000-0.250000","0.039000-0.519000","0.018000-0.362900")

# Run the OLD algorithm with the same settings and valid-top rule.
fit_one <- function(d, v) {
  d <- d[is.finite(d[[v]]) & is.finite(d$RR), , drop=FALSE]
  ans <- list(n=nrow(d), k=length(unique(d$ID)), status="Resample_failed_or_too_small",
              top=NA_character_, strategy=NA_character_, lower=NA_real_, upper=NA_real_, warnings=0L,
              message=NA_character_)
  if (nrow(d) < 10L) return(ans)
  fit <- NULL
  # Collect fitting warnings and errors without flooding the console.
  invisible(capture.output(fit <- tryCatch(withCallingHandlers(
    analyze_numeric_variables(data=d, numeric_vars=v, target_var="RR",
                              loess_span=0.75, loess_peak_threshold=0.75,
                              wkde_n=512, wkde_central_mass=0.85),
    warning=function(w) { ans$warnings <<- ans$warnings + 1L; invokeRestart("muffleWarning") }),
    error=function(e) { ans$message <<- conditionMessage(e); NULL })))
  fr <- fit[[v]]$final_optimal_range
  if (is.null(fr)) { ans$status <- "Model_failed"; return(ans) }
  ans$top <- fr$top_intervals
  ans$strategy <- fr$strategy
  ans$lower <- fr$final_min
  ans$upper <- fr$final_max
  valid <- is.finite(fr$final_min) && is.finite(fr$final_max) &&
    fr$strategy %in% c("UNION_TOP25PCT", "UNION_TOP40PCT") && nrow(addon_parse_intervals(fr$top_intervals)) > 0L
  ans$status <- if (valid) "Valid_Top_range" else "No_valid_Top_range"
  ans
}

# Original-range reproduction is a gate, not a change to the original estimates.
for (i in seq_len(nrow(base_counts))) {
  a <- fit_one(dat[[base_counts$Metal[i]]], VARS[[base_counts$Predictor[i]]])
  base_counts$n[i] <- a$n; base_counts$k[i] <- a$k; base_counts$Top_Intervals[i] <- a$top
}
base_counts$Match <- with(base_counts, n==Expected_n & k==Expected_k & Top_Intervals==Expected_range)
write.csv(base_counts, file.path(run_dir,"Baseline_Check.csv"), row.names=FALSE, fileEncoding="UTF-8")
print(base_counts)
if (!all(!is.na(base_counts$Match) & base_counts$Match)) stop("Baseline differs from previous Table S20. Check data versions and R settings; see Baseline_Check.csv.")

# Publication coverage audit (including pairwise and triple shared IDs).
coverage <- data.frame(Article_ID=ids, stringsAsFactors=FALSE)
for (m in METALS) {
  d <- dat[[m]]
  coverage[[paste0(m,"_All")]] <- as.integer(table(factor(d$ID,levels=ids)))
  for (p in names(VARS)) coverage[[paste0(m,"_",p)]] <- as.integer(table(factor(d$ID[is.finite(d[[VARS[[p]]]])],levels=ids)))
}
coverage_summary <- do.call(rbind,lapply(c("All",names(VARS)),function(p){
  z <- coverage[paste0(METALS,"_",p)] > 0L
  data.frame(Predictor=p, As=sum(z[,1]), Cd=sum(z[,2]), Pb=sum(z[,3]),
             Union=sum(rowSums(z)>0L), As_Cd=sum(z[,1]&z[,2]), As_Pb=sum(z[,1]&z[,3]),
             Cd_Pb=sum(z[,2]&z[,3]), All_three=sum(rowSums(z)==3L))
}))
print(coverage_summary)

# Fixed seed; generate ONE shared multiplicity vector per replicate.
# Same article draw is used for all metals and both predictors, including duplicates.
set.seed(SEED)
draws <- replicate(B, sample.int(K, size=K, replace=TRUE), simplify=FALSE)
draw_counts <- t(vapply(draws,function(x) tabulate(x,nbins=K),integer(K)))
colnames(draw_counts) <- paste0("ID_",ids)
stopifnot(all(rowSums(draw_counts)==K))
fit_detail <- vector("list",B*length(VARS)*length(METALS))
overlap_detail <- vector("list",B*length(VARS))
fi <- oi <- 0L
for (b in seq_len(B)) {
  # Preserve all selected rows and the multiplicity of every drawn publication.
  ds <- lapply(METALS,function(m) dat[[m]][unlist(index[[m]][draws[[b]]],use.names=FALSE), ,drop=FALSE])
  names(ds) <- METALS
  for (p in names(VARS)) {
    fits <- setNames(lapply(METALS,function(m) fit_one(ds[[m]],VARS[[p]])),METALS)
    for (m in METALS) {
      a <- fits[[m]]; fi <- fi+1L
      fit_detail[[fi]] <- data.frame(Replicate=b, Predictor=p, Variable=VARS[[p]], Metal=m,
                                     N_Resampled=a$n, N_Articles=a$k, Top_Intervals=a$top, Final_Min=a$lower,
                                     Final_Max=a$upper, Strategy=a$strategy, Status=a$status, Warning_Count=a$warnings,
                                     Error_Message=a$message, stringsAsFactors=FALSE)
    }
    valid <- all(vapply(fits,function(a) a$status=="Valid_Top_range",logical(1)))
    has_overlap <- NA; common_text <- NA_character_; width <- NA_real_
    if (valid) {
      mats <- lapply(fits,function(a) addon_parse_intervals(a$top))
      common <- addon_intersect_interval_sets(addon_intersect_interval_sets(mats$As,mats$Cd),mats$Pb)
      has_overlap <- nrow(common)>0L
      width <- if (has_overlap) sum(common[,2]-common[,1]) else 0
      if (has_overlap) common_text <- paste(sprintf("%.6f-%.6f",common[,1],common[,2]),collapse="; ")
    }
    oi <- oi+1L
    overlap_detail[[oi]] <- data.frame(Replicate=b,Predictor=p,Variable=VARS[[p]],
                                       Valid_Triplet=valid,Overlap=has_overlap,Common_Intervals=common_text,Common_Width=width,
                                       As_Status=fits$As$status,Cd_Status=fits$Cd$status,Pb_Status=fits$Pb$status,
                                       stringsAsFactors=FALSE)
  }
  if (b%%50L==0L || b==B) cat("Joint bootstrap:",b,"/",B,"\n")
}
fit_detail <- do.call(rbind,fit_detail)
overlap_detail <- do.call(rbind,overlap_detail)
summary <- do.call(rbind,lapply(names(VARS),function(p){
  z <- overlap_detail[overlap_detail$Predictor==p,]
  n <- sum(z$Valid_Triplet); x <- sum(z$Overlap %in% TRUE)
  ci <- if(n>0L) stats::binom.test(x,n)$conf.int else c(NA_real_,NA_real_)
  data.frame(Predictor=p,Variable=VARS[[p]],Scheme="Joint_Publication_Cluster",B_Triplets=B,
             B_Valid_Triplets=n,Valid_Rate=n/B,N_Overlap=x,N_No_Overlap=n-x,N_Invalid=B-n,
             Overlap_Probability=if(n>0L) x/n else NA_real_,MonteCarlo_CI_2.5=ci[1],MonteCarlo_CI_97.5=ci[2],
             Status=if(n/B>=MIN_VALID_RATE) "Completed" else "Insufficient_valid_replicates")
}))
# Historical values from the previous Table S20-C, not recalculated or replaced.
old <- data.frame(Predictor=c("APD","APD","PV","PV"),Scheme=rep(c("Observation","Separate_Publication_Cluster"),2),
                  B_Triplets=1000L,B_Valid_Triplets=c(1000L,985L,1000L,995L),N_Overlap=c(876L,654L,983L,885L))
old$Overlap_Probability <- old$N_Overlap/old$B_Valid_Triplets
old$MonteCarlo_CI_2.5 <- mapply(function(x,n) binom.test(x,n)$conf.int[1],old$N_Overlap,old$B_Valid_Triplets)
old$MonteCarlo_CI_97.5 <- mapply(function(x,n) binom.test(x,n)$conf.int[2],old$N_Overlap,old$B_Valid_Triplets)
comparison <- rbind(old,summary[,names(old)])
config <- data.frame(Setting=c("B","Seed","Publication_pool","K","Predictor_filter","LOESS_span","LOESS_peak_threshold","WKDE_n","WKDE_central_mass","Valid_rate_flag","CI_interpretation","Input_As","Input_Cd","Input_Pb","R_version"),
                     Value=c(B,SEED,"Union of all valid-IE publication IDs across three metals",K,"After joint sampling",0.75,0.75,512,0.85,MIN_VALID_RATE,"Exact binomial Monte Carlo CI, conditional on valid triplets",INPUT_FILES, R.version.string), stringsAsFactors=FALSE)
write.csv(fit_detail,file.path(run_dir,"Joint_Range_Detail.csv"),row.names=FALSE,fileEncoding="UTF-8")
write.csv(overlap_detail,file.path(run_dir,"Joint_Overlap_Detail.csv"),row.names=FALSE,fileEncoding="UTF-8")
writexl::write_xlsx(list(Joint_Summary=summary,Comparison=comparison,Baseline_Check=base_counts,
                         Publication_Coverage=coverage_summary,Publication_IDs=coverage,Range_Detail=fit_detail,
                         Overlap_Detail=overlap_detail,Draw_Counts=data.frame(Replicate=seq_len(B),draw_counts,check.names=FALSE),Config=config),
                    file.path(run_dir,"Joint_Bootstrap_APD_PV.xlsx"))
writeLines(capture.output(sessionInfo()),file.path(run_dir,"SessionInfo.txt"))
print(summary); print(comparison)
cat("\nResults saved to: ",run_dir,"\n",sep="")
