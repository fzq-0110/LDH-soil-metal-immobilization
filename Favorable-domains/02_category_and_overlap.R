# Revised categorical statistics, initial-pH repair and separate-ID overlap post-processing.
# Historical response field RR represents IE; internal identifiers are kept for compatibility.
# See README.md for original settings, input requirements, and execution sequence.

# =============================================================================

# =============================================================================

required_packages <- c("readxl", "dplyr", "ggplot2", "writexl",
                       "gridExtra", "scales", "RColorBrewer", "rlang", "multcompView")

for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg)
    library(pkg, character.only = TRUE)
  }
}

`%>%` <- dplyr::`%>%`
utils::globalVariables(c(
  "x", "y", "composite_score", "Variable", "Composite_Score",
  "mean_effect", "norm_effect", "norm_frequency",
  "CategoryOrder", "CompositeScore", "Enrichment_Ratio"
))

# =============================================================================

# =============================================================================

analyze_optimal_ranges <- function(input_path,
                                   output_dir = "results",
                                   sheet_name = "Imputed_Data",
                                   target_var = "RR",
                                   loess_span = 0.75,
                                   loess_peak_threshold = 0.75,
                                   wkde_n = 512,
                                   wkde_central_mass = 0.85,
                                   effect_weight = 0.7,
                                   freq_weight = 0.3,
                                   ...) {

  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }

  dots <- list(...)
  if (length(dots) > 0) {
    if ("threshold_values" %in% names(dots) || "quantiles" %in% names(dots)) {
      warning("Legacy threshold_values/quantiles are ignored.")
    }
  }

  cat("Reading data...\n")
  tryCatch({
    data <- readxl::read_excel(input_path, sheet = sheet_name)
  }, error = function(e) {
    stop(paste("Failed to read data:", e$message))
  })

  tryCatch({
    data <- dplyr::filter(data, !is.na(get(target_var)))

    for (col in names(data)) {
      if (col == target_var) next

      if (is.character(data[[col]]) || is.factor(data[[col]])) {

        test_numeric <- suppressWarnings(as.numeric(as.character(data[[col]])))

        if (sum(!is.na(test_numeric)) / length(test_numeric) > 0.5) {
          data[[col]] <- test_numeric
          cat(sprintf("  %s converted from character/factor to numeric\n", col))
        } else {

          data[[col]] <- as.factor(data[[col]])
        }
      }
    }
  }, error = function(e) {
    stop(paste("Data preprocessing failed:", e$message))
  })

  cat(sprintf("Loaded %d rows and %d columns\n", nrow(data), ncol(data)))

  numeric_vars <- names(data)[sapply(data, is.numeric) & names(data) != target_var]
  categorical_vars <- names(data)[sapply(data, function(x) is.factor(x) || is.character(x))]

  exclude_vars <- c("ID", "First Author", "Location")
  numeric_vars <- setdiff(numeric_vars, exclude_vars)
  categorical_vars <- setdiff(categorical_vars, exclude_vars)

  cat(sprintf("Detected %d numeric and %d categorical variables\n",
              length(numeric_vars), length(categorical_vars)))

  # ==========================================================================

  # ==========================================================================

  cat("Starting numeric analysis (LOESS + WKDE)...\n")
  numeric_results <- analyze_numeric_variables(
    data, numeric_vars, target_var,
    loess_span = loess_span,
    loess_peak_threshold = loess_peak_threshold,
    wkde_n = wkde_n,
    wkde_central_mass = wkde_central_mass
  )

  # ==========================================================================

  # ==========================================================================

  cat("Starting categorical analysis...\n")
  categorical_results <- analyze_categorical_variables(data, categorical_vars, target_var,
                                                       effect_weight, freq_weight)

  # ==========================================================================

  # ==========================================================================

  cat("Generating report...\n")
  tryCatch({
    generate_comprehensive_report(data, numeric_results, categorical_results, target_var, output_dir)
  }, error = function(e) {
    cat("Report generation failed:", e$message, "\n")
    cat("Skipping report generation...\n")
  })

  # ==========================================================================

  # ==========================================================================

  cat("Generating plots...\n")
  tryCatch({
    generate_visualizations(data, numeric_results, categorical_results,
                            target_var, output_dir)
  }, error = function(e) {
    cat("Plot generation failed:", e$message, "\n")
    cat("Skipping plot generation...\n")
  })

  cat(sprintf("Analysis complete. Results saved to: %s\n", output_dir))

  return(list(
    numeric_results = numeric_results,
    categorical_results = categorical_results,
    summary = list(
      n_observations = nrow(data),
      n_numeric_vars = length(numeric_vars),
      n_categorical_vars = length(categorical_vars),
      target_range = range(data[[target_var]], na.rm = TRUE)
    )
  ))
}

# =============================================================================

# =============================================================================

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

# =============================================================================

# =============================================================================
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

# =============================================================================

# =============================================================================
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

# =============================================================================

# =============================================================================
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

# =============================================================================

# =============================================================================

analyze_categorical_variables <- function(data, categorical_vars, target_var,
                                          effect_weight, freq_weight) {

  results <- list()

  data_clean <- data[is.finite(data[[target_var]]), ]

  if (nrow(data_clean) < 5) {
    cat("  Warning: insufficient valid observations; skipping categorical analysis\n")
    return(results)
  }

  for (var in categorical_vars) {
    cat(sprintf("  Analyzing variable: %s\n", var))

    all_valid <- data_clean[!is.na(data_clean[[var]]), ]
    n_pool <- nrow(all_valid)
    if (n_pool < 5) {
      cat(sprintf("    Warning: insufficient valid observations for %s; skipping\n", var))
      next
    }

    top_pct_used <- if (n_pool < 30) 0.40 else 0.25
    rr_quantile_cut <- 1 - top_pct_used
    rr_threshold <- stats::quantile(all_valid[[target_var]], rr_quantile_cut, na.rm = TRUE, type = 7)

    high_valid <- all_valid[is.finite(all_valid[[target_var]]) & all_valid[[target_var]] >= rr_threshold, ]
    cat(sprintf("    Pool: %d, high-IE subset (top %.0f%%): %d, IE threshold: %.4f\n",
                n_pool, top_pct_used * 100, nrow(high_valid), rr_threshold))

    if (nrow(high_valid) < 2) {
      cat(sprintf("    Warning: insufficient valid observations for %s; skipping\n", var))
      next
    }

    all_categories <- unique(as.character(all_valid[[var]]))

    enrichment_list <- vector("list", length(all_categories))

    for (i in seq_along(all_categories)) {
      cat_val <- all_categories[i]

      all_cat_idx <- which(as.character(all_valid[[var]]) == cat_val)
      all_cat_rr <- all_valid[[target_var]][all_cat_idx]
      all_cat_rr <- all_cat_rr[is.finite(all_cat_rr)]

      high_cat_idx <- which(as.character(high_valid[[var]]) == cat_val)
      high_cat_rr <- high_valid[[target_var]][high_cat_idx]
      high_cat_rr <- high_cat_rr[is.finite(high_cat_rr)]

      prop_all <- length(all_cat_idx) / nrow(all_valid)
      prop_high <- length(high_cat_idx) / nrow(high_valid)

      enrichment_ratio <- if (prop_all > 0) prop_high / prop_all else NA_real_

      mean_rr_all <- if (length(all_cat_rr) > 0) mean(all_cat_rr) else NA_real_
      mean_rr_high <- if (length(high_cat_rr) > 0) mean(high_cat_rr) else NA_real_

      enrichment_list[[i]] <- data.frame(
        Category = cat_val,
        N_All = length(all_cat_idx),
        N_HighEff = length(high_cat_idx),
        Prop_All = prop_all,
        Prop_HighEff = prop_high,
        Enrichment_Ratio = enrichment_ratio,
        Mean_RR_All = mean_rr_all,
        Mean_RR_HighEff = mean_rr_high,
        stringsAsFactors = FALSE
      )
    }

    enrichment_df <- do.call(rbind, enrichment_list)

    enrichment_df <- enrichment_df[order(-enrichment_df$Enrichment_Ratio), , drop = FALSE]

    results[[var]] <- list(
      enrichment_analysis = enrichment_df,
      n_categories = nrow(enrichment_df),
      n_all = nrow(all_valid),
      n_high_eff = nrow(high_valid),
      rr_threshold = rr_threshold,
      top_pct_used = top_pct_used
    )
  }

  return(results)
}

# =============================================================================

# =============================================================================

generate_comprehensive_report <- function(data, numeric_results, categorical_results,
                                          target_var, output_dir) {

  wb_data <- list()

  # ========================================================================

  # ========================================================================

  max_excel_rows <- 1048576
  if (is.data.frame(data) && nrow(data) > 0) {
    if (nrow(data) <= max_excel_rows) {
      wb_data$"Raw_data" <- data
    } else {
      raw_csv <- file.path(output_dir, "cleaned_data.csv")
      utils::write.csv(data, raw_csv, row.names = FALSE, fileEncoding = "UTF-8")
      wb_data$"Raw_data_note" <- data.frame(
        Note = sprintf("Rows=%s exceed Excel limit %s; saved as: %s", nrow(data), max_excel_rows, raw_csv),
        stringsAsFactors = FALSE
      )
    }
  }

  if (!is.null(target_var) && is.character(target_var) && target_var %in% names(data) && length(numeric_results) > 0) {
    num_long_list <- vector("list", length(names(numeric_results)))
    k <- 0
    for (var_name in names(numeric_results)) {
      if (!var_name %in% names(data)) next
      idx <- is.finite(data[[var_name]]) & is.finite(data[[target_var]])
      if (!any(idx)) next
      k <- k + 1
      num_long_list[[k]] <- data.frame(
        Variable = var_name,
        Value = data[[var_name]][idx],
        RR = data[[target_var]][idx],
        stringsAsFactors = FALSE
      )
    }
    if (k > 0) {
      num_long <- do.call(rbind, num_long_list[seq_len(k)])
      if (nrow(num_long) <= max_excel_rows) {
        wb_data$"Numeric_points" <- num_long
      } else {
        num_csv <- file.path(output_dir, "Numeric_points.csv")
        utils::write.csv(num_long, num_csv, row.names = FALSE, fileEncoding = "UTF-8")
        wb_data$"Numeric_points_note" <- data.frame(
          Note = sprintf("Numeric rows=%s exceed Excel limit %s; saved as: %s", nrow(num_long), max_excel_rows, num_csv),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  if (!is.null(target_var) && is.character(target_var) && target_var %in% names(data) && length(categorical_results) > 0) {
    cat_long_list <- vector("list", length(names(categorical_results)))
    k <- 0
    for (var_name in names(categorical_results)) {
      if (!var_name %in% names(data)) next
      idx <- !is.na(data[[var_name]]) & is.finite(data[[target_var]])
      if (!any(idx)) next
      k <- k + 1
      cat_long_list[[k]] <- data.frame(
        Variable = var_name,
        Category = as.character(data[[var_name]][idx]),
        RR = data[[target_var]][idx],
        stringsAsFactors = FALSE
      )
    }
    if (k > 0) {
      cat_long <- do.call(rbind, cat_long_list[seq_len(k)])
      if (nrow(cat_long) <= max_excel_rows) {
        wb_data$"Categorical_points" <- cat_long
      } else {
        cat_csv <- file.path(output_dir, "Categorical_points.csv")
        utils::write.csv(cat_long, cat_csv, row.names = FALSE, fileEncoding = "UTF-8")
        wb_data$"Categorical_points_note" <- data.frame(
          Note = sprintf("Categorical rows=%s exceed Excel limit %s; saved as: %s", nrow(cat_long), max_excel_rows, cat_csv),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  # ========================================================================

  # ========================================================================

  if (length(numeric_results) > 0) {
    loess_curve_list <- vector("list", length(names(numeric_results)))
    k <- 0
    for (var_name in names(numeric_results)) {
      loess_res <- numeric_results[[var_name]]$loess_analysis
      if (is.null(loess_res) || is.null(loess_res$predictions) || nrow(loess_res$predictions) == 0) next
      k <- k + 1
      loess_curve_list[[k]] <- data.frame(
        Variable = var_name,
        x = loess_res$predictions$x,
        y = loess_res$predictions$y,
        optimal_range_start = loess_res$optimal_range_start,
        optimal_range_end = loess_res$optimal_range_end,
        peak_x = loess_res$peak_variable_value,
        peak_y = loess_res$peak_effect_value,
        loess_span = if (!is.null(loess_res$loess_span)) loess_res$loess_span else NA_real_,
        loess_peak_threshold = if (!is.null(loess_res$loess_peak_threshold)) loess_res$loess_peak_threshold else NA_real_,
        stringsAsFactors = FALSE
      )
    }
    if (k > 0) {
      loess_curve <- do.call(rbind, loess_curve_list[seq_len(k)])
      if (nrow(loess_curve) <= max_excel_rows) {
        wb_data$"LOESS_curve" <- loess_curve
      } else {
        loess_csv <- file.path(output_dir, "LOESS_curve.csv")
        utils::write.csv(loess_curve, loess_csv, row.names = FALSE, fileEncoding = "UTF-8")
        wb_data$"LOESS_curve_note" <- data.frame(
          Note = sprintf("LOESS rows=%s exceed Excel limit %s; saved as: %s", nrow(loess_curve), max_excel_rows, loess_csv),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  if (length(numeric_results) > 0) {
    loess_final_curve_list <- vector("list", length(names(numeric_results)))
    k <- 0
    for (var_name in names(numeric_results)) {
      loess_res <- numeric_results[[var_name]]$loess_analysis
      fr <- numeric_results[[var_name]]$final_optimal_range
      if (is.null(loess_res) || is.null(loess_res$predictions) || nrow(loess_res$predictions) == 0) next
      if (is.null(fr) || !is.finite(fr$final_min) || !is.finite(fr$final_max)) next

      pred <- loess_res$predictions
      pred <- pred[is.finite(pred$x) & is.finite(pred$y), , drop = FALSE]
      pred_in_final <- pred[pred$x >= fr$final_min & pred$x <= fr$final_max, , drop = FALSE]
      if (nrow(pred_in_final) == 0) next

      k <- k + 1
      loess_final_curve_list[[k]] <- data.frame(
        Variable = var_name,
        x = pred_in_final$x,
        y = pred_in_final$y,
        Final_Optimal_Min = as.numeric(fr$final_min),
        Final_Optimal_Max = as.numeric(fr$final_max),
        Strategy = if (!is.null(fr$strategy)) as.character(fr$strategy) else NA_character_,
        Top_Pct_Used = if (!is.null(fr$top_pct_used) && is.finite(fr$top_pct_used)) as.numeric(fr$top_pct_used) else NA_real_,
        RR_Threshold_For_Top = if (!is.null(fr$rr_threshold_used) && is.finite(fr$rr_threshold_used)) as.numeric(fr$rr_threshold_used) else NA_real_,
        stringsAsFactors = FALSE
      )
    }
    if (k > 0) {
      loess_final_curve <- do.call(rbind, loess_final_curve_list[seq_len(k)])
      if (nrow(loess_final_curve) <= max_excel_rows) {
        wb_data$"LOESS_final_curve" <- loess_final_curve
      } else {
        loess_final_csv <- file.path(output_dir, "LOESS_final_curve.csv")
        utils::write.csv(loess_final_curve, loess_final_csv, row.names = FALSE, fileEncoding = "UTF-8")
        wb_data$"LOESS_final_note" <- data.frame(
          Note = sprintf("Final LOESS rows=%s exceed Excel limit %s; saved as: %s", nrow(loess_final_curve), max_excel_rows, loess_final_csv),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  if (length(numeric_results) > 0) {
    wkde_curve_list <- vector("list", length(names(numeric_results)))
    k <- 0
    for (var_name in names(numeric_results)) {
      wkde_res <- numeric_results[[var_name]]$wkde_analysis
      if (is.null(wkde_res) || is.null(wkde_res$density_data) || nrow(wkde_res$density_data) == 0) next
      k <- k + 1
      wkde_curve_list[[k]] <- data.frame(
        Variable = var_name,
        x = wkde_res$density_data$x,
        y = wkde_res$density_data$y,
        optimal_range_start = wkde_res$optimal_range_start,
        optimal_range_end = wkde_res$optimal_range_end,
        mode_x = wkde_res$mode_variable_value,
        wkde_n = if (!is.null(wkde_res$wkde_n)) wkde_res$wkde_n else NA_integer_,
        wkde_central_mass = if (!is.null(wkde_res$wkde_central_mass)) wkde_res$wkde_central_mass else NA_real_,
        stringsAsFactors = FALSE
      )
    }
    if (k > 0) {
      wkde_curve <- do.call(rbind, wkde_curve_list[seq_len(k)])
      if (nrow(wkde_curve) <= max_excel_rows) {
        wb_data$"WKDE_curve" <- wkde_curve
      } else {
        wkde_csv <- file.path(output_dir, "WKDE_curve.csv")
        utils::write.csv(wkde_curve, wkde_csv, row.names = FALSE, fileEncoding = "UTF-8")
        wb_data$"WKDE_curve_note" <- data.frame(
          Note = sprintf("WKDE rows=%s exceed Excel limit %s; saved as: %s", nrow(wkde_curve), max_excel_rows, wkde_csv),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  if (length(categorical_results) > 0) {
    cat_plot_list <- vector("list", length(names(categorical_results)))
    k <- 0
    for (var_name in names(categorical_results)) {
      ea <- categorical_results[[var_name]]$enrichment_analysis
      if (is.null(ea) || nrow(ea) == 0) next
      ord <- order(ea$Enrichment_Ratio)
      k <- k + 1
      cat_plot_list[[k]] <- data.frame(
        Variable = var_name,
        Category = as.character(ea$Category),
        Enrichment_Ratio = ea$Enrichment_Ratio,

        CategoryOrder = factor(as.character(ea$Category)[ord], levels = as.character(ea$Category)[ord]),
        Prop_All = ea$Prop_All,
        Prop_HighEff = ea$Prop_HighEff,
        stringsAsFactors = FALSE
      )
    }
    if (k > 0) {
      cat_plot <- do.call(rbind, cat_plot_list[seq_len(k)])

      cat_plot$CategoryOrder <- as.character(cat_plot$CategoryOrder)
      cat_plot$OrderIndex <- ave(cat_plot$Enrichment_Ratio, cat_plot$Variable, FUN = function(x) rank(x, ties.method = "first"))
      wb_data$"Enrichment_plot_data" <- cat_plot
    }
  }

  # ==========================================================================

  # ==========================================================================

  if (length(numeric_results) > 0) {

    advanced_analysis_summary <- data.frame()

    for (var_name in names(numeric_results) ) {
      var_result <- numeric_results[[var_name]]

      loess_res <- var_result$loess_analysis
      loess_peak <- if (!is.null(loess_res)) round(loess_res$peak_variable_value, 4) else NA
      loess_range <- if (!is.null(loess_res)) paste(round(loess_res$optimal_range_start, 4), "-", round(loess_res$optimal_range_end, 4)) else "N/A"
      loess_peak_rr <- if (!is.null(loess_res)) round(loess_res$peak_effect_value, 4) else NA

      loess_pred_min <- if (!is.null(loess_res)) round(loess_res$pred_rr_in_range_min, 4) else NA
      loess_pred_median <- if (!is.null(loess_res)) round(loess_res$pred_rr_in_range_median, 4) else NA
      loess_pred_mean <- if (!is.null(loess_res)) round(loess_res$pred_rr_in_range_mean, 4) else NA
      loess_pred_max <- if (!is.null(loess_res)) round(loess_res$pred_rr_in_range_max, 4) else NA
      loess_obs_min <- if (!is.null(loess_res)) round(loess_res$obs_rr_in_range_min, 4) else NA
      loess_obs_median <- if (!is.null(loess_res)) round(loess_res$obs_rr_in_range_median, 4) else NA
      loess_obs_mean <- if (!is.null(loess_res)) round(loess_res$obs_rr_in_range_mean, 4) else NA
      loess_obs_max <- if (!is.null(loess_res)) round(loess_res$obs_rr_in_range_max, 4) else NA

      wkde_res <- var_result$wkde_analysis
      wkde_peak <- if (!is.null(wkde_res)) round(wkde_res$mode_variable_value, 4) else NA
      wkde_range <- if (!is.null(wkde_res)) paste(round(wkde_res$optimal_range_start, 4), "-", round(wkde_res$optimal_range_end, 4)) else "N/A"

      wkde_obs_min <- if (!is.null(wkde_res)) round(wkde_res$obs_rr_in_range_min, 4) else NA
      wkde_obs_median <- if (!is.null(wkde_res)) round(wkde_res$obs_rr_in_range_median, 4) else NA
      wkde_obs_mean <- if (!is.null(wkde_res)) round(wkde_res$obs_rr_in_range_mean, 4) else NA
      wkde_obs_max <- if (!is.null(wkde_res)) round(wkde_res$obs_rr_in_range_max, 4) else NA

      advanced_analysis_summary <- rbind(advanced_analysis_summary, data.frame(
        Variable = var_name,
        LOESS_Peak_Value = loess_peak,
        LOESS_Peak_RR = loess_peak_rr,
        LOESS_Optimal_Range = loess_range,
        LOESS_Range_Pred_RR_Min = loess_pred_min,
        LOESS_Range_Pred_RR_Median = loess_pred_median,
        LOESS_Range_Pred_RR_Mean = loess_pred_mean,
        LOESS_Range_Pred_RR_Max = loess_pred_max,
        LOESS_Range_Obs_RR_Min = loess_obs_min,
        LOESS_Range_Obs_RR_Median = loess_obs_median,
        LOESS_Range_Obs_RR_Mean = loess_obs_mean,
        LOESS_Range_Obs_RR_Max = loess_obs_max,
        WKDE_Peak_Value = wkde_peak,
        WKDE_Optimal_Range = wkde_range,
        WKDE_Range_Obs_RR_Min = wkde_obs_min,
        WKDE_Range_Obs_RR_Median = wkde_obs_median,
        WKDE_Range_Obs_RR_Mean = wkde_obs_mean,
        WKDE_Range_Obs_RR_Max = wkde_obs_max,
        stringsAsFactors = FALSE
      ))
    }

    wb_data$"LOESS_WKDE_ranges" <- advanced_analysis_summary

    final_summary <- data.frame()
    for (var_name in names(numeric_results)) {
      fr <- numeric_results[[var_name]]$final_optimal_range
      if (is.null(fr)) next
      final_summary <- rbind(final_summary, data.frame(
        Variable = var_name,
        Union_Min = round(fr$union_min, 4),
        Union_Max = round(fr$union_max, 4),
        Union_Intervals = if (!is.null(fr$union_intervals)) fr$union_intervals else NA_character_,
        Top_Intervals = if (!is.null(fr$top_intervals)) fr$top_intervals else NA_character_,
        Final_Optimal_Min = round(fr$final_min, 4),
        Final_Optimal_Max = round(fr$final_max, 4),
        Support_Methods = fr$support_count,
        Strategy = fr$strategy,
        Sources = fr$sources,
        N_Union = fr$n_union,
        Top_Pct_Used = if (!is.null(fr$top_pct_used) && is.finite(fr$top_pct_used)) round(fr$top_pct_used * 100, 0) else NA_real_,
        RR_Threshold_For_Top = if (!is.null(fr$rr_threshold_used) && is.finite(fr$rr_threshold_used)) round(fr$rr_threshold_used, 4) else NA_real_,
        N_Top25Pct = fr$n_top25,
        RR_Min = round(fr$rr_min, 4),
        RR_Q25 = round(fr$rr_q25, 4),
        RR_Median = round(fr$rr_median, 4),
        RR_Mean = round(fr$rr_mean, 4),
        RR_Q75 = round(fr$rr_q75, 4),
        RR_Max = round(fr$rr_max, 4),
        stringsAsFactors = FALSE
      ))
    }
    wb_data$"Final_favorable_ranges" <- final_summary
  }

  # ==========================================================================

  # ==========================================================================

  if (length(categorical_results) > 0) {

    enrichment_summary <- data.frame()

    for (var_name in names(categorical_results)) {
      var_result <- categorical_results[[var_name]]$enrichment_analysis
      if (is.null(var_result) || nrow(var_result) == 0) next

      temp_summary <- data.frame(
        Variable = var_name,
        Category = var_result$Category,
        N_All = var_result$N_All,
        N_HighEff = var_result$N_HighEff,
        Prop_All = round(var_result$Prop_All, 4),
        Prop_HighEff = round(var_result$Prop_HighEff, 4),
        Enrichment_Ratio = round(var_result$Enrichment_Ratio, 4),
        Mean_RR_All = round(var_result$Mean_RR_All, 4),
        Mean_RR_HighEff = round(var_result$Mean_RR_HighEff, 4),
        stringsAsFactors = FALSE
      )

      enrichment_summary <- rbind(enrichment_summary, temp_summary)
    }

    enrichment_summary <- enrichment_summary[order(enrichment_summary$Variable,
                                                   -enrichment_summary$Enrichment_Ratio), ]

    wb_data$"Categorical_enrichment" <- enrichment_summary

    cat_info <- data.frame()
    for (var_name in names(categorical_results)) {
      cat_info <- rbind(cat_info, data.frame(
        Variable = var_name,
        N_Categories = categorical_results[[var_name]]$n_categories,
        N_All = categorical_results[[var_name]]$n_all,
        N_HighEff = categorical_results[[var_name]]$n_high_eff,
        Top_Pct_Used = if (!is.null(categorical_results[[var_name]]$top_pct_used) && is.finite(categorical_results[[var_name]]$top_pct_used)) round(categorical_results[[var_name]]$top_pct_used * 100, 0) else NA_real_,
        RR_Threshold_For_Top = round(categorical_results[[var_name]]$rr_threshold, 4),
        stringsAsFactors = FALSE
      ))
    }
    wb_data$"Categorical_info" <- cat_info
  }

  writexl::write_xlsx(wb_data, file.path(output_dir, "Favorable_domain_results.xlsx"))

  # ==========================================================================

  # ==========================================================================

  report_file <- file.path(output_dir, "Analysis_report.txt")

  sink(report_file)

  cat("=============================================================================\n")
  cat("Favorable-domain analysis for LDH immobilization in soils\n")
  cat("=============================================================================\n\n")

  cat("Analysis time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

  if (length(numeric_results) > 0) {
    cat("1. Numeric-variable results\n")
    cat("-------------------\n\n")

    for (var_name in names(numeric_results)) {
      cat(sprintf("Variable: %s\n", var_name))

      stats <- numeric_results[[var_name]]$basic_stats
      cat(sprintf("  Summary: mean=%.4f, median=%.4f, SD=%.4f\n",
                  stats$mean, stats$median, stats$sd))
      cat(sprintf("  Data range: %.4f - %.4f (n=%d)\n",
                  stats$min, stats$max, stats$n))

      cat("  LOESS and WKDE:\n")
      loess_res <- numeric_results[[var_name]]$loess_analysis
      if (!is.null(loess_res)) {
        cat(sprintf("    - LOESS peak: x=%.4f, peak IE=%.4f, favorable range: %.4f - %.4f\n",
                    loess_res$peak_variable_value, loess_res$peak_effect_value,
                    loess_res$optimal_range_start, loess_res$optimal_range_end))
        cat(sprintf("      Predicted IE (in range): min=%.4f, median=%.4f, mean=%.4f, max=%.4f; Observed IE (in range): min=%.4f, median=%.4f, mean=%.4f, max=%.4f (n=%d)\n",
                    loess_res$pred_rr_in_range_min, loess_res$pred_rr_in_range_median, loess_res$pred_rr_in_range_mean, loess_res$pred_rr_in_range_max,
                    loess_res$obs_rr_in_range_min, loess_res$obs_rr_in_range_median, loess_res$obs_rr_in_range_mean, loess_res$obs_rr_in_range_max, loess_res$obs_rr_in_range_n))
      }
      wkde_res <- numeric_results[[var_name]]$wkde_analysis
      if (!is.null(wkde_res)) {
        cat(sprintf("    - Weighted KDE peak: x=%.4f, favorable range: %.4f - %.4f\n",
                    wkde_res$mode_variable_value, wkde_res$optimal_range_start, wkde_res$optimal_range_end))
        cat(sprintf("      Observed IE (in range): min=%.4f, median=%.4f, mean=%.4f, max=%.4f (n=%d)\n",
                    wkde_res$obs_rr_in_range_min, wkde_res$obs_rr_in_range_median, wkde_res$obs_rr_in_range_mean, wkde_res$obs_rr_in_range_max, wkde_res$obs_rr_in_range_n))
      }
      cat("\n")
    }

    cat("\n[Final favorable ranges]\n")
    for (var_name in names(numeric_results)) {
      fr <- numeric_results[[var_name]]$final_optimal_range
      if (is.null(fr)) next
      cat(sprintf("  %s:\n", var_name))
      if (!is.null(fr$union_intervals) && is.finite(fr$union_min) && is.finite(fr$union_max)) {
        cat(sprintf("    Union intervals (possibly disjoint): %s\n", fr$union_intervals))
        cat(sprintf("    Union envelope: %.4f - %.4f (sources=%s)\n",
                    fr$union_min, fr$union_max, fr$sources))
      } else {
        cat(sprintf("    Union range: %.4f - %.4f (sources=%s)\n",
                    fr$union_min, fr$union_max, fr$sources))
      }
      cat(sprintf("    Observations within union: %d\n", fr$n_union))
      top_pct_print <- if (!is.null(fr$top_pct_used) && is.finite(fr$top_pct_used)) fr$top_pct_used else 0.25
      cat(sprintf("    Top %.0f%% RR observations: %d\n", top_pct_print * 100, fr$n_top25))
      if (!is.null(fr$rr_threshold_used) && is.finite(fr$rr_threshold_used)) {
        cat(sprintf("    Top threshold(RR >= %.4f)\n", fr$rr_threshold_used))
      }
      if (!is.null(fr$top_intervals) && !is.na(fr$top_intervals) && nzchar(fr$top_intervals)) {
        cat(sprintf("    Top-subset intervals (possibly disjoint): %s\n", fr$top_intervals))
      }
      cat(sprintf("    Final range: %.4f - %.4f (strategy=%s)\n",
                  fr$final_min, fr$final_max, fr$strategy))
      cat(sprintf("    Corresponding IE: min=%.4f, Q25=%.4f, median=%.4f, mean=%.4f, Q75=%.4f, max=%.4f\n",
                  fr$rr_min, fr$rr_q25, fr$rr_median, fr$rr_mean, fr$rr_q75, fr$rr_max))
    }
  }

  if (length(categorical_results) > 0) {
    cat("2. Categorical-variable enrichment\n")
    cat("-------------------\n\n")

    for (var_name in names(categorical_results)) {
      cat(sprintf("Variable: %s\n", var_name))

      top_pct_print <- if (!is.null(categorical_results[[var_name]]$top_pct_used) && is.finite(categorical_results[[var_name]]$top_pct_used)) categorical_results[[var_name]]$top_pct_used else 0.25
      cat(sprintf("  Total observations: %d, High-IE observations(top %.0f%% RR): %d, IE threshold: %.4f\n",
                  categorical_results[[var_name]]$n_all,
                  top_pct_print * 100,
                  categorical_results[[var_name]]$n_high_eff,
                  categorical_results[[var_name]]$rr_threshold))

      enrichment_data <- categorical_results[[var_name]]$enrichment_analysis
      if (!is.null(enrichment_data) && nrow(enrichment_data) > 0) {
        cat("  Categories ranked by decreasing enrichment ratio:\n")
        for (i in seq_len(min(5, nrow(enrichment_data)))) {
          cat(sprintf("    %d. %s: Enrichment ratio=%.2f, Overall proportion=%.1f%%, High-IE proportion=%.1f%%, Overall IE=%.4f, High-subset IE=%.4f (N_all=%d, N_high=%d)\n",
                      i, enrichment_data$Category[i],
                      enrichment_data$Enrichment_Ratio[i],
                      enrichment_data$Prop_All[i]*100,
                      enrichment_data$Prop_HighEff[i]*100,
                      enrichment_data$Mean_RR_All[i],
                      enrichment_data$Mean_RR_HighEff[i],
                      enrichment_data$N_All[i],
                      enrichment_data$N_HighEff[i]))
        }
      }
      cat("\n")
    }
  }

  cat("=============================================================================\n")
  cat("End of report\n")
  cat("=============================================================================\n")

  sink()

  cat(sprintf("Report saved to: %s\n", report_file))
}

# =============================================================================

# =============================================================================

generate_visualizations <- function(data, numeric_results, categorical_results,
                                    target_var, output_dir) {

  theme_pub <- ggplot2::theme_minimal(base_size = 14) +
    ggplot2::theme(
      text = ggplot2::element_text(color = "black"),
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold", color = "black"),
      plot.subtitle = ggplot2::element_text(color = "black"),
      axis.title = ggplot2::element_text(color = "black"),
      axis.text = ggplot2::element_text(color = "black"),
      legend.title = ggplot2::element_text(color = "black"),
      legend.text = ggplot2::element_text(color = "black"),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(color = "grey80", fill = NA, linewidth = 0.6),
      legend.position = "top"
    )

  plot_dir <- file.path(output_dir, "plots")
  if (!dir.exists(plot_dir)) {
    dir.create(plot_dir, recursive = TRUE)
  }

  # ==========================================================================

  # ==========================================================================

  if (length(numeric_results) > 0) {

    for (var_name in names(numeric_results)) {

      temp_data <- data[is.finite(data[[var_name]]) & is.finite(data[[target_var]]), ]
      if(nrow(temp_data) < 10) next

      tryCatch({
        loess_res <- numeric_results[[var_name]]$loess_analysis
        if (!is.null(loess_res)) {
          p_loess <- ggplot2::ggplot(temp_data, ggplot2::aes_string(x = var_name, y = target_var)) +
            ggplot2::geom_point(alpha = 0.2, color = "gray") +
            ggplot2::geom_line(data = loess_res$predictions, ggplot2::aes_string(x = "x", y = "y"), color = "#d62728", size = 1.2) +
            ggplot2::geom_vline(xintercept = c(loess_res$optimal_range_start, loess_res$optimal_range_end),
                                linetype = "dashed", color = "#d62728", size = 1) +
            ggplot2::labs(title = paste("LOESS smoothing:", var_name), x = var_name, y = target_var) +
            theme_pub

          ggplot2::ggsave(file.path(plot_dir, paste0(var_name, "_2_LOESS_Analysis.png")),
                          p_loess, width = 8, height = 6, dpi = 300)
        }
      }, error = function(e) { cat(sprintf("  Warning: LOESS plot failed for %s: %s\n", var_name, e$message)) })

      tryCatch({
        wkde_res <- numeric_results[[var_name]]$wkde_analysis
        if (!is.null(wkde_res)) {
          density_data <- wkde_res$density_data

          p_wkde <- ggplot2::ggplot(density_data, ggplot2::aes_string(x = "x", y = "y")) +
            ggplot2::geom_line(color = "#ff7f0e", size = 1.2) +
            ggplot2::geom_area(fill = "#ff7f0e", alpha = 0.3) +
            ggplot2::geom_vline(xintercept = c(wkde_res$optimal_range_start, wkde_res$optimal_range_end),
                                linetype = "dotted", color = "#ff7f0e", size = 1) +
            ggplot2::labs(title = paste("Weighted kernel density estimation (WKDE):", var_name),
                          x = var_name, y = "Weighted density") +
            theme_pub

          ggplot2::ggsave(file.path(plot_dir, paste0(var_name, "_3_WKDE_Analysis.png")),
                          p_wkde, width = 8, height = 6, dpi = 300)
        }
      }, error = function(e) { cat(sprintf("  Warning: WKDE plot failed for %s: %s\n", var_name, e$message)) })
    }
  }

  # ==========================================================================

  # ==========================================================================

  if (length(categorical_results) > 0) {

    for (var_name in names(categorical_results)) {

      tryCatch({
        enrichment_data <- categorical_results[[var_name]]$enrichment_analysis
        if(is.null(enrichment_data) || nrow(enrichment_data) == 0) next

        enrichment_data <- enrichment_data[order(enrichment_data$Enrichment_Ratio), ]
        enrichment_data$CategoryOrder <- factor(enrichment_data$Category,
                                                levels = enrichment_data$Category)

        p_enrich <- ggplot2::ggplot(enrichment_data, ggplot2::aes_string(x = "CategoryOrder", y = "Enrichment_Ratio")) +
          ggplot2::geom_col(ggplot2::aes_string(fill = "Enrichment_Ratio"), alpha = 0.8) +
          ggplot2::scale_fill_gradient2(low = "lightblue", mid = "yellow", high = "darkred",
                                        midpoint = 1, name = "Enrichment ratio") +
          ggplot2::geom_hline(yintercept = 1, linetype = "dashed", color = "black", size = 0.8) +
          ggplot2::coord_flip() +
          ggplot2::labs(title = paste("Categorical_enrichment:", var_name),
                        x = "", y = "Enrichment ratio (Enrichment Ratio)") +
          theme_pub

        ggplot2::ggsave(file.path(plot_dir, paste0(var_name, "_Enrichment_Analysis.png")),
                        p_enrich, width = 10, height = max(6, nrow(enrichment_data) * 0.4),
                        dpi = 300, limitsize = FALSE)

      }, error = function(e) { cat(sprintf("  Warning: enrichment plot failed for %s: %s\n", var_name, e$message)) })
    }
  }

  cat(sprintf("Plots saved to: %s\n", plot_dir))
}

# =============================================================================

# =============================================================================

# Run from the Favorable-domains directory. Input files must be non-imputed, case-excluded soil data.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L || !args[1] %in% c("full", "category_repair_only", "cross_metal_only")) {
  stop("Usage: Rscript 02_category_and_overlap.R MODE METAL INPUT OUTPUT (cross_metal_only: use As unused results/cross_metal_summary)")
}
ADDON_EXECUTION_MODE <- args[1]
requested_metal <- args[2]
if (!requested_metal %in% c("As", "Cd", "Pb")) stop("Metal must be As, Cd or Pb.")
input_file <- args[3]
output_directory <- args[4]
if (ADDON_EXECUTION_MODE != "cross_metal_only") {
  if (!file.exists(input_file)) stop("Input file not found: ", input_file)
  if (toupper(basename(output_directory)) %in% c("AS", "CD", "PB") &&
      toupper(basename(output_directory)) != toupper(requested_metal)) stop("Output folder metal does not match requested metal.")
}

if (ADDON_EXECUTION_MODE != "cross_metal_only") {
results <- analyze_optimal_ranges(
  input_path = input_file,
  output_dir = output_directory,
  sheet_name = "Sheet1",
  target_var = "RR",
  loess_span = 0.75,
  loess_peak_threshold = 0.75,
  wkde_n = 512,

  wkde_central_mass = 0.85,
  effect_weight = 0.7,
  freq_weight = 0.3
)
} else {
  results <- NULL
}

# print(results$summary)

cat("Base analysis completed.\n")
cat("Parameter notes:\n")
cat("- input_path: Excel input file\n")
cat("- output_dir: Output directory\n")
cat("- loess_span: LOESS span\n")
cat("- loess_peak_threshold: Fraction of LOESS peak defining the favorable range\n")
cat("- wkde_n: WKDE grid size\n")
cat("- wkde_central_mass: WKDE central probability mass\n")
cat("- effect_weight/freq_weight: Legacy effect/frequency arguments (not used in enrichment ratio)\n")

# =============================================================================

#      （Observation / Article_Cluster Bootstrap）。

# =============================================================================

addon_infer_metal_label <- function(path) {
  nm <- tolower(basename(path))
  hits <- c(
    As = grepl("(^|[^a-z])as([^a-z]|$)", nm),
    Cd = grepl("(^|[^a-z])cd([^a-z]|$)", nm),
    Pb = grepl("(^|[^a-z])pb([^a-z]|$)", nm)
  )
  found <- names(hits)[hits]
  if (length(found) == 1L) return(found)
  NA_character_
}
ADDON_METAL_LABEL <- requested_metal
if (ADDON_EXECUTION_MODE != "cross_metal_only") {
  inferred_metal <- addon_infer_metal_label(input_file)
  if (!is.na(inferred_metal) && inferred_metal != requested_metal) stop("Input file metal does not match requested metal.")
}
ADDON_ID_COL <- "ID"
ADDON_BOOT_B <- 1000L
ADDON_WINDOW_BOOT_B <- 1000L
ADDON_CATEGORY_BOOT_B <- 1000L
ADDON_MIN_VALID_RATE <- 0.80
ADDON_LOW_CATEGORY_N <- 10L
ADDON_LOW_CATEGORY_ARTICLES <- 3L
ADDON_FISHER_SIM_B <- 20000L
ADDON_RANDOM_SEED <- as.integer(Sys.getenv("LDH_BASE_SEED", "20261127"))
stopifnot(!is.na(ADDON_RANDOM_SEED))

# Corrected workbooks are preferred, as in the original repair instructions.
results_root <- Sys.getenv("LDH_RESULTS_ROOT", "results")
ADDON_CROSS_METAL_WORKBOOKS <- setNames(vapply(c("As", "Cd", "Pb"), function(m) {
  file.path(results_root, m, "Reviewer_Additional_Analyses", paste0(m, "_Reviewer_Additional_Analyses_Corrected.xlsx"))
}, character(1)), c("As", "Cd", "Pb"))
if (ADDON_EXECUTION_MODE == "cross_metal_only" && !all(file.exists(ADDON_CROSS_METAL_WORKBOOKS))) {
  stop("Missing corrected workbook(s): ", paste(ADDON_CROSS_METAL_WORKBOOKS[!file.exists(ADDON_CROSS_METAL_WORKBOOKS)], collapse = "; "))
}
ADDON_RUN_CROSS_METAL_OVERLAP <- FALSE

ADDON_WINDOWS <- list(
  Average_Pore_Diameter = list(c(5.16, 8.45)),
  Pore_Volume = list(c(0.065, 0.22)),
  Initial_pH = list(c(6.81, 7.75))
)
# Historical source windows are retained by default. Use the manuscript profile only after checking the locked analysis settings.
window_profile <- Sys.getenv("LDH_WINDOW_PROFILE", "historical")
stopifnot(window_profile %in% c("historical", "manuscript"))
if (window_profile == "manuscript") {
  ADDON_WINDOWS <- list(Average_Pore_Diameter = list(c(3.22, 8.45)),
                        Pore_Volume = list(c(0.039, 0.25)),
                        Initial_pH = list(c(6.81, 7.75)))
}

ADDON_VARIABLE_ALIASES <- list(
  Average_Pore_Diameter = c("Average_Pore_Diameter", "Average_Pore_Diameter_nm", "Average_Pore_Diameter (nm)", "Average Pore Diameter", "APD", "Avg_Pore_Diameter"),
  Pore_Volume = c("Pore_Volume", "Pore_Volume_cm3_g", "Pore_Volume (cm3/g)", "Pore Volume", "PV"),
  Initial_pH = c("Initial_pH", "Initial pH", "Initial_PH", "Initial_pH_value")
)

addon_safe_quantile <- function(x, probs) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(rep(NA_real_, length(probs)))
  as.numeric(stats::quantile(x, probs = probs, na.rm = TRUE, names = FALSE, type = 7))
}

addon_ci_row <- function(x, requested_B, min_valid_rate = ADDON_MIN_VALID_RATE) {
  x <- x[is.finite(x)]
  valid_n <- length(x)
  valid_rate <- if (requested_B > 0) valid_n / requested_B else NA_real_
  ci_ok <- is.finite(valid_rate) && valid_rate >= min_valid_rate
  q <- if (ci_ok) addon_safe_quantile(x, c(0.025, 0.975)) else c(NA_real_, NA_real_)
  c(
    B_Valid = valid_n,
    Valid_Rate = valid_rate,
    Median = if (valid_n > 0) stats::median(x) else NA_real_,
    CI_2.5 = q[1],
    CI_97.5 = q[2]
  )
}

addon_bind_rows <- function(x) {
  x <- x[!vapply(x, is.null, logical(1))]
  x <- x[vapply(x, function(z) is.data.frame(z) && nrow(z) > 0, logical(1))]
  if (length(x) == 0) return(data.frame(Note = "No estimable results", stringsAsFactors = FALSE))

  all_names <- unique(unlist(lapply(x, names), use.names = FALSE))
  x2 <- lapply(x, function(z) {
    missing <- setdiff(all_names, names(z))
    for (nm in missing) z[[nm]] <- NA
    z[, all_names, drop = FALSE]
  })
  out <- tryCatch(do.call(rbind, x2), error = function(e) NULL)
  if (is.null(out) || nrow(out) == 0) return(data.frame(Note = "No estimable results", stringsAsFactors = FALSE))
  rownames(out) <- NULL
  out
}

addon_normalize_name <- function(x) {
  tolower(gsub("[^a-z0-9]", "", x))
}

addon_resolve_column <- function(data, requested, aliases = NULL) {
  candidates <- unique(c(requested, aliases))
  exact <- candidates[candidates %in% names(data)]
  if (length(exact) > 0) return(exact[1])
  nm <- addon_normalize_name(names(data))
  cand_nm <- addon_normalize_name(candidates)
  hit <- match(cand_nm, nm, nomatch = 0L)
  hit <- hit[hit > 0L]
  if (length(hit) > 0) return(names(data)[hit[1]])
  NA_character_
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

addon_article_count <- function(dat, id_col = ADDON_ID_COL) {
  if (!id_col %in% names(dat)) return(NA_integer_)
  ids <- trimws(as.character(dat[[id_col]]))
  ids <- ids[!is.na(ids) & nzchar(ids)]
  length(unique(ids))
}

addon_resample_data <- function(dat, scheme = c("Observation", "Article_Cluster"), id_col = ADDON_ID_COL) {
  scheme <- match.arg(scheme)
  n <- nrow(dat)
  if (n < 2) return(NULL)

  if (scheme == "Observation") {
    idx <- sample.int(n, size = n, replace = TRUE)
    return(dat[idx, , drop = FALSE])
  }

  if (!id_col %in% names(dat)) return(NULL)
  ids <- trimws(as.character(dat[[id_col]]))
  keep <- !is.na(ids) & nzchar(ids)
  d <- dat[keep, , drop = FALSE]
  ids <- ids[keep]
  unique_ids <- unique(ids)
  if (length(unique_ids) < 2) return(NULL)

  sampled_ids <- sample(unique_ids, size = length(unique_ids), replace = TRUE)
  pieces <- vector("list", length(sampled_ids))
  for (i in seq_along(sampled_ids)) {
    pieces[[i]] <- d[ids == sampled_ids[i], , drop = FALSE]
  }
  out <- do.call(rbind, pieces)
  rownames(out) <- NULL
  out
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

addon_resolve_analysis_vars <- function(data, requested_vars = names(ADDON_WINDOWS)) {
  resolved <- list()
  for (req in requested_vars) {
    aliases <- ADDON_VARIABLE_ALIASES[[req]]
    actual <- addon_resolve_column(data, req, aliases)
    if (!is.na(actual)) resolved[[req]] <- actual
  }
  resolved
}

addon_bootstrap_continuous <- function(data, var, target_var, baseline_result,
                                       loess_span, loess_peak_threshold,
                                       wkde_n, wkde_central_mass,
                                       B = ADDON_BOOT_B,
                                       id_col = ADDON_ID_COL,
                                       min_valid_rate = ADDON_MIN_VALID_RATE,
                                       metal_label = ADDON_METAL_LABEL) {
  base <- data[is.finite(data[[var]]) & is.finite(data[[target_var]]), , drop = FALSE]
  if (nrow(base) < 10) {
    return(list(
      detail = data.frame(Note = paste(var, "fewer than 10 valid observations; bootstrap skipped")),
      summary = data.frame(Note = paste(var, "fewer than 10 valid observations; bootstrap skipped")),
      segment = data.frame(Note = "No estimable segments")
    ))
  }

  base_fr <- if (!is.null(baseline_result)) baseline_result$final_optimal_range else NULL
  base_segments <- if (!is.null(base_fr)) addon_parse_intervals(base_fr$top_intervals) else matrix(numeric(0), ncol = 2)
  base_n_segments <- nrow(base_segments)
  detail_list <- list()
  segment_list <- list()

  for (scheme in c("Observation", "Article_Cluster")) {
    cat(sprintf("  [Continuous-variable bootstrap] %s | %s | %s | B=%d\n", metal_label, var, scheme, B))
    if (scheme == "Article_Cluster" && (!id_col %in% names(base) || addon_article_count(base, id_col) < 2)) {
      detail_list[[length(detail_list) + 1]] <- data.frame(
        Metal = metal_label, Variable = var, Scheme = scheme, Replicate = NA_integer_,
        N_Resampled = NA_integer_, N_Articles = addon_article_count(base, id_col),
        Final_Min = NA_real_, Final_Max = NA_real_, N_Segments = NA_integer_,
        Top_Intervals = NA_character_, Union_Intervals = NA_character_, Strategy = NA_character_,
        Status = "Skipped_missing_or_insufficient_article_ID", stringsAsFactors = FALSE
      )
      next
    }

    for (b in seq_len(B)) {
      db <- tryCatch(addon_resample_data(base, scheme, id_col), error = function(e) NULL)
      if (is.null(db) || nrow(db) < 10) {
        detail_list[[length(detail_list) + 1]] <- data.frame(
          Metal = metal_label, Variable = var, Scheme = scheme, Replicate = b,
          N_Resampled = if (is.null(db)) NA_integer_ else nrow(db),
          N_Articles = if (is.null(db)) NA_integer_ else addon_article_count(db, id_col),
          Final_Min = NA_real_, Final_Max = NA_real_, N_Segments = NA_integer_,
          Top_Intervals = NA_character_, Union_Intervals = NA_character_, Strategy = NA_character_,
          Status = "Resample_failed_or_too_small", stringsAsFactors = FALSE
        )
        next
      }

      fit <- tryCatch(
        analyze_numeric_variables(
          data = db, numeric_vars = var, target_var = target_var,
          loess_span = loess_span,
          loess_peak_threshold = loess_peak_threshold,
          wkde_n = wkde_n,
          wkde_central_mass = wkde_central_mass
        ),
        error = function(e) NULL
      )
      fr <- if (!is.null(fit) && !is.null(fit[[var]])) fit[[var]]$final_optimal_range else NULL
      if (is.null(fr)) {
        detail_list[[length(detail_list) + 1]] <- data.frame(
          Metal = metal_label, Variable = var, Scheme = scheme, Replicate = b,
          N_Resampled = nrow(db), N_Articles = addon_article_count(db, id_col),
          Final_Min = NA_real_, Final_Max = NA_real_, N_Segments = NA_integer_,
          Top_Intervals = NA_character_, Union_Intervals = NA_character_, Strategy = NA_character_,
          Status = "Model_failed", stringsAsFactors = FALSE
        )
        next
      }

      top_seg <- addon_parse_intervals(fr$top_intervals)
      loess_rep <- fit[[var]]$loess_analysis
      wkde_rep <- fit[[var]]$wkde_analysis
      valid_top <- is.finite(fr$final_min) && is.finite(fr$final_max) &&
        !is.null(fr$strategy) && fr$strategy %in% c("UNION_TOP25PCT", "UNION_TOP40PCT")
      detail_list[[length(detail_list) + 1]] <- data.frame(
        Metal = metal_label, Variable = var, Scheme = scheme, Replicate = b,
        N_Resampled = nrow(db), N_Articles = addon_article_count(db, id_col),
        LOESS_Lower = if (!is.null(loess_rep) && is.finite(loess_rep$optimal_range_start)) as.numeric(loess_rep$optimal_range_start) else NA_real_,
        LOESS_Upper = if (!is.null(loess_rep) && is.finite(loess_rep$optimal_range_end)) as.numeric(loess_rep$optimal_range_end) else NA_real_,
        WKDE_Lower = if (!is.null(wkde_rep) && is.finite(wkde_rep$optimal_range_start)) as.numeric(wkde_rep$optimal_range_start) else NA_real_,
        WKDE_Upper = if (!is.null(wkde_rep) && is.finite(wkde_rep$optimal_range_end)) as.numeric(wkde_rep$optimal_range_end) else NA_real_,
        Final_Min = if (is.finite(fr$final_min)) as.numeric(fr$final_min) else NA_real_,
        Final_Max = if (is.finite(fr$final_max)) as.numeric(fr$final_max) else NA_real_,
        Union_Min = if (is.finite(fr$union_min)) as.numeric(fr$union_min) else NA_real_,
        Union_Max = if (is.finite(fr$union_max)) as.numeric(fr$union_max) else NA_real_,
        N_Segments = nrow(top_seg),
        Top_Intervals = if (!is.null(fr$top_intervals)) as.character(fr$top_intervals) else NA_character_,
        Union_Intervals = if (!is.null(fr$union_intervals)) as.character(fr$union_intervals) else NA_character_,
        Strategy = as.character(fr$strategy),
        Status = if (valid_top) "Valid_Top_range" else "No_valid_Top_range",
        stringsAsFactors = FALSE
      )

      if (valid_top && base_n_segments > 0 && nrow(top_seg) == base_n_segments) {
        for (j in seq_len(base_n_segments)) {
          segment_list[[length(segment_list) + 1]] <- data.frame(
            Metal = metal_label, Variable = var, Scheme = scheme, Replicate = b,
            Segment = j, Lower = top_seg[j, "Lower"], Upper = top_seg[j, "Upper"],
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }

  detail <- addon_bind_rows(detail_list)
  if (!"Scheme" %in% names(detail)) {
    return(list(detail = detail, summary = data.frame(Note = "No Bootstrap detail"), segment = data.frame(Note = "No estimable segments")))
  }

  summary_list <- list()
  for (scheme in c("Observation", "Article_Cluster")) {
    z <- detail[detail$Scheme == scheme & detail$Status == "Valid_Top_range", , drop = FALSE]
    metrics <- c("LOESS_Lower", "LOESS_Upper", "WKDE_Lower", "WKDE_Upper",
                 "Final_Min", "Final_Max", "Union_Min", "Union_Max")
    for (metric in metrics) {
      vals <- if (nrow(z) > 0 && metric %in% names(z)) z[[metric]] else numeric(0)
      ci <- addon_ci_row(vals, B, min_valid_rate)
      summary_list[[length(summary_list) + 1]] <- data.frame(
        Metal = metal_label, Variable = var, Scheme = scheme, Metric = metric,
        B_Requested = B, B_Valid = as.integer(ci["B_Valid"]),
        Valid_Rate = as.numeric(ci["Valid_Rate"]), Median = as.numeric(ci["Median"]),
        CI_2.5 = as.numeric(ci["CI_2.5"]), CI_97.5 = as.numeric(ci["CI_97.5"]),
        CI_Status = if (is.finite(ci["Valid_Rate"]) && ci["Valid_Rate"] >= min_valid_rate) "Reported" else "Insufficient_valid_replicates",
        stringsAsFactors = FALSE
      )
    }
    n_valid <- sum(detail$Scheme == scheme & detail$Status == "Valid_Top_range", na.rm = TRUE)
    n_fallback <- sum(detail$Scheme == scheme & detail$Status == "No_valid_Top_range", na.rm = TRUE)
    summary_list[[length(summary_list) + 1]] <- data.frame(
      Metal = metal_label, Variable = var, Scheme = scheme, Metric = "Fit_Status",
      B_Requested = B, B_Valid = n_valid, Valid_Rate = n_valid / B,
      Median = NA_real_, CI_2.5 = NA_real_, CI_97.5 = NA_real_,
      CI_Status = paste0("No_valid_Top_range=", n_fallback), stringsAsFactors = FALSE
    )
  }

  segment_detail <- addon_bind_rows(segment_list)
  segment_summary_list <- list()
  if (base_n_segments > 0 && "Scheme" %in% names(segment_detail)) {
    for (scheme in c("Observation", "Article_Cluster")) {
      for (j in seq_len(base_n_segments)) {
        z <- segment_detail[segment_detail$Scheme == scheme & segment_detail$Segment == j, , drop = FALSE]
        for (metric in c("Lower", "Upper")) {
          vals <- if (nrow(z) > 0) z[[metric]] else numeric(0)
          ci <- addon_ci_row(vals, B, min_valid_rate)
          segment_summary_list[[length(segment_summary_list) + 1]] <- data.frame(
            Metal = metal_label, Variable = var, Scheme = scheme, Segment = j,
            Metric = metric, B_Requested = B, B_Valid = as.integer(ci["B_Valid"]),
            Valid_Rate = as.numeric(ci["Valid_Rate"]), Median = as.numeric(ci["Median"]),
            CI_2.5 = as.numeric(ci["CI_2.5"]), CI_97.5 = as.numeric(ci["CI_97.5"]),
            CI_Status = if (is.finite(ci["Valid_Rate"]) && ci["Valid_Rate"] >= min_valid_rate) "Reported_same_segment_count" else "Insufficient_same_count_replicates",
            stringsAsFactors = FALSE
          )
        }
      }
    }
  } else {
    segment_summary_list[[1]] <- data.frame(Note = "Original analysis has no parseable Top interval segments; segment-specific CI not estimable")
  }

  list(detail = detail, summary = addon_bind_rows(summary_list), segment = addon_bind_rows(segment_summary_list))
}

addon_window_membership <- function(x, intervals) {
  inside <- rep(FALSE, length(x))
  for (i in seq_len(nrow(intervals))) {
    inside <- inside | (is.finite(x) & x >= intervals[i, 1] & x <= intervals[i, 2])
  }
  inside
}

addon_window_bootstrap <- function(dat, var, target_var, intervals, scheme,
                                   B = ADDON_WINDOW_BOOT_B, id_col = ADDON_ID_COL,
                                   min_valid_rate = ADDON_MIN_VALID_RATE) {
  base <- dat[is.finite(dat[[var]]) & is.finite(dat[[target_var]]), , drop = FALSE]
  if (scheme == "Article_Cluster" && (!id_col %in% names(base) || addon_article_count(base, id_col) < 2)) {
    return(list(summary = data.frame(Note = paste(var, scheme, "cannot bootstrap: missing or insufficient publication IDs")),
                detail = data.frame(Note = "No valid bootstrap replicates")))
  }
  vals_in <- vals_out <- diff_vals <- numeric(0)
  detail <- vector("list", B)
  for (b in seq_len(B)) {
    db <- tryCatch(addon_resample_data(base, scheme, id_col), error = function(e) NULL)
    if (is.null(db) || nrow(db) < 2) next
    inside <- addon_window_membership(db[[var]], intervals)
    rr_in <- db[[target_var]][inside & is.finite(db[[target_var]])]
    rr_out <- db[[target_var]][!inside & is.finite(db[[target_var]])]
    if (length(rr_in) >= 2 && length(rr_out) >= 2) {
      mi <- mean(rr_in)
      mo <- mean(rr_out)
      vals_in <- c(vals_in, mi)
      vals_out <- c(vals_out, mo)
      diff_vals <- c(diff_vals, mi - mo)
      detail[[b]] <- data.frame(Replicate = b, Mean_In = mi, Mean_Out = mo, Mean_Difference = mi - mo,
                                N_In = length(rr_in), N_Out = length(rr_out), stringsAsFactors = FALSE)
    }
  }
  ci_in <- addon_ci_row(vals_in, B, min_valid_rate)
  ci_out <- addon_ci_row(vals_out, B, min_valid_rate)
  ci_diff <- addon_ci_row(diff_vals, B, min_valid_rate)
  summary <- data.frame(
    Scheme = scheme, B_Requested = B,
    In_B_Valid = as.integer(ci_in["B_Valid"]), In_Valid_Rate = as.numeric(ci_in["Valid_Rate"]),
    In_Mean_Median = as.numeric(ci_in["Median"]), In_CI_2.5 = as.numeric(ci_in["CI_2.5"]), In_CI_97.5 = as.numeric(ci_in["CI_97.5"]),
    Out_B_Valid = as.integer(ci_out["B_Valid"]), Out_Valid_Rate = as.numeric(ci_out["Valid_Rate"]),
    Out_Mean_Median = as.numeric(ci_out["Median"]), Out_CI_2.5 = as.numeric(ci_out["CI_2.5"]), Out_CI_97.5 = as.numeric(ci_out["CI_97.5"]),
    Diff_B_Valid = as.integer(ci_diff["B_Valid"]), Diff_Valid_Rate = as.numeric(ci_diff["Valid_Rate"]),
    Diff_Median = as.numeric(ci_diff["Median"]), Diff_CI_2.5 = as.numeric(ci_diff["CI_2.5"]), Diff_CI_97.5 = as.numeric(ci_diff["CI_97.5"]),
    CI_Status = if (is.finite(ci_diff["Valid_Rate"]) && ci_diff["Valid_Rate"] >= min_valid_rate) "Reported" else "Insufficient_valid_replicates",
    stringsAsFactors = FALSE
  )
  list(summary = summary, detail = addon_bind_rows(detail))
}

addon_run_window_comparison <- function(data, resolved_vars, target_var,
                                        windows = ADDON_WINDOWS,
                                        B = ADDON_WINDOW_BOOT_B,
                                        id_col = ADDON_ID_COL,
                                        metal_label = ADDON_METAL_LABEL) {
  summary_list <- list()
  boot_list <- list()
  boot_detail_list <- list()
  raw_list <- list()
  plot_list <- list()

  for (requested in names(windows)) {
    actual <- resolved_vars[[requested]]
    if (is.null(actual) || is.na(actual) || !actual %in% names(data)) {
      summary_list[[length(summary_list) + 1]] <- data.frame(
        Metal = metal_label, Variable = requested, Status = "Variable_not_found", stringsAsFactors = FALSE
      )
      next
    }
    if (!is.numeric(data[[actual]])) {
      summary_list[[length(summary_list) + 1]] <- data.frame(
        Metal = metal_label, Variable = requested, Data_Column = actual, Status = "Resolved_column_not_numeric", stringsAsFactors = FALSE
      )
      next
    }
    intervals <- do.call(rbind, windows[[requested]])
    colnames(intervals) <- c("Lower", "Upper")
    d <- data[is.finite(data[[actual]]) & is.finite(data[[target_var]]), , drop = FALSE]
    if (nrow(d) < 4) next
    inside <- addon_window_membership(d[[actual]], intervals)
    group <- ifelse(inside, "Inside", "Outside")
    rr_in <- d[[target_var]][inside]
    rr_out <- d[[target_var]][!inside]
    if (length(rr_in) == 0 || length(rr_out) == 0) {
      summary_list[[length(summary_list) + 1]] <- data.frame(
        Metal = metal_label, Variable = requested,
        Window = paste(sprintf("%.6g-%.6g", intervals[, 1], intervals[, 2]), collapse = "; "),
        N_Total = nrow(d), N_In = length(rr_in), N_Out = length(rr_out),
        Status = "One_group_empty", stringsAsFactors = FALSE
      )
      next
    }

    test_welch <- tryCatch(stats::t.test(rr_in, rr_out), error = function(e) NULL)
    test_wilcox <- tryCatch(suppressWarnings(stats::wilcox.test(rr_in, rr_out, exact = FALSE)), error = function(e) NULL)
    mean_diff <- mean(rr_in) - mean(rr_out)
    window_text <- paste(sprintf("%.6g-%.6g", intervals[, 1], intervals[, 2]), collapse = "; ")

    summary_list[[length(summary_list) + 1]] <- data.frame(
      Metal = metal_label, Variable = requested, Data_Column = actual,
      Window_Definition = "Original_manuscript_window", Window = window_text,
      N_Total = nrow(d), N_In = length(rr_in), N_Out = length(rr_out),
      Articles_Total = addon_article_count(d, id_col),
      Articles_In = addon_article_count(d[inside, , drop = FALSE], id_col),
      Articles_Out = addon_article_count(d[!inside, , drop = FALSE], id_col),
      Mean_RR_In = mean(rr_in), SD_RR_In = if (length(rr_in) > 1) stats::sd(rr_in) else NA_real_,
      Median_RR_In = stats::median(rr_in), Q25_RR_In = addon_safe_quantile(rr_in, 0.25), Q75_RR_In = addon_safe_quantile(rr_in, 0.75),
      Mean_RR_Out = mean(rr_out), SD_RR_Out = if (length(rr_out) > 1) stats::sd(rr_out) else NA_real_,
      Median_RR_Out = stats::median(rr_out), Q25_RR_Out = addon_safe_quantile(rr_out, 0.25), Q75_RR_Out = addon_safe_quantile(rr_out, 0.75),
      Mean_Difference_In_Minus_Out = mean_diff,
      Welch_t_P = if (!is.null(test_welch)) test_welch$p.value else NA_real_,
      Wilcoxon_P = if (!is.null(test_wilcox)) test_wilcox$p.value else NA_real_,
      N_Missing_Article_ID = if (id_col %in% names(d)) sum(is.na(d[[id_col]]) | !nzchar(trimws(as.character(d[[id_col]])))) else nrow(d),
      Status = "Completed", stringsAsFactors = FALSE
    )

    for (scheme in c("Observation", "Article_Cluster")) {
      boot <- addon_window_bootstrap(d, actual, target_var, intervals, scheme, B, id_col)
      boot_summary <- boot$summary
      boot_summary$Metal <- metal_label
      boot_summary$Variable <- requested
      if (!"Window" %in% names(boot_summary)) boot_summary$Window <- window_text
      boot_list[[length(boot_list) + 1]] <- boot_summary
      boot_detail <- boot$detail
      boot_detail$Metal <- metal_label
      boot_detail$Variable <- requested
      boot_detail$Scheme <- scheme
      boot_detail_list[[length(boot_detail_list) + 1]] <- boot_detail
    }

    raw_list[[length(raw_list) + 1]] <- data.frame(
      Metal = metal_label, Variable = requested, Data_Column = actual,
      Window = window_text, Group = group, X = d[[actual]], RR = d[[target_var]],
      Article_ID = if (id_col %in% names(d)) as.character(d[[id_col]]) else NA_character_,
      stringsAsFactors = FALSE
    )
    plot_list[[requested]] <- data.frame(Group = factor(group, levels = c("Outside", "Inside")), RR = d[[target_var]])
  }

  list(summary = addon_bind_rows(summary_list), bootstrap = addon_bind_rows(boot_list),
       bootstrap_detail = addon_bind_rows(boot_detail_list),
       raw = addon_bind_rows(raw_list), plot_data = plot_list)
}

addon_category_bootstrap <- function(data, var, target_var, category_levels,
                                     top_pct, B = ADDON_CATEGORY_BOOT_B,
                                     id_col = ADDON_ID_COL) {
  base <- data[!is.na(data[[var]]) & is.finite(data[[target_var]]), , drop = FALSE]
  if (!id_col %in% names(base) || addon_article_count(base, id_col) < 2) return(data.frame(Note = "Article-cluster bootstrap unavailable: missing/insufficient ID"))

  detail <- list()
  for (b in seq_len(B)) {
    db <- tryCatch(addon_resample_data(base, "Article_Cluster", id_col), error = function(e) NULL)
    if (is.null(db) || nrow(db) < 5) next
    db <- db[!is.na(db[[var]]) & is.finite(db[[target_var]]), , drop = FALSE]
    if (nrow(db) < 5) next
    pct_now <- if (nrow(db) < 30) 0.40 else top_pct
    cut <- tryCatch(as.numeric(stats::quantile(db[[target_var]], 1 - pct_now, na.rm = TRUE, type = 7)), error = function(e) NA_real_)
    if (!is.finite(cut)) next
    high <- db[[target_var]] >= cut
    n_all <- nrow(db)
    n_high <- sum(high)
    if (n_high == 0 || n_all == 0) next

    cat_chr <- as.character(db[[var]])
    for (lev in category_levels) {
      idx_all <- cat_chr == lev
      idx_high <- idx_all & high
      n_cat <- sum(idx_all)
      n_cat_high <- sum(idx_high)
      if (n_cat == 0) {
        detail[[length(detail) + 1]] <- data.frame(Replicate = b, Category = lev,
                                                   Mean_RR_All = NA_real_, Mean_RR_High = NA_real_, Enrichment_Ratio = NA_real_,
                                                   N_All = 0L, N_High = 0L, stringsAsFactors = FALSE)
      } else {
        prop_all <- n_cat / n_all
        prop_high <- n_cat_high / n_high
        er <- if (prop_all > 0) prop_high / prop_all else NA_real_
        rr_all <- db[[target_var]][idx_all]
        rr_high <- db[[target_var]][idx_high]
        detail[[length(detail) + 1]] <- data.frame(Replicate = b, Category = lev,
                                                   Mean_RR_All = if (length(rr_all)) mean(rr_all) else NA_real_,
                                                   Mean_RR_High = if (length(rr_high)) mean(rr_high) else NA_real_,
                                                   Enrichment_Ratio = er, N_All = n_cat, N_High = n_cat_high,
                                                   stringsAsFactors = FALSE)
      }
    }
  }
  addon_bind_rows(detail)
}

addon_run_categorical_tests <- function(data, categorical_vars, target_var,
                                        original_categorical_results = NULL,
                                        B = ADDON_CATEGORY_BOOT_B,
                                        id_col = ADDON_ID_COL,
                                        min_valid_rate = ADDON_MIN_VALID_RATE,
                                        low_n = ADDON_LOW_CATEGORY_N,
                                        low_articles = ADDON_LOW_CATEGORY_ARTICLES,
                                        fisher_sim_B = ADDON_FISHER_SIM_B,
                                        metal_label = ADDON_METAL_LABEL) {
  summary_list <- list()
  omnibus_list <- list()
  boot_detail_list <- list()

  for (var in categorical_vars) {
    if (!var %in% names(data)) next
    d <- data[!is.na(data[[var]]) & is.finite(data[[target_var]]), , drop = FALSE]
    if (nrow(d) < 5) next
    cat_chr <- as.character(d[[var]])
    categories <- unique(cat_chr)
    if (length(categories) < 2) next

    old_cat <- if (!is.null(original_categorical_results)) original_categorical_results[[var]] else NULL
    has_old_top_pct <- !is.null(old_cat) && !is.null(old_cat$top_pct_used) && length(old_cat$top_pct_used) == 1 && is.finite(old_cat$top_pct_used)
    has_old_rr_cut <- !is.null(old_cat) && !is.null(old_cat$rr_threshold) && length(old_cat$rr_threshold) == 1 && is.finite(old_cat$rr_threshold)
    top_pct <- if (has_old_top_pct) old_cat$top_pct_used else if (nrow(d) < 30) 0.40 else 0.25
    rr_cut <- if (has_old_rr_cut) old_cat$rr_threshold else as.numeric(stats::quantile(d[[target_var]], 1 - top_pct, na.rm = TRUE, type = 7))
    high <- d[[target_var]] >= rr_cut

    high[is.na(high)] <- FALSE

    tab_all <- table(factor(cat_chr, levels = categories), factor(high, levels = c(FALSE, TRUE)))
    tab_all <- tab_all[rowSums(tab_all) > 0, colSums(tab_all) > 0, drop = FALSE]
    omnibus <- tryCatch({
      if (nrow(tab_all) >= 2 && ncol(tab_all) >= 2) {
        if (nrow(tab_all) > 2) stats::fisher.test(tab_all, simulate.p.value = TRUE, B = fisher_sim_B)
        else stats::fisher.test(tab_all)
      } else NULL
    }, error = function(e) NULL)
    omnibus_list[[length(omnibus_list) + 1]] <- data.frame(
      Metal = metal_label, Variable = var, N = nrow(d), N_Categories = length(categories),
      Top_Percent = top_pct * 100, RR_Threshold = rr_cut,
      Fisher_Omnibus_P = if (!is.null(omnibus)) omnibus$p.value else NA_real_,
      Test_Method = if (length(categories) > 2) "Fisher_exact_Monte_Carlo" else "Fisher_exact",
      Fisher_Simulations = if (length(categories) > 2) fisher_sim_B else NA_integer_,
      Status = if (!is.null(omnibus)) "Completed" else "Not_estimable", stringsAsFactors = FALSE
    )

    boot <- addon_category_bootstrap(d, var, target_var, categories, top_pct, B, id_col)
    if ("Note" %in% names(boot)) {
      boot_detail_list[[length(boot_detail_list) + 1]] <- data.frame(Metal = metal_label, Variable = var, boot, check.names = FALSE)
    } else {
      boot$Metal <- metal_label
      boot$Variable <- var
      boot_detail_list[[length(boot_detail_list) + 1]] <- boot
    }

    p_values <- rep(NA_real_, length(categories))
    rows <- vector("list", length(categories))
    for (i in seq_along(categories)) {
      lev <- categories[i]
      idx_cat <- cat_chr == lev
      idx_high <- idx_cat & high
      n_cat <- sum(idx_cat)
      n_cat_high <- sum(idx_high)
      n_other <- sum(!idx_cat)
      n_other_high <- sum(!idx_cat & high)
      prop_all <- n_cat / nrow(d)
      prop_high <- if (sum(high) > 0) n_cat_high / sum(high) else NA_real_
      er <- if (is.finite(prop_all) && prop_all > 0 && is.finite(prop_high)) prop_high / prop_all else NA_real_

      tab2 <- matrix(c(n_cat_high, n_cat - n_cat_high, n_other_high, n_other - n_other_high), nrow = 2, byrow = TRUE,
                     dimnames = list(c("Category", "Other"), c("High_RR", "Not_High_RR")))
      ft <- tryCatch(if (all(rowSums(tab2) > 0) && all(colSums(tab2) > 0)) stats::fisher.test(tab2) else NULL,
                     error = function(e) NULL)
      p_values[i] <- if (!is.null(ft)) ft$p.value else NA_real_
      or_value <- if (!is.null(ft) && !is.null(ft$estimate)) as.numeric(ft$estimate) else NA_real_
      rr_cat <- d[[target_var]][idx_cat]
      rr_high_cat <- d[[target_var]][idx_high]
      n_articles <- addon_article_count(d[idx_cat, , drop = FALSE], id_col)

      bd <- if ("Note" %in% names(boot)) data.frame() else boot[boot$Category == lev, , drop = FALSE]
      get_metric_ci <- function(metric) {
        if (nrow(bd) == 0 || !metric %in% names(bd)) return(c(B_Valid = 0, Valid_Rate = 0, Median = NA, CI_2.5 = NA, CI_97.5 = NA))
        addon_ci_row(bd[[metric]], B, min_valid_rate)
      }
      ci_mean <- get_metric_ci("Mean_RR_All")
      ci_high <- get_metric_ci("Mean_RR_High")
      ci_er <- get_metric_ci("Enrichment_Ratio")
      low_support <- n_cat < low_n || (!is.na(n_articles) && n_articles < low_articles) || n_cat_high < 5

      rows[[i]] <- data.frame(
        Metal = metal_label, Variable = var, Category = lev,
        N_All = n_cat, N_HighEff = n_cat_high, N_Other = n_other,
        N_Articles = n_articles,
        Prop_All = prop_all, Prop_HighEff = prop_high, Enrichment_Ratio = er,
        Mean_RR_All = if (length(rr_cat)) mean(rr_cat) else NA_real_,
        Mean_RR_All_Boot_Median = as.numeric(ci_mean["Median"]),
        Mean_RR_All_CI_2.5 = as.numeric(ci_mean["CI_2.5"]),
        Mean_RR_All_CI_97.5 = as.numeric(ci_mean["CI_97.5"]),
        Mean_RR_All_Boot_Valid = as.integer(ci_mean["B_Valid"]),
        Mean_RR_All_Boot_Valid_Rate = as.numeric(ci_mean["Valid_Rate"]),
        Mean_RR_HighEff = if (length(rr_high_cat)) mean(rr_high_cat) else NA_real_,
        Mean_RR_High_CI_2.5 = as.numeric(ci_high["CI_2.5"]),
        Mean_RR_High_CI_97.5 = as.numeric(ci_high["CI_97.5"]),
        Enrichment_CI_2.5 = as.numeric(ci_er["CI_2.5"]),
        Enrichment_CI_97.5 = as.numeric(ci_er["CI_97.5"]),
        Enrichment_Boot_Valid = as.integer(ci_er["B_Valid"]),
        Enrichment_Boot_Valid_Rate = as.numeric(ci_er["Valid_Rate"]),
        Fisher_Odds_Ratio = or_value, Fisher_P = if (!is.null(ft)) ft$p.value else NA_real_,
        Low_Support = low_support,
        Support_Status = if (low_support) "Low_support" else "Adequate_support",
        stringsAsFactors = FALSE
      )
    }
    var_table <- do.call(rbind, rows)
    var_table$Fisher_P_BH <- stats::p.adjust(var_table$Fisher_P, method = "BH")
    summary_list[[length(summary_list) + 1]] <- var_table
  }

  omnibus_table <- addon_bind_rows(omnibus_list)
  if ("Fisher_Omnibus_P" %in% names(omnibus_table)) {
    omnibus_table$Fisher_Omnibus_P_BH <- stats::p.adjust(omnibus_table$Fisher_Omnibus_P, method = "BH")
  }
  list(summary = addon_bind_rows(summary_list), omnibus = omnibus_table,
       bootstrap_detail = addon_bind_rows(boot_detail_list))
}

run_reviewer_category_repair <- function(input_path, output_dir, original_results,
                                         sheet_name = "Sheet1", target_var = "RR",
                                         B = ADDON_CATEGORY_BOOT_B,
                                         id_col = ADDON_ID_COL,
                                         metal_label = ADDON_METAL_LABEL) {
  if (!metal_label %in% c("As", "Cd", "Pb")) stop("metal_label must be As, Cd or Pb.")
  if (is.null(original_results) || is.null(original_results$categorical_results)) {
    stop("Original categorical_results missing; cannot reuse adaptive thresholds.")
  }

  seed_offset <- match(metal_label, c("As", "Cd", "Pb"))
  set.seed(ADDON_RANDOM_SEED + as.integer(seed_offset))

  dat <- addon_prepare_data(input_path, sheet_name, target_var)
  categorical_vars <- names(dat)[vapply(dat, function(x) is.factor(x) || is.character(x), logical(1))]
  categorical_vars <- setdiff(categorical_vars, c("ID", "First Author", "Location"))
  if (length(categorical_vars) == 0) stop("No categorical predictors detected; check types and names.")

  cat_result <- addon_run_categorical_tests(
    data = dat,
    categorical_vars = categorical_vars,
    target_var = target_var,
    original_categorical_results = original_results$categorical_results,
    B = B,
    id_col = id_col,
    metal_label = metal_label
  )

  resolved_pH <- addon_resolve_analysis_vars(dat, requested_vars = "Initial_pH")
  pH_window_result <- addon_run_window_comparison(
    data = dat,
    resolved_vars = resolved_pH,
    target_var = target_var,
    windows = ADDON_WINDOWS["Initial_pH"],
    B = ADDON_WINDOW_BOOT_B,
    id_col = id_col,
    metal_label = metal_label
  )

  addon_dir <- file.path(output_dir, "Reviewer_Additional_Analyses")
  if (!dir.exists(addon_dir)) dir.create(addon_dir, recursive = TRUE)

  qc <- data.frame(
    Metal = metal_label,
    Input_File = normalizePath(input_path, winslash = "/", mustWork = FALSE),
    Sheet = sheet_name,
    Response_Column = target_var,
    Response_Interpretation = "RR is the retained data-column name and corresponds to IE in the manuscript.",
    N_Observations = nrow(dat),
    N_Articles = addon_article_count(dat, id_col),
    N_Categorical_Variables = length(categorical_vars),
    Category_Bootstrap_B = B,
    Final_Initial_pH_Window = "6.81-7.75",
    Initial_pH_Window_Bootstrap_B = ADDON_WINDOW_BOOT_B,
    Article_ID_Column = id_col,
    stringsAsFactors = FALSE
  )

  source_workbook <- file.path(addon_dir, paste0(metal_label, "_Reviewer_Additional_Analyses.xlsx"))

  if (!file.exists(source_workbook)) {
    source_candidates <- list.files(
      addon_dir,
      pattern = "^[A-Za-z]+_Reviewer_Additional_Analyses\\.xlsx$",
      full.names = TRUE,
      ignore.case = TRUE
    )
    if (length(source_candidates) == 1L) source_workbook <- source_candidates[1]
  }
  if (!file.exists(source_workbook)) stop("Run the full original analysis or provide its original workbook before category repair.")
  corrected_workbook <- file.path(addon_dir, paste0(metal_label, "_Reviewer_Additional_Analyses_Corrected.xlsx"))
  existing_sheets <- list()
  if (file.exists(source_workbook)) {
    source_sheet_names <- tryCatch(readxl::excel_sheets(source_workbook), error = function(e) character(0))
    for (sh in source_sheet_names) {
      sh_data <- tryCatch(as.data.frame(readxl::read_excel(source_workbook, sheet = sh)), error = function(e) NULL)
      if (!is.null(sh_data)) {
        if (ncol(sh_data) == 0L) sh_data <- data.frame(Note = character(0))
        if ("Metal" %in% names(sh_data) && nrow(sh_data) > 0L) sh_data$Metal <- rep(metal_label, nrow(sh_data))
        existing_sheets[[sh]] <- sh_data
      }
    }
  }
  merge_pH_rows <- function(old_sheet, new_sheet) {
    if (is.null(new_sheet) || nrow(new_sheet) == 0L) return(old_sheet)
    if (is.null(old_sheet) || nrow(old_sheet) == 0L || !"Variable" %in% names(old_sheet)) return(new_sheet)
    if (!"Variable" %in% names(new_sheet)) return(old_sheet)
    keep <- is.na(old_sheet$Variable) | as.character(old_sheet$Variable) != "Initial_pH"
    addon_bind_rows(list(old_sheet[keep, , drop = FALSE], new_sheet))
  }

  existing_sheets$Category_Repair_QC <- qc
  existing_sheets$Cat_Stats_CI <- cat_result$summary
  existing_sheets$Cat_Omnibus <- cat_result$omnibus
  existing_sheets$Cat_Boot_Detail <- cat_result$bootstrap_detail
  existing_sheets$Window_Compare <- merge_pH_rows(existing_sheets$Window_Compare, pH_window_result$summary)
  existing_sheets$Window_BootCI <- merge_pH_rows(existing_sheets$Window_BootCI, pH_window_result$bootstrap)
  existing_sheets$Window_BootDetail <- merge_pH_rows(existing_sheets$Window_BootDetail, pH_window_result$bootstrap_detail)
  existing_sheets$Window_RawData <- merge_pH_rows(existing_sheets$Window_RawData, pH_window_result$raw)

  if (is.null(existing_sheets$Config) || !all(c("Parameter", "Value") %in% names(existing_sheets$Config))) {
    existing_sheets$Config <- data.frame(Parameter = character(0), Value = character(0), stringsAsFactors = FALSE)
  }
  cfg <- existing_sheets$Config
  metal_cfg_row <- which(as.character(cfg$Parameter) == "Metal")
  if (length(metal_cfg_row) > 0) cfg$Value[metal_cfg_row] <- metal_label
  pH_cfg_row <- which(as.character(cfg$Parameter) == "Window_Initial_pH")
  if (length(pH_cfg_row) > 0) {
    cfg$Value[pH_cfg_row] <- "6.81-7.75"
  } else {
    cfg <- rbind(cfg, data.frame(Parameter = "Window_Initial_pH", Value = "6.81-7.75", stringsAsFactors = FALSE))
  }
  existing_sheets$Config <- cfg

  writexl::write_xlsx(existing_sheets, path = corrected_workbook)
  output_file <- corrected_workbook

  pH_plot_data <- pH_window_result$plot_data[["Initial_pH"]]
  if (!is.null(pH_plot_data) && nrow(pH_plot_data) > 0) {
    pH_plot <- ggplot2::ggplot(pH_plot_data, ggplot2::aes(x = Group, y = RR, fill = Group)) +
      ggplot2::geom_boxplot(width = 0.55, alpha = 0.65, outlier.shape = NA) +
      ggplot2::geom_jitter(width = 0.15, alpha = 0.25, size = 1.2) +
      ggplot2::labs(title = paste0(metal_label, " | Initial pH | final window 6.81-7.75"), x = NULL, y = "RR (IE)") +
      ggplot2::theme_bw() + ggplot2::theme(legend.position = "none")
    ggplot2::ggsave(
      file.path(addon_dir, paste0(metal_label, "_Window_InOut_Initial_pH_FinalWindow.png")),
      pH_plot, width = 7, height = 5, dpi = 300
    )
  }

  writeLines(c(
    "Corrected categorical-variable statistical analysis",
    paste0("Metal: ", metal_label),
    paste0("Input: ", normalizePath(input_path, winslash = "/", mustWork = FALSE)),
    paste0("Bootstrap replicates: ", B),
    "The original LOESS + WKDE analysis and continuous-variable Bootstrap results were not rerun or modified.",
    "If a previous full reviewer workbook existed, a corrected copy was created; the original workbook was left untouched.",
    "In the corrected copy, Metal labels were standardized to the metal identified from the input filename.",
    "Only the Initial pH inside/outside comparison and its bootstrap were recalculated using the final 6.81-7.75 window; APD and PV window results were retained.",
    "The high-response indicator is RR >= the original variable-specific Top25%/Top40% threshold.",
    "Missing high-response flags are treated as FALSE only after non-finite RR rows have been removed.",
    "RR is the retained data-column name and corresponds to IE in the manuscript.",
    "Category-specific enrichment ratios and category means are accompanied by article-cluster Bootstrap confidence intervals.",
    "Low-support categories remain in the output and are flagged; they should not be treated as strong material recommendations."
  ), con = file.path(addon_dir, paste0(metal_label, "_Categorical_Statistics_Corrected_Readme.txt")), useBytes = TRUE)

  cat("Categorical repair complete: ", output_file, "\n")
  invisible(list(qc = qc, categorical = cat_result, output_file = output_file))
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

addon_cross_metal_overlap_probability <- function(workbook_paths, output_dir) {
  metals <- c("As", "Cd", "Pb")
  if (is.null(names(workbook_paths)) || !all(metals %in% names(workbook_paths))) {
    return(data.frame(Status = "Skipped: configure named As/Cd/Pb workbook paths"))
  }
  paths <- as.character(workbook_paths[metals])
  if (any(is.na(paths) | !nzchar(trimws(paths)) | !file.exists(paths))) {
    return(data.frame(Status = "Skipped: one or more As/Cd/Pb workbook paths are blank or do not exist"))
  }

  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  detail_by_metal <- list()
  for (m in metals) {
    detail_by_metal[[m]] <- tryCatch(
      as.data.frame(readxl::read_excel(workbook_paths[[m]], sheet = "ContBoot_Detail")),
      error = function(e) NULL
    )
    if (is.null(detail_by_metal[[m]])) {
      return(data.frame(Status = paste0("Skipped: cannot read ContBoot_Detail for ", m)))
    }

    variable_col <- if ("Variable" %in% names(detail_by_metal[[m]])) {
      "Variable"
    } else if ("Requested_Variable" %in% names(detail_by_metal[[m]])) {
      "Requested_Variable"
    } else {
      NA_character_
    }
    required_cols <- c("Scheme", "Replicate", "Top_Intervals", "Status")
    if (is.na(variable_col) || !all(required_cols %in% names(detail_by_metal[[m]]))) {
      return(data.frame(Status = paste0("Skipped: missing required ContBoot_Detail columns for ", m,
                                        "; detected variable column = ", variable_col)))
    }
    detail_by_metal[[m]]$.Overlap_Variable <- as.character(detail_by_metal[[m]][[variable_col]])
  }

  variables <- c("Average_Pore_Diameter", "Pore_Volume", "Initial_pH")
  schemes <- c("Observation", "Article_Cluster")
  result <- list()
  for (v in variables) {
    for (sc in schemes) {
      max_rep <- vapply(metals, function(m) {
        z <- detail_by_metal[[m]]
        rr <- suppressWarnings(as.integer(z$Replicate[!is.na(z$.Overlap_Variable) & z$.Overlap_Variable == v & z$Scheme == sc & is.finite(z$Replicate)]))
        if (length(rr) == 0) 0L else max(rr, na.rm = TRUE)
      }, integer(1))
      n_rep <- min(max_rep)
      if (n_rep < 1) {
        result[[length(result) + 1]] <- data.frame(Variable = v, Scheme = sc, B_Triplets = 0L,
                                                   B_Valid_Triplets = 0L, N_Overlap = 0L, Overlap_Probability = NA_real_,
                                                   MonteCarlo_CI_2.5 = NA_real_, MonteCarlo_CI_97.5 = NA_real_, Status = "No_common_replicate_indices")
        next
      }
      valid_triplets <- 0L
      overlap_n <- 0L
      overlap_ranges <- list()
      for (b in seq_len(n_rep)) {
        mats <- list()
        triplet_ok <- TRUE
        for (m in metals) {
          z <- detail_by_metal[[m]]
          hit <- z[!is.na(z$.Overlap_Variable) & z$.Overlap_Variable == v & z$Scheme == sc & z$Replicate == b & !is.na(z$Status) & z$Status == "Valid_Top_range", , drop = FALSE]
          if (nrow(hit) != 1) { triplet_ok <- FALSE; break }
          mat <- addon_parse_intervals(hit$Top_Intervals[1])
          if (nrow(mat) == 0) { triplet_ok <- FALSE; break }
          mats[[m]] <- mat
        }
        if (!triplet_ok) next
        valid_triplets <- valid_triplets + 1L
        common <- addon_intersect_interval_sets(mats$As, mats$Cd)
        common <- addon_intersect_interval_sets(common, mats$Pb)
        if (nrow(common) > 0) {
          overlap_n <- overlap_n + 1L
          overlap_ranges[[length(overlap_ranges) + 1]] <- data.frame(
            Replicate = b, Common_Intervals = paste(sprintf("%.6f-%.6f", common[, 1], common[, 2]), collapse = "; "),
            Common_Envelope_Lower = min(common[, 1]), Common_Envelope_Upper = max(common[, 2]),
            stringsAsFactors = FALSE
          )
        }
      }
      p <- if (valid_triplets > 0) overlap_n / valid_triplets else NA_real_
      ci <- if (valid_triplets > 0) tryCatch(stats::binom.test(overlap_n, valid_triplets)$conf.int, error = function(e) c(NA_real_, NA_real_)) else c(NA_real_, NA_real_)
      result[[length(result) + 1]] <- data.frame(
        Variable = v, Scheme = sc, B_Triplets = n_rep, B_Valid_Triplets = valid_triplets,
        N_Overlap = overlap_n, Overlap_Probability = p,
        MonteCarlo_CI_2.5 = ci[1], MonteCarlo_CI_97.5 = ci[2],
        Interpretation = "Independent per-metal resampling; binomial CI reflects Monte Carlo uncertainty, not a joint article-level CI",
        Status = if (valid_triplets > 0) "Completed" else "No_valid_triplets",
        stringsAsFactors = FALSE
      )
      if (length(overlap_ranges) > 0) {
        write.csv(do.call(rbind, overlap_ranges),
                  file.path(output_dir, paste0("CrossMetal_Overlap_", sc, "_", gsub("[^A-Za-z0-9]+", "_", v), ".csv")),
                  row.names = FALSE, fileEncoding = "UTF-8")
      }
    }
  }
  out <- addon_bind_rows(result)
  writexl::write_xlsx(list(Cross_Metal_Overlap = out),
                      path = file.path(output_dir, "Cross_Metal_Overlap_Probability.xlsx"))
  out
}

run_reviewer_additional_analyses <- function(input_path, output_dir,
                                             original_results,
                                             sheet_name = "Sheet1",
                                             target_var = "RR",
                                             loess_span = 0.75,
                                             loess_peak_threshold = 0.75,
                                             wkde_n = 512,
                                             wkde_central_mass = 0.85,
                                             B_cont = ADDON_BOOT_B,
                                             B_window = ADDON_WINDOW_BOOT_B,
                                             B_category = ADDON_CATEGORY_BOOT_B,
                                             windows = ADDON_WINDOWS,
                                             metal_label = ADDON_METAL_LABEL) {
  cat("\n============================================================\n")
  cat("Starting reviewer-requested supplementary analyses (base results unchanged)\n")
  cat("Continuous bootstrap covers all numeric_vars: ", B_cont, " replicates per scheme\n")
  cat("Window comparisons cover APD, PV and Initial_pH only; categorical identification follows the original rule.\n")
  cat("============================================================\n")
  seed_offset <- match(metal_label, c("As", "Cd", "Pb"))
  if (is.na(seed_offset)) seed_offset <- 0L
  actual_seed <- ADDON_RANDOM_SEED + as.integer(seed_offset)
  set.seed(actual_seed)

  addon_dir <- file.path(output_dir, "Reviewer_Additional_Analyses")
  if (!dir.exists(addon_dir)) dir.create(addon_dir, recursive = TRUE)

  dat <- addon_prepare_data(input_path, sheet_name, target_var)
  id_col <- ADDON_ID_COL
  if (!id_col %in% names(dat)) warning("Publication ID column not found: ", id_col, "; Article_Cluster bootstrap will be unavailable.")

  numeric_vars <- names(dat)[vapply(dat, is.numeric, logical(1)) & names(dat) != target_var]
  categorical_vars <- names(dat)[vapply(dat, function(x) is.factor(x) || is.character(x), logical(1))]
  exclude_vars <- c("ID", "First Author", "Location")
  numeric_vars <- setdiff(numeric_vars, exclude_vars)
  categorical_vars <- setdiff(categorical_vars, exclude_vars)

  resolved <- addon_resolve_analysis_vars(dat)
  qc <- data.frame(
    Metal = metal_label,
    Input_File = normalizePath(input_path, winslash = "/", mustWork = FALSE),
    Sheet = sheet_name, N_Rows_After_Target_Filter = nrow(dat),
    ID_Column_Found = id_col %in% names(dat),
    N_Articles = addon_article_count(dat, id_col),
    N_Missing_ID = if (id_col %in% names(dat)) sum(is.na(dat[[id_col]]) | !nzchar(trimws(as.character(dat[[id_col]])))) else nrow(dat),
    N_Numeric_Variables = length(numeric_vars), N_Categorical_Variables = length(categorical_vars),
    B_Continuous = B_cont, B_Window = B_window, B_Category = B_category,
    Min_Valid_Rate = ADDON_MIN_VALID_RATE, Random_Seed_Used = actual_seed,
    stringsAsFactors = FALSE
  )

  var_map <- data.frame(
    Requested_Variable = names(ADDON_WINDOWS),
    Actual_Data_Column = vapply(names(ADDON_WINDOWS), function(x) if (!is.null(resolved[[x]])) resolved[[x]] else NA_character_, character(1)),
    stringsAsFactors = FALSE
  )

  cont_detail <- list()
  cont_summary <- list()
  cont_segment <- list()
  continuous_var_map <- data.frame(
    Variable = numeric_vars,
    N_Nonmissing = vapply(numeric_vars, function(v) sum(is.finite(dat[[v]])), integer(1)),
    N_Articles = vapply(numeric_vars, function(v) addon_article_count(dat[is.finite(dat[[v]]) & is.finite(dat[[target_var]]), , drop = FALSE], id_col), integer(1)),
    Baseline_Result_Available = vapply(numeric_vars, function(v) {
      !is.null(original_results$numeric_results) && !is.null(original_results$numeric_results[[v]])
    }, logical(1)),
    stringsAsFactors = FALSE
  )

  if (length(numeric_vars) == 0) {
    cont_summary[[1]] <- data.frame(
      Metal = metal_label, Variable = NA_character_, Scheme = NA_character_,
      Status = "No_continuous_predictors_detected_by_original_rule",
      stringsAsFactors = FALSE
    )
  } else {
    for (actual in numeric_vars) {
      cat(sprintf("\n[Continuous-variable bootstrap] %s | %s\n", metal_label, actual))
      if (!is.numeric(dat[[actual]])) {
        cont_summary[[length(cont_summary) + 1]] <- data.frame(
          Metal = metal_label, Variable = actual, Data_Column = actual,
          Status = "Detected_variable_is_not_numeric", stringsAsFactors = FALSE
        )
        next
      }

      baseline <- if (!is.null(original_results$numeric_results)) original_results$numeric_results[[actual]] else NULL
      boot <- addon_bootstrap_continuous(
        data = dat, var = actual, target_var = target_var,
        baseline_result = baseline,
        loess_span = loess_span, loess_peak_threshold = loess_peak_threshold,
        wkde_n = wkde_n, wkde_central_mass = wkde_central_mass,
        B = B_cont, id_col = id_col, metal_label = metal_label
      )
      boot$detail$Data_Column <- actual
      boot$summary$Data_Column <- actual
      boot$segment$Data_Column <- actual
      cont_detail[[actual]] <- boot$detail
      cont_summary[[actual]] <- boot$summary
      cont_segment[[actual]] <- boot$segment
    }
  }

  window_result <- addon_run_window_comparison(
    data = dat, resolved_vars = resolved, target_var = target_var,
    windows = windows, B = B_window, id_col = id_col, metal_label = metal_label
  )

  cat_result <- addon_run_categorical_tests(
    data = dat, categorical_vars = categorical_vars, target_var = target_var,
    original_categorical_results = original_results$categorical_results,
    B = B_category, id_col = id_col, metal_label = metal_label
  )

  output_sheets <- list(
    "Addon_QC" = qc,
    "Variable_Map" = var_map,
    "ContBoot_Variable_Map" = continuous_var_map,
    "ContBoot_Summary" = addon_bind_rows(cont_summary),
    "ContBoot_Detail" = addon_bind_rows(cont_detail),
    "ContBoot_SegmentCI" = addon_bind_rows(cont_segment),
    "Window_Compare" = window_result$summary,
    "Window_BootCI" = window_result$bootstrap,
    "Window_BootDetail" = window_result$bootstrap_detail,
    "Window_RawData" = window_result$raw,
    "Cat_Stats_CI" = cat_result$summary,
    "Cat_Omnibus" = cat_result$omnibus,
    "Cat_Boot_Detail" = cat_result$bootstrap_detail,
    "Config" = data.frame(
      Parameter = c("Metal", "Article_ID", "Continuous_Bootstrap_B", "Window_Bootstrap_B", "Category_Bootstrap_B",
                    "Minimum_Bootstrap_Valid_Rate", "Low_Category_N", "Low_Category_Articles", "Random_Seed_Base",
                    "Random_Seed_Used", "N_Continuous_Bootstrap_Variables", "Continuous_Bootstrap_Variables",
                    "Window_APD", "Window_PV", "Window_Initial_pH"),
      Value = c(metal_label, id_col, B_cont, B_window, B_category, ADDON_MIN_VALID_RATE,
                ADDON_LOW_CATEGORY_N, ADDON_LOW_CATEGORY_ARTICLES, ADDON_RANDOM_SEED, actual_seed,
                length(numeric_vars), paste(numeric_vars, collapse = "; "),
                paste(unlist(windows$Average_Pore_Diameter), collapse = "-"),
                paste(unlist(windows$Pore_Volume), collapse = "-"),
                paste(unlist(windows$Initial_pH), collapse = "-")),
      stringsAsFactors = FALSE
    )
  )
  writexl::write_xlsx(output_sheets, path = file.path(addon_dir, paste0(metal_label, "_Reviewer_Additional_Analyses.xlsx")))

  cross_metal_overlap <- if (isTRUE(ADDON_RUN_CROSS_METAL_OVERLAP)) {
    addon_cross_metal_overlap_probability(ADDON_CROSS_METAL_WORKBOOKS, addon_dir)
  } else {
    data.frame(Status = "Not run; after all three metal workbooks are updated, set ADDON_RUN_CROSS_METAL_OVERLAP <- TRUE and rerun the cross-metal helper manually")
  }

  if (length(window_result$plot_data) > 0) {
    for (nm in names(window_result$plot_data)) {
      pd <- window_result$plot_data[[nm]]
      if (is.null(pd) || nrow(pd) == 0) next
      p <- ggplot2::ggplot(pd, ggplot2::aes(x = Group, y = RR, fill = Group)) +
        ggplot2::geom_boxplot(width = 0.55, alpha = 0.65, outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.15, alpha = 0.25, size = 1.2) +
        ggplot2::labs(title = paste0(metal_label, " | ", nm, " | RR inside vs outside manuscript window"),
                      x = NULL, y = "RR") +
        ggplot2::theme_bw() + ggplot2::theme(legend.position = "none")
      ggplot2::ggsave(file.path(addon_dir, paste0(metal_label, "_Window_InOut_", gsub("[^A-Za-z0-9]+", "_", nm), ".png")),
                      p, width = 7, height = 5, dpi = 300)
    }
  }

  report_file <- file.path(addon_dir, paste0(metal_label, "_Additional_Analysis_Readme.txt"))
  writeLines(c(
    "LDHs reviewer-requested additional analyses",
    "",
    "The original LOESS + WKDE + union + Top25%/Top40% analyses were not changed.",
    "No predictor (including Material) was newly excluded by the add-on module.",
    "Continuous bootstrap covers ALL continuous predictors identified by the original numeric_vars rule, not only APD/PV/Initial_pH.",
    "For every detected continuous predictor, both Observation and Article_Cluster bootstrap are run.",
    "APD/PV/Initial_pH are used only for the manuscript-window inside/outside comparison; they do not limit the continuous bootstrap variable list.",
    "Continuous bootstrap re-runs the original analysis functions on resampled data.",
    "Article_Cluster resampling samples article IDs (ID) with replacement and retains all rows within each selected article.",
    "Window comparisons use the manuscript-reported APD/PV/Initial_pH windows configured in ADDON_WINDOWS.",
    "Mean difference is RR_inside minus RR_outside. Welch t-test and Wilcoxon rank-sum p-values are reported.",
    "Window bootstrap reports percentile CIs for group means and their difference under observation and article-cluster resampling.",
    "Categorical tests use Fisher exact tests for category enrichment in the original adaptive Top25%/Top40% high-RR group.",
    "Category mean RR and enrichment-ratio CIs use article-cluster bootstrap.",
    "Bootstrap CIs are suppressed when valid replicate rate is below ADDON_MIN_VALID_RATE.",
    "Low-support categories are flagged when N_All < ADDON_LOW_CATEGORY_N, article count < ADDON_LOW_CATEGORY_ARTICLES, or N_HighEff < 5.",
    "The add-on output is written separately and does not overwrite the original results workbook."
  ), con = report_file, useBytes = TRUE)

  cat("Supplementary analyses complete. Output: ", addon_dir, "\n")
  invisible(list(qc = qc, variable_map = var_map,
                 continuous_variable_map = continuous_var_map,
                 continuous = cont_summary,
                 window = window_result, categorical = cat_result,
                 cross_metal_overlap = cross_metal_overlap,
                 output_dir = addon_dir))
}

# =============================================================================

# =============================================================================

if (!ADDON_EXECUTION_MODE %in% c("category_repair_only", "cross_metal_only", "full")) {
  stop("ADDON_EXECUTION_MODE must be category_repair_only, cross_metal_only or full.")
}

if (ADDON_EXECUTION_MODE == "category_repair_only") {
  if (window_profile != "historical") stop("Category repair reuses historical APD/PV comparisons. Run full mode for a different window profile.")
  category_repair_results <- run_reviewer_category_repair(
    input_path = input_file,
    output_dir = output_directory,
    original_results = results,
    sheet_name = "Sheet1",
    target_var = "RR",
    B = ADDON_CATEGORY_BOOT_B,
    id_col = ADDON_ID_COL,
    metal_label = ADDON_METAL_LABEL
  )
  cat("Categorical repair complete; continuous bootstrap not rerun. Initial-pH window comparison updated.\n")

} else if (ADDON_EXECUTION_MODE == "cross_metal_only") {
  cross_metal_results <- addon_cross_metal_overlap_probability(
    ADDON_CROSS_METAL_WORKBOOKS,
    output_dir = file.path(output_directory, "Reviewer_Additional_Analyses")
  )
  print(cross_metal_results)

} else if (ADDON_EXECUTION_MODE == "full") {
  additional_results <- run_reviewer_additional_analyses(
    input_path = input_file,
    output_dir = output_directory,
    original_results = results,
    sheet_name = "Sheet1",
    target_var = "RR",
    loess_span = 0.75,
    loess_peak_threshold = 0.75,
    wkde_n = 512,
    wkde_central_mass = 0.85,
    B_cont = ADDON_BOOT_B,
    B_window = ADDON_WINDOW_BOOT_B,
    B_category = ADDON_CATEGORY_BOOT_B,
    windows = ADDON_WINDOWS,
    metal_label = ADDON_METAL_LABEL
  )
  cat("Base and supplementary analyses completed.\n")
}

cat("The historical response column RR corresponds to IE in the manuscript.\n")
cat("Execution mode: ", ADDON_EXECUTION_MODE, "; metal: ", ADDON_METAL_LABEL, "\n")

#

# ADDON_CROSS_METAL_WORKBOOKS <- c(
# )
# ADDON_EXECUTION_MODE <- "cross_metal_only"

# Environment of this run, not a reconstruction of the historical analysis environment.
dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path(output_directory, "SessionInfo.txt"))
