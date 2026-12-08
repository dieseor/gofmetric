multiplier_bootstrap_gof <- function(data,
                                     spec,
                                     null,
                                     statistics = c("ks", "cvm"),
                                     ks_grid = NULL,
                                     B = 5000,
                                     alpha = 0.05,
                                     multipliers = NULL,
                                     n_cores = 1,
                                     seed = NULL,
                                     observed_theta_hat = NULL,
                                     bootstrap_method = c("reestimated",
                                                          "fast_multiplier"),
                                     keep = list(bootstrap_statistics = TRUE,
                                                 bootstrap_thetas = FALSE),
                                     control = list()) {
  ## Arguments
  check_deriv_selector(control$derivative_method)
  check_integer_argument(B, "B")
  check_integer_argument(n_cores, "n_cores")
  if (!is_finite_numeric_scalar(alpha) || alpha <= 0 || alpha >= 1) {
    stop("`alpha` must be a single number in (0, 1).", call. = FALSE)
  }
  # Restore the caller's RNG state when a seed is supplied
  if (!is.null(seed)) {
    check_integer_argument(seed, "seed", lower = -.Machine$integer.max)
    restore_rng <- save_rng_state()
    on.exit(restore_rng(), add = TRUE)
  }
  # Model, null hypothesis, statistics and outputs to keep
  validate_model_spec(spec)
  null <- validate_null_object(null)
  statistics <- normalize_requested_statistics(statistics)
  bootstrap_method <- match.arg(bootstrap_method)
  keep <- normalize_keep_options(keep)
  keep_profiles <- isTRUE(keep[["observed_profiles"]])

  B <- as.integer(B)
  n_cores <- as.integer(n_cores)
  want_ks <- "ks" %in% statistics
  want_cvm <- "cvm" %in% statistics
  if (want_ks) check_ks_grid(ks_grid)

  admit_fixed_centers <- want_ks && !is.null(ks_grid) &&
    !is_sample_unique_distance_ks_grid(ks_grid) &&
      is.function(spec$normalize_centers)
  data_normalized <- spec_normalize_data(spec, data, control,
                                         keep_scale = admit_fixed_centers)
  n <- spec_n_obs(spec, data_normalized, control)
  # Default KS grid: centers at the sample points
  if (want_ks && is.null(ks_grid)) {
    ks_grid <- make_sample_unique_distance_ks_grid()
  }

  # Multiplier distribution; the bootstrap process is scaled by mean / sd
  multiplier_spec <- resolve_multiplier_spec(multipliers)
  scale_factor <- multiplier_spec$mean / multiplier_spec$sd


  ## Observed statistics
  # Normalize fixed centers with the data scale. Return the original grid.
  ks_grid_admitted <- ks_grid
  if (admit_fixed_centers) {
    reference_scale <- attr(data_normalized, "input_scale", exact = TRUE)
    attr(data_normalized, "input_scale") <- NULL
    ks_grid_admitted$omega_grid <- spec$normalize_centers(
      ks_grid[["omega_grid"]], control, reference_scale
    )
  }
  # Distances from the data to the fixed centers, computed once
  fixed_ks_distances <- if (want_ks && !is_sample_unique_distance_ks_grid(ks_grid)) {
    fixed_ks_distance_matrix(data_normalized, spec,
                             ks_grid_admitted[["omega_grid"]], control,
                             omega_input = ks_grid[["omega_grid"]])
  }
  # Use the specified parameter under a simple null, or fit under a composite null
  theta_hat <- if (is.null(observed_theta_hat)) {
    fit_theta <- spec$fit_theta
    if (identical(null$type, "composite")) {
      fit_theta <- spec$fit_observed_theta %||% fit_theta
    }
    fit_theta(data = data_normalized, weights = NULL, null = null,
              control = control)
  } else {
    observed_theta_hat
  }

  # Refit when the fitted parameter makes the fast correction nonregular
  requested_fast <- identical(bootstrap_method, "fast_multiplier")
  fallback_reason <- NA_character_
  if (requested_fast && identical(null$type, "composite") &&
      is.function(spec$fast_multiplier_fallback)) {
    fallback_reason <-
      spec$fast_multiplier_fallback(data_normalized, theta_hat, control) %||%
      NA_character_
  }
  fallback_to_reestimated <- !is.na(fallback_reason)
  use_fast <- requested_fast && !fallback_to_reestimated
  effective_bootstrap_method <- if (fallback_to_reestimated) "reestimated" else
    bootstrap_method

  # Fast sample-point grids use sorted distances instead of full processes
  use_lightweight_sample_ks_prep <- use_fast && want_ks &&
    is_sample_unique_distance_ks_grid(ks_grid)
  use_lightweight_cvm_prep <- use_fast && want_cvm

  ks_prep <- if (want_ks) {
    prep_ks_obs(
      data = data_normalized,
      spec = spec,
      theta_hat = theta_hat,
      ks_grid = ks_grid_admitted,
      control = control,
      light = use_lightweight_sample_ks_prep,
      share_cvm_statistic = use_lightweight_sample_ks_prep &&
        use_lightweight_cvm_prep && want_cvm,
      fixed_distances = fixed_ks_distances,
      keep_profiles = keep_profiles
    )
  } else {
    NULL
  }

  # Share profiles for KS and CvM on the sample grid
  cvm_prep <- if (want_cvm) {
    if (isTRUE(use_lightweight_cvm_prep) &&
        isTRUE(ks_prep$light) &&
        identical(
          ks_prep$ks_grid_mode %||% "", "sample_points_unique_distances")) {
      prep_cvm_obs_from_sample_ks(data = data_normalized, spec = spec,
                                  theta_hat = theta_hat, ks_prep = ks_prep,
                                  control = control)
    } else if (!use_fast &&
               isTRUE(want_ks) && !isTRUE(ks_prep$light) &&
               identical(ks_prep$ks_grid_mode %||% "", "sample_points_unique_distances")) {
      prep_cvm_obs_from_full_sample_ks(ks_prep)
    } else {
      prep_cvm_obs(data = data_normalized, spec = spec, theta_hat = theta_hat,
                   control = control, light = use_lightweight_cvm_prep,
                   keep_profiles = keep_profiles)
    }
  } else {
    NULL
  }

  ## Bootstrap
  # Auxiliary draws without their own seed continue the multiplier RNG stream
  if (!is.null(seed)) {
    set.seed(seed)
  }
  # Multipliers zeta_1, ..., zeta_n of the paper, one bootstrap replicate per row
  zeta <- generate_multiplier_matrix(
    B = B,
    n = n,
    multiplier_spec = multiplier_spec
  )
  zeta_bar <- rowMeans(zeta)
  # An all-zero row of multipliers is the zero measure: keep it as zeros
  zero_mean_rows <- which(zeta_bar == 0)
  zero_multiplier_rows <- zero_mean_rows[
    rowSums(zeta[zero_mean_rows, , drop = FALSE] != 0) == 0
  ]
  zeta_bar[zero_multiplier_rows] <- 1
  # Weights zeta_i / zeta_bar of the bootstrap measure P_n^*
  W <- zeta / zeta_bar

  # No more workers than replicates
  n_cores_effective <- min(n_cores, B)

  # The fast bootstrap is only for composite nulls
  fast_options <- if (requested_fast) {
    if (!identical(null$type, "composite")) {
      stop("The fast multiplier branch is only implemented for composite ",
           "nulls.")
    }
    list(
      cache_corrections = normalize_fast_cache(
        control$fast_multiplier_cache_corrections %||% "auto"
      )
    )
  }

  # Bootstrap statistics: fast (one fit) or reestimated (one fit per replicate)
  if (use_fast) {
    chunk_results <- list(run_fast_bootstrap(
      weight_matrix = W,
      spec = spec,
      data = data_normalized,
      fast_options = fast_options,
      control = control,
      scale_factor = scale_factor,
      ks_prep = ks_prep,
      cvm_prep = cvm_prep,
      want_ks = want_ks,
      want_cvm = want_cvm,
      theta_hat = theta_hat,
      keep_bootstrap_thetas = keep$bootstrap_thetas,
      n_cores = n_cores_effective,
      zero_multiplier_rows = zero_multiplier_rows
    ))
  } else {
    chunk_results <- run_reestimated_bootstrap_chunks(
      weight_matrix = W,
      spec = spec,
      data = data_normalized,
      null = null,
      control = control,
      scale_factor = scale_factor,
      ks_prep = ks_prep,
      cvm_prep = cvm_prep,
      want_ks = want_ks,
      want_cvm = want_cvm,
      fuse_sample_ks_cvm = isTRUE(cvm_prep$shared_with_ks),
      keep_bootstrap_thetas = keep$bootstrap_thetas,
      theta_hat = theta_hat,
      n_cores = n_cores_effective,
      zero_multiplier_rows = zero_multiplier_rows
    )
  }

  ## Inference
  # Gather the replicates of all workers
  bootstrap_statistics_internal <- list()
  if (want_ks) {
    bootstrap_statistics_internal$ks <- unlist(
      lapply(chunk_results, `[[`, "ks"), use.names = FALSE)
  }
  if (want_cvm) {
    bootstrap_statistics_internal$cvm <- unlist(
      lapply(chunk_results, `[[`, "cvm"), use.names = FALSE)
  }
  bootstrap_theta_internal <- if (keep$bootstrap_thetas &&
    identical(null$type, "composite") &&
    identical(effective_bootstrap_method, "reestimated")) {
    unlist(lapply(chunk_results, `[[`, "theta"), recursive = FALSE,
           use.names = FALSE)
  } else {
    NULL
  }

  # Observed statistics
  observed_statistics <- list()
  if (want_ks) {
    observed_statistics$ks <- ks_prep$statistic
  }
  if (want_cvm) {
    observed_statistics$cvm <- cvm_prep$statistic
  }

  # Stop if a replicate is missing or not finite, as the p-value would be wrong
  for (stat in statistics) {
    values <- bootstrap_statistics_internal[[stat]]
    if (length(values) != B) {
      stop(sprintf("%s bootstrap %s: expected %d statistics, received %d.",
                   spec$name, stat, B, length(values)), call. = FALSE)
    }
    invalid <- which(!is.finite(values))
    if (length(invalid)) {
      stop(sprintf("%s bootstrap replicate %d (%s statistic): non-finite value.",
                   spec$name, invalid[[1L]], stat), call. = FALSE)
    }
  }
  # p-values and critical values
  inference <- inference_summary(
    observed_statistics = observed_statistics,
    bootstrap_statistics = bootstrap_statistics_internal,
    alpha = alpha
  )


  ## Result
  result <- list(
    observed = build_observed_output(theta_hat = theta_hat, ks_prep = ks_prep,
                                     cvm_prep = cvm_prep, keep_profiles = keep_profiles),
    bootstrap = list(
      statistics = if (keep$bootstrap_statistics) bootstrap_statistics_internal else NULL,
      theta_star = bootstrap_theta_internal,
      multiplier = list(name = multiplier_spec$name,
                        mean = multiplier_spec$mean, sd = multiplier_spec$sd),
      B = B
    ),
    inference = inference,
    grid = if (want_ks) ks_grid else NULL,
    diagnostics = list(
      n = n,
      alpha = alpha,
      null_type = null$type,
      spec_name = spec$name,
      effective_bootstrap_method = effective_bootstrap_method,
      fallback_to_reestimated = fallback_to_reestimated,
      fallback_reason = fallback_reason,
      derivative_method_effective = chunk_results[[1L]]$derivative_method %||%
        NA_character_,
      derivative_mc_size = chunk_results[[1L]]$derivative_mc_size %||%
        NA_integer_,
      derivative_mc_seed = chunk_results[[1L]]$derivative_mc_seed %||%
        NA_integer_,
      vhat_method = chunk_results[[1L]]$vhat_method %||% NA_character_,
      Vhat_rcond = chunk_results[[1L]]$Vhat_rcond %||% NA_real_,
      fast_ks_mode = chunk_results[[1L]]$fast_ks_mode %||% NA_character_,
      fast_cvm_mode = chunk_results[[1L]]$fast_cvm_mode %||% NA_character_,
      fast_multiplier_backend_effective =
        if (fallback_to_reestimated) "r" else
          chunk_results[[1L]]$fast_multiplier_backend_effective %||%
            NA_character_,
      fast_multiplier_cache_corrections_effective =
        if (fallback_to_reestimated) FALSE else
          chunk_results[[1L]]$fast_multiplier_cache_corrections_effective %||%
            NA
    )
  )

  # Summarize refit warnings and keep the replicate indices in diagnostics
  issues <- do.call(rbind, lapply(chunk_results, `[[`, "fit_warnings"))
  if (NROW(issues)) {
    result$diagnostics$bootstrap_fit_warnings <- issues
    groups <- split(issues$replicate, issues$message)
    shown <- utils::head(names(sort(lengths(groups), decreasing = TRUE)), 3L)
    details <- vapply(shown, function(msg) {
      ids <- groups[[msg]]
      label <- if (nchar(msg) > 160L) paste0(substr(msg, 1L, 157L), "...") else
        msg
      sprintf("%s (%d occurrences; e.g. replicates %s)", label, length(ids),
              paste(utils::head(unique(ids), 5L), collapse = ", "))
    }, character(1))
    omitted <- length(groups) - length(shown)
    if (omitted > 0L) {
      details <- c(details, sprintf(
        "%d more distinct messages (see diagnostics)", omitted))
    }
    fallback_note <- if (fallback_to_reestimated) {
      sprintf("The fast bootstrap could not be used (%s); ", fallback_reason)
    } else ""
    warning(sprintf("%s%s reestimated bootstrap: %d/%d replicates affected, %d warnings. %s",
                    fallback_note, spec$name, length(unique(issues$replicate)), B,
                    nrow(issues), paste(details, collapse = " | ")), call. = FALSE)
  }
  class(result) <- c("multiplier_bootstrap_gof_result", "list")
  result
}
