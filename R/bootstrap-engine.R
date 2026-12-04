.multiplier_bootstrap_gof_backend_implementation <- function(data,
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
                                     bootstrap_method = c("reestimated", "fast_multiplier"),
                                     keep = list(
                                       observed_process = TRUE,
                                       bootstrap_statistics = TRUE,
                                       bootstrap_thetas = FALSE
                                     ),
                                     control = list()) {
  check_derivative_selector(control$derivative_method)
  check_integer_argument(B, "B")
  check_integer_argument(n_cores, "n_cores")
  if (!is_finite_numeric_scalar(alpha) || alpha <= 0 || alpha >= 1) {
    stop("`alpha` must be a single number in (0, 1).", call. = FALSE)
  }
  if (!is.null(seed)) {
    check_integer_argument(seed, "seed", lower = -.Machine$integer.max)
    restore_rng <- save_rng_state()
    on.exit(restore_rng(), add = TRUE)
  }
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
    !is_sample_unique_distance_ks_grid(ks_grid) && is.function(spec$normalize_centers)
  data_normalized <- spec_normalize_data(spec, data, control, keep_scale = admit_fixed_centers)
  n <- spec_n_obs(spec, data_normalized, control)
  if (want_ks && is.null(ks_grid)) {
    ks_grid <- make_sample_unique_distance_ks_grid()
  }

  multiplier_spec <- resolve_multiplier_spec(multipliers)
  scale_factor <- multiplier_spec$mean / multiplier_spec$sd

  start_time <- Sys.time()
  common_observed_start <- proc.time()[["elapsed"]]

  # Fixed centers are admitted once; the result keeps the grid as supplied.
  ks_grid_admitted <- ks_grid
  if (admit_fixed_centers) {
    reference_scale <- attr(data_normalized, "input_scale", exact = TRUE)
    attr(data_normalized, "input_scale") <- NULL
    ks_grid_admitted$omega_grid <- spec$normalize_centers(
      ks_grid[["omega_grid"]], control, reference_scale
    )
  }
  fixed_ks_distances <- if (want_ks && !is_sample_unique_distance_ks_grid(ks_grid)) {
    fixed_ks_distance_matrix(data_normalized, spec, ks_grid_admitted[["omega_grid"]], control,
                             omega_input = ks_grid[["omega_grid"]])
  }
  theta_hat <- if (is.null(observed_theta_hat)) {
    fit_theta <- spec$fit_theta
    if (identical(null$type, "composite")) {
      fit_theta <- spec$fit_observed_theta %||% fit_theta
    }
    fit_theta(
      data = data_normalized,
      weights = NULL,
      null = null,
      control = control
    )
  } else {
    observed_theta_hat
  }

  requested_fast <- identical(bootstrap_method, "fast_multiplier")
  fallback_reason <- NA_character_
  if (requested_fast && identical(null$type, "composite") &&
      is.function(spec$fast_multiplier_fallback)) {
    fallback_reason <- spec$fast_multiplier_fallback(data_normalized, theta_hat, control) %||%
      NA_character_
  }
  fallback_to_reestimated <- !is.na(fallback_reason)
  use_fast <- requested_fast && !fallback_to_reestimated
  effective_bootstrap_method <- if (fallback_to_reestimated) "reestimated" else bootstrap_method

  use_lightweight_sample_ks_prep <- use_fast && want_ks &&
    is_sample_unique_distance_ks_grid(ks_grid) && !keep$observed_process
  use_lightweight_cvm_prep <- use_fast && want_cvm && !keep$observed_process

  ks_prep <- if (want_ks) {
    prepare_ks_observed_data(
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

  cvm_prep <- if (want_cvm) {
    if (isTRUE(use_lightweight_cvm_prep) &&
        isTRUE(ks_prep$light) &&
        identical(ks_prep$ks_grid_mode %||% "", "sample_points_unique_distances")) {
      prepare_cvm_observed_data_from_sample_ks(
        data = data_normalized,
        spec = spec,
        theta_hat = theta_hat,
        ks_prep = ks_prep,
        control = control
      )
    } else if (!use_fast &&
               isTRUE(want_ks) && !isTRUE(ks_prep$light) &&
               identical(ks_prep$ks_grid_mode %||% "", "sample_points_unique_distances") &&
               !is.function(spec$cvm_prepare) &&
               !is.function(spec$cvm_bootstrap_stat) &&
               isTRUE(control$reestimated_fuse_ks_cvm %||% TRUE)) {
      prepare_cvm_observed_data_from_full_sample_ks(ks_prep)
    } else {
      prepare_cvm_observed_data(
        data = data_normalized,
        spec = spec,
        theta_hat = theta_hat,
        control = control,
        light = use_lightweight_cvm_prep,
        keep_profiles = keep_profiles
      )
    }
  } else {
    NULL
  }

  reestimated_fuse_sample_ks_cvm <- if (!use_fast) {
    reestimated_sample_ks_cvm_fusion_eligible(
      spec = spec,
      ks_prep = ks_prep,
      cvm_prep = cvm_prep,
      want_ks = want_ks,
      want_cvm = want_cvm,
      control = control
    )
  } else FALSE

  # An unseeded auxiliary sample continues the stream used for the weights.
  if (!is.null(seed)) {
    set.seed(seed)
  }
  raw_multiplier_matrix <- generate_multiplier_matrix(
    B = B,
    n = n,
    multiplier_spec = multiplier_spec
  )
  multiplier_means <- rowMeans(raw_multiplier_matrix)
  zero_mean_rows <- which(multiplier_means == 0)
  zero_multiplier_rows <- zero_mean_rows[
    rowSums(raw_multiplier_matrix[zero_mean_rows, , drop = FALSE] != 0) == 0
  ]
  # An all-zero draw represents the zero measure.
  multiplier_means[zero_multiplier_rows] <- 1
  normalized_multiplier_matrix <- raw_multiplier_matrix / multiplier_means
  common_observed_seconds <- proc.time()[["elapsed"]] - common_observed_start

  n_cores_effective <- min(n_cores, B)

  fast_options <- if (requested_fast) {
    if (!identical(null$type, "composite")) {
      stop("The fast multiplier branch is only implemented for composite nulls.")
    }
    list(
      backend = normalize_fast_multiplier_backend(control$fast_multiplier_backend %||% "cpp"),
      cpp_kernel = normalize_fast_multiplier_cpp_kernel(
        control$fast_multiplier_cpp_kernel %||% "contiguous_double"
      ),
      fuse_ks_cvm = normalize_fast_multiplier_fusion(control$fast_multiplier_fuse_ks_cvm %||% TRUE),
      cache_corrections = normalize_fast_multiplier_cache(
        control$fast_multiplier_cache_corrections %||% "auto"
      )
    )
  }

  if (use_fast) {
    chunk_results <- list(run_fast_multiplier_bootstrap(
      weight_matrix = normalized_multiplier_matrix,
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
      weight_matrix = normalized_multiplier_matrix,
      spec = spec,
      data = data_normalized,
      null = null,
      control = control,
      scale_factor = scale_factor,
      ks_prep = ks_prep,
      cvm_prep = cvm_prep,
      want_ks = want_ks,
      want_cvm = want_cvm,
      fuse_sample_ks_cvm = reestimated_fuse_sample_ks_cvm,
      keep_bootstrap_thetas = keep$bootstrap_thetas,
      theta_hat = theta_hat,
      n_cores = n_cores_effective,
      zero_multiplier_rows = zero_multiplier_rows
    )
  }

  bootstrap_statistics_internal <- list()
  if (want_ks) {
    bootstrap_statistics_internal$ks <- unlist(lapply(chunk_results, `[[`, "ks"), use.names = FALSE)
  }
  if (want_cvm) {
    bootstrap_statistics_internal$cvm <- unlist(lapply(chunk_results, `[[`, "cvm"), use.names = FALSE)
  }
  bootstrap_theta_internal <- if (keep$bootstrap_thetas &&
    identical(null$type, "composite") &&
    identical(effective_bootstrap_method, "reestimated")) {
    unlist(lapply(chunk_results, `[[`, "theta"), recursive = FALSE, use.names = FALSE)
  } else {
    NULL
  }

  observed_statistics <- list()
  if (want_ks) {
    observed_statistics$ks <- ks_prep$statistic
  }
  if (want_cvm) {
    observed_statistics$cvm <- cvm_prep$statistic
  }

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
  inference <- compute_inference_summary(
    observed_statistics = observed_statistics,
    bootstrap_statistics = bootstrap_statistics_internal,
    alpha = alpha
  )

  end_time <- Sys.time()
  elapsed_seconds <- as.numeric(difftime(end_time, start_time, units = "secs"))
  branch_prep_seconds <- sum(vapply(chunk_results, function(x) as.numeric(x$prep_seconds %||% 0), numeric(1)))
  branch_loop_seconds <- sum(vapply(chunk_results, function(x) as.numeric(x$loop_seconds %||% 0), numeric(1)))

  result <- list(
    observed = build_observed_output(
      theta_hat = theta_hat,
      ks_prep = ks_prep,
      cvm_prep = cvm_prep,
      keep_options = keep
    ),
    bootstrap = list(
      statistics = if (keep$bootstrap_statistics) bootstrap_statistics_internal else NULL,
      theta_star = bootstrap_theta_internal,
      multiplier = list(
        name = multiplier_spec$name,
        mean = multiplier_spec$mean,
        sd = multiplier_spec$sd
      ),
      B = B
    ),
    inference = inference,
    grid = if (want_ks) ks_grid else NULL,
    diagnostics = list(
      n = n,
      B = B,
      alpha = alpha,
      seed = seed,
      n_cores = n_cores_effective,
      null_type = null$type,
      spec_name = spec$name,
      bootstrap_method = bootstrap_method,
      effective_bootstrap_method = effective_bootstrap_method,
      fallback_to_reestimated = fallback_to_reestimated,
      fallback_reason = fallback_reason,
      engine = "multiplier_bootstrap_gof",
      method = "distance_profiles",
      weighted_mle = isTRUE(spec$weighted_mle),
      lightweight_ks_prep = isTRUE(ks_prep$light),
      lightweight_cvm_prep = isTRUE(cvm_prep$light),
      shared_sample_ks_cvm_cache = isTRUE(cvm_prep$shared_with_ks),
      reestimated_fuse_ks_cvm_requested =
        if (!use_fast) {
          isTRUE(control$reestimated_fuse_ks_cvm %||% TRUE)
        } else NA,
      reestimated_fuse_ks_cvm_effective =
        if (!use_fast) {
          reestimated_fuse_sample_ks_cvm
        } else NA,
      ks_prep_bytes = if (!is.null(ks_prep)) as.numeric(object.size(ks_prep)) else NA_real_,
      cvm_prep_bytes = if (!is.null(cvm_prep)) as.numeric(object.size(cvm_prep)) else NA_real_,
      derivative_method = chunk_results[[1L]]$derivative_method %||% NA_character_,
      derivative_method_requested =
        chunk_results[[1L]]$derivative_method_requested %||% NA_character_,
      derivative_method_effective =
        chunk_results[[1L]]$derivative_method_effective %||%
          chunk_results[[1L]]$derivative_method %||% NA_character_,
      derivative_method_selection_source =
        chunk_results[[1L]]$derivative_method_selection_source %||% NA_character_,
      derivative_mc_size = chunk_results[[1L]]$derivative_mc_size %||% NA_integer_,
      derivative_mc_seed = chunk_results[[1L]]$derivative_mc_seed %||% NA_integer_,
      quadrature_algorithm =
        chunk_results[[1L]]$quadrature_algorithm %||% NA_character_,
      quadrature_abs_tol =
        chunk_results[[1L]]$quadrature_abs_tol %||% NA_real_,
      quadrature_max_terms =
        chunk_results[[1L]]$quadrature_max_terms %||% NA_integer_,
      quadrature_initial_upper =
        chunk_results[[1L]]$quadrature_initial_upper %||% NA_real_,
      quadrature_max_upper =
        chunk_results[[1L]]$quadrature_max_upper %||% NA_real_,
      quadrature_tail_consecutive =
        chunk_results[[1L]]$quadrature_tail_consecutive %||% NA_integer_,
      quadrature_eigen_rel_tol =
        chunk_results[[1L]]$quadrature_eigen_rel_tol %||% NA_real_,
      quadrature_clip_tol =
        chunk_results[[1L]]$quadrature_clip_tol %||% NA_real_,
      quadrature_center_evaluations =
        chunk_results[[1L]]$quadrature_center_evaluations %||% NA_integer_,
      quadrature_max_terms_used =
        chunk_results[[1L]]$quadrature_max_terms_used %||% NA_integer_,
      quadrature_max_residual_error_estimate =
        chunk_results[[1L]]$quadrature_max_residual_error_estimate %||% NA_real_,
      quadrature_max_condition_number =
        chunk_results[[1L]]$quadrature_max_condition_number %||% NA_real_,
      quadrature_max_propagated_error_estimate =
        chunk_results[[1L]]$quadrature_max_propagated_error_estimate %||% NA_real_,
      quadrature_max_upper_used =
        chunk_results[[1L]]$quadrature_max_upper_used %||% NA_real_,
      quadrature_max_evaluations =
        chunk_results[[1L]]$quadrature_max_evaluations %||% NA_integer_,
      vhat_method = chunk_results[[1L]]$vhat_method %||% NA_character_,
      S_obs_dim = chunk_results[[1L]]$S_obs_dim %||% NA_integer_,
      Psi_aux_dim = chunk_results[[1L]]$Psi_aux_dim %||% NA_integer_,
      D_ks_dim = chunk_results[[1L]]$D_ks_dim %||% NA_integer_,
      D_cvm_dim = chunk_results[[1L]]$D_cvm_dim %||% NA_integer_,
      fast_ks_mode = chunk_results[[1L]]$fast_ks_mode %||% NA_character_,
      fast_cvm_mode = chunk_results[[1L]]$fast_cvm_mode %||% NA_character_,
      sample_correction_cache_bytes = chunk_results[[1L]]$sample_correction_cache_bytes %||% NA_real_,
      shared_sample_correction_cache = chunk_results[[1L]]$shared_sample_correction_cache %||% NA,
      fast_multiplier_backend_requested =
        fast_options$backend %||% NA_character_,
      fast_multiplier_backend_effective =
        if (fallback_to_reestimated) "r" else
          chunk_results[[1L]]$fast_multiplier_backend_effective %||% NA_character_,
      fast_multiplier_cpp_kernel_requested =
        fast_options$cpp_kernel %||% NA_character_,
      fast_multiplier_cpp_kernel_effective =
        if (fallback_to_reestimated) "not_used" else
          chunk_results[[1L]]$fast_multiplier_cpp_kernel_effective %||% NA_character_,
      fast_multiplier_fuse_ks_cvm_requested =
        fast_options$fuse_ks_cvm %||% NA,
      fast_multiplier_fuse_ks_cvm_effective =
        if (fallback_to_reestimated) FALSE else
          chunk_results[[1L]]$fast_multiplier_fuse_ks_cvm_effective %||% NA,
      fast_multiplier_cache_corrections_requested =
        fast_options$cache_corrections %||% NA_character_,
      fast_multiplier_cache_corrections_effective =
        if (fallback_to_reestimated) FALSE else
          chunk_results[[1L]]$fast_multiplier_cache_corrections_effective %||% NA,
      Vhat_dim = chunk_results[[1L]]$Vhat_dim %||% NA_integer_,
      score_mean_aux = chunk_results[[1L]]$score_mean_aux %||% NA_real_,
      score_mean_aux_norm = chunk_results[[1L]]$score_mean_aux_norm %||% NA_real_,
      Vhat_eigenvalues = chunk_results[[1L]]$Vhat_eigenvalues %||% NA_real_,
      Vhat_rcond = chunk_results[[1L]]$Vhat_rcond %||% NA_real_,
      Vhat_condition_number = chunk_results[[1L]]$Vhat_condition_number %||% NA_real_,
      fast_parameter_summary = chunk_results[[1L]]$fast_parameter_summary %||% NA_real_,
      common_observed_seconds = common_observed_seconds,
      old_prep_seconds = if (!use_fast) branch_prep_seconds else NA_real_,
      old_loop_seconds = if (!use_fast) branch_loop_seconds else NA_real_,
      old_total_seconds = if (!use_fast) common_observed_seconds + branch_prep_seconds + branch_loop_seconds else NA_real_,
      fast_prep_seconds = if (use_fast) branch_prep_seconds else NA_real_,
      fast_loop_seconds = if (use_fast) branch_loop_seconds else NA_real_,
      fast_total_seconds = if (use_fast) common_observed_seconds + branch_prep_seconds + branch_loop_seconds else NA_real_,
      elapsed_seconds = elapsed_seconds
    )
  )

  issues <- do.call(rbind, lapply(chunk_results, `[[`, "fit_warnings"))
  if (NROW(issues)) {
    result$diagnostics$bootstrap_fit_warnings <- issues
    groups <- split(issues$replicate, issues$message)
    shown <- utils::head(names(sort(lengths(groups), decreasing = TRUE)), 3L)
    details <- vapply(shown, function(msg) {
      ids <- groups[[msg]]
      label <- if (nchar(msg) > 160L) paste0(substr(msg, 1L, 157L), "...") else msg
      sprintf("%s (%d occurrences; e.g. replicates %s)", label, length(ids),
              paste(utils::head(unique(ids), 5L), collapse = ", "))
    }, character(1))
    omitted <- length(groups) - length(shown)
    if (omitted > 0L) {
      details <- c(details, sprintf("%d more distinct messages (see diagnostics)", omitted))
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
                                     bootstrap_method = c("reestimated", "fast_multiplier"),
                                     keep = list(
                                       observed_process = TRUE,
                                       bootstrap_statistics = TRUE,
                                       bootstrap_thetas = FALSE
                                     ),
                                     control = list(),
                                     distance_profile_backend = c("r", "cpp")) {
  backend <- normalize_distance_profile_backend(distance_profile_backend)
  if (identical(backend, "cpp")) {
    assert_distance_profile_cpp_spec_available(spec$name)
  }
  control$distance_profile_backend <- backend
  result <- with_distance_profile_backend(
    backend,
    .multiplier_bootstrap_gof_backend_implementation(
      data = data,
      spec = spec,
      null = null,
      statistics = statistics,
      ks_grid = ks_grid,
      B = B,
      alpha = alpha,
      multipliers = multipliers,
      n_cores = n_cores,
      seed = seed,
      observed_theta_hat = observed_theta_hat,
      bootstrap_method = bootstrap_method,
      keep = keep,
      control = control
    )
  )
  result$diagnostics$distance_profile_backend_requested <- backend
  result$diagnostics$distance_profile_backend_effective <- backend
  result
}
