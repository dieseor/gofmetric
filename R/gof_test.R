gof_test_families <- function() {
  c("normal", "mvnormal", "restricted_spiked_normal", "normal_sigma_Id",
    "vmf", "vmf_fixed_kappa", "hvmf", "logistic_gaussian",
    "logistic_gaussian_ar1", "cardioid", "small_circle",
    "uniform_beta_mixture", "sunspots_joint_time_space")
}

gof_test_control_names <- function() {
  c(
    "c_max", "c_min", "cardioid_fast_boundary_eps", "cardioid_optim_control",
    "center_block_size", "cvm_block_size", "cvm_memory_debug", "derivative_mc_seed",
    "derivative_mc_size", "derivative_method", "fast_bootstrap_chunk_size",
    "fast_multiplier_allow_singular_vhat_diagnostics", "fast_multiplier_backend",
    "fast_multiplier_cache_corrections", "fast_multiplier_cache_cvm_h",
    "fast_multiplier_correction_cache_max_bytes",
    "fast_multiplier_correction_cache_n_max", "fast_multiplier_cpp_kernel",
    "fast_multiplier_cvm_block_size", "fast_multiplier_cvm_h_cache_max_bytes",
    "fast_multiplier_fuse_ks_cvm", "fast_multiplier_ks_block_size",
    "fast_multiplier_store_paper_quantities", "fast_multiplier_stream_chunk_size",
    "fast_multiplier_vhat_method", "fast_multiplier_vhat_rcond_tol",
    "gaussian_quadrature_abs_tol", "gaussian_quadrature_clip_tol",
    "gaussian_quadrature_eigen_rel_tol", "gaussian_quadrature_initial_upper",
    "gaussian_quadrature_max_intervals", "gaussian_quadrature_max_terms",
    "gaussian_quadrature_max_upper", "gaussian_quadrature_tail_consecutive",
    "hemisphere_regression", "hvmf_derivative_n_y", "hvmf_profile_grid_size",
    "hvmf_profile_method", "hvmf_profile_n_y", "hvmf_tol", "jp_mle_start_theta",
    "ks_block_size", "logistic_gaussian_ar1_fit_bound",
    "logistic_gaussian_ar1_root_imag_tol", "logistic_gaussian_cov_tol",
    "logistic_gaussian_ill_conditioned_cond_threshold",
    "logistic_gaussian_quadform_acc", "logistic_gaussian_quadform_davies_acc",
    "logistic_gaussian_quadform_davies_lim", "logistic_gaussian_quadform_eps",
    "logistic_gaussian_quadform_imhof_epsabs",
    "logistic_gaussian_quadform_imhof_epsrel", "logistic_gaussian_quadform_imhof_limit",
    "logistic_gaussian_quadform_imhof_max_abserr", "logistic_gaussian_quadform_lim",
    "logistic_gaussian_quadform_log_a0_threshold", "logistic_gaussian_quadform_maxit",
    "logistic_gaussian_quadform_mc_abs_error",
    "logistic_gaussian_quadform_mc_batch_size",
    "logistic_gaussian_quadform_mc_conf_level", "logistic_gaussian_quadform_mc_label",
    "logistic_gaussian_quadform_mc_seed", "logistic_gaussian_quadform_method",
    "logistic_gaussian_quadform_rescue_abserr", "logistic_gaussian_simplex_tol",
    "mvnormal_cov_tol", "mvnormal_quadform_cond_threshold",
    "mvnormal_quadform_condition_threshold", "mvnormal_quadform_davies_acc",
    "mvnormal_quadform_davies_lim", "mvnormal_quadform_eps",
    "mvnormal_quadform_imhof_epsabs", "mvnormal_quadform_imhof_epsrel",
    "mvnormal_quadform_imhof_limit", "mvnormal_quadform_log_a0_threshold",
    "mvnormal_quadform_maxit", "mvnormal_quadform_mc_abs_error",
    "mvnormal_quadform_mc_batch_size", "mvnormal_quadform_mc_conf_level",
    "mvnormal_quadform_mc_label", "mvnormal_quadform_mc_seed",
    "mvnormal_quadform_method", "mvnormal_quadform_rescue_abserr", "nu_eps",
    "observed_profile_n_cores", "optim_control", "profile_l_max", "profile_quad_n",
    "progress_bar", "progress_label", "reestimated_bootstrap_chunk_size",
    "reestimated_fuse_ks_cvm", "restricted_spiked_allow_boundary_lambda_zero",
    "restricted_spiked_profile_grid_size", "restricted_spiked_profile_tol",
    "small_circle_L_max", "small_circle_kappa_max", "small_circle_kappa_min",
    "small_circle_mle_start_theta", "small_circle_nu_eps", "small_circle_nu_optim",
    "small_circle_optim_control", "small_circle_optim_method",
    "small_circle_profile_method", "small_circle_quad_n", "small_circle_tol",
    "small_circle_validate_against_integral", "small_circle_validation_tol",
    "start_theta", "theta_start", "time_beta_n_starts", "time_beta_nelder_mead_control",
    "time_beta_optim_control", "time_beta_shape_lower", "time_beta_shape_upper",
    "time_beta_weight_eps", "time_quad_n", "uniform_beta_mixture_L_max",
    "uniform_beta_mixture_bootstrap_n_starts",
    "uniform_beta_mixture_bootstrap_optim_control", "uniform_beta_mixture_eps",
    "uniform_beta_mixture_fast_shape_regular_eps", "uniform_beta_mixture_n_starts",
    "uniform_beta_mixture_optim_control", "uniform_beta_mixture_optim_method",
    "uniform_beta_mixture_profile_method", "uniform_beta_mixture_quad_n",
    "uniform_beta_mixture_shape_lower", "uniform_beta_mixture_shape_upper",
    "uniform_beta_mixture_start_theta", "uniform_beta_mixture_tol",
    "uniform_beta_mixture_validate_against_integral",
    "uniform_beta_mixture_validation_tol", "uniform_beta_mixture_warm_start_only",
    "uniform_beta_mixture_weight_eps", "vmf_derivative_n_u", "vmf_profile_l_max",
    "vmf_profile_legendre_tail_tol", "vmf_profile_method", "vmf_profile_n_u"
  )
}

check_gof_argument_names <- function(args, allowed, label) {
  if (!length(args)) return(invisible(NULL))
  keys <- names(args)
  if (is.null(keys) || anyNA(keys) || any(!nzchar(keys))) {
    stop("All ", label, " must be named.", call. = FALSE)
  }
  duplicate <- anyDuplicated(keys)
  if (duplicate) {
    stop("Supply `", keys[[duplicate]], "` at most once in ", label, ".", call. = FALSE)
  }
  unknown <- setdiff(keys, allowed)
  if (length(unknown)) {
    stop("Unknown name `", unknown[[1L]], "` in ", label, ".", call. = FALSE)
  }
}

check_gof_fixed_parameters <- function(fixed, h0, simple, unknown_param) {
  if (is.null(fixed)) return(invisible(NULL))
  if (!is.list(fixed)) stop("`null$fixed` must be a named list.", call. = FALSE)
  if (simple) stop("`null$fixed` requires a composite null.", call. = FALSE)

  parameters <- switch(h0,
    normal = list(mu = "mu", sigma = "sigma"),
    mvnormal = list(mu = "mu", sigma = "Sigma"),
    logistic_gaussian = list(mu = c("mu_ilr", "mu"), sigma = c("Sigma_ilr", "Sigma"))
  )
  if (is.null(parameters)) {
    stop("`null$fixed` is not supported for `h0 = \"", h0, "\"`.", call. = FALSE)
  }
  check_gof_argument_names(fixed, unlist(parameters, use.names = FALSE), "`null$fixed` fields")
  supplied <- names(fixed)[!vapply(fixed, is.null, logical(1L))]
  if (!length(supplied)) return(invisible(NULL))

  mode <- unknown_param %||% "both"
  if (h0 != "normal") mode <- tolower(as.character(mode))
  if (!is.character(mode) || length(mode) != 1L || !mode %in% c("mu", "sigma", "both")) {
    stop("`unknown_param` must be 'mu', 'sigma' or 'both'.", call. = FALSE)
  }
  allowed <- switch(mode, mu = parameters$sigma, sigma = parameters$mu, both = character())
  conflict <- setdiff(supplied, allowed)
  if (length(conflict)) {
    stop("`null$fixed$", conflict[[1L]], "` conflicts with `unknown_param = \"", mode,
         "\"`.", call. = FALSE)
  }
  if (length(supplied) == 2L) {
    canonical <- if (mode == "mu") function(x) unname(as.matrix(x)) else as.numeric
    values <- lapply(fixed[supplied], canonical)
    if (!isTRUE(all.equal(values[[1L]], values[[2L]], tolerance = 0))) {
      stop("`null$fixed$", supplied[[1L]], "` and `null$fixed$", supplied[[2L]],
           "` must agree.", call. = FALSE)
    }
  }
}

check_gof_control_values <- function(control, h0) {
  replacement <- switch(h0, mvnormal = "score_mc", logistic_gaussian = "score_mc",
                        vmf = "quadrature", hvmf = "quadrature",
                        vmf_fixed_kappa = "quadrature")
  check_derivative_selector(control[["derivative_method"]], replacement)
  integer_controls <- c(
    "derivative_mc_size", "center_block_size", "cvm_block_size", "ks_block_size",
    "observed_profile_n_cores", "fast_bootstrap_chunk_size",
    "fast_multiplier_cvm_block_size", "fast_multiplier_ks_block_size",
    "fast_multiplier_stream_chunk_size", "reestimated_bootstrap_chunk_size",
    "fast_multiplier_correction_cache_n_max",
    "gaussian_quadrature_max_intervals", "gaussian_quadrature_max_terms",
    "gaussian_quadrature_tail_consecutive", "hvmf_derivative_n_y", "vmf_derivative_n_u",
    "hvmf_profile_n_y", "hvmf_profile_grid_size", "vmf_profile_n_u",
    "profile_quad_n", "small_circle_quad_n", "time_quad_n", "time_beta_n_starts",
    "restricted_spiked_profile_grid_size", "uniform_beta_mixture_quad_n",
    "uniform_beta_mixture_n_starts", "uniform_beta_mixture_bootstrap_n_starts"
  )
  for (name in intersect(names(control), integer_controls)) {
    if (!is.null(control[[name]])) {
      check_integer_argument(control[[name]], paste0("control$", name))
    }
  }
  for (name in c("derivative_mc_seed", "mvnormal_quadform_mc_seed",
                 "logistic_gaussian_quadform_mc_seed")) {
    if (!is.null(control[[name]])) {
      check_integer_argument(control[[name]], paste0("control$", name),
                             lower = -.Machine$integer.max)
    }
  }
  selectors <- list(
    fast_multiplier_backend = c("cpp", "r"),
    fast_multiplier_cpp_kernel = c("contiguous_double", "legacy"),
    fast_multiplier_vhat_method = c("score_outer_product", "numeric_jacobian"),
    vmf_profile_method = c("integral", "tabulated", "legendre"),
    hvmf_profile_method = c("integral", "exact", "tabulated")
  )
  for (name in intersect(names(control), names(selectors))) {
    if (!is.null(control[[name]])) {
      check_selector(control[[name]], paste0("control$", name), selectors[[name]])
    }
  }
  for (name in c("fast_multiplier_cache_corrections", "fast_multiplier_cache_cvm_h")) {
    cache <- control[[name]]
    if (!is.null(cache) && !isTRUE(cache) && !isFALSE(cache)) {
      check_selector(cache, paste0("control$", name), c("auto", "true", "false"))
    }
  }
  for (name in c("fast_multiplier_correction_cache_max_bytes",
                 "fast_multiplier_cvm_h_cache_max_bytes", "fast_multiplier_vhat_rcond_tol")) {
    value <- control[[name]]
    if (!is.null(value) && (!is_finite_numeric_scalar(value) || value <= 0)) {
      stop("`control$", name, "` must be positive and finite.", call. = FALSE)
    }
  }
}

gof_test <- function(data,
                     h0,
                     theta = NULL,
                     bootstrap = c("fast", "reestimated"),
                     B = 1000,
                     statistics = c("ks", "cvm"),
                     seed = NULL,
                     n_cores = 1,
                     ...) {
  families <- gof_test_families()
  if (missing(h0) || length(h0) != 1L || !h0 %in% families) {
    stop("`h0` must be one of: ", paste(sort(families), collapse = ", "), ".", call. = FALSE)
  }
  h0 <- as.character(h0)
  wrapper <- get(paste0("multiplier_bootstrap_", h0), mode = "function")
  extra <- list(...)
  advanced <- setdiff(names(formals(wrapper)), c(names(formals(gof_test)), "bootstrap_method"))
  check_gof_argument_names(extra, advanced, "`...` arguments")
  control <- extra[["control"]]
  if (!is.null(control)) {
    if (!is.list(control)) stop("`control` must be a named list.", call. = FALSE)
    check_distance_profile_backend_argument(control)
    check_gof_argument_names(control, gof_test_control_names(), "`control` options")
    check_gof_control_values(control, h0)
  }
  for (name in c("distance_profile_backend", "fast_multiplier_backend", "fast_multiplier_cpp_kernel")) {
    if (name %in% names(extra)) {
      choices <- if (name == "fast_multiplier_cpp_kernel") c("contiguous_double", "legacy") else c("r", "cpp")
      value <- extra[[name]]
      if (h0 == "vmf_fixed_kappa" && name == "distance_profile_backend" &&
          is.character(value) && length(value) == 1L && is.null(dim(value))) {
        value <- match.arg(value, choices)
      }
      check_selector(value, name, choices)
    }
  }
  cache <- extra[["cache_block_corrections"]]
  if ("cache_block_corrections" %in% names(extra) && !isTRUE(cache) && !isFALSE(cache)) {
    check_selector(cache, "cache_block_corrections", c("auto", "true", "false"))
  }

  null <- extra[["null"]]
  extra$null <- NULL
  if (!is.null(null) && !is.null(theta)) {
    stop("Supply either `theta` or `null` to specify the null hypothesis.", call. = FALSE)
  }
  if (is.null(null)) {
    null <- if (is.null(theta)) list(type = "composite") else list(type = "simple", theta = theta)
  }
  if (is.list(null)) {
    fields <- c("type", "theta", "fixed", switch(h0, vmf_fixed_kappa = "kappa", cardioid = "theta_start"))
    check_gof_argument_names(null, fields, "`null` fields")
    if (h0 == "vmf_fixed_kappa" && is.null(null[["type"]])) null$type <- "composite"
  }
  null <- validate_null_object(null)
  simple_null <- identical(null$type, "simple")
  if (simple_null && h0 == "sunspots_joint_time_space") {
    stop("The joint sunspots test requires a composite null.", call. = FALSE)
  }
  if (!simple_null && !is.null(null[["theta"]])) {
    stop("`null$theta` requires a simple null.", call. = FALSE)
  }
  if (simple_null) {
    if (!is.null(null[["theta_start"]])) {
      stop("`null$theta_start` requires a composite null.", call. = FALSE)
    }
    if (!is.null(extra[["unknown_param"]])) {
      stop("`unknown_param` requires a composite null.", call. = FALSE)
    }
    fitting <- c(
      "theta_start", "start_theta", "jp_mle_start_theta", "optim_control",
      "cardioid_optim_control", "small_circle_mle_start_theta",
      "small_circle_optim_control", "small_circle_optim_method",
      "small_circle_nu_optim", "uniform_beta_mixture_start_theta",
      "uniform_beta_mixture_n_starts", "uniform_beta_mixture_optim_control",
      "uniform_beta_mixture_optim_method", "uniform_beta_mixture_warm_start_only"
    )
    for (name in intersect(names(control), fitting)) {
      if (!is.null(control[[name]])) {
        stop("`control$", name, "` requires a composite null.", call. = FALSE)
      }
    }
  }
  unknown_param <- extra[["unknown_param"]]
  check_gof_fixed_parameters(null[["fixed"]], h0, simple_null, unknown_param)
  if (h0 == "normal" && !simple_null && is.null(unknown_param)) {
    extra$unknown_param <- "both"
  }

  if (simple_null && (missing(bootstrap) || is.null(bootstrap))) {
    bootstrap <- "reestimated"
  }
  bootstrap <- match.arg(bootstrap)
  if (simple_null && bootstrap == "fast") {
    stop("The fast bootstrap is only implemented for composite nulls; a simple null uses the standard multiplier bootstrap (bootstrap = \"reestimated\").", call. = FALSE)
  }
  keep_defaults <- list(observed_profiles = FALSE, bootstrap_statistics = TRUE, bootstrap_thetas = FALSE)
  keep <- extra[["keep"]]
  if (!is.null(keep)) {
    if (!is.list(keep)) stop("`keep` must be a named list.", call. = FALSE)
    check_gof_argument_names(keep, names(keep_defaults), "`keep` options")
    for (name in names(keep)) {
      if (!isTRUE(keep[[name]]) && !isFALSE(keep[[name]])) {
        stop("`keep$", name, "` must be TRUE or FALSE.", call. = FALSE)
      }
    }
    keep_defaults[names(keep)] <- keep
  }
  # Public retention uses the profiles from the selected numerical path.
  keep_defaults$observed_process <- FALSE
  extra$keep <- keep_defaults
  args <- list(
    data = data,
    null = null,
    statistics = statistics,
    B = B,
    seed = seed,
    n_cores = n_cores,
    bootstrap_method = if (bootstrap == "fast") "fast_multiplier" else "reestimated"
  )
  args[names(extra)] <- extra
  result <- do.call(wrapper, args)
  for (stat in intersect(c("ks", "cvm"), names(result$observed))) {
    result$observed[[stat]][c("statistic", "process_matrix", "distance_matrix")] <- NULL
    if (!length(result$observed[[stat]])) result$observed[[stat]] <- NULL
  }

  used <- if (identical(result$diagnostics$effective_bootstrap_method, "fast_multiplier")) {
    "fast"
  } else {
    "reestimated"
  }
  fallback <- isTRUE(result$diagnostics$fallback_to_reestimated)
  reason <- result$diagnostics$fallback_reason %||% NA_character_
  result$bootstrap <- c(result$bootstrap, list(
    requested = bootstrap, used = used, fallback = fallback,
    fallback_reason = if (fallback) reason else NA_character_
  ))
  if (fallback && is.null(result$diagnostics$bootstrap_fit_warnings)) {
    warning("The fast bootstrap could not be used",
            if (!is.na(reason)) paste0(" (", reason, ")"),
            "; the re-estimated bootstrap was used instead.", call. = FALSE)
  }
  result
}
