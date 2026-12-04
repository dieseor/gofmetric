gof_test_control_names <- function() {
  c(
    "bootstrap_chunk_size", "covariance_tol", "derivative_grid_size",
    "derivative_mc_seed", "derivative_mc_size", "derivative_method",
    "fast_multiplier_cache_corrections",
    "gaussian_quadrature_abs_tol", "hvmf_tol",
    "observed_profile_n_cores", "optim_control", "profile_l_max", "profile_method",
    "profile_quad_n", "progress_bar", "quadform_control", "theta_start", "time_quad_n"
  )
}

gof_control_error <- function(name, reason) {
  stop("`control$", name, "` ", reason, call. = FALSE)
}

resolve_gof_profile <- function(control, h0, fast, gaussian, derivative) {
  method <- control$profile_method
  if (is.null(method)) {
    return(if (gaussian && fast && derivative == "quadrature")
      "gaussian_quadrature" else "auto")
  }
  if (!gaussian) {
    gof_control_error("profile_method", paste0("does not apply to ", h0, "."))
  }
  if (fast) {
    gof_control_error("profile_method", "is selected by `control$derivative_method` in the fast Gaussian bootstrap. Omit it.")
  }
  check_selector(method, "control$profile_method", c("auto", "standard", "gaussian_quadrature"))
  tolower(method)
}

resolve_gof_fit_control <- function(control, h0, null, fast) {
  start <- control$theta_start
  optim <- control$optim_control
  allowed <- c("cardioid", "small_circle", "uniform_beta_mixture", "spherical_time_mixture")
  for (name in c("theta_start", "optim_control")) {
    if (!is.null(control[[name]])) {
      if (null$type == "simple") gof_control_error(name, "requires a composite null.")
      if (!h0 %in% allowed) gof_control_error(name, paste0("does not apply to ", h0, "."))
    }
  }

  start_key <- switch(h0, cardioid = "theta_start", small_circle = "small_circle_mle_start_theta",
                      uniform_beta_mixture = "uniform_beta_mixture_start_theta",
                      spherical_time_mixture = "start_theta")
  opt_key <- if (h0 == "spherical_time_mixture") "optim_control" else paste0(h0, "_optim_control")
  result <- list()
  if (!is.null(start)) result[start_key] <- list(start)
  if (!is.null(optim)) {
    if (!is.list(optim) || is.data.frame(optim)) {
      gof_control_error("optim_control", "must be a list with 'observed' and/or 'refit'.")
    }
    check_gof_argument_names(optim, c("observed", "refit"), "`control$optim_control` fields")
    method <- if (h0 == "cardioid") "L-BFGS-B" else "BFGS"
    check_optim_options <- function(options, name) {
      if (!is.list(options) || is.data.frame(options)) {
        gof_control_error(name, "must be a named list of optim options.")
      }
      check_gof_argument_names(options, names(options), paste0("`control$", name, "`"))
      if ("maxit" %in% names(options)) {
        check_integer_argument(options[["maxit"]], paste0("control$", name, "$maxit"), lower = 0L)
      }
      unused <- if (method == "L-BFGS-B") c("reltol", "abstol") else c("factr", "pgtol")
      invalid <- intersect(names(options), unused)
      if (length(invalid)) {
        gof_control_error(paste0(name, "$", invalid[[1L]]), paste0("is not used by ", method, "."))
      }
    }
    if (!is.null(optim$observed)) {
      check_optim_options(optim$observed, "optim_control$observed")
      result[opt_key] <- list(optim$observed)
    }
    if (!is.null(optim$refit)) {
      if (h0 == "spherical_time_mixture" || (fast && h0 == "small_circle")) {
        gof_control_error("optim_control$refit", "requires a route that can re-estimate the model.")
      }
      if (!is.list(optim$refit) || is.data.frame(optim$refit)) {
        gof_control_error("optim_control$refit", "must be a named list.")
      }
      fields <- c("optim", if (h0 != "uniform_beta_mixture") "theta_start")
      check_gof_argument_names(optim$refit, fields, "`control$optim_control$refit` fields")
      refit_optim <- optim$refit$optim
      if (!is.null(refit_optim)) {
        check_optim_options(refit_optim, "optim_control$refit$optim")
      }
      if (h0 == "uniform_beta_mixture") {
        result$uniform_beta_mixture_bootstrap_optim_control <- refit_optim
      }
    }
  }
  if (h0 %in% c("cardioid", "small_circle") &&
      (!is.null(start) || !is.null(optim))) {
    # Explicit public phases replace only the options supplied through the public API.
    refit <- list()
    if (!is.null(start) || !is.null(optim$refit$theta_start)) {
      refit[start_key] <- list(optim$refit$theta_start)
    }
    if (!is.null(optim$observed) || !is.null(optim$refit$optim)) {
      refit[opt_key] <- list(optim$refit$optim)
    }
    if (length(refit)) result$.gof_refit <- refit
  }
  result
}

resolve_gof_quadform_control <- function(control, available) {
  options <- control$quadform_control
  if (is.null(options)) return(list())
  if (!available) gof_control_error("quadform_control", "requires a Gaussian quadratic-form profile.")
  if (!is.list(options) || is.data.frame(options)) {
    gof_control_error("quadform_control", "must be a named list.")
  }
  check_gof_argument_names(options, c("mc_abs_error", "mc_batch_size"),
                           "`control$quadform_control` fields")
  if (length(options)) names(options) <- paste0("mvnormal_quadform_", names(options))
  mvnormal_quadform_settings(options)
  options
}

resolve_gof_control <- function(control, h0, null, bootstrap, statistics, ks_grid, data) {
  if (is.null(control)) return(list())
  control <- Filter(Negate(is.null), control)
  fast <- bootstrap == "fast"
  gaussian <- h0 %in% c("mvnormal", "logistic_gaussian")
  angular <- h0 %in% c("vmf", "vmf_fixed_kappa")
  directional <- angular || h0 == "hvmf"
  rotational <- h0 %in% c("small_circle", "uniform_beta_mixture")
  spherical_time <- h0 == "spherical_time_mixture"
  sample_grid <- is.null(ks_grid) || is_sample_unique_distance_ks_grid(ks_grid)
  want_ks <- "ks" %in% statistics
  want_cvm <- "cvm" %in% statistics

  applicable <- function(keys, ok, reason) {
    invalid <- intersect(keys, names(control))
    if (!ok && length(invalid)) gof_control_error(invalid[[1L]], reason)
  }
  replacement <- if (gaussian) "score_mc" else if (h0 %in% c("vmf", "hvmf")) "quadrature"
  check_derivative_selector(control$derivative_method, replacement)
  applicable("derivative_method", fast, "requires the fast composite bootstrap.")
  applicable("derivative_method", gaussian || h0 %in% c("vmf", "hvmf"),
             paste0("is not configurable for ", h0, ". Omit it."))
  derivative <- tolower(control$derivative_method %||% "auto")
  if (derivative == "auto") derivative <- if (directional) "quadrature" else "score_mc"
  applicable(c("derivative_mc_size", "derivative_mc_seed"), fast && derivative == "score_mc",
             "requires a fast 'score_mc' correction.")
  applicable("derivative_grid_size", fast && directional && derivative == "quadrature",
             "requires directional quadrature in the fast bootstrap.")

  profile <- resolve_gof_profile(control, h0, fast, gaussian, derivative)
  applicable("gaussian_quadrature_abs_tol", profile == "gaussian_quadrature",
             "requires the Gaussian quadrature preparation.")
  applicable(c("profile_l_max", "profile_quad_n"), rotational || spherical_time,
             "requires a Legendre profile in this family.")
  applicable("time_quad_n", spherical_time, "applies only to spherical time mixture profiles.")
  applicable("hvmf_tol", h0 == "hvmf", "applies only to HvMF.")
  compositional <- h0 %in% c("logistic_gaussian", "logistic_gaussian_ar1")
  applicable("covariance_tol", gaussian || h0 %in% c("logistic_gaussian_ar1", "normal_sigma_Id"),
             "requires a Gaussian profile that thresholds covariance eigenvalues.")
  applicable("fast_multiplier_cache_corrections",
             fast, "requires the fast bootstrap.")
  applicable("observed_profile_n_cores", fast && (want_cvm || (want_ks && sample_grid)),
             "requires a fast sample-based observed profile.")
  if (!is.null(control$bootstrap_chunk_size) && !fast && spherical_time) {
    gof_control_error("bootstrap_chunk_size", "requires an available bootstrap procedure.")
  }
  progress <- control$progress_bar
  if (!is.null(progress) && (!is.logical(progress) || length(progress) != 1L ||
                            !is.null(dim(progress)) || is.na(progress))) {
    gof_control_error("progress_bar", "must be TRUE or FALSE.")
  }
  for (name in intersect(names(control), c("bootstrap_chunk_size", "derivative_mc_size",
      "derivative_mc_seed", "derivative_grid_size",
      "observed_profile_n_cores", "profile_l_max", "profile_quad_n", "time_quad_n"))) {
    lower <- switch(name, derivative_mc_seed = -.Machine$integer.max, profile_l_max = 0L, time_quad_n = 2L,
                    derivative_grid_size = if (h0 == "hvmf") 3L else if (h0 == "vmf_fixed_kappa") 33L else 17L,
                    1L)
    check_integer_argument(control[[name]], paste0("control$", name), lower = lower)
    if (name == "derivative_grid_size" && angular && control[[name]] %% 2L != 1L) {
      gof_control_error(name, "must be odd for vMF.")
    }
  }
  for (name in intersect(names(control), c("covariance_tol", "gaussian_quadrature_abs_tol",
      "hvmf_tol"))) {
    value <- control[[name]]
    if (!is_finite_numeric_scalar(value) || value <= 0) gof_control_error(name, "must be positive and finite.")
  }

  quadform_keys <- "quadform_control"
  quadform <- gaussian || h0 %in% c("logistic_gaussian_ar1", "restricted_spiked_normal")
  if (quadform && any(c(quadform_keys, "gaussian_quadrature_abs_tol") %in% names(control))) {
    n_coordinates <- ncol(data)
    if (compositional) {
      if (!is.matrix(data) && !is.data.frame(data)) {
        n_coordinates <- ncol(coerce_logistic_gaussian_simplex_matrix(data))
      }
      n_coordinates <- n_coordinates - 1L
    } else if (is.vector(data)) {
      n_coordinates <- length(data)
    } else if (!is.null(data) && !is.matrix(data) && !is.data.frame(data)) {
      n_coordinates <- ncol(as.matrix(data))
    }
    one_coordinate <- isTRUE(n_coordinates == 1L)
    applicable("gaussian_quadrature_abs_tol", !one_coordinate,
               "requires at least two Gaussian coordinates; the univariate profile is analytic.")
    applicable(quadform_keys, !one_coordinate || (h0 == "logistic_gaussian_ar1" && null$type != "simple"),
               "does not apply to a one-coordinate Gaussian profile, which is analytic.")
  }
  applicable(quadform_keys, h0 != "normal_sigma_Id",
             "does not apply to an isotropic normal profile, which is analytic.")
  out <- c(resolve_gof_fit_control(control, h0, null, fast),
           resolve_gof_quadform_control(control, quadform))
  names_map <- c(
    covariance_tol = if (compositional) "logistic_gaussian_cov_tol" else "mvnormal_cov_tol",
    derivative_grid_size = if (h0 == "hvmf") "hvmf_derivative_n_y" else "vmf_derivative_n_u",
    profile_l_max = if (rotational) paste0(h0, "_L_max") else "profile_l_max",
    profile_quad_n = if (rotational) paste0(h0, "_quad_n") else "profile_quad_n"
  )
  for (name in intersect(names(names_map), names(control))) out[names_map[[name]]] <- control[name]
  same <- intersect(names(control), c("derivative_mc_seed", "derivative_mc_size",
    "gaussian_quadrature_abs_tol", "hvmf_tol",
    "observed_profile_n_cores", "progress_bar", "time_quad_n"))
  out[same] <- control[same]
  if (!is.null(control$derivative_method)) out$derivative_method <- tolower(control$derivative_method)
  if (gaussian && profile == "gaussian_quadrature") out$.gof_gaussian_profile_quadrature <- TRUE
  if (!is.null(control$bootstrap_chunk_size)) {
    out$fast_bootstrap_chunk_size <- control$bootstrap_chunk_size
    out$reestimated_bootstrap_chunk_size <- control$bootstrap_chunk_size
  }
  cache <- control$fast_multiplier_cache_corrections
  if (!is.null(cache)) {
    if (!isTRUE(cache) && !isFALSE(cache)) {
      check_selector(cache, "control$fast_multiplier_cache_corrections", c("auto", "true", "false"))
    }
    out$fast_multiplier_cache_corrections <- tolower(as.character(cache))
    if (out$fast_multiplier_cache_corrections != "auto") out$.gof_explicit_cache <- TRUE
  }
  out
}
