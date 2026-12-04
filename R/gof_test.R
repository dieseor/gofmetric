gof_test_families <- function() {
  c("normal", "mvnormal", "restricted_spiked_normal", "normal_sigma_Id",
    "vmf", "vmf_fixed_kappa", "hvmf", "logistic_gaussian",
    "logistic_gaussian_ar1", "cardioid", "small_circle",
    "uniform_beta_mixture", "spherical_time_mixture")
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

infer_gof_unknown_param <- function(fixed, h0, simple) {
  if (is.null(fixed)) return(NULL)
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
  fixed_mean <- any(supplied %in% parameters$mu)
  fixed_dispersion <- any(supplied %in% parameters$sigma)
  if (fixed_mean && fixed_dispersion) {
    stop("To fix both the mean and dispersion, specify a simple null with `theta` or `null$theta`.",
         call. = FALSE)
  }
  if (length(supplied) == 2L) {
    canonical <- if (fixed_dispersion) function(x) unname(as.matrix(x)) else as.numeric
    values <- lapply(fixed[supplied], canonical)
    if (!isTRUE(all.equal(values[[1L]], values[[2L]], tolerance = 0))) {
      stop("`null$fixed$", supplied[[1L]], "` and `null$fixed$", supplied[[2L]],
           "` must agree.", call. = FALSE)
    }
  }
  if (fixed_mean) "sigma" else if (fixed_dispersion) "mu" else NULL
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
  if ("unknown_param" %in% names(extra)) {
    stop("Unknown name `unknown_param` in `...` arguments. ",
         "For a partially specified composite null, supply the known parameter in `null$fixed`.",
         call. = FALSE)
  }
  advanced <- setdiff(names(formals(wrapper)), c(
    names(formals(gof_test)), "bootstrap_method", "fast_multiplier_backend",
    "fast_multiplier_cpp_kernel", "fuse_ks_cvm", "cache_block_corrections", "unknown_param"
  ))
  check_gof_argument_names(extra, advanced, "`...` arguments")
  control <- extra[["control"]]
  if (!is.null(control)) {
    if (!is.list(control) || is.data.frame(control)) stop("`control` must be a named list.", call. = FALSE)
    check_distance_profile_backend_argument(control)
    check_gof_argument_names(control, gof_test_control_names(), "`control` options")
  }
  backend <- extra[["distance_profile_backend"]]
  if ("distance_profile_backend" %in% names(extra)) {
    if (h0 == "vmf_fixed_kappa" && is.character(backend) &&
        length(backend) == 1L && is.null(dim(backend))) {
      backend <- match.arg(backend, c("r", "cpp"))
    }
    check_selector(backend, "distance_profile_backend", c("r", "cpp"))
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
    if (h0 == "cardioid" && "theta_start" %in% names(null)) {
      stop("Unknown name `theta_start` in `null` fields. ",
           "Use `control$theta_start` for the observed fit.",
           call. = FALSE)
    }
    fields <- c("type", "theta", "fixed", if (h0 == "vmf_fixed_kappa") "kappa")
    check_gof_argument_names(null, fields, "`null` fields")
    if (h0 == "vmf_fixed_kappa" && is.null(null[["type"]])) null$type <- "composite"
  }
  null <- validate_null_object(null)
  if (h0 == "vmf_fixed_kappa" && is.null(extra[["kappa"]])) {
    stop('Supply `kappa` through `...` for `h0 = "vmf_fixed_kappa"`.',
         call. = FALSE)
  }
  simple_null <- identical(null$type, "simple")
  if (simple_null && h0 == "spherical_time_mixture") {
    stop("The spherical time mixture test requires a composite null.", call. = FALSE)
  }
  if (!simple_null && !is.null(null[["theta"]])) {
    stop("`null$theta` requires a simple null.", call. = FALSE)
  }
  unknown_param <- infer_gof_unknown_param(null[["fixed"]], h0, simple_null)
  if (!simple_null && h0 == "normal") unknown_param <- unknown_param %||% "both"
  extra$unknown_param <- unknown_param

  if (simple_null && (missing(bootstrap) || is.null(bootstrap))) {
    bootstrap <- "reestimated"
  }
  bootstrap <- match.arg(bootstrap)
  if (simple_null && bootstrap == "fast") {
    stop("The fast bootstrap is only implemented for composite nulls; a simple null uses the standard multiplier bootstrap (bootstrap = \"reestimated\").", call. = FALSE)
  }
  statistics <- normalize_requested_statistics(statistics)
  ks_grid <- extra[["ks_grid"]]
  if (!"ks" %in% statistics && !is.null(ks_grid)) {
    stop("`ks_grid` requires the KS statistic.", call. = FALSE)
  }
  if (is.list(ks_grid) && !is.data.frame(ks_grid)) {
    check_gof_argument_names(ks_grid, c("mode", "omega_grid", "t_grid"), "`ks_grid` fields")
    if (is_sample_unique_distance_ks_grid(ks_grid) &&
        (!is.null(ks_grid[["omega_grid"]]) || !is.null(ks_grid[["t_grid"]]))) {
      stop('`ks_grid$mode = "sample_points_unique_distances"` does not use `omega_grid` or `t_grid`.',
           call. = FALSE)
    }
  }
  if (h0 == "spherical_time_mixture" && bootstrap != "fast") {
    stop("The spherical time mixture model supports only bootstrap = 'fast'.", call. = FALSE)
  }
  extra$control <- resolve_gof_control(control, h0, null, bootstrap, statistics, ks_grid, data)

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

  diagnostics <- result$diagnostics
  fields <- c("n", "alpha", "null_type", "spec_name",
              "distance_profile_backend_effective", "bootstrap_fit_warnings")
  fields <- c(fields, "common_observed_seconds", "elapsed_seconds")
  if ("ks" %in% statistics) fields <- c(fields, "lightweight_ks_prep")
  if ("cvm" %in% statistics) fields <- c(fields, "lightweight_cvm_prep")
  joint <- all(c("ks", "cvm") %in% statistics)
  if (joint) {
    fields <- c(fields, "shared_sample_ks_cvm_cache",
                if (used == "fast") "fast_multiplier_fuse_ks_cvm_effective"
                else "reestimated_fuse_ks_cvm_effective")
  }
  if (used == "fast") {
    fields <- c(fields, "fast_multiplier_backend_effective",
                "derivative_method_effective", "vhat_method", "Vhat_rcond")
    if (identical(diagnostics$derivative_method_effective, "score_mc")) {
      fields <- c(fields, "derivative_mc_size", "derivative_mc_seed")
    }
    sample_corrections <-
      identical(diagnostics$fast_ks_mode, "sample_points_unique_distances_streamed") ||
      identical(diagnostics$fast_cvm_mode, "sample_points_unique_distances_sorted_rows")
    if (sample_corrections) {
      fields <- c(fields, "fast_multiplier_cache_corrections_effective", "sample_correction_cache_bytes")
      if (joint && isTRUE(diagnostics$fast_multiplier_cache_corrections_effective)) {
        fields <- c(fields, "shared_sample_correction_cache")
      }
    }
    fields <- c(fields, "fast_ks_mode", "fast_cvm_mode", "fast_prep_seconds",
                "derivative_method_selection_source", "Vhat_eigenvalues")
    if (identical(diagnostics$fast_multiplier_backend_effective, "cpp")) {
      fields <- c(fields, "fast_multiplier_cpp_kernel_effective")
    }
    if (isTRUE(diagnostics$Psi_aux_dim[1L] > 0L)) {
      fields <- c(fields, "score_mean_aux_norm")
    }
    # The Gaussian preparation alone supplies these quadrature settings.
    if (isTRUE(!is.na(diagnostics$quadrature_abs_tol))) {
      fields <- c(fields, "quadrature_algorithm", "quadrature_abs_tol",
                  "quadrature_max_terms", "quadrature_max_terms_used",
                  "quadrature_max_residual_error_estimate",
                  "quadrature_max_condition_number",
                  "quadrature_max_propagated_error_estimate")
    }
  }
  result$diagnostics <- Filter(
    function(value) length(value) > 0L && !all(is.na(value)),
    diagnostics[intersect(fields, names(diagnostics))]
  )
  class(result) <- c("gofmetric_test", class(result))
  result
}

print.gofmetric_test <- function(x, ...) {
  digits <- max(1L, getOption("digits") - 3L)
  diagnostics <- x$diagnostics
  bootstrap <- x$bootstrap
  cat("Distance-profile goodness-of-fit test\n\n",
      "Model: ", diagnostics$spec_name, " (", diagnostics$null_type, " null)\n",
      "Sample size: ", diagnostics$n, "\n",
      "Bootstrap: ", bootstrap$used, " (B = ", bootstrap$B,
      if (bootstrap$fallback) paste0(", fallback from ", bootstrap$requested),
      ")\n\n", sep = "")

  labels <- c(ks = "KS", cvm = "CvM")
  for (name in names(x$inference)) {
    stat <- x$inference[[name]]
    cat(labels[[name]], ": statistic = ", format(stat$observed, digits = digits),
        ", p-value = ", format.pval(stat$p_value, digits = digits), "\n", sep = "")
  }
  invisible(x)
}
