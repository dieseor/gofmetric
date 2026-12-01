gof_test_families <- function() {
  c("normal", "mvnormal", "restricted_spiked_normal", "normal_sigma_Id",
    "vmf", "vmf_fixed_kappa", "hvmf", "logistic_gaussian",
    "logistic_gaussian_ar1", "cardioid", "small_circle",
    "uniform_beta_mixture", "sunspots_joint_time_space")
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
  advanced <- setdiff(names(formals(wrapper)), c(
    names(formals(gof_test)), "bootstrap_method", "fast_multiplier_backend",
    "fast_multiplier_cpp_kernel", "fuse_ks_cvm", "cache_block_corrections"
  ))
  check_gof_argument_names(extra, advanced, "`...` arguments")
  control <- extra[["control"]]
  if (!is.null(control)) {
    if (!is.list(control) || is.data.frame(control)) stop("`control` must be a named list.", call. = FALSE)
    check_distance_profile_backend_argument(control)
    selectors <- intersect(names(control), c("quadform_method", "mvnormal_quadform_method",
                                             "logistic_gaussian_quadform_method"))
    if (length(selectors)) {
      stop("Unknown name `", selectors[[1L]], "` in `control` options. ",
           "Quadratic-form profiles use automatic algorithm selection.", call. = FALSE)
    }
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
  statistics <- normalize_requested_statistics(statistics)
  if (!"ks" %in% statistics && !is.null(extra[["ks_grid"]])) {
    stop("`ks_grid` requires the KS statistic.", call. = FALSE)
  }
  if (h0 == "sunspots_joint_time_space" && bootstrap != "fast") {
    stop("The joint sunspots model supports only bootstrap = 'fast'.", call. = FALSE)
  }
  extra$control <- resolve_gof_control(control, h0, null, bootstrap, statistics, extra[["ks_grid"]], data)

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
  if (identical(tolower(control$fast_multiplier_backend %||% ""), "auto")) {
    result$diagnostics$fast_multiplier_backend_requested <- "auto"
  }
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
