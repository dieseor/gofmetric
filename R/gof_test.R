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
  advanced <- setdiff(names(formals(wrapper)), names(formals(gof_test)))
  check_gof_argument_names(extra, advanced, "`...` arguments")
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
  unknown_param <- extra[["unknown_param"]]
  check_gof_fixed_parameters(null[["fixed"]], h0, simple_null, unknown_param)
  if (h0 == "normal" && !simple_null && is.null(unknown_param)) {
    extra$unknown_param <- "both"
  }

  if ("bootstrap_method" %in% names(extra)) {
    # The historical alias selects re-estimation when explicitly set to NULL.
    method <- match.arg(extra[["bootstrap_method"]], c("reestimated", "fast_multiplier"))
    requested <- if (method == "fast_multiplier") "fast" else "reestimated"
    if (!missing(bootstrap) && !is.null(bootstrap) && match.arg(bootstrap) != requested) {
      stop("`bootstrap` and `bootstrap_method` specify different methods.", call. = FALSE)
    }
    bootstrap <- requested
    extra$bootstrap_method <- NULL
  } else if (simple_null && (missing(bootstrap) || is.null(bootstrap))) {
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
  # The internal adapters also retain the process matrix and keep their existing option.
  names(keep_defaults)[names(keep_defaults) == "observed_profiles"] <- "observed_process"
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
