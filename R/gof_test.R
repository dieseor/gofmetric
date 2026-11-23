gof_test_families <- function() {
  c("normal", "mvnormal", "restricted_spiked_normal", "normal_sigma_Id",
    "vmf", "vmf_fixed_kappa", "hvmf", "logistic_gaussian",
    "logistic_gaussian_ar1", "cardioid", "small_circle",
    "uniform_beta_mixture", "sunspots_joint_time_space")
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
  extra <- list(...)
  advanced_names <- names(extra)[names(extra) %in% c("null", "bootstrap_method")]
  if (anyDuplicated(advanced_names)) {
    stop("Supply `null` and `bootstrap_method` at most once each.", call. = FALSE)
  }
  null <- extra[["null"]]
  extra$null <- NULL
  if (!is.null(null) && !is.null(theta)) {
    stop("Supply either `theta` or `null` to specify the null hypothesis.", call. = FALSE)
  }
  if (is.null(null)) {
    null <- if (is.null(theta)) list(type = "composite") else list(type = "simple", theta = theta)
  }
  if (h0 == "vmf_fixed_kappa" && is.list(null) && is.null(null$type)) {
    null$type <- "composite"
  }
  simple_null <- identical(validate_null_object(null)$type, "simple")
  if (simple_null && h0 == "sunspots_joint_time_space") {
    stop("The joint sunspots test requires a composite null.", call. = FALSE)
  }

  if ("bootstrap_method" %in% names(extra)) {
    method <- match.arg(extra[["bootstrap_method"]], c("reestimated", "fast_multiplier"))
    requested <- if (method == "fast_multiplier") "fast" else "reestimated"
    if (!missing(bootstrap) && match.arg(bootstrap) != requested) {
      stop("`bootstrap` and `bootstrap_method` specify different methods.", call. = FALSE)
    }
    bootstrap <- requested
    extra$bootstrap_method <- NULL
  } else if (missing(bootstrap) && simple_null) {
    bootstrap <- "reestimated"
  }
  bootstrap <- match.arg(bootstrap)
  if (simple_null && bootstrap == "fast") {
    stop("The fast bootstrap is only implemented for composite nulls; a simple null uses the standard multiplier bootstrap (bootstrap = \"reestimated\").", call. = FALSE)
  }
  wrapper <- get(paste0("multiplier_bootstrap_", h0), mode = "function")
  args <- list(
    data = data,
    null = null,
    statistics = statistics,
    B = B,
    seed = seed,
    n_cores = n_cores,
    bootstrap_method = if (bootstrap == "fast") "fast_multiplier" else "reestimated"
  )
  # Joint fast KS and CvM require lightweight preparation.
  if (bootstrap == "fast" && is.null(extra$keep)) {
    args$keep <- list(observed_process = FALSE, bootstrap_statistics = TRUE, bootstrap_thetas = FALSE)
  }
  # Under a composite normal null, estimate both the mean and the variance.
  if (h0 == "normal" && !simple_null && is.null(extra$unknown_param)) {
    args$unknown_param <- "both"
  }
  args[names(extra)] <- extra
  result <- do.call(wrapper, args)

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
