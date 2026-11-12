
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
  if (!is.null(theta)) {
    if (h0 == "sunspots_joint_time_space") {
      stop("The joint sunspots test currently requires a composite null (`theta = NULL`).", call. = FALSE)
    }
    if (missing(bootstrap)) bootstrap <- "reestimated"
  }
  bootstrap <- match.arg(bootstrap)
  if (!is.null(theta) && bootstrap == "fast") {
    stop("The fast bootstrap is only implemented for composite nulls; a simple null uses the standard multiplier bootstrap (bootstrap = \"reestimated\").", call. = FALSE)
  }
  wrapper <- get(paste0("multiplier_bootstrap_", h0), mode = "function")
  extra <- list(...)

  args <- list(
    data = data,
    null = if (is.null(theta)) list(type = "composite") else list(type = "simple", theta = theta),
    statistics = statistics,
    B = B,
    seed = seed,
    n_cores = n_cores
  )
  if ("bootstrap_method" %in% names(formals(wrapper))) {
    args$bootstrap_method <- if (bootstrap == "fast") "fast_multiplier" else "reestimated"
  } else if (bootstrap == "fast") {
    stop("The fast bootstrap is not available for h0 = \"", h0,
         "\"; use bootstrap = \"reestimated\".", call. = FALSE)
  }
  # The fast bootstrap evaluates KS and CvM together and does not keep the
  # observed process.
  if (bootstrap == "fast" && is.null(extra$keep)) {
    args$keep <- list(observed_process = FALSE, bootstrap_statistics = TRUE, bootstrap_thetas = FALSE)
  }
  # Under a composite normal null, estimate both the mean and the variance.
  if (h0 == "normal" && is.null(theta) && is.null(extra$unknown_param)) {
    args$unknown_param <- "both"
  }
  args[names(extra)] <- extra
  result <- do.call(wrapper, args)

  used <- result$diagnostics$effective_bootstrap_method %||% args$bootstrap_method %||% "reestimated"
  used <- if (identical(used, "fast_multiplier")) "fast" else "reestimated"
  fallback <- bootstrap == "fast" && used == "reestimated"
  reason <- result$diagnostics$fallback_reason %||% NA_character_
  result$bootstrap <- list(requested = bootstrap, used = used, fallback = fallback,
                           fallback_reason = if (fallback) reason else NA_character_)
  if (fallback) {
    warning("The fast bootstrap could not be used",
            if (!is.na(reason)) paste0(" (", reason, ")"),
            "; the re-estimated bootstrap was used instead.", call. = FALSE)
  }
  result
}


multiplier_bootstrap_normal <- function(data,
                                        null,
                                        statistics = c("ks", "cvm"),
                                        ks_grid = NULL,
                                        B = 5000,
                                        alpha = 0.05,
                                        multipliers = NULL,
                                        n_cores = 1,
                                        seed = NULL,
                                        bootstrap_method = c("reestimated", "fast_multiplier"),
                                        keep = list(
                                          observed_process = TRUE,
                                          bootstrap_statistics = TRUE,
                                          bootstrap_thetas = FALSE
                                        ),
                                        control = list(),
                                        unknown_param = NULL,
                                        distance_profile_backend = c("r", "cpp")) {
  spec <- make_normal_spec(unknown_param = unknown_param)
  multiplier_bootstrap_gof(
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
    bootstrap_method = bootstrap_method,
    keep = keep,
    control = control,
    distance_profile_backend = distance_profile_backend
  )
}


multiplier_bootstrap_mvnormal <- function(data,
                                          null,
                                          statistics = c("ks", "cvm"),
                                          ks_grid = NULL,
                                          B = 5000,
                                          alpha = 0.05,
                                          multipliers = NULL,
                                          n_cores = 1,
                                          seed = NULL,
                                          bootstrap_method = c("reestimated", "fast_multiplier"),
                                          keep = list(
                                            observed_process = TRUE,
                                            bootstrap_statistics = TRUE,
                                            bootstrap_thetas = FALSE
                                          ),
                                          control = list(),
                                          unknown_param = "both",
                                          distance_profile_backend = c("r", "cpp"),
                                          fast_multiplier_backend = c("cpp", "r"),
                                          fuse_ks_cvm = TRUE,
                                          cache_block_corrections = c(
                                            "auto", "true", "false"
                                          )) {
  fast_multiplier_backend <- normalize_fast_multiplier_backend(
    fast_multiplier_backend
  )
  fuse_ks_cvm <- normalize_fast_multiplier_fusion(fuse_ks_cvm)
  cache_block_corrections <- normalize_fast_multiplier_cache(
    cache_block_corrections
  )
  control$fast_multiplier_backend <- fast_multiplier_backend
  control$fast_multiplier_fuse_ks_cvm <- fuse_ks_cvm
  control$fast_multiplier_cache_corrections <- cache_block_corrections
  requested_method <- tolower(as.character(control$derivative_method %||% "auto"))
  effective_method <- if (requested_method %in% c("auto", "deterministic")) {
    "score_mc"
  } else {
    requested_method
  }
  selection_source <- if (!is.null(control$derivative_method)) {
    if (identical(requested_method, "auto")) "explicit_auto" else "explicit"
  } else {
    "model_default"
  }
  control$derivative_method <- effective_method
  control$derivative_mc_size <- as.integer(control$derivative_mc_size %||% 10000L)
  spec <- make_mvnormal_spec(unknown_param = unknown_param)
  result <- multiplier_bootstrap_gof(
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
    bootstrap_method = bootstrap_method,
    keep = keep,
    control = control,
    distance_profile_backend = distance_profile_backend
  )
  result$diagnostics$fast_multiplier_backend_requested <-
    fast_multiplier_backend
  result$diagnostics$fast_multiplier_fuse_ks_cvm_requested <-
    fuse_ks_cvm
  result$diagnostics$fast_multiplier_cache_corrections_requested <-
    cache_block_corrections
  result$diagnostics$derivative_method_requested <- requested_method
  result$diagnostics$derivative_method_effective <-
    result$diagnostics$derivative_method %||% NA_character_
  result$diagnostics$derivative_method_selection_source <- selection_source
  if (!identical(
      result$diagnostics$effective_bootstrap_method,
      "fast_multiplier"
  )) {
    result$diagnostics$fast_multiplier_backend_effective <- "r"
    result$diagnostics$fast_multiplier_fuse_ks_cvm_effective <- FALSE
    result$diagnostics$fast_multiplier_cache_corrections_effective <- FALSE
  }
  result
}


multiplier_bootstrap_vmf <- function(data,
                                     null,
                                     statistics = c("ks", "cvm"),
                                     ks_grid = NULL,
                                     B = 5000,
                                     alpha = 0.05,
                                     multipliers = NULL,
                                     n_cores = 1,
                                     seed = NULL,
                                     bootstrap_method = c("reestimated", "fast_multiplier"),
                                     keep = list(
                                       observed_process = TRUE,
                                       bootstrap_statistics = TRUE,
                                       bootstrap_thetas = FALSE
                                     ),
                                     control = list(),
                                     distance_type = c("chordal", "geodesic"),
                                     unknown_param = "xi",
                                     distance_profile_backend = c("r", "cpp"),
                                     fast_multiplier_backend = c("cpp", "r"),
                                     fast_multiplier_cpp_kernel = c(
                                       "contiguous_double", "legacy"
                                     ),
                                     fuse_ks_cvm = TRUE,
                                     cache_block_corrections = c(
                                       "auto", "true", "false"
                                     )) {
  distance_type <- match.arg(distance_type)
  fast_multiplier_backend <- normalize_fast_multiplier_backend(
    if (missing(fast_multiplier_backend)) {
      control$fast_multiplier_backend %||% "cpp"
    } else {
      fast_multiplier_backend
    }
  )
  fast_multiplier_cpp_kernel <- normalize_fast_multiplier_cpp_kernel(
    if (missing(fast_multiplier_cpp_kernel)) {
      control$fast_multiplier_cpp_kernel %||% "contiguous_double"
    } else {
      fast_multiplier_cpp_kernel
    }
  )
  fuse_ks_cvm <- normalize_fast_multiplier_fusion(
    if (missing(fuse_ks_cvm)) {
      control$fast_multiplier_fuse_ks_cvm %||% TRUE
    } else {
      fuse_ks_cvm
    }
  )
  cache_block_corrections <- normalize_fast_multiplier_cache(
    if (missing(cache_block_corrections)) {
      control$fast_multiplier_cache_corrections %||% "auto"
    } else {
      cache_block_corrections
    }
  )
  control$fast_multiplier_backend <- fast_multiplier_backend
  control$fast_multiplier_cpp_kernel <- fast_multiplier_cpp_kernel
  control$fast_multiplier_fuse_ks_cvm <- fuse_ks_cvm
  control$fast_multiplier_cache_corrections <- cache_block_corrections
  spec <- make_vmf_spec(
    distance_type = distance_type,
    unknown_param = unknown_param
  )

  legacy_mc_control <- is.null(control$derivative_method) &&
    (!is.null(control$derivative_mc_size) ||
       !is.null(control$derivative_mc_seed))
  requested_method <- control$derivative_method %||% "quadrature"
  selection_source <- if (!is.null(control$derivative_method)) {
    "explicit"
  } else if (legacy_mc_control) {
    "model_default_legacy_mc_controls_ignored"
  } else {
    "model_default"
  }
  result <- multiplier_bootstrap_gof(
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
    bootstrap_method = bootstrap_method,
    keep = keep,
    control = control,
    distance_profile_backend = distance_profile_backend
  )
  result$diagnostics$derivative_method_requested <- requested_method
  result$diagnostics$derivative_method_selection_source <- selection_source
  result$diagnostics$derivative_method_effective <-
    result$diagnostics$derivative_method %||% NA_character_
  result$diagnostics$fast_multiplier_backend_requested <-
    fast_multiplier_backend
  result$diagnostics$fast_multiplier_cpp_kernel_requested <-
    fast_multiplier_cpp_kernel
  result$diagnostics$fast_multiplier_fuse_ks_cvm_requested <-
    fuse_ks_cvm
  result$diagnostics$fast_multiplier_cache_corrections_requested <-
    cache_block_corrections
  if (!identical(
      result$diagnostics$effective_bootstrap_method,
      "fast_multiplier"
  )) {
    result$diagnostics$fast_multiplier_backend_effective <- "r"
    result$diagnostics$fast_multiplier_cpp_kernel_effective <- "not_used"
    result$diagnostics$fast_multiplier_fuse_ks_cvm_effective <- FALSE
    result$diagnostics$fast_multiplier_cache_corrections_effective <- FALSE
  }
  result
}


multiplier_bootstrap_hvmf <- function(data,
                                      null,
                                      statistics = c("ks", "cvm"),
                                      ks_grid = NULL,
                                      B = 5000,
                                      alpha = 0.05,
                                      multipliers = NULL,
                                      n_cores = 1,
                                      seed = NULL,
                                      bootstrap_method = c("reestimated", "fast_multiplier"),
                                      keep = list(
                                        observed_process = TRUE,
                                        bootstrap_statistics = TRUE,
                                        bootstrap_thetas = FALSE
                                      ),
                                      control = list(),
                                      unknown_param = "both",
                                      distance_profile_backend = c("r", "cpp"),
                                      fast_multiplier_backend = c("cpp", "r"),
                                      fast_multiplier_cpp_kernel = c(
                                        "contiguous_double", "legacy"
                                      ),
                                      fuse_ks_cvm = TRUE,
                                      cache_block_corrections = c(
                                        "auto", "true", "false"
                                      )) {
  fast_multiplier_backend <- normalize_fast_multiplier_backend(
    if (missing(fast_multiplier_backend)) {
      control$fast_multiplier_backend %||% "cpp"
    } else {
      fast_multiplier_backend
    }
  )
  fast_multiplier_cpp_kernel <- normalize_fast_multiplier_cpp_kernel(
    if (missing(fast_multiplier_cpp_kernel)) {
      control$fast_multiplier_cpp_kernel %||% "contiguous_double"
    } else {
      fast_multiplier_cpp_kernel
    }
  )
  fuse_ks_cvm <- normalize_fast_multiplier_fusion(
    if (missing(fuse_ks_cvm)) {
      control$fast_multiplier_fuse_ks_cvm %||% TRUE
    } else {
      fuse_ks_cvm
    }
  )
  cache_block_corrections <- normalize_fast_multiplier_cache(
    if (missing(cache_block_corrections)) {
      control$fast_multiplier_cache_corrections %||% "auto"
    } else {
      cache_block_corrections
    }
  )
  control$fast_multiplier_backend <- fast_multiplier_backend
  control$fast_multiplier_cpp_kernel <- fast_multiplier_cpp_kernel
  control$fast_multiplier_fuse_ks_cvm <- fuse_ks_cvm
  control$fast_multiplier_cache_corrections <- cache_block_corrections
  spec <- make_hvmf_spec(unknown_param = unknown_param)

  legacy_mc_control <- is.null(control$derivative_method) &&
    (!is.null(control$derivative_mc_size) ||
       !is.null(control$derivative_mc_seed))
  requested_method <- control$derivative_method %||% "quadrature"
  selection_source <- if (!is.null(control$derivative_method)) {
    "explicit"
  } else if (legacy_mc_control) {
    "model_default_legacy_mc_controls_ignored"
  } else {
    "model_default"
  }
  result <- multiplier_bootstrap_gof(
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
    bootstrap_method = bootstrap_method,
    keep = keep,
    control = control,
    distance_profile_backend = distance_profile_backend
  )
  result$diagnostics$fast_multiplier_backend_requested <-
    fast_multiplier_backend
  result$diagnostics$fast_multiplier_cpp_kernel_requested <-
    fast_multiplier_cpp_kernel
  result$diagnostics$fast_multiplier_fuse_ks_cvm_requested <-
    fuse_ks_cvm
  result$diagnostics$fast_multiplier_cache_corrections_requested <-
    cache_block_corrections
  result$diagnostics$derivative_method_requested <- requested_method
  result$diagnostics$derivative_method_selection_source <- selection_source
  result$diagnostics$derivative_method_effective <-
    result$diagnostics$derivative_method %||% NA_character_
  if (!identical(
      result$diagnostics$effective_bootstrap_method,
      "fast_multiplier"
  )) {
    result$diagnostics$fast_multiplier_backend_effective <- "r"
    result$diagnostics$fast_multiplier_fuse_ks_cvm_effective <- FALSE
    result$diagnostics$fast_multiplier_cache_corrections_effective <- FALSE
  }
  result
}


multiplier_bootstrap_logistic_gaussian <- function(data,
                                                   null,
                                                   statistics = c("ks", "cvm"),
                                                   ks_grid = NULL,
                                                   B = 5000,
                                                   alpha = 0.05,
                                                   multipliers = NULL,
                                                   n_cores = 1,
                                                   seed = NULL,
                                                   bootstrap_method = c("reestimated", "fast_multiplier"),
                                                   keep = list(
                                                     observed_process = TRUE,
                                                     bootstrap_statistics = TRUE,
                                                     bootstrap_thetas = FALSE
                                                   ),
                                                   control = list(),
                                                   unknown_param = "both",
                                                   distance_profile_backend = c("r", "cpp")) {
  requested_method <- tolower(as.character(control$derivative_method %||% "auto"))
  effective_method <- if (requested_method %in% c("auto", "deterministic")) {
    "score_mc"
  } else {
    requested_method
  }
  selection_source <- if (!is.null(control$derivative_method)) {
    if (identical(requested_method, "auto")) "explicit_auto" else "explicit"
  } else {
    "model_default"
  }
  control$derivative_method <- effective_method
  control$derivative_mc_size <- as.integer(control$derivative_mc_size %||% 10000L)
  spec <- make_logistic_gaussian_spec(unknown_param = unknown_param)

  result <- multiplier_bootstrap_gof(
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
    bootstrap_method = bootstrap_method,
    keep = keep,
    control = control,
    distance_profile_backend = distance_profile_backend
  )
  result$diagnostics$derivative_method_requested <- requested_method
  result$diagnostics$derivative_method_effective <-
    result$diagnostics$derivative_method %||% NA_character_
  result$diagnostics$derivative_method_selection_source <- selection_source
  result
}


multiplier_bootstrap_uniform_beta_mixture <- function(data,
                                                      null,
                                                      statistics = c("ks", "cvm"),
                                                      ks_grid = NULL,
                                                      B = 5000,
                                                      alpha = 0.05,
                                                      multipliers = NULL,
                                                      n_cores = 1,
                                                      seed = NULL,
                                                      bootstrap_method = c("reestimated", "fast_multiplier"),
                                                      keep = list(
                                                        observed_process = TRUE,
                                                        bootstrap_statistics = TRUE,
                                                        bootstrap_thetas = FALSE
                                                      ),
                                                      control = list(),
                                                      distance_type = c("chordal", "geodesic"),
                                                      distance_profile_backend = c("r", "cpp")) {
  distance_type <- match.arg(distance_type)
  spec <- make_uniform_beta_mixture_spec(distance_type = distance_type)

  multiplier_bootstrap_gof(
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
    bootstrap_method = bootstrap_method,
    keep = keep,
    control = control,
    distance_profile_backend = distance_profile_backend
  )
}


multiplier_bootstrap_cardioid <- function(data,
                                          null,
                                          k,
                                          statistics = c("ks", "cvm"),
                                          ks_grid = NULL,
                                          B = 5000,
                                          alpha = 0.05,
                                          multipliers = NULL,
                                          n_cores = 1,
                                          seed = NULL,
                                          bootstrap_method = c("reestimated", "fast_multiplier"),
                                          keep = list(
                                            observed_process = TRUE,
                                            bootstrap_statistics = TRUE,
                                            bootstrap_thetas = FALSE
                                          ),
                                          control = list(),
                                          distance_type = c("chordal", "geodesic"),
                                          unknown_param = "both",
                                          distance_profile_backend = c("r", "cpp")) {
  distance_type <- match.arg(distance_type)
  spec <- make_cardioid_spec(
    k = k,
    distance_type = distance_type,
    unknown_param = unknown_param
  )

  multiplier_bootstrap_gof(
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
    bootstrap_method = bootstrap_method,
    keep = keep,
    control = control,
    distance_profile_backend = distance_profile_backend
  )
}


multiplier_bootstrap_small_circle <- function(data,
                                              null,
                                              statistics = c("ks", "cvm"),
                                              ks_grid = NULL,
                                              B = 5000,
                                              alpha = 0.05,
                                              multipliers = NULL,
                                              n_cores = 1,
                                              seed = NULL,
                                              bootstrap_method = c("reestimated", "fast_multiplier"),
                                              keep = list(
                                                observed_process = TRUE,
                                                bootstrap_statistics = TRUE,
                                                bootstrap_thetas = FALSE
                                                ),
                                                control = list(),
                                                distance_type = c("chordal", "geodesic"),
                                                distance_profile_backend = c("r", "cpp")) {
  distance_type <- match.arg(distance_type)
  spec <- make_small_circle_spec(distance_type = distance_type)

  multiplier_bootstrap_gof(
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
    bootstrap_method = bootstrap_method,
    keep = keep,
    control = control,
    distance_profile_backend = distance_profile_backend
  )
}


multiplier_bootstrap_normal_sigma_Id <- function(data, null,
                                                  statistics = c("ks", "cvm"),
                                                  ks_grid = NULL, B = 5000L,
                                                  alpha = 0.05, multipliers = NULL,
                                                  n_cores = 1L, seed = NULL,
                                                  bootstrap_method = c("reestimated", "fast_multiplier"),
                                                  keep = list(
                                                    observed_process = TRUE,
                                                    bootstrap_statistics = TRUE,
                                                    bootstrap_thetas = FALSE
                                                  ),
                                                  control = list(),
                                                  distance_profile_backend = c("r", "cpp"),
                                                  fast_multiplier_backend = c("cpp", "r"),
                                                  fast_multiplier_cpp_kernel = c("contiguous_double", "legacy"),
                                                  fuse_ks_cvm = TRUE,
                                                  cache_block_corrections = c("auto", "true", "false")) {
  fast_multiplier_backend <- normalize_fast_multiplier_backend(fast_multiplier_backend)
  fast_multiplier_cpp_kernel <- normalize_fast_multiplier_cpp_kernel(fast_multiplier_cpp_kernel)
  fuse_ks_cvm <- normalize_fast_multiplier_fusion(fuse_ks_cvm)
  cache_block_corrections <- normalize_fast_multiplier_cache(cache_block_corrections)
  control$fast_multiplier_backend <- fast_multiplier_backend
  control$fast_multiplier_cpp_kernel <- fast_multiplier_cpp_kernel
  control$fast_multiplier_fuse_ks_cvm <- fuse_ks_cvm
  control$fast_multiplier_cache_corrections <- cache_block_corrections
  derivative_method_was_supplied <- !is.null(control$derivative_method)
  requested_derivative_method <- tolower(as.character(control$derivative_method %||% "auto"))
  if (length(requested_derivative_method) != 1L ||
      !requested_derivative_method %in% c("auto", "score_mc")) {
    stop("The normal-sigma-Id fast multiplier supports only `derivative_method = 'score_mc'` (or 'auto').")
  }
  control$derivative_method <- "score_mc"
  control$derivative_mc_size <- as.integer(control$derivative_mc_size %||% 10000L)
  result <- multiplier_bootstrap_gof(
    data = data, spec = make_normal_sigma_Id_spec(), null = null,
    statistics = statistics, ks_grid = ks_grid, B = B, alpha = alpha,
    multipliers = multipliers, n_cores = n_cores, seed = seed,
    bootstrap_method = bootstrap_method, keep = keep, control = control,
    distance_profile_backend = distance_profile_backend
  )
  result$diagnostics$fast_multiplier_backend_requested <- fast_multiplier_backend
  result$diagnostics$fast_multiplier_cpp_kernel_requested <- fast_multiplier_cpp_kernel
  result$diagnostics$fast_multiplier_fuse_ks_cvm_requested <- fuse_ks_cvm
  result$diagnostics$fast_multiplier_cache_corrections_requested <- cache_block_corrections
  result$diagnostics$derivative_method_requested <- requested_derivative_method
  result$diagnostics$derivative_method_effective <- result$diagnostics$derivative_method %||% NA_character_
  result$diagnostics$derivative_method_selection_source <- if (!derivative_method_was_supplied) {
    "model_default"
  } else if (identical(requested_derivative_method, "auto")) {
    "explicit_auto"
  } else "explicit"
  result
}


multiplier_bootstrap_restricted_spiked_normal <- function(data,
                                                          null,
                                                          statistics = c("ks", "cvm"),
                                                          ks_grid = NULL,
                                                          B = 5000L,
                                                          alpha = 0.05,
                                                          multipliers = NULL,
                                                          n_cores = 1L,
                                                          seed = NULL,
                                                          bootstrap_method = c("reestimated", "fast_multiplier"),
                                                          keep = list(
                                                            observed_process = TRUE,
                                                            bootstrap_statistics = TRUE,
                                                            bootstrap_thetas = FALSE
                                                          ),
                                                          control = list(),
                                                          distance_profile_backend = c("r", "cpp"),
                                                          fast_multiplier_backend = c("cpp", "r"),
                                                          fast_multiplier_cpp_kernel = c(
                                                            "contiguous_double", "legacy"
                                                          ),
                                                          fuse_ks_cvm = TRUE,
                                                          cache_block_corrections = c(
                                                            "auto", "true", "false"
                                                          )) {
  fast_multiplier_backend <- normalize_fast_multiplier_backend(
    fast_multiplier_backend
  )
  fast_multiplier_cpp_kernel <- normalize_fast_multiplier_cpp_kernel(
    fast_multiplier_cpp_kernel
  )
  fuse_ks_cvm <- normalize_fast_multiplier_fusion(fuse_ks_cvm)
  cache_block_corrections <- normalize_fast_multiplier_cache(
    cache_block_corrections
  )
  control$fast_multiplier_backend <- fast_multiplier_backend
  control$fast_multiplier_cpp_kernel <- fast_multiplier_cpp_kernel
  control$fast_multiplier_fuse_ks_cvm <- fuse_ks_cvm
  control$fast_multiplier_cache_corrections <- cache_block_corrections
  # Restricted profiles deliberately use the score-Monte-Carlo identity.
  # `auto` is therefore an explicit synonym for this model's score-MC route.
  derivative_method_was_supplied <- !is.null(control$derivative_method)
  requested_derivative_method <- tolower(as.character(
    control$derivative_method %||% "auto"
  ))
  if (!requested_derivative_method %in% c("auto", "score_mc")) {
    stop(
      "The restricted-spiked normal fast multiplier supports only `derivative_method = 'score_mc'` (or 'auto')."
    )
  }
  control$derivative_method <- "score_mc"
  result <- multiplier_bootstrap_gof(
    data = data,
    spec = make_restricted_spiked_normal_spec(),
    null = null,
    statistics = statistics,
    ks_grid = ks_grid,
    B = B,
    alpha = alpha,
    multipliers = multipliers,
    n_cores = n_cores,
    seed = seed,
    bootstrap_method = bootstrap_method,
    keep = keep,
    control = control,
    distance_profile_backend = distance_profile_backend
  )
  result$diagnostics$fast_multiplier_backend_requested <- fast_multiplier_backend
  result$diagnostics$fast_multiplier_cpp_kernel_requested <- fast_multiplier_cpp_kernel
  result$diagnostics$fast_multiplier_fuse_ks_cvm_requested <- fuse_ks_cvm
  result$diagnostics$fast_multiplier_cache_corrections_requested <- cache_block_corrections
  result$diagnostics$derivative_method_requested <- requested_derivative_method
  result$diagnostics$derivative_method_effective <-
    result$diagnostics$derivative_method %||% NA_character_
  result$diagnostics$derivative_method_selection_source <- if (
    !derivative_method_was_supplied
  ) "model_default" else if (identical(requested_derivative_method, "auto")) {
    "explicit_auto"
  } else "explicit"
  result
}


multiplier_bootstrap_logistic_gaussian_ar1 <- function(
    data,
    null,
    statistics = c("ks", "cvm"),
    ks_grid = NULL,
    B = 5000L,
    alpha = 0.05,
    multipliers = NULL,
    n_cores = 1L,
    seed = NULL,
    bootstrap_method = c("reestimated", "fast_multiplier"),
    keep = list(
      observed_process = TRUE,
      bootstrap_statistics = TRUE,
      bootstrap_thetas = FALSE
    ),
    control = list(),
    distance_profile_backend = c("r", "cpp"),
    fast_multiplier_backend = c("cpp", "r"),
    fast_multiplier_cpp_kernel = c("contiguous_double", "legacy"),
    fuse_ks_cvm = TRUE,
    cache_block_corrections = c("auto", "true", "false")) {

  fast_multiplier_backend <-
    normalize_fast_multiplier_backend(fast_multiplier_backend)
  fast_multiplier_cpp_kernel <-
    normalize_fast_multiplier_cpp_kernel(fast_multiplier_cpp_kernel)
  fuse_ks_cvm <- normalize_fast_multiplier_fusion(fuse_ks_cvm)
  cache_block_corrections <-
    normalize_fast_multiplier_cache(cache_block_corrections)

  control$fast_multiplier_backend <- fast_multiplier_backend
  control$fast_multiplier_cpp_kernel <- fast_multiplier_cpp_kernel
  control$fast_multiplier_fuse_ks_cvm <- fuse_ks_cvm
  control$fast_multiplier_cache_corrections <- cache_block_corrections

  derivative_method_was_supplied <- !is.null(control$derivative_method)
  requested_derivative_method <-
    tolower(as.character(control$derivative_method %||% "auto"))

  if (length(requested_derivative_method) != 1L ||
      !requested_derivative_method %in% c("auto", "score_mc")) {
    stop(paste(
      "The Logistic-Gaussian AR(1) fast multiplier supports only",
      "`derivative_method = 'score_mc'` (or 'auto')."
    ))
  }

  control$derivative_method <- "score_mc"
  control$derivative_mc_size <-
    as.integer(control$derivative_mc_size %||% 10000L)

  result <- multiplier_bootstrap_gof(
    data = data,
    spec = make_logistic_gaussian_ar1_spec(),
    null = null,
    statistics = statistics,
    ks_grid = ks_grid,
    B = B,
    alpha = alpha,
    multipliers = multipliers,
    n_cores = n_cores,
    seed = seed,
    bootstrap_method = bootstrap_method,
    keep = keep,
    control = control,
    distance_profile_backend = distance_profile_backend
  )

  result$diagnostics$fast_multiplier_backend_requested <-
    fast_multiplier_backend
  result$diagnostics$fast_multiplier_cpp_kernel_requested <-
    fast_multiplier_cpp_kernel
  result$diagnostics$fast_multiplier_fuse_ks_cvm_requested <-
    fuse_ks_cvm
  result$diagnostics$fast_multiplier_cache_corrections_requested <-
    cache_block_corrections
  result$diagnostics$derivative_method_requested <-
    requested_derivative_method
  result$diagnostics$derivative_method_effective <-
    result$diagnostics$derivative_method %||% NA_character_
  result$diagnostics$derivative_method_selection_source <-
    if (!derivative_method_was_supplied) {
      "model_default"
    } else if (identical(requested_derivative_method, "auto")) {
      "explicit_auto"
    } else {
      "explicit"
    }

  result
}


multiplier_bootstrap_sunspots_joint_time_space <- function(
    data,
    null,
    statistics = c("ks", "cvm"),
    ks_grid = NULL,
    B = 5000,
    alpha = 0.05,
    multipliers = NULL,
    n_cores = 1,
    seed = NULL,
    bootstrap_method = "fast_multiplier",
    keep = list(
      observed_process = FALSE,
      bootstrap_statistics = TRUE,
      bootstrap_thetas = FALSE
    ),
    control = list(),
    distance_profile_backend = "cpp") {
  if (!identical(bootstrap_method, "fast_multiplier")) {
    stop("The joint sunspots model supports only `bootstrap_method = 'fast_multiplier'`.",
         call. = FALSE)
  }
  if (!is.list(null) || !identical(null$type, "composite")) {
    stop("The fast joint sunspots test currently requires `null = list(type = 'composite')`.",
         call. = FALSE)
  }
  if (!is.list(control)) stop("`control` must be a list.", call. = FALSE)
  if (!is.null(control$hemisphere_regression) &&
      !identical(control$hemisphere_regression, "shared")) {
    stop("The published joint sunspots model requires `hemisphere_regression = 'shared'`.",
         call. = FALSE)
  }
  control$hemisphere_regression <- "shared"
  if (is.null(ks_grid)) ks_grid <- make_sample_unique_distance_ks_grid()
  multiplier_bootstrap_gof(
    data = data,
    spec = make_sunspots_joint_time_space_spec("shared"),
    null = null,
    statistics = statistics,
    ks_grid = ks_grid,
    B = B,
    alpha = alpha,
    multipliers = multipliers,
    n_cores = n_cores,
    seed = seed,
    bootstrap_method = bootstrap_method,
    keep = keep,
    control = control,
    distance_profile_backend = distance_profile_backend
  )
}


multiplier_bootstrap_vmf_fixed_kappa <- function(data,
                                                 kappa,
                                                 null = list(type = "composite"),
                                                 statistics = c("ks", "cvm"),
                                                 ks_grid = NULL,
                                                 B = 5000L,
                                                 alpha = 0.05,
                                                 multipliers = NULL,
                                                 n_cores = 1L,
                                                 seed = NULL,
                                                 bootstrap_method = c("reestimated", "fast_multiplier"),
                                                 keep = list(observed_process = FALSE,
                                                             bootstrap_statistics = FALSE,
                                                             bootstrap_thetas = FALSE),
                                                 control = list(),
                                                 distance_type = c("chordal", "geodesic"),
                                                 distance_profile_backend = c("r", "cpp"),
                                                 fast_multiplier_backend = c("cpp", "r"),
                                                 fast_multiplier_cpp_kernel = c("contiguous_double", "legacy"),
                                                 fuse_ks_cvm = TRUE,
                                                 cache_block_corrections = c("auto", "true", "false")) {
  kappa <- vmf_fixed_kappa_validate(kappa)
  distance_type <- match.arg(distance_type)
  distance_profile_backend <- match.arg(distance_profile_backend)
  fast_multiplier_backend <- normalize_fast_multiplier_backend(fast_multiplier_backend[[1L]])
  fast_multiplier_cpp_kernel <- normalize_fast_multiplier_cpp_kernel(fast_multiplier_cpp_kernel[[1L]])
  fuse_ks_cvm <- normalize_fast_multiplier_fusion(fuse_ks_cvm)
  cache_block_corrections <- normalize_fast_multiplier_cache(cache_block_corrections[[1L]])
  control$derivative_method <- "quadrature"
  control$fast_multiplier_backend <- fast_multiplier_backend
  control$fast_multiplier_cpp_kernel <- fast_multiplier_cpp_kernel
  control$fast_multiplier_fuse_ks_cvm <- fuse_ks_cvm
  control$fast_multiplier_cache_corrections <- cache_block_corrections
  null$type <- null$type %||% "composite"
  null$kappa <- kappa

  result <- multiplier_bootstrap_gof(
    data = data, spec = make_vmf_fixed_kappa_spec(kappa, distance_type), null = null,
    statistics = statistics, ks_grid = ks_grid, B = B, alpha = alpha,
    multipliers = multipliers, n_cores = n_cores, seed = seed,
    bootstrap_method = bootstrap_method, keep = keep, control = control,
    distance_profile_backend = distance_profile_backend
  )
  result$diagnostics$fixed_kappa <- kappa
  result$diagnostics$unknown_param <- "mu_fixed_kappa"
  result$diagnostics$derivative_method_requested <- "quadrature"
  result$diagnostics$fast_multiplier_backend_requested <- fast_multiplier_backend
  result$diagnostics$fast_multiplier_cpp_kernel_requested <- fast_multiplier_cpp_kernel
  result$diagnostics$fast_multiplier_fuse_ks_cvm_requested <- fuse_ks_cvm
  result
}
