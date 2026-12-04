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
  check_distance_profile_backend_argument(control)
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
  check_distance_profile_backend_argument(control)
  if (missing(fast_multiplier_backend)) {
    fast_multiplier_backend <- control$fast_multiplier_backend %||% fast_multiplier_backend
  }
  if (missing(fuse_ks_cvm)) {
    fuse_ks_cvm <- control$fast_multiplier_fuse_ks_cvm %||% fuse_ks_cvm
  }
  if (missing(cache_block_corrections)) {
    cache_block_corrections <- control$fast_multiplier_cache_corrections %||% cache_block_corrections
  }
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
  check_derivative_selector(control$derivative_method, "score_mc")
  requested_method <- tolower(as.character(control$derivative_method %||% "auto"))
  effective_method <- if (identical(requested_method, "auto")) {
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
  control$derivative_mc_size <- control$derivative_mc_size %||% 10000L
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
  check_distance_profile_backend_argument(control)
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

  check_derivative_selector(control$derivative_method, "quadrature")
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
  check_distance_profile_backend_argument(control)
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

  check_derivative_selector(control$derivative_method, "quadrature")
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
  check_distance_profile_backend_argument(control)
  check_derivative_selector(control$derivative_method, "score_mc")
  requested_method <- tolower(as.character(control$derivative_method %||% "auto"))
  effective_method <- if (identical(requested_method, "auto")) {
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
  control$derivative_mc_size <- control$derivative_mc_size %||% 10000L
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
  check_distance_profile_backend_argument(control)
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
  check_distance_profile_backend_argument(control)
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
  check_distance_profile_backend_argument(control)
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
  check_distance_profile_backend_argument(control)

  if (missing(fast_multiplier_backend)) {
    fast_multiplier_backend <- control$fast_multiplier_backend %||% fast_multiplier_backend
  }
  if (missing(fast_multiplier_cpp_kernel)) {
    fast_multiplier_cpp_kernel <- control$fast_multiplier_cpp_kernel %||% fast_multiplier_cpp_kernel
  }
  if (missing(fuse_ks_cvm)) {
    fuse_ks_cvm <- control$fast_multiplier_fuse_ks_cvm %||% fuse_ks_cvm
  }
  if (missing(cache_block_corrections)) {
    cache_block_corrections <- control$fast_multiplier_cache_corrections %||% cache_block_corrections
  }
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
    control$derivative_mc_size %||% 10000L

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
  check_distance_profile_backend_argument(control)
  if (missing(fast_multiplier_backend)) {
    fast_multiplier_backend <- control$fast_multiplier_backend %||% fast_multiplier_backend
  }
  if (missing(fast_multiplier_cpp_kernel)) {
    fast_multiplier_cpp_kernel <- control$fast_multiplier_cpp_kernel %||% fast_multiplier_cpp_kernel
  }
  if (missing(fuse_ks_cvm)) {
    fuse_ks_cvm <- control$fast_multiplier_fuse_ks_cvm %||% fuse_ks_cvm
  }
  if (missing(cache_block_corrections)) {
    cache_block_corrections <- control$fast_multiplier_cache_corrections %||% cache_block_corrections
  }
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
  control$derivative_mc_size <- control$derivative_mc_size %||% 10000L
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
  check_distance_profile_backend_argument(control)
  if (missing(fast_multiplier_backend)) {
    fast_multiplier_backend <- control$fast_multiplier_backend %||% fast_multiplier_backend
  }
  if (missing(fast_multiplier_cpp_kernel)) {
    fast_multiplier_cpp_kernel <- control$fast_multiplier_cpp_kernel %||% fast_multiplier_cpp_kernel
  }
  if (missing(fuse_ks_cvm)) {
    fuse_ks_cvm <- control$fast_multiplier_fuse_ks_cvm %||% fuse_ks_cvm
  }
  if (missing(cache_block_corrections)) {
    cache_block_corrections <- control$fast_multiplier_cache_corrections %||% cache_block_corrections
  }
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

multiplier_bootstrap_spherical_time_mixture <- function(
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
  check_distance_profile_backend_argument(control)
  if (!identical(bootstrap_method, "fast_multiplier")) {
    stop("The spherical time mixture model supports only `bootstrap_method = 'fast_multiplier'`.",
         call. = FALSE)
  }
  if (!is.list(null) || !identical(null$type, "composite")) {
    stop("The fast spherical time mixture test currently requires `null = list(type = 'composite')`.",
         call. = FALSE)
  }
  if (!is.list(control)) stop("`control` must be a list.", call. = FALSE)
  if (!is.null(control$hemisphere_regression) &&
      !identical(control$hemisphere_regression, "shared")) {
    stop("The spherical time mixture requires `hemisphere_regression = 'shared'`.",
         call. = FALSE)
  }
  control$hemisphere_regression <- "shared"
  if (is.null(ks_grid)) ks_grid <- make_sample_unique_distance_ks_grid()
  multiplier_bootstrap_gof(
    data = data,
    spec = make_spherical_time_mixture_spec("shared"),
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
  check_distance_profile_backend_argument(control)
  kappa <- vmf_fixed_kappa_validate(kappa)
  null_kappa <- if (is.list(null)) null[["kappa"]] else NULL
  if (!is.null(null_kappa) &&
      abs(vmf_fixed_kappa_validate(null_kappa) - kappa) > 1e-12 * max(1, kappa)) {
    stop("`null$kappa` is inconsistent with the fixed concentration argument `kappa`.", call. = FALSE)
  }
  distance_type <- match.arg(distance_type)
  distance_profile_backend <- match.arg(distance_profile_backend)
  if (missing(fast_multiplier_backend)) {
    fast_multiplier_backend <- control$fast_multiplier_backend %||% fast_multiplier_backend
  }
  if (missing(fast_multiplier_cpp_kernel)) {
    fast_multiplier_cpp_kernel <- control$fast_multiplier_cpp_kernel %||% fast_multiplier_cpp_kernel
  }
  if (missing(fuse_ks_cvm)) {
    fuse_ks_cvm <- control$fast_multiplier_fuse_ks_cvm %||% fuse_ks_cvm
  }
  if (missing(cache_block_corrections)) {
    cache_block_corrections <- control$fast_multiplier_cache_corrections %||% cache_block_corrections
  }
  fast_multiplier_backend <- normalize_fast_multiplier_backend(fast_multiplier_backend[[1L]])
  fast_multiplier_cpp_kernel <- normalize_fast_multiplier_cpp_kernel(fast_multiplier_cpp_kernel[[1L]])
  fuse_ks_cvm <- normalize_fast_multiplier_fusion(fuse_ks_cvm)
  cache_block_corrections <- normalize_fast_multiplier_cache(cache_block_corrections[[1L]])
  check_derivative_selector(control$derivative_method, "quadrature")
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
