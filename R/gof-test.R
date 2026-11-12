
gof_test_families <- function() {
  c("normal", "mvnormal", "restricted_spiked_normal", "normal_sigma_Id",
    "vmf", "vmf_fixed_kappa", "hvmf", "logistic_gaussian",
    "logistic_gaussian_ar1", "cardioid", "small_circle",
    "uniform_beta_mixture", "sunspots_joint_time_space")
}


#' @title Goodness-of-fit tests on metric spaces
#'
#' @description Kolmogorov--Smirnov (KS) and Cramer--von Mises (CvM)
#' goodness-of-fit tests of a parametric family on a metric space, based on
#' distance profiles and calibrated by a multiplier bootstrap.
#'
#' @param data sample. Its format depends on \code{h0}; see Details.
#' @param h0 family under the null hypothesis. One of \code{"normal"},
#' \code{"mvnormal"}, \code{"restricted_spiked_normal"},
#' \code{"normal_sigma_Id"}, \code{"vmf"}, \code{"vmf_fixed_kappa"},
#' \code{"hvmf"}, \code{"logistic_gaussian"}, \code{"logistic_gaussian_ar1"},
#' \code{"cardioid"}, \code{"small_circle"}, \code{"uniform_beta_mixture"},
#' or \code{"sunspots_joint_time_space"}.
#' @param theta \code{NULL} (default) for a composite null, whose parameters
#' are estimated from \code{data}, or a list with the parameters of a simple
#' null. The entries of \code{theta} depend on \code{h0}; see Details.
#' @param bootstrap \code{"fast"} (default for composite nulls) uses a linear
#' correction for the estimated parameters; \code{"reestimated"} (default and
#' only option for simple nulls) refits the model in each replicate.
#' @param B number of bootstrap replicates. Defaults to \code{1000}.
#' @param statistics \code{"ks"}, \code{"cvm"}, or both (default).
#' @param seed random seed. If given, the user's RNG state is restored on
#' exit. Defaults to \code{NULL}.
#' @param n_cores number of cores. Defaults to \code{1}.
#' @param ... further arguments for the model, described in Details:
#' \code{k} (cardioid order), \code{kappa} (fixed concentration),
#' \code{distance_type} (\code{"chordal"} or \code{"geodesic"}),
#' \code{unknown_param} (parameters estimated under a composite null),
#' \code{null} (overrides \code{theta}, e.g., with a \code{fixed} entry for
#' partial estimation), \code{ks_grid}, \code{alpha}, \code{multipliers},
#' \code{keep}, and \code{control} (numerical controls).
#' @return A list with entries \code{observed}, \code{inference},
#' \code{grid}, \code{diagnostics}, and \code{bootstrap}. The p-values are in
#' \code{$inference$ks$p_value} and \code{$inference$cvm$p_value}.
#' \code{$bootstrap} has the bootstrap requested and the one used: for some
#' models, a fast bootstrap that is invalid at a fitted boundary falls back to
#' re-estimation with a warning.
#' @details
#' Data formats, \code{theta} entries for a simple null, and model-specific
#' arguments:
#' \describe{
#'   \item{\code{"normal"}}{a numeric vector, or a one-column matrix or data
#'   frame. \code{theta = list(mu, sigma)}. Under a composite null,
#'   \code{unknown_param} is \code{"both"} (default), \code{"mu"}, or
#'   \code{"sigma"}; the fixed one goes in \code{null$fixed}.}
#'   \item{\code{"mvnormal"}}{a matrix with observations in rows (an
#'   \eqn{n \times 1} matrix in dimension one). \code{theta = list(mu,
#'   Sigma)}. \code{unknown_param} as for \code{"normal"}.}
#'   \item{\code{"restricted_spiked_normal"}}{a matrix with observations in
#'   rows. Normal with covariance spike along the nonzero center:
#'   \code{theta = list(theta, lambda)}.}
#'   \item{\code{"normal_sigma_Id"}}{a matrix with observations in rows.
#'   Normal with covariance \eqn{\sigma^2 I}: \code{theta = list(mu,
#'   sigma)}.}
#'   \item{\code{"vmf"}}{a matrix of directions in rows. von Mises--Fisher:
#'   \code{theta = list(mu, kappa)}.}
#'   \item{\code{"vmf_fixed_kappa"}}{as \code{"vmf"}, with the concentration
#'   fixed by the required argument \code{kappa}: \code{theta = list(mu)}.}
#'   \item{\code{"hvmf"}}{a matrix with \eqn{q + 1 \geq 3} columns of points
#'   on the upper hyperboloid. Hyperbolic von Mises--Fisher: \code{theta =
#'   list(mu, kappa)}.}
#'   \item{\code{"logistic_gaussian"}}{a matrix of compositions in rows.
#'   Gaussian in isometric log-ratio (ilr) coordinates: \code{theta =
#'   list(mu_ilr, Sigma_ilr)}. \code{unknown_param} as for
#'   \code{"normal"}.}
#'   \item{\code{"logistic_gaussian_ar1"}}{as \code{"logistic_gaussian"},
#'   with AR(1) ilr covariance: \code{theta = list(mu_ilr, rho)}. A
#'   composite null needs at least three components.}
#'   \item{\code{"cardioid"}}{a matrix of directions in rows. Spherical
#'   cardioid of order given by the required argument \code{k}:
#'   \code{theta = list(mu, rho)}.}
#'   \item{\code{"small_circle"}}{a three-column matrix of points on
#'   \eqn{S^2}. \code{theta = list(mu, kappa, nu)}, with \code{nu} in
#'   \eqn{(-1, 1)}.}
#'   \item{\code{"uniform_beta_mixture"}}{a three-column matrix of points on
#'   \eqn{S^2}. Mixture of the uniform and a beta-projection law:
#'   \code{theta = list(mu, weight_uniform, alpha, beta)}.}
#'   \item{\code{"sunspots_joint_time_space"}}{a list with an
#'   \eqn{n \times 3} matrix \code{x} of positions and a vector \code{s} of
#'   times in \eqn{(0, 1)}, or a four-column matrix. Composite null and fast
#'   bootstrap only.}
#' }
#' Directional data are normalized internally.
#' @references
#' Serrano, D., García-Portugués, E., and Van Keilegom, I. (2026)
#' Goodness-of-fit for distributions on metric spaces. \emph{arXiv:2609.38158}.
#' \url{https://arxiv.org/abs/2609.38158}
#' @examples
#' ## Normal
#'
#' # Composite null with the fast bootstrap
#' set.seed(42)
#' x <- rnorm(50)
#' fit <- gof_test(x, h0 = "normal", B = 99, seed = 1)
#' fit$inference$ks$p_value
#' fit$inference$cvm$p_value
#'
#' # Simple null N(0, 1)
#' gof_test(x, h0 = "normal", theta = list(mu = 0, sigma = 1), B = 99,
#'          seed = 1)$inference$ks$p_value
#'
#' ## Multivariate normal
#' X <- matrix(rnorm(100 * 2), ncol = 2)
#' gof_test(X, h0 = "mvnormal", B = 99, seed = 1)$inference$cvm$p_value
#'
#' ## von Mises--Fisher on the sphere
#' X <- rotasym::r_vMF(n = 50, mu = c(0, 0, 1), kappa = 3)
#' gof_test(X, h0 = "vmf", B = 99, seed = 1)$inference$ks$p_value
#' @export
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


#' @title Univariate normal goodness-of-fit test
#'
#' @description Distance-profile test for a univariate normal null with fixed
#' or estimated parameters. Called by \code{\link{gof_test}} for
#' \code{h0 = "normal"}.
#'
#' @param data a numeric vector, or a one-column numeric matrix or data frame.
#' @param null \code{list(type = "simple", theta = list(mu = ..., sigma = ...))}
#' with mean \code{mu} and strictly positive standard deviation \code{sigma},
#' or \code{list(type = "composite")} together with \code{unknown_param}.
#' @param unknown_param \code{"mu"}, \code{"sigma"}, or \code{"both"} under a
#' composite null. Partial estimation takes the other component from
#' \code{null$fixed}. Must be given for a composite null.
#' @return A list as returned by \code{multiplier_bootstrap_gof()}.
#' @details The remaining arguments are as in \code{multiplier_bootstrap_gof()}.
#' @noRd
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


#' @title Multivariate normal goodness-of-fit test
#'
#' @description Multivariate normal null with a general covariance matrix.
#' Called by \code{\link{gof_test}} for \code{h0 = "mvnormal"}.
#'
#' @param data a numeric matrix with observations in rows. A dimension-one
#' sample must be an \eqn{n \times 1} matrix; a vector is one observation.
#' @param null \code{list(type = "simple", theta = list(mu = ..., Sigma = ...))}
#' with mean vector \code{mu} and positive semidefinite covariance
#' \code{Sigma}, or \code{list(type = "composite")}.
#' @param unknown_param \code{"mu"}, \code{"sigma"} (the covariance matrix), or
#' \code{"both"}. Partial estimation takes the other component from
#' \code{null$fixed$Sigma} or \code{null$fixed$mu}.
#' @return A list as returned by \code{multiplier_bootstrap_gof()}.
#' @details The remaining arguments are as in \code{multiplier_bootstrap_gof()}.
#' @noRd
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


#' @title von Mises--Fisher goodness-of-fit test
#'
#' @description von Mises--Fisher null on the sphere. Called by
#' \code{\link{gof_test}} for \code{h0 = "vmf"}.
#'
#' @param data a numeric matrix of directions in rows, with at least two
#' columns. Nonzero rows are normalized internally.
#' @param null \code{list(type = "simple", theta = list(mu = ..., kappa = ...))}
#' with direction \code{mu} and nonnegative concentration \code{kappa}, or
#' \code{list(type = "composite")} to estimate both.
#' @param distance_type \code{"chordal"} or \code{"geodesic"} distance.
#' @param unknown_param only \code{"xi"}: estimate the full natural parameter.
#' @return A list as returned by \code{multiplier_bootstrap_gof()}.
#' @details The remaining arguments are as in \code{multiplier_bootstrap_gof()}.
#' @noRd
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


#' @title Hyperbolic von Mises--Fisher goodness-of-fit test
#'
#' @description Hyperbolic von Mises--Fisher null on the upper hyperboloid.
#' Called by \code{\link{gof_test}} for \code{h0 = "hvmf"}.
#'
#' @param data a numeric matrix with \eqn{q + 1} columns, \eqn{q \geq 2},
#' whose rows are points on the upper hyperboloid: positive first coordinate
#' and Minkowski squared norm \eqn{-1}.
#' @param null \code{list(type = "simple", theta = list(mu = ..., kappa = ...))}
#' with location \code{mu} on the upper hyperboloid and strictly positive
#' concentration \code{kappa}, or \code{list(type = "composite")}.
#' @param unknown_param only \code{"both"}: estimate location and
#' concentration.
#' @return A list as returned by \code{multiplier_bootstrap_gof()}.
#' @details The remaining arguments are as in \code{multiplier_bootstrap_gof()}.
#' @noRd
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


#' @title Logistic Gaussian goodness-of-fit test
#'
#' @description Gaussian null in isometric log-ratio (ilr) coordinates of
#' compositions. Called by \code{\link{gof_test}} for
#' \code{h0 = "logistic_gaussian"}.
#'
#' @param data a numeric matrix of positive compositions in rows, with at
#' least two components and row sums equal to one up to numerical tolerance.
#' @param null \code{list(type = "simple", theta = list(mu_ilr = ...,
#' Sigma_ilr = ...))} with ilr mean \code{mu_ilr} and positive semidefinite
#' ilr covariance \code{Sigma_ilr}, or \code{list(type = "composite")}.
#' @param unknown_param \code{"mu"}, \code{"sigma"}, or \code{"both"}. Partial
#' estimation takes the other component from \code{null$fixed$Sigma_ilr} or
#' \code{null$fixed$mu_ilr}.
#' @return A list as returned by \code{multiplier_bootstrap_gof()}.
#' @details The remaining arguments are as in \code{multiplier_bootstrap_gof()}.
#' @noRd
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


#' @title Uniform--beta mixture goodness-of-fit test
#'
#' @description Mixture of the uniform distribution on \eqn{S^2} and a
#' rotationally symmetric law with beta projection. Called by
#' \code{\link{gof_test}} for \code{h0 = "uniform_beta_mixture"}.
#'
#' @param data a numeric matrix with three columns of points on \eqn{S^2}.
#' Nonzero rows are normalized internally.
#' @param null \code{list(type = "simple", theta = list(mu = ...,
#' weight_uniform = ..., alpha = ..., beta = ...))} with axis \code{mu},
#' uniform weight \code{weight_uniform} in \eqn{(0, 1)}, and strictly positive
#' beta shapes \code{alpha} and \code{beta}, or
#' \code{list(type = "composite")}.
#' @param distance_type \code{"chordal"} or \code{"geodesic"} distance.
#' @return A list as returned by \code{multiplier_bootstrap_gof()}.
#' @details The remaining arguments are as in \code{multiplier_bootstrap_gof()}.
#' @noRd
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


#' @title Spherical cardioid goodness-of-fit test
#'
#' @description Spherical cardioid null of fixed order \code{k}. Called by
#' \code{\link{gof_test}} for \code{h0 = "cardioid"}.
#'
#' @param data a numeric matrix of directions in rows, with at least two
#' columns. Nonzero rows are normalized internally.
#' @param null \code{list(type = "simple", theta = list(mu = ..., rho = ...))},
#' or \code{list(type = "composite")} to estimate \code{mu} and \code{rho}.
#' A redundant \code{theta$k} must agree with \code{k}.
#' @param k cardioid order, a positive integer. \code{rho} lies in
#' \eqn{[-1, 1]} for even orders and in \eqn{[0, 1]} for odd orders.
#' @param distance_type \code{"chordal"} or \code{"geodesic"} distance.
#' @param unknown_param only \code{"both"}: estimate direction and \code{rho}.
#' @return A list as returned by \code{multiplier_bootstrap_gof()}.
#' @details The remaining arguments are as in \code{multiplier_bootstrap_gof()}.
#' @noRd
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


#' @title Small-circle goodness-of-fit test
#'
#' @description Small-circle null on \eqn{S^2}. Called by
#' \code{\link{gof_test}} for \code{h0 = "small_circle"}.
#'
#' @param data a numeric matrix with three columns of points on \eqn{S^2}.
#' Nonzero rows are normalized internally.
#' @param null \code{list(type = "simple", theta = list(mu = ..., kappa = ...,
#' nu = ...))} with axis \code{mu}, nonnegative concentration \code{kappa},
#' and circle location \code{nu} in \eqn{(-1, 1)}, or
#' \code{list(type = "composite")}.
#' @param distance_type \code{"chordal"} or \code{"geodesic"} distance.
#' @return A list as returned by \code{multiplier_bootstrap_gof()}.
#' @details The remaining arguments are as in \code{multiplier_bootstrap_gof()}.
#' @noRd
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


#' @title Normal goodness-of-fit test with isotropic covariance
#'
#' @description Multivariate normal null with covariance \eqn{\sigma^2 I}.
#' Called by \code{\link{gof_test}} for \code{h0 = "normal_sigma_Id"}.
#'
#' @param data a numeric matrix with observations in rows.
#' @param null \code{list(type = "simple", theta = list(mu = ..., sigma = ...))}
#' with mean vector \code{mu} and strictly positive scalar \code{sigma}, or
#' \code{list(type = "composite")} to estimate both.
#' @return A list as returned by \code{multiplier_bootstrap_gof()}.
#' @details The remaining arguments are as in \code{multiplier_bootstrap_gof()}.
#' @noRd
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


#' @title Restricted spiked normal goodness-of-fit test
#'
#' @description Multivariate normal null whose covariance spike is constrained
#' to the direction of the nonzero center. Called by \code{\link{gof_test}}
#' for \code{h0 = "restricted_spiked_normal"}.
#'
#' @param data a numeric matrix with observations in rows.
#' @param null \code{list(type = "simple", theta = list(theta = ...,
#' lambda = ...))} with nonzero center \code{theta} (also accepted as
#' \code{mu}) and strictly positive spike \code{lambda}, or
#' \code{list(type = "composite")} to estimate both.
#' @return A list as returned by \code{multiplier_bootstrap_gof()}.
#' @details The remaining arguments are as in \code{multiplier_bootstrap_gof()}.
#' @noRd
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


#' @title Logistic Gaussian goodness-of-fit test with AR(1) covariance
#'
#' @description Logistic Gaussian null with AR(1) covariance in ilr
#' coordinates. Called by \code{\link{gof_test}} for
#' \code{h0 = "logistic_gaussian_ar1"}.
#'
#' @param data a numeric matrix of positive compositions in rows, with at
#' least two components and row sums equal to one up to numerical tolerance.
#' @param null \code{list(type = "simple", theta = list(mu_ilr = ...,
#' rho = ...))} with ilr mean \code{mu_ilr} and correlation \code{rho} in
#' \eqn{(-1, 1)}, or \code{list(type = "composite")}, which needs at least
#' three components.
#' @return A list as returned by \code{multiplier_bootstrap_gof()}.
#' @details The remaining arguments are as in \code{multiplier_bootstrap_gof()}.
#' @noRd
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


#' @title Joint time and location goodness-of-fit test for sunspots
#'
#' @description Joint model with a two-component beta mixture for time and a
#' time-varying symmetric small-circle mixture for location, with a common
#' linear time regression for both hemispheres. Called by
#' \code{\link{gof_test}} for \code{h0 = "sunspots_joint_time_space"}.
#'
#' @param data a list with \code{x}, an \eqn{n \times 3} matrix of positions
#' on \eqn{S^2}, and \code{s}, \eqn{n} times in \eqn{(0, 1)}; or a
#' four-column matrix with positions followed by times.
#' @param null only \code{list(type = "composite")}.
#' @return A list as returned by \code{multiplier_bootstrap_gof()}.
#' @details Only the fast multiplier bootstrap is available. The remaining
#' arguments are as in \code{multiplier_bootstrap_gof()}.
#' @noRd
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


#' @title von Mises--Fisher goodness-of-fit test with fixed concentration
#'
#' @description von Mises--Fisher null with concentration held at
#' \code{kappa}. Called by \code{\link{gof_test}} for
#' \code{h0 = "vmf_fixed_kappa"}.
#'
#' @param data a numeric matrix of directions in rows, with at least two
#' columns. Nonzero rows are normalized internally.
#' @param kappa fixed concentration, a strictly positive scalar.
#' @param null \code{list(type = "simple", theta = list(mu = ...))} or
#' \code{list(type = "composite")} to estimate the direction. A redundant
#' \code{theta$kappa} must agree with \code{kappa}.
#' @param distance_type \code{"chordal"} or \code{"geodesic"} distance.
#' @return A list as returned by \code{multiplier_bootstrap_gof()}.
#' @details The remaining arguments are as in \code{multiplier_bootstrap_gof()}.
#' @noRd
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
