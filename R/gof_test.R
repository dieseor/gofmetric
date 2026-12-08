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
    stop("Supply `", keys[[duplicate]], "` at most once in ", label, ".",
         call. = FALSE)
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
    logistic_gaussian = list(mu = c("mu_ilr", "mu"),
                             sigma = c("Sigma_ilr", "Sigma"))
  )
  if (is.null(parameters)) {
    stop(
      "`null$fixed` is not supported for `h0 = \"", h0, "\"`.", call. = FALSE)
  }
  check_gof_argument_names(fixed, unlist(parameters, use.names = FALSE),
                           "`null$fixed` fields")
  supplied <- names(fixed)[!vapply(fixed, is.null, logical(1L))]
  fixed_mean <- any(supplied %in% parameters$mu)
  fixed_dispersion <- any(supplied %in% parameters$sigma)
  if (fixed_mean && fixed_dispersion) {
    stop("To fix both the mean and dispersion, specify a simple null with ",
         "`theta` or `null$theta`.", call. = FALSE)
  }
  if (length(supplied) == 2L) {
    canonical <- if (fixed_dispersion) function(x) unname(as.matrix(x)) else
      as.numeric
    values <- lapply(fixed[supplied], canonical)
    if (!isTRUE(all.equal(values[[1L]], values[[2L]], tolerance = 0))) {
      stop("`null$fixed$", supplied[[1L]], "` and `null$fixed$", supplied[[2L]],
           "` must agree.", call. = FALSE)
    }
  }
  if (fixed_mean) "sigma" else if (fixed_dispersion) "mu" else NULL
}

#' @title Goodness-of-fit tests on metric spaces
#'
#' @description Kolmogorov--Smirnov (KS) and Cramér--von Mises (CvM)
#' goodness-of-fit tests comparing empirical and null distance profiles, with
#' multiplier bootstrap calibration (Serrano et al., 2026).
#'
#' @param data sample, usually a numeric matrix with one observation per row.
#' See \sQuote{Models} for family-specific formats.
#' @param h0 character string specifying the null family. See \sQuote{Models}.
#' @param theta parameters for a simple null, usually a named list. Defaults to
#' \code{NULL} for a composite null or when supplying \code{null} through
#' \code{...}.
#' @param bootstrap character string specifying the bootstrap method. Defaults
#' to \code{"fast"} for a composite null and \code{"reestimated"} for a simple
#' null, also when set to \code{NULL}.
#' @param B number of bootstrap replicates, a positive integer. Defaults to
#' \code{1000}.
#' @param statistics character vector containing \code{"ks"}, \code{"cvm"}, or
#' both (default).
#' @param seed integer random seed, or \code{NULL} (default). If supplied, the
#' RNG state is restored on exit.
#' @param n_cores number of bootstrap workers, a positive integer. Defaults to
#' \code{1} (serial). At most \code{B} workers and one worker per bootstrap
#' block are used.
#' @param ... named model arguments and options. See \sQuote{Models} and
#' \sQuote{Advanced options}.
#' @return An object of class \code{gofmetric_test}. Printing it summarizes the
#' model, null hypothesis, sample size, bootstrap and tests. The five components
#' are described below.
#' \describe{
#'   \item{\code{observed}}{list with fixed or fitted parameters
#'   (\code{theta_hat}). When retained, the \code{ks} and/or \code{cvm}
#'   entries contain \code{empirical_profile} and \code{theoretical_profile}
#'   for the requested tests.}
#'   \item{\code{bootstrap}}{list with entries:
#'   \describe{
#'     \item{\code{statistics}}{numeric vector of length \code{B} per
#'     requested test, in a named list, or \code{NULL} if discarded.}
#'     \item{\code{theta_star}}{list of length \code{B} in replicate order
#'     if \code{keep$bootstrap_thetas} is \code{TRUE} and a composite
#'     null was re-estimated, including after a fallback. Otherwise
#'     \code{NULL}.}
#'     \item{\code{multiplier}, \code{B}}{multiplier name, mean and standard
#'     deviation in a list, and the number of replicates, respectively.}
#'     \item{\code{requested}, \code{used}}{requested and effective bootstrap
#'     methods, as character strings.}
#'     \item{\code{fallback}, \code{fallback_reason}}{logical flag indicating
#'     a switch from fast to re-estimated bootstrap, and the reason as a
#'     character string (\code{NA} if there was no switch).}
#'   }}
#'   \item{\code{inference}}{list with a \code{ks} or \code{cvm} entry for each
#'   requested test:
#'   \describe{
#'     \item{\code{observed}}{observed statistic.}
#'     \item{\code{critical_value}}{bootstrap \eqn{1-\alpha} quantile,
#'     computed with \code{quantile(type = 8)}.}
#'     \item{\code{p_value}}{Monte Carlo p-value
#'     \eqn{(1 + \sum_{b=1}^B \mathbf{1}\{T_b^* \ge T_{\mathrm{obs}}\}) /
#'     (B+1)}, where \eqn{T_{\mathrm{obs}}} is the observed statistic and
#'     \eqn{T_b^*} is its bootstrap replicate for \eqn{b = 1,\ldots,B}.}
#'     \item{\code{reject}}{logical flag, \code{TRUE} if
#'     \code{p_value <= alpha}.}
#'   }}
#'   \item{\code{grid}}{KS grid specification, or \code{NULL} if KS was
#'   not requested.}
#'   \item{\code{diagnostics}}{records the sample size (\code{n}), significance
#'   level (\code{alpha}), null type (\code{null_type}), model identifier
#'   (\code{spec_name}). Fast tests can also report
#'   the replicate backend (\code{fast_multiplier_backend_effective}),
#'   derivative method (\code{derivative_method_effective}), information
#'   matrix method (\code{vhat_method}) and reciprocal condition number
#'   (\code{Vhat_rcond}). The score Monte Carlo settings are
#'   \code{derivative_mc_size} and \code{derivative_mc_seed} (if supplied).
#'   \code{fast_multiplier_cache_corrections_effective} indicates whether
#'   sample-based corrections were cached. \code{bootstrap_fit_warnings}
#'   gives the indices and messages of refits that warned.
#'   Inapplicable or unavailable fields are omitted. An applicable logical
#'   flag keeps \code{FALSE} when the operation did not occur.}
#' }
#' @details For a simple null, \code{"reestimated"} keeps the specified
#' parameters fixed throughout the bootstrap. The fast bootstrap is available
#' only for composite nulls. It uses a linear correction for parameter
#' estimation, whereas \code{"reestimated"} refits the free parameters using the
#' multiplier weights in each replicate.
#'
#' See Serrano et al. (2026) for formal definitions of the statistics and the
#' theory underlying their calibration.
#'
#' With the default tolerances, the fast method falls back to re-estimation if
#' the absolute fitted value of \code{rho} is at most \code{1e-8} for a cardioid
#' or if either fitted beta shape is at most one for a uniform--beta mixture.
#' The function warns and records the method used and the reason in
#' \code{bootstrap}.
#'
#' To compute KS and CvM together with the fast bootstrap, use the sample-based
#' KS grid. For both tests with a fixed KS grid, use
#' \code{bootstrap = "reestimated"} where available.
#' @section Models:
#' Write \eqn{n} for the sample size and \eqn{p} for the number of coordinates.
#' Euclidean data must be finite. Spherical data must have a common positive
#' radius about the origin. Hyperbolic data must be on the upper sheet with a
#' common negative squared Minkowski norm. Both are rescaled to their unit
#' spaces. Compositions must be strictly positive with a common row sum and are
#' rescaled to sum to one. Equalities are understood up to numerical tolerance.
#' Parameters for a simple null must match the data dimension and are specified
#' on the canonical space.
#'
#' \describe{
#'   \item{\code{"normal"}}{Univariate normal. Data are a numeric vector or
#'   a one-column matrix or data frame. Parameters are
#'   \code{list(mu = ..., sigma = ...)}, with positive standard deviation
#'   \code{sigma}.}
#'   \item{\code{"mvnormal"}}{Multivariate normal. Data are a matrix of
#'   dimension \code{c(n, p)}, including when \code{p = 1}. Parameters are
#'   \code{list(mu = ..., Sigma = ...)}, with a mean vector of length
#'   \code{p} and a positive semidefinite covariance matrix of dimension
#'   \code{c(p, p)}.}
#'   \item{\code{"restricted_spiked_normal"}}{Normal with covariance
#'   \eqn{I + \lambda uu^\top}, where \eqn{u} is the unit vector in the
#'   direction of the mean. Data are a matrix of dimension \code{c(n, p)}.
#'   Parameters are \code{list(theta = ..., lambda = ...)}, with a nonzero mean
#'   vector and \eqn{\lambda > 0}. The mean can also be named \code{mu}.}
#'   \item{\code{"normal_sigma_Id"}}{Normal with covariance \eqn{\sigma^2 I}.
#'   Data are a matrix of dimension \code{c(n, p)}. Parameters are
#'   \code{list(mu = ..., sigma = ...)}, with a mean vector and a positive
#'   scalar \code{sigma}.}
#'   \item{\code{"vmf"}}{von Mises--Fisher on the \eqn{(p-1)}-sphere
#'   with \code{p >= 2}. Data are an \eqn{n \times p} matrix.
#'   Use \code{list(mu = ..., kappa = ...)} with nonzero direction and
#'   nonnegative concentration, or supply the natural parameter
#'   \eqn{\kappa\mu} as a numeric vector or \code{list(xi = ...)}.}
#'   \item{\code{"vmf_fixed_kappa"}}{von Mises--Fisher with fixed positive
#'   \code{kappa} supplied through \code{...}. Data are as for \code{"vmf"}.
#'   Use \code{list(mu = ...)} for a simple null. Any \code{kappa} in
#'   \code{theta} must agree with the argument.}
#'   \item{\code{"hvmf"}}{Hyperbolic von Mises--Fisher. Data are an
#'   \eqn{n \times p} matrix with \code{p >= 3} and positive first coordinate.
#'   Use \code{list(mu = ..., kappa = ...)} with \code{mu} on the unit upper
#'   hyperboloid and positive \code{kappa}.}
#'   \item{\code{"logistic_gaussian"}}{Gaussian in isometric log-ratio (ilr)
#'   coordinates. Data are an \eqn{n \times D} matrix with \code{D >= 2}. Use
#'   \code{list(mu_ilr = ..., Sigma_ilr = ...)} with a positive semidefinite
#'   covariance matrix of dimension \code{c(D - 1, D - 1)} in the ilr basis
#'   below.}
#'   \item{\code{"logistic_gaussian_ar1"}}{Gaussian in ilr coordinates with
#'   AR(1) covariance and unit marginal variances, in the same ilr basis as
#'   \code{"logistic_gaussian"}. Specify \code{list(mu_ilr = ..., rho = ...)}
#'   with \eqn{-1 < \rho < 1}. A composite null requires \code{D >= 3}.}
#'   \item{\code{"cardioid"}}{Spherical cardioid. Data are a matrix of
#'   dimension \code{c(n, p)} with \code{p >= 2}. Pass the positive integer
#'   order \code{k} through \code{...}. Use \code{list(mu = ..., rho = ...)}
#'   with a nonzero direction and \code{rho} in \eqn{[-1,1]} for even orders or
#'   \eqn{[0,1]} for odd orders. If \code{theta} also contains \code{k}, it must
#'   agree with the argument. The fast linear correction is available for three
#'   coordinates and orders 1 through 4. Use \code{"reestimated"} outside this
#'   range.}
#'   \item{\code{"small_circle"}}{Small-circle distribution on the
#'   two-dimensional sphere. Data are a matrix of dimension \code{c(n, 3)}.
#'   Parameters are \code{list(mu = ..., kappa = ..., nu = ...)} with a nonzero
#'   axis, nonnegative concentration, and circle location \code{nu} in
#'   \eqn{(-1,1)}. A negative \code{nu} is represented by reversing the axis
#'   and changing the sign of \code{nu}.}
#'   \item{\code{"uniform_beta_mixture"}}{Mixture of a uniform distribution on
#'   the two-dimensional sphere and a beta projection law. Data are a matrix of
#'   dimension \code{c(n, 3)}. Parameters are
#'   \code{list(mu = ..., weight_uniform = ..., alpha = ..., beta = ...)}
#'   with a nonzero axis, a uniform weight in \eqn{(0,1)}, and positive beta
#'   shapes. Here \code{theta$alpha} is a shape parameter.}
#'   \item{\code{"spherical_time_mixture"}}{Joint model with a two-component
#'   beta mixture for time and a conditional symmetric small-circle mixture for
#'   position on the two-dimensional sphere, with a shared time regression.
#'   The metric averages geodesic distance divided by \eqn{\pi} and absolute
#'   time difference. Use \code{list(x = ..., s = ...)} with an
#'   \eqn{n \times 3} matrix of positions and \eqn{n} times in \eqn{(0,1)}, or
#'   a matrix with time in the fourth column. The common-radius condition
#'   applies to positions. Only composite nulls with the fast bootstrap are
#'   supported.}
#' }
#'
#' For both compositional families, the \eqn{j}th ilr coordinate of a
#' \eqn{D}-component composition \eqn{x} is
#' \deqn{\frac{\sum_{i=1}^j \log x_i - j \log x_{j+1}}{\sqrt{j(j+1)}},
#' \qquad j = 1,\ldots,D-1.}
#' @section Advanced options:
#' Supply these options through \code{...} using complete, unique names
#' accepted by the selected model. Unnamed, duplicated and unknown arguments
#' are rejected.
#'
#' \describe{
#'   \item{\code{null}}{Use \code{theta} or
#'   \code{list(type = "simple", theta = ...)} for a simple null. For composite
#'   normal, multivariate normal and logistic Gaussian nulls, use
#'   \code{list(type = "composite", fixed = ...)} to fix either the mean
#'   (\code{mu} or \code{mu_ilr}) or dispersion (\code{sigma}, \code{Sigma} or
#'   \code{Sigma_ilr}, as appropriate). The other parameter is fitted. Logistic
#'   Gaussian also accepts \code{mu} and \code{Sigma} for the ilr parameters.
#'   Duplicate names for the same parameter must agree.}
#'   \item{\code{alpha}}{nominal significance level in \eqn{(0,1)}, defaulting
#'   to 0.05. The level is applied separately to each requested test.}
#'   \item{\code{multipliers}}{defaults to \code{NULL}, for mean-one
#'   exponential weights. A custom list supplies \code{generator(n)}
#'   returning \eqn{n} finite nonnegative weights, positive finite
#'   \code{mean} and \code{sd}, and optionally \code{name}. An all-zero
#'   draw is kept as a zero weighted measure and uses \code{theta_hat}
#'   when a composite null would otherwise be refitted.}
#'   \item{\code{ks_grid}}{KS centers and radii. By default (\code{NULL} or
#'   \code{list(mode = "sample_points_unique_distances")}), use sample centers
#'   and their distinct observed distances. For a fixed grid, supply
#'   \code{list(omega_grid = ..., t_grid = ...)} (optionally
#'   \code{mode = "fixed"}). Use one center per row, or a numeric vector for
#'   the univariate normal. Centers must satisfy the geometry and dimensions of
#'   the data. Use the original observation scale or unit scale for the entire
#'   grid, up to numerical tolerance. In the product space this applies to
#'   positions, and center times must be in \eqn{(0,1)}. Supply a nonempty
#'   numeric vector of nonnegative radii without missing values, in the units
#'   of the canonical metric.}
#'   \item{\code{keep}}{named logical flags for retaining
#'   \code{observed_profiles} (empirical and null, default \code{FALSE}),
#'   \code{bootstrap_statistics} (default \code{TRUE}) and
#'   \code{bootstrap_thetas} (effective composite re-estimation only,
#'   default \code{FALSE}). Omitted flags take their defaults.
#'   Retention has no effect on inference or the RNG state.}
#'   \item{\code{distance_type}}{character string specifying the metric. For
#'   \code{"vmf"}, \code{"vmf_fixed_kappa"}, \code{"cardioid"},
#'   \code{"small_circle"} and \code{"uniform_beta_mixture"}, choose
#'   \code{"chordal"} (the default) or \code{"geodesic"}.}
#'   \item{\code{control}}{named list of applicable numerical and execution
#'   options (default \code{NULL}). Rescue options apply if the corresponding
#'   rescue is used. See \sQuote{Control options}.}
#' }
#'
#' The package uses numerical integration for vMF and HvMF profiles, and
#' Legendre expansions for Small Circle and uniform--beta profiles.
#' @section Control options:
#' \describe{
#'   \item{\code{progress_bar}, \code{bootstrap_chunk_size}}{
#'   \code{progress_bar} shows bootstrap progress (default \code{FALSE}).
#'   \code{bootstrap_chunk_size} is a positive integer giving replicates
#'   per block (default chosen by the bootstrap method).}
#'   \item{\code{observed_profile_n_cores},
#'   \code{fast_multiplier_cache_corrections}}{
#'   \code{observed_profile_n_cores} is a positive integer (default one)
#'   for fast sample-based observed profiles. For the fast correction
#'   cache, \code{"auto"} follows the route default, and \code{TRUE}
#'   or \code{FALSE} requests or disables caching where possible.}
#'   \item{\code{derivative_method}, \code{derivative_mc_size},
#'   \code{derivative_mc_seed}, \code{derivative_grid_size}}{
#'   In the fast bootstrap, \code{derivative_method} accepts \code{"auto"}
#'   (default), \code{"score_mc"} or \code{"quadrature"} for MVN,
#'   logistic Gaussian, free vMF and HvMF. The default is quadrature for
#'   vMF and HvMF and score Monte Carlo for MVN and logistic Gaussian.
#'   Fixed-concentration vMF uses quadrature.
#'   For score Monte Carlo, \code{derivative_mc_size} is a positive integer.
#'   It defaults to 10,000 for MVN, both logistic Gaussian families and the
#'   isotropic normal, and 1,000 elsewhere. The integer
#'   \code{derivative_mc_seed} defaults to \code{NULL} (bootstrap RNG stream).
#'   For directional quadrature, \code{derivative_grid_size} defaults to
#'   4097, with an odd minimum of 17 for vMF (33 with fixed concentration)
#'   and a minimum of 3 for HvMF.}
#'   \item{\code{profile_method}, \code{gaussian_quadrature_abs_tol}}{
#'   For simple or re-estimated MVN and logistic Gaussian tests, use
#'   \code{"auto"} (default), \code{"standard"} or
#'   \code{"gaussian_quadrature"}. In fast tests, \code{derivative_method}
#'   selects the matching preparation. \code{gaussian_quadrature_abs_tol} is
#'   positive and defaults to \code{1e-5} for Gaussian quadrature with at least
#'   two Gaussian coordinates.}
#'   \item{\code{profile_l_max}, \code{profile_quad_n}, \code{time_quad_n}}{
#'   Legendre degree and quadrature order default to 200 and 400 for
#'   Small Circle, 150 and 1000 for uniform--beta, and 100 and 400 for the
#'   spatial part of the spherical time mixture. The degree is nonnegative
#'   and the order is positive, both integers.
#'   The spherical time mixture uses \code{time_quad_n = 64L} temporal nodes
#'   by default, with a minimum of two.}
#'   \item{\code{covariance_tol}, \code{hvmf_tol}}{
#'   Positive finite tolerances. \code{covariance_tol} defaults to
#'   \code{1e-10} for admissibility and rank in eligible Gaussian profiles.
#'   Gaussian quadrature uses the full spectrum subject to a relative
#'   eigenvalue floor. \code{hvmf_tol} defaults to
#'   \code{1e-10} for HvMF validation and fitting. Distance evaluation
#'   also requires the canonical hyperboloid check.}
#'   \item{\code{theta_start}, \code{optim_control}}{
#'   Optional starting parameters and optimizer settings for a composite
#'   cardioid, Small Circle, uniform--beta or spherical time mixture (spatial
#'   fit). \code{theta_start} applies to the observed fit. Set
#'   \code{optim_control$observed} or \code{optim_control$refit} to lists
#'   of \code{optim} options. Available refits can be configured separately
#'   and accept \code{theta_start} for cardioid and Small Circle.
#'   Uniform--beta refits start from the observed estimate with
#'   \code{maxit = 80L} and \code{reltol = 1e-6} by default.
#'   \code{maxit} is a nonnegative integer. Cardioid uses L-BFGS-B
#'   (\code{factr}, \code{pgtol}). The other fits use BFGS
#'   (\code{reltol}, \code{abstol}).}
#'   \item{\code{quadform_control}}{
#'   Monte Carlo rescue options for Gaussian quadratic-form profiles.
#'   They apply if rescue is needed and are unavailable for the isotropic
#'   normal and one-coordinate Gaussian profiles. \code{mc_abs_error}
#'   (default \code{1e-4}) is the positive target interval half-width.
#'   \code{mc_batch_size} (default \code{1000000L}) is the positive integer
#'   number of draws per batch.}
#' }
#' @author Diego Serrano
#' @references
#' Serrano, D., García-Portugués, E., and Van Keilegom, I. (2026).
#' Goodness-of-fit for distributions on metric spaces.
#' \emph{arXiv:2609.38158}. \doi{10.48550/arXiv.2609.38158}
#' @examples
#' # Composite normal null
#' set.seed(42)
#' x <- rnorm(40)
#' fit <- gof_test(x, h0 = "normal", B = 39, seed = 1)
#' print(fit)
#' fit$inference$ks$p_value
#'
#' # Normal simple null
#' gof_test(data = x, h0 = "normal", theta = list(mu = 0, sigma = 1),
#'          statistics = "ks", B = 39, seed = 1)$inference$ks$p_value
#'
#' # Normal composite null with fixed standard deviation
#' gof_test(data = x, h0 = "normal",
#'          null = list(type = "composite", fixed = list(sigma = 1)),
#'          statistics = "ks", B = 39, seed = 1)$inference$ks$p_value
#'
#' # von Mises--Fisher composite null
#' set.seed(42)
#' directions <- rotasym::r_vMF(n = 30, mu = c(0, 0, 1), kappa = 3)
#' gof_test(data = directions, h0 = "vmf", statistics = "cvm",
#'          B = 39, seed = 1)$inference$cvm$p_value
#'
#' # Test data from a bimodal normal mixture
#' set.seed(42)
#' component_means <- sample(c(-3, 3), size = 40, replace = TRUE)
#' x_alt <- rnorm(40, mean = component_means, sd = 0.35)
#' fit_alt <- gof_test(x_alt, h0 = "normal", B = 39, statistics = "ks",
#'                     seed = 1)
#' fit_alt$inference$ks[c("p_value", "reject")]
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
  # Check h0
  families <- gof_test_families()
  if (missing(h0) || length(h0) != 1L || !h0 %in% families) {
    stop("`h0` must be one of: ", paste(sort(families), collapse = ", "), ".",
         call. = FALSE)
  }
  h0 <- as.character(h0)
  # Arguments in ... depend on the model
  extra <- list(...)
  if ("unknown_param" %in% names(extra)) {
    stop("Unknown name `unknown_param` in `...` arguments. ",
         "For a partially specified composite null, supply the known ",
         "parameter in `null$fixed`.", call. = FALSE)
  }
  spherical <- c("vmf", "vmf_fixed_kappa", "cardioid", "small_circle",
                 "uniform_beta_mixture")
  advanced <- c("null", "ks_grid", "alpha", "multipliers", "keep", "control",
                if (h0 %in% spherical) "distance_type",
                if (h0 == "cardioid") "k", if (h0 == "vmf_fixed_kappa") "kappa")
  check_gof_argument_names(extra, advanced, "`...` arguments")
  # Check the names in control
  control <- extra[["control"]]
  if (!is.null(control)) {
    if (!is.list(control) || is.data.frame(control)) {
      stop("`control` must be a named list.", call. = FALSE)
    }
    selectors <- intersect(names(control), c(
      "quadform_method", "mvnormal_quadform_method",
      "logistic_gaussian_quadform_method"))
    if (length(selectors)) {
      stop("Unknown name `", selectors[[1L]], "` in `control` options. ",
           "Quadratic-form profiles use automatic algorithm selection.",
           call. = FALSE)
    }
    check_gof_argument_names(control, gof_test_control_names(),
                             "`control` options")
  }
  ## Null hypothesis
  # Simple null if theta is given, composite otherwise
  null <- extra[["null"]]
  extra$null <- NULL
  if (!is.null(null) && !is.null(theta)) {
    stop("Supply either `theta` or `null` to specify the null hypothesis.",
         call. = FALSE)
  }
  if (is.null(null)) {
    null <- if (is.null(theta)) list(type = "composite") else list(
      type = "simple", theta = theta)
  }
  if (is.list(null)) {
    if (h0 == "cardioid" && "theta_start" %in% names(null)) {
      stop("Unknown name `theta_start` in `null` fields. ",
           "Use `control$theta_start` for the observed fit.", call. = FALSE)
    }
    fields <- c("type", "theta", "fixed", if (h0 == "vmf_fixed_kappa") "kappa")
    check_gof_argument_names(null, fields, "`null` fields")
    if (h0 == "vmf_fixed_kappa" && is.null(null[["type"]])) {
      null$type <- "composite"
    }
  }
  null <- validate_null_object(null)
  if (h0 == "vmf_fixed_kappa" && is.null(extra[["kappa"]])) {
    stop('Supply `kappa` through `...` for `h0 = "vmf_fixed_kappa"`.',
         call. = FALSE)
  }
  simple_null <- identical(null$type, "simple")
  if (simple_null && h0 == "spherical_time_mixture") {
    stop("The spherical time mixture test requires a composite null.",
         call. = FALSE)
  }
  if (!simple_null && !is.null(null[["theta"]])) {
    stop("`null$theta` requires a simple null.", call. = FALSE)
  }
  # Parameters to estimate under a partially specified composite null
  unknown_param <- infer_gof_unknown_param(null[["fixed"]], h0, simple_null)
  if (!simple_null && h0 == "normal") unknown_param <- unknown_param %||% "both"

  ## Bootstrap and statistics
  # A simple null has nothing to estimate, so there is no fast bootstrap
  if (simple_null && (missing(bootstrap) || is.null(bootstrap))) {
    bootstrap <- "reestimated"
  }
  bootstrap <- match.arg(bootstrap)
  if (simple_null && bootstrap == "fast") {
    stop("The fast bootstrap is only implemented for composite nulls; a ",
         "simple null uses the standard multiplier bootstrap (bootstrap = ",
         "\"reestimated\").", call. = FALSE)
  }
  # Statistics and KS grid
  statistics <- normalize_requested_statistics(statistics)
  ks_grid <- extra[["ks_grid"]]
  if (!"ks" %in% statistics && !is.null(ks_grid)) {
    stop("`ks_grid` requires the KS statistic.", call. = FALSE)
  }
  if (is.list(ks_grid) && !is.data.frame(ks_grid)) {
    check_gof_argument_names(ks_grid, c("mode", "omega_grid", "t_grid"),
                             "`ks_grid` fields")
    if (is_sample_unique_distance_ks_grid(ks_grid) &&
        (!is.null(ks_grid[["omega_grid"]]) || !is.null(ks_grid[["t_grid"]]))) {
      stop('`ks_grid$mode = "sample_points_unique_distances"` does not use `omega_grid` or `t_grid`.',
           call. = FALSE)
    }
  }
  if (h0 == "spherical_time_mixture" && bootstrap != "fast") {
    stop("The spherical time mixture model supports only bootstrap = 'fast'.",
         call. = FALSE)
  }
  # Defaults of control for this model, null and bootstrap
  extra$control <- resolve_gof_control(control, h0, null, bootstrap, statistics,
                                       ks_grid, data)

  # Outputs to keep
  keep_defaults <- list(observed_profiles = FALSE, bootstrap_statistics = TRUE,
                        bootstrap_thetas = FALSE)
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
  # The observed process is not returned, only the profiles if asked
  keep_defaults$observed_process <- FALSE
  # Derivative of the distance profile, by model
  control <- extra$control
  method <- control$derivative_method
  score_mc_only <- c("logistic_gaussian_ar1", "normal_sigma_Id",
                     "restricted_spiked_normal")
  if (h0 %in% score_mc_only && !is.null(method) && !method %in% c("auto",
                                                                  "score_mc")) {
    stop("The fast bootstrap of this model supports only `derivative_method ",
         "= 'score_mc'` (or 'auto').", call. = FALSE)
  }
  if (h0 %in% score_mc_only ||
      (h0 %in% c("mvnormal", "logistic_gaussian") &&
       (is.null(method) || method == "auto"))) {
    control$derivative_method <- "score_mc"
  }
  if (h0 %in% c("mvnormal", "logistic_gaussian", "logistic_gaussian_ar1",
                "normal_sigma_Id")) {
    control$derivative_mc_size <- control$derivative_mc_size %||% 10000L
  }
  # vMF with known kappa: check that it agrees with null$kappa
  if (h0 == "vmf_fixed_kappa") {
    kappa <- vmf_fixed_kappa_validate(extra$kappa)
    if (!is.null(null$kappa) &&
        abs(vmf_fixed_kappa_validate(null$kappa) - kappa) > 1e-12 * max(
          1, kappa)) {
      stop("`null$kappa` is inconsistent with the fixed concentration ",
           "argument `kappa`.", call. = FALSE)
    }
    null$kappa <- kappa
    control$derivative_method <- "quadrature"
  }
  if (h0 == "spherical_time_mixture") control$hemisphere_regression <- "shared"

  ## Test
  # Model specification
  distance_type <- match.arg(extra$distance_type, c("chordal", "geodesic"))
  spec <- switch(h0,
    normal = make_normal_spec(unknown_param),
    mvnormal = make_mvnormal_spec(unknown_param %||% "both"),
    restricted_spiked_normal = make_restricted_spiked_normal_spec(),
    normal_sigma_Id = make_normal_sigma_Id_spec(),
    vmf = make_vmf_spec(distance_type, unknown_param %||% "xi"),
    vmf_fixed_kappa = make_vmf_fixed_kappa_spec(kappa, distance_type),
    hvmf = make_hvmf_spec(),
    logistic_gaussian = make_logistic_gaussian_spec(unknown_param %||% "both"),
    logistic_gaussian_ar1 = make_logistic_gaussian_ar1_spec(),
    cardioid = make_cardioid_spec(extra$k, distance_type),
    small_circle = make_small_circle_spec(distance_type),
    uniform_beta_mixture = make_uniform_beta_mixture_spec(distance_type),
    spherical_time_mixture = make_spherical_time_mixture_spec("shared")
  )

  # Bootstrap test
  result <- multiplier_bootstrap_gof(
    data = data, spec = spec, null = null, statistics = statistics,
    ks_grid = ks_grid, B = B, alpha = if ("alpha" %in% names(extra)) extra$alpha else 0.05,
    multipliers = extra$multipliers, n_cores = n_cores, seed = seed,
    bootstrap_method = if (bootstrap == "fast") "fast_multiplier" else
      "reestimated",
    keep = keep_defaults, control = control
  )
  # Drop internal quantities of the observed statistics
  for (stat in intersect(c("ks", "cvm"), names(result$observed))) {
    result$observed[[stat]][c("statistic", "process_matrix", "distance_matrix")] <- NULL
    if (!length(result$observed[[stat]])) result$observed[[stat]] <- NULL
  }

  # Bootstrap used, and why if it is not the requested one
  used <- if (identical(result$diagnostics$effective_bootstrap_method,
                        "fast_multiplier")) {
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

  # Diagnostics that are meaningful for the bootstrap used
  diagnostics <- result$diagnostics
  fields <- c("n", "alpha", "null_type", "spec_name", "bootstrap_fit_warnings")
  if (used == "fast") {
    fields <- c(fields, "fast_multiplier_backend_effective",
                "derivative_method_effective", "vhat_method", "Vhat_rcond")
    if (identical(diagnostics$derivative_method_effective, "score_mc")) {
      fields <- c(fields, "derivative_mc_size", "derivative_mc_seed")
    }
    sample_corrections <-
      identical(diagnostics$fast_ks_mode, "sample_points_unique_distances_streamed") ||
      identical(diagnostics$fast_cvm_mode,
                "sample_points_unique_distances_sorted_rows")
    if (sample_corrections) {
      fields <- c(fields, "fast_multiplier_cache_corrections_effective")
    }
  }
  result$diagnostics <- Filter(
    function(value) length(value) > 0L && !all(is.na(value)),
    diagnostics[intersect(fields, names(diagnostics))]
  )
  class(result) <- c("gofmetric_test", class(result))
  result
}

#' @title Print method for \code{gofmetric_test} objects
#'
#' @param x a \code{gofmetric_test} object, as returned by \code{gof_test}.
#' @param ... ignored.
#' @return \code{x}, invisibly.
#' @export
#' @noRd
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
    cat(labels[[name]], ": statistic = ",
        format(stat$observed, digits = digits), ", p-value = ",
        format.pval(stat$p_value, digits = digits), "\n", sep = "")
  }
  invisible(x)
}

gof_test_control_names <- function() {
  c("bootstrap_chunk_size", "covariance_tol", "derivative_grid_size",
    "derivative_mc_seed", "derivative_mc_size", "derivative_method",
    "fast_multiplier_cache_corrections", "gaussian_quadrature_abs_tol",
    "hvmf_tol", "observed_profile_n_cores", "optim_control", "profile_l_max",
    "profile_method", "profile_quad_n", "progress_bar", "quadform_control",
    "theta_start", "time_quad_n")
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
  check_selector(method, "control$profile_method",
                 c("auto", "standard", "gaussian_quadrature"))
  tolower(method)
}

resolve_gof_fit_control <- function(control, h0, null, fast) {
  start <- control$theta_start
  optim <- control$optim_control
  allowed <- c("cardioid", "small_circle", "uniform_beta_mixture",
               "spherical_time_mixture")
  for (name in c("theta_start", "optim_control")) {
    if (!is.null(control[[name]])) {
      if (null$type == "simple") {
        gof_control_error(name, "requires a composite null.")
      }
      if (!h0 %in% allowed) {
        gof_control_error(name, paste0("does not apply to ", h0, "."))
      }
    }
  }

  start_key <- switch(h0, cardioid = "theta_start",
                      small_circle = "small_circle_mle_start_theta",
                      uniform_beta_mixture = "uniform_beta_mixture_start_theta",
                      spherical_time_mixture = "start_theta")
  opt_key <- if (h0 == "spherical_time_mixture") "optim_control" else paste0(
    h0, "_optim_control")
  result <- list()
  if (!is.null(start)) result[start_key] <- list(start)
  if (!is.null(optim)) {
    if (!is.list(optim) || is.data.frame(optim)) {
      gof_control_error("optim_control",
                        "must be a list with 'observed' and/or 'refit'.")
    }
    check_gof_argument_names(optim, c("observed", "refit"),
                             "`control$optim_control` fields")
    method <- if (h0 == "cardioid") "L-BFGS-B" else "BFGS"
    check_optim_options <- function(options, name) {
      if (!is.list(options) || is.data.frame(options)) {
        gof_control_error(name, "must be a named list of optim options.")
      }
      check_gof_argument_names(options, names(options),
                               paste0("`control$", name, "`"))
      if ("maxit" %in% names(options)) {
        check_integer_argument(options[["maxit"]],
                               paste0("control$", name, "$maxit"), lower = 0L)
      }
      unused <- if (method == "L-BFGS-B") c("reltol", "abstol") else c("factr",
                                                                       "pgtol")
      invalid <- intersect(names(options), unused)
      if (length(invalid)) {
        gof_control_error(paste0(name, "$", invalid[[1L]]),
                          paste0("is not used by ", method, "."))
      }
    }
    if (!is.null(optim$observed)) {
      check_optim_options(optim$observed, "optim_control$observed")
      result[opt_key] <- list(optim$observed)
    }
    if (!is.null(optim$refit)) {
      if (h0 == "spherical_time_mixture" || (fast && h0 == "small_circle")) {
        gof_control_error("optim_control$refit",
                          "requires a route that can re-estimate the model.")
      }
      if (!is.list(optim$refit) || is.data.frame(optim$refit)) {
        gof_control_error("optim_control$refit", "must be a named list.")
      }
      fields <- c("optim", if (h0 != "uniform_beta_mixture") "theta_start")
      check_gof_argument_names(optim$refit, fields,
                               "`control$optim_control$refit` fields")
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
    # Explicit public phases replace only the options supplied through the
    # public API.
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
  if (!available) {
    gof_control_error("quadform_control",
                      "requires a Gaussian quadratic-form profile.")
  }
  if (!is.list(options) || is.data.frame(options)) {
    gof_control_error("quadform_control", "must be a named list.")
  }
  check_gof_argument_names(options, c("mc_abs_error", "mc_batch_size"),
                           "`control$quadform_control` fields")
  if (length(options)) {
    names(options) <- paste0("mvnormal_quadform_", names(options))
  }
  mvnormal_quadform_settings(options)
  options
}

resolve_gof_control <- function(control, h0, null, bootstrap, statistics,
                                ks_grid, data) {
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
  replacement <-
    if (gaussian) "score_mc" else if (h0 %in% c("vmf", "hvmf")) "quadrature"
  check_derivative_selector(control$derivative_method, replacement)
  applicable(
    "derivative_method", fast, "requires the fast composite bootstrap.")
  applicable("derivative_method", gaussian || h0 %in% c("vmf", "hvmf"),
             paste0("is not configurable for ", h0, ". Omit it."))
  derivative <- tolower(control$derivative_method %||% "auto")
  if (derivative == "auto") {
    derivative <- if (directional) "quadrature" else "score_mc"
  }
  applicable(c("derivative_mc_size", "derivative_mc_seed"),
             fast && derivative == "score_mc",
             "requires a fast 'score_mc' correction.")
  applicable("derivative_grid_size",
             fast && directional && derivative == "quadrature",
             "requires directional quadrature in the fast bootstrap.")

  profile <- resolve_gof_profile(control, h0, fast, gaussian, derivative)
  applicable("gaussian_quadrature_abs_tol", profile == "gaussian_quadrature",
             "requires the Gaussian quadrature preparation.")
  applicable(c("profile_l_max", "profile_quad_n"), rotational || spherical_time,
             "requires a Legendre profile in this family.")
  applicable("time_quad_n", spherical_time,
             "applies only to spherical time mixture profiles.")
  applicable("hvmf_tol", h0 == "hvmf", "applies only to HvMF.")
  compositional <- h0 %in% c("logistic_gaussian", "logistic_gaussian_ar1")
  applicable(
    "covariance_tol",
    gaussian || h0 %in% c("logistic_gaussian_ar1", "normal_sigma_Id"),
    "requires a Gaussian profile that thresholds covariance eigenvalues.")
  applicable("fast_multiplier_cache_corrections",
             fast, "requires the fast bootstrap.")
  applicable("observed_profile_n_cores",
             fast && (want_cvm || (want_ks && sample_grid)),
             "requires a fast sample-based observed profile.")
  if (!is.null(control$bootstrap_chunk_size) && !fast && spherical_time) {
    gof_control_error("bootstrap_chunk_size",
                      "requires an available bootstrap procedure.")
  }
  progress <- control$progress_bar
  if (!is.null(progress) && (!is.logical(progress) || length(progress) != 1L ||
                            !is.null(dim(progress)) || is.na(progress))) {
    gof_control_error("progress_bar", "must be TRUE or FALSE.")
  }
  for (name in intersect(names(control), c("bootstrap_chunk_size",
                                           "derivative_mc_size",
                                           "derivative_mc_seed",
                                           "derivative_grid_size",
                                           "observed_profile_n_cores",
                                           "profile_l_max", "profile_quad_n",
                                           "time_quad_n"))) {
    lower <-
      switch(name, derivative_mc_seed = -.Machine$integer.max, profile_l_max = 0L, time_quad_n = 2L,
                    derivative_grid_size = if (h0 == "hvmf") 3L else if (h0 == "vmf_fixed_kappa") 33L else 17L,
                    1L)
    check_integer_argument(control[[name]], paste0("control$", name),
                           lower = lower)
    if (name == "derivative_grid_size" && angular && control[[name]] %%
      2L != 1L) {
      gof_control_error(name, "must be odd for vMF.")
    }
  }
  for (name in intersect(
    names(control),
    c("covariance_tol", "gaussian_quadrature_abs_tol", "hvmf_tol"))) {
    value <- control[[name]]
    if (!is_finite_numeric_scalar(value) || value <= 0) {
      gof_control_error(name, "must be positive and finite.")
    }
  }

  quadform_keys <- "quadform_control"
  quadform <- gaussian || h0 %in% c("logistic_gaussian_ar1",
                                    "restricted_spiked_normal")
  if (quadform &&
      any(c(quadform_keys, "gaussian_quadrature_abs_tol") %in%
          names(control))) {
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
    applicable(quadform_keys, !one_coordinate ||
               (h0 == "logistic_gaussian_ar1" && null$type != "simple"),
               "does not apply to a one-coordinate Gaussian profile, which is analytic.")
  }
  applicable(
    quadform_keys, h0 != "normal_sigma_Id",
    "does not apply to an isotropic normal profile, which is analytic.")
  out <- c(resolve_gof_fit_control(control, h0, null, fast),
           resolve_gof_quadform_control(control, quadform))
  same <- intersect(names(control), c("covariance_tol", "derivative_grid_size",
                                      "profile_l_max", "profile_quad_n",
                                      "derivative_mc_seed",
                                      "derivative_mc_size",
                                      "gaussian_quadrature_abs_tol", "hvmf_tol",
                                      "observed_profile_n_cores",
                                      "progress_bar", "time_quad_n"))
  out[same] <- control[same]
  if (!is.null(control$derivative_method)) {
    out$derivative_method <- tolower(control$derivative_method)
  }
  if (gaussian && profile == "gaussian_quadrature") {
    out$.gof_gaussian_profile_quadrature <- TRUE
  }
  if (!is.null(control$bootstrap_chunk_size)) {
    out$fast_bootstrap_chunk_size <- control$bootstrap_chunk_size
    out$reestimated_bootstrap_chunk_size <- control$bootstrap_chunk_size
  }
  cache <- control$fast_multiplier_cache_corrections
  if (!is.null(cache)) {
    if (!isTRUE(cache) && !isFALSE(cache)) {
      check_selector(cache, "control$fast_multiplier_cache_corrections",
                     c("auto", "true", "false"))
    }
    out$fast_multiplier_cache_corrections <- tolower(as.character(cache))
    if (out$fast_multiplier_cache_corrections != "auto") {
      out$.gof_explicit_cache <- TRUE
    }
  }
  out
}
