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
    stop("Supply ", keys[[duplicate]], " at most once in ", label, ".",
         call. = FALSE)
  }
  unknown <- setdiff(keys, allowed)
  if (length(unknown)) {
    stop("Unknown name ", unknown[[1L]], " in ", label, ".", call. = FALSE)
  }
}

infer_gof_unknown_param <- function(fixed, h0, simple) {
  if (is.null(fixed)) return(NULL)
  if (!is.list(fixed)) stop("null$fixed must be a named list.", call. = FALSE)
  if (simple) stop("null$fixed requires a composite null.", call. = FALSE)

  parameters <- switch(h0,
    normal = list(mu = "mu", sigma = "sigma"),
    mvnormal = list(mu = "mu", sigma = "Sigma"),
    logistic_gaussian = list(mu = "mu_ilr", sigma = "Sigma_ilr")
  )
  if (is.null(parameters)) {
    stop(
      "null$fixed is not supported for h0 = \"", h0, "\".", call. = FALSE)
  }
  check_gof_argument_names(fixed, unlist(parameters, use.names = FALSE),
                           "null$fixed fields")
  supplied <- names(fixed)[!vapply(fixed, is.null, logical(1L))]
  fixed_mean <- any(supplied %in% parameters$mu)
  fixed_dispersion <- any(supplied %in% parameters$sigma)
  if (fixed_mean && fixed_dispersion) {
    stop("To fix both the mean and dispersion, specify a simple null with ",
         "theta or null$theta.", call. = FALSE)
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
#' \code{1} (serial). The fast sample-grid preparation also uses this setting
#' for the observed profiles. At most \code{B} workers and one worker per
#' bootstrap block are used for bootstrap calibration.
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
#'   (\code{spec_name}). Fast tests can also report the information matrix
#'   method (\code{vhat_method}) and reciprocal condition number
#'   (\code{Vhat_rcond}). The score Monte Carlo settings are
#'   \code{derivative_mc_size} and \code{derivative_mc_seed} (if supplied).
#'   \code{bootstrap_fit_warnings} gives the indices and messages of refits
#'   that warned. Inapplicable or unavailable fields are omitted.}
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
#'   \code{p} and a covariance matrix of dimension \code{c(p, p)}.
#'   The covariance must be positive definite under a composite null.
#'   A simple null allows a positive semidefinite covariance.}
#'   \item{\code{"restricted_spiked_normal"}}{Normal with covariance
#'   \eqn{I + \lambda uu^\top}, where \eqn{u} is the unit vector in the
#'   direction of the mean. Data are a matrix of dimension \code{c(n, p)}.
#'   Parameters are \code{list(theta = ..., lambda = ...)}, with a nonzero mean
#'   vector and \eqn{\lambda > 0}.}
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
#'   \code{list(mu_ilr = ..., Sigma_ilr = ...)} with a covariance matrix of
#'   dimension \code{c(D - 1, D - 1)} in the ilr basis below. The covariance
#'   must be positive definite under a composite null. A simple null allows a
#'   positive semidefinite covariance.}
#'   \item{\code{"logistic_gaussian_ar1"}}{Gaussian in ilr coordinates with
#'   AR(1) covariance and unit marginal variances, in the same ilr basis as
#'   \code{"logistic_gaussian"}. Specify \code{list(mu_ilr = ..., rho = ...)}
#'   with \eqn{-1 < \rho < 1}. A composite null requires \code{D >= 3}.}
#'   \item{\code{"cardioid"}}{Spherical cardioid on the two-dimensional
#'   sphere. Data are a matrix of dimension \code{c(n, 3)}. Pass the positive
#'   integer order \code{k} through \code{...}. Use
#'   \code{list(mu = ..., rho = ...)} with a nonzero direction and \code{rho}
#'   in \eqn{[-1,1]} for even orders or \eqn{[0,1]} for odd orders. If
#'   \code{theta} also contains \code{k}, it must agree with the argument.}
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
#'   Time has weight \code{w} and shapes \code{alpha1}, \code{beta1},
#'   \code{alpha2}, \code{beta2}; given time \eqn{u}, the position follows
#'   \eqn{\frac12 SC(e_3, \kappa, \nu(u)) + \frac12 SC(e_3, \kappa, -\nu(u))}
#'   with \eqn{\nu(u) = a + bu \in (0,1)} on \eqn{[0,1]} and \eqn{b < 0}.
#'   The fit is \code{list(beta = ..., gamma = ...)}, with
#'   \code{beta = list(w, alpha1, beta1, alpha2, beta2)} and
#'   \code{gamma = list(a, b, kappa)}.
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
#'   \code{Sigma_ilr}, as appropriate). The other parameter is fitted.}
#'   \item{\code{alpha}}{nominal significance level in \eqn{(0,1)}, defaulting
#'   to 0.05. The level is applied separately to each requested test.}
#'   \item{\code{multipliers}}{defaults to \code{NULL}, for mean-one
#'   exponential weights. A custom list supplies \code{generator(n)}
#'   returning \eqn{n} finite nonnegative weights, positive finite
#'   \code{mean} and \code{sd}, and optionally \code{name}. An all-zero
#'   draw is kept as a zero weighted measure and uses \code{theta_hat}
#'   when a composite null would otherwise be refitted.}
#'   \item{\code{ks_grid}}{KS centers and radii. By default (\code{NULL}), use
#'   sample centers and their distinct observed distances. For a fixed grid,
#'   supply \code{list(omega_grid = ..., t_grid = ...)}. Use one center per row,
#'   or a numeric vector for the univariate normal. Centers must satisfy the
#'   geometry and dimensions of the data. Use the original observation scale or
#'   unit scale for the entire grid, up to numerical tolerance. In the product
#'   space this applies to positions, and center times must be in \eqn{(0,1)}.
#'   Supply a nonempty numeric vector of nonnegative radii without missing
#'   values, in the units of the canonical metric.}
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
#'   \item{\code{control}}{named list of numerical and execution options
#'   (default \code{NULL}). See \sQuote{Control options}.}
#' }
#'
#' The package uses numerical integration for vMF and HvMF profiles, and
#' Legendre expansions for Small Circle and uniform--beta profiles.
#' @section Control options:
#' Unknown names and non-NULL options incompatible with the selected model,
#' null hypothesis or bootstrap are rejected.
#' \describe{
#'   \item{\code{progress_bar}}{\code{TRUE} shows the bootstrap progress
#'   (default \code{FALSE}). All models.}
#'   \item{\code{derivative_method}}{\code{"auto"} (default),
#'   \code{"score_mc"} or \code{"quadrature"}. Fast bootstrap of
#'   \code{"mvnormal"}, \code{"logistic_gaussian"}, \code{"vmf"} and
#'   \code{"hvmf"}. \code{"auto"} is score Monte Carlo for the Gaussian
#'   families and quadrature for vMF and HvMF. The other models use score
#'   Monte Carlo, except \code{"vmf_fixed_kappa"}, which uses quadrature.}
#'   \item{\code{derivative_mc_size}, \code{derivative_mc_seed}}{Number of
#'   score Monte Carlo draws, a positive integer (default 10,000 for
#'   \code{"mvnormal"}, both logistic Gaussian families and
#'   \code{"normal_sigma_Id"}, and 1,000 otherwise), and their integer seed
#'   (default \code{NULL}: the bootstrap RNG stream). Fast bootstrap with score
#'   Monte Carlo.}
#'   \item{\code{derivative_grid_size}}{Grid size of the derivative quadrature
#'   (default 4097), odd and at least 17 for \code{"vmf"}, odd and at least 33
#'   for \code{"vmf_fixed_kappa"}, and at least 3 for \code{"hvmf"}. Fast
#'   bootstrap with quadrature.}
#'   \item{\code{gaussian_quadrature_abs_tol}}{Positive absolute tolerance of
#'   the Gaussian quadrature (default \code{1e-5}). Fast \code{"mvnormal"} and
#'   \code{"logistic_gaussian"} with \code{derivative_method = "quadrature"}
#'   and at least two Gaussian coordinates.}
#'   \item{\code{profile_l_max}, \code{profile_quad_n}}{Legendre degree, a
#'   nonnegative integer, and quadrature order, a positive integer, of the
#'   profiles. Defaults: 200 and 400 for \code{"small_circle"}, 150 and 100 for
#'   \code{"uniform_beta_mixture"}, and 100 and 400 for the spatial part of
#'   \code{"spherical_time_mixture"}.}
#'   \item{\code{time_quad_n}}{Number of temporal quadrature nodes, at least 2
#'   (default 64). \code{"spherical_time_mixture"}.}
#'   \item{\code{theta_start}}{Starting parameters of the observed fit.
#'   Composite \code{"cardioid"}, \code{"small_circle"},
#'   \code{"uniform_beta_mixture"} and \code{"spherical_time_mixture"}
#'   (spatial fit, \code{list(a = ..., b = ..., kappa = ...)}).}
#'   \item{\code{optim_control}}{List with \code{observed}, the \code{optim}
#'   options of the observed fit, and \code{refit}, a list with the
#'   \code{optim} options and \code{theta_start} of the re-estimated bootstrap
#'   refits. Same models as \code{theta_start}. \code{maxit} is a nonnegative
#'   integer. Cardioid uses L-BFGS-B (\code{factr}, \code{pgtol}); the other
#'   fits use BFGS (\code{reltol}, \code{abstol}). Uniform--beta refits always
#'   start from the observed estimate, with \code{maxit = 80L} and
#'   \code{reltol = 1e-6} by default.}
#'   \item{\code{quadform_control}}{Monte Carlo rescue of Gaussian
#'   quadratic-form profiles, used only if the deterministic methods fail.
#'   \code{mc_abs_error} (default \code{1e-4}) is the positive target interval
#'   half-width and \code{mc_batch_size} (default \code{1000000L}) the positive
#'   integer number of draws per batch. \code{"mvnormal"},
#'   \code{"restricted_spiked_normal"} and both logistic Gaussian families,
#'   with at least two Gaussian coordinates.}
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
  ## Arguments
  families <- gof_test_families()
  if (missing(h0) || length(h0) != 1L || !h0 %in% families) {
    stop("h0 must be one of: ", paste(sort(families), collapse = ", "), ".",
         call. = FALSE)
  }
  h0 <- as.character(h0)
  # Arguments in ... depend on the model
  extra <- list(...)
  spherical <- c("vmf", "vmf_fixed_kappa", "cardioid", "small_circle",
                 "uniform_beta_mixture")
  advanced <- c("null", "ks_grid", "alpha", "multipliers", "keep", "control",
                if (h0 %in% spherical) "distance_type",
                if (h0 == "cardioid") "k", if (h0 == "vmf_fixed_kappa") "kappa")
  check_gof_argument_names(extra, advanced, "... arguments")
  control <- extra[["control"]]
  if (!is.null(control)) {
    if (!is.list(control) || is.data.frame(control)) {
      stop("control must be a named list.", call. = FALSE)
    }
    check_gof_argument_names(control, gof_test_control_names(),
                             "control options")
  }
  # Bootstrap size, workers, level and seed
  check_integer_argument(B, "B")
  check_integer_argument(n_cores, "n_cores")
  alpha <- if ("alpha" %in% names(extra)) extra$alpha else 0.05
  if (!is_finite_numeric_scalar(alpha) || alpha <= 0 || alpha >= 1) {
    stop("alpha must be a single number in (0, 1).", call. = FALSE)
  }
  if (!is.null(seed)) {
    check_integer_argument(seed, "seed", lower = -.Machine$integer.max)
  }
  # Custom multipliers: generator and positive moments
  multipliers <- extra[["multipliers"]]
  if (!is.null(multipliers)) {
    if (!is.list(multipliers) || !is.function(multipliers$generator)) {
      stop("multipliers must be NULL or a list with a generator function.",
           call. = FALSE)
    }
    for (moment in c("mean", "sd")) {
      if (!is_finite_numeric_scalar(multipliers[[moment]]) ||
          multipliers[[moment]] <= 0) {
        stop("multipliers$", moment, " must be a strictly positive finite ",
             "scalar.", call. = FALSE)
      }
    }
    # The bootstrap process is scaled by mean / sd, which must not overflow
    ratio <- multipliers$mean / multipliers$sd
    if (!is.finite(ratio) || ratio <= 0) {
      stop("multipliers$mean / multipliers$sd must be positive and finite.",
           call. = FALSE)
    }
  }
  ## Null hypothesis
  # Simple null if theta is given, composite otherwise
  null <- extra[["null"]]
  extra$null <- NULL
  if (!is.null(null) && !is.null(theta)) {
    stop("Supply either theta or null to specify the null hypothesis.",
         call. = FALSE)
  }
  if (is.null(null)) {
    null <- if (is.null(theta)) list(type = "composite") else list(
      type = "simple", theta = theta)
  }
  if (is.list(null)) {
    check_gof_argument_names(null, c("type", "theta", "fixed"), "null fields")
  }
  null <- validate_null_object(null)
  if (h0 == "vmf_fixed_kappa" && is.null(extra[["kappa"]])) {
    stop('Supply kappa through ... for h0 = "vmf_fixed_kappa".',
         call. = FALSE)
  }
  simple_null <- null$type == "simple"
  if (simple_null && h0 == "spherical_time_mixture") {
    stop("The spherical time mixture test requires a composite null.",
         call. = FALSE)
  }
  if (!simple_null && !is.null(null[["theta"]])) {
    stop("null$theta requires a simple null.", call. = FALSE)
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
    stop("ks_grid requires the KS statistic.", call. = FALSE)
  }
  if (!is.null(ks_grid)) {
    if (!is.list(ks_grid) || is.data.frame(ks_grid)) {
      stop("ks_grid must be a list with omega_grid and t_grid.",
           call. = FALSE)
    }
    check_gof_argument_names(ks_grid, c("omega_grid", "t_grid"),
                             "ks_grid fields")
    check_ks_grid(ks_grid)
  }
  if (h0 == "spherical_time_mixture" && bootstrap != "fast") {
    stop("The spherical time mixture model supports only bootstrap = 'fast'.",
         call. = FALSE)
  }
  # The fast bootstrap evaluates KS and CvM together on the sample grid only
  if (bootstrap == "fast" && length(statistics) == 2L && !is.null(ks_grid)) {
    stop("The fast bootstrap computes KS and CvM together only on the ",
         "sample KS grid. With a fixed ks_grid, run two separate calls: ",
         "KS with ks_grid and CvM without it.",
         if (h0 != "spherical_time_mixture") {
           " Alternatively, use bootstrap = \"reestimated\"."
         }, call. = FALSE)
  }
  # Outputs to keep
  keep_defaults <- list(observed_profiles = FALSE, bootstrap_statistics = TRUE,
                        bootstrap_thetas = FALSE)
  keep <- extra[["keep"]]
  if (!is.null(keep)) {
    if (!is.list(keep)) stop("keep must be a named list.", call. = FALSE)
    check_gof_argument_names(keep, names(keep_defaults), "keep options")
    for (name in names(keep)) {
      if (!isTRUE(keep[[name]]) && !isFALSE(keep[[name]])) {
        stop("keep$", name, " must be TRUE or FALSE.", call. = FALSE)
      }
    }
    keep_defaults[names(keep)] <- keep
  }
  if (h0 == "vmf_fixed_kappa") {
    kappa <- vmf_fixed_kappa_validate(extra$kappa)
  }
  check_gof_control(control, h0, simple_null, bootstrap, data)
  # The quadratic-form rescue reads its settings under internal names
  quadform <- control$quadform_control
  if (length(quadform)) {
    control[paste0("mvnormal_quadform_", names(quadform))] <- quadform
  }

  ## Model and bootstrap
  distance_type <- match.arg(extra$distance_type, c("chordal", "geodesic"))
  spec <- switch(h0,
    normal = make_normal_spec(unknown_param),
    mvnormal = make_mvnormal_spec(unknown_param %||% "both"),
    restricted_spiked_normal = make_restricted_spiked_normal_spec(),
    normal_sigma_Id = make_normal_sigma_Id_spec(),
    vmf = make_vmf_spec(distance_type),
    vmf_fixed_kappa = make_vmf_fixed_kappa_spec(kappa, distance_type),
    hvmf = make_hvmf_spec(),
    logistic_gaussian = make_logistic_gaussian_spec(unknown_param %||% "both"),
    logistic_gaussian_ar1 = make_logistic_gaussian_ar1_spec(),
    cardioid = make_cardioid_spec(extra$k, distance_type),
    small_circle = make_small_circle_spec(distance_type),
    uniform_beta_mixture = make_uniform_beta_mixture_spec(distance_type),
    spherical_time_mixture = make_spherical_time_mixture_spec()
  )

  result <- multiplier_bootstrap_gof(
    data = data, spec = spec, null = null, statistics = statistics,
    ks_grid = ks_grid, B = B, alpha = alpha, multipliers = multipliers,
    n_cores = n_cores, seed = seed, bootstrap_method = bootstrap,
    keep = keep_defaults, control = control %||% list()
  )

  ## Result
  # Diagnostics that are meaningful for the bootstrap used
  diagnostics <- result$diagnostics
  fields <- c("n", "alpha", "null_type", "spec_name", "bootstrap_fit_warnings")
  if (result$bootstrap$used == "fast") {
    fields <- c(fields, "vhat_method", "Vhat_rcond", "derivative_mc_size",
                "derivative_mc_seed")
  }
  result$diagnostics <- Filter(
    function(value) length(value) > 0L && !all(is.na(value)),
    diagnostics[intersect(fields, names(diagnostics))]
  )
  # Parameters without the spectral and basis fields used internally
  internal <- c("eigenvalues_full", "eigenvectors_full", "positive_idx", "rank",
                "basis", "dSigma_drho")
  public_theta <- function(theta) theta[setdiff(names(theta), internal)]
  result$observed$theta_hat <- public_theta(result$observed$theta_hat)
  if (!is.null(result$bootstrap$theta_star)) {
    result$bootstrap$theta_star <- lapply(result$bootstrap$theta_star,
                                          public_theta)
  }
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
  c(
    "derivative_grid_size",
    "derivative_mc_seed",
    "derivative_mc_size",
    "derivative_method",
    "gaussian_quadrature_abs_tol",
    "optim_control",
    "profile_l_max",
    "profile_quad_n",
    "progress_bar",
    "quadform_control",
    "theta_start",
    "time_quad_n"
  )
}

# Validate explicitly supplied options for the requested procedure.
check_gof_control <- function(control, h0, simple_null, bootstrap, data) {
  control <- Filter(Negate(is.null), control)
  if (!length(control)) return(invisible(NULL))
  error <- function(name, reason) {
    stop("control$", name, " ", reason, call. = FALSE)
  }
  applicable <- function(keys, ok, reason) {
    supplied <- intersect(keys, names(control))
    if (length(supplied) && !ok) error(supplied[[1L]], reason)
  }
  fast <- bootstrap == "fast"
  gaussian <- h0 %in% c("mvnormal", "logistic_gaussian")
  directional <- h0 %in% c("vmf", "vmf_fixed_kappa", "hvmf")
  legendre <- h0 %in% c("small_circle", "uniform_beta_mixture",
                        "spherical_time_mixture")
  optim_fit <- !simple_null && (legendre || h0 == "cardioid")
  if (!is.null(control$progress_bar) && !isTRUE(control$progress_bar) &&
      !isFALSE(control$progress_bar)) {
    error("progress_bar", "must be TRUE or FALSE.")
  }
  if (!is.null(control$derivative_method)) {
    check_selector(control$derivative_method, "control$derivative_method",
                   c("auto", "score_mc", "quadrature"))
  }
  applicable("derivative_method", fast &&
               (gaussian || h0 %in% c("vmf", "hvmf")),
             "requires a fast bootstrap with a configurable derivative method.")
  derivative <- control$derivative_method %||% "auto"
  if (derivative == "auto") {
    derivative <- if (directional) "quadrature" else "score_mc"
  }
  applicable(c("derivative_mc_size", "derivative_mc_seed"),
             fast && derivative == "score_mc",
             "requires a fast score Monte Carlo correction.")
  applicable("derivative_grid_size", fast && directional &&
               derivative == "quadrature", "requires fast directional quadrature.")
  applicable("gaussian_quadrature_abs_tol", fast && gaussian &&
               derivative == "quadrature", "requires fast Gaussian quadrature.")
  applicable(c("profile_l_max", "profile_quad_n"), legendre,
             "requires a Legendre profile.")
  applicable("time_quad_n", h0 == "spherical_time_mixture",
             "requires spherical time mixture profiles.")
  applicable(c("theta_start", "optim_control"), optim_fit,
             "requires a composite model fitted with optim.")
  applicable("quadform_control", gaussian ||
               h0 %in% c("restricted_spiked_normal", "logistic_gaussian_ar1"),
             "requires a Gaussian quadratic-form profile.")
  dimension_options <- c("gaussian_quadrature_abs_tol", "quadform_control")
  if (any(dimension_options %in% names(control))) {
    d <- if (h0 %in% c("logistic_gaussian", "logistic_gaussian_ar1")) {
      ncol(coerce_logistic_gaussian_simplex_matrix(data)) - 1L
    } else if (is.vector(data)) length(data) else ncol(as.matrix(data))
    applicable(dimension_options, d != 1L,
               "requires at least two Gaussian coordinates.")
  }
  # Integer options and their lower bounds
  lower <- c(derivative_mc_size = 1L,
             derivative_mc_seed = -.Machine$integer.max,
             derivative_grid_size = switch(h0, hvmf = 3L,
                                           vmf_fixed_kappa = 33L, 17L),
             profile_l_max = 0L, profile_quad_n = 1L, time_quad_n = 2L)
  for (name in intersect(names(control), names(lower))) {
    check_integer_argument(control[[name]], paste0("control$", name),
                           lower = lower[[name]])
  }
  # The vMF derivative quadrature needs an odd grid
  if (h0 %in% c("vmf", "vmf_fixed_kappa") &&
      !is.null(control$derivative_grid_size) &&
      control$derivative_grid_size %% 2L != 1L) {
    error("derivative_grid_size", "must be odd for vMF.")
  }
  value <- control$gaussian_quadrature_abs_tol
  if (!is.null(value) && (!is_finite_numeric_scalar(value) || value <= 0)) {
    error("gaussian_quadrature_abs_tol", "must be positive and finite.")
  }
  # optim options of the observed fit and of the refits
  optim <- control$optim_control
  if (!is.null(optim)) {
    if (!is.list(optim) || is.data.frame(optim)) {
      error("optim_control", "must be a list with 'observed' and/or 'refit'.")
    }
    check_gof_argument_names(optim, c("observed", "refit"),
                             "control$optim_control fields")
    if (!is.null(optim$refit)) {
      if (h0 == "spherical_time_mixture" || (fast && h0 == "small_circle")) {
        error("optim_control$refit", "requires a route that can refit the model.")
      }
      if (!is.list(optim$refit) || is.data.frame(optim$refit)) {
        error("optim_control$refit", "must be a named list.")
      }
      fields <- c("optim", if (h0 != "uniform_beta_mixture") "theta_start")
      check_gof_argument_names(optim$refit, fields,
                               "control$optim_control$refit fields")
    }
    options <- list(observed = optim$observed,
                    "refit$optim" = optim$refit$optim)
    for (name in names(options)) {
      label <- paste0("optim_control$", name)
      value <- options[[name]]
      if (is.null(value)) next
      if (!is.list(value) || is.data.frame(value)) {
        error(label, "must be a named list of optim options.")
      }
      allowed <- c("trace", "fnscale", "parscale", "ndeps", "maxit", "REPORT",
                   if (h0 == "cardioid") c("lmm", "factr", "pgtol") else
                     c("reltol", "abstol"))
      check_gof_argument_names(value, allowed, paste0("control$", label, " options"))
      if (!is.null(value$maxit)) {
        check_integer_argument(value$maxit, paste0("control$", label, "$maxit"),
                               lower = 0L)
      }
    }
  }
  quadform <- control$quadform_control
  if (!is.null(quadform)) {
    if (!is.list(quadform) || is.data.frame(quadform)) {
      error("quadform_control", "must be a named list.")
    }
    check_gof_argument_names(quadform, c("mc_abs_error", "mc_batch_size"),
                             "control$quadform_control fields")
    value <- quadform$mc_abs_error
    if (!is.null(value) && (!is_finite_numeric_scalar(value) || value <= 0)) {
      error("quadform_control$mc_abs_error", "must be positive and finite.")
    }
    if (!is.null(quadform$mc_batch_size)) {
      check_integer_argument(quadform$mc_batch_size,
                             "control$quadform_control$mc_batch_size")
    }
  }
}
