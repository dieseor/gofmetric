gof_test_families <- c(
    "normal", "mvnormal", "restricted_spiked_normal", "normal_sigma_Id",
    "vmf", "vmf_fixed_kappa", "hvmf", "logistic_gaussian",
    "logistic_gaussian_ar1", "cardioid", "small_circle",
    "uniform_beta_mixture", "spherical_time_mixture")

# Stop unless `args` is a list whose names are unique and among `allowed`
check_gof_argument_names <- function(args, allowed, name) {
  if (!is.list(args) || is.data.frame(args)) {
    stop(name, " must be a named list.", call. = FALSE)
  }
  keys <- names(args)
  if (length(args) && (is.null(keys) || anyNA(keys) || any(!nzchar(keys)))) {
    stop("All elements of ", name, " must be named.", call. = FALSE)
  }
  duplicate <- anyDuplicated(keys)
  if (duplicate) {
    stop("Supply ", keys[[duplicate]], " at most once in ", name, ".",
         call. = FALSE)
  }
  unknown <- setdiff(keys, allowed)
  if (length(unknown)) {
    stop("Unknown name ", unknown[[1L]], " in ", name, ".", call. = FALSE)
  }
}

# Parameters left to estimate given the fixed ones: "mu", "sigma" or "both"
infer_gof_unknown_param <- function(fixed, h0) {
  if (is.null(fixed)) return("both")

  parameters <- switch(h0,
    normal = list(mu = "mu", sigma = "sigma"),
    mvnormal = list(mu = "mu", sigma = "Sigma"),
    logistic_gaussian = list(mu = "mu_ilr", sigma = "Sigma_ilr")
  )
  if (is.null(parameters)) {
    stop(
      "fixed is not supported for h0 = \"", h0, "\".", call. = FALSE)
  }
  check_gof_argument_names(fixed, unlist(parameters, use.names = FALSE),
                           "fixed")
  supplied <- names(fixed)[!vapply(fixed, is.null, logical(1L))]
  fixed_mean <- any(supplied %in% parameters$mu)
  fixed_dispersion <- any(supplied %in% parameters$sigma)
  if (fixed_mean && fixed_dispersion) {
    stop("To fix both the mean and dispersion, specify a simple null with ",
         "theta.", call. = FALSE)
  }
  if (fixed_mean) "sigma" else if (fixed_dispersion) "mu" else "both"
}

#' @title Goodness-of-fit tests on metric spaces
#'
#' @description Kolmogorov--Smirnov (KS) and Cramér--von Mises (CvM)
#' goodness-of-fit tests comparing empirical and null distance profiles, with
#' multiplier bootstrap calibration (Serrano et al., 2026). The KS statistic
#' takes the supremum over balls centered at the sample points with radii the
#' observed distances. The default bootstrap multipliers are Exp(1) weights.
#'
#' @param data sample, usually a numeric matrix with one observation per row.
#' See \sQuote{Models} for family-specific formats.
#' @param h0 character string specifying the null family. See \sQuote{Models}.
#' @param theta parameters for a simple null, usually a named list. Defaults to
#' \code{NULL} for a composite null. Supply \code{fixed} through \code{...}
#' to estimate only the remaining parameters.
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
#' \code{1} (serial). The fast preparation also uses this setting for the
#' observed profiles. At most \code{B} workers and one worker per bootstrap
#' block are used for bootstrap calibration. Workers are forked processes, or
#' socket workers on Windows.
#' @param ... named model arguments and options. See \sQuote{Models} and
#' \sQuote{Advanced options}.
#' @return An object of class \code{gofmetric_test}. Printing it summarizes the
#' model, null hypothesis, sample size, bootstrap and tests. The four components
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
#'     \item{\code{B}}{number of replicates.}
#'     \item{\code{multiplier}}{distribution name, mean and standard deviation.}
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
#'   The covariance must be positive definite.}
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
#'   \eqn{\kappa\mu} as a numeric vector.}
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
#'   must be positive definite.}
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
#'   \item{\code{fixed}}{For composite normal, multivariate normal and
#'   logistic Gaussian nulls, use a named list to fix either the mean
#'   (\code{mu} or \code{mu_ilr}) or dispersion (\code{sigma}, \code{Sigma} or
#'   \code{Sigma_ilr}, as appropriate). The other parameter is fitted.}
#'   \item{\code{alpha}}{nominal significance level in \eqn{(0,1)}, defaulting
#'   to 0.05. The level is applied separately to each requested test.}
#'   \item{\code{multipliers}}{\code{NULL} for Exp(1), or a list with
#'   \code{generator(n)} returning \code{n} finite nonnegative draws per
#'   replicate, positive finite \code{mean} and \code{sd}, and an optional
#'   \code{name}. The bootstrap process is scaled by \code{mean / sd}.
#'   An all-zero draw represents the zero measure and retains the observed
#'   fit when re-estimating. An inadmissible refit stops the test.}
#'   \item{\code{keep}}{named logical flags for retaining
#'   \code{observed_profiles} (empirical and null, default \code{FALSE}) and
#'   \code{bootstrap_statistics} (default \code{TRUE}).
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
#'   \item{\code{derivative_mc_size}, \code{derivative_mc_seed}}{Number of
#'   score Monte Carlo draws, a positive integer (default 10,000 for
#'   \code{"mvnormal"}, both logistic Gaussian families and
#'   \code{"normal_sigma_Id"}, and 1,000 otherwise), and their integer seed
#'   (default \code{NULL}: the bootstrap RNG stream). Fast bootstrap with score
#'   Monte Carlo, used for all families except vMF and HvMF.}
#'   \item{\code{derivative_grid_size}}{Grid size of the derivative quadrature
#'   (default 4097), odd and at least 17 for \code{"vmf"}, odd and at least 33
#'   for \code{"vmf_fixed_kappa"}, and at least 3 for \code{"hvmf"}. Fast
#'   bootstrap with quadrature.}
#'   \item{\code{profile_l_max}, \code{profile_quad_n}}{Legendre degree, a
#'   nonnegative integer, and quadrature order, a positive integer, of the
#'   profiles. Defaults: 200 and 400 for \code{"small_circle"}, 150 and 100 for
#'   \code{"uniform_beta_mixture"}, and 100 and 400 for the spatial part of
#'   \code{"spherical_time_mixture"}.}
#'   \item{\code{time_quad_n}}{Number of temporal quadrature nodes, at least 2
#'   (default 64). \code{"spherical_time_mixture"}.}
#'   \item{\code{theta_start}}{Starting parameters of the observed fit.
#'   Composite \code{"cardioid"}, \code{"small_circle"} and
#'   \code{"uniform_beta_mixture"}.}
#'   \item{\code{optim_control}}{List with \code{observed} for these three
#'   families and the spherical time spatial fit. For models with refits,
#'   pass their settings as \code{refit = list(optim = list(...))}.
#'   Options are \code{maxit} (nonnegative integer) and \code{factr} for
#'   cardioid (L-BFGS-B) or \code{reltol} for BFGS. Uniform--beta refits
#'   start from the observed estimate, with \code{maxit = 80L} and
#'   \code{reltol = 1e-6} by default.}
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
#'          fixed = list(sigma = 1),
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
  if (missing(h0) || length(h0) != 1L || !h0 %in% gof_test_families) {
    stop("h0 must be one of: ", paste(sort(gof_test_families), collapse = ", "), ".",
         call. = FALSE)
  }
  h0 <- as.character(h0)
  # Arguments in ... depend on the model
  extra <- list(...)
  spherical <- c("vmf", "vmf_fixed_kappa", "cardioid", "small_circle",
                 "uniform_beta_mixture")
  advanced <- c("fixed", "alpha", "keep", "control", "multipliers",
                if (h0 %in% spherical) "distance_type",
                if (h0 == "cardioid") "k", if (h0 == "vmf_fixed_kappa") "kappa")
  check_gof_argument_names(extra, advanced, "...")
  control <- extra[["control"]]
  if (!is.null(control)) {
    check_gof_argument_names(control, c(
      "derivative_grid_size", "derivative_mc_seed", "derivative_mc_size",
      "optim_control", "profile_l_max", "profile_quad_n", "progress_bar",
      "theta_start", "time_quad_n"), "control")
  }
  # Bootstrap size, workers, level and seed
  check_integer_argument(B, "B")
  check_integer_argument(n_cores, "n_cores")
  alpha <- extra[["alpha"]] %||% 0.05
  if (!is_finite_numeric_scalar(alpha) || alpha <= 0 || alpha >= 1) {
    stop("alpha must be a single number in (0, 1).", call. = FALSE)
  }
  if (!is.null(seed)) {
    check_integer_argument(seed, "seed", lower = -.Machine$integer.max)
  }
  multipliers <- extra[["multipliers"]]
  if (!is.null(multipliers)) {
    if (!is.list(multipliers) || !is.function(multipliers[["generator"]])) {
      stop("multipliers must be NULL or a list with a generator function.",
           call. = FALSE)
    }
    check_gof_argument_names(multipliers, c("generator", "mean", "sd", "name"),
                             "multipliers")
    for (moment in c("mean", "sd")) {
      if (!is_finite_numeric_scalar(multipliers[[moment]]) ||
          multipliers[[moment]] <= 0) {
        stop("multipliers$", moment, " must be a positive finite scalar.",
             call. = FALSE)
      }
    }
    ratio <- multipliers$mean / multipliers$sd
    if (!is.finite(ratio) || ratio <= 0) {
      stop("multipliers$mean / multipliers$sd must be positive and finite.",
           call. = FALSE)
    }
  }
  ## Null hypothesis
  fixed <- extra[["fixed"]]
  simple_null <- !is.null(theta)
  if (simple_null && !is.null(fixed)) {
    stop("Supply either theta or fixed.", call. = FALSE)
  }
  unknown_param <- infer_gof_unknown_param(fixed, h0)
  null <- if (simple_null) list(type = "simple", theta = theta) else
    list(type = "composite", fixed = fixed)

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
  if (h0 == "spherical_time_mixture" && bootstrap != "fast") {
    stop("The spherical time mixture model requires a composite null and ",
         "bootstrap = 'fast'.", call. = FALSE)
  }
  statistics <- unique(as.character(statistics))
  if (!length(statistics) || !all(statistics %in% c("ks", "cvm"))) {
    stop("statistics must be a nonempty subset of c('ks', 'cvm').",
         call. = FALSE)
  }
  # Outputs to keep
  keep <- list(observed_profiles = FALSE, bootstrap_statistics = TRUE)
  if (!is.null(extra[["keep"]])) {
    check_gof_argument_names(extra[["keep"]], names(keep), "keep")
    for (name in names(extra[["keep"]])) {
      check_flag(extra[["keep"]][[name]], paste0("keep$", name))
    }
    keep[names(extra[["keep"]])] <- extra[["keep"]]
  }
  if (h0 == "vmf_fixed_kappa") {
    if (is.null(extra[["kappa"]])) {
      stop('Supply kappa through ... for h0 = "vmf_fixed_kappa".',
           call. = FALSE)
    }
    kappa <- vmf_fixed_kappa_validate(extra[["kappa"]])
  }
  check_gof_control(control, h0, simple_null, bootstrap)
  ## Model and bootstrap
  distance_type <- match.arg(extra[["distance_type"]],
                             c("chordal", "geodesic"))
  spec <- switch(h0,
    normal = make_normal_spec(unknown_param),
    mvnormal = make_mvnormal_spec(unknown_param),
    restricted_spiked_normal = make_restricted_spiked_normal_spec(),
    normal_sigma_Id = make_normal_sigma_Id_spec(),
    vmf = make_vmf_spec(distance_type),
    vmf_fixed_kappa = make_vmf_fixed_kappa_spec(kappa, distance_type),
    hvmf = make_hvmf_spec(),
    logistic_gaussian = make_logistic_gaussian_spec(unknown_param),
    logistic_gaussian_ar1 = make_logistic_gaussian_ar1_spec(),
    cardioid = make_cardioid_spec(extra[["k"]], distance_type),
    small_circle = make_small_circle_spec(distance_type),
    uniform_beta_mixture = make_uniform_beta_mixture_spec(distance_type),
    spherical_time_mixture = make_spherical_time_mixture_spec()
  )

  result <- multiplier_bootstrap_gof(
    data = data, spec = spec, null = null, statistics = statistics,
    B = B, alpha = alpha, n_cores = n_cores, seed = seed,
    bootstrap_method = bootstrap,
    keep = keep, control = control %||% list(), multipliers = multipliers
  )

  ## Result
  # Drop the spectral fields used internally from the parameters
  internal <- c("eigenvalues_full", "eigenvectors_full")
  result$observed$theta_hat[internal] <- NULL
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

# Validate explicitly supplied options for the requested procedure.
check_gof_control <- function(control, h0, simple_null, bootstrap) {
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
  directional <- h0 %in% c("vmf", "vmf_fixed_kappa", "hvmf")
  legendre <- h0 %in% c("small_circle", "uniform_beta_mixture",
                        "spherical_time_mixture")
  optim_fit <- !simple_null && (legendre || h0 == "cardioid")
  if (!is.null(control$progress_bar)) {
    check_flag(control$progress_bar, "control$progress_bar")
  }
  applicable(c("derivative_mc_size", "derivative_mc_seed"),
             fast && !directional,
             "requires a fast score Monte Carlo correction.")
  applicable("derivative_grid_size", fast && directional,
             "requires fast directional quadrature.")
  applicable(c("profile_l_max", "profile_quad_n"), legendre,
             "requires a Legendre profile.")
  applicable("time_quad_n", h0 == "spherical_time_mixture",
             "requires spherical time mixture profiles.")
  applicable("optim_control", optim_fit, "requires a composite model fitted with optim.")
  applicable("theta_start", optim_fit && h0 != "spherical_time_mixture",
             "requires a composite cardioid, small-circle or uniform-beta model.")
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
  # optim options of the observed fit and of the refits
  optim <- control$optim_control
  if (!is.null(optim)) {
    check_gof_argument_names(optim, c("observed", "refit"),
                             "control$optim_control")
    if (!is.null(optim$refit)) {
      if (h0 == "spherical_time_mixture" || (fast && h0 == "small_circle")) {
        error("optim_control$refit", "requires a route that can refit the model.")
      }
      check_gof_argument_names(optim$refit, "optim",
                               "control$optim_control$refit")
    }
    options <- list(observed = optim$observed,
                    "refit$optim" = optim$refit$optim)
    for (name in names(options)) {
      label <- paste0("optim_control$", name)
      value <- options[[name]]
      if (is.null(value)) next
      allowed <- c("maxit", if (h0 == "cardioid") "factr" else "reltol")
      check_gof_argument_names(value, allowed, paste0("control$", label))
      if (!is.null(value$maxit)) {
        check_integer_argument(value$maxit, paste0("control$", label, "$maxit"),
                               lower = 0L)
      }
    }
  }
}

# Stop unless x is TRUE or FALSE
check_flag <- function(x, name) {
  if (!isTRUE(x) && !isFALSE(x)) {
    stop(name, " must be TRUE or FALSE.", call. = FALSE)
  }
}
# Whether x is a single finite number
is_finite_numeric_scalar <- function(x) {
  is.numeric(x) && is.null(dim(x)) && length(x) == 1L && is.finite(x)
}

# Stop unless x is a single integer between lower and the largest integer
check_integer_argument <- function(x, name, lower = 1L) {
  if (!is_finite_numeric_scalar(x) || x < lower || x > .Machine$integer.max ||
      x != trunc(x)) {
    stop(name, " must be a single integer between ", lower, " and ",
         .Machine$integer.max, ".", call. = FALSE)
  }
}
