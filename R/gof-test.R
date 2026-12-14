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
#' goodness-of-fit tests for distributions on metric spaces (Serrano et al.,
#' 2026). Both tests compare the empirical and null distance profiles of the
#' sample and are calibrated with a multiplier bootstrap.
#'
#' @param data sample, usually a numeric matrix with one observation per row.
#' See \sQuote{Models} for the format of each family.
#' @param h0 null family, a character string. See \sQuote{Models}.
#' @param theta parameters of a simple null, usually a named list. If
#' \code{NULL} (the default), the null is composite and its parameters are
#' estimated. To estimate only some of them, use \code{fixed} (see
#' \sQuote{Advanced options}).
#' @param bootstrap bootstrap method for a composite null: \code{"fast"} (the
#' default, also selected by \code{NULL}) or \code{"reestimated"}. Not used
#' under a simple null. See \sQuote{Details}.
#' @param B number of bootstrap replicates, a positive integer. Defaults to
#' \code{1000}.
#' @param statistics tests to compute: \code{"ks"}, \code{"cvm"} or both (the
#' default).
#' @param seed integer seed for the bootstrap, or \code{NULL} (the default). If
#' supplied, the previous random number generator state is restored on exit.
#' @param n_cores number of cores used to compute the test, a positive
#' integer. Defaults to \code{1}.
#' @param ... model arguments and advanced options, always named. See
#' \sQuote{Models} and \sQuote{Advanced options}.
#' @return An object of class \code{gofmetric_test}: a list whose print method
#' summarizes the model, null hypothesis, sample size, bootstrap and tests. Its
#' components are:
#' \describe{
#'   \item{\code{observed}}{list with the specified or fitted parameters,
#'   \code{theta_hat}. With \code{keep$observed_profiles = TRUE}, it also has
#'   an entry for each test with the \code{empirical_profile} and
#'   \code{theoretical_profile} matrices.}
#'   \item{\code{bootstrap}}{list with:
#'   \describe{
#'     \item{\code{statistics}}{named list with the \code{B} bootstrap
#'     statistics of each test, or \code{NULL} if
#'     \code{keep$bootstrap_statistics = FALSE}.}
#'     \item{\code{B}}{number of replicates.}
#'     \item{\code{multiplier}}{name, mean and standard deviation of the
#'     multiplier distribution.}
#'     \item{\code{requested}, \code{used}}{requested and used bootstrap
#'     methods: \code{"fast"} or \code{"reestimated"} under a composite null,
#'     and \code{"simple null"} under a simple one.}
#'     \item{\code{fallback}, \code{fallback_reason}}{whether the fast
#'     bootstrap fell back to re-estimation, and why (\code{NA} if it did
#'     not).}
#'   }}
#'   \item{\code{inference}}{named list with, for each test:
#'   \describe{
#'     \item{\code{observed}}{observed statistic.}
#'     \item{\code{critical_value}}{bootstrap \eqn{1-\alpha} quantile, computed
#'     with \code{quantile(type = 8)}.}
#'     \item{\code{p_value}}{Monte Carlo p-value
#'     \eqn{(1 + \sum_{b=1}^B \mathbf{1}\{T_b^* \ge T_{\mathrm{obs}}\}) /
#'     (B+1)}, where \eqn{T_{\mathrm{obs}}} is the observed statistic and
#'     \eqn{T_1^*,\ldots,T_B^*} are the bootstrap statistics.}
#'     \item{\code{reject}}{\code{TRUE} if \code{p_value <= alpha}.}
#'   }}
#'   \item{\code{diagnostics}}{list with the sample size \code{n}, the level
#'   \code{alpha}, the null type \code{null_type} and the model name
#'   \code{spec_name}. When they apply, it also has the method and reciprocal
#'   condition number of the information matrix of the fast bootstrap
#'   (\code{vhat_method}, \code{Vhat_rcond}), the score Monte Carlo settings
#'   (\code{derivative_mc_size}, \code{derivative_mc_seed}), and a data frame
#'   with the replicate and message of each refit warning
#'   (\code{bootstrap_fit_warnings}).}
#' }
#' @details The bootstrap reweights the sample with random multipliers, Exp(1) by
#' default, to mimic the null distribution of the statistics. Under a simple
#' null, the parameters are known, so the replicates only reweight the
#' empirical profiles and \code{bootstrap} plays no role; if it is supplied,
#' a message says so. Under a composite null, the replicates must also
#' reproduce the effect of estimating the parameters. \code{"reestimated"}
#' refits the model in each replicate, whereas \code{"fast"} fits it once and
#' replaces the refits with a linear correction, which is much faster. See
#' Serrano et al. (2026) for the definitions and theory.
#'
#' The fast bootstrap needs a regular fit. If the fitted cardioid has
#' \eqn{|\rho| \le 10^{-8}}, or a fitted uniform--beta shape is at most one,
#' \code{gof_test} warns and uses \code{"reestimated"} instead, recording the
#' reason in \code{bootstrap}.
#' @section Models:
#' Below, \eqn{n} is the sample size and \eqn{p} the number of coordinates.
#' Euclidean data must be finite. Spherical data must have rows of equal
#' positive norm, and hyperbolic data rows on the upper sheet with equal
#' negative squared Minkowski norm; both are rescaled to unit radius.
#' Compositions must be strictly positive with equal row sums and are rescaled
#' to sum to one. These equalities are checked up to numerical tolerance. The
#' parameters of a simple null refer to the rescaled data and must match their
#' dimension.
#'
#' \describe{
#'   \item{\code{"normal"}}{Univariate normal. Data are a numeric vector or a
#'   one-column matrix or data frame. Parameters are
#'   \code{list(mu = ..., sigma = ...)}, with standard deviation
#'   \code{sigma > 0}.}
#'   \item{\code{"mvnormal"}}{Multivariate normal. Data are an
#'   \eqn{n \times p} matrix, also when \eqn{p = 1}. Parameters are
#'   \code{list(mu = ..., Sigma = ...)}, with a mean vector of length \eqn{p}
#'   and a positive definite \eqn{p \times p} covariance matrix.}
#'   \item{\code{"restricted_spiked_normal"}}{Normal with covariance
#'   \eqn{I + \lambda uu^\top}, where \eqn{u} is the unit vector in the
#'   direction of the mean. Data are an \eqn{n \times p} matrix. Parameters
#'   are \code{list(theta = ..., lambda = ...)}, with a nonzero mean vector and
#'   \eqn{\lambda > 0}.}
#'   \item{\code{"normal_sigma_Id"}}{Normal with covariance \eqn{\sigma^2 I}.
#'   Data are an \eqn{n \times p} matrix. Parameters are
#'   \code{list(mu = ..., sigma = ...)}, with a mean vector and a scalar
#'   \code{sigma > 0}.}
#'   \item{\code{"vmf"}}{von Mises--Fisher on the sphere
#'   \eqn{S^{p-1}}, \eqn{p \ge 2}. Data are an \eqn{n \times p} matrix.
#'   Parameters are \code{list(mu = ..., kappa = ...)}, with a nonzero
#'   direction and \code{kappa >= 0}, or the natural parameter
#'   \eqn{\kappa\mu} as a numeric vector.}
#'   \item{\code{"vmf_fixed_kappa"}}{von Mises--Fisher with a known
#'   \code{kappa > 0}, passed through \code{...}. Data are as for
#'   \code{"vmf"}. Parameters are \code{list(mu = ...)}; a \code{kappa} in
#'   \code{theta} must equal the one passed.}
#'   \item{\code{"hvmf"}}{Hyperbolic von Mises--Fisher. Data are an
#'   \eqn{n \times p} matrix, \eqn{p \ge 3}, with positive first column.
#'   Parameters are \code{list(mu = ..., kappa = ...)}, with \code{mu} on the
#'   unit upper hyperboloid and \code{kappa > 0}.}
#'   \item{\code{"logistic_gaussian"}}{Gaussian in isometric log-ratio (ilr)
#'   coordinates. Data are an \eqn{n \times D} matrix, \eqn{D \ge 2}.
#'   Parameters are \code{list(mu_ilr = ..., Sigma_ilr = ...)}, with a
#'   positive definite \eqn{(D-1) \times (D-1)} covariance matrix in the ilr
#'   basis below.}
#'   \item{\code{"logistic_gaussian_ar1"}}{Gaussian in the same ilr
#'   coordinates, with AR(1) covariance and unit variances. Parameters are
#'   \code{list(mu_ilr = ..., rho = ...)}, with \eqn{-1 < \rho < 1}. A
#'   composite null requires \eqn{D \ge 3}.}
#'   \item{\code{"cardioid"}}{Spherical cardioid on \eqn{S^2} of positive
#'   integer order \code{k}, passed through \code{...}. Data are an
#'   \eqn{n \times 3} matrix. Parameters are \code{list(mu = ..., rho = ...)},
#'   with a nonzero direction and \code{rho} in \eqn{[-1,1]} for even orders
#'   or \eqn{[0,1]} for odd ones; a \code{k} in \code{theta} must equal the
#'   one passed.}
#'   \item{\code{"small_circle"}}{Small-circle distribution on \eqn{S^2}. Data
#'   are an \eqn{n \times 3} matrix. Parameters are
#'   \code{list(mu = ..., kappa = ..., nu = ...)}, with a nonzero axis,
#'   \code{kappa >= 0} and circle location \code{nu} in \eqn{(-1,1)}. A
#'   negative \code{nu} is reported with the axis reversed and \code{nu}
#'   positive.}
#'   \item{\code{"uniform_beta_mixture"}}{Mixture of the uniform distribution
#'   on \eqn{S^2} and a beta projection law. Data are an \eqn{n \times 3}
#'   matrix. Parameters are
#'   \code{list(mu = ..., weight_uniform = ..., alpha = ..., beta = ...)},
#'   with a nonzero axis, a uniform weight in \eqn{(0,1)} and beta shapes
#'   \code{alpha, beta > 0} (this \code{alpha} is not the significance
#'   level).}
#'   \item{\code{"spherical_time_mixture"}}{Joint model for a position on
#'   \eqn{S^2} and a time in \eqn{(0,1)}. Time follows a two-component beta
#'   mixture with weight \code{w} and shapes \code{alpha1}, \code{beta1},
#'   \code{alpha2}, \code{beta2}. Given time \eqn{u}, the position follows
#'   \eqn{\frac12 SC(e_3, \kappa, \nu(u)) + \frac12 SC(e_3, \kappa, -\nu(u))}
#'   with \eqn{\nu(u) = a + bu \in (0,1)} for \eqn{u \in [0,1]} and \eqn{b < 0}.
#'   Data are \code{list(x = ..., s = ...)}, with an \eqn{n \times 3} matrix
#'   of positions and \eqn{n} times, or an \eqn{n \times 4} matrix with time
#'   in the last column; only the positions are rescaled. The distance is the
#'   average of the geodesic distance divided by \eqn{\pi} and the absolute
#'   time difference. The fitted parameters are
#'   \code{list(beta = list(w, alpha1, beta1, alpha2, beta2),
#'   gamma = list(a, b, kappa))}. Only composite nulls with the fast bootstrap
#'   are supported.}
#' }
#'
#' For both compositional families, the \eqn{j}th ilr coordinate of a
#' \eqn{D}-part composition \eqn{x} is
#' \deqn{\frac{\sum_{i=1}^j \log x_i - j \log x_{j+1}}{\sqrt{j(j+1)}},
#' \qquad j = 1,\ldots,D-1.}
#' @section Advanced options:
#' Pass these options by name through \code{...}. Unnamed, repeated and
#' unknown arguments, including options of other models, are rejected.
#'
#' \describe{
#'   \item{\code{fixed}}{named list fixing either the mean (\code{mu} or
#'   \code{mu_ilr}) or the dispersion (\code{sigma}, \code{Sigma} or
#'   \code{Sigma_ilr}) of a composite \code{"normal"}, \code{"mvnormal"} or
#'   \code{"logistic_gaussian"} null. The other parameter is estimated.}
#'   \item{\code{alpha}}{significance level in \eqn{(0,1)}, applied to each
#'   test separately. Defaults to \code{0.05}.}
#'   \item{\code{multipliers}}{\code{NULL} (the default) for Exp(1)
#'   multipliers, or a list with a function \code{generator(n)} returning
#'   \code{n} finite nonnegative draws, their positive \code{mean} and
#'   \code{sd}, and an optional \code{name}. The bootstrap process is
#'   scaled by \code{mean / sd}. A replicate with all draws zero keeps the
#'   observed fit when re-estimating. A failed refit stops the test.}
#'   \item{\code{keep}}{named logical flags: \code{observed_profiles} (default
#'   \code{FALSE}) keeps the empirical and null profiles, and
#'   \code{bootstrap_statistics} (default \code{TRUE}) keeps the bootstrap
#'   statistics. Neither affects the results or the random number stream.}
#'   \item{\code{distance_type}}{metric for \code{"vmf"},
#'   \code{"vmf_fixed_kappa"}, \code{"cardioid"}, \code{"small_circle"} and
#'   \code{"uniform_beta_mixture"}: \code{"chordal"} (the default) or
#'   \code{"geodesic"}.}
#'   \item{\code{control}}{named list of numerical options. See
#'   \sQuote{Control options}.}
#' }
#' @section Control options:
#' Options are rejected where they do not apply, as stated below.
#' \describe{
#'   \item{\code{progress_bar}}{show a progress bar for the bootstrap?
#'   Defaults to \code{FALSE}.}
#'   \item{\code{derivative_mc_size}, \code{derivative_mc_seed}}{number of
#'   score Monte Carlo draws used by the fast bootstrap correction, a positive
#'   integer, and their integer seed. The size defaults to 10,000 for
#'   \code{"mvnormal"}, \code{"normal_sigma_Id"} and both logistic Gaussian
#'   families, and to 1,000 otherwise. The seed defaults to \code{NULL}, which
#'   continues the bootstrap random number stream. Fast bootstrap, all families
#'   except the vMF and HvMF ones.}
#'   \item{\code{derivative_grid_size}}{grid size of the quadrature used by the
#'   fast bootstrap correction for \code{"vmf"} (odd, at least 17),
#'   \code{"vmf_fixed_kappa"} (odd, at least 33) and \code{"hvmf"} (at least
#'   3). Defaults to 4097.}
#'   \item{\code{profile_l_max}, \code{profile_quad_n}}{Legendre degree, a
#'   nonnegative integer, and quadrature order, a positive integer, of the
#'   null profiles. Defaults to 200 and 400 for \code{"small_circle"}, 150 and
#'   100 for \code{"uniform_beta_mixture"}, and 100 and 400 for the positions
#'   of \code{"spherical_time_mixture"}.}
#'   \item{\code{time_quad_n}}{number of time quadrature nodes for
#'   \code{"spherical_time_mixture"}, at least 2. Defaults to 64.}
#'   \item{\code{theta_start}}{starting parameters of the fit for composite
#'   \code{"cardioid"}, \code{"small_circle"} and
#'   \code{"uniform_beta_mixture"} nulls.}
#'   \item{\code{optim_control}}{\code{optim} settings for composite
#'   \code{"cardioid"}, \code{"small_circle"}, \code{"uniform_beta_mixture"}
#'   and \code{"spherical_time_mixture"} nulls, as
#'   \code{list(observed = list(...), refit = list(optim = list(...)))}.
#'   \code{observed} applies to the fit of the sample and \code{refit} to the
#'   bootstrap refits, which \code{"spherical_time_mixture"} and the fast
#'   \code{"small_circle"} bootstrap do not use. Both accept \code{maxit}, a
#'   nonnegative integer, and \code{factr} for the cardioid (L-BFGS-B) or
#'   \code{reltol} otherwise (BFGS). Uniform--beta refits start from the
#'   observed fit, with \code{maxit = 80} and \code{reltol = 1e-6} by
#'   default.}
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
  explicit_bootstrap <- !missing(bootstrap) && !is.null(bootstrap)
  bootstrap <- match.arg(bootstrap)
  if (h0 == "spherical_time_mixture" && (simple_null || bootstrap != "fast")) {
    stop("The spherical time mixture model requires a composite null and ",
         "bootstrap = 'fast'.", call. = FALSE)
  }
  # A simple null estimates nothing, so both methods reduce to the same
  # multiplier bootstrap
  if (simple_null) {
    if (explicit_bootstrap) {
      message("The fast and re-estimated bootstraps differ only under a ",
              "composite null; a simple null uses the plain multiplier ",
              "bootstrap.")
    }
    bootstrap <- "simple null"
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
