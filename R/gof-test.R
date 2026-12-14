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
#' goodness-of-fit tests for distributions on metric spaces, calibrated by a
#' multiplier bootstrap (Serrano et al., 2026).
#'
#' @param data sample. See \sQuote{Models}.
#' @param h0 null family. See \sQuote{Models}.
#' @param theta named list with the parameters of a simple null. If
#' \code{NULL} (default), the null is composite and its parameters are
#' estimated.
#' @param bootstrap \code{"fast"} (default) or \code{"reestimated"}. See
#' \sQuote{Details}.
#' @param B number of bootstrap replicates. Defaults to \code{1000}.
#' @param statistics \code{"ks"}, \code{"cvm"} or both (default).
#' @param seed integer seed, or \code{NULL} (default). If supplied, the random
#' number generator state is restored on exit.
#' @param n_cores number of cores. Defaults to \code{1}.
#' @param ... model arguments and advanced options. See \sQuote{Models} and
#' \sQuote{Advanced options}.
#' @return An object of class \code{gofmetric_test}, a list with:
#' \describe{
#'   \item{\code{observed}}{\code{theta_hat}, the specified or fitted
#'   parameters, and, if \code{keep$observed_profiles = TRUE}, the
#'   \code{empirical_profile} and \code{theoretical_profile} matrices of each
#'   test.}
#'   \item{\code{bootstrap}}{\code{statistics}, the bootstrap statistics of
#'   each test (\code{NULL} if \code{keep$bootstrap_statistics = FALSE});
#'   \code{B}; \code{multiplier}, the name, mean and standard deviation of the
#'   multipliers; \code{requested} and \code{used}, the bootstrap methods
#'   (\code{"simple null"} under a simple null); and \code{fallback} and
#'   \code{fallback_reason}.}
#'   \item{\code{inference}}{for each test, the \code{observed} statistic
#'   \eqn{T}, the bootstrap \eqn{1-\alpha} quantile \code{critical_value}
#'   (\code{quantile(type = 8)}), the \code{p_value}
#'   \eqn{\{1 + \sum_{b=1}^B 1(T_b^* \ge T)\}/(B+1)}{(1 + #{b : T*_b >= T}) / (B + 1)},
#'   and \code{reject}, equal to \code{p_value <= alpha}.}
#'   \item{\code{diagnostics}}{\code{n}, \code{alpha}, \code{null_type},
#'   \code{spec_name} and, where applicable, \code{vhat_method} and
#'   \code{Vhat_rcond} (information matrix of the fast bootstrap),
#'   \code{derivative_mc_size}, \code{derivative_mc_seed} and
#'   \code{bootstrap_fit_warnings}.}
#' }
#' @details Given a sample \eqn{X_1,\ldots,X_n} in a metric space
#' \eqn{(M,d)}, let
#' \deqn{G_n(\omega,t) = \sqrt{n}\,\{F_{n,\omega}(t) - F^0_\omega(t)\},}{G_n(omega, t) = sqrt(n) (F_{n,omega}(t) - F^0_omega(t)),}
#' where \eqn{F_{n,\omega}}{F_{n,omega}} and \eqn{F^0_\omega}{F^0_omega} are
#' the distance profiles \eqn{t \mapsto P\{d(\omega,X) \le t\}}{t -> P(d(omega, X) <= t)}
#' of the empirical distribution and of the specified or fitted null
#' distribution. The statistics are
#' \deqn{\displaystyle \mathrm{KS} = \max_{1 \le i,j \le n} |G_n(X_i, d(X_i,X_j))|, \qquad
#' \mathrm{CvM} = \frac{1}{n^2} \sum_{i,j=1}^n G_n(X_i, d(X_i,X_j))^2.}{KS = max_{1 <= i,j <= n} |G_n(X_i, d(X_i, X_j))|,
#' CvM = n^(-2) sum_{i,j=1}^n G_n(X_i, d(X_i, X_j))^2.}
#' See Serrano et al. (2026) for the definitions and theory.
#'
#' Under a simple null, the choice of bootstrap method is irrelevant. Under a
#' composite null, \code{"reestimated"} re-estimates the parameters and
#' evaluates the corresponding distance profiles in each bootstrap replicate.
#' \code{"fast"} avoids both operations through a first-order correction whose
#' coefficients are computed only once. Re-estimation may be preferable when this correction
#' is numerically unstable. \code{"fast"} switches to \code{"reestimated"},
#' with a warning, for a cardioid fit with \eqn{|\rho| \le 10^{-8}} or a
#' uniform--beta fit with a shape at most one.
#' @section Models:
#' Unless stated otherwise, \code{data} is an \eqn{n \times p}{n x p} matrix
#' with one observation per row, and \code{theta} contains the parameters
#' listed below. Spherical and hyperbolic data must have a common radius and
#' compositions a common sum; they are rescaled to one, and \code{theta}
#' refers to the rescaled data.
#'
#' \describe{
#'   \item{\code{"normal"}}{\eqn{N(\mu,\sigma^2)}; \code{data} is a vector or
#'   a one-column matrix or data frame. Parameters \code{mu}, \code{sigma}.}
#'   \item{\code{"mvnormal"}}{\eqn{N_p(\mu,\Sigma)}. Parameters \code{mu},
#'   \code{Sigma}.}
#'   \item{\code{"restricted_spiked_normal"}}{\eqn{N_p(\theta, I +
#'   \lambda\theta\theta^\top/\|\theta\|^2)}{N_p(theta, I + lambda theta
#'   theta' / ||theta||^2)}, with \eqn{\theta \ne 0}{theta != 0} and
#'   \eqn{\lambda > 0}{lambda > 0}. Parameters \code{theta}, \code{lambda}.}
#'   \item{\code{"normal_sigma_Id"}}{\eqn{N_p(\mu,\sigma^2 I)}. Parameters
#'   \code{mu}, \code{sigma}.}
#'   \item{\code{"vmf"}}{von Mises--Fisher on \eqn{S^{p-1}}, \eqn{p \ge 2}.
#'   Parameters \code{mu}, \code{kappa}.}
#'   \item{\code{"vmf_fixed_kappa"}}{von Mises--Fisher with known
#'   \code{kappa}, passed through \code{...}. Parameter \code{mu}.}
#'   \item{\code{"hvmf"}}{Hyperbolic von Mises--Fisher on the upper sheet of
#'   the hyperboloid in \eqn{R^p}, \eqn{p \ge 3}. Parameters \code{mu},
#'   \code{kappa}.}
#'   \item{\code{"logistic_gaussian"}}{\eqn{N_{D-1}(\mu,\Sigma)} in the ilr
#'   coordinates below, for strictly positive \eqn{D}-part compositions,
#'   \eqn{D \ge 2}. Parameters \code{mu_ilr}, \code{Sigma_ilr}.}
#'   \item{\code{"logistic_gaussian_ar1"}}{As \code{"logistic_gaussian"}, with
#'   \eqn{\Sigma_{jk} = \rho^{|j-k|}}{Sigma_jk = rho^|j - k|}. Parameters
#'   \code{mu_ilr}, \code{rho}. A composite null requires \eqn{D \ge 3}.}
#'   \item{\code{"cardioid"}}{Cardioid on \eqn{S^2} of order \code{k}, passed
#'   through \code{...}. Parameters \code{mu}, \code{rho}, with
#'   \eqn{\rho \in [-1,1]}{rho in [-1, 1]} for even \code{k} and
#'   \eqn{[0,1]}{[0, 1]} for odd \code{k}.}
#'   \item{\code{"small_circle"}}{Small-circle distribution on \eqn{S^2}.
#'   Parameters \code{mu}, \code{kappa}, \code{nu}, with
#'   \eqn{\nu \in (-1,1)}{nu in (-1, 1)}.}
#'   \item{\code{"uniform_beta_mixture"}}{Mixture of the uniform distribution
#'   on \eqn{S^2} and a beta projection law about \code{mu}. Parameters
#'   \code{mu}, \code{weight_uniform} and the beta shapes \code{alpha},
#'   \code{beta}.}
#'   \item{\code{"spherical_time_mixture"}}{Positions on \eqn{S^2} and times in
#'   \eqn{(0,1)}. Times follow a two-component beta mixture and, given time
#'   \eqn{u}, positions follow
#'   \eqn{\frac12 SC(e_3,\kappa,\nu(u)) + \frac12 SC(e_3,\kappa,-\nu(u))}{SC(e_3, kappa, nu(u)) / 2 + SC(e_3, kappa, -nu(u)) / 2},
#'   with \eqn{\nu(u) = a + bu \in (0,1)}{nu(u) = a + b u in (0, 1)} and
#'   \eqn{b < 0}. \code{data} is \code{list(x = ..., s = ...)} or an
#'   \eqn{n \times 4}{n x 4} matrix with times in the last column. The
#'   distance is
#'   \eqn{\{d_{S^2}(x,x')/\pi + |s-s'|\}/2}{(d(x, x') / pi + |s - s'|) / 2},
#'   with \eqn{d_{S^2}}{d} the geodesic distance. The fit is
#'   \code{list(beta = list(w, alpha1, beta1, alpha2, beta2),
#'   gamma = list(a, b, kappa))}. Requires a composite null and
#'   \code{"fast"}.}
#' }
#'
#' The \eqn{j}th ilr coordinate of a \eqn{D}-part composition \eqn{x} is
#' \deqn{\displaystyle \frac{\sum_{i=1}^j \log x_i - j \log x_{j+1}}{\sqrt{j(j+1)}},
#' \qquad j = 1,\ldots,D-1.}{(sum_{i=1}^j log x_i - j log x_{j+1}) / sqrt(j (j + 1)),  j = 1, ..., D - 1.}
#' @section Advanced options:
#' Named arguments in \code{...}:
#' \describe{
#'   \item{\code{fixed}}{named list fixing the mean (\code{mu},
#'   \code{mu_ilr}) or the dispersion (\code{sigma}, \code{Sigma},
#'   \code{Sigma_ilr}) of a composite \code{"normal"}, \code{"mvnormal"} or
#'   \code{"logistic_gaussian"} null.}
#'   \item{\code{alpha}}{significance level. Defaults to \code{0.05}.}
#'   \item{\code{multipliers}}{\code{NULL} (default) for Exp(1) multipliers,
#'   or a list with \code{generator}, a function of \code{n} returning
#'   \code{n} nonnegative draws, their \code{mean} and \code{sd}, and an
#'   optional \code{name}. The bootstrap process is scaled by
#'   \code{mean / sd}.}
#'   \item{\code{keep}}{named list of flags \code{observed_profiles} (default
#'   \code{FALSE}) and \code{bootstrap_statistics} (default \code{TRUE}).}
#'   \item{\code{distance_type}}{\code{"chordal"} (default) or
#'   \code{"geodesic"}, for \code{"vmf"}, \code{"vmf_fixed_kappa"},
#'   \code{"cardioid"}, \code{"small_circle"} and
#'   \code{"uniform_beta_mixture"}.}
#'   \item{\code{control}}{named list of numerical options. See
#'   \sQuote{Control options}.}
#' }
#' @section Control options:
#' \describe{
#'   \item{\code{progress_bar}}{show a bootstrap progress bar? Defaults to
#'   \code{FALSE}.}
#'   \item{\code{derivative_mc_size}, \code{derivative_mc_seed}}{size and seed
#'   of the Monte Carlo sample of the fast correction, except for the vMF and
#'   HvMF families. The size defaults to 10,000 for \code{"mvnormal"},
#'   \code{"normal_sigma_Id"} and the logistic Gaussian families, and to 1,000
#'   otherwise. The default seed, \code{NULL}, continues the bootstrap
#'   stream.}
#'   \item{\code{derivative_grid_size}}{quadrature grid size of the fast
#'   correction for \code{"vmf"} (odd, at least 17), \code{"vmf_fixed_kappa"}
#'   (odd, at least 33) and \code{"hvmf"} (at least 3). Defaults to 4097.}
#'   \item{\code{profile_l_max}, \code{profile_quad_n}}{Legendre degree and
#'   quadrature order of the null profiles. Defaults to 200 and 400 for
#'   \code{"small_circle"}, 150 and 100 for \code{"uniform_beta_mixture"}, and
#'   100 and 400 for \code{"spherical_time_mixture"}.}
#'   \item{\code{time_quad_n}}{number of time quadrature nodes for
#'   \code{"spherical_time_mixture"}. Defaults to 64.}
#'   \item{\code{theta_start}}{starting parameters of composite
#'   \code{"cardioid"}, \code{"small_circle"} and
#'   \code{"uniform_beta_mixture"} fits.}
#'   \item{\code{optim_control}}{\code{list(observed = ..., refit =
#'   list(optim = ...))} with the \code{optim} settings \code{maxit} and
#'   \code{factr} (cardioid) or \code{reltol} (otherwise) of the observed fit
#'   and of the bootstrap refits of composite \code{"cardioid"},
#'   \code{"small_circle"}, \code{"uniform_beta_mixture"} and
#'   \code{"spherical_time_mixture"} nulls. \code{refit} is not available for
#'   \code{"spherical_time_mixture"} or the fast \code{"small_circle"}
#'   bootstrap. Uniform--beta refits default to \code{maxit = 80} and
#'   \code{reltol = 1e-6}.}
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
  # Remove the eigenvalues and eigenvectors used internally to evaluate the
  # distance profiles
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

# Check that the control options are valid for the selected model and
# bootstrap method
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
