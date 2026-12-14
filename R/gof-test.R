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
#' @description Kolmogorov--Smirnov (KS) and Cramér--von Mises (CM)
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
#' @param B positive integer number of bootstrap replicates. Defaults to \code{1000}.
#' @param statistics \code{"ks"} (KS), \code{"cvm"} (CM) or both (default).
#' @param seed integer seed, or \code{NULL} (default). If supplied, the random
#' number generator state is restored on exit.
#' @param n_cores positive integer number of cores. Defaults to \code{1}.
#' @param ... model arguments and advanced options. See \sQuote{Models} and
#' \sQuote{Advanced options}.
#' @return An object of class \code{gofmetric_test}, a list with:
#' \describe{
#'   \item{\code{observed}}{\code{theta_hat}, the specified or fitted
#'   parameters, and, if \code{keep$observed_profiles = TRUE}, the
#'   \eqn{n \times n}{n x n} \code{empirical_profile} and
#'   \code{theoretical_profile} matrices of each test, whose \eqn{(i,j)} entry
#'   is the profile centered at \eqn{X_i} evaluated at
#'   \eqn{d(X_i,X_j)}{d(X_i, X_j)}.}
#'   \item{\code{bootstrap}}{\code{statistics}, a list with the \code{B}
#'   bootstrap statistics of each test (\code{NULL} if
#'   \code{keep$bootstrap_statistics = FALSE}); \code{B}; \code{multiplier},
#'   the name, mean and standard deviation of the multipliers;
#'   \code{requested} and \code{used}, the requested and the applied bootstrap
#'   methods (\code{"simple null"} under a simple null); \code{fallback},
#'   logical indicating whether the fast bootstrap was replaced by
#'   re-estimation; and \code{fallback_reason}, reason for the switch
#'   (\code{NA} otherwise).}
#'   \item{\code{inference}}{for each test, the \code{observed} statistic
#'   \eqn{T_n}, the bootstrap \eqn{1-\alpha} quantile \code{critical_value}
#'   (\code{quantile(type = 8)}), the \code{p_value}
#'   \eqn{\{1 + \sum_{b=1}^B 1(T_{n,b}^* \ge T_n)\}/(B+1)}{(1 + #{b : T*_{n,b} >= T_n}) / (B + 1)},
#'   and \code{reject}, equal to \code{p_value <= alpha}.}
#'   \item{\code{diagnostics}}{\code{n}, \code{alpha}, \code{null_type}
#'   (\code{"simple"} or \code{"composite"}), \code{spec_name} and, where
#'   applicable, \code{vhat_method}, how the information matrix
#'   \eqn{\hat V}{V-hat} of the fast correction was computed, and
#'   \code{Vhat_rcond}, its reciprocal condition number,
#'   \code{derivative_mc_size}, \code{derivative_mc_seed} and
#'   \code{bootstrap_fit_warnings}, a data frame with the replicate and message
#'   of each warning raised by a bootstrap refit.}
#' }
#' @details Let \eqn{X_1,\ldots,X_n} be a sample of \eqn{X \sim \mu}{X ~ mu} on a
#' separable metric space \eqn{(\Omega,d)}{(Omega, d)}. The distance profile
#' of \eqn{\mu} at \eqn{\omega \in \Omega}{omega in Omega} is
#' \eqn{F_\omega^\mu(t) = P\{d(\omega,X) \le t\}}{F_omega^mu(t) = P(d(omega, X) <= t)},
#' \eqn{t \ge 0}, and \eqn{F_{n,\omega}^\mu}{F_{n,omega}^mu} is its
#' empirical counterpart. Let
#' \deqn{\mathbb{G}_{n,\mu}^{\mu_0}(\omega,t) = \sqrt{n}\,\{F_{n,\omega}^\mu(t) - F_\omega^{\mu_0}(t)\},}{G_{n,mu}^{mu_0}(omega, t) = sqrt(n) (F_{n,omega}^mu(t) - F_omega^{mu_0}(t)),}
#' where \eqn{\mu_0}{mu_0} is the null distribution, replaced by the fitted
#' \eqn{\mu_{\hat\theta}}{mu_{theta-hat}} under a composite null. The
#' statistics are
#' \deqn{\displaystyle T_n^{\mathrm{KS}} = \max_{1 \le i,j \le n} |\mathbb{G}_{n,\mu}^{\mu_0}(X_i, d(X_i,X_j))|, \qquad
#' T_n^{\mathrm{CM}} = \frac{1}{n^2} \sum_{i,j=1}^n \mathbb{G}_{n,\mu}^{\mu_0}(X_i, d(X_i,X_j))^2.}{T_n^KS = max_{1 <= i,j <= n} |G_{n,mu}^{mu_0}(X_i, d(X_i, X_j))|,
#' T_n^CM = n^(-2) sum_{i,j=1}^n G_{n,mu}^{mu_0}(X_i, d(X_i, X_j))^2.}
#' See Serrano et al. (2026) for the definitions and theory.
#'
#' Under a simple null, the choice of bootstrap method is irrelevant. Under a
#' composite null, \code{"reestimated"} re-estimates the parameters and
#' evaluates the corresponding distance profiles in each bootstrap replicate.
#' \code{"fast"} avoids both operations through a first-order correction whose
#' coefficients are computed only once. Re-estimation may be preferable when
#' this correction is numerically unstable.
#' @section Models:
#' Unless stated otherwise, \code{data} is a matrix with one observation per
#' row, and \code{theta} contains the parameters
#' listed below. Spherical and hyperbolic data must have a common radius and
#' compositions a common sum; they are rescaled to one, and \code{theta}
#' refers to the rescaled data. The normal families use the Euclidean
#' distance. On \eqn{\mathbb{S}^q}{S^q}, \eqn{d} is the chordal distance
#' \eqn{\|x-y\|}{||x - y||} or the geodesic distance
#' \eqn{\arccos(x^\top y)}{arccos(x'y)} (see \code{distance_type}).
#'
#' \describe{
#'   \item{\code{"normal"}}{\eqn{\mathcal{N}(\mu,\sigma^2)}{N(mu, sigma^2)},
#'   \eqn{\sigma > 0}{sigma > 0}; \code{data} is a vector or a one-column
#'   matrix or data frame. Parameters \code{mu}, \code{sigma}.}
#'   \item{\code{"mvnormal"}}{\eqn{\mathcal{N}_q(\mu,\Sigma)}{N_q(mu, Sigma)}
#'   on \eqn{R^q}, with \eqn{\Sigma}{Sigma} positive definite. Parameters
#'   \code{mu}, \code{Sigma}.}
#'   \item{\code{"restricted_spiked_normal"}}{\eqn{\mathcal{N}_q(\theta, I_q +
#'   \lambda\theta\theta^\top/\|\theta\|^2)}{N_q(theta, I_q + lambda theta
#'   theta' / ||theta||^2)}, with \eqn{\theta \ne 0}{theta != 0} and
#'   \eqn{\lambda > 0}{lambda > 0}. Parameters \code{theta}, \code{lambda}.}
#'   \item{\code{"normal_sigma_Id"}}{\eqn{\mathcal{N}_q(\mu,\sigma^2 I_q)}{N_q(mu, sigma^2 I_q)},
#'   \eqn{\sigma > 0}{sigma > 0}. Parameters \code{mu}, \code{sigma}.}
#'   \item{\code{"vmf"}}{\eqn{\mathrm{vMF}(\mu,\kappa)}{vMF(mu, kappa)} on
#'   \eqn{\mathbb{S}^q \subset R^{q+1}}{S^q in R^(q+1)}, \eqn{q \ge 1}, with
#'   \eqn{\mu \in \mathbb{S}^q}{mu in S^q} and \eqn{\kappa \ge 0}{kappa >= 0}.
#'   Parameters \code{mu}, \code{kappa}.}
#'   \item{\code{"vmf_fixed_kappa"}}{von Mises--Fisher with known
#'   \eqn{\kappa > 0}{kappa > 0}, passed through \code{...} as \code{kappa}.
#'   Parameter \code{mu}.}
#'   \item{\code{"hvmf"}}{\eqn{\mathrm{HvMF}(\mu,\kappa)}{HvMF(mu, kappa)} on the
#'   upper sheet of the hyperboloid,
#'   \eqn{\mathbb{H}^q = \{x \in R^{q+1}: (x,x) = -1,\ x_1 > 0\}}{H^q = {x in R^(q+1): (x, x) = -1, x_1 > 0}},
#'   \eqn{q \ge 2}, where \eqn{(x,y) = -x_1y_1 + \sum_{i=2}^{q+1} x_iy_i}{(x, y) = -x_1 y_1 + sum_{i=2}^{q+1} x_i y_i}
#'   is the Minkowski product, with the geodesic distance
#'   \eqn{d(x,y) = \mathrm{arccosh}\{-(x,y)\}}{d(x, y) = arccosh(-(x, y))},
#'   \eqn{\mu \in \mathbb{H}^q}{mu in H^q} and \eqn{\kappa > 0}{kappa > 0}.
#'   Parameters \code{mu}, \code{kappa}.}
#'   \item{\code{"logistic_gaussian"}}{\eqn{\mathrm{LG}(\mu,\Sigma)}{LG(mu, Sigma)} on the
#'   simplex \eqn{\Delta^q \subset R^{q+1}}{Delta^q in R^(q+1)}, \eqn{q \ge 1}:
#'   \eqn{\mathrm{ilr}(X) \sim \mathcal{N}_q(\mu,\Sigma)}{ilr(X) ~ N_q(mu, Sigma)},
#'   with \eqn{\Sigma}{Sigma} positive definite and \eqn{\mathrm{ilr}}{ilr}
#'   given below. The distance is the Aitchison distance
#'   \eqn{d(x,y) = \|\mathrm{ilr}(x) - \mathrm{ilr}(y)\|}{d(x, y) = ||ilr(x) - ilr(y)||}.
#'   Compositions must be strictly positive. Parameters \code{mu_ilr},
#'   \code{Sigma_ilr}.}
#'   \item{\code{"logistic_gaussian_ar1"}}{As \code{"logistic_gaussian"}, with
#'   \eqn{\Sigma_{jk} = \rho^{|j-k|}}{Sigma_jk = rho^|j - k|} and
#'   \eqn{\rho \in (-1,1)}{rho in (-1, 1)}. Parameters \code{mu_ilr},
#'   \code{rho}. A composite null requires \eqn{q \ge 2}.}
#'   \item{\code{"cardioid"}}{\eqn{\mathrm{C}_k(\mu,\rho)}{C_k(mu, rho)} on
#'   \eqn{\mathbb{S}^2}{S^2}, with order \eqn{k \ge 1}{k >= 1} passed through
#'   \code{...} as \code{k}. Parameters \code{mu}, \code{rho}, with
#'   \eqn{\mu \in \mathbb{S}^2}{mu in S^2}, and
#'   \eqn{\rho \in [-1,1]}{rho in [-1, 1]} for even \eqn{k} and
#'   \eqn{[0,1]}{[0, 1]} for odd \eqn{k}. The fast bootstrap falls back to
#'   re-estimation, with a warning, when
#'   \eqn{|\hat\rho| \le 10^{-8}}{|rho-hat| <= 1e-8}.}
#'   \item{\code{"small_circle"}}{\eqn{\mathrm{SC}(\mu,\kappa,\nu)}{SC(mu, kappa, nu)}
#'   on \eqn{\mathbb{S}^2}{S^2}, with \eqn{\mu \in \mathbb{S}^2}{mu in S^2},
#'   \eqn{\kappa \ge 0}{kappa >= 0} and \eqn{\nu \in (-1,1)}{nu in (-1, 1)}.
#'   Parameters \code{mu}, \code{kappa}, \code{nu}.}
#'   \item{\code{"uniform_beta_mixture"}}{\eqn{\mathrm{UB}(\mu,w,\alpha,\beta)}{UB(mu, w, alpha, beta)}:
#'   mixture of the uniform distribution on \eqn{\mathbb{S}^2}{S^2}, with weight
#'   \eqn{w \in (0,1)}{w in (0, 1)}, and a beta projection law about
#'   \eqn{\mu \in \mathbb{S}^2}{mu in S^2}, with shapes
#'   \eqn{\alpha,\beta > 0}{alpha, beta > 0}. Parameters \code{mu},
#'   \code{weight_uniform} (\eqn{w}), \code{alpha}, \code{beta}. The fast
#'   bootstrap falls back to re-estimation, with a warning, when either fitted
#'   beta shape parameter is at most one.}
#'   \item{\code{"spherical_time_mixture"}}{Positions \eqn{X \in \mathbb{S}^2}{X in S^2} and times
#'   \eqn{U \in (0,1)}{U in (0, 1)}. \eqn{U} follows a two-component beta
#'   mixture with weight \eqn{w \in (0,1)}{w in (0, 1)} and shapes
#'   \eqn{\alpha_j,\beta_j > 0}{alpha_j, beta_j > 0}, and
#'   \eqn{X \mid U = u \sim \frac12 \mathrm{SC}(e_3,\kappa,\nu(u)) + \frac12 \mathrm{SC}(e_3,\kappa,-\nu(u))}{X | U = u ~ SC(e_3, kappa, nu(u)) / 2 + SC(e_3, kappa, -nu(u)) / 2},
#'   with \eqn{\kappa > 0}{kappa > 0}, \eqn{b < 0} and
#'   \eqn{\nu(u) = a + bu \in (0,1)}{nu(u) = a + b u in (0, 1)} for
#'   \eqn{u \in [0,1]}{u in [0, 1]}. \code{data} is
#'   \code{list(x = ..., s = ...)}, with \code{s} the times, or an
#'   \eqn{n \times 4}{n x 4} matrix with times in the last column. The
#'   distance is
#'   \eqn{d((x,u),(y,v)) = \arccos(x^\top y)/(2\pi) + |u-v|/2}{d((x, u), (y, v)) = arccos(x'y) / (2 pi) + |u - v| / 2}.
#'   The fit is
#'   \code{list(beta = list(w, alpha1, beta1, alpha2, beta2),
#'   gamma = list(a, b, kappa))}. Requires a composite null and
#'   \code{"fast"}.}
#' }
#'
#' The isometric log-ratio transform \eqn{\mathrm{ilr}: \Delta^q \to R^q}{ilr: Delta^q -> R^q} is
#' \deqn{\displaystyle \mathrm{ilr}_j(x) = \frac{\sum_{k=1}^j \log x_k - j \log x_{j+1}}{\sqrt{j(j+1)}},
#' \qquad j = 1,\ldots,q.}{ilr_j(x) = (sum_{k=1}^j log x_k - j log x_{j+1}) / sqrt(j (j + 1)),  j = 1, ..., q.}
#' @section Advanced options:
#' Named arguments in \code{...}:
#' \describe{
#'   \item{\code{fixed}}{named list fixing the mean (\code{mu},
#'   \code{mu_ilr}) or the dispersion (\code{sigma}, \code{Sigma},
#'   \code{Sigma_ilr}) of a composite \code{"normal"}, \code{"mvnormal"} or
#'   \code{"logistic_gaussian"} null; the remaining parameters are
#'   estimated.}
#'   \item{\code{alpha}}{significance level in \eqn{(0,1)}. Defaults to
#'   \code{0.05}.}
#'   \item{\code{multipliers}}{\code{NULL} (default) for Exp(1) multipliers,
#'   or a list with \code{generator}, a function of \code{n} returning
#'   \code{n} finite nonnegative draws, their \code{mean} and \code{sd},
#'   finite and strictly positive, and an optional \code{name}. The bootstrap process is scaled by
#'   \code{mean / sd}.}
#'   \item{\code{keep}}{named list of logical flags controlling whether to
#'   retain the observed distance profiles (\code{observed_profiles}, default
#'   \code{FALSE}) and bootstrap statistics (\code{bootstrap_statistics},
#'   default \code{TRUE}).}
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
#'   of the Monte Carlo sample of the fast correction, except for the normal,
#'   vMF and HvMF families. The size defaults to 10,000 for \code{"mvnormal"},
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
#'   \item{\code{optim_control}}{\code{optim} settings of the composite
#'   \code{"cardioid"}, \code{"small_circle"}, \code{"uniform_beta_mixture"}
#'   and \code{"spherical_time_mixture"} fits, given as
#'   \code{list(observed = list(...), refit = list(optim = list(...)))}:
#'   \code{observed} for the fit to the sample and \code{refit} for the
#'   bootstrap refits. Each list may set \code{maxit} and either \code{factr}
#'   (cardioid, fitted by L-BFGS-B) or \code{reltol} (the others). Refits
#'   occur only under \code{"reestimated"} or after a fallback, so \code{refit}
#'   is not available for \code{"spherical_time_mixture"} or for
#'   \code{"small_circle"} with \code{"fast"}. Uniform--beta refits start from
#'   the observed estimate and default to \code{maxit = 80} and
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
             fast && !directional && h0 != "normal",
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
