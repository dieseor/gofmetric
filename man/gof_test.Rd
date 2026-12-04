\name{gof_test}
\alias{gof_test}
\title{Goodness-of-fit tests on metric spaces}
\description{
Kolmogorov--Smirnov (KS) and Cramér--von Mises (CvM) goodness-of-fit tests
comparing empirical and null distance profiles, with multiplier bootstrap
calibration (Serrano et al., 2026).
}
\usage{
gof_test(data, h0, theta = NULL, bootstrap = c("fast", "reestimated"),
         B = 1000, statistics = c("ks", "cvm"), seed = NULL, n_cores = 1, ...)
}
\arguments{
  \item{data}{sample, usually a numeric matrix with one observation per row.
    See \sQuote{Models} for family-specific formats.}
  \item{h0}{character string specifying the null family. See \sQuote{Models}.}
  \item{theta}{parameters for a simple null, usually a named list.
    Defaults to \code{NULL} for a composite null or when supplying
    \code{null} through \code{...}.}
  \item{bootstrap}{character string specifying the bootstrap method.
    Defaults to \code{"fast"} for a composite null and
    \code{"reestimated"} for a simple null, also when set to \code{NULL}.}
  \item{B}{number of bootstrap replicates, a positive integer.
    Defaults to \code{1000}.}
  \item{statistics}{character vector containing \code{"ks"}, \code{"cvm"},
    or both (default).}
  \item{seed}{integer random seed, or \code{NULL} (default). If supplied,
    the RNG state is restored on exit.}
  \item{n_cores}{number of bootstrap workers, a positive integer.
    Defaults to \code{1} (serial). At most \code{B} workers and one worker
    per bootstrap block are used.}
  \item{\dots}{named model arguments and options. See \sQuote{Models} and
    \sQuote{Advanced options}.}
}
\details{
For a simple null, \code{"reestimated"} keeps the specified parameters
fixed throughout the bootstrap. The fast bootstrap is available only for
composite nulls. It uses a linear correction for parameter estimation,
whereas \code{"reestimated"} refits
the free parameters using the multiplier weights in each replicate.

See Serrano et al. (2026) for formal definitions of the statistics and the
theory underlying their calibration.

With the default tolerances, the fast method falls back to re-estimation
if the absolute fitted value of \code{rho} is at most \code{1e-8} for a
cardioid or if either fitted beta shape is at most one for a uniform--beta
mixture. The function warns and records the method used and the reason
in \code{bootstrap}.

To compute KS and CvM together with the fast bootstrap, use the
sample-based KS grid. For both tests with a fixed KS grid, use
\code{bootstrap = "reestimated"} where available.
}
\section{Models}{
Write \eqn{n} for the sample size and \eqn{p} for the number of coordinates.
Euclidean data must be finite. Spherical data must have a common positive
radius about the origin. Hyperbolic data must be on the upper sheet with
a common negative squared Minkowski norm. Both are rescaled to their
unit spaces. Compositions must be strictly positive with a common row
sum and are rescaled to sum to one. Equalities are understood up to
numerical tolerance. Parameters for a simple null must match the data
dimension and are specified on the canonical space.

\describe{
  \item{\code{"normal"}}{Univariate normal. Data are a numeric vector or
    a one-column matrix or data frame. Parameters are
    \code{list(mu = ..., sigma = ...)}, with positive standard deviation
    \code{sigma}.}
  \item{\code{"mvnormal"}}{Multivariate normal. Data are a matrix of
    dimension \code{c(n, p)}, including when \code{p = 1}. Parameters are
    \code{list(mu = ..., Sigma = ...)}, with a mean vector of length
    \code{p} and a positive semidefinite covariance matrix of dimension
    \code{c(p, p)}.}
  \item{\code{"restricted_spiked_normal"}}{Normal with covariance
    \eqn{I + \lambda uu^\top}{I + lambda u u^T}, where \eqn{u} is the unit
    vector in the direction of the mean. Data are a matrix of dimension
    \code{c(n, p)}. Parameters are \code{list(theta = ..., lambda = ...)},
    with a nonzero mean vector and \eqn{\lambda > 0}. The mean can also be
    named \code{mu}.}
  \item{\code{"normal_sigma_Id"}}{Normal with covariance
    \eqn{\sigma^2 I}{sigma^2 I}. Data are a matrix of dimension \code{c(n, p)}.
    Parameters are \code{list(mu = ..., sigma = ...)}, with a mean vector
    and a positive scalar \code{sigma}.}
  \item{\code{"vmf"}}{von Mises--Fisher on the \eqn{(p-1)}-sphere
    with \code{p >= 2}. Data are an \eqn{n \times p}{n by p} matrix.
    Use \code{list(mu = ..., kappa = ...)} with nonzero direction and
    nonnegative concentration, or supply the natural parameter
    \eqn{\kappa\mu}{kappa times the unit direction} as a numeric vector or
    \code{list(xi = ...)}.}
  \item{\code{"vmf_fixed_kappa"}}{von Mises--Fisher with fixed positive
    \code{kappa} supplied through \code{...}. Data are as for \code{"vmf"}.
    Use \code{list(mu = ...)} for a simple null. Any \code{kappa} in
    \code{theta} must agree with the argument.}
  \item{\code{"hvmf"}}{Hyperbolic von Mises--Fisher. Data are an
    \eqn{n \times p}{n by p} matrix with \code{p >= 3} and positive
    first coordinate. Use \code{list(mu = ..., kappa = ...)} with
    \code{mu} on the unit upper hyperboloid and positive \code{kappa}.}
  \item{\code{"logistic_gaussian"}}{Gaussian in isometric log-ratio (ilr)
    coordinates. Data are an \eqn{n \times D}{n by D} matrix with
    \code{D >= 2}. Use \code{list(mu_ilr = ..., Sigma_ilr = ...)} with
    a positive semidefinite covariance matrix of dimension
    \code{c(D - 1, D - 1)} in the ilr basis below.}
  \item{\code{"logistic_gaussian_ar1"}}{Gaussian in ilr coordinates with AR(1)
    covariance and unit marginal variances, in the same ilr basis as
    \code{"logistic_gaussian"}. Specify
    \code{list(mu_ilr = ..., rho = ...)} with \eqn{-1 < \rho < 1}.
    A composite null requires \code{D >= 3}.}
  \item{\code{"cardioid"}}{Spherical cardioid. Data are a matrix of dimension
    \code{c(n, p)}
    with \code{p >= 2}. Pass the positive integer order \code{k} through \code{...}.
    Use \code{list(mu = ..., rho = ...)} with a nonzero direction and
    \code{rho} in \eqn{[-1,1]} for even orders or \eqn{[0,1]} for odd orders.
    If \code{theta} also contains \code{k}, it must agree with the argument.
    The fast linear correction is available for three coordinates and orders
    1 through 4. Use \code{"reestimated"} outside this range.}
  \item{\code{"small_circle"}}{Small-circle distribution on the two-dimensional
    sphere. Data are a matrix of dimension \code{c(n, 3)}. Parameters are
    \code{list(mu = ..., kappa = ..., nu = ...)} with a nonzero axis,
    nonnegative concentration, and circle location \code{nu} in \eqn{(-1,1)}.
    A negative \code{nu} is represented by reversing the axis and changing
    the sign of \code{nu}.}
  \item{\code{"uniform_beta_mixture"}}{Mixture of a uniform distribution on
    the two-dimensional sphere and a beta projection law. Data are a matrix of
    dimension \code{c(n, 3)}. Parameters are
    \code{list(mu = ..., weight_uniform = ..., alpha = ..., beta = ...)}
    with a nonzero axis, a uniform weight in \eqn{(0,1)}, and positive beta
    shapes. Here \code{theta$alpha} is a shape parameter.}
  \item{\code{"spherical_time_mixture"}}{Joint model with a two-component
    beta mixture for time and a conditional symmetric small-circle mixture for
    position on the two-dimensional sphere, with a shared time regression.
    The metric averages geodesic distance divided by \eqn{\pi}{pi}
    and absolute time difference.
    Use \code{list(x = ..., s = ...)} with an \eqn{n \times 3}{n by 3}
    matrix of positions and \eqn{n} times in \eqn{(0,1)}, or a matrix with
    time in the fourth column. The common-radius condition applies to
    positions. Only composite nulls with the fast bootstrap are supported.}
}

For both compositional families, the \eqn{j}th ilr coordinate of a
\eqn{D}-component composition \eqn{x} is
\deqn{
  \frac{\sum_{i=1}^j \log x_i - j \log x_{j+1}}{\sqrt{j(j+1)}},
  \qquad j = 1,\ldots,D-1.
}{
  (sum(log(x[1:j])) - j * log(x[j + 1])) / sqrt(j * (j + 1)),
  for j = 1, ..., D - 1.
}
}
\section{Advanced options}{
Supply these options through \code{...} using complete, unique names
accepted by the selected model. Unnamed, duplicated and unknown arguments
are rejected.

\describe{
  \item{\code{null}}{Use \code{theta} or \code{list(type = "simple", theta = ...)}
    for a simple null. For composite normal, multivariate normal and
    logistic Gaussian nulls, use \code{list(type = "composite", fixed = ...)}
    to fix either the mean (\code{mu} or \code{mu_ilr}) or dispersion
    (\code{sigma}, \code{Sigma} or \code{Sigma_ilr}, as appropriate).
    The other parameter is fitted. Logistic Gaussian also accepts
    \code{mu} and \code{Sigma} for the ilr parameters. Duplicate names
    for the same parameter must agree.}
  \item{\code{alpha}}{nominal significance level in \eqn{(0,1)}, defaulting
    to 0.05. The level is applied separately to each requested test.}
  \item{\code{multipliers}}{defaults to \code{NULL}, for mean-one
    exponential weights. A custom list supplies \code{generator(n)}
    returning \eqn{n} finite nonnegative weights, positive finite
    \code{mean} and \code{sd}, and optionally \code{name}. An all-zero
    draw is kept as a zero weighted measure and uses \code{theta_hat}
    when a composite null would otherwise be refitted.}
  \item{\code{ks_grid}}{KS centers and radii. By default (\code{NULL} or
    \code{list(mode = "sample_points_unique_distances")}), use sample centers
    and their distinct observed distances. For a fixed grid, supply
    \code{list(omega_grid = ..., t_grid = ...)} (optionally \code{mode = "fixed"}).
    Use one center per row, or a numeric vector for the univariate normal.
    Centers must satisfy the geometry and dimensions of the data. Use the
    original observation scale or unit scale for the entire grid, up to
    numerical tolerance. In the product space
    this applies to positions, and center times must be in \eqn{(0,1)}.
    Supply a nonempty numeric vector of nonnegative radii without
    missing values, in the units of the canonical metric.}
  \item{\code{keep}}{named logical flags for retaining
    \code{observed_profiles} (empirical and null, default \code{FALSE}),
    \code{bootstrap_statistics} (default \code{TRUE}) and
    \code{bootstrap_thetas} (effective composite re-estimation only,
    default \code{FALSE}). Omitted flags take their defaults.
    Retention has no effect on inference or the RNG state.}
  \item{\code{distance_type}}{character string specifying the metric. For
    \code{"vmf"}, \code{"vmf_fixed_kappa"},
    \code{"cardioid"}, \code{"small_circle"} and \code{"uniform_beta_mixture"},
    choose \code{"chordal"} (the default) or \code{"geodesic"}.}
  \item{\code{distance_profile_backend}}{profile evaluator. Use \code{"r"}
    for any family or \code{"cpp"} for the univariate normal and spherical
    time mixture. Defaults to \code{"cpp"} for the spherical time mixture
    and \code{"r"} otherwise.}
  \item{\code{control}}{named list of applicable numerical and execution
    options (default \code{NULL}). Rescue options apply if the corresponding
    rescue is used. See \sQuote{Control options}.}
}

The package uses numerical integration for vMF and HvMF profiles, and
Legendre expansions for Small Circle and uniform--beta profiles.
}
\section{Control options}{
\describe{
  \item{\code{progress_bar}, \code{bootstrap_chunk_size}}{
    \code{progress_bar} shows bootstrap progress (default \code{FALSE}).
    \code{bootstrap_chunk_size} is a positive integer giving replicates
    per block (default chosen by the bootstrap method).}
  \item{\code{observed_profile_n_cores}, \code{fast_multiplier_cache_corrections},
    \code{fast_multiplier_backend}, \code{fast_multiplier_cvm_block_size}}{
    \code{observed_profile_n_cores} is a positive integer (default one)
    for fast sample-based observed profiles. For the fast correction
    cache, \code{"auto"} follows the route default, and \code{TRUE}
    or \code{FALSE} requests or disables caching where possible.
    \code{fast_multiplier_backend} defaults to \code{"auto"}. Use
    \code{"cpp"} on eligible routes or \code{"r"} for R. Statistical
    fallback remains possible. \code{fast_multiplier_cvm_block_size}
    is a positive integer for streamed fast CvM routes that use it,
    with default \code{max(1, floor(n/20))}. Omit it for the joint or C++
    sample-based evaluation.}
  \item{\code{derivative_method}, \code{derivative_mc_size},
    \code{derivative_mc_seed}, \code{derivative_grid_size}}{
    In the fast bootstrap, \code{derivative_method} accepts \code{"auto"}
    (default), \code{"score_mc"} or \code{"quadrature"} for MVN,
    logistic Gaussian, free vMF and HvMF, subject to dimensional restrictions. The default is quadrature for
    vMF and HvMF and score Monte Carlo for MVN and logistic Gaussian.
    Fixed-concentration vMF uses quadrature.
    For score Monte Carlo, \code{derivative_mc_size} is a positive integer.
    It defaults to 10,000 for MVN, both logistic Gaussian families and the
    isotropic normal, and 1,000 elsewhere. The integer
    \code{derivative_mc_seed} defaults to \code{NULL} (bootstrap RNG stream).
    For directional quadrature, \code{derivative_grid_size} defaults to
    4097, with an odd minimum of 17 for vMF (33 with fixed concentration)
    and a minimum of 3 for HvMF.}
  \item{\code{profile_method}, \code{gaussian_quadrature_abs_tol}}{
    \code{profile_method} defaults to \code{"auto"}. MVN and logistic
    Gaussian offer \code{"standard"} and \code{"gaussian_quadrature"}.
    For fast tests the preparation must match the correction (standard with
    score Monte Carlo, Gaussian quadrature with quadrature). Automatic
    selection uses the matching preparation. \code{gaussian_quadrature_abs_tol}
    is positive and defaults to \code{1e-5} for Gaussian quadrature with
    at least two Gaussian coordinates. Directional models accept
    \code{"integral"} where integration is used (\code{"auto"} on the circle).
    Small Circle and uniform--beta also accept \code{"legendre"}.}
  \item{\code{profile_l_max}, \code{profile_quad_n},
    \code{profile_normalization_tol}, \code{time_quad_n}}{
    Legendre degree and quadrature order default to 200 and 400 for
    Small Circle, 150 and 1000 for uniform--beta, and 100 and 400 for the
    spatial part of the spherical time mixture. The degree is nonnegative
    and the order is positive, both integers.
    \code{profile_normalization_tol} is positive and defaults to
    \code{1e-10} for Small Circle and \code{1e-6} for uniform--beta.
    The spherical time mixture uses \code{time_quad_n = 64L} temporal nodes
    by default, with a minimum of two.}
  \item{\code{covariance_tol}, \code{logistic_gaussian_simplex_tol}, \code{hvmf_tol}}{
    Positive finite tolerances. \code{covariance_tol} defaults to
    \code{1e-10} for admissibility and rank in eligible Gaussian profiles.
    Gaussian quadrature uses the full spectrum subject to a relative
    eigenvalue floor. \code{logistic_gaussian_simplex_tol} defaults to
    \code{1e-8} for composition validation. \code{hvmf_tol} defaults to
    \code{1e-10} for HvMF validation and fitting. Distance evaluation
    also requires the canonical hyperboloid check.}
  \item{\code{theta_start}, \code{optim_control}}{
    Optional starting parameters and optimizer settings for a composite
    cardioid, Small Circle, uniform--beta or spherical time mixture (spatial
    fit). \code{theta_start} applies to the observed fit. Set
    \code{optim_control$observed} or \code{optim_control$refit} to lists
    of \code{optim} options. Available refits can be configured separately
    and accept \code{theta_start} for cardioid and Small Circle.
    Uniform--beta refits start from the observed estimate with
    \code{maxit = 80L} and \code{reltol = 1e-6} by default.
    \code{maxit} is a nonnegative integer. Cardioid uses L-BFGS-B
    (\code{factr}, \code{pgtol}). The other fits use BFGS
    (\code{reltol}, \code{abstol}).}
  \item{\code{quadform_control}}{
    Named expert options for Gaussian quadratic-form profiles. These
    options and \code{quadform_method} are unavailable for the isotropic
    normal and for profiles with just one Gaussian coordinate, which
    have analytical solutions. On eligible routes the automatic cascade
    can still use an analytical shortcut or skip Monte Carlo rescue.
    Defaults are
    \code{condition_threshold = 1e4},
    \code{farebrother_eps = 1e-8}, \code{farebrother_maxit = 100000L},
    \code{imhof_epsabs = 1e-8}, \code{imhof_epsrel = 1e-8},
    \code{imhof_limit = 20000L}, \code{imhof_rescue_abserr = 1e-4},
    \code{davies_acc = 1e-4}, \code{davies_lim = 200000L},
    \code{mc_abs_error = 1e-4}, \code{mc_conf_level = 0.95},
    \code{mc_batch_size = 1000000L}, and \code{mc_seed = 20260725L}.
    The Monte Carlo error target is the maximum interval half-width
    used in the stopping rule. The seed applies only to this rescue.}
}

Research profiles also accept \code{"tabulated"} for eligible vMF or
HvMF routes, \code{"legendre"} for vMF on the two-dimensional sphere,
and \code{"integral"} for Small Circle and uniform--beta. Explicit
tabulation requires a route that actually evaluates a table.
\code{profile_grid_size} (default 4097) controls the profile table.
It is an odd integer of at least 17 for vMF and an integer of at
least 3 for HvMF.
\code{vmf_profile_legendre_tail_tol} (default \code{1e-10}) applies
when the vMF Legendre degree is automatic.
\code{quadform_method} defaults to \code{"auto"} and also accepts
\code{"farebrother"}, \code{"imhof"}, \code{"davies"}, and \code{"hbe"}
for applicable Gaussian profiles.
\code{fast_multiplier_vhat_method} accepts \code{"score_outer_product"}
(default) or \code{"numeric_jacobian"} for fast score routes where the
information matrix is configurable.
}
\value{
An object of class \code{gofmetric_test}. Printing it summarizes the model,
null hypothesis, sample size, bootstrap and tests. The five components
are described below.
\describe{
  \item{\code{observed}}{list with fixed or fitted parameters
    (\code{theta_hat}). When retained, the \code{ks} and/or \code{cvm}
    entries contain \code{empirical_profile} and \code{theoretical_profile}
    for the requested tests.}
  \item{\code{bootstrap}}{list with entries:
    \describe{
      \item{\code{statistics}}{numeric vector of length \code{B} per
        requested test, in a named list, or \code{NULL} if discarded.}
      \item{\code{theta_star}}{list of length \code{B} in replicate order
        if \code{keep$bootstrap_thetas} is \code{TRUE} and a composite
        null was re-estimated, including after a fallback. Otherwise
        \code{NULL}.}
      \item{\code{multiplier}, \code{B}}{multiplier name, mean and standard
        deviation in a list, and the number of replicates, respectively.}
      \item{\code{requested}, \code{used}}{requested and effective bootstrap
        methods, as character strings.}
      \item{\code{fallback}, \code{fallback_reason}}{logical flag indicating
        a switch from fast to re-estimated bootstrap, and the reason as a
        character string (\code{NA} if there was no switch).}
    }}
  \item{\code{inference}}{list with a \code{ks} or \code{cvm} entry for each
    requested test:
    \describe{
      \item{\code{observed}}{observed statistic.}
      \item{\code{critical_value}}{bootstrap \eqn{1-\alpha} quantile,
        computed with \code{quantile(type = 8)}.}
      \item{\code{p_value}}{Monte Carlo p-value
        \eqn{(1 + \sum_{b=1}^B \mathbf{1}\{T_b^* \ge T_{\mathrm{obs}}\}) / (B+1)}{(1 + sum(T_b^* >= T_obs)) / (B + 1)},
        where \eqn{T_{\mathrm{obs}}}{T_obs} is the observed statistic and
        \eqn{T_b^*}{T_b^*} is its bootstrap replicate for \eqn{b = 1,\ldots,B}.}
      \item{\code{reject}}{logical flag, \code{TRUE} if
        \code{p_value <= alpha}.}
    }}
  \item{\code{grid}}{KS grid specification, or \code{NULL} if KS was
    not requested.}
  \item{\code{diagnostics}}{records the sample size (\code{n}), significance
    level (\code{alpha}), null type (\code{null_type}), model identifier
    (\code{spec_name}) and profile backend
    (\code{distance_profile_backend_effective}). Fast tests can also report
    the replicate backend (\code{fast_multiplier_backend_effective}),
    derivative method (\code{derivative_method_effective}), information
    matrix method (\code{vhat_method}) and reciprocal condition number
    (\code{Vhat_rcond}). The score Monte Carlo settings are
    \code{derivative_mc_size} and \code{derivative_mc_seed} (if supplied).
    \code{fast_multiplier_cache_corrections_effective} indicates whether
    sample-based corrections were cached. \code{bootstrap_fit_warnings}
    gives the indices and messages of refits that warned.
    Research builds also report the following details when available:
    \describe{
      \item{Preparation and fusion}{\code{lightweight_ks_prep} and
        \code{lightweight_cvm_prep} for the respective statistics.
        Joint tests record \code{shared_sample_ks_cvm_cache}, and either
        \code{fast_multiplier_fuse_ks_cvm_effective} or
        \code{reestimated_fuse_ks_cvm_effective}, according to the method used.}
      \item{Fast computation}{\code{fast_ks_mode}, \code{fast_cvm_mode},
        \code{fast_multiplier_cpp_kernel_effective} when C++ ran,
        \code{sample_correction_cache_bytes} for fast sample-based
        corrections, and \code{shared_sample_correction_cache} when a
        correction cache was materialized for a joint test.}
      \item{Numerical preparation}{\code{derivative_method_selection_source},
        \code{Vhat_eigenvalues}, and \code{score_mean_aux_norm} when
        auxiliary scores were computed. Gaussian derivative quadrature
        reports \code{quadrature_algorithm}, \code{quadrature_abs_tol},
        \code{quadrature_max_terms}, \code{quadrature_max_terms_used},
        \code{quadrature_max_residual_error_estimate},
        \code{quadrature_max_condition_number}, and
        \code{quadrature_max_propagated_error_estimate}.}
      \item{Timing}{\code{common_observed_seconds} covers work up to and
        including multiplier generation and normalization.
        \code{fast_prep_seconds} covers preparation after the fast model
        hook. \code{elapsed_seconds} is time measured by the bootstrap engine.}
    }
    Inapplicable or unavailable fields are omitted. An applicable logical
    flag keeps \code{FALSE} when the operation did not occur.}
}
}
\examples{
# Composite normal null
set.seed(42)
x <- rnorm(40)
fit <- gof_test(x, h0 = "normal", B = 39, seed = 1)
print(fit)
fit$inference$ks$p_value

# Normal simple null
gof_test(data = x, h0 = "normal", theta = list(mu = 0, sigma = 1),
         statistics = "ks", B = 39, seed = 1)$inference$ks$p_value

# Normal composite null with fixed standard deviation
gof_test(data = x, h0 = "normal",
         null = list(type = "composite", fixed = list(sigma = 1)),
         statistics = "ks", B = 39, seed = 1)$inference$ks$p_value

# von Mises--Fisher composite null
set.seed(42)
directions <- rotasym::r_vMF(n = 30, mu = c(0, 0, 1), kappa = 3)
gof_test(data = directions, h0 = "vmf", statistics = "cvm",
         B = 39, seed = 1)$inference$cvm$p_value

# Test data from a bimodal normal mixture
set.seed(42)
component_means <- sample(c(-3, 3), size = 40, replace = TRUE)
x_alt <- rnorm(40, mean = component_means, sd = 0.35)
fit_alt <- gof_test(x_alt, h0 = "normal", B = 39, statistics = "ks", seed = 1)
fit_alt$inference$ks[c("p_value", "reject")]
}
\author{Diego Serrano.}
\references{
Serrano, D., García-Portugués, E. and Van Keilegom, I. (2026).
Goodness-of-fit for distributions on metric spaces.
\emph{arXiv:2609.38158}. \doi{10.48550/arXiv.2609.38158}.
}
