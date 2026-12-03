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
  \item{n_cores}{number of bootstrap workers, a positive integer capped at
    \code{B}. Defaults to \code{1} (serial execution). Workers are forked
    processes on Unix-alikes and a socket cluster on Windows, where each
    worker receives a copy of the prepared bootstrap data. The number of
    workers is also capped by the number of bootstrap blocks.}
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

Joint fast KS and CvM evaluation requires the default sample-based KS
grid and fused evaluation, which is enabled by default. Use
\code{bootstrap = "reestimated"} to compute both statistics with a fixed
KS grid, where the model supports re-estimation.
}
\section{Models}{
Let \eqn{n} be the sample size and \eqn{p} the number of coordinates per
observation. For spherical and hyperbolic models, the intrinsic dimension
is \eqn{p - 1}. Spherical observations must have finite, positive norms
and lie on a common sphere centered at the origin. The relative spread
\code{1 - min(r) / max(r)} of their norms \code{r} must be at most
\code{sqrt(.Machine$double.eps)}. Samples with larger spread are rejected.
Admitted observations are rescaled row by row to unit length. For joint
sunspots data this applies only to the spatial coordinates. Fixed KS centers
are evaluation directions and may have different finite, positive norms.
The parameter lists below specify \code{theta}
for a simple null. Their dimensions must match the data.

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
  \item{\code{"vmf"}}{von Mises--Fisher on a sphere. Data are a matrix of
    dimension \code{c(n, p)}
    with \code{p >= 2}. Chordal and geodesic distances refer to the unit
    sphere. Parameters are \code{list(mu = ..., kappa = ...)} with a
    nonzero
    direction and nonnegative concentration. The natural parameter
    \eqn{\kappa\mu}{kappa times the unit direction} can also be supplied as a
    numeric vector or as \code{list(xi = ...)}. Profiles are available on
    circles and higher-dimensional spheres. The fast bootstrap defaults to
    quadrature in both cases. \code{control = list(derivative_method = "score_mc")}
    selects the score Monte Carlo alternative.}
  \item{\code{"vmf_fixed_kappa"}}{von Mises--Fisher with fixed concentration.
    Data have the same format as for \code{"vmf"}. Pass positive
    \code{kappa} through \code{...} and use \code{list(mu = ...)} for a
    simple null. If \code{theta} also contains \code{kappa}, it must agree with the
    argument. Fast derivatives use quadrature on circles and
    higher-dimensional spheres.}
  \item{\code{"hvmf"}}{Hyperbolic von Mises--Fisher. Data are a matrix of dimension
    \code{c(n, p)} with \code{p >= 3}, on the upper hyperboloid. The first
    coordinate must
    be positive and the squared Minkowski norm must equal minus one up to
    numerical tolerance. Use \code{list(mu = ..., kappa = ...)} with
    \code{mu} on the same hyperboloid and positive \code{kappa}.}
  \item{\code{"logistic_gaussian"}}{Gaussian in isometric log-ratio (ilr)
    coordinates. Data are a matrix of dimension \code{c(n, D)}, with \code{D >= 2}.
    Each row has strictly positive components that sum to one up to
    numerical tolerance. Use
    \code{list(mu_ilr = ..., Sigma_ilr = ...)} with a positive semidefinite
    covariance matrix in the ilr basis below, of dimension \code{c(D - 1, D - 1)}.}
  \item{\code{"logistic_gaussian_ar1"}}{Gaussian in ilr coordinates with AR(1)
    covariance
    and unit marginal variances. Data use the same composition format and
    ilr basis as \code{"logistic_gaussian"}. Specify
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
  \item{\code{"sunspots_joint_time_space"}}{Joint model with a beta mixture
    for time and a time-varying symmetric small-circle mixture for position.
    Data are \code{list(x = ..., s = ...)}
    with a \code{c(n, 3)} matrix \code{x} and a vector \code{s} of
    \code{n} times in \eqn{(0,1)}, or a \code{c(n, 4)} matrix with time
    in the last column. Only a composite null with the fast bootstrap is
    available. The hemispheres share a time regression. If supplied,
    \code{control$hemisphere_regression} must be
    \code{"shared"}.}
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
  \item{\code{null}}{List specifying the null hypothesis. For a simple
    null, supply \code{theta} directly or use
    \code{null = list(type = "simple", theta = ...)}.
    In a composite \code{"normal"}, \code{"mvnormal"} or
    \code{"logistic_gaussian"} null, both the mean and dispersion are
    estimated by default. To fix the mean, supply \code{mu} or
    \code{mu_ilr} in \code{null = list(type = "composite", fixed = ...)}
    and the scale or covariance is estimated. To estimate the mean, fix
    \code{sigma}, \code{Sigma} or \code{Sigma_ilr}, respectively.
    Logistic Gaussian also accepts \code{mu} and \code{Sigma} as aliases
    for the corresponding ILR parameters. If both aliases for one
    parameter are supplied, they must agree. To fix both the mean and
    dispersion, specify a simple null.}
  \item{\code{alpha}}{nominal significance level in \eqn{(0,1)}, defaulting
    to 0.05. The level is applied separately to each requested test.}
  \item{\code{multipliers}}{multiplier specification. Defaults to \code{NULL},
    for exponential multipliers of mean one.
    A custom list contains a \code{generator(n)} function, positive finite
    \code{mean} and \code{sd}, and optionally a \code{name}. Each call to the
    generator must return \code{n} finite, nonnegative weights. An
    all-zero draw defines the zero weighted empirical measure and is used
    to evaluate the centered bootstrap process. In the re-estimated
    composite bootstrap, it uses \code{theta_hat} in place of a weighted
    refit. The draw is kept in its original position.}
  \item{\code{ks_grid}}{list specifying the KS grid. Defaults to \code{NULL},
    which uses each sample point as a center and
    the distinct observed distances from that center as radii.
    Alternatively, specify \code{mode = "sample_points_unique_distances"}
    without centers or radii. To use a fixed KS grid, supply
    \code{list(omega_grid = ..., t_grid = ...)} with optional
    \code{mode = "fixed"}. These are the only recognized field names.
    Use a matrix with one center per row (or a numeric vector for
    \code{"normal"}). Centers must have finite coordinates and match the
    model's data space. Radii must be a nonempty numeric vector of
    nonnegative values without missing entries.}
  \item{\code{keep}}{named list of logical flags.
    \code{observed_profiles} retains the observed empirical and theoretical
    profiles (default \code{FALSE}). \code{bootstrap_statistics} retains
    the replicate statistics (default \code{TRUE}).
    \code{bootstrap_thetas} retains the parameters of an effective
    re-estimated composite bootstrap (default \code{FALSE}).
    Omitted flags take their defaults, as do all flags when \code{keep}
    is omitted, \code{NULL}, or an empty list. These flags affect retention
    only and leave the calculations, inference and RNG state unchanged.}
  \item{\code{distance_type}}{character string specifying the metric. For
    \code{"vmf"}, \code{"vmf_fixed_kappa"},
    \code{"cardioid"}, \code{"small_circle"} and \code{"uniform_beta_mixture"},
    choose \code{"chordal"} (the default) or \code{"geodesic"}.}
  \item{\code{distance_profile_backend}}{character string selecting the
    profile evaluation backend. Choose \code{"r"} for any family
    or \code{"cpp"} for \code{"normal"} and \code{"sunspots_joint_time_space"}.
    The default is \code{"r"} except for sunspots, which defaults to
    \code{"cpp"}. Supply this option directly through \code{...}.}
  \item{\code{control}}{Named list of numerical and execution options,
    or \code{NULL}. Option names must be complete, recognized and unique.
    An explicit option must apply to the model and computational route.
    Options for an eligible numerical rescue can be supplied even if the
    rescue is not needed. See \sQuote{Control options}.}
}

The package uses numerical integration for vMF and HvMF profiles, and
Legendre expansions for Small Circle and uniform--beta profiles.
}
\section{Control options}{
\describe{
  \item{\code{progress_bar}, \code{bootstrap_chunk_size}}{
    Set \code{progress_bar = TRUE} to show bootstrap progress (default
    \code{FALSE}). Supply a positive integer chunk size to partition
    replications in the effective bootstrap. The default uses the current
    method's automatic partition.}
  \item{\code{observed_profile_n_cores}, \code{fast_multiplier_backend},
    \code{fast_multiplier_cache_corrections}, \code{fast_multiplier_cvm_block_size}}{
    Fast bootstrap execution options. The observed-profile worker count
    defaults to one and applies to sample-based observed profiles.
    The replication backend defaults to the automatic policy (\code{"auto"})
    that uses C++ where eligible and R otherwise. An explicit \code{"cpp"}
    requires an eligible fast route; \code{"r"} selects R. A statistical
    fallback to re-estimation can still occur. For correction caching,
    \code{"auto"} uses the route's default policy. Specify \code{TRUE} or
    \code{FALSE} to request or disable caching where possible. The default
    CvM correction block size is \code{max(1, floor(n/20))} in
    routes that use it, such as streamed CvM evaluated on its own in R.
    Omit this option for the fused or C++ sample-based kernel.}
  \item{\code{derivative_method}, \code{derivative_mc_size},
    \code{derivative_mc_seed}, \code{derivative_grid_size}}{
    Fast bootstrap correction. \code{"auto"} uses \code{"quadrature"}
    for vMF and HvMF, and \code{"score_mc"} for the other models.
    MVN, logistic Gaussian, vMF and HvMF offer both methods, subject to
    dimensional restrictions. Fixed-concentration vMF uses quadrature.
    The auxiliary sample size defaults to 10,000 for MVN, logistic Gaussian,
    logistic Gaussian AR(1) and the isotropic normal, and 1,000 for the
    other score routes. The optional auxiliary seed defaults to \code{NULL},
    so simulation continues the bootstrap RNG stream. These two options
    apply only to \code{"score_mc"}. For directional quadrature,
    \code{derivative_grid_size} defaults to 4097, and must be an odd
    integer of at least 17 for vMF (33 with fixed concentration), or an
    integer of at least 3 for HvMF. For circular vMF, the grid size is
    the number of angular partition points for composite Gauss--Legendre
    quadrature after removing the endpoint singularity.}
  \item{\code{profile_method}, \code{gaussian_quadrature_abs_tol}}{
    The default \code{"auto"} preserves the model's profile preparation.
    For MVN and logistic Gaussian use \code{"standard"} or
    \code{"gaussian_quadrature"}. For a fast test, the profile preparation
    must match the correction: standard with score Monte Carlo, Gaussian
    quadrature with the quadrature correction. With automatic profile
    selection the matching preparation is selected. The Gaussian quadrature
    tolerance defaults to \code{1e-5} and applies only with at least two
    Gaussian coordinates. The univariate preparation uses a closed form.
    Directional models accept
    \code{"integral"} where the profile uses integration (use \code{"auto"}
    for the circular evaluator). Small circle and uniform--beta profiles
    accept \code{"legendre"}.}
  \item{\code{profile_l_max}, \code{profile_quad_n},
    \code{profile_normalization_tol}, \code{time_quad_n}}{
    Legendre degree and quadrature order default respectively to
    200 and 400 for small circle, 150 and 1000 for uniform--beta,
    and 100 and 400 for the spatial profiles of joint sunspots.
    The degree-zero normalization check uses a tolerance of \code{1e-10}
    for small circle and \code{1e-6} for uniform--beta.
    Joint sunspots uses \code{time_quad_n = 64L} by default in the
    temporal quadrature and requires at least two nodes.}
  \item{\code{covariance_tol}, \code{logistic_gaussian_simplex_tol},
    \code{hvmf_tol}}{
    Positive finite tolerances. The absolute covariance eigenvalue
    tolerance defaults to \code{1e-10} in Gaussian profiles that use it.
    It controls covariance admissibility and the rank used by the
    standard profile. Gaussian quadrature evaluates the full covariance
    spectrum subject to a separate relative eigenvalue floor. Logistic Gaussian composition validation uses
    \code{1e-8}. \code{hvmf_tol} defaults to \code{1e-10} for HvMF
    model validation and fitting. The distance calculation applies its
    own hyperboloid check with tolerance \code{1e-12}.}
  \item{\code{theta_start}, \code{optim_control}}{
    Use \code{control$theta_start} for the starting parameter of the
    observed fit and \code{control$optim_control} for optimizer settings of a
    composite cardioid, small circle, uniform--beta or joint sunspots null.
    Supply a list with entries \code{observed} (an options list for
    \code{optim}) or \code{refit} (a list with \code{optim} options
    and, for cardioid and small circle, an optional \code{theta_start}).
    Refits are configurable only when the procedure can re-estimate the
    model. An observed override does not replace the refit defaults. In
    uniform--beta refits, the starting point is the observed estimate,
    with \code{maxit = 80L} and \code{reltol = 1e-6} unless overridden.
    The joint sunspots options apply to the spatial fit. In either
    phase, \code{maxit} must be a nonnegative integer. Cardioid uses
    L-BFGS-B, which takes \code{factr} and \code{pgtol} in place of
    \code{reltol} and \code{abstol}. The other public fits use BFGS,
    which does not take \code{factr} or \code{pgtol}.}
  \item{\code{quadform_control}}{
    Named expert options for Gaussian quadratic-form profiles. These
    options and \code{quadform_method} are unavailable for the isotropic
    normal and for profiles with just one Gaussian coordinate, which
    have analytical solutions. On eligible routes the automatic cascade
    can still use an analytical shortcut or skip Monte Carlo rescue.
    Its defaults are as follows.
    \code{condition_threshold = 1e4},
    \code{farebrother_eps = 1e-8}, \code{farebrother_maxit = 100000L},
    \code{imhof_epsabs = 1e-8}, \code{imhof_epsrel = 1e-8},
    \code{imhof_limit = 20000L}, \code{imhof_rescue_abserr = 1e-4},
    \code{davies_acc = 1e-4}, \code{davies_lim = 200000L},
    \code{mc_abs_error = 1e-4}, \code{mc_conf_level = 0.95},
    \code{mc_batch_size = 1000000L}, and \code{mc_seed = 20260725L}.
    The Monte Carlo error target is the maximum interval half-width
    used in the stopping rule; the seed applies only to this rescue.}
}

Research profiles also accept \code{"tabulated"} for eligible vMF or
HvMF routes, \code{"legendre"} for vMF on the two-dimensional sphere,
and \code{"integral"} for Small Circle and uniform--beta. Explicit
tabulation requires a route that actually evaluates a table.
\code{profile_grid_size} (default 4097) controls the profile table
independently of the derivative grid.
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
A list of class \code{gofmetric_test}. Its \code{print()} method displays a
brief summary of the model, null hypothesis, sample size, bootstrap and test
results. The list has five components:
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
  \item{\code{diagnostics}}{a flat list with \code{n}, \code{alpha},
    \code{null_type}, \code{spec_name}, and the selected profile backend
    (\code{distance_profile_backend_effective}). When the fast bootstrap
    ran, it also records \code{fast_multiplier_backend_effective},
    \code{derivative_method_effective}, \code{vhat_method}, and
    \code{Vhat_rcond}, where computed. For score Monte Carlo it records
    \code{derivative_mc_size} and, if seeded separately,
    \code{derivative_mc_seed}. For fast sample-based corrections,
    \code{fast_multiplier_cache_corrections_effective} reports whether the
    correction cache was materialized, including deterministic corrections
    that require materialization. \code{bootstrap_fit_warnings} gives
    replicate indices and warning messages when refits warned.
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
    An inapplicable or unavailable field is absent. A logical \code{FALSE}
    is retained when the corresponding operation was applicable and did
    not occur. Use \code{bootstrap} for the requested and effective method
    and for fallback information.}
}
}
\examples{
# H0 holds: normal composite null
set.seed(42)
x <- rnorm(n = 40)
fit <- gof_test(data = x, h0 = "normal", B = 39, seed = 1)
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

# H0 does not hold: Student t data tested for normality
set.seed(42)
x_alt <- rt(n = 40, df = 3)
gof_test(data = x_alt, h0 = "normal", B = 39, seed = 1)$inference$ks$p_value
}
\author{Diego Serrano.}
\references{
Serrano, D., García-Portugués, E. and Van Keilegom, I. (2026).
Goodness-of-fit for distributions on metric spaces.
\emph{arXiv:2609.38158}. \doi{10.48550/arXiv.2609.38158}.
}
