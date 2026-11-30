\name{gof_test}
\alias{gof_test}
\title{Goodness-of-fit tests on metric spaces}
\description{
Test a specified distribution or a parametric family using distance profiles.
The Kolmogorov--Smirnov (KS) and Cramér--von Mises (CvM) statistics compare
empirical distance profiles with those under the null. Both tests are
calibrated by multiplier bootstrap.
}
\usage{
gof_test(data, h0, theta = NULL, bootstrap = c("fast", "reestimated"),
         B = 1000, statistics = c("ks", "cvm"), seed = NULL, n_cores = 1, ...)
}
\arguments{
  \item{data}{Sample, usually a numeric matrix with one observation per row.
    See \sQuote{Models} for the format required by each family.}
  \item{h0}{A family name listed under \sQuote{Models}.}
  \item{theta}{Parameters for a simple null, usually as a named list.
    Leave as \code{NULL} for a composite null or to specify \code{null}
    through \code{...}.}
  \item{bootstrap}{Bootstrap method. The default is \code{"fast"} for a composite
    null and \code{"reestimated"} for a simple null. The same defaults
    apply when \code{bootstrap = NULL}.}
  \item{B}{Positive integer number of bootstrap replicates.}
  \item{statistics}{\code{"ks"}, \code{"cvm"}, or both (the default).}
  \item{seed}{Optional random seed. When supplied, the function restores the RNG
    state on exit.}
  \item{n_cores}{Positive integer number of bootstrap workers, capped at
    \code{B}. The default of one runs serially.}
  \item{\dots}{Named model arguments and options described below.}
}
\details{
For a simple null, \code{bootstrap = "reestimated"} runs the multiplier
bootstrap with the supplied parameters held fixed. For a composite null,
\code{"fast"} uses a linear correction for parameter estimation, and
\code{"reestimated"} fits the free parameters again using the multiplier weights
in each replicate.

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
The lists below specify \code{theta} for a simple null. Parameter dimensions
must match the data. For spherical models, observation rows must have
nonzero norm and are rescaled to unit length.

\describe{
  \item{\code{"normal"}}{Univariate normal. Supply a numeric vector or a
    one-column matrix or data frame. Use \code{list(mu = ..., sigma = ...)}
    with a positive standard deviation \code{sigma}.}
  \item{\code{"mvnormal"}}{Multivariate normal. Use a matrix even in dimension
    one. Use \code{list(mu = ..., Sigma = ...)} with a positive semidefinite
    covariance matrix.}
  \item{\code{"restricted_spiked_normal"}}{Normal with covariance
    \eqn{I + \lambda uu^\top}{I + lambda u u^T}, where \eqn{u} is the unit
    vector in the direction of the mean. Use \code{list(theta = ..., lambda = ...)}
    with a nonzero mean and \eqn{\lambda > 0}. The mean can also be named
    \code{mu}.}
  \item{\code{"normal_sigma_Id"}}{Normal with covariance
    \eqn{\sigma^2 I}{sigma^2 I}. Use \code{list(mu = ..., sigma = ...)}
    with a positive scalar \code{sigma}.}
  \item{\code{"vmf"}}{von Mises--Fisher on a sphere. Use at least two coordinates
    per row and specify \code{list(mu = ..., kappa = ...)} with a nonzero
    direction and nonnegative concentration. The natural parameter
    \eqn{\kappa\mu}{kappa times the unit direction} can also be supplied as a
    numeric vector or as \code{list(xi = ...)}. Profiles are available on
    circles and higher-dimensional spheres. The default fast quadrature
    derivatives require at least three coordinates. For circular data,
    use \code{bootstrap = "reestimated"} or set
    \code{control = list(derivative_method = "score_mc")} for the fast method.}
  \item{\code{"vmf_fixed_kappa"}}{von Mises--Fisher with fixed concentration.
    Use the same data format as for \code{"vmf"} and pass a positive
    \code{kappa} through \code{...}. Use \code{list(mu = ...)} for a simple
    null. If \code{theta} also contains \code{kappa}, it must agree with the
    argument. Fast derivatives use quadrature and require at least
    three coordinates.}
  \item{\code{"hvmf"}}{Hyperbolic von Mises--Fisher. Supply at least three
    coordinates per row on the upper hyperboloid. The first coordinate must
    be positive and the squared Minkowski norm must equal minus one up to
    numerical tolerance. Use \code{list(mu = ..., kappa = ...)} with
    \code{mu} on the same hyperboloid and positive \code{kappa}.}
  \item{\code{"logistic_gaussian"}}{Gaussian in isometric log-ratio (ilr)
    coordinates. Each row must have at least two strictly positive components
    that sum to one up to numerical tolerance. Use
    \code{list(mu_ilr = ..., Sigma_ilr = ...)} with a positive semidefinite
    covariance matrix in the ilr basis specified below.}
  \item{\code{"logistic_gaussian_ar1"}}{Use the same composition format and
    ilr basis as for \code{"logistic_gaussian"}. Specify
    \code{list(mu_ilr = ..., rho = ...)} with \eqn{-1 < \rho < 1}.
    The ilr covariance is AR(1) with unit marginal variances. A composite
    null requires at least three components per composition.}
  \item{\code{"cardioid"}}{Spherical cardioid. Use at least two coordinates
    per row and pass the positive integer order \code{k} through \code{...}.
    Use \code{list(mu = ..., rho = ...)} with a nonzero direction and
    \code{rho} in \eqn{[-1,1]} for even orders or \eqn{[0,1]} for odd orders.
    If \code{theta} also contains \code{k}, it must agree with the argument.
    The fast linear correction is available for three coordinates and orders
    1 through 4. Use \code{"reestimated"} outside this range.}
  \item{\code{"small_circle"}}{Small-circle distribution on the two-dimensional
    sphere. Use three coordinates per row and
    \code{list(mu = ..., kappa = ..., nu = ...)} with a nonzero axis,
    nonnegative concentration, and circle location \code{nu} in \eqn{(-1,1)}.
    A negative \code{nu} is represented by reversing the axis and changing
    the sign of \code{nu}.}
  \item{\code{"uniform_beta_mixture"}}{Mixture of a uniform distribution on
    the two-dimensional sphere and a beta projection law. Use three
    coordinates per row and
    \code{list(mu = ..., weight_uniform = ..., alpha = ..., beta = ...)}
    with a nonzero axis, a uniform weight in \eqn{(0,1)}, and positive beta
    shapes. Here \code{theta$alpha} is a shape parameter.}
  \item{\code{"sunspots_joint_time_space"}}{Joint model with a beta mixture
    for time and a time-varying symmetric small-circle mixture for position.
    The hemispheres share a time regression. Supply \code{list(x = ..., s = ...)}
    with three coordinates per row in \code{x} and one time in \eqn{(0,1)}
    per row in \code{s}. A four-column matrix with time in the last column
    also works. Only a composite null with the fast bootstrap is available.
    If supplied, \code{control$hemisphere_regression} must be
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
Pass these arguments through \code{...} using complete, unique names
accepted by the selected model. Unnamed, duplicated and unknown arguments
are rejected. Choose the bootstrap procedure with \code{bootstrap}.

\describe{
  \item{\code{null}, \code{unknown_param}}{Use
    \code{null = list(type = "simple", theta = ...)} to specify a simple null
    explicitly. Supply the parameters through either \code{theta} or
    \code{null}. For partial estimation in \code{"normal"}, \code{"mvnormal"}
    and \code{"logistic_gaussian"}, use
    \code{null = list(type = "composite", fixed = ...)} with a named list of
    fixed parameters. Set \code{unknown_param = "mu"} to estimate the mean
    and fix \code{sigma}, \code{Sigma} or \code{Sigma_ilr}, respectively.
    Set \code{unknown_param = "sigma"} to estimate the scale or covariance
    and fix \code{mu} or \code{mu_ilr}. The default \code{"both"} estimates
    both parameters in these three families.}
  \item{\code{alpha}}{Nominal significance level in \eqn{(0,1)}, defaulting
    to 0.05. The level is applied separately to each requested test.}
  \item{\code{multipliers}}{\code{NULL} uses exponential multipliers of mean one.
    A custom list contains a \code{generator(n)} function, positive finite
    \code{mean} and \code{sd}, and optionally a \code{name}. Each call to the
    generator must return \code{n} finite, nonnegative weights. An
    all-zero draw defines the zero weighted empirical measure and is used
    to evaluate the centered bootstrap process. In the re-estimated
    composite bootstrap, it uses \code{theta_hat} in place of a weighted
    refit. The draw is kept in its original position.}
  \item{\code{ks_grid}}{\code{NULL} uses each sample point as a center and
    the distinct observed distances from that center as radii. To use a
    fixed KS grid, supply \code{list(omega_grid = ..., t_grid = ...)}.
    Use a matrix with one center per row (or a numeric vector for
    \code{"normal"}). Centers must have finite coordinates and match the
    model's data space. Radii must be a nonempty numeric vector of
    nonnegative values without missing entries.}
  \item{\code{keep}}{A named list of logical flags.
    \code{observed_profiles} retains the observed empirical and theoretical
    profiles (default \code{FALSE}). \code{bootstrap_statistics} retains
    the replicate statistics (default \code{TRUE}).
    \code{bootstrap_thetas} retains the parameters of an effective
    re-estimated composite bootstrap (default \code{FALSE}).
    Omitted flags take their defaults, as do all flags when \code{keep}
    is omitted, \code{NULL}, or an empty list. These flags affect retention
    only and leave the calculations, inference and RNG state unchanged.}
  \item{\code{distance_type}}{For \code{"vmf"}, \code{"vmf_fixed_kappa"},
    \code{"cardioid"}, \code{"small_circle"} and \code{"uniform_beta_mixture"},
    choose \code{"chordal"} (the default) or \code{"geodesic"}.}
  \item{\code{distance_profile_backend}}{Choose \code{"r"} for any family
    or \code{"cpp"} for \code{"normal"} and \code{"sunspots_joint_time_space"}.
    The default is \code{"r"} except for sunspots, which defaults to
    \code{"cpp"}. Supply this option directly through \code{...}.
    It selects the backend for distance-profile evaluation.}
  \item{\code{control}}{A named list of numerical and execution options,
    or \code{NULL}. Option names must be complete, recognized and unique.
    Separately from profile evaluation, \code{fast_multiplier_backend}
    selects the backend for fast bootstrap replicates. The default
    \code{"cpp"} uses compiled kernels where eligible and R otherwise.
    Use \code{"r"} to evaluate fast replicates in R.
    Use \code{list(progress_bar = TRUE)} to display bootstrap progress.
    For \code{"vmf"} and \code{"hvmf"}, the fast correction uses quadrature
    by default. Set \code{derivative_method = "score_mc"} in \code{control}
    to use Monte Carlo and \code{derivative_mc_size} to set the auxiliary
    sample size.}
}

By default, vMF and HvMF profiles use numerical integration, and
Small Circle and uniform--beta profiles use Legendre expansions.
The research branch also provides tabulation for HvMF, tabulation and
Legendre evaluation for vMF on the two-dimensional sphere, and numerical
integration for Small Circle and uniform--beta profiles.
}
\value{
A list with the following components.
\describe{
  \item{\code{observed}}{Fixed or fitted parameters in \code{theta_hat}.
    When \code{keep$observed_profiles} is \code{TRUE}, the \code{ks}
    or \code{cvm} entries for the requested tests contain
    \code{empirical_profile} and \code{theoretical_profile}.
    The observed statistic is returned in \code{inference}.}
  \item{\code{bootstrap}}{\code{statistics} contains the replicate statistics
    by test, or \code{NULL} if they were discarded. \code{theta_star} is
    a list of replicate parameters in bootstrap order when
    \code{keep$bootstrap_thetas} is \code{TRUE} and a composite null was
    effectively re-estimated, including after a fallback. It is \code{NULL}
    otherwise. \code{multiplier} gives the
    name, mean and standard deviation of the multipliers, and \code{B} gives
    the replicate count. \code{requested} and \code{used} identify the
    requested and effective methods. \code{fallback} records whether the
    fast method switched to re-estimation. \code{fallback_reason} gives
    the reason for the switch and is \code{NA} otherwise.}
  \item{\code{inference}}{An entry for each requested statistic, named
    \code{ks} or \code{cvm}, containing \code{observed}, \code{critical_value},
    \code{p_value} and \code{reject}. The critical value is the
    \eqn{1-\alpha} quantile of the replicate statistics, computed with
    \code{quantile(type = 8)}. To obtain the p-value,
    add one to the number of replicate statistics at least as large as the
    observed statistic and divide by \eqn{B+1}. \code{reject} is \code{TRUE}
    when the p-value is at most \code{alpha}.}
  \item{\code{grid}}{The KS grid specification, or \code{NULL} if KS was
    not requested.}
  \item{\code{diagnostics}}{Information about the fit and computation,
    including the effective backend where applicable and any recorded
    bootstrap refit warnings.}
}
}
\examples{
set.seed(42)
x <- rnorm(40)

# Use few bootstrap replicates for illustration.
fit <- gof_test(x, "normal", B = 39, seed = 1)
fit$inference$ks$p_value

# Fix both parameters.
gof_test(x, "normal", theta = list(mu = 0, sigma = 1),
         statistics = "ks", B = 39, seed = 1)$inference$ks$p_value

# Estimate the mean with the standard deviation fixed at one.
gof_test(x, "normal", unknown_param = "mu",
         null = list(type = "composite", fixed = list(sigma = 1)),
         statistics = "ks", B = 39, seed = 1)$inference$ks$p_value

# Fit a von Mises--Fisher distribution to directions on a sphere.
set.seed(42)
directions <- rotasym::r_vMF(n = 30, mu = c(0, 0, 1), kappa = 3)
gof_test(directions, "vmf", statistics = "cvm",
         B = 39, seed = 1)$inference$cvm$p_value
}
\references{
Serrano, D., García-Portugués, E., and Van Keilegom, I. (2026).
Goodness-of-fit for distributions on metric spaces.
\emph{arXiv:2609.38158}. \url{https://arxiv.org/abs/2609.38158}
}
