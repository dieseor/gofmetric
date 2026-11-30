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
    \code{B}. Defaults to \code{1} (serial execution).}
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
is \eqn{p - 1}. Spherical observations must have nonzero norm and are
rescaled to unit length. The parameter lists below specify \code{theta}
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
    with \code{p >= 2}. Parameters are \code{list(mu = ..., kappa = ...)} with a
    nonzero
    direction and nonnegative concentration. The natural parameter
    \eqn{\kappa\mu}{kappa times the unit direction} can also be supplied as a
    numeric vector or as \code{list(xi = ...)}. Profiles are available on
    circles and higher-dimensional spheres. The default fast quadrature
    derivatives require at least three coordinates. For circular data,
    use \code{bootstrap = "reestimated"} or set
    \code{control = list(derivative_method = "score_mc")} for the fast method.}
  \item{\code{"vmf_fixed_kappa"}}{von Mises--Fisher with fixed concentration.
    Data have the same format as for \code{"vmf"}. Pass positive
    \code{kappa} through \code{...} and use \code{list(mu = ...)} for a
    simple null. If \code{theta} also contains \code{kappa}, it must agree with the
    argument. Fast derivatives use quadrature and require at least
    three coordinates.}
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
  \item{\code{null}, \code{unknown_param}}{list specifying the null and
    character string specifying which parameters to estimate, respectively.
    For a simple null, supply \code{theta} directly or use
    \code{null = list(type = "simple", theta = ...)}. For partial estimation in
    \code{"normal"}, \code{"mvnormal"}
    and \code{"logistic_gaussian"}, use
    \code{null = list(type = "composite", fixed = ...)} with a named list of
    fixed parameters. Set \code{unknown_param = "mu"} to estimate the mean
    and fix \code{sigma}, \code{Sigma} or \code{Sigma_ilr}, respectively.
    Set \code{unknown_param = "sigma"} to estimate the scale or covariance
    and fix \code{mu} or \code{mu_ilr}. The default \code{"both"} estimates
    both parameters in these three families.}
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
    the distinct observed distances from that center as radii. To use a
    fixed KS grid, supply \code{list(omega_grid = ..., t_grid = ...)}.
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
  \item{\code{control}}{named list of numerical and execution options,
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
A list with five components:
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
  \item{\code{diagnostics}}{list with fit and computation details, including
    the effective backend where applicable and any recorded refit warnings.}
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
gof_test(data = x, h0 = "normal", unknown_param = "mu",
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
\emph{arXiv:2609.38158}. \url{https://arxiv.org/abs/2609.38158}
}
