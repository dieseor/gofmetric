\name{gof_test}
\alias{gof_test}
\title{Goodness-of-fit test}
\description{Test whether a sample comes from a given family of distributions,
using distance profiles and a multiplier bootstrap.}
\usage{
gof_test(data, h0, theta = NULL, bootstrap = c("fast", "reestimated"), B = 1000,
         statistics = c("ks", "cvm"), seed = NULL, n_cores = 1, ...)
}
\arguments{
  \item{data}{A numeric vector for univariate normal data or a matrix with
    observations in rows. Joint sunspots data also accept
    \code{list(x = positions, s = times)}.}
  \item{h0}{Family name, one of the values listed in \sQuote{Models}.}
  \item{theta}{A parameter list for a simple null. The default \code{NULL} selects
    a composite null unless an explicit \code{null} is supplied through \code{...}.}
  \item{bootstrap}{Defaults to \code{"fast"} for composite nulls.
    \code{"reestimated"} refits the model in each bootstrap replicate under a
    composite null. Simple nulls use \code{"reestimated"} (the standard
    multiplier bootstrap with fixed parameters). Joint sunspots support only
    \code{"fast"}.}
  \item{B}{Positive integer number of bootstrap replicates.}
  \item{statistics}{\code{"ks"}, \code{"cvm"} or both.}
  \item{seed}{Optional random seed for reproducibility.}
  \item{n_cores}{Number of bootstrap workers, capped at \code{B}.}
  \item{\dots}{Named arguments for the selected model. See \sQuote{Models}
    and \sQuote{Advanced options}.}
}
\value{
A list with \code{observed}, \code{bootstrap}, \code{inference}, \code{grid}
and \code{diagnostics}. The p-values are in \code{$inference$ks$p_value} and
\code{$inference$cvm$p_value} for the requested statistics.
\code{observed} includes the fitted or fixed parameters and observed statistics,
with process matrices and profiles when retained and available.
\code{bootstrap} contains \code{statistics} and \code{theta_star} when retained
and available, the multiplier summary \code{multiplier}, the replicate count
\code{B}, and \code{requested}, \code{used}, \code{fallback} and
\code{fallback_reason}. A fast bootstrap may fall back to re-estimation at a
nonregular fit for certain models. In that case \code{gof_test()} warns and
reports the reason. \code{diagnostics} gives details on the fitting and
evaluation paths.
}
\section{Models}{
The parameter names below are for \code{theta} under a simple null.
The linked model help gives detailed inputs and numerical controls.
\itemize{
  \item \code{"normal"} uses \code{mu} and standard deviation \code{sigma}.
    It also accepts a one-column matrix or data frame.
    See \link{multiplier_bootstrap_normal}.
  \item \code{"mvnormal"} uses mean vector \code{mu} and covariance matrix
    \code{Sigma}. Use a one-column matrix for a univariate sample.
    See \link{multiplier_bootstrap_mvnormal}.
  \item \code{"restricted_spiked_normal"} uses nonzero center \code{theta}
    (also accepted as \code{mu}) and positive spike parameter \code{lambda}.
    The covariance spike is constrained to the center direction.
    See \link{multiplier_bootstrap_restricted_spiked_normal}.
  \item \code{"normal_sigma_Id"} uses mean vector \code{mu} and a positive
    standard deviation \code{sigma} common to all coordinates.
    See \link{multiplier_bootstrap_normal_sigma_Id}.
  \item \code{"vmf"} uses direction \code{mu} and concentration \code{kappa}.
    A composite null estimates the full natural parameter
    (\code{unknown_param = "xi"}). See \link{multiplier_bootstrap_vmf}.
  \item \code{"vmf_fixed_kappa"} requires positive \code{kappa} in \code{...}.
    The composite null estimates the direction. For a simple null supply
    \code{theta$mu}. A redundant \code{theta$kappa} must agree with \code{kappa}.
    See \link{multiplier_bootstrap_vmf_fixed_kappa}.
  \item \code{"hvmf"} uses location \code{mu} on the upper hyperboloid and
    positive \code{kappa}. The composite null estimates both.
    See \link{multiplier_bootstrap_hvmf}.
  \item \code{"logistic_gaussian"} uses \code{mu_ilr} and \code{Sigma_ilr} for
    mean and covariance in isometric log-ratio coordinates. Data are rows
    of positive compositions. See \link{multiplier_bootstrap_logistic_gaussian}.
  \item \code{"logistic_gaussian_ar1"} uses \code{mu_ilr} and \code{rho} with
    \eqn{-1 < \rho < 1}. The composite null requires at least three components
    per composition. See \link{multiplier_bootstrap_logistic_gaussian_ar1}.
  \item \code{"cardioid"} uses direction \code{mu} and \code{rho}.
    Pass the order \code{k} in \code{...}. Its parity determines the domain
    of \code{rho}, and a redundant \code{theta$k} must agree with \code{k}.
    See \link{multiplier_bootstrap_cardioid}.
  \item \code{"small_circle"} uses axis \code{mu}, concentration \code{kappa}
    and circle location \code{nu}. Data have three coordinates per row.
    See \link{multiplier_bootstrap_small_circle}.
  \item \code{"uniform_beta_mixture"} uses \code{mu}, \code{weight_uniform},
    \code{alpha} and \code{beta} for sphere data with three coordinates per row.
    Here \code{theta$alpha} is a beta shape parameter.
    See \link{multiplier_bootstrap_uniform_beta_mixture}.
  \item \code{"sunspots_joint_time_space"} tests the joint distribution of
    position (three coordinates) and time in \eqn{(0,1)}. It supports only
    the composite null with shared hemispheric regression and the fast
    bootstrap. See \link{multiplier_bootstrap_sunspots_joint_time_space}.
}
}
\section{Advanced options}{
\describe{
  \item{\code{null}}{Use \code{list(type = "composite", fixed = ...)} with
    \code{unknown_param} for partial estimation. In \code{"normal"},
    \code{"mvnormal"} and \code{"logistic_gaussian"}, \code{unknown_param = "mu"}
    estimates the mean and fixes \code{sigma}, \code{Sigma} or \code{Sigma_ilr},
    respectively. \code{unknown_param = "sigma"} estimates the scale or
    covariance and fixes \code{mu} or \code{mu_ilr}. To supply a simple null
    explicitly, use \code{list(type = "simple", theta = ...)}. Supply either
    \code{null} or a non-\code{NULL} \code{theta}.}
  \item{\code{bootstrap_method}}{The advanced names are \code{"fast_multiplier"}
    and \code{"reestimated"}. If \code{bootstrap} is also given, the two
    arguments must select the same method.}
  \item{\code{alpha}, \code{multipliers}}{\code{alpha} is the nominal test
    level (default 0.05). The default multipliers are exponential with mean
    one. A custom list supplies a \code{generator} function of the sample size,
    \code{mean}, \code{sd} and optionally \code{name}.}
  \item{\code{ks_grid}}{\code{NULL} uses the sample points and their unique
    distances. A fixed grid is a list with \code{omega_grid} and \code{t_grid}.}
  \item{\code{keep}}{Logical flags \code{observed_process},
    \code{bootstrap_statistics} and \code{bootstrap_thetas}. By default, the
    fast call keeps bootstrap statistics and omits the observed process and
    replicate parameter estimates. Retained \code{theta_star} values are
    available for composite nulls run with \code{bootstrap = "reestimated"}.
    Joint fast KS and CvM require the sample-based grid,
    \code{observed_process = FALSE} and fused evaluation.}
  \item{\code{distance_type}, \code{distance_profile_backend}}{Where supported,
    \code{distance_type} selects chordal or geodesic distances.
    \code{distance_profile_backend = "r"} is available for all models.
    \code{"cpp"} is available for \code{"normal"} and
    \code{"sunspots_joint_time_space"} (the default for sunspots).}
  \item{\code{control} and fast evaluation}{Pass numerical controls in a list,
    for example \code{derivative_method}, \code{derivative_mc_size} and
    \code{progress_bar}. For bootstrap blocks use
    \code{fast_bootstrap_chunk_size} or \code{reestimated_bootstrap_chunk_size}
    in \code{control}. Depending on the model, fast evaluation settings such as
    \code{fast_multiplier_backend}, \code{fast_multiplier_cpp_kernel}, fusion
    and correction caching are supplied as model arguments or in \code{control}.
    See the linked model help for supported options and defaults.}
}
}
\examples{
set.seed(1)
x <- rnorm(50)
fit <- gof_test(x, h0 = "normal", B = 99)
fit$inference$ks$p_value

fit_mu <- gof_test(x, "normal", B = 19, unknown_param = "mu",
                   null = list(type = "composite", fixed = list(sigma = 1)))
fit_mu$inference$ks$p_value
}
