\name{multiplier_bootstrap_logistic_gaussian_ar1}
\alias{multiplier_bootstrap_logistic_gaussian_ar1}
\keyword{internal}
\title{Logistic Gaussian test with AR(1) covariance}
\description{Tests a logistic Gaussian model with AR(1) covariance in ilr coordinates.}
\usage{
multiplier_bootstrap_logistic_gaussian_ar1(data, null, statistics = c("ks", "cvm"),
  ks_grid = NULL, B = 5000L, alpha = 0.05, multipliers = NULL, n_cores = 1L,
  seed = NULL, bootstrap_method = c("reestimated", "fast_multiplier"),
  keep = list(observed_process = TRUE, bootstrap_statistics = TRUE,
  bootstrap_thetas = FALSE), control = list(), distance_profile_backend = c("r",
  "cpp"), fast_multiplier_backend = c("cpp", "r"),
  fast_multiplier_cpp_kernel = c("contiguous_double", "legacy"), fuse_ks_cvm = TRUE,
  cache_block_corrections = c("auto", "true", "false"))
}
\arguments{
  \item{data}{
A numeric matrix of positive compositions in rows, with at least two components and row sums equal to 1 up to numerical tolerance.
}
  \item{null}{
Use \code{list(type = "simple", theta = list(mu_ilr = ..., rho = ...))} for a fixed ilr mean \code{mu_ilr} and correlation \code{rho} in \eqn{(-1,1)}. \code{list(type = "composite")} estimates both. A composite null requires at least three components (ilr dimension at least two).
}
  \item{statistics}{
One or both of \code{"ks"} and \code{"cvm"} (Cramer--von Mises).
}
  \item{ks_grid}{
Optional KS evaluation grid. \code{NULL} selects the model default.
}
  \item{B}{
Positive integer number of bootstrap replicates. Monte Carlo p-values have resolution \code{1 / (B + 1)}.
}
  \item{alpha}{
Nominal level used for the rejection decision.
}
  \item{multipliers}{
\code{NULL} uses Exp(1) multipliers. A custom specification is a list with a \code{generator} function, \code{mean}, \code{sd} and optional \code{name}.
}
  \item{n_cores}{
Number of parallel workers. \code{1} runs serially.
}
  \item{seed}{
Optional random seed for reproducibility.
}
  \item{bootstrap_method}{
\code{"reestimated"} re-estimates parameters in each multiplier replicate under a composite null; under a simple null the parameters remain fixed. \code{"fast_multiplier"} uses a linear correction for composite nulls when supported.
}
  \item{keep}{
A list with logical fields \code{observed_process}, \code{bootstrap_statistics}, and \code{bootstrap_thetas}.
}
  \item{control}{
Simplex tolerances, AR(1) fitting bounds and numerical controls for Gaussian profiles.
}
  \item{distance_profile_backend}{
Distance profiles currently use \code{"r"}; \code{"cpp"} is not supported for this model.
}
  \item{fast_multiplier_backend}{
\code{"cpp"} or \code{"r"} for the fast-multiplier calculation.
}
  \item{fast_multiplier_cpp_kernel}{
\code{"contiguous_double"} or \code{"legacy"} compiled kernel, when supported.
}
  \item{fuse_ks_cvm}{
Compute KS and CvM together when supported.
}
  \item{cache_block_corrections}{
\code{"auto"}, \code{"true"}, or \code{"false"} for block correction caching.
}
}
\value{A list with \code{observed}, \code{bootstrap}, \code{inference}, \code{grid}, and \code{diagnostics}. Each requested statistic has a p-value, critical value, and rejection flag under \code{inference}.}
