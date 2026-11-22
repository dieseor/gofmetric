\name{multiplier_bootstrap_vmf_fixed_kappa}
\alias{multiplier_bootstrap_vmf_fixed_kappa}
\keyword{internal}
\title{von Mises--Fisher test with fixed concentration}
\description{Concentration is held at \code{kappa} while the direction is either fixed or estimated.}
\usage{
multiplier_bootstrap_vmf_fixed_kappa(data, kappa, null = list(type = "composite"),
  statistics = c("ks", "cvm"), ks_grid = NULL, B = 5000L, alpha = 0.05,
  multipliers = NULL, n_cores = 1L, seed = NULL, bootstrap_method = c("reestimated",
  "fast_multiplier"), keep = list(observed_process = FALSE,
  bootstrap_statistics = FALSE, bootstrap_thetas = FALSE), control = list(),
  distance_type = c("chordal", "geodesic"), distance_profile_backend = c("r", "cpp"),
  fast_multiplier_backend = c("cpp", "r"),
  fast_multiplier_cpp_kernel = c("contiguous_double", "legacy"), fuse_ks_cvm = TRUE,
  cache_block_corrections = c("auto", "true", "false"))
}
\arguments{
  \item{data}{
A numeric matrix of directional observations with at least two coordinates per row. Nonzero rows are normalized internally.
}
  \item{kappa}{
Fixed concentration parameter: a strictly positive finite scalar, used for both simple and composite nulls.
}
  \item{null}{
Use \code{list(type = "simple", theta = list(mu = ...))} for a fixed direction, or \code{list(type = "composite")} to estimate the direction from the sample. In both cases the concentration comes from \code{kappa}. If \code{theta$kappa} is supplied redundantly, it must agree with the function argument \code{kappa}.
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
\code{"reestimated"} re-estimates the direction for composite nulls and keeps it fixed for simple nulls. \code{"fast_multiplier"} uses the linear correction for composite nulls.
}
  \item{keep}{
A list with logical fields \code{observed_process}, \code{bootstrap_statistics}, and \code{bootstrap_thetas}.
}
  \item{control}{
Quadrature grids and numerical controls for spherical distance-profile evaluation.
}
  \item{distance_type}{
\code{"chordal"} or \code{"geodesic"} distance.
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
