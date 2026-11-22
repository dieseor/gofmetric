\name{multiplier_bootstrap_hvmf}
\alias{multiplier_bootstrap_hvmf}
\keyword{internal}
\title{Hyperbolic von Mises--Fisher goodness-of-fit test}
\description{Goodness-of-fit for hyperbolic directional data under a hyperbolic von Mises--Fisher null.}
\usage{
multiplier_bootstrap_hvmf(data, null, statistics = c("ks", "cvm"), ks_grid = NULL,
  B = 5000, alpha = 0.05, multipliers = NULL, n_cores = 1, seed = NULL,
  bootstrap_method = c("reestimated", "fast_multiplier"),
  keep = list(observed_process = TRUE, bootstrap_statistics = TRUE,
  bootstrap_thetas = FALSE), control = list(), unknown_param = "both",
  distance_profile_backend = c("r", "cpp"), fast_multiplier_backend = c("cpp", "r"),
  fast_multiplier_cpp_kernel = c("contiguous_double", "legacy"), fuse_ks_cvm = TRUE,
  cache_block_corrections = c("auto", "true", "false"))
}
\arguments{
  \item{data}{
A numeric matrix with points on the upper hyperboloid in rows and \eqn{q+1} columns, \eqn{q \ge 2}. Each row has positive first coordinate and Minkowski norm squared \eqn{-1}.
}
  \item{null}{
Use \code{list(type = "simple", theta = list(mu = ..., kappa = ...))} for a location \code{mu} on the upper hyperboloid and strictly positive concentration \code{kappa}. \code{list(type = "composite")} estimates both.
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
Hyperboloid tolerances, integration grids and fast-bootstrap derivative controls.
}
  \item{unknown_param}{
Only \code{"both"} is supported: estimate location and concentration.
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
