\name{multiplier_bootstrap_gof}
\alias{multiplier_bootstrap_gof}
\title{Distance-profile multiplier bootstrap with a model specification}
\description{Run a distance-profile multiplier bootstrap test with an explicit model specification.}
\usage{
multiplier_bootstrap_gof(data, spec, null, statistics = c("ks", "cvm"),
  ks_grid = NULL, B = 5000, alpha = 0.05, multipliers = NULL, n_cores = 1,
  seed = NULL, observed_theta_hat = NULL, bootstrap_method = c("reestimated",
  "fast_multiplier"), keep = list(observed_process = TRUE,
  bootstrap_statistics = TRUE, bootstrap_thetas = FALSE), control = list(),
  distance_profile_backend = c("r", "cpp"))
}
\arguments{
  \item{data}{
Observed sample; its representation is determined by \code{spec}.
}
  \item{spec}{
Model specification produced by a model adapter.
}
  \item{null}{
Use \code{list(type = "simple", theta = ...)} for fixed model parameters or \code{list(type = "composite")} to estimate parameters from the sample. The required fields of \code{theta} depend on the model.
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
  \item{observed_theta_hat}{
Optional previously fitted parameter vector or list; normally the model fits this from the observed sample.
}
  \item{bootstrap_method}{
\code{"reestimated"} re-estimates parameters in each multiplier replicate under a composite null; under a simple null the parameters remain fixed. \code{"fast_multiplier"} uses a linear correction for composite nulls when supported.
}
  \item{keep}{
A list with logical fields \code{observed_process}, \code{bootstrap_statistics}, and \code{bootstrap_thetas}.
}
  \item{control}{
Numerical controls passed to the model specification and bootstrap engine.
}
  \item{distance_profile_backend}{
\code{"r"} for any model specification; \code{"cpp"} is available only for normal and joint sunspots profiles.
}
}
\value{A list with \code{observed}, \code{bootstrap}, \code{inference}, \code{grid}, and \code{diagnostics}. Each requested statistic has a p-value, critical value, and rejection flag under \code{inference}.}
\details{Low-level interface for a model specification with fitting, distance and profile methods. Most users should call a model-specific wrapper instead.}
