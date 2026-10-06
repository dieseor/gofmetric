\name{multiplier_bootstrap_normal}
\alias{multiplier_bootstrap_normal}
\title{Univariate normal goodness-of-fit test}
\description{A distance-profile test for a univariate normal null with fixed or estimated parameters.}
\usage{
multiplier_bootstrap_normal(data, null, statistics = c("ks", "cvm"), ks_grid = NULL,
  B = 5000, alpha = 0.05, multipliers = NULL, n_cores = 1, seed = NULL,
  bootstrap_method = c("reestimated", "fast_multiplier"),
  keep = list(observed_process = TRUE, bootstrap_statistics = TRUE,
  bootstrap_thetas = FALSE), control = list(), unknown_param = NULL,
  distance_profile_backend = c("r", "cpp"))
}
\arguments{
  \item{data}{
A numeric vector or a one-column numeric matrix or data frame.
}
  \item{null}{
For a simple null, use \code{list(type = "simple", theta = list(mu = ..., sigma = ...))}, with mean \code{mu} and strictly positive standard deviation \code{sigma}. A composite null uses \code{list(type = "composite")} and \code{unknown_param}.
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
Numerical controls for bootstrap evaluation and fast-bootstrap derivatives.
}
  \item{unknown_param}{
\code{"mu"}, \code{"sigma"} or \code{"both"} under a composite null. Partial estimation requires the other component in \code{null$fixed} (\code{sigma} or \code{mu}). Must be supplied for a composite null.
}
  \item{distance_profile_backend}{
\code{"r"} and \code{"cpp"} are available for distance profiles.
}
}
\value{A list with \code{observed}, \code{bootstrap}, \code{inference}, \code{grid}, and \code{diagnostics}. Each requested statistic has a p-value, critical value, and rejection flag under \code{inference}.}
\examples{
set.seed(1)
x <- rnorm(12)
fit <- multiplier_bootstrap_normal(x, null = list(type = "simple",
  theta = list(mu = 0, sigma = 1)), statistics = "ks", B = 19)
fit$inference$ks$p_value
}
