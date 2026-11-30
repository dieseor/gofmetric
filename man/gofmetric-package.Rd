\name{gofmetric-package}
\alias{gofmetric-package}
\alias{gofmetric}
\docType{package}
\title{gofmetric: Goodness-of-Fit Tests for Distributions on Metric Spaces}
\description{
Implementation of the Kolmogorov--Smirnov and Cramér--von Mises
goodness-of-fit tests based on distance profiles proposed in Serrano
et al. (2026). The main function, \code{\link{gof_test}()}, uses multiplier
bootstrap calibration for simple and composite null hypotheses on
Euclidean, spherical, hyperbolic, compositional and product spaces.
Fast and re-estimated procedures are available where supported, with the
fast procedure limited to composite nulls.
}
\author{
Diego Serrano.
}
\seealso{
\code{\link{gof_test}()} for the supported models, options and examples.

Useful links:
\itemize{
  \item \url{https://github.com/dieseor/gofmetric}
  \item Report bugs at \url{https://github.com/dieseor/gofmetric/issues}
}
}
\references{
Serrano, D., García-Portugués, E. and Van Keilegom, I. (2026).
Goodness-of-fit for distributions on metric spaces.
\emph{arXiv:2609.38158}. \doi{10.48550/arXiv.2609.38158}.
}
