
#' @title \code{gofmetric}: Goodness-of-Fit Tests for Distributions on Metric
#' Spaces
#'
#' @description Implementation of the Kolmogorov--Smirnov and Cramér--von Mises
#' goodness-of-fit tests based on distance profiles proposed in Serrano et al.
#' (2026). The main function, \code{\link{gof_test}}, uses multiplier bootstrap
#' calibration for simple and composite null hypotheses on Euclidean,
#' spherical, hyperbolic, compositional, and product spaces. Fast and
#' re-estimated procedures are available where supported, with the fast
#' procedure limited to composite nulls.
#'
#' @author Diego Serrano.
#' @references
#' Serrano, D., García-Portugués, E., and Van Keilegom, I. (2026).
#' Goodness-of-fit for distributions on metric spaces.
#' \emph{arXiv:2609.38158}. \doi{10.48550/arXiv.2609.38158}
#' @name gofmetric-package
#' @aliases gofmetric
#' @import stats
#' @importFrom utils combn head modifyList setTxtProgressBar tail txtProgressBar
#' @importFrom Rcpp evalCpp
#' @useDynLib gofmetric, .registration = TRUE
"_PACKAGE"
