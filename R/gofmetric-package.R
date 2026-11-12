
#' @title gofmetric: Goodness-of-Fit Tests for Distributions on Metric Spaces
#'
#' @description Kolmogorov--Smirnov and Cramer--von Mises goodness-of-fit
#' tests built from distance profiles on Euclidean, spherical, hyperbolic,
#' compositional, and product spaces. Simple and composite null hypotheses are
#' calibrated by multiplier bootstrap. All tests are run through
#' \code{\link{gof_test}}.
#'
#' @author Diego Serrano and Eduardo García-Portugués.
#' @references
#' Serrano, D., García-Portugués, E., and Van Keilegom, I. (2026)
#' Goodness-of-fit for distributions on metric spaces. \emph{arXiv:2609.38158}.
#' \url{https://arxiv.org/abs/2609.38158}
#' @import stats utils
#' @importFrom Rcpp evalCpp
#' @useDynLib gofmetric, .registration = TRUE
#' @aliases gofmetric
"_PACKAGE"
