# These internal interfaces follow sphunif's cardioid helpers. Unlike
# sphunif::Gegen_polyn(), which uses GSL, the polynomial uses an independent
# standard three-term Gegenbauer recurrence in src/gegenbauer.cpp.
Gegen_polyn <- function(theta, k, p) {
  stopifnot(length(p) == 1L, is.finite(p), p >= 2,
            length(k) > 0L, all(is.finite(k)), all(k >= 0),
            all(k == as.integer(k)), length(theta) > 0L,
            all(is.finite(theta)), all(0 <= theta & theta <= pi))
  p <- as.integer(p)
  result <- cpp_gegen_polyn(as.numeric(theta), as.integer(k), p)
  if (!is.null(dim(theta))) {
    if (p == 2L) {
      theta_names <- dimnames(theta)
      if (is.null(theta_names)) theta_names <- rep(list(NULL), length(dim(theta)))
      output_names <- c(list(names(k)), theta_names)
      if (all(vapply(output_names, is.null, logical(1)))) output_names <- NULL
      return(array(result, dim = c(length(k), dim(theta)),
                   dimnames = output_names))
    }
    if (length(k) == 1L && is.matrix(theta)) {
      return(matrix(result, nrow(theta), ncol(theta), dimnames = dimnames(theta)))
    }
  }
  if (p == 2L && (!is.null(names(k)) || !is.null(names(theta)))) {
    dimnames(result) <- list(names(k), names(theta))
  }
  result
}

# The projection of uniform measure on S^(p-1) is 2 Beta(a, a) - 1,
# a = (p - 1) / 2. Keep sphunif's column-matrix CDF and vector draws.
p_proj_unif <- function(x, p) {
  if (length(p) != 1L || !is.finite(p) || p < 2) stop("p must be >= 2.")
  p <- as.integer(p)
  a <- (p - 1) / 2
  cdf <- stats::pbeta((as.numeric(x) + 1) / 2, a, a)
  if (p <= 5L) cdf[is.na(cdf)] <- 0 # sphunif's low-dimensional edge case
  matrix(cdf, ncol = 1L)
}

r_proj_unif <- function(n, p) {
  if (length(p) != 1L || !is.finite(p) || p < 2) stop("p must be >= 2.")
  # Affine transform of the symmetric beta law; seeded draws need not match
  # the previous magnitude-and-sign sampler.
  2 * stats::rbeta(n, (p - 1) / 2, (p - 1) / 2) - 1
}
