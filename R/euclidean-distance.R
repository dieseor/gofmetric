# The installed package provides the native distance kernel independently of
# the model's profile and multiplier backends. Sourced R code works on its own.
euclidean_distance_matrix <- function(x, centers) {
  if (isNamespace(environment(euclidean_distance_matrix))) {
    return(cpp_euclidean_distance_matrix(x, centers))
  }
  euclidean_distance_matrix_r(x, centers)
}

euclidean_distance_matrix_r <- function(x, centers) {
  d <- ncol(x)
  if (ncol(centers) != d) {
    stop("`data` and `omega` have incompatible ambient dimensions.")
  }
  result <- matrix(0, nrow(x), nrow(centers))
  for (first in seq.int(1L, nrow(centers), by = 32L)) {
    cols <- seq.int(first, min(first + 31, nrow(centers)))
    squares <- matrix(0, nrow(x), length(cols))
    for (k in seq_len(d)) {
      delta <- outer(x[, k], centers[cols, k], "-")
      squares <- squares + delta * delta
    }
    # Recompute only norms whose sum of squares could overflow or lose
    # relative accuracy to underflow. An overflowing difference is genuine.
    rare <- which(!is.finite(squares) | squares <= d * .Machine$double.xmin,
                  arr.ind = TRUE)
    norms <- sqrt(squares)
    for (pair in seq_len(nrow(rare))) {
      i <- rare[pair, 1L]
      j <- rare[pair, 2L]
      delta <- x[i, ] - centers[cols[j], ]
      scale <- max(abs(delta))
      norms[i, j] <- if (scale == 0 || is.infinite(scale)) scale else
        scale * sqrt(sum((delta / scale)^2))
    }
    result[, cols] <- norms
  }
  result
}
