det_unit <- function(x) x / sqrt(sum(x^2))

det_componentwise_difference <- function(fun, x, relative_step = 1e-5) {
  vapply(seq_along(x), function(j) {
    step <- relative_step * max(1, abs(x[[j]]))
    plus <- minus <- x
    plus[[j]] <- plus[[j]] + step
    minus[[j]] <- minus[[j]] - step
    (fun(plus) - fun(minus)) / (2 * step)
  }, numeric(1))
}
