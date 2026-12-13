test_that("Gegenbauer polynomials satisfy trigonometric and Legendre identities", {
  theta <- c(0, pi, seq(0, pi, length.out = 101))
  k <- c(5L, 0L, 2L, 1L, 5L, 3L, 4L)
  x <- cos(theta)
  legendre <- rbind(1, x, (3 * x^2 - 1) / 2, (5 * x^3 - 3 * x) / 2,
                    (35 * x^4 - 30 * x^2 + 3) / 8,
                    (63 * x^5 - 70 * x^3 + 15 * x) / 8)
  expect_equal(Gegen_polyn(theta, k, 3L), unname(legendre[k + 1L, ]),
               tolerance = 1e-13)
  interior <- theta[theta > 0 & theta < pi]
  expect_equal(
    Gegen_polyn(interior, 0:8, 4L),
    sin((1:9) %o% interior) / rep(sin(interior), each = 9L),
    tolerance = 1e-12
  )
})

test_that("logsumexp preserves its finite arithmetic and handles extended real inputs", {
  x <- matrix(c(-1000, -10, 0, 10, 700, 1000), nrow = 2L)
  y <- c(1, -5)
  m <- pmax(x, y)
  expect_identical(
    rotational_logsumexp2(x, y), m + log(exp(x - m) + exp(y - m)))
  a <- c(Inf, Inf, -Inf, -Inf, Inf, -Inf, Inf)
  b <- c(1, -Inf, -Inf, 1, Inf, NaN, NA_real_)
  expected <- c(Inf, Inf, -Inf, 1, Inf, NaN, NA_real_)
  expect_identical(rotational_logsumexp2(a, b), expected)
})

test_that("Gauss-Jacobi integrates beta moments at and near the singular sum", {
  for (shape in c(.6, .6 - .Machine$double.eps)) {
    rule <- gauss_jacobi_normalized(8L, shape - 1, .4 - 1)
    y <- (rule$nodes + 1) / 2
    expected <- (.4 * 1.4) / ((.4 + shape) * (1.4 + shape))
    expect_equal(sum(rule$weights * y^2), expected, tolerance = 2e-14)
  }

  # One node integrates linear polynomials.
  rule <- gauss_jacobi_normalized(1L, alpha = 1, beta = 2)
  expect_equal(rule$nodes, 1 / 5, tolerance = 1e-14)
  expect_equal(rule$weights, 1, tolerance = 1e-14)
  expect_error(gauss_jacobi_normalized(1L, -1, 0), "finite and greater than -1")
})
