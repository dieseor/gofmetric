test_that("Gegenbauer polynomials satisfy trigonometric and Legendre identities", {
  theta <- c(0, pi, seq(0, pi, length.out = 101))
  k <- c(5L, 0L, 2L, 1L, 5L, 3L, 4L)
  x <- cos(theta)
  legendre <- rbind(1, x, (3 * x^2 - 1) / 2, (5 * x^3 - 3 * x) / 2,
                    (35 * x^4 - 30 * x^2 + 3) / 8,
                    (63 * x^5 - 70 * x^3 + 15 * x) / 8)
  expect_equal(Gegen_polyn(theta, k, 3L), unname(legendre[k + 1L, ]),
               tolerance = 1e-13)
  for (p in c(3L, 4L, 8L, 20L)) {
    endpoint <- vapply(k, function(j) prod((p - 2) + seq_len(j) - 1) /
                         factorial(j), numeric(1))
    expect_equal(drop(Gegen_polyn(0, k, p)), endpoint, tolerance = 1e-13)
    expect_equal(drop(Gegen_polyn(pi, k, p)), (-1)^k * endpoint,
                 tolerance = 1e-13)
    # One row per order and one column per angle
    expect_identical(dim(Gegen_polyn(0, 0L, p)), c(1L, 1L))
    expect_identical(dim(Gegen_polyn(c(0, pi), c(2L, 0L, 2L), p)), c(3L, 2L))
  }
  interior <- theta[theta > 0 & theta < pi]
  expect_equal(
    Gegen_polyn(interior, 0:8, 4L),
    sin((1:9) %o% interior) / rep(sin(interior), each = 9L),
    tolerance = 1e-12
  )
})

test_that("uniform projection CDF satisfies low dimensional analytical formulas", {
  x <- seq(-1, 1, length.out = 101)
  expected <- list(1 - acos(x) / pi, (x + 1) / 2,
                   0.5 + (asin(x) + x * sqrt(1 - x^2)) / pi,
                   0.5 + 3 * x / 4 - x^3 / 4)
  for (p in 2:5) {
    expect_equal(drop(p_proj_unif(x, p)), expected[[p - 1L]], tolerance = 1e-13)
  }
  for (p in c(2L, 3L, 6L, 30L)) {
    expect_equal(drop(p_proj_unif(c(-Inf, -2, -1, 0, 1, 2, Inf), p)),
                 c(0, 0, 0, 0.5, 1, 1, 1), tolerance = 1e-14)
    expect_equal(
      drop(p_proj_unif(x, p) + p_proj_unif(-x, p)), rep(1, length(x)))
    expect_identical(dim(p_proj_unif(numeric(), p)), c(0L, 1L))
    expect_identical(dim(p_proj_unif(matrix(x, ncol = 1L), p)), c(101L, 1L))
  }
})

test_that("independent projection draws follow the symmetric beta law", {
  expect_identical(r_proj_unif(0L, 3L), numeric())
  expect_error(r_proj_unif(1L, 1L), "p must be >= 2.", fixed = TRUE)
  n <- 15000L
  for (p in c(2, 3, 4, 10, 50, 2.5)) {
    set.seed(715 + 2 * p)
    draws <- r_proj_unif(n, p)
    expect_length(draws, n)
    expect_true(all(is.finite(draws) & abs(draws) <= 1))
    cdf <- stats::pbeta((sort(draws) + 1) / 2, (p - 1) / 2, (p - 1) / 2)
    distance <- max(seq_len(n) / n - cdf, cdf - (seq_len(n) - 1) / n)
    # Dvoretzky-Kiefer-Wolfowitz bound with failure probability 1e-8 per case.
    expect_lt(distance, sqrt(log(2 / 1e-8) / (2 * n)))
    expect_lt(abs(mean(draws)), 7 / sqrt(n * p))
    second <- 1 / p
    fourth <- 3 / (p * (p + 2))
    expect_lt(abs(mean(draws^2) - second), 7 * sqrt((fourth - second^2) / n))
  }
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
  expect_identical(rotational_logsumexp2(b, a), expected)
})

test_that("Gauss-Jacobi integrates beta moments and rejects invalid shapes", {
  x <- rbind(
    c(1, 0, 0),
    c(0, 1, 0),
    c(0, 0, 1),
    c(.6, 0, .8),
    c(0, .8, .6)
  )
  for (shape in c(.6, .6 + .Machine$double.eps / 2, .6 - .Machine$double.eps)) {
    rule <- beta_mixture2_gauss_jacobi(8L, shape - 1, .4 - 1)
    y <- (rule$nodes + 1) / 2
    for (k in seq_len(4L)) {
      j <- seq_len(k) - 1L
      expected <- prod((.4 + j) / ((.4 + shape) + j))
      expect_equal(sum(rule$weights * y^k), expected,
                   tolerance = 2e-14)
    }
  }
  result <- gof_test(x, "uniform_beta_mixture", B = 2L, seed = 41L,
                     theta = list(mu = c(1, 0, 0), weight_uniform = .2,
                                  alpha = .4, beta = .6),
                     control = list(profile_l_max = 12L, profile_quad_n = 8L))
  statistics <- unlist(result$bootstrap$statistics)
  expect_length(statistics, 4L)
  expect_true(all(is.finite(statistics)))

  beta <- list(w = .4, alpha1 = .4, beta1 = .6, alpha2 = 2, beta2 = 1)
  temporal <- spherical_time_temporal_quadrature(beta, n_nodes = 2L)
  expect_equal(sum(temporal$weights), 1, tolerance = 2e-14)
  expect_equal(sum(temporal$weights * temporal$nodes^2),
               .4 * (.4 * 1.4 / 2) + .6 * (2 * 3 / (3 * 4)), tolerance = 2e-14)
  # One node integrates linear polynomials
  rule <- beta_mixture2_gauss_jacobi(1L, alpha = 1, beta = 2)
  expect_equal(rule$nodes, 1 / 5, tolerance = 1e-14)
  expect_equal(rule$weights, 1, tolerance = 1e-14)
  for (shape in list(-1, Inf, NA_real_, numeric(), c(0, 1))) {
    expect_error(beta_mixture2_gauss_jacobi(1L, shape, 0),
                 "finite and greater than -1", fixed = TRUE)
    expect_error(beta_mixture2_gauss_jacobi(1L, 0, shape),
                 "finite and greater than -1", fixed = TRUE)
  }
})
