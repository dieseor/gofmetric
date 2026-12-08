test_that("Gegenbauer polynomials satisfy trigonometric and Legendre identities", {
  theta <- c(0, pi, seq(0, pi, length.out = 101))
  k <- c(5L, 0L, 2L, 1L, 5L, 3L, 4L)
  expect_equal(Gegen_polyn(theta, k, 2L), cos(k %o% theta), tolerance = 1e-14)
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
  }
  interior <- theta[theta > 0 & theta < pi]
  expect_equal(Gegen_polyn(interior, 0:8, 4L),
               sin((1:9) %o% interior) / rep(sin(interior), each = 9L),
               tolerance = 1e-12)
})

test_that("Gegenbauer output dimensions retain scalar, matrix and array interfaces", {
  theta <- matrix(c(0, pi / 4, pi / 2, pi), 2L)
  for (p in c(2L, 3L, 8L)) {
    expect_identical(dim(Gegen_polyn(0, 0L, p)), c(1L, 1L))
    expect_identical(dim(Gegen_polyn(c(0, pi), c(2L, 0L, 2L), p)), c(3L, 2L))
    expected_dim <- if (p == 2L) c(1L, 2L, 2L) else c(2L, 2L)
    expect_identical(dim(Gegen_polyn(theta, 2L, p)), expected_dim)
    expected_dim <- if (p == 2L) c(3L, 2L, 2L) else c(3L, 4L)
    expect_identical(dim(Gegen_polyn(theta, c(2L, 0L, 2L), p)), expected_dim)
    array_theta <- array(as.numeric(theta), c(2L, 1L, 2L))
    expect_identical(dim(Gegen_polyn(array_theta, 1L, p)),
                     if (p == 2L) c(1L, 2L, 1L, 2L) else c(1L, 4L))
    named_theta <- theta
    dimnames(named_theta) <- list(c("a", "b"), c("c", "d"))
    expect_identical(dimnames(Gegen_polyn(named_theta, 1L, p)),
                     if (p == 2L) c(list(NULL), dimnames(named_theta)) else
                       dimnames(named_theta))
  }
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
  expect_error(p_proj_unif(0, 1), "p must be >= 2.", fixed = TRUE)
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

test_that("HBE has exact central equal-weight and single noncentral limits", {
  x <- c(-1, 0, 0.1, 1, 5, 20, Inf)
  expect_equal(mvnormal_quadform_hbe(x, c(2, 2), c(1, 3)),
               stats::pchisq(x / 2, 4), tolerance = 1e-13)
  expect_equal(mvnormal_quadform_hbe(x, 3, 2, 4),
               stats::pchisq(x / 3, 2, ncp = 4), tolerance = 1e-13)
  # Cumulants 8, 28, 208 give an independently parameterised shifted gamma law.
  scale <- 208 / (2 * 28)
  shape <- 28 / scale^2
  shift <- 8 - shape * scale
  expect_equal(mvnormal_quadform_hbe(x, c(1, 2), c(2, 3)),
               stats::pgamma(x - shift, shape = shape, scale = scale),
               tolerance = 1e-13)
})

test_that("HBE is invariant to scaling, ordering and splitting chi-square terms", {
  x <- c(1, 3, 10, 30)
  weights <- c(0.4, 1.5, 3)
  dfs <- c(1, 2, 4)
  ncps <- c(0.2, 0, 1)
  expected <- mvnormal_quadform_hbe(x, weights, dfs, ncps)
  expect_equal(mvnormal_quadform_hbe(7 * x, 7 * weights, dfs, ncps), expected)
  expect_equal(mvnormal_quadform_hbe(x, rev(weights), rev(dfs), rev(ncps)),
               expected)
  expect_equal(mvnormal_quadform_hbe(x, c(0.4, 1.5, 3, 3),
                                   c(1, 2, 1, 3), c(0.2, 0, 0.25, 0.75)), expected)
  expect_equal(mvnormal_quadform_cdf(
    x, weights, dfs, ncps, control = list(mvnormal_quadform_method = "hbe")),
               expected, tolerance = 1e-13)
  expect_true(all(diff(expected) >= 0 & expected[-1L] <= 1))
})

test_that("cardioid projected CDF has analytical oblique Legendre cases", {
  mu <- c(1, 0, 0)
  gamma <- c(0.5, sqrt(3) / 2, 0)
  x <- seq(-1, 1, length.out = 101)
  rho <- 0.4
  dot <- sum(mu * gamma)
  expect_equal(p_proj_car_gamma(x, rho, 1L, 3L, mu, gamma),
               (x + 1) / 2 + rho * dot * (x^2 - 1) / 4, tolerance = 1e-13)
  expect_equal(p_proj_car_gamma(x, rho, 2L, 3L, mu, gamma),
               (x + 1) / 2 - rho * (3 * dot^2 - 1) / 2 * (x - x^3) / 4,
               tolerance = 1e-13)
  expect_equal(p_proj_car_gamma(x, 0, 3L, 3L, mu, gamma), (x + 1) / 2)
})
