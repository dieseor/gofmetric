test_that("weighted HvMF H^2 MLE matches the closed-form formula", {
  x <- rbind(hyperboloid_point(0.6, -0.2), hyperboloid_point(0.8, 0.4),
             hyperboloid_point(1.0, 0.7), hyperboloid_point(0.9, -0.5))
  weights <- c(0.5, 2, 1.5, 3)
  fit <- hvmf_mle_hq(x, weights = weights)

  resultant <- colSums(x * weights)
  radius <- sqrt(-hvmf_minkowski_inner_product(resultant, resultant))
  expect_equal(fit$mu, resultant / radius, tolerance = 1e-12)
  expect_equal(fit$kappa, sum(weights) / (radius - sum(weights)), tolerance = 1e-12)
})

test_that("HvMF H^2 MLE rejects degenerate data", {
  x <- hyperboloid_point(0.75, 0.3)
  degenerate_data <- rbind(x, x, x)

  expect_error(
    hvmf_mle_hq(degenerate_data),
    "Degenerate or near-degenerate HvMF MLE"
  )
})

test_that("general HvMF MLE respects integer weights and solves all score equations", {
  q <- 10L
  set.seed(3102)
  z <- matrix(rnorm(32 * q), 32)
  x <- cbind(sqrt(1 + rowSums(z^2)), z)
  weights <- rep(c(1, 2), length.out = nrow(x))
  weighted <- hvmf_mle_hq(x, weights = weights)
  replicated <- hvmf_mle_hq(x[rep(seq_len(nrow(x)), weights), , drop = FALSE])

  expect_equal(weighted$mu, replicated$mu, tolerance = 1e-10)
  expect_equal(weighted$kappa, replicated$kappa, tolerance = 1e-9)

  prep <- prep_hvmf_fast(
    data = x,
    theta_hat = fit_hvmf_theta(x, null = list(type = "composite")),
    control = list()
  )
  expect_lt(
    max(abs(colSums(prep$S_obs))),
    2e-7
  )
})

test_that("gof_test admits exact HvMF samples far from the vertex", {
  # A coarse derivative grid suffices to check that the data are admitted
  run <- function(data) {
    gof_test(data, "hvmf", B = 2L, seed = 1L, statistics = "ks",
             control = list(derivative_grid_size = 129L))
  }
  u <- seq(1, 6, length.out = 60)
  x <- cbind(cosh(u), sinh(u) * cos(u), sinh(u) * sin(u))
  expect_gt(max(abs(x[, 1L]^2 - rowSums(x[, -1L]^2) - 1)), 1e-12)
  expect_true(all(is.finite(run(x)$bootstrap$statistics$ks)))
  expect_true(all(is.finite(run(3 * x)$bootstrap$statistics$ks)))
})
