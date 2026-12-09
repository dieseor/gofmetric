test_that("normal weighted estimators match analytic formulas", {
  x <- c(0, 2)
  weights <- c(1, 3)

  spec_mu <- make_normal_spec(unknown_param = "mu")
  theta_mu <- spec_mu$fit_theta(
    data = x,
    weights = weights,
    null = list(type = "composite", fixed = list(sigma = 1)),
    control = list()
  )
  expect_equal(theta_mu$mu, 1.5, tolerance = 1e-12)
  expect_equal(theta_mu$sigma, 1, tolerance = 1e-12)

  spec_sigma <- make_normal_spec(unknown_param = "sigma")
  theta_sigma <- spec_sigma$fit_theta(
    data = x,
    weights = weights,
    null = list(type = "composite", fixed = list(mu = 1)),
    control = list()
  )
  expect_equal(theta_sigma$mu, 1, tolerance = 1e-12)
  expect_equal(theta_sigma$sigma, 1, tolerance = 1e-12)

  spec_both <- make_normal_spec(unknown_param = "both")
  theta_both <- spec_both$fit_theta(
    data = x,
    weights = weights,
    null = list(type = "composite"),
    control = list()
  )
  expect_equal(theta_both$mu, 1.5, tolerance = 1e-12)
  expect_equal(theta_both$sigma, sqrt(0.75), tolerance = 1e-12)

  theta_simple <- spec_both$fit_theta(
    data = x,
    weights = NULL,
    null = list(type = "simple", theta = list(mu = 0, sigma = 2)),
    control = list()
  )
  expect_equal(theta_simple$mu, 0, tolerance = 1e-12)
  expect_equal(
    theta_simple$sigma,
    2,
    tolerance = 1e-12
  )
})

test_that("normal composite nulls run for mu, sigma and both", {
  x <- c(-0.8, -0.2, 0.1, 0.5, 1.4, 2.0)
  ks_grid <- list(
    omega_grid = seq(-1.5, 2.5, length.out = 3),
    t_grid = c(0.3, 0.8)
  )

  result_mu <- gof_test(
    x, "normal", null = list(type = "composite", fixed = list(sigma = 1)),
    ks_grid = ks_grid, B = 5, seed = 11, bootstrap = "reestimated",
    keep = list(bootstrap_statistics = TRUE))
  expect_equal(result_mu$observed$theta_hat$mu, mean(x))
  expect_equal(result_mu$observed$theta_hat$sigma, 1)
  expect_equal(length(result_mu$bootstrap$statistics$ks), 5)
  expect_equal(length(result_mu$bootstrap$statistics$cvm), 5)

  result_sigma <- gof_test(
    x, "normal", null = list(type = "composite", fixed = list(mu = 0)),
    ks_grid = ks_grid, B = 5, seed = 12, bootstrap = "reestimated",
    keep = list(bootstrap_statistics = TRUE))
  expect_equal(result_sigma$observed$theta_hat$sigma, sqrt(mean(x^2)))
  expect_equal(result_sigma$observed$theta_hat$mu, 0)

  result_both <- gof_test(x, "normal", null = list(type = "composite"),
                          ks_grid = ks_grid, B = 5, seed = 13,
                          bootstrap = "reestimated",
                          keep = list(bootstrap_statistics = TRUE))
  expect_true(is.finite(result_both$observed$theta_hat$mu))
  expect_true(is.finite(result_both$observed$theta_hat$sigma))
})
