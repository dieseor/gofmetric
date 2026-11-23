test_that("generic controls default to auto and take precedence over LG aliases", {
  expect_identical(mvnormal_quadform_settings(list())$method, "auto")
  expect_identical(
    mvnormal_quadform_settings(list(
      mvnormal_quadform_method = "davies",
      logistic_gaussian_quadform_method = "hbe"
    ))$method,
    "davies"
  )
})

test_that("the shared evaluator is used by both MVN and logistic-Gaussian adapters", {
  mvn_theta <- normalize_mvnormal_theta(list(mu = c(0, 0), Sigma = diag(2)))
  mvn_probability <- make_mvnormal_spec()$profile_eval(
    omega = c(0, 0), t = 1,
    theta = mvn_theta,
    control = list(mvnormal_quadform_method = "auto")
  )
  expect_equal(mvn_probability, stats::pchisq(1, df = 2), tolerance = 1e-12)

  lg_theta <- normalize_logistic_gaussian_theta(list(mu_ilr = 0, Sigma_ilr = matrix(1, 1, 1)))
  lg_probability <- make_logistic_gaussian_spec()$profile_eval(
    omega = c(0.5, 0.5), t = 1,
    theta = lg_theta,
    control = list(mvnormal_quadform_method = "auto")
  )
  expect_equal(lg_probability, stats::pchisq(1, df = 1), tolerance = 1e-12)
})

test_that("the quadratic-form Monte Carlo fallback preserves the caller's RNG", {
  settings <- list(mc_label = "test", mc_abs_error = 1,
                   mc_batch_size = 1000L, mc_conf_level = 0.95,
                   mc_seed = 41L)
  set.seed(17)
  before <- .Random.seed
  result <- suppressMessages(mvnormal_quadform_mc_cdf(
    q = c(0.5, 1, 2),
    canonical = list(lambda = 1, h = 1, delta = 0),
    settings = settings
  ))
  expect_identical(.Random.seed, before)
  expect_identical(result$n, 1000L)
  expect_true(all(diff(result$probability) >= 0))
  expect_true(all(result$probability >= result$interval[, "lower"] &
                  result$probability <= result$interval[, "upper"]))
})
