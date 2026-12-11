test_that("MVN and logistic-Gaussian profiles reduce to chi-squared CDFs at the centre", {
  mvn_theta <- normalize_mvnormal_theta(list(mu = c(0, 0), Sigma = diag(2)))
  mvn_probability <- make_mvnormal_spec()$profile_eval(
    omega = c(0, 0), t = 1,
    theta = mvn_theta
  )
  expect_equal(mvn_probability, stats::pchisq(1, df = 2), tolerance = 1e-12)

  lg_theta <- normalize_logistic_gaussian_theta(list(mu_ilr = 0, Sigma_ilr = matrix(1, 1, 1)))
  lg_probability <- make_logistic_gaussian_spec()$profile_eval(
    omega = c(0.5, 0.5), t = 1,
    theta = lg_theta
  )
  expect_equal(
    lg_probability,
    stats::pchisq(1, df = 1),
    tolerance = 1e-12
  )
})

test_that("the quadratic-form Monte Carlo fallback preserves the caller's RNG", {
  settings <- list(
    mc_label = "test",
    mc_abs_error = 1,
    mc_batch_size = 1000L,
    mc_conf_level = 0.95,
    mc_seed = 41L
  )
  set.seed(17)
  before <- .Random.seed
  expect_message(p <- mvnormal_quadform_mc_cdf(
    q = c(0.5, 1, 2),
    canonical = list(lambda = 1, h = 1, delta = 0),
    settings = settings
  ), "Monte Carlo evaluation of 3")
  expect_identical(.Random.seed, before)
  # mc_abs_error = 1 stops after one batch of 1000 draws
  expect_true(all(p * 1000 == round(p * 1000)))
  expect_true(all(diff(p) >= 0))
})
