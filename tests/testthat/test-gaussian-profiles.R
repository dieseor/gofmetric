gaussian_test_theta_to_state <- function(theta, q) {
  list(
    mu = theta[seq_len(q)],
    Sigma = ivech(theta[q + seq_len(q * (q + 1L) / 2L)], q)
  )
}

test_that("Gaussian scores are the influence functions times the information", {
  skip_if_not_installed("numDeriv")
  q <- 2L
  mu <- c(0.2, -0.3)
  Sigma <- matrix(c(0.8, 0.16, 0.16, 0.5), q)

  # The information is minus the expected Hessian
  expected_log_likelihood <- function(value) {
    state <- gaussian_test_theta_to_state(value, q)
    shift <- state$mu - mu
    log_det <- as.numeric(determinant(state$Sigma, logarithm = TRUE)$modulus)
    -0.5 * (log_det + sum(diag(solve(state$Sigma, Sigma + tcrossprod(shift)))))
  }
  information <- -numDeriv::hessian(expected_log_likelihood, c(mu, vech(Sigma)))

  theta <- normalize_mvnormal_theta(list(mu = mu, Sigma = Sigma), q)
  free <- list(both = 1:5, mu = 1:2, sigma = 3:5)
  for (unknown in names(free)) {
    prepare <- function(data) {
      make_mvnormal_spec(unknown)$fast_multiplier_prepare(
        data, theta, list(derivative_mc_size = 12L, derivative_mc_seed = 31L))
    }
    # Both at the auxiliary sample
    prep <- prepare(prepare(diag(2))$aux_sample)
    rows <- free[[unknown]]
    expect_equal(prep$Psi_aux, prep$S_obs %*% information[rows, rows],
                 tolerance = 1e-7)
    # Fixing a parameter does not change the influence functions of the other
    if (unknown == "both") influence <- prep$S_obs
    expect_equal(prep$S_obs, influence[, rows])
  }
})

test_that("quadratic-form profiles are chi-squared at the centre and finite", {
  mvn_theta <- normalize_mvnormal_theta(list(mu = c(0, 0), Sigma = diag(2)), 2L)
  mvn_probability <- make_mvnormal_spec()$profile(mvn_theta)(c(0, 0), 1)
  expect_equal(mvn_probability, stats::pchisq(1, df = 2), tolerance = 1e-12)

  lg_theta <- normalize_mvnormal_theta(list(mu = 0, Sigma = matrix(1)), 1L)
  lg_probability <- make_logistic_gaussian_spec("both")$profile(lg_theta)(0, 1)
  expect_equal(
    lg_probability,
    stats::pchisq(1, df = 1),
    tolerance = 1e-12
  )

  # The CDF must remain finite for an ill-conditioned quadratic form
  ill_prob <- mvnormal_quadform_cdf(
    q = 247,
    lambda = c(
      8.88904185274295,
      2.81096184712308,
      0.888904185274295,
      0.281096184712308,
      0.0888904185274296,
      0.0281096184712308,
      0.00888904185274296,
      0.00281096184712308,
      0.000888904185274296,
      0.000281096184712308,
      0.0000888904185274297,
      0.0000281096184712308,
      0.00000888904185274296
    ),
    delta = rep(75, 13)
  )
  expect_true(is.finite(ill_prob))
  expect_true(ill_prob >= 0 && ill_prob <= 1)
})

test_that("unresolved thresholds fall back to a batched, seeded Monte Carlo", {
  local_mocked_bindings(mvnormal_quadform_one_auto = function(...) NA_real_)
  # The Monte Carlo has its own seed and preserves the caller's RNG
  set.seed(17)
  before <- .Random.seed
  expect_message(p <- mvnormal_quadform_cdf(c(0, 1e-12, 100), c(.5, 1)),
                 "Monte Carlo evaluation of 2 quadratic-form probabilities",
                 fixed = TRUE)
  expect_identical(.Random.seed, before)
  expect_identical(p, c(0, 0, 1))
})
test_that("finite Gaussian profile radii cannot silently overflow the CDF", {
  x <- rbind(c(-7e153, 0), c(7e153, 0), c(0, 0), c(0, 1e152))
  run <- function(x, variance) {
    gof_test(x, "mvnormal", theta = list(mu = c(0, 0), Sigma = diag(variance, 2)),
             B = 2L, seed = 1L, keep = list(observed_profiles = TRUE))
  }
  expect_error(run(x, 8e307), "Quadratic-form thresholds must be finite")
  scaled <- x / sqrt(8e307)
  fit <- run(scaled, 1)
  reference <- pchisq(sum((scaled[1L, ] - scaled[2L, ])^2),
                     df = 2, ncp = sum(scaled[1L, ]^2))
  expect_equal(fit$observed$ks$theoretical_profile[1L, 2L], reference)
})
