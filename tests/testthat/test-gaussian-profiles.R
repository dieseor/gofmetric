gaussian_test_theta_to_state <- function(theta, q) {
  list(
    mu = theta[seq_len(q)],
    Sigma = ivech(theta[q + seq_len(q * (q + 1L) / 2L)], q)
  )
}

test_that("Gaussian Fisher information equals the negative expected Hessian", {
  skip_if_not_installed("numDeriv")
  q <- 2L
  mu <- c(0.2, -0.3)
  Sigma <- matrix(c(0.8, 0.16, 0.16, 0.5), q)
  information <- gaussian_fisher_information_vech(Sigma)

  expected_log_likelihood <- function(value) {
    state <- gaussian_test_theta_to_state(value, q)
    shift <- state$mu - mu
    log_det <- as.numeric(determinant(state$Sigma, logarithm = TRUE)$modulus)
    -0.5 * (log_det + sum(diag(solve(state$Sigma, Sigma + tcrossprod(shift)))))
  }
  expected_hessian <- numDeriv::hessian(expected_log_likelihood, c(mu, vech(Sigma)))
  expect_equal(-expected_hessian, information, tolerance = 1e-7)
})

test_that("quadratic-form profiles are chi-squared at the centre and finite", {
  mvn_theta <- normalize_mvnormal_theta(list(mu = c(0, 0), Sigma = diag(2)))
  mvn_probability <- make_mvnormal_spec()$profile_eval(
    omega = c(0, 0), t = 1,
    theta = mvn_theta
  )
  expect_equal(mvn_probability, stats::pchisq(1, df = 2), tolerance = 1e-12)

  lg_theta <- normalize_logistic_gaussian_theta(list(mu_ilr = 0, Sigma_ilr = matrix(1, 1, 1)))
  lg_probability <- make_logistic_gaussian_spec("both")$profile_eval(
    omega = c(0.5, 0.5), t = 1,
    theta = lg_theta
  )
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

test_that("known covariance uses the same mean scores and information block", {
  x <- rbind(c(0, 1), c(1, 0), c(1, 2))
  Sigma <- matrix(c(2, .4, .4, 1), 2)
  spec <- make_mvnormal_spec("mu")
  theta <- spec$fit_theta(x, null = list(type = "composite", fixed = list(Sigma = Sigma)))
  fast <- spec$fast_multiplier_prepare(x, theta, list(derivative_mc_size = 12L,
                                                      derivative_mc_seed = 31L))
  info <- gaussian_fisher_information_vech(Sigma)[1:2, 1:2]
  score <- function(z) gaussian_score_matrix_vech(z, theta$mu, Sigma)[, 1:2]
  expect_identical(fast$S_obs, score(x) %*% solve(info))
  expect_identical(fast$Psi_aux, score(fast$aux_sample))
})
