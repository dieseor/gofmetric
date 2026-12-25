test_that("the logistic Gaussian test is the normal test of the ilr coordinates", {
  set.seed(1)
  x <- prop.table(matrix(rexp(18), 6), 1)
  for (method in c("fast", "reestimated")) {
    expect_identical(
      gof_test(x, "logistic_gaussian", bootstrap = method, B = 9, seed = 1)$inference,
      gof_test(logistic_gaussian_ilr_matrix(x), "mvnormal", bootstrap = method,
               B = 9, seed = 1)$inference)
  }
})

test_that("AR(1) covariance and its derivative agree with the model", {
  R <- logistic_gaussian_ar1_covariance(5, 0.5)

  expect_equal(
    R[1, ],
    c(1, 0.5, 0.25, 0.125, 0.0625),
    tolerance = 1e-14
  )
  d <- 5L
  rho <- 0.35
  h <- 1e-6

  analytic <- logistic_gaussian_ar1_covariance_deriv(d, rho)
  numeric <- (
    logistic_gaussian_ar1_covariance(d, rho + h) -
      logistic_gaussian_ar1_covariance(d, rho - h)
  ) / (2 * h)

  expect_equal(analytic, numeric, tolerance = 1e-7)
})

test_that("AR(1) fast bootstrap runs in smoke size", {
  set.seed(640)

  x <- prop.table(matrix(rexp(75), 25), 1)

  result <- gof_test(x, "logistic_gaussian_ar1", B = 5, seed = 123,
                     control = list(derivative_mc_size = 100,
                                    derivative_mc_seed = 321))

  expect_identical(result$bootstrap$used, "fast")
  expect_true(result$inference$ks$p_value >= 0 &&
              result$inference$ks$p_value <= 1)
  expect_true(result$inference$cvm$p_value >= 0 &&
              result$inference$cvm$p_value <= 1)
})

test_that("AR(1) fit maximizes the normal likelihood in rho", {
  set.seed(701)
  # With few observations the likelihood can have several maxima
  for (n in c(2:5, 80L)) for (d in c(2L, 5L)) {
    z <- mvtnorm::rmvnorm(n, sigma = logistic_gaussian_ar1_covariance(d, -.7))
    fit <- fit_logistic_gaussian_ar1_theta(z, null = list(type = "composite"))
    loglik <- function(rho) {
      gaussian_mean_loglik(z, list(
        mu = fit$mu, Sigma = logistic_gaussian_ar1_covariance(d, rho)))
    }
    expect_gt(loglik(fit$rho),
              max(vapply(seq(-.995, .995, .001), loglik, 0)) - 1e-9)
  }
})

test_that("AR(1) weighted MLE is the weighted ilr mean and a score root", {
  set.seed(704)
  z <- mvtnorm::rmvnorm(150, sigma = logistic_gaussian_ar1_covariance(5, .4))
  weights <- rexp(nrow(z))
  fit <- fit_logistic_gaussian_ar1_theta(z, weights = weights,
                                         null = list(type = "composite"))
  probability_weights <- weights / sum(weights)
  expect_equal(fit$mu, colSums(z * probability_weights), tolerance = 1e-12)
  score <- restricted_gaussian_score(z, logistic_gaussian_ar1_gaussian(fit))
  expect_lt(max(abs(colSums(score * probability_weights))), 1e-8)
})
