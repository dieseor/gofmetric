spiked_theta <- function(theta, lambda) {
  normalize_restricted_spiked_normal_theta(
    list(theta = theta, lambda = lambda), length(theta))
}

test_that("restricted-spiked custom MLE agrees with weighted replicated data", {
  set.seed(4102)
  x <- rrestricted_spiked_normal(20L, c(0.75, -0.3), 1.2)
  weights <- c(1, 2, 3, 1, 2, 1, 3, 2, 1, 2, 1, 3, 2, 1, 2, 3, 1, 2, 3, 1)
  weighted <- fit_restricted_spiked_normal_theta(x, weights = weights,
                            null = list(type = "composite"))
  replicated <- fit_restricted_spiked_normal_theta(
    x[rep(seq_len(nrow(x)), weights), , drop = FALSE],
    null = list(type = "composite")
  )
  expect_equal(weighted$theta, replicated$theta, tolerance = 1e-8)
  expect_equal(weighted$lambda, replicated$lambda, tolerance = 1e-7)
  expect_equal(weighted$Sigma, replicated$Sigma, tolerance = 1e-7)
})

test_that("restricted-spiked lambda can reach zero only in bootstrap refits", {
  x <- rbind(
    c(-1, 0),
    c(1, 0),
    c(0, -2),
    c(0, 2)
  )
  expect_error(
    fit_restricted_spiked_normal_theta(x, null = list(type = "composite")),
    "profiled radius"
  )
  x <- rbind(c(1.05, 0), c(0.55, 0), c(0.8, 0.25), c(0.8, -0.25))
  theta <- list(theta = c(0.8, 0), lambda = 0, allow_boundary_lambda_zero = TRUE)
  expect_error(gof_test(x, "restricted_spiked_normal", theta = theta),
               "lambda must be")
  expect_error(
    fit_restricted_spiked_normal_theta(x, null = list(type = "composite")),
    "lambda must be"
  )

  x <- rbind(x, c(5, 0))
  fit <- gof_test(
    x, "restricted_spiked_normal", bootstrap = "reestimated", B = 1L,
    multipliers = list(generator = function(n) c(rep(1, n - 1L), 0),
                       mean = 0.8, sd = 0.4)
  )
  expect_gt(fit$observed$theta_hat$lambda, 0)
  refit <- fit_restricted_spiked_normal_theta(x, c(1, 1, 1, 1, 0),
                                               list(type = "composite"))
  expect_identical(refit$lambda, 0)
})

test_that("restricted-spiked analytical score matches numerical likelihood derivatives", {
  theta <- c(0.6, -0.3, 0.2, 0.1, -0.4)
  lambda <- 2.5
  point <- matrix(c(-0.2, 1.5, 0.3, 0.7, -1), nrow = 1L)
  parameter <- c(theta, lambda)
  loglik <- function(par) {
    gaussian_mean_loglik(point, spiked_theta(theta = head(par, -1L), lambda = tail(par, 1L)))
  }
  step <- 1e-6
  numerical <- vapply(seq_along(parameter), function(j) {
    offset <- replace(numeric(length(parameter)), j, step)
    (loglik(parameter + offset) - loglik(parameter - offset)) / (2 * step)
  }, numeric(1L))
  score <- restricted_gaussian_score(
    point, restricted_spiked_normal_gaussian(spiked_theta(theta = theta, lambda = lambda))
  )
  expect_equal(as.numeric(score), numerical, tolerance = 5e-6)
})

test_that("restricted-spiked Fisher information matches the closed form", {
  theta <- spiked_theta(theta = c(0.7, -0.2, 0.4), lambda = 1.3)
  fisher <- restricted_gaussian_information(restricted_spiked_normal_gaussian(theta))
  uu <- tcrossprod(theta$u)
  expected <- matrix(0, 4L, 4L)
  expected[1:3, 1:3] <-
    uu / 2.3 + (1 + 1.3^2 / (2.3 * theta$radius^2)) * (diag(3) - uu)
  expected[4L, 4L] <- 1 / (2 * 2.3^2)
  expect_equal(unname(fisher), expected, tolerance = 1e-14)
})
