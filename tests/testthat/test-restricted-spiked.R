spiked_theta <- function(...) normalize_restricted_spiked_normal_theta(list(...))


test_that("restricted-spiked covariance has the prescribed spectrum", {
  theta <- c(1, -2, 0.5, 0.75, -1.25)
  lambda <- 3.5
  fitted <- normalize_restricted_spiked_normal_theta(list(theta = theta, lambda = lambda))
  eig <- eigen(fitted$Sigma, symmetric = TRUE)
  expect_equal(sort(eig$values), sort(c(1 + lambda, rep(1, 4L))),
               tolerance = 1e-12)
  expect_equal(drop(fitted$Sigma %*% fitted$u), (1 + lambda) * fitted$u,
               tolerance = 1e-12)
  expect_equal(fitted$Sigma, t(fitted$Sigma), tolerance = 1e-14)
  expect_true(all(eig$values > 0))
})

test_that("restricted-spiked simulation has the specified moments", {
  set.seed(4101)
  theta <- c(0.8, -0.4)
  lambda <- 1.75
  x <- rrestricted_spiked_normal(50000L, theta, lambda)
  target <- normalize_restricted_spiked_normal_theta(list(theta = theta, lambda = lambda))$Sigma
  expect_equal(colMeans(x), theta, tolerance = 0.025)
  expect_equal(
    stats::cov(x) * (nrow(x) - 1) / nrow(x), target, tolerance = 0.04)
})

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

test_that("restricted-spiked custom MLE attains the grid-checked profile maximum", {
  set.seed(4104)
  x <- rrestricted_spiked_normal(80L, c(0.8, -0.25, 0.5), 2)
  fitted <- fit_restricted_spiked_normal_theta(
    x, null = list(type = "composite")
  )
  xbar <- colMeans(x)
  S <- crossprod(sweep(x, 2L, xbar, FUN = "-")) / nrow(x)
  diagnostic <- restricted_spiked_normal_profile_maximize(xbar, S, grid_size = 10001L)
  grid_best <- spiked_theta(theta = diagnostic$r * diagnostic$u,
                            lambda = diagnostic$lambda)
  expect_equal(gaussian_mean_loglik(x, fitted),
               gaussian_mean_loglik(x, grid_best), tolerance = 2e-7)
  expect_equal(fitted$lambda, diagnostic$lambda, tolerance = 2e-5)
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
               "lambda must be a strictly positive")
  expect_error(
    fit_restricted_spiked_normal_theta(x, null = list(type = "composite")),
    "lambda must be a strictly positive"
  )

  x <- rbind(x, c(5, 0))
  fit <- gof_test(
    x, "restricted_spiked_normal", bootstrap = "reestimated", B = 1L,
    multipliers = list(generator = function(n) c(rep(1, n - 1L), 0),
                       mean = 0.8, sd = 0.4),
    keep = list(bootstrap_thetas = TRUE)
  )
  expect_gt(fit$observed$theta_hat$lambda, 0)
  expect_identical(fit$bootstrap$theta_star[[1L]]$lambda, 0)
})

test_that("restricted-spiked model is orthogonally equivariant", {
  set.seed(4106)
  theta <- c(0.9, -0.5, 0.4)
  lambda <- 1.4
  x <- rrestricted_spiked_normal(120L, theta, lambda)
  Q <- qr.Q(qr(matrix(rnorm(9L), 3L, 3L)))
  fit <- fit_restricted_spiked_normal_theta(x, null = list(type = "composite"))
  rotated_fit <- fit_restricted_spiked_normal_theta(x %*% Q, null = list(type = "composite"))
  expect_equal(rotated_fit$theta, drop(t(Q) %*% fit$theta), tolerance = 1e-6)
  expect_equal(rotated_fit$lambda, fit$lambda, tolerance = 1e-6)
  expect_equal(rotated_fit$Sigma, t(Q) %*% fit$Sigma %*% Q, tolerance = 1e-6)
})

test_that("restricted-spiked analytical score matches numerical gradients across dimensions", {
  configurations <- list(
    list(theta = c(0.7, -0.4), lambda = 1e-4),
    list(theta = c(0.8, 0.2), lambda = 0.35),
    list(theta = c(0.6, -0.3, 0.2, 0.1, -0.4), lambda = 2.5)
  )
  step <- 1e-6
  for (configuration in configurations) {
    d <- length(configuration$theta)
    points <- rrestricted_spiked_normal(
      4L,
      configuration$theta,
      configuration$lambda
    )
    for (i in seq_len(nrow(points))) {
      point <- points[i, , drop = FALSE]
      parameter <- c(configuration$theta, configuration$lambda)
      numeric_gradient <- vapply(seq_along(parameter), function(j) {
        left <- parameter
        right <- parameter
        left[[j]] <- left[[j]] - step
        right[[j]] <- right[[j]] + step
        (
          gaussian_mean_loglik(point, spiked_theta(theta = right[seq_len(d)], lambda = right[[d + 1L]])) -
            gaussian_mean_loglik(point,
                       spiked_theta(theta = left[seq_len(d)], lambda = left[[d + 1L]]))
        ) / (2 * step)
      }, numeric(1L))
      score <- restricted_gaussian_score(
        point, restricted_spiked_normal_gaussian(spiked_theta(
          theta = configuration$theta, lambda = configuration$lambda))
      )
      expect_equal(as.numeric(score), numeric_gradient, tolerance = 5e-6)
    }
  }
})

test_that("restricted-spiked Fisher information is symmetric and positive", {
  theta <- spiked_theta(theta = c(0.7, -0.2, 0.4), lambda = 1.3)
  fisher <- restricted_gaussian_information(
    restricted_spiked_normal_gaussian(theta))
  # Closed form: blocks u u' / (1 + lambda) + (1 + lambda^2 / ((1 + lambda)
  # r^2)) (I - u u') and 1 / (2 (1 + lambda)^2)
  uu <- tcrossprod(theta$u)
  expect_equal(unname(fisher[1:3, 1:3]),
               uu / 2.3 + (1 + 1.3^2 / (2.3 * theta$radius^2)) * (diag(3) - uu),
               tolerance = 1e-14)
  expect_equal(fisher[4L, 4L], 1 / (2 * 2.3^2), tolerance = 1e-14)
  expect_equal(fisher, t(fisher), tolerance = 1e-14)
  expect_true(all(eigen(fisher, symmetric = TRUE, only.values = TRUE)$values > 0))
  expect_equal(unname(fisher[1:3, 4L]), rep(0, 3L), tolerance = 1e-14)
  expect_equal(unname(fisher[4L, 1:3]), rep(0, 3L), tolerance = 1e-14)
})

test_that("restricted-spiked fast preparation uses its own score and Fisher information", {
  set.seed(4108)
  # Interior fitted spike: the model rejects the non-identified lambda = 0
  x <- rrestricted_spiked_normal(80L, c(0.8, -0.3), 2)
  spec <- make_restricted_spiked_normal_spec()
  theta_hat <- spec$fit_theta(x, null = list(type = "composite"))
  prep <- spec$fast_multiplier_prepare(
    x, theta_hat,
    control = list(derivative_method = "score_mc", derivative_mc_size = 400L,
                   derivative_mc_seed = 4109L)
  )
  g <- restricted_spiked_normal_gaussian(theta_hat)
  expected_score <- restricted_gaussian_score(x, g)
  expected_fisher <- restricted_gaussian_information(g)
  expect_equal(prep$S_obs, expected_score, tolerance = 1e-12)
  expect_equal(prep$Vhat, expected_fisher, tolerance = 1e-12)
  expect_identical(prep$vhat_method, "restricted_spiked_analytic_fisher")
  expect_equal(dim(prep$S_obs), c(nrow(x), ncol(x) + 1L))
  expect_equal(dim(prep$Psi_aux), c(400L, ncol(x) + 1L))
})
