test_that("logistic Gaussian ilr transform is invertible", {
  x3 <- rbind(
    c(0.2, 0.3, 0.5),
    c(0.5, 0.2, 0.3),
    c(0.25, 0.35, 0.40)
  )
  z3 <- logistic_gaussian_ilr_matrix(x3)
  x3_back <- logistic_gaussian_ilr_to_simplex(z3, ambient_dim = 3)
  expect_equal(x3_back, x3, tolerance = 1e-12)

  x4 <- rbind(
    c(0.10, 0.20, 0.30, 0.40),
    c(0.25, 0.25, 0.25, 0.25)
  )
  z4 <- logistic_gaussian_ilr_matrix(x4)
  x4_back <- logistic_gaussian_ilr_to_simplex(z4, ambient_dim = 4)
  expect_equal(x4_back, x4, tolerance = 1e-12)
})

test_that("logistic Gaussian weighted fit agrees with replicated-data fit", {
  set.seed(101)
  x <- rlogistic_gaussian_simplex(
    n = 12,
    mu_ilr = c(0.3, -0.4),
    Sigma_ilr = matrix(c(0.40, 0.10, 0.10, 0.25), nrow = 2L)
  )
  weights <- c(1, 2, 1, 3, 2, 1, 2, 1, 3, 2, 1, 2)

  fit_weighted <- fit_logistic_gaussian_theta(
    data = normalize_logistic_gaussian_data(x),
    weights = weights,
    null = list(type = "composite"),
    unknown_param = "both"
  )
  x_replicated <- x[rep(seq_len(nrow(x)), times = weights), , drop = FALSE]
  fit_replicated <- fit_logistic_gaussian_theta(
    data = normalize_logistic_gaussian_data(x_replicated),
    null = list(type = "composite"),
    unknown_param = "both"
  )

  expect_equal(fit_weighted$mu_ilr, fit_replicated$mu_ilr, tolerance = 1e-12)
  expect_equal(
    fit_weighted$Sigma_ilr,
    fit_replicated$Sigma_ilr,
    tolerance = 1e-12
  )
})

test_that("logistic Gaussian fast preparation uses Gaussian MLE influence correction", {
  set.seed(1101)
  x <- rlogistic_gaussian_simplex(
    n = 12,
    mu_ilr = c(0.25, -0.35),
    Sigma_ilr = matrix(c(0.45, 0.08, 0.08, 0.30), nrow = 2L)
  )
  spec <- make_logistic_gaussian_spec(unknown_param = "both")
  x_data <- normalize_logistic_gaussian_data(x)
  theta_hat <- spec$fit_theta(
    data = x_data,
    weights = NULL,
    null = list(type = "composite"),
    control = list()
  )
  # KS and CvM share the sample preparation
  ks_prep <- prep_sample_obs(
    x_data,
    build_sample_omega_grid(spec, x_data),
    spec,
    theta_hat,
    control = list(),
    light = TRUE,
    keep_profiles = FALSE,
    n_cores = 1L
  )
  prep <- spec$fast_multiplier_prepare(
    spec = spec,
    data = x_data,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = ks_prep,
    control = list(
      derivative_mc_size = 700L,
      derivative_mc_seed = 1102L
    )
  )

  d <- length(theta_hat$mu_ilr)
  p_sigma <- d * (d + 1L) / 2L
  centered_obs <- sweep(logistic_gaussian_ilr_matrix(x), 2L, theta_hat$mu_ilr, FUN = "-")
  expected_if <- cbind(
    centered_obs,
    t(vapply(seq_len(nrow(centered_obs)), function(i) {
      rr <- centered_obs[i, , drop = FALSE]
      vech(crossprod(rr) - theta_hat$Sigma_ilr)
    }, numeric(p_sigma)))
  )

  expect_identical(prep$vhat_method,
                   "fitted_gaussian_influence_reparameterization")
  expect_equal(dim(prep$S_obs), c(nrow(x), d + p_sigma))
  expect_equal(dim(prep$Psi_aux), c(700, d + p_sigma))
  expect_equal(dim(prep$Vhat), c(d + p_sigma, d + p_sigma))
  expect_equal(dim(prep$D$aux_order_matrix), c(nrow(x), 700L))
  expect_equal(prep$S_obs, expected_if, tolerance = 1e-12)
  expect_equal(prep$Vhat, diag(d + p_sigma), tolerance = 1e-12)
  expect_lt(prep$vhat_diagnostics$score_mean_aux_norm, 0.35)
})

test_that("AR(1) covariance has the intended structure and derivative", {
  R <- logistic_gaussian_ar1_covariance(5, 0.5)

  expect_equal(diag(R), rep(1, 5), tolerance = 0)
  expect_equal(
    R[1, ],
    c(1, 0.5, 0.25, 0.125, 0.0625),
    tolerance = 1e-14
  )
  expect_gt(min(eigen(R, symmetric = TRUE, only.values = TRUE)$values), 0)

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

test_that("AR(1) Fisher information is positive definite", {
  theta <- normalize_logistic_gaussian_ar1_theta(list(
    mu_ilr = rep(0, 5),
    rho = 0.5
  ))

  information <- logistic_gaussian_ar1_fisher_information(theta)
  eig <- eigen(information, symmetric = TRUE, only.values = TRUE)$values

  expect_gt(min(eig), 0)
})

test_that("AR(1) fast bootstrap runs in smoke size", {
  set.seed(640)

  x <- rlogistic_gaussian_ar1(
    n = 25,
    mu_ilr = c(0, 0),
    rho = 0.4
  )

  result <- gof_test(x, "logistic_gaussian_ar1", B = 5, seed = 123,
                     control = list(derivative_mc_size = 100,
                                    derivative_mc_seed = 321))

  expect_identical(result$bootstrap$used, "fast")
  expect_true(result$inference$ks$p_value >= 0 &&
              result$inference$ks$p_value <= 1)
  expect_true(result$inference$cvm$p_value >= 0 &&
              result$inference$cvm$p_value <= 1)
  expect_equal(length(result$observed$theta_hat$mu_ilr), 2L)
  expect_true(is.finite(result$observed$theta_hat$rho))
  expect_lt(abs(result$observed$theta_hat$rho), 1)
})

test_that("AR(1) scalar profile likelihood equals the matrix likelihood", {
  set.seed(701)

  for (d in c(2L, 5L)) {
    x <- rlogistic_gaussian_ar1(
      n = 80,
      mu_ilr = rep(0, d),
      rho = 0.5
    )

    z <- logistic_gaussian_ilr_matrix(x)
    mu_hat <- colMeans(z)
    centered <- sweep(z, 2L, mu_hat, FUN = "-")
    weights <- rep(1 / nrow(z), nrow(z))

    moments <- logistic_gaussian_ar1_profile_moments(
      centered,
      weights
    )

    for (rho in c(-0.7, -0.2, 0, 0.3, 0.5, 0.8)) {
      Sigma <- logistic_gaussian_ar1_covariance(d, rho)
      Sigma_inv <- solve(Sigma)

      matrix_value <- -0.5 * (
        as.numeric(determinant(Sigma, logarithm = TRUE)$modulus) +
          sum(weights * rowSums((centered %*% Sigma_inv) * centered))
      )

      scalar_value <-
        logistic_gaussian_ar1_profile_loglik_from_moments(
          rho,
          moments
        )

      expect_equal(
        scalar_value,
        matrix_value,
        tolerance = 1e-11
      )
    }
  }
})

# Reference: maximize the matrix profile likelihood in rho with optimize().
ar1_rho_by_optimize <- function(centered, weights, rho_bound = 0.995) {
  d <- ncol(centered)
  profile_loglik <- function(rho) {
    Sigma <- logistic_gaussian_ar1_covariance(d, rho)
    logdet <- as.numeric(determinant(Sigma, logarithm = TRUE)$modulus)
    sum(weights *
        (-0.5 * logdet - 0.5 * rowSums((centered %*% solve(Sigma)) * centered)))
  }
  list(rho = stats::optimize(profile_loglik, c(-rho_bound, rho_bound),
                             maximum = TRUE, tol = 1e-9)$maximum)
}

test_that("AR(1) cubic roots contain the profile-likelihood maximizer", {
  set.seed(702)

  for (d in c(2L, 5L)) {
    for (rho0 in c(-0.6, 0, 0.3, 0.7)) {
      x <- rlogistic_gaussian_ar1(
        n = 120,
        mu_ilr = rep(0, d),
        rho = rho0
      )

      z <- logistic_gaussian_ilr_matrix(x)
      centered <- sweep(z, 2L, colMeans(z), FUN = "-")
      weights <- rep(1 / nrow(z), nrow(z))

      rho <- fit_logistic_gaussian_ar1_rho_global(
        centered,
        weights
      )

      optimize_fit <- ar1_rho_by_optimize(centered, weights)

      # Global candidate evaluation cannot be worse than a
      # one-dimensional optimize() search on the same interval.
      moments <- logistic_gaussian_ar1_profile_moments(centered, weights)

      optimize_loglik <-
        logistic_gaussian_ar1_profile_loglik_from_moments(
          optimize_fit$rho,
          moments
        )

      expect_gte(
        logistic_gaussian_ar1_profile_loglik_from_moments(rho, moments) +
          1e-11,
        optimize_loglik
      )

      # In ordinary interior cases both approaches should agree closely.
      if (abs(rho) < 0.995 - 1e-12) {
        expect_equal(
          rho,
          optimize_fit$rho,
          tolerance = 1e-6
        )
      }
    }
  }
})

test_that("AR(1) global MLE satisfies the rho score equation when interior", {
  set.seed(703)

  for (d in c(2L, 5L)) {
    x <- rlogistic_gaussian_ar1(
      n = 200,
      mu_ilr = rep(0, d),
      rho = 0.5
    )

    fit <- fit_logistic_gaussian_ar1_theta(
      normalize_logistic_gaussian_data(x),
      null = list(type = "composite")
    )

    expect_lt(abs(fit$rho), 0.995 - 1e-12)

    score <- logistic_gaussian_ar1_score_matrix(x, fit)

    expect_lt(
      abs(mean(score[, "rho"])),
      1e-9
    )
  }
})

test_that("AR(1) weighted MLE is the weighted ilr mean and a score root", {
  set.seed(704)

  for (d in c(2L, 5L)) {
    x <- rlogistic_gaussian_ar1(
      n = 150,
      mu_ilr = rep(0, d),
      rho = 0.4
    )

    weights <- rexp(nrow(x))

    fit <- fit_logistic_gaussian_ar1_theta(
      normalize_logistic_gaussian_data(x),
      weights = weights,
      null = list(type = "composite")
    )

    probability_weights <- weights / sum(weights)
    expect_equal(fit$mu_ilr,
                 colSums(logistic_gaussian_ilr_matrix(x) * probability_weights),
                 tolerance = 1e-12)
    score <- logistic_gaussian_ar1_score_matrix(x, fit)

    weighted_score <- colSums(sweep(score, 1L, probability_weights, FUN = "*"))

    expect_lt(
      max(abs(weighted_score)),
      1e-8
    )
  }
})
