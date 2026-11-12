clr_distance_manual <- function(x, y) {
  clr_x <- log(x) - mean(log(x))
  clr_y <- log(y) - mean(log(y))
  sqrt(sum((clr_x - clr_y)^2))
}

test_that("AR(1) covariance has the intended structure", {
  R <- logistic_gaussian_ar1_covariance(5, 0.5)

  expect_equal(diag(R), rep(1, 5), tolerance = 0)
  expect_equal(R[1, ], c(1, 0.5, 0.25, 0.125, 0.0625),
               tolerance = 1e-14)
  expect_gt(min(eigen(R, symmetric = TRUE, only.values = TRUE)$values), 0)
})

test_that("analytic AR(1) covariance derivative matches finite differences", {
  d <- 5L
  rho <- 0.35
  h <- 1e-6

  analytic <- logistic_gaussian_ar1_covariance_derivative(d, rho)
  numeric <- (
    logistic_gaussian_ar1_covariance(d, rho + h) -
      logistic_gaussian_ar1_covariance(d, rho - h)
  ) / (2 * h)

  expect_equal(analytic, numeric, tolerance = 1e-7)
})

test_that("AR(1) MLE estimates weighted mean and gives nearly zero score", {
  set.seed(610)
  d <- 5L

  x <- rlogistic_gaussian_ar1(
    n = 200,
    mu_ilr = c(0.2, -0.1, 0.3, 0, 0.15),
    rho = 0.5
  )

  weights <- seq_len(nrow(x))
  probability_weights <- weights / sum(weights)
  z <- logistic_gaussian_ilr_matrix(x)

  fit <- fit_logistic_gaussian_ar1_theta(
    data = x,
    weights = weights,
    null = list(type = "composite")
  )

  expect_equal(
    fit$mu_ilr,
    colSums(z * probability_weights),
    tolerance = 1e-12
  )
  expect_true(is.finite(fit$rho))
  expect_lt(abs(fit$rho), 1)

  score <- logistic_gaussian_ar1_score_matrix(x, fit)
  weighted_score_mean <- colSums(
    sweep(score, 1L, probability_weights, FUN = "*")
  )
  expect_lt(max(abs(weighted_score_mean)), 1e-5)
})

test_that("AR(1) Fisher information is positive definite", {
  theta <- list(
    mu_ilr = rep(0, 5),
    rho = 0.5
  )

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

  result <- multiplier_bootstrap_logistic_gaussian_ar1(
    data = x,
    null = list(type = "composite"),
    statistics = c("ks", "cvm"),
    ks_grid = make_sample_unique_distance_ks_grid(),
    B = 5,
    seed = 123,
    n_cores = 1,
    bootstrap_method = "fast_multiplier",
    keep = list(
      observed_process = FALSE,
      bootstrap_statistics = FALSE,
      bootstrap_thetas = FALSE
    ),
    control = list(
      derivative_method = "score_mc",
      derivative_mc_size = 100,
      derivative_mc_seed = 321,
      fast_multiplier_backend = "r"
    ),
    fast_multiplier_backend = "r",
    fuse_ks_cvm = TRUE
  )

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
          sum(
            weights *
              rowSums((centered %*% Sigma_inv) * centered)
          )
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

      global <- fit_logistic_gaussian_ar1_rho_global(
        centered,
        weights
      )

      legacy <- fit_logistic_gaussian_ar1_rho_optimize(
        centered,
        weights
      )

      # Global candidate evaluation cannot be worse than the legacy
      # one-dimensional optimizer on the same interval.
      moments <- logistic_gaussian_ar1_profile_moments(
        centered,
        weights
      )

      legacy_exact <-
        logistic_gaussian_ar1_profile_loglik_from_moments(
          legacy$rho,
          moments
        )

      expect_gte(
        global$objective + 1e-11,
        legacy_exact
      )

      # In ordinary interior cases both approaches should agree closely.
      if (!global$at_boundary) {
        expect_equal(
          global$rho,
          legacy$rho,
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
      x,
      null = list(type = "composite")
    )

    expect_false(fit$fit_diagnostics$rho_at_boundary)

    score <- logistic_gaussian_ar1_score_matrix(x, fit)

    expect_lt(
      abs(mean(score[, "rho"])),
      1e-9
    )
  }
})

test_that("AR(1) weighted global MLE satisfies weighted score equations", {
  set.seed(704)

  for (d in c(2L, 5L)) {
    x <- rlogistic_gaussian_ar1(
      n = 150,
      mu_ilr = rep(0, d),
      rho = 0.4
    )

    weights <- rexp(nrow(x))

    fit <- fit_logistic_gaussian_ar1_theta(
      x,
      weights = weights,
      null = list(type = "composite")
    )

    probability_weights <- weights / sum(weights)
    score <- logistic_gaussian_ar1_score_matrix(x, fit)

    weighted_score <- colSums(
      sweep(score, 1L, probability_weights, FUN = "*")
    )

    expect_lt(
      max(abs(weighted_score)),
      1e-8
    )
  }
})

test_that("logistic Gaussian ilr transform is invertible and matches Aitchison distance", {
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

  spec <- make_logistic_gaussian_spec()
  observed_distances <- spec$distance_matrix(x3, x3, control = list())
  expected_distances <- outer(
    seq_len(nrow(x3)),
    seq_len(nrow(x3)),
    Vectorize(function(i, j) clr_distance_manual(x3[i, ], x3[j, ]))
  )

  expect_equal(observed_distances, expected_distances, tolerance = 1e-12)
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
    data = x,
    weights = weights,
    null = list(type = "composite"),
    unknown_param = "both"
  )
  x_replicated <- x[rep(seq_len(nrow(x)), times = weights), , drop = FALSE]
  fit_replicated <- fit_logistic_gaussian_theta(
    data = x_replicated,
    null = list(type = "composite"),
    unknown_param = "both"
  )

  expect_equal(fit_weighted$mu_ilr, fit_replicated$mu_ilr, tolerance = 1e-12)
  expect_equal(fit_weighted$Sigma_ilr, fit_replicated$Sigma_ilr, tolerance = 1e-12)
})

test_that("logistic Gaussian bootstrap supports simple and composite nulls", {
  set.seed(202)
  mu_ilr <- c(0.2, -0.3)
  Sigma_ilr <- matrix(c(0.35, 0.08, 0.08, 0.30), nrow = 2L)
  x <- rlogistic_gaussian_simplex(20, mu_ilr = mu_ilr, Sigma_ilr = Sigma_ilr)
  ks_grid <- NULL

  simple_null <- list(type = "simple", theta = list(mu_ilr = mu_ilr, Sigma_ilr = Sigma_ilr))
  result_1 <- multiplier_bootstrap_logistic_gaussian(
    data = x,
    null = simple_null,
    statistics = c("ks", "cvm"),
    ks_grid = ks_grid,
    B = 8,
    seed = 42,
    n_cores = 1
  )
  result_2 <- multiplier_bootstrap_logistic_gaussian(
    data = x,
    null = simple_null,
    statistics = c("ks", "cvm"),
    ks_grid = ks_grid,
    B = 8,
    seed = 42,
    n_cores = 1
  )

  expect_equal(result_1$bootstrap$statistics$ks, result_2$bootstrap$statistics$ks, tolerance = 1e-12)
  expect_equal(result_1$bootstrap$statistics$cvm, result_2$bootstrap$statistics$cvm, tolerance = 1e-12)
  expect_true(result_1$inference$ks$p_value >= 0 && result_1$inference$ks$p_value <= 1)
  expect_true(result_1$inference$cvm$p_value >= 0 && result_1$inference$cvm$p_value <= 1)
  expect_true(isTRUE(result_1$diagnostics$weighted_mle))

  composite_result <- multiplier_bootstrap_logistic_gaussian(
    data = x,
    null = list(type = "composite"),
    statistics = c("ks", "cvm"),
    ks_grid = ks_grid,
    B = 6,
    seed = 84,
    n_cores = 1,
    unknown_param = "both"
  )

  expect_true(composite_result$inference$ks$p_value >= 0 && composite_result$inference$ks$p_value <= 1)
  expect_true(composite_result$inference$cvm$p_value >= 0 && composite_result$inference$cvm$p_value <= 1)
  expect_equal(length(composite_result$observed$theta_hat$mu_ilr), 2L)
  expect_equal(dim(composite_result$observed$theta_hat$Sigma_ilr), c(2L, 2L))
})

test_that("logistic Gaussian fast preparation uses Gaussian MLE influence correction", {
  set.seed(1101)
  x <- rlogistic_gaussian_simplex(
    n = 12,
    mu_ilr = c(0.25, -0.35),
    Sigma_ilr = matrix(c(0.45, 0.08, 0.08, 0.30), nrow = 2L)
  )
  spec <- make_logistic_gaussian_spec(unknown_param = "both")
  theta_hat <- spec$fit_theta(
    data = x,
    weights = NULL,
    null = list(type = "composite"),
    control = list()
  )
  ks_grid <- list(
    omega_grid = x[1:4, , drop = FALSE],
    t_grid = c(0.35, 0.8)
  )
  ks_prep <- prepare_ks_observed_data(x, spec, theta_hat, ks_grid)
  cvm_prep <- prepare_cvm_observed_data(x, spec, theta_hat, control = list())
  prep <- spec_fast_multiplier_prepare(
    spec = spec,
    data = x,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = cvm_prep,
    control = list(
      derivative_mc_size = 700L,
      derivative_mc_seed = 1102L,
      fast_multiplier_store_paper_quantities = TRUE
    )
  )

  d <- length(theta_hat$mu_ilr)
  p_sigma <- d * (d + 1L) / 2L
  centered_obs <- sweep(logistic_gaussian_ilr_matrix(x), 2L, theta_hat$mu_ilr, FUN = "-")
  expected_if <- cbind(
    centered_obs,
    t(vapply(seq_len(nrow(centered_obs)), function(i) {
      rr <- centered_obs[i, , drop = FALSE]
      fast_multiplier_vech(crossprod(rr) - theta_hat$Sigma_ilr)
    }, numeric(p_sigma)))
  )

  expect_identical(prep$vhat_method, "fitted_gaussian_influence_reparameterization")
  expect_identical(prep$paper_Vhat_method, "analytic_expected_score_jacobian")
  expect_equal(dim(prep$S_obs), c(nrow(x), d + p_sigma))
  expect_equal(dim(prep$Psi_aux), c(700, d + p_sigma))
  expect_equal(dim(prep$Vhat), c(d + p_sigma, d + p_sigma))
  expect_equal(dim(prep$D_ks), c(nrow(ks_grid$omega_grid) * length(ks_grid$t_grid), d + p_sigma))
  expect_equal(dim(prep$D_cvm), c(nrow(x) * nrow(x), d + p_sigma))
  expect_equal(prep$S_obs, expected_if, tolerance = 1e-12)
  expect_equal(prep$Vhat, diag(d + p_sigma), tolerance = 1e-12)
  expect_equal(
    prep$paper_influence_obs,
    -prep$paper_score_obs %*% t(solve(prep$paper_Vhat)),
    tolerance = 1e-10
  )
  expect_lt(prep$vhat_diagnostics$score_mean_aux_norm, 0.35)
})

test_that("logistic Gaussian fast multiplier runs without Monte Carlo Vhat inversion", {
  set.seed(1103)
  x <- rlogistic_gaussian_simplex(
    n = 16,
    mu_ilr = c(0.2, -0.25),
    Sigma_ilr = matrix(c(0.35, 0.05, 0.05, 0.28), nrow = 2L)
  )
  ks_grid <- make_sample_unique_distance_ks_grid()
  result <- multiplier_bootstrap_logistic_gaussian(
    data = x,
    null = list(type = "composite"),
    statistics = c("ks", "cvm"),
    ks_grid = ks_grid,
    B = 4,
    seed = 1104,
    n_cores = 1,
    unknown_param = "both",
    bootstrap_method = "fast_multiplier",
    keep = list(observed_process = FALSE),
    control = list(
      derivative_mc_size = 800L,
      derivative_mc_seed = 1105L,
      fast_multiplier_cvm_block_size = 16L
    )
  )

  expect_identical(result$diagnostics$bootstrap_method, "fast_multiplier")
  expect_identical(result$diagnostics$effective_bootstrap_method, "fast_multiplier")
  expect_identical(result$diagnostics$vhat_method, "fitted_gaussian_influence_reparameterization")
  expect_true(all(is.finite(result$bootstrap$statistics$ks)))
  expect_true(all(is.finite(result$bootstrap$statistics$cvm)))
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
