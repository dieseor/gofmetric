clr_distance_manual <- function(x, y) {
  clr_x <- log(x) - mean(log(x))
  clr_y <- log(y) - mean(log(y))
  sqrt(sum((clr_x - clr_y)^2))
}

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

  expect_equal(
    observed_distances,
    expected_distances,
    tolerance = 1e-12
  )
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

test_that("logistic Gaussian bootstrap supports simple and composite nulls", {
  set.seed(202)
  mu_ilr <- c(0.2, -0.3)
  Sigma_ilr <- matrix(c(0.35, 0.08, 0.08, 0.30), nrow = 2L)
  x <- rlogistic_gaussian_simplex(20, mu_ilr = mu_ilr, Sigma_ilr = Sigma_ilr)
  ks_grid <- NULL

  simple_null <- list(type = "simple",
                      theta = list(mu_ilr = mu_ilr, Sigma_ilr = Sigma_ilr))
  result_1 <- gof_test(h0 = "logistic_gaussian", data = x, null = simple_null,
                       statistics = c("ks", "cvm"), ks_grid = ks_grid, B = 8,
                       seed = 42, n_cores = 1, bootstrap = "reestimated")
  result_2 <- gof_test(h0 = "logistic_gaussian", data = x, null = simple_null,
                       statistics = c("ks", "cvm"), ks_grid = ks_grid, B = 8,
                       seed = 42, n_cores = 1, bootstrap = "reestimated")

  expect_equal(
    result_1$bootstrap$statistics$ks,
    result_2$bootstrap$statistics$ks,
    tolerance = 1e-12
  )
  expect_equal(result_1$bootstrap$statistics$cvm,
               result_2$bootstrap$statistics$cvm, tolerance = 1e-12)
  expect_true(result_1$inference$ks$p_value >= 0 &&
              result_1$inference$ks$p_value <= 1)
  expect_true(result_1$inference$cvm$p_value >= 0 &&
              result_1$inference$cvm$p_value <= 1)

  composite_result <- gof_test(x, "logistic_gaussian", B = 6, seed = 84,
                               bootstrap = "reestimated")

  expect_true(composite_result$inference$ks$p_value >= 0 &&
              composite_result$inference$ks$p_value <= 1)
  expect_true(composite_result$inference$cvm$p_value >= 0 &&
              composite_result$inference$cvm$p_value <= 1)
  expect_equal(length(composite_result$observed$theta_hat$mu_ilr), 2L)
  expect_equal(dim(composite_result$observed$theta_hat$Sigma_ilr), c(2L, 2L))
})

test_that("logistic Gaussian quadratic-form dispatcher returns finite probabilities", {
  normal_prob <- mvnormal_quadform_cdf(
    q = 1,
    lambda = c(0.35, 0.25),
    h = c(1, 1),
    delta = c(0.1, 0.2),
    control = list()
  )
  expect_true(is.finite(normal_prob))
  expect_true(normal_prob >= 0 && normal_prob <= 1)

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
    h = rep(1, 13),
    delta = rep(75, 13),
    control = list()
  )
  expect_true(is.finite(ill_prob))
  expect_true(ill_prob >= 0 && ill_prob <= 1)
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
  ks_grid <- list(
    omega_grid = x[1:4, , drop = FALSE],
    t_grid = c(0.35, 0.8)
  )
  ks_prep <- prep_ks_obs(
    x_data,
    spec,
    theta_hat,
    ks_grid
  )
  cvm_prep <- prep_cvm_obs(x_data, spec, theta_hat, light = TRUE)
  prep <- spec$fast_multiplier_prepare(
    data = x_data,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = cvm_prep,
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
  expect_equal(
    dim(prep$D_ks),
    c(nrow(ks_grid$omega_grid) * length(ks_grid$t_grid), d + p_sigma))
  expect_equal(dim(prep$D_cvm$aux_order_matrix), c(nrow(x), 700L))
  expect_equal(prep$S_obs, expected_if, tolerance = 1e-12)
  expect_equal(prep$Vhat, diag(d + p_sigma), tolerance = 1e-12)
  expect_lt(prep$vhat_diagnostics$score_mean_aux_norm, 0.35)
})

test_that("logistic Gaussian fast multiplier runs without Monte Carlo Vhat inversion", {
  set.seed(1103)
  x <- rlogistic_gaussian_simplex(
    n = 16,
    mu_ilr = c(0.2, -0.25),
    Sigma_ilr = matrix(c(0.35, 0.05, 0.05, 0.28), nrow = 2L)
  )
  result <- gof_test(x, "logistic_gaussian", B = 4, seed = 1104,
                     keep = list(bootstrap_statistics = TRUE),
                     control = list(derivative_mc_size = 800L,
                                    derivative_mc_seed = 1105L))

  expect_identical(result$bootstrap$used, "fast")
  expect_identical(result$diagnostics$vhat_method,
                   "fitted_gaussian_influence_reparameterization")
  expect_true(all(is.finite(result$bootstrap$statistics$ks)))
  expect_true(all(is.finite(result$bootstrap$statistics$cvm)))
})
