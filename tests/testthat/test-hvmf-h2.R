hyperboloid_point <- function(chi, theta) {
  c(cosh(chi), sinh(chi) * cos(theta), sinh(chi) * sin(theta))
}

test_that("HvMF H^2 MLE matches the closed-form unweighted formula", {
  data <- rbind(
    hyperboloid_point(0.7, 0.1),
    hyperboloid_point(0.9, 0.5),
    hyperboloid_point(1.1, -0.3),
    hyperboloid_point(0.8, 0.9)
  )

  fit <- hvmf_mle_h2(data)

  S <- colSums(data)
  R <- sqrt(-hvmf_minkowski_inner_product(S, S))
  xi_hat <- S / R
  kappa_hat <- nrow(data) / (R - nrow(data))

  expect_equal(fit$xi, xi_hat, tolerance = 1e-12)
  expect_equal(fit$mu, xi_hat, tolerance = 1e-12)
  expect_equal(fit$kappa, kappa_hat, tolerance = 1e-12)
  expect_equal(fit$R, R, tolerance = 1e-12)
  expect_equal(fit$W, nrow(data), tolerance = 1e-12)
  expect_equal(fit$xi_inner, -1, tolerance = 1e-10)
  expect_true(fit$xi[1] > 0)
})

test_that("HvMF H^2 weighted MLE matches the closed-form weighted formula", {
  data <- rbind(
    hyperboloid_point(0.6, -0.2),
    hyperboloid_point(0.8, 0.4),
    hyperboloid_point(1.0, 0.7),
    hyperboloid_point(0.9, -0.5)
  )
  weights <- c(0.5, 2, 1.5, 3)

  fit <- hvmf_mle_h2(data, weights = weights)

  W <- sum(weights)
  S_w <- colSums(data * weights)
  R_w <- sqrt(-hvmf_minkowski_inner_product(S_w, S_w))
  xi_hat_w <- S_w / R_w
  kappa_hat_w <- W / (R_w - W)

  expect_equal(fit$xi, xi_hat_w, tolerance = 1e-12)
  expect_equal(fit$kappa, kappa_hat_w, tolerance = 1e-12)
  expect_equal(fit$R, R_w, tolerance = 1e-12)
  expect_equal(fit$W, W, tolerance = 1e-12)
  expect_equal(fit$xi_inner, -1, tolerance = 1e-10)

  fit_rescaled <- hvmf_mle_h2(data, weights = 10 * weights)
  expect_equal(fit_rescaled$xi, fit$xi, tolerance = 1e-12)
  expect_equal(fit_rescaled$kappa, fit$kappa, tolerance = 1e-12)
})

test_that("HvMF H^2 MLE rejects degenerate and invalid inputs", {
  x <- hyperboloid_point(0.75, 0.3)
  degenerate_data <- rbind(x, x, x)

  expect_error(
    hvmf_mle_h2(degenerate_data),
    "Degenerate or near-degenerate HvMF MLE"
  )

  invalid_data <- rbind(
    hyperboloid_point(0.75, 0.3),
    c(2, 0, 0)
  )
  expect_error(
    hvmf_mle_h2(invalid_data),
    "<x, x>_M = -1"
  )

  valid_data <- rbind(
    hyperboloid_point(0.7, 0.1),
    hyperboloid_point(0.9, 0.5)
  )
  expect_error(
    hvmf_mle_h2(valid_data, weights = c(1, -1)),
    "finite and nonnegative"
  )
})

test_that("HvMF normalization and closed-form weighted fit are consistent", {
  data <- rbind(
    hyperboloid_point(0.7, 0.1),
    hyperboloid_point(0.9, 0.5),
    hyperboloid_point(1.1, -0.3),
    hyperboloid_point(0.8, 0.9)
  )
  weights <- c(0.5, 2, 1.5, 3)

  normalized_data <- normalize_hvmf_data(data)
  expect_equal(normalized_data, data, tolerance = 1e-12)

  theta <- normalize_hvmf_theta(list(mu = data[1, ], kappa = 7))
  expect_equal(theta$mu, data[1, ], tolerance = 1e-12)
  expect_equal(theta$kappa, 7, tolerance = 1e-12)
  expect_equal(hvmf_minkowski_inner_product(theta$mu, theta$mu), -1, tolerance = 1e-10)

  fit <- fit_hvmf_theta(
    data = data,
    weights = weights,
    null = list(type = "composite")
  )
  manual <- hvmf_mle_h2(data, weights = weights)

  expect_equal(fit$mu, manual$mu, tolerance = 1e-12)
  expect_equal(fit$kappa, manual$kappa, tolerance = 1e-12)
  expect_equal(hvmf_minkowski_inner_product(fit$mu, fit$mu), -1, tolerance = 1e-10)
})

test_that("HvMF distance helper and model spec use the hyperbolic geodesic distance", {
  omega_grid <- rbind(
    hyperboloid_point(0.6, 0.0),
    hyperboloid_point(0.8, 0.6)
  )
  data <- rbind(
    hyperboloid_point(0.7, 0.1),
    hyperboloid_point(0.9, 0.5),
    hyperboloid_point(1.0, -0.2)
  )

  helper_distances <- hvmf_distance_matrix_normalized(normalize_hvmf_h2_data(omega_grid),
                                                      normalize_hvmf_h2_data(data))
  expect_equal(dim(helper_distances), c(2, 3))
  expect_equal(
    helper_distances[1, 1],
    acosh(-hvmf_minkowski_inner_product(omega_grid[1, ], data[1, ])),
    tolerance = 1e-12
  )

  spec <- make_hvmf_spec()
  spec_distances <- spec$distance_matrix(data, omega_grid, control = list())
  expect_equal(dim(spec_distances), c(3, 2))
  expect_equal(spec_distances, t(helper_distances), tolerance = 1e-12)
})

test_that("HvMF composite bootstrap runs through the generic infrastructure", {
  data <- rbind(
    hyperboloid_point(0.7, 0.1),
    hyperboloid_point(0.9, 0.5),
    hyperboloid_point(1.1, -0.3),
    hyperboloid_point(0.8, 0.9)
  )

  result <- multiplier_bootstrap_gof(
    data = data,
    spec = make_hvmf_spec(),
    null = list(type = "composite"),
    statistics = "cvm",
    B = 2,
    seed = 123,
    n_cores = 1,
    keep = list(
      observed_process = FALSE,
      bootstrap_statistics = TRUE
    )
  )

  expect_true(is.list(result$observed$theta_hat))
  expect_true(all(is.finite(result$observed$theta_hat$mu)))
  expect_true(is.finite(result$observed$theta_hat$kappa))
  expect_true(result$observed$theta_hat$kappa > 0)
  expect_length(result$bootstrap$statistics$cvm, 2)
  expect_true(all(is.finite(result$bootstrap$statistics$cvm)))
  expect_true(result$inference$cvm$p_value >= 0 && result$inference$cvm$p_value <= 1)
})
