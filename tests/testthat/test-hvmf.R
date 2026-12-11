hvmf_hq_test_mu <- function(q) c(sqrt(2), 1, rep.int(0, q - 1L))
# mu = (sqrt(1 + |eta|^2), eta) and kappa = exp(log kappa)
hvmf_hq_theta_from_coordinates <- function(par, q) {
  eta <- par[seq_len(q)]
  list(mu = c(sqrt(1 + sum(eta^2)), eta), kappa = exp(par[[q + 1L]]))
}

hvmf_hq_spatial_rotation <- function(q) {
  Q <- diag(q)
  Q[, 1L] <- 0
  Q[, 2L] <- 0
  Q[1L, 2L] <- 1
  Q[2L, 1L] <- -1
  Q
}

hvmf_hq_rotate <- function(x, Q) {
  if (is.null(dim(x))) x <- matrix(as.numeric(x), nrow = 1L)
  else x <- as.matrix(x)
  cbind(x[, 1L], x[, -1L, drop = FALSE] %*% Q)
}

test_that("HvMF H^2 MLE matches the closed-form formula, weighted or not", {
  cases <- list(
    list(data = rbind(
      hyperboloid_point(0.7, 0.1),
      hyperboloid_point(0.9, 0.5),
      hyperboloid_point(1.1, -0.3),
      hyperboloid_point(0.8, 0.9)
    ), weights = NULL),
    list(data = rbind(
      hyperboloid_point(0.6, -0.2),
      hyperboloid_point(0.8, 0.4),
      hyperboloid_point(1.0, 0.7),
      hyperboloid_point(0.9, -0.5)
    ), weights = c(0.5, 2, 1.5, 3))
  )
  for (case in cases) {
    data <- case$data
    weights <- case$weights %||% rep(1, nrow(data))
    fit <- hvmf_mle_hq(data, weights = case$weights)

    W <- sum(weights)
    S <- colSums(data * weights)
    R <- sqrt(-hvmf_minkowski_inner_product(S, S))
    expect_equal(fit$mu, S / R, tolerance = 1e-12)
    expect_equal(fit$kappa, W / (R - W), tolerance = 1e-12)
    expect_equal(hvmf_minkowski_inner_product(fit$mu, fit$mu), -1,
                 tolerance = 1e-10)
    expect_true(fit$mu[1] > 0)
    # It solves the general likelihood equation K_{3/2}/K_{1/2} = R/W
    expect_equal(hvmf_mean_resultant_ratio(2, fit$kappa), R / W,
                 tolerance = 1e-12)

    fit_rescaled <- hvmf_mle_hq(data, weights = 10 * weights)
    expect_equal(fit_rescaled$mu, fit$mu, tolerance = 1e-12)
    expect_equal(fit_rescaled$kappa, fit$kappa, tolerance = 1e-12)
    wrapped <- fit_hvmf_theta(data = data, weights = case$weights,
                              null = list(type = "composite"))
    expect_equal(wrapped$mu, fit$mu, tolerance = 1e-12)
    expect_equal(wrapped$kappa, fit$kappa, tolerance = 1e-12)
  }

  data <- cases[[1L]]$data
  expect_equal(normalize_hvmf_hq_data(data), data, tolerance = 1e-12)
  theta <- normalize_hvmf_theta(list(mu = data[1, ], kappa = 7))
  expect_equal(theta$mu, data[1, ], tolerance = 1e-12)
  expect_equal(theta$kappa, 7, tolerance = 1e-12)
  expect_equal(hvmf_minkowski_inner_product(theta$mu, theta$mu), -1,
               tolerance = 1e-10)
})

test_that("HvMF H^2 MLE rejects degenerate data", {
  x <- hyperboloid_point(0.75, 0.3)
  degenerate_data <- rbind(x, x, x)

  expect_error(
    hvmf_mle_hq(degenerate_data),
    "Degenerate or near-degenerate HvMF MLE"
  )
})

test_that("general HvMF MLE respects integer weights and solves all score equations", {
  q <- 10L
  set.seed(3102)
  x <- rhvmf_polar(32, mu = hvmf_hq_test_mu(q), kappa = 10)
  weights <- rep(c(1, 2), length.out = nrow(x))
  weighted <- hvmf_mle_hq(x, weights = weights)
  replicated <- hvmf_mle_hq(x[rep(seq_len(nrow(x)), weights), , drop = FALSE])

  expect_equal(weighted$mu, replicated$mu, tolerance = 1e-10)
  expect_equal(weighted$kappa, replicated$kappa, tolerance = 1e-9)
  expect_true(is.finite(weighted$kappa) && weighted$kappa > 0)
  expect_lt(abs(hvmf_minkowski_inner_product(weighted$mu, weighted$mu) + 1),
            1e-8)

  prep <- prep_hvmf_fast(
    data = x,
    theta_hat = fit_hvmf_theta(x, null = list(type = "composite")),
    control = list(
      derivative_method = "score_mc",
      derivative_mc_size = 80L,
      derivative_mc_seed = 3103L
    )
  )
  expect_lt(
    max(abs(colSums(prep$S_obs))),
    2e-7
  )
  expect_true(all(is.finite(prep$Vhat)))
  expect_gt(rcond(prep$Vhat), 1e-12)
})

test_that("Hq distances and fitted parameters are invariant under spatial rotations", {
  q <- 10L
  Q <- hvmf_hq_spatial_rotation(q)
  set.seed(3104)
  x <- rhvmf_polar(70, mu = hvmf_hq_test_mu(q), kappa = 10)
  x_rotated <- hvmf_hq_rotate(x, Q)

  expect_equal(
    hvmf_distance_matrix_normalized(x[1:15, , drop = FALSE],
                                    x[16:35, , drop = FALSE]),
    hvmf_distance_matrix_normalized(x_rotated[1:15, , drop = FALSE],
                                    x_rotated[16:35, , drop = FALSE]),
    tolerance = 1e-10
  )
  fit <- hvmf_mle_hq(x)
  fit_rotated <- hvmf_mle_hq(x_rotated)
  expect_equal(fit_rotated$mu, as.numeric(hvmf_hq_rotate(fit$mu, Q)),
               tolerance = 1e-10)
  expect_equal(fit_rotated$kappa, fit$kappa, tolerance = 1e-10)
})

test_that("Hq geodesic distances have the defining scalar-product form", {
  q <- 10L
  set.seed(31041)
  x <- rhvmf_polar(8, mu = hvmf_hq_test_mu(q), kappa = 10)
  distances <- hvmf_distance_matrix_normalized(x, x)
  manual <- outer(seq_len(nrow(x)), seq_len(nrow(x)), Vectorize(function(i, j) {
    acosh(max(-hvmf_minkowski_inner_product(x[i, ], x[j, ]), 1))
  }))

  expect_equal(distances, manual, tolerance = 5e-8)
  # acosh(1 + d) ~ sqrt(2 d): a few ulps of <x, x> already give ~1e-7 on the
  # diagonal (OpenBLAS, aarch64 gcc).
  expect_equal(diag(distances), rep(0, nrow(x)), tolerance = 1e-6)
  expect_equal(distances, t(distances), tolerance = 5e-8)
  # The model spec takes the data first and the centers second
  expect_equal(make_hvmf_spec()$distance_matrix(x, x[1:2, ], control = list()),
               t(hvmf_distance_matrix_normalized(x[1:2, ], x)),
               tolerance = 1e-12)
})

test_that("general HvMF score agrees with numerical differentiation in H10", {
  q <- 10L
  set.seed(31042)
  x <- rhvmf_polar(1, mu = hvmf_hq_test_mu(q), kappa = 10)
  eta <- hvmf_hq_test_mu(q)[-1L]
  par <- c(eta, log(10))
  log_density <- function(par) {
    theta <- hvmf_hq_theta_from_coordinates(par, q)
    hvmf_log_normalizing_constant(q, theta$kappa) +
      theta$kappa * hvmf_minkowski_inner_product(x[1L, ], theta$mu)
  }
  numerical <- central_difference(log_density, par, relative_step = 1e-6)
  theta <- hvmf_hq_theta_from_coordinates(par, q)
  analytic <- c(
    theta$kappa * (x[1L, -1L] - x[1L, 1L] * eta / theta$mu[[1L]]),
    theta$kappa * (hvmf_mean_resultant_ratio(q, theta$kappa) +
      hvmf_minkowski_inner_product(x[1L, ], theta$mu))
  )

  expect_equal(analytic, numerical, tolerance = 2e-6)
})

test_that("the direct Hq profile has the general radial-density formula", {
  for (configuration in list(
    list(q = 2L, kappa = 2), list(q = 5L, kappa = 5)
  )) {
    q <- configuration$q
    mu <- hvmf_hq_test_mu(q)
    omega <- c(1, rep.int(0, q))
    chi <- acosh(-hvmf_minkowski_inner_product(mu, omega))
    radii <- seq(0.1, 2.5, length.out = 7L)
    direct <- make_hvmf_spec()$profile_eval(
      omega, radii, normalize_hvmf_theta(list(mu = mu,
                                              kappa = configuration$kappa)))
    radial <- hvmf_radial_cdf(
      radii,
      q = q,
      kappa = configuration$kappa,
      chi = chi,
      rel.tol = if (q == 2L) 1e-6 else 1e-8,
      abs.tol = if (q == 2L) 1e-8 else 1e-10
    )
    expect_equal(direct, radial, tolerance = 1e-12)
    expect_true(all(diff(direct) >= 0))
    expect_true(all(direct > 0 & direct < 1))
  }
})

test_that("radial profile densities integrate to one", {
  far <- acosh(-hvmf_minkowski_inner_product(hyperboloid_point(0.6, 0.3),
                                             hyperboloid_point(0.9, -0.1)))
  for (configuration in list(
    list(q = 2L, kappa = 2, chi = asinh(1)),
    list(q = 2L, kappa = 3, chi = asinh(1)),
    list(q = 2L, kappa = 12, chi = far),
    list(q = 5L, kappa = 5, chi = asinh(1)),
    list(q = 5L, kappa = 10, chi = 0.4),
    list(q = 10L, kappa = 10, chi = asinh(1)),
    list(q = 10L, kappa = 15, chi = asinh(1))
  )) {
    integral <- stats::integrate(
      hvmf_radial_density,
      lower = 0,
      upper = Inf,
      q = configuration$q,
      kappa = configuration$kappa,
      chi = configuration$chi,
      rel.tol = 1e-9,
      abs.tol = 1e-11
    )
    expect_equal(integral$value, 1, tolerance = 2e-8)
    expect_lt(integral$abs.error, 1e-7)
  }
})

test_that("H10 fast multiplier agrees with the reestimated observed statistics", {
  q <- 10L
  set.seed(3105)
  x <- rhvmf_polar(30, mu = hvmf_hq_test_mu(q), kappa = 10)
  fast <- gof_test(x, "hvmf", B = 3L, seed = 3106L,
                   control = list(
                     derivative_method = "score_mc",
                     derivative_mc_size = 100L,
                     derivative_mc_seed = 3107L
                   ))
  reestimated <- gof_test(x, "hvmf", B = 3L, seed = 3106L,
                          bootstrap = "reestimated")
  expect_identical(fast$bootstrap$used, "fast")
  expect_equal(fast$inference$ks$observed, reestimated$inference$ks$observed,
               tolerance = 1e-10)
  expect_equal(fast$inference$cvm$observed, reestimated$inference$cvm$observed,
               tolerance = 1e-10)
  p_values <- c(fast$inference$ks$p_value, fast$inference$cvm$p_value,
                reestimated$inference$ks$p_value,
                reestimated$inference$cvm$p_value)
  expect_true(all(p_values >= 0 & p_values <= 1))
})

hvmf_spatial_direction <- function(x) {
  spatial <- x[, -1L, drop = FALSE]
  spatial / sqrt(rowSums(spatial^2))
}

vmf_mean_resultant_ratio <- function(lambda, q) {
  lambda <- as.numeric(lambda)
  output <- numeric(length(lambda))
  positive <- lambda > sqrt(.Machine$double.eps)
  output[positive] <-
    besselI(lambda[positive], nu = q / 2, expon.scaled = TRUE) /
    besselI(lambda[positive], nu = q / 2 - 1, expon.scaled = TRUE)
  output
}

hvmf_regularised_population_distance <- function(
  q,
  kappa,
  chi = asinh(1),
  p_max = 0.999
) {
  table <- hvmf_build_radial_quantile_table(
    q = q,
    kappa = kappa,
    chi = chi,
    p_max = p_max,
    upper = 3
  )
  probability <- seq(0, p_max, length.out = 2001L)
  interpolated_quantile <- stats::approx(
    x = table$base,
    y = table$quantile_values,
    xout = probability
  )$y
  true_cdf <- hvmf_radial_cdf(
    u = interpolated_quantile,
    q = q,
    kappa = kappa,
    chi = chi
  )

  max(abs(probability / p_max - true_cdf), 1 - p_max)
}

test_that("the polar sampler checks its location and samples H^2 and H^10", {
  expect_error(
    rhvmf_polar(5, mu = c(2, rep(0, 10)), kappa = 1),
    "<x, x>_M = -1"
  )
  for (q in c(2L, 10L)) {
    set.seed(2100 + q)
    x <- rhvmf_polar(
      n = 40,
      mu = hvmf_hq_test_mu(q),
      kappa = q
    )

    expect_equal(dim(x), c(40, q + 1L))
    expect_true(all(x[, 1L] > 0))
    minkowski_norm <- -x[, 1L]^2 + rowSums(x[, -1L, drop = FALSE]^2)
    expect_lt(
      max(abs(minkowski_norm + 1)),
      1e-8
    )
  }
})

test_that("q = 2 radial density equals its Bessel closed form", {
  kappa <- 3
  chi <- asinh(1)
  u <- seq(0.05, 2.8, length.out = 100L)
  lambda <- kappa * sinh(chi) * sinh(u)
  closed_form <-
    kappa * exp(kappa) * sinh(u) *
    exp(-kappa * cosh(chi) * cosh(u)) *
    besselI(lambda, nu = 0)

  expect_equal(
    hvmf_radial_density(u, q = 2, kappa = kappa, chi = chi),
    closed_form,
    tolerance = 1e-11
  )
})

test_that("radial quantile tables widen short brackets and stay within 0.015", {
  table <- hvmf_build_radial_quantile_table(
    q = 2,
    kappa = 2,
    chi = asinh(1),
    upper = 0.5
  )

  expect_gt(attr(table, "upper"), 0.5)
  expect_equal(tail(table$base, 1L), 0.999)
  expect_equal(nrow(table), 101L)

  configurations <- list(
    list(q = 2L, kappa = 2),
    list(q = 2L, kappa = 3),
    list(q = 10L, kappa = 10),
    list(q = 10L, kappa = 15)
  )

  distances <- vapply(configurations, function(configuration) {
    hvmf_regularised_population_distance(
      q = configuration$q,
      kappa = configuration$kappa
    )
  }, numeric(1))

  expect_true(all(distances <= 0.015), info = paste(distances, collapse = ", "))
})

test_that("conditional vMF first moment is correct in H^10", {
  q <- 10L
  kappa <- 15
  mu <- hvmf_hq_test_mu(q)
  mean_direction <- c(1, rep.int(0, q - 1L))

  set.seed(2401)
  x <- rhvmf_polar(1800, mu = mu, kappa = kappa)
  u <- acosh(x[, 1L])
  angular <- hvmf_spatial_direction(x)
  lambda <- kappa * sinh(asinh(1)) * sinh(u)
  expected_resultant <- vmf_mean_resultant_ratio(lambda, q)

  expect_lt(
    abs(mean(angular %*% mean_direction) - mean(expected_resultant)),
    0.035
  )
  expect_lt(max(abs(colMeans(angular[, -1L, drop = FALSE]))), 0.035)
})

test_that("gof_test admits exact HvMF samples far from the vertex", {
  mu <- c(cosh(1), sinh(1), 0)
  # A coarse derivative grid suffices to check that the data are admitted
  run <- function(data) {
    gof_test(data, "hvmf", B = 2L, seed = 1L, statistics = "ks",
             control = list(derivative_grid_size = 129L))
  }
  for (kappa in c(0.1, 50)) {
    set.seed(2)
    # The first 60 points keep the sample-grid KS cheap and still include a
    # point with a large rounding error
    x <- rhvmf_polar(300L, mu, kappa)[1:60, ]
    if (kappa < 1) {
      # The rounding of x0^2 - |x|^2 exceeds 1e-12 in this sample
      expect_gt(max(abs(x[, 1L]^2 - rowSums(x[, -1L]^2) - 1)), 1e-12)
    }
    result <- run(x)
    expect_true(all(is.finite(result$bootstrap$statistics$ks)))
    # Same sample on another hyperboloid
    scaled <- run(3 * x)
    expect_true(all(is.finite(scaled$bootstrap$statistics$ks)))
  }
})
