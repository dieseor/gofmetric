test_that("weighted vMF estimator satisfies the resultant equation", {
  x <- rbind(
    c(1, 0, 0),
    c(1, 0, 0),
    c(0, 1, 0),
    c(0, 0, 1)
  )
  weights <- c(2, 1, 1, 1)

  spec <- make_vmf_spec(distance_type = "chordal")
  theta_hat <- spec$fit_theta(
    data = x,
    weights = weights,
    null = list(type = "composite"),
    control = list()
  )

  prob_weights <- normalize_probability_weights(weights)
  x_normalized <- normalize_vmf_data(x)
  resultant <- colSums(x_normalized * prob_weights)
  r_bar <- sqrt(sum(resultant^2))

  expect_equal(sum(theta_hat$mu^2), 1, tolerance = 1e-10)
  expect_true(is.finite(theta_hat$kappa))
  expect_equal(theta_hat$xi, theta_hat$kappa * theta_hat$mu, tolerance = 1e-10)
  expect_equal(A_q(theta_hat$kappa, q = 2), r_bar, tolerance = 1e-8)

  theta_simple <- spec$fit_theta(
    data = x,
    weights = NULL,
    null = list(type = "simple", theta = list(mu = c(1, 0, 0), kappa = 2)),
    control = list()
  )
  expect_equal(theta_simple$kappa, 2, tolerance = 1e-12)
  expect_equal(
    theta_simple$mu,
    c(1, 0, 0),
    tolerance = 1e-12
  )
})

test_that("vMF simple and composite wrappers run with both statistics", {
  set.seed(123)
  x <- rotasym::r_vMF(
    10,
    mu = c(1, 0, 0),
    kappa = 3
  )

  result_simple <- gof_test(
    h0 = "vmf", data = x,
    null = list(type = "simple", theta = list(
      mu = c(1, 0, 0),
      kappa = 3
    )),
    statistics = c("ks", "cvm"), B = 4, seed = 21,
    n_cores = 1, distance_type = "chordal", bootstrap = "reestimated")

  expect_true(is.finite(result_simple$observed$theta_hat$kappa))
  expect_equal(length(result_simple$bootstrap$statistics$ks), 4)
  expect_equal(length(result_simple$bootstrap$statistics$cvm), 4)

  result_composite <- gof_test(h0 = "vmf", data = x,
                               statistics = c("ks", "cvm"),
                               B = 4, seed = 22, distance_type = "chordal",
                               bootstrap = "reestimated")

  expect_true(is.finite(result_composite$observed$theta_hat$kappa))
  expect_equal(sum(result_composite$observed$theta_hat$mu^2), 1,
               tolerance = 1e-8)
  expect_equal(length(result_composite$bootstrap$statistics$ks), 4)
  expect_equal(length(result_composite$bootstrap$statistics$cvm), 4)
})

test_that("vMF fast multiplier preparation has the expected dimensions and sign convention", {
  set.seed(778)
  x <- normalize_vmf_data(rotasym::r_vMF(9, mu = c(1, 0, 0), kappa = 2))
  theta_hat <- fit_vmf_theta(x, weights = NULL, null = list(type = "composite"))
  spec <- make_vmf_spec("geodesic")
  # KS and CvM share the sample preparation
  ks_prep <- prep_sample_obs(x, x, spec, theta_hat, control = list(),
                             light = TRUE, keep_profiles = FALSE, n_cores = 1L)
  prep <- spec$fast_multiplier_prepare(
    spec = spec,
    data = x,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = ks_prep,
    control = list(
      derivative_method = "quadrature",
      derivative_mc_size = 3000L,
      derivative_mc_seed = 123L
    )
  )

  expect_equal(dim(prep$S_obs), c(nrow(x), 3))
  expect_equal(dim(prep$Vhat), c(3, 3))
  expect_equal(dim(prep$D$derivative_sorted), c(nrow(x)^2, 3L))

  q <- length(theta_hat$mu) - 1L
  A_q_kappa <- A_q(theta_hat$kappa, q)
  scalar_coef <- 1 - A_q_kappa^2 - ((q + 1) * A_q_kappa / theta_hat$kappa)
  var_X <- (A_q_kappa / theta_hat$kappa) * diag(q + 1) + scalar_coef * outer(
    theta_hat$mu, theta_hat$mu)
  expect_equal(prep$Vhat, var_X, tolerance = 1e-8)

  correction_v <-
    prep$S_obs %*% solve(prep$Vhat) %*% t(prep$D$derivative_sorted)
  correction_a <- -prep$S_obs %*% solve(dot_psi_xi(theta_hat$xi, q)) %*%
    t(prep$D$derivative_sorted)
  expect_equal(correction_v, correction_a, tolerance = 1e-8)
})

test_that("vMF score-MC derivative sign agrees with a finite-difference sanity check", {
  set.seed(456L)
  theta_hat <- normalize_vmf_theta(list(mu = c(1, 0, 0), kappa = 2))
  x <- normalize_vmf_data(rotasym::r_vMF(8, mu = theta_hat$mu,
                                         kappa = theta_hat$kappa))
  spec <- make_vmf_spec("geodesic")
  ks_prep <- prep_sample_obs(x, x, spec, theta_hat, control = list(),
                             light = TRUE, keep_profiles = FALSE, n_cores = 1L)
  prep <- spec$fast_multiplier_prepare(
    spec = spec,
    data = x,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = NULL,
    control = list(
      derivative_method = "score_mc",
      derivative_mc_size = 30000L,
      derivative_mc_seed = 456L
    )
  )

  # Profile derivative at the first center and radius t: the mean of the
  # auxiliary scores within the ball
  omega <- x[1L, ]
  t <- 0.5
  within <- prep$D$aux_sorted_distance_matrix[1L, ] <= t
  inside <- prep$D$aux_order_matrix[1L, within]
  derivative <- colSums(prep$Psi_aux[inside, , drop = FALSE]) /
    nrow(prep$Psi_aux)

  eps <- 1e-4
  for (j in 1:2) {
    xi_plus <- theta_hat$xi
    xi_minus <- theta_hat$xi
    xi_plus[j] <- xi_plus[j] + eps
    xi_minus[j] <- xi_minus[j] - eps
    theta_plus <- normalize_vmf_theta(xi_plus)
    theta_minus <- normalize_vmf_theta(xi_minus)
    fd_value <- (
      profile_vmf(omega, theta_plus$mu, theta_plus$kappa, t, "geodesic") -
        profile_vmf(omega, theta_minus$mu, theta_minus$kappa, t, "geodesic")
    ) / (2 * eps)
    expect_lt(abs(derivative[j] - fd_value), 0.08)
  }
})

test_that("S1 uniform angular CDF and sphere distances match exact values", {
  cdf <- build_vmf_s1_cdf(c(1, 0), kappa = 0, n_grid = 101L)
  expect_equal(cdf$cdf, seq(0, 1, length.out = 101L), tolerance = 1e-12)
  expect_equal(evaluate_vmf_s1_cdf(pi, cdf), 0.5, tolerance = 1e-12)
  # Spec hooks receive admitted rows.
  x <- normalize_vmf_data(c(2, 0, 0), common_radius = FALSE)
  y <- normalize_vmf_data(c(0, 3, 0), common_radius = FALSE)
  expect_equal(as.numeric(make_vmf_spec("chordal")$distance_matrix(x, y)),
               sqrt(2))
  expect_equal(as.numeric(make_vmf_spec("geodesic")$distance_matrix(x, y)),
               pi / 2)
  expect_error(make_vmf_spec("invalid"), "chordal")
})

test_that("a vMF xi vector of the wrong length is rejected", {
  x <- rbind(c(1, 0, 0), c(0, 1, 0), c(0, 0, 1), c(.6, .8, 0))
  expect_error(gof_test(x, "vmf", theta = c(0, 0, 0, 3), B = 2L),
               "incompatible dimension")
  expect_error(gof_test(x, "vmf", theta = list(xi = c(0, 3)), B = 2L),
               "incompatible dimension")
})
