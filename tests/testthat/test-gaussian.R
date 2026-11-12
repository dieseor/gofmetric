gaussian_test_reference_F <- function(omega, mu, Sigma, t) {
  eig <- eigen(Sigma, symmetric = TRUE)
  nu <- drop(crossprod(eig$vectors, mu - omega))
  mvnormal_quadform_cdf(
    q = t^2,
    lambda = eig$values,
    h = rep.int(1, length(mu)),
    delta = nu^2 / eig$values,
    control = list(
      mvnormal_quadform_method = "farebrother",
      mvnormal_quadform_eps = 1e-12
    )
  )
}

gaussian_test_theta_to_state <- function(theta, q) {
  list(
    mu = theta[seq_len(q)],
    Sigma = fast_multiplier_ivech(theta[q + seq_len(q * (q + 1L) / 2L)], q)
  )
}

gaussian_test_matrix_gradient <- function(gradient_vech, q) {
  output <- matrix(0, q, q)
  index <- which(lower.tri(output, diag = TRUE), arr.ind = TRUE)
  for (k in seq_len(nrow(index))) {
    i <- index[k, 1L]
    j <- index[k, 2L]
    output[i, j] <- output[j, i] <- gradient_vech[[k]] /
      if (i == j) 1 else 2
  }
  output
}

test_that("univariate Gaussian F and both derivatives match closed forms", {
  mu <- 0.4
  variance <- 1.7
  sigma <- sqrt(variance)
  omega <- -0.2
  thresholds <- c(0, 0.15, 0.8, 2.5, Inf)
  result <- gaussian_ball_profile_quadrature(
    omega, mu, matrix(variance, 1L, 1L), thresholds,
    control = list(gaussian_quadrature_abs_tol = 1e-13)
  )
  finite <- is.finite(thresholds) & thresholds > 0
  upper <- (omega + thresholds[finite] - mu) / sigma
  lower <- (omega - thresholds[finite] - mu) / sigma
  expected_F <- numeric(length(thresholds))
  expected_mu <- expected_variance <- numeric(length(thresholds))
  expected_F[finite] <- pnorm(upper) - pnorm(lower)
  expected_F[is.infinite(thresholds)] <- 1
  expected_mu[finite] <- (dnorm(lower) - dnorm(upper)) / sigma
  expected_variance[finite] <- (
    lower * dnorm(lower) - upper * dnorm(upper)
  ) / (2 * variance)
  expect_equal(result$F, expected_F, tolerance = 2e-12)
  expect_equal(result$gradient_mu[, 1L], expected_mu, tolerance = 2e-12)
  expect_equal(
    result$gradient_vech_sigma[, 1L], expected_variance,
    tolerance = 2e-12
  )
})

test_that("Gaussian dot F matches independent finite differences in vech order", {
  skip_if_not_installed("numDeriv")
  mu <- c(0.35, -0.25)
  Sigma <- matrix(c(1.1, 0.24, 0.24, 0.65), 2L)
  omega <- c(-0.15, 0.3)
  t <- 1.05
  analytic <- gaussian_ball_profile_quadrature(
    omega, mu, Sigma, t,
    control = list(gaussian_quadrature_abs_tol = 1e-6)
  )$derivative[1L, ]
  theta <- c(mu, fast_multiplier_vech(Sigma))
  numerical <- numDeriv::grad(function(value) {
    state <- gaussian_test_theta_to_state(value, 2L)
    gaussian_test_reference_F(omega, state$mu, state$Sigma, t)
  }, theta, method.args = list(eps = 2e-5, d = 1e-4))
  expect_equal(analytic, numerical, tolerance = 2e-7)
})

test_that("q=10 Gaussian dot F matches all independent vech finite differences", {
  q <- 10L
  mu <- seq(-0.2, 0.25, length.out = q)
  Sigma <- toeplitz(0.2^(0:(q - 1L)))
  omega <- rev(mu) / 2
  t <- 3
  analytic <- gaussian_ball_profile_quadrature(
    omega, mu, Sigma, t,
    control = list(gaussian_quadrature_abs_tol = 1e-6)
  )$derivative[1L, ]
  theta <- c(mu, fast_multiplier_vech(Sigma))
  numerical <- vapply(seq_along(theta), function(j) {
    step <- 2e-5 * max(1, abs(theta[[j]]))
    plus <- minus <- theta
    plus[[j]] <- plus[[j]] + step
    minus[[j]] <- minus[[j]] - step
    plus_state <- gaussian_test_theta_to_state(plus, q)
    minus_state <- gaussian_test_theta_to_state(minus, q)
    (
      gaussian_test_reference_F(
        omega, plus_state$mu, plus_state$Sigma, t
      ) -
        gaussian_test_reference_F(
          omega, minus_state$mu, minus_state$Sigma, t
        )
    ) / (2 * step)
  }, numeric(1))
  expect_equal(analytic, numerical, tolerance = 8e-7)
})

test_that("Gaussian derivative satisfies score and heat identities", {
  skip_if_not_installed("numDeriv")
  set.seed(8124)
  q <- 2L
  mu <- c(0.3, -0.15)
  Sigma <- matrix(c(0.9, 0.18, 0.18, 0.55), q)
  omega <- c(-0.1, 0.25)
  t <- 0.95
  result <- gaussian_ball_profile_quadrature(
    omega, mu, Sigma, t,
    control = list(gaussian_quadrature_abs_tol = 1e-5)
  )
  n_mc <- 120000L
  x <- mvtnorm::rmvnorm(n_mc, mu, Sigma)
  score <- gaussian_score_matrix_vech(x, mu, Sigma)
  indicator <- as.numeric(sqrt(rowSums((x - rep(omega, each = n_mc))^2)) <= t)
  score_terms <- score * indicator
  estimate <- colMeans(score_terms)
  standard_error <- apply(score_terms, 2L, sd) / sqrt(n_mc)
  expect_true(all(abs(estimate - result$derivative[1L, ]) <=
                    5 * standard_error + 3e-4))

  gradient_matrix <- gaussian_test_matrix_gradient(
    result$gradient_vech_sigma[1L, ], q
  )
  heat_matrix <- 0.5 * result$eigenvectors %*%
    result$hessian_nu[, , 1L] %*% t(result$eigenvectors)
  expect_equal(gradient_matrix, heat_matrix, tolerance = 2e-12)

  numerical_hessian <- numDeriv::hessian(function(value) {
    gaussian_test_reference_F(omega, value, Sigma, t)
  }, mu, method.args = list(eps = 2e-4, d = 1e-3))
  expect_equal(gradient_matrix, 0.5 * numerical_hessian, tolerance = 2e-5)
})

test_that("analytic Gaussian information satisfies all likelihood identities", {
  skip_if_not_installed("numDeriv")
  set.seed(8125)
  q <- 2L
  mu <- c(0.2, -0.3)
  Sigma <- matrix(c(0.8, 0.16, 0.16, 0.5), q)
  information <- gaussian_fisher_information_vech(Sigma)
  n_mc <- 100000L
  x <- mvtnorm::rmvnorm(n_mc, mu, Sigma)
  score <- gaussian_score_matrix_vech(x, mu, Sigma)
  score_outer <- crossprod(score) / n_mc
  expect_lt(
    sqrt(sum((score_outer - information)^2)) /
      sqrt(sum(information^2)),
    0.025
  )

  theta <- c(mu, fast_multiplier_vech(Sigma))
  mean_log_likelihood <- function(value) {
    state <- gaussian_test_theta_to_state(value, q)
    centered <- sweep(x, 2L, state$mu, "-")
    inverse <- solve(state$Sigma)
    -0.5 * determinant(state$Sigma, logarithm = TRUE)$modulus -
      0.5 * mean(rowSums((centered %*% inverse) * centered))
  }
  expected_hessian <- numDeriv::hessian(
    mean_log_likelihood, theta,
    method.args = list(eps = 2e-4, d = 1e-3)
  )
  expect_lt(
    sqrt(sum((-expected_hessian - information)^2)) /
      sqrt(sum(information^2)),
    0.025
  )

  score_jacobian <- numDeriv::jacobian(function(value) {
    state <- gaussian_test_theta_to_state(value, q)
    colMeans(gaussian_score_matrix_vech(x, state$mu, state$Sigma))
  }, theta)
  expect_lt(
    sqrt(sum((-score_jacobian - information)^2)) /
      sqrt(sum(information^2)),
    0.025
  )
})

test_that("Gaussian quadrature is invariant under orthogonal changes and eigensigns", {
  mu <- c(0.4, -0.1, 0.25)
  Sigma <- matrix(c(
    1.0, 0.12, -0.08,
    0.12, 0.7, 0.05,
    -0.08, 0.05, 0.45
  ), 3L)
  omega <- c(-0.2, 0.3, 0.1)
  t <- c(0.4, 1.1, 2.2)
  base <- gaussian_ball_profile_quadrature(
    omega, mu, Sigma, t,
    control = list(gaussian_quadrature_abs_tol = 1e-6)
  )
  Q <- qr.Q(qr(matrix(c(1, 2, -1, 0, 1, 2, 2, -1, 1), 3L)))
  rotated <- gaussian_ball_profile_quadrature(
    drop(Q %*% omega), drop(Q %*% mu), Q %*% Sigma %*% t(Q), t,
    control = list(gaussian_quadrature_abs_tol = 1e-6)
  )
  expect_equal(rotated$F, base$F, tolerance = 2e-11)
  expect_equal(rotated$gradient_mu, base$gradient_mu %*% t(Q), tolerance = 3e-10)
  for (k in seq_along(t)) {
    base_K <- gaussian_test_matrix_gradient(base$gradient_vech_sigma[k, ], 3L)
    rotated_K <- gaussian_test_matrix_gradient(rotated$gradient_vech_sigma[k, ], 3L)
    expect_equal(rotated_K, Q %*% base_K %*% t(Q), tolerance = 4e-10)
  }

  eig <- eigen(Sigma, symmetric = TRUE)
  signed_eig <- eig
  signed_eig$vectors <- sweep(eig$vectors, 2L, c(-1, 1, -1), "*")
  sign_changed <- gaussian_ball_profile_quadrature(
    omega, mu, Sigma, t,
    control = list(gaussian_quadrature_abs_tol = 1e-6),
    spectral = signed_eig
  )
  expect_equal(sign_changed$F, base$F, tolerance = 2e-12)
  expect_equal(sign_changed$derivative, base$derivative, tolerance = 2e-11)
})

test_that("normal and logistic-Gaussian use the same ilr Gaussian engine", {
  set.seed(8126)
  z <- mvtnorm::rmvnorm(
    14L, c(0.25, -0.2), matrix(c(0.7, 0.1, 0.1, 0.45), 2L)
  )
  simplex <- logistic_gaussian_ilr_to_simplex(z, ambient_dim = 3L)
  normal_spec <- make_mvnormal_spec("both")
  lg_spec <- make_logistic_gaussian_spec("both")
  normal_theta <- normal_spec$fit_theta(
    z, NULL, list(type = "composite"), list()
  )
  lg_theta <- lg_spec$fit_theta(
    simplex, NULL, list(type = "composite"), list()
  )
  expect_equal(lg_theta$mu_ilr, normal_theta$mu, tolerance = 1e-13)
  expect_equal(lg_theta$Sigma_ilr, normal_theta$Sigma, tolerance = 1e-13)
  center <- simplex[3L, ]
  center_ilr <- logistic_gaussian_point_to_ilr(center)
  radii <- c(0.3, 0.9, 1.8)
  normal_profile <- gaussian_ball_profile_quadrature(
    center_ilr, normal_theta$mu, normal_theta$Sigma, radii
  )
  lg_profile <- gaussian_ball_profile_quadrature(
    center_ilr, lg_theta$mu_ilr, lg_theta$Sigma_ilr, radii
  )
  expect_equal(lg_profile$F, normal_profile$F, tolerance = 1e-13)
  expect_equal(lg_profile$derivative, normal_profile$derivative, tolerance = 1e-13)
  expect_equal(
    gaussian_score_matrix_vech(z, normal_theta$mu, normal_theta$Sigma),
    gaussian_score_matrix_vech(
      logistic_gaussian_ilr_matrix(simplex), lg_theta$mu_ilr,
      lg_theta$Sigma_ilr
    ),
    tolerance = 1e-13
  )
  expect_equal(
    lg_spec$profile_eval(
      center, radii, lg_theta,
      control = list(derivative_method = "quadrature")
    ),
    normal_profile$F,
    tolerance = 2e-9
  )
  expect_equal(
    gaussian_fisher_information_vech(normal_theta$Sigma),
    gaussian_fisher_information_vech(lg_theta$Sigma_ilr),
    tolerance = 1e-13
  )

  ks_n <- prepare_ks_observed_data(
    z, normal_spec, normal_theta, make_sample_unique_distance_ks_grid(),
    control = list(derivative_method = "quadrature"), light = TRUE
  )
  cvm_n <- prepare_cvm_observed_data_from_sample_ks(
    z, normal_spec, normal_theta, ks_n,
    control = list(derivative_method = "quadrature")
  )
  ks_l <- prepare_ks_observed_data(
    simplex, lg_spec, lg_theta, make_sample_unique_distance_ks_grid(),
    control = list(derivative_method = "quadrature"), light = TRUE
  )
  cvm_l <- prepare_cvm_observed_data_from_sample_ks(
    simplex, lg_spec, lg_theta, ks_l,
    control = list(derivative_method = "quadrature")
  )
  prep_n <- prepare_mvnormal_fast_multiplier(
    normal_spec, z, normal_theta, ks_n, cvm_n,
    list(derivative_method = "quadrature"), "both"
  )
  prep_l <- prepare_logistic_gaussian_fast_multiplier(
    lg_spec, simplex, lg_theta, ks_l, cvm_l,
    list(derivative_method = "quadrature"), "both"
  )
  expect_equal(prep_l$D_ks$derivative_sorted,
               prep_n$D_ks$derivative_sorted, tolerance = 2e-12)
  expect_equal(prep_l$S_obs, prep_n$S_obs, tolerance = 2e-12)
  expect_equal(prep_l$Vhat, prep_n$Vhat, tolerance = 2e-12)
  expect_equal(
    prep_l$D_ks$derivative_sorted %*% t(solve(prep_l$Vhat)),
    prep_n$D_ks$derivative_sorted %*% t(solve(prep_n$Vhat)),
    tolerance = 2e-12
  )
})

test_that("logistic Gaussian quadratic-form dispatcher returns finite probabilities", {
  normal_prob <- logistic_gaussian_quadform_tail_probability(
    q = 1,
    lambda = c(0.35, 0.25),
    h = c(1, 1),
    delta = c(0.1, 0.2),
    control = list()
  )
  expect_true(is.finite(normal_prob))
  expect_true(normal_prob >= 0 && normal_prob <= 1)

  ill_prob <- logistic_gaussian_quadform_tail_probability(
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

test_that("generic controls default to auto and take precedence over LG aliases", {
  expect_identical(mvnormal_quadform_settings(list())$method, "auto")
  expect_identical(
    mvnormal_quadform_settings(list(
      mvnormal_quadform_method = "davies",
      logistic_gaussian_quadform_method = "hbe"
    ))$method,
    "davies"
  )
})

test_that("the quadratic-form Monte Carlo fallback preserves the caller's RNG", {
  settings <- list(mc_label = "test", mc_abs_error = 1,
                   mc_batch_size = 1000L, mc_conf_level = 0.95,
                   mc_seed = 41L)
  set.seed(17)
  before <- .Random.seed
  result <- suppressMessages(mvnormal_quadform_mc_cdf(
    q = c(0.5, 1, 2),
    canonical = list(lambda = 1, h = 1, delta = 0),
    settings = settings
  ))
  expect_identical(.Random.seed, before)
  expect_identical(result$n, 1000L)
  expect_true(all(diff(result$probability) >= 0))
  expect_true(all(result$probability >= result$interval[, "lower"] &
                  result$probability <= result$interval[, "upper"]))
})

test_that("HBE has exact central equal-weight and single noncentral limits", {
  x <- c(-1, 0, 0.1, 1, 5, 20, Inf)
  expect_equal(mvnormal_quadform_hbe(x, c(2, 2), c(1, 3)),
               stats::pchisq(x / 2, 4), tolerance = 1e-13)
  expect_equal(mvnormal_quadform_hbe(x, 3, 2, 4),
               stats::pchisq(x / 3, 2, ncp = 4), tolerance = 1e-13)
  # Cumulants 8, 28, 208 give an independently parameterised shifted gamma law.
  scale <- 208 / (2 * 28)
  shape <- 28 / scale^2
  shift <- 8 - shape * scale
  expect_equal(mvnormal_quadform_hbe(x, c(1, 2), c(2, 3)),
               stats::pgamma(x - shift, shape = shape, scale = scale),
               tolerance = 1e-13)
})

test_that("HBE is invariant to scaling, ordering and splitting chi-square terms", {
  x <- c(1, 3, 10, 30)
  weights <- c(0.4, 1.5, 3)
  dfs <- c(1, 2, 4)
  ncps <- c(0.2, 0, 1)
  expected <- mvnormal_quadform_hbe(x, weights, dfs, ncps)
  expect_equal(mvnormal_quadform_hbe(7 * x, 7 * weights, dfs, ncps), expected)
  expect_equal(mvnormal_quadform_hbe(x, rev(weights), rev(dfs), rev(ncps)), expected)
  expect_equal(mvnormal_quadform_hbe(x, c(0.4, 1.5, 3, 3),
                                   c(1, 2, 1, 3), c(0.2, 0, 0.25, 0.75)), expected)
  expect_equal(mvnormal_quadform_cdf(x, weights, dfs, ncps,
                                   control = list(mvnormal_quadform_method = "hbe")),
               expected, tolerance = 1e-13)
  expect_true(all(diff(expected) >= 0 & expected[-1L] <= 1))
})
