gaussian_test_reference_F <- function(omega, mu, Sigma, t) {
  eig <- eigen(Sigma, symmetric = TRUE)
  nu <- drop(crossprod(eig$vectors, mu - omega))
  # Farebrother at a tighter tolerance than the package uses
  vapply(t^2, function(q) if (q <= 0) 0 else
    1 - CompQuadForm::farebrother(q, lambda = eig$values, h = rep.int(1, length(mu)),
                                  delta = nu^2 / eig$values, eps = 1e-12)$Qq, numeric(1))
}

gaussian_test_theta_to_state <- function(theta, q) {
  list(
    mu = theta[seq_len(q)],
    Sigma = ivech(theta[q + seq_len(q * (q + 1L) / 2L)], q)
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
  expect_equal(result$derivative[, 1L], expected_mu, tolerance = 2e-12)
  expect_equal(result$derivative[, 2L], expected_variance, tolerance = 2e-12)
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
  theta <- c(mu, vech(Sigma))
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
  theta <- c(mu, vech(Sigma))
  numerical <- central_difference(function(value) {
    state <- gaussian_test_theta_to_state(value, q)
    gaussian_test_reference_F(omega, state$mu, state$Sigma, t)
  }, theta, relative_step = 2e-5)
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
    result$derivative[1L, -seq_len(q)], q
  )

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
    sqrt(sum((score_outer - information)^2)) / sqrt(sum(information^2)),
    0.025
  )

  theta <- c(mu, vech(Sigma))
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
    1.0,
    0.12,
    -0.08,
    0.12,
    0.7,
    0.05,
    -0.08,
    0.05,
    0.45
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
  expect_equal(
    rotated$derivative[, 1:3], base$derivative[, 1:3] %*% t(Q),
    tolerance = 3e-10)
  for (k in seq_along(t)) {
    base_K <- gaussian_test_matrix_gradient(base$derivative[k, -(1:3)], 3L)
    rotated_K <- gaussian_test_matrix_gradient(rotated$derivative[k, -(1:3)],
                                               3L)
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
    14L,
    c(0.25, -0.2),
    matrix(c(0.7, 0.1, 0.1, 0.45), 2L)
  )
  simplex <- logistic_gaussian_ilr_to_simplex(z, ambient_dim = 3L)
  simplex_data <- normalize_logistic_gaussian_data(simplex)
  normal_spec <- make_mvnormal_spec("both")
  lg_spec <- make_logistic_gaussian_spec("both")
  normal_theta <- normal_spec$fit_theta(
    z,
    NULL,
    list(type = "composite"),
    list()
  )
  lg_theta <- lg_spec$fit_theta(
    simplex_data,
    NULL,
    list(type = "composite"),
    list()
  )
  expect_equal(lg_theta$mu_ilr, normal_theta$mu, tolerance = 1e-13)
  expect_equal(lg_theta$Sigma_ilr, normal_theta$Sigma, tolerance = 1e-13)
  center <- simplex[3L, ]
  center_ilr <- logistic_gaussian_ilr_matrix(center)[1L, ]
  radii <- c(0.3, 0.9, 1.8)
  normal_profile <- gaussian_ball_profile_quadrature(
    center_ilr, normal_theta$mu, normal_theta$Sigma, radii
  )
  expect_equal(
    lg_spec$profile_eval(
      center,
      radii,
      lg_theta,
      control = list(derivative_method = "quadrature")
    ),
    normal_profile$F,
    tolerance = 2e-9
  )

  # Derivative tables at the sorted sample distances of each center
  control <- list(derivative_method = "quadrature")
  derivative_table <- function(spec, data, theta) {
    sorted <- prep_sample_obs(data, spec, theta, control = control,
                              light = TRUE, keep_profiles = FALSE,
                              n_cores = 1L)$sorted_distance_matrix
    prep <- spec$fast_multiplier_prepare(data, theta, control)
    prep$D <- do.call(rbind, lapply(seq_len(nrow(sorted)), function(i) {
      prep$derivative(i, sorted[i, ])
    }))
    prep
  }
  prep_n <- derivative_table(normal_spec, z, normal_theta)
  prep_l <- derivative_table(lg_spec, simplex_data, lg_theta)
  expect_equal(prep_l$D, prep_n$D, tolerance = 2e-12)
  expect_equal(prep_l$S_obs, prep_n$S_obs, tolerance = 2e-12)
  expect_equal(prep_l$Vhat, prep_n$Vhat, tolerance = 2e-12)
  expect_equal(
    prep_l$D %*% t(solve(prep_l$Vhat)),
    prep_n$D %*% t(solve(prep_n$Vhat)),
    tolerance = 2e-12
  )
})

test_that("Gaussian quadrature handles nearly repeated eigenvalues and limiting radii", {
  Sigma <- diag(c(1, 1 + 1e-11, 0.4))
  mu <- c(1, 2, 3) / 15
  omega <- rev(mu) / 3
  radii <- c(0.2, 1, 3)
  result <- gaussian_ball_profile_quadrature(
    omega, mu, Sigma, c(0, radii, Inf),
    control = list(gaussian_quadrature_abs_tol = 1e-6)
  )
  reference <- vapply(radii, function(radius) {
    gaussian_test_reference_F(omega, mu, Sigma, radius)
  }, numeric(1))
  expect_equal(result$F, c(0, reference, 1), tolerance = 3e-8)
  expect_true(all(is.finite(result$derivative)))
})

test_that("quadratic-form profiles are chi-squared at the centre and finite", {
  mvn_theta <- normalize_mvnormal_theta(list(mu = c(0, 0), Sigma = diag(2)))
  mvn_probability <- make_mvnormal_spec()$profile_eval(
    omega = c(0, 0), t = 1,
    theta = mvn_theta
  )
  expect_equal(mvn_probability, stats::pchisq(1, df = 2), tolerance = 1e-12)

  lg_theta <- normalize_logistic_gaussian_theta(list(mu_ilr = 0, Sigma_ilr = matrix(1, 1, 1)))
  lg_probability <- make_logistic_gaussian_spec()$profile_eval(
    omega = c(0.5, 0.5), t = 1,
    theta = lg_theta
  )
  expect_equal(
    lg_probability,
    stats::pchisq(1, df = 1),
    tolerance = 1e-12
  )

  # Quadratic-form probabilities, also of an ill-conditioned form
  normal_prob <- mvnormal_quadform_cdf(
    q = 1,
    lambda = c(0.35, 0.25),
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
    delta = rep(75, 13),
    control = list()
  )
  expect_true(is.finite(ill_prob))
  expect_true(ill_prob >= 0 && ill_prob <= 1)
})

test_that("unresolved thresholds fall back to a batched, seeded Monte Carlo", {
  local_mocked_bindings(mvnormal_quadform_one_auto = function(...) NA_real_)
  control <- list(quadform_control = list(mc_batch_size = 64, mc_abs_error = .5))
  # The Monte Carlo has its own seed and preserves the caller's RNG
  set.seed(17)
  before <- .Random.seed
  expect_message(p <- mvnormal_quadform_cdf(c(.5, 0, 3), c(.5, 1), control = control),
                 "Monte Carlo evaluation of 2 quadratic-form probabilities",
                 fixed = TRUE)
  expect_identical(.Random.seed, before)
  # mc_abs_error = .5 stops after one batch of 64 draws
  expect_identical(p[2L], 0)
  expect_true(p[1L] < p[3L])
  expect_true(all(p * 64L == round(p * 64L)))
})
test_that("finite Gaussian profile radii cannot silently overflow the CDF", {
  x <- rbind(c(-7e153, 0), c(7e153, 0), c(0, 0), c(0, 1e152))
  run <- function(x, variance) {
    gof_test(x, "mvnormal", theta = list(mu = c(0, 0), Sigma = diag(variance, 2)),
             B = 2L, seed = 1L, keep = list(observed_profiles = TRUE))
  }
  expect_error(run(x, 8e307), "Quadratic-form thresholds must be finite")
  scaled <- x / sqrt(8e307)
  fit <- run(scaled, 1)
  reference <- pchisq(sum((scaled[1L, ] - scaled[2L, ])^2),
                     df = 2, ncp = sum(scaled[1L, ]^2))
  expect_equal(fit$observed$ks$theoretical_profile[1L, 2L], reference)
})
