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

test_that("fixed-kappa vMF MLE fits only the resultant direction", {
  set.seed(1401)
  x <- rotasym::r_vMF(80L, mu = c(1, 0, 0), kappa = 2)
  theta <- fit_vmf_fixed_kappa_theta(x,
                                     null = list(type = "composite", kappa = 2))
  expect_equal(theta$kappa, 2)
  expect_equal(sqrt(sum(theta$mu^2)), 1, tolerance = 1e-14)
  expect_equal(
    theta$mu, colSums(x) / sqrt(sum(colSums(x)^2)), tolerance = 1e-12)
  score <- theta$kappa * x %*% vmf_fixed_kappa_tangent_basis(theta$mu)
  expect_identical(dim(score), c(80L, 2L))
  expect_lt(
    max(abs(colSums(score))),
    1e-10
  )
})

test_that("fixed-kappa vMF tangent score has the stated Fisher information", {
  theta <- list(
    mu = c(1, 0, 0, 0, 0, 0),
    kappa = 1
  )
  basis <- vmf_fixed_kappa_tangent_basis(theta$mu)
  expect_equal(crossprod(basis), diag(5L), tolerance = 1e-12)
  expect_equal(drop(crossprod(theta$mu, basis)), rep(0, 5L), tolerance = 1e-12)
  information <- vmf_fixed_kappa_information(
    normalize_vmf_fixed_kappa_theta(theta, theta$kappa))
  expect_identical(dim(information), c(5L, 5L))
  expect_true(all(eigen(information, symmetric = TRUE, only.values = TRUE)$values > 0))
})

test_that("the canonical uniform information is the limit in every tested dimension", {
  for (q in c(1L, 2L, 5L)) {
    expect_identical(A_q_prime(0, q), 1 / (q + 1L))
    expect_identical(dot_psi_xi(numeric(q + 1L), q), -diag(q + 1L) / (q + 1L))
    expect_equal(A_q(1e-4, q) / 1e-4, A_q_prime(0, q), tolerance = 5e-9)
  }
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

test_that("FAST uses the uniform information when the observed concentration is zero", {
  for (p in c(2L, 3L)) {
    x <- rbind(diag(p), -diag(p))
    n <- nrow(x)
    # The Exp(1) multipliers that gof_test() draws with seed = 25L
    set.seed(25L)
    weights <- matrix(rexp(3L * n), 3L, byrow = TRUE)
    dots <- tcrossprod(x)
    balls <- lapply(seq_len(n), function(i) outer(dots[i, ], dots[i, ], ">="))
    empirical <- function(probability) {
      t(vapply(balls, function(ball) drop(probability %*% ball), numeric(n)))
    }
    # First moment of the uniform law over each cap, along its center.
    moment <- if (p == 2L) sqrt(1 - dots^2) / pi else (1 - dots^2) / 4
    empirical_observed <- empirical(rep(1 / n, n))
    expected <- t(apply(weights, 1L, function(w) {
      probability <- w / sum(w)
      score <- drop(crossprod(probability, x))
      shift <- p * moment * drop(x %*% score)
      process <- sqrt(n) * (empirical(probability) - empirical_observed - shift)
      c(ks = max(abs(process)), cvm = mean(process^2))
    }))
    fast <- gof_test(x, "vmf", B = nrow(weights), seed = 25L,
                     bootstrap = "fast", distance_type = "geodesic")
    expect_identical(fast$observed$theta_hat$kappa, 0)
    expect_identical(fast$bootstrap$used, "fast")
    for (stat in c("ks", "cvm")) {
      expect_lt(max(abs(fast$bootstrap$statistics[[stat]] - expected[, stat])),
                1e-12)
    }
    # Refits reach zero concentration only with balanced weights
    refit <- function(w) {
      make_vmf_spec("geodesic")$fit_theta(x, w / mean(w),
                                          list(type = "composite"), list())
    }
    expect_equal(refit(rep(1, n))$kappa, 0)
    expect_gt(refit(seq_len(n))$kappa, 0)
  }
})

test_that("simple fixed-kappa vMF uses the external concentration", {
  set.seed(1404)
  x <- rotasym::r_vMF(12L, mu = c(1, 0, 0), kappa = 2)
  run <- function(theta) gof_test(
    h0 = "vmf_fixed_kappa", data = x, kappa = 2,
    null = list(type = "simple", theta = theta), B = 5L, seed = 1405L,
    keep = list(bootstrap_statistics = TRUE, bootstrap_thetas = FALSE),
    bootstrap = "reestimated")
  simple <- run(list(mu = c(1, 0, 0)))
  redundant <- run(list(mu = c(1, 0, 0), kappa = 2))
  expect_equal(simple$observed$theta_hat$kappa, 2)
  expect_identical(simple$bootstrap$used, "reestimated")
  expect_true(is.finite(simple$inference$ks$p_value))
  expect_identical(simple$observed, redundant$observed)
  expect_identical(simple$bootstrap, redundant$bootstrap)
  expect_identical(simple$inference, redundant$inference)
  near <- run(list(mu = c(1, 0, 0), kappa = 2 + 1e-13))
  expect_identical(simple$observed, near$observed)
  expect_identical(simple$inference, near$inference)
  expect_error(run(list(
    mu = c(1, 0, 0),
    kappa = 3
  )),
               "theta\\$kappa.*inconsistent.*argument kappa")
})

test_that("S1 uniform angular CDF and sphere distances match exact values", {
  cdf <- build_vmf_s1_cdf(c(1, 0), kappa = 0, n_grid = 101L)
  expect_equal(cdf$cdf, seq(0, 1, length.out = 101L), tolerance = 1e-12)
  expect_equal(evaluate_vmf_s1_cdf(pi, cdf), 0.5, tolerance = 1e-12)
  # A chordal ball of radius 1 is an arc of length 2 pi / 3
  arc <- s1_event_segments_chordal(c(1, 0), 1)
  expect_equal(vmf_s1_segments_probability(arc, cdf), 1 / 3, tolerance = 1e-12)
  expect_equal(profile_vmf_s1_chordal(c(1, 0), c(1, 0), 0, c(0, 1, 2),
                                      cdf_object = cdf),
               c(0, 1 / 3, 1), tolerance = 1e-12)
  # Spec hooks receive admitted rows.
  x <- normalize_vmf_data(c(2, 0, 0), common_radius = FALSE)
  y <- normalize_vmf_data(c(0, 3, 0), common_radius = FALSE)
  expect_equal(as.numeric(make_vmf_spec("chordal")$distance_matrix(x, y)),
               sqrt(2))
  expect_equal(as.numeric(make_vmf_spec("geodesic")$distance_matrix(x, y)),
               pi / 2)
  expect_error(make_vmf_spec("invalid"), "chordal")
})

unit_circle <- function(angle) c(cos(angle), sin(angle))

# Integrate angular density directly, with breakpoints around the mean direction
# so adaptive quadrature also resolves highly concentrated endpoint peaks.
angular_vmf_integral <- function(
  xi, omega_angle, radius, score_component = NULL) {
  kappa <- sqrt(sum(xi^2))
  mean <- atan2(xi[2], xi[1])
  lower <- omega_angle - radius
  upper <- omega_angle + radius
  scale <- sqrt(max(1, kappa))
  means <- mean + 2 * pi * (-2:2)
  knots <- c(outer(means, c(-8, -3, 0, 3, 8) / scale, "+"))
  knots <- sort(unique(c(lower, knots[knots > lower & knots < upper], upper)))
  if (length(knots) == 1L) return(0)
  mean_score <- if (kappa == 0) c(0, 0) else
    besselI(kappa, 1, TRUE) / besselI(kappa, 0, TRUE) * xi / kappa
  f <- function(phi) {
    density <- exp(-2 * kappa * sin((phi - mean) / 2)^2) / (2 * pi * besselI(
      kappa, 0, TRUE))
    if (is.null(score_component)) return(density)
    coordinate <- if (score_component == 1L) cos(phi) else sin(phi)
    density * (coordinate - mean_score[score_component])
  }
  sum(vapply(seq_len(length(knots) - 1L), function(i) {
    stats::integrate(f, knots[i], knots[i +
                                        1L], abs.tol = 2e-13, rel.tol = 2e-12)$value
  }, numeric(1)))
}

test_that("circular derivatives agree with independent angular references", {
  errors <- numeric(7L)
  alpha <- .61
  mu <- unit_circle(alpha)
  for (kappa in c(0, 1e-7, .2, 3, 200, 1e4, 9e4)) {
    xi <- kappa * mu
    scale <- sqrt(max(1, kappa))
    for (delta in c(0, pi, .91, 1e-8)) {
      omega_angle <- alpha + delta
      omega <- unit_circle(omega_angle)
      radii <- sort(unique(c(1e-6, .07, .7, pi - 1e-5,
                            pmax(1e-5, pmin(
                              pi - 1e-5, abs(delta) + c(-1, 0, 1) / scale)))))
      chordal <- 2 * sin(radii / 2)
      value <- vmf_profile_and_deriv_xi(omega, xi, radii)
      chord <- vmf_profile_and_deriv_xi(omega, xi, chordal, "chordal")
      coarse <- vmf_profile_and_deriv_xi(omega, xi, radii, grid_size = 17L)
      gradient <- t(vapply(radii, function(r) {
        vapply(1:2, function(j) angular_vmf_integral(xi, omega_angle, r, j),
               numeric(1))
      }, numeric(2)))
      probability <- vapply(radii, function(r) {
        angular_vmf_integral(xi, omega_angle, r)
      }, numeric(1))
      errors[7L] <- max(errors[7L], abs(value$F - probability))
      h <- 5e-5 * scale
      fd <- t(vapply(radii, function(r) {
        vapply(1:2, function(j) {
          increment <- h * diag(2)[, j]
          (angular_vmf_integral(xi + increment, omega_angle, r) -
             angular_vmf_integral(xi - increment, omega_angle, r)) / (2 * h)
        }, numeric(1))
      }, numeric(2)))
      errors[1:4] <- pmax(errors[1:4], c(
        max(abs(value$derivative - gradient)), max(abs(value$derivative - fd)),
        max(abs(value$derivative - chord$derivative)),
        max(abs(coarse$derivative - gradient))))
      if (kappa > 0) {
        B <- vmf_fixed_kappa_tangent_basis(mu)
        orientation <- sum(B[, 1L] * c(-mu[2L], mu[1L]))
        fixed <- drop(value$derivative %*% (kappa * B))
        density <- function(phi) {
          exp(-2 * kappa * sin((phi - alpha) / 2)^2) / (2 * pi * besselI(
            kappa, 0, TRUE))
        }
        endpoints <-
          orientation *
            (density(omega_angle - radii) - density(omega_angle + radii))
        h_angle <- 5e-4 / scale
        fixed_fd <- vapply(radii, function(r) {
          profile <- function(h) angular_vmf_integral(
            kappa * unit_circle(alpha + h), omega_angle, r)
          orientation * (8 * (profile(h_angle) - profile(-h_angle)) -
            (profile(2 * h_angle) - profile(-2 * h_angle))) / (12 * h_angle)
        }, numeric(1))
        errors[5:6] <- pmax(
          errors[5:6],
          c(max(abs(fixed - endpoints)), max(abs(fixed - fixed_fd))))
      }
    }
  }
  # Adaptive integration is tighter than finite differences, which also
  # amplify roundoff. The coarsest grid is checked separately.
  expect_lt(errors[1], 2e-12)
  expect_lt(errors[2], 2e-9)
  expect_lt(errors[3], 2e-10)
  expect_lt(errors[4], 2e-9)
  expect_lt(errors[5], 5e-9)
  expect_lt(errors[6], 2e-7)
  expect_lt(errors[7], 5e-12)
})

test_that("circular FAST quadrature works through the public GOF interface", {
  angle <- c(-1.3, -.9, -.42, -.14, .2, .38, .64, .75, .91, 1.12)
  x <- cbind(cos(angle), sin(angle))
  for (h0 in c("vmf", "vmf_fixed_kappa")) {
    fixed <- h0 == "vmf_fixed_kappa"
    for (distance in c("chordal", "geodesic")) {
      for (stats in list("ks", "cvm", c("ks", "cvm"))) {
        controls <- list(derivative_grid_size = if (fixed) 33L else 17L)
        if (!fixed) controls$derivative_method <- "quadrature"
        args <- c(list(
          data = x, h0 = h0, distance_type = distance, statistics = stats,
          B = 3L, seed = 701L, control = controls,
          keep = list(observed_profiles = TRUE)),
          if (fixed) list(kappa = 3))
        set.seed(523L)
        rng <- .Random.seed
        fit <- do.call(gof_test, args)
        expect_identical(.Random.seed, rng)
        expect_identical(fit$bootstrap$used, "fast")
        expect_null(fit$diagnostics$derivative_mc_size)
        expect_named(fit$inference, stats)
        for (stat in stats) {
          expect_true(all(is.finite(fit$bootstrap$statistics[[stat]])))
          expect_identical(dim(fit$observed[[stat]]$theoretical_profile),
                           c(nrow(x), nrow(x)))
        }
      }
    }
  }
})

test_that("vMF profiles and derivatives saturate at the metric diameter", {
  for (metric in c("geodesic", "chordal")) {
    diameter <- if (metric == "geodesic") pi else 2
    radii <- c(0, diameter - 0.1, diameter, diameter + 0.1, 2 * diameter, Inf)
    for (q in c(1L, 2L, 4L)) {
      omega <- c(1, rep(0, q))
      mu <- c(0, 1, rep(0, q - 1))
      profile <- profile_vmf(omega, mu, 3, radii, metric)
      expect_true(profile[2L] < 1)
      expect_identical(profile[-2L], c(0, rep(1, 4)))
      value <- vmf_profile_and_deriv_xi(omega, 3 * mu, radii, metric)
      expect_identical(value$F[-2L], profile[-2L])
      expect_identical(value$derivative[-2L, ], matrix(0, 5, q + 1L))
    }
  }
})

integral_profile_unit <- function(x) {
  x <- as.numeric(x)
  x / sqrt(sum(x^2))
}

reference_vmf_profile <- function(
  omega,
  mu,
  kappa,
  t_values,
  distance_type = "geodesic"
) {
  omega <- integral_profile_unit(omega)
  mu <- integral_profile_unit(mu)
  rho <- sum(mu * omega)
  q <- length(mu)

  vapply(t_values, function(t) {
    threshold <- if (identical(distance_type, "chordal")) {
      1 - t^2 / 2
    } else {
      cos(t)
    }

    density_T <- function(s) {
      log_c_q <- rotasym::c_vMF(
        p = q,
        kappa = kappa,
        log = TRUE
      )
      log_exp_term <- kappa * rho * s
      log_power_term <- ((q - 3) / 2) * log(1 - s^2)
      log_numerator <- log_c_q + log_exp_term + log_power_term
      kappa_term <- kappa * sqrt((1 - s^2) * (1 - rho^2))
      log_denominator <- rotasym::c_vMF(
        p = q - 1,
        kappa = kappa_term,
        log = TRUE
      )

      exp(log_numerator - log_denominator)
    }

    1 - stats::integrate(
      density_T,
      lower = -1 + 1e-8,
      upper = threshold,
      rel.tol = 1e-8,
      abs.tol = 1e-10
    )$value
  }, numeric(1))
}

test_that("vMF profiles match a closed-form cap and a direct integral on S5", {
  direction <- c(1, 0, 0)
  kappa <- 5
  angle <- c(0, 1e-8, 0.7, pi)
  expected <- expm1(-2 * kappa * sin(angle / 2)^2) / expm1(-2 * kappa)
  for (metric in c("geodesic", "chordal")) {
    radii <- if (metric == "geodesic") angle else 2 * sin(angle / 2)
    result <- profile_vmf(direction, direction, kappa, radii, metric)
    expect_identical(result[c(1L, 4L)], c(0, 1))
    expect_equal(result[2:3] / expected[2:3], c(1, 1), tolerance = 1e-12)
  }

  mu <- integral_profile_unit(c(1, -0.4, 0.7, 0.2, -0.5, 0.9))
  omega <- integral_profile_unit(c(-0.3, 0.8, 0.1, -0.6, 0.4, 1.1))
  radii <- c(0.35, 0.9, 1.4, 2.1)

  for (kappa in c(2, 10)) {
    reference <- reference_vmf_profile(
      omega = omega,
      mu = mu,
      kappa = kappa,
      t_values = radii,
      distance_type = "geodesic"
    )
    current <- profile_vmf(
      omega = omega,
      mu = mu,
      kappa = kappa,
      t_values = radii,
      distance_type = "geodesic"
    )

    expect_equal(current, reference, tolerance = 2e-9)
  }
})
