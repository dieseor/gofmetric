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

  expect_equal(A_q(theta_hat$kappa, q = 2), r_bar, tolerance = 1e-8)
})

test_that("fixed-kappa vMF MLE fits only the resultant direction", {
  set.seed(1401)
  x <- rotasym::r_vMF(80L, mu = c(1, 0, 0), kappa = 2)
  theta <- fit_vmf_fixed_kappa_theta(x, null = list(type = "composite"),
                                     kappa = 2)
  expect_equal(theta$kappa, 2)
  expect_equal(
    theta$mu, colSums(x) / sqrt(sum(colSums(x)^2)), tolerance = 1e-12)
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
  expect_identical(simple$inference, redundant$inference)
  expect_error(run(list(
    mu = c(1, 0, 0),
    kappa = 3
  )),
               "theta\\$kappa.*inconsistent.*argument kappa")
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
  alpha <- .61
  mu <- unit_circle(alpha)
  for (kappa in c(0, 3, 9e4)) {
    xi <- kappa * mu
    delta <- if (kappa == 0) 0 else .91
    omega_angle <- alpha + delta
    omega <- unit_circle(omega_angle)
    near_boundary <- delta + c(-1, 1) / sqrt(max(1, kappa))
    radii <- sort(unique(c(.07, .7, pi - 1e-5, near_boundary[near_boundary > 0])))
    value <- vmf_profile_and_deriv_xi(omega, xi, radii)
    gradient <- t(vapply(radii, function(r) {
      vapply(1:2, function(j) angular_vmf_integral(xi, omega_angle, r, j), numeric(1))
    }, numeric(2)))
    probability <- vapply(radii, function(r) angular_vmf_integral(xi, omega_angle, r),
                          numeric(1))
    expect_lt(max(abs(value$derivative - gradient)), 2e-9)
    expect_lt(max(abs(value$F - probability)), 5e-12)

    if (kappa > 0) {
      basis <- vmf_fixed_kappa_tangent_basis(mu)
      orientation <- sum(basis[, 1L] * c(-mu[2L], mu[1L]))
      density <- function(phi) {
        exp(-2 * kappa * sin((phi - alpha) / 2)^2) / (2 * pi * besselI(kappa, 0, TRUE))
      }
      endpoints <- orientation * (density(omega_angle - radii) - density(omega_angle + radii))
      expect_lt(max(abs(drop(value$derivative %*% (kappa * basis)) - endpoints)), 5e-9)
    }
  }
})

test_that("circular FAST quadrature works through the public GOF interface", {
  angle <- c(-1.3, -.9, -.42, -.14, .2, .38, .64, .75, .91, 1.12)
  x <- cbind(cos(angle), sin(angle))
  cases <- list(
    list(h0 = "vmf", distance_type = "chordal", statistics = c("ks", "cvm")),
    list(h0 = "vmf_fixed_kappa", distance_type = "geodesic", statistics = c("ks", "cvm"))
  )
  expect_error(gof_test(x, "vmf", distance_type = "invalid"), "chordal")
  set.seed(523L)
  rng <- .Random.seed
  for (args in cases) {
    control <- if (args$h0 == "vmf") {
      list(derivative_grid_size = 17L, derivative_method = "quadrature")
    } else {
      args$kappa <- 3
      list(derivative_grid_size = 33L)
    }
    fit <- do.call(gof_test, c(args, list(
      data = x, B = 3L, seed = 701L, control = control,
      keep = list(observed_profiles = TRUE)
    )))
    expect_identical(.Random.seed, rng)
    expect_identical(fit$bootstrap$used, "fast")
    expect_null(fit$diagnostics$derivative_mc_size)
    for (stat in args$statistics) {
      expect_true(all(is.finite(fit$bootstrap$statistics[[stat]])))
    }
  }
})

test_that("vMF profiles and derivatives saturate at the metric diameter", {
  for (metric in c("geodesic", "chordal")) {
    diameter <- if (metric == "geodesic") pi else 2
    radii <- c(0, diameter - 0.1, diameter, diameter + 0.1, Inf)
    for (q in c(1L, 2L)) {
      omega <- c(1, rep(0, q))
      mu <- c(0, 1, rep(0, q - 1))
      profile <- profile_vmf(omega, mu, 3, radii, metric)
      expect_true(profile[2L] < 1)
      expect_identical(profile[-2L], c(0, rep(1, 3)))
      value <- vmf_profile_and_deriv_xi(omega, 3 * mu, radii, metric)
      expect_identical(value$F[-2L], profile[-2L])
      expect_identical(value$derivative[-2L, ], matrix(0, 4, q + 1L))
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

  reference <- reference_vmf_profile(omega, mu, kappa = 10, t_values = radii,
                                     distance_type = "geodesic")
  current <- profile_vmf(omega, mu, 10, radii, "geodesic")
  expect_equal(current, reference, tolerance = 2e-9)
})

test_that("circular profiles respect both ends of the angular CDF", {
  x <- rbind(c(1, 0), c(0, 1), c(-1, 0), c(0, -1))
  for (metric in c("geodesic", "chordal")) {
    fit <- gof_test(x, "vmf", c(1, 0), distance_type = metric, B = 2, seed = 1,
                    keep = list(observed_profiles = TRUE))
    F <- fit$observed$ks$theoretical_profile
    expect_equal(F[2, ], c(.5, 0, .5, 1), tolerance = 1e-7)
    expect_equal(F[1, 2] + F[3, 2], 1, tolerance = 1e-7)
  }
  expect_error(solve_vmf_kappa_from_rbar(1, 2), "finite")
  expect_error(solve_vmf_kappa_from_rbar(1 - 1e-11, 2), "bracket")
  expect_error(normalize_vmf_theta(list(mu = c(1e200, 0), kappa = 1)), "norm")
})
