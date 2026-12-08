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
      value <- vmf_profile_and_derivative_xi(omega, xi, radii)
      chord <- vmf_profile_and_derivative_xi(omega, xi, chordal, "chordal",
                                        table = value$table)
      coarse <- vmf_profile_and_derivative_xi(omega, xi, radii, grid_size = 17L)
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
        theta <- list(mu = mu, kappa = kappa)
        B <- vmf_fixed_kappa_tangent_basis(mu)
        orientation <- sum(B[, 1L] * c(-mu[2L], mu[1L]))
        fixed <- drop(vmf_fixed_kappa_profile_derivative(omega, radii, theta,
                                                    "geodesic", 4097L))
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

test_that("circular profiles and derivatives saturate at the metric diameter", {
  mu <- unit_circle(.61)
  omega <- unit_circle(1.3)
  for (distance in c("geodesic", "chordal")) {
    diameter <- if (distance == "geodesic") pi else 2
    r <- c(0, diameter, diameter + .2, 2 * diameter, Inf)
    value <- vmf_profile_and_derivative_xi(omega, 3 * mu, r, distance)
    profile <- theoretical_distance_profile_vmf(omega, mu, 3, r, distance)
    expect_identical(profile, c(0, 1, 1, 1, 1))
    expect_identical(value$F, profile)
    expect_identical(value$derivative, matrix(0, 5, 2))
  }
})

test_that("circular FAST quadrature works through the public GOF interface", {
  evaluate <- vmf_profile_and_derivative_xi
  used_grids <- integer()
  local_mocked_bindings(vmf_profile_and_derivative_xi = function(...,
                                                            grid_size = 4097L) {
    used_grids <<- c(used_grids, grid_size)
    evaluate(..., grid_size = grid_size)
  }, .package = "gofmetric")
  angle <- c(-1.3, -.9, -.42, -.14, .2, .38, .64, .75, .91, 1.12)
  x <- cbind(cos(angle), sin(angle))
  for (h0 in c("vmf", "vmf_fixed_kappa")) {
    fixed <- h0 == "vmf_fixed_kappa"
    for (distance in c("chordal", "geodesic")) {
      diameter <- if (distance == "chordal") 2 else pi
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
        used_grids <- integer()
        fit <- do.call(gof_test, args)
        expect_identical(.Random.seed, rng)
        expect_identical(fit$bootstrap$used, "fast")
        expect_identical(fit$diagnostics$derivative_method, "quadrature")
        expect_identical(unique(used_grids), controls$derivative_grid_size)
        expect_named(fit$inference, stats)
        for (stat in stats) {
          expect_true(all(is.finite(fit$bootstrap$statistics[[stat]])))
          expect_identical(dim(fit$observed[[stat]]$theoretical_profile),
                           c(nrow(x), nrow(x)))
        }
        args$keep <- list(observed_profiles = FALSE)
        plain <- do.call(gof_test, args)
        expect_identical(plain$inference, fit$inference)
        expect_identical(plain$bootstrap, fit$bootstrap)
      }
      args$statistics <- "ks"
      args$control <- NULL
      args$keep <- list(observed_profiles = TRUE)
      radii <- c(0, .4, diameter, diameter + .1, 2 * diameter, Inf)
      args$ks_grid <- list(omega_grid = x[c(1, 3), , drop = FALSE],
                           t_grid = radii)
      used_grids <- integer()
      fit <- do.call(gof_test, args)
      expect_identical(fit$diagnostics$fast_multiplier_backend_effective, "r")
      expect_identical(fit$diagnostics$derivative_method, "quadrature")
      expect_identical(unique(used_grids), 4097L)
      profile <- fit$observed$ks$theoretical_profile
      expect_true(all(profile[, 1L] == 0))
      expect_true(all(profile[, 3:6] == 1))
      args$statistics <- c("ks", "cvm")
      expect_error(do.call(gof_test, args), "Joint fast-multiplier")
    }
  }
})
