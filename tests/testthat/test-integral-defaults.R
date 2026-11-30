integral_profile_unit <- function(x) {
  x <- as.numeric(x)
  x / sqrt(sum(x^2))
}

integral_profile_hpoint <- function(chi, angle = 0) {
  c(
    cosh(chi),
    sinh(chi) * cos(angle),
    sinh(chi) * sin(angle)
  )
}

legacy_vmf_direct_profile <- function(
    omega,
    mu,
    kappa,
    t_values,
    distance_type = "geodesic") {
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
      kappa_term <- kappa * sqrt(
        (1 - s^2) * (1 - rho^2)
      )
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

test_that("shared vMF log normalizer agrees with rotasym", {
  for (q in c(2L, 5L)) {
    for (kappa in c(0.5, 2, 10)) {
      expect_equal(
        vmf_log_normalizing_constant_intrinsic(q, kappa),
        rotasym::c_vMF(p = q + 1L, kappa = kappa, log = TRUE),
        tolerance = 2e-12
      )
    }
  }
})

test_that("general vMF direct integral preserves the old S5 values", {
  mu <- integral_profile_unit(c(1, -0.4, 0.7, 0.2, -0.5, 0.9))
  omega <- integral_profile_unit(c(-0.3, 0.8, 0.1, -0.6, 0.4, 1.1))
  radii <- c(0.35, 0.9, 1.4, 2.1)

  for (kappa in c(2, 10)) {
    legacy <- legacy_vmf_direct_profile(
      omega = omega,
      mu = mu,
      kappa = kappa,
      t_values = radii,
      distance_type = "geodesic"
    )
    current <- theoretical_distance_profile_vmf(
      omega = omega,
      mu = mu,
      kappa = kappa,
      t_values = radii,
      distance_type = "geodesic"
    )

    expect_equal(current, legacy, tolerance = 2e-9)
  }
})

test_that("vMF S2 uses the same integral in the free and fixed concentration models", {
  omega <- integral_profile_unit(c(1, 0.2, -0.1))
  mu <- integral_profile_unit(c(1, 0.3, -0.2))
  theta <- list(mu = mu, kappa = 2)
  radii <- c(0.3, 0.8, 1.5)
  reference <- theoretical_distance_profile_vmf(omega, mu, theta$kappa, radii, "geodesic")

  for (spec in list(make_vmf_spec("geodesic"), make_vmf_fixed_kappa_spec(2, "geodesic"))) {
    expect_identical(spec$profile_eval(omega, radii, theta), reference)
    expect_null(spec$profile_matrix_eval)
    expect_null(spec$sample_profile_matrix_eval)
  }

  specialized <- theoretical_distance_profile_vmf_s2_fast(omega, mu, theta$kappa, radii, "geodesic")
  upper_tail <- distance_profile_vmf_s2_integral(omega, mu, theta$kappa, radii, "geodesic")
  expect_equal(specialized, upper_tail, tolerance = 1e-8)
})

test_that("HvMF H2 uses the established integral evaluator", {
  omega <- integral_profile_hpoint(0.5, -0.2)
  theta <- list(mu = integral_profile_hpoint(0.7, 0.1), kappa = 4)
  radii <- c(0.2, 0.7, 1.2)
  spec <- make_hvmf_spec(unknown_param = "both")

  expect_identical(spec$profile_eval(omega, radii, theta),
                   theoretical_distance_profile_hvmf(omega, theta$mu, theta$kappa, radii))
  expect_null(spec$sample_profile_matrix_eval)
})

test_that("vMF and HvMF profile selectors and obsolete mesh keys are rejected", {
  controls <- c("vmf_profile_method", "vmf_profile_n_u", "vmf_profile_l_max",
                "vmf_profile_legendre_tail_tol", "hvmf_profile_method",
                "hvmf_profile_n_y", "hvmf_profile_grid_size")
  for (key in controls) {
    expect_error(gof_test(NULL, "vmf", control = setNames(list(NULL), key)),
                 paste0("Unknown name `", key, "`"), fixed = TRUE)
  }
})
