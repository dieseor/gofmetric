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


test_that("general vMF direct integral matches reference values on S5", {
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
