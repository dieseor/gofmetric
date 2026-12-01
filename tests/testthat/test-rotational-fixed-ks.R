test_that("rotational fixed KS uses the existing row-wise profile fallback", {
  set.seed(9026L)
  mu <- c(0, 0, 1)
  centers <- rbind(mu, c(1, 0, 0), -mu)
  radii <- c(0, .1, .7, pi - .001, pi)
  grid <- list(omega_grid = centers, t_grid = radii)
  cases <- list(
    small_circle = list(
      data = r_sph_small_circle(10L, mu, 12, .4),
      theta = list(mu = mu, kappa = 12, nu = .4),
      spec = make_small_circle_spec("geodesic"),
      control = list(small_circle_L_max = 80L)
    ),
    uniform_beta_mixture = list(
      data = r_sph_uniform_beta_mixture(10L, mu, .25, .10, .15),
      theta = list(mu = mu, weight_uniform = .25, alpha = .10, beta = .15),
      spec = make_uniform_beta_mixture_spec("geodesic"),
      control = list(uniform_beta_mixture_quad_n = 100L)
    )
  )
  for (model in names(cases)) {
    case <- cases[[model]]
    expect_null(case$spec$profile_matrix_eval)
    fit <- gof_test(case$data, model, theta = case$theta, statistics = "ks",
                    ks_grid = grid, distance_type = "geodesic", control = if (model == "small_circle") list(profile_l_max = 80L) else list(profile_quad_n = 100L),
                    B = 3L, seed = 82L, keep = list(observed_profiles = TRUE))
    result <- fit$observed$ks$theoretical_profile
    manual <- t(vapply(seq_len(nrow(centers)), function(i) {
      case$spec$profile_eval(centers[i, ], radii, case$theta, case$control)
    }, numeric(length(radii))))
    expect_identical(result, manual)
    expect_true(is.finite(fit$inference$ks$observed))
    expect_length(fit$bootstrap$statistics$ks, 3L)
  }

  y <- (cos(radii) + 1) / 2
  axial <- .25 * (1 - y) + .75 * pbeta(y, .10, .15, lower.tail = FALSE)
  expect_equal(result[1L, ], axial, tolerance = 1e-14)
})

test_that("removed rotational profile controls are rejected", {
  keys <- c("profile_method", "validate_against_integral", "validation_tol")
  for (family in c("small_circle", "uniform_beta_mixture")) {
    for (key in paste(family, keys, sep = "_")) {
      expect_error(gof_test(NULL, family, control = setNames(list(NULL), key)),
                   paste0("Unknown name `", key, "`"), fixed = TRUE)
    }
  }
})
