test_that("research retains scalar and matrix integration for rotational profiles", {
  mu <- c(0, 0, 1)
  x <- rbind(mu, c(1, 0, 0), c(0, 1, 0))
  radii <- c(.2, .8, 1.6)
  sc <- make_small_circle_spec("geodesic")
  ub <- make_uniform_beta_mixture_spec("geodesic")
  models <- list(
    list(spec = sc, theta = list(mu = mu, kappa = 12, nu = .4),
         control = list(small_circle_profile_method = "integral", small_circle_quad_n = 80L),
         expected = function(t) {
           1 - small_circle_axis_cdf(cos(t), kappa = 12, nu = .4)
         }),
    list(spec = ub, theta = list(mu = mu, weight_uniform = .25, alpha = 8, beta = 2),
         control = list(uniform_beta_mixture_profile_method = "integral",
                        uniform_beta_mixture_quad_n = 100L),
         expected = function(t) {
           y <- (1 + cos(t)) / 2
           .25 * (1 - y) + .75 * pbeta(y, 8, 2, lower.tail = FALSE)
         })
  )
  for (model in models) {
    spec <- model$spec
    theta <- model$theta
    control <- model$control
    fixed <- spec$profile_matrix_eval(x, radii, theta, control)
    distances <- spec$distance_matrix(x, x, control)
    sample <- spec$sample_profile_matrix_eval(x, distances, theta, control)
    expect_equal(fixed[1L, ], model$expected(radii), tolerance = 1e-13)
    expect_equal(fixed[2L, ], spec$profile_eval(x[2L, ], radii, theta, control),
                 tolerance = 1e-13)
    expect_true(all(is.finite(sample)))
    expect_equal(sample[2L, ], spec$profile_eval(x[2L, ], distances[2L, ], theta, control),
                 tolerance = 1e-13)
  }
})
