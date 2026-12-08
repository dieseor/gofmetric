test_that("chordal sample profiles reuse only the coefficients of their own fit", {
  spec <- make_uniform_beta_mixture_spec("chordal")
  # Unit rows (common sphere): two poles of mu and two directions whose squares
  # sum exactly to 1.
  x <- rbind(c(0, 0, 1), c(0, 0, -1), c(0.6, 0, 0.8), c(0, 0.8, 0.6))
  radii <- matrix(rep(c(0, 0.4, 1.6, 2.1), each = nrow(x)), nrow = nrow(x))
  control <- list(uniform_beta_mixture_L_max = 12L,
                  uniform_beta_mixture_quad_n = 16L)
  theta <- list(mu = c(0, 0, 1), weight_uniform = 0.2, alpha = 4, beta = 1.8)
  refit <- utils::modifyList(theta, list(weight_uniform = 0.4, alpha = 2))

  scalar_rows <- function(data, distances, fit) {
    normalized <- spec_normalize_data(spec, data, control)
    do.call(rbind, lapply(seq_len(nrow(data)), function(i) {
      omega <- spec_observation_at_normalized(spec, normalized, i, control)
      spec$profile_eval(omega, distances[i, ], fit, control)
    }))
  }
  expected <- scalar_rows(x, radii, theta)
  expected_refit <- scalar_rows(x, radii, refit)
  direct <- scalar_rows(x[1:2, ], radii[1:2, c(2, 4)], theta)

  builds <- 0L
  construct <- uniform_beta_mixture_legendre_coefficients
  local_mocked_bindings(uniform_beta_mixture_legendre_coefficients = function(...) {
    builds <<- builds + 1L
    construct(...)
  }, .package = "gofmetric")

  evaluate <- function(data, distances, fit) {
    compute_theoretical_sample_profile_matrix(spec, data, distances, fit, control)
  }
  expect_identical(evaluate(x[1:2, ], radii[1:2, c(2, 4)], theta), direct)
  expect_identical(builds, 0L)
  expect_identical(evaluate(x, radii, theta), expected)
  expect_identical(builds, 1L)
  expect_identical(evaluate(x, radii, refit), expected_refit)
  expect_identical(builds, 2L)
})
