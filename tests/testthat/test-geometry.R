test_that("Euclidean distance gives the 3-4-5 triangle length", {
  expect_equal(as.numeric(make_mvnormal_spec()$distance_matrix(c(0, 0), c(3, 4))), 5)
})

test_that("hyperbolic distance rejects invalid vector dimensions", {
  for (inputs in list(list(c(1, 0), c(1, 0, 0)),
                      list(c(1, 0, 0), c(1, 0, 0, 0)),
                      list(c(1, 0), c(1, 0, 0, 0)))) {
    expect_error(
      hyperbolic_geodesic_distance_h2(inputs[[1L]], inputs[[2L]]),
      "`x` and `y` must both have length 3.", fixed = TRUE
    )
  }
})

test_that("chordal half-width covers boundaries and clamps to the diameter", {
  expect_equal(s1_chordal_half_width(0), 0)
  expect_equal(s1_chordal_half_width(1), pi / 3)
  expect_equal(s1_chordal_half_width(2), pi)
  expect_equal(s1_chordal_half_width(c(-1, 3)), c(0, pi))
})

test_that("chordal events cover empty, full and intermediate circle arcs", {
  expect_identical(
    s1_event_segments_chordal(c(1, 0), 0),
    matrix(numeric(0), ncol = 2, dimnames = list(NULL, c("start", "end")))
  )
  expect_equal(
    s1_event_segments_chordal(c(1, 0), 2),
    matrix(c(0, 2 * pi), ncol = 2, dimnames = list(NULL, c("start", "end")))
  )
  # Chord length 1 gives half-width pi/3 about angle pi/2.
  expect_equal(
    s1_event_segments_chordal(c(0, 1), 1),
    matrix(c(pi / 6, 5 * pi / 6), ncol = 2,
           dimnames = list(NULL, c("start", "end")))
  )
  # The same arc about angle 0 crosses the angular origin.
  expect_equal(
    s1_event_segments_chordal(c(1, 0), 1),
    rbind(c(0, pi / 3), c(5 * pi / 3, 2 * pi))
  )
})

test_that("fixed KS admits only geometrically compatible observations and centers", {
  uv <- rbind(c(.2, .15), c(-.2, .25), c(.35, -.15), c(-.1, -.2))
  hyperboloid <- cbind(sqrt(1 + rowSums(uv^2)), uv)
  simplex <- rbind(c(.125, .375, .5), c(.25, .625, .125),
                   c(.5, .25, .25), c(.375, .125, .5))
  tests <- list(
    hvmf = list(x = hyperboloid, bad = rbind(-hyperboloid[1, ], hyperboloid[-1, ]),
                theta = list(mu = c(1, 0, 0), kappa = 3), error = "x[1] > 0"),
    logistic_gaussian = list(x = simplex, bad = rbind(c(0, .5, .5), simplex[-1, ]),
                            theta = list(mu_ilr = c(0, 0), Sigma_ilr = diag(2)),
                            error = "interior of the simplex"),
    logistic_gaussian_ar1 = list(x = simplex, bad = rbind(c(0, .5, .5), simplex[-1, ]),
                                theta = list(mu_ilr = c(0, 0), rho = .2),
                                error = "interior of the simplex")
  )
  for (family in names(tests)) {
    case <- tests[[family]]
    x <- case$x
    centers <- x[1:2, , drop = FALSE]
    ks <- function(data, omega) {
      gof_test(data, family, theta = case$theta, statistics = "ks",
               ks_grid = list(omega_grid = omega, t_grid = c(.15, .55, 1.25)),
               B = 2L, seed = 41L, keep = list(observed_profiles = TRUE))
    }
    unit <- ks(x, centers)
    fields <- c("observed", "inference", "bootstrap")
    expect_equal(ks(2 * x, centers)[fields], unit[fields], tolerance = 1e-12)
    expect_equal(ks(2 * x, 2 * centers)[fields], unit[fields], tolerance = 1e-12)
    expect_error(ks(2 * x, centers * c(1, 2)), "observation scale")
    expect_error(ks(2 * x, 4 * centers), "observation scale")
    expect_error(ks(x * c(2, 1, 1, 1), centers), "common")
    expect_error(ks(case$bad, centers), case$error, fixed = TRUE)
    expect_error(ks(x, case$bad[1:2, ]), case$error, fixed = TRUE)
  }
  near_unit <- centers * c(1 - 7.5e-9, 1 + 7.5e-9)
  expect_equal(ks(2 * x, near_unit)[fields], unit[fields], tolerance = 1e-12)
  expect_error(ks(list(c(.5, .5), c(.25, .25, .5)), centers), "same dimension")
  expect_error(gof_test(hyperboloid, "hvmf", B = 1L, statistics = "ks",
                        ks_grid = list(omega_grid = rbind(c(1, 2, 0)), t_grid = 1)),
               "negative squared Minkowski norm")
  euclidean <- function(data, centers) {
    gof_test(data, "mvnormal", theta = list(mu = c(0, 0), Sigma = diag(2)),
             B = 2L, seed = 1L, statistics = "ks",
             ks_grid = list(omega_grid = centers, t_grid = c(.4, 1)))
  }
  expect_length(euclidean(uv, uv * c(1, 3, 5, 7))$bootstrap$statistics$ks, 2L)
  expect_error(euclidean(uv, cbind(uv, 1)), "incompatible ambient dimensions")
  expect_error(euclidean(uv, uv * Inf), "finite numeric coordinates")
  expect_error(euclidean(uv + Inf, uv), "finite")
})
