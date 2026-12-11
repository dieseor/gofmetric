test_that("Euclidean distance gives the 3-4-5 triangle length", {
  expect_equal(
    as.numeric(make_mvnormal_spec()$distance_matrix(matrix(c(0, 0), 1L), c(3, 4))), 5)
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

test_that("KS admits only geometrically compatible observations", {
  uv <- rbind(c(.2, .15), c(-.2, .25), c(.35, -.15), c(-.1, -.2))
  hyperboloid <- cbind(sqrt(1 + rowSums(uv^2)), uv)
  simplex <- rbind(c(.125, .375, .5), c(.25, .625, .125),
                   c(.5, .25, .25), c(.375, .125, .5))
  tests <- list(
    hvmf = list(x = hyperboloid,
                bad = rbind(-hyperboloid[1, ], hyperboloid[-1, ]),
                theta = list(
                  mu = c(1, 0, 0),
                  kappa = 3
                ), error = "x[1] > 0"),
    logistic_gaussian = list(
      x = simplex, bad = rbind(c(0, .5, .5), simplex[-1, ]),
      theta = list(mu_ilr = c(0, 0), Sigma_ilr = diag(2)),
      error = "interior of the simplex"),
    logistic_gaussian_ar1 = list(x = simplex,
                                 bad = rbind(c(0, .5, .5), simplex[-1, ]),
                                 theta = list(mu_ilr = c(0, 0), rho = .2),
                                 error = "interior of the simplex")
  )
  for (family in names(tests)) {
    case <- tests[[family]]
    x <- case$x
    ks <- function(data) {
      gof_test(data, family, theta = case$theta, statistics = "ks",
               B = 2L, seed = 41L, keep = list(observed_profiles = TRUE))
    }
    unit <- ks(x)
    fields <- c("observed", "inference", "bootstrap")
    expect_equal(ks(2 * x)[fields], unit[fields], tolerance = 1e-12)
    expect_error(ks(x * c(2, 1, 1, 1)), "common")
    expect_error(ks(case$bad), case$error, fixed = TRUE)
  }
  expect_error(ks(list(c(.5, .5), c(.25, .25, .5))), "same dimension")
  expect_error(ks(rbind(x, rep(.Machine$double.xmax, ncol(x)))),
               "finite sums")
  expect_error(gof_test(uv + Inf, "mvnormal",
                        theta = list(mu = c(0, 0), Sigma = diag(2)),
                        B = 2L, seed = 1L, statistics = "ks"), "finite")
})
