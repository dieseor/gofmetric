test_that("chordal half-widths and dot thresholds clamp to the diameter", {
  expect_equal(s1_chordal_half_width(0), 0)
  expect_equal(s1_chordal_half_width(1), pi / 3)
  expect_equal(s1_chordal_half_width(2), pi)
  expect_equal(s1_chordal_half_width(c(-1, 3)), c(0, pi))
  expect_equal(sphere_distance_to_dot_threshold(c(0, sqrt(2), 2, 3)),
               c(1, 0, -1, -1))
  expect_equal(sphere_distance_to_dot_threshold(c(0, pi / 3, pi), "geodesic"),
               c(1, .5, -1))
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
  # Angles of points, wrapped into [0, 2 pi)
  expect_equal(circle_angle_from_point(c(0, -2)), 3 * pi / 2)
  expect_equal(wrap_angle_2pi(c(-pi / 2, 2 * pi, 5 * pi)), c(3 * pi / 2, 0, pi))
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

test_that("rectangular Euclidean distances preserve ties and exact translations", {
  distance <- cpp_euclidean_distance_matrix
  x <- rbind(c(0, 0), c(3, 4), c(3, -4), c(0, 0))
  centers <- rbind(c(0, 0), c(3, 0))
  expected <- rbind(c(0, 3), c(5, 4), c(5, 4), c(0, 3))
  shift <- c(2^40, -2^38)
  expect_identical(distance(x, centers), expected)
  expect_identical(distance(sweep(x, 2, shift, "+"),
                            sweep(centers, 2, shift, "+")), expected)
  for (rows in list(1L, 1:4)) for (cols in list(1L, 1:2)) {
    expect_identical(
      distance(x[rows, , drop = FALSE], centers[cols, , drop = FALSE]),
      expected[rows, cols, drop = FALSE])
  }
  set.seed(23)
  z <- matrix(rnorm(70), 5, 14)
  expect_equal(distance(z, z), unname(as.matrix(stats::dist(z))),
               tolerance = 1e-14)
  expect_identical(diag(distance(z, z)), numeric(5))
  line <- matrix(as.double(-2:2), ncol = 1)
  grid <- matrix(as.double(1:35), ncol = 1)
  expect_identical(
    distance(line, grid), abs(outer(line[, 1], grid[, 1], "-")))
})

test_that("Euclidean norms survive overflow and underflow in intermediate squares", {
  distance <- cpp_euclidean_distance_matrix
  for (u in c(1e307, 1e-160, 1e-310)) {
    actual <- distance(matrix(c(3 * u, 4 * u), 1), matrix(0, 1, 2))
    expect_equal(as.numeric(actual) / u, 5, tolerance = 1e-13)
  }
  smallest <- .Machine$double.xmin * .Machine$double.eps
  expect_identical(
    as.numeric(distance(matrix(smallest, 1, 16), matrix(0, 1, 16))),
    4 * smallest)
  expect_identical(as.numeric(distance(matrix(1e308), matrix(-1e308))), Inf)
})

test_that("normal and simplex adapters use direct distances to arbitrary centers", {
  x <- rbind(c(0, 0), c(3, 4), c(3, -4)) + 2^40
  center <- matrix(c(0, 0) + 2^40, 1)
  for (spec in list(make_mvnormal_spec(), make_restricted_spiked_normal_spec(),
                    make_normal_sigma_Id_spec())) {
    expect_identical(spec$distance_matrix(x, center), matrix(c(0, 5, 5), 3))
    # A single center may also be a plain vector
    expect_identical(spec$distance_matrix(x, center[1L, ]),
                     matrix(c(0, 5, 5), 3))
  }
  # Closing the last composition twice can round its ilr coordinates
  # differently.
  z <- rbind(
    c(.2, .3, .5), c(.1, .7, .2),
    c(0x1.155ff849b7f21p-1, 0x1.5336bd466bcfbp-2, 0x1.0412a44c48985p-3))
  external <- matrix(c(.4, .5, .1), 1)
  # The Euclidean norm of a centered log-ratio difference is the Aitchison
  # distance.
  ratios <- log(sweep(z, 2, external[1, ], "/"))
  reference <- sqrt(rowSums((ratios - rowMeans(ratios))^2))
  for (spec in list(make_logistic_gaussian_spec(),
                    make_logistic_gaussian_ar1_spec())) {
    expect_equal(as.numeric(spec$distance_matrix(z, external)), reference,
                 tolerance = 1e-14)
    D <- spec$distance_matrix(z, build_sample_omega_grid(spec, z))
    expect_identical(diag(D), numeric(nrow(z)))
    expect_identical(D, t(D))
  }
})

test_that("spherical observations use a common radius", {
  x <- rbind(
    c(1, 0, 0),
    c(0, 1, 0),
    c(0, 0, 1)
  )
  times <- c(0.25, 0.5, 0.75)
  cases <- list(
    vmf = make_vmf_spec("geodesic"),
    vmf_fixed_kappa = make_vmf_fixed_kappa_spec(2, "geodesic"),
    cardioid = make_cardioid_spec(2L, "geodesic"),
    small_circle = make_small_circle_spec("geodesic"),
    uniform_beta_mixture = make_uniform_beta_mixture_spec("geodesic"),
    spherical_time_mixture = make_spherical_time_mixture_spec()
  )
  for (family in names(cases)) {
    spec <- cases[[family]]
    as_model_data <- if (family == "spherical_time_mixture") {
      function(x) cbind(x, times)
    } else {
      identity
    }
    unit <- spec$normalize_data(as_model_data(x), list())
    expect_identical(spec$normalize_data(as_model_data(2 * x), list()), unit)
    expect_identical(
      spec$normalize_data(as_model_data(x * c(1, 1 + 1e-10, 1)), list()),
      unit
    )
  }
  # All spherical families share this check of the radii
  test <- function(data) gof_test(data, "vmf", B = 1L)
  expect_error(test(x * c(1, 1 + 1e-7, 1)), "common sphere")
  expect_error(test(x * c(1, 2, 1)), "common sphere")
  expect_error(test(x * c(1, 0, 1)), "positive norm")
  expect_error(test(x * c(1, 1e200, 1)), "positive norm")
  expect_error(cases$spherical_time_mixture$normalize_data(
    list(x = x, s = c(0.1, 1, 0.9))),
               "one finite value")
  expect_equal(jp_normalize_unit_matrix(c(3, 4), min_ncol = 2L),
               rbind(c(.6, .8)))
  expect_error(jp_normalize_unit_matrix(rbind(c(3, 4), c(0, 1)), min_ncol = 2L,
                                        common_radius = TRUE), "common sphere")
})

test_that("HvMF observations must lie on a common hyperboloid", {
  # Distant points do not relax the scale check of other points
  far <- c(sqrt(1 + 1e12), 1e6, 0)
  x <- rbind(c(1, 0, 0), far)
  expect_identical(normalize_hvmf_hq_data(x, common_scale = TRUE), x)
  expect_error(normalize_hvmf_hq_data(rbind(x, c(1.002, 0, 0)),
                                      common_scale = TRUE), "common hyperboloid")
  uv <- cbind(c(-.3, -.1, .2, .27), c(-.15, .22, .11, .08))
  x <- cbind(sqrt(1 + rowSums(uv^2)), uv)
  x[1L, 1L] <- x[1L, 1L] + 1e-8
  expect_error(gof_test(x, "hvmf", theta = list(mu = c(1, 0, 0), kappa = 3),
                        B = 2L, seed = 41L),
               "common hyperboloid")
})
