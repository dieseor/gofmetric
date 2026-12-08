test_that("rectangular Euclidean distances preserve ties and exact translations", {
  x <- rbind(c(0, 0), c(3, 4), c(3, -4), c(0, 0))
  centers <- rbind(c(0, 0), c(3, 0))
  expected <- rbind(c(0, 3), c(5, 4), c(5, 4), c(0, 3))
  shift <- c(2^40, -2^38)
  for (distance in list(euclidean_distance_matrix_r,
                        cpp_euclidean_distance_matrix)) {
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
    expect_error(
      distance(x, matrix(1, 1, 3)), "incompatible ambient dimensions")
  }
})

test_that("Euclidean norms survive overflow and underflow in intermediate squares", {
  for (distance in list(euclidean_distance_matrix_r,
                        cpp_euclidean_distance_matrix)) {
    for (u in c(1e307, 1e-160, 1e-310)) {
      actual <- distance(matrix(c(3 * u, 4 * u), 1), matrix(0, 1, 2))
      expect_equal(as.numeric(actual) / u, 5, tolerance = 1e-13)
    }
    smallest <- .Machine$double.xmin * .Machine$double.eps
    expect_identical(
      as.numeric(distance(matrix(smallest, 1, 16), matrix(0, 1, 16))),
      4 * smallest)
    expect_identical(as.numeric(distance(matrix(1e308), matrix(-1e308))), Inf)
  }
})

test_that("normal and simplex adapters use direct distances to arbitrary centers", {
  x <- rbind(c(0, 0), c(3, 4), c(3, -4)) + 2^40
  center <- matrix(c(0, 0) + 2^40, 1)
  for (spec in list(make_mvnormal_spec(), make_restricted_spiked_normal_spec(),
                    make_normal_sigma_Id_spec())) {
    expect_identical(spec$distance_matrix(x, center), matrix(c(0, 5, 5), 3))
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
    D <- derive_sample_ks_grid_components(z, spec)$distance_matrix
    expect_identical(diag(D), numeric(nrow(z)))
    expect_identical(D, t(D))
  }
})
