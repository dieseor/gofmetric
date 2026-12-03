test_that("spherical observations share a radius while fixed centers are directions", {
  x <- rbind(c(1, 0, 0), c(0, 1, 0), c(0, 0, 1))
  times <- c(0.25, 0.5, 0.75)
  cases <- list(
    vmf = make_vmf_spec("geodesic"),
    vmf_fixed_kappa = make_vmf_fixed_kappa_spec(2, "geodesic"),
    cardioid = make_cardioid_spec(2L, "geodesic"),
    small_circle = make_small_circle_spec("geodesic"),
    uniform_beta_mixture = make_uniform_beta_mixture_spec("geodesic"),
    sunspots_joint_time_space = make_sunspots_joint_time_space_spec("shared")
  )
  for (family in names(cases)) {
    spec <- cases[[family]]
    as_model_data <- if (family == "sunspots_joint_time_space") {
      function(x) cbind(x, times)
    } else {
      identity
    }
    unit <- spec_normalize_data(spec, as_model_data(x))
    expect_identical(spec_normalize_data(spec, as_model_data(2 * x)), unit)
    expect_identical(
      spec_normalize_data(spec, as_model_data(x * c(1, 1 + 1e-10, 1))),
      unit
    )
    expect_identical(
      spec$distance_matrix(unit, as_model_data(x * c(1, 2, 4))),
      spec$distance_matrix(unit, as_model_data(x))
    )
    extra <- switch(family, cardioid = list(k = 2L), vmf_fixed_kappa = list(kappa = 2), list())
    test <- function(data) do.call(gof_test, c(list(data = as_model_data(data), h0 = family,
                                                     B = 1L), extra))
    expect_error(test(x * c(1, 1 + 1e-7, 1)), "common sphere")
    expect_error(test(x * c(1, 2, 1)), "common sphere")
    expect_error(test(x * c(1, 0, 1)), "positive norm")
    expect_error(test(x * c(1, 1e200, 1)), "positive norm")
  }
  expect_error(spec_normalize_data(cases$sunspots_joint_time_space, list(x = x, s = c(0.1, 1, 0.9))),
               "one finite value")
})
