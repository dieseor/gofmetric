test_that("the C++ backend rejects loading outside the installed namespace", {
  package_state <- get(".distance_profile_cpp_state", asNamespace("gofmetric"))
  original_state <- as.list(package_state, all.names = TRUE)
  original_environment <- environment(ensure_distance_profile_cpp_loaded)

  standalone_environment <- new.env(parent = baseenv())
  standalone_state <- new.env(parent = emptyenv())
  standalone_state$loaded <- FALSE
  standalone_state$exports <- new.env(parent = emptyenv())
  standalone_environment$.distance_profile_cpp_state <- standalone_state
  standalone <- ensure_distance_profile_cpp_loaded
  environment(standalone) <- standalone_environment
  standalone_environment$ensure_distance_profile_cpp_loaded <- standalone

  expect_false(isNamespace(topenv(environment(standalone))))
  expect_error(
    standalone(),
    "The C++ distance-profile backend requires the installed gofmetric package namespace.",
    fixed = TRUE
  )
  expect_false(standalone_state$loaded)
  expect_identical(as.list(package_state, all.names = TRUE), original_state)
  expect_identical(environment(ensure_distance_profile_cpp_loaded), original_environment)
})

test_that("distance-profile backend selection normalizes and validates inputs", {
  expect_identical(normalize_distance_profile_backend(), "r")
  expect_identical(normalize_distance_profile_backend("CPP"), "cpp")
  expect_identical(normalize_distance_profile_backend(c("CPP", "R")), "cpp")
  expect_identical(distance_profile_backend_from_control(), "r")
  expect_identical(distance_profile_backend_from_control(
    list(distance_profile_backend = "CPP")), "cpp")
  for (backend in list("gpu", NA_character_, character())) {
    expect_error(normalize_distance_profile_backend(backend),
                 "`distance_profile_backend` must be either", fixed = TRUE)
  }
})

test_that("C++ distance-profile support is restricted to retained specs", {
  for (name in c("normal", "sunspots_joint_time_space_shared",
                 "sunspots_joint_time_space_asymmetric")) {
    expect_true(distance_profile_cpp_supports_spec(name))
    expect_identical(assert_distance_profile_cpp_spec_available(name), TRUE)
  }
  for (name in list("mvnormal_euclidean", "normal_extra", "sunspots_joint_time_space",
                   NA_character_, character(), c("normal", "mvnormal"))) {
    expect_false(distance_profile_cpp_supports_spec(name))
  }
  expect_error(assert_distance_profile_cpp_spec_available("mvnormal_euclidean"),
               "not retained for model 'mvnormal_euclidean'", fixed = TRUE)
  expect_error(gof_test(matrix(c(-1, 0, 1), ncol = 1), "mvnormal", B = 1L,
                        distance_profile_backend = "cpp"),
               "not retained for model 'mvnormal_euclidean'", fixed = TRUE)
})
