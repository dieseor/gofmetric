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
  expect_error(multiplier_bootstrap_mvnormal(matrix(c(-1, 0, 1), ncol = 1),
                                           null = list(type = "composite"), B = 1L,
                        distance_profile_backend = "cpp"),
               "not retained for model 'mvnormal_euclidean'", fixed = TRUE)
})

strip_backend_timings <- function(result) {
  timing_names <- grep("_seconds$", names(result$diagnostics), value = TRUE)
  result$diagnostics[c(
    timing_names,
    "distance_profile_backend_requested",
    "distance_profile_backend_effective"
  )] <- NULL
  result
}

capture_profile_outcome <- function(expr) {
  warnings <- character(0)
  value <- tryCatch(
    withCallingHandlers(
      expr,
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) structure(conditionMessage(e), class = "captured_error")
  )
  list(value = value, warnings = warnings)
}

test_that("the default and explicit R backends do not change C++ loading state", {
  initially_loaded <- distance_profile_cpp_is_loaded()
  omitted <- theoretical_distance_profile_normal(
    omega = c(-1, 0, 1), mu = 0, sigma = 1, t_values = c(0, 0.5, 2)
  )
  explicit <- theoretical_distance_profile_normal(
    omega = c(-1, 0, 1), mu = 0, sigma = 1, t_values = c(0, 0.5, 2),
    backend = "r"
  )
  expect_identical(omitted, explicit)
  expect_identical(distance_profile_cpp_is_loaded(), initially_loaded)

  bootstrap_args <- list(
    data = c(-1, -0.2, 0.4, 1.1),
    null = list(type = "simple", theta = list(mu = 0, sigma = 1)),
    statistics = c("ks", "cvm"),
    ks_grid = list(omega_grid = c(-1, 0, 1), t_grid = c(0, 0.5, 2)),
    B = 2L,
    seed = 400L,
    n_cores = 1L
  )
  omitted_result <- do.call(multiplier_bootstrap_normal, bootstrap_args)
  explicit_result <- do.call(multiplier_bootstrap_normal, c(
    bootstrap_args, list(distance_profile_backend = "r")
  ))
  expect_identical(
    strip_backend_timings(omitted_result),
    strip_backend_timings(explicit_result)
  )
  expect_identical(distance_profile_cpp_is_loaded(), initially_loaded)
})

test_that("1,000 reproducible normal profile cases are bitwise identical", {
  set.seed(2026072201)
  boundary_t <- c(-Inf, -1, 0, .Machine$double.eps, 1, 1e6, Inf)
  boundary_x <- c(-1e6, -10, -1, 0, 1, 10, 1e6)
  boundary_sigma <- c(1e-12, 0.1, 1, 10, 1e6)

  for (case_index in seq_len(1000L)) {
    n_omega <- sample.int(7L, 1L)
    n_t <- sample.int(7L, 1L)
    omega <- if (case_index <= length(boundary_x)) {
      rep(boundary_x[[case_index]], n_omega)
    } else {
      rnorm(n_omega, sd = sample(c(0.1, 1, 100), 1L))
    }
    t_values <- if (case_index <= length(boundary_t)) {
      rep(boundary_t[[case_index]], n_t)
    } else {
      sample(c(runif(n_t, -1, 5), boundary_t), n_t, replace = TRUE)
    }
    mu <- if (case_index %% 137L == 0L) boundary_x[[1L + case_index %% length(boundary_x)]] else rnorm(1L)
    sigma <- boundary_sigma[[1L + case_index %% length(boundary_sigma)]]

    r_value <- theoretical_distance_profile_normal(
      omega, mu, sigma, t_values, backend = "r"
    )
    cpp_value <- theoretical_distance_profile_normal(
      omega, mu, sigma, t_values, backend = "cpp"
    )
    expect_identical(cpp_value, r_value, info = paste("normal case", case_index))
  }
  expect_true(distance_profile_cpp_is_loaded())
})

test_that("normal matrix kernels preserve values, dimensions, and attributes", {
  set.seed(2026072202)
  spec <- make_normal_spec(unknown_param = "both")
  for (case_index in seq_len(50L)) {
    n <- sample(2:35, 1L)
    x <- rnorm(n, mean = runif(1L, -3, 3), sd = exp(runif(1L, -3, 3)))
    theta <- list(mu = rnorm(1L), sigma = exp(runif(1L, -4, 4)))
    distances <- spec$distance_matrix(x, x, list())
    r_value <- with_distance_profile_backend(
      "r",
      compute_theoretical_sample_profile_matrix(spec, x, distances, theta, list())
    )
    cpp_value <- with_distance_profile_backend(
      "cpp",
      compute_theoretical_sample_profile_matrix(spec, x, distances, theta, list())
    )
    expect_identical(cpp_value, r_value, info = paste("normal matrix case", case_index))
  }
})

test_that("weighted empirical profiles preserve ties bitwise", {
  set.seed(2026072208)
  for (case_index in seq_len(25L)) {
    n <- sample(3:40, 1L)
    distance_matrix <- matrix(
      sample(c(0, 0.25, 0.5, 1, 2), n * n, replace = TRUE),
      nrow = n,
      ncol = n
    )
    order_matrix <- t(vapply(seq_len(n), function(i) {
      as.integer(order(distance_matrix[i, ]))
    }, integer(n)))
    rank_matrix <- t(vapply(seq_len(n), function(i) {
      as.integer(rank(distance_matrix[i, ], ties.method = "max"))
    }, integer(n)))
    row_index_matrix <- matrix(rep.int(seq_len(n), n), nrow = n, ncol = n)
    rank_linear_index <- row_index_matrix + (rank_matrix - 1L) * n
    weights <- rexp(n)
    weights <- weights / mean(weights)

    r_value <- with_distance_profile_backend(
      "r",
      compute_weighted_sample_profile_matrix(
        order_matrix = order_matrix,
        rank_linear_index = rank_linear_index,
        normalized_weights = weights
      )
    )
    cpp_value <- with_distance_profile_backend(
      "cpp",
      compute_weighted_sample_profile_matrix(
        order_matrix = order_matrix,
        rank_linear_index = rank_linear_index,
        normalized_weights = weights
      )
    )
    expect_identical(cpp_value, r_value, info = paste("tie case", case_index))
  }
})

test_that("normal complete tests are bitwise identical for simple and composite nulls", {
  set.seed(2026072204)
  x <- rnorm(32L, mean = 0.7, sd = 1.4)
  ks_grid <- list(
    omega_grid = seq(-3, 4, length.out = 9L),
    t_grid = seq(0, 5, length.out = 11L)
  )
  common <- list(
    data = x,
    statistics = c("ks", "cvm"),
    ks_grid = ks_grid,
    B = 12L,
    seed = 401L,
    n_cores = 1L,
    keep = list(
      observed_process = TRUE,
      bootstrap_statistics = TRUE,
      bootstrap_thetas = TRUE
    )
  )

  for (null in list(
    list(type = "simple", theta = list(mu = 0.7, sigma = 1.4)),
    list(type = "composite")
  )) {
    unknown <- if (identical(null$type, "simple")) NULL else "both"
    r_result <- do.call(multiplier_bootstrap_normal, c(
      common,
      list(null = null, unknown_param = unknown, distance_profile_backend = "r")
    ))
    cpp_result <- do.call(multiplier_bootstrap_normal, c(
      common,
      list(null = null, unknown_param = unknown, distance_profile_backend = "cpp")
    ))
    expect_identical(strip_backend_timings(cpp_result), strip_backend_timings(r_result))
    expect_identical(cpp_result$diagnostics$distance_profile_backend_requested, "cpp")
    expect_identical(cpp_result$diagnostics$distance_profile_backend_effective, "cpp")
  }
})

test_that("parallel and sequential C++ execution preserve exact results", {
  skip_on_os("windows")
  set.seed(2026072206)
  x <- rnorm(28L, mean = -0.2, sd = 0.8)
  common <- list(
    data = x,
    null = list(type = "composite"),
    statistics = c("ks", "cvm"),
    ks_grid = list(
      omega_grid = seq(-2, 2, length.out = 7L),
      t_grid = seq(0, 3, length.out = 8L)
    ),
    B = 8L,
    seed = 403L,
    unknown_param = "both",
    keep = list(observed_process = TRUE, bootstrap_statistics = TRUE, bootstrap_thetas = TRUE)
  )
  r_parallel <- do.call(multiplier_bootstrap_normal, c(
    common, list(n_cores = 2L, distance_profile_backend = "r")
  ))
  cpp_parallel <- do.call(multiplier_bootstrap_normal, c(
    common, list(n_cores = 2L, distance_profile_backend = "cpp")
  ))
  cpp_sequential <- do.call(multiplier_bootstrap_normal, c(
    common, list(n_cores = 1L, distance_profile_backend = "cpp")
  ))
  r_parallel$diagnostics$n_cores <- 1L
  cpp_parallel$diagnostics$n_cores <- 1L
  expect_identical(strip_backend_timings(cpp_parallel), strip_backend_timings(r_parallel))
  expect_identical(strip_backend_timings(cpp_parallel), strip_backend_timings(cpp_sequential))
})

test_that("nested profile calls force inputs before switching and restore on error", {
  axis <- c(0, 0, 1)
  contexts <- character()
  record <- function(value) {
    contexts <<- c(contexts, distance_profile_backend_current())
    value
  }
  previous <- distance_profile_backend_current()
  with_distance_profile_backend("cpp", {
    profile <- function(t, backend = c("r", "cpp")) {
      call_profile_backend(function(t) distance_profile_backend_current(), match.call(), parent.frame(), backend, missing(backend),
                           r_only = "test profile")
    }
    probe <- function() record(0.7)
    # Supplied expressions run in the caller's backend.
    expect_identical(profile(probe(), backend = "r"), "r")
    expect_identical(contexts, "cpp")
    expect_error(profile(stop("forced"), backend = "r"), "forced")
    expect_identical(distance_profile_backend_current(), "cpp")
    expect_error(distance_profile_small_circle(axis, 0, axis, 2, .3, backend = "cpp"),
                 "not retained for 'distance_profile_small_circle'")
    expect_error(distance_profile_small_circle(axis, 0.7, axis, -1, .3, backend = "r"),
                 "finite scalar")
    expect_identical(distance_profile_backend_current(), "cpp")
  })
  expect_identical(distance_profile_backend_current(), previous)
})

test_that("static profile interfaces preserve defaults and quoted calls", {
  ns <- asNamespace("gofmetric")
  profiles <- Filter(function(name) {
    fun <- ns[[name]]
    is.function(fun) && "call_profile_backend" %in% all.names(body(fun))
  }, ls(ns))
  expect_true(all(c("distance_profile_small_circle", "distance_profile_small_circle_cvm_grid",
                    "distance_profile_uniform_beta_mixture",
                    "distance_profile_uniform_beta_mixture_cvm_grid") %in% profiles))
  # These wrappers kept `backend` in its earlier position when `get_coefficients` was appended.
  with_coefficients <- c("distance_profile_small_circle", "distance_profile_uniform_beta_mixture")
  expect_true(all(with_coefficients %in% profiles))
  for (name in profiles) {
    impl <- as.list(formals(ns[[paste0(".", name, "_impl")]]))
    expected <- c(impl, alist(backend = c("r", "cpp")))
    if (name %in% with_coefficients) {
      n <- length(impl)
      expect_identical(impl[n], list(get_coefficients = NULL))
      expected <- c(impl[-n], alist(backend = c("r", "cpp")), impl[n])
    }
    expect_identical(as.list(formals(ns[[name]])), expected)
  }
  expect_identical(theoretical_distance_profile_normal(0, 0, 1, quote(0.4 + 0.6)),
                   theoretical_distance_profile_normal(0, 0, 1, 1))
})
