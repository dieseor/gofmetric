test_that("multiplier draws retain their sequence and only unseeded draws advance the RNG", {
  spec <- resolve_multiplier_spec()
  set.seed(41L)
  expected <- matrix(rexp(12), nrow = 3L, byrow = TRUE)
  after_draws <- .Random.seed

  set.seed(82L)
  before <- .Random.seed
  expect_identical(generate_multiplier_matrix(3L, 4L, spec, seed = 41L), expected)
  expect_identical(.Random.seed, before)
  expect_identical(generate_multiplier_matrix(3L, 4L, spec, seed = 41L), expected)

  set.seed(41L)
  expect_identical(generate_multiplier_matrix(3L, 4L, spec), expected)
  expect_identical(.Random.seed, after_draws)
})

test_that("seeded contrasts restore the RNG even when a multiplier generator fails", {
  x <- c(-1.4, -0.8, -0.4, -0.1, 0.2, 0.5, 0.9, 1.3)
  spec <- list(generator = function(n) rexp(n - 1L), mean = 1, sd = 1)
  run <- function(...) gof_test(x, "normal", B = 4L, seed = 41L, ...)

  set.seed(82L)
  before <- .Random.seed
  expect_error(run(multipliers = spec), "incompatible length")
  expect_identical(.Random.seed, before)

  tryCatch({
    rm(".Random.seed", envir = .GlobalEnv)
    run(distance_profile_backend = "cpp")
    expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
    expect_error(run(multipliers = spec), "incompatible length")
    expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
    expect_error(generate_multiplier_matrix(3L, 4L, spec, seed = 41L), "incompatible length")
    expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
    generate_multiplier_matrix(3L, 4L, resolve_multiplier_spec())
    expect_true(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
  }, finally = assign(".Random.seed", before, envir = .GlobalEnv))
})

test_that("the auxiliary seed is local and the bootstrap seed retains the legacy stream", {
  x <- c(-1.4, -0.8, -0.4, -0.1, 0.2, 0.5, 0.9, 1.3)
  run <- function(seed = NULL, derivative_seed = NULL) {
    gof_test(x, "normal", B = 6L, seed = seed,
             control = list(derivative_method = "score_mc", derivative_mc_size = 80L,
                            derivative_mc_seed = derivative_seed))
  }

  set.seed(41L)
  legacy <- run()
  set.seed(82L)
  before <- .Random.seed
  seeded <- run(seed = 41L)
  expect_identical(.Random.seed, before)
  expect_identical(seeded$observed, legacy$observed)
  expect_identical(seeded$bootstrap$statistics, legacy$bootstrap$statistics)
  expect_identical(seeded$inference, legacy$inference)

  rexp(6L * length(x))
  after_weights <- .Random.seed
  set.seed(82L)
  partly_seeded <- run(derivative_seed = 73L)
  expect_identical(.Random.seed, after_weights)
  both_seeded <- run(seed = 82L, derivative_seed = 73L)
  expect_identical(both_seeded$bootstrap$statistics, partly_seeded$bootstrap$statistics)
  expect_identical(both_seeded$inference, partly_seeded$inference)
})

test_that("the vMF grid diagnostic uses a local seed or the current stream", {
  run <- function(...) validate_vmf_s2_grid_profile(
    n_checks = 4L, kappa_values = 2, n_u = 257L, ...
  )
  set.seed(1L)
  unseeded <- run(seed = NULL)
  after_draws <- .Random.seed
  set.seed(1L)
  before <- .Random.seed
  expect_identical(run(), unseeded)
  expect_identical(.Random.seed, before)
  expect_identical(run(seed = NULL), unseeded)
  expect_identical(.Random.seed, after_draws)
})

test_that("the two bootstrap methods agree across worker counts", {
  x <- c(-1.4, -0.8, -0.4, -0.1, 0.2, 0.5, 0.9, 1.3)
  run <- function(method, n_cores) {
    control <- list(bootstrap_chunk_size = 2L)
    if (method == "fast") control$derivative_mc_size <- 80L
    gof_test(x, "normal", bootstrap = method, B = 6L, seed = 41L, n_cores = n_cores,
             control = control)
  }
  # On Windows the reestimated route does not use the PSOCK block worker yet.
  methods <- if (.Platform$OS.type == "windows") "fast" else c("fast", "reestimated")
  for (method in methods) {
    set.seed(82L)
    before <- .Random.seed
    serial <- run(method, 1L)
    parallel <- run(method, 2L)
    expect_identical(.Random.seed, before)
    expect_equal(parallel$bootstrap$statistics, serial$bootstrap$statistics, tolerance = 1e-14)
    expect_identical(parallel$inference, serial$inference)
  }
})
