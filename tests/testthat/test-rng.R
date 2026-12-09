test_that("multiplier draws retain their sequence and only unseeded draws advance the RNG", {
  spec <- resolve_multiplier_spec()
  set.seed(41L)
  expected <- matrix(rexp(12), nrow = 3L, byrow = TRUE)
  after_draws <- .Random.seed

  set.seed(82L)
  before <- .Random.seed
  expect_identical(generate_multiplier_matrix(3L, 4L, spec, seed = 41L),
                   expected)
  expect_identical(.Random.seed, before)
  expect_identical(generate_multiplier_matrix(3L, 4L, spec, seed = 41L),
                   expected)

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
  expect_error(run(multipliers = spec), "n finite nonnegative")
  expect_identical(.Random.seed, before)

  tryCatch({
    rm(".Random.seed", envir = .GlobalEnv)
    run()
    expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
    expect_error(run(multipliers = spec), "n finite nonnegative")
    expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
    expect_error(generate_multiplier_matrix(3L, 4L, spec, seed = 41L),
                 "n finite nonnegative")
    expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
    generate_multiplier_matrix(3L, 4L, resolve_multiplier_spec())
    expect_true(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
  }, finally = assign(".Random.seed", before, envir = .GlobalEnv))
})

test_that("the auxiliary seed is local and the bootstrap seed retains the legacy stream", {
  x <- c(-1.4, -0.8, -0.4, -0.1, 0.2, 0.5, 0.9, 1.3)
  run <- function(seed = NULL, derivative_seed = NULL) {
    gof_test(x, "normal", B = 6L, seed = seed,
             control = list(derivative_mc_size = 80L,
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
  expect_identical(both_seeded$bootstrap$statistics,
                   partly_seeded$bootstrap$statistics)
  expect_identical(both_seeded$inference, partly_seeded$inference)
})

test_that("the two bootstrap methods agree across worker counts", {
  op <- options(gofmetric.chunk_size = 2L)
  on.exit(options(op), add = TRUE)
  x <- c(-1.4, -0.8, -0.4, -0.1, 0.2, 0.5, 0.9, 1.3)
  run <- function(method, n_cores) {
    control <- list()
    if (method == "fast") control$derivative_mc_size <- 80L
    gof_test(x, "normal", bootstrap = method, B = 6L, seed = 41L,
             n_cores = n_cores, control = control)
  }
  for (method in c("fast", "reestimated")) {
    set.seed(82L)
    before <- .Random.seed
    serial <- run(method, 1L)
    parallel <- run(method, 2L)
    expect_identical(.Random.seed, before)
    expect_equal(parallel$bootstrap$statistics, serial$bootstrap$statistics,
                 tolerance = 1e-14)
    expect_identical(parallel$inference, serial$inference)
  }
})
