test_that("progress with one worker stays in the caller", {
  pid <- Sys.getpid()
  values <- map_checked_blocks(list(1L, 2L), function(i) Sys.getpid(),
                               1L, "Fast bootstrap", progress = TRUE)
  expect_identical(unlist(values), rep(pid, 2))
})

test_that("fork failures identify the block and preserve the original error", {
  skip_on_os("windows")
  blocks <- as.list(1:4)
  for (progress in c(FALSE, TRUE)) {
    expect_error(map_checked_blocks(blocks, function(i) {
      if (i == 2L) stop("worker sentinel")
      i
    }, 2L, "Fast bootstrap", progress), "Fast bootstrap block 2 failed: worker sentinel")
  }
  pid <- Sys.getpid()
  # Simulate a worker disappearing before it transmits its result.
  lost <- function(i) {
    if (Sys.getpid() != pid && i == 2L) tools::pskill(Sys.getpid())
    i
  }
  for (progress in c(FALSE, TRUE)) {
    # parallel also warns that the lost worker delivered no result
    expect_error(suppressWarnings(map_checked_blocks(
      blocks, lost, 2L, "Fast bootstrap", progress)),
                 "Fast bootstrap block 2: missing")
  }
})

test_that("forked observed-profile blocks match serial blocks", {
  set.seed(4L)
  # ties; the default block size of 64 rows gives 3 blocks
  x <- round(rnorm(150L), 1)
  set.seed(5L)
  before <- .Random.seed
  run <- function(workers) {
    gof_test(x, "normal", B = 4L, seed = 41L, n_cores = workers,
             keep = list(observed_profiles = TRUE),
             control = list(derivative_mc_size = 80L))
  }
  serial <- run(1L)
  parallel <- run(2L)
  expect_identical(.Random.seed, before)
  expect_identical(parallel$observed, serial$observed)
  expect_identical(parallel$inference, serial$inference)
})
