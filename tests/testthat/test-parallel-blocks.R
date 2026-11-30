test_that("progress with one worker stays in the caller", {
  pid <- Sys.getpid()
  values <- map_checked_blocks(list(1L, 2L), function(i) Sys.getpid(),
                               1L, "Fast bootstrap", progress = TRUE)
  expect_identical(unlist(values), rep(pid, 2))
})

test_that("observed-profile blocks require the requested scalar summaries", {
  blocks <- list(1:2, 3:4)
  for (invalid in list(NULL, numeric(), c(1, 2), matrix(1))) {
    expect_error(map_observed_profile_blocks(blocks, function(i) invalid),
                 "Observed-profile block 1.*incompatible")
  }
  expect_error(map_observed_profile_blocks(blocks, function(i) list(ks = 1),
                                           joint = TRUE),
               "Observed-profile block 1.*incompatible")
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
  expect_error(suppressWarnings(map_checked_blocks(blocks, lost, 2L, "Fast bootstrap")),
               "Fast bootstrap block 2: missing")
})

test_that("FAST rejects a kernel result shorter than the assigned block", {
  testthat::local_mocked_bindings(
    compute_fast_sample_ks_cvm_stats_cpp = function(...) list(ks = 1, cvm = 1),
    .package = "gofmetric"
  )
  expect_error(
    gof_test(c(-1.2, -0.1, 0.3, 1), "normal", B = 4L, seed = 41L,
             control = list(fast_bootstrap_chunk_size = 2L)),
    "Fast bootstrap block 1 returned incompatible indices or statistics"
  )
})
