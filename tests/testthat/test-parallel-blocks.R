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
  for (progress in c(FALSE, TRUE)) {
    expect_error(suppressWarnings(map_checked_blocks(
      blocks, lost, 2L, "Fast bootstrap", progress)),
                 "Fast bootstrap block 2: missing")
  }
})

test_that("FAST rejects a kernel result shorter than the assigned block", {
  testthat::local_mocked_bindings(
    compute_fast_sample_ks_cvm_stats_cpp = function(...) list(ks = 1, cvm = 1),
    .package = "gofmetric"
  )
  expect_error(
    gof_test(c(-1.2, -0.1, 0.3, 1), "normal", B = 4L, seed = 41L,
             control = list(bootstrap_chunk_size = 2L)),
    "Fast bootstrap block 1 returned incompatible indices or statistics"
  )
})

test_that("progress launches the next block while a slower block is running", {
  skip_on_os("windows")
  started <- tempfile()
  values <- map_checked_blocks(as.list(1:4), function(i) {
    if (i == 1L) {
      deadline <- Sys.time() + 2
      while (!file.exists(started) && Sys.time() < deadline) Sys.sleep(0.01)
      return(file.exists(started))
    }
    if (i == 3L) file.create(started)
    i
  }, 2L, "Fast bootstrap", progress = TRUE)
  expect_identical(values, list(TRUE, 2L, 3L, 4L))
})

test_that("a progress worker error cleans up only this call's children", {
  skip_on_os("windows")
  unrelated <- parallel::mcparallel(19L, silent = TRUE)
  on.exit(suppressWarnings(parallel::mccollect(unrelated)), add = TRUE)
  worker_pid <- tempfile()
  expect_error(map_checked_blocks(as.list(1:4), function(i) {
    if (i == 1L) {
      writeLines(as.character(Sys.getpid()), worker_pid)
      Sys.sleep(5)
      return(i)
    }
    deadline <- Sys.time() + 2
    while (!file.exists(worker_pid) && Sys.time() < deadline) Sys.sleep(0.01)
    stop("progress sentinel")
  }, 2L, "Fast bootstrap", progress = TRUE), "Fast bootstrap block 2 failed: progress sentinel")
  expect_false(tools::pskill(as.integer(readLines(worker_pid)), signal = 0L))
  expect_identical(unname(parallel::mccollect(unrelated)), list(19L))
})

# PSOCK workers load the installed gofmetric, which devtools::load_all() does
# not provide
skip_if_not_installed_build <- function() {
  skip_if_not(
    dir.exists(file.path(getNamespaceInfo("gofmetric", "path"), "Meta")),
    "PSOCK workers need the installed package")
}

# PSOCK block functions are serialized with their environment; keep the test
# frame out of it.
in_global <- function(f) {
  environment(f) <- globalenv()
  f
}

test_that("PSOCK blocks keep order, indices, progress and the caller's RNG", {
  skip_if_not_installed_build()
  op <- options(gofmetric.psock = TRUE)
  on.exit(options(op), add = TRUE)
  psock <- list(fun = in_global(function(state, payload) {
    list(pid = Sys.getpid(), value = state$offset + payload)
  }), state = list(offset = 10L), payload = function(i) i)
  set.seed(5L)
  before <- .Random.seed
  progress <- capture.output(
    values <- map_checked_blocks(as.list(1:5),
                                 function(i) stop("not the PSOCK route"), 2L,
                                 "Fast bootstrap", progress = TRUE,
                                 psock = psock),
    type = "message"
  )
  expect_identical(.Random.seed, before)
  expect_identical(lapply(values, `[[`, "value"), as.list(11:15))
  pids <- vapply(values, `[[`, integer(1L), "pid")
  expect_false(Sys.getpid() %in% pids)
  expect_length(unique(pids), 2L)
  expect_match(paste(progress, collapse = "\n"), "100%", fixed = TRUE)

  x <- c(-1.4, -0.8, -0.4, -0.1, 0.2, 0.5, 0.9, 1.3)
  run <- function(method, n_cores) {
    control <- list(bootstrap_chunk_size = 2L)
    if (method == "fast") control$derivative_mc_size <- 80L
    gof_test(x, "normal", bootstrap = method, B = 6L, seed = 41L,
             n_cores = n_cores, control = control)
  }
  for (method in c("fast", "reestimated")) {
    serial <- run(method, 1L)
    parallel <- run(method, 2L)
    expect_identical(.Random.seed, before)
    expect_identical(parallel$bootstrap$used, method)
    expect_identical(parallel$bootstrap$statistics, serial$bootstrap$statistics)
    expect_identical(parallel$inference, serial$inference)
  }
})

test_that("PSOCK failures identify the block or the lost worker", {
  skip_if_not_installed_build()
  op <- options(gofmetric.psock = TRUE)
  on.exit(options(op), add = TRUE)
  # a killed worker leaves its Rscript front-end's script file
  if (.Platform$OS.type == "windows") {
    scripts <- function() list.files(dirname(tempdir()), "^Rscript",
                                     full.names = TRUE)
    before <- scripts()
    on.exit(unlink(setdiff(scripts(), before)), add = TRUE)
  }
  fail <-
    in_global(function(state, payload) if (payload == 2L) stop("sentinel") else
              payload)
  crash <- in_global(function(state, payload) {
    # Windows defines no SIGKILL; there pskill() ends the process with
    # TerminateProcess.
    if (payload == 2L) {
      tools::pskill(
        Sys.getpid(),
        if (is.na(tools::SIGKILL)) tools::SIGTERM else tools::SIGKILL)
    }
    payload
  })
  for (progress in c(FALSE, TRUE)) {
    expect_error(map_checked_blocks(
      as.list(1:4), identity, 2L, "Fast bootstrap", progress,
      psock = list(fun = fail, state = NULL, payload = identity)),
                 "Fast bootstrap block 2 failed: sentinel", fixed = TRUE)
    expect_error(map_checked_blocks(
      as.list(1:4), identity, 2L, "Fast bootstrap", progress,
      psock = list(fun = crash, state = NULL, payload = identity)),
                 "Fast bootstrap: PSOCK worker failed", fixed = TRUE)
  }
})

test_that("PSOCK workers take the caller's normal generator and matrix product", {
  skip_if_not_installed_build()
  op <- options(gofmetric.psock = TRUE, matprod = "internal")
  normal_kind <- RNGkind()[[2L]]
  on.exit({
    options(op)
    RNGkind(normal.kind = normal_kind)
  }, add = TRUE)
  RNGkind(normal.kind = "Box-Muller")
  seen <- in_global(function(state, payload) c(RNGkind()[[2L]],
                                               getOption("matprod")))
  expect_identical(map_checked_blocks(
    as.list(1:2), identity, 2L, "Fast bootstrap",
    psock = list(fun = seen, state = NULL, payload = identity)),
                   rep(list(c("Box-Muller", "internal")), 2L))
})

test_that("stopping a PSOCK cluster survives a lost node", {
  cl <- parallel::makeCluster(2L, useXDR = FALSE)
  # as after a lost worker on Windows: writing "DONE" to the node fails
  close(cl[[1L]]$con)
  expect_silent(stop_psock_cluster(cl))
  expect_error(parallel::clusterCall(cl[2L], identity, 1L))
})

test_that("serial and fork routes never evaluate the PSOCK description", {
  psock_forced <- function() stop("psock was evaluated")
  expect_identical(map_checked_blocks(list(1L, 2L), identity, 1L, "Fast bootstrap",
                                      psock = psock_forced()), list(1L, 2L))
  skip_on_os("windows")
  op <- options(gofmetric.psock = NULL)
  on.exit(options(op), add = TRUE)
  expect_identical(map_checked_blocks(list(1L, 2L), identity, 2L, "Fast bootstrap",
                                      psock = psock_forced()), list(1L, 2L))
})

test_that("PSOCK observed-profile blocks match serial blocks and keep their validation", {
  skip_if_not_installed_build()
  op <- options(gofmetric.psock = TRUE)
  on.exit(options(op), add = TRUE)
  set.seed(4L)
  # ties; the default block size of 64 rows gives 3 blocks
  x <- round(rnorm(150L), 1)
  set.seed(5L)
  before <- .Random.seed
  run <- function(workers) {
    gof_test(x, "normal", B = 4L, seed = 41L, keep = list(observed_profiles = TRUE),
             control = list(observed_profile_n_cores = workers,
                            derivative_mc_size = 80L))
  }
  serial <- run(1L)
  parallel <- run(2L)
  expect_identical(.Random.seed, before)
  expect_identical(parallel$observed, serial$observed)
  expect_identical(parallel$inference, serial$inference)

  invalid <- in_global(function(state, rows) {
    gofmetric:::check_observed_profile_block(list(ks = 1), joint = TRUE,
                                             keep_profiles = FALSE)
  })
  expect_error(map_observed_profile_blocks(
    list(1:2, 3:4), identity, 2L, joint = TRUE,
    psock = list(fun = invalid, state = NULL, payload = function(i) i)),
               "Observed-profile block 1.*incompatible")
})
