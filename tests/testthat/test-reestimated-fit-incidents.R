# Equal weights identify the third replicate independently of chunk scheduling.
incident_run <- function(action, cores = 1L, fallback = FALSE) {
  spec <- make_normal_spec("both")
  base_fit <- spec$fit_theta
  spec$fit_theta <- function(data, weights, null, control) {
    fit <- base_fit(data, weights, null, control)
    if (!is.null(weights) && all(weights == 1)) action(fit) else fit
  }
  spec$fast_multiplier_fallback <- function(...) "test fallback"
  draws <- list(1:4, 4:1, rep(1, 4), c(1, 2, 2, 1))
  i <- 0L
  multiplier_bootstrap_gof(
    c(-2, -1, 0, 2), spec, list(type = "composite"), B = 4L,
    bootstrap_method = if (fallback) "fast_multiplier" else "reestimated",
    n_cores = cores, control = list(reestimated_bootstrap_chunk_size = 2L),
    multipliers = list(mean = 1, sd = 1, generator = function(n) {
      i <<- i + 1L
      draws[[i]]
    })
  )
}

test_that("refit errors identify the family, stage and global replicate", {
  for (cores in 1:2) {
    for (fallback in c(FALSE, TRUE)) {
      expect_error(
        incident_run(function(fit) stop("original cause"), cores, fallback),
        "normal bootstrap replicate 3 .*reestimation.*original cause")
    }
  }
  expect_error(incident_run(function(fit) NULL),
               "replicate 3 .*empty parameters")
  expect_error(incident_run(function(fit) NA_real_),
               "replicate 3 .*non-finite parameters")
  expect_error(incident_run(function(fit) list(mu = NA_real_, sigma = 1)),
               "replicate 3 .*profile/statistic evaluation.*finite scalar")
})

test_that("workers retain valid fits and aggregate each emitted refit warning", {
  baseline <- incident_run(identity)
  for (cores in 1:2) {
    for (fallback in c(FALSE, TRUE)) {
      messages <- character()
      fit <- withCallingHandlers(incident_run(function(theta) {
        warning("example fit warning")
        theta$opt <- list(convergence = 1L, message = "optimizer detail")
        theta
      }, cores, fallback), warning = function(w) {
        messages <<- c(messages, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
      expect_length(messages, 1L)
      expect_match(messages, "1/4 replicates affected, 2 warnings")
      expect_match(
        messages, "code 1.*iteration limit reached.*optimizer detail")
      expect_identical(fit$diagnostics$bootstrap_fit_warnings$replicate,
                       c(3L, 3L))
      expect_identical(fit$bootstrap$statistics, baseline$bootstrap$statistics)
      expect_identical(fit$inference, baseline$inference)
    }
  }
})

test_that("a non-finite bootstrap statistic prevents inference", {
  spec <- make_normal_spec("both")
  local_mocked_bindings(
    weighted_sample_profile_matrix = function(...) matrix(Inf, 3L, 3L)
  )
  expect_error(multiplier_bootstrap_gof(c(-1, 0, 1), spec,
                                        list(type = "composite"), B = 2L,
                                        statistics = "cvm", seed = 3L),
               "normal bootstrap replicate 1 .*cvm statistic.*non-finite")
})

test_that("weighted Small Circle and UB report the selected optimizer status", {
  x <- rbind(c(.2, 1, .3), c(-.4, .1, 1), c(.8, .45, -.1), c(.3, .8, .7),
             c(-.2, .7, .9), c(.9, -.2, .8), c(-.6, -.3, .8), c(.1, .8, .6))
  x <- x / sqrt(rowSums(x^2))
  weights <- seq_len(nrow(x))
  null <- list(type = "composite")
  for (family in c("small_circle", "uniform_beta_mixture")) {
    control <- list()
    control[[paste0(family, "_optim_control")]] <- list(maxit = 1L)
    adapter <- switch(family, small_circle = fit_small_circle_theta,
                      uniform_beta_mixture = fit_uniform_beta_mixture_theta)
    mle <- switch(family, small_circle = small_circle_mle_s2_weighted,
                  uniform_beta_mixture = uniform_beta_mixture_mle_s2_weighted)
    raw_fit <- mle(x, weights, control = control)
    expect_identical(raw_fit$opt$convergence, 1L)
    expect_warning(theta <- adapter(x, weights, null, control),
                   "optim convergence code 1")
    expect_null(theta$opt)
  }
})

test_that("successful refits preserve the pre-T02 bootstrap parameters", {
  fit <- gof_test(c(-2, -.4, .5, 1, 1.5), "normal", bootstrap = "reestimated",
                  B = 3L, seed = 233L, keep = list(bootstrap_thetas = TRUE))
  # Alternating mu and sigma from the same call on the pre-T02 HEADs.
  expect_equal(unname(unlist(fit$bootstrap$theta_star)),
               c(.316822389552678, 1.22260923621694, -.34497695985303,
                 1.0037710188741, -1.08927813137545, 1.16062887263759),
               tolerance = 1e-12)
})

test_that("an unavailable global index preserves the preparation error", {
  for (indices in list(integer(), 49L)) {
    expect_error(run_bootstrap_chunk(matrix(1, 2, 4), make_normal_spec("both"),
                                     1:4, list(type = "simple"), list(), 1,
                                     replicate_indices = indices),
                 "normal bootstrap replicate NA [(]replicate preparation[)]: .+")
  }
})

test_that("the display limits distinct warnings while diagnostics retain all of them", {
  msgs <- paste("refit warning", 1:8)
  emitted <- character()
  fit <- withCallingHandlers(incident_run(function(theta) {
    for (msg in msgs) warning(msg)
    warning(msgs[8])
    theta
  }, fallback = TRUE), warning = function(w) {
    emitted <<- c(emitted, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  expect_length(emitted, 1L)
  expect_match(emitted, "test fallback.*1/4 replicates affected, 9 warnings")
  expect_match(emitted, "5 more distinct messages")
  expect_match(emitted, "refit warning 8")
  expect_false(grepl("refit warning 7", emitted, fixed = TRUE))
  expect_identical(fit$diagnostics$bootstrap_fit_warnings$message,
                   c(msgs, msgs[8]))
  expect_identical(
    fit$diagnostics$bootstrap_fit_warnings$replicate, rep(3L, 9L))
})
