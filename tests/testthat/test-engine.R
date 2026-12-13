test_that("normal KS and CvM agree with direct multiplier calculations", {
  x <- c(-1, -0.5, 0, 0.5, 2)
  n <- length(x)
  B <- 5L
  # The Exp(1) multipliers that gof_test() draws with seed = 41L
  set.seed(41L)
  weights <- matrix(rexp(B * n), B, byrow = TRUE)
  radii <- abs(outer(x, x, "-"))
  balls <- lapply(seq_along(x), function(i) outer(radii[i, ], radii[i, ], "<="))
  empirical <- function(probabilities) {
    t(vapply(balls, function(ball) drop(probabilities %*% ball), numeric(n)))
  }
  normal_profile <- function(mu) pnorm(x + radii - mu) - pnorm(x - radii - mu)
  statistics <- function(process) c(ks = max(abs(process)),
                                    cvm = mean(process^2))
  empirical_observed <- empirical(rep(1 / n, n))

  set.seed(173L)
  aux <- rnorm(64L, mean(x), 1)
  score <- aux - mean(x)
  # Empirical derivative divided by the auxiliary score second moment.
  correction <- t(vapply(seq_along(x), function(i) {
    inside <- outer(abs(aux - x[i]), radii[i, ], "<=")
    colSums(inside * score) / sum(score^2)
  }, numeric(n)))

  for (scenario in c("simple", "reestimated", "fast")) {
    simple <- scenario == "simple"
    method <- if (simple) "reestimated" else scenario
    mu <- if (simple) 0 else mean(x)
    profile <- normal_profile(mu)
    observed_process <- sqrt(n) * (empirical_observed - profile)
    observed <- statistics(observed_process)
    replicates <- t(apply(weights, 1L, function(w) {
      probabilities <- w / sum(w)
      mu_star <- sum(probabilities * x)
      shift <- switch(
        scenario,
        simple = 0,
        reestimated = normal_profile(mu_star) - profile,
        fast = correction * (mu_star - mu)
      )
      statistics(sqrt(n) *
                 (empirical(probabilities) - empirical_observed - shift))
    }))

    fit <- gof_test(
      x, "normal", bootstrap = method, B = B, alpha = 0.5, seed = 41L,
      null = if (simple) list(type = "simple", theta = list(mu = 0, sigma = 1))
             else list(type = "composite", fixed = list(sigma = 1)),
      control = if (method == "fast") list(derivative_mc_size = 64L,
                                           derivative_mc_seed = 173L),
      keep = list(observed_profiles = method == "reestimated",
                  bootstrap_statistics = TRUE)
    )

    expect_identical(fit$bootstrap$used, method)
    if (method == "reestimated") {
      cvm <- fit$observed$cvm
      rebuilt_process <-
        sqrt(n) * (cvm$empirical_profile - cvm$theoretical_profile)
      expect_lt(max(abs(rebuilt_process - observed_process)), 1e-12)
    }
    for (stat in names(observed)) {
      expect_lt(abs(fit$inference[[stat]]$observed - observed[[stat]]), 1e-12)
      actual <- fit$bootstrap$statistics[[stat]]
      expect_length(actual, B)
      expect_lt(max(abs(actual - replicates[, stat])), 1e-12)
      p <- (1 + sum(replicates[, stat] >= observed[[stat]])) / (B + 1)
      expect_identical(fit$inference[[stat]]$p_value, p)
      expect_identical(fit$inference[[stat]]$reject, p <= 0.5)
    }
  }
})

test_that("bootstrap inference counts ties and rejects at the inclusive cutoff", {
  inference <- inference_summary(
    c(ks = 1, cvm = 2),
    list(ks = c(0.5, 1, 1.5), cvm = c(0.5, 1, 1.5)),
    alpha = 1 / 4, label = "test"
  )

  expect_identical(inference$ks$p_value, 3 / 4)
  expect_false(inference$ks$reject)
  expect_identical(inference$cvm$p_value, 1 / 4)
  expect_true(inference$cvm$reject)
})

test_that("the fast score Vhat is the auxiliary score outer product", {
  prep <- prep_fast_score_model(c(-1, 1), list(derivative_mc_size = 3L),
                                score_matrix_fn = function(x) cbind(x, x^2),
                                sample_fn = function(n) c(-1, 0, 2))
  expect_equal(prep$Vhat, crossprod(prep$Psi_aux) / nrow(prep$Psi_aux),
               tolerance = 1e-12)
  expect_error(check_fast_vhat(matrix(1, 2L, 2L), "test"), "ill-conditioned Vhat")
  expect_error(check_fast_vhat(diag(c(1, NaN)), "test"), "non-finite Vhat")
})

test_that("fast corrections are unchanged by caching", {
  expect_cache_invariant <- function(run) {
    cached <- run()
    uncached <- with_mocked_bindings(
      run(), build_fast_sample_correction_cache = function(...) NULL)
    expect_identical(uncached$bootstrap$statistics, cached$bootstrap$statistics)
    expect_identical(uncached$inference, cached$inference)
  }
  # Deterministic corrections
  set.seed(1310L)
  x <- mvtnorm::rmvnorm(n = 10L, mean = c(0, 0), sigma = diag(2))
  expect_cache_invariant(function() {
    gof_test(x, "mvnormal", B = 5L, seed = 1311L,
             keep = list(bootstrap_statistics = TRUE),
             control = list(derivative_method = "quadrature"))
  })
  # Score Monte Carlo corrections over several chunks
  op <- options(gofmetric.chunk_size = 4L)
  on.exit(options(op), add = TRUE)
  set.seed(1310L)
  x <- mvtnorm::rmvnorm(n = 18L, mean = rep(0, 10L), sigma = diag(10L))
  expect_cache_invariant(function() {
    gof_test(x, "mvnormal", B = 11L, seed = 1410L,
             control = list(derivative_mc_size = 120L, derivative_mc_seed = 1510L))
  })
})

test_that("correction cache limits apply to both derivative methods", {
  for (field in c("derivative", "Psi_aux_solved")) {
    prep <- list(obs_order_matrix = matrix(0L, 501L, 501L),
                 S_obs = matrix(0, 501L, 1L))
    prep[[field]] <- matrix(0, 1L, 1L)
    expect_null(build_fast_sample_correction_cache(prep))
    prep$obs_order_matrix <- matrix(0L, 500L, 500L)
    prep$S_obs <- matrix(0, 500L, 68L) # 500^2 * 68 doubles exceeds 128 MiB
    expect_null(build_fast_sample_correction_cache(prep))
  }
})

make_cpp_kernel_stream_prep <- function(B, n, p, n_centers, seed) {
  set.seed(seed)
  centered_weights <- matrix(stats::rexp(B * n) - 1, nrow = B, ncol = n)
  centered_weights[1L, ] <- seq(-1e8, 1e8, length.out = n)
  centered_weights[2L, ] <- rep(c(1e-8, -1e-8), length.out = n)
  S_obs <- matrix(stats::rnorm(n * p), nrow = n, ncol = p)
  order <- t(replicate(n_centers, sample.int(n)))
  tie_end <- matrix(0L, nrow = n_centers, ncol = n)
  tie_groups <- c(rep.int(3L, n %/% 3L), n %% 3L)
  tie_groups <- tie_groups[tie_groups > 0L]
  tie_end_row <- rep.int(cumsum(tie_groups), tie_groups)
  for (center in seq_len(n_centers)) {
    tie_end[center, ] <- tie_end_row
  }
  list(
    centered_weights = centered_weights,
    stream_prep = list(
      S_obs = S_obs,
      obs_order_matrix = order,
      tie_end_matrix = tie_end,
      correction_cache = matrix(
        stats::rnorm(n_centers * n * p),
        nrow = n_centers * n,
        ncol = p
      ),
      n = n
    )
  )
}

# Direct R version of the compiled fast kernel: cumulative weights along each
# center's distance order, read at the end of each tie, minus the correction.
fast_kernel_reference <- function(weights, prep) {
  n <- prep$n
  score_block <- weights %*% prep$S_obs
  ks <- cvm <- rep(0, nrow(weights))
  for (j in seq_len(nrow(prep$obs_order_matrix))) {
    empirical <- t(apply(weights[, prep$obs_order_matrix[j, ], drop = FALSE], 1,
                         cumsum))
    empirical <- empirical[, prep$tie_end_matrix[j, ], drop = FALSE]
    correction <-
      prep$correction_cache[(j - 1) * n + seq_len(n), , drop = FALSE]
    process <- (empirical - score_block %*% t(correction)) / sqrt(n)
    ks <- pmax(ks, apply(abs(process), 1, max))
    cvm <- cvm + rowSums(process^2)
  }
  list(ks = ks, cvm = cvm / n^2)
}

test_that("the compiled fast kernel matches the R reference with ties and extreme weights", {
  case <- make_cpp_kernel_stream_prep(B = 13L, n = 17L, p = 4L,
                                      n_centers = 17L, seed = 20260812L)
  reference <- fast_kernel_reference(case$centered_weights, case$stream_prep)
  compiled <- fast_sample_ks_cvm_stats_cpp(case$centered_weights, case$stream_prep)
  expect_equal(compiled$ks, reference$ks, tolerance = 1e-12)
  expect_equal(compiled$cvm, reference$cvm, tolerance = 1e-12)
})

# KS and CvM requested together share one pass over the bootstrap samples;
# each statistic must equal its own separate run.
compare_joint_and_separate <- function(h0, x, ...) {
  run <- function(statistics) {
    gof_test(x, h0 = h0, statistics = statistics, B = 9L, seed = 20260837L,
             bootstrap = "reestimated",
             keep = list(bootstrap_statistics = TRUE), ...)
  }
  joint <- run(c("ks", "cvm"))
  for (s in c("ks", "cvm")) {
    alone <- run(s)
    expect_equal(joint$observed[[s]], alone$observed[[s]], tolerance = 1e-13)
    expect_equal(joint$bootstrap$statistics[[s]],
                 alone$bootstrap$statistics[[s]], tolerance = 1e-13)
    expect_equal(joint$inference[[s]], alone$inference[[s]], tolerance = 1e-13)
  }
}

test_that("joint and separate reestimated KS and CvM agree", {
  set.seed(20260838L)
  x <- rrestricted_spiked_normal(32L, c(1 / sqrt(2), 1 / sqrt(2)), lambda = 2)
  compare_joint_and_separate("restricted_spiked_normal", x)

  # Simple null
  set.seed(20260841L)
  x <- rnorm(28L, mean = 0.15, sd = 1.2)
  compare_joint_and_separate("normal", x,
                             null = list(type = "simple",
                                         theta = list(mu = 0.15, sigma = 1.2)))

})

observed_fit_sample <- function() {
  x <- rbind(c(.2, 1, .3), c(-.4, .1, 1), c(.8, .45, -.1), c(.3, .8, .7),
             c(-.2, .7, .9), c(.9, -.2, .8), c(-.6, -.3, .8), c(.1, .8, .6))
  x / sqrt(rowSums(x^2))
}

test_that("observed optimizer warnings are distinct from reestimated refit warnings", {
  args <- list(data = observed_fit_sample(), h0 = "cardioid", k = 1L,
               bootstrap = "reestimated", statistics = "ks", B = 2L, seed = 37L,
               control = list(optim_control = list(
                 observed = list(maxit = 1L), refit = list(optim = list(maxit = 1L)))))
  warnings <- capture_warnings(result <- do.call(gof_test, args))
  expect_length(warnings, 2L)
  expect_match(warnings[[1L]], "^Observed .* fit:")
  expect_match(warnings[[2L]], "^2/2 refits warned")
  expect_identical(result$diagnostics$bootstrap_fit_warnings$replicate, 1:2)

  # Options of the observed fit do not reach the refits
  args$control$optim_control$refit <- NULL
  warnings <- capture_warnings(result <- do.call(gof_test, args))
  expect_length(warnings, 1L)
  expect_null(result$diagnostics$bootstrap_fit_warnings)
})

# The weights of the third replicate, as drawn with seed = 1L, identify it
# independently of chunk scheduling.
incident_run <- function(action, cores = 1L, fallback = FALSE) {
  set.seed(1L)
  zeta <- matrix(rexp(16L), nrow = 4L, ncol = 4L, byrow = TRUE)
  third <- (zeta / rowMeans(zeta))[3L, ]
  spec <- make_normal_spec("both")
  base_fit <- spec$fit_theta
  spec$fit_theta <- function(data, weights, null, control) {
    fit <- base_fit(data, weights, null, control)
    if (identical(weights, third)) action(fit) else fit
  }
  spec$fast_multiplier_fallback <- function(...) "test fallback"
  op <- options(gofmetric.chunk_size = 2L)
  on.exit(options(op), add = TRUE)
  multiplier_bootstrap_gof(
    c(-2, -1, 0, 2), spec, list(type = "composite"),
    statistics = c("ks", "cvm"), B = 4L, alpha = 0.05, n_cores = cores,
    seed = 1L, bootstrap_method = if (fallback) "fast" else "reestimated",
    keep = list(observed_profiles = FALSE, bootstrap_statistics = TRUE,
                bootstrap_thetas = FALSE),
    control = list()
  )
}

test_that("refit errors identify the family, stage and global replicate", {
  expect_error(incident_run(function(fit) stop("original cause"), 2L, fallback = TRUE),
               "normal bootstrap replicate 3 .*reestimation.*original cause")
})

test_that("a non-finite bootstrap statistic prevents inference", {
  spec <- make_normal_spec("both")
  local_mocked_bindings(
    weighted_sample_profile_rows = function(...) matrix(Inf, 3L, 3L)
  )
  expect_error(multiplier_bootstrap_gof(c(-1, 0, 1), spec,
                                        list(type = "composite"), B = 2L,
                                        statistics = "cvm", seed = 3L,
                                        alpha = 0.05, n_cores = 1L,
                                        bootstrap_method = "reestimated",
                                        keep = list(
                                          observed_profiles = FALSE,
                                          bootstrap_statistics = TRUE,
                                          bootstrap_thetas = FALSE),
                                        control = list()),
               "normal bootstrap replicate 1 .*cvm statistic.*non-finite")
})

test_that("successful refits reproduce stored bootstrap parameters", {
  fit <- gof_test(c(-2, -.4, .5, 1, 1.5), "normal", bootstrap = "reestimated",
                  B = 3L, seed = 233L, keep = list(bootstrap_thetas = TRUE))
  # Reference values: alternating mu and sigma of the three refits
  expect_equal(
    unname(unlist(fit$bootstrap$theta_star)),
    c(.316822389552678, 1.22260923621694, -.34497695985303,
      1.0037710188741, -1.08927813137545, 1.16062887263759),
    tolerance = 1e-12
  )
})

test_that("seeded contrasts restore the RNG even when the bootstrap fails", {
  x <- c(-1.4, -0.8, -0.4, -0.1, 0.2, 0.5, 0.9, 1.3)
  run <- function() gof_test(x, "normal", bootstrap = "reestimated", B = 4L,
                             seed = 41L)
  fail <- function() with_mocked_bindings(
    run(), weighted_sample_profile_rows = function(...) stop("sentinel"))

  set.seed(82L)
  before <- .Random.seed
  expect_error(fail(), "sentinel")
  expect_identical(.Random.seed, before)

  tryCatch({
    rm(".Random.seed", envir = .GlobalEnv)
    run()
    expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
    expect_error(fail(), "sentinel")
    expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
  }, finally = assign(".Random.seed", before, envir = .GlobalEnv))
})

test_that("the auxiliary seed is local and seed = s reproduces the set.seed(s) stream", {
  x <- c(-1.4, -0.8, -0.4, -0.1, 0.2, 0.5, 0.9, 1.3)
  run <- function(seed = NULL, derivative_seed = NULL) {
    gof_test(x, "normal", B = 6L, seed = seed,
             control = list(derivative_mc_size = 80L,
                            derivative_mc_seed = derivative_seed))
  }

  set.seed(41L)
  unseeded <- run()
  set.seed(82L)
  before <- .Random.seed
  seeded <- run(seed = 41L)
  expect_identical(.Random.seed, before)
  expect_identical(seeded$bootstrap$statistics, unseeded$bootstrap$statistics)

  rexp(6L * length(x))
  after_weights <- .Random.seed
  set.seed(82L)
  partly_seeded <- run(derivative_seed = 73L)
  expect_identical(.Random.seed, after_weights)
  both_seeded <- run(seed = 82L, derivative_seed = 73L)
  expect_identical(both_seeded$bootstrap$statistics,
                   partly_seeded$bootstrap$statistics)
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
  }
})

test_that("fork failures identify the block and preserve the original error", {
  skip_on_os("windows")
  blocks <- as.list(1:4)
  expect_error(map_checked_blocks(blocks, function(i, state) {
    if (i == 2L) stop("worker sentinel")
    i
  }, 2L, "Fast bootstrap", FALSE), "Fast bootstrap block 2 failed: worker sentinel")
  pid <- Sys.getpid()
  # Simulate a worker disappearing before it transmits its result.
  lost <- function(i, state) {
    if (Sys.getpid() != pid && i == 2L) tools::pskill(Sys.getpid())
    i
  }
  # parallel also warns that the lost worker delivered no result
  expect_error(suppressWarnings(map_checked_blocks(
    blocks, lost, 2L, "Fast bootstrap", TRUE)),
               "Fast bootstrap block 2: missing")
})

test_that("PSOCK preserves bootstrap blocks, observed profiles and the RNG", {
  skip_on_cran()
  skip_if_not(dir.exists(file.path(getNamespaceInfo("gofmetric", "path"), "Meta")),
              "PSOCK needs an installed build")
  old <- options(gofmetric.psock = TRUE, gofmetric.chunk_size = 1L)
  on.exit(options(old), add = TRUE)
  set.seed(76L)
  x <- round(rnorm(70L), 1)
  before <- .Random.seed
  for (method in c("fast", "reestimated")) {
    run <- function(cores) {
      gof_test(x, "normal", bootstrap = method, n_cores = cores, B = 4L,
               seed = 41L, keep = list(observed_profiles = TRUE,
                                       bootstrap_thetas = TRUE),
               control = if (method == "fast") list(derivative_mc_size = 32L))
    }
    expect_identical(run(2L), run(1L))
    expect_identical(.Random.seed, before)
  }
})

test_that("retained profile blocks preserve column order and ties across workers", {
  set.seed(4L)
  # Ties; the blocks of 64 rows split the 150 centers in three
  tied <- round(rnorm(150L), 1)
  run <- function(retain, workers) {
    set.seed(104L)
    fit <- gof_test(
      tied, "normal", B = 7L, n_cores = workers, keep = list(observed_profiles = retain),
      control = list(derivative_mc_size = 64L)
    )
    list(observed = fit$observed, inference = fit$inference,
         bootstrap = fit$bootstrap,
         rng = .Random.seed)
  }
  distances <- abs(outer(tied, tied, "-"))
  empirical <- t(apply(distances, 1, rank, ties.method = "max")) / length(tied)
  serial <- run(TRUE, 1L)
  parallel <- run(TRUE, 2L)
  expect_identical(serial, parallel)
  expect_identical(parallel$observed$ks, parallel$observed$cvm)
  expect_identical(parallel$observed$ks$empirical_profile, empirical)

  theta <- parallel$observed$theta_hat
  theoretical <- pnorm(tied + distances, theta$mu, theta$sigma) -
    pnorm(tied - distances, theta$mu, theta$sigma)
  expect_equal(parallel$observed$ks$theoretical_profile, theoretical,
               tolerance = 1e-14)
  parallel$observed <- parallel$observed["theta_hat"]
  expect_identical(parallel, run(FALSE, 2L))
})

test_that("fast bootstrap p-values are calibrated under a composite null", {
  skip_on_cran()
  # With B = 39, 0.1 and 0.5 are on the p-value grid. The bounds allow for
  # finite-sample and Monte Carlo variation in 200 samples of size 100.
  set.seed(1)
  p <- t(vapply(seq_len(200L), function(m) {
    x <- rnorm(100L, 2, 3)
    fit <- gof_test(x, "normal", B = 39L, seed = m)
    c(fit$inference$ks$p_value, fit$inference$cvm$p_value)
  }, numeric(2L)))
  half <- colMeans(p <= 0.5)
  expect_true(all(half > 0.36 & half < 0.72))
  expect_true(all(colMeans(p <= 0.1) < 0.25))
})
