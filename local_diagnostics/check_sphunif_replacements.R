#!/usr/bin/env Rscript
# Run from the repository root:
# Rscript --vanilla local_diagnostics/check_sphunif_replacements.R --cores=9
# References come from the locally installed sphunif version (reported below).
# Sampling comparisons are distributional, never equality of seeded draws.

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if ("--help" %in% args) {
    cat("Usage: Rscript --vanilla local_diagnostics/check_sphunif_replacements.R --cores=9\n")
    return(invisible(NULL))
  }
  if (any(!grepl("^--cores=[1-9][0-9]*$", args)) || length(args) > 1L) {
    stop("Expected one optional positive integer argument: --cores=N")
  }
  cores <- if (length(args)) as.integer(sub("--cores=", "", args)) else 1L
  if (is.na(cores)) stop("Invalid core count.")
  if (!file.exists("R/cardioid-sphunif-compat.R")) stop("Run from the repository root.")
  if (!requireNamespace("sphunif", quietly = TRUE)) {
    stop("This local diagnostic requires an installed sphunif and its GSL dependency.")
  }
  Sys.setenv(RENV_CONFIG_AUTOLOADER_ENABLED = "FALSE", OMP_NUM_THREADS = "1",
             OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
             VECLIB_MAXIMUM_THREADS = "1")

  # Install the current package in a temporary tree, without altering repository
  # objects, the user's library, or the research environment.
  work <- tempfile("sphunif-replacements-")
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  source_dir <- file.path(work, "source")
  lib <- file.path(work, "library")
  dir.create(source_dir)
  dir.create(lib)
  files <- c("DESCRIPTION", "NAMESPACE", "LICENSE", "R", "src", "man", "inst")
  stopifnot(all(file.copy(files, source_dir, recursive = TRUE)))
  unlink(list.files(file.path(source_dir, "src"),
                    pattern = "[.](o|so|dll)$", full.names = TRUE))
  install_log <- file.path(work, "install.log")
  status <- system2(file.path(R.home("bin"), "R"),
                    c("CMD", "INSTALL", "--no-multiarch", "--no-docs", "--no-html",
                      paste0("--library=", shQuote(lib)), shQuote(source_dir)),
                    stdout = install_log, stderr = install_log)
  if (status != 0L) stop(paste(readLines(install_log), collapse = "\n"))
  lib_paths <- c(lib, .libPaths())
  cardioid_source <- readLines("R/cardioid-source.R")

  cases <- list()
  add <- function(type, ...) {
    cases[[length(cases) + 1L]] <<- c(list(type = type), list(...))
  }
  dimensions <- c(2:12, 16L, 20L, 30L, 50L, 100L)
  orders <- c(lapply(c(0:3, 10L, 50L, 100L, 200L), function(k) as.integer(k)),
              list(0:50, 0:200, c(200L, 2L, 100L, 0L, 200L, 50L, 1L, 10L)))
  for (p in dimensions) for (k in orders) for (shape in c("vector", "matrix", "array")) {
    # gsl::gegenpoly_array rejects multidimensional theta with vector orders;
    # compare vector orders on vectors, and shaped inputs on scalar orders.
    if (p > 2L && length(k) > 1L && shape != "vector") next
    if (p == 30L && identical(k, 0:200) && shape == "vector") next
    add("Gegenbauer", p = p, k = k, shape = shape)
  }
  for (p in c(2:25, 30L, 50L, 100L, 250L, 1000L)) {
    for (shape in c("vector", "matrix", "empty")) add("projection CDF", p = p, shape = shape)
  }
  for (p in c(2:20, 25, 50, 100, 250, 1000, 2.5)) {
    for (replicate in 1:5) add("projection sampling", p = p, replicate = replicate)
  }
  for (n_terms in c(1L, 2L, 3L, 6L, 12L, 30L)) {
    for (replicate in 1:60) add("HBE", n_terms = n_terms, replicate = replicate)
  }
  for (weights in list(c(1, 1), c(0, 1, 2), c(1e-8, 1, 1e8), c(2, 2, 2), 3)) {
    for (ncp in c(0, 0.1, 10, 100)) add("HBE", weights = weights, ncp = ncp)
  }
  for (p in c(2L, 3L, 4L, 5L, 10L, 20L)) {
    for (k in c(1:8, 10L, 20L)) for (rho in c(-1, -0.5, 0, 0.4, 0.95, 1)) {
      add("cardioid density/CDF", p = p, k = k, rho = rho)
    }
  }
  for (p in c(2L, 3L, 4L, 5L, 10L)) {
    for (k in 1:5) for (rho in c(-0.7, 0, 0.4, 0.95)) {
      for (branch in c("automatic", "rejection")) {
        add("cardioid sampling", p = p, k = k, rho = rho, branch = branch)
      }
    }
  }
  # A union bound over all stochastic checks controls false rejection at <=1e-7.
  alpha <- 1e-7 / (20 * length(cases))

  check_case <- function(index) {
    case <- cases[[index]]
    label <- paste0(case$type, " #", index)
    tryCatch({
      set.seed(860000L + index)
      ns <- asNamespace("gofmetric")
      current <- function(name) get(name, ns)
      comparisons <- 0L
      compare <- function(observed, expected, tolerance = 3e-12) {
        if (!identical(dim(observed), dim(expected)) || length(observed) != length(expected) ||
            !identical(dimnames(observed), dimnames(expected)) ||
            !identical(as.vector(is.na(observed)), as.vector(is.na(expected))) ||
            !identical(as.vector(is.infinite(observed)), as.vector(is.infinite(expected)))) {
          stop("Output shape or non-finite values differ.")
        }
        finite <- is.finite(expected)
        if (any(!is.finite(observed[finite])) ||
            any(abs(observed[finite] - expected[finite]) >
                tolerance * pmax(1, abs(expected[finite]), abs(observed[finite])))) {
          stop("Numerical comparison exceeds tolerance ", tolerance)
        }
        if (any(observed[is.infinite(expected)] != expected[is.infinite(expected)])) {
          stop("Infinite values differ.")
        }
        comparisons <<- comparisons + length(observed)
      }
      distribution <- function(draws, reference, cdf) {
        n <- length(draws)
        if (length(reference) != n || !all(is.finite(c(draws, reference)))) {
          stop("Invalid sample size or non-finite draw.")
        }
        for (sample in list(draws, reference)) {
          probabilities <- as.numeric(cdf(sort(sample)))
          distance <- max(seq_len(n) / n - probabilities,
                          probabilities - (seq_len(n) - 1) / n)
          if (distance > sqrt(log(2 / alpha) / (2 * n))) {
            stop("Sample disagrees with analytical/reference CDF (DKW bound).")
          }
        }
        grid <- sort(c(draws, reference))
        distance <- max(abs(stats::ecdf(draws)(grid) - stats::ecdf(reference)(grid)))
        if (distance > 2 * sqrt(log(4 / alpha) / (2 * n))) {
          stop("Two-sample distributional comparison fails (union of DKW bounds).")
        }
        comparisons <<- comparisons + 3L
      }
      p <- case$p
      if (case$type == "Gegenbauer") {
        theta <- c(0, .Machine$double.eps, sqrt(.Machine$double.eps), 1e-8, 1e-4,
                   pi / 2, pi - 1e-8, pi - .Machine$double.eps, pi,
                   seq(0, pi, length.out = 501), runif(500, 0, pi))
        if (case$shape == "matrix") theta <- matrix(theta[1:12], 3L, 4L)
        if (case$shape == "array") theta <- array(theta[1:12], c(2L, 2L, 3L))
        compare(current("Gegen_polyn")(theta, case$k, p),
                sphunif::Gegen_polyn(theta, case$k, p), tolerance = 5e-9)
      } else if (case$type == "projection CDF") {
        x <- c(-Inf, -10, -2, -1 - 1e-12, -1, -1 + 1e-12, -1 + 1e-8,
               seq(-1, 1, length.out = 1001), runif(1000, -2, 2),
               1 - 1e-8, 1 - 1e-12, 1, 1 + 1e-12, 2, 10, Inf, NA_real_, NaN)
        if (case$shape == "matrix") x <- matrix(x[1:30], 5L, 6L)
        if (case$shape == "empty") x <- numeric()
        # Near 1, the affine beta argument rounds differently from sphunif's
        # p=2 acos formula; measured absolute discrepancy is about 2.5e-11.
        compare(current("p_proj_unif")(x, p), sphunif::p_proj_unif(x, p),
                tolerance = if (p == 2L) 5e-11 else 3e-12)
      } else if (case$type == "projection sampling") {
        r_current <- current("r_proj_unif")
        for (n in c(0L, 1L, 31L)) {
          draws <- r_current(n, p)
          ref <- sphunif::r_proj_unif(n, p)
          if (!is.numeric(draws) || !is.null(dim(draws)) || length(draws) != length(ref)) {
            stop("Projection sampler interface differs.")
          }
        }
        n <- 50000L
        draws <- r_current(n, p)
        ref <- sphunif::r_proj_unif(n, p)
        if (any(abs(c(draws, ref)) > 1)) stop("Draw outside [-1, 1].")
        distribution(draws, ref, function(x) stats::pbeta((x + 1) / 2,
                                                         (p - 1) / 2, (p - 1) / 2))
        for (sample in list(draws, ref)) {
          moments <- c(mean(sample), mean(sample^2), mean(sample^4))
          expected <- c(0, 1 / p, 3 / (p * (p + 2)))
          variance <- c(1 / p, 3 / (p * (p + 2)) - 1 / p^2,
                        105 / (p * (p + 2) * (p + 4) * (p + 6)) - expected[3L]^2)
          # Bernstein bounds for means of bounded variables, using exact
          # variances and conservative bounds on their centered ranges.
          bound <- sqrt(2 * variance * log(2 / alpha) / n) +
            2 * c(2, 1, 1) * log(2 / alpha) / (3 * n)
          if (any(abs(moments - expected) > bound)) {
            stop("Projection moments disagree with the spherical law.")
          }
        }
      } else if (case$type == "HBE") {
        if (is.null(case$weights)) {
          m <- case$n_terms
          weights <- exp(runif(m, log(1e-4), log(1e4)))
          dfs <- runif(m, 0.1, 30)
          ncps <- if (case$replicate %% 2L) rep(0, m) else runif(m, 0, 30)
        } else {
          weights <- case$weights
          dfs <- seq_along(weights) / 2
          ncps <- case$ncp
        }
        center <- sum(weights * (dfs + ncps))
        spread <- sqrt(2 * sum(weights^2 * (dfs + 2 * ncps)))
        x <- c(-Inf, -2, 0, center + spread * c(-40, -10, -4, -2, -1, 0, 1, 2, 4, 10, 40),
               runif(20, 0, center + 10 * spread), Inf, NA_real_, NaN)
        observed <- current("mvnormal_quadform_hbe")(x, weights, dfs, ncps)
        compare(observed, sphunif::p_wschisq(x, weights, dfs, ncps, method = "HBE"))
        if (length(weights) > 1L) {
          compare(observed, sphunif::p_wschisq(x, weights, dfs, ncps,
                                              method = "HBE", exact_chisq = FALSE))
        }
      } else {
        # Previous cardioid behavior is obtained by rebinding all replaced
        # helpers in a separate environment, including the old projection RNG.
        previous <- new.env(parent = ns)
        eval(parse(text = cardioid_source), previous)
        previous$Gegen_polyn <- sphunif::Gegen_polyn
        previous$p_proj_unif <- sphunif::p_proj_unif
        previous$r_proj_unif <- sphunif::r_proj_unif
        mu <- c(1, rep(0, p - 1L))
        gammas <- list(mu, -mu, c(0, 1, rep(0, p - 2L)),
                       c(0.5, sqrt(3) / 2, rep(0, p - 2L)))
        random_gamma <- rnorm(p)
        gammas[[5L]] <- random_gamma / sqrt(sum(random_gamma^2))
        if (case$type == "cardioid density/CDF") {
          points <- rotasym::r_unif_sphere(100L, p)
          points <- rbind(points, mu, -mu, gammas[[3L]], gammas[[4L]])
          for (log in c(FALSE, TRUE)) {
            compare(current("d_sph_car")(points, mu, case$rho, case$k, log = log),
                    previous$d_sph_car(points, mu, case$rho, case$k, log = log),
                    tolerance = 5e-9)
          }
          x <- c(-1, -1 + 1e-12, seq(-1, 1, length.out = 501),
                 runif(200, -1, 1), 1 - 1e-12, 1)
          for (gamma in gammas) {
            compare(current("p_proj_car_gamma")(x, case$rho, case$k, p, mu, gamma),
                    previous$p_proj_car_gamma(x, case$rho, case$k, p, mu, gamma),
                    tolerance = 5e-9)
          }
        } else {
          n <- 20000L
          automatic <- case$branch == "automatic"
          draws <- current("r_sph_car")(n, mu, case$rho, case$k,
                                          odd_trick = automatic, cubic = automatic)
          ref <- previous$r_sph_car(n, mu, case$rho, case$k,
                                    odd_trick = automatic, cubic = automatic)
          if (!identical(dim(draws), c(n, p)) || !identical(dim(ref), c(n, p)) ||
              any(abs(rowSums(draws^2) - 1) > 1e-12)) stop("Invalid cardioid sample.")
          for (gamma in gammas[c(1L, 3L, 4L)]) {
            distribution(drop(draws %*% gamma), drop(ref %*% gamma),
                         function(x) previous$p_proj_car_gamma(
                           pmax(-1, pmin(1, x)), case$rho, case$k, p, mu, gamma))
          }
          for (sample in list(draws, ref)) {
            z <- pmax(-1, pmin(1, drop(sample %*% mu)))
            qk <- drop(sphunif::Gegen_polyn(acos(z), case$k, p)) /
              drop(sphunif::Gegen_polyn(0, case$k, p))
            # Normalized Gegenbauer values are bounded by 1 in absolute value.
            if (abs(mean(qk) - case$rho / sphunif::d_p_k(p, case$k)) >
                sqrt(2 * log(2 / alpha) / n)) {
              stop("Cardioid Gegenbauer moment fails.")
            }
          }
        }
      }
      list(type = case$type, label = label, passed = TRUE, comparisons = comparisons)
    }, error = function(e) list(type = case$type, label = label, passed = FALSE,
                               comparisons = 0L, error = conditionMessage(e)))
  }

  cat(sprintf("Comparing current source with sphunif %s; %d cases on %d cores.\n",
              as.character(utils::packageVersion("sphunif")), length(cases), cores))
  started <- proc.time()[["elapsed"]]
  if (.Platform$OS.type == "windows") {
    cluster <- parallel::makePSOCKcluster(cores)
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    parallel::clusterExport(cluster, c("lib_paths", "cardioid_source", "cases", "alpha"),
                            envir = environment())
    parallel::clusterEvalQ(cluster, {
      .libPaths(lib_paths)
      loadNamespace("gofmetric")
      loadNamespace("sphunif")
      NULL
    })
    results <- parallel::parLapplyLB(cluster, seq_along(cases), check_case)
  } else {
    # Preload compiled namespaces once in the parent before forking.
    .libPaths(lib_paths)
    loadNamespace("gofmetric")
    loadNamespace("sphunif")
    results <- parallel::mclapply(seq_along(cases), check_case,
                                 mc.cores = cores, mc.set.seed = FALSE)
  }
  passed <- vapply(results, `[[`, logical(1), "passed")
  types <- vapply(results, `[[`, character(1), "type")
  for (type in unique(types)) {
    idx <- types == type
    cat(sprintf("%-24s %4d/%4d passed\n", type, sum(passed[idx]), sum(idx)))
  }
  cat(sprintf("%d/%d cases passed; %d numerical/distribution checks; %.1f s.\n",
              sum(passed), length(results),
              sum(vapply(results, `[[`, integer(1), "comparisons")),
              proc.time()[["elapsed"]] - started))
  if (any(!passed)) {
    for (result in results[!passed]) cat(result$label, ": ", result$error, "\n", sep = "")
    stop("Replacement diagnostic failed.", call. = FALSE)
  }
}

tryCatch(main(), error = function(e) {
  cat("FAIL: ", conditionMessage(e), "\n", sep = "", file = stderr())
  quit(status = 1L)
})
