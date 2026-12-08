test_that("fast and reestimated bootstraps share the observed statistics", {
  set.seed(2328)
  x <- normalize_vmf_data(rotasym::r_vMF(24, mu = c(0, 0, 1), kappa = 2.5))
  run <- function(bootstrap, control) {
    gof_test(x, "vmf", B = 4L, seed = 2329L, distance_type = "geodesic",
             bootstrap = bootstrap,
             control = c(list(bootstrap_chunk_size = 2L), control))
  }
  fast <- run("fast", list(derivative_method = "quadrature"))
  slow <- run("reestimated", list())
  expect_equal(fast$inference$ks$observed, slow$inference$ks$observed,
               tolerance = 1e-12)
  expect_equal(fast$inference$cvm$observed, slow$inference$cvm$observed,
               tolerance = 1e-12)
  expect_true(all(is.finite(unlist(fast$bootstrap$statistics))))
  expect_true(all(is.finite(unlist(slow$bootstrap$statistics))))
})

test_that("additional supported models run through the fast multiplier branch", {
  set.seed(204)

  x_hvmf <- rhvmf_polar(12, mu = c(cosh(0.35), sinh(0.35), 0), kappa = 3)
  ks_grid_hvmf <- list(omega_grid = x_hvmf[1:3, , drop = FALSE],
                       t_grid = c(0.3, 0.8))
  result_hvmf <- gof_test(h0 = "hvmf", data = x_hvmf,
                          null = list(type = "composite"), statistics = "ks",
                          ks_grid = ks_grid_hvmf, B = 3, seed = 10, n_cores = 1,
                          control = list(derivative_method = "quadrature"),
                          bootstrap = "fast")
  expect_identical(result_hvmf$bootstrap$used, "fast")
  expect_true(all(is.finite(result_hvmf$bootstrap$statistics$ks)))

  x_sc <- r_sph_small_circle(12, mu = c(0, 0, 1), kappa = 8, nu = 0.3)
  result_sc <- gof_test(
    h0 = "small_circle", data = x_sc, null = list(type = "composite"),
    statistics = "ks",
    ks_grid = list(omega_grid = sphere_lattice(4), t_grid = c(0.5, 1)), B = 3,
    seed = 12, n_cores = 1, distance_type = "geodesic",
    control = list(derivative_mc_size = 600L, derivative_mc_seed = 13L),
    bootstrap = "fast")
  expect_identical(result_sc$bootstrap$used, "fast")
  expect_true(all(is.finite(result_sc$bootstrap$statistics$ks)))
})

test_that("fast multiplier defaults to Vhat from the auxiliary score outer product", {
  x <- c(-1.4, -0.2, 0.1, 1.0, 1.8, 2.4)
  spec <- make_normal_spec(unknown_param = "both")
  theta_hat <- spec$fit_theta(data = x, weights = NULL,
                              null = list(type = "composite"), control = list())
  par0 <- c(theta_hat$mu, log(theta_hat$sigma))

  score_matrix_fn <- function(sample, par) {
    mu <- par[[1L]]
    sigma <- exp(par[[2L]])
    cbind((sample - mu) / sigma^2, -1 + ((sample - mu)^2) / sigma^2)
  }

  sample_fn <- function(n_aux, par) {
    stats::rnorm(n_aux, mean = par[[1L]], sd = exp(par[[2L]]))
  }

  ks_grid <- list(omega_grid = seq(-1, 1, length.out = 2), t_grid = c(0.5, 1))
  ks_prep <- prepare_ks_observed_data(x, spec, theta_hat, ks_grid)
  prep <- prepare_fast_multiplier_score_model(
    spec = spec,
    data = x,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = NULL,
    control = list(derivative_mc_size = 2000L, derivative_mc_seed = 901L),
    par0 = par0,
    score_matrix_fn = score_matrix_fn,
    sample_fn = sample_fn
  )

  expect_identical(prep$vhat_method, "score_outer_product")
  expect_equal(prep$Vhat, crossprod(prep$Psi_aux) / nrow(prep$Psi_aux),
               tolerance = 1e-12)
  expect_equal(dim(prep$S_obs), c(length(x), 2))
  expect_equal(dim(prep$Psi_aux), c(2000, 2))
  expect_equal(dim(prep$Vhat), c(2, 2))
  expect_equal(dim(prep$D_ks),
               c(length(ks_grid$omega_grid) * length(ks_grid$t_grid), 2))
  expect_lt(prep$vhat_diagnostics$score_mean_aux_norm, 0.12)
  expect_gt(min(prep$vhat_diagnostics$Vhat_eigenvalues), 0)
})

test_that("an interior singular Vhat still errors instead of falling back", {
  x <- c(-1.4, -0.2, 0.1, 1.0, 1.8, 2.4)
  spec <- make_normal_spec(unknown_param = "both")
  theta_hat <- spec$fit_theta(data = x, weights = NULL,
                              null = list(type = "composite"), control = list())
  par0 <- c(theta_hat$mu, log(theta_hat$sigma))

  score_matrix_fn <- function(sample, par) {
    mu <- par[[1L]]
    sigma <- exp(par[[2L]])
    cbind((sample - mu) / sigma^2, -1 + ((sample - mu)^2) / sigma^2)
  }

  sample_fn <- function(n_aux, par) {
    stats::rnorm(n_aux, mean = par[[1L]], sd = exp(par[[2L]]))
  }

  expect_error(
    prepare_fast_multiplier_score_model(
      spec = spec,
      data = x,
      theta_hat = theta_hat,
      ks_prep = NULL,
      cvm_prep = NULL,
      control = list(derivative_mc_size = 400L, derivative_mc_seed = 79L),
      par0 = par0,
      score_matrix_fn = score_matrix_fn,
      sample_fn = sample_fn,
      vhat_fn = function(data, par0, S_obs, aux_sample, Psi_aux) {
        matrix(c(1, 1, 1, 1), nrow = 2)
      }
    ),
    "singular or indefinite `Vhat`"
  )
})

test_that("fast bootstrap chunking preserves fast multiplier results", {
  x <- rotasym::r_vMF(12, mu = c(1, 0, 0), kappa = 2)
  ks_grid <- make_sample_unique_distance_ks_grid()

  result_full <- gof_test(h0 = "vmf", data = x, null = list(type = "composite"),
                          statistics = c("ks", "cvm"), ks_grid = ks_grid,
                          B = 12, seed = 81, n_cores = 1,
                          control = list(derivative_method = "quadrature"),
                          bootstrap = "fast")

  result_chunked <- gof_test(
    h0 = "vmf", data = x, null = list(type = "composite"),
    statistics = c("ks", "cvm"), ks_grid = ks_grid, B = 12, seed = 81,
    n_cores = 1,
    control = list(derivative_method = "quadrature", bootstrap_chunk_size = 5L),
    bootstrap = "fast")

  expect_equal(result_full$bootstrap$statistics$ks,
               result_chunked$bootstrap$statistics$ks, tolerance = 1e-12)
  expect_equal(result_full$bootstrap$statistics$cvm,
               result_chunked$bootstrap$statistics$cvm, tolerance = 1e-12)
  expect_equal(result_full$inference$ks$p_value,
               result_chunked$inference$ks$p_value, tolerance = 1e-12)
  expect_equal(result_full$inference$cvm$p_value,
               result_chunked$inference$cvm$p_value, tolerance = 1e-12)
})

test_that("dense fast CvM H cache estimate matches the stored blocks", {
  # 128 MiB exactly
  expect_identical(resolve_fast_cvm_h_cache(256L)$bytes, 8 * 256^3)
  expect_true(resolve_fast_cvm_h_cache(256L)$enabled)
  expect_false(resolve_fast_cvm_h_cache(257L)$enabled)
  set.seed(1L)
  n <- 10L
  H <- prepare_fast_cvm_H_blocks(
    S_obs = matrix(rnorm(2 * n), n), Vhat = diag(2),
    D_cvm = matrix(rnorm(2 * n * n), n * n),
    observed_distance_matrix = as.matrix(dist(rnorm(n))))
  expect_identical(8 * sum(lengths(H)), resolve_fast_cvm_h_cache(n)$bytes)
})
