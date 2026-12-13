det_unit <- function(x) x / sqrt(sum(x^2))

# Point of H^q at distance chi from the vertex (1, 0, ..., 0), in the direction
# of angle in the plane of the first two spatial coordinates.
hyperboloid_point <- function(chi, angle = 0, q = 2L) {
  spatial <- rep.int(0, q)
  spatial[[1L]] <- sinh(chi) * cos(angle)
  if (q >= 2L) spatial[[2L]] <- sinh(chi) * sin(angle)
  c(cosh(chi), spatial)
}

test_that("HvMF Fisher information equals the negative Hessian in H2", {
  skip_if_not_installed("numDeriv")
  xi <- 20 * hyperboloid_point(0.45, -0.25)
  log_normalizer <- function(value) {
    kappa <- sqrt(value[1L]^2 - sum(value[-1L]^2))
    kappa + log(kappa) - log(2 * pi)
  }
  expect_equal(-numDeriv::hessian(log_normalizer, xi),
               hvmf_canonical_information(xi), tolerance = 1e-8)
})

test_that("directional quadrature stays finite in high dimension and concentration", {
  vmf <- vmf_profile_and_deriv_xi(
    det_unit(c(0.8, 0.6, numeric(8))), c(10, numeric(9)),
    c(0.3, 0.8, 1.4), "geodesic", 4097L
  )
  expect_true(all(is.finite(c(vmf$F, vmf$derivative))))

  hvmf <- hvmf_profile_and_deriv_xi(
    hyperboloid_point(0.6, 0.2), c(200, 0, 0), c(0.3, 0.7, 1.1), 4097L
  )
  expect_true(all(is.finite(c(hvmf$F, hvmf$derivative))))
  expect_true(all(hvmf$F >= 0 & hvmf$F <= 1))
})

test_that("cardioid fast score matches finite differences of the log density", {
  set.seed(3)
  x <- rotasym::r_unif_sphere(25L, p = 3L)
  mu <- c(0.3, -0.5, 0.8) / sqrt(0.98)
  local_mocked_bindings(prep_fast_score_model = function(data, control,
                                                         score_matrix_fn, ...) {
    list(score = score_matrix_fn)
  }, .package = "gofmetric")
  for (k in 1:6) {
    for (rho in if (k %% 2L == 0L) c(-0.45, 0.45) else 0.45) {
      spec <- make_cardioid_spec(k, distance_type = "geodesic")
      prep <- spec$fast_multiplier_prepare(x, list(mu = mu, rho = rho, k = k),
                                           list())
      # Tangent coordinates of mu and rho
      par0 <- c(0, 0, rho)
      # mu moves along the tangent basis and is projected back to the sphere
      basis <- orthonormal_complement(mu)
      loglik <- function(par) {
        u <- mu + drop(basis %*% par[1:2])
        cardioid_log_density(x, u / sqrt(sum(u^2)), par[[3L]], k)
      }
      h <- 1e-6
      numeric_score <- sapply(1:3, function(j) {
        e <- replace(numeric(3L), j, h)
        (loglik(par0 + e) - loglik(par0 - e)) / (2 * h)
      })
      expect_equal(unname(prep$score(x)), numeric_score,
                   tolerance = 1e-7)
    }
  }
})

test_that("isotropic Gaussian statistics and p-values are invariant to the data scale", {
  set.seed(3)
  x <- matrix(rnorm(150L), 50L) %*% matrix(c(1, .3, .2, 0, 1, .4, 0, 0, 1), 3L)
  run <- function(scale) {
    gof_test(scale * x, "normal_sigma_Id", B = 19L, seed = 1L)$inference
  }
  reference <- run(1)
  for (scale in c(1e-6, 1e6)) {
    scaled <- run(scale)
    for (name in c("ks", "cvm")) {
      expect_equal(scaled[[name]]$observed, reference[[name]]$observed,
                   tolerance = 1e-8)
      expect_identical(scaled[[name]]$p_value, reference[[name]]$p_value)
    }
  }
})
