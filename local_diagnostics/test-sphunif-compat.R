test_that("Gegenbauer values retain the sphunif matrix interface and values", {
  skip_if_not_installed("sphunif")
  reference <- getExportedValue("sphunif", "Gegen_polyn")
  set.seed(713)
  theta <- c(0, pi, seq(0, pi, length.out = 301), runif(300, 0, pi))
  orders <- c(0:30, 50L, 75L, 10L, 0L)

  for (p in c(2L, 3L, 4L, 5L, 7L, 10L, 20L)) {
    observed <- Gegen_polyn(theta, orders, p)
    expected <- reference(theta, orders, p)
    expect_identical(dim(observed), dim(expected))
    expect_lt(max(abs(observed - expected) / pmax(1, abs(expected))), 2e-10)
    expect_identical(dim(Gegen_polyn(0, 0, p)), c(1L, 1L))
    expect_identical(dim(Gegen_polyn(theta[1:2], 2L, p)), c(1L, 2L))
    theta_matrix <- matrix(c(0, pi / 4, pi / 2, pi), 2L, 2L)
    expect_equal(Gegen_polyn(theta_matrix, 2L, p),
                 reference(theta_matrix, 2L, p), tolerance = 2e-13)
  }
  expect_equal(Gegen_polyn(theta, orders, 2L), cos(orders %o% theta), tolerance = 1e-14)
})

test_that("uniform spherical projection CDF agrees at interior and boundary points", {
  skip_if_not_installed("sphunif")
  reference <- getExportedValue("sphunif", "p_proj_unif")
  set.seed(714)
  x <- c(-Inf, -2, -1, seq(-1, 1, length.out = 501),
         runif(300, -1, 1), 1, 2, Inf, NA_real_, NaN)
  for (p in c(2L, 3L, 4L, 5L, 6L, 8L, 15L, 30L)) {
    observed <- p_proj_unif(x, p)
    expected <- reference(x, p)
    expect_identical(dim(observed), dim(expected))
    expect_equal(observed, expected, tolerance = 2e-13)
    expect_identical(dim(p_proj_unif(numeric(), p)), c(0L, 1L))
  }
})

test_that("uniform spherical projection sampling is reproducible and distributed correctly", {
  skip_if_not_installed("sphunif")
  reference <- getExportedValue("sphunif", "r_proj_unif")
  expect_identical(r_proj_unif(0L, 3L), numeric())
  for (p in c(2L, 3L, 4L, 7L, 15L)) {
    set.seed(715 + p)
    observed <- r_proj_unif(8000L, p)
    set.seed(715 + p)
    expected <- reference(8000L, p)
    expect_lt(unname(stats::ks.test(observed, expected)$statistic), 0.04)
    set.seed(715 + p)
    expect_identical(r_proj_unif(8000L, p), observed)
    expect_length(observed, 8000L)
    expect_true(all(abs(observed) <= 1))
    expect_lt(abs(mean(observed)), 0.03)
    expect_lt(abs(var(observed) - 1 / p), 0.025)
  }
})

test_that("internal HBE agrees with sphunif across central and noncentral sums", {
  skip_if_not_installed("sphunif")
  reference <- getExportedValue("sphunif", "p_wschisq")
  set.seed(716)
  for (n_terms in c(1L, 2L, 3L, 6L)) {
    for (replicate in seq_len(20L)) {
      weights <- exp(runif(n_terms, log(0.1), log(5)))
      dfs <- runif(n_terms, 0.5, 10)
      ncps <- if (replicate %% 2L) rep(0, n_terms) else runif(n_terms, 0, 6)
      mean_q <- sum(weights * (dfs + ncps))
      sd_q <- sqrt(2 * sum(weights^2 * (dfs + 2 * ncps)))
      x <- c(-2, 0, mean_q + sd_q * c(-4, -2, -1, 0, 1, 2, 4))
      observed <- mvnormal_quadform_hbe(x, weights, dfs, ncps)
      expected <- reference(x, weights, dfs, ncps, method = "HBE")
      expect_equal(observed, expected, tolerance = 2e-12)
      if (n_terms > 1L) {
        expect_equal(observed,
                     reference(x, weights, dfs, ncps, method = "HBE",
                               exact_chisq = FALSE), tolerance = 2e-12)
      }
    }
  }
  expect_equal(mvnormal_quadform_hbe(c(0, 2, 8), c(2, 2), c(1, 3), c(0, 2)),
               reference(c(0, 2, 8), c(2, 2), c(1, 3), c(0, 2), method = "HBE"),
               tolerance = 2e-12)
})

test_that("cardioid density, projected CDF and sampling retain reference behavior", {
  skip_if_not_installed("sphunif")
  gegen_reference <- getExportedValue("sphunif", "Gegen_polyn")
  cdf_reference <- getExportedValue("sphunif", "p_proj_unif")
  dim_reference <- getExportedValue("sphunif", "d_p_k")
  set.seed(717)
  for (p in c(2L, 3L, 5L)) {
    mu <- c(1, rep(0, p - 1L))
    x <- rotasym::r_unif_sphere(35L, p)
    z <- drop(x %*% mu)
    for (k in c(1L, 2L, 3L, 5L)) {
      rho <- 0.4
      c1 <- drop(gegen_reference(0, k, p))
      density <- (1 + rho * gegen_reference(acos(x %*% mu), k, p) / c1) /
        rotasym::w_p(p)
      expect_equal(d_sph_car(x, mu, rho, k), density, tolerance = 2e-12)

      cdf <- drop(cdf_reference(z, p))
      lambda <- rho * rotasym::w_p(p - 1L) / rotasym::w_p(p) / c1
      if (p == 2L) {
        correction <- sin(k * acos(z)) / k
      } else {
        correction <- (p - 2) / (k * (k + p - 2)) *
          drop(gegen_reference(acos(z), k - 1L, p + 2L)) *
          (1 - z^2)^((p - 1) / 2)
      }
      expect_equal(p_proj_car_gamma(z, rho, k, p, mu, mu),
                   pmax(pmin(cdf - lambda * correction, 1), 0),
                   tolerance = 2e-12)

      sample <- r_sph_car(4000L, mu, rho, k)
      qk <- drop(gegen_reference(acos(drop(sample %*% mu)), k, p)) / c1
      expect_identical(dim(sample), c(4000L, p))
      expect_lt(abs(mean(qk) - rho / dim_reference(p, k)), 0.04)
    }
  }
})
