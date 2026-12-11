# Extracted from test-api.R:112

# prequel ----------------------------------------------------------------------
x <- c(-2, -1, 0, 1, 2)
theta <- list(mu = 0, sigma = 1)
set.seed(41)
y <- rnorm(30)

# test -------------------------------------------------------------------------
set.seed(4)
for (p in c(2L, 4L)) {
    s <- rotasym::r_unif_sphere(10L, p = p)
    mu <- c(1, rep(0, p - 1L))
    for (bootstrap in c("fast", "reestimated")) {
      expect_error(gof_test(s, "cardioid", k = 2L, B = 2L,
                            bootstrap = bootstrap),
                   "S^2 sample with three columns", fixed = TRUE)
    }
    expect_error(gof_test(s, "cardioid", k = 2L, B = 2L,
                          theta = list(mu = mu, rho = 0.3)),
                 "S^2 sample with three columns", fixed = TRUE)
  }
