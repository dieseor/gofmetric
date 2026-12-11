vech <- function(mat) {
  mat <- as.matrix(mat)
  mat[lower.tri(mat, diag = TRUE)]
}
duplication_matrix <- function(dim_size) {
  template <- matrix(0, dim_size, dim_size)
  index <- which(lower.tri(template, diag = TRUE), arr.ind = TRUE)
  D <- matrix(0, nrow = dim_size^2, ncol = nrow(index))
  for (column in seq_len(nrow(index))) {
    i <- index[column, 1L]
    j <- index[column, 2L]
    D[i + (j - 1L) * dim_size, column] <- 1
    if (i != j) D[j + (i - 1L) * dim_size, column] <- 1
  }
  D
}
# Scores and Fisher information in (mu, vech(Sigma))
gaussian_score_matrix_vech <- function(x, mu, Sigma) {
  Sigma_inv <- solve(0.5 * (Sigma + t(Sigma)))
  centered <- sweep(x, 2L, mu, FUN = "-")
  score_mu <- centered %*% Sigma_inv
  # Column (i, j) of vech: 0.5 * (s_i s_j - Sigma_inv[i, j]), doubled off the
  # diagonal (the factor 0.5 or 1 is exact).
  index <- which(lower.tri(Sigma, diag = TRUE), arr.ind = TRUE)
  score_sigma <- sweep(
    sweep(score_mu[, index[, 1L], drop = FALSE] *
            score_mu[, index[, 2L], drop = FALSE], 2L, Sigma_inv[index]),
    2L, 0.5 * vech(2 - diag(nrow(Sigma))), FUN = "*"
  )
  cbind(score_mu, score_sigma)
}
gaussian_fisher_information_vech <- function(Sigma) {
  q <- nrow(Sigma)
  Sigma_inv <- solve(0.5 * (Sigma + t(Sigma)))
  D <- duplication_matrix(q)
  output <- matrix(0, q + ncol(D), q + ncol(D))
  output[seq_len(q), seq_len(q)] <- Sigma_inv
  output[-seq_len(q), -seq_len(q)] <- 0.5 * crossprod(
    D,
    kronecker(Sigma_inv, Sigma_inv) %*% D
  )
  output
}
# Scores at the rows of z and Fisher information of N(mu, Sigma) in a
# parameter with mean Jacobian M (one column per parameter) and covariance
# derivatives dSigma (one matrix per parameter), all fields of g
restricted_gaussian_score <- function(z, g) {
  Sigma_inv <- solve(g$Sigma)
  w <- sweep(z, 2L, g$mu) %*% Sigma_inv
  score <- w %*% g$M
  for (k in seq_along(g$dSigma)) {
    score[, k] <- score[, k] + 0.5 * (rowSums((w %*% g$dSigma[[k]]) * w) -
                                        sum(Sigma_inv * g$dSigma[[k]]))
  }
  score
}
restricted_gaussian_information <- function(g) {
  Sigma_inv <- solve(g$Sigma)
  K <- lapply(g$dSigma, function(D) Sigma_inv %*% D)
  information <- crossprod(g$M, Sigma_inv %*% g$M)
  for (k in seq_along(K)) for (l in seq_along(K)) {
    information[k, l] <- information[k, l] + 0.5 * sum(K[[k]] * t(K[[l]]))
  }
  information
}
# Score Monte Carlo of the restricted Gaussian g, with its Fisher information
# as Vhat, in the coordinates z = coords(x) of the data x = from_gauss(z)
prep_restricted_gaussian_fast <- function(data, g, control, vhat_method,
                                          mc_size = 10000L, coords = identity,
                                          from_gauss = identity) {
  prep_fast_score_model(
    data, control, function(x) restricted_gaussian_score(coords(x), g),
    function(n) from_gauss(mvtnorm::rmvnorm(n, g$mu, g$Sigma)),
    Vhat = restricted_gaussian_information(g), vhat_method = vhat_method,
    default_mc_size = mc_size
  )
}
# Model spec shared by the Gaussian models. `gauss(theta)` gives the fit in
# the coordinates where the model is N(mu, Sigma), `coords(data)` the data in
# those coordinates, `from_gauss` maps them back and `centers(data)` gives the
# centers of the profile derivatives. The fast bootstrap estimates the mean
# and covariance coordinates in `unknown_param`. `...` passes other hooks.
make_gaussian_spec <- function(name, fit_theta, unknown_param = "both",
                               gauss = identity,
                               coords = normalize_mvnormal_data,
                               from_gauss = identity, centers = coords,
                               normalize_data = normalize_mvnormal_data, ...) {
  new_model_spec(
    name = name,
    fit_theta = fit_theta,
    distance_matrix = function(data, omega, control = list()) {
      cpp_euclidean_distance_matrix(coords(data), coords(omega))
    },
    profile_eval = function(omega, t, theta, control = list()) {
      g <- gauss(theta)
      drop(evaluate_mvnorm_profile(matrix(g$mu - coords(omega)[1L, ], 1L),
                                   matrix(t, 1L), g, control))
    },
    normalize_data = normalize_data,
    ...,
    sample_profile_matrix_eval = function(data, distance_matrix, theta,
                                          control) {
      # Profiles at the sample points, one row of thresholds per center
      g <- gauss(theta)
      evaluate_mvnorm_profile(t(g$mu - t(coords(data))), distance_matrix, g,
                              control)
    },
    fast_multiplier_prepare = function(data, theta_hat, control) {
      g <- gauss(theta_hat)
      d <- length(g$mu)
      free <- switch(unknown_param, mu = seq_len(d),
                     sigma = d + seq_len(d * (d + 1L) / 2L),
                     both = seq_len(d + d * (d + 1L) / 2L))
      score <- function(z) {
        gaussian_score_matrix_vech(z, g$mu, g$Sigma)[, free, drop = FALSE]
      }
      # S_obs contains the Gaussian MLE influence for the free mean and
      # covariance coordinates. It already includes the inverse information
      # applied to the score, so the generic fast correction uses the
      # identity for Vhat.
      information <- gaussian_fisher_information_vech(g$Sigma)
      S_obs <- score(coords(data)) %*% solve(information[free, free,
                                                         drop = FALSE])
      output <- list(
        S_obs = S_obs, Vhat = diag(ncol(S_obs)),
        vhat_method = "fitted_gaussian_influence_reparameterization")

      # Score-MC is the default; quadrature only on explicit request.
      if (identical(control$derivative_method, "quadrature")) {
        z <- centers(data)
        spectral <- list(values = g$eigenvalues_full,
                         vectors = g$eigenvectors_full)
        output$derivative <- function(i, thresholds) {
          gaussian_ball_profile_quadrature(
            z[i, ], g$mu, g$Sigma, thresholds, control, spectral
          )$derivative[, free, drop = FALSE]
        }
        return(output)
      }

      aux <- draw_derivative_sample(control, 10000L, function(n) {
        from_gauss(mvtnorm::rmvnorm(n, g$mu, g$Sigma))
      })
      # Auxiliary scores estimate the profile derivative.
      c(output, list(Psi_aux = score(coords(aux$aux_sample))), aux)
    }
  )
}
