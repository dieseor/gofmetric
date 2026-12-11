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
gaussian_score_matrix_vech <- function(
  x,
  mu,
  Sigma,
  unknown_param = "both"
) {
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
  switch(
    unknown_param,
    mu = score_mu,
    sigma = score_sigma,
    both = cbind(score_mu, score_sigma)
  )
}
gaussian_fisher_information_vech <- function(
  Sigma,
  unknown_param = "both"
) {
  q <- nrow(Sigma)
  Sigma_inv <- solve(0.5 * (Sigma + t(Sigma)))
  D <- duplication_matrix(q)
  information_sigma <- 0.5 * crossprod(
    D,
    kronecker(Sigma_inv, Sigma_inv) %*% D
  )
  switch(
    unknown_param,
    mu = Sigma_inv,
    sigma = information_sigma,
    both = {
      output <- matrix(0, q + ncol(D), q + ncol(D))
      output[seq_len(q), seq_len(q)] <- Sigma_inv
      sigma_index <- q + seq_len(ncol(D))
      output[sigma_index, sigma_index] <- information_sigma
      output
    }
  )
}
# Fixed numerical settings; gof_test() only lets the user change, and
# validates, the Monte Carlo tolerance and batch size (control$quadform_control)
mvnormal_quadform_settings <- function(control = list()) {
  quadform <- control$quadform_control
  mc_abs_error <- quadform$mc_abs_error %||% 1e-4
  mc_batch_size <- quadform$mc_batch_size %||% 1000000L
  list(condition_threshold = 1e4, log_a0_threshold = log(.Machine$double.xmin),
       farebrother_eps = 1e-8, farebrother_maxit = 100000L,
       imhof_epsabs = 1e-8, imhof_epsrel = 1e-8, imhof_limit = 20000L,
       rescue_abserr = 1e-4, davies_acc = 1e-4, davies_lim = 200000L,
       mc_conf_level = 0.95, mc_abs_error = mc_abs_error,
       mc_batch_size = as.integer(mc_batch_size), mc_seed = 20260725L,
       mc_label = as.character(control$quadform_label %||%
                                 "unspecified MVN/LG profile")[1L])
}
# Work in Gaussian coordinates z (ilr for compositions), with the profile
# derivatives centered at the rows of `centers`. `sample_aux(n)` gives the
# auxiliary sample in the original space, to evaluate distances, and in z.
gaussian_fast_prep <- function(z, centers, theta_hat, sample_aux, control,
                               unknown_param) {
  d <- length(theta_hat$mu)
  # S_obs contains the Gaussian MLE influence for the free mean and covariance
  # coordinates. It already includes the inverse information applied to the
  # score, so the generic fast correction uses the identity for Vhat.
  S_obs <- gaussian_score_matrix_vech(z, theta_hat$mu, theta_hat$Sigma,
                                      unknown_param = unknown_param) %*%
    solve(gaussian_fisher_information_vech(theta_hat$Sigma,
                                           unknown_param = unknown_param))
  output <- list(S_obs = S_obs, Vhat = diag(ncol(S_obs)),
                 vhat_method = "fitted_gaussian_influence_reparameterization")

  # Score-MC is the default; quadrature only on explicit request.
  if (identical(control$derivative_method, "quadrature")) {
    parameter_index <- switch(
      unknown_param,
      mu = seq_len(d),
      sigma = d + seq_len(d * (d + 1L) / 2L),
      both = seq_len(d + d * (d + 1L) / 2L)
    )
    spectral <- list(
      values = theta_hat$eigenvalues_full,
      vectors = theta_hat$eigenvectors_full
    )
    output$derivative <- function(i, thresholds) {
      result <- gaussian_ball_profile_quadrature(
        omega = centers[i, ],
        mu = theta_hat$mu,
        Sigma = theta_hat$Sigma,
        t_values = thresholds,
        control = control,
        spectral = spectral
      )
      result$derivative[, parameter_index, drop = FALSE]
    }
    return(output)
  }

  aux <- draw_derivative_sample(control, 10000L, sample_aux)
  # Auxiliary scores estimate the profile derivative.
  output$Psi_aux <- gaussian_score_matrix_vech(
    aux$aux_sample$z, theta_hat$mu, theta_hat$Sigma,
    unknown_param = unknown_param)
  aux$aux_sample <- aux$aux_sample$sample
  c(output, aux)
}
# Model spec shared by the Gaussian models. `theta` is a fitted parameter.
# `gauss(theta)` gives the fit in the coordinates where the model is
# N(mu, Sigma), `coords(data)` the data in those coordinates and
# `point(omega, theta)` one center; `label` names the quadratic-form messages.
# `...` passes observation_at for data that are not a matrix.
make_gaussian_spec <- function(name, label,
                               fit_theta, gauss, coords, point,
                               distance_matrix, normalize_data, fast_prepare,
                               ...) {
  new_model_spec(
    name = name,
    fit_theta = fit_theta,
    distance_matrix = distance_matrix,
    profile_eval = function(omega, t, theta, control = list()) {
      omega <- point(omega, theta)
      g <- gauss(theta)
      drop(evaluate_mvnorm_profile(
        shift_matrix = matrix(g$mu - omega, nrow = 1L),
        t_matrix = matrix(as.numeric(t), nrow = 1L),
        eigenvalues_full = g$eigenvalues_full, eigenvectors_full = g$eigenvectors_full,
        positive_idx = g$positive_idx,
        control = mvnormal_quadform_with_label(control,
                                               paste(label, "distance profile"))
      ))
    },
    normalize_data = normalize_data,
    ...,
    sample_profile_matrix_eval = function(
      data,
      distance_matrix,
      theta,
      control = list()
    ) {
      # Profiles at the sample points, one row of thresholds per center
      g <- gauss(theta)
      z <- coords(data)
      shift_matrix <- matrix(rep(g$mu, each = nrow(z)), nrow = nrow(z),
                             ncol = length(g$mu)) - z
      evaluate_mvnorm_profile(
        shift_matrix = shift_matrix, t_matrix = distance_matrix,
        eigenvalues_full = g$eigenvalues_full,
        eigenvectors_full = g$eigenvectors_full,
        positive_idx = g$positive_idx,
        control = mvnormal_quadform_with_label(
          control, paste(label, "sample distance-profile grid")))
    },
    fast_multiplier_prepare = fast_prepare
  )
}
