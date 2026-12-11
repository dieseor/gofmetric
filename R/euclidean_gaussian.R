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
  transformed <- score_mu
  index <- which(lower.tri(Sigma, diag = TRUE), arr.ind = TRUE)
  score_sigma <- vapply(seq_len(nrow(index)), function(k) {
    i <- index[k, 1L]
    j <- index[k, 2L]
    symmetry_factor <- if (i == j) 1 else 2
    0.5 * symmetry_factor * (
      transformed[, i] * transformed[, j] - Sigma_inv[i, j]
    )
  }, numeric(nrow(x)))
  if (is.null(dim(score_sigma))) {
    score_sigma <- matrix(score_sigma, nrow = nrow(x))
  }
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
gaussian_mle_influence_matrix_vech <- function(
  x,
  mu,
  Sigma,
  unknown_param = "both"
) {
  score <- gaussian_score_matrix_vech(x, mu, Sigma, unknown_param)
  information <- gaussian_fisher_information_vech(Sigma, unknown_param)
  score %*% solve(information)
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
# Work in Gaussian coordinates (ilr for compositions).
# Keep auxiliary data in the original space to evaluate distances.
gaussian_fast_prep <- function(
  spec,
  normalized,
  z,
  theta_hat,
  ks_coordinates,
  sample_aux,
  ks_prep = NULL,
  cvm_prep = NULL,
  control = list(),
  unknown_param = "both"
) {
  d <- length(theta_hat$mu)
  sigma_vech_hat <- vech(theta_hat$Sigma)

  par0 <- switch(
    unknown_param,
    mu = theta_hat$mu,
    sigma = sigma_vech_hat,
    both = c(theta_hat$mu, sigma_vech_hat)
  )

  # Score-MC is the default; quadrature only on explicit request.
  derivative_control <- fast_parse_deriv_control(
    control,
    default_method = "score_mc",
    default_mc_size = 10000L
  )
  # S_obs contains the Gaussian MLE influence for the free mean and covariance
  # coordinates. It already includes the inverse information applied to the
  # score, so the generic fast correction uses the identity for Vhat.
  S_obs <- gaussian_mle_influence_matrix_vech(
    z, theta_hat$mu, theta_hat$Sigma, unknown_param = unknown_param)
  Vhat <- diag(ncol(S_obs))

  if (identical(derivative_control$derivative_method, "quadrature")) {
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
    evaluator <- function(omega, thresholds) {
      result <- gaussian_ball_profile_quadrature(
        omega = omega,
        mu = theta_hat$mu,
        Sigma = theta_hat$Sigma,
        t_values = thresholds,
        control = control,
        spectral = spectral
      )
      result$derivative[, parameter_index, drop = FALSE]
    }
    return(prep_fast_quadrature_model(
      S_obs, Vhat, par0, "fitted_gaussian_influence_reparameterization",
      ks_prep, cvm_prep,
      ks_centers = if (is.null(ks_prep)) NULL else
        as.matrix(ks_coordinates(ks_prep$omega_grid)),
      data_centers = as.matrix(z),
      evaluator = evaluator
    ))
  }

  aux <- draw_derivative_sample(
    derivative_control$derivative_mc_seed,
    function() sample_aux(derivative_control$derivative_mc_size)
  )
  aux_sample <- aux$sample
  # Auxiliary scores estimate the profile derivative.
  Psi_aux <- gaussian_score_matrix_vech(aux$z, theta_hat$mu, theta_hat$Sigma,
                                        unknown_param = unknown_param)

  list(
    S_obs = S_obs,
    Vhat = Vhat,
    Psi_aux = Psi_aux,
    vhat_method = "fitted_gaussian_influence_reparameterization",
    vhat_diagnostics = fast_vhat_diagnostics(Vhat, par0, Psi_aux),
    derivative_mc_size = derivative_control$derivative_mc_size,
    derivative_mc_seed = derivative_control$derivative_mc_seed %||% NA_integer_,
    D = fast_score_mc_derivs(spec, aux_sample, normalized, ks_prep, control)
  )
}
# Model spec shared by the Gaussian models. `theta` is a fitted parameter.
# `gauss(theta)` gives the fit in the coordinates where the model is
# N(mu, Sigma), `coords(data)` the data in those coordinates and
# `point(omega, theta)` one center; `label` names the quadratic-form messages.
# `...` passes n_obs and observation_at for data that are not a matrix.
make_gaussian_spec <- function(name, label,
                               fit_theta, gauss, coords, point,
                               distance_matrix, normalize_data, fast_prepare,
                               ...) {
  new_model_spec(
    name = name,
    fit_theta = fit_theta,
    distance_matrix = distance_matrix,
    profile_eval = function(omega, t, theta, control = list()) {
      omega <- point(omega, theta, control)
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
    extras = list(
      sample_profile_matrix_eval = function(
        data,
        distance_matrix,
        theta,
        control = list()
      ) {
        # Profiles at the sample points, one row of thresholds per center
        g <- gauss(theta)
        z <- coords(data, control)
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
  )
}
