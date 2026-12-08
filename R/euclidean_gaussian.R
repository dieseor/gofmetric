vech <- function(mat) {
  mat <- as.matrix(mat)
  mat[lower.tri(mat, diag = TRUE)]
}
duplication_matrix <- function(dim_size) {
  dim_size <- as.integer(dim_size)
  if (length(dim_size) != 1L || !is.finite(dim_size) || dim_size < 1L) {
    stop("dim_size must be a positive integer.")
  }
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
gaussian_score_matrix_vech <- function(x, mu, Sigma, unknown_param = "both") {
  x <- as.matrix(x)
  mu <- as.numeric(mu)
  Sigma <- as.matrix(Sigma)
  q <- length(mu)
  if (ncol(x) != q || !identical(dim(Sigma), c(q, q)) ||
      any(!is.finite(c(x, mu, Sigma)))) {
    stop("Gaussian score inputs have incompatible dimensions or non-finite ",
         "values.")
  }
  unknown_param <- tolower(as.character(unknown_param %||% "both"))
  if (!unknown_param %in% c("mu", "sigma", "both")) {
    stop("Unsupported Gaussian unknown-parameter specification.")
  }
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
  switch(unknown_param, mu = score_mu, sigma = score_sigma,
         both = cbind(score_mu, score_sigma))
}
gaussian_fisher_information_vech <- function(Sigma, unknown_param = "both") {
  Sigma <- as.matrix(Sigma)
  q <- nrow(Sigma)
  if (!identical(dim(Sigma), c(q, q)) || any(!is.finite(Sigma))) {
    stop("Sigma must be a finite square matrix.")
  }
  unknown_param <- tolower(as.character(unknown_param %||% "both"))
  if (!unknown_param %in% c("mu", "sigma", "both")) {
    stop("Unsupported Gaussian unknown-parameter specification.")
  }
  Sigma_inv <- solve(0.5 * (Sigma + t(Sigma)))
  D <- duplication_matrix(q)
  information_sigma <- 0.5 * crossprod(D, kronecker(Sigma_inv, Sigma_inv) %*% D)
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
gaussian_mle_influence_matrix_vech <- function(x, mu, Sigma,
                                               unknown_param = "both") {
  score <- gaussian_score_matrix_vech(x, mu, Sigma, unknown_param)
  information <- gaussian_fisher_information_vech(Sigma, unknown_param)
  score %*% solve(information)
}
# Fixed numerical settings; gof_test() only lets the user change the Monte Carlo
# tolerance and batch size (control$quadform_control)
mvnormal_quadform_settings <- function(control = list()) {
  mc_abs_error <- control$mvnormal_quadform_mc_abs_error %||% 1e-4
  if (!is_finite_numeric_scalar(mc_abs_error) || mc_abs_error <= 0) {
    stop("mvnormal_quadform_mc_abs_error must be a finite number in (0, Inf).",
         call. = FALSE)
  }
  mc_batch_size <- control$mvnormal_quadform_mc_batch_size %||% 1000000L
  check_integer_argument(mc_batch_size, "mvnormal_quadform_mc_batch_size")
  list(condition_threshold = 1e4, log_a0_threshold = log(.Machine$double.xmin),
       farebrother_eps = 1e-8, farebrother_maxit = 100000L,
       imhof_epsabs = 1e-8, imhof_epsrel = 1e-8, imhof_limit = 20000L,
       rescue_abserr = 1e-4, davies_acc = 1e-4, davies_lim = 200000L,
       mc_conf_level = 0.95, mc_abs_error = mc_abs_error,
       mc_batch_size = as.integer(mc_batch_size), mc_seed = 20260725L,
       mc_label = as.character(control$mvnormal_quadform_mc_label %||%
                                 "unspecified MVN/LG profile")[1L])
}
# Work in Gaussian coordinates (ilr for compositions).
# Keep auxiliary data in the original space to evaluate distances.
gaussian_fast_prep <- function(spec, normalized, z, theta_hat, ks_coordinates,
                               sample_aux, ks_prep = NULL, cvm_prep = NULL,
                               control = list(), unknown_param = "both") {
  d <- length(theta_hat$mu)
  sigma_vech_hat <- vech(theta_hat$Sigma)
  unknown_param <- tolower(as.character(unknown_param %||% "both"))

  if (!unknown_param %in% c("mu", "sigma", "both")) {
    stop("Unsupported unknown_param for the fast Gaussian multiplier ",
         "bootstrap.")
  }

  par0 <- switch(unknown_param, mu = theta_hat$mu, sigma = sigma_vech_hat,
                 both = c(theta_hat$mu, sigma_vech_hat))

  # Score-MC is the default; quadrature only on explicit request.
  derivative_control <- fast_parse_deriv_control(control,
                                                 default_method = "score_mc",
                                                 default_mc_size = 10000L)
  # The observed influence already includes the inverse information matrix.
  S_obs <- gaussian_mle_influence_matrix_vech(
    z, theta_hat$mu, theta_hat$Sigma, unknown_param = unknown_param)
  Vhat <- diag(ncol(S_obs))

  if (identical(derivative_control$derivative_method, "quadrature")) {
    parameter_index <- switch(unknown_param, mu = seq_len(d),
                              sigma = d + seq_len(d * (d + 1L) / 2L),
                              both = seq_len(d + d * (d + 1L) / 2L))
    spectral <- list(values = theta_hat$eigenvalues_full,
                     vectors = theta_hat$eigenvectors_full)
    evaluator <- function(omega, thresholds) {
      result <- gaussian_ball_profile_quadrature(omega = omega,
                                                 mu = theta_hat$mu,
                                                 Sigma = theta_hat$Sigma,
                                                 t_values = thresholds,
                                                 control = control,
                                                 spectral = spectral)
      result$derivative[, parameter_index, drop = FALSE]
    }
    tables <- stack_deterministic_profile_derivs(
      ks_prep, cvm_prep,
      ks_centers = if (is.null(ks_prep)) NULL else
        as.matrix(ks_coordinates(ks_prep$omega_grid)),
      data_centers = as.matrix(z),
      evaluator = evaluator
    )
    vhat_diagnostics <- fast_deterministic_vhat_diagnostics(S_obs = S_obs, Vhat = Vhat,
                                                     par0 = par0)
    return(list(
      S_obs = S_obs,
      Vhat = Vhat,
      Psi_aux = matrix(numeric(0), nrow = 0L, ncol = ncol(S_obs)),
      vhat_method = "fitted_gaussian_influence_reparameterization",
      vhat_diagnostics = vhat_diagnostics,
      derivative_method = "quadrature",
      derivative_mc_size = NA_integer_,
      derivative_mc_seed = NA_integer_,
      D_ks = tables$D_ks,
      D_cvm = tables$D_cvm
    ))
  }

  if (!is.null(derivative_control$derivative_mc_seed)) {
    restore_rng <- save_rng_state()
    on.exit(restore_rng(), add = TRUE)
    set.seed(derivative_control$derivative_mc_seed)
  }
  aux <- sample_aux(derivative_control$derivative_mc_size)
  aux_sample <- aux$sample
  # Auxiliary scores estimate the profile derivative.
  Psi_aux <- gaussian_score_matrix_vech(aux$z, theta_hat$mu, theta_hat$Sigma,
                                        unknown_param = unknown_param)
  vhat_diagnostics <- fast_vhat_diagnostics(S_obs = S_obs, Psi_aux = Psi_aux,
                                     Vhat = Vhat, par0 = par0)

  D_ks <- fast_D_ks(spec = spec, aux_sample = aux_sample, Psi_aux = Psi_aux,
                    ks_prep = ks_prep, control = control)
  D_cvm <- fast_reuse_sample_ks_deriv_for_cvm(D_ks, cvm_prep)
  if (is.null(D_cvm)) {
    D_cvm <- fast_D_cvm(spec = spec, aux_sample = aux_sample,
                        data = normalized, cvm_prep = cvm_prep,
                        control = control)
  }

  list(
    S_obs = S_obs,
    Vhat = Vhat,
    Psi_aux = Psi_aux,
    vhat_method = "fitted_gaussian_influence_reparameterization",
    vhat_diagnostics = vhat_diagnostics,
    derivative_method = derivative_control$derivative_method,
    derivative_mc_size = derivative_control$derivative_mc_size,
    derivative_mc_seed = if (is.null(derivative_control$derivative_mc_seed)) NA_integer_ else derivative_control$derivative_mc_seed,
    D_ks = D_ks,
    D_cvm = D_cvm
  )
}
# Model spec shared by the Gaussian models. `gauss(theta)` gives the fit in the
# coordinates where the model is N(mu, Sigma), `coords(data)` the data in those
# coordinates and `point(omega, theta)` one center; `label` names the
# quadratic-form
# messages. The remaining arguments are the model's own data handling.
make_gaussian_spec <- function(name, label,
                               fit_theta, normalize_theta, gauss, coords, point,
                               distance_matrix, normalize_data, n_obs,
                               observation_at, fast_prepare, extras = list()) {
  use_quadrature <- function(control) {
    derivative_method <-
      tolower(as.character(control$derivative_method %||% ""))
    isTRUE(control$.gof_gaussian_profile_quadrature) ||
      derivative_method %in% c("quadrature", "auto")
  }
  spectral <- function(g) list(values = g$eigenvalues_full,
                               vectors = g$eigenvectors_full)
  # Profiles at the rows of `z`, with one row of thresholds per center.
  profile_rows <- function(z, t_matrix, g, control, what) {
    shift_matrix <-
      matrix(rep(g$mu, each = nrow(z)), nrow = nrow(z), ncol = length(g$mu)) - z
    if (use_quadrature(control)) {
      return(t(vapply(seq_len(nrow(z)), function(i) {
        gaussian_ball_profile_quadrature(
          omega = z[i, ], mu = g$mu, Sigma = g$Sigma, t_values = t_matrix[i, ],
          control = control, spectral = spectral(g), compute_derivative = FALSE
        )$F
      }, numeric(ncol(t_matrix)))))
    }
    evaluate_mvnorm_profile_matrix(
      shift_matrix = shift_matrix, t_matrix = t_matrix,
      eigenvalues_full = g$eigenvalues_full,
      eigenvectors_full = g$eigenvectors_full, positive_idx = g$positive_idx,
      control = mvnormal_quadform_with_label(control, paste(label, what)))
  }
  new_model_spec(
    name = name,
    fit_theta = fit_theta,
    distance_matrix = distance_matrix,
    profile_eval = function(omega, t, theta, control = list()) {
      theta <- normalize_theta(theta, control = control)
      omega <- point(omega, theta, control)
      g <- gauss(theta)
      if (use_quadrature(control)) {
        return(gaussian_ball_profile_quadrature(
          omega = omega, mu = g$mu, Sigma = g$Sigma, t_values = as.numeric(t),
          control = control, spectral = spectral(g), compute_derivative = FALSE
        )$F)
      }
      evaluate_mvnorm_profile(
        shift = g$mu - omega, t_values = as.numeric(t),
        eigenvalues_full = g$eigenvalues_full, eigenvectors_full = g$eigenvectors_full,
        positive_idx = g$positive_idx,
        control = mvnormal_quadform_with_label(control,
                                               paste(label, "distance profile"))
      )
    },
    normalize_data = normalize_data,
    n_obs = n_obs,
    observation_at = observation_at,
    extras = c(extras, list(
      profile_matrix_eval = function(
        omega_grid, t_grid, theta, control = list()) {
        g <- gauss(normalize_theta(theta, control = control))
        z <- coords(omega_grid, control)
        if (ncol(z) != length(g$mu)) {
          stop("omega_grid has incompatible ambient dimension.")
        }
        t_matrix <- matrix(rep(as.numeric(t_grid), each = nrow(z)),
                           nrow = nrow(z), ncol = length(t_grid))
        profile_rows(z, t_matrix, g, control, "distance-profile grid")
      },
      sample_profile_matrix_eval = function(data, distance_matrix, theta,
                                            control = list()) {
        g <- gauss(normalize_theta(theta, control = control))
        z <- coords(data, control)
        if (ncol(z) != length(g$mu)) {
          stop("data has incompatible ambient dimension.")
        }
        profile_rows(z, distance_matrix, g, control,
                     "sample distance-profile grid")
      },
      fast_multiplier_prepare = fast_prepare
    ))
  )
}
