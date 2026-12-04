
require_spherical_time_spec_dependencies <- function() {
  required <- c(
    "spherical_time_validate_data",
    "fit_spherical_time_mixture",
    "spherical_time_temporal_quadrature",
    "spherical_time_conditional_legendre_coefficients",
    "spherical_time_profile_block",
    "spherical_time_pack_par",
    "spherical_time_score_matrix",
    "sample_spherical_time_mixture"
  )
  missing <- required[!vapply(required, exists, logical(1L), mode = "function",
                              envir = environment(require_spherical_time_spec_dependencies))]
  if (length(missing) > 0L) {
    stop(
      sprintf(
        paste(
          "Spherical time mixture dependencies are missing:",
          "%s.",
          "Install a complete gofmetric package before constructing this spec."
        ),
        paste(missing, collapse = ", ")
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}
normalize_spherical_time_spec_data <- function(data, control = list(), common_radius = FALSE,
                                               reference_scale = NULL, keep_scale = FALSE) {
  require_spherical_time_spec_dependencies()
  if (is.list(data) && !is.null(data$x) && !is.null(data$s)) {
    return(spherical_time_validate_data(data$x, data$s, common_radius,
                                        reference_scale, keep_scale))
  }

  mat <- as.matrix(data)
  if (!is.matrix(mat) || ncol(mat) != 4L || nrow(mat) == 0L || any(!is.finite(mat))) {
    stop("Spherical time mixture data must be a non-empty finite matrix with four columns (x1, x2, x3, s), or a list with fields `x` and `s`.")
  }

  spherical_time_validate_data(
    x = mat[, 1:3, drop = FALSE],
    s = mat[, 4L],
    common_radius = common_radius,
    reference_scale = reference_scale,
    keep_scale = keep_scale
  )
}
# Admitted data are a list with `x` and `s`; admitted centers are rows (x1, x2, x3, s).
spherical_time_spec_parts <- function(data) {
  if (is.list(data)) return(data)
  list(x = data[, 1:3, drop = FALSE], s = data[, 4L])
}
spherical_time_spec_obs_row <- function(data, idx) {
  c(data$x[idx, , drop = TRUE], data$s[idx])
}
fit_spherical_time_spec_theta <- function(data,
                                          weights = NULL,
                                          null,
                                          control = list()) {
  require_spherical_time_spec_dependencies()
  normalized <- data

  if (!is.list(null) || is.null(null$type)) {
    stop("`null` must be a list containing at least `type`.")
  }

  if (identical(null$type, "simple")) {
    theta_simple <- null$theta
    if (!is.list(theta_simple) || is.null(theta_simple$eta_hat) || is.null(theta_simple$theta_hat)) {
      stop("For `null$type = 'simple'`, `null$theta` must contain `eta_hat` and `theta_hat`.")
    }
    return(fit_spherical_time_mixture(
      x = normalized$x,
      s = normalized$s,
      hemisphere_regression = control$hemisphere_regression %||% "asymmetric",
      control = control,
      eta_hat = theta_simple$eta_hat,
      theta_hat = theta_simple$theta_hat,
      data_normalized = TRUE
    ))
  }

  if (!identical(null$type, "composite")) {
    stop("`null$type` must be either `simple` or `composite`.")
  }

  if (!is.null(weights)) {
    stop("The spherical time mixture spec only supports `bootstrap_method = 'fast_multiplier'`; weighted composite refits are not implemented.")
  }

  fit_spherical_time_mixture(
    x = normalized$x,
    s = normalized$s,
    hemisphere_regression = control$hemisphere_regression %||% "asymmetric",
    control = control,
    data_normalized = TRUE
  )
}
spherical_time_spec_distance_matrix <- function(data, omega, control = list()) {
  require_spherical_time_spec_dependencies()

  left <- spherical_time_spec_parts(data)
  right <- spherical_time_spec_parts(omega)

  block_size <- as.integer(control$center_block_size %||% 8L)
  if (length(block_size) != 1L || !is.finite(block_size) || block_size <= 0L) {
    stop("`control$center_block_size` must be a strictly positive integer.")
  }

  n_left <- nrow(left$x)
  n_right <- nrow(right$x)
  out <- matrix(0, nrow = n_left, ncol = n_right)

  for (block_start in seq.int(1L, n_right, by = block_size)) {
    block_end <- min(block_start + block_size - 1L, n_right)
    idx <- block_start:block_end

    dot_products <- left$x %*% t(right$x[idx, , drop = FALSE])
    dot_products <- pmin(pmax(dot_products, -1), 1)

    spatial <- acos(dot_products) / pi
    temporal <- abs(outer(left$s, right$s[idx], FUN = "-"))

    out[, idx] <- 0.5 * (spatial + temporal)
  }

  out
}
spherical_time_spec_profile_eval <- function(omega, t, theta, control = list()) {
  require_spherical_time_spec_dependencies()
  omega <- as.numeric(omega)
  if (length(omega) != 4L || any(!is.finite(omega))) {
    stop("`omega` must be a finite vector with four entries (x1, x2, x3, s).")
  }
  center <- list(x = matrix(omega[1:3], nrow = 1L), s = omega[[4L]])
  fit <- theta
  if (!is.list(fit) || is.null(fit$eta_hat) || is.null(fit$theta_hat)) {
    stop("`theta` must be the fitted joint object containing `eta_hat` and `theta_hat`.")
  }

  t <- as.numeric(t)
  quadrature <- spherical_time_temporal_quadrature(
    fit$eta_hat,
    n_nodes = as.integer(control$time_quad_n %||% 64L),
    control = control
  )
  coefficients <- spherical_time_conditional_legendre_coefficients(
    fit$theta_hat,
    quadrature$nodes,
    l_max = as.integer(control$profile_l_max %||% 100L),
    quad_n = as.integer(control$profile_quad_n %||% 400L)
  )

  as.numeric(spherical_time_profile_block(
    radii = matrix(t, nrow = 1L),
    rho = center$x[1L, 3L],
    center_s = center$s,
    time_nodes = quadrature$nodes,
    time_weights = quadrature$weights,
    coefficients = coefficients,
    backend = control$distance_profile_backend %||% "auto"
  ))
}
spherical_time_spec_sample_profile_matrix_eval <- function(data,
                                                           distance_matrix,
                                                           theta,
                                                           control = list()) {
  prepared <- spherical_time_spec_sample_profile_sorted_prepare(
    data = data,
    sorted_distance_matrix = distance_matrix,
    theta = theta,
    control = control
  )

  block_size <- as.integer(control$center_block_size %||% 8L)
  if (length(block_size) != 1L ||
      !is.finite(block_size) ||
      block_size <= 0L) {
    stop(
      "`control$center_block_size` must be a strictly positive integer."
    )
  }

  n <- prepared$n
  out <- matrix(0, nrow = n, ncol = n)

  for (block_start in seq.int(1L, n, by = block_size)) {
    block_end <- min(block_start + block_size - 1L, n)
    row_indices <- block_start:block_end
    out[row_indices, ] <- spherical_time_profile_block(
      radii = distance_matrix[row_indices, , drop = FALSE],
      rho = prepared$rho[row_indices],
      center_s = prepared$center_s[row_indices],
      time_nodes = prepared$time_nodes,
      time_weights = prepared$time_weights,
      coefficients = prepared$coefficients,
      backend = prepared$backend
    )
  }

  out
}
spherical_time_spec_sample_profile_sorted_prepare <- function(
    data,
    sorted_distance_matrix,
    theta,
    control = list()) {
  require_spherical_time_spec_dependencies()

  normalized <- data
  fit <- theta
  if (!is.list(fit) ||
      is.null(fit$eta_hat) ||
      is.null(fit$theta_hat)) {
    stop(
      paste(
        "`theta` must be the fitted joint object containing",
        "`eta_hat` and `theta_hat`."
      )
    )
  }

  sorted_distance_matrix <- as.matrix(sorted_distance_matrix)
  n <- nrow(normalized$x)
  if (!identical(dim(sorted_distance_matrix), c(n, n))) {
    stop(
      paste(
        "`sorted_distance_matrix` has incompatible dimensions",
        "for sample-profile evaluation."
      )
    )
  }

  quadrature <- spherical_time_temporal_quadrature(
    fit$eta_hat,
    n_nodes = as.integer(control$time_quad_n %||% 64L),
    control = control
  )
  coefficients <- spherical_time_conditional_legendre_coefficients(
    fit$theta_hat,
    quadrature$nodes,
    l_max = as.integer(control$profile_l_max %||% 100L),
    quad_n = as.integer(control$profile_quad_n %||% 400L)
  )

  backend <- spherical_time_effective_backend(
    control$distance_profile_backend %||% "r"
  )
  if (identical(backend, "cpp")) {
    ensure_distance_profile_cpp_loaded()
  }

  list(
    n = n,
    rho = as.numeric(normalized$x[, 3L]),
    center_s = as.numeric(normalized$s),
    time_nodes = quadrature$nodes,
    time_weights = quadrature$weights,
    coefficients = coefficients,
    backend = backend
  )
}
spherical_time_spec_sample_profile_sorted_block_eval <- function(
    data,
    sorted_distance_matrix,
    theta,
    row_indices,
    prepared = NULL,
    control = list()) {
  require_spherical_time_spec_dependencies()

  sorted_distance_matrix <- as.matrix(sorted_distance_matrix)
  n <- nrow(sorted_distance_matrix)
  if (ncol(sorted_distance_matrix) != n) {
    stop("`sorted_distance_matrix` must be square.")
  }

  row_indices <- as.integer(row_indices)
  if (length(row_indices) == 0L ||
      any(!is.finite(row_indices)) ||
      any(row_indices < 1L) ||
      any(row_indices > n)) {
    stop(
      "`row_indices` must contain valid row indices of the sample matrix."
    )
  }

  if (is.null(prepared)) {
    prepared <- spherical_time_spec_sample_profile_sorted_prepare(
      data = data,
      sorted_distance_matrix = sorted_distance_matrix,
      theta = theta,
      control = control
    )
  }

  if (!is.list(prepared) ||
      !identical(as.integer(prepared$n), as.integer(n)) ||
      length(prepared$rho) != n ||
      length(prepared$center_s) != n) {
    stop("The prepared sample-profile context is incompatible.")
  }

  values <- spherical_time_profile_block_sorted(
    radii = sorted_distance_matrix[row_indices, , drop = FALSE],
    rho = prepared$rho[row_indices],
    center_s = prepared$center_s[row_indices],
    time_nodes = prepared$time_nodes,
    time_weights = prepared$time_weights,
    coefficients = prepared$coefficients,
    backend = prepared$backend
  )

  matrix(
    as.numeric(values),
    nrow = length(row_indices),
    ncol = n
  )
}
prepare_spherical_time_fast_multiplier <- function(spec,
                                                   data,
                                                   theta_hat,
                                                   ks_prep = NULL,
                                                   cvm_prep = NULL,
                                                   control = list()) {
  require_spherical_time_spec_dependencies()
  normalized <- data

  if (!is.list(theta_hat) || is.null(theta_hat$eta_hat) || is.null(theta_hat$theta_hat)) {
    stop("`theta_hat` must be a fitted joint object containing `eta_hat` and `theta_hat`.")
  }

  boundary_flags <- theta_hat$eta_hat$boundary_flags %||% list()
  if (isTRUE(boundary_flags$weight) ||
      isTRUE(boundary_flags$shape_lower) ||
      isTRUE(boundary_flags$shape_upper)) {
    stop(
      paste(
        "Temporal beta-mixture MLE is on an admissible boundary;",
        "fast multiplier preparation is invalid for the joint model."
      ),
      call. = FALSE
    )
  }

  par0 <- spherical_time_pack_par(theta_hat, control = control)

  prepare_fast_multiplier_score_model(
    spec = spec,
    data = normalized,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = cvm_prep,
    control = control,
    par0 = par0,
    score_matrix_fn = function(data, par) {
      spherical_time_score_matrix(data, par, control = control)
    },
    sample_fn = function(n_aux, par) {
      normalize_spherical_time_spec_data(sample_spherical_time_mixture(n_aux, par, control = control),
                                         control)
    }
  )
}
make_spherical_time_mixture_spec <- function(
    hemisphere_regression = c("asymmetric", "shared")) {
  hemisphere_regression <- spherical_time_spatial_normalize_hemisphere_regression(
    match.arg(hemisphere_regression)
  )

  new_model_spec(
    name = sprintf("spherical_time_mixture_%s", hemisphere_regression),
    fit_theta = function(data, weights = NULL, null, control = list()) {
      control <- utils::modifyList(control, list(
        hemisphere_regression = hemisphere_regression
      ))
      fit_spherical_time_spec_theta(
        data = data,
        weights = weights,
        null = null,
        control = control
      )
    },
    distance_matrix = function(data, omega, control = list()) {
      control <- utils::modifyList(control, list(
        hemisphere_regression = hemisphere_regression
      ))
      spherical_time_spec_distance_matrix(data, omega, control = control)
    },
    profile_eval = function(omega, t, theta, control = list()) {
      control <- utils::modifyList(control, list(
        hemisphere_regression = hemisphere_regression
      ))
      spherical_time_spec_profile_eval(omega, t, theta, control = control)
    },
    normalize_data = function(data, control = list(), keep_scale = FALSE) {
      control <- utils::modifyList(control, list(
        hemisphere_regression = hemisphere_regression
      ))
      normalize_spherical_time_spec_data(data, control, common_radius = TRUE, keep_scale = keep_scale)
    },
    n_obs = function(data, control = list()) nrow(data$x),
    observation_at = function(data, idx, control = list()) spherical_time_spec_obs_row(data, idx),
    extras = list(
      normalize_centers = function(omega, control, reference_scale) {
        centers <- normalize_spherical_time_spec_data(omega, control, reference_scale = reference_scale)
        cbind(centers$x, centers$s)
      },
      sample_profile_matrix_eval = function(data, distance_matrix, theta, control = list()) {
        control <- utils::modifyList(control, list(
          hemisphere_regression = hemisphere_regression
        ))
        spherical_time_spec_sample_profile_matrix_eval(
          data = data,
          distance_matrix = distance_matrix,
          theta = theta,
          control = control
        )
      },
      sample_profile_sorted_prepare = function(
          data,
          sorted_distance_matrix,
          theta,
          control = list()) {
        control <- utils::modifyList(control, list(
          hemisphere_regression = hemisphere_regression
        ))
        spherical_time_spec_sample_profile_sorted_prepare(
          data = data,
          sorted_distance_matrix = sorted_distance_matrix,
          theta = theta,
          control = control
        )
      },
      sample_profile_sorted_block_eval = function(
          data,
          sorted_distance_matrix,
          theta,
          row_indices,
          prepared = NULL,
          control = list()) {
        control <- utils::modifyList(control, list(
          hemisphere_regression = hemisphere_regression
        ))
        spherical_time_spec_sample_profile_sorted_block_eval(
          data = data,
          sorted_distance_matrix = sorted_distance_matrix,
          theta = theta,
          row_indices = row_indices,
          prepared = prepared,
          control = control
        )
      },

      fast_multiplier_prepare = function(data,
                                         theta_hat,
                                         ks_prep = NULL,
                                         cvm_prep = NULL,
                                         control = list()) {
        control <- utils::modifyList(control, list(
          hemisphere_regression = hemisphere_regression
        ))
        prepare_spherical_time_fast_multiplier(
          spec = make_spherical_time_mixture_spec(
            hemisphere_regression = hemisphere_regression
          ),
          data = data,
          theta_hat = theta_hat,
          ks_prep = ks_prep,
          cvm_prep = cvm_prep,
          control = control
        )
      },
      weighted_mle = FALSE
    )
  )
}
