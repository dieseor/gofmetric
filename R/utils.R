`%||%` <- function(lhs, rhs) {
  if (is.null(lhs)) {
    rhs
  } else {
    lhs
  }
}
# Data are normalized once by normalize_data; observation_at reads one
# observation of the normalized data, by default a matrix with one observation
# per row. profile_eval gives F_omega^theta(t). fit_theta returns the supplied
# parameter for simple nulls and fits composite nulls without weights for the
# observed estimate and with zeta_i / zeta_bar for the refits.
# fast_multiplier_prepare(data, theta_hat, control) supplies score rows S_obs
# and positive information Vhat (-V in the paper's notation), plus either the
# auxiliary sample and its scores Psi_aux (score Monte Carlo) or
# derivative(i, thresholds), the profile derivative at observation i. If it
# supplies influence rows instead of scores, they already incorporate the
# inverse information and Vhat is the identity. The other hooks in `...`
# override the defaults below.
new_model_spec <- function(name, fit_theta, distance_matrix, profile_eval,
                           normalize_data,
                           observation_at = function(data, i) data[i, ],
                           ...) {
  # Null profiles at the sample points in `rows`, each with the radii in its
  # row of `radii`, by profile_eval
  profile_rows <- function(data, radii, theta, control,
                           rows = seq_len(nrow(radii))) {
    output <- matrix(0, nrow = length(rows), ncol = ncol(radii))
    for (k in seq_along(rows)) {
      output[k, ] <- profile_eval(observation_at(data, rows[[k]]),
                                  radii[rows[[k]], ], theta, control)
    }
    output
  }
  spec <- list(
    name = name,
    fit_theta = fit_theta,
    distance_matrix = distance_matrix,
    profile_eval = profile_eval,
    normalize_data = normalize_data,
    observation_at = observation_at,
    # Profiles at the sample points with the radii in the rows of
    # distance_matrix
    sample_profile_matrix_eval = function(data, distance_matrix, theta,
                                          control) {
      profile_rows(data, distance_matrix, theta, control)
    },
    # Evaluator of the profiles at the sample points `rows` with their sorted
    # radii, the rows of `radii`
    sample_profile_sorted_block = function(data, theta, control) {
      force(data)
      force(theta)
      force(control)
      function(radii, rows) profile_rows(data, radii, theta, control, rows)
    },
    # Reason to refit instead of using the fast bootstrap, or NULL
    fast_multiplier_fallback = function(theta_hat) NULL
  )
  hooks <- list(...)
  spec[names(hooks)] <- hooks
  spec
}
normalize_probability_weights <- function(weights) {
  weights <- as.numeric(weights)
  weights / sum(weights)
}
# Probability weights of a fit: uniform for the observed fit (NULL weights),
# the normalized multiplier weights for a refit
probability_weights <- function(weights, n) {
  if (is.null(weights)) {
    rep.int(1 / n, n)
  } else {
    normalize_probability_weights(weights)
  }
}

# A vector as a one-row matrix, anything else as a matrix
as_row_matrix <- function(x) {
  if (is.vector(x)) matrix(x, nrow = 1L) else as.matrix(x)
}

warn_bootstrap_optim <- function(opt, context = NULL) {
  code <- opt$convergence
  if (length(code) == 1L && !is.na(code) && code != 0L) {
    meaning <- switch(as.character(code),
      "1" = "iteration limit reached", "10" = "Nelder-Mead simplex degeneracy",
      "51" = "L-BFGS-B warning", "52" = "L-BFGS-B error", NULL)
    warning(paste(c(context, sprintf("optim convergence code %d", code),
                    meaning, opt$message),
                  collapse = ": "), call. = FALSE)
  }
}
# Value of an invalid evaluation of an optim objective: large but finite, with
# room below double.xmax
optim_penalty <- .Machine$double.xmax / 100
# The objective f with its nonfinite values replaced by the penalty
penalized <- function(f) {
  function(par) {
    value <- f(par)
    if (is.finite(value)) value else optim_penalty
  }
}
# Reject nonfinite fits and the penalty for invalid evaluations. Select the
# lowest remaining objective regardless of convergence code.
select_optim_candidate <- function(fits) {
  valid <- which(vapply(fits, function(fit) {
    is.list(fit) && length(fit$value) == 1L && is.finite(fit$value) &&
      fit$value < optim_penalty && length(fit$par) > 0L &&
        all(is.finite(fit$par))
  }, logical(1L)))
  if (!length(valid)) return(NULL)
  converged <- vapply(fits[valid],
                      function(fit) identical(as.integer(fit$convergence), 0L),
                      logical(1L))
  best <- which.min(vapply(fits[valid], `[[`, numeric(1L), "value"))
  list(index = valid[[best]], fit = fits[[valid[[best]]]],
       n_valid = length(valid), n_converged = sum(converged),
       selected_converged = converged[[best]])
}
# Selection among optim(start, ...) from each start; runs that fail are invalid
optim_multistart <- function(starts, ...) {
  select_optim_candidate(lapply(starts, function(start) {
    try(optim(start, ...), silent = TRUE)
  }))
}

# Gauss-Legendre rules are the Gauss-Jacobi rules with alpha = beta = 0. They
# are cached because the profiles reuse a few orders many times.
gauss_legendre_cache <- new.env(parent = emptyenv())
gauss_legendre <- function(n) {
  key <- as.character(n)
  if (is.null(gauss_legendre_cache[[key]])) {
    rule <- gauss_jacobi_normalized(n, 0, 0)
    rule$weights <- 2 * rule$weights
    gauss_legendre_cache[[key]] <- rule
  }
  gauss_legendre_cache[[key]]
}

# Golub-Welsch: the nodes and weights of the n-point Gauss-Jacobi rule are the
# eigenvalues of the Jacobi matrix and the squared first components of its
# eigenvectors
gauss_jacobi_normalized <- function(n, alpha, beta) {
  jacobi_parameters <- c(alpha, beta)
  if (length(jacobi_parameters) != 2L || !all(is.finite(jacobi_parameters) & jacobi_parameters > -1)) {
    stop("Gauss-Jacobi parameters must be finite and greater than -1.")
  }

  ab <- alpha + beta
  k <- seq_len(n - 1L)
  numerator <- 4 * k * (k + alpha) * (k + beta) * (k + ab)
  denominator <- (2 * k + ab)^2 * ((2 * k + ab)^2 - 1)
  # Cancel 1 + ab at k = 1 to avoid a removable singularity
  numerator[1L] <- 4 * (1 + alpha) * (1 + beta)
  denominator[1L] <- (2 + ab)^2 * (3 + ab)
  jacobi_matrix <- diag(c((beta - alpha) / (ab + 2),
                          (beta^2 - alpha^2) /
                            ((2 * k + ab) * (2 * k + ab + 2))), nrow = n)
  jacobi_matrix[cbind(k, k + 1L)] <- jacobi_matrix[cbind(k + 1L, k)] <-
    sqrt(numerator / denominator)[k]

  eig <- eigen(jacobi_matrix, symmetric = TRUE)
  list(nodes = rev(eig$values), weights = rev(eig$vectors[1L, ]^2))
}
