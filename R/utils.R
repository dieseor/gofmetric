# Use the right-hand value if the left-hand value is NULL
`%||%` <- function(lhs, rhs) {
  if (is.null(lhs)) {
    rhs
  } else {
    lhs
  }
}
# Collect the functions needed to run the test for a given model.
# observation_at extracts the i-th observation. fit_theta returns the specified
# parameter (simple null) or fits the model (composite null, optionally
# weighted).
# fast_multiplier_prepare(data, theta_hat, control) supplies score rows S_obs
# and positive information Vhat (-V in the paper's notation), plus either the
# auxiliary sample and its scores Psi_aux (score Monte Carlo) or
# derivative(i, thresholds), the profile derivative at observation i. If it
# supplies influence rows instead of scores, they already incorporate the
# inverse information and Vhat is the identity. The other hooks in `...`
# override the defaults below.
new_model_spec <- function(name, fit_theta, distance_matrix, profile_eval,
                           normalize_data,
                           prepare_profile = function(theta, control) theta,
                           observation_at = function(data, i) data[i, ],
                           ...) {
  # Evaluate the null distance profile at each selected sample point and its
  # corresponding radii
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
    # Evaluate the null distance profile at a single center
    profile_eval = function(omega, t, theta, control = list()) {
      profile_eval(omega, t, prepare_profile(theta, control), control)
    },
    normalize_data = normalize_data,
    # Evaluate the null profiles at all sample points using their pairwise
    # distances as radii
    sample_profile_matrix_eval = function(data, distance_matrix, theta,
                                          control) {
      profile_rows(data, distance_matrix, prepare_profile(theta, control), control)
    },
    # Prepare a function to evaluate null profiles block by block
    sample_profile_sorted_block = function(data, theta, control) {
      force(data)
      theta <- prepare_profile(theta, control)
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
# Scale the weights to sum to one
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

# Treat a vector as a single observation (a one-row matrix)
as_row_matrix <- function(x) {
  if (is.vector(x)) matrix(x, nrow = 1L) else as.matrix(x)
}

# Warn when an optim fit did not converge, with the meaning of its code
warn_bootstrap_optim <- function(opt, context = NULL) {
  code <- opt$convergence
  if (!is.null(opt) && code != 0L) {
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
# Replace nonfinite objective values with a large finite value.
penalized <- function(f) {
  function(par) {
    value <- f(par)
    if (is.finite(value)) value else optim_penalty
  }
}
# Among the valid fits (finite and below the penalty), select the one with the
# lowest objective, regardless of its convergence code
select_optim_candidate <- function(fits) {
  valid <- which(vapply(fits, function(fit) {
    is.list(fit) && is.finite(fit$value) && fit$value < optim_penalty &&
      all(is.finite(fit$par))
  }, logical(1L)))
  if (!length(valid)) return(NULL)
  best <- which.min(vapply(fits[valid], `[[`, numeric(1L), "value"))
  fits[[valid[[best]]]]
}
# Run optim from each start and select the best valid fit; failed runs are
# discarded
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

# Stop unless x is TRUE or FALSE
check_flag <- function(x, name) {
  if (!isTRUE(x) && !isFALSE(x)) {
    stop(name, " must be TRUE or FALSE.", call. = FALSE)
  }
}
# Whether x is a single finite number
is_finite_numeric_scalar <- function(x) {
  is.numeric(x) && is.null(dim(x)) && length(x) == 1L && is.finite(x)
}

# Stop unless x is a single integer between lower and the largest integer
check_integer_argument <- function(x, name, lower = 1L) {
  if (!is_finite_numeric_scalar(x) || x < lower || x > .Machine$integer.max ||
      x != trunc(x)) {
    stop(name, " must be a single integer between ", lower, " and ",
         .Machine$integer.max, ".", call. = FALSE)
  }
}

# Return a function that restores the current global RNG state
save_rng_state <- function() {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  }
  function() {
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }
}
