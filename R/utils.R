# Use the right-hand value if the left-hand value is NULL
`%||%` <- function(lhs, rhs) {
  if (is.null(lhs)) {
    rhs
  } else {
    lhs
  }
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

# Return the data as a numeric matrix with one observation per row, taking a
# vector as a single observation. Stop unless they are finite and have at least
# min_ncol columns.
normalize_data_matrix <- function(data, min_ncol = 1L) {
  data <- if (is.vector(data)) matrix(data, nrow = 1L) else as.matrix(data)
  if (nrow(data) == 0L || ncol(data) < min_ncol) {
    stop("data must be a non-empty matrix with at least ", min_ncol,
         " column(s).", call. = FALSE)
  }
  if (!is.numeric(data) || any(!is.finite(data))) {
    stop("data must have finite numeric coordinates.", call. = FALSE)
  }
  storage.mode(data) <- "double"
  data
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
# Return x as a number. Stop unless it is a single finite one between lower and
# upper, which are only admitted if closed = TRUE.
check_number_argument <- function(x, name, lower = -Inf, upper = Inf,
                                  closed = FALSE) {
  if (!is_finite_numeric_scalar(x) || x < lower || x > upper ||
      (!closed && x %in% c(lower, upper))) {
    stop(name, " must be a single finite number in ",
         sprintf(if (closed) "[%g, %g]" else "(%g, %g)", lower, upper), ".",
         call. = FALSE)
  }
  as.numeric(x)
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
