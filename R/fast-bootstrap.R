# Fast multiplier bootstrap for composite null hypotheses. Account for
# parameter estimation without refitting the model in each bootstrap replicate.

# Replicates of the fast bootstrap at the balls of a center. The null profile
# changes by the change of the parameters, linear in the scores, times the
# derivative of the profile.
fast_replicates <- function(mass, fast_prep, distance) {
  theta_change <- mass %*% fast_prep$S_obs
  if (!is.null(fast_prep$Vhat)) {
    theta_change <- theta_change %*% solve(fast_prep$Vhat)
  }
  derivative <- fast_prep$derivative %||%
    score_derivative(fast_prep$aux_sample, fast_prep$Psi_aux, distance)
  function(omega, t, nearest, inside, null_profile) {
    cpp_ball_statistics(mass, nearest, inside, theta_change,
                        derivative(omega, t))
  }
}
# Monte Carlo estimate of the profile derivative: the mean over the auxiliary
# sample of the scores inside the ball
score_derivative <- function(aux_sample, aux_scores, distance) {
  function(omega, t) {
    distances <- distance(aux_sample, omega)
    nearest <- order(distances)
    sums <- rbind(0, apply(aux_scores[nearest, , drop = FALSE], 2L, cumsum))
    sums[findInterval(t, distances[nearest]) + 1L, , drop = FALSE] /
      nrow(aux_scores)
  }
}

# Draw the auxiliary sample for score Monte Carlo (control$derivative_mc_size
# points, by default `size`). With control$derivative_mc_seed, the draw is
# reproducible and the caller's RNG state is restored afterwards.
draw_derivative_sample <- function(control, size, draw) {
  size <- as.integer(control$derivative_mc_size %||% size)
  seed <- control$derivative_mc_seed
  if (!is.null(seed)) {
    seed <- as.integer(seed)
    restore_rng <- save_rng_state()
    on.exit(restore_rng(), add = TRUE)
    set.seed(seed)
  }
  list(aux_sample = draw(size), derivative_mc_size = size,
       derivative_mc_seed = seed)
}
# Stop unless Vhat is finite, positive definite and well conditioned: its
# reciprocal condition number must exceed 1e-12, to retain about four
# significant digits in double precision
check_fast_vhat <- function(Vhat) {
  if (any(!is.finite(Vhat))) {
    stop("The fast multiplier preparation produced a non-finite Vhat.",
         call. = FALSE)
  }
  min_eigenvalue <- min(eigen((Vhat + t(Vhat)) / 2, symmetric = TRUE,
                              only.values = TRUE)$values)
  rcond_value <- rcond(Vhat)
  if (min_eigenvalue <= 0 || rcond_value <= 1e-12) {
    stop(sprintf(paste("The fast multiplier preparation produced a singular,",
                       "indefinite or ill-conditioned Vhat:",
                       "min_eigenvalue = %.6e, rcond = %.6e."),
                 min_eigenvalue, rcond_value), call. = FALSE)
  }
  rcond_value
}
# Prepare score Monte Carlo: draw an auxiliary sample from the fitted model to
# estimate the profile derivatives and, when it is not given, Vhat
prep_fast_score_model <- function(data, control, score_matrix_fn, sample_fn,
                                  Vhat = NULL,
                                  vhat_method = "score_outer_product",
                                  default_mc_size = 1000L) {
  S_obs <- as.matrix(score_matrix_fn(data))
  aux <- draw_derivative_sample(control, default_mc_size, sample_fn)
  Psi_aux <- as.matrix(score_matrix_fn(aux$aux_sample))
  Vhat <- Vhat %||% (crossprod(Psi_aux) / nrow(Psi_aux))
  c(aux, list(S_obs = S_obs, Vhat = Vhat, Psi_aux = Psi_aux,
              vhat_method = vhat_method))
}

# Integrate the columns of `integrands` over `grid` by the trapezoidal rule,
# from its start to each point of `xout` (constant beyond the grid)
profile_deriv_moments <- function(grid, integrands, xout) {
  increments <- 0.5 * diff(grid) *
    (integrands[-1L, , drop = FALSE] +
       integrands[-nrow(integrands), , drop = FALSE])
  cumulative <- rbind(0, apply(increments, 2L, cumsum))
  matrix(apply(cumulative, 2L, function(y) {
    approx(grid, y, xout, rule = 2L, ties = "ordered")$y
  }), nrow = length(xout))
}
# Set the profile to 0 at the radii `zero` and to 1 at the radii `full`, with
# null derivative at both, and clamp it to [0, 1]
profile_deriv_finish <- function(F_value, derivative, zero, full) {
  F_value[zero] <- 0
  F_value[full] <- 1
  derivative[zero | full, ] <- 0
  list(F = pmin(pmax(F_value, 0), 1), derivative = derivative)
}

# Correct small negative values caused by roundoff in theoretically
# nonnegative quantities; stop if substantially negative
profile_deriv_nonnegative_square <- function(value, scale, label) {
  if (!is.finite(value)) {
    stop(sprintf("The computed %s is not finite.", label))
  }
  if (value < -1e-10 * max(1, abs(scale))) {
    stop(sprintf(paste("The computed %s = %.17g is substantially negative;",
                       "the supplied parameters are incompatible."),
                 label, value))
  }
  max(value, 0)
}
