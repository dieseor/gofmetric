#ifndef USE_FC_LEN_T
#define USE_FC_LEN_T
#endif

#include <Rcpp.h>
#include <Rmath.h>
#include <R_ext/BLAS.h>
#include <algorithm>
#include <cmath>
#include <vector>
#include <limits>

#ifndef FCONE
#define FCONE
#endif

// Keep multiplication and addition separate for reproducibility.
#if defined(__clang__)
#pragma clang fp contract(off)
#elif defined(__GNUC__)
#pragma GCC optimize ("fp-contract=off")
#endif

namespace {

// Clamp x to [-1, 1]
inline double clip_unit(const double x) {
  return std::min(1.0, std::max(-1.0, x));
}

// Clamp x to [0, 1], keeping NaN
inline double clip_probability(const double x) {
  if (std::isnan(x)) return x;
  return std::min(1.0, std::max(0.0, x));
}

// Legendre recurrence (ell + 1) P_{ell + 1}(x) = (2 ell + 1) x P_ell(x) -
// ell P_{ell - 1}(x)
inline double legendre_next(const int ell, const double x,
                            const double p_current, const double p_previous) {
  return (static_cast<double>(2 * ell + 1) * x * p_current -
          static_cast<double>(ell) * p_previous) /
    static_cast<double>(ell + 1);
}

// Legendre polynomials P_0(x), ..., P_l_max(x)
inline void legendre_values(const double x, const int l_max, double* out) {
  out[0] = 1.0;
  if (l_max >= 1) out[1] = x;
  for (int ell = 1; ell < l_max; ++ell) {
    out[ell + 1] = legendre_next(ell, x, out[ell], out[ell - 1]);
  }
}

// CDF at the threshold x of the projection omega'X, from coefficient_r[ell] =
// c_ell P_ell(omega'mu), with c_ell the Legendre coefficients of the density
// of mu'X
inline double legendre_projection_cdf(const double x,
                                      const double* coefficient_r,
                                      const int l_max) {
  double cdf = (x + 1.0) / 2.0;
  double p_previous = 1.0;
  double p_current = x;
  for (int ell = 1; ell <= l_max; ++ell) {
    const double p_next = legendre_next(ell, x, p_current, p_previous);
    cdf += coefficient_r[ell] * (p_next - p_previous) /
      (2.0 * static_cast<double>(2 * ell + 1));
    p_previous = p_current;
    p_current = p_next;
  }
  return clip_probability(cdf);
}

}  // namespace

// Euclidean distances between the rows of x and the rows of centers
// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_euclidean_distance_matrix(const Rcpp::NumericMatrix& x,
                                                  const Rcpp::NumericMatrix& centers) {
  const int n = x.nrow(), d = x.ncol(), m = centers.nrow();
  if (centers.ncol() != d) {
    Rcpp::stop("x and centers have incompatible dimensions.");
  }
  Rcpp::NumericMatrix out(n, m);
  const double tiny = d * std::numeric_limits<double>::min();
  for (int j = 0; j < m; ++j) {
    Rcpp::checkUserInterrupt();
    double* norms = out.begin() + static_cast<R_xlen_t>(j) * n;
    for (int k = 0; k < d; ++k) {
      const double center = centers(j, k);
      const double* column = x.begin() + static_cast<R_xlen_t>(k) * n;
      for (int i = 0; i < n; ++i) {
        const double delta = column[i] - center;
        norms[i] += delta * delta;
      }
    }
    for (int i = 0; i < n; ++i) {
      if (norms[i] > tiny && std::isfinite(norms[i])) {
        norms[i] = std::sqrt(norms[i]);
      } else {
        // Underflow or overflow: rescale by the largest coordinate difference
        // before squaring.
        double scale = 0;
        for (int k = 0; k < d; ++k) {
          scale = std::max(scale, std::abs(x(i, k) - centers(j, k)));
        }
        norms[i] = scale;
        if (scale > 0 && std::isfinite(scale)) {
          double sum = 0;
          for (int k = 0; k < d; ++k) {
            const double ratio = (x(i, k) - centers(j, k)) / scale;
            sum += ratio * ratio;
          }
          norms[i] = scale * std::sqrt(sum);
        }
      }
    }
  }
  return out;
}

// Legendre polynomials P_0, ..., P_l_max at each x, one row per x
// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_legendre_matrix(Rcpp::NumericVector x,
                                           const int l_max) {
  if (l_max < 0) {
    Rcpp::stop("l_max must be a nonnegative integer.");
  }
  const int n = x.size();
  Rcpp::NumericMatrix out(n, l_max + 1);
  std::vector<double> values(static_cast<std::size_t>(l_max + 1));
  for (int i = 0; i < n; ++i) {
    legendre_values(clip_unit(x[i]), l_max, values.data());
    for (int ell = 0; ell <= l_max; ++ell) {
      out(i, ell) = values[static_cast<std::size_t>(ell)];
    }
  }
  return out;
}

// CDF of omega'X at the thresholds in each row of x, for centers omega with
// omega'mu = r[row], from the Legendre coefficients of the density of mu'X
// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_legendre_projection_cdf(
    Rcpp::NumericMatrix x,
    Rcpp::NumericVector r,
    Rcpp::NumericVector coefficients) {
  const int n_rows = x.nrow();
  const int n_cols = x.ncol();
  const int l_max = coefficients.size() - 1;
  if (l_max < 0) Rcpp::stop("coefficients must not be empty.");
  if (r.size() != n_rows) {
    Rcpp::stop("r must have one value per row of x.");
  }
  Rcpp::NumericMatrix out(n_rows, n_cols);
  std::vector<double> coefficient_r(static_cast<std::size_t>(l_max + 1));
  for (int row = 0; row < n_rows; ++row) {
    legendre_values(clip_unit(r[row]), l_max, coefficient_r.data());
    for (int ell = 0; ell <= l_max; ++ell) {
      coefficient_r[static_cast<std::size_t>(ell)] *= coefficients[ell];
    }
    for (int col = 0; col < n_cols; ++col) {
      out(row, col) = legendre_projection_cdf(clip_unit(x(row, col)),
                                              coefficient_r.data(), l_max);
    }
  }
  return out;
}

// Compute the fast bootstrap KS and CvM on the sample grid: for each center,
// subtract the estimation correction from the cumulative centered weights.
// [[Rcpp::export]]
Rcpp::List cpp_fast_sample_ks_cvm_stats_contiguous_double(
    Rcpp::NumericMatrix centered_weights,
    Rcpp::NumericMatrix weighted_scores,
    Rcpp::IntegerMatrix obs_order_matrix,
    Rcpp::IntegerMatrix tie_end_matrix,
    Rcpp::NumericMatrix correction_matrix,
    double scale_factor = 1.0) {
  const int n_reps = centered_weights.nrow();
  const int n = centered_weights.ncol();
  const int n_centers = obs_order_matrix.nrow();
  const int n_parameters = weighted_scores.ncol();

  // The R caller builds all matrices with matching dimensions and orders
  Rcpp::NumericVector ks(n_reps, 0.0);
  Rcpp::NumericVector cvm_sum(n_reps, 0.0);
  Rcpp::NumericMatrix correction(n_reps, n);
  std::vector<double> running(static_cast<std::size_t>(n_reps));
  std::vector<double> center_cvm_sum(static_cast<std::size_t>(n_reps));

  // Constants for dgemm
  const char trans_n = 'N';
  const char trans_t = 'T';
  const double alpha = 1.0;
  const double beta = 0.0;
  const int lda = n_reps;
  const int ldb = correction_matrix.nrow();
  const int ldc = n_reps;
  const double root_n = std::sqrt(static_cast<double>(n));

  for (int center = 0; center < n_centers; ++center) {
    const double* correction_center = correction_matrix.begin() +
      static_cast<R_xlen_t>(center) * n;
    // Correction of this center for all replicates and radii (n_reps x n)
    F77_CALL(dgemm)(
      &trans_n,
      &trans_t,
      &n_reps,
      &n,
      &n_parameters,
      &alpha,
      weighted_scores.begin(),
      &lda,
      correction_center,
      &ldb,
      &beta,
      correction.begin(),
      &ldc FCONE FCONE
    );

    // Reset the running sums for this center
    std::fill(running.begin(), running.end(), 0.0);
    std::fill(center_cvm_sum.begin(), center_cvm_sum.end(), 0.0);
    int threshold = 0;

    // Add the observations by increasing distance to the center
    for (int sorted_index = 0; sorted_index < n; ++sorted_index) {
      const int observation = obs_order_matrix(center, sorted_index) - 1;
      const double* weight_column = centered_weights.begin() +
        static_cast<R_xlen_t>(observation) * n_reps;
      for (int rep = 0; rep < n_reps; ++rep) {
        running[static_cast<std::size_t>(rep)] += weight_column[rep];
      }

      // Include every observation tied at this radius before evaluating
      while (threshold < n &&
             tie_end_matrix(center, threshold) - 1 == sorted_index) {
        const double* correction_column = correction.begin() +
          static_cast<R_xlen_t>(threshold) * n_reps;
        for (int rep = 0; rep < n_reps; ++rep) {
          // Bootstrap process: ball weight sum minus the estimation
          // correction, scaled by 1 / sqrt(n)
          const double process =
            scale_factor *
            ((running[static_cast<std::size_t>(rep)] - correction_column[rep]) /
             root_n);
          const double absolute_process = std::abs(process);
          if (absolute_process > ks[rep] || std::isnan(absolute_process)) {
            ks[rep] = absolute_process;
          }
          center_cvm_sum[static_cast<std::size_t>(rep)] += process * process;
        }
        ++threshold;
      }
    }
    // Add the CvM sums of this center
    for (int rep = 0; rep < n_reps; ++rep) {
      cvm_sum[rep] += center_cvm_sum[static_cast<std::size_t>(rep)];
    }
  }

  // R divides cvm_sum by the n^2 center-radius pairs of all center blocks
  return Rcpp::List::create(
    Rcpp::Named("ks") = ks,
    Rcpp::Named("cvm_sum") = cvm_sum
  );
}

// Evaluate the joint profile for d((x, s), (omega, t)) =
// 0.5 * { arccos(x'omega) / pi + |s - t| } at the sorted sample distances.
// The conditional spherical profiles are represented by a row of Legendre
// coefficients at each time quadrature node.
// With delta = |center_s - time_node|, the spherical probability is
// zero up to delta / 2 and one from (1 + delta) / 2.
// Binary searches isolate the radii that need the Legendre recurrence.
// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_spherical_time_profile_block_sorted(
    Rcpp::NumericMatrix radii,
    Rcpp::NumericVector rho,
    Rcpp::NumericVector center_s,
    Rcpp::NumericVector time_nodes,
    Rcpp::NumericVector time_weights,
    Rcpp::NumericMatrix coefficients) {
  const int n_rows = radii.nrow();
  const int n_cols = radii.ncol();
  const int n_time = time_nodes.size();
  const int l_max = coefficients.ncol() - 1;
  if (l_max < 0) Rcpp::stop("coefficients must not be empty.");
  const std::size_t n_coefficients = static_cast<std::size_t>(l_max + 1);

  // Work space of a row: its radii (sorted by the R caller), the sums over
  // the nodes active at each radius, the weights of the nodes complete from
  // each radius on, P_ell(rho) and c_ell P_ell(rho)
  std::vector<double> row_radii(static_cast<std::size_t>(n_cols));
  std::vector<double> active_sum(static_cast<std::size_t>(n_cols));
  std::vector<double> suffix_events(static_cast<std::size_t>(n_cols + 1));
  std::vector<double> rho_legendre(n_coefficients);
  std::vector<double> coefficient_rho(n_coefficients);
  Rcpp::NumericMatrix out(n_rows, n_cols);

  for (int row = 0; row < n_rows; ++row) {
    for (int col = 0; col < n_cols; ++col) {
      row_radii[static_cast<std::size_t>(col)] = radii(row, col);
    }
    std::fill(active_sum.begin(), active_sum.end(), 0.0);
    std::fill(suffix_events.begin(), suffix_events.end(), 0.0);
    legendre_values(clip_unit(rho[row]), l_max, rho_legendre.data());

    for (int node = 0; node < n_time; ++node) {
      const double quadrature_weight = time_weights[node];
      if (quadrature_weight == 0.0) {
        continue;
      }
      const double delta = std::abs(center_s[row] - time_nodes[node]);
      const std::ptrdiff_t active_begin = std::upper_bound(
        row_radii.begin(), row_radii.end(), delta / 2.0) - row_radii.begin();
      const std::ptrdiff_t active_end = std::lower_bound(
        row_radii.begin(), row_radii.end(), (1.0 + delta) / 2.0) -
        row_radii.begin();

      // From active_end onwards the node contributes its full weight
      suffix_events[static_cast<std::size_t>(active_end)] += quadrature_weight;

      if (active_begin >= active_end) {
        continue;
      }
      for (int ell = 1; ell <= l_max; ++ell) {
        coefficient_rho[static_cast<std::size_t>(ell)] =
          coefficients(node, ell) * rho_legendre[static_cast<std::size_t>(ell)];
      }
      for (std::ptrdiff_t col = active_begin; col < active_end; ++col) {
        const double spherical_fraction =
          2.0 * row_radii[static_cast<std::size_t>(col)] - delta;
        const double x = std::cos(M_PI * spherical_fraction);
        active_sum[static_cast<std::size_t>(col)] += quadrature_weight *
          (1.0 - legendre_projection_cdf(x, coefficient_rho.data(), l_max));
      }
    }

    double suffix_weight = 0.0;
    for (int col = 0; col < n_cols; ++col) {
      suffix_weight += suffix_events[static_cast<std::size_t>(col)];
      out(row, col) = clip_probability(
        active_sum[static_cast<std::size_t>(col)] + suffix_weight);
    }
  }

  return out;
}
