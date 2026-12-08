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

// No fused multiply-adds, so that results do not depend on the compiler
#if defined(__clang__)
#pragma clang fp contract(off)
#elif defined(__GNUC__)
#pragma GCC optimize ("fp-contract=off")
#endif

namespace {

inline double clip_unit(const double x) {
  return std::min(1.0, std::max(-1.0, x));
}

inline double clip_probability(const double x) {
  if (std::isnan(x)) return x;
  return std::min(1.0, std::max(0.0, x));
}

Rcpp::NumericMatrix legendre_matrix_impl(const Rcpp::NumericVector& x,
                                         const int l_max) {
  const int n = x.size();
  Rcpp::NumericMatrix out(n, l_max + 1);
  for (int i = 0; i < n; ++i) {
    out(i, 0) = 1.0;
  }
  if (l_max == 0) {
    return out;
  }
  for (int i = 0; i < n; ++i) {
    out(i, 1) = x[i];
  }
  for (int ell = 1; ell < l_max; ++ell) {
    const double factor_one = static_cast<double>(2 * ell + 1);
    const double factor_two = static_cast<double>(ell);
    const double denominator = static_cast<double>(ell + 1);
    for (int i = 0; i < n; ++i) {
      const double x_i = x[i];
      const double first_product = factor_one * x_i;
      const double first_term = first_product * out(i, ell);
      const double second_term = factor_two * out(i, ell - 1);
      const double numerator = first_term - second_term;
      out(i, ell + 1) = numerator / denominator;
    }
  }
  return out;
}

}  // namespace

// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_euclidean_distance_matrix(const Rcpp::NumericMatrix& x,
                                                  const Rcpp::NumericMatrix& centers) {
  const int n = x.nrow(), d = x.ncol(), m = centers.nrow();
  if (centers.ncol() != d) {
    Rcpp::stop("`data` and `omega` have incompatible ambient dimensions.");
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
        // Scale before squaring, then round back to the original units once.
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

// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_dp_legendre_matrix(Rcpp::NumericVector x,
                                           const int l_max) {
  if (l_max < 0) {
    Rcpp::stop("`l_max` must be a nonnegative integer.");
  }
  Rcpp::NumericVector x_clipped = Rcpp::clone(x);
  for (R_xlen_t i = 0; i < x_clipped.size(); ++i) {
    x_clipped[i] = clip_unit(x_clipped[i]);
  }
  return legendre_matrix_impl(x_clipped, l_max);
}

// Bootstrap KS and CvM statistics of the fast procedure, with centers and radii
// at the sample points. For each center, the process at the n radii is the
// running sum of the weights of the observations sorted by distance, minus the
// estimation correction score_block %*% t(correction), times
// scale_factor / sqrt(n). All the replicates are updated together
// [[Rcpp::export]]
Rcpp::List cpp_fast_sample_ks_cvm_stats_contiguous_double(
    Rcpp::NumericMatrix centered_weights,
    Rcpp::NumericMatrix score_block,
    Rcpp::IntegerMatrix obs_order_matrix,
    Rcpp::IntegerMatrix tie_end_matrix,
    Rcpp::NumericMatrix correction_matrix,
    const double scale_factor,
    const bool compute_ks = true,
    const bool compute_cvm = true) {
  // Dimensions
  const int n_reps = centered_weights.nrow();
  const int n = centered_weights.ncol();
  const int n_centers = obs_order_matrix.nrow();
  const int n_parameters = score_block.ncol();

  // Check arguments
  if (!compute_ks && !compute_cvm) {
    Rcpp::stop("At least one of `compute_ks` and `compute_cvm` must be true.");
  }
  if (score_block.nrow() != n_reps) {
    Rcpp::stop("`score_block` has an incompatible number of rows.");
  }
  if (obs_order_matrix.ncol() != n ||
      tie_end_matrix.nrow() != n_centers ||
      tie_end_matrix.ncol() != n) {
    Rcpp::stop("Ordering and tie matrices have incompatible dimensions.");
  }
  if (correction_matrix.nrow() != n_centers * n ||
      correction_matrix.ncol() != n_parameters) {
    Rcpp::stop("The correction matrix has incompatible dimensions.");
  }

  // Statistics and work space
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
  const double cvm_denominator =
    static_cast<double>(n) * static_cast<double>(n);

  // Loop on the centers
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
      score_block.begin(),
      &lda,
      correction_center,
      &ldb,
      &beta,
      correction.begin(),
      &ldc FCONE FCONE
    );

    // Running sums of the weights
    std::fill(running.begin(), running.end(), 0.0);
    if (compute_cvm) {
      std::fill(center_cvm_sum.begin(), center_cvm_sum.end(), 0.0);
    }
    int threshold = 0;

    // Add the observations by increasing distance to the center
    for (int sorted_index = 0; sorted_index < n; ++sorted_index) {
      const int observation = obs_order_matrix(center, sorted_index) - 1;
      if (observation < 0 || observation >= n) {
        Rcpp::stop("`obs_order_matrix` contains an invalid index.");
      }
      const double* weight_column = centered_weights.begin() +
        static_cast<R_xlen_t>(observation) * n_reps;
      for (int rep = 0; rep < n_reps; ++rep) {
        running[static_cast<std::size_t>(rep)] += weight_column[rep];
      }

      // Evaluate the process at a radius once all its tied observations are in
      while (threshold < n &&
             tie_end_matrix(center, threshold) - 1 == sorted_index) {
        const double* correction_column = correction.begin() +
          static_cast<R_xlen_t>(threshold) * n_reps;
        for (int rep = 0; rep < n_reps; ++rep) {
          const double process = scale_factor *
            (running[static_cast<std::size_t>(rep)] - correction_column[rep]) /
            root_n;
          if (compute_ks) {
            const double absolute_process = std::abs(process);
            if (absolute_process > ks[rep]) {
              ks[rep] = absolute_process;
            }
          }
          if (compute_cvm) {
            center_cvm_sum[static_cast<std::size_t>(rep)] += process * process;
          }
        }
        ++threshold;
      }
    }
    // Every radius must have been visited
    if (threshold != n) {
      Rcpp::stop("`tie_end_matrix` must contain valid nondecreasing endpoints.");
    }
    // CvM: sum over centers
    if (compute_cvm) {
      for (int rep = 0; rep < n_reps; ++rep) {
        cvm_sum[rep] += center_cvm_sum[static_cast<std::size_t>(rep)];
      }
    }
  }

  // CvM: average over the n^2 pairs (center, radius)
  Rcpp::NumericVector cvm(n_reps, 0.0);
  if (compute_cvm) {
    for (int rep = 0; rep < n_reps; ++rep) {
      cvm[rep] = cvm_sum[rep] / cvm_denominator;
    }
  }
  return Rcpp::List::create(
    Rcpp::Named("ks") = ks,
    Rcpp::Named("cvm") = cvm,
    Rcpp::Named("cvm_sum") = cvm_sum
  );
}

// Joint profile for d((x, s), (omega, t)) =
// 0.5 * { arccos(x'omega) / pi + |s - t| }.  The conditional spherical
// profiles are represented by a row of Legendre coefficients at each time
// quadrature node.
// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_spherical_time_profile_block(
    Rcpp::NumericMatrix radii,
    Rcpp::NumericVector rho,
    Rcpp::NumericVector center_s,
    Rcpp::NumericVector time_nodes,
    Rcpp::NumericVector time_weights,
    Rcpp::NumericMatrix coefficients) {
  const int n_rows = radii.nrow();
  const int n_cols = radii.ncol();
  const int n_time = time_nodes.size();
  const int n_coefficients = coefficients.ncol();
  const int l_max = n_coefficients - 1;
  const double pi = 3.141592653589793238462643383279502884;

  if (rho.size() != n_rows || center_s.size() != n_rows) {
    Rcpp::stop("`rho` and `center_s` must have length nrow(`radii`).");
  }
  if (time_weights.size() != n_time || coefficients.nrow() != n_time) {
    Rcpp::stop("Time nodes, time weights, and coefficients have incompatible dimensions.");
  }
  if (n_coefficients < 1) {
    Rcpp::stop("`coefficients` must have at least one column.");
  }

  Rcpp::NumericMatrix out(n_rows, n_cols);
  Rcpp::NumericVector rho_clipped = Rcpp::clone(rho);
  for (int row = 0; row < n_rows; ++row) {
    if (!R_FINITE(center_s[row]) || !R_FINITE(rho_clipped[row])) {
      Rcpp::stop("`rho` and `center_s` must be finite.");
    }
    rho_clipped[row] = clip_unit(rho_clipped[row]);
  }

  // P_ell(rho) is shared by all temporal quadrature nodes.
  Rcpp::NumericMatrix rho_legendre(n_rows, l_max + 1);
  for (int row = 0; row < n_rows; ++row) {
    rho_legendre(row, 0) = 1.0;
    if (l_max >= 1) rho_legendre(row, 1) = rho_clipped[row];
  }
  for (int ell = 1; ell < l_max; ++ell) {
    const double factor_one = static_cast<double>(2 * ell + 1);
    const double factor_two = static_cast<double>(ell);
    const double denominator = static_cast<double>(ell + 1);
    for (int row = 0; row < n_rows; ++row) {
      rho_legendre(row, ell + 1) =
        (factor_one * rho_clipped[row] * rho_legendre(row, ell) -
          factor_two * rho_legendre(row, ell - 1)) / denominator;
    }
  }

  for (int node = 0; node < n_time; ++node) {
    if (!R_FINITE(time_nodes[node]) || !R_FINITE(time_weights[node])) {
      Rcpp::stop("Time nodes and weights must be finite.");
    }
    const double weight = time_weights[node];
    if (weight == 0.0) continue;
    for (int col = 0; col < n_cols; ++col) {
      for (int row = 0; row < n_rows; ++row) {
        const double radius = radii(row, col);
        if (!R_FINITE(radius)) Rcpp::stop("`radii` must be finite.");
        const double spherical_fraction = std::min(
          1.0,
          std::max(0.0, 2.0 * radius - std::abs(center_s[row] - time_nodes[node]))
        );
        const double x = std::cos(pi * spherical_fraction);
        double cdf = (x + 1.0) / 2.0;
        if (l_max >= 1) {
          double p_x_previous = 1.0;
          double p_x_current = x;
          for (int ell = 1; ell <= l_max; ++ell) {
            const double factor_one = static_cast<double>(2 * ell + 1);
            const double factor_two = static_cast<double>(ell);
            const double denominator = static_cast<double>(ell + 1);
            const double p_x_next =
              (factor_one * x * p_x_current - factor_two * p_x_previous) / denominator;
            cdf += coefficients(node, ell) * rho_legendre(row, ell) *
              (p_x_next - p_x_previous) / (2.0 * factor_one);
            p_x_previous = p_x_current;
            p_x_current = p_x_next;
          }
        }
        out(row, col) += weight * (1.0 - clip_probability(cdf));
      }
    }
  }

  for (int col = 0; col < n_cols; ++col) {
    for (int row = 0; row < n_rows; ++row) {
      out(row, col) = clip_probability(out(row, col));
    }
  }
  return out;
}

// Exact cache-friendly variant for row-wise sorted radii.  For a temporal
// node with delta = |center_s - time_node|, the spherical contribution is
// identically zero for radius <= delta / 2 and identically one for
// radius >= (1 + delta) / 2.  Binary searches isolate the only interval
// requiring the Legendre recurrence.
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
  const int n_coefficients = coefficients.ncol();
  const int l_max = n_coefficients - 1;
  const double pi = 3.141592653589793238462643383279502884;

  if (rho.size() != n_rows || center_s.size() != n_rows) {
    Rcpp::stop("`rho` and `center_s` must have length nrow(`radii`).");
  }
  if (time_weights.size() != n_time || coefficients.nrow() != n_time) {
    Rcpp::stop(
      "Time nodes, time weights, and coefficients have incompatible dimensions."
    );
  }
  if (n_coefficients < 1) {
    Rcpp::stop("`coefficients` must have at least one column.");
  }

  const std::size_t matrix_size =
    static_cast<std::size_t>(n_rows) * static_cast<std::size_t>(n_cols);
  std::vector<double> radii_row_major(matrix_size);
  std::vector<double> output_row_major(matrix_size, 0.0);
  std::vector<double> suffix_events(
    static_cast<std::size_t>(n_rows) *
      static_cast<std::size_t>(n_cols + 1),
    0.0
  );

  for (int row = 0; row < n_rows; ++row) {
    double previous = -std::numeric_limits<double>::infinity();
    for (int col = 0; col < n_cols; ++col) {
      const double value = radii(row, col);
      if (!R_FINITE(value)) {
        Rcpp::stop("`radii` must be finite.");
      }
      if (col > 0 && value < previous) {
        Rcpp::stop(
          "Every row of `radii` must be sorted in nondecreasing order."
        );
      }
      radii_row_major[
        static_cast<std::size_t>(row) * n_cols + col
      ] = value;
      previous = value;
    }
  }

  std::vector<double> rho_clipped(static_cast<std::size_t>(n_rows));
  std::vector<double> rho_legendre(
    static_cast<std::size_t>(n_rows) *
      static_cast<std::size_t>(l_max + 1),
    0.0
  );
  for (int row = 0; row < n_rows; ++row) {
    if (!R_FINITE(center_s[row]) || !R_FINITE(rho[row])) {
      Rcpp::stop("`rho` and `center_s` must be finite.");
    }
    rho_clipped[static_cast<std::size_t>(row)] = clip_unit(rho[row]);
    double* row_legendre =
      rho_legendre.data() +
      static_cast<std::size_t>(row) * (l_max + 1);
    row_legendre[0] = 1.0;
    if (l_max >= 1) {
      row_legendre[1] = rho_clipped[static_cast<std::size_t>(row)];
    }
    for (int ell = 1; ell < l_max; ++ell) {
      const double factor_one = static_cast<double>(2 * ell + 1);
      const double factor_two = static_cast<double>(ell);
      const double denominator = static_cast<double>(ell + 1);
      row_legendre[ell + 1] =
        (factor_one * rho_clipped[static_cast<std::size_t>(row)] *
           row_legendre[ell] -
         factor_two * row_legendre[ell - 1]) /
        denominator;
    }
  }

  std::vector<double> coefficient_rho(
    static_cast<std::size_t>(l_max + 1),
    0.0
  );

  for (int node = 0; node < n_time; ++node) {
    if (!R_FINITE(time_nodes[node]) || !R_FINITE(time_weights[node])) {
      Rcpp::stop("Time nodes and weights must be finite.");
    }
    const double quadrature_weight = time_weights[node];
    if (quadrature_weight == 0.0) {
      continue;
    }

    for (int row = 0; row < n_rows; ++row) {
      const double delta = std::abs(center_s[row] - time_nodes[node]);
      const double zero_threshold = delta / 2.0;
      const double one_threshold = (1.0 + delta) / 2.0;
      const double* row_radii =
        radii_row_major.data() +
        static_cast<std::size_t>(row) * n_cols;

      const int active_begin = static_cast<int>(
        std::upper_bound(
          row_radii,
          row_radii + n_cols,
          zero_threshold
        ) - row_radii
      );
      const int active_end = static_cast<int>(
        std::lower_bound(
          row_radii,
          row_radii + n_cols,
          one_threshold
        ) - row_radii
      );

      suffix_events[
        static_cast<std::size_t>(row) * (n_cols + 1) +
        active_end
      ] += quadrature_weight;

      if (active_begin >= active_end) {
        continue;
      }

      const double* row_legendre =
        rho_legendre.data() +
        static_cast<std::size_t>(row) * (l_max + 1);
      for (int ell = 1; ell <= l_max; ++ell) {
        coefficient_rho[static_cast<std::size_t>(ell)] =
          coefficients(node, ell) * row_legendre[ell];
      }

      for (int col = active_begin; col < active_end; ++col) {
        const double radius = row_radii[col];
        const double spherical_fraction =
          2.0 * radius - delta;
        const double x = std::cos(pi * spherical_fraction);
        double cdf = (x + 1.0) / 2.0;

        if (l_max >= 1) {
          double p_x_previous = 1.0;
          double p_x_current = x;
          for (int ell = 1; ell <= l_max; ++ell) {
            const double factor_one =
              static_cast<double>(2 * ell + 1);
            const double factor_two =
              static_cast<double>(ell);
            const double denominator =
              static_cast<double>(ell + 1);
            const double p_x_next =
              (factor_one * x * p_x_current -
               factor_two * p_x_previous) /
              denominator;
            cdf +=
              coefficient_rho[static_cast<std::size_t>(ell)] *
              (p_x_next - p_x_previous) /
              (2.0 * factor_one);
            p_x_previous = p_x_current;
            p_x_current = p_x_next;
          }
        }

        output_row_major[
          static_cast<std::size_t>(row) * n_cols + col
        ] += quadrature_weight *
          (1.0 - clip_probability(cdf));
      }
    }
  }

  Rcpp::NumericMatrix out(n_rows, n_cols);
  for (int row = 0; row < n_rows; ++row) {
    double suffix_weight = 0.0;
    for (int col = 0; col < n_cols; ++col) {
      suffix_weight += suffix_events[
        static_cast<std::size_t>(row) * (n_cols + 1) + col
      ];
      out(row, col) = clip_probability(
        output_row_major[
          static_cast<std::size_t>(row) * n_cols + col
        ] + suffix_weight
      );
    }
  }

  return out;
}
