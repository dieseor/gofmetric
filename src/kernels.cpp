#include <Rcpp.h>
#include <Rmath.h>
#include <algorithm>
#include <cmath>
#include <vector>
#include <limits>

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

// Next Legendre polynomial value, from the two previous ones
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

// Evaluate the projected CDF from the Legendre coefficients.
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

// Evaluate the projected CDF at multiple thresholds and centers using Legendre
// coefficients.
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

// Maximum and sum of squares of each bootstrap replicate over the balls with a
// common center. The process is the mass inside ball j minus the change of the
// null profile, theta_change %*% derivative[j, ]. `nearest` sorts the
// observations by their distance to the center and inside[j] counts those in
// ball j.
// [[Rcpp::export]]
Rcpp::List cpp_ball_statistics(const Rcpp::NumericMatrix& mass,
                               const Rcpp::IntegerVector& nearest,
                               const Rcpp::IntegerVector& inside,
                               const Rcpp::NumericMatrix& theta_change,
                               const Rcpp::NumericMatrix& derivative) {
  // The R caller builds all matrices with matching dimensions and orders
  const int B = mass.nrow(), n = mass.ncol(), p = theta_change.ncol();
  Rcpp::NumericVector ks(B), cvm(B);
  std::vector<double> ball_mass(B, 0.0), process(B);
  int added = 0;
  for (int j = 0; j < n; ++j) {
    // Evaluate the empirical distance profile using the bootstrap weights:
    // expand the ball up to its radius, with all the observations tied there
    while (added < inside[j]) {
      const double* column = &mass(0, nearest[added++] - 1);
      for (int b = 0; b < B; ++b) ball_mass[b] += column[b];
    }
    // Subtract the correction for parameter estimation
    process = ball_mass;
    for (int k = 0; k < p; ++k) {
      const double* column = &theta_change(0, k);
      const double slope = derivative(j, k);
      for (int b = 0; b < B; ++b) process[b] -= slope * column[b];
    }
    for (int b = 0; b < B; ++b) {
      const double value = std::abs(process[b]);
      if (value > ks[b] || std::isnan(value)) ks[b] = value;
      cvm[b] += value * value;
    }
  }
  return Rcpp::List::create(Rcpp::Named("ks") = ks, Rcpp::Named("cvm") = cvm);
}

// Evaluate the spherical time mixture profiles by integrating the conditional
// spatial probabilities over time. Each time node only needs the Legendre
// recurrence at the radii where its conditional probability is not zero or one.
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

  // Work space of a row (radii sorted by the R caller)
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

      // Probability one from active_end on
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
