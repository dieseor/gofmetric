#include <Rcpp.h>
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
Rcpp::NumericMatrix cpp_legendre_matrix(const Rcpp::NumericVector& x,
                                        const int l_max) {
  if (l_max < 0) {
    Rcpp::stop("l_max must be a nonnegative integer.");
  }
  const int n = x.size();
  Rcpp::NumericMatrix out(n, l_max + 1);
  for (int i = 0; i < n; ++i) {
    const double z = clip_unit(x[i]);
    out(i, 0) = 1.0;
    if (l_max >= 1) out(i, 1) = z;
    for (int ell = 1; ell < l_max; ++ell) {
      out(i, ell + 1) = legendre_next(ell, z, out(i, ell), out(i, ell - 1));
    }
  }
  return out;
}

// CDFs at the thresholds x of the densities sum_ell coefs(ell, k) P_ell / 2 on
// [-1, 1], where coefs(0, k) = 1. The integral of (2 ell + 1) P_ell up to x is
// P_{ell + 1}(x) - P_{ell - 1}(x).
// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_legendre_cdf(const Rcpp::NumericVector& x,
                                     const Rcpp::NumericMatrix& coefs) {
  const int n = x.size(), m = coefs.ncol(), l_max = coefs.nrow() - 1;
  const double* threshold = x.begin();
  Rcpp::NumericMatrix cdf(n, m);
  for (int k = 0; k < m; ++k) cdf(Rcpp::_, k) = (x + 1.0) / 2.0;
  std::vector<double> previous(n, 1.0), current(threshold, threshold + n);
  std::vector<double> next(n), integral(n);
  for (int ell = 1; ell <= l_max; ++ell) {
    for (int i = 0; i < n; ++i) {
      next[i] = legendre_next(ell, threshold[i], current[i], previous[i]);
      integral[i] = (next[i] - previous[i]) / (2 * ell + 1);
    }
    for (int k = 0; k < m; ++k) {
      const double weight = coefs(ell, k) / 2.0;
      double* column = &cdf(0, k);
      for (int i = 0; i < n; ++i) column[i] += weight * integral[i];
    }
    previous.swap(current);
    current.swap(next);
  }
  std::transform(cdf.begin(), cdf.end(), cdf.begin(), clip_probability);
  return cdf;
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
