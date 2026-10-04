#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

// Independent standard three-term Gegenbauer recurrence. The R interface
// follows sphunif::Gegen_polyn; that function uses GSL for p > 2.
// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_gegen_polyn(Rcpp::NumericVector theta,
                                     Rcpp::IntegerVector k, const int p) {
  const int n_theta = theta.size();
  const int n_k = k.size();
  Rcpp::NumericMatrix out(n_k, n_theta);
  if (p == 2) {
    for (int j = 0; j < n_theta; ++j) {
      for (int i = 0; i < n_k; ++i) {
        out(i, j) = std::cos(k[i] * theta[j]);
      }
    }
    return out;
  }

  const int max_k = *std::max_element(k.begin(), k.end());
  const double lambda = (p - 2.0) / 2.0;
  std::vector<double> values(max_k + 1);
  for (int j = 0; j < n_theta; ++j) {
    const double x = std::cos(theta[j]);
    values[0] = 1.0;
    if (max_k >= 1) values[1] = 2.0 * lambda * x;
    for (int n = 2; n <= max_k; ++n) {
      values[n] = (2.0 * (n + lambda - 1.0) * x * values[n - 1] -
                   (n + 2.0 * lambda - 2.0) * values[n - 2]) / n;
    }
    for (int i = 0; i < n_k; ++i) out(i, j) = values[k[i]];
  }
  return out;
}
