#include <Rcpp.h>
#include <cmath>

// Gegenbauer polynomial C_k^lambda(cos(theta)), with lambda = (p - 2) / 2 and
// p >= 3, by the three-term recurrence.
// [[Rcpp::export]]
Rcpp::NumericVector cpp_gegen_polyn(Rcpp::NumericVector theta, int k, int p) {
  Rcpp::NumericVector out(theta.size(), 1.0);
  if (k == 0) return out;
  const double lambda = (p - 2.0) / 2.0;
  for (R_xlen_t j = 0; j < theta.size(); ++j) {
    const double x = std::cos(theta[j]);
    double previous = 1.0;
    double current = 2.0 * lambda * x;
    for (R_xlen_t n = 2; n <= k; ++n) {
      const double next = (2.0 * (n + lambda - 1.0) * x * current -
                           (n + 2.0 * lambda - 2.0) * previous) / n;
      previous = current;
      current = next;
    }
    out[j] = current;
  }
  return out;
}
