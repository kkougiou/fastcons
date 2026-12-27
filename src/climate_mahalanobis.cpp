#include <Rcpp.h>
#include <algorithm>
#include <cmath>

// [[Rcpp::export(rng = false)]]
Rcpp::NumericVector climate_mahalanobis_cpp(Rcpp::NumericMatrix climate,
                                           Rcpp::NumericVector center,
                                           Rcpp::NumericMatrix whitening,
                                           int n_threads = 1) {
  const int cells = climate.nrow();
  const int variables = climate.ncol();
  const int components = whitening.ncol();
  if (center.size() != variables || whitening.nrow() != variables || components < 1) {
    Rcpp::stop("Climate distance dimensions do not match.");
  }
  const double* values = REAL(climate);
  const double* mean = REAL(center);
  const double* transform = REAL(whitening);
  Rcpp::NumericVector result(cells, NA_REAL);
  double* distance = REAL(result);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(n_threads) if(n_threads > 1 && cells >= 256)
#else
  (void)n_threads;
#endif
  for (int cell = 0; cell < cells; ++cell) {
    double squared = 0.0;
    for (int axis = 0; axis < components; ++axis) {
      double coordinate = 0.0;
      for (int variable = 0; variable < variables; ++variable) {
        const auto offset = static_cast<size_t>(variable) * cells + cell;
        const auto weight = static_cast<size_t>(axis) * variables + variable;
        coordinate += (values[offset] - mean[variable]) * transform[weight];
      }
      squared += coordinate * coordinate;
    }
    if (std::isfinite(squared)) distance[cell] = std::sqrt(squared);
  }
  return result;
}
