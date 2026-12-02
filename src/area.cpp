// Pairwise L1 (area) and L2 distances between piecewise-linear functions T_i(t)
// that are sampled at the common grid of all vertex times.
//
// Between two neighbouring grid times the difference d(t) = T_i(t) - T_j(t) of
// two piecewise-linear paths is linear, so both integrals are exact:
//   L1: int |d| dt   (the area between the two paths); if d changes sign, the
//       crossing point is located and both triangles are added,
//   L2: int d^2 dt = h (d0^2 + d0 d1 + d1^2) / 3.
// `M` is an n x G matrix (one path per row), `t` the G grid times (increasing).
// Returns the lower triangle in the order of a `dist` object. The loop over
// the first path of every pair is independent, so it is the natural place for
// OpenMP; at about 1e8 grid cells per second the serial version needs only
// seconds for hundreds of paths (see the benchmark in the tests).
#include <Rcpp.h>
#include <cmath>
using namespace Rcpp;

// [[Rcpp::export]]
NumericVector pairwise_area_cpp(NumericMatrix M, NumericVector t, int p = 1, bool normalize = true) {
  const int n = M.nrow(), G = M.ncol();
  if (G != t.size()) stop("Number of grid times must equal the number of columns of M.");
  if (p != 1 && p != 2) stop("p must be 1 or 2.");
  if (G < 2) stop("At least two grid times are required.");
  
  // row-major copy: consecutive grid values of one path are adjacent in memory
  std::vector<double> R((size_t)n * G);
  for (int i = 0; i < n; i++) for (int k = 0; k < G; k++) R[(size_t)i * G + k] = M(i, k);
  std::vector<double> h(G - 1);
  for (int k = 0; k < G - 1; k++) h[k] = t[k + 1] - t[k];
  const double dur = t[G - 1] - t[0];
  
  NumericVector out((size_t)n * (n - 1) / 2);
  size_t pos = 0;
  for (int j = 0; j < n - 1; j++) {
    const double* a = &R[(size_t)j * G];
    for (int i = j + 1; i < n; i++) {
      const double* b = &R[(size_t)i * G];
      double s = 0.0, d0 = a[0] - b[0];
      for (int k = 0; k < G - 1; k++) {
        const double d1 = a[k + 1] - b[k + 1];
        if (p == 1) {
          if (d0 * d1 >= 0) s += h[k] * 0.5 * (std::fabs(d0) + std::fabs(d1));
          else s += h[k] * 0.5 * (d0 * d0 + d1 * d1) / (std::fabs(d0) + std::fabs(d1));
        } else {
          s += h[k] * (d0 * d0 + d0 * d1 + d1 * d1) / 3.0;
        }
        d0 = d1;
      }
      if (p == 2) s = std::sqrt(normalize ? s / dur : s);
      else if (normalize) s /= dur;
      out[pos++] = s;
    }
  }
  return out;
}