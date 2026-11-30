#include <Rcpp.h>
using namespace Rcpp;

// Directed Hausdorff distance (squared) from P to Q with early termination
// (Taha & Hanbury, 2015): once the nearest neighbour of a point of P is closer
// than the largest nearest-neighbour distance found so far (cmax), the point
// cannot increase the maximum and the scan of Q stops. The scan of Q starts at
// the nearest neighbour of the previous point of P, because consecutive points of
// a path have neighbouring nearest points. The result is exact.
static double directed_hausdorff_sq(const double* px, const double* py, int m,
                                    const double* qx, const double* qy, int n,
                                    double cmax) {
  int start = 0;
  for (int i = 0; i < m; i++) {
    double mind = R_PosInf;
    int arg = start;
    bool below = false;
    for (int s = 0; s < n; s++) {
      int j = start + s;
      if (j >= n) j -= n;
      double dx = px[i] - qx[j];
      double dy = py[i] - qy[j];
      double d2 = dx * dx + dy * dy;
      if (d2 < mind) {
        mind = d2;
        arg = j;
        if (mind <= cmax) { below = true; break; }
      }
    }
    start = arg;
    if (!below && mind > cmax) cmax = mind;
  }
  return cmax;
}

// [[Rcpp::export]]
NumericVector pairwise_hausdorff_early_cpp(const List& mats) {
  int n = mats.size();
  std::vector<NumericMatrix> M(n);
  for (int i = 0; i < n; i++) M[i] = as<NumericMatrix>(mats[i]);
  
  NumericVector out((size_t)n * (n - 1) / 2);
  size_t k = 0;
  // order of stats::dist: column-wise lower triangle
  for (int j = 0; j < n - 1; j++) {
    for (int i = j + 1; i < n; i++) {
      const NumericMatrix& P = M[i];
      const NumericMatrix& Q = M[j];
      int m = P.nrow(), q = Q.nrow();
      if (m == 0 || q == 0) {
        out[k++] = NA_REAL;
        continue;
      }
      const double* px = &P[0]; const double* py = px + m;
      const double* qx = &Q[0]; const double* qy = qx + q;
      double c = directed_hausdorff_sq(px, py, m, qx, qy, q, 0.0);
      c = directed_hausdorff_sq(qx, qy, q, px, py, m, c);
      out[k++] = std::sqrt(c);
    }
    if (j % 16 == 0) checkUserInterrupt();
  }
  return out;
}
