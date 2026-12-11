#include <Rcpp.h>
using namespace Rcpp;

// Pooled within-cluster dispersion W_k = sum_r (1 / n_r) * sum_{i < j, i,j in r} d_ij^2
// (Tibshirani, Walther & Hastie, 2001, with squared dissimilarities in place of
// squared Euclidean distances). Works directly on the lower triangle of a "dist"
// object (column-major order), so no n x n matrix is created.
//
// [[Rcpp::export]]
double within_dispersion_cpp(NumericVector d, int n, IntegerVector labels, int K) {
  if (labels.size() != n) stop("labels must have length n");
  std::vector<double> ss(K, 0.0);
  std::vector<double> nr(K, 0.0);
  for (int r = 0; r < n; r++) {
    int lr = labels[r];
    if (lr < 1 || lr > K) stop("labels must be in 1..K");
    nr[lr - 1] += 1.0;
  }
  R_xlen_t idx = 0;
  for (int i = 0; i < n - 1; i++) {
    int li = labels[i] - 1;
    for (int j = i + 1; j < n; j++, idx++) {
      if (labels[j] - 1 == li) {
        double v = d[idx];
        ss[li] += v * v;
      }
    }
  }
  double W = 0.0;
  for (int k = 0; k < K; k++) {
    if (nr[k] > 0) W += ss[k] / nr[k];
  }
  return W;
}