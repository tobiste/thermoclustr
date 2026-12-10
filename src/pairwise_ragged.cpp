// Pairwise distances between piecewise-linear time-temperature paths without a
// dense path x time matrix. Each pair is evaluated on its own merged set of
// vertex times inside the common interval [lo, hi], so memory is O(n + output)
// and no global time grid is needed.
//
// mode 0: uniform distance  max_t |T_A(t) - T_B(t)|   (exact at breakpoints)
// mode 1: L1  (1/(hi-lo)) int |T_A - T_B| dt           (exact, triangles at crossings)
// mode 2: L2  sqrt((1/(hi-lo)) int (T_A - T_B)^2 dt)  (exact, closed form per piece)
//
// Paths are concatenated: vertices of path i are tt[off[i]..off[i+1]-1] (ascending
// time, no duplicates), with temperatures TT at the same positions.
// [[Rcpp::plugins(openmp)]]
#include <Rcpp.h>
#include <cmath>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;

// value of a piecewise-linear path at time x; `ptr` is advanced monotonically
static inline double eval_path(const double* t, const double* T, int m, double x, int& ptr) {
  while (ptr < m - 2 && t[ptr + 1] < x) ptr++;
  const double t0 = t[ptr], t1 = t[ptr + 1];
  const double w = (x - t0) / (t1 - t0);
  return T[ptr] + w * (T[ptr + 1] - T[ptr]);
}

// [[Rcpp::export]]
NumericVector pairwise_dist_ragged_cpp(NumericVector tt, NumericVector TT, IntegerVector off,
                                       double lo, double hi, int mode = 1, bool normalize = true,
                                       int threads = 0) {
  const int n = off.size() - 1;
  if (n < 2) stop("At least two paths are required.");
  if (!(hi > lo)) stop("The common interval is empty.");
  if (mode < 0 || mode > 2) stop("mode must be 0 (Time), 1 (L1) or 2 (L2).");
  const double* T_t = REAL(tt);
  const double* T_T = REAL(TT);
  const double dur = hi - lo;
  const int off0 = off[0];
  // raw offsets (copy to plain ints so the parallel region touches no R objects)
  std::vector<int> oo(n + 1);
  for (int i = 0; i <= n; i++) oo[i] = off[i] - off0;
  const double* tvec = T_t + off0;
  const double* Tvec = T_T + off0;

  // position of pair (j, i), j < i, in the lower-triangle order of a dist object
  std::vector<size_t> row_start(n);
  size_t acc = 0;
  for (int j = 0; j < n; j++) { row_start[j] = acc; acc += (size_t)(n - 1 - j); }

  std::vector<double> out(acc);

#ifdef _OPENMP
  if (threads > 0) omp_set_num_threads(threads);
#endif

  // each row j is independent: write only to its own block of `out`
  #pragma omp parallel
  {
    std::vector<double> bp, dv;
    bp.reserve(4096); dv.reserve(4096);

    #pragma omp for schedule(dynamic, 16)
    for (int j = 0; j < n - 1; j++) {
      const int aj = oo[j], nj = oo[j + 1] - aj;
      const double* ta = tvec + aj; const double* Ta = Tvec + aj;
      for (int i = j + 1; i < n; i++) {
        const int ai = oo[i], ni = oo[i + 1] - ai;
        const double* tb = tvec + ai; const double* Tb = Tvec + ai;

        bp.clear();
        bp.push_back(lo);
        int ka = 0, kb = 0;
        while (ka < nj && ta[ka] <= lo) ka++;
        while (kb < ni && tb[kb] <= lo) kb++;
        while (ka < nj || kb < ni) {
          double x;
          if (kb >= ni || (ka < nj && ta[ka] <= tb[kb])) x = ta[ka++];
          else x = tb[kb++];
          if (x >= hi) break;
          if (x > bp.back()) bp.push_back(x);
        }
        bp.push_back(hi);

        const int nb = (int)bp.size();
        dv.resize(nb);
        int pa = 0, pb = 0;
        for (int k = 0; k < nb; k++) {
          const double x = bp[k];
          dv[k] = eval_path(ta, Ta, nj, x, pa) - eval_path(tb, Tb, ni, x, pb);
        }

        double s = 0.0;
        if (mode == 0) {
          for (int k = 0; k < nb; k++) s = std::max(s, std::fabs(dv[k]));
        } else {
          for (int k = 0; k < nb - 1; k++) {
            const double h = bp[k + 1] - bp[k], d0 = dv[k], d1 = dv[k + 1];
            if (mode == 1) {
              if (d0 * d1 >= 0) s += h * 0.5 * (std::fabs(d0) + std::fabs(d1));
              else s += h * 0.5 * (d0 * d0 + d1 * d1) / (std::fabs(d0) + std::fabs(d1));
            } else {
              s += h * (d0 * d0 + d0 * d1 + d1 * d1) / 3.0;
            }
          }
          if (mode == 2) s = std::sqrt(normalize ? s / dur : s);
          else if (normalize) s /= dur;
        }
        out[row_start[j] + (size_t)(i - j - 1)] = s;
      }
    }
  }

  NumericVector res(out.size());
  for (size_t k = 0; k < out.size(); k++) res[k] = out[k];
  return res;
}
