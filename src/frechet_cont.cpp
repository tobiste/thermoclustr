// Exact continuous Frechet distance between two polygonal curves (Alt & Godau, 1995).
// Decision procedure on the free-space diagram (O(mn)), combined with a bisection
// on the radius between a lower bound (distances of the end points) and an upper
// bound (the discrete Frechet distance of the vertices). The result is accurate to
// a relative tolerance `tol` (default 1e-9).
#include <Rcpp.h>
#include <vector>
#include <algorithm>
#include <cmath>
using namespace Rcpp;

struct Iv { double lo, hi; bool ok; };
static const double EPS = 1e-12;

// points of segment (ax,ay)-(bx,by) within eps of c
static inline Iv free_iv(double ax, double ay, double bx, double by, double cx, double cy, double e) {
  double dx = bx - ax, dy = by - ay, fx = ax - cx, fy = ay - cy;
  double a = dx * dx + dy * dy, c = fx * fx + fy * fy - e * e;
  if (a < 1e-300) return {0.0, 1.0, c <= 0};
  double b = 2 * (dx * fx + dy * fy), disc = b * b - 4 * a * c;
  if (disc < 0) return {0, 0, false};
  double s = std::sqrt(disc), u1 = (-b - s) / (2 * a), u2 = (-b + s) / (2 * a);
  double lo = std::max(0.0, u1), hi = std::min(1.0, u2);
  return {lo, hi, lo <= hi + EPS};
}

// decision: is the (continuous) Frechet distance <= e ? (Alt & Godau)
static bool decide(const double* px, const double* py, int m, const double* qx, const double* qy, int n, double e,
                   std::vector<Iv>& AP, std::vector<Iv>& BQ) {
  auto d2 = [&](int i, int j) { double dx = px[i]-qx[j], dy = py[i]-qy[j]; return dx*dx+dy*dy; };
  double e2 = e * e;
  if (d2(0, 0) > e2 || d2(m-1, n-1) > e2) return false;
  if (m == 1 || n == 1) { // degenerate: all points within e of the single point
    for (int i = 0; i < m; i++) for (int j = 0; j < n; j++) if (d2(i, j) > e2) return false;
    return true;
  }
  // AP[i*n + j]: at Q vertex j along P segment i (i in 0..m-2); BQ[i*(n-1)... use (m)*(n) layout with j in 0..n-2
  auto ap = [&](int i, int j) -> Iv& { return AP[(size_t)i * n + j]; };
  auto bq = [&](int i, int j) -> Iv& { return BQ[(size_t)i * n + j]; };
  // boundary j = 0 along P
  for (int i = 0; i < m - 1; i++) {
    Iv f = free_iv(px[i], py[i], px[i+1], py[i+1], qx[0], qy[0], e);
    bool prev = (i == 0) ? true : (ap(i-1, 0).ok && ap(i-1, 0).hi >= 1 - EPS);
    ap(i, 0) = (f.ok && prev && f.lo <= EPS) ? Iv{0.0, f.hi, true} : Iv{0, 0, false};
  }
  for (int j = 0; j < n - 1; j++) {
    Iv f = free_iv(qx[j], qy[j], qx[j+1], qy[j+1], px[0], py[0], e);
    bool prev = (j == 0) ? true : (bq(0, j-1).ok && bq(0, j-1).hi >= 1 - EPS);
    bq(0, j) = (f.ok && prev && f.lo <= EPS) ? Iv{0.0, f.hi, true} : Iv{0, 0, false};
  }
  for (int i = 0; i < m - 1; i++) {
    for (int j = 0; j < n - 1; j++) {
      Iv bot = ap(i, j), lft = bq(i, j);
      // right edge: at P vertex i+1 along Q segment j
      Iv fr = free_iv(qx[j], qy[j], qx[j+1], qy[j+1], px[i+1], py[i+1], e);
      Iv ft = free_iv(px[i], py[i], px[i+1], py[i+1], qx[j+1], qy[j+1], e);
      Iv r{0, 0, false}, t{0, 0, false};
      if (fr.ok) {
        double lo = 2; if (bot.ok) lo = fr.lo; if (lft.ok) lo = std::min(lo, std::max(fr.lo, lft.lo));
        if (lo <= fr.hi + EPS && (bot.ok || lft.ok)) r = {std::max(lo, fr.lo), fr.hi, true};
      }
      if (ft.ok) {
        double lo = 2; if (lft.ok) lo = ft.lo; if (bot.ok) lo = std::min(lo, std::max(ft.lo, bot.lo));
        if (lo <= ft.hi + EPS && (bot.ok || lft.ok)) t = {std::max(lo, ft.lo), ft.hi, true};
      }
      bq(i + 1, j) = r; ap(i, j + 1) = t;
    }
  }
  return (bq(m-1, n-2).ok && bq(m-1, n-2).hi >= 1 - EPS) || (ap(m-2, n-1).ok && ap(m-2, n-1).hi >= 1 - EPS);
}

static double discrete_ub(const double* px, const double* py, int m, const double* qx, const double* qy, int n,
                          std::vector<double>& a, std::vector<double>& b) {
  auto d = [&](int i, int j) { double dx = px[i]-qx[j], dy = py[i]-qy[j]; return std::sqrt(dx*dx+dy*dy); };
  a[0] = d(0, 0); for (int j = 1; j < n; j++) a[j] = std::max(a[j-1], d(0, j));
  for (int i = 1; i < m; i++) { b[0] = std::max(a[0], d(i, 0));
    for (int j = 1; j < n; j++) b[j] = std::max(std::min(std::min(a[j], a[j-1]), b[j-1]), d(i, j));
    std::swap(a, b); }
  return a[n-1];
}

// [[Rcpp::export]]
double frechet_continuous_cpp(NumericMatrix P, NumericMatrix Q, double tol = 1e-9) {
  int m = P.nrow(), n = Q.nrow();
  std::vector<double> px(m), py(m), qx(n), qy(n);
  for (int i = 0; i < m; i++) { px[i] = P(i,0); py[i] = P(i,1); }
  for (int j = 0; j < n; j++) { qx[j] = Q(j,0); qy[j] = Q(j,1); }
  std::vector<Iv> AP((size_t)m * n), BQ((size_t)m * n); std::vector<double> a(n), b(n);
  double hi = discrete_ub(px.data(), py.data(), m, qx.data(), qy.data(), n, a, b);
  double lo = std::max(std::hypot(px[0]-qx[0], py[0]-qy[0]), std::hypot(px[m-1]-qx[n-1], py[m-1]-qy[n-1]));
  if (decide(px.data(), py.data(), m, qx.data(), qy.data(), n, lo, AP, BQ)) return lo;
  while (hi - lo > tol * std::max(1.0, hi)) {
    double mid = 0.5 * (lo + hi);
    if (decide(px.data(), py.data(), m, qx.data(), qy.data(), n, mid, AP, BQ)) hi = mid; else lo = mid;
  }
  return hi;
}

// [[Rcpp::export]]
NumericVector pairwise_frechet_continuous_cpp(const List& mats, double tol = 1e-9) {
  int n = mats.size(); NumericVector out((size_t)n * (n - 1) / 2); size_t k = 0;
  for (int j = 0; j < n - 1; j++) { NumericMatrix Q = mats[j];
    for (int i = j + 1; i < n; i++) { NumericMatrix P = mats[i]; out[k++] = frechet_continuous_cpp(P, Q, tol); }
    checkUserInterrupt(); }
  return out;
}