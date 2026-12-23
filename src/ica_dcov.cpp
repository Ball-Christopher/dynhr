// ica_dcov.cpp -- distance-covariance contrast of the ICA rotation search.
//
// S is n x K (rows = observations). Returns
//   sum_{k<K} U(S[, k], S[, (k+1):K]),
// U the unbiased squared distance covariance. With a, b the two distance
// matrices, a_i. their row sums and a.. their totals (Huo & Szekely 2016),
//   n(n-3) U = sum_{i!=j} a_ij b_ij - 2/(n-2) sum_i a_i. b_i.
//              + a.. b.. / ((n-1)(n-2)).
// One pass over the pairs, O(n^2 K) time and O(n K) memory.

#include <Rcpp.h>
#include <cmath>
#include <vector>

// [[Rcpp::export]]
double ica_dcov_contrast_cpp(const Rcpp::NumericMatrix& S) {
  const int n = S.nrow(), K = S.ncol();
  if (n < 4) Rcpp::stop("ica_dcov_contrast: at least 4 observations needed.");
  if (K < 2) return 0.0;
  const int P = K - 1;                 // number of (component, rest) pairs
  std::vector<double> ra(static_cast<size_t>(n) * P, 0.0),
      rb(static_cast<size_t>(n) * P, 0.0), sab(P, 0.0), a(n), b(n), r2(n);
  for (int i = 1; i < n; ++i) {
    for (int j = 0; j < i; ++j) r2[j] = 0.0;
    for (int k = P; k >= 1; --k) {
      const double* sk = S.begin() + static_cast<R_xlen_t>(n) * k;
      const double* sp = S.begin() + static_cast<R_xlen_t>(n) * (k - 1);
      const double xk = sk[i], xp = sp[i];
      double* A = &ra[static_cast<size_t>(n) * (k - 1)];
      double* B = &rb[static_cast<size_t>(n) * (k - 1)];
      for (int j = 0; j < i; ++j) {
        const double d = xk - sk[j];
        r2[j] += d * d;
        b[j] = std::sqrt(r2[j]);
        a[j] = std::fabs(xp - sp[j]);
        A[j] += a[j];
        B[j] += b[j];
      }
      double sa = 0.0, sb = 0.0, s = 0.0;
      for (int j = 0; j < i; ++j) {
        sa += a[j];
        sb += b[j];
        s += a[j] * b[j];
      }
      A[i] += sa;
      B[i] += sb;
      sab[k - 1] += 2.0 * s;
    }
    if ((i & 1023) == 0) Rcpp::checkUserInterrupt();
  }
  const double dn = n;
  double out = 0.0;
  for (int k = 0; k < P; ++k) {
    const double* A = &ra[static_cast<size_t>(n) * k];
    const double* B = &rb[static_cast<size_t>(n) * k];
    double ta = 0.0, tb = 0.0, tab = 0.0;
    for (int i = 0; i < n; ++i) {
      ta += A[i];
      tb += B[i];
      tab += A[i] * B[i];
    }
    out += (sab[k] - 2.0 * tab / (dn - 2.0) +
            ta * tb / ((dn - 1.0) * (dn - 2.0))) / (dn * (dn - 3.0));
  }
  return out;
}
