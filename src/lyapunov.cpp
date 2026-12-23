// lyapunov.cpp -- the doubling iteration behind solve_lyapunov(), in C++.
//
// Mirrors the R loop in solve_lyapunov() (R/solve-helpers.R) step for step:
//   X_{k+1} = X_k + A_k X_k A_k',   A_{k+1} = A_k A_k,
// stopping when every entry has settled at its own scale,
//   |dX_ij| <= tol * max( sqrt(|X_ii X_jj|), |X_ij| ),
// so that a block of states measured in small units is solved as accurately as
// the rest. An entry whose variances are round-off (a unit root that B does
// not drive) may never pass that test: the iterate at which the weaker test
// max|dX| <= tol * max|X| first held is kept, at most LYAP_EXTRA further
// doublings are tried, and that iterate is returned if they do not settle
// every entry. Gives up (converged = FALSE) on any
// non-finite entry so the R caller can run its stability gate and the
// vec/kronecker fallback. Only the iteration lives here: the zero-B shortcut,
// the spectral-radius gate and the fallback stay in R.
//
// The matrix products keep the R association ((A X) A') and go straight to
// dgemm, exactly as R's %*% does. Armadillo's own operator* would multiply
// matrices of order <= 4 with an emulated loop whose summation order differs
// from the BLAS routine, which moves the result in the last bit and, through
// a likelihood, the last bits of a posterior -- so the BLAS call is made
// explicitly and the solution is bit-identical to the R loop.

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

using Rcpp::List;
using Rcpp::_;

// C = A B through the BLAS (dgemm), no small-matrix shortcut.
static void blas_mm(const arma::mat& A, const arma::mat& B, arma::mat& C) {
  const arma::blas_int m = arma::blas_int(A.n_rows);
  const arma::blas_int n = arma::blas_int(B.n_cols);
  const arma::blas_int k = arma::blas_int(A.n_cols);
  C.set_size(A.n_rows, B.n_cols);
  if (C.n_elem == 0) return;
  const char t = 'N';
  const double one = 1.0, zero = 0.0;
  arma::blas::gemm<double>(&t, &t, &m, &n, &k, &one, A.memptr(), &m,
                           B.memptr(), &k, &zero, C.memptr(), &m);
}

// Doublings tried after the max-norm test holds. 2^40 > 1e12, past the slowest
// root solve_lyapunov() accepts as stationary (1 - 1e-10).
static const int LYAP_EXTRA = 60;

// Every entry of dX = X_new - X is within tol of its own scale.
static bool lyap_entrywise(const arma::mat& X_new, const arma::mat& X,
                           double tol) {
  const arma::vec sd = arma::sqrt(arma::abs(X_new.diag()));
  for (arma::uword j = 0; j < X_new.n_cols; ++j)
    for (arma::uword i = 0; i < X_new.n_rows; ++i) {
      const double a = std::fabs(X_new(i, j));
      if (std::fabs(X_new(i, j) - X(i, j)) > tol * std::max(sd[i] * sd[j], a))
        return false;
    }
  return true;
}

// [[Rcpp::export]]
List lyapunov_doubling_cpp(const arma::mat& A, const arma::mat& B,
                           int max_iter, double tol) {
  arma::mat X = B;
  arma::mat A_pow = A;
  arma::mat AX, X_new, At, A_next;
  bool converged = false;
  int iters = 0;
  arma::mat X_max;   // iterate at which the max-norm test first held
  for (int iter = 0; iter < max_iter; ++iter) {
    if (converged && iter >= iters + LYAP_EXTRA) break;
    if (!converged) iters = iter + 1;
    blas_mm(A_pow, X, AX);
    At = A_pow.t();
    blas_mm(AX, At, X_new);
    X_new += X;
    if (!X_new.is_finite()) break;
    const double diff = arma::abs(X_new - X).max();
    if (!std::isfinite(diff)) break;
    if (diff <= tol * arma::abs(X_new).max()) {
      // The R loop returns the PREVIOUS iterate X here, not X_new.
      if (!converged) {
        converged = true;
        X_max = X;
      }
      if (lyap_entrywise(X_new, X, tol)) {
        X_max = X;
        break;
      }
    }
    blas_mm(A_pow, A_pow, A_next);
    A_pow = A_next;
    if (!A_pow.is_finite()) break;
    X = X_new;
  }
  if (converged) X = X_max;
  return List::create(_["X"] = X, _["converged"] = converged,
                      _["iter"] = iters);
}
