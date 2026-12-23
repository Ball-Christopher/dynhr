###############################################################################
#  dynhr_backend.R
#  General-purpose state-space toolkit for dynhr.
#  Dependencies: base R + Matrix (for the Schur decomposition in .build_P0_Q2).
###############################################################################

# =============================================================================
# 0.  HELPERS
# =============================================================================

## `%||%` is now defined once in R/utils-pipe.R (loaded first via Collate).
## Local definition removed during phase-0 packaging.

.sym <- function(X) (X + t(X)) / 2

## NOTE: .solve_lyapunov() used to be a SECOND, direct-
## kronecker Lyapunov solver defined here.  It is now a one-line alias of the
## package's single solve_lyapunov() (R/solve-helpers.R), which keeps the same
## NaN-on-nonstationary contract but also converges on highly non-normal but
## stable transition matrices where the kron rcond gate falsely fired.


#' Robust Cholesky decomposition with diagonal fallback
#'
#' Computes t(chol(Sigma)) for a covariance matrix Sigma. If Sigma is not
#' positive definite, falls back to diag(sqrt(diag(Sigma))).
#' @param Sigma Covariance matrix
#' @param n     Dimension
#' @return Lower triangular factor (n x n)
#' @noRd
.robust_chol <- function(Sigma, n) {
  eig_vals <- eigen(Sigma, symmetric = TRUE, only.values = TRUE)$values
  if (min(eig_vals) > .Machine$double.eps * max(eig_vals) * n) {
    t(chol(Sigma))
  } else {
    diag(sqrt(pmax(diag(Sigma), 0)), nrow = n)
  }
}


## ---- The one rule for "is this state transition stationary?" ----------------
## A unit root computed by eigen() / QZ lands on either side of one: 1 - 3e-16
## passed a plain "< 1" test and a Lyapunov solve, which returned a variance of
## order 1e15 that the filter then used as its prior. A root within
## .UNIT_ROOT_MARGIN of the unit circle is therefore a unit root. The margin is
## far above eigenvalue round-off and far below any near-unit root a user can
## mean (1 - 1e-5, 1 - 1e-8).
## A DEFECTIVE unit root (Jordan block of size k, e.g. an I(2) trend) scatters
## its k computed eigenvalues by about eps^(1/k) around it, but their mean stays
## accurate, so at least one of them has modulus >= 1 - round-off: the radius
## test below still finds it. Which eigenvalues belong to the unit-root block is
## decided by .unit_root_flags().
.UNIT_ROOT_MARGIN <- 1e-10

.tt_has_unit_root <- function(TT, dr = NULL) {
  nrow(TT) > 0L && .state_radius(TT, dr) >= 1 - .UNIT_ROOT_MARGIN
}

## The stationary initial covariance of (TT, QQ), or NULL when there is none
## (a unit or explosive root driven by the shocks; solve_lyapunov() applies the
## margin). A unit root no shock moves -- a constant, a deterministic trend --
## has one: it stays at its steady state. The Kalman filters, the smoother and
## the gradient kernels all decide through this function, so they take the same
## branch.
## `P0`: a Lyapunov solution already computed by the caller.
.kf_stationary_P0 <- function(TT, QQ, dr = NULL, P0 = NULL) {
  if (nrow(TT) == 0L) return(matrix(0, 0L, 0L))
  if (is.null(P0)) P0 <- solve_lyapunov(TT, QQ)
  ## Near the unit circle also require a usable covariance.
  if (.state_radius(TT, dr) > 1 - 1e-6 && !.kf_stationary_P0_ok(P0))
    return(NULL)
  P0
}

## Which of the eigenvalues `ev` belong to the unit-root block: modulus within
## ur_tol of one (with explosive = TRUE also everything outside), or member of a
## numerically defective cluster -- k eigenvalues no further than 1e-12^(1/k)
## from their mean -- whose MEAN is such a root.
.unit_root_flags <- function(ev, ur_tol = 1e-6, explosive = FALSE) {
  on_circle <- function(m) m > 1 - ur_tol & (explosive | m < 1 + ur_tol)
  flag <- on_circle(Mod(ev))
  for (i in which(Mod(ev) > 0.95 & Mod(ev) < 1.05)) {
    near <- order(Mod(ev - ev[i]))
    for (k in seq_along(ev)[-1L]) {
      j <- near[seq_len(k)]
      centre <- mean(ev[j])
      if (max(Mod(ev[j] - centre)) <= 1e-12^(1 / k) && on_circle(Mod(centre)))
        flag[j] <- TRUE
    }
  }
  flag
}

## Split the state space of F_mat into its unit-root invariant subspace and
## the orthogonal complement: returns U (orthogonal), T = U' F_mat U and nunit,
## with U[, 1:nunit] spanning the unit-root subspace (cointegrated directions
## included) and T[unit, stable] the only coupling block, T[stable, unit] = 0.
##
## The real Schur form is reordered block by block (1x1 real eigenvalues, 2x2
## complex pairs). A unit block is moved ahead of the stable blocks before it
## through the Sylvester equation T_aa X - X T_bb = -T_ab: the columns of
## rbind(X, I) span the invariant subspace of T_bb. A pairwise 1x1 swap is not
## enough -- it destroys a complex pair that stands ahead of the unit root.
##
## Which blocks are unit roots: .unit_root_flags() (modulus within ur_tol of
## one, defective clusters included); with explosive = TRUE roots outside the
## unit circle are put in the same block.
.unit_root_split <- function(F_mat, ur_tol = 1e-6, explosive = FALSE) {
  n <- nrow(F_mat)
  if (n == 0L) return(list(T = F_mat, U = F_mat, nunit = 0L))
  schur <- Matrix::Schur(Matrix::Matrix(F_mat, sparse = FALSE))
  Ts <- as.matrix(schur@T)
  U  <- as.matrix(schur@Q)

  ## Eigenvalue of every diagonal position, before any reordering (moving a
  ## block leaves the positions after it untouched).
  ev <- complex(n)
  i <- 1L
  while (i <= n) {
    p <- if (i < n && Ts[i + 1L, i] != 0) 2L else 1L
    ev[i:(i + p - 1L)] <- if (p == 1L) Ts[i, i] else
      eigen(Ts[i:(i + 1L), i:(i + 1L)], symmetric = FALSE,
            only.values = TRUE)$values
    i <- i + p
  }
  is_unit <- .unit_root_flags(ev, ur_tol, explosive)

  nunit <- 0L
  i <- 1L
  while (i <= n) {
    p <- if (i < n && Ts[i + 1L, i] != 0) 2L else 1L
    if (any(is_unit[i:(i + p - 1L)])) {
      a <- nunit + seq_len(i - 1L - nunit)
      if (length(a) > 0L) {
        b <- i:(i + p - 1L)
        idx <- c(a, b)
        M <- diag(p) %x% Ts[a, a, drop = FALSE] -
          t(Ts[b, b, drop = FALSE]) %x% diag(length(a))
        X <- matrix(solve(M, -as.vector(Ts[a, b, drop = FALSE])), length(a), p)
        G <- qr.Q(qr(rbind(X, diag(p))), complete = TRUE)
        Ts[idx, ] <- crossprod(G, Ts[idx, , drop = FALSE])
        Ts[, idx] <- Ts[, idx, drop = FALSE] %*% G
        U[, idx]  <- U[, idx, drop = FALSE] %*% G
        Ts[idx[-seq_len(p)], idx[seq_len(p)]] <- 0
      }
      nunit <- nunit + p
    }
    i <- i + p
  }
  list(T = Ts, U = U, nunit = nunit)
}

## Initial state covariance for lik_init = "kappa": diffuse_scale on the
## unit-root (and explosive) subspace, the stationary covariance of the
## complementary block on its orthogonal complement, and no covariance between
## the two -- the finite-kappa analogue of .kf_diffuse_P0()'s (P_inf, P_star),
## so kappa likelihood ratios converge to the exact diffuse ones. Invariant to
## the ordering of the states.
.build_P0 <- function(F_mat, GQG, diffuse_scale = .DIFFUSE_SCALE, tol = .LYAP_TOL) {
  n <- nrow(F_mat)
  split <- .unit_root_split(F_mat, explosive = TRUE)
  if (split$nunit == 0L) {
    P <- diag(1, n)
    for (iter in 1:500) {
      P_new <- F_mat %*% P %*% t(F_mat) + GQG
      ## RELATIVE convergence: an absolute `tol` stopped a
      ## small-scale model (P ~1e-9) with P0 wrong in its leading digits and
      ## never let a large-scale one converge. Relative to max|P_new|, as in
      ## solve_lyapunov() and the Kalman steady-state lock.
      if (max(abs(P_new - P)) <= tol * max(abs(P_new))) return(.sym(P_new))
      if (any(!is.finite(P_new)) || max(abs(P_new)) > 1e20) break
      P <- P_new
    }
    return(.sym(.solve_lyapunov(F_mat, GQG)))
  }
  u <- seq_len(split$nunit)
  P0 <- diffuse_scale * tcrossprod(split$U[, u, drop = FALSE])
  if (split$nunit < n) {
    U_s <- split$U[, -u, drop = FALSE]
    P_s <- .solve_lyapunov(split$T[-u, -u, drop = FALSE],
                           crossprod(U_s, GQG %*% U_s))
    if (!all(is.finite(P_s)))
      .dynhr_abort(".build_P0: the stationary block of the transition matrix ",
                   "has no finite covariance.")
    P0 <- P0 + U_s %*% tcrossprod(.sym(P_s), U_s)
  }
  .sym(P0)
}

.build_P0_Q2 <- function(F_mat, GQG, const = NULL, ur_tol = 1e-6) {
  ## ur_tol kept as 1e-6 — threshold for unit-root detection is model-specific.
  n <- nrow(F_mat)
  if (is.null(const)) const <- rep(0, n)

  split <- .unit_root_split(F_mat, ur_tol)
  Ts <- split$T
  U  <- split$U
  nunit <- split$nunit

  Pa0 <- matrix(0, n, n)
  n_stable <- n - nunit
  if (n_stable > 0L) {
    idx_s <- (nunit + 1L):n
    Ts_s  <- Ts[idx_s, idx_s, drop = FALSE]
    U_inv <- t(U)
    GQG_schur <- U_inv %*% GQG %*% U
    GQG_s <- GQG_schur[idx_s, idx_s, drop = FALSE]
    Pa0[idx_s, idx_s] <- .sym(.solve_lyapunov(Ts_s, GQG_s))
  }
  P0 <- U %*% Pa0 %*% t(U)

  Q2 <- if (nunit > 0L) U[, 1:nunit, drop = FALSE] else NULL

  x0_unc <- rep(0, n)
  if (n_stable > 0L && any(const != 0)) {
    idx_s <- (nunit + 1L):n
    Ka_s <- as.vector(t(U) %*% const)[idx_s]
    alpha0 <- rep(0, n)
    alpha0[idx_s] <- solve(diag(n_stable) - Ts[idx_s, idx_s, drop = FALSE], Ka_s)
    x0_unc <- as.vector(U %*% alpha0)
  }

  list(P0 = .sym(P0), Q2 = Q2, x0_unc = x0_unc, nunit = nunit,
       eigenvalues = diag(Ts))
}


# --- End of dynhr_backend.R -------------------------------------------------
