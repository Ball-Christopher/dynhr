## R/cumulant-likelihood.R
## --------------------------------------------------------------------------
## Phase F2 — Polyspectra / Cumulant Estimation (Mutschler 2015)
##
## Implements closed-form 3rd/4th cumulants of the pruned state-space,
## and hooks into the estimation API as likelihood = "cumulant".
##
## References:
##   Mutschler, W. (2015). Identification of DSGE models — The effect of
##     higher-order approximation and pruning. Journal of Economic Dynamics
##     and Control, 56, 1-33. [Henceforth "M2015"]
##   Andreasen, M. M., Fernandez-Villaverde, J., & Rubio-Ramirez, J. F.
##     (2018). The pruned state-space system for non-linear DSGE models.
##     Review of Economic Studies, 85(1), 1-49.
##
## Notation matches M2015 Sections 3.1-3.2:
##   x_t     — first-order (linear) state layer, Gaussian
##   x_t^(2) — second-order correction layer
##   s_t     — stacked pruned state [x_t; x_t^(2)] (dimension 2*n_s)
##   y_t     — observables
##   κ_k(y)  — k-th cumulant tensor of y (vec form)
## --------------------------------------------------------------------------


# ============================================================================
# Helper: perturbation-order detection
# ============================================================================


#' Robustly detect the perturbation order of a decision-rule object
#'
#' \code{solve_perturbation()} records the order as a list element
#' (\code{dr$order}) and in the S3 class hierarchy ("DecisionRules2", etc.);
#' it does NOT set an \code{attr(dr, "order")} attribute. Earlier code gated
#' the order-3/4 cumulant terms on that attribute alone, so a standard
#' order-2 decision rule was silently treated as first order and the
#' skewness/kurtosis terms were dropped with no warning.
#'
#' Detection precedence:
#'   1. an explicit \code{attr(dr, "order")} (legacy / manual override),
#'   2. the \code{dr$order} list element set by the solvers,
#'   3. structural fallback: presence of the second-order blocks
#'      (\code{ghxx}/\code{ghss}) implies order >= 2.
#'
#' @param dr A DecisionRules (or higher) object.
#' @return Integer perturbation order (>= 1).
#' @noRd
.dr_perturbation_order <- function(dr) {
  a <- attr(dr, "order")
  if (!is.null(a) && length(a) == 1L && is.finite(a)) return(as.integer(a))
  if (!is.null(dr$order) && length(dr$order) == 1L && is.finite(dr$order))
    return(as.integer(dr$order))
  if (!is.null(dr$ghxx) || !is.null(dr$ghss)) return(2L)
  1L
}


# ============================================================================
# Helper: stationary moments of the Gaussian first-order layer
# ============================================================================

#' Compute stationary covariance of the first-order state layer
#'
#' Solves Σ_x = h_x·Σ_x·h_x' + h_u·Σ_ε·h_u'.
#'
#' @param hx n_s × n_s state transition matrix
#' @param hu n_s × n_u shock impact matrix
#' @param Sigma_e n_u × n_u shock covariance
#' @return n_s × n_s stationary covariance matrix
#' @noRd
.state_covariance <- function(hx, hu, Sigma_e) {
  B <- hu %*% Sigma_e %*% t(hu)
  solve_lyapunov(hx, B)
}


# ============================================================================
# Third cumulant of pruned state-space  (M2015 eqs. 12-16)
# ============================================================================

#' Build the full RHS for the third cross-cumulant Lyapunov equation
#'
#' Computes RHS ∈ ℝ^{n_s × n_s^2} for solving C_3^{211} via
#'   (I - h_x^{⊗3}) · vec(C_3^{211}) = ½ · vec(RHS)
#'
#' Three driving-term families (each contributes to the stationary Lyapunov):
#'
#' hxx term (main, from the quadratic-in-x1 part of the x2 equation):
#'   RHS_hxx[i,(j,k)] = 2·(Σ_x·H_i·Σ_x)[j,k]
#'   where H_i = reshape(hxx[i,], n_s, n_s).
#'   Derivation: E[hxx_i*(x1⊗x1 - Σ_x) * x1_j * x1_k] by Isserlis
#'   = Σ_x[r,j]Σ_x[s,k] + Σ_x[r,k]Σ_x[s,j] contracted with H_i[r,s]
#'   = 2*(Σ_x*H_i*Σ_x)[j,k]  (symmetric H_i, symmetric Σ_x).
#'   NOTE: the trace term tr(H_i·Σ_x)·Σ_x[j,k] that appears in some
#'   references corresponds to the UN-centered 4th moment and is zero
#'   after centering (the Σ_x[r,s]·Σ_x[j,k] Isserlis term cancels the
#'   Σ_x[r,s] shift in the centered quadratic).
#'
#' hxu term (from the e⊗x1 cross-term in the x2 equation):
#'   When x2_i gets driven by sum_{u,p} Hxu_i[u,p]*e_u*x1_{t-1,p},
#'   and x1_{t,j} = hx*x1_{t-1} + hu*e_t, the current e_t creates a
#'   non-zero cross-cumulant through the hu*e part of x1_t:
#'   RHS_hxu[i,(j,k)] = (t(M_i)%*%N + t(N)%*%M_i)[j,k]
#'   where M_i = Hxu_i %*% Σ_x %*% t(hx)  [n_exo × n_s]
#'         N   = Σ_e %*% t(hu)              [n_exo × n_s]
#'   Hxu_i = reshape(hxu[i,], n_exo, n_s, byrow=TRUE).
#'
#' huu term (from the e⊗e quadratic in the x2 equation):
#'   RHS_huu[i,(j,k)] = 2*(hu·Σ_e·Uu_i·Σ_e·t(hu))[j,k]
#'   where Uu_i = reshape(huu[i,], n_exo, n_exo, byrow=TRUE).
#'   (The 2 comes from Isserlis on the centered e⊗e product.)
#'
#' @param hxx     n_s × n_s^2 second-order Hessian rows (state eqs only)
#' @param Sigma_x n_s × n_s stationary state covariance
#' @param hxu     Optional n_s × (n_exo*n_s) cross-term rows (state eqs)
#' @param huu     Optional n_s × n_exo^2 quadratic-in-e rows (state eqs)
#' @param hu      Optional n_s × n_exo shock impact matrix
#' @param hx      Optional n_s × n_s state transition (needed for hxu term)
#' @param Sigma_e Optional n_exo × n_exo shock covariance
#' @return n_s × n_s^2 matrix: full RHS for the third-cumulant Lyapunov
#' @noRd
.third_cumulant_rhs <- function(hxx, Sigma_x,
                                hxu = NULL, huu = NULL,
                                hu = NULL, hx = NULL, Sigma_e = NULL) {
  ## Stationary third cross-cumulant of the pruned order-2 state:
  ##   C211[p,(r,s)] = cum(x2_{t,p}, x1_{t,r}, x1_{t,s})
  ## satisfies the discrete Lyapunov equation
  ##   (I - hx^{⊗3}) vec(C211) = vec(R)
  ## where R[p] = sum over the hxx/hxu/huu driving terms of x2_p of
  ##   cum(driving_p, x1_{t,r}, x1_{t,s}).
  ##
  ## Derivation (e ⟂ x1_{t-1}; Gaussian Isserlis).  Two key facts that the
  ## old code got wrong:
  ##  (1) The linear factors x1_{t,r} = hx x1_{t-1} + hu e_t contribute to the
  ##      hxx-driving term ONLY through their hx x1_{t-1} part (the hu e_t part
  ##      is independent of the lagged-state quadratic), so the contraction
  ##      carries hx Σ_x, NOT Σ_x.  Hence the hxx driving is
  ##        R_hxx[p] = (hx Σ_x) Hxx_p (hx Σ_x)^T          (was Σ_x Hxx_p Σ_x).
  ##  (2) For the hxu cross term, the current shock e_t connects to the hu e_t
  ##      part of one linear factor while x1_{t-1} connects to the hx x1_{t-1}
  ##      part of the other:
  ##        R_hxu[p] = W_p + W_p^T,  W_p = (hu Σ_e) Xu_p (hx Σ_x)^T.
  ##  (3) The huu quadratic-in-e term connects to both hu e_t factors:
  ##        R_huu[p] = (hu Σ_e) Uu_p (hu Σ_e)^T.
  ## where Hxx_p = mat(hxx[p,], n_s, n_s), Xu_p = mat(hxu[p,], n_exo, n_s,
  ## byrow), Uu_p = mat(huu[p,], n_exo, n_exo, byrow).
  ##
  ## The solver .solve_third_cross_cumulant() multiplies the returned `rhs` by
  ## 1/2 (legacy convention), so we return rhs = 2 * R to recover R exactly.
  ## The old code applied that implicit 1/2 inconsistently across the three
  ## families (correct for huu, half-strength for hxu, wrong matrix for hxx).
  n_s <- nrow(Sigma_x)
  rhs <- matrix(0, n_s, n_s * n_s)

  # hxx contribution: R_hxx[p] = (hx Σ_x) Hxx_p (hx Σ_x)^T  (needs hx)
  hxS <- if (!is.null(hx)) hx %*% Sigma_x else Sigma_x
  for (i in seq_len(n_s)) {
    Hi  <- matrix(hxx[i, ], n_s, n_s)
    rhs[i, ] <- rhs[i, ] + as.numeric(2 * (hxS %*% Hi %*% t(hxS)))
  }

  # hxu contribution: R_hxu[p] = W_p + W_p^T,  W_p = (hu Σ_e) Xu_p (hx Σ_x)^T
  if (!is.null(hxu) && !is.null(hu) && !is.null(hx) && !is.null(Sigma_e)) {
    n_exo <- nrow(Sigma_e)
    huSe  <- hu %*% Sigma_e   # n_s × n_exo
    for (i in seq_len(n_s)) {
      Xu_i <- matrix(hxu[i, ], n_exo, n_s, byrow = TRUE)
      W_i  <- huSe %*% Xu_i %*% t(hxS)        # n_s × n_s
      rhs[i, ] <- rhs[i, ] + as.numeric(2 * (W_i + t(W_i)))
    }
  }

  # huu contribution: R_huu[p] = (hu Σ_e) Uu_p (hu Σ_e)^T
  if (!is.null(huu) && !is.null(hu) && !is.null(Sigma_e)) {
    n_exo  <- nrow(Sigma_e)
    huSe   <- hu %*% Sigma_e                  # n_s × n_exo
    for (i in seq_len(n_s)) {
      Uu_i <- matrix(huu[i, ], n_exo, n_exo, byrow = TRUE)
      rhs[i, ] <- rhs[i, ] + as.numeric(2 * (huSe %*% Uu_i %*% t(huSe)))
    }
  }

  rhs
}


#' Solve for the third cross-cumulant of the pruned state
#'
#' Solves:  vec(C_3^{211}) = (I - h_x^{⊗3})^{-1} · ½ · vec(RHS_3)
#' where C_3^{211}[i, j, k] = Cum[x_t^(2)[i], x_t[j], x_t[k]].
#'
#' This is M2015 eq. (13): κ(x_t^(2), x_t, x_t) at stationary.
#'
#' @param hx   n_s × n_s state transition
#' @param rhs  n_s × n_s^2 RHS from .third_cumulant_rhs()
#' @return n_s × n_s^2 matrix: the third cross-cumulant
#' @noRd
.solve_third_cross_cumulant <- function(hx, rhs) {
  n_s <- nrow(hx)

  # Solve (I - hx ⊗ hx ⊗ hx) · vec(C3) = ½ · vec(rhs)
  # via eigen-decomposition of hx for efficiency (like the compact Sylvester),
  # or by doubling when the eigenvector matrix is numerically singular (see
  # .tensor_lyap_eigenbasis: a repeated EXACT-zero eigenvalue, e.g. fs2000).
  ## A COMPLEX eigenbasis (a conjugate pair of state roots) is also routed to
  ## doubling: the mode products below assign into real matrices, which silently
  ## discarded the imaginary parts and returned a wrong tensor.
  eb <- .tensor_lyap_eigenbasis(hx)
  if (is.null(eb) || is.complex(eb$V))
    return(.symmetrize_jk(.tensor_lyap_doubling(hx, 0.5 * rhs,
                                                .tensor_lyap_op3)))
  V     <- eb$V
  lam   <- eb$lam

  # Transform RHS into eigenbasis
  # For tensor T of dims (n_s, n_s, n_s), apply V^{-1} to mode 1,
  # and V^{-1} ⊗ V^{-1} to modes 2,3.
  # Mode 2,3 joint transformation: vec(V^{-1} · X · V^{-T})
  Vi      <- eb$Vi
  rhs_tfm <- Vi %*% rhs                     # mode 1: V^{-1} · rhs
  rhs_tfm <- .apply_kron2(Vi, rhs_tfm)      # modes 2,3: V^{-1} · X · V^{-T}

  # Element-wise solve in eigenbasis
  c3_tfm <- matrix(0, n_s, n_s * n_s)
  for (i in seq_len(n_s)) {
    # For row i (mode-1 eigenvalue λ_i), the denominator is 1 - λ_i·λ_j·λ_k
    row_rhs <- matrix(rhs_tfm[i, ], n_s, n_s)
    for (j in seq_len(n_s)) {
      for (k in seq_len(n_s)) {
        denom <- 1 - lam[i] * lam[j] * lam[k]
        if (abs(denom) > 1e-14) {
          row_rhs[j, k] <- 0.5 * row_rhs[j, k] / denom
        } else {
          row_rhs[j, k] <- 0
        }
      }
    }
    c3_tfm[i, ] <- as.numeric(row_rhs)
  }

  # Transform back: V on mode 1, V⊗V on modes 2,3
  # Mode 2,3: V · X · V'  (apply V on left, V' on right)
  c3 <- V %*% c3_tfm
  c3 <- .apply_kron2(V, c3)

  .symmetrize_jk(c3)
}


#' Symmetrize an n_s × n_s^2 third-order tensor in its last two indices
#'
#' C_3[i, (j,k)] = C_3[i, (k,j)] by definition of the joint cumulant.
#'
#' @param c3 n_s × n_s^2 matrix (row i, column (k-1)·n_s + j).
#' @return The (j,k)-symmetrized matrix.
#' @noRd
.symmetrize_jk <- function(c3) {
  n_s <- nrow(c3)
  for (i in seq_len(n_s)) {
    Ci <- matrix(c3[i, ], n_s, n_s)
    Ci <- (Ci + t(Ci)) * 0.5
    c3[i, ] <- as.numeric(Ci)
  }
  c3
}


## rcond(V) below which the eigenbasis route of the tensor-Lyapunov solves is
## abandoned for doubling. The eigenbasis route loses accuracy quickly as
## rcond(V) falls (measured against a dense Kronecker solve for a nearly
## repeated, non-normal root pair: rcond 1e-3 -> ~1e-11, 1e-5 -> ~3e-6
## relative error), whereas doubling stays at ~1e-15 for the same matrices, so
## 1e-3 keeps the eigenbasis error near 1e-11 while every well-conditioned
## basis (fs2000: 0.06-0.13; rbc-type models: ~0.1-0.6) stays on the original,
## bit-identical path.
.tensor_lyap_rcond_tol <- 1e-3

#' Eigenbasis of hx for the tensor-Lyapunov solves, or NULL when unusable
#'
#' The tensor-Lyapunov solves (I - hx^{⊗m}) vec(C) = vec(R) decouple
#' element-wise in the eigenbasis of hx, which needs V^{-1}. LAPACK's
#' eigenvector back-substitution (dtrevc) returns a numerically SINGULAR V when
#' hx has an eigenvalue repeated EXACTLY: for the second copy the divisor
#' T[k,k] - lambda is exactly zero, is replaced by the underflow threshold
#' (~1e-292), and the resulting eigenvector collapses onto the first copy.
#' fs2000's state block has two structurally zero columns (P, y), so its
#' eigenvalue 0 is double; whenever round-off leaves both Schur diagonals at
#' an exact 0.0 (alp = 0.34, 0.35601, 0.40, ...) rcond(V) ~ 1e-277 and
#' solve(V) failed, while at neighbouring points one diagonal is +-1e-16 and
#' V is fine (rcond ~ 0.1). The tensor operator itself is well conditioned
#' there (its eigenvalues 1 - lam_i lam_j lam_k all lie in [1 - rho^3, 1]), so
#' this is an artefact of the eigenvector basis, not of the moment system.
#'
#' @param hx n_s × n_s state transition.
#' @return list(V, Vi, lam), or NULL when V is non-finite or
#'   rcond(V) < .tensor_lyap_rcond_tol (the caller then uses
#'   .tensor_lyap_doubling).
#' @noRd
.tensor_lyap_eigenbasis <- function(hx) {
  eig <- eigen(hx)
  V   <- eig$vectors
  if (!all(is.finite(V)) || rcond(V) < .tensor_lyap_rcond_tol) return(NULL)
  list(V = V, Vi = solve(V), lam = eig$values)
}

#' Mode product of hx on all three modes of an n_s × n_s^2 tensor
#'
#' (hx^{⊗3} T)[a,(b,c)] = sum_{i,j,k} hx[a,i] hx[b,j] hx[c,k] T[i,(j,k)].
#' @noRd
.tensor_lyap_op3 <- function(A, X) .apply_kron2(A, A %*% X)

#' Solve the stationary tensor-Lyapunov X = op(hx, X) + Q by doubling
#'
#' X = sum_{m >= 0} op(hx^m, Q), accumulated as S_{k+1} = S_k + op(A_k, S_k),
#' A_{k+1} = A_k^2 (A_0 = hx), where op(A, .) multiplies every tensor mode by
#' A. Needs no eigenvectors, so it is exact where the eigenbasis route is not
#' (see .tensor_lyap_eigenbasis). Convergence is RELATIVE, as in
#' solve_lyapunov(), so the solve is scale-equivariant.
#'
#' No stationary solution exists when the spectral radius of hx is >= 1; that
#' case returns an all-NaN tensor, the same contract as solve_lyapunov(), so
#' the likelihood is non-finite and the draw is rejected (the eigenbasis route
#' instead drops the unit-root modes; it is only bypassed when V is singular).
#'
#' @param hx n_s × n_s state transition.
#' @param Q  driving tensor, in the layout \code{op} expects.
#' @param op function(A, X) applying A to every mode of X.
#' @param max_iter,tol doubling cap and relative stopping tolerance.
#' @return The solution, same shape as Q.
#' @noRd
.tensor_lyap_doubling <- function(hx, Q, op, max_iter = 200L, tol = 1e-14) {
  nan_out <- Q
  nan_out[] <- NaN
  rho <- max(Mod(eigen(hx, only.values = TRUE)$values))
  if (!is.finite(rho) || rho >= 1) return(nan_out)
  X <- Q
  A <- hx
  for (it in seq_len(max_iter)) {
    inc <- op(A, X)
    X   <- X + inc
    if (!all(is.finite(X))) return(nan_out)
    ## `<=`: an all-zero X (Q = 0) stops at once.
    if (max(abs(inc)) <= tol * max(abs(X))) return(X)
    A <- A %*% A
  }
  nan_out
}


#' Apply (M ⊗ M) to rows of an n_s × n_s^2 matrix
#'
#' Each row of X is reshaped as n_s × n_s, then X_new = M·X·M'.
#'
#' @param M n_s × n_s transformation matrix
#' @param X n_s × n_s^2 matrix
#' @return Transformed n_s × n_s^2 matrix
#' @noRd
.apply_kron2 <- function(M, X) {
  n_s <- nrow(M)
  out <- matrix(0, n_s, n_s * n_s)
  for (i in seq_len(n_s)) {
    Xi  <- matrix(X[i, ], n_s, n_s)
    out[i, ] <- as.numeric(M %*% Xi %*% t(M))
  }
  out
}


## ---------------------------------------------------------------------------
## Minimal reverse-mode tape used by the third-cumulant second-chaos term.
##
## Nodes wrap an array value; every operation returns a plain array when none
## of its inputs is a node, so the same code is the forward evaluation and the
## taped evaluation. Contractions go through one pairwise einsum whose reverse
## is again an einsum; the stationary tensor-Lyapunov sum is one primitive
## whose reverse is the transposed solve.
## ---------------------------------------------------------------------------

.ad_new_tape <- function() {
  tp <- new.env(parent = emptyenv())
  tp$n <- 0L
  tp$bw <- list()
  tp$parents <- list()
  tp
}

.ad_val <- function(x) if (inherits(x, "adnode")) x$v else x

.ad_node <- function(tp, v, parents, bw) {
  n <- tp$n + 1L
  tp$n <- n
  tp$parents[[n]] <- parents
  tp$bw[n] <- list(bw)
  structure(list(v = v, id = n, tp = tp), class = "adnode")
}

.ad_leaf <- function(tp, v) .ad_node(tp, v, NA_integer_, NULL)

## args: list of inputs; bw(bar, need) returns a list of cotangents, one per arg.
.ad_op <- function(args, v, bw) {
  tp <- NULL
  for (a in args) if (inherits(a, "adnode")) { tp <- a$tp; break }
  if (is.null(tp)) return(v)
  ids <- vapply(args, function(a) if (inherits(a, "adnode")) a$id else NA_integer_, 1L)
  .ad_node(tp, v, ids, bw)
}

.ad_backward <- function(out) {
  tp <- out$tp
  grads <- vector("list", tp$n)
  grads[[out$id]] <- array(1, 1L)
  for (id in seq.int(out$id, 1L)) {
    g <- grads[[id]]
    bw <- tp$bw[[id]]
    if (is.null(g) || is.null(bw)) next
    pids <- tp$parents[[id]]
    need <- !is.na(pids)
    bars <- bw(g, need)
    for (k in which(need)) {
      b <- bars[[k]]
      if (is.null(b)) next
      pid <- pids[k]
      grads[[pid]] <- if (is.null(grads[[pid]])) b else grads[[pid]] + b
    }
  }
  grads
}

.ad_add <- function(a, b)
  .ad_op(list(a, b), .ad_val(a) + .ad_val(b),
         function(bar, need) list(bar, bar))

.ad_scale <- function(k, a)
  .ad_op(list(a), k * .ad_val(a), function(bar, need) list(k * bar))

.ad_perm <- function(a, perm)
  .ad_op(list(a), aperm(.ad_val(a), perm),
         function(bar, need) list(aperm(bar, order(perm))))

.ad_reshape <- function(a, dims) {
  v  <- .ad_val(a)
  d0 <- dim(v)
  .ad_op(list(a), array(v, dims), function(bar, need) list(array(bar, d0)))
}

## Row gather of a matrix (unique row indices).
.ad_rows <- function(a, idx) {
  v <- .ad_val(a)
  d0 <- dim(v)
  .ad_op(list(a), v[idx, , drop = FALSE], function(bar, need) {
    z <- matrix(0, d0[1L], d0[2L])
    z[idx, ] <- bar
    list(z)
  })
}

## Scalar sum(a * w) with a constant weight array w.
.ad_dot <- function(a, w)
  .ad_op(list(a), sum(.ad_val(a) * w),
         function(bar, need) list(bar[1L] * w))

.ein_cache <- new.env(parent = emptyenv())

.ein_parse <- function(spec) {
  p <- .ein_cache[[spec]]
  if (is.null(p)) {
    io <- strsplit(spec, "->", fixed = TRUE)[[1L]]
    ab <- strsplit(io[1L], ",", fixed = TRUE)[[1L]]
    p  <- list(la = strsplit(ab[1L], "")[[1L]], lb = strsplit(ab[2L], "")[[1L]],
               lo = strsplit(io[2L], "")[[1L]])
    .ein_cache[[spec]] <- p
  }
  p
}

## out[lo] = sum over the labels shared by a[la] and b[lb] of a * b. Labels in
## exactly one operand must appear in lo; shared labels are always summed.
.ein_raw <- function(la, a, lb, b, lo) {
  da <- dim(a); db <- dim(b)
  contr <- intersect(la, lb)
  fa <- setdiff(la, contr)
  fb <- setdiff(lb, contr)
  ia <- match(fa, la); ic <- match(contr, la)
  A2 <- matrix(aperm(a, c(ia, ic)), prod(da[ia]), prod(da[ic]))
  jb <- match(contr, lb); jf <- match(fb, lb)
  B2 <- matrix(aperm(b, c(jb, jf)), prod(db[jb]), prod(db[jf]))
  C  <- array(A2 %*% B2, c(da[ia], db[jf]))
  aperm(C, match(lo, c(fa, fb)))
}

.ad_ein <- function(spec, a, b) {
  p  <- .ein_parse(spec)
  av <- .ad_val(a); bv <- .ad_val(b)
  v  <- .ein_raw(p$la, av, p$lb, bv, p$lo)
  .ad_op(list(a, b), v, function(bar, need) {
    list(if (need[1L]) .ein_raw(p$lo, bar, p$lb, bv, p$la),
         if (need[2L]) .ein_raw(p$la, av, p$lo, bar, p$lb))
  })
}

## Apply A along every mode of X except `skip`.
.lyap_apply_modes <- function(A, X, skip = 0L) {
  d <- dim(X)
  for (m in setdiff(seq_along(d), skip)) {
    perm <- c(m, setdiff(seq_along(d), m))
    Y <- A %*% matrix(aperm(X, perm), d[m])
    X <- aperm(array(Y, d[perm]), order(perm))
  }
  X
}

.lyap_all_modes_sum <- function(hx, S)
  .tensor_lyap_doubling(hx, S, function(A, X) .lyap_apply_modes(A, X))

## X = sum_{k >= 0} (hx^k on every mode) S, i.e. X = hx-on-all-modes(X) + S.
## Reverse: M = transposed solve with the cotangent; bar_hx is the sum over
## modes of the mode-k unfolding of M against the unfolding of X with hx applied
## to the other modes.
.ad_lyap <- function(hx, S) {
  hv <- .ad_val(hx); sv <- .ad_val(S)
  x  <- .lyap_all_modes_sum(hv, sv)
  .ad_op(list(hx, S), x, function(bar, need) {
    M <- .lyap_all_modes_sum(t(hv), bar)
    bh <- NULL
    if (need[1L]) {
      d  <- dim(x)
      bh <- matrix(0, d[1L], d[1L])
      for (k in seq_along(d)) {
        perm <- c(k, setdiff(seq_along(d), k))
        Xk <- .lyap_apply_modes(hv, x, skip = k)
        bh <- bh + matrix(aperm(M, perm), d[k]) %*%
                   t(matrix(aperm(Xk, perm), d[k]))
      }
    }
    list(bh, M)
  })
}

## c211 = cum(x2, x1, x1) as an n x n x n array [a, j, k] (symmetric in j, k),
## from .third_cumulant_rhs + .solve_third_cross_cumulant; the reverse chains
## the existing adjoints of those two steps.
.ad_c211 <- function(hx, hxx, hxu, huu, hu, Sx, Se) {
  hv <- .ad_val(hx); hxxv <- .ad_val(hxx); hxuv <- .ad_val(hxu)
  huuv <- .ad_val(huu); huv <- .ad_val(hu)
  sxv <- .ad_val(Sx); sev <- .ad_val(Se)
  n <- nrow(hv)
  rhs <- .third_cumulant_rhs(hxxv, sxv, hxu = hxuv, huu = huuv, hu = huv,
                             hx = hv, Sigma_e = sev)
  c3 <- .solve_third_cross_cumulant(hv, rhs)
  .ad_op(list(hx, hxx, hxu, huu, hu, Sx, Se), array(c3, c(n, n, n)),
         function(bar, need) {
    a1 <- .solve_third_cross_cumulant_adjoint(hv, c3, matrix(bar, n, n * n))
    a2 <- .third_cumulant_rhs_adjoint(hxxv, sxv, hxuv, huuv, huv, hv, sev,
                                      a1$bar_rhs)
    list(a1$bar_hx + a2$bar_hx, a2$bar_hxx, a2$bar_hxu, a2$bar_huu,
         a2$bar_hu, a2$bar_Sigma_x, a2$bar_Sigma_e)
  })
}


#' Third-cumulant contribution of the products of second-chaos terms
#'
#' The pruned observable deviation is \eqn{dy = L + P}: \eqn{L = Z x_1 + D e}
#' Gaussian-linear, \eqn{P_i = Z_i x_2 + Y_i} with \eqn{x_2} the centred
#' second-order state and \eqn{Y_i = \tfrac12 \omega' B_i \omega - E[\cdot]}
#' the centred quadratic of the Gaussian vector \eqn{\omega = (x_{1,t-1}, e_t)}.
#' \eqn{E[L L L]} and \eqn{E[L P P]} vanish (odd degree in the Gaussian
#' shocks); \code{compute_third_cumulant()} carries \eqn{E[L L P]}. What is left
#' is the degree-six part \eqn{\kappa_3(P_i, P_j, P_l)}, of order
#' \eqn{\sigma^6} against \eqn{\sigma^4} for \eqn{E[L L P]}, so its relative
#' size grows with the shock scale.
#'
#' Exact evaluation, using only tensors up to \eqn{n_s^4}. Each \eqn{P} is a
#' sum of centred Gaussian quadratic forms, and the third cumulant of three
#' quadratic forms of jointly Gaussian variables is a cyclic trace
#' \eqn{\mathrm{tr}(A \Sigma B \Sigma C \Sigma)}, so
#' \deqn{\kappa(Y,Y,Y) = \mathrm{tr}(B_i \Sigma_\omega B_j \Sigma_\omega B_l
#'   \Sigma_\omega),}
#' \deqn{\kappa(x_{2,a}, Y_j, Y_l) = \sum c_{211}[a, m, n]
#'   [B_j \Sigma_\omega B_l]_{xx}[n, m],}
#' \deqn{\kappa(x_{2,a}, x_{2,b}, Y_l) = \tfrac12 \sum C_{2211}[a,b,m,n]
#'   \hat G_l[m,n],}
#' and \eqn{\kappa(x_2, x_2, x_2)} solves the tensor-Lyapunov
#' \eqn{T = h_x^{\otimes 3} T + D} with a driver assembled from the same
#' pieces. \eqn{C_{2211} = \mathrm{cum}(x_2, x_2, x_1, x_1)} solves the
#' \eqn{n_s^4} tensor-Lyapunov with a Gaussian-chaos driver. The x2 state is
#' never augmented with x1 (x) x1, so no \eqn{(n_s + n_s^2)^3} tensor forms.
#'
#' All operations go through the small reverse-mode tape above, so the same
#' code gives the value (plain arrays) and its exact adjoint (nodes).
#'
#' @param ghx,ghu,ghxx,ghxu,ghuu Decision-rule blocks (arrays or tape nodes;
#'   \code{ghxu} / \code{ghuu} may be NULL, meaning zero).
#' @param state_idx Indices of the state variables among the endogenous ones.
#' @param Sx,Se State and shock covariances (arrays or tape nodes).
#' @param out_rows Endogenous rows the result is computed for.
#' @return r x r x r array of kappa_3 contributions over \code{out_rows}.
#' @noRd
.third_cumulant_second_chaos_core <- function(ghx, ghu, ghxx, ghxu, ghuu,
                                              state_idx, Sx, Se, out_rows) {
  E <- .ad_ein
  n <- length(state_idx)
  m <- ncol(.ad_val(ghu))
  N <- n + m
  E1 <- rbind(diag(n), matrix(0, m, n))          # x-part embedding
  E2 <- rbind(matrix(0, n, m), diag(m))          # e-part embedding
  sym2 <- function(H) .ad_scale(0.5, .ad_add(H, .ad_perm(H, c(1L, 3L, 2L))))

  ## Symmetrised quadratic blocks (G, xx), (Xu, e-x), (Uu, ee) and the full
  ## (N x N) matrix B of  (1/2) omega' B omega  for a row subset.
  quad_blocks <- function(idx) {
    k <- length(idx)
    G <- sym2(.ad_reshape(.ad_rows(ghxx, idx), c(k, n, n)))
    Xu <- if (is.null(ghxu)) array(0, c(k, m, n)) else
      .ad_perm(.ad_reshape(.ad_rows(ghxu, idx), c(k, n, m)), c(1L, 3L, 2L))
    Uu <- if (is.null(ghuu)) array(0, c(k, m, m)) else
      sym2(.ad_reshape(.ad_rows(ghuu, idx), c(k, m, m)))
    Bxx <- E("kxq,yq->kxy", E("xp,kpq->kxq", E1, G), E1)
    Bex <- E("kxp,yp->kxy", E("xu,kup->kxp", E2, Xu), E1)
    Buu <- E("kxv,yv->kxy", E("xu,kuv->kxv", E2, Uu), E2)
    B <- .ad_add(.ad_add(Bxx, Buu), .ad_add(Bex, .ad_perm(Bex, c(1L, 3L, 2L))))
    list(G = G, B = B)
  }

  hx  <- .ad_rows(ghx, state_idx)
  hu  <- .ad_rows(ghu, state_idx)
  st  <- quad_blocks(state_idx)
  Gs  <- st$G; A <- st$B
  ou  <- quad_blocks(out_rows)
  Go  <- ou$G; B <- ou$B
  Z   <- .ad_rows(ghx, out_rows)

  hxu_s <- if (is.null(ghxu)) matrix(0, n, m * n) else .ad_rows(ghxu, state_idx)
  huu_s <- if (is.null(ghuu)) matrix(0, n, m * m) else .ad_rows(ghuu, state_idx)
  c211 <- .ad_c211(hx, .ad_rows(ghxx, state_idx), hxu_s, huu_s, hu, Sx, Se)

  Sw <- .ad_add(E("xq,yq->xy", E("xp,pq->xq", E1, Sx), E1),
                E("xq,yq->xy", E("xu,uq->xq", E2, Se), E2))
  R  <- .ad_add(E("xp,mp->xm", E1, hx), E("xu,mu->xm", E2, hu))
  SR <- E("xz,zm->xm", Sw, R)

  ## ---- C2211 = cum(x2_a, x2_b, x1_m, x1_n) --------------------------------
  Q1  <- E("bzy,yn->bzn", A, SR)
  Q2  <- E("xy,byn->bxn", Sw, Q1)
  T1  <- E("xm,axy->amy", SR, A)
  Z4a <- E("amy,byn->abmn", T1, Q2)
  Z4  <- .ad_add(Z4a, .ad_perm(Z4a, c(2L, 1L, 3L, 4L)))
  uN  <- E("zx,bmx->bmz", E1, E("mp,bpx->bmx", hx, c211))
  G1  <- E("bmz,azn->abmn", uN, Q1)
  Gd  <- .ad_add(G1, .ad_perm(G1, c(1L, 2L, 4L, 3L)))
  Dr  <- .ad_add(Z4, .ad_add(E("bB,aBmn->abmn", hx, Gd),
                             E("aA,bAmn->abmn", hx, Gd)))
  C4  <- .ad_lyap(hx, Dr)

  ## ---- x2 third moment ------------------------------------------------------
  E1t <- .ad_scale(0.5, E("abmn,cmn->abc", C4, Gs))
  Arow <- E("xp,bxz->bpz", E1, A)
  NAm <- E("bpw,cqw->bcpq", E("bpz,zw->bpw", Arow, Sw), Arow)
  E2t <- E("apq,bcqp->abc", c211, NAm)
  TA  <- E("axz,zy->axy", A, Sw)
  E3t <- E("abxy,cyx->abc", E("axz,bzy->abxy", TA, TA), TA)
  hh  <- E("bB,aBc->abc", hx, E("aA,ABc->aBc", hx, E1t))
  h1  <- E("aA,Abc->abc", hx, E2t)
  Dt  <- Reduce(.ad_add, list(hh, .ad_perm(hh, c(1L, 3L, 2L)),
                              .ad_perm(hh, c(3L, 1L, 2L)), h1,
                              .ad_perm(h1, c(2L, 1L, 3L)),
                              .ad_perm(h1, c(2L, 3L, 1L)), E3t))
  Tx  <- .ad_lyap(hx, Dt)

  ## ---- projection onto the requested rows -----------------------------------
  XXX <- E("lc,ijc->ijl", Z, E("jb,ibc->ijc", Z, E("ia,abc->ibc", Z, Tx)))
  W   <- E("jb,ibmn->ijmn", Z, E("ia,abmn->ibmn", Z, C4))
  K1  <- .ad_scale(0.5, E("ijmn,lmn->ijl", W, Go))
  XXY <- Reduce(.ad_add, list(K1, .ad_perm(K1, c(1L, 3L, 2L)),
                              .ad_perm(K1, c(3L, 1L, 2L))))
  Brow <- E("xp,jxz->jpz", E1, B)
  NB   <- E("jpw,lqw->jlpq", E("jpz,zw->jpw", Brow, Sw), Brow)
  K2   <- E("ipq,jlqp->ijl", E("ia,apq->ipq", Z, c211), NB)
  XYY  <- Reduce(.ad_add, list(K2, .ad_perm(K2, c(2L, 1L, 3L)),
                               .ad_perm(K2, c(2L, 3L, 1L))))
  TB  <- E("kxz,zy->kxy", B, Sw)
  YYY <- E("ijxy,lyx->ijl", E("ixz,jzy->ijxy", TB, TB), TB)
  Reduce(.ad_add, list(XXX, XXY, XYY, YYY))
}

#' Value of the second-chaos third-cumulant term in the \code{c3_obs} layout
#'
#' @return n_endo x n_endo^2 matrix (column \eqn{(j-1) n_{endo} + l}).
#' @noRd
.third_cumulant_second_chaos <- function(ghx, ghu, ghxx, ghxu, ghuu, state_idx,
                                         Sigma_x, Sigma_e) {
  o <- nrow(ghx)
  F <- .third_cumulant_second_chaos_core(ghx, ghu, ghxx, ghxu, ghuu, state_idx,
                                         Sigma_x, Sigma_e, seq_len(o))
  matrix(aperm(F, c(1L, 3L, 2L)), o, o * o)
}

#' Cotangents of the second-chaos third-cumulant term
#'
#' Exact reverse mode of \code{.third_cumulant_second_chaos()} for a cotangent
#' \code{bar_c3_obs} on \code{c3_obs}: returns the partial derivatives of
#' \eqn{\langle \bar{c}_3, F \rangle} with respect to ghx, ghu, ghxx, ghxu,
#' ghuu, Sigma_x and Sigma_e, each entry an independent input (the caller folds
#' \code{bar_Sigma_x} through the Lyapunov solve, exactly as for the other
#' third-cumulant terms). Only the rows/columns with a non-zero cotangent are
#' evaluated, so observable subsets are cheap.
#'
#' @param dr DecisionRules2 (or higher) at the base point.
#' @param model,params as \code{compute_third_cumulant()}.
#' @param bar_c3_obs n_endo x n_endo^2 cotangent on \code{c3_obs}.
#' @return list(bar_ghx, bar_ghu, bar_ghxx, bar_ghxu, bar_ghuu, bar_Sigma_x,
#'   bar_Sigma_e), NULL where the block is absent.
#' @noRd
.third_cumulant_second_chaos_adjoint <- function(dr, model, params,
                                                 bar_c3_obs) {
  ## mixed blocks (and their cotangents) in the u_slow layout: see
  ## MIXED-BLOCK LAYOUT CONVENTION (only DecisionRules2 reach here today)
  dr <- .with_mixed_layout(dr, "u_slow")
  state_idx <- dr$state_idx
  o <- nrow(dr$ghx)
  Sigma_e <- .get_shock_cov(model, dr$exo_names, params)
  Sigma_x <- .state_covariance(dr$ghx[state_idx, , drop = FALSE],
                               dr$ghu[state_idx, , drop = FALSE], Sigma_e)
  blocks <- list(ghx = dr$ghx, ghu = dr$ghu, ghxx = dr$ghxx,
                 ghxu = dr$ghxu, ghuu = dr$ghuu,
                 Sigma_x = Sigma_x, Sigma_e = Sigma_e)
  out <- lapply(blocks, function(b) if (is.null(b)) NULL else 0 * b)
  names(out) <- paste0("bar_", names(blocks))
  nzi <- which(bar_c3_obs != 0, arr.ind = TRUE)
  if (nrow(nzi) == 0L) return(out)
  jj  <- (nzi[, 2L] - 1L) %/% o + 1L
  ll  <- (nzi[, 2L] - 1L) %% o + 1L
  rows <- sort(unique(c(nzi[, 1L], jj, ll)))
  r <- length(rows)
  Wt <- array(0, c(r, r, r))
  Wt[cbind(match(nzi[, 1L], rows), match(jj, rows), match(ll, rows))] <-
    bar_c3_obs[nzi]

  tp <- .ad_new_tape()
  leaves <- lapply(blocks, function(b) if (is.null(b)) NULL else .ad_leaf(tp, b))
  F <- .third_cumulant_second_chaos_core(
    leaves$ghx, leaves$ghu, leaves$ghxx, leaves$ghxu, leaves$ghuu, state_idx,
    leaves$Sigma_x, leaves$Sigma_e, rows)
  g <- .ad_backward(.ad_dot(F, Wt))
  for (nm in names(blocks)) {
    if (is.null(leaves[[nm]])) next
    gi <- g[[leaves[[nm]]$id]]
    if (!is.null(gi)) out[[paste0("bar_", nm)]] <- matrix(gi, nrow(blocks[[nm]]), ncol(blocks[[nm]]))
  }
  out
}


# ============================================================================
# Skewed shocks
# ============================================================================

#' Skewness shapes of the shocks, or NULL when every shock is Gaussian
#'
#' Resolved at \code{params} (calibrated, parameter-driven or estimated); a
#' zero-variance shock cannot be skewed.
#' @noRd
.cumulant_shock_skew <- function(model, exo, params, Sigma_e) {
  alpha <- .get_shock_skewness(model, exo, params)
  if (!length(.csn_skew_idx(Sigma_e, alpha))) return(NULL)
  alpha
}

#' Refuse the moments that the Gaussian formulas get wrong under skewed shocks
#'
#' Order-1 solution: means, variances, autocovariances and (with the shocks'
#' own third cumulant) third cumulants are exact; the fourth cumulant is not
#' implemented. Order 2: only the means are, because the covariance of e and
#' e (x) e is the shocks' third cumulant and enters the variance already.
#' @noRd
.check_skew_moments <- function(dr_order, orders, lags = integer(0), what) {
  bad <- if (dr_order >= 2L) intersect(orders, 2:4) else intersect(orders, 4L)
  bad_lags <- dr_order >= 2L && length(lags) > 0L
  if (!length(bad) && !bad_lags) return(invisible(NULL))
  .dynhr_abort(
    what, ": the model has skewed shocks, and moments of order ",
    paste(c(sort(bad), if (bad_lags) "2 (autocovariances)"), collapse = ", "),
    " are only implemented for Gaussian shocks at perturbation order ",
    dr_order, ". With skewed shocks use the skewed-shock Kalman filter ",
    "(likelihood = \"pskf\", also in run_estimation()), ",
    "method_of_moments(method = \"smm\"), or a linear solution with ",
    "cumulant orders 1:3 (order = 1 in method_of_moments() and ",
    "make_log_posterior(); in run_estimation(), likelihood_spec(\"cumulant\", ",
    "extra = list(order = 1, cumulant_orders = 1:3)); gradients are finite ",
    "differences).",
    class = "dynhr_error_skew_moments")
}

#' Third cumulant of the zero-mean CSN shocks with true covariance Sigma_e
#'
#' The shocks are \eqn{x = A U + v} with \eqn{U \sim N(0, V)} truncated to the
#' positive orthant, \eqn{A = S \Gamma' V^{-1}} and \eqn{v} Gaussian and
#' independent of \eqn{U}, so \eqn{\kappa_3(x) = A^{\otimes 3} \kappa_3(U)}.
#' The third moments of U follow the truncated-normal recursion (Kan and
#' Robotti 2017) with lower bounds zero:
#' \deqn{E[U_i U_j U_k] = V_{ij} E U_k + V_{ik} E U_j +
#'   \sum_{l \ne j,k} V_{il} g_l E[U_j U_k | U_l = 0].}
#'
#' @return n_exo x n_exo^2 matrix, column (j - 1) n_exo + k.
#' @noRd
.csn_third_cumulant <- function(Sigma_e, alpha) {
  S   <- .csn_scale_from_cov(Sigma_e, alpha)
  sk  <- .csn_skew_idx(S, alpha)
  ls  <- .csn_latent_system(S, as.numeric(alpha), sk)
  V   <- ls$V
  q   <- length(sk)
  A   <- S %*% t(ls$Gam) %*% solve(V)
  second <- function(W) {
    om <- .csn_orthant_moments(W, second = TRUE)
    list(g = om$g, E2 = W + W %*% om$F2 %*% W)
  }
  m  <- second(V)
  E1 <- as.numeric(V %*% m$g)
  cond <- lapply(seq_len(q), function(l) {
    if (q == 1L) return(NULL)
    W <- V[-l, -l, drop = FALSE] - tcrossprod(V[-l, l]) / V[l, l]
    second(0.5 * (W + t(W)))$E2
  })
  K <- matrix(0, q, q * q)
  for (i in seq_len(q)) for (j in seq_len(q)) for (k in seq_len(q)) {
    e3 <- V[i, j] * E1[k] + V[i, k] * E1[j]
    for (l in setdiff(seq_len(q), c(j, k)))
      e3 <- e3 + V[i, l] * m$g[l] *
        cond[[l]][j - (j > l), k - (k > l)]
    K[i, (j - 1L) * q + k] <- e3 -
      E1[i] * m$E2[j, k] - E1[j] * m$E2[i, k] - E1[k] * m$E2[i, j] +
      2 * E1[i] * E1[j] * E1[k]
  }
  A %*% K %*% t(kronecker(A, A))
}

#' Third cumulant of the endogenous variables of a LINEAR solution
#'
#' y_t = ghx x_{t-1} + ghu e_t with e_t independent of x_{t-1}, so the two
#' third cumulants add; that of the state solves the tensor Lyapunov equation
#' \eqn{K_x = h_x^{\otimes 3} K_x + h_u^{\otimes 3} K_e}.
#' @noRd
.linear_third_cumulant <- function(ghx, ghu, state_idx, K_e) {
  push <- function(M, K) M %*% K %*% t(kronecker(M, M))
  out <- push(ghu, K_e)
  if (length(state_idx)) {
    hx <- ghx[state_idx, , drop = FALSE]
    hu <- ghu[state_idx, , drop = FALSE]
    ## .solve_third_cross_cumulant() solves for half its right-hand side
    out <- out + push(ghx, .solve_third_cross_cumulant(hx, 2 * push(hu, K_e)))
  }
  out
}


#' Compute the unconditional third cumulant of observables
#'
#' Full analytic third cumulant of the pruned order-2 state-space under
#' Gaussian shocks. The pruned observable deviation from its mean is:
#'   dy = Z*x1 + D*e + Z*x2_cent + (1/2)*Ghxx*(kron(x1,x1) - vec(Sigma_x))
#'        + Ghxu*kron(e,x1) + (1/2)*Ghuu*(kron(e,e) - vec(Sigma_e))
#' where (x1, x2_cent) are lagged states independent of the current shock e.
#'
#' The fully symmetric third cumulant kappa_3(y_i, y_j, y_k) receives four
#' families of contributions (all three permutations included):
#'
#' \describe{
#'   \item{B-term (x2 state)}{
#'     Three permutations of \code{cum(Z*x2_cent, Z*x1, Z*x1)} projected
#'     through the state cross-cumulant
#'     \eqn{C_3^{211}[p,r,s] = \mathrm{cum}(x2_p, x1_r, x1_s)}.
#'   }
#'   \item{C-term (ghxx quadratic)}{
#'     Three permutations of
#'     \eqn{E[Cx_i \cdot (Z_j x1) \cdot (Z_k x1)]}
#'     where \eqn{Cx_i = (1/2)\, ghxx_i (x1 \otimes x1 - \Sigma_x)}.
#'     By Isserlis: \eqn{Z_j \Sigma_x H_i \Sigma_x Z_k^T}.
#'   }
#'   \item{D-term (ghxu cross)}{
#'     Three permutations of
#'     \eqn{E[D_i \cdot (Z_j x1) \cdot (D_k e)]}
#'     where \eqn{D_i = ghxu_i (e \otimes x1)}, using independence of e and x1.
#'     Evaluates to \eqn{2 \, D_j \Sigma_e Xu_i \Sigma_x Z_k^T}
#'     where \eqn{Xu_i = \mathrm{mat}(ghxu_i, n_u, n_s)}.
#'   }
#'   \item{E-term (ghuu quadratic)}{
#'     Three permutations of
#'     \eqn{E[Eu_i \cdot (D_j e) \cdot (D_k e)]}
#'     where \eqn{Eu_i = (1/2)\, ghuu_i (e \otimes e - \Sigma_e)}.
#'     Evaluates to \eqn{(D_j \Sigma_e) Uu_i (D_k \Sigma_e)^T}
#'     where \eqn{Uu_i = \mathrm{mat}(ghuu_i, n_u, n_u)}.
#'   }
#'   \item{F-term (products of three second-order terms)}{
#'     \eqn{\kappa_3(P_i, P_j, P_l)} with \eqn{P} the centred second-order part
#'     (the x2 state and the three quadratics). It is order \eqn{\sigma^6}
#'     against \eqn{\sigma^4} for the terms above, so it matters as the shock
#'     scale grows. Computed exactly from cyclic traces of the Gaussian
#'     quadratic forms and tensors of size at most \eqn{n_s^4}
#'     (\code{.third_cumulant_second_chaos_core}).
#'   }
#' }
#'
#' @param dr    DecisionRules2 (or higher) with ghx, ghu, ghxx, ghuu, ghxu
#' @param model dynhr_mod (for shock variances)
#' @param params Named numeric parameter vector, or \code{NULL} (default).
#'   The shock covariance comes from \code{params} when supplied, else from
#'   \code{dr$Sigma_e} (set by \code{\link{solve_perturbation}}), else from
#'   the model's shocks block at \code{model$param_values}.
#' @return List:
#'   \item{c3_obs}{n_obs x n_obs^2 matrix: vec(kappa_3(y)) with row=var1,
#'     cols=flattened (var2, var3)}
#'   \item{skewness}{Named numeric vector of marginal skewness (gamma_1)}
#'   \item{mean_obs}{Named numeric: unconditional mean of observables}
#'
#' @references
#'   Mutschler, W. (2015). Identification of DSGE models -- The effect of
#'     higher-order approximation and pruning. \emph{Journal of Economic
#'     Dynamics and Control}, 56, 1-33.
#'   Andreasen, M. M., Fernandez-Villaverde, J., & Rubio-Ramirez, J. F.
#'     (2018). The pruned state-space system for non-linear DSGE models.
#'     \emph{Review of Economic Studies}, 85(1), 1-49.
#' @export
compute_third_cumulant <- function(dr, model, params = NULL) {
  ## mixed blocks contracted as (e %x% x): see MIXED-BLOCK LAYOUT CONVENTION
  dr <- .with_mixed_layout(dr, "u_slow")
  # ---- Extract structure ----
  endo      <- dr$endo_names
  exo       <- dr$exo_names
  state_idx <- dr$state_idx
  n_endo    <- length(endo)
  n_exo     <- length(exo)
  n_s       <- length(state_idx)

  ghx  <- dr$ghx;   ghu  <- dr$ghu
  ghxx <- dr$ghxx %||% NULL
  ghuu <- dr$ghuu %||% NULL
  ghxu <- dr$ghxu %||% NULL
  ghss <- dr$ghss %||% rep(0, n_endo)

  # Shock covariance: caller `params` > dr$Sigma_e > model (.resolve_sigma_e)
  Sigma_e <- .resolve_sigma_e(dr, model, params)
  dimnames(Sigma_e) <- list(exo, exo)

  # ---- State-row submatrices ----
  hx  <- ghx [state_idx, , drop = FALSE]   # n_s × n_s
  hu  <- ghu [state_idx, , drop = FALSE]   # n_s × n_exo
  hxx <- if (!is.null(ghxx)) ghxx[state_idx, , drop = FALSE] else NULL
  hxu <- if (!is.null(ghxu)) ghxu[state_idx, , drop = FALSE] else NULL
  huu <- if (!is.null(ghuu)) ghuu[state_idx, , drop = FALSE] else NULL

  # ---- Stationary moments of the first-order layer ----
  Sigma_x <- .state_covariance(hx, hu, Sigma_e)

  # ---- Unconditional mean ----
  # E[y] = ys + ½·ghss (for order 2+)
  # For order 1, ghss is absent; E[y] = ys
  ys_obs <- dr$ys[endo]
  mean_obs <- ys_obs
  if (!is.null(dr$ghss)) {
    mean_obs <- mean_obs + 0.5 * dr$ghss
  }
  names(mean_obs) <- endo

  # ---- Third cumulant ----
  c3_obs <- matrix(0, n_endo, n_endo * n_endo)
  c3_211 <- NULL

  if (n_s > 0L && !is.null(hxx)) {
    # Observation matrix Z maps states to all endogenous variables.
    # The state columns of ghx correspond to state_idx; there are n_s states.
    Z   <- ghx[, seq_len(n_s), drop = FALSE]   # n_endo × n_s
    Zu  <- ghu                                  # n_endo × n_exo (shock loadings)

    # --- B-term: contribution from the second-order state x2_cent ---
    # C_3^{211}[p,r,s] = cum(x2_cent_p, x1_r, x1_s) solves the Lyapunov
    # (I - hx^{⊗3}) vec(C3) = ½ vec(RHS)
    # where RHS has three contributions:
    #   RHS_hxx: from the 0.5*hxx*(x1⊗x1 - Σ_x) driving term
    #   RHS_hxu: from the hxu*(e⊗x1) driving term — non-zero because e_t and
    #             x1_t = hx*x1_{t-1} + hu*e_t share the current shock e_t
    #   RHS_huu: from the 0.5*huu*(e⊗e - Σ_e) driving term — non-zero
    #             because x1_t contains hu*e_t
    # See .third_cumulant_rhs() documentation for derivations.
    rhs    <- .third_cumulant_rhs(hxx, Sigma_x,
                                  hxu = hxu, huu = huu,
                                  hu = hu, hx = hx, Sigma_e = Sigma_e)
    c3_211 <- .solve_third_cross_cumulant(hx, rhs)  # n_s × n_s^2

    # Project C3^{211} to observables with ALL THREE permutations of (i,j,k):
    # Perm 1: x2 in position i  → c3_obs[i,(j,k)] += Z[i,p]*Z[j,r]*Z[k,s]*C211[p,r,s]
    # Perm 2: x2 in position j  → c3_obs[i,(j,k)] += Z[j,p]*Z[i,r]*Z[k,s]*C211[p,r,s]
    # Perm 3: x2 in position k  → c3_obs[i,(j,k)] += Z[k,p]*Z[i,r]*Z[j,s]*C211[p,r,s]
    #
    # Pre-compute "ZC3" = Z %*% c3_211  [n_endo × n_s^2]: row m contains
    # sum_p Z[m,p]*C211[p,r,s] (flattened over r,s).
    ZC3 <- Z %*% c3_211   # n_endo × n_s^2

    for (i in seq_len(n_endo)) {
      # Perm 1: x2 in position i (current row)
      c3_obs[i, ] <- c3_obs[i, ] +
        as.numeric(Z %*% matrix(ZC3[i, ], n_s, n_s) %*% t(Z))

      # Perms 2 & 3: x2 in positions j and k.
      # For each pair (j,k): c3_obs[i,(j,k)] += ZC3[j, r_s]*Z[i,r]*Z[k,s] + ZC3[k,r_s]*Z[i,r]*Z[j,s]
      # Pre-compute SigmaTerm_i = Sigma_x^{contracted with Z[i,]}: for each state r,
      # Z[i,r] weights the C211 rows. We vectorise over j,k by building
      # the n_endo × n_endo matrices for each permutation.
      #
      # Perm 2: kappa(y_i, y_j, y_k) += Z_j * C211_flat * (Z_i ⊗ Z_k)
      # = sum_p ZC3[j,p_rs]*Z[i,r]*Z[k,s]
      # Build the n_endo x n_endo matrix M2 where M2[j,k] = perm2 contribution:
      # M2 = ZC3 %*% apply_kron2_to_rows(c3_211, Z_i, Z)
      # Simplified: for each j, ZC3[j,] is 1 x n_s^2; reshape as n_s x n_s;
      # then M2[j, k] = Z[i,] %*% reshape(ZC3[j,]) %*% Z[k,]^T.
      zi <- Z[i, , drop = FALSE]   # 1 × n_s
      M2 <- matrix(0, n_endo, n_endo)
      M3 <- matrix(0, n_endo, n_endo)
      for (jj in seq_len(n_endo)) {
        M2_jj <- matrix(ZC3[jj, ], n_s, n_s)  # C211 projected through Z[j,]
        # M2[jj, k] = Z[i,] %*% M2_jj %*% Z[k,]^T
        M2[jj, ] <- as.numeric(zi %*% M2_jj %*% t(Z))
      }
      # Perm 3: kappa(y_i, y_j, y_k) += ZC3[k,] projected through (Z_i ⊗ Z_j)
      # M3[j,k] = perm3 = Z[i,] %*% reshape(ZC3[k,]) %*% Z[j,]^T = t(M2)[j,k]
      M3 <- t(M2)

      # Add both permutations into c3_obs[i, (j-1)*n_endo+k]:
      c3_obs[i, ] <- c3_obs[i, ] + as.numeric(M2) + as.numeric(M3)
    }

    # --- C-term: contribution from the ghxx quadratic in x1 ---
    # For each endo variable m, the centered quadratic is:
    #   Cx_m = (1/2) ghxx[m,] (x1⊗x1 - vec(Σ_x))
    # Its cross-cumulant with (ghx[j,]*x1, ghx[k,]*x1) is (by Isserlis):
    #   E[Cx_m * (Z_j x1) * (Z_k x1)] = Z_j * Σ_x * H_m * Σ_x * Z_k^T
    # where H_m = mat(ghxx[m,], n_s, n_s).
    #
    # The three permutations of where Cx appears in kappa_3(y_i, y_j, y_k):
    # Perm 1: Cx_i contributes Z_j * Σ_x * H_i * Σ_x * Z_k^T to c3_obs[i,(j,k)]
    # Perm 2: Cx_j contributes Z_i * Σ_x * H_j * Σ_x * Z_k^T to c3_obs[i,(j,k)]
    # Perm 3: Cx_k contributes Z_i * Σ_x * H_k * Σ_x * Z_j^T to c3_obs[i,(j,k)]
    #
    # Pre-compute the "Sigma_x H_m Sigma_x projected" matrix for each m:
    # ZSigHSigZT_m[j,k] = Z_j * Σ_x * H_m * Σ_x * Z_k^T  — this is an n_endo×n_endo matrix.
    # Pre-build: A_m = Z %*% Sigma_x %*% H_m %*% Sigma_x %*% t(Z)  [n_endo × n_endo].
    # Then: Perm1 adds A_i to c3_obs[i, (j,k)].
    #       Perm2 adds A_j[i,k] to c3_obs[i, (j,k)].
    #       Perm3 adds A_k[i,j] to c3_obs[i, (j,k)].
    #
    # Perm1: for row i, add the n_endo×n_endo matrix A_i flattened.
    # Perms 2&3: for each (j,k), c3_obs[i,(j,k)] += A_j[i,k] + A_k[i,j].
    #
    # Build A[m] = Z %*% Sigma_x %*% H_m %*% Sigma_x %*% t(Z) for all m.
    SigZ <- Sigma_x %*% t(Z)   # n_s × n_endo  (Σ_x · Z^T)
    # A[m, j, k] = Z[j,] %*% Sigma_x %*% H_m %*% Sigma_x %*% Z[k,]^T
    #            = (Z %*% Sigma_x)[j,] %*% H_m %*% (Z %*% Sigma_x)[k,]^T
    ZSig <- Z %*% Sigma_x    # n_endo × n_s  (Z · Σ_x)

    # Materialise n_endo matrices A_m, one per observable:
    A_m_list <- vector("list", n_endo)
    for (m in seq_len(n_endo)) {
      H_m <- matrix(ghxx[m, ], n_s, n_s)
      # A_m = ZSig %*% H_m %*% t(ZSig)  [n_endo × n_endo]
      A_m_list[[m]] <- ZSig %*% H_m %*% t(ZSig)
    }

    for (i in seq_len(n_endo)) {
      # Perm 1: Cx in position i → add A_i to c3_obs[i, :]
      c3_obs[i, ] <- c3_obs[i, ] + as.numeric(A_m_list[[i]])

      # Perms 2 & 3: Cx in positions j and k.
      # c3_obs[i, (j-1)*n_endo+k] += A_j[i,k] + A_k[i,j]
      # Build n_endo × n_endo matrices P2 and P3:
      P2 <- matrix(0, n_endo, n_endo)
      P3 <- matrix(0, n_endo, n_endo)
      for (jj in seq_len(n_endo)) {
        # Perm 2: Cx in position j=jj; contribution to (i, jj, k):
        #   P2[jj, k] = A_jj[i, k]
        P2[jj, ] <- A_m_list[[jj]][i, ]
        # Perm 3: Cx in position k=jj; contribution to (i, j, jj):
        #   P3[j, jj] = A_jj[i, j] → column jj of P3 = row i of A_jj
        P3[, jj] <- A_m_list[[jj]][i, ]
      }
      c3_obs[i, ] <- c3_obs[i, ] + as.numeric(P2) + as.numeric(P3)
    }

    # --- D-term: contribution from ghxu*(e⊗x1) cross term ---
    # D_m = ghxu[m,]*(e⊗x1) where Xu_m = mat(ghxu[m,], n_exo, n_s).
    # e (current shock) is independent of (x1, x2) (lagged).
    # E[D_m * (Z_j x1) * (Zu_k e)]:
    #   = sum_{u,p,r,v} Xu_m[u,p]*Z[j,r]*Zu[k,v] * E[e_u*x1_p*x1_r*e_v]
    #   = sum_{u,p,r,v} Xu_m[u,p]*Z[j,r]*Zu[k,v] * Σ_e[u,v]*Σ_x[p,r]
    #   = Zu[k,]*Σ_e * Xu_m * Σ_x * Z[j,]^T   (scalar for fixed m,j,k)
    # E[D_m * (Zu_j e) * (Z_k x1)] = Zu[j,]*Σ_e * Xu_m * Σ_x * Z[k,]^T (swap j,k labels)
    # E[D_m * (Z_j x1) * (Z_k x1)] = 0 (e indep x1 so E[e_u*x1_p*x1_r*x1_s]=E[e_u]*...=0)
    # E[D_m * (Zu_j e) * (Zu_k e)] = 0 (E[e_u*x1_p*e_v*e_w]=E[x1_p]*...=0)
    #
    # So for each (m, j, k) where e appears in exactly ONE of the two linear partners:
    # E[D_m * T_j * T_k] where T_j = Z_j*x1 + Zu_j*e:
    #   = E[D_m*(Z_j x1)*(Zu_k e)] + E[D_m*(Zu_j e)*(Z_k x1)]
    #   = Zu[k,]*Σ_e*Xu_m*Σ_x*Z[j,]^T + Zu[j,]*Σ_e*Xu_m*Σ_x*Z[k,]^T
    #   = (SeXuSig_m)^T * Zu[k,]^T at Z[j,] + swap
    # where SeXuSig_m = Zu * Σ_e * Xu_m * Σ_x  [n_endo × n_s] ... actually n_endo × n_endo:
    # Define B_m = Zu %*% Sigma_e %*% Xu_m %*% Sigma_x %*% t(Z)  [n_endo × n_endo]
    # Then E[D_m * T_j * T_k] = B_m[k, j] + B_m[j, k]  (both sides contribute)
    #
    # But note: kappa_3(y_i, y_j, y_k) involves ALL THREE permutations of which variable is "D":
    # Perm 1: D in position i → c3_obs[i,(j,k)] += E[D_i*(T_j)*(T_k)] = B_i[k,j] + B_i[j,k]
    # Perm 2: D in position j → c3_obs[i,(j,k)] += E[D_j*(T_i)*(T_k)] = B_j[k,i] + B_j[i,k]
    # Perm 3: D in position k → c3_obs[i,(j,k)] += E[D_k*(T_i)*(T_j)] = B_k[j,i] + B_k[i,j]
    if (!is.null(ghxu)) {
      SeZ <- Sigma_e %*% t(Zu)   # n_exo × n_endo: (Σ_e · Zu^T)

      # Build B_m = Zu %*% Sigma_e %*% Xu_m %*% Sigma_x %*% t(Z)  for each m.
      # Xu_m = mat(ghxu[m,], n_exo, n_s)
      B_m_list <- vector("list", n_endo)
      for (m in seq_len(n_endo)) {
        # byrow=TRUE: ghxu[m,] is laid out as (exo SLOW, state FAST) per the
        # Kronecker product e⊗x1; reshape to [u, p] = [exo, state] row-major.
        Xu_m <- matrix(ghxu[m, ], n_exo, n_s, byrow = TRUE)
        B_m_list[[m]] <- Zu %*% Sigma_e %*% Xu_m %*% Sigma_x %*% t(Z)  # n_endo × n_endo
      }

      for (i in seq_len(n_endo)) {
        # Perm 1: D in position i
        # c3_obs[i,(j,k)] += B_i[k,j] + B_i[j,k]  = (B_i + t(B_i))[j,k]
        c3_obs[i, ] <- c3_obs[i, ] + as.numeric(B_m_list[[i]] + t(B_m_list[[i]]))

        # Perms 2 & 3: D in positions j and k
        # Perm 2: c3_obs[i,(j,k)] += E[D_j * T_i * T_k] = B_j[k,i] + B_j[i,k]
        # Perm 3: c3_obs[i,(j,k)] += E[D_k * T_i * T_j] = B_k[j,i] + B_k[i,j]
        # Build n_endo × n_endo matrices D2 and D3:
        D2 <- matrix(0, n_endo, n_endo)
        D3 <- matrix(0, n_endo, n_endo)
        for (jj in seq_len(n_endo)) {
          # Perm 2: D in position j=jj; c3_obs[i,(jj,k)] += B_jj[k,i] + B_jj[i,k]
          # D2[jj, k] = B_jj[k,i] + B_jj[i,k]
          D2[jj, ] <- B_m_list[[jj]][, i] + B_m_list[[jj]][i, ]
          # Perm 3: D in position k=jj; c3_obs[i,(j,jj)] += B_jj[j,i] + B_jj[i,j]
          # D3[j, jj] = B_jj[j,i] + B_jj[i,j]
          D3[, jj] <- B_m_list[[jj]][, i] + B_m_list[[jj]][i, ]
        }
        c3_obs[i, ] <- c3_obs[i, ] + as.numeric(D2) + as.numeric(D3)
      }
    }

    # --- E-term: contribution from ghuu*(e⊗e - Σ_e) quadratic in e ---
    # Eu_m = (1/2)*ghuu[m,]*(e⊗e - Σ_e), Uu_m = mat(ghuu[m,], n_exo, n_exo).
    # E[Eu_m * (Zu_j e) * (Zu_k e)]:
    #   = (1/2)*sum_{u,v,w,z} Uu_m[u,v]*Zu[j,w]*Zu[k,z]*E[(e_u e_v-Σ_e[u,v])*e_w*e_z]
    # By Isserlis: E[(e_u e_v - Σ_e[u,v])*e_w*e_z] = Σ_e[u,w]Σ_e[v,z] + Σ_e[u,z]Σ_e[v,w]
    # E[Eu_m * (Zu_j e) * (Zu_k e)] = (1/2)*(ZuSe_j * Uu_m * ZuSe_k^T + ZuSe_j * Uu_m^T * ZuSe_k^T)
    #   where ZuSe_j = Zu[j,] %*% Σ_e  [1 × n_exo]
    # Since Uu_m is symmetric: = ZuSe_j %*% Uu_m %*% ZuSe_k^T
    # E[Eu_m * (Z_j x1) * (Zu_k e)] = 0 (x1 indep of e, E[x1]=0)
    # E[Eu_m * (Z_j x1) * (Z_k x1)] = 0 (Eu_m is centered, indep of x1)
    # E[Eu_m * (Zu_j e) * (Z_k x1)] = 0 (same reason)
    #
    # So: E[Eu_m * T_j * T_k] = ZuSe_j %*% Uu_m %*% ZuSe_k^T   (scalar for fixed m,j,k)
    # where ZuSe_m = Zu[m,] %*% Σ_e  (1 × n_exo).
    #
    # Three permutations of kappa_3(y_i, y_j, y_k):
    # Perm 1: Eu in position i → c3_obs[i,(j,k)] += ZuSe_j %*% Uu_i %*% ZuSe_k^T
    # Perm 2: Eu in position j → c3_obs[i,(j,k)] += ZuSe_i %*% Uu_j %*% ZuSe_k^T
    # Perm 3: Eu in position k → c3_obs[i,(j,k)] += ZuSe_i %*% Uu_k %*% ZuSe_j^T
    if (!is.null(ghuu)) {
      # Pre-compute ZuSe[m,] = Zu[m,] %*% Sigma_e  [n_endo × n_exo]
      ZuSe <- Zu %*% Sigma_e   # n_endo × n_exo

      # For each m: E_m_mat[j,k] = ZuSe[j,] %*% Uu_m %*% ZuSe[k,]^T
      #           = (ZuSe %*% Uu_m %*% t(ZuSe))[j,k]
      E_m_list <- vector("list", n_endo)
      for (m in seq_len(n_endo)) {
        # byrow=TRUE: ghuu[m,] is laid out (exo SLOW, exo FAST) per e⊗e;
        # reshape to [u, v] = [exo, exo] row-major.
        Uu_m <- matrix(ghuu[m, ], n_exo, n_exo, byrow = TRUE)
        E_m_list[[m]] <- ZuSe %*% Uu_m %*% t(ZuSe)   # n_endo × n_endo
      }

      for (i in seq_len(n_endo)) {
        # Perm 1: Eu in position i → add E_i_mat to c3_obs[i, :]
        c3_obs[i, ] <- c3_obs[i, ] + as.numeric(E_m_list[[i]])

        # Perms 2 & 3: Eu in positions j and k
        # Perm 2: c3_obs[i,(j,k)] += E_j_mat[i,k] = ZuSe[i,]*Uu_j*ZuSe[k,]^T
        # Perm 3: c3_obs[i,(j,k)] += E_k_mat[i,j] = ZuSe[i,]*Uu_k*ZuSe[j,]^T
        E2 <- matrix(0, n_endo, n_endo)
        E3 <- matrix(0, n_endo, n_endo)
        for (jj in seq_len(n_endo)) {
          # Perm 2: E in j=jj; E2[jj,k] = E_jj_mat[i,k]
          E2[jj, ] <- E_m_list[[jj]][i, ]
          # Perm 3: E in k=jj; E3[j,jj] = E_jj_mat[i,j]
          E3[, jj] <- E_m_list[[jj]][i, ]
        }
        c3_obs[i, ] <- c3_obs[i, ] + as.numeric(E2) + as.numeric(E3)
      }
    }

    # --- F-term: products of three second-chaos terms (order sigma^6) ---
    # The B-E terms above are E[L L P] with L the Gaussian-linear part and P a
    # second-chaos term. The remaining exact contribution is E[P_i P_j P_k]:
    # chi-square-type skewness of the quadratic terms and of the x2 state.
    # It is O(sigma^6) against O(sigma^4) for B-E, so omitting it makes the
    # analytic third cumulant fall increasingly short of the pruned system's
    # true one as the shock scale grows.
    c3_obs <- c3_obs + .third_cumulant_second_chaos(
      ghx, ghu, ghxx, ghxu, ghuu, state_idx, Sigma_x, Sigma_e)
  }

  # ---- Skewed shocks ----
  alpha <- .cumulant_shock_skew(model, exo, params, Sigma_e)
  if (!is.null(alpha)) {
    .check_skew_moments(.dr_perturbation_order(dr), 3L,
                        what = "compute_third_cumulant")
    ## linear solution: the only source of third cumulants is the shocks' own
    c3_obs <- .linear_third_cumulant(ghx, ghu, state_idx,
                                     .csn_third_cumulant(Sigma_e, alpha))
  }

  # ---- Marginal skewness ----
  # γ_1 = κ_3(y_i) / σ_i^3  where κ_3(y_i) = c3_obs[i, (i,i)]
  skewness <- rep(0, n_endo)
  names(skewness) <- endo

  # First need variance (first-order is fine for normalisation)
  var_y <- compute_moments(dr, model, params = params)$var_cov
  sd_y <- sqrt(pmax(diag(var_y), 0))

  for (i in seq_len(n_endo)) {
    # c3_obs[i, :] is n_obs^2 vector; extract element at (i,i)
    idx <- (i - 1) * n_endo + i
    if (sd_y[i] > 1e-14) {
      skewness[i] <- c3_obs[i, idx] / sd_y[i]^3
    }
  }

  dimnames(c3_obs) <- list(endo, paste0(rep(endo, each = n_endo), "_", endo))

  list(
    c3_obs   = c3_obs,
    skewness = skewness,
    mean_obs = mean_obs,
    Sigma_x  = Sigma_x,
    c3_211   = c3_211
  )
}


# ============================================================================
# Fourth cumulant of pruned state-space  (M2015 eqs. 17-20)
# ============================================================================

#' Compute fourth-order Gaussian moment E[x⊗x⊗x⊗x]
#'
#' For zero-mean Gaussian x with covariance Σ, the fourth moment is:
#'   E[x_i x_j x_k x_l] = Σ_{ij}·Σ_{kl} + Σ_{ik}·Σ_{jl} + Σ_{il}·Σ_{jk}
#'
#' Returns an (n_s^2 × n_s^2) matrix where column (k,l) indexes the
#' n_s^2 flattened vector for pair (i,j).
#'
#' @param Sigma_x n_s × n_s state covariance
#' @return n_s^2 × n_s^2 matrix: E[(x⊗x) · (x⊗x)']
#' @noRd
.fourth_moment_gaussian <- function(Sigma_x) {
  n_s <- nrow(Sigma_x)
  n_s2 <- n_s * n_s
  M4 <- matrix(0, n_s2, n_s2)

  # Vectorized computation
  vec_Sigma <- as.numeric(Sigma_x)  # n_s^2

  for (ij in seq_len(n_s2)) {
    i <- ((ij - 1L) %/% n_s) + 1L
    j <- ((ij - 1L) %% n_s) + 1L

    for (kl in seq_len(n_s2)) {
      k <- ((kl - 1L) %/% n_s) + 1L
      l <- ((kl - 1L) %% n_s) + 1L

      M4[ij, kl] <- Sigma_x[i, j] * Sigma_x[k, l] +
                    Sigma_x[i, k] * Sigma_x[j, l] +
                    Sigma_x[i, l] * Sigma_x[j, k]
    }
  }
  M4
}


#' Marginal 4th cumulant of pruned observables via a linear+quadratic form
#'
#' The centered pruned observable for a single variable i is exactly a
#' linear-plus-quadratic form in the Gaussian innovation history
#' \eqn{w = (e_t, e_{t-1}, \dots)}:
#'   \deqn{y_{i,t} - \mathrm{E}[y_i] = a' w + (w' M w - \mathrm{tr}(M S))}
#' where \eqn{S} is the (block-diagonal) covariance of \eqn{w}.  This holds
#' because (a) the first-order state is an MA(\eqn{\infty}) of \eqn{e};
#' (b) the second-order state \eqn{x^{(2)}} is the \eqn{h_x}-discounted
#' accumulation of the quadratic driving terms; and (c) the contemporaneous
#' \eqn{g_{hxx}/g_{hxu}/g_{huu}} families are quadratic in \eqn{(x_{t-1}, e_t)}.
#'
#' For such a form the cumulants are closed-form (generalized chi-square):
#'   \deqn{\kappa_2 = a'Sa + 2\,\mathrm{tr}((MS)^2)}
#'   \deqn{\kappa_4 = 48\,\mathrm{tr}((MS)^4) + 48\, a' S M S M S a}
#' (the odd cross terms \eqn{\kappa(L,L,L,Q)} and \eqn{\kappa(L,Q,Q,Q)} vanish
#' by Gaussian parity; \eqn{\kappa_4(L)=0} as \eqn{L} is exactly Gaussian).
#' This was verified against the univariate oracle \eqn{Y=g+\tfrac12 g^2}:
#' \eqn{\kappa_4 = 12 v^3 + 3 v^4}, \eqn{v=\mathrm{Var}(g)}.
#'
#' The innovation history is truncated at \code{n_lag} lags; the contribution
#' of \eqn{x^{(2)}} decays like \eqn{\rho(h_x)^{\text{lag}}}, so \code{n_lag}
#' is chosen so the truncation error sits far below Monte-Carlo error.
#'
#' @param Z,Zu    n_endo × n_s / n_endo × n_exo observation loadings (= ghx
#'   state columns / ghu).
#' @param hx,hu   n_s × n_s / n_s × n_exo first-order state recursion.
#' @param hxx,hxu,huu state-row second-order blocks (n_s × n_s^2 etc.).
#' @param ghxx,ghxu,ghuu full endo-row second-order blocks.
#' @param Sigma_x,Sigma_e stationary state / shock covariance.
#' @param n_lag   innovation-history truncation depth.
#' @return List with marginal \code{kappa2} and \code{kappa4} (length n_endo).
#' @noRd
.fourth_cumulant_qform_marginal <- function(Z, Zu, hx, hu,
                                            hxx, hxu, huu,
                                            ghxx, ghxu, ghuu,
                                            Sigma_x, Sigma_e, n_lag) {
  n_s   <- nrow(hx)
  n_exo <- nrow(Sigma_e)
  n_endo <- nrow(Z)

  # Innovation window w = (e_t, e_{t-1}, ..., e_{t-n_lag}); S = blockdiag(Sigma_e).
  L  <- n_lag
  nw <- (L + 1L) * n_exo
  S  <- matrix(0, nw, nw)
  for (j in 0:L) S[j * n_exo + seq_len(n_exo), j * n_exo + seq_len(n_exo)] <- Sigma_e
  eblk <- function(k) k * n_exo + seq_len(n_exo)

  # Powers of hx: hxpow[[p+1]] = hx^p, p = 0..L+1.
  hxpow <- vector("list", L + 2L)
  hxpow[[1]] <- diag(n_s)
  for (p in seq_len(L + 1L)) hxpow[[p + 1L]] <- hxpow[[p]] %*% hx

  # x1_{t-q} as a linear map from w (n_s × nw):
  #   x1_{t-q} = sum_{m>=0} hx^m hu e_{t-q-m}; pick e_{t-k}, k = q + m.
  x1map <- function(q) {
    Lm <- matrix(0, n_s, nw)
    if (L >= q) for (m in 0:(L - q)) {
      k <- q + m
      Lm[, eblk(k)] <- hxpow[[m + 1L]] %*% hu
    }
    Lm
  }
  X1lags <- lapply(seq_len(L + 1L), x1map)  # X1lags[[q]] = x1_{t-q}
  E0 <- matrix(0, n_exo, nw); E0[, eblk(0)] <- diag(n_exo)  # e_t selector

  # Closed-form cumulants of y = a'w + w'Mw (M symmetric).
  k2f <- function(a, M) {
    MS <- M %*% S
    as.numeric(crossprod(a, S %*% a)) + 2 * sum(MS * t(MS))
  }
  ## kappa4 = 48 tr((MS)^4) [trace] + 48 a'SMSMSa [chain].  Return both so the
  ## caller can swap in an exact closed-form chain and keep only the (small,
  ## fast-converging) trace from this truncated-window quadrature.
  k4f <- function(a, M) {
    MS  <- M %*% S
    MS2 <- MS %*% MS
    SMSMSa <- S %*% (M %*% (S %*% (M %*% (S %*% a))))
    c(trace = 48 * sum(MS2 * t(MS2)),
      chain = 48 * as.numeric(crossprod(a, SMSMSa)))
  }

  # Accumulate a bilinear contribution  Arows' Coef Brows.  The caller
  # symmetrises M exactly once at the end (M <- (M + t(M))/2), so the raw
  # (unsymmetrised) crossprod is accumulated here: sum_b 0.5*(P_b + t(P_b)) =
  # 0.5*(sum_b P_b + t(sum_b P_b)).  Dropping the per-call symmetrisation avoids
  # ~3*n_lag transposes of the dense n_w x n_w matrix per observable (the
  # dominant cost -- t.default was ~35% of this routine's runtime).
  addquad <- function(M, Arows, Brows, Coef) {
    M + crossprod(Arows, Coef %*% Brows)   # t(Arows) %*% Coef %*% Brows
  }

  kappa2       <- numeric(n_endo)
  kappa4       <- numeric(n_endo)
  kappa4_trace <- numeric(n_endo)
  kappa4_chain <- numeric(n_endo)

  X1tm1 <- X1lags[[1]]  # x1_{t-1}
  for (i in seq_len(n_endo)) {
    # Linear part: a' w = Z_i x1_{t-1} + Zu_i e_t.
    a <- as.numeric(Z[i, ] %*% X1tm1 + Zu[i, ] %*% E0)

    M <- matrix(0, nw, nw)
    Hi  <- matrix(ghxx[i, ], n_s, n_s)
    Xui <- matrix(ghxu[i, ], n_exo, n_s, byrow = TRUE)
    Uui <- matrix(ghuu[i, ], n_exo, n_exo, byrow = TRUE)

    # Contemporaneous quadratic families (use x1_{t-1}, e_t):
    M <- addquad(M, X1tm1, X1tm1, 0.5 * Hi)   # 0.5 ghxx (x1_{t-1} ⊗ x1_{t-1})
    M <- addquad(M, E0,    X1tm1, Xui)        # ghxu (e_t ⊗ x1_{t-1})
    M <- addquad(M, E0,    E0,    0.5 * Uui)  # 0.5 ghuu (e_t ⊗ e_t)

    # Second-order state term  Z_i x2c_{t-1} = sum_{j>=1} (Z_i hx^{j-1}) driver_{t-j}
    # driver_{t-j} = 0.5 hxx(x1_{t-1-j}⊗x1_{t-1-j}) + hxu(e_{t-j}⊗x1_{t-1-j})
    #               + 0.5 huu(e_{t-j}⊗e_{t-j}).
    Zi <- Z[i, ]
    for (j in seq_len(L)) {
      coefv <- as.numeric(Zi %*% hxpow[[j]])   # Z_i hx^{j-1}
      Xq <- X1lags[[j + 1L]]                   # x1_{t-1-j}
      Ek <- matrix(0, n_exo, nw); Ek[, eblk(j)] <- diag(n_exo)  # e_{t-j}
      Hc <- matrix(0, n_s, n_s)
      Uc <- matrix(0, n_exo, n_exo)
      Xc <- matrix(0, n_exo, n_s)
      for (p in seq_len(n_s)) {
        Hc <- Hc + coefv[p] * matrix(hxx[p, ], n_s, n_s)
        Uc <- Uc + coefv[p] * matrix(huu[p, ], n_exo, n_exo, byrow = TRUE)
        Xc <- Xc + coefv[p] * matrix(hxu[p, ], n_exo, n_s, byrow = TRUE)
      }
      M <- addquad(M, Xq, Xq, 0.5 * Hc)
      M <- addquad(M, Ek, Xq, Xc)
      M <- addquad(M, Ek, Ek, 0.5 * Uc)
    }
    M <- (M + t(M)) / 2

    kappa2[i]   <- k2f(a, M)
    k4          <- k4f(a, M)
    kappa4_trace[i] <- k4[["trace"]]
    kappa4_chain[i] <- k4[["chain"]]
    kappa4[i]   <- k4[["trace"]] + k4[["chain"]]
  }

  list(kappa2 = kappa2, kappa4 = kappa4,
       kappa4_trace = kappa4_trace, kappa4_chain = kappa4_chain)
}


#' Solve the discrete Lyapunov tensor equation (I - hx^{⊗4}) vec(C) = vec(R).
#'
#' Uses the eigendecomposition of hx so the equation decouples element-wise in
#' the eigenbasis (the same device as \code{.solve_third_cross_cumulant}).
#'
#' @param hx n_s × n_s state transition.
#' @param R  n_s × n_s × n_s × n_s driving tensor.
#' @return n_s × n_s × n_s × n_s solution tensor.
#' @noRd
.solve_lyap4 <- function(hx, R) {
  n_s <- nrow(hx)
  applymode <- function(A, M, mode) {
    d  <- dim(A); rest <- setdiff(1:4, mode)
    A2 <- matrix(aperm(A, c(mode, rest)), d[mode])
    A2 <- array(M %*% A2, c(nrow(M), d[rest]))
    aperm(A2, order(c(mode, rest)))
  }
  ## Singular eigenvector basis (repeated exact eigenvalue): doubling instead.
  eb <- .tensor_lyap_eigenbasis(hx)
  if (is.null(eb))
    return(.tensor_lyap_doubling(hx, R, function(A, X)
      applymode(applymode(applymode(applymode(X, A, 1), A, 2), A, 3), A, 4)))
  V <- eb$V; lam <- eb$lam; Vi <- eb$Vi
  Rt <- applymode(applymode(applymode(applymode(R, Vi, 1), Vi, 2), Vi, 3), Vi, 4)
  Ct <- array(0 + 0i, dim(Rt))
  for (p in seq_len(n_s)) for (q in seq_len(n_s))
    for (r in seq_len(n_s)) for (s in seq_len(n_s))
      Ct[p, q, r, s] <- Rt[p, q, r, s] /
        (1 - lam[p] * lam[q] * lam[r] * lam[s])
  Re(applymode(applymode(applymode(applymode(Ct, V, 1), V, 2), V, 3), V, 4))
}

#' Fourth-order state cross-cumulant C2211[p,q,r,s] = cum(x2_p, x2_q, x1_r, x1_s).
#'
#' The stationary 4th-order cross-cumulant of the pruned order-2 state solves
#' (I - hx^{⊗4}) vec(C2211) = vec(RHS4), where RHS4 collects the driving terms
#' from substituting the x2 recursion x2 = hx x2_{-1} + W (W the quadratic
#' driving) and x1 = hx x1_{-1} + hu e into the cumulant.  Because x2 appears at
#' most twice and its only nonzero joint cumulants with x1 are Cov(x2,x2),
#' cum(x2,x1,x1)=C211 and C2211 itself, RHS4 reduces to (using e ⟂ x1_{-1}):
#'   1-x2 terms (use C211 + Sigma_x), and 0-x2 terms = cum(W_p, W_q, x1_r, x1_s)
#'   which is a pure-Gaussian 2-quadratic-2-linear cumulant (Wick necklace).
#' Validated to Monte-Carlo error against simulated state cross-cumulants.
#'
#' @param hx,hu state transition / shock-impact (n_s × n_s, n_s × n_exo).
#' @param hxx,hxu,huu state second-order rows (n_s × ...).
#' @param Sigma_x,Sigma_e stationary state / shock covariance.
#' @param C211 n_s × n_s^2 third cross-cumulant (col r + (s-1)n_s).
#' @return n_s × n_s × n_s × n_s tensor.
#' @noRd
.fourth_cross_cumulant <- function(hx, hu, hxx, hxu, huu, Sigma_x, Sigma_e, C211) {
  n_s   <- nrow(hx); n_exo <- nrow(Sigma_e)
  Hxx <- lapply(seq_len(n_s), function(p) matrix(hxx[p, ], n_s, n_s))
  Xu  <- lapply(seq_len(n_s), function(p) matrix(hxu[p, ], n_exo, n_s, byrow = TRUE))
  Uu  <- lapply(seq_len(n_s), function(p) matrix(huu[p, ], n_exo, n_exo, byrow = TRUE))
  C3  <- function(i, j, k) C211[i, j + (k - 1L) * n_s]

  ## ---- 1-x2 terms (Pa in slot1, W in slot2) + p<->q transpose ----
  ## (hxx family) cum(hx_p a, 0.5 Hxx_q(b⊗b), hx_r b, hx_s b)
  T1 <- array(0, c(n_s, n_s, n_s, n_s))
  for (p in seq_len(n_s)) for (q in seq_len(n_s))
    for (r in seq_len(n_s)) for (s in seq_len(n_s)) {
      acc <- 0
      for (i in seq_len(n_s)) for (k in seq_len(n_s)) for (l in seq_len(n_s)) {
        hh <- hx[p, i] * hx[r, k] * hx[s, l]; if (hh == 0) next
        for (mm in seq_len(n_s)) for (nn in seq_len(n_s)) {
          Hq <- Hxx[[q]][mm, nn]; if (Hq == 0) next
          K <- C3(i, mm, k) * Sigma_x[nn, l] + C3(i, nn, l) * Sigma_x[mm, k] +
               C3(i, mm, l) * Sigma_x[nn, k] + C3(i, nn, k) * Sigma_x[mm, l]
          acc <- acc + 0.5 * hh * Hq * K
        }
      }
      T1[p, q, r, s] <- acc
    }
  ## (hxu family) cross of e_t with one linear, x1_{-1} with the other
  T2 <- array(0, c(n_s, n_s, n_s, n_s))
  for (p in seq_len(n_s)) for (q in seq_len(n_s))
    for (r in seq_len(n_s)) for (s in seq_len(n_s)) {
      acc <- 0
      for (i in seq_len(n_s)) for (k in seq_len(n_s)) for (l in seq_len(n_s)) {
        cc <- C3(i, k, l); if (cc == 0) next
        for (u in seq_len(n_exo)) for (v in seq_len(n_exo)) {
          xu <- Xu[[q]][u, k]; if (xu == 0) next
          se <- Sigma_e[u, v]; if (se == 0) next
          acc <- acc + hx[p, i] * xu * hu[r, v] * hx[s, l] * se * cc
          acc <- acc + hx[p, i] * xu * hx[r, l] * hu[s, v] * se * cc
        }
      }
      T2[p, q, r, s] <- acc
    }
  oneX2 <- T1 + T2
  oneX2 <- oneX2 + aperm(oneX2, c(2, 1, 3, 4))

  ## ---- 0-x2 terms = cum(W_p, W_q, x1_r, x1_s) pure-Gaussian Wick ----
  d  <- n_s + n_exo
  Sg <- matrix(0, d, d); Sg[seq_len(n_s), seq_len(n_s)] <- Sigma_x
  Sg[(n_s + 1L):d, (n_s + 1L):d] <- Sigma_e
  bi <- seq_len(n_s); ei <- (n_s + 1L):d
  Wm <- vector("list", n_s); ar <- matrix(0, d, n_s)
  for (p in seq_len(n_s)) {
    M <- matrix(0, d, d)
    M[bi, bi] <- 0.5 * Hxx[[p]]
    M[bi, ei] <- 0.5 * t(Xu[[p]]); M[ei, bi] <- 0.5 * Xu[[p]]
    M[ei, ei] <- 0.5 * Uu[[p]]
    Wm[[p]] <- M
  }
  for (r in seq_len(n_s)) { ar[bi, r] <- hx[r, ]; ar[ei, r] <- hu[r, ] }
  zeroX2 <- array(0, c(n_s, n_s, n_s, n_s))
  for (p in seq_len(n_s)) for (q in seq_len(n_s)) {
    ## Wick chain Sg Wp Sg Wq Sg. Formerly Cp Sg^{-1} Cq, which is the same
    ## matrix but needs Sg invertible: fs2000's 4-state Sigma_x is rank 2
    ## (singular values ~1e-1, 1e-4, 1e-19, 1e-20), so solve(Sg) failed at
    ## EVERY parameter value and cumulant order 4 could not be evaluated.
    Cp <- Sg %*% Wm[[p]] %*% Sg; Cq <- Sg %*% Wm[[q]] %*% Sg
    CpSq <- Cp %*% Wm[[q]] %*% Sg; CqSp <- Cq %*% Wm[[p]] %*% Sg
    for (r in seq_len(n_s)) for (s in seq_len(n_s))
      zeroX2[p, q, r, s] <- 4 * as.numeric(ar[, r] %*% CpSq %*% ar[, s]) +
                            4 * as.numeric(ar[, r] %*% CqSp %*% ar[, s])
  }
  .solve_lyap4(hx, oneX2 + zeroX2)
}

#' Exact closed-form "chain" part of the marginal 4th cumulant.
#'
#' For the observable y_i (centered) = a'g + g'Mc g + Z_i x2 (g = (x1_{-1}, e_t)
#' Gaussian, Mc the contemporaneous quadratic, Z_i x2 the second-order state),
#' the marginal kappa4 = 48 a'S M S M S a (chain) + 48 tr((MS)^4) (trace), with
#' M = Mc + Mx the full quadratic.  The dominant chain expands exactly into
#'   contemp = 48 a'S Mc S Mc S a,
#'   domB    = 6 Z_i^{⊗4} : C2211   (= 48 a'S Mx S Mx S a),
#'   cross   = 48 sum_p Z_i[p] sum_{j,k} a_x1[j] C211(p,j,k) (Mc Sg a)_x1[k]
#'             (= 48 (a'S Mc S Mx S a + a'S Mx S Mc S a)).
#' No innovation-window truncation -> exact at any rho(hx) < 1.
#'
#' @return n_endo numeric vector of the chain contribution to kappa4.
#' @noRd
.fourth_cumulant_chain_closed <- function(ghx, ghu, ghxx, ghxu, ghuu,
                                          hx, Sigma_x, Sigma_e, C211, C2211) {
  n_endo <- nrow(ghx); n_s <- nrow(hx); n_exo <- nrow(Sigma_e)
  C3 <- function(i, j, k) C211[i, j + (k - 1L) * n_s]
  d  <- n_s + n_exo
  Sg <- matrix(0, d, d); Sg[seq_len(n_s), seq_len(n_s)] <- Sigma_x
  Sg[(n_s + 1L):d, (n_s + 1L):d] <- Sigma_e
  bi <- seq_len(n_s); ei <- (n_s + 1L):d
  out <- numeric(n_endo)
  for (i in seq_len(n_endo)) {
    Zi <- ghx[i, seq_len(n_s)]
    a  <- numeric(d); a[bi] <- Zi; a[ei] <- ghu[i, ]
    Mc <- matrix(0, d, d)
    Mc[bi, bi] <- 0.5 * matrix(ghxx[i, ], n_s, n_s)
    Xui <- matrix(ghxu[i, ], n_exo, n_s, byrow = TRUE)
    Mc[bi, ei] <- 0.5 * t(Xui); Mc[ei, bi] <- 0.5 * Xui
    Mc[ei, ei] <- 0.5 * matrix(ghuu[i, ], n_exo, n_exo, byrow = TRUE)
    Mc <- (Mc + t(Mc)) / 2
    contemp <- 48 * as.numeric(a %*% (Sg %*% Mc %*% Sg %*% Mc %*% Sg) %*% a)
    domB <- 0
    for (p in seq_len(n_s)) for (q in seq_len(n_s))
      for (r in seq_len(n_s)) for (s in seq_len(n_s))
        domB <- domB + Zi[p] * Zi[q] * Zi[r] * Zi[s] * C2211[p, q, r, s]
    domB <- 6 * domB
    MSga <- as.numeric(Mc %*% Sg %*% a)
    cross <- 0
    for (p in seq_len(n_s)) {
      acc <- 0
      for (j in seq_len(n_s)) for (k in seq_len(n_s))
        acc <- acc + a[j] * C3(p, j, k) * MSga[k]
      cross <- cross + Zi[p] * acc
    }
    cross <- 48 * cross
    out[i] <- contemp + domB + cross
  }
  out
}

#' Compute the unconditional fourth cumulant (excess kurtosis) of observables
#'
#' Following Mutschler (2015) eqs. (17)-(20). The fourth cumulant captures
#' unconditional excess kurtosis induced by the second-order layer of the
#' pruned state-space.
#'
#' For Gaussian shocks, the first-order layer has zero excess kurtosis.
#' Non-zero kurtosis arises from the quadratic (second-order) layer.
#'
#' @param dr    DecisionRules2 (or higher)
#' @param model dynhr_mod
#' @param params Named numeric parameter vector, or \code{NULL} (default).
#'   The shock covariance comes from \code{params} when supplied, else from
#'   \code{dr$Sigma_e} (set by \code{\link{solve_perturbation}}), else from
#'   the model's shocks block at \code{model$param_values}.
#' @param method Either \code{"window"} (default; the innovation-history
#'   truncated-window trace, \code{.fourth_cumulant_qform_marginal}) or
#'   \code{"closed_form"} (opt-in; delegates to
#'   \code{.fourth_cumulant_closed_form()} in \code{R/cumulant-c2222.R}, which
#'   removes the O(n_lag) window sum entirely but is a PARTIAL closed form:
#'   the chain term is exact, the trace term is contemporaneous-only and
#'   omits the x2-self / x2-cross trace corrections -- see that file's header
#'   for the full accounting of which necklace terms are dropped and why. Not
#'   validated near the unit root; prefer \code{"window"} there.
#' @return List:
#'   \item{kurtosis_obs}{Named numeric vector of marginal excess kurtosis gamma_2}
#'   \item{c4_obs}{n_endo × n_endo^3 matrix: fourth cumulant in the FULL
#'     endogenous layout (column \eqn{(j-1)n^2 + (k-1)n + l}).  Consumers that
#'     match it against \code{sample_cumulants()$c4} must project it onto the
#'     observables with \code{.project_c4_obs()} first.}
#' @export
compute_fourth_cumulant <- function(dr, model, params = NULL,
                                    method = c("window", "closed_form")) {
  method <- match.arg(method)
  ## mixed blocks contracted as (e %x% x): see MIXED-BLOCK LAYOUT CONVENTION
  dr <- .with_mixed_layout(dr, "u_slow")
  if (!is.null(.cumulant_shock_skew(model, dr$exo_names, params,
                                    .resolve_sigma_e(dr, model, params))))
    ## no fourth cumulant of the skewed shocks at any order
    .check_skew_moments(max(1L, .dr_perturbation_order(dr)), 4L,
                        what = "compute_fourth_cumulant")
  if (identical(method, "closed_form"))
    return(.fourth_cumulant_closed_form(dr, model, params))

  endo      <- dr$endo_names
  exo       <- dr$exo_names
  state_idx <- dr$state_idx
  n_endo    <- length(endo)
  n_exo     <- length(exo)
  n_s       <- length(state_idx)

  ghx  <- dr$ghx;   ghu  <- dr$ghu
  ghxx <- dr$ghxx %||% NULL
  ghxu <- dr$ghxu %||% NULL
  ghuu <- dr$ghuu %||% NULL

  Sigma_e <- .resolve_sigma_e(dr, model, params)

  hx  <- ghx [state_idx, , drop = FALSE]
  hu  <- ghu [state_idx, , drop = FALSE]
  hxx <- if (!is.null(ghxx)) ghxx[state_idx, , drop = FALSE] else NULL
  hxu <- if (!is.null(ghxu)) ghxu[state_idx, , drop = FALSE] else NULL
  huu <- if (!is.null(ghuu)) ghuu[state_idx, , drop = FALSE] else NULL

  # First-order variance
  Sigma_x <- .state_covariance(hx, hu, Sigma_e)

  # Fourth cumulant marginal estimates
  kurtosis <- rep(0, n_endo)
  names(kurtosis) <- endo

  # c4_obs: n_endo × n_endo^3 (flattened)
  c4_obs <- matrix(0, n_endo, n_endo * n_endo * n_endo)

  if (n_s > 0L && !is.null(hxx) && !is.null(hxu) && !is.null(huu)) {
    Z  <- ghx[, seq_len(n_s), drop = FALSE]  # n_endo × n_s
    Zu <- ghu                                 # n_endo × n_exo

    # Innovation-history truncation depth: the x^(2) accumulation enters the
    # observable with weight ~ rho(hx)^lag, and it enters the (normalized)
    # kurtosis quadratically, so rho^n_lag <= 1e-4 already puts the truncation
    # error far below any Monte-Carlo error (verified: kurtosis at n_lag=120 vs
    # 480 agrees to 4 decimals even at rho=0.95).  Capped at 150 to keep the
    # dense quadratic-form tractable for the GMM / gradient path.
    rho   <- max(abs(eigen(hx, only.values = TRUE)$values))
    rho   <- min(max(rho, 1e-6), 1 - 1e-8)

    ## kappa4 = chain (48 a'SMSMSa, exact closed-form, no truncation) + trace
    ## (48 tr((MS)^4)).  The chain is the dominant ~99.5% and is the piece that
    ## decays only as rho^{2*lag}; computing it in closed form removes the
    ## innovation-window truncation entirely (exact at any rho < 1, fixing
    ## near-unit-root models).  The trace decays as rho^{4*lag} -- twice as fast
    ## -- so it converges at half the n_lag, keeping the dense quadratic-form
    ## build small.
    C211_4 <- .solve_third_cross_cumulant(
      hx, .third_cumulant_rhs(hxx, Sigma_x, hxu = hxu, huu = huu,
                              hu = hu, hx = hx, Sigma_e = Sigma_e))
    C2211  <- .fourth_cross_cumulant(hx, hu, hxx, hxu, huu,
                                     Sigma_x, Sigma_e, C211_4)
    chain  <- .fourth_cumulant_chain_closed(
      ghx, ghu, ghxx, ghxu, ghuu, hx, Sigma_x, Sigma_e, C211_4, C2211)

    n_lag <- as.integer(min(max(ceiling(log(1e-7) / (4 * log(rho))), 20L), 150L))
    qf <- .fourth_cumulant_qform_marginal(
      Z, Zu, hx, hu, hxx, hxu, huu, ghxx, ghxu, ghuu,
      Sigma_x, Sigma_e, n_lag = n_lag)
    kappa4_vec <- chain + qf$kappa4_trace

    ## Exact marginal variance for the kurtosis denominator.  The q-form's
    ## kappa2 = a'Sa + 2 tr((MS)^2) converges only as rho^{2*lag}, so the
    ## reduced trace-n_lag would under-resolve it; compute_moments() gives the
    ## exact pruned order-2 variance with no truncation.
    var_total <- diag(compute_moments(dr, model, params = params)$var_cov)

    for (i in seq_len(n_endo)) {
      k2 <- var_total[i]
      if (k2 > 1e-30) {
        kurtosis[i] <- kappa4_vec[i] / k2^2     # excess kurtosis γ_2 = κ_4 / σ^4

        # Fill the marginal (i,i,i,i) entry of the c4 tensor (κ_4, not γ_2):
        # col-major flatten of (i2,i3,i4) into the row-i column index.
        col_idx <- 1 + (i - 1L) + n_endo * (i - 1L) + n_endo^2 * (i - 1L)
        if (col_idx <= ncol(c4_obs)) c4_obs[i, col_idx] <- kappa4_vec[i]
      }
    }
  }

  list(
    kurtosis_obs = kurtosis,
    c4_obs       = c4_obs
  )
}


#' Column index map projecting an endo-space c3 tensor onto the observables
#'
#' \code{compute_third_cumulant()} returns \code{c3_obs} in the FULL endo
#' layout, \code{n_endo x n_endo^2} with column \eqn{(j-1) n_{endo} + k}, and
#' it fills EVERY \eqn{(i,j,k)} entry.  The sample k-statistic
#' \code{sample_cumulants()$c3} is \code{n_obs x n_obs^2} with column
#' \eqn{(j-1) n_{obs} + k}.
#'
#' The assembly this replaces was a two-level \code{for (a) for (b)}
#' loop writing \code{c3_obs_only[a, (a-1) * n_obs + b]}, i.e. it kept ONLY the
#' \eqn{(i, i, k)} sub-slice and left the remaining \eqn{n_{obs}^2 - n_{obs}}
#' columns of every row at zero.  The lengths matched, so nothing recycled and
#' no test failed -- but for \code{n_obs >= 2} the model side was structurally
#' zero exactly where \code{sample_cumulants()$c3} is not, biasing every
#' order-3 cumulant likelihood / GMM fit.
#'
#' This returns the length-\eqn{n_{obs}^2} vector of SOURCE column indices, in
#' destination order (\eqn{k} fastest, then \eqn{j}), so that
#' \code{c3_full[obs_idx, .c3_obs_col_index(obs_idx, n_endo)]} is the
#' \code{n_obs x n_obs^2} sub-tensor in exactly the sample layout.
#'
#' @param obs_idx Integer positions of the observables in \code{dr$endo_names}.
#' @param n_endo  Number of endogenous variables (the source tensor dimension).
#' @return Integer vector of length \code{length(obs_idx)^2}.
#' @noRd
.c3_obs_col_index <- function(obs_idx, n_endo) {
  n_obs <- length(obs_idx)
  j <- rep(obs_idx, each  = n_obs)   # slowest
  k <- rep(obs_idx, times = n_obs)   # fastest
  as.integer((j - 1L) * n_endo + k)
}

#' Project a full endo-layout third cumulant onto the observables.
#'
#' @param c3_full n_endo x n_endo^2 matrix (\code{compute_third_cumulant()$c3_obs}).
#' @param obs_idx Integer positions of the observables in the endo ordering.
#' @param n_endo  Number of endogenous variables.
#' @return n_obs x n_obs^2 matrix in the \code{sample_cumulants()$c3} layout.
#' @noRd
.project_c3_obs <- function(c3_full, obs_idx, n_endo) {
  c3_full[obs_idx, .c3_obs_col_index(obs_idx, n_endo), drop = FALSE]
}


#' Column index map projecting an endo-space c4 tensor onto the observables
#'
#' \code{compute_fourth_cumulant()} returns \code{c4_obs} in the FULL endo
#' layout, \code{n_endo x n_endo^3} with column
#' \eqn{(j-1) n_{endo}^2 + (k-1) n_{endo} + l}.  The sample k-statistic
#' \code{sample_cumulants()$c4} is \code{n_obs x n_obs^3} with column
#' \eqn{(j-1) n_{obs}^2 + (k-1) n_{obs} + l}.  Taking only the observable ROWS
#' of the model side (what the code used to do) leaves an
#' \code{n_obs x n_endo^3} block, so \code{m_emp - m_model} silently RECYCLED
#' the shorter sample vector whenever \code{n_obs < n_endo} — the two sides
#' only lined up when every endogenous variable was observed.
#'
#' This returns the length-\eqn{n_{obs}^3} vector of SOURCE column indices, in
#' destination order (\eqn{l} fastest, then \eqn{k}, then \eqn{j}), so that
#' \code{c4_full[obs_idx, .c4_obs_col_index(obs_idx, n_endo)]} is the
#' \code{n_obs x n_obs^3} sub-tensor in exactly the sample layout.
#'
#' @param obs_idx Integer positions of the observables in \code{dr$endo_names}.
#' @param n_endo  Number of endogenous variables (the source tensor dimension).
#' @return Integer vector of length \code{length(obs_idx)^3}.
#' @noRd
.c4_obs_col_index <- function(obs_idx, n_endo) {
  n_obs <- length(obs_idx)
  j <- rep(obs_idx, each  = n_obs * n_obs)          # slowest
  k <- rep(rep(obs_idx, each = n_obs), times = n_obs)
  l <- rep(obs_idx, times = n_obs * n_obs)          # fastest
  as.integer((j - 1L) * n_endo * n_endo + (k - 1L) * n_endo + l)
}

#' Project a full endo-layout fourth cumulant onto the observables.
#'
#' @param c4_full n_endo x n_endo^3 matrix (\code{compute_fourth_cumulant()$c4_obs}).
#' @param obs_idx Integer positions of the observables in the endo ordering.
#' @param n_endo  Number of endogenous variables.
#' @return n_obs x n_obs^3 matrix in the \code{sample_cumulants()$c4} layout.
#' @noRd
.project_c4_obs <- function(c4_full, obs_idx, n_endo) {
  c4_full[obs_idx, .c4_obs_col_index(obs_idx, n_endo), drop = FALSE]
}


# ============================================================================
# Sample cumulant computation
# ============================================================================

#' Compute sample (K-statistics) cumulants from observed data
#'
#' Unbiased k-statistics for cumulants up to order 4, following the
#' classical definition (Fisher 1929).
#'
#' @param Y T × n data matrix
#' @param max_order Maximum cumulant order (2, 3, or 4; default 4)
#' @return List:
#'   \item{mean}{n-vector of sample mean}
#'   \item{var_cov}{n × n sample variance-covariance}
#'   \item{c3}{n × n^2 sample third cumulant (K_3)}
#'   \item{c4}{n × n^3 sample fourth cumulant (Fisher's k_4).  Corrected in
#'     E3-D: the previous normalisation was short by a factor \eqn{(T+1)}
#'     (invisible on Gaussian data, where \eqn{\kappa_4 = 0}).}
#'   \item{n_obs}{number of observations}
#' @export
sample_cumulants <- function(Y, max_order = 4L) {
  if (is.null(dim(Y))) Y <- matrix(Y, ncol = 1L)
  T_obs <- nrow(Y)
  n     <- ncol(Y)

  if (T_obs < 4L) stop("Need at least 4 observations for cumulant estimates.")

  # Helper: de-mean
  Yc <- scale(Y, center = TRUE, scale = FALSE)  # T × n

  # 1. Sample mean
  mu_hat <- colMeans(Y)
  names(mu_hat) <- colnames(Y)

  # 2. Sample variance (unbiased: divide by T-1)
  var_hat <- crossprod(Yc) / (T_obs - 1)  # n × n

  result <- list(
    mean    = mu_hat,
    var_cov = var_hat,
    n_obs   = T_obs
  )

  if (max_order >= 3L) {
    # 3. Third cumulant (k-statistic k_3)
    # k_3[i,j,k] = T/((T-1)(T-2)) * Σ_t Yc[t,i]·Yc[t,j]·Yc[t,k]
    c3 <- array(0, dim = c(n, n, n))
    factor3 <- T_obs / ((T_obs - 1) * (T_obs - 2))
    for (t in seq_len(T_obs)) {
      yt <- Yc[t, ]
      for (i in seq_len(n)) {
        for (j in seq_len(n)) {
          for (k in seq_len(n)) {
            c3[i, j, k] <- c3[i, j, k] + yt[i] * yt[j] * yt[k]
          }
        }
      }
    }
    c3 <- c3 * factor3

    # Flatten to n × n^2 (row = first index, col = (j,k) col-major)
    c3_flat <- matrix(0, n, n * n)
    for (i in seq_len(n)) {
      for (j in seq_len(n)) {
        for (k in seq_len(n)) {
          col_idx <- (j - 1L) * n + k
          c3_flat[i, col_idx] <- c3[i, j, k]
        }
      }
    }
    dimnames(c3_flat) <- list(colnames(Y), NULL)
    result$c3    <- c3_flat
    result$c3_arr <- c3
  }

  if (max_order >= 4L) {
    # 4. Fourth cumulant (k-statistic k_4).  Fisher's k-statistic is
    #
    #   k_4 = T^2 [ (T+1) m_4 - 3 (T-1) m_2^2 ] / ((T-1)(T-2)(T-3))
    #
    # with the RAW central moments m_r = T^{-1} sum_t yc_t^r.  Written in the
    # quantities this function already has -- M4 = T^{-1} sum yc_i yc_j yc_k
    # yc_l and the UNBIASED covariance var_hat = (T-1)^{-1} sum yc yc' (so
    # m_2 = ((T-1)/T) var_hat) -- that is
    #
    #   k_4 = a4 * M4 - b4 * P,
    #   a4 = T^2 (T+1) / D,  b4 = (T-1)^3 / D,  D = (T-1)(T-2)(T-3),
    #   P   = S_ij S_kl + S_ik S_jl + S_il S_jk   (the three pairings).
    #
    # Both a4 and b4 tend to 1, so k_4 -> M4 - P, the population definition.
    #
    # FIX (E3-D): the previous normalisation was
    #   (M4 - P (T-1)/(T+1)) * T^2/((T-1)(T-2)(T-3)),
    # which is the above DIVIDED BY (T+1) -- i.e. the sample fourth cumulant
    # came out roughly T times too small.  It was invisible on Gaussian data
    # (kappa_4 = 0 scales to 0) and the only consumer, the order-4 cumulant
    # moment block, was independently broken by the n_endo^3 layout bug, so
    # nothing ever compared it against a nonzero target.  Verified against
    # known cumulants: Exp(1) (kappa_4 = 6), mean over 4000 replications at
    # T = 40 -- old 0.151, new 6.404; chi^2_1 (kappa_4 = 48) at T = 2e5 --
    # old 0.000232, new 46.38.
    D_k4 <- (T_obs - 1) * (T_obs - 2) * (T_obs - 3)
    a4   <- T_obs^2 * (T_obs + 1) / D_k4
    b4   <- (T_obs - 1)^3 / D_k4

    # Compute the fourth product moment
    m4 <- array(0, dim = c(n, n, n, n))
    for (t in seq_len(T_obs)) {
      yt <- Yc[t, ]
      for (i in seq_len(n)) {
        for (j in seq_len(n)) {
          for (k in seq_len(n)) {
            for (l in seq_len(n)) {
              m4[i, j, k, l] <- m4[i, j, k, l] +
                yt[i] * yt[j] * yt[k] * yt[l]
            }
          }
        }
      }
    }
    m4 <- m4 / T_obs  # fourth moment (raw)

    # Subtract the variance pairings: kappa_4 = m_4 - 3 sigma^4 for a Gaussian
    c4 <- array(0, dim = c(n, n, n, n))
    for (i in seq_len(n)) {
      for (j in seq_len(n)) {
        for (k in seq_len(n)) {
          for (l in seq_len(n)) {
            c4[i, j, k, l] <- a4 * m4[i, j, k, l] -
              b4 * (var_hat[i, j] * var_hat[k, l] +
                    var_hat[i, k] * var_hat[j, l] +
                    var_hat[i, l] * var_hat[j, k])
          }
        }
      }
    }

    # Flatten to n × n^3 (row = first index, col = (j,k,l) col-major)
    c4_flat <- matrix(0, n, n * n * n)
    for (i in seq_len(n)) {
      for (j in seq_len(n)) {
        for (k in seq_len(n)) {
          for (l in seq_len(n)) {
            col_idx <- (j - 1L) * n * n + (k - 1L) * n + l
            c4_flat[i, col_idx] <- c4[i, j, k, l]
          }
        }
      }
    }
    dimnames(c4_flat) <- list(colnames(Y), NULL)
    result$c4    <- c4_flat
    result$c4_arr <- c4
  }

  result
}


# ============================================================================
# Cumulant-based log-likelihood
# ============================================================================

#' Subset a data matrix to the observables, in obs_vars order
#' @noRd
.cumulant_subset_obs <- function(data, obs_vars) {
  if (is.data.frame(data)) data <- as.matrix(data)
  cn <- colnames(data)
  if (!is.null(cn) && all(obs_vars %in% cn)) return(data[, obs_vars, drop = FALSE])
  if (ncol(data) != length(obs_vars))
    stop(".cumulant_subset_obs: data has ", ncol(data), " columns but obs_vars has ",
         length(obs_vars), " entries and the columns are not named by obs_vars.",
         call. = FALSE)
  data
}


#' Cumulant-based log-likelihood
#'
#' Computes log p(Y|θ) by matching empirical and model-implied cumulants
#' of the observables (Mutschler 2015, Section 3). The cumulant vector
#' is asymptotically normal, giving a quadratic-form log-likelihood:
#'
#'   log L(θ|Y) = -½ · (m̂ - m(θ))' · W · (m̂ - m(θ))
#'
#' where m̂ is the vector of sample cumulants, m(θ) is the model-implied
#' cumulants, and W is a weight matrix (identity or precision-weighted).
#'
#' @param data T × n_obs data matrix with column names matching obs_vars
#' @param dr Decision rules object (order ≥ 1)
#' @param model dynhr_mod
#' @param params Named numeric parameter vector
#' @param obs_vars Character vector of observable variable names
#' @param orders Integer vector: which cumulant orders to match
#'   (default 1:4, i.e. mean, variance, skewness, kurtosis)
#' @param weight_method How to weight cumulant discrepancies:
#'   "identity" — equal weight (default), in the data's units: not unit-free,
#'     the order-k block scales as sigma^(2k) (see make_log_posterior_cumulant)
#'   "precision" — inverse of estimated asymptotic variance (stub; use
#'     \code{weight_matrix} instead)
#' @param weight_matrix Optional p × p numeric matrix.  When non-NULL, the
#'   GMM objective \code{-0.5 * T * t(delta) W delta} is used directly,
#'   overriding \code{weight_method}.  Build \code{W} via
#'   \code{estimate_gmm_weight_matrix()}.
#' @param me_variance Measurement error variance added to model variance
#' @return Log-likelihood value (scalar, -Inf on failure)
#' @noRd
.cumulant_loglik <- function(data, dr, model, params, obs_vars,
                              orders = 1:4, weight_method = "identity",
                              weight_matrix = NULL,
                              me_variance = 0) {
  n_obs <- length(obs_vars)
  T_obs <- nrow(data)

  # ---- 1. Compute sample cumulants ----
  max_order <- max(orders)
  ## Orders 3-4 are consumed in raw column order, so the data must be
  ## subset to obs_vars IN obs_vars ORDER (a permuted or wider data matrix
  ## previously compared mismatched c3/c4 blocks while orders 1-2, indexed
  ## by name, were unaffected).
  data <- .cumulant_subset_obs(data, obs_vars)
  sc <- sample_cumulants(data, max_order = max_order)

  # ---- 2. Compute model-implied cumulants ----
  # First-order variance (always needed for moments)
  moments <- compute_moments(dr, model, params = params)
  Sigma_y_model <- moments$var_cov[obs_vars, obs_vars, drop = FALSE]
  mean_model    <- dr$ys[obs_vars]

  # Account for second-order mean correction
  if (!is.null(dr$ghss)) {
    mean_model <- mean_model + 0.5 * dr$ghss[obs_vars]
  }

  # Add measurement error to model variance
  if (any(me_variance > 0)) {
    diag(Sigma_y_model) <- diag(Sigma_y_model) + me_variance
  }

  # Third and fourth model cumulants
  c3_model <- NULL
  c4_model <- NULL

  dr_order <- .dr_perturbation_order(dr)
  skewed <- !is.null(.cumulant_shock_skew(
    model, dr$exo_names, params, .resolve_sigma_e(dr, model, params)))
  if (skewed)
    .check_skew_moments(dr_order, orders, what = "cumulant likelihood")
  ## skewed shocks give a linear solution a third cumulant of its own
  c3_on <- dr_order >= 2L || (skewed && 3L %in% orders)
  if (any(orders >= 3L) && !c3_on) {
    .dynhr_warn(paste0(
        "Cumulant orders 3-4 were requested but the decision rule is ",
        "first-order (no ghxx/ghss): only orders 1-2 contribute to the ",
        "cumulant log-likelihood. Re-solve with ",
        "solve_perturbation(order = 2) to activate the skewness/kurtosis ",
        "terms."),
    once = TRUE, key = "cumulant_orders34_needs_order2")
  }
  if (any(orders >= 3L) && c3_on) {
    c3_result <- compute_third_cumulant(dr, model, params)
    obs_idx <- match(obs_vars, dr$endo_names)
    ## Project onto the observables in BOTH the row and the (j,k) column index,
    ## giving n_obs x n_obs^2 -- the layout sample_cumulants()$c3 uses.  The
    ## previous two-level `for (a) for (b)` loop wrote only column
    ## (a-1)*n_obs + b of row a, i.e. it kept the (i,i,k) slice and left the
    ## other n_obs^2 - n_obs columns per row at zero while the sample side
    ## fills them (see .project_c3_obs).
    c3_model <- .project_c3_obs(c3_result$c3_obs, obs_idx,
                                length(dr$endo_names))
  }

  if (any(orders >= 4L) && dr_order >= 2L) {
    c4_result <- compute_fourth_cumulant(dr, model, params)
    obs_idx <- match(obs_vars, dr$endo_names)
    ## Project onto the observables in BOTH the row and the (j,k,l) column
    ## index, giving n_obs x n_obs^3 -- the layout sample_cumulants()$c4 uses.
    ## A row-only subset left n_obs x n_endo^3 and made `m_emp - m_model`
    ## recycle whenever n_obs < n_endo (see .project_c4_obs).
    c4_model <- .project_c4_obs(c4_result$c4_obs, obs_idx,
                                length(dr$endo_names))
  }

  # ---- 3. Build the moment vector ----
  # m = [mean; vec(var); vec(c3); vec(c4)]
  m_model <- numeric(0)
  m_emp   <- numeric(0)

  if (1L %in% orders) {
    m_model <- c(m_model, mean_model)
    m_emp   <- c(m_emp, sc$mean[obs_vars])
  }

  if (2L %in% orders) {
    m_model <- c(m_model, as.numeric(Sigma_y_model))
    m_emp   <- c(m_emp, as.numeric(sc$var_cov[obs_vars, obs_vars, drop = FALSE]))
  }

  if (3L %in% orders && !is.null(c3_model)) {
    m_model <- c(m_model, as.numeric(c3_model))
    sc_c3 <- sc$c3
    if (!is.null(sc_c3)) {
      # Subset to observables
      sc_c3_obs <- matrix(0, n_obs, n_obs * n_obs)
      # c3 is already in obs_vars order if colnames match
      sc_c3_obs <- sc_c3
      m_emp <- c(m_emp, as.numeric(sc_c3_obs))
    }
  }

  if (4L %in% orders && !is.null(c4_model)) {
    m_model <- c(m_model, as.numeric(c4_model))
    sc_c4 <- sc$c4
    if (!is.null(sc_c4)) {
      m_emp <- c(m_emp, as.numeric(sc_c4))
    }
  }

  # ---- 4. Check finite values ----
  if (any(!is.finite(m_model))) return(-Inf)

  # ---- 5. Compute log-likelihood ----
  delta <- m_emp - m_model

  if (!is.null(weight_matrix)) {
    # GMM weighted objective: -T/2 * delta' W delta
    # With W = diag(p)/p this equals the identity path EXACTLY (Oracle 1).
    loglik <- -0.5 * T_obs * as.numeric(t(delta) %*% weight_matrix %*% delta)
  } else if (weight_method == "identity") {
    # Equal weight on all moments: -T/(2p) * sum(delta^2)
    loglik <- -0.5 * sum(delta^2) / length(delta) * T_obs
  } else if (weight_method == "precision") {
    # Precision weighting not yet implemented without a pre-estimated W.
    # Build W via estimate_gmm_weight_matrix() and pass as weight_matrix.
    stop("weight_method = \"precision\" requires a pre-estimated weight matrix. ",
         "Call estimate_gmm_weight_matrix() to build W and pass it as ",
         "weight_matrix to .cumulant_loglik() or make_log_posterior_cumulant().")
  } else {
    loglik <- -0.5 * sum(delta^2) / length(delta) * T_obs
  }

  loglik
}


# ============================================================================
# log-posterior factory (cumulant version)
# ============================================================================

#' Create a cached log-posterior evaluator using cumulant-based likelihood
#'
#' Mirrors \code{make_log_posterior()} but uses the cumulant-matching
#' likelihood instead of the Gaussian Kalman filter. Works with any
#' perturbation order >= 1; higher orders provide more cumulant content.
#'
#' At order 1 (Gaussian), the cumulant likelihood matches only the mean
#' and variance (identical to Gaussian MLE). At order >= 2, the model
#' generates non-zero third and fourth cumulants which are matched
#' against the data.
#'
#' @param model       dynhr_mod from \code{\link{parse_mod}}
#' @param data        Observation matrix (T × n_obs), columns = obs_vars
#' @param prior_spec  Prior spec data.frame from \code{\link{prior_spec}}
#' @param obs_vars    Character vector of observed variable names
#' @param compiled    dynhr_compiled from \code{\link{compile_model}}
#' @param me_variance Measurement error variance (default 0)
#' @param cumulant_orders Integer vector: which cumulant orders to match
#'   (default 1:4, i.e. mean, variance, skewness, kurtosis)
#' @param cumulant_weight Weight method: "identity" or "precision".
#'   "identity" is the criterion \code{-T/(2p) * sum(delta^2)} in the units
#'   of the data: it is a GMM criterion, not a likelihood, and it is not
#'   unit-free.  The order-k moments carry units \eqn{\sigma^k}, so the
#'   order-k block scales as \eqn{\sigma^{2k}}; with orders 3-4 and data whose
#'   standard deviation is a few units, the fourth-cumulant block dominates
#'   (on a linear model, where the model fourth cumulant is exactly 0, it is
#'   the squared sample k-statistic, of order \eqn{T \sigma^8 / p}).  For a
#'   value comparable across orders, models or units (log evidence, model
#'   tempering), pass \code{weight_matrix} from
#'   \code{estimate_gmm_weight_matrix(..., method = "analytic")}, under which
#'   each block contributes about -0.5 times a chi-squared variate with as
#'   many degrees of freedom as the block has distinct moments.
#' @param weight_matrix Optional p × p numeric matrix pre-computed by
#'   \code{\link{estimate_gmm_weight_matrix}}.  When non-\code{NULL},
#'   the GMM objective \code{-T/2 * t(delta) W delta} is used at every
#'   evaluation, overriding \code{cumulant_weight}.  \code{NULL} (default)
#'   falls back to \code{cumulant_weight}.
#' @param system_priors  Optional \code{system_prior_spec} object (from
#'   \code{\link{system_prior_spec}}) providing system-prior log-density
#'   contributions evaluated at each draw.  \code{NULL} disables system priors.
#' @param ...         Additional arguments forwarded to the perturbation
#'   solve.  \code{order} selects the perturbation order (1 or 2); when
#'   omitted it defaults to 2 if \code{cumulant_orders} requests an
#'   order-3/4 cumulant (so the skewness/kurtosis terms actually activate)
#'   and 1 otherwise.  \code{h} sets the order-2 finite-difference step.
#' @param power Power-posterior (generalised-Bayes) tempering exponent
#'   \eqn{\zeta}: the returned \code{$logpost} is
#'   \eqn{\log p(\theta) + \zeta \cdot \log L(\theta)} and \code{$loglik}
#'   always carries the RAW (untempered) likelihood. \code{NULL} (default)
#'   resolves the \code{power_posterior} package option ONCE, at factory time,
#'   so the exponent is a fixed property of the returned closure.
#' @return A function \code{function(theta)} returning a named list
#'   \code{list(logpost, loglik, logprior)}
#' @export
make_log_posterior_cumulant <- function(model, data, prior_spec, obs_vars,
                                         compiled,
                                         me_variance = 0,
                                         cumulant_orders = 1:4,
                                         cumulant_weight = "identity",
                                         weight_matrix = NULL,
                                         system_priors = NULL,
                                         power = NULL,
                                         ...) {
  ## Resolve zeta ONCE here. It used to be re-read from the option store on
  ## EVERY evaluation, so a mid-run dynhr_set_options() silently changed the
  ## target distribution and a mirai daemon (own `.dynhr_opts`) used a
  ## different exponent than the host (see .resolve_power_posterior).
  power <- .resolve_power_posterior(power, "make_log_posterior_cumulant")
  ## data/prior_spec/obs_vars/me_variance/cumulant_* are only referenced inside
  ## the returned closure, so without forcing they remain unevaluated promises
  ## pointing at the caller's frame. A mirai daemon that ships this closure
  ## before it has been called once would fail to resolve them.
  force(data); force(prior_spec); force(obs_vars); force(me_variance)
  ## Validated here, at argument time (review 2026-11-11 F8: a vector died
  ## per draw with "the condition has length > 1").  The cumulant likelihood
  ## implements H = me_variance * I only -- the rule make_log_posterior(
  ## likelihood = "cumulant") and validate_spec() already enforce --
  ## so a genuine per-observable vector is refused with a classed error.
  me_variance <- .kf_me_variance(me_variance, obs_vars,
                                 "make_log_posterior_cumulant",
                                 allow_vector = FALSE)
  force(cumulant_orders); force(cumulant_weight); force(weight_matrix)
  force(system_priors)

  if (is.null(compiled$lead_lag_incidence) &&
      !is.null(compiled$model$lead_lag_incidence))
    compiled$lead_lag_incidence <- compiled$model$lead_lag_incidence

  # Capture extra args for solve_perturbation (order, h, etc.)
  solver_args <- list(...)

  ## Resolve the perturbation order the closure will solve at. The cumulant
  ## skewness/kurtosis terms (orders 3-4) are functions of ghxx/ghss, which
  ## only the order-2 (or higher) decision rule provides; the bare
  ## .solve_from_system() core is strictly first-order. Honour an explicit
  ## order = passed through `...`; otherwise default to 2 whenever
  ## cumulant_orders requests an order-3/4 cumulant, so the default
  ## cumulant_orders = 1:4 actually activates the documented terms.
  solve_order <- solver_args$order
  if (is.null(solve_order))
    solve_order <- if (any(cumulant_orders >= 3L)) 2L else 1L
  solve_order <- as.integer(solve_order)
  if (!solve_order %in% c(1L, 2L))
    stop("make_log_posterior_cumulant() supports order 1 or 2 (got ",
         solve_order, "); cumulants above the fourth are not implemented.")
  solver_h <- solver_args$h %||% 1e-4

  ## Skewed shocks, declared or estimated: refuse the unsupported moments at
  ## construction rather than at the first draw with a non-zero skewness.
  exo <- model$varexo_names
  if (any(.get_shock_skewness(model, exo, model$param_values) != 0) ||
      any(vapply(prior_spec$name, function(nm) !is.null(.skew_shock(nm)),
                 logical(1))))
    .check_skew_moments(solve_order, cumulant_orders,
                        what = "make_log_posterior_cumulant")

  ## Adapter over the shared closure builder (R/posterior-closure.R). Specific
  ## to this branch: the steady state is solved COLD on every draw (no
  ## ss_warm), the stationarity guard always re-runs eigen() on the
  ## first-order state block, and the optional order-2 lift happens in the
  ## solve hook so the cumulant terms and the system prior both see the LIFTED
  ## decision rule.
  lp <- .make_posterior_closure(
    model, data, prior_spec, obs_vars, compiled,
    solve_fn = function(model, compiled, sys_cache, ss, params, theta) {
      s1 <- .posterior_solve1(model, compiled, sys_cache, ss, params, "eigen")
      if (is.null(s1)) return(NULL)
      dr <- s1$dr
      ## Higher-order solve: lift the first-order rule to order 2 so that
      ## ghxx/ghss are available for the cumulant orders 3-4. Stationarity is
      ## already checked on the first-order block; the order-2 solve only adds
      ## the quadratic terms. A failed quadratic solve falls back to the
      ## first-order rule, which trips the order-detection warning downstream.
      if (solve_order >= 2L) {
        Sigma_e <- .get_shock_cov(model, model$varexo_names, params)
        dr2 <- tryCatch(
          solve_perturbation_order2(model, compiled, ss, params,
                                    dr1 = dr, Sigma_e = Sigma_e,
                                    h = solver_h, verbose = FALSE),
          error = function(e) .dynhr_reraise_bug(e, NULL))
        if (!is.null(dr2)) dr <- dr2
      }
      list(sys = s1$sys, dr = dr)
    },
    loglik_fn = function(sol, params, ss, theta, me_floor_check, ...) {
      # Compute cumulant-based log-likelihood
      loglik <- .cumulant_loglik(data, sol$dr, model, params, obs_vars,
                                 orders = cumulant_orders,
                                 weight_method = cumulant_weight,
                                 weight_matrix = weight_matrix,
                                 me_variance = me_variance)
      if (!is.finite(loglik)) return(NULL)
      list(loglik = loglik)
    },
    power             = power,
    warm_start        = FALSE,
    needs_me_floor    = FALSE,
    system_prior      = system_priors,
    system_prior_mode = "lp")
  ## what a gradient of this closure must be built with (.grad_args_of())
  attr(lp, "grad_args") <- list(cumulant_orders = cumulant_orders,
                                cumulant_weight = cumulant_weight,
                                weight_matrix   = weight_matrix,
                                order           = solver_args$order)
  lp
}


# ============================================================================
# Analytic long-run covariance (Omega) for orders 1-2
# ============================================================================

#' Build the commutation matrix K_{n,n}
#'
#' K_{n,n} is the n^2 x n^2 permutation matrix such that
#' K_{n,n} vec(A) = vec(A').
#'
#' @param n Integer dimension
#' @return n^2 × n^2 sparse-in-spirit permutation matrix
#' @noRd
.commutation_matrix <- function(n) {
  n2 <- n * n
  K  <- matrix(0, n2, n2)
  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      # vec(A) element (i,j) is at row (j-1)*n + i
      # vec(A') element (j,i) is at row (i-1)*n + j
      row_src <- (j - 1L) * n + i   # position of (i,j) in vec(A)
      row_dst <- (i - 1L) * n + j   # position of (j,i) in vec(A') = K vec(A)
      K[row_dst, row_src] <- 1
    }
  }
  K
}


## Ridge-regularise a GMM long-run covariance PER MOMENT:
##   Omega_reg = Omega + ridge * diag(diag(Omega)),
## i.e. a ridge on the CORRELATION form. The moments stack orders 1-4 whose
## scales are sigma^1 ... sigma^4, so Omega's diagonal spans sigma^2 ...
## sigma^8; the former ridge * max(diag(Omega)) * I was set by the
## highest-order block and swamped the low-order ones (and vice versa at the
## other end of the scale): with every shock std and the data x 1e-4 the
## Newey-West orders-1:2 cumulant loglik moved by 2.6 against its own value
## at scale 1. The per-moment ridge is invariant to any rescaling of the
## moments. A moment with a non-positive diagonal (degenerate) gets
## ridge * max(diag) as before. The condition number is that of the
## correlation form -- the one that governs the Cholesky inverse and does
## not report the moments' unit spread as ill-conditioning.
.gmm_ridge <- function(Omega, ridge) {
  dg <- diag(Omega)
  dmax <- max(dg)
  if (!is.finite(dmax) || dmax <= 0) dmax <- 1
  dr <- ifelse(is.finite(dg) & dg > 0, dg, dmax)
  Omega_reg <- Omega + ridge * diag(dr, nrow = length(dr))
  sd <- sqrt(dr)
  Cr <- Omega_reg / outer(sd, sd)
  cond_num <- if (!all(is.finite(Cr))) Inf else {
    ev <- eigen(Cr, only.values = TRUE, symmetric = TRUE)$values
    max(ev) / min(ev)
  }
  list(Omega_reg = Omega_reg, cond_num = cond_num)
}


## Gaussian long-run covariance of the order-k sample k-statistic (k >= 2) in
## the sample_cumulants() layout (C1, 2026-09-29).
##
## Under Gaussianity the influence function of the order-k k-statistic
## (mean and lower cumulants estimated) is the order-k Wick / Hermite product
## :y_i1 ... y_ik:, and Isserlis' theorem gives, at lag h,
##   Cov(:y_t,i1 ... y_t,ik:, :y_{t-h},a1 ... y_{t-h},ak:)
##     = sum over the k! permutations pi of prod_r Gamma(h)[i_r, a_pi(r)],
## Gamma(h) = Cov(y_t, y_{t-h}) (Gamma(-h) = Gamma(h)'). The long-run
## covariance is the sum over h in Z. Writing A(h)[u, v] = prod_r
## Gamma(h)[i_r(u), a_r(v)] (the k-fold Kronecker power, in the moment layout),
## each permutation is a fixed column permutation of A(h), so the lag sum is
## taken on A and the k! column permutations are applied once:
##   Omega_k = sum_pi (A(0) + sum_{h >= 1} [A(h) + A(h)'])[, pos_pi].
## For k = 2 this is the (I + K)(Gamma kron Gamma) block of Omega_22. Scalar
## check: Var(sqrt(T) k4) -> 24 sigma^8 sum_h rho(h)^4.
##
## The layouts: sample_cumulants()$c3 is n x n^2 with column (j-1) n + k,
## vectorised column-major, so its position is i + n (k-1) + n^2 (j-1)
## (i fastest); $c4 likewise, position i + n (l-1) + n^2 (k-1) + n^3 (j-1).
## The kernel is symmetric under relabelling the tuple slots (the same
## relabelling on both sides), so only the multiset each position carries
## matters; expand.grid() enumerates positions in exactly this order.
##
## Duplicated positions (the same multiset in several slots) make Omega_k
## singular; the moment vector carries the duplicates identically on both
## sides, so the discrepancy lies in Omega's range and the (per-moment ridged)
## inverse gives the pseudo-inverse quadratic form up to O(ridge).
.gaussian_kstat_lrv <- function(G, Sigma_full, obs_idx, k,
                                 max_lags = 2000L, tol = 1e-12) {
  n <- length(obs_idx)
  p <- n^k
  idx <- as.matrix(expand.grid(rep(list(seq_len(n)), k)))   # p x k tuples
  dimnames(idx) <- NULL
  kron_pow <- function(Gm) {
    A <- Gm[idx[, 1L], idx[, 1L], drop = FALSE]
    for (r in 2:k) A <- A * Gm[idx[, r], idx[, r], drop = FALSE]
    A
  }
  A_sum <- kron_pow(Sigma_full[obs_idx, obs_idx, drop = FALSE])
  Gam <- Sigma_full
  for (h in seq_len(max_lags)) {
    Gam     <- G %*% Gam
    A_h     <- kron_pow(Gam[obs_idx, obs_idx, drop = FALSE])
    contrib <- A_h + t(A_h)
    if (max(abs(contrib)) < tol * max(abs(A_sum))) break
    A_sum <- A_sum + contrib
  }
  ## Column permutations: position of the tuple (a_pi(1), ..., a_pi(k)).
  perms <- .all_perms(k)
  wts   <- n^(seq_len(k) - 1L)
  Omega <- matrix(0, p, p)
  for (s in seq_len(nrow(perms))) {
    pos <- as.integer(1L + (idx[, perms[s, ], drop = FALSE] - 1L) %*% wts)
    Omega <- Omega + A_sum[, pos, drop = FALSE]
  }
  (Omega + t(Omega)) * 0.5
}

## All permutations of 1:k, one per row (k! x k).
.all_perms <- function(k) {
  if (k <= 1L) return(matrix(1L, 1L, 1L))
  sub <- .all_perms(k - 1L)
  do.call(rbind, lapply(seq_len(k), function(f)
    cbind(f, matrix(setdiff(seq_len(k), f)[sub], nrow(sub)))))
}


#' Analytic long-run covariance Omega for GMM orders 1-4
#'
#' For a stationary Gaussian linear state-space with observable covariance
#' \eqn{\Sigma_y} and lag-\eqn{h} autocovariance \eqn{\Gamma(h)}:
#'
#' \describe{
#'   \item{Omega_11}{T * Sigma_y  — asymptotic variance of the sample mean}
#'   \item{Omega_22}{T * long-run covariance of vec(sample_cov)}
#'   \item{Omega_33, Omega_44}{long-run covariance of the sample third /
#'     fourth k-statistics under Gaussianity (Wick products; see
#'     .gaussian_kstat_lrv). Included only for a decision rule of order >= 2,
#'     as in .cumulant_loglik.}
#'   \item{Omega_jk, j != k}{0  — Wick products of different orders are
#'     uncorrelated under Gaussianity}
#' }
#'
#' Orders 3-4: the blocks are EXACT for a Gaussian observable process (a linear
#' model, or an order-2 rule whose second-order terms vanish). For a genuinely
#' non-Gaussian order-2 rule they are the Gaussian-null covariance: the terms
#' of the true long-run covariance that involve cumulants of order >= 3 (up
#' to order 8) are omitted, so W remains a valid, unit-free, positive-definite
#' GMM weight but is no longer the efficient one.
#'
#' The moment vector for order 2 uses vec(Sigma_y) (full n_obs^2 elements, not
#' vech), matching .build_moment_vector / .cumulant_loglik exactly.  The
#' long-run covariance of vec(yc_t yc_t') is therefore an n_obs^2 x n_obs^2
#' matrix assembled from the Isserlis-theorem lag contributions:
#'
#'   A(h) = Gamma(h) kron Gamma(h) + K_{n,n} (Gamma(h) kron Gamma(-h))
#'        = Gamma(h) kron Gamma(h) + K_{n,n} (Gamma(h) kron Gamma(h)')
#'
#' Omega_22 = sum_{h=-inf}^{inf} A(h)
#'          = A(0) + sum_{h>=1} [A(h) + A(-h)]
#'
#' A(-h) = Gamma(-h) kron Gamma(-h) + K (Gamma(-h) kron Gamma(h))
#'       = Gamma(h)' kron Gamma(h)' + K (Gamma(h)' kron Gamma(h))
#'
#' For h=0 (Sigma_y symmetric):
#'   A(0) = Sigma_y kron Sigma_y + K (Sigma_y kron Sigma_y)
#'        = (I + K)(Sigma_y kron Sigma_y)
#'
#' The lag sum is truncated when the Frobenius norm of A(h) falls below tol.
#'
#' @section Autocovariance recursion (corrected):
#' \eqn{\Gamma(h)} is built with the ENDO-space recursion
#' \eqn{\Gamma(h) = G\,\Gamma(h-1)}, \eqn{\Gamma(0) = \Sigma_y^{full}}, where
#' \eqn{G = ghx\,S} is \code{.mom_endo_transition(dr)} — the same operator
#' \code{compute_moments()$autocorr} and \code{.mom_model_autocov()} use, so
#' the weight matrix and \code{method_of_moments()} agree by construction.
#' The observable block is taken AFTER the recursion.
#'
#' This replaces the earlier closed form \eqn{\Gamma(h) = Z\,hx^h\,\Sigma_s Z'},
#' which is only valid when the observables carry NO contemporaneous shock
#' loading (\code{ghu[obs, ] == 0}): with \eqn{y_t = ghx\,s_{t-1} + ghu\,e_t},
#' \eqn{\mathrm{Cov}(y_t, y_{t-h})} also picks up
#' \eqn{ghx\,\mathrm{Cov}(s_{t-1}, e_{t-h})\,ghu'}, a channel the \eqn{Z hx^h}
#' form drops.  Only the state rows of \eqn{y} satisfy the dropped-channel
#' condition, so on any model with a contemporaneously-loaded observable the
#' old Omega was wrong at every lag \eqn{h \ge 1}.
#'
#' @param dr        Decision rule (order >= 1)
#' @param model     dynhr_mod
#' @param params    Named parameter vector
#' @param obs_vars  Character vector of observable names
#' @param orders    Integer vector (subset of 1:4)
#' @param ridge     Ridge fraction for regularization
#' @param max_lags  Maximum lags to sum (default 2000; truncated earlier if tol met)
#' @param tol       Frobenius-norm tolerance for lag truncation (default 1e-12)
#' @return p x p weight matrix W = Omega_reg^{-1}, with attributes
#' @noRd
.analytic_gmm_weight_matrix <- function(dr, model, params, obs_vars,
                                        orders, ridge,
                                        max_lags = 2000L,
                                        tol = 1e-12) {
  n_obs <- length(obs_vars)
  obs_idx <- match(obs_vars, dr$endo_names)
  if (any(is.na(obs_idx)))
    stop(".analytic_gmm_weight_matrix: obs_vars not all found in dr$endo_names")
  if (any(orders >= 2L) &&
      !is.null(.cumulant_shock_skew(model, dr$exo_names, params,
                                    .resolve_sigma_e(dr, model, params))))
    .dynhr_abort("estimate_gmm_weight_matrix(method = \"analytic\") assumes ",
                 "Gaussian shocks and the model has skewed shocks: the ",
                 "moments of order 2 and above have a different sampling ",
                 "covariance. Use method = \"newey_west\".",
                 class = "dynhr_error_skew_moments")

  # ---- Model-implied observable covariance ----
  moments <- compute_moments(dr, model, params = params)
  Sigma_y <- moments$var_cov[obs_vars, obs_vars, drop = FALSE]   # n_obs x n_obs

  if (!all(is.finite(Sigma_y)))
    stop(".analytic_gmm_weight_matrix: Sigma_y contains non-finite values ",
         "(unit root or non-stationary model?)")

  # ---- Endo-space autocovariance recursion (shared with method_of_moments) --
  # Gamma(h) = G Gamma(h-1), Gamma(0) = Sigma_y_full, G = ghx S.
  # G is .mom_endo_transition(dr) -- ONE definition of the transition operator
  # for compute_moments()$autocorr, .mom_model_autocov() and this weight
  # matrix.  See @section above for why `Z hx^h Sigma_state Z'` is wrong.
  G           <- .mom_endo_transition(dr)              # n_endo x n_endo
  Sigma_full  <- moments$var_cov                       # n_endo x n_endo

  # ---- Determine total moment dimension p ----
  ## Orders 3-4 enter the moment vector only when the decision rule is at
  ## least second order -- the same condition under which .cumulant_loglik()
  ## and .build_moment_vector() (the Newey-West path) include them -- so W
  ## always matches the delta it will weight.
  hi_ok <- .dr_perturbation_order(dr) >= 2L
  p_11 <- if (1L %in% orders) n_obs      else 0L
  p_22 <- if (2L %in% orders) n_obs * n_obs else 0L
  p_33 <- if (3L %in% orders && hi_ok) n_obs^3 else 0L
  p_44 <- if (4L %in% orders && hi_ok) n_obs^4 else 0L
  p    <- p_11 + p_22 + p_33 + p_44

  # ---- Build block-diagonal Omega ----
  Omega <- matrix(0, p, p)

  # -- Block (1,1): Omega_11 = Sigma_y  [not multiplied by T here; T enters
  #    in estimate_gmm_weight_matrix when it inverts to get W] --
  # Convention: the Newey-West Omega is NOT multiplied by T; it equals the
  # large-T limit of T * Var(sqrt(T) sample_moment).  The cumulant loglik
  # uses -T/2 * delta' W delta, so W = Omega^{-1} is correct.
  # The per-observation score for order-1 is y_t, with long-run variance
  # = Omega_11 = sum_{h=-inf}^{inf} Cov(y_t, y_{t-h}) = sum_{h} Gamma(h).
  # For a stationary Gaussian: sum_{h>=0} Gamma(h) = (I - hx)^{-1} Q (I-hx)^{-T}
  # ... but we compute it as sum of lag-h autocovariances.
  #
  # Actually: Omega_11 = sum_{h=-inf}^{inf} Gamma(h) where Gamma(h) = Cov(y_t, y_{t-h}).
  # For h=0: Gamma(0) = Sigma_y.
  # For h>=1: Gamma(h) = (G^h Sigma_y_full)[obs, obs].
  # For h<=-1: Gamma(h) = Gamma(-h)'.
  # Sum: Omega_11 = Sigma_y + sum_{h=1}^{inf} [Gamma(h) + Gamma(h)'].

  if (p_11 > 0L) {
    Omega_11 <- Sigma_y   # h=0 contribution

    ## Lag truncation RELATIVE to the block: an absolute 1e-12 stopped
    ## at h = 1 whenever the observables' variances were below ~1e-12 (every
    ## shock std x 1e-4 put Omega_22 ~ 1e-16 under it -- a lag-0-only
    ## long-run variance, 3 units of cumulant loglik off), and summed all
    ## 2000 lags at large scale.
    Gam <- Sigma_full     # Gamma(0) in endo space
    for (h in seq_len(max_lags)) {
      Gam     <- G %*% Gam
      Gamma_h <- Gam[obs_idx, obs_idx, drop = FALSE]
      contrib <- Gamma_h + t(Gamma_h)
      if (max(abs(contrib)) < tol * max(abs(Omega_11))) break
      Omega_11 <- Omega_11 + contrib
    }
    Omega[1L:p_11, 1L:p_11] <- Omega_11
  }

  # -- Block (2,2): Omega_22 = long-run covariance of vec(yc_t yc_t') --
  # Isserlis theorem for Gaussian:
  #   A(h)_{(ij),(kl)} = Gamma(h)[i,k]*Gamma(h)[j,l] + Gamma(h)[i,l]*Gamma(-h)[j,k]
  #                    = Gamma(h)[i,k]*Gamma(h)[j,l] + Gamma(h)[i,l]*Gamma(h)[k,j]
  # (using Gamma(-h) = Gamma(h)')
  # In matrix form: A(h) = Gamma(h) kron Gamma(h) + K (Gamma(h) kron Gamma(h)')
  # where K = K_{n_obs, n_obs} is the commutation matrix.
  #
  # For h=0: A(0) = (I+K)(Sigma_y kron Sigma_y).
  # For h>=1: A(h) + A(-h) =
  #   [Gamma_h kron Gamma_h + K(Gamma_h kron Gamma_h')] +
  #   [Gamma_h' kron Gamma_h' + K(Gamma_h' kron Gamma_h)]
  # Omega_22 = A(0) + sum_{h>=1} [A(h) + A(-h)]

  if (p_22 > 0L) {
    row0 <- p_11 + 1L
    row1 <- p_11 + p_22

    K_nn <- .commutation_matrix(n_obs)   # n_obs^2 x n_obs^2

    # h=0 contribution
    Syky <- kronecker(Sigma_y, Sigma_y)   # n_obs^2 x n_obs^2
    Omega_22 <- Syky + K_nn %*% Syky     # (I + K)(Sigma_y kron Sigma_y)

    # Lag contributions (same endo-space recursion as Omega_11)
    Gam <- Sigma_full
    for (h in seq_len(max_lags)) {
      Gam     <- G %*% Gam
      Gamma_h <- Gam[obs_idx, obs_idx, drop = FALSE]
      Gamma_ht <- t(Gamma_h)   # Gamma(-h)

      # A(h): Gamma_h kron Gamma_h + K (Gamma_h kron Gamma_h')
      GkG    <- kronecker(Gamma_h, Gamma_h)
      GkGt   <- kronecker(Gamma_h, Gamma_ht)
      Ah     <- GkG + K_nn %*% GkGt

      # A(-h): Gamma_ht kron Gamma_ht + K (Gamma_ht kron Gamma_h)
      GtkGt  <- kronecker(Gamma_ht, Gamma_ht)
      GtkG   <- kronecker(Gamma_ht, Gamma_h)
      Amh    <- GtkGt + K_nn %*% GtkG

      contrib <- Ah + Amh
      if (max(abs(contrib)) < tol * max(abs(Omega_22))) break
      Omega_22 <- Omega_22 + contrib
    }

    # Symmetrize (numerical drift)
    Omega_22 <- (Omega_22 + t(Omega_22)) * 0.5
    Omega[row0:row1, row0:row1] <- Omega_22
  }

  # -- Blocks (3,3) and (4,4): Gaussian (Wick) long-run covariance of the
  #    sample third / fourth k-statistics (see .gaussian_kstat_lrv) --
  off <- p_11 + p_22
  if (p_33 > 0L) {
    Omega[off + seq_len(p_33), off + seq_len(p_33)] <-
      .gaussian_kstat_lrv(G, Sigma_full, obs_idx, 3L, max_lags, tol)
    off <- off + p_33
  }
  if (p_44 > 0L) {
    Omega[off + seq_len(p_44), off + seq_len(p_44)] <-
      .gaussian_kstat_lrv(G, Sigma_full, obs_idx, 4L, max_lags, tol)
  }

  # Cross-blocks between different orders are 0: under Gaussianity the
  # influence functions of the order-k sample cumulants are the order-k Wick
  # (Hermite) products, and Wick products of different orders are
  # uncorrelated at every lag (mean and variance independent, etc.).

  # ---- Ridge regularization (per moment; see .gmm_ridge) ----
  rg        <- .gmm_ridge(Omega, ridge)
  Omega_reg <- rg$Omega_reg
  cond_num  <- rg$cond_num

  if (!is.finite(cond_num) || cond_num > 1e12) {
    .dynhr_warn(
      ".analytic_gmm_weight_matrix: condition number of Omega_reg is ",
      if (is.finite(cond_num)) format(cond_num, scientific = TRUE) else "Inf",
      ".  Increase 'ridge' or check model stationarity.", call. = FALSE)
  }

  # ---- Invert via Cholesky ----
  ch <- tryCatch(chol(Omega_reg), error = function(e) {
    stop(".analytic_gmm_weight_matrix: Cholesky of Omega_reg failed. ",
         "Increase 'ridge'.  Original error: ", e$message)
  })
  W <- chol2inv(ch)
  W <- (W + t(W)) * 0.5

  attr(W, "p")                <- p
  attr(W, "T_obs")            <- NA_integer_
  attr(W, "bandwidth")        <- NA_integer_
  attr(W, "condition_number") <- cond_num
  attr(W, "method")           <- "analytic"
  W
}


# ============================================================================
# GMM optimal weight matrix estimator
# ============================================================================

#' Estimate the GMM optimal weight matrix for cumulant-moment matching
#'
#' Computes the inverse long-run covariance matrix of the empirical moment
#' conditions using a Newey–West HAC estimator.  The returned matrix \code{W}
#' can be passed as \code{weight_matrix} to \code{make_log_posterior_cumulant()}
#' or \code{.cumulant_loglik()} to implement the two-step efficient GMM
#' estimator.
#'
#' @section Two-step GMM workflow:
#' \enumerate{
#'   \item Optimize with the default \code{cumulant_weight = "identity"} to
#'     obtain a first-step estimate \code{theta_hat}.
#'   \item Evaluate \code{W <- estimate_gmm_weight_matrix(data, dr, model,
#'     params, obs_vars)} at \code{theta_hat}.
#'   \item Re-optimize with \code{weight_matrix = W} to get the efficient
#'     second-step estimate.
#' }
#'
#' @section Finite-sample caution:
#' Optimal (efficient) GMM weighting is asymptotically efficient but can
#' \strong{worsen} finite-sample behavior when the number of moments \eqn{p}
#' is large relative to the sample size \eqn{T}.  With \code{orders = 1:4}
#' and \eqn{n_{obs} = 4} observables, \eqn{p \approx 340}, so the sample
#' long-run covariance is severely rank-deficient for typical macro time series
#' (\eqn{T \lesssim 250}).  In this over-identified regime the "optimal"
#' weight is a known finite-sample pathology (the too-many-moments problem;
#' see Donald & Newey 2001).  \strong{Recommendation}: use
#' \code{orders = 1:2} (mean + variance only, \eqn{p \leq n_{obs}^2 +
#' n_{obs}}) with large \eqn{T} when precision weighting is desired, or apply
#' additional moment-selection.  A ridge penalty (\code{ridge}) regularizes
#' the inversion but does not solve the underlying over-identification issue.
#'
#' @param data      T × n_obs numeric matrix of observations.
#' @param dr        Decision rule object (output of \code{solve_perturbation()}).
#' @param model     dynhr_mod from \code{parse_mod()}.
#' @param params    Named numeric vector of structural parameters.
#' @param obs_vars  Character vector of observed variable names
#'   (column names of \code{data}).
#' @param orders    Integer vector of cumulant orders to include (default
#'   \code{1:4}).  Must match the \code{orders} argument used in
#'   \code{.cumulant_loglik()}.
#' @param method    \code{"newey_west"} (default): Newey–West HAC long-run
#'   covariance of per-observation moment contributions.
#'   \code{"analytic"}: block-diagonal analytic long-run covariance from the
#'   model-implied autocovariances (Gaussian state-space formula, Isserlis'
#'   theorem).  For orders 3 and 4 it is the long-run covariance of the sample
#'   k-statistics under Gaussianity: exact for a linear (Gaussian) model, and
#'   for a non-Gaussian order-2 decision rule the Gaussian-null weight (the
#'   terms involving cumulants of order 3 and above are omitted, so the weight
#'   is valid and unit-free but not the efficient one).  As on the Newey-West
#'   path, the order-3/4 blocks are included only when \code{dr} is of order
#'   2 or higher (the orders \code{.cumulant_loglik()} matches for that rule).
#' @param bandwidth Integer or \code{NULL}.  Newey–West lag truncation \eqn{L}.
#'   \code{NULL} (default) uses the rule \eqn{L = \lfloor 4 (T/100)^{2/9} \rfloor}.
#' @param ridge     Ridge regularization fraction (default \code{1e-6}).
#'   The regularized covariance is
#'   \eqn{\hat\Omega_{reg} = \hat\Omega + \delta \cdot \mathrm{diag}(\hat\Omega_{11}, \ldots, \hat\Omega_{pp})},
#'   where \eqn{\delta} = \code{ridge}: a ridge on the correlation form, so
#'   each moment is regularized relative to its own variance and the weight
#'   matrix is invariant to the units of the data (the moments of orders 1
#'   to 4 scale as \eqn{\sigma} to \eqn{\sigma^4}).  A moment with a
#'   non-positive variance gets \eqn{\delta \max_i \hat\Omega_{ii}}.
#'
#' @return A \eqn{p \times p} symmetric positive-definite numeric matrix
#'   \eqn{W = \hat\Omega_{reg}^{-1}}.  Attributes: \code{p} (number of
#'   moments), \code{T_obs} (sample size), \code{bandwidth} (lag truncation
#'   used), \code{condition_number} (condition number of the correlation
#'   form of \eqn{\hat\Omega_{reg}}, which does not depend on the units of
#'   the moments).
#'
#' @seealso \code{\link{make_log_posterior_cumulant}}, \code{.cumulant_loglik}
#' @export
estimate_gmm_weight_matrix <- function(data, dr, model, params, obs_vars,
                                        orders = 1:4,
                                        method = c("newey_west", "analytic"),
                                        bandwidth = NULL,
                                        ridge = 1e-6) {
  method <- match.arg(method)

  if (method == "analytic") {
    return(.analytic_gmm_weight_matrix(dr, model, params, obs_vars,
                                       orders, ridge))
  }

  # ---- Validate inputs ----
  if (!is.matrix(data) || !is.numeric(data))
    stop("'data' must be a numeric matrix")
  T_obs <- nrow(data)
  n_obs <- length(obs_vars)

  if (T_obs < 2L)
    stop("'data' must have at least 2 rows")
  if (n_obs < 1L)
    stop("'obs_vars' must be non-empty")
  if (!all(obs_vars %in% colnames(data)))
    stop("all 'obs_vars' must be column names of 'data'")

  # ---- Build model moment vector via .build_moment_vector() ----
  # This reuses the EXACT assembly logic from .cumulant_loglik(), guaranteeing
  # the same moment ordering.
  m_model <- .build_moment_vector(dr, model, params, obs_vars, orders,
                                   me_variance = 0)
  if (is.null(m_model))
    stop("Could not compute model moment vector: non-finite values in DR")

  p <- length(m_model)

  # ---- Build T × p matrix G of per-observation raw moment contributions ----
  # For the Newey-West long-run covariance we need the per-obs "influence
  # function" contribution to each sample cumulant.  These match exactly how
  # sample_cumulants() computes the aggregate moments:
  #
  #   order 1: contribution at t is y_t  (raw, not demeaned)
  #   order 2: contribution at t is vec(yc_t yc_t'), yc_t = y_t - sample_mean
  #   order 3: contribution at t is the n_obs × n_obs^2 raw product using yc_t,
  #             flattened in the same col-major order as sc$c3 (i.e. row=i,
  #             col=(j-1)*n_obs+k, value = yc_t[i]*yc_t[j]*yc_t[k])
  #   order 4: analogous n_obs × n_obs^3 raw product using yc_t
  #
  # The moment conditions are g_t = raw_t - m_model (constant in t), where
  # m_model is the same for all t.  Subtracting m_model gives G; the
  # long-run cov of g_t is what Newey-West estimates.

  Y  <- data[, obs_vars, drop = FALSE]   # T × n_obs
  mu <- colMeans(Y)                       # n_obs sample mean
  Yc <- sweep(Y, 2L, mu, FUN = "-")      # T × n_obs demeaned

  G_list <- vector("list", length(orders))

  for (oi in seq_along(orders)) {
    ord <- orders[oi]
    if (ord == 1L) {
      # Raw order-1 contribution at each t: y_t (not demeaned; mean is m_emp)
      G_list[[oi]] <- Y  # T × n_obs
    } else if (ord == 2L) {
      # Raw order-2: vec(yc_t yc_t') — demeaned, matching sc$var_cov
      G2 <- matrix(0, T_obs, n_obs * n_obs)
      for (t in seq_len(T_obs)) {
        yct <- Yc[t, ]
        G2[t, ] <- as.numeric(outer(yct, yct))
      }
      G_list[[oi]] <- G2
    } else if (ord == 3L) {
      # Raw order-3: n_obs × n_obs^2 product using yc_t, vec'd row-major in (i),
      # col-major in (j,k): col = (j-1)*n_obs + k — matches sc$c3 layout
      G3 <- matrix(0, T_obs, n_obs * n_obs * n_obs)
      for (t in seq_len(T_obs)) {
        yct <- Yc[t, ]
        m3t <- matrix(0, n_obs, n_obs * n_obs)
        for (a in seq_len(n_obs)) {
          for (b in seq_len(n_obs)) {
            for (cc in seq_len(n_obs)) {
              m3t[a, (b - 1L) * n_obs + cc] <- yct[a] * yct[b] * yct[cc]
            }
          }
        }
        G3[t, ] <- as.numeric(m3t)
      }
      G_list[[oi]] <- G3
    } else if (ord == 4L) {
      # Order-4: n_obs × n_obs^3 product using yc_t, vec'd — matches sc$c4.
      # The order-4 MOMENT is the fourth CUMULANT, so the contribution must
      # carry the Gaussian-pairing subtraction too: without it the column
      # means are the raw fourth moment while m_model is kappa_4, and the
      # centring is off by the 3-sigma^4 pairing.  The pairing is
      # deterministic given the sample, so it is built once here.
      Vh   <- crossprod(Yc) / max(1L, T_obs - 1L)
      pair <- numeric(n_obs^4)
      for (a in seq_len(n_obs)) for (b in seq_len(n_obs))
        for (cc in seq_len(n_obs)) for (d in seq_len(n_obs)) {
          pos <- ((b - 1L) * n_obs * n_obs + (cc - 1L) * n_obs + d - 1L) *
                 n_obs + a
          pair[pos] <- Vh[a, b] * Vh[cc, d] + Vh[a, cc] * Vh[b, d] +
                       Vh[a, d] * Vh[b, cc]
        }
      G4 <- matrix(0, T_obs, n_obs * n_obs^3)
      for (t in seq_len(T_obs)) {
        yct <- Yc[t, ]
        m4t <- matrix(0, n_obs, n_obs^3)
        for (a in seq_len(n_obs)) {
          col <- 0L
          for (b in seq_len(n_obs)) {
            for (cc in seq_len(n_obs)) {
              for (d in seq_len(n_obs)) {
                col <- col + 1L
                m4t[a, col] <- yct[a] * yct[b] * yct[cc] * yct[d]
              }
            }
          }
        }
        G4[t, ] <- as.numeric(m4t) - pair
      }
      G_list[[oi]] <- G4
    }
  }

  # Bind all order contributions column-wise: T × p
  G_raw <- do.call(cbind, G_list)

  # Moment conditions: g_t = raw_t - m_model (center on model prediction)
  G <- sweep(G_raw, 2L, m_model, FUN = "-")

  # ---- Newey-West bandwidth ----
  if (is.null(bandwidth)) {
    bandwidth <- floor(4 * (T_obs / 100)^(2 / 9))
  }
  bandwidth <- as.integer(bandwidth)

  # ---- Warn when p > T (over-identified, rank-deficient regime) ----
  if (p > T_obs) {
    .dynhr_warn(
      "estimate_gmm_weight_matrix: number of moments (p = ", p, ") exceeds ",
      "sample size (T = ", T_obs, ").  The long-run covariance matrix is ",
      "rank-deficient; the ridge-regularized inverse may be unreliable.  ",
      "Consider using fewer cumulant orders (e.g. orders = 1:2) or a ",
      "larger sample.", call. = FALSE)
  }

  # ---- Newey-West HAC long-run covariance ----
  # Gamma_0 = (1/T) G' G
  # Gamma_j = (1/T) sum_{t=j+1}^{T} g_t g_{t-j}'  for j >= 1
  # Omega_NW = Gamma_0 + sum_{j=1}^{L} (1 - j/(L+1)) (Gamma_j + Gamma_j')

  Gamma0 <- crossprod(G) / T_obs   # p × p

  Omega_NW <- Gamma0
  if (bandwidth > 0L) {
    for (j in seq_len(bandwidth)) {
      w_j <- 1 - j / (bandwidth + 1)
      # Gamma_j: columns of G are demeaned; rows t=j+1,...,T paired with t-j
      Gj_lead  <- G[(j + 1L):T_obs, , drop = FALSE]
      Gj_lag   <- G[1L:(T_obs - j), , drop = FALSE]
      Gamma_j  <- crossprod(Gj_lead, Gj_lag) / T_obs
      Omega_NW <- Omega_NW + w_j * (Gamma_j + t(Gamma_j))
    }
  }

  # Symmetrize numerically
  Omega_NW <- (Omega_NW + t(Omega_NW)) * 0.5

  # ---- Ridge regularization (per moment; see .gmm_ridge) ----
  diag_max <- max(diag(Omega_NW))
  if (!is.finite(diag_max) || diag_max <= 0) {
    .dynhr_warn("estimate_gmm_weight_matrix: Omega_NW has non-positive diagonal; ",
            "using ridge = ", ridge, " * I_p.  Check data and model.",
            call. = FALSE)
  }
  rg        <- .gmm_ridge(Omega_NW, ridge)
  Omega_reg <- rg$Omega_reg
  cond_num  <- rg$cond_num

  # ---- Warn if the (scale-free) condition number is extreme ----
  if (!is.finite(cond_num) || cond_num > 1e12) {
    .dynhr_warn(
      "estimate_gmm_weight_matrix: condition number of Omega_reg is ",
      if (is.finite(cond_num)) format(cond_num, scientific = TRUE)
      else "Inf",
      ".  The weight matrix W = Omega_reg^{-1} may be numerically unreliable. ",
      "Increase 'ridge' or reduce 'orders'.", call. = FALSE)
  }

  # ---- Invert via Cholesky for stability ----
  ch <- tryCatch(chol(Omega_reg), error = function(e) {
    stop("estimate_gmm_weight_matrix: Cholesky decomposition of Omega_reg ",
         "failed (matrix not positive definite even after ridge). ",
         "Increase 'ridge' or reduce 'orders'.  Original error: ", e$message)
  })
  W <- chol2inv(ch)

  # Symmetrize result
  W <- (W + t(W)) * 0.5

  attr(W, "p")                <- p
  attr(W, "T_obs")            <- T_obs
  attr(W, "bandwidth")        <- bandwidth
  attr(W, "condition_number") <- cond_num
  W
}
