## R/whittle-likelihood.R
## --------------------------------------------------------------------------
## Whittle (frequency-domain) likelihood for dynhr DSGE models.
##
## The Whittle likelihood approximates the Gaussian log-likelihood in the
## frequency domain (Whittle 1951, 1953). For large T it is asymptotically
## equivalent to the exact likelihood. It is faster than the Kalman filter
## for large T (O(T n_obs^2 n_state^2) → O(J n_obs^3) where J ≪ T after
## discarding many frequencies), supports band-restricted estimation (fit
## only on business-cycle frequencies), and pairs naturally with the D23
## spectral identification diagnostics.
##
## References:
##   Whittle, P. (1951). Hypothesis testing in time series analysis.
##   Whittle, P. (1953). The analysis of multiple stationary time series.
##     Journal of the Royal Statistical Society, Series B, 15(1), 125-139.
##   Christiano, L. J., Eichenbaum, M., & Vigfusson, R. (2003). What happens
##     after a technology shock? NBER WP 9819. (band-restricted estimation)
## --------------------------------------------------------------------------


#' Hermitian eigendecomposition that is safe under Apple vecLib BLAS
#'
#' \code{eigen(H, symmetric = TRUE)} on a COMPLEX Hermitian matrix routes
#' through LAPACK \code{zheev}, whose internal complex-BLAS calls SEGFAULT R
#' when \code{libRblas} is symlinked to Apple's vecLib/Accelerate (verified
#' on R 4.6 / macOS: a 4x4 complex Hermitian input crashes the session;
#' see the 2026-07-13 vecLib suite-register row). \code{tryCatch} cannot
#' contain a segfault, so every spectral-density call site must avoid
#' \code{zheev} entirely. General complex drivers (\code{zgeev},
#' \code{zgesdd}) and all REAL symmetric calls (\code{dsyev}) are fine.
#'
#' This helper computes the same decomposition through the exact
#' 2n-dimensional REAL symmetric embedding: for Hermitian H = X + iY (X
#' symmetric, Y antisymmetric), the real symmetric matrix
#' \deqn{M = [[X, -Y], [Y, X]]}
#' has each eigenvalue of H twice, and a real eigenvector w = (w1; w2) of M
#' maps to a complex eigenvector u = w1 + i w2 of H. Eigenvalues are
#' recovered by averaging adjacent (doubled) pairs of M's sorted values;
#' eigenvectors by a sequential complex Gram-Schmidt over the mapped
#' candidates (each doubled pair contributes two candidates that are
#' complex-collinear, so the sweep keeps exactly one per pair and handles
#' genuine multiplicity the same way). Real symmetric input passes straight
#' through to \code{eigen(symmetric = TRUE)} (dsyev), byte-identical to
#' before.
#'
#' Cost is one 2n x 2n dsyev instead of one n x n zheev (~4x flops) --
#' negligible for the n_obs-sized spectral matrices this package feeds it.
#'
#' @param H A real symmetric or complex Hermitian matrix. (Hermitian
#'   structure is enforced exactly by symmetrizing Re and antisymmetrizing
#'   Im, matching \code{eigen(symmetric = TRUE)}'s use-one-triangle
#'   convention.)
#' @param only_values Logical; if \code{TRUE}, skip eigenvector recovery.
#' @return A list with \code{values} (decreasing, real) and \code{vectors}
#'   (unitary complex n x n, or \code{NULL} when \code{only_values}),
#'   matching \code{eigen()}'s contract.
#' @keywords internal
.eigen_hermitian_safe <- function(H, only_values = FALSE) {
  if (!is.complex(H))
    return(eigen(H, symmetric = TRUE, only.values = only_values))
  n <- nrow(H)
  X <- Re(H); Y <- Im(H)
  X <- (X + t(X)) / 2
  Y <- (Y - t(Y)) / 2
  M <- rbind(cbind(X, -Y), cbind(Y, X))
  em <- eigen(M, symmetric = TRUE, only.values = only_values)
  odd  <- seq(1L, 2L * n, by = 2L)
  vals <- (em$values[odd] + em$values[odd + 1L]) / 2
  if (only_values) return(list(values = vals, vectors = NULL))
  W <- em$vectors
  U <- matrix(0 + 0i, n, n)
  cnt <- 0L
  for (k in seq_len(2L * n)) {
    u <- W[seq_len(n), k] + 1i * W[n + seq_len(n), k]
    if (cnt > 0L)
      for (j in seq_len(cnt))
        u <- u - drop(Conj(U[, j]) %*% u) * U[, j]
    nu <- sqrt(sum(Mod(u)^2))
    ## candidates have unit norm pre-projection; within a doubled pair the
    ## second candidate is exactly i*u of the first (residual ~ 0), across
    ## eigenvalues residual ~ 1 -- the threshold sits far from both
    if (nu > 1e-4) { cnt <- cnt + 1L; U[, cnt] <- u / nu }
    if (cnt == n) break
  }
  if (cnt < n)
    stop(".eigen_hermitian_safe(): eigenvector recovery kept ", cnt, " of ",
         n, " vectors -- input is likely not Hermitian.")
  list(values = vals, vectors = U)
}


## --------------------------------------------------------------------------
## 1.  DATA PERIODOGRAM
## --------------------------------------------------------------------------

## Compute the periodogram matrix at Fourier frequencies omega_j = 2*pi*j/T,
## j = 1, ..., floor((T-1)/2).  Frequency zero (the mean) is excluded because
## we demean first.  For even T the Nyquist frequency (j = T/2) is included
## as a real-valued ordinate.
##
## Returns a list with:
##   $omega   -- numeric vector of frequencies in (0, pi]
##   $I       -- n_obs x n_obs x J complex array, I[,,j] = w_j w_j^H / (2*pi*T)
##
## Y must already be DEMEANED (columns = observables, rows = time; T x n_obs).

.whittle_periodogram <- function(Y) {
  ## Y: T x n_obs matrix, already demeaned
  stopifnot(is.matrix(Y))
  T_len  <- nrow(Y)
  n_obs  <- ncol(Y)

  ## Fourier frequencies omega_j = 2*pi*j/T, j = 1..floor((T-1)/2)
  ## Plus Nyquist (j = T/2) if T is even.
  j_max  <- T_len %/% 2L          # floor(T/2)
  j_seq  <- seq_len(j_max)        # j = 1, ..., floor(T/2)
  omega  <- 2 * pi * j_seq / T_len

  ## DFT of each observable column via stats::fft.
  ## stats::fft returns X_k = sum_{t=0}^{T-1} x_t * e^{-2*pi*i*k*t/T}
  ## So w_j = X_j = DFT output at index j+1 (1-based) for j = 0,...,T-1.
  ## The periodogram ordinate is I(omega_j) = w_j w_j^H / (2*pi*T).
  W <- matrix(0 + 0i, nrow = j_max, ncol = n_obs)
  for (k in seq_len(n_obs)) {
    fft_k  <- stats::fft(Y[, k])          # length T, index 1 = frequency 0
    W[, k] <- fft_k[j_seq + 1L]           # j = 1..j_max  => indices 2..j_max+1
  }

  ## Periodogram matrices: I[,,j] = w_j w_j^H / (2*pi*T), w_j the COLUMN
  ## vector of DFTs, so E[I] -> f(omega) = H(e^{-i omega}) Sigma_e H^H / (2 pi)
  ## -- the orientation .spectral_density_core() uses. (Until 2026-11-12 this
  ## was conj(w_j) w_j^T = conj(w_j w_j^H): the CONJUGATE, which flips the
  ## sign of every quadrature (lead-lag) cross-spectrum. Invisible with one
  ## observable or a symmetric cross-spectrum; with >= 2 observables the
  ## Whittle loglik drifted from the exact Gaussian one by O(T).)
  ## We return as a list of n_obs x n_obs Hermitian matrices.
  scale   <- 1.0 / (2.0 * pi * T_len)
  I_list  <- vector("list", j_max)
  for (j in seq_len(j_max)) {
    wj        <- W[j, , drop = FALSE]     # 1 x n_obs
    I_list[[j]] <- scale * t(wj) %*% Conj(wj)  # n_obs x n_obs = w w^H
  }

  list(omega = omega, I = I_list, n_obs = n_obs, T_len = T_len)
}


## Per-ordinate weights of the positive-half Whittle sum (shared by the
## likelihood and its gradient so the two cannot drift apart).
##   omega in (0, pi): weight 1   (the ordinate stands for the conjugate pair
##                                 +/- omega_j: 2*n_obs real dimensions)
##   omega == pi     : weight 1/2 (Nyquist, T even: its own mirror, n_obs
##                                 real dimensions)
## 2*pi*(T/2)/T need not be bit-identical to pi, hence the tolerance.
.whittle_freq_weights <- function(omega) {
  w <- rep(1, length(omega))
  w[abs(omega - pi) < 1e-9] <- 0.5
  w
}


## --------------------------------------------------------------------------
## 2.  MODEL-IMPLIED SPECTRAL DENSITY
## --------------------------------------------------------------------------

## Compute S_yy(omega) for the dynhr state-space model at a single frequency.
##
## dynhr state-space convention (identical to kalman_filter in R/kalman-filter.R):
##   s_t = TT s_{t-1} + RR eps_t          (state transition)
##   y_t = ZZ s_{t-1} + DD eps_t          (observation; uses LAGGED state)
##
## In the z-domain (z = e^{iw}):
##   Y(z) = [ZZ z^{-1} (I - TT z^{-1})^{-1} RR + DD] E(z)
##
## Transfer function: H(e^{iw}) = ZZ e^{-iw} (I - TT e^{-iw})^{-1} RR + DD
## Spectral density:  S_yy(omega) = H Sigma_e H^* + me_variance * I_{n_obs}
##
## Note: this differs from D23's convention (which has no z^{-1} multiplier
## on the state part). D23 uses a present-state observation equation
## y_t = C s_t + D eps_t, whereas kalman_filter uses y_t = ZZ s_{t-1} + DD eps_t.

.whittle_spectral_density <- function(omega, TT, RR, ZZ, DD, Sigma_e,
                                       me_variance = 0)
  .spectral_density_core(omega, TT, RR, ZZ, DD, Sigma_e, me_variance)


## TRUE when the observables are stochastically singular: fewer independent
## shocks (plus measurement errors) than observables, so the spectral density
## has no full rank at any frequency. Tested on a square root
## [H L_e, sqrt(me) I] of it, rows scaled to unit length, so that a small shock
## or an observable in small units is not mistaken for a singularity; checked at
## two generic frequencies, so a spectral zero at one frequency is not either.
## With measurement error on every observable it is never singular.
.whittle_singular <- function(TT, RR, ZZ, DD, Sigma_e, me_variance = 0) {
  if (all(me_variance > 0)) return(FALSE)
  n_obs <- nrow(ZZ)
  sd_e <- sqrt(pmax(diag(Sigma_e), 0))
  on <- sd_e > 0
  L <- matrix(0, ncol(RR), 0L)
  if (any(on)) {
    eg <- eigen(Sigma_e[on, on, drop = FALSE] / tcrossprod(sd_e[on]),
                symmetric = TRUE)
    keep <- eg$values > 1e-12      # exactly correlated shocks count once
    L <- matrix(0, ncol(RR), sum(keep))
    L[on, ] <- sd_e[on] * sweep(eg$vectors[, keep, drop = FALSE], 2L,
                                sqrt(eg$values[keep]), "*")
  }
  M <- diag(sqrt(rep_len(me_variance, n_obs)), n_obs)
  deficient <- function(omega) {
    z <- exp(-1i * omega)
    H <- DD + 0i
    if (nrow(TT) > 0L)
      H <- H + z * (ZZ %*% solve(diag(nrow(TT)) - z * TT, RR + 0i))
    G <- cbind(H %*% L, M)
    len <- sqrt(rowSums(Mod(G)^2))
    if (any(len == 0)) return(TRUE)
    d <- svd(G / len, nu = 0L, nv = 0L)$d
    min(d) <= 1e-11 * max(d)
  }
  deficient(1) && deficient(2.3)
}

## TRUE when the Whittle likelihood of this decision rule exists. Shared by the
## likelihood and its gradient: a unit root has no spectral density, a singular
## observable system no density (the eigenvalue clamp in .whittle_loglik() is
## for round-off only and gave such a system a large finite value).
.whittle_defined <- function(TT, RR, ZZ, DD, Sigma_e, me_variance, dr = NULL) {
  if (.tt_has_unit_root(TT, dr)) return(FALSE)
  if (!.whittle_singular(TT, RR, ZZ, DD, Sigma_e, me_variance)) return(TRUE)
  .dynhr_warn(
    "Whittle likelihood: stochastically singular system -- the ", nrow(ZZ),
    " observables are driven by fewer independent shocks and there is no ",
    "measurement error, so the data have no density. The log-likelihood is ",
    "-Inf. Drop an observable, add a shock, or set me_variance > 0.",
    once = !is.null(.dynhr_msg_state$epoch),
    key = "whittle:singular_system",
    class = "dynhr_warning_dropped_observations")
  FALSE
}


## --------------------------------------------------------------------------
## 3.  DEBIASED WHITTLE: AUTOCOVARIANCE SEQUENCE AND EXPECTED PERIODOGRAM
## --------------------------------------------------------------------------
##
## Reference: Sykulski et al. (2019) "The debiased Whittle likelihood."
## Biometrika, 106(2), 251–266.
##
## For a sample of length T, the expected periodogram at Fourier frequency
## omega_j is not S(omega_j) but a Fejer-kernel convolution:
##
##   E[I(omega_j)] = (1/2pi) sum_{|tau|<T} (1 - |tau|/T) c(tau) exp(-i omega_j tau)
##               = (1/2pi) [c(0) + sum_{tau=1}^{T-1} (1-tau/T) {(c(tau) + c(tau)') cos(omega_j tau)
##                                 - i (c(tau) - c(tau)') sin(omega_j tau)}]
##
## where c(tau) = Cov(y_{t+tau}, y_t) = E[y_{t+tau} y_t'] is the autocovariance of the
## observed process.  The O(1/T) bias of the standard Whittle likelihood arises
## because S(omega) != E[I(omega)] at finite T.
##
## dynhr lagged-state convention:
##   s_t = TT s_{t-1} + RR eps_t
##   y_t = ZZ s_{t-1} + DD eps_t
##
## Autocovariance (verified in proto; see §2.2–2.3):
##   c(0)   = ZZ P0 ZZ' + DD Sigma_e DD' [+ me_variance * I]
##   c(tau) = ZZ TT^{tau-1} K   for tau >= 1
##
## where K = TT P0 ZZ' + RR Sigma_e DD'  (n_state x n_obs cross-covariance kernel)
##
## P0 = solve_lyapunov(TT, RR Sigma_e RR')  is the stationary state covariance.

## .whittle_compute_ctau(TT, RR, ZZ, DD, Sigma_e, T_len, me_variance)
##   -> array[n_obs, n_obs, T_len] of real autocovariances c(0), c(1), ..., c(T-1)
## All entries are REAL (Im part is zero for a stationary real Gaussian process).
.whittle_compute_ctau <- function(TT, RR, ZZ, DD, Sigma_e, T_len, me_variance = 0) {
  n_state <- nrow(TT)
  n_obs   <- nrow(ZZ)

  ## Stationary state covariance P0 (Lyapunov solve)
  Q_rr   <- RR %*% Sigma_e %*% t(RR)
  P0     <- solve_lyapunov(TT, Q_rr)

  ## c(0): ZZ P0 ZZ' + DD Sigma_e DD' [+ me*I]
  c0 <- Re(ZZ %*% P0 %*% t(ZZ) + DD %*% Sigma_e %*% t(DD))
  if (me_variance > 0) c0 <- c0 + me_variance * diag(n_obs)

  if (T_len == 1L) {
    arr <- array(0, dim = c(n_obs, n_obs, 1L))
    arr[,,1L] <- c0
    return(arr)
  }

  ## Cross-covariance kernel K = TT P0 ZZ' + RR Sigma_e DD'  (n_state x n_obs)
  K_mat  <- TT %*% P0 %*% t(ZZ) + RR %*% Sigma_e %*% t(DD)

  ## Fill array: index 1 = c(0), index k = c(k-1)
  arr       <- array(0, dim = c(n_obs, n_obs, T_len))
  arr[,,1L] <- c0

  TT_pow <- diag(n_state)           ## TT^0 = I
  for (tau in seq_len(T_len - 1L)) {
    arr[,, tau + 1L] <- Re(ZZ %*% TT_pow %*% K_mat)
    TT_pow <- TT_pow %*% TT
  }

  arr
}


## .whittle_fejer_sum(c_arr, omega, T_len, method)
##   Shared kernel of the expected periodogram and its parameter derivatives:
##     (1/2pi) [ C(0) + sum_{tau=1}^{T-1} (1 - tau/T) (C(tau) + C(tau)') cos(omega_j tau) ]
##   for an array C[n, n, T_len] whose slice tau+1 holds lag tau.  Returns a
##   list of length(omega) n x n matrices (1 x 1 when
##   n == 1); no clamping, no symmetrisation.
##   method "matrix": one (J x (T-1)) %*% ((T-1) x n^2) product, O(J T n^2).
##   method "fft": on the Fourier grid omega_j = 2 pi j / T the lag sum is the
##     real part of a length-T DFT of the Fejer-weighted lag sequence, O(T log T).
##   method "auto": "fft" when omega lies on the Fourier grid and T_len is at
##     least .WHITTLE_FFT_MIN_T, otherwise "matrix".
.WHITTLE_FFT_MIN_T <- 512L

.whittle_fejer_sum <- function(c_arr, omega, T_len, method = "auto") {
  J      <- length(omega)
  n      <- dim(c_arr)[1L]
  inv2pi <- 1.0 / (2.0 * pi)
  c0     <- c_arr[,, 1L]
  out    <- vector("list", J)
  shape  <- function(v) matrix(v, n, n)
  if (T_len <= 1L) {
    for (j in seq_len(J)) out[[j]] <- shape(c0) * inv2pi
    return(out)
  }
  tau_seq <- seq_len(T_len - 1L)
  w_tau   <- 1.0 - tau_seq / T_len
  ## Fejer-weighted lag pairs. With C(tau) = Cov(y_{t+tau}, y_t) and
  ## C(-tau) = C(tau)', the lag pair contributes
  ##   C(tau) e^{-i w tau} + C(tau)' e^{i w tau}
  ##     = (C + C') cos(w tau) - i (C - C') sin(w tau):
  ## the co-spectrum (A, symmetric part) and the QUADRATURE spectrum (Q,
  ## antisymmetric part). Both are (T-1) x n^2. Q vanishes for one observable
  ## (and for a symmetric cross-covariance); the output then stays REAL, as
  ## before. (Until 2026-11-12 Q was dropped for every n: the debiased E[I] of
  ## a multivariate model lost its lead-lag information and the debiased
  ## Whittle loglik drifted from the exact Gaussian one by O(T).)
  L  <- c_arr[,, tau_seq + 1L, drop = FALSE]
  A0 <- matrix(L, nrow = n * n)
  At <- matrix(aperm(L, c(2L, 1L, 3L)), nrow = n * n)
  A  <- t(A0 + At) * w_tau
  Q  <- t(A0 - At) * w_tau
  has_q <- any(Q != 0)

  fgrid <- omega * T_len / (2 * pi)
  on_grid <- all(abs(fgrid - round(fgrid)) < 1e-8)
  if (identical(method, "auto")) {
    method <- if (on_grid && T_len >= .WHITTLE_FFT_MIN_T) "fft" else "matrix"
  }
  if (identical(method, "fft") && !on_grid) method <- "matrix"

  ## Sq = sum_tau Q(tau) sin(w tau); the quadrature term is -i Sq.
  if (identical(method, "fft")) {
    jj <- as.integer(round(fgrid)) %% T_len
    S  <- matrix(0, J, n * n)
    Sq <- matrix(0, J, n * n)
    for (k in seq_len(n * n)) {
      S[, k] <- Re(stats::fft(c(0, A[, k])))[jj + 1L]
      ## fft gives sum x e^{-i w tau}: its imaginary part is -sum x sin(w tau)
      if (has_q) Sq[, k] <- -Im(stats::fft(c(0, Q[, k])))[jj + 1L]
    }
  } else {
    S  <- cos(outer(omega, tau_seq)) %*% A                   ## J x n^2
    Sq <- if (has_q) sin(outer(omega, tau_seq)) %*% Q else NULL
  }
  c0v <- as.vector(c0)
  for (j in seq_len(J))
    out[[j]] <- if (has_q) shape(complex(real = c0v + S[j, ],
                                         imaginary = -Sq[j, ])) * inv2pi
                else shape(c0v + S[j, ]) * inv2pi
  out
}


## .whittle_compute_EI(c_arr, omega, T_len)
##   c_arr: array[n_obs, n_obs, T_len] from .whittle_compute_ctau
##   omega: vector of Fourier frequencies (length J)
##   T_len: sample length (integer)
##   -> list of J Hermitian n_obs x n_obs matrices E[I(omega_j)] (complex when the
##      model has a quadrature cross-spectrum, real for one observable)
##
## Formula (Fejer kernel):
##   EI_j = (1/2pi) * [c(0) + sum_{tau=1}^{T-1} (1-tau/T) {(c + c') cos(omega_j tau)
##                                          - i (c - c') sin(omega_j tau)}]   (c = c(tau))
##
## Eigenvalue clamp: same as in .whittle_loglik (pmax(ev, eps * max(ev)))
## ensures EI is numerically PD even for near-cancellation at high frequencies.
.whittle_compute_EI <- function(c_arr, omega, T_len, method = "auto") {
  J     <- length(omega)
  n_obs <- dim(c_arr)[1L]

  EI_list <- .whittle_fejer_sum(c_arr, omega, T_len, method = method)

  for (j in seq_len(J)) {
    EI_j <- EI_list[[j]]

    ## Clamp: EI should be PD but floating-point cancellation can yield tiny negatives
    ## at high frequencies for persistent processes.  Same rule as eigenvalue clamp
    ## in .whittle_loglik.
    if (n_obs == 1L) {
      ## Scalar path: direct clamp
      EI_j <- pmax(EI_j, .Machine$double.eps * max(abs(EI_j)))
    } else {
      ## Matrix path: Hermitian-symmetrise (exact by construction up to
      ## roundoff; complex when the quadrature spectrum is non-zero)
      EI_j <- 0.5 * (EI_j + Conj(t(EI_j)))
      ## (Eigenvalue clamp happens inside .whittle_loglik when eigen() is called)
    }

    EI_list[[j]] <- EI_j
  }

  EI_list
}


## --------------------------------------------------------------------------
## 3b. TANGENT LYAPUNOV + dc(tau)/dtheta_k FOR THE DEBIASED GRADIENT
## --------------------------------------------------------------------------
##
## For a single parameter k with ss derivatives (dTT, dRR, dZZ, dDD, dSigma_e):
##
##   dP0_k solves the tangent Lyapunov:
##     dP0 = TT dP0 TT' + dTT P0 TT' + TT P0 dTT' + dRR Se RR' + RR dSe RR' + RR Se dRR'
##
##   dc(0)/dtheta_k = ZZ dP0 ZZ' + dZZ P0 ZZ' + ZZ P0 dZZ'
##                    + dDD Se DD' + DD dSe DD' + DD Se dDD'
##
##   dK/dtheta_k   = dTT P0 ZZ' + TT dP0 ZZ' + TT P0 dZZ'
##                    + dRR Se DD' + RR dSe DD' + RR Se dDD'
##
##   dc(tau)/dtheta_k = dZZ TT^{tau-1} K           (observation-matrix term)
##                     + ZZ TT^{tau-1} dK          (cross-covariance kernel term)
##                     + sum_{s=0}^{tau-2} ZZ TT^s dTT TT^{tau-2-s} K   (tau >= 2)
##
## This function returns dcArr [n_obs x n_obs x T_len] of dc(tau)/dtheta_k.
.whittle_compute_dctau <- function(TT, RR, ZZ, DD, Sigma_e, P0, K_mat,
                                    dTT, dRR, dZZ, dDD, dSe, T_len) {
  n_state <- nrow(TT)
  n_obs   <- nrow(ZZ)

  ## Tangent Lyapunov: dP0 solves TT dP0 TT' + rhs_k = dP0
  rhs_dP0 <- dTT %*% P0 %*% t(TT) + TT %*% P0 %*% t(dTT) +
              dRR %*% Sigma_e %*% t(RR) + RR %*% dSe %*% t(RR) + RR %*% Sigma_e %*% t(dRR)
  dP0 <- tryCatch(solve_lyapunov(TT, rhs_dP0), error = function(e) NULL)
  if (is.null(dP0)) {
    ## Tangent Lyapunov failed (near unit root): return zero derivatives
    return(array(0, dim = c(n_obs, n_obs, T_len)))
  }

  ## dc(0)/dtheta_k
  dc0 <- Re(ZZ %*% dP0 %*% t(ZZ) +
            dZZ %*% P0 %*% t(ZZ) +
            ZZ  %*% P0 %*% t(dZZ) +
            dDD %*% Sigma_e %*% t(DD) +
            DD  %*% dSe    %*% t(DD) +
            DD  %*% Sigma_e %*% t(dDD))

  if (T_len == 1L) {
    dcArr <- array(0, dim = c(n_obs, n_obs, 1L))
    dcArr[,,1L] <- dc0
    return(dcArr)
  }

  ## dK/dtheta_k (n_state x n_obs)
  dK <- dTT %*% P0 %*% t(ZZ) + TT %*% dP0 %*% t(ZZ) + TT %*% P0 %*% t(dZZ) +
        dRR %*% Sigma_e %*% t(DD) + RR %*% dSe %*% t(DD) + RR %*% Sigma_e %*% t(dDD)

  ## dc(tau)/dtheta_k for tau >= 1 has three contributions:
  ##   A) dZZ * TT^{tau-1} * K  (observation-matrix sensitivity)
  ##   B) ZZ * TT^{tau-1} * dK  (cross-covariance kernel sensitivity)
  ##   C) ZZ * d(TT^{tau-1})/dTT * K  (state-transition power-series deriv)
  ##
  ## Define M_tau = d(TT^{tau-1} K)/dTT in direction dTT (n_state x n_obs):
  ##   M_1 = 0  (d(TT^0 K)/dTT = 0)
  ##   M_{tau+1} = dTT (TT^{tau-1} K) + TT M_tau
  ##             = dTT * TT_pow_K + TT * M_tau
  ## where TT_pow_K = TT^{tau-1} K is maintained across iterations.
  ##
  ## dc(tau)/dtheta_k = dZZ TT^{tau-1} K + ZZ (TT^{tau-1} dK + M_tau)

  dcArr <- array(0, dim = c(n_obs, n_obs, T_len))
  dcArr[,,1L] <- dc0

  TT_pow   <- diag(n_state)          ## TT^0 = I (for tau=1, TT^{tau-1} = I)
  M_tau    <- matrix(0, n_state, n_obs)  ## M_1 = 0
  TT_pow_K <- K_mat                  ## TT^0 K = K  (updated at end of each iteration)

  for (tau in seq_len(T_len - 1L)) {
    ## dc(tau) = dZZ TT^{tau-1} K + ZZ (TT^{tau-1} dK + M_tau)
    dcArr[,, tau + 1L] <- Re(dZZ %*% TT_pow_K + ZZ %*% (TT_pow %*% dK + M_tau))

    ## Update for next tau:
    ##   M_{tau+1} = dTT * TT^{tau-1} K + TT * M_tau = dTT * TT_pow_K + TT * M_tau
    ##   TT_pow_{tau+1} = TT_pow * TT
    ##   TT_pow_K_{tau+1} = TT * TT_pow_K
    M_tau    <- dTT %*% TT_pow_K + TT %*% M_tau
    TT_pow   <- TT_pow %*% TT
    TT_pow_K <- TT %*% TT_pow_K
  }

  dcArr
}


## .whittle_compute_dEI(dcArr, omega, T_len)
##   dcArr: array[n_obs, n_obs, T_len] from .whittle_compute_dctau
##   omega: Fourier frequencies (length J)
##   T_len: sample length
##   -> list of J Hermitian n_obs x n_obs matrices dEI(omega_j)/dtheta_k
.whittle_compute_dEI <- function(dcArr, omega, T_len, method = "auto") {
  .whittle_fejer_sum(dcArr, omega, T_len, method = method)
}


## --------------------------------------------------------------------------
## 4.  WHITTLE LOG-LIKELIHOOD
## --------------------------------------------------------------------------

## Evaluate the Whittle log-likelihood given:
##   pdgm   -- periodogram list from .whittle_periodogram()
##   S_fn   -- function(omega) -> n_obs x n_obs complex Hermitian spectral
##             density matrix f(omega) (can include me_variance/(2*pi) on the
##             diagonal). f MUST be on the periodogram's scale, i.e.
##             E[I(omega)] ~ f(omega) with I = w w^H / (2*pi*T): that is
##             .whittle_spectral_density(...) / (2*pi), because the transfer-
##             function kernel returns H Sigma_e H^* = 2*pi*f.
##   freq_band -- numeric(2): [lo, hi] in radians; only sum over omega in band
##
## Returns a scalar (the Whittle log-likelihood, a real number).
##
## Formula (per Whittle 1953; multivariate form from Dunsmuir & Hannan 1976):
##   ll = sum_j w_j [ -log det f(omega_j) - tr(f(omega_j)^{-1} I(omega_j))
##                    - 2 * n_obs * log(2*pi) ]
##
## The sum runs over the POSITIVE Fourier frequencies j = 1..floor(T/2) only.
## Each ordinate 0 < omega_j < pi stands for the conjugate pair (omega_j,
## -omega_j) -- 2*n_obs real Gaussian dimensions -- so it carries weight
## w_j = 1. The Nyquist ordinate omega = pi (present iff T is even) is its own
## mirror (n_obs real dimensions) and carries w_j = 1/2. The constant
## -2*n_obs*log(2*pi) = -n_obs*log(2*pi) - log det(2*pi*I) per pair makes the
## level exact for white noise: sum_j w_j = (T-1)/2 and the likelihood equals
## the exact Gaussian density of the demeaned sample (frequency 0 is dropped).
## We use the REAL part of the trace (the imaginary part is zero for
## consistent spectral density estimates).

## debias:  logical — if TRUE and EI_list is provided, substitute EI_list[[j]]
##          for S_fn(omega[j]).  When FALSE, the S_fn path is used and
##          EI_list is ignored.
## EI_list: optional precomputed expected periodogram (list of J Hermitian
##          matrices from .whittle_compute_EI).  Ignored when debias=FALSE.
.whittle_loglik <- function(pdgm, S_fn, freq_band = c(0, pi),
                             debias = FALSE, EI_list = NULL) {
  omega   <- pdgm$omega
  I_list  <- pdgm$I
  n_obs   <- pdgm$n_obs
  J_total <- length(omega)

  ## When debiasing, EI_list must cover the full frequency grid (all J)
  ## so that subsetting by in_band is correct.  Checked here once.
  use_debias <- isTRUE(debias) && !is.null(EI_list)

  ## Select frequencies inside the band
  lo <- freq_band[1L]; hi <- freq_band[2L]
  in_band <- which(omega > lo & omega <= hi)

  if (length(in_band) == 0L)
    stop("whittle_loglik: no Fourier frequencies fall inside freq_band = [",
         lo, ", ", hi, "]. Widen the band or increase T.")

  ll       <- 0
  ll_const <- -2 * n_obs * log(2 * pi)   # per conjugate pair (weight 1)
  w_freq   <- .whittle_freq_weights(omega)

  for (j in in_band) {
    ## Spectral density matrix at this frequency:
    ##   debias=FALSE  -> model S(omega_j)  [complex Hermitian]
    ##   debias=TRUE   -> E[I(omega_j)]     [complex Hermitian for >= 2
    ##                    observables (quadrature spectrum); real for one]
    S <- if (use_debias) EI_list[[j]] else S_fn(omega[j])

    ## Exact complex Hermitian path — works in base R for any n_obs, for both
    ## S(omega_j) and E[I(omega_j)]. .eigen_hermitian_safe returns real
    ## eigenvalues for Hermitian S and avoids the zheev segfault under vecLib
    ## BLAS (see helper docs); a real symmetric S (one observable) passes
    ## through to eigen(symmetric=TRUE) unchanged.
    ev <- tryCatch(.eigen_hermitian_safe(S), error = function(e) NULL)
    if (is.null(ev)) return(-Inf)
    ## Clamp near-zero eigenvalues from roundoff: reject only when S is
    ## identically zero/negative (max(ev) <= 0).  A genuinely PD S whose
    ## smallest eigenvalue is < eps*||S|| due to floating-point error is
    ## clamped and accepted; this matches the tolerance a chol-with-jitter
    ## would allow.  Same rule applied to EI_j (PD up to roundoff).
    ev_max <- max(ev$values)
    if (ev_max <= 0) return(-Inf)
    ev_clamped <- pmax(ev$values, .Machine$double.eps * ev_max)
    log_det_S <- sum(log(ev_clamped))       # log|det S| = sum(log(lambda_k))
    ## Rebuild S_inv from clamped eigenvalues so loglik and inverse are
    ## consistent (V %*% diag(1/ev_clamped) %*% t(V)).
    V     <- ev$vectors
    S_inv <- V %*% diag(1 / ev_clamped, nrow = length(ev_clamped)) %*% Conj(t(V))

    I_j   <- I_list[[j]]                   # n_obs x n_obs Hermitian periodogram
    tr_SI <- Re(sum(diag(S_inv %*% I_j)))  # Im part is O(eps) by Hermitian product

    ll_j  <- w_freq[j] * (ll_const - log_det_S - tr_SI)
    if (!is.finite(ll_j)) return(-Inf)
    ll <- ll + ll_j
  }

  ll
}


## --------------------------------------------------------------------------
## 4.  LOG-POSTERIOR FACTORY  (parallel to make_log_posterior in posterior.R)
## --------------------------------------------------------------------------

## The Whittle frequency band: two finite numbers with 0 <= lo < hi <= pi
## (radians). One rule for make_log_posterior_whittle() and for an estimation
## spec's likelihood$freq_band (validate_spec()).
.whittle_freq_band_ok <- function(freq_band)
  is.numeric(freq_band) && length(freq_band) == 2L &&
    all(is.finite(freq_band)) && freq_band[1L] >= 0 &&
    freq_band[2L] <= pi && freq_band[1L] < freq_band[2L]

## THE default of the Whittle `debias` switch: make_log_posterior_whittle(),
## make_log_posterior(likelihood = "whittle"), make_posterior_grad() and
## every sampler-gradient site resolve through it (the exported
## make_posterior_grad() spells it literally for its Rd usage line; a test
## pins the two together). FALSE since review 2026-11-14 -- see the
## `debias` documentation of make_log_posterior() for the measurements.
.WHITTLE_DEBIAS_DEFAULT <- FALSE

## The debias setting a Whittle posterior closure was BUILT with (the
## "whittle_debias" attribute make_log_posterior_whittle() sets), else
## `extras$debias` (a spec's likelihood / mode extras), else the default. Every
## gradient built for an existing posterior reads it from here, so the value
## and the gradient differentiate the same likelihood.
.whittle_debias_resolve <- function(fn = NULL, extras = NULL) {
  d <- if (is.function(fn)) attr(fn, "whittle_debias", exact = TRUE)
  if (is.null(d)) d <- extras$debias
  if (is.null(d)) .WHITTLE_DEBIAS_DEFAULT else d
}

## make_posterior_grad() arguments a posterior closure was BUILT with beyond
## those every likelihood shares: the Whittle debias, the cumulant orders,
## weighting and solution order (attribute "grad_args"), the pruned order. A
## gradient built for an existing posterior passes all of them, so it
## differentiates that posterior and not one with the default settings.
.grad_args_of <- function(fn = NULL, extras = NULL) {
  a <- if (is.function(fn)) attr(fn, "grad_args", exact = TRUE)
  c(a[!vapply(a, is.null, logical(1))],
    list(debias = .whittle_debias_resolve(fn, extras)))
}

#' Create a Whittle-likelihood log-posterior evaluator
#'
#' Returns a closure \code{function(theta) -> list(logpost, loglik, logprior)}
#' that uses the Whittle (frequency-domain) likelihood instead of the Kalman
#' filter.
#'
#' @param model       dynhr_mod (from \code{parse_mod()})
#' @param data        Observation matrix (T x n_obs), columns = obs_vars
#' @param prior_spec  Prior specification data.frame
#' @param obs_vars    Character vector of observed variable names
#' @param compiled    dynhr_compiled (from \code{compile_model()})
#' @param me_variance Scalar measurement-error variance added to diag(S(omega))
#'   at every frequency. Whittle assumes stationarity, so only a
#'   time-invariant (scalar or per-observable diagonal) ME is supported.
#'   Passed as a scalar; applied uniformly across observables.
#' @param freq_band   Numeric(2): \code{c(lo, hi)} in radians. Only Fourier
#'   frequencies omega_j with \code{lo < omega_j <= hi} contribute to the
#'   Whittle log-likelihood. Default \code{c(0, pi)} uses the full spectrum.
#'   Use \code{whittle_business_cycle_band()} for the standard 6-32 quarter
#'   business-cycle band.
#' @param power Power-posterior (generalised-Bayes) tempering exponent
#'   \eqn{\zeta}. \code{NULL} (default) resolves the \code{power_posterior}
#'   option once, at factory time (see \code{.resolve_power_posterior}).
#' @param debias Logical; \code{FALSE} (default) the standard Whittle
#'   likelihood, \code{TRUE} the debiased one (expected periodogram in place
#'   of the spectral density). See \code{make_log_posterior()}. \code{TRUE}
#'   with two or more observables warns (class
#'   \code{dynhr_warning_whittle_debias}, once per run epoch).
#' @return function(theta) -> list(logpost, loglik, logprior), with attribute
#'   \code{"whittle_debias"} = the \code{debias} it was built with.
#' @noRd
make_log_posterior_whittle <- function(model, data, prior_spec, obs_vars,
                                        compiled, me_variance = 0,
                                        freq_band = c(0, pi),
                                        system_priors = NULL,
                                        debias = .WHITTLE_DEBIAS_DEFAULT,
                                        power = NULL) {
  if (!is.logical(debias) || length(debias) != 1L || is.na(debias))
    .dynhr_abort("make_log_posterior_whittle: `debias` must be TRUE or FALSE.",
                 class = "dynhr_error_invalid_argument")
  ## Resolve zeta ONCE here. It used to be re-read from the option store on
  ## EVERY evaluation, so a mid-run dynhr_set_options() silently changed the
  ## target distribution and a mirai daemon (own `.dynhr_opts`) used a
  ## different exponent than the host (see .resolve_power_posterior).
  power <- .resolve_power_posterior(power, "make_log_posterior_whittle")
  ## Guard: filter_tunes are a time-domain feature (they insert NA data at
  ## specific periods); the Whittle likelihood assumes a complete, stationary
  ## panel. Stop early with a clear message rather than silently wrong results.
  tunes <- model$filter_tunes$tunes
  if (!is.null(tunes) && is.data.frame(tunes) && nrow(tunes) > 0L)
    stop("make_log_posterior_whittle: model has filter_tunes. ",
         "filter_tunes are a time-domain feature incompatible with the ",
         "Whittle (frequency-domain) likelihood. ",
         "Use likelihood = \"gaussian\" instead.",
         call. = FALSE)

  ## Validate freq_band
  if (!.whittle_freq_band_ok(freq_band))
    stop("make_log_posterior_whittle: freq_band must be c(lo, hi) with ",
         "0 <= lo < hi <= pi.", call. = FALSE)

  ## Prepare data: T x n_obs matrix
  ## (rows are periods) by the package-wide rule -- names decide; an unnamed
  ## n_obs x T or square sample is refused rather than guessed from the shape
  ## (the old `nrow < ncol -> t()` read a short sample, T < n_obs, transposed).
  data <- .orient_time_matrix(data, obs_vars, "data",
                              "make_log_posterior_whittle")
  T_len <- nrow(data)
  n_obs <- length(obs_vars)

  ## Debiased Whittle with >= 2 observables: measured (review 2026-11-14) to
  ## give a posterior materially too narrow and loglik differences that drift
  ## from the exact ones as T grows. Warn once per run epoch at BUILD time.
  if (isTRUE(debias) && n_obs >= 2L)
    .dynhr_warn(
      "Whittle likelihood with debias = TRUE and ", n_obs, " observables: ",
      "the debiased (expected-periodogram) Whittle likelihood can make the ",
      "posterior materially too narrow, and understate log-likelihood ",
      "differences away from the mode, on persistent or strongly co-moving ",
      "multivariate models. Measured on rbc2shock (c, y): posterior sd of ",
      "rho_a 1.9-2.8x too small at T = 200 / 100 (standard Whittle 1.3x), and ",
      "the loglik difference to a distant parameter vector understated by ",
      "12-23% at T = 200-2000 (standard within 3.4%). debias = FALSE (the ",
      "default) is the standard Whittle likelihood.",
      once = TRUE, key = "whittle_debias_multivariate",
      class = "dynhr_warning_whittle_debias")

  ## Demean each observable (Whittle assumes zero mean / stationary data)
  data_col_idx <- match(obs_vars, colnames(data))
  if (any(is.na(data_col_idx)))
    stop("make_log_posterior_whittle: obs_vars not found in data columns.")
  Y_raw    <- data[, data_col_idx, drop = FALSE]
  col_means <- colMeans(Y_raw, na.rm = TRUE)
  Y_demeaned <- sweep(Y_raw, 2, col_means, "-")
  if (anyNA(Y_demeaned))
    stop("make_log_posterior_whittle: data contains NA after demeaning. ",
         "Whittle likelihood requires a complete, balanced panel. ",
         "Use likelihood = \"gaussian\" for missing-data support.",
         call. = FALSE)

  ## Pre-compute the periodogram once for this dataset (it does not depend on
  ## model parameters, only on the data).
  pdgm <- .whittle_periodogram(Y_demeaned)

  ## Cache system structure for fast repeated evaluation
  if (is.null(compiled$lead_lag_incidence) &&
      !is.null(compiled$model$lead_lag_incidence))
    compiled$lead_lag_incidence <- compiled$model$lead_lag_incidence

  ## Observable indices (used to slice ghx, ghu identically to kalman_filter)
  exo_names <- model$varexo_names

  ## Adapter over the shared closure builder (R/posterior-closure.R). Specific
  ## to this branch: the spectral-density assembly, the debiasing pre-compute
  ## and .whittle_loglik(). The stationarity guard is the shared "spectral"
  ## one -- the Whittle spectral density is undefined at a unit root, so
  ## unlike the gaussian path there is no diffuse escape hatch.
  lp <- .make_posterior_closure(
    model, data, prior_spec, obs_vars, compiled,
    loglik_fn = function(sol, params, ss, theta, me_floor_check, ...) {
      dr <- sol$dr
      ## Extract state-space matrices (same slicing as kalman_filter)
      state_idx <- dr$state_idx
      endo      <- dr$endo_names
      ghx       <- dr$ghx
      ghu       <- dr$ghu
      obs_idx   <- match(obs_vars, endo)
      if (any(is.na(obs_idx))) return(NULL)

      ## Construct dsge_ss at the Whittle boundary (timing = "lagged").
      ## Unpack to locals immediately — .whittle_spectral_density is a hot
      ## kernel that must not incur S3 dispatch per frequency. (Named
      ## `ss_mats`, not `ss`: `ss` is the builder's steady-state argument.)
      Sigma_e <- .get_shock_cov(model, exo_names, params)
      ss_mats <- new_dsge_ss(
        T_mat   = ghx[state_idx, , drop = FALSE],
        R_mat   = ghu[state_idx, , drop = FALSE],
        Z_mat   = ghx[obs_idx,   , drop = FALSE],
        D_mat   = ghu[obs_idx,   , drop = FALSE],
        Sigma_e = Sigma_e,
        timing  = "lagged"
      )
      TT <- ss_mats$T_mat; RR <- ss_mats$R_mat
      ZZ <- ss_mats$Z_mat; DD <- ss_mats$D_mat
      if (!.whittle_defined(TT, RR, ZZ, DD, Sigma_e, me_variance, dr))
        return(NULL)

      ## Build spectral-density function for this parameter draw. The kernel
      ## returns H Sigma_e H^* + me*I = 2*pi*f(omega); the periodogram
      ## I = w w^H / (2*pi*T) estimates f itself, so divide by 2*pi (the
      ## debiased E[I] below is already on the f scale via its 1/(2*pi)).
      me_var <- me_variance    # capture in closure
      S_fn   <- function(omega)
        .whittle_spectral_density(omega, TT, RR, ZZ, DD, Sigma_e, me_var) /
          (2 * pi)

      ## Debiased Whittle: precompute E[I(omega_j)] for all J frequencies.
      ## Re-computed every draw because TT, ZZ, Sigma_e (and hence P0) vary
      ## with theta.  Cost: O(T * n_state^2) for c(tau) + O(T * J * n_obs^2)
      ## for the Fejer sum — both negligible vs the steady-state solve.
      EI_list_draw <- if (isTRUE(debias)) {
        tryCatch({
          c_arr <- .whittle_compute_ctau(TT, RR, ZZ, DD, Sigma_e, T_len, me_var)
          .whittle_compute_EI(c_arr, pdgm$omega, T_len)
        }, error = function(e) .dynhr_reraise_bug(e, NULL))  # bug -> loud, not plain Whittle
      } else {
        NULL
      }

      ll <- tryCatch(
        .whittle_loglik(pdgm, S_fn, freq_band,
                        debias = isTRUE(debias) && !is.null(EI_list_draw),
                        EI_list = EI_list_draw),
        error = function(e) {
          ## Re-throw configuration errors (empty band) immediately; only
          ## swallow numerical errors from the spectral density evaluation.
          if (grepl("no Fourier frequencies", conditionMessage(e), fixed = TRUE))
            stop(e)
          .dynhr_reraise_bug(e, -Inf)
        }
      )
      if (!is.finite(ll)) return(NULL)
      list(loglik = ll, Sigma_e = Sigma_e)
    },
    power             = power,
    needs_me_floor    = FALSE,
    system_prior      = system_priors,
    system_prior_mode = "lp")
  ## Gradient builders read this (.whittle_debias_resolve) so they
  ## differentiate the likelihood this closure evaluates.
  attr(lp, "whittle_debias") <- debias
  lp
}


## --------------------------------------------------------------------------
## 5.  WHITTLE ANALYTIC GRADIENT
## --------------------------------------------------------------------------

## Compute d log-lik / d theta_j for the Whittle likelihood, given
## per-parameter solution derivatives and the periodogram + frequency grid.
##
## Arguments:
##   pdgm       -- periodogram list from .whittle_periodogram()
##   TT, RR, ZZ, DD, Sigma_e -- state-space matrices at the current theta
##   d_ss_list  -- named list; each element is a list with (some of):
##                   dTT, dRR, dZZ, dDD (solution-mover derivatives)
##                   dSigma_e            (shock-cov derivative, or NULL)
##                 NULL element signals "use FD" (skip analytic for that param).
##   freq_band  -- numeric(2): [lo, hi] in radians; must match the loglik band
##   me_variance -- closure constant (scalar); gradient w.r.t. it is zero
##
## Returns a named numeric vector of length == length(d_ss_list), one entry
## per parameter.  NULL slots return NA_real_ (caller should fall back to FD).
##
## Inner loop: per-frequency precompute (z, A, B = z*A^{-1}*RR, G=ZZ*B,
## H, S, eigen(S), S^{-1}) then per-parameter accumulate via
##   d ll / d theta_j = sum_{k in band} w_k Re[ -tr(Si dS) + tr(Si dS Si I) ]
## where dS = [dH Sigma_e H^H + H dSigma_e H^H + H Sigma_e dH^H] / (2*pi) and
## S = [H Sigma_e H^H + me*I] / (2*pi) is the spectral density on the
## periodogram's scale, and w_k = .whittle_freq_weights() (1, or 1/2 at
## Nyquist) -- exactly the derivative of .whittle_loglik().
## Si is the full complex inverse of the Hermitian spectral density matrix;
## I_j is the full complex Hermitian periodogram. Re() applied only at the
## final scalar — the imaginary part of tr(Si dS Si I) is O(eps) by Hermitian
## structure and serves as a numerical guard only.
##
## z-factor convention: z = exp(-i*omega), A = I - TT*z (matches loglik).
## freq_band edge semantics: omega > lo & omega <= hi (matches .whittle_loglik).
## debias:  logical (default FALSE: standard spectral-density path).
##          When TRUE, EI_list and dEI_list must be provided; the gradient is
##          then computed as d ll_debias / d theta_k using EI_j / dEI_j instead
##          of S_j / dS_j.  The formula is structurally identical (pass-through
##          theorem, verified to 1e-14 in the debiased-Whittle scout).
##
## EI_list:  list of J Hermitian n_obs x n_obs matrices (from
##           .whittle_compute_EI), indexed by full frequency grid j=1..J.
##           Ignored when debias=FALSE.
##
## dEI_per_param: named list (same names as d_ss_list), each element is a
##           list of J n_obs x n_obs dEI matrices from .whittle_compute_dEI.
##           Ignored when debias=FALSE.
.whittle_loglik_grad <- function(pdgm, TT, RR, ZZ, DD, Sigma_e,
                                  d_ss_list, freq_band = c(0, pi),
                                  me_variance = 0,
                                  debias = FALSE,
                                  EI_list = NULL,
                                  dEI_per_param = NULL) {
  omega   <- pdgm$omega
  I_list  <- pdgm$I
  n_state <- nrow(TT)
  n_obs   <- nrow(ZZ)
  n_exo   <- ncol(RR)
  np      <- length(d_ss_list)
  nm_all  <- names(d_ss_list)

  use_debias <- isTRUE(debias) && !is.null(EI_list) && !is.null(dEI_per_param)

  ## Same band mask as .whittle_loglik (strict-left-open, closed-right)
  lo <- freq_band[1L]; hi <- freq_band[2L]
  in_band <- which(omega > lo & omega <= hi)

  ## Zero-matrices for missing derivative slots
  zero_TT <- matrix(0, n_state, n_state)
  zero_RR <- matrix(0, n_state, n_exo)
  zero_ZZ <- matrix(0, n_obs, n_state)
  zero_DD <- matrix(0, n_obs, n_exo)
  zero_Se <- matrix(0, n_exo, n_exo)

  grad     <- setNames(rep(0, np), nm_all)
  na_slots <- vapply(d_ss_list, is.null, logical(1))
  grad[na_slots] <- NA_real_

  ## Skip entirely if all slots are NULL (no analytic contribution)
  active <- which(!na_slots)
  if (length(active) == 0L || length(in_band) == 0L) return(grad)

  ## Extract derivative arrays once for all parameters
  dTT_arr <- lapply(d_ss_list, function(d) if (!is.null(d)) d$dTT  %||% zero_TT else NULL)
  dRR_arr <- lapply(d_ss_list, function(d) if (!is.null(d)) d$dRR  %||% zero_RR else NULL)
  dZZ_arr <- lapply(d_ss_list, function(d) if (!is.null(d)) d$dZZ  %||% zero_ZZ else NULL)
  dDD_arr <- lapply(d_ss_list, function(d) if (!is.null(d)) d$dDD  %||% zero_DD else NULL)
  dSe_arr <- lapply(d_ss_list, function(d) if (!is.null(d)) d$dSigma_e %||% zero_Se else NULL)

  n_skipped <- 0L
  w_freq    <- .whittle_freq_weights(omega)   # same weights as .whittle_loglik

  ## -----------------------------------------------------------------------
  ## DEBIASED PATH: use precomputed EI_list and dEI_per_param
  ## -----------------------------------------------------------------------
  if (use_debias) {
    for (j in in_band) {
      EI_j <- EI_list[[j]]                  ## Hermitian n_obs x n_obs
      I_j  <- I_list[[j]]

      ev_j <- tryCatch(.eigen_hermitian_safe(EI_j), error = function(e) NULL)
      if (is.null(ev_j)) next
      ev_max_j <- max(ev_j$values)
      if (ev_max_j <= 0) next
      ev_clamped_j <- pmax(ev_j$values, .Machine$double.eps * ev_max_j)
      V_j   <- ev_j$vectors
      ## Conj(t()): EI_j is complex Hermitian when the model has a quadrature
      ## (lead-lag) cross-spectrum; for a real EI_j Conj is a no-op.
      EIi_j <- V_j %*% diag(1 / ev_clamped_j, nrow = length(ev_clamped_j)) %*%
        Conj(t(V_j))

      ## Per-parameter: grad += w_j Re[-tr(EIi dEI) + tr(EIi dEI EIi I)]
      for (k in active) {
        dEI_k_j <- dEI_per_param[[nm_all[k]]][[j]]   ## by NAME; Hermitian n_obs x n_obs
        EIi_dEI <- EIi_j %*% dEI_k_j
        grad[k]  <- grad[k] + w_freq[j] *
          Re(-sum(diag(EIi_dEI)) +
              sum(diag(EIi_dEI %*% (EIi_j %*% I_j))))
      }
    }

    if (n_skipped > 0L)
      .dynhr_warn(sprintf(
        ".whittle_loglik_grad: skipped %d near-singular-EI frequency(ies).",
        n_skipped), call. = FALSE)

    return(grad)
  }

  ## -----------------------------------------------------------------------
  ## STANDARD PATH (debias=FALSE)
  ## -----------------------------------------------------------------------
  inv2pi <- 1 / (2 * pi)   # kernel H Se H^* = 2*pi*f; I estimates f
  for (j in in_band) {
    om_j <- omega[j]
    z_j  <- exp(-1i * om_j)

    ## A = I - TT*z (same as .whittle_spectral_density line 99)
    A_j     <- diag(n_state) - TT * z_j
    rcond_A <- rcond(A_j)

    if (!is.finite(rcond_A) || rcond_A <= .Machine$double.eps * 1e4) {
      ## Near-unit-root at this frequency: skip gradient contribution.
      ## The spectral_radius >= 1 guard in the log-posterior already rejects
      ## unit-root draws, so this branch is self-limiting in live MCMC.
      n_skipped <- n_skipped + 1L
      next
    }

    ## B_j = z * A^{-1} * RR  (n_state x n_exo; the H computation uses z*B_raw)
    B_j <- z_j * solve(A_j, RR)
    ## G_j = ZZ * B_j  (n_obs x n_exo), H_j = G_j + DD
    G_j <- ZZ %*% B_j
    H_j <- G_j + DD

    ## S_j = [H_j Sigma_e H_j^H (+ me_variance * I)] / (2*pi)  (= f(omega_j),
    ## the same scale .whittle_loglik's S_fn uses)
    S_j <- H_j %*% Sigma_e %*% Conj(t(H_j))
    if (me_variance > 0) S_j <- S_j + me_variance * diag(n_obs)
    S_j <- S_j * inv2pi

    ## Exact complex Hermitian path — consistent with .whittle_loglik.
    ## Clamp near-zero eigenvalues (same rule as in .whittle_loglik) so that
    ## loglik and gradient are built from the same clamped spectral density.
    ev_j <- tryCatch(.eigen_hermitian_safe(S_j), error = function(e) NULL)
    if (is.null(ev_j)) next
    ev_max_j <- max(ev_j$values)
    if (ev_max_j <= 0) next   # identically zero / negative — skip frequency
    ev_clamped_j <- pmax(ev_j$values, .Machine$double.eps * ev_max_j)
    V_j  <- ev_j$vectors
    Si_j <- V_j %*% diag(1 / ev_clamped_j, nrow = length(ev_clamped_j)) %*% Conj(t(V_j))

    I_j <- I_list[[j]]                 # n_obs x n_obs full complex Hermitian periodogram

    ## Per-parameter inner loop
    for (k in active) {
      dTT_k <- dTT_arr[[k]]
      dRR_k <- dRR_arr[[k]]
      dZZ_k <- dZZ_arr[[k]]
      dDD_k <- dDD_arr[[k]]
      dSe_k <- dSe_arr[[k]]

      ## dH_k from the reference derivation:
      ##   dH = dZZ * (z*B_raw) + ZZ * z * A^{-1} * (dTT * z * B_raw + dRR) + dDD
      ## With B_j = z * B_raw, so z * B_raw = B_j and B_raw = B_j / z:
      ##   inner = dTT * B_j + dRR_k   [note: dTT*z*B_raw = dTT*B_j]
      inner_k <- dTT_k %*% B_j + dRR_k   # n_state x n_exo
      dG_k    <- dZZ_k %*% B_j + ZZ %*% (z_j * solve(A_j, inner_k))
      dH_k    <- dG_k + dDD_k

      ## dS_k = [dH Sigma_e H^H + H dSigma_e H^H + H Sigma_e dH^H] / (2*pi)
      dS_k <- (dH_k %*% Sigma_e  %*% Conj(t(H_j)) +
               H_j  %*% dSe_k    %*% Conj(t(H_j)) +
               H_j  %*% Sigma_e  %*% Conj(t(dH_k))) * inv2pi

      ## Exact gradient formula (from ll_j = w_j [-log det S - tr(S^{-1} I)]):
      ##   d ll / d theta_k = w_j Re[ -tr(S^{-1} dS_k) + tr(S^{-1} dS_k S^{-1} I_j) ]
      ## Si_j is complex (from solve(S_j)); dS_k is complex; I_j is full complex.
      ## Re() applied only at the final scalar — the imaginary part of the trace
      ## is O(eps) for Hermitian-structured matrices, so Re() is a numerical guard.
      SidS    <- Si_j %*% dS_k          # complex n x n
      grad[k] <- grad[k] + w_freq[j] *
        Re(-sum(diag(SidS)) +
            sum(diag(SidS %*% (Si_j %*% I_j))))
    }
  }

  if (n_skipped > 0L)
    .dynhr_warn(sprintf(paste0(
      ".whittle_loglik_grad: skipped %d near-singular-A frequency(ies); ",
      "gradient contribution set to zero for those frequencies."),
      n_skipped), call. = FALSE)

  grad
}


## --------------------------------------------------------------------------
## 6.  CONVENIENCE: BUSINESS-CYCLE BAND
## --------------------------------------------------------------------------

#' Business-cycle frequency band for the Whittle likelihood
#'
#' Returns \code{c(lo, hi)} in radians corresponding to periodicities between
#' \code{period_lo} and \code{period_hi} periods per unit time.  For quarterly
#' data the conventional business-cycle band is 6 to 32 quarters.
#'
#' @param period_lo Minimum periodicity (shortest cycles), default 6.
#' @param period_hi Maximum periodicity (longest cycles), default 32.
#' @return Numeric vector \code{c(lo, hi)} in radians, suitable for the
#'   \code{freq_band} argument of \code{make_log_posterior()} and
#'   \code{run_mode_finding()}.
#' @examples
#' ## Business cycle (6--32 quarters)
#' whittle_business_cycle_band()          # c(0.196, 1.047)
#' ## Annual-to-medium cycles (4--20 years = 16--80 quarters)
#' whittle_business_cycle_band(16, 80)
#' @export
whittle_business_cycle_band <- function(period_lo = 6, period_hi = 32) {
  if (period_lo <= 0 || period_hi <= period_lo)
    stop("whittle_business_cycle_band: need 0 < period_lo < period_hi.")
  ## omega = 2*pi / period; shorter period = higher frequency
  c(lo = 2 * pi / period_hi, hi = 2 * pi / period_lo)
}
