## R/obc-sep.R
## --------------------------------------------------------------------------
## Stochastic Extended Path (SEP) OBC simulation for nonlinear DSGE models.
##
## Provides:
##   sep_gauss_hermite()  -- univariate Gauss-Hermite nodes / weights
##   sep_quadrature()     -- multi-shock quadrature grid (tensor product or
##                           pruned sparse)
##   simulate_sep()       -- SEP IRF / simulation driver
##
## ALGORITHM
##   For a given initial shock eps_1 and state y_0:
##   1. Draw scenarios for the future shocks eps_2, ..., eps_T, independent
##      over periods, with covariance Sigma_e within a period.
##   2. For each scenario solve the perfect-foresight path Y^{(q)} with
##      pf_newton_solve().
##   3. Report sum_q w_q * (Y_t^{(q)} - y_ss).
##
##   Scenarios: by default a deterministic low-discrepancy sample of whole
##   paths, antithetic and scaled so that the sample second moments of the
##   shocks are exact; with `order = k`, a product Gauss-Hermite tree over the
##   first k future periods and zero shocks after.
##
##   LIMITATION: every scenario is solved under perfect foresight of its own
##   future shocks. The average is exact for linear models and for functions
##   of the states of a backward-looking block; in forward-looking equations
##   decisions at t are not restricted to information at t, so Jensen and
##   precautionary effects there are approximated. Terminal condition: y_ss.
##
## References:
##   Adjemian & Juillard (2025), "Stochastic Extended Path", manuscript.
##   Judd (1992), Numerical Methods in Economics, Ch. 7 (Gaussian quadrature).
## --------------------------------------------------------------------------


# =============================================================================
# Quadrature
# =============================================================================

#' Gauss-Hermite nodes and weights for standard normal integration
#'
#' Returns n-point Gauss-Hermite quadrature for N(0,1): approximates
#'   integral_{-inf}^{inf} f(x) phi(x) dx  ≈  sum_k w_k * f(x_k)
#' where phi is the standard normal density.
#'
#' @param n Integer: number of quadrature points (1 or more)
#' @return List with $nodes (length-n) and $weights (length-n, sum to 1).
#' @noRd
sep_gauss_hermite <- function(n = 5L) {
  n <- as.integer(n)
  if (length(n) != 1L || is.na(n) || n < 1L)
    .dynhr_abort("sep_gauss_hermite: `n` must be a positive integer.",
                 class = "dynhr_error_input")
  if (n == 1L) return(list(nodes = 0, weights = 1))
  ## Golub-Welsch for the weight phi(x): the Jacobi matrix of the Hermite
  ## polynomials He_k has off-diagonal sqrt(k)
  J <- matrix(0, n, n)
  off <- cbind(seq_len(n - 1L), seq_len(n - 1L) + 1L)
  J[off] <- sqrt(seq_len(n - 1L))
  J[off[, 2:1, drop = FALSE]] <- sqrt(seq_len(n - 1L))
  e <- eigen(J, symmetric = TRUE)
  o <- order(e$values)
  x <- e$values[o]
  w <- e$vectors[1L, o]^2
  list(nodes = (x - rev(x)) / 2, weights = (w + rev(w)) / (2 * sum(w)))
}


#' Build tensor-product quadrature grid for n_exo independent N(0,1) shocks
#'
#' @param n_exo    Number of independent shock dimensions
#' @param n_pts    Quadrature points per dimension (default 5)
#' @param std      Vector of shock standard deviations (length n_exo).
#'                 Each node is scaled by the corresponding std.
#' @return List with $nodes (Q × n_exo) and $weights (length Q, sum to 1).
#' @noRd
sep_quadrature <- function(n_exo, n_pts = 5L, std = rep(1, n_exo)) {
  gh   <- sep_gauss_hermite(n_pts)
  nd1  <- gh$nodes
  wt1  <- gh$weights

  if (n_exo == 1L) {
    return(list(
      nodes   = matrix(nd1 * std[1], ncol = 1),
      weights = wt1
    ))
  }

  # Tensor product: all combinations of 1D nodes
  idx <- as.matrix(do.call(expand.grid, replicate(n_exo, seq_len(n_pts), simplify = FALSE)))
  Q   <- nrow(idx)
  nodes   <- matrix(0, nrow = Q, ncol = n_exo)
  weights <- numeric(Q)

  for (q in seq_len(Q)) {
    w <- 1
    for (j in seq_len(n_exo)) {
      nodes[q, j]  <- nd1[idx[q, j]] * std[j]
      w            <- w * wt1[idx[q, j]]
    }
    weights[q] <- w
  }

  list(nodes = nodes, weights = weights)
}


# =============================================================================
# Low-discrepancy sample of standard normal vectors
# =============================================================================

#' First n primes
#' @noRd
.sep_primes <- function(n) {
  limit <- max(15L, ceiling(n * (log(n + 1) + log(log(n + 3)) + 1)))
  is_p <- rep(TRUE, limit)
  is_p[1L] <- FALSE
  for (p in 2:floor(sqrt(limit)))
    if (is_p[p]) is_p[seq(p * p, limit, by = p)] <- FALSE
  which(is_p)[seq_len(n)]
}

#' Antithetic Richtmyer sample with exact first and second moments
#'
#' @param n_half Number of points before the antithetic copies (> d)
#' @param d      Dimension
#' @return (2 n_half) x d matrix; its columns have mean 0 and crossproduct / n
#'   equal to the identity
#' @noRd
.sep_path_sample <- function(n_half, d) {
  u <- outer(seq_len(n_half), sqrt(.sep_primes(d)))
  z <- stats::qnorm(u - floor(u))
  z <- z %*% backsolve(chol(crossprod(z) / n_half), diag(d))
  rbind(z, -z)
}


# =============================================================================
# SEP driver
# =============================================================================

#' Simulate IRFs via Stochastic Extended Path (SEP)
#'
#' Computes the expected impulse response E[y_t - y_ss | y_0, eps_1] for a
#' nonlinear DSGE model with optional occasionally-binding constraints.
#' Unlike perturbation-based OBC solvers, this operates on the full nonlinear
#' dynamic residuals and does NOT require model(linear).
#'
#' The shocks of periods 2 to \code{horizon} are independent over time with
#' the model's covariance \code{Sigma_e} (correlations included) at
#' \code{params}. Each scenario is solved as a perfect-foresight path and the
#' paths are averaged. With \code{order = NULL} (default) the scenarios are a
#' deterministic low-discrepancy sample of whole shock paths, antithetic and
#' with exact second moments, \code{n_paths} of them. With
#' \code{order = k} the shocks of the first k future periods (2 to k + 1) form
#' a Gauss-Hermite tree with \code{n_quad} points per shock and period, and
#' later shocks are zero (uncertainty after period k + 1 is left out).
#'
#' What both leave out: a scenario is solved knowing its own future shocks, so
#' the average is exact for linear models and for backward-looking blocks, but
#' Jensen and precautionary effects in forward-looking equations are only
#' approximated.
#'
#' @param compiled   dynhr_compiled from compile_model().
#' @param y0         Named numeric: initial state (y at t=0). Usually y_ss.
#' @param y_ss       Named numeric: steady state (used as terminal condition).
#' @param params     Named numeric parameter vector.
#' @param shock_var  Name of the shock variable (must be in varexo_names).
#' @param shock_size Scalar: size of the initial impulse for shock_var at t=1.
#' @param horizon    Integer: IRF horizon T (default 20).
#' @param n_quad     Integer: quadrature points per shock and period (default
#'   5); used with \code{order}. \code{n_quad = 1} sets every future shock to
#'   zero (the perfect-foresight IRF).
#' @param obc_specs  List of OBC specs from obc_parse_tags() (empty = no OBCs).
#' @param order      NULL (default): sample whole future paths. A positive
#'   integer: Gauss-Hermite tree over the first \code{order} future periods.
#' @param n_paths    Number of sampled paths when \code{order} is NULL (default
#'   200; raised to four times the number of future shocks if smaller).
#' @param ...        Additional arguments passed to pf_newton_solve().
#' @return Data frame with columns: period (1..T), variable name columns
#'   (IRF in deviation from y_ss). Attribute \code{"converged"}: FALSE (with a
#'   warning) if any scenario did not converge.
#' @export
simulate_sep <- function(compiled,
                         y0,
                         y_ss,
                         params,
                         shock_var,
                         shock_size = 1,
                         horizon    = 20L,
                         n_quad     = 5L,
                         obc_specs  = list(),
                         order      = NULL,
                         n_paths    = 200L,
                         ...) {

  dyn    <- compiled$dynamic
  exo    <- dyn$exo_names
  n_exo  <- length(exo)
  T      <- as.integer(horizon)

  if (!shock_var %in% exo) stop(sprintf(
    "simulate_sep: shock_var '%s' not in varexo_names.", shock_var))
  if (is.null(order) && !missing(n_quad) && n_quad != 1)
    .dynhr_warn("simulate_sep: `n_quad` is used only with `order`; with ",
                "order = NULL the future paths are sampled (`n_paths`).",
                once = TRUE, key = "sep:n_quad")

  ## Future shocks: eps = L z with z independent standard normals; a shock
  ## with zero variance takes no dimension
  L <- .sigma_e_chol_lower(.get_shock_cov(compiled$model, exo, params))
  L <- L[, colSums(abs(L)) > 0, drop = FALSE]
  r <- ncol(L)
  n_future <- T - 1L

  ## Z: one scenario per row, the (period, factor) entries period by period
  ## n_quad = 1: the one-point rule, i.e. no future shocks
  if (r == 0L || n_future == 0L || n_quad == 1) {
    n_branch <- 0L
    Z <- matrix(0, 1L, 0L)
    w <- 1
  } else if (is.null(order)) {
    n_branch <- n_future
    d <- r * n_future
    n_half <- max(as.integer(ceiling(n_paths / 2)), 2L * d)
    Z <- .sep_path_sample(n_half, d)
    w <- rep(1 / nrow(Z), nrow(Z))
  } else {
    if (length(order) != 1L || !is.finite(order) || order < 1)
      .dynhr_abort("simulate_sep: `order` must be NULL or a positive integer.",
                   class = "dynhr_error_input")
    n_branch <- min(as.integer(order), n_future)
    if (n_quad^(r * n_branch) > 1e5)
      .dynhr_abort("simulate_sep: the tree has n_quad^(shocks * order) = ",
                   n_quad, "^", r * n_branch, " scenarios; lower `n_quad` or ",
                   "`order`, or use order = NULL.", class = "dynhr_error_input")
    quad <- sep_quadrature(r * n_branch, n_pts = n_quad)
    Z <- quad$nodes
    w <- quad$weights
  }

  irf_sum <- matrix(0, nrow = T, ncol = length(dyn$endo_names))
  colnames(irf_sum) <- dyn$endo_names

  n_fail <- 0L
  for (q in seq_len(nrow(Z))) {
    shock_path <- matrix(0, nrow = T, ncol = n_exo,
                         dimnames = list(NULL, exo))
    shock_path[1L, shock_var] <- shock_size
    if (n_branch > 0L)
      shock_path[1L + seq_len(n_branch), ] <-
        matrix(Z[q, ], nrow = n_branch, byrow = TRUE) %*% t(L)

    pf <- .pf_quiet_noconv(pf_newton_solve(compiled, y0, y_ss, shock_path,
                                           params, obc_specs = obc_specs, ...))
    if (!pf$converged) n_fail <- n_fail + 1L

    irf_sum <- irf_sum + w[q] * pf$irf
  }
  if (n_fail > 0L)
    .dynhr_warn("simulate_sep: ", n_fail, " of ", nrow(Z), " scenarios did ",
                "not converge; the average includes paths that do not solve ",
                "the model.", class = "dynhr_warning_pf_noconv")

  # Return as data frame
  df <- as.data.frame(irf_sum)
  df$period <- seq_len(T)
  out <- df[, c("period", dyn$endo_names)]
  attr(out, "converged") <- n_fail == 0L
  out
}
