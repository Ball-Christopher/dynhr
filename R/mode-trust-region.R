## R/mode-trust-region.R
## --------------------------------------------------------------------------
## Trust-region Newton optimizer (Nocedal & Wright, Algorithms 4.1 + dogleg
## 4.3) with a positive-definite Hessian modification.  A deterministic
## workhorse for when gradients and Hessians are available (dynhr has analytic
## adjoint gradients/Hessians), complementing the stochastic/global mode
## finders (CMA-ES, JADE) and the quasi-Newton newrat/csminwel default.
##
## MINIMIZES fn.  To find a posterior MODE, pass the NEGATIVE log posterior
## (and its negative gradient/Hessian); see the example.
##
## This is a self-contained leaf optimizer: it is not threaded into the parallel
## run_mode_finding() dispatch (that is a possible follow-up), so it cannot
## introduce a silent fidelity fallback elsewhere.
## --------------------------------------------------------------------------


#' Positive-definite modification of a symmetric matrix (eigenvalue clamp)
#'
#' Returns \code{B} with its eigenvalues clamped to at least \code{tau} times
#' the largest eigenvalue (and at least \code{tau} in absolute terms), so the
#' trust-region model is strictly convex and the Newton step well-defined even
#' when the true Hessian is indefinite.
#'
#' @param B Symmetric numeric matrix.
#' @param tau Relative floor for eigenvalues (default 1e-8).
#' @return A symmetric positive-definite matrix.
#' @keywords internal
.tr_modify_pd <- function(B, tau = 1e-8) {
  B <- (B + t(B)) / 2
   e <- eigen(B, symmetric = TRUE)
  floor_val <- max(tau, tau * max(abs(e$values)))
  d <- pmax(e$values, floor_val)
  e$vectors %*% (d * t(e$vectors))
}


#' Dogleg trust-region subproblem step
#'
#' Approximately minimizes the quadratic model \eqn{g'p + 0.5 p'B p} subject to
#' \eqn{\|p\| \le \Delta} using the dogleg path between the Cauchy point and the
#' (PD) Newton step.
#'
#' @param g Gradient vector.
#' @param B Positive-definite model Hessian.
#' @param delta Trust-region radius.
#' @return The step vector \code{p}.
#' @keywords internal
.tr_dogleg <- function(g, B, delta) {
  ## Full Newton step.
  pN <- tryCatch(-solve(B, g), error = function(e) rep(NA_real_, length(g)))
  if (all(is.finite(pN)) && sqrt(sum(pN^2)) <= delta) return(pN)

  ## Cauchy (steepest-descent) step.
  gBg <- as.numeric(t(g) %*% B %*% g)
  gg  <- sum(g^2)
  if (gBg <= 0) {                       # shouldn't happen for PD B, but guard
    return(-delta * g / sqrt(gg))
  }
  pU <- -(gg / gBg) * g                 # unconstrained Cauchy minimizer
  if (sqrt(sum(pU^2)) >= delta)         # Cauchy point outside -> scale to bound
    return(-delta * g / sqrt(gg))

  if (!all(is.finite(pN)))              # no usable Newton step -> Cauchy
    return(pU)

  ## Dogleg: find tau in [0,1] s.t. ||pU + tau (pN - pU)|| = delta.
  d <- pN - pU
  a <- sum(d^2); b <- 2 * sum(pU * d); c <- sum(pU^2) - delta^2
  tau <- (-b + sqrt(max(b^2 - 4 * a * c, 0))) / (2 * a)
  pU + tau * d
}


#' Trust-region Newton minimizer
#'
#' Minimizes \code{fn} from \code{x0} using a dogleg trust-region method with a
#' positive-definite Hessian modification.
#'
#' @param fn Objective function to MINIMIZE: \code{fn(x, ...)} returns a scalar.
#' @param x0 Numeric starting vector.
#' @param gr Optional gradient \code{gr(x, ...)}; if \code{NULL}, a central
#'   finite-difference gradient is used.
#' @param he Optional Hessian \code{he(x, ...)}; if \code{NULL}, a
#'   finite-difference Hessian (via \code{numDeriv} if available) is used.
#' @param control List of tuning parameters: \code{delta0} (initial radius, 1),
#'   \code{delta_max} (max radius, 1e3), \code{eta} (acceptance threshold, 0.1),
#'   \code{tol_g} (gradient-norm tolerance, 1e-8), \code{tol_step} (step
#'   tolerance, 1e-12), \code{maxit} (500), \code{verbose} (FALSE).
#' @param ... Passed to \code{fn}/\code{gr}/\code{he}.
#'
#' @return A list with \code{par}, \code{value}, \code{gradient},
#'   \code{hessian}, \code{iterations}, \code{converged}, \code{delta}, and
#'   \code{convergence_message}.
#'
#' @examples
#' ## Rosenbrock (non-convex): converges to (1, 1).
#' f <- function(x) (1 - x[1])^2 + 100 * (x[2] - x[1]^2)^2
#' fit <- mode_trust_region(f, x0 = c(-1.2, 1))
#' fit$par
#'
#' \dontrun{
#' ## Posterior mode: minimize the NEGATIVE log posterior.
#' lp  <- make_log_posterior(...)
#' fit <- mode_trust_region(function(t) -lp(t), x0 = theta_init)
#' }
#' @export
mode_trust_region <- function(fn, x0, gr = NULL, he = NULL,
                              control = list(), ...) {
  ctrl <- utils::modifyList(list(
    delta0 = 1, delta_max = 1e3, eta = 0.1,
    tol_g = 1e-8, tol_step = 1e-12, maxit = 500L, verbose = FALSE), control)

  grad_fn <- if (!is.null(gr)) function(x) gr(x, ...) else function(x)
    .tr_num_grad(fn, x, ...)
  hess_fn <- if (!is.null(he)) function(x) he(x, ...) else function(x) {
    if (requireNamespace("numDeriv", quietly = TRUE)) {
      ## numDeriv evaluates x first, so a PSKF objective's pruning selection
      ## is recorded there and replayed at every stencil point
      fr <- .pskf_freeze_open()
      on.exit(.pskf_freeze_close(fr), add = TRUE)
      numDeriv::hessian(.pskf_freeze_wrap(function(z) fn(z, ...)), x)
    } else .tr_num_hess(fn, x, ...)
  }

  ## A finite-difference stencil that leaves the region where fn is defined
  ## gives a non-finite curvature: take the smaller-step stencil, and steepest
  ## descent (identity, radius-controlled) if that leaves it too.
  safe_hess <- function(x) {
    H <- hess_fn(x)
    if (!all(is.finite(H)) && is.null(he)) H <- .tr_num_hess(fn, x, ...)
    if (!all(is.finite(H))) H <- diag(length(x))
    H
  }

  x  <- x0
  fx <- fn(x, ...)
  if (!is.finite(fx))
    stop("mode_trust_region: the objective is not finite at `x0`.")
  g  <- grad_fn(x)
  delta <- ctrl$delta0
  converged <- FALSE
  msg <- "maxit reached"
  it <- 0L

  for (it in seq_len(ctrl$maxit)) {
    if (sqrt(sum(g^2)) < ctrl$tol_g) {
      converged <- TRUE; msg <- "gradient tolerance"; break
    }
    B  <- .tr_modify_pd(safe_hess(x))
    p  <- .tr_dogleg(g, B, delta)
    np <- sqrt(sum(p^2))

    pred_red <- -(sum(g * p) + 0.5 * as.numeric(t(p) %*% B %*% p))
    fx_new   <- fn(x + p, ...)
    ## an undefined trial point is rejected and shrinks the radius
    if (!is.finite(fx_new)) fx_new <- Inf
    act_red  <- fx - fx_new
    rho <- if (pred_red > 0) act_red / pred_red else -Inf

    ## Radius update.
    if (rho < 0.25) {
      delta <- 0.25 * delta
    } else if (rho > 0.75 && np >= 0.99 * delta) {
      delta <- min(2 * delta, ctrl$delta_max)
    }
    ## Accept / reject.
    if (rho > ctrl$eta) {
      x <- x + p; fx <- fx_new; g <- grad_fn(x)
    }
    if (ctrl$verbose)
      .dynhr_cat(sprintf("  it %d: f=%.8g |g|=%.3e delta=%.3e rho=%.3f\n",
                  it, fx, sqrt(sum(g^2)), delta, rho))
    if (np < ctrl$tol_step && rho > ctrl$eta) {
      converged <- TRUE; msg <- "step tolerance"; break
    }
  }

  list(par = x, value = fx, gradient = g, hessian = safe_hess(x),
       iterations = it, converged = converged, delta = delta,
       convergence_message = msg)
}


#' Central finite-difference gradient (fallback)
#' @keywords internal
.tr_num_grad <- function(fn, x, ..., h = 1e-6) {
  n <- length(x); g <- numeric(n)
  ## A PSKF objective is differenced on the pruning selection made at x
  ## (.pskf_freeze_open, R/pskf-likelihood.R): the first stencil point
  ## records, and .pskf_freeze_anchor re-records at x (re-evaluating that
  ## point only if x selects differently). No effect without a PSKF filter.
  fr <- .pskf_freeze_open()
  on.exit(.pskf_freeze_close(fr), add = TRUE)
  fz <- .pskf_freeze_wrap(fn)
  for (i in seq_len(n)) {
    step <- h * max(1, abs(x[i]))
    xp <- x; xm <- x; xp[i] <- xp[i] + step; xm[i] <- xm[i] - step
    fp <- fz(xp, ...)
    if (i == 1L && .pskf_freeze_anchor(function(z) fz(z, ...), x))
      fp <- fz(xp, ...)
    fm <- fz(xm, ...)
    g[i] <- (fp - fm) / (2 * step)
    ## one side undefined: difference towards the other
    if (!is.finite(g[i])) {
      f0 <- fz(x, ...)
      g[i] <- if (is.finite(fp)) (fp - f0) / step
              else if (is.finite(fm)) (f0 - fm) / step
              else 0
    }
  }
  g
}


#' Finite-difference Hessian (fallback when numDeriv is unavailable)
#' @keywords internal
.tr_num_hess <- function(fn, x, ..., h = 1e-4) {
  n <- length(x); H <- matrix(0, n, n)
  ## frozen PSKF selection, anchored at x as in .tr_num_grad
  fr <- .pskf_freeze_open()
  on.exit(.pskf_freeze_close(fr), add = TRUE)
  fz <- .pskf_freeze_wrap(fn)
  for (i in seq_len(n)) for (j in i:n) {
    hi <- h * max(1, abs(x[i])); hj <- h * max(1, abs(x[j]))
    xpp <- x; xpp[i] <- xpp[i] + hi; xpp[j] <- xpp[j] + hj
    xpm <- x; xpm[i] <- xpm[i] + hi; xpm[j] <- xpm[j] - hj
    xmp <- x; xmp[i] <- xmp[i] - hi; xmp[j] <- xmp[j] + hj
    xmm <- x; xmm[i] <- xmm[i] - hi; xmm[j] <- xmm[j] - hj
    fpp <- fz(xpp, ...)
    if (i == 1L && j == 1L && .pskf_freeze_anchor(function(z) fz(z, ...), x))
      fpp <- fz(xpp, ...)
    H[i, j] <- (fpp - fz(xpm, ...) - fz(xmp, ...) + fz(xmm, ...)) /
      (4 * hi * hj)
    H[j, i] <- H[i, j]
  }
  H
}
