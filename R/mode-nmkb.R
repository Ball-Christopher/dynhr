## R/mode-nmkb.R
## --------------------------------------------------------------------------
## Phase-2 split from estimate-monolith.R.
##
## nmkb_optimize() -- Nelder-Mead with box constraints (dfoptim::nmkb)
## --------------------------------------------------------------------------

## One parameter, in dfoptim's return shape: golden section / parabolic
## search over a finite range (keeping the start if that is better), else
## L-BFGS-B from the start.
.nmkb_univariate <- function(par, fn, lower, upper, tol) {
  count <- new.env(parent = emptyenv())
  count$evals <- 0L
  f <- function(x) {
    count$evals <- count$evals + 1L
    fn(x)
  }
  if (is.finite(lower) && is.finite(upper)) {
    o <- stats::optimize(f, c(lower, upper), tol = tol)
    x <- o$minimum
    v <- o$objective
    conv <- 0L
  } else {
    o <- stats::optim(par, f, method = "L-BFGS-B", lower = lower,
                      upper = upper)
    x <- o$par
    v <- o$value
    conv <- o$convergence
  }
  f_start <- f(par)
  if (f_start < v) {
    x <- par
    v <- f_start
  }
  list(par = unname(x), value = v, convergence = conv, feval = count$evals,
       message = "one parameter: univariate search")
}


#' Nelder-Mead mode finder with box constraints
#'
#' @param fn         Objective to MINIMISE (return scalar numeric)
#' @param par        Named starting vector
#' @param lower,upper  Box bounds (scalar or vector)
#' @param max_iter   Function-evaluation budget (dfoptim's maxfeval)
#' @param tol        Convergence tolerance
#' @param verbose    Print progress messages
#' @return list(par, value, convergence, iterations, message)
#' @noRd
nmkb_optimize <- function(fn, par, lower = -Inf, upper = Inf,
                          max_iter = 5000, tol = 1e-8,
                          verbose = TRUE, ...) {
  if (length(par) > 1L && !requireNamespace("dfoptim", quietly = TRUE))
    stop("Package 'dfoptim' needed. Install with: install.packages('dfoptim')")

  n         <- length(par)
  par_names <- names(par)

  if (length(lower) == 1) lower <- rep(lower, n)
  if (length(upper) == 1) upper <- rep(upper, n)

  par <- pmax(pmin(par, upper - 1e-8), lower + 1e-8)

  fn_safe <- function(x) {
    names(x) <- par_names
    val <- fn(x)
    if (!is.finite(val)) 1e20 else val
  }

  if (verbose)
    .dynhr_cat(sprintf("  nmkb: n=%d  maxfeval=%d  tol=%.1e\n", n, max_iter, tol))

  ## dfoptim refuses a single parameter, and a problem with no bound at all
  res <- if (n == 1L) {
    .nmkb_univariate(par, fn_safe, lower, upper, tol)
  } else if (!any(is.finite(c(lower, upper)))) {
    dfoptim::nmk(par, fn_safe, control = list(maxfeval = max_iter, tol = tol))
  } else {
    dfoptim::nmkb(par, fn_safe, lower = lower, upper = upper,
                  control = list(maxfeval = max_iter, tol = tol))
  }

  best_par <- setNames(res$par, par_names)
  best_val <- res$value
  n_evals  <- res$feval

  if (verbose)
    .dynhr_cat(sprintf("  nmkb done: logpost=%.4f  evals=%d  %s\n",
                -best_val, n_evals, res$message))

  list(par        = best_par,
       value      = best_val,
       convergence = res$convergence,
       iterations  = n_evals,
       message     = res$message %||% "done")
}
