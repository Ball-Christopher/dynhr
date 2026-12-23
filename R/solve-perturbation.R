## R/solve-perturbation.R
## --------------------------------------------------------------------------
## First-order perturbation solver for DSGE models (Klein 2000 / Villemot
## 2011). Top-level solve_perturbation() orchestrator + the cached fast
## variant solve_perturbation_fast(), the .solve_from_system() core that
## classifies variables, applies QR static-elimination, builds the reduced
## pencil, dispatches to .solve_qz(), and recovers the decision rules
## (ghx, ghu) plus the DecisionRules S3 object.
##
## Phase-1 split from perturbation-monolith.R (no logic changes).
## --------------------------------------------------------------------------

## =====================================================================
## dynhr_perturbation.R
##
## First-order perturbation solver for DSGE models using the
## Villemot (2011) / Klein (2000) approach with static variable
## elimination via QR decomposition.
##
## Key steps:
##   1. Classify variables: static, backward-only, mixed, forward-only
##   2. Reorder columns to [static | backward | mixed | forward]
##   3. QR-eliminate static variables from the system
##   4. Build reduced companion-form pencil (D, E) of dimension p x p
##      where p = n_minus + n_plus
##   5. QZ decomposition -> check Blanchard-Kahn conditions
##   6. Extract decision rules ghx, ghu
##   7. Recover static variable responses
##
## References:
##   Klein, P. (2000). Using the generalized Schur form to solve a
##     multivariate linear rational expectations model.
##   Villemot, S. (2011). Solving rational expectations models at first
##     order: what Dynare does.
## =====================================================================

.reconcile_endo_exo <- function(sys, model) {
  # -----------------------------------------------------------------
  # Case 1: varexo names leaked into endo list -> remove them
  # -----------------------------------------------------------------
  ## match()-based membership is cheaper than intersect() (no sort/unique) and
  ## the common case is no overlap, so we only build the name list when needed.
  hit <- sys$exo_names %in% sys$endo_names
  if (any(hit)) {
    exo_in_endo <- sys$exo_names[hit]
    .dynhr_inform(sprintf(
      "Removing %d varexo names found in endo list: %s",
      length(exo_in_endo), paste(exo_in_endo, collapse = ", ")))

    keep <- !(sys$endo_names %in% exo_in_endo)
    keep_idx <- which(keep)

    sys$endo_names <- sys$endo_names[keep_idx]
    sys$n_endo     <- length(sys$endo_names)

    # Drop corresponding columns from Jacobians
    sys$f_zero  <- sys$f_zero[,  keep_idx, drop = FALSE]
    sys$f_minus <- sys$f_minus[, keep_idx, drop = FALSE]
    sys$f_plus  <- sys$f_plus[,  keep_idx, drop = FALSE]

    # Update variable classification vectors
    sys$is_static <- sys$is_static[keep_idx]
    sys$is_pred   <- sys$is_pred[keep_idx]
    sys$is_fwd    <- sys$is_fwd[keep_idx]
    sys$is_mixed  <- sys$is_mixed[keep_idx]
  }

  # -----------------------------------------------------------------
  # Case 2: genuine auxiliary lead/lag equations missing
  # (keep the earlier logic as fallback for future models)
  # -----------------------------------------------------------------
  n_eq   <- nrow(sys$f_zero)
  n_endo <- sys$n_endo
  if (n_eq != n_endo) {
    stop(sprintf(
      "After reconciliation, Jacobian rows (%d) != n_endo (%d). Check parser.",
      n_eq, n_endo))
  }

  sys
}

# =====================================================================
# Loglinear (log-deviation) transform for first-order decision rules
# =====================================================================

#' Rewrite a decision rule in logs (`loglinear = TRUE`).
#'
#' A change of variables applied to the finished LEVELS rule, orders 1 to 3:
#' for a logged variable yhat = log(y) - log(ys), for a logged state
#' x = xs * exp(xhat).  With w = (xhat, u, sigma) and h(w) the levels rule
#' evaluated at x(w), the rule of yhat is log(1 + h(w) / ys), whose derivatives
#' up to order 3 follow from the chain rule.  The result is the rule of the
#' same model written by hand with every logged variable replaced by exp():
#' every gh* block is transformed and dr$ys holds log(ys) for the logged
#' variables (dr$ys_levels keeps the levels).
#'
#' Every endogenous variable of the model must have a steady state above 1e-8;
#' otherwise the call is refused.  Variables the parser added (AUX_*) stay in
#' levels when theirs is not, and the LOG_* variables of `var(log)` always do.
#'
#' @param dr    DecisionRules, DecisionRules2 or DecisionRules3 in levels.
#' @param model dynhr_mod.
#' @noRd
.apply_loglinear_transform <- function(dr, model) {
  endo <- dr$endo_names
  n    <- length(endo)
  sidx <- dr$state_idx
  n_s  <- length(sidx)
  n_u  <- length(dr$exo_names)
  ys   <- dr$ys[endo]

  positive <- is.finite(ys) & ys > 1e-8
  log_aux  <- endo %in% unname(unlist(model$log_vars))
  bad <- !positive & !log_aux & !startsWith(endo, "AUX_")
  if (any(bad))
    .dynhr_abort("solve_perturbation: loglinear = TRUE takes the log of every ",
                 "endogenous variable, which needs a positive steady state. ",
                 "Zero (below 1e-8) or negative: ",
                 paste0(endo[bad], " = ", signif(ys[bad], 3), collapse = ", "),
                 ".", class = "dynhr_error_loglinear")
  lg <- unname(positive & !log_aux)

  order <- if (!is.null(dr$ghxxx)) 3L else if (!is.null(dr$ghxx)) 2L else 1L
  layout <- .mixed_layout(dr)
  if (order > 1L) dr <- .with_mixed_layout(dr, "u_slow")  # state modes fastest

  ix <- seq_len(n_s)
  iu <- n_s + seq_len(n_u)
  iz <- n_s + n_u + 1L                                    # sigma
  s  <- c(ifelse(lg[sidx], ys[sidx], 1), rep(1, n_u + 1L))  # dx/dw
  cv <- c(ifelse(lg[sidx], ys[sidx], 0), rep(0, n_u + 1L))  # d2x, d3x / dw
  s  <- unname(s); cv <- unname(cv)

  for (i in seq_len(n)) {
    g1 <- numeric(iz)
    g1[ix] <- dr$ghx[i, ]
    g1[iu] <- dr$ghu[i, ]
    h1 <- g1 * s
    y  <- if (lg[i]) ys[[i]] else 1
    if (order >= 2L) {
      g2 <- matrix(0, iz, iz)
      g2[ix, ix] <- dr$ghxx[i, ]
      g2[ix, iu] <- dr$ghxu[i, ]
      g2[iu, ix] <- t(g2[ix, iu, drop = FALSE])
      g2[iu, iu] <- dr$ghuu[i, ]
      g2[iz, iz] <- dr$ghss[[i]]
      h2 <- g2 * outer(s, s) + diag(cv * g1, iz)
      H2 <- if (lg[i]) h2 / y - outer(h1, h1) / y^2 else h2
      dr$ghxx[i, ] <- H2[ix, ix]
      dr$ghxu[i, ] <- H2[ix, iu]
      dr$ghuu[i, ] <- H2[iu, iu]
      dr$ghss[i]   <- H2[iz, iz]
    }
    if (order >= 3L) {
      g3 <- array(0, c(iz, iz, iz))
      g3[ix, ix, ix] <- dr$ghxxx[i, ]
      g3[iu, iu, iu] <- dr$ghuuu[i, ]
      xxu <- array(dr$ghxxu[i, ], c(n_s, n_s, n_u))
      g3[ix, ix, iu] <- xxu
      g3[ix, iu, ix] <- aperm(xxu, c(1L, 3L, 2L))
      g3[iu, ix, ix] <- aperm(xxu, c(3L, 1L, 2L))
      xuu <- array(dr$ghxuu[i, ], c(n_s, n_u, n_u))
      g3[ix, iu, iu] <- xuu
      g3[iu, ix, iu] <- aperm(xuu, c(2L, 1L, 3L))
      g3[iu, iu, ix] <- aperm(xuu, c(2L, 3L, 1L))
      if (!is.null(dr$ghxss))
        g3[ix, iz, iz] <- g3[iz, ix, iz] <- g3[iz, iz, ix] <- dr$ghxss[i, ]
      if (!is.null(dr$ghuss))
        g3[iu, iz, iz] <- g3[iz, iu, iz] <- g3[iz, iz, iu] <- dr$ghuss[i, ]
      if (!is.null(dr$ghs3)) g3[iz, iz, iz] <- dr$ghs3[[i]]

      h3 <- g3 * as.vector(outer(outer(s, s), s))
      for (a in which(cv != 0)) {
        add <- cv[a] * s * g2[a, ]
        h3[a, a, ] <- h3[a, a, ] + add
        h3[a, , a] <- h3[a, , a] + add
        h3[, a, a] <- h3[, a, a] + add
        h3[a, a, a] <- h3[a, a, a] + cv[a] * g1[a]
      }
      if (lg[i]) {
        b <- outer(h2, h1)                       # [a,b,c] = h2[a,b] h1[c]
        h3 <- h3 / y -
          (b + aperm(b, c(1L, 3L, 2L)) + aperm(b, c(3L, 1L, 2L))) / y^2 +
          2 * outer(outer(h1, h1), h1) / y^3
      }
      dr$ghxxx[i, ] <- h3[ix, ix, ix]
      dr$ghxxu[i, ] <- h3[ix, ix, iu]
      dr$ghxuu[i, ] <- h3[ix, iu, iu]
      dr$ghuuu[i, ] <- h3[iu, iu, iu]
      if (!is.null(dr$ghxss)) dr$ghxss[i, ] <- h3[ix, iz, iz]
      if (!is.null(dr$ghuss)) dr$ghuss[i, ] <- h3[iu, iz, iz]
      if (!is.null(dr$ghs3))  dr$ghs3[i]    <- h3[iz, iz, iz]
    }
    dr$ghx[i, ] <- h1[ix] / y
    dr$ghu[i, ] <- h1[iu] / y
  }

  if (order > 1L) dr <- .with_mixed_layout(dr, layout)
  dr$ys_levels      <- dr$ys
  dr$ys[endo[lg]]   <- log(ys[lg])
  dr$loglinear      <- TRUE
  dr$loglinear_vars <- endo[lg]
  dr
}

## The higher-order solvers build on a LEVELS rule.
## @noRd
.refuse_loglinear_rule <- function(dr, caller) {
  if (isTRUE(dr$loglinear))
    .dynhr_abort(caller, ": the decision rule is already in logs ",
                 "(loglinear = TRUE). Ask solve_perturbation() for the order ",
                 "you want with loglinear = TRUE.",
                 class = "dynhr_error_loglinear")
}

## A user's `Sigma_e`: matched by name to the shocks, symmetric and positive
## semidefinite.  NULL stays NULL.
## @noRd
.check_sigma_e <- function(Sigma_e, exo_names, caller) {
  if (is.null(Sigma_e) || !length(exo_names)) return(Sigma_e)
  S <- .match_cov_by_name(Sigma_e, exo_names, "Sigma_e", caller)
  ev <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) < -1e-8 * max(abs(S)))
    .dynhr_abort(caller, ": `Sigma_e` must be positive semidefinite (smallest ",
                 "eigenvalue ", signif(min(ev), 3), ").",
                 class = "dynhr_error_bad_argument")
  S
}

# =====================================================================
# Main entry points
# =====================================================================

## Static residual of the model at a caller-supplied steady state: one static
## evaluation. A finite-but-wrong ss (e.g. the true ss * 1.2) used to be
## perturbed around silently. Warns (classed) when an equation's residual is
## large RELATIVE to what rounding the steady state could produce.
##
## The rule: equation i warns when |F_i(ss, 0)| > rel_tol * sum_j |J_ij| |ss_j|
## (J the static Jacobian at ss), floored at abs_floor. The right-hand side is
## the residual a relative error of rel_tol in every ss entry can produce at
## most (to first order), so a steady state rounded to 6 significant digits
## (relative error <= 5e-7, e.g. pasted from Dynare's output) stays 20x below
## the default rel_tol = 1e-5, while ss * (1 + 1e-3) and ss * 1.2 are 100x and
## 2e4x above it on any equation the scaling does not leave invariant. The
## previous absolute 1e-6 warned on such rounded steady states whenever an
## entry was O(10) or larger.
## Skipped for `model(linear)`, whose decision rule does not depend on the
## linearisation point and whose static residual is legitimately non-zero on a
## balanced-growth path (solve_steady_state(growth = TRUE)). OccBin models are
## checked on their relax-regime rows, as solve_steady_state() solves them.
## Non-finite rows are ignored (the Jacobian repair handles x/x at 0).
## @noRd
## I2-extended fail-loud, shared by solve_perturbation() and (per regime)
## solve_ms_perturbation(): `params` must be a NAMED numeric vector carrying
## every declared parameter that feeds the Jacobian, all finite.  An absent
## parameter was otherwise read as 0 by the compiled Jacobian (review
## 2026-11-11 F4: solve_ms_perturbation accepted a regime vector missing
## `kappa` and gave the kappa = 0 likelihood).  Scope: declared params
## referenced in an equation / planner objective / inlined #-define
## (model$equation_param_names; all declared params for older model objects),
## so shock-only params (a `stderr sigma_e` std) are not required.
## @noRd
.check_declared_params <- function(model, params, who) {
  if (!is.numeric(params) || is.null(names(params)) ||
      any(!nzchar(names(params))))
    .dynhr_abort(who, ": the parameter vector must be a NAMED numeric vector ",
                 "(names = the model's parameter names); got ",
                 if (!is.numeric(params)) class(params)[1L] else
                   "an unnamed (or partly unnamed) vector", ".",
                 class = "dynhr_error_params_invalid")
  decl <- model$equation_param_names
  if (is.null(decl)) decl <- model$param_names
  if (is.null(decl) || length(decl) == 0L) return(invisible(TRUE))
  absent  <- setdiff(decl, names(params))
  present <- decl[decl %in% names(params)]
  nonfin  <- present[!is.finite(params[present])]
  bad     <- union(absent, nonfin)
  if (length(bad) > 0L)
    .dynhr_abort(sprintf(
      paste0("%s: %d declared parameter(s) are NA or absent ",
             "at solve time (or non-finite): %s. These are typically computed in an external ",
             "*_steadystate.m (which dynhr cannot run) or in a ",
             "steady_state_model block that did not propagate. ",
             "Use inject_params(model, named_vec) to fill them from an external ",
             "(possibly superset) vector without errors, or set_param_values() ",
             "for the exact model-param set, or pass the correct params argument. ",
             "Cannot build a valid decision rule."),
      who, length(bad), paste(head(bad, 10L), collapse = ", ")),
      class = "dynhr_error_params_invalid")
  invisible(TRUE)
}

.check_ss_residual <- function(model, compiled, ss, params, rel_tol = 1e-5,
                               abs_floor = 1e-10) {
  if (isTRUE(model$model_options$linear) ||
      isTRUE(compiled$model$model_options$linear))
    return(invisible(NULL))
  rfn <- compiled$static$residuals_fn
  if (!is.function(rfn) || !is.numeric(ss)) return(invisible(NULL))
  vn <- compiled$model$var_names
  y  <- ss[vn]
  x0 <- stats::setNames(numeric(length(compiled$model$varexo_names)),
                        compiled$model$varexo_names)
  r <- rfn(y, x0, params, y)
  jfn <- compiled$static$jacobian_fn
  J <- if (is.function(jfn)) as.matrix(jfn(y, x0, params, y))
  rows <- seq_along(r)
  if (!is.null(compiled$occbin) && length(r) > length(vn))
    rows <- compiled$occbin$regime_map[[1L]]$eq_indices
  scale <- if (is.matrix(J) && nrow(J) == length(r) && ncol(J) == length(y))
    as.numeric(abs(J) %*% abs(y)) else rep(max(1, abs(y)), length(r))
  r <- r[rows]; scale <- scale[rows]
  ok <- is.finite(r) & is.finite(scale)
  r <- r[ok]; scale <- scale[ok]
  if (length(r) == 0L) return(invisible(NULL))
  thresh <- pmax(rel_tol * scale, abs_floor)
  ratio  <- abs(r) / thresh
  mr <- max(abs(r))
  if (any(ratio > 1)) {
    k <- which.max(ratio)
    .dynhr_warn(sprintf(paste0(
      "solve_perturbation: the supplied steady state does not solve the ",
      "static model (equation %d: |residual| = %.3e, %.1fx what a %.0e ",
      "relative error in the steady state could produce; max|residual| = ",
      "%.3e); the decision rule is a linearisation around a point that is ",
      "not a steady state. Use solve_steady() to obtain one."),
      rows[ok][k], abs(r[k]), ratio[k], rel_tol, mr),
      class = "dynhr_warning_steady_residual")
  }
  invisible(mr)
}

#' Solve the perturbation of a DSGE model (first to fifth order)
#'
#' Uses the Villemot (2011) method for first order: classify variables,
#' eliminate statics via QR, form reduced companion pencil, apply QZ
#' decomposition, check Blanchard-Kahn conditions, extract decision rules
#' ghx and ghu.
#'
#' Higher orders extend via successive approximation:
#'   Order 2: Schmitt-Grohé & Uribe (2004) Kronecker-product method
#'   Order 3: Binning (2013) recursive Sylvester with Faà di Bruno
#'   Orders 4-5: Levintal (2017) compact tensor Sylvester recursion
#'
#' @param model    dynhr_mod object
#' @param compiled dynhr_compiled
#' @param ss       Named numeric steady state
#' @param params   Named numeric parameters
#' @param verbose  Print progress
#' @param order    Perturbation order: 1 (default), 2, 3, 4, or 5
#'
#' \strong{Dynare name mapping (order >= 2):} the field \code{dr$ghss} holds
#' the order-2 uncertainty-correction vector (the sigma^2 correction to the
#' stochastic steady state).  In Dynare this is \code{oo_.dr.ghs2}; dynhr
#' uses \code{ghss} to follow standard mathematical notation (\eqn{g_{\sigma\sigma}}).
#' There is no \code{ghs2} field in dynhr.
#' @param Sigma_e  (order >= 2) n_exo x n_exo shock covariance. NULL uses
#'                 model shocks block.
#' @param h        Finite-difference step for numerical derivatives.
#'                 Default 1e-4 for order 2, 1e-2 for order 4, 5e-2 for order 5.
#' @param sigma3   (order=3 only) Optional n_u^3 vector of third-order shock
#'                 product moments E[u_i u_j u_k]. Default NULL uses the
#'                 model's shock law: zero for Gaussian shocks; for skewed
#'                 shocks (\code{skew} alpha != 0, at the current
#'                 \code{params}) the third central moment of the centred
#'                 closed skew-normal law that \code{simulate_model_order3()}
#'                 draws (covariance \code{Sigma_e}).  A skewed shock
#'                 correlated with another shock is refused (class
#'                 \code{dynhr_error_skew_correlated_order3}); pass
#'                 \code{sigma3} explicitly then.
#'                 Orders 4 and 5 are Gaussian-only: a non-zero
#'                 \code{sigma3}, or a model with skewed shocks (\code{skew}
#'                 alpha != 0), is refused with an error of class
#'                 \code{dynhr_error_order45_nongaussian}, because the
#'                 odd-sigma cross terms and fourth-cumulant terms such shocks
#'                 require at those orders are not formed.
#' @param loglinear Logical (default FALSE). When TRUE, the decision rule is that
#'                 of the model in logs, as Dynare's \code{loglinear} option:
#'                 every endogenous variable y is replaced by
#'                 \code{log(y)}, at every order from 1 to 3 (all \code{gh*}
#'                 blocks, including the risk terms). Deviations returned by
#'                 the IRF and simulation functions are log deviations, and
#'                 \code{ys} holds \code{log(y_ss)} (\code{ys_levels} keeps the
#'                 levels), so data for a filter are in logs too. Every
#'                 endogenous variable needs a positive steady state (the
#'                 parser's auxiliary variables excepted); otherwise the call
#'                 is refused with an error of class
#'                 \code{dynhr_error_loglinear}, as are orders 4 and 5 and
#'                 \code{center}.
#' @param center  Optional named numeric vector giving the point at which the
#'                 model equations are linearised. Defaults to \code{NULL}
#'                 (the steady state \code{ss}); supply a non-steady centre to
#'                 expand around an alternative path.
#' @return For order=1: DecisionRules object. Its \code{bk_satisfied} field is
#'   \code{FALSE} when EITHER half of Blanchard-Kahn fails: the unstable-root
#'   COUNT, or the RANK condition (a singular QZ block \eqn{Z_{11}}, which
#'   additionally sets \code{bk_rank_deficient = TRUE}). Before 0.9.4 a rank
#'   failure returned a pseudo-inverse rule with \code{bk_satisfied = TRUE}.
#'   The shock loading \code{ghu} solves \eqn{(f_0 + f_+ P) ghu = -f_u} by
#'   plain LU (as Dynare), however ill-conditioned; only an EXACTLY singular
#'   system falls back to a pseudo-inverse, with a warning of class
#'   \code{dynhr_warning_ghu_singular}, \code{ghu_singular = TRUE} and
#'   \code{bk_satisfied = FALSE}.
#'   For order=2: DecisionRules2 object.
#'   For order=3: DecisionRules3 object.
#'   For order=4: DecisionRules4 object (Levintal compact).
#'   For order=5: DecisionRules5 object (Levintal compact).
#'
#' @references
#'   Klein, P. (2000). Using the generalized Schur form to solve a multivariate
#'     linear rational expectations model. \emph{Journal of Economic Dynamics and
#'     Control}, 24(10), 1405-1423.
#'   Villemot, S. (2011). Solving rational expectations models by first-order
#'     perturbation. \emph{Dynare Working Paper Series}, 6.
#'   Schmitt-Grohé, S., & Uribe, M. (2004). Solving dynamic general equilibrium
#'     models using a second-order approximation to the policy function.
#'     \emph{Journal of Economic Dynamics and Control}, 28(4), 755-775.
#'   Binning, A. (2013). Underidentified SVAR models: A framework for combining
#'     short-run and long-run restrictions. \emph{Norges Bank Working Paper}.
#'   Levintal, O. (2017). Fifth-order perturbation solution of DSGE models.
#'     \emph{Journal of Economic Dynamics and Control}, 80, 1-16.
#' @seealso \code{\link{compile_model}}, \code{\link{solve_steady}},
#'   \code{\link{compute_irfs}}, \code{\link{simulate_model}},
#'   \code{\link{bk_distance}}
#' @examples
#' model    <- parse_mod(system.file("extdata/models/rbc.mod",
#'                                   package = "dynhr"), verbose = FALSE)
#' compiled <- compile_model(model, verbose = FALSE)
#' steady   <- solve_steady(compiled, model$param_values,
#'                          endo_names = model$var_names,
#'                          exo_names  = model$varexo_names, verbose = FALSE)
#'
#' dr <- solve_perturbation(model, compiled, steady$values,
#'                          model$param_values, verbose = FALSE)
#' dr$bk_satisfied            # TRUE when Blanchard-Kahn holds
#' dim(dr$ghx)                # state transition
#' dim(dr$ghu)                # shock impact (unit shocks; excludes Sigma_e)
#'
#' ## Order 2 needs a model compiled to at least that order
#' compiled2 <- compile_model(model, max_order = 2L, verbose = FALSE)
#' dr2 <- solve_perturbation(model, compiled2, steady$values,
#'                           model$param_values, order = 2L, verbose = FALSE)
#' class(dr2)
#' @export
solve_perturbation <- function(model, compiled, ss, params, verbose = FALSE,
                               order = 1L, Sigma_e = NULL, h = NULL,
                               sigma3 = NULL, loglinear = FALSE,
                               center = NULL) {
  order <- as.integer(order)
  if (!order %in% c(1L, 2L, 3L, 4L, 5L)) stop("order must be 1, 2, 3, 4, or 5")

  ## center= validation: only supported for order=1.
  if (!is.null(center)) {
    if (order > 1L) {
      stop(paste0(
        "solve_perturbation: `center` (non-steady-state linearization point) ",
        "is only supported for order = 1. For order >= 2 the Hessian/higher ",
        "tensors are evaluated at the steady state; off-SS higher-order rules ",
        "are not yet implemented."))
    }
    if (!is.numeric(center) || is.null(names(center))) {
      stop("solve_perturbation: `center` must be a named numeric vector.")
    }
  }

  if (isTRUE(loglinear) && (order > 3L || !is.null(center)))
    .dynhr_abort("solve_perturbation: loglinear = TRUE is implemented for ",
                 "order 1 to 3 at the steady state (no `center`).",
                 class = "dynhr_error_loglinear")

  # Guard: the compiled model must carry symbolic derivatives deep enough for
  # `order`. compile_model(max_order=) builds derivatives one past its value
  # for the 2/3 case (max_order>=2 yields BOTH Hessian and 3rd derivatives;
  # only 4th/5th order need max_order>=4). Without enough derivatives the
  # higher-order solvers silently consume zero tensors and return all-zero
  # ghxx/ghuu/etc. instead of failing loudly.
  compiled_order <- compiled$dynamic$max_order
  required_co <- if (order <= 1L) 1L else if (order <= 3L) 2L else 4L
  if (!is.null(compiled_order) && compiled_order < required_co) {
    stop(sprintf(
      paste0("order = %d requires the model compiled with max_order >= %d ",
             "(got %d). Re-run compile_model(model, max_order = %d)."),
      order, required_co, compiled_order, required_co))
  }

  # Default step sizes
  if (is.null(h)) {
    h <- switch(as.character(order),
      "2" = 1e-4, "4" = 1e-2, "5" = 5e-2, 1e-4)
  }

  # ------------------------------------------------------------------
  # Auto-SS: if ss is NULL, solve steady state first.
  # Accepts:
  #   NULL           → solve_steady() internally
  #   dynhr_steady   → extract $values
  #   numeric vector → use directly
  # ------------------------------------------------------------------
  solved_params <- NULL   # parameters recorded by a steady-state solve
  if (is.null(ss)) {
    if (verbose) .dynhr_cat("  Solving steady state (ss=NULL)...\n")
    ss_result <- solve_steady(compiled, params,
                               y0 = setNames(rep(0, length(compiled$model$var_names)),
                                             compiled$model$var_names),
                               verbose = verbose)
    if (isTRUE(ss_result$converged)) {
      ss <- ss_result$values
      solved_params <- ss_result$params
      if (verbose) .dynhr_cat(sprintf("  Steady state solved (max|ss| = %.6e)\n",
                               max(abs(ss))))
    } else {
      stop("Auto steady-state solve failed. ",
           "Provide an explicit `ss` vector or check the model calibration.")
    }
  } else if (inherits(ss, "dynhr_steady")) {
    ## A non-converged solve is RETURNED by solve_steady() (so sweeps can
    ## inspect it), not raised; perturbing around it gave a plausible rule
    ## with bk_satisfied = TRUE and no warning. The estimation path treats a
    ## non-converged steady state as infeasible (.solve_dr_for_theta) or
    ## aborts (.dm_solve_at); do the same here.
    if (!isTRUE(ss$converged))
      .dynhr_abort(sprintf(paste0(
        "solve_perturbation: the supplied steady state did not converge ",
        "(converged = FALSE, max|residual| = %s). Fix the calibration or the ",
        "starting values before perturbing around it."),
        format(signif(ss$max_residual %||% NA_real_, 3))),
        class = "dynhr_error_steady_not_converged")
    solved_params <- ss[["params"]]
    ss <- ss$values
  }

  ## Name an UNNAMED numeric ss positionally in declaration order. Every
  ## downstream consumer (extract_system_matrices_fast, the jac-tape path)
  ## looks the steady state up BY NAME: `ss[dyn$endo_names]`. An unnamed ss
  ## therefore silently misses every lookup and is zero-filled, yielding a
  ## Jacobian evaluated at ss = 0 (exp(0)=1 for log-level models) -- a
  ## plausible-but-wrong system that can still satisfy Blanchard-Kahn. This
  ## bit the Born_Pfeifer_2014 review harness, which pinned to Dynare's
  ## (unnamed) ys and saw O(1) ghx/ghu errors. The only sane convention for
  ## an unnamed ss is declaration order, which is exactly what solve_steady()
  ## returns names for; assign them, and fail loudly on a length mismatch.
  if (is.numeric(ss) && is.null(names(ss))) {
    vn <- compiled$model$var_names
    if (length(ss) != length(vn)) {
      stop(sprintf(
        paste0("solve_perturbation: `ss` is unnamed with length %d but the ",
               "model has %d endogenous variables. Supply a named steady ",
               "state, or an unnamed vector in declaration order."),
        length(ss), length(vn)))
    }
    names(ss) <- vn
  }

  ## A NAMED ss that lacks a model variable used to be zero-filled by name
  ## lookup downstream, giving a Jacobian at the wrong point (at best a
  ## "singular ghu system" warning). Refuse it.
  if (is.numeric(ss)) {
    .ss_missing <- setdiff(compiled$model$var_names, names(ss))
    if (length(.ss_missing) > 0L)
      .dynhr_abort(sprintf(paste0(
        "solve_perturbation: the named steady state `ss` has no value for ",
        "%d endogenous variable(s): %s. Supply every model variable."),
        length(.ss_missing), paste(head(.ss_missing, 10L), collapse = ", ")),
        class = "dynhr_error_steady_incomplete")
  }

  ## M25 fail-fast: a non-finite steady state (solve_steady did not converge, or
  ## undeclared/missing parameters -- e.g. params computed in an external
  ## steadystate.m -- left the SS degenerate) makes the dynamic Jacobian
  ## non-finite. The higher-order Kronecker/Sylvester solves then either error
  ## confusingly ("system is exactly singular") or run effectively unbounded
  ## (the Basu_Bundick_2017 order-3 "hang"). Fail loudly and early with an
  ## actionable message instead of grinding into a doomed solve.
  if (is.numeric(ss) && !is.null(names(ss))) {
    ss_endo <- ss[intersect(names(ss), compiled$model$var_names)]
    bad_ss  <- names(ss_endo)[!is.finite(ss_endo)]
    if (length(bad_ss) > 0L) {
      stop(sprintf(
        paste0("solve_perturbation: the steady state is non-finite for %d ",
               "variable(s): %s. The steady state did not converge -- check the ",
               "calibration and for parameters that are referenced in equations ",
               "but not supplied (e.g. computed in an external steadystate.m; ",
               "supply them with inject_params() for an external/superset vector, ",
               "or set_param_values() for the exact model-param set). Cannot solve the ",
               "perturbation at order %d."),
        length(bad_ss), paste(head(bad_ss, 10L), collapse = ", "), order))
    }
  }

  ## I2-extended fail-loud: declared parameters that are absent or NA at solve
  ## time will silently corrupt the dynamic Jacobian.  The most common causes:
  ##   (a) computed only in an external *_steadystate.m (dynhr cannot run it);
  ##   (b) computed in a steady_state_model block but that block did not run
  ##       (e.g. model(linear) with a degenerate SSM path).
  ## This check fires AFTER .params_at_ss() so that legitimate SSM-computed
  ## params that were absent from the initial param_values are present by this
  ## point. The same call replaces calibrated placeholders, however `ss` was
  ## supplied.
  ## Scope to declared params that actually feed the Jacobian (referenced in an
  ## equation / planner objective / inlined #-define).  Falls back to all
  ## declared params for older model objects without the field.  This excludes
  ## shock-only params (e.g. a `stderr sigma_e` std), which are absent from
  ## `params` by design and never enter the decision rule.
  params <- .params_at_ss(model, params, solved_params)
  .check_declared_params(model, params, "solve_perturbation")

  .check_ss_residual(model, compiled, ss, params)

  ## OccBin relax-regime dynamic Jacobian row selection.
  ## When the model has OccBin constraints, dyn$n_eq > n_endo: the dynamic
  ## Jacobian returns all n_eq rows (both bind- and relax-equations).  The row
  ## selection and declaration-order mapping are handled inside
  ## extract_system_matrices (slow path), which already applies eq_to_decl row
  ## reordering.  Use the slow path for OccBin models to get both row selection
  ## and correct row ordering; the fast path skips eq_to_decl reordering and
  ## would need mirrored logic.
  if (inherits(compiled, "dynhr_compiled") &&
      !is.null(compiled$occbin) &&
      compiled$dynamic$n_eq > length(model$var_names)) {
    if (verbose)
      .dynhr_inform(sprintf(
        "OccBin perturbation: using slow extract path, selecting relax-regime rows from %d equations",
        compiled$dynamic$n_eq))
    sys <- extract_system_matrices(compiled, ss, params, center = center)
  } else {
    ## Performance: cache the model-structure parsing keyed on the compiled
    ## object's invariant pieces. The cache depends only on `compiled` (lli +
    ## dynamic column map), not on ss/params, so it is safe to reuse. The
    ## cache lives in a package-private env to survive across calls (R copies
    ## `compiled` by value, so attaching it as an attribute would not
    ## persist). R-only; no Rcpp dependency.
    sys_cache <- .get_sys_cache(compiled)
    sys <- extract_system_matrices_fast(sys_cache, ss, params, center = center)
  }

  if (verbose){
    .dynhr_cat("\n=== Full variable classification check ===\n")
    .dynhr_cat(sprintf("  %-15s  %12s  %12s  %-10s  %s\n",
                "variable", "max|f_minus|", "max|f_plus|", "class", "flag"))
    for (i in seq_along(sys$endo_names)) {
      fm <- max(abs(sys$f_minus[, i]))
      fp <- max(abs(sys$f_plus[, i]))
      cls <- if (sys$is_mixed[i]) "mixed"
      else if (sys$is_pred[i]) "backward"
      else if (sys$is_fwd[i]) "forward"
      else "static"
      flag <- ""
      # Classification says no lag, but Jacobian has lag
      if (!sys$is_pred[i] && !sys$is_mixed[i] && fm > 1e-10)
        flag <- "*** HAS LAG BUT NOT CLASSIFIED AS PRED/MIXED"
      # Classification says no lead, but Jacobian has lead
      if (!sys$is_fwd[i] && !sys$is_mixed[i] && fp > 1e-10)
        flag <- "*** HAS LEAD BUT NOT CLASSIFIED AS FWD/MIXED"
      # Classification says lag, but Jacobian has no lag
      if ((sys$is_pred[i] || sys$is_mixed[i]) && fm < 1e-10)
        flag <- "*** CLASSIFIED AS PRED/MIXED BUT NO LAG IN JACOBIAN"
      # Classification says lead, but Jacobian has no lead
      if ((sys$is_fwd[i] || sys$is_mixed[i]) && fp < 1e-10)
        flag <- "*** CLASSIFIED AS FWD/MIXED BUT NO LEAD IN JACOBIAN"
      .dynhr_cat(sprintf("  %-15s  %12.2e  %12.2e  %-10s  %s\n",
                  sys$endo_names[i], fm, fp, cls, flag))
    }
  }

  Sigma_e <- .check_sigma_e(Sigma_e, sys$exo_names, "solve_perturbation")

  ## Populate dr$Sigma_e so downstream compute_irfs/compute_moments always
  ## use the correct shock covariance (incl. off-diagonal correlations from the
  ## shocks block) rather than re-deriving it on each call or falling back to a
  ## diagonal-only approximation.
  ##
  ## A caller's Sigma_e has been matched to the shocks by name (above).
  ## When Sigma_e is NULL (the common default), derive it from the model's shocks
  ## block via .get_shock_cov(), which honours both stderr and corr/cov entries.
  ## The exo ordering on dr$Sigma_e is dr$exo_names (== sys$exo_names), matching
  ## what compute_irfs / compute_moments expect.
  .attach_Se <- function(dr) {
    if (!is.null(Sigma_e)) {
      dr$Sigma_e <- Sigma_e
    } else {
      dr$Sigma_e <- .get_shock_cov(model, dr$exo_names, params)
    }
    ## Last step for every order: the higher orders are solved in levels.
    if (isTRUE(loglinear)) dr <- .apply_loglinear_transform(dr, model)
    dr
  }

  dr1 <- .solve_from_system(sys, model, compiled, ss, params, verbose)

  ## Orders 4-5 are Gaussian-only (no odd-sigma / fourth-cumulant terms):
  ## refuse skewed shocks before the expensive higher-order solves.
  if (order >= 4L)
    .refuse_order45_nongaussian(order, sigma3, NULL, model, dr1$exo_names, params)

  ## When the user supplied a non-SS linearization center, attach it so
  ## callers can tell where the rule was evaluated.
  if (!is.null(center)) {
    dr1$center <- center
  }

  if (order >= 2L) {
    dr2 <- solve_perturbation_order2(model, compiled, ss, params,
                                     dr1 = dr1, Sigma_e = Sigma_e,
                                     h = h, verbose = verbose)
    if (order == 2L) return(.attach_Se(dr2))

    dr3 <- solve_perturbation_order3(model, compiled, ss, params,
                                     dr2 = dr2, verbose = verbose)
    dr3 <- solve_sigma_cross(dr3, compiled, ss, params, Sigma_e = Sigma_e)
    ## A model with skewed shocks: the third moment of the law the simulators
    ## draw (covariance = the Sigma_e the rule carries, alpha at the
    ## current params) -- the policy and simulate_model_order3() then agree.
    ## An explicit `sigma3` wins.
    if (is.null(sigma3)) {
      alpha3 <- .get_shock_skewness(model, dr3$exo_names, params)
      ## No forward-looking variable -> ghs3 is identically 0 whatever M3
      ## is (solve_third_cumulant), so nothing to derive (or refuse).
      if (any(alpha3 != 0) && any(sys$is_fwd | sys$is_mixed)) {
        Se3 <- Sigma_e %||% .get_shock_cov(model, dr3$exo_names, params)
        sigma3 <- .csn_shock_third_moment(Se3, alpha3, dr3$exo_names)
      }
    }
    if (!is.null(sigma3)) {
      dr3 <- solve_third_cumulant(dr3, compiled, ss, params, sigma3 = sigma3)
    }
    if (order == 3L) return(.attach_Se(dr3))

    dr4 <- solve_perturbation_order4(model, compiled, ss, params,
                                     dr3 = dr3, h = h, verbose = verbose)
    if (order >= 4L) {
      dr4 <- solve_sigma_order4(dr4, compiled, ss, params,
                                 Sigma_e = Sigma_e, verbose = verbose)
    }
    if (order == 4L) return(.attach_Se(dr4))

    dr5 <- solve_perturbation_order5(model, compiled, ss, params,
                                     dr4 = dr4, h = h, verbose = verbose)
    if (order >= 5L) {
      dr5 <- solve_sigma_order5(dr5, compiled, ss, params,
                                 Sigma_e = Sigma_e, verbose = verbose)
    }
    return(.attach_Se(dr5))
  }
  .attach_Se(dr1)
}

#' Wrapper: solve_perturbation with optional cached structure
#'
#' If sys_cache is provided, uses extract_system_matrices_fast instead of
#' the original extract_system_matrices. Everything else is unchanged.
#' @noRd
solve_perturbation_fast <- function(model, compiled, ss, params,
                                   verbose = FALSE, sys_cache = NULL) {
  if (!is.null(sys_cache)) {
    sys <- extract_system_matrices_fast(sys_cache, ss, params)
  } else {
    sys <- extract_system_matrices(compiled, ss, params)
  }
  .solve_from_system(sys, model, compiled, ss, params, verbose)
}

## Solve the first-order shock-loading system  M ghu = rhs  by plain LU
## (LAPACK dgesv, Dynare's backslash), falling back to a pseudo-inverse ONLY
## when M is EXACTLY singular.
##
## Why not base solve(M, rhs): its default tol = .Machine$double.eps refuses
## any M with rcond below 2.2e-16 ("system is computationally singular") even
## though LU with partial pivoting is backward-stable there and the solution
## is accurate to rcond-limited relative error. The old call sites caught that
## refusal and SILENTLY substituted .safe_inv(M) %*% rhs -- a truncated-SVD
## pseudo-inverse (rtol 1e-12, no warn_label). On the paper's nk_small corner
## (rcond(M) = 7.3e-19) that returned a rank-deficient ghu whose AR(1) shock
## rows were (-0.10, 0.28, -0.29) instead of (0, 1, 0): O(1) model-equation
## residuals, and a Kalman likelihood that silently dropped most of the data.
## tol = 0 matches Dynare and a 256-bit reference to ~1e-16 relative there.
##
## "Exactly singular" = LAPACK's own verdict: dgetrf meets an exact zero pivot.
## rcond() runs the SAME dgetrf factorisation and returns 0 in exactly that
## case (La_dgecon), so `rcond(M) > 0` is the explicit precondition for
## solve(M, rhs, tol = 0) not to error -- no tryCatch needed. A non-finite M
## or rhs has no solution to report either way.
##
## Returns list(x, singular). `singular = TRUE` means x is a pseudo-inverse
## artefact (or NaN), NOT a solution: the caller must mark its decision rule
## invalid (bk_satisfied = FALSE), exactly like a BK rank failure.
.solve_ghu_lu <- function(M, rhs, warn_label) {
  M   <- as.matrix(M)
  rhs <- as.matrix(rhs)
  n   <- nrow(M)
  ## No equations, or a model without shocks: ghu has a zero dimension.
  if (n == 0L || ncol(rhs) == 0L)
    return(list(x = matrix(0, n, ncol(rhs)), singular = FALSE))
  if (!all(is.finite(M)) || !all(is.finite(rhs))) {
    .dynhr_warn(warn_label, ": the system matrix or right-hand side is ",
                "non-finite, so there is no shock loading ghu; returning NaN ",
                "and marking the decision rule invalid (bk_satisfied = FALSE).",
                class = "dynhr_warning_ghu_singular")
    return(list(x = matrix(NaN, n, ncol(rhs)), singular = TRUE))
  }
  rc <- rcond(M)
  if (isTRUE(rc > 0))
    return(list(x = solve(M, rhs, tol = 0), singular = FALSE))
  .dynhr_warn(warn_label, ": the system matrix is EXACTLY singular (LU met a ",
              "zero pivot), so the shock loading ghu is not determined; ",
              "returning a pseudo-inverse artefact and marking the decision ",
              "rule invalid (bk_satisfied = FALSE).",
              class = "dynhr_warning_ghu_singular")
  ## One classed warning (above, carrying warn_label) per singular solve;
  ## .safe_inv's own label-triggered warning would only repeat it.
  list(x = .safe_inv(M) %*% rhs, singular = TRUE)
}

## Units of the variables and equations of a badly scaled linear system
##
## The QZ step works on all variables together, so a variable whose units are
## many orders of magnitude from the others' (a multiplier on a large
## objective, a level next to rates) costs that many digits, and in the end the
## Blanchard-Kahn verdict.  Returns NULL for a system with ordinary units;
## else list(row, col), powers of two
## that bring the non-zero coefficients row * F * col closest to 1 in the
## least-squares sense of their logarithms (Curtis & Reid 1972).  With
## x = col * z the system in z has the same roots.
## @param always Skip the test and return the scales in any case.
## @noRd
.system_scales <- function(sys, always = FALSE) {
  a <- abs(c(sys$f_zero, sys$f_plus, sys$f_minus))
  if (length(a) == 0L || !all(is.finite(a))) return(NULL)
  a <- a[a > 0]
  if (length(a) == 0L ||
      (!always && max(a, 1) < 1e4 * min(a, 1))) return(NULL)
  A <- pmax(abs(sys$f_zero), abs(sys$f_plus), abs(sys$f_minus))
  L <- A
  L[A > 0] <- log2(A[A > 0])
  W <- (A > 0) * 1
  ## An entry still below 2^-30 in the balanced units is the round-off of a
  ## zero, not a coefficient: it must not set the units.
  for (pass in 1:10) {
    WL <- W * L
    nr <- pmax(rowSums(W), 1)
    ## normal equations with the row scales eliminated; one free constant per
    ## separate block of equations is pinned by the small ridge
    K <- diag(colSums(W) + 1e-6, ncol(W)) - crossprod(W / nr, W)
    col <- drop(solve(K, drop(crossprod(W / nr, rowSums(WL))) - colSums(WL)))
    row <- -(rowSums(WL) + drop(W %*% col)) / nr
    noise <- W > 0 & L + row + rep(col, each = nrow(L)) < -30
    if (!any(noise)) break
    W[noise] <- 0
  }
  if (!always && diff(range(col)) < 11 && max(abs(row)) < 11)
    return(NULL)                                          # below 2^11 = 2048
  list(row = 2^round(row), col = 2^round(col))
}

## The system in the units of .system_scales()
## @noRd
.scale_system <- function(sys, sc) {
  for (f in c("f_zero", "f_plus", "f_minus"))
    sys[[f]] <- sys[[f]] * sc$row * rep(sc$col, each = length(sc$row))
  sys$f_exo <- sys$f_exo * sc$row
  sys$scaled <- TRUE
  sys
}

## Largest error of a rule x(t) = P x(t-1) + Q e(t) in any equation of the
## system, relative to the largest terms that cancel in it, for lagged states
## in the span of `on` (default: all)
## @noRd
.rule_residual <- function(sys, P, Q, on = diag(sys$n_endo)) {
  M <- sys$f_zero + sys$f_plus %*% P
  A <- abs(sys$f_zero) + abs(sys$f_plus) %*% abs(P)
  res <- abs(cbind((M %*% P + sys$f_minus) %*% on, M %*% Q + sys$f_exo))
  size <- cbind((A %*% abs(P) + abs(sys$f_minus)) %*% abs(on),
                A %*% abs(Q) + abs(sys$f_exo))
  if (!all(is.finite(res)) || !all(is.finite(size))) return(Inf)
  size <- apply(size, 1L, max, 0)
  max(apply(res, 1L, max, 0) / ifelse(size > 0, size, 1), 0)
}

## Newton steps on F+ P P + F0 P + F- = 0 from a rule `dr` found in the units
## `col`; returns it in the units of `sys`, or NULL when they do not lead to the
## unique stable solution.
##
## A step uses matrix products and one elimination with row pivoting, whose
## result does not depend on the units of the variables and keeps the zeros of
## the system: neither units nor the round-off of a zero coefficient (1 - .6 -
## .3 - .1) cost accuracy, as they can in the QZ decomposition.
## @noRd
.polish_rule <- function(sys, dr, col) {
  if (!isTRUE(dr$bk_satisfied)) return(NULL)
  n <- sys$n_endo
  s <- dr$state_idx
  row <- 1 / pmax(apply(abs(cbind(sys$f_zero, sys$f_plus, sys$f_minus)), 1L,
                        max), .Machine$double.xmin)
  Fp <- sys$f_plus * row
  F0 <- sys$f_zero * row
  Fm <- sys$f_minus * row
  Fe <- if (sys$n_exo > 0L) sys$f_exo * row else diag(1 / row)
  P <- matrix(0, n, n)
  P[, s] <- dr$ghx * col / rep(col[s], each = n)
  ## P -> -(F0 + F+ P)^-1 F- a few times: that alone removes most round-off
  for (pass in 1:5) {
    lu <- .lu_units(F0 + Fp %*% P)
    if (is.null(lu)) return(NULL)
    P <- -lu(Fm)
  }
  done <- FALSE
  for (step in 1:30) {
    M <- F0 + Fp %*% P
    if (!all(is.finite(M))) return(NULL)
    lu <- .lu_units(M)
    if (is.null(lu)) return(NULL)
    G <- -lu(Fp)
    E <- -lu(M %*% P + Fm)
    E[, -s] <- 0
    ## E = E0 + G E P, by doubling
    A <- G
    B <- P
    for (k in 1:40) {
      D <- A %*% E %*% B
      if (!all(is.finite(D))) return(NULL)
      E <- E + D
      if (all(abs(D) <= 1e-17 * abs(E))) break
      A <- A %*% A
      B <- B %*% B
    }
    P <- P + E
    ## settled: no entry moves a variable by more than 1e-10 of its largest
    ## response to the shocks, whatever the units
    X <- -lu(Fe)
    move <- apply(abs(X), 1L, max)
    for (h in 1:20) {
      X <- P %*% X
      move <- pmax(move, apply(abs(X), 1L, max))
    }
    done <- all(abs(E) * rep(move, each = n) <= 1e-10 * move)
    if (is.na(done)) return(NULL)
    if (done) break
  }
  if (!done) return(NULL)
  M <- F0 + Fp %*% P
  lu <- .lu_units(M)
  if (is.null(lu)) return(NULL)
  radius <- function(X)
    if (length(X)) max(Mod(eigen(X, only.values = TRUE)$values)) else 0
  if (radius(P[s, s, drop = FALSE]) > 1 + 1e-6 || radius(lu(Fp)) > 1 + 1e-6)
    return(NULL)
  dr$ghx[] <- P[, s]
  if (sys$n_exo > 0L) dr$ghu[] <- -lu(Fe)
  if (!is.null(dr$state_radius))
    dr$state_radius$tt <- dr$ghx[s, , drop = FALSE]
  dr
}

## X -> solve(M, X) by an elimination that treats each column in its own unit;
## NULL for a singular M
## @noRd
.lu_units <- function(M) {
  if (!all(is.finite(M))) return(NULL)
  u <- 2^-round(log2(apply(abs(M), 2L, max)))
  if (!all(is.finite(u))) return(NULL)
  M <- M * rep(u, each = nrow(M))
  if (rcond(M) == 0) return(NULL)
  function(X) {
    Z <- solve(M, X, tol = 0)
    ## the residual corrects what an unlucky pivot lost
    for (pass in 1:3) Z <- Z - solve(M, M %*% Z - X, tol = 0)
    Z * u
  }
}

# =====================================================================
# Core solver: Villemot (2011) approach
# =====================================================================

#' Core first-order perturbation solver
#'
#' Implements the full Villemot (2011) algorithm:
#'   - Variable classification and reordering
#'   - Static elimination via QR
#'   - Reduced pencil construction
#'   - QZ decomposition and Blanchard-Kahn check
#'   - Decision rule extraction (ghx, ghu)
#'   - Static variable recovery
#'
#' @param sys     System matrices from extract_system_matrices
#' @param model   dynhr_mod object
#' @param compiled dynhr_compiled
#' @param ss      Named numeric steady state
#' @param params  Named numeric parameters
#' @param verbose Print progress
#' @return Decision rules object (list of class "DecisionRules")
#' @noRd
## TRUE when the compiled C++ static-elimination QR transform is available and
## the Rcpp backend has not been disabled (options(dynhr.use_rcpp = FALSE)).
.HAS_RCPP_STATIC_ELIM <- function() {
  if (!isTRUE(getOption("dynhr.use_rcpp", TRUE))) return(FALSE)
  exists("qr_static_transform_cpp", envir = asNamespace("dynhr"),
         inherits = FALSE, mode = "function")
}

## TRUE when some equation sets endogenous `v` literally to zero (`v = 0` or
## `0 = v` at date t, the other side after constant simplification, e.g.
## `v = 0*y`) -- the equations Dynare's preprocessor folds away.  Used by
## Step 9b below; only the (usually one) equation with a bare `v` side is
## simplified, so the scan stays cheap inside a posterior loop.
.is_literal_zero_endo <- function(equations, v) {
  is_v <- function(a) is.list(a) && identical(a$type, "variable") &&
    identical(a$name, v) && identical(as.integer(a$lead_lag %||% 0L), 0L)
  for (eq in equations) {
    if (!is.list(eq) || is.null(eq$lhs) || is.null(eq$rhs)) next
    if (is_v(eq$lhs) && ast_is_zero(ast_simplify(eq$rhs))) return(TRUE)
    if (is_v(eq$rhs) && ast_is_zero(ast_simplify(eq$lhs))) return(TRUE)
  }
  FALSE
}

.solve_from_system <- function(sys, model, compiled, ss, params, verbose,
                               pencil_only = FALSE, qz_fail = "abort") {
  sys <- .reconcile_endo_exo(sys, model)
  n     <- sys$n_endo
  n_exo <- sys$n_exo

  ## Badly scaled: solve in balanced units, remove what that adds in round-off
  ## and convert the rule back
  sc <- if (!isTRUE(pencil_only) && !isTRUE(sys$scaled) &&
            nrow(sys$f_zero) == n) .system_scales(sys)
  if (!is.null(sc)) {
    solve_in <- function(sys) suppressWarnings(
      .solve_from_system(sys, model, compiled, ss, params, FALSE,
                         qz_fail = "null"))
    balanced <- .scale_system(sys, sc)
    dr <- .polish_rule(sys, solve_in(balanced), sc$col)
    if (is.null(dr))
      dr <- .polish_rule(sys, solve_in(c(sys, scaled = TRUE)), rep(1, n))
    if (!is.null(dr)) return(dr)
    ## no solution, or none that could be confirmed: the balanced verdict
    dr <- .solve_from_system(balanced, model, compiled, ss, params, verbose,
                             qz_fail = qz_fail)
    if (is.null(dr)) return(NULL)
    if (isTRUE(dr$bk_satisfied))
      .dynhr_warn("The coefficients of this model differ by many orders of ",
                  "magnitude and the decision rule could not be confirmed; ",
                  "it may be inaccurate. Measure the variables in units that ",
                  "make them of similar size.",
                  class = "dynhr_warning_rule_accuracy")
    dr$ghu[] <- dr$ghu * sc$col
    dr$ghx[] <- dr$ghx * sc$col / rep(sc$col[dr$state_idx], each = n)
    if (!is.null(dr$state_radius))
      dr$state_radius$tt <- dr$ghx[dr$state_idx, , drop = FALSE]
    return(dr)
  }

  n_eq <- nrow(sys$f_zero)
  if (n_eq != n) {
    stop(sprintf(
      "Jacobian row count (%d) != n_endo (%d). %d auxiliary equations may be missing.",
      n_eq, n, n - n_eq))
  }

  # ------------------------------------------------------------------
  # Validate system matrices for non-finite values (defense-in-depth)
  # ------------------------------------------------------------------
  # Non-finite entries in f_zero, f_minus, or f_plus will crash QR.
  # The primary fix is the numerical Jacobian fallback in

  # extract_system_matrices; this is the safety net.
  has_bad <- FALSE
  bad_vars_all <- character(0)
  bad_eqs_all  <- integer(0)
  for (mat_name in c("f_zero", "f_minus", "f_plus", "f_exo")) {
    mat <- sys[[mat_name]]
    ## Fast path: clean matrices are the overwhelming common case across MCMC
    ## draws, so skip building the arr.ind index matrix (a per-draw hot spot)
    ## unless a non-finite entry is actually present.
    if (all(is.finite(mat))) next
    bad_cells <- which(!is.finite(mat), arr.ind = TRUE)
    if (nrow(bad_cells) > 0) {
      has_bad <- TRUE
      bad_eqs_all <- c(bad_eqs_all, bad_cells[, 1])
      if (mat_name != "f_exo") {
        bad_vars_all <- c(bad_vars_all, sys$endo_names[bad_cells[, 2]])
      } else {
        bad_vars_all <- c(bad_vars_all, sys$exo_names[bad_cells[, 2]])
      }
      # Replace non-finite with 0 so we can continue
      sys[[mat_name]][!is.finite(sys[[mat_name]])] <- 0
    }
  }
  if (has_bad) {
    bad_vars_all <- unique(bad_vars_all)
    bad_eqs_all  <- sort(unique(bad_eqs_all))
    .dynhr_warn(sprintf(
      paste0("Non-finite values (NA/NaN/Inf) in system Jacobian matrices ",
             "after extract_system_matrices. Affected variables: %s. ",
             "Affected equations: %s. ",
             "Replaced with 0; results may be inaccurate. ",
             "Check the steady state and model equations."),
      paste(bad_vars_all, collapse = ", "),
      paste(head(bad_eqs_all, 10), collapse = ", ")))
  }

  # ------------------------------------------------------------------
  # Step 1: Classify variables
  # ------------------------------------------------------------------
  # static:        no lag, no lead
  # backward-only: lag, no lead
  # mixed:         lag AND lead
  # forward-only:  no lag, lead

  is_static <- sys$is_static
  is_bkw    <- sys$is_pred & !sys$is_mixed   # backward-only
  is_mix    <- sys$is_mixed                   # mixed
  is_fonly  <- sys$is_fwd & !sys$is_mixed     # forward-only

  n_s     <- sum(is_static)
  n_bkw   <- sum(is_bkw)
  n_mix   <- sum(is_mix)
  n_fonly <- sum(is_fonly)
  n_d     <- n_bkw + n_mix + n_fonly          # dynamic variables
  n_minus <- n_bkw + n_mix                    # state (backward) variables
  n_plus  <- n_mix + n_fonly                  # forward variables (pencil dim)
  p       <- n_minus + n_plus                 # companion pencil dimension

  if (verbose) {
    .dynhr_cat("Variable classification:\n")
    .dynhr_cat("  static:", n_s, " backward-only:", n_bkw,
        " mixed:", n_mix, " forward-only:", n_fonly, "\n")
    .dynhr_cat("  n_minus (state):", n_minus, " n_plus (forward):", n_plus,
        " p (pencil dim):", p, "\n")
  }

  # ------------------------------------------------------------------
  # Step 2: Reorder variables to [static | backward | mixed | forward]
  # ------------------------------------------------------------------
  endo <- sys$endo_names
  idx_static <- which(is_static)
  idx_bkw    <- which(is_bkw)
  idx_mix    <- which(is_mix)
  idx_fonly  <- which(is_fonly)
  perm       <- c(idx_static, idx_bkw, idx_mix, idx_fonly)
  inv_perm   <- order(perm)   # inverse permutation to restore original order

  endo_local <- sys$endo_names
  n_plus_bk  <- n_mix + n_fonly

  f_minus_r <- sys$f_minus[, perm, drop = FALSE]
  f_zero_r  <- sys$f_zero[, perm, drop = FALSE]
  f_plus_r  <- sys$f_plus[, perm, drop = FALSE]
  f_exo_r   <- sys$f_exo  # exogenous columns unchanged

  # Column ranges in reordered system
  cols_static <- if (n_s > 0) seq_len(n_s) else integer(0)
  cols_dyn    <- if (n_d > 0) (n_s + 1):n else integer(0)
  cols_minus  <- if (n_minus > 0) (n_s + 1):(n_s + n_minus) else integer(0)
  cols_plus   <- if (n_plus > 0) (n_s + n_bkw + 1):n else integer(0)

  # ------------------------------------------------------------------
  # Step 3: QR elimination of static variables
  # ------------------------------------------------------------------
  if (n_s > 0 && n_d > 0) {
    f_static <- f_zero_r[, cols_static, drop = FALSE]
    if (.HAS_RCPP_STATIC_ELIM()) {
      ## C++ uses non-pivoted QR (matches R's dqrdc2 in the full-rank case),
      ## so the pivot is the identity and inv_piv is trivial. Householder
      ## sign differences cancel downstream; see test-static-elim-parity.R.
      ## Above the measured crossover the reflectors are applied to the four
      ## blocks without ever forming the n x n Q (see .STATIC_QR_IMPLICIT_MIN_N).
      qt <- if (.static_qr_implicit(n))
        qr_static_transform_implicit_cpp(f_static, f_minus_r, f_zero_r,
                                         f_plus_r, f_exo_r)
      else
        qr_static_transform_cpp(f_static, f_minus_r, f_zero_r,
                                f_plus_r, f_exo_r)
      Qf_minus <- qt$Qf_minus; Qf_zero <- qt$Qf_zero
      Qf_plus  <- qt$Qf_plus;  Qf_exo  <- qt$Qf_exo
      inv_piv  <- seq_len(n_s)
    } else {
      qr_obj <- qr(f_static)
      Q_full <- qr.Q(qr_obj, complete = TRUE)
      piv <- qr_obj$pivot
      inv_piv <- order(piv)

      # Transform ALL matrices by Q'
      Qf_minus <- t(Q_full) %*% f_minus_r
      Qf_zero  <- t(Q_full) %*% f_zero_r
      Qf_plus  <- t(Q_full) %*% f_plus_r
      Qf_exo   <- t(Q_full) %*% f_exo_r
    }

    if (verbose) {
      .dynhr_cat("--- QZ diagnostic ---\n")
      .dynhr_cat("  n =", n, " n_s =", n_s, " n_minus =", n_minus, " n_plus =", n_plus, "\n")
      .dynhr_cat("  dim(Qf_minus) =", paste(dim(Qf_minus), collapse=" x "), "\n")
      .dynhr_cat("  row index: (n_s+1):n =", (n_s+1), ":", n, "\n")
      .dynhr_cat("  cols_minus =", paste(cols_minus, collapse=","), "\n")
      .dynhr_cat("  # stable eigenvalues =", n_s, " (BK requires", n_minus, ")\n")
      .dynhr_cat("------------------------\n")
    }

    # Static recovery block: top n_s rows (undo column pivoting)
    R_block <- Qf_zero[1:n_s, cols_static, drop = FALSE]
    R_block <- R_block[, inv_piv, drop = FALSE]

    Ap_s   <- Qf_plus[1:n_s, cols_plus, drop = FALSE]
    A0s_d  <- Qf_zero[1:n_s, cols_dyn, drop = FALSE]
    Am_s   <- Qf_minus[1:n_s, cols_minus, drop = FALSE]
    fe_s   <- Qf_exo[1:n_s, , drop = FALSE]

    # Dynamic block: bottom n_d rows
    Am   <- Qf_minus[(n_s + 1):n, cols_minus, drop = FALSE]
    A0d  <- Qf_zero[(n_s + 1):n, cols_dyn, drop = FALSE]
    Ap   <- Qf_plus[(n_s + 1):n, cols_plus, drop = FALSE]
    fe_d <- Qf_exo[(n_s + 1):n, , drop = FALSE]

  } else if (n_s == 0) {
    Am   <- f_minus_r[, cols_minus, drop = FALSE]
    A0d  <- f_zero_r[, cols_dyn, drop = FALSE]
    Ap   <- f_plus_r[, cols_plus, drop = FALSE]
    fe_d <- f_exo_r

    R_block <- NULL
    Ap_s <- NULL; A0s_d <- NULL; Am_s <- NULL; fe_s <- NULL

  } else {
    # n_d == 0: all variables are static (degenerate case)
    ghx <- matrix(0, nrow = n, ncol = 0)
    ## Plain LU (see .solve_ghu_lu): an ill-conditioned but nonsingular M is
    ## solved, not silently pseudo-inverted.
    ghu_sol <- .solve_ghu_lu(sys$f_zero, -sys$f_exo,
                             "solve_perturbation: static ghu system f_zero")
    ghu <- ghu_sol$x
    rownames(ghx) <- endo
    rownames(ghu) <- endo
    if (n_exo > 0) colnames(ghu) <- sys$exo_names
    dr <- list(
      ghx = ghx, ghu = ghu, ys = ss,
      endo_names = endo, exo_names = sys$exo_names,
      state_vars = character(0), state_idx = integer(0),
      n_state = 0L, n_exo = n_exo,
      eigenvalues = complex(0), n_stable = 0L, n_unstable = 0L,
      bk_satisfied = !ghu_sol$singular, bk_rank_deficient = FALSE,
      ghu_singular = ghu_sol$singular
    )
    class(dr) <- "DecisionRules"
    return(dr)
  }

  # ------------------------------------------------------------------
  # Step 4: Build reduced companion-form pencil (D, E)
  # ------------------------------------------------------------------
  # State vector: z_t = [y^minus_t ; y^plus_{t+1}]
  #   y^minus = [y^bkw ; y^mix]       (n_minus components)
  #   y^plus  = [y^mix ; y^fonly]      (n_plus components)
  #
  # Pencil: D * z_t = E * z_{t-1} + shock terms
  #
  # D (p x p):
  #   Row 1..n_d:     [A0d_left | Ap]
  #   Row n_d+1..p:   I for mixed in minus block: D[n_d+i, n_bkw+i] = 1
  #
  # E (p x p):
  #   Row 1..n_d:     [-Am | 0_{n_d x n_mix} | -A0d_right]
  #   Row n_d+1..p:   I for mixed in plus block: E[n_d+i, n_minus+i] = 1

  if (p == 0) {
    stop("Internal error: p=0 but n_d>0")
  }

  # Split A0d into left (bkw+mix) and right (fonly)
  if (n_minus > 0 && n_fonly > 0) {
    A0d_left  <- A0d[, 1:n_minus, drop = FALSE]
    A0d_right <- A0d[, (n_minus + 1):n_d, drop = FALSE]
  } else if (n_minus > 0) {
    A0d_left  <- A0d[, 1:n_minus, drop = FALSE]
    A0d_right <- matrix(0, nrow = n_d, ncol = 0)
  } else {
    A0d_left  <- matrix(0, nrow = n_d, ncol = 0)
    A0d_right <- A0d
  }

  # Build D matrix (p x p)
  D_mat <- matrix(0, nrow = p, ncol = p)
  if (n_minus > 0) D_mat[1:n_d, 1:n_minus] <- A0d_left
  if (n_plus > 0)  D_mat[1:n_d, (n_minus + 1):p] <- Ap
  if (n_mix > 0) {
    for (i in seq_len(n_mix)) {
      D_mat[n_d + i, n_bkw + i] <- 1
    }
  }

  # Build E matrix (p x p)
  E_mat <- matrix(0, nrow = p, ncol = p)
  if (n_minus > 0) E_mat[1:n_d, 1:n_minus] <- -Am
  if (n_fonly > 0) {
    E_mat[1:n_d, (n_minus + n_mix + 1):p] <- -A0d_right
  }
  if (n_mix > 0) {
    for (i in seq_len(n_mix)) {
      E_mat[n_d + i, n_minus + i] <- 1
    }
  }

  if (verbose) {
    .dynhr_cat("Pencil dimensions:", p, "x", p, "\n")
    .dynhr_cat("Solving generalized eigenvalue problem...\n")
  }

  ## Early exit for callers that only need the reduced companion-form pencil
  ## (e.g. bk_distance()'s finite-difference pencil derivatives, which must
  ## not pay for -- or depend on the eigenvalue ordering of -- a QZ solve).
  ## The generalized eigenvalues lambda solve E_mat x = lambda * D_mat x
  ## (companion dynamics z_t = D_mat^{-1} E_mat z_{t-1}); these are the same
  ## lambda reported in dr$eigenvalues, and |lambda| = 1 is the BK wall.
  if (isTRUE(pencil_only)) {
    return(list(D = D_mat, E = E_mat, n_minus = n_minus, p = p))
  }

  # ------------------------------------------------------------------
  # Step 5: QZ decomposition and Blanchard-Kahn check
  # ------------------------------------------------------------------
  ## A LAPACK failure in the ordered QZ aborts (class dynhr_error_qz_failed);
  ## qz_fail = "null" returns NULL instead, for the per-draw estimation solve,
  ## which treats an unsolvable theta as infeasible (.solve_dr_for_theta()).
  qz_result <- .solve_qz(D_mat, E_mat, n_minus, verbose,
                         abort = !identical(qz_fail, "null"))
  if (is.null(qz_result)) return(NULL)

  n_unstable_base <- qz_result$n_unstable_finite
  n_on_unit <- qz_result$n_on_unit_circle %||% 0L

  # Compute the adjusted forward-looking variable count first (needed
  # for unit-root classification heuristic below)
  n_fwd_model <- model$n_forward %||% n_fonly
  n_mix_model <- model$n_mixed %||% n_mix
  n_pred_mix_model <- sum(model$variable_classification$mixed %in%
                          (model$predetermined_vars %||% character(0)))
  n_plus_bk_model <- n_fwd_model + n_mix_model - n_pred_mix_model

  n_aux_fonly <- sum(grepl("^AUX_", endo_local[idx_fonly]))
  n_plus_bk_alt <- n_plus_bk - n_aux_fonly
  # Use the model-based forward count as the primary target, but fall back
  # to n_plus_bk_alt if it matches n_unstable better.  n_plus_bk_alt excludes
  # AUX_LEAD forward-only variables (created for lead > 1 on predetermined
  # vars like k(+2)), which don't represent genuine jump decisions.
  n_plus_bk_adj <- n_plus_bk_model

  # Decide whether to count unit-root eigenvalues as unstable.
  # Strategy: prefer the count that matches n_plus_bk_adj.
  n_unstable_no_unit <- n_unstable_base + qz_result$n_unstable_infinite
  n_unstable_with_unit <- n_unstable_base + n_on_unit + qz_result$n_unstable_infinite

  # Ramsey models (MULT_* or nn1): always count unit roots as unstable
  is_ramsey <- any(grepl("^MULT_", endo_local)) ||
    isTRUE(model$ramsey_context)

  if (is_ramsey && n_on_unit > 0) {
    n_unstable <- n_unstable_with_unit
  } else if (n_on_unit > 0) {
    # Try multiple unstable counts; pick the one matching n_plus_bk_adj
    if (n_unstable_with_unit == n_plus_bk_adj) {
      n_unstable <- n_unstable_with_unit
    } else if (n_unstable_no_unit == n_plus_bk_adj) {
      n_unstable <- n_unstable_no_unit
    } else if (n_unstable_base == n_plus_bk_adj) {
      # Finite-only eigenvalues may match when QZ Inf eigenvalues are
      # artifacts of static equations (matching Dynare's GEP reduction).
      n_unstable <- n_unstable_base
    } else {
      # Neither matches; prefer the one closest to n_plus_bk_adj
      candidates <- c(n_unstable_with_unit, n_unstable_no_unit, n_unstable_base)
      n_unstable <- candidates[which.min(abs(candidates - n_plus_bk_adj))]
    }
  } else {
    # No unit roots: also consider finite-only count as a candidate
    if (n_unstable_no_unit == n_plus_bk_adj) {
      n_unstable <- n_unstable_no_unit
    } else if (n_unstable_base == n_plus_bk_adj) {
      n_unstable <- n_unstable_base
    } else {
      n_unstable <- n_unstable_no_unit
    }
  }

  if (verbose) {
    .dynhr_cat("  Eigenvalues:", n_unstable_base, "unstable_finite,",
        n_on_unit, "on_unit_circle,", n_unstable, "total_unstable\n")
    .dynhr_cat("  Required stable:", n_minus, "\n")
  }

  if (verbose) {
    # -- Eigenvalue diagnostic --
    ev <- qz_result$eigenvalues
    ev_mod <- Mod(ev)
    ev_ord <- order(ev_mod)
    tol_tag <- 1e-6
    .dynhr_cat("  Eigenvalue moduli (sorted):\n")
    for (j in ev_ord) {
      tag <- if (ev_mod[j] < 1 - tol_tag) "S"
             else if (abs(ev_mod[j] - 1.0) < tol_tag) "~1"
             else "U"
      .dynhr_cat(sprintf("    [%2d] |??| = %.10f  %s\n", j, ev_mod[j], tag))
    }
    .dynhr_cat("  n_unstable reported by .solve_qz:", n_unstable, "\n")
    # -----------------------------
  }

  if (verbose) {
    .dynhr_cat("  n_plus (pencil):", n_plus, " n_plus_bk (Jacobian):", n_plus_bk,
        " n_plus_bk_adj (model-based):", n_plus_bk_adj,
        " n_unstable:", n_unstable, "\n")
    .dynhr_cat("    model: n_fwd=", n_fwd_model, " n_mix=", n_mix_model,
        " n_pred_mix=", n_pred_mix_model, "\n")
  }

  bk_ok <- (n_unstable == n_plus_bk_adj)

  # If the model-based count doesn't match, try the alternative count
  # that excludes AUX_LEAD forward-only variables.  AUX_LEAD vars are
  # created for lead > 1 (e.g. k(+2) => AUX_LEAD_k_1), and their
  # forward-only classification is a computational artifact, not a
  # genuine jump decision.
  if (!bk_ok && n_unstable == n_plus_bk_alt) {
    bk_ok <- TRUE
    n_plus_bk_adj <- n_plus_bk_alt
    if (verbose) {
      .dynhr_cat("  BK satisfied using n_plus_bk_alt (excl. AUX forward-only):",
          n_plus_bk_alt, "\n")
    }
  }

  if (!bk_ok) {
    # Use n_plus_bk_adj for the error message (either the model-based
    # count that was tried first, or the alt that was tried second).
    msg <- if (n_unstable > n_plus_bk_adj) {
      sprintf(
        "Blanchard-Kahn violation: %d unstable roots but %d forward variables (NO SOLUTION).",
        n_unstable, n_plus_bk_adj
      )
    } else {
      sprintf(
        "Blanchard-Kahn violation: %d unstable roots but %d forward variables (INDETERMINACY).",
        n_unstable, n_plus_bk_adj
      )
    }
    .dynhr_warn(msg, " Returning DR with bk_satisfied=FALSE.")
    bk_ok <- FALSE
    # Continue to compute decision rules so callers can inspect the result
    # and decide how to handle (e.g. OSR loss function returns a penalty).
  }

  # ------------------------------------------------------------------
  # Step 6: Extract decision rules from QZ decomposition
  # ------------------------------------------------------------------
  Z <- qz_result$Z
  T_mat <- qz_result$T
  S_mat <- qz_result$S

  if (n_minus > 0) {
    Z11 <- Z[1:n_minus, 1:n_minus, drop = FALSE]
    T11 <- T_mat[1:n_minus, 1:n_minus, drop = FALSE]
    S11 <- S_mat[1:n_minus, 1:n_minus, drop = FALSE]

    ## Rank truncation here means the QZ blocks are numerically singular, so
    ## `g_minus_y` below is built from a PSEUDO-inverse rather than an inverse
    ## -- the returned rule is then only one of infinitely many solutions.
    ##
    ## Blanchard-Kahn has TWO parts: the root COUNT (checked in step 5) and the
    ## RANK condition, which is exactly `Z11` (equivalently `Z22`) nonsingular
    ## -- the unstable deflating subspace must be spanned by the jump
    ## variables. Before 0.9.4 only `.safe_inv()` noticed, with a warning, and
    ## `bk_satisfied` stayed TRUE, so the pseudo-inverse artefact was fed
    ## straight to the Kalman filter and estimation could accept such points.
    ## Record the failure and flip `bk_satisfied` below (see `bk_rank_ok`).
    ## One SVD serves both the rank test and the pseudo-inverse below.
    z11_svd <- svd(Z11)
    z11_sv  <- z11_svd$d
    bk_rank_ok <- length(z11_sv) > 0L && all(is.finite(z11_sv)) &&
      min(z11_sv) > 1e-12 * max(z11_sv)

    Z11_inv <- .safe_inv(Z11, warn_label = "solve_perturbation: QZ block Z11",
                         sv = z11_svd)
    T11_inv <- .safe_inv(T11, warn_label = "solve_perturbation: QZ block T11")

    g_minus_y <- Re(Z11 %*% T11_inv %*% S11 %*% Z11_inv)

    if (n_plus > 0) {
      Z21 <- Z[(n_minus + 1):p, 1:n_minus, drop = FALSE]
      g_plus_y <- Re(Z21 %*% Z11_inv)
    } else {
      g_plus_y <- matrix(0, nrow = 0, ncol = n_minus)
    }
  } else {
    g_minus_y <- matrix(0, nrow = 0, ncol = 0)
    g_plus_y  <- matrix(0, nrow = 0, ncol = 0)
    bk_rank_ok <- TRUE
  }

  ## BK rank condition (see the `bk_rank_ok` note above). A rank failure makes
  ## the returned rule non-unique, so it is NOT a solution: report it the same
  ## way a root-count violation is reported, i.e. bk_satisfied = FALSE, so that
  ## every `isTRUE(dr$bk_satisfied)` gate (make_log_posterior, the Kalman
  ## likelihood path, order-2/3 recursions, ...) rejects the point.
  if (!bk_rank_ok) {
    .dynhr_warn(
      "Blanchard-Kahn RANK condition violated: the QZ block Z11 is singular, ",
      "so the decision rule is a pseudo-inverse artefact and is not unique. ",
      "Returning DR with bk_satisfied=FALSE.",
      class = "dynhr_warning_bk_rank")
    bk_ok <- FALSE
  }

  # ------------------------------------------------------------------
  # Step 6a (post-processing): Correct QZ deflating-subspace mixing
  # for repeated eigenvalues.
  #
  # When the pencil has repeated eigenvalues (e.g. 0.75 from both the
  # eps_pref AR(1) and structural Calvo dynamics), the QZ deflating
  # subspace is non-unique.  Different LAPACK implementations may
  # select different bases for the same 2D eigenspace, causing
  # cross-contamination of ghx columns.  Here we restore the known
  # pure-AR(1) structure for exogenous state variables whose columns
  # have been contaminated.
  #
  # Only the eps_pref column is known to be affected in this model
  # (its rho=0.75 coincides with the Calvo structural eigenvalue).
  # Additional entries can be added as they are identified by
  # golden-comparison tests.  If the model does not have the
  # specified variable or parameter, the entry is silently skipped.
  # ------------------------------------------------------------------
  # NOTE: a hardcoded `ar1_contam` patch used to live here. It
  # zeroed the entire ghx column of `eps_pref` (keeping only the AR(1) diagonal
  # `rho_pref`) whenever it detected off-diagonal entries, on the theory that QZ
  # deflating-subspace basis ambiguity for repeated eigenvalues "contaminated"
  # the column. That is mathematically unfounded: the stable deflating subspace
  # is unique, so g_minus_y = Z11 T11^{-1} S11 Z11^{-1} and g_plus_y =
  # Z21 Z11^{-1} are basis-invariant. For models where the shock process
  # genuinely feeds other equations (e.g. a habit Euler `... + eps_pref`), the
  # off-diagonals are REAL economic transmission; zeroing them produced an
  # INVALID decision rule (a ghx that violates the model equations). On
  # 03j_no_omega_cp_est this dropped the entire preference-shock transmission,
  # giving a stochastically-singular Kalman innovation covariance and -Inf
  # log-likelihood. The patch is removed; the QZ solution is already correct.

  # ------------------------------------------------------------------
  # Step 6b: Build ghx_dyn (n_d x n_minus) for dynamic variables
  # ------------------------------------------------------------------
  if (n_minus > 0) {
    ghx_dyn <- matrix(0, nrow = n_d, ncol = n_minus)

    row_ptr <- 0
    if (n_bkw > 0) {
      ghx_dyn[1:n_bkw, ] <- g_minus_y[1:n_bkw, , drop = FALSE]
      row_ptr <- n_bkw
    }
    if (n_mix > 0) {
      ghx_dyn[(row_ptr + 1):(row_ptr + n_mix), ] <-
        g_minus_y[(n_bkw + 1):n_minus, , drop = FALSE]
      row_ptr <- row_ptr + n_mix
    }
    if (n_fonly > 0) {
      ghx_dyn[(row_ptr + 1):n_d, ] <-
        g_plus_y[(n_mix + 1):n_plus, , drop = FALSE]
    }
  } else {
    ghx_dyn <- matrix(0, nrow = n_d, ncol = 0)
  }

  # ------------------------------------------------------------------
  # Step 7: Recover static variable responses
  # ------------------------------------------------------------------
  if (n_s > 0 && n_minus > 0) {
    ## Same caveat as the QZ blocks above: a truncated R_block means the
    ## static-variable block is numerically singular and ghx_s is a
    ## least-norm, not the unique, solution.
    R_inv <- .safe_inv(R_block,
                       warn_label = "solve_perturbation: static block R_block")
    if (n_plus > 0) {
      gpy_gmy <- g_plus_y %*% g_minus_y
    } else {
      gpy_gmy <- matrix(0, nrow = 0, ncol = n_minus)
    }
    rhs <- matrix(0, nrow = n_s, ncol = n_minus)
    if (n_plus > 0) rhs <- rhs + Ap_s %*% gpy_gmy
    rhs <- rhs + A0s_d %*% ghx_dyn
    if (n_minus > 0) rhs <- rhs + Am_s
    ghx_s <- -R_inv %*% rhs
  } else if (n_s > 0) {
    ghx_s <- matrix(0, nrow = n_s, ncol = 0)
  } else {
    ghx_s <- matrix(0, nrow = 0, ncol = n_minus)
  }

  # ------------------------------------------------------------------
  # Step 8: Assemble full ghx and reorder to original variable order
  # ------------------------------------------------------------------
  ghx_reordered <- rbind(ghx_s, ghx_dyn)  # n x n_minus

  # Permute rows back to original variable order
  ghx_full <- ghx_reordered[inv_perm, , drop = FALSE]

  # Permute columns: state vars in reordered order are [idx_bkw, idx_mix]
  state_vars_reordered <- c(idx_bkw, idx_mix)
  state_idx <- which(sys$is_pred | sys$is_mixed)
  col_perm <- match(state_idx, state_vars_reordered)
  if (n_minus > 0 && !any(is.na(col_perm))) {
    ghx <- ghx_full[, col_perm, drop = FALSE]
  } else {
    ghx <- ghx_full
  }

  # ------------------------------------------------------------------
  # Step 9: Compute ghu (shock impact matrix)
  # ------------------------------------------------------------------
  P <- matrix(0, nrow = n, ncol = n)
  if (n_minus > 0) {
    P[, state_idx] <- ghx
  }

  ## Plain LU, tol = 0 (Dynare's backslash): see .solve_ghu_lu. Base solve()'s
  ## default rcond refusal used to route an ill-conditioned but NONSINGULAR M
  ## to a silent truncated-SVD pseudo-inverse, i.e. a wrong ghu marked
  ## bk_satisfied = TRUE. Only an exactly singular M (zero LU pivot) falls
  ## back now, with a warning, and the rule is then flagged invalid below.
  M <- sys$f_zero + sys$f_plus %*% P
  ghu_sol <- .solve_ghu_lu(M, -sys$f_exo,
                           "solve_perturbation: ghu system f_zero + f_plus P")
  ghu <- ghu_sol$x
  if (ghu_sol$singular) bk_ok <- FALSE

  # NOTE: a hardcoded `shock_ar1_map` patch used to live here. It
  # zeroed the ghu column of `eps_pref_` (keeping only the unit impact on
  # `eps_pref`), on the false premise that a shock entering a pure-AR(1)
  # equation "should only" hit that AR(1) variable. But when the AR(1) variable
  # feeds other equations contemporaneously (e.g. the preference shock enters
  # the eps_pref state which enters the Euler), the shock DOES have a
  # contemporaneous impact on those variables, which `ghu = solve(M, -f_exo)`
  # computes correctly. Zeroing it dropped the preference shock's
  # contemporaneous transmission and corrupted the likelihood. Removed (see the
  # companion ghx `ar1_contam` note above).

  # ------------------------------------------------------------------
  # Step 9b: Zero ghx columns for trivially-constant state variables
  #
  # A state variable v is trivially constant if its row in both ghx
  # and ghu is numerically zero: v does not move in response to any
  # lagged state or shock.  In that case, v is identically 0 for all
  # t >= 0 (given a zero steady state), so the ghx column for v
  # (how v's lagged value propagates to other variables) is spurious
  # and should be zeroed.
  #
  # Canonical case: ADPM2007 PIE_BAR = 0.  PIE_BAR(-1) appears in
  # the Robs equation, giving PIE_BAR a structural lag and a nonzero
  # f_minus column.  The perturbation solver computes a spurious
  # ghx[:, PIE_BAR] ≈ 2.16; Dynare constant-folds PIE_BAR away and
  # gets 0.  Zeroing the column here matches Dynare's output without
  # changing H or IRFs (PIE_BAR is always 0, so its lagged value
  # never contributes to any forecast).
  #
  # Safety: we do NOT prune the state from the vector (state_idx is
  # unchanged) to avoid re-dimensioning the companion matrix.  We only
  # zero the column, which is always the correct value for a constant.
  #
  # Iid shocks (e.g. ireland_2004 zt with rho_z=0) have ghx[v,] = 0
  # but ghu[v,] != 0, so they are NOT zeroed -- matching Dynare which
  # keeps iid shock states (harmless zero-root state).
  #
  # Scope: Dynare 7.1 folds v away ONLY when an equation
  # reads literally `v = 0` (either side, after constant simplification:
  # `v = 0`, `0 = v`, `v = 0*y` are folded; `rho*v = 0` and `v = rho`
  # are NOT -- v stays a state with its true, non-zero ghx column).  So
  # a zero ghx/ghu ROW alone is not enough: a state that is zero along
  # every path from the steady state can still carry a real column.
  # The canonical case is a Ramsey multiplier whose FOC pins it to zero
  # (`MULT_2*sigma = 0`): MULT_2(-1) enters the other FOCs, Dynare
  # reports the column, and the OBC slack rule needs it after a period
  # in which a constraint made MULT_2 non-zero.  Zeroing it gave a
  # discretion-like rule for that state.
  # ------------------------------------------------------------------
  if (n_minus > 0) {
    const_tol <- 1e-10
    for (ci in seq_len(n_minus)) {
      vi <- state_idx[ci]
      if (max(abs(ghx[vi, ])) < const_tol && max(abs(ghu[vi, ])) < const_tol &&
          .is_literal_zero_endo(model$equations, endo[vi])) {
        ghx[, ci] <- 0
      }
    }
  }

  # ------------------------------------------------------------------
  # Step 10: Set names and return DecisionRules object
  # ------------------------------------------------------------------
  if (n_minus > 0) {
    rownames(ghx) <- endo
    colnames(ghx) <- endo[state_idx]
  } else {
    ghx <- matrix(0, nrow = n, ncol = 0)
    rownames(ghx) <- endo
  }
  rownames(ghu) <- endo
  if (n_exo > 0) colnames(ghu) <- sys$exo_names

  n_state <- length(state_idx)

  ## Post-solve stability guard.
  ## The BK count (n_unstable == n_plus_bk_adj) can be satisfied while the QZ
  ## ordering at a near-boundary draw yields a numerically inconsistent decision
  ## rule whose STATE TRANSITION ghx[state_idx, ] is actually EXPLOSIVE (spectral
  ## radius >> 1). Such a "solution" is invalid -- the model has no bounded
  ## equilibrium there -- yet it would be marked bk_satisfied = TRUE and fed to
  ## the Kalman filter, where it yields a garbage (non-stationary) likelihood
  ## after a slow diffuse/univariate fallback (the dominant NZSIM mode-finding
  ## cost: ~0.5 s/eval on such draws). Verify the realized state transition is
  ## non-explosive and flip to bk_satisfied = FALSE otherwise, so callers (e.g.
  ## make_log_posterior) reject it as -Inf. The 1 + 1e-6 margin admits genuine
  ## unit-root / trend models (state radius ~ 1).
  ##
  ## The radius is taken from the stable QZ eigenvalues this solve already has
  ## whenever it is clearly away from the unit circle (more than
  ## .STATE_RADIUS_BAND from 1, where the two computations -- which agree to
  ## ~1e-13 across the model corpus -- cannot land on different sides of either
  ## 1 + 1e-6 here or the 1 - 1e-6 stationarity test in kalman_filter()); only
  ## a radius that close to 1 pays for the explicit eigen() of the state block.
  ## The value is kept on the decision rule, together with the block it
  ## describes, so kalman_filter() does not recompute it.
  state_radius <- NULL
  if (bk_ok && n_state > 0L) {
    tt_blk <- ghx[state_idx, , drop = FALSE]
    sr_qz  <- .qz_state_radius(qz_result$eigenvalues, n_state)
    exact  <- !(is.finite(sr_qz) && abs(sr_qz - 1) > .STATE_RADIUS_BAND)
    state_sr <- if (exact) {
      tryCatch(
        max(Mod(eigen(tt_blk, symmetric = FALSE, only.values = TRUE)$values)),
        error = function(e) NA_real_)
    } else sr_qz
    if (is.finite(state_sr))
      state_radius <- list(tt = tt_blk, radius = state_sr, exact = exact)
    if (is.finite(state_sr) && state_sr > 1 + 1e-6) {
      if (verbose)
        .dynhr_cat(sprintf(paste0("  Post-solve guard: realized state transition is ",
                           "explosive (radius %.4g > 1); bk_satisfied = FALSE.\n"),
                    state_sr))
      bk_ok <- FALSE
    }
  }

  dr <- list(
    ghx          = ghx,
    ghu          = ghu,
    ys           = ss,
    endo_names   = endo,
    exo_names    = sys$exo_names,
    state_vars   = sys$state_vars,
    state_idx    = state_idx,
    n_state      = n_state,
    n_stable     = n_state,
    n_exo        = n_exo,
    eigenvalues  = qz_result$eigenvalues,
    state_radius = state_radius,
    n_unstable   = n_unstable,
    bk_satisfied = bk_ok,
    ## TRUE when BK failed specifically through the RANK condition (singular
    ## QZ block Z11) rather than the root count. D39 classifies on this
    ## instead of matching warning text.
    bk_rank_deficient = !bk_rank_ok,
    ## TRUE when the ghu system M = f_zero + f_plus P was EXACTLY singular
    ## (zero LU pivot), so ghu is a pseudo-inverse artefact and bk_satisfied
    ## was set FALSE (see .solve_ghu_lu).
    ghu_singular = ghu_sol$singular
  )
  class(dr) <- "DecisionRules"

  if (verbose) {
    .dynhr_cat("Decision rules computed.\n")
    .dynhr_cat("  ghx:", nrow(dr$ghx), "x", ncol(dr$ghx), "\n")
    .dynhr_cat("  ghu:", nrow(dr$ghu), "x", ncol(dr$ghu), "\n")
  }

  dr
}
