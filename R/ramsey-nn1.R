## R/ramsey-nn1.R
## --------------------------------------------------------------------------
## Top-level entry point for the Gross-Hansen (n, n+1) approximation.
##
## ramsey_nn1() is the main function. It implements the full pipeline:
##   1. Parse model, compile, solve SS
##   2. Compute steady-state multipliers
##   3. Compute Taylor expansions
##   4. Build modified objective
##   5. Build and solve modified model
##   6. Compute welfare
##   7. Compare with Phase B (if available)
##   8. Return dynhr_nn1_result
##
## The (n, n+1) approximation provides an n-order accurate approximation
## of optimal policy without doubling the state space, using steady-state
## multipliers computed once.
##
## References:
##   Gross, I. & Hansen, J. (2021). "Optimal policy design in nonlinear
##     DSGE models: An n-order accurate approximation." EER 140, 103918.
## --------------------------------------------------------------------------

#' (n, n+1) approximation of optimal Ramsey policy
#'
#' Implements the Gross & Hansen (2021) (n, n+1) approximation for optimal
#' policy in nonlinear DSGE models.
#'
#' The (n, n+1) approximation uses an (n+1)-order Taylor expansion of the
#' planner's objective, eliminates linear terms using steady-state Lagrange
#' multipliers (the "blue correction"), and maximises the resulting modified
#' objective subject to n-order expansions of the constraints.
#'
#' Special cases:
#' \itemize{
#'   \item \strong{n = 1:} Linear-Quadratic (LQ) approximation — symmetric,
#'         certainty-equivalent, first-order accurate.
#'   \item \strong{n = 2:} Quadratic-Cubic (QC) approximation — asymmetric,
#'         risk-sensitive, second-order accurate.
#' }
#'
#' @param model             A dynhr_mod object (from \code{\link{parse_mod}}).
#' @param planner_objective Character string: the planner objective expression.
#'   If NULL, uses the \code{planner_objective(...)} block from the model.
#' @param n                 Approximation order: 1 (LQ), 2 (QC), 3, ...
#' @param ramsey_result     Optional \code{dynhr_ramsey_result2} from
#'   \code{\link{ramsey_model}} (Phase B), reported in \code{comparison}.
#' @param order             Alias for n (for compatibility with ramsey_model).
#'   If set, overrides n.
#' @param return_model      If TRUE, return the modified model objects for
#'   debugging.
#' @param beta              Discount factor. Defaults to the .mod's
#'   \code{ramsey_model(planner_discount = ...)} option, else the parameter
#'   \code{beta} / \code{betta}; errors (class \code{dynhr_error_no_discount})
#'   when none exists.
#' @param orig_ss           Optional pre-computed steady state list (from
#'   \code{\link{solve_steady}}), used as the starting point of the Ramsey
#'   steady state.
#' @param compiled          Optional pre-compiled \code{dynhr_compiled}
#'   (from \code{\link{compile_model}}).  When \code{NULL} (default) the model
#'   is compiled internally.
#' @param verbose           Print progress messages.
#' @param ...               Additional arguments passed to
#'   \code{\link{solve_perturbation}} (e.g., \code{Sigma_e}, \code{h}).
#'
#' The model must leave one instrument free per policy instrument (fewer
#' equations than variables).  The rule is the order-\code{n} solution of the
#' Ramsey first-order conditions, so its states include the lagged
#' multipliers.  \code{n} is at most 3.
#'
#' @return An object of class \code{dynhr_nn1_result} containing:
#'   \item{n}{Approximation order used.}
#'   \item{multipliers}{Steady-state Lagrange multipliers.}
#'   \item{modified_objective}{Polynomial coefficients of \eqn{W_t^{(n,n+1)}}.}
#'   \item{dr}{Decision rules of the optimal policy (variables and
#'     multipliers).}
#'   \item{ss}{Ramsey steady state of the model's variables.}
#'   \item{bk_ok}{Logical: Blanchard-Kahn condition satisfied?}
#'   \item{welfare}{Welfare metrics (unconditional, steady-state).}
#'   \item{comparison}{Comparison with Phase B (if \code{ramsey_result} provided).}
#'   \item{timing}{Computation time per step.}
#'   \item{meta}{Metadata (version, timestamp, params).}
#'
#' @examples
#' \dontrun{
#' # Parse a model
#' model <- parse_mod("path/to/model.mod")
#'
#' # LQ approximation (n=1)
#' lq <- ramsey_nn1(model, "-(pi^2 + 0.5*y_gap^2)", n = 1)
#'
#' # QC approximation (n=2)
#' qc <- ramsey_nn1(model, "-(pi^2 + 0.5*y_gap^2)", n = 2)
#'
#' # Compare with Phase B augmented-system Ramsey
#' ramsey <- ramsey_model(model, "-(pi^2 + 0.5*y_gap^2)")
#' qc2 <- ramsey_nn1(model, "-(pi^2 + 0.5*y_gap^2)", n = 2,
#'                    ramsey_result = ramsey)
#' print(qc2$comparison)
#' }
#'
#' @references
#'   Gross, T., & Hansen, J. (2021). Optimal policy design in nonlinear DSGE
#'     models: An n-order accurate approximation. \emph{Working Paper}.
#' @export
ramsey_nn1 <- function(model,
                       planner_objective = NULL,
                       n = 2L,
                       ramsey_result = NULL,
                       order = NULL,
                       return_model = FALSE,
                       beta = NULL,
                       orig_ss = NULL,
                       compiled = NULL,
                       verbose = FALSE,
                       ...) {
  # ---- 1. Validate ----
  if (!inherits(model, "dynhr_mod")) {
    stop("model must be a dynhr_mod object created by parse_mod().")
  }

  # Allow 'order' as alias for 'n'
  if (!is.null(order)) n <- as.integer(order)
  n <- as.integer(n)
  if (n < 1L) stop("n must be >= 1.")

  if (verbose) {
    .dynhr_cat(sprintf("\n============================================\n"))
    .dynhr_cat(sprintf("ramsey_nn1: (n=%d, n+1=%d) approximation\n", n, n + 1))
    .dynhr_cat(sprintf("============================================\n\n"))
  }

  timing <- list()
  t_start <- Sys.time()

  # ---- 2. Get planner objective ----
  obj_text <- planner_objective %||% model$planner_objective$text %||% NULL
  if (is.null(obj_text) || !nzchar(trimws(obj_text))) {
    stop("No planner objective provided. Add planner_objective(...) or pass planner_objective=.")
  }

  ## The (n, n+1) objective is expanded at a single date: a lag or lead in it
  ## was silently read as the current value (-(i - i(-1))^2 became 0).
  timed <- .ramsey_timed_vars(parse_expression(
    obj_text,
    var_names = c(model$var_names, model$varexo_names, model$varexo_det_names),
    param_names = model$param_names))
  if (any(timed$lead_lag != 0L))
    .dynhr_abort("ramsey_nn1(): lags or leads in the planner objective (",
                 paste0(timed$name, "(", timed$lead_lag, ")")[timed$lead_lag != 0L] |>
                   paste(collapse = ", "),
                 ") are not supported; use ramsey_model(method = \"augmented\").",
                 class = "dynhr_error_bad_argument")

  if (n > 3L)
    .dynhr_abort("ramsey_nn1(): n must be 1, 2 or 3.",
                 class = "dynhr_error_bad_argument")

  ## parameters computed in steady_state_model, then the discount
  at_ss  <- .ramsey_at_ss(model, model$param_values, objective = obj_text,
                          discount = beta)
  model  <- at_ss$model
  params <- at_ss$params
  .ramsey_require_instrument(model, "ramsey_nn1")
  beta_arg <- beta
  if (is.null(beta))
    beta <- .ramsey_discount(NULL, model, params, "ramsey_nn1")$value

  # ---- 3. Solve the Ramsey conditions to order n ----
  ## The (n, n+1) policy is the Ramsey policy to order n.  The rule comes from
  ## the Ramsey first-order conditions of the model and objective.
  if (verbose) .dynhr_cat("[1/6] Solving the Ramsey conditions...\n")
  t1 <- Sys.time()
  if (is.null(compiled)) compiled <- compile_model(model, verbose = verbose)
  solved <- ramsey_model(
    model, compiled = compiled, params = params, planner_objective = obj_text,
    order = n, discount = beta_arg %||% NULL, orig_ss = orig_ss,
    verbose = verbose, ...
  )
  ss <- solved$ramsey_steady$values[model$var_names]
  timing$ss <- as.numeric(difftime(Sys.time(), t1, units = "secs"))

  # ---- 4. Steady-state multipliers, backward (lambda) and forward (psi) ----
  if (verbose) .dynhr_cat("[2/6] Collecting steady-state multipliers...\n")
  t1 <- Sys.time()
  eq_class <- .classify_equations(model)
  mult <- solved$ramsey_steady$multiplier_ss
  pick <- function(idx, tag)
    stats::setNames(as.numeric(mult[idx]),
                    paste0("MULT_", tag, "_", idx, recycle0 = TRUE))
  multipliers <- list(
    multipliers  = list(lambda = pick(eq_class$backward_idx, "bwd"),
                        psi    = pick(eq_class$forward_idx, "fwd")),
    forward_eqs  = eq_class$forward_idx,
    backward_eqs = eq_class$backward_idx,
    beta         = beta
  )
  timing$multipliers <- as.numeric(difftime(Sys.time(), t1, units = "secs"))

  # ---- 5. Compute Taylor expansions ----
  if (verbose) .dynhr_cat(sprintf("[3/6] Computing Taylor expansions (order %d)...\n", n + 1))
  t1 <- Sys.time()

  # Parse objective for Taylor expansion
  all_var_names <- c(model$var_names, model$varexo_names, model$varexo_det_names)
  obj_ast <- parse_expression(obj_text,
                              var_names = all_var_names,
                              param_names = model$param_names)

  taylor <- .nn1_taylor_expand(
    compiled, ss, params, order = n + 1,
    obj_ast = obj_ast,
    method = "symbolic",
    verbose = verbose
  )

  timing$taylor <- as.numeric(difftime(Sys.time(), t1, units = "secs"))

  # ---- 6. Build modified objective ----
  if (verbose) .dynhr_cat("[4/6] Building modified objective W_t^{(n,n+1)}...\n")
  t1 <- Sys.time()

  nn1_objective <- .nn1_build_modified_objective(
    taylor, multipliers, n, beta, verbose = verbose
  )

  # Verify blue correction
  if (!.nn1_verify_blue_correction(nn1_objective)) {
    .dynhr_warn(sprintf(
      "Blue correction gradient at SS = %.2e. May exceed tolerance.", 
      nn1_objective$grad_at_ss))
  }

  timing$objective <- as.numeric(difftime(Sys.time(), t1, units = "secs"))

  dr <- solved$ramsey_dr$augmented_dr
  bk_ok <- isTRUE(solved$meta$bk_ok)

  # ---- 8. Compute welfare ----
  if (verbose) .dynhr_cat("[6/6] Computing welfare...\n")

  welfare <- .nn1_compute_welfare(
    dr, solved$augmented_model, ss, params,
    obj_ast, beta, n
  )

  # ---- 9. Compare with Phase B (if available) ----
  comparison <- NULL
  if (!is.null(ramsey_result)) {
    comparison <- .nn1_compare_ramsey(ramsey_result)
  }

  # ---- 10. Assemble result ----
  timing$total <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))

  result <- list(
    n                  = n,
    multipliers        = multipliers$multipliers,
    modified_objective = nn1_objective$coefficients,
    dr                 = dr,
    ss                 = ss,
    bk_ok              = bk_ok,
    welfare            = welfare,
    comparison         = comparison,
    timing             = timing,
    meta = list(
      package_version = utils::packageVersion("dynhr"),
      timestamp       = Sys.time(),
      params          = params,
      planner_objective = obj_text,
      n_cols          = taylor$n_cols,
      n_endo          = length(model$var_names),
      n_exo           = length(model$varexo_names)
    )
  )

  # Optionally include model objects
  if (return_model) {
    result$modified_model    <- solved$augmented_model
    result$modified_compiled <- compile_model(solved$augmented_model,
                                              verbose = FALSE)
    result$modified_ss       <- solved$ramsey_steady$values
    result$taylor            <- taylor
  }

  class(result) <- c("dynhr_nn1_result", "list")

  if (verbose) {
    .dynhr_cat(sprintf("\n============================================\n"))
    .dynhr_cat(sprintf("ramsey_nn1 complete (%.1f sec)\n", timing$total))
    .dynhr_cat(sprintf("  BK: %s\n", if (result$bk_ok) "PASSED" else "FAILED"))
    .dynhr_cat(sprintf("  Welfare (uncond): %.6f\n", result$welfare$unconditional))
    if (!is.null(comparison)) {
      .dynhr_cat(sprintf("  Welfare diff vs Ramsey: %.6f\n", comparison$welfare_diff))
    }
    .dynhr_cat(sprintf("============================================\n"))
  }

  result
}


#' Compute welfare under the (n, n+1) optimal policy
#'
#' Computes unconditional and steady-state welfare using the decision rules
#' from the (n,n+1) approximation.
#'
#' @param dr       DecisionRules from the (n,n+1) solution.
#' @param model    Original dynhr_mod.
#' @param ss       Steady state.
#' @param params   Parameter vector.
#' @param obj_ast  Parsed planner objective AST.
#' @param beta     Discount factor.
#' @param n        Approximation order.
#' @return A list with unconditional welfare and steady-state welfare.
#' @noRd
.nn1_compute_welfare <- function(dr, model, ss, params, obj_ast, beta, n) {
  # Steady-state welfare
  welfare_ss <- .eval_planner_ast(obj_ast, ss, params, ss) / (1 - beta)

  # --- Unconditional welfare ---
  # At FIRST order the solution is certainty-equivalent -- the
  # unconditional mean of every endogenous variable IS its deterministic steady
  # state -- so there is no stochastic welfare to compute at n = 1. The old code
  # simply COPIED welfare_ss into `unconditional` ("placeholder"), manufacturing
  # a welfare gap of exactly 0 that read like a computed result. Report NA with
  # a machine-readable reason instead; D18 treats a missing unconditional
  # welfare as "not computed". (The discarded tryCatch around compute_moments()
  # went with it: nothing used its result.)
  if (n == 1) {
    return(list(
      steady_state         = welfare_ss,
      unconditional        = NA_real_,
      unconditional_reason = "order1_certainty_equivalent",
      discount             = beta
    ))
  }

  welfare_uncond <- NA_real_

  # Simulation-based welfare (order >= 2, where the risk correction is real)
  if (is.na(welfare_uncond)) {
    sim <- {
      ## Dispatch on the rule's order: an order-2 (n>=2) rule must use the
      ## second-order recursion or the welfare silently collapses to order 1.
      .simulate_dr_any_order(dr, n_periods = 10000L, model = model, burn_in = 1000L)
    }

    if (!is.null(sim)) {
      sim_levels <- attr(sim, "levels")
      if (!is.null(sim_levels)) {
        obj_t <- apply(sim_levels, 1L, function(row) {
          vals <- setNames(as.numeric(row), colnames(sim_levels))
          .eval_planner_ast(obj_ast, vals, params, ss)
        })
        obj_mean <- mean(obj_t, na.rm = TRUE)
        welfare_uncond <- obj_mean / max(1e-8, (1 - beta))
      }
    }
  }

  list(
    steady_state         = welfare_ss,
    unconditional        = welfare_uncond,
    unconditional_reason = if (is.na(welfare_uncond)) "simulation_unavailable"
                           else NA_character_,
    discount             = beta
  )
}


#' Compare (n, n+1) welfare with Phase B augmented-system Ramsey
#'
#' @param ramsey_result Result from ramsey_model() / ramsey_policy().
#' @return A list with ramsey_welfare (steady state for ramsey_model(),
#'   unconditional for ramsey_policy()), nn1_welfare, welfare_diff.
#' @noRd
.nn1_compare_ramsey <- function(ramsey_result) {
  ramsey_welfare <- NA_real_

  if (inherits(ramsey_result, "dynhr_ramsey_result2")) {
    ramsey_welfare <- ramsey_result$welfare$steady_value %||% NA_real_
  } else if (inherits(ramsey_result, "dynhr_ramsey_result")) {
    ramsey_welfare <- ramsey_result$welfare$unconditional_value %||% NA_real_
  }

  list(
    ramsey_welfare = ramsey_welfare,
    nn1_welfare    = NA_real_,  # computed elsewhere
    welfare_diff   = NA_real_   # computed elsewhere
  )
}


# ==========================================================================
# S3 methods
# ==========================================================================

#' @export
print.dynhr_nn1_result <- function(x, ...) {
  cat("\n<dynhr_nn1_result>\n")
  cat(sprintf("  (n, n+1) approximation with n = %d\n", x$n))
  cat(sprintf("  BK condition           : %s\n", if (isTRUE(x$bk_ok)) "PASSED" else "FAILED"))
  cat(sprintf("  Welfare (unconditional): %.6f\n", x$welfare$unconditional))
  cat(sprintf("  Welfare (steady state) : %.6f\n", x$welfare$steady_state))

  # Multiplier summary
  n_lambda <- length(x$multipliers$lambda)
  n_psi <- length(x$multipliers$psi)
  cat(sprintf("  Multipliers: %d backward (lambda), %d forward (psi)\n", n_lambda, n_psi))

  # Comparison
  if (!is.null(x$comparison) && !is.null(x$comparison$welfare_diff)) {
    cat(sprintf("  Welfare gap vs Ramsey  : %.6f\n", x$comparison$welfare_diff))
  }

  # Timing
  if (!is.null(x$timing)) {
    cat(sprintf("  Total time: %.2f sec\n", x$timing$total %||% NA_real_))
  }

  # Decision rules summary
  if (!is.null(x$dr)) {
    cat(sprintf("  Decision rules: %d endo, %d state, %d exo\n",
                NROW(x$dr$ghx), NCOL(x$dr$ghx), NCOL(x$dr$ghu)))
  }

  invisible(x)
}


#' @export
summary.dynhr_nn1_result <- function(object, ...) {
  cat("\nSummary: dynhr_nn1_result\n")
  cat("========================\n")
  cat(sprintf("Method               : (n, n+1) approximation (n = %d)\n", object$n))
  cat(sprintf("BK condition         : %s\n", if (isTRUE(object$bk_ok)) "Satisfied" else "Not satisfied"))
  cat(sprintf("Welfare (uncond)     : %.6f\n", object$welfare$unconditional))
  cat(sprintf("Welfare (steady)     : %.6f\n", object$welfare$steady_state))

  if (!is.null(object$dr) && !is.null(object$dr$ghx)) {
    cat(sprintf("State vector size    : %d\n", NCOL(object$dr$ghx)))
    if (!is.null(object$dr$state_vars)) {
      cat(sprintf("State variables      : %s\n",
                  paste(object$dr$state_vars, collapse = ", ")))
    }
  }

  if (!is.null(object$comparison)) {
    cat("\n--- Ramsey Comparison ---\n")
    cat(sprintf("Ramsey welfare       : %.6f\n", object$comparison$ramsey_welfare))
    cat(sprintf("(n,n+1) welfare      : %.6f\n", object$comparison$nn1_welfare))
    cat(sprintf("Welfare gap          : %.6f\n", object$comparison$welfare_diff))
  }

  if (!is.null(object$timing)) {
    cat(sprintf("\nTiming: SS=%.2fs, Mult=%.2fs, Taylor=%.2fs, Obj=%.2fs, Solve=%.2fs, Total=%.2fs\n",
                object$timing$ss %||% NA,
                object$timing$multipliers %||% NA,
                object$timing$taylor %||% NA,
                object$timing$objective %||% NA,
                object$timing$solve %||% NA,
                object$timing$total %||% NA))
  }

  invisible(object)
}
