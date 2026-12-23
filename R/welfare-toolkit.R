## R/welfare-toolkit.R
## --------------------------------------------------------------------------
## Phase F — Full welfare evaluation toolkit
##
## Provides a suite of welfare analysis functions that work with results
## from all policy approaches:
##   - Phase B: augmented-system Ramsey (ramsey_model / dynhr_ramsey_result2)
##   - Phase B v1: simulation-based Ramsey (ramsey_policy / dynhr_ramsey_result)
##   - Phase E: (n, n+1) approximation (ramsey_nn1 / dynhr_nn1_result)
##   - Phase D: OSR (osr / dynhr_osr_result)
##   - Phase D: Discretionary (discretionary_policy / dynhr_discretionary_result)
##
## Functions:
##   welfare_ce_diff()      — Consumption-equivalent welfare difference
##   welfare_cost_of_rule() — Welfare cost of deviating from Ramsey optimum
##   welfare_decompose()    — Level + volatility decomposition (order 2)
##   conditional_welfare()  — Welfare conditional on initial state
## --------------------------------------------------------------------------


# ==========================================================================
# 1. Internal helpers
# ==========================================================================

#' Extract welfare value from a policy result object
#'
#' Supports dynhr_ramsey_result, dynhr_ramsey_result2, dynhr_nn1_result,
#' dynhr_osr_result, dynhr_discretionary_result, and plain lists with
#' a welfare element.  The unconditional value is never replaced by the
#' steady-state value: a `ramsey_model()` result, which stores none, has it
#' computed from its decision rules (linear model, quadratic objective; an
#' error otherwise).
#'
#' @param x A policy result object.
#' @param type Which welfare metric to extract: "unconditional" or "steady".
#' @param discount Discount factor used to turn a per-period loss into welfare;
#'   default: the one stored in `x`.
#' @param params Parameters that set the shock covariance of a computed value.
#' @return Numeric welfare value, or NA if unavailable.
#' @noRd
.extract_welfare <- function(x, type = c("unconditional", "steady"),
                             discount = .extract_discount(x), params = NULL,
                             model = NULL, objective = NULL) {
  type <- match.arg(type)

  if (inherits(x, "dynhr_ramsey_result")) {
    # Phase B v1: simulation-based
    switch(type,
      unconditional = x$welfare$unconditional_value %||% NA_real_,
      steady        = x$welfare$steady_value %||% NA_real_
    )
  } else if (inherits(x, "dynhr_ramsey_result2")) {
    # Phase B v2: augmented-system Ramsey
    switch(type,
      unconditional = x$welfare$unconditional %||%
        .ramsey_unconditional_welfare(x, params = params, discount = discount,
                                      model = model, objective = objective),
      steady        = x$welfare$steady_value %||% NA_real_
    )
  } else if (inherits(x, "dynhr_nn1_result")) {
    # Phase E: (n,n+1) approximation
    switch(type,
      unconditional = x$welfare$unconditional %||% NA_real_,
      steady        = x$welfare$steady_state %||% NA_real_
    )
  } else if (inherits(x, "dynhr_osr_result")) {
    # Phase D: OSR.  A variance loss is a per-period loss; the
    # planner_objective and welfare losses are already -E[W] (discounted).
    if (type == "steady") return(NA_real_)
    switch(x$objective %||% "variance",
      planner_objective = -(x$optimal_loss %||% NA_real_),
      welfare           = x$optimal_welfare %||% NA_real_,
      -(x$optimal_loss %||% NA_real_) / (1 - discount))
  } else if (inherits(x, "dynhr_discretionary_result")) {
    # Phase D: Discretionary
    ## the planner objective where there is one, else the weighted variances
    ## the rule minimises
    if (type == "steady") return(NA_real_)
    objective <- .nonblank(objective) %||% .nonblank(model$planner_objective$text)
    if (!is.null(objective) && !is.null(model))
      return(.lq_unconditional_welfare(x$dr, model, params, objective,
                                       discount))
    -.discretion_variance_loss(x) / (1 - discount)
  } else if (is.list(x) && !is.null(x$welfare)) {
    # Generic list with welfare
    switch(type,
      unconditional = x$welfare$unconditional %||% x$welfare$unconditional_value %||% NA_real_,
      steady        = x$welfare$steady %||% x$welfare$steady_value %||% x$welfare$steady_state %||% NA_real_
    )
  } else {
    NA_real_
  }
}


#' `x` if it is a non-empty string, else NULL
#' @noRd
.nonblank <- function(x) {
  if (length(x) == 1L && !is.na(x) && nzchar(trimws(x))) x
}


#' Per-period loss of a discretionary rule without a planner objective, or NA
#' @noRd
.discretion_variance_loss <- function(x) {
  vars <- x$meta$loss_vars
  if (length(vars) == 0L || is.null(x$moments)) return(NA_real_)
  v <- stats::setNames(x$moments$std_dev^2, x$dr$endo_names)
  pen <- x$meta$control_penalty %||% 0
  extra <- setdiff(x$policy_instrument, vars[x$meta$loss_weights[vars] != 0])
  sum(x$meta$loss_weights[vars] * v[vars]) + pen * sum(v[extra])
}


#' Planner objective text carried by a result object, or NULL
#' @noRd
.result_objective <- function(x) {
  text <- if (inherits(x, "dynhr_ramsey_result")) {
    x$objective$text
  } else if (inherits(x, "dynhr_nn1_result")) {
    x$meta$planner_objective
  } else if (inherits(x, "dynhr_ramsey_result2")) {
    x$augmented_result$planner_objective %||%
      x$augmented_model$planner_objective$text
  }
  if (length(text) == 1L && nzchar(trimws(text))) text
}


#' Polynomial degree of an expression AST in the model variables
#'
#' Parameters and steady-state operators are constants.  Returns Inf for
#' anything that is not a polynomial.
#' @noRd
.ast_poly_degree <- function(node, params) {
  deg <- function(n) .ast_poly_degree(n, params)
  switch(node$type,
    number = , parameter = 0,
    variable = 1,
    unaryop = if (node$op %in% c("-", "+") || deg(node$operand) == 0)
                deg(node$operand) else Inf,
    funcall = if (tolower(node$name) == "steady_state" ||
                  all(vapply(node$args, deg, numeric(1)) == 0)) 0 else Inf,
    binop = {
      l <- deg(node$left)
      r <- deg(node$right)
      switch(node$op,
        "+" = , "-" = max(l, r),
        "*" = l + r,
        "/" = if (r == 0) l else Inf,
        "^" = if (r != 0) Inf
              else if (l == 0) 0
              else {
                k <- .eval_planner_ast(node$right, list(), params, list())
                if (is.finite(k) && k >= 0 && k == round(k)) k * l else Inf
              },
        Inf)
    },
    Inf)
}


#' Unconditional welfare of a linear rule under a quadratic objective
#'
#' For a linear model the unconditional mean of the variables is the steady
#' state, so for a quadratic objective U exactly
#' E[W] = (U(ss) + 0.5 tr(H Var(z))) / (1 - discount),
#' with z the (variable, timing) pairs of the objective: a lag or lead is a
#' variable of its own, and Var(z) holds the autocovariances.
#' Aborts when the objective is not quadratic, the model is not linear (the
#' Jacobian differs between the steady state and another point) or a variable
#' of the objective has no finite variance.
#'
#' @param dr DecisionRules of the policy regime.
#' @param model The dynhr_mod `dr` solves (used for linearity and Sigma_e).
#' @param params Caller parameters (NULL: the model's).
#' @noRd
.lq_unconditional_welfare <- function(dr, model, params, objective, discount) {
  fail <- function(...) .dynhr_abort(
    "unconditional welfare cannot be computed: ", ...,
    " Use simulation-based welfare (ramsey_policy() / welfare_compute()).",
    class = "dynhr_error_welfare_unavailable")
  if (is.null(dr) || is.null(dr$ghx)) fail("the result has no decision rules.")
  if (is.null(objective) || !nzchar(trimws(objective)))
    fail("there is no planner objective (pass model = or planner_objective =).")
  p <- model$param_values
  p[names(params)] <- params
  p <- .params_at_ss(model, p)
  obj_ast <- parse_expression(objective,
      var_names = c(model$var_names, model$varexo_names),
      param_names = model$param_names)
  if (.ast_poly_degree(obj_ast, p) > 2)
    fail("the planner objective is not quadratic in the variables.")

  endo <- dr$endo_names
  obj <- .objective_timing(obj_ast)
  timed <- obj$timed
  vars <- unique(timed$name)
  if (!all(vars %in% endo))
    fail("the planner objective involves variable(s) without a decision rule: ",
         paste(setdiff(vars, endo), collapse = ", "), ".")
  ss <- stats::setNames(as.numeric(dr$ys), names(dr$ys) %||% endo)

  # A linear model has the same Jacobian at any two points.
  dyn  <- compile_model(model, verbose = FALSE)$dynamic
  dcm  <- dyn$dyn_col_map
  base <- vapply(dcm$name, function(nm)
    if (nm %in% names(ss)) ss[[nm]] else 0, numeric(1))
  names(base) <- paste0(dcm$name, ifelse(dcm$lead_lag == 0L, "__0",
    paste0(ifelse(dcm$lead_lag > 0L, "__p", "__m"), abs(dcm$lead_lag))))
  J1 <- dyn$jacobian_fn(base, p, ss)
  J2 <- dyn$jacobian_fn(base + 0.1 + 0.013 * seq_along(base), p, ss)
  if (!all(is.finite(J1), is.finite(J2)) ||
      max(abs(J1 - J2)) > 1e-8 * max(abs(J1)))
    fail("the model is not linear, so second moments of the first-order rule ",
         "do not give second-order welfare.")

  # the steady state, with every lag / lead at the level of its variable
  at <- c(as.list(ss), stats::setNames(as.list(unname(ss[timed$name])),
                                       timed$key)[timed$lead_lag != 0L])
  U0 <- .eval_planner_ast(obj$ast, at, p, at)
  if (length(vars) == 0L) return(U0 / (1 - discount))
  # central differences are exact for a quadratic, so a wide step is best
  H <- .objective_grad_hess(obj$ast, at, p, timed$key, eps = 1e-2)$H
  V <- .timed_cov(dr, model, params, timed)
  if (!all(is.finite(V[H != 0])))
    fail("a variable of the planner objective is nonstationary.")
  (U0 + 0.5 * sum(H[H != 0] * V[H != 0])) / (1 - discount)
}


#' Unconditional covariance of (variable, timing) pairs under a linear rule
#'
#' Cov(a(t+k), b(t+l)) is the autocovariance of a on b at lag k - l, taken
#' from compute_moments().  Nonstationary variables give NaN.
#'
#' @param timed data.frame(name, lead_lag, key), see .objective_timing().
#' @return Symmetric matrix with `timed$key` dimnames.
#' @noRd
.timed_cov <- function(dr, model, params, timed) {
  m <- compute_moments(dr, model,
                       n_ar = max(1L, diff(range(timed$lead_lag))),
                       params = params)
  idx <- match(timed$name, dr$endo_names)
  n <- nrow(timed)
  V <- matrix(0, n, n, dimnames = list(timed$key, timed$key))
  for (a in seq_len(n)) for (b in seq_len(n)) {
    h <- timed$lead_lag[a] - timed$lead_lag[b]
    i <- idx[a]
    j <- idx[b]
    V[a, b] <- if (h == 0L) m$var_cov[i, j]
               else if (h > 0L) m$autocorr[i, j, h] * m$std_dev[i] * m$std_dev[j]
               else m$autocorr[j, i, -h] * m$std_dev[i] * m$std_dev[j]
  }
  V
}


#' Unconditional welfare of a ramsey_model() result, or NA without its rules
#'
#' @param model The model given to ramsey_model().
#' @param objective Its planner objective; default: the one in the result,
#'   else `model`'s planner_objective statement.
#' @noRd
.ramsey_unconditional_welfare <- function(x, params = NULL,
                                          discount = .extract_discount(x),
                                          model = NULL, objective = NULL) {
  dr <- x$ramsey_dr$augmented_dr
  if (is.null(dr)) return(NA_real_)
  aug <- x$augmented_result
  if (!is.null(aug) &&
      length(aug$multiplier_names) >= length(aug$original_var_names))
    .dynhr_abort("this ramsey_model() result is not an optimal policy: the ",
                 "model has as many equations as variables, so its policy ",
                 "rule still binds and the planner has no free instrument. ",
                 "Remove the policy equation and call ramsey_model() again.",
                 class = "dynhr_error_welfare_unavailable")
  stored    <- .result_objective(x)
  objective <- objective %||% stored %||% model$planner_objective$text
  if (is.null(stored) && !is.null(objective))
    .check_ramsey_objective(x, model, objective, discount)
  .lq_unconditional_welfare(dr, x$augmented_model, params, objective, discount)
}


#' Is `objective` the one ramsey_model() optimised?
#'
#' The result does not record its objective, so the first-order conditions are
#' derived again from `objective` and compared with the stored ones.  The
#' discount factor may have entered them as a number or a parameter name.
#' @noRd
.check_ramsey_objective <- function(x, model, objective, discount) {
  if (is.null(x$augmented_text)) return(invisible())
  if (is.null(model) ||
      !identical(model$var_names, x$augmented_result$original_var_names))
    .dynhr_abort("unconditional welfare of a ramsey_model() result needs the ",
                 "model given to ramsey_model(): pass model = (and ",
                 "planner_objective = if the .mod has none).",
                 class = "dynhr_error_welfare_unavailable")
  focs <- function(text) {
    lines <- strsplit(paste(text, collapse = "\n"), "\n", fixed = TRUE)[[1L]]
    lines[grep("// FOC for", lines, fixed = TRUE)]
  }
  same_value <- vapply(model$param_names, function(nm)
    isTRUE(abs(model$param_values[nm] - discount) < 1e-12), logical(1))
  for (d in c(list(NULL, discount), as.list(model$param_names[same_value]))) {
    if (is.null(d) && is.null(.get_discount(model$param_values))) next
    aug <- ramsey_augment_mod(model, planner_objective = objective,
                              discount = d,
                              prefix = x$meta$prefix %||% "MULT")
    if (identical(focs(aug$augmented_text), focs(x$augmented_text)))
      return(invisible())
  }
  .dynhr_abort("the planner objective '", objective, "' is not the one this ",
               "ramsey_model() result was solved with (its first-order ",
               "conditions differ): pass planner_objective =.",
               class = "dynhr_error_welfare_objective")
}


#' Extract decision rules from a policy result object
#'
#' @param x A policy result object.
#' @return DecisionRules list (with ghx, ghu, etc.) or NULL.
#' @noRd
.extract_dr <- function(x) {
  if (inherits(x, "dynhr_ramsey_result")) {
    x$dr
  } else if (inherits(x, "dynhr_ramsey_result2")) {
    x$ramsey_dr$ramsey_dr %||% x$ramsey_dr
  } else if (inherits(x, "dynhr_nn1_result")) {
    x$dr
  } else if (inherits(x, "dynhr_osr_result")) {
    x$dr %||% x$optimal_dr
  } else if (inherits(x, "dynhr_discretionary_result")) {
    x$dr
  } else if (is.list(x) && !is.null(x$ghx)) {
    x  # It is itself a DecisionRules-like list
  } else if (is.list(x) && !is.null(x$dr)) {
    x$dr
  } else {
    NULL
  }
}


#' Extract discount factor from a policy result object
#'
#' @param x A policy result object.
#' @return Numeric discount factor, or NA when the result carries none.
#' @noRd
.extract_discount <- function(x) {
  val <- if (is.list(x)) x[["discount"]]
  if (is.null(val) && is.list(x) && is.list(x$welfare))
    val <- x$welfare[["discount"]]
  if (!is.null(val) && length(val) == 1L && is.finite(val))
    return(as.numeric(val))
  NA_real_
}


#' The one discount factor of a welfare calculation
#'
#' Taken from the results and/or the explicit `discount`; an error when none
#' carries one or when they disagree.
#' @noRd
.welfare_discount <- function(results, discount = NULL, fn) {
  stored <- vapply(results, .extract_discount, numeric(1))
  if (!is.null(discount) && (!is.numeric(discount) || length(discount) != 1L ||
                             !is.finite(discount)))
    .dynhr_abort(fn, "(): 'discount' must be a single finite number.",
                 class = "dynhr_error_discount_invalid")
  all_d <- c(discount, stored[is.finite(stored)])
  if (length(all_d) == 0L)
    .dynhr_abort(fn, "(): the discount factor is unknown (no result carries ",
                 "one). Pass discount = <value>.",
                 class = "dynhr_error_no_discount")
  if (diff(range(all_d)) > 1e-10)
    .dynhr_abort(fn, "(): the discount factors disagree (",
                 paste(format(unique(all_d)), collapse = ", "), "); welfare ",
                 "values at different discounts cannot be compared.",
                 class = "dynhr_error_discount_mismatch")
  if (all_d[[1L]] <= 0 || all_d[[1L]] >= 1)
    .dynhr_abort(fn, "(): the discount factor must lie in (0, 1).",
                 class = "dynhr_error_discount_invalid")
  all_d[[1L]]
}


#' Extract steady state from a policy result object
#'
#' @param x A policy result object.
#' @return Named numeric vector of steady-state values, or NULL.
#' @noRd
.extract_ss <- function(x, model = NULL) {
  if (inherits(x, "dynhr_ramsey_result")) {
    x$steady$ss %||% x$steady$values %||% x$steady
  } else if (inherits(x, "dynhr_ramsey_result2")) {
    x$ramsey_steady$values %||% x$competitive_ss
  } else if (inherits(x, "dynhr_nn1_result")) {
    x$ss
  } else if (inherits(x, "dynhr_osr_result")) {
    # OSR stores dr but not ss explicitly; try model or solve from dr
    x$ss %||% x$steady %||% .infer_ss_from_dr(x$dr, model)
  } else if (inherits(x, "dynhr_discretionary_result")) {
    x$ss %||% x$steady %||% .infer_ss_from_dr(x$dr, model)
  } else if (is.list(x) && !is.null(x$ss)) {
    x$ss
  } else {
    .infer_ss_from_dr(.extract_dr(x), model)
  }
}

#' Infer steady state from decision rules or model
#'
#' Attempts to extract or compute steady-state values from a set of
#' decision rules or a dynhr_mod.
#'
#' @param dr    DecisionRules object (optional).
#' @param model dynhr_mod (optional).
#' @return Named numeric vector of steady-state values, or NULL.
#' @noRd
.infer_ss_from_dr <- function(dr, model) {
  if (!is.null(dr$state_lag) && !is.null(dr$endo_names)) {
    # Steady state of a linear model is the origin
    ss_vec <- rep(0, length(dr$endo_names))
    names(ss_vec) <- dr$endo_names
    return(ss_vec)
  }
  if (!is.null(model) && inherits(model, "dynhr_mod") &&
      !is.null(model$initval)) {
    return(model$initval)
  }
  NULL
}


#' Extract model from a policy result object or retrieve from parent
#'
#' @param x A policy result object.
#' @param model Optional dynhr_mod fallback.
#' @return dynhr_mod or NULL.
#' @noRd
.extract_model <- function(x, model = NULL) {
  if (!is.null(model) && inherits(model, "dynhr_mod")) return(model)

  if (inherits(x, "dynhr_ramsey_result2")) {
    return(x$augmented_model)
  }

  # For other types, search common fields
  for (field in c("model", "augmented_model", "modified_model")) {
    if (!is.null(x[[field]]) && inherits(x[[field]], "dynhr_mod")) {
      return(x[[field]])
    }
  }
  NULL
}


#' Estimate marginal utility of consumption at steady state
#'
#' Uses a numerical derivative of the planner objective with respect to
#' the consumption variable at the steady state. If consumption_variable
#' is NULL, returns 1/c_ss (CRRA approximation).
#'
#' @param obj_ast  Parsed planner objective AST.
#' @param ss       Steady-state values (named numeric).
#' @param params   Parameter vector.
#' @param consumption_variable Character: name of consumption variable.
#' @param eps      Finite-difference step.
#' @return Marginal utility (dU/dC) at SS, or NA.
#' @noRd
.estimate_marginal_utility <- function(obj_ast, ss, params,
                                        consumption_variable = NULL,
                                        eps = 1e-6) {
  if (is.null(consumption_variable) || !consumption_variable %in% names(ss)) {
    # CRRA approximation: MU = 1/c_ss (under log utility)
    # Try common consumption variable names
    for (cv in c("c", "C", "cons", "consumption", "CONS", "y", "Y")) {
      if (cv %in% names(ss) && is.finite(ss[[cv]]) && abs(ss[[cv]]) > 1e-12) {
        return(1 / abs(ss[[cv]]))
      }
    }
    return(NA_real_)
  }

  if (is.null(obj_ast)) return(1 / abs(ss[[consumption_variable]]))

  # Central difference of objective w.r.t. consumption
  ss_up <- ss; ss_up[[consumption_variable]] <- ss[[consumption_variable]] + eps
  ss_dn <- ss; ss_dn[[consumption_variable]] <- ss[[consumption_variable]] - eps

  f_up <- .eval_planner_ast(obj_ast, ss_up, params, ss)
  f_dn <- .eval_planner_ast(obj_ast, ss_dn, params, ss)

  if (is.finite(f_up) && is.finite(f_dn)) {
    (f_up - f_dn) / (2 * eps)
  } else {
    1 / abs(ss[[consumption_variable]])
  }
}


# ==========================================================================
# 2. Consumption-equivalent welfare difference
# ==========================================================================

#' Consumption-equivalent welfare difference
#'
#' Computes the consumption-equivalent (CE) welfare difference between two
#' policy regimes. The CE measure expresses the welfare gain of regime A
#' over regime B as a percentage of steady-state consumption that a
#' representative agent would require to be indifferent between the two.
#'
#' The formula is:
#' \deqn{CE = \frac{(1-\beta)(W_A - W_B)}{\partial u / \partial c \cdot c_{ss}} \times 100}
#'
#' where \eqn{W_A} and \eqn{W_B} are unconditional welfare values under
#' regimes A and B, \eqn{\beta} is the discount factor, \eqn{\partial u / \partial c}
#' is the marginal utility of consumption at the steady state, and
#' \eqn{c_{ss}} is steady-state consumption.
#'
#' @param result_a            First policy regime result (the "new" policy).
#'   Accepts \code{dynhr_ramsey_result}, \code{dynhr_ramsey_result2},
#'   \code{dynhr_nn1_result}, \code{dynhr_osr_result}, or
#'   \code{dynhr_discretionary_result}.
#' @param result_b            Second policy regime result (the "baseline" policy).
#'   Same types as \code{result_a}.
#' @param model               Optional \code{dynhr_mod}. If not provided,
#'   extracted from the result objects when possible.
#' @param params              Optional named parameter vector. Defaults to
#'   \code{model$param_values}.
#' @param consumption_variable Character: name of the consumption variable in
#'   the model. If \code{NULL}, attempts to auto-detect from common names
#'   (\code{c}, \code{C}, \code{cons}, \code{consumption}, \code{y}).
#' @param planner_objective   Optional objective expression. If \code{NULL},
#'   extracted from the result objects.
#' @param verbose             Print additional information.
#' @param discount            Discount factor applied to both regimes.
#'   \code{NULL} (default) takes it from the results; it is an error when
#'   neither carries one or when they disagree.
#'
#' @details When a planner objective is available, an OSR or discretionary
#' result is evaluated on it, so both regimes are ranked by the same
#' criterion.  A \code{ramsey_model()} result stores no unconditional welfare;
#' it is computed from the decision rules, which requires a linear model and a
#' quadratic objective (an error otherwise).  The steady-state value is never
#' used in its place.  The model behind a Ramsey result must leave the
#' instrument free (no policy equation).  Note that Ramsey policy maximises conditional welfare,
#' so another rule can do better on the unconditional criterion.
#'
#' @return A list with:
#'   \describe{
#'     \item{ce_percent}{Consumption-equivalent difference in percent of
#'       steady-state consumption. Positive means \code{result_a} is
#'       welfare-improving relative to \code{result_b}.}
#'     \item{welfare_a}{Unconditional welfare under regime A.}
#'     \item{welfare_b}{Unconditional welfare under regime B.}
#'     \item{welfare_gap}{Raw welfare difference (A - B).}
#'     \item{discount}{Discount factor used.}
#'     \item{marginal_utility}{Marginal utility of consumption at SS.}
#'     \item{consumption_ss}{Steady-state consumption value.}
#'     \item{method}{Description of the CE computation method.}
#'   }
#'
#' @examples
#' \dontrun{
#' # Compare Ramsey policy vs Taylor rule
#' ramsey <- ramsey_model(model, "-(pi^2 + 0.5*y_gap^2)")
#' taylor <- osr(model, free_params = c(phi_pi = 1.5, phi_y = 0.5),
#'               loss_vars = c("pi", "y_gap"))
#' ce <- welfare_ce_diff(ramsey, taylor, model, consumption_variable = "y")
#' print(sprintf("CE welfare gain of Ramsey: %.2f%%", ce$ce_percent))
#' }
#'
#' @export
welfare_ce_diff <- function(result_a, result_b,
                             model = NULL,
                             params = NULL,
                             consumption_variable = NULL,
                             planner_objective = NULL,
                             verbose = FALSE,
                             discount = NULL) {

  # ---- 1. One discount factor and one objective for both regimes ----
  results <- list(result_a, result_b)
  has_welfare <- vapply(results, function(r)
    !is.null(r$welfare) || inherits(r, c("dynhr_osr_result",
                                         "dynhr_discretionary_result")),
    logical(1))
  if (!all(has_welfare))
    stop("Cannot compute CE difference: unconditional welfare not available ",
         "for both regimes.")
  discount <- .welfare_discount(results, discount, "welfare_ce_diff")
  texts <- c(planner_objective, unlist(lapply(results, .result_objective)))
  if (length(unique(gsub("[[:space:];]", "", texts))) > 1L)
    .dynhr_abort("welfare_ce_diff(): the planner objectives differ: ",
                 paste(unique(texts), collapse = " | "), ".",
                 class = "dynhr_error_welfare_objective")

  # ---- 2. Extract welfare, model and params ----
  shock_params <- params
  model <- .extract_model(result_a, model) %||% .extract_model(result_b, model)
  planner_objective <- if (length(texts)) texts[[1L]]
                       else .nonblank(model$planner_objective$text)
  value <- function(r) {
    if (!is.null(planner_objective) &&
        inherits(r, c("dynhr_osr_result", "dynhr_discretionary_result")))
      return(.lq_unconditional_welfare(r$dr, model, shock_params,
                                       planner_objective, discount))
    .extract_welfare(r, "unconditional", discount = discount,
                     params = shock_params, model = model,
                     objective = planner_objective)
  }
  welfare_a <- value(result_a)
  welfare_b <- value(result_b)

  if (!is.finite(welfare_a) || !is.finite(welfare_b)) {
    stop("Cannot compute CE difference: unconditional welfare not available ",
         "for both regimes. Try using simulation-based welfare via ",
         "welfare_compute() first.")
  }
  if (is.null(model)) {
    stop("Could not locate a dynhr_mod object. Please supply the 'model' argument.")
  }
  ## steady_state_model values, not the calibrated placeholders
  at_ss  <- .ramsey_at_ss(model, params %||% model$param_values,
                          objective = .nonblank(planner_objective) %||%
                            .result_objective(result_a),
                          discount = discount)
  model  <- at_ss$model
  params <- at_ss$params

  # ---- 4. Extract steady state ----
  ss <- .extract_ss(result_a, model) %||% .extract_ss(result_b, model)
  if (is.null(ss)) {
    stop("Could not locate steady-state values. Please supply steady state ",
         "via the result objects.")
  }

  # ---- 5. Planner objective (resolved above) ----

  # Parse objective AST for marginal utility estimation
  obj_ast <- NULL
  if (!is.null(planner_objective) && nzchar(trimws(planner_objective))) {
    all_vars <- c(model$var_names, model$varexo_names)
    obj_ast <- parse_expression(planner_objective,
        var_names = all_vars,
        param_names = model$param_names)
  }

  # ---- 6. Compute consumption-equivalent measure ----
  # Identify consumption variable
  cons_var <- NULL
  if (!is.null(consumption_variable)) {
    if (!isTRUE(consumption_variable %in% names(ss)))
      .dynhr_abort("welfare_ce_diff(): consumption_variable '",
                   paste(consumption_variable, collapse = ", "), "' is not a ",
                   "variable of the steady state (",
                   paste(names(ss), collapse = ", "), ").",
                   class = "dynhr_error_names")
    cons_var <- consumption_variable
  } else {
    for (cv in c("c", "C", "cons", "consumption", "CONS", "y", "Y")) {
      if (cv %in% names(ss) && is.finite(ss[[cv]]) && abs(ss[[cv]]) > 1e-12) {
        cons_var <- cv
        break
      }
    }
  }

  if (is.null(cons_var)) {
    .dynhr_warn("Could not identify consumption variable. ",
            "Specify 'consumption_variable' explicitly. ",
            "Using default CRRA approximation.")
    cons_ss <- 1.0
  } else {
    cons_ss <- abs(as.numeric(ss[[cons_var]]))
    if (!is.finite(cons_ss) || cons_ss < 1e-12) {
      .dynhr_warn("welfare_ce_diff(): the steady state of '", cons_var,
                  "' is 0, so a consumption equivalent is undefined; it is ",
                  "reported for a consumption level of 1.",
                  class = "dynhr_warning_ce_zero_consumption")
      cons_ss <- 1.0
    }
  }

  # Marginal utility
  mu <- .estimate_marginal_utility(obj_ast, ss, params, cons_var)

  if (!is.finite(mu) || mu < 1e-12) {
    # Fallback: CRRA approximation
    mu <- 1 / cons_ss
  }

  # CE formula: CE = (1-β) * (W_A - W_B) / (MU * c_ss)
  welfare_gap <- welfare_a - welfare_b
  ce_raw <- (1 - discount) * welfare_gap / (mu * cons_ss)
  ce_pct <- ce_raw * 100

  if (verbose) {
    .dynhr_cat(sprintf("CE welfare difference:\n"))
    .dynhr_cat(sprintf("  Welfare A:          %.6f\n", welfare_a))
    .dynhr_cat(sprintf("  Welfare B:          %.6f\n", welfare_b))
    .dynhr_cat(sprintf("  Welfare gap:        %.6f\n", welfare_gap))
    .dynhr_cat(sprintf("  Discount:           %.4f\n", discount))
    .dynhr_cat(sprintf("  MU (dU/dC):         %.6f\n", mu))
    .dynhr_cat(sprintf("  C_ss:               %.6f\n", cons_ss))
    .dynhr_cat(sprintf("  CE (%% of C_ss):    %.4f%%\n", ce_pct))
  }

  result <- list(
    ce_percent       = ce_pct,
    ce_raw           = ce_raw,
    welfare_a        = welfare_a,
    welfare_b        = welfare_b,
    welfare_gap      = welfare_gap,
    discount         = discount,
    marginal_utility = mu,
    consumption_ss   = cons_ss,
    consumption_var  = cons_var,
    method           = if (!is.null(cons_var))
                         sprintf("CE via MU = %.4f, C_ss = %.4f", mu, cons_ss)
                       else "CRRA approximation (1/C_ss)"
  )
  class(result) <- c("dynhr_ce_diff", "list")
  result
}


# ==========================================================================
# 3. Welfare cost of deviating from Ramsey
# ==========================================================================

#' Welfare cost of deviating from the Ramsey optimum
#'
#' Computes the welfare cost (in consumption-equivalent units) of using an
#' alternative policy — such as an OSR rule or discretionary policy —
#' instead of the Ramsey-optimal commitment policy.
#'
#' @param ramsey_result   Result from \code{\link{ramsey_model}} or
#'   \code{\link{ramsey_nn1}} representing the optimal policy.
#' @param alternative_result Result from an alternative policy regime:
#'   \code{dynhr_osr_result}, \code{dynhr_discretionary_result},
#'   \code{dynhr_nn1_result}, \code{dynhr_ramsey_result}, or
#'   \code{dynhr_ramsey_result2}.
#' @param model           Optional \code{dynhr_mod}.
#' @param params          Optional named parameter vector.
#' @param consumption_variable Character: name of the consumption variable.
#' @param ...             Additional arguments passed to \code{welfare_ce_diff()}.
#'
#' @return A list with the CE cost of deviating from Ramsey (positive means
#'   the Ramsey policy delivers higher welfare), plus details of the
#'   welfare comparison. Class \code{dynhr_welfare_cost}.
#'
#' @examples
#' \dontrun{
#' ramsey <- ramsey_model(model, "-(pi^2 + 0.5*y_gap^2)")
#' taylor_rule <- osr(model, free_params = c(phi_pi = 1.5, phi_y = 0.5),
#'                    loss_vars = c("pi", "y_gap"))
#' cost <- welfare_cost_of_rule(ramsey, taylor_rule,
#'                               consumption_variable = "y_gap")
#' print(sprintf("Cost of Taylor rule vs Ramsey: %.2f%% of C_ss",
#'               cost$ce_percent))
#' }
#'
#' @export
welfare_cost_of_rule <- function(ramsey_result,
                                  alternative_result,
                                  model = NULL,
                                  params = NULL,
                                  consumption_variable = NULL,
                                  ...) {

  # Validate inputs
  if (!inherits(ramsey_result, c("dynhr_ramsey_result", "dynhr_ramsey_result2",
                                  "dynhr_nn1_result"))) {
    stop("'ramsey_result' must be a result from ramsey_model(), ",
         "ramsey_policy(), or ramsey_nn1().")
  }

  # Compute CE difference: Ramsey (A) vs Alternative (B)
  ce <- welfare_ce_diff(
    result_a = ramsey_result,
    result_b = alternative_result,
    model = model,
    params = params,
    consumption_variable = consumption_variable,
    ...
  )

  # Add description
  alt_label <- switch(
    class(alternative_result)[1],
    dynhr_osr_result         = "OSR (optimal simple rule)",
    dynhr_discretionary_result = "Discretionary policy",
    dynhr_nn1_result         = sprintf("(n,n+1) approximation (n=%d)",
                                     alternative_result$n %||% "?"),
    dynhr_ramsey_result      = "Ramsey (simulation-based)",
    dynhr_ramsey_result2     = "Ramsey (augmented-system)",
    "Alternative policy"
  )

  result <- c(ce, list(
    ramsey_label   = "Ramsey optimal policy",
    alternative_label = alt_label
  ))
  class(result) <- c("dynhr_welfare_cost", "list")
  result
}


# ==========================================================================
# 4. Welfare decomposition (level + volatility)
# ==========================================================================

#' Decompose unconditional welfare into level and volatility effects
#'
#' For a second-order approximation, unconditional welfare can be decomposed
#' as:
#' \deqn{E[W] = W_{ss} + \text{Level} + \text{Volatility}}
#' where:
#' \itemize{
#'   \item \eqn{W_{ss} = u(y_{ss}) / (1-\beta)} is the steady-state welfare
#'   \item \eqn{\text{Level}} captures the deterministic correction (pre-drift
#'     from second-order terms in the decision rules)
#'   \item \eqn{\text{Volatility}} captures the risk-related component:
#'     \eqn{\frac{1}{2(1-\beta)} \mathrm{tr}(\Sigma_y \cdot H_{uu})}
#' }
#'
#' For a first-order (LQ) solution, there is no level effect and the
#' volatility effect fully accounts for the welfare gap.
#'
#' @param result   A policy result object (\code{dynhr_ramsey_result},
#'   \code{dynhr_ramsey_result2}, \code{dynhr_nn1_result}).
#' @param model    Optional \code{dynhr_mod}. Extracted from result if
#'   not provided.
#' @param params   Optional named parameter vector.
#' @param planner_objective Optional objective expression text. Extracted
#'   from the result if not provided.
#' @param verbose  Print decomposition details.
#'
#' @return A list with class \code{dynhr_welfare_decomposition} containing:
#'   \describe{
#'     \item{welfare_total}{Unconditional welfare (from the result).}
#'     \item{welfare_ss}{Steady-state welfare component.}
#'     \item{level_effect}{Level (pre-drift) effect.}
#'     \item{volatility_effect}{Volatility (risk) effect.}
#'     \item{method}{Description of computation method.}
#'     \item{dr_order}{Order of the decision rules (1, 2, or NA).}
#'   }
#'
#' @examples
#' \dontrun{
#' # Decompose welfare from a Ramsey policy
#' ramsey <- ramsey_model(model, "-(pi^2 + 0.5*y_gap^2)", order = 2)
#' wd <- welfare_decompose(ramsey, model)
#' print(wd)
#' }
#'
#' @export
welfare_decompose <- function(result,
                               model = NULL,
                               params = NULL,
                               planner_objective = NULL,
                               verbose = FALSE) {

  # ---- 1. Extract welfare components ----
  model <- .extract_model(result, model)
  if (is.null(model)) {
    stop("Could not locate dynhr_mod. Please supply 'model' argument.")
  }
  discount <- .welfare_discount(list(result), NULL, "welfare_decompose")
  planner_objective <- .nonblank(planner_objective) %||%
    .result_objective(result) %||% .nonblank(model$planner_objective$text)
  params_shock <- params
  ## steady_state_model values, not the calibrated placeholders
  at_ss  <- .ramsey_at_ss(model, params %||% model$param_values,
                          objective = .nonblank(planner_objective) %||%
                            .result_objective(result),
                          discount = discount)
  model  <- at_ss$model
  params <- at_ss$params

  welfare_total <- .extract_welfare(
    result, "unconditional", params = params_shock, model = model,
    objective = planner_objective)
  welfare_ss    <- .extract_welfare(result, "steady")
  ## a variance loss is measured from the steady state
  if (inherits(result, "dynhr_discretionary_result") &&
      is.null(planner_objective))
    welfare_ss <- 0
  if (!is.finite(welfare_total)) {
    stop("Unconditional welfare not available. ",
         "Try running with simulation-based welfare first.")
  }

  dr <- .extract_dr(result)
  if (is.null(dr)) {
    stop("Decision rules not available in the result object.")
  }
  ## Pin the package-wide shock covariance (.resolve_sigma_e(): caller
  ## `params` > dr$Sigma_e > model) on the rule, so the analytic and the
  ## simulated paths below use one covariance.
  dr$Sigma_e <- .resolve_sigma_e(dr, model, params_shock)

  # Detect order of decision rules
  dr_order <- 1L
  if (inherits(dr, "DecisionRules2") || !is.null(dr$ghss)) dr_order <- 2L
  if (!is.null(dr$ghs3)) dr_order <- 3L

  ss <- .extract_ss(result)
  if (is.null(ss)) {
    stop("Steady state not available in the result object.")
  }

  # ---- 3. Compute decomposition ----
  # W_ss component
  if (!is.finite(welfare_ss)) {
    # Compute from objective
    all_vars <- c(model$var_names, model$varexo_names)
    obj_ast <- NULL
    if (!is.null(planner_objective)) {
      obj_ast <- parse_expression(planner_objective,
          var_names = all_vars,
          param_names = model$param_names)
    }
    if (!is.null(obj_ast)) {
      f_ss <- .eval_planner_ast(obj_ast, ss, params, ss)
      welfare_ss <- if (is.finite(f_ss)) f_ss / (1 - discount) else NA_real_
    }
  }

  # Level effect: difference in steady-state value of the ghss-corrected policy function
  level_effect <- NA_real_
  if (!is.finite(welfare_ss)) {
    welfare_ss <- welfare_total  # fallback
    level_effect <- 0
  }

  if (dr_order >= 2 && !is.null(dr$ghss)) {
    # Second-order solution: level effect = welfare at corrected SS - welfare at raw SS
    # The ghss (risk) term shifts the mean of endogenous variables by 0.5*ghss.
    ss_corrected <- ss
    endo_names <- names(ss)
    for (nm in names(dr$ghss)) {
      if (nm %in% endo_names) {
        ss_corrected[nm] <- ss_corrected[nm] + 0.5 * dr$ghss[[nm]]
      }
    }
    # Evaluate objective at corrected SS
    all_vars <- c(model$var_names, model$varexo_names)
    obj_ast <- NULL
    if (!is.null(planner_objective)) {
      obj_ast <- parse_expression(planner_objective,
          var_names = all_vars,
          param_names = model$param_names)
    }
    if (!is.null(obj_ast)) {
      f_ss <- .eval_planner_ast(obj_ast, ss, params, ss)
      f_corrected <- .eval_planner_ast(obj_ast, ss_corrected, params, ss)
      if (is.finite(f_ss) && is.finite(f_corrected)) {
        welfare_corrected <- f_corrected / (1 - discount)
        level_effect <- welfare_corrected - welfare_ss
      }
    }
  } else {
    # First-order: no level effect (certainty equivalence)
    level_effect <- 0
  }

  # Volatility effect = residual
  # For first-order: total - ss = volatility
  # For second-order: total - ss - level = volatility (approximately)
  raw_gap <- welfare_total - welfare_ss
  volatility_effect <- if (is.finite(level_effect)) {
    raw_gap - level_effect
  } else {
    raw_gap
  }

  if (verbose) {
    .dynhr_cat("Welfare Decomposition:\n")
    .dynhr_cat(sprintf("  Total welfare:      %10.6f\n", welfare_total))
    .dynhr_cat(sprintf("  Steady state:       %10.6f\n", welfare_ss))
    .dynhr_cat(sprintf("  Level effect:       %10.6f\n", level_effect))
    .dynhr_cat(sprintf("  Volatility effect:  %10.6f\n", volatility_effect))
    .dynhr_cat(sprintf("  DR order:           %d\n", dr_order))
  }

  result <- list(
    welfare_total     = welfare_total,
    welfare_ss        = welfare_ss,
    level_effect      = level_effect,
    volatility_effect = volatility_effect,
    raw_gap           = raw_gap,
    method            = if (dr_order >= 2)
                          "Second-order decomposition (level + volatility)"
                        else
                          "First-order (certainty-equivalent): volatility only",
    dr_order          = dr_order
  )
  class(result) <- c("dynhr_welfare_decomposition", "list")
  result
}


# ==========================================================================
# 5. Conditional welfare
# ==========================================================================

#' Collect the bare variable names referenced by a planner-objective AST.
#'
#' Mirrors `.eval_planner_ast`'s by-name treatment of variable nodes (timing
#' is ignored), so the gradient/Hessian below is taken over exactly the
#' variables the objective actually depends on.  Only for objectives without
#' lags / leads: conditional_welfare() refuses the others, and
#' .lq_unconditional_welfare() renames them first (.objective_timing()).
#' @noRd
.collect_obj_vars <- function(node, acc = character(0)) {
  if (is.null(node)) return(acc)
  switch(node$type,
    variable = c(acc, node$name),
    unaryop  = .collect_obj_vars(node$operand, acc),
    binop    = .collect_obj_vars(node$right, .collect_obj_vars(node$left, acc)),
    funcall  = { for (a in node$args) acc <- .collect_obj_vars(a, acc); acc },
    acc)
}

#' Central-difference gradient and Hessian of the planner objective at SS.
#'
#' Evaluated over `vars_names` (the objective's own variables), holding all
#' other variables at their steady state.  Used by the order-1 closed form.
#' @noRd
.objective_grad_hess <- function(obj_ast, ss, params, vars_names, eps = 1e-4) {
  n    <- length(vars_names)
  base <- as.list(ss)               # allow [[<-]] regardless of ss storage
  f0   <- .eval_planner_ast(obj_ast, base, params, ss)
  g    <- setNames(numeric(n), vars_names)
  H    <- matrix(0, n, n, dimnames = list(vars_names, vars_names))
  h    <- vapply(vars_names,
                 function(v) eps * max(1, abs(as.numeric(base[[v]] %||% 0))),
                 numeric(1))

  ev <- function(mods) {
    v <- base
    for (nm in names(mods)) v[[nm]] <- (as.numeric(v[[nm]] %||% 0) + mods[[nm]])
    .eval_planner_ast(obj_ast, v, params, ss)
  }

  for (i in seq_len(n)) {
    vi <- vars_names[i]
    fp <- ev(setNames(list( h[i]), vi))
    fm <- ev(setNames(list(-h[i]), vi))
    g[i]   <- (fp - fm) / (2 * h[i])
    H[i, i] <- (fp - 2 * f0 + fm) / (h[i]^2)
  }
  if (n > 1L) for (i in seq_len(n - 1L)) for (j in (i + 1L):n) {
    vi <- vars_names[i]; vj <- vars_names[j]
    fpp <- ev(setNames(list( h[i],  h[j]), c(vi, vj)))
    fpm <- ev(setNames(list( h[i], -h[j]), c(vi, vj)))
    fmp <- ev(setNames(list(-h[i],  h[j]), c(vi, vj)))
    fmm <- ev(setNames(list(-h[i], -h[j]), c(vi, vj)))
    Hij <- (fpp - fpm - fmp + fmm) / (4 * h[i] * h[j])
    H[i, j] <- Hij; H[j, i] <- Hij
  }
  list(g = g, H = H, f0 = f0)
}

#' Order-1 (LQ) conditional welfare relative to the steady state
#'
#' With states s_t = A s_{t-1} + B e_t, variables y_t = C s_{t-1} + D e_t and
#' the sum running over t >= 1 from s_0,
#' \deqn{V(s_0) - W_{ss} = g' C (I - \beta A)^{-1} s_0 + \tfrac12 s_0' P s_0
#'   + \frac{1}{2(1-\beta)} tr(\Sigma (D' H D + \beta B' P B)),}
#' with \eqn{g}, \eqn{H} the gradient and Hessian of the objective at the
#' steady state and \eqn{P = C'HC + \beta A' P A}.  The first two terms are
#' the state-dependent part (`gap`), the last the expected effect of the future
#' shocks (`shocks`).  Exact for a linear model and a quadratic objective.
#' Returns NULL if the closed form is inapplicable (singular system).
#' @noRd
.conditional_welfare_lq <- function(dr, obj_ast, ss, params, discount, init_dev) {
  endo      <- dr$endo_names
  state_idx <- dr$state_idx %||% integer(0)
  n_state   <- length(state_idx)
  obj_vars <- intersect(unique(.collect_obj_vars(obj_ast)), endo)
  if (length(obj_vars) == 0L) return(list(gap = 0, shocks = 0))
  gh <- .objective_grad_hess(obj_ast, ss, params, obj_vars)
  C  <- dr$ghx[obj_vars, , drop = FALSE]
  D  <- dr$ghu[obj_vars, , drop = FALSE]
  gap   <- 0
  shock <- crossprod(D, gh$H %*% D)
  P     <- NULL
  if (n_state > 0L) {
    A  <- dr$ghx[state_idx, , drop = FALSE]
    B  <- dr$ghu[state_idx, , drop = FALSE]
    s0 <- vapply(endo[state_idx], function(nm)
      if (nm %in% names(init_dev)) as.numeric(init_dev[[nm]]) else 0,
      numeric(1))
    M <- diag(n_state) - discount * A
    if (rcond(M) < .Machine$double.eps) return(NULL)
    P <- solve_lyapunov(sqrt(discount) * t(A), crossprod(C, gh$H %*% C))
    if (any(!is.finite(P))) return(NULL)
    lin <- solve(t(M), as.numeric(crossprod(C, gh$g)))
    gap <- sum(lin * s0) + 0.5 * as.numeric(t(s0) %*% P %*% s0)
    shock <- shock + discount * crossprod(B, P %*% B)
  }
  shocks <- 0.5 * sum(shock * dr$Sigma_e) / (1 - discount)
  list(gap = gap, shocks = shocks, P = P)
}

#' Numeric Hessian of the planner objective w.r.t. the endogenous variables,
#' evaluated at the steady state.  Constant (hence exact) for a quadratic
#' objective; the leading second-order term otherwise.
#' @noRd
.planner_hessian <- function(obj_ast, ss, params, endo, h = 1e-4) {
  n    <- length(endo)
  base <- setNames(as.numeric(ss[endo]), endo)
  feval <- function(v) .eval_planner_ast(obj_ast, setNames(v, endo), params, ss)
  f0 <- feval(base)
  H  <- matrix(0, n, n)
  fp <- numeric(n); fm <- numeric(n)
  for (i in seq_len(n)) {
    vp <- base; vp[i] <- vp[i] + h; fp[i] <- feval(vp)
    vm <- base; vm[i] <- vm[i] - h; fm[i] <- feval(vm)
    H[i, i] <- (fp[i] - 2 * f0 + fm[i]) / (h * h)
  }
  for (i in seq_len(n)) for (j in seq_len(i - 1L)) {
    vpp <- base; vpp[i] <- vpp[i] + h; vpp[j] <- vpp[j] + h
    vpm <- base; vpm[i] <- vpm[i] + h; vpm[j] <- vpm[j] - h
    vmp <- base; vmp[i] <- vmp[i] - h; vmp[j] <- vmp[j] + h
    vmm <- base; vmm[i] <- vmm[i] - h; vmm[j] <- vmm[j] - h
    H[i, j] <- H[j, i] <- (feval(vpp) - feval(vpm) - feval(vmp) + feval(vmm)) /
                          (4 * h * h)
  }
  H
}

#' Analytic order-2 conditional welfare.
#'
#' E[W | s0] = sum_t beta^(t-1) { f(m_t) + 0.5 tr(H_f Sigma_t) }, where m_t and
#' Sigma_t are the EXACT s0-conditional mean and covariance of the pruned
#' second-order output (.order2_conditional_moments) and H_f is the objective
#' Hessian at the steady state.  This is a second-order Taylor expansion of the
#' objective around the conditional-mean path: EXACT for a quadratic objective
#' (constant H_f), second-order accurate otherwise.  The s0-dependent
#' conditional volatility (the bilinear hxu*(eps@x1) term the deterministic
#' path drops) enters through Sigma_t.  Returns list(gap = E[W|s0]-E[W|0]) or
#' NULL if not applicable.  Deterministic and reproducible (no RNG).
#' @noRd
.conditional_welfare_analytic <- function(dr, model, params, ss, discount,
                                          obj_ast, init_dev_vec, n_periods) {
  endo <- dr$endo_names; exo <- dr$exo_names; sidx <- dr$state_idx
  if (is.null(sidx) || length(sidx) == 0L || is.null(obj_ast)) return(NULL)
  ## conditional_welfare() pinned the resolved covariance on dr$Sigma_e.
  Sigma_e <- tryCatch(.resolve_sigma_e(dr, model), error = function(e) .dynhr_reraise_bug(e, NULL))
  if (is.null(Sigma_e)) return(NULL)
  sys <- tryCatch(.order2_aug_system(dr, Sigma_e), error = function(e) .dynhr_reraise_bug(e, NULL))
  if (is.null(sys)) return(NULL)
  state_nm <- endo[sidx]
  s0 <- setNames(numeric(length(sidx)), state_nm)
  common <- intersect(state_nm, names(init_dev_vec))
  if (length(common)) s0[common] <- as.numeric(init_dev_vec[common])
  np <- as.integer(n_periods)
  cm_s0 <- .order2_conditional_moments(sys, as.numeric(s0), np)
  cm_0  <- .order2_conditional_moments(sys, numeric(length(sidx)), np)
  Hf <- .planner_hessian(obj_ast, ss, params, endo)
  w  <- discount ^ (seq_len(np) - 1L)
  welfare_of <- function(cm) {
    fmean <- vapply(seq_len(np), function(t)
      .eval_planner_ast(obj_ast, setNames(cm$mean[t, ], endo), params, ss),
      numeric(1))
    trc <- vapply(seq_len(np), function(t) 0.5 * sum(Hf * cm$cov[[t]]), numeric(1))
    sum(w * (fmean + trc))
  }
  W_s0 <- welfare_of(cm_s0); W_0 <- welfare_of(cm_0)
  if (!is.finite(W_s0) || !is.finite(W_0)) return(NULL)
  f_ss <- .eval_planner_ast(obj_ast, ss, params, ss)
  list(gap = W_s0 - W_0, shocks = W_0 - f_ss * sum(w))
}

#' Discounted utility sum along a path simulated from `init_state`.
#'
#' With zero `shocks` this is the deterministic conditional path; with random
#' shocks it is one stochastic draw.  `init_state` is a named deviation vector
#' over the endogenous variables (NULL = start at steady state).
#' @noRd
.discounted_welfare_path <- function(dr, obj_ast, params, ss, discount,
                                     n_periods, init_state = NULL,
                                     shocks = NULL, model = NULL) {
  sim <- .simulate_dr_any_order(dr, n_periods = as.integer(n_periods),
                                model = model, burn_in = 0L,
                                shocks = shocks, init_state = init_state)
  if (is.null(sim)) return(NA_real_)
  lev <- attr(sim, "levels")
  if (is.null(lev) || nrow(lev) < 1L) return(NA_real_)
  cols <- colnames(lev)
  np   <- nrow(lev)
  w    <- discount ^ (seq_len(np) - 1L)
  u    <- vapply(seq_len(np), function(t) {
    .eval_planner_ast(obj_ast, setNames(as.numeric(lev[t, ]), cols), params, ss)
  }, numeric(1))
  sum(w * u)
}

#' Welfare conditional on an initial state vector
#'
#' Computes the expected discounted sum of utility
#' \eqn{W(s_0) = E[\sum_{t \ge 1} \beta^{t-1} U(y_t) | s_0]}, where
#' \eqn{s_0} is the state at the end of period 0 and the shocks from period 1
#' on are unknown.
#'
#' For first-order rules it is computed in closed form (Schmitt-Grohe & Uribe):
#' with \eqn{s_t = A s_{t-1} + B e_t}, \eqn{y_t = C s_{t-1} + D e_t},
#' \deqn{W(s_0) = W_{ss} + g' C (I - \beta A)^{-1} s_0 + \tfrac12 s_0' P s_0
#'   + \frac{tr(\Sigma (D'HD + \beta B'PB))}{2(1-\beta)},}
#' where \eqn{g} and \eqn{H} are the gradient and Hessian of the objective at
#' the steady state and \eqn{P = C'HC + \beta A' P A}.  It is exact for a
#' linear model and a quadratic objective, and its average over the stationary
#' distribution of \eqn{s_0} is then the unconditional welfare.  Where the
#' objective has a non-zero gradient at the steady state or the model is
#' nonlinear, first-order rules miss second-order terms: use order 2.
#' \code{gap_vs_steady} is the part that depends on \eqn{s_0},
#' \eqn{g' C (I - \beta A)^{-1} s_0 + s_0' P s_0 / 2}; the effect of the
#' future shocks is reported in \code{future_shocks}.
#'
#' For a \code{\link{ramsey_model}} or \code{\link{ramsey_nn1}} result the
#' lagged multipliers start at zero (the planner commits today) unless
#' \code{initial_state} gives them.  Pass their steady-state values for the
#' timeless perspective.
#'
#' For second-order rules two methods are available:
#' \itemize{
#'   \item \code{"analytic"} (the default) — a deterministic second-order
#'     Taylor expansion of the objective around the s0-conditional mean path,
#'     using the exact conditional moments of the pruned second-order output:
#'     \eqn{E[W|s_0] = \sum_t \beta^{t-1}\{f(m_t) +
#'     \tfrac12\,\mathrm{tr}(H_f \Sigma_t)\}}.  Exact for a quadratic
#'     objective.
#'   \item \code{"stochastic"} — a fixed-seed Monte-Carlo average over
#'     \code{n_mc_draws} replications from \eqn{s_0}; the caller's RNG state
#'     is saved and restored.
#' }
#' \code{method = "deterministic"} follows the zero-shock path from \eqn{s_0}
#' and leaves the future shocks out.
#'
#' @param result       A policy result object (\code{dynhr_ramsey_result},
#'   \code{dynhr_ramsey_result2}, \code{dynhr_nn1_result}).
#' @param initial_state Named numeric vector of initial state values (levels),
#'   named by variables of the decision rules; others are at their steady
#'   state.  \code{NULL} is the steady state.
#' @param model        Optional \code{dynhr_mod}.
#' @param params       Optional named parameter vector. The shock covariance
#'   of the stochastic paths comes from \code{params} when supplied, else
#'   from the decision rules' \code{Sigma_e}, else from the model's shocks
#'   block.
#' @param planner_objective Optional objective expression text.
#' @param n_periods    Number of periods to simulate (for order >= 2).
#' @param burn_in      Burn-in periods discarded before welfare evaluation
#'   (for simulation-based).
#' @param method       Computation method for order-2 rules.
#'   \code{"auto"} (default) uses \code{"stochastic"} for order-2 rules and the
#'   LQ closed form / deterministic path for order-1 rules.
#'   \code{"stochastic"} forces the MC-average path (correct for order 2).
#'   \code{"deterministic"} uses the zero-shock conditional path (fast, but
#'   misses the s0-dependent volatility term for order-2 rules).
#' @param seed         Integer seed for the MC draws (order-2 stochastic path).
#'   When \code{NULL} (default), seed \code{42L} is used.  The caller's RNG
#'   state is always restored.
#' @param n_mc_draws   Number of MC replications for the stochastic path
#'   (default 500).  Increase for tighter Monte Carlo standard error at the
#'   cost of runtime.
#' @param ...          Additional arguments passed to methods.
#' @param discount     Discount factor. \code{NULL} (default) takes it from
#'   \code{result}; it is an error when the result carries none or a
#'   different one.
#'
#' @return A list with class \code{dynhr_conditional_welfare} containing:
#'   \describe{
#'     \item{welfare}{Conditional welfare value.}
#'     \item{initial_state}{The initial state vector used (levels).}
#'     \item{steady_welfare}{Welfare at the steady state.}
#'     \item{gap_vs_steady}{The part of \code{welfare - steady_welfare}
#'       that depends on \eqn{s_0}.}
#'     \item{future_shocks}{The expected effect of the shocks from period 1
#'       on (zero for \code{method = "deterministic"}).}
#'     \item{method}{Computation method.}
#'     \item{dr_order}{Order of decision rules.}
#'   }
#'
#' @examples
#' \dontrun{
#' ramsey <- ramsey_model(model, "-(pi^2 + 0.5*y_gap^2)")
#' # Welfare from steady state
#' cw_ss <- conditional_welfare(ramsey)
#' # Welfare from a recessionary initial state
#' init <- c(y_gap = -0.02, pi = -0.005)
#' cw_recession <- conditional_welfare(ramsey, initial_state = init)
#' print(sprintf("Welfare loss from recession: %.4f",
#'               cw_ss$welfare - cw_recession$welfare))
#' }
#'
#' @export
conditional_welfare <- function(result,
                                 initial_state = NULL,
                                 model = NULL,
                                 params = NULL,
                                 planner_objective = NULL,
                                 n_periods = 10000L,
                                 burn_in = 0L,
                                 method = c("auto", "stochastic", "deterministic",
                                            "analytic"),
                                 seed = NULL,
                                 n_mc_draws = 500L,
                                 ...,
                                 discount = NULL) {
  method <- match.arg(method)

  # ---- 1. Extract components ----
  model <- .extract_model(result, model)
  if (is.null(model)) {
    stop("Could not locate dynhr_mod. Please supply 'model' argument.")
  }
  discount <- .welfare_discount(list(result), discount, "conditional_welfare")
  ## steady_state_model values, not the calibrated placeholders
  params_caller <- params
  at_ss  <- .ramsey_at_ss(model, params %||% model$param_values,
                          objective = .nonblank(planner_objective) %||%
                            .result_objective(result),
                          discount = discount)
  model  <- at_ss$model
  params <- at_ss$params

  dr <- .extract_dr(result)
  if (is.null(dr)) {
    stop("Decision rules not available in the result object.")
  }

  ss <- .extract_ss(result)
  if (is.null(ss)) {
    stop("Steady state not available in the result object.")
  }
  ## A ramsey_nn1() result's `ss` holds the model variables only; the rules
  ## also carry the multipliers, whose steady values are in the rule's `ys`.
  if (!is.null(names(ss))) {
    miss <- setdiff(dr$endo_names, names(ss))
    ss <- c(ss, dr$ys[intersect(miss, names(dr$ys))])
    if (all(dr$endo_names %in% names(ss))) ss <- ss[dr$endo_names]
  }
  ## every variable of the Ramsey system: a multiplier that is not a state may
  ## be named in `initial_state` and has no effect
  all_names <- union(names(ss), names(result$ramsey_steady$values %||% dr$ys))

  dr_order <- 1L
  if (inherits(dr, "DecisionRules2") || !is.null(dr$ghss)) dr_order <- 2L

  # ---- 2. Get planner objective AST ----
  planner_objective <- .nonblank(planner_objective) %||%
    .result_objective(result) %||%
    .nonblank(model$planner_objective$text)

  all_vars <- c(model$var_names, model$varexo_names)
  obj_ast <- NULL
  if (!is.null(planner_objective)) {
    obj_ast <- parse_expression(planner_objective,
        var_names = all_vars,
        param_names = model$param_names)
  }

  # Steady-state welfare
  welfare_ss <- .extract_welfare(result, "steady")
  if (!is.finite(welfare_ss) && !is.null(obj_ast)) {
    f_ss <- .eval_planner_ast(obj_ast, ss, params, ss)
    welfare_ss <- if (is.finite(f_ss)) f_ss / (1 - discount) else NA_real_
  }

  # ---- 3. The initial state ----
  if (!is.null(initial_state)) {
    nm <- names(initial_state)
    if (is.null(nm) || !all(nzchar(nm)) || anyDuplicated(nm) ||
        !all(nm %in% all_names))
      .dynhr_abort("conditional_welfare(): `initial_state` must be named by ",
                   "variables of the decision rules (",
                   paste(all_names, collapse = ", "), "); got: ",
                   paste(nm %||% "no names", collapse = ", "), ".",
                   class = "dynhr_error_names")
  }
  init_full <- ss
  ## commitment made today: the lagged multipliers are zero
  if (inherits(result, c("dynhr_ramsey_result2", "dynhr_nn1_result"))) {
    mult <- startsWith(names(ss), paste0(result$meta$prefix %||% "MULT", "_"))
    init_full[mult] <- 0
  }
  for (nm in intersect(names(initial_state), names(ss)))
    init_full[[nm]] <- as.numeric(initial_state[[nm]])
  init_dev_vec <- unlist(init_full) - unlist(ss)
  names(init_dev_vec) <- names(ss)

  if (is.null(obj_ast))
    .dynhr_abort("conditional_welfare(): there is no planner objective (pass ",
                 "planner_objective =).",
                 class = "dynhr_error_welfare_unavailable")
  # Every method below evaluates the objective one period at a time, which
  # would read a lag as the current value.
  .refuse_timed_objective(obj_ast, "conditional_welfare()")
  if (any(.collect_obj_vars(obj_ast) %in% model$varexo_names))
    .dynhr_abort("conditional_welfare(): the planner objective contains a ",
                 "shock. Define a variable equal to it and use that instead.",
                 class = "dynhr_error_objective_shock")
  dr$Sigma_e <- .resolve_sigma_e(dr, model, params_caller)

  # ---- 4. Compute conditional welfare ----
  cond_welfare <- NA_real_
  method_used  <- NULL
  gap          <- NA_real_
  future       <- NA_real_

  # ---- Method 1: order-1 closed form ----
  if (dr_order == 1L && method != "deterministic" && !is.null(dr$ghx)) {
    lq <- .conditional_welfare_lq(dr, obj_ast, ss, params, discount,
                                  init_dev_vec)
    if (!is.null(lq) && is.finite(lq$gap) && is.finite(lq$shocks)) {
      gap          <- lq$gap
      future       <- lq$shocks
      cond_welfare <- welfare_ss + gap + future
      method_used  <- "LQ closed form (SGU conditional welfare)"
    }
  }

  # ---- Method 2c: analytic order-2 conditional value function ----
  # Exact deterministic E[W|s0] via a second-order Taylor of the objective
  # around the s0-conditional mean path, using the EXACT conditional moments
  # (.order2_conditional_moments).  This captures the s0-dependent bilinear
  # volatility the deterministic path misses, with NO Monte-Carlo noise; it is
  # exact for a quadratic objective and second-order accurate otherwise.  It is
  # the default ("auto") for order-2 rules; falls through to the stochastic MC
  # if it cannot be formed (e.g. no states / shock-referencing objective).
  use_analytic <- (dr_order == 2L) &&
                  (method %in% c("auto", "analytic")) &&
                  !is.null(obj_ast)
  if (!is.finite(cond_welfare) && use_analytic) {
    an <- tryCatch(
      .conditional_welfare_analytic(dr, model, params, ss, discount,
                                    obj_ast, init_dev_vec, n_periods),
      error = function(e) .dynhr_reraise_bug(e, NULL))
    if (!is.null(an) && is.finite(an$gap)) {
      gap          <- an$gap
      future       <- an$shocks
      cond_welfare <- welfare_ss + gap + future
      method_used  <- sprintf(
        "analytic order-2 conditional value function (%d periods)",
        as.integer(n_periods))
    }
  }

  # ---- Method 2a: stochastic MC average (order-2 rules) ----
  # For a second-order rule, the deterministic (zero-shock) path misses the
  # s0-dependent conditional volatility from the bilinear hxu*(eps@x1) term,
  # whose variance scales as ||hx^t * s0||^2 and does NOT cancel between W(s0)
  # and W(0).  We correct this by averaging n_mc_draws stochastic paths from
  # init_state = s0, and subtracting the same average from init_state = 0.
  # The subtraction cancels the constant unconditional volatility term (ghss,
  # ghuu, hxx*Sigma_x) so the gap is the pure s0-dependent correction.
  # RNG state is saved and restored so the caller's stream is untouched.
  mc_se <- NA_real_
  use_stochastic <- (dr_order == 2L) &&
                    (method %in% c("auto", "stochastic")) &&
                    !is.null(obj_ast)
  if (!is.finite(cond_welfare) && use_stochastic) {
    mc_seed <- if (!is.null(seed)) as.integer(seed) else 42L
    .local_seed(mc_seed)

    nd     <- as.integer(n_mc_draws)
    np     <- as.integer(n_periods)
    W_s0_v <- numeric(nd)
    W_0_v  <- numeric(nd)
    for (d in seq_len(nd)) {
      W_s0_v[d] <- .discounted_welfare_path(dr, obj_ast, params, ss, discount,
                                            np, init_state = init_dev_vec,
                                            shocks = NULL, model = model)
      W_0_v[d]  <- .discounted_welfare_path(dr, obj_ast, params, ss, discount,
                                            np, init_state = NULL,
                                            shocks = NULL, model = model)
    }
    ok_s0 <- is.finite(W_s0_v)
    ok_0  <- is.finite(W_0_v)
    if (sum(ok_s0) > 0L && sum(ok_0) > 0L) {
      gap          <- mean(W_s0_v[ok_s0]) - mean(W_0_v[ok_0])
      ## W(0) from the draws, less the same steady-state sum
      future       <- mean(W_0_v[ok_0]) -
        .eval_planner_ast(obj_ast, ss, params, ss) *
        sum(discount^(seq_len(np) - 1L))
      cond_welfare <- welfare_ss + gap + future
      mc_se        <- sd(W_s0_v[ok_s0]) / sqrt(sum(ok_s0))
      method_used  <- sprintf(
        "stochastic MC average (%d draws, %d periods, seed %d)",
        nd, np, mc_seed)
    }
  }

  # ---- Method 2b: deterministic conditional path (on request) ----
  # Simulate the rule forward from s0 with zero future shocks, take the
  # discounted utility sum, and subtract the same from the steady state.
  if (!is.finite(cond_welfare) && method == "deterministic") {
    n_exo       <- length(dr$exo_names %||% character(0))
    zero_shocks <- matrix(0, as.integer(n_periods), n_exo,
                          dimnames = list(NULL, dr$exo_names))
    W_s0 <- .discounted_welfare_path(dr, obj_ast, params, ss, discount,
                                     n_periods, init_state = init_dev_vec,
                                     shocks = zero_shocks, model = model)
    W_0  <- .discounted_welfare_path(dr, obj_ast, params, ss, discount,
                                     n_periods, init_state = NULL,
                                     shocks = zero_shocks, model = model)
    if (is.finite(W_s0) && is.finite(W_0)) {
      gap          <- W_s0 - W_0
      future       <- 0
      cond_welfare <- welfare_ss + gap
      method_used  <- sprintf("deterministic conditional path (%d periods)",
                              as.integer(n_periods))
    }
  }

  if (!is.finite(cond_welfare))
    .dynhr_abort("conditional_welfare(): the conditional value could not be ",
                 "computed with method = \"", method, "\" for these ",
                 "decision rules (order ", dr_order, ").",
                 class = "dynhr_error_welfare_unavailable")

  result <- list(
    welfare        = cond_welfare,
    initial_state  = init_full,
    steady_welfare = welfare_ss,
    method         = method_used,
    dr_order       = dr_order,
    discount       = discount,
    gap_vs_steady  = gap,
    future_shocks  = future,
    mc_se          = mc_se
  )
  class(result) <- c("dynhr_conditional_welfare", "list")
  result
}


# ==========================================================================
# 6. Compute welfare for arbitrary decision rules (utility wrapper)
# ==========================================================================

#' Compute unconditional welfare for any set of decision rules
#'
#' Given decision rules, a planner objective, and a model, computes the
#' unconditional welfare as the mean of the objective over a simulation, at
#' the order of the rules.
#'
#' This is useful when you have custom decision rules (e.g., from OSR or
#' discretionary policy) and want to evaluate them using the same objective
#' as the Ramsey planner.
#'
#' @param dr                DecisionRules object (must contain ghx, ghu, etc.).
#' @param model             dynhr_mod object.
#' @param params            Named parameter vector, or \code{NULL}. The shock
#'   covariance (moments and simulation alike) comes from \code{params} when
#'   supplied, else from \code{dr$Sigma_e}, else from the model's shocks
#'   block.
#' @param planner_objective Character: planner objective expression.
#' @param discount          Discount factor. Defaults to the \code{.mod}'s
#'   \code{planner_discount}, else the parameter \code{beta} / \code{betta};
#'   an error when there is none.
#' @param ss                Steady-state vector. If NULL, extracted from model
#'   or computed.
#' @param n_periods         Simulation length (for order >= 2 or fallback).
#' @param burn_in           Burn-in periods.
#' @param seed              Optional RNG seed. When set, the simulation-based
#'   welfare is a deterministic function of \code{dr} (the caller's RNG state is
#'   restored afterwards) -- used by \code{\link{osr}}'s welfare objective.
#' @param verbose           Print progress messages.
#' @param n_sim             Deprecated alias for \code{n_periods}; if supplied it
#'   overrides \code{n_periods} with a warning.
#'
#' @return A list with welfare components, class \code{dynhr_welfare_computed}.
#'
#' @examples
#' \dontrun{
#' # Evaluate welfare under an arbitrary rule
#' dr <- solve_perturbation(model, compiled, ss, params)
#' w <- welfare_compute(dr, model, params,
#'                       planner_objective = "-(pi^2 + 0.5*y_gap^2)")
#' print(w$unconditional)
#' }
#'
#' @references
#'   Schmitt-Grohé, S., & Uribe, M. (2004). Solving dynamic general equilibrium
#'     models using a second-order approximation to the policy function.
#'     \emph{Journal of Economic Dynamics and Control}, 28(4), 755-775.
#'   Kim, J., & Kim, S. H. (2003). Spurious welfare reversals in international
#'     business cycle models. \emph{Journal of International Economics}, 60(2),
#'     471-500.
#' @export
welfare_compute <- function(dr, model, params,
                             planner_objective,
                             discount = NULL,
                             ss = NULL,
                             n_periods = 10000L,
                             burn_in = 1000L,
                             seed = NULL,
                             verbose = FALSE,
                             n_sim = NULL) {

  ## Deprecation alias: n_sim= was the old name; forward to n_periods= with warning.
  if (!is.null(n_sim)) {
    .dynhr_warn("welfare_compute(): 'n_sim' is deprecated; use 'n_periods' instead.",
            call. = FALSE)
    n_periods <- n_sim
  }

  ## One shock covariance for the Lyapunov moments AND the simulation:
  ## .resolve_sigma_e() (caller `params` > dr$Sigma_e > model), pinned on the
  ## rule before `params` is defaulted.
  ## (at the steady_state_model values of the computed parameters)
  if (!is.null(params)) params <- .params_at_ss(model, params)
  at_ss <- .ramsey_at_ss(model, params %||% model$param_values,
                         objective = .nonblank(planner_objective),
                         discount = discount)
  model <- at_ss$model
  dr$Sigma_e <- .resolve_sigma_e(dr, model, params)
  if (is.null(params)) params <- at_ss$params
  discount <- .ramsey_discount(discount, model, params, "welfare_compute")$value

  # ---- Parse objective ----
  all_vars <- c(model$var_names, model$varexo_names)
  obj_ast <- parse_expression(planner_objective,
      var_names = all_vars,
      param_names = model$param_names)

  # ---- Get steady state ----
  if (is.null(ss)) {
    compiled <- compile_model(model, verbose = FALSE)
    if (!is.null(compiled)) {
      ss_result <- solve_steady(compiled, params,
                     endo_names = model$var_names,
                     exo_names = model$varexo_names,
                     verbose = FALSE)
      ss <- if (!is.null(ss_result) && isTRUE(ss_result$converged)) {
        ss_result$values %||% ss_result$ss
      } else {
        rep(0, length(model$var_names)) |> setNames(model$var_names)
      }
    } else {
      ss <- rep(0, length(model$var_names)) |> setNames(model$var_names)
    }
  }

  # ---- Steady-state welfare ----
  welfare_ss <- .eval_planner_ast(obj_ast, ss, params, ss) / max(1e-8, (1 - discount))

  # ---- Unconditional welfare: the mean over a simulation, at any order ----
  welfare_uncond <- NA_real_
  ## Deterministic simulation when a seed is supplied (e.g. inside an OSR
  ## optimiser loss, where the welfare objective must be a reproducible
  ## function of the policy coefficients). Restore the caller's RNG state so
  ## the surrounding optimiser's own randomness is untouched.
  ## (.local_seed also removes a .Random.seed the call created, which the
  ## old inline restore left behind.)
  .local_seed(seed)
  ## Simulate at the rule's native order (order-2 -> pruned second-order
  ## recursion, capturing the ghss/ghuu/ghxx volatility correction).
  sim <- .simulate_dr_any_order(dr, n_periods = n_periods, model = model,
                                burn_in = burn_in)

  if (!is.null(sim)) {
    sim_levels <- attr(sim, "levels")
    if (!is.null(sim_levels)) {
      ## lags / leads are read along the path (those periods beyond its
      ## ends are NA and dropped from the mean)
      obj_t <- .ramsey_objective_path(obj_ast, sim_levels, params, ss)
      obj_mean <- mean(obj_t, na.rm = TRUE)
      welfare_uncond <- obj_mean / max(1e-8, (1 - discount))
    }

    if (verbose) {
      .dynhr_cat(sprintf("  Welfare computed via simulation (%d periods)\n", n_periods))
      .dynhr_cat(sprintf("    Uncond: %.6f, Steady: %.6f\n", welfare_uncond, welfare_ss))
    }
  }

  # Last resort fallback
  method_used <- sprintf("simulation (%d periods)", n_periods)
  if (!is.finite(welfare_uncond)) {
    method_used <- "steady-state approximation"
    welfare_uncond <- welfare_ss
    if (verbose) .dynhr_cat("  Welfare: using steady-state approximation.\n")
  }

  result <- list(
    unconditional = welfare_uncond,
    steady_state  = welfare_ss,
    discount      = discount,
    method        = method_used,
    n_sim         = if (!is.null(sim)) n_periods else 0L
  )
  class(result) <- c("dynhr_welfare_computed", "list")
  result
}


# ==========================================================================
# 7. S3 methods
# ==========================================================================

#' @export
print.dynhr_ce_diff <- function(x, ...) {
  cat(sprintf("\n<dynhr_ce_diff>\n"))
  cat(sprintf("  Consumption-equivalent difference: %.4f%% of C_ss\n",
              x$ce_percent))
  cat(sprintf("  Welfare A:  %.6f\n", x$welfare_a))
  cat(sprintf("  Welfare B:  %.6f\n", x$welfare_b))
  cat(sprintf("  Welfare gap: %.6f\n", x$welfare_gap))
  cat(sprintf("  Discount:   %.4f\n", x$discount))
  if (!is.null(x$consumption_var)) {
    cat(sprintf("  C_ss:       %.6f (%s)\n", x$consumption_ss, x$consumption_var))
  }
  cat(sprintf("  Method:     %s\n", x$method))
  invisible(x)
}

#' @export
print.dynhr_welfare_cost <- function(x, ...) {
  cat(sprintf("\n<dynhr_welfare_cost>\n"))
  cat(sprintf("  %s\n", x$ramsey_label))
  cat(sprintf("  vs %s\n", x$alternative_label))
  cat(sprintf("  Cost of deviation: %.4f%% of C_ss (CE units)\n", x$ce_percent))
  cat(sprintf("  Ramsey welfare:      %.6f\n", x$welfare_a))
  cat(sprintf("  Alternative welfare: %.6f\n", x$welfare_b))
  cat(sprintf("  Welfare gap:         %.6f\n", x$welfare_gap))
  if (!is.null(x$consumption_var)) {
    cat(sprintf("  C_ss: %.6f (%s)\n", x$consumption_ss, x$consumption_var))
  }
  invisible(x)
}

#' @export
print.dynhr_welfare_decomposition <- function(x, ...) {
  cat(sprintf("\n<dynhr_welfare_decomposition>\n"))
  cat(sprintf("  DR order:  %d\n", x$dr_order))
  cat(sprintf("  Method:    %s\n", x$method))
  cat(sprintf("  Total welfare:      %10.6f\n", x$welfare_total))
  cat(sprintf("  Steady state:       %10.6f\n", x$welfare_ss))
  cat(sprintf("  Level effect:       %10.6f\n", x$level_effect))
  cat(sprintf("  Volatility effect:  %10.6f\n", x$volatility_effect))
  invisible(x)
}

#' @export
print.dynhr_conditional_welfare <- function(x, ...) {
  cat(sprintf("\n<dynhr_conditional_welfare>\n"))
  cat(sprintf("  Conditional welfare: %.6f\n", x$welfare))
  cat(sprintf("  Steady welfare:      %.6f\n", x$steady_welfare))
  cat(sprintf("  Gap vs steady:       %.6f\n", x$gap_vs_steady %||% NA_real_))
  cat(sprintf("  DR order:            %d\n", x$dr_order))
  cat(sprintf("  Method:              %s\n", x$method))
  invisible(x)
}

#' @export
print.dynhr_welfare_computed <- function(x, ...) {
  cat(sprintf("\n<dynhr_welfare_computed>\n"))
  cat(sprintf("  Unconditional: %.6f\n", x$unconditional))
  cat(sprintf("  Steady state:  %.6f\n", x$steady_state))
  cat(sprintf("  Discount:      %.4f\n", x$discount))
  cat(sprintf("  Method:        %s\n", x$method))
  invisible(x)
}
