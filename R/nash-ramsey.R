## R/nash-ramsey.R
## --------------------------------------------------------------------------
## Phase G2 — Nash–Ramsey Games (Multi-Player Optimal Policy)
##
## Implements two solution concepts for multi-player optimal policy in DSGE
## models, following Bodenstein & Guerrieri (2019):
##
## G2a: Cooperative Ramsey (nash_ramsey_cooperative)
##   A single "planner" maximises a weighted sum of individual player
##   objectives.  Reduces to a standard Ramsey problem with a combined
##   objective:  W = Σ_k ω_k · f_k(y)
##   Uses the existing ramsey_augment_mod() + ramsey_model() pipeline
##   with the combined objective.
##
## G2b: Open-Loop Nash Equilibrium (nash_ramsey_openloop)
##   Each player j maximises their own objective f_j(y) over its own
##   instruments, taking the other players' instrument paths as given.  All
##   players' first-order conditions are stacked and solved as one system.
##
## References:
##   Bodenstein, M. & Guerrieri, L. (2019). "Nash–Ramsey games in DSGE
##     models."  Mimeo, Federal Reserve Board.
##   Tabellini, G. & Persson, T. (1995). "Double-edged incentives: Private
##     information in a model of optimal fiscal policy."
## --------------------------------------------------------------------------


# ==========================================================================
# G2a: Cooperative Nash–Ramsey
# ==========================================================================

#' Cooperative Ramsey optimal policy with multiple players
#'
#' Solves the cooperative Ramsey problem where a single planner maximises
#' a weighted sum of individual player objectives.  Reduces to the standard
#' Ramsey problem via \code{\link{ramsey_model}} with the combined objective
#' \eqn{W = \sum_k \omega_k \cdot f_k(\mathbf{y})}.
#'
#' @param model        A dynhr_mod object.
#' @param objectives   A named list of player objective expressions. Elements
#'   should be character strings (e.g., \code{list(fiscal = "log(c)",
#'   monetary = "-pi^2")}).
#' @param weights      Numeric vector of weights for each player's objective.
#'   Named weights are matched to the players; unnamed ones are recycled if
#'   shorter than \code{length(objectives)}.  If NULL, equal weights are used.
#' @param params       Named parameter vector. Defaults to
#'   \code{model$param_values}.
#' @param order        Perturbation order (default 1).
#' @param method       Solution method: \code{"augmented"} or \code{"nn1"}.
#' @param verbose      Print progress messages.
#' @param ...          Additional arguments passed to \code{\link{ramsey_model}}.
#'
#' @return An object of class \code{dynhr_nash_ramsey_cooperative} containing:
#'   \item{combined_objective}{The weighted-sum objective expression.}
#'   \item{player_weights}{Named numeric vector of weights used.}
#'   \item{player_objectives}{The original player objectives.}
#'   \item{ramsey_result}{The Ramsey result from \code{\link{ramsey_model}}.}
#'   \item{meta}{Metadata.}
#' @references
#'   Nash, J. (1951). Non-cooperative games. \emph{Annals of Mathematics},
#'     54(2), 286-295.
#'   Cooley, T. F., & Quadrini, V. (2006). Monetary policy and the financial
#'     decisions of firms. \emph{Economic Theory}, 27(1), 243-270.
#' @export
nash_ramsey_cooperative <- function(model,
                                     objectives,
                                     weights = NULL,
                                     params = NULL,
                                     order = 1L,
                                     method = c("augmented", "nn1"),
                                     verbose = FALSE,
                                     ...) {
  # ---- 1. Validate ----
  if (!inherits(model, "dynhr_mod")) {
    stop("model must be a dynhr_mod object.")
  }
  if (is.null(names(objectives))) {
    names(objectives) <- paste0("player", seq_along(objectives))
  }
  n_players <- length(objectives)
  if (n_players < 2L) {
    stop("At least two player objectives required for a cooperative game.")
  }

  method <- match.arg(method)
  if (is.null(params)) params <- model$param_values

  # ---- 2. Build combined objective ----
  if (is.null(weights)) {
    weights <- rep(1.0 / n_players, n_players)
  } else if (is.null(names(weights))) {
    if (length(weights) > n_players)
      .dynhr_abort("nash_ramsey_cooperative(): ", length(weights), " weights ",
                   "for ", n_players, " players.",
                   class = "dynhr_error_bad_argument")
    weights <- rep(as.numeric(weights), length.out = n_players)
  } else {
    weights <- as.numeric(.match_by_name(weights, names(objectives), "weights",
                                         "nash_ramsey_cooperative"))
  }
  names(weights) <- names(objectives)

  # Combine: W = Σ ω_k · (f_k)
  combined_parts <- mapply(function(obj, w) {
    if (abs(w - 1.0) < 1e-12) {
      obj
    } else if (abs(w + 1.0) < 1e-12) {
      sprintf("(-(%s))", obj)
    } else {
      sprintf("%s * (%s)", format(w, scientific = FALSE), obj)
    }
  }, objectives, weights, SIMPLIFY = FALSE, USE.NAMES = FALSE)

  combined_obj <- paste(combined_parts, collapse = " + ")

  if (verbose) {
    .dynhr_cat("[nash_ramsey_cooperative] Combined objective:", combined_obj, "\n")
    for (k in seq_len(n_players)) {
      .dynhr_cat(sprintf("  Player %d (%s): weight = %.4f, objective = %s\n",
                  k, names(objectives)[k], weights[k], objectives[[k]]))
    }
  }

  # ---- 3. Solve Ramsey with combined objective ----
  ramsey_result <- ramsey_model(
    model             = model,
    params            = params,
    planner_objective = combined_obj,
    order             = as.integer(order),
    method            = method,
    verbose           = verbose,
    ...
  )

  # ---- 4. Build result ----
  result <- list(
    combined_objective  = combined_obj,
    player_weights      = weights,
    player_objectives   = objectives,
    ramsey_result       = ramsey_result,
    meta = list(
      method        = method,
      order         = as.integer(order),
      n_players     = n_players,
      player_names  = names(objectives),
      timestamp     = Sys.time()
    )
  )
  class(result) <- c("dynhr_nash_ramsey_cooperative", "list")
  result
}


#' @export
print.dynhr_nash_ramsey_cooperative <- function(x, ...) {
  cat("\n<dynhr_nash_ramsey_cooperative>  [Cooperative Nash-Ramsey]\n")
  cat(sprintf("  Players:            %d\n", x$meta$n_players))
  for (k in seq_len(x$meta$n_players)) {
    cat(sprintf("    %s (weight: %.4f): %s\n",
                x$meta$player_names[k],
                x$player_weights[k],
                x$player_objectives[[k]]))
  }
  cat(sprintf("  Combined objective: %s\n", x$combined_objective))
  cat(sprintf("  Order:              %d\n", x$meta$order))
  cat(sprintf("  Method:             %s\n", x$meta$method))

  if (!is.null(x$ramsey_result)) {
    cat(sprintf("  BK condition:       %s\n",
                if (isTRUE(x$ramsey_result$meta$bk_ok)) "OK" else "FAIL"))
    cat(sprintf("  Welfare (steady):   %.6f\n",
                x$ramsey_result$welfare$steady_value))
  }
  invisible(x)
}


# ==========================================================================
# G2b: Open-Loop Nash Equilibrium
# ==========================================================================

#' Open-loop Nash equilibrium for multiple policy authorities
#'
#' Each player \eqn{j} chooses the whole path of its own instruments at time 0
#' to maximise its objective \eqn{f_j}, taking the other players' instrument
#' paths as given.  The equilibrium stacks, in one system, the model equations
#' and every player's first-order conditions: player \eqn{j} has its own
#' Lagrange multiplier on every model equation and a first-order condition for
#' every variable except the other players' instruments.  With one player, or
#' with identical objectives, this is the Ramsey solution.
#'
#' A game may have no stable equilibrium.  Players who give the variables they
#' share different weights can push their instruments against each other ever
#' harder, along a path that grows without bound; the function then stops with
#' an error of class \code{dynhr_error_nash_no_solution}.
#'
#' @param model        A dynhr_mod object with one free instrument per policy
#'   instrument (fewer equations than variables).
#' @param objectives   A named list of player objective expressions. Elements
#'   should be character strings (e.g., \code{list(fiscal = "log(c)",
#'   monetary = "-pi^2")}).
#' @param params       Named parameter vector. Defaults to
#'   \code{model$param_values}.
#' @param order        Perturbation order (default 1).
#' @param method       Only \code{"augmented"} is implemented.
#' @param verbose      Print progress messages.
#' @param instruments  Named list, one entry per player: the variable name(s)
#'   that player controls.  Together they must be exactly the model's free
#'   instruments.  Required.
#' @param discount     Common discount factor; defaults as in
#'   \code{\link{ramsey_model}}.
#' @param planner_benchmarks If \code{TRUE}, also solve, for every player,
#'   the Ramsey problem in which that player sets all instruments
#'   (\code{player_results}, \code{welfare_matrix}).  Each player's objective
#'   must then determine every instrument.  Default \code{FALSE}.
#' @param ...          Additional arguments passed to
#'   \code{\link{solve_perturbation}}.
#'
#' @return An object of class \code{dynhr_nash_ramsey_openloop} containing:
#'   \item{equilibrium}{The Nash equilibrium: the stacked model, its steady
#'     state (\code{ramsey_steady}) and decision rules (\code{ramsey_dr}).}
#'   \item{welfare}{Each player's steady-state welfare in the equilibrium.}
#'   \item{player_results}{Per-player sole-planner \code{\link{ramsey_model}}
#'     results (\code{NULL} without \code{planner_benchmarks}).}
#'   \item{welfare_matrix}{Steady-state welfare of player \code{i} (row) when
#'     player \code{j} (column) sets all instruments.}
#'   \item{objectives}{The original player objectives.}
#'   \item{meta}{Metadata.}
#' @export
nash_ramsey_openloop <- function(model,
                                  objectives,
                                  params = NULL,
                                  order = 1L,
                                  method = c("augmented", "nn1"),
                                  verbose = FALSE,
                                  instruments = NULL,
                                  discount = NULL,
                                  planner_benchmarks = FALSE,
                                  ...) {
  # ---- 1. Validate ----
  if (!inherits(model, "dynhr_mod")) {
    stop("model must be a dynhr_mod object.")
  }
  if (is.null(names(objectives))) {
    names(objectives) <- paste0("player", seq_along(objectives))
  }
  players <- names(objectives)
  n_players <- length(objectives)
  method <- match.arg(method)
  if (method != "augmented")
    .dynhr_abort("nash_ramsey_openloop(): only method = \"augmented\" is ",
                 "implemented.", class = "dynhr_error_bad_argument")
  order <- as.integer(order)
  if (is.null(params)) params <- model$param_values
  at_ss  <- .ramsey_at_ss(model, params, fixed_ss = "nash_ramsey_openloop")
  model  <- at_ss$model
  params <- at_ss$params
  .ramsey_require_instrument(model, "nash_ramsey_openloop")

  endo <- model$var_names
  n_free <- length(endo) - length(model$equations)
  if (is.null(instruments))
    .dynhr_abort("nash_ramsey_openloop(): pass instruments = a named list (",
                 paste(players, collapse = ", "), ") of the variable(s) each ",
                 "player controls (", n_free, " free instrument(s)).",
                 class = "dynhr_error_bad_argument")
  instruments <- lapply(.match_by_name(as.list(instruments), players,
                                       "instruments", "nash_ramsey_openloop"),
                        as.character)
  all_inst <- unlist(instruments, use.names = FALSE)
  if (!all(all_inst %in% endo) || anyDuplicated(all_inst) ||
      length(all_inst) != n_free)
    .dynhr_abort("nash_ramsey_openloop(): `instruments` must give each of the ",
                 n_free, " free instrument(s) to exactly one player; got ",
                 paste(all_inst, collapse = ", "), ".",
                 class = "dynhr_error_bad_argument")

  disc <- .ramsey_discount(discount, model, params, "nash_ramsey_openloop")

  # ---- 2. Each player's first-order conditions ----
  focs <- list()
  labels <- character(0)
  mults <- character(0)
  maps <- vector("list", n_players)
  for (k in seq_len(n_players)) {
    if (verbose)
      .dynhr_cat(sprintf("[nash_ramsey_openloop] %s (%s): %s\n", players[k],
                         paste(instruments[[k]], collapse = ", "),
                         objectives[[k]]))
    aug <- ramsey_augment_mod(model, planner_objective = objectives[[k]],
                              prefix = paste0("MULT_", k), discount = disc$arg)
    ## the other players' instruments are taken as given: no condition
    own <- which(!endo %in% setdiff(all_inst, instruments[[k]]))
    zero <- own[vapply(aug$foc_equations[own], ast_is_zero, logical(1))]
    if (length(zero))
      .dynhr_abort("nash_ramsey_openloop(): the problem of player ",
                   players[k], " does not determine ",
                   paste(endo[zero], collapse = ", "), ".",
                   class = "dynhr_error_bad_argument")
    focs <- c(focs, aug$foc_equations[own])
    labels <- c(labels, paste(endo[own], "of", players[k]))
    mults <- c(mults, aug$multiplier_names)
    maps[[k]] <- aug$multiplier_map
  }

  # ---- 3. One stacked system: steady state and decision rules ----
  text <- .build_augmented_mod_text(model, endo, mults, focs,
                                    foc_labels = labels)
  aug_model <- parse_mod(text, verbose = FALSE)
  aug_compiled <- compile_model(aug_model,
                                max_order = if (order >= 2L) 2L else 1L,
                                verbose = FALSE)
  start <- .ramsey_competitive_ss(model, NULL, params)
  y0 <- stats::setNames(numeric(length(aug_model$var_names)),
                        aug_model$var_names)
  y0[endo] <- start[endo]
  refined <- .refine_augmented_ss(aug_compiled, y0, params,
                                  aug_model$var_names, aug_model$varexo_names)
  if (!refined$converged)
    .dynhr_abort("nash_ramsey_openloop(): the steady state of the stacked ",
                 "conditions did not converge (max residual ",
                 format(refined$max_residual, digits = 3), ").",
                 class = "dynhr_error_ramsey_steady")
  ss <- refined$values
  steady <- structure(list(
    values = ss, converged = TRUE, multiplier_ss = ss[mults],
    orig_ss = ss[endo], max_residual = refined$max_residual,
    method_used = "newton"), class = "dynhr_ramsey_steady")
  dr <- suppressWarnings(
    ramsey_solve(aug_model, steady, params = params, order = 1L,
                 aug_compiled = aug_compiled, verbose = verbose, ...))
  if (order >= 2L) {
    if (!isTRUE(dr$bk_ok))
      .dynhr_abort("nash_ramsey_openloop(): the stacked conditions of the ",
                   "players do not satisfy the Blanchard-Kahn conditions, so ",
                   "there is no order-", order, " rule; use order = 1.",
                   class = "dynhr_error_nash_no_solution")
    dr <- ramsey_solve(aug_model, steady, params = params, order = order,
                       aug_compiled = aug_compiled, verbose = verbose, ...)
  } else {
    ## Two players' multipliers on the same constraint need not be independent
    ## states: then the Blanchard-Kahn conditions of the stacked system fail
    ## although the equilibrium from the multipliers' initial values of zero
    ## exists.  Solve on the states that can be reached.
    rule <- .nash_reachable_rule(aug_compiled, ss, params, dr$augmented_dr)
    dr$augmented_dr <- rule
    dr$ramsey_dr <- .extract_ramsey_dr(rule, endo, mults)
    dr$bk_ok <- TRUE
    dr$bk_condition$bk_ok <- TRUE
  }

  # ---- 4. Welfare ----
  value <- function(obj_text, at) {
    ast <- parse_expression(obj_text,
      var_names = c(endo, model$varexo_names),
      param_names = model$param_names)
    ## a lag or lead is at its variable's steady state
    at <- at[endo]
    .eval_planner_ast(ast, at, params, at) / (1 - disc$value)
  }
  welfare <- vapply(objectives, value, numeric(1), at = ss)

  player_results <- NULL
  welfare_matrix <- NULL
  if (planner_benchmarks) {
    player_results <- lapply(objectives, function(obj)
      ramsey_model(model, params = params, planner_objective = obj,
                   order = order, discount = discount, verbose = verbose, ...))
    welfare_matrix <- matrix(NA_real_, n_players, n_players,
                             dimnames = list(players, players))
    for (i in seq_len(n_players))
      for (j in seq_len(n_players))
        welfare_matrix[i, j] <-
          value(objectives[[i]], player_results[[j]]$ramsey_steady$values)
  }

  # ---- 5. Build result ----
  result <- list(
    equilibrium = list(
      augmented_model = aug_model,
      augmented_text  = text,
      ramsey_steady   = steady,
      ramsey_dr       = dr,
      multiplier_map  = maps,
      discount        = disc$value
    ),
    welfare         = welfare,
    player_results  = player_results,
    objectives      = objectives,
    welfare_matrix  = welfare_matrix,
    meta = list(
      method        = method,
      order         = order,
      n_players     = n_players,
      player_names  = players,
      instruments   = instruments,
      bk_ok         = dr$bk_ok,
      timestamp     = Sys.time()
    )
  )
  class(result) <- c("dynhr_nash_ramsey_openloop", "list")
  result
}


#' First-order rule of the stacked Nash conditions on the reachable states
#'
#' Solves F+ x(t+1) + F0 x(t) + F- x(t-1) + G e(t) = 0 for x(t) = P x(t-1) +
#' Q e(t) on the subspace of x(t-1) spanned by the stable deflating subspace.
#' Linear combinations of the lagged multipliers outside it are never reached
#' from the steady state; the rule is zero on them.  Refuses a model for which
#' the stable path is not unique (indeterminacy) or does not exist after a
#' shock.
#'
#' @param dr First-order DecisionRules of the augmented model (its ghx, ghu
#'   are replaced).
#' @noRd
.nash_reachable_rule <- function(compiled, ss, params, dr) {
  sys <- .reconcile_endo_exo(
    extract_system_matrices(compiled, ss, params), compiled$model)
  rows <- match(dr$endo_names, sys$endo_names)
  states <- rows[dr$state_idx]
  ## In balanced units the rule does not depend on how a player's objective is
  ## scaled; the units as they are serve when balancing magnifies round-off.
  sc <- .system_scales(sys, always = TRUE)
  fit <- .nash_rule_in(.scale_system(sys, sc), states)
  back <- function(fit)
    list(P = fit$P * sc$col / rep(sc$col, each = sys$n_endo),
         Q = fit$Q * sc$col, U = fit$U * sc$col)
  err <- function(fit) if (!is.null(fit$why)) Inf else
    .rule_residual(sys, fit$P, fit$Q, fit$U)
  if (is.null(fit$why)) fit <- back(fit)
  if (err(fit) > 1e-8) {
    plain <- .nash_rule_in(sys, states)
    if (err(plain) <= 1e-8) fit <- plain
  }
  if (!is.null(fit$why))
    .dynhr_abort("nash_ramsey_openloop(): no unique stable equilibrium (",
                 fit$why, "). Players who weight the shared variables ",
                 "differently can push their instruments against each other ",
                 "without limit.", class = "dynhr_error_nash_no_solution")
  dr$ghx[] <- fit$P[rows, states, drop = FALSE]
  dr$ghu[] <- fit$Q[rows, match(colnames(dr$ghu) %||% sys$exo_names,
                                sys$exo_names), drop = FALSE]
  dr$bk_satisfied <- TRUE
  dr
}

## The rule list(P, Q) of the system `sys` in its own units and the span U of
## the states it can reach, or list(why) when there is no unique stable one.
## @noRd
.nash_rule_in <- function(sys, states) {
  refuse <- function(why) list(why = why)
  n <- sys$n_endo
  I <- diag(n)
  O <- matrix(0, n, n)
  D <- rbind(cbind(I, O), cbind(O, sys$f_plus))
  E <- rbind(cbind(O, I), cbind(-sys$f_minus, -sys$f_zero))
  oq <- .ordered_qz(E, D, what = "nash_ramsey_openloop", abort = TRUE)
  qz <- .qz_classify(oq$S, oq$T, oq$Q, oq$Z, oq$ALPHAR, oq$ALPHAI, oq$BETA)
  r <- 2L * n - qz$n_unstable_finite - qz$n_unstable_infinite
  if (r == 0L || r > n) return(refuse("indeterminacy"))
  Z <- Re(qz$Z[, seq_len(r), drop = FALSE])
  X1 <- svd(Z[seq_len(n), , drop = FALSE])
  if (min(X1$d) <= 1e-9 * max(X1$d)) return(refuse("indeterminacy"))
  U <- X1$u
  P <- Z[n + seq_len(n), , drop = FALSE] %*% X1$v %*% (t(U) / X1$d)

  ## residuals are measured against the size of the terms that should cancel
  small <- function(res, ...)
    max(abs(res), 0) <= 1e-8 * max(1, vapply(list(...), function(a)
      max(abs(a), 0), numeric(1)))
  M <- sys$f_plus %*% P + sys$f_zero
  if (!small(M %*% P %*% U + sys$f_minus %*% U, M, sys$f_minus, P))
    return(refuse("the stable roots do not give a solution"))
  MU <- svd(M %*% U)
  if (min(MU$d) <= 1e-9 * max(MU$d))
    return(refuse("the response to the shocks is not unique"))
  C <- MU$v %*% ((t(MU$u) %*% -sys$f_exo) / MU$d)
  Q <- U %*% C
  if (!small(M %*% Q + sys$f_exo, sys$f_exo, M, Q))
    return(refuse("no stable path exists after a shock"))

  if (anyNA(states) || any(abs(P[, -states, drop = FALSE]) > 1e-8))
    return(refuse("the rule depends on a variable that is not a state"))
  list(P = P, Q = Q, U = U)
}


#' @export
print.dynhr_nash_ramsey_openloop <- function(x, ...) {
  cat("\n<dynhr_nash_ramsey_openloop>  [Open-Loop Nash-Ramsey]\n")
  cat(sprintf("  Players:  %d\n", x$meta$n_players))
  cat(sprintf("  Order:    %d\n", x$meta$order))
  cat(sprintf("  BK:       %s\n", if (isTRUE(x$meta$bk_ok)) "OK" else "FAIL"))
  cat("\n  Player objectives (instruments):\n")
  for (k in seq_len(x$meta$n_players)) {
    cat(sprintf("    %d. %s (%s): %s\n", k, x$meta$player_names[k],
                paste(x$meta$instruments[[k]], collapse = ", "),
                x$objectives[[k]]))
  }
  cat("\n  Steady-state welfare in the equilibrium:\n")
  print(round(x$welfare, 6))
  if (!is.null(x$welfare_matrix)) {
    cat("\n  Welfare matrix (row = whose welfare, col = sole planner):\n")
    print(round(x$welfare_matrix, 6))
  }
  invisible(x)
}


#' Summarise a Nash–Ramsey game result
#'
#' @param object A \code{dynhr_nash_ramsey_openloop} object.
#' @param ...    Additional arguments (unused).
#' @return Invisibly returns the welfare matrix.
#' @export
summary.dynhr_nash_ramsey_openloop <- function(object, ...) {
  cat("\nNash-Ramsey Open-Loop Equilibrium Summary\n")
  print(object)
  invisible(object$welfare_matrix)
}
