## R/stochastic-ss.R
## --------------------------------------------------------------------------
## Stochastic steady state (SSS) and Generalized Impulse Response Functions
## (GIRFs) for pruned second-order DSGE models.
##
## Dependencies: .order2_aug_system, .order2_stationary_moments,
##               .get_shock_cov, .get_shock_stderr
##               (all in R/stochsimul-monolith.R — no cross-file edits needed)
##
## References:
##   Andreasen, M. M., Fernandez-Villaverde, J., & Rubio-Ramirez, J. F. (2018).
##     The pruned state-space system for non-linear DSGE models.
##     Review of Economic Studies, 85(1), 1-49.
##   Koop, G., Pesaran, M. H., & Potter, S. M. (1996). Impulse response
##     analysis in nonlinear multivariate models. Journal of Econometrics,
##     74(1), 119-147.
## --------------------------------------------------------------------------


## ============================================================================
## 1. STOCHASTIC STEADY STATE
## ============================================================================

#' Stochastic (ergodic / risky) steady state for a pruned order-2 or order-3
#' DSGE model
#'
#' Returns the fixed point of \eqn{E[y_t]} under the ergodic distribution of
#' the pruned second-order state-space system with Gaussian shocks (Andreasen,
#' Fernandez-Villaverde & Rubio-Ramirez 2018).  This is a closed-form result
#' via the Lyapunov fixed point; no simulation or fixed-point iteration is
#' needed.  For a linear (order-1) model, the stochastic SS equals the
#' deterministic SS (zero risk correction).
#'
#' The SSS solves the fixed point of the augmented pruned-state mean:
#' \deqn{\mu_\xi = (I - T)^{-1}(c + c_u)}
#' where \eqn{T}, \eqn{c}, \eqn{c_u} come from the augmented system
#' (see \code{.order2_aug_system}).  The level SSS is then
#' \deqn{\text{sss} = y^* + D_\xi \mu_\xi + \tfrac{1}{2} g_{ss} + c_v}
#' This equals \code{compute_moments_order2(dr, model)$mean} to machine
#' precision (Gate 3 in the test suite verifies this).
#'
#' Order 3: with Gaussian shocks the pruned mean has no third-order term, so it
#' equals the order-2 value computed from the same rule.  With skewed shocks
#' the third-order term \code{ghs3} and the shocks' third moments enter the
#' mean; both are included exactly.  Orders 4 and 5 are refused (no analytic
#' pruned mean).
#'
#' @param dr DecisionRules2 or DecisionRules3 object returned by
#'   \code{solve_perturbation(order = 2)} or \code{(order = 3)}
#' @param model dynhr_mod object
#' @param params Named numeric parameter vector, or \code{NULL} (default).
#'   The shock covariance comes from \code{params} when supplied, else from
#'   \code{dr$Sigma_e} (set by \code{\link{solve_perturbation}}), else from
#'   the model's shocks block at \code{model$param_values}.
#' @return Named numeric vector of length \code{n_endo} giving the stochastic
#'   steady state in level units (same variables and ordering as
#'   \code{dr$endo_names}).  The attribute \code{"risk_correction"} holds
#'   \eqn{\text{sss} - y^*}: the deviation from the deterministic steady state,
#'   also known as the precautionary risk premium.
#' @seealso \code{\link{compute_moments_order2}} (returns the same mean),
#'   \code{\link{compute_girf}} (GIRF from the SSS)
#' @export
stochastic_steady_state <- function(dr, model, params = NULL) {
  if (!inherits(dr, "DecisionRules2")) {
    stop(
      "stochastic_steady_state: requires a DecisionRules2 object ",
      "(solve_perturbation(order=2)). Got class: ",
      paste(class(dr), collapse = ", ")
    )
  }
  order <- .dr_pruning_order(dr)
  if (order > 3L)
    .dynhr_abort("stochastic_steady_state: the rule has order ", order,
                 " and the pruned ergodic mean is implemented up to order 3 ",
                 "only. Use the order-3 solution, or average a long ",
                 "simulate_model() path.", class = "dynhr_error_bad_argument")
  Sigma_e <- .resolve_sigma_e(dr, model, params)
  sss <- .pruned_ergodic_mean(dr, model, params, Sigma_e, order)
  attr(sss, "risk_correction") <- sss - dr$ys
  sss
}

## Perturbation order of a decision rule (DecisionRules2 and higher).
## @noRd
.dr_pruning_order <- function(dr) {
  for (k in 5:3) if (inherits(dr, paste0("DecisionRules", k))) return(k)
  2L
}

## Exact ergodic mean E[y] of the pruned order-2 or order-3 system, shocks
## i.i.d. with mean zero and covariance Sigma_e.
##
## Order 3 adds y3 to the order-2 mean.  E[y3] involves only the rule's
## constant ghs3 and third moments, so it is zero for Gaussian shocks:
##   k3x = E[x1 (x) x1 (x) x1]   (hx^(x)3 recursion, driven by E[e^(x)3])
##   m12 = E[x1 (x) x2]          (hxx k3x / 2 and huu E[e^(x)3] / 2)
##   E[x3] = (I - hx)^{-1} (hxx m12 + hxxx k3x / 6 + huuu E[e^(x)3] / 6 + hs3 / 6)
## (every term with one power of e and one of x1 has mean zero).
## @noRd
.pruned_ergodic_mean <- function(dr, model, params, Sigma_e, order) {
  ## ghxu contracted as (e %x% x): see MIXED-BLOCK LAYOUT CONVENTION
  dr  <- .with_mixed_layout(dr, "u_slow")
  sss <- .order2_stationary_moments(.order2_aug_system(dr, Sigma_e))$mean
  names(sss) <- dr$endo_names
  if (order < 3L) return(sss)

  if (!is.null(dr$ghs3)) sss <- sss + as.numeric(dr$ghs3) / 6
  alpha <- .cumulant_shock_skew(model, dr$exo_names,
                                params %||% model$param_values, Sigma_e)
  if (is.null(alpha)) return(sss)

  sidx <- dr$state_idx
  n_s  <- length(sidx)
  rows <- function(G) G[sidx, , drop = FALSE]
  hx <- rows(dr$ghx); hu <- rows(dr$ghu)
  e3 <- as.numeric(t(.csn_third_cumulant(Sigma_e, alpha)))  # E[e (x) e (x) e]
  k3x <- solve(diag(n_s^3) - hx %x% hx %x% hx, (hu %x% hu %x% hu) %*% e3)
  m12 <- solve(diag(n_s^2) - hx %x% hx,
               0.5 * (hx %x% rows(dr$ghxx)) %*% k3x +
                 0.5 * (hu %x% rows(dr$ghuu)) %*% e3)
  hs3 <- if (is.null(dr$ghs3)) numeric(n_s) else as.numeric(dr$ghs3)[sidx]
  x3  <- solve(diag(n_s) - hx,
               rows(dr$ghxx) %*% m12 + rows(dr$ghxxx) %*% k3x / 6 +
                 rows(dr$ghuuu) %*% e3 / 6 + hs3 / 6)
  sss + as.numeric(dr$ghx %*% x3 + dr$ghxx %*% m12 +
                     dr$ghxxx %*% k3x / 6 + dr$ghuuu %*% e3 / 6)
}


## ============================================================================
## 2. GENERALIZED IMPULSE RESPONSE FUNCTIONS FROM THE SSS
## ============================================================================

#' Generalized Impulse Response Functions (GIRFs) from the stochastic SS
#'
#' Computes the Koop-Pesaran-Potter (1996) GIRF from the stochastic steady
#' state (SSS) of a pruned DSGE model (order 2 to 5), or from a caller-supplied
#' initial state for state-dependent GIRF exercises:
#' \deqn{\text{GIRF}_h(k) = E[y_{t+h-1} \mid x_{t-1} = x_0,\;
#'   \varepsilon_t = e_k]
#'   - E[y_{t+h-1} \mid x_{t-1} = x_0,\; \varepsilon_t = 0]}
#' for each shock \eqn{k}, where \eqn{e_k} is the \eqn{k}-th column of the
#' lower Cholesky factor of \eqn{\Sigma_\varepsilon} (scaled by
#' \code{shock_size}), \eqn{x_0} is the initial state (defaults to the
#' stochastic steady state) and the future shocks
#' \eqn{\varepsilon_{t+1}, \ldots} are integrated out in both terms.  The
#' baseline carries a zero impact shock (not a random one), so the h = 1
#' response is deterministic; the analytic and the Monte-Carlo
#' (\code{n_replications}) paths use this same convention.
#'
#' Initial-state convention: the pruned state is started at
#' \eqn{x^{(1)} = x_0 - y^*} (deviation from the deterministic SS) and
#' \eqn{x^{(2)} = 0}.  The GIRF does not depend on the \eqn{x^{(2)}} split,
#' which enters the pruned recursion linearly and cancels in the difference.
#'
#' Period-indexing: row h of the returned matrix corresponds to h periods
#' after the shock (h = 1 is the impact period, the same convention as
#' \code{compute_irfs()}).  The h = 1 impact is
#' \deqn{\text{GIRF}_1(k) = g_{u} e_k + g_{xu}(e_k \otimes x^{(1)})
#'   + \tfrac{1}{2} g_{uu}(e_k \otimes e_k).}
#' For h >= 2 the analytic path is EXACT for the pruned order-2 system: with
#' the augmented state \eqn{\xi = (x^{(1)}, x^{(2)}, x^{(1)} \otimes x^{(1)})}
#' (Andreasen, Fernandez-Villaverde & Rubio-Ramirez 2018) the conditional
#' means \eqn{E[\xi_{t+1} \mid \xi_t] = T \xi_t + c} and
#' \eqn{E[y_t \mid \xi_t] = D \xi_t + d} are affine with state-independent
#' constants, so
#' \deqn{\text{GIRF}_h(k) = D\, T^{h-2} (\xi^{e_k}_{t} - \xi^{0}_{t}),}
#' where \eqn{\xi^{e}_{t}} is the (known) augmented state one period after
#' the impact shock \eqn{e}.  No Monte Carlo and no approximation beyond the
#' pruned order-2 solution itself is involved.  At order 1 (all quadratic
#' terms zero), GIRFs equal standard IRFs from the deterministic SS.
#'
#' Order of the rule.  The GIRF is computed at the order of \code{dr}, with the
#' pruned recursion of \code{\link{compute_irfs_order3}} at orders 3 to 5.
#' The pruned layers start at \eqn{x^{(1)} = x_0 - y^*} and all higher layers
#' at zero.  At order 3 the analytic path uses the augmented system of
#' \code{\link{pruned_state_space3}} (its size grows with the cube of the
#' number of states) and is exact for skewed shocks as well: for h >= 2 the
#' GIRF depends on the future shocks only through their mean (zero) and
#' covariance.  Orders 4 and 5 have no analytic system: set
#' \code{n_replications}, and supply \code{initial_state} (no stochastic steady
#' state is computed at these orders).
#'
#' @param dr DecisionRules2, 3, 4 or 5 object returned by
#'   \code{solve_perturbation(order = 2)} (to \code{order = 5})
#' @param model dynhr_mod object
#' @param n_periods Horizon length (default 40)
#' @param shock_size Shock magnitude in units of the shock's standard
#'   deviation (default 1 = a one-standard-deviation impulse). The impact is
#'   \code{shock_size} times the relevant column of \code{chol(Sigma_e)}, so
#'   \code{shock_size = 2} is a 2-sigma impulse, not 2 in level units.
#' @param params Named numeric parameter vector, or \code{NULL} (default).
#'   The shock covariance comes from \code{params} when supplied, else from
#'   \code{dr$Sigma_e} (set by \code{\link{solve_perturbation}}), else from
#'   the model's shocks block at \code{model$param_values}.
#' @param initial_state Optional numeric vector, in level units, over either the
#'   state variables \code{dr$endo_names[dr$state_idx]} or all of
#'   \code{dr$endo_names}, from which the GIRF is computed.  A named vector is
#'   matched by name (unknown, missing or duplicated names are an error); an
#'   unnamed one is read in that order.  When \code{NULL} (default), the function
#'   starts from the stochastic steady state, reproducing the standard ergodic
#'   GIRF.  Supply a different state to obtain a state-dependent GIRF (the
#'   RBC_state_dependent_GIRF use case): the GIRF then measures the response
#'   relative to the baseline path that starts from the same \code{initial_state}
#'   without a shock.
#' @param shock_name Optional character string naming a single shock
#'   (must appear in \code{dr$exo_names}).  When non-\code{NULL}, only that
#'   shock's GIRF is computed and the returned \code{IRFCollection} contains
#'   a single entry.  \code{NULL} (default) computes all shocks.
#' @param n_replications Optional integer.  \code{NULL} (default) uses the
#'   analytic pruned-state-space GIRF, which integrates future shocks out
#'   exactly (orders 2 and 3).  An integer \code{>= 1}
#'   instead estimates the GIRF by Monte Carlo (Koop-Pesaran-Potter): the
#'   pruned simulation is averaged over \code{n_replications} future shock
#'   paths for both the shocked and the (shock-free-impact) baseline
#'   expectation.  The MC path is slower; it is required at orders 4 and 5.
#'   Its future shocks are Gaussian with covariance \eqn{\Sigma_\varepsilon}.
#' @param seed Optional integer seed for the Monte-Carlo path
#'   (\code{n_replications} non-\code{NULL}); makes the MC GIRF reproducible.
#'   Ignored on the analytic path.
#' @return An \code{IRFCollection} object (same structure as
#'   \code{compute_irfs()}): a named list with one entry per (selected) shock;
#'   each entry is a \code{n_periods x n_endo} numeric matrix of GIRF paths
#'   (deviation from the baseline path starting at \code{initial_state}).
#'   Extra attributes: \code{type = "GIRF"},
#'   \code{sss} = the stochastic steady state vector,
#'   \code{initial_state} = the state used as the GIRF starting point,
#'   \code{order} (that of \code{dr}), \code{n_periods}, \code{endo_names}, \code{exo_names}.
#'   The object is accepted by any downstream code that consumes an
#'   \code{IRFCollection}.
#' @seealso \code{\link{stochastic_steady_state}},
#'   \code{\link{compute_irfs}} (standard linear IRF from det-SS),
#'   \code{\link{compute_irfs_order2}} (non-linear IRF from det-SS)
#' @export
compute_girf <- function(dr, model, n_periods = 40L, shock_size = 1,
                         params = NULL, initial_state = NULL,
                         shock_name = NULL, n_replications = NULL,
                         seed = NULL) {
  if (!inherits(dr, "DecisionRules2")) {
    stop(
      "compute_girf: requires a DecisionRules2 object ",
      "(solve_perturbation(order=2)). Got class: ",
      paste(class(dr), collapse = ", ")
    )
  }
  ## ghxu contracted as (e %x% x): see MIXED-BLOCK LAYOUT CONVENTION
  dr <- .with_mixed_layout(dr, "u_slow")
  n_periods <- as.integer(n_periods)

  ## --- n_replications: switch between the analytic and Monte-Carlo paths ---
  ## NULL (default) -> analytic pruned-state-space GIRF (future shocks
  ##   integrated out exactly; exact under Gaussianity at order 2).
  ## integer >= 1   -> Koop-Pesaran-Potter Monte-Carlo GIRF: average the
  ##   pruned simulation over n_replications future shock paths. Needed when
  ##   the analytic integration does not apply (order 3+, non-Gaussian shocks,
  ##   OBC/regime models). Slower but assumption-light.
  use_mc <- !is.null(n_replications)
  if (use_mc) {
    n_replications <- as.integer(n_replications)
    if (length(n_replications) != 1L || is.na(n_replications) ||
        n_replications < 1L) {
      stop("compute_girf: n_replications must be a single integer >= 1 (or NULL).")
    }
  }

  order <- .dr_pruning_order(dr)
  if (order > 3L && !use_mc)
    .dynhr_abort("compute_girf: there is no analytic GIRF for an order-", order,
                 " rule. Set n_replications (Monte-Carlo GIRF).",
                 class = "dynhr_error_bad_argument")
  if (order > 3L && is.null(initial_state))
    .dynhr_abort("compute_girf: supply initial_state for an order-", order,
                 " rule: the stochastic steady state is computed up to order 3 ",
                 "only.", class = "dynhr_error_bad_argument")

  Sigma_e <- .resolve_sigma_e(dr, model, params)
  sys     <- if (order == 2L) .order2_aug_system(dr, Sigma_e)
  sss     <- if (order <= 3L)
    .pruned_ergodic_mean(dr, model, params, Sigma_e, order)

  state_idx  <- dr$state_idx
  state_names <- dr$endo_names[state_idx]

  ## --- initial_state: resolve the first-order state deviation from det-SS ---
  ## x1_start is a length-n_s vector (deviation from det-SS ys).
  if (is.null(initial_state)) {
    ## Default: stochastic steady state
    x1_start <- (sss - dr$ys)[state_idx]
  } else {
    ## Caller supplied a state in level units.  Accept either a full n_endo
    ## vector (named over endo_names) or a length-n_s vector over state vars.
    ## A named vector is matched by name; an unnamed one is taken to be in
    ## endo_names / state_idx order.
    if (!is.numeric(initial_state)) {
      stop("compute_girf: initial_state must be a numeric vector.")
    }
    if (length(initial_state) == length(state_idx)) {
      target <- state_names
    } else if (length(initial_state) == length(dr$endo_names)) {
      target <- dr$endo_names
    } else {
      stop(
        "compute_girf: initial_state has length ", length(initial_state),
        " but must have length n_state (", length(state_idx),
        ") or n_endo (", length(dr$endo_names), ")."
      )
    }
    nm <- names(initial_state)
    if (!is.null(nm)) {
      ## Equal lengths, so no unknown and no duplicate name implies none missing.
      unknown <- setdiff(nm, target)
      dup     <- unique(nm[duplicated(nm)])
      if (length(unknown) || length(dup)) {
        stop(
          "compute_girf: initial_state names must be exactly: ",
          paste(target, collapse = ", "), ". ",
          if (length(unknown))
            paste0("Unknown: '", paste(unknown, collapse = "', '"), "'. "),
          if (length(dup))
            paste0("Duplicated: '", paste(dup, collapse = "', '"), "'. "),
          "Missing: '", paste(setdiff(target, nm), collapse = "', '"), "'."
        )
      }
      initial_state <- initial_state[target]
    }
    if (length(target) == length(state_idx)) {
      x1_start <- initial_state - dr$ys[state_idx]
    } else {
      x1_start <- (initial_state - dr$ys)[state_idx]
    }
    names(x1_start) <- state_names
  }

  endo   <- dr$endo_names
  exo    <- dr$exo_names
  n_endo <- length(endo)
  n_exo  <- length(exo)
  n_s    <- length(state_idx)

  ## --- shock_name: select shocks to compute ---
  if (!is.null(shock_name)) {
    if (!is.character(shock_name) || length(shock_name) != 1L) {
      stop("compute_girf: shock_name must be a single character string or NULL.")
    }
    if (!(shock_name %in% exo)) {
      stop(
        "compute_girf: shock_name '", shock_name,
        "' not found in dr$exo_names. Available: ",
        paste(exo, collapse = ", ")
      )
    }
    shock_idx <- which(exo == shock_name)
  } else {
    shock_idx <- seq_len(n_exo)
  }

  ## Sub-matrices for state variables only
  hx  <- dr$ghx[state_idx, , drop = FALSE]   # n_s x n_s
  hu  <- dr$ghu[state_idx, , drop = FALSE]   # n_s x n_exo
  hxu <- dr$ghxu[state_idx, , drop = FALSE]  # n_s x n_s*n_exo

  ## Cholesky factor for shock scaling (same convention as compute_irfs):
  ## IRF for shock k uses the k-th column of chol(Sigma_e) (lower triangular).
  ## Keeps the correlations of a singular (PSD) Sigma_e too.
  L_chol <- .sigma_e_chol_lower(Sigma_e)

  irfs <- vector("list", length(shock_idx))
  names(irfs) <- exo[shock_idx]

  if (order > 2L) {
    E_imp <- L_chol[, shock_idx, drop = FALSE] * shock_size
    irfs[] <- if (use_mc)
      .girf_pruned_mc(dr, order, x1_start, E_imp, L_chol, n_periods,
                      n_replications, seed)
    else
      .girf_order3_analytic(dr, Sigma_e, x1_start, E_imp, n_periods)
  } else if (use_mc) {
    ## ======================================================================
    ## Monte-Carlo (Koop-Pesaran-Potter) GIRF path.
    ## GIRF(h) = E[y_{t+h} | x_t = x_start, eps_t = e_k]
    ##         - E[y_{t+h} | x_t = x_start]            (eps_t random)
    ## with future shocks (h>=2) drawn from N(0, Sigma_e) in both expectations.
    ## Matches the validated Gate-7 oracle convention exactly.
    ## ======================================================================
    if (!is.null(seed)) .local_seed(as.integer(seed))  # caller's stream restored on exit (C1)

    ## Pruned-recursion state matrices (state rows only).
    hxx <- dr$ghxx[state_idx, , drop = FALSE]
    huu <- dr$ghuu[state_idx, , drop = FALSE]
    hss <- dr$ghss[state_idx]
    ghx <- dr$ghx; ghu <- dr$ghu; ghxx <- dr$ghxx
    ghuu <- dr$ghuu; ghss <- dr$ghss; ghxu <- dr$ghxu

    pruned_output <- function(x1p, x2p, e) {
      as.numeric(ghx %*% x1p + ghu %*% e) +
        as.numeric(ghx %*% x2p) +
        0.5 * as.numeric(ghxx %*% (x1p %x% x1p)) +
        as.numeric(ghxu %*% (e %x% x1p)) +
        0.5 * as.numeric(ghuu %*% (e %x% e)) +
        0.5 * ghss
    }
    pruned_step <- function(x1p, x2p, e) {
      list(
        x1 = as.numeric(hx %*% x1p + hu %*% e),
        x2 = as.numeric(hx %*% x2p +
                          0.5 * hxx %*% (x1p %x% x1p) +
                          hxu %*% (e %x% x1p) +
                          0.5 * huu %*% (e %x% e) +
                          0.5 * hss)
      )
    }
    ## Pre-draw the future shock sequences (h >= 2), shared across the baseline
    ## and impulse paths.  Each replication uses IDENTICAL draws for both paths
    ## (common random numbers) so the common stochastic variation cancels in the
    ## difference, leaving only the low-variance impulse signal.
    ##
    ## IMPACT (h=1) convention — must match the analytic path (below):
    ##   GIRF(h) = E[y_{t+h} | x_t, eps_t = e_k] - E[y_{t+h} | x_t, eps_t = 0].
    ## The baseline impact is the DETERMINISTIC zero shock, NOT a random draw.
    ## Using a random baseline impact (eps_t ~ N) makes the estimator converge to
    ##   analytic - 0.5*ghuu*vec(Sigma_e)
    ## i.e. it spuriously subtracts the unconditional sigma^2 correction (the
    ## ghuu*Sigma term), biasing every GIRF.  With baseline impact = 0 the h=1
    ## difference is exact (deterministic) and h>=2 share the future draws, so the
    ## Monte-Carlo GIRF is an unbiased, low-variance estimator of the analytic one.
    ##
    ## Layout: eps_draws[rep, h, ] is the n_exo-vector for replication rep,
    ## period h.  Only h >= 2 rows are used (shared future shocks).

    eps_draws <- array(
      stats::rnorm(n_replications * n_periods * n_exo),
      dim = c(n_replications, n_periods, n_exo)
    )
    e_zero <- numeric(n_exo)
    ## Scale by Cholesky once: eps_draws[rep, h, ] <- L_chol %*% z
    for (rep in seq_len(n_replications)) {
      for (h in seq_len(n_periods)) {
        eps_draws[rep, h, ] <- as.numeric(L_chol %*% eps_draws[rep, h, ])
      }
    }

    for (ki in seq_along(shock_idx)) {
      k   <- shock_idx[ki]
      e_k <- as.numeric(L_chol[, k]) * shock_size

      ## Accumulate the PAIRED difference impulse - baseline per replication.
      acc_diff <- matrix(0, n_periods, n_endo)
      x2_0 <- numeric(n_s)

      for (rep in seq_len(n_replications)) {
        ## --- Baseline path: zero impact shock (h=1), shared future (h>=2) ---
        x1b <- x1_start; x2b <- x2_0
        ## --- Impulse path: structured impact e_k (h=1), shared future (h>=2) ---
        x1i <- x1_start; x2i <- x2_0

        for (h in seq_len(n_periods)) {
          e_shared <- eps_draws[rep, h, ]              # shared draw (future only)
          e_base   <- if (h == 1L) e_zero else e_shared  # baseline: 0 at impact
          e_imp    <- if (h == 1L) e_k    else e_shared  # impulse: e_k at impact

          acc_diff[h, ] <- acc_diff[h, ] +
            pruned_output(x1i, x2i, e_imp) - pruned_output(x1b, x2b, e_base)

          stb <- pruned_step(x1b, x2b, e_base)
          sti <- pruned_step(x1i, x2i, e_imp)
          x1b <- stb$x1; x2b <- stb$x2
          x1i <- sti$x1; x2i <- sti$x2
        }
      }

      girf_mat <- acc_diff / n_replications
      dimnames(girf_mat) <- list(paste0("t", seq_len(n_periods)), endo)
      irfs[[ki]] <- girf_mat
    }
  } else {
    ## ======================================================================
    ## Analytic pruned-state-space GIRF path (default).
    ##
    ## EXACT for the pruned order-2 system.  With the augmented state
    ##   xi_t = (x1_t, x2_t, x1_t (x) x1_t)
    ## the conditional mean is affine with a STATE-INDEPENDENT constant:
    ##   E[xi_{t+1} | xi_t] = Tlin xi_t + cc + c_u,
    ##   E[y_t      | xi_t] = ys + Dxi xi_t + 0.5 ghss + c_v
    ## (E[eps (x) x1 | xi] = 0, E[eps (x) eps] = vec(Sigma_e)).  The shocked
    ## and baseline expectations start from the SAME initial state and differ
    ## only in the impact shock (e_k vs 0 -- the MC path's convention), so one
    ## period after impact each augmented state is a known point and
    ##   GIRF_h = Dxi Tlin^(h-2) (xi_shock - xi_base),   h >= 2,
    ## all constants cancelling.  Pre-fix bug: the tail
    ## differenced a shocked path started at h = 2 against a baseline path
    ## started at h = 1 (one period out of step: a shock-size-independent
    ## offset equal to the baseline's own one-period drift) and dropped the
    ## post-impact x2 terms.  Away from the SSS the error was 20-47 % (rbc,
    ## k 5 % below det-SS); from the SSS it was ~0.2 %.
    ## ======================================================================
    hxx <- dr$ghxx[state_idx, , drop = FALSE]
    huu <- dr$ghuu[state_idx, , drop = FALSE]
    hss <- dr$ghss[state_idx]
    x11_start <- x1_start %x% x1_start
    ## Augmented state one period after a deterministic impact shock e.  The
    ## initial x2 is 0 (the MC path's convention); it enters only through
    ## hx x2 and cancels in the difference, so the GIRF does not depend on it.
    xi_after <- function(e) {
      x1n <- as.numeric(hx %*% x1_start + hu %*% e)
      x2n <- as.numeric(0.5 * hxx %*% x11_start + hxu %*% (e %x% x1_start) +
                          0.5 * huu %*% (e %x% e)) + 0.5 * hss
      c(x1n, x2n, x1n %x% x1n)
    }
    xi_base <- xi_after(numeric(n_exo))

    for (ki in seq_along(shock_idx)) {
      k <- shock_idx[ki]
      ## Shock vector: k-th Cholesky column, scaled
      e_k <- as.numeric(L_chol[, k]) * shock_size

      ## --- h = 1: explicit impact ---
      ## GIRF_1 = output(x1_start, e_k) - output(x1_start, 0):
      ##   y1_diff = ghu * e_k               (first-order)
      ##   y2_diff = ghxu*(e_k (x) x1_start) + 0.5*ghuu*(e_k (x) e_k)
      ## ghss and ghx*x2 cancel between shocked and baseline.
      girf_1 <- as.numeric(dr$ghu %*% e_k) +
                as.numeric(dr$ghxu %*% (e_k %x% x1_start)) +
                0.5 * as.numeric(dr$ghuu %*% (e_k %x% e_k))

      girf_mat <- matrix(0, n_periods, n_endo,
                         dimnames = list(paste0("t", seq_len(n_periods)), endo))
      girf_mat[1L, ] <- girf_1

      ## --- h = 2..n_periods: exact propagation of the conditional-mean gap ---
      dxi <- xi_after(e_k) - xi_base
      for (h in seq_len(n_periods)[-1L]) {
        girf_mat[h, ] <- as.numeric(sys$Dxi %*% dxi)
        dxi <- as.numeric(sys$Tlin %*% dxi)
      }

      irfs[[ki]] <- girf_mat
    }
  }

  class(irfs) <- "IRFCollection"
  attr(irfs, "n_periods")     <- n_periods
  attr(irfs, "endo_names")    <- endo
  attr(irfs, "exo_names")     <- exo[shock_idx]
  attr(irfs, "order")         <- order
  attr(irfs, "type")          <- "GIRF"
  attr(irfs, "method")        <- if (use_mc) "monte-carlo" else "analytic"
  if (use_mc) attr(irfs, "n_replications") <- n_replications
  attr(irfs, "sss")           <- sss
  attr(irfs, "initial_state") <- x1_start + dr$ys[state_idx]
  irfs
}


## Monte-Carlo GIRF of an order-K pruned rule (K = 3, 4, 5): the package's
## layer recursion (.pruned_layer_step), zero impact shock in the baseline,
## future shocks shared by both paths.  Returns one n_periods x n_endo matrix
## per column of E_imp (the impact shocks).
## @noRd
.girf_pruned_mc <- function(dr, K, x1_start, E_imp, L_chol, n_periods,
                            n_replications, seed) {
  if (!is.null(seed)) .local_seed(as.integer(seed))
  blocks <- .pruned_policy_blocks(dr, K)
  endo   <- dr$endo_names
  sidx   <- dr$state_idx
  n      <- length(endo)
  n_exo  <- length(dr$exo_names)
  X0     <- c(list(as.numeric(x1_start)),
              rep(list(numeric(length(sidx))), K - 1L))
  acc <- rep(list(matrix(0, n_periods, n,
                         dimnames = list(paste0("t", seq_len(n_periods)), endo))),
             ncol(E_imp))
  path <- function(E) {   # E: n_periods x n_exo
    X <- X0
    out <- matrix(0, n_periods, n)
    for (h in seq_len(n_periods)) {
      Y <- .pruned_layer_step(blocks, X, E[h, ], K, n)
      out[h, ] <- Reduce(`+`, Y)
      X <- lapply(Y, function(y) y[sidx])
    }
    out
  }
  for (rep in seq_len(n_replications)) {
    E <- matrix(stats::rnorm(n_periods * n_exo), n_periods, n_exo) %*% t(L_chol)
    E[1L, ] <- 0
    base <- path(E)
    for (k in seq_len(ncol(E_imp))) {
      E[1L, ] <- E_imp[, k]
      acc[[k]] <- acc[[k]] + (path(E) - base)
    }
  }
  lapply(acc, function(m) m / n_replications)
}

## Analytic order-3 GIRF.  Augmented state
##   xi = (x1, x2, x1 (x) x1, x3, x1 (x) x2, x1 (x) x1 (x) x1)
## (.order3_aug_system).  Its innovation r is correlated with xi through a
## linear conditional mean E[r | xi] = A xi + b, so
##   E[xi_{t+1} | xi_t] = (Tlin + G A) xi_t + const,
##   E[y_t | xi_t]      = (Dxi + Gv A) xi_t + const,
## and, the constants cancelling between the shocked and the baseline path,
##   GIRF_h = (Dxi + Gv A) (Tlin + G A)^(h-2) (xi_shock - xi_base), h >= 2.
## h = 1 is the rule evaluated at the impact shock and at zero.  Only the mean
## (zero) and covariance of the future shocks enter the difference.
## @noRd
.girf_order3_analytic <- function(dr, Sigma_e, x1_start, E_imp, n_periods) {
  blocks <- .pruned_policy_blocks(dr, 3L)
  sys  <- .order3_aug_system(dr, Sigma_e)
  A    <- .order3_cond_mean_r_coef(sys$Sigma_e, sys$jn, sys$d, sys$Dr,
                                   sys$ix1, sys$n_s)[, sys$ix1, drop = FALSE]
  Ttil <- sys$Tlin
  Ttil[, sys$ix1] <- Ttil[, sys$ix1] + sys$G %*% A
  Dtil <- sys$Dxi
  Dtil[, sys$ix1] <- Dtil[, sys$ix1] + sys$Gv %*% A

  endo <- dr$endo_names
  sidx <- dr$state_idx
  X0   <- list(as.numeric(x1_start), numeric(sys$n_s), numeric(sys$n_s))
  ## output and augmented state one period after the impact shock e
  impact <- function(e) {
    Y <- .pruned_layer_step(blocks, X0, e, 3L, length(endo))
    x <- lapply(Y, function(y) y[sidx])
    list(y = Reduce(`+`, Y),
         xi = c(x[[1L]], x[[2L]], x[[1L]] %x% x[[1L]], x[[3L]],
                x[[1L]] %x% x[[2L]], x[[1L]] %x% x[[1L]] %x% x[[1L]]))
  }
  base <- impact(numeric(length(dr$exo_names)))
  lapply(seq_len(ncol(E_imp)), function(k) {
    hit <- impact(E_imp[, k])
    out <- matrix(0, n_periods, length(endo),
                  dimnames = list(paste0("t", seq_len(n_periods)), endo))
    out[1L, ] <- hit$y - base$y
    dxi <- hit$xi - base$xi
    for (h in seq_len(n_periods)[-1L]) {
      out[h, ] <- as.numeric(Dtil %*% dxi)
      dxi <- as.numeric(Ttil %*% dxi)
    }
    out
  })
}
