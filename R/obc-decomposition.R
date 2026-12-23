## R/obc-decomposition.R
## --------------------------------------------------------------------------
## OBC historical decomposition.
##
## Provides:
##   historical_decomposition_obc() -- per-shock + constraint contributions
##
## Decomposes the smoothed endogenous path (from pkf_smoother_obc) into
## contributions from each structural shock plus a "constraint" component
## capturing the cumulative effect of binding-regime intercepts.
##
## Full pipeline:
##   kalman_filter_obc_pkf(return_store=TRUE)
##     -> pkf_smoother_obc()
##     -> historical_decomposition_obc()
## --------------------------------------------------------------------------


#' Historical decomposition for OBC piecewise-linear Kalman filter
#'
#' Decomposes the path of ALL endogenous variables into contributions from
#' each structural shock plus a "constraint" component capturing the
#' cumulative effect of binding-regime intercepts.
#'
#' For each shock j the forward recursion is run with regime-specific matrices:
#'
#'   \eqn{s_t^{(j)} = TT_t \cdot s_{t-1}^{(j)} + RR_t[:,j] \cdot \varepsilon_{j,t|T}}
#'   \eqn{x_t^{(j)} = ghx_t \cdot s_{t-1}^{(j)} + ghu_t[:,j] \cdot \varepsilon_{j,t|T}}
#'
#' The "constraint" contribution carries the accumulated binding constant:
#'
#'   \eqn{s_t^{(c)} = TT_t \cdot s_{t-1}^{(c)} + c\_state_t}
#'   \eqn{x_t^{(c)} = ghx_t \cdot s_{t-1}^{(c)} + c\_full_t}
#'
#' Summing all contributions reconstructs the smoothed endogenous path
#' (up to the initial-condition contribution from \eqn{s_{0|T} \neq 0}):
#'
#'   \eqn{\sum_j x_t^{(j)} + x_t^{(c)} = ghx_t \cdot s_{t-1} + ghu_t \cdot \varepsilon_t + c\_full_t}
#'
#' Initial conditions: the per-shock recursions start from s = 0, so on their
#' own they miss the effect of a smoothed initial state \eqn{s_{0|T} \neq 0}.
#' The \code{"initial"} component supplies it -- the shock-free, intercept-free
#' trajectory started at \code{s0} and propagated with the SAME regime-specific
#' transition matrices along \code{regime_path}:
#'
#'   \eqn{s_t^{(0)} = TT_t \cdot s_{t-1}^{(0)}, \quad
#'        x_t^{(0)} = ghx_t \cdot s_{t-1}^{(0)}}
#'
#' With \code{s0} supplied the adding-up is exact at every t, not just once
#' the initial condition has decayed. \code{s0 = NULL} (the default) leaves it
#' identically zero, i.e. the pre-0.9.2 output.
#'
#' @param smoothed_shocks  T x n_exo matrix from pkf_smoother_obc()
#'                         (rows = periods, columns = the shocks named as
#'                         \code{dr_slack$exo_names}; a matrix named by
#'                         shock on its ROWS -- the old n_exo x T orientation
#'                         -- is transposed with a message, an unnamed
#'                         n_exo x T or square one is an error)
#' @param regime_path      Integer vector length T (accepted regime per period)
#' @param regime_cache     R environment seeded by obc_ensure_policy(); when
#'                         it holds the per-period rules of a
#'                         kalman_filter_obc_pkf() run with the same
#'                         regime_path (the filter stores them there) those
#'                         time-varying rules are used, otherwise the rules
#'                         of perfect foresight of regime_path
#' @param dr_slack         Slack-regime DecisionRules
#' @param s0               Numeric length-n_state smoothed initial state, or
#'                         NULL (zero). Named entries are matched to
#'                         \code{dr_slack$state_vars}; unnamed ones are in that
#'                         order.
#' @param shock_groups     Optional named list grouping shocks (see
#'                         \code{\link{historical_decomposition}}). The
#'                         \code{constraint} and \code{initial} components are
#'                         never grouped.
#' @param model            Optional parsed model, used only as the fallback
#'                         source of \code{shock_groups}.
#' @return List with:
#'   $contributions  Named list of T x n_endo matrices (rows = periods), one
#'                   per shock (or group) plus $constraint for the
#'                   binding-constant contribution and $initial for the
#'                   initial condition
#'   $total          T x n_endo matrix: sum of all contributions
#'   $initial        T x n_endo matrix: the initial-condition contribution
#'   $orientation    \code{"time_endo"} (as \code{\link{historical_decomposition}})
#'   $endo_names     Character vector
#'   $exo_names      Character vector (with "constraint", "initial" last)
#' @export
historical_decomposition_obc <- function(smoothed_shocks, regime_path,
                                          regime_cache, dr_slack,
                                          s0 = NULL, shock_groups = NULL,
                                          model = NULL) {

  ## `smoothed_shocks` is T x n_exo (rows = periods; R/time-orientation.R:
  ## names decide, an unnamed old n_exo x T or square matrix is refused). The
  ## recursions below run on its transpose (column t = period t) and the
  ## results are transposed back to T x n_endo at the end.
  exo_names <- dr_slack$exo_names
  smoothed_shocks <- t(.orient_time_matrix(
    smoothed_shocks, exo_names, "smoothed_shocks",
    "historical_decomposition_obc"))
  n_exo   <- nrow(smoothed_shocks)
  n_T     <- ncol(smoothed_shocks)
  n_state <- length(dr_slack$state_idx)
  n_endo  <- nrow(dr_slack$ghx)
  endo_names <- dr_slack$endo_names

  if (length(regime_path) != n_T)
    stop(sprintf(
      "historical_decomposition_obc: regime_path length (%d) != n_T (%d)",
      length(regime_path), n_T
    ))

  # Per-period piecewise-linear rules: the PKF's (kalman_filter_obc_pkf()
  # stores them in the cache) or perfect foresight of regime_path.  Before
  # 0.9.3.93 every binding period used the one-period policy of
  # obc_ensure_policy() (next period slack).
  si    <- dr_slack$state_idx
  rules <- .obc_path_rules(regime_cache, regime_path)
  per <- lapply(seq_len(n_T), function(t) {
    ru <- rules[[t]]
    if (is.null(ru))
      list(ghx = dr_slack$ghx, ghu = dr_slack$ghu, c = numeric(n_endo))
    else list(ghx = ru$ghx, ghu = ru$ghu, c = as.numeric(ru$c))
  })

  # Initialize contributions: one n_endo x T per shock + "constraint"
  contributions <- c(
    setNames(lapply(seq_len(n_exo), function(j) matrix(0, n_endo, n_T)),
             exo_names),
    list(constraint = matrix(0, n_endo, n_T))
  )

  # ---- Per-shock contributions ---------------------------------------------
  for (j in seq_len(n_exo)) {
    s_j <- numeric(n_state)
    for (t in seq_len(n_T)) {
      ghx_t <- per[[t]]$ghx                    # n_endo x n_state
      ghu_t <- per[[t]]$ghu                    # n_endo x n_exo
      TT_t  <- ghx_t[si, , drop = FALSE]       # n_state x n_state
      RR_t  <- ghu_t[si, , drop = FALSE]       # n_state x n_exo
      eps_j <- smoothed_shocks[j, t]

      # Contribution to all endo vars from shock j at period t
      contributions[[j]][, t] <- drop(ghx_t %*% s_j) + ghu_t[, j] * eps_j

      # Advance state attributable to shock j
      s_j <- drop(TT_t %*% s_j) + RR_t[, j] * eps_j
    }
    rownames(contributions[[j]]) <- endo_names
  }

  # ---- Constraint contribution (accumulated binding-regime intercepts) -----
  s_c <- numeric(n_state)
  for (t in seq_len(n_T)) {
    ghx_t   <- per[[t]]$ghx
    TT_t    <- ghx_t[si, , drop = FALSE]
    c_full  <- per[[t]]$c    # n_endo (zero for the slack rule)
    c_state <- c_full[si]    # n_state

    # Contribution: accumulated constant in state-space + direct intercept
    contributions$constraint[, t] <- drop(ghx_t %*% s_c) + c_full

    # Advance constant-driven state accumulator
    s_c <- drop(TT_t %*% s_c) + c_state
  }
  rownames(contributions$constraint) <- endo_names

  # ---- Initial-condition contribution (regime-specific propagation) --------
  # Shock-free AND intercept-free: only the initial state is propagated, with
  # the same TT_t / ghx_t the accepted regime_path selects at each period.
  s0 <- if (is.null(s0)) numeric(n_state) else
    .obc_match_state_init(s0, dr_slack$state_vars, "s0",
                          "historical_decomposition_obc")
  if (length(s0) != n_state)
    stop(sprintf(
      "historical_decomposition_obc: s0 has length %d, expected %d.",
      length(s0), n_state), call. = FALSE)

  initial <- matrix(0, n_endo, n_T)
  s_i     <- s0
  for (t in seq_len(n_T)) {
    ghx_t        <- per[[t]]$ghx
    initial[, t] <- drop(ghx_t %*% s_i)
    s_i          <- drop(ghx_t[si, , drop = FALSE] %*% s_i)
  }
  rownames(initial) <- endo_names

  # ---- Optional shock groups (shock columns only) --------------------------
  groups <- .resolve_shock_groups(shock_groups, model, exo_names)
  if (!is.null(groups)) {
    shock_part    <- contributions[exo_names]
    grouped       <- .group_contributions(shock_part, groups)
    contributions <- c(grouped, contributions["constraint"])
    exo_names     <- names(grouped)
  }

  contributions$initial <- initial

  # ---- Sum to total --------------------------------------------------------
  total <- Reduce(`+`, contributions)
  rownames(total) <- endo_names

  ## Rows = periods: every matrix is T x n_endo.
  structure(
    list(
      contributions = lapply(contributions, t),
      total         = t(total),
      initial       = t(initial),
      s0            = s0,
      endo_names    = endo_names,
      exo_names     = c(exo_names, "constraint", "initial"),
      components    = names(contributions),
      shock_groups  = groups,
      orientation   = "time_endo"
    ),
    class = c("dynhr_shock_decomposition", "list")
  )
}
