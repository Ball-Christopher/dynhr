## R/mcp-solve.R
## --------------------------------------------------------------------------
## MCP (Mixed Complementarity Problem) path solver via semi-smooth Newton
## with Fischer-Burmeister reformulation and sparse block-tridiagonal linear
## algebra.
##
## Provides:
##   mcp_solve_path()  -- main MCP stacked Newton path solver
##
## ALGORITHM
##
##   Reformulate the complementarity conditions using the Fischer-Burmeister
##   function φ(a, b) = a + b − √(a² + b²).  For each period t and MCP
##   constraint j on variable x with bound b:
##
##     Lower bound (op = ">"):  φ(x_t − b,  F_j(y_{t-1}, y_t, y_{t+1}, ε_t)) = 0
##     Upper bound (op = "<"):  φ(b − x_t, −F_j(y_{t-1}, y_t, y_{t+1}, ε_t)) = 0
##
##   The stacked system is T·n_endo equations in T·n_endo unknowns, solved via
##   semi-smooth Newton with a sparse block-tridiagonal Jacobian.
##
##   The Jacobian has the standard block-tridiagonal structure, with MCP rows
##   modified by the FB chain rule:
##     J_new[i, :] = s · (∂φ/∂b · J_orig[i, :] + δ_{i, var} · ∂φ/∂a)
##   where δ_{i, var} is 1 in the column of the constrained variable and
##   s = +1 for a lower bound, −1 for an upper bound (a = b − x_t and
##   −F_j both enter with a minus sign).
##
## REFERENCES
##   Fischer, A. (1992). "A special Newton-type optimization method."
##     Optimization, 24(3-4), 269-284.
##   De Luca, T., Facchinei, F., & Kanzow, C. (1996). "A semismooth equation
##     approach to the solution of nonlinear complementarity problems."
##     Mathematical Programming, 75(3), 407-439.
##   Ferris, M. C., & Munson, T. S. (2000). "Complementarity problems in
##     GAMS and the PATH solver." Journal of Economic Dynamics and Control.
##   Guerrieri, L., & Iacoviello, M. (2015). "OccBin: A toolkit for solving
##     dynamic models with occasionally binding constraints easily."
##     Journal of Monetary Economics, 70, 22-38.
## --------------------------------------------------------------------------


# =============================================================================
# Build the stacked system with FB-modified residuals and Jacobian
# =============================================================================

#' Build the stacked MCP system with FB-modified residuals and Jacobian
#'
#' For each period t:
#'   1. Evaluate the full dynamic residual F_t and Jacobian J_t.
#'   2. For MCP-constrained equations, replace the residual with the FB
#'      complementarity function and adjust the Jacobian row via the
#'      FB chain rule.
#'   3. Assemble into a sparse block-tridiagonal dgCMatrix.
#'
#' @param Y            T × n_endo numeric matrix: current path
#' @param y0_num       Length-n_endo initial state at t=0
#' @param y_ss_num     Length-n_endo steady state (terminal condition)
#' @param eps_mat      T × n_exo shock matrix
#' @param pf_meta      Column metadata from .pf_col_meta()
#' @param mcp_meta     Column metadata from mcp_col_meta() (with spec info)
#' @param mcp_specs    List of MCP specs (from mcp_parse_tags)
#' @param compiled     dynhr_compiled (for residuals_fn, jacobian_fn)
#' @param params       Named numeric parameter vector
#' @param T, n_endo    Integer: horizon and number of endogenous variables
#' @return List with:
#'   $J   — sparse dgCMatrix (T*n_endo × T*n_endo)
#'   $R   — numeric vector (T*n_endo): stacked residual with FB modifications
#'   $fb  — n_spec × T matrix of FB residuals (for convergence check); each
#'          entry is the final residual of the spec's row, so both specs of a
#'          two-sided bound report the nested (upper-around-lower) FB value
#' @noRd
.mcp_build_stacked_system <- function(Y, y0_num, y_ss_num, eps_mat,
                                       pf_meta, mcp_meta,
                                       mcp_specs, compiled,
                                       params, T, n_endo,
                                       exo_terminal = NULL) {
  dyn      <- compiled$dynamic
  n_spec   <- length(mcp_specs)
  n_total  <- T * n_endo
  n_eq     <- dyn$n_eq

  # Preallocate
  R <- numeric(n_total)
  mag <- numeric(n_total)   # magnitude of each row's terms (Newton stop)

  # Sparse triplet storage
  i_triplet <- integer(0)
  j_triplet <- integer(0)
  v_triplet <- numeric(0)

  # FB residual matrix
  fb_mat <- if (n_spec > 0L) matrix(0, n_spec, T) else matrix(0, 0, T)

  # Determine which equation rows to use: we need exactly n_endo rows per period.
  # If n_eq == n_endo: use all rows (standard case).
  # If n_eq > n_endo: select n_endo rows — MCP-specified equations come first,
  # then neutral equations fill the rest.  This handles bind/relax models
  # where n_eq > n_endo due to equation variants.
  # If n_eq < n_endo: pad with zero rows (shouldn't happen in practice).
  eq_selector <- if (n_eq == n_endo) {
    seq_len(n_endo)
  } else if (n_eq > n_endo) {
    # Collect MCP-specified eq indices
    mcp_eqs <- sort(unique(vapply(mcp_specs, `[[`, integer(1), "eq_idx")))
    # Neutral equations: indices in 1..n_eq that are not MCP equations
    neutral_eqs <- setdiff(seq_len(n_eq), mcp_eqs)
    # Select: all MCP equations + enough neutral equations to reach n_endo
    needed <- n_endo - length(mcp_eqs)
    selected <- c(mcp_eqs, neutral_eqs[seq_len(min(needed, length(neutral_eqs)))])
    # If we still don't have n_endo, pad
    if (length(selected) < n_endo) {
      selected <- c(selected, setdiff(seq_len(n_eq), selected)[seq_len(n_endo - length(selected))])
    }
    selected[seq_len(n_endo)]
  } else {
    # n_eq < n_endo: pad with zeros
    seq_len(n_eq)
  }

  for (t in seq_len(T)) {
    row_off <- (t - 1L) * n_endo
    col_off <- (t - 1L) * n_endo

    # Build dy vector for this period
    ## with the exogenous leads and lags (a shock lead e(+1)), as
    ## perfect_foresight_solve(); .pf_make_dy() left them out of dy
    dy <- .pf_make_dy_exo(pf_meta, Y, y0_num, y_ss_num, eps_mat, t, T,
                           ncol(eps_mat), exo_terminal = exo_terminal)

    # Compute full residual and Jacobian
    Rt <- dyn$residuals_fn(dy, params, NULL)
    Jt <- dyn$jacobian_fn(dy, params, NULL)

    # Select the n_endo rows we actually use
    if (length(eq_selector) != n_endo || any(eq_selector != seq_len(n_endo))) {
      Rt <- Rt[eq_selector]
      Jt <- Jt[eq_selector, , drop = FALSE]
    }
    Mt <- .pf_term_mag(Jt, dy)

    # Remap: MCP spec eq_idx -> row in the selected system
    # Find which selected row corresponds to each spec's eq_idx
    spec_to_selected_row <- integer(n_spec)
    for (j in seq_len(n_spec)) {
      spec_to_selected_row[j] <- match(mcp_specs[[j]]$eq_idx, eq_selector)
    }

    # Apply FB modifications to MCP-constrained equations
    if (n_spec > 0L) {
      for (j in seq_len(n_spec)) {
        sp <- mcp_specs[[j]]
        sr <- spec_to_selected_row[j]   # selected row index (in 1..n_endo)
        vi <- sp$var_idx

        # Current value of constrained variable
        x_cur <- Y[t, vi]

        if (sp$op == ">") {
          # Lower bound: a = x - bound, b = F(x)
          a <- x_cur - sp$bound
          b <- Rt[sr]
        } else {
          # Upper bound: a = bound - x, b = -F(x)
          a <- sp$bound - x_cur
          b <- -Rt[sr]
        }

        # FB residual (recorded in fb_mat once every spec on the row is done)
        fb <- mcp_fb(a, b)

        # Replace original residual with FB residual
        Rt[sr] <- fb

        # Compute FB derivatives
        deriv <- mcp_fb_deriv(a, b)
        dphi_da <- deriv$da
        dphi_db <- deriv$db

        # If both derivatives are ~0 (at the kink), skip row modification.
        # isTRUE guards NaN derivatives from invalid (e.g. C<0) trial steps;
        # such steps are penalised by the merit function and discarded.
        if (isTRUE(abs(dphi_da) < .Machine$double.eps &&
                   abs(dphi_db) < .Machine$double.eps)) next

        ## phi(a, b) has the round-off of |da| |a's terms| + |db| |b's terms|
        m_fb <- abs(dphi_db) * Mt[sr] +
          abs(dphi_da) * (abs(x_cur) + abs(sp$bound))
        Mt[sr] <- if (is.finite(m_fb)) m_fb else 0

        # Modify Jacobian row sr by the chain rule d phi = phi_a da + phi_b db:
        #   lower: a = x - l, b =  F  ->  da = +e_x, db = +J_F
        #          J_new[sr, :] = +(dphi_db * J_orig[sr, :] + dphi_da * e_x)
        #   upper: a = u - x, b = -F  ->  da = -e_x, db = -J_F
        #          J_new[sr, :] = -(dphi_db * J_orig[sr, :] + dphi_da * e_x)
        # The residual flips sign with the (a, b) mapping, so the row must
        # too: without it the Newton direction is wrong in every upper row.
        # For a two-sided spec the upper FB nests the lower one (J_orig and
        # F above are the lower spec's FB row/value), and the same rule
        # applies to it.
        sgn <- if (sp$op == ">") 1 else -1
        Jt[sr, ] <- sgn * dphi_db * Jt[sr, ]

        # Add sgn * dphi_da to the current-period column of the constrained
        # variable
        dc_vi <- mcp_meta$spec_cur_dc[j]
        if (dc_vi > 0L && dc_vi <= ncol(Jt)) {
          Jt[sr, dc_vi] <- Jt[sr, dc_vi] + sgn * dphi_da
        }
      }
      # Record each spec's FB residual as the FINAL value of its row.  For a
      # two-sided spec the lower FB is only an intermediate (it is nonzero
      # whenever the upper bound binds, since then F < 0); the complementarity
      # residual is the nested upper FB, which both specs on the row report.
      fb_mat[, t] <- Rt[spec_to_selected_row]
    }

    # Store residual and route Jacobian columns into sparse triplets
    R[row_off + seq_len(n_endo)] <- Rt
    mag[row_off + seq_len(n_endo)] <- Mt

    # Route Jacobian columns to global sparse entries
    # Lag columns -> block (t, t-1)
    for (k in seq_along(mcp_meta$lag_cols)) {
      dc  <- mcp_meta$lag_cols[k]
      vi  <- mcp_meta$lag_var[k]
      gcol <- if (t > 1L) (t - 2L) * n_endo + vi else NA_integer_
      if (is.na(gcol)) next
      for (eq in seq_len(n_endo)) {
        val <- Jt[eq, dc]
        if (isTRUE(val != 0) && is.finite(val)) {
          i_triplet <- c(i_triplet, row_off + eq)
          j_triplet <- c(j_triplet, gcol)
          v_triplet <- c(v_triplet, val)
        }
      }
    }

    # Current columns -> block (t, t)
    for (k in seq_along(mcp_meta$cur_cols)) {
      dc  <- mcp_meta$cur_cols[k]
      vi  <- mcp_meta$cur_var[k]
      gcol <- col_off + vi
      for (eq in seq_len(n_endo)) {
        val <- Jt[eq, dc]
        if (isTRUE(val != 0) && is.finite(val)) {
          i_triplet <- c(i_triplet, row_off + eq)
          j_triplet <- c(j_triplet, gcol)
          v_triplet <- c(v_triplet, val)
        }
      }
    }

    # Lead columns -> block (t, t+1)
    for (k in seq_along(mcp_meta$lead_cols)) {
      dc  <- mcp_meta$lead_cols[k]
      vi  <- mcp_meta$lead_var[k]
      gcol <- if (t < T) t * n_endo + vi else NA_integer_
      if (is.na(gcol)) next
      for (eq in seq_len(n_endo)) {
        val <- Jt[eq, dc]
        if (isTRUE(val != 0) && is.finite(val)) {
          i_triplet <- c(i_triplet, row_off + eq)
          j_triplet <- c(j_triplet, gcol)
          v_triplet <- c(v_triplet, val)
        }
      }
    }
  }

  # Build sparse matrix from triplets — repr = "C" replaces deprecated
  # giveCsparse = TRUE.
  if (length(i_triplet) == 0L) {
    J <- Matrix::sparseMatrix(i = 1L, j = 1L, x = 0,
                              dims = c(n_total, n_total),
                              repr = "C")
  } else {
    J <- Matrix::sparseMatrix(
      i = i_triplet, j = j_triplet, x = v_triplet,
      dims = c(n_total, n_total),
      index1 = TRUE,  # R-style 1-based indexing
      repr = "C"
    )
  }

  list(J = J, R = R, fb = fb_mat, mag = mag)
}


# =============================================================================
# Backtracking line search
# =============================================================================


# =============================================================================
# Main MCP solver
# =============================================================================

#' Semi-smooth Newton path solver for MCP-constrained DSGE models
#'
#' Solves the T-period deterministic path for a DSGE model with occasionally
#' binding constraints expressed as Mixed Complementarity Problems (MCPs).
#'
#' The solver uses a **semi-smooth Newton method** with the **Fischer-Burmeister
#' complementarity function** to handle lower and upper bounds on endogenous
#' variables.  The stacked system (T × n_endo equations) is assembled as a
#' sparse block-tridiagonal dgCMatrix and solved via \code{Matrix::sparseQR}.
#'
#' This is the MCP analogue of Dynare's \code{perfect_foresight_solver} with
#' \code{stack_solve_algo = 7} (PATH solver), but using sparse linear algebra
#' and the FB reformulation instead of PATH's dense banded LU.
#'
#' @param compiled  dynhr_compiled (from \code{\link{compile_model}})
#' @param y0        Named numeric vector: endogenous state at t=0.
#' @param y_ss      Named numeric vector: steady state (terminal condition).
#' @param shock_path  T × n_exo numeric matrix of structural shocks (rows =
#'   periods).  Named columns must be shocks of the model
#'   (\code{varexo_names}); missing shocks are zero.  An unnamed matrix must
#'   have exactly n_exo columns (an unnamed n_exo x T or square matrix is an
#'   error; a matrix named by shock on its ROWS is transposed with a message).
#'   NULL (default): \code{n_periods} of the path the .mod file describes, as
#'   in \code{\link{perfect_foresight_solve}}; an explicit path wins.
#' @param params    Named numeric parameter vector.
#' @param mcp_specs List of MCP specs from \code{\link{mcp_parse_tags}} or
#'   \code{obc_parse_tags}.  Empty list → no constraints (standard Newton).
#' @param max_iter       Maximum Newton iterations (default 50).
#' @param tol            Newton convergence tolerance on max|R| (default 1e-8).
#' @param step_size      Initial Newton step length (default 1.0).
#' @param line_search    Logical: perform Armijo backtracking (default TRUE).
#' @param sigma_line     Armijo parameter for line search (default 1e-4).
#' @param sparse_fallback Logical: use dense \code{solve()} if sparse fails
#'   (default TRUE).
#' @param homotopy       Continuation strategy for cold starts. \code{"auto"}
#'   (default) tries a direct solve first and, only if it fails, escalates
#'   through a ladder of continuation runs (4, 16, 64 stages) that ramp the
#'   shock path from zero (steady state) to its full value, warm-starting each
#'   stage. So easy problems are unchanged and hard cold starts are rescued
#'. An integer \code{>= 1} forces exactly that many stages;
#'   \code{1} is a single direct solve.
#' @param method         Sparse-solve method: \code{"sparse"} (uses
#'   \code{Matrix::sparseQR}), \code{"dense"} (uses \code{solve}), or
#'   \code{"auto"} (chooses dense for \code{T * n_endo < 100}, sparse otherwise).
#' @param backend        Sparse solve backend: \code{"Matrix"} (the only one).
#'   \code{"Rcpp"} is deprecated: it warns and uses \code{Matrix::solve} too.
#' @param Y_init         Optional initial path (T × n_endo matrix) for
#'   warm-starting.  NULL → initialize at steady state (default).
#' @param n_periods      Number of periods when \code{shock_path} is NULL
#'   (default 100).
#' @return List with:
#'   \item{Y}{T × n_endo solution matrix (rows = periods, cols = variables).}
#'   \item{irf}{T × n_endo deviation from steady state.}
#'   \item{converged}{Logical: TRUE if Newton converged; FALSE also warns
#'   (class \code{dynhr_warning_pf_noconv}).}
#'   \item{n_iter}{Integer: Newton iterations used.}
#'   \item{max_res}{Numeric: final max|R_stack|.}
#'   \item{fb_final}{T × n_spec matrix (rows = periods) of final FB residuals.}
#'   \item{active_set}{Integer vector (length T): per-period binding bitfield.}
#'   \item{endo_names}{Character: variable ordering of Y columns.}
#'   \item{merit_history}{Numeric vector: merit function value per iteration.}
#' @export
#'
#' @examples
#' \dontrun{
#' model <- parse_mod("nk_zlb_dynare.mod")
#' compiled <- compile_model(model)
#' ss <- solve_steady_state(model, compiled, model$param_values)
#' specs <- mcp_parse_tags(model)
#' shock_path <- matrix(0, nrow = 40, ncol = length(model$varexo_names))
#' shock_path[1, 1] <- -0.01  # negative demand shock
#' result <- mcp_solve_path(compiled, ss$values, ss$values,
#'                           shock_path, model$param_values, specs)
#' }
mcp_solve_path <- function(compiled,
                            y0,
                            y_ss,
                            shock_path      = NULL,
                            params,
                            mcp_specs       = list(),
                            max_iter        = 50L,
                            tol             = 1e-8,
                            step_size       = 1.0,
                            line_search     = TRUE,
                            sigma_line      = 1e-4,
                            sparse_fallback = TRUE,
                            homotopy        = "auto",
                            method          = c("sparse", "dense", "auto"),
                            backend         = c("Matrix", "Rcpp"),
                            Y_init          = NULL,
                            n_periods       = 100L) {

  dyn    <- compiled$dynamic
  n_endo <- length(dyn$endo_names)
  n_eq   <- dyn$n_eq
  mcp_specs <- .mcp_specs_checked(mcp_specs, compiled$model, params,
                                  "mcp_solve_path")
  n_spec <- length(mcp_specs)

  # Validate: with MCP constraints, we need n_eq >= n_endo - n_distinct_specs
  # (some equations get replaced by FB constraints)
  if (n_spec > 0L && n_eq < n_endo) {
    .dynhr_warn(sprintf(
      "mcp_solve_path: n_eq (%d) < n_endo (%d). MCP constraints replace equations,",
      n_eq, n_endo),
      " but fewer equations than variables suggests an underdetermined system.")
  }

  # Normalize shock_path to T x n_exo in exo_names order by the one
  # rows = periods rule (R/time-orientation.R): named columns may be a subset
  # (missing shocks are zero); an unnamed matrix must carry one column per
  # shock (an n_exo x T matrix is refused, not read as an n_exo-period path).
  # NULL: the path the .mod file describes, as in perfect_foresight_solve().
  caller <- "mcp_solve_path"
  if (is.null(shock_path)) {
    mx <- .pf_model_exo(compiled$model, dyn$exo_names, as.integer(n_periods),
                        caller)
    eps_mat <- mx$eps
    eps_base <- matrix(rep(mx$init, each = nrow(eps_mat)), nrow(eps_mat))
    ## the value of a shock lead after the last period
    exo_term <- mx$term
    term_base <- mx$init
  } else {
    dt <- compiled$model$det_shocks
    if (is.data.frame(dt) && nrow(dt) > 0L)
      .dynhr_inform(caller, ": `shock_path` was given, so the model's shocks ",
                    "periods/values entries are not used.", once = TRUE,
                    key = "mcp:shock_path_wins")
    eps_mat <- .kf_time_in(shock_path, dyn$exo_names, "shock_path",
                           caller, subset = TRUE, fill = 0)
    eps_base <- 0
    exo_term <- NULL           # after y_ss is aligned
    term_base <- 0
  }
  T <- nrow(eps_mat)

  # Align y0 and y_ss
  y0_num   <- as.numeric(.pf_match_state(y0, dyn$endo_names, dyn$exo_names,
                                         "y0", caller))
  y_ss_num <- as.numeric(.pf_match_state(y_ss, dyn$endo_names, dyn$exo_names,
                                         "y_ss", caller))
  if (is.null(exo_term))
    exo_term <- .pf_exo_after(compiled, params, y_ss_num, eps_mat[T, ],
                              0 * eps_mat[T, ])

  # Precompute column metadata
  pf_meta  <- .pf_col_meta(dyn)
  mcp_meta <- mcp_col_meta(dyn, mcp_specs)

  # Select linear algebra method and backend
  method  <- match.arg(method)
  backend <- match.arg(backend)
  if (backend == "Rcpp")
    .dynhr_warn("mcp_solve_path: backend = \"Rcpp\" is deprecated and uses ",
                "Matrix::solve(), the same solver as backend = \"Matrix\". The ",
                "compiled solver needed a library the package is not built ",
                "with, so it never ran.",
                once = TRUE, class = "dynhr_warning_mcp_backend")
  if (method == "auto") {
    method <- if (T * n_endo < 100L) "dense" else "sparse"
  }

  # Initialize path: warm-start or steady state
  if (!is.null(Y_init)) {
    Y <- .orient_time_matrix(Y_init, dyn$endo_names, "Y_init", caller,
                             n_periods = T)
  } else {
    Y <- matrix(rep(y_ss_num, T), nrow = T, byrow = TRUE)
    colnames(Y) <- dyn$endo_names
  }

  # ==========================================================================
  # Inner semi-smooth Newton solve, parameterised by the shock path + warm
  # start. Reused by the homotopy/continuation driver below. Globalised with an
  # Armijo line search, a best-vetted-point fallback on line-search failure,
  # and a Levenberg-Marquardt step when the FB Jacobian singularises.
  # ==========================================================================
  .mcp_run_newton <- function(Y_start, eps_use, term_use = NULL) {
    Y_loc <- Y_start
    colnames(Y_loc) <- dyn$endo_names

    merit_fn <- function(Y_try) {
      ss <- .mcp_build_stacked_system(
        Y_try, y0_num, y_ss_num, eps_use,
        pf_meta, mcp_meta, mcp_specs, compiled,
        params, T, n_endo, exo_terminal = term_use
      )
      if (anyNA(ss$R) || any(!is.finite(ss$R))) return(1e30)  # invalid step
      0.5 * sum(ss$R * ss$R)
    }

    conv_loc    <- FALSE
    n_iter_loc  <- 0L
    max_res_loc <- Inf
    fb_loc      <- matrix(0, n_spec, T)
    merit_loc   <- numeric(0)
    res_hist    <- numeric(0)

    for (iter in seq_len(max_iter)) {
      n_iter_loc <- iter

      sys <- .mcp_build_stacked_system(
        Y_loc, y0_num, y_ss_num, eps_use,
        pf_meta, mcp_meta, mcp_specs, compiled,
        params, T, n_endo, exo_terminal = term_use
      )

      # Non-finite residuals (e.g. C^(-sigma) with C<0 after an over-large
      # cold-start step): abort this run cleanly so the homotopy driver can
      # retry with finer staging. Guards against `if (NA)` downstream.
      if (anyNA(sys$R) || any(!is.finite(sys$R))) {
        max_res_loc <- Inf
        break
      }

      max_res     <- max(abs(sys$R))
      max_res_loc <- max_res
      fb_loc      <- sys$fb

      theta_cur <- 0.5 * sum(sys$R * sys$R)
      merit_loc <- c(merit_loc, theta_cur)

      ## the FB residuals are rows of R; .pf_newton_stop() is relative to each
      ## row's terms as well as absolute, so the units do not matter
      if (.pf_newton_stop(sys$R, sys$mag, tol, res_hist)) {
        conv_loc <- TRUE
        break
      }
      res_hist <- c(res_hist, max_res)

      # ---- Solve J * delta = -R (with singular-Jacobian LM fallback) ----
      delta_vec <- if (method == "dense") {
        tryCatch(solve(as.matrix(sys$J), -sys$R), error = function(e) NULL)
      } else {
        tryCatch(as.numeric(Matrix::solve(sys$J, -sys$R)),
                 error = function(e) NULL)
      }

      # Singular / non-finite plain solve → Levenberg-Marquardt damped step.
      if ((is.null(delta_vec) || anyNA(delta_vec) || any(!is.finite(delta_vec)))) {
        if (sparse_fallback) {
          sol <- .pf_robust_solve(sys$J, sys$R, sparse_fallback = TRUE)
          delta_vec <- sol$delta
        } else if (is.null(delta_vec)) {
          stop("mcp_solve_path: singular Jacobian at iter ", iter,
               ". Sys.J: ", deparse(dim(sys$J)))
        }
      }

      if (is.null(delta_vec) || anyNA(delta_vec) || any(!is.finite(delta_vec))) {
        .dynhr_warn("mcp_solve_path: non-finite Newton step at iter ", iter,
                "; aborting.")
        break
      }

      # ---- Line search or direct step ----
      if (line_search) {
        ls <- .line_search(
          Y_loc, delta_vec, sys$R, sys$J, theta_cur, merit_fn,
          sigma = sigma_line, max_ls = 20L, n_endo = n_endo, T = T
        )

        if (is.null(ls$Y_new)) {
          # No tried step reduced the merit — do NOT take a blind half step
          # (the old behaviour blew the path up). Stop this run; the
          # homotopy driver can retry with continuation. With max|R| < tol
          # already, only round-off is left (.pf_newton_stop()).
          conv_loc <- max_res < tol
          break
        }
        Y_loc <- ls$Y_new
      } else {
        alpha <- step_size
        for (t in seq_len(T)) {
          idx_t <- (t - 1L) * n_endo + seq_len(n_endo)
          Y_loc[t, ] <- Y_loc[t, ] + alpha * delta_vec[idx_t]
        }
      }
    }

    list(Y = Y_loc, converged = conv_loc, n_iter = n_iter_loc,
         max_res = max_res_loc, fb = fb_loc, merit_history = merit_loc)
  }

  # ==========================================================================
  # Homotopy / continuation driver. Ramp the shock path from zero (the
  # initval levels for a model-built path) to its full value over `n_stage` stages, warm-starting each stage.
  # ==========================================================================
  run_homotopy <- function(n_stage) {
    n_stage <- max(1L, as.integer(n_stage))
    Y_cur   <- Y
    res     <- NULL
    for (st in seq_len(n_stage)) {
      frac   <- if (n_stage == 1L) 1 else st / n_stage
      eps_st <- (1 - frac) * eps_base + frac * eps_mat
      term_st <- (1 - frac) * term_base + frac * exo_term
      res    <- .mcp_run_newton(Y_cur, eps_st, term_st)
      Y_cur  <- res$Y
      if (!res$converged && st < n_stage && !all(is.finite(res$Y))) break
    }
    res
  }

  auto_mode <- identical(homotopy, "auto")
  n_stage   <- if (auto_mode) 1L else max(1L, as.integer(homotopy))

  result <- run_homotopy(n_stage)

  if (auto_mode && !result$converged) {
    for (ns in c(4L, 16L, 64L)) {
      result <- run_homotopy(ns)
      if (result$converged) break
    }
  }

  Y             <- result$Y
  converged     <- result$converged
  n_iter        <- result$n_iter
  max_res_final <- result$max_res
  fb_final      <- result$fb
  merit_hist    <- result$merit_history

  if (!converged) .pf_warn_noconv("mcp_solve_path", max_res_final)

  # Extract active set
  active_set <- mcp_assemble_active_set(Y, mcp_specs, tol = 1e-6)

  # Build output
  y_ss_mat <- matrix(rep(y_ss_num, T), nrow = T, byrow = TRUE)
  irf      <- Y - y_ss_mat
  colnames(irf) <- dyn$endo_names
  rownames(irf) <- paste0("t", seq_len(T))
  colnames(Y) <- dyn$endo_names
  rownames(Y) <- paste0("t", seq_len(T))

  list(
    Y             = Y,
    irf           = irf,
    converged     = converged,
    n_iter        = n_iter,
    max_res       = max_res_final,
    fb_final      = t(fb_final),          # T x n_spec (rows = periods)
    active_set    = active_set,
    endo_names    = dyn$endo_names,
    merit_history = merit_hist
  )
}


# =============================================================================
# Steady-state MCP solver
# =============================================================================

#' Solve for steady state with MCP (bound) constraints
#'
#' Extends the standard steady-state solver to handle models with occasionally
#' binding constraints at the steady state.  Uses the same Fischer-Burmeister
#' semi-smooth Newton approach as \code{mcp_solve_path()}, but on the STATIC
#' model (no time dimension).
#'
#' For each MCP-constrained variable x with bound b:
#'   phi(x - b, f_static(x, params)) = 0
#' where f_static is the steady-state residual function and phi is the
#' Fischer-Burmeister function.
#'
#' This is useful when a constraint binds in the steady state (e.g., a
#' permanently binding ZLB or a capacity constraint that is always active).
#'
#' @param compiled  dynhr_compiled (from \code{\link{compile_model}})
#' @param params    Named numeric parameter vector
#' @param mcp_specs List of MCP specs from \code{\link{mcp_parse_tags}}.
#'   Empty list → standard steady-state solve (no bounds).
#' @param y0        Optional initial guess for steady state (named numeric).
#' @param max_iter  Maximum Newton iterations (default 50)
#' @param tol       Convergence tolerance on max|R| (default 1e-10)
#' @param verbose   Logical: print progress messages (default FALSE)
#' @return List with:
#'   \item{values}{Named numeric: steady-state values}
#'   \item{converged}{Logical}
#'   \item{n_iter}{Integer: Newton iterations used}
#'   \item{max_res}{Numeric: final max|residual|}
#' @export
mcp_solve_steady <- function(compiled, params, mcp_specs = list(),
                              y0 = NULL, max_iter = 50L, tol = 1e-10,
                              verbose = FALSE) {
  static <- compiled$static
  n_endo <- length(static$endo_names)
  # Exogenous names come from the dynamic model (static model may not store them)
  exo_names <- compiled$dynamic$exo_names %||% compiled$model$varexo_names %||% character(0)
  n_exo  <- length(exo_names)
  mcp_specs <- .mcp_specs_checked(mcp_specs, compiled$model, params,
                                  "mcp_solve_steady")
  n_spec <- length(mcp_specs)

  # Steady-state residual and Jacobian
  # Signature: res_fn(y, x, params, y_ss)
  #   y      = named endogenous vector
  #   x      = named exogenous vector (all zero at SS)
  #   params = parameter vector
  #   y_ss   = steady state
  res_fn <- static$residuals_fn
  jac_fn <- static$jacobian_fn

  # Exogenous variables at steady state (all zero)
  x_ss <- setNames(rep(0, n_exo), exo_names)

  # Ensure params is a plain numeric vector
  if (is.list(params)) params <- unlist(params)

  # Initial guess for endogenous variables (unnamed: one per variable)
  if (!is.null(y0) && is.null(names(y0)))
    y0 <- .match_by_name(y0, static$endo_names, "y0", "mcp_solve_steady")
  y <- if (!is.null(y0)) setNames(as.numeric(y0[static$endo_names]), static$endo_names)
       else setNames(rep(0, n_endo), static$endo_names)
  y[is.na(y)] <- 0

  converged <- FALSE
  n_iter <- 0L
  res_hist <- numeric(0)

  for (iter in seq_len(max_iter)) {
    n_iter <- iter
    R <- res_fn(y, x_ss, params, y)
    J <- jac_fn(y, x_ss, params, y)
    mag <- .pf_term_mag(J, y)

    # Apply FB modifications for MCP-constrained equations
    if (n_spec > 0L) {
      for (j in seq_len(n_spec)) {
        sp <- mcp_specs[[j]]
        ei <- sp$eq_idx
        vi <- sp$var_idx
        x_cur <- y[vi]

        a <- if (sp$op == ">") x_cur - sp$bound else sp$bound - x_cur
        b <- if (sp$op == ">") R[ei] else -R[ei]

        fb <- mcp_fb(a, b)
        deriv <- mcp_fb_deriv(a, b)

        # Replace equation residual with FB function
        R[ei] <- fb
        # Modify Jacobian row (chain rule; see .mcp_build_stacked_system):
        # lower (a = x - l, b = F) gives +(db * J + da * e_x); upper
        # (a = u - x, b = -F) gives -(db * J + da * e_x).
        sgn <- if (sp$op == ">") 1 else -1
        J[ei, ] <- sgn * deriv$db * J[ei, ]
        J[ei, vi] <- J[ei, vi] + sgn * deriv$da
        m_fb <- abs(deriv$db) * mag[ei] +
          abs(deriv$da) * (abs(x_cur) + abs(sp$bound))
        mag[ei] <- if (is.finite(m_fb)) m_fb else 0
      }
    }

    max_res <- max(abs(R))
    if (.pf_newton_stop(R, mag, tol, res_hist)) {
      converged <- TRUE
      break
    }
    res_hist <- c(res_hist, max_res)

    # Newton step
    delta <- solve(J, -R)
    if (anyNA(delta)) break

    # Line search
    alpha <- 1.0
    for (ls in seq_len(20L)) {
      y_try <- y + alpha * delta
      names(y_try) <- static$endo_names
      R_try <- res_fn(y_try, x_ss, params, y_try)

      # Apply FB to MCP rows for merit
      if (n_spec > 0L) {
        for (j in seq_len(n_spec)) {
          sp <- mcp_specs[[j]]
          ei <- sp$eq_idx
          vi <- sp$var_idx
          a <- if (sp$op == ">") y_try[vi] - sp$bound else sp$bound - y_try[vi]
          b <- if (sp$op == ">") R_try[ei] else -R_try[ei]
          R_try[ei] <- mcp_fb(a, b)
        }
      }

      if (max(abs(R_try)) <= (1 - alpha * 0.5) * max_res || max(abs(R_try)) < tol)
        break
      alpha <- alpha * 0.5
    }

    y <- y + alpha * delta
  }

  # Build named output
  values <- rep(0, n_endo)
  names(values) <- static$endo_names
  values[static$endo_names] <- y

  list(
    values    = values,
    converged = converged,
    n_iter    = n_iter,
    max_res   = if (converged) max_res else Inf
  )
}
