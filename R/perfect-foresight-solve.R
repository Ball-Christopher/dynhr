## R/perfect-foresight-solve.R
## --------------------------------------------------------------------------
## Perfect-foresight stacked Newton path solver for non-stationary BGP models.
##
## Provides:
##   pf_boundary_exo()          -- extract exo init/terminal levels from
##                                 a parsed model's initval/endval block
##   perfect_foresight_solve()  -- stacked Newton solver for deterministic
##                                 transition paths without steady state
##
## ALGORITHM
##
##   Solves the stacked T-period system:
##     F_i(y_{t-1}, y_t, y_{t+1}, ε_t) = 0   t = 1..T, i = 1..n_endo
##
##   Boundary conditions:
##     y_0 = y_init (given, from initval block)
##     y_{T+1} = y_terminal (given, from endval block)
##
##   The stacked Jacobian is block-tridiagonal, assembled as a sparse
##   dgCMatrix and solved via Matrix::sparseQR.
##
##   This handles the case where Dynare's perfect_foresight_solver is used
##   for non-stationary BGP models (e.g., Ramsey_Cass_Koopmans, Solow).
##   Unlike mcp_solve_path(), there are no MCP/Fischer-Burmeister
##   modifications — just plain dynamic residuals.
##
## REFERENCES
##   Adjemian & Juillard (2025) — Stochastic Extended Path
##   Dynare perfect_foresight_solver (stack_solve_algo=0/7)
## --------------------------------------------------------------------------


# =============================================================================
# pf_boundary_exo: extract exo init / terminal values from parsed model blocks
# =============================================================================

#' Extract exogenous boundary values from a parsed model's initval or endval block
#'
#' A parsed model returned by \code{\link{parse_mod}} stores the evaluated
#' \code{initval} and \code{endval} blocks as named numeric vectors over
#' \emph{all} model variables (endo + exo).  This helper filters those vectors
#' down to the exogenous variables and returns a clean named numeric vector
#' suitable for passing as \code{exo_init} or \code{exo_terminal} to
#' \code{\link{perfect_foresight_solve}}.
#'
#' @section Named-vector footgun:
#' Expression values derived from parameters (e.g. \code{p["g"]}) carry
#' stray names, so \code{c(A = p["g"])} produces \code{A.g}, not \code{A}.
#' This function guards against that by calling
#' \code{setNames(unname(values), exo_names)}, ensuring the result's names are
#' exactly \code{model$varexo_names} with no dotted suffixes.
#'
#' @param model  A parsed dynhr model, i.e. the list returned by
#'   \code{\link{parse_mod}}.
#' @param which  Character scalar: \code{"init"} (default) to extract the
#'   period-0 exogenous values from the \code{initval} block (use as
#'   \code{exo_init} in \code{perfect_foresight_solve}), or
#'   \code{"terminal"} to extract the post-terminal (t=T+1) values from the
#'   \code{endval} block (use as \code{exo_terminal}).
#'
#' @return A named numeric vector of length \code{length(model$varexo_names)}
#'   with names exactly equal to \code{model$varexo_names}, or \code{NULL}
#'   if the relevant block is absent or contains no exogenous entries.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' m  <- parse_mod("Solow_nonstationary_pp.mod", verbose = FALSE)
#' cm <- compile_model(m, verbose = FALSE)
#' T  <- 100L
#' exo_path <- cbind(A = (1 + m$param_values["g"])^(1:T),
#'                   L = (1 + m$param_values["n"])^(1:T))
#' result <- perfect_foresight_solve(
#'   cm, y0, y_terminal, exo_path, m$param_values,
#'   n_periods    = T,
#'   exo_init     = pf_boundary_exo(m, "init"),
#'   exo_terminal = pf_boundary_exo(m, "terminal")
#' )
#' }
pf_boundary_exo <- function(model, which = c("init", "terminal")) {
  which <- match.arg(which)

  exo_names <- model$varexo_names
  if (is.null(exo_names) || length(exo_names) == 0L)
    return(NULL)

  block <- if (which == "init") model$initval else model$endval

  # Block absent or empty
  if (is.null(block) || length(block) == 0L)
    return(NULL)

  # Filter to exogenous entries only
  present <- intersect(exo_names, names(block))
  if (length(present) == 0L)
    return(NULL)

  # Build a full-length vector, NA for any exo not in block
  raw_vals <- block[exo_names]        # named subset (NA where absent)

  # Guard: force names to be exactly exo_names, not dotted compound names
  # that arise when block values carry stray names from parameter look-ups
  # (e.g. `A = p["g"]` produces name "A.g", silently breaking vec[exo_names]).
  setNames(unname(raw_vals), exo_names)
}


# =============================================================================
# Extended dy builder with exogenous variable lead/lag support
# =============================================================================

#' Build named dy vector for one period, with exogenous variable lead/lag support
#'
#' The compiled residual/Jacobian functions may reference exogenous variables
#' at leads or lags (e.g., dy["A__m1"], dy["L__m1"]) even though the column map
#' only lists them at lag 0. This function extends .pf_make_dy() to detect and
#' fill those additional entries by shifting the eps_mat rows.
#'
#' @param meta       Output of .pf_col_meta()
#' @param Y          T × n_endo numeric matrix (current path)
#' @param y0_num     Length-n_endo numeric: initial state
#' @param y_term_num Length-n_endo numeric: terminal condition
#' @param eps_mat    T × n_exo numeric matrix: exogenous path
#' @param t          Period index (1-based)
#' @param T          Total horizon
#' @param n_exo      Number of exogenous variables
#' @param exo_init   Optional length-n_exo numeric: period-0 values for
#'   exogenous variables (from initval block). If NULL, uses eps_mat row 1.
#' @return Named numeric vector of length covering all columns the residuals
#'         function might reference (endo at all leads/lags + exo at lag -1..+1)
#' @noRd
.pf_make_dy_exo <- function(meta, Y, y0_num, y_term_num, eps_mat, t, T, n_exo,
                             exo_init = NULL, exo_terminal = NULL) {
  # Start with the standard dy (endo + exo at current period)
  dy <- .pf_make_dy(meta, Y, y0_num, y_term_num, eps_mat[t, ], t, T)

  # Check what exogenous variable entries the residuals function might need
  # at non-zero leads/lags. The column map only has exo at lag 0, but the
  # compiled function may reference exo at lag -1 or +1.
  # We detect this by checking if the function tries to access names we
  # haven't set, but since R returns NA for missing named elements,
  # we proactively fill all reasonable exo lead/lag combos.

  exo_names <- colnames(eps_mat)
  if (is.null(exo_names) || length(exo_names) == 0) return(dy)

  # Build the initial exo values: prefer exo_init if provided, else use eps_mat row 1
  exo_init_vec <- if (!is.null(exo_init)) {
    as.numeric(exo_init[exo_names])
  } else {
    eps_mat[1L, ]
  }
  if (anyNA(exo_init_vec)) exo_init_vec <- eps_mat[1L, ]

  # Build the post-terminal exo values A(T+1) for exo LEAD references at t=T:
  # prefer exo_terminal (e.g. the endval exogenous level), else fall back to the
  # last row of eps_mat. The fallback is WRONG for a non-constant terminal exo
  # (a growing deterministic path, e.g. Solow's A=(1+g)^t, where A(T+1) differs
  # from A(T)=eps_mat[T,]); such callers must supply exo_terminal.
  if (is.null(exo_terminal)) exo_terminal <- attr(eps_mat, "after")
  exo_term_vec <- if (!is.null(exo_terminal)) {
    as.numeric(exo_terminal[exo_names])
  } else {
    eps_mat[T, ]
  }
  if (anyNA(exo_term_vec)) exo_term_vec <- eps_mat[T, ]

  for (ei in seq_along(exo_names)) {
    enm <- exo_names[ei]
    for (ll in c(-1L, 1L)) {
      ll_key <- paste0(enm, "__", if (ll < 0) paste0("m", abs(ll)) else paste0("p", ll))
      # Check if this key already exists in dy (unlikely for exo, but be safe)
      if (ll_key %in% names(dy)) next

      # Compute the value from eps_mat at shifted period
      # lead_lag = -1 (lag): need t-1's value  → t + (-1) = t - 1
      # lead_lag = +1 (lead): need t+1's value → t + (+1) = t + 1
      shifted_t <- t + ll
      val <- if (shifted_t < 1L) {
        # Before first period: use the period-0 exogenous values
        # (from the initval block, e.g. A₀=1, L₀=1)
        exo_init_vec[ei]
      } else if (shifted_t > T) {
        # After last period: use the post-terminal exogenous level A(T+1),
        # NOT eps_mat[T,] (= A(T)) — see exo_term_vec above.
        exo_term_vec[ei]
      } else {
        eps_mat[shifted_t, ei]
      }

      # Append to dy vector
      dy[[ll_key]] <- val
    }
  }

  dy
}


# =============================================================================
# Build the stacked system (no MCP modifications)
# =============================================================================

#' Build the stacked perfect-foresight system with sparse block-tridiagonal Jacobian
#'
#' For each period t:
#'   1. Evaluate the full dynamic residual F_t and Jacobian J_t.
#'   2. Route Jacobian columns into the sparse block-tridiagonal matrix.
#'   3. Assemble into (T·n_endo) × (T·n_endo) dgCMatrix.
#'
#' @param Y          T × n_endo numeric matrix: current path
#' @param y0_num     Length-n_endo initial state at t=0 (initval)
#' @param y_term_num Length-n_endo terminal condition at t=T+1 (endval)
#' @param eps_mat    T × n_exo shock/exogenous variable matrix
#' @param meta       Column metadata from .pf_col_meta()
#' @param compiled   dynhr_compiled (for residuals_fn, jacobian_fn)
#' @param params     Named numeric parameter vector
#' @param y_ss_num   Length-n_endo numeric: steady-state / terminal values passed
#'   as the third argument to \code{residuals_fn} and \code{jacobian_fn} (the
#'   \code{ss} / \code{STEADY_STATE()} oracle). Must be the reordered terminal
#'   vector (\code{y_term_num}) rather than \code{NULL}: some compiled models
#'   reference \code{ss["varname"]} directly in the generated code (issue I11).
#' @param T, n_endo  Integer: horizon and number of endogenous variables
#' @param exo_init   Optional length-n_exo numeric: period-0 values for
#'   exogenous variables (from initval). Used for correct lagged exo values.
#' @param ctrl       Optional controlled-paths swap from
#'   \code{.pf_controlled_setup()}: for every (period p, exogenized endogenous
#'   i, endogenized exogenous j) the stacked column (p-1)*n_endo + i holds
#'   dF_p / d eps_{p,j} instead of dF / d y_{p,i} (Dynare 7's
#'   controlled_paths_substitute_stacked_jacobian.m).  NULL = no swap.
#' @return List with:
#'   $J  — sparse dgCMatrix (T*n_endo × T*n_endo)
#'   $R  — numeric vector (T*n_endo): stacked residuals
#' @noRd
.pf_build_stacked_system <- function(Y, y0_num, y_term_num, eps_mat,
                                      meta, compiled, params, T, n_endo,
                                      exo_init = NULL, exo_terminal = NULL,
                                      y_ss_num = NULL, ctrl = NULL) {
  dyn     <- compiled$dynamic
  n_total <- T * n_endo
  n_exo   <- length(dyn$exo_names)

  # Build the named ss vector passed to residuals_fn / jacobian_fn as the
  # STEADY_STATE() oracle.  Some compiled models reference ss["varname"]
  # directly (e.g. `dy["yhat__0"] - ss["y"]` for the output gap definition).
  # Passing NULL causes ss["y"] → NULL → numeric(0) → "replacement has length
  # zero" (issue I11).  Use y_term_num if supplied, else y_term_num itself
  # (the terminal values are the natural steady-state proxy).
  y_ss_oracle <- if (!is.null(y_ss_num)) {
    setNames(y_ss_num, dyn$endo_names)
  } else {
    setNames(y_term_num, dyn$endo_names)
  }

  # Preallocate residual, and each equation's term magnitude (Newton stop)
  R <- numeric(n_total)
  mag <- numeric(n_total)

  # Preallocate sparse triplet storage using jac_triplets NNZ budget.
  # Falls back to growing vectors when jac_triplets is NULL.
  jt <- dyn$jac_triplets
  if (!is.null(jt) && length(jt) > 0L) {
    nnz_est   <- T * length(jt)
    i_triplet <- integer(nnz_est)
    j_triplet <- integer(nnz_est)
    v_triplet <- numeric(nnz_est)
    pre_alloc <- TRUE
    ptr       <- 0L
  } else {
    i_triplet <- integer(0)
    j_triplet <- integer(0)
    v_triplet <- numeric(0)
    pre_alloc <- FALSE
  }

  for (t in seq_len(T)) {
    row_off <- (t - 1L) * n_endo
    col_off <- (t - 1L) * n_endo

    # Build dy vector for this period
    # Extended version of .pf_make_dy that handles exogenous variable
    # lags/leads properly. The compiled residual function may reference
    # dy entries like A__m1 or L__m1 even though the column map only
    # has A__0 and L__0. We build the dy here exhaustively.
    dy <- .pf_make_dy_exo(meta, Y, y0_num, y_term_num, eps_mat, t, T, n_exo,
                           exo_init = exo_init, exo_terminal = exo_terminal)

    # Compute full residual and Jacobian.
    # Pass y_ss_oracle (not NULL) so that STEADY_STATE() references in the
    # generated code (e.g. ss["y"]) resolve correctly (issue I11).
    Rt <- dyn$residuals_fn(dy, params, y_ss_oracle)
    Jt <- dyn$jacobian_fn(dy, params, y_ss_oracle)

    # Store residual
    R[row_off + seq_len(n_endo)] <- Rt
    mag[row_off + seq_len(n_endo)] <- .pf_term_mag(Jt, dy)

    # Route Jacobian columns to global sparse block-tridiagonal entries
    # Uses pf_col_meta: kind = "lag"/"cur"/"lead"/"exo"
    for (k in seq_along(meta$kind)) {
      kd <- meta$kind[k]
      if (kd == "exo") next

      dc <- meta$dyn_col[k]
      vi <- meta$var_idx[k]

      # Map to global column in the stacked system
      gcol <- switch(kd,
        lag  = if (t > 1L) (t - 2L) * n_endo + vi else NA_integer_,
        cur  = col_off + vi,
        lead = if (t < T)  t * n_endo + vi         else NA_integer_
      )
      if (is.na(gcol)) next
      if (!is.null(ctrl) && ctrl$swapped[gcol]) next

      col_vals <- Jt[, dc]

      if (pre_alloc) {
        for (eq in seq_len(n_endo)) {
          val <- col_vals[eq]
          if (isTRUE(val != 0) && is.finite(val)) {
            ptr <- ptr + 1L
            i_triplet[ptr] <- row_off + eq
            j_triplet[ptr] <- gcol
            v_triplet[ptr] <- val
          }
        }
      } else {
        for (eq in seq_len(n_endo)) {
          val <- col_vals[eq]
          if (isTRUE(val != 0) && is.finite(val)) {
            i_triplet <- c(i_triplet, row_off + eq)
            j_triplet <- c(j_triplet, gcol)
            v_triplet <- c(v_triplet, val)
          }
        }
      }
    }

    # Controlled paths: the swapped column of an exogenized y_{t,i} carries
    # the derivative of period t's equations w.r.t. the endogenized eps_{t,j}
    # (only period t: exogenous leads/lags are auxiliary endogenous here).
    if (!is.null(ctrl)) {
      for (k in which(ctrl$p == t)) {
        col_vals <- Jt[, ctrl$j_dc[k]]
        for (eq in seq_len(n_endo)) {
          val <- col_vals[eq]
          if (isTRUE(val != 0) && is.finite(val)) {
            if (pre_alloc) {
              ptr <- ptr + 1L
              i_triplet[ptr] <- row_off + eq
              j_triplet[ptr] <- ctrl$col[k]
              v_triplet[ptr] <- val
            } else {
              i_triplet <- c(i_triplet, row_off + eq)
              j_triplet <- c(j_triplet, ctrl$col[k])
              v_triplet <- c(v_triplet, val)
            }
          }
        }
      }
    }
  }

  # Trim preallocated buffers to actual NNZ
  if (pre_alloc && ptr > 0L) {
    i_triplet <- i_triplet[seq_len(ptr)]
    j_triplet <- j_triplet[seq_len(ptr)]
    v_triplet <- v_triplet[seq_len(ptr)]
  }

  # Build sparse matrix from triplets — repr = "C" replaces deprecated giveCsparse = TRUE
  if (length(i_triplet) == 0L) {
    J <- Matrix::sparseMatrix(i = 1L, j = 1L, x = 0,
                              dims = c(n_total, n_total),
                              repr = "C")
  } else {
    J <- Matrix::sparseMatrix(
      i = i_triplet, j = j_triplet, x = v_triplet,
      dims = c(n_total, n_total),
      index1 = TRUE,
      repr = "C"
    )
  }

  list(J = J, R = R, mag = mag)
}


# =============================================================================
# Backtracking line search
# =============================================================================


# =============================================================================
# Robust Newton-step solver (Levenberg-Marquardt fallback)
# =============================================================================

#' Solve J·δ = -R with a Levenberg-Marquardt fallback for singular Jacobians
#'
#' Attempts a plain (sparse, then dense, then QR) Newton solve. If every direct
#' solve fails or returns a non-finite step — the signature of a rank-deficient
#' / singular stacked Jacobian — it falls back to the regularised
#' normal-equations step
#' \deqn{(J'J + \lambda \, \mathrm{diag}(J'J)) \, \delta = -J' R,}
#' increasing \eqn{\lambda} geometrically until a finite step is obtained. The
#' LM step is always well-defined for \eqn{\lambda > 0} and reduces to the
#' Gauss-Newton/Newton direction as \eqn{\lambda \to 0}, so converged solutions
#' are unaffected — the damping only ever activates when the plain solve dies.
#'
#' @param J         dgCMatrix: stacked Jacobian
#' @param R         numeric: stacked residual (RHS is -R)
#' @param sparse_fallback Logical: allow dense/QR fallback before LM
#' @param lambda0   Initial LM damping (default 1e-8)
#' @param lambda_max Maximum LM damping before giving up (default 1e8)
#' @return List with $delta (numeric or NULL), $method (character),
#'   $lambda (numeric: damping used, 0 if a plain solve succeeded)
#' @noRd
.pf_robust_solve <- function(J, R, sparse_fallback = TRUE,
                             lambda0 = 1e-8, lambda_max = 1e8) {
  n <- length(R)

  # Coerce to a canonical column-compressed dgCMatrix. Matrix::solve(lu, .) can
  # crash on non-dgCMatrix sparse representations; production J is already a
  # dgCMatrix (sparseMatrix(repr="C")) so this is a cheap no-op guard.
  if (!methods::is(J, "dgCMatrix")) {
    J <- methods::as(J, "CsparseMatrix")
  }

  # ---- 1. Plain Newton solve (sparse LU → dense → QR) ----
  delta <- tryCatch({
    lu <- Matrix::lu(J)
    as.numeric(Matrix::solve(lu, -R))
  }, error = function(e) NULL)

  if (is.null(delta) && sparse_fallback) {
    delta <- tryCatch(as.numeric(Matrix::solve(J, -R)), error = function(e) NULL)
  }
  if (is.null(delta) && sparse_fallback) {
    delta <- tryCatch(solve(as.matrix(J), -R), error = function(e) NULL)
  }
  if (is.null(delta) && sparse_fallback) {
    delta <- tryCatch(qr.solve(as.matrix(J), -R), error = function(e) NULL)
  }

  if (!is.null(delta) && all(is.finite(delta))) {
    return(list(delta = delta, method = "newton", lambda = 0))
  }

  # ---- 2. Levenberg-Marquardt damped normal equations ----
  # (J'J + λ·diag(J'J)) δ = -J'R  — finite for any λ > 0 even if J is singular.
  JtJ  <- Matrix::crossprod(J)            # J'J  (n × n, symmetric PSD)
  Jtr  <- as.numeric(Matrix::crossprod(J, R))  # J'R
  dscale <- Matrix::diag(JtJ)
  # Marquardt scaling: damp each coordinate by its own curvature; guard zeros.
  dscale[!is.finite(dscale) | dscale <= 0] <- 1

  lambda <- lambda0
  while (lambda <= lambda_max) {
    A <- JtJ
    Matrix::diag(A) <- Matrix::diag(JtJ) + lambda * dscale
    delta <- tryCatch(
      as.numeric(Matrix::solve(A, -Jtr)),
      error = function(e) tryCatch(solve(as.matrix(A), -Jtr),
                                   error = function(e2) NULL)
    )
    if (!is.null(delta) && all(is.finite(delta))) {
      return(list(delta = delta, method = "lm", lambda = lambda))
    }
    lambda <- lambda * 10
  }

  list(delta = NULL, method = "failed", lambda = lambda)
}


# =============================================================================
# Controlled paths (Dynare 7 perfect_foresight_controlled_paths)
# =============================================================================

#' Validate a controlled-paths table and build the stacked-system swap
#'
#' Dynare 7.1 `controlled_paths_by_period.m` semantics: in period p the
#' endogenous `exogenize` is fixed to `value` and the exogenous `endogenize`
#' becomes the unknown in its place.  A variable exogenized twice, or a shock
#' endogenized twice, in the same period is an error, as in Dynare.
#'
#' @param cp   NULL, or a data.frame with columns exogenize (endogenous name),
#'   endogenize (exogenous name), period (integer in 1..T) and value.
#' @param dyn  compiled$dynamic.
#' @param meta Output of .pf_col_meta().
#' @param T    Horizon.
#' @return NULL when there is nothing to control, else a list with p, i, j,
#'   value, col (stacked column (p-1)*n_endo + i), j_dc (dynamic-Jacobian
#'   column of the shock), swapped (logical over the T*n_endo columns) and
#'   table (the validated data.frame).
#' @noRd
.pf_controlled_setup <- function(cp, dyn, meta, T) {
  if (is.null(cp)) return(NULL)
  bad <- function(...) .dynhr_abort("perfect_foresight_solve: controlled_paths: ",
                                    ..., class = "dynhr_error_input")
  if (!is.data.frame(cp) ||
      !all(c("exogenize", "endogenize", "period", "value") %in% names(cp)))
    bad("must be a data.frame with columns exogenize, endogenize, period ",
        "and value (see parse_mod()'s $controlled_paths).")
  if (nrow(cp) == 0L) return(NULL)
  n_endo <- length(dyn$endo_names)
  exo_nm <- as.character(cp$exogenize)
  end_nm <- as.character(cp$endogenize)
  per    <- cp$period
  val    <- as.numeric(cp$value)
  unk <- setdiff(exo_nm, dyn$endo_names)
  if (length(unk) > 0L)
    bad("`exogenize` names non-endogenous variable(s): ",
        paste(unique(unk), collapse = ", "), ".")
  unk <- setdiff(end_nm, dyn$exo_names)
  if (length(unk) > 0L)
    bad("`endogenize` names non-exogenous variable(s): ",
        paste(unique(unk), collapse = ", "), ".")
  if (!is.numeric(per) || anyNA(per) || any(per != round(per)) ||
      any(per < 1) || any(per > T))
    bad("every period must be an integer in 1..", T, " (n_periods).")
  if (anyNA(val) || any(!is.finite(val)))
    bad("every value must be finite.")
  per <- as.integer(per)
  dup <- duplicated(cbind(per, exo_nm))
  if (any(dup))
    bad("variable ", exo_nm[dup][1L], " is exogenized two times in period ",
        per[dup][1L], ".")
  dup <- duplicated(cbind(per, end_nm))
  if (any(dup))
    bad("shock ", end_nm[dup][1L], " is endogenized two times in period ",
        per[dup][1L], ".")
  i <- match(exo_nm, dyn$endo_names)
  j <- match(end_nm, dyn$exo_names)
  exo_rows <- which(meta$kind == "exo")
  j_dc <- meta$dyn_col[exo_rows][match(j, meta$var_idx[exo_rows])]
  if (anyNA(j_dc))
    bad("shock(s) ", paste(unique(end_nm[is.na(j_dc)]), collapse = ", "),
        " do not appear in the model equations and cannot be endogenized.")
  col <- (per - 1L) * n_endo + i
  swapped <- logical(T * n_endo)
  swapped[col] <- TRUE
  list(p = per, i = i, j = j, value = val, col = col, j_dc = j_dc,
       swapped = swapped,
       table = data.frame(exogenize = exo_nm, endogenize = end_nm,
                          period = per, value = val,
                          stringsAsFactors = FALSE))
}

#' Split the controlled-paths Newton unknown into (Y, eps)
#'
#' The unknown Z is a T x n_endo matrix whose controlled cells (p, i) hold the
#' endogenized shock eps_{p,j}; Y takes the target values there instead.
#' @noRd
.pf_controlled_unpack <- function(Z, eps, ctrl, values) {
  cells <- cbind(ctrl$p, ctrl$i)
  eps[cbind(ctrl$p, ctrl$j)] <- Z[cells]
  Z[cells] <- values
  list(Y = Z, eps = eps)
}


# =============================================================================
# Main perfect-foresight solver
# =============================================================================

#' Build a perfect-foresight y0 from a parsed histval block
#'
#' `histval` stores, per variable, a vector indexed by LAG (element k = k
#' periods before the first simulation period).  The stacked-time solver has a
#' single-period initial condition, so only lag 1 is used; a deeper history is
#' a hard error rather than a silent truncation.
#'
#' @param histval    Named list from `model$histval`.
#' @param endo_names Endogenous variable ordering of the compiled model.
#' @param exo_names  Exogenous names (histval entries for these are ignored).
#' @param fallback   Named numeric vector supplying values for endogenous
#'   variables the histval block does not mention (typically `y_terminal`).
#' @return Named numeric vector over `endo_names`.
#' @noRd
.pf_y0_from_histval <- function(histval, endo_names, exo_names, fallback) {
  unknown <- setdiff(names(histval), c(endo_names, exo_names))
  if (length(unknown) > 0L)
    stop("perfect_foresight_solve: histval names variable(s) that are ",
         "neither endogenous nor exogenous in the compiled model: ",
         paste(unknown, collapse = ", "), ".", call. = FALSE)

  deep <- names(histval)[vapply(histval, function(v)
    length(v) > 1L && any(!is.na(v[-1L])), logical(1))]
  deep <- intersect(deep, endo_names)
  if (length(deep) > 0L)
    stop("perfect_foresight_solve: histval carries more than one lag for ",
         paste(deep, collapse = ", "),
         ". The stacked-time solver takes a single-period initial condition ",
         "(lag 1 = the `y(0)` entries); pass `y0` explicitly instead.",
         call. = FALSE)

  y0 <- as.numeric(fallback[endo_names])
  names(y0) <- endo_names
  for (nm in intersect(names(histval), endo_names)) {
    v <- histval[[nm]]
    if (length(v) >= 1L && !is.na(v[1L])) y0[nm] <- v[1L]
  }
  if (anyNA(y0))
    stop("perfect_foresight_solve: histval does not cover ",
         paste(endo_names[is.na(y0)], collapse = ", "),
         " and no fallback value is available; pass `y0` explicitly.",
         call. = FALSE)
  y0
}


#' The exogenous path the .mod file describes (Dynare's perfect_foresight_setup)
#'
#' Every period starts at the terminal level (`endval`, else `initval`, else 0;
#' a variable `endval` omits keeps its `initval` value), so an `endval` entry is
#' a permanent change; the `shocks` / `shock_paths` periods/values then
#' overwrite, in the order written.
#'
#' @return list(eps = T x n_exo, init = period-0 levels, term = levels after T,
#'   det = does the model carry periods/values entries).
#' @noRd
.pf_model_exo <- function(model, exo_names, T, caller, det = TRUE) {
  init <- stats::setNames(numeric(length(exo_names)), exo_names)
  given <- intersect(exo_names, names(model$initval))
  init[given] <- model$initval[given]
  term <- init
  given <- intersect(exo_names, names(model$endval))
  term[given] <- model$endval[given]
  eps <- matrix(rep(term, each = T), nrow = T, ncol = length(exo_names),
                dimnames = list(NULL, exo_names))
  dt <- model$det_shocks
  has_det <- is.data.frame(dt) && nrow(dt) > 0L
  if (det && has_det) {
    bad <- function(...) .dynhr_abort(caller, ": the model's shocks ",
                                      "periods/values ", ...,
                                      class = "dynhr_error_input")
    unk <- setdiff(dt$name, exo_names)
    if (length(unk))
      bad("name(s) ", paste(unk, collapse = ", "), ", not exogenous in the ",
          "compiled model.")
    if (max(dt$period) > T)
      bad("reach period ", max(dt$period), "; set n_periods to at least that.")
    if (any(!is.finite(dt$value)))
      bad("have no finite value (a parameter without a value?).")
    for (k in seq_len(nrow(dt))) eps[dt$period[k], dt$name[k]] <- dt$value[k]
  }
  list(eps = eps, init = init, term = term, det = has_det)
}

#' Exogenous values after the last period of a path given by the caller
#'
#' A lead in the last period reads them.  They are the last row (a permanent
#' change, a level that stays), unless the terminal steady state `y_term`
#' solves the equations the exogenous variables enter at their usual values
#' `base` and not at the last row: then the path ends with a passing shock.
#' When that fails for all of them together, each is judged by itself.
#' @noRd
.pf_exo_after <- function(compiled, params, y_term, last, base) {
  f <- compiled$static$residuals_fn
  exo <- compiled$dynamic$exo_names
  last <- stats::setNames(as.numeric(last), exo)
  base <- stats::setNames(as.numeric(base), exo)
  if (is.null(f) || identical(last, base)) return(last)
  y <- stats::setNames(as.numeric(y_term), compiled$dynamic$endo_names)
  y <- y[compiled$static$endo_names]
  passing <- function(from, to) {
    r_from <- suppressWarnings(f(y, from, params, y))
    r_to   <- suppressWarnings(f(y, to, params, y))
    if (!all(is.finite(r_from)) || !all(is.finite(r_to))) return(FALSE)
    moved <- r_from != r_to
    any(moved) && all(abs(r_to[moved]) < 1e-3 * abs(r_from[moved]))
  }
  if (passing(last, base)) return(base)
  ## some may have changed for good and others not
  for (nm in exo[last != base]) {
    to <- replace(last, nm, base[[nm]])
    if (passing(last, to)) last <- to
  }
  last
}

#' .pf_exo_after() for a `shock_path`, or the model's own terminal levels
#' @noRd
.pf_exo_term <- function(compiled, params, y_ss_num, eps_mat, shock_path,
                         caller) {
  T <- nrow(eps_mat)
  if (is.null(shock_path))
    .pf_model_exo(compiled$model, compiled$dynamic$exo_names, T, caller)$term
  else
    .pf_exo_after(compiled, params, y_ss_num, eps_mat[T, ], 0 * eps_mat[T, ])
}

#' The T x n_exo shock path of a solver: the caller's, else the model's
#'
#' `shock_path = NULL` is the path the .mod file describes (.pf_model_exo()),
#' over `n_periods`.  An explicit path wins, with a note when the model has
#' deterministic shocks of its own.
#' @noRd
.pf_exo_or_model <- function(compiled, shock_path, n_periods, caller) {
  exo <- compiled$dynamic$exo_names
  if (is.null(shock_path))
    return(.pf_model_exo(compiled$model, exo, as.integer(n_periods),
                         caller)$eps)
  dt <- compiled$model$det_shocks
  if (is.data.frame(dt) && nrow(dt) > 0L)
    .dynhr_inform(caller, ": `shock_path` was given, so the model's shocks ",
                  "periods/values entries are not used.", once = TRUE,
                  key = paste0(caller, ":shock_path_wins"))
  .kf_time_in(shock_path, exo, "shock_path", caller, subset = TRUE, fill = 0)
}

#' An endogenous state vector in the order of `endo`
#'
#' Exogenous entries (an initval / endval vector carries them) are dropped;
#' every other name must be an endogenous variable.
#' @noRd
.pf_match_state <- function(x, endo, exo, arg, caller) {
  if (!is.null(names(x))) x <- x[!(names(x) %in% exo)]
  out <- .match_by_name(x, endo, arg, caller)
  out <- stats::setNames(as.numeric(unlist(out)), endo)
  if (anyNA(out))
    .dynhr_abort(caller, ": `", arg, "` missing values for: ",
                 paste(endo[is.na(out)], collapse = ", "), ".",
                 class = "dynhr_error_input")
  out
}

#' Boundary values of the exogenous variables: by name, gaps from `default`
#' @noRd
.pf_match_exo_level <- function(x, endo, exo, default, arg, caller) {
  if (!is.null(names(x))) x <- x[!(names(x) %in% endo)]
  if (length(x) == 0L) return(stats::setNames(as.numeric(default), exo))
  out <- .match_by_name(x, exo, arg, caller, fill = NA_real_)
  out <- stats::setNames(as.numeric(unlist(out)), exo)
  out[is.na(out)] <- default[is.na(out)]
  out
}

#' A user exogenous path as T x n_exo
#'
#' A vector is a time path when there is one exogenous variable, else one
#' constant level per variable.  Variables a named matrix leaves out keep
#' `level`.
#' @noRd
.pf_user_exo <- function(exo_path, exo_names, T, level, caller) {
  n_exo <- length(exo_names)
  if (is.null(dim(exo_path)) && !(n_exo == 1L && length(exo_path) == T)) {
    exo_path <- .match_by_name(exo_path, exo_names, "exo_path", caller)
    exo_path <- matrix(rep(as.numeric(unlist(exo_path)), each = T), nrow = T,
                       dimnames = list(NULL, exo_names))
  }
  x <- .orient_time_matrix(exo_path, exo_names, "exo_path", caller,
                           subset = TRUE, n_periods = T)
  eps <- matrix(rep(level, each = T), nrow = T, ncol = n_exo,
                dimnames = list(NULL, exo_names))
  eps[, colnames(x)] <- x
  if (anyNA(eps))
    .dynhr_abort(caller, ": `exo_path` has missing values.",
                 class = "dynhr_error_input")
  eps
}


#' Perfect-foresight stacked Newton path solver for non-stationary models
#'
#' Solves the T-period deterministic transition path for DSGE models that
#' have **no stationary steady state** (balanced-growth-path models),
#' using Dynare-compatible stacked Newton on a sparse block-tridiagonal system.
#'
#' This function fills the gap left by \code{\link{pf_newton_solve}} (which
#' requires \code{n_eq == n_endo} and a steady state) and
#' \code{\link{mcp_solve_path}} (which targets MCP-constrained problems).
#' It handles the "pure" perfect-foresight case used by models like
#' \code{Ramsey_Cass_Koopmans} and \code{Solow_nonstationary}.
#'
#' **Boundary conditions:**
#' - \code{y0}: values at t=0 (from Dynare's \code{initval} block)
#' - \code{y_terminal}: values at t=T+1 (from Dynare's \code{endval} block)
#'
#' **Exogenous path:**
#' - \code{exo_path}: T × n_exo matrix giving the time path of each exogenous
#'   variable for periods 1..T. For BGP models, this captures trending
#'   technology (A) and labor (L).
#'
#' **Initial path:**
#' - If \code{Y_init} is provided, uses it as the warm start. Otherwise,
#'   initializes all periods to \code{y0} values (forward fill).
#'
#' @param compiled    dynhr_compiled (from \code{\link{compile_model}})
#' @param y0          Named numeric vector: endogenous state at t=0 (from
#'   \code{initval} block), matched by name; exogenous entries are ignored and
#'   any other unknown name is an error (the same holds for \code{y_terminal}).
#'   May be \code{NULL} when the model carries a \code{histval} block: the
#'   history is then taken from \code{compiled$model$histval} (lag 1, i.e. the
#'   \code{y(0)} entries), with any variable the block does not mention
#'   falling back to \code{y_terminal}. An explicit \code{y0} always wins.
#' @param y_terminal  Named numeric vector: terminal condition at t=T+1 (from
#'   \code{endval} block). Length must equal \code{n_endo}.
#' @param exo_path    T × n_exo numeric matrix: time path of exogenous variables.
#'   Column names must match \code{varexo_names} of the compiled model (an
#'   unknown name is an error; a variable left out keeps its \code{endval} /
#'   \code{initval} level). Each row t gives the exogenous state for period t.
#'   When \code{NULL} (default) the path is the one the .mod file describes:
#'   the \code{endval} (else \code{initval}, else 0) level in every period,
#'   overwritten by the \code{periods}/\code{values} entries of the
#'   \code{shocks} or \code{shock_paths} block, and \code{exo_init} /
#'   \code{exo_terminal} then default to the \code{initval} / \code{endval}
#'   levels.  An explicit \code{exo_path} wins over the model's entries, with a
#'   message.
#'   These levels and values are the numbers computed when the file was read:
#'   one written with a parameter does not follow \code{params}. For another
#'   path, change the file or pass \code{exo_path}.
#' @param params      Named numeric parameter vector.
#' @param n_periods   Integer: number of simulation periods T (default 100).
#' @param max_iter    Maximum Newton iterations (default 50).
#' @param tol         Convergence tolerance on max|R_stack| (default 1e-8).
#' @param step_size   Initial Newton step length (default 1.0).
#' @param line_search Logical: perform Armijo backtracking (default TRUE).
#' @param sparse_fallback Logical: use dense \code{solve()} if sparse fails
#'   (default TRUE).
#' @param homotopy    Continuation strategy for cold starts. \code{"auto"}
#'   (default) tries a direct cold solve first and, only if it fails to
#'   converge, escalates through a ladder of continuation runs (4, 16, 64
#'   stages) — so easy problems are unchanged and hard cold starts are rescued.
#'   An integer \code{>= 1} forces exactly that many continuation stages: the
#'   exogenous forcing is ramped linearly from \code{exo_init} (period-0 /
#'   baseline values) to the full \code{exo_path}, warm-starting each stage from
#'   the previous solution. \code{1} is a single direct cold solve.
#'   \code{"none"} is a single direct cold solve with no continuation fallback.
#' @param Y_init      Optional initial path (T × n_endo matrix) for warm-start.
#'   NULL → initialize each period with \code{y0}.
#' @param exo_init    Optional named numeric vector: period-0 values for
#'   exogenous variables (from the model's initval block). Used to supply
#'   the correct initial values for lagged exogenous terms like A(-1) at
#'   t=1. If NULL, defaults to the first row of \code{exo_path}.
#' @param exo_terminal Optional named numeric vector: post-terminal (t=T+1)
#'   values for exogenous variables (from the model's endval block). Used to
#'   supply the correct value for lead exogenous terms like \code{A(+1)} at the
#'   last period t=T — including those introduced as \code{AUX_EXO_LEAD_*}
#'   auxiliary variables. Required for a non-constant terminal exogenous path
#'   (e.g. a growing deterministic trend A=(1+g)^t, where A(T+1) differs from
#'   A(T)); if NULL, falls back to the last row of \code{exo_path} (= A(T)),
#'   which mis-states the terminal-period growth rates in such models, or to
#'   the usual level when \code{y_terminal} is the steady state at that level
#'   and not at the last row (a shock in the last period only).
#' @param controlled_paths Controlled paths (Dynare 7's
#'   \code{perfect_foresight_controlled_paths} block, or the
#'   \code{exogenize}/\code{endogenize} stanzas of a \code{shock_paths}
#'   block): a data.frame with one row per controlled period and columns
#'   \code{exogenize} (endogenous variable whose value is imposed),
#'   \code{endogenize} (exogenous variable solved for instead),
#'   \code{period} (1..\code{n_periods}) and \code{value} (the imposed level).
#'   In each listed period the endogenous variable is fixed at \code{value}
#'   and the shock becomes an unknown of the stacked Newton system, whose
#'   Jacobian column for that endogenous variable is replaced by the
#'   derivative with respect to the shock -- the same column swap as Dynare's
#'   \code{controlled_paths_substitute_stacked_jacobian.m}.  Defaults to the
#'   parsed model's \code{$controlled_paths} (empty unless the .mod declares
#'   one); pass \code{NULL} to ignore it.  An entry of \code{exo_path} at an
#'   endogenized (period, shock) cell is only the Newton starting guess; the
#'   solved value is returned in \code{$exo_path}.  Not available for OccBin
#'   (bind/relax) models.
#' @param verbose     Logical: print convergence progress (default FALSE).
#' @return List with:
#'   \item{Y}{T × n_endo solution matrix (rows = periods, cols = variables).}
#'   \item{converged}{Logical: TRUE if Newton converged.}
#'   \item{n_iter}{Integer: Newton iterations used.}
#'   \item{max_res}{Numeric: final max|R_stack|.}
#'   \item{endo_names}{Character: variable ordering of Y columns.}
#'   \item{merit_history}{Numeric vector: merit function value per iteration.}
#'   \item{exo_path}{T × n_exo exogenous path the solution was computed with:
#'     the input \code{exo_path}, with the solved shocks in the endogenized
#'     (period, shock) cells when \code{controlled_paths} is used.}
#'   \item{controlled_paths}{The validated controlled-paths table (NULL when
#'     none was used).}
#' @export
#'
#' @examples
#' \dontrun{
#' model <- parse_mod("Ramsey_Cass_Koopmans.mod")
#' compiled <- compile_model(model)
#' # From initval block:
#' y0 <- c(K = 12.3, C = 1.5, ...)
#' # From endval block:
#' y_term <- c(K = 45.6, C = 4.2, ...)
#' # Build exogenous path (A and L trending):
#' T <- 30
#' exo_path <- cbind(A = 1.02^(0:(T-1)), L = 1.01^(0:(T-1)))
#' result <- perfect_foresight_solve(compiled, y0, y_term,
#'                                    exo_path, model$param_values,
#'                                    n_periods = T)
#' }
perfect_foresight_solve <- function(compiled,
                                     y0 = NULL,
                                     y_terminal,
                                     exo_path        = NULL,
                                     params          = NULL,
                                     n_periods       = 100L,
                                     max_iter        = 50L,
                                     tol             = 1e-8,
                                     step_size       = 1.0,
                                     line_search     = TRUE,
                                     sparse_fallback = TRUE,
                                     homotopy        = "auto",
                                     Y_init          = NULL,
                                     exo_init        = NULL,
                                     exo_terminal    = NULL,
                                     controlled_paths = compiled$model$controlled_paths,
                                     verbose         = FALSE) {

  dyn    <- compiled$dynamic
  n_endo <- length(dyn$endo_names)
  n_eq   <- dyn$n_eq

  if (is.null(params)) {
    params <- compiled$model$param_values
    if (is.null(params))
      stop("perfect_foresight_solve: params must be provided.")
  }

  T <- as.integer(n_periods)
  if (T < 2L) stop("perfect_foresight_solve: n_periods must be >= 2.")
  caller <- "perfect_foresight_solve"
  endo <- dyn$endo_names
  exo  <- dyn$exo_names

  # ---- Normalize y_terminal and y0 ----
  y_terminal <- .pf_match_state(y_terminal, endo, exo, "y_terminal", caller)

  ## `histval` as the default initial history (an explicit `y0` always wins).
  if (is.null(y0)) {
    hv <- compiled$model$histval
    if (is.null(hv) || length(hv) == 0L)
      stop("perfect_foresight_solve: `y0` is missing and the model has no ",
           "histval block to take the initial history from.", call. = FALSE)
    y0 <- .pf_y0_from_histval(hv, endo, exo, y_terminal)
  }
  y0 <- .pf_match_state(y0, endo, exo, "y0", caller)

  # ---- Normalize exo_path ----
  mx <- .pf_model_exo(compiled$model, exo, T, caller, det = is.null(exo_path))
  if (is.null(exo_path)) {
    eps_mat <- mx$eps
    if (is.null(exo_init))     exo_init     <- mx$init
    if (is.null(exo_terminal)) exo_terminal <- mx$term
  } else {
    if (mx$det)
      .dynhr_inform(caller, ": `exo_path` was given, so the model's shocks ",
                    "periods/values entries are not used.", once = TRUE,
                    key = "pf:exo_path_wins")
    eps_mat <- .pf_user_exo(exo_path, exo, T, mx$term, caller)
    if (is.null(exo_terminal))
      exo_terminal <- .pf_exo_after(compiled, params, y_terminal, eps_mat[T, ],
                                    mx$term)
  }
  if (!is.null(exo_init))
    exo_init <- .pf_match_exo_level(exo_init, endo, exo, eps_mat[1L, ],
                                    "exo_init", caller)
  if (!is.null(exo_terminal))
    exo_terminal <- .pf_match_exo_level(exo_terminal, endo, exo, eps_mat[T, ],
                                        "exo_terminal", caller)

  if (n_eq != n_endo) {
    if (is.data.frame(controlled_paths) && nrow(controlled_paths) > 0L)
      .dynhr_abort(
        "perfect_foresight_solve: controlled paths are not available for ",
        "bind/relax (OccBin) models, as in Dynare (not available for ",
        "mixed-complementarity problems).", class = "dynhr_error_input")
    # When compiled$occbin is present (native OccBin model with bind/relax
    # equation pairs), delegate to occbin_solve_path() which implements the
    # GI candidate-regime-sequence algorithm.
    if (!is.null(compiled$occbin) && compiled$occbin$n_constraints > 0L) {
      .dynhr_inform(sprintf(
        "perfect_foresight_solve: n_eq (%d) > n_endo (%d); ",
        n_eq, n_endo),
        "delegating to occbin_solve_path() for regime-switching simulation.")

      T_pf <- T

      # Extract constraints from compiled$occbin
      # compiled$occbin$parse_result$constraints is the named list from
      # occbin_parse_bind_relax(); these already carry var_name, condition,
      # bound_expr needed by .occbin_eval_bind_condition.
      pf_constraints <- compiled$occbin$parse_result$constraints

      # Use y_terminal as the relax-regime steady state (terminal condition)
      res_pf <- occbin_solve_path(
        compiled         = compiled,
        y0               = y0,
        y_ss             = y_terminal,
        shock_path       = eps_mat,
        params           = params,
        constraints      = pf_constraints,
        max_iter         = max_iter,
        tol              = tol,
        max_regime_iter  = 30L,
        step_size        = step_size,
        line_search      = line_search
      )

      # Return in perfect_foresight_solve output format, plus regime_path
      Y_out <- res_pf$Y
      rownames(Y_out) <- paste0("t", seq_len(T_pf))
      return(list(
        Y             = Y_out,
        converged     = res_pf$converged,
        n_iter        = res_pf$n_iter,
        max_res       = res_pf$max_res,
        endo_names    = dyn$endo_names,
        merit_history = numeric(0),
        regime_path   = res_pf$regime_path,
        outer_iter    = res_pf$outer_iter
      ))
    }
    stop(sprintf(
      "perfect_foresight_solve: n_eq (%d) != n_endo (%d). ",
      n_eq, n_endo),
      "Perfect foresight solver requires n_eq == n_endo. ",
      "For bind/relax models (n_eq > n_endo), use occbin_solve_path().")
  }

  y0_num <- as.numeric(y0)
  y_term_num <- as.numeric(y_terminal)
  n_exo <- length(exo)

  # ---- Precompute column metadata ----
  meta <- .pf_col_meta(dyn)

  # ---- Controlled paths (exogenize / endogenize swap) ----
  ctrl <- .pf_controlled_setup(controlled_paths, dyn, meta, T)

  # ---- Initialize path ----
  if (!is.null(Y_init)) {
    Y <- .orient_time_matrix(Y_init, endo, "Y_init", caller, n_periods = T)
  } else {
    # Initialize via linear interpolation from y0 to y_terminal.
    # A flat initial path can lead to large Newton steps that produce
    # NaN (e.g., log of negative values). Linear interpolation gives
    # a smoother starting point that respects boundary conditions.
    Y <- matrix(0, nrow = T, ncol = n_endo)
    for (j in seq_len(n_endo)) {
      Y[, j] <- seq(from = y0_num[j], to = y_term_num[j], length.out = T)
    }
    colnames(Y) <- dyn$endo_names
  }

  # ==========================================================================
  # Inner Newton solve, parameterised by the exogenous path + warm start.
  # Reused by the homotopy/continuation driver below. Globalised with an
  # Armijo line search, a best-vetted-point fallback on line-search failure,
  # and a Levenberg-Marquardt step when the stacked Jacobian singularises
  # (issue M15 cold-start robustness).
  # ==========================================================================
  ##
  ## With controlled paths (`ctrl_use` non-NULL) the iterate Y_loc is the
  ## unknown Z of the swapped system: its controlled cells (p, i) carry the
  ## endogenized shocks, while the model is evaluated at Y with those cells
  ## set to `ctrl_values` (.pf_controlled_unpack).
  .pf_run_newton <- function(Y_start, eps_use, ctrl_use = NULL,
                             ctrl_values = NULL) {
    Y_loc <- Y_start
    colnames(Y_loc) <- dyn$endo_names

    build_sys <- function(Z) {
      if (is.null(ctrl_use)) {
        Yz <- Z; ez <- eps_use
      } else {
        up <- .pf_controlled_unpack(Z, eps_use, ctrl_use, ctrl_values)
        Yz <- up$Y; ez <- up$eps
      }
      .pf_build_stacked_system(
        Yz, y0_num, y_term_num, ez,
        meta, compiled, params, T, n_endo,
        exo_init = exo_init, exo_terminal = exo_terminal, ctrl = ctrl_use
      )
    }

    merit_fn <- function(Y_try) {
      ss <- build_sys(Y_try)
      if (anyNA(ss$R) || any(!is.finite(ss$R))) return(1e30)  # invalid step
      0.5 * sum(ss$R * ss$R)
    }

    conv_loc      <- FALSE
    n_iter_loc    <- 0L
    max_res_loc   <- Inf
    merit_loc     <- numeric(0)
    res_hist      <- numeric(0)

    for (iter in seq_len(max_iter)) {
      n_iter_loc <- iter

      sys <- build_sys(Y_loc)

      # Non-finite residuals (e.g. log of a negative after an over-large
      # cold-start step): abort cleanly so the homotopy driver can retry with
      # finer staging. Guards against `if (NA)` in the convergence test.
      if (anyNA(sys$R) || any(!is.finite(sys$R))) {
        max_res_loc <- Inf
        break
      }

      max_res     <- max(abs(sys$R))
      max_res_loc <- max_res
      theta_cur   <- 0.5 * sum(sys$R * sys$R)
      merit_loc   <- c(merit_loc, theta_cur)

      if (verbose) {
        .dynhr_cat(sprintf("  PF Newton iter %3d: max|R| = %.2e, theta = %.2e\n",
                    iter, max_res, theta_cur))
      }

      ## max|R| < tol AND relative to each equation's own terms, so that the
      ## units of the model do not decide convergence (.pf_newton_stop()).
      if (.pf_newton_stop(sys$R, sys$mag, tol, res_hist)) {
        conv_loc <- TRUE
        if (verbose) .dynhr_cat("  PF Newton converged.\n")
        break
      }
      res_hist <- c(res_hist, max_res)

      # Robust Newton step: plain solve, then LM damping on singular Jacobian.
      sol <- .pf_robust_solve(sys$J, sys$R, sparse_fallback = sparse_fallback)
      delta_vec <- sol$delta
      if (verbose && sol$method == "lm") {
        .dynhr_cat(sprintf("  Singular Jacobian: Levenberg-Marquardt step (lambda=%.1e)\n",
                    sol$lambda))
      }

      if (is.null(delta_vec)) {
        if (!sparse_fallback) {
          stop("perfect_foresight_solve: singular Jacobian at iter ", iter)
        }
        .dynhr_warn("perfect_foresight_solve: could not compute a finite Newton ",
                "step at iter ", iter, " (Jacobian rank-deficient); aborting.")
        break
      }

      # Line search or direct step
      if (line_search) {
        ls <- .line_search(
          Y_loc, delta_vec, sys$R, sys$J, theta_cur, merit_fn,
          sigma = 1e-4, max_ls = 20L, n_endo = n_endo, T = T
        )

        if (is.null(ls$Y_new)) {
          # No tried step reduced the merit. Do NOT take a blind half step
          # (the old behaviour blew the path up and singularised the next
          # Jacobian). Stop this Newton run cleanly; the homotopy
          # driver can retry with continuation. With max|R| < tol already,
          # only round-off is left (.pf_newton_stop()).
          conv_loc <- max_res < tol
          if (verbose) .dynhr_cat("  Line search found no descent; stopping run.\n")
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
         max_res = max_res_loc, merit_history = merit_loc)
  }

  # ==========================================================================
  # Homotopy / continuation driver.
  # Ramp the exogenous forcing from a baseline (exo_init, broadcast over T) to
  # the full eps_mat over `n_stage` stages, warm-starting each stage from the
  # previous solution. A single stage (n_stage == 1) is a plain cold solve.
  # ==========================================================================
  # Baseline forcing for stage 0: the period-0 exogenous values (initval), or
  # the first row of eps_mat when exo_init is absent.
  if (!is.null(exo_init) && !anyNA(as.numeric(exo_init[dyn$exo_names]))) {
    base_row <- as.numeric(exo_init[dyn$exo_names])
  } else {
    base_row <- eps_mat[1L, ]
  }
  eps_base <- matrix(rep(base_row, each = T), nrow = T, ncol = n_exo)
  colnames(eps_base) <- dyn$exo_names

  # Controlled paths: the Newton unknown Z starts from Y with the endogenized
  # shocks' starting guesses (their exo_path entries) in the controlled cells.
  # For continuation the imposed values are ramped too, from the uncontrolled
  # solution under the baseline forcing (where the controlled problem is
  # solved by the baseline shocks themselves) to the targets -- Dynare's
  # create_scenario() blends the controlled values the same way.
  ctrl_cells <- if (!is.null(ctrl)) cbind(ctrl$p, ctrl$i) else NULL
  ctrl_start <- function(Y_from, eps_from) {
    Z <- Y_from
    Z[ctrl_cells] <- eps_from[cbind(ctrl$p, ctrl$j)]
    Z
  }
  ctrl_baseline <- function() {
    base_res <- .pf_run_newton(Y, eps_base)
    Y_b <- if (base_res$converged) base_res$Y else Y
    list(Y = Y_b, values = Y_b[ctrl_cells])
  }

  run_homotopy <- function(n_stage, ctrl_base = NULL) {
    n_stage <- max(1L, as.integer(n_stage))
    Y_cur   <- Y
    res     <- NULL
    if (!is.null(ctrl)) {
      if (n_stage > 1L && is.null(ctrl_base)) ctrl_base <- ctrl_baseline()
      Y_cur <- if (n_stage > 1L) ctrl_start(ctrl_base$Y, eps_base)
               else ctrl_start(Y, eps_mat)
    }
    for (st in seq_len(n_stage)) {
      frac <- if (n_stage == 1L) 1 else st / n_stage
      eps_st <- (1 - frac) * eps_base + frac * eps_mat
      if (verbose && n_stage > 1L) {
        .dynhr_cat(sprintf("== Homotopy stage %d/%d (forcing fraction %.3f) ==\n",
                    st, n_stage, frac))
      }
      if (is.null(ctrl)) {
        res <- .pf_run_newton(Y_cur, eps_st)
      } else {
        vals <- if (n_stage == 1L) ctrl$value
                else (1 - frac) * ctrl_base$values + frac * ctrl$value
        res <- .pf_run_newton(Y_cur, eps_st, ctrl_use = ctrl,
                              ctrl_values = vals)
        res$eps <- eps_st
      }
      Y_cur <- res$Y
      # If an intermediate stage stalls badly, abort the ladder early.
      if (!res$converged && st < n_stage && !all(is.finite(res$Y))) break
    }
    res
  }

  # Resolve the homotopy strategy. "auto" = one direct solve then escalate on
  # failure; "none" = a single direct solve with no continuation/fallback (M27c
  # — previously errored on as.integer("none")); an integer = that many fixed
  # continuation stages.
  auto_mode <- identical(homotopy, "auto")
  none_mode <- identical(homotopy, "none")
  n_stage   <- if (auto_mode || none_mode) 1L else max(1L, as.integer(homotopy))

  result <- run_homotopy(n_stage)

  # Auto fallback: if a direct cold solve failed, escalate to continuation.
  if (auto_mode && !result$converged) {
    if (verbose) .dynhr_cat("== Direct solve failed; retrying with continuation ==\n")
    base_once <- if (!is.null(ctrl)) ctrl_baseline() else NULL
    for (ns in c(4L, 16L, 64L)) {
      result <- run_homotopy(ns, ctrl_base = base_once)
      if (result$converged) break
    }
  }

  Y <- result$Y
  eps_out <- eps_mat
  if (!is.null(ctrl)) {
    ## result$Y is the swapped unknown Z: split it into the imposed endogenous
    ## path and the solved shocks (the last stage has the full forcing, so
    ## ctrl$value are the targets and result$eps == eps_mat).
    up <- .pf_controlled_unpack(Y, result$eps, ctrl, ctrl$value)
    Y <- up$Y
    eps_out <- up$eps
  }
  colnames(Y) <- dyn$endo_names
  rownames(Y) <- paste0("t", seq_len(T))
  colnames(eps_out) <- dyn$exo_names
  rownames(eps_out) <- paste0("t", seq_len(T))

  if (!result$converged)
    .pf_warn_noconv("perfect_foresight_solve", result$max_res)

  list(
    Y             = Y,
    converged     = result$converged,
    n_iter        = result$n_iter,
    max_res       = result$max_res,
    endo_names    = dyn$endo_names,
    merit_history = result$merit_history,
    exo_path      = eps_out,
    controlled_paths = if (!is.null(ctrl)) ctrl$table else NULL
  )
}


## Back-compat alias: the damped-Newton Armijo line search now lives once in
## R/solve-helpers.R as .line_search().  Kept because tests call it by name.
#' @noRd
.pf_line_search <- function(...) .line_search(...)
