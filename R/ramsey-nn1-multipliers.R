## R/ramsey-nn1-multipliers.R
## --------------------------------------------------------------------------
## Helpers for the (n, n+1) approximation (Gross & Hansen 2021): equation
## classification and AST evaluation vectors.  The steady-state multipliers
## come from ramsey_steady().
## --------------------------------------------------------------------------

#' Classify equations as backward-looking or forward-looking
#'
#' An equation is forward-looking if any variable appears with lead_lag = +1.
#' Otherwise it is backward-looking.
#'
#' @param model A dynhr_mod object.
#' @return A list with:
#'   \item{backward_idx}{Integer indices of backward-looking equations.}
#'   \item{forward_idx}{Integer indices of forward-looking equations.}
#'   \item{is_forward}{Logical vector of length n_eq.}
#' @noRd
.classify_equations <- function(model) {
  n_eq <- length(model$equations)
  is_forward <- logical(n_eq)

  for (j in seq_len(n_eq)) {
    eq <- model$equations[[j]]
    is_forward[j] <- .equation_has_lead(eq)
  }

  list(
    backward_idx = which(!is_forward),
    forward_idx  = which(is_forward),
    is_forward   = is_forward
  )
}


#' Check if an equation AST has any variable with lead_lag = +1
#'
#' Recursively searches the equation (both LHS and RHS) for variable nodes
#' with non-zero lead_lag. Equations are stored as list(lhs, rhs, tag, text).
#'
#' @param node An equation node (list with lhs/rhs) or a bare AST node.
#' @return TRUE if any variable has lead_lag = +1.
#' @noRd
.equation_has_lead <- function(node) {
  if (is.null(node) || length(node) == 0) return(FALSE)
  if (!is.list(node)) return(FALSE)
  if (is.null(node$type)) {
    # Equation structure: list(lhs, rhs, tag, text)
    return(.equation_has_lead(node$lhs) || .equation_has_lead(node$rhs))
  }
  switch(node$type,
    variable = {
      ll <- node$lead_lag %||% 0L
      ll > 0L
    },
    number = FALSE,
    parameter = FALSE,
    local_variable = FALSE,
    unaryop = .equation_has_lead(node$operand),
    binop = .equation_has_lead(node$left) || .equation_has_lead(node$right),
    funcall = {
      for (a in node$args %||% list()) {
        if (.equation_has_lead(a)) return(TRUE)
      }
      FALSE
    },
    FALSE
  )
}


#' Build a variable-values vector for AST evaluation
#'
#' Creates a named numeric vector including all lead/lag combinations
#' (__m1, __0, __p1) for each endogenous variable, as required by
#' ast_eval().
#'
#' @param ss         Named numeric steady state.
#' @param endo_names Character vector of endogenous variable names.
#' @param exo_zero   Named numeric zero vector for exogenous shocks.
#' @return Named numeric vector with __m1, __0, __p1 entries.
#' @noRd
.make_var_values <- function(ss, endo_names, exo_zero) {
  vals <- numeric(0)
  for (nm in endo_names) {
    sv <- if (!is.null(ss[[nm]]) && is.finite(ss[[nm]])) ss[[nm]] else 0.0
    vals[[paste0(nm, "__m1")]] <- sv
    vals[[paste0(nm, "__0")]]  <- sv
    vals[[paste0(nm, "__p1")]] <- sv
  }
  for (nm in names(exo_zero)) {
    vals[[paste0(nm, "__0")]] <- if (!is.null(exo_zero[[nm]])) exo_zero[[nm]] else 0.0
  }
  vals
}
