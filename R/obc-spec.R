## R/obc-spec.R
## --------------------------------------------------------------------------
## OBC constraint specification: model validation and MCP tag parsing.
##
## Provides:
##   obc_assert_linear()       -- guard: OBC only valid for model(linear)
##   obc_parse_tags()          -- extract OBC specs from [mcp = '...'] tags
##   obc_resolve_block_specs() -- resolve raw occbin_constraints block specs
##   obc_collect_specs()       -- primary entry point: merge tag + block specs
##
## An OBC spec is a list with fields:
##   $eq_idx   -- equation index in model$equations (1-based)
##   $var_idx  -- index of the constrained variable in model$var_names (1-based)
##   $var_name -- name of the constrained variable (for diagnostics)
##   $op       -- ">" (lower bound) or "<" (upper bound)
##   $bound    -- numeric bound value (a LEVEL of the model variable)
## --------------------------------------------------------------------------


# =============================================================================
# Validation
# =============================================================================

#' Validate OBC model linearity
#'
#' The piecewise-linear Kalman filter (PKF) operates on the **first-order**
#' decision rules regardless of the perturbation order used for the main
#' solution.  The first-order DR is a valid linear approximation around the
#' deterministic steady state for both \code{model(linear)} and fully
#' nonlinear \code{model;} blocks.
#'
#' For nonlinear models we therefore issue a \emph{warning} rather than an
#' error: the PKF is mathematically well-defined against the order-1 DR, but
#' the user should be aware that the constraint is imposed on the first-order
#' approximation.  Bounds are LEVELS of the model variable (converted to
#' deviations internally, see .obc_bound_dev in R/obc-binding.R).
#'
#' @param model dynhr_mod
#' @noRd
obc_assert_linear <- function(model) {
  if (!isTRUE(model$model_options$linear)) {
    .dynhr_warn(
      "OBC/PKF is being applied to a nonlinear model (model; block detected). ",
      "The piecewise-linear Kalman filter will use the first-order (linear) ",
      "decision rules as its approximation (bounds are levels of the model ",
      "variable).  For a fully global solution ",
      "with large constraint violations, consider a sparse-grid or projection method.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}


# =============================================================================
# Tag parsing
# =============================================================================

## `[mcp = 'VAR OP BOUND']`, shared by obc_parse_tags() and mcp_parse_tags() so
## that both accept the same tags.  Groups: VAR, OP, BOUND (a number or an
## expression in the parameters).
## @noRd
.mcp_tag_regex <-
  "mcp\\s*=\\s*['\"]\\s*(\\w+)\\s*([<>]=?)\\s*([^'\"<>=]+?)\\s*['\"]"

## list(bound_expr = text, bound_at = value) for a bound that names a
## parameter, else list(): only such a bound has to be evaluated again at each
## parameter vector. `value` is the number the text gave, so that a bound the
## caller has set by hand can be told from it.
## @noRd
.obc_bound_expr <- function(text, model, value) {
  words <- regmatches(text, gregexpr("[A-Za-z_][A-Za-z0-9_]*", text))[[1L]]
  if (any(words %in% names(model$param_values)))
    list(bound_expr = text, bound_at = value)
  else list()
}

## The text of a bound that must be evaluated at the parameters in force, or
## NULL: a number, or a bound the caller has replaced since the text was read
## (NA counts as not set).
## @noRd
.obc_bound_text <- function(spec) {
  expr <- spec[["bound_expr"]]
  if (is.null(expr) || is.na(expr)) return(NULL)
  at <- spec[["bound_at"]]
  now <- as.numeric(spec[["bound"]])
  if (!is.null(at) && length(now) && !is.na(now) &&
      !identical(now, as.numeric(at)))
    return(NULL)
  expr
}

## The specs with their parameter-dependent bounds evaluated at `params`. A
## bound without a finite value there gives NULL, or an error from `caller`.
## @noRd
.obc_specs_at <- function(specs, params, caller = NULL) {
  for (j in seq_along(specs)) {
    expr <- .obc_bound_text(specs[[j]])
    if (is.null(expr)) next
    v <- .mcp_eval_bound(expr, params)
    if (!is.finite(v)) {
      if (is.null(caller)) return(NULL)
      .dynhr_abort(caller, "(): the bound `", expr, "` of ",
                   specs[[j]]$var_name, " has no finite value at the ",
                   "parameters.", class = "dynhr_error_input")
    }
    specs[[j]]$bound <- v
    specs[[j]]$bound_at <- v
  }
  specs
}


#' Parse MCP equation tags from a dynhr_mod object
#'
#' Reads \code{model$equations[[i]]$tag}, which the parser already populates from
#' \[ mcp = '...' \] annotations in the .mod/.txt file. Extracts the constrained
#' variable name, direction, and numeric bound from each tag.
#'
#' Tag format (from Dynare): mcp = 'VAR OP BOUND'
#'   e.g. "mcp = 'r > -0.00401606'"  (ZLB lower bound on r)
#'        "mcp = 'y < 0.01'"         (capacity upper bound on y)
#'        "mcp = 'r > -rbar'"        (an expression in the parameters,
#'                                   evaluated at model$param_values)
#'
#' Note: the constrained variable (VAR) is the one that gets the box constraint
#' in PATH. It is NOT necessarily the LHS variable of the tagged equation.
#' E.g., \[ mcp = 'y < 0.01' \] on "tau_y = 0" pins y, not tau_y.
#'
#' @param model dynhr_mod (already parsed by parse_mod)
#' @return List of OBC spec lists, each with:
#'   $eq_idx   -- equation index in model$equations (1-based)
#'   $var_idx  -- index of the constrained variable in model$var_names (1-based)
#'   $var_name -- name of the constrained variable (for diagnostics)
#'   $op       -- ">" (lower bound) or "<" (upper bound)
#'   $bound    -- numeric bound value (a LEVEL of the model variable)
#' Stops if the model has no MCP tags, or if a tag references an unknown variable.
#' @export
obc_parse_tags <- function(model) {
  eqs   <- model$equations
  specs <- list()

  for (i in seq_along(eqs)) {
    # Dynare 7 complementarity condition `EQ ⟂ L < x < U;` (parse_mod() stores
    # it in eq$complementarity): one spec per bound, lower first.  The bounds
    # are functions of parameters, evaluated at the model's calibration.
    cc <- eqs[[i]]$complementarity
    if (!is.null(cc)) {
      var_idx <- match(cc$variable, model$var_names)
      if (is.na(var_idx))
        stop(sprintf(paste0(
          "Complementarity condition on equation %d references variable ",
          "'%s', which is not in var_names.\n"), i, cc$variable))
      for (side in c("lower", "upper")) {
        bexpr <- cc[[side]]
        if (is.na(bexpr)) next
        bound <- suppressWarnings(as.numeric(bexpr))
        if (is.na(bound)) bound <- .mcp_eval_bound(bexpr, model$param_values)
        if (!is.finite(bound))
          stop(sprintf(paste0(
            "Complementarity bound '%s' on equation %d could not be ",
            "evaluated from the model's parameter values.\n"), bexpr, i))
        specs <- c(specs, list(c(list(
          eq_idx   = i,
          var_idx  = var_idx,
          var_name = cc$variable,
          op       = if (side == "lower") ">" else "<",
          bound    = bound
        ), .obc_bound_expr(bexpr, model, bound))))
      }
      next
    }

    # Prefer tag_raw (full bracket content: name='...', mcp='...') over tag
    # (which only stores the name= attribute).  Fall back to tag for models
    # whose parser does not populate tag_raw.
    tag <- eqs[[i]]$tag_raw %||% eqs[[i]]$tag
    if (is.null(tag) || is.na(tag) || !nzchar(trimws(tag))) next

    # Match:  mcp = 'VAR OP BOUND'  (single or double quotes, flexible spacing)
    # VAR:    word characters (alphanumeric + underscore)
    # OP:     > >= < <=
    # BOUND:  numeric literal or an expression in the parameters
    #         (-0.004, zlb_floor, -rbar, rbar - 0.01)
    if (!grepl("mcp\\s*=", tag, perl = TRUE)) next   # tag present, not an mcp tag
    m <- regmatches(tag, regexec(.mcp_tag_regex, tag, perl = TRUE))[[1]]

    if (length(m) < 4) {
      stop(sprintf(
        "MCP tag on equation %d is not of the form mcp = 'var > bound' or 'var < bound': %s\n",
        i, tag))
    }

    var_name  <- m[2]
    op_raw    <- m[3]
    bound_str <- m[4]

    bound <- suppressWarnings(as.numeric(bound_str))
    if (is.na(bound)) bound <- .mcp_eval_bound(bound_str, model$param_values)
    if (!is.finite(bound)) {
      stop(sprintf(paste0(
        "MCP bound '%s' on equation %d could not be evaluated: it must be a ",
        "numeric literal or an expression in parameters with finite values.\n"),
        bound_str, i
      ))
    }

    op <- if (startsWith(op_raw, ">")) ">" else "<"

    var_idx <- match(var_name, model$var_names)
    if (is.na(var_idx)) {
      stop(sprintf(
        "MCP tag on equation %d references variable '%s', which is not in var_names.\n",
        i, var_name
      ))
    }

    specs <- c(specs, list(c(list(
      eq_idx   = i,
      var_idx  = var_idx,
      var_name = var_name,
      op       = op,
      bound    = bound
    ), .obc_bound_expr(bound_str, model, bound))))
  }

  if (length(specs) == 0L) {
    stop(
      "No MCP equation tags found in the model. ",
      "Add [ mcp = 'var > bound' ] or [ mcp = 'var < bound' ] tags to the ",
      "relevant equations in the .mod/.txt file, then re-parse."
    )
  }

  specs
}


#' Resolve raw occbin_constraints block specs into the internal OBC spec form
#'
#' Takes the list produced by parse_occbin_constraints_block() (which contains
#' var_name, op, bound, bound_expr, name, relax_str, bind_eqs) and resolves
#' eq_idx, var_idx, and any parameter-reference bound values.
#'
#' eq_idx resolution: finds the equation whose LHS (as an AST string) matches
#' var_name. For linear models the LHS is always a bare variable name.
#'
#' Bounds that are expressions are evaluated at \code{params}; with \code{ss},
#' each \code{steady_state(X)} in them is replaced with \code{ss[X]} (as in
#' \code{.occbin_eval_bind_condition}; the \code{method="pwlinear"} OccBin path
#' needs it).
#'
#' @param raw_specs  List from parse_occbin_constraints_block()
#' @param model      dynhr_mod (already parsed, with equations and var_names)
#' @param ss         Named numeric SS vector (optional; needed for steady_state(X))
#' @param params     Named numeric parameter vector (default: the calibration)
#' @return List of resolved OBC specs, same shape as obc_parse_tags() output
#'   plus extra fields: $name, $bind_eqs, $relax_str, $source = "occbin_block"
#' @noRd
obc_resolve_block_specs <- function(raw_specs, model, ss = NULL, params = NULL) {
  if (length(raw_specs) == 0L) return(list())

  eqs       <- model$equations
  var_names <- model$var_names
  specs     <- list()

  for (rs in raw_specs) {
    # var_idx: look up in model$var_names
    var_idx <- match(rs$var_name, var_names)
    if (is.na(var_idx)) {
      stop(sprintf(
        "occbin_constraints: bind clause references variable '%s', which is not in var_names.",
        rs$var_name
      ))
    }

    # eq_idx: find equation whose LHS is the constrained variable.
    # ast_to_string() renders the LHS AST; for linear models it is just the
    # bare variable name (no lag suffix).
    eq_idx <- NA_integer_
    for (i in seq_along(eqs)) {
      lhs_str <- ast_to_string(eqs[[i]]$lhs)
      if (trimws(lhs_str) == rs$var_name) {
        eq_idx <- i
        break
      }
    }

    if (is.na(eq_idx)) {
      stop(sprintf(
        paste0("occbin_constraints: cannot find equation with LHS '%s' for ",
               "constraint '%s'. Ensure the model has an equation whose ",
               "left-hand side is exactly '%s'."),
        rs$var_name, rs$name, rs$var_name
      ))
    }

    # Resolve the bound: a number, or an expression in the parameters and
    # steady_state(X), at `params` (default: the calibration). A-SEC: the text
    # is evaluated in the .mod allowlist sandbox by .mcp_eval_bound().
    bound_val <- rs$bound
    from_text <- list()
    if (is.na(bound_val) && is.character(rs$bound_expr) && nzchar(rs$bound_expr)) {
      expr <- rs$bound_expr
      caps <- regmatches(expr,
                         gregexpr("steady_state\\s*\\(\\s*(\\w+)\\s*\\)",
                                  expr, perl = TRUE))[[1]]
      if (!is.null(ss)) for (cap in caps) {
        vname  <- sub("steady_state\\s*\\(\\s*(\\w+)\\s*\\)", "\\1", cap, perl = TRUE)
        vi_ss  <- match(vname, names(ss))
        if (is.na(vi_ss)) vi_ss <- match(vname, var_names)
        ss_val <- if (!is.na(vi_ss)) ss[[vi_ss]] else NA_real_
        if (is.na(ss_val)) {
          .dynhr_warn(sprintf(
            "obc_resolve_block_specs: steady_state(%s) not found in ss; ",
            vname), "bound expression may be NA.")
        }
        expr <- gsub(cap, paste0("(", format(ss_val, digits = 17), ")"), expr,
                     fixed = TRUE)
      }
      bound_val <- .mcp_eval_bound(expr, params %||% model$param_values)
      if (is.na(bound_val)) {
        stop(sprintf(
          paste0("occbin_constraints: cannot resolve bound expression '%s' for ",
                 "constraint '%s'. Bound must be a numeric literal, a parameter name, ",
                 "or an expression involving parameters and steady_state(X) calls. ",
                 "For steady_state(X), supply ss to obc_resolve_block_specs."),
          rs$bound_expr, rs$name))
      }
      if (length(caps) == 0L)
        from_text <- .obc_bound_expr(expr, model, bound_val)
    }

    specs <- c(specs, list(c(list(
      eq_idx    = eq_idx,
      var_idx   = var_idx,
      var_name  = rs$var_name,
      op        = rs$op,
      bound     = bound_val,
      name      = rs$name,
      bind_eqs  = rs$bind_eqs,
      relax_str = rs$relax_str,
      source    = "occbin_block"
    ), from_text)))
  }

  specs
}


#' Collect all OBC specs from a model (MCP tags + occbin_constraints block)
#'
#' This is the primary entry point for the OBC pipeline. It merges specs from
#' both [mcp] equation tags (via obc_parse_tags) and the occbin_constraints
#' block (via obc_resolve_block_specs), deduplicating by eq_idx if both
#' sources declare the same equation.
#'
#' Backward-compatible: models with only [mcp] tags work exactly as before.
#' Models with only an occbin_constraints block also work. Mixed models get
#' the union, with [mcp] tags taking precedence on duplicates.
#'
#' @param model dynhr_mod
#' @return List of OBC spec lists (same shape as obc_parse_tags() output)
#' @noRd
obc_collect_specs <- function(model) {
  has_tags <- .model_has_obc_tags(model)
  has_block <- length(model$occbin_constraints) > 0L

  if (!has_tags && !has_block) {
    stop(
      "No OBC constraints found. Add [ mcp = 'var > bound' ] tags to model ",
      "equations, or add an occbin_constraints block to the .mod file."
    )
  }

  tag_specs   <- if (has_tags)  obc_parse_tags(model) else list()
  block_specs <- if (has_block) obc_resolve_block_specs(model$occbin_constraints, model) else list()

  # Dedup: if both sources reference the same eq_idx, tag wins.
  if (length(tag_specs) > 0L && length(block_specs) > 0L) {
    tag_eq_idxs <- vapply(tag_specs, `[[`, integer(1), "eq_idx")
    block_specs <- Filter(function(s) !(s$eq_idx %in% tag_eq_idxs), block_specs)
  }

  c(tag_specs, block_specs)
}
