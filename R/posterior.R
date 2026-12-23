## R/posterior.R
## --------------------------------------------------------------------------
## Phase-2 split from estimation-monolith.R.
##
## make_log_posterior(): closure factory called once before MCMC.
## Returns a function(theta) -> list(logpost, loglik, logprior).
## --------------------------------------------------------------------------

## Helper: build shock covariance matrix Sigma_e from model parameters.
## Handles both diagonal variances and cross-shock correlations from the
## `shocks;` block (parsed by parse_shocks_block() in R/parse-blocks.R).
##
## corr entries: if the row has a corr_expr column (non-NA), re-evaluate the
## expression against the current params so that an estimated correlation
## parameter rho_ab tracks theta during MCMC. The cov entry is then
##   cov_ij = rho_ij * sd_i * sd_j
## where sd_i / sd_j come from the ALREADY re-evaluated stderr vector, so the
## off-diagonal also picks up any moving stderr parameters. If |corr| > 1 at
## some theta the resulting matrix will not be PSD; chol() inside the Kalman
## filter will fail and the posterior will return -Inf naturally -- consistent
## with how negative variances from variance_expr are handled (no stop()).
## ---------------------------------------------------------------------------
## Estimated cross-shock correlations (`estimated_params; corr e_a, e_b, ...;`)
##
## A correlation is estimated for an unordered PAIR of shocks, so it cannot be
## carried under a single shock's name (doing so made the likelihood read the
## correlation draw as shock e_a's STDERR --, the same
## silent mis-mapping class as the P0 estimated-stderr bug).  The canonical key
## is `"corr <a>,<b>"`.  `.corr_pair()` accepts every spelling the prior parser
## or a hand-written `prior_spec` can produce -- `corr a,b`, `corr a, b`,
## `corr_a,b`, a bare `a,b`, and either ordering of the pair -- and returns the
## two shock names, or NULL when the string is not a correlation key at all.
.corr_key <- function(a, b) sprintf("corr %s,%s", a, b)

## Estimated per-shock SKEWNESS (`estimated_params; skew e_a, ...;`).
##
## Same defect class: the parsed row is type = "skew", name = "e_a", so reading
## only `name` made the prior "e_a" -- indistinguishable from a `stderr e_a`
## prior.  apply_theta_to_params then injected the SKEWNESS draw under the shock
## name and .get_shock_stderr Priority 0 consumed it as that shock's STANDARD
## DEVIATION (measured: an alpha draw of 3.0 became stderr = 3 in place of the
## declared 0.8), while .get_shock_skewness -- which had no params lookup at all
## -- left alpha frozen at its calibrated value.  The estimated skewness
## therefore had ZERO effect on the PSKF likelihood.  Canonical key: "skew <a>".
## `.skew_shock()` accepts `skew a`, `skew_a`, `skew.a`, and returns the shock
## name, or NULL when the string is not a skewness key.
.skew_key <- function(a) sprintf("skew %s", a)

.skew_shock <- function(nm) {
  if (length(nm) != 1L || is.na(nm)) return(NULL)
  s <- trimws(nm)
  if (!grepl("^skew[_. ]+", s, ignore.case = TRUE)) return(NULL)
  s <- trimws(sub("^skew[_. ]+", "", s, ignore.case = TRUE))
  if (!nzchar(s) || grepl(",", s, fixed = TRUE)) return(NULL)
  s
}

## Positions in `exo_names` of the `params` entries that are skewness keys
## naming a declared shock. One vectorised grepl on the common (no-key) path.
.skew_params_index <- function(params, exo_names) {
  none <- data.frame(k = integer(0), i = integer(0))
  if (is.null(params) || length(params) == 0L) return(none)
  pn <- names(params)
  if (is.null(pn)) return(none)
  cand <- which(grepl("^skew[_. ]", pn))
  if (length(cand) == 0L) return(none)
  out <- lapply(cand, function(k) {
    sh <- .skew_shock(pn[k])
    if (is.null(sh)) return(NULL)
    i <- match(sh, exo_names)
    if (is.na(i)) return(NULL)
    data.frame(k = k, i = i)
  })
  out <- out[!vapply(out, is.null, logical(1))]
  if (length(out) == 0L) return(none)
  do.call(rbind, out)
}

.corr_pair <- function(nm) {
  if (length(nm) != 1L || is.na(nm)) return(NULL)
  s <- sub("^corr[_. ]+", "", trimws(nm), ignore.case = TRUE)
  if (!grepl("^[^,]+,[^,]+$", s)) return(NULL)
  p <- trimws(strsplit(s, ",", fixed = TRUE)[[1]])
  if (length(p) != 2L || !all(nzchar(p))) return(NULL)
  p
}

## Indices of the `params` entries that are correlation keys naming two
## DISTINCT declared shocks, with the matching (i, j) positions in exo_names.
## Returns a zero-row data.frame when there are none (the common case), after a
## single vectorised `grepl(",")` so the per-draw cost is one regex.
.corr_params_index <- function(params, exo_names) {
  ## A pure function of the parameter NAMES and the shock names, which are the
  ## same on every draw of a posterior closure: remember the last answer and
  ## skip the per-draw regex when both are unchanged.
  pn <- names(params)
  memo <- .corr_index_memo$last
  if (!is.null(memo) && identical(memo$pn, pn) && identical(memo$exo, exo_names))
    return(memo$out)
  out <- .corr_params_index_scan(params, exo_names)
  .corr_index_memo$last <- list(pn = pn, exo = exo_names, out = out)
  out
}

.corr_index_memo <- new.env(parent = emptyenv())

.corr_params_index_scan <- function(params, exo_names) {
  none <- data.frame(k = integer(0), i = integer(0), j = integer(0))
  if (is.null(params) || length(params) == 0L) return(none)
  pn <- names(params)
  if (is.null(pn)) return(none)
  cand <- which(grepl(",", pn, fixed = TRUE))
  if (length(cand) == 0L) return(none)
  out <- lapply(cand, function(k) {
    pr <- .corr_pair(pn[k])
    if (is.null(pr)) return(NULL)
    i <- match(pr[1], exo_names); j <- match(pr[2], exo_names)
    if (is.na(i) || is.na(j) || i == j) return(NULL)
    data.frame(k = k, i = i, j = j)
  })
  out <- out[!vapply(out, is.null, logical(1))]
  if (length(out) == 0L) return(none)
  do.call(rbind, out)
}

## Shock covariance at `params`. The shocks block is re-read against `params`
## on every call (its *_expr strings track estimated parameters). Everything
## about it that does not depend on `params` -- which row feeds which shock,
## which expression strings are plain numbers or bare parameter names -- is
## resolved once per shocks block (.shock_cov_plan) and only the parameter-
## dependent part is evaluated per call. `use_plan = FALSE` evaluates the
## block directly, row by row: the same values, kept as the reference the
## planned path is tested against.
.get_shock_cov <- function(model, exo_names, params, use_plan = TRUE) {
  ## with the values steady_state_model computes, not their placeholders
  params <- .shock_params(model, params)
  if (use_plan && !is.null(params)) {
    plan <- .shock_cov_plan(model$shocks, exo_names)
    if (!is.null(plan)) {
      out <- .shock_cov_from_plan(plan, model, exo_names, params)
      if (!is.null(out)) return(out)
    }
  }
  .get_shock_cov_eval(model, exo_names, params)
}

## A correlation / covariance row naming one shock twice wrote rho * se^2 onto
## the DIAGONAL (the shock's variance silently became rho * var). parse_mod
## refuses it; a programmatically built shocks table is refused here. A
## property of the block, not of theta, so it never fires at one draw only.
.shock_pair_distinct <- function(r, i, j) {
  if (i == j)
    .dynhr_abort("shock covariance: the correlation / covariance entry (",
                 r$var1, ", ", r$var2, ") names the same shock twice.",
                 class = "dynhr_error_shocks_spec")
  invisible(TRUE)
}

.get_shock_cov_eval <- function(model, exo_names, params) {
  n_exo   <- length(exo_names)
  stderr  <- .get_shock_stderr(model, exo_names, params)
  Sigma_e <- diag(stderr^2, nrow = n_exo)
  rownames(Sigma_e) <- colnames(Sigma_e) <- exo_names

  ## Incorporate cross-shock correlations from the parsed shocks block.
  corr_df <- model$shocks$correlations
  if (!is.null(corr_df) && nrow(corr_df) > 0) {
    ## Build a parameter eval env once (lazy, only if corr_expr present).
    penv <- NULL
    get_penv <- function() {
      if (is.null(penv))
        penv <<- .dynhr_param_eval_env(params)   # A-SEC: allowlist sandbox
      penv
    }
    for (k in seq_len(nrow(corr_df))) {
      r <- corr_df[k, ]
      i <- match(r$var1, exo_names)
      j <- match(r$var2, exo_names)
      if (is.na(i) || is.na(j)) next
      .shock_pair_distinct(r, i, j)

      ## Distinguish cov-type rows (absolute covariance; from `var a,b=expr`)
      ## from corr-type rows (correlation ratio; from `corr a,b=expr`).
      has_cov_expr <- "cov_expr" %in% names(r) && !is.na(r$cov_expr) &&
                      nzchar(as.character(r$cov_expr))
      has_cov_val  <- "cov" %in% names(r) && !is.na(r$cov)

      if (has_cov_expr || has_cov_val) {
        ## cov-type: re-evaluate the expression; fall back to parse-time value.
        cov_val <- NA_real_
        if (has_cov_expr) {
          cov_val <- tryCatch(
            .eval_cached_expr(as.character(r$cov_expr), get_penv()),
            error = function(e) .dynhr_reraise_unsafe(e, NA_real_)
          )
        }
        if (is.na(cov_val) || !is.finite(cov_val)) cov_val <- r$cov
        if (is.finite(cov_val))
          Sigma_e[i, j] <- Sigma_e[j, i] <- cov_val
      } else {
        ## corr-type: re-evaluate corr_expr; fall back to parse-time snapshot.
        rho <- NA_real_
        if ("corr_expr" %in% names(r) && !is.na(r$corr_expr) &&
            nzchar(r$corr_expr)) {
          rho <- tryCatch(
            .eval_cached_expr(as.character(r$corr_expr), get_penv()),
            error = function(e) .dynhr_reraise_unsafe(e, NA_real_)
          )
        }
        if (is.na(rho) || !is.finite(rho)) rho <- r$corr

        if (is.finite(rho)) {
          Sigma_e[i, j] <- Sigma_e[j, i] <- rho * stderr[i] * stderr[j]
        }
      }
    }
  }

  ## Priority 0 (mirrors .get_shock_stderr's Priority 0 for an injected shock
  ## name): an ESTIMATED correlation arrives in `params` under the canonical
  ## `"corr <a>,<b>"` key (injected by apply_theta_to_params) and must override
  ## whatever the shocks block says -- including a `corr_expr` row, which would
  ## otherwise freeze the correlation at its calibrated value and leave the
  ## likelihood flat in the estimated one.  Applied AFTER the block loop for
  ## exactly that reason.  Inert for every model that injects no such key.
  cidx <- .corr_params_index(params, exo_names)
  for (k in seq_len(nrow(cidx))) {
    rho <- params[[cidx$k[k]]]
    if (!is.finite(rho)) next
    i <- cidx$i[k]; j <- cidx$j[k]
    Sigma_e[i, j] <- Sigma_e[j, i] <- rho * stderr[i] * stderr[j]
  }

  Sigma_e
}

## ---------------------------------------------------------------------------
## Planned shock-covariance evaluation
##
## .get_shock_cov() used to re-derive, on every call, facts that depend only
## on the shocks block: the row of the variances table for each shock (a
## data-frame row extraction per shock), the order of the fallback columns,
## whether an expression string is a plain number (parsed and evaluated 80
## times for an 80-shock model), the correlation rows. A "plan" holds them,
## computed once per (shocks block, shock names); a call then only reads the
## parameter vector.
##
## What a call may still need from the original evaluation:
##   * a shock whose chain reaches an expression that is neither a number nor
##     a bare parameter name (sqrt(s1), s1 * 2, ...) is evaluated by
##     .get_shock_stderr() itself, for those shocks only;
##   * a correlation / covariance row with such an expression -- or naming a
##     parameter absent from `params` -- makes the call use the direct
##     evaluation (.get_shock_cov_eval) as a whole.
## Both are the unplanned code, so a planned call and a direct one agree
## exactly; test-t20-perf-grad-cache.R compares them on every shape of shocks
## block the package builds.
## ---------------------------------------------------------------------------
.shock_cov_plan_memo <- new.env(parent = emptyenv())

## A plain decimal literal (what a parsed numeric stderr / variance prints as).
.SHOCK_NUM_LITERAL <- "^[-+]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][-+]?[0-9]+)?$"
## A bare identifier: evaluates to the parameter of that name when `params`
## has one.
.SHOCK_SYMBOL <- "^[A-Za-z.][A-Za-z0-9._]*$"

## One expression string -> list(kind = "const", value) / list(kind = "sym",
## sym) / list(kind = "expr").
.shock_expr_kind <- function(txt) {
  s <- trimws(txt)
  if (length(s) != 1L || is.na(s)) return(list(kind = "expr"))
  if (grepl(.SHOCK_NUM_LITERAL, s))
    return(list(kind = "const",
                value = eval(parse(text = s, keep.source = FALSE)[[1L]],
                             baseenv())))
  if (grepl(.SHOCK_SYMBOL, s)) return(list(kind = "sym", sym = s))
  list(kind = "expr")
}

## The plan for a shocks block, or NULL when a correlation/covariance row
## carries an expression the plan cannot evaluate without the original code.
## Remembers the last few blocks it was asked about.
.shock_cov_plan <- function(shocks, exo_names) {
  entries <- .shock_cov_plan_memo$entries
  for (e in entries)
    if (identical(e$shocks, shocks) && identical(e$exo, exo_names))
      return(e$plan)
  plan <- .shock_cov_plan_build(shocks, exo_names)
  entries <- c(list(list(shocks = shocks, exo = exo_names, plan = plan)),
               entries)
  .shock_cov_plan_memo$entries <- entries[seq_len(min(length(entries), 4L))]
  plan
}

.shock_cov_plan_build <- function(shocks, exo_names) {
  n_exo <- length(exo_names)
  sv <- if (!is.null(shocks) && is.data.frame(shocks$variances))
    shocks$variances else NULL

  ## ---- per-shock fallback chains (the order .get_shock_stderr walks) ------
  se_const <- rep(0, n_exo)          # value when the chain resolves on constants
  dyn      <- vector("list", n_exo)  # remaining steps when it does not
  for (i in seq_len(n_exo)) {
    if (is.null(sv)) next
    idx <- which(sv$name == exo_names[i])
    if (length(idx) == 0L) next
    row <- sv[idx[1L], ]
    cols <- names(row)
    raw <- list(
      list(col = "stderr_expr", type = "se"),
      list(col = "variance_expr", type = "var"),
      list(col = "stderr", type = "se"),
      list(col = "variance", type = "var"))
    steps <- list()
    for (r in raw) {
      if (!(r$col %in% cols)) next
      v <- row[[r$col]]
      if (is.na(v)) next
      st <- .shock_expr_kind(as.character(v))
      st$type <- r$type
      steps[[length(steps) + 1L]] <- st
    }
    se <- NA_real_
    for (k in seq_along(steps)) {
      st <- steps[[k]]
      if (st$kind != "const") { dyn[[i]] <- steps[k:length(steps)]; break }
      se <- .shock_step_apply(se, st$type, st$value)
      if (!(is.na(se) || !is.finite(se))) break
    }
    if (is.null(dyn[[i]]))
      se_const[i] <- if (is.na(se) || !is.finite(se)) 0 else se
  }

  ## ---- correlation / covariance rows ---------------------------------------
  rows <- list()
  corr_df <- shocks$correlations
  if (!is.null(corr_df) && nrow(corr_df) > 0) {
    for (k in seq_len(nrow(corr_df))) {
      r <- corr_df[k, ]
      i <- match(r$var1, exo_names)
      j <- match(r$var2, exo_names)
      if (is.na(i) || is.na(j)) next
      .shock_pair_distinct(r, i, j)
      has_cov_expr <- "cov_expr" %in% names(r) && !is.na(r$cov_expr) &&
                      nzchar(as.character(r$cov_expr))
      has_cov_val  <- "cov" %in% names(r) && !is.na(r$cov)
      cov_type <- has_cov_expr || has_cov_val
      ex <- NULL
      if (cov_type) {
        if (has_cov_expr) ex <- .shock_expr_kind(as.character(r$cov_expr))
        fb <- r$cov
      } else {
        if ("corr_expr" %in% names(r) && !is.na(r$corr_expr) &&
            nzchar(r$corr_expr))
          ex <- .shock_expr_kind(as.character(r$corr_expr))
        fb <- r$corr
      }
      if (!is.null(ex) && identical(ex$kind, "expr")) return(NULL)
      rows[[length(rows) + 1L]] <- list(i = i, j = j, cov_type = cov_type,
                                        ex = ex, fb = fb)
    }
  }
  list(se_const = se_const, dyn = dyn,
       dyn_idx = which(!vapply(dyn, is.null, logical(1))), rows = rows)
}

## One step of the stderr chain: `type` "se" takes the value as the std,
## "var" takes sqrt of a usable variance and otherwise leaves `se` as it was.
.shock_step_apply <- function(se, type, v) {
  if (identical(type, "se")) return(v)
  if (!is.na(v) && is.finite(v) && v >= 0) sqrt(v) else se
}

## The shock stds at `params` from a plan.
.shock_stderr_from_plan <- function(plan, model, exo_names, params) {
  n_exo <- length(exo_names)
  stderr <- plan$se_const
  pv <- params[exo_names]
  p0 <- is.finite(pv)
  stderr[p0] <- pv[p0]                      # Priority 0: shock-named parameter
  dyn_idx <- plan$dyn_idx
  if (length(dyn_idx)) {
    pn <- names(params)
    fb <- integer(0)
    for (i in dyn_idx[!p0[dyn_idx]]) {
      se <- NA_real_
      use_orig <- FALSE
      for (st in plan$dyn[[i]]) {
        if (!(is.na(se) || !is.finite(se))) break
        if (st$kind == "const") {
          v <- st$value
        } else {
          m <- if (st$kind == "sym") match(st$sym, pn) else NA_integer_
          if (is.na(m)) { use_orig <- TRUE; break }
          v <- params[[m]]
        }
        se <- .shock_step_apply(se, st$type, v)
      }
      if (use_orig) fb <- c(fb, i)
      else stderr[i] <- if (is.na(se) || !is.finite(se)) 0 else se
    }
    if (length(fb))
      stderr[fb] <- unname(.get_shock_stderr(model, exo_names[fb], params))
  }
  names(stderr) <- exo_names
  stderr
}

## .get_shock_cov_eval() from a plan; NULL when a row needs a parameter that
## `params` does not carry (the caller then evaluates the block directly).
.shock_cov_from_plan <- function(plan, model, exo_names, params) {
  n_exo  <- length(exo_names)
  stderr <- .shock_stderr_from_plan(plan, model, exo_names, params)
  Sigma_e <- diag(stderr^2, nrow = n_exo)
  rownames(Sigma_e) <- colnames(Sigma_e) <- exo_names

  pn <- names(params)
  for (r in plan$rows) {
    val <- NA_real_
    ex <- r$ex
    if (!is.null(ex)) {
      if (ex$kind == "const") {
        val <- ex$value
      } else {
        m <- match(ex$sym, pn)
        if (is.na(m)) return(NULL)
        val <- params[[m]]
      }
    }
    if (is.na(val) || !is.finite(val)) val <- r$fb
    if (r$cov_type) {
      if (is.finite(val)) Sigma_e[r$i, r$j] <- Sigma_e[r$j, r$i] <- val
    } else if (is.finite(val)) {
      Sigma_e[r$i, r$j] <- Sigma_e[r$j, r$i] <-
        val * stderr[r$i] * stderr[r$j]
    }
  }

  cidx <- .corr_params_index(params, exo_names)
  for (k in seq_len(nrow(cidx))) {
    rho <- params[[cidx$k[k]]]
    if (!is.finite(rho)) next
    i <- cidx$i[k]; j <- cidx$j[k]
    Sigma_e[i, j] <- Sigma_e[j, i] <- rho * stderr[i] * stderr[j]
  }
  Sigma_e
}

## ---------------------------------------------------------------------------
## Exact d Sigma_e / d params[nm]
##
## The gradient layer needs, per estimated parameter, the partial derivative
## of .get_shock_cov(model, exo, params) w.r.t. the params entry of that name
## (all other entries held fixed -- the convention of the central FD it
## replaces, which moved only params[nm]). .get_shock_cov() reads params
## through:
##   * a shock-named entry (Priority 0 stderr)           -> d s_i = 1
##   * the shocks-block strings (stderr_expr, variance_expr, and the numeric
##     snapshots), re-evaluated against params            -> symbolic D()
##   * corr / cov rows (corr_expr, cov_expr)               -> symbolic D()
##   * a "corr a,b" key (Priority 0 correlation)           -> d rho = 1
## and assembles Sigma_ii = s_i^2, Sigma_ij = rho s_i s_j (or cov). The
## derivative below walks the SAME priority chain in forward mode (value +
## gradient of every scalar), so each branch that .get_shock_cov() takes is
## the branch differentiated:
##   d Sigma_ii = 2 s_i ds_i,
##   d Sigma_ij = drho s_i s_j + rho (ds_i s_j + s_i ds_j)   (corr rows),
##   d Sigma_ij = dcov                                        (cov rows),
##   ds_i = dv / (2 s_i)                                      (variance rows).
##
## Symbolic derivatives come from stats::D(), and ONLY for expressions it is
## exact on: every call is one of .SHOCK_COV_D_FNS with the arity D() accepts,
## every symbol is bound in params (or is `pi`), and the derivative calls only
## allowlisted functions. Any other expression (abs/min/max, matrix functions,
## an unbound symbol) makes the whole plan NULL and the caller keeps the
## central FD. The static check is what guarantees that evaluating the plan
## cannot error, so no condition handling is needed per draw.
## ---------------------------------------------------------------------------
.SHOCK_COV_D_FNS <- c("exp", "log", "log10", "log2", "log1p", "expm1", "sqrt",
                      "sin", "cos", "tan", "sinh", "cosh", "asin", "acos",
                      "atan", "gamma", "lgamma", "pnorm", "dnorm")

## TRUE when stats::D() differentiates `e` exactly (see above).
.shock_cov_d_ast_ok <- function(e) {
  if (is.symbol(e)) return(nzchar(as.character(e)))
  if (is.numeric(e)) return(length(e) == 1L)
  if (!is.call(e) || !is.symbol(e[[1L]])) return(FALSE)
  f  <- as.character(e[[1L]])
  na <- length(e) - 1L
  ok <- if (f %in% c("+", "-")) na %in% 1:2
        else if (f %in% c("*", "/", "^")) na == 2L
        else if (f %in% c("(", .SHOCK_COV_D_FNS)) na == 1L
        else FALSE
  ok && all(vapply(as.list(e)[-1L], .shock_cov_d_ast_ok, logical(1)))
}

## Build the derivative plan once per posterior-gradient closure.
##
## @param params Reference parameter vector (its names are the symbol universe
##   a draw must also bind).
## @param wrt    Names of the params entries to differentiate against.
## @return list(wrt, expr = <text -> list(ex, k, d)>, syms) or NULL when some
##   shocks-block expression is outside what D() handles exactly.
## @noRd
.shock_cov_deriv_plan <- function(model, exo_names, params, wrt) {
  if (.ssm_feeds_sigma_e(model)) return(NULL)
  ## Evaluating Sigma_e once at the reference point parses (and allowlist-
  ## checks) every reachable expression into the shared .dynhr_expr_cache; a
  ## text that is not in the cache afterwards was never parseable there, and
  ## a draw that reaches it returns NULL from the evaluator (-> FD). Only the
  ## direct evaluation fills that cache (the planned one never parses the
  ## strings it resolves up front), so it is the one called here.
  .get_shock_cov(model, exo_names, params, use_plan = FALSE)
  texts <- character(0)
  sv <- model$shocks$variances
  if (is.data.frame(sv) && nrow(sv) > 0L) {
    for (nm in exo_names) {
      idx <- which(sv$name == nm)
      if (!length(idx)) next
      row <- sv[idx[1], ]
      for (cn in c("stderr_expr", "variance_expr", "stderr", "variance"))
        if (cn %in% names(row) && !is.na(row[[cn]]))
          texts <- c(texts, as.character(row[[cn]]))
    }
  }
  cd <- model$shocks$correlations
  if (is.data.frame(cd) && nrow(cd) > 0L) {
    for (cn in c("corr_expr", "cov_expr")) {
      if (!(cn %in% names(cd))) next
      v <- as.character(cd[[cn]])
      texts <- c(texts, v[!is.na(v) & nzchar(v)])
    }
  }
  texts <- unique(texts)
  bound <- c(names(params), "pi")
  ok_calls <- .dynhr_safe_fn_names
  expr <- list(); syms_all <- character(0)
  for (txt in texts) {
    ex <- .dynhr_expr_cache[[txt]]
    if (is.null(ex)) next
    if (length(ex) != 1L) return(NULL)
    e <- ex[[1L]]
    if (!.shock_cov_d_ast_ok(e)) return(NULL)
    syms <- all.vars(e)
    if (!all(syms %in% bound)) return(NULL)
    syms_all <- c(syms_all, syms)
    dsym <- intersect(syms, wrt)
    d <- lapply(dsym, function(s) stats::D(e, s))
    for (de in d)
      if (!all(.dynhr_expr_calls(de) %in% ok_calls)) return(NULL)
    expr[[txt]] <- list(ex = e, k = match(dsym, wrt), d = d)
  }
  list(wrt = wrt, expr = expr, syms = unique(syms_all))
}

## Evaluate the plan at `params`.
##
## @param Sigma_ref .get_shock_cov(model, exo_names, params): the value the
##   forward-mode walk must reproduce (a drift guard -- if the two priority
##   chains ever disagree the analytic derivative is not trusted).
## @return named list over plan$wrt of n_exo x n_exo dSigma matrices; an
##   entry is NULL where no exact derivative exists at this point (the caller
##   takes the FD for that name). NULL overall when the plan does not apply at
##   this draw (unbound symbol, unparsed branch reached, value mismatch) or
##   when Sigma_ref or the walk's own value is not finite (An overflowing
##   std, s = 4e154 -> s^2 = Inf, has no exact derivative; the drift guard
##   below used to compare Inf - Inf = NaN and ERROR, crashing every caller --
##   make_posterior_grad(), the order-2 layer, the Whittle FIM -- instead of
##   letting it fall back to its FD).
## @noRd
.shock_cov_deriv_eval <- function(plan, model, exo_names, params, Sigma_ref) {
  if (is.null(plan)) return(NULL)
  if (!is.numeric(Sigma_ref) || !all(is.finite(Sigma_ref))) return(NULL)
  pn <- names(params)
  if (!all(plan$syms %in% c(pn, "pi"))) return(NULL)
  wrt <- plan$wrt
  K <- length(wrt); n <- length(exo_names)
  zeroK <- numeric(K)
  penv <- if (length(plan$expr)) .dynhr_param_eval_env(params) else NULL
  ## value + gradient of one shocks-block string; NULL = not in the plan.
  ev <- function(txt) {
    p <- plan$expr[[txt]]
    if (is.null(p)) return(NULL)
    v <- eval(p$ex, penv)
    if (length(v) != 1L || !is.numeric(v)) return(NULL)
    g <- zeroK
    for (q in seq_along(p$k)) g[p$k[q]] <- eval(p$d[[q]], penv)
    list(v = v, g = g)
  }
  unit <- function(nm) { g <- zeroK; k <- match(nm, wrt); if (!is.na(k)) g[k] <- 1; g }

  ## ---- standard errors: .get_shock_stderr()'s priority chain ---------------
  s  <- numeric(n)
  ds <- matrix(0, K, n)
  sv <- if (!is.null(model$shocks) && is.data.frame(model$shocks$variances))
    model$shocks$variances else NULL
  for (i in seq_len(n)) {
    nm <- exo_names[i]
    se <- NA_real_; g <- zeroK
    if (nm %in% pn && is.finite(params[[nm]])) {
      se <- params[[nm]]; g <- unit(nm)
    }
    if ((is.na(se) || !is.finite(se)) && !is.null(sv)) {
      idx <- which(sv$name == nm)
      if (length(idx) > 0L) {
        row <- lapply(sv, `[`, idx[1])   # a list row: no data.frame subset cost
        if ("stderr_expr" %in% names(row) && !is.na(row$stderr_expr)) {
          r <- ev(as.character(row$stderr_expr)); if (is.null(r)) return(NULL)
          se <- r$v; g <- r$g
        }
        if ((is.na(se) || !is.finite(se)) && "variance_expr" %in% names(row) &&
            !is.na(row$variance_expr)) {
          r <- ev(as.character(row$variance_expr)); if (is.null(r)) return(NULL)
          if (!is.na(r$v) && is.finite(r$v) && r$v >= 0) {
            se <- sqrt(r$v)
            ## d sqrt(v) = dv / (2 sqrt(v)); at v = 0 only a zero dv is exact
            g <- if (se > 0) r$g / (2 * se) else ifelse(r$g == 0, 0, NaN)
          }
        }
        if ((is.na(se) || !is.finite(se)) && "stderr" %in% names(row) &&
            !is.na(row$stderr)) {
          r <- ev(as.character(row$stderr)); if (is.null(r)) return(NULL)
          se <- r$v; g <- r$g
        }
        if ((is.na(se) || !is.finite(se)) && "variance" %in% names(row) &&
            !is.na(row$variance)) {
          r <- ev(as.character(row$variance)); if (is.null(r)) return(NULL)
          if (!is.na(r$v) && is.finite(r$v) && r$v >= 0) {
            se <- sqrt(r$v)
            g <- if (se > 0) r$g / (2 * se) else ifelse(r$g == 0, 0, NaN)
          }
        }
      }
    }
    if (is.na(se) || !is.finite(se)) { se <- 0; g <- zeroK }
    s[i] <- se; ds[, i] <- g
  }

  Sig <- diag(s^2, nrow = n)
  dS  <- array(0, dim = c(n, n, K))
  for (i in seq_len(n)) dS[i, i, ] <- 2 * s[i] * ds[, i]

  ## ---- shocks-block corr / cov rows (same order as .get_shock_cov) ---------
  cd <- model$shocks$correlations
  if (!is.null(cd) && nrow(cd) > 0L) {
    for (k in seq_len(nrow(cd))) {
      r <- lapply(cd, `[`, k)
      i <- match(r$var1, exo_names); j <- match(r$var2, exo_names)
      if (is.na(i) || is.na(j)) next
      has_cov_expr <- "cov_expr" %in% names(r) && !is.na(r$cov_expr) &&
                      nzchar(as.character(r$cov_expr))
      has_cov_val  <- "cov" %in% names(r) && !is.na(r$cov)
      if (has_cov_expr || has_cov_val) {
        cv <- NA_real_; gc <- zeroK
        if (has_cov_expr) {
          e <- ev(as.character(r$cov_expr)); if (is.null(e)) return(NULL)
          cv <- e$v; gc <- e$g
        }
        if (is.na(cv) || !is.finite(cv)) { cv <- r$cov; gc <- zeroK }
        if (is.finite(cv)) {
          Sig[i, j] <- Sig[j, i] <- cv
          dS[i, j, ] <- dS[j, i, ] <- gc
        }
      } else {
        rho <- NA_real_; gr <- zeroK
        if ("corr_expr" %in% names(r) && !is.na(r$corr_expr) &&
            nzchar(r$corr_expr)) {
          e <- ev(as.character(r$corr_expr)); if (is.null(e)) return(NULL)
          rho <- e$v; gr <- e$g
        }
        if (is.na(rho) || !is.finite(rho)) { rho <- r$corr; gr <- zeroK }
        if (is.finite(rho)) {
          Sig[i, j] <- Sig[j, i] <- rho * s[i] * s[j]
          dS[i, j, ] <- dS[j, i, ] <-
            gr * s[i] * s[j] + rho * (ds[, i] * s[j] + s[i] * ds[, j])
        }
      }
    }
  }

  ## ---- Priority-0 "corr a,b" keys (applied last, as in .get_shock_cov) -----
  cidx <- .corr_params_index(params, exo_names)
  for (k in seq_len(nrow(cidx))) {
    rho <- params[[cidx$k[k]]]
    if (!is.finite(rho)) next
    i <- cidx$i[k]; j <- cidx$j[k]
    Sig[i, j] <- Sig[j, i] <- rho * s[i] * s[j]
    dS[i, j, ] <- dS[j, i, ] <- unit(pn[cidx$k[k]]) * s[i] * s[j] +
      rho * (ds[, i] * s[j] + s[i] * ds[, j])
  }

  ## Drift guard: the walk must reproduce .get_shock_cov() itself. NA-safe:
  ## a non-finite walk value (NaN / Inf) is a mismatch, not an error.
  if (!identical(dim(Sigma_ref), dim(Sig)) || !all(is.finite(Sig)) ||
      !isTRUE(all(abs(Sig - Sigma_ref) <= 1e-12 * pmax(1, abs(Sigma_ref)))))
    return(NULL)

  out <- vector("list", K); names(out) <- wrt
  for (k in seq_len(K)) {
    nm <- wrt[k]
    if (!(nm %in% pn)) {
      ## Not bound in params: the FD appended it. The only such names that can
      ## move Sigma_e are alternative spellings of a correlation key, which
      ## (appended last) override that pair: d Sigma_ij = s_i s_j.
      pr <- .corr_pair(nm)
      i <- if (is.null(pr)) NA_integer_ else match(pr[1], exo_names)
      j <- if (is.null(pr)) NA_integer_ else match(pr[2], exo_names)
      if (is.na(i) || is.na(j) || i == j) { out[k] <- list(NULL); next }
      M <- matrix(0, n, n); M[i, j] <- M[j, i] <- s[i] * s[j]
    } else {
      M <- dS[, , k]
      dim(M) <- c(n, n)
    }
    if (!all(is.finite(M))) { out[k] <- list(NULL); next }
    dimnames(M) <- list(exo_names, exo_names)
    out[[k]] <- M
  }
  out
}

#' Shock covariance matrix implied by a parsed model
#'
#' Public accessor that builds the \code{n_exo x n_exo} structural-shock
#' covariance matrix \eqn{\Sigma_e} from a model's \code{shocks} block,
#' honouring \code{stderr}, \code{var a,b = cov}, and \code{corr a,b}
#' (including expression-valued entries re-evaluated against \code{params}).
#' This is the same matrix the Kalman filter, Whittle likelihood, and the
#' spectral/identification diagnostics use internally, so
#' it is the correct value to pass as their \code{sigma_e=} argument.
#'
#' @param model A parsed model object (from \code{\link{parse_mod}}).
#' @param params Named numeric parameter vector to evaluate expression-valued
#'   covariance/correlation entries against. Defaults to
#'   \code{model$param_values}.
#' @param exo_names Character vector of exogenous shock names, in the order the
#'   rows/columns of \eqn{\Sigma_e} should take. Defaults to
#'   \code{model$varexo_names}.
#' @return A named \code{n_exo x n_exo} covariance matrix.
#' @examples
#' m  <- parse_mod(system.file("extdata/models/nk_demo.mod", package = "dynhr"),
#'                 verbose = FALSE)
#' Se <- shock_cov(m)
#' Se
#' ## Sigma_e at a different parameter vector (estimated shock stds are named
#' ## after their shock):
#' shock_cov(m, params = c(m$param_values, e_g = 0.5))
#' @export
shock_cov <- function(model, params = NULL, exo_names = NULL) {
  if (is.null(params))    params    <- model$param_values
  if (is.null(exo_names)) exo_names <- model$varexo_names
  .get_shock_cov(model, exo_names, params)
}

## Apply an estimation draw `theta` onto the model parameter vector.
##
## Model parameters are overwritten in place. Crucially, a `theta` entry whose
## name is NOT a model parameter but IS an exogenous shock name is also injected
## into `params` under the shock name: this is the Dynare `stderr <shock>` /
## `corr <a>,<b>` estimated_params convention, where the estimated quantity is a
## shock standard deviation (or correlation), not a structural parameter.
## `.get_shock_stderr` / `.get_shock_cov` then pick it up (Priority 0 / corr
## lookup). Without this the estimated shock std is silently dropped and the
## likelihood is computed with the frozen parse-time stderr (P0 bug: the shock
## stds have zero effect on the loglik). For models that estimate stds the
## Dynare-rebuilt `sig_*` way, those ARE model params and take the first branch.
##
## @param model  dynhr_mod.
## @param theta  Named numeric draw (from prior_spec ordering).
## @param params Optional starting vector (default model$param_values).
## @return params with theta applied (structural params + injected shock stds).
#' Apply an estimated parameter vector to a model's parameter values
#'
#' Merges a named vector of ESTIMATED quantities (a posterior draw, a
#' posterior mode, a swept point) into a model's parameter vector, returning
#' the result. This is the conversion that sits between an estimation result
#' and the solver: the output is what you pass as
#' \code{solve_steady_state(model, params = ...)}.
#'
#' It exists as a public route because
#' \code{\link{set_param_values}} cannot do this job: that function ERRORS on
#' any name outside \code{model$param_names}, whereas an estimated vector
#' routinely also carries SHOCK STANDARD DEVIATIONS under Dynare's
#' \code{stderr <shock>} convention. Those arrive named for the shock, not for
#' a parameter, and are injected under the shock's own name so the downstream
#' shock-covariance builder picks them up as that shock's standard deviation.
#'
#' @param model A parsed model (see \code{\link{parse_mod}}).
#' @param theta Named numeric vector of estimated values. Names may be model
#'   parameters, shock names (an estimated \code{stderr <shock>}), or
#'   correlation entries such as \code{"corr e_a,e_b"}.
#' @param params Optional named parameter vector to merge INTO. \code{NULL}
#'   (default) starts from \code{model$param_values}. Pass an existing vector
#'   to layer several updates without going back to the model each time.
#'
#' @return The merged named numeric parameter vector. \code{model} itself is
#'   NOT modified.
#'
#' @section Estimated correlations and skewness:
#' A \code{corr <a>,<b>} entry (Dynare's
#' \code{estimated_params; corr e_a, e_b, ...;}) IS carried through, under the
#' canonical key \code{"corr e_a,e_b"}. Every spelling the prior parser can
#' produce is accepted (\code{"corr e_a, e_b"}, \code{"corr_e_a,e_b"},
#' \code{"e_a,e_b"}, either ordering) and normalised to that one key, which
#' \code{.get_shock_cov()} reads as Priority 0 -- overriding the calibrated
#' \code{corr} row of the \code{shocks} block, including an expression-valued
#' one. Before 0.9.4 such entries were dropped here, so the likelihood, the
#' posterior-path IRFs/moments and the post-estimation diagnostics all used
#' the CALIBRATED correlation whatever the draw was.
#'
#' A \code{skew <shock>} entry is carried through the same way, under the key
#' \code{"skew e_a"} (spellings \code{"skew_e_a"} / \code{"skew.e_a"} are
#' accepted), which \code{.get_shock_skewness()} reads as Priority 0, overriding
#' a \code{skew_expr} row. Before 0.9.4 it was injected under the SHOCK's own
#' name and consumed as that shock's standard deviation, while the skewness
#' itself stayed frozen at its calibrated value.
#'
#' @section Names that are deliberately passed over:
#' An entry that is neither a model parameter, nor a declared
#' shock, nor a correlation over two declared shocks, nor a skewness over one
#' declared shock, is
#' passed over here rather than raised, because the
#' builder-time guard in \code{\link{make_log_posterior}} is the layer that
#' rejects an unusable prior target, and duplicating that check here would make
#' the same mistake fail in two places with different messages. **If you are
#' calling this directly, compare \code{names(theta)} against the returned
#' names when you need to be sure nothing was dropped silently.**
#'
#' @seealso \code{\link{set_param_values}} (parameters only, strict),
#'   \code{\link{solve_steady_state}}, \code{\link{make_log_posterior}}
#' @examples
#' \donttest{
#' mod <- system.file("extdata", "models", "rbc", "rbc.mod", package = "dynhr")
#' if (nzchar(mod)) {
#'   m  <- parse_mod(mod)
#'   p  <- apply_theta_to_params(m, c(alpha = 0.33))
#'   ss <- solve_steady_state(m, params = p)
#'   ss$converged
#' }
#' }
#' @export
apply_theta_to_params <- function(model, theta, params = NULL) {
  if (is.null(params)) params <- model$param_values
  exo <- model$varexo_names %||% character(0)
  for (nm in names(theta)) {
    if (nm %in% names(params)) {
      params[nm] <- theta[nm]
    } else if (nm %in% exo) {
      ## Estimated shock std (Dynare `stderr <shock>`): inject under the shock
      ## name so .get_shock_stderr Priority 0 uses it as that shock's stderr.
      params[nm] <- theta[nm]
    } else {
      ## Estimated cross-shock correlation (Dynare `corr <a>,<b>`): inject under
      ## the CANONICAL key so .get_shock_cov Priority 0 picks it up. Passing it
      ## over (pre-0.9.4) left every consumer -- make_log_posterior,
      ## compute_irfs(params=), compute_moments(params=), the step-4 re-solve in
      ## run_posterior_estimation and .run_diagnostics_from_posterior -- using
      ## the calibrated correlation instead of the estimated one.
      pr <- .corr_pair(nm)
      sk <- .skew_shock(nm)
      if (!is.null(pr) && all(pr %in% exo)) {
        params[.corr_key(pr[1], pr[2])] <- theta[nm]
      } else if (!is.null(sk) && sk %in% exo) {
        ## Estimated per-shock skewness (Dynare `skew <shock>`): inject under
        ## the canonical key so .get_shock_skewness Priority 0 picks it up.
        ## Injecting it under the SHOCK name (pre-0.9.4) made
        ## .get_shock_stderr read the alpha draw as that shock's stderr.
        params[.skew_key(sk)] <- theta[nm]
      }
      ## else: an unknown name — left to the builder-time validation guard.
    }
  }
  params
}

## Internal alias, retained so the many existing internal call sites keep
## working. A direct binding, NOT a wrapper: this runs once per posterior
## evaluation, so an extra frame would be pure overhead, and two
## implementations could drift.
.apply_theta_to_params <- apply_theta_to_params

## Put a parameter vector into `par_names` order, by NAME.
##
## Every theta-taking closure (the make_log_posterior* family through
## .make_posterior_closure(), make_posterior_grad() and its "logpost_grad"
## companion, make_transformed_logpost() / make_transformed_grad(),
## make_loglik_contrib()) calls this ONCE at entry, so they all read theta the
## same way:
##   * names identical to `par_names`: returned untouched (the hot path);
##   * UNNAMED (NULL or all-empty names) with length(par_names) entries: taken
##     to be in `par_names` order -- how numDeriv::grad(), optim() and
##     hessian() call a function, since they strip names;
##   * named, with exactly the names of `par_names` in any order: reordered
##     into `par_names` order (a permuted theta maps by name);
##   * anything else -- an unnamed vector of the wrong length, partly empty,
##     NA or duplicated names, a name that is not in `par_names`, or a
##     `par_names` entry absent from theta -- a `dynhr_error_theta_names`.
## Before this, an unnamed theta mapped onto NOTHING: log_prior() skipped every
## row (logprior 0) and apply_theta_to_params() applied no value, so the
## closure silently returned the calibrated model's likelihood, a plausible
## but wrong objective (sw2007: -2383 instead of -875 at the mode).
## `par_names = NULL` (no prior spec to map against) returns theta unchanged.
#' @noRd
.theta_by_name <- function(theta, par_names, where = "log-posterior closure",
                           what = "theta") {
  nm <- names(theta)
  if (identical(nm, par_names) || is.null(par_names)) return(theta)
  ## A length-0 theta is the explicit "evaluate at the calibrated parameter
  ## values" call (no estimated parameter overridden; the prior contributes
  ## 0) -- deliberate and unambiguous, so it passes through.
  if (length(theta) == 0L) return(theta)
  n <- length(par_names)
  if (is.null(nm) || all(!is.na(nm) & !nzchar(nm))) {
    if (length(theta) != n)
      .dynhr_abort(sprintf(
        paste0("%s: unnamed %s has %d entries but the prior specification ",
               "has %d estimated parameters. Pass a %s named by ",
               "prior_spec$name, or an unnamed one of length %d in ",
               "prior_spec$name order."),
        where, what, length(theta), n, what, n),
        class = "dynhr_error_theta_names")
    names(theta) <- par_names
    return(theta)
  }
  bad     <- is.na(nm) | !nzchar(nm)
  dup     <- unique(nm[!bad & duplicated(nm)])
  unknown <- unique(nm[!bad & !(nm %in% par_names)])
  missing <- par_names[!(par_names %in% nm)]
  if (any(bad) || length(dup) || length(unknown) || length(missing)) {
    problems <- c(
      if (any(bad))
        sprintf("%d entr%s with an empty or NA name", sum(bad),
                if (sum(bad) == 1L) "y" else "ies"),
      if (length(dup))
        sprintf("duplicated name(s): %s", paste(dup, collapse = ", ")),
      if (length(unknown))
        sprintf("name(s) not in prior_spec$name: %s",
                paste(unknown, collapse = ", ")),
      if (length(missing))
        sprintf("estimated parameter(s) missing: %s",
                paste(missing, collapse = ", ")))
    .dynhr_abort(sprintf(
      paste0("%s: %s does not match the prior specification (%s). Pass a %s ",
             "with exactly the names in prior_spec$name (any order), or an ",
             "unnamed one of length %d in prior_spec$name order."),
      where, what, paste(problems, collapse = "; "), what, n),
      class = "dynhr_error_theta_names")
  }
  theta[par_names]
}

## Validate that every estimated prior maps to something the likelihood uses.
## Fail loudly (rather than silently dropping) when a prior name is neither a
## model parameter, nor a shock name (estimated std), nor a `corr a,b` entry.
## This closes the P0 silent-drop class: an estimated quantity that the
## likelihood cannot apply must error at builder time, not be ignored.
.validate_prior_targets <- function(model, prior_spec, where = "make_log_posterior") {
  if (is.null(prior_spec) || is.null(prior_spec$name)) return(invisible(NULL))
  pn  <- names(model$param_values) %||% character(0)
  exo <- model$varexo_names %||% character(0)
  ## A correlation target must resolve to TWO DISTINCT DECLARED shocks. The
  ## pre-0.9.4 test (any name containing a comma or a space) let a typo'd or
  ## undeclared shock through to a Sigma_e assembly that silently ignored it.
  is_corr <- vapply(prior_spec$name, function(nm) {
    pr <- .corr_pair(nm)
    !is.null(pr) && all(pr %in% exo) && pr[1] != pr[2]
  }, logical(1), USE.NAMES = FALSE)
  ## A `skew <shock>` target must name a DECLARED shock, for the same reason.
  is_skew <- vapply(prior_spec$name, function(nm) {
    sh <- .skew_shock(nm)
    !is.null(sh) && sh %in% exo
  }, logical(1), USE.NAMES = FALSE)
  unknown <- prior_spec$name[!(prior_spec$name %in% pn) &
                               !(prior_spec$name %in% exo) &
                               !is_corr & !is_skew]
  if (length(unknown) > 0L) {
    stop(sprintf(
      paste0("%s: %d estimated prior(s) are not connected to the likelihood ",
             "(not a model parameter, an exogenous shock std, a correlation, ",
             "or a shock skewness): ",
             "%s. A `stderr <shock>` prior must name a declared shock; a ",
             "structural prior must name a declared parameter. Fix the ",
             "estimated_params block or rename the prior."),
      where, length(unknown), paste(unknown, collapse = ", ")),
      call. = FALSE)
  }
  invisible(NULL)
}

## Shared solve pipeline: theta -> (dr, params) or NULL on infeasibility.
##
## Factored out of make_log_posterior's gaussian-path closure so that
## make_loglik_contrib() (R/posterior.R) can reuse the EXACT same
## steady-state-solve -> BK-check -> stationarity-guard pipeline rather than
## re-deriving a subtly different one (the source of the make_posterior vs
## hand-rolled-pipeline loglik discrepancy on nk_small this closes).
##
## `state` is a mutable environment holding the per-closure warm-start cache
## (`state$ss_warm`), so repeated calls across theta draws keep warm-starting
## the steady-state solve exactly like make_log_posterior does.
##
## @param model, compiled, sys_cache As in make_log_posterior.
## @param theta      Named numeric draw.
## @param state      environment with a `ss_warm` field (mutable cache).
## @param shock_scale No longer consulted: a unit-root draw with a
##   heteroskedastic shock_scale is filterable (kalman_filter runs the exact
##   diffuse phase on the sequential filter), so -- exactly like
##   make_log_posterior's guard -- only the stationary init rejects it. Kept
##   so the diagnostics call sites that pass it need no change.
## @param lik_init   As in kalman_filter(); used only to resolve which init
##   would be "in force" for the stationarity guard (mirrors
##   make_log_posterior's resolution so the SAME draws are rejected).
## @return list(dr = <decision rules>, params = <params>) on success, or
##   NULL on infeasibility (BK violation or unit root under a stationary
##   init).
.solve_dr_for_theta <- function(model, compiled, sys_cache, theta, state,
                                lik_init = "auto", shock_scale = NULL) {
  params <- .apply_theta_to_params(model, theta)

  ss_result <- solve_steady_state(model, compiled, params,
                                  y0 = state$ss_warm, verbose = FALSE)
  if (is.null(ss_result) || !isTRUE(ss_result$converged)) {
    ## Retry once from the cold initval-based guess before declaring
    ## infeasible (mirrors make_log_posterior's warm-start retry).
    if (!is.null(state$ss_warm))
      ss_result <- solve_steady_state(model, compiled, params,
                                      verbose = FALSE)
    if (is.null(ss_result) || !isTRUE(ss_result$converged)) {
      state$ss_warm <- NULL
      return(NULL)
    }
  }
  state$ss_warm <- ss_result$ss

  ## Re-derive any steady_state_model-computed parameter.
  params <- ss_result$params %||% params
  sys <- extract_system_matrices_fast(sys_cache, ss_result$ss, params)
  dr  <- .solve_from_system(sys, model, compiled, ss_result$ss, params, FALSE,
                            qz_fail = "null")
  if (is.null(dr) || !isTRUE(dr$bk_satisfied)) return(NULL)
  ## Balanced growth (R/balanced-growth.R): the steady state above re-solved
  ## the path at this theta; carry it on the dr as the posterior closure does.
  if (!is.null(ss_result$growth)) dr$growth <- ss_result$growth

  ## Stationarity guard identical to make_log_posterior's gaussian path.
  spectral_radius <- .posterior_spectral_radius(dr)
  init_in_force <- if (identical(lik_init, "auto"))
    (if (spectral_radius > 1 - 1e-6) "diffuse" else "stationary")
  else lik_init
  if (spectral_radius >= 1 - .UNIT_ROOT_MARGIN &&
      identical(init_in_force, "stationary")) {
    return(NULL)
  }

  list(dr = dr, params = params)
}

## ---------------------------------------------------------------------------
## .mod blocks a direct make_log_posterior() call does not apply
## ---------------------------------------------------------------------------
## The spec runner applies a model's filter_tunes / heteroskedastic_shocks
## (as me_extra / shock_scale), stochastic_volatility (likelihood "sv_rbpf")
## and mcp constraints (the OBC filters); the functional constructors apply
## only their arguments. `.mod_blocks_state$obc_off` is set by the runner while
## a spec disables OBC on purpose (likelihood$obc = FALSE).
.mod_blocks_state <- new.env(parent = emptyenv())
.mod_blocks_state$obc_off <- FALSE

## The blocks of `model` a posterior built with these arguments leaves out.
.mod_blocks_unapplied <- function(model, likelihood, me_extra, shock_scale) {
  n_rows <- function(x, slot) {
    df <- if (is.data.frame(x)) x else if (is.list(x)) x[[slot]]
    if (is.data.frame(df)) nrow(df) else 0L
  }
  out <- character(0)
  ## (the TPF and Whittle likelihoods refuse filter_tunes outright)
  if (n_rows(model$filter_tunes, "tunes") > 0L && is.null(me_extra) &&
      !likelihood %in% c("tpf", "whittle"))
    out <- c(out, "filter_tunes")
  if (n_rows(model$heteroskedastic_shocks, "scales") > 0L && is.null(shock_scale))
    out <- c(out, "heteroskedastic_shocks")
  if (n_rows(model$stochastic_volatility, "sv") > 0L &&
      !identical(likelihood, "sv_rbpf"))
    out <- c(out, "stochastic_volatility")
  if (!likelihood %in% c("ppf", "copf") && !isTRUE(.mod_blocks_state$obc_off) &&
      .spec_has_mcp(model))
    out <- c(out, "mcp (occasionally-binding) constraints")
  out
}

.warn_mod_blocks_ignored <- function(model, likelihood, me_extra, shock_scale,
                                     where) {
  miss <- .mod_blocks_unapplied(model, likelihood, me_extra, shock_scale)
  if (!length(miss)) return(invisible(character(0)))
  .dynhr_warn(where, ": the model carries ", paste(miss, collapse = ", "),
              " from its .mod file, which this call does NOT apply: the ",
              "posterior is evaluated without ",
              if (length(miss) > 1L) "them" else "it", ". run_estimation() / ",
              "run_mode_finding() / run_full_estimation() apply every block; ",
              "here pass them explicitly (me_extra = for filter_tunes, ",
              "shock_scale = for heteroskedastic_shocks, likelihood = ",
              "\"sv_rbpf\" for stochastic_volatility, the OBC constructors ",
              "(make_log_posterior_obc_pkf(), or likelihood = \"ppf\" / ",
              "\"copf\") for mcp constraints).",
              class = "dynhr_warning_mod_blocks_ignored")
  invisible(miss)
}

## theta is applied to every regime (the convention at the ms_struct branch of
## make_log_posterior()), so a regime's own value of an ESTIMATED parameter is
## replaced and that parameter does not switch. Say so once, when the target is
## built.
.warn_ms_estimated_switching <- function(model, prior_spec, pbr) {
  if (!NROW(prior_spec)) return(invisible(NULL))
  differs <- function(x) Filter(function(nm)
    length(unique(lapply(x, function(p) unname(p[nm])))) > 1L,
    unique(unlist(lapply(x, names))))
  ## (any one theta: a replaced name ends up equal across regimes)
  theta <- stats::setNames(rep(0.5, nrow(prior_spec)), prior_spec$name)
  applied <- lapply(pbr, function(p) .apply_theta_to_params(model, theta, p))
  lost <- setdiff(differs(pbr), differs(applied))
  if (length(lost))
    .dynhr_warn(
      "make_log_posterior: ms_struct_spec gives ", paste(lost, collapse = ", "),
      " a different value in each regime, but it is also estimated. Every ",
      "draw replaces all regimes' values, so it does NOT switch. To keep it ",
      "switching, take it out of estimated_params (or the prior).",
      class = "dynhr_warning_ms_estimated_switching")
  invisible(NULL)
}

## The PSKF factories' system-prior contract: a system_prior_spec(), or a list
## of function(dr, params).
.pskf_system_priors_ok <- function(x)
  is.null(x) || inherits(x, "system_prior_spec") ||
    (is.list(x) && all(vapply(x, is.function, logical(1))))

## Keys of tpf_options / obc_options read by the sampler stage's loglik-SD
## preflight (.est_pmcmc_preflight()), not by the filter.
.tpf_preflight_keys <- c("pmcmc_preflight_K", "pmcmc_preflight_skip")

## obc_options -> the particle-filter factory's arguments. n_particles and
## N_particles are spellings of N; a key the factory does not take is an error.
.obc_options_args <- function(opts, where) {
  if (!length(opts)) return(list())
  bad <- function(...)
    .dynhr_abort(where, ...,
                 class = c("dynhr_error_unknown_argument",
                           "dynhr_error_spec_invalid"))
  nm <- names(opts)
  if (is.null(nm) || any(!nzchar(nm))) bad(": every entry must be named.")
  nm[nm %in% c("n_particles", "N_particles")] <- "N"
  if (anyDuplicated(nm)) bad(": the particle count (or a key) is set twice.")
  names(opts) <- nm
  ok <- c("specs", "N", "proposal", "regime_guess", "seed")
  off <- setdiff(nm, c(ok, .tpf_preflight_keys))
  if (length(off))
    bad(" has ", paste0("`", off, "`", collapse = ", "), ", which the ",
        "particle filter does not take; it takes ",
        paste(c(ok, .tpf_preflight_keys), collapse = ", "), ".")
  opts[intersect(nm, ok)]
}

## The `...` names make_log_posterior() forwards, per likelihood. Every other branch ignores `...`, so an argument meant for
## another likelihood (make_posterior(order = 99L) with the Gaussian one) or a typo
## used to be dropped without a word. tpf / cumulant forward `...` to their
## factory, so their names are read off its formals.
.mlp_dots_by_likelihood <- function() {
  fixed <- c("model", "data", "prior_spec", "obs_vars", "compiled",
             "me_variance", "system_priors", "power", "...")
  ppf <- c("specs", "N", "proposal", "regime_guess", "seed")
  list(
    gaussian  = character(0),
    student_t = character(0),
    pruned    = character(0),
    whittle   = "debias",
    pskf      = c("cut_tol", "max_q", "pskf_cdf"),
    ## `order` / `h` are read from `...` by the cumulant factory itself
    cumulant  = c(setdiff(names(formals(make_log_posterior_cumulant)), fixed),
                  "order", "h"),
    ## cpm_rho_u is a routing signal the tpf branch strips before dispatch
    tpf       = c(setdiff(names(formals(make_log_posterior_tpf)), fixed),
                  "cpm_rho_u"),
    sv_rbpf   = c("n_particles", "seed", "stochastic_volatility"),
    global_pf = c("n_particles", "poly_degree", "n_quad", "n_nodes",
                  "state_domain", "solve_tol", "solve_max_iter", "ess_frac",
                  "seed"),
    ppf       = ppf,
    copf      = ppf)
}

## The reason a FORCED Kalman recursion cannot run on this problem, or NULL.
## The one home of the Chandrasekhar scope rule for closures that fix the
## method at construction (kalman_filter() refuses the same cases at call
## time, with its own message): the increment recursion needs a
## time-invariant observation equation, a complete panel and the Lyapunov P0.
#' @noRd
.kf_forced_method_refusal <- function(method, data, me_extra, shock_scale,
                                      lik_init) {
  ## lik_init = "fixed_unknown" runs its own per-step multivariate recursion
  ## (kalman_filter() refuses the sequential and increment ones with it).
  if (identical(lik_init, "fixed_unknown") &&
      method %in% c("chandrasekhar", "univariate", "univariate_ss"))
    return(paste0("lik_init = \"fixed_unknown\" runs its own multivariate ",
                  "per-step recursion"))
  if (!identical(method, "chandrasekhar")) return(NULL)
  if (anyNA(data))
    return("the data has missing observations")
  if (!is.null(me_extra) && any(me_extra != 0))
    return("me_extra is nonzero (time-varying measurement-error variances)")
  if (!is.null(shock_scale) && !all(shock_scale == 1))
    return("shock_scale is not all ones (time-varying shock variances)")
  if (lik_init %in% c("diffuse", "kappa"))
    return(paste0("lik_init = \"", lik_init, "\" (the recursion is ",
                  "initialised from the Lyapunov P0)"))
  NULL
}

## Validate make_log_posterior()'s `filter_method` (see its documentation).
#' @noRd
.mlp_check_filter_method <- function(filter_method, likelihood, data,
                                     me_extra, shock_scale, lik_init,
                                     ms = FALSE) {
  choices <- .KF_METHOD_CHOICES
  if (!is.character(filter_method) || length(filter_method) != 1L ||
        is.na(filter_method) || !filter_method %in% choices)
    .dynhr_abort(
      "make_log_posterior: `filter_method` must be one of ",
      paste0("\"", choices, "\"", collapse = ", "), "; got ",
      if (is.character(filter_method) && length(filter_method) == 1L)
        paste0("\"", filter_method, "\"") else "a non-scalar value", ".",
      class = "dynhr_error_filter_method")
  if (identical(filter_method, "auto")) return(invisible(NULL))
  if (!identical(likelihood, "gaussian") || isTRUE(ms))
    .dynhr_abort(
      "make_log_posterior: `filter_method = \"", filter_method, "\"` does ",
      "not apply to ",
      if (isTRUE(ms)) "a Markov-switching spec (it runs the Kim filter)"
      else paste0("likelihood = \"", likelihood, "\" (it has no Kalman ",
                  "filter value path)"), ". Leave it at \"auto\".",
      class = "dynhr_error_inapplicable_argument")
  why <- .kf_forced_method_refusal(filter_method, data, me_extra, shock_scale,
                                   lik_init)
  if (!is.null(why))
    .dynhr_abort(
      "make_log_posterior: `filter_method = \"", filter_method, "\"` cannot ",
      "run here: ", why, ". Use \"auto\", \"standard\" or \"univariate\".",
      class = "dynhr_error_filter_method_incompatible")
  invisible(NULL)
}

## Validate `lik_init` at BUILD time. The per-draw filter call sits inside a
## tryCatch that turns an error into a rejected draw, so a typo -- or a
## combination the filter refuses -- would otherwise be a silent -Inf
## posterior. "fixed_unknown" (IRIS's initialisation, R/kalman-fixed-unknown.R)
## is a Gaussian Kalman-filter initialisation only.
.LIK_INIT_CHOICES <- c("auto", "stationary", "diffuse", "kappa",
                       "fixed_unknown")
.mlp_check_lik_init <- function(lik_init, likelihood, ms = FALSE,
                                model = NULL, where = "make_log_posterior") {
  if (!likelihood %in% c("gaussian", "student_t")) return(invisible(NULL))
  if (!is.character(lik_init) || length(lik_init) != 1L || is.na(lik_init) ||
        !lik_init %in% .LIK_INIT_CHOICES)
    .dynhr_abort(
      where, ": `lik_init` must be one of ",
      paste0("\"", .LIK_INIT_CHOICES, "\"", collapse = ", "), ".",
      class = "dynhr_error_bad_argument")
  if (identical(likelihood, "student_t") && identical(lik_init, "diffuse"))
    .dynhr_abort(
      where, ": likelihood = \"student_t\" has no exact-diffuse ",
      "initialisation. Use lik_init = \"auto\" or \"kappa\" for a model with ",
      "unit roots.", class = "dynhr_error_inapplicable_argument")
  if (!identical(lik_init, "fixed_unknown")) return(invisible(NULL))
  why <- c(if (!identical(likelihood, "gaussian"))
             paste0("likelihood = \"", likelihood, "\""),
           if (isTRUE(ms)) "a Markov-switching spec (the Kim filter)",
           if (!is.null(model) && !is.null(model$obs_aggregation))
             "model$obs_aggregation (mixed frequency)")
  if (length(why))
    .dynhr_abort(
      where, ": lik_init = \"fixed_unknown\" is implemented by the Gaussian ",
      "Kalman filter only and cannot be combined with ",
      paste(why, collapse = " or "), ".",
      class = "dynhr_error_fixed_unknown_unsupported")
  invisible(NULL)
}

## Time-indexed estimation inputs -> T x n (rows = periods), via the one
## orientation rule (.kf_time_in -> R/time-orientation.R). Resolved ONCE, at
## build time: inside the per-draw closures a kalman_filter() refusal would
## be caught and scored as loglik = -Inf for every draw.
.mlp_orient_inputs <- function(data, me_extra, shock_scale, obs_vars, model,
                               caller) {
  data <- .kf_time_in(data, obs_vars, "data", caller)
  n_T <- nrow(data)
  if (!is.null(me_extra))
    me_extra <- .kf_time_in(me_extra, obs_vars, "me_extra", caller,
                            n_periods = n_T)
  if (!is.null(shock_scale))
    shock_scale <- .kf_time_in(shock_scale,
                               model$varexo_names %||% model$exo_names,
                               "shock_scale", caller, n_periods = n_T)
  ## Row labels (dates) carry nothing once the columns are matched; dropping
  ## them keeps every per-draw kalman_filter() call on .kf_time_in()'s fast
  ## path (T x n, columns named exactly as expected, no row names).
  drop_rn <- function(x) { if (!is.null(x)) rownames(x) <- NULL; x }
  list(data = drop_rn(data), me_extra = drop_rn(me_extra),
       shock_scale = drop_rn(shock_scale))
}

## Validate `singular_obs` (see kalman_filter()).
#' @noRd
.mlp_check_singular_obs <- function(singular_obs, where = "make_log_posterior") {
  if (!is.character(singular_obs) || length(singular_obs) != 1L ||
        is.na(singular_obs) || !singular_obs %in% c("reject", "skip"))
    .dynhr_abort(
      where, ": `singular_obs` must be \"reject\" or \"skip\".",
      class = "dynhr_error_singular_obs")
  invisible(NULL)
}

## Check make_log_posterior()'s `...` names and the likelihood-specific
## formals against the chosen likelihood. A `...` name no likelihood takes is
## a classed error (dynhr_error_unknown_argument); one another likelihood
## takes, or a likelihood-specific formal set away from its default, does not
## apply here and draws a once-per-run classed warning
## (dynhr_warning_inapplicable_argument). Values are the RESOLVED ones (after
## a ctx is unpacked), so a formal at its default never warns.
.mlp_check_arguments <- function(likelihood, dot_names, freq_band,
                                 pruned_order, student_df, lik_init,
                                 infeasible_penalty = NULL,
                                 singular_obs = "reject") {
  by_lik <- .mlp_dots_by_likelihood()
  ## `verbose` is the package-wide convention (~300 signatures take it); the
  ## constructor has nothing to report, so it is accepted and ignored.
  dot_names <- setdiff(dot_names[!is.na(dot_names) & nzchar(dot_names)],
                       "verbose")
  unknown <- setdiff(dot_names, unlist(by_lik, use.names = FALSE))
  if (length(unknown))
    .dynhr_abort(
      "make_log_posterior: unknown argument", if (length(unknown) > 1L) "s",
      " ", paste0("`", unknown, "`", collapse = ", "), " in `...`: no ",
      "likelihood takes ", if (length(unknown) > 1L) "them" else "it", ". ",
      "likelihood = \"", likelihood, "\" takes ",
      if (length(by_lik[[likelihood]]))
        paste0("`", by_lik[[likelihood]], "`", collapse = ", ")
      else "no further arguments", " through `...`.",
      class = "dynhr_error_unknown_argument")
  inapplicable <- setdiff(dot_names, by_lik[[likelihood]])
  if (!identical(likelihood, "whittle") && !is.null(freq_band) &&
        !isTRUE(all.equal(as.numeric(freq_band), c(0, pi))))
    inapplicable <- c(inapplicable, "freq_band")
  if (!likelihood %in% c("pruned", "tpf") && !is.null(pruned_order) &&
        !identical(as.integer(pruned_order), 2L))
    inapplicable <- c(inapplicable, "pruned_order")
  if (!identical(likelihood, "student_t") && !is.null(student_df))
    inapplicable <- c(inapplicable, "student_df")
  if (!likelihood %in% c("gaussian", "student_t") && !is.null(lik_init) &&
        !identical(lik_init, "auto"))
    inapplicable <- c(inapplicable, "lik_init")
  if (!identical(likelihood, "gaussian") && !is.null(infeasible_penalty))
    inapplicable <- c(inapplicable, "infeasible_penalty")
  if (!identical(likelihood, "gaussian") && identical(singular_obs, "skip"))
    inapplicable <- c(inapplicable, "singular_obs")
  for (a in inapplicable) {
    takes <- names(by_lik)[vapply(by_lik, function(v) a %in% v, logical(1))]
    if (!length(takes))
      takes <- switch(a, freq_band = "whittle",
                      pruned_order = c("pruned", "tpf"),
                      student_df = "student_t",
                      lik_init = c("gaussian", "student_t"),
                      infeasible_penalty = "gaussian",
                      singular_obs = "gaussian")
    .dynhr_warn(
      "make_log_posterior: `", a, "` does not apply to likelihood = \"",
      likelihood, "\" and is ignored (it is used by likelihood = ",
      paste0("\"", takes, "\"", collapse = " / "), ").",
      once = TRUE, key = paste0("mlp_inapplicable_", likelihood, "_", a),
      class = "dynhr_warning_inapplicable_argument")
  }
  invisible(NULL)
}

#' Create a cached log-posterior evaluator for MCMC
#'
#' Call this ONCE before MCMC. Returns a closure that evaluates the
#' log-posterior for any parameter vector theta, using pre-cached
#' system structure to avoid repeated compilation.
#'
#' @param model       dynhr_mod (from parse_mod())
#' @param data        Observation matrix, \code{T x n_obs} (rows are
#'   periods), columns = obs_vars. Oriented once, at build time, by the rule
#'   \code{\link{kalman_filter}} documents for its \code{data} (names decide;
#'   an unnamed \code{n_obs x T} or square sample is refused).
#' @param prior_spec  Prior specification data.frame (from extract_prior_spec())
#' @param obs_vars    Character vector of observed variable names
#' @param compiled    dynhr_compiled (from compile_model())
#' @param me_variance Measurement error variance (default 0). Use 0 for
#'   exactly-identified models (n_obs == n_shocks); HH = DD*Sigma_e*DD'
#'   already regularises F_t. Set > 0 for stochastically-singular models.
#'   A scalar applies to every observable; with \code{likelihood = "gaussian"}
#'   (no Markov switching) or \code{"pskf"} it may also be one variance per
#'   observable (named, or in \code{obs_vars} order), giving
#'   \eqn{H = diag(me)}. The other likelihoods refuse a non-constant vector
#'   with an error of class \code{dynhr_error_me_variance_vector}.
#' @param likelihood  Likelihood type: \code{"gaussian"} (Kalman filter,
#'   default), \code{"cumulant"} (cumulant-matching, Mutschler 2015),
#'   \code{"whittle"} (frequency-domain Whittle likelihood), or
#'   \code{"pskf"} (Pruned Skewed Kalman Filter for skew-normal shocks).
#'   The cumulant likelihood works with any perturbation order >= 1;
#'   orders >= 2 provide skewness/kurtosis content.
#'   The Whittle likelihood requires a stationary, complete (no NA) panel;
#'   it supports band-restricted estimation via \code{freq_band}.
#'   The PSKF uses the CSN state-space recursion; set \code{skew} in the
#'   shocks block (or \code{estimated_params}) to specify shock shapes.
#'   \strong{Skewed-shock convention (one rule package-wide, since
#'   0.9.4.78):} the shock covariance \eqn{\Sigma_e} -- \code{stderr},
#'   \code{var}, \code{corr}, estimated \code{stderr} / \code{corr} and
#'   their priors -- is the TRUE covariance of the shocks; the shocks are
#'   mean-zero; \code{skew} alpha sets only the shape (skew-normal,
#'   \eqn{\delta = \alpha/\sqrt{1+\alpha^2}}, scale
#'   \eqn{\omega = \sigma/\sqrt{1 - 2\delta^2/\pi}}). The simulators,
#'   the PSKF (orders 1 and 2), the order-2/3 risk terms and the order-3
#'   third moment all use it. (Before 0.9.4.78 the PSKF and the simulators
#'   read \code{stderr} as the skew-normal scale \eqn{\omega}, so a
#'   \code{stderr} estimate under skewness was \eqn{\omega}, not the
#'   shock's standard deviation.) A skewed shock correlated with others is
#'   supported; a covariance that no skew-normal law with those alphas can
#'   attain is refused (class \code{dynhr_error_skew_cov_unattainable}).
#' @param lik_init    Kalman filter \code{P0} initialization, forwarded to
#'   \code{\link{kalman_filter}} on the \code{likelihood = "gaussian"} path
#'   (default \code{"auto"}: stationary models use the Lyapunov \code{P0};
#'   unit-root models use the exact diffuse initialization). See
#'   \code{\link{kalman_filter}} for \code{"stationary"}, \code{"diffuse"},
#'   \code{"kappa"} and \code{"fixed_unknown"} (IRIS's default: the
#'   unit-root level is a fixed unknown estimated by GLS and concentrated out
#'   of the likelihood; Gaussian, non-Markov-switching, non-mixed-frequency
#'   only -- other combinations are refused at build time with class
#'   \code{dynhr_error_fixed_unknown_unsupported}; its gradient is finite
#'   differences, as for \code{"kappa"}). An unknown value is an error at
#'   build time. Ignored when \code{likelihood = "cumulant"} or
#'   \code{likelihood = "whittle"}.
#' @param filter_method Kalman filter recursion for the value path of
#'   \code{likelihood = "gaussian"}: one of the \code{method} choices of
#'   \code{\link{kalman_filter}} (default \code{"auto"}). Inside the
#'   posterior \code{"auto"} may take the Chandrasekhar recursion on models
#'   where it is measured faster than the standard filter (the posterior never
#'   reads \code{final_cov}, which that recursion does not form), and a draw on
#'   which it fails is re-run on the standard filter; the two agree to
#'   round-off. The Chandrasekhar increments are not re-formed from \eqn{P},
#'   so round-off can accumulate: on a 37-state, 20-observable model with as
#'   many shocks as observables (no measurement error) its loglik was up to
#'   6e-4 from the exact Riccati value on 20 periods and 2e-5 on 132 (the
#'   standard filter 5e-9), while agreeing to 1e-12 at that model's mode.
#'   A forced choice that cannot run on this model or data
#'   (\code{"chandrasekhar"} with missing observations, nonzero
#'   \code{me_extra}, a non-trivial \code{shock_scale}, or a diffuse
#'   \code{lik_init}) is refused when the closure is built, with class
#'   \code{dynhr_error_filter_method_incompatible}; an unknown value has class
#'   \code{dynhr_error_filter_method}; a value other than \code{"auto"} for a
#'   likelihood with no Kalman filter value path (or with a Markov-switching
#'   spec) is a \code{dynhr_error_inapplicable_argument}. The closure's
#'   \code{attr(, "filter_method")} environment (read with
#'   \code{as.list()}) holds \code{requested}, \code{resolved} (the method of
#'   the first successful evaluation) and \code{n_filter_fallback} (draws
#'   re-run on the standard filter). The exact gradient
#'   (\code{\link{make_posterior_grad}}) runs its own kernels:
#'   \code{filter_method} governs the value path only.
#' @param freq_band   Numeric(2) \code{c(lo, hi)} in radians (only used when
#'   \code{likelihood = "whittle"}). Restricts the Whittle sum to Fourier
#'   frequencies in \code{(lo, hi]}. Default \code{c(0, pi)} uses all
#'   frequencies. See \code{\link{whittle_business_cycle_band}}.
#' @param power        Power-posterior (generalised-Bayes) tempering exponent
#'   \eqn{\zeta \in (0, 1]}. The returned log-posterior is
#'   \eqn{\log p(\theta) + \zeta \cdot \log L(\theta)}: setting
#'   \eqn{\zeta < 1} down-weights a (potentially misspecified) likelihood and
#'   widens the posterior in a calibration-consistent way (Bissiri, Holmes &
#'   Walker 2016, JRSS-B; Grünwald SafeBayes). Default \code{1} is
#'   bit-identical to the untempered posterior. The \code{$loglik} field in
#'   the returned list always carries the \emph{raw} (untempered) log-likelihood
#'   so that SMC tempering, marginal-likelihood estimates, and other callers that
#'   need the true likelihood are unaffected. Only \code{$logpost} is tempered.
#'   Can also be set globally via
#'   \code{dynhr_set_options(power_posterior = 0.5)}; the explicit argument
#'   wins over the option. Applies to EVERY \code{likelihood} -- it is
#'   forwarded to each likelihood's factory, which resolves it once at build
#'   time, so the exponent is a fixed property of the returned closure and
#'   cannot drift mid-run if some other code changes the option.
#' @param pruned_order For \code{likelihood = "pruned"} or \code{"tpf"}: the
#'   perturbation order
#'   of the AFVRR pruned state space, \code{2L} (default) or \code{3L}. Order 3
#'   uses \code{pruned_ss_loglik3} (skewness/kurtosis content via the cubic
#'   augmented state). Ignored for other likelihoods.
#' @param ...         Additional arguments passed to the cumulant likelihood
#'   constructor when \code{likelihood = "cumulant"} (e.g. \code{order},
#'   \code{cumulant_orders}, \code{cumulant_weight}), or to
#'   \code{make_log_posterior_tpf} when \code{likelihood = "tpf"} (e.g.
#'   \code{n_particles}, \code{ess_target}, \code{n_mh}, \code{seed}); the
#'   Whittle likelihood takes \code{debias}, the PSKF \code{cut_tol},
#'   \code{max_q} and \code{pskf_cdf}, and the particle likelihoods their
#'   filter settings. A name that no likelihood takes is an error of class
#'   \code{dynhr_error_unknown_argument}. A name that another likelihood takes
#'   (e.g. \code{order} with \code{likelihood = "gaussian"}), and
#'   \code{freq_band}, \code{pruned_order}, \code{student_df} or
#'   \code{lik_init} set away from their defaults for a likelihood that does
#'   not use them, is ignored with a warning of class
#'   \code{dynhr_warning_inapplicable_argument}.
#' @param singular_obs Policy for an \emph{informative singular observation}:
#'   an observation component the univariate Kalman filter would skip because
#'   its forecast variance is at most \code{kalman_tol}, while its innovation
#'   is NOT negligible (the data lie outside the model's support).
#'   \code{"reject"} (default) makes the log-likelihood \code{-Inf} whenever
#'   \code{kalman_filter()$diagnostics$n_dropped_informative > 0}, so an
#'   optimiser or sampler is never rewarded for a degenerate parameter draw
#'   and the support status does not depend on observable order.
#'   \code{"skip"} restores the Dynare convention (the component is ignored, a
#'   finite value is returned with a
#'   \code{dynhr_warning_dropped_observations}). Non-informative drops (exact
#'   redundant duplicates, round-off innovations) are allowed under both.
#'   Applies to \code{likelihood = "gaussian"}; recorded on the closure as
#'   \code{attr(, "filter_method")$singular_obs}. Invalid values have class
#'   \code{dynhr_error_singular_obs}.
#' @param me_extra Optional \code{T x n_obs} matrix of ADDITIONAL per-period
#'   measurement-error variance, added on top of \code{me_variance}. Rows are
#'   periods and columns are observables (by name, or in \code{obs_vars}
#'   order when unnamed), so a column swap is a different model -- see the
#'   multi-value testing note in \code{CLAUDE.md}. Oriented by the same rule
#'   as \code{data} (see \code{\link{kalman_filter}}).
#' @param shock_scale Optional \code{T x n_exo} matrix of KNOWN per-period
#'   shock standard-deviation scale factors (the deterministic-volatility
#'   path). Rows are periods; columns are shocks (by name, or in declaration
#'   order when unnamed).
#' @param system_priors Optional \code{system_prior_spec} object placing priors
#'   on model-implied quantities (moments, IRF features) rather than on
#'   parameters directly; its log-density is added to the parameter prior.
#' @param infeasible_penalty Optional soft penalty replacing the hard
#'   \code{-Inf} returned where the model cannot be solved, which lets
#'   gradient-based samplers see a slope out of an infeasible region instead of
#'   a cliff. \code{NULL} (default) is OFF and byte-identical to the
#'   unpenalised behaviour. A single number is taken as
#'   \code{list(scale = x, floor = -1e6)}; a list must supply \code{scale} and
#'   may supply \code{floor}.
#' @param ctx Optional \code{\link{estimation_context}} bundling
#'   \code{me_variance}, \code{likelihood}, \code{lik_init},
#'   \code{filter_method}, \code{me_extra},
#'   \code{shock_scale}, \code{freq_band}, \code{system_priors},
#'   \code{infeasible_penalty} and the Markov-switching specs. **When supplied,
#'   its fields OVERRIDE the individual arguments silently**, so pass a context
#'   or the individual arguments, not both.
#' @param student_df Finite scalar > 2: degrees of freedom for
#'   \code{likelihood = "student_t"}. Ignored by the other likelihoods.
#'
#' @return A closure \code{function(theta)} returning
#'   \code{list(logpost, loglik, logprior)}, where \code{theta} is the named
#'   vector of ESTIMATED parameters described by \code{prior_spec}.
#'   \code{theta} is read by name, in any order. An UNNAMED \code{theta} of
#'   length \code{nrow(prior_spec)} is taken in \code{prior_spec$name} order
#'   (how \code{numDeriv::grad()} and \code{optim()} call a function); an
#'   unnamed \code{theta} of another length, or a named one whose names are
#'   not exactly \code{prior_spec$name}, is an error of class
#'   \code{dynhr_error_theta_names}.
#'
#'   The closure carries \code{attr(, "cache_stats")}, an environment (read
#'   with \code{as.list()}) counting \code{n_calls} (evaluations),
#'   \code{n_struct_hit} (draws that reused the cached steady state and
#'   decision rule because only covariance-side parameters moved) and
#'   \code{n_struct_miss} (draws that re-solved them while the cache was
#'   active). The counts never change a result.
#'
#'   The closure captures a compiled model, so it holds external pointers and
#'   **does not survive \code{saveRDS}/\code{readRDS} or transport to a worker
#'   process**. Rebuild it in the target session by calling this function again
#'   with the same arguments rather than serialising the closure.
#'
#' @section .mod blocks:
#' This constructor applies only its arguments. A model whose \code{.mod}
#' carries a \code{filter_tunes} or \code{heteroskedastic_shocks} block
#' (applied here only through \code{me_extra} / \code{shock_scale}), a
#' \code{stochastic_volatility} block (applied only by
#' \code{likelihood = "sv_rbpf"}) or \code{mcp} occasionally-binding
#' constraints (the OBC filters; \code{likelihood = "ppf"} / \code{"copf"}
#' here) is evaluated WITHOUT the blocks the call does not apply, and a
#' warning of class \code{dynhr_warning_mod_blocks_ignored} names them. The
#' spec runner (\code{\link{run_estimation}}, \code{\link{run_mode_finding}},
#' \code{\link{run_full_estimation}}) applies every block. The same holds for
#' \code{\link{make_posterior}} and \code{\link{dm_posterior}}, which call
#' this constructor.
#'
#' @section Whittle \code{debias}:
#' \code{likelihood = "whittle"} takes \code{debias} through \code{...} (in an
#' estimation spec: \code{likelihood_spec("whittle", extra = list(debias =
#' TRUE))}). \code{debias = FALSE} (the default; it was \code{TRUE} through
#' 0.9.4.77) is the
#' standard Whittle likelihood, built on the model spectral density
#' \eqn{f(\omega_j)}. \code{debias = TRUE} is the debiased Whittle likelihood
#' of Sykulski, Olhede, Guillaumin, Lilly and Early (2019, Biometrika), which
#' replaces \eqn{f(\omega_j)} by the expected periodogram
#' \eqn{E_\theta[I(\omega_j)]} (a Hermitian matrix for two or more
#' observables). The analytic gradient (\code{\link{make_posterior_grad}}) and
#' every estimation path use the setting of the posterior they differentiate.
#'
#' Measured against the exact Gaussian log-likelihood (expected values under
#' the true parameters, block-Toeplitz covariance of the demeaned sample):
#' \itemize{
#'   \item Standard: an O(1)-nat error that does not grow with \eqn{T}; its
#'     expected maximiser carries the O(1/T) Whittle bias (rbc2shock with
#'     observables \code{c}, \code{y}: +0.015 in \code{rho_a} at
#'     \eqn{T = 100}); posterior sd of \code{rho_a} 1.3x too small at
#'     \eqn{T = 100} and \eqn{200} against the Monte Carlo sd of its estimator.
#'   \item Debiased: the expected maximiser is exactly the true value, but with
#'     two or more persistent / strongly co-moving observables the error at
#'     distant parameter vectors GROWS with \eqn{T} (rbc2shock: loglik
#'     difference to \code{(rho_a, rho_b) = (0.8, 0.97)} understated by
#'     12-23\% at \eqn{T = 200}-\eqn{2000}, standard within 3.4\%; a bivariate
#'     VAR with shock correlation 0.999 loses 84-98\%) and the posterior is
#'     too narrow (sd of \code{rho_a} 2.8x too small at \eqn{T = 100}, 1.9x
#'     at \eqn{T = 200}).
#'   \item Debiasing was the better of the two in these measured cases: a bivariate VAR(1) with
#'     uncorrelated shocks at short \eqn{T} (difference error -6.7\% vs -22.7\%
#'     at \eqn{T = 100}), the univariate rbc2shock \code{c} (+3.6\% vs
#'     -26\% at \eqn{T = 100}), and near the true value (rbc2shock, a vector
#'     about one posterior sd away: within 5\% where standard is off by
#'     48-98\% at \eqn{T = 100}-\eqn{200}, an absolute error of ~0.5 nats).
#' }
#' \code{debias = TRUE} with two or more observables therefore warns (class
#' \code{dynhr_warning_whittle_debias}, once per run).
#'
#' @seealso \code{\link{estimation_context}}, \code{\link{extract_prior_spec}},
#'   \code{\link{log_prior}}
#' @export
make_log_posterior <- function(model, data, prior_spec, obs_vars = NULL,
                               compiled, me_variance = 0,
                               likelihood = c("gaussian", "cumulant",
                                              "whittle", "tpf", "pskf",
                                              "student_t", "pruned",
                                              "ppf", "copf", "sv_rbpf",
                                              "global_pf"),
                               lik_init = "auto",
                               filter_method = "auto",
                               singular_obs = "reject",
                               me_extra = NULL,
                               shock_scale = NULL,
                               freq_band = c(0, pi),
                               system_priors = NULL,
                               infeasible_penalty = NULL,
                               ctx = NULL,
                               power = NULL,
                               student_df = NULL,
                               pruned_order = 2L,
                               ...) {
  ## When a ctx is supplied, unpack its fields over the individual args.
  ## Individual args supplied alongside ctx are silently overridden by ctx.
  ms_spec_ctx        <- NULL
  ms_struct_spec_ctx <- NULL
  ms_collapse_ctx    <- "gpb2"
  if (!is.null(ctx) && inherits(ctx, "dynhr_estimation_context")) {
    me_variance        <- ctx$me_variance
    likelihood         <- ctx$likelihood
    lik_init           <- ctx$lik_init
    filter_method      <- ctx$filter_method %||% "auto"
    singular_obs       <- ctx$singular_obs %||% singular_obs
    me_extra           <- ctx$me_extra
    shock_scale        <- ctx$shock_scale
    freq_band          <- ctx$freq_band
    system_priors      <- ctx$system_priors
    infeasible_penalty <- ctx$infeasible_penalty %||% infeasible_penalty
    ms_spec_ctx        <- ctx$ms_spec        # shock-variance MS path
    ms_struct_spec_ctx <- ctx$ms_struct_spec # structural MS path (new)
    ## GPB collapse depth for the Kim filters.  Older contexts predate
    ## the field, so a missing entry means the historical GPB(2).
    if (!is.null(ctx$ms_collapse)) ms_collapse_ctx <- ctx$ms_collapse
    student_df         <- ctx$student_df %||% student_df
    pruned_order       <- ctx$pruned_order %||% pruned_order
    ## tpf_options are merged into ... via do.call below when likelihood="tpf"
  }
  likelihood <- match.arg(likelihood)
  if (!pruned_order %in% c(2L, 3L))
    stop("make_log_posterior: `pruned_order` must be 2 or 3.")
  ## Unknown `...` names are an error; an argument that does not
  ## apply to this likelihood warns (it used to be dropped silently).
  .mlp_check_arguments(likelihood, ...names(), freq_band = freq_band,
                       pruned_order = pruned_order, student_df = student_df,
                       lik_init = lik_init,
                       infeasible_penalty = infeasible_penalty,
                       singular_obs = singular_obs)

  ## The particle filters and the SV filter build their own closure: they take
  ## neither a system prior nor per-period measurement-error variances. They
  ## used to evaluate the posterior without them (review 2026-12-22 V4).
  if (likelihood %in% c("ppf", "copf", "sv_rbpf")) {
    dropped <- c(if (!is.null(system_priors)) "system_priors",
                 if (!is.null(me_extra)) "me_extra (filter_tunes)")
    if (length(dropped))
      .dynhr_abort(
        "make_log_posterior: likelihood = \"", likelihood, "\" does not ",
        "implement ", paste(dropped, collapse = " or "), "; it would evaluate ",
        "the posterior without ",
        if (length(dropped) > 1L) "them" else "it", ".",
        class = "dynhr_error_inapplicable_argument")
  }

  if (identical(likelihood, "pskf") && !.pskf_system_priors_ok(system_priors))
    .dynhr_abort(
      "make_log_posterior: likelihood = \"pskf\" takes `system_priors` as a ",
      "system_prior_spec() or a list of function(dr, params).",
      class = "dynhr_error_inapplicable_argument")

  ## A forced Kalman recursion: validated against the likelihood, the model's
  ## data and the other filter arguments at BUILD time, not per draw.
  .mlp_check_singular_obs(singular_obs)
  .mlp_check_lik_init(lik_init, likelihood,
                      ms = !is.null(ms_spec_ctx) || !is.null(ms_struct_spec_ctx),
                      model = model)
  .mlp_check_filter_method(filter_method, likelihood, data, me_extra,
                           shock_scale, lik_init,
                           ms = !is.null(ms_spec_ctx) ||
                                !is.null(ms_struct_spec_ctx))

  ## .mod blocks this call does not apply (the spec runner does).
  .warn_mod_blocks_ignored(model, likelihood, me_extra, shock_scale,
                           "make_log_posterior")

  ## ---- Mixed-frequency support surface (R/mixed-frequency.R) -------------
  ## `model$obs_aggregation` is consumed by kalman_filter()'s observation
  ## assembly (fixed-weight state augmentation), so ONLY the Gaussian branch
  ## honours it. Every other likelihood -- and the Markov-switching Kim filter
  ## on the Gaussian branch -- builds its own observation equation and would
  ## SILENTLY score the aggregate as if it were a contemporaneous observable.
  ## Per-period scalings that only the Kalman-filter likelihoods implement:
  ## the whittle / cumulant / pruned / pskf branches never read either, and
  ## tpf never reads me_extra, so a heteroskedastic_shocks or filter_tunes
  ## block (applied automatically by the estimation runners) used to be
  ## dropped without a word -- a homoskedastic, tune-free posterior reported
  ## as the requested one. (tpf / sv_rbpf / global_pf / ppf / copf /
  ## student_t refuse shock_scale in their own branches.)
  no_tunes <- c("whittle", "cumulant", "pruned", "pskf")
  if (likelihood %in% c(no_tunes, "tpf")) {
    bad <- c(if (!is.null(shock_scale) && likelihood %in% no_tunes)
               "shock_scale (heteroskedastic_shocks)",
             if (!is.null(me_extra)) "me_extra (filter_tunes)")
    if (length(bad))
      .dynhr_abort(
        "make_log_posterior: likelihood = \"", likelihood, "\" does not ",
        "implement ", paste(bad, collapse = " or "), "; it would evaluate ",
        "the posterior without ", if (length(bad) > 1L) "them" else "it", ". ",
        "Use likelihood = \"gaussian\", or drop the block / argument.",
        class = "dynhr_error_inapplicable_argument")
  }

  ## Fail loudly instead of returning a quietly-wrong posterior.
  ## observation_trends: same contract as obs_aggregation below.
  if (!identical(likelihood, "gaussian"))
    .refuse_obs_trends(model, sprintf("make_log_posterior(likelihood = \"%s\")",
                                      likelihood))
  if (!is.null(ms_spec_ctx) || !is.null(ms_struct_spec_ctx))
    .refuse_obs_trends(model, "make_log_posterior with a Markov-switching spec")
  if (!is.null(model$obs_aggregation)) {
    if (!identical(likelihood, "gaussian"))
      stop("make_log_posterior: likelihood = \"", likelihood, "\" does not ",
           "support model$obs_aggregation (mixed-frequency temporal ",
           "aggregation). Only likelihood = \"gaussian\" (the Kalman filter) ",
           "implements the state augmentation; every other filter would ",
           "silently ignore the spec. Use the Gaussian likelihood, or drop ",
           "model$obs_aggregation.", call. = FALSE)
    if (!is.null(ms_spec_ctx) || !is.null(ms_struct_spec_ctx))
      stop("make_log_posterior: model$obs_aggregation (mixed-frequency ",
           "temporal aggregation) is not supported with a Markov-switching ",
           "specification: ms_kim_filter() builds its own observation ",
           "equation and would ignore the aggregation.", call. = FALSE)
  }

  ## Default obs_vars from the model's varobs declaration (parse_mod also
  ## exposes it as model$obs_vars).
  if (is.null(obs_vars) || length(obs_vars) == 0L) {
    obs_vars <- model$obs_vars %||% model$varobs_names
    if (is.null(obs_vars) || length(obs_vars) == 0L)
      stop("make_log_posterior: `obs_vars` not supplied and the model ",
           "declares no `varobs`; pass obs_vars= or add a varobs line to ",
           "the .mod.", call. = FALSE)
  }

  ## Time-indexed inputs -> T x n (rows = periods), resolved ONCE here.
  oi <- .mlp_orient_inputs(data, me_extra, shock_scale, obs_vars, model,
                           "make_log_posterior")
  data <- oi$data; me_extra <- oi$me_extra; shock_scale <- oi$shock_scale

  ## ---- Measurement-error variance: validated ONCE, at build time ----------
  ## A scalar, or (Kalman filter, PSKF and the pruned state-space KF only)
  ## one variance per observable, H = diag(me). Checked here rather than inside the closure: every
  ## per-draw likelihood call is wrapped in a tryCatch that maps errors to
  ## loglik = -Inf, so an unusable me_variance used to surface as a posterior
  ## that is -Inf at EVERY theta instead of as an error (0.9.4). The
  ## Markov-switching Kim filters and every non-Kalman likelihood implement
  ## H = me I only and refuse a genuine vector with a classed error.
  me_variance <- .kf_me_variance(
    me_variance, obs_vars,
    sprintf("make_log_posterior(likelihood = \"%s\")", likelihood),
    allow_vector = likelihood %in% c("gaussian", "pskf", "pruned") &&
      is.null(ms_spec_ctx) && is.null(ms_struct_spec_ctx))

  ## Power-posterior (generalised-Bayes) tempering exponent zeta in (0, 1].
  ## Resolves: explicit arg > global option `power_posterior` > default 1.
  ## Default 1 is bit-identical to the untempered posterior.
  power <- .dynhr_opt("power_posterior", power, default = 1)
  if (!is.numeric(power) || length(power) != 1L || !is.finite(power) ||
      power <= 0) {
    stop("make_log_posterior: `power` must be a finite scalar in (0, 1].")
  }
  if (power > 1) {
    .dynhr_warn("make_log_posterior: `power` > 1 produces a 'cold' (over-confident) ",
            "posterior. This is valid but unusual; set power <= 1 for standard ",
            "generalised-Bayes tempering.")
  }

  ## Continuous Blanchard-Kahn violation measure for the infeasibility penalty.
  ## The discrete count of excess unstable roots has NO gradient (it is constant
  ## between integer changes), so it gives the optimizer no direction toward
  ## feasibility. Instead measure how far the BOUNDARY-crossing generalized
  ## eigenvalues are from the unit circle: BK requires exactly `model$n_forward`
  ## eigenvalues with modulus > 1 (infinite roots count as unstable); a violation
  ## means some eigenvalue is on the wrong side. The penalty is the sum of squared
  ## distances of the misclassified eigenvalues from |lambda| = 1 -- continuous in
  ## the parameters, so as the optimizer moves the offending eigenvalue across the
  ## unit circle the penalty falls smoothly to zero (then the real likelihood
  ## takes over). Falls back to the discrete excess count when eigenvalues are
  ## unavailable. (User-requested: penalise eigenvalue crossings, not the count.)
  .bk_eigen_violation <- function(dr, model) {
    ev     <- if (!is.null(dr)) dr$eigenvalues else NULL
    target <- model$n_forward                     # required # of unstable roots
    if (is.null(ev) || length(ev) == 0L || is.null(target) || !is.finite(target)) {
      nu <- if (!is.null(dr)) dr$n_unstable else NULL
      return(if (!is.null(nu) && !is.null(target))
               as.numeric(abs(nu - target)) + 1e-6 else 1)
    }
    mm  <- Mod(ev)
    n_inf <- sum(!is.finite(mm))                  # infinite roots are unstable
    mm  <- sort(mm[is.finite(mm)], decreasing = TRUE)
    need <- max(as.integer(target) - n_inf, 0L)   # finite unstable roots needed
    n   <- length(mm)
    if (n == 0L) return(as.numeric(abs(target - n_inf)) + 1e-6)
    k   <- min(need, n)
    top <- if (k >= 1L) mm[seq_len(k)] else numeric(0)   # these should be > 1
    bot <- if (n > k)  mm[(k + 1L):n] else numeric(0)    # these should be <= 1
    viol <- sum(pmax(1 - top, 0)^2) + sum(pmax(bot - 1, 0)^2)
    ## Guarantee a strictly-positive penalty whenever BK actually failed, even in
    ## the rare case the count matches but the ordering is degenerate.
    if (viol <= 0) viol <- 1e-6
    viol
  }

  ## Validate and normalise infeasible_penalty.
  ## Accepted forms:
  ##   NULL          -> default OFF (byte-identical to existing behaviour)
  ##   numeric(1)    -> treat as list(scale = x, floor = -1e6)
  ##   list(scale=x) -> use scale; floor defaults to -1e6
  .penalty_cfg <- NULL
  if (!is.null(infeasible_penalty)) {
    if (is.numeric(infeasible_penalty) && length(infeasible_penalty) == 1L) {
      infeasible_penalty <- list(scale = infeasible_penalty)
    }
    if (!is.list(infeasible_penalty) || is.null(infeasible_penalty$scale)) {
      stop("make_log_posterior: infeasible_penalty must be NULL, a numeric scale, ",
           "or list(scale = <number>, floor = <number>).")
    }
    .penalty_cfg <- list(
      scale = infeasible_penalty$scale,
      floor = infeasible_penalty$floor %||% -1e6
    )
  }

  ## Fail loudly if any estimated prior cannot be applied to the likelihood
  ## (P0 guard: a `stderr <shock>` prior must name a declared shock; a
  ## structural prior must name a declared parameter). Prevents silently
  ## optimizing a likelihood in which some estimated parameters are inert.
  .validate_prior_targets(model, prior_spec, where = "make_log_posterior")
  ## NB: full prior_spec structure validation lives in extract_prior_spec() (the
  ## canonical producer), NOT here -- callers legitimately pass minimal / alternate-
  ## schema specs straight to make_log_posterior (e.g. the tpf early-stop tests),
  ## and log_prior() still fails loud at evaluation on an unknown distribution.

  if (likelihood == "tpf") {
    ## Hard stop on me_variance <= 0: the TPF requires positive measurement
    ## error variance as its tempering instrument.
    if (!is.numeric(me_variance) || length(me_variance) != 1L ||
        !is.finite(me_variance) || me_variance <= 0) {
      stop(
        "make_log_posterior: likelihood = \"tpf\" requires me_variance > 0.\n",
        "The Tempered Particle Filter uses measurement error variance as its\n",
        "tempering instrument; me_variance = 0 is not allowed.\n",
        "Provide me_variance > 0 (e.g. 1e-4 * var(data))."
      )
    }
    ## Hard stop if model has filter_tunes: per-period extra ME variances are
    ## a Kalman-filter feature and are incompatible with TPF.
    ## model$filter_tunes is either a bare data.frame of tunes or a spec list
    ## whose rows live in $tunes. (NB a data.frame IS a list — test
    ## is.data.frame first.)
    ft <- model$filter_tunes
    ft_nrow <- if (is.data.frame(ft)) nrow(ft) else nrow(ft$tunes)
    if (!is.null(ft_nrow) && ft_nrow > 0) {
      stop(
        "make_log_posterior: likelihood = \"tpf\" is incompatible with ",
        "filter_tunes. Per-period measurement error adjustments (filter_tunes) ",
        "are a time-domain Kalman filter feature; TPF uses a fixed me_variance."
      )
    }
    ## Hard stop if shock_scale is supplied: heteroskedastic shocks require
    ## per-period Kalman filter updates and are incompatible with TPF.
    if (!is.null(shock_scale)) {
      stop(
        "make_log_posterior: likelihood = \"tpf\" is incompatible with ",
        "shock_scale (heteroskedastic_shocks). Use the Gaussian likelihood."
      )
    }
    ## `data` is T x n_obs (oriented above): the TPF factory takes it as is.
    data_tpf <- data
    ## Merge ctx$tpf_options (if any) with ... ; explicit ... wins over ctx.
    tpf_extra_args <- if (!is.null(ctx) && length(ctx$tpf_options) > 0L) {
      ## only use ctx$tpf_options keys not already in ...
      dots <- list(...)
      modifyList(ctx$tpf_options, dots)
    } else list(...)
    ## (read by the sampler stage's preflight, not by the filter)
    tpf_extra_args[.tpf_preflight_keys] <- NULL
    ## Order routing: pruned_order (ctx or argument) selects the pruned
    ## state-space order the TPF particles live on, exactly as it does for
    ## likelihood = "pruned".  An explicit `order` in tpf_options/... wins.
    if (is.null(tpf_extra_args$order)) tpf_extra_args$order <- pruned_order
    ## cpm_rho_u (CPM routing signal, read downstream by
    ## run_posterior_estimation() to select rwmh_cpm) is NOT a
    ## make_log_posterior_tpf() argument -- strip it before dispatch. Its
    ## presence means this closure is destined for CPM/U_list use, whose slot
    ## layout has no burn-in slots, so pin burn_in_init = 0L (default-flip
    ## 2026-08-05) unless the caller already set it explicitly.
    if (!is.null(tpf_extra_args$cpm_rho_u)) {
      tpf_extra_args$cpm_rho_u <- NULL
      if (is.null(tpf_extra_args$burn_in_init)) tpf_extra_args$burn_in_init <- 0L
    }
    return(do.call(make_log_posterior_tpf,
                   c(list(model, data_tpf, prior_spec, obs_vars,
                          compiled, me_variance = me_variance,
                          system_priors = system_priors,
                          power = power),
                     tpf_extra_args)))
  }

  if (likelihood == "sv_rbpf") {
    ## Measurement-side stochastic volatility on the shocks: Rao-Blackwellized
    ## particle filter over the latent AR(1) log-variance states, with the DSGE
    ## states integrated analytically via kf_step (see R/sv-rbpf.R). The SV spec
    ## already lives on `model$stochastic_volatility` (resolved by the runner);
    ## the factory's default stochastic_volatility = NULL uses it.
    if (!is.null(shock_scale))
      stop("make_log_posterior: likelihood = \"sv_rbpf\" is incompatible with a ",
           "deterministic shock_scale (heteroskedastic_shocks). The SV filter ",
           "supplies the shock scale from the latent volatility path itself.",
           call. = FALSE)
    ## `data` is T x n_obs (oriented above): the SV factory takes it as is.
    data_sv <- data
    ## Forward ONLY the SV factory's own tuning args from ... (run_full_estimation
    ## forwards its whole ... here, so a blind splat would pass unrelated args
    ## like n_iter into the strict factory signature and error).
    dots <- list(...)
    sv_extra_args <- dots[intersect(names(dots),
                                    c("n_particles", "seed", "stochastic_volatility"))]
    return(do.call(make_log_posterior_sv_rbpf,
                   c(list(model = model, data = data_sv, prior_spec = prior_spec,
                          obs_vars = obs_vars, compiled = compiled,
                          me_variance = me_variance, power = power),
                     sv_extra_args)))
  }

  if (likelihood == "global_pf") {
    ## GLOBAL (projection) solution + bootstrap particle filter on the
    ## resulting nonlinear policy (R/global-likelihood.R). The only likelihood
    ## in the package that never linearises the model. Its `...` carries the
    ## projection tuning (poly_degree / n_quad / n_nodes / state_domain /
    ## solve_tol / solve_max_iter) and the filter tuning (n_particles /
    ## ess_frac / seed); as on the sv_rbpf branch, forward ONLY those names so
    ## that a caller splatting an unrelated `...` does not hit the strict
    ## factory signature.
    if (!is.null(shock_scale))
      stop("make_log_posterior: likelihood = \"global_pf\" is incompatible ",
           "with shock_scale (heteroskedastic_shocks).", call. = FALSE)
    if (!is.null(me_extra))
      stop("make_log_posterior: likelihood = \"global_pf\" is incompatible ",
           "with me_extra.", call. = FALSE)
    dots <- list(...)
    gpf_extra_args <- dots[intersect(
      names(dots),
      c("n_particles", "poly_degree", "n_quad", "n_nodes", "state_domain",
        "solve_tol", "solve_max_iter", "ess_frac", "seed"))]
    ## `data` is T x n_obs with named columns (oriented above); the factory
    ## takes it as is.
    return(do.call(make_log_posterior_global_pf,
                   c(list(model = model, data = data, prior_spec = prior_spec,
                          obs_vars = obs_vars, compiled = compiled,
                          me_variance = me_variance, power = power,
                          system_priors = system_priors),
                     gpf_extra_args)))
  }

  if (likelihood == "ppf" || likelihood == "copf") {
    ## OBC particle filter (occasionally-binding-constraints). Bootstrap PF
    ## ("ppf") or conditionally-optimal PF ("copf"); both yield an UNBIASED
    ## log-marginal-likelihood estimate, so RWMH over this closure is PMMH for
    ## OBC models. This branch mirrors the "tpf" path: the same me_variance > 0
    ## guard (PF weights degenerate at me_variance = 0), the same
    ## incompatibility with filter_tunes / shock_scale (per-period Kalman
    ## features), and the same data transpose to n_obs x T.
    if (!is.numeric(me_variance) || length(me_variance) != 1L ||
        !is.finite(me_variance) || me_variance <= 0) {
      stop(
        "make_log_posterior: likelihood = \"", likelihood, "\" requires ",
        "me_variance > 0.\nThe OBC particle filter weights p(y_t | ...) ",
        "degenerate at me_variance = 0; provide me_variance > 0 (e.g. 1e-4)."
      )
    }
    ft      <- model$filter_tunes
    ft_nrow <- if (is.data.frame(ft)) nrow(ft) else nrow(ft$tunes)
    if (!is.null(ft_nrow) && ft_nrow > 0) {
      stop(
        "make_log_posterior: likelihood = \"", likelihood, "\" is incompatible ",
        "with filter_tunes. Per-period measurement error adjustments are a ",
        "Kalman filter feature; the OBC PF uses a fixed me_variance."
      )
    }
    if (!is.null(shock_scale)) {
      stop(
        "make_log_posterior: likelihood = \"", likelihood, "\" is incompatible ",
        "with shock_scale (heteroskedastic_shocks). Use the Gaussian likelihood."
      )
    }
    ## `data` is T x n_obs (oriented above): the obc_ppf factory takes it as is.
    data_ppf <- data
    ## The obc_ppf factory has a NARROWER interface than the Gaussian/TPF
    ## paths: it takes only (model, data, prior_spec, obs_vars, compiled,
    ## specs, me_variance, N, proposal, regime_guess, seed, power). It does NOT
    ## accept system_priors, lik_init, ctx, me_extra -- pass only its args. Any
    ## of {N, specs, proposal, regime_guess, seed} may be supplied via ... .
    dots      <- list(...)
    ppf_allow <- c("specs", "N", "proposal", "regime_guess", "seed")
    ppf_extra <- dots[intersect(names(dots), ppf_allow)]
    ## ctx$obc_options; an explicit argument in ... wins
    if (!is.null(ctx) && length(ctx$obc_options))
      ppf_extra <- modifyList(
        .obc_options_args(ctx$obc_options, "make_log_posterior: ctx$obc_options"),
        ppf_extra)
    ## likelihood == "copf" selects the conditionally-optimal proposal unless
    ## the caller already named one explicitly in ... .
    if (is.null(ppf_extra$proposal) && likelihood == "copf")
      ppf_extra$proposal <- "copf"
    return(do.call(make_log_posterior_obc_ppf,
                   c(list(model, data_ppf, prior_spec, obs_vars, compiled,
                          me_variance = me_variance, power = power),
                     ppf_extra)))
  }

  if (likelihood == "pskf") {
    ## Pruned Skewed Kalman Filter. Deterministic likelihood (no particles);
    ## analytic gradient not supported (.ctx_allows_analytic_gradient
    ## returns FALSE for pskf since likelihood != "gaussian").
    ## Merge any cut_tol from ... for exposed pruning parameter.
    pskf_dots <- list(...)
    cut_tol   <- if (!is.null(pskf_dots$cut_tol)) pskf_dots$cut_tol else 0.01
    max_q     <- if (!is.null(pskf_dots$max_q)) pskf_dots$max_q else 5L
    return(make_log_posterior_pskf(
      model, data, prior_spec, obs_vars,
      compiled,
      me_variance   = me_variance,
      system_priors = system_priors,
      cut_tol       = cut_tol,
      max_q         = max_q,
      power         = power,
      pskf_cdf      = pskf_dots$pskf_cdf
    ))
  }

  if (likelihood == "student_t") {
    ## Student-t innovation likelihood: Gaussian KF recursions + multivariate-t
    ## per-period log-density. Analytic gradient not supported (no adjoint path).
    if (is.null(student_df))
      stop("make_log_posterior: likelihood = \"student_t\" requires student_df ",
           "(degrees of freedom, a positive scalar).", call. = FALSE)
    nu <- student_df
    .student_t_validate(nu, model, me_extra, shock_scale,
                        caller = "make_log_posterior")
    ## Adapter over the shared closure builder (R/posterior-closure.R). This
    ## branch differs from the gaussian one in exactly three ways, all
    ## expressed as hook arguments: no cold RETRY after a failed warm-started
    ## steady-state solve, NO stationarity guard (the BK check alone), and the
    ## system-prior density is added to $logpost WITHOUT folding into
    ## $logprior. NB the lead_lag_incidence back-fill further down the
    ## dispatcher is deliberately NOT applied here -- this branch never did.
    return(.make_posterior_closure(
      model, data, prior_spec, obs_vars, compiled,
      loglik_fn = function(sol, params, ss, theta, me_floor_check, ...) {
        kf <- tryCatch(
          kalman_filter_student_t(data, sol$dr, model, params, obs_vars,
                                  student_df  = nu,
                                  me_variance = me_variance,
                                  lik_init    = lik_init),
          error = function(e) {
            ## Same masking issue as the gaussian path: a genuine bug in the
            ## Student-t filter is indistinguishable from an infeasible draw
            ## here. dynhr_set_options(debug_kf_errors = TRUE) RE-RAISES;
            ## a programming error (subscript/argument/...) always does.
            if (isTRUE(.dynhr_opt("debug_kf_errors", default = FALSE))) stop(e)
            .dynhr_reraise_bug(e, NULL)
          }
        )
        if (is.null(kf) || !is.finite(kf$loglik)) return(NULL)
        list(loglik = kf$loglik)
      },
      power             = power,
      warm_retry        = FALSE,
      stationarity      = "none",
      needs_me_floor    = FALSE,
      system_prior      = system_priors,
      system_prior_mode = "extra"))
  }

  if (likelihood == "cumulant") {
    return(make_log_posterior_cumulant(model, data, prior_spec, obs_vars,
                                        compiled, me_variance = me_variance,
                                        system_priors = system_priors,
                                        power = power,
                                        ...))
  }

  if (likelihood == "pruned") {
    ## Pruned-SS Gaussian KF on the AFVRR augmented state (order 2 by default,
    ## order 3 when pruned_order = 3L).  Analytic gradient NOT available;
    ## gradient-based optimizers use numerical FD.
    if (pruned_order == 3L)
      return(make_log_posterior_pruned3(model, data, prior_spec, obs_vars,
                                        compiled, me_variance = me_variance,
                                        system_priors = system_priors,
                                        power = power))
    return(make_log_posterior_pruned(model, data, prior_spec, obs_vars,
                                      compiled, me_variance = me_variance,
                                      system_priors = system_priors,
                                      power = power))
  }

  if (likelihood == "whittle") {
    extra <- list(...)
    debias_arg <- .whittle_debias_resolve(extras = extra)
    return(make_log_posterior_whittle(model, data, prior_spec, obs_vars,
                                       compiled, me_variance = me_variance,
                                       freq_band = freq_band,
                                       system_priors = system_priors,
                                       debias = debias_arg,
                                       power = power))
  }

  ## ---- Structural MS-DSGE branch ------------------------------------------
  ## When ms_struct_spec_ctx is present, solve per-regime decision rules at
  ## each draw (solve_ms_perturbation) then evaluate the structural Kim-Nelson
  ## filter (ms_kim_filter_struct). The single-regime steady-state solve and
  ## solve_perturbation are bypassed; the solver is the main per-draw cost.
  ##
  ## Per-regime parameter convention:
  ##   The spec carries params_by_regime (baseline param vectors). At each draw,
  ##   theta is applied to EACH regime's params via .apply_theta_to_params, so
  ##   estimated structural parameters affect all regimes identically (global
  ##   params) or selectively (regime params override at spec construction time).
  ##   If the spec was built with regime-specific overrides, the estimated theta
  ##   still applies on top of the baseline -- this is the correct convention for
  ##   "estimate a subset of params while holding regime differences fixed."
  ##
  ## Warm-start cache: a per-closure `ms_dr_warm` stores the last converged
  ##   MsDecisionRules. The solver uses it as a starting point when params
  ##   change only slightly across MCMC draws.  Per-closure (not global), so
  ##   each parallel chain keeps its own cache.
  if (!is.null(ms_struct_spec_ctx)) {
    if (is.null(compiled$lead_lag_incidence) &&
        !is.null(compiled$model$lead_lag_incidence))
      compiled$lead_lag_incidence <- compiled$model$lead_lag_incidence

    .warn_ms_estimated_switching(model, prior_spec,
                                 ms_struct_spec_ctx$params_by_regime)

    sys_cache_ms <- cache_system_structure(compiled)
    ms_ss_warm   <- NULL            # per-draw ss warm-start (regime 1 only; others follow)

    return(local({
      ## Capture spec fields once (avoid repeated $ lookups in the hot path)
      P_ms     <- ms_struct_spec_ctx$transition
      n_reg    <- ms_struct_spec_ctx$n_regimes
      pbr_base <- ms_struct_spec_ctx$params_by_regime  # baseline param lists
      sbr_pre  <- ms_struct_spec_ctx$ss_by_regime      # NULL = solve per draw
      mv_ms    <- me_variance
      li_ms    <- lik_init
      cl_ms    <- ms_collapse_ctx
      sp_ms    <- system_priors
      pw_ms    <- power

      ## Per-closure warm starts (per-chain state)
      ms_ss_warm_  <- NULL   # length-n_reg list of per-regime ss warm starts
      ms_dr_warm_  <- NULL   # last converged MsDecisionRules (unused currently;
                             ## solver always runs from QZ init -- warm-starting
                             ## the iteration is future work)

      spec_names_ms <- prior_spec$name
      function(theta) {
        theta <- .theta_by_name(theta, spec_names_ms)
        lp <- log_prior(theta, prior_spec)
        if (!is.finite(lp))
          return(list(logpost = -Inf, loglik = -Inf, logprior = lp))

        ## Apply theta to each regime's params (structural params update all
        ## regimes; regime-distinguishing params were fixed at spec build time).
        params_list <- lapply(pbr_base, function(pr_s)
          .apply_theta_to_params(model, theta, pr_s))

        ## Per-regime steady states: use pre-supplied or solve per draw.
        if (!is.null(sbr_pre)) {
          ss_list <- sbr_pre
        } else {
          ss_list <- vector("list", n_reg)
          for (s in seq_len(n_reg)) {
            y0_s <- if (!is.null(ms_ss_warm_)) ms_ss_warm_[[s]] else NULL
            ss_s <- solve_steady_state(model, compiled, params_list[[s]],
                                       y0 = y0_s, verbose = FALSE)
            if (is.null(ss_s) || !isTRUE(ss_s$converged)) {
              ## Retry cold
              if (!is.null(y0_s))
                ss_s <- solve_steady_state(model, compiled, params_list[[s]],
                                           verbose = FALSE)
              if (is.null(ss_s) || !isTRUE(ss_s$converged)) {
                ms_ss_warm_ <<- NULL
                return(list(logpost = -Inf, loglik = -Inf, logprior = lp))
              }
            }
            ## Sync any SSM-computed params
            params_list[[s]] <- ss_s$params %||% params_list[[s]]
            ss_list[[s]] <- ss_s$ss
          }
          ms_ss_warm_ <<- ss_list
        }

        ## Solve coupled MS decision rules
        ms_dr <- tryCatch(
          solve_ms_perturbation(
            model            = model,
            compiled         = compiled,
            ss_by_regime     = ss_list,
            params_by_regime = params_list,
            P                = P_ms,
            tol              = 1e-10,
            max_iter         = 500L,
            verbose          = FALSE
          ),
          error = function(e) .dynhr_reraise_bug(e, NULL)
        )
        if (is.null(ms_dr))
          return(list(logpost = -Inf, loglik = -Inf, logprior = lp))

        ## BK check: all regimes must satisfy BK
        if (!all(vapply(ms_dr$dr, function(d) isTRUE(d$bk_satisfied), logical(1))))
          return(list(logpost = -Inf, loglik = -Inf, logprior = lp))

        ## MSS check
        if (!isTRUE(ms_dr$mss_ok))
          return(list(logpost = -Inf, loglik = -Inf, logprior = lp))

        ## Kim-Nelson structural filter
        ## obs_vars and data use the same T x n_obs convention as the standard path.
        ## ms_kim_filter_struct takes data T x n_obs (names rule, agent B).
        kf <- tryCatch(
          ms_kim_filter_struct(
            data, ms_dr, model,
            params     = params_list[[1L]],   # common params for obs equation
            obs_vars   = obs_vars,
            me_variance = mv_ms,
            lik_init    = li_ms,
            collapse    = cl_ms
          ),
          error = function(e) {
            if (isTRUE(.dynhr_opt("debug_kf_errors", default = FALSE))) stop(e)
            .dynhr_reraise_bug(e, NULL)
          }
        )
        if (is.null(kf) || !is.finite(kf$loglik))
          return(list(logpost = -Inf, loglik = -Inf, logprior = lp))

        ## System priors (use regime-1 dr as the representative)
        if (!is.null(sp_ms)) {
          sp_lp <- .eval_system_priors(
            sp_ms,
            list(theta   = theta,
                 model   = model,
                 dr      = ms_dr$dr[[1L]],
                 Sigma_e = .get_shock_cov(model, model$varexo_names, params_list[[1L]]),
                 params  = params_list[[1L]]))
          if (!is.finite(sp_lp))
            return(list(logpost = -Inf, loglik = kf$loglik, logprior = lp))
          lp <- lp + sp_lp
        }

        list(logpost = pw_ms * kf$loglik + lp, loglik = kf$loglik, logprior = lp)
      }
    }))
  }

  if (is.null(compiled$lead_lag_incidence) &&
      !is.null(compiled$model$lead_lag_incidence))
    compiled$lead_lag_incidence <- compiled$model$lead_lag_incidence

  ## ---- Gaussian (Kalman filter) branch ------------------------------------
  ## An adapter over the shared closure builder (R/posterior-closure.R). The
  ## per-draw skeleton -- prior + support check, .apply_theta_to_params, the
  ## warm-started steady-state solve with its cold retry and reset-on-failure,
  ## the once-per-closure me-floor latch, the system prior, the `power`
  ## tempering and the -Inf early returns -- lives THERE, once, instead of in
  ## twelve near-identical copies. Only the two things that are genuinely this
  ## branch's own stay here: the solve (whose infeasibility handling has to
  ## honour `infeasible_penalty` and the lik_init/shock_scale-aware
  ## stationarity rule) and the filter call.

  ## Solve hook: first-order decision rule + BK check + stationarity guard,
  ## with the continuous infeasibility penalty when it is switched on.
  .gaussian_solve <- function(model, compiled, sys_cache, ss, params, theta) {
    sys <- extract_system_matrices_fast(sys_cache, ss, params)
    dr  <- .solve_from_system(sys, model, compiled, ss, params, FALSE,
        qz_fail = "null")
    if (is.null(dr) || !isTRUE(dr$bk_satisfied)) {
      if (is.null(.penalty_cfg)) return(NULL)
      ## Penalty mode: measure the BK violation as the continuous distance of
      ## the misclassified eigenvalues from the unit circle. The penalty is
      ## monotone in it so the optimizer is pushed back toward feasibility.
      ## loglik stays -Inf (correctness); only logpost carries the
      ## gradient-restoring penalty.
      bk_viol <- .bk_eigen_violation(dr, model)
      return(.posterior_reject(
        logpost = .penalty_cfg$floor - .penalty_cfg$scale * (1 + bk_viol),
        loglik  = -Inf,
        extra   = list(infeasible = TRUE, violation = bk_viol)))
    }

    ## Stationarity guard. The stable generalized eigenvalues from the QZ
    ## solve ARE the eigenvalues of the state-transition block
    ## ghx[state_idx, ] (verified bit-equal to eigen(ghx_state) across the
    ## model corpus to ~1e-13), so .posterior_spectral_radius() reuses them
    ## instead of a fresh O(n^3) eigen() call (~100 us/draw on the feasible
    ## path). This is NOT redundant with the BK check: the QZ select tolerance
    ## (1+1e-6) can admit a near-unit root that makes the stationary
    ## (Lyapunov-initialised) Kalman filter invalid.
    ##
    ## A unit root makes the stationary Lyapunov P0 invalid (NaN), but the
    ## exact-diffuse initialization handles it (Koopman-Durbin / DK 2012 ch.5).
    ## Mirror kalman_filter's lik_init resolution: "auto" switches to the
    ## diffuse init for a (near-)unit root, and "diffuse"/"kappa" are explicit
    ## diffuse requests -- in all three the draw is filterable, so reject ONLY
    ## when the init in force is the stationary Lyapunov one. The diffuse
    ## forward loglik is validated against the closed-form local-level
    ## likelihood to ~1e-12 (test-kalman-diffuse.R), so un-gating it produces a
    ## correct (not silently-wrong) posterior. That includes a heteroskedastic
    ## shock_scale: kalman_filter runs its diffuse phase on the sequential
    ## filter, which rescales the shocks every period. (Unit-root draws used
    ## to be rejected outright whenever shock_scale was supplied -- even an
    ## all-ones one -- so the log-likelihood of any nonstationary model was a
    ## silent -Inf that debug_kf_errors could not surface: the filter was
    ## never called.)
    spectral_radius <- .posterior_spectral_radius(dr, reuse = TRUE)
    init_in_force <- if (identical(lik_init, "auto"))
      (if (spectral_radius > 1 - 1e-6) "diffuse" else "stationary")
    else lik_init
    if (spectral_radius >= 1 - .UNIT_ROOT_MARGIN &&
      identical(init_in_force, "stationary")) {
      if (is.null(.penalty_cfg)) return(NULL)
      ## Penalty mode: violation = how far the spectral radius exceeds 1.
      ## Continuous across the feasibility boundary (zero exactly at
      ## |lambda| = 1); monotone -- larger eigenvalues give a larger penalty.
      viol <- if (is.finite(spectral_radius)) max(spectral_radius - 1, 0) else 1
      return(.posterior_reject(
        logpost = .penalty_cfg$floor - .penalty_cfg$scale * (1 + viol),
        loglik  = -Inf,
        extra   = list(infeasible = TRUE, violation = viol)))
    }

    list(sys = sys, dr = dr)
  }

  ## What the closure reports about its filter (read with as.list()): the
  ## requested method, the method the first successful evaluation resolved to,
  ## and the draws on which an auto-chosen Chandrasekhar recursion failed and
  ## the standard filter supplied the value.
  filter_stats <- new.env(parent = emptyenv())
  filter_stats$requested         <- filter_method
  filter_stats$resolved          <- NA_character_
  filter_stats$n_filter_fallback <- 0L
  filter_stats$singular_obs        <- singular_obs

  .make_posterior_closure(
    model, data, prior_spec, obs_vars, compiled,
    obs_trends_ok = TRUE,
    structural_cache = TRUE,
    solve_fn = .gaussian_solve,
    loglik_fn = function(sol, params, ss, theta, me_floor_check, ...) {
      ## MS-DSGE path: use the Kim-Nelson filter when ms_spec is present.
      ## The non-MS (default) path is bit-identical when ms_spec is NULL.
      kf <- if (!is.null(ms_spec_ctx)) {
        tryCatch(
          ms_kim_filter(data, sol$dr, model, params, obs_vars,
                        ms_spec     = ms_spec_ctx,
                        me_variance = me_variance,
                        lik_init    = lik_init,
                        collapse    = ms_collapse_ctx),
          error = function(e) {
            if (isTRUE(.dynhr_opt("debug_kf_errors", default = FALSE))) stop(e)
            .dynhr_reraise_bug(e, NULL)  # infeasible draw -> -Inf (see the non-MS branch's note)
          }
        )
      } else {
        tryCatch(
          kalman_filter(data, sol$dr, model, params, obs_vars,
                        return_filtered = FALSE, me_variance = me_variance,
                        method = filter_method,
                        lik_init = lik_init, me_extra = me_extra,
                        shock_scale = shock_scale,
                        singular_obs = singular_obs,
                        me_floor_check = me_floor_check,
                        .need_final_cov = FALSE),
          error = function(e) {
            ## Lyapunov / inv_sympd / other KF failures must not propagate: they
            ## indicate an infeasible parameter draw (singular covariance,
            ## unit-root with stationary init, etc.). Return NULL -> -Inf rather
            ## than crashing the optimizer chain (RC1b fix). A genuine code bug
            ## is indistinguishable from an infeasible draw here and would be
            ## silently masked as a rejected draw;
            ## dynhr_set_options(debug_kf_errors = TRUE) RE-RAISES instead, so a
            ## masked bug surfaces during debugging. A recognisable programming
            ## error (subscript / argument / object-not-found / dimension) is
            ## re-raised unconditionally (.dynhr_reraise_bug).
            if (isTRUE(.dynhr_opt("debug_kf_errors", default = FALSE))) stop(e)
            .dynhr_reraise_bug(e, NULL)
          }
        )
      }
      if (!is.null(kf) && is.null(ms_spec_ctx) &&
          isTRUE(kf$diagnostics$chandrasekhar_fallback))
        filter_stats$n_filter_fallback <- filter_stats$n_filter_fallback + 1L
      if (is.null(kf) || !is.finite(kf$loglik)) return(NULL)
      if (is.null(ms_spec_ctx) && is.na(filter_stats$resolved))
        filter_stats$resolved <- kf$diagnostics$method_used %||% kf$method
      list(loglik = kf$loglik)
    },
    power             = power,
    system_prior      = system_priors,
    system_prior_mode = "lp",
    extra_attrs       = list(filter_method = filter_stats))
}

#' Build a per-period log-likelihood-contribution closure
#'
#' \code{robust_confidence_set()} (Andrews-Mikusheva LM2,
#' \code{\link{robust_confidence_set}}) and \code{run_diagnostics(loglik_contrib_fn
#' = )} need a \code{theta -> } length-\eqn{T} per-period log-likelihood
#' closure. Hand-reconstructing \code{solve_perturbation -> kalman_filter}
#' outside \code{make_log_posterior} risks a likelihood that differs
#' from the posterior's (a config mismatch in \code{me_variance} handling,
#' observable steady-state constants, or \code{lik_init} routing). This
#' builder reuses \code{make_log_posterior}'s EXACT steady-state-solve,
#' Blanchard-Kahn / stationarity feasibility guards, and
#' \code{kalman_filter()} call (via the shared internal
#' \code{.solve_dr_for_theta()} helper) so that
#' \code{sum(make_loglik_contrib(...)(theta))} equals the \code{$loglik}
#' that \code{make_log_posterior}/\code{\link{make_posterior}} would
#' return for the same \code{theta}, to floating-point precision.
#'
#' Only the Gaussian (Kalman filter) likelihood exposes per-period
#' contributions; other likelihoods (cumulant, whittle, pskf, tpf, pruned,
#' ...) do not exist as a single per-period decomposition in the same sense
#' and this builder errors clearly rather than approximate one.
#'
#' @param model       dynhr_mod (from \code{\link{parse_mod}})
#' @param data        Observation matrix (\eqn{T \times n_{\text{obs}}}),
#'   columns matching \code{obs_vars}
#' @param prior_spec  Prior specification data.frame (from
#'   \code{extract_prior_spec}). Unused for the returned
#'   likelihood-only contributions (no prior term is added), but
#'   \code{theta} must still supply every name the likelihood needs (the
#'   builder validates unknown prior targets the same way
#'   \code{make_log_posterior} does, in case the caller shares a
#'   \code{prior_spec} with \code{theta}'s naming). Pass \code{NULL} to skip
#'   this cross-check entirely.
#' @param obs_vars    Character vector of observed variable names. Defaults
#'   to \code{model$obs_vars} (populated from a \code{varobs} declaration)
#'   when \code{NULL}, mirroring \code{make_log_posterior}'s default.
#' @param compiled    dynhr_compiled (from \code{\link{compile_model}})
#' @param me_variance Measurement error variance (default 0), identical
#'   convention to \code{make_log_posterior} / \code{\link{kalman_filter}}.
#' @param lik_init    Kalman filter \code{P0} initialization, forwarded to
#'   \code{\link{kalman_filter}} (default \code{"auto"}); see
#'   \code{make_log_posterior}.
#' @param filter_method Kalman filter recursion, as in
#'   \code{\link{make_log_posterior}} (same validation). Per-period
#'   contributions exist only on the textbook (\code{"dare"}) and
#'   \code{"univariate"} recursions, so \code{\link{kalman_filter}} runs
#'   those whatever other method is requested; the sum equals the posterior's
#'   \code{$loglik} to round-off.
#' @param singular_obs As in \code{\link{make_log_posterior}}: \code{"reject"}
#'   (default) returns \code{-Inf} contributions on an informative singular
#'   observation, \code{"skip"} is the Dynare convention.
#' @param me_extra    \code{T x n_obs} matrix (rows are periods) of additional per-observable,
#'   per-period measurement-error variance (filter_tunes soft tunes); see
#'   \code{\link{kalman_filter}}.
#' @param shock_scale \code{T x n_exo} (rows are periods) heteroskedastic shock-scale matrix;
#'   see \code{\link{kalman_filter}}.
#' @param likelihood  Likelihood type. Only \code{"gaussian"} (the default)
#'   is supported; any other value errors ("gaussian only for now") rather
#'   than silently approximating a per-period decomposition it does not have.
#' @param ...         Accepted for signature parity with
#'   \code{make_log_posterior}; unused (errors are raised instead of
#'   silently ignoring arguments that would change the likelihood, except
#'   arguments consumed by the gaussian path already listed above).
#' @return A function \code{function(theta)} returning a numeric vector of
#'   length \code{nrow(data)}: the per-period Gaussian log-likelihood
#'   contribution (prediction-error decomposition), \strong{likelihood
#'   only} (no prior term). Returns a length-\code{nrow(data)} vector of
#'   \code{-Inf} for an out-of-domain \code{theta} (steady-state solve
#'   failure, Blanchard-Kahn violation, or a unit root under a stationary
#'   \code{lik_init}) rather than erroring, matching
#'   \code{\link{robust_confidence_set}}'s contract.
#' @seealso \code{make_log_posterior}, \code{\link{make_posterior}},
#'   \code{\link{robust_confidence_set}}
#' @export
make_loglik_contrib <- function(model, data, prior_spec = NULL, obs_vars = NULL,
                                compiled, me_variance = 0,
                                lik_init = "auto",
                                me_extra = NULL,
                                shock_scale = NULL,
                                likelihood = "gaussian",
                                filter_method = "auto",
                                singular_obs = "reject",
                                ...) {
  if (!identical(likelihood, "gaussian"))
    stop("make_loglik_contrib: likelihood = \"", likelihood, "\" is not ",
         "supported -- gaussian only for now. Per-period log-likelihood ",
         "contributions are only exposed by the Kalman-filter (gaussian) ",
         "path; the other likelihoods (cumulant, whittle, pskf, tpf, ",
         "pruned, student_t, ppf/copf, MS-DSGE) do not have a per-period ",
         "decomposition wired up and this builder will not silently ",
         "approximate one.", call. = FALSE)

  .mlp_check_singular_obs(singular_obs, "make_loglik_contrib")
  .mlp_check_lik_init(lik_init, likelihood, model = model,
                      where = "make_loglik_contrib")
  .mlp_check_filter_method(filter_method, likelihood, data, me_extra,
                           shock_scale, lik_init)

  ## Default obs_vars from the model's varobs declaration, identical to
  ## make_log_posterior.
  if (is.null(obs_vars) || length(obs_vars) == 0L) {
    obs_vars <- model$obs_vars %||% model$varobs_names
    if (is.null(obs_vars) || length(obs_vars) == 0L)
      stop("make_loglik_contrib: `obs_vars` not supplied and the model ",
           "declares no `varobs`; pass obs_vars= or add a varobs line to ",
           "the .mod.", call. = FALSE)
  }
  oi <- .mlp_orient_inputs(data, me_extra, shock_scale, obs_vars, model,
                           "make_loglik_contrib")
  data <- oi$data; me_extra <- oi$me_extra; shock_scale <- oi$shock_scale

  ## Scalar or per-observable H = diag(me); validated at build time (the
  ## per-draw tryCatch below would otherwise turn a bad value into -Inf).
  me_variance <- .kf_me_variance(me_variance, obs_vars, "make_loglik_contrib")

  ## Same fail-loud guard as make_log_posterior (only when a prior_spec is
  ## actually supplied -- the contributions are likelihood-only, so a caller
  ## may reasonably pass prior_spec = NULL and skip this cross-check).
  if (!is.null(prior_spec))
    .validate_prior_targets(model, prior_spec, where = "make_loglik_contrib")

  if (is.null(compiled$lead_lag_incidence) &&
      !is.null(compiled$model$lead_lag_incidence))
    compiled$lead_lag_incidence <- compiled$model$lead_lag_incidence

  sys_cache <- cache_system_structure(compiled)
  n_T       <- nrow(data)

  ## Per-closure mutable state: warm-started steady state (mirrors
  ## make_log_posterior's ss_warm cache) and the me-floor-check once-guard.
  state             <- new.env(parent = emptyenv())
  state$ss_warm     <- NULL
  .me_floor_checked <- FALSE

  ## theta is read by name against prior_spec, as every log-posterior closure
  ## reads it (.theta_by_name()). With prior_spec = NULL there is nothing to
  ## map an UNNAMED theta onto: it would apply no value and silently score
  ## the calibrated model, so it is refused instead.
  spec_names <- if (is.null(prior_spec)) NULL else prior_spec$name
  function(theta) {
    if (is.null(spec_names)) {
      if (length(theta) && is.null(names(theta)))
        .dynhr_abort("make_loglik_contrib: theta is unnamed and no ",
                     "prior_spec was supplied to give its order. Name theta ",
                     "by parameter, or build the closure with prior_spec.",
                     class = "dynhr_error_theta_names")
    } else {
      theta <- .theta_by_name(theta, spec_names, "make_loglik_contrib")
    }
    solved <- .solve_dr_for_theta(model, compiled, sys_cache, theta, state,
                                  lik_init = lik_init, shock_scale = shock_scale)
    if (is.null(solved)) return(rep(-Inf, n_T))

    kf <- tryCatch(
      kalman_filter(data, solved$dr, model, solved$params, obs_vars,
                    return_filtered = FALSE, me_variance = me_variance,
                    return_ll_contrib = TRUE, method = filter_method,
                    singular_obs = singular_obs,
                    lik_init = lik_init, me_extra = me_extra,
                    shock_scale = shock_scale,
                    me_floor_check = !.me_floor_checked &&
                      isTRUE(getOption("dynhr.me_floor_check", TRUE))),
      error = function(e) {
        if (isTRUE(.dynhr_opt("debug_kf_errors", default = FALSE))) stop(e)
        .dynhr_reraise_bug(e, NULL)
      }
    )
    .me_floor_checked <<- TRUE

    if (is.null(kf) || is.null(kf$loglik_contrib) ||
        length(kf$loglik_contrib) != n_T || !is.finite(kf$loglik))
      return(rep(-Inf, n_T))

    kf$loglik_contrib
  }
}
