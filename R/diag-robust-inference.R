## R/diag-robust-inference.R
## --------------------------------------------------------------------------
## Identification-robust inference via Andrews & Mikusheva (2015) LM2 score
## test.
##
## Under weak or partial identification the Wald/Hessian interval is
## spuriously tight. The LM2 score test inverts a statistic that is
## asymptotically chi^2(k) WITHOUT assuming identification, because the
## per-period Kalman score {s_t} forms a martingale-difference sequence
## under H0 regardless of the strength of identification.
##
## Statistic:
##   LM2(theta0) = S_T(theta0)' Vhat(theta0)^{-1} S_T(theta0)
## where
##   S_T(theta0)  = sum_t s_t(theta0)  (full-sample likelihood score)
##   Vhat(theta0) = sum_t s_t s_t'     (OPG "meat" -- stays non-degenerate
##                                       even when the Hessian is rank-def.)
##
## Confidence set: { theta0 : LM2(theta0) <= qchisq(level, k) }
##
## Reference:
##   Andrews, I., & Mikusheva, A. (2015). Maximum likelihood inference in
##   weakly identified DSGE models. Quantitative Economics, 6, 123-152.
##   DOI: 10.3982/QE331
## --------------------------------------------------------------------------


# ---------------------------------------------------------------------------
# Internal: Moore-Penrose pseudo-inverse with effective-rank estimation.
# ---------------------------------------------------------------------------
.robust_pinv <- function(M) {
  sv  <- svd(M)
  tol <- max(dim(M)) * max(sv$d) * .Machine$double.eps * 100
  dInv <- ifelse(sv$d > tol, 1 / sv$d, 0)
  rank <- sum(sv$d > tol)
  Minv <- sv$v %*% (dInv * t(sv$u))
  list(inv = Minv, rank = rank, d = sv$d)
}


# ---------------------------------------------------------------------------
# Core: LM2 statistic at a single theta0.
#
# Arguments:
#   theta0            Named numeric vector (the hypothesis to test).
#   S_T               Full-sample likelihood score (NOT posterior; prior
#                     contribution must already be stripped by the caller).
#   loglik_contrib_fn Function theta -> length-T numeric of per-period
#                     log-likelihood contributions (LIKELIHOOD only, no prior).
#   eps               Step scale for .d35_score_matrix FD.
#
# Returns: list(stat, df, Vhat, rank_Vhat, S_T_used)
#
# The per-period score matrix is built from loglik_contrib_fn (finite
# differences via .d35_score_matrix), then Vhat = crossprod(S_mat). If
# Vhat is singular a pseudo-inverse is used and df = rank(Vhat) < k.
# ---------------------------------------------------------------------------
.lm2_statistic <- function(theta0, S_T, loglik_contrib_fn, eps = 1e-4) {
  k <- length(S_T)

  # Per-period score matrix (T x k) by central FD of per-period log-lik.
  # .d35_score_matrix is in R/diag-deep-d35-softness.R (loaded before us).
  S_mat <- tryCatch(
    .d35_score_matrix(loglik_contrib_fn, theta0, eps = eps),
    error = function(e) .dynhr_reraise_bug(e, NULL)
  )

  if (is.null(S_mat) || !any(is.finite(S_mat))) {
    .dynhr_warn("LM2: per-period score matrix could not be computed; returning NA.")
    return(list(stat = NA_real_, df = k,
                Vhat = NULL, rank_Vhat = NA_integer_, S_T_used = S_T))
  }

  # Check for all-NA columns (params where FD failed).
  ok_cols <- which(apply(S_mat, 2, function(col) all(is.finite(col))))
  if (length(ok_cols) < k) {
    .dynhr_warn(sprintf("LM2: %d/%d score columns finite; using finite subset.",
                    length(ok_cols), k))
  }
  if (length(ok_cols) == 0) {
    .dynhr_warn("LM2: no finite score columns; returning NA.")
    return(list(stat = NA_real_, df = k,
                Vhat = NULL, rank_Vhat = 0L, S_T_used = S_T))
  }

  S_sub  <- S_mat[, ok_cols, drop = FALSE]
  S_T_sub <- S_T[ok_cols]
  Vhat   <- crossprod(S_sub)          # k_ok x k_ok OPG meat

  # Robust pseudo-inverse of Vhat.
  ## Inverted in correlation form, so the rank cut-off (and hence the
  ## statistic) does not depend on the parameters' units.
  d_V <- sqrt(diag(Vhat))
  d_V[!(d_V > 0)] <- 1
  piv <- tryCatch(
    .robust_pinv(Vhat / outer(d_V, d_V)),
    error = function(e) {
      .dynhr_warn(sprintf("LM2: pseudo-inverse failed (%s); returning NA.", e$message))
      NULL
    }
  )
  if (is.null(piv)) {
    return(list(stat = NA_real_, df = length(ok_cols),
                Vhat = Vhat, rank_Vhat = NA_integer_, S_T_used = S_T))
  }

  z_T  <- S_T_sub / d_V
  stat <- as.numeric(z_T %*% piv$inv %*% z_T)
  if (!is.finite(stat)) stat <- NA_real_

  list(stat = stat, df = piv$rank, Vhat = Vhat,
       rank_Vhat = piv$rank, S_T_used = S_T)
}


# ---------------------------------------------------------------------------
#' Identification-robust confidence sets (Andrews-Mikusheva LM2)
#'
#' Inverts the LM2 score test of Andrews & Mikusheva (2015) to form
#' marginal confidence intervals that are valid under weak or partial
#' identification.  The intervals are computed by scanning a 1-D grid over
#' each requested parameter.  By default (\code{profile = TRUE}) the other
#' parameters are PROFILED OUT at each grid point (inner minimisation of the
#' statistic) so the result is the projection of the joint robust set onto the
#' parameter's axis -- this is what correctly returns an UNBOUNDED interval for
#' a jointly-flat direction (e.g. when only a sum of parameters is identified).
#' With \code{profile = FALSE} the other parameters are held at the mode (a
#' cheaper CONDITIONAL slice that is spuriously bounded for jointly-flat
#' directions, like Wald).
#'
#' The statistic \deqn{LM2(\theta_0) = S_T(\theta_0)' \hat{V}(\theta_0)^{-1}
#' S_T(\theta_0)} is asymptotically \eqn{\chi^2(k)} under \eqn{H_0: \theta =
#' \theta_0} regardless of identification strength, because the per-period
#' Kalman score is a martingale-difference sequence under H0.
#'
#' \strong{Score consistency requirement}: \code{S_T} (the gradient) must
#' equal \code{colSums} of the per-period score matrix.  When
#' \code{loglik_contrib_fn} is supplied together with the analytic
#' \code{grad_fn}, \code{robust_confidence_set} verifies this internally and
#' warns if the max absolute discrepancy exceeds \code{score_tol}.
#'
#' @param theta_mode Named numeric vector -- the parameter mode (point estimate).
#' @param loglik_contrib_fn Function \code{theta -> } length-T numeric of
#'   per-period \strong{log-likelihood} contributions (NOT posterior; no prior
#'   term).  This is the same interface as for D35.
#' @param grad_fn Optional function \code{theta -> } length-k numeric,
#'   the analytic \strong{likelihood} gradient \eqn{S_T(\theta)}.  If
#'   \code{NULL}, \eqn{S_T} is approximated by \code{colSums} of the
#'   per-period score matrix (consistent but slightly less efficient).
#' @param params Character vector of parameter names to form CIs for.
#'   Defaults to \code{names(theta_mode)}.
#' @param level Confidence level (default 0.95).
#' @param n_grid Number of grid points per parameter (default 50).
#' @param grid_width_sd Multiplier: the initial grid spans mode +/-
#'   \code{grid_width_sd} nominal SEs.  Default 5.  While a grid end is still
#'   inside the set the grid is widened (by a factor of 4, up to 8 times); a
#'   side that never leaves the set is reported as unbounded.  Ignored when
#'   \code{grid_bounds} is supplied.
#' @param grid_bounds Named list of \code{c(lo, hi)} per parameter.  If
#'   supplied, overrides \code{grid_width_sd} for the named parameters.
#' @param hess_se Named numeric vector of nominal (Hessian-based) SEs.
#'   Used to set the initial grid and for the Wald interval.  If NULL, the
#'   SEs come from the outer product of the per-period scores at the mode.
#' @param eps Step scale for the per-period score matrix FD (default 1e-4).
#' @param score_tol Tolerance for the score-consistency check (default 1e-4).
#' @param profile Logical (default \code{TRUE}). When \code{TRUE}, profile the
#'   other parameters out at each grid point (projection of the joint robust
#'   set -- the honest weak-ID-robust marginal, correctly UNBOUNDED for a
#'   jointly-flat direction). When \code{FALSE}, hold the others at the mode (a
#'   cheaper conditional slice, spuriously bounded under joint flatness).
#'   Profiling costs an inner optimisation per grid point, so on large models
#'   restrict \code{params} to the weakly-identified subset.
#'   A warning is issued if \code{max(|colSums(S_mat) - S_T|)} exceeds this.
#'
#' @return A list with:
#' \describe{
#'   \item{\code{$ci}}{data.frame(param, lo, hi, bounded, wald_lo, wald_hi,
#'     wald_width, robust_width, status) -- the robust marginal interval (the
#'     hull of the accepted values; its ends are located by bisection).
#'     \code{status} is \code{"bounded"}; \code{"unbounded"} (the set reaches
#'     the end of the widest automatic grid; that end is +/-Inf);
#'     \code{"grid_edge"} (the set reaches a user-supplied
#'     \code{grid_bounds} end); \code{"domain_edge"} (the likelihood cannot be
#'     evaluated beyond that end); or \code{"not_resolved"} (no accepted value
#'     was found, \code{lo} and \code{hi} are NA -- this does NOT mean the set
#'     is unbounded).}
#'   \item{\code{$grid}}{list, one element per param: data.frame(value, lm2,
#'     in_ci) for plotting the LM2 profile.}
#'   \item{\code{$critical_value}}{The chi^2 critical value used.}
#'   \item{\code{$lm2_at_mode}}{LM2 at the mode (should be near 0).}
#'   \item{\code{$score_consistency}}{Max abs discrepancy between analytic S_T
#'     and colSums(S_mat) at the mode.}
#' }
#'
#' @references Andrews, I., & Mikusheva, A. (2015). Maximum likelihood
#'   inference in weakly identified DSGE models. Quantitative Economics,
#'   6, 123-152.
#' @export
robust_confidence_set <- function(theta_mode,
                                  loglik_contrib_fn,
                                  grad_fn       = NULL,
                                  params        = NULL,
                                  level         = 0.95,
                                  n_grid        = 50L,
                                  grid_width_sd = 5,
                                  grid_bounds   = NULL,
                                  hess_se       = NULL,
                                  eps           = 1e-4,
                                  score_tol     = 1e-4,
                                  profile       = TRUE) {

  if (is.null(params)) params <- names(theta_mode)
  if (is.null(params)) stop("robust_confidence_set: theta_mode must be named or params must be supplied.")

  ## Fail-loud validation of the per-period loglik closure (a NULL field access -- e.g. `$ll_contrib` instead of
  ## kalman_filter()'s actual `$loglik_contrib` -- yields a length-0 vector
  ## that previously flowed through silently and produced a degenerate
  ## [-Inf, Inf] confidence set).
  ll0 <- tryCatch(loglik_contrib_fn(theta_mode), error = function(e)
    stop("robust_confidence_set: loglik_contrib_fn(theta_mode) errored: ",
         conditionMessage(e), call. = FALSE))
  if (!is.numeric(ll0) || length(ll0) < 2L)
    stop("robust_confidence_set: loglik_contrib_fn(theta) must return the ",
         "length-T numeric vector of PER-PERIOD log-likelihood contributions; ",
         "got ", if (is.null(ll0)) "NULL" else paste0(class(ll0)[1L],
         " of length ", length(ll0)), ". (Common footgun: the ",
         "kalman_filter(return_ll_contrib = TRUE) field is `loglik_contrib` -- ",
         "accessing a misspelled field like `ll_contrib` returns NULL.)",
         call. = FALSE)
  if (!any(is.finite(ll0)))
    stop("robust_confidence_set: loglik_contrib_fn(theta_mode) returned no ",
         "finite values.", call. = FALSE)
  if (stats::sd(ll0[is.finite(ll0)]) == 0)
    stop("robust_confidence_set: loglik_contrib_fn(theta_mode) returned an ",
         "all-equal vector -- this is not a per-period contribution vector ",
         "(a recycled scalar total?).", call. = FALSE)

  k    <- length(theta_mode)
  crit <- stats::qchisq(level, df = k)   # chi^2(k) critical value

  # ------------------------------------------------------------------
  # Step 1: build the per-period score matrix and full-sample score
  # at the mode, then check score consistency.
  # ------------------------------------------------------------------
  S_mat_mode <- tryCatch(
    .d35_score_matrix(loglik_contrib_fn, theta_mode, eps = eps),
    error = function(e) .dynhr_reraise_bug(e, NULL)
  )
  if (is.null(S_mat_mode)) stop("robust_confidence_set: per-period score matrix failed at mode.")

  S_T_fd <- colSums(S_mat_mode)   # S_T by summing per-period contributions

  if (!is.null(grad_fn)) {
    S_T_analytic <- tryCatch(grad_fn(theta_mode), error = function(e) .dynhr_reraise_bug(e, NULL))
    if (!is.null(S_T_analytic) && length(S_T_analytic) == k) {
      consistency_gap <- max(abs(S_T_analytic - S_T_fd))
      if (consistency_gap > score_tol) {
        .dynhr_warn(sprintf(
          "robust_confidence_set: score inconsistency max|S_T_analytic - colSums(S_mat)| = %.2e (> tol %.2e). LM2 computed with colSums. Reconcile prior handling.",
          consistency_gap, score_tol))
      }
      # Use the analytic gradient as the authoritative S_T
      S_T_mode <- S_T_analytic
    } else {
      consistency_gap <- NA_real_
      S_T_mode <- S_T_fd
    }
  } else {
    consistency_gap <- NA_real_
    S_T_mode <- S_T_fd
  }

  # ------------------------------------------------------------------
  # Step 2: LM2 at the mode (should be near 0 -- sanity check).
  # ------------------------------------------------------------------
  lm2_at_mode_res <- .lm2_statistic(theta_mode, S_T_mode, loglik_contrib_fn, eps = eps)
  lm2_at_mode     <- lm2_at_mode_res$stat

  ## Nominal SE of every parameter: the search's unit of length. hess_se when
  ## given, else from the OPG at the mode; 0.06 where the data carry no
  ## information (the 0.3 default half-width at grid_width_sd = 5).
  d_O <- sqrt(colSums(S_mat_mode^2))
  d_O[!(is.finite(d_O) & d_O > 0)] <- Inf
  C_O <- crossprod(S_mat_mode) / outer(d_O, d_O)
  C_O[!is.finite(C_O)] <- 0
  scale_all <- sqrt(pmax(diag(.robust_pinv(C_O)$inv), 0)) / d_O
  for (nm in intersect(names(hess_se), names(theta_mode)))
    scale_all[names(theta_mode) == nm] <- hess_se[[nm]]
  scale_all[!(is.finite(scale_all) & scale_all > 0)] <- 0.3 / grid_width_sd

  # ------------------------------------------------------------------
  # Step 3: scan 1-D grid for each requested parameter.
  # ------------------------------------------------------------------
  ci_rows   <- vector("list", length(params))
  grid_list <- vector("list", length(params))
  names(ci_rows) <- params
  names(grid_list) <- params

  for (j in seq_along(params)) {
    nm <- params[j]
    if (!(nm %in% names(theta_mode))) {
      .dynhr_warn(sprintf("robust_confidence_set: parameter '%s' not in theta_mode; skipping.", nm))
      next
    }
    idx <- which(names(theta_mode) == nm)
    mode_j <- theta_mode[idx]

    user_grid <- !is.null(grid_bounds) && nm %in% names(grid_bounds)
    half_j <- grid_width_sd * scale_all[idx]

    # LM2 at an arbitrary point (full-sample score + OPG meat).
    lm2_at <- function(theta0) {
      if (!is.null(grad_fn)) {
        S_T_j <- tryCatch(grad_fn(theta0), error = function(e) .dynhr_reraise_bug(e, NULL))
      } else {
        S_T_j <- NULL
      }
      if (is.null(S_T_j) || length(S_T_j) != k) {
        S_mat_j <- tryCatch(
          .d35_score_matrix(loglik_contrib_fn, theta0, eps = eps),
          error = function(e) .dynhr_reraise_bug(e, NULL)
        )
        S_T_j <- if (!is.null(S_mat_j)) colSums(S_mat_j) else rep(NA_real_, k)
      }
      res <- .lm2_statistic(theta0, S_T_j, loglik_contrib_fn, eps = eps)
      if (is.null(res) || !is.finite(res$stat)) NA_real_ else res$stat
    }

    # Scan the 1-D grid for parameter `nm`.
    #  * profile = FALSE: the SLICE -- hold all other params at the mode. This is
    #    a CONDITIONAL interval; for a jointly-flat direction (e.g. only psi1+psi2
    #    is identified) the slice is spuriously bounded, exactly like Wald.
    #  * profile = TRUE (default): the PROJECTION of the joint robust set onto
    #    the `nm` axis -- at each grid value minimise LM2 over the OTHER params.
    #    For psi1+psi2 this finds psi2 = c - psi1 (keeping the identified sum at
    #    its mode), so LM2 ~ 0 everywhere and the robust set is (correctly)
    #    unbounded. This is the honest weak-ID-robust marginal set. Cost: an
    #    inner optimisation per grid point (expensive on large models -- restrict
    #    `params` to the weakly-identified subset, e.g. those flagged by D38).
    free_idx <- setdiff(seq_len(k), idx)
    do_profile <- isTRUE(profile) && length(free_idx) >= 1L
    stat_at <- function(v0) {
      theta0      <- theta_mode
      theta0[idx] <- v0
      if (!do_profile) return(lm2_at(theta0))
      ## The inner search runs in units of the nuisance parameters' SEs, so it
      ## resolves a sharply identified one and does not depend on units.
      sc    <- scale_all[free_idx]
      start <- theta_mode[free_idx]
      obj <- function(z) {
        th <- theta0; th[free_idx] <- start + sc * z
        # suppressWarnings: the inner search may probe invalid regions (e.g. a
        # negative variance), which produce NaN likelihoods/scores. Those are
        # penalised to 1e10 below, so the optimiser steers away -- the warnings
        # are expected noise, not a failure.
        v  <- suppressWarnings(lm2_at(th))
        if (!is.finite(v)) 1e10 else v
      }
      z0 <- rep(0, length(free_idx))
      at_start <- obj(z0)
      best <- if (length(free_idx) == 1L) {
        rng <- max(50, 20 * max(half_j, abs(v0 - mode_j)) / sc)
        op <- tryCatch(stats::optimize(obj, lower = -rng, upper = rng, tol = 1e-4),
                       error = function(e) .dynhr_reraise_bug(e, NULL))
        if (is.null(op)) at_start else min(op$objective, at_start)
      } else {
        op <- tryCatch(stats::optim(z0, obj, method = "Nelder-Mead",
                                    control = list(maxit = 200L * length(free_idx))),
                       error = function(e) .dynhr_reraise_bug(e, NULL))
        if (is.null(op)) at_start else min(op$value, at_start)
      }
      if (best >= 1e10) NA_real_ else best
    }
    accept <- function(s) !is.na(s) & s <= crit

    ## ---- the grid: always through the mode, widened while an end accepts ----
    if (user_grid) {
      lo_j <- grid_bounds[[nm]][1]
      hi_j <- grid_bounds[[nm]][2]
    } else {
      lo_j <- mode_j - half_j
      hi_j <- mode_j + half_j
      for (side in c(-1, 1)) {
        w <- half_j
        for (expand in seq_len(8L)) {
          if (!accept(stat_at(mode_j + side * w))) break
          w <- 4 * w
        }
        if (side < 0) lo_j <- mode_j - w else hi_j <- mode_j + w
      }
    }
    lo_j <- unname(lo_j); hi_j <- unname(hi_j)
    grid_j <- seq(lo_j, hi_j, length.out = n_grid)
    ## a widened automatic grid keeps the fine points around the mode
    if (!user_grid && hi_j - lo_j > 2.01 * unname(half_j))
      grid_j <- c(grid_j, seq(mode_j - half_j, mode_j + half_j, length.out = n_grid))
    if (mode_j >= lo_j && mode_j <= hi_j) grid_j <- c(grid_j, unname(mode_j))
    grid_j <- sort(unique(unname(grid_j)))
    stats_j <- vapply(grid_j, stat_at, numeric(1))

    in_ci_j <- accept(stats_j)

    ## ---- ends of the set: bisect between the last accepted grid value and
    ## the first rejected one ----
    end_of_set <- function(side) {
      hit <- which(in_ci_j)
      i_in  <- if (side < 0) min(hit) else max(hit)
      i_out <- i_in + side
      if (i_out < 1L || i_out > length(grid_j))
        return(list(value = if (user_grid) grid_j[i_in] else side * Inf,
                    status = if (user_grid) "grid_edge" else "unbounded"))
      v_in <- grid_j[i_in]; v_out <- grid_j[i_out]
      s_out <- stats_j[i_out]
      for (it in seq_len(40L)) {
        if (abs(v_out - v_in) <= 1e-3 * scale_all[idx]) break
        v_mid <- (v_in + v_out) / 2
        s_mid <- stat_at(v_mid)
        if (accept(s_mid)) v_in <- v_mid else { v_out <- v_mid; s_out <- s_mid }
      }
      list(value = v_in, status = if (is.na(s_out)) "domain_edge" else "bounded")
    }

    if (any(in_ci_j)) {
      end_lo <- end_of_set(-1); end_hi <- end_of_set(1)
      lo_ci <- end_lo$value; hi_ci <- end_hi$value
      st <- c(end_lo$status, end_hi$status)
      status <- c(st[st == "unbounded"], st[st == "grid_edge"],
                  st[st == "domain_edge"], "bounded")[1L]
    } else {
      lo_ci <- NA_real_; hi_ci <- NA_real_
      status <- "not_resolved"
      .dynhr_warn(sprintf(paste0(
        "robust_confidence_set: no accepted value found for '%s' on the grid ",
        "[%.6g, %.6g]; the interval is NOT RESOLVED (lo/hi = NA). Check that ",
        "theta_mode is the likelihood mode, or supply grid_bounds."),
        nm, lo_j, hi_j))
    }
    bounded <- status %in% c("bounded", "domain_edge")

    # Wald CI for comparison.
    if (!is.null(hess_se) && nm %in% names(hess_se)) {
      se_wald <- hess_se[[nm]]
      z <- stats::qnorm((1 + level) / 2)
      wald_lo <- mode_j - z * se_wald
      wald_hi <- mode_j + z * se_wald
    } else {
      wald_lo <- NA_real_; wald_hi <- NA_real_
    }
    wald_width   <- if (!is.na(wald_lo)) wald_hi - wald_lo else NA_real_
    robust_width <- hi_ci - lo_ci

    ci_rows[[j]] <- data.frame(
      param        = nm,
      lo           = lo_ci,
      hi           = hi_ci,
      bounded      = bounded,
      wald_lo      = wald_lo,
      wald_hi      = wald_hi,
      wald_width   = wald_width,
      robust_width = robust_width,
      status       = status,
      stringsAsFactors = FALSE
    )

    grid_list[[nm]] <- data.frame(
      value = grid_j,
      lm2   = stats_j,
      in_ci = in_ci_j,
      stringsAsFactors = FALSE
    )
  }

  ci_df <- do.call(rbind, Filter(Negate(is.null), ci_rows))
  rownames(ci_df) <- NULL

  structure(
    list(
      ci                 = ci_df,
      grid               = grid_list,
      critical_value     = crit,
      df                 = k,
      level              = level,
      lm2_at_mode        = lm2_at_mode,
      score_consistency  = consistency_gap
    ),
    class = c("dynhr_robust_ci", "list")
  )
}


# ---------------------------------------------------------------------------
#' @export
print.dynhr_robust_ci <- function(x, ...) {
  cat(sprintf("Andrews-Mikusheva (2015) LM2 robust confidence set (level = %.2f)\n",
              x$level))
  cat(sprintf("  chi^2(%d) critical value: %.3f\n", x$df, x$critical_value))
  if (!is.null(x$lm2_at_mode) && !is.na(x$lm2_at_mode))
    cat(sprintf("  LM2 at mode: %.4f (should be near 0)\n", x$lm2_at_mode))
  if (!is.null(x$score_consistency) && !is.na(x$score_consistency))
    cat(sprintf("  Score consistency check: max|S_T - colSums(S_mat)| = %.2e\n",
                x$score_consistency))
  cat("\nMarginal robust intervals (1-D grid scan, nuisance params profiled):\n")
  ci <- x$ci
  for (i in seq_len(nrow(ci))) {
    lo <- ci$lo[i]; hi <- ci$hi[i]
    lo_s <- sprintf("%.6g", lo)
    hi_s <- sprintf("%.6g", hi)
    bnd  <- switch(ci$status[i],
                   bounded      = "bounded",
                   unbounded    = "UNBOUNDED",
                   grid_edge    = "reaches the supplied grid edge",
                   domain_edge  = "bounded by the likelihood's domain",
                   not_resolved = "NOT RESOLVED")
    wald <- if (!is.na(ci$wald_lo[i]))
      sprintf("  Wald [%.4f, %.4f]", ci$wald_lo[i], ci$wald_hi[i]) else ""
    cat(sprintf("  %-15s [%s, %s]  %s%s\n",
                ci$param[i], lo_s, hi_s, bnd, wald))
  }
  invisible(x)
}
