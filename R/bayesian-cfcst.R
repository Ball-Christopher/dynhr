## R/bayesian-cfcst.R
## --------------------------------------------------------------------------
## bayesian_conditional_forecast() -- conditional forecast distribution from
## posterior draws.  Mirrors the diag_bayesian_irf pattern (R/diag-bayesian-irf.R):
## subsample draws, re-solve perturbation per draw, call conditional_forecast
## per draw, return per-draw paths + quantile summaries.
## --------------------------------------------------------------------------


#' Bayesian conditional forecast from posterior draws
#'
#' Re-solves the model at a subsample of posterior parameter draws and
#' collects conditional forecast paths at each draw, returning a distribution
#' over forecast trajectories.  Mirrors the internal
#' \code{diag_bayesian_irf} pattern for impulse responses.
#'
#' @param draws         Posterior draws matrix (\eqn{n\_draws \times n\_params});
#'   column names must match estimated parameter names from the model.
#' @param model         dynhr_mod from \code{parse_mod()}.
#' @param compiled      dynhr_compiled from \code{compile_model()}.
#' @param data             Observed data matrix (\eqn{T \times n\_obs}) or a
#'   named list of observable variable matrices.  Passed as-is to
#'   \code{\link{conditional_forecast}}.
#' @param plan          A \code{\link{dynhr_plan}} carrying out-of-sample
#'   conditions (required).  The plan's \code{plan_condition} entries specify
#'   which variables and horizons are conditioned.  Tune and shock-scale
#'   entries in the plan are ignored on the forecast side (consistent with
#'   \code{conditional_forecast}'s existing behaviour).
#' @param horizon       Forecast horizon (integer, default \code{8L}).
#' @param obs_vars     Character vector of observable variable names
#'   (column order in \code{data}).  Inferred from \code{colnames(data)} when
#'   \code{NULL}.
#' @param n_subsample   Maximum number of draws to use (default \code{400L}).
#'   If \code{nrow(draws) > n_subsample} a random subsample is taken.
#' @param ci_bands      Two-element numeric vector of lower/upper quantile
#'   probabilities for the outer credible band (default \code{c(0.10, 0.90)}).
#' @param inner_bands   Inner credible band (default \code{c(0.16, 0.84)}).
#' @param seed          Optional integer seed for the subsample draw and the
#'   forecast draws that follow it. The result is reproducible for a fixed
#'   seed; the caller's global RNG stream is restored on exit.
#' @param ...           Additional arguments forwarded to
#'   \code{\link{conditional_forecast}} (e.g. \code{free_shocks}, \code{Q},
#'   and the trend-model inputs \code{shock_means}, \code{shock_timing},
#'   \code{a0}, \code{P0}, applied identically at every parameter draw).
#'
#' @return An object of class \code{"dynhr_bayesian_cfcst"} with:
#'   \describe{
#'     \item{\code{$paths_array}}{3-D array \eqn{H \times n\_obs \times n\_use}
#'       of per-draw forecast paths, periods first (\code{paths_array[, , k]}
#'       is draw \code{k}'s \code{H x n_obs} \code{paths_point}; NA for
#'       failed draws).}
#'     \item{\code{$quantiles}}{3-D array \eqn{H \times n\_obs \times n\_probs}
#'       of pointwise quantiles across the successful draws, periods first;
#'       the third dimension is named by probability level (e.g.
#'       \code{quantiles[, , "50\%"]} is the \code{H x n_obs} median path).
#'       An observable with fewer than two complete draws is all \code{NA}.}
#'     \item{\code{$n_ok}}{Number of draws that produced a valid forecast.}
#'     \item{\code{$n_fail}}{Number of draws that failed (perturbation
#'       did not solve or \code{conditional_forecast} errored).}
#'     \item{\code{$obs_names}}{Observable names.}
#'     \item{\code{$probs}}{Probability levels used for quantiles.}
#'     \item{\code{$plan}}{The plan supplied by the caller.}
#'   }
#'
#' @seealso \code{\link{conditional_forecast}}, \code{\link{dynhr_plan}}
#' @export
bayesian_conditional_forecast <- function(
    draws,
    model,
    compiled,
    data,
    plan,
    horizon      = 8L,
    obs_vars    = NULL,
    n_subsample  = 400L,
    ci_bands     = c(0.10, 0.90),
    inner_bands  = c(0.16, 0.84),
    seed         = NULL,
    ...
) {
  stopifnot(inherits(plan, "dynhr_plan"))
  ## `...` goes to conditional_forecast() at every draw, whose per-draw
  ## failures are counted, not raised: an unknown argument would turn into
  ## "every draw failed". Check it once, up front.
  dots <- list(...)
  fwd  <- setdiff(names(formals(conditional_forecast)),
                  c("...", "model", "dr", "data", "plan", "horizon", "obs_vars"))
  bad  <- if (length(dots)) {
    nm <- names(dots) %||% rep("", length(dots))
    nm[!nzchar(nm) | !(nm %in% fwd)]
  } else character(0)
  if (length(bad))
    .dynhr_abort("bayesian_conditional_forecast: unknown argument",
                 if (length(bad) > 1L) "s", " ",
                 paste0("`", ifelse(nzchar(bad), bad, "<unnamed>"), "`",
                        collapse = ", "), " in `...` (forwarded to ",
                 "conditional_forecast(), which takes: ",
                 paste(fwd, collapse = ", "), ").",
                 class = "dynhr_error_bad_argument")

  draws   <- as.matrix(draws)
  n_total <- nrow(draws)
  n_use   <- min(as.integer(n_subsample), n_total)

  .local_seed(seed)  # seeded, but the caller's RNG stream is restored on exit
  draw_idx <- if (n_use < n_total) sample(n_total, n_use) else seq_len(n_total)

  data <- as.matrix(data)
  if (is.null(obs_vars)) {
    if (!is.null(colnames(data))) {
      obs_vars <- colnames(data)
    } else {
      stop("bayesian_conditional_forecast: obs_names must be supplied when Y has no colnames.",
           call. = FALSE)
    }
  }

  H         <- as.integer(horizon)
  par_names <- colnames(draws)
  ## every column must reach the model: a name apply_theta_to_params() does not
  ## recognise would be ignored and the calibration used instead
  exo <- model$varexo_names %||% character(0)
  known <- vapply(par_names %||% character(0), function(nm) {
    nm %in% names(model$param_values) || nm %in% exo ||
      (!is.null(.corr_pair(nm)) && all(.corr_pair(nm) %in% exo)) ||
      (!is.null(.skew_shock(nm)) && .skew_shock(nm) %in% exo)
  }, logical(1))
  if (is.null(par_names) || !all(known))
    .dynhr_abort("bayesian_conditional_forecast: `draws` needs column names ",
                 "that are model parameters, shocks (their std devs), ",
                 "`corr a,b` or `skew a`",
                 if (length(known)) paste0("; unknown: ",
                   paste0("`", par_names[!known], "`", collapse = ", ")),
                 ".", class = "dynhr_error_bad_argument")

  n_obs <- length(obs_vars)

  ## Storage: [horizon, variable, draw] -- periods first (rows = periods), so
  ## paths_array[, , k] is the H x n_obs paths_point of draw k.
  paths_array <- array(
    NA_real_,
    dim      = c(H, n_obs, n_use),
    dimnames = list(paste0("h", seq_len(H)), obs_vars, NULL)
  )

  n_ok   <- 0L
  n_fail <- 0L
  m_work <- model  ## working copy

  for (ki in seq_len(n_use)) {
    theta_k <- stats::setNames(as.numeric(draws[draw_idx[ki], ]), par_names)

    ## Update model parameters, shock std devs, correlations and skewness
    ## (from the calibration: the previous draw's steady_state_model values
    ## must not carry over)
    pv <- apply_theta_to_params(model, theta_k)
    m_work$param_values <- pv

    ## Re-solve at this draw
    ss_k <- tryCatch(
      suppressWarnings(
        solve_steady(compiled, pv,
                     endo_names = model$var_names,
                     exo_names  = model$varexo_names,
                     verbose    = FALSE,
                     growth     = isTRUE(model$balanced_growth))
      ),
      error = function(e) .dynhr_reraise_bug(e, NULL)
    )
    if (is.null(ss_k) || !isTRUE(ss_k$converged)) {
      n_fail <- n_fail + 1L
      next
    }

    ## steady_state_model parameters also set the forecast's shock covariance
    pv <- .params_at_ss(model, pv, ss_k$params)
    m_work$param_values <- pv

    dr_k <- tryCatch(
      suppressWarnings(
        solve_perturbation(m_work, compiled, ss_k, pv, verbose = FALSE)
      ),
      error = function(e) .dynhr_reraise_bug(e, NULL)
    )
    if (is.null(dr_k) || !isTRUE(dr_k$bk_satisfied)) {
      n_fail <- n_fail + 1L
      next
    }
    ## Balanced growth (R/balanced-growth.R): the path solved at this draw
    ## travels with its decision rule, as in .solve_dr_for_theta().
    if (!is.null(ss_k$growth) && any(ss_k$growth != 0)) dr_k$growth <- ss_k$growth

    ## Conditional forecast at this draw
    cfcst_k <- tryCatch(
      suppressWarnings(
        conditional_forecast(m_work, dr_k, data,
                             plan      = plan,
                             horizon   = H,
                             obs_vars = obs_vars,
                             ...)
      ),
      error   = function(e) .dynhr_reraise_bug(e, NULL),
      warning = function(w) {
        ## Re-try silently: some shock-scale warnings are non-fatal
        tryCatch(
          suppressWarnings(
            conditional_forecast(m_work, dr_k, data,
                                 plan      = plan,
                                 horizon   = H,
                                 obs_vars = obs_vars,
                                 ...)
          ),
          error = function(e2) .dynhr_reraise_bug(e2, NULL)
        )
      }
    )
    if (is.null(cfcst_k) || is.null(cfcst_k$paths_point)) {
      n_fail <- n_fail + 1L
      next
    }

    ## paths_point is H x n_obs (rows = horizons, cols = obs)
    pp <- cfcst_k$paths_point
    if (!is.matrix(pp) || nrow(pp) != H || ncol(pp) != n_obs) {
      n_fail <- n_fail + 1L
      next
    }
    paths_array[, , ki] <- pp
    n_ok <- n_ok + 1L
  }

  ## Restore model parameters
  m_work$param_values <- model$param_values

  ## ---- Quantile summaries ------------------------------------------------
  probs_all <- sort(unique(c(ci_bands, inner_bands, 0.50)))

  ## H x n_obs x n_probs, periods first like paths_array (quantiles[, , p]
  ## is an H x n_obs matrix shaped like paths_point). An observable with
  ## fewer than two complete draws gets an all-NA slab.
  quantiles <- array(
    NA_real_,
    dim      = c(H, n_obs, length(probs_all)),
    dimnames = list(paste0("h", seq_len(H)), obs_vars,
                    paste0(format(100 * probs_all, trim = TRUE), "%"))
  )
  for (vi in seq_len(n_obs)) {
    mat_vi <- matrix(paths_array[, vi, ], nrow = H, ncol = n_use)  ## H x n_use
    finite_cols <- colSums(is.finite(mat_vi)) == H
    if (sum(finite_cols) < 2L) next
    q_vi <- apply(mat_vi[, finite_cols, drop = FALSE], 1L,
                  quantile, probs = probs_all, na.rm = TRUE)
    quantiles[, vi, ] <- t(matrix(q_vi, nrow = length(probs_all), ncol = H))
  }

  structure(
    list(
      paths_array = paths_array,
      quantiles   = quantiles,
      n_ok        = n_ok,
      n_fail      = n_fail,
      n_use       = n_use,
      obs_names   = obs_vars,
      probs       = probs_all,
      plan        = plan
    ),
    class = c("dynhr_bayesian_cfcst", "list")
  )
}


#' Print method for dynhr_bayesian_cfcst
#' @param x   A \code{dynhr_bayesian_cfcst} object.
#' @param ... Unused.
#' @export
#' @noRd
print.dynhr_bayesian_cfcst <- function(x, ...) {
  cat("<dynhr_bayesian_cfcst>\n")
  cat(sprintf("  Draws used  : %d / %d ok (%d failed)\n",
              x$n_ok, x$n_use, x$n_fail))
  cat(sprintf("  Horizon     : %d\n", dim(x$paths_array)[1L]))
  cat(sprintf("  Observables : %s\n", paste(x$obs_names, collapse = ", ")))
  cat(sprintf("  Quantiles   : %s\n",
              paste(sprintf("%.0f%%", x$probs * 100), collapse = ", ")))
  invisible(x)
}
