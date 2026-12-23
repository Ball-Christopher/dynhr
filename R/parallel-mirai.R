## R/parallel-mirai.R
## --------------------------------------------------------------------------
## mirai + mori parallel backend for the estimation layer.
##
## A single persistent mirai daemon pool drives all three parallel consumers:
##   run_mcmc_mirai()  -- parallel RWMH chains
##   run_mode_mirai()  -- multi-start mode-finding
##   (SMC)             -- sampler-smc.R dispatches here for particle eval/mutation
##
## Two wins over the previous PSOCK (run_mcmc_parallel) and future
## (run_mode_parallel / future_lapply in sampler-smc.R) backends:
##
##   * Persistent daemons compile the model ONCE PER DAEMON via everywhere(),
##     instead of re-sourcing the package and recompiling the model on every
##     cluster init (PSOCK) or every task (future). The compiled derivative
##     closures are theta-independent and reused across all draws of all chains
##     on that daemon.
##   * The observation matrix Y is placed in OS shared memory once (mori::share)
##     and mapped zero-copy on each daemon (mori::map_shared), instead of being
##     serialised into every worker.
##
## The compiled model is a bundle of CLOSURES, which mori cannot share zero-copy
## (shared memory is for atomic vectors/matrices). So we ship the lightweight
## PARSED model through everywhere() and compile it on each daemon; only the
## atomic Y goes through mori. For SMC, where only the log-posterior CLOSURE is
## available (not the parsed model), everywhere() ships that closure once.
##
## Requires R 4.5.2 with mirai (>= 2.7.0) and mori (>= 0.2.0); see the
## mirai-mori-migration project note for the validated API surface.
## --------------------------------------------------------------------------


#' Resolve the daemon (worker) count.
#'
#' Mirrors the old PSOCK/future heuristic so worker counts are unchanged across
#' backends: detected logical cores, minus 2 above 4 cores, then capped at the
#' number of tasks.
#'
#' @param n_cores explicit worker count, or NULL to auto-resolve.
#' @param n_tasks number of tasks (chains / starts); caps the worker count.
#' @return a positive integer.
#' @noRd
.mirai_n_cores <- function(n_cores = NULL, n_tasks = NULL) {
  max_cores <- parallel::detectCores(logical = TRUE)
  if (is.null(n_cores)) {
    n_cores <- if (max_cores <= 4L) max_cores else max_cores - 2L
    n_cores <- max(1L, n_cores)
  }
  if (!is.null(n_tasks)) n_cores <- min(n_cores, n_tasks)
  max(1L, as.integer(n_cores))
}


## --------------------------------------------------------------------------
## Daemon-pool ownership: use a pool the user already set up, never kill it.
##
## `mirai::daemons(n)` RESETS any daemons already set in the (default) compute
## profile, and every parallel runner used to end with `mirai::daemons(NULL)`,
## so a call tore down daemons the user had started (e.g. remote/SSH daemons or
## a pool shared with other work). The rule now:
##   * daemons already set  -> use them as they are, leave them running;
##   * none set             -> start `n_cores`, tear down on exit.
## A runner captures `owns <- !.mirai_daemons_active()` BEFORE provisioning
## and registers `on.exit(if (owns) mirai::daemons(NULL))`; on.exit defers
## evaluation, so the flag must be a value fixed before the pool exists.
## The provisioning helpers below call .mirai_daemons_start(), which starts
## daemons only when none are set (and pins BLAS only for daemons it spawns).
## --------------------------------------------------------------------------

#' TRUE when daemons are already set in mirai's default compute profile.
#' @noRd
.mirai_daemons_active <- function() {
  ## daemons_set() is mirai >= 2.3.0 (DESCRIPTION does not pin a version);
  ## older mirai: a connected daemon is the best available signal.
  f <- get0("daemons_set", envir = asNamespace("mirai"), inherits = FALSE)
  if (is.function(f)) return(isTRUE(f()))
  isTRUE(mirai::status()$connections > 0L)
}

#' Start \code{n_cores} daemons unless some are already set.
#'
#' @return TRUE (invisibly) when this call started the daemons, FALSE when an
#'   existing pool is being reused (the caller must then NOT tear it down).
#' @noRd
.mirai_daemons_start <- function(n_cores) {
  if (.mirai_daemons_active()) {
    .dynhr_inform(sprintf(paste0("Using the mirai daemons already set (%d connected) ",
                                 "instead of starting %d; they are left running."),
                          as.integer(mirai::status()$connections), as.integer(n_cores)))
    return(invisible(FALSE))
  }
  .restore_blas <- .mirai_pin_blas_threads()
  on.exit(.restore_blas(), add = TRUE)
  mirai::daemons(n_cores)
  invisible(TRUE)
}

#' Tear the default daemon pool down only when this caller started it.
#' @noRd
.mirai_daemons_stop <- function(owned) {
  if (isTRUE(owned)) mirai::daemons(NULL)
  invisible(NULL)
}


## --------------------------------------------------------------------------
## Live progress: a nanonext back-channel + a single cli progress bar.
##
## mori shared memory is read-only (ALTREP / copy-on-write) and mirai_map's
## built-in .progress only reports whole-task completion, so daemons stream
## progress to the host over a nanonext push/pull socket on an ephemeral
## loopback port. The host renders ONE cli progress bar -- the only cursor
## model that behaves in RStudio (carriage-return only, no cursor-up), Windows
## conhost, real VT terminals, and piped logs alike: a fixed-width overall bar
## plus a width-aware per-chain token.
##
## MCMC streams the current draw every report interval (fine-grained bar).
## Mode-finding's optimizers (cmaes::cma_es, dfoptim::nmkb) are opaque blocking
## calls with no per-iteration hook, so each chain sends a single "done" ping
## and the bar advances task-by-task.
## --------------------------------------------------------------------------

#' Host: open a nanonext pull socket on an ephemeral loopback port.
#' @return list(sock, url); pass `url` to daemons, keep `sock` to drain.
#' @noRd
.progress_listener <- function() {
  sock <- nanonext::socket("pull")
  nanonext::listen(sock, url = "tcp://127.0.0.1:0", autostart = TRUE)
  list(sock = sock, url = nanonext::opt(sock$listener[[1L]], "url"))
}

#' A small fixed-width progress bar string.
#' @noRd
.progress_bar_str <- function(frac, w = 20L) {
  utf8 <- cli::is_utf8_output()
  on_ch  <- if (utf8) "\u2588" else "#"
  off_ch <- if (utf8) "\u00b7" else "-"
  k <- max(0L, min(w, as.integer(round(frac * w))))
  paste0(strrep(on_ch, k), strrep(off_ch, w - k))
}

#' Fit per-chain tokens to the available width: keep as many as fit, then "+k".
#' @noRd
.progress_fit_tokens <- function(toks, avail) {
  n <- length(toks)
  if (sum(nchar(toks)) + 2L * (n - 1L) <= avail)
    return(paste(toks, collapse = "  "))
  keep <- 0L; used <- 0L
  for (k in seq_along(toks)) {
    add <- nchar(toks[k]) + if (k > 1L) 2L else 0L
    if (used + add > avail - 6L) break
    used <- used + add; keep <- k
  }
  paste0(paste(toks[seq_len(max(1L, keep))], collapse = "  "), "  +", n - keep)
}

#' Render loop for parallel MCMC: one cli bar over total draws, per-chain bars.
#' Returns the collected results (handle[]).
#' @noRd
.render_mcmc_progress <- function(handle, prog_sock, n_chains, total_draws,
                                  render_hz = 8L) {
  draws <- integer(n_chains)                 # latest draw seen per chain
  total <- n_chains * total_draws
  env   <- environment()
  OVERALL_W <- 20L
  overall_bar <- .progress_bar_str(0, OVERALL_W)
  thread_str  <- ""

  refresh <- function(final = FALSE) {
    if (final) draws[] <- total_draws
    overall_bar <<- .progress_bar_str(sum(draws) / total, OVERALL_W)
    fr   <- draws / total_draws
    bars <- vapply(fr, function(f) .progress_bar_str(f, 6L), character(1))
    toks <- if (n_chains <= 8L)
      sprintf("C%d %s%3.0f%%", seq_len(n_chains), bars, 100 * fr)
    else sprintf("C%d %3.0f%%", seq_len(n_chains), 100 * fr)
    avail <- max(10L, cli::console_width() - (OVERALL_W + 34L))
    if (sum(nchar(toks)) + 2L * (n_chains - 1L) > avail)
      toks <- sprintf("C%d %3.0f%%", seq_len(n_chains), 100 * fr)
    thread_str <<- .progress_fit_tokens(toks, avail)
  }
  drain <- function() repeat {
    msg <- nanonext::recv(prog_sock, mode = "serial", block = FALSE)
    if (nanonext::is_error_value(msg)) break
    draws[msg[1L]] <<- msg[2L]
  }

  refresh()
  bar_id <- cli::cli_progress_bar(
    format = paste0("{cli::pb_spin} MCMC {overall_bar} {cli::pb_percent}  ",
                    "| {thread_str} | ETA {cli::pb_eta}"),
    format_done = paste0("{cli::col_green(cli::symbol$tick)} MCMC: ",
                         "{n_chains} chains x {total_draws} draws in {cli::pb_elapsed}."),
    total = total, clear = FALSE, .envir = env)

  delay <- 1 / render_hz
  while (any(mirai::unresolved(handle))) {
    drain(); refresh()
    cli::cli_progress_update(set = min(sum(draws), total - 1L),
                             id = bar_id, .envir = env)
    Sys.sleep(delay)
  }
  drain(); refresh(final = TRUE)
  cli::cli_progress_update(set = total, id = bar_id, .envir = env)
  try(cli::cli_progress_done(id = bar_id, .envir = env), silent = TRUE)
  handle[]
}

#' Render loop for multi-start mode-finding: per-chain progress from the
#' optimizer's evaluation count (fraction in [0,1]); a chain pings 1.0 when it
#' finishes (possibly before its full budget). cli bar total is scaled by 1000
#' so the overall bar advances smoothly with the mean chain fraction.
#' @noRd
.render_mode_progress <- function(handle, prog_sock, n_chains, render_hz = 6L) {
  frac <- numeric(n_chains)                    # latest fraction per chain [0,1]
  env  <- environment()
  SCALE <- 1000L
  OVERALL_W <- 20L
  overall_bar <- .progress_bar_str(0, OVERALL_W)
  thread_str  <- ""

  refresh <- function() {
    ## A chain pings 1.0 only on SUCCESS; one that errors freezes below 1, so a
    ## failed run honestly shows < 100% (never force-completed).
    overall_bar <<- .progress_bar_str(mean(frac), OVERALL_W)
    bars <- vapply(frac, function(f) .progress_bar_str(f, 6L), character(1))
    toks <- if (n_chains <= 8L)
      sprintf("C%d %s%3.0f%%", seq_len(n_chains), bars, 100 * frac)
    else sprintf("C%d %3.0f%%", seq_len(n_chains), 100 * frac)
    avail <- max(10L, cli::console_width() - (OVERALL_W + 34L))
    if (sum(nchar(toks)) + 2L * (n_chains - 1L) > avail)
      toks <- sprintf("C%d %3.0f%%", seq_len(n_chains), 100 * frac)
    thread_str <<- .progress_fit_tokens(toks, avail)
  }
  drain <- function() repeat {
    msg <- nanonext::recv(prog_sock, mode = "serial", block = FALSE)
    if (nanonext::is_error_value(msg)) break
    frac[msg[1L]] <<- max(frac[msg[1L]], msg[2L])   # monotone
  }

  refresh()
  bar_id <- cli::cli_progress_bar(
    format = paste0("{cli::pb_spin} Mode {overall_bar} {cli::pb_percent}  ",
                    "| {thread_str} | {cli::pb_elapsed}"),
    format_done = paste0("{cli::col_green(cli::symbol$tick)} Mode-finding: ",
                         "{sum(frac >= 0.999)}/{n_chains} chains succeeded in {cli::pb_elapsed}."),
    total = SCALE, clear = FALSE, .envir = env)

  delay <- 1 / render_hz
  while (any(mirai::unresolved(handle))) {
    drain(); refresh()
    cli::cli_progress_update(set = min(as.integer(mean(frac) * SCALE), SCALE - 1L),
                             id = bar_id, .envir = env)
    Sys.sleep(delay)
  }
  drain(); refresh()
  cli::cli_progress_update(set = as.integer(mean(frac) * SCALE),
                           id = bar_id, .envir = env)
  try(cli::cli_progress_done(id = bar_id, .envir = env), silent = TRUE)
  handle[]
}


#' Provision a daemon pool with the log-posterior built once per daemon.
#'
#' Starts \code{n_cores} mirai daemons, shares \code{Y} into OS shared memory,
#' and (on each daemon) loads dynhr, maps the shared \code{Y} zero-copy, compiles
#' the model once, and builds the log-posterior closure as \code{.worker_lp} in
#' the daemon's global environment. The caller is responsible for
#' \code{mirai::daemons(NULL)} teardown (typically via \code{on.exit}); the
#' returned share handle must be kept alive until the daemons have finished
#' reading.
#'
#' @param n_cores number of daemons.
#' @param parsed_model parsed (uncompiled) dynare model.
#' @param Y observation matrix.
#' @param prior_spec prior spec data.frame.
#' @param obs_names observed variable names.
#' @param me_variance measurement-error variance forwarded to make_log_posterior.
#' @param me_extra T x n_obs matrix (rows = periods) of per-period extra ME variances (filter_tunes).
#' @param shock_scale T x n_exo matrix (rows = periods) of per-period shock std scale factors.
#' Re-raise a worker version-skew abort from a collected everywhere() result
#'
#' `mirai::everywhere(...)[]` does NOT re-throw a daemon-side error: each one
#' comes back as a `miraiError` value in the result list, and the pool-init
#' code then carried on with daemons whose `.worker_lp` was never built. The
#' `dynhr_error_worker_version_skew` abort raised by `.dynhr_daemon_apply()`
#' (see R/options.R) must reach the caller, so scan the collected values, tear
#' the (unusable) pool down and re-signal it on the host with the same class.
#' Any OTHER daemon-side init error (dynhr not installed in the daemon's
#' library, a model that fails to compile there, ...) used to be ignored, so the
#' run carried on with daemons lacking `.worker_lp` and every task failed later
#' (parallel DIME then read each failure as a rejected proposal). It is now
#' re-signalled as `dynhr_error_daemon_init` carrying the daemon's message.
#'
#' @param res the collected `everywhere()` result (a list).
#' @param owned TRUE when the caller started the pool (tear it down before
#'   aborting); FALSE for a user-owned pool, which is left running.
#' @return `res`, invisibly, when no daemon reported an error.
#' @noRd
.dynhr_raise_worker_skew <- function(res, owned = TRUE) {
  for (x in res) {
    if (inherits(x, "errorValue") &&
        "dynhr_error_worker_version_skew" %in% attr(x, "condition.class")) {
      .mirai_daemons_stop(owned)
      .dynhr_abort(attr(x, "message"), class = "dynhr_error_worker_version_skew")
    }
  }
  bad <- Filter(function(x) inherits(x, "errorValue"), res)
  if (length(bad)) {
    .mirai_daemons_stop(owned)
    .dynhr_abort(sprintf(paste0("mirai daemon pool initialisation failed on %d ",
                                "daemon(s): %s"), length(bad),
                         paste(unique(vapply(bad, function(x)
                           paste(as.character(x), collapse = " "), character(1))),
                           collapse = "; ")),
                 class = "dynhr_error_daemon_init")
  }
  invisible(res)
}

#' Abort when a task of a daemon map failed
#'
#' A task that errors comes back from \code{mirai_map()[]} as an error VALUE;
#' indexing it as a result gave "subscript out of bounds". This raises the
#' daemon's own message, as the serial path would.
#' @param res the collected \code{mirai_map()} result.
#' @param what caller name for the message.
#' @return \code{res}, invisibly, when no task failed.
#' @noRd
.mirai_abort_task_errors <- function(res, what) {
  bad <- which(vapply(res, function(r)
    inherits(r, "miraiError") || inherits(r, "errorValue"), logical(1)))
  if (length(bad))
    .dynhr_abort(sprintf("%s: %d of %d tasks failed on the daemons (task %d: %s)",
                         what, length(bad), length(res), bad[1L],
                         paste(as.character(res[[bad[1L]]]), collapse = " ")),
                 class = "dynhr_error_parallel_task")
  invisible(res)
}

#' Report chains that failed on the daemons of a parallel MCMC run
#'
#' A chain task that errors (or whose daemon dies: `errorValue` 19, connection
#' reset) comes back from `mirai_map()[]` as an error VALUE, not a signalled
#' error. The collectors used to note it with an info-level `.dynhr_cat()` --
#' nothing at all under a quiet verbosity -- and return the surviving chains
#' as if the run were complete (all chains failed => an empty result, no
#' error). The serial path propagates the same error. This surfaces it: a
#' classed warning naming each failed chain, and an abort when no chain
#' survived.
#'
#' @param raw The collected `mirai_map()` result, one element per chain.
#' @param what Caller name for the messages.
#' @return Logical vector, TRUE for each failed chain (invisibly).
#' @noRd
.mirai_report_failed_chains <- function(raw, what) {
  failed <- vapply(raw, function(r)
    inherits(r, "miraiError") || inherits(r, "errorValue"), logical(1))
  if (!any(failed)) return(invisible(failed))
  msgs <- vapply(which(failed), function(i)
    sprintf("chain %d: %s", i, paste(as.character(raw[[i]]), collapse = " ")),
    character(1))
  if (all(failed))
    .dynhr_abort(sprintf("%s: all %d chains failed on the daemons. %s",
                         what, length(raw), paste(msgs, collapse = "; ")),
                 class = "dynhr_error_parallel_chains_failed")
  .dynhr_warn(sprintf(paste0("%s: %d of %d chains failed on the daemons and ",
                             "are DROPPED; the result pools the remaining %d. %s"),
                      what, sum(failed), length(raw), sum(!failed),
                      paste(msgs, collapse = "; ")),
              class = "dynhr_warning_parallel_chain_failed")
  invisible(failed)
}

#' Per-daemon checkpoint config for a parallel multi-chain run
#'
#' The shared \code{meta.rds} is written ONCE here on a fresh run (daemons get
#' \code{write_meta = FALSE} to avoid a multi-writer race); each chain streams
#' to its own \code{chain_<id>.*} files. On a RESUME the meta is verified here
#' (a wrong directory or configuration is refused before any daemon work), and
#' chains with NO state file are listed in \code{fresh_chains}: a chain that
#' failed before its first flush saved nothing, so it is re-run from the start
#' -- with its own seed that is bit-identical to the uninterrupted chain. It
#' used to be sent a resume, fail with "state file not found" and be dropped
#' again, so the resumed run silently stayed one chain short.
#' @param checkpoint the caller's checkpoint list, or NULL.
#' @param sampler "rwmh" or "nuts".
#' @param n_chains number of chains.
#' @return NULL, or the checkpoint list with \code{write_meta = FALSE} and
#'   \code{fresh_chains} (integer chain ids).
#' @noRd
.ckpt_daemon_config <- function(checkpoint, sampler, n_chains) {
  if (is.null(checkpoint)) return(NULL)
  paths <- .ckpt_paths(checkpoint$dir)
  fresh <- integer(0)
  if (!isTRUE(checkpoint$resume)) {
    .ckpt_meta_write(paths$meta, sampler, checkpoint$fingerprint)
  } else {
    meta <- .ckpt_meta_verify(paths$meta, sampler, checkpoint$fingerprint)
    ids <- seq_len(n_chains)
    has_state <- file.exists(vapply(ids, function(k)
      .ckpt_paths(checkpoint$dir, k)$state, character(1)))
    fresh <- ids[!has_state]
    if (length(fresh)) {
      .dynhr_inform(sprintf(paste0("checkpoint resume: chain(s) %s saved no state ",
                                   "(failed before the first flush); re-running ",
                                   "them from the start."),
                            paste(fresh, collapse = ", ")))
      .ckpt_warn_seed_scheme(meta, sprintf("the re-run chain(s) %s",
                                           paste(fresh, collapse = ", ")))
    }
  }
  c(checkpoint, list(write_meta = FALSE, fresh_chains = fresh))
}

#' Pin single-threaded BLAS for daemons spawned by the next mirai::daemons()
#'
#' Daemons inherit the parent's environment at launch, so we cap the BLAS thread
#' count in the parent here and restore it (via the returned closure) once the
#' pool is up. This matters most on macOS, whose default BLAS (Accelerate/vecLib)
#' uses Grand Central Dispatch and IGNORES OPENBLAS_NUM_THREADS: without
#' VECLIB_MAXIMUM_THREADS=1, each of n daemons spawns its own vecLib threads on
#' BLAS-heavy solves and oversubscribes the cores. On NZSIM's near-unit-root
#' mode-Hessian this was a 42x slowdown (1856s -> 44s on 4 cores); each daemon
#' already owns one core, so single-threaded BLAS per daemon is what we want.
#' @noRd
.mirai_blas_pin_vars <- c("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS",
                          "OMP_NUM_THREADS", "MKL_NUM_THREADS")
.mirai_pin_blas_threads <- function() {
  old <- Sys.getenv(.mirai_blas_pin_vars, unset = NA_character_)
  do.call(Sys.setenv,
          stats::setNames(as.list(rep("1", length(.mirai_blas_pin_vars))),
                          .mirai_blas_pin_vars))
  function() for (v in .mirai_blas_pin_vars) {
    if (is.na(old[[v]])) Sys.unsetenv(v)
    else do.call(Sys.setenv, stats::setNames(list(old[[v]]), v))
  }
}

#' @return the mori share handle for \code{Y} (keep alive until daemons finish).
#' @noRd
.mirai_pool_init <- function(n_cores, parsed_model, Y, prior_spec, obs_names,
                             me_variance = 0, me_extra = NULL,
                             shock_scale = NULL,
                             system_priors = NULL,
                             lik_init = "auto",
                             tpf_options = list(),
                             ctx = NULL,
                             filter_method = "auto",
                             singular_obs = "reject") {
  ## Unpack ctx fields when provided (ctx wins over individual args).
  if (!is.null(ctx) && inherits(ctx, "dynhr_estimation_context")) {
    ## Daemons rebuild the Gaussian Kalman posterior from the parsed model. A
    ## context for any other target must ship its closure instead.
    dropped <- c(
      if (!identical(ctx$likelihood, "gaussian"))
        paste0("likelihood = \"", ctx$likelihood, "\""),
      if (!is.null(ctx$ms_spec)) "ms_spec",
      if (!is.null(ctx$ms_struct_spec)) "ms_struct_spec",
      if (!is.null(ctx$infeasible_penalty)) "infeasible_penalty")
    if (length(dropped))
      .dynhr_abort(".mirai_pool_init: the per-daemon posterior cannot carry ",
                   paste(dropped, collapse = ", "), " of `ctx`; pass the ",
                   "built closure as log_post_fn.",
                   class = "dynhr_error_inapplicable_argument")
    me_variance   <- ctx$me_variance
    me_extra      <- ctx$me_extra
    shock_scale   <- ctx$shock_scale
    system_priors <- ctx$system_priors
    lik_init      <- ctx$lik_init    %||% "auto"
    filter_method <- ctx$filter_method %||% "auto"
    singular_obs <- ctx$singular_obs %||% "reject"
    tpf_options   <- ctx$tpf_options %||% list()
  }
  ## Start daemons only when none are set; a user's pool is reused as is.
  .owned <- .mirai_daemons_start(n_cores)

  ## share() places Y in OS shared memory under an auto-generated UUID name
  ## (so repeated pools, mode -> mcmc, never collide on a stale segment) and
  ## returns a shared object that must be kept alive while daemons read it;
  ## shared_name() yields the key the daemons map by.
  sh  <- mori::share(Y)
  key <- mori::shared_name(sh)

  .dynhr_raise_worker_skew(mirai::everywhere(
    {
      suppressMessages(library(dynhr))
      ## Replay the host's dynhr option state FIRST: `.dynhr_opts` is a
      ## namespace-private env, so `dynhr_set_options(power_posterior=,
      ## me_variance=, debug_kf_errors=, ...)` does not survive into a fresh
      ## daemon process on its own. It must land before `.worker_lp` is built,
      ## because the factories resolve their options once at FACTORY time.
      ## `.dynhr_apply` is the HOST's function object (body from the host,
      ## names resolved in this daemon's dynhr), so its worker-version check
      ## runs even when the installed dynhr predates it; it aborts on skew.
      .dynhr_apply(.dynhr_state)
      ## make_log_posterior is internal (non-exported); the `:::` operator does
      ## not resolve it reliably in the installed build, so reach it (and the
      ## compiler) via getFromNamespace, which does.
      .mk_lp <- utils::getFromNamespace("make_log_posterior", "dynhr")
      .cmpl  <- utils::getFromNamespace("compile_model", "dynhr")
      .worker_Y  <- mori::map_shared(key)
      .worker_cm <- .cmpl(parsed_model, verbose = FALSE)
      ## NOTE: `<<-`, not `<-`. A plain assignment inside everywhere() lands in
      ## the expression's local frame, which is reachable by bare-name lexical
      ## lookup but NOT by get0(envir = globalenv()). The mirai_map task bodies
      ## fetch this via get0(globalenv()), so the binding must reach the daemon's
      ## global environment -- `<<-` does that.
      ##
      ## tpf_options is a LIST of extra arguments forwarded to the TPF likelihood
      ## path via `...`. We use do.call() so the list items are spread as
      ## individual named arguments, not passed as a single `tpf_options=` arg.
      ## filter_method is passed only when forced: a daemon on an older
      ## installed dynhr (version skew) has no such formal, and "auto" is
      ## its behaviour anyway.
      .worker_lp <<- do.call(.mk_lp,
        c(list(parsed_model, .worker_Y, prior_spec, obs_names,
               .worker_cm, me_variance = me_variance,
               me_extra = me_extra,
               shock_scale = shock_scale,
               system_priors = system_priors,
               lik_init = lik_init),
          if (!identical(filter_method, "auto"))
            list(filter_method = filter_method),
          if (!identical(singular_obs, "reject"))
            list(singular_obs = singular_obs),
          tpf_options))
      ## Stash the ingredients make_posterior_grad() needs (parsed model,
      ## compiled model, mapped Y) as daemon globals too, so a chain task can
      ## build the analytic-gradient closure on demand without re-shipping or
      ## recompiling. Cheap: .worker_model is the lightweight parsed model
      ## (already a free variable here) and .worker_cm/.worker_Y are already
      ## built/mapped above for .worker_lp.
      .worker_model <<- parsed_model
      .worker_cm    <<- .worker_cm
      .worker_Y     <<- .worker_Y
      ## The P0 initialisation .worker_lp was built with: a gradient closure
      ## built on this daemon must differentiate the SAME likelihood, so the
      ## chain / mode tasks pass it to make_posterior_grad(lik_init =).
      ## (An explicit global-env assign: the tasks read it with get0().)
      assign(".worker_lik_init", lik_init, envir = globalenv())
    },
    .args = list(parsed_model = parsed_model, key = key,
                 prior_spec = prior_spec, obs_names = obs_names,
                 me_variance = me_variance, me_extra = me_extra,
                 shock_scale = shock_scale,
                 system_priors = system_priors,
                 lik_init = lik_init,
                 filter_method = filter_method,
                 tpf_options = tpf_options,
                 singular_obs = singular_obs,
                 .dynhr_state = .dynhr_daemon_state(),
                 .dynhr_apply = .dynhr_daemon_apply)
  )[], owned = .owned)
  ## ^ COLLECT (block) the everywhere() init. It recompiles the model on every
  ## daemon (seconds of work); leaving it uncollected returns while daemons are
  ## still initialising, and the in-flight init tasks' NNG contexts dangle if a
  ## later daemons() teardown races them -- the mechanism behind the intermittent
  ## 16-daemon dispatch hang (host pthread spins at 100%, daemons sit idle). The
  ## `[]` adds no wall-time (work queued after init already waits for it) and
  ## guarantees every daemon is ready before any task is dispatched.

  sh
}


#' Re-bind .worker_lp on an EXISTING daemon pool with a different lik_init.
#'
#' The expensive part of \code{.mirai_pool_init} is the per-daemon model
#' recompile (\code{.worker_cm}) and the shared-memory map of Y (\code{.worker_Y}).
#' The log-posterior closure \code{.worker_lp} -- which carries \code{lik_init} --
#' is cheap to rebuild from those. When successive mode-finding stages need
#' different filters (seed/Hessian at interior points want "stationary"; the
#' mode-search wants the robust "auto"), this lets a SINGLE pool serve all of
#' them: compile the model once, re-bind \code{.worker_lp} between stages, tear
#' the pool down once. Reuses the \code{.worker_model}/\code{.worker_cm}/
#' \code{.worker_Y} daemon globals set by \code{.mirai_pool_init}; does NOT
#' recompile or re-share. The caller must have a live pool (\code{.mirai_pool_init}
#' already run) and owns teardown.
#'
#' @return invisibly NULL.
#' @noRd
.mirai_rebind_worker_lp <- function(prior_spec, obs_names, me_variance = 0,
                                    me_extra = NULL, shock_scale = NULL,
                                    system_priors = NULL, lik_init = "auto",
                                    tpf_options = list(),
                                    filter_method = "auto",
                                    singular_obs = "reject") {
  .dynhr_raise_worker_skew(mirai::everywhere(
    {
      ## Re-apply the host option state before rebuilding the closure: the
      ## caller may have changed dynhr_set_options() between stages, and the
      ## factories resolve their options once at factory time (see
      ## .dynhr_daemon_state). Host function object: see .mirai_pool_init.
      .dynhr_apply(.dynhr_state)
      .mk_lp <- utils::getFromNamespace("make_log_posterior", "dynhr")
      ## Reuse the already-compiled model + mapped Y from the daemon globals;
      ## only the lik_init (and thus the filter setup) changes. `<<-` for the
      ## same global-env reason as in .mirai_pool_init.
      .worker_lp <<- do.call(.mk_lp,
        c(list(.worker_model, .worker_Y, prior_spec, obs_names,
               .worker_cm, me_variance = me_variance,
               me_extra = me_extra, shock_scale = shock_scale,
               system_priors = system_priors, lik_init = lik_init),
          if (!identical(filter_method, "auto"))
            list(filter_method = filter_method),
          if (!identical(singular_obs, "reject"))
            list(singular_obs = singular_obs),
          tpf_options))
      ## Kept in step with .worker_lp (see .mirai_pool_init).
      assign(".worker_lik_init", lik_init, envir = globalenv())
    },
    .args = list(prior_spec = prior_spec, obs_names = obs_names,
                 me_variance = me_variance, me_extra = me_extra,
                 shock_scale = shock_scale, system_priors = system_priors,
                 lik_init = lik_init, tpf_options = tpf_options,
                 filter_method = filter_method,
                 singular_obs = singular_obs,
                 .dynhr_state = .dynhr_daemon_state(),
                 .dynhr_apply = .dynhr_daemon_apply)
  )[], owned = FALSE)  # the caller owns (and tears down) the pool
  invisible(NULL)
}


#' Bind the exact log-posterior gradient on every daemon of a live pool
#'
#' For the parallel Step-6 Hessian from the gradient
#' (\code{grad_hessian_mirai()}): builds \code{.worker_grad} on each daemon
#' with \code{make_posterior_grad()} from the daemon globals
#' \code{.mirai_pool_init} set (\code{.worker_model}, \code{.worker_cm},
#' \code{.worker_Y}) and the P0 initialisation \code{.worker_lp} is bound
#' with (\code{.worker_lik_init}), so it is the gradient of the SAME
#' posterior the daemon evaluates. Pass the target arguments
#' \code{.worker_lp} was (re-)bound with. The binding is cleared first: a
#' daemon whose build fails is left with none (its gradient tasks then return
#' NA) rather than with a stale one from an earlier stage.
#'
#' @return The resolved \code{grad_method} of the gradient (one daemon's),
#'   or \code{NA_character_} when none could be built.
#' @noRd
.mirai_bind_worker_grad <- function(prior_spec, obs_names, me_variance = 0,
                                    me_extra = NULL, shock_scale = NULL,
                                    system_priors = NULL) {
  mirai::everywhere(
    {
      assign(".worker_grad", NULL, envir = globalenv())
      .mkg <- utils::getFromNamespace("make_posterior_grad", "dynhr")
      .li  <- get0(".worker_lik_init", envir = globalenv(), inherits = FALSE)
      if (is.null(.li)) .li <- "auto"
      assign(".worker_grad",
             .mkg(get0(".worker_model", envir = globalenv(), inherits = FALSE),
                  get0(".worker_Y", envir = globalenv(), inherits = FALSE),
                  prior_spec, obs_names,
                  get0(".worker_cm", envir = globalenv(), inherits = FALSE),
                  me_variance = me_variance, me_extra = me_extra,
                  shock_scale = shock_scale, system_priors = system_priors,
                  lik_init = .li,
                  ## the Whittle debias .worker_lp was built with
                  debias = utils::getFromNamespace(".whittle_debias_resolve",
                                                   "dynhr")(
                    get0(".worker_lp", envir = globalenv(), inherits = FALSE))),
             envir = globalenv())
    },
    .args = list(prior_spec = prior_spec, obs_names = obs_names,
                 me_variance = me_variance, me_extra = me_extra,
                 shock_scale = shock_scale, system_priors = system_priors)
  )[]
  gm <- mirai::mirai(
    attr(get0(".worker_grad", envir = globalenv(), inherits = FALSE),
         "grad_method"))[]
  if (is.character(gm) && length(gm) == 1L) gm else NA_character_
}


#' Run RWMH chains in parallel on a mirai daemon pool.
#'
#' Drop-in replacement for \code{run_mcmc_parallel()} (PSOCK). Each chain's task
#' reproduces the sequential loop of \code{estimate_model()}
#' (\code{.run_mcmc()}) exactly -- \code{set.seed()} with chain k's
#' child seed (\code{.child_seeds(seed_base, n_chains, "mcmc_chains")[k]}),
#' compute the dispersed start, then draw with \code{rwmh()} continuing from that
#' RNG state -- so a mirai run is bit-for-bit identical to those chains under
#' matched seeds. The serial RWMH loop of \code{run_posterior_estimation()}
#' (\code{.run_rwmh_batch()}) seeds and disperses its chains differently, so
#' its draws are not the same as this function's. No \code{dynhr_files} sourcing: daemons load the
#' installed package and compile once via \code{\link{.mirai_pool_init}}.
#'
#' @param parsed_model parsed dynare model.
#' @param Y observation matrix.
#' @param prior_spec prior spec data.frame.
#' @param obs_names observed variable names.
#' @param theta_mode mode vector (chain 1 start; centre for chains 2..N).
#' @param Sigma_prop proposal covariance.
#' @param n_chains number of chains.
#' @param n_draws post-burn draws per chain.
#' @param n_burn burn-in draws per chain.
#' @param mh_scale initial RWMH scale (\code{rwmh()}'s \code{scale}, same
#'   meaning). \code{NULL} (the default) = \code{2.38 / sqrt(d)}, d =
#'   \code{ceiling(n_par / n_blocks)}, resolved on the host exactly as the
#'   serial \code{rwmh()} resolves it.
#' @param target_accept target acceptance rate (\code{rwmh()}'s
#'   \code{target_rate}; same default).
#' @param adapt_every adapt scale every N draws (same default as
#'   \code{rwmh()}).
#' @param seed_base base RNG seed (chain k uses its k-th child seed, see
#'   \code{.child_seeds()}); NULL (the default) = the \code{seed_base} option
#'   (42L unless set).
#' @param n_cores worker count (NULL = auto, capped at n_chains).
#' @param me_variance measurement-error variance.
#' @param me_extra T x n_obs matrix (rows = periods) of per-period extra ME variances (filter_tunes).
#' @param log_post_fn optional pre-built log-posterior closure. When supplied,
#'   the pool ships this closure once via \code{\link{.mirai_pool_closure}}
#'   instead of recompiling a standard Gaussian posterior per daemon via
#'   \code{\link{.mirai_pool_init}} -- the path for OBC/PKF and cumulant
#'   models, where \code{parsed_model}/\code{Y}/\code{obs_names} may be NULL.
#' @param transform Optional "dynhr_param_transform" object (from
#'   \code{\link{build_param_transform}}). When non-NULL (opt-in), each
#'   chain's \code{rwmh()} call receives \code{transform = transform} and
#'   \code{Sigma_prop} is interpreted as an ETA-SPACE covariance (the
#'   delta-method conversion is the caller's responsibility, as on the
#'   serial path -- see \code{run_posterior_estimation}'s
#'   \code{Sigma_prop_eta}). Dispersed starting points for chains 2..N are
#'   drawn in eta-space (\code{transform$to_unconstrained(theta_mode) +
#'   0.5 * chol(Sigma_prop) \%*\% z}, no boundary clamping -- eta has no
#'   boundary) and mapped back to theta-space via
#'   \code{transform$to_constrained()} for \code{rwmh()}'s \code{theta0}
#'   argument (which is always theta-space; \code{rwmh()} transforms
#'   internally). \code{transform} is a plain S3 list of closures and
#'   serializes to the daemons like any other free variable. Chain and
#'   \code{logpost_trace} are returned in theta-space, as on the serial path.
#' @param adapt_cov Opt-in (default \code{FALSE}); forwarded to each chain's
#'   \code{rwmh()} call -- Haario et al. (2001) adaptive proposal covariance
#'   (see \code{rwmh}'s `adapt_cov`).
#' @param n_blocks Opt-in (default \code{1L}); forwarded to each chain's
#'   \code{rwmh()} call -- randomized parameter blocking (see
#'   \code{rwmh}'s `n_blocks`).
#' @return list(chains, chain_stats, wall_time, n_cores) -- matches
#'   run_mcmc_parallel().
#' @noRd
run_mcmc_mirai <- function(
    parsed_model = NULL, Y = NULL, prior_spec, obs_names = NULL,
    theta_mode, Sigma_prop,
    n_chains      = 4L,
    n_draws       = 100000L,
    n_burn        = 50000L,
    mh_scale      = NULL,
    target_accept = .rwmh_target_rate,
    adapt_every   = .rwmh_adapt_every,
    seed_base     = NULL,
    n_cores       = NULL,
    me_variance   = 0,
    me_extra      = NULL,
    shock_scale   = NULL,
    log_post_fn   = NULL,
    transform     = NULL,
    adapt_cov     = FALSE,
    n_blocks      = 1L,
    system_priors = NULL,
    lik_init      = "auto",
    filter_method = "auto",
    singular_obs = "reject",
    tpf_options   = list(),
    gradient_policy = "auto",
    ctx           = NULL,
    checkpoint    = NULL,
    progress      = interactive()
) {
  ## Unpack ctx fields when provided (ctx wins over individual args).
  if (!is.null(ctx) && inherits(ctx, "dynhr_estimation_context")) {
    me_variance     <- ctx$me_variance
    me_extra        <- ctx$me_extra
    shock_scale     <- ctx$shock_scale
    system_priors   <- ctx$system_priors
    lik_init        <- ctx$lik_init        %||% "auto"
    filter_method   <- ctx$filter_method   %||% "auto"
    singular_obs <- ctx$singular_obs %||% "reject"
    tpf_options     <- ctx$tpf_options     %||% list()
    gradient_policy <- ctx$gradient_policy %||% "auto"
  }
  ## NULL: the seed_base option (registry default 42L), so options(seed_base)
  ## and a spec's compute$seed (the stage option store) reach every chain.
  seed_base <- .dynhr_opt("seed_base", seed_base)
  ## Resolve the default scale HERE, not on the daemons: they run the
  ## INSTALLED rwmh(), whose default may differ from this build's.
  if (is.null(mh_scale))
    mh_scale <- .rwmh_default_scale(length(theta_mode), as.integer(n_blocks))
  n_cores <- .mirai_n_cores(n_cores, n_chains)
  .dynhr_cat(sprintf("  Parallel MCMC (mirai): %d chains on %d daemons\n",
              n_chains, n_cores))
  .dynhr_cat(sprintf("  Per chain: %gk draws + %gk burn-in\n",
              n_draws / 1000, n_burn / 1000))

  t_init <- proc.time()
  sh <- NULL
  ## Reuse daemons the user already set (and leave them running); tear
  ## down only a pool started here. Flag fixed BEFORE provisioning.
  owns_pool <- !.mirai_daemons_active()
  on.exit({ .mirai_daemons_stop(owns_pool); if (!is.null(sh)) rm(sh) }, add = TRUE)
  if (!is.null(log_post_fn)) {
    .mirai_pool_closure(n_cores, log_post_fn)
  } else {
    sh <- .mirai_pool_init(n_cores, parsed_model, Y, prior_spec, obs_names,
                           me_variance, me_extra = me_extra,
                           shock_scale = shock_scale,
                           system_priors = system_priors,
                           lik_init = lik_init,
                           filter_method = filter_method,
                           singular_obs = singular_obs,
                           tpf_options = tpf_options)
  }
  .dynhr_cat(sprintf("  Daemon init: %.1f sec (load + compile + lp_fn)\n",
              (proc.time() - t_init)[["elapsed"]]))

  ## Live progress back-channel (host pull socket); daemons dial `prog_url`.
  prog_url <- NULL
  if (isTRUE(progress)) {
    pl <- .progress_listener(); prog_sock <- pl$sock; prog_url <- pl$url
    on.exit(try(nanonext::reap(prog_sock), silent = TRUE), add = TRUE)
  }

  total_draws <- n_draws + n_burn
  t_global <- Sys.time()

  ## One task per chain. The body mirrors the sequential .run_mcmc() loop body
  ## for exact RNG parity. .worker_lp is the daemon-local log-posterior.
  ##
  ## Per-chain seeds for TPF closures:
  ## When log_post_fn is a TPF closure built with seed = NULL, the R RNG state
  ## set below drives each chain's particle paths independently -- chains are
  ## NOT identical.
  ## When log_post_fn is a TPF closure built with a non-NULL seed (frozen), the
  ## closure calls set.seed(seed) at each theta evaluation, making all chains'
  ## particle paths deterministic and identical.  For PMCMC independence, build
  ## the closure with seed = NULL (the preflight always does this).
  ## Full correlated pseudo-marginal (CPM, Deligiannidis et al.) with per-step
  ## correlated seeds is deferred -- see NEWS.md.
  chain_task <- function(ch) {
    log_post_fn <- get0(".worker_lp", envir = globalenv(), inherits = FALSE)
    run_rwmh    <- utils::getFromNamespace("rwmh", "dynhr")
    ## mirai daemons default to the L'Ecuyer-CMRG generator; the sequential
    ## reference (and the rest of dynhr) uses Mersenne-Twister. Match it before
    ## seeding so a mirai chain reproduces the sequential chain bit-for-bit.
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    set.seed(chain_seeds[ch])
    if (ch == 1L) {
      th0 <- theta_mode
    } else if (!is.null(transform)) {
      ## Disperse in eta-space (Sigma_prop here is Sigma_prop_eta) and map
      ## back to theta-space; eta has no boundary, so no clamping is needed.
      eta_mode <- transform$to_unconstrained(theta_mode)
      L   <- t(chol(Sigma_prop))
      z   <- rnorm(length(theta_mode))
      eta0 <- eta_mode + 0.5 * as.numeric(L %*% z)
      names(eta0) <- names(theta_mode)
      th0 <- transform$to_constrained(eta0)
    } else {
      L  <- t(chol(Sigma_prop))
      z  <- rnorm(length(theta_mode))
      th0 <- theta_mode + 0.5 * as.numeric(L %*% z)
      names(th0) <- names(theta_mode)
      for (i in seq_along(th0)) {
        th0[i] <- max(th0[i], prior_spec$lower[i] + 1e-6)
        th0[i] <- min(th0[i], prior_spec$upper[i] - 1e-6)
      }
    }
    lp0 <- log_post_fn(th0)$logpost
    if (!is.finite(lp0)) th0 <- theta_mode

    ## Build a progress reporter that streams the current draw to the host.
    ## rwmh calls progressor(message = "Ch<id> <i>/<n> ...") at each report
    ## interval; we parse <i> out and push c(ch, i). Side-effect only, so RNG
    ## parity with the sequential path is untouched. The push socket is opened
    ## once and reused; block=200 lets an early ping wait briefly for the pipe.
    progr <- NULL
    if (!is.null(prog_url)) {
      .psock <- nanonext::socket("push")
      nanonext::dial(.psock, url = prog_url, autostart = TRUE)
      on.exit(try(nanonext::reap(.psock), silent = TRUE), add = TRUE)
      progr <- function(message = NULL, amount = 1) {
        mm <- regmatches(message, regexec("([0-9]+)/([0-9]+)", message))[[1L]]
        if (length(mm) == 3L)
          nanonext::send(.psock, c(ch, as.integer(mm[2L])),
                         mode = "serial", block = 200)
      }
    }

    ## The per-daemon checkpoint config is `ckpt_daemon` (write_meta = FALSE,
    ## fresh_chains), NOT `checkpoint`: chain_task's enclosure is this frame,
    ## whose `checkpoint` (the caller's list) shadows a `checkpoint` passed
    ## through mirai_map's `...` -- so the daemon config never arrived.
    ## A chain that died before its first checkpoint flush has no state file:
    ## run it fresh (bit-identical to the uninterrupted chain), not "resume".
    ck <- ckpt_daemon
    if (!is.null(ck) && ch %in% ck$fresh_chains) ck$resume <- FALSE
    t0  <- proc.time()[["elapsed"]]
    res <- run_rwmh(log_post_fn, th0, Sigma_prop,
                    n_draws     = total_draws,
                    n_burn      = n_burn,
                    scale       = mh_scale,
                    target_rate = target_accept,
                    adapt_every = adapt_every,
                    verbose     = FALSE,
                    progressor  = progr,
                    chain_id    = ch,
                    transform   = transform,
                    adapt_cov   = adapt_cov,
                    n_blocks    = n_blocks,
                    checkpoint  = ck)
    list(chain_id = ch, result = res,
         elapsed_min = (proc.time()[["elapsed"]] - t0) / 60)
  }

  ## Checkpoint: write the shared meta.rds ONCE here (the daemons set
  ## write_meta = FALSE to avoid a multi-writer race) and ship a per-daemon
  ## config. Each chain streams to its own chain_<id>.* files, so parallel
  ## writes never collide (parallel-safe by construction).
  ckpt_daemon <- .ckpt_daemon_config(checkpoint, "rwmh", n_chains)

  ## Per-chain seeds: child ch of seed_base (stream "mcmc_chains"), derived on
  ## the host -- identical to the sequential .run_mcmc() / NUTS chains.
  chain_seeds <- .child_seeds(seed_base, n_chains, "mcmc_chains")

  ## chain_task references these as FREE variables (not formals), so they go
  ## through `...` -- mirai_map injects `...` objects into the task's evaluation
  ## environment, whereas `.args` would be matched as call arguments and error
  ## with "unused argument". `transform` (when non-NULL) is a plain S3 list of
  ## closures over local data and serializes like any other free variable.
  m_handle <- mirai::mirai_map(
    seq_len(n_chains), chain_task,
    chain_seeds = chain_seeds, theta_mode = theta_mode,
    Sigma_prop = Sigma_prop, prior_spec = prior_spec,
    total_draws = total_draws, n_burn = n_burn,
    mh_scale = mh_scale, target_accept = target_accept,
    adapt_every = adapt_every, prog_url = prog_url,
    transform = transform,
    adapt_cov = adapt_cov, n_blocks = n_blocks,
    ckpt_daemon = ckpt_daemon
  )

  ## Collect: with a live bar, the render loop drains the socket while polling;
  ## otherwise just block on the results.
  raw <- if (isTRUE(progress))
    .render_mcmc_progress(m_handle, prog_sock, n_chains, total_draws)
  else m_handle[]

  wall_min <- as.numeric(difftime(Sys.time(), t_global, units = "mins"))
  .dynhr_cat(sprintf("  All chains complete. Wall time: %.1f min\n", wall_min))

  chains <- vector("list", n_chains)
  chain_stats <- data.frame(
    chain = integer(), accept_rate = numeric(),
    final_logpost = numeric(), final_scale = numeric(),
    elapsed_min = numeric(), stringsAsFactors = FALSE
  )
  failed <- .mirai_report_failed_chains(raw, "run_mcmc_mirai")
  for (r in raw[!failed]) {
    ch <- r$chain_id
    chains[[ch]] <- r$result
    chain_stats <- rbind(chain_stats, data.frame(
      chain         = ch,
      accept_rate   = r$result$acceptance_rate,
      final_logpost = tail(r$result$post_logpost, 1),
      final_scale   = r$result$scale,
      elapsed_min   = r$elapsed_min,
      stringsAsFactors = FALSE
    ))
  }

  list(chains = chains, chain_stats = chain_stats,
       wall_time = wall_min, n_cores = n_cores)
}


#' Run NUTS chains in parallel on a mirai daemon pool.
#'
#' K independent NUTS chains, one mirai task each, share a single daemon pool
#' that either compiles the (Gaussian) posterior once per daemon via
#' \code{\link{.mirai_pool_init}}, or -- when \code{log_post_fn} is supplied --
#' ships an already-built log-posterior closure once via
#' \code{\link{.mirai_pool_closure}} (the path for OBC/PKF and cumulant
#' models). Chain 1 starts at \code{theta_mode}; chains 2..N at dispersed
#' starts (\code{0.5 * chol(Sigma_prop) \%*\% z}, clamped to the prior box).
#' Every chain is preconditioned with a diagonal mass matrix
#' \code{1/diag(Sigma_prop)}, so \code{Sigma_prop} should be shaped like the
#' posterior covariance. \code{run_posterior_estimation()} passes the same
#' matrix the serial NUTS path builds its mass from: the sampler's own
#' \code{Sigma_prop}, else \code{mode_result$Sigma_prop_eta} at a bound mode,
#' else the mode's \code{Sigma_prop} (the inverse Hessian scaled by
#' \eqn{2.38^2 / n_{par}}; eta-space by the delta method under
#' \code{transform_params}).
#'
#' @param parsed_model parsed dynare model.
#' @param Y observation matrix.
#' @param prior_spec prior spec data.frame.
#' @param obs_names observed variable names.
#' @param theta_mode mode vector (chain 1 start; centre for chains 2..N).
#' @param Sigma_prop posterior-covariance estimate (mass + dispersion source).
#' @param n_chains number of chains.
#' @param n_draws post-warmup draws per chain.
#' @param n_warmup warmup iterations per chain (step-size + mass adaptation).
#' @param max_treedepth maximum NUTS tree depth.
#' @param target_accept dual-averaging target acceptance rate.
#' @param seed_base base RNG seed (chain k uses its k-th child seed, see
#'   \code{.child_seeds()}); NULL (the default) = the \code{seed_base} option
#'   (42L unless set).
#' @param n_cores worker count (NULL = auto, capped at n_chains).
#' @param me_variance measurement-error variance.
#' @param me_extra T x n_obs matrix (rows = periods) of per-period extra ME variances (filter_tunes).
#' @param log_post_fn optional pre-built log-posterior closure. When supplied,
#'   the pool ships this closure once via \code{\link{.mirai_pool_closure}}
#'   instead of recompiling a standard Gaussian posterior per daemon via
#'   \code{\link{.mirai_pool_init}} -- the path for OBC/PKF and cumulant
#'   models, where \code{parsed_model}/\code{Y}/\code{obs_names} may be NULL.
#' @param transform Optional "dynhr_param_transform" object (from
#'   \code{\link{build_param_transform}}). When non-NULL (opt-in), each
#'   chain's \code{dynhr_nuts()} call receives \code{transform = transform}
#'   (which expects a THETA-space \code{theta_init} and transforms
#'   internally -- see \code{dynhr_nuts}'s `transform` doc). \code{Sigma_prop}
#'   (and hence \code{mass_diag = 1/diag(Sigma_prop)}) is interpreted as an
#'   ETA-SPACE quantity -- the delta-method conversion from the theta-space
#'   proposal covariance is the caller's responsibility, as on the serial
#'   path (see \code{run_posterior_estimation}'s \code{Sigma_prop_eta} /
#'   eta-space \code{nuts_mass}). Dispersed starting points for chains 2..N
#'   are drawn in eta-space (\code{transform$to_unconstrained(theta_mode) +
#'   0.5 * chol(Sigma_prop) \%*\% z}, no boundary clamping) and mapped back to
#'   theta-space via \code{transform$to_constrained()} before being passed as
#'   \code{theta_init}. \code{transform} is a plain S3 list of closures over
#'   local data and serializes to the daemons like any other free variable.
#'   Chains and traces are returned in theta-space, as on the serial path.
#' @param analytic_grad Opt-in (default \code{FALSE}). When \code{TRUE} and
#'   the daemon pool was provisioned via \code{\link{.mirai_pool_init}} (i.e.
#'   \code{log_post_fn} is \code{NULL}, the standard-Gaussian path with a
#'   compiled model), each chain task builds an analytic/implicit gradient
#'   closure via \code{\link{make_posterior_grad}} from the daemon globals
#'   bound by \code{.mirai_pool_init} (\code{.worker_model}, \code{.worker_Y},
#'   \code{.worker_cm}, and \code{.worker_lik_init}: the \code{lik_init} the
#'   daemon log-posterior was built with, so the gradient is of the same
#'   likelihood), once per chain task, and passes it as \code{grad_fn}
#'   to \code{\link{dynhr_nuts}}. The closure is the THETA-space gradient:
#'   when \code{transform} is non-NULL, \code{dynhr_nuts} composes it with
#'   \code{make_transformed_grad} (chain rule + log-Jacobian term) itself,
#'   matching the serial path. Has no effect (silently
#'   ignored) when \code{log_post_fn} is supplied -- OBC/PKF and cumulant
#'   models have no analytic gradient.
#'
#'   Per-chain rebuild, not per-daemon caching: building the gradient closure
#'   does one model solve (and, for \code{grad_method = "implicit"}, one
#'   \code{solution_derivatives()} factorization) -- comparable to or cheaper
#'   than a single \code{dynhr_nuts} iteration -- and with typical
#'   \code{n_chains <= n_cores} each daemon serves one chain, so the rebuild
#'   cost is negligible relative to \code{n_draws + n_warmup} NUTS
#'   iterations. \code{.mirai_pool_init}'s \code{everywhere()} block runs once
#'   at pool provisioning, before chain assignment is known, so there is no
#'   natural place to build a per-daemon gradient cache there; a "first call
#'   on this daemon populates a global" cache inside the chain task itself
#'   would only help when \code{n_chains > n_cores} (multiple chains per
#'   daemon) and is left as a future optimisation if profiling shows it
#'   matters.
#' @param grad_method \code{"auto"} (default), \code{"hybrid"}, \code{"implicit"},
#'   \code{"adjoint"} or \code{"adjoint_solution"} (see \code{\link{make_posterior_grad}}); forwarded
#'   to \code{\link{make_posterior_grad}} when \code{analytic_grad = TRUE}.
#' @param progress show the live progress bar.
#' @param adapt Warmup adaptation across chains. \code{"independent"}
#'   (default, unchanged): every chain adapts its own step size and metric.
#'   \code{"pooled"} (opt-in; Lao 2026, arXiv:2607.23788): the chains are
#'   warmed up in lockstep as ONE daemon task -- one shared step size (dual
#'   averaging on the chains' mean acceptance statistic) and ONE common metric
#'   estimated at each window endpoint of Lao's dimension-derived schedule from
#'   all chains' pooled, per-chain-centred warmup draws (and scores for
#'   \code{"lowrank"}/\code{"fisher_diag"}); see
#'   \code{.nuts_pooled_warmup()} (R/sampler-nuts-pooled.R). Step size and
#'   metric are then frozen and shared, and the chains sample in parallel (one
#'   task each) from the same starts and RNG streams as the independent path.
#'   Warmup wall time is serial over chains. \code{metric} must be
#'   \code{"diagonal"}, \code{"fisher_diag"} or \code{"lowrank"} (the
#'   controller's diagonal -> low-rank promotion); \code{checkpoint} is not
#'   supported. The return value gains \code{$adaptation} (frozen step size,
#'   inverse mass, per-window evidence, advice).
#' @return list(chains, chain_stats, wall_time, n_cores) -- matches
#'   run_mcmc_mirai (chain_stats also carries n_divergent, mean_treedepth).
#' @noRd
run_nuts_mirai <- function(
    parsed_model = NULL, Y = NULL, prior_spec, obs_names = NULL,
    theta_mode, Sigma_prop,
    n_chains      = 4L,
    n_draws       = 1000L,
    n_warmup      = 1000L,
    max_treedepth = 8L,
    target_accept = 0.80,
    seed_base     = NULL,
    n_cores       = NULL,
    me_variance   = 0,
    me_extra      = NULL,
    shock_scale   = NULL,
    log_post_fn   = NULL,
    transform     = NULL,
    analytic_grad = FALSE,
    grad_method   = c("auto", "hybrid", "implicit", "adjoint", "adjoint_solution"),
    system_priors = NULL,
    lik_init      = "auto",
    filter_method = "auto",
    singular_obs = "reject",
    tpf_options   = list(),
    gradient_policy = "auto",
    ctx           = NULL,
    checkpoint    = NULL,
    progress      = interactive(),
    ## Adapted metric forwarded to every chain's dynhr_nuts(): "diagonal"
    ## (default), "warmup_dense", "fisher_diag" or "lowrank". A fixed dense
    ## metric (M_inv) is not shipped on this path.
    metric        = c("diagonal", "warmup_dense", "fisher_diag", "lowrank"),
    adapt         = c("independent", "pooled")
) {
  grad_method <- match.arg(grad_method)
  metric      <- match.arg(metric)
  adapt       <- match.arg(adapt)
  pooled      <- identical(adapt, "pooled")
  if (pooled && identical(metric, "warmup_dense"))
    .dynhr_abort("adapt = \"pooled\" supports metric = \"diagonal\", \"fisher_diag\" ",
                 "or \"lowrank\", not \"warmup_dense\".",
                 class = "dynhr_error_invalid_argument")
  if (pooled && !is.null(checkpoint))
    .dynhr_abort("adapt = \"pooled\" does not support `checkpoint`.",
                 class = "dynhr_error_invalid_argument")
  ## Unpack ctx fields when provided (ctx wins over individual args).
  likelihood  <- "gaussian"
  freq_band   <- c(0, pi)
  if (!is.null(ctx) && inherits(ctx, "dynhr_estimation_context")) {
    me_variance     <- ctx$me_variance
    me_extra        <- ctx$me_extra
    shock_scale     <- ctx$shock_scale
    system_priors   <- ctx$system_priors
    likelihood      <- ctx$likelihood      %||% "gaussian"
    freq_band       <- ctx$freq_band       %||% c(0, pi)
    lik_init        <- ctx$lik_init        %||% "auto"
    filter_method   <- ctx$filter_method   %||% "auto"
    singular_obs <- ctx$singular_obs %||% "reject"
    tpf_options     <- ctx$tpf_options     %||% list()
    gradient_policy <- ctx$gradient_policy %||% "auto"
  }
  ## Guard centralised via .ctx_allows_analytic_gradient (me_extra/shock_scale
  ## are supported by the tv-aware tangent/adjoint path since then).
  if (isTRUE(analytic_grad)) {
    .tmp_ctx_nuts <- estimation_context(
      me_extra    = me_extra,
      shock_scale = shock_scale,
      likelihood  = likelihood
    )
    if (!.ctx_allows_analytic_gradient(.tmp_ctx_nuts, parsed_model)) {
      .dynhr_warn("run_nuts_mirai: analytic_grad ignored (this model or likelihood ",
              "is not supported by the analytic gradient path). Using the ",
              "numerical gradient.", call. = FALSE)
      analytic_grad <- FALSE
    }
    rm(.tmp_ctx_nuts)
  }
  ## NULL: the seed_base option (registry default 42L), so options(seed_base)
  ## and a spec's compute$seed (the stage option store) reach every chain.
  seed_base <- .dynhr_opt("seed_base", seed_base)
  n_cores <- .mirai_n_cores(n_cores, n_chains)
  .dynhr_cat(sprintf("  Parallel NUTS (mirai): %d chains on %d daemons\n",
              n_chains, n_cores))
  .dynhr_cat(sprintf("  Per chain: %d draws + %d warmup (max_treedepth=%d)\n",
              n_draws, n_warmup, max_treedepth))

  ## NOTE: when `transform` is non-NULL, Sigma_prop is the ETA-SPACE
  ## proposal covariance (already delta-method converted by the caller), so
  ## mass_diag here is correctly an eta-space mass matrix without further
  ## conversion -- mirroring the serial path's `nuts_mass / d_vec_nuts^2`.
  mass_diag <- 1 / pmax(diag(Sigma_prop), 1e-12)

  t_init <- proc.time()
  sh <- NULL
  ## Reuse daemons the user already set (and leave them running); tear
  ## down only a pool started here. Flag fixed BEFORE provisioning.
  owns_pool <- !.mirai_daemons_active()
  on.exit({ .mirai_daemons_stop(owns_pool); if (!is.null(sh)) rm(sh) }, add = TRUE)
  if (!is.null(log_post_fn)) {
    .mirai_pool_closure(n_cores, log_post_fn)
  } else {
    sh <- .mirai_pool_init(n_cores, parsed_model, Y, prior_spec, obs_names,
                           me_variance, me_extra = me_extra,
                           shock_scale = shock_scale,
                           system_priors = system_priors,
                           lik_init = lik_init,
                           filter_method = filter_method,
                           singular_obs = singular_obs,
                           tpf_options = tpf_options)
  }
  .dynhr_cat(sprintf("  Daemon init: %.1f sec (load + compile + lp_fn)\n",
              (proc.time() - t_init)[["elapsed"]]))

  prog_url <- NULL
  if (isTRUE(progress)) {
    pl <- .progress_listener(); prog_sock <- pl$sock; prog_url <- pl$url
    on.exit(try(nanonext::reap(prog_sock), silent = TRUE), add = TRUE)
  }

  total_draws <- n_draws + n_warmup
  t_global <- Sys.time()

  ## One task per chain. Mirrors run_mcmc_mirai for RNG/seed/dispersion parity.
  chain_task <- function(ch) {
    log_post_fn <- get0(".worker_lp", envir = globalenv(), inherits = FALSE)
    run_nuts    <- utils::getFromNamespace("dynhr_nuts", "dynhr")
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    set.seed(chain_seeds[ch])
    if (ch == 1L) {
      th0 <- theta_mode
    } else if (!is.null(transform)) {
      ## Disperse in eta-space (Sigma_prop here is Sigma_prop_eta) and map
      ## back to theta-space; eta has no boundary, so no clamping is needed.
      ## dynhr_nuts(..., transform = transform) expects a THETA-space
      ## theta_init and transforms internally.
      eta_mode <- transform$to_unconstrained(theta_mode)
      L   <- t(chol(Sigma_prop))
      z   <- rnorm(length(theta_mode))
      eta0 <- eta_mode + 0.5 * as.numeric(L %*% z)
      names(eta0) <- names(theta_mode)
      th0 <- transform$to_constrained(eta0)
    } else {
      L  <- t(chol(Sigma_prop))
      z  <- rnorm(length(theta_mode))
      th0 <- theta_mode + 0.5 * as.numeric(L %*% z)
      names(th0) <- names(theta_mode)
      for (i in seq_along(th0)) {
        th0[i] <- max(th0[i], prior_spec$lower[i] + 1e-6)
        th0[i] <- min(th0[i], prior_spec$upper[i] - 1e-6)
      }
    }
    lp0 <- log_post_fn(th0)$logpost
    if (!is.finite(lp0)) th0 <- theta_mode

    ## Analytic/implicit gradient (opt-in). Built ONCE per chain task from the
    ## daemon globals bound by .mirai_pool_init (.worker_model, .worker_Y,
    ## .worker_cm); see the `analytic_grad` doc above for the per-chain-vs-
    ## per-daemon tradeoff. Silently skipped (grad_fn stays NULL -> dynhr_nuts
    ## falls back to its numerical gradient) when the pool was provisioned via
    ## .mirai_pool_closure (log_post_fn supplied; no .worker_model/.worker_cm).
    grad_fn <- NULL
    if (isTRUE(analytic_grad)) {
      .worker_model <- get0(".worker_model", envir = globalenv(), inherits = FALSE)
      .worker_cm    <- get0(".worker_cm",    envir = globalenv(), inherits = FALSE)
      .worker_Y     <- get0(".worker_Y",     envir = globalenv(), inherits = FALSE)
      if (!is.null(.worker_model) && !is.null(.worker_cm) && !is.null(.worker_Y)) {
        .mk_grad <- utils::getFromNamespace("make_posterior_grad", "dynhr")
        ## lik_init: the init .worker_lp was built with (.mirai_pool_init).
        base_grad_fn <- .mk_grad(.worker_model, .worker_Y, prior_spec, obs_names,
                                 .worker_cm, me_variance = me_variance,
                                 me_extra    = me_extra,
                                 shock_scale = shock_scale,
                                 grad_method = grad_method,
                                 likelihood  = likelihood,
                                 freq_band   = freq_band,
                                 lik_init    = get0(".worker_lik_init",
                                                    envir = globalenv(),
                                                    inherits = FALSE) %||% "auto",
                                 system_priors = system_priors,
                                 ## the Whittle debias .worker_lp was built with
                                 debias = .whittle_debias_resolve(log_post_fn))
        ## THETA-space gradient: dynhr_nuts(transform = transform) applies
        ## the eta chain rule itself (make_transformed_grad). This used
        ## to pre-wrap it too -- the chain rule fired TWICE and the eta-space
        ## closure was fed theta (the mode_task bug class, 2026-06).
        ## With the context's system prior -- the one .worker_lp carries
        ## (.mirai_pool_init) -- this is the gradient, and its fused
        ## log-posterior the value, of the sampled target. (Previously the fused value was dropped
        ## there and the gradient omitted the prior.)
        grad_fn <- base_grad_fn
      }
    }

    progr <- NULL
    if (!is.null(prog_url)) {
      .psock <- nanonext::socket("push")
      nanonext::dial(.psock, url = prog_url, autostart = TRUE)
      on.exit(try(nanonext::reap(.psock), silent = TRUE), add = TRUE)
      progr <- function(message = NULL, amount = 1) {
        mm <- regmatches(message, regexec("([0-9]+)/([0-9]+)", message))[[1L]]
        if (length(mm) == 3L)
          nanonext::send(.psock, c(ch, as.integer(mm[2L])),
                         mode = "serial", block = 200)
      }
    }

    ## Per-daemon checkpoint config: `ckpt_daemon`, not the shadowed
    ## `checkpoint` (see run_mcmc_mirai). A chain that died before its first
    ## flush (no state file) is run fresh.
    ck <- ckpt_daemon
    if (!is.null(ck) && ch %in% ck$fresh_chains) ck$resume <- FALSE
    t0  <- proc.time()[["elapsed"]]
    res <- run_nuts(log_post_fn, th0,
                    n_draws       = n_draws,
                    n_warmup      = n_warmup,
                    mass_diag     = mass_diag,
                    max_treedepth = max_treedepth,
                    target_accept = target_accept,
                    verbose       = FALSE,
                    progressor    = progr,
                    chain_id      = ch,
                    transform     = transform,
                    grad_fn       = grad_fn,
                    checkpoint    = ck,
                    metric        = metric)
    list(chain_id = ch, result = res,
         elapsed_min = (proc.time()[["elapsed"]] - t0) / 60)
  }

  ## Checkpoint: write the shared meta.rds ONCE here (daemons set write_meta =
  ## FALSE to avoid a multi-writer race); each chain streams to its own
  ## chain_<id>.* files (parallel-safe).
  ckpt_daemon <- .ckpt_daemon_config(checkpoint, "nuts", n_chains)

  ## Per-chain seeds (stream "mcmc_chains"), as run_mcmc_mirai().
  chain_seeds <- .child_seeds(seed_base, n_chains, "mcmc_chains")

  ## adapt = "pooled": pooled lockstep warmup on one daemon, then the frozen
  ## chains in parallel (R/sampler-nuts-pooled.R). No live progress bar.
  pooled_out <- if (pooled) {
    .dynhr_cat("  Pooled warmup (Lao 2026): one shared step size and metric\n")
    .nuts_pooled_mirai(
      n_chains = n_chains, n_draws = n_draws, n_warmup = n_warmup,
      metric = metric, theta_mode = theta_mode, Sigma_prop = Sigma_prop,
      prior_spec = prior_spec, obs_names = obs_names, transform = transform,
      seed_base = seed_base, mass_diag = mass_diag,
      max_treedepth = max_treedepth, target_accept = target_accept,
      analytic_grad = analytic_grad, grad_method = grad_method,
      me_variance = me_variance, me_extra = me_extra,
      shock_scale = shock_scale, likelihood = likelihood,
      freq_band = freq_band, system_priors = system_priors)
  } else NULL

  ## `transform` (when non-NULL) is a plain S3 list of closures over local
  ## data and serializes to the daemons like any other free variable here.
  m_handle <- if (pooled) NULL else mirai::mirai_map(
    seq_len(n_chains), chain_task,
    chain_seeds = chain_seeds, theta_mode = theta_mode, Sigma_prop = Sigma_prop,
    prior_spec = prior_spec, obs_names = obs_names, mass_diag = mass_diag,
    n_draws = n_draws, n_warmup = n_warmup, max_treedepth = max_treedepth,
    target_accept = target_accept, prog_url = prog_url, transform = transform,
    analytic_grad = analytic_grad, grad_method = grad_method,
    me_variance = me_variance, me_extra = me_extra, shock_scale = shock_scale,
    ckpt_daemon = ckpt_daemon, metric = metric,
    system_priors = system_priors
  )

  raw <- if (pooled) pooled_out$raw
  else if (isTRUE(progress))
    .render_mcmc_progress(m_handle, prog_sock, n_chains, total_draws)
  else m_handle[]

  wall_min <- as.numeric(difftime(Sys.time(), t_global, units = "mins"))
  .dynhr_cat(sprintf("  All chains complete. Wall time: %.1f min\n", wall_min))

  chains <- vector("list", n_chains)
  chain_stats <- data.frame(
    chain = integer(), accept_rate = numeric(), final_logpost = numeric(),
    n_divergent = integer(), mean_treedepth = numeric(),
    elapsed_min = numeric(), stringsAsFactors = FALSE)
  failed <- .mirai_report_failed_chains(raw, "run_nuts_mirai")
  for (r in raw[!failed]) {
    ch <- r$chain_id
    chains[[ch]] <- r$result
    ## accept_rate: the chain's mean NUTS acceptance statistic
    ## (dynhr_nuts()$acceptance_rate == $accept_stat since 0.9.3.127; it was
    ## 1 - mean(treedepth == 0), identically 1, before)
    chain_stats <- rbind(chain_stats, data.frame(
      chain          = ch,
      accept_rate    = r$result$acceptance_rate %||% NA_real_,
      final_logpost  = tail(r$result$post_logpost, 1),
      n_divergent    = r$result$n_divergent %||% NA_integer_,
      mean_treedepth = r$result$mean_treedepth %||% NA_real_,
      elapsed_min    = r$elapsed_min, stringsAsFactors = FALSE))
  }

  out <- list(chains = chains, chain_stats = chain_stats,
              wall_time = wall_min, n_cores = n_cores)
  if (pooled) out$adaptation <- pooled_out$adaptation
  out
}


#' Multi-start parallel mode-finding on a mirai daemon pool.
#'
#' Drop-in replacement for \code{run_mode_parallel()} (future). Chain 1 starts at
#' \code{theta_init}; chains 2..N start at perturbations scaled by
#' \code{perturb_scale} times the prior std. Each task seeds with
#' its child seed (\code{.child_seeds(seed_base, n_chains, "mode_tasks")}) then
#' runs \code{.run_mode_finding()} over the daemon-local log-posterior. With the
#' explicit per-chain seed the results are deterministic and reproducible.
#'
#' @param parsed_model parsed dynare model.
#' @param Y observation matrix.
#' @param prior_spec prior spec data.frame.
#' @param obs_names observed variable names.
#' @param theta_init starting vector (chain 1 = exact).
#' @param n_chains number of chains (NULL = n_cores).
#' @param nm_maxit mode-finding iteration budget per chain.
#' @param method optimizer name forwarded to .run_mode_finding().
#' @param perturb_scale perturbation as a fraction of prior std.
#' @param seed_base base RNG seed; NULL (the default) = the
#'   \code{seed_base} option (42L unless set).
#' @param n_cores worker count (NULL = auto).
#' @param me_variance measurement-error variance.
#' @param me_extra T x n_obs matrix (rows = periods) of per-period extra ME variances (filter_tunes).
#' @param log_post_fn optional pre-built log-posterior closure. When supplied,
#'   the pool ships this closure once via \code{\link{.mirai_pool_closure}}
#'   instead of recompiling a standard Gaussian posterior per daemon via
#'   \code{\link{.mirai_pool_init}} -- the path for OBC/PKF and cumulant
#'   models, where \code{parsed_model}/\code{Y}/\code{obs_names} may be NULL.
#' @param transform Optional "dynhr_param_transform" object (from
#'   \code{\link{build_param_transform}}). When non-NULL (opt-in), each
#'   chain's \code{.run_mode_finding()} call receives \code{transform =
#'   transform} (Jacobian-free eta-space objective -- see
#'   \code{.run_mode_finding}'s `transform` doc; \code{theta_mode} is
#'   returned in theta-space as always). Dispersed starting points for
#'   chains 2..N are drawn as UNCONSTRAINED jitter in eta-space
#'   (\code{transform$to_unconstrained(theta_init) + rnorm(.,
#'   perturb_scale * prior_std_eta)}, no bound clamping -- eta has no
#'   boundary) and mapped back to theta-space via
#'   \code{transform$to_constrained()} before being handed to
#'   \code{.run_mode_finding()} as \code{theta0} (theta-space; it
#'   transforms internally). \code{transform} is a plain S3 list of
#'   closures over local data and serializes to the daemons like any other
#'   free variable.
#' @return list(chains, starts, logposts, best, best_chain, wall_time, n_cores)
#'   -- matches run_mode_parallel().
#' @noRd
run_mode_mirai <- function(
    parsed_model = NULL, Y = NULL, prior_spec, obs_names = NULL,
    theta_init,
    n_chains       = NULL,
    nm_maxit       = 5000L,
    method         = "cmaes_nmkb",
    perturb_scale  = 0.5,
    seed_base      = NULL,
    n_cores        = NULL,
    me_variance    = 0,
    me_extra       = NULL,
    shock_scale    = NULL,
    log_post_fn    = NULL,
    transform      = NULL,
    system_priors  = NULL,
    analytic_grad  = TRUE,
    grad_method    = "auto",
    likelihood     = "gaussian",
    freq_band      = NULL,
    newrat_H0_seed = NULL,
    lik_init       = "auto",
    filter_method  = "auto",
    singular_obs  = "reject",
    pool_ready     = FALSE,
    progress       = interactive()
) {
  ## Analytic gradient needs the recompiled model on each daemon (.worker_model
  ## /.worker_cm), which only exist on the .mirai_pool_init path. A bare
  ## log_post_fn closure (.mirai_pool_closure) cannot build it, so disable.
  if (!is.null(log_post_fn)) analytic_grad <- FALSE
  ## NULL: the seed_base option (registry default 42L), so options(seed_base)
  ## and a spec's compute$seed (the stage option store) reach every chain.
  seed_base <- .dynhr_opt("seed_base", seed_base)
  n_cores <- .mirai_n_cores(n_cores, n_chains)
  if (is.null(n_chains)) n_chains <- n_cores
  n_cores <- min(n_cores, n_chains)

  par_names <- names(theta_init)
  prior_sds <- setNames(prior_spec$std,   prior_spec$name)
  prior_lo  <- setNames(prior_spec$lower, prior_spec$name)
  prior_hi  <- setNames(prior_spec$upper, prior_spec$name)

  ## Per-parameter dispersion scale. By default the jitter is a fraction of the
  ## PRIOR std -- but on a well-identified model the posterior is far tighter
  ## than the prior, so prior-std jitter throws restarts clean out of the mode's
  ## basin into BK-violating / non-PD regions where newrat converges to garbage
  ## (or fails on the first eval), wasting the whole multi-start. When a seed
  ## Hessian is available we instead disperse by the POSTERIOR std,
  ## sqrt(diag(H0^-1)), capped at the prior std so we never exceed prior support.
  ## This keeps restarts inside the high-probability region where newrat reliably
  ## reconverges -- turning the multi-start into a genuine robustness check
  ## (do nearby starts return to the same mode?) rather than a basin lottery.
  jitter_sds <- prior_sds
  if (!is.null(newrat_H0_seed)) {
    ## The seed is the neg-logpost Hessian, often NOT PD at theta_init (the prior
    ## mean is far from the mode, cond ~1e11), so a raw solve() gives negative /
    ## non-finite variances. .make_pd floors the eigenvalues to a target cond and
    ## falls back to prior_var on bad coordinates, returning a PD covariance whose
    ## diagonal is the (regularised) posterior variance per parameter.
    post_sd <- tryCatch({
      Sig <- .make_pd(newrat_H0_seed, cond_target = 100,
                      prior_var = (prior_sds[par_names])^2)
      v <- diag(Sig)
      if (all(is.finite(v)) && all(v > 0)) setNames(sqrt(v), par_names) else NULL
    }, error = function(e) .dynhr_reraise_bug(e, NULL))
    if (!is.null(post_sd))
      jitter_sds <- pmin(post_sd, prior_sds[par_names], na.rm = TRUE)
  }

  ## Dispersed starts (identical logic to run_mode_parallel for parity).
  ## When `transform` is non-NULL, jitter is applied in ETA-SPACE (no bound
  ## clamping -- eta has no boundary) and mapped back to theta-space.
  starts <- vector("list", n_chains)
  starts[[1L]] <- theta_init
  eta_init <- if (!is.null(transform)) transform$to_unconstrained(theta_init) else NULL
  ## jitter_sds is a THETA-space sd. In the eta branch we jitter eta, so convert
  ## to an eta-space sd via the local Jacobian: deta ~= dtheta / (dtheta/deta).
  ## (Near a bound dtheta/deta -> 0, so the eta sd grows -- correct: a large eta
  ## step there maps to a small, in-bounds theta step.)
  eta_jitter_sds <- jitter_sds
  if (!is.null(transform)) {
    J <- tryCatch(abs(as.numeric(transform$dtheta_deta(eta_init))),
                  error = function(e) .dynhr_reraise_bug(e, NULL))
    if (!is.null(J) && length(J) == length(par_names)) {
      names(J) <- par_names
      J[!is.finite(J) | J <= 0] <- 1
      eta_jitter_sds <- jitter_sds[par_names] / J
    }
  }
  ## The dispersion draws below run on the HOST; restore the caller's RNG
  ## stream when run_mode_mirai() exits.
  ## Chain ch's start dispersion uses child ch of seed_base (stream
  ## "mode_starts"); its optimiser task seed is child ch of stream "mode_tasks".
  .local_seed(seed_base)
  start_seeds <- .child_seeds(seed_base, n_chains, "mode_starts")
  task_seeds  <- .child_seeds(seed_base, n_chains, "mode_tasks")
  for (ch in seq_len(n_chains)[-1L]) {
    set.seed(start_seeds[ch])
    if (!is.null(transform)) {
      eta <- eta_init
      for (nm in par_names) {
        ps <- eta_jitter_sds[nm]
        if (!is.na(ps) && ps > 0) {
          eta[nm] <- eta[nm] + rnorm(1L, 0, perturb_scale * ps)
        }
      }
      starts[[ch]] <- transform$to_constrained(eta)
    } else {
      th <- theta_init
      for (nm in par_names) {
        ps <- jitter_sds[nm]
        if (!is.na(ps) && ps > 0) {
          th[nm] <- th[nm] + rnorm(1L, 0, perturb_scale * ps)
          lo <- prior_lo[nm]; hi <- prior_hi[nm]
          if (!is.na(lo) && is.finite(lo)) th[nm] <- max(th[nm], lo + 1e-6)
          if (!is.na(hi) && is.finite(hi)) th[nm] <- min(th[nm], hi - 1e-6)
        }
      }
      starts[[ch]] <- th
    }
  }

  ## Per-chain optimiser assignment.
  ##
  ## A SINGLE `method` (the common case) => pure MULTI-START of that method:
  ## every chain runs the same optimiser, chain 1 from theta_init (the exact
  ## serial replica) and chains 2..N from dispersed starts, keep-best. For the
  ## seeded trust-region methods (newrat / cmaes_newrat) this is the robust
  ## workhorse on near-unit-root DSGE models: the shared H0 seed + analytic
  ## gradient converge fast (~40 s/chain) and the dispersed restarts guard
  ## against a single bad basin -- at a per-chain cost no larger than the serial
  ## run it replaces.
  ##
  ## We deliberately do NOT fold the global / population searchers (cmaes*, jade,
  ## nmkb, nelder, combined) into the single-method default. On near-unit-root
  ## models their line search has no feasible-region backtracking, so they (a)
  ## stall at BK-violating points and return garbage logposts orders of magnitude
  ## below newrat, and (b) cost 30-50x the wall time of a newrat chain (a single
  ## cmaes_jade chain ran 36 min on NZSIM vs 40 s for newrat) -- so as an
  ## automatic default they only inflate wall time without ever winning the
  ## keep-best. They remain available as an OPT-IN diverse portfolio: pass a
  ## VECTOR `method` (e.g. c("newrat","newrat","cmaes_newrat","cmaes")) and the
  ## entry for each chain is honoured verbatim (recycled to n_chains).
  chain_methods <- if (length(method) > 1L) {
    rep_len(method, n_chains)
  } else {
    rep_len(method, n_chains)                       # pure multi-start
  }

  ## Per-method iteration budget. Pure `newrat` (the csminwel trust-region
  ## method) has a gradient-norm convergence test and stops early -- a big
  ## nm_maxit (e.g. 10000 "run to convergence") costs only the ~200 iters it
  ## actually needs. The global / population searchers (cmaes*, jade, nmkb,
  ## nelder, combined) have NO such early stop: they burn every iteration, and a
  ## cmaes generation is nm_maxit * lambda objective evals -- at nm_maxit=10000
  ## that is ~140k evals (hours), which would dominate the whole portfolio's wall
  ## time. Cap them at `global_maxit` so each global chain costs no more than a
  ## converged newrat chain; chain 1 (pure newrat) keeps the full budget so it
  ## stays the exact serial replica.
  global_maxit <- min(nm_maxit, 500L)
  configs <- lapply(seq_len(n_chains), function(ch) {
    meth <- chain_methods[[ch]]
    list(
      chain_id = ch, theta0 = starts[[ch]],
      seed = task_seeds[ch],
      nm_maxit = if (identical(meth, "newrat")) nm_maxit else global_maxit,
      method = meth
    )
  })

  .dynhr_cat(sprintf("  Parallel mode (mirai): %d chains on %d daemons | methods: %s | maxit: newrat=%d global=%d\n",
              n_chains, n_cores,
              paste(sprintf("C%d=%s", seq_len(n_chains), chain_methods), collapse = " "),
              nm_maxit, global_maxit))

  t_init <- proc.time()
  sh <- NULL
  if (isTRUE(pool_ready)) {
    ## Pool already provisioned by the CALLER (model compiled on each daemon);
    ## we only re-bind .worker_lp to this stage's lik_init and leave teardown to
    ## the caller. Saves a full per-daemon model recompile vs a fresh pool.
    .mirai_rebind_worker_lp(prior_spec, obs_names, me_variance = me_variance,
                            me_extra = me_extra, shock_scale = shock_scale,
                            system_priors = system_priors, lik_init = lik_init,
                            filter_method = filter_method,
                            singular_obs = singular_obs)
    .dynhr_cat(sprintf("  Daemon pool reused (lik_init = %s): %.1f sec\n",
                lik_init, (proc.time() - t_init)[["elapsed"]]))
  } else {
    ## Reuse daemons the user already set (and leave them running); tear down
    ## only a pool started here. Flag fixed BEFORE provisioning.
    owns_pool <- !.mirai_daemons_active()
    on.exit({ .mirai_daemons_stop(owns_pool); if (!is.null(sh)) rm(sh) }, add = TRUE)
    if (!is.null(log_post_fn)) {
      .mirai_pool_closure(n_cores, log_post_fn)
    } else {
      sh <- .mirai_pool_init(n_cores, parsed_model, Y, prior_spec, obs_names,
                             me_variance, me_extra = me_extra,
                             shock_scale = shock_scale,
                             system_priors = system_priors, lik_init = lik_init,
                             filter_method = filter_method,
                             singular_obs = singular_obs)
    }
    .dynhr_cat(sprintf("  Daemon init: %.1f sec\n", (proc.time() - t_init)[["elapsed"]]))
  }

  ## Live progress back-channel (host pull socket); daemons dial `prog_url`.
  prog_url <- NULL
  if (isTRUE(progress)) {
    pl <- .progress_listener(); prog_sock <- pl$sock; prog_url <- pl$url
    on.exit(try(nanonext::reap(prog_sock), silent = TRUE), add = TRUE)
  }

  t_global <- Sys.time()
  mode_task <- function(cfg) {
    log_post_fn <- get0(".worker_lp", envir = globalenv(), inherits = FALSE)
    ## Match the main session's generator (daemons default to L'Ecuyer-CMRG)
    ## for reproducible, sequential-equivalent mode-finding.
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    set.seed(cfg$seed)
    .psock <- NULL
    if (!is.null(prog_url)) {
      .psock <- nanonext::socket("push")
      nanonext::dial(.psock, url = prog_url, autostart = TRUE)
      on.exit(try(nanonext::reap(.psock), silent = TRUE), add = TRUE)
    }

    ## The optimizers (cmaes::cma_es, dfoptim::nmkb) are opaque blocking calls
    ## with no iteration hook, so we estimate progress from the OBJECTIVE
    ## EVALUATION count against the known evaluation budget. cmaes uses
    ## stopeval = max_iter * lambda; nmkb uses maxfeval = max_iter directly.
    ## We wrap the log-posterior to count calls (side-effect only -> no effect
    ## on the optimisation or RNG) and stream a fraction every 100 evals.
    n_dim  <- length(cfg$theta0)
    lambda <- 4L + floor(3L * log(n_dim))
    exp_evals <- switch(cfg$method,
      "cmaes"        = cfg$nm_maxit * lambda,
      "nmkb"         = cfg$nm_maxit,
      "nelder"       = cfg$nm_maxit,
      "cmaes_nmkb"   = round(0.8 * cfg$nm_maxit) * lambda + round(0.2 * cfg$nm_maxit),
      "combined"     = round(0.8 * cfg$nm_maxit) * lambda + round(0.2 * cfg$nm_maxit),
      "cmaes_jade"   = round(0.8 * cfg$nm_maxit) * lambda + round(0.2 * cfg$nm_maxit),
      ## csminwel: ~ (n_dim + 1) fcn evals per FD gradient + line search per iter
      "newrat"       = cfg$nm_maxit * (n_dim + 2L),
      "cmaes_newrat" = round(0.7 * cfg$nm_maxit) * lambda +
                       round(0.3 * cfg$nm_maxit) * (n_dim + 2L),
      cfg$nm_maxit * lambda)
    exp_evals <- max(1L, as.integer(exp_evals))
    .ec <- 0L
    lp_counted <- function(theta) {
      .ec <<- .ec + 1L
      if (!is.null(.psock) && .ec %% 100L == 0L)
        nanonext::send(.psock, c(cfg$chain_id, min(0.99, .ec / exp_evals)),
                       mode = "serial", block = 200)
      log_post_fn(theta)
    }

    ## Analytic gradient for the csminwel trust-region methods (newrat /
    ## cmaes_newrat). Built per chain from the daemon globals bound by
    ## .mirai_pool_init (.worker_model, .worker_cm, .worker_Y); without it
    ## csminwel falls back to a 68-eval finite-difference gradient that is far
    ## too slow to converge in parallel (the serial newrat reaches the mode
    ## precisely BECAUSE it has the analytic gradient). Composed with the param
    ## transform (chain rule) when transforming. NULL for non-gradient methods or
    ## when the pool was provisioned from a bare log_post_fn closure.
    grad_fn <- NULL
    if (isTRUE(analytic_grad) &&
        cfg$method %in% c("newrat", "cmaes_newrat", "lbfgsb", "combined")) {
      .wm <- get0(".worker_model", envir = globalenv(), inherits = FALSE)
      .wcm <- get0(".worker_cm",   envir = globalenv(), inherits = FALSE)
      .wY  <- get0(".worker_Y",    envir = globalenv(), inherits = FALSE)
      if (!is.null(.wm) && !is.null(.wcm) && !is.null(.wY)) {
        grad_fn <- tryCatch({
          .mkg <- utils::getFromNamespace("make_posterior_grad", "dynhr")
          ## THETA-space gradient, ALWAYS. .run_mode_finding (the consumer for
          ## these methods) expects grad_fn(theta) = d logpost / d theta and
          ## applies the eta chain rule ITSELF when `transform` is non-NULL
          ## (mode-orchestrate.R: -dtheta_deta(eta) * grad_fn(theta)). Wrapping
          ## with make_transformed_grad here would chain-rule TWICE (and feed an
          ## eta-expecting closure a theta argument) -> the gradient points the
          ## wrong way and newrat never leaves theta_init (logpost frozen at the
          ## prior-mean value). This was the real cause of the eta-space daemon
          ## "stuck" bug -- NOT a host/daemon or stale-install issue. The host
          ## full-API path (run-mode-finding.R) likewise passes the untransformed
          ## make_posterior_grad result; mirror it exactly.
          ## lik_init: the init this stage's .worker_lp was (re-)bound with
          ## (.mirai_pool_init / .mirai_rebind_worker_lp), so the gradient is
          ## of the objective the chain optimises.
          .mkg(.wm, .wY, prior_spec, obs_names, .wcm,
               me_variance = me_variance, me_extra = me_extra,
               shock_scale = shock_scale, grad_method = grad_method,
               likelihood = likelihood, freq_band = freq_band,
               system_priors = system_priors,
               lik_init = get0(".worker_lik_init", envir = globalenv(),
                               inherits = FALSE) %||% "auto",
               ## the Whittle debias .worker_lp was built with
               debias = .whittle_debias_resolve(
                 get0(".worker_lp", envir = globalenv(), inherits = FALSE)))
        }, error = function(e) .dynhr_reraise_bug(e, NULL))
      }
    }
    ## PSKF: no analytic gradient; the L-BFGS-B polish differences with the
    ## pruning selection frozen at each point instead of optim()'s internal
    ## finite differences (as run_mode_finding's serial path does).
    if (is.null(grad_fn))
      grad_fn <- .pskf_mode_polish_grad(likelihood, cfg$method, lp_counted,
                                        prior_spec)

    ## Shared H0 seed (a precomputed neg-logpost Hessian matrix from the host):
    ## seed csminwel's initial curvature for the trust-region methods. Chain 1
    ## (theta0 == theta_init) gets the EXACT serial seed -> bit-identical to the
    ## serial newrat; dispersed chains reuse the same matrix as an approximate
    ## H0 (csminwel BFGS-refines it). NULL for global / gradient-free chains.
    hessian_fn <- NULL
    if (!is.null(newrat_H0_seed) &&
        cfg$method %in% c("newrat", "cmaes_newrat"))
      hessian_fn <- function(theta) newrat_H0_seed

    t0  <- proc.time()[["elapsed"]]
    run_mode <- utils::getFromNamespace(".run_mode_finding", "dynhr")
    ## tryCatch so a single bad start can't take down the whole chain.
    res <- tryCatch(
      run_mode(lp_counted, cfg$theta0, prior_spec,
               nm_maxit = cfg$nm_maxit, method = cfg$method,
               transform = transform, grad_fn = grad_fn,
               hessian_fn = hessian_fn, verbose = FALSE),
      error = function(e)
        list(theta_mode = cfg$theta0, logpost = -Inf, convergence = 1L,
             iterations = 0L, error = conditionMessage(e)))
    if (is.null(res) || is.null(res$theta_mode) ||
        !is.finite(res$logpost %||% NA_real_)) {
      res <- list(theta_mode = cfg$theta0, logpost = -Inf,
                  convergence = 1L, iterations = 0L,
                  error = res$error %||% "mode finding returned invalid result")
    }
    ## Completion ping (frac = 1) only on a genuine success, so a failed chain
    ## honestly shows < 100% rather than a full bar.
    ok <- is.finite(res$logpost) && is.null(res$error)
    if (!is.null(.psock) && ok)
      nanonext::send(.psock, c(cfg$chain_id, 1), mode = "serial", block = 500)
    list(chain_id = cfg$chain_id, theta_start = cfg$theta0, result = res,
         method = cfg$method, n_eval = .ec, nm_maxit = cfg$nm_maxit,
         elapsed_min = (proc.time()[["elapsed"]] - t0) / 60)
  }

  ## prior_spec / prog_url / transform are FREE variables in mode_task, so
  ## pass via `...` (see the note in run_mcmc_mirai on why `.args` would
  ## error here). `transform` (when non-NULL) is a plain S3 list of closures
  ## over local data and serializes to the daemons like any other free
  ## variable.
  ## Sever mode_task's env so mirai_map does not serialise run_mode_mirai's frame
  ## (parsed_model, Y, ...) with every chain. Bind the handful of light inputs the
  ## task needs into a fresh env whose parent is the dynhr namespace (for %||%
  ## etc.). NOTE: binding the DATA is essential -- a bare asNamespace() parent
  ## would resolve names like `prior_spec` / `transform` to the dynhr/base
  ## FUNCTIONS of the same name instead of the data ("closure not subsettable").
  ## .worker_* are fetched from the daemon globalenv via get0() inside the task.
  .mt_env <- new.env(parent = asNamespace("dynhr"))
  list2env(list(prior_spec = prior_spec, prog_url = prog_url,
                transform = transform, analytic_grad = analytic_grad,
                grad_method = grad_method, obs_names = obs_names,
                me_variance = me_variance, me_extra = me_extra,
                shock_scale = shock_scale, likelihood = likelihood,
                freq_band = freq_band, newrat_H0_seed = newrat_H0_seed,
                system_priors = system_priors),
           envir = .mt_env)
  environment(mode_task) <- .mt_env
  m_handle <- mirai::mirai_map(configs, mode_task)
  raw <- if (isTRUE(progress))
    .render_mode_progress(m_handle, prog_sock, n_chains)
  else m_handle[]

  wall_min <- as.numeric(difftime(Sys.time(), t_global, units = "mins"))
  .dynhr_cat(sprintf("  All chains complete. Wall time: %.1f min\n", wall_min))

  ## Surface failed chains instead of silently collapsing them to -Inf (a
  ## swallowed error here propagates as an empty theta_mode -> 0x0 Sigma_prop
  ## downstream). Mirrors run_mcmc_mirai's per-chain failure reporting.
  .failed <- function(r) inherits(r, "miraiError") || inherits(r, "errorValue")
  for (i in seq_along(raw)) {
    r <- raw[[i]]
    if (.failed(r))
      .dynhr_cat(sprintf("  Mode chain %d FAILED: %s\n", i, as.character(r)))
    else if (!is.null(r$result$error))
      .dynhr_cat(sprintf("  Mode chain %d recovered from error: %s\n", i, r$result$error))
  }

  logposts <- vapply(raw, function(r) {
    if (.failed(r)) return(-Inf)
    lp <- r$result$logpost
    if (is.null(lp) || !is.finite(lp)) -Inf else as.numeric(lp)
  }, numeric(1))
  best_idx <- which.max(logposts)

  best_res <- if (.failed(raw[[best_idx]])) NULL else raw[[best_idx]]$result
  if (is.null(best_res) || is.null(best_res$theta_mode)) {
    .dynhr_warn("run_mode_mirai: all chains failed or returned no mode; ",
            "falling back to theta_init. See the per-chain errors above.",
            call. = FALSE)
    best_res <- list(theta_mode = theta_init, logpost = logposts[best_idx],
                     convergence = 1L, iterations = 0L,
                     error = "all mode chains failed")
  }
  .dynhr_cat(sprintf("  Best: chain %d  logpost=%.4f\n", best_idx, logposts[best_idx]))

  ## Per-chain diagnostics: method, wall time, objective-eval count, iterations,
  ## final quality. n_eval counts log-posterior (objective) calls only; for the
  ## gradient methods the analytic-gradient evaluations are additional.
  diagnostics <- do.call(rbind, lapply(seq_along(raw), function(i) {
    r <- raw[[i]]
    if (.failed(r))
      return(data.frame(chain = i, method = NA_character_, elapsed_min = NA_real_,
                        n_eval = NA_integer_, iterations = NA_integer_,
                        logpost = -Inf, converged = FALSE, stringsAsFactors = FALSE))
    data.frame(chain = i, method = r$method %||% NA_character_,
               elapsed_min = r$elapsed_min %||% NA_real_,
               n_eval = r$n_eval %||% NA_integer_,
               iterations = r$result$iterations %||% NA_integer_,
               logpost = logposts[i],
               converged = isTRUE((r$result$convergence %||% 1L) == 0L),
               stringsAsFactors = FALSE)
  }))

  list(
    chains     = lapply(raw, function(r)
                   if (.failed(r)) list(error = as.character(r)) else r$result),
    diagnostics = diagnostics,
    starts     = lapply(raw, function(r)
                   if (.failed(r)) NA else r$theta_start),
    logposts   = logposts,
    best       = best_res,
    best_chain = best_idx,
    wall_time  = wall_min,
    n_cores    = n_cores
  )
}


#' Provision a daemon pool that ships a log-posterior CLOSURE.
#'
#' For SMC, only the log-posterior closure (and prior sampler) are available, not
#' the parsed model, so we cannot compile per daemon. Instead we ship the closure
#' once via everywhere() (persistent daemons -> serialised once, not per task) as
#' \code{.worker_lp}, and optionally the prior sampler as \code{.worker_ps}. The
#' caller tears the pool down via \code{mirai::daemons(NULL)}.
#'
#' @param n_cores number of daemons.
#' @param log_post_fn the log-posterior closure.
#' @param prior_sampler optional prior sampler closure.
#' @return invisibly NULL.
#' @noRd
.mirai_pool_closure <- function(n_cores, log_post_fn, prior_sampler = NULL) {
  ## Start daemons only when none are set; a user's pool is reused as is.
  .owned <- .mirai_daemons_start(n_cores)
  .dynhr_raise_worker_skew(mirai::everywhere(
    {
      suppressMessages(library(dynhr))
      ## Replay the host's dynhr option state (see .dynhr_daemon_state). The
      ## shipped closure already resolved its own factory-time options on the
      ## host, but anything it reads per-evaluation (e.g. debug_kf_errors) and
      ## any downstream dynhr call made on the daemon still needs them.
      ## Host function object + worker-version check: see .mirai_pool_init.
      .dynhr_apply(.dynhr_state)
      ## `<<-` so the bindings reach the daemon globalenv (see the note in
      ## .mirai_pool_init); tasks retrieve them via get0(envir = globalenv()).
      .worker_lp <<- log_post_fn
      .worker_ps <<- prior_sampler
    },
    .args = list(log_post_fn = log_post_fn, prior_sampler = prior_sampler,
                 .dynhr_state = .dynhr_daemon_state(),
                 .dynhr_apply = .dynhr_daemon_apply)
  )[], owned = .owned)  # collect: block until every daemon has the closure (see .mirai_pool_init)
  invisible(NULL)
}


#' Start a bare daemon pool for SMC particle work.
#'
#' SMC's per-stage task closures (\code{.eval_particle}, \code{.mutate_one})
#' already carry everything they need (including the log-posterior) by lexical
#' capture, so the pool only has to exist with dynhr loaded on each daemon.
#' Loading dynhr once per daemon means the package namespace -- which the captured
#' closures reach into -- is present without re-loading per task. Caller tears
#' down via \code{mirai::daemons(NULL)}.
#'
#' @param n_cores number of daemons.
#' @return invisibly NULL.
#' @noRd
.smc_pool_setup <- function(n_cores) {
  ## Pin BLAS/OpenMP threads to 1 for the daemons (env inherited at spawn;
  ## restored on exit so the host session is untouched). Without this an
  ## OpenBLAS R (common on Windows/Linux) runs multi-threaded BLAS inside
  ## EVERY daemon -> n_cores x blas_threads oversubscription. dynhr's
  ## matrices are too small for threaded BLAS to help even single-daemon
  ## (see the perf-bottleneck profile), so 1 is the right pin, not a tune.
  ## Start daemons only when none are set; a user's pool is reused as is.
  .owned <- .mirai_daemons_start(n_cores)
  ## Load dynhr and replay the host's option state on every daemon (the SMC
  ## task closures reach into the dynhr namespace, so they see `.dynhr_opts`
  ## on the DAEMON, not the host's -- see .dynhr_daemon_state).
  .dynhr_raise_worker_skew(mirai::everywhere(
    {
      suppressMessages(library(dynhr))
      ## Host function object + worker-version check: see .mirai_pool_init.
      .dynhr_apply(.dynhr_state)
    },
    .args = list(.dynhr_state = .dynhr_daemon_state(),
                 .dynhr_apply = .dynhr_daemon_apply)
  )[], owned = .owned)  # collect: see .mirai_pool_init
  invisible(NULL)
}


#' Parallel map for SMC, with reproducible per-task seeding.
#'
#' Replaces \code{future.apply::future_lapply(x, fn, future.seed = TRUE)} on a
#' mirai pool. Task j seeds deterministically with \code{seeds[j]} before
#' calling \code{fn(x[[j]])}, so a run is reproducible and independent of the
#' daemon count. (This is a DIFFERENT RNG stream than the old future L'Ecuyer
#' one, so SMC results are reproducible but not bit-identical to the previous
#' future backend -- expected and documented.) The closure \code{fn} is
#' shipped once for the whole map, not per task.
#'
#' @param x vector mapped over (particle indices).
#' @param fn task closure of one element of \code{x}.
#' @param seeds integer seeds, one per element of \code{x} (normally
#'   \code{.smc_stage_seeds()}).
#' @return a list of results, one per element of \code{x}.
#' @noRd
.smc_pmap <- function(x, fn, seeds) {
  if (length(seeds) != length(x))
    .dynhr_abort(".smc_pmap: one seed per task is required (",
                 length(seeds), " seeds for ", length(x), " tasks).",
                 class = "dynhr_error_invalid_argument")
  task <- function(.j, .fn, .x, .seeds) {
    ## Match the main session's RNG (daemons default to L'Ecuyer-CMRG).
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    set.seed(.seeds[[.j]])
    .fn(.x[[.j]])
  }
  ## Sever the env so mirai_map does not serialise .smc_pmap's frame (which
  ## holds `fn`) with every task on top of the once-per-task `.args` copy.
  environment(task) <- asNamespace("dynhr")
  res <- mirai::mirai_map(seq_along(x), task,
                          .args = list(.fn = fn, .x = x, .seeds = seeds))[]
  .mirai_abort_task_errors(res, "SMC")
  res
}

#' Per-particle task seeds of one SMC stage
#'
#' Stage \code{stage} (0 = the initial particle evaluation, k = the k-th
#' mutation) of an SMC run with base seed \code{seed_base}: particle i gets
#' child i of the stage's own child seed. Replaces
#' \code{seed_base + stage * n + i}, whose consecutive integer seeds gave
#' neighbouring particles dependent first draws (see \code{.child_seeds()}).
#' @param seed_base base seed of the run.
#' @param stage non-negative stage index.
#' @param n number of particles.
#' @return integer vector of length \code{n}.
#' @noRd
.smc_stage_seeds <- function(seed_base, stage, n) {
  .child_seeds(.child_seed_at(seed_base, stage, "smc_stage"), n, "smc_particle")
}
