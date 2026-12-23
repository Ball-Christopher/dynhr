## R/checkpoint.R
## ---------------------------------------------------------------------------
## Streaming + restart support for the MCMC samplers.
##
## A checkpointed chain owns its own files in the checkpoint directory, so
## parallel chains never write to the same file (parallel-safe by construction):
##
##   chain_<id>.draws      raw little-endian float64, row-major: one P-vector per
##                         stored draw. Appended in flush-sized chunks, so the
##                         in-RAM draw footprint is bounded by flush_every * P
##                         instead of n_draws * P.
##   chain_<id>.lp         raw float64: the theta-space log-posterior trace,
##                         streamed alongside the draws.
##   chain_<id>.state.rds  the restart state (sampler position, RNG seed, scale,
##                         proposal covariance, draws-done count, accept count).
##                         Rewritten after each flush, so an interrupted run
##                         loses at most one flush window.
##   meta.rds              shared, written once at run start: sampler name and a
##                         config fingerprint. A resume that does not match it is
##                         refused (same parameters are forced).
##
## All helpers are internal (.ckpt_*); the user-facing entry points are the
## `checkpoint = ` / `resume = ` arguments of run_posterior_estimation() and the
## standalone resume_estimation() wrapper.
## ---------------------------------------------------------------------------

## File paths for one chain. `chain_id` may be NULL (single-chain runs -> "1").
.ckpt_paths <- function(dir, chain_id = NULL) {
  id <- if (is.null(chain_id)) "1" else as.character(chain_id)
  list(
    draws = file.path(dir, sprintf("chain_%s.draws", id)),
    lp    = file.path(dir, sprintf("chain_%s.lp",    id)),
    state = file.path(dir, sprintf("chain_%s.state.rds", id)),
    meta  = file.path(dir, "meta.rds"))
}

## Append an (n x P) block of draws as row-major float64.
.ckpt_append_draws <- function(path, mat) {
  con <- file(path, open = "ab")
  on.exit(close(con))
  writeBin(as.double(t(mat)), con, size = 8L, endian = "little")
  invisible(NULL)
}

## Append a length-n block of log-posterior values.
.ckpt_append_lp <- function(path, v) {
  con <- file(path, open = "ab")
  on.exit(close(con))
  writeBin(as.double(v), con, size = 8L, endian = "little")
  invisible(NULL)
}

## Read all streamed draws back as an (N x P) matrix (N inferred from file size).
.ckpt_read_draws <- function(path, n_par, par_names = NULL,
                             n_expected = NULL, head = FALSE) {
  if (!file.exists(path) || file.size(path) == 0) {
    .ckpt_check_rows(0L, n_expected, path)
    return(matrix(numeric(0), 0L, n_par, dimnames = list(NULL, par_names)))
  }
  n <- as.integer(file.size(path) %/% 8L)
  if (n %% n_par != 0L)
    .dynhr_abort("checkpoint: '", path, "' holds ", n, " double(s), not a ",
                 "whole number of ", n_par, "-parameter rows.",
                 class = "dynhr_error_checkpoint_incomplete")
  ## head = TRUE: a resume that runs no iterations reads the FIRST n_expected
  ## rows and leaves the rest of the file alone.
  if (head && n %/% n_par >= n_expected) n <- as.integer(n_expected * n_par)
  .ckpt_check_rows(n %/% n_par, n_expected, path)
  v <- readBin(path, "double", n = n, size = 8L, endian = "little")
  matrix(v, ncol = n_par, byrow = TRUE, dimnames = list(NULL, par_names))
}

.ckpt_read_lp <- function(path, n_expected = NULL, head = FALSE) {
  v <- if (!file.exists(path) || file.size(path) == 0) numeric(0) else
    readBin(path, "double", n = as.integer(file.size(path) %/% 8L),
            size = 8L, endian = "little")
  if (head && length(v) >= n_expected) v <- v[seq_len(n_expected)]
  .ckpt_check_rows(length(v), n_expected, path)
  v
}

## Post-read alignment: a streamed history must hold exactly the rows the run
## recorded, or the draw / density pairing is shifted.
.ckpt_check_rows <- function(n_have, n_expected, path) {
  if (is.null(n_expected) || n_have == n_expected) return(invisible(TRUE))
  .dynhr_abort("checkpoint: '", path, "' holds ", n_have, " row(s) but the ",
               "run recorded ", format(n_expected, scientific = FALSE),
               "; the streamed draws and log densities are misaligned.",
               class = "dynhr_error_checkpoint_incomplete")
}

## Truncate the streamed draw/lp files back to exactly `n_done` rows. Used on
## resume to discard any partial flush written after the last saved state (so the
## draw count and the state always agree).
##
## Both streams must hold AT LEAST the committed `n_done` rows before either
## is touched: a missing or short file (partial copy, truncated sync) is
## refused with every file left unchanged. Appending to a short stream used to
## shift every later log density against its draw.
.ckpt_truncate <- function(paths, n_done, n_par) {
  .ckpt_check_complete(paths, n_done, n_par)
  want_draws <- as.numeric(n_done) * n_par * 8
  want_lp    <- as.numeric(n_done) * 8
  if (file.exists(paths$draws) && file.size(paths$draws) > want_draws) {
    v <- readBin(paths$draws, "raw", n = want_draws)
    writeBin(v, paths$draws)
  }
  if (file.exists(paths$lp) && file.size(paths$lp) > want_lp) {
    v <- readBin(paths$lp, "raw", n = want_lp)
    writeBin(v, paths$lp)
  }
  invisible(NULL)
}

## Refuse a resume whose streamed files hold fewer than the committed `n_done`
## rows. Modifies nothing.
.ckpt_check_complete <- function(paths, n_done, n_par) {
  want_draws <- as.numeric(n_done) * n_par * 8
  want_lp    <- as.numeric(n_done) * 8
  have <- function(p) if (file.exists(p)) as.numeric(file.size(p)) else NA_real_
  h_draws <- have(paths$draws); h_lp <- have(paths$lp)
  short <- c(draws = want_draws > 0 && (is.na(h_draws) || h_draws < want_draws),
             lp    = want_lp > 0    && (is.na(h_lp)    || h_lp    < want_lp))
  if (any(short)) {
    desc <- function(p, h, want)
      sprintf("'%s' (%s bytes, need >= %.0f)", p,
              if (is.na(h)) "missing" else format(h, scientific = FALSE), want)
    msg <- c(if (short[["draws"]]) desc(paths$draws, h_draws, want_draws),
             if (short[["lp"]])    desc(paths$lp, h_lp, want_lp))
    .dynhr_abort("checkpoint resume: the saved state records ",
                 format(n_done, scientific = FALSE), " completed iteration(s) ",
                 "but the streamed history is incomplete: ",
                 paste(msg, collapse = "; "), ". Nothing was modified. ",
                 "Restore the complete checkpoint files, or start a fresh run ",
                 "(resume = FALSE or a new checkpoint_dir).",
                 class = "dynhr_error_checkpoint_incomplete")
  }
  invisible(NULL)
}

## Prepare the streamed files of a resumed run that asks for `n_keep` rows when
## the saved state has committed `n_done`. More rows wanted: drop any partial
## flush and continue. Otherwise there is nothing to run, so the files must stay
## byte-identical: only completeness is checked, and TRUE is
## returned so the caller reads the first `n_keep` rows.
.ckpt_resume_history <- function(paths, n_done, n_keep, n_par) {
  if (n_keep > n_done) {
    .ckpt_truncate(paths, n_done, n_par)
    return(FALSE)
  }
  .ckpt_check_complete(paths, n_done, n_par)
  if (n_keep < n_done)
    .dynhr_inform(sprintf(paste0(
      "checkpoint resume: %.0f draw(s) are stored but only %.0f were asked ",
      "for; returning the first %.0f. No sampling was done and the checkpoint ",
      "files are unchanged."), n_done, n_keep, n_keep))
  TRUE
}

## Config fingerprint: the invariants a resume must match.
.ckpt_fingerprint <- function(par_names, prior_spec = NULL, obs_vars = NULL,
                              extra = NULL) {
  list(par_names = par_names, prior_spec = prior_spec,
       obs_vars = obs_vars, extra = extra)
}

.ckpt_version <- 2L

.ckpt_meta_write <- function(path, sampler, fingerprint) {
  saveRDS(list(sampler = sampler, fingerprint = fingerprint,
               dynhr_ckpt_version = .ckpt_version,
               seed_scheme = .child_seed_scheme), path)
  invisible(NULL)
}

## A resume continues every saved chain from its saved .Random.seed, so it is
## exact whatever seed derivation wrote the checkpoint. Only randomness that is
## DERIVED from the base seed after the resume point -- chains re-run fresh
## because they saved no state, and the per-iteration DIME daemon seeds --
## depends on the derivation. A checkpoint written before the child-seed
## derivation (no `seed_scheme` field) therefore resumes into a valid run that
## is NOT bit-identical to the run the old build would have finished: say so.
.ckpt_warn_seed_scheme <- function(meta, what) {
  if (identical(meta$seed_scheme, .child_seed_scheme)) return(invisible(FALSE))
  .dynhr_warn(sprintf(paste0(
    "checkpoint resume: this checkpoint was written with seed-derivation ",
    "scheme %s, this build uses scheme %d (independent child seeds instead of ",
    "seed + k). Saved chains continue exactly, but %s draw(s) from the new ",
    "seeds, so the result is a valid run that is not bit-identical to the ",
    "uninterrupted run under the build that wrote the checkpoint."),
    format(meta$seed_scheme %||% 1L), .child_seed_scheme, what),
    class = "dynhr_warning_checkpoint_seed_scheme")
  invisible(TRUE)
}

## md5 of any R object (used for data / covariance fingerprints).
.ckpt_md5 <- function(x) .raw_md5(serialize(x, NULL, version = 2L))

## Rename tmp -> path; on failure remove tmp and stop, naming both paths (the
## previous good file at `path`, if any, is left untouched).
.ckpt_rename_or_stop <- function(tmp, path) {
  ok <- file.rename(tmp, path)
  if (!isTRUE(ok)) {
    unlink(tmp)
    stop("checkpoint: could not rename '", tmp, "' to '", path,
         "' (the temporary file was removed; any previous file at '", path,
         "' is unchanged).", call. = FALSE)
  }
  invisible(NULL)
}

## Resume guard: the log density re-evaluated at the restored position must
## equal the saved one, else the target (data, prior, transform, model) has
## changed and the continuation would compare new proposals against the OLD
## density. Not for noisy (pseudo-marginal) targets: callers skip it there.
.ckpt_verify_lp <- function(saved_lp, recomputed_lp, sampler) {
  same <- if (is.finite(saved_lp) && is.finite(recomputed_lp))
    abs(saved_lp - recomputed_lp) <= 1e-8 * max(1, abs(saved_lp))
  else identical(is.finite(saved_lp), is.finite(recomputed_lp))
  if (!isTRUE(same))
    stop("checkpoint resume (", sampler, "): the log density at the saved ",
         "position differs: saved ", format(saved_lp, digits = 15), ", now ",
         format(recomputed_lp, digits = 15), " -- data, prior, transform or ",
         "model changed; use a new checkpoint directory.", call. = FALSE)
  invisible(TRUE)
}

## Verify the saved meta matches the current call; stop() on any mismatch so a
## resume can never silently mix incompatible configurations.
.ckpt_meta_verify <- function(path, sampler, fingerprint) {
  if (!file.exists(path))
    stop("checkpoint resume: 'meta.rds' not found in the checkpoint directory -- ",
         "there is no run to resume.", call. = FALSE)
  m <- readRDS(path)
  if (!identical(m$dynhr_ckpt_version, .ckpt_version))
    stop("checkpoint resume: the checkpoint was written by an older format ",
         "(version ", m$dynhr_ckpt_version %||% 1L, "; this build needs ",
         .ckpt_version, ") and cannot be resumed. Start a fresh run in a ",
         "new checkpoint directory.", call. = FALSE)
  if (!identical(m$sampler, sampler))
    stop("checkpoint resume: sampler mismatch (saved '", m$sampler,
         "', requested '", sampler, "'). Resume requires the same sampler.",
         call. = FALSE)
  ## A caller that has ALREADY surfaced a target mismatch to the user and been
  ## told to resume anyway (compute$on_mismatch = "warn") marks its fingerprint
  ## "relaxed": only the parameter names must then agree.
  same <- if (isTRUE(attr(fingerprint, "relaxed")))
    identical(m$fingerprint$par_names, fingerprint$par_names)
  else isTRUE(all.equal(m$fingerprint, fingerprint))
  if (!same)
    stop("checkpoint resume: the model / prior / parameter configuration differs ",
         "from the saved run. Resume forces identical parameters; start a fresh ",
         "run (new checkpoint directory) for a different configuration.",
         call. = FALSE)
  invisible(m)
}

## Save the per-chain restart state. Called after each flush; writes to a temp
## file then renames, so a crash mid-write cannot corrupt the state file.
.ckpt_save_state <- function(path, state) {
  tmp <- paste0(path, ".tmp")
  saveRDS(state, tmp)
  .ckpt_rename_or_stop(tmp, path)
  invisible(NULL)
}

.ckpt_load_state <- function(path) {
  if (!file.exists(path))
    stop("checkpoint resume: per-chain state file '", basename(path),
         "' not found.", call. = FALSE)
  readRDS(path)
}
