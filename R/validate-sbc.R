## R/validate-sbc.R
## --------------------------------------------------------------------------
## Simulation-Based Calibration (SBC) for the full
## prior -> simulate -> estimate pipeline.
##
## Talts, S., Betancourt, M., Simpson, D., Vehtari, A., & Gelman, A. (2018).
## Validating Bayesian Inference Algorithms with Simulation-Based Calibration.
## arXiv:1804.06788.
##
## LAYER 1 (pure statistics, individually testable):
##   .sbc_ranks()        -- rank statistic for one replication (Talts eq. 1);
##                          exported thin wrapper: sbc_ranks()
##   sbc_uniformity_test() -- chi-squared GOF test of rank uniformity
##   .sbc_rank_hist_plot() -- rank-histogram facet plot with the 99% band
##
## LAYER 2 (pipeline driver):
##   dynhr_sbc()          -- exported entry point
##   .sbc_one_replication() -- single replication (prior -> simulate -> RWMH)
##
## LAYER 3 (sampler adapters):
##   sbc_draws_from_smc()  -- extract L_target i.i.d.-equivalent draws from
##                            a weighted SMC result via systematic resampling
##   sbc_draws_from_dime() -- extract L_target draws from a DIME ensemble by
##                            per-walker thinning + concatenation
##
## LAYER 4 (matrix publication):
##   sbc_matrix_result()  -- build the sampler x likelihood status data.frame
##                           and write inst/extdata/sbc_matrix.rds
## --------------------------------------------------------------------------


## ===========================================================================
## LAYER 3: sampler adapters  (defined before LAYER 1 so they are available
## to .sbc_one_replication without forward-reference issues)
## ===========================================================================

#' Extract SBC draws from a weighted SMC result
#'
#' SMC returns a weighted particle cloud, not a Markov chain. To compute SBC
#' ranks with \code{\link{.sbc_ranks}}, the weighted particles must first be
#' resampled to yield approximately i.i.d. draws. This function applies
#' systematic resampling (\code{.smc_systematic_resample}) to the
#' \code{smc_weights} returned by \code{\link{dynhr_smc}} and returns the
#' resampled particle matrix.
#'
#' An ESS floor of \code{0.3 * n_particles} is enforced before resampling.
#' If \code{ESS < 0.3 * n_particles} the replication should be marked failed
#' (the returned list has \code{$ok = FALSE, $reason = "SMC ESS too low"}).
#'
#' @param smc_result  List returned by \code{\link{dynhr_smc}}. Must contain
#'   \code{$chain} (n_particles x d matrix) and \code{$smc_weights}
#'   (normalized weight vector summing to 1).
#' @param L_target    Positive integer: number of resampled rows to return.
#'   Should be \code{<= n_particles} for efficiency, but any positive integer
#'   is accepted (systematic resampling handles it with replacement).
#' @return A list with either:
#'   \describe{
#'     \item{\code{ok = TRUE, draws = <L_target x d matrix>}}{Resampled
#'       draw matrix, suitable for passing directly to
#'       \code{.sbc_ranks(..., thin = 1L)}.}
#'     \item{\code{ok = FALSE, reason = "SMC ESS too low"}}{ESS floor
#'       not met; caller should count the replication as failed.}
#'   }
#' @noRd
sbc_draws_from_smc <- function(smc_result, L_target) {
  stopifnot(is.list(smc_result))
  stopifnot(!is.null(smc_result$chain), !is.null(smc_result$smc_weights))

  w           <- smc_result$smc_weights
  n_particles <- length(w)
  L_target    <- as.integer(L_target)
  if (L_target < 1L) stop("sbc_draws_from_smc: L_target must be >= 1.")

  ## ESS floor: require ESS > 0.3 * n_particles 
  ess <- 1 / sum(w^2)
  if (ess < 0.3 * n_particles)
    return(list(ok = FALSE, reason = "SMC ESS too low"))

  idx   <- .smc_systematic_resample(w, L_target)
  draws <- smc_result$chain[idx, , drop = FALSE]
  list(ok = TRUE, draws = draws)
}


#' Extract SBC draws from a DIME ensemble result
#'
#' DIME returns a flattened \code{[n_iter * n_chain, d]} post-burn matrix
#' stored row-major by iteration then walker (i.e. rows 1:n_chain are all
#' walkers at iteration 1, rows (n_chain+1):(2*n_chain) are iteration 2,
#' etc.). Within-walker autocorrelation and within-iteration cross-walker
#' correlation both need to be handled.
#'
#' This function thin each walker's sub-chain independently by
#' \code{thin_k = ceiling(n_iter / ceil(L_target / n_chain))} and
#' concatenates, yielding approximately \code{L_target} approximately
#' independent draws.
#'
#' @param dime_result  List returned by \code{\link{run_dime}}. Must contain
#'   \code{$chain} (n_iter * n_chain x d matrix) and \code{$n_walkers}
#'   (integer = n_chain).
#' @param L_target     Positive integer: approximate number of draws to
#'   return.
#' @return An approximately \code{L_target x d} draw matrix (may be slightly
#'   more or fewer due to integer rounding), suitable for
#'   \code{.sbc_ranks(..., thin = 1L)}.
#' @noRd
sbc_draws_from_dime <- function(dime_result, L_target) {
  stopifnot(is.list(dime_result))
  stopifnot(!is.null(dime_result$chain), !is.null(dime_result$n_walkers))

  post_chain <- dime_result$chain
  n_walkers  <- as.integer(dime_result$n_walkers)
  L_target   <- as.integer(L_target)
  n_total    <- nrow(post_chain)
  n_iter     <- n_total %/% n_walkers

  if (n_iter < 1L)
    stop("sbc_draws_from_dime: post_chain has fewer rows than n_walkers.")
  if (L_target < 1L)
    stop("sbc_draws_from_dime: L_target must be >= 1.")

  ## Per-walker thinning: each walker contributes ceil(L_target / n_walkers)
  ## rows. Thin by stride = ceiling(n_iter / ceil(L_target / n_walkers)).
  per_walker <- ceiling(L_target / n_walkers)
  thin_k     <- max(1L, ceiling(n_iter / per_walker))

  ## Reshape [n_iter, n_walkers, d] and thin each walker independently.
  d         <- ncol(post_chain)
  par_names <- colnames(post_chain)
  kept_rows <- list()
  for (j in seq_len(n_walkers)) {
    ## rows for walker j (0-indexed walker): all rows t where (row-1) %% n_walkers == j-1
    walker_rows <- seq(j, n_total, by = n_walkers)  ## rows 1,1+n_walkers,... for walker 1
    thinned     <- walker_rows[seq(1L, length(walker_rows), by = thin_k)]
    kept_rows[[j]] <- thinned
  }

  all_rows  <- unlist(kept_rows, use.names = FALSE)
  draws     <- post_chain[all_rows, , drop = FALSE]
  rownames(draws) <- NULL
  draws
}


## ===========================================================================
## LAYER 1: rank statistic
## ===========================================================================

#' Compute the SBC rank statistic for a single replication
#'
#' For each parameter j, the rank is the number of posterior draws (after
#' thinning) that fall below the "true" (prior-drawn) value
#' \code{theta_tilde[j]} (Talts et al. 2018, eq. 1):
#' \deqn{r_j = \sum_{l=1}^{L'} \mathbb{1}[\theta^{(l)}_j < \tilde\theta_j]}
#' where \eqn{\theta^{(l)}} are the (thinned) posterior draws. For a
#' well-calibrated, continuous posterior, \eqn{r_j} is uniformly distributed
#' on \eqn{\{0, 1, \ldots, L'\}}. Ties (a draw exactly equal to
#' \code{theta_tilde[j]}) are measure-zero for continuous posteriors and are
#' simply not counted (i.e. treated as \code{>= theta_tilde[j]}).
#'
#' @param theta_tilde Named numeric vector of length d: the "true" parameter
#'   draw from the prior used to simulate the data for this replication.
#' @param draws_mat   L x d numeric matrix of posterior draws, columns
#'   matching (a superset of, in any order) \code{names(theta_tilde)}.
#' @param thin        Integer thinning interval (default 1L, i.e. no
#'   thinning). Draws are thinned by taking every \code{thin}-th row,
#'   \code{draws_mat[seq(1, L, by = thin), , drop = FALSE]}.
#' @return Named integer vector of length d (names = \code{names(theta_tilde)})
#'   with each rank in \code{0:L'}, where \code{L'} is the number of
#'   thinned draws.
#' @noRd
.sbc_ranks <- function(theta_tilde, draws_mat, thin = 1L) {
  if (is.null(names(theta_tilde)) || any(names(theta_tilde) == ""))
    stop(".sbc_ranks: theta_tilde must be a fully named vector.")
  if (!all(names(theta_tilde) %in% colnames(draws_mat)))
    stop(".sbc_ranks: draws_mat is missing column(s) for: ",
         paste(setdiff(names(theta_tilde), colnames(draws_mat)), collapse = ", "))

  thin <- as.integer(thin)
  if (is.na(thin) || thin < 1L) stop(".sbc_ranks: thin must be a positive integer.")

  L <- nrow(draws_mat)
  keep <- seq.int(1L, L, by = thin)
  draws_thin <- draws_mat[keep, , drop = FALSE]

  ranks <- vapply(names(theta_tilde), function(nm) {
    sum(draws_thin[, nm] < theta_tilde[[nm]])
  }, integer(1))
  names(ranks) <- names(theta_tilde)
  ranks
}

#' SBC rank statistic for one replication (public helper)
#'
#' Computes the simulation-based calibration rank of the "true" parameter
#' draw among the (thinned) posterior draws of one replication (Talts et al.
#' 2018, eq. 1): for each parameter \eqn{j},
#' \deqn{r_j = \sum_{l=1}^{L} 1[\theta^{(l)}_j < \tilde\theta_j],}{r_j = sum_l 1[theta_j^(l) < theta_tilde_j],}
#' where \eqn{\theta^{(l)}}{theta^(l)}, \eqn{l = 1, \ldots, L}{l = 1, ..., L},
#' are the thinned draws. Ties are not counted. This is the rank used by
#' \code{\link{dynhr_sbc}}; it is exported for bespoke SBC harnesses that
#' run their own sampler, and is intended to be paired with
#' \code{\link{sbc_uniformity_test}}.
#'
#' \strong{Rank support.} The draws are thinned as
#' \code{draws_mat[seq.int(1L, nrow(draws_mat), by = thin), ]}, so the number
#' of thinned draws is
#' \code{L = length(seq.int(1L, nrow(draws_mat), by = thin))}
#' (for a kept chain of \code{n_keep} rows,
#' \code{L = length(seq.int(1L, n_keep, by = thin))}), and every rank lies
#' in \code{0:L} -- that is \code{L + 1} possible values, not \code{L}.
#' This \code{L} is exactly what \code{sbc_uniformity_test(L = )} expects.
#' Note that \code{floor(n_keep / thin)} can be one less than \code{L} (for
#' example \code{n_keep = 4000}, \code{thin = 63} gives \code{L = 64} but
#' \code{floor(n_keep / thin) = 63}); passing the smaller value makes
#' \code{sbc_uniformity_test} stop as soon as the top rank appears.
#'
#' @param theta_tilde Fully named numeric vector: the "true" parameter draw
#'   (from the prior) used to simulate this replication's data.
#' @param draws_mat Numeric matrix of posterior draws, one row per draw, with
#'   column names that include (in any order) \code{names(theta_tilde)}.
#' @param thin Positive integer thinning interval (default \code{1L}, no
#'   thinning).
#' @return Named integer vector, one rank per element of \code{theta_tilde}
#'   (same names), each in \code{0:L} with
#'   \code{L = length(seq.int(1L, nrow(draws_mat), by = thin))}.
#' @seealso \code{\link{sbc_uniformity_test}}, \code{\link{dynhr_sbc}}
#' @references Talts, S., Betancourt, M., Simpson, D., Vehtari, A. and
#'   Gelman, A. (2018). Validating Bayesian inference algorithms with
#'   simulation-based calibration. arXiv:1804.06788.
#' @examples
#' set.seed(1)
#' draws <- cbind(a = rnorm(100), b = rnorm(100))
#' r <- sbc_ranks(c(a = 0, b = 1), draws, thin = 3L)
#' L <- length(seq.int(1L, nrow(draws), by = 3L))   # 34 thinned draws
#' r                                                # each rank in 0:L
#' all(r >= 0L & r <= L)
#' @export
sbc_ranks <- function(theta_tilde, draws_mat, thin = 1L) {
  .sbc_ranks(theta_tilde, draws_mat, thin = thin)
}


## ===========================================================================
## LAYER 1: uniformity test
## ===========================================================================

#' Chi-squared goodness-of-fit test for SBC rank uniformity, plus
#' shift/tail-asymmetry/saturation diagnostics
#'
#' For each parameter (column of \code{ranks_mat}), bins the ranks into
#' \code{n_bins} bins via \code{floor(rank * n_bins / (L + 1))} (so each
#' rank in \code{0:L} maps to a bin in \code{0:(n_bins - 1)}), and runs a
#' chi-squared goodness-of-fit test against the (exact, generally unequal --
#' see "Bin-count exactness" below) expected counts under uniformity.
#'
#' \strong{Motivation (an order-3 pruned-SS incident).} The bare chi-squared
#' verdict both FALSE-ALARMED (a batch with p = 0.011 driven partly by rank
#' noise) and UNDER-DETECTED (a "calibrated" batch with a one-sided top-bin
#' excess that replicated across reruns). The decisive signal in both cases
#' was structural -- an elevated MEAN rank (shifted posterior) and a
#' ONE-SIDED tail excess -- neither of which the omnibus chi-squared
#' statistic is powerful against (it sees only squared deviations, blind to
#' sign and to a whole-distribution shift's location vs. spread). This
#' function therefore adds two targeted diagnostics (\code{mean_rank_z},
#' \code{tail_asym_z}) computed per parameter alongside the existing
#' chi-squared table, and folds them into the verdict logic (see below).
#'
#' \strong{Caveat} (Talts et al. 2018, sec 4.1; Sailynoja et al. 2022): the
#' chi-squared test on SBC rank bins is an approximate, omnibus check. It can
#' have low power against specific, structured miscalibrations (e.g. ranks
#' that are uniform marginally per parameter but jointly non-uniform), and a
#' single non-significant p-value does not certify calibration. The rank
#' histograms (see \code{\link{dynhr_sbc}}'s \code{plot} element) should
#' always be visually inspected for systematic departures from uniformity
#' (U-shapes indicating posteriors too narrow, hump shapes indicating
#' posteriors too wide, or trends indicating bias) -- this is precisely what
#' the chi-squared test, applied per-parameter, can miss when looking only at
#' p-values.
#'
#' \strong{Bin-count exactness.} Ranks live on \code{0:L} (\code{L + 1}
#' distinct integer values); when \code{L + 1} is not divisible by
#' \code{n_bins}, the \code{floor(rank * n_bins / (L + 1))} binning gives
#' bins unequal *integer* coverage (e.g. \code{L = 160}, \code{n_bins = 9}
#' gives 8 bins of width 18 and one of width 17). The expected per-bin count
#' under uniformity is computed EXACTLY from this integer partition
#' (\code{n_repl * (bin width) / (L + 1)}), not the naive \code{n_repl /
#' n_bins}.
#'
#' \strong{Diagnostics (per parameter).}
#' \describe{
#'   \item{\code{mean_rank_z}}{\code{z = (mean(rank)/L - 0.5) *
#'     sqrt(12 * L * n_repl / (L + 2))}. Under uniformity the rank is
#'     discrete uniform on \code{0:L}, so \code{rank/L} has mean 0.5 and
#'     variance \code{(L + 2) / (12 L)} (\code{1/12} only as
#'     \code{L -> Inf}), and this is (asymptotically) a standard normal
#'     statistic sensitive to a SHIFTED posterior (elevated or depressed mean
#'     rank) -- a signature the chi-squared statistic, which only sees
#'     squared per-bin deviations, is not targeted at.}
#'   \item{\code{tail_asym_z}}{Tails are the \code{w} lowest and \code{w}
#'     highest INTEGER ranks, \code{w = max(1, floor((L + 1) / n_bins))}:
#'     equal-size, nonempty, and independent of the histogram binning (with
#'     \code{L = 18} and 20 bins the last bin is empty, but rank 18 is still
#'     a tail). With \code{n_top} / \code{n_bottom} the tail counts, the
#'     reported \code{z = (n_top - n_bottom) / sqrt(n_top + n_bottom)} (0 if
#'     both are 0) is descriptive; its p-value \code{p_tail_asym} is EXACT:
#'     conditional on the total tail count, \code{n_top ~ Binomial(m, 1/2)}
#'     under uniformity (two-sided \code{binom.test}). It is reflection
#'     symmetric (\code{r -> L - r}) and valid for sparse counts. Large
#'     \code{|z|} indicates a ONE-SIDED tail excess (consistent with a
#'     shift); a symmetric U-shape gives \code{z ~ 0} even though the
#'     chi-squared statistic flags it.}
#'   \item{\code{extreme_frac}}{Fraction of ranks exactly equal to 0 or
#'     \code{L} -- saturated ranks, a symptom of chain ESS much smaller than
#'     \code{L} (ESS << L collapses the rank distribution onto the
#'     endpoints).}
#' }
#'
#' \strong{Verdict logic (family-wise).} Each parameter contributes up to
#' three statistics: the chi-squared p-value, a two-sided normal p-value for
#' \code{mean_rank_z}, and the EXACT conditional-binomial tail p-value (table columns
#' \code{p_mean_rank}, \code{p_tail_asym}). The headline \code{verdict}
#' applies a Bonferroni correction over ALL \code{n_tests} (up to
#' \code{3 * d}) statistics: \code{"miscalibrated"} if any p-value is at or
#' below \code{alpha / n_tests} (\code{alpha = 0.05}), \code{"suspect"} if
#' none is but one is at or below \code{alpha_suspect / n_tests}
#' (\code{alpha_suspect = 0.20}), else \code{"calibrated"}. By the Bonferroni
#' inequality the false-\code{"miscalibrated"} probability on a calibrated
#' sampler is AT MOST \code{alpha} (and \code{"suspect"} or worse at most
#' \code{alpha_suspect}) only insofar as each p-value is valid: the tail
#' p-value is exact (conservative, since discrete), but the chi-squared and
#' mean-rank p-values are asymptotic, so with few replications (small
#' expected bin counts) or small \code{L} the nominal levels are
#' approximate, not guaranteed, and the actual rates are typically below
#' nominal because of Bonferroni and discreteness. The table's \code{flag} column marks the parameters
#' responsible.
#'
#' \strong{Unadjusted screen.} \code{verdict_unadjusted} is the rule used up
#' to 0.9.4.78, kept as a more sensitive per-parameter screen:
#' \code{"miscalibrated"} if the chi-squared p-value is significant after a
#' Bonferroni correction over the \code{d} parameters only, or
#' \code{|mean_rank_z| > 3}, or \code{|tail_asym_z| > 3}; \code{"suspect"}
#' if either \code{|z|} lies in \code{[2, 3]}. Its thresholds do not depend
#' on \code{d}, so its false-alarm rate grows with the number of parameters:
#' on exactly uniform ranks with 12 parameters it returns
#' \code{"calibrated"} about 40\% of the time, \code{"suspect"} about 50\%
#' and \code{"miscalibrated"} about 10\%. Read it as a prompt to look at
#' the histograms, not as a finding.
#'
#' \code{"insufficient"} if the input carries no
#' usable rank-uniformity signal: either every observed rank is identical
#' (\code{L == 0}, e.g. a single posterior draw or too few replications to
#' see any spread) or every parameter's chi-squared test degenerated to
#' \code{NA} (e.g. \code{n_bins} finer than the number of distinct integer
#' ranks). This never crashes -- it degrades gracefully instead of leaking
#' an \code{NA} into the verdict comparison. Zero replications (\code{nrow(
#' ranks_mat) == 0}) is instead treated as caller error and raises directly.
#'
#' @param ranks_mat \code{n_repl x d} integer matrix of SBC ranks (one row
#'   per replication, one column per parameter), each entry in
#'   \code{0:L}. Column names are taken as parameter names.
#' @param L Integer: the TRUE rank support \code{L} (ranks live in
#'   \code{0:L}), i.e. the number of thinned posterior draws each rank was
#'   computed from. For ranks from \code{\link{sbc_ranks}} on a kept chain of
#'   \code{n_keep} rows thinned by \code{thin} this is
#'   \code{L = length(seq.int(1L, n_keep, by = thin))} (not
#'   \code{floor(n_keep / thin)}, which can be one smaller, and not that
#'   count minus one). \code{NULL} (default) falls back to
#'   \code{max(ranks_mat)} with a warning -- inferring the support from the
#'   OBSERVED ranks is WRONG whenever the top rank never appears by chance
#'   (e.g. no replication's kept draws all landed above theta*), which
#'   silently narrows the bins and can hide a real miscalibration signal.
#'   Callers that know their harness's rank support should always pass it
#'   explicitly.
#' @param n_bins    Number of histogram bins. Default: a divisor-friendly
#'   choice, \code{min(20, floor(n_repl / 5))}, with a floor of 2.
#' @param draws     Optional: a list of per-replication chain matrices (or a
#'   single representative \code{n_draws x d} chain matrix) used ONLY to
#'   estimate per-parameter split-chain ESS via the package's Vehtari et al.
#'   (2021) estimator (Geyer initial positive + monotone sequence, computed on
#'   the split chain). When supplied, \code{$ess} is
#'   populated and the print method warns if \code{ess < 5 * L} ("ranks are
#'   noise-dominated"). Default \code{NULL} (no ESS diagnostic).
#' @return A list with class \code{"dynhr_sbc_uniformity"}:
#'   \describe{
#'     \item{table}{\code{data.frame(parameter, chisq, df, p_value,
#'       mean_rank_z, tail_asym_z, extreme_frac, p_mean_rank, p_tail_asym,
#'       flag)}.}
#'     \item{n_bins}{Number of bins used.}
#'     \item{alpha, alpha_suspect}{Family-wise levels of the headline
#'       verdict (0.05 and 0.20).}
#'     \item{n_tests}{Number of usable statistics the headline correction
#'       runs over.}
#'     \item{alpha_per_test, alpha_suspect_per_test}{The per-statistic
#'       thresholds \code{alpha / n_tests} and
#'       \code{alpha_suspect / n_tests}.}
#'     \item{alpha_bonferroni}{\code{alpha / d}, the chi-squared threshold
#'       of the unadjusted screen.}
#'     \item{alpha_sidak}{\code{1 - (1 - alpha)^(1/d)}.}
#'     \item{verdict}{Headline: \code{"calibrated"}, \code{"suspect"},
#'       \code{"miscalibrated"}, or \code{"insufficient"} -- see "Verdict
#'       logic" above.}
#'     \item{verdict_unadjusted}{The fixed-threshold screen -- see
#'       "Unadjusted screen" above.}
#'     \item{note}{One-paragraph statement of the correction applied and
#'       the thresholds it implies for this input.}
#'     \item{ess}{Named numeric vector of per-parameter chain ESS, or
#'       \code{NULL} if \code{draws} was not supplied.}
#'   }
#'
#' \strong{Use in bespoke harnesses.} This is the verdict step of
#' \code{\link{dynhr_sbc}}, exported so that SBC studies that run their own
#' prior draw / simulate / sample loop can reuse it: compute one row of
#' ranks per replication with \code{\link{sbc_ranks}}, stack them into
#' \code{ranks_mat}, and pass the true support
#' \code{L = length(seq.int(1L, n_keep, by = thin))}.
#' @seealso \code{\link{sbc_ranks}}, \code{\link{dynhr_sbc}}
#' @references Talts, S., Betancourt, M., Simpson, D., Vehtari, A. and
#'   Gelman, A. (2018). Validating Bayesian inference algorithms with
#'   simulation-based calibration. arXiv:1804.06788.
#' @examples
#' set.seed(42)
#' L <- 63L                                  # ranks live in 0:63
#' ranks <- cbind(a = sample.int(L + 1L, 200, replace = TRUE) - 1L,  # uniform
#'                b = rbinom(200, L, 0.2))                           # shifted
#' u <- sbc_uniformity_test(ranks, L = L, n_bins = 8L)
#' u$table[, c("parameter", "p_value", "mean_rank_z")]
#' u$verdict
#' @export
sbc_uniformity_test <- function(ranks_mat, L = NULL, n_bins = NULL, draws = NULL) {
  if (is.null(dim(ranks_mat))) ranks_mat <- matrix(ranks_mat, ncol = 1)
  n_repl <- nrow(ranks_mat)
  d      <- ncol(ranks_mat)
  par_names <- colnames(ranks_mat)
  if (is.null(par_names)) par_names <- paste0("theta", seq_len(d))

  ## Fail loud on truly unusable input (garbage in, not a graceful verdict):
  ## no replications means there is nothing to test.
  if (n_repl < 1L) {
    stop("sbc_uniformity_test: ranks_mat has 0 rows -- need at least 1 ",
         "SBC replication to test.")
  }

  if (is.null(n_bins)) {
    n_bins <- max(2L, min(20L, floor(n_repl / 5)))
  }
  n_bins <- as.integer(n_bins)
  if (n_bins < 2L) stop("sbc_uniformity_test: n_bins must be >= 2.")

  ## True rank support L' (#7 one-liner, adversarial review): inferring it
  ## from max(ranks_mat) is wrong whenever the top rank never appears by
  ## chance -- silently narrowing the bins and potentially hiding a real
  ## miscalibration signal. Callers that know their harness's rank support
  ## (thin_L / L_effective / the kept-draw count) should pass it via `L`.
  if (is.null(L)) {
    .dynhr_warn("sbc_uniformity_test: `L` (true rank support) not supplied -- ",
            "inferring L = max(ranks_mat) from the OBSERVED ranks. This is ",
            "WRONG whenever the top rank never appears by chance (no ",
            "replication's kept draws happened to land above theta*), which ",
            "silently narrows the bins and can hide a real miscalibration ",
            "signal. Pass the harness's actual rank support explicitly via ",
            "the `L` argument.", call. = FALSE)
    L_eff <- max(ranks_mat, na.rm = TRUE)         ## L' (observed fallback)
  } else {
    if (!is.numeric(L) || length(L) != 1L || !is.finite(L) || L < 0 ||
        L != as.integer(L)) {
      stop("sbc_uniformity_test: `L` must be a non-negative integer scalar ",
           "(the true rank support; ranks live in 0:L).")
    }
    L_eff <- as.integer(L)
    if (max(ranks_mat, na.rm = TRUE) > L_eff) {
      stop("sbc_uniformity_test: an observed rank (", max(ranks_mat, na.rm = TRUE),
           ") exceeds the supplied `L` (", L_eff, ") -- check that `L` matches ",
           "the harness's actual rank support.")
    }
  }
  L_plus1 <- L_eff + 1L                         ## L' + 1

  ## Degenerate case: every observed rank is identical (e.g. L' == 0, or a
  ## tiny n_repl that happened to land on one bucket) -- the exact-binning
  ## scheme below then produces expected_exact == 0 for some bin with
  ## counts == 0 there too, i.e. a 0/0 chisq contribution (NaN), which would
  ## otherwise leak an NA into the verdict if()-chain. There is no usable
  ## rank *distribution* to test against uniformity in this case, so report
  ## an "insufficient" verdict rather than crash or silently mis-flag.
  if (L_eff < 1L) {
    tab <- data.frame(parameter = par_names, chisq = NA_real_, df = NA_integer_,
                       p_value = NA_real_, mean_rank_z = NA_real_,
                       tail_asym_z = NA_real_, extreme_frac = NA_real_,
                       p_mean_rank = NA_real_, p_tail_asym = NA_real_,
                       flag = "", stringsAsFactors = FALSE)
    return(structure(
      list(
        table            = tab,
        n_bins           = n_bins,
        alpha            = 0.05,
        alpha_suspect    = 0.20,
        n_tests          = 0L,
        alpha_per_test   = NA_real_,
        alpha_suspect_per_test = NA_real_,
        alpha_bonferroni = NA_real_,
        alpha_sidak      = NA_real_,
        verdict          = "insufficient",
        verdict_unadjusted = "insufficient",
        note             = "No usable rank spread: no test was run.",
        ess              = NULL,
        L_effective      = L_eff
      ),
      class = "dynhr_sbc_uniformity"
    ))
  }

  ## Exact expected bin counts: partition the L'+1 integer ranks 0:L' by the
  ## SAME binning rule used for the data, then expected count for bin b is
  ## n_repl * (# integer ranks mapping to b) / (L' + 1). This differs from
  ## n_repl / n_bins whenever (L' + 1) is not divisible by n_bins.
  all_ranks_bins <- floor((0:L_eff) * n_bins / L_plus1)
  all_ranks_bins <- pmin(all_ranks_bins, n_bins - 1L)
  bin_widths     <- tabulate(all_ranks_bins + 1L, nbins = n_bins)  ## integer counts per bin, sums to L'+1
  expected_exact <- n_repl * bin_widths / L_plus1

  rows <- lapply(seq_len(d), function(j) {
    ranks_j <- ranks_mat[, j]
    bins <- floor(ranks_j * n_bins / L_plus1)
    bins <- pmin(bins, n_bins - 1L)  ## guard rank == L' edge case
    counts <- tabulate(bins + 1L, nbins = n_bins)
    ## Guard 0/0: a bin with expected_exact == 0 (n_bins finer than the
    ## number of distinct integer ranks, L' + 1) necessarily also has
    ## counts == 0 there (no integer rank maps to it), so its GOF
    ## contribution is a no-information 0, not NaN -- without this guard,
    ## an NaN chisq_val propagates to p_value = NA and then leaks into the
    ## verdict if()-chain below (missing value where TRUE/FALSE needed).
    zero_exp <- expected_exact == 0
    chisq_val <- sum(((counts - expected_exact)^2 / expected_exact)[!zero_exp])
    df <- sum(!zero_exp) - 1L
    ## df < 1 (<= 1 bin with any expected mass) leaves no GOF test to run --
    ## NA out the chisq/p_value rather than call pchisq() with a degenerate
    ## df (which itself can return NaN and leak into the verdict below).
    p_val <- if (df < 1L) NA_real_ else
      stats::pchisq(chisq_val, df = df, lower.tail = FALSE)

    ## mean_rank_z: detects a SHIFTED posterior (elevated/depressed mean rank).
    ## Under calibration the rank is DISCRETE uniform on 0:L', so rank/L' has
    ## mean 0.5 and variance (L'+2)/(12 L'), not the continuous 1/12: the
    ## continuous value understates the variance by a factor L'/(L'+2) and
    ## inflates |z| (L' = 1: by sqrt(3), enough for a false "miscalibrated"
    ## from 43/57 ranks, whose exact two-sided binomial p is 0.193).
    mean_rank_z <- (mean(ranks_j) / L_eff - 0.5) *
      sqrt(12 * L_eff * n_repl / (L_eff + 2))

    ## tail_asym: one-sided tail excess (large |z|) vs. a symmetric U-shape
    ## (z ~ 0, caught by chisq instead). The tails are defined on INTEGER
    ## RANKS, independent of the binning: the w lowest and the w highest
    ## integer ranks (equal size w, nonempty, w = max(1, floor((L'+1) /
    ## n_bins)) so the tails are never larger than a histogram bin). Under
    ## uniformity both tails have probability w/(L'+1), so CONDITIONAL on the
    ## total tail count m the top count is Binomial(m, 1/2): an exact test
    ## (no normal approximation, valid for sparse counts, reflection
    ## symmetric r -> L' - r). The old floor-binned last bin could contain no
    ## possible rank (L' = 18, 20 bins), leaving a test of the zero count
    ## alone with an anti-conservative normal approximation. The reported
    ## tail_asym_z is the descriptive (n_top - n_bottom)/sqrt(m).
    w_tail   <- max(1L, as.integer(floor(L_plus1 / n_bins)))
    n_bottom <- sum(ranks_j < w_tail)
    n_top    <- sum(ranks_j >= L_plus1 - w_tail)
    m_tail   <- n_top + n_bottom
    tail_asym_z <- if (m_tail == 0L) 0 else (n_top - n_bottom) / sqrt(m_tail)
    p_tail <- if (m_tail == 0L) 1 else
      stats::binom.test(n_top, m_tail, 0.5)$p.value

    ## extreme_frac: saturated ranks (rank == 0 or L'), symptom of ESS << L'.
    extreme_frac <- mean(ranks_j == 0L | ranks_j == L_eff)

    data.frame(parameter = par_names[j], chisq = chisq_val, df = df,
               p_value = p_val, mean_rank_z = mean_rank_z,
               tail_asym_z = tail_asym_z, p_tail_asym = p_tail,
               extreme_frac = extreme_frac,
               stringsAsFactors = FALSE)
  })
  tab <- do.call(rbind, rows)

  alpha <- 0.05
  alpha_suspect <- 0.20
  alpha_bonf  <- alpha / d
  alpha_sidak <- 1 - (1 - alpha)^(1 / d)

  ## Two-sided normal p-values for the two z diagnostics, so all three
  ## per-parameter statistics sit on one scale for the family-wise rule.
  tab$p_mean_rank <- 2 * stats::pnorm(-abs(tab$mean_rank_z))
  ## p_tail_asym: exact conditional binomial p-value (see above).

  ## HEADLINE verdict: Bonferroni over EVERY statistic examined (chisq,
  ## mean-rank z and tail z for each parameter: up to 3 * d tests), so the
  ## chance of a false "miscalibrated" on a calibrated sampler is <= alpha
  ## whatever the number of parameters, and of a false "suspect or worse"
  ## <= alpha_suspect. NA p-values (no evidence) are not counted and never
  ## flag.
  p_all   <- cbind(tab$p_value, tab$p_mean_rank, tab$p_tail_asym)
  n_tests <- sum(!is.na(p_all))
  alpha_per_test         <- if (n_tests > 0L) alpha / n_tests else NA_real_
  alpha_suspect_per_test <- if (n_tests > 0L) alpha_suspect / n_tests else NA_real_
  p_min_par <- apply(p_all, 1L, function(r) if (all(is.na(r))) NA_real_ else min(r, na.rm = TRUE))
  miscal_flag  <- isTRUE_vec(p_min_par <= alpha_per_test)
  suspect_flag <- !miscal_flag & isTRUE_vec(p_min_par <= alpha_suspect_per_test)
  tab$flag <- ifelse(miscal_flag, "miscalibrated", ifelse(suspect_flag, "suspect", ""))

  ## DETAILED (unadjusted) verdict: the pre-0.9.4.79 rule, kept as a
  ## per-parameter-level screen. Its thresholds are fixed (chisq Bonferroni
  ## over d only; |z| > 3; |z| >= 2), so its false-alarm rate GROWS with d.
  ## NA flags are treated as FALSE (no evidence).
  chisq_flag_u   <- isTRUE_vec(tab$p_value <= alpha_bonf)
  shift_flag_u   <- isTRUE_vec(abs(tab$mean_rank_z) > 3 | abs(tab$tail_asym_z) > 3)
  suspect_flag_u <- !(chisq_flag_u | shift_flag_u) &
    isTRUE_vec(abs(tab$mean_rank_z) >= 2 | abs(tab$tail_asym_z) >= 2)

  ## If EVERY parameter's chisq test was unusable (all p_value NA), there is
  ## no uniformity evidence at all -- report "insufficient" rather than the
  ## misleadingly confident "calibrated" a naive all-FALSE flag vector would
  ## otherwise produce.
  insufficient <- all(is.na(tab$p_value))
  verdict <- if (insufficient) {
    "insufficient"
  } else if (any(miscal_flag)) {
    "miscalibrated"
  } else if (any(suspect_flag)) {
    "suspect"
  } else {
    "calibrated"
  }
  verdict_unadjusted <- if (insufficient) {
    "insufficient"
  } else if (any(chisq_flag_u | shift_flag_u)) {
    "miscalibrated"
  } else if (any(suspect_flag_u)) {
    "suspect"
  } else {
    "calibrated"
  }
  note <- sprintf(paste0(
    "Headline verdict is family-wise: Bonferroni over the %d statistics ",
    "examined (chisq, mean-rank z, tail z per parameter). 'miscalibrated' ",
    "if any p <= %.2g (family-wise %.2f; |z| > %.2f), 'suspect' if any ",
    "p <= %.2g (family-wise %.2f; |z| > %.2f). `verdict_unadjusted` is the ",
    "fixed-threshold screen (chisq Bonferroni over parameters only, |z| > 3, ",
    "|z| >= 2); its false-alarm rate grows with the number of parameters."),
    n_tests, alpha_per_test, alpha, stats::qnorm(1 - alpha_per_test / 2),
    alpha_suspect_per_test, alpha_suspect,
    stats::qnorm(1 - alpha_suspect_per_test / 2))

  ## Optional ESS diagnostic. `draws` can be a single n_draws x d chain
  ## matrix (representative chain) or a list of such matrices (one per
  ## replication, e.g. for a spot-check subset) -- in the list case, ESS is
  ## computed per-chain per-parameter and averaged.
  ess <- NULL
  if (!is.null(draws)) {
    draws_list <- if (is.list(draws) && !is.matrix(draws)) draws else list(draws)
    ess_mat <- vapply(draws_list, function(ch) {
      ch <- as.matrix(ch)
      cn <- colnames(ch)
      vapply(seq_len(d), function(j) {
        col <- if (!is.null(cn) && par_names[j] %in% cn) ch[, par_names[j]] else ch[, j]
        ## Split-chain ESS via the package's single Vehtari et al. (2021)
        ## estimator. The old `.effective_sample_size()` counted lag 0 in the
        ## first Geyer pair, capping ESS at N/3 even for iid draws -- which
        ## made the "ranks are noise-dominated" warning fire ~3x too eagerly.
        .d5_ess_basic(.d5_split(matrix(as.numeric(col), ncol = 1L)))
      }, numeric(1))
    }, numeric(d))
    ess <- if (is.matrix(ess_mat)) rowMeans(ess_mat) else mean(ess_mat)
    names(ess) <- par_names
  }

  structure(
    list(
      table            = tab,
      n_bins           = n_bins,
      alpha            = alpha,
      alpha_suspect    = alpha_suspect,
      n_tests          = n_tests,
      alpha_per_test   = alpha_per_test,
      alpha_suspect_per_test = alpha_suspect_per_test,
      alpha_bonferroni = alpha_bonf,
      alpha_sidak      = alpha_sidak,
      verdict          = verdict,
      verdict_unadjusted = verdict_unadjusted,
      note             = note,
      ess              = ess,
      L_effective      = L_eff
    ),
    class = "dynhr_sbc_uniformity"
  )
}


#' @exportS3Method
#' @noRd
print.dynhr_sbc_uniformity <- function(x, ...) {
  cat("SBC rank uniformity test\n")
  cat(strrep("-", 60), "\n")
  cat(sprintf("Bins: %d\n\n", x$n_bins))

  tab <- x$table
  tab$chisq       <- round(tab$chisq, 3)
  tab$p_value     <- signif(tab$p_value, 4)
  tab$mean_rank_z <- round(tab$mean_rank_z, 3)
  tab$tail_asym_z <- round(tab$tail_asym_z, 3)
  tab$extreme_frac <- signif(tab$extreme_frac, 3)
  tab$p_mean_rank <- signif(tab$p_mean_rank, 3)
  tab$p_tail_asym <- signif(tab$p_tail_asym, 3)
  print(tab, row.names = FALSE)

  cat(sprintf("\nVerdict: %s\n", x$verdict))
  if (!is.null(x$note)) cat(strwrap(x$note, width = 76), sep = "\n")
  if (!is.null(x$verdict_unadjusted))
    cat(sprintf("Unadjusted (fixed-threshold) verdict: %s\n", x$verdict_unadjusted))
  cat("(insufficient: no usable rank spread/GOF signal -- more replications\n")
  cat(" needed, not a calibration finding)\n")

  if (!is.null(x$ess)) {
    l_floor <- 5 * x$L_effective
    low_ess <- x$ess[x$ess < l_floor]
    if (length(low_ess) > 0) {
      cat(sprintf(
        "\nWARNING: chain ESS < 5 * L' (%.0f) for: %s -- ranks are\n",
        l_floor, paste(names(low_ess), sprintf("(ESS=%.0f)", low_ess), collapse = ", ")))
      cat("noise-dominated; lengthen/thin chains or use exact-quadrature PITs.\n")
    }
  }

  cat("\nNote: chi-squared p-values on SBC ranks are an approximate, omnibus\n")
  cat("check. Always inspect the rank histograms for systematic departures\n")
  cat("from uniformity.\n")

  invisible(x)
}


## ===========================================================================
## LAYER 1: rank-histogram plot
## ===========================================================================

#' Build SBC rank-histogram facet plot with 99% expected-count band
#'
#' One facet per parameter. Each facet shows a histogram of that parameter's
#' SBC ranks (binned as in \code{sbc_uniformity_test}), overlaid with
#' a shaded band giving the 99% expected-count interval for a uniform
#' histogram, \code{qbinom(c(.005, .995), n_repl, 1 / n_bins)}.
#'
#' @param ranks_mat \code{n_repl x d} integer matrix of SBC ranks.
#' @param n_bins    Number of bins (see \code{sbc_uniformity_test}).
#' @return A ggplot object, or \code{NULL} if the \pkg{ggplot2} package is
#'   not available.
#' @noRd
.sbc_rank_hist_plot <- function(ranks_mat, n_bins = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) return(NULL)

  if (is.null(dim(ranks_mat))) ranks_mat <- matrix(ranks_mat, ncol = 1)
  n_repl <- nrow(ranks_mat)
  d      <- ncol(ranks_mat)
  par_names <- colnames(ranks_mat)
  if (is.null(par_names)) par_names <- paste0("theta", seq_len(d))

  if (is.null(n_bins)) n_bins <- max(2L, min(20L, floor(n_repl / 5)))
  n_bins <- as.integer(n_bins)

  L_plus1 <- max(ranks_mat, na.rm = TRUE) + 1L

  hist_df <- do.call(rbind, lapply(seq_len(d), function(j) {
    ranks_j <- ranks_mat[, j]
    bins <- floor(ranks_j * n_bins / L_plus1)
    bins <- pmin(bins, n_bins - 1L)
    counts <- tabulate(bins + 1L, nbins = n_bins)
    data.frame(parameter = par_names[j], bin = seq_len(n_bins) - 1L,
               count = counts, stringsAsFactors = FALSE)
  }))
  hist_df$parameter <- factor(hist_df$parameter, levels = par_names)

  expected <- n_repl / n_bins
  band <- stats::qbinom(c(0.005, 0.995), size = n_repl, prob = 1 / n_bins)

  band_df <- data.frame(ymin = band[1], ymax = band[2])

  col_band <- "#CCCCCC"
  col_bar  <- if (exists("dynhr_colours", mode = "list")) {
    tryCatch(dynhr_colours$mid_blue %||% "#1B7CB6", error = function(e) "#1B7CB6")
  } else {
    "#1B7CB6"
  }

  p <- ggplot2::ggplot(hist_df, ggplot2::aes(x = bin, y = count)) +
    ggplot2::geom_rect(
      data = band_df, inherit.aes = FALSE,
      ggplot2::aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
      fill = col_band, alpha = 0.4
    ) +
    ggplot2::geom_hline(yintercept = expected, linetype = "dashed",
                        colour = "grey40", linewidth = 0.4) +
    ggplot2::geom_col(fill = col_bar, width = 0.9) +
    ggplot2::facet_wrap(~ parameter, scales = "free_y") +
    ggplot2::labs(
      title = "SBC rank histograms",
      subtitle = sprintf(
        "%d replications, %d bins; shaded band = 99%% expected range under uniformity",
        n_repl, n_bins),
      x = "Rank bin", y = "Count")

  if (exists("theme_dynhr", mode = "function")) {
    p <- p + theme_dynhr()
  }
  p
}


## ===========================================================================
## LAYER 2: pipeline driver
## ===========================================================================

#' Draw the latent state from its stationary Gaussian law (internal)
#'
#' \eqn{s_0 \sim N(0, P_0)} with \eqn{P_0} the Lyapunov solution for
#' \code{(TT, RR, Sigma_e)}; the symmetric square root handles a singular
#' \eqn{P_0}.
#' @param TT,RR State transition and shock loading.
#' @param Sigma_e Shock covariance.
#' @return Numeric vector of length \code{nrow(TT)}.
#' @noRd
.sbc_stationary_state_draw <- function(TT, RR, Sigma_e) {
  n_state <- nrow(TT)
  if (n_state == 0L) return(numeric(0))
  eg <- eigen(kf_stationary_init(TT, RR, Sigma_e), symmetric = TRUE)
  as.numeric(eg$vectors %*% (sqrt(pmax(eg$values, 0)) * stats::rnorm(n_state)))
}


#' Single SBC replication: prior draw -> simulate -> posterior -> ranks
#'
#' Structured as a single function so a future parallel driver can dispatch
#' replications via \code{mirai} with a one-line change (each call is
#' self-contained given \code{model}/\code{compiled}/\code{prior_spec}).
#'
#' @param i             Replication index (used only for messages/seeding by
#'   the caller).
#' @param model         Parsed dynhr_mod.
#' @param compiled      dynhr_compiled (from \code{compile_model()}).
#' @param prior_spec    Prior specification data.frame.
#' @param prior_sampler Function() -> named numeric vector, drawn from the
#'   prior (from \code{.smc_make_prior_sampler()}).
#' @param obs_vars      Character vector of observed variable names.
#' @param T_obs         Number of observation periods to simulate.
#' @param presample     Number of pre-sample burn-in periods for the latent
#'   state (default 50L); skipped (forced to 0) for unit-root models, but
#'   unit-root models are rejected upstream in \code{dynhr_sbc()}.
#' @param n_draws,n_burn,thin Sampler / SBC settings, see \code{dynhr_sbc()}.
#' @param sampler       Currently only \code{"rwmh"} is supported.
#' @param me_variance,lik_init,transform_params,adapt_cov Forwarded to
#'   \code{make_log_posterior()} / \code{rwmh()} / \code{build_param_transform()}.
#' @param likelihood    Likelihood type: \code{"gaussian"} (default),
#'   \code{"cumulant"}, \code{"whittle"}, or \code{"tpf"}.
#' @param order         Perturbation order for simulating the DGP. For
#'   \code{likelihood = "tpf"} the DGP should be order 2 (pruned) to match
#'   the likelihood order; default 1 matches the Kalman filter.
#' @param seed          RNG seed for this replication (caller passes
#'   \code{.child_seeds(seed_base, n, "sbc_replications")[i]}).
#' @return A list with either \code{$ok = TRUE, $ranks = <named integer
#'   vector>, $L_effective = <int>} or \code{$ok = FALSE, $reason =
#'   <character>}.
#' @noRd
.sbc_one_replication <- function(i, model, compiled, prior_spec, prior_sampler,
                                  obs_vars, T_obs, presample,
                                  n_draws, n_burn, thin, sampler,
                                  me_variance, lik_init,
                                  transform_params, adapt_cov,
                                  likelihood = "gaussian",
                                  order = 1L,
                                  seed, verbose,
                                  innovation_check = FALSE,
                                  ...) {

  set.seed(seed)

  ## ---- Step 1: prior draw -----------------------------------------------
  theta_tilde <- prior_sampler()

  ## Inject estimated shock stds (Dynare `stderr <shock>`) as well as structural
  ## params, so the SBC data-generating process uses the DRAWN std -- not the
  ## frozen calibration. Without this, SBC for shock-std params is invalid (the
  ## synthetic data ignores theta_tilde's stds; see the P0 likelihood bug).
  params <- .apply_theta_to_params(model, theta_tilde)

  ## ---- Step 2: solve the model at theta_tilde ---------------------------
  ## A solver ERROR is kept (as the condition object) so the replication's
  ## failure reason carries its message: a bare "did not converge" made a
  ## genuine bug indistinguishable from a prior draw outside the solving
  ## region (dynhr_sbc() now reports every reason, see .sbc_report_failures).
  ss <- tryCatch(
    solve_steady(compiled, params, endo_names = model$var_names,
                 exo_names = model$varexo_names, verbose = FALSE),
    error = function(e) e
  )
  if (inherits(ss, "error"))
    return(list(ok = FALSE, reason = paste0("steady-state solve error: ",
                                            conditionMessage(ss))))
  if (is.null(ss) || !isTRUE(ss$converged))
    return(list(ok = FALSE, reason = "steady state did not converge"))
  ## Parameters assigned in steady_state_model take their value at this theta,
  ## as in the likelihood: the DGP's Sigma_e, skewness and order-2 rule read
  ## them.
  params <- .params_at_ss(model, params, ss$params)

  dr <- tryCatch(
    solve_perturbation(model, compiled, ss, params, verbose = FALSE),
    error = function(e) e
  )
  if (inherits(dr, "error"))
    return(list(ok = FALSE, reason = paste0("perturbation solve error: ",
                                            conditionMessage(dr))))
  if (is.null(dr) || !isTRUE(dr$bk_satisfied))
    return(list(ok = FALSE, reason = "perturbation solve failed or BK violated"))

  ## ---- Step 3: simulate Y from the state space at theta_tilde -----------
  ## Mirror kalman_filter()'s state-space convention exactly (R/kalman-filter.R,
  ## ~lines 460-480): TT/RR from the state rows of ghx/ghu, ZZ/DD from the
  ## observed-variable rows, d = steady state of the observed variables.
  state_idx <- dr$state_idx
  endo      <- dr$endo_names
  exo       <- dr$exo_names
  n_state   <- length(state_idx)
  n_exo     <- length(exo)

  obs_idx <- match(obs_vars, endo)
  if (any(is.na(obs_idx)))
    stop("Observed variables not found in model: ",
         paste(obs_vars[is.na(obs_idx)], collapse = ", "))

  ghx <- dr$ghx; ghu <- dr$ghu
  TT  <- ghx[state_idx, , drop = FALSE]
  RR  <- ghu[state_idx, , drop = FALSE]
  ZZ  <- ghx[obs_idx,   , drop = FALSE]
  DD  <- ghu[obs_idx,   , drop = FALSE]
  d_obs <- dr$ys[obs_vars]

  Sigma_e <- .get_shock_cov(model, exo, params)

  ## Unit-root check, mirroring kalman_filter's lik_init = "auto" resolution.
  tt_radius <- .state_radius(TT, dr)
  is_unit_root <- tt_radius > 1 - 1e-6
  if (is_unit_root) {
    stop("dynhr_sbc: model has a unit root (max |eigenvalue(TT)| = ",
         signif(tt_radius, 6), " >= 1 - 1e-6). SBC requires a ",
         "proper (stationary) data-generating process to draw s_0 from; ",
         "the diffuse prior used by the Kalman filter for unit-root models ",
         "does not correspond to any proper simulation distribution. ",
         "SBC is not applicable to this model as specified.")
  }

  n_total <- presample + T_obs
  n_obs   <- length(obs_vars)

  ## Cholesky factor of Sigma_e for drawing e_t ~ N(0, Sigma_e). Sigma_e may
  ## be singular if some shocks have zero variance; use a robust factor.
  L_e <- tryCatch(t(chol(Sigma_e)), error = function(e) {
    eg <- eigen(Sigma_e, symmetric = TRUE)
    vals <- pmax(eg$values, 0)
    eg$vectors %*% diag(sqrt(vals), nrow = length(vals))
  })

  ## ---- Simulate DGP at the requested perturbation order ------------------
  ## order = 1 (default): linear state-space simulation matching the KF.
  ## order = 2: pruned second-order simulation matching the TPF likelihood.
  ## For SBC with likelihood = "tpf", pass order = 2L so the DGP and
  ## likelihood are at the same approximation order.
  Y <- matrix(NA_real_, nrow = n_obs, ncol = T_obs)

  if (likelihood == "student_t") {
    ## The likelihood's own law, measurement error included.
    Y <- .sbc_student_t_panel(dr, TT, RR, ZZ, DD, d_obs, Sigma_e, T_obs,
                              list(...)$student_df, me_variance, lik_init)

  } else if (as.integer(order) >= 2L) {
    ## Order-2 DGP: solve second-order and simulate via simulate_model_order2()
    dr2 <- tryCatch(
      solve_perturbation_order2(model, compiled, ss$values, params,
                                 dr, Sigma_e = Sigma_e, verbose = FALSE),
      error = function(e) e
    )
    if (inherits(dr2, "error"))
      return(list(ok = FALSE, reason = paste0("order-2 perturbation solve error: ",
                                              conditionMessage(dr2))))
    if (is.null(dr2))
      return(list(ok = FALSE, reason = "order-2 perturbation solve failed"))

    ## simulate_model_order2 returns a (n_total - burn_in) x n_endo matrix
    ## of deviations from SS (levels stored in attr(., "levels")).
    sim_full <- tryCatch(
      simulate_model_order2(dr2, n_periods = T_obs, model = model,
                             burn_in = presample),
      error = function(e) e
    )
    if (inherits(sim_full, "error"))
      return(list(ok = FALSE, reason = paste0("order-2 simulation error: ",
                                              conditionMessage(sim_full))))
    if (is.null(sim_full))
      return(list(ok = FALSE, reason = "order-2 simulation failed"))

    ## Extract observed variables (deviations + SS = levels already in attr)
    sim_levels <- attr(sim_full, "levels")
    Y <- t(sim_levels[, endo[obs_idx], drop = FALSE])  # n_obs x T_obs

  } else {
    ## Order-1 DGP: linear state-space simulation (original SBC code)
    ## Start the latent state from its stationary law, N(0, P0), rather than
    ## from zero: after `presample` periods from s = 0 a persistent draw has
    ## not reached it (root 0.98: Var(y_1) is ~18% short after 50 periods),
    ## while the likelihood (lik_init = "stationary") assumes it has. The
    ## presample periods are still run; they leave the Gaussian law unchanged
    ## and let a skewed-shock (pskf) state settle from its Gaussian start.
    s <- .sbc_stationary_state_draw(TT, RR, Sigma_e)

    if (likelihood == "pskf") {
      ## PSKF DGP: draw CSN shocks consistent with the drawn alpha.
      ## DGP must match likelihood: if alpha != 0 the filter expects skewed
      ## shocks; Gaussian shocks would cause a DGP-likelihood mismatch and
      ## the SBC rank distribution would be degenerate.
      ##
      ## JOINT CSN draw: e ~ CSN(mu_e, S, Gamma_e, 0, I), S the CSN scale of
      ## Sigma_e, Gamma_e = diag(alpha_i / omega_i), seed cov = FULL S.  This
      ## is the SAME law the likelihood builds in .get_csn_shock_params (off-
      ## diagonals carried entirely by the seed Sigma_e), so the DGP and the
      ## likelihood are consistent for correlated + skewed shocks (no refusal).
      ##
      ## 0.9.4 (latent L2): the sampler itself now lives in ONE place,
      ## `.draw_csn_shocks()` (R/stochsimul-monolith.R), shared with
      ## simulate_model() -- the two used to carry byte-equivalent copies of the
      ## conditioning representation, and a change to one could silently
      ## desynchronise the SBC DGP from the simulator.  It draws the whole
      ## n_total x n_exo block in one vectorised over-draw (the old code ran a
      ## 64-draw rejection loop per period) and applies the same closed-form
      ## mean shift the filter uses, so the DGP data level is exactly where the
      ## filter places its steady state.
      ## Sigma_e is the TRUE shock covariance (0.9.4.78 convention).
      alpha_e <- .get_shock_skewness(model, exo, params)  # length n_exo (named)
      e_draws <- .draw_csn_shocks(n_total, Sigma_e, alpha_e)

      for (t in seq_len(n_total)) {
        e_t <- e_draws[t, ]

        if (t > presample) {
          y_t <- as.numeric(ZZ %*% s) + as.numeric(DD %*% e_t) + d_obs
          Y[, t - presample] <- y_t
        }
        s <- as.numeric(TT %*% s) + as.numeric(RR %*% e_t)
      }

    } else {
      for (t in seq_len(n_total)) {
        e_t <- as.numeric(L_e %*% rnorm(n_exo))
        if (t > presample) {
          ## y_t = Z s_{t-1} + D e_t + ybar
          y_t <- as.numeric(ZZ %*% s) + as.numeric(DD %*% e_t) + d_obs
          Y[, t - presample] <- y_t
        }
        ## s_t = T s_{t-1} + R e_t
        s <- as.numeric(TT %*% s) + as.numeric(RR %*% e_t)
      }
    }
  }

  ## ---- Step 3a: measurement error -----------------------------------------
  ## Every likelihood in the package treats `me_variance` as GENUINE i.i.d.
  ## observation noise (the multivariate Kalman filter more recently;
  ## the univariate KF, pruned, TPF, PSKF, OBC and MS filters before that), so
  ## the DGP must carry the same noise or the SBC tests model mismatch rather
  ## than calibration. Before this step the harness simulated noise-free data
  ## and scored it with a noisy likelihood: at me_variance = 1e-3 on the
  ## Ireland (2004) NK model the shock-sd ranks had mean-rank z = +6
  ## (posterior below the truth, the signature of variance attributed to
  ## measurement error that the data never contained).
  if (likelihood != "student_t") Y <- .sbc_add_me(Y, me_variance)
  ## Simulated n_obs x T above; every consumer below takes the package-wide
  ## T x n_obs (rows = periods), columns named so a short square sample
  ## (T == n_obs) is never ambiguous.
  Y <- t(Y)
  colnames(Y) <- obs_vars

  ## ---- Step 3b (optional): per-draw KF innovation whiteness fast-fail ----
  ## Y was simulated from exactly this (dr, params) state-space -- this is
  ## the correctly-specified case for kf_innovation_diagnostics(), and the
  ## unit-root guard above (is_unit_root) already establishes lik_init =
  ## "stationary" is valid, so no further routing check is needed here.
  ## Numerical failures are caught internally (never propagated as a
  ## replication failure): this is a diagnostic add-on, not a gate on SBC
  ## itself. A programming error is re-raised rather than silently shrinking
  ## $innovation_summary$n_replications_checked.
  innovation_diagnostics <- NULL
  if (isTRUE(innovation_check)) {
    innovation_diagnostics <- tryCatch(
      kf_innovation_diagnostics(Y, dr = dr, model = model, params = params,
                                obs_vars = obs_vars, lik_init = "stationary",
                                me_variance = me_variance),
      error = function(e) .dynhr_reraise_bug(e, NULL)
    )
  }

  ## ---- Step 4: posterior --------------------------------------------------
  ## Additional args (e.g. n_particles for TPF) are forwarded via ...
  log_post_fn <- make_log_posterior(model, Y, prior_spec, obs_vars,
                                     compiled, me_variance = me_variance,
                                     likelihood = likelihood,
                                     lik_init = lik_init,
                                     ...)

  theta0 <- theta_tilde[prior_spec$name]
  names(theta0) <- prior_spec$name
  d      <- length(theta0)  ## parameter dimension (used by DIME walker count)

  lp0 <- log_post_fn(theta0)
  if (!is.finite(lp0$logpost)) {
    ## Name the component that failed (no draw-specific numbers, so equal
    ## reasons group in the summary): a non-finite loglik at the DGP's own
    ## parameters is a likelihood failure -- set
    ## dynhr_set_options(debug_kf_errors = TRUE) to re-raise a caught filter
    ## error -- a non-finite logprior a prior-support failure.
    bad <- c(loglik   = !isTRUE(is.finite(lp0$loglik)),
             logprior = !isTRUE(is.finite(lp0$logprior)))
    return(list(ok = FALSE, reason = paste0(
      "log-posterior at theta_tilde is non-finite",
      if (any(bad)) paste0(" (non-finite ", paste(names(bad)[bad], collapse = " and "),
                           ")") else "")))
  }

  prior_sd <- prior_spec$std
  names(prior_sd) <- prior_spec$name
  prior_sd <- prior_sd[names(theta0)]
  Sigma_prop <- diag(prior_sd^2, nrow = length(theta0))
  rownames(Sigma_prop) <- colnames(Sigma_prop) <- names(theta0)

  transform <- if (isTRUE(transform_params))
    build_param_transform(prior_spec, names(theta0))
  else
    NULL

  if (!is.null(transform)) {
    ## Sigma_prop must be an ETA-SPACE covariance for the transformed sampler.
    Sigma_prop <- .cov_theta_to_eta(Sigma_prop, transform, theta0)
  }

  ## Explicit dispatch on sampler: adding "nuts" to match.arg without the
  ## branch here would be a silent no-op.
  if (sampler == "rwmh") {
    mcmc <- rwmh(log_post_fn, theta0, Sigma_prop,
                 n_draws = n_draws, n_burn = n_burn,
                 verbose = FALSE, transform = transform,
                 adapt_cov = isTRUE(adapt_cov))

    draws <- mcmc$chain  ## post-burn-in rows
    ranks <- .sbc_ranks(theta_tilde[names(theta0)], draws, thin = thin)
    L_effective <- floor(nrow(draws) / thin)

  } else if (sampler == "nuts") {
    ## Use prior-scale diagonal mass (1/var) as a reasonable starting point.
    ## Windowed warmup will overwrite this during adaptation.
    mass_diag_init <- 1 / pmax(diag(Sigma_prop), 1e-12)

    ## For NUTS + Whittle: build the analytic Whittle gradient inside the
    ## replication so parallel daemons need no API-surface changes.  The
    ## grad_fn captures (model, Y, prior_spec, obs_vars, compiled) which are
    ## all present in this replication's scope.  No change to dynhr_sbc() signature needed.
    ## NOTE: any future multi-obs Whittle battery cell must use obs_vars with
    ## >= 2 entries AND correlated shocks to exercise the complex Hermitian path.
    nuts_grad_fn <- if (identical(likelihood, "whittle")) {
      do.call(make_posterior_grad, c(
        list(model       = model,
             data        = Y,
             prior_spec  = prior_spec,
             obs_vars    = obs_vars,
             compiled    = compiled,
             me_variance = me_variance,
             likelihood  = "whittle",
             freq_band   = list(...)$freq_band %||% c(0, pi)),
        .grad_args_of(log_post_fn)))
    } else NULL

    mcmc <- dynhr_nuts(
      log_post_fn, theta0,
      n_draws  = n_draws,
      n_warmup = n_burn,
      adapt_mass = TRUE,
      mass_diag  = mass_diag_init,
      transform  = transform,
      grad_fn    = nuts_grad_fn,
      verbose    = FALSE
    )

    draws <- mcmc$chain  ## post-warmup rows
    ranks <- .sbc_ranks(theta_tilde[names(theta0)], draws, thin = thin)
    L_effective <- floor(nrow(draws) / thin)

  } else if (sampler == "smc") {
    ## NOTE: for SMC, n_draws is repurposed as n_particles. n_burn is ignored
    ## (SMC has no burn-in phase; it tempers from the prior). thin is used only
    ## to compute L_target = floor(n_draws / thin).
    ## L_target approximate i.i.d. draws are obtained via systematic
    ## resampling of the weighted particle cloud.
    L_target <- max(1L, floor(n_draws / thin))

    mcmc <- dynhr_smc(
      log_post_fn,
      prior_sampler = prior_sampler,
      n_particles   = as.integer(n_draws),
      verbose       = FALSE
    )

    adapter_result <- sbc_draws_from_smc(mcmc, L_target)
    if (!isTRUE(adapter_result$ok))
      return(list(ok = FALSE, reason = adapter_result$reason))

    draws       <- adapter_result$draws
    ranks       <- .sbc_ranks(theta_tilde[names(theta0)], draws, thin = 1L)
    L_effective <- nrow(draws)

  } else if (sampler == "dime") {
    ## For DIME, n_draws is used as n_iter (total post-burn iterations per
    ## walker) and n_burn is passed directly. The number of walkers defaults
    ## to max(5*d, 20). L_target approximate i.i.d. draws are obtained by
    ## per-walker thinning + concatenation.
    L_target <- max(1L, floor((n_draws - n_burn) / thin))

    mcmc <- run_dime(
      log_post_fn,
      prior_spec    = prior_spec,
      prior_sampler = prior_sampler,
      n_chain       = max(5L * d, 20L),
      n_iter        = as.integer(n_draws),
      n_burn        = as.integer(n_burn),
      verbose       = FALSE
    )

    draws       <- sbc_draws_from_dime(mcmc, L_target)
    ranks       <- .sbc_ranks(theta_tilde[names(theta0)], draws, thin = 1L)
    L_effective <- nrow(draws)

  } else if (sampler %in% c("hmc", "mala", "chees")) {
    ## Gradient-based samplers (HMC / MALA / ChEES-HMC). Build the analytic
    ## gradient for the likelihoods that expose one (gaussian / whittle /
    ## cumulant -- see .ctx_allows_analytic_gradient); the dispatch guard in
    ## dynhr_sbc() rejects tpf / pskf / student_t for these samplers, so a usable
    ## grad_fn is always available on the reachable paths. n_draws / n_burn map
    ## to post-warmup draws / warmup, as for nuts.
    grad_fn <- if (likelihood %in% c("gaussian", "whittle", "cumulant")) {
      do.call(make_posterior_grad, c(
        list(model      = model, data = Y, prior_spec = prior_spec,
             obs_vars   = obs_vars, compiled = compiled,
             me_variance = me_variance,
             likelihood = likelihood,
             freq_band  = list(...)$freq_band %||% c(0, pi),
             ## the init of log_post_fn above: without it the sampler moved on
             ## the gradient of the "auto" likelihood under lik_init =
             ## "diffuse"/"kappa"
             lik_init   = lik_init),
        ## the settings log_post_fn itself was built with
        .grad_args_of(log_post_fn)))
    } else NULL

    mcmc <- if (sampler == "hmc") {
      dynhr_hmc(log_post_fn, theta0, n_draws = n_draws, n_warmup = n_burn,
                grad_fn = grad_fn, transform = transform, verbose = FALSE)
    } else if (sampler == "mala") {
      dynhr_mala(log_post_fn, theta0, n_draws = n_draws, n_warmup = n_burn,
                 grad_fn = grad_fn, transform = transform, verbose = FALSE)
    } else {
      dynhr_chees(log_post_fn, theta0, n_draws = n_draws, n_warmup = n_burn,
                  mass_diag = 1 / pmax(diag(Sigma_prop), 1e-12),
                  grad_fn = grad_fn, transform = transform, verbose = FALSE)
    }

    draws       <- mcmc$chain  ## post-warmup rows
    ranks       <- .sbc_ranks(theta_tilde[names(theta0)], draws, thin = thin)
    L_effective <- floor(nrow(draws) / thin)

  } else {
    stop(".sbc_one_replication: unknown sampler '", sampler, "'")
  }

  list(ok = TRUE, ranks = ranks, L_effective = L_effective,
       innovation_diagnostics = innovation_diagnostics)
}


## Data from the law that likelihood = "student_t" evaluates.  The filter
## (R/kalman-filter-student.R) runs the Gaussian recursion (same gain, same
## F_t) and scores each innovation v_t = y_t - d - Z s_t by a multivariate t_nu
## with scale (nu - 2)/nu F_t.  y -> v is a triangular map with unit Jacobian,
## so the product of those densities is the joint density of
##   y_t = d + Z s_t + v_t,   s_{t+1} = T s_t + K_t v_t,
## v_t independent over t, one chi-square mixing variable per period shared by
## all observables, E[v_t v_t'] = F_t.  Measurement error is part of F_t and
## K_t and is not drawn separately.  It is NOT the model with t-distributed
## shocks.  Returns n_obs x T_obs.
## @noRd
.sbc_student_t_panel <- function(dr, TT, RR, ZZ, DD, d_obs, Sigma_e, T_obs,
                                 nu, me_variance, lik_init) {
  QQ <- tcrossprod(RR %*% Sigma_e, RR)
  ## P0 as kalman_filter_student_t()
  P <- switch(lik_init,
    auto = .kf_stationary_P0(TT, QQ, dr) %||% .build_P0(TT, QQ),
    stationary = solve_lyapunov(TT, QQ),
    kappa = .build_P0(TT, QQ),
    .dynhr_abort("dynhr_sbc: lik_init = \"", lik_init, "\" is not supported ",
                 "by likelihood = \"student_t\".",
                 class = "dynhr_error_bad_argument"))
  n_obs <- nrow(ZZ)
  me <- rep_len(me_variance, n_obs)
  s <- numeric(nrow(TT))
  Y <- matrix(0, n_obs, T_obs)
  for (t in seq_len(T_obs)) {
    ## F_t does not depend on the innovation passed in
    F_t <- .kf_step_core(s, P, numeric(n_obs), TT, ZZ, RR, DD, Sigma_e,
                         me_vec = me)$F
    v <- drop(crossprod(chol(F_t), stats::rnorm(n_obs))) *
      sqrt((nu - 2) / stats::rchisq(1L, nu))
    Y[, t] <- d_obs + drop(ZZ %*% s) + v
    st <- .kf_step_core(s, P, v, TT, ZZ, RR, DD, Sigma_e, me_vec = me)
    s <- st$s
    P <- st$P
  }
  Y
}


## The `...` / ctx arguments of dynhr_sbc(), checked before any replication
## runs.  They reach make_log_posterior() (and, for freq_band, the gradient);
## the data generator does not apply the excluded ones.
## @noRd
.sbc_extra_args <- function(extra, likelihood) {
  if (!length(extra)) return(extra)
  nm <- names(extra) %||% rep("", length(extra))
  set_by_sbc <- c("model", "data", "prior_spec", "obs_vars", "compiled",
                  "me_variance", "likelihood", "lik_init", "ctx", "...")
  not_simulated <- c("me_extra", "shock_scale", "system_priors")
  allowed <- setdiff(c(names(formals(make_log_posterior)),
                       unlist(.mlp_dots_by_likelihood(), use.names = FALSE),
                       .tpf_preflight_keys),
                     c(set_by_sbc, not_simulated))
  bad <- nm[!nm %in% allowed]
  if (length(bad))
    .dynhr_abort("dynhr_sbc: argument", if (length(bad) > 1L) "s", " ",
                 paste0("`", ifelse(nzchar(bad), bad, "<unnamed>"), "`",
                        collapse = ", "),
                 " in `...` / `ctx` ",
                 if (any(bad %in% not_simulated))
                   "cannot be used: the data generator does not apply it."
                 else paste0("is not known to make_log_posterior() for ",
                             "likelihood = \"", likelihood, "\"."),
                 class = "dynhr_error_unknown_argument")
  extra
}


#' Simulation-Based Calibration for the dynhr estimation pipeline
#'
#' Runs Simulation-Based Calibration (SBC; Talts, Betancourt, Simpson,
#' Vehtari & Gelman, 2018) on the full prior -> simulate -> estimate
#' pipeline for \code{model}: for each of \code{n_replications} independent
#' replications, a parameter vector \eqn{\tilde\theta} is drawn from the
#' prior, data \eqn{Y} is simulated from the model's linearised state space at
#' \eqn{\tilde\theta}, and \code{rwmh()} is run on the resulting posterior.
#' The rank of \eqn{\tilde\theta_j} among the (thinned) posterior draws of
#' \eqn{\theta_j} is recorded for each parameter \eqn{j}; under correct
#' calibration these ranks are uniformly distributed.
#'
#' \strong{Conditioning on the prior solving region.} Replications whose
#' \eqn{\tilde\theta} draw fails to produce a converged steady state or a
#' Blanchard-Kahn-satisfying perturbation solution are skipped (counted in
#' \code{n_failed}). The resulting calibration check is therefore
#' conditional on the region of the prior where the model solves -- this is
#' the practical scope of SBC for nonlinear DSGE models, and is reported
#' explicitly via \code{n_failed} / \code{n_replications}.
#'
#' \strong{Failure reporting.} Every failed replication's reason is kept in
#' \code{$failures} (including the error message when the failure was an R
#' error: a solver error, or -- on the parallel path -- any error raised
#' inside the replication, e.g. by the sampler or the gradient). When some
#' replications fail, \code{dynhr_sbc()} warns (class
#' \code{dynhr_warning_sbc_failures}) with the distinct reasons and their
#' counts; when ALL replications fail it stops (class
#' \code{dynhr_error_sbc_all_failed}), since there are no ranks to test. On
#' the serial path (\code{n_cores = NULL}) an R error raised by the sampler
#' or likelihood step is not caught: it stops \code{dynhr_sbc()} directly.
#'
#' \strong{Unit-root models.} If the model's state-transition matrix has an
#' eigenvalue with modulus \code{>= 1 - 1e-6} (i.e.
#' \code{make_log_posterior(..., lik_init = "auto")} would resolve to the
#' exact diffuse Kalman filter), \code{dynhr_sbc()} stops with an error: the
#' diffuse prior used by the filter for unit-root models does not correspond
#' to any proper data-generating distribution for \eqn{s_0}, so there is no
#' well-defined simulation procedure to validate against. SBC is therefore
#' restricted to stationary models.
#'
#' \strong{Pre-sample burn-in.} Because the Kalman filter initialises
#' \eqn{P_0} from the model's stationary distribution
#' (\code{lik_init = "stationary"}), the simulator draws \code{presample}
#' extra periods (default 50) before \eqn{t = 1} so that \eqn{s_0} (the
#' state entering period 1) is itself approximately a draw from the
#' stationary distribution, matching the filter's assumption. Starting from
#' \eqn{s_0 = 0} with no burn-in would create a simulator/filter mismatch
#' that SBC would (correctly) flag as miscalibration.
#'
#' \strong{Serial execution.} Replications are run serially via the internal
#' helper \code{.sbc_one_replication()}. That helper is self-contained given
#' \code{model}/\code{compiled}/\code{prior_spec}, so dispatching
#' replications over \code{mirai} workers is a future one-line change (no
#' refactor of the per-replication logic required).
#'
#' @param model            A parsed \code{dynhr_mod} (from
#'   \code{\link{parse_mod}}) carrying an \code{estimated_params} block.
#' @param obs_vars         Character vector of observed variable names.
#' @param T_obs            Number of simulated observation periods per
#'   replication (default 100).
#' @param n_replications   Number of SBC replications (default 50).
#' @param n_draws          Total RWMH draws per replication, including
#'   burn-in (default 3000).
#' @param n_burn           RWMH burn-in draws to discard (default 1500).
#' @param thin             Thinning interval applied to the retained draws
#'   before computing ranks (default 10).
#' @param sampler          Sampler to use. Gradient-free (work with any
#'   likelihood): \code{"rwmh"} (default), \code{"smc"}, \code{"dime"}.
#'   Gradient-based (require an analytic gradient, available only for the
#'   \code{"gaussian"}, \code{"whittle"} and \code{"cumulant"} likelihoods):
#'   \code{"nuts"}, \code{"hmc"}, \code{"mala"}, \code{"chees"}.
#'   The gradient-based samplers use windowed mass-matrix adaptation with
#'   \code{n_burn} warmup iterations. For \code{"smc"}, \code{n_draws} is
#'   repurposed as \code{n_particles} and \code{n_burn} / \code{thin} are used
#'   only to derive \code{L_target = floor(n_draws / thin)}; the ESS floor
#'   \code{>= 0.3 * n_particles} is enforced. For \code{"dime"}, \code{n_draws}
#'   is used as \code{n_iter} (post-burn iterations per walker). A gradient-based
#'   sampler with \code{"tpf"} (stochastic) or \code{"student_t"} (no gradient
#'   path) is unsupported and raises an error; with \code{"pskf"} it uses the
#'   frozen-selection finite-difference gradient.
#' @param me_variance      Measurement-error variance, forwarded to
#'   \code{make_log_posterior} (default 0).
#' @param lik_init         Kalman filter \code{P0} initialisation, forwarded
#'   to \code{make_log_posterior} (default \code{"auto"}).
#' @param transform_params Logical (default \code{FALSE}): if \code{TRUE},
#'   run RWMH in unconstrained eta-space via
#'   \code{build_param_transform}.
#' @param adapt_cov        Logical (default \code{FALSE}): if \code{TRUE},
#'   use Haario et al. (2001) adaptive proposal covariance in \code{rwmh()}.
#' @param seed             Base RNG seed (default 1L). Replication \code{i}
#'   uses the \code{i}-th of a family of statistically independent seeds
#'   derived from \code{seed} (the same on the serial and the parallel path,
#'   and the same for every \code{n_replications >= i}). Earlier builds
#'   used \code{seed + i}, whose consecutive seeds made the first prior draw
#'   -- the true parameter -- dependent across neighbouring replications.
#' @param n_cores          Number of parallel workers when running replications
#'   in parallel (\code{NULL} = auto-detect).  Currently reserved for a future
#'   mirai-based parallel path; replications are run serially in this version.
#' @param likelihood       Likelihood type forwarded to
#'   \code{make_log_posterior}: \code{"gaussian"} (default), \code{"cumulant"},
#'   \code{"whittle"}, \code{"tpf"}, \code{"pskf"}, or \code{"student_t"}
#'   (\code{"student_t"} also needs \code{student_df} supplied via \code{...}).
#'   For \code{"student_t"} the data are drawn from the law that likelihood
#'   evaluates: independent multivariate-t one-step innovations of the Gaussian
#'   Kalman recursion (one mixing variable per period), not t-distributed
#'   structural shocks; it requires \code{order = 1}.
#' @param order            Perturbation order used when simulating the data
#'   generating process (default \code{1L}).  Pass \code{2L} when
#'   \code{likelihood = "tpf"} so the DGP and likelihood are at the same
#'   approximation order.
#' @param ctx              Optional \code{dynhr_estimation_context} object
#'   (from \code{\link{estimation_context}}).  When supplied it overrides the
#'   individual \code{likelihood}, \code{me_variance}, and \code{lik_init}
#'   arguments and merges any \code{tpf_options} with \code{...}.
#' @param innovation_check Logical (default \code{FALSE}): if \code{TRUE},
#'   run \code{\link{kf_innovation_diagnostics}} on each replication's
#'   simulated data \eqn{Y} at the DRAWN \eqn{\tilde\theta} (the replication's
#'   own DGP parameters -- the correctly-specified case, since \eqn{Y} was
#'   simulated from exactly this \code{dr}/\code{params}) as a cheap per-draw
#'   fast-fail sanity oracle: a whiteness failure here would mean the
#'   simulator and the thin diagnostic filter disagree about the model's own
#'   state-space form, which is a bug independent of anything SBC itself is
#'   testing. Only applies on the serial path (\code{n_cores = NULL}); ignored
#'   with a message when \code{n_cores} is set, since \code{run_sbc_mirai}
#'   is unaffected by this argument. Purely additive: when \code{FALSE}
#'   (default), \code{.sbc_one_replication()} takes an identical code path to
#'   before this argument existed, so \code{ranks}/\code{uniformity}/\code{plot}
#'   are bit-identical. When \code{TRUE}, adds
#'   \code{$innovation_diagnostics} (list of per-replication results, one per
#'   successful replication) and \code{$innovation_summary} (a data.frame with
#'   \code{n_flagged_replications} / \code{n_replications_checked}) to the
#'   returned \code{dynhr_sbc} object.
#' @param verbose          Print progress messages (default \code{TRUE}).
#' @param ...              Additional arguments forwarded to
#'   \code{make_log_posterior} and the sampler
#'   (e.g. \code{n_particles} for \code{likelihood = "tpf"}).
#' @return An object of class \code{"dynhr_sbc"}: a list with elements
#'   \describe{
#'     \item{ranks}{\code{n_ok x d} integer matrix of SBC ranks (one row per
#'       successful replication).}
#'     \item{n_failed}{Number of failed (skipped) replications -- e.g. the
#'       model did not solve at the prior draw, or the log-posterior was
#'       non-finite there.}
#'     \item{failures}{data.frame with one row per failed replication:
#'       \code{rep} (replication index) and \code{reason} (character, with
#'       the error message when the failure was an R error). Zero rows when
#'       every replication succeeded.}
#'     \item{n_replications}{The requested number of replications.}
#'     \item{L_effective}{Number of thinned posterior draws per
#'       replication.}
#'     \item{uniformity}{Result of \code{sbc_uniformity_test(ranks)}.}
#'     \item{settings}{List of the call's settings, for provenance.}
#'     \item{plot}{A ggplot rank-histogram (see
#'       \code{sbc_uniformity_test}), or \code{NULL} if \pkg{ggplot2}
#'       is unavailable or there are no successful replications.}
#'     \item{innovation_diagnostics}{Only present when
#'       \code{innovation_check = TRUE}: list of per-replication
#'       \code{kf_innovation_diagnostics} objects (successful replications
#'       only, in replication order).}
#'     \item{innovation_summary}{Only present when
#'       \code{innovation_check = TRUE}: single-row data.frame with
#'       \code{n_flagged_replications} (replications with at least one
#'       \code{|z| > 4}) and \code{n_replications_checked}.}
#'   }
#' @references
#' Talts, S., Betancourt, M., Simpson, D., Vehtari, A., & Gelman, A. (2018).
#'   Validating Bayesian Inference Algorithms with Simulation-Based
#'   Calibration. \emph{arXiv preprint arXiv:1804.06788}.
#'
#' Geweke, J. (2004). Getting It Right: Joint Distribution Tests of Posterior
#'   Simulators. \emph{Journal of the American Statistical Association},
#'   99(467), 799-804. (An alternative joint-distribution calibration check.)
#' @export
dynhr_sbc <- function(model, obs_vars, T_obs = 100L, n_replications = 50L,
                      n_draws = 3000L, n_burn = 1500L, thin = 10L,
                      sampler = c("rwmh", "nuts", "smc", "dime",
                                  "hmc", "mala", "chees"),
                      me_variance = 0,
                      lik_init = "auto", transform_params = FALSE,
                      adapt_cov = FALSE, seed = 1L, verbose = TRUE,
                      n_cores = NULL,
                      likelihood = c("gaussian", "cumulant", "whittle", "tpf",
                                     "pskf", "student_t"),
                      order = 1L,
                      ctx = NULL,
                      innovation_check = FALSE,
                      ...) {
  .sbc_t0 <- proc.time()[["elapsed"]]
  ## Own the message epoch for this run: repeat-suppressed warnings
  ## (`.dynhr_warn(once = TRUE)`) are keyed within it and re-arm for the
  ## next run, and the close reports what it suppressed. A nested call
  ## inherits this epoch rather than opening a second one.
  .dynhr_run_epoch <- .dynhr_epoch("dynhr_sbc")
  on.exit(.dynhr_close_epoch(.dynhr_run_epoch), add = TRUE)
  ## Unpack ctx when provided -- overrides individual args. Its likelihood
  ## options are merged under `...` (explicit arguments win).
  extra <- list(...)
  if (!is.null(ctx) && inherits(ctx, "dynhr_estimation_context")) {
    me_variance <- ctx$me_variance
    lik_init    <- ctx$lik_init
    likelihood  <- ctx$likelihood
    ignored <- c("me_extra", "shock_scale", "system_priors", "ms_spec",
                 "ms_struct_spec")
    ignored <- ignored[!vapply(ignored, function(f) is.null(ctx[[f]]), logical(1))]
    if (length(ignored))
      .dynhr_abort("dynhr_sbc: `ctx` carries ",
                   paste0("`", ignored, "`", collapse = ", "),
                   ", which the data generator does not apply.",
                   class = "dynhr_error_inapplicable_argument")
    ## settings away from their defaults
    from_ctx <- list(
      student_df    = ctx$student_df,
      freq_band     = if (!isTRUE(all.equal(ctx$freq_band, c(0, pi)))) ctx$freq_band,
      pruned_order  = if (isTRUE(ctx$pruned_order != 2L)) ctx$pruned_order,
      filter_method = if (!identical(ctx$filter_method, "auto")) ctx$filter_method,
      singular_obs  = if (!identical(ctx$singular_obs, "reject")) ctx$singular_obs)
    from_ctx <- from_ctx[!vapply(from_ctx, is.null, logical(1))]
    extra <- modifyList(modifyList(from_ctx, as.list(ctx$tpf_options)), extra)
  }
  likelihood <- match.arg(likelihood)

  sampler <- match.arg(sampler)

  ## Guard unsupported sampler x likelihood combinations. tpf is stochastic and
  ## non-differentiable (finite differences carry O(sigma_noise / h) error, so
  ## trajectories diverge) and student_t has no gradient path. pskf is allowed:
  ## its finite-difference gradient (.hmc_gradient) is taken on the pruning
  ## selection made at the current point, so selection switches no longer
  ## produce spurious jump / h derivatives (NUTS x pskf SBC-calibrated).
  if (sampler %in% c("nuts", "hmc", "mala", "chees") &&
      likelihood %in% c("tpf", "student_t"))
    stop("dynhr_sbc: sampler = '", sampler, "' is unsupported with likelihood = '",
         likelihood, "'. Gradient-based samplers (nuts/hmc/mala/chees) require an ",
         "analytic gradient; '", likelihood, "' exposes none (noisy/fragile finite ",
         "differences). Use a gradient-free sampler (rwmh, smc, or dime).")

  extra <- .sbc_extra_args(extra, likelihood)
  if (likelihood == "student_t") {
    .student_t_validate(extra$student_df, model, caller = "dynhr_sbc")
    if (as.integer(order) != 1L)
      .dynhr_abort("dynhr_sbc: likelihood = \"student_t\" is a linear filter; ",
                   "it requires order = 1.", class = "dynhr_error_bad_argument")
  }

  if (is.null(model$estimated_params) || nrow(model$estimated_params) == 0)
    stop("dynhr_sbc: 'model' has no estimated_params block. ",
         "SBC requires a prior over the parameters being validated -- ",
         "add an estimated_params block to the .mod file.")

  prior_spec    <- extract_prior_spec(model, verbose = FALSE)
  prior_sampler <- .smc_make_prior_sampler(prior_spec)
  par_names     <- prior_spec$name
  d             <- length(par_names)

  presample <- 50L

  n_replications <- as.integer(n_replications)

  if (verbose)
    .dynhr_cat(sprintf("Running SBC: %d replications, T_obs = %d, %d parameter(s)\n",
                n_replications, T_obs, d))

  ## -- parallel path -------------------------------------------------------
  if (!is.null(n_cores)) {
    if (isTRUE(innovation_check) && verbose)
      .dynhr_cat("Note: innovation_check is only supported on the serial path ",
          "(n_cores = NULL); ignored for this parallel run.\n", sep = "")
    raw_list <- run_sbc_mirai(
      model            = model,
      prior_spec       = prior_spec,
      prior_sampler    = prior_sampler,
      obs_vars         = obs_vars,
      T_obs            = T_obs,
      presample        = presample,
      n_replications   = n_replications,
      n_draws          = n_draws,
      n_burn           = n_burn,
      thin             = thin,
      sampler          = sampler,
      me_variance      = me_variance,
      lik_init         = lik_init,
      transform_params = transform_params,
      adapt_cov        = adapt_cov,
      seed_base        = seed,
      n_cores          = as.integer(n_cores),
      verbose          = verbose,
      likelihood       = likelihood,
      order            = order,
      extra            = extra
    )
    ranks_list  <- vector("list", n_replications)
    n_failed    <- 0L
    L_effective <- NULL
    fail_rep    <- integer(0)
    fail_reason <- character(0)
    for (i in seq_len(n_replications)) {
      ## A replication that raised an R error on its daemon arrives as a
      ## mirai error VALUE (class "miraiError", not a list and not an R
      ## "error" condition); normalise it so its message is kept as the
      ## reason instead of reading as an anonymous $ok = NULL failure.
      res <- .sbc_normalise_result(raw_list[[i]])
      if (isTRUE(res$ok)) {
        ranks_list[[i]] <- res$ranks
        if (is.null(L_effective)) L_effective <- res$L_effective
        if (verbose) .dynhr_cat(sprintf("  [%d/%d] ok\n", i, n_replications))
      } else {
        n_failed <- n_failed + 1L
        fail_rep    <- c(fail_rep, i)
        fail_reason <- c(fail_reason, res$reason)
        if (verbose)
          .dynhr_cat(sprintf("  [%d/%d] failed: %s\n", i, n_replications, res$reason))
      }
    }
    ## jump to assembly below
  } else {
    ## -- serial path (n_cores = NULL) ----------------------------------------
    compiled <- compile_model(model, verbose = FALSE)

    ranks_list  <- vector("list", n_replications)
    n_failed    <- 0L
    L_effective <- NULL
    fail_rep    <- integer(0)
    fail_reason <- character(0)
    innov_list  <- if (isTRUE(innovation_check)) vector("list", n_replications) else NULL

    ## .sbc_one_replication() re-seeds (replication i's child seed) in this
    ## process; restore the caller's RNG stream when dynhr_sbc() exits.
    .local_seed(seed)
    rep_seeds <- .child_seeds(seed, n_replications, "sbc_replications")
    for (i in seq_len(n_replications)) {
      rep_seed <- rep_seeds[i]
      res <- do.call(.sbc_one_replication, c(
        list(
          i = i, model = model, compiled = compiled, prior_spec = prior_spec,
          prior_sampler = prior_sampler, obs_vars = obs_vars, T_obs = T_obs,
          presample = presample, n_draws = n_draws, n_burn = n_burn, thin = thin,
          sampler = sampler, me_variance = me_variance, lik_init = lik_init,
          transform_params = transform_params, adapt_cov = adapt_cov,
          likelihood = likelihood, order = order,
          seed = rep_seed, verbose = verbose,
          innovation_check = isTRUE(innovation_check)
        ),
        extra
      ))
      res <- .sbc_normalise_result(res)

      if (isTRUE(res$ok)) {
        ranks_list[[i]] <- res$ranks
        if (is.null(L_effective)) L_effective <- res$L_effective
        if (isTRUE(innovation_check)) innov_list[[i]] <- res$innovation_diagnostics
        if (verbose)
          .dynhr_cat(sprintf("  [%d/%d] ok\n", i, n_replications))
      } else {
        n_failed <- n_failed + 1L
        fail_rep    <- c(fail_rep, i)
        fail_reason <- c(fail_reason, res$reason)
        if (verbose)
          .dynhr_cat(sprintf("  [%d/%d] failed: %s\n", i, n_replications, res$reason))
      }
    }
  }

  ## Failed replications are EXCLUDED from the ranks, so the calibration check
  ## is conditional on the rest. Keep every reason, warn with a per-reason
  ## count, and abort when nothing survived: 200/200 failed replications used
  ## to return a result with an empty uniformity table and no message
  ## (0.9.3.84's NUTS x Whittle gradient crash went unnoticed that way).
  failures <- data.frame(rep = as.integer(fail_rep),
                         reason = as.character(fail_reason),
                         stringsAsFactors = FALSE)
  if (nzchar(Sys.getenv("DYNHR_SBC_RUN_ARTIFACT")) &&
      NROW(failures) >= n_replications)
    .sbc_append_run_artifact(.sbc_run_row(
      sampler, likelihood, seed, n_replications, 0L, failures,
      "all_failed", NA_real_, proc.time()[["elapsed"]] - .sbc_t0, T_obs, order))
  .sbc_report_failures(failures, n_replications)

  ok <- !vapply(ranks_list, is.null, logical(1))
  ranks <- if (any(ok)) {
    do.call(rbind, ranks_list[ok])
  } else {
    matrix(integer(0), nrow = 0, ncol = d, dimnames = list(NULL, par_names))
  }
  rownames(ranks) <- NULL

  ## L_effective was already captured above from the first successful
  ## replication's res$L_effective (the harness's own known rank support) --
  ## pass it through explicitly rather than letting sbc_uniformity_test fall
  ## back to inferring it from the observed ranks (#7 one-liner, adversarial
  ## review).
  uniformity <- if (nrow(ranks) > 0) {
    sbc_uniformity_test(ranks, L = L_effective)
  } else {
    NULL
  }

  plot_obj <- if (nrow(ranks) > 0) .sbc_rank_hist_plot(ranks) else NULL

  settings <- list(
    obs_vars = obs_vars, T_obs = T_obs, n_replications = n_replications,
    n_draws = n_draws, n_burn = n_burn, thin = thin, sampler = sampler,
    me_variance = me_variance, lik_init = lik_init,
    transform_params = transform_params, adapt_cov = adapt_cov,
    seed = seed, presample = presample, innovation_check = isTRUE(innovation_check)
  )

  out <- list(
    ranks          = ranks,
    n_failed       = n_failed,
    failures       = failures,
    n_replications = n_replications,
    L_effective    = L_effective %||% NA_integer_,
    uniformity     = uniformity,
    settings       = settings,
    plot           = plot_obj
  )

  ## Additive only: these two fields exist ONLY when innovation_check = TRUE,
  ## so a default (FALSE) call's result list has the exact same names/values
  ## as before this argument was added.
  if (isTRUE(innovation_check) && exists("innov_list", inherits = FALSE)) {
    innov_ok  <- Filter(Negate(is.null), innov_list)
    n_flagged <- sum(vapply(innov_ok, function(d) isTRUE(d$joint$n_flagged > 0),
                            logical(1)))
    out$innovation_diagnostics <- innov_ok
    out$innovation_summary <- data.frame(
      n_flagged_replications  = n_flagged,
      n_replications_checked  = length(innov_ok),
      stringsAsFactors = FALSE
    )
  }

  if (nzchar(Sys.getenv("DYNHR_SBC_RUN_ARTIFACT")))
    .sbc_append_run_artifact(.sbc_run_row(
      sampler, likelihood, seed, n_replications, nrow(ranks), failures,
      if (is.null(uniformity)) "insufficient" else uniformity$verdict,
      if (is.null(uniformity)) NA_real_ else
        suppressWarnings(min(uniformity$table$p_value, uniformity$table$p_mean_rank,
                             uniformity$table$p_tail_asym, na.rm = TRUE)),
      proc.time()[["elapsed"]] - .sbc_t0, T_obs, order))

  structure(out, class = "dynhr_sbc")
}


## ---- Run-specific battery artifact --------------------------
## The tracked inst/extdata/sbc_matrix.rds is a STATIC catalog. When
## DYNHR_SBC_RUN_ARTIFACT names a file, every dynhr_sbc() call appends one row
## here (sampler x likelihood cell, seed, attempted/valid reps, exclusion
## reasons, verdict, p_min, elapsed, commit, package version). A write failure
## is an ERROR (never a message): a green job must mean the record exists.
#' @noRd
.sbc_run_commit <- function() {
  e <- Sys.getenv("GITHUB_SHA")
  if (nzchar(e)) return(e)
  f <- system.file("GIT_COMMIT", package = "dynhr")
  if (nzchar(f) && file.exists(f)) return(trimws(readLines(f, n = 1L, warn = FALSE)))
  NA_character_
}

#' @noRd
.sbc_run_row <- function(sampler, likelihood, seed, attempted, valid, failures,
                         verdict, p_min, elapsed, T_obs = NA_integer_,
                         order = 1L) {
  reasons <- if (NROW(failures) == 0L) "" else
    paste(trimws(.sbc_failure_summary(failures)), collapse = " | ")
  data.frame(
    sampler = sampler, likelihood = likelihood, order = as.integer(order),
    T_obs = as.integer(T_obs), seed = as.integer(seed),
    attempted = as.integer(attempted), valid = as.integer(valid),
    n_excluded = as.integer(NROW(failures)), exclusion_reasons = reasons,
    partial_failure = NROW(failures) > 0L,
    verdict = as.character(verdict), p_min = as.numeric(p_min),
    elapsed_sec = as.numeric(elapsed),
    commit = .sbc_run_commit(),
    package_version = as.character(utils::packageVersion("dynhr")),
    stringsAsFactors = FALSE)
}

#' @noRd
.sbc_append_run_artifact <- function(row, path = Sys.getenv("DYNHR_SBC_RUN_ARTIFACT")) {
  if (!nzchar(path))
    stop(".sbc_append_run_artifact: no path (DYNHR_SBC_RUN_ARTIFACT unset).",
         call. = FALSE)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  old <- if (file.exists(path)) readRDS(path) else NULL
  new <- if (is.null(old)) row else rbind(old, row)
  saveRDS(new, path)
  if (!file.exists(path))
    stop(".sbc_append_run_artifact: could not write ", path, call. = FALSE)
  invisible(path)
}


## ===========================================================================
## LAYER 4: SBC coverage matrix
## ===========================================================================

#' Build the SBC sampler x likelihood coverage matrix and write it to disk
#'
#' Constructs a \code{data.frame} summarising the certification status of
#' every (sampler, likelihood) cell and writes it to
#' \code{inst/extdata/sbc_matrix.rds} so that the companion vignette
#' \code{vignettes/sbc-matrix.Rmd} can render a published table.
#'
#' \strong{Status vocabulary:}
#' \describe{
#'   \item{\code{"certified"}}{Passed the battery uniformity gate
#'     (all per-parameter Bonferroni-corrected p-values \eqn{> 0.05}) for
#'     at least one model.}
#'   \item{\code{"to-certify"}}{Sampler is implemented and the dispatch
#'     wired up, but the battery cell has not yet run.}
#'   \item{\code{"characterized"}}{Runs, but the likelihood is approximate
#'     (e.g. Whittle at small T); p-values stored as provenance but not
#'     gated.}
#'   \item{\code{"incompatible"}}{Mathematically impossible: a gradient-based
#'     sampler on a STOCHASTIC, non-differentiable likelihood (tpf) -- no usable
#'     gradient exists.}
#'   \item{\code{"needs-gradient"}}{A gradient-based sampler on a deterministic
#'     likelihood that is differentiable in principle but has no analytic-gradient
#'     path implemented yet (pskf, student_t) -- possible, not yet done.}
#'   \item{\code{"pending"}}{Likelihood not yet implemented in dynhr.}
#' }
#'
#' @param sbc_results Named list of \code{dynhr_sbc} results, keyed by
#'   \code{"<sampler>_<likelihood>"} (e.g. \code{"rwmh_gaussian"}).
#'   Pass \code{NULL} to build the static status table only (no provenance
#'   from actual battery runs).
#' @param out_path   Path to write the RDS.  Defaults to
#'   \code{inst/extdata/sbc_matrix.rds} relative to the working directory.
#'   Set to \code{NULL} to suppress writing.
#' @return Invisibly, a \code{data.frame} with columns
#'   \code{sampler, likelihood, status, notes, verdict, p_min}.
#' @noRd
sbc_matrix_result <- function(sbc_results = NULL, out_path = "inst/extdata/sbc_matrix.rds") {

  ## ---- Static status table: 7 samplers x 6 likelihoods --------------------
  ## Built from the support RULE -- gradient-based samplers need an analytic
  ## gradient, which only gaussian/whittle/cumulant expose (see
  ## .ctx_allows_analytic_gradient) -- plus bespoke overrides carrying the
  ## provenance from the 2026-06-13 local battery runs.
  samplers <- c("rwmh", "smc", "dime",            # gradient-free: any likelihood
                "nuts", "hmc", "mala", "chees")   # gradient-based
  liks      <- c("gaussian_kf", "tpf", "whittle", "pskf", "cumulant", "student_t")
  grad_samplers <- c("nuts", "hmc", "mala", "chees")        # require analytic gradient
  grad_liks     <- c("gaussian_kf", "whittle", "cumulant")  # expose an analytic gradient

  ## Grouped by likelihood (7 sampler rows each), matching the wide vignette table.
  static <- expand.grid(sampler = samplers, likelihood = liks,
                        KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  ## Default: a gradient sampler on a likelihood with no analytic gradient is
  ## mathematically unsupported (noisy/fragile finite differences); every other
  ## (implemented) cell is wired and awaiting a battery run.
  is_no_grad <- static$sampler %in% grad_samplers &
                !(static$likelihood %in% grad_liks)
  ## Split the "no analytic gradient" cells by WHY: tpf is mathematically
  ## INCOMPATIBLE (a stochastic, non-differentiable particle estimate -- no usable
  ## gradient exists), whereas pskf and student_t are deterministic + differentiable
  ## in principle but simply have no analytic-gradient path implemented yet.
  static$status <- ifelse(
    !is_no_grad, "to-certify",
    ifelse(static$likelihood == "tpf", "incompatible", "needs-gradient"))
  static$notes <- "dispatch wired; battery cell not yet run"
  static$notes[is_no_grad & static$likelihood == "tpf"] <-
    "gradient sampler x a STOCHASTIC, non-differentiable particle likelihood -- no usable gradient exists (mathematically incompatible)"
  static$notes[is_no_grad & static$likelihood == "pskf"] <-
    "no analytic gradient; the finite-difference gradient is taken on the pruning selection made at the current point (frozen selection, 0.9.4.25), so the cell is runnable -- battery cell not yet run"
  static$status[is_no_grad & static$likelihood == "pskf"] <- "to-certify"
  static$notes[is_no_grad & static$likelihood == "student_t"] <-
    "no analytic gradient implemented for student_t (= the gaussian KF adjoint + t-density derivative) -- straightforward to add"

  ## Bespoke overrides (provenance from actual runs / inherent approximation).
  ## Functional setter: returns the modified frame (no superassignment).
  .set <- function(df, s, l, status, notes) {
    i <- which(df$sampler == s & df$likelihood == l)
    df$status[i] <- status
    df$notes[i]  <- notes
    df
  }
  static <- .set(static, "rwmh", "gaussian_kf", "characterized",
       "3-model battery; 2026-06-13 local run: AR1 calibrated, Ireland + FS2000 miscalibrated (pre-existing; investigation pending)")
  static <- .set(static, "nuts", "gaussian_kf", "certified", "AR1 battery; Tier A weekly CI")
  ## gaussian_kf certifications -- AR(1) battery 2026-06-27 (T=50, 50 reps,
  ## seed=42, n_draws=1200 / n_burn=600 / thin=4). "calibrated" = every
  ## per-parameter Bonferroni rank p-value > 0.025, with 0/50 replications
  ## failing to solve at the prior draw.
  static <- .set(static, "smc",  "gaussian_kf", "certified",
       "AR(1) battery 2026-06-27: calibrated, min p=0.494, 0/50 failed (50 reps, seed 42)")
  static <- .set(static, "dime", "gaussian_kf", "certified",
       "AR(1) battery 2026-06-27: calibrated, min p=0.262, 0/50 failed (50 reps, seed 42)")
  static <- .set(static, "mala", "gaussian_kf", "certified",
       "AR(1) battery 2026-06-27: calibrated, min p=0.616, 0/50 failed (50 reps, seed 42)")
  static <- .set(static, "hmc",  "gaussian_kf", "certified",
       "AR(1) battery 2026-06-27 (POST dual-averaging fix, commit 2acbd67): calibrated, min p=0.290, 0/50 failed -- was 8.5e-48 (frozen chain) pre-fix (50 reps, seed 42)")
  ## Re-certification 2026-09-25..27 on the corrected mass adaptation
  ## and the Whittle x0.5 / 2pi fix, frozen 0.9.3.87
  ## build, AR(1) rho ~ beta(0.7, 0.1), sig_x ~ inv_gamma(0.5, 0.3),
  ## n_draws 1000 / n_burn 500 / thin 4 (Whittle: 500 / 300), run by
  ## the SBC re-certification battery. chees, abandoned in 2026-06 at ~3 h,
  ## completed in batched runs (7.6 h) and is calibrated.
  static <- .set(static, "hmc", "gaussian_kf", "certified",
       "AR(1) re-cert 2026-09-25 (0.9.3.87, post mass-adaptation fix): calibrated, min p=0.510, 0/200 failed (T=100, 200 reps, seed 9804); was min p=0.290 on 50 reps 2026-06-27")
  static <- .set(static, "nuts", "gaussian_kf", "certified",
       "AR(1) re-cert 2026-09-25 (0.9.3.87, post mass-adaptation fix): calibrated, min p=0.707, 0/200 failed (T=100, 200 reps, seed 9802); Tier A weekly CI")
  static <- .set(static, "chees", "gaussian_kf", "certified",
       "AR(1) cert 2026-09-27 (0.9.3.87, corrected mass adaptation): calibrated, min p=0.441, 0/200 failed (T=100, 200 reps, seed 9803; 7.6 h in 17 batches). The 2026-06-27 attempt was killed at ~3 h by the per-eval filter cost on near-unit-root prior draws, not the sampler. chees is slow-mixing (not biased) on ill-conditioned CORRELATED posteriors (trajectory adaptation under-shoots: L~6 vs sqrt(kappa)=32 at kappa=1e3) but mixed best of the gradient samplers on the 68-param NZSIM re-measure (min bulk ESS 132 vs NUTS lowrank 88); model-dependent -- compare against NUTS (see vignette(\"sbc-matrix\"))")
  static <- .set(static, "rwmh", "tpf", "characterized",
       "AR1 order=2 battery; 2026-06-13 local run: sig p = 1e-4 (rho calibrated); pre-existing; N-sweep DONE (bias -1.50->-0.24 nat over N=250..5000; N=5000 intractable ~10h; characterized as finite-N variance bias, not an implementation bug)")
  ## whittle is asymptotically approximate -> never gated; the four originally-run
  ## cells are characterized, the newly-wired gradient cells stay to-certify.
  .wn <- "Whittle is asymptotically approximate; p-values stored as provenance only; 1-obs AR1 cell uses exact complex path"
  static <- .set(static, "rwmh", "whittle", "characterized", .wn)
  static <- .set(static, "smc",  "whittle", "characterized", .wn)
  static <- .set(static, "dime", "whittle", "characterized", .wn)
  static <- .set(static, "nuts", "whittle", "characterized",
       "AR1 NUTS + analytic whittle gradient, re-run 2026-09-27 after the Whittle x0.5 / 2pi fix (0.9.3.35) and the gradient slot fix (0.9.3.84): calibrated at T=200, min p=0.346, 0/100 failed (100 reps, seed 9801, 0.9.3.87). The pre-fix run was miscalibrated (min p < 1e-4, posterior width). Whittle stays characterized (asymptotically approximate; not gated) -- the calibration is fixture-specific")
  for (s in c("hmc", "mala", "chees"))
    static <- .set(static, s, "whittle", "to-certify",
         "analytic whittle gradient wired; battery cell not yet run (whittle approximate -> characterized, not gated, once run)")
  ## pskf certifications 2026-10-01 (0.9.4.28 + the nuts x pskf guard lift):
  ## AR(1) estimated-alpha cell (rho, sig_x, alpha_x; T=60, me_variance 1e-4),
  ## 104 reps in 13 batches of 8, batch seeds spaced 1000 apart.
  static <- .set(static, "rwmh", "pskf", "certified",
       "AR1 estimated-alpha cell 2026-10-01 (0.9.4.28): calibrated with LONG chains (20000 draws / 10000 burn / thin 80): min p=0.056, 0/104 failed, |mean-rank z| <= 1.19. Short chains (2000 / 1000 / thin 8) mix too slowly for alpha_x (p=0.003, lumpy ranks, no directional bias) -- the 2026-06-13 miscalibration predates the 0.9.4.6 Mendell-Elston fix")
  static <- .set(static, "nuts", "pskf", "certified",
       "AR1 estimated-alpha cell 2026-10-01 (0.9.4.28, eta-space NUTS, frozen-selection forward-FD gradient, 1000 draws / 500 warmup / thin 5): calibrated, min p=0.026 (Bonferroni 0.0167), 0/104 failed, |mean-rank z| <= 1.53, 36 min on 8 cores")
  ## cumulant exposes an analytic gradient (cumulant_loglik_grad), so the
  ## gradient-based samplers are SUPPORTED here (not unsupported like tpf/pskf).
  for (s in grad_samplers)
    static <- .set(static, s, "cumulant", "to-certify",
         "cumulant has an analytic gradient (cumulant_loglik_grad); dispatch wired; battery cell not yet run")

  static$verdict <- NA_character_
  static$p_min   <- NA_real_

  ## Overlay verdicts from any supplied battery results
  if (!is.null(sbc_results)) {
    for (key in names(sbc_results)) {
      res <- sbc_results[[key]]
      parts <- strsplit(key, "_", fixed = TRUE)[[1L]]
      if (length(parts) < 2L) next
      samp <- parts[1L]
      lik  <- paste(parts[-1L], collapse = "_")
      idx  <- which(static$sampler == samp & static$likelihood == lik)
      if (length(idx) == 0L) next
      if (!is.null(res$uniformity)) {
        static$verdict[idx] <- res$uniformity$verdict
        static$p_min[idx]   <- min(res$uniformity$table$p_value, na.rm = TRUE)
      }
    }
  }

  if (!is.null(out_path)) {
    dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
    saveRDS(static, out_path)
    .dynhr_inform("sbc_matrix_result: wrote ", out_path)
  }

  invisible(static)
}


#' @exportS3Method
#' @noRd
print.dynhr_sbc <- function(x, ...) {
  cat("Simulation-Based Calibration (Talts et al. 2018)\n")
  cat(strrep("-", 60), "\n")
  cat(sprintf("Replications: %d (failed: %d)\n", x$n_replications, x$n_failed))
  if (NROW(x$failures) > 0L) {
    cat("Failed replications by reason (count x reason; see x$failures):\n")
    cat(paste0(.sbc_failure_summary(x$failures), "\n"), sep = "")
  }
  cat(sprintf("Posterior draws per replication (thinned): %s\n",
              if (is.na(x$L_effective)) "NA" else as.character(x$L_effective)))

  if (is.null(x$uniformity)) {
    cat("\nNo successful replications -- no ranks to report.\n")
    return(invisible(x))
  }

  print(x$uniformity)
  cat("(see x$plot for the rank histograms)\n")

  invisible(x)
}


## Normalise one raw replication result to list(ok = , reason = , ...).
## Serial results are already lists; the parallel path can also deliver a
## mirai error VALUE ("miraiError" / "errorValue": a character string with the
## message in attr "message" -- NOT an R "error" condition, and `$ok` on it is
## NULL), which previously counted as a failure with an EMPTY reason.
#' @noRd
.sbc_normalise_result <- function(res) {
  if (inherits(res, "errorValue")) {
    msg <- attr(res, "message", exact = TRUE)
    if (is.null(msg)) msg <- paste(as.character(unclass(res)), collapse = " ")
    return(list(ok = FALSE,
                reason = paste0("R error in replication: ", msg)))
  }
  if (inherits(res, "error"))
    return(list(ok = FALSE,
                reason = paste0("R error in replication: ", conditionMessage(res))))
  if (!is.list(res))
    return(list(ok = FALSE, reason = paste0(
      "unrecognised replication result of class '",
      paste(class(res), collapse = "/"), "'")))
  if (isTRUE(res$ok)) return(res)
  reason <- res$reason
  if (!is.character(reason) || length(reason) != 1L || is.na(reason) ||
      !nzchar(reason))
    reason <- "replication returned ok = FALSE without a reason"
  res$ok <- FALSE
  res$reason <- reason
  res
}

## "count x reason" lines, most frequent first; long reasons are truncated
## here only (x$failures keeps the full text).
#' @noRd
.sbc_failure_summary <- function(failures) {
  if (NROW(failures) == 0L) return(character(0))
  tab <- table(failures$reason)
  tab <- tab[order(-as.integer(tab), names(tab))]
  rsn <- names(tab)
  long <- nchar(rsn) > 300L
  rsn[long] <- paste0(substr(rsn[long], 1L, 297L), "...")
  sprintf("  %d x %s", as.integer(tab), rsn)
}

## Warn (some failed) or abort (all failed) with the per-reason summary.
#' @noRd
.sbc_report_failures <- function(failures, n_replications) {
  n_failed <- NROW(failures)
  if (n_failed == 0L) return(invisible(NULL))
  lines <- paste(.sbc_failure_summary(failures), collapse = "\n")
  if (n_failed >= n_replications)
    .dynhr_abort("dynhr_sbc: all ", n_replications, " replication(s) failed, ",
                 "so there are no ranks to test. Failure reasons ",
                 "(count x reason):\n", lines,
                 class = "dynhr_error_sbc_all_failed")
  .dynhr_warn("dynhr_sbc: ", n_failed, " of ", n_replications,
              " replication(s) failed and were excluded from the ranks (the ",
              "calibration check is conditional on the rest). Failure reasons ",
              "(count x reason):\n", lines,
              "\nSee $failures for the per-replication list.",
              class = "dynhr_warning_sbc_failures")
  invisible(NULL)
}


## Add i.i.d. N(0, me_variance) measurement error to an n_obs x T panel.
## Identity when me_variance == 0 (no RNG draw, so seeds are unchanged).
#' @noRd
.sbc_add_me <- function(Y, me_variance) {
  if (!is.numeric(me_variance) || length(me_variance) != 1L ||
      !is.finite(me_variance) || me_variance < 0)
    stop(".sbc_add_me: `me_variance` must be a finite non-negative scalar.",
         call. = FALSE)
  if (me_variance == 0) return(Y)
  Y + matrix(stats::rnorm(length(Y), sd = sqrt(me_variance)),
             nrow = nrow(Y), ncol = ncol(Y))
}
