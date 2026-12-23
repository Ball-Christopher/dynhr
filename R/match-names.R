## R/match-names.R
## ---------------------------------------------------------------------------
## One rule for user input that has one entry per series (shock, observable,
## state, parameter, regime):
##   * named     -> matched by name; an unknown, duplicated, empty or missing
##                  name is an error, never dropped and never read by position;
##   * not named -> must have exactly one entry per series, taken in order.
## Time matrices (T x series) have their own rule: .orient_time_matrix().
## ---------------------------------------------------------------------------

## The problem with the labels `nm` against `series`, or NULL. `partial`: names
## may be missing (the caller fills them).
.label_problem <- function(nm, series, partial = FALSE) {
  if (anyNA(nm) || any(!nzchar(nm))) return("some entries have no name")
  dup <- unique(nm[duplicated(nm)])
  if (length(dup)) return(paste("duplicated:", paste(dup, collapse = ", ")))
  bad <- setdiff(nm, series)
  if (length(bad)) return(paste("unknown:", paste(bad, collapse = ", ")))
  miss <- setdiff(series, nm)
  if (!partial && length(miss))
    return(paste("missing:", paste(miss, collapse = ", ")))
  NULL
}

.abort_labels <- function(problem, series, arg, caller)
  .dynhr_abort(caller, ": the names of `", arg, "` must be ",
               paste(series, collapse = ", "), " (", problem, ").",
               class = "dynhr_error_names")

## The name of a single value that applies to every series is free (it may be a
## parameter's), unless it is a series up to case or one letter: a misspelling.
.refuse_near_name <- function(nm, series, arg, caller) {
  if (length(nm) != 1L || is.na(nm) || !nzchar(nm) || !length(series))
    return(invisible())
  near <- tolower(series) == tolower(nm) |
    (nchar(nm) >= 4L & drop(utils::adist(nm, series)) <= 1L)
  if (any(near))
    .dynhr_abort(caller, ": `", arg, "` is named \"", nm, "\"; did you mean \"",
                 series[near][1L], "\"? One value for all series needs no name.",
                 class = "dynhr_error_names")
  invisible()
}

## Vector or list `x` in the order of `series`, named by it. With `fill`, a
## named `x` may leave series out; they get `fill`.
.match_by_name <- function(x, series, arg, caller, fill = NULL) {
  nm <- names(x)
  if (is.null(nm) || !any(nzchar(nm), na.rm = TRUE)) {
    if (length(x) != length(series))
      .dynhr_abort(caller, ": `", arg, "` must have one entry per series (",
                   length(series), ": ", paste(series, collapse = ", "),
                   "); got ", length(x), ".", class = "dynhr_error_names")
    names(x) <- series
    return(x)
  }
  problem <- .label_problem(nm, series, partial = !is.null(fill))
  if (!is.null(problem)) .abort_labels(problem, series, arg, caller)
  if (!is.null(fill)) {
    miss <- setdiff(series, nm)
    x <- c(x, stats::setNames(rep(fill, length(miss)), miss))
  }
  x[series]
}

## Symmetric matrix `M` (a covariance) in the order of `series`, with both
## dimnames set. Definiteness is the caller's business.
.match_cov_by_name <- function(M, series, arg, caller) {
  n <- length(series)
  if (!is.matrix(M) && length(M) == 1L && n == 1L) M <- matrix(M, 1L, 1L)
  if (!is.matrix(M) || !is.numeric(M) || nrow(M) != n || ncol(M) != n)
    .dynhr_abort(caller, ": `", arg, "` must be a ", n, " x ", n,
                 " numeric matrix (", paste(series, collapse = ", "), ").",
                 class = "dynhr_error_names")
  if (any(!is.finite(M)))
    .dynhr_abort(caller, ": `", arg, "` has non-finite entries.",
                 class = "dynhr_error_names")
  rn <- rownames(M); cn <- colnames(M)
  if (!is.null(rn) && !is.null(cn) && !identical(rn, cn))
    .dynhr_abort(caller, ": the row and column names of `", arg,
                 "` differ.", class = "dynhr_error_names")
  nm <- if (is.null(cn)) rn else cn
  if (max(abs(M - t(M))) > 1e-8 * max(abs(M)))
    .dynhr_abort(caller, ": `", arg, "` must be symmetric.",
                 class = "dynhr_error_names")
  if (!is.null(nm) && any(nzchar(nm), na.rm = TRUE)) {
    problem <- .label_problem(nm, series)
    if (!is.null(problem)) .abort_labels(problem, series, arg, caller)
    dimnames(M) <- list(nm, nm)
    M <- M[series, series, drop = FALSE]
  }
  dimnames(M) <- list(series, series)
  M
}
