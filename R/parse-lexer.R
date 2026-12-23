## R/parse-lexer.R
## --------------------------------------------------------------------------
## Comment and macro stripping for .mod file source text. Pure regex
## utilities consumed by parse_mod() before any block extraction.
##
## Phase-1 split from parser-monolith.R (no logic changes).
## --------------------------------------------------------------------------

## Text that LOOKS like a comment opener but is not one: a quoted string or a
## `$...$` TeX name, closed on its own line (`long_name='pct %'`). A `'` right
## after a name, a closing bracket, a dot or another quote is MATLAB transpose
## (verbatim blocks), not the start of a string. Matched first and skipped
## ((*SKIP)(*F)), so whichever of string / comment STARTS first wins -- an
## apostrophe inside a comment does not open a string.
.dynhr_protected_re <- paste0(
  "(?:\"[^\"\n]*\"|(?<![A-Za-z0-9_)\\]}.'])'[^'\n]*'|\\$[^$\n]*\\$)",
  "(*SKIP)(*F)")

## A quoted string closed on its own line (transpose excluded, as above).
.dynhr_quoted_re <- "\"[^\"\n]*\"|(?<![A-Za-z0-9_)\\]}.'])'[^'\n]*'"

## `;`, `[` and `]` inside the quoted values of equation tags (and of the
## model_remove / model_replace lists that select them) would end the statement
## or the tag for every later split. They are swapped for private-use
## characters here and swapped back in the parsed equations.
.dynhr_tag_chars <- c(";" = "\uE001", "[" = "\uE002", "]" = "\uE003")

.dynhr_mask_tags <- function(txt) {
  value <- "(?:'[^'\n]*'|\"[^\"\n]*\")"
  item  <- paste0("\\s*[A-Za-z_]\\w*\\s*(?:=\\s*", value, ")?\\s*")
  re <- paste0("\\[", item, "(?:,", item, ")*\\]",
               "|\\bmodel_(?:remove|replace)\\b\\s*\\((?:", value,
               "|[^)'\"])*\\)")
  m <- gregexpr(re, txt, perl = TRUE)
  regmatches(txt, m) <- lapply(regmatches(txt, m), function(seg) {
    vapply(seg, function(s) {
      q <- gregexpr(value, s, perl = TRUE)
      regmatches(s, q) <- lapply(regmatches(s, q), function(v)
        chartr(";[]", paste(.dynhr_tag_chars, collapse = ""), v))
      s
    }, character(1), USE.NAMES = FALSE)
  })
  txt
}

.dynhr_unmask_tags <- function(x) {
  if (is.character(x))
    x[] <- chartr(paste(.dynhr_tag_chars, collapse = ""), ";[]", x)
  else if (is.list(x))
    x[] <- lapply(x, .dynhr_unmask_tags)
  x
}

#' Remove C-style and line comments, and macro directives from .mod text
#'
#' Handles:
#'   - Single-line comments:  // ...
#'   - Block comments:        /* ... */
#'   - Dynare macro lines:    @#...
#'   - MATLAB-style comments: % ... (anywhere on a line)
#' None of these counts inside a quoted string or TeX name.
#'
#' @param txt Character string (full .mod file content).
#' @return Cleaned character string.
#' @noRd
strip_comments_and_macros <- function(txt) {
  gsub(paste0(.dynhr_protected_re,
              "|/\\*[\\s\\S]*?\\*/|//[^\n]*|%[^\n]*|@#[^\n]*"),
       " ", txt, perl = TRUE)
}

## The ONE list of `keyword[(options)]; ... end;` blocks known to the parser.
##
## Both the declaration scan (`.strip_blocks()`, so a `var y;` INSIDE a block
## is not read as a declaration) and the calibration scan (`remove_blocks()`,
## so `x = ...;` inside a block is not read as a parameter assignment) strip
## exactly these. They used to keep two different lists, and a block on only
## one of them leaked: `conditional_forecast_paths; var y; ...` declared `y` a
## second time.
##
## Only genuine blocks (closed by `end;`) belong here. A COMMAND such as
## `identification(...)`, `var_model(...)` or `pac_model(...)` ends at its own
## `;`, and treating it as a block would delete everything up to the next
## `end;` (it is handled in remove_blocks()'s command list instead).
## Longest keyword first; every pattern is also `\b`-delimited on both sides.
.dynhr_paired_block_kws <- c(
  "steady_state_model",
  "estimated_params_init", "estimated_params_bounds",
  "estimated_params_remove", "estimated_params",
  "observation_trends", "deterministic_trends",
  "optim_weights", "osr_params_bounds", "ramsey_constraints",
  "heteroskedastic_shocks", "stochastic_volatility", "mshocks", "shocks",
  "filter_tunes", "filter_initial_state",
  "model_replace", "model",
  "initval", "endval", "histval", "homotopy_setup",
  "moment_calibration", "irf_calibration", "matched_moments",
  "occbin_constraints", "shock_groups", "conditional_forecast_paths",
  "perfect_foresight_controlled_paths",
  "svar_identification", "generate_irfs", "epilogue", "verbatim"
)

## Blocks whose statements may themselves contain the word `end` before the
## closing `end;` -- Dynare 7's `shock_paths` (`periods 6:end;`,
## `periods end;`).  These close at the first statement that is exactly
## `end`, never at an `end;` inside a statement.
.dynhr_stmt_end_block_kws <- c("shock_paths")

## Optional `(options)` of a block or command head, BRACKET-AWARE: balanced
## parentheses via PCRE recursion into capture group 1, which holds the text
## inside the outer parentheses (read by parse_command_options(), whose
## top-level splitter then separates the options).  The old `\(([^)]*)\)`
## stopped at the first `)`, so `model(differentiate_forward_vars=(x y));`
## was not recognised as the model block at all.  It MUST be the first
## capture group of any pattern it is pasted into (`(?1)` recurses into it).
## Shared by the block finders here and in parse-blocks.R and by
## extract_command().
.dynhr_opts_re <- "(?:\\(((?:[^()]++|\\((?1)\\))*)\\))?"

## Regex for one `keyword[(options)]; ... end;` block.  Groups: 1 = options,
## 2 = body.  For .dynhr_stmt_end_block_kws the body is a run of whole
## statements and the block ends at a statement that is exactly `end`.
.dynhr_paired_block_re <- function(kw) {
  head <- paste0("(?si)\\b", kw, "\\b\\s*", .dynhr_opts_re, "\\s*;")
  if (kw %in% .dynhr_stmt_end_block_kws)
    paste0(head, "((?:[^;]*;)*?)\\s*\\bend\\s*;")
  else
    paste0(head, "(.*?)\\bend\\s*;")
}

#' Replace every known `keyword; ... end;` block with a space
#' @noRd
.dynhr_strip_paired_blocks <- function(txt) {
  for (kw in c(.dynhr_stmt_end_block_kws, .dynhr_paired_block_kws)) {
    txt <- gsub(.dynhr_paired_block_re(kw), " ", txt, perl = TRUE)
  }
  txt
}

.strip_blocks <- function(txt) {
  # Remove all  keyword; ... end;  block constructs that may contain 'var' or
  # other declaration keywords internally (shared list, see above).
  .dynhr_strip_paired_blocks(txt)
}

.strip_mod_comments <- function(txt) {
  # Block comments, // and % line comments, but not inside strings.
  gsub(paste0(.dynhr_protected_re,
              "|/\\*[\\s\\S]*?\\*/|//[^\n]*|%[^\n]*"),
       " ", txt, perl = TRUE)
}
