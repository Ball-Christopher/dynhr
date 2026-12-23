
## R/ramsey-nn1-solve.R
## (n, n+1) helpers: the modified objective as text, compound column names.

.nn1_build_objective_expr <- function(coefficients, endo_names, ss, n) {
  # Steady-state values and coefficients are written with the shortest text
  # that round-trips the double exactly (.wm_num, up to 17 significant
  # digits; %.10g lost ~7 digits, e.g. 1/3 -> 0.3333333333).  Negative
  # literals are parenthesised so `x-(-0.5)` never relies on `--` parsing.
  num <- function(v) {
    s <- .wm_num(v, "NN1 objective coefficient")
    if (v < 0) paste0("(", s, ")") else s
  }
  terms <- character(0)
  n_endo <- length(endo_names)
  dev_vars <- character(n_endo)
  for (i in seq_len(n_endo)) {
    nm <- endo_names[i]
    ssv <- ss[[nm]] %||% 0
    dev_vars[i] <- if (abs(ssv) < 1e-15) nm else sprintf("(%s-%s)", nm, num(ssv))
  }
  quad <- coefficients[["quad"]]
  if (!is.null(quad)) {
    n_q <- min(n_endo, ncol(quad))
    for (i in seq_len(n_q)) {
      for (j in i:n_q) {
        coeff <- quad[i, j]
        if (abs(coeff) < 1e-14) next
        cv <- coeff * (if (i == j) 0.5 else 1.0)
        if (abs(cv) < 1e-14) next
        if (i == j) {
          terms <- c(terms, sprintf("%s*%s^2", num(cv), dev_vars[i]))
        } else {
          terms <- c(terms, sprintf("%s*%s*%s", num(cv), dev_vars[i], dev_vars[j]))
        }
      }
    }
  }
  cubic <- coefficients[["cubic"]]
  if (!is.null(cubic) && n >= 2) {
    n_c <- min(n_endo, dim(cubic)[1])
    for (i in seq_len(n_c)) {
      for (j in i:n_c) {
        for (k in j:n_c) {
          coeff <- cubic[i, j, k]
          if (abs(coeff) < 1e-14) next
          cv <- coeff / 6
          if (abs(cv) < 1e-14) next
          vars <- c(dev_vars[i], dev_vars[j], dev_vars[k])
          vc <- table(vars)
          factors <- c()
          for (nm in names(vc)) {
            factors <- c(factors, if (vc[[nm]] == 1) nm else sprintf("%s^%d", nm, vc[[nm]]))
          }
          terms <- c(terms, sprintf("%s*%s", num(cv), paste(factors, collapse = "*")))
        }
      }
    }
  }
  quartic <- coefficients[["quartic"]]
  if (!is.null(quartic) && n >= 3) {
    n_q4 <- min(n_endo, dim(quartic)[1])
    for (i in seq_len(n_q4)) {
      for (j in i:n_q4) {
        for (k in j:n_q4) {
          for (l in k:n_q4) {
            coeff <- quartic[i, j, k, l]
            if (abs(coeff) < 1e-14) next
            cv <- coeff / 24
            if (abs(cv) < 1e-14) next
            vars <- c(dev_vars[i], dev_vars[j], dev_vars[k], dev_vars[l])
            vc <- table(vars)
            factors <- c()
            for (nm in names(vc)) {
              factors <- c(factors, if (vc[[nm]] == 1) nm else sprintf("%s^%d", nm, vc[[nm]]))
            }
            terms <- c(terms, sprintf("%s*%s", num(cv), paste(factors, collapse = "*")))
          }
        }
      }
    }
  }
  if (length(terms) == 0) return("0")
  paste0("(", paste(terms, collapse = " + "), ")")
}

.parse_col_names <- function(col_names, endo_names, exo_names) {
  info <- data.frame(name = character(length(col_names)),
                     lead_lag = integer(length(col_names)),
                     is_exo = logical(length(col_names)),
                     stringsAsFactors = FALSE)
  for (i in seq_along(col_names)) {
    cn <- col_names[i]
    parts <- strsplit(cn, "__")[[1]]
    info$name[i] <- parts[1]
    info$is_exo[i] <- parts[1] %in% exo_names
    if (length(parts) >= 2) {
      ll_str <- parts[2]
      info$lead_lag[i] <- switch(substr(ll_str, 1, 1),
        "m" = -as.integer(substr(ll_str, 2, nchar(ll_str))),
        "p" = as.integer(substr(ll_str, 2, nchar(ll_str))), 0L)
    }
  }
  info
}

