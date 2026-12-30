# Helpers of constraint_tests() -----------------------------------------------------------

#' Equality constraints of a fit, in the order of `lavaan::lavTestScore()`
#'
#' lavaan keeps equality constraints either as rows `==` of the parameter table or, with the
#' option `ceq.simple = TRUE` and nothing but simple equalities, as rows with the same number in
#' the column `free`. In the second case `lavTestScore()` numbers the constraints as here: by
#' free parameter, the first row of the parameter with each of the others.
#' @param fit A fitted lavaan object.
#' @param pt Parameter table with the rows `==`.
#' @param free Row numbers of the free parameters in `pt`.
#' @return A list: `lhs`, `rhs` (names of the constraints) and `jac`, the matrix of the
#'   derivatives of the constraints, with one column per element of `free`.
#' @keywords internal
#' @noRd
.ct_constraints <- function(fit, pt, free) {
  eq <- pt[pt$op == "==", , drop = FALSE]
  if (nrow(eq) > 0L) {
    jac <- lavaan::lavInspect(fit, "con.jac")
    # the other rows are bounds of single parameters
    jac <- unclass(jac)[attr(jac, "ceq.idx"), , drop = FALSE]
    if (!identical(dim(jac), c(nrow(eq), length(free)))) {
      rlang::abort(paste0(
        "The equality constraints in the parameter table of `fit` do not match those that ",
        "lavaan uses. constraint_tests() cannot test them."
      ))
    }
    return(list(lhs = eq$lhs, rhs = eq$rhs, jac = matrix(jac, nrow(jac))))
  }
  id <- pt$free[free]
  pairs <- lapply(unique(id[duplicated(id)]), function(k) {
    rows <- which(id == k)
    cbind(rows[1L], rows[-1L])
  })
  pairs <- do.call(rbind, c(list(matrix(0L, 0L, 2L)), pairs))
  jac <- matrix(0, nrow(pairs), length(free))
  jac[cbind(seq_len(nrow(pairs)), pairs[, 1L])] <- 1
  jac[cbind(seq_len(nrow(pairs)), pairs[, 2L])] <- -1
  list(lhs = pt$plabel[free][pairs[, 1L]], rhs = pt$plabel[free][pairs[, 2L]], jac = jac)
}

#' Sets of parameters that simple equalities hold equal
#'
#' A simple equality has one free parameter on each side. The sets are the connected components
#' of the graph with the parameters as nodes and the simple equalities as edges.
#' @param con List from `.ct_constraints()`.
#' @param pt Parameter table.
#' @param free Row numbers of the free parameters in `pt`.
#' @return A list: `sets`, a list with one element per set, each a list of `rows` (rows of `pt`),
#'   `con` (numbers of the constraints) and `df` (number of parameters minus 1), in the order of the
#'   parameter table; and `other`, the numbers of the constraints that are no simple equalities.
#' @keywords internal
#' @noRd
.ct_sets <- function(con, pt, free) {
  names_free <- c(pt$plabel[free], pt$label[free])
  simple <- con$lhs %in% names_free & con$rhs %in% names_free
  ends <- apply(con$jac != 0, 1L, which, simplify = FALSE)
  simple <- simple & lengths(ends) == 2L

  set <- seq_along(free)
  for (i in which(simple)) {
    joined <- set %in% set[ends[[i]]]
    set[joined] <- min(set[joined])
  }
  con_set <- vapply(which(simple), function(i) set[ends[[i]][1L]], integer(1))
  sets <- lapply(sort(unique(con_set)), function(s) {
    rows <- free[set == s]
    list(rows = rows, con = which(simple)[con_set == s], df = length(rows) - 1L)
  })
  list(sets = sets, other = which(!simple))
}

#' Check the argument `free` and remove the spaces from its parameters
#' @return `NULL` or a list of character vectors, with the names given by the user.
#' @keywords internal
#' @noRd
.ct_check_free <- function(free, op) {
  if (is.null(free)) return(NULL)
  if (!is.null(op)) {
    rlang::abort("Use either `op` or `free`, not both: each of them chooses the rows of the table.")
  }
  if (is.character(free)) free <- list(free)
  ok <- is.list(free) && length(free) > 0L && all(vapply(free, function(x) {
    is.character(x) && length(x) > 0L && !anyNA(x) && all(grepl("\\S", x))
  }, logical(1)))
  if (!ok) {
    rlang::abort(paste0(
      "`free` must be a character vector of parameters or a list of such vectors, one per release, ",
      "for example free = list(c(\"x3 ~ 1\", \"x7 ~ 1\"), \"visual =~ x3\")."
    ))
  }
  lapply(free, function(x) gsub("\\s+", "", x))
}

#' Join the sets of parameters that the user releases together
#' @param free List from `.ct_check_free()`.
#' @param sets `sets` from `.ct_sets()`.
#' @param pt Parameter table.
#' @return Named list with one element per release, in the form of `sets`. The names are those of
#'   `free`, otherwise the parameters.
#' @keywords internal
#' @noRd
.ct_releases <- function(free, sets, pt) {
  rows  <- unlist(lapply(sets, `[[`, "rows"))
  known <- data.frame(par = paste0(pt$lhs, pt$op, pt$rhs)[rows],
                      set = rep(seq_along(sets), lengths(lapply(sets, `[[`, "rows"))))
  # A covariance has two names
  name <- c(known$par, ifelse(pt$op == "~~", paste0(pt$rhs, pt$op, pt$lhs), NA)[rows])
  unknown <- setdiff(unlist(free), name)
  if (length(unknown) > 0L) {
    rlang::abort(paste0(
      "`free` has parameters that the model does not hold equal: ", .ct_list(unknown),
      ". Parameters that can be released: ", .ct_list(unique(known$par), 10L), "."
    ))
  }
  given <- if (is.null(names(free))) rep("", length(free)) else names(free)
  out <- lapply(free, function(x) {
    x <- unique(rep(known$par, 2L)[match(x, name)])
    # all sets with one of the parameters, in the order given by the user
    picked <- sets[unique(unlist(lapply(x, function(p) known$set[known$par == p])))]
    list(rows = unlist(lapply(picked, `[[`, "rows")), con = unlist(lapply(picked, `[[`, "con")),
         df = sum(vapply(picked, `[[`, integer(1), "df")), label = paste(x, collapse = " + "))
  })
  label <- vapply(out, `[[`, character(1), "label")
  stats::setNames(out, ifelse(is.na(given) | given == "", label, given))
}

#' Score statistic, rank and identification with some constraints in place
#'
#' The generalized score statistic n s' J s of `lavaan::lavTestScore()`, where J is the inverse of
#' the information matrix in the directions z that the constraints leave free, z (z' I z)^-1 z'.
#' Everything is scaled to a unit diagonal first, so the result does not depend on the units of
#' the variables. Directions without information count as not identified and are left out.
#' @param jac Derivatives of the constraints that stay in place, one row per constraint.
#' @param score,info Score and information matrix of the free parameters.
#' @param n Factor of the statistic.
#' @param tol Smallest eigenvalue that counts as information. In released models that are not
#'   identified the smallest eigenvalue was below 1e-14, in identified ones above 1e-3
#'   (`dev/decisions.md`, entry 61).
#' @return Named vector: `rank` of the constraints, `flat` (number of directions without
#'   information) and `x2`.
#' @keywords internal
#' @noRd
.ct_released <- function(jac, score, info, n, tol = 1e-6) {
  d <- diag(info)
  d <- ifelse(d > 0, 1 / sqrt(d), 1)
  z <- diag(length(d))
  rank <- 0L
  if (nrow(jac) > 0L) {
    jac  <- jac * rep(d, each = nrow(jac))
    dec  <- svd(jac / sqrt(rowSums(jac^2)), nu = 0L, nv = ncol(jac))
    rank <- sum(dec$d > 1e-8 * dec$d[1L])
    z    <- dec$v[, seq_len(ncol(jac)) > rank, drop = FALSE]
  }
  a <- crossprod(z, (info * tcrossprod(d)) %*% z)
  s <- diag(a)
  s <- ifelse(s > tol, 1 / sqrt(s), 1)
  e <- eigen(a * tcrossprod(s), symmetric = TRUE)
  known <- e$values >= tol
  b <- crossprod(e$vectors, s * crossprod(z, score * d))[known]
  c(rank = rank, flat = sum(!known), x2 = n * sum(b^2 / e$values[known]))
}

#' Evaluate an expression and pass on each different warning and message once
#' @keywords internal
#' @noRd
.ct_warn_once <- function(expr) {
  seen <- character()
  once <- function(restart) {
    function(cond) {
      msg <- conditionMessage(cond)
      if (msg %in% seen) invokeRestart(restart)
      seen <<- c(seen, msg)
    }
  }
  withCallingHandlers(expr, warning = once("muffleWarning"), message = once("muffleMessage"))
}

#' Names for messages: the first `n` and the number of the others
#' @keywords internal
#' @noRd
.ct_list <- function(x, n = 5L) {
  more <- length(x) - n
  paste0(paste(utils::head(x, n), collapse = "; "), if (more > 0L) paste0("; and ", more, " more"))
}

#' Names of the expected values of a set
#' @param par,group Parameter and group label of each member.
#' @return The groups if the set is one parameter in several groups, the parameters if it is in
#'   one group, otherwise both.
#' @keywords internal
#' @noRd
.ct_epv_names <- function(par, group) {
  if (length(unique(group)) == 1L) return(par)
  if (length(unique(par)) == 1L) return(group)
  paste0(par, ".", group)
}

#' Models that `lavaan::lavTestScore()` cannot handle
#' @keywords internal
#' @noRd
.ct_check_fit <- function(fit, pt) {
  if (!is.null(fit@internal$sam.method)) {
    rlang::abort(paste0(
      "constraint_tests() does not support models fitted with lavaan::sam(), because ",
      "lavaan::lavTestScore() does not. Fit the model with lavaan::sem() or lavaan::cfa()."
    ))
  }
  if (any(pt$op %in% c("<", ">"))) {
    rlang::abort(paste0(
      "constraint_tests() does not support models with inequality constraints (`<`, `>`), ",
      "because lavaan::lavTestScore() does not."
    ))
  }
  if (any(nzchar(pt$efa))) {
    rlang::abort(paste0(
      "constraint_tests() does not support models with efa() blocks, because ",
      "lavaan::lavTestScore() leaves out the constraints of the rotation."
    ))
  }
}

#' Score test and expected values of every set
#'
#' Each element of `sets` is released alone: `release` of `lavaan::lavTestScore()` gets all its constraints, so
#' the test is joint and the expected parameter values belong to this release only.
#'
#' lavaan counts the released constraints as degrees of freedom. It can hold the same equality
#' twice, for example with `effect.coding` and `group.equal = "intercepts"`. The statistic is
#' not affected, but the scaled one is: lavaan returns score.scaled = score * df / trace, where
#' the trace does not depend on repeated constraints. So the correct value is score.scaled times
#' the number of independent constraints, by the number of released ones.
#'
#' The unscaled statistic is also computed by `.ct_released()`. With all constraints in place it
#' has to be zero; it is not if an estimate is at a bound, and then every statistic of lavaan is
#' too large. With variables on very different scales lavaan inverts the information
#' inaccurately without saying so (same statistic for all sets); then the two values differ.
#' @param fit A fitted lavaan object.
#' @param sets List of sets from `.ct_sets()` or of joint releases from `.ct_releases()`.
#' @param jac Derivatives of all constraints.
#' @return A list: `status` of each set, `x2`, `scaled` (is `x2` the scaled statistic?) and `epv`
#'   (list with one vector per set, `NULL` without a test). The status is `"ok"`, `"implied"` (the
#'   other constraints still imply an equality of the set), `"unidentified"` or `"inaccurate"`.
#' @keywords internal
#' @noRd
.ct_scores <- function(fit, sets, jac) {
  op      <- lavaan::parTable(fit)$op
  options <- lavaan::lavInspect(fit, "options")
  n       <- lavaan::lavInspect(fit, "ntotal")
  # the information matrix and the factor of lavTestScore()
  pml   <- options$estimator == "PML"
  info  <- unclass(lavaan::lavInspect(fit, if (pml) "information.observed" else "information.expected"))
  score <- as.numeric(lavaan::lavInspect(fit, "gradient.logl"))
  n     <- if (pml) 1 / n else if (options$mimic == "EQS") n - 1 else n

  full <- .ct_released(jac, score, info, n)
  if (full[["x2"]] > 0.01) {
    rlang::abort(paste0(
      "Score tests are not valid for this fit, because free parameters without the equality ",
      "constraints have scores that are not zero. Is an estimate at a bound (`lower`, `upper` or ",
      "`bounds`), or did the optimizer stop too early?"
    ))
  }

  out <- list(status = rep("ok", length(sets)), x2 = rep(NA_real_, length(sets)),
              scaled = FALSE, epv = vector("list", length(sets)))
  for (i in seq_along(sets)) {
    released <- sets[[i]]$con
    df   <- sets[[i]]$df
    rest <- .ct_released(jac[-released, , drop = FALSE], score, info, n)
    if (full[["rank"]] - rest[["rank"]] < df) {
      out$status[i] <- "implied"
      next
    }
    if (rest[["flat"]] > full[["flat"]]) {
      out$status[i] <- "unidentified"
      next
    }
    res <- lavaan::lavTestScore(fit, release = released, univariate = FALSE, epc = TRUE,
                                standardized = FALSE)
    x2 <- stats::setNames(res$test$X2, res$test$test)
    if (!isTRUE(abs(x2[["score"]] - rest[["x2"]]) <= 0.001 * max(1, rest[["x2"]]))) {
      out$status[i] <- "inaccurate"
      next
    }
    out$scaled <- "score.scaled" %in% names(x2)
    out$x2[i] <- if (out$scaled) x2[["score.scaled"]] * df / length(released) else x2[["score"]]
    # `epc` has the rows of the parameter table without constraints and defined parameters
    rows <- match(sets[[i]]$rows, which(!op %in% c("==", ":=")))
    out$epv[[i]] <- res$epc$epv[rows]
  }
  out
}

#' Warnings about sets without a test
#' @param status Status of each set, see `.ct_scores()`.
#' @param label Name of each set.
#' @param refit Is the model fitted again for the sets with the status `"ok"` or `"inaccurate"`?
#' @keywords internal
#' @noRd
.ct_warn_untested <- function(status, label, refit) {
  why <- c(
    unidentified = "the model without these equalities is not identified",
    implied      = "other constraints of the model still imply these equalities",
    inaccurate   = paste("lavaan::lavTestScore() is not accurate for this fit. Bring the variables",
                         "to similar scales and fit the model again")
  )
  for (s in intersect(names(why), status)) {
    rlang::warn(paste0(
      "No ", if (refit) "score ", "test for ", .ct_list(label[status == s]), ": ", why[[s]],
      ". `x2`, `p_value`, `p_adjusted` and `epv` are NA there.",
      if (refit && s == "inaccurate") " The columns of the refitted model do not depend on it." else
        if (refit) " The model is not refitted, so the columns of the refitted model are NA too."
    ))
  }
}

#' Warning about statistics without a chi-square distribution
#' @param score,refit Which statistics are concerned: the score statistics, the chi-square
#'   differences of the refitted models, or both.
#' @keywords internal
#' @noRd
.ct_warn_not_chisq <- function(fit, score, refit) {
  if (score) {
    .warn_score_not_chisq(
      fit, if (refit) "score statistics and chi-square differences" else "score statistics",
      if (refit) "`x2`, `p_value`, `p_adjusted`, `x2_refit`, `p_refit` and `p_refit_adjusted`" else
        "`x2`, `p_value` and `p_adjusted`"
    )
  } else {
    rlang::warn(paste0(
      "The chi-square differences of this ", lavaan::lavInspect(fit, "options")$estimator, " fit do ",
      "not have a chi-square distribution, because it has no scaled test. `x2_refit`, `p_refit` and ",
      "`p_refit_adjusted` are NA. Refit the model with a scaled test, for example with ",
      "estimator = \"WLSMV\" or \"ULSMV\"."
    ))
  }
}

# Refitted models ---------------------------------------------------------------------------

#' Parameter table without the equalities of a release
#'
#' * With rows `==`, those of the release are removed. With `ceq.simple = TRUE` equal
#'   parameters share a number in `free` instead; all but the first of each set get an own number, and
#'   the numbers are again those of lavaan, 1, 2, ... in the order of the rows.
#' * A label stays with the first parameter that has it. `lavaan::lavaan()` does not derive equalities
#'   from labels of a parameter table, but other constraints such as `b == 2*a` need the label, and
#'   lavaan takes it for the first parameter, as in the score test.
#' * The estimates stay in the table, because lavaan then starts from them.
#' @param pt Parameter table of the fit.
#' @param set One element of `.ct_sets()` or `.ct_releases()`.
#' @keywords internal
#' @noRd
.ct_released_table <- function(pt, set) {
  rows <- set$rows
  pt$label[rows[duplicated(pt$label[rows])]] <- ""
  pt$se <- NULL
  eq <- which(pt$op == "==")
  if (length(eq) > 0L) return(pt[-eq[set$con], , drop = FALSE])
  own <- rows[duplicated(pt$free[rows])]
  id  <- pt$free
  id[own] <- max(id) + seq_along(own)
  is_free <- id > 0L
  pt$free[is_free] <- match(id[is_free], unique(id[is_free]))
  pt
}

#' Options for the refitted models
#'
#' Standard errors, the baseline model and the bootstrap test are not needed for a chi-square difference
#' test. Results of the rescaling of the variables that lavaan stores in the options are removed.
#' @keywords internal
#' @noRd
.ct_refit_options <- function(fit) {
  opt <- lavaan::lavInspect(fit, "options")
  opt <- opt[!startsWith(names(opt), ".rescale")]
  opt$se <- "none"
  opt$baseline <- FALSE
  opt$start <- "default"
  opt$test <- setdiff(opt$test, "bollen.stine")
  opt
}

#' Fit the model again without the equalities of one release and compare it with the fitted model
#'
#' Data, sample statistics and the saturated model are those of `fit`, so only the constraints differ.
#' @param fit A fitted lavaan object.
#' @param pt Its parameter table.
#' @param set One element of `.ct_sets()` or `.ct_releases()`.
#' @param options List from `.ct_refit_options()`.
#' @param test Compute the chi-square difference test?
#' @return A list: `est` (estimates of the released parameters), `value` (statistic, degrees of freedom and
#'   p-value of the difference test), `failed` and `untested` (reasons why there is no model or
#'   no test) and `text` (messages of lavaan). Elements that do not apply are `NULL`.
#' @keywords internal
#' @noRd
.ct_refit <- function(fit, pt, set, options, test) {
  table <- .ct_released_table(pt, set)
  new <- .cf_try(lavaan::lavaan(
    slot_par_table = as.list(table), slot_options = options, slot_sample_stats = fit@SampleStats,
    slot_data = fit@Data, slot_cache = fit@Cache, sloth1 = fit@h1
  ))
  if (is.null(new$error) && !isTRUE(lavaan::lavInspect(new$value, "converged"))) {
    new$error <- "lavaan did not converge."
  }
  if (!is.null(new$error)) return(list(failed = paste(c(new$error, new$warnings), collapse = " ")))

  # A safeguard: lavaan has to release what the score test released. NA with test = "none"
  df <- function(x) lavaan::lavInspect(x, "test")[[1L]]$df
  released <- df(fit) - df(new$value)
  if (!is.na(released) && released != set$df) {
    return(list(failed = paste0("the degrees of freedom changed by ", released, " instead of ",
                                set$df, ".")))
  }
  out <- list(est = lavaan::parTable(new$value)$est[match(set$rows, as.integer(rownames(table)))],
              text = new$warnings)
  if (!test) return(out)
  lrt <- .cf_lrt(list(fit = fit, refit = new$value), scaled = .cf_test_name(fit) != "standard")
  if (is.null(lrt$value)) {
    out$untested <- paste(lrt$text, collapse = " ")
  } else {
    out$value <- lrt$value
    out$text  <- c(out$text, lrt$text)
  }
  out
}

#' Refit the model for every release, with one warning per different message
#' @param sets List of releases.
#' @param label Their names, for the warnings.
#' @param fit,pt,test See `.ct_refit()`.
#' @return A list: `x2` and `p`, vectors, and `est`, a list with the estimates of the released
#'   parameters; `NA` where the refit or its test failed.
#' @keywords internal
#' @noRd
.ct_refits <- function(fit, pt, sets, label, test) {
  if (test && length(sets) > 0L && .cf_test_name(fit) == "none") {
    rlang::warn(paste0("`x2_refit`, `p_refit` and `p_refit_adjusted` are NA, because the model was ",
                       "fitted with test = \"none\"."))
    test <- FALSE
  }
  options <- .ct_refit_options(fit)
  refits  <- lapply(sets, function(set) .ct_refit(fit, pt, set, options, test))

  warn_each <- function(what, before, after = "") {
    text <- lapply(refits, `[[`, what)
    name <- rep(label, lengths(text))
    text <- unlist(text)
    for (msg in unique(text)) {
      # not every message ends with a period
      end <- if (nzchar(after) && !grepl("[.!?]$", msg)) "."
      rlang::warn(paste0(before, .ct_list(unique(name[text == msg])), ": ", msg, end, after))
    }
  }
  warn_each("failed", "The model could not be refitted without the equalities of ",
            " `x2_refit`, `p_refit`, `p_refit_adjusted` and `est_refit` are NA there.")
  warn_each("untested", "No chi-square difference test for the release of ",
            " `x2_refit`, `p_refit` and `p_refit_adjusted` are NA there.")
  warn_each("text", "Refitted model without the equalities of ")

  value <- function(k) {
    vapply(refits, function(r) if (is.null(r$value)) NA_real_ else r$value[k], numeric(1))
  }
  list(x2 = value(1L), p = value(3L), est = lapply(refits, function(r) {
    if (is.null(r$est)) NA_real_ else r$est
  }))
}
