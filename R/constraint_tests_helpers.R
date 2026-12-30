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
  list(lhs = pt$plabel[free][pairs[, 1L]], rhs = pt$plabel[free][pairs[, 2L]],
       jac = .ct_pairs_jac(pairs, length(free)))
}

#' Derivatives of equalities of two parameters
#' @param pairs Matrix with two columns, the numbers of the free parameters.
#' @param n Number of free parameters.
#' @keywords internal
#' @noRd
.ct_pairs_jac <- function(pairs, n) {
  jac <- matrix(0, nrow(pairs), n)
  jac[cbind(seq_len(nrow(pairs)), pairs[, 1L])] <- 1
  jac[cbind(seq_len(nrow(pairs)), pairs[, 2L])] <- -1
  jac
}

#' Sets of parameters that simple equalities hold equal
#'
#' A simple equality has one free parameter on each side. The sets are the connected components
#' of the graph with the parameters as nodes and the simple equalities as edges.
#' @param con List from `.ct_constraints()`.
#' @param pt Parameter table.
#' @param free Row numbers of the free parameters in `pt`.
#' @return A list: `sets`, a list with one element per set, each the release of the whole set
#'   (`.ct_release()`), in the order of the parameter table; and `other`, the numbers of the
#'   constraints that are no simple equalities.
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
    .ct_release(rows, con = which(simple)[con_set == s], released = rows)
  })
  list(sets = sets, other = which(!simple))
}

#' Release of some members of a set of equal parameters
#'
#' Each released member gets its own value, the others stay equal to each other. If all members are
#' released, the first one can stay where it is, so the degrees of freedom are min(k, n - 1) for k
#' released ones of n members.
#' @param rows Members of the set (rows of the parameter table).
#' @param con Numbers of the constraints of the set.
#' @param released Released members.
#' @return A list, the only representation of a release: `rows`, `con`, `released`, `out` (members that leave
#'   the others), `stay` and `lost` (equalities that stay and that are released, matrices with two
#'   members per row) and `df`.
#' @keywords internal
#' @noRd
.ct_release <- function(rows, con, released) {
  out  <- if (all(rows %in% released)) rows[-1L] else rows[rows %in% released]
  rest <- setdiff(rows, out)
  list(rows = rows, con = con, released = released, out = out,
       stay = cbind(rep(rest[1L], length(rest) - 1L), rest[-1L]),
       lost = cbind(rep(rest[1L], length(out)), out), df = length(out))
}

#' Members of the sets that one release touches, for the plots
#' @param set A release, see `.ct_release()` and `.ct_releases()`.
#' @param pt Parameter table.
#' @param group Group label of each row of `pt`.
#' @return Data frame, see `members` of `.ct_tests()`.
#' @keywords internal
#' @noRd
.ct_members <- function(set, pt, group) {
  i <- set$rows
  data.frame(lhs = pt$lhs[i], op = pt$op[i], rhs = pt$rhs[i], group = group[i],
             set = set$set %||% rep(1L, length(i)),
             released = i %in% set$released, stays_equal = i %in% set$stay)
}

#' Check the argument `free` and bring it into one form
#' @return `NULL` or a list: `names` of the releases (`""` if not given) and `parts`, a data frame with
#'   the columns `release` (number), `par` (without spaces), `group` (as text, `NA` for all groups)
#'   and `number` (was the group given as a number?).
#' @keywords internal
#' @noRd
.ct_check_free <- function(free, op) {
  if (is.null(free)) return(NULL)
  if (!is.null(op)) {
    rlang::abort("Use either `op` or `free`, not both: each of them chooses the rows of the table.")
  }
  if (is.data.frame(free)) {
    unknown <- setdiff(names(free), c("release", "parameter", "group"))
    if (length(unknown) > 0L || !"parameter" %in% names(free) || nrow(free) == 0L) {
      rlang::abort(paste0(
        "`free` as a table needs at least one row and the column `parameter`; `group` and `release` are ",
        "optional.", if (length(unknown) > 0L) paste0(" Unknown columns: ", .cf_quote(unknown), ".")
      ))
    }
    par   <- as.list(free$parameter)
    group <- if ("group" %in% names(free)) as.list(free$group) else rep(list(NA), nrow(free))
    given <- if ("release" %in% names(free)) free$release else rep("", nrow(free))
    if (is.list(given)) rlang::abort("The column `release` of `free` must contain one name per row.")
    given <- as.character(given)
    given[is.na(given)] <- ""
    # rows with the same name are one release
    key <- ifelse(given == "", paste0("row ", seq_along(given)), paste0("name ", given))
    release <- match(key, unique(key))
    given   <- given[!duplicated(key)]
  } else {
    par     <- if (is.character(free)) list(free) else free
    group   <- rep(list(NA), length(par))
    release <- seq_along(par)
    given   <- if (is.null(names(par))) rep("", length(par)) else names(par)
    given[is.na(given)] <- ""
  }

  ok <- is.list(par) && length(par) > 0L && all(vapply(par, function(x) {
    is.character(x) && length(x) > 0L && !anyNA(x) && all(grepl("\\S", x))
  }, logical(1)))
  if (!ok) {
    rlang::abort(paste0(
      "`free` must be a character vector of parameters, a list of such vectors, one per release, ",
      "for example free = list(c(\"x3 ~ 1\", \"x7 ~ 1\"), \"visual =~ x3\"), or a table with such ",
      "vectors in the column `parameter`."
    ))
  }
  group <- lapply(group, function(x) if (is.null(x)) NA else if (is.factor(x)) as.character(x) else x)
  ok <- vapply(group, function(x) {
    identical(is.na(x), TRUE) || ((is.character(x) || is.numeric(x)) && length(x) > 0L && !anyNA(x))
  }, logical(1))
  if (!all(ok)) {
    rlang::abort("The column `group` of `free` must contain labels or numbers of groups, or NA for all groups.")
  }
  parts <- Map(function(release, par, group) {
    cbind(expand.grid(par = gsub("\\s+", "", par), group = as.character(group), stringsAsFactors = FALSE),
          release = release, number = is.numeric(group))
  }, release, par, group)
  list(names = given, parts = do.call(rbind, parts))
}

#' Numbers of the groups in the column `group` of `free`
#' @param group,number Columns of `parts`, see `.ct_check_free()`.
#' @param labels Labels of the groups of the model; one empty label for a single group.
#' @return Integer vector, `NA` for all groups.
#' @keywords internal
#' @noRd
.ct_free_groups <- function(group, number, labels) {
  given <- !is.na(group)
  if (!any(given)) return(rep(NA_integer_, length(group)))
  if (length(labels) == 1L) {
    rlang::abort("`free` names groups, but the model has only one. Leave out the column `group`.")
  }
  gid <- match(group, labels)
  # a number is the position of the group, unless the labels are numbers themselves
  if (anyNA(suppressWarnings(as.numeric(labels)))) {
    gid[number] <- match(group[number], seq_along(labels))
  }
  unknown <- given & is.na(gid)
  if (any(unknown)) {
    rlang::abort(paste0("`free` has groups that are not in the model: ", .ct_list(unique(group[unknown])),
                        ". Groups of the model: ", .ct_list(labels, 10L), "."))
  }
  gid
}

#' Releases that the user defines
#' @param free List from `.ct_check_free()`.
#' @param sets `sets` from `.ct_sets()`.
#' @param pt Parameter table.
#' @param labels Labels of the groups, see `.ct_free_groups()`.
#' @return Named list of releases as from `.ct_release()`, but over all sets that a release touches. The
#'   names are those of `free`, otherwise the parameters, with the groups if they were given. Each release also
#'   has `set` (number of the set of each member in `rows`), `named` and `asked`, see `.ct_tests()`.
#' @keywords internal
#' @noRd
.ct_releases <- function(free, sets, pt, labels) {
  parts <- free$parts
  gid   <- .ct_free_groups(parts$group, parts$number, labels)
  rows  <- unlist(lapply(sets, `[[`, "rows"))
  known <- data.frame(row = rows, par = paste0(pt$lhs, pt$op, pt$rhs)[rows], gid = pt$group[rows],
                      set = rep(seq_along(sets), lengths(lapply(sets, `[[`, "rows"))))
  # A covariance has two names
  name <- c(known$par, ifelse(pt$op == "~~", paste0(pt$rhs, pt$op, pt$lhs), NA)[rows])
  par  <- rep(known$par, 2L)[match(parts$par, name)]
  where <- function(gid) ifelse(is.na(gid), "", paste0(".", labels[gid]))
  if (anyNA(par)) {
    rlang::abort(paste0(
      "`free` has parameters that the model does not hold equal: ", .ct_list(unique(parts$par[is.na(par)])),
      ". Parameters that can be released: ", .ct_list(unique(known$par), 10L), "."
    ))
  }
  members <- lapply(seq_along(par), function(i) {
    which(known$par == par[i] & (is.na(gid[i]) | known$gid == gid[i]))
  })
  label   <- paste0(par, where(gid))
  missing <- lengths(members) == 0L
  if (any(missing)) {
    rlang::abort(paste0("`free` has parameters that the model does not hold equal in the named group: ",
                        .ct_list(unique(label[missing])), "."))
  }

  row   <- known$row[match(par, known$par)]
  asked <- data.frame(lhs = pt$lhs[row], op = pt$op[row], rhs = pt$rhs[row], group = labels[gid])
  key   <- paste(parts$release, label)
  out <- lapply(seq_along(free$names), function(k) {
    picked <- unique(unlist(members[parts$release == k]))
    # the sets in the order given by the user
    one <- lapply(unique(known$set[picked]), function(s) {
      .ct_release(sets[[s]]$rows, sets[[s]]$con, released = known$row[picked[known$set[picked] == s]])
    })
    join <- function(what, by = c) do.call(by, lapply(one, `[[`, what))
    list(rows = join("rows"), con = join("con"), released = join("released"), out = join("out"),
         stay = join("stay", rbind), lost = join("lost", rbind), df = sum(join("df")),
         set = rep(seq_along(one), lengths(lapply(one, `[[`, "rows"))),
         named = free$names[k] != "", asked = asked[parts$release == k & !duplicated(key), ])
  })
  auto <- vapply(seq_along(out), function(k) {
    paste(unique(label[parts$release == k]), collapse = " + ")
  }, character(1))
  stats::setNames(out, ifelse(free$names == "", auto, free$names))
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

#' Score test and expected values of every release
#'
#' Each element of `sets` is released alone: `release` of `lavaan::lavTestScore()` gets all its
#' constraints, so the test is joint and the expected parameter values belong to this release only.
#' If some members of a set stay equal, lavaan first gets the constraints in another form, see
#' `.ct_rewritten()`.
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
#' @param pt Its parameter table.
#' @param sets List of releases from `.ct_sets()` or `.ct_releases()`.
#' @param jac Derivatives of all constraints.
#' @return A list: `status` of each release, `x2`, `scaled` (is `x2` the scaled statistic?) and `epv`
#'   (list with one vector per release, `NULL` without a test). The status is `"ok"`, `"implied"` (the
#'   other constraints still imply an equality of the set), `"unidentified"` or `"inaccurate"`.
#' @keywords internal
#' @noRd
.ct_scores <- function(fit, pt, sets, jac) {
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

  free  <- which(pt$free > 0L)
  jac_of <- function(pairs) .ct_pairs_jac(matrix(match(pairs, free), ncol = 2L), length(free))
  out <- list(status = rep("ok", length(sets)), x2 = rep(NA_real_, length(sets)),
              scaled = FALSE, epv = vector("list", length(sets)))
  for (i in seq_along(sets)) {
    set  <- sets[[i]]
    left <- rbind(jac[-set$con, , drop = FALSE], jac_of(set$stay))
    rest <- .ct_released(left, score, info, n)
    if (full[["rank"]] - rest[["rank"]] < set$df) {
      out$status[i] <- "implied"
      next
    }
    if (rest[["flat"]] > full[["flat"]]) {
      out$status[i] <- "unidentified"
      next
    }
    if (nrow(set$stay) == 0L) {
      model    <- fit
      released <- set$con
    } else {
      model    <- .ct_rewritten(fit, pt, rbind(left, jac_of(set$lost)))
      released <- nrow(left) + seq_len(set$df)
    }
    res <- lavaan::lavTestScore(model, release = released, univariate = FALSE, epc = TRUE,
                                standardized = FALSE)
    x2 <- stats::setNames(res$test$X2, res$test$test)
    if (!isTRUE(abs(x2[["score"]] - rest[["x2"]]) <= 0.001 * max(1, rest[["x2"]]))) {
      out$status[i] <- "inaccurate"
      next
    }
    out$scaled <- "score.scaled" %in% names(x2)
    out$x2[i] <- if (out$scaled) x2[["score.scaled"]] * set$df / length(released) else x2[["score"]]
    # `epc` has the rows of the parameter table without constraints and defined parameters
    rows <- match(set$rows, which(!pt$op %in% c("==", ":=")))
    out$epv[[i]] <- res$epc$epv[rows]
  }
  out
}

#' The same fitted model with its constraints in another form
#'
#' lavaan ties all members of a set to the first one, a == b and a == c. No row of these can be dropped
#' to release a and keep b == c. With b == c and b == a the model is the same, and the release
#' of a is one row. Estimates, scores and information do not depend on the form of the constraints, so
#' the fit is not computed again; only what `lavaan::lavTestScore()` reads is replaced: the
#' matrix of the derivatives and one row `==` per constraint in the parameter table. Names in these
#' rows are only used in printed output. `.ct_scores()` compares the statistic with its own one, so
#' a version of lavaan that reads something else would be noticed.
#' @param fit A fitted lavaan object.
#' @param pt Its parameter table.
#' @param jac Derivatives of the constraints in the new form.
#' @keywords internal
#' @noRd
.ct_rewritten <- function(fit, pt, jac) {
  keep <- which(pt$op != "==")
  new  <- pt[c(keep, rep(keep[1L], nrow(jac))), , drop = FALSE]
  row  <- length(keep) + seq_len(nrow(jac))
  new$op[row] <- "=="
  new[row, c("lhs", "rhs", "label", "plabel")] <- ""
  new[row, c("free", "block", "group")] <- 0L
  new$id <- seq_len(nrow(new))
  fit@ParTable <- as.list(new)
  fit@Model@ceq.JAC <- jac
  fit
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
#' * With rows `==`, those of the sets are replaced by the equalities that stay. With `ceq.simple = TRUE`
#'   equal parameters share a number in `free` instead; those that leave a set get an own number, and
#'   the numbers are again those of lavaan, 1, 2, ... in the order of the rows.
#' * A label stays with the first parameter that has it. `lavaan::lavaan()` does not derive equalities
#'   from labels of a parameter table, but other constraints such as `b == 2*a` need the label, and
#'   lavaan takes it for the first parameter, as in the score test.
#' * The estimates stay in the table, because lavaan then starts from them.
#' @param pt Parameter table of the fit.
#' @param set A release, see `.ct_release()`.
#' @keywords internal
#' @noRd
.ct_released_table <- function(pt, set) {
  pt$label[set$rows[duplicated(pt$label[set$rows])]] <- ""
  pt$se <- NULL
  eq <- which(pt$op == "==")
  if (length(eq) > 0L) {
    # there are always more rows of the sets than equalities that stay
    old  <- eq[set$con]
    used <- old[seq_len(nrow(set$stay))]
    pt$lhs[used] <- pt$plabel[set$stay[, 1L]]
    pt$rhs[used] <- pt$plabel[set$stay[, 2L]]
    return(pt[-setdiff(old, used), , drop = FALSE])
  }
  id <- pt$free
  id[set$out] <- max(id) + seq_along(set$out)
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
#' @param set A release, see `.ct_release()`.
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
#' @return A list: `x2`, `df` and `p`, vectors, and `est`, a list with the estimates of the released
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
  list(x2 = value(1L), df = value(2L), p = value(3L), est = lapply(refits, function(r) {
    if (is.null(r$est)) NA_real_ else r$est
  }))
}
