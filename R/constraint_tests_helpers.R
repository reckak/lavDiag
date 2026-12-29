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
#' @return A list: `sets`, a list with one element per set, each a list of `rows` (rows of `pt`)
#'   and `con` (numbers of the constraints), in the order of the parameter table; and `other`,
#'   the numbers of the constraints that are no simple equalities.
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
    list(rows = free[set == s], con = which(simple)[con_set == s])
  })
  list(sets = sets, other = which(!simple))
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

#' Evaluate an expression and pass on each different warning once
#' @keywords internal
#' @noRd
.ct_warn_once <- function(expr) {
  seen <- character()
  withCallingHandlers(expr, warning = function(w) {
    msg <- conditionMessage(w)
    if (msg %in% seen) invokeRestart("muffleWarning")
    seen <<- c(seen, msg)
  })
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
#' Each set is released alone: `release` of `lavaan::lavTestScore()` gets all its constraints, so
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
#' @param sets List of sets from `.ct_sets()`.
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
    df   <- length(sets[[i]]$rows) - 1L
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
#' @keywords internal
#' @noRd
.ct_warn_untested <- function(status, label) {
  why <- c(
    unidentified = "the model without these equalities is not identified",
    implied      = "other constraints of the model still imply these equalities",
    inaccurate   = paste("lavaan::lavTestScore() is not accurate for this fit. Bring the variables",
                         "to similar scales and fit the model again")
  )
  for (s in intersect(names(why), status)) {
    rlang::warn(paste0(
      "No test for ", .ct_list(label[status == s]), ": ", why[[s]],
      ". `x2`, `p_value`, `p_adjusted` and `epv` are NA there."
    ))
  }
}
