#' Tests of equality constraints
#'
#' Tests every set of parameters that the model holds equal, for example the loadings and
#' intercepts of a multi-group model with `group.equal`, or parameters with the same label. For
#' each set the function returns the score test of releasing it, a p-value corrected for multiple
#' testing, and the values that the parameters are expected to have after the release. The model is
#' not fitted again. [modification_indices()] does not list these parameters.
#'
#' @param fit A fitted `lavaan` object with one or several groups and at least one pair of equal
#'   parameters. Not supported are multilevel models, models fitted with [lavaan::sam()], models with
#'   `efa()` blocks and models with inequality constraints.
#' @param op Character vector of the operators to return, or `NULL` (default) for all: `"=~"`
#'   (loadings), `"~~"` (variances and covariances), `"~"` (regressions), `"~1"` (intercepts and means),
#'   `"|"` (thresholds) and `"~*~"` (response scales). A set of different parameters is returned
#'   if one of them has such an operator. The p-values are corrected for the number of rows that are
#'   returned, so choose `op` before you look at the results.
#' @param p_adjust Character; the correction of the p-values for multiple testing in the column
#'   `p_adjusted`, one of the methods of [stats::p.adjust()]: `"holm"` (default), `"hochberg"`,
#'   `"hommel"`, `"bonferroni"`, `"BH"`, `"BY"`, `"fdr"` (the same as `"BH"`) or `"none"`. There is one
#'   correction for the whole table, because the constraints link the groups.
#'
#' @section What is tested:
#' `x2` is approximately the decrease of the chi-square statistic if the parameters of this set
#' were free and all other constraints stayed in place. Its degrees of freedom `df` are the number of
#' parameters in the set minus 1. The numbers come from [lavaan::lavTestScore()], but its default
#' output answers other questions:
#'
#' * With three or more groups, the univariate tests of [lavaan::lavTestScore()] release one equality
#'   at a time, each between the first group and one other group. They depend on which group comes
#'   first. Here all equalities of a set are released together.
#' * With `epc = TRUE`, [lavaan::lavTestScore()] by default returns the values that are expected if
#'   all constraints of the model were released. Here `epv` belongs to the release of one set.
#'
#' If lavaan returns a scaled statistic (`score.scaled`), `x2` is the scaled one, as in
#' [modification_indices()]. lavaan returns it for fits with robust standard errors or a scaled test
#' statistic, for example with the estimators `"MLR"` and `"WLSMV"`. With plain ML the p-values
#' assume normal data. For the estimators ULS and DWLS without robust standard errors or a
#' scaled test, the statistic does not have a chi-square distribution. `x2`, `p_value` and `p_adjusted`
#' are then `NA`, with a warning.
#'
#' Only equalities of two parameters are tested. Other constraints, such as `a == 2*b`, `a + b == 1`
#' or those of `effect.coding`, stay in place in all tests. The table does not contain them, and a
#' warning says how many there are.
#'
#' @section Sets without a test:
#' For some sets there is no meaningful test. `x2`, `p_value`, `p_adjusted` and `epv` are then `NA`,
#' the set does not count in the correction, and a warning names it and the reason:
#'
#' * **The model without the equalities is not identified.** One example is a factor of which only
#'   one intercept is still equal across the groups while its mean is free: this equality only
#'   defines the mean. Another one is a model for ordinal items with three
#'   categories that holds only the thresholds equal: it is equivalent to the model without
#'   these equalities.
#' * **Other constraints still imply the equality**, so that a release changes nothing.
#' * **lavaan computes the statistic inaccurately.** This can happen if the variables have very
#'   different scales. Bring them to similar scales and fit the model again.
#'
#' @section How to use the results:
#' * **The tests are exploratory.** They show where the data disagree with the equality constraints,
#'   not why. Release one set at a time and fit the model again, because all other tests change.
#' * **The refitted model decides.** `x2` and `epv` extrapolate from the fitted model. If a parameter
#'   changes much after the release, for example a loading of a factor with a weak marker item, both can
#'   be far from the results of the refitted model. Compare the two models with [lavaan::lavTestLRT()].
#' * **A small p-value does not mean a large difference.** Look at `epv` as well.
#' * **The test does not say which group differs.** It is one test for all groups of the set.
#'   `epv` shows where the parameter would be higher or lower.
#' * **Marker loadings are not tested.** A loading that is fixed to 1 in every group is no equality
#'   constraint. If this loading differs between the groups, the other loadings of the factor can
#'   show the difference instead. `std.lv = TRUE` in lavaan makes all loadings free.
#' * **Test the loadings before you hold the intercepts equal.** If the intercepts are held
#'   equal as well, the test of a loading depends on which group has its latent mean fixed to zero
#'   (in lavaan the first one). This is a property of the released model, so a likelihood ratio test
#'   depends on it too.
#' * **Different releases can fit equally well.** Sets with the same statistic can be such a case,
#'   and the data cannot choose between them.
#'
#' @return
#' A tibble with one row per set of equal parameters, ordered by increasing p-value; sets without a
#' p-value are last. Columns:
#'
#' * `lhs`, `op`, `rhs`: the parameter, in lavaan syntax. If a set has different parameters, the
#'   distinct values are separated by commas.
#' * `groups`: labels of the groups in which the parameter is held equal (multi-group models only).
#' * `x2`, `df`: score statistic and its degrees of freedom.
#' * `p_value`: p-value of the statistic, not corrected.
#' * `p_adjusted`: p-value corrected for multiple testing by the method `p_adjust`.
#' * `est`: the common estimate of the parameters.
#' * `epv`: list column; for each set a vector with the expected parameter values if only this set
#'   were released. Its names are the groups, for a set within one group the parameters
#'   (`"visual=~x2"`), and for different parameters in several groups both (`"visual=~x2.Pasteur"`).
#'
#' @seealso [modification_indices()] for parameters that are fixed, [lavaan::lavTestScore()] for tests
#'   of other constraints and of several sets at once, [lavaan::lavTestLRT()] to compare the
#'   refitted models.
#'
#' @examples
#' HS.model <- '
#'   visual  =~ x1 + x2 + x3
#'   textual =~ x4 + x5 + x6
#'   speed   =~ x7 + x8 + x9
#' '
#' fit <- lavaan::cfa(HS.model, data = lavaan::HolzingerSwineford1939, group = "school",
#'                    group.equal = c("loadings", "intercepts"))
#' tests <- constraint_tests(fit)
#' tests
#'
#' # The first set: the intercept of x3. Its expected values in the two schools if it were free
#' tests$epv[[1]]
#'
#' # Free this intercept and test the remaining constraints
#' fit2 <- lavaan::cfa(HS.model, data = lavaan::HolzingerSwineford1939, group = "school",
#'                     group.equal = c("loadings", "intercepts"), group.partial = "x3 ~ 1")
#' constraint_tests(fit2)
#'
#' # Equal loadings within one group
#' fit3 <- lavaan::cfa("visual =~ x1 + a*x2 + a*x3
#'                      textual =~ x4 + x5 + x6", data = lavaan::HolzingerSwineford1939)
#' constraint_tests(fit3)$epv
#'
#' @export
constraint_tests <- function(fit, op = NULL, p_adjust = "holm") {

  .assert_lavaan_fit(fit)
  .mi_check_op(op)
  p_adjust <- match.arg(p_adjust, stats::p.adjust.methods)

  pt <- as.data.frame(lavaan::parTable(fit))
  .ct_check_fit(fit, pt)
  free <- which(pt$free > 0L)
  con  <- .ct_constraints(fit, pt, free)
  if (length(con$lhs) == 0L) {
    rlang::abort(paste0(
      "The model has no equality constraints to test. Parameters are held equal by `group.equal` ",
      "in multi-group models or by equal labels, for example \"f =~ a*x1 + a*x2\"."
    ))
  }

  found <- .ct_sets(con, pt, free)
  sets  <- found$sets
  n_groups <- lavaan::lavInspect(fit, "ngroups")
  par   <- paste0(pt$lhs, pt$op, pt$rhs)
  group <- if (n_groups > 1L) lavaan::lavInspect(fit, "group.label")[pmax(pt$group, 1L)] else
    rep("", nrow(pt))

  if (length(found$other) > 0L) {
    # lavaan's own labels (.p2.) say nothing to the user
    first <- paste(con$lhs, "==", con$rhs)[found$other[1L]]
    for (i in free) {
      name  <- if (n_groups > 1L) paste0(par[i], ".", group[i]) else par[i]
      first <- gsub(pt$plabel[i], name, first, fixed = TRUE)
    }
    n_other <- length(found$other)
    text <- paste0(
      n_other, if (n_other == 1L) " constraint is" else " constraints are",
      " not of the form \"one parameter == another parameter\"",
      if (n_other == 1L) ": " else ", the first one: ", first, ". "
    )
    see <- "See lavaan::lavTestScore() for a test."
    if (length(sets) == 0L) {
      rlang::abort(paste0("The model has no equal parameters to test. ", text, see))
    }
    rlang::warn(paste0(text, "The table does not contain ",
                       if (n_other == 1L) "it, and it stays" else "them, and they stay",
                       " in place in all tests. ", see))
  }

  if (!is.null(op)) {
    sets <- Filter(function(set) any(pt$op[set$rows] %in% op), sets)
  }
  members <- lapply(sets, `[[`, "rows")
  join <- function(x) vapply(members, function(i) paste(unique(x[i]), collapse = ", "), character(1))
  out <- tibble::tibble(
    lhs = join(pt$lhs), op = join(pt$op), rhs = join(pt$rhs), groups = join(group),
    x2 = rep(NA_real_, length(sets)), df = lengths(members) - 1L,
    p_value = NA_real_, p_adjusted = NA_real_,
    est = vapply(members, function(i) pt$est[i[1L]], numeric(1)),
    epv = lapply(members, function(i) {
      stats::setNames(rep(NA_real_, length(i)), .ct_epv_names(par[i], group[i]))
    })
  )

  if (length(sets) > 0L) {
    scores <- .ct_warn_once(.ct_scores(fit, sets, con$jac))
    out$x2 <- scores$x2
    for (i in which(scores$status == "ok")) out$epv[[i]][] <- scores$epv[[i]]
    .ct_warn_untested(scores$status, vapply(members, function(i) {
      paste0(paste(unique(par[i]), collapse = ", "),
             if (n_groups > 1L) paste0(" (", paste(unique(group[i]), collapse = ", "), ")"))
    }, character(1)))

    # Same distinction as in modification_indices()
    if (any(scores$status == "ok") && .score_not_chisq(fit, scores$scaled)) {
      out$x2[] <- NA_real_
      .warn_score_not_chisq(fit, "score statistics", "`x2`, `p_value` and `p_adjusted`")
    }
  }

  out$p_value    <- stats::pchisq(out$x2, df = out$df, lower.tail = FALSE)
  out$p_adjusted <- stats::p.adjust(out$p_value, method = p_adjust)
  if (n_groups == 1L) out$groups <- NULL
  out[order(out$p_value, -out$x2), ]
}
