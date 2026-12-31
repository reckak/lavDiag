#' Tests of equality constraints
#'
#' Tests every set of parameters that the model holds equal, for example the loadings and
#' intercepts of a multi-group model with `group.equal`, or parameters with the same label. For
#' each set the function returns the score test of releasing it, a p-value corrected for multiple
#' testing, and the values that the parameters are expected to have after the release. `free` tests
#' releases of your choice, also of several sets together. By default the model is not fitted again;
#' `refit = TRUE` also fits the released models. [modification_indices()] does not list these
#' parameters.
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
#' @param free `NULL` (default) for one test per set, or the releases to test instead. A release has
#'   one joint test and one row in the result; `free` cannot be combined with `op`. Parameters are
#'   written in lavaan syntax.
#'
#'   * **Vector or list**, to release parameters in all groups. Each vector of a list is one release:
#'     `free = list(c("x3 ~ 1", "x7 ~ 1"), "visual =~ x3")` gives two rows. A vector that is not in a list is
#'     one release.
#'   * **Data frame**, also to release parameters in some groups only. Each row is one release. The column
#'     `parameter` contains one parameter or, in a list column, a vector. The optional column `group`
#'     contains labels or numbers of groups, one or a vector, or `NA` for all groups; all parameters of
#'     the row are released in all its groups. A number is the position of the group in the model, but
#'     a label if the labels are numbers. The optional column `release` names the releases; rows with
#'     the same name are one joint release. [tibble::tribble()] is a clear way to write such a table.
#'
#'   Every released parameter gets its own value in every group in which it is released. The other
#'   members of its set stay equal to each other. With two groups, releasing a parameter in one group is
#'   therefore the same as releasing it in both.
#' @param refit `TRUE` or `FALSE` (default). `TRUE` also fits the model of each row without its
#'   equalities and compares it with `fit`; see the section "Refitting the model".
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
#' For some sets there is no meaningful score test. `x2`, `p_value`, `p_adjusted` and `epv` are then
#' `NA`, the set does not count in the correction, and a warning names it and the reason. The same holds
#' for a release given in `free`:
#'
#' * **The model without the equalities is not identified.** One example is a factor of which only
#'   one intercept is still equal across the groups while its mean is free: this equality only
#'   defines the mean. Another one is a model for ordinal items with three
#'   categories that holds only the thresholds equal: it is equivalent to the model without
#'   these equalities. Sets that can be released one at a time can be unidentified together, for
#'   example all intercepts of a factor whose mean is free.
#' * **Other constraints still imply the equality**, so that a release changes nothing.
#' * **lavaan computes the statistic inaccurately.** This can happen if the variables have very
#'   different scales. Bring them to similar scales and fit the model again, or use `refit = TRUE`.
#'
#' @section Refitting the model:
#' The score test predicts from the fitted model what a release would change. `refit = TRUE` shows what
#' it does change: for each row the model is fitted without the equalities of this row, with
#' everything else as in `fit`, and compared with `fit` by the chi-square difference test
#' ([lavaan::lavTestLRT()]). If the release changes the parameters little, both tests agree. Otherwise
#' trust the refitted model. With three random groups of the Holzinger-Swineford data, for example, the
#' score statistic of the loading `speed=~x9` was 3.19 and the chi-square difference 8.62.
#'
#' * This takes longer, because lavaan fits one model per row. Use `op` or `free` to refit only the
#'   releases that you are interested in. The bootstrap is not repeated.
#' * Rows without a score test are not refitted if the released model is not identified or if other
#'   constraints still imply the equality. They are refitted if only the score test is inaccurate.
#' * If lavaan reports an error or does not converge, the columns of the refit are `NA`, with a warning. Other
#'   warnings of lavaan, for example about negative variances, are passed on with the names of the
#'   releases; look at such a model before you use its test.
#' * For fits with the scaled tests of the estimators `"MLR"` and `"MLM"` the difference test uses the method
#'   `"satorra.2000"`, so `x2_refit` differs from the result of `lavTestLRT(fit1, fit2)` and is the same
#'   as that of `lavTestLRT(fit1, fit2, method = "satorra.2000")`. The scaling factor of lavaan's default
#'   method, `"satorra.bentler.2001"`, can be far too small or negative. In simulations with heavy-tailed
#'   data the default rejected too many correct models. lavaan cannot compute `"satorra.2000"` for fits with
#'   both a cluster variable and sampling weights; the test is then `NA`, with a warning. [compare_fit()]
#'   uses the same method.
#' * For ULS and DWLS the difference test needs a scaled test of the fit. Without one, only `est_refit`
#'   is returned.
#' * With the estimator `"PML"` lavaan estimates the degrees of freedom of the difference test, so `p_refit`
#'   does not follow from `x2_refit` and `df`.
#' * Refitting does not make the tests confirmatory. If you choose the releases after you have looked at the
#'   results, the p-values are too small for this choice, because the correction only covers the
#'   rows of the table.
#'
#' @section How to use the results:
#' * **The tests are exploratory.** They show where the data disagree with the equality constraints,
#'   not why. Release one set at a time and fit the model again, because all other tests change.
#' * **The refitted model decides.** `x2` and `epv` extrapolate from the fitted model. If a parameter
#'   changes much after the release, for example a loading of a factor with a weak marker item, both can
#'   be far from the results of the refitted model. `refit = TRUE` returns these results as well.
#' * **A small p-value does not mean a large difference.** Look at `epv` as well.
#' * **The test does not say which group differs.** It is one test for all groups of the set.
#'   `epv` shows where the parameter would be higher or lower. With three or more groups, `free` with the
#'   column `group` tests one group against the others, which stay equal. If you do this after a
#'   look at the overall test, it is a follow-up on the same data and its p-values are too small.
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
#' A tibble with one row per set of equal parameters, or per release in `free`, ordered by increasing
#' p-value of the score test; rows without a p-value are last. Columns:
#'
#' * `lhs`, `op`, `rhs`: the parameter, in lavaan syntax. If a set has different parameters, the
#'   distinct values are separated by commas. With `free`, the column `release` replaces them: the name
#'   of the element of the list, or its parameters, for example `"x3~1 + x7~1"`.
#'   With `free` and named groups, the default name is for example `"x3~1.Pasteur"`.
#' * `groups`: labels of the groups in which the parameter is held equal, with `free` those in which
#'   parameters are released (multi-group models only).
#' * `x2`, `df`: score statistic and its degrees of freedom. With `free`, `df` is the sum over the sets with
#'   released parameters: the number of released parameters, but at most the size of the set minus 1.
#' * `p_value`: p-value of the statistic, not corrected.
#' * `p_adjusted`: p-value corrected for multiple testing by the method `p_adjust`.
#' * `est`: the common estimate of the parameters. With `free` a list column with one vector per
#'   release, because a release can have several common estimates; the names are those of `epv`.
#' * `epv`: list column; for each row a vector with the expected parameter values if only this row were
#'   released. With `free` it has all members of the sets, also those that stay equal. Its names
#'   are the groups, for a set within one group the parameters (`"visual=~x2"`), and for different
#'   parameters in several groups both (`"visual=~x2.Pasteur"`).
#'
#' `refit = TRUE` adds:
#'
#' * `x2_refit`: chi-square difference between `fit` and the refitted model.
#' * `p_refit`, `p_refit_adjusted`: its p-value, not corrected and corrected by the method `p_adjust`
#'   for the number of refitted rows with a test.
#' * `est_refit`: list column with the estimates of the refitted model, in the order of `epv`.
#'
#' @seealso [constraint_plot()] for a plot of the tests or of the expected values, [plot_cfa_mi()] for
#'   both in the path diagram of the model,
#'   [modification_indices()] for parameters that are fixed, [lavaan::lavTestScore()] for tests
#'   of other constraints, [lavaan::lavTestLRT()] and [compare_fit()] to compare models.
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
#' # One joint test of two intercepts, and one of a loading
#' constraint_tests(fit, free = list(c("x3 ~ 1", "x7 ~ 1"), "visual =~ x3"))
#'
#' # Fit the released model as well: chi-square difference and estimates
#' refitted <- constraint_tests(fit, free = "x3 ~ 1", refit = TRUE)
#' refitted
#' refitted$est_refit[[1]]
#'
#' \donttest{
#' # Free the intercept of x3 and test the remaining constraints
#' fit2 <- lavaan::cfa(HS.model, data = lavaan::HolzingerSwineford1939, group = "school",
#'                     group.equal = c("loadings", "intercepts"), group.partial = "x3 ~ 1")
#' constraint_tests(fit2)
#'
#' # Four groups (school and sex): loadings are free in one or two groups and stay equal in the others
#' hs <- lavaan::HolzingerSwineford1939
#' hs$group <- paste(hs$school, hs$sex)
#' fit4 <- lavaan::cfa(HS.model, data = hs, group = "group", group.equal = "loadings")
#' by_group <- constraint_tests(fit4, free = tibble::tribble(
#'   ~release,    ~parameter,                         ~group,
#'   "one group", "speed =~ x9",                      "Pasteur 1",
#'   "Pasteur",   c("textual =~ x5", "speed =~ x9"),  c("Pasteur 1", "Pasteur 2")
#' ))
#' by_group
#' by_group$epv
#'
#' # Equal loadings within one group
#' fit3 <- lavaan::cfa("visual =~ x1 + a*x2 + a*x3
#'                      textual =~ x4 + x5 + x6", data = lavaan::HolzingerSwineford1939)
#' constraint_tests(fit3)$epv
#' }
#'
#' @export
constraint_tests <- function(fit, op = NULL, p_adjust = "holm", free = NULL, refit = FALSE) {
  .ct_tests(fit, op, p_adjust, free, refit)$table
}

#' The table of constraint_tests() with what constraint_plot() needs besides
#' @inheritParams constraint_tests
#' @param call Environment of the exported function, which the error messages name.
#' @return A list. `table` is the result of [constraint_tests()]. The other elements are in the order of its
#'   rows:
#'   * `members`: list of data frames, one row per value in `epv`: `lhs`, `op`, `rhs`, `group` (label, `""`
#'     in a single group), `set` (number of the set within the release), `released` and `stays_equal`
#'     (is the parameter still equal to another one after the release?);
#'   * `asked`, only with `free`: list of data frames with the parameters as the user gave them: `lhs`, `op`,
#'     `rhs` and `group` (`NA` for all groups);
#'   * `named`: did the user name the release?
#'   * `df_refit`: degrees of freedom of the difference test, `NA` without one;
#'
#'   and `scaled`, two logical values: are the score statistics (`score`) and the chi-square differences
#'   (`refit`) scaled?
#' @keywords internal
#' @noRd
.ct_tests <- function(fit, op, p_adjust, free, refit, call = rlang::caller_env()) {
  .assert_lavaan_fit(fit)
  .mi_check_op(op)
  p_adjust <- match.arg(p_adjust, stats::p.adjust.methods)
  free <- .ct_check_free(free, op)
  if (!isTRUE(refit) && !isFALSE(refit)) rlang::abort("`refit` must be TRUE or FALSE.", call = call)

  pt <- as.data.frame(lavaan::parTable(fit))
  .ct_check_fit(fit, pt)
  free_rows <- which(pt$free > 0L)
  con <- .ct_constraints(fit, pt, free_rows)
  if (length(con$lhs) == 0L) {
    rlang::abort(paste0(
      "The model has no equality constraints to test. Parameters are held equal by `group.equal` ",
      "in multi-group models or by equal labels, for example \"f =~ a*x1 + a*x2\"."
    ), call = call)
  }

  found <- .ct_sets(con, pt, free_rows)
  sets  <- found$sets
  n_groups <- lavaan::lavInspect(fit, "ngroups")
  par   <- paste0(pt$lhs, pt$op, pt$rhs)
  group_labels <- if (n_groups > 1L) lavaan::lavInspect(fit, "group.label") else ""
  group <- group_labels[pmax(pt$group, 1L)]

  if (length(found$other) > 0L) {
    # lavaan's own labels (.p2.) say nothing to the user
    first <- paste(con$lhs, "==", con$rhs)[found$other[1L]]
    for (i in free_rows) {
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
      rlang::abort(paste0("The model has no equal parameters to test. ", text, see), call = call)
    }
    rlang::warn(paste0(text, "The table does not contain ",
                       if (n_other == 1L) "it, and it stays" else "them, and they stay",
                       " in place in all tests. ", see))
  }

  # One element of `sets` per row of the table: the release of a set, or one given by the user
  if (!is.null(free)) {
    sets  <- .ct_releases(free, sets, pt, group_labels)
    label <- names(sets)
    sets  <- unname(sets)
  } else if (!is.null(op)) {
    sets <- Filter(function(set) any(pt$op[set$rows] %in% op), sets)
  }
  members <- lapply(sets, `[[`, "rows")
  join <- function(x) {
    vapply(sets, function(set) paste(unique(x[sort(set$released)]), collapse = ", "), character(1))
  }
  common <- lapply(members, function(i) stats::setNames(pt$est[i], .ct_epv_names(par[i], group[i])))
  out <- tibble::tibble(
    lhs = join(pt$lhs), op = join(pt$op), rhs = join(pt$rhs), groups = join(group),
    x2 = rep(NA_real_, length(sets)), df = vapply(sets, `[[`, integer(1), "df"),
    p_value = NA_real_, p_adjusted = NA_real_,
    est = vapply(common, function(x) x[[1L]], numeric(1)),
    epv = lapply(common, function(x) replace(x, seq_along(x), NA_real_))
  )
  if (is.null(free)) {
    label <- vapply(members, function(i) {
      paste0(paste(unique(par[i]), collapse = ", "),
             if (n_groups > 1L) paste0(" (", paste(unique(group[i]), collapse = ", "), ")"))
    }, character(1))
  } else {
    out$est <- common
    out[c("lhs", "op", "rhs")] <- NULL
    out <- tibble::add_column(out, release = label, .before = 1L)
  }

  status <- character()
  if (length(sets) > 0L) {
    scores <- .ct_warn_once(.ct_scores(fit, pt, sets, con$jac))
    status <- scores$status
    out$x2 <- scores$x2
    for (i in which(status == "ok")) out$epv[[i]][] <- scores$epv[[i]]
    .ct_warn_untested(status, label, refit)
  }
  again <- which(refit & !status %in% c("implied", "unidentified"))

  # Same distinction as in modification_indices(). The difference test needs a scaled test, the
  # score statistic is also scaled for robust standard errors.
  not_chisq <- c(any(status == "ok") && .score_not_chisq(fit, scores$scaled),
                 length(again) > 0L && .score_not_chisq(fit, .cf_test_name(fit) != "standard"))
  if (not_chisq[1L]) out$x2[] <- NA_real_
  if (any(not_chisq)) .ct_warn_not_chisq(fit, not_chisq[1L], not_chisq[2L])

  out$p_value    <- stats::pchisq(out$x2, df = out$df, lower.tail = FALSE)
  out$p_adjusted <- stats::p.adjust(out$p_value, method = p_adjust)
  if (refit) {
    out[c("x2_refit", "p_refit", "p_refit_adjusted")] <- NA_real_
    out$est_refit <- lapply(common, function(x) replace(x, seq_along(x), NA_real_))
    refits <- .ct_warn_once(.ct_refits(fit, pt, sets[again], label[again], test = !not_chisq[2L]))
    out$x2_refit[again] <- refits$x2
    out$p_refit[again]  <- refits$p
    for (i in seq_along(again)) out$est_refit[[again[i]]][] <- refits$est[[i]]
    out$p_refit_adjusted <- stats::p.adjust(out$p_refit, method = p_adjust)
  }
  if (n_groups == 1L) out$groups <- NULL

  o <- order(out$p_value, -out$x2)
  df_refit <- rep(NA_real_, length(sets))
  if (refit) df_refit[again] <- refits$df
  list(
    table    = out[o, ],
    members  = lapply(sets[o], .ct_members, pt = pt, group = group),
    asked    = if (!is.null(free)) lapply(sets[o], `[[`, "asked"),
    named    = !is.null(free) & vapply(sets[o], function(set) isTRUE(set$named), logical(1)),
    df_refit = df_refit[o],
    scaled   = c(score = length(sets) > 0L && scores$scaled, refit = .cf_test_name(fit) != "standard")
  )
}
