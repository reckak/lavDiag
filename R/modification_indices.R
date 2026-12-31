#' Modification indices with p-values, power and a decision
#'
#' Returns the modification indices and expected parameter changes (EPC) of
#' [lavaan::modindices()] as a tibble and adds what lavaan does not report:
#' p-values, p-values corrected for multiple testing, and standard errors and
#' confidence limits of the EPC. It also adds the power of each test and the
#' decision that Saris, Satorra and van der Veld (2009) derive from significance,
#' power and the size of the EPC.
#'
#' @param fit A fitted `lavaan` object with one or several groups. Multilevel
#'   models are not supported.
#' @param op Character vector of the operators to return, or `NULL` (default) for
#'   all: `"=~"` (loadings), `"~~"` (covariances), `"~"` (regressions), `"~1"`
#'   (intercepts and means), `"|"` (thresholds) and `"~*~"` (response scales). The
#'   p-values are corrected for the number of rows that are returned, so choose
#'   `op` before you look at the results.
#' @param p_adjust Character; the correction of the p-values for multiple testing
#'   in the column `p_adjusted`, one of the methods of [stats::p.adjust()]: `"holm"`
#'   (default), `"hochberg"`, `"hommel"`, `"bonferroni"`, `"BH"`, `"BY"`, `"fdr"`
#'   (the same as `"BH"`) or `"none"`. In multi-group models each group is
#'   corrected separately.
#' @param level Confidence level of the limits of the EPC, a number between 0 and 1.
#' @param alpha Significance level of the tests behind `power` and `decision`, a number
#'   between 0 and 1 (default `1 - level`). It is separate from `level`, so that a stricter
#'   test does not also widen the confidence limits.
#' @param delta The smallest misspecification that matters, as a standardized
#'   parameter (on the scale of `sepc_all`). Either a vector with operators as
#'   names or one number without a name for all operators. For operators that are
#'   not named, `delta`, `power` and `decision` are `NA`. See *Power and decision*.
#' @param high_power Number between 0 and 1; the power above which a test counts as
#'   powerful.
#'
#' @section Which index is tested:
#' A modification index is the score test of one fixed parameter: approximately the
#' decrease of the chi-square statistic if this parameter were free. If lavaan
#' returns the scaled index `mi.scaled`, all added columns are based on it,
#' otherwise on `mi`. lavaan returns it for fits with robust standard errors or a
#' scaled test statistic, for example with the estimators `"MLR"`, `"MLM"`,
#' `"WLSMV"` and `"ULSMV"`.
#'
#' * `p_value` is the p-value of the index under the chi-square distribution with
#'   one degree of freedom.
#' * `epc_se` is `abs(epc) / sqrt(index)` (Saris et al., 2009, Eq. 7). With the scaled
#'   index this is the robust (sandwich) standard error of the EPC. `epc_lower` and
#'   `epc_upper` are the normal confidence limits (Eq. 8). They are not corrected for
#'   multiple testing.
#' * `lavaan::modindices(power = TRUE)` computes the power from `mi` even if it returns
#'   `mi.scaled`. For robust fits `power` and `decision` therefore differ from
#'   those of lavaan.
#'
#' For the estimators ULS and DWLS without robust standard errors or a scaled test,
#' the index does not have a chi-square distribution. The columns that depend on
#' it are then `NA`, with a warning, and the rows are ordered by `mi`.
#'
#' With plain ML (`estimator = "ML"`), the p-values assume normal data. The same
#' holds for continuous data and `estimator = "ULS"` with its default standard errors,
#' although lavaan returns `mi.scaled` there. With heavy-tailed data the p-values are
#' far too small, and the correction for multiple testing does not repair that. In a
#' simulation with a correct model for eight items, data from a t-distribution with 5
#' degrees of freedom and N = 300, plain ML rejected 18% of the parameters at the level
#' .05, and 49% of the tables had a significant index after the default correction. With
#' `"MLR"` these shares were 5% and 3%. Use a robust estimator for such data.
#'
#' @section Power and decision:
#' A significant index does not mean that the misspecification is large, and an
#' index that is not significant does not mean that there is none: both depend on the
#' power of the test. `power` is the probability that the test of this parameter, at the
#' level `alpha`, detects a misspecification of the size `delta`
#' (Saris et al., 2009, Eqs. 9-11). `decision` combines the two (Table 6, p. 573):
#'
#' | `decision` | Index | Power | Meaning |
#' |---|---|---|---|
#' | `"m"` | significant | low | misspecification |
#' | `"nm"` | not significant | high | no misspecification |
#' | `"epc:m"` | significant | high | misspecification: `abs(sepc_all)` is above `delta` |
#' | `"epc:nm"` | significant | high | no relevant misspecification: `abs(sepc_all)` is not above `delta` |
#' | `"i"` | not significant | low | inconclusive: too little information |
#'
#' * The defaults of `delta`, 0.4 for loadings and 0.1 for regressions and
#'   covariances, and the limit of 0.75 for high power are suggestions of
#'   Saris et al. (2009, pp. 571, 575 and 580), who call them "rather arbitrary".
#'   Choose values that fit your field, before you look at the results.
#' * The decision uses `p_value`, not `p_adjusted`, because `power` is the power of
#'   the uncorrected test. With many parameters, some decisions `"m"` are therefore
#'   expected by chance alone.
#' * The standardization of the EPC is treated as known, as in lavaan.
#' * For variances and response scales (`"~~"` and `"~*~"` with the same variable on both
#'   sides) `delta`, `power` and `decision` are `NA`, because the `sepc.all` of lavaan
#'   is not a standardized change there: for a variance it is the standardized fixed
#'   value with the sign of the EPC. `power` and `decision` are also `NA` if lavaan has no
#'   standardized value, for example for a covariance with an item whose residual variance
#'   is fixed to zero.
#'
#' @section How to use the results:
#' * **Modification indices are exploratory.** They show where the data disagree with
#'   the model, not why. A change of the model needs a substantive reason and a check
#'   on new data.
#' * **Different changes can fit equally well.** Equivalent modifications have the
#'   same index, so the data cannot choose between them (Saris et al., 2009, pp.
#'   573-574).
#' * **The EPC assumes that the rest of the model is approximately correct** (Saris et
#'   al., 2009, p. 574). After every change all indices are different, so change one
#'   parameter at a time.
#' * **The correction covers this one table**, in multi-group models each group
#'   of it. It does not cover a sequence of changes, in which each table depends on the
#'   ones before.
#' * **A small p-value does not mean a large misspecification.** Look at `sepc_all` and
#'   at the confidence limits of the EPC as well.
#' * **Equality constraints** stay in place. The table does not list their release, and
#'   lavaan warns about it; [constraint_tests()] tests it.
#'
#' @return
#' A tibble with one row per fixed parameter that could be freed, ordered by
#' decreasing index (the tested one), in multi-group models within each group. The
#' groups are in the order of the model. Columns:
#'
#' * `lhs`, `op`, `rhs`: the parameter, in lavaan syntax.
#' * `group`: group label (multi-group models only).
#' * `mi`, `mi_scaled`: modification index and scaled modification index (`NA` if
#'   lavaan does not return one).
#' * `epc`: expected change of the parameter if it were free.
#' * `epc_se`, `epc_lower`, `epc_upper`: standard error and confidence limits of `epc`.
#' * `sepc_lv`, `sepc_all`, `sepc_nox`: the EPC standardized by the latent variables, by
#'   all variables, and by all but the exogenous observed variables (see
#'   [lavaan::modindices()]).
#' * `p_value`: p-value of the index, not corrected.
#' * `p_adjusted`: p-value corrected for multiple testing by the method `p_adjust`,
#'   within each group.
#' * `delta`, `power`, `decision`: see *Power and decision*.
#'
#' The columns `mi_scaled`, `sepc_lv`, `sepc_all` and `sepc_nox` are called `mi.scaled`,
#' `sepc.lv`, `sepc.all` and `sepc.nox` in [lavaan::modindices()].
#'
#' `epc_se`, the limits, `power` and `decision` are `NA` for parameters with an index of
#' zero, for example covariances of exogenous covariates; these parameters count as
#' tests in `p_adjusted`. A saturated model gives a table without rows.
#'
#' @references
#' Saris, W. E., Satorra, A., & van der Veld, W. M. (2009). Testing structural
#' equation models or detection of misspecifications? *Structural Equation
#' Modeling, 16*(4), 561-582. \doi{10.1080/10705510903203433}
#'
#' @seealso [modification_plot()] for a plot of the largest indices or changes,
#'   [plot_cfa_mi()] for the path diagram with the indices as additional lines,
#'   [constraint_tests()] for tests of equality constraints, [lavaan::modindices()],
#'   [lavaan::lavTestScore()] for tests of several parameters at once, [resid_cor()] for the
#'   residual correlations.
#'
#' @examples
#' HS.model <- '
#'   visual  =~ x1 + x2 + x3
#'   textual =~ x4 + x5 + x6
#'   speed   =~ x7 + x8 + x9
#' '
#' fit <- lavaan::cfa(HS.model, data = lavaan::HolzingerSwineford1939,
#'                    estimator = "MLR")
#' mi <- modification_indices(fit)
#' mi
#'
#' # Significant after the correction for multiple testing (Holm)
#' mi[mi$p_adjusted < 0.05, c("lhs", "op", "rhs", "sepc_all", "p_adjusted", "decision")]
#'
#' # Cross-loadings only, counting loadings above 0.3 as relevant
#' modification_indices(fit, op = "=~", delta = c("=~" = 0.3))
#'
#' # Multi-group model: the p-values are corrected within each school
#' fit_mg <- lavaan::cfa(HS.model, data = lavaan::HolzingerSwineford1939,
#'                       group = "school")
#' modification_indices(fit_mg)
#'
#' @export
modification_indices <- function(
    fit,
    op = NULL,
    p_adjust = "holm",
    level = 0.95,
    alpha = 1 - level,
    delta = c("=~" = 0.4, "~" = 0.1, "~~" = 0.1),
    high_power = 0.75) {

  .assert_lavaan_fit(fit)
  .mi_check_op(op)
  p_adjust <- match.arg(p_adjust, stats::p.adjust.methods)
  .mi_check_share(level, "level")
  .mi_check_share(alpha, "alpha")
  .mi_check_delta(delta)
  .mi_check_share(high_power, "high_power")

  x <- as.data.frame(lavaan::modindices(fit))
  if (!is.null(op)) x <- x[x$op %in% op, , drop = FALSE]

  scaled <- "mi.scaled" %in% names(x)
  if (!scaled) x$mi.scaled <- rep(NA_real_, nrow(x))
  index <- if (scaled) x$mi.scaled else x$mi

  # Rows: groups in the order of the model, the largest index first
  n_groups <- lavaan::lavInspect(fit, "ngroups")
  gid <- if (n_groups > 1L) as.integer(x$group) else rep(1L, nrow(x))
  o <- order(gid, -index)
  x <- x[o, , drop = FALSE]
  gid <- gid[o]
  index <- index[o]

  if (.score_not_chisq(fit, scaled)) {
    index[] <- NA_real_
    if (nrow(x) > 0L) {
      .warn_score_not_chisq(fit, "modification indices", paste0(
        "`p_value`, `p_adjusted`, `epc_se`, the confidence limits, `power` and `decision`"
      ))
    }
  }

  epc     <- as.numeric(x$epc)
  epc_se  <- .mi_epc_se(epc, index)
  z       <- stats::qnorm((1 + level) / 2)
  p_value <- stats::pchisq(index, df = 1, lower.tail = FALSE)

  # lavaan's sepc.all of a variance is the standardized fixed value with the sign of the EPC,
  # and the one of a response scale is 1 or -1. Neither is a change that `delta` describes.
  delta_row <- if (is.null(names(delta))) rep(delta, nrow(x)) else unname(delta[x$op])
  delta_row[x$lhs == x$rhs] <- NA_real_
  power <- .mi_power(epc, epc_se, x$sepc.all, delta_row, alpha)

  out <- tibble::tibble(
    lhs = as.character(x$lhs), op = as.character(x$op), rhs = as.character(x$rhs),
    mi = as.numeric(x$mi), mi_scaled = as.numeric(x$mi.scaled),
    epc = epc, epc_se = epc_se, epc_lower = epc - z * epc_se, epc_upper = epc + z * epc_se,
    sepc_lv = as.numeric(x$sepc.lv), sepc_all = as.numeric(x$sepc.all),
    sepc_nox = as.numeric(x$sepc.nox),
    p_value = p_value, p_adjusted = .p_adjust_by_group(p_value, gid, p_adjust),
    delta = delta_row, power = power,
    decision = .mi_decision(p_value < alpha, power > high_power, x$sepc.all, delta_row)
  )
  if (n_groups > 1L) {
    out <- dplyr::mutate(out, group = lavaan::lavInspect(fit, "group.label")[gid], .after = "rhs")
  }
  out
}

#' Score statistics without a chi-square distribution
#'
#' The unscaled score statistic of ULS and DWLS has no chi-square distribution. lavaan makes the
#' same distinction for the column `decision` of `lavaan::modindices()`. Shared by
#' `modification_indices()` and `constraint_tests()`.
#' @param fit A fitted lavaan object.
#' @param scaled Did lavaan return a scaled statistic?
#' @param what,columns For the warning: the name of the statistics and of the columns that are `NA`.
#' @keywords internal
#' @noRd
.score_not_chisq <- function(fit, scaled) {
  !scaled && lavaan::lavInspect(fit, "options")$estimator %in% c("ULS", "DWLS")
}

.warn_score_not_chisq <- function(fit, what, columns) {
  rlang::warn(paste0(
    "The ", what, " of this ", lavaan::lavInspect(fit, "options")$estimator, " fit do not have a ",
    "chi-square distribution, because it has neither robust standard errors nor a scaled test. ",
    columns, " are NA. Refit the model with robust standard errors or a scaled test, for example ",
    "with estimator = \"WLSMV\" or \"ULSMV\"."
  ))
}

#' Standard error of the expected parameter change
#'
#' Saris, Satorra & van der Veld (2009, Eq. 7, p. 570). In `lavaan::modindices()`,
#' epc = s / v and mi.scaled = n s^2 / b, with the score s, the information v of the
#' parameter given the free ones, and b = c' B c, the first-order (or Gamma-based) "meat" B in
#' the direction c of the parameter. Hence epc^2 / mi.scaled = b / (n v^2), which is the
#' sandwich variance of the EPC; without scaling, b = v and it is 1 / (n v).
#'
#' An index below the machine precision is numerically zero, for example for covariances of
#' fixed exogenous covariates. lavaan then sets epc = mi, so their ratio is not a standard
#' error.
#' @param epc,index Expected parameter changes and the tested indices.
#' @return Standard errors; `NA` where `epc` or `index` is zero or missing.
#' @keywords internal
#' @noRd
.mi_epc_se <- function(epc, index) {
  ok <- !is.na(epc) & !is.na(index) & epc != 0 & index > .Machine$double.eps
  se <- rep(NA_real_, length(epc))
  se[ok] <- abs(epc[ok]) / sqrt(index[ok])
  se
}

#' Power of the test of a modification index
#'
#' Saris, Satorra & van der Veld (2009, Eqs. 9-11, pp. 570-571): the noncentrality parameter of
#' a misspecification `delta` is (delta / se)^2. `delta` is standardized, so the standard error
#' is brought to the scale of `sepc_all` by the factor sepc_all / epc, which is treated as known.
#' @param epc,epc_se,sepc,delta Vectors: EPC, its standard error, `sepc_all` and `delta`.
#' @param alpha Significance level.
#' @return Power; `NA` where an input is missing or the standardized change is zero.
#' @keywords internal
#' @noRd
.mi_power <- function(epc, epc_se, sepc, delta, alpha) {
  sepc_se <- epc_se * abs(sepc / epc)
  sepc_se[!is.finite(sepc_se) | sepc_se == 0] <- NA_real_
  stats::pchisq(stats::qchisq(1 - alpha, df = 1), df = 1, ncp = (delta / sepc_se)^2,
                lower.tail = FALSE)
}

#' Decision from significance, power and the size of the change
#'
#' Saris, Satorra & van der Veld (2009, Table 6 and text, pp. 572-573).
#' @param significant,high Logical vectors: significant index, high power.
#' @param sepc,delta Standardized change and the smallest one that matters.
#' @return Character vector; `NA` where an input is missing.
#' @keywords internal
#' @noRd
.mi_decision <- function(significant, high, sepc, delta) {
  by_epc <- ifelse(abs(sepc) > delta, "epc:m", "epc:nm")
  as.character(ifelse(significant, ifelse(high, by_epc, "m"), ifelse(high, "nm", "i")))
}

# Argument checks -------------------------------------------------------------------------

# Operators of the parameters that lavaan::modindices() can list
.mi_operators <- c("=~", "~~", "~", "~1", "|", "~*~")

.mi_check_op <- function(op) {
  if (is.null(op)) return(invisible(NULL))
  if (!is.character(op) || length(op) == 0L || !all(op %in% .mi_operators)) {
    rlang::abort(paste0(
      "`op` must be NULL or a character vector of operators: ",
      paste0("\"", .mi_operators, "\"", collapse = ", "), "."
    ))
  }
}

.mi_check_share <- function(x, arg) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x <= 0 || x >= 1) {
    rlang::abort(paste0("`", arg, "` must be one number between 0 and 1."))
  }
}

.mi_check_delta <- function(delta) {
  if (!is.numeric(delta) || length(delta) == 0L || any(!is.finite(delta)) || any(delta <= 0)) {
    rlang::abort("`delta` must contain positive finite numbers.")
  }
  if (is.null(names(delta))) {
    if (length(delta) == 1L) return(invisible(NULL))
  } else if (all(names(delta) %in% .mi_operators) && !anyDuplicated(names(delta))) {
    return(invisible(NULL))
  }
  rlang::abort(paste0(
    "`delta` must be one number without a name or a vector with different operators as names: ",
    paste0("\"", .mi_operators, "\"", collapse = ", "), "."
  ))
}
