#' Path diagram with modification indices and tests of equality constraints
#'
#' Draws the diagram of [plot_cfa()] and adds the modification indices of the model as further
#' lines. Controls above the diagram fade or hide the model, the indices and those that are not significant. For a
#' model with equal parameters, they also show the tests of these constraints on the lines of the model.
#' All numbers are those of [modification_indices()] and [constraint_tests()] for the same arguments.
#'
#' The values of the model can be edited as in [plot_cfa()], but not the results: indices, standardized changes and the values of the
#' view *Constraints*, which always shows the estimates in nodes, too.
#'
#' @section What the added lines show:
#' Every added line is a parameter that the model fixes, usually to zero, and that could be freed: a
#' loading or a regression (one arrowhead) or a covariance (two arrowheads). All added lines are solid.
#'
#' * **Color:** the sign of the expected parameter change (EPC), blue-green for positive and red for
#'   negative changes, as in [modification_plot()]. The colors of the lines of the model are set by
#'   the argument `colors` of [plot_cfa()].
#' * **Width and value**, with the choice *MI*: the modification index, that is, how strong the evidence
#'   is that the parameter differs from its fixed value. It is the scaled index if lavaan returns one.
#' * **Width and value**, with the choice *Std. EPC*: the expected change of the parameter,
#'   standardized by all variables (`sepc_all`). A parameter without this value has no line here.
#' * **Tooltip:** the index, the p-values, the EPC with its standard error and confidence interval, the
#'   standardized EPC, `delta`, the power and the decision. The text below the diagram explains the
#'   abbreviations.
#'
#' `digits` sets the decimal places of the indices and standardized changes too. The values of the view *Constraints* depend on the
#' units of the variables, so they have one significant digit more than `digits`, by default three.
#'
#' The widths of all groups are on one scale, separate from that of the model. The added lines change
#' neither the places of the variables nor the lines of the model, except that in trees to the right or left, loops
#' and intercepts make room for the added arcs. Several lines between the same
#' two variables, such as `y ~ x`, `x ~ y` and `y ~~ x`, are bent apart.
#'
#' Fixed variances, intercepts, thresholds and response scales cannot be drawn as a line between two
#' variables. If one of them is significant, the text below the diagram names it. An index
#' that is zero by construction, such as that of a covariance of exogenous covariates, has no line.
#'
#' @section The view *Constraints*:
#' Modification indices belong to fixed parameters. Parameters that the model holds equal, such as the
#' loadings and intercepts of a multi-group model with `group.equal`, or parameters with the same label,
#' have a line in the diagram already. The choice *Constraints* adds no lines. It shows the tests of
#' [constraint_tests()] on the lines of these parameters. Each test asks what would happen if one set of
#' equal parameters were free and all other constraints stayed in place.
#'
#' * **Color:** blue-green if the value of the parameter is expected to be higher than the common estimate
#'   of the set, red if lower. Each group shows its own expected value, so the colors tell which group
#'   differs and in which direction. For a negative loading, a higher value is a weaker one.
#' * **Width:** the score statistic of the set, so all lines of a set have the same width. The widths
#'   of all groups are on one scale. Sets of different size have tests with different degrees of freedom. The
#'   width then shows the chi-square value with 1 degree of freedom that has the same p-value, as in
#'   [constraint_plot()], and the text below the diagram says so.
#' * **Value:** the expected value minus the common estimate. It is in the units
#'   of the variables, also with `standardized`, so items with different scales cannot be compared.
#' * **Tooltip:** the common estimate, the expected value, their difference, the statistic with its degrees
#'   of freedom, and the p-values. If the set has different parameters or does not include all groups, the
#'   tooltip lists what is held equal.
#' * **Thin gray dashed lines** without a value are all other parameters: fixed ones, free ones, and
#'   equal ones without a test. Numbers inside nodes, such as residual variances in
#'   their circles, stay those of the model; the text below the diagram says so.
#'
#' Intercepts and variances have a line only if they are drawn, with `intercepts = TRUE` and
#' `variances = "loops"` or `"nodes"`. Thresholds and response scales have none. The text below the diagram
#' names parameters that are significant but not drawn.
#'
#' The choice is missing if the model has no equal parameters or if none of them can be tested.
#' [constraint_tests()] does not support some models that can be drawn, for example models with
#' inequality constraints. A warning then gives the reason.
#'
#' @section Significance:
#' Lines that are significant after the correction for multiple testing (`p_adjusted` below
#' `alpha`) are opaque and have their value on them. All others are pale, and their value is
#' only in the tooltip, unless you choose *Show with values*.
#'
#' * **Modification indices:** the correction covers the whole table of [modification_indices()], also the
#'   parameters that are not drawn. In multi-group models each group is corrected separately.
#' * **Constraints:** the correction covers the whole table of [constraint_tests()], also the sets that are
#'   not drawn. There is one correction for all groups together, because the constraints link the groups.
#'
#' For the estimators ULS and DWLS without robust standard errors or a scaled test, neither statistic has
#' a chi-square distribution. [modification_indices()] and [constraint_tests()] then warn. All added lines
#' and all lines of equal parameters look the same, except for the color, have no values on them, and there
#' is no control for the ones that are not significant.
#'
#' @section How to use the controls:
#' * *Model*: *Faded* makes the lines of the model pale and dashed and removes their values, so that they cannot be
#'   confused with the added lines. They then have one width and do not show the size of the estimates. *Hide* removes
#'   the lines too.
#'   With both, the nodes of residuals and intercepts get pale and lose their values, but keep their labels
#'   (`part_labels`). They stay, because added lines can end there.
#' * *Added lines*: the modification indices (*MI*), the standardized EPC (*Std. EPC*), the tests of the equal
#'   parameters (*Constraints*), or *None* for the diagram of [plot_cfa()]. The constraints are shown on the
#'   lines of the model, so *Model* has no effect on them.
#' * *Nonsignificant*: the added lines that are not significant are hidden (*Hide*), pale (*Show*), or pale with
#'   their values (*Show with values*). With *Constraints*, the gray dashed lines of the other parameters always stay.
#'
#' Choices that the model does not allow are missing. Without an index to draw, only *Constraints* and *None* are left,
#' and there is no choice for the model.
#'
#' The controls also work with the keyboard (Tab, then the arrow keys). They change neither the
#' places of the variables, the zoom, the shown group nor what was edited with the mouse. Values that would overlap
#' move apart along their lines, first those that are not significant, so a value can be at another place in another
#' view. The added lines can be edited like those of the model, also with the panel *Override global settings* (see
#' [plot_cfa()]).
#'
#' Changes of single elements come before the global settings. Only *Faded* and *Constraints* keep their own colors,
#' widths and opacity of the lines of the model; yours come back with the other views. A value that you have hidden
#' is hidden in all views.
#'
#' The buttons are those of [plot_cfa()]. *Center* fits the view to what is shown, without hidden lines. *SVG* saves
#' what is shown, without the text below. The *R code* contains the edited lines of both kinds, but not the choices
#' above the diagram. If a parameter is in the model with a fixed value, it can have two lines: `"f =~ x2"` then
#' names the line of the model and `"f =~ x2 [MI]"` that of the index.
#' The value of an added loading or regression is at 0.7 of the line by default, not at 0.5. A saved
#' layout can be used in both functions; [plot_cfa()] ignores the added lines with a warning.
#'
#' A model with many items has hundreds of added lines. Hide the ones that are not significant, choose
#' operators with `op` (the text below the diagram then names them), or zoom in. The variables of a path
#' model are close to each other in the default layout; `layout = "circle"` gives the lines more room.
#'
#' @section Caution:
#' * **Modification indices are exploratory.** They show where the data disagree with the model, not
#'   why. A change of the model needs a substantive reason and a check on new data.
#' * **Equivalent changes have the same index**, so the data cannot choose between them. In models with
#'   regressions, these are often the lines between the same two variables.
#' * **After every change all indices are different.** Change one parameter at a time.
#' * **A large index is not a large change.** The index grows with the sample size; look at the
#'   standardized EPC too.
#' * **Standardized changes of loadings and of covariances are different measures**, one of a
#'   standardized loading and one of a (residual) correlation, although they share one scale of widths.
#' * **The tests of equal parameters are exploratory too.** Release one set at a time. The expected values
#'   extrapolate from the fitted model; `constraint_tests(refit = TRUE)` fits the released models.
#'
#' See [modification_indices()] and [constraint_tests()] for details.
#'
#' @param fit A fitted `lavaan` object with one or several groups. Multilevel models, models with
#'   composites and `blavaan` models are not supported.
#' @param y What the added lines show at first: `"mi"` (default) for the modification index or `"epc"`
#'   for the standardized EPC. The controls above the diagram change it.
#' @param op Character vector of the operators to include, or `NULL` (default) for all: `"=~"` (loadings),
#'   `"~~"` ((co)variances), `"~"` (regressions), `"~1"` (intercepts), `"|"` (thresholds) and `"~*~"`
#'   (response scales). It applies to the modification indices and to the equality constraints. The
#'   p-values are corrected for the number of parameters or sets that are included, so choose `op` before
#'   you look at the results.
#' @param p_adjust Character; the correction of the p-values for multiple testing, one of the methods of
#'   [stats::p.adjust()]: `"holm"` (default), `"hochberg"`, `"hommel"`, `"bonferroni"`, `"BH"`, `"BY"`,
#'   `"fdr"` (the same as `"BH"`) or `"none"`. The section "Significance" says which tests are corrected
#'   together.
#' @param level Confidence level of all intervals, a number between 0 and 1: those of the EPC in the
#'   tooltips of the added lines, and those of the estimates of the model, in the tooltips and, with
#'   `ci = TRUE`, on the lines.
#' @param alpha Significance level of the opaque lines, in all views, and of the power and the decision in
#'   the tooltips; a number between 0 and 1 (default `1 - level`). It is separate from `level`, so that a
#'   stricter test does not also widen the intervals of the model. It does not change the stars, which have
#'   `star_levels`.
#' @param delta The smallest misspecification that matters, as a standardized parameter. It is only
#'   used for the power and the decision in the tooltips. Either a vector with operators as names or
#'   one number without a name for all operators.
#' @param constraints `TRUE` (default) or `FALSE`. `FALSE` leaves out the view *Constraints* and its
#'   tests, which can take long, for example with the estimator `"PML"`. For a model without equality
#'   constraints the argument has no effect.
#' @param ... Arguments of [plot_cfa()], with their names: `standardized`, `include_r2`, `layout`,
#'   `direction`, `curvature`, `variances`, `covariances`, `intercepts`, `groups`, `colors`, `export`,
#'   `scale_lines`, `stars`, `star_levels`, `ci`, `digits`, `drop_leading_zero`, `value_size`, `value_style`, `value_background`, `value_angle`,
#'   `value_place`, `part_labels`, `node_labels`, `node_style`, `grid` and `text_fit`. They have the same defaults and the same meaning as there. `scale_lines`,
#'   `stars` and `ci` (also with operators, e.g. `ci = "=~"`) apply only to the lines of the model, `digits`,
#'   `drop_leading_zero` (by the operator of the line), `value_size`,
#'   `value_style`, `value_background` and `value_angle` to the values of all lines in every view. `curvature` also
#'   applies to the covariances among the added lines. `covariances = FALSE` leaves out only those of the model; use
#'   `op` to choose the added lines.
#'
#' @return A list of \pkg{visNetwork} `htmlwidget`s, as from [plot_cfa()]: one per group, or a single
#'   one for single-group models and with `groups = "tabs"`. A model without a line to add and without
#'   tests of equal parameters, for example a saturated one, is an error.
#'
#' @seealso [plot_cfa()] for the diagram without the indices and for the arguments in `...`;
#'   [modification_indices()] and [constraint_tests()] for the numbers as tables; [modification_plot()] and
#'   [constraint_plot()] for the largest ones, in order.
#' @family lavDiag-visualization
#'
#' @examples
#' \donttest{
#' HS.model <- '
#'   visual  =~ x1 + x2 + x3
#'   textual =~ x4 + x5 + x6
#'   speed   =~ x7 + x8 + x9
#' '
#' fit <- lavaan::cfa(
#'   HS.model,
#'   data = lavaan::HolzingerSwineford1939,
#'   estimator = "MLR", meanstructure = TRUE
#' )
#' plot_cfa_mi(fit)
#'
#' # Standardized changes first, with standardized estimates of the model
#' plot_cfa_mi(fit, y = "epc", standardized = "std.all")
#'
#' # Cross-loadings only: the correction covers these parameters only
#' plot_cfa_mi(fit, op = "=~")
#'
#' # Covariances between the residuals, which are drawn as circles
#' plot_cfa_mi(fit, op = "~~", variances = "nodes")
#'
#' # Two groups in one diagram
#' fit_mg <- lavaan::cfa(
#'   HS.model,
#'   data = lavaan::HolzingerSwineford1939,
#'   estimator = "MLR", group = "school"
#' )
#' plot_cfa_mi(fit_mg, groups = "tabs")
#'
#' # Equal loadings and intercepts: the choice "Constraints" shows which school differs, and where
#' fit_equal <- lavaan::cfa(
#'   HS.model,
#'   data = lavaan::HolzingerSwineford1939,
#'   group = "school", group.equal = c("loadings", "intercepts")
#' )
#' plot_cfa_mi(fit_equal, groups = "tabs", intercepts = TRUE)
#' }
#'
#' @export
plot_cfa_mi <- function(fit, y = c("mi", "epc"), op = NULL, p_adjust = "holm", level = 0.95,
                        alpha = 1 - level, delta = c("=~" = 0.4, "~" = 0.1, "~~" = 0.1),
                        constraints = TRUE, ...) {
  if (inherits(fit, "blavaan")) {
    rlang::abort("`fit` is a blavaan model; modification indices need a model fitted with lavaan.")
  }
  .assert_lavaan_fit(fit)
  y <- match.arg(y)
  .check_flag(constraints, "constraints")
  dots <- list(...)
  .mi_check_dots(names(dots), length(dots))
  numbers <- .check_numbers(dots[["digits"]] %||% 2, dots[["drop_leading_zero"]] %||% FALSE)

  tab <- modification_indices(fit, op = op, p_adjust = p_adjust, level = level, alpha = alpha,
                              delta = delta)
  # The abbreviations that modification_indices() accepted
  p_adjust <- match.arg(p_adjust, stats::p.adjust.methods)
  constraints <- if (constraints) .mi_constraints(fit, op, p_adjust, alpha, numbers)
  if (is.null(constraints)) .mi_check_rows(tab, op)
  .plot_cfa(fit, ..., level = level,
            mi = .mi_layer(tab, y, op, p_adjust, level, alpha, numbers, constraints))
}

#' Check the names of the arguments that plot_cfa_mi() passes on
#'
#' Without a name, an argument would become the first one of `plot_cfa()` that is not given.
#' @param names,n Names (or `NULL`) and number of the arguments in `...`.
#' @keywords internal
#' @noRd
.mi_check_dots <- function(names, n) {
  if (n == 0L) return(invisible(NULL))
  known <- setdiff(names(formals(plot_cfa)), c("fit", "level"))
  if (is.null(names) || !all(nzchar(names))) {
    rlang::abort("The arguments in `...` must have names, those of the arguments of plot_cfa().")
  }
  unknown <- setdiff(names, known)
  if (length(unknown) > 0L) {
    rlang::abort(paste0(
      "Unknown argument: ", toString(paste0("`", unknown, "`")), ". `...` takes the arguments of ",
      "plot_cfa(): ", toString(known), "."
    ))
  }
}
