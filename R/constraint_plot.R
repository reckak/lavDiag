#' Plot of the tests of equality constraints or of the expected values after their release
#'
#' Shows the sets of equal parameters with the strongest evidence against the equality, ordered from
#' the smallest p-value: the test statistics, or the values that the parameters would have if they
#' were free. All numbers are those of [constraint_tests()] for the same arguments.
#'
#' @section What the two plots show:
#' * `y = "x2"` shows the test statistic of each set: how strong the evidence is that its parameters
#'   are not equal. The statistic grows with the sample size, so a large one does not mean a large
#'   difference. The title of the axis says if it is scaled. The color shows the kind of parameter
#'   if there are several.
#' * `y = "epv"` shows which group differs, in which direction and by how much: the expected value
#'   of every parameter of the set after its release minus the common estimate. The line at zero is
#'   therefore the common estimate. The color shows the group. If a set has different parameters,
#'   their names stand next to the points. Loadings, intercepts and other kinds of parameters have
#'   separate panels with their own axis.
#'
#' @section Tests with different degrees of freedom:
#' A set of k parameters has a test with k - 1 degrees of freedom, so chi-square values of sets of
#' different size cannot be compared. If all tests of the table have the same degrees of freedom,
#' the plot shows the original statistics. Otherwise it shows for each test the chi-square value
#' with 1 degree of freedom that has the same p-value, and the title of the axis says so. The order
#' of the p-values and tests with 1 degree of freedom do not change. Whether the values are
#' converted depends on the whole table and not on `n_max`.
#'
#' @section Significance:
#' * The dashed line is the critical value of one test. Some of many tests can be expected to exceed
#'   it even if all constraints are correct.
#' * Filled points are significant after the correction for multiple testing (`p_adjusted`, or
#'   `p_refit_adjusted` with `refit = TRUE`, below `alpha`). The correction covers the whole
#'   table and not only the rows shown. With `y = "epv"` all points of a set are filled or none,
#'   because there is one test per set and not one per group.
#'
#' Sets without a test are not drawn; [constraint_tests()] gives a warning with the reason. If no
#' row can have a p-value, for example with the estimator ULS without a scaled test, `y = "x2"` is
#' an error, and `y = "epv"` shows the sets in the order of the table without a distinction between
#' filled and open points.
#'
#' @section How to read the expected values:
#' * They are in the units of the variables and not standardized. Compare the differences of two
#'   items only if the items have similar scales.
#' * They come from the score test and extrapolate from the fitted model. `refit = TRUE` shows the
#'   estimates of the refitted models instead.
#' * There are no confidence intervals, because lavaan returns no standard errors of the expected
#'   values. The vertical lines only show the range of a set.
#' * A release given in `free` can concern several sets. Each of them has its own position, with the
#'   name of the release in parentheses. Parameters that stay equal are shown too.
#'
#' See *How to use the results* in [constraint_tests()] before you change a model.
#'
#' @inheritSection hopper_plot Interactive version
#'
#' @param fit A fitted `lavaan` object with one or several groups and at least one pair of equal
#'   parameters; see [constraint_tests()] for the models that are not supported.
#' @param y What the y axis shows: `"x2"` (default) for the test statistic or `"epv"` for the
#'   expected values minus the common estimate.
#' @param n_max Single whole number, at least 1 (default 15); the number of rows of
#'   [constraint_tests()] to show, that is of sets or of releases in `free`.
#' @param title Optional plot title.
#' @param level Number between 0 and 1. This plot has no confidence intervals, so `level` only sets the
#'   default of `alpha`. Both arguments exist so that they mean the same as in [modification_plot()] and
#'   [plot_cfa_mi()], where `level` is the confidence level of the intervals.
#' @param alpha Significance level of the dashed line and of the filled points, a number between 0 and 1
#'   (default `1 - level`).
#' @param refit `TRUE` or `FALSE` (default). `TRUE` also fits the released models, which takes
#'   longer, and shows their results: the chi-square difference with `y = "x2"` and the new
#'   estimates with `y = "epv"`. The order and the filled points then follow the chi-square
#'   difference test.
#' @param abbreviate `FALSE` (default) for the full names of the variables, `TRUE` for names
#'   shortened to about 8 characters, or a single whole number, at least 1, for another length. The
#'   short forms are those of [modification_plot()]. Names of groups and names that you give to
#'   releases in `free` stay as they are.
#' @inheritParams constraint_tests
#' @inheritParams hopper_plot
#'
#' @return A `ggplot2` object. A caption describes the lines and the points; remove it with
#'   `+ ggplot2::labs(caption = NULL)`. A model without rows to show is an error.
#'
#'   With `interactive = TRUE`, an HTML widget of class `girafe`. Its tooltips show the numbers of
#'   [constraint_tests()]: always the original statistic with its degrees of freedom and p-values,
#'   with `refit = TRUE` those of both tests, and with `y = "epv"` the common estimate and the
#'   expected value.
#'
#' @seealso [constraint_tests()] for the numbers as a table; [plot_cfa_mi()] for the tests in
#'   the path diagram of the model; [modification_plot()] for parameters that are fixed.
#' @family lavDiag-visualization
#'
#' @examples
#' HS.model <- '
#'   visual  =~ x1 + x2 + x3
#'   textual =~ x4 + x5 + x6
#'   speed   =~ x7 + x8 + x9
#' '
#' fit <- lavaan::cfa(HS.model, data = lavaan::HolzingerSwineford1939, group = "school",
#'                    group.equal = c("loadings", "intercepts"))
#' constraint_plot(fit)
#'
#' \donttest{
#' # Which school has the higher value, and by how much?
#' constraint_plot(fit, y = "epv")
#'
#' # The same for the refitted models, only for the loadings
#' constraint_plot(fit, y = "epv", op = "=~", refit = TRUE)
#'
#' # Four groups: a loading is released in one group and stays equal in the others
#' hs <- lavaan::HolzingerSwineford1939
#' hs$group <- paste(hs$school, hs$sex)
#' fit4 <- lavaan::cfa(HS.model, data = hs, group = "group", group.equal = "loadings")
#' by_group <- tibble::tibble(parameter = "speed =~ x9", group = unique(hs$group))
#' constraint_plot(fit4, y = "epv", free = by_group)
#' }
#'
#' @examplesIf requireNamespace("ggiraph", quietly = TRUE)
#' \donttest{
#' # Interactive version: names, labels and statistics in a tooltip
#' constraint_plot(fit, y = "epv", interactive = TRUE,
#'                 labels = c(x3 = "Lozenges", x7 = "Speeded addition"))
#' }
#'
#' @export
constraint_plot <- function(fit, y = c("x2", "epv"), op = NULL, n_max = 15, title = NULL,
                            p_adjust = "holm", level = 0.95, alpha = 1 - level, free = NULL,
                            refit = FALSE, abbreviate = FALSE, interactive = FALSE, labels = NULL) {
  .assert_lavaan_fit(fit)
  y <- match.arg(y)
  if (!.resid_ref_is_whole(n_max, 1)) {
    rlang::abort("`n_max` must be a single whole number of at least 1.")
  }
  .mi_check_share(level, "level")
  .mi_check_share(alpha, "alpha")
  short  <- .plot_short_names(fit, abbreviate)
  labels <- .plot_check_interactive(fit, interactive, labels)

  tests <- .ct_tests(fit, op, p_adjust, free, refit)
  if (nrow(tests$table) == 0L) {
    rlang::abort("There is nothing to plot: the model has no equal parameters with an operator in `op`.")
  }
  test <- .ct_plot_test(tests, refit, alpha)
  lv   <- lavaan::lavNames(fit, "lv")
  if (y == "x2") {
    if (all(is.na(test$p_value))) {
      rlang::abort(paste0(
        "There is nothing to plot: no row has a ",
        if (refit) "chi-square difference test" else "score test with a p-value", ".",
        if (!all(is.na(unlist(tests$table[[if (refit) "est_refit" else "epv"]])))) {
          paste0(" `y = \"epv\"` shows the ", if (refit) "estimates of the refitted models" else
            "expected values", " without a test.")
        }
      ))
    }
    df <- .ct_plot_x2(tests, test, n_max, short, lv)
  } else {
    groups <- if (lavaan::lavInspect(fit, "ngroups") > 1L) lavaan::lavInspect(fit, "group.label")
    df <- .ct_plot_epv(tests, test, n_max, refit, short, lv, groups)
    if (nrow(df) == 0L) {
      rlang::abort(paste0("There is nothing to plot: no row has ",
                          if (refit) "estimates of a refitted model." else "expected values."))
    }
  }

  # The abbreviations that constraint_tests() accepted
  p_adjust <- match.arg(p_adjust, stats::p.adjust.methods)
  if (interactive) df$tooltip <- .ct_tooltip(df, tests, test, y, p_adjust, refit, labels)
  x <- if (is.null(free)) "Equal parameters" else "Released parameters"
  p <- if (y == "x2") {
    .ct_draw_x2(df, test, refit, corrected = p_adjust != "none", x = x)
  } else {
    .ct_draw_epv(df, refit, corrected = p_adjust != "none", x = x)
  }
  p <- .plot_add_caption(
    p, .ct_plot_caption(df$significant, test, y, refit, p_adjust, alpha),
    if (interactive) .tooltip_glossary(df$tooltip, p_adjust, .ct_glossary(tests, refit))
  )
  if (!is.null(title)) p <- p + ggplot2::labs(title = title)
  if (interactive) .plot_widget(p, if (y == "x2") 1L else length(unique(df$kind))) else p
}
