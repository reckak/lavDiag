# plot_cfa_mi(): the tests of equality constraints as a view of the diagram.
#
# Equal parameters have a line in the diagram already, so the view adds none. The lines of the model get
# columns that `.js_mi()` uses in this view: `ct_width`, `ct_label`, `ct_weak_label` (the value of a line that
# is not significant), `ct_color`, `ct_opacity`, `ct_title` and `ct_significant`. They are missing for all
# lines that do not belong to a tested set.

#' Tests of the equality constraints for the diagram
#'
#' `constraint_tests()` does not support some models that can be drawn. They get a warning with the reason
#' and a diagram without this view.
#' @param fit,op,p_adjust,alpha Arguments of [plot_cfa_mi()], checked.
#' @param numbers List from `.check_numbers()`.
#' @return `NULL` if the model has no equality constraints or none with a test, otherwise a list:
#'   - `tests`, `test`: results of `.ct_tests()` and `.ct_plot_test()`;
#'   - `lines`: one row per parameter of a set with expected values, see `.ct_plot_epv()`, with
#'     `statistic` (converted to 1 df if the tests have different df) and `title` (HTML);
#'   - `glossary`: explanation of the abbreviations in `title`;
#'   - `op`, `p_adjust`, `alpha`: the arguments, for the text below the diagram.
#' @keywords internal
#' @noRd
.mi_constraints <- function(fit, op, p_adjust, alpha, numbers) {
  pt <- lavaan::parTable(fit)
  # lavaan keeps equalities in rows of their own or as equal numbers, see .ct_constraints()
  if (!any(pt$op == "==") && !anyDuplicated(pt$free[pt$free > 0L])) return(NULL)
  tests <- tryCatch(.ct_tests(fit, op, p_adjust, free = NULL, refit = FALSE), error = function(e) {
    rlang::warn(paste0(
      "The diagram does not show the equality constraints, because they cannot be tested. ",
      conditionMessage(e), " `constraints = FALSE` skips the tests."
    ))
    NULL
  })
  if (is.null(tests) || nrow(tests$table) == 0L) return(NULL)

  test   <- .ct_plot_test(tests, refit = FALSE, alpha)
  groups <- if (lavaan::lavInspect(fit, "ngroups") > 1L) lavaan::lavInspect(fit, "group.label")
  lines  <- .ct_plot_epv(tests, test, n_max = Inf, refit = FALSE, short = NULL,
                         lv = lavaan::lavNames(fit, "lv"), groups = groups)
  if (nrow(lines) == 0L) return(NULL)
  lines$statistic  <- (if (test$converted) test$one_df else test$x2)[lines$row]
  if (test$converted) lines$one_df <- lines$statistic
  lines$held_equal <- .mi_set_names(tests, groups)[lines$row]
  tooltip <- .ct_tooltip(lines, tests, test, "epv", p_adjust, refit = FALSE, labels = NULL,
                         digits = numbers$digits)
  lines$title <- as.character(tooltip)
  list(tests = tests, test = test, lines = lines,
       glossary = .tooltip_glossary(tooltip, p_adjust, .ct_glossary(tests, refit = FALSE)),
       op = op, p_adjust = p_adjust, alpha = alpha)
}

#' Names of the sets for the tooltips
#'
#' The other plots have the names of the sets on an axis. Here the lines of a set can be anywhere in the
#' diagram.
#' @param tests List from `.ct_tests()`.
#' @param groups Labels of the groups of the model, `NULL` for a single group.
#' @return Character vector with one element per row of the table: the parameters and groups, or `NA`
#'   for one parameter that is equal in all groups.
#' @keywords internal
#' @noRd
.mi_set_names <- function(tests, groups) {
  vapply(tests$members, function(m) {
    several <- length(unique(.ct_par_names(m, NULL))) > 1L
    if (!several && all(groups %in% m$group)) return(NA_character_)
    paste0(.ct_set_name(m, NULL, n = Inf),
           if (!is.null(groups)) paste0(" (", toString(unique(m$group)), ")"))
  }, character(1))
}

#' Add the results of the tests to the lines of the model
#'
#' The widths are proportional to the statistic, from 1 for zero to 5 for the largest one that is drawn, so
#' two statistics that are almost equal have almost the same width. The value on a line is the
#' difference in the tooltip.
#' @param edges Edges after `.mi_add_edges()`.
#' @param nodes Nodes with `attached_to`, if there are residuals or intercepts.
#' @param constraints List from `.mi_constraints()`.
#' @param group_labels Labels of the groups; the edges have their numbers.
#' @param shapes Shapes of the nodes with values, empty if there are none.
#' @param numbers List from `.check_numbers()`. The values have one significant digit more than `digits`, because
#'   their size depends on the units of the variables.
#' @return List with `edges` and `data`, the part of the data for `.js_mi()` that depends on
#'   what is drawn: `tests` (are there any?) and `caption` (HTML).
#' @keywords internal
#' @noRd
.mi_add_constraints <- function(edges, nodes, constraints, group_labels, shapes, numbers) {
  lines <- constraints$lines
  key   <- function(...) paste(..., sep = "\r")
  # The parameter of an edge, also if it ends at a residual or begins at an intercept
  attached <- nodes[["attached_to"]] %||% rep(NA_character_, nrow(nodes))
  owner <- function(id) {
    dplyr::coalesce(attached[match(key(edges$group, id), key(nodes$group, nodes$id))], id)
  }
  from    <- owner(edges$from)
  to      <- owner(edges$to)
  is_int  <- edges$op %in% "~1"
  against <- edges$op %in% c("~", "<~")
  parameter <- key(
    if (is.null(lines[["group"]])) "" else group_labels[edges$group],
    ifelse(against | is_int, to, from),
    ifelse(edges$op %in% "residual", "~~", edges$op),
    ifelse(is_int, "", ifelse(against, from, to))
  )
  parameter[!edges$layer %in% "model"] <- NA
  member <- key(if (is.null(lines[["group"]])) "" else lines$group, lines$lhs, lines$op, lines$rhs)
  row    <- match(parameter, member)
  drawn  <- member %in% parameter

  significant <- lines$significant == "Yes"
  largest <- max(lines$statistic[drawn], 0, na.rm = TRUE)
  # Without tests, all lines look the same
  lines$width   <- if (largest > 0) 1 + 4 * lines$statistic / largest else 2.5
  lines$opacity <- ifelse(is.na(significant), 0.5, ifelse(significant, 1, 0.35))
  lines$color   <- unname(.sign_colours[ifelse(lines$height < 0, "Negative", "Positive")])
  lines$value   <- .value_text(
    paste0(ifelse(lines$height > 0, "+", ""), .tooltip_signif(lines$height, numbers$digits + 1L)), lines$op, numbers
  )
  shown <- function(which) ifelse(significant %in% which, lines$value, NA_character_)

  edges$ct_width       <- lines$width[row]
  edges$ct_label       <- shown(TRUE)[row]
  edges$ct_weak_label  <- shown(FALSE)[row]
  edges$ct_color       <- lines$color[row]
  edges$ct_opacity     <- lines$opacity[row]
  edges$ct_title       <- lines$title[row]
  edges$ct_significant <- significant[row]
  list(edges = edges, data = list(
    tests   = any(drawn) && !all(is.na(significant)),
    caption = .mi_constraints_caption(constraints, drawn, shapes)
  ))
}

#' Which parameters of significant sets have no line?
#' @param constraints List from `.mi_constraints()`.
#' @param drawn Which of its `lines` are drawn?
#' @return Plain text for the caption, or `NULL` if there are none.
#' @keywords internal
#' @noRd
.mi_constraints_not_drawn <- function(constraints, drawn) {
  absent <- constraints$lines[!drawn & constraints$lines$significant %in% "Yes", ]
  if (nrow(absent) == 0L) return(NULL)
  rows  <- unique(absent$row)
  tests <- constraints$tests
  tests$table   <- tests$table[rows, ]
  tests$members <- lapply(rows, function(i) absent[absent$row == i, ])
  paste0("Significant, but not drawn as a line: ", paste0(
    .ct_row_labels(tests, NULL, n = Inf), " (\u03c7\u00b2 = ", .fnum(tests$table$x2),
    if (constraints$test$converted) paste0(", df = ", tests$table$df), ")", collapse = "; "
  ))
}

#' Text below the diagram for the view of the equality constraints
#' @inheritParams .mi_constraints_not_drawn
#' @param shapes Shapes of the nodes with values, empty if there are none.
#' @return HTML, see `.mi_caption_html()`.
#' @keywords internal
#' @noRd
.mi_constraints_caption <- function(constraints, drawn, shapes) {
  test   <- constraints$test
  tested <- !all(is.na(test$significant))
  # Without a line, the text is about all tests
  significant <- constraints$lines$significant[drawn | !any(drawn)]
  # Unlike for the indices, "~~" also selects variances
  only   <- sub("covariances (~~)", "(co)variances (~~)", .mi_op_text(constraints$op), fixed = TRUE)
  about  <- if (any(drawn)) {
    paste0(
      "Equal parameters: value expected if their set were free, ", .mi_sign_html("Positive", "higher"),
      " or ", .mi_sign_html("Negative", "lower"), " than the common estimate", only,
      if (tested) paste0(". Width: ", .ct_statistic(test, refit = FALSE),
                         if (test$converted) ", converted to 1 df (same <i>p</i>-value)"),
      if (tested) ". Value: expected minus common, in the units of the variables",
      ". Gray dashed lines: all other parameters",
      if (length(shapes) > 0L) paste0(". Numbers in ", .shape_names(shapes), ": estimates of the model")
    )
  } else {
    paste0("No line of this diagram belongs to a tested set of equal parameters", only)
  }
  .mi_caption_html(
    about,
    .plot_points_caption(
      significant, test$p_value, NULL, constraints$p_adjust, constraints$alpha,
      marks = if (any(drawn)) .mi_marks else c(Yes = "Significant", No = "Not significant")
    ) %||% .ct_no_tests,
    .mi_constraints_not_drawn(constraints, drawn),
    constraints$glossary
  )
}
