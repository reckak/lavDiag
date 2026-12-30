# Shared by hopper_plot(), modification_plot() and constraint_plot(): points ordered by size ----

#' Short forms of the variable names of a model
#'
#' All names of the model are shortened together, so a variable has the same short form in every
#' panel and in every plot of the model with the same length.
#' @param fit A fitted `lavaan` object.
#' @param abbreviate Argument of the same name of the plot functions: `FALSE`, `TRUE` (8 characters)
#'   or a single whole number; anything else is an error.
#' @return `NULL` for `FALSE`, otherwise the result of `.short_names()` for the observed and the
#'   latent variables.
#' @keywords internal
#' @noRd
.plot_short_names <- function(fit, abbreviate) {
  if (isFALSE(abbreviate)) return(NULL)
  if (isTRUE(abbreviate)) abbreviate <- 8
  if (!.resid_ref_is_whole(abbreviate, 1)) {
    rlang::abort("`abbreviate` must be TRUE, FALSE or a single whole number of at least 1.")
  }
  .short_names(c(lavaan::lavNames(fit, "ov"), lavaan::lavNames(fit, "lv")), abbreviate)
}

#' Shorten names and keep them different
#'
#' `base::abbreviate()` without `strict` lengthens the forms until all are different, also from names
#' that are short already. It warns about every non-ASCII letter, although the result is usable.
#' The text of the warning is translated and it has no class of its own, so all warnings of this
#' single call are suppressed.
#' @param x Character vector of names.
#' @param length Number of characters to aim at.
#' @return Character vector of the short forms, with the full names as names.
#' @keywords internal
#' @noRd
.short_names <- function(x, length) {
  x <- unique(x)
  stats::setNames(suppressWarnings(base::abbreviate(x, minlength = length, named = FALSE)), x)
}

#' Replace names by their short forms
#' @param x Character vector.
#' @param short Result of `.plot_short_names()`; `NULL` changes nothing.
#' @return `x`; names without a short form are unchanged.
#' @keywords internal
#' @noRd
.use_short_names <- function(x, short) ifelse(x %in% names(short), short[x], x)

#' Which points are filled?
#' @param p_adjusted Corrected p-values of all tests, or `NULL` if there are none.
#' @param level 1 minus the significance level.
#' @return `"Yes"` or `"No"` for each value; a single missing p-value gives `"No"`. `NA` if there
#'   is no p-value at all: the plot then makes no distinction.
#' @keywords internal
#' @noRd
.plot_significant <- function(p_adjusted, level) {
  if (all(is.na(p_adjusted))) return(NA_character_)
  ifelse(!is.na(p_adjusted) & p_adjusted < 1 - level, "Yes", "No")
}

#' Line through the points of each panel
#'
#' A line cannot be drawn from a single position, so panels with one point have none.
#' @param df See `.plot_ranked()`.
#' @return A layer, or `NULL`.
#' @keywords internal
#' @noRd
.plot_ranked_line <- function(df) {
  several <- df[df$group %in% df$group[df$rank > 1L], ]
  if (nrow(several)) ggplot2::geom_line(ggplot2::aes(group = 1), data = several)
}

# Colours of the sign: the first two of ggplot2
.sign_colours <- c(Negative = "#F8766D", Positive = "#00BFC4")

#' Shapes of significant and other points
#'
#' Shape 21 has a filling, which hides the line behind an open point.
#' @param corrected Are the p-values corrected for multiple testing?
#' @return A scale for the levels of `.plot_significant()`.
#' @keywords internal
#' @noRd
.plot_shape_scale <- function(corrected) {
  ggplot2::scale_shape_manual(
    name = if (corrected) "Significant after\ncorrection" else "Significant\n(not corrected)",
    values = c(Yes = 19, No = 21)
  )
}

#' x axis with one vertical label per position
#' @param position,label Position (factor) and label of each row of the data.
#' @return List of a scale and a theme.
#' @keywords internal
#' @noRd
.plot_position_axis <- function(position, label) {
  x_labels <- stats::setNames(label, position)
  list(
    ggplot2::scale_x_discrete(labels = function(x) unname(x_labels[x])),
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1))
  )
}

#' Plot of ordered points with their sign and significance
#'
#' The colours and shapes have names, so that they do not depend on the levels that occur. The y axis
#' includes zero in every panel, so that heights can be compared.
#' @param df Data frame with one row per point and the columns `group` (factor, one panel per
#'   level), `rank` (within the group), `position` (factor for the x axis, one level per row),
#'   `label` (for the axis), `height`, `significant` (`.plot_significant()`) and the one that
#'   `mapping` uses, by default `sign` (`"Negative"` or `"Positive"`). With a column `tooltip` the
#'   points are interactive (`.plot_points()`).
#' @param layers List of layers below the points.
#' @param corrected Are the p-values corrected for multiple testing?
#' @param x,y,colour Titles of the axes and of the legend of the colours.
#' @param mapping Aesthetic `colour` of the points; `ggplot2::aes()` for black points without a legend.
#' @param colours Named vector with the colours of the levels.
#' @return A ggplot object without title and caption.
#' @keywords internal
#' @noRd
.plot_ranked <- function(df, layers, corrected, x, y, colour = NULL,
                         mapping = ggplot2::aes(colour = .data$sign), colours = .sign_colours) {
  points <- if (!all(is.na(df$significant))) {
    mapping["shape"] <- ggplot2::aes(shape = .data$significant)
    list(
      .plot_points(df, mapping, size = 4, stroke = 1, fill = "white"),
      .plot_shape_scale(corrected)
    )
  } else {
    .plot_points(df, mapping, size = 4, stroke = 1)
  }
  has_colour <- "colour" %in% names(mapping)

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$position, y = .data$height)) +
    layers +
    points +
    ggplot2::expand_limits(y = 0) +
    (if (has_colour) list(
      ggplot2::scale_colour_manual(values = colours),
      ggplot2::guides(colour = ggplot2::guide_legend(order = 1)),
      ggplot2::labs(colour = colour)
    )) +
    .plot_position_axis(df$position, df$label) +
    ggplot2::labs(x = x, y = y)
  if (nlevels(df$group) > 1L) p <- p + ggplot2::facet_wrap(~group, scales = "free_x")
  p
}

#' Name of a correction for multiple testing
#' @param p_adjust One of `stats::p.adjust.methods` except `"none"`.
#' @return Single string.
#' @keywords internal
#' @noRd
.p_adjust_name <- function(p_adjust) {
  switch(
    p_adjust,
    BH = , fdr = "Benjamini-Hochberg",
    BY = "Benjamini-Yekutieli",
    paste0(toupper(substr(p_adjust, 1, 1)), substring(p_adjust, 2))
  )
}

#' Sentence of the caption about filled and open points
#' @param significant Column of the shown points, see `.plot_significant()`.
#' @param p_value All p-values that the correction covers, also those of points not shown.
#' @param group Group of each p-value, or `NULL` for a single group.
#' @param p_adjust One of `stats::p.adjust.methods`.
#' @param level 1 minus the significance level.
#' @param marks Names of what is significant (`Yes`) and of what is not (`No`).
#' @return Single string, or `NULL` if there is no test.
#' @keywords internal
#' @noRd
.plot_points_caption <- function(significant, p_value, group, p_adjust, level,
                                 marks = c(Yes = "Filled points", No = "Open points")) {
  if (all(is.na(significant))) return(NULL)
  n     <- range(tapply(!is.na(p_value), if (is.null(group)) rep(1, length(p_value)) else group, sum))
  tests <- paste0(
    if (n[1] == n[2]) n[1] else paste(n[1], "to", n[2]),
    if (n[2] == 1L) " test" else " tests",
    if (!is.null(group)) " in each group"
  )
  paste0(
    if ("Yes" %in% significant) paste0(marks[["Yes"]], ": p < ") else paste0(marks[["No"]], ": p >= "),
    format(1 - level),
    if (p_adjust == "none") {
      paste0(", not corrected for multiple testing (", tests, ")")
    } else {
      paste0(" after the ", .p_adjust_name(p_adjust), " correction for ", tests)
    }
  )
}
