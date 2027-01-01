# Internal helpers of person_fit_plot(type = "scatter"): the plot with one point per tested person, after the first
# scatter plot of Yuan and Hayashi (2010, pp. 338-339). Vertical: how unusual the answers are, the p-value of
# person_fit(). Horizontal: how extreme the factor scores are, the p-value of `.person_fit_extreme_p()`, which the
# attribute `lavdiag_person_fit_model` has in the element `extreme`.
#
# The axes are linear in the quantiles of the standard normal distribution, qnorm(1 - p), so that small p-values
# are spread out and the more unusual person is higher or further to the right. Their labels are p-values.
# The tooltips are in plot_interactive.R.

# P-values that the axes can show: the smallest one that the default `n_sim` of person_fit() can give,
# and .999, because the quantile of 1 is infinite. This limits only the position of a point.
.person_fit_scatter_limits <- c(1 / (1e5 + 1), 0.999)
# P-values at the ticks, and the smallest distance of a tick from that of `1 - level`, on the scale of the axis
.person_fit_scatter_ticks <- c(0.99, 0.9, 0.5, 0.05, 0.01, 0.001, 0.0001, 0.00001)
.person_fit_scatter_gap   <- 0.3
# Size and opacity of the points, and the same for panels with more than `many` points, whose middle would
# otherwise be a black area. In a field (see `.person_fit_scatter_labels()`) with more than `crowded` persons, the
# numbers do not keep away from the points of persons without a number: there is no free place nearby, and ggrepel
# would put the numbers far away or on top of each other. This is also why the numbers have a halo.
.person_fit_scatter_points <- list(many = 1500L, few = c(size = 1.8, alpha = 0.6),
                                   dense = c(size = 1.2, alpha = 0.35), crowded = 500L)
# The points of the persons chosen by `n` or `persons`. They are also larger, because color must not be the only cue:
# with protanopia, the red is hard to tell from the gray of the other points (OKLab distance x 100 of 8.7, the usual
# minimum is 8). They have a ring in the color of the panel: without it, two red points that overlap look like one,
# and the red stands out less from a black area.
.person_fit_scatter_red <- list(colour = "#E41A1C", stroke = 0.35, size = c(few = 3.2, dense = 2.4))

#' Scatter plot of all tested persons
#'
#' @param x,persons,level,show_rid,interactive Arguments of person_fit_plot().
#' @param rows Result of `.person_fit_plot_rows()`: the persons with a red point.
#' @param labels Result of `.plot_item_labels()`.
#' @return A ggplot object. Its data are those of `.person_fit_scatter_data()`, with a column `tooltip` for the
#'   interactive version.
#' @noRd
#' @keywords internal
.person_fit_plot_scatter <- function(x, rows, persons, level, show_rid, interactive = FALSE, labels = NULL) {
  # without the rounding error of the difference, for the labels of the axes
  alpha    <- signif(1 - level, 10)
  data     <- .person_fit_scatter_data(x, rows, alpha, show_rid)
  model    <- attr(x, "lavdiag_person_fit_model", exact = TRUE)
  p_adjust <- attr(x, "lavdiag_person_fit_meta", exact = TRUE)$p_adjust
  if (interactive) data$tooltip <- .person_fit_scatter_tooltip(data, model, p_adjust, labels)
  groups <- if (length(model$par) > 1L) {
    stats::setNames(data$.group, data$.gid)[!duplicated(data$.gid)]
  }
  line   <- .person_fit_scatter_position(alpha, alpha)
  ticks  <- list(x = .person_fit_scatter_breaks(data$x, alpha), y = .person_fit_scatter_breaks(data$y, alpha))
  guide  <- .person_fit_plot_guide(names(ticks$x), ggplot2::wrap_dims(max(1L, length(groups)))[2L])
  many   <- max(table(data$.gid)) > .person_fit_scatter_points$many
  kind   <- if (many) "dense" else "few"
  look   <- .person_fit_scatter_points[[kind]]
  red    <- .person_fit_scatter_red

  p <- ggplot2::ggplot(data, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_hline(yintercept = line, linetype = "dashed", colour = "grey30") +
    ggplot2::geom_vline(xintercept = line, linetype = "dashed", colour = "grey30") +
    .plot_points(data, ggplot2::aes(shape = ifelse(.data$beyond, 17, 19)), rows = !data$marked,
                 size = look[["size"]], alpha = look[["alpha"]]) +
    # With the hover style of the other points, the ring would get wider and not the red part
    (if (any(data$marked)) {
      .plot_points(data, ggplot2::aes(shape = ifelse(.data$beyond, 24, 21)), rows = data$marked,
                   hover = paste0("stroke:", red$colour, ";stroke-width:3px;"),
                   size = red$size[[kind]], fill = red$colour, colour = .person_fit_scatter_halo(),
                   stroke = red$stroke)
    }) +
    .person_fit_scatter_labels(data, line, ifelse(data$marked, red$size[[kind]], look[["size"]])) +
    ggplot2::scale_shape_identity() +
    # Room at the sides for the label of the last tick, and at the top for the labels of the points there
    ggplot2::scale_x_continuous(breaks = unname(ticks$x), labels = names(ticks$x), guide = guide,
                                expand = ggplot2::expansion(mult = 0.06)) +
    ggplot2::scale_y_continuous(breaks = unname(ticks$y), labels = names(ticks$y),
                                expand = ggplot2::expansion(mult = c(0.05, 0.1))) +
    (if (length(groups)) ggplot2::facet_wrap(ggplot2::vars(.data$.gid), labeller = function(labels) {
      list(unname(groups[as.character(labels[[1L]])]))
    })) +
    ggplot2::labs(x = "Extreme factor scores (p-value)", y = "Unusual answers (p-value)") +
    # The axes are not linear in the p-values, so a line halfway between two ticks means nothing
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())

  caption <- .person_fit_scatter_caption(data, persons, alpha, p_adjust, gone = sum(is.na(x$p_value)),
                                         multi_group = length(groups) > 0L)
  p |>
    .plot_add_italics(c("axis.title", "axis.title.x", "axis.title.y"), .caption_italic) |>
    .plot_add_caption(caption, if (interactive) .person_fit_scatter_glossary(data$tooltip, p_adjust))
}

#' Data of the points, one row per tested person
#'
#' @inheritParams .person_fit_plot_scatter
#' @param alpha P-value of the lines.
#' @return Tibble in the order of `x`: the columns of `x`, `scores_d2`, `scores_df` and `scores_p`
#'   (`.person_fit_extreme_p()`), `x` and `y` (positions), `beyond` (is one of the p-values too small for the
#'   axes?), `marked` (is the person one of `rows`?) and `label` (`NA` without a label).
#' @noRd
#' @keywords internal
.person_fit_scatter_data <- function(x, rows, alpha, show_rid) {
  model <- attr(x, "lavdiag_person_fit_model", exact = TRUE)
  if (is.null(model[["extreme"]])) {
    rlang::abort(paste0(
      "`x` is from an older version of lavDiag and does not have the distances of the factor scores. ",
      "Run person_fit() again."
    ))
  }
  gone <- is.na(rows$p_value)
  if (any(gone)) {
    rlang::warn(paste0("person_fit_plot(): no point for persons who could not be tested: ",
                       paste(rows$.rid[gone], collapse = ", "), "."))
  }
  # By the number of the person: rows of `x` can be left out or sorted, the attribute stays the same
  tested <- x[!is.na(x$p_value), ]
  at     <- match(tested$.rid, unlist(model$rid))
  scores <- function(what) unlist(lapply(model$extreme, `[[`, what))[at]
  new <- tibble::tibble(
    scores_d2 = scores("d2"), scores_df = scores("df"), scores_p = scores("p"),
    x = .person_fit_scatter_position(.data$scores_p, alpha),
    y = .person_fit_scatter_position(tested$p_value, alpha),
    beyond = pmin(.data$scores_p, tested$p_value) < .person_fit_scatter_lowest(alpha),
    marked = tested$.rid %in% rows$.rid,
    label  = ifelse(.data$marked & show_rid, as.character(tested$.rid), NA_character_)
  )
  # A column `tooltip` would make the points interactive
  tibble::tibble(tested[setdiff(names(tested), c(names(new), "tooltip"))], new)
}

#' Names of the factors with scores
#' @param model Attribute `lavdiag_person_fit_model` of the result of person_fit().
#' @return Character vector with the factors of all groups. A factor can have loadings in some of the groups only.
#' @noRd
#' @keywords internal
.person_fit_scatter_factors <- function(model) {
  unique(unlist(lapply(model$extreme, function(group) colnames(group$scores))))
}

#' Layers with the numbers of the persons
#'
#' The two lines divide a panel into four fields. Every field with a label has a layer of its own, because
#' ggrepel limits the positions of all labels of a layer together. So a number stays in the field of its person, and
#' no line runs through it or looks like a minus sign in front of it. The data of a layer are the persons of the
#' field, so that the numbers keep away from the points without one, too, or in a crowded field
#' (`.person_fit_scatter_points`) only the persons with a number.
#' @param data Result of `.person_fit_scatter_data()`.
#' @param line Position of the lines. A point on a line belongs to the upper or right field.
#' @param size Sizes of the points of all persons.
#' @return List of layers, empty if nobody has a label.
#' @noRd
#' @keywords internal
.person_fit_scatter_labels <- function(data, line, size) {
  data$size <- size
  right  <- data$x >= line
  upper  <- data$y >= line
  halo   <- .person_fit_scatter_halo()
  limits <- function(beyond) if (beyond) c(line, NA) else c(NA, line)
  fields <- unique(data.frame(right, upper)[!is.na(data$label), ])
  lapply(seq_len(nrow(fields)), function(i) {
    field <- data[right == fields$right[i] & upper == fields$upper[i], ]
    if (nrow(field) > .person_fit_scatter_points$crowded) field <- field[!is.na(field$label), ]
    field$label[is.na(field$label)] <- ""
    # Without the sizes, ggrepel takes all points for small ones, and a number can hide its own red point. With its
    # usual force of 1, this still happens where many points are close together
    ggrepel::geom_text_repel(
      ggplot2::aes(label = .data$label, point.size = .data$size), data = field, size = 3, seed = 1,
      max.overlaps = Inf, force = 5, box.padding = 0.4, point.padding = 0.15, min.segment.length = 0,
      segment.colour = "grey50", bg.colour = halo, bg.r = 0.2,
      xlim = limits(fields$right[i]), ylim = limits(fields$upper[i])
    )
  })
}

#' Color of the halo of the numbers and of the ring of the red points: that of the panel
#'
#' Without a halo, a number among thousands of points is black on black.
#' @return Filling of the panel in the theme of the session, white if there is none.
#' @noRd
#' @keywords internal
.person_fit_scatter_halo <- function() {
  panel <- ggplot2::calc_element("panel.background", ggplot2::theme_get())
  fill  <- if (inherits(panel, "element_rect")) panel$fill
  # Invisible: "transparent" and colors such as "#FFFFFF00"
  if (!is.character(fill) || is.na(fill) || grDevices::col2rgb(fill, alpha = TRUE)[4L] == 0) "white" else fill
}

#' Smallest p-value that the axes can show
#'
#' `alpha` itself if it is even smaller, so that a point is never on the wrong side of the lines.
#' @noRd
#' @keywords internal
.person_fit_scatter_lowest <- function(alpha) min(.person_fit_scatter_limits[1L], alpha)

#' Position of a p-value on the axes
#' @param p P-values.
#' @param alpha P-value of the lines.
#' @return Numeric vector, larger for smaller p-values.
#' @noRd
#' @keywords internal
.person_fit_scatter_position <- function(p, alpha) {
  highest <- max(.person_fit_scatter_limits[2L], alpha)
  stats::qnorm(pmin(pmax(p, .person_fit_scatter_lowest(alpha)), highest), lower.tail = FALSE)
}

#' Ticks of an axis
#' @param at Positions of the points on the axis.
#' @param alpha P-value of the lines, which always has a tick.
#' @return Positions, named by their labels.
#' @noRd
#' @keywords internal
.person_fit_scatter_breaks <- function(at, alpha) {
  line  <- .person_fit_scatter_position(alpha, alpha)
  ticks <- .person_fit_scatter_position(.person_fit_scatter_ticks, alpha)
  range <- range(at, line)
  keep  <- abs(ticks - line) >= .person_fit_scatter_gap & ticks >= range[1L] & ticks <= range[2L]
  p     <- c(.person_fit_scatter_ticks[keep], alpha)
  sort(stats::setNames(c(ticks[keep], line), .person_fit_scatter_number(p)))
}

#' P-values as text, never in scientific notation
#' @noRd
#' @keywords internal
.person_fit_scatter_number <- function(p) {
  vapply(p, function(p) format(signif(p, 3), scientific = FALSE, drop0trailing = TRUE), "")
}

#' Caption of the scatter plot
#' @param data Result of `.person_fit_scatter_data()`.
#' @param persons See `.person_fit_plot_scatter()`.
#' @param alpha P-value of the lines.
#' @param p_adjust Method of the correction, see person_fit(). The plot always shows the p-values without it.
#' @param gone Number of persons of `x` who were not tested.
#' @param multi_group Does the model have several groups?
#' @return Single string. ggplot2 cuts off lines that are longer than a figure of 7 inches has room for.
#' @noRd
#' @keywords internal
.person_fit_scatter_caption <- function(data, persons, alpha, p_adjust, gone, multi_group) {
  number <- .person_fit_scatter_number
  marked <- sum(data$marked)
  one    <- marked == 1L
  who <- if (!is.null(persons)) {
    if (one) "the chosen person" else paste("the", marked, "chosen persons")
  } else if (marked == nrow(data)) {
    if (one) "the person" else paste("all", marked, "persons")
  } else {
    paste0("the ", if (one) "person" else paste(marked, "persons"), " with the smallest p-value",
           if (!one) "s", " of the answers")
  }
  paste(c(
    paste0("Each point is a person. Dashed lines: p = ", number(alpha), ". By chance, about ", number(100 * alpha),
           "% of the persons are beyond each line."),
    if (p_adjust != "none") paste0("All p-values are before the ", .p_adjust_name(p_adjust), " correction."),
    "Above the line: the answers do not fit the model.",
    paste0("To the right of the line: the factor scores are far from the mean", if (multi_group) " of the group",
           ", which is no misfit."),
    if (any(data$beyond)) {
      paste0("Triangle: p < ", number(.person_fit_scatter_lowest(alpha)), ", beyond the end of the axis.")
    },
    if (marked) {
      paste0("Red: ", who, ".", if (!all(is.na(data$label))) {
        if (one) " Number: the row in the data." else " Numbers: their rows in the data."
      })
    },
    if (gone) paste0("Not shown: ", gone, " person", if (gone > 1L) "s", " who could not be tested.")
  ), collapse = "\n")
}
