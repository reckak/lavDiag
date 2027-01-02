#' Plot of the precision of factor scores and sum scores
#'
#' Shows the result of [score_precision()]: the standard errors of factor scores and sum scores over the
#' values of the factor, with one panel per factor and group. The lower the curve, the more precise the score.
#'
#' @section How to read the plot:
#' The x axis has the values of the factor, by default in standard deviations (SD) from its mean in the group. The y
#' axis has the standard error of the scores on the same scale: 0.5 means that the scores of persons with this
#' value of the factor scatter around it with a standard deviation of half an SD of the factor.
#'
#' * The curve of the sum scores is never below that of the factor scores. The distance between them is the precision
#'   that is lost if the items are added up without weights.
#' * With ordinal items, the curves rise where the items have no thresholds, mostly at the ends of the scale. There,
#'   most persons give the same answers, which do not tell them apart.
#' * If all items are continuous, the curves are flat.
#'
#' `secondary` adds an axis on the right from which the **same curves** can be read as conditional reliability or as
#' information. No curves are added. Both quantities follow from the standard error: with the unit SD, the
#' reliability is \eqn{1 / (1 + SE^2)} and the information \eqn{1 / SE^2}. Their values increase downward.
#'
#' The text above the panels, or the caption if there is only one, has the squared correlation (*r*\eqn{^2}) of each
#' score with the factor. It describes the precision of the score as a whole, see [score_precision()]. Please read its
#' section *Limits*, too: the curves take the parameters of the model as known.
#'
#' @section Limits of the y axis:
#' The y axis starts at 0 and ends at the highest point of the curves, but at 1.5 SD at most (with `unit = "model"`, 1.5
#' times the largest SD of the factors shown). Scores with a larger error say next to nothing about a person: their
#' conditional reliability is below 0.31. Curves that go higher are cut at the edge. Other limits can be set with, for
#' example, `+ ggplot2::coord_cartesian(ylim = c(0, 3))`; the axis on the right adapts.
#'
#' @param x Result of [score_precision()], or rows of it, for example `x[x$factor == "visual", ]`.
#' @param secondary Axis on the right: `"none"` (default), `"reliability"` for the conditional reliability or
#'   `"information"`.
#' @param unit Unit of both axes: `"sd"` (default) for standard deviations of the factor in the group, or `"model"` for
#'   the units of the model. `"model"` shows the groups at the same values of the factor: if `x` has only one factor,
#'   all panels have the same x axis. With several factors, each panel has its own. `"model"` with
#'   `secondary = "reliability"` needs the same variance of the factor in all panels.
#' @param title Optional plot title.
#'
#' @return A `ggplot2` object. Its element `data` has the rows of `x` with the columns `panel` (text above the
#'   panel), `x` and `y` (positions). Remove the caption with `+ ggplot2::labs(caption = NULL)`.
#'
#' @seealso [score_precision()] for the numbers, the method and its limits, [item_plot()] for the curves of single
#'   items.
#' @family lavDiag-visualization
#'
#' @examples
#' items  <- paste0("x", 1:6)
#' hs_ord <- lapply(lavaan::HolzingerSwineford1939[items], cut, breaks = 4, labels = FALSE) |>
#'   as.data.frame()
#' fit <- lavaan::cfa("visual =~ x1 + x2 + x3
#'                     textual =~ x4 + x5 + x6", data = hs_ord, ordered = TRUE)
#' res <- score_precision(fit)
#' score_precision_plot(res)
#' # One factor, with the conditional reliability on the right
#' score_precision_plot(res[res$factor == "textual", ], secondary = "reliability")
#' # Only factor scores, with the information on the right
#' score_precision_plot(res[res$score == "factor", ], secondary = "information")
#' @export
score_precision_plot <- function(x, secondary = c("none", "reliability", "information"), unit = c("sd", "model"),
                                 title = NULL) {
  secondary <- match.arg(secondary)
  unit      <- match.arg(unit)
  .score_precision_plot_check(x)
  meta   <- attr(x, "lavdiag_score_precision_meta", exact = TRUE)
  total  <- attr(x, "lavdiag_score_precision_total", exact = TRUE)
  rows   <- tibble::as_tibble(x)
  attr(rows, "lavdiag_score_precision_total") <- attr(rows, "lavdiag_score_precision_meta") <- NULL

  # Factors in the order of `x`, the groups of a factor side by side if every factor has all groups
  panels <- unique(rows[c(".gid", ".group", "factor")])
  panels <- panels[order(match(panels$factor, panels$factor), panels$.gid), ]
  n_groups  <- length(unique(panels$.gid))
  n_factors <- length(unique(panels$factor))
  n_col <- if (n_groups > 1L && nrow(panels) == n_groups * n_factors) {
    n_groups * max(1, round(sqrt(n_factors / n_groups)))
  }
  moments <- meta$groups[match(paste(panels$.gid, panels$factor), paste(meta$groups$.gid, meta$groups$factor)), ]
  if (unit == "model" && secondary == "reliability" && max(moments$sd)^2 / min(moments$sd)^2 - 1 > 1e-8) {
    rlang::abort(paste0(
      "`secondary = \"reliability\"` with `unit = \"model\"` needs the same variance of the factor in all panels, ",
      "because the panels share the axis. Use `unit = \"sd\"`, or plot one panel at a time."
    ))
  }

  scores <- intersect(c("factor", "sum"), rows$score)
  labels <- .score_precision_plot_labels(meta$points)
  strip  <- .score_precision_plot_strip(panels, total, scores, labels)
  at     <- match(paste(rows$.gid, rows$factor), paste(panels$.gid, panels$factor))
  sd     <- if (unit == "sd") moments$sd[at] else 1
  rows$panel <- factor(strip[at], levels = strip)
  rows$x     <- if (unit == "sd") (rows$eta - moments$mean[at]) / sd else rows$eta
  rows$y     <- rows$se / sd
  rows$score <- factor(rows$score, levels = scores)

  top <- .score_precision_plot_top * (if (unit == "sd") 1 else max(moments$sd))
  top <- min(top, max(rows$y))
  several <- length(scores) > 1L
  kinds   <- .score_precision_plot_kinds
  name    <- if (several) "Standard error" else paste("Standard error of", tolower(labels[[scores]]))
  p <- ggplot2::ggplot(rows, ggplot2::aes(x = .data$x, y = .data$y, colour = .data$score,
                                          linetype = .data$score)) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::scale_colour_manual(name = NULL, values = kinds$colour, labels = labels,
                                 guide = if (several) "legend" else "none") +
    ggplot2::scale_linetype_manual(name = NULL, values = kinds$linetype, labels = labels,
                                   guide = if (several) "legend" else "none") +
    ggplot2::scale_y_continuous(
      expand   = ggplot2::expansion(mult = c(0, 0.05)),
      sec.axis = if (secondary == "none") ggplot2::waiver() else {
        .score_precision_plot_axis(secondary, if (unit == "sd") 1 else moments$sd[1L]^2, unit)
      }
    ) +
    # `default`: no message if the user adds other limits
    ggplot2::coord_cartesian(ylim = c(0, top), default = TRUE) +
    # Groups are compared at the same values of a factor; several factors have units of their own
    ggplot2::facet_wrap(ggplot2::vars(.data$panel), ncol = n_col,
                        scales = if (unit == "model" && n_factors > 1L) "free_x" else "fixed") +
    ggplot2::labs(
      x = if (unit == "model") "Factor (units of the model)" else {
        paste0("Factor (SDs from the mean", if (!all(is.na(panels$.group))) " of the group", ")")
      },
      y = paste0(name, if (unit == "sd") " (SDs of the factor)" else " (units of the model)")
    ) +
    # Long enough to show the dashes; room between the labels of neighboring x axes
    ggplot2::theme(legend.key.width = ggplot2::unit(28, "pt"), panel.spacing.x = ggplot2::unit(12, "pt"))
  p <- p |>
    .plot_add_italics(c("strip.text", "strip.text.x"), .score_precision_plot_italic) |>
    .plot_add_italics(c("axis.title", "axis.title.x", "axis.title.y"), .sd_italic) |>
    .plot_add_caption(.score_precision_plot_caption(panels, total, scores, labels))
  # `.plot_add_caption()` sets the italics of p-values, which this caption does not have
  p <- .plot_add_italics(p, "plot.caption", .score_precision_plot_italic)
  if (!is.null(title)) p <- p + ggplot2::labs(title = title)
  p
}
