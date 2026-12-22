#' Hopper plot with a reference band
#'
#' Draws the result of `.hopper_reference()` for [hopper_plot()]: a ribbon from
#' zero to the upper limit, a dashed line for the median of the simulated values,
#' and the observed line and points of the plot without a reference on top. The
#' pairs are placed on the x axis by their rank within the group; neither the
#' order of the rows nor `abs_cor`, which can have ties, plays a role.
#'
#' A line or a ribbon cannot be drawn from a single position. In panels with one
#' rank (`n_max = 1`, or a group with one pair), the band is a bar from zero to the
#' limit and the median a dashed segment across the bar.
#'
#' @param ref Tibble from `.hopper_reference()`.
#' @param band `"simultaneous"` or `"pointwise"`, the column with the limit.
#' @param multi_group `TRUE` for one panel per group.
#' @param sep Separator of pair and group in the labels, see [hopper_plot()].
#' @param guide Layer drawn between the band and the data, or `NULL`.
#' @return A ggplot object without title and caption.
#' @keywords internal
#' @noRd
.hopper_plot_band <- function(ref, band, multi_group, sep, guide = NULL) {
  df <- dplyr::mutate(
    ref,
    limit = .data[[band]],
    sign  = ifelse(.data$cor < 0, "Negative", "Positive"),
    pair  = if (multi_group) {
      .reorder_within(.data$pair, .data$rank, .data$group, sep = sep)
    } else {
      stats::reorder(.data$pair, .data$rank)
    }
  )
  several <- df$group %in% df$group[df$rank > 1L]   # panels with more than one rank
  many <- df[several, ]
  one  <- df[!several, ]

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$pair, y = .data$abs_cor)) +
    list(
      if (nrow(many)) ggplot2::geom_ribbon(
        ggplot2::aes(ymin = 0, ymax = .data$limit, group = 1),
        data = many, fill = "grey50", alpha = 0.3
      ),
      if (nrow(one)) ggplot2::geom_col(
        ggplot2::aes(y = .data$limit),
        data = one, position = "identity", width = 0.3, fill = "grey50", alpha = 0.3
      ),
      guide,
      if (nrow(many)) ggplot2::geom_line(
        ggplot2::aes(y = .data$median, group = 1),
        data = many, linetype = "dashed", colour = "grey30"
      ),
      if (nrow(one)) ggplot2::geom_errorbar(
        ggplot2::aes(ymin = .data$median, ymax = .data$median),
        data = one, width = 0.3, linetype = "dashed", colour = "grey30"
      ),
      if (nrow(many)) ggplot2::geom_line(ggplot2::aes(group = 1), data = many)
    ) +
    ggplot2::geom_point(ggplot2::aes(color = .data$sign), size = 5) +
    ggplot2::labs(
      y = "Absolute residual correlation",
      x = "Variable pair",
      color = "Sign"
    ) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1))

  if (multi_group) {
    p <- p +
      ggplot2::facet_wrap(~group, scales = "free_x") +
      ggplot2::scale_x_discrete(
        labels = function(x) vapply(strsplit(x, sep, fixed = TRUE), `[`, "", 1L)
      )
  }
  p
}

#' Caption that explains the reference band of hopper_plot()
#' @inheritParams .hopper_plot_band
#' @param reference `"robust"` or `"normal"`.
#' @param level Coverage of the limit.
#' @return Single string.
#' @keywords internal
#' @noRd
.hopper_plot_caption <- function(reference, band, level, multi_group) {
  paste0(
    "Expected under a correct model (",
    switch(reference, robust = "robust", normal = "normal-theory"), " reference):\n",
    "shaded up to the ", band, " ", format(100 * level), "% limit",
    if (multi_group && band == "simultaneous") " (joint over all groups)",
    ", dashed line = median"
  )
}
