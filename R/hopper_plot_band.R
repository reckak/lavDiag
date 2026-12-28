#' Reference band of hopper_plot()
#'
#' The layers below the observed line and points: a ribbon from zero to the upper limit and a dashed
#' line for the median of the simulated values.
#'
#' A line or a ribbon cannot be drawn from a single position. In panels with one
#' rank (`n_max = 1`, or a group with one pair), the band is a bar from zero to the
#' limit and the median a dashed segment across the bar.
#'
#' @param df Tibble from `.hopper_plot_data()` with the columns `limit` and `median`.
#' @param guide Layer drawn between the band and the median, or `NULL`.
#' @return List of layers.
#' @keywords internal
#' @noRd
.hopper_plot_band <- function(df, guide = NULL) {
  several <- df$group %in% df$group[df$rank > 1L]   # panels with more than one rank
  many <- df[several, ]
  one  <- df[!several, ]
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
    )
  )
}

#' Caption that explains the reference band of hopper_plot()
#' @param reference `"robust"` or `"normal"`.
#' @param band `"simultaneous"` or `"pointwise"`.
#' @param level Coverage of the limit.
#' @param multi_group `TRUE` for one panel per group.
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
