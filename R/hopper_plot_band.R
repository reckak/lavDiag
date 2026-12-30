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

#' Caption that explains the reference band of hopper_plot(), with the p-values
#' @param ref Tibble from `.hopper_reference()`.
#' @param reference `"robust"` or `"normal"`.
#' @param band `"simultaneous"` or `"pointwise"`.
#' @param level Coverage of the limit.
#' @param multi_group `TRUE` for one panel per group.
#' @return Single string.
#' @keywords internal
#' @noRd
.hopper_plot_caption <- function(ref, reference, band, level, multi_group) {
  paste0(
    "Expected under a correct model (",
    switch(reference, robust = "robust", normal = "normal-theory"), " reference):\n",
    "shaded up to the ", band, " ", format(100 * level), "% limit",
    if (multi_group && band == "simultaneous") " (joint over all groups)",
    ", dashed line = median\n",
    .hopper_tests_caption(ref, level, multi_group)
  )
}

#' Sentence of the caption about the two tests of `.hopper_reference()`
#'
#' With one residual per group there is only one test. With several groups the sentence is too long
#' for one line of a plot that is 7 inches wide.
#' @inheritParams .hopper_plot_caption
#' @return Single string.
#' @keywords internal
#' @noRd
.hopper_tests_caption <- function(ref, level, multi_group) {
  n         <- max(ref$rank)
  largest   <- paste0("largest residual", if (multi_group) " per group")
  p_largest <- .hopper_caption_p(ref$p_largest[1], level)
  if (n == 1L) {
    return(paste0("Test of the ", largest, ": p ", p_largest,
                  if (multi_group) " (joint over all groups)"))
  }
  paste0(
    "Envelope test of the ", n, " largest residuals", if (multi_group) " per group", ": p ",
    .hopper_caption_p(ref$p_value[1], level), if (multi_group) ",\n" else "; ",
    largest, " alone: p ", p_largest, if (multi_group) " (both joint over all groups)"
  )
}

#' Format a p-value for the caption
#'
#' Three decimals. There are more if the rounded value, or the bound of a very small one, would not
#' show on which side of `1 - level` the p-value is: with `level = 0.95`, 0.0504 stays 0.0504.
#' @param p Single p-value.
#' @param level 1 minus the significance level. The test rejects if `p <= 1 - level`.
#' @return Single string that begins with `=` or `<`.
#' @keywords internal
#' @noRd
.hopper_caption_p <- function(p, level) {
  alpha  <- 1 - level + 1e-8   # rounding error of 1 - level, as in .envelope_n_out()
  digits <- 3
  while (10^-digits > alpha || (round(p, digits) <= alpha) != (p <= alpha)) digits <- digits + 1
  if (p < 10^-digits) paste("<", .fnum(10^-digits, digits)) else paste("=", .fnum(p, digits))
}
