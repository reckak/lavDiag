#' Plot of the mean residuals of single items
#'
#' Shows where the responses to an item deviate from the item curve of the model. For every item
#' (and group) in the result of [item_fit()], the plot has one panel with the mean residuals in 20
#' bins of the latent variable, and a band that shows how large they would be if the model were correct.
#' Everything comes from the result of [item_fit()], so nothing is simulated or fitted again.
#'
#' @section How to read the plot:
#' The latent variable is divided into 20 bins that are equally probable under the model; see *How the test
#' works* in [item_fit()]. Ordinal items can have fewer points, because bins in which the model is almost certain of the answer are
#' joined with the bins next to them. For each bin, the plot shows
#'
#' * on the x axis, the mean expected value of the item;
#' * on the y axis, the mean residual, observed minus expected value, corrected for the fact that the
#'   parameters were estimated from the same data. Where there are far fewer cases than the model expects (less than half,
#'   for example because the latent variable is skewed), residual and band are divided by half of the expected
#'   number, so that a bin with hardly any case does not stretch the axis.
#'
#' A point above the dashed line at zero
#' means that the observed responses in this bin are higher on average than the model expects, a
#' point below the line that they are lower. For example, if the residuals are negative at both
#' ends and positive in the middle, the observed responses lie below the item curve of the model
#' for low and high expected values, and above it in between.
#'
#' Adjacent points are not independent, because the answers of a case do not show exactly in which bin it
#' belongs. A smooth line is therefore no sign of a misfit by itself; compare it with the band.
#'
#' The y axis is the same in all panels, so the sizes of the residuals can be compared, provided
#' that the items have comparable units. By default, each panel has its own x axis. For items with the
#' same response scale, `common_x = TRUE` gives all panels the same x axis, so that the ranges of the
#' expected values can be compared, too: other things being equal, an item with a weaker loading has
#' a narrower range.
#'
#' @section The band:
#' The band is the standard deviation that the mean residual of a bin has under the model, times a factor.
#'
#' * `band = "simultaneous"` (default) covers all bins of a panel at once: if the model is correct,
#'   all points of a panel are inside with a probability of about `level`. The factor comes from the simulated values of the
#'   largest standardized residual in [item_fit()]. The band does not cover all
#'   panels at once and is not corrected for their number, so among many items of a correct model
#'   some have a point outside.
#' * `band = "pointwise"` covers one bin at a time; the factor is the quantile of the normal distribution, 1.96 for
#'   `level = 0.95`. An item of a correct model then often has a point outside.
#'
#' @section Band and test:
#' The p-value above a panel belongs to the test named in front of it. It decides about the item; the band shows
#' where the item deviates.
#'
#' * With `test = "max"` in [item_fit()], the test and the simultaneous band always agree: an item has a point outside the 95% band
#'   exactly if its p-value, not corrected, is at most 0.05.
#' * With `test = "sum"` (the default there) they can disagree, because the test adds up the squared residuals of
#'   all bins. Several moderate deviations can then lead to a small p-value although no point is outside, and a single large one
#'   can be outside without a small p-value. In a simulation (`dev/simulations/item-fit-confirm` of the source repository
#'   <https://github.com/reckak/lavDiag>), both said the same for 96% of the items that follow the model and for 89% of the
#'   misfitting ones, at the level 0.05 and not corrected.
#'
#' @section Results with Q1:
#' For some models [item_fit()] still uses the older test with Q1; the column `test` is then `"q1"`. The bins
#' are groups of cases of about equal size, ordered by their expected value given plausible values, and the points are averages over the
#' draws of the plausible values. The band comes from the datasets that were simulated from the model and to which the model
#' was fitted again. The simultaneous band is a global envelope with the extreme rank length ordering (Myllymäki &
#' Mrkvička, 2024), the pointwise one consists of quantiles. Its edges are uneven because the number of simulated datasets
#' (`n_sim` in [item_fit()]) is small; a 95% band needs at least 19 datasets (simultaneous) or 39 (pointwise). Q1 and the band can
#' disagree, as with `test = "sum"`. In a small simulation (`dev/simulations/item-fit-plot-band`), they came to the same decision for about
#' 95% of the items of correct models and for 80 to 83% of the items with a curved relation to the factor.
#'
#' @param x Result of [item_fit()], or rows of it, for example `x[x$p_adjusted < 0.05, ]`. Each row
#'   becomes one panel.
#' @param items `NULL` (default) for all items in `x`, or a character vector with the names of the
#'   items to show, in the order of the panels.
#' @param band `"simultaneous"` (default) or `"pointwise"`; see section *The band*.
#' @param level Single number between 0 and 1 (default 0.95); the coverage of the band.
#' @param title Optional plot title.
#' @param common_x `FALSE` (default) for an x axis of its own in each panel, `TRUE` for the same x
#'   axis in all panels. `TRUE` suits items with the same response scale; with items in different units it
#'   squeezes some panels. The y axis is the same in all panels in both cases.
#'
#' @return A `ggplot2` object with one panel per row of `x`: items in the order of `items` or of
#'   their first row in `x`, and the groups of an item one after another, in the order of the model.
#'   They stand side by side if every item shown has all groups. The text above a panel has the
#'   item, the group in multi-group models, the test with its p-value and, unless [item_fit()] was
#'   called with `p_adjust = "none"`, the corrected p-value. Filled points are outside the band. Items that
#'   [item_fit()] could not test (`NA` in the column `statistic`) are left out with a warning.
#'   With Q1, there is no band at a bin that is empty in a simulated dataset, which can happen with fewer
#'   cases than bins. A caption explains the plot; remove it with `+ ggplot2::labs(caption = NULL)`.
#'   The *p* above the panels and in the caption is italic unless you add a complete theme such as
#'   [ggplot2::theme_bw()] or, for the caption, change the theme element `plot.caption`.
#'
#' @references
#' Myllymäki, M., & Mrkvička, T. (2024). GET: Global envelopes in R. *Journal of
#' Statistical Software*, 111(3), 1-40. \doi{10.18637/jss.v111.i03}
#'
#' @seealso [item_fit()] for the test, [item_data()] and [item_plot()] for the empirical curves of
#'   the items next to those of the model
#' @family lavDiag-visualization
#'
#' @examples
#' \donttest{
#' fit <- lavaan::cfa('textual =~ x4 + x5 + x6', data = lavaan::HolzingerSwineford1939,
#'                    meanstructure = TRUE)
#' # With this test, the p-value and the band always agree
#' res <- item_fit(fit, test = "max", seed = 1)
#' item_fit_plot(res)
#' item_fit_plot(res, items = "x5", band = "pointwise")
#' # The same x axis in all panels
#' item_fit_plot(res, common_x = TRUE)
#' }
#' @export
item_fit_plot <- function(x, items = NULL, band = c("simultaneous", "pointwise"), level = 0.95,
                          title = NULL, common_x = FALSE) {
  band <- match.arg(band)
  .mi_check_share(level, "level")
  .check_flag(common_x, "common_x")
  rows <- .item_fit_plot_rows(x, items)
  bins <- attr(x, "lavdiag_item_fit_bins", exact = TRUE)
  meta <- attr(x, "lavdiag_item_fit_meta", exact = TRUE)
  obs  <- split(bins$observed, .item_fit_unit(bins$observed$.gid, bins$observed$item))

  # Items whose latent variable has no test have no residuals
  unit  <- .item_fit_unit(rows$.gid, rows$item)
  shown <- unit %in% names(obs)
  if (!any(shown)) rlang::abort("There is nothing to plot: item_fit() could not test these items.")
  if (!all(shown)) {
    rlang::warn(paste0("Not shown, because item_fit() could not test them: ",
                       paste(unique(rows$item[!shown]), collapse = ", "), "."))
  }
  rows <- rows[shown, ]
  unit <- unit[shown]

  if (meta$test == "q1") {
    .item_fit_plot_check_n_sim(meta$n_sim, band, level)
    panel <- function(u) {
      # A matrix also for a single simulated dataset
      .item_fit_plot_panel_q1(obs[[u]], matrix(bins$simulated[, , u], nrow = meta$n_sim), band, level)
    }
  } else {
    panel <- function(u) .item_fit_plot_panel(obs[[u]], bins$largest[, u], band, level)
  }
  strip <- .item_fit_plot_strip(rows, meta$p_adjust, meta$test)
  df <- dplyr::bind_rows(lapply(seq_along(unit), function(i) {
    tibble::tibble(
      panel = factor(strip[i], levels = strip),
      .gid = rows$.gid[i], .group = rows$.group[i], item = rows$item[i],
      panel(unit[i])
    )
  }))

  # Groups of an item side by side, if every item has all groups
  n_groups <- length(unique(rows$.gid))
  n_items  <- length(unique(rows$item))
  n_col    <- if (n_groups > 1L && nrow(rows) == n_groups * n_items) {
    n_groups * max(1, round(sqrt(n_items / n_groups)))
  }

  # A line cannot be drawn from a single point
  several <- df[df$panel %in% df$panel[duplicated(df$panel)], ]
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$expected, y = .data$resid)) +
    .item_fit_plot_band(df) +
    list(
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey30"),
      if (nrow(several)) ggplot2::geom_line(data = several),
      # Shape 21 has a filling, which hides the line behind an open point
      ggplot2::geom_point(ggplot2::aes(shape = .data$outside), size = 2.5, fill = "white")
    ) +
    ggplot2::scale_shape_manual(values = c(`TRUE` = 19, `FALSE` = 21), guide = "none") +
    ggplot2::facet_wrap(ggplot2::vars(.data$panel), scales = if (common_x) "fixed" else "free_x",
                        ncol = n_col) +
    ggplot2::labs(x = "Expected value of the item (mean of the bin)",
                  y = "Mean residual (observed minus expected)") +
    # Room between the labels of neighbouring x axes
    ggplot2::theme(panel.spacing.x = ggplot2::unit(12, "pt"))
  p <- .plot_add_italics(p, c("strip.text", "strip.text.x"), .caption_italic) |>
    .plot_add_caption(.item_fit_plot_caption(band, level, meta))
  if (!is.null(title)) p <- p + ggplot2::labs(title = title)
  p
}
