# Internal helpers of item_fit_plot(): checks, the numbers that are drawn, and the text of the
# panels and of the caption. The mean residuals come from the attribute `lavdiag_item_fit_bins` of
# the result of item_fit(). What only a result with Q1 needs is in item_fit_q1.R.

#' Rows of the result of item_fit() to plot, one per panel
#'
#' @param x,items Arguments of item_fit_plot().
#' @return Rows of `x` in the order of the panels: items in the order of `items` or of their first
#'   row in `x`, the groups of an item together in the order of the model. Aborts if `x` cannot
#'   be plotted.
#' @noRd
#' @keywords internal
.item_fit_plot_rows <- function(x, items) {
  bins <- attr(x, "lavdiag_item_fit_bins", exact = TRUE)
  if (!is.data.frame(x) || is.null(bins) || is.null(attr(x, "lavdiag_item_fit_meta", exact = TRUE)) ||
      !all(c(".gid", ".group", "item", "p_value", "p_adjusted") %in% names(x))) {
    rlang::abort(paste0(
      "`x` must be the table that item_fit() returns, or rows of it chosen with `[` or ",
      "dplyr::filter(). Other operations can remove its attributes, which hold the mean residuals."
    ))
  }
  if (!nrow(x)) rlang::abort("There is nothing to plot: `x` has no rows.")
  unit <- .item_fit_unit(x$.gid, x$item)
  # The units of a result with Q1, or of one with another test
  known <- c(dimnames(bins$simulated)[[3L]], colnames(bins$largest))
  if (anyDuplicated(unit) || !all(unit %in% known)) {
    rlang::abort("The rows of `x` must be different rows of one result of item_fit().")
  }
  if (is.null(items)) {
    items <- unique(x$item)
  } else if (!is.character(items) || !length(items)) {
    rlang::abort("`items` must be NULL or a character vector with names of items.")
  } else if (!all(items %in% x$item)) {
    rlang::abort(paste0("`items` not found in `x`: ",
                        paste(setdiff(items, x$item), collapse = ", "), "."))
  }
  x <- x[x$item %in% items, ]
  x[order(match(x$item, items), x$.gid), ]
}

#' Points and band of one panel
#'
#' The band is 0 -/+ width times the standard error. The simultaneous band and the test "max" use the same reference:
#' the p-value (1 + number of values >= T) / (R + 1) is at most 1 - level exactly if T, the largest
#' standardized residual, is above the value number (1 - level) (R + 1) from the top.
#'
#' @param observed Rows of the attribute's `observed` for the item and group.
#' @param largest Column of the attribute's `largest`: largest standardized residual in R simulated results.
#' @param band,level Arguments of item_fit_plot().
#' @return Tibble with one row per bin: `bin`, `expected`, `resid`, `lower`, `upper` and `outside`.
#' @noRd
#' @keywords internal
.item_fit_plot_panel <- function(observed, largest, band, level) {
  if (band == "simultaneous") {
    # The constant absorbs the rounding error of 1 - level
    k <- floor((1 - level) * (length(largest) + 1) + 1e-8)
    if (k < 1) {
      rlang::abort(sprintf("`level = %s` is too high for a simultaneous band from %d simulated values; the highest is %s.",
                           format(level, digits = 10), length(largest), format(1 - 1 / (length(largest) + 1), digits = 10)))
    }
    width <- sort(largest, decreasing = TRUE)[k]
  } else {
    width <- stats::qnorm((1 + level) / 2)
  }
  limit <- width * observed$se
  tibble::tibble(
    bin      = observed$bin,
    expected = observed$expected,
    resid    = observed$resid,
    lower    = -limit,
    upper    = limit,
    outside  = abs(observed$resid) > limit
  )
}

#' Text above a panel: item, group, test and p-values
#' @param x Rows of the result of item_fit().
#' @param p_adjust Method of the correction, see item_fit().
#' @param test Name of the test, see item_fit().
#' @return Character vector with one string of two lines per row.
#' @noRd
#' @keywords internal
.item_fit_plot_strip <- function(x, p_adjust, test) {
  p <- paste0(if (test != "q1") paste0(test, ": "), "p ", .fnum(x$p_value, pvalue = TRUE))
  if (p_adjust != "none") p <- paste0(p, ", corrected ", .tooltip_p(x$p_adjusted))
  # Only an item with Q1 is shown without a p-value
  paste0(x$item, ifelse(is.na(x$.group), "", paste0(", ", x$.group)), "\n",
         ifelse(is.na(x$p_value), "Q1 not defined, no p-value", p))
}

#' Band of the panels
#'
#' A ribbon needs two neighbouring bins. A bin whose neighbours have no band, or the only bin of a
#' panel, gets a bar.
#'
#' @param df Data of the plot: rows of `.item_fit_plot_panel()` with the column `panel`.
#' @return List of layers.
#' @noRd
#' @keywords internal
.item_fit_plot_band <- function(df) {
  # Neighbouring bins with a band share a number
  df$run <- cumsum(is.na(df$lower) | !duplicated(df$panel))
  df     <- df[!is.na(df$lower), ]
  many   <- df$run %in% df$run[duplicated(df$run)]
  limits <- ggplot2::aes(ymin = .data$lower, ymax = .data$upper, group = .data$run)
  list(
    if (any(many)) ggplot2::geom_ribbon(limits, data = df[many, ], fill = "grey50", alpha = 0.3),
    if (any(!many)) ggplot2::geom_linerange(limits, data = df[!many, ], colour = "grey50",
                                            alpha = 0.3, linewidth = 6)
  )
}

#' Caption of item_fit_plot()
#' @param band,level Arguments of item_fit_plot().
#' @param meta Attribute `lavdiag_item_fit_meta` of the result of item_fit().
#' @return Single string.
#' @noRd
#' @keywords internal
.item_fit_plot_caption <- function(band, level, meta) {
  about_p <- if (meta$test == "q1") {
    "the test with Q1, which can disagree with the band"
  } else if (meta$test == "sum") {
    "the test \"sum\", which can disagree with the band"
  } else if (band == "simultaneous") {
    paste0("the test \"max\", at most ", format(1 - level), " if and only if a point is outside the band")
  } else {
    "the test \"max\", which belongs to the simultaneous band"
  }
  paste0(
    "Shaded: ", band, " ", format(100 * level), "% band of each panel",
    if (meta$test == "q1") paste0(", from ", meta$n_sim, " simulated datasets"), "\n",
    "Filled points: outside the band\n",
    "p = p-value of ", about_p,
    if (meta$p_adjust != "none") paste0("\ncorrected = after the ", .p_adjust_name(meta$p_adjust), " correction")
  )
}
