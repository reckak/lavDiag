# Internal helpers of item_fit_plot(): checks, the numbers that are drawn, and the text of the
# panels and of the caption. The mean residuals come from the attribute `lavdiag_item_fit_bins` of
# the result of item_fit() (item_fit_helpers.R).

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
  if (anyDuplicated(unit) || !all(unit %in% dimnames(bins$simulated)[[3L]])) {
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

#' Stop if there are too few simulated datasets for the band
#'
#' Of the n_sim + 1 curves, the simultaneous band must be able to leave out one, as in
#' `.envelope_n_out()`; the pointwise band needs one value beyond each of its two limits.
#'
#' @param n_sim Number of simulated datasets.
#' @param band,level Arguments of item_fit_plot().
#' @return Invisibly `NULL`; aborts if there are too few.
#' @noRd
#' @keywords internal
.item_fit_plot_check_n_sim <- function(n_sim, band, level) {
  alpha  <- 1 - level
  needed <- if (band == "simultaneous") 1 else 2
  # The constant absorbs the rounding error of alpha, as in `.envelope_n_out()`
  if (alpha * (n_sim + 1) + 1e-8 >= needed) return(invisible(NULL))
  rlang::abort(sprintf(
    paste0("%d simulated datasets are too few for a %s band with `level = %s`. Run item_fit() ",
           "with `n_sim` of at least %.0f or lower `level`."),
    n_sim, band, format(level), ceiling(needed / alpha - 1e-8) - 1
  ))
}

#' Points and band of one panel
#'
#' Bins without a mean residual in the observed or in some simulated dataset (possible with fewer
#' cases than bins or with equal expected values) have no band; the band is that of the
#' other bins.
#'
#' @param observed Rows of the attribute's `observed` for the item and group.
#' @param simulated Matrix, simulated datasets in rows, bins in columns.
#' @param band,level Arguments of item_fit_plot().
#' @return Tibble with one row per bin that has observed cases: `bin`, `expected`, `resid`, `lower`
#'   and `upper` (`NA` without a band) and `outside`.
#' @noRd
#' @keywords internal
.item_fit_plot_panel <- function(observed, simulated, band, level) {
  n_bins <- ncol(simulated)
  resid  <- .item_fit_curve(observed, "resid", n_bins)
  lower  <- upper <- rep(NA_real_, n_bins)
  used   <- which(is.finite(resid) & colSums(!is.finite(simulated)) == 0)
  if (length(used)) {
    sim <- simulated[, used, drop = FALSE]
    if (band == "simultaneous") {
      env <- .global_envelope(resid[used], sim, level, "two.sided")
      lower[used] <- env$lower
      upper[used] <- env$upper
    } else {
      # Type 6: the quantile p is the value number p (n + 1) of n ordered values
      limits <- apply(sim, 2L, stats::quantile, probs = (1 + c(-1, 1) * level) / 2, type = 6,
                      names = FALSE)
      lower[used] <- limits[1L, ]
      upper[used] <- limits[2L, ]
    }
  }
  tibble::tibble(
    bin      = seq_len(n_bins),
    expected = .item_fit_curve(observed, "expected", n_bins),
    resid    = resid,
    lower    = lower,
    upper    = upper,
    # The limits of the envelope are values of the curves themselves, the observed one included,
    # so this comparison is exact: a point on the limit is not outside
    outside  = !is.na(lower) & (resid < lower | resid > upper)
  )[!is.na(resid), ]
}

#' Text above a panel: item, group and p-values
#' @param x Rows of the result of item_fit().
#' @param p_adjust Method of the correction, see item_fit().
#' @return Character vector with one string of two lines per row.
#' @noRd
#' @keywords internal
.item_fit_plot_strip <- function(x, p_adjust) {
  p <- paste0("p ", .fnum(x$p_value, pvalue = TRUE))
  if (p_adjust != "none") p <- paste0(p, ", corrected ", .tooltip_p(x$p_adjusted))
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
#' @param n_sim Number of simulated datasets.
#' @param p_adjust Method of the correction, see item_fit().
#' @return Single string.
#' @noRd
#' @keywords internal
.item_fit_plot_caption <- function(band, level, n_sim, p_adjust) {
  paste0(
    "Shaded: ", band, " ", format(100 * level), "% band of each panel, from ", n_sim,
    " simulated datasets\n",
    "Filled points: outside the band\n",
    "p = p-value of the test with Q1, which can disagree with the band",
    if (p_adjust != "none") paste0("\ncorrected = after the ", .p_adjust_name(p_adjust), " correction")
  )
}
