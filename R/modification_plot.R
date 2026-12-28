#' Plot of the largest modification indices or expected parameter changes
#'
#' Shows the parameters with the largest modification indices, or with the largest
#' standardized expected parameter changes (EPC), ordered from the largest. In
#' multi-group models each group has its own panel. All numbers are those of
#' [modification_indices()] for the same arguments.
#'
#' @section What the two plots show:
#' * `y = "mi"` shows the modification index: how strong the evidence is that the fixed
#'   parameter is not zero (or not equal to its fixed value). The index grows with the
#'   sample size, so a large index does not mean a large misspecification. The plot shows
#'   the scaled index if lavaan returns one; the title of the axis says which index it is.
#' * `y = "epc"` shows the size of the expected change, `abs(sepc_all)`, with its
#'   confidence interval. A large change with a wide interval is only an imprecise
#'   estimate. Ordering by size brings such estimates to the front, so read the point
#'   together with its interval.
#'
#' The y axis starts at zero, or below it if an interval does, so the heights can be compared.
#' The color shows the sign of the EPC in both plots.
#'
#' @section Significance:
#' * The dashed line in the plot of the indices is the critical value of one test. A table
#'   often has dozens of parameters. Some of them can be expected to exceed the line even if
#'   the model is correct.
#' * Filled points are the parameters that are significant after the correction for multiple
#'   testing (`p_adjusted` below `1 - level`). The correction covers all parameters in the
#'   table of [modification_indices()], not only the ones shown, so it does not depend on
#'   `n_max`. In multi-group models each group is corrected separately.
#' * The confidence intervals are not corrected for multiple testing. An open point can
#'   therefore have an interval without zero.
#'
#' For the estimators ULS and DWLS without robust standard errors or a scaled test, the index
#' does not have a chi-square distribution. [modification_indices()] then warns, and the plot
#' has no dashed line, no intervals and no distinction between filled and open points.
#'
#' @section Intervals and marks of the EPC:
#' The intervals are `epc_lower` and `epc_upper`, multiplied by `sepc_all / epc`. This factor
#' is treated as known, as in the power of [modification_indices()]. For negative changes the
#' interval is mirrored, so that it surrounds the absolute value. A lower limit below zero means
#' that the interval contains zero. A parameter without a standard error has no interval.
#'
#' The short horizontal marks show `delta`, the smallest change that matters. It can differ
#' between operators. Variances and response scales are left out with `y = "epc"`, because
#' `sepc_all` is not a standardized change for them.
#'
#' @section How to read the order:
#' Equivalent changes of a model have the same index. A visible step ("elbow") between the
#' first points and the rest therefore does not show which change is the right one. See
#' *How to use the results* in [modification_indices()] before you change a model.
#'
#' [hopper_plot()] complements this plot. It shows residual correlations, which belong to
#' pairs of variables; the indices belong to parameters. One omitted parameter can leave
#' residuals in several pairs, and the parameter with a large index need not belong to the
#' pair with the largest residual.
#'
#' The form of the plot follows the hopper plot of Fife et al. (2023, p. 1460), who
#' proposed it for residuals. Its use for modification indices and expected parameter changes
#' is an extension of this package, not their proposal.
#'
#' @param fit A fitted `lavaan` object with one or several groups. Multilevel models are not
#'   supported.
#' @param y What the y axis shows: `"mi"` (default) for the modification index or `"epc"` for
#'   the absolute standardized EPC with its confidence interval.
#' @param n_max Single whole number, at least 1 (default 15); the number of parameters to show,
#'   in multi-group models per group.
#' @param title Optional plot title.
#' @param level Number between 0 and 1. `1 - level` is the significance level of the dashed line
#'   and of the filled points; `level` is the confidence level of the intervals.
#' @param delta The smallest misspecification that matters, as a standardized parameter; drawn as
#'   marks with `y = "epc"` and not used with `y = "mi"`. Either a vector with operators as names
#'   or one number without a name for all operators. Operators that are not named get no mark.
#' @param abbreviate `FALSE` (default) for the full names of the variables, `TRUE` for names
#'   shortened to about 8 characters, or a single whole number, at least 1, for another length.
#'   Different names stay different, so some can be longer. A name has the same short form in all
#'   plots of a model with the same length. [modification_indices()] has the full names; with
#'   `y = "mi"` the points are in the order of its rows.
#' @inheritParams modification_indices
#'
#' @return A `ggplot2` object. A caption describes the lines and the points; remove it with
#'   `+ ggplot2::labs(caption = NULL)`. A model without parameters to show, for example a
#'   saturated one, is an error.
#'
#' @references
#' Fife, D. A., Brunwasser, S. M., & Merkle, E. C. (2023). Seeing the impossible:
#' Visualizing latent variable models with flexplavaan. *Psychological Methods, 28*(6),
#' 1456-1477. \doi{10.1037/met0000468}
#'
#' Saris, W. E., Satorra, A., & van der Veld, W. M. (2009). Testing structural
#' equation models or detection of misspecifications? *Structural Equation
#' Modeling, 16*(4), 561-582. \doi{10.1080/10705510903203433}
#'
#' @seealso [modification_indices()] for the numbers as a table, with power and a decision;
#'   [hopper_plot()] for the largest residual correlations.
#' @family lavDiag-visualization
#' @importFrom rlang .data
#'
#' @examples
#' HS.model <- '
#'   visual  =~ x1 + x2 + x3
#'   textual =~ x4 + x5 + x6
#'   speed   =~ x7 + x8 + x9
#' '
#' fit <- lavaan::cfa(HS.model, data = lavaan::HolzingerSwineford1939,
#'                    estimator = "MLR")
#' modification_plot(fit)
#'
#' # Size of the changes, with confidence intervals
#' modification_plot(fit, y = "epc")
#'
#' # Cross-loadings only: the correction covers these parameters only
#' modification_plot(fit, op = "=~", n_max = 10)
#'
#' # Long names of variables can be shortened, here to about 4 characters
#' modification_plot(fit, abbreviate = 4)
#'
#' # Multi-group model: one panel per school
#' fit_mg <- lavaan::cfa(HS.model, data = lavaan::HolzingerSwineford1939,
#'                       estimator = "MLR", group = "school")
#' modification_plot(fit_mg, n_max = 10)
#'
#' @export
modification_plot <- function(fit, y = c("mi", "epc"), op = NULL, n_max = 15, title = NULL,
                              p_adjust = "holm", level = 0.95,
                              delta = c("=~" = 0.4, "~" = 0.1, "~~" = 0.1),
                              abbreviate = FALSE) {
  .assert_lavaan_fit(fit)
  y <- match.arg(y)
  if (!.resid_ref_is_whole(n_max, 1)) {
    rlang::abort("`n_max` must be a single whole number of at least 1.")
  }
  if (isTRUE(abbreviate)) abbreviate <- 8
  if (!isFALSE(abbreviate) && !.resid_ref_is_whole(abbreviate, 1)) {
    rlang::abort("`abbreviate` must be TRUE, FALSE or a single whole number of at least 1.")
  }

  tab <- modification_indices(fit, op = op, p_adjust = p_adjust, level = level, delta = delta)
  if (nrow(tab) == 0L) {
    rlang::abort(paste0(
      "There is nothing to plot: the model has no fixed parameter that could be freed",
      if (!is.null(op)) " with an operator in `op`", "."
    ))
  }
  # The names of the model, not of the table: the short forms then do not depend on `op`
  short <- if (!isFALSE(abbreviate)) {
    .mi_plot_short(c(lavaan::lavNames(fit, "ov"), lavaan::lavNames(fit, "lv")), abbreviate)
  }
  df <- .mi_plot_data(tab, y, n_max, level, short)
  if (nrow(df) == 0L) {
    rlang::abort(if (y == "mi") {
      "There is nothing to plot: no parameter has a finite modification index."
    } else {
      paste0("There is nothing to plot: no parameter has a standardized expected change. ",
             "Variances and response scales do not have one; use `y = \"mi\"` for them.")
    })
  }

  # The abbreviations that modification_indices() accepted
  p_adjust <- match.arg(p_adjust, stats::p.adjust.methods)
  p <- .mi_plot_draw(df, y, level, corrected = p_adjust != "none") +
    ggplot2::labs(caption = .mi_plot_caption(df, tab, y, p_adjust, level))
  if (!is.null(title)) p <- p + ggplot2::labs(title = title)
  p
}

#' Short forms of variable names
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
.mi_plot_short <- function(x, length) {
  x <- unique(x)
  stats::setNames(suppressWarnings(base::abbreviate(x, minlength = length, named = FALSE)), x)
}

#' Rows and columns that modification_plot() draws
#'
#' `epc_lower` and `epc_upper` are brought to the scale of `abs(sepc_all)`: the factor
#' sepc_all / epc, then the sign of `sepc_all`, is the same as abs(sepc_all) / epc. The factor is
#' negative for negative EPCs and swaps the limits. A factor of zero gives no interval, as it
#' gives no power in `.mi_power()`.
#' @param tab Tibble from [modification_indices()].
#' @inheritParams modification_plot
#' @param short Short forms from `.mi_plot_short()`, or `NULL` for full names. They are used in
#'   `label` only; `position` has the full names.
#' @return The `n_max` largest rows of each group in decreasing order, with the columns `label`,
#'   `height`, `rank`, `position` (factor for the x axis, one level per row), `sign`, `lower`,
#'   `upper` and `significant` (`NA` without a test). `group` is a factor in the order of the
#'   model.
#' @keywords internal
#' @noRd
.mi_plot_data <- function(tab, y, n_max, level, short = NULL) {
  tab$group <- if ("group" %in% names(tab)) factor(tab$group, unique(tab$group)) else factor("1")
  to_height <- abs(tab$sepc_all) / tab$epc
  to_height[!is.finite(to_height) | to_height == 0] <- NA_real_

  shorten <- function(x, keep = FALSE) ifelse(x %in% names(short) & !keep, short[x], x)
  # `~1` has no right side; the right side of `|` is a threshold, not a variable
  tab$label <- trimws(paste(shorten(tab$lhs), tab$op, shorten(tab$rhs, keep = tab$op == "|")))
  tab$height <- if (y == "epc") {
    ifelse(tab$lhs == tab$rhs, NA_real_, abs(tab$sepc_all))
  } else if (.mi_plot_scaled(tab)) tab$mi_scaled else tab$mi
  tab$sign  <- ifelse(tab$epc < 0, "Negative", "Positive")
  tab$lower <- pmin(tab$epc_lower * to_height, tab$epc_upper * to_height)
  tab$upper <- pmax(tab$epc_lower * to_height, tab$epc_upper * to_height)
  tab$significant <- ifelse(tab$p_adjusted < 1 - level, "Yes", "No")

  tab |>
    dplyr::filter(is.finite(.data$height)) |>
    dplyr::arrange(.data$group, dplyr::desc(.data$height)) |>
    dplyr::group_by(.data$group) |>
    dplyr::mutate(rank = dplyr::row_number()) |>
    dplyr::ungroup() |>
    dplyr::filter(.data$rank <= n_max) |>
    dplyr::mutate(
      # Ordered by the rank, which has no ties. The number of the group keeps the same
      # parameter of two groups apart.
      position = .reorder_within(paste(.data$lhs, .data$op, .data$rhs), .data$rank,
                                 as.integer(.data$group))
    )
}

#' Did lavaan return a scaled index?
#' @param x Table with the column `mi_scaled`.
#' @return `TRUE` or `FALSE`.
#' @keywords internal
#' @noRd
.mi_plot_scaled <- function(x) !all(is.na(x$mi_scaled))

#' Draw the data of modification_plot()
#'
#' A line cannot be drawn from a single position, so panels with one parameter have none (see
#' `.hopper_plot_band()`). The colours and shapes have names, so that they do not depend on the
#' levels that occur; the colours are those of hopper_plot(), the first two of ggplot2. The y axis
#' includes zero, the lowest possible index, in both plots.
#' @param df Tibble from `.mi_plot_data()`.
#' @inheritParams modification_plot
#' @param corrected Are the p-values corrected for multiple testing?
#' @return A ggplot object without title and caption.
#' @keywords internal
#' @noRd
.mi_plot_draw <- function(df, y, level, corrected) {
  tested <- !all(is.na(df$significant))
  x_labels <- stats::setNames(df$label, df$position)

  layers <- if (y == "mi") {
    several <- df[df$group %in% df$group[df$rank > 1L], ]
    list(
      if (tested) ggplot2::geom_hline(
        yintercept = stats::qchisq(level, df = 1), linetype = "dashed", colour = "grey30"
      ),
      if (nrow(several)) ggplot2::geom_line(ggplot2::aes(group = 1), data = several)
    )
  } else {
    with_interval <- df[!is.na(df$lower), ]
    with_delta    <- df[!is.na(df$delta), ]
    list(
      if (nrow(with_interval)) ggplot2::geom_linerange(
        ggplot2::aes(ymin = .data$lower, ymax = .data$upper, colour = .data$sign),
        data = with_interval, linewidth = 0.8, show.legend = FALSE
      ),
      if (nrow(with_delta)) ggplot2::geom_errorbar(
        ggplot2::aes(ymin = .data$delta, ymax = .data$delta),
        data = with_delta, width = 0.7, colour = "grey30"
      )
    )
  }

  # Shape 21 has a filling, which hides the line behind an open point
  points <- if (tested) {
    list(
      ggplot2::geom_point(
        ggplot2::aes(colour = .data$sign, shape = .data$significant),
        size = 4, stroke = 1, fill = "white"
      ),
      ggplot2::scale_shape_manual(
        name = if (corrected) "Significant after\ncorrection" else "Significant\n(not corrected)",
        values = c(Yes = 19, No = 21)
      )
    )
  } else {
    ggplot2::geom_point(ggplot2::aes(colour = .data$sign), size = 4, stroke = 1)
  }

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$position, y = .data$height)) +
    layers +
    points +
    ggplot2::expand_limits(y = 0) +
    ggplot2::scale_colour_manual(values = c(Negative = "#F8766D", Positive = "#00BFC4")) +
    ggplot2::scale_x_discrete(labels = function(x) unname(x_labels[x])) +
    ggplot2::guides(colour = ggplot2::guide_legend(order = 1)) +
    ggplot2::labs(
      x = "Parameter",
      y = if (y == "epc") {
        "Absolute standardized EPC"
      } else if (.mi_plot_scaled(df)) "Scaled modification index" else "Modification index",
      colour = "Sign of EPC"
    ) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1))
  if (nlevels(df$group) > 1L) p <- p + ggplot2::facet_wrap(~group, scales = "free_x")
  p
}

#' Caption that explains the lines and points of modification_plot()
#' @param df Tibble from `.mi_plot_data()`, the parameters that are shown.
#' @param tab Tibble from [modification_indices()], all tests that the correction covers.
#' @inheritParams modification_plot
#' @return Single string.
#' @keywords internal
#' @noRd
.mi_plot_caption <- function(df, tab, y, p_adjust, level) {
  tested   <- !all(is.na(df$significant))
  alpha    <- format(1 - level)
  by_group <- "group" %in% names(tab)
  n        <- range(tapply(!is.na(tab$p_value), if (by_group) tab$group else rep(1, nrow(tab)), sum))
  tests    <- paste0(
    if (n[1] == n[2]) n[1] else paste(n[1], "to", n[2]),
    if (n[2] == 1L) " test" else " tests",
    if (by_group) " in each group"
  )
  method <- switch(
    p_adjust,
    BH = , fdr = "Benjamini-Hochberg",
    BY = "Benjamini-Yekutieli",
    paste0(toupper(substr(p_adjust, 1, 1)), substring(p_adjust, 2))
  )
  paste(c(
    if (y == "mi" && tested) paste0("Dashed line: critical value of one test at the level ", alpha),
    if (y == "epc" && !all(is.na(df$lower))) {
      paste0("Vertical lines: ", format(100 * level),
             "% confidence intervals, not corrected for multiple testing")
    },
    if (y == "epc" && !all(is.na(df$delta))) "Horizontal marks: smallest change that matters (delta)",
    if (!tested) {
      "No tests: the index of this fit does not have a chi-square distribution"
    } else {
      paste0(
        if ("Yes" %in% df$significant) "Filled points: p < " else "Open points: p >= ", alpha,
        if (p_adjust == "none") {
          paste0(", not corrected for multiple testing (", tests, ")")
        } else {
          paste0(" after the ", method, " correction for ", tests)
        }
      )
    }
  ), collapse = "\n")
}
