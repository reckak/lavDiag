# Internal helpers of score_precision_plot(): checks, the second axis on the right, and the text of the panels
# and of the caption. The data come from the result of score_precision() and its attributes.

# Largest standard error that the y axis shows by default, in standard deviations of the factor
.score_precision_plot_top <- 1.5
# Look and names of the two kinds of scores. The line type makes them different without color, too
.score_precision_plot_kinds <- list(
  colour   = stats::setNames(c("#0072B2", "#D55E00"), c("factor", "sum")),
  linetype = stats::setNames(c("solid", "dashed"), c("factor", "sum"))
)
# Italic in the text above the panels and in the caption: the r of a squared correlation
.score_precision_plot_italic <- "(?<![\\p{L}\\p{N}_.])r(?=\u00b2)"

#' Stop unless `x` can be plotted
#' @param x Argument of score_precision_plot().
#' @return Invisibly `NULL`.
#' @noRd
#' @keywords internal
.score_precision_plot_check <- function(x) {
  meta  <- attr(x, "lavdiag_score_precision_meta", exact = TRUE)
  total <- attr(x, "lavdiag_score_precision_total", exact = TRUE)
  if (!inherits(x, "lavdiag_score_precision") || is.null(meta) || is.null(total) ||
      !all(c(".gid", ".group", "factor", "score", "eta", "se") %in% names(x))) {
    rlang::abort(paste0(
      "`x` must be the table that score_precision() returns, or rows of it chosen with `[` or ",
      "dplyr::filter(). Other operations can remove its class and attributes, which the plot needs."
    ))
  }
  if (!nrow(x)) rlang::abort("There is nothing to plot: `x` has no rows.")
  rows <- tibble::as_tibble(x)[c(".gid", "factor", "score", "eta")]
  if (anyDuplicated(rows) || !all(paste(x$.gid, x$factor) %in% paste(meta$groups$.gid, meta$groups$factor))) {
    rlang::abort("The rows of `x` must be different rows of one result of score_precision().")
  }
  if (any(table(paste(x$.gid, x$factor, x$score)) < 2L)) {
    rlang::abort(paste0(
      "Each curve needs at least two values of the factor (rows of `x` with the same group, factor and ",
      "score)."
    ))
  }
  invisible(NULL)
}

#' Names of the kinds of scores
#' @param points Unit of the sum score, see score_precision().
#' @noRd
#' @keywords internal
.score_precision_plot_labels <- function(points) {
  c(factor = "Factor scores", sum = if (points == "mean") "Item means" else "Sum scores")
}

#' Text above the panels
#'
#' @param panels Tibble with a row per panel: `.gid`, `.group`, `factor`.
#' @param total Attribute `lavdiag_score_precision_total`.
#' @param scores Kinds of scores in the plot.
#' @param labels Result of `.score_precision_plot_labels()`.
#' @return Character vector: factor, group and, if there are several panels, a second line with the
#'   squared correlations of the scores with the factor.
#' @noRd
#' @keywords internal
.score_precision_plot_strip <- function(panels, total, scores, labels) {
  name <- paste0(panels$factor, ifelse(is.na(panels$.group), "", paste0(", ", panels$.group)))
  if (nrow(panels) == 1L) return(name)
  short <- c(factor = " (factor)", sum = if (labels[["sum"]] == "Item means") " (mean)" else " (sum)")
  r2    <- vapply(scores, function(score) {
    at <- match(paste(panels$.gid, panels$factor, score), paste(total$.gid, total$factor, total$score))
    paste0(.fnum(total$r2_factor[at]), if (length(scores) > 1L) short[[score]])
  }, character(nrow(panels)))
  paste0(name, "\nr\u00b2 = ", apply(r2, 1L, paste, collapse = ", "))
}

#' Caption of score_precision_plot()
#' @inheritParams .score_precision_plot_strip
#' @return Single string.
#' @noRd
#' @keywords internal
.score_precision_plot_caption <- function(panels, total, scores, labels) {
  what <- "r\u00b2 = squared correlation with the factor"
  if (nrow(panels) == 1L) {
    at <- match(paste(panels$.gid, panels$factor, scores), paste(total$.gid, total$factor, total$score))
    what <- paste0(what, ": ", paste(.fnum(total$r2_factor[at]), "for",
                                     tolower(labels[scores]), collapse = ", "))
  }
  paste0(what, "\nThe curves take the parameters of the model as known")
}

#' Places of the ticks of the axis on the right
#'
#' The axis shows another quantity for the same curves, so its ticks are at the standard errors that
#' belong to round values of this quantity. In SDs of the factor, reliability = 1 / (1 + SE^2) and information = 1 /
#' SE^2; in units of the model, the variance of the factor takes the place of the 1 in the numerator and sum of the
#' reliability. Rounder values have priority, and a value too close to a chosen one is left out.
#'
#' @param limits Limits of the y axis.
#' @param secondary `"reliability"` or `"information"`.
#' @param phi Variance of the factor in the units of the axis.
#' @param gap Smallest distance of two ticks, as a share of the axis.
#' @return Standard errors, increasing.
#' @noRd
#' @keywords internal
.score_precision_plot_breaks <- function(limits, secondary, phi = 1, gap = 0.07) {
  limits <- c(max(0, min(limits)), max(limits))
  size   <- diff(limits)
  if (!is.finite(size) || size <= 0) return(numeric())
  # Candidates, the roundest first
  tiers <- if (secondary == "reliability") {
    list(c(1, 9:1 / 10), c(0.95, 0.99), 1:19 / 20, 1:99 / 100, 1:999 / 1000)
  } else {
    # Powers of ten of the information at the limits. Close to SE = 0 it grows without limit
    power <- floor(log10(1 / limits[2L]^2)):ceiling(log10(1 / max(limits[1L], size * gap)^2))
    lapply(list(c(1, 2, 5), 1:9, 10:99 / 10), function(x) as.vector(outer(x, 10^power)))
  }
  chosen <- numeric()
  for (tier in tiers) {
    if (length(chosen) >= 5L) break
    se <- if (secondary == "reliability") sqrt(phi * (1 / tier - 1)) else 1 / sqrt(tier)
    for (at in se[se >= limits[1L] & se <= limits[2L]]) {
      if (all(abs(at - chosen) >= gap * size)) chosen <- c(chosen, at)
    }
  }
  sort(chosen)
}

#' Labels of the ticks of the axis on the right
#' @param at Standard errors at the ticks, `NA` outside the axis.
#' @inheritParams .score_precision_plot_breaks
#' @return Character vector.
#' @noRd
#' @keywords internal
.score_precision_plot_tick_labels <- function(at, secondary, phi = 1) {
  if (secondary == "reliability") {
    value  <- round(phi / (phi + at^2), 3)
    shown  <- value[!is.na(value)]
    # As few decimals as all ticks need, the same number for each
    digits <- Find(function(d) all(round(shown, d) == shown), 1:3)
    return(.fnum(value, digits))
  }
  text <- vapply(signif(1 / at^2, 2), function(v) format(v, scientific = FALSE, big.mark = ","), "")
  ifelse(is.na(at), NA_character_, text)
}

#' Axis on the right
#'
#' @inheritParams .score_precision_plot_breaks
#' @param unit Argument of score_precision_plot().
#' @return Result of `ggplot2::sec_axis()`. The ticks are computed from the limits of the axis whenever the plot is
#'   drawn, so that they fit a later `coord_cartesian()`.
#' @noRd
#' @keywords internal
.score_precision_plot_axis <- function(secondary, phi, unit) {
  force(phi)
  name <- if (secondary == "reliability") {
    "Conditional reliability"
  } else if (unit == "sd") {
    "Information (factor variance 1)"
  } else {
    "Information (units of the model)"
  }
  ggplot2::sec_axis(
    ~ ., name = name,
    breaks = function(limits) .score_precision_plot_breaks(limits, secondary, phi),
    labels = function(at) .score_precision_plot_tick_labels(at, secondary, phi)
  )
}
