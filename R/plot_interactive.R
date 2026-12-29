# Interactive versions of hopper_plot(), modification_plot() and resid_qq() ---------------------
#
# The plot is the same ggplot as without `interactive`; only the layer of the points is another
# one. The functions add a column `tooltip` (HTML) to the data of the points if `interactive` is
# TRUE, .plot_points() then draws them with 'ggiraph', and .plot_widget() turns the plot into an
# HTML widget. 'ggiraph' is in Suggests, so no other code may call it.

# Arguments ----------------------------------------------------------------------------------

#' Check `interactive` and `labels`, and that 'ggiraph' is there
#'
#' To be called with the other checks of the arguments, before anything that takes time.
#' @param fit A fitted `lavaan` object.
#' @param interactive,labels Arguments of the same name of the plot functions. `labels` is not
#'   looked at without `interactive`.
#' @return Result of `.plot_item_labels()`, or `NULL` without `interactive`.
#' @keywords internal
#' @noRd
.plot_check_interactive <- function(fit, interactive, labels) {
  .check_flag(interactive, "interactive")
  if (!interactive) return(NULL)
  labels <- .plot_item_labels(fit, labels)
  rlang::check_installed("ggiraph", reason = "for plots with `interactive = TRUE`.")
  labels
}

#' Labels of the variables of a model
#'
#' haven and labelled store the label of a column in its attribute `label`. Columns with value
#' labels also have the attribute `labels`, which a partial match would return instead. lavaan
#' keeps neither of them in the fitted model.
#' @param fit A fitted `lavaan` object.
#' @param labels `NULL`, a data frame or a named character vector; anything else is an error.
#' @return Named character vector with the variables of the model that have a label, or `NULL`
#'   (with a warning unless `labels` is `NULL`) if there is none.
#' @keywords internal
#' @noRd
.plot_item_labels <- function(fit, labels) {
  if (is.null(labels)) return(NULL)
  if (is.data.frame(labels)) {
    labels <- vapply(as.list(labels), function(x) {
      label <- attr(x, "label", exact = TRUE)
      if (is.character(label) && length(label) == 1L) as.character(label) else NA_character_
    }, "")
  } else if (!is.character(labels) || is.null(names(labels)) ||
             anyNA(names(labels)) || !all(nzchar(names(labels))) || anyDuplicated(names(labels))) {
    rlang::abort(paste0(
      "`labels` must be NULL, a data frame whose columns have the attribute \"label\", or a ",
      "character vector with the names of the variables as names, each at most once."
    ))
  }
  known  <- c(lavaan::lavNames(fit, "ov"), lavaan::lavNames(fit, "lv"))
  labels <- labels[names(labels) %in% known & !is.na(labels) & nzchar(trimws(labels))]
  if (length(labels)) return(labels)
  rlang::warn(paste0(
    "`labels` has no label for any variable of the model; the tooltips show the names only. ",
    "In a data frame, the labels must be in the attribute \"label\" of the columns."
  ))
  NULL
}

# Text of the tooltips -----------------------------------------------------------------------

#' HTML of the tooltips
#'
#' The names, labels and values are escaped here, once. ggiraph encodes the result for the
#' attribute of the SVG element itself and decodes it in the browser.
#' @param heading Character vector, one element per point; the first line, in bold.
#' @param variables List of character vectors as long as `heading`: the variables of each point.
#'   `NA` for none.
#' @param labels Result of `.plot_item_labels()`.
#' @param group Group of each point, or `NULL` for a single group.
#' @param lines List of further lines, each one a vector from `.tooltip_line()` or `NULL`. `NA`
#'   leaves out the line of a point.
#' @return Character vector as long as `heading`.
#' @keywords internal
#' @noRd
.plot_tooltip <- function(heading, variables, labels, group, lines) {
  # One line for a variable that occurs twice, as in a variance
  used <- vector("list", length(variables))
  for (i in seq_along(variables)) {
    v <- variables[[i]]
    for (before in variables[seq_len(i - 1L)]) v[v == before] <- NA
    used[[i]] <- ifelse(v %in% names(labels), .escape_html(paste0(v, ": ", labels[v])), NA)
  }
  lines <- c(
    list(paste0("<b>", .escape_html(heading), "</b>")),
    used,
    list(if (!is.null(group)) .escape_html(paste0("Group: ", group))),
    lines
  )
  lines <- lines[!vapply(lines, is.null, NA)]
  lines <- matrix(unlist(lines), nrow = length(heading))
  enc2utf8(apply(lines, 1L, function(x) paste(x[!is.na(x)], collapse = "<br>")))
}

#' One line of a tooltip for all points
#' @param name Text before the colon, one for all points.
#' @param value Character vector with the formatted values.
#' @return Escaped HTML; `NA` where `value` is.
#' @keywords internal
#' @noRd
.tooltip_line <- function(name, value) {
  ifelse(is.na(value), NA_character_, .escape_html(paste0(name, ": ", value)))
}

#' Format p-values for a tooltip
#' @param p Numeric vector.
#' @return Character vector with three decimals or `"< 0.001"`; `NA` stays.
#' @keywords internal
#' @noRd
.tooltip_p <- function(p) sub("^= ", "", .fnum(p, pvalue = TRUE))

#' Format numbers whose size depends on the scale of the variables
#'
#' Each number on its own, because `format()` gives all numbers of a vector the same decimals.
#' @param x Numeric vector.
#' @return Character vector with three significant digits, in scientific notation only below
#'   0.0001 and from one million, and with the minus sign of `.fnum()`; `NA` stays.
#' @keywords internal
#' @noRd
.tooltip_signif <- function(x) {
  one <- function(x) {
    if (is.na(x)) return(NA_character_)
    x <- signif(x, 3)
    if (x == 0) return("0")
    if (is.finite(x) && (abs(x) < 1e-4 || abs(x) >= 1e6)) {
      return(formatC(x, digits = 2, format = "e"))
    }
    # "#" keeps zeros at the end, but also a decimal point without decimals
    sub("\\.$", "", formatC(x, digits = 3, format = "fg", flag = "#"))
  }
  sub("^-", "\u2013", vapply(x, one, "", USE.NAMES = FALSE))
}

#' Lines with the p-values of a point
#' @param p_value,p_adjusted Numeric vectors, or `NULL` if there are no tests.
#' @param p_adjust One of `stats::p.adjust.methods`; no corrected p-value for `"none"`.
#' @return List for the argument `lines` of `.plot_tooltip()`.
#' @keywords internal
#' @noRd
.tooltip_p_lines <- function(p_value, p_adjusted, p_adjust) {
  if (is.null(p_value)) return(NULL)
  list(
    .tooltip_line("p", .tooltip_p(p_value)),
    if (p_adjust != "none") .tooltip_line(
      paste0("Corrected p (", .p_adjust_name(p_adjust), ")"), .tooltip_p(p_adjusted)
    )
  )
}

#' Tooltips of residual correlations, for hopper_plot() and resid_qq()
#' @param df Data of the points with the columns `pair` and, with several groups, `group`.
#' @param tab Tibble from [resid_cor()]. Its rows are matched to those of `df` by group and pair;
#'   the columns `se`, `z`, `p_value` and `p_adjusted` can be missing.
#' @param p_adjust Method of the correction in `tab`.
#' @param labels Result of `.plot_item_labels()`.
#' @param multi_group `TRUE` to show the group.
#' @param cor,z Values to show instead of those of `tab`.
#' @param quantile Theoretical quantiles, or `NULL` to leave them out.
#' @param reference List of further lines, see `.plot_tooltip()`.
#' @return Character vector with one element per row of `df`.
#' @keywords internal
#' @noRd
.resid_tooltip <- function(df, tab, p_adjust, labels, multi_group, cor = NULL, z = NULL,
                           quantile = NULL, reference = NULL) {
  tab <- tab[.resid_ref_match(.resid_ref_row_groups(df), df$pair,
                              .resid_ref_row_groups(tab), tab$pair), ]
  se  <- tab[["se"]]
  z   <- z %||% tab[["z"]]
  .plot_tooltip(
    heading   = df$pair,
    variables = list(tab$v1, tab$v2),
    labels    = labels,
    group     = if (multi_group) df$group,
    lines     = c(
      list(
        .tooltip_line("Residual correlation", .fnum(cor %||% tab$cor, 3)),
        if (!is.null(se)) .tooltip_line("SE", .fnum(se, 3)),
        if (!is.null(z)) .tooltip_line("z", .fnum(z, 2)),
        if (!is.null(quantile)) .tooltip_line("Theoretical quantile", .fnum(quantile, 2))
      ),
      .tooltip_p_lines(tab[["p_value"]], tab[["p_adjusted"]], p_adjust),
      reference
    )
  )
}

#' Lines about the reference band of hopper_plot()
#'
#' The heading says that median and limit belong to the rank and not to the pair.
#' @param df Tibble from `.hopper_plot_data()`.
#' @param band,level Arguments of [hopper_plot()].
#' @return List for the argument `lines` of `.plot_tooltip()`, or `NULL` without a reference.
#' @keywords internal
#' @noRd
.hopper_tooltip_reference <- function(df, band, level) {
  if (is.null(df[["limit"]])) return(NULL)
  limit <- paste0(if (band == "simultaneous") "Simultaneous " else "Pointwise ",
                  format(100 * level), "% limit")
  list(
    paste0("<i>Absolute residual of rank ", df$rank, " in a correct model</i>"),
    .tooltip_line("Median", .fnum(df$median, 3)),
    .tooltip_line(limit, .fnum(df$limit, 3))
  )
}

#' Lines about the reference band of resid_qq()
#' @param ref Tibble from `.resid_qq_reference()`.
#' @param level Coverage of the band.
#' @return List for the argument `lines` of `.plot_tooltip()`. The limits are `NA` for the points
#'   that are not compared.
#' @keywords internal
#' @noRd
.resid_qq_tooltip_reference <- function(ref, level) {
  limits <- ifelse(is.na(ref$lower), NA_character_,
                   paste(.fnum(ref$lower, 2), "to", .fnum(ref$upper, 2)))
  list(
    rep("<i>z at this position in a correct model</i>", nrow(ref)),
    .tooltip_line("Median", .fnum(ref$median, 2)),
    .tooltip_line(paste0("Simultaneous ", format(100 * level), "% limits"), limits)
  )
}

#' Tooltips of modification_plot()
#'
#' `sepc_all` of a variance or of a response scale is not a standardized change
#' (`modification_indices()`), so it is left out. `delta` is an argument of the user and gets more
#' than two decimals if it has them.
#' @param df Tibble from `.mi_plot_data()`.
#' @param p_adjust,level Arguments of [modification_plot()].
#' @param labels Result of `.plot_item_labels()`.
#' @param multi_group `TRUE` to show the group.
#' @return Character vector with one element per row of `df`.
#' @keywords internal
#' @noRd
.mi_tooltip <- function(df, p_adjust, level, labels, multi_group) {
  epc <- .tooltip_signif(df$epc)
  epc <- ifelse(
    is.na(df$epc_se), epc,
    paste0(epc, " (SE ", .tooltip_signif(df$epc_se), ", ", format(100 * level), "% CI ",
           .tooltip_signif(df$epc_lower), " to ", .tooltip_signif(df$epc_upper), ")")
  )
  sepc  <- ifelse(df$lhs == df$rhs, NA_real_, df$sepc_all)
  delta <- vapply(df$delta, function(x) if (is.na(x)) NA_character_ else format(x, nsmall = 2), "")
  # Short forms of the meanings in the help page of modification_indices()
  decision <- c(
    "m"      = "misspecification",
    "nm"     = "no misspecification",
    "epc:m"  = "misspecification, EPC above delta",
    "epc:nm" = "no relevant misspecification, EPC not above delta",
    "i"      = "inconclusive, too little information"
  )
  .plot_tooltip(
    heading   = trimws(paste(df$lhs, df$op, df$rhs)),
    # The right side of `|` is a threshold
    variables = list(df$lhs, ifelse(df$op == "|", NA, df$rhs)),
    labels    = labels,
    group     = if (multi_group) df$group,
    lines     = c(
      list(
        .tooltip_line("Modification index", .fnum(df$mi, 2)),
        .tooltip_line("Scaled modification index", .fnum(df$mi_scaled, 2))
      ),
      .tooltip_p_lines(df$p_value, df$p_adjusted, p_adjust),
      list(
        .tooltip_line("EPC", epc),
        .tooltip_line("Standardized EPC", .fnum(sepc, 3)),
        .tooltip_line("Delta", delta),
        .tooltip_line("Power", .fnum(df$power, 2)),
        .tooltip_line("Decision (p and power)", unname(decision[df$decision]))
      )
    )
  )
}

# Drawing --------------------------------------------------------------------------------------

#' Layer of points, with tooltips if the data have them
#' @param data Data of the points. A column `tooltip` makes them interactive.
#' @param mapping Aesthetics in addition to those of the plot.
#' @param ... Fixed aesthetics.
#' @return A layer.
#' @keywords internal
#' @noRd
.plot_points <- function(data, mapping = ggplot2::aes(), ...) {
  if (!"tooltip" %in% names(data)) return(ggplot2::geom_point(mapping, ...))
  # `data_id` is the number of the row: points with the same id would react together
  mapping[c("tooltip", "data_id")] <- ggplot2::aes(.data$tooltip, seq_along(.data$tooltip))
  ggiraph::geom_point_interactive(mapping, hover_nearest = TRUE, ...)
}

#' Turn a plot with interactive points into an HTML widget
#'
#' A point under the cursor gets a thicker outline and keeps its colours, because the colour and
#' the filling have a meaning. While knitr runs, ggiraph takes the size of the figures of the
#' chunk. The random positions of the labels of ggrepel are drawn here and not when the plot is
#' printed; the random number generator of the session is left as it was.
#'
#' ggiraph makes the plot as wide as the page, so its bottom can be below the window. The width is
#' therefore limited by the height of the window, which keeps the aspect ratio. The browser applies
#' the limit again when the window changes its size. ggiraph removes `width` and `height` of the
#' element, but not `max-width`. The 55 pixels are the padding above and below (10 each) and the
#' toolbar (33), rounded up. The minimum keeps the plot visible in a very low window.
#' @param p A ggplot object.
#' @param n_panels Number of panels.
#' @return A `girafe` object.
#' @keywords internal
#' @noRd
.plot_widget <- function(p, n_panels) {
  size <- if (!isTRUE(getOption("knitr.in.progress"))) .plot_widget_size(n_panels)
  w <- withr::with_preserve_seed(ggiraph::girafe(
    ggobj      = p,
    width_svg  = size[1],
    height_svg = size[2],
    options    = list(
      ggiraph::opts_tooltip(css = paste0(
        "max-width:26em;padding:6px 8px;border-radius:3px;background:#222222;color:white;",
        "font-family:sans-serif;font-size:13px;line-height:1.35;"
      )),
      ggiraph::opts_hover(css = "stroke-width:3px;", nearest_distance = 20),
      ggiraph::opts_selection(type = "none"),
      ggiraph::opts_zoom(max = 5),
      # In a row of its own below the plot. A floating toolbar covers points or labels of
      # resid_qq(): at the top right the highest ones, at the bottom left the lowest ones of a
      # narrow widget without a caption.
      ggiraph::opts_toolbar(position = "bottomleft", fixed = TRUE),
      # The other two values are those of ggiraph
      htmlwidgets::sizingPolicy(padding = 10, knitr.figure = TRUE, browser.fill = FALSE)
    )
  ))
  # x.ratio: width / height of the plot
  htmlwidgets::onRender(w, paste0(
    "function(el, x) {",
    " el.style.maxWidth = 'max(200px, calc((100vh - 55px) * ' + x.ratio + '))'; }"
  ))
}

#' Width and height of a widget in inches
#' @param n_panels Number of panels, arranged as by `ggplot2::facet_wrap()`.
#' @return Numeric vector with the width and the height.
#' @keywords internal
#' @noRd
.plot_widget_size <- function(n_panels) {
  dims <- ggplot2::wrap_dims(n_panels)   # rows, columns
  c(max(8, 2 + 4 * dims[2]), 1.5 + 3.5 * dims[1])
}
