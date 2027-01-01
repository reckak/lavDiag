# Interactive versions of hopper_plot(), modification_plot(), constraint_plot(), resid_qq() and
# person_fit_plot()
#
# The plot is the same ggplot as without `interactive`; only the layer of the points is another
# one. The functions add a column `tooltip` (HTML) to the data of the points if `interactive` is
# TRUE, .plot_points() then draws them with 'ggiraph', and .plot_widget() turns the plot into an
# HTML widget. 'ggiraph' is in Suggests, so no other code may call it.
# In person_fit_plot() with `type = "detail"` and `"overview"` the tooltips belong to whole rows and tiles:
# .person_fit_hover() puts invisible rectangles on top of the finished plot. `"scatter"` has points.

# Arguments ----------------------------------------------------------------------------------

#' Check `interactive` and `labels`, and that 'ggiraph' is there
#'
#' To be called with the other checks of the arguments, before anything that takes time.
#' @param fit,warn See `.plot_item_labels()`.
#' @param interactive,labels Arguments of the same name of the plot functions. `labels` is not
#'   looked at without `interactive`.
#' @return Result of `.plot_item_labels()`, or `NULL` without `interactive`.
#' @keywords internal
#' @noRd
.plot_check_interactive <- function(fit, interactive, labels, warn = TRUE) {
  .check_flag(interactive, "interactive")
  if (!interactive) return(NULL)
  labels <- .plot_item_labels(fit, labels, warn)
  rlang::check_installed("ggiraph", reason = "for plots with `interactive = TRUE`.")
  labels
}

#' Labels of the variables of a model
#'
#' haven and labelled store the label of a column in its attribute `label`. Columns with value
#' labels also have the attribute `labels`, which a partial match would return instead. lavaan
#' keeps neither of them in the fitted model.
#' @param fit A fitted `lavaan` object, or the names of its variables.
#' @param labels `NULL`, a data frame or a named character vector; anything else is an error.
#' @param warn `FALSE` for no warning if no variable has a label.
#' @return Named character vector with the variables of the model that have a label, or `NULL`
#'   (with a warning unless `labels` is `NULL`) if there is none.
#' @keywords internal
#' @noRd
.plot_item_labels <- function(fit, labels, warn = TRUE) {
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
  known  <- if (is.character(fit)) fit else c(lavaan::lavNames(fit, "ov"), lavaan::lavNames(fit, "lv"))
  labels <- labels[names(labels) %in% known & !is.na(labels) & nzchar(trimws(labels))]
  if (length(labels)) return(labels)
  if (warn) {
    rlang::warn(paste0(
      "`labels` has no label for any variable of the model; the tooltips show the names only. ",
      "In a data frame, the labels must be in the attribute \"label\" of the columns."
    ))
  }
  NULL
}

#' Labels of the categories, with the value labels of a data frame
#'
#' haven stores value labels in the attribute `labels` of a column, a vector with the codes as values and
#' the labels as names, often for some codes only.
#' @param labels Argument of person_fit_plot().
#' @param levels Codes or labels of the categories in the model, a named list with one element per ordinal item.
#' @return `levels`, in which value labels have replaced the codes that have one.
#' @keywords internal
#' @noRd
.plot_value_labels <- function(labels, levels) {
  if (!is.data.frame(labels)) return(levels)
  for (item in names(levels)) {
    values <- attr(labels[[item]], "labels", exact = TRUE)
    if (is.null(names(values))) next
    label <- names(values)[match(levels[[item]], as.character(unclass(values)))]
    has   <- !is.na(label) & nzchar(trimws(label))
    levels[[item]][has] <- label[has]
  }
  levels
}

# Text of the tooltips -----------------------------------------------------------------------

#' HTML of the tooltips
#'
#' The names, labels and values are escaped here and in `.tooltip_line()`, once. ggiraph encodes the
#' result for the attribute of the SVG element itself and decodes it in the browser.
#' @param heading Character vector, one element per point; the first line, in bold.
#' @param variables List of character vectors as long as `heading`: the variables of each point.
#'   `NA` for none.
#' @param labels Result of `.plot_item_labels()`.
#' @param group Group of each point, or `NULL` for a single group.
#' @param lines List of further lines, each one a vector of HTML, e.g. from `.tooltip_line()`, or
#'   `NULL`. `NA` leaves out the line of a point.
#' @return Character vector as long as `heading`. The attribute `symbols` has the symbols that occur,
#'   for `.tooltip_glossary()`.
#' @keywords internal
#' @noRd
.plot_tooltip <- function(heading, variables, labels, group, lines) {
  symbols <- unique(unlist(lapply(lines, attr, "symbols")))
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
  html <- enc2utf8(.paste_rows(lines, "<br>"))
  attr(html, "symbols") <- symbols
  html
}

#' Paste vectors element by element and leave out missing values
#' @param x List of character vectors of the same length; `NULL` is left out.
#' @param collapse Separator.
#' @return Character vector; `NA` where all values are missing.
#' @keywords internal
#' @noRd
.paste_rows <- function(x, collapse) {
  x <- x[!vapply(x, is.null, NA)]
  if (!length(x)) return(NULL)
  apply(matrix(unlist(x), ncol = length(x)), 1L, function(row) {
    row <- row[!is.na(row)]
    if (length(row)) paste(row, collapse = collapse) else NA_character_
  })
}

#' One line of a tooltip with several statistics, for all points
#'
#' Every symbol stays together with its value when the browser wraps the line (no-break spaces).
#' @param ... Character vectors with the formatted values, named by their symbols. `NULL` and `NA`
#'   are left out. A value that starts with `<`, `>` or `[` has no equals sign.
#' @return Character vector of HTML with italic symbols (`.symbol_italic`), `NA` where no value is
#'   left, with the attribute `symbols`: the symbols with a value. `NULL` if all values are `NULL`.
#' @keywords internal
#' @noRd
.tooltip_line <- function(...) {
  values <- list(...)
  values <- values[!vapply(values, function(x) is.null(x) || all(is.na(x)), NA)]
  if (!length(values)) return(NULL)
  html <- Map(function(symbol, value) {
    sign   <- ifelse(grepl("^[<>[]", value), " ", " = ")
    symbol <- gsub(paste0("(", .symbol_italic, ")"), "<i>\\1</i>", .escape_html(symbol),
                   perl = TRUE)
    ifelse(is.na(value), NA_character_,
           gsub(" ", "\u00a0", paste0(symbol, sign, .escape_html(value)), fixed = TRUE))
  }, names(values), values)
  structure(.paste_rows(html, ", "), symbols = names(values))
}

#' Line with a test statistic, its degrees of freedom and its p-values
#' @param before Text before the statistics, or `NULL`.
#' @param symbol Symbol of the statistic.
#' @param value,df,p,p_adj Numeric vectors. `p_adj` is `NULL` without a correction.
#' @return See `.tooltip_line()`; `NA` for points without any of the values, `NULL` if there is none at all.
#' @keywords internal
#' @noRd
.tooltip_statistics <- function(before, symbol, value, df, p, p_adj = NULL) {
  df <- ifelse(is.na(value), NA, ifelse(df == round(df), as.character(round(df)), .fnum(df, 2)))
  line <- do.call(.tooltip_line, c(
    stats::setNames(list(.fnum(value, 2)), symbol),
    list(df = df, p = .tooltip_p(p), "adj. p" = if (!is.null(p_adj)) .tooltip_p(p_adj))
  ))
  if (is.null(line)) return(NULL)
  structure(ifelse(is.na(line), NA, paste0(before, line)), symbols = attr(line, "symbols"))
}

#' Explanation of the symbols in the tooltips, for the text below the plot
#' @param tooltip Result of `.plot_tooltip()`.
#' @param p_adjust Method of the correction of the p-values.
#' @param more Further explanations, named by their symbols; they come first.
#' @return Single string; a no-break space keeps a symbol and the equals sign together.
#' @keywords internal
#' @noRd
.tooltip_glossary <- function(tooltip, p_adjust, more = NULL) {
  symbols <- attr(tooltip, "symbols")
  about <- c(
    more,
    "res. r"     = "residual correlation",
    "res. slope" = "residual of the standardized slope on the covariate",
    "MI"         = "modification index",
    "scaled MI"  = "scaled index, used for p",
    "EPC"        = "expected parameter change",
    "SE"         = "standard error",
    "95% CI"     = "confidence interval",
    "z"          = "z-statistic",
    "expected z" = "quantile of the standard normal distribution",
    "p"          = "p-value without correction",
    "adj. p"     = if (p_adjust != "none") {
      paste("p after the", .p_adjust_name(p_adjust), "correction")
    },
    "std. EPC"   = "standardized",
    "delta"      = "smallest change that matters",
    "Mdn"        = "median"
  )
  names(symbols) <- sub("^[0-9.]+% CI$", "95% CI", symbols)   # the level is that of the plot
  about  <- about[names(about) %in% names(symbols)]
  shown  <- c("95% CI" = "CI", "std. EPC" = "std.")
  name   <- ifelse(names(about) %in% names(shown), shown[names(about)], names(about))
  items  <- paste0(gsub(" ", "\u00a0", name, fixed = TRUE), "\u00a0= ", about)
  if ("Decision" %in% symbols) items <- c(items, "decision based on p and power")
  paste0("Tooltips: ", paste(items, collapse = "; "))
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
#' @param digits Number of significant digits.
#' @return Character vector with these significant digits, in scientific notation only below
#'   0.0001 and from one million, and with the minus sign of `.fnum()`; `NA` stays.
#' @keywords internal
#' @noRd
.tooltip_signif <- function(x, digits = 3L) {
  one <- function(x) {
    if (is.na(x)) return(NA_character_)
    x <- signif(x, digits)
    if (x == 0) return("0")
    if (is.finite(x) && (abs(x) < 1e-4 || abs(x) >= 1e6)) {
      return(formatC(x, digits = digits - 1L, format = "e"))
    }
    # "#" keeps zeros at the end, but also a decimal point without decimals
    sub("\\.$", "", formatC(x, digits = digits, format = "fg", flag = "#"))
  }
  sub("^-", "\u2013", vapply(x, one, "", USE.NAMES = FALSE))
}

#' Tooltips of residual correlations, for hopper_plot() and resid_qq()
#' @param df Data of the points with the columns `pair` and, with several groups, `group`.
#' @param tab Tibble from [resid_cor()]. Its rows are matched to those of `df` by group and pair;
#'   the columns `se`, `z`, `p_value` and `p_adjusted` can be missing. With a column `kind`, the
#'   residuals of slopes get a symbol of their own.
#' @param p_adjust Method of the correction in `tab`.
#' @param labels Result of `.plot_item_labels()`.
#' @param multi_group `TRUE` to show the group.
#' @param cor,z Values to show instead of those of `tab`.
#' @param quantile Theoretical quantiles, or `NULL` to leave them out.
#' @param reference List of further lines, see `.plot_tooltip()`.
#' @return See `.plot_tooltip()`.
#' @keywords internal
#' @noRd
.resid_tooltip <- function(df, tab, p_adjust, labels, multi_group, cor = NULL, z = NULL,
                           quantile = NULL, reference = NULL) {
  tab <- tab[.resid_ref_match(.resid_ref_row_groups(df), df$pair,
                              .resid_ref_row_groups(tab), tab$pair), ]
  number <- function(x, digits) if (!is.null(x)) .fnum(x, digits)
  z      <- number(z %||% tab[["z"]], 2)
  p      <- if (!is.null(tab[["p_value"]])) .tooltip_p(tab$p_value)
  p_adj  <- if (!is.null(p) && p_adjust != "none") .tooltip_p(tab$p_adjusted)
  slope  <- if (is.null(tab[["kind"]])) rep(FALSE, nrow(tab)) else tab$kind == "slope"
  value  <- number(cor %||% tab$cor, 3)
  .plot_tooltip(
    heading   = df$pair,
    variables = list(tab$v1, tab$v2),
    labels    = labels,
    group     = if (multi_group) df$group,
    lines     = c(
      list(.tooltip_line("res. r" = ifelse(slope, NA, value), "res. slope" = ifelse(slope, value, NA),
                         SE = number(tab[["se"]], 3))),
      if (is.null(quantile)) {
        list(.tooltip_line(z = z, p = p, "adj. p" = p_adj))
      } else {
        list(.tooltip_line(z = z, "expected z" = number(quantile, 2)),
             .tooltip_line(p = p, "adj. p" = p_adj))
      },
      reference
    )
  )
}

#' Lines about the reference band of hopper_plot()
#'
#' The heading says that median and limit belong to the rank and not to the pair.
#' @param df Tibble from `.hopper_plot_data()`.
#' @param level Argument of [hopper_plot()].
#' @return List for the argument `lines` of `.plot_tooltip()`, or `NULL` without a reference.
#' @keywords internal
#' @noRd
.hopper_tooltip_reference <- function(df, level) {
  if (is.null(df[["limit"]])) return(NULL)
  limits <- stats::setNames(list(.fnum(df$median, 3), .fnum(df$limit, 3)),
                            c("Mdn", paste0(format(100 * level), "% limit")))
  list(
    paste0("Rank ", df$rank, " in a correct model:"),
    do.call(.tooltip_line, limits)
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
  limits <- stats::setNames(
    list(.fnum(ref$median, 2), .tooltip_interval(ref$lower, ref$upper, .fnum)),
    c("Mdn", paste0(format(100 * level), "% limits"))
  )
  list(rep("In a correct model:", nrow(ref)), do.call(.tooltip_line, limits))
}

#' Format the two limits of an interval
#' @param lower,upper Numeric vectors.
#' @param format Function that formats a numeric vector.
#' @return Character vector such as `"[0.12, 0.34]"`; `NA` where `lower` is missing.
#' @keywords internal
#' @noRd
.tooltip_interval <- function(lower, upper, format) {
  ifelse(is.na(lower), NA_character_, paste0("[", format(lower), ", ", format(upper), "]"))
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
#' @param digits Decimal places of the values on the lines of plot_cfa_mi(). With more than two, the indices and
#'   changes have more digits than usual, too.
#' @return See `.plot_tooltip()`.
#' @keywords internal
#' @noRd
.mi_tooltip <- function(df, p_adjust, level, labels, multi_group, digits = 2L) {
  digits <- max(2L, digits)
  change <- function(x) .tooltip_signif(x, digits + 1L)
  sepc  <- ifelse(df$lhs == df$rhs, NA_real_, df$sepc_all)
  delta <- vapply(df$delta, function(x) if (is.na(x)) NA_character_ else format(x, nsmall = 2), "")
  # Short forms of the meanings in the help page of modification_indices()
  decision <- c(
    "m"      = "misspecified",
    "nm"     = "not misspecified",
    "epc:m"  = "misspecified, |std. EPC| > delta",
    "epc:nm" = "not relevant, |std. EPC| \u2264 delta",
    "i"      = "inconclusive"
  )
  decision <- .escape_html(paste("Decision:", unname(decision[df$decision])))
  decision[is.na(df$decision)] <- NA
  epc <- stats::setNames(
    list(change(df$epc), change(df$epc_se), .tooltip_interval(df$epc_lower, df$epc_upper, change)),
    c("EPC", "SE", paste0(format(100 * level), "% CI"))
  )
  .plot_tooltip(
    heading   = trimws(paste(df$lhs, df$op, df$rhs)),
    # The right side of `|` is a threshold
    variables = list(df$lhs, ifelse(df$op == "|", NA, df$rhs)),
    labels    = labels,
    group     = if (multi_group) df$group,
    lines     = list(
      .tooltip_line(MI = .fnum(df$mi, digits), "scaled MI" = .fnum(df$mi_scaled, digits)),
      .tooltip_line(p = .tooltip_p(df$p_value),
                    "adj. p" = if (p_adjust != "none") .tooltip_p(df$p_adjusted)),
      do.call(.tooltip_line, epc),
      .tooltip_line("std. EPC" = .fnum(sepc, max(3L, digits)), delta = delta, power = .fnum(df$power, 2)),
      structure(decision, symbols = if (!all(is.na(decision))) "Decision")
    )
  )
}

#' Tooltips of constraint_plot(), and of the constraints in plot_cfa_mi()
#'
#' @param df Data of the points, from `.ct_plot_x2()` or `.ct_plot_epv()`. For `"epv"` it can also have
#'   `held_equal` (text that names the set) and `one_df` (statistic converted to 1 df).
#' @param tests,test Lists from `.ct_tests()` and `.ct_plot_test()`.
#' @param y,p_adjust,refit Arguments of [constraint_plot()].
#' @param labels Result of `.plot_item_labels()`.
#' @param digits See `.mi_tooltip()`.
#' @return See `.plot_tooltip()`.
#' @keywords internal
#' @noRd
.ct_tooltip <- function(df, tests, test, y, p_adjust, refit, labels, digits = 2L) {
  value <- function(x) .tooltip_signif(x, max(2L, digits) + 1L)
  tab  <- tests$table[df$row, ]
  free <- !is.null(tests$asked)
  # Names in full
  row_name <- .ct_row_labels(tests, NULL, n = Inf)[df$row]
  adjusted <- function(p) if (p_adjust != "none") p
  # Without a line break inside of the names of the statistics
  lines <- list(
    .tooltip_statistics(if (refit) "Score test: ", "\u03c7\u00b2", tab$x2, tab$df, tab$p_value,
                        adjusted(tab$p_adjusted)),
    if (refit) .tooltip_statistics("Refitted: ", "\u0394\u03c7\u00b2", tab$x2_refit, tests$df_refit[df$row],
                                   tab$p_refit, adjusted(tab$p_refit_adjusted))
  )

  if (y == "x2") {
    # The variables of all released parameters, one vector per place in the list
    vars <- lapply(tests$members[df$row], function(m) {
      m <- m[m$released, ]
      unique(c(rbind(m$lhs, ifelse(m$op == "|", "", m$rhs))))
    })
    vars <- lapply(seq_len(max(lengths(vars))), function(i) vapply(vars, `[`, "", i))
    asked <- if (free) {
      name <- vapply(tests$asked, .ct_release_name, "", NULL, Inf)[df$row]
      ifelse(tests$named[df$row], .escape_html(paste0("Released: ", name)), NA)
    }
    return(.plot_tooltip(
      heading = row_name, variables = vars, labels = labels, group = NULL,
      lines = c(
        list(asked, if (!is.null(tab[["groups"]])) .escape_html(paste0("Groups: ", tab$groups))),
        lines,
        list(if (test$converted) .tooltip_line("1-df \u03c7\u00b2" = .fnum(df$height, 2)))
      )
    ))
  }

  equal <- ifelse(df$stays_equal, "Stays equal to other parameters of its set", NA)
  .plot_tooltip(
    heading   = df$par,
    variables = list(df$lhs, ifelse(df$op == "|", NA, df$rhs)),
    labels    = labels,
    group     = df[["group"]],
    lines     = c(
      list(
        if (free) .escape_html(paste0("Release: ", row_name)),
        if (!is.null(df[["held_equal"]])) {
          ifelse(is.na(df$held_equal), NA, .escape_html(paste0("Held equal: ", df$held_equal)))
        },
        if (!all(is.na(equal))) equal,
        .tooltip_line(common = value(df$common),
                      expected = value(df$expected),
                      refitted = if (refit) value(df$value),
                      "diff." = value(df$height))
      ),
      lines,
      list(if (!is.null(df[["one_df"]])) .tooltip_line("1-df \u03c7\u00b2" = .fnum(df$one_df, 2)))
    )
  )
}

#' Explanations of the symbols of `.ct_tooltip()`
#' @inheritParams .ct_tooltip
#' @return Named character vector for `.tooltip_glossary()`.
#' @keywords internal
#' @noRd
.ct_glossary <- function(tests, refit) {
  scaled <- ifelse(tests$scaled, "scaled ", "")
  c(
    "common"   = "common estimate",
    "expected" = "value expected after the release",
    "refitted" = "estimate of the refitted model",
    "diff."    = paste(if (refit) "refitted" else "expected", "minus common"),
    "\u03c7\u00b2"       = paste0(scaled[1L], "score statistic"),
    "\u0394\u03c7\u00b2" = paste0(scaled[2L], "chi-square difference"),
    "df"       = "degrees of freedom",
    "1-df \u03c7\u00b2"  = "value with 1 df and the same p"
  )
}

#' Tooltips of person_fit_plot() with `type = "detail"` and `"overview"`
#' @param cells Result of `.person_fit_plot_cells()`.
#' @param type,level,range Arguments of [person_fit_plot()].
#' @param labels Result of `.plot_item_labels()`.
#' @param levels Labels of the categories in the model, which the x axis can show.
#' @param categories Result of `.plot_value_labels()`.
#' @return See `.plot_tooltip()`.
#' @keywords internal
#' @noRd
.person_fit_tooltip <- function(cells, type, level, range, labels, levels, categories) {
  # The same decimals for all numbers of a continuous item: those of the tiles, and two digits for the SD
  digits <- pmax(.person_fit_plot_digits(cells),
                 stats::ave(1 - floor(log10(cells$sd)), cells$item, FUN = max))
  digits[cells$ordinal] <- 2
  number <- function(x) sub("^-", "\u2013", .person_fit_plot_number(x, digits))
  answer <- number(cells$answer)
  if (type == "detail") {
    lines <- list(
      ifelse(cells$ordinal, NA, .person_fit_tooltip_answer(answer, expected = number(cells$expected))),
      .person_fit_tooltip_tails(cells),
      .person_fit_tooltip_categories(cells, level, range, levels, categories)
    )
  } else {
    answer <- ifelse(cells$ordinal, .person_fit_plot_numbers(cells)$answer, answer)
    label  <- mapply(function(item, k) if (is.na(k)) NA_character_ else categories[[item]][k],
                     cells$item, cells$category)
    difference <- cells$answer - cells$expected
    in_sds     <- paste0(" (", .fnum(difference / cells$sd), "\u00a0<i>SD</i>s)")
    lines <- list(
      .person_fit_tooltip_answer(answer, .person_fit_tooltip_label(answer, label),
                                 number(cells$expected), number(cells$sd)),
      ifelse(is.na(difference), NA, paste0(.tooltip_line(Difference = number(difference)), in_sds))
    )
  }
  .plot_tooltip(paste0("Person ", cells$.rid, ", ", cells$item), list(cells$item), labels,
                if (!anyNA(cells$.group)) cells$.group, lines)
}

#' Line with the answer and the expected answer
#' @param answer,expected,sd Formatted numbers; `answer` is `NA` if there is none, `sd` can be `NULL`.
#' @param label Text after the answer, HTML.
#' @return Character vector of HTML.
#' @keywords internal
#' @noRd
.person_fit_tooltip_answer <- function(answer, label = "", expected, sd = NULL) {
  paste0(ifelse(is.na(answer), "No answer", paste0(.tooltip_line(Observed = answer), label)), ", ",
         .tooltip_line(expected = expected, SD = sd))
}

#' Label of a category in parentheses, if it says something else than what is shown
#' @param shown What the plot shows for the categories.
#' @param label Their labels, or `NA`.
#' @return Character vector of HTML, `""` for no label.
#' @keywords internal
#' @noRd
.person_fit_tooltip_label <- function(shown, label) {
  ifelse(is.na(label) | label == shown, "", .escape_html(paste0(" (", label, ")")))
}

#' Format probabilities as percentages with one decimal
#' @keywords internal
#' @noRd
.tooltip_percent <- function(p) {
  ifelse(p < 0.001, "< 0.1%", ifelse(p > 0.999, "> 99.9%", paste0(.fnum(100 * p, 1), "%")))
}

#' Line with the probabilities of a lower and a higher answer to continuous items
#' @inheritParams .person_fit_tooltip
#' @return Character vector of HTML, the smaller probability in bold; `NA` for ordinal items and without an
#'   answer.
#' @keywords internal
#' @noRd
.person_fit_tooltip_tails <- function(cells) {
  out <- rep(NA_character_, nrow(cells))
  i   <- which(!cells$ordinal & !is.na(cells$answer))
  if (!length(i)) return(out)
  tail <- function(lower) {
    mapply(function(d, y) sum(d$w * stats::pnorm(y, d$m, d$s, lower.tail = lower)), cells$dist[i], cells$answer[i])
  }
  bold   <- function(x, which) ifelse(which, paste0("<b>", x, "</b>"), x)
  lower  <- tail(TRUE)
  higher <- tail(FALSE)
  out[i] <- paste0(bold(.tooltip_line("P(lower)" = .tooltip_percent(lower)), lower < higher), ", ",
                   bold(.tooltip_line("P(higher)" = .tooltip_percent(higher)), lower >= higher))
  out
}

#' Lines with the probabilities of the categories and the range of the expected answers
#' @inheritParams .person_fit_tooltip
#' @return Character vector of HTML, the observed category in bold; `NA` for continuous items.
#' @keywords internal
#' @noRd
.person_fit_tooltip_categories <- function(cells, level, range, levels, categories) {
  axis <- .person_fit_plot_categories(cells[cells$ordinal, ], levels)
  name <- paste0(if (range == "central") "Central ", format(100 * level), "% range: ")
  vapply(seq_len(nrow(cells)), function(i) {
    cell <- cells[i, ]
    if (!cell$ordinal) return(NA_character_)
    p     <- cell$dist[[1L]]$p
    shown <- axis[seq_along(p)]
    lines <- paste0(.escape_html(shown), .person_fit_tooltip_label(shown, categories[[cell$item]]), ":\u00a0",
                    gsub(" ", "\u00a0", .escape_html(.tooltip_percent(p)), fixed = TRUE))
    own <- cell$category
    if (!is.na(own)) lines[own] <- paste0("<b>", lines[own], "</b>")
    ends <- .escape_html(shown[unique(c(cell$from, cell$to))])
    paste(c(if (is.na(own)) "No answer", lines, paste0(name, paste(ends, collapse = " to "))), collapse = "<br>")
  }, "")
}

#' Explanation of the tooltips of `.person_fit_tooltip()`, for the text below the plot
#' @param ordinal Logical vector: is the item ordinal?
#' @param type Argument of [person_fit_plot()].
#' @return Single string.
#' @keywords internal
#' @noRd
.person_fit_glossary <- function(ordinal, type) {
  text <- if (type == "overview") {
    paste("expected, SD = mean and standard deviation of the answer under the model,",
          "given the other answers of the person")
  } else {
    paste(c(
      if (any(ordinal)) {
        paste0("probabilities of the answers", if (!all(ordinal)) " to ordinal items", ", the observed one in bold")
      },
      if (!all(ordinal)) {
        c("expected = mean of the answers under the model",
          "P(lower), P(higher) = probability of a lower or higher answer, the smaller one in bold")
      }
    ), collapse = "; ")
  }
  paste0("Tooltips: ", gsub(" = ", "\u00a0= ", text, fixed = TRUE))
}

#' Tooltips of person_fit_plot() with `type = "scatter"`
#' @param data Result of `.person_fit_scatter_data()`.
#' @param model Attribute `lavdiag_person_fit_model` of the result of [person_fit()].
#' @param p_adjust Method of the correction, see [person_fit()].
#' @param labels Result of `.plot_item_labels()`.
#' @return See `.plot_tooltip()`.
#' @keywords internal
#' @noRd
.person_fit_scatter_tooltip <- function(data, model, p_adjust, labels) {
  # Scores minus the mean of the group, in SDs of the factor in the group; Phi can also have second-order factors.
  # A factor without loadings in the group of a person has no scores there: NA
  factors <- .person_fit_scatter_factors(model)
  sds <- do.call(rbind, Map(function(extreme, par) {
    scores <- extreme$scores
    scores <- scores / rep(sqrt(diag(par$Phi)[match(colnames(scores), colnames(par$Phi))]), each = nrow(scores))
    scores[, match(factors, colnames(scores)), drop = FALSE]
  }, model$extreme, model$par))
  sds  <- sds[match(data$.rid, unlist(model$rid)), , drop = FALSE]
  none <- is.na(sds)
  # Not by .tooltip_line(): the name of a factor is no symbol, also if it is "p" or "z"
  each <- lapply(seq_along(factors), function(k) {
    ifelse(none[, k], NA, paste0(.escape_html(factors[k]), "\u00a0=\u00a0", .fnum(sds[, k], 2)))
  })
  each   <- .paste_rows(each, ", ")
  scores <- structure(ifelse(is.na(each), NA, paste0("<i>SD</i>s from the mean: ", each)), symbols = "SD")
  .plot_tooltip(
    heading   = paste("Person", data$.rid),
    variables = lapply(seq_along(factors), function(k) ifelse(none[, k], NA, factors[k])),
    labels    = labels,
    group     = if (!anyNA(data$.group)) data$.group,
    lines     = list(
      .tooltip_statistics("Answers: ", "d\u00b2", data$d2, data$df, data$p_value,
                          if (p_adjust != "none") data$p_adjusted),
      .tooltip_statistics("Factor scores: ", "d\u00b2", data$scores_d2, data$scores_df, data$scores_p),
      scores
    )
  )
}

#' Explanation of the tooltips of `.person_fit_scatter_tooltip()`, for the text below the plot
#' @param tooltip Result of `.person_fit_scatter_tooltip()`.
#' @param p_adjust Method of the correction, see [person_fit()].
#' @return Single string.
#' @keywords internal
#' @noRd
.person_fit_scatter_glossary <- function(tooltip, p_adjust) {
  .tooltip_glossary(tooltip, p_adjust, more = c(
    "d\u00b2" = "squared distance of the answers from the model, and of the factor scores from the mean",
    "df" = "mean of d\u00b2 if the model is correct",
    "SD" = "standard deviation of the factor"
  ))
}

# Drawing --------------------------------------------------------------------------------------

#' Layer of points, with tooltips if the data have them
#' @param data Data of the points. A column `tooltip` makes them interactive.
#' @param mapping Aesthetics in addition to those of the plot.
#' @param ... Fixed aesthetics.
#' @param rows Which rows of `data` the layer shows, a logical vector. `NULL` for a layer with the data of the plot.
#' @param hover CSS of a point under the cursor, in addition to that of `.plot_widget()`.
#' @return A layer.
#' @keywords internal
#' @noRd
.plot_points <- function(data, mapping = ggplot2::aes(), ..., rows = NULL, hover = NULL) {
  shown <- if (!is.null(rows)) data[rows, ]
  if (!"tooltip" %in% names(data)) return(ggplot2::geom_point(mapping, shown, ...))
  # `data_id` is the number of the row: points with the same id would react together
  mapping[c("tooltip", "data_id")] <- ggplot2::aes(.data$tooltip, seq_along(.data$tooltip))
  # That of the row in `data`, because another layer can show the other rows
  if (!is.null(rows)) mapping$data_id <- which(rows)
  if (!is.null(hover)) mapping$hover_css <- hover
  ggiraph::geom_point_interactive(mapping, shown, hover_nearest = TRUE, ...)
}

#' Tooltips for the rows or tiles of person_fit_plot()
#'
#' A layer of invisible rectangles, one per item. It is the last one, because anything above it would hide it
#' from the mouse. The filling must not be fully transparent: the mouse ignores elements without a filling.
#' @param p Finished plot. Its data have one row per person and item.
#' @param tooltip Result of `.person_fit_tooltip()`, in the order of these rows.
#' @param type,probability Arguments of [person_fit_plot()].
#' @return `p` with the layer.
#' @keywords internal
#' @noRd
.person_fit_hover <- function(p, tooltip, type, probability) {
  data <- p$data
  data$tooltip <- tooltip
  data$id      <- seq_along(tooltip)
  if (type == "overview") {
    # The size of the visible tiles
    return(p + ggiraph::geom_tile_interactive(
      ggplot2::aes(tooltip = .data$tooltip, data_id = .data$id), data = data,
      width = 0.96, height = 0.92, fill = "#FFFFFF01"
    ))
  }
  # The part of a rectangle that is below the line of the item. Tiles and strips are centered on it. Bars reach
  # up to 0.6 above it, their points are 0.21 below it. The points of the curves are on it and need room for
  # their lower half; the tip of a curve that is higher than 0.8 therefore belongs to the item above
  kind    <- as.character(data$kind)
  ordinal <- kind == "Ordinal items"
  below   <- ifelse(ordinal, if (probability == "height") 0.4 else 0.5, if (probability == "color") 0.5 else 0.2)
  # Infinite limits do not change the scale
  lowest  <- data$row == stats::ave(data$row, kind, FUN = min)
  highest <- data$row == stats::ave(data$row, kind, FUN = max)
  data$ymin <- ifelse(lowest, -Inf, data$row - below)
  data$ymax <- ifelse(highest, Inf, data$row + 1 - below)
  p + ggiraph::geom_rect_interactive(
    ggplot2::aes(xmin = -Inf, xmax = Inf, ymin = .data$ymin, ymax = .data$ymax,
                 tooltip = .data$tooltip, data_id = .data$id),
    data = data, fill = "#FFFFFF01"
  )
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
#' toolbar (33), rounded up. The minimum keeps the plot visible in a very low window, and a high plot
#' legible.
#' @param p A ggplot object.
#' @param n_panels Number of panels.
#' @param size Width and height in inches.
#' @param hover CSS of the element under the cursor.
#' @param min_ppi Lowest width in pixels per inch of the width of the plot, or `NULL` for 200 pixels.
#' @return A `girafe` object.
#' @keywords internal
#' @noRd
.plot_widget <- function(p, n_panels, size = .plot_widget_size(n_panels), hover = "stroke-width:3px;",
                         min_ppi = NULL) {
  if (isTRUE(getOption("knitr.in.progress"))) size <- NULL
  w <- withr::with_preserve_seed(ggiraph::girafe(
    ggobj      = p,
    width_svg  = size[1],
    height_svg = size[2],
    options    = list(
      ggiraph::opts_tooltip(css = paste0(
        "max-width:26em;padding:6px 8px;border-radius:3px;background:#222222;color:white;",
        "font-family:sans-serif;font-size:13px;line-height:1.35;"
      )),
      ggiraph::opts_hover(css = hover, nearest_distance = 20),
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
  min_width <- if (is.null(min_ppi)) 200 else {
    # The size of a chunk is known to ggiraph only, which writes it into the SVG with 72 units per inch
    round(min_ppi / 72 * as.numeric(sub(".*? viewBox='0 0 ([0-9.]+) .*", "\\1", w$x$html)))
  }
  # x.ratio: width / height of the plot
  htmlwidgets::onRender(w, paste0(
    "function(el, x) {",
    " el.style.maxWidth = 'max(", min_width, "px, calc((100vh - 55px) * ' + x.ratio + '))'; }"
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

#' Width and height of the widget of person_fit_plot() in inches
#'
#' Rows and tiles have a fixed size, so that they stay legible with many items or persons.
#' @param cells Result of `.person_fit_plot_cells()`.
#' @param labels Labels of the persons in the overview.
#' @param type,probability Arguments of [person_fit_plot()].
#' @return Numeric vector with the width and the height.
#' @keywords internal
#' @noRd
.person_fit_widget_size <- function(cells, labels, type, probability) {
  n_persons <- length(unique(cells$.rid))
  items     <- unique(cells$item)
  if (type == "overview") {
    # Labels of the persons and of the items, which can be turned; legend, caption
    return(c(max(8, 0.55 * length(items) + 0.08 * max(nchar(labels)) + 1.8),
             max(4, 0.3 * n_persons + 0.08 * max(nchar(items)) + 1.6)))
  }
  ordinal <- cells$ordinal[match(items, cells$item)]
  both    <- length(unique(ordinal)) == 2L
  n_col   <- .person_fit_plot_columns(n_persons, both)
  n_row   <- ceiling(n_persons * (1 + both) / n_col)
  # All panels are as high as the one that needs most; at least 1.2 inches
  panel   <- max(1.2, sum(ordinal) * if (probability == "height") 0.32 else 0.24,
                 sum(!ordinal) * if (probability == "color") 0.24 else 0.32)
  # Two columns have 9.5 inches. More of them get less room each, or the text is too small in a usual window
  c(max(8, 5.5 + 2 * n_col), n_row * (panel + 0.8) + 1.4)
}
