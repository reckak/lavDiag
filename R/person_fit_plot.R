#' Answers of single persons next to those that the model expects
#'
#' Shows for persons from the result of [person_fit()] which answers do not fit the model, and how. For
#' every answer, the model says how probable it was given the other answers of the same person. The
#' plot shows this in detail for a few persons, or in short for many.
#'
#' @section How to read the plot:
#' **`type = "detail"`** has one panel per person and one row per item. The point is the answer of the
#' person. Behind it is what the model expects:
#'
#' * ordinal items: a tile for every category, the darker, the more probable the answer;
#' * continuous items: the density of the answers as a curve. The x axis is in standard deviations from the
#'   mean of the item according to the model (in the person's group).
#'
#' `probability` changes this. With `"height"`, ordinal items have bars whose height is the probability; the
#' point is below the bar of the answer. This shows the probabilities more exactly if there are few items; with
#' about 20 the bars become too low. With `"color"`, continuous items have strips that are dark where
#' answers are probable, which suits long questionnaires. Heights have the same scale in the whole plot, while the
#' color of a strip is relative to the most probable answer to the item.
#'
#' A point is filled if the answer is outside the range that contains the share `level` of the expected
#' answers. For a continuous item, the limits are the quantiles with equal tails on both sides. For an ordinal
#' item, there are two definitions:
#'
#' * `range = "narrowest"` (default): the fewest neighboring categories that together have a probability of at
#'   least `level`; of several such ranges, the most probable one.
#' * `range = "central"`: an answer is outside if this answer and all more extreme ones in the same direction
#'   together have a probability of at most `(1 - level) / 2`, for example 2.5%.
#'
#' If the model has ordinal and continuous items, every person has two panels.
#'
#' **`type = "overview"`** has one row per person and one column per item. The color shows the deviation,
#' answer minus expected answer in standard deviations: blue if the answer is higher than expected, red if
#' it is lower. The number in a tile is the answer; `show_expected = TRUE` adds the expected answer in small
#' type. The number of an ordinal answer is its label, if the labels are numbers with at most two characters,
#' for example 0 to 3, and otherwise the number of the category.
#'
#' In a plot 20 cm wide, the answers are legible for up to about 60 ordinal or 15 continuous items, together
#' with the expected answers for about 20 or 9. With more items, leave out the numbers
#' (`show_observed = FALSE`), choose some `items` or make the plot wider. Make it higher for many persons.
#'
#' @section Expected answers:
#' What the model expects for an item comes from the *other* answers of the person, so the answer in question
#' does not pull its own expected value toward itself. This has a limit: if several answers of a person
#' deviate, they also distort what is expected of the others, and an ordinary answer can look unusual.
#'
#' With continuous indicators only, the distribution of an answer given the others is a normal
#' distribution that follows from the means and covariances implied by the model. With ordinal and mixed
#' indicators it is the mean over the factor values that are plausible given the other answers. The
#' estimates are those with which [person_fit()] tested the persons, with `refit = TRUE` the last ones. Missing
#' answers are not used; their item has no point (or a white tile), but the expected answer is shown.
#'
#' @section Points and test:
#' The p-value in the label belongs to the test of [person_fit()], which judges all answers together. A
#' person can be flagged although no point is filled, because several moderate deviations add up. And
#' a filled point alone is no misfit: at `level = 0.95`, 5% of the answers to continuous items are outside the
#' range if the persons follow the model. With ordinal items they are fewer, because the range consists of whole
#' categories and has a probability of *at least* `level`. `range = "narrowest"` marks more answers than
#' `"central"`, also of persons who follow the model, but not many of those; `"central"` marks hardly any if there
#' are few categories. The shares in a trial with one factor and 12 items:
#'
#' | Categories | Follow the model: `"narrowest"` | `"central"` | Random answers: `"narrowest"` | `"central"` |
#' |---|---|---|---|---|
#' | 2 | 0.2 to 0.6% | 0.0 to 0.2% | 0.3% | 0.1% |
#' | 3 or 4 | 0.6 to 1.0% | 0.2 to 0.3% | 3 to 7% | 1 to 3% |
#' | 5 or 7 | 1.4 to 2.3% | 0.4 to 0.8% | 10 to 23% | 4 to 16% |
#'
#' @section Typical patterns:
#' * Points in one vertical line: the same answer to all items.
#' * Points on the wrong side only for negatively worded items: the wording was overlooked.
#' * Points scattered over improbable answers, on both sides: random answers.
#'
#' None of these patterns proves that a person was careless. They can have other reasons, for example an unusual
#' but honest combination of answers, or a model that does not fit a group of persons.
#'
#' @section Interactive version:
#' With `interactive = TRUE` the plot is an HTML widget, made with the package ggiraph. A tooltip appears
#' when the mouse pointer is anywhere in the row of an item or, with `type = "overview"`, on a tile. It shows the
#' number of the person, the item, its label (argument `labels`), in multi-group models the group, and
#'
#' * `type = "detail"`, ordinal items: the probability of every category, the answer in bold, and the range
#'   of the expected answers;
#' * `type = "detail"`, continuous items: the answer, the expected answer and the probabilities of a lower and
#'   of a higher answer, the smaller one in bold;
#' * `type = "overview"`: the answer, the expected answer with its standard deviation, and the difference
#'   between the two, also in standard deviations.
#'
#' The text on the left below the plot explains the tooltips. The buttons below it zoom the plot and save it as
#' a picture. The plot gets larger with more items and persons, so you may have to scroll.
#'
#' * The tooltips need HTML output: the Viewer of RStudio, a web browser or an HTML
#'   report. Use `interactive = FALSE` for static formats such as PDF and Word.
#' * The result is not a `ggplot2` object, so nothing can be added to it with `+`. Set the
#'   theme with [ggplot2::theme_set()] before the call.
#' * [htmlwidgets::saveWidget()] saves the widget as an HTML file. A self-contained file has
#'   several megabytes, because ggiraph includes the fonts.
#'
#' @param x Result of [person_fit()], or rows of it, for example `x[x$p_value < 0.05, ]`.
#' @param type `"detail"` (default) for one panel per person, `"overview"` for one row per person.
#' @param persons `NULL` (default) for the persons with the smallest p-values in `x`, or a vector with the numbers
#'   of the persons to show (column `.rid`), in the order of the panels or rows. Persons who could not be
#'   tested are shown only if they are named here.
#' @param n Number of persons to show if `persons` is `NULL`. The default `NULL` means 4 for `"detail"` and 20
#'   for `"overview"`. Of persons with the same p-value, those with the larger distance come first.
#' @param items `NULL` (default) for all items, or a character vector with the names of the items to show, in this
#'   order. The expected answers use all answers in any case.
#' @param level Single number between 0 and 1 (default 0.95); the share of the expected answers that the range
#'   contains. Only for `type = "detail"`, as the next two arguments.
#' @param range Definition of the range for ordinal items: `"narrowest"` (default), the fewest neighboring
#'   categories, or `"central"`, with equal limits for the tails on both sides. See *How to read the plot*. For
#'   continuous items, both are the range between the two quantiles.
#' @param probability How the probabilities of the answers are shown: `"color"`, `"height"` (bars and
#'   curves) or `"auto"` (default), that is color for ordinal and height for continuous items.
#' @param show_observed `TRUE` (default) or `FALSE`; whether the tiles have the answer as a number. This and the
#'   next two arguments are only for `type = "overview"`.
#' @param show_expected `TRUE` or `FALSE` (default); whether the tiles have the expected answer, in small type.
#' @param bold_observed `TRUE` or `FALSE` (default); whether the answer is in bold type. No effect without
#'   `show_observed`.
#' @param title Optional plot title.
#' @param interactive `FALSE` (default) for a `ggplot2` object, `TRUE` for an HTML widget
#'   with tooltips, which needs the package ggiraph. See *Interactive version*.
#' @param labels Labels of the items for the tooltips: `NULL` (default) for none, a data frame whose columns
#'   have the attribute `"label"` (as in data imported with haven or labeled with labelled), usually the data
#'   of the model, or a character vector with the names of the items as names. A data frame can also have
#'   value labels for the categories of ordinal items, in the attribute `"labels"` of its columns; the
#'   tooltips show them, too. The labels have to be given here because lavaan does not keep them. Items without
#'   a label are shown by name only. Not used with `interactive = FALSE`.
#'
#' @return A `ggplot2` object. The label of a person has the number of the row in the data (`.rid`), the
#'   group in multi-group models, the p-value and, unless [person_fit()] was called with `p_adjust = "none"`, the
#'   corrected p-value. A caption explains the plot; remove it with `+ ggplot2::labs(caption = NULL)`.
#'   The *p* in the labels of the persons and in the caption and the *SD* in the titles of the x axis and the
#'   legend are italic, unless you add a complete theme such as [ggplot2::theme_bw()] or, for the caption and the
#'   legend, change the theme element `plot.caption` or `legend.title`. A complete theme set with
#'   [ggplot2::theme_set()] before the call keeps the italics.
#'
#'   The element `data` of the plot has one row per person and item with the columns `.rid`, `.gid`, `.group`,
#'   `item`, `answer`, `expected` (the expected answer), `sd` (its standard deviation) and, depending on the
#'   type, `lower`, `upper` (limits of the range) and `outside`, or `deviation` (answer minus expected
#'   answer in standard deviations); the other columns serve the drawing. Ordinal answers are numbers as
#'   described for `"overview"`.
#'
#'   With `interactive = TRUE`, an HTML widget of class `girafe`; see *Interactive version*.
#'
#' @seealso [person_fit()] for the test, [item_fit_plot()] for the fit of single items
#' @family lavDiag-visualization
#'
#' @examples
#' model <- "visual  =~ x1 + x2 + x3
#'           textual =~ x4 + x5 + x6
#'           speed   =~ x7 + x8 + x9"
#' fit <- lavaan::cfa(model, data = lavaan::HolzingerSwineford1939)
#' res <- person_fit(fit)
#'
#' # The four persons with the smallest p-values
#' person_fit_plot(res)
#' person_fit_plot(res, probability = "color")
#' # Certain persons and items
#' person_fit_plot(res, persons = c(105, 1), items = c("x4", "x5", "x6"))
#' # Many persons
#' person_fit_plot(res, type = "overview", n = 12)
#' person_fit_plot(res, type = "overview", n = 12, show_expected = TRUE, bold_observed = TRUE)
#'
#' @examplesIf requireNamespace("ggiraph", quietly = TRUE)
#' \donttest{
#' # Interactive version: labels and probabilities in a tooltip
#' items <- c(x1 = "Visual perception", x2 = "Cubes", x3 = "Lozenges",
#'            x4 = "Paragraph comprehension", x5 = "Sentence completion",
#'            x6 = "Word meaning", x7 = "Speeded addition",
#'            x8 = "Speeded counting of dots",
#'            x9 = "Speeded discrimination straight and curved capitals")
#' person_fit_plot(res, interactive = TRUE, labels = items)
#' }
#'
#' @export
person_fit_plot <- function(x, type = c("detail", "overview"), persons = NULL, n = NULL, items = NULL,
                            level = 0.95, range = c("narrowest", "central"),
                            probability = c("auto", "color", "height"), show_observed = TRUE,
                            show_expected = FALSE, bold_observed = FALSE, title = NULL,
                            interactive = FALSE, labels = NULL) {
  given <- c(level = !missing(level), range = !missing(range), probability = !missing(probability),
             show_observed = !missing(show_observed),
             show_expected = !missing(show_expected), bold_observed = !missing(bold_observed))
  type  <- match.arg(type)
  range <- match.arg(range)
  probability <- match.arg(probability)
  .mi_check_share(level, "level")
  .check_flag(show_observed, "show_observed")
  .check_flag(show_expected, "show_expected")
  .check_flag(bold_observed, "bold_observed")
  .check_flag(interactive, "interactive")
  other   <- if (type == "detail") names(given)[4:6] else names(given)[1:3]
  ignored <- other[given[other]]
  if (length(ignored)) {
    rlang::warn(paste0("person_fit_plot(): ", paste0("`", ignored, "`", collapse = ", "),
                       if (length(ignored) > 1L) " are" else " is", " not used for `type = \"", type, "\"`."))
  }
  rows  <- .person_fit_plot_rows(x, type, persons, n)
  model <- attr(x, "lavdiag_person_fit_model", exact = TRUE)
  known <- colnames(model$data[[1L]])
  items <- .person_fit_plot_items(items, known)
  categories <- if (interactive) .plot_value_labels(labels, model$levels)
  labels <- .plot_check_interactive(known, interactive, labels, warn = identical(categories, model$levels))
  p_adjust <- attr(x, "lavdiag_person_fit_meta", exact = TRUE)$p_adjust

  cells <- .person_fit_plot_cells(rows, items, model, type, level, range)
  person_labels <- .person_fit_plot_label(rows, p_adjust, ", ")
  if (type == "detail") {
    p <- .person_fit_plot_detail(cells, rows, p_adjust, probability, model$levels) |>
      .plot_add_italics(c("strip.text", "strip.text.x"), .caption_italic) |>
      .plot_add_italics(c("axis.title", "axis.title.x"), .sd_italic)
  } else {
    p <- .person_fit_plot_overview(cells, person_labels, show_observed, show_expected, bold_observed) |>
      .plot_add_italics(c("axis.text", "axis.text.y"), .caption_italic) |>
      .plot_add_italics("legend.title", .sd_italic)
  }
  p <- .plot_add_caption(p, .person_fit_plot_caption(
    cells, type, level, range, probability, p_adjust, show_observed, show_expected, bold_observed,
    who = .person_fit_plot_who(x, persons, nrow(rows), sum(lengths(model$rid)))
  ), if (interactive) .person_fit_glossary(cells$ordinal, type))
  if (!is.null(title)) p <- p + ggplot2::labs(title = title)
  if (!interactive) return(p)
  tooltip <- .person_fit_tooltip(cells, type, level, range, labels, model$levels, categories)
  .plot_widget(
    .person_fit_hover(p, tooltip, type, probability),
    size    = .person_fit_widget_size(cells, person_labels, type, probability),
    hover   = "stroke:#262626;stroke-width:1.5px;",
    min_ppi = 75
  )
}
