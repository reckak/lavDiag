#' Hopper plot of the largest residual correlations
#'
#' Draws a "hopper" plot of the `n_max` largest absolute residual correlations
#' (Bentler type) computed by [resid_cor()], ordered from the largest, with one
#' panel per group for multi-group models, in the order of the groups in the model.
#' The y axis starts at zero, so the heights can be compared. The plot was proposed by
#' Fife et al. (n.d., p. 8). With `reference = "robust"` it also shows how large these
#' residuals would be if the model were correct.
#'
#' @section Filled and open points:
#' A filled point is a pair whose residual differs significantly from zero after the
#' correction for multiple testing: its `p_adjusted` in [resid_cor()] is below
#' `1 - level`. The correction covers all pairs of the group, not only the ones shown, so
#' it does not depend on `n_max`. If lavaan returns no z-statistics, all points look the
#' same.
#'
#' The points and the reference band are different tests, and they can disagree:
#' * The points test single pairs, with the standard errors of lavaan.
#' * The band is about ranks. It compares all residuals shown with those of a correct
#'   model, and does not say which pairs differ from zero.
#'
#' For models fitted with plain ML, the standard errors of lavaan assume normal data. With
#' heavy-tailed data the p-values can be far too small, and too many points are then filled
#' (see *p-values* in [resid_cor()]). The band with `reference = "robust"` does not assume
#' normal data.
#'
#' @section Models with covariates:
#' For models fitted with `conditional.x = TRUE`, the default of lavaan for ordinal items with
#' exogenous covariates, the residuals are those given the covariates, and pairs with a covariate
#' show the residual of a standardized slope, not of a correlation (see *Models with covariates* in
#' [resid_cor()]). The caption says so. Both kinds are ordered by size together, although their
#' scales differ. No reference band is available for these models; refit
#' the model with `conditional.x = FALSE` for one.
#'
#' @section Reference band:
#' With `reference = "robust"` or `"normal"`, a shaded area runs from zero to the
#' upper limit chosen by `band`, and a dashed line shows the median, both for
#' samples in which the model is correct. The values are those of
#' [resid_reference()] for the same arguments and the same `seed`; its help page
#' describes the method, the evidence for it, its limitations and the supported
#' models. Limits and median belong to the rank (largest, second largest, ...),
#' not to the pair of variables at this position.
#'
#' * `band = "simultaneous"` (default) holds for all residuals shown together. If a
#'   point lies above it, a joint test of these residuals rejects the model at the
#'   level `1 - level`. In a multi-group plot the band is joint over all panels.
#' * `band = "pointwise"` holds for one rank at a time. With several points, a
#'   correct model has at least one above it with a probability of more than
#'   `1 - level`.
#'
#' The caption gives the p-values of two tests, whichever band is drawn. In a multi-group plot
#' both are joint over all panels.
#' * The envelope test compares all residuals shown (`p_value` in [resid_reference()]). It
#'   agrees with the simultaneous band.
#' * The other test is about the largest residual alone (`p_largest`). It can disagree with the
#'   band. With one residual per panel, both tests are the same, and there is one p-value.
#'
#' See *How to read the reference* before you use both.
#'
#' Use `reference = "normal"` only for normal continuous data, or for a model
#' fitted to summary statistics, for which no other reference is available. With
#' heavy-tailed data its band is far too low and rejects most correct models (see
#' *Normal-theory reference* in [resid_reference()]).
#'
#' **Missing values:** for a model fitted with `missing = "ml"` to data with missing
#' values, both references by default assume that the values are missing completely at
#' random, and the function warns. If that does not hold, a correct model can exceed the
#' band more often than the nominal level. Compare the plot with
#' `reference = "robust", information = "observed"` (see *Information matrix* in
#' [resid_reference()]).
#'
#' In a panel with a single residual, the band is drawn as a bar and the median as a
#' dashed segment. The band carries Monte Carlo error: set `seed` for a reproducible plot.
#'
#' @inheritSection resid_reference How to read the reference
#'
#' @section Interactive version:
#' With `interactive = TRUE` the plot is an HTML widget, made with the package ggiraph. A
#' tooltip appears when the mouse pointer is at a point. It shows the full names of the variables, their
#' labels (argument `labels`), in multi-group models the group, and the rounded statistics
#' of the point. The text on the left below the plot explains the abbreviations in the tooltips.
#' The buttons below it zoom the plot and save it as a picture. The plot shrinks if the window is
#' too low for it, so that all of it can be seen without scrolling.
#'
#' * The tooltips need HTML output: the Viewer of RStudio, a web browser or an HTML
#'   report. Use `interactive = FALSE` for static formats such as PDF and Word.
#' * The result is not a `ggplot2` object, so nothing can be added to it with `+`. Set the
#'   theme with [ggplot2::theme_set()] before the call.
#' * [htmlwidgets::saveWidget()] saves the widget as an HTML file. A self-contained file has
#'   several megabytes, because ggiraph includes the fonts.
#'
#' @param fit A fitted `lavaan` object. For a reference band, see *Supported
#'   models* in [resid_reference()].
#' @param title Optional plot title.
#' @param n_max Number of variable pairs to show (per group when multi-group).
#'   The simultaneous band covers these pairs and changes with `n_max`.
#' @param sep Not used any more; the argument stays so that older calls keep working.
#' @param reference Reference band: `"none"` (default) for the residuals only,
#'   `"robust"` for a band that does not assume normal data, or `"normal"` for a
#'   band that is valid for normal continuous data only and, with missing values,
#'   only if they are missing completely at random.
#' @param band `"simultaneous"` (default) or `"pointwise"`; the limit shown as the
#'   band. Not used with `reference = "none"`.
#' @param level Single number between 0 and 1 (default 0.95); the coverage of the
#'   band. `1 - level` is the significance level of the filled points, also with
#'   `reference = "none"`.
#' @param n_draws Single whole number (default 10000); the number of simulated
#'   vectors of residual correlations. Not used with `reference = "none"`.
#' @param cutoff `NULL` (default) or a single number of at least 0; draws a dotted
#'   horizontal line at this absolute residual correlation, for example 0.10, in
#'   every panel. Works with and without a reference band.
#' @param seed `NULL` (default) or a single whole number. `NULL` uses the current
#'   state of R's random number generator; with a number, the band is reproducible
#'   and the random number generator of the session is left as it was. Not used
#'   with `reference = "none"`.
#' @param information `"expected"` (default) or `"observed"`; the type of information
#'   matrix that `reference = "robust"` uses for ML fits. With missing values,
#'   `"expected"` assumes that they are missing completely at random, and the function
#'   warns. No effect for the least-squares estimators (e.g. WLSMV); `"observed"` is an
#'   error with `reference = "normal"`. Not used with `reference = "none"`. See
#'   *Information matrix* in [resid_reference()].
#' @param p_adjust Character; the correction of the p-values for multiple testing that
#'   decides which points are filled, one of the methods of [stats::p.adjust()]: `"holm"`
#'   (default), `"hochberg"`, `"hommel"`, `"bonferroni"`, `"BH"`, `"BY"`, `"fdr"` (the same as
#'   `"BH"`) or `"none"`. In multi-group models each group is corrected separately. It does
#'   not change the band.
#' @param abbreviate `FALSE` (default) for the full names of the variables, `TRUE` for names
#'   shortened to about 8 characters, or a single whole number, at least 1, for another length.
#'   Different names stay different, so some can be longer. [modification_plot()] uses the same
#'   short forms for the same model and length. [resid_cor()] has the full names.
#' @param interactive `FALSE` (default) for a `ggplot2` object, `TRUE` for an HTML widget
#'   with tooltips, which needs the package ggiraph. See *Interactive version*.
#' @param labels Labels of the variables for the tooltips: `NULL` (default) for none, a data
#'   frame whose columns have the attribute `"label"` (as in data imported with haven or
#'   labeled with labelled), usually the data of the model, or a character vector with the
#'   names of the variables as names. The vector can also contain latent variables. They have
#'   to be given here because lavaan does not keep the labels of the data. Variables without
#'   a label are shown by name only. Not used with `interactive = FALSE`.
#'
#' @return A `ggplot2` object. A caption describes the points and the band and gives the p-values
#'   of the reference; remove it with `+ ggplot2::labs(caption = NULL)`. The *p* in it is italic
#'   unless you change the theme element `plot.caption` or add a complete theme such as
#'   [ggplot2::theme_bw()].
#'
#'   With `interactive = TRUE`, an HTML widget of class `girafe`. Its tooltips show the
#'   residual correlation with its sign, standard error, z-statistic and p-values from
#'   [resid_cor()]. With a reference band they also show the median and the limit, which
#'   belong to the rank of the point and not to the pair.
#'
#' @references
#' Fife, D. A., Brunwasser, S., & Merkle, E. C. (n.d.). *Seeing the impossible:
#' Visualizing latent variable models with flexplavaan* (Unpublished manuscript).
#' <https://github.com/dustinfife/flexplavaan>
#'
#' Kline, R. B. (2023). *Principles and practice of structural equation modeling*
#' (5th ed.). Guilford Press.
#'
#' Saris, W. E., Satorra, A., & van der Veld, W. M. (2009). Testing structural
#' equation models or detection of misspecifications? *Structural Equation
#' Modeling, 16*(4), 561-582. \doi{10.1080/10705510903203433}
#'
#' @seealso [resid_reference()] for the reference values as a table with the
#'   p-values, [resid_cor()] for all residuals with their p-values, [resid_corrplot()],
#'   [modification_plot()] for the largest modification indices
#' @family lavDiag-visualization
#' @importFrom rlang .data
#'
#' @examples
#' HS.model <- '
#'   visual  =~ x1 + x2 + x3
#'   textual =~ x4 + x5 + x6
#'   speed   =~ x7 + x8 + x9
#' '
#' fit <- lavaan::cfa(HS.model,
#'                    data = lavaan::HolzingerSwineford1939)
#' hopper_plot(fit, n_max = 10)
#'
#' # What a correct model would produce: simultaneous 95% band and median, with a
#' # guide line at 0.10. n_draws = 2000 keeps the example fast; the default is 10000
#' hopper_plot(fit, reference = "robust", cutoff = 0.10, n_draws = 2000, seed = 1)
#'
#' @examplesIf requireNamespace("ggiraph", quietly = TRUE)
#' \donttest{
#' # Interactive version: names, labels and statistics in a tooltip
#' items <- c(x1 = "Visual perception", x2 = "Cubes", x3 = "Lozenges",
#'            x4 = "Paragraph comprehension", x5 = "Sentence completion",
#'            x6 = "Word meaning", x7 = "Speeded addition",
#'            x8 = "Speeded counting of dots",
#'            x9 = "Speeded discrimination straight and curved capitals")
#' hopper_plot(fit, interactive = TRUE, labels = items)
#' }
#'
#' @export
hopper_plot <- function(fit, title = NULL, n_max = 15, sep = "___",
                        reference   = c("none", "robust", "normal"),
                        band        = c("simultaneous", "pointwise"),
                        level       = 0.95,
                        n_draws     = 10000,
                        cutoff      = NULL,
                        seed        = NULL,
                        information = c("expected", "observed"),
                        p_adjust    = "holm",
                        abbreviate  = FALSE,
                        interactive = FALSE,
                        labels      = NULL) {
  # stop early if not a lavaan fit (internal helper)
  .assert_lavaan_fit(fit)
  reference   <- match.arg(reference)
  band        <- match.arg(band)
  information <- match.arg(information)
  p_adjust    <- match.arg(p_adjust, stats::p.adjust.methods)
  .mi_check_share(level, "level")
  if (!is.null(cutoff) && !(is.numeric(cutoff) && length(cutoff) == 1L &&
                            is.finite(cutoff) && cutoff >= 0)) {
    rlang::abort("`cutoff` must be NULL or a single finite number of at least 0.")
  }
  short  <- .plot_short_names(fit, abbreviate)
  labels <- .plot_check_interactive(fit, interactive, labels)
  multi_group <- !.is_single_group(fit)

  # One table of lavaan's residuals for the band and for the p-values
  table <- .resid_ref_table(fit)
  ref <- if (reference != "none") {
    .hopper_reference(
      fit,
      n_max       = n_max,
      reference   = reference,
      level       = level,
      n_draws     = n_draws,
      seed        = seed,
      information = information,
      table       = table
    ) |>
      dplyr::rename(limit = dplyr::all_of(band))
  }
  tab <- .resid_cor_p_values(table(), p_adjust)
  df  <- .hopper_plot_data(tab, ref, n_max, level, .resid_ref_groups(fit), short)
  if (interactive) {
    # `cor` of the reference is zero without sampling variance; SE, z and p are those of lavaan
    df$tooltip <- .resid_tooltip(df, tab, p_adjust, labels, multi_group, cor = df$cor,
                                 reference = .hopper_tooltip_reference(df, level))
  }

  # Adding NULL to a ggplot leaves it unchanged
  guide <- if (!is.null(cutoff)) {
    ggplot2::geom_hline(yintercept = cutoff, linetype = "dotted")
  }
  caption <- c(
    if (!is.null(ref)) .hopper_plot_caption(ref, reference, band, level, multi_group),
    .plot_points_caption(df$significant, tab[["p_value"]], if (multi_group) tab$group,
                         p_adjust, 1 - level),
    .resid_conditional_caption(fit)
  )
  p <- .plot_ranked(
    df,
    layers    = c(if (is.null(ref)) list(guide) else .hopper_plot_band(df, guide),
                  list(.plot_ranked_line(df))),
    corrected = p_adjust != "none",
    x         = "Variable pair",
    y         = if (.resid_conditional(fit)) "Absolute residual correlation or slope" else
      "Absolute residual correlation",
    colour    = "Sign"
  )
  p <- .plot_add_caption(p, if (length(caption)) paste(caption, collapse = "\n"),
                         if (interactive) .tooltip_glossary(df$tooltip, p_adjust))
  if (!is.null(title)) p <- p + ggplot2::labs(title = title)
  if (interactive) .plot_widget(p, length(unique(df$group))) else p
}

#' Rows and columns that hopper_plot() draws
#'
#' With a reference, the pairs, their order and their residuals are those of the reference, which
#' sets residuals without sampling variance to zero. The p-values are those of `tab` in both cases. The
#' order on the x axis comes from the rank, not from the order of the rows or from `abs_cor`, which
#' can have ties.
#' @param tab Tibble from [resid_cor()]; the columns with p-values can be missing.
#' @param ref `NULL`, or tibble from `.hopper_reference()` with the limit to show in `limit`.
#' @inheritParams hopper_plot
#' @param groups Labels of the groups in the order of the panels.
#' @param short Short forms from `.plot_short_names()`, or `NULL` for full names. They are used in
#'   `label` only; `position` has the full names.
#' @return Tibble with the columns that `.plot_ranked()` needs and, with a reference, `limit` and
#'   `median`.
#' @keywords internal
#' @noRd
.hopper_plot_data <- function(tab, ref, n_max, level, groups, short = NULL) {
  tab$group       <- .resid_ref_row_groups(tab)
  tab$significant <- .plot_significant(tab[["p_adjusted"]], 1 - level)

  df <- if (is.null(ref)) {
    tab |>
      dplyr::group_by(.data$group) |>
      dplyr::slice_max(.data$abs_cor, n = n_max, with_ties = FALSE) |>
      dplyr::mutate(rank = dplyr::row_number()) |>
      dplyr::ungroup()
  } else {
    k <- .resid_ref_match(ref$group, ref$pair, tab$group, tab$pair)
    dplyr::bind_cols(ref, tab[k, c("v1", "v2", "significant")])
  }
  dplyr::mutate(
    df,
    group    = factor(.data$group, levels = groups),
    label    = paste0(.use_short_names(.data$v1, short), "-", .use_short_names(.data$v2, short)),
    height   = .data$abs_cor,
    sign     = ifelse(.data$cor < 0, "Negative", "Positive"),
    # The number of the group keeps the same pair of two groups apart
    position = .reorder_within(.data$pair, .data$rank, as.integer(.data$group))
  )
}
