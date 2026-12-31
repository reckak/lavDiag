#' Q-Q plot of residual correlation z-statistics
#'
#' Plots the ordered z-statistics of all residual correlations (Bentler type, see
#' [resid_cor()]) against the quantiles of the standard normal distribution, with one
#' panel per group for multi-group models, in the order of the groups in the model. The `n`
#' pairs with the largest absolute z are labeled. With `reference = "robust"` the plot also shows where the lowest and the
#' highest points would lie if the model were correct.
#'
#' The z-statistics of a correct model follow approximately a standard normal
#' distribution, so systematic deviations from the diagonal can indicate misfit. The
#' diagonal is only a rough guide, though: it does not show how far the points of a
#' correct model lie from it by chance, the z-statistics of one model are correlated, and
#' their variance is not always 1. The reference band takes all of this into account.
#'
#' If [lavaan::lavResiduals()] reports no z-statistics, they are computed as `cor / se`.
#' If neither `z` nor `se` is available, the function stops.
#'
#' @section Models with covariates:
#' For models fitted with `conditional.x = TRUE`, the default of lavaan for ordinal items with
#' exogenous covariates, the residuals are those given the covariates, and pairs with a covariate
#' show the residual of a slope, not of a correlation (see *Models with covariates* in
#' [resid_cor()]). The caption says so. No reference band is available for these models; refit
#' the model with `conditional.x = FALSE` for one.
#'
#' @section Reference band:
#' With `reference = "robust"` or `"normal"`, vectors of all residual correlations are
#' drawn from their asymptotic distribution under a correct model (*What the reference
#' is* in [resid_reference()]). Each vector is divided by standard errors, as the
#' displayed z-statistics are, and ordered within each group. The observed and the
#' simulated points are then compared in two steps:
#'
#' 1. The mean of all points of the group is subtracted, from the observed z-statistics
#'    and from each simulated vector.
#' 2. Only the lowest 10% and the highest 10% of the points of each group (rounded up)
#'    are compared. The points between them are not tested.
#'
#' The shaded areas are the limits of this comparison and the dashed line is the median
#' of the simulated values. Both are drawn at the mean of the observed z-statistics, so
#' that they can be compared with the points directly. The limits are two-sided and
#' simultaneous: they are those of a global envelope test with the extreme rank length
#' ordering (Myllymäki et al., 2017, Section 6.1; Myllymäki & Mrkvička, 2024,
#' Appendix A.2), and hold for all compared points of all groups together. The caption
#' gives the p-value of the test. Some point lies outside the shaded areas exactly when
#' `p <= 1 - level`.
#'
#' **Why the mean is removed.** With 30 ordinal indicators, the z-statistics of correct
#' models had a small negative mean, which the asymptotic distribution does not contain.
#' A test of all points without step 1 rejected 32.5, 17.0 and 8.5% of these models with
#' 200, 500 and 1000 cases, at a nominal level of 5%.
#'
#' **Why only the tails.** With all points and the mean removed, the test had less power
#' in most settings, and with `information = "observed"` it rejected up to 19% of the
#' correct models fitted with `estimator = "MLR"`. The simulations behind these numbers
#' are described in *Evidence and limits*.
#'
#' In a group with up to ten points, each tail is a single point, and the band is drawn
#' as a bar. Pairs without sampling variance, whose residual is zero by construction, are
#' shown at exactly zero. Positions at which the simulated values do not vary either once
#' the mean is removed have no band. If no position is left, for example because there is
#' only one residual correlation per group, the function stops.
#'
#' The band carries Monte Carlo error. In models with 9 and 30 indicators and with the
#' default number of draws, the standard deviation of the outermost limits over repeated runs
#' was 0.9 to 1.4% of their size, and that of a p-value near 0.05 was 0.005 to 0.011. A
#' borderline p-value can therefore lie on either side of `1 - level`, depending on the
#' random numbers. Set `seed` for a reproducible result, and increase `n_draws` for a more
#' precise one.
#'
#' Remove the caption with `+ ggplot2::labs(caption = NULL)`. The numbers behind the band,
#' with the p-value, are available as a table from [resid_reference()] with
#' `plot = "qq"`, for the same arguments and the same `seed`.
#'
#' @section How to read the band:
#' The band is a test of the shape of the distribution of the z-statistics in its tails:
#' are the extreme z-statistics as far from the mean as in samples from a correct model?
#' It is a test of exact fit.
#'
#' * **A point outside the band** is, with `reference = "robust"`, a reliable sign that
#'   the model is not exactly correct. Points beyond the outer limits mean extreme
#'   residuals that are too large, points beyond the inner limits residuals that are too
#'   small. It does not say that the misfit matters, because any small
#'   misspecification is detected if the sample is large enough (Saris et al., 2009, p.
#'   565), and it does not name the misspecified parameter, because an error in one part
#'   of a model distorts the estimates in other parts (Kline, 2023, p. 173).
#' * **All points inside** is weak evidence of fit, because the power can be low (see
#'   *Evidence and limits*).
#' * **The middle of the plot has no band.** The position of the points there, and of the
#'   whole curve above or below the diagonal, is not tested.
#' * **The band need not follow the diagonal.** For `estimator = "ML"` with its default
#'   standard errors, lavaan's z-statistics assume normal data. If the data have heavier
#'   tails, the z-statistics vary too much even for a correct model, and the robust band
#'   is steeper than the diagonal. Points on the band but off the diagonal are then no
#'   sign of misfit. In the simulations with heavy-tailed data, the standard deviation of
#'   these z-statistics was about 1.6 instead of 1 for correct models.
#'
#' [hopper_plot()] with a reference band tests the sizes of the largest residual
#' correlations. It detected a single omitted residual covariance more often than this
#' plot and is the better choice for local misfit of that kind.
#'
#' @section Evidence and limits:
#' The test was chosen from 13 candidates in a simulation study, documented in
#' `dev/simulations/resid-qq-envelope` of the source repository
#' (<https://github.com/reckak/lavDiag>). It covered single-group models with three
#' factors, complete data, a nominal level of 5% and `n_draws = 5000`. Percentage of
#' correct models rejected with `reference = "robust"` in samples of 200, 500 and 1000
#' cases:
#'
#' | Indicators | Data | Estimator | Rejected |
#' |---|---|---|---|
#' | 9 | normal | ML | 3.8, 5.0, 4.8 |
#' | 9 | normal | MLR | 3.8, 5.5, 4.7 |
#' | 9 | heavy-tailed | ML | 1.0, 1.3, 3.9 |
#' | 9 | heavy-tailed | MLR | 1.5, 1.7, 4.3 |
#' | 9 | ordinal | WLSMV | 6.0, 3.4, 5.8 |
#' | 30 | normal | ML | 1.0, 3.3, 2.7 |
#' | 30 | normal | MLR | 3.0, 5.0, 2.7 |
#' | 30 | heavy-tailed | ML | 0.0, 0.0, 0.3 |
#' | 30 | heavy-tailed | MLR | 1.0, 1.3, 2.0 |
#' | 30 | ordinal | WLSMV | 4.8, 3.0, 2.2 |
#'
#' Each percentage comes from 1000 (9 continuous indicators), 500 (9 ordinal), 400 (30
#' ordinal) or 300 samples (30 continuous); the Monte Carlo standard error of a rate of
#' 5% is 0.7, 1.0, 1.1 and 1.3 percentage points.
#'
#' * **Conservative for heavy-tailed data:** the band is then too wide, most of all with
#'   30 indicators.
#' * **Power is low:** one omitted residual covariance of 0.10 between standardized
#'   indicators was detected in samples of 500 with these probabilities (in parentheses:
#'   the test of [hopper_plot()] for the same samples). 9 indicators: 0.18 with ML and
#'   0.22 with MLR for normal data (0.34 for both), 0.16 for ordinal data (0.22). 30
#'   indicators: 0.07 with ML and 0.11 with MLR for normal data (0.14 for both), 0.07 for
#'   ordinal data (0.10). With heavy-tailed data, neither test detected it in more than 8%
#'   of the samples.
#'
#' Other sample sizes, multi-group models, other factor structures and other kinds of
#' misfit were not studied.
#'
#' @section Normal-theory reference:
#' `reference = "normal"` assumes that the indicators are multivariate normal. **Use it
#' only if normality is plausible**, or for a model fitted to a covariance matrix, for
#' which no other reference exists. In this plot it is available only for continuous
#' indicators and `estimator = "ML"`, for complete data (or after listwise deletion,
#' lavaan's default), and only if the standard errors of the fit are lavaan's default ones
#' for such data: not robust, and based on the expected information matrix.
#'
#' * With normal data it rejected 4.3, 5.3 and 4.5% of the correct models with 9
#'   indicators and 4.7, 8.7 and 4.3% with 30 (samples of 200, 500 and 1000 cases). The
#'   8.7% are 2.9 Monte Carlo standard errors above the nominal level.
#' * With heavy-tailed data it rejected 68 to 100% of the correct models.
#'
#' For other ML fits it is an error, because their z-statistics and this reference do not
#' match, and the test can reject far too many correct models although the data are normal.
#' Use `reference = "robust"` for them:
#'
#' * **Robust standard errors** (`estimator = "MLR"`, `"MLM"` or `"MLMV"`, or a robust `se`):
#'   the z-statistics do not assume normal data, but the reference does. With
#'   `estimator = "MLR"` and 30 indicators, 49% of the correct models were rejected in
#'   samples of 200 cases.
#' * **Missing values** (`missing = "ml"`): in samples of 300 cases with 30 indicators, 19%
#'   of the correct models were rejected when values were missing completely at random, and
#'   18% when they were missing depending on an observed variable. With 9 indicators it was
#'   4.1 and 3.2%. These fits used the observed information matrix, lavaan's default for
#'   them; fits with `information = "expected"` were not studied and are an error as well.
#' * **Observed information matrix** (`information = "observed"`, or `missing = "ml"`, with
#'   which it is lavaan's default even if no value is missing): the reference uses the
#'   expected information. In samples of 300 cases with 30 indicators, 27.3% of the
#'   correct models were rejected with `information = "observed"` and 24.7% with
#'   `missing = "ml"`; with 9 indicators it was 5.8 and 5.4%.
#'
#' [hopper_plot()] and [resid_reference()] with `plot = "hopper"` (its default) do not use
#' z-statistics and accept `"normal"` for all of these fits.
#'
#' @section Information matrix and missing values:
#' `information` selects the information matrix that `reference = "robust"` uses for ML
#' fits; see *Information matrix* in [resid_reference()]. It changes the band, never the
#' points. The table above holds for the default, `"expected"`. With `"observed"`, the test
#' rejected 1.0 to 6.7% of the correct models fitted with `estimator = "MLR"`.
#'
#' For a model fitted with `missing = "ml"` to data with missing values, the expected
#' information assumes that the values are missing completely at random (Savalei &
#' Rosseel, 2022, p. 168), and the function warns. If that does not hold, a correct model
#' can leave the band more often than the nominal level. Compare the plot with
#' `reference = "robust", information = "observed"`.
#'
#' A second simulation study covered missing values, with normal data, 300 cases,
#' `estimator = "MLR"` and `reference = "robust"`. In samples with missing values, 13% of
#' the values were missing completely at random, or 18% were missing depending on an
#' observed variable. The misspecified model omitted a residual covariance of 0.20 and a
#' cross-loading of 0.30. Percentage of models rejected with each type of information, at a
#' nominal level of 5%:
#'
#' | Indicators | Missing values | Correct, `"expected"` | Correct, `"observed"` | Misspecified, `"expected"` | Misspecified, `"observed"` |
#' |---|---|---|---|---|---|
#' | 9 | none | 4.6 | 4.8 | 96 | 92 |
#' | 9 | completely at random | 5.1 | 4.0 | 84 | 77 |
#' | 9 | depending on a variable | 4.4 | 4.0 | 67 | 56 |
#' | 30 | none | 3.5 | 3.5 | 98 | 96 |
#' | 30 | completely at random | 2.8 | 1.8 | 92 | 86 |
#' | 30 | depending on a variable | 3.8 | 1.8 | 87 | 68 |
#'
#' Each percentage comes from 2000 samples (9 indicators), 400 (30 indicators, correct
#' model) or 200 (30, misspecified). The default did not reject too many correct models
#' here, not even when the values were not missing completely at random. This is one
#' mechanism with one amount of missing values; it does not show how far the rate can rise
#' with others.
#'
#' The correct models were also fitted with `estimator = "ML"` and `missing = "ml"`, to 1000
#' samples (9 indicators) or 300 (30) of the same kind. With `"expected"`, the test rejected
#' 4.8% (values missing completely at random) and 3.4% (depending on a variable) with 9
#' indicators, and 1.0 and 2.0% with 30; with `"observed"` 4.2, 3.9, 1.3 and 2.3%. Missing
#' values in non-normal data were not studied for this plot.
#'
#' @section Supported models:
#' Without a reference, every model for which [resid_cor()] works. With a reference, the
#' models listed under *Supported models* in [resid_reference()], except that
#' `reference = "normal"` is available for fewer fits (see *Normal-theory reference*). A
#' model fitted to a covariance matrix with `information = "observed"` therefore has no
#' reference in this plot. Everything else is an error, not a silent approximation.
#'
#' @inheritSection hopper_plot Interactive version
#'
#' @param fit A fitted `lavaan` object. For a reference band, see *Supported models*.
#' @param n Number of pairs to label, those with the largest absolute z (per group).
#'   Default 5.
#' @param title Optional plot title.
#' @param reference Reference band: `"none"` (default) for the points and the diagonal
#'   only, `"robust"` for a band that does not assume normal data, or `"normal"` for a
#'   band that is valid for normal continuous data only. `"normal"` is an error for fits
#'   with missing values, robust standard errors or the observed information matrix (see
#'   *Normal-theory reference*).
#' @param level Single number between 0 and 1 (default 0.95); the simultaneous coverage
#'   of the band. Not used with `reference = "none"`.
#' @param n_draws Single whole number (default 10000); the number of simulated vectors of
#'   residual correlations. At least `1 / (1 - level) - 1`, i.e. 19 for `level = 0.95`;
#'   use thousands. Not used with `reference = "none"`.
#' @param seed `NULL` (default) or a single whole number. `NULL` uses the current state
#'   of R's random number generator; with a number, the band is reproducible and the
#'   random number generator of the session is left as it was. Not used with
#'   `reference = "none"`.
#' @param information `"expected"` (default) or `"observed"`; the type of information
#'   matrix that `reference = "robust"` uses for ML fits. With missing values,
#'   `"expected"` assumes that they are missing completely at random, and the function
#'   warns. No effect for the least-squares estimators (e.g. WLSMV); `"observed"` is an
#'   error with `reference = "normal"`. Not used with `reference = "none"`.
#' @inheritParams hopper_plot
#'
#' @return A `ggplot2` object. With a reference, its data are the plotted points with the
#'   median and the limits of the band. The *p* in the caption is italic unless you change the
#'   theme element `plot.caption` or add a complete theme such as [ggplot2::theme_bw()].
#'
#'   With `interactive = TRUE`, an HTML widget of class `girafe`. Every point has a tooltip,
#'   also those without a label in the plot. It shows the residual correlation, its standard
#'   error, z-statistic and p-values from [resid_cor()] (corrected by Holm's method) and the
#'   theoretical quantile. With a reference it also shows the median and, for the points that
#'   are compared, the limits of the band.
#'
#' @references
#' Kline, R. B. (2023). *Principles and practice of structural equation modeling*
#' (5th ed.). Guilford Press.
#'
#' Myllymäki, M., & Mrkvička, T. (2024). GET: Global envelopes in R. *Journal of
#' Statistical Software, 111*(3), 1-40. \doi{10.18637/jss.v111.i03}
#'
#' Myllymäki, M., Mrkvička, T., Grabarnik, P., Seijo, H., & Hahn, U. (2017).
#' Global envelope tests for spatial processes. *Journal of the Royal
#' Statistical Society: Series B (Statistical Methodology), 79*(2), 381-404.
#' \doi{10.1111/rssb.12172}
#'
#' Saris, W. E., Satorra, A., & van der Veld, W. M. (2009). Testing structural
#' equation models or detection of misspecifications? *Structural Equation
#' Modeling, 16*(4), 561-582. \doi{10.1080/10705510903203433}
#'
#' Savalei, V., & Rosseel, Y. (2022). Computational options for standard errors
#' and test statistics with incomplete normal and nonnormal data in SEM.
#' *Structural Equation Modeling, 29*(2), 163-181.
#' \doi{10.1080/10705511.2021.1877548}
#'
#' @seealso [resid_reference()] with `plot = "qq"` for the numbers of the band as a
#'   table, [hopper_plot()] for the largest residual correlations, [resid_cor()],
#'   [resid_corrplot()]
#'
#' @examples
#' # Single-group example
#' HS.model <- '
#'   visual  =~ x1 + x2 + x3
#'   textual =~ x4 + x5 + x6
#'   speed   =~ x7 + x8 + x9
#' '
#' fit <- lavaan::cfa(HS.model, data = lavaan::HolzingerSwineford1939)
#' resid_qq(fit, n = 5)
#'
#' # Where the lowest and highest points of a correct model would lie.
#' # n_draws = 2000 keeps the example fast; the default is 10000
#' resid_qq(fit, reference = "robust", n_draws = 2000, seed = 1)
#'
#' \donttest{
#' # Multi-group example (groups by "school"): one joint test for both panels
#' fit_mg <- lavaan::cfa(HS.model,
#'                       data  = lavaan::HolzingerSwineford1939,
#'                       group = "school")
#' resid_qq(fit_mg, n = 7, title = "Residual z Q-Q by group",
#'          reference = "robust", n_draws = 2000, seed = 1)
#' }
#'
#' @examplesIf requireNamespace("ggiraph", quietly = TRUE)
#' \donttest{
#' # Interactive version: names, labels and statistics in a tooltip
#' items <- c(x1 = "Visual perception", x2 = "Cubes", x3 = "Lozenges",
#'            x4 = "Paragraph comprehension", x5 = "Sentence completion",
#'            x6 = "Word meaning", x7 = "Speeded addition",
#'            x8 = "Speeded counting of dots",
#'            x9 = "Speeded discrimination straight and curved capitals")
#' resid_qq(fit, interactive = TRUE, labels = items)
#' }
#'
#' @export
resid_qq <- function(fit, n = 5, title = NULL,
                     reference   = c("none", "robust", "normal"),
                     level       = 0.95,
                     n_draws     = 10000,
                     seed        = NULL,
                     information = c("expected", "observed"),
                     interactive = FALSE,
                     labels      = NULL) {
  .assert_lavaan_fit(fit)
  reference   <- match.arg(reference)
  information <- match.arg(information)
  labels      <- .plot_check_interactive(fit, interactive, labels)
  multi_group <- !.is_single_group(fit)

  if (reference != "none") {
    # One table of lavaan's residuals for the band and for the tooltips
    table <- .resid_ref_table(fit)
    ref <- .resid_qq_reference(
      fit,
      reference   = reference,
      level       = level,
      n_draws     = n_draws,
      seed        = seed,
      information = information,
      table       = table
    )
    if (interactive) {
      ref$tooltip <- .resid_tooltip(ref, table(), "holm", labels, multi_group, z = ref$z,
                                    quantile  = ref$expected,
                                    reference = .resid_qq_tooltip_reference(ref, level))
    }
    # panels in the order of the model
    if (multi_group) ref$group <- factor(ref$group, levels = .resid_ref_groups(fit))
    p <- .resid_qq_plot_band(ref, n, multi_group) |>
      .plot_add_caption(.resid_qq_caption(reference, level, ref$p_value[1], multi_group),
                        if (interactive) .tooltip_glossary(ref$tooltip, "holm"))
    if (!is.null(title)) p <- p + ggplot2::labs(title = title)
    return(if (interactive) .plot_widget(p, length(unique(ref$group))) else p)
  }

  r <- resid_cor(fit)
  caption <- .resid_conditional_caption(fit)

  # ensure z exists; if not, try to compute from cor/se
  if (!("z" %in% names(r)) || all(is.na(r$z))) {
    if ("se" %in% names(r) && any(!is.na(r$se))) {
      r <- dplyr::mutate(r, z = .data$cor / .data$se)
    } else {
      stop("`resid_qq()` needs residual z-statistics or SE to compute them, ",
           "but neither `z` nor `se` are available from `resid_cor()`.", call. = FALSE)
    }
  }

  add_tooltips <- function(x) {
    if (!interactive) return(x)
    # "holm" is the default of resid_cor()
    x$tooltip <- .resid_tooltip(x, r, "holm", labels, multi_group, quantile = x$expected)
    x
  }

  if (!multi_group) {
    r2 <- r |>
      dplyr::arrange(.data$z) |>
      dplyr::mutate(
        p = stats::ppoints(dplyr::n()),
        expected = stats::qnorm(.data$p)
      ) |>
      add_tooltips()

    lbl <- r2 |>
      dplyr::slice_max(abs(.data$z), n = n, with_ties = FALSE)

    p <- ggplot2::ggplot(r2, ggplot2::aes(x = .data$expected, y = .data$z)) +
      ggplot2::geom_abline(intercept = 0, slope = 1) +
      .plot_points(r2) +
      ggplot2::labs(x = "Theoretical", y = "Observed")

    if (requireNamespace("ggrepel", quietly = TRUE)) {
      p <- p + ggrepel::geom_text_repel(data = lbl, ggplot2::aes(label = .data$pair))
    } else {
      p <- p + ggplot2::geom_text(data = lbl, ggplot2::aes(label = .data$pair), vjust = -0.3)
    }

    if (!is.null(title)) p <- p + ggplot2::labs(title = title)
    p <- .plot_add_caption(p, caption, if (interactive) .tooltip_glossary(r2$tooltip, "holm"))
    return(if (interactive) .plot_widget(p, 1L) else p)
  }

  # multi-group, panels in the order of the model
  r2 <- r |>
    dplyr::mutate(group = factor(.data$group, levels = .resid_ref_groups(fit))) |>
    dplyr::group_by(.data$group) |>
    dplyr::arrange(.data$z, .by_group = TRUE) |>
    dplyr::mutate(
      p = stats::ppoints(dplyr::n()),
      expected = stats::qnorm(.data$p)
    ) |>
    dplyr::ungroup() |>
    add_tooltips()

  lbl <- r2 |>
    dplyr::group_by(.data$group) |>
    dplyr::slice_max(abs(.data$z), n = n, with_ties = FALSE) |>
    dplyr::ungroup()

  p <- ggplot2::ggplot(r2, ggplot2::aes(x = .data$expected, y = .data$z)) +
    ggplot2::geom_abline(intercept = 0, slope = 1) +
    .plot_points(r2) +
    ggplot2::labs(x = "Theoretical", y = "Observed") +
    ggplot2::facet_wrap(~group)

  if (requireNamespace("ggrepel", quietly = TRUE)) {
    p <- p + ggrepel::geom_text_repel(data = lbl, ggplot2::aes(label = .data$pair))
  } else {
    p <- p + ggplot2::geom_text(data = lbl, ggplot2::aes(label = .data$pair), vjust = -0.3)
  }

  if (!is.null(title)) p <- p + ggplot2::labs(title = title)
  p <- .plot_add_caption(p, caption, if (interactive) .tooltip_glossary(r2$tooltip, "holm"))
  if (interactive) .plot_widget(p, nlevels(r2$group)) else p
}
