#' Hopper plot of the largest residual correlations
#'
#' Draws a "hopper" plot of the `n_max` largest absolute residual correlations
#' (Bentler type) computed by [resid_cor()], ordered from the largest, with one
#' panel per group for multi-group models. The plot was proposed by Fife et al.
#' (n.d., p. 8). With `reference = "robust"` it also shows how large these
#' residuals would be if the model were correct.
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
#' A caption describes the band; remove it with
#' `+ ggplot2::labs(caption = NULL)`. In a panel with a single residual, the band
#' is drawn as a bar and the median as a dashed segment. The band carries Monte
#' Carlo error: set `seed` for a reproducible plot.
#'
#' @inheritSection resid_reference How to read the reference
#'
#' @param fit A fitted `lavaan` object. For a reference band, see *Supported
#'   models* in [resid_reference()].
#' @param title Optional plot title.
#' @param n_max Number of variable pairs to show (per group when multi-group).
#'   The simultaneous band covers these pairs and changes with `n_max`.
#' @param sep Separator used by the internal axis labels of multi-group plots. You
#'   usually don't need to change this.
#' @param reference Reference band: `"none"` (default) for the residuals only,
#'   `"robust"` for a band that does not assume normal data, or `"normal"` for a
#'   band that is valid for normal continuous data only and, with missing values,
#'   only if they are missing completely at random.
#' @param band `"simultaneous"` (default) or `"pointwise"`; the limit shown as the
#'   band. Not used with `reference = "none"`.
#' @param level Single number between 0 and 1 (default 0.95); the coverage of the
#'   band. Not used with `reference = "none"`.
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
#'
#' @return A `ggplot2` object.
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
#'   p-value, [resid_cor()], [resid_corrplot()], [modification_plot()] for the largest
#'   modification indices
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
#' @export
hopper_plot <- function(fit, title = NULL, n_max = 15, sep = "___",
                        reference   = c("none", "robust", "normal"),
                        band        = c("simultaneous", "pointwise"),
                        level       = 0.95,
                        n_draws     = 10000,
                        cutoff      = NULL,
                        seed        = NULL,
                        information = c("expected", "observed")) {
  # stop early if not a lavaan fit (internal helper)
  .assert_lavaan_fit(fit)
  reference   <- match.arg(reference)
  band        <- match.arg(band)
  information <- match.arg(information)
  if (!is.null(cutoff) && !(is.numeric(cutoff) && length(cutoff) == 1L &&
                            is.finite(cutoff) && cutoff >= 0)) {
    rlang::abort("`cutoff` must be NULL or a single finite number of at least 0.")
  }
  # Adding NULL to a ggplot leaves it unchanged
  guide <- if (!is.null(cutoff)) {
    ggplot2::geom_hline(yintercept = cutoff, linetype = "dotted")
  }

  if (reference != "none") {
    ref <- .hopper_reference(
      fit,
      n_max       = n_max,
      reference   = reference,
      level       = level,
      n_draws     = n_draws,
      seed        = seed,
      information = information
    )
    multi_group <- !.is_single_group(fit)
    p <- .hopper_plot_band(ref, band, multi_group, sep, guide) +
      ggplot2::labs(caption = .hopper_plot_caption(reference, band, level, multi_group))
    if (!is.null(title)) p <- p + ggplot2::labs(title = title)
    return(p)
  }

  residuals <- resid_cor(fit)

  if (.is_single_group(fit)) {
    df <- residuals |>
      dplyr::slice_max(.data$abs_cor, n = n_max, with_ties = FALSE) |>
      dplyr::mutate(
        pair = stats::reorder(.data$pair, - .data$abs_cor),
        sign = ifelse(.data$cor < 0, "Negative", "Positive")
      )

    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$pair, y = .data$abs_cor)) +
      guide +
      ggplot2::geom_line(ggplot2::aes(group = 1)) +
      ggplot2::geom_point(ggplot2::aes(color = .data$sign), size = 5) +
      ggplot2::labs(
        y = "Absolute residual correlation",
        x = "Variable pair",
        color = "Sign"
      ) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1))

    if (!is.null(title)) p <- p + ggplot2::labs(title = title)
    return(p)
  }

  # multi-group
  df <- residuals |>
    dplyr::group_by(.data$group) |>
    dplyr::slice_max(.data$abs_cor, n = n_max, with_ties = FALSE) |>
    dplyr::arrange(.data$group, .data$abs_cor) |>
    dplyr::mutate(
      pair = .reorder_within(.data$pair, - .data$abs_cor, .data$group, sep = sep),
      sign = ifelse(.data$cor < 0, "Negative", "Positive")
    )

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$pair, y = .data$abs_cor)) +
    guide +
    ggplot2::geom_line(ggplot2::aes(group = 1)) +
    ggplot2::geom_point(ggplot2::aes(color = .data$sign), size = 5) +
    ggplot2::labs(
      y = "Absolute residual correlation",
      x = "Variable pair",
      color = "Sign"
    ) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1)) +
    ggplot2::facet_wrap(~group, scales = "free_x") +
    ggplot2::scale_x_discrete(labels = function(x) sub(paste0(sep, ".*$"), "", x))

  if (!is.null(title)) p <- p + ggplot2::labs(title = title)
  return(p)
}
