# Envelope for the ordered residual z-statistics of resid_qq() ------------------
#
# resid_qq() plots the ordered z-statistics of the Bentler residual correlations
# against quantiles of N(0, 1). The z-statistics of one model are correlated, and
# they do not always have unit variance, so the diagonal alone does not show how
# far the points may lie from it. .resid_qq_reference() draws residual vectors
# from their asymptotic distribution under a correct model (see
# resid_reference_helpers.R), turns them into the same statistic as the displayed
# one and orders them within each group. The mean of its group is subtracted from
# every curve, observed or simulated, and the tails of the observed curve are
# compared with those of the simulated ones:
#
#   .resid_qq_reference()
#     +-- .resid_ref_check_args()    level, n_draws and seed
#     +-- .resid_qq_prepare()        everything that depends only on the fit
#     |     +-- .resid_qq_no_normal()   fits without a normal-theory reference
#     |     +-- .resid_ref_observed()   residuals and their covariance matrix B B'
#     |     +-- .resid_qq_observed_z()  the displayed statistic
#     +-- .resid_ref_unavailable()   only if that failed: the error, with a call that
#     |                              works or the reasons why there is none
#     +-- .resid_qq_envelope()       draws and envelope; does not use the fit
#           +-- .resid_qq_curves()      ordered z-statistics of B u, u ~ N(0, I)
#           +-- .resid_qq_centre()      curves minus their mean
#           +-- .resid_qq_tails()       the points that are compared
#           +-- .global_envelope()      two-sided limits and p-value
#
# .resid_qq_plot_band() and .resid_qq_caption() draw and describe the result;
# resid_reference(plot = "qq") returns it as a table.

# Constants --------------------------------------------------------------------

# lavaan divides a residual by its standard error only if its absolute value is at
# least this large. Below it, the standard error is replaced by 1, so that the
# z-statistic is the residual itself. Read from lavaan:::lav_residuals() of lavaan
# 0.7.4, which lavaan::lavResiduals() calls (`near_zero_idx <- which(abs(a_1) <
# 1e-04)`); the rule applies to the residual of the requested type, here the
# Bentler residual correlation, not to the residual covariance.
.resid_qq_near_zero <- 1e-4

# Share of the points of a group that each of the two tails of the envelope covers
.resid_qq_tail_share <- 0.10

# A position of the centred curves has nothing to compare if the root mean square of
# its simulated values is below this value, see .resid_qq_envelope(). The values are
# z-statistics: in the tails their usual size is 1 or more, and rounding and the rule
# for small residuals (.resid_qq_near_zero) leave up to about 1e-5.
.resid_qq_no_variation <- 1e-3

# Displayed statistic ------------------------------------------------------------

#' z-statistics of the residual correlations as displayed by resid_qq()
#'
#' The z-statistics of lavaan or, if there are none, `cor / se`.
#' @param resid Tibble from [resid_cor()].
#' @return List with `z` (one value per row of `resid`) and `near_zero`: residuals
#'   with a smaller absolute value are not divided by their standard error
#'   (`.resid_qq_near_zero`; 0 if `z` was computed here, without that rule).
#' @keywords internal
#' @noRd
.resid_qq_observed_z <- function(resid) {
  if ("z" %in% names(resid) && !all(is.na(resid$z))) {
    return(list(z = resid$z, near_zero = .resid_qq_near_zero))
  }
  if ("se" %in% names(resid) && any(!is.na(resid$se))) {
    return(list(z = resid$cor / resid$se, near_zero = 0))
  }
  rlang::abort(paste0(
    "`resid_qq()` needs residual z-statistics or SE to compute them, ",
    "but neither `z` nor `se` are available from `resid_cor()`."
  ))
}

# Engine: part that depends on the fit --------------------------------------------

#' Why an ML fit has no normal-theory reference in the Q-Q plot
#'
#' `reference = "normal"` describes z-statistics whose standard errors assume normal
#' data and use the expected information matrix, in complete data. It is available only
#' for fits of this kind. It is not for
#' 1. standard errors that come from the data (`.resid_ref_data_default()`: MLR, MLM,
#'    MLMV, robust `se`). The z-statistics then do not assume normal data, but the
#'    reference does. Neither divisor makes the two comparable: with lavaan's standard
#'    errors and heavy tails the simulated values are too small, and with those of the
#'    reference the test rejects far too many correct models with 30 indicators, also for
#'    normal data (`dev/simulations/resid-qq-envelope/`, variant `B_normal`);
#' 2. missing values and full-information ML: far too many correct models are rejected with
#'    30 indicators (same directory, `results_missing_ml/summary.csv`);
#' 3. standard errors that use the observed information without missing values. The same
#'    holds for them (same file). lavaan uses it with `information = "observed"`, and by
#'    default with `missing = "ml"` or `"ml.x"`, whether or not values are missing.
#'
#' The first element of the option `information` decides which matrix lavaan uses for
#' standard errors, the second one is for the test statistic (`lavaan::lavOptions()`). This
#' holds for the standard errors of the residuals as well (lavaan 0.7.4:
#' `lavaan:::lav_residuals_acov()` and the functions it calls). The option
#' `observed.information` has no effect on them, because `lav_residuals_acov()` replaces it.
#'
#' The hopper plot has no such rule, because it compares residual correlations and not
#' z-statistics.
#' @param fit A `lavaan` object fitted with the estimator ML or a robust variant of it.
#' @return Single string that completes "not available for the Q-Q plot of a model", or
#'   `NULL` if the reference is available.
#' @keywords internal
#' @noRd
.resid_qq_no_normal <- function(fit) {
  opt      <- lavaan::lavInspect(fit, "options")
  observed <- opt$information[1] == "observed"
  ml       <- opt$missing %in% c("ml", "ml.x")
  if (.resid_ref_data_default(opt)) {
    paste0(
      "with robust standard errors (se = \"", opt$se[1], "\"): its z-statistics do not ",
      "assume normal data, but this reference does."
    )
  } else if (.resid_ref_incomplete(fit)) {
    paste0(
      "fitted to data with missing values (missing = \"", opt$missing, "\"): ",
      if (observed) {
        paste0("the standard errors of its z-statistics use the observed information ",
               "matrix, but this reference uses the expected one.")
      } else {
        "how often this reference rejects correct models of this kind has not been studied."
      }
    )
  } else if (observed) {
    paste0(
      "whose standard errors use the observed information matrix (information = ",
      "\"observed\"",
      if (ml) paste0(", the default of lavaan with missing = \"", opt$missing, "\""),
      "): this reference uses the expected one."
    )
  }
}

#' Observed curve and what is needed to simulate curves of the same kind
#'
#' Pairs whose z-statistic is not finite are not displayed. They are left out here,
#' from the observed and from the simulated curves, so that `expected` belongs to
#' the number of points in the plot.
#'
#' A pair without sampling variance (see `.resid_cor_acov()`) is displayed at zero:
#' its residual correlation is zero up to the precision of the optimizer (about
#' 1e-9) and lavaan reports that value as z. It is set to exactly zero, because the
#' simulated values are exactly zero and 1e-9 would count as larger than all of
#' them.
#'
#' The simulated residuals are divided by the standard error that the displayed
#' z-statistic would have under the assumptions of the reference:
#' * `"robust"`: the standard errors that lavaan used for the displayed
#'   z-statistics, whatever `information` is.
#'   - If they come from the data (MLR, MLM, WLSMV, ..., see
#'     `.resid_ref_data_default()`) and from the same type of information as the
#'     reference, they are those of the reference, and every simulated z-statistic
#'     has variance 1. This holds for the least-squares estimators, for MLM with
#'     the expected information and for MLR (also with `missing = "ml"`) with the
#'     observed one.
#'   - For MLR with the expected information they are not: lavaan takes the observed
#'     information, with which the standard errors come out too large in finite
#'     samples (see `.resid_cor_acov()`). The simulated z-statistics then mostly have
#'     a variance below 1, like the displayed ones under a correct model.
#'   - For ML with `se = "standard"` they assume normal data, whatever the data are.
#'     With heavier tails than normal the variance exceeds 1 and the envelope is
#'     steeper than the diagonal. This is how these z-statistics behave under a
#'     correct model.
#' * `"normal"`: the standard errors of the reference, so that the variance is 1.
#'   lavaan's also assume normal data, but it evaluates them at the sample moments
#'   instead of the fitted model; both estimate the same quantity under a correct
#'   model.
#'
#' `"normal"` is an error for the ML fits of `.resid_qq_no_normal()`. If a check of
#' `.resid_reference_supported()` that concerns every reference rejects such a fit as well,
#' the user gets that reason instead. The errors give the reason only; the engine adds what
#' to do instead (`.resid_ref_unavailable()`).
#'
#' @param fit A fitted `lavaan` object.
#' @param reference,information See `.resid_qq_reference()`.
#' @param resid,compare See `.resid_ref_observed()`.
#' @return List with
#'   * `points`: tibble with the displayed points, groups in the order of the fit
#'     and z increasing within a group; columns `group`, `pair`, `z` and
#'     `expected`;
#'   * `B`: matrix (displayed pairs x rank), the rows of the factor of
#'     `.resid_cor_acov()` that belong to displayed pairs;
#'   * `se`: divisors for the rows of `B`, see above; 1 for pairs without sampling
#'     variance, whose simulated residuals are zero;
#'   * `near_zero`: see `.resid_qq_observed_z()`;
#'   * `rows`: list with the rows of `B` of each group, in the order of `points`.
#' @keywords internal
#' @noRd
.resid_qq_prepare <- function(fit, reference, information = c("expected", "observed"),
                              resid = resid_cor(fit, type = "cor.bentler"), compare = TRUE) {
  .assert_lavaan_fit(fit)
  # for other estimators, .resid_ref_observed() says that "normal" does not exist
  if (reference == "normal" && lavaan::lavInspect(fit, "options")$estimator == "ML") {
    no_normal <- .resid_qq_no_normal(fit)
    if (!is.null(no_normal)) {
      # First the reasons that concern every reference. With raw data these are all the
      # checks for "data"; those for "model" include e.g. clustered data, for which the
      # reason below says more. "normal" always uses the expected information.
      .resid_reference_supported(fit, if (.resid_ref_has_data(fit)) "data" else "model", "expected")
      no_normal <- paste0(
        "`reference = \"normal\"` is not available for the Q-Q plot of a model ", no_normal
      )
      rlang::abort(no_normal, clause = no_normal)
    }
  }

  x     <- .resid_ref_observed(fit, reference, information, resid = resid, compare = compare)
  pairs <- x$acov$pairs
  i     <- .resid_ref_match(pairs$group, pairs$pair, x$resid$group, x$resid$pair)
  stat  <- .resid_qq_observed_z(x$resid)

  z  <- stat$z[i]
  se <- if (reference == "normal") {
    x$acov$se
  } else if ("se" %in% names(x$resid)) {
    x$resid$se[i]
  } else {
    rep(NA_real_, length(i))
  }
  fixed <- x$acov$se == 0
  z[fixed]  <- 0
  se[fixed] <- 1

  shown <- is.finite(z)
  if (!any(shown)) {
    rlang::abort("None of the residual z-statistics is finite; there is nothing to display.")
  }
  # only for "robust"; the standard errors of "normal" are positive here
  bad <- which(shown & !(is.finite(se) & se > 0))
  if (length(bad)) {
    rlang::abort(sprintf(
      paste0(
        "No envelope for the residual z-statistics is available: lavaan reports the ",
        "standard error %s for the residual correlation of %s%s, so that simulated ",
        "values cannot be put on the scale of the z-statistics."
      ),
      format(se[bad[1]], digits = 3), pairs$pair[bad[1]],
      if (length(unique(pairs$group)) > 1L) paste0(" in group ", pairs$group[bad[1]]) else ""
    ))
  }

  group <- pairs$group[shown]
  pair  <- pairs$pair[shown]
  z     <- z[shown]
  rows  <- lapply(unique(group), function(g) which(group == g))
  points <- lapply(rows, function(j) {
    j <- j[order(z[j])]
    tibble::tibble(
      group    = group[j],
      pair     = pair[j],
      z        = z[j],
      expected = stats::qnorm(stats::ppoints(length(j)))
    )
  }) |>
    dplyr::bind_rows()

  list(
    points    = points,
    B         = x$acov$B[shown, , drop = FALSE],
    se        = se[shown],
    near_zero = stat$near_zero,
    rows      = rows
  )
}

# Engine: draws and envelope -------------------------------------------------------

#' Curves of ordered z-statistics of draws from N(0, B B')
#'
#' Draws residual vectors e = B u with u standard normal and computes the displayed
#' statistic: e / se, or e itself where its absolute value is below `near_zero`.
#' The values are put in increasing order within each group. Like
#' `.resid_reference_curves()`, the function generates `chunk` vectors at a time and
#' uses the current state of the random number generator; for the same state, both
#' functions draw the same residual vectors.
#' @param prep Result of `.resid_qq_prepare()`.
#' @param n_draws Number of curves.
#' @param chunk Number of curves generated at a time.
#' @return Matrix with `n_draws` rows; the columns correspond to the rows of
#'   `prep$points`.
#' @keywords internal
#' @noRd
.resid_qq_curves <- function(prep, n_draws, chunk = 250L) {
  curves <- matrix(0, n_draws, nrow(prep$B))
  tB     <- t(prep$B)
  for (start in seq(1, n_draws, by = chunk)) {
    i <- seq(start, min(n_draws, start + chunk - 1))
    e <- matrix(stats::rnorm(length(i) * nrow(tB)), length(i)) %*% tB
    z <- e / rep(prep$se, each = length(i))
    small    <- abs(e) < prep$near_zero
    z[small] <- e[small]
    curves[i, ] <- do.call(cbind, lapply(prep$rows, function(j) {
      A <- z[, j, drop = FALSE]
      # rows one after another, each in increasing order
      matrix(A[order(row(A), A)], nrow = length(i), byrow = TRUE)
    }))
  }
  curves
}

#' Curves minus their mean, separately for each group
#' @param curves Matrix with one curve per row, the points of a group in adjacent
#'   columns.
#' @param group Group of every column.
#' @return Matrix of the same size.
#' @keywords internal
#' @noRd
.resid_qq_centre <- function(curves, group) {
  for (g in unique(group)) {
    j <- which(group == g)
    curves[, j] <- curves[, j] - rowMeans(curves[, j, drop = FALSE])
  }
  curves
}

#' Lower and upper tail of the ordered points of each group
#'
#' Each tail has k = ceiling(share * m) of the m points of a group. With the share of
#' 0.10 the tails never overlap, except for a group with a single point.
#' @param group Group of every point; the points of a group are ordered.
#' @param share Share of the points in each tail.
#' @return Character vector: `"lower"`, `"upper"` or `NA` for the points between.
#' @keywords internal
#' @noRd
.resid_qq_tails <- function(group, share = .resid_qq_tail_share) {
  tail <- rep(NA_character_, length(group))
  for (g in unique(group)) {
    j <- which(group == g)
    m <- length(j)
    # round(): 0.1 * m must not exceed a whole number by a rounding error
    k <- ceiling(round(share * m, 8))
    tail[j[seq_len(k)]]          <- "lower"
    tail[j[seq(m - k + 1L, m)]]  <- "upper"
  }
  tail
}

#' Two-sided envelope for the tails of the ordered z-statistics
#'
#' The statistic. Every curve of ordered z-statistics, the observed one and each
#' simulated one, has its mean over all points of the group subtracted
#' (`.resid_qq_centre()`). Only the lowest and the highest 10 percent of the points of
#' each group (`.resid_qq_tails()`) are then compared, for all groups together, with a
#' two-sided global envelope test (`.global_envelope()`). The reasons and the
#' alternatives are in `dev/decisions.md`, entry 27; it is the statistic `ctail10` of
#' `dev/simulations/resid-qq-envelope/`.
#'
#' Display. The limits and the median of the centred curves are moved to the plotted
#' z-statistics by adding the observed mean of the group. The mean is part of the
#' points, not of what is tested.
#'
#' Positions with nothing to compare are left out of the test and have no limits: their
#' centred values are zero in every simulated curve up to rounding
#' (`.resid_qq_no_variation`), while the observed value is zero only up to the
#' precision of the optimizer, which is larger and would count as extreme. This
#' concerns
#' * a group with a single point, or with pairs without sampling variance only;
#' * points of the tails that pairs without sampling variance occupy, if the mean of
#'   the curves is always zero. Example: a model with one degree of freedom, in which
#'   the residual covariances of most pairs are free parameters.
#'
#' Without any position to compare, the function stops. With two or three points, each
#' tail is one point. The test then compares the distance between the two points (m =
#' 2), or the distances of the outer points from the mean (m = 3).
#'
#' Repeated calls with other values of `n_draws`, `level` or `seed` need
#' `.resid_qq_prepare()` only once.
#' @param prep Result of `.resid_qq_prepare()`.
#' @param level,n_draws,seed See `.resid_qq_reference()`; not checked here.
#' @return Tibble, see `.resid_qq_reference()`.
#' @keywords internal
#' @noRd
.resid_qq_envelope <- function(prep, level, n_draws, seed = NULL) {
  group <- prep$points$group
  z     <- prep$points$z
  draw  <- function() .resid_qq_curves(prep, n_draws)
  sim   <- if (is.null(seed)) draw() else withr::with_seed(seed, draw())
  sim   <- .resid_qq_centre(sim, group)
  obs   <- .resid_qq_centre(matrix(z, 1L), group)[1L, ]

  tail <- .resid_qq_tails(group)
  tail[sqrt(colMeans(sim^2)) < .resid_qq_no_variation] <- NA
  used <- which(!is.na(tail))
  if (!length(used)) {
    rlang::abort(paste0(
      "No envelope for the residual z-statistics is available: once their mean is ",
      "removed, nothing is left to compare, because there is only one z-statistic per ",
      "group or all of them vary together."
    ))
  }
  env <- .global_envelope(obs[used], sim[, used, drop = FALSE], level, "two.sided")

  # Back to the scale of the plot. The observed curve can itself be a limit; rounding
  # must not put its point outside then.
  mean_z <- stats::ave(z, group)
  lower  <- upper <- rep(NA_real_, length(z))
  lower[used] <- env$lower + mean_z[used]
  upper[used] <- env$upper + mean_z[used]
  above <- used[obs[used] >= env$lower]
  below <- used[obs[used] <= env$upper]
  lower[above] <- pmin(lower[above], z[above])
  upper[below] <- pmax(upper[below], z[below])

  dplyr::mutate(
    prep$points,
    median  = apply(sim, 2L, stats::median) + mean_z,
    tail    = tail,
    lower   = lower,
    upper   = upper,
    p_value = env$p_value
  )
}

# Engine -------------------------------------------------------------------------

#' Reference for the ordered residual z-statistics
#'
#' Compares the ordered z-statistics of all Bentler residual correlations with
#' their distribution under the hypothesis that the model is correct. The vector of
#' all residual correlations is drawn `n_draws` times from its asymptotic normal
#' distribution (`.resid_cor_acov()`), scaled like the displayed z-statistics
#' (`.resid_qq_prepare()`) and ordered within each group. The limits are those of a
#' two-sided global envelope test of the tails after the mean of each curve has been
#' removed (`.resid_qq_envelope()`): z-statistics that spread too much and too little
#' both count. For several groups, the draws, the limits and the p-value are joint
#' over all groups.
#'
#' A point lies outside the limits if and only if p <= 1 - `level` (see
#' `.global_envelope()`).
#'
#' @param fit A fitted `lavaan` object.
#' @param reference `"robust"`: covariance matrix of the sample moments estimated
#'   from the data; `"normal"`: normal theory at the fitted model (`gamma = "data"`
#'   and `"model"` in `.resid_cor_acov()`).
#' @param level Coverage of the envelope.
#' @param n_draws Number of draws.
#' @param seed `NULL` to use the current state of the random number generator, or
#'   a single whole number for `withr::with_seed()`.
#' @param information `"expected"` or `"observed"`; the information matrix in the
#'   covariance matrix of the residuals (`.resid_cor_acov()`). It does not change the
#'   displayed z-statistics. `"observed"` is an error with `reference = "normal"`.
#' @param fun Name of the exported function that the user called, for the call that an
#'   error recommends.
#' @param table Result of `.resid_ref_table()`. [resid_qq()] passes it to use the table for the
#'   tooltips without a second call of `lavaan::lavResiduals()`.
#' @return Tibble with one row per displayed point, groups in the order of the fit
#'   and z increasing within a group. All values are on the scale of the plotted
#'   z-statistics. Columns: `group` (`"1"` for a single group), `pair`, `z`, `expected`
#'   (quantile of N(0, 1), the x coordinate of the point), `median` (of the simulated
#'   values at this position), `tail` (`"lower"`, `"upper"`, or `NA` for points that are
#'   not compared), `lower` and `upper` (limits of the envelope; `NA` where `tail` is)
#'   and `p_value` (of the global envelope test, the same in all rows).
#' @keywords internal
#' @noRd
.resid_qq_reference <- function(fit,
                                reference   = c("robust", "normal"),
                                level       = 0.95,
                                n_draws     = 10000,
                                seed        = NULL,
                                information = c("expected", "observed"),
                                fun         = "resid_qq",
                                table       = .resid_ref_table(fit)) {
  reference   <- match.arg(reference)
  information <- match.arg(information)
  .resid_ref_check_args(level, n_draws, seed)

  prepare <- function(reference, information, compare = TRUE) {
    .resid_qq_prepare(fit, reference, information, resid = table(), compare = compare)
  }
  # The envelope can fail as well, if the points of a group vary together. Whether it does
  # depends on the model and not on the draws, so that a few of them show it.
  works <- function(reference, information, compare) {
    prep <- prepare(reference, information, compare)
    .resid_qq_envelope(prep, level = 0.5, n_draws = 100, seed = 1)
  }
  prep <- tryCatch(
    prepare(reference, information),
    error = function(cnd) {
      .resid_ref_unavailable(cnd, fit, fun, reference, information, works, plot = "qq")
    }
  )
  .resid_qq_envelope(prep, level, n_draws, seed)
}

# Plot ---------------------------------------------------------------------------

#' Q-Q plot with the reference band
#'
#' The points, the diagonal and the labels are those of the plot without a reference.
#' Added below them: a ribbon for each tail, separate for the two tails of a group, and
#' a dashed line for the median over all points. A tail with a single point (groups with
#' up to ten points) gets a bar, because no ribbon can be drawn from one position; a
#' group with a single point has no line.
#' @param ref Tibble from `.resid_qq_reference()`. With several groups, `group` is a factor whose
#'   levels give the order of the panels. With a column `tooltip` the points are interactive.
#' @param n Number of labels per group.
#' @param multi_group `TRUE` for one panel per group.
#' @return A `ggplot2` object without caption and title.
#' @keywords internal
#' @noRd
.resid_qq_plot_band <- function(ref, n, multi_group) {
  size  <- function(...) stats::ave(seq_len(nrow(ref)), ..., FUN = length)
  band  <- !is.na(ref$tail)
  one   <- band & size(ref$group, paste(ref$tail)) == 1L
  half  <- 0.1   # half the width of a bar
  tails <- dplyr::bind_rows(
    ref[band & !one, ],
    dplyr::mutate(ref[one, ], expected = .data$expected - half),
    dplyr::mutate(ref[one, ], expected = .data$expected + half)
  )
  labels <- ref |>
    dplyr::group_by(.data$group) |>
    dplyr::slice_max(abs(.data$z), n = n, with_ties = FALSE) |>
    dplyr::ungroup()

  p <- ggplot2::ggplot(ref, ggplot2::aes(x = .data$expected, y = .data$z)) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = .data$lower, ymax = .data$upper, group = .data$tail),
      data = tails, fill = "grey50", alpha = 0.3
    ) +
    ggplot2::geom_abline(intercept = 0, slope = 1) +
    ggplot2::geom_line(
      ggplot2::aes(y = .data$median),
      data = ref[size(ref$group) > 1L, ], linetype = "dashed", colour = "grey30"
    ) +
    .plot_points(ref) +
    ggplot2::labs(x = "Theoretical", y = "Observed")
  if (multi_group) p <- p + ggplot2::facet_wrap(~group)

  if (requireNamespace("ggrepel", quietly = TRUE)) {
    p + ggrepel::geom_text_repel(data = labels, ggplot2::aes(label = .data$pair))
  } else {
    p + ggplot2::geom_text(data = labels, ggplot2::aes(label = .data$pair), vjust = -0.3)
  }
}

#' Caption that explains the reference band of resid_qq()
#' @param reference `"robust"` or `"normal"`.
#' @param level Coverage of the band.
#' @param p_value p-value of the test.
#' @param multi_group `TRUE` for one panel per group.
#' @return Single string.
#' @keywords internal
#' @noRd
.resid_qq_caption <- function(reference, level, p_value, multi_group) {
  share <- format(100 * .resid_qq_tail_share)
  paste0(
    "Expected under a correct model (",
    switch(reference, robust = "robust", normal = "normal-theory"),
    " reference), after removing the mean:\n",
    "shaded = simultaneous ", format(100 * level), "% limits",
    if (multi_group) " (joint over all groups)",
    " for the lowest and highest ", share, "% of the points,\n",
    "dashed line = median. Test of these points: p = ",
    format(p_value, digits = 3, scientific = FALSE)
  )
}
