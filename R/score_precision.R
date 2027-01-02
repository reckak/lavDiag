#' Precision of factor scores and sum scores along the factor
#'
#' How precisely does a scale measure persons with a low, medium or high value of the factor, and how much
#' precision is lost if the items are simply added up? `score_precision()` computes this from the estimates of
#' the model: the standard error of factor scores and of sum scores at values of each factor, and the
#' precision of both scores as a whole. [score_precision_plot()] shows the result.
#'
#' @section Method:
#' Each factor is treated on its own, with the items that load on it; only `r2_all_items` (below) uses all items.
#' Let \eqn{\eta} be the factor with the variance \eqn{\phi}, \eqn{P_{jk}(\eta)} the probability of category \eqn{k} of
#' item \eqn{j}, \eqn{s_{jk}} the value of this category, and a prime a derivative with respect to \eqn{\eta}.
#'
#' * **Factor scores** use all that the answers say about the factor. Their information is
#'   \eqn{I(\eta) = \sum_j \sum_k P'_{jk}(\eta)^2 / P_{jk}(\eta)} for ordinal items (Samejima, 1969, eq. 6-8).
#'   Continuous items add \eqn{\lambda' \Theta^{-1} \lambda}, with their loadings \eqn{\lambda} and the covariance
#'   matrix of their residuals \eqn{\Theta}; the standard error is then that of Bartlett scores in
#'   [lavaan::lavPredict()].
#' * **Sum scores** are the sum of the items, without weights. With the expected sum \eqn{\tau(\eta)}
#'   and the variance \eqn{V(\eta)} of the sums of persons with the same \eqn{\eta}, the information is
#'   \eqn{\tau'(\eta)^2 / V(\eta)} (Lord, 1980, eq. 5-13; Nicewander, 2018, eq. 10). It is never higher
#'   than that of the answers (Lord, 1980, Theorem 5.3.2). The mean of the items has the same information as their sum.
#' * The **standard error** on the scale of the factor is \eqn{1 / \sqrt{I}} for both scores, and the conditional
#'   **reliability** is \eqn{\phi I / (\phi I + 1)} (Nicewander, 2018, eqs. 22 and 30, there for \eqn{\phi = 1}).
#'
#' Ordinal items count with the values of their categories (see `ov_ordinal_scores` in [model_info()]). Items with a
#' negative loading are reversed before they are added: a value becomes the lowest plus the highest value minus
#' this value. For ordinal items these are the values of the lowest and highest category, for continuous items the
#' lowest and highest value in the data. A message names the reversed items. If all loadings of a factor are
#' negative, nothing is reversed.
#'
#' The precision of the scores **as a whole** describes all persons of a group together, for a factor with a
#' normal distribution:
#'
#' * `r2_factor` is the squared correlation of the score with the factor. For factor scores of
#'   continuous items it is \eqn{\phi I / (\phi I + 1)}. With ordinal items, it is that of the mean of the posterior
#'   distribution (EAP score), computed with simulated persons. The seed is fixed: the result is
#'   always the same, and the random numbers of your session do not change.
#' * `r2_all_items` is the same for factor scores that use **all items of the model**. If factors are correlated, the
#'   items of the other factors tell something about this factor, too. With continuous items only, it is the diagonal of
#'   \eqn{\Phi \Lambda' \Sigma^{-1} \Lambda \Phi}, divided by the variances of the factors, with the covariance
#'   matrix of the factors \eqn{\Phi}, all loadings \eqn{\Lambda} and the model-implied covariance matrix of the items
#'   \eqn{\Sigma}. With ordinal items, it is that of the EAP score: one minus the mean variance of the posterior
#'   distribution as a share of \eqn{\phi}, computed with simulated persons and a fixed seed. If the other items say
#'   nothing about the factor, it equals `r2_factor`.
#' * `reliability` is the share of the variance of the sum score that is not error (Green & Yang, 2009,
#'   eq. 21; Wang et al., 2000, eq. 10). It is never lower than `r2_factor`; the two are equal if the
#'   expected sum is a straight line over the factor, as it is for continuous items.
#'
#' @section Own items or all items:
#' Which value describes the scores of [factor_scores()] depends on their `method`:
#'
#' * **Own items:** `"ml"` and `"Bartlett"`. If every item loads on one factor only, the scores of a factor depend on
#'   its own items only. The curves and `r2_factor` are for such scores. For ordinal items, `r2_factor` is the value of
#'   the EAP score from these items, because ML scores do not exist for persons with only lowest or only highest answers
#'   (`factor_scores()` gives them EBM scores by default).
#' * **All items:** `"regression"` and `"EBM"`. They also use the correlations of the factors, and `r2_all_items` is for
#'   such scores. With ordinal items, `"EBM"` gives the mode of the posterior distribution instead of its mean, so the
#'   value is an approximation for them.
#'
#' `r2_factor` says how well the scale itself measures, and it can be compared with the sum of the same items.
#' `r2_all_items` also contains what is known from the other scales.
#'
#' There are no curves for scores from all items. At a given value of the factor, such scores are pulled toward the
#' value that the other factors predict, so their precision there also depends on the values of the other factors.
#'
#' @section Reading the result:
#' * **Compare the scores by `se`, `information` or `reliability`, not by `sem`.** The error in points (`sem`) is
#'   small at the ends of the scale because nearly everybody gives the same answer there, not because the scale
#'   measures well. Only the scale of the factor is the same for both scores.
#' * `efficiency` is the share of the information that is left if the items are added up.
#' * `reliability` at a value of the factor follows the definition of Nicewander (2018). Its mean over the persons is
#'   not the reliability of the score; that is in the lines above the printed table.
#' * If all items of a factor are continuous, the precision is the same at every value of the factor, so all curves
#'   are flat.
#' * With missing data, the curves are for a person who answered all items. A person with fewer answers is
#'   measured less precisely.
#'
#' @section Limits:
#' * The results take the model as right and its parameters as known, for `r2_all_items` also the estimated
#'   correlations of the factors. The weights of factor scores are estimated, which
#'   costs some precision that the curves do not show. Sum scores have fixed weights. The comparison
#'   therefore favors factor scores, most of all in small samples. In a simulation with six continuous items
#'   per factor and low loadings, sum scores sorted persons better than factor scores with 30 and 60 persons, and
#'   equally well with 400 (Liu & Pek, 2026).
#' * What an item measures apart from the factor counts as error, although it may be reliable.
#' * \eqn{1 / \sqrt{I}} is an approximation for maximum likelihood scores. It is too small at the ends of the scale
#'   (Cheng & Yuan, 2010).
#'
#' @section Supported models:
#' Models with continuous, ordinal or mixed items, one or several groups, and both parameterizations of ordinal
#' items. Not supported are
#'
#' * factors with items that also load on another factor;
#' * residual covariances of ordinal items, or between items of different factors. Those between continuous items
#'   of the same factor are taken into account;
#' * items without residual variance, which lavaan assumes by default if a factor has a single item;
#' * multilevel models, models with observed covariates, and models fitted to summary statistics.
#'
#' If only some factors have such a problem, select the others with `factors`. The items of the other factors count for
#' `r2_all_items`. Cross-loadings and, between continuous items, residual covariances are no problem there. The value is
#' `NA`, with a message, if the factor is related to ordinal items with residual covariances or without residual
#' variance. Factors without items of their own,
#' such as second-order factors, are left out.
#'
#' @param fit A fitted `lavaan` model object with at least one latent variable.
#' @param factors `NULL` (default) for all factors with items of their own, or a character vector with names of
#'   factors.
#' @param scores Kinds of scores: `"factor"`, `"sum"` or both (default).
#' @param points Unit of the columns `expected` and `sem`: `"sum"` (default) for the sum of the items, `"mean"` for
#'   their mean. The other columns are the same for both.
#' @param range Two increasing numbers: the lowest and highest value of the factor, in standard deviations of the factor
#'   from its mean in each group.
#' @param length.out Number of values of the factor, at least 2.
#' @param info Optional output of [model_info()] for `fit`, to avoid computing it again.
#'
#' @return A tibble of class `lavdiag_score_precision` with one row per group, factor, score and value of the factor:
#'
#' * `.gid` (integer) and `.group` (character): group number and label; `.group` is `NA` for single-group models;
#' * `factor`: name of the factor;
#' * `score`: `"factor"` or `"sum"`;
#' * `eta`: value of the factor, in the units of the model;
#' * `expected`, `sem`: expected sum (or mean) of the items at this value, and its standard error, both in points; `NA`
#'   for factor scores;
#' * `information`: information of the score about the factor, in the units of the model;
#' * `se`: standard error on the scale of the factor, in the units of the model;
#' * `reliability`: conditional reliability;
#' * `efficiency`: `information` divided by that of the answers; 1 for factor scores.
#'
#' The attribute `lavdiag_score_precision_total`, read with `attr(x, "lavdiag_score_precision_total")`, is a tibble with
#' the precision of the scores as a whole, which is also printed above the table. It has one row per group, factor and
#' score with the columns `.gid`, `.group`, `factor`, `score`, `n_items`, `r2_factor`, `r2_all_items` (`NA` for sum
#' scores) and `reliability` (`NA` for factor scores). `print()` shows `r2_all_items` only if it differs from
#' `r2_factor`.
#'
#' The attribute `lavdiag_score_precision_meta` is a list with `points`, `groups` (a tibble with the mean and the
#' standard deviation `sd` of every factor in every group), `items` (the items of every factor), `reversed` (the
#' items reversed in the sum score) and `range`.
#'
#' @references
#' Cheng, Y., & Yuan, K.-H. (2010). The impact of fallible item parameter estimates on latent trait recovery.
#' *Psychometrika, 75*(2), 280-291. \doi{10.1007/s11336-009-9144-x}
#'
#' Green, S. B., & Yang, Y. (2009). Reliability of summed item scores using structural equation modeling: An
#' alternative to coefficient alpha. *Psychometrika, 74*(1), 155-167. \doi{10.1007/s11336-008-9099-3}
#'
#' Liu, Y., & Pek, J. (2026). Summed versus estimated factor scores: Considering uncertainties when using observed
#' scores. *Psychological Methods, 31*(5), 825-843. \doi{10.1037/met0000644}
#'
#' Lord, F. M. (1980). *Applications of item response theory to practical testing problems*. Lawrence Erlbaum.
#'
#' Nicewander, W. A. (2018). Conditional reliability coefficients for test scores. *Psychological Methods, 23*(2),
#' 351-362. \doi{10.1037/met0000132}
#'
#' Samejima, F. (1969). Estimation of latent ability using a response pattern of graded scores. *Psychometrika,
#' 34*(S1), 1-97. \doi{10.1007/BF03372160}
#'
#' Wang, T., Kolen, M. J., & Harris, D. J. (2000). Psychometric properties of scale scores and performance levels for
#' performance assessments using polytomous IRT. *Journal of Educational Measurement, 37*(2), 141-162.
#' \doi{10.1111/j.1745-3984.2000.tb01080.x}
#'
#' @seealso [score_precision_plot()] for the plot, [factor_scores()] for the factor scores of the persons and their
#'   standard errors, [item_data()] for the curves of single items.
#'
#' @examples
#' # Ordinal items: the items of the Holzinger and Swineford data in four categories
#' items  <- paste0("x", 1:6)
#' hs_ord <- lapply(lavaan::HolzingerSwineford1939[items], cut, breaks = 4, labels = FALSE) |>
#'   as.data.frame()
#' fit <- lavaan::cfa("visual =~ x1 + x2 + x3
#'                     textual =~ x4 + x5 + x6", data = hs_ord, ordered = TRUE)
#' res <- score_precision(fit)
#' res
#' score_precision_plot(res)
#'
#' # Expected mean of the items, at five values of one factor
#' score_precision(fit, factors = "textual", scores = "sum", points = "mean", length.out = 5)
#' @order 1
#' @export
score_precision <- function(fit, factors = NULL, scores = c("factor", "sum"), points = c("sum", "mean"),
                            range = c(-3, 3), length.out = 121L, info = NULL) {
  # -- Arguments ---------------------------------------------------------------
  .assert_lavaan_fit(fit, require_latent = TRUE)
  scores <- match.arg(scores, several.ok = TRUE)
  scores <- intersect(c("factor", "sum"), scores)
  points <- match.arg(points)
  if (!is.numeric(range) || length(range) != 2L || !all(is.finite(range)) || range[1L] >= range[2L]) {
    rlang::abort("`range` must be two finite increasing numbers.")
  }
  if (!.resid_ref_is_whole(length.out, 2)) {
    rlang::abort("`length.out` must be a single whole number of at least 2.")
  }

  # -- Model -------------------------------------------------------------------
  if (is.null(info)) info <- model_info(fit)
  .item_fit_check_model(fit, info, fun = "score_precision", refit = FALSE)
  est     <- .pv_est_list(fit)
  found   <- .score_precision_items(est, info)
  factors <- .score_precision_factors(factors, found, info$latent_variables)
  items   <- found$items[factors]
  .score_precision_check_residuals(est, items, found$items[is.na(found$problems)])

  # The other items are left out, so that a problem with one of them does not matter
  used <- unlist(items, use.names = FALSE)
  data <- lapply(.item_fit_data(fit, info, fun = "score_precision"), function(y) y[, used, drop = FALSE])
  par  <- .person_fit_params(fit, info, data, fun = "score_precision")
  reversed <- if ("sum" %in% scores) .score_precision_reversed(par, items) else character()
  if (length(reversed)) {
    message("score_precision(): reversed in the sum score because of a negative loading: ",
            paste(reversed, collapse = ", "), ".")
  }
  turned <- setdiff(reversed, info$ov_ordinal)
  limits <- vapply(turned, function(j) {
    base::range(unlist(lapply(data, function(y) y[, j])), na.rm = TRUE)
  }, numeric(2))
  values <- .ordinal_scores(fit, info)

  # -- Curves and totals ---------------------------------------------------------
  grid  <- seq(range[1L], range[2L], length.out = length.out)
  label <- if (info$n_groups > 1L) info$group_labels else NA_character_
  cells <- expand.grid(factor = factors, .gid = seq_along(par), stringsAsFactors = FALSE)
  parts <- lapply(seq_len(nrow(cells)), function(i) {
    k   <- cells$factor[i]
    g   <- cells$.gid[i]
    one <- .score_precision_one(par[[g]], k, items[[k]], values, limits, reversed)
    id  <- tibble::tibble(.gid = g, .group = label[g], factor = k)
    sd  <- sqrt(one$phi)
    divisor <- if (points == "mean") length(items[[k]]) else 1
    list(rows   = tibble::tibble(id, .score_precision_rows(one, one$alpha + sd * grid, scores, divisor)),
         total  = tibble::tibble(id, .score_precision_total(one, scores)),
         groups = tibble::tibble(id, mean = one$alpha, sd = sd))
  })
  bind <- function(what) dplyr::bind_rows(lapply(parts, `[[`, what))

  total <- .score_precision_add_all_items(bind("total"), est, par, info)

  out <- bind("rows")
  class(out) <- c("lavdiag_score_precision", class(out))
  attr(out, "lavdiag_score_precision_total") <- total
  attr(out, "lavdiag_score_precision_meta")  <- list(points = points, groups = bind("groups"), items = items,
                                                     reversed = reversed, range = range)
  out
}
