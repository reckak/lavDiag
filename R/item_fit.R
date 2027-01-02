#' Fit of single items
#'
#' Tests for every item whether its responses follow the item curve of the model, that is, the expected
#' value of the item for every value of its latent variable. The function compares this curve with the
#' responses of the cases and returns one p-value per item (and group). It works for continuous, ordinal
#' and mixed indicators, one group or several, the `"delta"` and `"theta"` parameterizations, and
#' missing data. [item_fit_plot()] shows where an item deviates.
#'
#' @section How the test works:
#' Each latent variable is looked at by itself, with its own items. It is standardized here, so that
#' \eqn{x} has mean 0 and variance 1.
#'
#' 1. **Where is each case?** The answers of a case \eqn{i} to all items of the latent variable give the
#'    probability of every value of \eqn{x} for this case (its posterior distribution).
#' 2. **Residuals.** The latent variable is divided into 20 bins that are equally probable under the
#'    model. In each bin \eqn{b}, the differences between the observed value of the item and the one that the
#'    model expects are added up over the cases. A case counts in every bin, with the probability that it belongs there.
#'    So the sum is an expectation, given the answers \eqn{y_i} of every case:
#'    \deqn{D_b = \sum_i E\left[(y_{ij} - E(y_j \mid x_i)) \, 1(x_i \in b) \mid y_i\right].}{
#'      D_b = sum_i E[(y_ij - E(y_j | x_i)) 1(x_i in b) | y_i].}
#'    Here \eqn{y_{ij}}{y_ij} is the answer of case \eqn{i} to the item \eqn{j}, and \eqn{1(x_i \in b)}{1(x_i in b)} is 1 if the
#'    case is in the bin and 0 otherwise. Ordinal items are on the numeric codes of the data.
#'
#'    For some values of the latent variable, the model can be almost certain of the answer to an ordinal item. Bins in which it expects
#'    hardly any other answer than the most probable one (fewer than one among the observed cases) are joined with the bins next to them,
#'    like cells with small expected counts in a chi-square test.
#' 3. **Correction for the estimated parameters.** The parameters come from the same data, so the
#'    curve of the model lies closer to the responses than the true curve would. The part of the residuals that
#'    depends on the parameters is removed: the residuals are replaced by what is left after their
#'    regression on the derivatives of the log-likelihood with respect to the parameters of the items (Robins et
#'    al., 2000; the derivatives as in Louis, 1982, and Glas, 1999). Therefore the model need not be fitted again.
#' 4. **Comparison with the model.** At least 20,000 cases are simulated from the model, with the missing
#'    values of the observed data. They show how much the residuals vary if the model is correct. The p-value
#'    is (1 + number of simulated values of the statistic that are at least as large as the observed one) /
#'    (1 + number of simulated values).
#'
#' @section The two tests:
#' * `test = "sum"` (default) adds up the squared residuals of 10 bins (always two adjacent ones of the 20 together; fewer, if
#'   bins are joined), each divided by its variance given the latent variable:
#'   \deqn{T = \sum_c D_c^2 / V_c.}{T = sum_c D_c^2 / V_c.}
#'   It is a statistic of the type of Stone (2000). In groups with at most 500 cases, the simulated values are sums over cases
#'   drawn from the simulated ones, 1999 or, for more than 49 items, 40 per item. In larger groups they are normal draws with the
#'   covariance matrix of the residuals, 9999 or, for more than 249 items, 40 per item, because this is faster and good
#'   enough there.
#' * `test = "max"` is the largest of the 20 residuals, each divided by its standard deviation,
#'   \eqn{\max_b |D_b| / SD_b}{max_b |D_b| / SD_b} (for such residuals see Haberman et al., 2013). The simulated values are
#'   always sums over drawn cases, as many as for `"sum"` in small groups.
#'
#' Take `"sum"` unless you have a reason not to. In the simulations below it found slightly more of the misfitting items,
#' above all if the curve bends in one direction. `"max"` is slightly better if the curve bends in two directions
#' (S-shaped), and it always agrees with the band of [item_fit_plot()]: an item has a point outside the 95% band exactly if
#' its p-value, not corrected, is at most 0.05. Choose the test before you see the results. Running both and reporting the
#' smaller p-value flags too many items.
#'
#' Both take a few seconds. On a desktop computer, 9 items of three latent variables and 300 cases took about 2 seconds with either test,
#' 12 items with five categories and 1000 cases about 1.5 seconds with `"sum"` and 5 with `"max"`. The time of `"max"` grows with the
#' number of cases, to about 2 seconds per item with 5000 cases.
#'
#' The p-values come from simulated cases, so they change a little with `seed`: near 0.05 by about 0.006 (`"sum"`) or 0.008
#' (`"max"`; standard deviations), and by up to 0.02 for steep items with two categories.
#'
#' @section What the test can and cannot show:
#' The tests were studied by simulation: `dev/simulations/item-fit-confirm` and, for the finished function,
#' `dev/simulations/item-fit-function` of the source repository <https://github.com/reckak/lavDiag>. All rates are for
#' p-values of at most 0.05, not corrected, unless stated otherwise.
#'
#' * **The tests keep their level.** In 36 situations with 300 to 5000 cases, 4.1 to 6.1% (`"sum"`) and 4.5 to 6.5%
#'   (`"max"`) of the items that follow the model were flagged. Among them were two groups, equality constraints, values missing
#'   completely at random or at random, continuous and ordinal items of the same latent variable, three items per latent variable,
#'   24 items, and items with rare answers. After Holm's correction, at least one of these items was flagged in 4.5% (`"sum"`) and
#'   4.6% (`"max"`) of the datasets on average, and in 7.0% and 8.5% at most.
#' * **The power depends on the size and the shape of the misfit.** The size is the distance between the true curve of
#'   the item and that of the model, in standard deviations of the item. Share of the misfitting items that `"sum"`
#'   flagged with 200 / 500 / 1000 cases (complete data, one group, one misfitting item):
#'
#'   | Size | bends in one direction | ceiling | S-shaped | wave |
#'   |---|---|---|---|---|
#'   | 0.05 | .09 / .15 / .22 | .05 / .06 / .09 | .06 / .07 / .11 | .05 / .06 / .06 |
#'   | 0.10 | .21 / .41 / .66 | .11 / .23 / .39 | .08 / .14 / .25 | .06 / .07 / .09 |
#'   | 0.15 | .39 / .69 / .88 | .25 / .52 / .74 | .14 / .26 / .43 | .07 / .09 / .14 |
#'
#'   With the size 0.10, `"max"` flagged .18 / .35 / .58, .10 / .21 / .37, .11 / .17 / .31 and .07 / .08 / .10.
#' * **A result that is not significant says little in small samples.** With 200 cases even the largest misfit studied was
#'   missed more often than found, and waves were hardly ever found.
#' * **More items and more categories help.** With the size 0.15 and 500 cases, `"sum"` flagged .30 / .37 / .54 of the
#'   misfitting items with 4 / 6 / 12 items, and .19 / .33 / .47 / .51 with two / three / five categories / continuous items.
#' * **Items that nearly all cases answer alike are not tested.** If fewer than three bins are left after joining, nothing can be said about the
#'   shape of the curve. The statistic and the p-values are then `NA`, and a warning names the items.
#' * **Three items with two categories each:** the test can show that something is wrong, but not which item. Only one
#'   thing is left to test there, the joint pattern of the three items, so their p-values are practically the same.
#' * **The test looks at one item at a time.** It is not made for omitted cross-loadings and correlated residuals. Use
#'   [modification_indices()] or [resid_cor()] for them.
#' * **Power in other models:** it was not studied with missing values, with continuous and ordinal items of the same latent
#'   variable, and with three items per latent variable. For two groups see *Equality constraints and groups*.
#'
#' @section Skewed latent variables:
#' The model assumes that the latent variables are normal. If one is skewed, its items no longer follow the curves that the model
#' expects, and the test also flags items whose relation to the latent variable is as in the model. With a skewness of 1,
#' `"sum"` flagged .18 / .38 / .60 of these items with 200 / 500 / 1000 cases, and `"max"` .14 / .30 / .52.
#'
#' `item_fit()` therefore tests the skewness of every latent variable. If a p-value, after Holm's correction over all latent
#' variables and groups, is below 0.05, a warning gives the estimated skewness. The results of the items of this latent variable are
#' then hard to interpret, above all if many of them are flagged; the test of the items is not adjusted. With a
#' skewness of 1 the test of the skewness rejected (not corrected) in .78 / .95 / .99 of the datasets with 200 / 500 / 1000 cases.
#'
#' The warning can also come from a single misfitting item. With one factor and 1000 cases the test of the skewness rejected in .36 of
#' the datasets with an item that bends in one direction (size 0.15) and in .21 with a ceiling. With ten steep items of two
#' categories it rejected in .95 if 5% of the cases failed one of them whatever their value of the latent variable was; the other nine
#' items were flagged no more often than usual. So if a single item is flagged together with the warning, look at this item first.
#'
#' The results are in an attribute, also without a warning: `attr(x, "lavdiag_item_fit_skewness")`.
#'
#' @section Equality constraints and groups:
#' Every group is tested by itself, and only the shape of the curve matters: equality constraints and fixed parameters are ignored
#' on purpose. An item whose loading or intercept differs between the groups, although the model holds it equal, is
#' therefore not what this test looks for. Use [constraint_tests()] for that.
#'
#' In a simulation with equal loadings and intercepts in two groups of 500 cases, items whose loading or intercept did differ were
#' flagged in 2.7 to 8.0% of the datasets. An item that was curved in one group only was flagged there in 97.3% (continuous items, size
#' 0.20) and 61.3% (five categories, size 0.11) of them, and in the other group in 5.7%.
#'
#' @section RMSD:
#' The RMSD is the root mean squared distance between the curve of the model and the curve that follows from the responses, over the
#' distribution of the latent variable and in the units of the item. It is no test, and there is no cutoff for it.
#'
#' * It is above 0 also for an item that follows the model, the more so the smaller the sample.
#' * It is smaller than the true distance between the curves, because a few answers do not show exactly where a case
#'   is on the latent variable, above all with few items or categories.
#'
#' For example, items with five categories whose true distance was 0.16 had a mean RMSD of 0.057 with 1000 cases. Items that
#' follow the model had 0.026, and 0.060 with 200 cases. Use the RMSD to compare items of the same kind within
#' one model and sample, not to judge how large a misfit is or to compare studies.
#'
#' @section Models that still get Q1:
#' The tests above cannot handle every model yet. An older test with the statistic Q1 is used instead, whatever `test` is, if in any
#' group
#'
#' * an item does not load on exactly one latent variable,
#' * residuals of two items of the same latent variable are correlated, or
#' * a latent variable has one or two items.
#'
#' A message gives the reason, and the column `test` contains `"q1"`. **The arguments `n_sim`, `n_bins`, `n_draws`, `plan`,
#' `workers`, `cluster` and `progress` are only used for these models.** Q1 is temporary and will be removed when the
#' new tests can handle these models.
#'
#' Q1 (after Yen, 1981) uses plausible values ([plausible_values()]), `n_draws` per case. For each draw, the cases are ordered by their
#' expected value of the item and divided into `n_bins` bins of about equal size. With the mean residual \eqn{d_b} of the \eqn{n_b}
#' cases in bin \eqn{b} and \eqn{N = \sum_b n_b}{N = sum_b n_b},
#'
#' \deqn{Q_1 = \sum_b \frac{d_b^2}{\sum_{i \in b} Var(y \mid \eta_i) / n_b^2}, \qquad
#'   RMSD = \sqrt{\sum_b \frac{n_b}{N} d_b^2}.}{
#'   Q1 = sum_b d_b^2 / (sum_{i in b} Var(y | eta_i) / n_b^2),
#'   RMSD = sqrt(sum_b (n_b / N) d_b^2).}
#'
#' Q1 is averaged over the draws, and the RMSD is the root of the mean squared RMSD. The p-value compares Q1 with its values in `n_sim`
#' datasets that are simulated from the model and to which the model is fitted again. This takes from seconds to minutes; several
#' workers share the datasets with [furrr::future_map()], and the choices of `plan`, `workers` and `cluster` are those of
#' [item_data()] (section *Parallelization*). Datasets are drawn again if an ordinal item lacks a category in a group, if the
#' model does not converge, or if its solution is improper.
#'
#' By default `n_sim` is `max(99, 20 J)` for \eqn{J} items, just enough for Holm's correction to reject an item at the level
#' 0.05. In simulations (`dev/simulations/item-fit-reference`, `dev/simulations/item-fit-missing`) Q1 kept its level, except for ordinal items
#' with values missing at random and 1000 cases (about 8% instead of 5%). It has less power than the new tests, and hardly any
#' for short scales of items with two categories.
#'
#' @section Unsupported models:
#' Errors are raised for the models that [plausible_values()] does not support (multilevel
#' models, exogenous observed covariates, formative or composite latent variables, observed
#' variables that enter a regression, fits to summary statistics); for improper solutions;
#' for models with continuous indicators but without a mean structure (fit them with
#' `meanstructure = TRUE`); for fits with sampling weights or `cluster`, of `lavaan::sam()`
#' and of \pkg{blavaan}. Before Q1 is simulated, the model is fitted again to the observed
#' data, from the parameter table and the options of `fit`; if this does not reproduce the
#' model-implied moments, `item_fit()` stops.
#'
#' If an item has almost no residual variance, its latent variable is known almost exactly (posterior standard
#' deviation below 0.02). The tests cannot be computed then: `statistic` and the p-values of all items of this latent variable are `NA`,
#' with a warning that names the item.
#'
#' @param fit A fitted `lavaan` model object with at least one latent variable, fitted to raw
#'   data. See *Unsupported models*.
#' @param test The test, `"sum"` (default) or `"max"`; see *The two tests*.
#' @param p_adjust Character; the correction of the p-values for multiple testing in the
#'   column `p_adjusted`, one of the methods of [stats::p.adjust()] (default `"holm"`;
#'   `"none"` for no correction). In multi-group models each group is corrected separately,
#'   as in [resid_cor()], so that the error rate holds for each group.
#' @param seed `NULL` (default) or a single whole number. `NULL` uses the current state of
#'   R's random number generator. With a number, the results are reproducible, with any number
#'   of workers, and the random number generator of the session is left as it was.
#' @param n_sim Only for Q1: `NULL` (default) or a single whole number, at least 1; the number of
#'   simulated datasets. See *Models that still get Q1*, also for the other arguments for Q1.
#' @param n_bins Only for Q1: single whole number, at least 2 (default 10); the number of bins of cases.
#' @param n_draws Only for Q1: single whole number, at least 1 (default 5); the number of plausible values
#'   per case, for the observed and the simulated data.
#' @param plan Only for Q1: where the simulated datasets are computed; one of `"auto"`, `"multisession"`, `"multicore"`,
#'   `"sequential"`, `"cluster"`, or `"none"`.
#' @param workers Only for Q1: optional integer; number of local parallel workers. The default `NULL` uses
#'   `parallelly::availableCores(omit = 1)`; larger values than [parallelly::availableCores()]
#'   are reduced to it with a warning.
#' @param cluster Only for Q1: an existing cluster, for example from `parallel::makeCluster()`. Required for
#'   `plan = "cluster"` and ignored otherwise.
#' @param progress Only for Q1: logical; whether to display a progress bar (default `FALSE`).
#' @param verbose Logical; whether to print messages, for example why a model gets Q1 (default `TRUE`).
#' @param info Optional output of [model_info()] for `fit`, to avoid computing it again.
#'
#' @return
#' A tibble with one row per group and item, in the order of the model:
#'
#' * `.gid` (integer) and `.group` (character): group number and label; `.group` is `NA` for
#'   single-group models;
#' * `item`: name of the item;
#' * `n`: number of cases in which the item is observed;
#' * `n_bins`: number of bins of the test, 10 for `"sum"` and 20 for `"max"`, or fewer for ordinal items if bins are joined (see *How the
#'   test works*). For Q1 it is the smallest number over the draws, without empty bins;
#' * `rmsd`: root mean squared distance of the two curves, in the units of the item; see *RMSD* before you
#'   interpret it;
#' * `test`: the test, `"sum"`, `"max"` or `"q1"`;
#' * `statistic`: its statistic;
#' * `p_value`: its p-value, not corrected;
#' * `p_adjusted`: the p-value corrected within the group by the method `p_adjust`.
#'
#' The statistic and the p-values are `NA`, with a warning, for items that cannot be tested: if fewer than three bins are left, or if an
#' item of the same latent variable has almost no residual variance (`n_bins` is then `NA`, too). The correction then covers the
#' other items.
#'
#' The attributes of the table are read with `attr(x, "<name>")`. They stay when rows are selected with `[` or
#' `dplyr::filter()`, and then still describe all items.
#'
#' * `lavdiag_item_fit_skewness` (not for Q1): a tibble with one row per group and latent variable (`lv`), the estimated `skewness`,
#'   its test `chisq` with 1 degree of freedom, `p_value` and `p_adjusted` (Holm's correction over all rows). See *Skewed
#'   latent variables*.
#' * `lavdiag_item_fit_bins`: the residuals that [item_fit_plot()] shows, a list with
#'     * `observed`: a tibble with one row per group (`.gid`), `item` and bin of `"max"`. `bin` numbers the bins of an item from the lowest to
#'       the highest values of the latent variable, and `from` and `to` are their limits on the latent variable with mean 0 and variance 1. `n` is
#'       the expected number of cases in the bin, given their answers, `expected` the mean expected value of the item under the model, `resid`
#'       the mean residual after the correction for the estimated parameters, and `se` its standard deviation under the
#'       model. If `n` is less than half of the number that the model expects, the last two are divided by this half instead
#'       of `n`. The statistic `"max"` is the largest `abs(resid / se)` of an item. Items without a test have no rows;
#'     * `largest`: a matrix with one column per row of the table, named `"<.gid>:<item>"`, for example `"1:x4"`: simulated values of the largest
#'       `abs(resid / se)`, from which the band comes; `NA` for items without a test.
#' * `lavdiag_item_fit_meta`: a list with the settings `test`, `p_adjust` and `seed`, and for every group the numbers of simulated cases
#'   (`n_cases`) and of simulated values of the statistic (`n_ref`).
#'
#' For Q1, `lavdiag_item_fit_meta` holds `n_sim`, `n_draws` and `n_bins` instead of the last two, and in addition `redrawn` (the number of simulated
#' datasets that were drawn again, by reason) and `n_nonfinite` (the number of simulated values of Q1 that are not finite; they count
#' as at least as large as the observed one). In `lavdiag_item_fit_bins`, `observed` then has one row per bin that has cases and draw of plausible
#' values (`.draw`), and instead of `largest` there is `simulated`, an array with the mean residuals of the simulated datasets,
#' averaged over the draws: `n_sim` x `n_bins` x number of rows of the table. Empty bins are `NA`.
#'
#' @references
#' Glas, C. A. W. (1999). Modification indices for the 2-PL and the nominal response model. *Psychometrika*, 64(3),
#' 273-294. \doi{10.1007/BF02294296}
#'
#' Haberman, S. J., Sinharay, S., & Chon, K. H. (2013). Assessing item fit for unidimensional item response theory
#' models using residuals from estimated item response functions. *Psychometrika*, 78(3), 417-440.
#' \doi{10.1007/s11336-012-9305-1}
#'
#' Louis, T. A. (1982). Finding the observed information matrix when using the EM algorithm. *Journal of the Royal
#' Statistical Society: Series B (Methodological)*, 44(2), 226-233. \doi{10.1111/j.2517-6161.1982.tb01203.x}
#'
#' Robins, J. M., van der Vaart, A., & Ventura, V. (2000). Asymptotic distribution of P values in composite null
#' models. *Journal of the American Statistical Association*, 95(452), 1143-1156.
#' \doi{10.1080/01621459.2000.10474310}
#'
#' Stone, C. A. (2000). Monte Carlo based null distribution for an alternative goodness-of-fit test statistic in IRT
#' models. *Journal of Educational Measurement*, 37(1), 58-75. \doi{10.1111/j.1745-3984.2000.tb01076.x}
#'
#' Yen, W. M. (1981). Using simulation results to choose a latent trait model. *Applied Psychological Measurement*,
#' 5(2), 245-262. \doi{10.1177/014662168100500212}
#'
#' @seealso [item_fit_plot()] for a plot of the residuals, which shows where an item deviates;
#'   [item_data()] and [item_plot()] for the empirical curves of the items;
#'   [constraint_tests()] for equality constraints; [resid_cor()] and [modification_indices()] for pairs of items and
#'   omitted parameters; [person_fit()] for the fit of single persons.
#'
#' @examples
#' \donttest{
#' model <- '
#'   visual  =~ x1 + x2 + x3
#'   textual =~ x4 + x5 + x6
#'   speed   =~ x7 + x8 + x9
#' '
#' fit <- lavaan::cfa(model, data = lavaan::HolzingerSwineford1939, meanstructure = TRUE)
#' res <- item_fit(fit, seed = 1)
#' res
#' res[res$p_adjusted < 0.05, ]
#'
#' # Where these items deviate
#' item_fit_plot(res[res$p_adjusted < 0.05, ])
#'
#' # Are the latent variables skewed?
#' attr(res, "lavdiag_item_fit_skewness")
#'
#' # The test that always agrees with the band of the plot
#' item_fit(fit, test = "max", seed = 1)
#' }
#' @export
item_fit <- function(fit,
                     test     = c("sum", "max"),
                     p_adjust = "holm",
                     seed     = NULL,
                     n_sim    = NULL,
                     n_bins   = 10L,
                     n_draws  = 5L,
                     plan     = c("auto", "multisession", "multicore",
                                  "sequential", "cluster", "none"),
                     workers  = NULL,
                     cluster  = NULL,
                     progress = FALSE,
                     verbose  = TRUE,
                     info     = NULL) {
  # -- Arguments ---------------------------------------------------------------
  .assert_lavaan_fit(fit, require_latent = TRUE)
  is_whole <- function(x, min) {
    is.numeric(x) && length(x) == 1L && is.finite(x) && x == round(x) &&
      x >= min && x <= .Machine$integer.max
  }
  if (!is_whole(n_bins, 2)) rlang::abort("`n_bins` must be a single whole number of at least 2.")
  if (!is.null(n_sim) && !is_whole(n_sim, 1)) {
    rlang::abort("`n_sim` must be NULL or a single whole number of at least 1.")
  }
  if (!is_whole(n_draws, 1)) rlang::abort("`n_draws` must be a single whole number of at least 1.")
  if (!is.null(seed) && !(is.numeric(seed) && is_whole(abs(seed), 0))) {
    rlang::abort("`seed` must be NULL or a single whole number.")
  }
  test     <- match.arg(test)
  p_adjust <- match.arg(p_adjust, stats::p.adjust.methods)
  plan     <- match.arg(plan)
  .validate_cluster(plan, cluster)
  vmsg <- function(...) if (isTRUE(verbose)) message(...)

  # -- Model and data ----------------------------------------------------------
  if (is.null(info)) info <- model_info(fit)
  .item_fit_check_model(fit, info)
  # As in augment(): the expected scores of continuous items need their intercepts
  if (length(info$ov_continuous)) .assert_lavaan_fit(fit, require_meanstructure = TRUE)
  data   <- .item_fit_data(fit, info)
  par    <- .item_fit_params(fit, info, data)
  scores <- .ordinal_scores(fit, info)[info$ov_ordinal]

  # -- Test --------------------------------------------------------------------
  reasons <- .item_fit_q1_reasons(par)
  if (length(reasons)) {
    vmsg("item_fit(): `test = \"", test, "\"` is not available for this model yet, so Q1 with refitted datasets ",
         "is used instead. The model has ", paste(reasons, collapse = "; "), ".")
    return(.item_fit_q1(
      fit, info, data, par, scores, n_sim = n_sim, n_bins = n_bins, n_draws = n_draws, p_adjust = p_adjust,
      seed = seed, plan = plan, workers = workers, cluster = cluster, progress = progress, vmsg = vmsg
    ))
  }
  .item_fit_projection(data, par, info, scores, test = test, p_adjust = p_adjust, seed = seed)
}
