#' Fit of single items
#'
#' Tests for every item whether its responses follow the item curve of the model. The
#' residuals of the item, observed minus expected value given the latent variables, are
#' averaged in bins of cases with similar expected values. The statistic Q1 summarizes
#' these mean residuals, and its p-value comes from datasets that are simulated from the
#' fitted model and to which the model is fitted again. The RMSD shows the size of the
#' misfit on the scale of the item. Works for continuous, ordinal and mixed indicators, one
#' group or several, the `"delta"` and `"theta"` parameterizations, and missing data.
#'
#' @section Method:
#' The latent values are plausible values ([plausible_values()]), `n_draws` per case. For
#' one draw, an item \eqn{y} and a case \eqn{i} with the latent values \eqn{\eta_i}{eta_i},
#' the residual is \eqn{r_i = y_i - E(y \mid \eta_i)}{r_i = y_i - E(y | eta_i)}, as in
#' [augment()]; ordinal items are on the numeric codes of the data. The cases are ordered by
#' \eqn{E(y \mid \eta_i)}{E(y | eta_i)} and divided into `n_bins` bins of about equal size.
#' With \eqn{d_b} the mean residual of the \eqn{n_b} cases in bin \eqn{b} and
#' \eqn{N = \sum_b n_b}{N = sum_b n_b},
#'
#' \deqn{RMSD = \sqrt{\sum_b \frac{n_b}{N} d_b^2}, \qquad
#'   Q_1 = \sum_b \frac{d_b^2}{\sum_{i \in b} Var(y \mid \eta_i) / n_b^2}.}{
#'   RMSD = sqrt(sum_b (n_b / N) d_b^2),
#'   Q1 = sum_b d_b^2 / (sum_{i in b} Var(y | eta_i) / n_b^2).}
#'
#' Over the draws, Q1 is averaged, and the RMSD is the root of the mean squared RMSD.
#'
#' Q1 is not compared with a chi-square distribution but with its values in `n_sim` datasets
#' simulated from the fitted model, with the same group sizes. The same model is fitted to
#' each of them, and plausible values, expected values and Q1 are computed from that fit, as
#' for the observed data. The p-value is (1 + number of simulated values that are at least as
#' large as the observed one) / (`n_sim` + 1). A reference with the parameters fixed at their
#' estimates would be faster, but it rejects far too rarely.
#'
#' A simulated dataset is drawn again if an ordinal item lacks a category in a group, if
#' lavaan stops with an error or does not converge, or if the solution is improper
#' (`lavInspect(fit, "post.check")`). The reference therefore describes datasets with a
#' proper solution. `item_fit()` stops if 100 datasets in a row cannot be used.
#'
#' @section What the test can and cannot show:
#' The test was studied by simulation with complete data, normally distributed latent variables,
#' models with 3 to 12 items per factor, 300 or 1000 cases (two groups: 300 or 500 each), and
#' two kinds of misfit of a single item: a curved relation to the factor and a ceiling. The results
#' (`dev/simulations/item-fit-reference` of the source repository
#' <https://github.com/reckak/lavDiag>), with the default settings and before the correction
#' for multiple testing:
#'
#' * **The test keeps its level.** At the level 0.05, 4.1 to 6.1% of the items of correct
#'   models were rejected (44 designs: continuous items and items with two, three and five
#'   categories, one group, and two groups with equality constraints).
#' * **The power is low for short ordinal scales.** For items with three categories it was
#'   .14 to .43 with 4 items, .19 to .79 with 6 and .61 to 1.00 with 12; with three factors
#'   of 3 items each it was .05 to .12. A test without a rejection says little there.
#' * **The power is almost absent for items with two categories.** With 6 items it was .03 to
#'   .13 if the two categories were equally frequent and .02 to .05 if they were split 80/20,
#'   also with 1000 cases. With 12 items it was .16 to .78 and .04 to .28.
#' * **An omitted cross-loading is not detected.** A cross-loading of 0.15 led to a rejection
#'   of the item in at most 6% of the datasets, about as often as without it. Use
#'   [modification_indices()] or [resid_cor()] to look for cross-loadings.
#' * **Several groups: examine item fit in the configural model first**, with the parameters
#'   estimated separately in each group. Under equality constraints, a rejection does not say
#'   in which group the item deviates: an item with a misfit in the first group only was also
#'   rejected in the second group, in 8 to 36% of the datasets with ordinal and 3 to 15% with
#'   continuous items.
#' * **With missing data the test keeps its level, except for ordinal items with values
#'   missing at random.** In a second study (`dev/simulations/item-fit-missing`; one factor with 4
#'   or 6 items), 3.9 to 6.3% of the items of correct models were rejected with complete data and
#'   with 15 or 30% of the values missing completely at random. With values missing depending on
#'   another item (missing at random) it was 5.4 to 5.6% for continuous items fitted with
#'   `missing = "ml"`. For ordinal items fitted with `missing = "pairwise"` it was 5.0 to 5.2% with
#'   300 cases, but 7.6 to 8.0% with 1000.
#' * **Missing values reduce the power.** With 6 items, 1000 cases and 30% of the values missing
#'   completely at random it fell from .69 and .84 to .43 and .61 for continuous items, and from .63
#'   and .81 to .23 and .36 for items with three categories.
#' * **How missing values enter the reference.** Every simulated dataset gets the missing
#'   values of the observed data, in the same cells, and an item is judged on the cases in
#'   which it is observed. The pattern of missing values is thus taken as given and unrelated
#'   to the responses. With listwise deletion (lavaan's default), the fit holds complete cases
#'   only and nothing is imposed.
#'
#' The RMSD is not a test. It also contains sampling error, so it is above zero for a correct
#' model, the more so the smaller the sample; and in a large sample an item can be rejected
#' although its RMSD is small.
#'
#' @section Number of simulated datasets:
#' The smallest possible p-value is 1 / (`n_sim` + 1). The default is just
#' large enough for Holm's correction to reject an item at the level 0.05, `max(99, 20 J)` for
#' \eqn{J} items: 99 for up to 4 items, 100 for 5, 120 for 6 and 240 for 12. For 5 or more
#' items, the smallest possible corrected p-value is then just below 0.05, so a rejection after
#' the correction needs an item whose observed Q1 is above all simulated ones. A larger `n_sim`
#' gives p-values that vary less between seeds.
#'
#' The time is proportional to `n_sim`. With the default settings, about 300 cases and one
#' process, a desktop computer needs about 15 seconds for 9 continuous items, about 40 seconds
#' for 6 ordinal items with three categories and about 2.5 minutes for 12 such items. Several
#' workers share the simulated datasets.
#'
#' @section Unsupported models:
#' Errors are raised for the models that [plausible_values()] does not support (multilevel
#' models, exogenous observed covariates, formative or composite latent variables, observed
#' variables that enter a regression, fits to summary statistics); for improper solutions;
#' for models with continuous indicators but without a mean structure (fit them with
#' `meanstructure = TRUE`); for fits with sampling weights or `cluster`, of `lavaan::sam()`
#' and of \pkg{blavaan}. Before the simulation, the model is fitted again to the observed
#' data, from the parameter table and the options of `fit`; if this does not reproduce the
#' model-implied moments, `item_fit()` stops.
#'
#' @section Parallelization:
#' The simulated datasets are distributed over the workers with [furrr::future_map()]. The
#' plan is set once per call and restored afterwards; the choices of `plan`, `workers` and
#' `cluster` are those of [item_data()] (section *Parallelization*).
#'
#' @param fit A fitted `lavaan` model object with at least one latent variable, fitted to raw
#'   data. See *Unsupported models*.
#' @param n_bins Single whole number, at least 2 (default 10); the number of bins of cases.
#' @param n_sim `NULL` (default) or a single whole number, at least 1; the number of
#'   simulated datasets. See *Number of simulated datasets* for the default.
#' @param n_draws Single whole number, at least 1 (default 5); the number of plausible values
#'   per case, for the observed and the simulated data.
#' @param p_adjust Character; the correction of the p-values for multiple testing in the
#'   column `p_adjusted`, one of the methods of [stats::p.adjust()] (default `"holm"`;
#'   `"none"` for no correction). In multi-group models each group is corrected separately,
#'   as in [resid_cor()], so that the error rate holds for each group.
#' @param seed `NULL` (default) or a single whole number. `NULL` uses the current state of
#'   R's random number generator. With a number, the results are reproducible, with any number
#'   of workers, and the random number generator of the session is left as it was. The
#'   plausible values of the observed data are then those of
#'   `plausible_values(fit, n_draws, seed)`.
#' @param plan Parallelization backend; one of `"auto"`, `"multisession"`, `"multicore"`,
#'   `"sequential"`, `"cluster"`, or `"none"`. See section *Parallelization*.
#' @param workers Optional integer; number of local parallel workers. The default `NULL` uses
#'   `parallelly::availableCores(omit = 1)`; larger values than [parallelly::availableCores()]
#'   are reduced to it with a warning.
#' @param cluster An existing cluster, for example from `parallel::makeCluster()`. Required for
#'   `plan = "cluster"` and ignored otherwise.
#' @param progress Logical; whether to display a progress bar (default `FALSE`).
#' @param verbose Logical; whether to print messages, for example how many simulated datasets
#'   were drawn again (default `TRUE`).
#' @param info Optional output of [model_info()] for `fit`, to avoid computing it again.
#'
#' @return
#' A tibble with one row per group and item, in the order of the model:
#'
#' * `.gid` (integer) and `.group` (character): group number and label; `.group` is `NA` for
#'   single-group models;
#' * `item`: name of the item;
#' * `n`: number of cases in which the item is observed;
#' * `n_bins`: number of bins used. It is smaller than the argument if bins are empty, with
#'   few cases or many equal expected values (the smallest number over the draws);
#' * `rmsd`: root mean squared mean residual, in the units of the item;
#' * `q1`: the test statistic;
#' * `p_value`: its p-value, not corrected;
#' * `p_adjusted`: the p-value corrected within the group by the method `p_adjust`.
#'
#' If the model leaves an item practically no residual variance in a bin of cases, Q1 may not
#' be defined. `q1` and the p-values of the item are then `NA`, with a warning; the correction
#' covers the other items. A simulated value that is not finite counts as at least as large as
#' the observed one.
#'
#' The attribute `lavdiag_item_fit_meta`, read with `attr(x, "lavdiag_item_fit_meta")`, is a
#' list with `n_sim`, `n_draws`, `n_bins`, `p_adjust` and `seed` (the settings used), `redrawn`
#' (the number of simulated datasets that were drawn again, by reason) and `n_nonfinite` (the
#' number of simulated values of Q1 that are not finite).
#'
#' The attribute `lavdiag_item_fit_bins` holds the mean residuals that [item_fit_plot()] shows. It is
#' a list with
#'
#' * `observed`: a tibble with one row per group (`.gid`), `item`, draw of plausible values (`.draw`)
#'   and `bin` that has cases, and the columns `n` (number of cases), `expected` and `resid` (means of
#'   the expected values and of the residuals) and `se` (\eqn{\sqrt{\sum_{i \in b} Var(y \mid
#'   \eta_i)} / n_b}{sqrt(sum_{i in b} Var(y | eta_i)) / n_b}). Q1 is the sum of `(resid / se)^2` over
#'   the bins of a draw, averaged over the draws. Bins are numbered from 1 to `n_bins` by increasing
#'   expected value; empty ones are left out.
#' * `simulated`: an array with the mean residuals of the simulated datasets, averaged over the
#'   draws: `n_sim` x `n_bins` x number of rows of the table. The third dimension has the names
#'   `"<.gid>:<item>"`, for example `"1:x4"`. Empty bins are `NA`.
#'
#' Both attributes stay when rows are selected with `[` or `dplyr::filter()`, and then still describe
#' all items.
#'
#' @seealso [item_fit_plot()] for a plot of the mean residuals, which shows where an item deviates;
#'   [item_data()] and [item_plot()] for the empirical curves of the items,
#'   [plausible_values()], [resid_cor()] and [modification_indices()] for pairs of items and
#'   omitted parameters.
#'
#' @examples
#' \donttest{
#' fit <- lavaan::cfa('textual =~ x4 + x5 + x6', data = lavaan::HolzingerSwineford1939,
#'                    meanstructure = TRUE)
#' # 60 instead of the default 99 simulated datasets, to save time
#' res <- item_fit(fit, n_sim = 60, seed = 1, plan = "sequential")
#' res
#' res[res$p_adjusted < 0.05, ]
#'
#' # Where the items deviate
#' item_fit_plot(res)
#'
#' # Settings and simulated datasets that were drawn again
#' str(attr(res, "lavdiag_item_fit_meta"))
#' }
#' @export
item_fit <- function(fit,
                     n_bins   = 10L,
                     n_sim    = NULL,
                     n_draws  = 5L,
                     p_adjust = "holm",
                     seed     = NULL,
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
  p_adjust <- match.arg(p_adjust, stats::p.adjust.methods)
  plan     <- match.arg(plan)
  .validate_cluster(plan, cluster)
  vmsg <- function(...) if (isTRUE(verbose)) message(...)

  # -- Model and data ----------------------------------------------------------
  if (is.null(info)) info <- model_info(fit)
  .item_fit_check_model(fit, info)
  # As in augment(): the expected scores of continuous items need their intercepts
  if (length(info$ov_continuous)) .assert_lavaan_fit(fit, require_meanstructure = TRUE)
  items  <- info$observed_variables
  groups <- info$n_groups
  data   <- .item_fit_data(fit, info)
  par    <- .item_fit_params(fit, info, data)
  spec   <- .item_fit_refit_spec(fit, info)
  .item_fit_check_refit(fit, data, spec)

  n_bins  <- as.integer(n_bins)
  n_draws <- as.integer(n_draws)
  n_sim   <- if (is.null(n_sim)) .item_fit_n_sim(length(items)) else as.integer(n_sim)
  job <- list(par = par, data = data, spec = spec, info = info,
              scores = .ordinal_scores(fit, info)[info$ov_ordinal],
              n_draws = n_draws, n_bins = n_bins)

  # -- Observed statistics and reference ---------------------------------------
  reset_plan <- .set_future_plan(plan = plan, workers = workers, cluster = cluster)
  on.exit(reset_plan(), add = TRUE)
  vmsg(sprintf("item_fit(): fitting the model to %d simulated datasets...", n_sim))
  # The observed statistics come first: with a seed, their plausible values are those of
  # plausible_values(fit, n_draws, seed). future_map() derives one random-number stream per
  # replicate from the state that follows, so that the result does not depend on the workers.
  run <- function() {
    list(
      observed   = .item_fit_statistics(data, par, job$scores, n_draws, n_bins),
      replicates = furrr::future_map(seq_len(n_sim), .item_fit_replicate, job = job,
                                     .options = furrr::furrr_options(seed = TRUE),
                                     .progress = progress)
    )
  }
  res <- if (is.null(seed)) run() else withr::with_seed(seed, run())
  observed  <- res$observed
  reference <- do.call(rbind, lapply(res$replicates, `[[`, "q1"))
  redrawn   <- Reduce(`+`, lapply(res$replicates, `[[`, "redrawn"))
  if (sum(redrawn)) {
    vmsg("item_fit(): ", sum(redrawn), " further simulated datasets could not be used and were ",
         "drawn again (", .item_fit_count_text(redrawn), ").")
  }

  # -- Table -------------------------------------------------------------------
  gid   <- rep(seq_len(groups), each = length(items))
  label <- if (groups > 1L) info$group_labels[gid] else rep(NA_character_, length(gid))
  p     <- .item_fit_p_values(observed$q1, reference)
  if (anyNA(p)) {
    where <- paste0(rep(items, groups), if (groups > 1L) paste0(" (group ", label, ")"))[is.na(p)]
    rlang::warn(paste0(
      "item_fit(): Q1 is not defined for ", paste(where, collapse = ", "), ", because the model ",
      "leaves the item no residual variance in some bin of cases; `q1` and the p-values are NA. ",
      "Fewer bins (`n_bins`) make this rarer."
    ))
  }
  out <- tibble::tibble(
    .gid       = gid,
    .group     = label,
    item       = rep(items, groups),
    n          = observed$n,
    n_bins     = observed$n_bins,
    rmsd       = observed$rmsd,
    q1         = ifelse(is.na(p), NA_real_, observed$q1),
    p_value    = p,
    p_adjusted = .p_adjust_by_group(p, gid, p_adjust)
  )
  attr(out, "lavdiag_item_fit_meta") <- list(
    n_sim       = n_sim,
    n_draws     = n_draws,
    n_bins      = n_bins,
    p_adjust    = p_adjust,
    seed        = seed,
    redrawn     = redrawn,
    n_nonfinite = sum(!is.finite(reference))
  )
  attr(out, "lavdiag_item_fit_bins") <- .item_fit_bin_data(
    observed, lapply(res$replicates, `[[`, "curves"), out$.gid, out$item
  )
  out
}
