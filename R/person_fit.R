#' Fit of single persons
#'
#' Tests for every person whether the answers fit the model. The distance of a person is large if
#' the answers contradict each other according to the model, not if the person has extreme factor
#' values. Its p-value comes from the chi-square distribution if all indicators are continuous,
#' and otherwise from persons who are simulated from the fitted model. On request, the model is
#' fitted again without the conspicuous persons, who distort the estimates and so hide themselves.
#' Works for continuous, ordinal and mixed indicators, one group or several, the `"delta"` and
#' `"theta"` parameterizations, and missing data.
#'
#' @section Method:
#' With the measurement model \eqn{y^* = \nu + \Lambda\eta + \epsilon}{y* = nu + Lambda eta + eps},
#' \eqn{Var(\epsilon) = \Theta}{Var(eps) = Theta}, the distance is the squared residual-based
#' Mahalanobis distance (Yuan & Hayashi, 2010)
#'
#' \deqn{d^2 = \epsilon' M \epsilon, \qquad
#'   M = \Theta^{-1} - \Theta^{-1}\Lambda(\Lambda'\Theta^{-1}\Lambda)^{-1}\Lambda'\Theta^{-1}.}{
#'   d2 = eps' M eps,
#'   M = Theta^-1 - Theta^-1 Lambda (Lambda' Theta^-1 Lambda)^-1 Lambda' Theta^-1.}
#'
#' It shows how far the answers are from those that the model expects for the person's own factor
#' values. Because \eqn{M\Lambda = 0}{M Lambda = 0}, these values themselves do not matter, and
#' \eqn{\epsilon}{eps} can be replaced by \eqn{y^* - \nu}{y* - nu}. The mean of the distance under
#' the model is the number of items minus the number of factors with loadings (`df`).
#'
#' * **Continuous indicators only:** \eqn{y^* = y}{y* = y} is observed. If the errors are normal, the
#'   distance follows a chi-square distribution with `df` degrees of freedom.
#' * **Ordinal and mixed indicators:** the latent responses \eqn{y^*}{y*} of ordinal items are not
#'   observed. The distance is its mean over all latent responses that fit the answers of the person
#'   (Mansolf & Reise, 2018). It does not follow a chi-square distribution, so it is compared with the
#'   distances of `n_sim` persons per group who are simulated from the fitted model. The p-value is
#'   (1 + number of simulated distances that are at least as large) / (`n_sim` + 1).
#'
#' `reference = "conditional"` first standardizes every distance by the mean and variance of the
#' simulated distances at the same factor scores. For this, the distances are transformed so that they
#' are close to normal (Wilson-Hilferty), and two additive models of the scores ([mgcv::bam()]) are
#' fitted to the simulated persons. The scores are posterior means (EAP).
#'
#' lavDiag computes the distance itself. For continuous indicators it equals
#' `attr(lavaan::lavPredict(fit, type = "resid", method = "ML", mdist = TRUE), "mdist")`, except where
#' \pkg{lavaan} 0.7-4 is not right: for models with a second-order factor, for persons who did not
#' answer one of two items with correlated errors, and for persons without any answer to the items of a
#' factor (\pkg{lavaan} returns 0). For ordinal and mixed indicators \pkg{lavaan} averages over random
#' draws, so that its values vary a little around those of `person_fit()`.
#'
#' @section What the test can and cannot show:
#' The numbers in this and the next sections come from two simulation studies (`dev/simulations/person-fit`
#' and `dev/simulations/person-fit-function` of the source repository <https://github.com/reckak/lavDiag>).
#' Unless stated otherwise, they are the shares of persons with `p_value <= 0.05` for 12 items that
#' measure one or three factors, 1000 persons, 10% of whom deviate from the model, and
#' `reference = "conditional"`.
#'
#' **What it finds.** Share of the deviating persons who are flagged, by the way they answer:
#'
#' | Answers | five categories | three categories |
#' |---|---|---|
#' | at random, all items | .80 | .36 |
#' | at random, half of the items | .53 | .24 |
#' | reversed for every second item | .48 | .41 |
#' | agreement with every item, every second one worded negatively | .54 | .22 |
#' | preference for the end categories | .65 | .21 |
#' | at random around the midpoint | .22 | .14 |
#'
#' Continuous items are close to five categories.
#'
#' * **Longer scales find more.** Random answers to 6, 12 and 24 items of one factor were found in
#'   .58, .83 and .98 of the persons.
#' * **What it does not find if all items are worded in one direction:** persons who tick the same
#'   category everywhere (at most .002, with known parameters), who avoid the end categories (at most
#'   .001), who prefer the middle category or who agree with everything (.03 to .07, about as many as
#'   among the persons who follow the model). Their answers do not contradict the model. For identical
#'   answers, count how often a person repeats the same category in a row.
#' * **A flag gives no reason and is no ground for removing a person.** The person may have
#'   answered carelessly, have a response style (which is no carelessness), have misunderstood
#'   an item, or belong to the 5% who are flagged although they follow the model. A wrong model or a poor
#'   item can also produce flags (Meijer & Tendeiro, 2012), so check the model and the items first, for
#'   example with [resid_cor()] and [item_fit()].
#' * **The p-values are not corrected by default**, unlike those of [item_fit()] and the other
#'   functions of this package. With hundreds of persons, Holm's correction finds only about a fifth
#'   of the persons who are found without it. The price is that many flags are wrong if few persons
#'   deviate: if 5, 10, 20 or 30% of the sample answer carelessly, .45, .23, .09 and .05 of the flagged
#'   persons follow the model (five categories). If nobody does, about 5% of all persons are flagged.
#'   `p_adjust = "holm"` or `"BH"` corrects the p-values; Holm's correction needs an `n_sim` of at least
#'   20 times the number of persons, otherwise no corrected p-value can be below .05 (with a warning).
#' * **Continuous items need normal errors.** With heavy-tailed or skewed errors .09 to .10 of the
#'   persons who follow the model are flagged instead of .05. With skewed errors, persons with high
#'   scores are flagged much more often than those with low ones (.22 and .04), so the order of the
#'   distances is no safe way out either. Skewed factors do no harm.
#' * **Items with two categories need a long scale and must differ in difficulty.** With six such items
#'   neither reference treats persons equally; with four or fewer do not use the test. If about the same
#'   share of persons chooses the higher category of every item, the answers can hardly contradict each
#'   other, however long the scale is. `reference = "conditional"` stops with an error if the scores
#'   determine the distances almost completely (more than 90% of their variance). This happens with
#'   items of equal difficulty on one factor, and with three items whatever their difficulty.
#' * **P-values of `"conditional"` are less exact for items with two categories**, because they depend on
#'   how strongly the models smooth over the scores. With 12 such items, another degree of smoothing
#'   changed the p-values near .05 by .04 to .05 (root mean square) and the decision at the level .05
#'   for 3 to 4% of the persons, but not the share of flagged persons. With three categories the
#'   p-values changed by .01 to .02, with five by less than .005.
#' * **Limits of the studies.** The estimates are taken as known, which hardly matters with 300 or more
#'   persons. The second study checked the finished function with cross-loadings, correlated errors, a
#'   second-order factor, a bifactor model, five factors, two groups, items with ten categories, and mixed
#'   items with missing answers: `"conditional"` flagged .049 to .051 of the persons who follow the model,
#'   and .043 to .062 in groups between -2 and 2 SD of the factors. Beyond 2 SD it was .045 to .067, but
#'   only .020 to .041 with items of two categories. Real careless answers were not studied, only
#'   simulated ones.
#'
#' @section Which reference:
#' The choice exists for ordinal and mixed items only.
#'
#' * **`"conditional"`** (default) compares a person with simulated persons with similar factor scores.
#'   Persons are treated equally, whatever their scores: .049 to .052 of the persons who follow the model
#'   are flagged, and .041 to .062 in groups of persons between -2 and 2 SD of the factors.
#' * **`"marginal"`** compares a person with all simulated persons. It flags as many persons overall, but
#'   average persons more often than those with low or high scores: .008 to .075 in the same groups, and
#'   .010 to .014 of the persons with scores beyond 2 SD. This is most marked with two categories. It is
#'   also large with three categories or if most answers are at one end of the scale, and can be noticeable
#'   with four or five categories that are used equally often. `person_fit()` measures it for your model
#'   with the simulated persons, in groups by their factor scores, and warns if the share of flagged persons
#'   in a group is clearly below .025 or above .075.
#'
#' The gain of `"marginal"` is power if items have few or skewed categories. Of the persons who answer
#' at random it finds .44 instead of .34 with two categories, .43 instead of .36 with three, and .51
#' instead of .43 with five skewed ones; with five symmetric categories there is hardly a difference (.81 and
#' .80). It suits a preselection of persons for a closer look, not decisions about single persons.
#' Choose the reference before you look at the results.
#'
#' @section Ordinal items analyzed as continuous:
#' `person_fit()` warns if an indicator that is continuous in the model has at most 10 different values.
#' If such items are ordinal, the chi-square distribution does not fit. For items with five categories,
#' persons with low or high factor values are hardly ever flagged if the answers are symmetric. If they
#' are skewed, .11 to .30 of the persons above the mean are flagged, but at most .01 of those more than
#' 1 SD below it. More categories do not help (tried up to 20). Fit the model with `ordered = TRUE`
#' instead. Items with more than 10 values give no warning, but the same holds for them if many answers
#' are at one end of the scale.
#'
#' @section Fitting again:
#' Persons who deviate distort the estimates and so hide themselves: if 5% of the sample answer
#' at random, .86 of them are found, if 30% do, .52 (five categories; .84 and .48 for continuous items).
#'
#' With `refit = TRUE` the model is fitted again without the persons with `p_value <= 0.01`, and *all*
#' persons are tested with the new estimates. This is repeated until at most 1% of the persons change
#' from flagged to not flagged or back, or the model has been fitted again ten times (after Patton et
#' al., 2019). The distances and p-values of the last round are returned for all persons, also for those
#' who were left out. These rounds use at most 20,000 simulated persons per group; the final p-values use
#' `n_sim`.
#'
#' * With 30% random answers .84 of these persons are found (.81 for continuous items).
#' * It costs little if nobody deviates: .055 instead of .050 of the persons are flagged.
#' * Much of the bias of the loadings disappears, on average from .066 to .026 if persons answer all or
#'   some items at random.
#' * If some persons prefer the end categories, the loadings become slightly too large. If 30% of the
#'   persons answer half of the items at random, still only about .40 of them are found.
#'
#' The new fit is not returned. The columns `.rid` and `removed` show without whom the model was fitted,
#' so that you can fit it yourself (see the examples). A person with `removed = TRUE` is not proven to be
#' careless; report results with and without these persons. If the model cannot be fitted again, for
#' example because an ordinal item loses a category, the last successful round counts, with a warning.
#'
#' @section Missing answers:
#' * **Continuous indicators only:** the distance covers the items that the person answered. `df` is their
#'   number minus the number of factors that they measure.
#' * **Ordinal and mixed indicators:** the distance covers all items, and missing answers are averaged out
#'   like the latent responses. Every simulated person gets the missing answers of a randomly drawn
#'   observed person, and the standardization also uses the number of missing answers per factor.
#'   `reference = "marginal"` is an error if answers are missing, because it would compare persons with
#'   different numbers of answers.
#'
#' With 15 and 30% of the answers missing, the share of flagged persons stayed at the level .05, also for
#' mixed items. With 30% missing, the few persons who answered everything (about 1 in 70) were flagged
#' less often, .03. Fitting again works as well: if 10% of the persons answered at random and 15% of the
#' answers were missing, .77 of these persons were found with one fit and .87 with `refit = TRUE`.
#'
#' Persons whose answers leave no degree of freedom, for example one answer per factor or none, cannot be
#' tested; their `d2` and p-values are `NA`. If this holds for everybody, `person_fit()` stops with an
#' error. With listwise deletion (\pkg{lavaan}'s default) the result has only the persons with complete
#' answers.
#'
#' @section Number of simulated persons:
#' With the default, a p-value near .05 varies between seeds with an SD of about .002 to .003, and .004 to
#' .006 for persons with the lowest and highest scores; with 20,000 simulated persons twice as much. One test
#' with 100,000 simulated persons takes about 6 seconds for 12 ordinal items and 12 seconds for 25 items on
#' five factors, in one process on a desktop computer. Fitting again with two or three rounds takes about twice
#' as long.
#'
#' @section Unsupported models:
#' Errors are raised for the models that [plausible_values()] does not support (multilevel models,
#' exogenous observed covariates, formative or composite latent variables, observed variables that
#' enter a regression, fits to summary statistics), for improper solutions, for models with random
#' slopes, and for \pkg{blavaan} fits. With `refit = TRUE` this also holds for fits with sampling weights
#' or `cluster` and for fits of `lavaan::sam()`, and for models that \pkg{lavaan} cannot reproduce from
#' the parameter table and the options of `fit`. A mean structure is not needed.
#'
#' @section Parallelization:
#' Only the distances of ordinal and mixed models are computed in parallel, and with several groups also
#' the standardization. The results do not depend on the number of workers. The plan is set once per
#' call and restored afterwards; the choices of `plan`, `workers` and `cluster` are those of
#' [item_data()] (section *Parallelization*), with one difference: with `plan = "auto"` and without
#' `workers`, as many workers are started as pay off, and none if the calculation takes less than
#' about 10 to 15 seconds. Models with continuous indicators only never use workers.
#'
#' @param fit A fitted `lavaan` model object with at least one latent variable, fitted to raw data. See
#'   *Unsupported models*.
#' @param reference The simulated persons with whom a person is compared: `"conditional"` (default), those
#'   with similar factor scores, or `"marginal"`, all. See *Which reference*. Not used if all
#'   indicators are continuous.
#' @param refit Logical; whether to fit the model again without conspicuous persons (default `FALSE`).
#'   See *Fitting again*.
#' @param p_adjust Character; the correction of the p-values for the number of persons in the column
#'   `p_adjusted`, one of the methods of [stats::p.adjust()] (default `"none"`). In multi-group models
#'   each group is corrected separately.
#' @param n_sim Single whole number, at least 1000 (default 100,000); the number of simulated persons per
#'   group. Not used if all indicators are continuous.
#' @param seed `NULL` (default) or a single whole number. `NULL` uses the current state of R's random
#'   number generator. With a number, the results are reproducible, and the random number generator of the
#'   session is left as it was.
#' @param plan Parallelization backend; one of `"auto"`, `"multisession"`, `"multicore"`, `"sequential"`,
#'   `"cluster"`, or `"none"`. See section *Parallelization*.
#' @param workers Optional integer; number of local parallel workers. Values larger than
#'   [parallelly::availableCores()] are reduced to it with a warning.
#' @param cluster An existing cluster, for example from `parallel::makeCluster()`. Required for
#'   `plan = "cluster"` and ignored otherwise.
#' @param verbose Logical; whether to print messages, for example one for every round of fitting again
#'   (default `TRUE`).
#' @param info Optional output of [model_info()] for `fit`, to avoid computing it again.
#'
#' @return
#' A tibble with one row per person used to fit the model, in the order of the rows of the data:
#'
#' * `.rid` (integer): row number of the person in the data the model was fitted to;
#' * `.gid` (integer) and `.group` (character): group number and label; `.group` is `NA` for
#'   single-group models;
#' * `n_items` (integer): number of answered items;
#' * `d2`: the distance;
#' * `df` (integer): its mean under the model. Continuous indicators: answered items minus the factors
#'   that they measure; otherwise all items minus factors;
#' * `p_value`: the p-value, not corrected; small if the answers do not fit the model;
#' * `p_adjusted`: the p-value corrected within the group by the method `p_adjust`;
#' * `removed` (logical, only with `refit = TRUE`): whether the person was left out of the last fit.
#'
#' The attribute `lavdiag_person_fit_meta`, read with `attr(x, "lavdiag_person_fit_meta")`, is a list with
#' `reference` (`"chi-square"`, `"conditional"` or `"marginal"`), `n_sim` (`NA` for chi-square), `p_adjust`,
#' `seed`, and `rounds`: a tibble with one row for every time the model was fitted again, with the columns
#' `round`, `removed` (the number of persons without whom it was fitted) and `changed` (the share of persons
#' who changed from flagged to not flagged or back).
#'
#' The attribute `lavdiag_person_fit_model` holds what [person_fit_plot()] needs: the estimates with which
#' the persons were tested (with `refit = TRUE` the last ones), **the answers of all persons**, **the factor
#' scores of the tested persons** and the labels of the categories. Keep this in mind before you save or share
#' the result; without the answers and scores it is `attr(x, "lavdiag_person_fit_model") <- NULL`.
#'
#' @references
#' Mansolf, M., & Reise, S. P. (2018). Case diagnostics for factor analysis of ordered categorical data
#' with applications to person-fit measurement. *Structural Equation Modeling: A Multidisciplinary
#' Journal, 25*(1), 86-100. \doi{10.1080/10705511.2017.1367926}
#'
#' Meijer, R. R., & Tendeiro, J. N. (2012). The use of the l_z and l_z* person-fit statistics and
#' problems derived from model misspecification. *Journal of Educational and Behavioral Statistics,
#' 37*(6), 758-766. \doi{10.3102/1076998612466144}
#'
#' Patton, J. M., Cheng, Y., Hong, M., & Diao, Q. (2019). Detection and treatment of careless responses
#' to improve item parameter estimation. *Journal of Educational and Behavioral Statistics, 44*(3),
#' 309-341. \doi{10.3102/1076998618825116}
#'
#' Yuan, K.-H., & Hayashi, K. (2010). Fitting data to model: Structural equation modeling diagnosis
#' using two scatter plots. *Psychological Methods, 15*(4), 335-351. \doi{10.1037/a0020140}
#'
#' @seealso [person_fit_plot()] for the answers of single persons next to those that the model expects, and
#'   for a scatter plot of all persons, [item_fit()] for the fit of single items, [resid_cor()] and
#'   [modification_indices()] for pairs of items and omitted parameters, [factor_scores()]
#'   for the factor scores of the persons.
#'
#' @examples
#' \donttest{
#' hs    <- lavaan::HolzingerSwineford1939
#' model <- "visual  =~ x1 + x2 + x3
#'           textual =~ x4 + x5 + x6
#'           speed   =~ x7 + x8 + x9"
#'
#' # Continuous indicators: chi-square distribution
#' fit <- lavaan::cfa(model, data = hs)
#' res <- person_fit(fit)
#' mean(res$p_value <= 0.05)
#'
#' # The most conspicuous persons and their answers
#' worst <- head(res[order(res$p_value), ])
#' worst
#' hs[worst$.rid, paste0("x", 1:9)]
#' person_fit_plot(res)
#'
#' # Ordinal items: simulated persons, 5000 instead of the default 100,000 to save time
#' items  <- paste0("x", 1:9)
#' hs_ord <- as.data.frame(lapply(hs[items], cut, breaks = 4, labels = FALSE))
#' fit_ord <- lavaan::cfa(model, data = hs_ord, ordered = TRUE)
#' res_ord <- person_fit(fit_ord, refit = TRUE, n_sim = 5000, seed = 1, plan = "sequential")
#' attr(res_ord, "lavdiag_person_fit_meta")$rounds
#'
#' # The model without the persons who were left out of the last fit
#' left_out <- res_ord$.rid[res_ord$removed]
#' if (length(left_out)) {
#'   fit_new <- lavaan::cfa(model, data = hs_ord[-left_out, ], ordered = TRUE)
#'   round(cbind(all = lavaan::coef(fit_ord), without = lavaan::coef(fit_new))[1:6, ], 2)
#' }
#' }
#' @export
person_fit <- function(fit,
                       reference = c("conditional", "marginal"),
                       refit     = FALSE,
                       p_adjust  = "none",
                       n_sim     = 100000L,
                       seed      = NULL,
                       plan      = c("auto", "multisession", "multicore",
                                     "sequential", "cluster", "none"),
                       workers   = NULL,
                       cluster   = NULL,
                       verbose   = TRUE,
                       info      = NULL) {
  # -- Arguments ---------------------------------------------------------------
  .assert_lavaan_fit(fit, require_latent = TRUE)
  is_whole <- function(x, min) {
    is.numeric(x) && length(x) == 1L && is.finite(x) && x == round(x) &&
      x >= min && x <= .Machine$integer.max
  }
  chosen    <- !missing(reference)
  reference <- match.arg(reference)
  if (!isTRUE(refit) && !isFALSE(refit)) rlang::abort("`refit` must be TRUE or FALSE.")
  # The two models of the conditional reference cannot be fitted to a few persons
  if (!is_whole(n_sim, 1000)) rlang::abort("`n_sim` must be a single whole number of at least 1000.")
  if (!is.null(seed) && !(is.numeric(seed) && is_whole(abs(seed), 0))) {
    rlang::abort("`seed` must be NULL or a single whole number.")
  }
  p_adjust <- match.arg(p_adjust, stats::p.adjust.methods)
  plan     <- match.arg(plan)
  .validate_cluster(plan, cluster)
  vmsg <- function(...) if (isTRUE(verbose)) message(...)

  # -- Model and data ----------------------------------------------------------
  if (is.null(info)) info <- model_info(fit)
  .item_fit_check_model(fit, info, fun = "person_fit", refit = refit)
  data   <- .item_fit_data(fit, info, fun = "person_fit")
  par    <- .person_fit_params(fit, info, data)
  if (!any(unlist(Map(function(p, y) .person_fit_answered_df(y, p$L), par, data)) > 0L)) {
    rlang::abort(paste0(
      "person_fit(): nobody can be tested, because the answers of every person leave no degree of ",
      "freedom. The test needs persons who answered more items than the number of factors that ",
      "these items measure."
    ))
  }
  rid    <- .fs_as_list(lavaan::lavInspect(fit, "case.idx"))
  n_rows <- vapply(data, nrow, 1L)
  if (!identical(unname(lengths(rid)), unname(n_rows))) {
    rlang::abort("lavInspect(fit, \"case.idx\") does not match the data of the model.")
  }
  if (refit) {
    spec <- .item_fit_refit_spec(fit, info)
    .item_fit_check_refit(fit, data, spec, fun = "person_fit")
  }
  if (length(info$ov_continuous)) .person_fit_check_values(data, info$ov_continuous)
  labels <- if (info$n_groups > 1L) info$group_labels
  n_sim  <- as.integer(n_sim)
  few    <- min(n_sim, .person_fit_refit$n_sim)               # for the rounds of fitting again

  if (!length(info$ov_ordinal)) {
    if (chosen) {
      vmsg("person_fit(): all indicators are continuous, so the p-values come from the chi-square ",
           "distribution; `reference` is not used.")
    }
    reference <- "chi-square"
    n_sim     <- few <- NA_integer_
    test_seed <- NULL
  } else {
    if (reference == "marginal" && any(vapply(data, anyNA, NA))) {
      rlang::abort(paste0(
        "person_fit(): `reference = \"marginal\"` cannot be used if answers are missing, because it ",
        "would compare persons with different numbers of answers. Use `reference = \"conditional\"`."
      ))
    }
    # One seed for all simulations of the call; drawing it advances the generator of the session
    test_seed <- if (is.null(seed)) sample.int(.Machine$integer.max, 1L) else seed
    if (plan == "auto" && is.null(workers) && .is_sequential_plan()) {
      workers <- .person_fit_workers(par, data, n_sim, refit)
    }
    reset_plan <- .set_future_plan(plan = plan, workers = workers, cluster = cluster)
    on.exit(reset_plan(), add = TRUE)
    vmsg("person_fit(): comparing with ", format(n_sim, big.mark = ",", scientific = FALSE),
         " simulated persons", if (length(labels)) " per group", "...")
  }

  # -- Tests -------------------------------------------------------------------
  test <- function(par, n) .person_fit_test(par, data, reference, n, test_seed, labels)
  if (refit) {
    last   <- .person_fit_repeat(par, data, spec, info, test = function(par) test(par, few), say = vmsg)
    tested <- if (identical(few, n_sim)) last$tested else test(last$par, n_sim)
    rounds <- last$rounds
    warned <- c(last$warnings, tested$warnings)
  } else {
    tested <- test(par, n_sim)
    rounds <- .person_fit_no_rounds()
    warned <- tested$warnings
  }
  if (length(tested$unequal) && tested$unequal[2L] == 0) {
    rlang::warn(paste0(
      "person_fit(): with `reference = \"marginal\"`, persons who follow this model hardly ever have a ",
      "p-value up to 0.05. This happens if the items have too few different answer patterns. The test ",
      "needs a longer scale."
    ))
  } else if (length(tested$unequal)) {
    percent <- paste0(format(round(100 * tested$unequal, 1), nsmall = 1L, trim = TRUE), "%")
    rlang::warn(paste0(
      "person_fit(): `reference = \"marginal\"` does not treat persons equally for this model: depending ",
      "on their factor scores, between ", percent[1L], " and ", percent[2L], " of the persons who follow ",
      "the model have a p-value up to 0.05, instead of 5%. If possible, use `reference = \"conditional\"`, ",
      "unless you only preselect persons for a closer look. See `?person_fit`, section \"Which reference\"."
    ))
  }
  gid <- rep(seq_along(data), times = n_rows)
  if (reference != "chi-square" && p_adjust %in% c("holm", "bonferroni")) {
    # The smallest p-value, 1 / (n_sim + 1), times the number of tests
    tests <- max(tabulate(gid[!is.na(tested$p)], length(data)))
    if (tests / (n_sim + 1) >= 0.05) {
      number <- function(x) format(x, big.mark = ",", scientific = FALSE)
      rlang::warn(paste0(
        "person_fit(): with ", number(n_sim), " simulated persons and ", number(tests), " tested ones",
        if (length(labels)) " in a group", ", no p-value corrected by the method \"", p_adjust,
        "\" can be below 0.05. Use `n_sim` of at least ", number(20 * tests), "."
      ))
    }
  }
  if (length(warned)) {
    rlang::warn(paste0(
      "person_fit(): the p-values may be less accurate, because mgcv gave warnings when the distances ",
      "were standardized: ", paste(unique(warned), collapse = "; ")
    ))
  }

  # -- Table -------------------------------------------------------------------
  out <- tibble::tibble(
    .rid       = as.integer(unlist(rid, use.names = FALSE)),
    .gid       = gid,
    .group     = if (length(labels)) labels[gid] else NA_character_,
    n_items    = as.integer(unlist(lapply(data, function(y) rowSums(!is.na(y))), use.names = FALSE)),
    d2         = unname(tested$d2),
    df         = as.integer(tested$df),
    p_value    = unname(tested$p),
    p_adjusted = .p_adjust_by_group(unname(tested$p), gid, p_adjust)
  )
  if (refit) out$removed <- last$removed
  out <- out[order(out$.rid), ]
  attr(out, "lavdiag_person_fit_meta") <- list(
    reference = reference,
    n_sim     = n_sim,
    p_adjust  = p_adjust,
    seed      = seed,
    rounds    = rounds
  )
  # Data of person_fit_plot(). Attributes survive `[` and dplyr::filter()
  attr(out, "lavdiag_person_fit_model") <- list(
    par     = if (refit) last$par else par,
    data    = data,
    rid     = unname(rid),
    levels  = .ordinal_levels(fit, info),
    extreme = tested$extreme
  )
  out
}
