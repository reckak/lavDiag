#' Reference values for the largest residual correlations
#'
#' Compares the largest absolute residual correlations of a fitted model
#' (Bentler type, see [resid_cor()]) with the values that a correct model
#' produces by sampling error alone. For each rank (largest, second largest,
#' ...) the table gives the observed value, the median and a pointwise and a
#' simultaneous upper limit under a correct model, and the p-value of a joint
#' test of all ranks shown. [hopper_plot()] draws the same numbers as a
#' reference band.
#'
#' @section What the reference is:
#' Even a correct model leaves residuals, and the largest of many is large by
#' selection. The question is how large it would be by chance. Under the
#' hypothesis that the model is correct, the residual correlations are
#' asymptotically normal with mean zero and a covariance matrix that follows
#' from the model, the estimator and the covariance matrix of the sample moments
#' (Maydeu-Olivares & Shi, 2017, Eq. 6 and 8, p. 25, who call residuals of the
#' Bentler type standardized residual covariances). The function draws `n_draws`
#' vectors of residual correlations from that distribution and orders the
#' absolute values of each vector within each group like the observed ones. The
#' model is not refitted.
#'
#' The two references differ in the covariance matrix of the sample moments:
#'
#' * `"robust"` (the default) estimates it from the data. It does not assume
#'   that continuous indicators are normal, and it covers ordinal and incomplete
#'   data. It needs the raw data.
#' * `"normal"` derives it from the fitted model under the assumption that the
#'   indicators are multivariate normal and, if values are missing, that they are
#'   missing completely at random. See *Normal-theory reference* before you use
#'   it.
#'
#' @section Limits and p-value:
#' Only large absolute residuals speak against the model, so both limits are
#' one-sided upper limits:
#'
#' * `pointwise` is the `level` quantile of the simulated values at each rank. It
#'   holds for one rank at a time. Over several ranks, a correct model exceeds it
#'   somewhere with a probability of more than `1 - level`.
#' * `simultaneous` holds for all ranks at once. It is the upper limit of a
#'   global envelope test with the extreme rank length ordering (Myllymäki et
#'   al., 2017, Section 6.1; Myllymäki & Mrkvička, 2024, Appendix A.2), in which
#'   the observed curve is one of the `n_draws + 1` curves that are ordered from
#'   the most to the least extreme.
#'
#' `p_value` is the p-value of this test: the share of the `n_draws + 1` curves
#' that are at least as extreme as the observed one, so it is never smaller than
#' `1 / (n_draws + 1)`. The limit and the p-value always agree: the observed
#' curve exceeds `simultaneous` at some rank exactly when
#' `p_value <= 1 - level` (up to ties; Myllymäki & Mrkvička, 2024, Definition
#' 2.1).
#'
#' In a multi-group model the residuals of all groups are drawn together,
#' because equality constraints across groups make them dependent. The
#' simultaneous limit and the p-value are joint over all groups: there is one
#' test for the model, not one per group.
#'
#' @section How to read the reference:
#' This is a test of exact fit, the hypothesis that the model holds exactly in
#' the population.
#'
#' * **A point above the simultaneous limit** is, with the robust reference, a
#'   reliable sign that the largest residuals are larger than a correct model would
#'   produce. It does not say that the misfit matters: like the chi-square test,
#'   the comparison detects any small misspecification if the sample is large
#'   enough (Saris et al., 2009, p. 565). Nor does it name the misspecified
#'   parameter, because an error in one part of a model distorts the estimates in
#'   other parts (Kline, 2023, p. 173).
#' * **All points below the limit** is weak evidence of fit. Whether a
#'   misspecification is detected depends on the sample size and on features of the
#'   model that have nothing to do with the misspecification (Saris et al., 2009,
#'   p. 569), and power can be low (see *Evidence and limits* in
#'   [resid_reference()]), especially for large models and for non-normal
#'   continuous data, where the robust limits are too high. A residual below the
#'   limit is not thereby small: in a small sample the limits themselves are
#'   large.
#' * **Look at the size of the residuals as well.** A rule of thumb is that
#'   absolute residual correlations above 0.10 may signal appreciable
#'   disagreement between model and data; Kline (2023, p. 119) considers it
#'   reasonable for continuous variables. `hopper_plot(cutoff = 0.10)` draws a
#'   line at this value.
#'
#' @section Evidence and limits:
#' The method was chosen after simulation studies, documented in
#' `dev/simulations/hopper-reference` of the source repository
#' (<https://github.com/reckak/lavDiag>). They covered three-factor models with
#' 9 and 30 indicators, samples of 200, 500 and 1000 cases, the 15 largest
#' residuals and a nominal level of 5%. The data were normal, heavy-tailed,
#' skewed or ordinal (four categories); incomplete normal and heavy-tailed data
#' were studied with 9 indicators.
#'
#' * **Correct models, `"robust"`:** the simultaneous test never rejected more
#'   often than the nominal level beyond Monte Carlo error. With normal and
#'   ordinal data it rejected 2.4 to 6.0% of the correct models.
#' * **Conservative for non-normal continuous data:** there it rejected 1.6 to
#'   4.1% of the correct models with 9 indicators and only 0 to 2.7% with 30.
#'   With 30 indicators the upper limit of the largest residual was 6 to 27% too
#'   high, while the median was accurate to about 5%.
#' * **Power is low in large models:** one omitted residual covariance of 0.10
#'   between standardized indicators was detected in samples of 500 with a
#'   probability of 0.34 (9 indicators) and 0.14 (30 indicators) for normal data,
#'   and of 0.01 to 0.10 for non-normal data with 30 indicators. No choice of
#'   limits would help much: a test with the exact null distribution reached 0.05
#'   to 0.18 with 30 indicators.
#'
#' A smaller study with normal data (300 cases, nine indicators, models fitted with
#' `estimator = "MLR"` or `missing = "ml"`) gave rejection rates of 3.5 to 3.8% for
#' the robust reference; its results for the other reference are in the next
#' section.
#'
#' Smaller samples, other values of `n_max`, multi-group models and other factor
#' structures were not studied, and power was studied for very few kinds of
#' misfit. All but the smaller study used an envelope based on the most extreme
#' rank of each curve, which the extreme rank length refines by breaking ties.
#'
#' @section Normal-theory reference:
#' **Use `reference = "normal"` only for continuous indicators that are close to
#' multivariate normal.** With missing values, it is valid only if they are also
#' missing completely at random. Its limits are far too low when the data have
#' heavy tails: in the simulations described above, the simultaneous test then
#' rejected 84 to 100% of the correct models (complete data, nominal level 5%). It
#' is the only choice for a model fitted to summary statistics (a covariance
#' matrix), because the robust reference needs the raw data. In that case
#' normality cannot be checked either, so interpret the result with caution.
#'
#' This is classical normal theory: the covariance matrix of the sample moments is
#' the inverse of the expected information matrix of the saturated model,
#' evaluated at the fitted model. It does not depend on the options `se` and
#' `information` of the fit or on the choice of a robust ML estimator, so that
#' `estimator = "MLR"` and `"ML"` have the same normal-theory reference. For fits
#' with the observed information (`estimator = "MLR"`, `missing = "ml"`) it
#' therefore differs from `lavaan::lavResiduals(h1_acov = "structured")`, which
#' uses the information matrix of the fit. The inverse of the observed matrix is
#' not a covariance matrix for some models that fit poorly, and in the smaller
#' study it made the limits too high (2.3 to 2.6% of the correct models rejected
#' instead of 5%; the expected matrix: 4.6% with complete data).
#'
#' **With missing values, prefer `reference = "robust"`.** The expected information is
#' valid only for values missing completely at random (Savalei & Rosseel, 2022,
#' p. 168). If they are missing at random, but not completely, the test can reject
#' a correct model too often: in the smaller study 9.3% of the correct models,
#' against 5.7% with values missing completely at random. For some models with
#' missing values, such as three uncorrelated factors with three indicators each,
#' the normal-theory reference is not available and the function stops.
#'
#' @section Supported models:
#' * the estimators ML (including MLM, MLMV and MLR, and full-information ML with
#'   `missing = "ml"` or `"ml.x"`), DWLS (WLSMV), ULS (ULSMV) and WLS;
#' * continuous, ordinal and mixed indicators, one or more groups, the `"delta"`
#'   and the `"theta"` parameterization;
#' * linear and nonlinear equality constraints, `likelihood = "normal"` and
#'   `"wishart"`;
#' * fixed exogenous covariates (`fixed.x = TRUE`) in models without categorical
#'   indicators;
#' * sampling weights and clustered data, with `reference = "robust"` only.
#'
#' `reference = "normal"` is available for continuous indicators and ML only.
#' Everything else is an error, not a silent approximation; among others models
#' with zero degrees of freedom, other estimators, multilevel models,
#' exploratory factor models, composites (`<~`), inequality constraints or bounds
#' on parameters, `conditional.x = TRUE`, bootstrap standard errors, and models
#' fitted with `lavaan::sam()` or blavaan. The computation is also checked at run
#' time against the standard errors of [lavaan::lavResiduals()] (except for large
#' models where this would take long), and a difference is an error.
#'
#' @section Practical notes:
#' * `p_value` is about the `n_max` largest residuals of each group and changes
#'   with `n_max`. With `n_max = 1` in a single-group model it is the test of the
#'   largest residual alone. Choose `n_max` before you look at the results.
#' * The limits carry Monte Carlo error. Set `seed` for a reproducible result; for
#'   more precise limits increase `n_draws`. For the single-group model of the
#'   example, the standard deviation of the simultaneous limits over repeated runs
#'   was about 2% of their size with 2000 draws, 1% with 5000 (the default) and
#'   0.5% with 20000.
#' * Residual correlations without sampling variance are shown as zero with limits
#'   of zero. The model reproduces these sample correlations by construction, for
#'   example those of a pair with a free residual covariance under DWLS (WLSMV),
#'   or of two fixed exogenous covariates.
#' * For large models, most of the computing time is spent in
#'   [lavaan::lavResiduals()]; `n_draws` matters less.
#'
#' @param fit A fitted `lavaan` object. See *Supported models*.
#' @param n_max Single whole number, at least 1 (default 15); the number of
#'   residual correlations, counted from the largest, that are compared in each
#'   group. If a group has fewer pairs of variables, all are used.
#' @param reference `"robust"` (default) or `"normal"`; how the distribution of
#'   the residual correlations under a correct model is obtained. `"normal"` is
#'   valid for normal continuous data only and, with missing values, only if they
#'   are missing completely at random (prefer `"robust"` then). See *What the
#'   reference is* and *Normal-theory reference*.
#' @param level Single number between 0 and 1 (default 0.95); the coverage of the
#'   one-sided limits. The simultaneous limit corresponds to a test at the level
#'   `1 - level`.
#' @param n_draws Single whole number (default 5000); the number of simulated
#'   vectors of residual correlations. At least `1 / (1 - level) - 1`, i.e. 19 for
#'   `level = 0.95`; use thousands.
#' @param seed `NULL` (default) or a single whole number. `NULL` uses the current
#'   state of R's random number generator. With a number, the draws are made with
#'   `withr::with_seed(seed, ...)`: they are reproducible and the random number
#'   generator of the session is left as it was.
#'
#' @return
#' A tibble with one row per rank, for multi-group models one row per group and
#' rank, sorted by group (in the order of the fit) and rank. The columns, in this
#' order:
#'
#' * `group` (character; multi-group models only): group label, as in
#'   [resid_cor()];
#' * `rank` (integer): 1 for the largest absolute residual correlation of the
#'   group, 2 for the second largest, and so on;
#' * `pair` (character): the pair of variables with the observed value at this
#'   rank, labeled as in [resid_cor()];
#' * `abs_cor`: the observed absolute residual correlation;
#' * `median`: the median of the simulated values at this rank;
#' * `pointwise`: the pointwise upper limit;
#' * `simultaneous`: the simultaneous upper limit;
#' * `p_value`: the p-value of the simultaneous test over all rows of the table;
#'   the same value in every row.
#'
#' The limits belong to the rank, not to the pair in the same row: they say how
#' large, for example, the third largest of all residuals would be, whichever
#' pair it comes from.
#'
#' @references
#' Kline, R. B. (2023). *Principles and practice of structural equation modeling*
#' (5th ed.). Guilford Press.
#'
#' Maydeu-Olivares, A., & Shi, D. (2017). Effect sizes of model misfit in
#' structural equation models: Standardized residual covariances and residual
#' correlations. *Methodology, 13*(Supplement), 23-30.
#' \doi{10.1027/1614-2241/a000129}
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
#' @seealso [hopper_plot()] for the plot, [resid_cor()] for all residual
#'   correlations with their standard errors.
#'
#' @examples
#' HS.model <- '
#'   visual  =~ x1 + x2 + x3
#'   textual =~ x4 + x5 + x6
#'   speed   =~ x7 + x8 + x9
#' '
#' fit <- lavaan::cfa(HS.model, data = lavaan::HolzingerSwineford1939)
#'
#' # n_draws = 2000 keeps the example fast; the default is 5000
#' ref <- resid_reference(fit, n_draws = 2000, seed = 1)
#' ref
#'
#' # Pairs above the simultaneous limit
#' ref[ref$abs_cor > ref$simultaneous, c("rank", "pair", "abs_cor", "simultaneous")]
#'
#' # Several groups: one joint test for the residuals of both schools
#' fit_mg <- lavaan::cfa(HS.model, data = lavaan::HolzingerSwineford1939,
#'                       group = "school")
#' resid_reference(fit_mg, n_max = 5, n_draws = 2000, seed = 1)
#'
#' @export
resid_reference <- function(fit,
                            n_max     = 15,
                            reference = c("robust", "normal"),
                            level     = 0.95,
                            n_draws   = 5000,
                            seed      = NULL) {
  .assert_lavaan_fit(fit)
  reference <- match.arg(reference)

  ref <- .hopper_reference(
    fit,
    n_max     = n_max,
    reference = reference,
    level     = level,
    n_draws   = n_draws,
    seed      = seed
  )
  cols <- c("rank", "pair", "abs_cor", "median", "pointwise", "simultaneous", "p_value")
  ref[c(if (!.is_single_group(fit)) "group", cols)]
}
