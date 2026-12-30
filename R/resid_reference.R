#' Reference values for residual correlations under a correct model
#'
#' Compares the residual correlations of a fitted model (Bentler type, see
#' [resid_cor()]) with those that a correct model produces by sampling error
#' alone. The result is a table with the numbers that [hopper_plot()] or
#' [resid_qq()] draws as a reference band, and the p-value of a joint test. For the largest
#' residuals it also has the p-value of the largest one alone.
#'
#' The argument `plot` selects one of two tables:
#'
#' * `plot = "hopper"` (the default) is about the largest absolute residual
#'   correlations, as in [hopper_plot()]. For each rank (largest, second largest,
#'   ...) the table gives the observed value, the median and a pointwise and a
#'   simultaneous upper limit under a correct model, the p-value of a joint
#'   test of all ranks shown and the p-value of the largest residual alone.
#' * `plot = "qq"` is about the ordered z-statistics of all residual
#'   correlations, as in [resid_qq()]. For each point of the Q-Q plot the table
#'   gives its coordinates and the median under a correct model, for the lowest and
#'   the highest 10% of the points also the limits, and the p-value of a joint test
#'   of these points.
#'
#' @section What the reference is:
#' Even a correct model leaves residuals, and the largest of many is large by
#' selection. The question is how large it would be by chance. Under the
#' hypothesis that the model is correct, the residual correlations are
#' asymptotically normal with mean zero and a covariance matrix that follows
#' from the model, the estimator and the covariance matrix of the sample moments
#' (Maydeu-Olivares & Shi, 2017, Eq. 6 and 8, p. 25, who call residuals of the
#' Bentler type standardized residual covariances). The function draws `n_draws`
#' vectors of residual correlations from that distribution. For
#' `plot = "hopper"` it orders the absolute values of each vector within each
#' group like the observed ones; for `plot = "qq"` see *Reference for the Q-Q
#' plot*. The model is not refitted.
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
#' How the estimates follow the sample moments also enters the covariance matrix of
#' the residuals. For ML this part contains an information matrix, which
#' `information` selects; see *Information matrix*.
#'
#' @section Reference for the Q-Q plot:
#' With `plot = "qq"`, each simulated vector of residual correlations is divided by
#' standard errors, as the z-statistics in [resid_qq()] are, and ordered within
#' each group. The mean of the group is subtracted from the observed and from each
#' simulated vector, and the lowest 10% and the highest 10% of the points are
#' compared with two-sided simultaneous limits. The table holds the numbers that
#' `resid_qq()` draws for the same arguments and the same `seed`. Its help page
#' describes the test (*Reference band*), its interpretation (*How to read the
#' band*) and its error rates and power (*Evidence and limits*).
#'
#' On this page, the sections *Limits and p-value*, *How to read the reference* and
#' *Evidence and limits* are about `plot = "hopper"` only. The other sections hold
#' for both tables, unless they say otherwise.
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
#' `p_largest` is the p-value of a second test, that of the largest residual alone. It
#' uses the same simulated values, but only rank 1. It does not depend on `n_max` and
#' equals the `p_value` of `resid_reference(n_max = 1)` with the same `seed`.
#'
#' The simultaneous limit belongs to `p_value`, not to `p_largest`. The two tests can
#' disagree: `p_largest` can be small although no point is above the limit, and a point
#' can be above the limit although `p_largest` is large. In a single-group model, the limit
#' that belongs to `p_largest` is `pointwise` at rank 1 (up to one of the simulated values).
#'
#' In a multi-group model the residuals of all groups are drawn together,
#' because equality constraints across groups make them dependent. The
#' simultaneous limit and both p-values are joint over all groups: each p-value is one
#' test for the model, not one per group. `p_largest` is then about the largest residual
#' of every group.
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
#' * **Two p-values.** The main one is that of the envelope test of all residuals shown
#'   (`p_value`), because it agrees with the band. The test of the largest residual alone
#'   (`p_largest`) has more power if a single pair is misspecified, and less if the misfit is
#'   spread over many pairs. Choose one of the two before you look at the results, or compare
#'   both with half of the significance level (0.025 each instead of 0.05). In simulations,
#'   reporting whichever was significant rejected up to 8.6% of the correct models at the 5%
#'   level (see *Evidence and limits* in [resid_reference()]).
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
#' **Envelope or largest residual?** A later study (`dev/simulations/hopper-power`)
#' compared the two tests for models with one factor (10 indicators) and three factors (9 or
#' 30 indicators), with the robust reference and the 15 largest residuals. The data were
#' normal, heavy-tailed or ordinal (four categories). There were 200, 500 and 1000 cases for
#' the correct models and 500 cases for the misspecified ones.
#'
#' * **Correct models:** both tests kept the level of 5%. With normal and ordinal data each
#'   rejected 3 to 5% of the correct models. With heavy tails both were conservative, most of
#'   all with 30 indicators and small samples: the largest residual rejected 0.4 to 4.6%, the
#'   envelope 0 to 3.2%.
#' * **One omitted residual covariance:** the largest residual had more power. It detected the
#'   misfit in 43 to 51% of the samples with normal data, the envelope in 30 to 38%; with
#'   ordinal data 26 to 29% against 19 to 21%.
#' * **Misfit spread over many pairs:** the envelope had more power. For omitted cross-loadings
#'   and for a method factor of half of the items it detected the misfit in 36 to 59% of the
#'   samples with normal data, the largest residual in 16 to 34%; with ordinal data 31 to 36%
#'   against 13 to 17%. The difference was smaller for an omitted factor in the model with 10
#'   indicators (53% against 44% with normal data). For a method factor of only three items,
#'   the largest residual was as good or better.
#' * **Both missed an omitted factor in the model with 30 indicators:** they detected it in 4 to
#'   7% of the samples with normal and ordinal data. With normal data, the standardized
#'   residuals (some `p_adjusted` of [resid_cor()] below 0.05) showed it in 81% and the
#'   chi-square test in 95%. Look at them as well.
#' * **Little power with heavy tails:** neither test detected any of these misspecifications in
#'   more than 15% of the samples.
#' * **Using both p-values:** rejecting a model if either test was significant at the 5% level
#'   rejected up to 8.6% of the correct models; with 2.5% for each test, less than 5%.
#'
#' Samples of fewer than 200 cases, multi-group models and values of `n_max` other than 1, 5
#' and 15 were not studied. The later study has one size of each kind of misfit, chosen so that
#' the tests could differ, so its rates are not what to expect in practice. The studies listed
#' first, except the smaller one, used an envelope based on the most extreme rank of each
#' curve, which the extreme rank length refines by breaking ties.
#'
#' The results listed above for complete data hold for the default
#' `information = "expected"`; those of the smaller study and for incomplete data were
#' obtained with `information = "observed"`. The next section compares the two.
#'
#' @section Information matrix:
#' For ML, the covariance matrix of the residuals contains the information matrix of
#' the saturated model, evaluated at the fitted model. `information` selects its type
#' for `reference = "robust"`; `"normal"` always uses the expected one.
#'
#' * `"expected"` (the default) depends on the fitted model only. It is used for every
#'   ML fit, whatever information matrix the fit itself uses.
#' * `"observed"` also depends on the sample moments. lavaan uses it for
#'   `estimator = "MLR"` and for `missing = "ml"`, and the standard errors of the
#'   residuals from [lavaan::lavResiduals()] and [resid_cor()] for these fits are based
#'   on it.
#'
#' The argument does not change the residuals, nor the standard errors and
#' z-statistics that lavaan, [resid_cor()] and [resid_qq()] report. For the
#' least-squares estimators (WLSMV and others) it has no effect, because the weight
#' matrix of the fit function takes the place of the information matrix.
#'
#' The rejection rates in this section are for `plot = "hopper"`; those for the Q-Q
#' plot are in *Information matrix and missing values* of [resid_qq()].
#'
#' **Why the expected information is the default.** In simulations the limits with the
#' observed information were higher, so that the test rejected fewer correct models and
#' had less power. The study (`dev/simulations/resid-qq-envelope` of the source
#' repository) used `estimator = "MLR"`, the 15 largest residuals and a nominal level
#' of 5%. Percentage of correct models rejected, complete data, samples of 200, 500
#' and 1000 cases:
#'
#' | Indicators | Data | `"expected"` | `"observed"` |
#' |---|---|---|---|
#' | 9 | normal | 4.1, 5.1, 5.2 | 2.7, 4.3, 4.8 |
#' | 9 | heavy-tailed | 2.2, 2.0, 3.3 | 0.3, 1.4, 2.4 |
#' | 30 | normal | 2.0, 7.0, 2.3 | 0.0, 3.3, 1.7 |
#' | 30 | heavy-tailed | 0.0, 0.3, 1.0 | 0.0, 0.0, 0.7 |
#'
#' With 30 indicators there were only 300 samples per value (Monte Carlo standard
#' error of a rate of 5%: 1.3 percentage points; with 9 indicators 0.7).
#'
#' **With missing values, the expected information needs an additional assumption:**
#' they must be missing completely at random (MCAR; Savalei & Rosseel, 2022, p. 168).
#' If whether a value is missing depends on the values of the variables, a correct
#' model can exceed the limits more often than the nominal level. The function
#' therefore warns when it uses the expected information for a model fitted with
#' `missing = "ml"` to data with missing values, and the result should be compared with
#' `information = "observed"`. In the same study with
#' normal data and 300 cases, the test rejected with the expected information 5.8%
#' (9 indicators) and 4.0% (30 indicators) of the correct models when 13% of the values
#' were missing completely at random, and with the observed information 4.7% and 2.5%.
#' When 18% of the values were missing depending on an observed variable, the rates were
#' 5.9% and 6.5% against 3.7% and 2.0%. This is one mechanism with one amount of missing
#' values; it does not show how far the rate can rise with others.
#'
#' For some models with missing values, such as three uncorrelated factors with three
#' indicators each, no reference is available with the expected information. The
#' function then stops and names the alternative, `information = "observed"`.
#'
#' @section Normal-theory reference:
#' **Use `reference = "normal"` only for continuous indicators that are close to
#' multivariate normal.** With missing values, it is valid only if they are also
#' missing completely at random, and the function warns. Its limits are far too low
#' when the data have heavy tails: in the simulations described above, the
#' simultaneous test then rejected 84 to 100% of the correct models (complete data,
#' nominal level 5%). It is the only choice for a model fitted to summary statistics
#' (a covariance matrix), because the robust reference needs the raw data. In that
#' case normality cannot be checked either, so interpret the result with caution.
#'
#' With `plot = "qq"`, `"normal"` is available for fewer fits: it is an error with
#' missing values, robust standard errors or the observed information matrix, because it
#' does not match the z-statistics of these fits (*Normal-theory reference* in
#' [resid_qq()]). The rejection rates in this section are for `plot = "hopper"`.
#'
#' This is classical normal theory: the covariance matrix of the sample moments is
#' the inverse of the expected information matrix of the saturated model,
#' evaluated at the fitted model; `information = "observed"` is an error. It does not
#' depend on the options `se` and
#' `information` of the fit or on the choice of a robust ML estimator, so that
#' `estimator = "MLR"` and `"ML"` have the same normal-theory reference. For fits
#' with the observed information (`estimator = "MLR"`, `missing = "ml"`) it
#' therefore differs from `lavaan::lavResiduals(h1_acov = "structured")`, which
#' uses the information matrix of the fit. The inverse of the observed matrix is
#' not a covariance matrix for some models that fit poorly, and in the smaller
#' study it made the limits too high (2.3 to 2.6% of the correct models rejected
#' instead of 5%; the expected matrix: 4.6% with complete data).
#'
#' **With missing values, prefer `reference = "robust"`, and compare it with
#' `information = "observed"`.** The expected information is valid only for values
#' missing completely at random (Savalei & Rosseel, 2022, p. 168). If they are missing
#' at random, but not completely, the test can reject a correct model too often: in the
#' smaller study 9.3% of the correct models, against 5.7% with values missing
#' completely at random. In the study of *Information matrix* it was 9.8% against 6.4%
#' with 9 indicators and 15.8% against 6.8% with 30.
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
#' `reference = "normal"` is available for continuous indicators and ML only, and with
#' `plot = "qq"` not for all of these fits (see *Normal-theory reference*).
#' Everything else is an error, not a silent approximation; among others models
#' with zero degrees of freedom, other estimators, multilevel models,
#' exploratory factor models, composites (`<~`), inequality constraints or bounds
#' on parameters, `conditional.x = TRUE`, bootstrap standard errors, robust
#' full-information ML with `information = "expected"` as an option of the fit itself,
#' and models fitted with `lavaan::sam()` or blavaan. The computation is also checked at run
#' time against the standard errors of [lavaan::lavResiduals()] (except for large
#' models where this would take long), and a difference is an error. lavaan reports
#' them only for the type of information that the fit uses, so for another
#' `information` the check covers all parts of the computation except this matrix.
#'
#' @section Practical notes:
#' * With `plot = "hopper"`, `p_value` is about the `n_max` largest residuals of each
#'   group and changes with `n_max`, so choose `n_max` before you look at the results.
#'   `p_largest` does not depend on it. With `plot = "qq"`, `n_max` is not used.
#' * The limits carry Monte Carlo error. Set `seed` for a reproducible result; for
#'   more precise limits increase `n_draws`. For the single-group model of the example
#'   and `plot = "hopper"`, the standard deviation of the simultaneous limits over 200
#'   runs was on average 1.8% of their size with 2000 draws, 1.1% with 5000, 0.8% with
#'   10000 (the default) and 0.5% with 20000. On the computer of this measurement, a call
#'   took 0.16, 0.17, 0.20 and 0.29 seconds; for a model with 30 indicators it took 1.7,
#'   2.1, 2.5 and 3.4 seconds. For `plot = "qq"` see *Reference band* in [resid_qq()].
#' * Residual correlations without sampling variance are shown as zero, for
#'   `plot = "hopper"` also with limits of zero. The model reproduces these sample
#'   correlations by construction, for example those of a pair with a free residual
#'   covariance under DWLS (WLSMV), or of two fixed exogenous covariates.
#' * In timings of a model with 30 indicators, a considerable part of the computing time
#'   was spent in [lavaan::lavResiduals()], and a larger part with missing values
#'   (`missing = "ml"`), where a call took many times longer than with complete data.
#'   `n_draws` does not affect this part.
#'
#' @param fit A fitted `lavaan` object. See *Supported models*.
#' @param n_max Single whole number, at least 1 (default 15); the number of
#'   residual correlations, counted from the largest, that are compared in each
#'   group. If a group has fewer pairs of variables, all are used. Not used with
#'   `plot = "qq"`.
#' @param reference `"robust"` (default) or `"normal"`; how the distribution of
#'   the residual correlations under a correct model is obtained. `"normal"` is
#'   valid for normal continuous data only and, with missing values, only if they
#'   are missing completely at random. With `plot = "qq"` it is an error for fits with
#'   missing values, robust standard errors or the observed information matrix. See
#'   *What the reference is* and *Normal-theory reference*.
#' @param level Single number between 0 and 1 (default 0.95); the coverage of the
#'   limits, which are one-sided with `plot = "hopper"` and two-sided with
#'   `plot = "qq"`. The simultaneous limits correspond to a test at the level
#'   `1 - level`.
#' @param n_draws Single whole number (default 10000); the number of simulated
#'   vectors of residual correlations. At least `1 / (1 - level) - 1`, i.e. 19 for
#'   `level = 0.95`; use thousands.
#' @param seed `NULL` (default) or a single whole number. `NULL` uses the current
#'   state of R's random number generator. With a number, the draws are made with
#'   `withr::with_seed(seed, ...)`: they are reproducible and the random number
#'   generator of the session is left as it was.
#' @param information `"expected"` (default) or `"observed"`; the type of information
#'   matrix that `reference = "robust"` uses for ML fits. It matters most for small
#'   samples and many indicators. With missing values, `"expected"` assumes that they
#'   are missing completely at random, and the function warns. No effect for the
#'   least-squares estimators (e.g. WLSMV); `"observed"` is an error with
#'   `reference = "normal"`. See *Information matrix*.
#' @param plot The plot whose reference is returned: `"hopper"` (default) for the
#'   largest absolute residual correlations, as in [hopper_plot()], or `"qq"` for the
#'   ordered z-statistics, as in [resid_qq()]. The two tables have different columns;
#'   see *Value*.
#'
#' @return
#' A tibble. For multi-group models its first column is `group` (character), the
#' group label as in [resid_cor()], and the rows are sorted by group in the order
#' of the fit. The other columns depend on `plot`.
#'
#' **`plot = "hopper"`:** one row per rank (and group), with the columns, in this
#' order:
#'
#' * `rank` (integer): 1 for the largest absolute residual correlation of the
#'   group, 2 for the second largest, and so on;
#' * `pair` (character): the pair of variables with the observed value at this
#'   rank, labeled as in [resid_cor()];
#' * `abs_cor`: the observed absolute residual correlation;
#' * `median`: the median of the simulated values at this rank;
#' * `pointwise`: the pointwise upper limit;
#' * `simultaneous`: the simultaneous upper limit;
#' * `p_value`: the p-value of the simultaneous test over all rows of the table;
#'   the same value in every row;
#' * `p_largest`: the p-value of the test of the largest residual alone, in a multi-group
#'   model of the largest residuals of all groups together; the same value in every row.
#'
#' The limits belong to the rank, not to the pair in the same row: they say how
#' large, for example, the third largest of all residuals would be, whichever
#' pair it comes from.
#'
#' **`plot = "qq"`:** one row per point of the Q-Q plot, from the lowest to the
#' highest z-statistic (of each group), with the columns, in this order:
#'
#' * `pair` (character): the pair of variables, labeled as in [resid_cor()];
#' * `z`: the observed z-statistic, the vertical coordinate of the point;
#' * `expected`: the quantile of the standard normal distribution for this
#'   position, the horizontal coordinate of the point;
#' * `median`: the median of the simulated values at this position, for all points;
#' * `tail` (character): `"lower"` or `"upper"` for the points that the test compares,
#'   `NA` for all others;
#' * `lower`, `upper`: the simultaneous limits; `NA` where `tail` is `NA`, because
#'   these points are not tested;
#' * `p_value`: the p-value of the joint test of all compared points of all groups;
#'   the same value in every row.
#'
#' Median and limits are shifted to the mean of the observed z-statistics of the
#' group, as in the plot, so that they can be compared with `z`. They belong to the
#' position, not to the pair in the same row.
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
#' @seealso [hopper_plot()] and [resid_qq()] for the plots, [resid_cor()] for all
#'   residual correlations with their standard errors.
#'
#' @examples
#' HS.model <- '
#'   visual  =~ x1 + x2 + x3
#'   textual =~ x4 + x5 + x6
#'   speed   =~ x7 + x8 + x9
#' '
#' fit <- lavaan::cfa(HS.model, data = lavaan::HolzingerSwineford1939)
#'
#' # n_draws = 2000 keeps the example fast; the default is 10000
#' ref <- resid_reference(fit, n_draws = 2000, seed = 1)
#' ref
#'
#' # Ranks above the simultaneous limit. The limit belongs to the rank, not to the
#' # pair: if many residuals are inflated, all ranks can exceed it
#' ref[ref$abs_cor > ref$simultaneous, c("rank", "abs_cor", "simultaneous")]
#'
#' # To judge single pairs, use their z-statistics, corrected for multiple testing
#' res <- resid_cor(fit)
#' res$p_holm <- stats::p.adjust(2 * stats::pnorm(-abs(res$z)), method = "holm")
#' head(res[order(-res$abs_cor), c("pair", "cor", "z", "p_holm")])
#'
#' # To judge the size of the residuals, add a guide line at 0.10 to the plot
#' hopper_plot(fit, reference = "robust", cutoff = 0.10, n_draws = 2000, seed = 1)
#'
#' # Several groups: one joint test for the residuals of both schools
#' fit_mg <- lavaan::cfa(HS.model, data = lavaan::HolzingerSwineford1939,
#'                       group = "school")
#' resid_reference(fit_mg, n_max = 5, n_draws = 2000, seed = 1)
#'
#' # The numbers that resid_qq(fit, reference = "robust", n_draws = 2000, seed = 1)
#' # draws; the limits are for the lowest and the highest 10% of the points
#' ref_qq <- resid_reference(fit, n_draws = 2000, seed = 1, plot = "qq")
#' ref_qq
#' ref_qq[!is.na(ref_qq$tail), c("pair", "z", "tail", "lower", "upper")]
#'
#' @export
resid_reference <- function(fit,
                            n_max       = 15,
                            reference   = c("robust", "normal"),
                            level       = 0.95,
                            n_draws     = 10000,
                            seed        = NULL,
                            information = c("expected", "observed"),
                            plot        = c("hopper", "qq")) {
  .assert_lavaan_fit(fit)
  reference   <- match.arg(reference)
  information <- match.arg(information)
  plot        <- match.arg(plot)

  if (plot == "qq") {
    ref <- .resid_qq_reference(
      fit,
      reference   = reference,
      level       = level,
      n_draws     = n_draws,
      seed        = seed,
      information = information,
      fun         = "resid_reference"
    )
    cols <- c("pair", "z", "expected", "median", "tail", "lower", "upper", "p_value")
  } else {
    ref <- .hopper_reference(
      fit,
      n_max       = n_max,
      reference   = reference,
      level       = level,
      n_draws     = n_draws,
      seed        = seed,
      information = information,
      fun         = "resid_reference"
    )
    cols <- c("rank", "pair", "abs_cor", "median", "pointwise", "simultaneous", "p_value",
              "p_largest")
  }
  ref[c(if (!.is_single_group(fit)) "group", cols)]
}
