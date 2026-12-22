# Decision log

Decisions on statistical methods, defaults and exported interfaces of lavDiag:
what was decided, what else was considered, on which evidence, and by whom.
`dev/architecture.md` describes how the code works now; this file records why.
Developer material, not part of the built package (`dev/` is in
`.Rbuildignore`).

## How to use this file

- Record every decision on a method, a default or an exported interface here,
  in the pull request that makes it (rule in `AGENTS.md`).
- One entry per decision, with the fields used below. Entries are numbered in
  the order in which they were added. Never renumber or delete an entry: when a
  decision is replaced, add a new entry and mark the old one
  "Superseded by N".
- **Date**: the day the decision was made if that is recorded, otherwise the
  day the pull request that carries it was merged.
- **Evidence**: a tracked file (table, CSV, script, test) or a pull request.
  Quote only numbers that can be read there, and name the file.
- **Decided by**: the maintainer, or the implementer (with the maintainer
  informed in the pull request). "Not recorded" when the repository does not
  say.
- A question that is not settled goes to "Open questions" at the end, without
  an outcome. When it is decided, it becomes a numbered entry.

The log was started on 2026-12-22. Entries 1-12 were written on that day from
`NEWS.md`, `dev/architecture.md` and the pull requests they name; older
decisions are recorded only as far as the repository documents them. The
simulation studies cited as evidence are indexed in
`dev/simulations/README.md`.

## Parallel processing

### 1. Number of local workers and the default plan

- **Date:** 2026-12-12 (PR #20, fixes issue #16).
- **Decision:** The default number of local workers is
  `parallelly::availableCores(omit = 1)`. An explicit `workers` above
  `parallelly::availableCores()` is reduced to it with a warning.
  `parallel::detectCores()` is not used. `plan = "auto"` keeps a parallel plan
  that the user set with `future::plan()` and starts workers only when the
  current plan is sequential. A function sets its plan once, so at most one
  pool of workers runs at a time.
- **Alternatives:** the former default, `parallel::detectCores() - 1` workers.
  The pull request names the chosen design "C, parallelly, strict"; the other
  options are not recorded.
- **Evidence:** CRAN archived version 0.1.0 on 2026-05-15: the default started
  31 workers on a 32-core check machine where `MC_CORES=2` allows two (PR #20;
  `NEWS.md`, "Parallel processing"; `dev/development.md`, "CPU limits").
- **Decided by:** the maintainer.

## Ordinal indicators

### 2. Category probabilities follow the lavaan model under both parameterizations

- **Date:** 2026-12-12 (PR #21). Results changed.
- **Decision:** P(Y = c | eta) is computed from the threshold parameters,
  intercepts, loadings and the residual variance theta of y* in
  `lavInspect(fit, "est")`. Under `"delta"`, theta is derived as lavaan derives
  it. The delta-method standard errors include every parameter the prediction
  depends on.
- **Alternatives:** the former code: a residual SD of 1 under `"delta"`,
  thresholds from `lavInspect(fit, "th")` (standardized marginal thresholds),
  and the parameter covariances of the first group for every group.
- **Evidence:** the former code did not reproduce the observed category
  proportions (.368/.312/.321 against the observed .349/.356/.296 for x1 of
  `HolzingerSwineford1939` cut into three categories); expected scores changed
  by up to 0.15 in a single-group model and 0.46 with two groups (`NEWS.md`,
  "Bug fixes: ordinal indicators"). Formulas: `dev/architecture.md`, "Ordinal
  indicators". Tests: `test-ordinal.R`.
- **Decided by:** the maintainer approved the plan (PR #21).

### 3. Ordinal items keep the codes of the data

- **Date:** 2026-12-13 (PR #28). Results changed for items not coded 1, ..., K.
- **Decision:** observed values, E(Y) with its CI, residuals and all curves of
  an ordinal item are on the numeric codes of the data (for example 0, 1, 2).
  When the category labels are not numeric and strictly increasing, the values
  are 1, ..., K. `model_info()` returns them as `ov_ordinal_levels` and
  `ov_ordinal_scores`.
- **Alternatives:** lavaan's internal codes 1, ..., K for every item (the
  former behaviour). The pull request calls the chosen design "option A"; the
  other options are not recorded.
- **Evidence:** a fit to 0-based data and a fit to the same data plus 1 gave
  identical `augment()` output (PR #28). Description: `dev/architecture.md`,
  "Category values". Tests: `test-ordinal_codes.R`.
- **Decided by:** the maintainer (approved option A and suggested the two
  elements of `model_info()`).

## Factor scores

### 4. Cases without a finite ML factor score are re-scored with EBM

- **Date:** 2026-12-13 (PR #27, PR #30). Results changed.
- **Decision:** with `correct_extremes = TRUE` (the default), rows whose ML
  score is `NA` or infinite get the score of the fallback method. The default
  fallback method is `"EBM"`.
- **Alternatives:** leaving such rows `NA` (the former behaviour: they dropped
  out of `augment()`, of the GAMs of `item_data()` and of `item_plot()`); the
  former default `c("EMB", "EBM")`, whose first element is not a lavaan method.
- **Evidence:** 3 of 301 cases in the Holzinger-Swineford model with three
  categories, 15 of 500 and 229 of 2000 in simulated models (`NEWS.md`, last
  entry of "Bug fixes: ordinal indicators"); PR #27, PR #30.
- **Decided by:** the default `"EBM"`: the maintainer (PR #30). The
  re-scoring: not recorded.

### 5. `factor_scores()` replaces `lavPredict_parallel()`

- **Date:** 2026-12-13 (PR #32).
- **Decision:** one `lavaan::lavPredict()` call scores all cases; models with
  ordinal items are scored in parallel through lavaan's own `parallel`
  argument, by default only from 1000 distinct response patterns on (the
  threshold of lavaan's `parallel = "auto"`). The table has the same columns
  and column types for every model. What holds for the whole table is in the
  attribute `lavdiag_fs_meta`, not in columns. `lavPredict_parallel()` is a
  deprecated wrapper.
- **Alternatives:** the former scoring in chunks passed as `newdata` through
  `future`, with a layout that depended on the model and on the number of
  workers.
- **Evidence:** factor scores identical in 13 models (PR #32); 10-25% faster
  with the same number of workers on Windows (`NEWS.md`, "Factor scores"). The
  same change corrected the standard errors of continuous-only models, which
  had come from regression scores (`NEWS.md`, "Bug fixes: factor-score standard
  errors").
- **Decided by:** not recorded.

### 6. `extreme_rule = "se"` is the default, with `extreme_k = 4`

- **Date:** 2026-12-13 (PR #34). Results changed for models with ordinal
  indicators.
- **Decision:** a case is re-scored when the standard error of its ML score
  exceeds 4 model-implied standard deviations of the latent variable.
- **Alternatives:** `"mad"` (robust z-score of the scores, the former
  default), `"z_by_se"` and `"abs"`; all remain available.
- **Evidence:** a pattern with every ordinal indicator of a factor in an
  extreme category has no ML estimate. In the fixtures lavaan's standard error
  is 10-316 latent SDs for these patterns and at most 2.2 for all others, so 4
  lies in a wide gap. `"se"` flags exactly these patterns; `"mad"` found 110 of
  the 170 in `.fit_hs_ord()` (`dev/architecture.md`, "Why the default rule is
  `"se"`"; table in PR #34). Cost: 44 s instead of 28 s for 8000 distinct
  response patterns (`NEWS.md`, "Factor scores").
- **Decided by:** not recorded.

## Empirical item curves

### 7. Binary items and latent variables with few distinct scores

- **Date:** 2026-12-12 (PR #23).
- **Decision:** an item with two observed categories is fitted with
  `binomial(link = "logit")` instead of `mgcv::ocat()`. A latent variable with
  3-9 distinct scores gets `s(lv, k = n)`, one with 2 or fewer a linear term,
  and `item_data()` warns once.
- **Alternatives:** a fixed smaller basis dimension.
- **Evidence:** `ocat` cannot be fitted with two categories, and its
  two-category case is the logistic model. A smaller `k` did not avoid the
  failures reliably (k = 6 and k = 7 still failed for one item), so `k` is the
  largest value mgcv accepts (PR #23; `dev/architecture.md`, "Empirical
  curves").
- **Decided by:** not recorded.

### 8. A GAM that cannot be fitted gives `NA` curves; separation is reported

- **Date:** 2026-12-13 (PR #33).
- **Decision:** when `mgcv::gam()` fails for an item, its empirical curves and
  agreement metrics are `NA`, and `item_data()` warns once with mgcv's message.
  Fitted GAMs that give the observed category a fitted probability above
  1 - 1e-8 for more than half of the cases are named in a second warning;
  their results are kept.
- **Alternatives:** forcing a fit with `method = "ML"` or `optimizer = "efs"`,
  which returns a near-step curve with cut points above 100 (PR #33).
- **Evidence:** the share of 0.5 is a rule of thumb, not a published
  criterion: in the fixtures the step-like fits have shares of 0.73-1 and all
  others 0-0.24 (`dev/architecture.md`, "Empirical curves"; PR #33).
- **Decided by:** proposed by the implementer and put to the maintainer in
  PR #33, which the maintainer merged.

### 9. Metadata of `item_data()` are an attribute

- **Date:** 2026-12-12 (PR #25). Output structure changed.
- **Decision:** the metadata are the attribute `lavdiag_item_meta`, not the
  element `meta`. The result has class `lavdiag_item_data` and a print method.
- **Alternatives:** the element `meta` (the former structure, still read by
  `item_plot()`).
- **Evidence:** printing the result filled the console with the metadata
  (`NEWS.md`, "Changes in output").
- **Decided by:** the maintainer (requested the change, PR #25).

## Plausible values

### 10. Sampler and defaults of `plausible_values()`

- **Date:** 2026-12-20 (PR #41).
- **Decision:** draws from p(eta | y) with the parameters fixed at their
  estimates: exact draws for continuous indicators, a Gibbs sampler with data
  augmentation (Albert & Chib, 1993) for ordinal and mixed ones. Defaults
  `n_draws = 5`, `burnin = 100`, `thin = 30`. `seed` is applied with
  `withr::with_seed()`, which leaves the random number generator of the
  session unchanged.
- **Alternatives:** not recorded.
- **Evidence:** in `.fit_bin()` consecutive iterations have a pooled lag-1
  autocorrelation of 0.66 (up to 0.9 for single cases); at lag 30 it is at the
  level of Monte Carlo noise (`dev/architecture.md`, "Plausible values").
- **Decided by:** not recorded.

### 11. Item curves on plausible values

- **Date:** 2026-12-20 (PR #42).
- **Decision:** `item_data(scores = "pv")` fits one GAM per draw and pools the
  curves by Rubin's rules (Rubin, 1987) on one grid over the intersection of
  the ranges of the draws. The default stays `scores = "ml"`. The
  documentation tells users to compare items rather than to read absolute
  sizes of misfit.
- **Alternatives:** a grid over the union of the ranges, which would make the
  GAMs of some draws extrapolate (`dev/architecture.md`, "Plausible values
  (`scores = "pv"`)").
- **Evidence:** `dev/simulations/pv_misfit.R`, table in `dev/architecture.md`,
  "Real misfit on plausible values": on plausible values the misfit of a
  misfitting item is 46% (6 items) and 70% (12 items) of its size on the true
  latent values, and the item still stands out against the others (ratio 2.3
  and 3.6).
- **Decided by:** not recorded.

### 12. Warning from 5% re-scored cases

- **Date:** 2026-12-20 (PR #42, PR #43).
- **Decision:** `item_data(scores = "ml")` warns, and `print()` of a
  `factor_scores()` table adds its second line, when more than 5% of the cases
  were re-scored (`.fs_extreme_share = 0.05`).
- **Alternatives:** 20%, the share `print()` had used since PR #34.
- **Evidence:** `dev/simulations/extreme_share.R` with `extreme_share.csv`,
  table in `dev/architecture.md`, "Re-scored cases and item curves". Up to 5%
  re-scored cases the curves on ML scores agree with a correct model at least
  as well as curves on the true latent values (RMSE 1.06 against 1.30% of the
  item's range at 2.5-5%); above that they are worse (1.89 against 1.34 at
  5-10%, 6.61 against 1.43 at 10-20%). The share is a proxy: a scale of three
  items can show spurious misfit below 5%.
- **Decided by:** the maintainer (PR #43).

## Reference for the largest residual correlations

`hopper_plot(reference = )` and `resid_reference()`, PR #47 (simulation
studies) and PR #48 (implementation), both merged on 2026-12-22. The evidence
is in `dev/simulations/hopper-reference/`: `README.md` and the summary tables
it names. Rejection rates below are for a correct model at a nominal level of
0.05 unless stated otherwise.

Limits of this evidence (README, "Limitations"): three-factor models with 9
and 30 indicators, N = 200, 500 and 1000, the 15 largest residuals,
single-group models, one omitted residual covariance of 0.10 as the
misspecification; missing data with 9 indicators only.

### 13. The reference is drawn from the asymptotic distribution of the residuals, with Gamma from the data

- **Date:** 2026-12-22.
- **Decision:** `reference = "robust"`: the residual correlations of a correct
  model are drawn from N(0, V) with V = Q Gamma Q' / n (Maydeu-Olivares & Shi,
  2017, Eq. 6 and 8) and Gamma estimated from the data. The model is not
  refitted.
- **Alternatives:** parametric simulation from the fitted model with
  refitting; a centred nonparametric bootstrap with refitting; the
  normal-theory Gamma as the only reference; an elliptical correction
  (entry 14).
- **Evidence:**
  - First study, 9 indicators (`results/summary.csv`, columns `rej_max` and
    `rej_sim_up`: test of the largest residual / simultaneous test). With
    heavy tails the robust reference rejects .030-.052 / .018-.036 and the
    bootstrap .026-.054 / .016-.042, while the parametric simulation and
    normal theory reject .656-.696 / .828-.888. With normal and ordinal data
    all methods are between .023 and .077.
  - Extended study (`results_extended/summary.csv`, variant `data`, columns
    `rej_rank1` and `rej_one`): the robust reference never exceeds the nominal
    level beyond Monte Carlo error. Normal and ordinal data: .038-.055 /
    .024-.060. Non-normal continuous data: .011-.047 / .016-.041 with 9
    indicators and .001-.027 / .000-.027 with 30, where the upper limit of the
    largest residual is 6-27% too high (`ratio_q975_r1`) and the median is
    within 4% of the true one (`ratio_med_r1`).
  - Missing data, FIML with MLR, MCAR and MAR (`results_missing/summary.csv`):
    .010-.054 for the largest residual.
  - It is as accurate as the bootstrap and needs no refitting.
- **Decided by:** the maintainer.

### 14. No elliptical correction

- **Date:** 2026-12-22.
- **Decision:** the normal-theory V is not rescaled by Mardia's relative
  kurtosis.
- **Alternatives:** that correction as a third reference.
- **Evidence:** extended study, variant `elliptical`
  (`results_extended/summary.csv`): it fails in both directions. With 9 skewed
  indicators its limits are 16-19% too high (`ratio_q975_r1`); with 30
  heavy-tailed indicators it rejects 10-88% of the correct models
  (`rej_rank1`, `rej_one`).
- **Decided by:** the maintainer.

### 15. Both limits are one-sided

- **Date:** 2026-12-22.
- **Decision:** `pointwise` is the `level` quantile at each rank and
  `simultaneous` the upper limit of a one-sided global envelope test. The band
  runs from zero to the limit. No argument selects a two-sided band.
- **Alternatives:** a two-sided envelope.
- **Evidence:** only large absolute residuals speak against the model. For
  normal data the one-sided test detects the omitted residual covariance with
  probability .339 against .270 (9 indicators) and .140 against .104 (30
  indicators) (`results_extended/summary.csv`, misspecified cells, `rej_one`
  and `rej_two`), and it holds the level (entry 13).
- **Decided by:** proposed by the implementer, approved by the maintainer
  (PR #48, "Decisions taken with the maintainer").

### 16. Envelope: extreme rank length test with the observed curve among the curves

- **Date:** 2026-12-22.
- **Decision:** the simultaneous limit and `p_value` come from a global
  envelope test with the extreme rank length ordering, in which the observed
  curve is one of the `n_draws + 1` curves (Myllymäki & Mrkvička, 2024,
  Definition 2.1 and Appendix A.2). The observed curve exceeds the limit
  exactly when `p_value <= 1 - level`.
- **Alternatives:** (a) the rank envelope with the index of Eq. 15 of
  Myllymäki et al. (2017), computed from the simulated curves only, which is
  liberal by one rank for a new curve; (b) the convention of the GET package,
  which leaves out one more curve than Definition 2.1 allows when `alpha * s`
  is not a whole number.
- **Evidence:** the conservative index lowers the rejection rates by at most
  0.006 (one-sided) and 0.010 (two-sided) (`results_extended/summary.csv`,
  `rej_one` against `rej_one_cons`, `rej_two` against `rej_two_cons`; also
  `check_extended_envelope.csv`). `check_envelope_get.R` compares
  `.global_envelope()` with GET: the p-values agree, the limits can differ by
  one curve (header of the script; PR #48, "Known limitations").
- **Decided by:** the maintainer, by approving the implementation plan, which
  was reviewed in writing and approved before the implementation. The review
  suggested the extreme rank length ordering; the implementer proposed the
  conservative index (the observed curve counted among the curves). Only the
  point where the definition differs from the convention of the GET package
  was settled by the implementer and reported in PR #48.

### 17. `n_draws = 5000`

- **Date:** 2026-12-22.
- **Decision:** the default number of simulated residual vectors in
  `hopper_plot()` and `resid_reference()` is 5000.
- **Alternatives:** 1000 or 2000.
- **Evidence:** for the single-group model of the example, the standard
  deviation of the simultaneous limits over repeated runs is about 2% of their
  size with 2000 draws, 1% with 5000 and 0.5% with 20000 (`R/resid_reference.R`,
  "Practical notes"). The whole call takes about 0.2-0.5 s for 9 indicators and
  2-3 s for 30 (PR #48, "Known limitations"); for large models most of the time
  is spent in `lavaan::lavResiduals()`, not in the draws. The extended study
  used 5000 draws.
- **Decided by:** the maintainer.

### 18. `reference = "normal"` uses the expected information, also with missing data

- **Date:** 2026-12-22.
- **Decision:** `"normal"` is normal theory with the expected information
  matrix of the saturated model at the fitted model, in Q and as the inverse
  of Gamma, whatever `se`, `information` or robust ML estimator the fit uses,
  also for FIML fits. The documentation states that it then assumes values
  missing completely at random and recommends `"robust"` with missing values.
- **Alternatives:** (a) the information matrix of the fit, as in
  `lavaan::lavResiduals(h1_acov = "structured")`, which is the observed one for
  `estimator = "MLR"` and `missing = "ml"`; (b) "hybrid": the observed
  information in Q and the inverse of the expected one as Gamma; (c) refusing
  `"normal"` for fits with missing data, which the implementer recommended.
- **Evidence:** `information_study.R`, `results_information/summary.csv`
  (normal data, N = 300, 9 indicators, 2000 replicates per cell):

  | Data | observed | hybrid | expected | robust |
  |---|---|---|---|---|
  | complete, MLR | .026 | .038 | .046 | .036 |
  | FIML, MCAR | .024 | .043 | .057 | .038 |
  | FIML, MAR | .023 | .072 | .093 | .035 |

  The inverse of the observed information is indefinite for some poorly
  fitting models (4 of 6 Holzinger-Swineford fits tried, PR #48). The expected
  information is consistent for complete data and for MCAR only (Savalei &
  Rosseel, 2022, p. 168).
- **Decided by:** the maintainer.
- **Consequences:** for fits with the observed information `"normal"` differs
  from `lavResiduals(h1_acov = "structured")`, and the run-time check compares
  the expected information itself with lavaan only in the tests (entry 22). It
  stops for FIML fits in which a part of the model is saturated on its own,
  such as uncorrelated factors with three indicators each (PR #48, "Known
  limitations").

### 19. No run-time warning about the accuracy of the band

- **Date:** 2026-12-22.
- **Decision:** `hopper_plot()` and `resid_reference()` do not warn about
  conservativeness or about a V of low rank. The limits of the method are in
  the help page of `resid_reference()` ("Evidence and limits", "How to read
  the reference").
- **Alternatives:** a warning for a V of low rank or for non-normal data.
- **Evidence:** a low rank does no harm by itself: with 30 normal indicators
  and N = 200, V has rank 199 (N - 1) in a model with 402 degrees of freedom
  (`check_extended.log`), and the tests reject .042 (largest residual) and .029 (simultaneous) of the
  correct models (`results_extended/summary.csv`, cell `p30_normal_null_N200`,
  variant `data`). The cause of the conservativeness with non-normal data was
  not isolated (README, "Limitations"), so there is no quantity that a warning
  could be based on.
- **Decided by:** proposed by the implementer, approved by the maintainer
  (PR #48, "Decisions taken with the maintainer").

### 20. `resid_reference()` is exported

- **Date:** 2026-12-22.
- **Decision:** the reference is also available as a table:
  `resid_reference(fit, n_max = 15, reference = c("robust", "normal"),
  level = 0.95, n_draws = 5000, seed = NULL)` with the columns `group`
  (multi-group fits only), `rank`, `pair`, `abs_cor`, `median`, `pointwise`,
  `simultaneous` and `p_value`. `hopper_plot()` calls the same internal
  function, so plot and table agree for the same `seed`.
- **Alternatives:** the band in the plot only, which would leave the limits
  and the p-value unavailable as numbers.
- **Evidence:** none needed (interface). `test-hopper_plot.R` compares every
  panel of a plot with the table.
- **Decided by:** the maintainer (export, name and columns).

### 21. Arguments of the band in `hopper_plot()`

- **Date:** 2026-12-22.
- **Decision:** new arguments `reference = c("none", "robust", "normal")`,
  `band = c("simultaneous", "pointwise")`, `level = 0.95`, `n_draws = 5000`,
  `cutoff = NULL` and `seed = NULL`. The default `"none"` draws the plot of
  earlier versions. `cutoff` draws a horizontal guide line, for example at
  0.10, with or without a band. `seed` is applied with `withr::with_seed()`, as
  in `plausible_values()` (entry 10).
- **Alternatives:** not recorded.
- **Evidence:** the band is a test of exact fit and says nothing about the
  size of the residuals, so a guide to size is offered next to it; the help
  page gives 0.10 as a rule of thumb for absolute residual correlations (Kline,
  2023, p. 119, cited in `R/resid_reference.R`, "How to read the reference").
  The plot with `reference = "none"` was tested against the previous code
  (PR #48, "Effect on existing results").
- **Decided by:** the maintainer.

### 22. Unverified models are errors, and the result is checked against lavaan at run time

- **Date:** 2026-12-22.
- **Decision:** `.resid_reference_supported()` is a whitelist: a reference is
  computed only for models for which the standard errors of
  `.resid_cor_acov()` were verified against `lavaan::lavResiduals()`.
  Everything else stops with an error. `.resid_acov_check()` repeats the
  comparison of the standard errors at run time and stops on a difference; the
  extra `lavResiduals()` call that plain ML fits need for it is made only for
  models with at most 500 moments (`.resid_ref_max_moments`).
- **Supported:** ML (including MLM, MLMV, MLR and FIML with `missing = "ml"`
  or `"ml.x"`), DWLS (WLSMV), ULS (ULSMV) and WLS; continuous, ordinal and
  mixed indicators; one or more groups; both parameterizations; linear and
  nonlinear equality constraints; `likelihood = "normal"` and `"wishart"`;
  `fixed.x = TRUE` without categorical indicators; sampling weights and
  clustered data with `"robust"` only (`R/resid_reference.R`, "Supported
  models").
- **Not supported, with the reason where the code gives one** (the complete
  list is `.resid_reference_supported()` in `R/resid_reference_helpers.R`):
  - models with zero degrees of freedom: they reproduce the sample
    correlations exactly;
  - models fitted with `lavaan::sam()`: the estimates do not minimize one fit
    function for all parameters;
  - `se = "bootstrap"`, `"two.stage"` and similar, and ML with pairwise
    deletion: lavaan has no standard errors of the residuals to compare with;
  - categorical indicators with fixed exogenous covariates: lavaan reports
    non-zero standard errors for correlations that the model reproduces
    exactly;
  - other estimators, the first-order information matrix (MLF), blavaan,
    multilevel models, `conditional.x = TRUE`, free group weights, correlation
    structures, composites (`<~`), exploratory factor models, inequality
    constraints and bounds, clustered data with sampling weights or missing
    values: not verified against lavaan;
  - `"normal"` with categorical indicators, estimators other than ML,
    sampling weights or clustered data; `"robust"` for a model fitted to
    summary statistics, because it needs the raw data.
- **Alternatives:** an approximate result for models that were not verified.
- **Evidence:** standard errors against `lavResiduals()` for 17 model types,
  largest difference 1.7e-14 (PR #48, "Checks");
  `test-resid_reference_helpers.R`.
- **Decided by:** the maintainer. The written review of the implementation
  plan asked for an explicit list of supported estimators instead of an
  if/else, and set when the run-time check must not fail; both were in the
  plan that the maintainer approved before the implementation. The implementer
  settled which models passed the verification against lavaan (the content of
  the lists) and the limit of 500 moments, with the maintainer informed in
  PR #48.

### 23. Calibration of the level is deferred

- **Date:** 2026-12-22.
- **Decision:** there is no function that estimates the actual level of the
  band for a given model and data and returns an adjusted `level`. It is a
  possible extension; nothing is implemented or simulated.
- **Alternatives:** implementing it with the first version of the band.
- **Evidence:** none yet. The question arises because the robust band is
  conservative for non-normal continuous data (entry 13). Candidate methods
  are indexed in `dev/sources.md`: the adjusted global envelope for composite
  hypotheses (`GET.composite()`, Myllymäki & Mrkvička, 2024, Appendix C) and
  the two-stage adjustment of the level (Myllymäki et al., 2017, Section 7).
  Whether a calibration corrects the level has to be shown by a simulation
  first.
- **Decided by:** the maintainer.

## Development material

### 24. What a simulation study leaves in the repository

- **Date:** 2026-12-22 (PR #47).
- **Decision:** scripts, summary tables (CSV), run logs and a README are
  tracked. Per-cell result files (`*.rds`) and smoke runs stay on the machine
  that ran the study (`.gitignore`: `dev/simulations/**/*.rds`,
  `dev/simulations/**/results*_smoke/`).
- **Alternatives:** tracking the result files too (about 110 MB for the
  hopper studies); tracking the scripts only.
- **Evidence:** `dev/simulations/hopper-reference/README.md`, "What is tracked
  in git".
- **Decided by:** the maintainer.

### 25. GET is not a dependency

- **Date:** 2026-12-22 (PR #48).
- **Decision:** the envelope is computed by the package's own
  `.global_envelope()`. The GET package is used only by the development script
  `dev/simulations/hopper-reference/check_envelope_get.R`; `DESCRIPTION` does
  not name it.
- **Alternatives:** importing or suggesting GET.
- **Evidence:** `check_envelope_get.R`; the one difference from GET is
  described in entry 16.
- **Decided by:** the maintainer.

## Open questions

Raised by the work on a simultaneous envelope for `resid_qq()` (branch
`claude/resid-qq-envelope`, not merged when this was written). Nothing here is
decided; the pull request that settles a question adds its entry above, with
the evidence.

1. **Which statistic the envelope of `resid_qq()` uses.** Candidates: all
   points of the Q-Q plot (two-sided); the curve centred at its own mean; the
   tails only, taken as a share or as a fixed number of the lowest and highest
   points; a one-sided test of the tails away from zero; or no envelope. Part
   of the same question: what `reference = "normal"` means in `resid_qq()` for
   fits whose displayed z-statistics use data-based standard errors, such as
   MLR.
2. **Which information matrix `reference = "robust"` uses.** Q is now built
   with the information matrix of the fit, which is the observed one for
   `estimator = "MLR"` and `missing = "ml"` (`dev/architecture.md`, "Reference
   for the largest residual correlations"). The question is whether complete
   data should get the expected information instead, which would change the
   results of `hopper_plot()` and `resid_reference()` for such fits. With
   missing values the expected information is consistent under MCAR only
   (entry 18). The maintainer proposed an argument such as
   `information = c("default", "expected", "observed")` for `hopper_plot()`,
   `resid_reference()` and `resid_qq()`. Its default for FIML fits, and
   whether choosing the expected information for such a fit warns, are open
   too; a run-time warning would be an exception to entry 19.
