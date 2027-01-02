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
- Branches that are open at the same time can take the same number. Before you
  open a pull request, look for new entries in the other open ones too, and take
  the next number that is free in all of them. If a number is in `main` twice
  anyway, one of the two entries gets a letter: 46b, 50b and 58b, all about
  `plot_cfa()`, had the number of another entry until 2026-12-31. In pull requests
  and commits before that day, 46, 50 and 58 can mean either entry.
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

### 38. Ordinal items go to `lavPredict(newdata = )` as ordered factors with the labels of the data

- **Date:** 2026-12-25. No result changes with lavaan 0.7-4.
- **Decision:** for the re-scoring of entry 4, each ordinal item of `newdata` is an
  ordered factor whose levels are the category labels of the fitted data, in category
  order (`.ordinal_codes_to_factors()`, labels from `ov_ordinal_levels`). Before, the
  items were lavaan's internal codes 1, ..., K. The dummy rows with all categories stay.
- **Why:** lavaan 0.7-4 numbers the categories that it finds in `newdata`, so the codes
  were read correctly whatever the labels were. From the development version 0.7-4.3537 on
  (upstream commit 5e80114, issue 665 of yrosseel/lavaan), lavaan matches the values of
  `newdata` to the labels of the fitted data. The codes then stop the re-scoring for items
  that are not coded 1, ..., K (`factor_scores()` warned and kept the ML scores), and for
  ordered factors whose labels are the numbers 1, ..., K in another order they are matched
  to other categories without any message. A factor with the levels of the fitted data is
  read correctly by both versions: 0.7-4 takes its level codes, which are the internal
  codes when all levels occur; the later version takes a factor with the same levels by
  its codes. `DESCRIPTION` allows both versions (entry 36).
- **Effect:** with lavaan 0.7-4, `factor_scores()` returns the same values as before. With
  the development version it returns the values of lavaan 0.7-4 for every coding tried.
- **Alternatives:**
  - The numeric labels instead of the codes (0, 1, 2 for items coded from 0). Read
    correctly by both versions only when the labels are numbers in increasing order; not
    possible for other labels, and wrong with lavaan 0.7-4 for the levels 3, 2, 1, which
    it would sort.
  - Calling `lavPredict()` differently by the version of lavaan. Needs the number of the
    version that changed the behaviour, which is not released yet, and two paths to test.
  - Dropping the dummy rows, which the later version no longer needs. Not possible while
    lavaan 0.7-4 is allowed: it stops when a category is missing in `newdata`. They can go
    when the minimum version of lavaan is one that matches by label.
  - Scoring the flagged cases without `newdata` (EBM for all cases, then picking the
    flagged ones). Not tried; it would score every case twice.
- **Evidence:** `dev/simulations/newdata-labels/` (README; numbers in
  `results/<before|after>_<version>.csv`). Of 21 data sets, the code before the change
  re-scored 21 like lavaan's own EBM scores with lavaan 0.7-4, and 7 with lavaan
  0.7-4.3537: in 12 the re-scoring failed with a warning, and in 2 (ordered factors with
  the levels 3, 2, 1) the re-scored cases differed from the reference by up to 1.76 and
  3.67 latent standard deviations without a warning. After the change all 21 are re-scored
  like the reference with both versions, with the digests of lavaan 0.7-4 before the
  change. Tests: `tests/testthat/test-factor_scores.R`, block "Re-scoring and the coding
  of the ordinal items"; they compare with lavaan's scores of the model's own data, so
  they hold for both versions.
- **Decided by:** the implementer; the maintainer asked for a fix that leaves the results
  with lavaan 0.7-4 unchanged, and is informed in the pull request.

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
0.05 unless stated otherwise. A later study, `dev/simulations/hopper-power/`, covers one-factor models and
other kinds of misfit (entry 66).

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

- **Superseded by 31** (10000 in all functions with a reference).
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
- **Exception:** entry 26 adds a warning for fits with missing values. It is
  about an assumption on the data, not about conservativeness or a low rank.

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
- **Later change:** the default of `n_draws` is 10000 (entry 31).
- **Extended by 33:** a last argument `plot`; `plot = "qq"` returns the reference of the
  Q-Q plot.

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
- **Later change:** the default of `n_draws` is 10000 (entry 31). The plot with `reference = "none"` is
  no longer that of earlier versions, and `level` matters for it too (entry 43).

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

### 26. `information = c("expected", "observed")`, expected for every fit, with a warning for missing data

- **Date:** 2026-12-23.
- **Decision:** `hopper_plot()` and `resid_reference()` get
  `information = c("expected", "observed")` as their last argument. It selects the
  information matrix of the saturated model in Q for `reference = "robust"` and ML.
  - The default is the expected information for every fit, whatever the fit itself
    uses. There is no value `"default"`. Before (entry 13), Q was built with the
    information of the fit, i.e. the observed one for `estimator = "MLR"` and
    `missing = "ml"`.
  - `reference = "normal"` keeps the expected information (entry 18);
    `information = "observed"` with it is an error. For the least-squares estimators
    the argument has no effect.
  - If the expected information is used for a fit with `missing = "ml"` and at least
    one value is missing, the functions warn that this assumes values missing
    completely at random (MCAR). The warning has the class `lavdiag_mcar_warning`
    and is given for `"robust"` and for `"normal"`, which makes the same assumption.
    This is an exception to entry 19.
- **Alternatives:**
  - the expected information for complete data and the observed one for FIML fits,
    without a warning (recommended by the orchestrating agent);
  - keeping the information of the fit, as `lavaan::lavResiduals()` does;
  - an argument with an explicit value `"default"`.
- **Evidence:** rejection of a correct model by the test of `hopper_plot()` with 15
  residuals (statistic `hopper15`, column `rej`, nominal .05). Study
  `dev/simulations/resid-qq-envelope/`, all fits with MLR.
  - Complete data, N = 200 / 500 / 1000 (`results/summary.csv`, variants `B_hybrid` =
    expected, `B_robust` = observed; 1000 replicates with 9 indicators, 300 with 30):

    | Indicators | Data | expected | observed |
    |---|---|---|---|
    | 9 | normal | .041 / .051 / .052 | .027 / .043 / .048 |
    | 9 | heavy tails | .022 / .020 / .033 | .003 / .014 / .024 |
    | 30 | normal | .020 / .070 / .023 | .000 / .033 / .017 |
    | 30 | heavy tails | .000 / .003 / .010 | .000 / .000 / .007 |

    The Monte Carlo standard error of a rate of .05 is .007 with 1000 and .013 with
    300 replicates. The expected information also has more power against an omitted
    residual covariance of 0.10 at N = 500: .335 against .323 (9 normal indicators),
    .075 against .041 (9, heavy tails), .140 against .123 (30 normal).
  - Missing data, normal, N = 300 (`results_missing/summary.csv`, variants `hybrid` =
    expected, `robust` = observed, `normal`; 2000 replicates with 9 indicators, 400
    with 30, for the misspecified model 200):

    | Model | Data | Indicators | expected | observed | `"normal"` |
    |---|---|---|---|---|---|
    | correct | MCAR | 9 | .0580 | .0465 | .0640 |
    | correct | MCAR | 30 | .0400 | .0250 | .0675 |
    | correct | MAR | 9 | .0590 | .0365 | .0975 |
    | correct | MAR | 30 | .0650 | .0200 | .1575 |
    | misspecified | MCAR | 9 | .7910 | .7500 | .8135 |
    | misspecified | MCAR | 30 | .8500 | .7900 | .8850 |
    | misspecified | MAR | 9 | .7465 | .6755 | .8145 |
    | misspecified | MAR | 30 | .7700 | .6500 | .8900 |

  - The reason for the warning is the theory, not a measured effect for `"robust"`:
    the expected information is consistent with missing values only under MCAR
    (Savalei & Rosseel, 2022, p. 168), but in this study `"robust"` with the expected
    information rejected no more correct models under MAR than its Monte Carlo error
    allows. The study has one MAR mechanism, 13-18% missing values and normal data
    only. For `"normal"` the effect was measured, here and in entry 18.
- **Decided by:** the maintainer: the argument, its values, the default and the
  warning. The orchestrating agent extended the warning to `"normal"`, with the
  maintainer informed.
- **Consequences:**
  - The limits of `hopper_plot()` and `resid_reference()` from PR #48 become lower
    for MLR and FIML fits. `information = "observed"` gives the previous ones.
  - The rates in entry 13 for the first and the extended study were obtained with the
    expected information (`method_asymptotic.R`: MLM; `extended_common.R`: ML), so
    they describe the default. Those for missing data (`missing_study.R`) and the
    column `robust` in entry 18 were obtained with the observed one.
  - `information = "observed"` is also available for ML fits that use the expected
    information. ML and MLR have the same estimates, so the result is that of the MLR
    fit, which the tests compare with lavaan.
  - The argument changes Q only. For FIML, Gamma stays the sandwich estimator with the
    observed information that `lavTech(fit, "gamma")` returns, while lavaan takes the
    expected information in both for a fit with `information = "expected"`. The standard
    errors of the reference therefore differ from those of lavaan for such a refit;
    with lavaan's Gamma in place of ours they agree
    (`test-resid_reference_helpers.R`, "expected information with missing values").
  - The run-time check (entry 22) compares the matrix W itself with lavaan only if the
    reference uses the information of the fit. The documentation of
    `.resid_acov_check()` lists what is verified where.
  - FIML fits with robust standard errors and `information = "expected"` as an option of
    the fit failed the run-time check before and are now rejected with a message that
    names the reason.
  - FIML fits with uncorrelated factors of three indicators each now stop by default,
    as they did for `"normal"` (entry 18). The error names `information = "observed"`.

### 66. A second p-value, that of the largest residual, next to that of the envelope

- **Date:** 2026-12-30.
- **Decision:**
  - `resid_reference(plot = "hopper")` has a new last column `p_largest`: the p-value of the largest residual
    alone, from the same draws. It is the `p_value` of the same call with `n_max = 1` and the same `seed`. In a
    multi-group model it is one joint test of the largest residual of every group.
  - The caption of `hopper_plot()` gives both p-values if there is a reference. Before, it gave none.
  - `p_value` stays the main test, because it is the one that agrees with the simultaneous limit (entry 16). The
    other columns, the defaults and all numbers are unchanged.
  - The help page says when each test has more power, and that the test has to be chosen in advance or each of
    the two compared with half the level.
- **Why:** neither test is better in general. The envelope has more power if the misfit is spread over many pairs,
  the largest residual if it is in one pair, and a user does not know in advance which it is.
- **Alternatives:**
  - the column only, without the caption. Rejected: who uses only the plot would not see either p-value;
  - one combined test in place of the envelope: the smaller of the two p-values, calibrated with the same draws
    (`minp`). It holds the level and is at most .07 below the better test. Rejected: the p-value would no longer
    agree with the band, so that a point could be above the band with p > .05, and the reverse;
  - a smaller default of `n_max`. With 5 residuals the envelope is up to .17 below the better test;
  - a simulated test of SRMR = 0. It has more power than the envelope for most kinds of spread misfit, but finds
    one omitted covariance in the model with 30 items in .05 of the datasets, and says nothing about single pairs.
- **Evidence:** `dev/simulations/hopper-power/`, tables in its `README.md` from `results_actions/level.csv` and
  `power.csv`; nominal level .05, 2000 replicates per correct and 1000 per misspecified cell.
  - Level (27 cells): at most .054 for the largest residual and .052 for the envelope. Rejecting if either is
    significant at .05: up to .086; each at .025: at most .046.
  - Power, N = 500, normal data, largest residual / envelope: one omitted residual covariance .43 to .51 / .30 to
    .38; cross-loadings .18 and .34 / .57 and .59; method factor of 5 of 10 items .19 / .59, of 15 of 30 items
    .16 / .36, of 3 of 9 items .45 / .39; omitted factor with 10 items .44 / .53.
  - Both miss an omitted factor in the model with 30 items (.04 and .05), where the standardized residuals and
    the chi-square test reach .81 to .95. With heavy tails neither exceeds .14.
- **Limits of this evidence:** N = 500 for power, one size per kind of misfit, one group, complete data.
- **Decided by:** the maintainer, between the column with the caption (recommended) and the column alone.

## Reference for the residual Q-Q plot

`resid_qq(reference = )`. The evidence is in `dev/simulations/resid-qq-envelope/`:
`README.md` (design), `results/summary.csv` (complete data),
`results_missing/summary.csv` (missing data, MLR) and `results_missing_ml/summary.csv`
(plain ML with missing data or the observed information). Column `rej`: share of rejected models at a
nominal level of .05. In the first table, the default fits are the variants `B_hybrid`
(MLR with the expected information, entry 26) and `robust` (ordinal indicators, WLSMV); in
the others, `hybrid` is the expected and `robust` the observed information.

Limits of this evidence: three-factor single-group models with 9 and 30 indicators.

- Complete data: N = 200, 500 and 1000, one omitted residual covariance of 0.10 as the
  misspecification. Replicates per cell: 1000 (9 continuous indicators), 500 (9 ordinal),
  400 (30 ordinal), 300 (30 continuous); the Monte Carlo standard error of a rate of .05
  is .007, .010, .011 and .013.
- Missing data: normal data, MLR, N = 300, MCAR and one MAR mechanism, 13-18% missing
  values; an omitted residual covariance of 0.20 and an omitted cross-loading of 0.30.
  Replicates: 2000 (9 indicators), 400 (30, correct model), 200 (30, misspecified); the
  standard error of a rate of .05 is .005 and .011.
- Plain ML: the same datasets, correct model only. Replicates: 1000 (9 indicators) and 300
  (30); the standard error of a rate of .05 is .007 and .013.

### 27. The envelope compares the outer 10% of the points after removing the mean

- **Date:** 2026-12-23.
- **Decision:** the mean over all m points of its group is subtracted from every curve of
  ordered z-statistics, observed or simulated. The lowest and the highest
  ceiling(0.10 m) points of each group are then compared, for all groups together, with
  a two-sided global envelope test (extreme rank length). In the study this is the
  statistic `ctail10`. The share is an internal constant, not an argument.
- **Alternatives:** the other rows of `QQ_STATISTICS` in `envelope_common.R`: all points
  (`full`) or all points after removing the mean (`centred`); the outer 5 or 10% or the
  outer 10 or 20 points without removing the mean (`tail05`, `tail10`, `k10`, `k20`),
  also one-sided, away from zero (`out10`, `outk10`); the outer 5 or 25%, the outer 10
  points, or the one-sided outer 10% after removing the mean (`ctail05`, `ctail25`,
  `ck10`, `cout10`). Or no envelope.
- **Evidence:** `results/summary.csv`.
  - Rejection of a correct model by `ctail10`, N = 200 / 500 / 1000:

    | Indicators | Data | MLR, expected | MLR, observed | ML | WLSMV |
    |---|---|---|---|---|---|
    | 9 | normal | .038 / .055 / .047 | .042 / .047 / .044 | .038 / .050 / .048 | |
    | 9 | heavy tails | .015 / .017 / .043 | .021 / .018 / .041 | .010 / .013 / .039 | |
    | 9 | ordinal | | | | .060 / .034 / .058 |
    | 30 | normal | .030 / .050 / .027 | .047 / .067 / .037 | .010 / .033 / .027 | |
    | 30 | heavy tails | .010 / .013 / .020 | .010 / .017 / .023 | .000 / .000 / .003 | |
    | 30 | ordinal | | | | .048 / .030 / .022 |

  - Default fits, all candidates. "Correct": highest rejection rate over the cells with a
    correct model, for MLR and for WLSMV. "Power": omitted residual covariance, N = 500:

    | Statistic | Correct, MLR | Correct, WLSMV | Power, 9 normal | Power, 9 ordinal | Power, 30 normal | Power, 30 ordinal |
    |---|---|---|---|---|---|---|
    | `full` | .063 | .325 | .169 | .138 | .097 | .172 |
    | `centred` | .073 | .060 | .158 | .120 | .073 | .045 |
    | `tail05` | .057 | .082 | .258 | .184 | .110 | .085 |
    | `tail10` | .060 | .075 | .237 | .160 | .110 | .070 |
    | `k10` | .054 | .077 | .195 | .144 | .133 | .100 |
    | `k20` | .050 | .082 | .169 | .138 | .110 | .085 |
    | `out10` | .070 | .102 | .302 | .214 | .140 | .115 |
    | `outk10` | .073 | .095 | .269 | .190 | .163 | .128 |
    | `ctail05` | .047 | .062 | .238 | .188 | .103 | .087 |
    | `ctail10` | .055 | .060 | .219 | .160 | .107 | .072 |
    | `ctail25` | .048 | .060 | .196 | .148 | .097 | .045 |
    | `ck10` | .048 | .062 | .193 | .146 | .123 | .098 |
    | `cout10` | .070 | .082 | .283 | .226 | .130 | .110 |
    | `hopper15` | .070 | .060 | .335 | .224 | .140 | .102 |

  - Why the mean is removed: `full` rejected .325 / .170 / .085 of the correct models with
    30 ordinal indicators. The mean of their z-statistics was -.062 / -.040 / -.028 on
    average; under the reference it is zero with a standard deviation of .008 / .005 /
    .005 (columns `mean_z`, `sd_mean_sim`).
  - Why only the tails: `centred` rejected .190 (heavy tails) and .087 (normal data) of the
    correct models with 30 indicators at N = 200 when the reference used
    `information = "observed"`, and had the lowest power of all candidates in the four
    power columns of the table.
  - No candidate detected the misfit with heavy-tailed data in more than .068 of the
    replicates (MLR, expected).
  - Missing data (`results_missing/summary.csv`), `ctail10`, complete / MCAR / MAR:

    | Model | Indicators | expected | observed |
    |---|---|---|---|
    | correct | 9 | .0465 / .0510 / .0435 | .0480 / .0400 / .0395 |
    | correct | 30 | .0350 / .0275 / .0375 | .0350 / .0175 / .0175 |
    | misspecified | 9 | .9605 / .8445 / .6670 | .9230 / .7665 / .5595 |
    | misspecified | 30 | .9850 / .9200 / .8700 | .9550 / .8600 / .6850 |

    With missing values, `full` with the expected information rejected .1375 (MCAR) and
    .2375 (MAR) of the correct models with 30 indicators.
- **Decided by:** the maintainer, on the recommendation of the orchestrating agent.
- **Consequences:** a shift of all z-statistics of a group is not tested, and the middle of
  the plot has no band. The test of `hopper_plot()` (`hopper15`) has more power against one
  local misfit in all four power columns; the documentation says so.

### 28. `reference = "normal"` is an error in `resid_qq()` for fits with robust standard errors

- **Date:** 2026-12-23.
- **Decision:** `resid_qq(reference = "normal")` stops if the displayed z-statistics use
  standard errors estimated from the data (MLR, MLM, MLMV, robust `se`) and points to
  `reference = "robust"`. It stays available for ML fits with other standard errors. The
  rule holds for the Q-Q plot only: `hopper_plot()` and `resid_reference()` do not use
  z-statistics and keep `"normal"` for these fits (entry 18).
- **Alternatives:** allowing the combination, with the standard errors of the reference or
  with those of lavaan as divisors.
- **Evidence:** `results/summary.csv`, statistic `ctail10`, correct model, N = 200 / 500 /
  1000, divisors of the reference:

  | Indicators | Data | MLR (`B_normal`, now an error) | ML (`A_normal`) |
  |---|---|---|---|
  | 9 | normal | .042 / .046 / .046 | .043 / .053 / .045 |
  | 9 | heavy tails | .042 / .022 / .048 | .685 / .740 / .735 |
  | 30 | normal | .490 / .137 / .067 | .047 / .087 / .043 |
  | 30 | heavy tails | 1.000 / .690 / .197 | 1.000 / 1.000 / 1.000 |

  The missing-data study (`results_missing/summary.csv`, variant `normal`: MLR, normal
  data, N = 300; complete / MCAR / MAR) gave .0450 / .0365 / .0390 with 9 indicators and
  .2225 / .1200 / .1700 with 30.

  With lavaan's divisors, a check with 9 heavy-tailed indicators and N = 500 rejected 72%
  of the correct models (`README.md` of the study, 150 replicates).
- **Decided by:** the maintainer, on the recommendation of the orchestrating agent.
- **Consequences:** for ML fits `"normal"` still rejects most correct models with
  heavy-tailed data, as in the other two functions, and .087 of the correct models with 30
  normal indicators at N = 500, which is 2.9 Monte Carlo standard errors above .05. The
  help page gives these numbers.
- **Narrowed by 30:** `"normal"` is now also an error for fits with missing values and for
  fits with standard errors from the observed information.
- **Refined by 32:** the error names a call only if it works for the model.
- **Extended by 33:** the rule also holds for `resid_reference(plot = "qq")`; what this entry
  says about `resid_reference()` is about `plot = "hopper"`.

### 29. Scaling, display and arguments of the reference in `resid_qq()`

- **Date:** 2026-12-23.
- **Decision:**
  - The simulated residuals are scaled like the displayed z-statistics: with
    `"robust"` they are divided by the standard errors that lavaan displays, with
    `"normal"` by those of the reference. Residual correlations below 1e-04 in absolute
    value are not divided, as in lavaan.
  - The limits and the median are drawn at the observed mean of the group: the median as
    a dashed line over the whole plot, the limits as one ribbon per tail.
  - The arguments are those of `hopper_plot()` without `band` and `cutoff`: `reference`
    (default `"none"`), `level`, `n_draws`, `seed` and, last, `information` with the
    default `"expected"` and the MCAR warning of entry 26.
  - Pairs without sampling variance are shown at zero. Positions at which the centred
    simulated values do not vary are left out of the test, and the function stops if none
    is left.
- **Alternatives:** dividing by the standard errors of the reference for `"robust"` too,
  so that the band follows the diagonal; a median for the tails only; for positions
  without variation, testing them as well, which counts the optimizer's rounding error as
  an extreme value.
- **Evidence:** for ML fits with heavy-tailed data the z-statistics of correct models have a
  standard deviation of 1.59 to 1.66 instead of 1, and the scaled draws reproduce it (1.54 to
  1.64; `results/summary.csv`, variant `A_robust`, columns `sd_z`, `mean_sd_sim`).
  Positions without variation: `test-resid_qq_helpers.R`, "positions without anything to
  compare are left out or are an error".
- **Decided by:** the orchestrating agent, with the maintainer informed; the rule for
  positions without variation by the implementer.
- **Extended by 33:** `resid_reference(plot = "qq")` returns the numbers of the band as a
  table.

### 30. `reference = "normal"` in `resid_qq()` only for complete data and the expected information

- **Date:** 2026-12-23.
- **Decision:** `resid_qq(reference = "normal")` also stops, and points to
  `reference = "robust"`, if
  1. the model was fitted with full-information ML to data with missing values;
  2. lavaan computes the standard errors of the fit from the observed information, i.e.
     with `information = "observed"`, or with `missing = "ml"` although no value is
     missing.

  Together with entry 28, `"normal"` stays for ML fits of complete data, or of a covariance
  matrix, whose standard errors are not robust and use the expected information.
  `hopper_plot()` and `resid_reference()` do not change: they accept `"normal"` for all of
  these fits, with the MCAR warning of entry 26 if values are missing.
- **Alternatives:** allowing the combinations with a warning and the rejection rates in the
  help page; allowing them silently. For complete data also: an error for missing values
  only.
- **Evidence:** `results_missing_ml/summary.csv`, plain ML, normal data, N = 300, correct
  model. `ctail10` (the test of `resid_qq()`), and the mean standard deviation of the
  displayed z-statistics within a dataset (`sd_z`; under this reference .997 to 1.000,
  `mean_sd_sim`):

  | Data | Standard errors | `"normal"`, 9 indicators | `"normal"`, 30 indicators | SD of z, 9 / 30 | `"robust"`, expected, 9 / 30 | `"robust"`, observed, 9 / 30 |
  |---|---|---|---|---|---|---|
  | complete | expected | .0550 | .0533 | .994 / 1.001 | .0450 / .0167 | .0510 / .0633 |
  | complete, `information = "observed"` | observed | .0580 | .2733 | .922 / .920 | .0520 / .0233 | .0470 / .0467 |
  | complete, `missing = "ml"` | observed | .0540 | .2467 | .922 / .920 | .0470 / .0233 | .0560 / .0567 |
  | MCAR, `missing = "ml"` | observed | .0410 | .1900 | .943 / .935 | .0480 / .0100 | .0420 / .0133 |
  | MAR, `missing = "ml"` | observed | .0320 | .1800 | .934 / .932 | .0340 / .0200 | .0390 / .0233 |

  With standard errors from the observed information, the z-statistics vary less in finite
  samples than this reference assumes, whether or not values are missing. The main study
  covers the remaining case, normal complete data and the expected information, with three
  sample sizes (`A_normal`, entry 28): .043 to .053 with 9 indicators, and .047, .087 and
  .043 with 30.
- **Decided by:** the maintainer, on the recommendation of the orchestrating agent: first
  the rule for missing values, then its extension to the observed information.
- **Consequences:**
  - With 9 indicators `"normal"` held its level in all of these cells. The rule covers them
    too, because it depends on the kind of fit and not on the size of the model.
  - Fits with missing values and `information = "expected"` as an option of the fit were
    not simulated; they are errors as well, and the message says so.
  - A model fitted to a covariance matrix with `information = "observed"` has no reference
    in the Q-Q plot, because `"robust"` needs the raw data.
- **Refined by 32:** the error names a call only if it works for the model.
- **Extended by 33:** the rule also holds for `resid_reference(plot = "qq")`; what this entry
  says about `resid_reference()` is about `plot = "hopper"`.

### 31. `n_draws = 10000` in `resid_qq()`, `hopper_plot()` and `resid_reference()`

- **Date:** 2026-12-23.
- **Decision:** the default number of simulated residual vectors is 10000 in all three
  functions. It replaces the 5000 of entry 17, which had been taken over for `resid_qq()`
  provisionally.
- **Alternatives:** 5000 in all three; 5000 in `hopper_plot()` and `resid_reference()` and
  10000 in `resid_qq()`, whose statistic varies more.
- **Evidence:** variation over 200 seeds.
  - `resid_qq()`: `dev/simulations/resid-qq-envelope/`, `results/stability_limits.csv` and
    `results/stability_tests.csv` (README, "Number of draws"). Ranges over datasets and
    variants; seconds for the engine without the plot:

    | Indicators | Draws | Outer limits, SD in % of their size | SD of a p-value near .05 | Seconds |
    |---|---|---|---|---|
    | 9 | 5000 | 1.2-1.7 | .008-.009 | 0.12-0.17 |
    | 9 | 10000 | 0.9-1.3 | .005-.007 | 0.16-0.23 |
    | 30 | 5000 | 1.1-1.9 | .009-.016 | 1.34-2.19 |
    | 30 | 10000 | 0.9-1.4 | .006-.011 | 1.98-2.92 |

    With 5000 draws the band is precise enough for reading the plot, but the p-value of a
    borderline dataset can change by several hundredths between seeds.
  - `resid_reference()` and `hopper_plot()`: `dev/simulations/hopper-reference/`,
    `results_draws/summary.csv` (README, "How many draws?"). Simultaneous limits, mean over
    the 15 ranks; seconds for a call of `resid_reference()`:

    | Indicators | Draws | Limits, SD in % of their size | Seconds |
    |---|---|---|---|
    | 9 | 5000 | 1.1 | 0.17 |
    | 9 | 10000 | 0.8 | 0.20 |
    | 30 | 5000 | 0.5 | 2.06 |
    | 30 | 10000 | 0.4 | 2.51 |

    These confirm the figures of entry 17 for 9 indicators, for which no script had been kept.
  - Memory was not measured. The matrix of the simulated curves of the Q-Q plot holds
    `n_draws` x points numbers of 8 bytes: 35 instead of 17 MB for the 435 points of 30
    indicators.
- **Decided by:** the maintainer.
- **Consequences:** the simulation studies keep their own numbers of draws (5000, or 2000
  with missing data), and the rejection rates in the help pages describe these. Results
  for a given `seed` differ from those of earlier development versions; no release had
  the reference.

### 32. An error about an unavailable reference names a call that works, or none

- **Date:** 2026-12-24.
- **Decision:** an error of `resid_qq()`, `hopper_plot()` or `resid_reference()` never
  recommends a call that ends in an error itself. If the requested reference is not
  available, the function tries the other combinations of `reference` and `information`
  before it reports the error.
  - If one works, there is one error with the reason and the exact call, e.g.
    `resid_qq(fit, reference = "robust", information = "expected")`. If several work, it
    is the first in this order: the same `reference` with the other `information`; the
    other `reference` with the requested `information`; the other `reference` with the
    other `information`.
  - If none works, the error says that the model has no reference and why, without a
    recommendation.
  - The function does not switch to another reference or information by itself.
- **Alternatives:** fixed advice in every message, the state before: it could name a call
  that fails, e.g. `reference = "robust"` for models without any reference (MLF, zero
  degrees of freedom) or for full-information ML with uncorrelated factors of three
  indicators, for which only `information = "observed"` works. Switching to a reference
  that works, with a warning: the user would get a plot with another meaning than the one
  asked for.
- **Evidence:** `test-resid_reference_advice.R`, "an error about the reference recommends a
  call that works, or none exists": all four combinations of the two arguments for one fit
  for each main reason why a reference is not available; every recommended call is run. Until
  2026-12-28 the test covered the three functions and more than 30 kinds of fits, without a
  violation (commit 7085eb1); it was reduced because it took 160 seconds.
- **Decided by:** the maintainer for `resid_qq()`; extended to `hopper_plot()` and
  `resid_reference()` by the orchestrating agent, because the texts come from shared
  helpers. The order of the combinations: the orchestrating agent.
- **Consequences:**
  - An error can take as long as a complete call, because the other references have to be
    prepared to know whether they work. Calls without an error do no extra work.
  - "Works" means "runs without an error". It is not a statement about how well the
    recommended reference suits the data.
  - The MCAR warning (entry 26) is not covered: it names the arguments of the reference to
    compare with, without checking that this reference is available.
- **Refined by 34:** the other combinations are tried without the comparison with the
  standard errors of lavaan, so that a recommended call can still fail in this comparison.

### 33. `resid_reference(plot = "qq")` returns the reference of the Q-Q plot

- **Date:** 2026-12-24.
- **Decision:** `resid_reference()` gets a last argument `plot = c("hopper", "qq")`.
  - `"hopper"`, the default, returns the table of entry 20, unchanged.
  - `"qq"` returns one row per point of the Q-Q plot, groups in the order of the fit and
    `z` increasing within a group, with the columns `group` (multi-group fits only),
    `pair`, `z`, `expected`, `median`, `tail`, `lower`, `upper` and `p_value`. `tail`,
    `lower` and `upper` are `NA` for the points that are not compared (entry 27). `n_max`
    is not used.
  - `resid_qq()` and this table come from the same internal function, so that they agree
    for the same arguments and the same `seed`. The rules of the Q-Q plot hold for the
    table too: `"normal"` is available for the same fits (entries 28 and 30; what they say
    about `resid_reference()` is about `plot = "hopper"`), and missing values give the
    MCAR warning of entry 26.
  - If the reference is not available, the call that the error recommends (entry 32) ends
    with `plot = "qq"`. Without it, the call would work but return the other table.
- **Alternatives:**
  - a second exported function for the table of the Q-Q plot;
  - the name `type`, which is the type of residual in `resid_cor()`;
  - leaving the limits and the p-value in the data of the `ggplot2` object only, the state
    before;
  - both tables as a list by default, with `plot = c("hopper", "qq")` meaning both. Reasons
    against it:
    1. In the same signature, `reference = c("robust", "normal")` means that the first value
       is the default, so that the same notation would have two meanings.
    2. The default call would return a list instead of a tibble, the type of the result would
       depend on the argument, and existing code such as `resid_reference(fit)$p_value`
       would break.
    3. The references are not available for the same fits: `"normal"` for an MLR fit works
       for the hopper table and is an error for the Q-Q table (entry 28). A default of both
       would fail where only one table is wanted.
    4. Every default call would simulate twice.

    A third value that returns both tables as a named list, and needs lavaan's table of
    residuals only once, can be added later without breaking anything.
- **Evidence:** none needed (interface). `test-resid_qq.R`, "resid_reference(plot = \"qq\")
  returns the numbers that the plot shows", compares the table with the points, the median
  line and the ribbons of the plot; `test-resid_reference_advice.R` runs the recommended
  calls.
- **Decided by:** the maintainer (the interface, the columns and the default of one table,
  the last on the recommendation of the orchestrating agent; in a pull request of its own);
  the form of the recommended call by the orchestrating agent.

### 34. The search for a reference that works leaves out the comparison with lavaan

- **Date:** 2026-12-24.
- **Decision:** refines entry 32. If the requested reference is not available, the other
  combinations of `reference` and `information` are tried without the comparison of the
  standard errors with those of lavaan (step 2 of `.resid_acov_check()`), and for
  `hopper_plot()` and `resid_reference(plot = "hopper")` also without lavaan's table of
  standard errors.
  - All other checks stay: the list of supported models, the rule of the Q-Q plot (entries
    28 and 30), the covariance matrix of the residuals and its structure, and for the Q-Q
    plot the envelope with a few draws.
  - The requested reference, and with it every call that works, gets the complete check of
    entry 22, as before. No value that a function returns changes.
  - Exception: if the request itself failed in the comparison, the other combinations are
    compared as well. Otherwise the error would recommend a call that most likely ends in
    the same error.
- **Price:** the guarantee of entry 32, that the recommended call works, no longer covers
  1. a request that fails before the comparison, if the recommended reference then fails only
     in the comparison. Known example: a model with one indicator in units 100000 times
     larger, for which every reference fails there. `reference = "normal"` with
     `information = "observed"` recommends another call for it, and so does
     `reference = "normal"` in the Q-Q plot if the model was fitted with MLR;
  2. for the hopper table, a fit for which `lavaan::lavResiduals(se = TRUE)` itself fails
     although `.resid_reference_supported()` accepts it. No such fit is known.
- **Alternatives:** the complete check for every combination, the state before: an error could
  take longer than a call that works. No comparison after any error, without the exception.
- **Evidence:**
  - Time: `dev/simulations/reference-timing/`, `before.csv` and `after.csv`; seconds until the
    error, for 30 indicators, N = 500, ML with `missing = "ml"`:

    | Error of | 5% missing, before | after | 15% missing, before | after |
    |---|---|---|---|---|
    | `hopper_plot()` | 22.11 | 3.88 | 45.00 | 7.03 |
    | `resid_qq()` | 26.29 | 14.45 | 53.93 | 26.13 |
    | `resid_reference()` | 21.86 | 3.70 | 44.62 | 7.14 |

    The times after also contain a second change of the same pull request, asked for by the
    maintainer: `lavaan::lavResiduals()` is called without its summary, which lavDiag does not
    read. That change alone reduced the time of `resid_cor()` from 9.70 to 5.62 and from
    19.83 to 12.13 seconds.
  - Recommendations: `test-resid_reference_advice.R` runs the recommended calls with the
    complete check, until 2026-12-28 for more than 30 kinds of fits, since then for one fit
    for each main reason (entry 32). All of them work. The example of the price
    and the exception have a test of their own.
- **Decided by:** the maintainer for leaving out the comparison and for the price; the second
  part of the price was added by the orchestrating agent. The exception: the orchestrating
  agent, reported to the maintainer the same day and with the pull request.

## Residual tables and plots

### 35. `type` of `resid_cor()` and `resid_corrplot()`: four types of lavaan, without the three values that never worked

- **Date:** 2026-12-24.
- **Decision:** `type = c("cor.bentler", "cor.bollen", "cor", "raw")` in both functions. The
  default stays `"cor.bentler"`.
  - `"cor.sample"`, `"cov"` and `"cov.sample"`, three of the five values of lavDiag up to
    0.2.0, are removed without a deprecation period. `lavaan::lavResiduals()` has no such
    types, so every call with them ended in lavaan's error `unknown argument for type` and
    no working code can depend on them. They now stop with an error of lavDiag before lavaan
    is called (`.resid_type()`); it names the values that work, and `"raw"` for `"cov"`.
  - `"cor"` stays, because it worked and the examples used it. It is passed on to lavaan,
    which reads it as `"cor.bollen"`, or as `"cor.bentler"` for a fit with `mimic = "EQS"`.
    `"cor.bollen"` is new, as the name that does not depend on the fit.
  - `"raw"` is new: residual covariances, what `"cov"` was meant to give.
  - The table of `resid_cor()` has the same columns for every type. The residuals are in
    `cor` and `abs_cor`, also the residual covariances of `"raw"`; the help page says so.
- **Alternatives:**
  - Correlations only, without `"raw"`: no column `cor` that holds covariances, but no
    residual covariances either, which the documentation had offered.
  - `"cov"` as a deprecated alias of `"raw"`, with a warning: that `"cov"` meant `"raw"` is
    a reading of the intent, not something lavaan documents, and there is no working call to
    keep alive.
  - The plain error of `match.arg()` for the removed values (`'arg' should be one of ...`):
    it names neither the argument nor `"raw"`.
  - A column named after the type (`cov` for `"raw"`): the structure of the table would
    depend on an argument.
  - The other types of lavaan: `"cor.eqs"`, `"rmr"`, `"srmr"` and `"crmr"` are other names
    of the same three; `"normalized"`, `"standardized"` and `"standardized.mplus"` are not on
    the scale of a correlation or covariance.
- **Evidence:**
  - PR #56: the list against which lavaan checks `type`, read in
    `R/lav_residuals.R` of every release on CRAN from 0.5-14 to 0.7-4. It is the same from
    0.6-3, the first release with `lavResiduals()`, to 0.7-4, and none of the three values
    is in it. Run with lavaan 0.6-19 and 0.7-4: the three values end in the error above.
  - `test-resid_cor.R`: "every value of `type` gives the residuals of lavaan of that type"
    and "the residuals are those of lavaan for every kind of model" (residuals, standard
    errors and z-statistics for continuous, ordinal, mixed, multi-group and incomplete data);
    "the types are the residuals that the help page describes" (the three formulas by hand,
    for a model in which they differ by more than 0.05); "`type =
    "cor"` is the Bollen type, and the Bentler type with mimic = "EQS""; "the values of
    `type` that lavaan never accepted are an error of lavDiag", which also checks that
    lavaan still rejects them.
  - `test-resid_corrplot.R`: "every value of `type` draws the residuals of lavaan of that
    type" and "ordinal, mixed and multi-group models are plotted".
- **Decided by:** the maintainer, who chose this variant of the proposal: the four values,
  `"cor"` kept, the removal without deprecation with an error of lavDiag, and the column
  `cor` for every type. The texts of the errors, and an error of lavDiag instead of that of
  `match.arg()` for any other invalid value: the implementer.
- **Consequences:**
  - No call that worked before changes its result. `hopper_plot()`, `resid_qq()` and
    `resid_reference()` use `"cor.bentler"` only.
  - Abbreviations are completed as before, but `"cor.b"` was the beginning of
    `"cor.bentler"` alone and is now ambiguous, which is an error.
  - lavaan from 0.7-3 also reads `"cor_bentler"` and `"cor_bollen"`; lavDiag takes the
    spelling with a dot only.
  - The test that lavaan rejects the three values is not run on CRAN. If a later lavaan
    accepts one of them, it fails in development and this entry has to be read again.

### 39. p-values in `resid_cor()`: Holm by default, corrected within each group

- **Date:** 2026-12-24.
- **Decision:** `resid_cor()` returns two more columns after `z`: `p_value`, the two-sided
  normal p-value of `z`, and `p_adjusted`, the same after a correction for multiple testing.
  The new last argument `p_adjust` takes the methods of `stats::p.adjust()`; its default is
  `"holm"`. In multi-group models each group is corrected separately. Both columns are always
  there when `z` is, also with `p_adjust = "none"`.
- **Why:** the limits of `resid_reference()` belong to ranks, not to pairs, so a test of
  single pairs needs p-values of their own. Holm's method controls the familywise error rate
  under any dependence of the tests and is never less powerful than Bonferroni.
- **Alternatives:** one correction over the pairs of all groups, as in the joint test of
  `resid_reference()` (proposed by the agent); other methods as the default.
- **Consequences:** the familywise error rate holds for each group, not for all groups
  together. Pairs whose residual is zero by construction count as tests, which makes the
  correction slightly conservative (a choice of the implementation).
- **Evidence:** properties of the methods: help page of `stats::p.adjust()`. The values are
  checked in `test-resid_cor.R`, section "p-values". No simulation was made of the error
  rates of these p-values.
- **Decided by:** the maintainer.

### 43. `hopper_plot()` looks and works like `modification_plot()`; order of the panels in `resid_qq()`

- **Date:** 2026-12-28.
- **Decision:** four changes of `hopper_plot()`, with and without a band:
  - the panels are in the order of the groups in the model, not in alphabetical order;
  - the y axis always includes zero;
  - points are filled if the residual of the pair is significant after the correction, with the
    legend "Significant after correction", and open otherwise. The p-values are those of `resid_cor()`
    (entry 39), corrected for all pairs of the group;
  - a new argument `abbreviate` for short names.

  A new argument `p_adjust = "holm"` sets the correction. Both arguments are at the end, so that calls
  by position keep working.

  The panels of `resid_qq()` are in the order of the groups in the model too. Nothing else changes there.
- **Why:** the two plots are read side by side (entry 42), so the same symbol should mean the same in
  both.
- **Alternatives:** filled points only without a band, so that the plot shows one test at a time.
  Rejected: the band belongs to ranks and does not say which pairs differ from zero (entry 39).
- **Consequences:**
  - The default plot differs from the one in version 0.1.0. The pairs and the residuals do not. The
    rows of `resid_cor()` and `resid_reference()` do not change.
  - `level` now sets two things: the coverage of the band and the significance level of the points. It
    matters with `reference = "none"` too.
  - The points and the band can disagree. The points use the standard errors of lavaan, which assume
    normal data for plain ML; the band with `reference = "robust"` does not. The help page says so.
- **Details of the implementation**, chosen by the implementer: the code that both plots use is in
  `R/plot_helpers.R`. `sep` has no effect any more, because the labels are looked up and not cut out of
  the levels of the axis; the argument stays for older calls. A single missing p-value gives an open point.
- **Evidence:** `test-hopper_plot.R` compares the points with `resid_cor()`, with and without a band.
  `test-resid_qq.R` checks the order of the panels.
- **Decided by:** the maintainer: the four changes and the order of the panels in `resid_qq()`.
  `p_adjust` was proposed by the agent in the conversation; the maintainer was told and did not object
  before the pull request.

### 58. `hopper_plot()`, `modification_plot()` and `resid_qq()`: interactive version with ggiraph

- **Date:** 2026-12-29.
- **Decision:** two new arguments at the end of the three functions:
  - `interactive = FALSE`. `TRUE` returns an HTML widget (class `girafe`) of the same plot, in which a
    tooltip shows the names of the variables, their labels, the group and the rounded statistics of the
    point;
  - `labels = NULL`: a data frame, whose columns have the attribute `label` (haven, labelled), or a named
    character vector, which can also name latent variables.

  The widget is made by ggiraph, which is in Suggests only.
- **Why:** the plots have room for short names only, and the statistics behind a point had to be looked up
  in the table. ggiraph draws the ggplot itself, so both versions look the same and share the code.
  lavaan does not keep the labels of the columns in the fitted model, so they have to be given.
- **Alternatives:**
  - `plotly::ggplotly()`. Rejected: it converts the plot. It has no converter for `geom_text_repel()`,
    which draws the labels in `resid_qq()`, and leaves out such a layer with a warning; captions, which
    explain the points and the band, are not carried over.
  - `plotly::plot_ly()`. Rejected: a second implementation of three plots.
  - labels found automatically through `fit@call$data`. Rejected: this depends on whether the object still
    exists and has not been changed since.
  - a separate exported function that converts a plot. Rejected in favour of the argument.
- **Consequences:**
  - Nothing can be added to the result with `+`. The theme has to be set before the call.
  - ggiraph 0.9.9 needs ggplot2 4.0.0 or later. This concerns only users of `interactive = TRUE`.
  - A self-contained HTML file has almost 9 MB, because ggiraph includes the Liberation fonts.
- **Details of the implementation**, chosen by the implementer:
  - `labels` without a label for any variable of the model gives a warning. With `interactive = FALSE`
    it is neither used nor checked.
  - Median and limit in the tooltips of `hopper_plot()` are under a heading that names the rank, because
    they do not belong to the pair.
  - `sepc_lv` and `sepc_nox` are not shown, and `sepc_all` is not shown for variances and response scales,
    where it is not a standardized change (entry 40).
  - Residual correlations and standardized EPCs have three decimals, z-statistics, indices and power two.
    The EPC, its standard error and its interval have three significant digits, because their size
    depends on the scale of the variables.
  - Hovering makes the outline thicker and keeps the colours, because an open point has a meaning. A
    tooltip appears within 20 pixels of a point, as the points of `resid_qq()` are small.
  - The toolbar has a row of its own below the plot, because a floating one covers points or labels of
    `resid_qq()`.
  - The plot is at most as wide as the height of the window allows, so that its bottom, with the caption
    and the toolbar, is not cut off (reported by the maintainer). It keeps its aspect ratio.
- **Evidence:** `test-plot_interactive.R` compares the tooltips with `resid_cor()` and
  `modification_indices()` for the same point. plotly: `R/layers2traces.R` and `R/ggplotly.R` of version
  4.12.1 (read on GitHub, 2026-12-29) mention neither `repel` nor `caption`, and
  `geom2trace.default()` warns and returns an empty layer; it was not run.
- **Decided by:** the maintainer: the package, the source of the labels and the argument. The rest: the
  implementer.
- **Later change:** shorter tooltips with abbreviations, explained below the plot (entry 59).

### 59. Interactive plots: short tooltips, explained below the plot; italics in APA style

- **Date:** 2026-12-29.
- **Decision:**
  - The tooltips group related statistics in one line and use abbreviations, e.g.
    `z = –4.02, p < 0.001, adj. p = 0.002`. The numbers and their rounding stay as in entry 58.
  - The text below an interactive plot has two columns: on the left the abbreviations that occur in its
    tooltips, on the right the caption of the static plot.
  - Statistical symbols (*r*, *SE*, *z*, *p*, *Mdn*) are italic in the tooltips and in their explanation. The
    *p* in the captions is italic in the static plots too.
- **Why:** with one statistic per line, a tooltip had up to 13 lines and covered much of the plot.
- **Alternatives:**
  - two or three long lines. Rejected: related numbers are harder to find;
  - italics only in the interactive version. Rejected by the maintainer;
  - ggtext or marquee, which draw formatted captions. Rejected: a dependency for one letter. `grid`, which
    is part of R, is enough;
  - a caption as a plotmath expression. Rejected: it cannot align several lines.
- **Consequences:**
  - `grid` is in Imports.
  - The caption stays an ordinary string, but the plots have a theme element of their own for it. If a
    user replaces it, also with a complete theme such as `theme_bw()`, the p is no longer italic. Nothing
    else changes.
- **Details of the implementation**, chosen by the implementer:
  - The class of the element is second, behind `"element_text"` and before `"ggplot2::element_text"`
    (reasons in `dev/architecture.md`, "Text below the plots"). With the own class first, a user's
    `theme(plot.caption = element_text(size = 12))` is an error.
  - The explanation begins with "Tooltips:", because the abbreviations do not occur in the plot itself.
  - The caption on the right is aligned on the left within its column, unlike in the static plot, so that
    the beginnings of the sentences can be seen when lines are broken.
  - The decision is given in one or a few words. That it uses the uncorrected p-value is said below the plot.
- **Evidence:** `test-plot_interactive.R` compares the tooltips with the tables, and the explained
  abbreviations with those of the tooltips, and checks the drawn caption, changes of the theme and the
  wrapping of the columns.
- **Decided by:** the maintainer: the grouping, the place of the explanation and the italics in static plots.
  The details: the implementer.

### 63. Residual functions: a clear error for models with `conditional.x = TRUE`

- **Superseded by 65** (the models are supported now).
- **Date:** 2026-12-30.
- **Decision:** `resid_cor()`, `resid_corrplot()`, `resid_qq()` and `hopper_plot()` stop for these models with an
  error that gives the reason and recommends to refit the model with `conditional.x = FALSE`
  (`.resid_assert_unconditional()`). Before, they stopped with errors of base R. `resid_reference()` had
  an error of its own already, which is unchanged.
- **Why:** `lavaan::lavResiduals()` returns `res.cov` (residuals of the items given the covariates) and
  `res.slopes` (slopes of the items on the covariates) for these models, not `cov`. lavaan sets the option
  for ordinal items with exogenous covariates by itself, so ordinary models are concerned.
- **Alternatives:**
  - Read `res.cov` in place of `cov`: the table would leave out the pairs of an item and a covariate
    without saying so, and these show an omitted direct effect best.
  - Support with rows for `res.slopes`: possible, but it changes what the table contains, so it is for
    the maintainer to decide; see "Open questions".
- **Evidence:**
  - `dev/simulations/conditional-x-residuals/`: with `conditional.x = FALSE` the standard errors of the
    residuals are right, also for a covariate with two values, although lavaan warns about the covariance
    matrix of the estimates there (`summary.csv`); the direct effect in `direct_effect.csv`.
  - `test-resid_cor.R`, "models with conditional.x = TRUE are an error that says what to do": the error, and
    that the recommended call works for the four functions, with a reference band and for two groups.
- **Decided by:** the implementer; the maintainer is informed in the pull request.

### 65. Residual functions support `conditional.x = TRUE`, without a reference

- **Date:** 2026-12-30.
- **Decision:** `resid_cor()`, `resid_corrplot()`, `resid_qq()`, `hopper_plot()` and the local fit of `compare_fit()`
  support models fitted with `conditional.x = TRUE`. `resid_reference()` and the reference bands do not; their
  error recommends `conditional.x = FALSE`.
- **Details of the implementation**, chosen by the implementer:
  - `resid_cor()` has rows for the residuals of the slopes on the covariates (`res.slopes`) besides those of the
    other variables given the covariates (`res.cov`), told apart by the column `kind`. The column exists only for
    these models, so the tables of all others are unchanged. The correction for multiple testing covers all rows.
  - `hopper_plot()` orders both kinds together and `max_abs_resid` of `compare_fit()` is the maximum over both,
    although a standardized slope is no correlation. The caption and the help pages say so.
  - `resid_corrplot()` draws `res.cov` only and says in the title that the residuals are given the covariates.
- **Why:** lavaan uses this setting by default for ordinal items with covariates, and with `conditional.x = FALSE`
  it has to model the distribution of the covariates.
- **Alternatives:**
  - only the error of entry 63, with the advice to refit the model;
  - the rows of `res.cov` alone: they leave out the residual that shows an omitted direct effect best;
  - a column `kind` for all models: it would change the output of every call for no information;
  - a reference: it needs a covariance matrix of the residuals of its own (`.resid_cor_acov()`), checked against lavaan.
- **Evidence:** `dev/simulations/conditional-x-residuals/`: the standard errors of lavaan are right for both kinds
  (`summary.csv`), and the slope has the largest z-statistic if a direct effect is left out
  (`direct_effect.csv`). `test-resid_cor.R`, "conditional.x = TRUE: ...": the residuals by hand from the
  observed and the implied moments, for ordinal and continuous items.
- **Decided by:** the maintainer (support without reference bands, in a pull request of its own); the implementer
  (details).

## Path diagrams

### 46b. `plot_cfa()`: `layout`, `direction` and `curvature`

- **Superseded in part by 51** (the default of `layout` is `"tree"`) **and by 78** (`curvature` has no upper
  limit); the rest is still valid. Entry 110 has changed the distances.
- **Date:** 2026-12-29.
- **Decision:** three new arguments after the existing ones, so that calls by position keep working:
  - `layout = "auto"` (default), `"tree"`, `"circle"`, or a data frame with `id`, `x`, `y`;
  - `direction = "down"` (default), `"up"`, `"right"`, `"left"`, for the tree only. Given with another
    layout, it is ignored with a warning;
  - `curvature = NULL`, one number from 0 to 1, or `c(factors = , residuals = )`. It governs
    covariances only, never loadings or regressions. In the tree, covariances and regressions within a
    row have the curvature 0.35 by default.

  `"auto"` keeps the algorithm `igraph::layout_nicely()` with a fixed seed. All groups share one layout,
  computed from the paths of all groups.
- **Why:** the coordinates were random, although a comment in the code said the opposite: two calls gave
  two different pictures. The usual tree diagram was not available. A straight line between two
  variables of the same row would run through the variables between them.
- **Alternatives:**
  - making `"tree"` the default. Not chosen, so that the default diagram keeps its look;
  - leaving the seed to the user (`set.seed()`). Not chosen: the same call should give the same picture.
- **Consequences:** with the default arguments the nodes, edges, labels, tooltips and widths are the same
  as before and only the positions differ, apart from the direction of regressions (entry 48).
  `set.seed()` has no effect on the positions any more.
- **Details of the implementation**, chosen by the implementer:
  - Factors stand as close to the middle of their indicators as a minimum distance allows (least
    squares). Observed predictors stand over the variables that they are regressed with.
  - Distances between the rows and within them. In `"right"` and `"left"`, boxes are further apart if a
    row contains arcs, because the arcs would run behind the wide boxes otherwise.
  - With arcs, the view is fitted to the nodes and the arcs. vis.js takes only the nodes into account
    and cut off arcs and their labels.
- **Evidence:** `test-plot_cfa.R` (positions, sides of the arcs, repeated calls, random numbers of the
  session). The side of the arcs was checked in a browser for all four directions.
- **Decided by:** the maintainer.

### 47. `plot_cfa()`: `variances`, `covariances` and `intercepts`

- **Date:** 2026-12-29.
- **Decision:** three new arguments at the end, whose defaults add nothing to the diagram:
  - `variances = "none"`, `"loops"` or `"nodes"`. With `"nodes"`, only endogenous variables (right of `=~`
    or left of `~`) get a residual node, with the value in it and an arrow without a label. Exogenous
    variables keep a loop. Residual covariances connect the residual nodes;
  - `covariances = TRUE`. `FALSE` changes neither positions nor widths of the rest;
  - `intercepts = FALSE`. `TRUE` gives each variable its own triangle. Intercepts fixed to 0 in the
    parameter table are not drawn.

  A variable that is dragged takes its residual and its triangle along, not the other variables. An
  attached node that is dragged alone keeps its new relative position.
- **Why:** variances and intercepts were only in the tooltips, so no complete path diagram was possible.
  A label on the arrow of a residual would look like a regression coefficient. An exogenous variable has
  a variance, not a residual.
- **Alternatives:** one common triangle for all intercepts, as in some path diagrams. Not chosen, because
  its arrows would cross the whole diagram.
- **Details of the implementation**, chosen by the implementer:
  - New edges have a constant width. They do not enter the common scale, so the widths of the
    existing edges stay the same.
  - The mean of an observed covariate that lavaan takes from the data (`exo` in the parameter table) is
    drawn, although it is not a free parameter.
  - Places of the attached nodes: around the free side of the variable, away from lines and other nodes.
- **Evidence:** `test-plot_cfa.R` compares the values with `lavaan::parameterEstimates()` and
  `lavaan::standardizedSolution()` and checks which nodes the edges connect. Dragging was tested with
  real mouse input in a browser, not by the package tests.
- **Decided by:** the maintainer.

### 48. `plot_cfa()`: arrows of regressions point to the outcome

- **Date:** 2026-12-29.
- **Decision:** for `y ~ x` the arrow goes from the predictor `x` to the outcome `y`, in every layout.
  Label, tooltip, width and opacity stay the same.
- **Why:** the arrow pointed from the outcome to the predictor, the opposite of the usual path diagram
  and of the model. The code took the left side of every operator as the start of the arrow, which is
  right for `=~` only. The tree made the error easy to see.
- **Alternatives:** none considered; it was a bug.
- **Consequences:** the default diagram of every model with regressions changes. The positions do not.
- **Evidence:** `test-plot_cfa.R`, "arrows of regressions point from the predictor to the outcome".
- **Decided by:** the maintainer.

### 49. `plot_cfa()`: `groups = "tabs"`, variables that a group does not have

- **Date:** 2026-12-29.
- **Decision:**
  - A new last argument `groups = "separate"` (default) or `"tabs"`. `"tabs"` returns a list with one
    widget, with a tab for each group. A change of the group keeps positions, zoom and pan, and a node
    has one position for all groups. For single-group models both values are the same.
  - In both modes, a variable that the model of a group does not contain is left out in that group. A
    custom layout must still contain the variables of all groups.
  - htmlwidgets is a new dependency (Imports), for `htmlwidgets::onRender()`.
- **Why:** separate diagrams are hard to compare. Variables of other groups were drawn as isolated nodes,
  as if they belonged to the model of the group.
- **Alternatives:**
  - passing on manual moves between the separate widgets. Not wanted;
  - returning the widget itself instead of a list with one element. Not chosen, so that the type of the
    result does not depend on the argument.
- **Consequences:** visNetwork imports htmlwidgets, so users install nothing new.
- **Details of the implementation**, chosen by the implementer: the first view fits all groups, so the
  first group can leave some space empty. Titles of visNetwork are HTML; group labels are escaped there.
- **Evidence:** `test-plot_cfa.R` compares the data of the tabs with the separate diagrams and with
  lavaan. Changing the group and dragging were tested with real mouse and keyboard input in a browser,
  not by the package tests.
- **Decided by:** the maintainer.

### 50b. `plot_cfa()`: circles of latent variables have one size

- **Superseded in part by 86** (`node_style` can change shape, size and font) **and by 110** (the diameter is 100, and circles can
  grow with their label); that they have one size by default is still valid.
- **Date:** 2026-12-29.
- **Decision:** all latent variables are circles with a diameter of 88 units, in every layout and group.
  The font size of the label is 40 as before, or smaller if the label would not fit. Boxes, residuals and
  triangles do not change.
- **Why:** vis.js made the circle as large as its label, so factors of the same model had different sizes
  (52 to 74 units for `txt` and `spd`), which suggests a difference that does not exist.
- **Alternatives:** measuring the text in the browser. Not chosen by the implementer: a table of character
  widths in R is enough for labels of at most three characters, and it can be tested.
- **Consequences:** the default diagram changes. The positions of the variables do not. In the layout
  `"auto"`, larger circles can cover a little more of the short lines.
- **Details of the implementation**, chosen by the implementer: the exact diameter, and the distance of
  at least 5 units between text and border.
- **Evidence:** `test-plot_cfa.R` (the same size for all labels, a smaller font for wide ones). The
  diameters were measured in a browser for names from `g` to `WWW`, not by the package tests.
- **Decided by:** the maintainer.

### 51. `plot_cfa()`: `layout = "tree"` is the default

- **Date:** 2026-12-29.
- **Decision:** the default of `layout` is `"tree"` instead of `"auto"`. This replaces the default in
  entry 46b. If `layout` is not given and the model has no latent variables, `"auto"` is used without a
  message, so that `plot_cfa(fit)` keeps working for path models. `layout = "tree"` given for such a
  model is still an error. `direction` given together with the fallback is ignored with a warning.
- **Why:** the tree is the most common diagram for a CFA.
- **Alternatives:** keeping `"auto"`, so that the default diagram keeps its look (entry 46b).
- **Consequences:** the default diagram of every model with latent variables looks different from version
  0.1.0. `layout = "auto"` gives the former arrangement.
- **Evidence:** none beyond common practice. `test-plot_cfa.R` checks the default and the fallback.
- **Decided by:** the maintainer.

### 52. `plot_cfa()`: composites (`<~`) and models without standard errors

- **Date:** 2026-12-29.
- **Decision:**
  - For `f <~ x1 + x2` the arrows go from the indicators to the composite `f`. Value, tooltip, width and
    opacity are like those of the other paths, on the same common scale.
  - If lavaan gives no standard errors, the diagram shows the estimates. The tooltips leave out the
    standard error, the interval and the test, also for the variances and intercepts of the variables.
- **Why:** both were bugs. The indicators of a composite had no connection to it, and `plot_cfa()`
  stopped with `se = "none"`.
- **Alternatives:** adding the missing columns in `parameter_estimates()`. Not chosen by the implementer,
  because it would change the output of an exported function.
- **Consequences:** the diagrams of models without `<~` and with standard errors do not change.
- **Details of the implementation**, chosen by the implementer:
  - In the tree, the indicators of a composite are in the row of the observed predictors, above it. A
    composite without `=~` stands below their middle, at the end of the row of the factors. Its
    variance and intercept are drawn below it.
  - On the circle, the indicators follow their composite. The hidden edges between neighboring items
    (layout `"auto"`) are not added for them: lavaan 0.7-4 has covariances between the indicators,
    which hold them together.
  - A composite that is not the outcome of a regression has a variance (a loop), not a residual, since
    it is an exact weighted sum of its indicators.
- **Evidence:** `test-plot_cfa.R` compares the weights with lavaan and the variance of a composite with
  that of the weighted sum. The nodes, edges and titles of 13 models without `<~`, each with 7
  combinations of arguments, were identical before and after the change (compared by a script that
  is not in the repository). The diagrams were looked at in a browser.
- **Decided by:** the maintainer asked for both fixes; the details as stated.

### 53. `plot_cfa()`: lines, values and loops can be dragged

- **See also:** entries 88 (the ends of the lines can be dragged too) and 95 (color, width and value of lines).
- **Date:** 2026-12-29.
- **Decision:** without a new argument, in every diagram:
  - dragging a value moves it along its line; dragging a line changes its curvature; dragging a loop
    moves it around the variable. Where the drag starts decides which of these it is;
  - what can be dragged is highlighted under the pointer. A click selects a line, which then has a
    handle for the curvature. A double click restores the line;
  - the wheel still zooms, also with a selected line;
  - an edit holds for all groups of `groups = "tabs"`, like a moved variable.
- **Why:** the automatic arcs and the places of the values cannot suit every model.
- **Alternatives:**
  - the wheel for the position of the value. Not chosen: it already zooms, and dragging also works
    with a touchpad;
  - a key (Ctrl or Shift) that switches between value and curvature. Not chosen: nobody would find it
    in a diagram sent as an HTML file, touch screens have none, Shift already selects a rectangle, and
    Ctrl with a click opens the context menu on a Mac;
  - one drag of the value for both. Not chosen: it is hard to change only one of the two.
- **Consequences:** a drag that starts on a line no longer moves the view. The changes are lost when
  the diagram is drawn again; exporting them to R was discussed as a separate step.
- **Details of the implementation**, chosen by the implementer: values snap to the middle and lines to
  straight within 5 pixels, loops move in steps of 5 degrees, and with touch only the selected line
  can be dragged, so that moving the view does not bend lines by accident.
- **Evidence:** tested with mouse and touch input in headless Chrome by scripts that are not in the
  repository: all three kinds of drags, the layouts `"tree"` and `"auto"`, short lines, change of the
  group, double click, and that variables and the view can still be moved. The package tests only
  check that the code and the table of angles are in the widget.
- **Decided by:** the maintainer asked for the function and agreed to the proposal discussed before it;
  the details as stated.

### 54. `plot_cfa()`: `colors` for positive and negative values

- **Date:** 2026-12-29.
- **Decision:** a new last argument `colors = c("black", "black")`: the color of the lines of positive
  and of negative estimates. One pair holds for loadings, weights of composites, regressions and
  covariances.
- **Why:** the sign was visible only in the value.
- **Alternatives:** a pair for each type of path. The maintainer was told that there is one pair and
  can still ask for more.
- **Details of the implementation**, chosen by the implementer: variances and intercepts stay black,
  since the maintainer named only the paths and covariances. The names `positive` and `negative` are
  accepted in any order. Colors are converted to hexadecimal codes, because browsers do not know
  names such as `steelblue4`. Transparency is dropped; the opacity shows the size of the estimate.
- **Evidence:** `test-plot_cfa.R` compares the colors with the signs of the estimates. With the
  default, the data of the diagram do not change.
- **Decided by:** the maintainer (argument, default, one color per sign); the details as stated.

### 55. `plot_cfa()`: `export`, and a list as `layout`

- **Superseded in part by 78** (`curvature` in `edges` has no limits), **by 88** (`edges` has the further columns
  `from_angle` and `to_angle`), **by 93** (the default is `export = TRUE`) **and by 95** (columns for the look of single
  elements; `x` and `y` can be missing); the rest is still valid.
- **Date:** 2026-12-29.
- **Decision:**
  - A new last argument `export = FALSE`. `TRUE` adds the button "R code", which shows the current
    layout as code to be copied.
  - `layout` also accepts the list in this code: `type`, `nodes` (`id`, `x`, `y`) and `edges` (`edge`,
    `curvature`, `label`, `angle`). All elements are optional.
- **Why:** changes made with the mouse were lost with the next call, so an edited diagram could not be
  reproduced.
- **Alternatives:**
  - downloading a file. Not chosen: code in a script is reproducible without a second file, and it is
    not known whether the Viewer of RStudio allows downloads;
  - a second argument for the edits. Not chosen: positions and lines belong together;
  - exporting only positions. Not enough: the arcs within a row of the tree depend on `type`.
- **Consequences:** `edges` contains only lines that were edited. The others get the defaults of the
  installed version, which can change; the positions of all variables are in the code.
- **Details of the implementation**, chosen by the implementer:
  - Lines have the names of their parameters in lavaan syntax. `"x1 ~~ x1"` and `"x1 ~1"` in `nodes` are
    the residual and the intercept.
  - `curvature` has a sign, seen from the start of the line, because a line can bend to both sides.
    The argument `curvature` stays without a sign; it sets the size of the default arcs.
  - Names that the model does not have give a warning, not an error as in a data frame, so that a
    layout can be used for a similar model.
  - Positions are rounded to whole units.
- **Evidence:** five edited diagrams (tree, loops, `"auto"`, tabs, composites on a circle) were exported
  in headless Chrome, drawn again from the code and compared: the same nodes, lines and values within
  2 units, and the same code from the second diagram. The script is not in the repository.
  `test-plot_cfa.R` checks how the list is read.
- **Decided by:** the maintainer chose the export as R code after a proposal with this form of the list
  (`nodes`, `edges`) and an argument for the button; `type`, `angle` and the details as stated by the
  implementer.

### 56. `plot_cfa()`: button that saves the diagram as SVG

- **Superseded in part by 93** (the button is there by default); the rest is still valid.
- **Date:** 2026-12-29.
- **Decision:** `export = TRUE` also adds the button "SVG". It saves the complete diagram as it is shown,
  without the heading; with tabs, the shown group.
- **Why:** neither vis.js nor visNetwork has a vector output. `visNetwork::visExport()` writes PNG, JPEG
  and PDF files, and its PDF contains a picture made of pixels.
- **Alternatives:**
  - a JavaScript library such as canvas2svg. Not chosen: third-party code in the package, with its
    license, for about 20 methods that vis.js uses;
  - drawing the SVG in R. Not chosen: R does not know what was changed with the mouse, and the
    diagram would be drawn by two different programs;
  - a separate argument. Not chosen by the implementer: both buttons save an edited diagram.
- **Consequences:** saving without a click, as with `ggplot2::ggsave()`, is not possible.
- **Details of the implementation**, chosen by the implementer: the file has a transparent background
  (labels, boxes and circles are white), the heading only as the title of the document, and the name
  `plot_cfa.svg` or `plot_cfa_<group>.svg`.
- **Evidence:** five diagrams were saved in headless Chrome (tree, loops, `"auto"`, tabs, composites on a
  circle) and compared with the canvas pixel by pixel at the scale 1: the mean difference was at most
  0.04 of 255. The scripts are not in the repository. Other programs than Chrome were not tried. The
  package tests only check that the code is in the widget.
- **Decided by:** the maintainer asked for the function and agreed to a converter without a library and
  to a button that an argument turns on; the details as stated.

### 57. `plot_cfa()`: symmetric arcs, and `skew`

- **Superseded in part by 78** (`skew` has no limits; the rest is still valid).
- **Date:** 2026-12-29.
- **Decision:** arcs are symmetric. Dragging a line along its direction lets it lean to one of its ends; the
  list for `layout` has the optional column `skew` for this, from -0.5 to 0.5.
- **Why:** the arcs of vis.js (`curvedCW`, `curvedCCW`) lean to one end, and how much depends only on the
  curvature: with the curvature 0.35 the control point is at 0.58 of the way between the variables,
  with 0.8 at 0.28 and with 1 at 0. This has no meaning in a path diagram, and dragging could not
  change it.
- **Alternatives:** symmetric arcs without `skew`. Not chosen by the maintainer: an arc sometimes has to
  avoid something on one side.
- **Consequences:** the default arcs change a little; their height for a given `curvature` does not. The
  curves of covariances in the layouts `"auto"` and `"circle"` without `curvature` (`diagonalCross` of
  vis.js) stay as they are until they are edited.
- **Details of the implementation**, chosen by the implementer: a dragged line stops at the symmetric
  form within a few pixels; a straight line has no skew.
- **Evidence:** measured in headless Chrome: all control points of a tree are at 0.5 of the way, a dragged
  line stays within 2 pixels of the pointer, and five edited diagrams, some with a skew, are the same
  when they are drawn from their exported code. `test-plot_cfa.R` checks the formula in R and how
  `skew` is read.
- **Decided by:** the maintainer; the details as stated.

### 58b. `plot_cfa()`: values at the middle of the visible line, frame, Shift for several nodes, grid

- **Superseded in part by 93** (the button for the grid is there by default; lines, their ends and values snap to the grid
  too, not only nodes; values that overlap are not in the middle of their line; a dragged value has five stops, and beside a
  node it is drawn above it); the rest is still valid.
- **Superseded in part by 99** (the units of the grid are an argument); whether it is shown is still not one.
- **Date:** 2026-12-29.
- **Decision:**
  - The value of a line is at the middle of what can be seen of it, from border to border including the
    arrowheads. `label` in the list for `layout` is a share of the same length.
  - A thin gray frame shows the drawing area, in every diagram.
  - Shift and a click, or a rectangle drawn with Shift, selects several nodes, which then move together.
  - With `export = TRUE`, the button "Show grid: on/off" shows a grid to which moved nodes snap. It is
    off at first and never part of the SVG file.
- **Why:** vis.js puts the value halfway between the center of the first variable and the base of the
  arrowhead. The distance from the middle of the visible line is nearly constant, about half the radius
  of the circle plus half the arrowhead, so it was most apparent on short lines. The rest makes it
  easier to arrange a diagram by hand.
- **Alternatives:** an argument for the grid. Not chosen by the implementer: it is a tool for editing, and
  its use depends on the moment, not on the call; it is also of little use without the buttons
  that save the result.
- **Consequences:** the values of loadings and regressions move a little towards the arrowhead. A `label`
  that was exported by an earlier development version means a slightly different place.
- **Details of the implementation**, chosen by the implementer:
  - Values are drawn over the arrowheads, which would cover them on very short lines, but behind the
    variables, whose names matter more.
  - Lines of the grid every 25 units, every fourth one darker. The default places of the layouts are not
    all on them; a node snaps when it is moved, not when the grid is turned on.
  - The place of the dragged node snaps, and the other selected nodes keep their distances to it.
  - Only nodes that were selected with Shift have an outline, so a simple click looks as before.
- **Evidence:** real mouse input in headless Chrome. In four diagrams, the values of all straight lines were
  within 2.3 units of the middle between the two borders. Selecting, moving together (with attached
  nodes), snapping, the change of the group and an SVG file that is the same with and without the
  grid were checked there too. The package tests only check that the code is in the widget.
- **Decided by:** the maintainer asked for all four, and for a grid that is not saved and has a button; the
  details as stated.

### 60. `plot_cfa_mi()`: modification indices as a layer of the path diagram

- **Superseded in part by 93** (other controls: the model can also be faded, and values of lines that are not
  significant can be shown; values that overlap leave their default place); the rest is still valid.
- **Date:** 2026-12-29.
- **Decision:** a new exported function `plot_cfa_mi(fit, y, op, p_adjust, level, delta, ...)`:
  - the modification indices are lines over the diagram of `plot_cfa()`, with a switch between *Model*,
    *Model + MI* and *MI* in the diagram;
  - indices that are not significant are pale, and a button hides them;
  - width and value show the index or the standardized EPC, also switchable in the diagram;
  - `y`, `op`, `p_adjust`, `level` and `delta` have the names, defaults and meaning of
    `modification_plot()`. `...` takes the arguments of `plot_cfa()`, whose interface does not change.
- **Why:** the plots and tables of the indices name parameters; the diagram shows where they are in the
  model.
- **Alternatives:**
  - an argument `show_mi` of `plot_cfa()`, with `...` for `modification_indices()`. Rejected: the settings of
    the indices would be hidden in `...`, and misspelled arguments would need a check of their own;
  - only the layer, without a switch. Rejected: the diagram can be too full;
  - only a switch between the model and the indices. Rejected: the two could not be seen together;
  - drawing only the N largest indices, or only those with p < .05 without a correction. Rejected in
    favour of drawing all and marking the significant ones.
- **Consequences:** the view *Model* leaves room for the arcs of the indices, so it can be a little
  smaller than the diagram of `plot_cfa()`. Positions and lines are the same.
- **Details of the implementation**, chosen by the implementer:
  - The colors are those of `modification_plot()`. Opacity: 1 for significant lines, 0.2 for others, 0.5
    for all where there are no tests (ULS, DWLS), which then have no values and no button.
  - Widths from 1 to 5, one scale for all groups and per statistic, separate from that of the model.
  - Only lines between two variables are drawn. The caption names other parameters that are significant.
    The correction covers the whole table in any case.
  - Lines between the same two variables get different curvatures; the lines of the model keep theirs.
    Outside the tree, covariances are arcs with the curvature 0.2 unless `curvature` is given.
  - In trees to the right or left, arcs are higher than those of the model, so that they pass beside
    the boxes. The alternative, more space between the boxes, would change the layout of the model.
  - The values of added loadings and regressions are at 0.7 of the line, not at its middle, where
    they covered the values of the model's loadings.
  - In the exported R code, a fixed parameter that has two lines gets the mark `[MI]` for the line of
    its index. `plot_cfa()` ignores it, like the other added lines, with the warning about unknown names.
  - Arguments in `...` must have the full names of the arguments of `plot_cfa()`.
  - The buttons of `export = TRUE` move into the row of the controls, so they cover nothing.
- **Evidence:** `test-plot_cfa_mi.R` compares values, signs and p-values with `lavaan::modindices()` and the
  nodes and lines of the model with `plot_cfa()`, and checks that lines between the same variables do
  not coincide. The data of the widgets of `plot_cfa()` were identical before and after the change in 196
  calls (14 models, 14 combinations of arguments). Real mouse and keyboard input in headless Chrome:
  switching the view, the statistic, the pale lines and the group keeps positions, zoom and edits;
  hidden lines have no tooltip; dragging and double click work for the added lines; an edited diagram
  drawn again from its R code was the same within 3 units and gave the same code. With 30 items (495
  added lines), a switch took 30 to 75 ms. The scripts are not in the repository. blavaan was not
  installed, and other browsers and the viewer of RStudio were not tried.
- **Decided by:** the maintainer: the layer with a switch, pale lines with a button that hides them, both
  statistics, and an own function. The details: the implementer.
- **See also:** entry 69 adds a view of the equality constraints. Entry 85: the significance level is now the
  argument `alpha`, by default `1 - level`. Entry 88: ends of the lines.

### 78. `plot_cfa()`: `scale_lines`, stars and intervals on the lines, `value_size`, curves without limits

- **Date:** 2026-12-31.
- **Decision:** six new last arguments, which `plot_cfa_mi()` accepts too:
  - `scale_lines = "both"`, `"width"`, `"opacity"` or `"none"`, for all lines or by operator;
  - `stars = FALSE` and `star_levels = c(0.05, 0.01, 0.001)`: stars directly after the estimate;
  - `ci = FALSE`: the confidence interval on a second line below the estimate;
  - `stars` and `ci` also take operators, independently of each other: `"=~"`, `"<~"`, `"~"`, `"~~"` (covariances
    and loops of variances) and `"~1"`;
  - `level = 0.95` for these intervals and all intervals in the tooltips of the model. In `plot_cfa_mi()` it is
    the existing argument `level`, which now holds for the intervals of the model too;
  - `value_size = 14`: the font size of all values on lines, also of the added lines of `plot_cfa_mi()`.

  `curvature` and `skew` have no limits any more, neither as arguments, nor in a list for `layout`, nor with
  the mouse.
- **Why:** the maintainer asked for a choice of what shows the size of the estimates, for significance and
  intervals without the mouse, and could not drag a line as far as needed. The values, above all with
  intervals, were too small in a small window.
- **Alternatives:** higher limits for the curves. Not chosen: any limit is arbitrary, and a double click restores
  a line that went too far.
- **Consequences:**
  - The diagrams of all calls without the new arguments are the same as before, also saved layouts: the height of
    a curve has the same formula up to the curvature 1.
  - In `plot_cfa_mi()` with another `level` than 0.95, the tooltips of the model have other intervals than
    before.
  - With `ci = TRUE` the arrows of intercepts can be longer, so that the values have room.
- **Details of the implementation**, chosen by the implementer:
  - The scale is computed from all lines before `scale_lines` is applied, so the other lines do not change.
    A line has the width 2 or the opacity 1 where it is not scaled. The arrows of variances and
    intercepts, the added lines of `plot_cfa_mi()` and its view *Constraints* are not concerned.
  - Stars: strictly below the level. The p-values are those of the displayed type of estimates and not
    corrected for multiple testing, as in the tooltips; the help page says so.
  - Fixed parameters have no stars and no interval. The circles of residual variances have no room for
    them. A model without p-values or intervals gives one warning.
  - A text below the diagram explains stars and brackets. `plot_cfa()` has it only with `stars` or `ci`.
  - `value_size` is one number for all kinds of lines, in the units of the diagram. 14 is the size that vis.js
    has used so far. Values above 14 get more room around the variables, but the variables keep their
    distances, so large intervals of neighboring loadings overlap in the tree downwards or upwards. The
    numbers in the circles of residual variances are not concerned.
  - Operators that the diagram does not have are ignored, as in `scale_lines`. The tooltips always show
    the interval. The text below the diagram explains only what a drawn value can have, the stars also if
    nothing is significant, and names the kinds if others are left out ("only for loadings (=~)"), because a
    value without stars would look like one that is not significant.
  - Beyond 1, the height of the control point is the curvature itself times the distance, which continues
    the formula of vis.js without a jump.
  - vis.js finds the wrong border and direction of the arrowhead for curves that cross their own variable.
    They are corrected only above the former limits, so that no existing diagram changes.
- **Also corrected:** the help page said that width and opacity show the *standardized* estimate. They have
  always shown the displayed one. The text was changed, not the computation.
- **Evidence:** `test-plot_cfa.R` compares values, stars and intervals with `lavaan::parameterEstimates()` and
  `lavaan::standardizedSolution()`, also by group and for another `level`, and checks the formula of the curves.
  The data of the widgets of both functions were identical before and after the change in 280 calls, and eight
  diagrams were the same pixel by pixel in headless Chrome. There, with real mouse input, lines were dragged
  to curvatures up to 4.3 and skews up to -4.1: they stayed within 11 pixels of the pointer, the arrowheads ended
  at the border of the variable, and the diagram drawn again from its R code was the same. The scripts are not
  in the repository. Other browsers and the viewer of RStudio were not tried.
- **Decided by:** the maintainer (2026-12-31: the arguments, their defaults, among them `value_size` and the operators in `stars` and `ci` after a
  first look at the result, and curves without limits); the
  implementer (details).
- **See also:** entry 85: `plot_cfa_mi()` has `alpha` for the significance level, so `level` can be the confidence
  level alone; entry 97 for the style, background and angle of the values.

### 86. `plot_cfa()`: `node_labels` and `node_style`

- **Superseded in part by 97** (labels can have a few marks of Markdown; `font_style`) **and by 110** (usual sizes of boxes and residuals,
  `text_fit`); the rest is still valid.
- **Date:** 2026-12-31.
- **Decision:** two new last arguments, which `plot_cfa_mi()` accepts too:
  - `node_labels = NULL`: own labels as a named vector or list, or a function of the names. They are plain text,
    never abbreviated, and `"\n"` starts a new line. Unknown names give a warning. Tooltips, texts, warnings and the
    exported R code keep the names of the model;
  - `node_style = NULL`: a list with `latent`, `observed`, `residual` and `intercept`, each with any of `shape`,
    `width`, `height`, `font_size`, `font_color`, `border_width`, `fill` and `border`. What is not given stays as it is.
    Sizes are those that are drawn, without the border. The font adapts to a fixed size, unless `font_size`
    is given. Intercepts stay triangles and have only `width`, `border_width`, `fill` and `border`.
- **Why:** the names of the model are often codes that a reader of a figure does not know, and abbreviations of
  three characters say little. Journals and other programs draw latent variables as ellipses.
- **Alternatives:** none recorded for the interface. For the drawn size, the options of vis.js (`widthConstraint`,
  `heightConstraint`, `margin`) were not chosen by the implementer: they are only minimums, an ellipse gets its
  size from the text, and a text that sticks out would enlarge the node.
- **Consequences:** without the arguments, the data of the diagrams do not change. The exported R code does not contain
  the arguments, so they have to stay in the call.
- **Details of the implementation**, chosen by the implementer:
  - Default sizes of the other shapes: latent ellipses 120 x 70 and boxes 100 x 60, observed ellipses 120 x 60 and
    circles 70, residual ellipses 60 x 36. Boxes of observed variables and residuals, and circles of residuals, grow
    with their text. If only one of width and height is given, the other one keeps its default.
  - The largest fonts are the usual ones (40, 30 and 16), so a larger node alone does not enlarge the text.
  - `node_style` applies to all nodes of a kind. Two different values for the size of a circle are an error that
    recommends the ellipse.
  - Short labels of boxes are padded with spaces to 8 characters, as the default ones are, but by the same number
    on both sides.
  - In the tree and on the circle, large nodes get more distance; smaller ones not less. Default arcs beside larger
    nodes are higher. The layout `"auto"` and given coordinates do not change.
  - The width of the border is that of vis.js: the same on the screen at every zoom.
  - Loops at nodes that are flatter or narrower than 40 units have a smaller radius, because a loop of the usual size
    could enclose the node without meeting it.
- **Also changed:** in all diagrams, a click or a drag beside a circle, in the corner of the square around it, no longer
  hits the circle. The tooltips did this already.
- **Evidence:** `test-plot_cfa.R` and `test-plot_cfa_mi.R` check labels, sizes and colors in the data, distances, and the
  ends of the lines. The data of the widgets of both functions were identical before and after the change in 308
  calls, and seven diagrams without the arguments were the same pixel by pixel in headless Chrome. There, 21
  diagrams with all shapes of all kinds of nodes, small and large, were measured: the drawn sizes were the
  requested ones, and the arrowheads ended within 2 units of the border, except between nodes that overlap in the
  layout `"auto"`. The same holds for all loops of five diagrams at 72 angles. An edited diagram drawn again from
  its R code was the same within 1 unit. The scripts are not in the repository. Other browsers and the viewer of RStudio were not tried.
- **Decided by:** the maintainer (2026-12-31: the arguments, their names, elements and defaults); the implementer
  (details).
- **See also:** entries 46b, 50b and 58b for the layouts, the usual circles and the grid, 95 for single nodes, and 97
  for font styles and Markdown in labels.

### 88. `plot_cfa()`: loadings end at the sides of boxes, and the ends of all lines can be dragged

- **Date:** 2026-12-31.
- **Decision:**
  - In trees to the right or left, the arrows of loadings end in the middle of the left or right side of the boxes, also
    those of the added loadings of `plot_cfa_mi()`. Trees down and up and all other layouts do not change. (Superseded in
    part by entry 93: arcs within a column have such ends too, and dragged ends have eight stops, not four.)
  - The start and the end of every line between two nodes can be dragged along the border of the node, with a stop in
    the middle of the sides. A selected line has a handle at both ends, which comes first where several lines end. A
    double click restores the default.
  - The places are in the SVG file and in the R code, as the optional columns `from_angle` and `to_angle` of
    `edges` in a list for `layout`: degrees like `angle`, 0 = right, 90 = up.
  - Layouts that were saved as R code from a tree to the right or left get the new ends too.
- **Why:** the arrows pointed to the centers of the boxes, so the outer ones ended at the upper or lower side of
  wide boxes. No automatic rule suits every model, so the user can change each end.
- **Alternatives:**
  - side ends only for boxes that are wider than usual. Not chosen by the maintainer, who was
    told that the usual trees to the side then change a little too;
  - an element `side_ends` in the R code, without which a saved layout keeps the former ends. Rejected by the
    maintainer: the package has hardly any users yet.
- **Consequences:** diagrams with `direction = "right"` or `"left"` look different. The code contains only ends that the
  user moved. A straight line runs behind its node if its end is moved to the far side; the arrowhead is then turned and
  points to the border from outside.
- **Details of the implementation**, chosen by the implementer:
  - The angle is measured in the node scaled to a square or circle. 45 is then the corner of every box, and the place
    stays in proportion if the size of the node changes.
  - The shape counts, not the kind of the variable: factors drawn as boxes get the side ends too, observed variables
    drawn as circles or ellipses do not. The side is the one that faces the factor, also after a variable was
    moved. If the factor is above or below the box, no side faces it, and the line points to the center as before.
  - The short arrows of residuals and intercepts and the loops have no movable ends. `from_angle` and `to_angle` for them
    are ignored with a warning.
  - The columns follow the line as it is drawn: `y ~ x` starts at `x`. In a covariance that is written in the other order
    than in the model, they are swapped, as the sign of the curvature is.
  - Curvature and skew are measured between the places where the line ends. When an end is moved for the first time,
    they are converted, so that the curve hardly jumps; the code then contains a curvature too.
  - Without a selection, an end can be dragged only if no other line ends within 9 pixels and the line is at least
    40 pixels long, and hardly from inside the node, so that small boxes and short lines can still be moved and bent.
- **Evidence:** `test-plot_cfa.R` and `test-plot_cfa_mi.R` check which lines get the ends, and how the columns are read.
  Of the data from 322 calls of both functions, only those of trees to the right or left changed, and there only by the
  new column. Real mouse input in headless Chrome: ends of loadings, regressions, covariances, residual covariances and
  lines of the indices at boxes, circles and ellipses were dragged at scales from 0.22 to 0.9; bending, values, loops, moving nodes
  and the selection with Shift still worked, also at boxes of 14 x 6 pixels. Eight edited diagrams drawn again from their R
  code were the same within 1.1 units and gave the same code. The SVG files differed from the canvas by at most 0.07 of 255
  on average. Two diagrams downwards were the same pixel by pixel as before. The scripts are not in the repository. Other
  browsers and the viewer of RStudio were not tried.
- **Decided by:** the maintainer (2026-12-31: the default for all boxes, dragging, saving, and that saved layouts change
  too); the implementer (details).
- **See also:** entries 53, 55, 58b and 93.

### 93. `plot_cfa_mi()`: controls; both functions: `export = TRUE`, *Center*, places of the values, covariances, grid, ends of arcs

- **Date:** 2026-12-31.
- **Decision:**
  - Three groups of radio buttons replace the buttons of `plot_cfa_mi()`: *Model* (*Hide*, *Faded*, *Show*), *Added
    lines* (*MI*, *Std. EPC*, *Constraints*, *None*) and *Nonsignificant* (*Hide*, *Show*, *Show with values*). The
    diagram starts as before, and `y` still chooses the first statistic.
  - *Faded* makes the lines of the model pale and removes their values. They are dashed and have one width and one
    opacity, no longer scaled by the size of the estimate. In *Constraints*, the gray lines of the other parameters are
    dashed too. With *Faded* and *Hide*, residuals and
    intercepts get pale and lose their values, but stay, because added lines end there.
  - *Constraints* uses the lines of the model, so *Model* is disabled there and keeps its value.
  - `export = TRUE` is the default of both functions. `FALSE` leaves out the buttons for the grid, SVG and R code.
  - A new button *Center*, also with `export = FALSE`, centers what is shown and fits it to the window.
  - Covariances are solid in both functions. Dashed always means a line of the model without results.
  - In both functions, values that overlap move apart along their lines. All others stay in the middle of their line (or
    at 0.7, entry 60), and so do those that the user placed.
  - While the grid is shown, lines, their ends and values snap to it as well as nodes.
  - A dragged end of a line has stops every 45 degrees, in boxes in the middles of the sides and at the corners. This
    changes entry 88, which had only the four middles. A dragged value has stops at 0.1, 0.25, 0.5, 0.75 and 0.9 of the
    visible line, not only in the middle.
  - In trees to the right or left, arcs between boxes of the same column (covariances and regressions, of the model and
    of the indices) start and end in the middle of the free side. This changes entry 88. Trees down and up do not change.
- **Why:** the former switch could only show or hide the model, and the values of lines that are not significant were
  only in the tooltips. The buttons that save an edited diagram appeared only for users who knew the argument. `fit()` leaves room for all groups
  and views, estimates sizes and never enlarges, so a diagram edited by hand was not centered well. With values of all
  indices, many covered each other. Faded lines with different widths could be taken for added lines, and dashed
  covariances for faded ones. Arcs pointed to the centers of the boxes, so those between close indicators left them at
  the upper and lower side, others at the free side, and their arrowheads and values crowded the gaps.
- **Alternatives:** the name *Fit* for the new button. Rejected: it could be confused with the fit of the model.
- **Consequences:** every diagram of `plot_cfa()` has the buttons unless `export = FALSE`. All of them contain the code
  that writes SVG, because *Center* measures its drawing.
- **Details of the implementation**, chosen by the implementer:
  - The three groups are in one row that wraps in narrow windows, followed by the buttons. With tabs and without these
    controls, the buttons are beside the tabs or the heading, or above them if there is not enough room.
  - Faded lines have the width 1.5, the opacity 0.35 and their own color (`colors`), so the sign can still be seen. The
    gray lines beside the constraints have the width 1 and are a little darker than before, because dashes look paler.
    Pale nodes keep a quarter of the contrast of their colors and stay opaque.
  - Without an index to draw, the control *Model* is missing: there are no added lines for which it could make room.
  - The state of the controls is not in the R code.
  - *Center* leaves a margin of 16 pixels and enlarges to 150% at most, where names and values are large
    already. It counts only the shown group and the lines that are not hidden. It then follows changes of the window size
    until the view is moved or zoomed. The first view after loading does not change.
  - Values count as overlapping if the white border around one reaches the text of the other, since it hides digits.
    The most important one takes its place first: placed by the user, significant results, the model, not significant.
    Then each takes the closest place from 15% to 85% of its line where no text is hidden, neither by a value nor by a
    node, no border touches a text and there is no arrowhead. Without one, it accepts in this order: an
    arrowhead, above which it is then drawn, 5% to 95% of the line, a border that touches, and last the place with the least hidden text. Before
    that, up to two values that are not more important move out of its way. Loops keep their place, and so do values
    that overlap no other one, also on a node.
  - The places are computed after changes, not while something is dragged. They are not in the R code, but the same when
    the layout is drawn from it.
  - Grid: the middle of a symmetric curve snaps across its direction to the next line; of a leaning curve, the dragged
    point snaps to the next crossing. Ends snap to the crossings of grid and border, values to those of grid and line. The
    stops without the grid (straight, symmetric, those of ends and values) come first when they are close. A node
    without a line of the grid across it has free ends. Loops keep their steps. Switching the grid on moves nothing.
  - Stops of ends and values attract from 6 and 5 pixels on the screen, but at most from a quarter of the way to the next
    stop, so that places between them can be reached on small nodes and short lines. A value that the user places
    beside a node is drawn above the node and the arrowheads, so it stays readable; before, it was behind the node
    (entry 58b). On a selected line it can be dragged even where it lies under the handle of an end. An arrowhead at a corner that
    would lie on its node points along the diagonal.
  - Ends of arcs: the side is the one to which the arc bulges, also after the user has bent it to the other side. A straight
    line points to the centers. Circles, ellipses and residuals keep the usual end, and so does a box that was moved so
    far that the arc would come from behind it. A place given by the user stays.
  - These arcs are 14 units and 0.175 of their length high, instead of 0.176 of the length measured from the centers. Neighbors
    then have a visible arc with room for its value, and arcs of different length are apart. They are higher where a
    box between their ends is wider. `curvature` still sets the curvature of covariances.
  - Loops of boxes at which such arcs end are in the middle above or below the box, and arrows of intercepts end
    beside the middle of the side. In `plot_cfa_mi()`, the added arcs count too, so loops and intercepts can have another
    place than in `plot_cfa()`; the variables have the same. With intervals and loops, neighbors in a column are at
    least 90 units apart, 10 more than before, in both functions.
  - The text below the diagram explains the value on the lines of the constraints whenever there are tests, not only
    if a drawn line is significant.
- **Evidence:** the data of 322 calls of both functions with `export` given: nodes, titles and warnings were identical, the
  edges of `plot_cfa_mi()` had only the new columns for *Show with values*, and five texts below the diagram the
  explanation above. `test-plot_cfa_mi.R` compares the new values with lavaan and `constraint_tests()`. After
  the second part, only the missing column `dashes` and the word "dashed" in the texts had changed in these calls. Real
  mouse and keyboard input in headless Chrome: 168 combinations of the controls in seven diagrams had the expected lines, values
  and colors and left positions and view alone, also after a click on a node, an edit and a change of the group. *Center*
  was measured in nine diagrams (trees in all directions, circle, tabs, large and tiny ones), after panning, zooming,
  moving a node far away, bending a line strongly and at five window sizes: nothing was cut off, and opposite margins
  differed by at most 6 pixels. Overlapping pairs of values, counted by their rectangles in 21 diagrams and up to 5 views:
  up to 78 before (30 items, all standardized EPCs of the loadings) and none after; only values that had overlapped had
  moved. No moved value was partly behind a node; a first version, which preferred a node to a border that touches, had
  up to 9 of them. No arrowhead lay over a moved value either (up to 12 in that version), but in dense places some of
  these values cover arrowheads. In the densest diagram (intervals and all indices in a tree to the right), 13 pairs were still so
  close that a border touches a neighbor, and none since the arcs leave the boxes at one side. The search took up to 12 ms with 18 to 160 values, about 20 ms in the densest
  diagram (78 values) and about 65 ms with 595. With the grid, lines, ends and
  values were dragged in twelve diagrams (boxes, circles, ellipses, trees, circle, `"auto"`, tabs): all were within 1 unit
  of it, and drawn again from their R code they were identical. Ends of arcs: of 322 calls, only trees to the right or left
  changed. In 23 such diagrams (all indices, residual covariances, loops, intercepts, wide, narrow and
  different boxes, factors as boxes, regressions, groups, 30 items) and up to three views, all 5076 ends of arcs at boxes were in
  the middle of the outer side, before none. No arc crossed another box (before: 1023 did) or ended in a loop (133), and values
  covered 12 arrowheads instead of 368. Dragged across the column in seven cases, with and without the grid, each arc
  changed its ends once on each side of the straight line. Stops of ends: all eight and the places between them were
  reached at boxes of three sizes, circles and ellipses, at the scales 1 and 0.3, except for some that were less than 5
  pixels apart on the screen; no arrowhead at one of them, or at a corner given in the layout, lay on its node. The five stops of values and the places
  between them were reached on straight and curved lines from 44 to 1002 pixels. The scripts are not in the repository. Other browsers and the viewer of RStudio were
  not tried.
- **Decided by:** the maintainer (the controls, the default of `export`, the button and its name; that overlapping
  values move apart, dashed faded lines without scaling, solid covariances, the grid for lines, that arcs leave
  boxes at one side, the stops of ends and values); the implementer (details).
- **See also:** entries 55, 56, 58b, 60 and 69.

### 95. `plot_cfa()`, `plot_cfa_mi()`: the look of single elements is changed in a panel and saved in `layout`

- **Superseded in part by 97** (no button *Edit*: the panel opens at the click, does not take the focus and is missing with
  `export = FALSE`; more fields and columns) and **by 102** (values can be edited); the rest is still valid.
- **Date:** 2026-12-31.
- **Decision:**
  - A click on an element selects it and shows a small button *Edit* beside it. The button opens the panel *Override
    global settings*, which changes only what is selected, at once.
  - Variables: label, shape, width, height, font size and color, border width and color, fill. A change applies to all
    variables selected with Shift, except the label. Residuals and intercepts have the elements that `node_style`
    allows for them.
  - Lines of both kinds, loops, and arrows of residuals and intercepts: color, width, opacity, font size of the value,
    and whether the value is shown.
  - Neither the number on a line nor the one in a residual can be edited, so that the diagram never shows another
    estimate than the model.
  - *Reset* brings back the global look. A double click on a line restores everything about it, now also its look.
  - The changes stay when the group, the controls or the view change. They are in the SVG and in the R code: `nodes`
    in the list for `layout` has the optional columns `label`, `shape`, `width`, `height`, `font_size`, `font_color`,
    `border_width`, `fill` and `border`, and `edges` has `color`, `width`, `opacity`, `font_size` and `value`. `NA` is
    the global setting. `label` in `edges` is still the position of the value. Older lists keep working.
  - Changes by hand come first, then the arguments, then the usual look. In *Constraints* and *Faded*, lines of the
    model keep the color, width and opacity of the view. A hidden value stays hidden there, and its font size applies.
- **Why:** `node_labels` and `node_style` change all nodes of a kind, and lines had only global settings. Highlighting
  one factor or one path was not possible.
- **Alternatives:** none recorded for the interface.
- **Consequences:** a click on a line or a node now shows a button. Nothing else changes until something is changed.
  Every widget contains the code of the panel and the table of the widths of characters.
- **Details of the implementation**, chosen by the implementer:
  - The button is outside the element and its handles. The panel is in the corner of the drawing area where it covers
    the least of the element, not beside it, because it would then move with every selection. It stays open and
    follows further clicks; a click on an empty place, *Close* or Escape closes it. It and the panel of the R code
    close each other, because the code would not follow the changes.
  - After a click on a node, all others are pale. This ends when the panel opens, since the true colors must be
    visible, and the selected nodes get the blue outline of the selection with Shift.
  - An empty field is the global setting and shows the current value in gray; several nodes with different values show
    "different". Wrong texts are marked and change nothing. Colors have a color picker and a text field, because not
    every viewer is known to open the picker; names of colors in CSS are turned into hexadecimal codes.
  - *Reset* of a line leaves its curvature, ends and place of the value: it belongs to the panel, which does not have
    them.
  - If the size changes, the gap to the residual and the intercept stays, in the same direction, and other variables
    stay. The alternative, a new search for the best places, would move elements that the user did not touch.
  - Sizes from `node_style` hold for a node with another shape by hand. A circle has one size, in the panel (`Size`)
    and in the list, where two different values are an error as in `node_style`.
  - `x` and `y` in `nodes` can be missing: a color needs no place. The R code does so for residuals and intercepts at
    their default places, which then still follow their variable.
  - The label of a residual, and label, shape, height and font of an intercept are ignored with one warning.
  - `"x1 ~~ x1"` in `edges` is a loop or the arrow of a residual, so the two always have the same look.
  - In a tree to the right or left, a line ends at the side of a box only while the node is a box. A node that becomes
    a box by hand keeps the usual end, because the side also changes the default arcs, which would move without being
    touched.
  - The elements are drawn on a canvas and have no focus, so selecting one needs a mouse or a touch. The button and
    the panel work with the keyboard and have names for screen readers.
- **Evidence:** `test-plot_cfa.R` and `test-plot_cfa_mi.R` check how the columns are read, the errors and warnings,
  and the places of residuals and intercepts beside a node with another size. Without changes, the data of 322 calls
  of both functions were identical to those before, except for the new `onRender()` call, and in twelve diagrams the
  first drawing (pixel by pixel), the SVG and the R code were the same. Real mouse and keyboard input in headless
  Chrome: every field for variables of all shapes, residuals, intercepts, loadings, regressions, covariances, loops
  and arrows changed only its element (and what is attached to it), and *Reset* restored the drawing; wrong texts were
  marked and changed nothing. Shift, dragging, bending, ends, values, grid, double click, tabs, two diagrams on one page, touch
  and a window of 420 pixels worked with the button and the panel. In 101 combinations of the controls, groups and
  changes, all lines and nodes had the expected color, width and value. Eleven changed diagrams of both functions,
  drawn from their R code, had the same positions, sizes, colors, SVG and code. The scripts are not in the repository.
  Other browsers, real touch screens, screen readers and the viewer of RStudio were not tried.
- **Decided by:** the maintainer (2026-12-31: the points under "Decision"); the implementer (details).
- **See also:** entries 53, 55, 86, 93 and 97.

### 97. `plot_cfa()`, `plot_cfa_mi()`: font styles, background and angle of values, Markdown in labels, no button *Edit*

- **Date:** 2027-01-01.
- **Decision:**
  - The button *Edit* of entry 95 is gone. A click on an element opens the panel, and so does a selection with Shift. A drag
    does not. A click on an empty place, *Close* and Escape close it. It does not take the keyboard focus.
  - With `export = FALSE`, there is no panel, and a click highlights a node. Changes from `layout` are applied.
  - Font styles `"plain"`, `"bold"`, `"italic"` and `"bold.italic"`: `font_style` in `node_style` (not for intercepts) and
    as a column of `nodes` and `edges` in the list for `layout`, and the argument `value_style = "plain"`.
  - `value_background = 1`: the opacity of the white background of the values, from 0 to 1; column `background` of `edges`.
  - `value_angle = 0`: degrees from -180 to 180, counterclockwise, or `"along"` for values parallel to their lines, never
    upside down; column `value_angle` of `edges`, because `angle` is that of a loop. Loops stay horizontal with
    `"along"`, and a number turns their values too.
  - The tooltips of the variables say *Resid. Var* for endogenous variables of the group and *Var* for the others, by the
    rule of the drawn variances.
  - Own labels (`node_labels`, `layout`, the panel) can have `*italic*`, `**bold**`, `***both***`, `~subscript~` and
    `^superscript^`, and a backslash for the characters themselves. Abbreviated names are never interpreted.
- **Why:** the button was one click more than necessary. Publications need bold or italic names and indices such as
  F with a subscript. The opaque background cuts gaps into short lines, and horizontal values take more room beside steep
  lines than values along them. "(Resid.) Var" left open what is known.
- **Alternatives:**
  - For `export = FALSE`, the panel as in all other diagrams. Not chosen: nothing could be saved, and readers of a
    finished diagram would get it at every click.
  - The Markdown of vis.js (`multi`): it has neither subscripts nor superscripts, and its marks are others (`*bold*`, `_italic_`).
  - Underscores as marks for italic text. Not chosen: names of variables contain them.
  - HTML in labels. Not chosen: the canvas of vis.js cannot draw it.
  - Values that always run from the start of an arrow to its end (an extra value `"arrow"`). In a fan of arrows, the text
    of `"along"` starts at the arrowhead on some lines and at the tail on others, which the maintainer noticed. Rejected by the
    maintainer on 2027-01-01, `"along"` is enough: some numbers would be upside down and could be misread
    (0.66 as 0.99). The help page says that the direction of the text does not show that of the arrow.
- **Consequences:** with the default arguments, the data of the diagrams change only in the tooltips of the variables, and
  the drawing does not change. In labels that someone has given already, pairs of these marks are now interpreted.
- **Details of the implementation**, chosen by the implementer:
  - While the Shift key is held down, the panel is hidden, because it could cover the next node of the selection; it opens
    for all of them when the key is released. For 300 ms after a click, it lets clicks pass through, so that a double click
    restores a line also where a small window leaves no other place for the panel. It is in a corner that covers nothing of
    the element, or at another place if there is none.
  - Marks: a run of `*` is one mark, so `**a*` has no pair and stays as it is. Two or more `~` or `^` in a row are text,
    because of names such as `"x1 ~~ x1"`. Sub- and superscripts cannot contain each other.
  - Bold text counts as 10% wider when a font is fitted to a node, sub- and superscripts as 70% of the size. They do not
    change the height of a line.
  - Below the opacity 1, the background is one rectangle around the text and the outline that the letters have otherwise.
    The outline would be darker where it overlaps the rectangle.
  - The value turns around its middle. Loops move their turned value out of the way of the variable, as those with an
    interval do. Values that overlap move apart by the same rules, with the turned rectangles and at any opacity.
  - Lines within half a degree of the vertical all read from bottom to top, so that a value does not turn over when a
    variable is moved by a pixel.
- **Evidence:** `test-plot_cfa.R` checks the parser, the widths, the columns, errors and tooltips, `test-plot_cfa_mi.R` that the
  arguments are passed on. The data of 322 calls of both functions were identical to those before, except for the names of
  the variances in the tooltips, and so were the SVG and the first drawing, pixel by pixel, of eight diagrams. The parsers of R and of the
  browser gave the same result for 20,036 labels, most of them random, and the same sizes for 720 combinations of kind,
  shape, style and label. In headless Chrome with real mouse, keyboard and touch input, the panel opened and closed
  as described, covered nothing of the 346 elements that were clicked in six diagrams, and all double clicks in three small windows
  restored their line. Every new field worked with the keyboard, and the diagram drawn from its R code had the same SVG.
  In four diagrams with angles, the corners of all 103 values were hit inside and missed outside the turned rectangle,
  no two of them overlapped, and none was cut off, neither at first nor after *Center*. Seven diagrams with the new looks
  did not differ visibly between canvas and SVG. In 72 combinations of the controls and groups of `plot_cfa_mi()`, changes by hand kept
  their look. The scripts are not in the repository. Other browsers, real touch screens, screen readers and the
  viewer of RStudio were not tried.
- **Decided by:** the maintainer asked for these points on 2027-01-01 (no button, font styles, opacity, angle with a
  horizontal default, the names of the variances, Markdown); the names of the arguments and columns, `"along"`, no panel
  with `export = FALSE` and the marks were chosen by Claude; the implementer (details).
- **See also:** entries 53, 55, 78, 86, 93 and 95.

### 98. `plot_cfa()`, `plot_cfa_mi()`: where the values of residual variances and intercepts are, and labels such as "e" and "1"

- **Date:** 2027-01-01.
- **Decision:**
  - `value_place = c(residual = "node", intercept = "line")`: `"node"` puts the value into the circle or triangle, `"line"` on
    the arrow. One value for both or a named vector; what is not named keeps its default.
  - On the arrow, the value of a residual variance is like all others: stars, interval, `value_size` and the other
    arguments for values, and the columns of `layout$edges`. In a triangle, that of an intercept has neither stars nor an
    interval, like the numbers in circles; the text below the diagram says so.
  - `part_labels = c(residual = "e", intercept = "1")`: the text in nodes whose value is on the arrow, `""` for none, one for all or a
    function of the names of the variables. The labels are the same in all groups, and have the marks of entry 97.
  - A label for nodes that contain their value is ignored, with a warning only if the user gave it. Without the nodes, both
    arguments have no effect.
  - `node_style$intercept` also takes `font_size`, `font_color` and `font_style`, and `label` can be changed for single
    residuals and intercepts whose value is on the arrow.
- **Why:** path diagrams traditionally have "e" in the circles of residuals and "1" in the triangles of intercepts, and the
  estimates on the arrows. The circles have no room for stars and intervals.
- **Alternatives:** empty triangles by default, as in the development version before. Rejected by the maintainer on 2027-01-01: "1" is
  the traditional label.
- **Consequences:** with the default arguments, triangles of intercepts contain "1". Nothing else in the data of the nodes and lines
  changes, and neither do places and sizes. With both values on
  the arrows, items and rows of the tree are further apart when stars, intervals or a larger font need it.
- **Details of the implementation**, chosen by the implementer:
  - Circles with a label have 42 units, about the size of those with a value, whatever the label is; the font is fitted, up
    to 20. Triangles with a value are 63 units wide instead of 37, with a font up to 13, so that -12.34 is legible.
  - The text in a triangle has the same distance from all three sides. vis.js would draw it below the triangle.
  - Functions get the names of observed variables first, then the latent ones.
  - With the values of residuals on the arrows, all variables of a row of the tree with the same kinds of nodes have them in
    the same directions and distances, as in drawings by hand. Before, each variable got the best place for itself, which
    looked disordered with intervals (changed after a review of the first version). Only a variable where the
    common pattern overlaps something, such as an arc, has its own. With intervals in trees down and up, the residual is straight below the
    item with a longer arrow, and the intercept beside it, which needs less width than both side by side.
  - In the faded and hidden views of `plot_cfa_mi()`, labels get pale and values disappear.
  - The arrow of a node that contains the value has no fields about the value in the panel, and such columns are ignored.
- **Evidence:** `test-plot_cfa.R` compares the values, stars and intervals on the arrows and the numbers in the triangles with
  lavaan, and checks labels, sizes, warnings, `layout` and distances; `test-plot_cfa_mi.R` checks the texts below the diagram.
  The data of 322 calls without the new arguments were identical to those before, except for the "1" in the triangles, and so, before "1" was
  the default, were the first drawing and the SVG of eight
  diagrams. In headless Chrome, all four combinations of places were measured with four models (one with two groups), without
  stars, with stars, and with stars and intervals: 192 trees in the four directions, also for lines
  behind nodes. In the 96 with the values of residuals on the arrows, all items of a tree had one pattern, and the only overlap was an arc
  between factors that crosses the circle of a residual by 10 units, in two trees with intervals. With both values in the nodes,
  arcs and a loop touched the squares around nodes by 2 to 5 units. In the other two layouts, which make no room, there were 71 overlaps
  in 96 diagrams, 25 of them in the 24 with the default places. `test-plot_cfa.R` checks the common patterns and their coordinates. Panel, dragging, double click, tabs, the views of `plot_cfa_mi()` and a variance that is a loop in one group and a residual in
  the other were tried with real mouse and keyboard input; two edited diagrams had the same SVG when drawn from their R code.
  Canvas and SVG did not differ visibly in three diagrams. The sizes of R and the browser were the same for 1,344
  combinations. The scripts are not in the repository. Other browsers were not tried.
- **Decided by:** the maintainer asked for both arguments on 2027-01-01 and decided that "1" is the default label of intercepts; the
  names and the other defaults were chosen by Claude; the implementer (details).
- **See also:** entries 46b, 53, 55, 78, 95 and 97, and 110 for the sizes of residuals.

### 99. `plot_cfa()`, `plot_cfa_mi()`: the units of the grid are an argument

- **Supersedes** the rejected alternative "an argument for the grid" of entry 58b in part: whether the grid is shown is still not
  an argument.
- **Date:** 2027-01-01.
- **Decision:** `grid = c(step = 25, major = 4)`, a numeric vector with one or both names: the distance of the thin lines in units of the
  diagram, and how many of these units make a large one, whose line is darker. Everything that is moved snaps to the thin lines.
- **Why:** the steps of 25 units are too coarse for some diagrams and too fine for others.
- **Alternatives:** a field in the browser. Not chosen by the maintainer, for whom an argument is enough.
- **Details of the implementation**, chosen by the implementer: whole numbers of at least 1, because saved places are whole numbers.
  An unnamed number is an error, because it could be either of them. With `major = 1`, all lines are dark. Lines closer than 5 pixels are not
  drawn, except for some of the dark ones; things snap to all of them. The units are not in the R code of the
  layout, like the other arguments, and have no effect with `export = FALSE`.
- **Evidence:** `test-plot_cfa.R` checks that the units reach the browser, and the errors.
  In headless Chrome with a real mouse, nodes, curves, values and ends snapped with steps of 1, 5, 10, 25 and 100, at the zooms 1
  and 0.3, in trees down and to the right. With the defaults, the same drags on the grid gave the same lines and SVG as before in three diagrams.
- **Decided by:** the maintainer asked for the argument with these two units; its name and form were chosen by Claude.
- **See also:** entries 58b and 93.

### 100. `plot_cfa()`, `plot_cfa_mi()`: decimal places, and numbers without the zero before the point

- **Date:** 2027-01-01.
- **Decision:**
  - `digits = 2`, a whole number from 0 to 4: the decimal places of all numbers in the diagram, i.e. estimates and intervals on
    lines, values in nodes, modification indices and standardized changes.
  - `drop_leading_zero = FALSE`; `TRUE` or a vector of operators, as for `stars` and `ci`. A residual variance belongs to `"~~"`, an
    intercept to `"~1"`, wherever its value is, and an added line of `plot_cfa_mi()` to its operator.
  - Tooltips have `digits`, but at least 2, decimal places for estimates and intervals, and one more for standard errors. They always keep the zero;
    z and p-values do not change.
  - The values of the view *Constraints* have `digits + 1` significant digits, and `drop_leading_zero` applies by the operator of the
    line. They are differences in the units of the variables and had three significant digits before.
    The raw expected changes in the tooltips follow the same rule, with at least three.
- **Why:** journals ask for two or three decimal places. APA style leaves out the zero for statistics that cannot exceed 1 in absolute
  value, such as correlations, and it is usual for standardized loadings; raw estimates and intercepts keep it, hence the choice by operator.
- **Alternatives:** up to 10 decimal places. With 6, there were 64 overlaps in 16 trees with both
  values in the nodes and without intervals (8 with 2 decimal places), and the numbers are not readable; `parameter_estimates()` has them all. Fixed decimal places for the view *Constraints*:
  small differences would be 0.00, and the default would change.
- **Consequences:** with the defaults, the data and the places stay the same. With 3 or 4 decimal places, trees are wider, arcs beside residuals
  higher, and residuals and triangles that contain values larger. The layouts `"auto"` and `"circle"` make no room. A raw estimate that is exactly 100000
  is no longer written as 1e+05 on its line.
- **Evidence:** `test-plot_cfa.R` and `test-plot_cfa_mi.R` compare the numbers with lavaan. The data of 322 calls without the arguments were
  identical to those before. In headless Chrome, two models in the four directions with values on lines and in nodes, with and without stars and intervals, had
  54, 56 and 74 overlaps of values, nodes and lines with 2, 3 and 4 decimal places (120 diagrams each); 18 of the 74 were 1 unit between the
  rectangles around a circle and a triangle. Residuals and triangles whose size was changed in the
  panel had the same SVG when drawn from their R code, with 2 and 4. The scripts are not in the repository. Other browsers were not tried.
- **Decided by:** the maintainer asked for both arguments and the default of 2 on 2027-01-01; names, tooltips and scope were chosen by
  Claude; the maximum, the rule for the view *Constraints* and the sizes by the implementer.
- **See also:** entries 53, 55, 95 and 98.

### 102. `plot_cfa()`, `plot_cfa_mi()`: values can be edited by hand, with a warning and a note

- **Supersedes** the rule of entry 95 that the number on a line or in a node cannot be edited.
- **Date:** 2027-01-01.
- **Decision:**
  - The panel has the field *Value* for the whole text of a value (estimate, stars, interval) on a line or in a node, with Markdown. Empty or the
    same as the value is no edit. *Reset* and the double click on a line bring the estimate back. Tooltips keep it.
  - Before the first edit, the panel warns, with the buttons *Edit anyway* and *Cancel*. The warning returns until a value was really
    edited, also by `layout`.
  - As long as a value is edited, a red note below the diagram says so, with the button *Show which*. It is there with `export = FALSE` too. It
    names other tabs with edited values.
  - A text belongs to one group, unlike all other changes by hand, because the estimates of the groups are different.
  - In `plot_cfa_mi()`, only values of the model can be edited, not results. The view *Constraints* shows no edited value, also not in nodes,
    which the text below it calls estimates.
  - `layout` gets a third table: `values = data.frame(edge, group, text)`, `group` only with several groups.
- **Why:** users want to adapt values for a figure, e.g. to add a letter or to leave out a number, without another program. The diagram could
  then show something else than the model, which entry 95 wanted to exclude. The warning tells the author, and the note tells
  everybody who sees the widget.
- **Alternatives:** no editing (entry 95). A column in `edges`: it has no group, and `label` there is the place of the value. A mark in the SVG:
  not chosen, because the file is for publications; the warning and the help page say that it has none.
- **Details of the implementation**, chosen by the implementer:
  - The field contains the value, not only as a placeholder, so that it can be changed without typing it again. Until the warning is
    confirmed, it is read-only; a click into it or the first key opens the warning, but the Tab key only passes.
  - Hyphen, minus and en dash are the same in the comparison with the estimate.
  - Edited values that are faded, hidden or not in the view keep the note, which then says that they are not visible in this view.
  - Of separate diagrams, each has the note only for its own group; the R code of each keeps the texts of all groups that came from `layout`.
  - Texts for values that the diagram does not show are left out without a warning, like other columns. A model with
    several groups ignores texts without a group, with a warning.
  - A residual with a long text grows but stays at its place, because the groups share the places.
- **Evidence:** `test-plot_cfa.R` checks the matching, the errors and warnings, and what reaches the browser. The data of 322 calls without edited
  values were identical to those before, and so were the SVG, view and canvas of seven diagrams. In headless Chrome, with real mouse and keyboard input,
  the warning, the field, the note, *Reset*, double click, tabs and all views of `plot_cfa_mi()` were tried. Six
  edited diagrams had the same SVG when drawn from their R code, with and without `export`. The note covered nothing in windows down to 320 x 420 and 500 x 300
  pixels, but there the text and the controls of `plot_cfa_mi()` leave no height for the diagram. The
  scripts are not in the repository. Other browsers were not tried.
- **Decided by:** the maintainer asked for it on 2027-01-01, with the warning, the red note and its button, and approved the scope; names and details were
  chosen by Claude; the implementer (details).
- **See also:** entries 55, 93, 95, 97 and 98.

### 103. `plot_cfa()`, `plot_cfa_mi()`: text boxes as annotations

- **Date:** 2027-01-01.
- **Decision:**
  - The button *Add text* inserts a text box that is edited in the panel and moved like a variable: text with Markdown, alignment (left, center,
    right), shape, width, height, font, border and fill. It is removed with *Delete* or the Delete and Backspace keys.
  - A box with a width breaks its text into lines at spaces.
  - Boxes are shown in all tabs and in all views of `plot_cfa_mi()`. Nothing of the model depends on them.
  - `layout` gets a table `texts = data.frame(text, x, y, ...)` with the names of the columns of `nodes`, and `align`.
  - There is no button for text boxes with `export = FALSE`, but those in `layout` are drawn.
- **Why:** users want to add notes to a figure without another program.
- **Alternatives:** justified text was left out for now: without hyphenation, narrow boxes get large gaps between the words. Boxes of a single tab:
  not chosen, they would need a group as the edited values do. The boxes as rows of `nodes`: not chosen, because `id` there is
  a name in the model, and a box has none.
- **Details of the implementation**, chosen by the implementer:
  - A new box has no border and no fill, letters of size 20 (between the values, 14, and the labels, 30) and is left aligned. A color of the border alone
    is enough to draw it, with the width 1.5.
  - A given height is the smallest one, so text never leaves its box. Circles grow as a whole. In ellipses and circles, the whole block of lines
    is inside. With the width of such a shape, the lines are broken so that few words are broken and the shape stays as small as possible.
  - Boxes lie above everything, later ones above earlier ones, and values of lines do not move out of their way.
  - The whole rectangle of a box without border and fill can be clicked. What is under it can only be reached beside it. With
    `export = FALSE`, clicks go through boxes.
  - The button puts the focus into the field for the text, unlike all other ways to open the panel. A double click does so too.
  - A box without a text is removed when the panel is closed or shows something else.
  - Lines are broken in the browser only, with the measured widths, which do not depend on the zoom. Another computer
    without Arial can therefore break them elsewhere. An SVG file has the lines of the browser that saved it.
  - Five buttons need more room, so they now wrap in narrow windows, where the first one was cut off before.
- **Evidence:** `test-plot_cfa.R` checks the table, its errors, and what reaches the browser. The data of 322 calls without text boxes were identical to those
  before. In headless Chrome, with real mouse and keyboard input, these were tried: inserting, all fields,
  nine combinations of shape and alignment with a long text and with a short one, dragging with and without the grid, a selection together
  with a variable, both ways to delete, tabs and all views of `plot_cfa_mi()`. Five edited diagrams had the same SVG and the same R
  code when drawn from their R code. The scripts are not in the repository. Other browsers were not tried.
- **Decided by:** the maintainer asked for it on 2027-01-01 and approved the scope, without justified text; names and details were chosen by
  Claude; the implementer (details).
- **See also:** entries 55, 95, 97, 98, 102, 107 (arrows, which lie below the boxes) and 109 (arrows that are linked with a box).

### 107. `plot_cfa()`, `plot_cfa_mi()`: arrows as annotations, lining up nodes, select all, hand cursor

- **Date:** 2027-01-02.
- **Decision:**
  - The button *Add arrow* inserts an arrow that is no part of the model, like a text box (entry 103). Both ends and a curvature can be
    dragged. The panel changes color, width, opacity, `line_type` (solid, dashed, dotted) and `heads` (end, both, start, none).
  - `layout` gets a table `arrows = data.frame(from_x, from_y, to_x, to_y, ...)`, with `curvature`, `color`, `width` and `opacity` as in `edges`.
  - With two or more selected nodes, the panel has the buttons *Line up vertically* (same x) and *Line up horizontally* (same y). The
    common place is the middle between the outermost centers, on the grid if it is shown.
  - The button *Select all nodes* selects all variables, residuals and intercepts that are shown, without annotations, so that the Delete key
    cannot remove these by mistake. A second click selects none.
  - A selection with Shift starts from what is seen as selected. A node that was only dragged stays selected in vis.js without a sign of
    it, and the next click with Shift would remove it or add to it; it is dropped first.
  - The pointer is the same hand over nodes and annotations as over lines.
- **Why:** users want to point to something in a figure, and to put variables in a row or column without the grid.
- **Alternatives:** ends attached to variables: not chosen, such an arrow would be hard to tell from a path of the model, and it would have to follow
  sizes and groups. An own look for these arrows, to tell them from paths: not chosen, the user decides; the help page asks to
  explain them in the caption. `x`, `y`, `to_x`, `to_y` as columns: `from_x` and `from_y` are clearer and like `from_angle` in `edges`.
- **Details of the implementation**, chosen by the implementer:
  - Arrows lie above the model and below text boxes. An arrow that starts under a filled box seems to start at its border.
  - On the grid, the start of a dragged arrow snaps, and its length stays. The middle snaps across its direction, as for symmetric lines.
  - The ends cannot be dragged onto each other, and an arrow of length 0 in `layout` is an error. Heads get smaller on short arrows.
  - Close to an arrow, 7 pixels count as the arrow, but over a node of the model only its width, so that the node can still be reached.
  - Lining up: what is selected together with its variable follows it and does not count. Arrows stay, because they have no center that a user
    would expect in the row; *move together* includes them.
  - An arrow together with a variable or a text box has no common fields, so the panel then only has the buttons.
- **Evidence:** `test-plot_cfa.R` checks the table, its errors, and what reaches the browser. The data of 322 calls without annotations were
  identical to those before. In headless Chrome, with real mouse and keyboard input, these were tried: inserting, both ends,
  curvature, moving with and without the grid, mixed selections, lining up in trees down and to the right, tabs and all views of
  `plot_cfa_mi()`. Six edited diagrams had the same SVG and the same R code when drawn from their R code. Where a variable was moved with its residual or
  intercept, these can be 1 unit beside their place before, because vis.js cuts decimals; a drag did so already. The scripts are not in the
  repository. Other browsers were not tried.
- **Decided by:** the maintainer asked for all four on 2027-01-02; names and details were chosen by Claude; the implementer (details).
- **See also:** entries 55, 95, 97, 98, 103 and 109 (the start of an arrow can be linked with a text box).

### 109. `plot_cfa()`, `plot_cfa_mi()`: resetting places, and arrows linked with text boxes

- **Date:** 2027-01-02.
- **Decision:**
  - The button *Reset layout* brings back the arrangement in which the diagram was drawn, which can come from `layout`: places of all nodes in
    all groups, and curvature, skew, ends, angles of loops and places of values. Looks, edited values and annotations stay. The button then
    reads *Undo reset* until the next change of a place or line. It is inactive if nothing was changed.
  - The button *Reset position* in the panel does this for the places of selected nodes. Residuals and intercepts go along with their variable; a
    selected one goes back to its place beside the variable. *Reset* changes only looks, as before.
  - The start of an arrow can be linked with a text box. It is then at the border of the box, in the direction of the arrow, and the tip stays if the box
    moves or changes. The panel of a box has the buttons *Add arrow* and *Delete arrow*. Dragging the start of an arrow onto a box links it,
    dragging it away releases it. Deleting a box deletes its arrows.
  - `layout$arrows` gets the column `from_text`, a row of `texts`, instead of `from_x` and `from_y`.
- **Why:** a wrong move could only be corrected by hand or by drawing the diagram again, which loses all other changes. A note
  often needs an arrow to what it is about, and had to be moved together with it.
- **Alternatives:** a question before the reset: not chosen, undo does not interrupt. A full history of changes: not asked for. Both ends linked: left
  out, a tip at a text box is rarely needed. Ends linked with variables: still not possible, for the reasons in entry 107. An `id` for text
  boxes in `layout`: not chosen, the number of the row needs no further column.
- **Details of the implementation**, chosen by the implementer:
  - A change of a look does not end *Undo reset*, although it can move residuals with the border of their variable.
  - The view changes only if something would be outside the window.
  - Both `from_text` and `from_x` or `from_y` for the same arrow are an error, and so is a number that is no row of `texts`.
  - The line runs from the center of the box, where `curvature` is measured, and is cut where it leaves the box for the last time, so it never runs
    through the text. If the tip is inside the box, nothing is drawn. An arrow that is released keeps its visible form approximately.
  - The first arrow points to the closest variable that the box does not cover, further ones are beside it, 30 degrees apart. The buttons are there
    for one selected box only.
  - A linked arrow that is moved as a whole moves its tip. Box and arrow can be moved together.
- **Evidence:** `test-plot_cfa.R` checks the table and its errors. The data of 322 calls without annotations were identical to those before.
  In headless Chrome, with real mouse and keyboard input, seven diagrams (values in nodes, tree to the right, tabs, separate groups, `plot_cfa_mi()`, and one
  from a `layout` with moved nodes, lines and looks, also with tabs) had the same places, R code and SVG after *Reset layout* as when they were drawn, and after
  *Undo reset* the same as before the reset. Six diagrams with linked arrows had the same SVG and R code when drawn from their R code. The scripts
  are not in the repository. Other browsers were not tried.
- **Decided by:** the maintainer asked for the three on 2027-01-02; names and details were chosen by Claude; the implementer (details).
- **See also:** entries 55, 98, 103 and 107.

### 110. `plot_cfa()`, `plot_cfa_mi()`: usual sizes and distances that fit the grid, and `text_fit`

- **Date:** 2027-01-02.
- **Decision:**
  - Usual sizes: latent variables are circles of 100 units (88 before), observed variables boxes of at least 100 x 50 (about 93 x 40 before),
    residuals circles of at least 50 (about 41 with a value, 42 with a label). Largest fonts stay 40, 30, 16 and 20.
  - In the tree, all variables are at multiples of 25, the small unit of the usual grid, whose large unit is 100. So the borders are on the grid too.
    A residual or an intercept that is straight below or beside its variable is on the grid as well.
  - New last argument `text_fit`: `"grow"` makes a node larger if its text needs more room than the usual size has, `"shrink"` makes the
    font smaller. One value or one for each of `latent`, `observed`, `residual` and `intercept`. Default: `"grow"` for observed variables and residuals,
    `"shrink"` for latent variables and intercepts. A given width, height or font size is exact with both.
- **Why:** with the former sizes, nodes lined up with the help of the grid had their borders between its lines, and distances of 80 or 320 put
  variables beside the grid. Whether a figure needs equal nodes or equal fonts depends on its labels, so users choose.
- **Alternatives:**
  - a width of 125, five small units: the borders would be between the lines if the middle is on one. The maintainer saw diagrams with the former sizes,
    with 100 and with 125;
  - a fixed width of boxes: long labels would get a font of about 12. It can now be chosen with `"shrink"`;
  - an element `fit` of `node_style` instead of an argument: not chosen, because the choice is about the usual sizes, and a given size comes first.
- **Consequences:** every default diagram looks a little different. The numbers of the model do not change. Trees to the side are about a quarter higher (100
  instead of 80 per item), so they are smaller in the same window. Given coordinates stay; residuals and intercepts without own ones follow
  the new sizes. Triangles with a value and ellipses no longer get wider with more decimal places: triangles get a smaller font (or grow with
  `text_fit`), ellipses of residuals grow if the value needs it.
- **Details of the implementation**, chosen by the implementer:
  - Distances within a row are multiples of 50, so that a factor is exactly above the middle of an even number of items: 150 in trees down and up
    (200 instead of 180 with loops and longer arcs), in trees to the side 100 instead of 80, 150 with arcs between items or with a variance and an intercept,
    and 200 with both if arcs are longer, or with intervals of more than two decimal places. Rows are 325 apart instead of 320. All extra room is rounded up.
  - Boxes of residuals are at least 50 x 30, with the proportions of the other boxes. All other usual sizes (latent ellipses 120 x 70 and boxes 100 x 60,
    observed circles 70 and ellipses 120 x 60, residual ellipses 60 x 36, triangles 37 and 63) stay.
  - Ellipses and circles grow in proportion. If only the width or the height is given, the other one is the usual one and only boxes grow in its direction, as before.
  - Spaces with which short labels are padded no longer make the font smaller in observed circles and narrow boxes.
  - `"auto"` is scaled by 1.25, so that the nodes have at least their former gaps. On the circle, each variable has 200 units instead of 180, and the
    smallest radius is 225 instead of 200.
  - Residuals and intercepts in a column start at the widest drawn box, because names such as `item10` are wider than 100. With intervals, their nodes
    avoid the values of arcs.
  - Room in the layouts is made for the largest residual and the largest intercept of all groups, for values too.
- **Evidence:** `test-plot_cfa.R` checks sizes and fonts with hand-computed values, and that trees are on the grid and symmetric. In 322 calls, only places, sizes, and the
  curvatures and angles of loops that follow from them differed from before, not labels, values, widths, colors, tooltips or warnings. In headless Chrome, 767 diagrams
  of 18 models with up to 30 items were measured before and after. In trees, no two nodes overlap, before and after. Values over nodes: 10 instead of 5, eight of them
  in new places, by a few units; lines over nodes 368 instead of 583. Values on short arrows leave a little less of the line visible. In `"auto"` and on the circle,
  62 pairs of nodes overlap instead of 80. With `text_fit`, all texts were inside their nodes in 16 diagrams with long labels, and R and the browser gave the same sizes in
  9072 combinations of text, shape and style. Changes in the panel gave the same diagram when drawn from its R code. The scripts are not in the repository. Other
  browsers were not tried.
- **Decided by:** the maintainer (2027-01-02: proposed the sizes and distances, and chose them after the comparison; asked for an argument for the text); the form
  and defaults of `text_fit` were chosen by Claude; the implementer (details).
- **See also:** entries 46b, 50b, 86, 98 and 99.

## Modification indices

### 40. `modification_indices()`: p-values, power and a decision for the modification indices of lavaan

- **Date:** 2026-12-28.
- **Decision:** a new exported function `modification_indices(fit, op, p_adjust, level, delta,
  high_power)`. It returns `lavaan::modindices()` as a tibble and adds
  - `p_value` and `p_adjusted`: Holm by default, corrected within each group, as in `resid_cor()`
    (entry 39);
  - the standard error and confidence limits of the EPC;
  - `power` for a standardized misspecification `delta` and the `decision` of Saris, Satorra &
    van der Veld (2009, Table 6). Defaults: `delta` 0.4 for loadings and 0.1 for regressions
    and covariances, high power above 0.75, `level = 0.95`.

  All added columns use `mi.scaled` if lavaan returns it. For ULS and DWLS fits without it, they are
  `NA` except for `delta`, with a warning.
- **Why:** lavaan 0.7-4 returns no p-values, no correction for multiple testing and no standard
  errors of the EPC. Its power and decision use the unscaled index for the power even if the
  fit is robust.
- **Details of the implementation:**
  - The decision uses the uncorrected p-value, because the power is that of the uncorrected test.
    A significant change counts as relevant if it exceeds `delta`, as in lavaan. Saris et al.
    (2009, p. 573) leave this limit open; they mention .2 as an example.
  - `op` selects the rows before the correction, so the family of tests is the returned table.
  - Fixed variances and response scales have no power and no decision, because lavaan's
    `sepc.all` is not a standardized change for them (`dev/architecture.md`, "Modification
    indices"). Chosen by the implementer.
- **Alternatives:**
  - only the two columns of p-values, without power and decision;
  - for ULS and DWLS fits without `mi.scaled`: an error, or tests that treat the index as
    chi-square distributed, with a warning, as in lavaan's own `decision`.
- **Consequences:** the correction covers one table, not a sequence of model changes, and in
  multi-group models one group. The defaults of `delta` and `high_power` are called "rather
  arbitrary" by their authors (p. 580), and the help page says so. With plain ML and heavy-tailed
  data the p-values are too small: 18.3% of the tests reject at the level .05, and 49.0% of the
  tables have a significant index after Holm's correction (`results/level.csv` of the study below).
- **Evidence:** `test-modification_indices.R` compares the indices and p-values with
  `lavaan::lavTestScore()` for ML, MLR and WLSMV, and power and decision with lavaan for ML.
  Error rates and accuracy of the power: `dev/simulations/modification-indices/`. With the
  estimator that suits the data, the uncorrected tests reject 4.7% to 5.3% of the parameters of a
  correct model at the level .05, and 72.5% to 77.8% of the tables have at least one p-value below
  .05; after Holm's correction 2.7% to 5.7% (`results/level.csv`). For an omitted cross-loading with
  t(5) data and MLR, 41.9% of the tests reject; the mean of `power` is .396, from the unscaled
  index it would be .669 (`results/power.csv`).
- **Decided by:** the maintainer: power and decision are included, `NA` with a warning for ULS and
  DWLS, and the plan with the interface and the defaults. The treatment of variances: the
  implementer.
- **See also:** entry 85: the significance level is now the argument `alpha`, by default `1 - level`.

### 41. All columns of `modification_indices()` are in snake_case

- **Date:** 2026-12-28.
- **Decision:** four columns get new names: `mi_scaled`, `sepc_lv`, `sepc_all` and `sepc_nox` instead
  of lavaan's `mi.scaled`, `sepc.lv`, `sepc.all` and `sepc.nox`. The help page names the columns of
  lavaan. `parameter_estimates()` does not change.
- **Why:** one table mixed two styles, for example `sepc.all` next to `epc_se`. Other tables that the
  package builds itself, such as those of `resid_cor()` and `resid_reference()`, have no dots inside
  names. The function is not released yet, so the change breaks no code that uses a released version.
- **Alternatives:**
  - keeping lavaan's names, as in the first version of the function;
  - renaming the columns of `parameter_estimates()` too (`ci.lower`, `ci.upper`, `pvalue`). They were
    on CRAN in version 0.1.0, and the function is documented as a table in the style of lavaan.
- **Consequences:** only the names change, no value and no order of rows or columns.
- **Evidence:** `test-modification_indices.R` checks the names and compares the values with those
  of lavaan.
- **Decided by:** the maintainer, on a question that the maintainer raised.

### 42. `modification_plot()`: an own function for the plot of modification indices

- **Date:** 2026-12-28.
- **Decision:** a new exported function `modification_plot(fit, y, op, n_max, title, p_adjust, level,
  delta, abbreviate)` with two values of `y`: `"mi"` (default), the tested index, and `"epc"`, the absolute
  standardized EPC with its confidence interval. All numbers come from one call of
  `modification_indices()`. The dashed line is the critical value of one test, filled points are
  significant after the correction (Holm by default, within each group), and marks show `delta`.
- **Why:** the index shows how strong the evidence is and grows with N; the EPC shows how large the
  change is. Residual correlations belong to pairs of variables and indices to parameters, so the plot
  does not repeat `hopper_plot()`.
- **Added on the same day**, after the maintainer had seen the plots:
  - The y axis always includes zero. The index has a true zero, so heights can be compared. This also
    holds for `y = "epc"`. `hopper_plot()` does not change.
  - `abbreviate = FALSE` (default), `TRUE` or a number of characters shortens long names of variables
    in the labels.
- **Details of the implementation**, chosen by the implementer:
  - `abbreviate = TRUE` means 8 characters. The names are shortened by `base::abbreviate()`, which makes
    them longer where two would be equal. All names of the model are shortened together, so a name has
    one short form in all plots of a model with the same length.
  - An open point is white inside, so the line and the interval do not show through it. The colours are
    those of `hopper_plot()`, but they are tied to the sign also if only one sign occurs.
  - No interval if `sepc_all` is 0, because the factor `sepc_all / epc` is then 0; `power` is `NA`
    in the same case.
  - If no shown point is filled, the caption explains the open points instead of the filled ones.
  - Without a chi-square distribution (ULS and DWLS), the marks at `delta` stay, because they do not
    depend on the test.
- **Alternatives:**
  - an argument in `hopper_plot()`. Rejected: its arguments `reference`, `band`, `n_draws`, `seed` and
    `information` describe a simulated band for residuals and would have no meaning for indices;
  - any column of `modification_indices()` on the y axis. Rejected: the p-values give the same order
    as the index, and `power` and `delta` are no sizes of a misspecification.
- **Consequences:** the form follows the hopper plot of Fife et al. (2023, p. 1460), who proposed it
  for residuals. Its use for indices is an extension of this package, and the help page says so.
- **Evidence:** the three-factor model for x1-x9 of `lavaan::HolzingerSwineford1939` with
  `estimator = "MLR"`. The largest absolute residual correlation is that of x2 and x7 (-0.19). The
  largest index is that of `visual =~ x9` (23.8), followed by `x7 ~~ x8` (23.4), whose residual
  correlation is only the eighth largest (0.075). Ordered by the absolute `sepc_all`,
  `visual =~ x9` is fourth. The numbers can be read from `resid_cor()` and `modification_indices()`
  for this fit, the first example of both help pages of the modification indices.
  `test-modification_plot.R` compares the plots with `modification_indices()` and the intervals with
  a computation by hand.
- **Decided by:** the maintainer: the own function, the two values of `y`, the interface, zero on the
  y axis and the argument for short names. The details above: the implementer.
- **Later change:** `hopper_plot()` got zero on the y axis, filled and open points and the argument for
  short names as well (entry 43).
- **See also:** entry 85: the significance level is now the argument `alpha`, by default `1 - level`.

### 50. `modification_plot()` keeps Holm's correction; no reference band for the indices

- **Date:** 2026-12-29.
- **Decision:** `modification_plot()` marks parameters by `p_adjusted` of `modification_indices()`, with
  Holm's correction as the default, as in entry 42. It gets neither a simulated reference band by rank,
  like that of `hopper_plot()`, nor a test that uses the joint distribution of the indices.
- **Why:** the band is no reliable improvement, and a point above it is not a test of that parameter.
  Equivalent parameters have identical indices, but the limit of the band depends on the rank, so it can
  flag one of them and not the other. The test of the maximum gains too little for what it needs.
- **Alternatives:**
  - a band of the 15 or 5 largest indices. Rejected: see above;
  - a step-down test of the maximum. Rejected: it rejects a little more often than Holm's correction in
    every cell with a misspecified model, but it needs draws, a seed and the joint distribution of the
    indices, which the study computes with internal functions of lavaan.
- **Consequences:** the correction ignores the dependence of the indices, which costs a little power. The
  package is unchanged.
- **Evidence:** `dev/simulations/modification-band/`, `README.md`, section "Results", and
  `results/level.csv`, `power.csv` and `paired.csv`. Change of the rejection rate against Holm's
  correction with misspecified models, N = 300: without the chain model +.002 on average for 15 ranks
  (-.041 to +.057 per cell) and +.025 for 5 ranks (-.020 to +.056); for the test of the maximum +.006 to
  +.066 over all models. Averaged by model, the bands flag 1.4 to 10 times as many parameters that were
  not omitted.
- **Decided by:** the maintainer, on the suggestion of the implementer.

### 61. `constraint_tests()`: one score test per set of equal parameters

- **Date:** 2026-12-30.
- **Decision:** a new exported function `constraint_tests(fit, op, p_adjust)`. It returns one row per set of
  parameters that simple equalities hold equal, with the joint score test of releasing the whole set,
  the p-value, the p-value after Holm's correction over the whole table, the common estimate and the expected
  values if only this set were released.
- **Why:** `modification_indices()` does not list the release of equality constraints, so measurement
  invariance could not be examined with the package. The default output of `lavaan::lavTestScore()` does not
  answer the question: with three or more groups its univariate tests compare each group with the first one,
  and its expected values belong to the release of all constraints.
- **Details of the implementation**, chosen by the implementer:
  - Sets are connected components of equalities of two parameters, so `a == b` joins two labels.
    Other constraints stay in place, with one warning.
  - No test (`NA`, one warning per reason, not counted in the correction) if the model without the
    set is not identified, if other constraints still imply the equality, or if the statistic of lavaan
    differs from an own computation by more than 0.001 (relative for statistics above 1).
  - Identification is judged by eigenvalues of the information in the directions that the remaining constraints
    leave free, scaled to a unit diagonal, with the limit 1e-6.
  - A fit with an estimate at an active bound is an error, because the score of this parameter would
    inflate every test.
  - Repeated constraints do not count as degrees of freedom, also in the scaled statistic.
- **Alternatives:**
  - a table of `lavTestScore()` with its univariate tests. Rejected: they depend on the order of the
    groups;
  - correction within groups, as in `modification_indices()`. Rejected: a constraint links groups;
  - an error instead of `NA` for a set without a test. Rejected: the other sets can be tested;
  - an own computation of all statistics instead of `lavTestScore()`. Rejected: the scaled statistic needs
    parts that lavaan does not export.
- **Consequences:** one call of `lavTestScore()` per set. If the intercepts are held equal too, the test of a
  loading depends on the reference group, because the released model does; the help page recommends testing
  the loadings first. The score test extrapolates: with three random groups of the Holzinger-Swineford data,
  the test of `speed=~x9` was 3.19 and the likelihood ratio test 8.62 (df = 2), because one loading
  changed from 1.0 to 2.4. The help page says that the refitted model decides. Entry 67 adds the
  refitted model (`refit = TRUE`) and joint releases of several sets (`free`).
- **Evidence:** `test-constraint_tests.R`: statistics against `lavTestScore()` for ML, MLR and WLSMV, against
  the likelihood ratio test, and for two orders of three groups; expected values against the refitted model;
  the cases without a test. Limit 1e-6: in the models tried during the implementation (two and three groups,
  ML, FIML, WLSMV, effect coding, labels within a group) the smallest eigenvalue was above 0.004 for
  identified and below 1e-14 for unidentified releases. No simulation study was run.
- **Decided by:** the maintainer (interface, 2026-12-30); the implementer (rest).

### 67. `constraint_tests()`: `free` for joint releases and `refit` for the refitted models

- **Date:** 2026-12-30.
- **Decision:** two new arguments. `free` contains releases, each with one joint score test: as a vector or list
  for all groups, or as a data frame with the columns `parameter`, `group` and `release` for single groups. Every
  released parameter gets its own value in every group named for it, and the other members of its set stay
  equal to each other. With k of n members released, df = min(k, n - 1) for this set, and the df of a
  release is the sum over its sets. `refit = TRUE` also fits the model without the
  equalities of each row and appends the chi-square difference test and the estimates of that model. The
  defaults (`free = NULL`, `refit = FALSE`) change nothing.

  The scaled difference test of MLR and MLM fits uses the method `"satorra.2000"` of `lavTestLRT()` here and in
  `compare_fit()`, with lavaan's defaults for its other arguments (`scaled_shifted = TRUE`,
  `a_method = "delta"`). Fits with other tests keep lavaan's default.
- **Why:** the score test and the expected values extrapolate from the fitted model and can be far from the
  refitted one (3.19 and 8.62, entry 61). Until now users had to refit the models themselves. Sets that
  belong together, such as two intercepts, could only be tested one at a time. The rule for the released
  members is the same for groups and for parameters with one label. An earlier version of the same pull
  request released whole sets, which can express neither one group of three nor one of three loadings.
  Method of the difference test: lavaan's default for MLR and MLM, `"satorra.bentler.2001"`, computes the
  scaling factor as (d0 c0 - d1 c1) / (d0 - d1). If few parameters of a large model are released, small
  differences between c0 and c1 are multiplied by a large number, so the factor can be close to zero or
  negative.
- **Details of the implementation**, chosen by the implementer:
  - The rule for the released members.
  - `free` and `op` together are an error, because both choose the rows.
  - With `free`, the column `release` replaces `lhs`, `op` and `rhs`, and `est` is a list column. `est`, `epv` and
    `est_refit` contain all members of the sets, so that the released value stands next to the common one.
  - Rows of the table with the same name in `release` are one release, so different parameters can be
    released in different groups. A number in `group` is a position, or a label if the labels are numbers.
  - If members of a set stay equal, `lavTestScore()` gets the constraints of the fit in an equivalent form.
    This replaces two parts of the fitted object, its matrix of constraints and the rows `==`. The own
    computation of the unscaled statistic (entry 61) checks the result at run time.
  - The model is refitted from the parameter table, options and sample statistics of the fit, not from the
    call of the user, whose objects may have changed. lavaan starts from the estimates of the fit.
  - A release without identification, or one that other constraints still imply, is not refitted. One with an
    inaccurate score test is refitted.
  - A refit that fails, does not converge or changes the degrees of freedom by another number than `df` is
    `NA` with a warning. An inadmissible solution keeps its numbers, with the warning of lavaan.
  - If only the difference test cannot be computed, for example for ULS without a scaled test or with
    `test = "none"`, `est_refit` is still returned.
- **Alternatives:**
  - only score tests, and a refit by the user. Rejected: see above;
  - `reestimate` as the name of the argument. The maintainer chose `refit`;
  - the refitted results in the place of the score columns. Rejected: both can be compared, and the rows
    keep their order;
  - return the refitted models. Rejected: the table would hold large objects; `group.partial` gives the
    model;
  - two nested lists for groups and parameters. Rejected: `list("Pasteur", "x3 ~ 1")` would be read as two
    releases;
  - fit the model again with the constraints in the other form, without optimizing. Not needed: the estimates,
    scores and information are the same, and standard errors or a bootstrap would be computed again;
  - lavaan's default method for the difference test, so that the result is that of
    `lavTestLRT(fit1, fit2)`. Rejected: see above. The help pages give the call with the same result;
  - lavaan's default if `"satorra.2000"` cannot be computed. Rejected: the method would differ between rows;
  - a column for the degrees of freedom of the difference test. Not added: they equal `df` for all
    estimators that were tried except PML, for which lavaan estimates them. The help page says so.
- **Consequences:** one more fit of the model per row. The results can differ in the last digits from those of
  a model fitted with `group.partial`, because the starting values differ. MLR fits with both a cluster variable
  and sampling weights have no difference test, because lavaan 0.7-4 cannot compute `"satorra.2000"` for them;
  its default method could.
- **Evidence:** `test-constraint_tests.R`: the joint score test against `lavTestScore(release = )`; difference
  test and estimates against models fitted with `group.partial` or other labels for ML, MLR and WLSMV;
  the release of each of three groups against models with labels, and against `lavTestScore()` with the group
  in the last place, for ML and MLR; one of three parameters with the same label;
  a label that another constraint uses; `ceq.simple = TRUE`; a joint release that is not identified although
  its parts are; no convergence; negative variances; variables on very different scales. Method of the
  difference test: `dev/simulations/scaled-difference-test/README.md` (correct models, MLR, three groups of 100
  cases, level .05). With heavy-tailed data the default method rejected .097 with one degree of freedom and
  .204 with 12 (equal against free loadings), `"satorra.2000"` .058 and .037. With normal data all rates are near
  the level.
- **Decided by:** the maintainer (2026-12-30: arguments `refit` and `free`; groups in `free`, given as a table;
  method of the difference test); the implementer (rest).

### 68. `constraint_plot()`: plots of the tests and of the expected values of `constraint_tests()`

- **Date:** 2026-12-30.
- **Decision:** a new exported function `constraint_plot(fit, y, op, n_max, title, p_adjust, level, free, refit,
  abbreviate, interactive, labels)` with two values of `y`: `"x2"` (default), the test statistics in decreasing
  order with the critical value of one test, and `"epv"`, the expected value of every member of a set minus
  the common estimate. All numbers are those of `constraint_tests()` for the same arguments.

  If the tests of the table have the same degrees of freedom, `y = "x2"` shows the original statistics.
  Otherwise it shows for each test the chi-square value with 1 df that has the same p-value. The title of
  the axis and the caption say so.
- **Why:** the table does not show at a glance which sets stand out, and with three or more groups the test does
  not say which group differs. Chi-square values with different df cannot be compared with each other or
  with one line. The conversion keeps the order of the p-values and leaves tests with df = 1 unchanged.
- **Details of the implementation**, chosen by the implementer:
  - One panel for the statistics of all groups, because there is one correction for the whole table. The colour
    shows the kind of parameter if there are several; the sign has no meaning for a set.
  - The conversion depends on the whole table and not on the rows shown, so `n_max` does not change the axis. It is
    computed from the logarithm of the p-value.
  - Deviations from the common estimate instead of the values themselves, because the intercepts of
    different items lie far apart and would hide the differences between the groups.
  - The units are those of the variables. Kinds of parameters have separate panels with their own axis. The help
    page says that items with different scales cannot be compared.
  - No intervals, because lavaan returns no standard errors of the expected values. The caption says that the
    vertical lines are none.
  - Names at the points if a set has different parameters. A joint release has one position per set.
  - All points of a set are filled or none, because the test belongs to the set.
  - With `refit = TRUE` the order, the filled points and the heights are those of the difference test, also for
    `"epv"`. For PML the conversion uses the degrees of freedom that lavaan estimates.
  - Without any p-value (ULS and DWLS without a scaled test) `y = "x2"` is an error, and `"epv"` has the order of the
    table.
  - Colours for kinds and groups: those of Okabe and Ito without yellow, and a dark red. The first three to four
    are the most different ones.
- **Alternatives:**
  - the statistic divided by df. Rejected: its critical value still depends on df (3.84, 3.00, 2.60 and
    2.37 for 1 to 4 df at the level .05), and its order need not be that of the p-values;
  - a critical value for each point. Rejected in favour of one line for all;
  - expected values in their own units without the common estimate. Rejected: see above;
  - standardized differences. Not added: `constraint_tests()` has none.
- **Consequences:** a converted value is not the statistic of the table; the tooltip shows the original one. The body
  of `constraint_tests()` is now the internal function `.ct_tests()`, which also returns what only the plot
  needs. The result of `constraint_tests()` does not change.
- **Evidence:** `test-constraint_plot.R` compares both plots with `constraint_tests()` and the conversion with
  `qchisq()`, also for p-values below the smallest number; `test-plot_interactive.R` compares the tooltips.
  The critical values divided by df are `qchisq(.95, 1:4) / 1:4`. Colours: worst pair of the first four under
  simulated colour blindness 8.6 (difference in OKLab times 100; 8 is the usual target of the check that was
  used, run once during the implementation, not in the repository).
- **Decided by:** the maintainer (2026-12-30: the function, both plots, the conversion to 1 df); the implementer
  (rest).
- **See also:** entry 85: the significance level is now the argument `alpha`, by default `1 - level`.

### 69. `plot_cfa_mi()`: tests of equality constraints as a view of the diagram

- **Superseded in part by 93** (*Constraints* is a choice of the control *Added lines*, and the values of lines that are
  not significant can be shown); the rest is still valid.
- **Date:** 2026-12-30.
- **Decision:** the switch of `plot_cfa_mi()` gets a fourth view, *Constraints*, for models with equal
  parameters. It adds no lines but recolors those of the model: the color shows whether the value in the group is
  expected to be above or below the common estimate if the set were free, the width the score statistic, converted
  to 1 df as in `constraint_plot()` if the tests have different degrees of freedom. Intercepts and variances are shown
  only if they are drawn; the text below the diagram names significant parameters without a line. A new argument
  `constraints = TRUE` turns the tests off with `FALSE`.
- **Why:** modification indices do not cover equal parameters (`lavaan::modindices()` ignores the constraints), so in
  a multi-group model the diagram said nothing about the parameters that matter most for invariance. The
  parameters have a line already, so the view needs no more room.
- **Details of the implementation**, chosen by the implementer:
  - The value on a line is the expected minus the common value, with a sign and three significant digits like
    "diff." in the tooltip. Two decimals, as for the estimates, would show 0.00 for variables with small units.
  - The widths go from 1 for a statistic of zero to 5 for the largest one that is drawn. The indices are scaled from
    the smallest to the largest one. There are often only a few sets, and two statistics of 10 and 11 would then
    get the widths 1 and 5.
  - Lines that are not significant have the opacity 0.35, not 0.2 as for the indices, because they are few and have
    to differ from the gray lines of the other parameters.
  - The button *Nonsignificant* hides these lines, as it does for the indices. The gray lines stay. In the first
    version the lines became gray instead; the maintainer asked for the same behavior as for the indices.
  - The heading changes to "Expected minus common estimate", because "Raw estimates" or "Standardized" would be
    wrong for the values shown.
  - The tooltip lists what is held equal if a set has different parameters or does not include all groups. The
    nodes of residuals and intercepts have the tooltip of their line.
  - The text of the indices and that of the constraints take the same room, so that the zoom does not change with the
    view.
  - Models that `constraint_tests()` rejects get one warning with the reason and the diagram without the view.
    Without a set that can be tested there is no button.
  - `op` applies to the indices and to the constraints. Without an index to draw, the diagram has the views *Model*
    and *Constraints*.
- **Alternatives:**
  - a new function. Rejected: the diagram, its controls and most arguments would be the same, and the indices and the
    constraints answer the same question for different parameters;
  - a diagram of its own for the constraints, without the switch. Rejected: places and edits would not be shared
    between the views;
  - the statistic as the value on the line. Rejected: the width shows it already, it is the same in all groups,
    and it says nothing about the size and direction of the difference.
- **Consequences:** for models with equality constraints `plot_cfa_mi()` takes longer, because it calls
  `lavaan::lavTestScore()` for every set. The correction for multiple testing covers all groups together in this
  view and each group separately for the indices; the help page and the texts below the diagram say so.
- **Evidence:** `test-plot_cfa_mi.R` compares values, signs, widths and p-values with `constraint_tests()` in each
  group, and checks that the lines of the indices and the nodes do not depend on `constraints`. The data of the
  widgets were identical before and after the change for `plot_cfa()` (88 calls: 11 models, 8 combinations of
  arguments), and for `plot_cfa_mi()` with `constraints = FALSE` in the same calls, apart from the JavaScript code.
  Real mouse and keyboard input in headless Edge: switching among the views keeps positions, zoom, group and
  edits, and every view looks the same again afterwards. The scripts are not in the repository.
- **Decided by:** the maintainer (2026-12-30: a view in `plot_cfa_mi()` with the switch, the colors, the width); the
  implementer (rest).

### 85. `alpha` beside `level` in the functions for modification indices and equality constraints

- **Date:** 2026-12-31.
- **Decision:** `modification_indices()`, `modification_plot()`, `constraint_plot()` and `plot_cfa_mi()` get the
  argument `alpha = 1 - level`, directly after `level`.
  - `alpha` is the significance level: filled points, opaque lines and their values, the critical value, the
    power, the decision, and the texts about them.
  - `level` is the confidence level of the intervals only.
- **Why:** `level` set both. In `plot_cfa_mi()` it also holds for the intervals of the model (entry 78), so a stricter
  significance level for the indices changed intervals that have nothing to do with them.
- **Alternatives:**
  - `alpha` instead of `level`. Rejected: `level` is the name in the rest of the package and in lavaan, and it
    describes intervals better;
  - only `level`, as before. Rejected: a stricter significance level then also widens the intervals.
- **Consequences:**
  - Calls without `alpha` give the same results as before.
  - The arguments after `level` move by one place. The four functions have not been on CRAN yet.
  - With an `alpha` other than `1 - level`, an interval without zero no longer means that the uncorrected test is
    significant.
  - `hopper_plot()` and the other functions keep `level` alone, `plot_cfa()` its `star_levels`.
- **Details of the implementation**, chosen by the implementer: `constraint_plot()` has no intervals, so its
  `level` only sets the default of `alpha`. It stays, so that the plots have the same arguments; the help page
  says so. The shared helpers take `alpha`, and `hopper_plot()` passes `1 - level`.
- **Evidence:** `test-modification_indices.R` compares power and decision for another `alpha` with
  `lavaan::modindices(power = TRUE, alpha = )`; the tests of the three plots check that `alpha` changes the
  significance and not the intervals.
  Tables, data and captions of the plots and data of the widgets were identical before and after the change for these
  functions, `plot_cfa()`, `hopper_plot()` and `resid_qq()` in 337 comparisons (seven models with ML, MLR and ULS,
  one to three groups, with and without equality constraints; levels 0.8, 0.9, 0.95 and 0.99). The scripts are not
  in the repository.
- **Decided by:** the maintainer (2026-12-31: the argument, its default, its place and the four functions); the
  implementer (details).

## Fit of single items

### 44. The test for the fit of single items uses Q1; the RMSD is reported as the size of the misfit

- **Superseded in part by 105** (another statistic replaces Q1); the RMSD stays as the size of the misfit.
- **Date:** 2026-12-29. Implemented in `item_fit()` (entry 46).
- **Decision:** the planned test for the fit of single items uses Q1, the sum of the squared
  standardized mean residuals over bins of cases, as its test statistic. The RMSD of the mean residuals
  is reported next to it as the size of the misfit, without a p-value of its own. The test will be a new
  exported function, `item_fit()`. The reference and the scores are in entry 45; the other settings
  are in entry 46.
- **Why:** in most designs Q1 has more power with the same reference, and it keeps its level for any
  number of bins, but it has no unit. The RMSD is on the scale of the item.
- **Alternatives:**
  - the RMSD as the test statistic. With the refit reference it is conservative with many bins and loses
    power against a test with the exact null distribution;
  - p-values for both, that is two tests of the same question for every item;
  - an addition to `item_data()` instead of a function of its own.
- **Consequences:** the two numbers can disagree: an item can be rejected with a small RMSD in a large
  sample. Q1 is not finite in rare cases with ordinal items (entry 46). For items with two
  categories split 80/20 the choice of Q1 costs some power if the item has a ceiling.
- **Evidence:** `dev/simulations/item-fit-reference/`, refit reference, 5 plausible values:
  - Mean power with 10 bins, Q1 against the RMSD: .49 and .46 with continuous items, .63 and .53 with 6
    or 12 ordinal items, .17 and .09 with 4 ordinal items or 3 per factor. Q1 is higher in all 24
    pairs of cell group and form (`variants.csv`).
  - Other response formats, the same means (`variants_limits.csv`):

    | Categories | 6 items, Q1 / RMSD | 12 items, Q1 / RMSD |
    |---|---|---|
    | five, symmetric | .71 / .66 | .92 / .90 |
    | five, skewed | .56 / .46 | .86 / .74 |
    | two, 50/50 | .08 / .07 | .46 / .33 |
    | two, 80/20 | .04 / .05 | .13 / .16 |

    Q1 is higher in all 8 forms in each row but the last. **For 80/20 the RMSD is ahead in 6 of 8 forms**,
    with 6 and with 12 items, but neither has much power. The RMSD has more power in all 4 cells with a
    ceiling, for example .44 against .28 (`results_actions_formats_one12_n1000/summary.csv`). The cells
    with other response formats were computed after the decision.
  - Two groups with equality constraints: Q1 has more power in all 8 cells
    (`results_actions_groups/summary.csv`).
  - Level with 5, 10 and 20 bins, continuous items: Q1 .048, .051 and .050; RMSD .046, .043 and .035
    (`variants.csv`).
- **Decided by:** the maintainer.

### 45. The reference of the item-fit test refits the model, and the scores are 5 plausible values

- **Superseded by 105** (no second fit and no plausible values), except for the models that keep Q1 for a time.
- **Date:** 2026-12-29. Implemented in `item_fit()` (entry 46).
- **Decision:** the p-values of the test of entry 44 come from datasets simulated from the fitted model,
  **with the model fitted again to each of them** and scores, predictions and statistics computed from
  that fit, as for the observed data. The scores are **5 plausible values**; the statistics are pooled
  over the draws (mean of Q1, root of the mean squared RMSD). The number of bins and the correction for
  multiple testing are in entry 46.
- **Why:** a reference with the parameters fixed at their estimates ignores that they were estimated
  from the same data, and the test then rejects far too rarely. ML scores of ordinal items on short
  scales are re-scored in many cases, and the test on them is conservative as well; one plausible value
  has less power than five.
- **Alternatives:**
  - the reference with fixed parameters. It needs no refit and is faster, but is conservative in every
    design in which it was computed;
  - ML scores (`factor_scores()`), which need no draws;
  - one plausible value.
- **Consequences:** the test takes as long as fitting the model and drawing plausible values once for
  every replicate. A replicate that lacks a category, does not converge or has an improper solution is
  drawn again, so the reference is conditional on a usable fit, as the analysis of the data is.
- **Evidence:** `dev/simulations/item-fit-reference/`, 10 bins, rates at the level 0.05
  (`results*/summary.csv`; `results/summary.csv` holds the cells with both references):
  - Level, fixed against refit, 5 plausible values: 0.25 to 1.1% of the items of correct models are
    rejected with fixed parameters (10 designs, Q1 and RMSD alike), 4.4 to 5.9% (Q1) and 3.2 to 5.3%
    (RMSD) with the refit reference (16 designs).
  - Power, fixed against refit, 5 plausible values, means over the 20 cells with a misfit (no
    cross-loading) that have both references: .31 against .49 (Q1, refit higher in all 20) and .29
    against .44 (RMSD, higher in 19).
  - Level with the refit reference in the later runs, Q1: 4.1 to 6.1% with two and five categories (24
    designs with 4, 6 and 12 items, `results_actions_formats_*/summary.csv`) and 4.5 to 5.0% with two
    groups under equality constraints (`results_actions_groups/summary.csv`). These runs had no fixed
    reference and no ML scores.
  - ML scores with the refit reference: 0.3 to 1.8% of the items are rejected with 4 ordinal items or 3
    per factor (Q1 and RMSD), where about an eighth (4 items) or half (3 per factor) of the cases are
    re-scored (`rescored_share` in `results_actions_*/datasets.csv`). Mean power over the 16 cells with
    continuous and the 16 with ordinal items, Q1: .33 and .28 with ML scores against .49 and .40 with 5
    plausible values; ML scores are ahead in no cell.
  - One plausible value against five, Q1, mean power: .28 against .49 (continuous) and .25 against .40
    (ordinal) in the main design, .31 against .47 in the 32 cells with other response formats, .22
    against .47 with two groups.
  - With ML scores of ordinal items, single p-values depend on the machine and on the version of lavaan
    (`compare_platform.csv`, `results_cran/compare_lavaan.csv`).
- **Limits of this evidence:** complete data, normal latent variables, one size per kind of misfit.
  Numbers of plausible values other than 1 and 5 were not studied. With two categories and short scales
  the test has almost no power with any scores ("Open questions").
- **Decided by:** the maintainer (2026-12-29), after the runs with other response formats and two groups.

### 46. `item_fit()`: interface, defaults, missing data and how the model is refitted

- **Superseded in part by 108:** the number of bins, `n_sim` and the refit matter only for the models that keep Q1 for a time. Holm's
  correction within a group and the support of missing data stay.
- **Date:** 2026-12-29.
- **Decision, defaults** (paths relative to `dev/simulations/item-fit-reference/`):
  - **10 bins for all item types** (`n_bins`). Q1 has its highest mean power with 10 bins for
    continuous items; for ordinal items 5 bins are .01 to .03 better with 6 items
    (`variants.csv`, `variants_limits.csv`). One default is simpler than one per type.
  - **Holm's correction within each group** (`p_adjust`), as in `resid_cor()` (entry 39) and
    `modification_indices()`. The study corrected over items x groups (`holm_any`,
    `results_actions_groups/summary.csv`), so its rates after the correction with two groups do not
    describe this choice; the rates for one group do.
  - **`n_sim`: just enough replicates for `p_adjusted < 0.05` with Holm's correction**, `max(99, 20 J)` for
    J items of a group: 99 for up to 4 items, 100 for 5, 120 for 6, 240 for 12. The smallest corrected
    p-value is then J / (20 J + 1) for 5 or more items (6/121 = .0496) and at most 4/100 for fewer. The
    maintainer first chose the rule of the study, `max(99, 20 J - 1)`, with which the smallest corrected
    p-value is exactly 0.05 for 5 or more items, so that `p_adjusted < 0.05` could never hold, and changed
    it on the same day. The study rejected at p <= 0.05 with its rule. By arithmetic, not by simulation: with
    20 J replicates and an exact reference, a single uncorrected p-value is <= 0.05 with probability
    floor(0.05 (20 J + 1)) / (20 J + 1) = J / (20 J + 1) instead of 0.05, for example 6/121 = .0496, so
    the level found in the study carries over.
  - **Missing data are supported.** Every simulated dataset gets the missing cells of the observed
    data, case by case within a group, and an item is judged on the cases in which it is observed. The
    level had not been verified by simulation at the time of the decision;
    `dev/simulations/item-fit-missing/` studies it.
- **Decision, implementation:**
  - **Refit from the parameter table and the options** of the fit, through the documented arguments
    `slot_par_table` and `slot_options` of `lavaan::lavaan()`, without its estimates and without the
    bounds that lavaan computed from the observed data. The model is first fitted again to the observed
    data; if the standardized model-implied moments differ by more than 0.001, the function stops. Fits of
    `sam()` are rejected by name, because this check cannot find them.
  - **Values that are not finite** as in the study: a replicate whose Q1 is not finite counts as at least as
    large as the observed one; an observed Q1 that is not a number gives `NA` with one warning, and the
    correction covers the other items.
  - **Improper solutions** (`post.check`) of the observed fit are an error, because the reference holds
    proper solutions only, as in the study.
  - **At most 100 datasets in a row** are drawn for one replicate (1000 in the study). With 23% unusable
    datasets, the largest share in the study (`three09_ord_N300_crossload`), this limit is practically never reached;
    a model for which it is reached has no usable reference.
  - **Fits with sampling weights or `cluster`** are errors: the simulated data have neither.
- **Alternatives:**
  - another number of bins for ordinal items; correction over items x groups; more replicates by default;
    the rule of the study for `n_sim` (above); an error for missing data until the level is known;
  - evaluating the user's call again (`update()`): its arguments may no longer exist or may have changed;
    lavaan's internal functions of the bootstrap: not exported; starting the refits at the estimates of the
    fit: not what happens with the observed data.
- **Evidence:** `tests/testthat/test-item_fit.R`: statistics against `plausible_values()` and `augment()`
  by hand, refits against the user's own call for other data, moments of simulated data, p-values against a
  loop. Defaults: the files named above.
- **Decided by:** the maintainer (the defaults and missing data, 2026-12-29); the implementer (the part
  "implementation").

### 64. `item_fit_plot()`: a plot of the result of `item_fit()`, with a simultaneous band by default

- **Superseded in part by 108:** other bins and another band, except for the models that keep Q1 for a time.
- **Date:** 2026-12-30.
- **Decision:**
  - A new exported function `item_fit_plot(x, items, band, level, title, common_x)` takes the result of `item_fit()`.
    It draws the mean residual of every bin against its mean expected value, one panel per item and group,
    with a band from the simulated datasets that also give the p-value.
  - `item_fit()` keeps the values of the bins in a new attribute, `lavdiag_item_fit_bins`: the observed bins
    for every draw of plausible values, and the simulated mean residuals averaged over the draws. The columns
    of its table are unchanged.
  - `band = "simultaneous"` is the default: the extreme rank length envelope of `.global_envelope()` over all
    bins of one panel. `"pointwise"` can be chosen.
  - `common_x = FALSE` is the default: every panel has its own x axis. With `TRUE` items with the same response
    scale can be compared by the range of their expected values. The maintainer asked for the argument; the
    default is the choice of the implementer, because with items in different units a common axis would squeeze
    some panels. The y axis is always common.
- **Why:**
  - The table says that an item deviates, but not where. The test takes seconds to minutes, so the plot must
    not repeat it.
  - Q1 is a mean over the draws of plausible values. It cannot be computed from the residuals averaged over the
    draws, which the plot shows, so the attribute has the bins of every draw.
  - With a pointwise band, 38 to 41% of the items of a correct model have a point outside.
- **Alternatives:**
  - the pointwise band as the default. Rejected: see above;
  - the studentized envelope, which Myllymäki et al. (2017, Section 5) describe as an alternative for few
    simulations. It is smoother, but 13 to 15% wider, and would be a second kind of envelope in the package;
  - the plot in `item_fit()` itself, or an extension of `item_plot()`, whose curves rest on other scores and on
    a GAM.
- **Consequences:**
  - The band and Q1 are different tests and can disagree: Q1 sums over the bins, the band reacts to single large
    residuals. The help page and the caption say that the p-value belongs to Q1.
  - The band is not joint over the panels and not corrected for their number.
  - With the default of 99 to 240 simulated datasets the edges of the band are uneven.
- **Evidence:** `dev/simulations/item-fit-plot-band/summary.csv` (one factor, 6 items, N = 300; small: 40 or 60
  datasets per cell). Items of correct models with a point outside: .053 and .046 (simultaneous), .383 and .412
  (pointwise), for continuous and ordinal items. Same decision as Q1 at the level .05: .958 and .946 for items of
  correct models, .833 and .800 for curved items.
- **Decided by:** the maintainer.

### 101. Fit of single items: `max20` and `chi_post` are the candidates for a new test

- **Date:** 2027-01-01. The simulation study in `dev/simulations/item-fit-confirm/` has compared them with the present
  test; the outcome is entry 105.
- **Decision:** the next simulation study compares the largest standardized deviation of the item curve (`max20`) and the
  sum of the squared residuals in 10 bins (`chi_post`) with the present test, Q1 over 5 plausible values (entries 44 and
  45). It also tries a p-value without the second fit. All other statistics are postponed.
- **Why:** both rest on the posterior distribution of the factor. In the literature and in our own study such statistics
  find more items with misfit than the others at the same level. The test with `max20` rejects exactly if the curve of the
  item leaves the band of its plot. `chi_post` belongs to the type of statistic that is studied best.
- **Limits for the level:** of the items that follow the model, a test at .05 should reject at most .075 in every
  situation. Up to .10 is tolerated and reported with the situation; above .10 the test is out. The mean over the
  situations is .04 to .06.
- **Alternatives:**
  - `cvm_post`, cumulated residuals: as strong as `chi_post`, but harder to explain, and no plot shows it;
  - the other families of statistics: reasons in `dev/research_notes/item_fit.md`, "Why not the other families", and
    conditions for coming back to them in `dev/research_notes/README.md`, "Methods postponed".
- **Note:** the pilot of the study showed, after the candidates had been chosen, that the lead of `max20` rested on
  critical values of the true model, which real data do not have. With a reference from the fitted model the two
  candidates are level (`dev/simulations/item-fit-confirm/pilot_kinds.csv`).
- **Evidence:** `dev/research_notes/item_fit.md`, "Shortlist"; `dev/simulations/item-fit-statistics/results_part1/p1_rates.csv` and
  `p1_unplanned.csv`, `results_part2/p2_rates.csv`.
- **Decided by:** the maintainer (the two candidates, the faster p-value, the two limits for the level, the design of the
  study, and that further methods wait until the package is more mature); the reasons and the list of postponed methods
  are Claude's.

### 105. Fit of single items: `chi_post` is the new test, `max20` can be chosen, and Q1 stays only for a time

- **Date:** 2027-01-02. Implemented with entry 108, which also joins bins with rare answers and changes the reference of
  `chi_post` in small groups.
- **Decision:**
  - `item_fit()` tests an item with the sum of its squared residuals over 10 bins of the factor (`chi_post`). On request it
    takes the largest standardized residual of 20 bins instead (`max20`). The table always shows one test, the chosen one.
  - The p-values need no second fit of the model, because the residuals are projected on the scores of the parameters. Those
    of `chi_post` come from normal draws, those of `max20` from sums of cases that are drawn from the simulated ones.
  - `max20` is also the band of `item_fit_plot()`.
  - There is no adjustment for a skewed factor. A test of the skewness of every factor leads to a warning.
  - Q1 over 5 plausible values with refitted datasets (entries 44 and 45) stays only for the models that the new test cannot
    handle yet. It is not offered as a choice and goes after studies 3 and 4 of `dev/simulations/item-fit-plan.md`.
- **Why:** (paths relative to `dev/simulations/item-fit-confirm/`; its `README.md` explains the numbers)
  - **More power at the same level.** One misfitting item of size .10 SD is found with N = 500 in .242 of the datasets by
    `chi_post`, in .225 by `max20` and in .137 by Q1 (`results_partB/rates.csv`). Both keep the strict limit for the level in
    all 32 situations (at most .057 and .061, `results_partA/rates.csv`).
  - **`chi_post` and not `max20`**, although the choice is close. By the letter of the rules that were fixed before the run, a
    difference below .02 speaks for `max20` (`rules.csv`). But after Holm's correction, the default of `item_fit()`, `max20`
    with p-values from normal draws rejects at least one item that follows the model in up to .136 of the datasets with 12
    items of two or three categories, `chi_post` in at most .064 (`after_holm.csv`). With p-values that hold there the
    difference is .024 (`after_draws.csv`), and the same rule speaks for `chi_post`. This check was added when the results
    were known.
  - **One test in the table.** With two tests next to each other users would flag an item as soon as one of them rejects. This
    raises the rate for items that follow the model from .050 to .070, with Q1 as a third one to .107. At the same level, two
    tests find no more than `chi_post` alone (.244 against .243), and three find less (.230) (`after_several.csv`).
  - **Q1 adds hardly anything.** Of the misfitting items that both new tests miss it flags .050, of the items that follow
    the model .036 (`after_several.csv`). With a skewed factor it flags fewer items that follow the model than
    `chi_post` (.19 against .36), but only because it is less sensitive to everything: with N = 1000 it finds as many
    misfitting items as `chi_post` with N = 300 (.46) and flags .26 of the others with a skewed factor against .21 (means over
    15 designs, `../item-fit-statistics/results_part1/p1_rates.csv`). With another set of 5 plausible values it changes its
    verdict on the misfitting item in .20 of the datasets (`../item-fit-statistics/results_part2/p2_seeds.csv`).
  - **No second fit.** The fast p-value finds at least as much as the second fit (`chi_post` .242 against .227, `max20` .225
    against .185, `results_partB/rates.csv`), in .1 to 1.9 seconds per dataset instead of 5 to 103 with 99 second fits
    (medians of the cells, `timing.csv`). With the larger numbers of datasets that `item_fit()` takes, the second fits take 25
    to 102 seconds for 6 ordinal items and 92 to 407 for 12 (`../item-fit-reference/results_actions_formats_*/chunks.csv`).
- **Alternatives:**
  - `max20` as the default. An item is then flagged exactly if its curve leaves the band of the plot;
  - all tests in the table, or Q1 as a choice: see above;
  - an adjustment for the skewness of the factor, always or only after a significant test. With skewness 1 it lowers the rate
    for items that follow the model from .38 to .07 (`chi_post`) and from .32 to .08 (`max20`) on average and costs .02 of
    power with a normal factor, but it leaves .26 and .28 in the worst of 72 cells, where .10 was the limit (`rules.csv`);
  - one Newton step instead of the projection, the other way of Robins et al. (2000, p. 1150; `dev/sources.md`, section E2).
- **Consequences:**
  - The p-value of `chi_post` and the band of the plot can disagree, as now with Q1 (entry 64). With p <= .05 both say the same
    for .96 of the items that follow the model and .89 of the misfitting ones (from `after_several.csv`, part B).
  - A skewed factor stays the largest error. The test of the skewness finds a skewness of 1 in .78 to .99 of the datasets and
    rejects .05 of the normal factors (`README.md`, "A skewed factor").
- **Evidence:** the files named above; `dev/research_notes/item_fit.md`, "Shortlist".
- **Limits of this evidence:** one group, complete data, every item on one factor with at least four items, no correlated
  errors, all items of one type, at most 1000 cases, misfits of at most .15 SD. The p-values from drawn sums were checked in six
  situations with a correct model and in part B.
- **Decided by:** the maintainer, after the results, on a recommendation of Claude.

### 108. `item_fit()`: how the tests of entry 105 are built in

- **Date:** 2027-01-02. Implemented in `item_fit()` and `item_fit_plot()`.
- **Decision, interface:**
  - `test = "sum"` (default) is `chi_post` and `test = "max"` is `max20`. The names say what a test does with the residuals.
  - The table has the columns `test`, `statistic`, `p_value` and `p_adjusted`; `q1` is gone.
  - The model decides whether Q1 is used, not the user: if an item does not load on exactly one factor, if the errors of two items
    of the same factor are correlated, or if a factor has one or two items. A message gives the reason. The arguments `n_sim`,
    `n_bins`, `n_draws`, `plan`, `workers`, `cluster` and `progress` serve only Q1 and go with it.
  - Every factor of every group is tested for skewness, with Holm's correction over all of them. Below .05 a warning gives the
    estimated skewness. The results are in the attribute `lavdiag_item_fit_skewness`.
- **Decision, method:**
  - **One factor at a time.** An item is judged on the posterior distribution that the items of its own factor give, with the
    parameters of the full model, as in the study behind entry 105.
  - **Equality constraints and fixed parameters are ignored.** The residuals are projected on the scores of all parameters of the
    items, as if they were free in this group. So the test is about the shape of the curve only.
  - **Bins with rare answers are joined** until the model expects at least one answer in each that is not the most probable one,
    and at least 20 such answers among the simulated cases. An item with fewer than three bins left gets `NA` and a warning.
  - **The reference of `"sum"`** comes from sums of drawn cases in groups of at most 500 cases and from normal draws in larger
    ones. Entry 105 had normal draws for all sizes.
  - **Plot.** The band is that of `"max"`. Residuals are divided by the number of cases in the bin, but at least by half of the
    number that the model expects, because an almost empty bin would otherwise stretch the axis.
- **Why** (numbers from `dev/simulations/item-fit-function/results/`, with tables in the `README.md` of the study):
  - **Joined bins.** Where the model is almost certain of the answer, the simulated cases hold no other answer either, and the
    standard deviation of the bin is far too small. With many or steep items of two categories `"max"` flagged .144 to .676 of the
    items that follow the model, with joined bins .045 to .065. `"sum"` flagged .040 to .075 of them, but after Holm's correction
    at least one of them in .071 to .220 of the datasets. Joined bins cost some power where a misfit sits just there: if 5% of 300
    persons fail an item whatever their value of the factor is, `"sum"` finds it in .303 instead of .359 of the datasets (24
    items).
  - **Sums of drawn cases in small groups.** Holm's correction needs exact p-values below .005, and there the normal distribution
    is not exact enough for the skewed sums of few ordinal answers. In two scales with many or steep items of two categories and
    200 or 300 cases, at least one item that follows the model is flagged in .060 to .078 of the datasets with normal draws and in
    .028 to .048 with sums of drawn cases. With 500 and 1000 cases normal draws are within the rule (.042 to .058) and faster, so
    the limit of 500 cases is on the safe side.
  - **Equality constraints.** With equal loadings and intercepts in two groups, an item that is curved in group 1 is found there
    in .973 (continuous) and .613 (five categories) of the datasets and flagged in group 2 in .057 and .057. Q1 flagged it there
    in up to .36 (`dev/simulations/item-fit-reference/results_actions_groups/summary.csv`). An item whose intercept or loading
    differs between the groups is flagged in .027 to .080; `constraint_tests()` is made for this. This settles the open question
    whether `item_fit()` should give a message for several groups with equality constraints: with the new test a flag belongs to
    the group, so it is not needed.
- **Alternatives:**
  - a constant added to the variance of every bin, instead of joined bins: unknown to users, and the pointwise band of the plot
    would still be wrong;
  - normal draws for all sizes, as in entry 105, or sums of drawn cases for all sizes: 12 items with 1000 cases then take about 5
    instead of 1.5 seconds;
  - for equality constraints, a projection on the parameters that are free in the model, which would see violated constraints as
    well, or Q1 until study 3 of `dev/simulations/item-fit-plan.md`;
  - the names `chi_post` and `max20` of the studies, which say nothing to a user;
  - residuals divided by the expected number of cases in every bin: the points would then not be mean residuals if the factor is
    skewed or values are missing.
- **Consequences:**
  - The level is kept in all 36 correct models of the study, among them two groups, missing values, continuous and ordinal items
    together, three items per factor, a second-order factor and scales with rare answers: .041 to .061 (`"sum"`) and .045 to .065
    (`"max"`) of the items are flagged.
  - Up to .190 of the items of two categories with rare answers are not tested (6 items, 300 cases, rarer answer 3 to 9%).
  - The warning about a skewed factor can come from a single misfitting item: it appears in .946 of the datasets if 5% of 1000
    persons fail one of ten steep items. The help page says so.
  - Three items with two categories each get practically the same p-value, because only their joint pattern is left to test. The
    test then does not say which item deviates; the help page says so.
- **Evidence:** `dev/simulations/item-fit-function/`; `tests/testthat/test-item_fit.R`.
- **Limits of this evidence:** the power was studied for few of these models. Models that keep Q1 are not in the study.
- **Decided by:** the implementer, within entry 105. The maintainer was told of the names, the models that keep Q1 and the
  equality constraints while the code was written, and of the joined bins and the reference before the pull request was ready.

## Fit of single persons

### 70. Person fit: simulated persons with standardized distances by default, all simulated persons on request

- **Date:** 2026-12-30. Implemented in `person_fit()` (entry 79).
- **Decision:** for ordinal and mixed items, `person_fit()` compares the
  distance of a person with those of persons simulated from the fitted model. The user can choose between two
  ways (definitions in `dev/simulations/person-fit/README.md`, "References"):
  - **by default**, every distance is first standardized by the mean and SD of the simulated distances at the
    same factor scores (`scaled` in the study, `"conditional"` in the function);
  - **on request**, the distances are compared as they are with those of all simulated persons (`pop` in the
    study, `"marginal"` in the function).

  The help page describes the advantages and disadvantages of both.
- **Why:** the function judges single persons. The maintainer therefore decided on the same day, before the
  first run of the study, that equal treatment of persons counts more than power: a reference has to keep the
  level in groups of persons with similar factor values to be a candidate, and power decides only among the
  candidates (rules 1 and 2 of the study). Of the references studied, only the default keeps the level in all 30
  ordinal and mixed cells of part 2. It costs power if the items have few or skewed categories. The other way is
  for users who only preselect persons for a closer look and accept unequal treatment for more power. It needs
  no simulation of its own.
- **For the help page** (part 2 of the study with N = 300 and 1000; ranges over the cells, but means for the
  scores and for the shares found; missing answers: part 3, with the distance of lavaan over all items):

  | | By default (`scaled`) | On request (`pop`) |
  |---|---|---|
  | Level kept | in 30 of 30 cells | in 18 of 30 cells |
  | Wrongly flagged overall | .050 to .052 | .049 to .052 |
  | Wrongly flagged in the inner groups of factor values | .041 to .062 | .011 to .075 |
  | Wrongly flagged with an estimated score below -2 / above 2 | .043 / .046 | .010 / .014 |
  | Random answers found at the same level: two categories | .415 | .533 |
  | three categories / five skewed ones | .436 / .531 | .515 / .611 |
  | five symmetric categories / mixed items | .865 / .880 | .870 / .882 |
  | Preference for the ends found at the same level: three / five categories | .236 / .729 | .220 / .667 |
  | SD of p-values near .05 between seeds, 20,000 simulated persons: all scores / lowest and highest 2.5% | .004 to .005 / .009 to .012 | .002 / .002 |
  | Missing answers: level kept | in 12 of 12 cells | in 4 of 12 cells |

  With five symmetric categories and mixed items the choice hardly matters for the level, which `pop` keeps in
  all 16 cells, and for random answers.
- **Alternatives:**
  - the default without a choice, as rule 2 of the study proposes;
  - `pop` as the default. It finds more random answers with few or skewed categories, but flags persons with
    average scores more often than those with low or high ones. Molenaar & Hoijtink (1990, p. 102) object to
    this comparison, because it confuses an unusual trait value with an unusual pattern;
  - replicates of every single person, drawn from the posterior (`post`) or around the corrected score (`ctad`):
    they keep the level in 24 and 25 of the 30 cells and take 2.9 and 2.6 instead of 1.1 seconds per dataset;
  - chi-square, which Mansolf & Reise (2018, p. 97) prefer for ordinal items. It flags too few persons and keeps
    the level in none of the 30 cells.
- **Evidence:** `dev/simulations/person-fit/`: `results_parts2to4/level.csv` (level, missing answers),
  `results_parts2to4/power.csv` (power), `results_seeds/seeds.csv` (runs), and the tables in "Results of parts 2
  to 4" of its `README.md`.
- **Limits of this evidence:** both ways fail with six items of two categories, with .021 to .065 (`scaled`) and
  .022 to .068 (`pop`) in the four groups between -2 and 2 (`results_part1/level.csv`). Studied were one group,
  items that load on one factor each, uncorrelated errors, and simulated instead of real careless answers. The
  finished function was checked for further models: the default keeps the level with cross-loadings, correlated
  errors, second-order factors, a bifactor model, five factors, two groups and ten categories, `pop` fails with two
  categories (`dev/simulations/person-fit-function/results/level.csv`). The default is our own proposal and not taken
  from an article.
- **Decided by:** the maintainer, after the results of all parts. The names and what else belongs to this choice are
  in entry 79.

### 71. Person fit: a warning if ordinal items are analysed as continuous

- **Date:** 2026-12-30. Implemented in `person_fit()` (entry 79).
- **Decision:** if an item that is continuous in the fitted model has only few different values, `person_fit()`
  warns and recommends a model with ordinal items (`ordered = TRUE`), for which its p-values come from simulated
  persons (entry 70). Up to how many values it warns is in entry 83.
- **Why:** chi-square does not fit such items. Persons who follow the model are then flagged very unequally
  often, depending on their factor value. With symmetric answers the overall rate looks right all the same, so
  that nothing in the result points to the problem. With an ordinal model for the same answers the persons are
  treated almost equally. Shares wrongly flagged, 12 items with five categories, N = 1000, one factor / three
  factors:

  | Model | Answers | Overall | below -2 | -2 to -1 | -1 to 0 | 0 to 1 | 1 to 2 | above 2 |
  |---|---|---|---|---|---|---|---|---|
  | continuous, chi-square | symmetric | .047 / .044 | .001 / .013 | .026 / .037 | .058 / .049 | .058 / .050 | .029 / .034 | .005 / .018 |
  | continuous, chi-square | skewed | .114 / .085 | .000 / .001 | .001 / .010 | .030 / .040 | .168 / .111 | .303 / .196 | .235 / .240 |
  | ordinal, `scaled` | symmetric | .051 / .050 | .050 / .052 | .054 / .054 | .049 / .047 | .050 / .050 | .054 / .050 | .057 / .069 |
  | ordinal, `scaled` | skewed | .051 / .050 | .041 / .049 | .059 / .060 | .054 / .053 | .047 / .045 | .044 / .047 | .055 / .055 |

- **Alternatives:**
  - only a note on the help page, which is easily overlooked;
  - a reference of its own for such models, which rule 7 of the study names as the other possibility.
    **Postponed** by the maintainer, because it has not been studied ("Open questions").
- **Evidence:** `dev/simulations/person-fit/results_parts2to4/level.csv`: `p4_*_ord5_as_cont` and
  `p4_*_ord5s_as_cont` with `chisq`, and the same answers with an ordinal model in `p2_one12_*` and
  `p2_three12_*` with `scaled`.
- **Limits of this evidence:** items with five categories only; 3 to 20 categories: entry 83.
- **Decided by:** the maintainer. Rule 7 of the study, fixed before the run, asked for a message or a reference
  of its own if more than .10 are wrongly flagged.

### 72. Person fit: chi-square for continuous items, without a choice of the reference

- **Date:** 2026-12-30. Implemented in `person_fit()` (entry 79).
- **Decision:** if all items of the fitted model are continuous, the p-values come from chi-square with items
  minus factors degrees of freedom. If the user asks for one of the two references of entry 70, the function
  says that it is not used.
- **Why:** with normal errors and known parameters the distance has exactly this distribution for every factor
  value (`dev/research_notes/person_fit.md`, "Reference distribution"). The study shows that the estimation of
  the parameters hardly matters: .049 to .051 of the persons are flagged in all and .046 to .053 in the inner
  groups. A simulation would only add time and random differences between the p-values of two runs.
- **Alternatives:** the references of entry 70 for continuous items, too. The study did not compute them for
  such items.
- **Evidence:** `dev/simulations/person-fit/`, `results_parts2to4/level.csv`: `chisq` keeps the level in all 12
  cells with continuous items and without deviating persons (6 to 24 items, one or three factors, N = 300 and
  1000).
- **Limits of this evidence:** normal errors (entry 77), and items that really are continuous (entry 71).
- **Decided by:** the maintainer.

### 73. Person fit: one test over all factors, none per factor

- **Date:** 2026-12-30. Implemented in `person_fit()` (entry 79).
- **Decision:** the function tests every person once, with the distance over all items, also if the model has
  several factors.
- **Why:** a test per factor is meant for persons who are careless on one factor only, but it hardly finds more
  of them and loses power for the others. Share found with the overall test and the tests per factor together,
  corrected within the person by Benjamini-Hochberg, minus the share found with the overall test alone (part 2:
  N = 1000, 10% careless persons):

  | Random answers | Ordinal, mixed (`scaled`, part 1) | Five categories (`scaled`, part 2) | Three categories (`scaled`, part 2) | Continuous (`chisq`, part 2) |
  |---|---|---|---|---|
  | on one factor | +.007 | +.016 | -.017 | +.002 |
  | on half of the items | -.062 | -.073 | -.039 | -.067 |
  | on all items | -.056 | -.067 | -.047 | -.068 |

  Rule 3 of the study, fixed before the run, asked for at least .05 more in the first row and at most .05 less
  in the others.
- **Alternatives:** the overall test together with one per factor, as Conijn et al. (2014, p. 127) recommend for
  another statistic. If every item loads on one factor and the errors are uncorrelated, the distance splits
  exactly into one part per factor (Ferrando, 2009, Eq. 5, p. 113), so that such tests could be added later.
- **Evidence:** `dev/simulations/person-fit/`, `results_part1/power.csv` and `results_parts2to4/power.csv`; "One
  statistic per factor" and "Statistics per factor in part 2" in its `README.md`.
- **Limits of this evidence:** three factors with 4 or 8 items each.
- **Decided by:** the maintainer.

### 74. Person fit: no correction over persons by default

- **Date:** 2026-12-30. Implemented in `person_fit()` (entry 79).
- **Decision:** by default the p-values are not corrected for the number of persons. Holm's correction and the
  one of Benjamini and Hochberg can be chosen.
- **Why:** with hundreds of persons a correction costs most of the power. Holm's finds .17 (continuous items,
  part 2) and .23 (ordinal and mixed ones, part 1) of the persons found without a correction; rule 4 of the
  study asks for half of them. After Benjamini-Hochberg .011 of the flagged persons are flagged wrongly with
  continuous items, but .068 with ordinal and mixed ones (part 1), where the rule allows .06.
- **Consequences:**
  - Many flags are wrong if few persons are careless. Of the flagged persons .45 are flagged wrongly if 5% of
    the sample are careless, .23 with 10, .09 with 20 and .05 with 30% (five categories, `scaled`, part 2). If
    nobody deviates, about .05 of all persons are flagged. The help page has to say this.
  - The default differs from that of `item_fit()`, `modification_indices()` and the other functions, which use
    Holm's correction. The help page has to say this as well.
- **Alternatives:** Holm or Benjamini-Hochberg by default. With estimated parameters Benjamini-Hochberg does
  better for ordinal and mixed items: at most .04 of the flagged persons are flagged wrongly in the 29 of 57
  cells in which it finds at least .05 of the deviating ones. But the rule judges these items by part 1. With
  `pop` instead of the default reference it would have passed (.050).
- **Evidence:** `dev/simulations/person-fit/`, `results_part1/corrected.csv` and
  `results_parts2to4/corrected.csv`; "Correction over persons" and "Correction over persons in part 2" in its
  `README.md`.
- **Decided by:** the maintainer.

### 75. Person fit: fitting again without flagged persons is an option

- **Date:** 2026-12-30. Implemented in `person_fit()` (entry 79).
- **Decision:** by default the model is fitted once, to all persons. On request it is fitted again without the
  persons with p <= .01, all persons are tested again, and so on, until these persons hardly change (in the
  study: at most 1% of them, or ten rounds). The p-values of the last round count for all persons, also for
  those who were left out.
- **Why:** careless persons distort the estimates and so hide themselves. If 30% of the persons answer at
  random, one fit finds .48 (continuous items) and .52 (five categories) of them, fitting again .81 and .84.
  Means over the cells (12 items, N = 1000, default reference):

  | | One fit | Again without p <= .01 | Again without those flagged after Benjamini-Hochberg |
  |---|---|---|---|
  | Careless persons found, 20 or 30% of the sample | .460 | .654 | .583 |
  | Wrongly flagged if nobody deviates | .050 | .055 | .050 |
  | Wrongly flagged, highest of the 44 cells | .051 | .055 | .051 |
  | Mean absolute bias of the loadings, careless persons | .066 | .026 | .039 |
  | Mean absolute bias of the loadings, response styles | .018 | .013 | .016 |

- **Consequences:** the model is fitted one to five times more on average. If some persons prefer the end
  categories, the loadings become too large (.022 instead of .013 with continuous items, .012 instead of -.005
  with five categories). The help page has to say both.
- **Alternatives:**
  - always fitting again. The p-values would then belong to other estimates than those of the user's model,
    without the user having asked for it;
  - leaving out the persons who are flagged after Benjamini-Hochberg. This gains less (table) and needs up to
    eight more fits on average;
  - no such option.
- **Evidence:** `dev/simulations/person-fit/`, `results_parts2to4/refit.csv`; "Fitting again" in its
  `README.md`. The procedure follows Patton et al. (2019, p. 313). Their statistic flagged too many persons if
  few were careless (Table 1, p. 316), ours does not. With `pop` the results are almost the same.
- **Limits of this evidence:** complete data, 12 items with five categories or continuous ones, one or three
  factors, N = 1000; with missing answers: entry 76. If 30% of the persons are careless on half of the items, still
  only .39 to .40 of them are found.
- **Decided by:** the maintainer.

### 76. Person fit: missing answers

- **Date:** 2026-12-30. Implemented in `person_fit()` (entry 79).
- **Decision:**
  - **Continuous items:** the distance over the answered items of a person, and chi-square with answered items
    minus factors degrees of freedom.
  - **Ordinal items:** the distance of lavaan over all items, in which the missing answers are averaged out.
    Every simulated person gets the missing answers of a randomly drawn observed person, and the two models that
    standardize the distances also contain the number of missing answers per factor.
  - **`pop` (entry 70)** cannot be used if answers are missing. It stops with an error that names the default.
- **Why:** both ways keep the level in all 12 cells of part 3: with 15 and 30% of the answers missing completely
  at random, and with answers missing depending on item 1, also for persons with none, one or two, or more
  missing answers. `pop` does so in 4 of the 12, because it compares persons with different numbers of answers:
  those without missing answers are flagged .060 to .116 of the time.
- **Alternatives:**
  - the distance over the answered items for ordinal items, too. With the default reference it keeps the level
    in the eight cells with answers missing completely at random, but in only one of the four others;
  - replicates of every single person, who have exactly the missing answers of this person. They keep the level
    in the same eight cells, but in at most one of the four others, and take longer;
  - `pop` within groups of persons with equally many missing answers, which has not been studied.
- **Evidence:** `dev/simulations/person-fit/`, `results_parts2to4/level.csv` (part 3) and "Missing answers" in
  its `README.md`; what lavaan returns: `design_checks.log`, section 2. For continuous items also Block et al.
  (2025, Table 3, p. 1135), with known parameters.
- **Limits of this evidence:** 12 continuous items or items with five categories. Mixed items, and fitting again (entry
  75) with missing answers, were checked with the finished function: the level is kept (`c08`, `c09`, `c18` in
  `dev/simulations/person-fit-function/results/`). With 30% of the answers missing, only .03 of the few persons with
  complete answers are flagged. Not studied are answers that are missing because of the unobserved answer itself.
  Persons without any item of a factor: entry 82.
- **Decided by:** the maintainer.

### 77. Person fit: the help page warns about continuous items with errors that are not normal

- **Date:** 2026-12-30. Implemented in `person_fit()` (entry 79).
- **Decision:** the help page says that with continuous items the p-values are too small if the errors have
  heavy tails or are skewed.
- **Why:** .087 and .094 of the persons who follow the model are flagged with heavy tails (t distribution with 5
  degrees of freedom) and .094 and .104 with skewed errors (skewness 1.4), instead of .05. Rule 7 of the study
  asks for a warning on the help page above .075. Skewed factors (.050) and a slightly wrong model (.052 and
  .053) do no harm.
- **Consequences:** the help page must not present the order of the distances as a safe way out. With skewed
  errors it depends on the score: .03 to .04 of the persons with an estimated score below -2 are flagged, but
  .21 to .23 of those above 2.
- **Alternatives:** a warning of the function, as for ordinal items (entry 71). The distribution of an item
  alone would not justify it, because it does not show whether the errors or the factors are skewed.
- **Evidence:** `dev/simulations/person-fit/`, `results_parts2to4/level.csv`: `p4_*_cont_t5`,
  `p4_*_cont_skew_errors`, `p4_*_cont_skew_factors` and `p4_*_cont_wrong_model` (12 items, N = 1000).
- **Decided by:** the maintainer.

### 79. `person_fit()`: names, arguments and output

- **Date:** 2026-12-30, implemented on 2026-12-31.
- **Decision:** the function of entries 70 to 77 is the exported `person_fit()`.
  - Its argument `reference` is `"conditional"` (default) or `"marginal"`, the `scaled` and `pop` of the study. For ordinal
    and mixed items there is no other reference, neither chi-square nor replicates of every single person. The help
    page says that the choice is made before looking at the results, and that `"marginal"` suits a preselection of
    persons for a closer look, not decisions about single persons.
  - The result has one row per person, in the order of the data. The settings and the rounds of fitting again are in an
    attribute. The model that was fitted again is not returned; the column `removed` shows without whom it was fitted.
  - A plot of the answers of single persons becomes a function of its own ("Open questions").
- **Why:** "conditional" and "marginal" are the usual statistical terms for a comparison given the scores and for one
  over all persons. The working names of the study say nothing to a user.
- **Alternatives:** the names `"same_score"` and `"all"`, which need no explanation but are unusual in a statistical
  text; the working names of the study; the plot in the same pull request, or none.
- **Decided by:** the maintainer; the details of the output: the implementer.

### 80. `person_fit()` computes the distance itself and not with lavaan

- **Date:** 2026-12-30, implemented on 2026-12-31.
- **Decision:** `R/person_fit_distance.R` computes the distance for every model that the function supports. For
  continuous items this is the closed form over the answered items. For ordinal and mixed ones, the average over the
  latent responses is computed by importance sampling, with 32 nodes (four per factor if that is more) placed around the
  most likely factor values of every person. Correlated errors count as further factors.
- **Why:** every simulated person needs a distance (entry 81). `lavaan::lavPredict(mdist = TRUE)` averages over random
  draws, which takes about 100 to 170 times as long and is less exact with its default. RMS error in SDs of the distance,
  and milliseconds per person:

  | Items | `person_fit()` | lavaan, 2000 draws (default) | lavaan, 20,000 draws |
  |---|---|---|---|
  | 12 with five categories, one factor | .002, .10 ms | .017, 10 ms | .006, 89 ms |
  | 12 with five skewed categories, three factors | .005, .05 ms | .030, 8 ms | .010, 69 ms |
  | mixed, two factors, two correlated errors, 15% missing | .006, .03 ms | .014, 5 ms | .004, 41 ms |

  For models with continuous items only, lavaan 0.7-4 is not right in three cases. With a second-order factor, its
  distances have a mean of 7.0 instead of 8.0. For persons who did not answer exactly one of two items with correlated
  errors, they are up to 1.8 off. For persons without any item of a factor they are 0, which looks like a perfect fit.
- **Consequences:**
  - The nodes are fixed, so that a distance depends on the answers and the estimates only. Observed and simulated
    persons are treated alike, and an error of the calculation does not make the p-values too small or too large.
  - Over ten models the RMS error is .001 to .006 SD, except in two difficult ones with two categories (error correlations
    of .6; loadings up to .98 on three factors), where it is .06.
  - 100,000 persons take 3 to 8 seconds with 12 items of five categories, and 24 seconds with 60 items or ten factors.
- **Alternatives:**
  - the calculation of lavaan. For 100,000 simulated persons it would take 8 to 17 minutes;
  - the exact calculation on a grid from the study, which covers only uncorrelated errors and items that load on one
    factor each;
  - 64 instead of 32 nodes. They reduce the error by at most two fifths in eight of the ten models and not at all in the
    two others.
- **Evidence:** `dev/simulations/person-fit-function/distance_checks.log`, sections 1 to 5; comparisons with lavaan in
  `test-person_fit.R`.
- **Decided by:** the maintainer; the method of integration and its settings: the implementer.

### 81. `person_fit()`: 100,000 simulated persons, and parallel processing if it pays off

- **Date:** 2026-12-30, implemented on 2026-12-31.
- **Decision:**
  - `n_sim` is 100,000 per group by default and at least 1000. The rounds of fitting again (entry 75) use at most 20,000
    simulated persons per group; the last estimates are tested once more with `n_sim`.
  - `plan`, `workers` and `cluster` work as in `item_fit()`. With `plan = "auto"` and without `workers`, however, the
    function starts only as many workers as pay off, and none if the calculation takes less than about 10 to 15
    seconds.
- **Why:** the p-values of the default reference depend on the simulated persons where scores are rare. Near .05 the SD
  between two seeds is .004 to .005, and about .01 for the lowest and highest 2.5% of the scores, with 20,000 simulated
  persons and half of it with 100,000. For the rounds in between, 20,000 are enough: the study fitted again with this
  number. The rounds have to run one after another, because each depends on who was left out before. Within a round the
  distances of the simulated persons, which take most of the time, are divided among the workers.
- **Effect:** the results do not depend on the number of workers, because random numbers are drawn in the main process
  only. Seconds with 1000 persons, 200 of whom answer at random, on a busy computer:

  | | 12 items, 3 factors | 25 items, 5 factors |
  |---|---|---|
  | one fit, one process / four workers | 5.8 / 5.7 | 12.1 / 8.1 |
  | fitting again, one process / four workers | 14.5 / 11.7 | 22.1 / 18.8 |
  | fitting again with 100,000 simulated persons in every round, one process | 24.1 | 36.7 |

- **Alternatives:** 20,000 simulated persons everywhere, which vary twice as much; 100,000 in every round, which takes two
  thirds longer (table); all workers with `plan = "auto"`, as in `item_fit()`, which gains nothing for short calculations.
- **Evidence:** `dev/simulations/person-fit/results_seeds/seeds.csv` (seeds);
  `dev/simulations/person-fit-function/timing.log` (time).
- **Decided by:** the maintainer, who asked for parallel processing; the smallest `n_sim` and the rule for the number of
  workers: the implementer.

### 82. `person_fit()`: persons and models that cannot be tested, and mixed items with missing answers

- **Date:** 2026-12-31.
- **Decision:**
  - **No answer to any item of a factor, continuous items:** the distance over the items of the other factors.
  - **No degree of freedom left** by the answers, for example with one answer per factor: `d2` and the p-values are `NA`. No
    simulated person gets the missing answers of such a person. If this holds for everybody, the function stops with an
    error.
  - **Mixed items with missing answers** are treated like ordinal ones (entry 76).
  - **The scores determine the distances:** if they explain more than 90% of the variance of the simulated distances,
    `"conditional"` stops with an error that gives the reason and names `"marginal"`.
  - **Very short scales with two categories:** no message of the function; the help page says that the test is not for
    scales with four or fewer such items, and that with six of them neither reference treats persons equally.
  - **`p_adjust = "holm"` or `"bonferroni"`** with more than one tested person per 20 simulated ones: a warning, because no
    corrected p-value can be below .05.
- **Why:** `"conditional"` compares a person with simulated persons with the same scores. If the scores determine the
  distance, nothing is left to compare, and the p-values only show errors of the calculation. This happens with three
  items of two categories and with two such items on each of two factors, but also with 6, 12 or 24 of them if all have
  their threshold at the mean of the factor: the scores explain 1.00 of the variance. With thresholds of -.5, 0 and .5 in
  turn it is .88 for 4 items, .44 for 6 and .34 for 12, and with three or more categories at most .34, even for 3 items.
  A distance of 0, as in lavaan, for persons without any item of a factor would look like a perfect fit. The message for
  very short scales is left out because `item_fit()` has none either.
- **Alternatives:** a warning instead of the error; a limit on the number of items, which would miss the longer scales
  with items of equal difficulty.
- **Evidence:** `dev/simulations/person-fit-function/`: `distance_checks.log`, section 7 (share explained) and section 4
  (persons without any item of a factor); `results/level.csv`: the default keeps the level for mixed items with 15 and
  30% of the answers missing (`c08`, `c09`), and also if the scores explain .81 of the variance (`c19`, 12 items of two
  categories with thresholds of -.2, 0 and .2).
- **Decided by:** the maintainer (persons without any item of a factor, mixed items, short scales); the implementer (the
  error, the `NA` and the warning about `n_sim`).

### 83. `person_fit()`: the warning of entry 71 covers items with at most ten different values

- **Date:** 2026-12-30, implemented on 2026-12-31.
- **Decision:** the function warns if an item that is continuous in the model has at most ten different values in the
  data. The help page adds that items with more values have the same problem if many answers are at one end of the scale.
- **Why:** more categories do not solve the problem, so that it gives no natural limit. Share of the persons who follow the
  model that chi-square flags, 12 items of one factor, by factor value:

  | Answers | Categories | Overall | -2 to -1 | -1 to 0 | 0 to 1 | 1 to 2 |
  |---|---|---|---|---|---|---|
  | symmetric | 5 / 10 / 20 | .046 / .047 / .047 | .028 / .021 / .020 | .055 / .060 / .061 | .056 / .060 / .060 | .029 / .024 / .020 |
  | 20% in the lowest category | 5 / 10 / 20 | .054 / .060 / .062 | .006 / .005 / .004 | .041 / .040 / .039 | .087 / .103 / .107 | .067 / .078 / .080 |
  | 40% in the lowest category | 5 / 10 / 20 | .097 / .111 / .118 | .001 / .001 / .001 | .029 / .028 / .028 | .152 / .172 / .181 | .231 / .287 / .308 |

  Ten is the number up to which a model with ordinal items is a realistic replacement. `item_data()` has the same limit
  (`max_cat`).
- **Alternatives:** a lower limit, for example five or seven, which would leave out scales for which the ordinal model
  is still possible; a criterion that uses the skewness of the answers. It would say nothing about symmetric answers,
  with which persons with low or high factor values are hardly ever flagged either.
- **Evidence:** `dev/simulations/person-fit-function/categories.csv` (100,000 persons per row, continuous model fitted to
  all of them), also for six items and for three categories.
- **Decided by:** the maintainer.

### 84. `person_fit()` warns if `"marginal"` is used with items of two categories

- **Superseded by 87** (the function measures the inequality and warns for other items as well).
- **Date:** 2026-12-31.
- **Decision:** with `reference = "marginal"` the function warns if all items of the model have two categories. The warning
  says that persons with average scores are flagged much more often than those with low or high ones, and names
  `"conditional"`. The results do not change.
- **Why:** the plan of the function left it to the maintainer what happens with models for which a reference does not keep the
  level. In the study of the finished function this was only `"marginal"` in the two cells with two categories: it flags .013
  to .072 and .008 to .072 of the persons in the groups between -2 and 2 SD, and at most .001 beyond. The default keeps the
  level in both.
- **Alternatives:**
  - only the help page, which the agent had recommended, because entry 70 already accepts that `"marginal"` treats persons
    unequally;
  - an error;
  - a warning also if most items have two categories. Whether the level is kept then depends on the others: of 12 items it
    is enough that two have five categories or one is continuous, but not that the others have three.
- **Limits:** the warning does not cover other scales for which `"marginal"` fails. In the earlier study these were one factor
  with items of three categories (.019 to .069 between -2 and 2 SD) and five skewed categories (.011 to .075). The help
  page says so.
- **Evidence:** `dev/simulations/person-fit-function/results/level.csv` (`c17`, `c19`) and `distance_checks.log`, section 8;
  `dev/simulations/person-fit/results_parts2to4/level.csv` (`pop`, `p2_*_none`).
- **Decided by:** the maintainer; that all items must have two categories: the implementer.

### 87. `person_fit()` measures how unequally `"marginal"` treats persons

- **Date:** 2026-12-31.
- **Decision:** with `reference = "marginal"` the function measures for the fitted model whether persons with different factor
  scores are flagged equally often. If not, it warns and names the lowest and the highest share. This replaces the
  warning for items of two categories (entry 84). The measure uses the simulated persons:
  - The groups are the four between -2 and 2 SD of the main direction of the factor scores (their first principal component;
    with one factor the score itself). With several factors there are three more, by the squared distance of the
    scores from their mean, up to its 95% quantile.
  - The limits are those of the studies: in every group .025 to .075 of the persons may have p <= .05. A limit counts as
    exceeded only by more than two standard errors, so that a small `n_sim` does not lead to warnings by chance.
  - If nobody among the simulated persons has p <= .05, which happens with three items of two categories, the warning says
    this instead, and that the test needs a longer scale.
- **Why:** `"marginal"` also fails for scales that entry 84 did not cover, with three or with five skewed categories. A rule
  by the number of categories would need another limit for the skewness and could not judge scales with different kinds
  of items. The simulated persons and their scores are there anyway, and users learn how large the difference is for their
  own model.
- **When it warns:** of 88 scales with known parameters,
  - for all 19 with two or three categories, all 4 with strongly skewed answers in five categories and both with most answers
    at the two ends;
  - for 6 of 8 whose four or five categories are used equally often (.016 to .026 in the lowest group), and for 5 of 9
    with slightly skewed answers, all with one factor;
  - for none of 34 others: symmetric ones with four to ten categories and more answers in the middle, seven or ten equal
    categories, continuous items in turn;
  - for 6 of 12 that mix items with two and with more categories.
- **Consequences:** the warning is stricter than the rule of the studies, which has groups by the true factor values. Every
  one of the 88 scales that breaks the rule gets a warning, but also 8 that keep it: the 6 with equal categories, and two with
  three categories on several factors, which are close to the limit in the studies (`c02` and `c15`: .026 and .028 in the
  lowest group). Scales near the limits can get a warning with one seed and none with another; the numbers in the warning show
  how large the inequality is. Few simulated persons hardly ever lead to a false warning (never with 1000, at most 8% of the
  subsets with 5000), but with 1000 most scales that should get a warning do not get one.
- **With estimated parameters** (100 datasets of 1000 persons per cell) it warns in every dataset of the four cells with two or
  three categories and in none of six others. It warns in 46 datasets of the cell with two groups: the answers of its second
  group are skewed, because the group has a higher mean, and the lowest share is close to the limit (.018 to .022).
- **Alternatives** (compared in trials that are not stored, except where a file is named):
  - groups by the true factor values. Scales with three categories are then so close to the limit (12 items: .022,
    `distance_checks.log`, section 8) that the warning would depend on chance, and the user does not see these values;
  - groups by the scores of every single factor. They underrate differences that add up over the factors;
  - five equally large groups, ordered by the distance that an additive model expects at the scores. They would also warn
    for some scales with five symmetric categories;
  - no warning beyond entry 84, only the help page.
- **Evidence:** `dev/simulations/person-fit-function/`: `distance_checks.log`, section 9 (known parameters), and
  `results/cells.csv` (estimated ones, `warned`).
- **Decided by:** the maintainer (that the function measures and warns); the implementer (the measure).

### 89. `person_fit_plot()`: one panel per person, and an overview of many persons

- **Date:** 2026-12-31.
- **Decision:** the plot has two types.
  - `type = "detail"` (default) has one panel per person, with the answers as points on the scale of the answers and what
    the model expects of every item. A point is filled if the answer is outside the range of 95% (entry 92). Unless persons
    are chosen, it shows the four with the smallest p-values.
  - `probability` sets how `"detail"` shows the probabilities: `"color"` (tiles for ordinal and strips for continuous items),
    `"height"` (bars and density curves) or, by default, `"auto"`: tiles for ordinal and curves for continuous items. With 20
    ordinal items bars are very low, while tiles stay legible. How far a value of a continuous item is from the expected
    one, and where the range ends, is easier to see with a curve than with a strip.
  - `type = "overview"` has one row per person and one column per item, colored by the answer minus the expected answer in SDs:
    red if the answer is lower and blue if it is higher, the direction of the colors of `resid_corrplot()`. It shows the 20
    persons with the smallest p-values, because hundreds of rows are not legible. The answers are in the tiles
    (`show_observed`); the expected ones (`show_expected`) and bold type for the answers (`bold_observed`) are off by default.
  - The caption of `"detail"` says that the test judges all answers of a person together, because a flagged person may have no
    filled point.
  - *p* and *SD* are italic in the labels of the persons, the titles of the x axis and the legend and the caption, as *p* is in
    the captions of the other plots (entry 59).
- **Why:** a flag does not tell the reason. On the scale of the answers, patterns can be seen that deviations alone do not
  show: the same answer everywhere, or answers on the wrong side for negatively worded items only.
- **Alternatives** (drawn for `HolzingerSwineford1939` and for simulated answers to 20 items and shown to the maintainer):
  - only the range of 95% as a bar. With five categories it covers three or four of them. A person with p = .008 had no answer
    outside it, although five answers had probabilities of .04 to .06;
  - one fixed way to show the probabilities. The maintainer preferred an argument;
  - the expected answers in the overview by default, left out by the function if there is no room for them. Here, too, the
    maintainer preferred arguments.
- **Evidence:** the drawings, which are not stored; the person with p = .008 is in
  `dev/simulations/person-fit-function/plot_range.log`, section 2.
- **Decided by:** the maintainer.

### 90. `person_fit_plot()`: the expected answer comes from the other answers of the person

- **Date:** 2026-12-31.
- **Decision:** what the model expects of an answer is its distribution given the other answers of the person,
  `p(y_j | y_-j)`, with the distribution of the factors in the person's group.
- **Why:** the answer in question does not pull the expected one toward itself. If the model is correct, 95% of the answers to
  a continuous item are inside the range of 95%, and at least 95% of those to an ordinal one. The definition is the same for
  continuous, ordinal and mixed items and with missing answers.
- **Consequences:** several deviating answers also distort what is expected of the others. The factor distribution draws the
  expected answers of persons with extreme factor values toward the mean, while the distance of the test does not depend on the
  factor values if all items are continuous.
- **Alternatives:** the expected answer at the factor scores from all answers, with standardized residuals (Bollen &
  Arminger, 1991; Ferrando, 2010, Eqs. 20 to 22). The answer in question then also determines what is expected of it. For
  continuous items the variance of the residual allows for this; for ordinal items the sources give no such variance, and
  Bartlett scores do not exist for persons who choose the lowest or the highest category of every item.
- **Evidence:** the definition; `tests/testthat/test-person_fit_plot.R` compares the values with `lavaan::lavPredictY()` and
  with integration over an even grid.
- **Decided by:** the implementer; the maintainer saw it with the drawings.

### 91. The result of `person_fit()` contains the answers and the estimates

- **Date:** 2026-12-31.
- **Decision:** `person_fit()` stores the answers of all persons, the estimates with which they were tested and the labels of
  the categories in the attribute `lavdiag_person_fit_model`. `person_fit_plot()` needs only this result.
- **Why:** with `refit = TRUE` the persons are tested with estimates that are not in the model of the user. `item_fit_plot()`
  also reads only the result of `item_fit()`.
- **Consequences:** whoever saves or shares the result shares the data. The help page says so and tells how to remove the
  attribute.
- **Alternatives:** the fitted model as an argument of the plot. The estimates after fitting again would then be missing.
- **Decided by:** the maintainer.

### 92. `person_fit_plot()`: when an answer to an ordinal item is outside the expected range

- **Date:** 2026-12-31.
- **Decision:** the argument `range` sets the range of 95% for ordinal items, outside which a point is filled.
  - `"narrowest"` (default): the fewest neighboring categories with a probability of at least 95%.
  - `"central"`: an answer is outside if it and all more extreme answers in the same direction have a probability of at most
    2.5%.
  - For continuous items there is no difference: the range lies between the quantiles.
- **Why:** the probabilities of categories change in large steps, so that `"central"` marks few answers.

  | Answers outside, one factor, 12 items | `"narrowest"` | `"central"` |
  |---|---|---|
  | 3 to 7 categories, persons who follow the model | .61 to 2.25% | .15 to .78% |
  | 3 to 7 categories, random answers | 3 to 23% | 1 to 16% |
  | 2 categories, both kinds of persons | .2 to .6% | 0 to .2% |
  | continuous items (no difference), follow the model / random | 5.1% / 14.6% | 5.1% / 14.6% |

  In `HolzingerSwineford1939`, cut into five categories of equal width, 12 of the 16 persons with p <= .05 have at least
  one filled point with `"narrowest"` and 8 with `"central"`; of the other 285 persons it is 29 and 12. `"central"` is a
  common rule, and the maintainer wanted to leave the choice to the user.
- **Alternatives:** the most probable categories, whether or not they are neighbors. A rarely used category between two
  probable ones is then outside, although it says nothing about the person.
- **Evidence:** `dev/simulations/person-fit-function/plot_range.log`.
- **Decided by:** the maintainer.

### 94. `person_fit_plot()`: interactive version, with a tooltip for every row or tile

- **Date:** 2026-12-31.
- **Decision:** both types have an interactive version with the arguments `interactive` and `labels`, made by ggiraph as in the
  other plots (entries 58 and 59). The tooltip shows
  - in `"detail"` for ordinal items: the probability of every category, the observed one in bold, and the range of 95%;
  - in `"detail"` for continuous items: the observed and the expected answer, and the probabilities of a lower and of a
    higher answer, *P*(lower) and *P*(higher), the smaller one in bold;
  - in `"overview"`: the observed and the expected answer, the *SD*, and the difference in the units of the item and in SDs.

  Without an answer it says "No answer" and shows what the model expects. It appears anywhere in the row of the item or on
  the tile, which gets a dark frame. With a data frame in `labels`, the value labels of haven name the categories; the
  labels of factors are known without it.
- **Why:** the plot has no room for the wording of the items, and the probabilities behind the colors and curves cannot be
  read from it.
- **Alternatives:**
  - plotly. Rejected as in entry 58: it leaves out the caption, and the plot would have to be written twice;
  - "Answer" instead of "Observed", and one line in words for each of the two probabilities. The maintainer preferred the
    shorter text;
  - a tooltip at the point of the answer only, as in the other plots. Rejected: a missing answer has no point.
- **Details of the implementation**, chosen by the implementer:
  - Probabilities are percentages with one decimal, or "< 0.1%" and "> 99.9%". The numbers of a continuous item have the
    decimals that they have in the tiles, and more if the SD would have fewer than two digits. The difference is
    computed before rounding, so its last digit can differ from that of the rounded numbers.
  - A label of a category is in parentheses behind the name that the x axis shows, and left out if both are the same.
  - With curves, the row of an item begins below its line, so that the point is completely in it. The tip of a very high
    curve is then in the row of the item above.
  - The widget grows with the number of items and persons. In a low window it keeps a width of at least 75 pixels
    per inch, and the page scrolls, because otherwise a questionnaire with 30 items would not be legible.
  - `labels` with value labels only gives no warning if the model has ordinal items.
- **Consequences:** the pattern for the italic *p* is the same in all plots now. This adds the *p* above the panels of
  `item_fit_plot()` and that of "*p*-value" in the captions of `item_fit_plot()`, `constraint_plot()` and `plot_cfa_mi()`.
- **Evidence:** `test-person_fit_plot.R` compares the tooltips of the finished widget with `lavaan::lavPredictY()`, the
  normal distribution and the drawn probabilities, and their places with those of the points and tiles. In a browser, the
  tooltips were tried on rows, tiles and numbers, in low and narrow windows and with 30 items.
- **Decided by:** the maintainer: the content and the wording of the tooltips and the labels of the categories. The
  details: the implementer.

### 96. `person_fit_plot(type = "scatter")`: unusual answers against extreme factor scores, one point per person

- **Date:** 2026-12-31; the maintainer approved the drawings on 2027-01-01.
- **Decision:** a third type shows every tested person as a point, after the first scatter plot of Yuan & Hayashi (2010,
  pp. 338-339).
  - Vertical: how unusual the answers are, the p-value of `person_fit()`. Horizontal: how far the factor scores are from the
    mean of the person's group, over all factors at once, also as a p-value. Both positions are quantiles of the normal
    distribution, `qnorm(1 - p)`; the axes show p-values.
  - Dashed lines at `1 - level` on both axes divide the plot into four fields: ordinary persons, unusual answers only, extreme
    scores only, and both. Extreme scores are no misfit. The caption and the help page say so.
  - The 10 persons with the smallest p-values of the answers are named by their row; `n` and `persons` name others, and
    everybody stays in the plot. A model with several groups has one panel per group.
  - In the interactive version (entry 94) every point has a tooltip: distance, *df* and p-values of the answers, distance, *df*
    and p-value of the factor scores, and the scores on the single factors in SDs from the mean.
- **Why:** the other types show single persons. This one shows all of them and tells whether unusual answers come from persons
  with ordinary or with extreme scores.
- **How extreme the scores are:** the squared Mahalanobis distance `f2 = s' V^- s` of the posterior means `s` of the factors,
  as deviations from the mean, where `V` is the covariance matrix of the scores of persons who answered the same items.
  - Continuous items: `f2` equals the distance of the Bartlett scores (Yuan & Hayashi, 2010, Eq. 10) and what `d2` leaves of the
    distance of the answers from their means. It follows chi-square with as many degrees of freedom as the answered items
    measure factors.
  - Ordinal and mixed items: in `V` the category of an answer counts as a less reliable indicator, with the share of the variance of
    the latent response that the category keeps. The p-value compares the person with the simulated persons, whose scores
    `person_fit()` has anyway.
- **Alternatives:**
  - for ordinal items the mean and the covariance matrix of the scores of all simulated persons, as in the first plan. Scores
    from fewer answers are closer to the mean, so with missing answers this treats persons unequally: with 30% missing, .055 to
    .144 of the persons with complete answers are extreme at p <= .05, and .017 to .098 of those with two or more missing ones.
    With the definition above it is .038 to .057 and .044 to .062 (seven scales; the eighth is under *Limits*). With complete
    answers both definitions agree on all but 0 to 1.6% of the persons;
  - distances instead of p-values, as Yuan and Hayashi draw them. With missing answers the degrees of freedom differ between
    persons, and with ordinal items the distribution of the distances is not known;
  - a QQ plot of the p-values and the influence of single persons on the estimates: not now (the maintainer).
- **Details of the implementation**, chosen by the implementer:
  - P-values below 1 / 100,001, the smallest one with the default `n_sim`, are triangles at the end of the axis. The chi-square
    p-values of continuous items can be so small that they would determine the axis.
  - The number of a person stays in the field of the person and has a halo in the color of the background, so that no line and no
    point runs through it. Numbers avoid all points of the field, but among more than 500 only those of the persons with a number:
    otherwise there is no free place nearby, and with 5000 persons chosen numbers were on top of each other.
  - The plot shows the p-values without correction and says so if `person_fit()` corrected them. A corrected p-value of 1 for most of
    the persons would put them all in one line.
- **Consequences:** the attribute `lavdiag_person_fit_model` has a new element `extreme` with the factor scores of the tested
  persons, their distances and p-values. The table, the p-values, the messages and the random numbers of `person_fit()` are
  the same as before. Results of earlier versions have to be computed again for this plot.
- **Limits:** scales with few items of two categories have few different scores, and the lowest and the highest one are not rare
  enough to be extreme. With 12 of them on one factor .034 and .037 of the persons are extreme at p <= .05; in the other 17 cells
  it is .047 to .050. With 9 of them (the eighth scale) and complete answers nobody is extreme. With 30% missing answers,
  persons with more and with fewer answers are not comparable on this scale: .090 of those with complete answers are extreme,
  but .015 of those with five or more missing ones. The alternative gives .090 and .000. The help page says so.
- **Evidence:** `dev/simulations/person-fit-function/extreme_scores.log`; `tests/testthat/test-person_fit.R` compares the values with
  Bartlett scores of lavaan and with a computation by hand.
- **Decided by:** the maintainer: the plot, its axes, lines, names, panels and the content of the tooltips. The definition for ordinal
  items with missing answers: the implementer; the maintainer was told about it with the drawings.
- **Added on 2027-01-01**, after the maintainer had seen the finished plot:
  - Decided by the maintainer: the points of the persons chosen by `n` or `persons` are red. In the interactive version their
    numbers are not in the plot by default, because the tooltips show them.
  - Chosen by the implementer: the argument `show_rid = !interactive`, with which the default can be changed. It is not called
    `show_numbers`, because the numbers in the overview are the answers.
  - Chosen by the implementer: the red points are opaque and above the others, so no other point hides them. Color is not the only
    cue, because some people can hardly tell this red from the gray of the points: red points are also larger. A thin ring in the
    color of the panel separates them where they overlap; without it, two of six chosen persons among 5000 looked like one. The
    caption explains the red instead of a legend. The data of the plot say in the column `marked` who is red.
  - Chosen by the implementer: ggrepel gets the drawn size of the points and `force = 5`. With its defaults, a number could hide the
    red point that it belongs to, in one plot completely (measurements in the pull request).
  - The help page warns that red alone is no sign of misfit: somebody always has the smallest p-values.

## Precision of scores

### 104. `score_precision()` and `score_precision_plot()`: precision of factor scores and sum scores over the factor

- **Date:** 2027-01-02.
- **Decision:** one function returns a table, another one draws it, as with `person_fit()`.
  - For every value of the factor, `score_precision()` compares the factor score (information of all answers) with the sum or mean of the
    items (squared slope divided by the variance). Both are on the scale of the factor; the error of the sum in points is an
    additional column.
  - The conditional reliability is the one of Nicewander, with the same formula for both scores. The reliability of a score as a whole is a
    table of its own, because it is not the mean of the curve. `r2_factor`, the squared correlation with the factor, can be
    compared between the scores. `reliability`, for the sum only, is the coefficient of Green and Yang.
  - The curves take the parameters of the model as known. The help page and the caption of the plot say so.
  - The plot shows the standard error. On request, an axis on the right shows the conditional reliability or the information.
    It is a second scale for the same curves and not a second set of curves, because in SDs of the factor each of the three
    quantities follows from the others. By default both axes are in SDs of the factor in the group, so that one right axis is
    valid in all panels.
  - Items that load on several factors, and residual covariances of ordinal items, are errors.
- **Why:** no function of the package showed in which part of its scale a factor is measured well, or what is lost by using a sum.
  The error in points alone points to the wrong part of the scale (Nicewander, 2019).
- **Alternatives:** the definition of Raju et al. for the conditional reliability, and Samejima's information of the sum score: see "Two
  definitions" and "Contradictions" in the document below. A correction of the curves for estimated weights, as an option or by
  default: postponed, because no work describes one for these models and it would need a simulation study. A table that gives the
  factor score for every sum score: postponed, because it describes the persons with this sum and not the error at a value of the factor.
  Reliability or information as the only axis: not chosen by the maintainer, who proposed the axis on the right.
- **Evidence:** `dev/research_notes/score_precision.md` and `score_precision_checks.R` for the formulas; `test-score_precision.R`
  compares with the standard errors of Bartlett scores in lavaan and with Table 1 of Green & Yang (2009).
- **Decided by:** the maintainer (scope, axis on the right, approval of the interface); names, units of the axes, limit of the y axis
  and other details were proposed by Claude.
- **See also:** "Open questions"; entry 106 for scores from all items of the model.

### 106. `score_precision()`: a second value, `r2_all_items`, for factor scores from all items of the model

- **Date:** 2027-01-02.
- **Decision:** the precision of the scores as a whole gets the column `r2_all_items`, the squared correlation with the factor of the score from
  all items of the model. `r2_factor` and the curves stay as they are, for the items of the factor.
  - It is `NA` for sum scores, and equal to `r2_factor` if the other items say nothing about the factor.
  - `print()` shows it only if it differs from `r2_factor`.
  - Where it cannot be computed (residual covariances of ordinal items, or ordinal items without residual variance, among the related
    items), it is `NA` and a message gives the reason. The other results do not depend on it.
- **Why:** the function treated every factor alone. That is right for ML and Bartlett scores if every item loads on one factor. Regression
  and EBM scores of correlated factors also use the items of the other factors, so `r2_factor` is too low for them.
- **Alternatives:** replacing `r2_factor`, rejected: it says how well the scale itself measures, and it can be compared with the sum
  of the same items. Curves for scores from all items, not done: at a given value of the factor these scores are pulled toward what the other
  factors predict, so their precision depends on the values of these factors, too. Only the approximation that gives the proposal of
  the importance sampling, without the sampling: not accurate enough (`dev/architecture.md`, "Precision of scores").
- **Evidence:** check 10 in `dev/research_notes/score_precision_checks.R` compares with sums over all patterns: the largest error
  in six models is .0023. `test-score_precision.R` compares with the regression scores of lavaan and with two ordinal factors.
- **Decided by:** the maintainer, 2027-01-02; the name of the column, the method of computation and the rule for printing were proposed by
  Claude.
- **See also:** entry 104.

## Comparison of models

### 62. `compare_fit()`: one table for several models, with checks that they are comparable

- **Date:** 2026-12-30.
- **Decision:** a new exported function `compare_fit(..., reference = c("previous", "first"))`. It returns one row
  per model, in the order given, with global fit, the largest residual correlation, the number of significant
  ones, the differences from the reference model and the chi-square difference test.
- **Why:** `semTools::compareFit()` covers most of the global part. It sorts the models by degrees of freedom,
  has no residual correlations, and only warns if the numbers of cases differ.
- **Details of the implementation**, chosen by the implementer:
  - One variant of CFI, TLI and RMSEA for all models, because a difference between two variants means
    nothing: robust if finite for every model, otherwise scaled, otherwise standard. The column `variant`
    names it. The chi-square test is the scaled one whenever the models have it.
  - Models that differ in the data or in how they were fitted are an error, not a warning. This includes
    different fixed covariates: the likelihood is conditional on them, so the AIC of `x1 ~ x2 + x3` and
    `x2 ~ x1 + x3`, two equivalent models, differs unless `fixed.x = FALSE`.
  - Nesting is checked with `lavaan::lavTestNET()`. Not nested or equivalent: no test, no warning. Undecided:
    `NA` with the reason of lavaan.
  - The method of the scaled difference test for MLR and MLM fits is `"satorra.2000"`, not lavaan's default
    (entry 67).
  - If the scaled difference test cannot be computed, the test is `NA` with the message of lavaan. The same
    holds for ULS and DWLS without a scaled test, as in `modification_indices()`.
  - `sam()` and blavaan fits are errors: lavaan computes the fit measures and residuals of `sam()` fits for the
    structural part only.
- **Alternatives:**
  - the indices that lavaan reports for each model. Rejected: with WLSMV the model without equal thresholds
    would have robust and the others scaled indices;
  - a warning and `NA` for AIC and BIC if the fixed covariates differ. Rejected: refitting with
    `fixed.x = FALSE` gives all columns;
  - the unscaled difference test that `lavTestLRT()` returns if the scaled one fails. Rejected: it is another
    test than in the other rows, and for WLSMV it has no chi-square distribution;
  - one call of `lavTestLRT()` for all models. Rejected: if two of them are equivalent, lavaan 0.7-4 returns
    unscaled tests for all pairs. For the Holzinger-Swineford items in three categories (WLSMV, two schools;
    configural, equal thresholds, equal thresholds and loadings) the last test is then 4.31 instead of 5.37;
  - cut-offs for the differences or a verdict. Rejected: `sources/` has no literature on them.
- **Consequences:** an index can differ from the one reported for a single model. For models with
  `conditional.x = TRUE` the columns of the local fit were `NA` until entry 65.
- **Evidence:** `test-compare_fit.R`: values against `fitMeasures()`, `lavTestLRT()` and `resid_cor()` for ML,
  MLR and WLSMV; both orders of the models; the two regressions with and without `fixed.x`; the errors; a dataset
  with a negative scaling factor by lavaan's default method. No simulation study was run.
- **Decided by:** the maintainer (interface, 2026-12-30); the implementer (rest).

## Dependencies

### 36. lavaan 0.7-4 or later is required

- **Date:** 2026-12-24.
- **Decision:** `DESCRIPTION` requires `lavaan (>= 0.7-4)`. Before, it named no minimum
  version, and R installed and loaded lavDiag with any lavaan. Nothing is added to support
  older versions; entry 37 removes the little code that did.
- **Why:** lavaan 0.7-4 is the oldest version with which the whole test suite passes, and
  the version the package was developed with. With older versions, parts of the package
  stop or return other numbers, and nothing told the user. CRAN checks with the current
  lavaan only, so its checks do not show this either.
- **Effect:** R refuses to load lavDiag with an older lavaan. `install.packages()` installs
  a newer lavaan together with lavDiag if the installed one is too old: it treats a package
  below a `>=` requirement as missing (`utils:::.clean_up_dependencies2()`, read in the
  source of R 4.6.2; not tried). Who cannot update lavaan cannot use this version of
  lavDiag. Nothing changes for users of lavaan 0.7-4.
- **Alternatives:**
  - `lavaan (>= 0.7-3)`. No function of the package fails with lavaan 0.7-3, and all 154
    compared calls give the results of 0.7-4. One test ends in an error, because its own fit
    converges with lavaan 0.7-4 only, and four tests that compare `plausible_values()` with
    lavaan's EAP scores are skipped, because only lavaan 0.7-4 has them. This would need a
    changed test, for a version that was the current one on CRAN for two months.
  - Supporting lavaan 0.7-2 or 0.6 by code. The references need
    `lavaan::lavTech(fit, "constraints.nullspace")`, which exists from lavaan 0.7-3; the
    replacement is an internal slot of the fit. `lavResiduals()` would get the argument
    `h1.acov` under its old name. With both changes tried in memory, the references of
    lavaan 0.7-2 agree with those of 0.7-4 except for one model with equality constraints
    (fifth digit, not explained). With lavaan 0.6-21 a two-group model with equal loadings
    fails the comparison with lavaan, the reference of a FIML fit has other values, and
    models with ordinal and continuous indicators have no reference. lavaan 0.6 also has no
    standard errors for the ML factor scores of ordinal indicators, which lavDiag cannot
    replace. The 127 tests that fail with lavaan 0.6-21 would need expectations by version,
    and CI a check with an old lavaan, without which the support would not last.
  - No minimum version, the state before.
- **Evidence:** `dev/simulations/lavaan-versions/`; the README names the file of every
  number.
  - Tests with a failure or an error, of 270 (`results/tests.csv`):

    | lavaan | 0.6-19 | 0.6-20 | 0.6-21 | 0.7-2 | 0.7-3 | 0.7-4 |
    |---|---|---|---|---|---|---|
    | Tests | 128 | 127 | 127 | 110 | 1 | 0 |

  - Of the 154 calls of exported functions that work with lavaan 0.7-4, 41 stop with each of
    the three 0.6 versions, 38 with 0.7-2 and none with 0.7-3
    (`results/smoke_compare.txt`).
  - `constraints.nullspace` is unknown to `lavTech()` of lavaan 0.6-19 to 0.7-2, and
    `h1_acov` is an unused argument of `lavResiduals()` in lavaan 0.6-19 to 0.6-21
    (`results/probes_<version>.log`, parts 2 and 1).
  - The references with the two changes in memory: `results/probe_patched_<version>.log`.
  - `tests/testthat/test-lavaan_version.R` fails if the requirement is removed or lowered.
- **Decided by:** the maintainer, between `(>= 0.7-4)` and `(>= 0.7-3)`, after the study; the
  agent that ran it recommended 0.7-4 and against the support by code.

### 37. No code for versions of lavaan that `DESCRIPTION` does not allow

- **Date:** 2026-12-24.
- **Decision:** the code that only served a lavaan older than the required one is removed,
  in the pull request of entry 36:
  - `.fs_lavaan_parallel()`, which asked whether `lavaan::lavPredict()` has the argument
    `parallel`, with the warning of `.fs_parallel()` that lavaan cannot score in parallel,
    and the test of this case ("an older lavaan without parallel scoring is used
    sequentially"). `.fs_lavaan_scores()` now always passes `parallel`.
  - The skip of the four tests of `plausible_values()` that compare its draws with
    `lavaan::lavPredict(method = "EAP")`. Without the method they now fail.
- **Why:** with lavaan 0.7-4 or later this code cannot run, and its test ran only with a
  mocked answer. A skip that can no longer be justified by an old lavaan would hide it if a
  later lavaan lost the method: the comparison would be dropped without notice.
- **Effect:** no value that a function returns changes. If the requirement of entry 36 is
  ever lowered, this code has to come back first.
- **Alternatives:** keeping the code in case the requirement is lowered again.
- **Evidence:** `dev/simulations/lavaan-versions/results/probes_<version>.log`, part 3: the
  arguments `parallel`, `ncpus` and `cl` exist in lavaan 0.7-2, 0.7-3 and 0.7-4, and the
  method `"EAP"` in 0.7-4. `devtools::test()` passes without the removed code (the pull
  request names the numbers).
- **Decided by:** the maintainer, asked after entry 36.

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

Nothing here is decided; the pull request that settles a question adds its entry
above, with the evidence.

The study `dev/simulations/item-fit-reference/` leaves the following questions about `item_fit()`
(entries 44 to 46) open. Paths are relative to that directory; its `README.md`, "Results", explains the
numbers. They are about Q1, which a new test has replaced (entries 105 and 108). The questions about more replicates, about
ties and about scores from the other items matter only as long as Q1 stays for some models; the others have
to be answered for the new test.

- **Can the test keep its level if the factor is not normal?** With a factor of skewness 1, .38 of the items that follow the
  model are rejected by `chi_post` and .32 by `max20` (`dev/simulations/item-fit-confirm/rules.csv`). `item_fit()` only
  warns, because an adjustment for the skewness did not pass the rules of the study (entry 105). Open: whether the residuals
  should be computed with an estimated distribution of the factor (`dev/simulations/item-fit-plan.md`, study 2).
- **Are more replicates worthwhile?** The default of `item_fit()` is just enough for `p_adjusted < 0.05`
  with Holm's correction (entry 46), 99 to 240 for 4 to 12 items. For 5 or more items, a rejection after
  the correction then needs an item whose observed Q1 is above all simulated ones. The variation of
  p-values between seeds and the gain in power from more replicates have not been studied.
- **Can the test keep its level for ordinal items with data missing at random?** A second study,
  `dev/simulations/item-fit-missing/` (one factor with 4 or 6 items; numbers from its
  `results_actions/summary.csv`), used `item_fit()` with missing data. With 15 and 30% of the values
  missing completely at random the level is kept (.039 to .063 of the items of correct models rejected,
  complete data included), and also for continuous items fitted with FIML and values missing depending on
  another item (.054 and .056). For ordinal items fitted with pairwise deletion and such values it is
  .050 and .052 with N = 300, but .076 and .080 with N = 1000. This is consistent with the inconsistency
  of pairwise deletion under MAR (`check.log` there, section 9), but no consistent estimator was run, and
  the replicates take the missing cells as given, unrelated to the responses, so the cause is not proven.
  Open: whether another estimator or another way to give missing cells to the replicates keeps the level,
  and whether `item_fit()` should warn. The new tests keep their level there: with five categories, a quarter of the values missing at
  random and N = 300 and 1000 they reject .045 to .060 of these items (`dev/simulations/item-fit-function/results/rates.csv`). Stronger forms of
  missing values are a question of study 4 (`dev/simulations/item-fit-plan.md`). Not studied:
  values missing depending on the unobserved response itself (MNAR), listwise deletion, more than one factor or group, and other numbers of categories.
- **Do ties of the ordering variable need a tolerance?** Ties are defined by exact equality. ML
  scores of ordinal items that differ by 5e-11 or less make single p-values depend on the machine
  (`compare_platform.csv`, `compare_platform_ties.csv`) and may explain part of the dependence on
  the version of lavaan (`results_cran/compare_lavaan.csv`). A tolerance would change the
  statistic. Its effect on level and power has not been studied.
- **Should `item_fit()` give a message for short scales with ordinal items?** The help page describes
  their low power. With 4 items or 3 per factor the power is .02 to .31 on plausible values (RMSD,
  refit), although the same misfit is found in .96 to 1.00 of the datasets with N = 1000 on the true
  latent values (`results_actions_*/summary.csv`).
- **Is the item to be judged against scores from the other items?** In a pilot (critical values from
  the correct model, no reference by simulation yet), Q1 with such scores had more power in all 12 cells
  with 4 or 6 ordinal items or 3 per factor, by .03 to .21, and less in most cells with continuous items,
  by up to .39 (`results_pilot/pilot_rest.csv`). Its level with a refit reference is not known.
- **Should `item_fit()` give a message for items with two categories?** The help page says that the test
  has almost no power for them on short scales. With 6 items Q1 finds the misfit in .03 to .13
  (50/50) and .02 to .05 (80/20) of the datasets, also at N = 1000, where the true latent values show it in
  .89 and 1.00 (50/50) and .67 and .42 (80/20). With 12 items at N = 1000 it is .64 and .78 (50/50), but .12
  and .28 with 80/20 (`results_actions_formats_*/summary.csv`). A test without a rejection says little
  there. With 4 items the power was not studied.
- **Would another ordering variable show omitted cross-loadings?** The help page says that the test
  does not detect them. With the cases ordered by the item's own factor and the refit reference, the
  item is rejected in at most .10 of the datasets, with continuous and with ordinal items, over all forms and estimated scores (`results/summary.csv`,
  `results_actions_crossload/summary.csv`); with the exact test in at most .18 (`crossload_exact.csv`).
  Another ordering variable has not been studied.

The fit of single persons is tested by `person_fit()` (entries 70 to 77, 79 to 84, 87, 89 to 92, 94 and 96). The literature is summarized in
`dev/research_notes/person_fit.md`; the simulation studies are `dev/simulations/person-fit/` and
`dev/simulations/person-fit-function/`. "Log" below is `design_checks.log`, and "part 4" is a part, of the first one. Open
are:

- **Can the p-values of `"conditional"` depend less on the smoothing if items have two categories?** With 12 such items,
  half or twice the basis dimension of the smooth terms changes the p-values near .05 by .04 (RMS) and the decision at
  .05 for 2.6 to 2.7% of the persons, although the share of flagged persons stays the same
  (`dev/simulations/person-fit-function/distance_checks.log`, section 6). The help page says so.
- **Does the function later get a reference for ordinal items in a continuous model?** Postponed (entry 71). The
  simulated persons would get answers in the same categories, and their distances would come from the continuous model
  of the user. This needs a simulation study of its own.
- **What does the function say about the reason?** The test does not tell careless answers from a response style. With
  six items of five categories it flags .51 of the persons who prefer the end categories and .71 of those who answer
  at random, but nobody who avoids the ends, .04 of those who mostly tick the middle category, and agreement as a
  style and identical answers to all items only if some items are worded negatively (exact; log, section 9). If all
  people differ in their preference for the ends, .10 to .14 are flagged instead of .05 although the model fits well
  (part 4). Ferrando & Lorenzo-Seva (2016, p. 475) propose a second step for flagged persons: the regression of their
  answers on the expected ones, whose slope is flat for random and steep for extreme answers. Open is whether the function
  offers it.

Open about `score_precision()` (entry 104; literature in `dev/research_notes/score_precision.md`) are:

- **How much precision do factor scores lose because their weights are estimates?** The curves take the parameters as known, which favors
  factor scores over sum scores in small samples. Liu & Pek (2026), *Summed versus estimated factor scores: Considering uncertainties when
  using observed scores*, show by simulation that sum scores can be the better ones with 30 and 60 persons. The literature searched on 2027-01-02 has
  no tested correction for factor models. Candidates are a parametric bootstrap with refitting, the loss of precision counted twice, and for
  continuous items the formula of Browne (1975); the one made for factor scores (Budescu, 1983) aims at another value. In a pilot with
  continuous items the last two came close from 60 persons on. Reasons, numbers and what is open: `dev/research_notes/score_precision.md`,
  "Estimated weights". A simulation study has to decide, above all for ordinal items and single values of the factor. Its
  first part, the scores as a whole with one and with three factors, is planned in `dev/simulations/score-precision-weights/`.
- **What if the model is wrong?** The precision refers to the common factor. Reliable content that only one item has counts as error. How the
  comparison of the two scores changes with misfit has not been studied.
- **Should there be a table that gives the factor score and its SD for every sum score** (Thissen et al., 1995)? Postponed, as a function of
  its own. The same holds for the expected item mean in `factor_scores()`, proposed by the maintainer on 2027-01-02.
- **Factors with cross-loadings, and residual covariances of ordinal items:** no work gives the precision at a value of the factor for them.
