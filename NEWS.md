# lavDiag (development version)

### Parallel processing (CRAN archival, #16)

* lavDiag no longer starts `parallel::detectCores() - 1` local workers, which
  overused CPUs on shared machines and got version 0.1.0 archived on CRAN.
  The default number of workers in `lavPredict_parallel()`, `prepare()` and
  `item_data()` is now `parallelly::availableCores(omit = 1)`, which respects
  `mc.cores`/`MC_CORES`, `_R_CHECK_LIMIT_CORES_`, job schedulers (e.g. Slurm)
  and cgroups. A larger `workers` value is reduced to
  `parallelly::availableCores()` with a warning. One worker means sequential
  processing. 'parallelly' is a new direct dependency; it was already
  required by 'future'.
* `plan = "auto"` (the default, also used by `augment()`) now uses a parallel
  plan that you have set with `future::plan()` as is, instead of replacing it
  with `multisession` during the call. When the current plan is sequential,
  which is the default, lavDiag still uses `multisession` with the number of
  workers above. lavDiag cannot tell an explicit
  `future::plan(future::sequential)` from the default plan; to run
  sequentially, pass `plan = "sequential"`.
* `item_data()` sets its plan once and also uses it for the factor scores and
  for `prepare()`, so it starts at most one pool of workers per call, and
  `item_data(plan = "sequential")` no longer starts workers when it computes
  the factor scores. `prepare()` likewise computes the factor scores once,
  under its own `plan`.
* `plan = "cluster"` now works; it previously passed the cluster object to
  `future::plan()` instead of `future::cluster`.
* These changes affect speed and the number of R processes only; results are
  unchanged.

### Changes in output

* `item_data()` now stores its metadata (items, latent variables, loadings,
  value maps, column prefixes) in the attribute `lavdiag_item_meta` instead of
  the element `meta`, so printing the result no longer fills the console with
  them. The result has class `lavdiag_item_data`; it is still a list with the
  elements `original_data`, `metrics` and `new_data`, and its `print()` method
  shows these three. Read the metadata with `attr(x, "lavdiag_item_meta")`
  instead of `x$meta`. `item_plot()` reads the attribute and still accepts
  results of older versions with the element `meta`. Results are unchanged.

### Bug fixes

* `prepare()` no longer hides errors. It runs the continuous and ordinal
  branches only for indicator types present in the model, and an error in a
  branch stops it with the original error message instead of "Neither
  continuous nor ordinal branch succeeded". Previously, a failing branch of a
  mixed model was silently left out of the result.
* `lavPredict_parallel()` with a single worker now returns the same columns
  for models with ordinal items as with several workers: the observed data
  first, as plain numeric vectors, then the factor scores. Previously
  `augment()` and `item_data()` failed for such models when only one worker
  was used (for example on a machine with two CPU cores), which became the
  default on CRAN with the fix above.
* `item_data()` now works with binary items. With `fam_ord = "ocat"` (the
  default), or `fam_cont = "ocat"`, an item with two observed categories in a
  group stopped the call with the mgcv error "not enough finite derivatives",
  because `mgcv::ocat()` needs at least three categories. Such items are now
  fitted with `binomial(link = "logit")`, which is the two-category case of
  the `ocat` model. Results for items with three or more categories are
  unchanged.
* `item_data()` no longer fails with the mgcv error "A term has fewer unique
  covariate combinations than specified maximum degrees of freedom" when the
  factor scores of a latent variable take fewer than 10 distinct values in a
  group, as with a factor measured by three binary items (at most 8 response
  patterns). The smooth of such a latent variable now uses a basis dimension
  `k` equal to the number of distinct scores (the mgcv default is 10), or a
  linear term with two or fewer, and `item_data()` warns. When each score
  belongs to a single response pattern, the score determines the item
  responses, so the empirical curves are unstable and of limited use. Results
  are unchanged when every latent variable has at least 10 distinct scores.
* `item_plot()` now orders the panels as `sort` and `sort_dir` request. With
  `show_metrics = TRUE` (the default), the panels were always in alphabetical
  order of the item names, and `sort = "none"` did not keep the order of
  `items`. When sorting, items without metrics are now drawn last instead of
  being left out of the plot. In multi-group plots, the group columns now
  follow the order of the groups in the model (as in
  `lavaan::lavInspect(fit, "group.label")`) instead of the alphabetical order
  of the group labels. The plotted curves, points and metric values are
  unchanged.
* The default `fallback_method` of `lavPredict_parallel()` is now `"EBM"`
  instead of `c("EMB", "EBM")`. lavaan has no method `"EMB"`, so every
  correction of extreme factor scores first called
  `lavaan::lavPredict(method = "EMB")`, which failed with an "unknown method"
  error, and then used `"EBM"`; the documentation said that `"EMB"` was tried
  first. `fallback_method = "EMB"` still works, with a deprecation warning, and
  means `"EBM"`. Results are unchanged.
* The documentation of `item_data(data = )` now says what the argument
  accepts: the output of `lavPredict_parallel()` (for multi-group models, its
  per-group list). It described raw data, which `item_data()` cannot use
  because the empirical curves need the factor scores. The code is unchanged.
* `lavPredict_parallel(distinct = "always")` no longer fails with "Can't
  subset `.data` outside of a data mask context" in models with ordinal
  items; the same happened with `distinct = "auto"` from
  `distinct_threshold` (50,000) rows on. It now gives the same scores as
  `distinct = "never"`.
* `resid_cor()`, and with it `resid_qq()` and `hopper_plot()`, no longer
  use `.data$` inside `dplyr::select()` and `dplyr::relocate()`, which
  tidyselect 1.2.0 deprecated with a warning and a later version may turn
  into an error. Results are unchanged.

### Bug fixes: ordinal indicators (results change)

* Model-implied category probabilities of ordinal indicators now follow
  the lavaan model under both parameterizations:
  P(Y = c | eta) = Phi((tau_c - nu - lambda' eta) / sqrt(theta)) -
  Phi((tau_{c-1} - nu - lambda' eta) / sqrt(theta)), with the threshold
  parameters tau and the residual variance theta of the latent response y*.
  This changes, for ordinal items, the `.pr_*`, `.yhat_*`, `.resid_*`,
  `.se_yhat_*` and `.yhat_lwr_*`/`.yhat_upr_*` columns of `augment()`, the
  `m_est_*`/`m_lwr_*`/`m_upr_*` curves of `prepare()`, and the model curves and
  agreement metrics of `item_data()`. Three errors are corrected:
  - Under `parameterization = "delta"` (the default in lavaan for WLSMV), the
    residual standard deviation of y* was taken as 1 instead of sqrt(theta),
    where theta = 1 - lambda^2 psi in a one-factor model. The probability
    curves were too flat, and the model no longer reproduced the observed
    category proportions (for example .368/.312/.321 instead of the observed
    .349/.356/.296 for x1 of `HolzingerSwineford1939` cut into three
    categories).
  - Thresholds were taken from `lavInspect(fit, "th")`, the model-implied
    standardized thresholds, instead of the threshold parameters. This was
    wrong under `parameterization = "theta"` and in multi-group models with
    free latent means, intercepts or scale factors.
  - In multi-group models, the delta-method standard errors of `augment()`
    used the parameter covariances of the first group for every group, and
    they were all `NA` when parameters were constrained equal across groups
    (`group.equal`). Under `"theta"`, `prepare()` ignored the sampling
    variance of free residual variances.

  The delta-method standard errors now include every parameter the
  prediction depends on. Under `"delta"`, that includes the factor variances
  and covariances, regression coefficients among latent variables and scale
  factors that determine theta. In one-factor models of x1-x3 of the
  `HolzingerSwineford1939` example above, expected scores on the 1-3 scale
  changed by up to 0.15 in a single-group model and by up to 0.46 in a model
  with two groups (`group = "school"`).
* Ordinal indicators that are outcomes of a regression, which lavaan
  represents by phantom latent variables, now give an error in `augment()` and
  `prepare()` instead of silently wrong predictions. An ordinal item with a
  non-positive residual variance (Heywood case) gets `NA` predictions with a
  warning instead of a residual standard deviation of 1.
* `augment()` now passes `vcov_type` to the ordinal branch as well; before,
  the ordinal SEs/CIs ignored it. `vcov_type` is the `type` argument of
  `lavaan::vcov()`, which accepts `"free"` and `"user"` (both give the same
  SEs of predictions). The documentation no longer suggests `"sandwich"`,
  which lavaan rejects: the kind of standard errors (e.g., robust) is set
  when the model is fitted. If `lavaan::vcov()` fails, the error message now
  includes the reason given by lavaan.
* Ordinal items keep the codes of your data. lavaan stores an ordinal item as
  the numbers 1, ..., K of its categories, and lavDiag reported everything on
  that scale, so items coded 0, 1, 2 came back as 1, 2, 3. Now the observed
  ordinal columns of `lavPredict_parallel()` and `augment()`, the expected
  scores E(Y) with their CIs and residuals (`augment()`), the model-based
  curves (`prepare()`) and the model-based and empirical predictions and
  category values of `item_data()` and `item_plot()` use the numeric codes of
  the data the model was fitted to. For items coded 0, 1, 2 these values are
  1 lower than before (residuals and standard errors are unchanged); for
  binary items coded 0/1, E(Y) is now P(Y = 1). With unequally spaced codes
  (e.g. 0, 1, 5), E(Y) is the probability-weighted mean of these codes, not
  of 1, ..., K. Items coded 1, ..., K and items whose categories have
  non-numeric labels (ordered factors such as `"low"`, `"mid"`, `"high"`)
  give the same results as before. The probability columns of `augment()`
  are named after the codes too (`.pr_X0__y1` for code 0 of item `y1`).
  `model_info()` has two new elements, `ov_ordinal_levels` (the category
  labels, from `lavaan::varTable()`) and `ov_ordinal_scores` (the values
  used). `augment()` now stops with an error when `data` holds values of an
  ordinal item that are not among its codes.
* `lavPredict_parallel()` with `correct_extremes = TRUE` (the default) now
  re-scores rows whose ML factor scores are not finite. The ML scores from
  lavaan are `NA` (or infinite) for response patterns in which every indicator
  of a factor is in its lowest or highest category. The extreme-score metric of
  these rows was `NA`, so they were never flagged, although they are the rows
  the correction is meant for. They now get the scores of the fallback method
  (`"EBM"`), are marked in `.fs_corrected`, and `diagnostics = TRUE` reports their
  `.fs_metric` as `Inf`; rows with all indicators missing keep `NA`. This
  changes results: these cases had `NA` factor scores and predictions in
  `augment()`, were left out of the GAM fits and metrics of `item_data()`, and
  were dropped from `item_plot()` with the ggplot2 warning "Removed rows
  containing missing values". In a CFA of x1-x9 of `HolzingerSwineford1939`
  cut into three categories, 3 of 301 cases are affected; in a simulated
  two-factor model with four 4-category items per factor, 15 of 500; with
  three binary items for one factor of a simulated two-group model, 229 of
  2000.

# lavDiag 0.1.0

* **Initial CRAN release.**
* Provides diagnostics and visualization tools for latent variable models fitted with `lavaan` or `blavaan`.

### Core functionality
* `augment()` — augments fitted models with predicted values, residuals, SEs, and CIs (continuous, ordinal, or mixed indicators).
* `prepare()` — constructs model-based item curves and latent grids for continuous/ordinal indicators.
* `lavPredict_parallel()` — robust, parallel wrapper for `lavaan::lavPredict()` with automatic handling of ordinal data.

### Item-level diagnostics
* `item_data()` — extracts model-based and empirical item-level information for plotting or inspection.
* `item_plot()` — visualizes empirical vs. model-implied item curves, including confidence intervals.

### Residual diagnostics
* `resid_cor()` — computes residual (co)relations and z-statistics.
* `resid_corrplot()` — visualizes residual correlations using `corrplot`.
* `resid_qq()` — draws Q–Q plots of residual correlation z-statistics.
* `hopper_plot()` — plots the largest absolute residual correlations of a fitted model (per group in multi-group models).

### Model summaries and utilities
* `parameter_estimates()` — enhanced extraction of standardized parameter estimates with robust SEs.
* `model_info()` — extracts compact model metadata (grouping, variables, parameterization, etc.).
