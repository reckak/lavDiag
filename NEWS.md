# lavDiag (development version)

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

### Model summaries and utilities
* `parameter_estimates()` — enhanced extraction of standardized parameter estimates with robust SEs.
* `model_info()` — extracts compact model metadata (grouping, variables, parameterization, etc.).
* `hopper_plot()` — summarizes fit indices and modification indices across multiple models.
