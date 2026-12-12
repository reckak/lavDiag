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
