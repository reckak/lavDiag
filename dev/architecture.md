# lavDiag architecture

How the package is put together: which function calls which, what each returns,
and the naming conventions that tie the outputs together. Keep this file in sync
with the code: update it in the same change that alters a call path, an output
structure or a naming convention.

## Data flow

```text
fitted lavaan model (fit)
|
+-- model_info(fit) ............................ named list of metadata ("info")
|
+-- lavPredict_parallel(fit) ................... observed data + factor scores ("data")
|     +-- continuous-only model, or a plan with one worker: one lavaan::lavPredict() call
|         (with ordinal items, columns laid out as in the chunked path: data, then scores)
|     +-- model with ordinal items: chunked lavaan::lavPredict() via furrr,
|         with dummy rows so every chunk sees all categories / non-zero variance
|     +-- optional re-scoring of extreme factor scores (EMB/EBM fallback)
|
+-- augment(fit, data, info) ................... one row per case
|     +-- .augment_continuous()  yhat = nu + Lambda * eta, residuals, delta-method SE/CI
|     +-- .augment_ordinal()     y*, category probabilities, E[Y], residuals, SE/CI
|     (mixed models: both branches, then merged on .rid/.gid)
|
+-- prepare(fit, data, info) ................... synthetic latent grid, one latent varied at a time
|     +-- lavPredict_parallel() once, if data is NULL and the model has ordinal items
|     +-- .prepare_continuous()  m_est/m_lwr/m_upr per item x latent
|     +-- .prepare_ordinal()     same for ordinal items; parallel over (group x latent) via future.apply
|     (each branch runs only if the model has that indicator type; an error in a
|      branch stops prepare() with the original error as parent; mixed models:
|      full join of both branches on .rid/.gid/.group/.latent_var)
|
+-- item_data(fit) ............................. augment() + one GAM per item and group (furrr)
|     |                                          + prepare() grid scored by the GAMs
|     +-- item_plot(x, latent) ................ ggplot of model vs empirical curves
|
+-- resid_cor(fit) ............................. lavaan::lavResiduals() as a tidy table
|     +-- resid_qq(fit) ....................... Q-Q plot of residual z-statistics
|     +-- hopper_plot(fit) .................... largest absolute residual correlations
+-- resid_corrplot(fit) ........................ corrplot of residual matrices (base graphics)
|
+-- parameter_estimates(fit) ................... lavaan::parameterEstimates()/standardizedSolution()
      +-- plot_cfa(fit) ....................... visNetwork path diagram per group
```

Two patterns recur everywhere:

- **Reuse of expensive inputs.** `augment()`, `prepare()` and the internal
  branches accept `info` (from `model_info()`) and `data` (from
  `lavPredict_parallel()`). Pass them down instead of recomputing; `item_data()`
  computes them once and hands them on.
- **Routing by indicator type.** Wrappers read `info$ov_continuous` and
  `info$ov_ordinal`, call the continuous and/or ordinal branch, and merge the
  results. A change in one branch usually needs a matching change in the other.

## Exported functions

| Function | File | Internal helpers | Returns | Tests |
|---|---|---|---|---|
| `model_info()` | `model_info.R` | `.assert_lavaan_fit()` | named list | `test-model_fit.R` |
| `lavPredict_parallel()` | `lavPredict_parallel.R` | `lavPredict_helpers.R`, `.set_future_plan()`, `.cast_like()` | tibble; multi-group: list of tibbles (`return_type = "list"`) or one tibble with the group column (`"data"`) | `test-lavPredict_parallel.R` |
| `augment()` | `augment.R` | `.augment_continuous()`, `.augment_ordinal()` | tibble | `test-augment.R` |
| `prepare()` | `prepare.R` | `.prepare_continuous()`, `.prepare_ordinal()`, `.set_future_plan()` | tibble | `test-prepare.R` |
| `item_data()` | `item_data.R` | `item_data_helpers.R`, `.set_future_plan()` | list: `original_data`, `metrics`, `new_data`, `meta` | `test-item_data.R` |
| `item_plot()` | `item_plot.R` | | ggplot | none |
| `resid_cor()` | `resid_cor.R` | | tibble | `test-resid_cor.R` |
| `resid_corrplot()` | `resid_corrplot.R` | | invisible `NULL`, or `recordedplot`(s) with `record = TRUE` | `test-resid_corrplot.R` |
| `resid_qq()` | `resid_qq.R` | `resid_cor()`, `.is_single_group()` | ggplot | `test-resid_qq.R` |
| `hopper_plot()` | `hopper_plot.R` | `resid_cor()`, `.is_single_group()`, `.reorder_within()` | ggplot | none |
| `parameter_estimates()` | `parameter_estimates.R` | | data frame in the style of `lavaan::parameterEstimates()` | `test-parameter_estimates.R` |
| `plot_cfa()` | `plot_cfa.R` | `parameter_estimates()`, `.fnum()`, `.ci()`, `.rescale()`, `.compute_xy()`, `.generate_node_labels()`, `.vis_network()` | list of visNetwork widgets, one per group | none |

Shared internal helpers:

- `.assert_lavaan_fit()` (`assert_lavaan_fit.R`): class, convergence, mean
  structure, latent variables, measurement matrices; rejects multilevel models.
  Exported functions that take `fit` call it first, directly or through
  `model_info()`.
- `.set_future_plan()` (`set_future_plan.R`): sets a `future` plan and returns
  a function that restores the previous one; callers use `on.exit(reset())`.
  Same file: `.n_local_workers()` (number of local workers),
  `.is_sequential_plan()`, `.inner_plan()` (see Parallelism).
- `%||%` (`null_coalescing.R`), `.is_single_group()`, `.fnum()`, `.ci()`,
  `.rescale()`, `.reorder_within()`, `.cast_like()`.
- Test fixtures in `make_data.R`: `.make_data()` simulates two correlated
  factors with three ordinal (`o1`-`o3`) and three continuous (`c1`-`c3`)
  indicators; `.fit_cont()`, `.fit_ord()`, `.fit_mixed()`, `.fit_mixed_mg()`
  fit CFA models to it.
- Not called anywhere: `.resolve_vcov()` (`resolve_vcov.R`) and `.case_ids()`
  (`lavPredict_helpers.R`).

## Column naming conventions

Row-level outputs start with the anchor columns:

| Column | Meaning |
|---|---|
| `.rid` | row id: case index from `lavInspect(fit, "case.idx")`, or the grid row in `prepare()` |
| `.gid` | group number (1, 2, ...) in lavaan's group order |
| `.group` | group label (`NA` for single-group models) |
| `.latent_var` | `prepare()` only: the latent varied in this block of grid rows |

Then the observed indicators and the factor scores (named after the latent
variables), followed by generated columns. Default prefixes, all configurable
through `augment()` arguments:

| Prefix | Content | Produced by |
|---|---|---|
| `.se_<lv>` | factor-score SE (continuous-only models) | `lavPredict_parallel(se = TRUE)`, `augment()` |
| `.ystar_<item>` | latent response y* for ordinal items | `augment()` |
| `.yhat_<item>` | predicted value; for ordinal items the expected category score E[Y] | `augment()` |
| `.yhat_lwr_<item>`, `.yhat_upr_<item>` | delta-method CI of yhat | `augment()` |
| `.se_yhat_<item>` | delta-method SE of yhat | `augment()` |
| `.resid_<item>` | observed minus yhat | `augment()` |
| `.pr_<category>__<item>` | model probability of a category (`sep = "__"`) | `augment()` |
| `m_est_<item>_<lv>`, `m_lwr_...`, `m_upr_...` | model-implied curve on the grid and its CI | `prepare()` |
| `m_est_yhat_<item>`, `m_lwr_yhat_...`, `m_upr_yhat_...` | model prediction per case | `item_data()` (`augment()` with its own prefixes) |
| `e_est_yhat_<item>`, `e_lwr_yhat_...`, `e_upr_yhat_...` | empirical (GAM) prediction per case | `item_data()` |
| `e_est_<item>_<lv>`, `e_lwr_...`, `e_upr_...` | empirical curve on the grid | `item_data()` |
| `.fs_corrected`, `.fs_rule`, `.fs_metric` | extreme-score correction flags | `lavPredict_parallel(flag_column = , diagnostics = )` |

`augment()` orders columns with `col_layout = "by_type"` (all yhat, then all
CIs, ...) or `"by_item"` (each item's block together).

## Return structures and attributes

- `item_data()` returns `list(original_data, metrics, new_data, meta)`.
  `metrics` has one row per group and item with `r2`, `rmse`, `mae`, their
  penalized variants `*_pen`, and the complexity terms `c_m`, `c_e`, `k_eff`.
  `meta` (`.meta_version = 1`) records items, latents, loadings, value maps
  and the column prefixes; `item_plot()` reads prefixes from `meta` (falling
  back to the attribute `lavdiag_item_meta`) instead of guessing names.
  `new_data` is `NULL` when `store_fits = FALSE` or when `prepare()` fails.
- `lavPredict_parallel(diagnostics = TRUE)` sets the attribute
  `fs_n_corrected` (number of re-scored rows).

## Parallelism

| Where | Mechanism | Plan set by |
|---|---|---|
| `lavPredict_parallel()` | `furrr::future_map()` over row chunks (one per worker); only for models with ordinal items and more than one worker | `.set_future_plan(plan, workers)` |
| `.prepare_ordinal()` | `future.apply::future_lapply()` over (group x latent) tasks | `.set_future_plan(plan, workers, cluster)` in `prepare()` |
| `item_data()` | `furrr::future_map()` over (group x item) GAM fits | `.set_future_plan(plan, workers, cluster)` |

Rules, all implemented in `set_future_plan.R` (CRAN policy, issue #16):

- The number of local workers comes from `.n_local_workers()`: by default
  `parallelly::availableCores(omit = 1)`, which honours `mc.cores`/`MC_CORES`,
  `_R_CHECK_LIMIT_CORES_`, job schedulers and cgroups (1 on CRAN). An explicit
  `workers` above `parallelly::availableCores()` is capped with a warning.
  `parallel::detectCores()` is never used. One worker means a sequential plan.
- `plan = "auto"` (the default) keeps a parallel plan that the user set with
  `future::plan()` and starts no workers. Only when the current plan is
  sequential (the default, or an explicit `future::plan(sequential)`, which
  cannot be told apart) does it use `multisession` with `.n_local_workers()`
  workers. With an explicit `workers`, `"auto"` means `multisession` with that
  many workers. `plan = "none"` keeps the current plan.
- A function sets its plan once and passes `.inner_plan()` (`"auto"` if the
  current plan is parallel, `"sequential"` otherwise) to the lavDiag functions
  it calls, so they run under the same plan instead of starting their own
  workers. `item_data()` sets its plan, then computes the factor scores itself
  (`lavPredict_parallel()`, passed to `augment(data = )`), fits the GAMs and
  calls `prepare()`: one pool of workers per call. `prepare()` likewise sets
  its plan and computes the factor scores once for both branches.
- Tests simulate the CRAN machine (32 cores, `mc.cores = 2`) with
  `local_cran_cores()` in `tests/testthat/helper-cores.R`.

The worker functions of `item_data()` and `.prepare_ordinal()` call lavDiag's
internal helpers, so workers must load lavDiag itself: they get the installed
version, not code loaded with `devtools::load_all()` (see
`dev/development.md`). The chunks of `lavPredict_parallel()` need only lavaan.

## Known issues

Confirmed problems to fix in separate tasks. Remove an entry when it is fixed,
and keep the numbers of the others, because notes and pull requests refer to
them (1: CPU overuse, issue #16, and 2: `prepare()` hiding branch errors, are
fixed).

3. **Ordinal items under `parameterization = "delta"` use a residual SD of 1.**
   `.augment_ordinal()` and `.prepare_ordinal()` compute category probabilities
   as `pnorm(tau - y*)` and divide by `sqrt(theta_jj)` only under `"theta"`.
   Under `"delta"`, lavaan's `theta_jj = 1 - lambda^2 * psi`, so the conditional
   SD of y* given eta is below 1 and the probability curves come out too flat.
   Check (HolzingerSwineford1939, x1-x3 cut into three categories, WLSMV):
   integrating the model over eta reproduces the observed category proportions
   of x1 (.3488, .3555, .2957) with `sqrt(theta_jj)`, but gives .3679, .3115,
   .3205 with SD 1. This affects `.pr_*`, `.yhat_*` and `.resid_*` of ordinal items in
   `augment()`, the ordinal `m_*` curves of `prepare()`, and the model curves
   and metrics of `item_data()`.
4. **`augment()` does not pass `vcov_type` to `.augment_ordinal()`**, although
   the ordinal branch accepts it; ordinal SEs/CIs always use the default vcov.
5. **Documentation drift.** `man/` is out of date: `R CMD check` gives a
   codoc WARNING because `item_data.Rd` lacks `remove` and `max_cat` and
   `lavPredict_parallel.Rd` lacks `transform`. `item_data()` also has no
   roxygen text for `max_cat` (and an incomplete first `@param info`), its
   `@return` lists three elements instead of four, and its messages still say
   `item_fit_data()`. `.prepare_continuous()` documents
   `other_latents` default `"zero"` but the code defaults to `"mean"`.
   `NEWS.md` describes `hopper_plot()` as summarizing fit and modification
   indices across models; it plots the largest residual correlations of one
   model.
6. **`lavPredict_parallel()` suppresses all warnings** from
   `lavaan::lavPredict()` in the parallel path.
7. **Tests check structure, not values.** Most tests only assert column names
   and classes; none compares numbers with lavaan.
