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
+-- factor_scores(fit) ......................... factor scores + observed data ("data")
|     +-- .fs_lavaan_scores()    one lavaan::lavPredict() call via .fs_predict()
|         (no newdata); models with ordinal items in parallel through lavaan's own
|         `parallel`/`ncpus`/`cl` arguments, as decided by .fs_parallel()
|     +-- .fs_correct_extremes() models with ordinal items and method = "ml": rows with
|         extreme or non-finite scores (.fs_metric(), .fs_flag_extremes()) are scored
|         again with EBM, through newdata with dummy rows so that lavaan sees all
|         categories / non-zero variances; ordinal items go there as ordered factors
|         with the labels of the fitted data (.ordinal_codes_to_factors()), see
|         "Category values". Default rule "se" (.fs_metric_se()):
|         SE of the ML score / model-implied latent SD of the group (.fs_lv_sd())
|     +-- .fs_transform()        optional rescaling to the model-implied moments
|     +-- .fs_finalize()         ordinal items: lavaan's codes 1..K replaced by the
|         category values (info$ov_ordinal_scores); fixed column order and types,
|         class lavdiag_factor_scores, attribute lavdiag_fs_meta
|     (lavPredict_parallel() is a deprecated wrapper around factor_scores())
|
+-- plausible_values(fit) ...................... draws from p(eta | y), layout of factor_scores()
|     |                                          + column .draw, one block of rows per draw
|     +-- .pv_check_model()      rejects ov.x/conditional.x, `<~`, phantom latent variables
|     +-- .pv_group_params()     Lambda, nu, Theta, tau (by name from lavInspect(fit, "est")),
|         mean.lv, cov.lv per group; positive definiteness (.pv_check_pd())
|     +-- .pv_group_draws()      per group: .pv_exact() (continuous only) or .pv_gibbs()
|     +-- .pv_finalize()         class lavdiag_plausible_values, attribute lavdiag_pv_meta
|     (one draw can be passed as `data` to augment() and prepare())
|
+-- augment(fit, data, info) ................... one row per case
|     +-- .augment_continuous()  yhat = nu + Lambda * eta, residuals, delta-method SE/CI
|     +-- .augment_ordinal()     y*, category probabilities, E[Y], residuals, SE/CI
|     (mixed models: both branches, then merged on .rid/.gid)
|
+-- prepare(fit, data, info) ................... synthetic latent grid, one latent varied at a time
|     +-- factor_scores() once, before the plan is set, if data is NULL and the
|         model has ordinal items
|     +-- .prepare_continuous()  m_est/m_lwr/m_upr per item x latent
|     +-- .prepare_ordinal()     same for ordinal items; parallel over (group x latent) via future.apply
|     (each branch runs only if the model has that indicator type; an error in a
|      branch stops prepare() with the original error as parent; mixed models:
|      full join of both branches on .rid/.gid/.group/.latent_var; the optional
|      `grid_range`, passed through `...`, fixes the range of some (group x latent)
|      blocks, checked by .check_grid_range() in prepare_helpers.R)
|
+-- item_data(fit) ............................. augment() + prepare() grid, then one GAM per
|     |                                          (draw x) item and group (furrr) that predicts the cases
|     |                                          and the grid (.item_data_fit()); draws pooled
|     |                                          by Rubin's rules (.item_data_pool())
|     +-- item_plot(x, latent) ................ ggplot of model vs empirical curves
|
+-- item_fit(fit) .............................. test and RMSD per item and group; one row each
|     |                                          (see "Fit of single items")
|     +-- .item_fit_check_model()  .pv_check_model(), post.check; no weights, cluster, sam(), blavaan
|     +-- .item_fit_data(), .item_fit_params()   data and .pv_group_params() of every group
|     +-- .item_fit_q1_reasons()   why a model cannot get the tests "sum" and "max"; if empty:
|     +-- .item_fit_projection()   tests "sum" and "max" (item_fit_projection.R)
|     |     +-- .item_fit_group()          per group: .item_fit_simulate(), then per latent variable
|     |     |     +-- .item_fit_one_factor()     one-factor model at the nodes (.ordinal_predict())
|     |     |     +-- .item_fit_factor_tests()   .item_fit_posterior(), .item_fit_contributions()
|     |     |                                    (.item_fit_scores()), .item_fit_inverse(),
|     |     |                                    .item_fit_residuals() (.item_fit_join()),
|     |     |                                    .item_fit_reference_drawn() or _normal(), .item_fit_result()
|     |     +-- .item_fit_table()          .p_adjust_by_group()
|     |     +-- .item_fit_warn_no_variance(), .item_fit_warn_few_bins(), .item_fit_warn_skewed()
|     +-- .item_fit_q1()           otherwise: Q1, temporary (item_fit_q1.R)
|     |     +-- .item_fit_refit_spec()     parameter table and options for lavaan::lavaan()
|     |     +-- .item_fit_check_refit()    the observed data fitted again must give the same model
|     |     +-- .item_fit_statistics()     .pv_group_draws(), .item_fit_moments() (.ordinal_predict()),
|     |     |                              .item_fit_bins(), .item_fit_summary(), pooled over the draws;
|     |     |                              observed data
|     |     +-- .item_fit_replicate()      per simulated dataset (furrr): .item_fit_simulate(),
|     |     |                              .item_fit_try() (.item_fit_refit()), .item_fit_statistics(),
|     |     |                              .item_fit_curve()
|     |     +-- .item_fit_p_values(), .item_fit_table(), .item_fit_bin_data()
|     +-- item_fit_plot(x) ..................... mean residuals per bin with a band; reads the
|           |                                    attributes only (item_fit_plot_helpers.R)
|           +-- .item_fit_plot_rows()     checks; rows of x in the order of the panels
|           +-- .item_fit_plot_panel()    points and band of one panel; for Q1 .item_fit_plot_panel_q1()
|           |                               (.global_envelope() or quantiles)
|           +-- .item_fit_plot_strip(), .item_fit_plot_band(), .item_fit_plot_caption()
|
+-- person_fit(fit) ............................ distance and p-value per person; one row each
|     |                                          (person_fit_distance.R, person_fit_helpers.R; see
|     |                                          "Fit of single persons")
|     +-- .item_fit_check_model(), .item_fit_data(), .item_fit_params() (in .person_fit_params())
|     +-- .person_fit_check_values() continuous indicators with few values: warning
|     +-- .person_fit_test()         all persons with given estimates
|     |     +-- .item_fit_simulate()       simulated persons, with the missing answers of observed ones
|     |     +-- .person_fit_distance()     observed and simulated persons in one matrix; chunks (furrr):
|     |     |                              .person_fit_chunk(), .person_fit_mode()
|     |     +-- .person_fit_standardize()  "conditional" only: two mgcv models of the scores
|     |     +-- .person_fit_p()
|     |     +-- .person_fit_extreme(), .person_fit_extreme_p()  how extreme the factor scores are
|     |                                    (person_fit_extreme.R)
|     +-- .person_fit_repeat()       refit = TRUE: .item_fit_try() without the flagged persons, test again
|     +-- .person_fit_workers()      plan = "auto"; .p_adjust_by_group()
|     +-- person_fit_plot(x) ................... answers of single persons next to those that the model
|           |                                    expects; reads the attributes only (person_fit_plot_helpers.R)
|           +-- .person_fit_plot_rows()     checks; persons in the order of the panels or rows
|           +-- .person_fit_plot_cells()    one row per person and item: answer, expected answer, SD, range
|           |     +-- .person_fit_expected()  p(y_j | y_-j) (person_fit_expected.R)
|           +-- .person_fit_plot_detail(), .person_fit_plot_overview(), .person_fit_plot_caption()
|           +-- .person_fit_plot_scatter()  type = "scatter": all tested persons as points, without
|           |                               .person_fit_plot_cells() (person_fit_plot_scatter.R)
|           +-- plot_interactive.R          interactive = TRUE: tooltips, .person_fit_hover(), widget
|
+-- score_precision(fit) ....................... precision of factor and sum scores over each factor
|     |                                          (score_precision_helpers.R; see "Precision of scores")
|     +-- .item_fit_check_model(), .item_fit_data(), .person_fit_params()
|     +-- .score_precision_items(), .score_precision_factors()  items of each factor; factors that can be used
|     +-- .score_precision_one()     parameters of one factor in one group
|     |     +-- .score_precision_rows()     rows of the table: .score_precision_at() on the grid
|     |     +-- .score_precision_total()    precision of the scores as a whole
|     +-- .score_precision_add_all_items()  column r2_all_items: scores from all items of the model
|     |                                          (score_precision_all_items_helpers.R)
|     +-- score_precision_plot(x) ............. standard errors over the factor; reads the attributes, too
|                                              (score_precision_plot_helpers.R)
|
+-- resid_cor(fit) ............................. lavaan::lavResiduals() as a tidy table
|     |                                          (.resid_cor_table()), without its summary;
|     |                                          `type` checked by .resid_type(), also in
|     |                                          resid_corrplot()
|     +-- resid_qq(fit) ....................... Q-Q plot of residual z-statistics
|     |     +-- .resid_qq_reference()   reference = "robust" or "normal" (resid_qq_helpers.R);
|     |     |   |                           also resid_reference(plot = "qq")
|     |     |   +-- .resid_qq_prepare()     points, factor B, divisors; .resid_ref_observed(),
|     |     |   |                           the first half of .hopper_reference() below
|     |     |   +-- .resid_qq_envelope()    draws, centring, tails, two-sided .global_envelope()
|     |     +-- .resid_qq_plot_band(), .resid_qq_caption()
|     |     +-- plot_interactive.R    points; interactive = TRUE: tooltips and widget
|     +-- hopper_plot(fit) .................... largest absolute residual correlations
|     |     +-- .hopper_plot_data()   rows and order from resid_cor() or .hopper_reference();
|     |     |                         p-values from resid_cor() in both cases
|     |     +-- .hopper_plot_band()   reference = "robust" or "normal": band and median
|     |     +-- .hopper_plot_caption()
|     |     +-- .plot_ranked() and the other helpers in plot_helpers.R
|     |     +-- plot_interactive.R    points; interactive = TRUE: tooltips and widget
|     +-- resid_reference(fit) ................ the numbers of either band as a table
|           +-- .resid_qq_reference() plot = "qq": see resid_qq() above
|           +-- .hopper_reference()   plot = "hopper", the default; shared with hopper_plot()
|               |                     (resid_reference_helpers.R)
|               +-- .resid_reference_supported()  list of supported models, error otherwise
|               +-- .resid_cor_acov()             covariance matrix V = B B' of the residuals
|               +-- .resid_acov_check()           structure of V; .resid_acov_check_se():
|               |                                 standard errors against lavResiduals()
|               +-- .resid_ref_warn_mcar()        warning: expected information, missing values
|               +-- .resid_ref_unavailable()      only after an error of the above: which other
|               |                                 reference works? (also in .resid_qq_reference())
|               +-- .resid_reference_curves()     ordered |B z|, z standard normal
|               +-- .global_envelope()            simultaneous limit, `p_value`, `p_largest`
+-- constraint_tests(fit) ...................... lavaan::lavTestScore() for each set of equal
|     |                                          parameters: x2, p-values, expected values
|     +-- .ct_constraints(), .ct_sets()   constraints of lavaan, joined to sets
|     +-- .ct_check_free(), .ct_releases()  `free`: releases of the user over one or several sets
|     +-- .ct_scores()                    test of each set; .ct_released(): rank, identification
|                                         and an own computation of the statistic as a check
|     +-- .ct_refits()                    refit = TRUE: .ct_refit() for each row, difference test
|     |                                   with .cf_lrt() of compare_fit()
|     +-- constraint_plot(fit) .............. test statistics, or expected values minus the
|           |                             common estimate (constraint_plot_helpers.R)
|           +-- .ct_tests()               the table and what the plot needs besides; also the
|           |                             body of constraint_tests()
|           +-- .ct_plot_test()           statistic, conversion to 1 df, critical value, order
|           +-- .ct_plot_x2(), .ct_draw_x2()    y = "x2", with .plot_ranked()
|           +-- .ct_plot_epv(), .ct_draw_epv()  y = "epv"
|           +-- .ct_plot_caption()
|           +-- plot_interactive.R        .ct_tooltip(); points and widget
+-- modification_indices(fit) .................. lavaan::modindices() as a tidy table with
|                                                p-values, power and a decision
|     +-- modification_plot(fit) .............. largest indices or standardized changes
|           +-- .mi_plot_data()       rows, order and heights; interval on the scale of the plot
|           +-- .mi_plot_draw(), .mi_plot_caption()
|           +-- .plot_ranked() and the other helpers in plot_helpers.R
|           +-- plot_interactive.R    points; interactive = TRUE: tooltips and widget
|     +-- plot_cfa_mi(fit) .................... path diagram with the indices as further lines
|           +-- .mi_constraints()     .ct_tests() for the view of the equality constraints
|           +-- .mi_layer()           lines, widths and values of both statistics, caption
|           +-- .plot_cfa(mi = )      the diagram of plot_cfa(), see below
|
+-- resid_corrplot(fit) ........................ corrplot of residual matrices (base graphics);
|                                                lavResiduals() without standard errors
|
+-- parameter_estimates(fit) ................... lavaan::parameterEstimates()/standardizedSolution()
|     +-- plot_cfa(fit) ....................... visNetwork path diagram per group
|           +-- .plot_cfa()           nodes, edges, layout and widgets, also for plot_cfa_mi()
|
+-- compare_fit(fit1, fit2, ...) ............... one row per model (compare_fit_helpers.R)
      +-- .cf_check_models(), .cf_check_comparable()   errors for models that are not comparable
      +-- .cf_global()              lavaan::fitMeasures(), one variant of the indices for all models
      +-- .cf_local()               resid_cor() of each model
      +-- .cf_tests()               lavaan::lavTestNET() and lavTestLRT() with the reference model
```

Two patterns recur everywhere:

- **Reuse of expensive inputs.** `augment()`, `prepare()` and the internal
  branches accept `info` (from `model_info()`) and `data` (from
  `factor_scores()`). Pass them down instead of recomputing; `item_data()`
  computes them once and hands them on. The branches read `data` through
  `.fs_group_list()`, which returns one table per group without the anchor
  columns (and the `.rid` of each group). It accepts the tibble of
  `factor_scores()` and the two shapes `lavPredict_parallel()` returned in
  lavDiag 0.1.0: a list of tables named by group, and one table with the
  group variable of the model. It also accepts one draw of
  `plausible_values()`: `.draw` is an anchor column and is dropped, and a
  table (or a table in a list) with more than one distinct `.draw` value is
  refused with an error that tells how to filter one draw. The check uses the
  column, not the class (`.fs_check_one_draw()`). The `prepare()` branches do
  not use `.fs_group_list()`; they take the latent columns of `data` for
  ranges and means only, so one draw works there too (`.draw` is ignored).
- **Routing by indicator type.** Wrappers read `info$ov_continuous` and
  `info$ov_ordinal`, call the continuous and/or ordinal branch, and merge the
  results. A change in one branch usually needs a matching change in the other.

## Exported functions

| Function | File | Internal helpers | Returns | Tests |
|---|---|---|---|---|
| `model_info()` | `model_info.R` | `.assert_lavaan_fit()` | named list | `test-model_fit.R`, `test-ordinal_codes.R` |
| `factor_scores()` | `factor_scores.R` | `factor_scores_helpers.R`, `.n_local_workers()` | tibble of class `lavdiag_factor_scores`; attribute `lavdiag_fs_meta` | `test-factor_scores.R`, `test-ordinal_codes.R`, `test-tidyselect.R` |
| `lavPredict_parallel()` (deprecated) | `lavPredict_parallel.R` | `factor_scores()` | as `factor_scores()`; multi-group with `return_type = "list"` (default): list of plain tibbles per group | `test-lavPredict_parallel.R` |
| `plausible_values()` | `plausible_values.R` | `plausible_values_helpers.R`, `.fs_as_list()`, `.fs_plain_matrix()`, `.ordinal_scores()`, `.ordinal_codes_to_scores()` | tibble of class `lavdiag_plausible_values`; attribute `lavdiag_pv_meta` | `test-plausible_values.R` |
| `augment()` | `augment.R` | `.augment_continuous()`, `.augment_ordinal()`, `ordinal_helpers.R` | tibble | `test-augment.R`, `test-ordinal.R`, `test-ordinal_codes.R` |
| `prepare()` | `prepare.R` | `.prepare_continuous()`, `.prepare_ordinal()`, `prepare_helpers.R`, `ordinal_helpers.R`, `.set_future_plan()` | tibble | `test-prepare.R`, `test-ordinal.R`, `test-ordinal_codes.R` |
| `item_data()` | `item_data.R` | `item_data_fit.R`, `item_data_helpers.R`, `.set_future_plan()` | list of class `lavdiag_item_data`: `original_data`, `metrics`, `new_data`; attribute `lavdiag_item_meta` | `test-item_data.R`, `test-ordinal_codes.R` |
| `item_plot()` | `item_plot.R` | | ggplot | `test-item_plot.R` |
| `item_fit()` | `item_fit.R` | `item_fit_projection.R` (tests `"sum"` and `"max"`), `item_fit_q1.R` (Q1), `item_fit_helpers.R`, `plausible_values_helpers.R`, `.ordinal_predict()`, `.p_adjust_by_group()`; for Q1 `.set_future_plan()` | tibble; attributes `lavdiag_item_fit_meta`, `lavdiag_item_fit_bins`, `lavdiag_item_fit_skewness` | `test-item_fit.R`, `test-item_fit_q1.R` |
| `person_fit()` | `person_fit.R` | `person_fit_distance.R`, `person_fit_extreme.R`, `person_fit_helpers.R`, `item_fit_helpers.R` (checks, data, parameters, simulation, refit), `.set_future_plan()`, `.p_adjust_by_group()` | tibble; attributes `lavdiag_person_fit_meta`, `lavdiag_person_fit_model` | `test-person_fit.R` |
| `person_fit_plot()` | `person_fit_plot.R` | `person_fit_plot_helpers.R`, `person_fit_plot_scatter.R`, `person_fit_expected.R`, `person_fit_distance.R` (model, nodes, mode), `plot_interactive.R`, `plot_caption.R`, `.fnum()`, `.p_adjust_name()`, `.mi_check_share()`, `.check_flag()` | ggplot, or `girafe` widget with `interactive = TRUE` | `test-person_fit_plot.R`, `test-person_fit_plot_scatter.R` |
| `item_fit_plot()` | `item_fit_plot.R` | `item_fit_plot_helpers.R`, `.item_fit_unit()`; for Q1 `item_fit_q1.R` (`.item_fit_plot_panel_q1()`) and `.global_envelope()`; `plot_caption.R`, `.fnum()`, `.tooltip_p()`, `.p_adjust_name()`, `.mi_check_share()` | ggplot | `test-item_fit_plot.R` |
| `score_precision()` | `score_precision.R` | `score_precision_helpers.R`, `score_precision_all_items_helpers.R`, `item_fit_helpers.R` (checks, data), `.person_fit_params()`, `.ordinal_predict()`, `.ordinal_scores()` | tibble of class `lavdiag_score_precision`; attributes `lavdiag_score_precision_total`, `lavdiag_score_precision_meta` | `test-score_precision.R` |
| `score_precision_plot()` | `score_precision_plot.R` | `score_precision_plot_helpers.R`, `plot_caption.R`, `.fnum()` | ggplot | `test-score_precision_plot.R` |
| `resid_cor()` | `resid_cor.R` | `.resid_type()`, `.resid_cor_table()`, `.resid_cor_p_values()` | tibble | `test-resid_cor.R` |
| `modification_indices()` | `modification_indices.R` | `.mi_epc_se()`, `.mi_power()`, `.mi_decision()`, `.score_not_chisq()`, `.warn_score_not_chisq()`, `.p_adjust_by_group()`, `.mi_check_*()` | tibble | `test-modification_indices.R` |
| `constraint_tests()` | `constraint_tests.R` | `constraint_tests_helpers.R`, `.mi_check_op()`, `.score_not_chisq()`, `.warn_score_not_chisq()`; with `refit = TRUE` `.cf_try()`, `.cf_lrt()`, `.cf_test_name()` | tibble | `test-constraint_tests.R` |
| `constraint_plot()` | `constraint_plot.R` | `constraint_plot_helpers.R`, `.ct_tests()`, `plot_helpers.R`, `plot_interactive.R`, `plot_caption.R`, `.mi_check_share()`, `.resid_ref_is_whole()` | ggplot, or `girafe` widget with `interactive = TRUE` | `test-constraint_plot.R`, `test-plot_interactive.R` |
| `modification_plot()` | `modification_plot.R` | `modification_indices()`, `.mi_plot_data()`, `.mi_plot_draw()`, `.mi_plot_caption()`, `plot_helpers.R`, `plot_interactive.R`, `plot_caption.R`, `.reorder_within()`, `.resid_ref_is_whole()` | ggplot, or `girafe` widget with `interactive = TRUE` | `test-modification_plot.R`, `test-plot_interactive.R` |
| `resid_corrplot()` | `resid_corrplot.R` | `.resid_type()` | invisible `NULL`, or `recordedplot`(s) with `record = TRUE` | `test-resid_corrplot.R` |
| `resid_qq()` | `resid_qq.R` | `resid_cor()`, `.is_single_group()`; `plot_interactive.R`, `plot_caption.R`; with a reference `resid_qq_helpers.R` and the parts of `resid_reference_helpers.R` | ggplot, or `girafe` widget with `interactive = TRUE` | `test-resid_qq.R`, `test-resid_qq_helpers.R`, `test-plot_interactive.R` |
| `hopper_plot()` | `hopper_plot.R` | `.resid_ref_table()` (`resid_cor()`), `.hopper_plot_data()`, `plot_helpers.R`, `plot_interactive.R`, `plot_caption.R`, `.is_single_group()`, `.reorder_within()`; with a reference `hopper_plot_band.R`, `.hopper_reference()` | ggplot, or `girafe` widget with `interactive = TRUE` | `test-hopper_plot.R`, `test-plot_interactive.R` |
| `resid_reference()` | `resid_reference.R` | `resid_reference_helpers.R` (`.hopper_reference()`), `.is_single_group()` | tibble | `test-resid_reference.R`, `test-resid_reference_helpers.R` |
| `parameter_estimates()` | `parameter_estimates.R` | | data frame in the style of `lavaan::parameterEstimates()` | `test-parameter_estimates.R` |
| `compare_fit()` | `compare_fit.R` | `compare_fit_helpers.R`, `.assert_lavaan_fit()`, `resid_cor()`, `.resid_cor_table()` | tibble | `test-compare_fit.R` |
| `plot_cfa()` | `plot_cfa.R` | `parameter_estimates()`, `.fnum()`, `.ci()`, `.rescale()`, `compute_xy.R`, `plot_cfa_helpers.R`, `plot_cfa_attached.R`, `plot_cfa_edit.R`, `plot_cfa_edited_values.R`, `plot_cfa_ends.R`, `plot_cfa_nodes.R`, `plot_cfa_override.R`, `plot_cfa_style.R`, `plot_cfa_text.R`, `plot_cfa_annotations.R`, `plot_cfa_text_boxes.R`, `plot_cfa_arrows.R`, `plot_cfa_places.R`, `plot_cfa_values.R`, `plot_cfa_export.R`, `plot_cfa_svg.R`, `plot_cfa_tabs.R`, `.generate_node_labels()`, `.vis_network()` | list of visNetwork widgets, one per group, or one for all groups (`groups = "tabs"`) | `test-plot_cfa.R` |
| `plot_cfa_mi()` | `plot_cfa_mi.R` | `modification_indices()`, `.mi_check_rows()`, `.plot_cfa()`, `plot_cfa_mi_helpers.R`, `plot_cfa_mi_constraints.R`, `.ct_tests()`, `.ct_plot_test()`, `.ct_plot_epv()`, `.mi_tooltip()`, `.ct_tooltip()`, `.tooltip_glossary()`, `.plot_significant()`, `.plot_points_caption()` | as `plot_cfa()` | `test-plot_cfa_mi.R` |

Shared internal helpers:

- `.assert_lavaan_fit()` (`assert_lavaan_fit.R`): class, convergence, mean
  structure, latent variables, measurement matrices; rejects multilevel models.
  Exported functions that take `fit` call it first, directly or through
  `model_info()`.
- `.set_future_plan()` (`set_future_plan.R`): sets a `future` plan and returns
  a function that restores the previous one; callers use `on.exit(reset())`.
  Same file: `.validate_cluster()` (existing cluster for the cluster plan),
  `.n_local_workers()` (number of local workers),
  `.is_sequential_plan()`, `.inner_plan()` (see Parallelism).
- `.p_adjust_by_group()` (`p_adjust_by_group.R`): `stats::p.adjust()` within each group,
  for `resid_cor()`, `modification_indices()`, `item_fit()` and `person_fit()`.
- `.pv_check_model()`, `.pv_group_params()` and `.pv_group_draws()`
  (`plausible_values_helpers.R`): checks, parameters and sampler of `plausible_values()`, also
  used by `item_fit()`; `person_fit()` uses the first two.
- `.item_fit_table()`, `.item_fit_unit()`, `.item_fit_group_label()` and `.item_fit_name_in_group()` (`item_fit_helpers.R`): table and
  names that the tests of `item_fit()` share.
- `.item_fit_check_model()`, `.item_fit_data()`, `.item_fit_params()`, `.item_fit_simulate()`,
  `.item_fit_refit_spec()`, `.item_fit_check_refit()` and `.item_fit_try()` (`item_fit_helpers.R`) serve
  `item_fit()` and `person_fit()`, the first three also `score_precision()`. The argument `fun` names the function in the
  messages.
- `plot_helpers.R`, for `hopper_plot()`, `modification_plot()` and `constraint_plot()`, in part also for
  `plot_cfa_mi()` (`.sign_colours`, `.plot_significant()`, `.plot_points_caption()`): `.plot_ranked()`
  (points ordered by size, with scales, legends, zero on the y axis and panels), `.plot_ranked_line()`,
  `.plot_shape_scale()` and `.plot_position_axis()` (parts of it that `constraint_plot(y = "epv")` also uses),
  `.plot_significant()` (which points are filled), `.plot_points_caption()`, and
  `.plot_short_names()` with `.short_names()` and `.use_short_names()` (`abbreviate`). See "Plots of
  ordered points" below. `.p_adjust_name()` (name of a correction) also serves the tooltips.
- `plot_interactive.R`, for `hopper_plot()`, `modification_plot()`, `constraint_plot()`, `resid_qq()` and
  `person_fit_plot()`: arguments `interactive` and `labels`, text of the tooltips, layer of the points or areas that
  have them, widget. The only code that calls ggiraph, which is in Suggests. See "Interactive plots" below.
- `plot_caption.R`, for the same five functions and `item_fit_plot()`: `.plot_add_caption()` and the
  theme element that draws italics and, in the interactive version, the explanation of the
  abbreviations. See "Text below the plots" below.
- `%||%` (`null_coalescing.R`), `.is_single_group()`, `.fnum()`, `.ci()`,
  `.rescale()`, `.reorder_within()`, `.cast_like()`.
- `.ordinal_params()` and `.ordinal_predict()` (`ordinal_helpers.R`): the
  measurement model of ordinal indicators, shared by `.augment_ordinal()` and
  `.prepare_ordinal()` (see "Ordinal indicators" below). Same file:
  `.ordinal_categories()` and `.ordinal_scores()`, the category labels and
  values of ordinal items (see "Category values" below).
- `.ordinal_codes_to_scores()` (`factor_scores_helpers.R`): replaces lavaan's
  codes 1..K of ordinal items by their category values.
- `.fs_plain()` (`factor_scores_helpers.R`): drops the class and the metadata
  of a `factor_scores()` or `plausible_values()` table (`lavdiag_fs_meta`,
  `lavdiag_pv_meta`). `augment()` and `prepare()` return plain tibbles, so
  every function that builds its result from such a table must call it (or
  `.fs_group_list()`, which does).
- Test fixtures in `make_data.R`: `.make_data()` simulates two correlated
  factors with three ordinal (`o1`-`o3`) and three continuous (`c1`-`c3`)
  indicators; `.fit_cont()`, `.fit_ord()`, `.fit_mixed()`, `.fit_mixed_mg()`
  fit CFA models to it. The models list the items from the strongest to the
  weakest loading (`o3 + o2 + o1`, `c3 + c2 + c1`), so outputs show them in
  that order: with the weakest item as the marker, lavaan 0.7.4 warned in
  the small samples of the tests that the marker is a poor item. `.hs_ord()` cuts x1-x9 of lavaan's
  `HolzingerSwineford1939` into three ordered categories and `.fit_hs_ord()`
  fits WLSMV models to it (real data for the value tests in `test-ordinal.R`).
  Their argument `first = 0L` codes the categories 0, 1, 2 instead of 1, 2, 3,
  and `ordinal` selects the items that are cut (the others stay continuous);
  `test-ordinal_codes.R` compares fits with `first = 0L` and `1L`.
  `.hs_cont()` returns the same data with x1-x9 as they are, optionally with
  values missing completely at random (`n_miss` per item), and
  `.fit_hs_cont()` fits the three-factor model to them (24 degrees of freedom,
  poor fit; estimator, groups and `missing` can be chosen). `.fit_cont()` is
  saturated and has no residuals to test.
  `.make_bin_data()` simulates one factor with six binary items (`b1`-`b6`,
  optionally two groups) and `.fit_bin()` fits them as ordinal or continuous
  (tests of binary items in `item_data()`). The binary items of `.make_data()`
  (three per factor, the default `n_cat = 2`) give at most 8 distinct factor
  scores in `.fit_ord()`, which exercises the reduced GAM basis of
  `item_data()`. In `.fit_binary_mixed()`, three continuous indicators and
  three binary indicators measure a single factor. This supplies a range of
  scores within each binary response pattern for the logistic GAM tests.
  `.make_rescov_data()` simulates one factor with four three-category items
  (`r1`-`r4`) whose residuals of `r1` and `r2` correlate (`rho = 0.5`), and
  `.fit_rescov()` fits it with `r1 ~~ r2` (tests of the non-diagonal Theta
  in `plausible_values()`). `.make_mixed_rescov_data()` simulates one factor
  with an ordinal item `y1` (three categories), a binary item `y2` and
  continuous items `y3`-`y5` (non-zero intercepts, different scales); the
  residuals of `y1*` and `y3` correlate (`rho = 0.5`) and every item has 60
  missing values of 600. `.fit_mixed_rescov()` fits it with `y1 ~~ y3`,
  WLSMV and `missing = "pairwise"` (item-by-item sampler across item types
  with missing values, against an exact grid posterior).
- Not called anywhere: `.resolve_vcov()` (`resolve_vcov.R`).

## Column naming conventions

Row-level outputs start with the anchor columns:

| Column | Meaning |
|---|---|
| `.rid` | row id: case index from `lavInspect(fit, "case.idx")`, or the grid row in `prepare()` |
| `.gid` | group number (1, 2, ...) in lavaan's group order |
| `.group` | group label (`NA` for single-group models) |
| `.draw` | `plausible_values()` and `item_data(scores = "pv")$original_data`: number of the draw (1, 2, ...), integer, after `.group`; dropped by `.fs_group_list()` |
| `.latent_var` | `prepare()` only: the latent varied in this block of grid rows |

Then the factor scores (named after the latent variables), their standard
errors if requested, and the observed variables: this is the fixed layout of
`factor_scores()`, the same for every model. `augment()` puts the observed
indicators before the factor scores. Generated columns follow. Default
prefixes, all configurable through `augment()` arguments:

| Prefix | Content | Produced by |
|---|---|---|
| `.se_<lv>` | factor-score SE, from the same `lavPredict()` call and method as the scores | `factor_scores(se = TRUE)` (all models), `augment()` (continuous-only models) |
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
| `.fs_corrected`, `.fs_metric` | re-scored case (logical) and its extreme-score metric | `factor_scores(flag_column = , diagnostics = )` |

`augment()` orders columns with `col_layout = "by_type"` (all yhat, then all
CIs, ...) or `"by_item"` (each item's block together).

The columns of `resid_cor()`, `resid_reference()`, `modification_indices()` and `constraint_tests()`
are in snake_case without dots. `item_fit()` has the anchor columns `.gid` and `.group`, then `item`, `n`, `n_bins`,
`rmsd`, `test`, `statistic`, `p_value` and `p_adjusted`. `person_fit()` has `.rid`, `.gid` and `.group`, then `n_items`, `d2`, `df`,
`p_value`, `p_adjusted` and, with `refit = TRUE`, `removed`. `score_precision()` has `.gid` and `.group`, then `factor`,
`score`, `eta`, `expected`, `sem`, `information`, `se`, `reliability` and `efficiency`. `parameter_estimates()` keeps names in the style of lavaan (`ci.lower`, `ci.upper`,
`pvalue`).

## Return structures and attributes

- `item_data()` returns `list(original_data, metrics, new_data)` with class
  `c("lavdiag_item_data", "list")` and the attribute `lavdiag_item_meta`.
  `metrics` has one row per group and item with `r2`, `rmse`, `mae`, their
  penalized variants `*_pen`, and the complexity terms `c_m`, `c_e`, `k_eff`.
  The metadata (`.meta_version = 1`) record items, latents, loadings, value
  maps and the column prefixes. They are an attribute, not an element, so that
  `print.lavdiag_item_data()` (`print_lavdiag_item_data.R`) can print the three
  elements without them; `print.default()` would print any attribute of a
  plain list. `item_plot()` reads prefixes from the attribute (falling back to
  the element `meta` of results from lavDiag <= 0.1.0) instead of guessing
  names.
  `item_plot()` sets the panel order through factor levels: `item` in the order
  of `items` (or of `sort`), `.group` in the order of `.gid`. Every layer
  (curves, points, metric labels) must carry both as factors with the same
  levels, because ggplot2 combines the facet variables of all layers and a
  character column in one layer makes the panels alphabetical.
  `new_data` is `NULL` when `store_fits = FALSE` or when `prepare()` fails.
- `factor_scores()` returns a tibble of class
  `c("lavdiag_factor_scores", "tbl_df", "tbl", "data.frame")` with the columns
  `.rid`, `.gid`, `.group`, the factor scores, `.se_<lv>` (`se = TRUE`), the
  observed variables, `.fs_corrected` (`flag_column = TRUE`) and `.fs_metric`
  (`diagnostics = TRUE`), in this order. The columns depend on the arguments
  only, never on the model; all are plain vectors (integer anchors, character
  `.group`, logical `.fs_corrected`, double otherwise). Only what differs
  between rows is a column. What holds for the whole table is in the
  attribute `lavdiag_fs_meta`: `method`, `fallback_method`, `rule`, `by`, `k`,
  `n_rows`, `n_corrected`, `transform` (`rule`, `by`, `k` and
  `fallback_method` are `NA` when no correction applies to the model; `by`
  is also `NA` for the rule `"se"`, which needs no grouping of the cases;
  `rule` is the rule actually used, `"mad"` when `"se"` fell back).
  `print.lavdiag_factor_scores()` (`print_lavdiag_factor_scores.R`) writes one
  line above the tibble when `n_corrected > 0`, and a second one, pointing
  to plausible values, when more than `.fs_extreme_share` (0.05) of the rows
  were re-scored; nothing is signalled when the scores are computed.
  `.fs_note()` builds the lines. `item_data(scores = "ml")` reads
  the same attribute and warns above the same share (see "Re-scored cases
  and item curves" below).

  Why the default rule is `"se"`: a pattern with every ordinal indicator of
  a factor in an extreme category has a monotone likelihood and no ML
  estimate. lavaan's SE for it is 10-316 latent SDs in the fixtures, for all
  other patterns at most 2.2, so `extreme_k = 4` sits in a wide gap. The rule
  re-scores exactly the all-extreme patterns in `.fit_hs_ord()`,
  `.fit_ord()`, `.fit_mixed()` and their multi-group versions. `"mad"`
  (robust z of the scores) flags none of the other patterns either, but
  misses all-extreme patterns whose optimizer stopped at a moderate value
  (110 of 170 found in `.fit_hs_ord()`).
  Row subsetting keeps the class and the attribute, so `n_rows` and
  `n_corrected` describe the computed table, not a subset of it.
- `plausible_values()` returns a tibble of class
  `c("lavdiag_plausible_values", "tbl_df", "tbl", "data.frame")` with the
  columns `.rid`, `.gid`, `.group`, `.draw` (integer), the latent variables
  and the observed variables (ordinal items on their category values, as in
  `factor_scores()`), all plain vectors. Rows: all cases of draw 1, in the
  row order of `factor_scores()`, then draw 2, and so on. The attribute
  `lavdiag_pv_meta` holds `n_draws`, `burnin`, `thin` (`NA` for
  continuous-only models, which need no chain), `seed` (the argument,
  possibly `NULL`) and `n_rows` (the number of cases).
  `print.lavdiag_plausible_values()` (`print_lavdiag_plausible_values.R`)
  writes one line above the tibble (`.pv_note()`); it counts the draws and
  cases in the table, so that a filtered table is described correctly, and
  takes the sampler settings from the attribute.

- `item_fit()` returns a plain tibble with two or three attributes. Selecting rows with `[` or `dplyr::filter()` keeps
  them unchanged, so readers must match by `.gid` and `item`, never by position. A unit is a row of the full table, named
  by `.item_fit_unit()`, e.g. `"1:x4"`.
  - `lavdiag_item_fit_meta`: a list with `test` (`"sum"`, `"max"` or `"q1"`), `p_adjust`, `seed`, `n_cases` (simulated cases) and
    `n_ref` (values of the reference), both with one number per group.
  - `lavdiag_item_fit_bins`: a list with `observed` (tibble: `.gid`, `item`, `bin`, `from`, `to`, `n`, `expected`, `resid`, `se`; one
    row per unit and bin of `"max"` after joining, none for a unit without a test) and `largest` (matrix values x units: largest standardized residual under the
    model; `NA` for a unit without a test).
  - `lavdiag_item_fit_skewness`: tibble `.gid`, `.group`, `lv`, `skewness`, `chisq`, `p_value`, `p_adjusted`, one row per group and latent
    variable with items.
  - With Q1 there is no `lavdiag_item_fit_skewness`. `lavdiag_item_fit_meta` has `test`, `n_sim`, `n_draws`, `n_bins`, `p_adjust`, `seed`,
    `redrawn` (named counts of the simulated datasets that were drawn again, names in `.item_fit_reasons`) and `n_nonfinite` (values of Q1
    of the replicates that are not finite). In `lavdiag_item_fit_bins`, `observed` has the additional column `.draw` and one row per bin with
    cases, sorted by unit, draw and bin, and `simulated` (array `n_sim` x `n_bins` x units; `NA` for empty bins) replaces `largest`.

- `person_fit()` returns a plain tibble in the order of the rows of the data (`.rid`), also with several
  groups, unlike `factor_scores()`, which has one group after another. The attribute
  `lavdiag_person_fit_meta` is a list with `reference` (`"chi-square"`, `"conditional"`, `"marginal"`),
  `n_sim` (`NA` for chi-square), `p_adjust`, `seed` (the argument) and `rounds` (tibble `round`, `removed`,
  `changed`, one row for every time the model was fitted again). The attribute `lavdiag_person_fit_model` holds the
  data of `person_fit_plot()`: `par` (`.pv_group_params()` of every group, with `refit = TRUE` of the last estimates),
  `data` (matrices with the answers of all persons, one per group), `rid` (their rows in the data), `levels` (labels of
  the categories) and `extreme`, for every group a list with the factor scores of the tested persons (`scores`, a matrix
  with a column for every factor that has loadings in this group, deviations from the mean of the group), their squared
  distance from the mean (`d2`), its degrees of freedom (`df`) and p-value (`p`), all in the order of `rid` and `NA` for
  persons who were not tested. The columns of `scores` can differ between the groups, so match them by name. `[` and
  `dplyr::filter()` keep the attribute unchanged, so readers must match by `.rid`, never by position.

- `score_precision()` returns a tibble of class `lavdiag_score_precision`, one row per group, factor, score (`"factor"`,
  `"sum"`) and value of the factor. The attribute `lavdiag_score_precision_total` is a tibble with one row per group, factor
  and score (`.gid`, `.group`, `factor`, `score`, `n_items`, `r2_factor`, `r2_all_items`, `reliability`), which `print()` shows above the table,
  `r2_all_items` only if it differs from `r2_factor` in a row shown. The
  attribute `lavdiag_score_precision_meta` is a list with `points`, `groups` (mean and SD of every factor in every group),
  `items`, `reversed` and `range`. `[` and `dplyr::filter()` keep both unchanged, so readers match by `.gid`, `factor`
  and `score`.

## Ordinal indicators

`.augment_ordinal()` and `.prepare_ordinal()` get every model quantity of an
ordinal item from `ordinal_helpers.R`. lavaan's model for item j in group g
is y* = nu_j + lambda_j' eta + eps_j with eps_j ~ N(0, theta_jj) and Y = c iff
tau_{c-1} < y* <= tau_c, so under both parameterizations

    P(Y = c | eta) = Phi((tau_c - nu_j - lambda_j' eta) / sqrt(theta_jj))
                   - Phi((tau_{c-1} - nu_j - lambda_j' eta) / sqrt(theta_jj))

- `.ordinal_params(fit, info, V)` reads tau, nu, lambda and theta per group
  from `lavInspect(fit, "est")`. Not from `lavInspect(fit, "th")`: those are
  the model-implied standardized marginal thresholds
  Delta_j (tau - nu - Lambda alpha). The scale factors Delta cancel from
  P(Y = c | eta).
- Under `"theta"`, theta_jj is a parameter. Under `"delta"`, lavaan computes
  it as Delta_j^-2 - [Lambda (I - B)^-1 Psi (I - B)^-T Lambda']_jj
  (`lav_lisrel_residual_variances()`), so its gradient comes from the chain
  rule (formulas in `ordinal_helpers.R`). With `V = vcov(fit)` each item gets
  `Vloc = J V J'`, the covariance of its parameters (thresholds, nu,
  loadings, theta_jj); `J` maps matrix elements to free parameters through
  `lavInspect(fit, "free")`, which also handles multiple groups and equality
  constraints.
- `.ordinal_predict(par, eta, scores, se)` returns y*, the category
  probabilities, E[Y | eta] and its delta-method SE. Factor scores and grid
  values are treated as fixed.
- Ordinal items that are outcomes of a regression (lavaan's phantom latent
  variables) are rejected with an error; an item with theta_jj <= 0 gets `NA`
  with a warning.

### Category values

lavaan converts an ordinal item to an ordered factor and stores the codes
1..K of its categories (`lavInspect(fit, "data")`, also the data that
`lavPredict()` scores). The category labels survive only in `lavaan::varTable(fit)`
(`lnam`, the labels joined by "|"; `nlev` = K): the levels of an ordered
factor, or the sorted values of a numeric item listed in `ordered =`. lavaan
stops with an error when a category is empty in a group, so all groups share
the same K categories.

- `.ordinal_categories(fit, ov_ord)` reads the labels and derives the
  category values ("scores"): the labels as numbers when all are numeric and
  strictly increasing (0, 1, 2 for items coded from 0; 0, 1, 5), otherwise
  1..K (non-numeric labels). `model_info()` stores them as
  `ov_ordinal_levels` and `ov_ordinal_scores`; `.ordinal_scores(fit, info)`
  and `.ordinal_levels(fit, info)` read them from `info` or, for `info`
  objects without the field, from `fit`.
- `.ordinal_params()` adds them to each item as `scores`; `.augment_ordinal()`
  and `.prepare_ordinal()` use them for E[Y], its SE and CI, and
  `.augment_ordinal()` computes residuals as observed value minus E[Y] on the
  same values and names the probability columns after them
  (`.pr_X0__<item>`).
- `factor_scores()` works on the codes 1..K (its dummy rows for the
  re-scoring of extreme scores are built from them) and replaces them by the
  scores only in its output (`.ordinal_codes_to_scores()`), so `augment()`
  and `item_data()` see the observed items on the same values.
- `lavaan::lavPredict(newdata = )` does not get the codes. For the re-scoring,
  `.ordinal_codes_to_factors()` turns each ordinal item of `newdata` into an
  ordered factor with the labels of the fitted data, in category order
  (`.ordinal_levels(fit, info)`, i.e. `ov_ordinal_levels`). lavaan 0.7-4 reads
  the categories of `newdata` from the values present there, in sorted order
  (for a factor: the order of its levels); with all categories present, which
  the dummy rows ensure, the factor gives the codes 1..K again. Later versions
  (0.7-4.3537, upstream issue 665 of yrosseel/lavaan) match the values of
  `newdata` to the labels of the fitted data: the codes 1..K are then an error
  for items coded 0, 1, 2, and are matched to the wrong categories without an
  error when the labels are the numbers 1..K in another order (an ordered
  factor with the levels 3, 2, 1). A factor with the same levels as the fitted
  data is taken by its level codes. Labels that contain `|` cannot be split
  back from `lnam`; `.ordinal_categories()` then gives the levels `"1"`..`"K"`
  with a warning, and lavaan, which cannot split them either, takes a factor
  with K levels by its codes. This is the only place where
  lavDiag passes ordinal items to lavaan as `newdata` (decision 38;
  `dev/simulations/newdata-labels/`).
- `item_data()` takes `ord_value_map` and `rng_by_item` of ordinal items from
  the scores. Its `ocat` GAMs are fitted to `as.integer(ordered(y))`, which
  equals the category number because the scores are increasing.

## Plausible values

`plausible_values()` draws from the posterior p(eta | y) of each case with
the parameters fixed at their estimates (no parameter uncertainty, like the
standard errors of factor scores in lavaan). Model of group g:
y* = nu + Lambda eta + eps, eps ~ N(0, Theta), eta ~ N(alpha, Phi) with
alpha = `lavInspect(fit, "mean.lv")` and Phi = `lavInspect(fit, "cov.lv")`
(total model-implied moments, so latent regressions and higher-order
factors are covered); continuous items are observed as y = y*, ordinal items
through the thresholds as in "Ordinal indicators" above. Lambda, nu, Theta
and tau come from `lavInspect(fit, "est")` and are matched to the columns of
`lavInspect(fit, "data")` by name (`.pv_group_params()`). Without a mean
structure (continuous items, `meanstructure = FALSE`) `est$nu` is `NULL` and
the sample means of the group's data serve as nu, as in
`lavaan::lavPredict()`; nu is never set to zero.

Given y*, eta | y* ~ N(V (Phi^-1 alpha + Lambda' Q (y* - nu)), V) with
V = (Phi^-1 + Lambda' Q Lambda)^-1, Q = Theta^-1: the regression scores and
their standard errors of `lavPredict(method = "regression", se = "standard")`.

- Continuous-only models (`.pv_exact()`): exact, independent draws from this
  posterior, one missing-data pattern at a time (rows and columns of the
  observed items). No chain, so `burnin` and `thin` are not used (`NA` in
  the metadata).
- Models with ordinal items (`.pv_gibbs()`): Gibbs sampler with data
  augmentation (Albert & Chib, 1993), one chain per group for all cases,
  started from eta drawn from the prior; `burnin` iterations are discarded,
  then the state after every `thin` iterations is kept. Step y* | eta, y:
  truncated normal on the category interval for observed ordinal cells,
  untruncated for missing cells, fixed for observed continuous cells. With
  a diagonal Theta all
  cells are drawn in one vectorised call; otherwise item by item from the
  full conditional (mean mu_j - Q_jj^-1 sum_{k != j} Q_jk (y*_k - mu_k),
  variance Q_jj^-1). The initial y* is the conditional mean moved into its
  interval (no random numbers), so both variants use the same random
  numbers and give the same draws for a diagonal Theta (tested). Rows with
  every indicator missing are left out of the chain and get `NA`.
- `.pv_rtn()` draws truncated normals by the inverse CDF on the log scale,
  in the tail that holds the interval, so that intervals far in one tail
  (tested up to z = 100) keep their precision; a difference of `pnorm()`
  values does not.

Defaults: `n_draws = 5`, `burnin = 100`, `thin = 30`. In `.fit_bin()` (six
binary items, standardized loadings up to 0.94) consecutive iterations have
a pooled lag-1 autocorrelation of 0.66 (up to 0.9 for single cases); at lag
30 it is at the level of Monte Carlo noise. `seed` is applied with
`withr::with_seed()`, so the session's random number generator is unchanged.

Unsupported models are rejected by `.pv_check_model()`: exogenous observed
covariates (`lavNames(fit, "ov.x")`) or `conditional.x = TRUE`; formative or
composite latent variables (`lavNames(fit, "lv.formative")` or `<~` in the
parameter table; lavaan 0.7 represents `<~` as composites with a matrix
`wmat` and no "lv.formative"); observed variables that are also columns of
`est$lambda` (phantom latent variables, e.g. for `x1 ~ x4` between
indicators). `.pv_check_pd()` rejects a Theta (restricted to the indicators)
or Phi that is not positive definite. Multilevel models are rejected by
`.assert_lavaan_fit()`, models without raw data by the failing
`lavInspect(fit, "data")`.

## Empirical curves (`item_data()`)

One GAM per item and group, `y ~ s(lv1) + s(lv2) + ...` over the latent
variables the item loads on, fitted to the factor scores in `original_data`
(or, with `scores = "pv"`, one GAM per draw, item and group; see below).

Order of the steps: scores (`factor_scores()` or `plausible_values()`), plan, `augment()`, the latent
grids (`prepare(data = <augmented data>)`, only with `store_fits = TRUE`),
then the GAMs. The grid needs only the scores (ranges and means of the latent
columns), so it is built before the GAMs, and each GAM task predicts both the
cases and the grid rows of its group. One task (`.item_data_fit()` in
`item_data_fit.R`) gets its own data: the item and its latent variables for
the cases of its group, and the grid rows of the group (`.item_data_grid_rows()`),
not the whole table. It returns numeric vectors only (predictions with their
interval bounds for the cases and the grid, `ce`, `sep`, the category values
of a logistic GAM, mgcv's error message); no `mgcv::gam` object travels back
to the main process, and none is kept or returned. The tasks carry a draw
index `d` (1 for factor scores; the draw for plausible values). Each branch of the task (family and
item type, list below) defines one prediction function, which computes the
curve of the cases and of the grid, so both are on the same scale. (Before,
the main process scored the grid with its own rules and took every GAM with
a `getTheta()` function for an `ocat` fit; all mgcv extended families have
one, so betar curves on the grid were wrong.) The main process writes the
predictions into `original_data` (`.item_data_write_cases()`) and `new_data`
(`.item_data_write_grid()`) and computes the metrics (`.item_data_metrics()`).
`.gam_formula()` builds the formula from the complete cases: a smooth needs
at least as many distinct covariate values as its basis dimension k (mgcv's
1-D default is 10, the minimum 3), so a latent variable with 3-9 distinct
scores gets `s(lv, k = n)` and one with 2 or fewer a linear term. `item_data()`
warns once, listing such latent variables per group. Few distinct scores come
from few categorical items; when each score belongs to one response pattern,
the empirical P(y | score) is 0 or 1 and the REML fit is unstable.
The family depends on the item type and on `fam_ord`/`fam_cont` (list below).

Every GAM is fitted by `.fit_gam_models()`, which re-signals an error of
`mgcv::gam()` with the class `lavdiag_gam_fit_error` and mgcv's message. The
(group x item) task catches only this class and returns `NA` for `mu`, `lwr`,
`upr` and `ce`, no fit, and the message in `error`; `item_data()` then gives
one warning (`.gam_fit_warning()`) listing the items, groups and messages.
Such an item has `NA` empirical columns in `original_data` and `new_data` and
`NA` agreement metrics (`n_eff` 0); `item_plot()` draws its model curve only.
Errors raised elsewhere in a task are not caught. The known case is
separation: when the factor scores order the cases (almost) exactly by the
item's categories, the ordinal model has no finite maximum-likelihood
estimate (slope and cut points diverge) and mgcv (`gam.fit4`) stops with "inner loop
1; can't correct step size". `.fit_hs_ord()` shows it for x9 with the scores
of `factor_scores(extreme_rule = "mad")` (one case out of order): they keep
the arbitrary ML values of cases without an ML estimate. With the default
rule `"se"` the GAM of x9 is fitted (separation share 0.22), so the tests
pass the `"mad"` scores as `data`. mgcv does not always stop in this
situation: the same data with `parameterization = "theta"` gives a
"converged" fit with a second cut point near 270, i.e. a near-step curve.

For that case each task also returns `sep = .gam_separation(fit)`: the share
of cases whose observed category has a fitted probability above 1 - 1e-8
(`ocat` and binomial fits; `NA` for other families and failed fits).
`item_data()` warns once (`.gam_separation_warning()`) about the fits with a
share above `.gam_separation_share` (0.5) and keeps their results. The rule
is a heuristic in the spirit of the `glm.fit()` warning "fitted probabilities
numerically 0 or 1 occurred", which fires for a single case. In the fixtures
the step-like fits have shares of 0.73-1 and the others 0-0.24. It also
fires when separation is not complete and the estimate is finite but steep
(b6 in `.fit_bin()`, standardized loading 0.94), and for most GAMs of the
three-binary-item fixtures, next to the warning about few distinct scores.

Families:

- ordinal item, `fam_ord = "ocat"` (default): `mgcv::ocat(R = number of
  categories)`; expected score from the category probabilities and the
  category values in `meta$ord_value_map`, CI by the delta method
  (`.predict_ocat_ci_delta()`);
- ordinal item with two observed categories in the group under `"ocat"`, and
  likewise a continuous item with two values under `fam_cont = "ocat"`:
  `binomial(link = "logit")` (`.binary_gam_curve()`). `ocat` fixes the first
  cut point at -1 and estimates the other R - 2, so it cannot be fitted with
  R = 2 (mgcv: "not enough finite derivatives"); its two-category case is this
  logistic model. The score is `lo + p * (hi - lo)` for the two category
  values, CI on the logit scale (`.predict_binary_cols()`); the category
  values are kept per group for scoring `new_data`;
- ordinal item with another `fam_ord` family (and `fam_cont` not `"ocat"`):
  the item rescaled to (0, 1);
- continuous item: `fam_cont` (Beta on the rescaled item by default, Gaussian
  on the raw item), or `ocat` for items with at most `max_cat` values.

### Plausible values (`scores = "pv"`)

`scores` resolves with `data` like this (`missing()` tells given from default
arguments; a table with a column `.draw` holds plausible values, whatever its
class):

| `data` | `scores` | result |
|---|---|---|
| `NULL` | `"ml"` (default) | `factor_scores()` as before |
| `NULL` | `"pv"` | `plausible_values(fit, n_draws, seed, info)`, before the plan is set |
| with `.draw` | not given or `"pv"` | plausible values; `n_draws` = number of draws in the table, `seed` from `attr(data, "lavdiag_pv_meta")` (else `NULL`) |
| with `.draw` | `"ml"` | error |
| without `.draw` | `"pv"` | error |
| with `.draw` | `n_draws` or `seed` given | warning: ignored |
| `NULL` or without `.draw` | `"ml"`, `n_draws` or `seed` given | warning: ignored |

`augment()` runs once per draw (it refuses several draws), and `.draw` is put
back after `.group`; `original_data` is the row bind, draw by draw. `rows_by`
(a list over draws of the rows of each group) replaces the single list of
group rows. The grid: for each group and latent variable, `grid_range` is the
intersection of the ranges of the draws (largest minimum to smallest
maximum), passed to `prepare()`, which holds the other latent variables at
their mean over the whole table, i.e. over all draws. When that interval is
empty or a single point for some (group, latent variable) (tiny groups, or
draws that barely overlap), `item_data()` does not call `prepare()` at all:
it warns once, naming the latent variables (and groups), and `new_data` is
`NULL`, as after a failure of `prepare()`. A grid over the union of the
ranges would make some draws' GAMs extrapolate. One
`furrr::future_map()` runs all (draw x group x item) tasks (group fastest,
then item, then draw), so one pool of workers serves all draws; the grid rows
of a (group, item) are the same in every draw and are computed once.

Each task returns `bounded`: `TRUE` when its curve is bounded by the item's
range (clamped, binary or `ocat`), `FALSE` for the raw (Gaussian) curve.
`.item_data_write_grid()` pools the draws whose GAM was fitted with
`.item_data_pool()` (Rubin's rules, Rubin 1987): estimate = mean; `W` =
mean of `((upr - lwr) / (2z))^2`; `B` = variance of the estimates; `T = W +
(1 + 1/M) B`; Rubin's df (normal quantile for `B = 0`); the mean distances
of the per-draw bounds from the estimate are widened by `t sqrt(T) / (z
sqrt(W))` (symmetric `est +- t sqrt(T)` when `W = 0`), and the result is
clamped to the item's range when all draws are bounded. The intervals live on
the item's (response) scale, where they are returned; for binary and Beta
GAMs they come from the logit scale and are asymmetric there, which the
scaling keeps. One draw (or one successful GAM) is passed through unchanged.
`.item_data_metrics()` already pools per-draw metrics (`n_eff` of one draw,
means of `r2`, `mae`, `c_e`, `rmse = sqrt(mean(mse))`).

Warnings are aggregated over draws, one per call: `.gam_fit_warning(failed,
n_draws)` lists each (item, group) once with "k of M draws" and mgcv's
messages; the item gets NA columns in `new_data` only when its GAM failed in
all draws (otherwise the curve is pooled over the rest), and NA rows in
`original_data` for the failed draws. `.gam_separation_warning(separated,
n_draws)` gives the mean share over the draws above the threshold and their
number. The few-distinct-scores warning counts draws, too. With factor scores
(`n_draws = NULL` in the builders) the texts are those of earlier versions.

The metadata get `scores`, `n_draws` (`NA` for factor scores) and `seed`
(`NULL` for factor scores). `item_plot()` draws the points of the first draw
present in `original_data` (`min(.draw)`, also after filtering) and the
pooled curves of `new_data`.

### Re-scored cases and item curves (`.fs_extreme_share`)

`item_data(scores = "ml")` reads `n_corrected` and `n_rows` from the
attribute `lavdiag_fs_meta` of the scores (computed or passed in `data`) and
warns once when `n_corrected / n_rows > .fs_extreme_share`; without the
attribute (e.g. a plain table) it does not warn. `factor_scores()` itself
stays silent, and `print()` of its table adds the second line of
`.fs_note()` above the same share. The value 0.05 was chosen from the
simulation below: up to 5% re-scored cases the ML curves are no worse than
the reference, from there on they are worse (with the caveats for 3-item
scales and large N at the end of this section).

`dev/simulations/extreme_share.R` (output `extreme_share.csv`) is the
calibration simulation: correct one-factor ordinal models, N = 1000,
3/4/6/9/12 items x 2/3/5 equally likely categories x standardized loadings
0.5/0.8, 20 replications per cell (600 runs, fixed seeds,
`item_data(plan = "sequential")`). Each data set goes through `item_data()`
with the default scores (ML + EBM), with the true latent values in place of
the scores, and with plausible values (two draws). Measures, averaged over
the items: RMSE between model-implied and empirical curve in percent of the
item's range, and the share of cases at which the model curve lies outside
the 95% band of the empirical curve ("out", the misfit `item_plot()` shows).
By share of re-scored cases:

| share | runs | RMSE true | RMSE ML | RMSE PV | out true | out ML | out PV |
|---|---|---|---|---|---|---|---|
| 0-1% | 83 | 1.07 | 0.47 | 0.87 | 1.2 | 0.1 | 0.3 |
| 1-2.5% | 36 | 1.23 | 0.78 | 0.87 | 3.9 | 1.9 | 0.1 |
| 2.5-5% | 85 | 1.30 | 1.06 | 0.87 | 6.5 | 3.9 | 0.6 |
| 5-10% | 91 | 1.34 | 1.89 | 0.91 | 8.5 | 13.5 | 1.1 |
| 10-20% | 125 | 1.43 | 6.61 | 0.86 | 10.1 | 35.5 | 1.5 |
| 20-40% | 130 | 1.77 | 16.55 | 1.14 | 12.3 | 28.9 | 4.7 |
| 40-100% | 50 | 1.79 | 26.75 | 1.31 | 17.3 | 22.4 | 9.6 |

Up to 5% re-scored cases the ML curves agree with the model at least as well
as the curves on the true values (the ML score contains the item itself, so
its GAM is less noisy); from 5-10% on, both measures exceed the reference
and grow quickly. Plausible values stay at or below the reference
throughout (they are drawn given the estimated parameters, so the
reference, which also carries the error of the estimates, is a little
higher). The share is a proxy: with 3 items and 5 categories (loading 0.5,
4.8% re-scored) the ML curves already miss the model (RMSE 2.4 vs 1.8, out
27% vs 14%), while 12 items with 3 categories and 10% re-scored show none.
With 3 binary items "out" fails (the bands are very wide) and only RMSE
shows the misfit (40% of the range). The spurious misfit is a bias that does
not shrink with N, while GAM noise does, so at N much larger than 1000 it
becomes visible at smaller shares.

### Real misfit on plausible values

Plausible values are drawn under the fitted model, so a misfitting item
pulls less on them than on the true latent values, and its misfit looks
smaller. `dev/simulations/pv_misfit.R` measures how much: one factor, 3
categories, N = 3000, 6 or 12 items, 3 replications each, WLSMV. All items
but the last have y* = 0.7 eta + e; the last has y* = 0.45 eta + 0.45
(eta^2 - 1) / sqrt(2) + e. `item_data()` runs on the default scores, the true
values and 5 plausible values. Measure, from `original_data`: 20 quantile
bins of the latent column (per draw), RMSE over the bins of mean(y) minus
mean model-implied y, in percent of the item's range (squared deviations
pooled over the bins of all draws for plausible values):

| items | scores | misfitting item | other items (mean) | ratio |
|---|---|---|---|---|
| 6 | ML | 15.1 | 4.0 | 3.8 |
| 6 | true | 12.8 | 2.5 | 5.1 |
| 6 | PV | 5.9 | 2.6 | 2.3 |
| 12 | ML | 10.8 | 2.4 | 4.5 |
| 12 | true | 12.9 | 2.4 | 5.4 |
| 12 | PV | 9.0 | 2.5 | 3.6 |

On plausible values the misfit of the item is 46% (6 items) and 70% (12
items) of its size on the true values, while it still stands out against the
other items, whose deviation is at the level of sampling noise (about 2.5
with 150 cases per bin). The roxygen of `item_data()` (section *Scores*)
therefore tells users to compare items rather than read absolute sizes. With
6 items the ML scores exaggerate the misfit of all items instead (with six
linear items of this kind, about 11% of the cases were re-scored in a
separate check).

## Fit of single items (`item_fit()`)

The method and its evidence: `dev/simulations/item-fit-confirm/README.md` and, for the finished function,
`dev/simulations/item-fit-function/README.md`; decisions: `dev/decisions.md`, entries 105 and 108. For the plot see also entry 64.

| File | Content |
|---|---|
| `item_fit.R` | arguments, choice of the test |
| `item_fit_projection.R` | the tests `"sum"` and `"max"`; its header has the notation |
| `item_fit_q1.R` | everything that only Q1 needs, also in `item_fit_plot()`; temporary |
| `item_fit_helpers.R` | checks, data, parameters, simulation, refit (shared with `person_fit()`), and the table |

`.item_fit_q1_reasons()` decides from the parameters alone which test a model gets. When the tests can handle more models, its list gets
shorter; when it is empty, `item_fit_q1.R` and the branches that call it can go.

### Tests `"sum"` and `"max"`

- **One latent variable at a time**, standardized, with its own items and the parameters of the full model. The marginal model of these items is a
  one-factor model as long as they have no other loadings and no residual covariances among themselves. Covariances with items of other
  latent variables do not matter, nor do regressions among the latent variables or second-order factors, which only enter
  through `mean.lv` and `cov.lv`.
- **Nodes.** From -6 to 6 with a step of 0.1, or of a lower bound of the posterior SD if that is smaller. Below an SD of
  `.item_fit_min_sd` (0.02) there is no test, and the RMSD is computed with this step.
- **Projection** on the scores of all parameters of the items, as if they were free in this group. Equality constraints and fixed parameters are ignored
  on purpose: the error of the estimates then does not matter however they were estimated, and a violated constraint is not seen as
  a misfit (that is what `constraint_tests()` is for).
- **Scale of ordinal items.** The simulated and observed data are lavaan's codes 1..K; `.item_fit_values()` replaces them by the category values
  for the residuals. The residual variance of an ordinal item is no parameter, because its derivative is a combination of those of the
  thresholds and the loading.
- **Joined bins.** `.item_fit_join()` joins bins of an ordinal item until the model expects in each at least one other answer than the most probable
  one among the observed cases and 20 among the simulated ones (`.item_fit_min_observed`, `.item_fit_min_simulated`; the second limit counts for N > 1000
  only). Otherwise the simulated SD of a bin is far too small whenever such an answer did not occur, and `"max"` flags items that follow the
  model. `"sum"` starts from its 10 bins, `"max"` and the plot from 20. An item with fewer than `.item_fit_min_bins` (3) bins has no test. Evidence:
  `dev/simulations/item-fit-function/`.
- **Means of the bins.** `resid` and `se` are sums divided by the number of cases, but by at least half of the number that the model expects, because a skewed
  latent variable can leave a bin almost empty. `resid / se` does not depend on it. `expected` comes from the model alone.
- **References.** Sums of cases drawn from the simulated ones, 1999 (`.item_fit_reference_drawn()`). `"sum"` takes 9999 normal draws instead
  in groups with more than `.item_fit_max_drawn` (500) cases (`.item_fit_reference_normal()`). Normal draws do not hold after Holm's correction
  for `"max"`, also with 1000 cases, and flag slightly too much for `"sum"` in small groups with ordinal items (`dev/simulations/item-fit-function/`, part d). All numbers are
  raised to 40 per item of a group. The band of the plot has the same number of values in every group.
- **Random numbers.** Group by group: first the simulated cases of all items, then the reference of one latent variable after the other.
- **Missing data.** The simulated cases are whole copies of the group with its missing cells (`.item_fit_simulate()`). A missing answer contributes 0 to
  the residuals and scores of its item, and nothing to the posterior weights.
- **Plot.** The band is `se` times a factor: an order statistic of `largest`, chosen so that a point is outside exactly if the p-value of `"max"` is at
  most 1 - `level`, or a normal quantile (pointwise).
- **Check against the study.** With the same simulated cases and where no bins are joined, the statistics and the test of the skewness equal those of `quick.R` with a relative
  difference below 1e-10 (2027-01-02; 4 to 12 items, continuous and ordinal, with and without missing values).
- **Accuracy of the p-values** (2027-01-02). With another seed, p-values between .02 and .10 vary with a standard deviation of .006 (`"sum"`) or .008
  (`"max"`), and of up to .018 for 10 steep items of two categories (12 seeds, 22 datasets of five models of `dev/simulations/item-fit-function/`). For these
  steep items and N = 200 to 500 they were also compared with exact p-values from the probabilities of all 1024 answer patterns (59 datasets). Below
  .10 they differ by .01 (SD) in both directions; over all values they are .005 too small, because the projection is estimated from 20,000 cases.

Time of one call (2027-01-02, medians of 5 calls, one process, Windows desktop computer with other programs running), `"sum"` / `"max"`:
9 items of three factors, N = 301, 1.8 / 1.7 seconds (continuous) and 1.8 / 1.8 (three categories); 12 items with five categories,
N = 1000, 1.4 / 4.6. The sums of drawn cases and the posterior of the 20,000 simulated cases take most of it. `"sum"` is faster above 500 cases,
because it uses normal draws there.

### Q1

The method and its evidence: `dev/simulations/item-fit-reference/README.md`; decisions: `dev/decisions.md`, entries 44 to 46, and for the band
of the plot `dev/simulations/item-fit-plot-band/README.md`.

- **Data.** `lavInspect(fit, "data")`, one matrix per group, ordinal items as codes 1..K. Everything
  between simulation and refit stays on these codes; `.item_fit_statistics()` replaces them by the
  category values of the observed fit (`info$ov_ordinal_scores`). The refits see the codes, so
  `model_info()` of a refit must not be used.
- **Refit.** `lavaan::lavaan(slot_par_table =, slot_options =, data =)` with the parameter table and the
  options of `fit`. The call of the user is never evaluated. `.item_fit_refit_spec()` leaves out the
  columns of results: with `est` in the table lavaan would start from the old estimates. It also
  leaves out bounds that lavaan computed from the observed data (`bounds`, `efa()`), and takes
  `free.unrotated` for rotated models. Standard errors, tests, baseline and (for most estimators) h1
  are switched off. For other data the result equals the user's own call.
- **Guards.** `.item_fit_check_refit()` fits the observed data again and compares the model-implied
  moments; it finds what is not in the table and options, for example a weight matrix of the user. A
  `sam()` fit passes this check for the wrong reason (its table holds the estimates and nothing is
  estimated), so `.item_fit_check_model()` rejects it (`estimator` is `"none"`).
- **Statistics.** The parameters come from `.pv_group_params()` and the plausible values from
  `.pv_group_draws()` with the default `burnin` and `thin` of `plausible_values()`, without its table
  and without `augment()`, which merges mixed models by `.rid` and therefore takes one draw at a
  time. The values equal those of `plausible_values()` and `augment()` (`test-item_fit_q1.R`).
- **Bins.** `.item_fit_bins()` is the only place where cases are binned, for observed and simulated data.
  `.item_fit_summary()` computes the number of bins, the squared RMSD and Q1 of a draw from its result. The
  observed bins are kept for every draw, because Q1 is a mean over the draws and does not follow from averaged
  residuals. A replicate returns only the mean residuals averaged over the draws (`.item_fit_curve()`),
  which keeps the object small: 24 Kb for 3 items and 60 replicates.
- **Plot.** `.item_fit_plot_panel_q1()` averages the observed bins with the same `.item_fit_curve()` and compares them
  with the simulated curves of the same unit. One envelope per panel, not joint. A bin that is missing in the
  observed or in any simulated curve is left out of the envelope and has no band. The number of simulated
  datasets is checked before (`.item_fit_plot_check_n_sim()`), because the error of `.global_envelope()`
  names `n_draws`.
- **Random numbers.** The observed plausible values are drawn first, so that with a seed they are those
  of `plausible_values(fit, n_draws, seed)`. `furrr_options(seed = TRUE)` then gives each replicate its
  own stream; a dataset that is drawn again continues the stream of its replicate.
- **Missing data.** `.item_fit_simulate()` sets the cells that are missing in the data to `NA`, case by
  case. In `dev/simulations/item-fit-missing/` (`results_actions/summary.csv`) the test kept its level
  with data missing completely at random, and for continuous items fitted with FIML also with data
  missing at random. For ordinal items fitted with pairwise deletion, data missing at random and
  N = 1000, it rejected about .08 instead of .05 of the items of correct models.

Time with one process and the default settings (2026-12-29, lavaan 0.7-4, Windows desktop computer, two
measurements): 37 and 45 seconds for one factor with 6 ordinal items (three categories, N = 300, 120
replicates), 152 for 12 such items (240 replicates, one measurement), and 13 and 17 for three factors with
9 continuous items (N = 301, 180 replicates; this model no longer gets Q1). They were measured with one replicate fewer, the default
before it was changed on the same day. With ordinal items about 60% of the time goes into the Gibbs
sampler and 30% into the refits.

## Fit of single persons (`person_fit()`)

The method and its evidence: `dev/simulations/person-fit/README.md` (references, missing answers, fitting again)
and `dev/simulations/person-fit-function/README.md` (the finished function, accuracy of the distance);
decisions: `dev/decisions.md`, entries 70 to 77, 79 to 84, 87, 89 to 92, 94 and 96. The distance is in `person_fit_distance.R`, how
extreme the factor scores are in `person_fit_extreme.R`, everything else in `person_fit_helpers.R`. What `item_fit()` and
`person_fit()` share is in `item_fit_helpers.R`.

- **Distance.** `d2 = eps' M eps` with `M = B B'` (`.person_fit_root()`), so that a loading matrix without full rank and
  persons without any item of a factor need no special case; the number of columns of `B` is `df`. Columns
  of Lambda without a loading (second-order factors) are left out. Continuous indicators only: closed form over
  the answered items (`.person_fit_closed()`). Otherwise the expected value given the answers, over all items.
- **Integration.** Correlated errors become further factors (`.person_fit_split_errors()`), so that the items are
  independent given `z`, the factors and these. The mean over `z` is an importance sample with 32 nodes (4 per
  dimension if that is more), placed at the mode of every person and scaled by the curvature there
  (`.person_fit_mode()`). The nodes and the number of Newton steps are fixed: a distance is a function of the
  answers and the estimates only, so that observed and simulated persons are treated alike and an error of
  the integration does not bias the p-values.
- **Tables.** Log-likelihood, mean and variance of the error of an ordinal item are looked up in a table over the
  linear predictor (`.person_fit_item()`); outside its range they are computed exactly
  (`.person_fit_category()`). Missing answers are a category without limits.
- **Ties.** Observed and simulated persons go through `.person_fit_distance()` in one matrix, and every
  pattern of answers is computed once, so that the same answers have the same distance to the last bit.
  Differences below `.person_fit_tolerance` count as ties.
- **`"conditional"`.** `.person_fit_standardize()` predicts observed and simulated persons in one call, because
  `mgcv::predict.bam()` rounds the scores to a grid that depends on all rows. If the scores explain more than 90%
  of the variance, there is nobody to compare a person with, and the function stops.
- **`"marginal"`.** `.person_fit_shares()` measures how unequally this reference treats the simulated persons, by their factor
  scores; the limits are in `.person_fit_equal`. `.person_fit_test()` returns the lowest and the highest share over all groups
  of the model in `unequal` (`NULL` if the shares are within the limits), and `person_fit()` warns after the last test.
- **Random numbers.** Only the simulation uses them, in the main process, with one seed for all simulations of a
  call. All rounds of fitting again therefore see the same random numbers, and the result does not depend on
  the workers.
- **Fitting again.** `.person_fit_repeat()` tests with at most 20,000 simulated persons per group; the final
  estimates are tested once more with `n_sim`.
- **Persons without a degree of freedom** (`.person_fit_answered_df()`) get `NA`, also if this is a whole group. If it holds
  for everybody, the function stops.
- **Sampling weights** pass without `refit`. Without a mean structure lavaan then uses weighted means, which
  `.pv_group_params()` does not know (`.person_fit_params()`).
- **Extreme factor scores.** `.person_fit_extreme()` computes the squared distance `f2 = s' V^- s` of the posterior means `s` of
  the factors from the mean of the group, for the scatter plot only. They exist anyway: with continuous indicators in closed form,
  otherwise from `.person_fit_distance()`. `V = Phi L_o' S_oo^-1 L_o Phi` is the covariance matrix of the scores of persons who
  answered the same items `o`, because scores from fewer answers are closer to the mean. In `S`, the covariance matrix of the
  (latent) responses, the variance of an ordinal item is divided by the share that its category keeps (`.person_fit_kept()`).
  The generalized inverse has the rank of `L_o`, which is `df`. The p-value is that of chi-square for continuous indicators, where
  `f2` is the distance of the Bartlett scores, and otherwise comes from the simulated persons: compared are the p-values of
  chi-square, because `df` differs between persons with other missing answers. None of this uses random numbers.
- **Plot of the answers.** `person_fit_plot()` compares every answer with its distribution given the other answers of the person
  (`.person_fit_expected()`). With continuous indicators only, this is a conditional normal distribution. Otherwise the
  answer is treated as missing, and the probabilities of the categories (or, for a continuous item, normal
  distributions) are averaged over nodes that are placed as for the distance, but with 4096 nodes in `"detail"` and
  1024 in `"overview"`, and with a larger SD. With one dimension there are 201 even nodes.
- **One x axis for two kinds of panels.** A model with ordinal and continuous items has two panels per person with free x
  axes, but ggplot2 has one x scale. Its functions for breaks and labels tell the kinds apart: the numbers of the
  categories begin at 1, and the axis of the continuous items always contains 0. There is also only one scale for the
  filling, so strips next to tiles use the colors of the probabilities (`.person_fit_plot_strips()`). On the y scale the
  rows of the continuous items are below those of the ordinal ones. The highest curve almost reaches the next row, which
  belongs to an ordinal item, so the function for the breaks takes the expansion off the limits.
- **Scatter plot.** `.person_fit_plot_scatter()` needs the table and `extreme` only, its tooltips also `par`. Both axes are
  linear in `qnorm(p, lower.tail = FALSE)` and have p-values as labels. `.person_fit_scatter_position()` limits the positions
  of the points, not the p-values, to 1 / 100,001 and .999. The persons chosen by `n` or `persons` (column `marked` of the
  data) have a layer of their own above the others: red, larger, and with a thin ring in the color of the panel, so that two
  points that overlap do not look like one.
- **Numbers in the scatter plot** (`.person_fit_scatter_labels()`). ggrepel limits the positions of all labels of a layer
  together, so each of the four fields has a layer of its own; a number then stays in the field of its person, and no dashed
  line runs through it. The data of a layer are the persons of the field, because the numbers also have to avoid the points
  without one. In a field with more than 500 persons there is no free place nearby, and ggrepel would put numbers far from
  their points or on top of each other. There the data are only the persons with a number, and the halo keeps the numbers
  legible. ggrepel has to know the size of the points as they are drawn (`point.size`) and needs a stronger `force`: with its
  defaults, a number could hide the red point that it belongs to.

## Precision of scores (`score_precision()`)

Formulas and sources are in `dev/research_notes/score_precision.md`, the decisions in `dev/decisions.md`, entries 104 and 106.

- **One factor at a time, except for `r2_all_items`.** `.score_precision_one()` takes the items of a factor out of the parameters of a group. Everything after it
  depends on one factor only. This is why items with cross-loadings and residual covariances with other items are
  errors. Continuous items may have residual covariances within the factor.
- **Factor score.** Ordinal items: `sum(P'^2 / P)` over the categories. Continuous items: `lambda' Theta^-1 lambda`, whose
  inverse root is lavaan's standard error of Bartlett scores. In mixed models the two parts add up.
- **Sum score.** Squared slope of the expected sum divided by its variance. Ordinal items count with the values of their categories
  (`.ordinal_scores()`). Items with a negative loading are reversed, in all groups or in none.
- **Small probabilities.** `.ordinal_predict()` takes differences on the log scale. A direct difference gives `1 - 1 = 0` far from the
  thresholds, and the information is then not a number.
- **Scores as a whole.** The values of the sum score are integrals over 241 points. For factor scores of ordinal and mixed items,
  `.score_precision_factor_r2()` simulates 20,000 persons with a fixed seed and computes their posterior variances on a grid whose
  steps depend on the highest information. `withr::with_seed()` also fixes the kind of the random number generator, and restores the
  state of the user. A comparison with the sum over all patterns is in the tests.
- **Scores from all items (`r2_all_items`).** `.score_precision_related()` finds the factors and items that are related to a factor;
  if these are only its own items, the value is `r2_factor` itself. The estimates come from `lavInspect(fit, "est")` without
  the data and without checks of items that are not related, because a problem there must not stop a call for other factors
  (`.score_precision_all_problem()` gives the reason for an `NA`, which ends up in one message).
  - Continuous items only: exact, from the regression of the factors on the items.
  - Ordinal or mixed items: `r2_factor` plus the mean difference of the posterior variances with the own and with all items, for the same
    5000 simulated persons. Most of the error of the simulation cancels in the difference.
  - Continuous items are first folded into the normal distribution of the factors, exactly and without the inverse of Theta, so
    continuous items without residual variance are allowed. What is left is rotated to the dimensions that the ordinal items
    depend on.
  - The posterior variances come from importance sampling with 512 points per person. The proposal is a normal distribution with the
    moments of an approximation (one pass after the other over the items), with standard deviations 1.5 times as large. The approximation alone is not
    enough: for steep items with rare categories its variances were too small by up to 0.10 of the variance of the factor. With a
    factor of 1.1, the tails of skewed distributions got too few points.
  - The same points are applied to the normal approximation, whose variances are known, and the error found there is subtracted. For items
    with several categories the posterior distributions are nearly normal, and almost nothing of the error is left.
  - Items of one factor share a table of their log likelihood, so the time grows with the factors rather than with the items: about 1 s for 3
    factors, 4 to 5 s for 10 factors with 4 items each.
  - Accuracy: errors below .003 in the models of check 10 in `dev/research_notes/score_precision_checks.R`. With 10 factors, loadings of .9
    and rare categories, the values of single factors vary more: with an SD of about .003 over seeds.
- **Right axis of the plot.** It is an identity axis whose ticks are at the standard errors that belong to round values of the
  reliability or information. A transformed axis would not work, because both are infinite or flat at a standard error of 0.
  The ticks are a function of the limits, so they follow a later `coord_cartesian()`.

## Version of lavaan

`DESCRIPTION` requires lavaan 0.7-4 or later (`dev/decisions.md`, entry 36). The study in
`dev/simulations/lavaan-versions/` ran the package with lavaan 0.6-19 to 0.7-4. What the
package reads from lavaan that older versions do not have:

- `lavaan::lavTech(fit, "constraints.nullspace")`, which `.resid_ref_parts()` reads for
  every reference: from lavaan 0.7-3.
- The argument `h1_acov` of `lavaan::lavResiduals()` (`.resid_acov_check_se()`): lavaan 0.6
  calls it `h1.acov`.
- Standard errors of the ML factor scores of ordinal indicators, and the arguments
  `parallel`, `ncpus` and `cl` of `lavaan::lavPredict()`: from the 0.7 series.
- `lavaan::lavPredict(method = "EAP")`, which only the tests of `plausible_values()` use:
  lavaan 0.7-4.

The package has no code for older versions of lavaan (`dev/decisions.md`, entry 37): it
passes `parallel` to `lavPredict()` without asking whether lavaan has the argument, and the
tests that compare with lavaan's EAP scores fail without them instead of being skipped.
`tests/testthat/test-lavaan_version.R` fails if the requirement is removed or lowered.

## Calls of `lavaan::lavResiduals()`

By default `lavResiduals()` adds z-statistics and a summary (such as the SRMR with its
standard error). Both need the covariance matrix of all residuals, and the summary computes
it once more; for large models with missing values this takes a considerable part of the
time of the residual functions. lavDiag therefore requests only what it reads:

- `resid_cor()` calls it with `se = TRUE, zstat = TRUE, summary = FALSE`
  (`.resid_cor_table()`). `resid_qq()`, `hopper_plot()` and the references take their
  residuals from `resid_cor()`.
- `.resid_cor_table(se = FALSE)` returns the residuals alone. The search for a reference
  that works uses it (next section, point 4), and `compare_fit()` for fits without standard errors
  of the residuals.
- `resid_corrplot()` draws the residuals alone and calls it with
  `se = FALSE, zstat = FALSE, summary = FALSE`. This also works for fits for which lavaan
  has no covariance matrix of the residuals, such as those with `se = "bootstrap"`.

`se`, `zstat` and `summary` are arguments of `lavResiduals()` in every version of lavaan on
CRAN that has this function (0.6-3 and later; checked in the sources up to 0.7-4).
`dev/simulations/reference-timing/` has the times before and after.

### Models with `conditional.x = TRUE`

For these models (`.resid_conditional()`) `lavResiduals()` returns `res.cov`, `res.int`, `res.th`, `res.slopes`,
`cov.x` and `mean.x` (with `.se` and `.z`) instead of `cov`, `mean` and `th`; in multi-group models each group has
these elements.

- `.resid_cor_table()` reads `res.cov` like `cov`, appends the rows of `res.slopes` (`.resid_slope_rows()`) and adds
  the column `kind` after `pair`: `"correlation"` (`"covariance"` for `type = "raw"`) or `"slope"`. The column exists
  for these models only, as `group` does for several groups. `cov.x` is always zero and left out.
- lavaan standardizes the slopes for `"cor.bentler"` and `"cor.bollen"` alike: times the observed SD of the
  covariate, divided by the observed residual SD of the variable (`lav_residuals()`, lavaan 0.7-4).
- `resid_qq()`, `hopper_plot()` and `compare_fit()` use all rows. `.resid_conditional_caption()` is the sentence below
  the two plots and in the titles of `resid_corrplot()`, which draws `res.cov` only. The tooltips call the
  value of a slope `res. slope`.
- `.resid_reference_supported()` rejects these models, so there is no reference.

See `dev/decisions.md`, entry 65.

### `type`

`resid_cor()` and `resid_corrplot()` take `type = c("cor.bentler", "cor.bollen", "cor",
"raw")`. `.resid_type()` (`resid_type.R`) checks the value, with partial matching as in
`match.arg()`, and both functions pass it to lavaan unchanged.

| `type` | Residuals (help page of `lavaan::lavResiduals()`) |
|---|---|
| `"cor.bentler"` | observed and model-implied covariance matrix, both divided by the observed standard deviations |
| `"cor.bollen"` | each of the two matrices turned into a correlation matrix of its own (`cov2cor()`) |
| `"cor"` | resolved by lavaan: `"cor.bollen"`, or `"cor.bentler"` for a fit with `mimic = "EQS"` |
| `"raw"` | observed minus model-implied covariances |

- The two kinds of correlations are equal if the model reproduces the observed variances
  and differ otherwise; for a model with ordinal variables only, all three types are the
  same residuals. `test-resid_cor.R` has both cases and the three formulas by hand.
- The table of `resid_cor()` has the same columns for every type: the residuals are in
  `cor` and `abs_cor`, also the residual covariances of `"raw"`. `resid_corrplot()` sets
  `is.corr = FALSE` for `"raw"`.
- `hopper_plot()`, `resid_qq()` and the references use `"cor.bentler"` only.

### `p_value` and `p_adjusted`

`resid_cor()` adds both columns after `z` (`.resid_cor_p_values()` in `resid_cor.R`):
`p_value` is `2 * pnorm(-abs(z))`, and `p_adjusted` corrects it with `stats::p.adjust()`, by
the method `p_adjust` (default `"holm"`) and within each group (`.p_adjust_by_group()`).
Without `z`, both columns are absent. `.resid_cor_table()` itself returns no p-values. `hopper_plot()`
fills its points by them, and the tooltips of the interactive plots show them; the static `resid_qq()`
and the references do not use them. Pairs whose residual is zero by construction have z-statistics of
practically zero (lavaan divides by 1 there), so p-values of practically 1, and count in the
correction.
- lavaan checks `type` in `lav_residuals()` against a list that is the same in every
  version on CRAN with `lavResiduals()` (0.6-3 to 0.7-4, read in `R/lav_residuals.R` of
  each release): `"raw"`, `"cor"`, `"cor.bollen"`, `"cor.bentler"`, `"cor.eqs"`, `"rmr"`,
  `"srmr"`, `"crmr"`, `"normalized"`, `"standardized"`, `"standardized.mplus"`. From 0.7-3
  it also reads `"cor_bentler"` as `"cor.bentler"`; lavDiag takes the spelling with a dot
  only, which every version accepts.
- `"cor.sample"`, `"cov"` and `"cov.sample"`, values of `type` in lavDiag up to 0.2.0, are
  in none of these versions. `.resid_type()` stops for them with an error of its own
  before lavaan is called (`dev/decisions.md`, entry 35).

## Modification indices

`modification_indices()` calls `lavaan::modindices(fit)` with its defaults and returns a plain
tibble with the columns `lhs`, `op`, `rhs`, `group` (label, multi-group models only), `mi`,
`mi_scaled`, `epc`, `epc_se`, `epc_lower`, `epc_upper`, `sepc_lv`, `sepc_all`, `sepc_nox`,
`p_value`, `p_adjusted`, `delta`, `power` and `decision`. The columns do not depend on the model
or the arguments, except for `group`. Columns that lavaan computes keep its names, but in
snake_case: `mi_scaled`, `sepc_lv`, `sepc_all` and `sepc_nox` are lavaan's `mi.scaled`, `sepc.lv`,
`sepc.all` and `sepc.nox` (`dev/decisions.md`, entry 41). Below, a name with a dot is the column of
lavaan. `block` and `level` are dropped. Rows: groups in the order of
`lavInspect(fit, "group.label")` (not alphabetical as in `resid_cor()`), within a group by
decreasing index.

- **Index.** T is `mi.scaled` if lavaan returns this column and `mi` otherwise. lavaan returns it
  when the fit has the parts of a sandwich covariance matrix (robust standard errors or a scaled
  test). `p_value`, `epc_se`, the limits, `power`, `decision` and the order of the rows use T.
  `lavaan::modindices(power = TRUE)` is not used, because it computes the power from `mi` also
  if `mi.scaled` exists.
  For continuous data and `estimator = "ULS"`, lavaan's default standard errors
  (`robust.sem.nt`) give a scaled index that assumes normal data; `"ULSMV"` does not.
- **Standard error.** `epc_se` = |epc| / sqrt(T) (Saris et al., 2009, Eq. 7). In lavaan's code,
  epc = s / v and `mi.scaled` = n s^2 / b, with the score s, the information v of the parameter
  given the free ones, and the meat b in the same direction. So epc^2 / `mi.scaled` =
  b / (n v^2), the sandwich variance (comment at `.mi_epc_se()`).
- **Correction.** `op` filters the rows before `.p_adjust_by_group()`, so the family of tests is
  what the table shows, per group. An index of zero by construction (below) counts as a test.
- **Power.** `delta` is on the scale of `sepc_all`; the factor `sepc_all / epc` is treated as known
  and T, not `mi`, gives the noncentrality parameter (Eqs. 9-11). For ML fits `power` and
  `decision` equal those of `lavaan::modindices(power = TRUE, delta_std = "std.all")`, apart from
  the names of the codes (`test-modification_indices.R`).
- **Decision.** Table 6 with the uncorrected `p_value` at `alpha`, because the power belongs to
  that test: `"m"`, `"nm"`, `"epc:m"`, `"epc:nm"`, `"i"`.
- **`level` and `alpha`.** `level` is used only for the limits of the EPC, `alpha` (default `1 - level`) only for
  power and decision (`dev/decisions.md`, entry 85). `modification_plot()`, `constraint_plot()` and
  `plot_cfa_mi()` have both arguments too.
- **No chi-square distribution.** For ULS and DWLS fits without `mi.scaled`, T is `NA`, and so is
  everything derived from it, with one warning. The rows are then ordered by `mi`.
- **Fixed variances and response scales** (`lhs == rhs`) have `NA` in `delta`, `power` and
  `decision`. lavaan's `sepc.all` is not a change there. For a variance it is the standardized
  fixed value with the sign of the EPC, and 0 for a variance fixed to 0, so the factor
  `sepc.all / epc` would give a wrong power, in the last case a power of 1. For `~*~` it is 1 or -1.
  Covariances with a variable whose residual variance is 0 have no `sepc.all` in lavaan and no
  power either.
- **Index of zero.** lavaan sets epc = mi when the score is numerically zero, for example for
  covariances of fixed exogenous covariates. `.mi_epc_se()` returns `NA` for indices below the
  machine precision; `p_value` is then 1.
- Warnings of lavaan (equality constraints, some saturated models) and its errors (PML, composites)
  are passed on.

The error rates and the accuracy of the power are studied in
`dev/simulations/modification-indices/`; the decisions are in `dev/decisions.md`, entries 40 and 41.

`modification_plot()` (entry 42) draws this table and calls `modification_indices()` once, which
also checks `op`, `p_adjust`, `level`, `alpha` and `delta`.

- **Rows.** The `n_max` largest per group, by T with `y = "mi"` and by |`sepc_all`| with
  `y = "epc"`. Ties keep the order of the table. `y = "epc"` leaves out rows with `lhs == rhs` and
  rows without a finite `sepc_all`. The x axis is ordered by the rank within the group; its levels
  end with the number of the group, and the labels are looked up by level, not cut out of it.
- **Short names.** See "Plots of ordered points" below. Operators and the names of thresholds
  (`t1`) stay whole.
- **y axis.** The limits are below zero where an interval goes there.
- **Interval.** `epc_lower` and `epc_upper` times |`sepc_all`| / `epc`: the factor
  `sepc_all / epc`, which is treated as known (see *Power* above), and the sign of `sepc_all`, so that
  the interval surrounds the absolute value. For a negative EPC the factor is negative and swaps the
  limits. No interval where `epc_se` is `NA` or `sepc_all` is 0.
- **Significance.** A point is filled if `p_adjusted < alpha`. The number of tests in the caption
  counts all rows of the table, not only the drawn ones. The dashed line is
  `qchisq(1 - alpha, 1)`, the critical value without a correction. `level` sets the intervals only.
- **No chi-square distribution.** If all p-values are `NA`, the plot has no dashed line, no intervals
  and no scale for the shape. The marks at `delta` stay.

### Plots of ordered points

`hopper_plot()`, `modification_plot()` and `constraint_plot(y = "x2")` share `plot_helpers.R`
(`dev/decisions.md`, entries 43 and 68). Each builds a table with one row per point (`.hopper_plot_data()`,
`.mi_plot_data()`, `.ct_plot_x2()`) and passes it to `.plot_ranked()` with its own layers below the points.
The colours show the sign by default; `constraint_plot()` passes another mapping and other colours.

- **Panels and positions.** `group` is a factor in the order of the model. The x axis is ordered by
  `rank` within the group; its levels are made of the full names and end with the number of the group.
  The labels are looked up by level, not cut out of it.
- **Points.** `.plot_significant()` gives `"Yes"` if `p_adjusted < alpha`, `"No"` otherwise and for a
  single missing p-value, and `NA` if there is no p-value at all. In the last case the plot has no scale
  for the shape, and the caption does not mention significance. The shared helpers take the significance
  level `alpha`; `hopper_plot()` has only the argument `level` and passes `1 - level`.
- **y axis.** It includes zero in every panel (`ggplot2::expand_limits()`).
- **Short names.** `abbreviate` changes the labels only. `.plot_short_names()` shortens all names of the
  model (`lavaan::lavNames()`, observed and latent) in one call of `base::abbreviate()`. The short form of
  a name is therefore the same in all panels, for all other arguments and in all functions, and no two
  names share one.

### Interactive plots

`hopper_plot()`, `modification_plot()`, `constraint_plot()`, `resid_qq()` and `person_fit_plot()` have the arguments
`interactive` and `labels` (`dev/decisions.md`, entries 58, 59, 94 and 96). The code is in `plot_interactive.R`. The plot is the
same ggplot in both versions; only the layer of the points (`person_fit_plot()` with the types `"detail"` and `"overview"`: one
more layer), the text below the plot and the class of the result differ. What is different in these two types follows after the
list. In the scatter plot, the numbers next to the points are off by default, too (`show_rid`), because the tooltips have them.

1. `.plot_check_interactive()` runs with the checks of the arguments. It returns the labels
   (`.plot_item_labels()`: attribute `label` of the columns of a data frame, or a named character vector;
   variables of the model only) and stops if ggiraph is missing. Without `interactive` it does nothing
   else, and `labels` is not checked.
2. With `interactive = TRUE` the data of the points get a column `tooltip` with HTML.
   - `.resid_tooltip()` (`hopper_plot()`, `resid_qq()`) takes the statistics from the table of
     `resid_cor()` and matches the rows by group and pair (`.resid_ref_match()`), as the points are in
     another order. Two values come from the caller: `cor` in `hopper_plot()`, which is zero without
     sampling variance if there is a reference, and `z` in `resid_qq()` with a reference.
   - `.mi_tooltip()` uses the columns of `modification_indices()`, which `.mi_plot_data()` keeps. It
     leaves out `sepc_all` of variances and response scales.
   - `.ct_tooltip()` takes the statistics from the table of `constraint_tests()`: one tooltip per row with
     `y = "x2"`, one per member of a set with `y = "epv"`. The explanations of its symbols (`.ct_glossary()`)
     depend on the fit, so they are passed to `.tooltip_glossary()`.
   - `.person_fit_scatter_tooltip()` (`person_fit_plot(type = "scatter")`) takes the statistics from the table of
     `person_fit()` and the scores from its attribute. It divides them by the SD of the factor in the group.
   - `.tooltip_line()` joins several statistics of one line, each a symbol and a value, and leaves out
     missing ones. The symbols in `.symbol_italic` become italic; no-break spaces keep a symbol and its
     value in one line.
   - `.plot_tooltip()` joins the lines and leaves out those that are `NA`. Its result has the attribute
     `symbols`, the symbols that occur, from which `.tooltip_glossary()` makes the explanation below the
     plot. The two therefore cannot disagree. Names, labels and values are escaped once
     (`.escape_html()`). ggiraph encodes the text for the SVG attribute and decodes it in the browser
     before it sets it as HTML, so nothing else must be encoded.
3. `.plot_points()` draws `ggplot2::geom_point()`, or `ggiraph::geom_point_interactive()` if the data
   have the column `tooltip`. `data_id` is the number of the row, so that a pair that occurs in two groups
   is not highlighted in both. The scatter plot of `person_fit_plot()` has two layers of points. Each gets
   the data of the whole plot and `rows`, and the ids are the row numbers of the whole data: numbered within
   its layer, a red point would share its id with another person and both would react together. `hover` is the
   style of the points of one layer under the cursor. The red points need it, because a wider outline
   (`.plot_widget()`) would only widen their ring.
4. `.plot_widget()` calls `ggiraph::girafe()`. Hovering changes the width of the outline only, because
   colour and filling have a meaning. The size depends on the number of panels, or on the options of
   the chunk while knitr runs. ggiraph draws the plot at once, and ggrepel then uses random numbers;
   the state of the generator is restored. ggiraph makes a widget as wide as the page and derives its
   height from the ratio, so a `max-width` that depends on the height of the window (`100vh`), set by
   `htmlwidgets::onRender()`, keeps all of it visible. Its 55 pixels are the toolbar and the padding of
   the page, which the sizing policy sets to 10 pixels.

The tooltips of `person_fit_plot()` with the types `"detail"` and `"overview"` belong to areas, not to points:

- **Layer.** `.person_fit_hover()` adds one layer of invisible rectangles to the finished plot, one per person and
  item. It must be the last one, because an element hides those below it from the mouse, also the numbers in the tiles.
  Its filling is `#FFFFFF01`, drawn with the opacity 0; without a filling (`NA`, `"transparent"`, `alpha = 0`)
  the mouse would ignore the rectangles. In `"overview"` they have the size of the tiles. In `"detail"` they are as
  wide as the panel and one row high, so placed that the point of an answer is in the row of its item: centered on
  tiles and strips, from 0.4 below to 0.6 above the line of bars, from 0.2 below to 0.8 above the line of curves. The
  outer limits of a panel are infinite, because infinite values do not change a scale.
- **Text.** `.person_fit_tooltip()` uses the rows of `.person_fit_plot_cells()`, from which the plot is drawn. The
  explanation below the plot (`.person_fit_glossary()`) consists of sentences and depends on the kinds of items, not
  on the symbols that occur.
- **Names of the categories.** A category has the name that the x axis shows. A label that says something else follows in
  parentheses: the value label in `labels` (`.plot_value_labels()`, attribute `labels` as haven stores it, often for
  some codes only), or the level in the model if the axis shows numbers because the items have different levels.
- **Size.** Rows and tiles have a fixed size in inches (`.person_fit_widget_size()`), so a plot with many items or
  persons can be higher than the window. Reduced to the window it would not be legible, so `.plot_widget()` gets a
  smallest width per inch (`min_ppi`), below which the height of the window does not reduce it, and the page scrolls.
  The width in inches is read from the SVG, because while knitr runs only ggiraph knows it.

### Text below the plots

`.plot_add_caption()` (`plot_caption.R`) adds the caption to these five plots, static and interactive, and
to `item_fit_plot()`, which is always static. `p$labels$caption` is an ordinary string. The theme element
`plot.caption` (`.text_element()`) gets the additional class `lavdiag_text`, for which the package has a method of
`ggplot2::element_grob()`. What is italic is a pattern in an attribute of the element.

- **Order of the classes.** `"element_text"`, `"lavdiag_text"`, `"ggplot2::element_text"`, ... ggplot2
  4.0 merges a user's `element_text()` only into an element whose first class it inherits from, and it
  has a method of `element_grob()` for `"ggplot2::element_text"`, but not for `"element_text"`. With our
  class first, `theme(plot.caption = element_text(size = 12))` is an error; behind
  `"ggplot2::element_text"`, our method is never called. If the element is replaced (also by
  `theme_bw()`), or if ggplot2 has a method for the first class (versions before 4.0), the caption is
  drawn as ordinary text.
- **Static plots.** ggplot2 makes the grob; only its text is replaced by the parts of each line
  (`makeContent.lavdiag_text_parts()`). Position and height are therefore those of ggplot2. Nothing is
  replaced if the pattern does not match. The parts of rotated text are placed as if it were horizontal and then turned
  around its reference point. The pattern is `.caption_italic`: a p before a relation sign or in "p-value".
- **Other texts.** `.plot_add_italics()` uses the same element for the *p* above the panels of `item_fit_plot()` and
  `person_fit_plot()`, and in the latter also for the *p* in the row labels and in the titles of the axes and for the *SD* in
  titles. ggplot2 4.0 keeps our class if either the drawn element or its parent has it, so both get it (`strip.text.x` and
  `strip.text`), and a change of one of them does not make the letters upright. The parent of `legend.title` is `title`,
  which other texts share, so there a change does.
- **Interactive plots.** The glossary is an attribute of the element. `.caption_columns()` wraps both
  columns for a width, with text sizes measured on the current device, and gives the caption the share
  of the width that makes the row lowest. A line break of the caption after a comma, inside of a
  sentence, counts as a space there. `heightDetails.lavdiag_caption_columns()` calls it when grid
  computes the layout of the plot: the viewport is then that of the whole plot, so the width of the row
  is known (minus the margins of the plot). `makeContent.lavdiag_caption_columns()` calls it again with
  the width of the row when it is drawn.
- **Theme of the session.** If `ggplot2::theme_get()` has `element_blank()` or an element of another
  package as `plot.caption`, the caption is left to it, without italics and glossary.

## Tests of equality constraints

`constraint_tests()` returns a plain tibble with one row per set of equal parameters: `lhs`, `op`,
`rhs`, `groups` (multi-group models only), `x2`, `df`, `p_value`, `p_adjusted`, `est` and the list
column `epv`, ordered by p-value, `NA` last (`dev/decisions.md`, entry 61). With `free`, one row per
release: `release` replaces `lhs`, `op` and `rhs`, and `est` is a list column with the names of `epv`.
`groups` then lists the groups in which parameters are released.
`refit = TRUE` appends `x2_refit`, `p_refit`, `p_refit_adjusted` and the list column `est_refit`; it
changes neither the other columns nor the order of the rows (entry 67).

- **Constraints.** `.ct_constraints()` takes the rows `==` of the parameter table and their
  derivatives from `lavInspect(fit, "con.jac")`. This matrix also has rows for bounds, so only its
  `ceq.idx` is used. Fits with `ceq.simple = TRUE` and only simple equalities have no rows `==`; there
  the constraints are rebuilt from repeated numbers in `free`, in the order of `lavTestScore()`.
- **Sets.** A simple equality names one free parameter on each side (by plabel or label). The sets are
  the connected components of the parameters that such equalities link. All other constraints
  stay in place and are counted in one warning.
- **Test.** `lavTestScore(fit, release = <all constraints of the set>, univariate = FALSE, epc = TRUE)`,
  once per set. `x2` is `score.scaled` if lavaan returns it and `score` otherwise. The p-value is computed
  with `lower.tail = FALSE`.
- **Repeated constraints.** With `effect.coding`, lavaan 0.7-4 holds the equalities of intercepts twice.
  It counts both as degrees of freedom. `score` is right, but `score.scaled` = `score` * df / trace is
  too large by the factor (released rows) / (parameters - 1), which `.ct_scores()` takes out.
- **Checks.** `.ct_released()` computes, for the constraints that stay in place, their rank, the number
  of free directions without information and the unscaled statistic, all after scaling to a unit
  diagonal. From this follows for a set:
  - rank falls by less than `df`: other constraints imply the equality, no test;
  - more directions without information than in the fitted model: not identified, no test;
  - `score` of lavaan differs from the own value: no test. `lavTestScore()` inverts the
    unscaled information, and if `solve()` fails it uses `MASS::ginv()`, which drops small singular values
    without a warning. This happens if the scales of the variables differ very much.

  With all constraints in place, the statistic has to be zero. It is not if an estimate is at a
  bound. `lavTestScore()` would then add the same amount to every test, so the function stops.
- **No chi-square distribution.** `.score_not_chisq()` is shared with `modification_indices()`. `epv` stays.
- **Releases.** `.ct_release()` describes the release of some members of a set, and this is the only
  representation: `rows` and `con` (all members and constraints of the set), `released`, `out` (members that
  leave the others), `stay` and `lost` (equalities of two members that stay and that are released) and
  `df`. With k of n members released, `df` is min(k, n - 1): if all are released, the first one is not in
  `out`. Without `free`, `.ct_sets()` releases whole sets. `.ct_check_free()` brings a vector, list or data
  frame into one table, and `.ct_releases()` joins the releases of all sets that one release touches.
- **Constraints in another form.** lavaan ties all members of a set to the first one, so no row can be dropped
  to release the first one alone. If a set keeps equal members, `.ct_rewritten()` gives `lavTestScore()` the
  same fit with an equivalent matrix of constraints: the other constraints, `stay`, `lost`. It
  replaces `Model@ceq.JAC` and the rows `==` in `ParTable`, which are all that `lavTestScore()` of lavaan 0.7-4
  reads about the constraints. Estimates, scores, information and options do not depend on their form,
  so nothing is fitted or bootstrapped again. This works in the same way for `ceq.simple = TRUE` and for
  repeated constraints.
- **Refit.** `.ct_refit()` calls `lavaan::lavaan()` with the parameter table of the fit (`slot_par_table`), its
  options, data, sample statistics, cache and saturated model. `.ct_released_table()` changes the table:
  - the rows `==` of the sets are replaced by the equalities `stay`; with `ceq.simple = TRUE` the parameters
    `out` get own numbers in `free`, and the numbers are 1, 2, ... again in the order of the rows;
  - a label stays with the first parameter that has it. lavaan makes no equalities from the labels of a
    parameter table, but it needs the label for constraints such as `b == 2*a`, where it means the
    first parameter, as in the score test;
  - `est` stays, because lavaan 0.7-4 takes starting values from it (a column `start` is ignored).

  Standard errors, the baseline model and the Bollen-Stine bootstrap are switched off (`.ct_refit_options()`).
  The difference in degrees of freedom has to be `df` of the row, otherwise the refit counts as failed.
  Rows with the status `"implied"` or `"unidentified"` are not refitted, `"inaccurate"` ones are.
- **Difference test.** `.cf_lrt()` returns the scaled test if the fit has one. ULS and DWLS fits without a
  scaled test have only `est_refit`. This can differ from the score test, which is also scaled for robust
  standard errors. For PML, `lavTestLRT()` estimates the degrees of freedom; `p_refit` is lavaan's p-value.
- Warnings and notes of lavaan are passed on once, not once per set (`.ct_warn_once()`); those of the
  refits with the names of the releases.
- Not supported, with an error: `sam()` (as in lavaan), inequality constraints (as in lavaan) and `efa()`
  blocks, whose rotation constraints `lavTestScore()` leaves out.

`constraint_plot()` (entry 68) draws this table. `constraint_tests()` returns the element `table` of
`.ct_tests()`; the plot also uses the others, which the table does not contain: the members of the sets with
their parameter, group and set, whether they stay equal, the parameters asked for in `free`, whether the user
named the release, the degrees of freedom of the difference tests, and whether the statistics are scaled.

- **Test.** `.ct_plot_test()` takes the columns of the score test, or with `refit = TRUE` those of the
  difference test. If the degrees of freedom differ between any rows of the table, the statistics are converted
  to 1 df through the logarithm of the p-value, so p-values below the smallest number do not become
  zero. For PML the degrees of freedom are those that lavaan estimates (`df_refit`), so the values belong to
  `p_refit`. The rows are ordered by the converted value, which is the order of the p-values without ties at
  zero. Significance and critical value use `alpha`; `level` only sets its default, because the plot has no
  intervals.
- **Expected values.** `.ct_plot_epv()` has one row per member of a set and one position per release and
  set, because every set has its own common estimate. Points of a set are dodged in the order of the
  members. Sets with different parameters get a name at each point (ggrepel, with a fixed seed).
- **Colours.** `.ct_colours` belong to the kinds of parameters (`.ct_kinds`) or to the groups in the order of the
  model, so a colour does not depend on the rows shown. From nine groups on, the viridis scale of ggplot2.
- **Labels.** Sets are named as in `modification_plot()`, releases as in the column `release`. Short names are
  applied to the parameters before the names are built, so names given by the user do not change.

## Reference for the largest residual correlations

`resid_reference()` (with `plot = "hopper"`, its default) and
`hopper_plot(reference = )` compare the ordered absolute Bentler residual
correlations with their distribution under a correct model. Both call
`.hopper_reference()`, so they agree exactly for the same `seed`. With
`plot = "qq"`, `resid_reference()` returns the reference of the next section
instead. The simulations behind the design are in
`dev/simulations/hopper-reference/` and `dev/simulations/hopper-power/` (`README.md` there).

1. **Covariance matrix.** Under a correct model the residuals are asymptotically
   N(0, V) with V = D Q Γ Q' D / n, Q = I - Δ(Δ'WΔ)⁻¹Δ'W and D the scaling of
   the Bentler type (Maydeu-Olivares & Shi, 2017, Eq. 6 and 8, p. 25).
   `.resid_cor_acov()` builds a factor B with V = B B' from `lavaan::lavTech()`.
   - `"robust"` (`gamma = "data"`): Γ estimated from the data. For ML, W is the
     information matrix of the saturated model at the fitted model, of the type
     chosen by `information`: `"expected"` (the default for every fit) or
     `"observed"`, whatever type the fit uses (lavaan: observed for MLR and
     `missing = "ml"`, otherwise expected). For the least-squares estimators W is
     the weight matrix of the fit function and `information` has no effect. Γ does
     not depend on `information`: for FIML it is always the sandwich estimator with
     the observed information, `lavTech(fit, "gamma")`.
   - `"normal"` (`gamma = "model"`): W is the expected information and Γ = W⁻¹;
     `information = "observed"` is an error. The inverse of the observed
     information is indefinite for some poorly fitting models, and it made the
     reference too wide in `information_study.R`. `"normal"` therefore differs from
     `lavResiduals(h1_acov = "structured")` for MLR and FIML fits.

   The observed information also depends on the sample moments, which made the
   variances too large in simulations (`dev/decisions.md`, entry 26). With missing
   values the expected information assumes that they are missing completely at
   random (Savalei & Rosseel, 2022, Eq. 8-11, p. 166, and p. 168).
   `.resid_ref_observed()`, which all engines use, then gives one warning per call
   with the class `lavdiag_mcar_warning`, for both references. "Missing values"
   means `missing = "ml"` or `"ml.x"` and a coverage below 1
   (`.resid_ref_incomplete()`).

   `information` changes neither the residuals nor the standard errors and
   z-statistics of `resid_cor()`, which are lavaan's.

   `.resid_acov_check()` compares standard errors with those of
   `lavaan::lavResiduals()` at run time. lavaan reports them only for the type of
   information that the fit uses. If the reference uses the other type, the guard
   computes the comparable matrix as well, only for this comparison (for ML with
   standard errors that are not robust: `gamma = "model"` with the information of
   the fit). That verifies everything the combinations share. The matrix W itself is
   then compared with lavaan only in the tests. For FIML fits with robust standard
   errors and `information = "expected"`, lavaan also takes the expected information in
   Γ, so that its standard errors differ from ours; the tests verify Q with lavaan's Γ
   in place of ours, and such fits are rejected. The documentation of the guard lists
   all combinations.
2. **Curves.** `.resid_reference_curves()` draws B z `n_draws` times (default 10000 in all
   functions with a reference, `dev/decisions.md`, entry 31), takes absolute values and
   orders them within each group. The model is not refitted. Draws of several
   groups are joint, because equality constraints make their residuals
   dependent.
3. **Limits.** `median` and `pointwise` are quantiles of the simulated values at
   each rank. `simultaneous` and `p_value` come from a one-sided global envelope
   test with the extreme rank length ordering over all ranks of all groups
   (Myllymäki & Mrkvička, 2024, Definition 2.1 and Appendix A.2).
   `check_envelope_get.R` in the simulation directory compares
   `.global_envelope()` with the GET package. `p_largest` is the same test with the first rank
   of every group only, on the same curves, so it equals `p_value` of a call with `n_max = 1` and the
   same `seed` (`dev/decisions.md`, entry 66). The simultaneous limit agrees with `p_value`, not with
   `p_largest`. `.hopper_plot_caption()` shows both.
4. **Unavailable references** (`dev/decisions.md`, entry 32; also for `resid_qq()`). The
   checks of a reference (`.resid_ref_observed()` and, for the Q-Q plot,
   `.resid_qq_prepare()`) give only the reason in their errors. The engines catch such an
   error and call `.resid_ref_unavailable()`, which tries the other combinations of
   `reference` and `information` (`.resid_ref_combinations()`: first the same reference
   with the other information, then the other reference with the requested and with the
   other information). `"normal"` with `"observed"` never exists.
   - If one works, the error is the reason plus one sentence with the complete call, e.g.
     ``Use `hopper_plot(fit, reference = "robust", information = "observed")`.`` The
     argument `fun` of both engines is the name of the exported function. The call must
     return what the user asked for, so that for `resid_reference(plot = "qq")` it ends
     with `plot = "qq"`; the Q-Q engine passes `plot = "qq"` to
     `.resid_ref_unavailable()` for this purpose.
   - If none works, the error has no advice. It gives the reason once if it is the same
     for all combinations (numbers in it may differ), otherwise for each reference or
     combination (`.resid_ref_no_reference()`). Errors that concern one reference only
     carry the sentence for this list in the field `clause`.
   - "Works" means that everything that depends on the fit runs without an error, except
     that a candidate is not compared with lavaan (entry 34): `compare = FALSE` leaves out
     step 2 of `.resid_acov_check()`, `.resid_acov_check_se()`. For the Q-Q plot, "works"
     includes the envelope with a few draws, which fails if the points of a group vary
     together. The requested reference always gets the complete check.
   - Exception: if the request itself failed in this comparison (an error of the class
     `lavdiag_comparison_error`), the candidates are compared as well. They would most
     likely fail in the same way, e.g. for variables in very different units.
   - What is not covered: a request that fails before the comparison can get the advice to
     use a reference that then fails in it. Known example: `reference = "normal",
     information = "observed"` for a model with one indicator in units 100000 times larger
     (`test-resid_reference_advice.R`); with MLR also `reference = "normal"` in the Q-Q
     plot. For the hopper table, the advice would also fail if lavaan had no standard errors
     for the residuals of a fit that `.resid_reference_supported()` accepts; no such fit is
     known.
   - Nothing is tried if the requested reference works. Otherwise an error takes as long as
     what is needed to know which reference works. For the hopper table this is V and the
     residuals; without standard errors, lavaan returns the residuals almost at once. The Q-Q
     plot also needs the standard errors of lavaan; its errors take longer. The table with
     them is computed at most once, and the search uses it if the request has already needed it
     (`.resid_ref_table()`). Times: `dev/simulations/reference-timing/`.

   Reasons that concern every reference come before those that concern one:
   `.resid_reference_supported()` checks the degrees of freedom before Gamma. New checks
   must give the reason only. The MCAR warning still names the arguments to compare with;
   it does not check them.

`hopper_plot()` also needs the p-values of `resid_cor()` for its points. It creates the table of
residuals (`.resid_ref_table()`) itself and passes it to `.hopper_reference()`, so that
`lavaan::lavResiduals()` computes it only once. `.hopper_plot_data()` matches the two by group and pair:
the residuals are those of the reference (zero without sampling variance), the p-values those of
`resid_cor()`.

In the plot the pairs are placed by `rank` within the group, never by row order
or by `abs_cor`, which can have ties. A ribbon needs two positions, so a panel
with a single rank gets a bar and a dashed segment instead.

Limitations: the band is conservative for non-normal continuous data,
increasingly so in larger models; power against a single local misfit is low in
large models; `"normal"` rejects most correct models when the data have heavy
tails; both p-values miss an omitted factor in a large model, which the standardized
residuals and the chi-square test find; N below 200 and multi-group models were not
simulated, and `n_max` only with 1, 5 and 15. With the expected information, i.e. by default and for
`"normal"`, the
function stops for FIML fits with uncorrelated factors of three indicators: the
residuals within a factor then have no asymptotic variance, but unlike with
complete data they are not zero. The error recommends the call with
`information = "observed"`.
Unsupported models are errors (`.resid_reference_supported()`).

## Reference for the residual Q-Q plot

`resid_qq(reference = )` compares the ordered z-statistics of all Bentler residual
correlations with their distribution under a correct model. The covariance matrix V,
the supported models, the run-time check and the MCAR warning are those of the previous
section (`.resid_ref_observed()`). `resid_reference(plot = "qq")` returns the same
numbers as a table: both call `.resid_qq_reference()`. The simulations behind the design
are in `dev/simulations/resid-qq-envelope/`, the decisions in `dev/decisions.md`, entries
27-33.

1. **Displayed statistic** (`.resid_qq_prepare()`). The points are the z-statistics of
   `resid_cor()`, or `cor / se` without them. Pairs without sampling variance are shown
   at exactly zero, pairs without a finite z are left out.
2. **Simulated statistic** (`.resid_qq_curves()`). Draws from N(0, V) are divided by the
   standard errors that lavaan displays (`"robust"`) or by those of the reference
   (`"normal"`), except where the absolute residual correlation is below 1e-04, which
   lavaan does not divide either. They are ordered within each group. For ML with
   standard errors that are not robust and heavy-tailed data, the simulated values have
   a variance above 1, like the displayed ones, and the band is steeper than the
   diagonal.
3. **`"normal"` is an error** for ML fits whose z-statistics do not match it. It remains for
   plain ML fits of complete data or of a covariance matrix with standard errors from the
   expected information. `.resid_qq_no_normal()` returns the reason for the error, or
   `NULL`:
   - standard errors from the data (`.resid_ref_data_default()`: MLR, MLM, MLMV, robust
     `se`);
   - missing values and full-information ML (`.resid_ref_incomplete()`), whatever
     information the fit uses. The MCAR warning therefore comes from `"robust"` only;
   - standard errors from the observed information: `information = "observed"`, or
     `missing = "ml"` or `"ml.x"` without a missing value. The first element of the option
     `information` decides; `observed.information` has no effect on the standard errors of
     the residuals.

   `.resid_qq_prepare()` turns the reason into the error. If a check of
   `.resid_reference_supported()` that concerns every reference rejects the fit too (e.g.
   bootstrap standard errors, zero degrees of freedom), the user gets that reason instead.
   The rule is not in the shared helpers, because `hopper_plot()` and
   `resid_reference(plot = "hopper")` accept these fits. What the user can do instead is
   added as described in point 4 of the previous section: usually `"robust"`. A model
   fitted to a covariance matrix with `information = "observed"` has no reference at all:
   `"robust"` needs the raw data, and both errors say so.
4. **Test** (`.resid_qq_envelope()`). Every curve, observed or simulated, has its mean over
   all points of the group subtracted. The lowest and the highest k = ceiling(0.10 m) of
   the m points of each group (`.resid_qq_tail_share`) are then compared for all groups
   together with a two-sided global envelope test. This is the statistic `ctail10` of
   the study. Positions whose centred simulated values do not vary (root mean square
   below `.resid_qq_no_variation`) are left out; if none is left, the function stops.
5. **Display.** The limits and the median of the centred curves are shifted by the
   observed mean of the group. A point lies outside the limits if and only if the test
   rejects.

`.resid_qq_reference()` returns a tibble with one row per displayed point, groups in the
order of the fit and `z` increasing within a group:

| Column | Contents |
|---|---|
| `group`, `pair` | as in `resid_cor()`; `group` is `"1"` for a single group |
| `z`, `expected` | coordinates of the point |
| `median` | median of the simulated values, for all points |
| `tail` | `"lower"`, `"upper"`, or `NA` for points that are not compared |
| `lower`, `upper` | limits; `NA` where `tail` is |
| `p_value` | of the joint test, the same in all rows |

`resid_reference(plot = "qq")` returns these columns in this order, without `group` for a
single group.

The plot draws one ribbon per value of `tail` in each panel, so that nothing connects the
two tails. A tail with a single point (up to ten points in the group) gets a bar. With and without a
band, `resid_qq()` makes `group` a factor in the order of the model before it draws, so that all layers
have the same order of panels; the tables stay as they are. `resid_qq()` creates the table of
residuals (`.resid_ref_table()`) and passes it to `.resid_qq_reference()`, because the tooltips of the
interactive version need it too (see "Interactive plots").

Limitations: conservative for heavy-tailed continuous data, most of all with 30
indicators; low power against a single local misfit, lower than that of the
`hopper_plot()` test in most settings; multi-group models and N below 200 were not
simulated.

## Path diagrams (`plot_cfa()`)

`plot_cfa()` only passes its arguments on to `.plot_cfa()`, and says whether the user gave `layout` and
`direction` (`missing()` does not see this through a second function if the argument has a default).
`plot_cfa_mi()` calls `.plot_cfa()` too, with the additional lines in `mi`; see "Modification indices
in the diagram" below.

1. `.plot_cfa()` builds the nodes and edges of all groups from `parameter_estimates()`. Each group has
   only the variables of its own model (`.group_variables()`, from the parameter table). It adds hidden
   edges between neighboring items of a factor. They only influence the layout `"auto"`. The tooltips of
   all edges and attached nodes come from `.estimate_title()`, which leaves out what a parameter does
   not have (SE, interval, test); hidden edges have no tooltip. `.complete_estimates()` adds the columns
   that lavaan leaves out with `se = "none"`, as `NA`, so the rest of the code can rely on them. Arrows
   go from `from` to `to`, so `from` is the left side of `=~` and `~~` but the right side of `~` (the
   predictor) and of `<~` (the indicator of a composite).
   The width and opacity come from the square of the displayed estimate, on one scale for all lines and
   groups (`.rescale()`). `scale_lines` replaces them by constants afterwards, so one kind of lines does not
   change the others.
   Label, shape, size and font of the variables come from `.variable_looks()`; see "Look of the nodes" below.
2. The default of `layout` is `"tree"`. If the user does not give it and the model has no latent
   variables, `plot_cfa()` uses `"auto"`. `.compute_layout()` (`compute_xy.R`) returns one table for all panels, computed from the edges of
   all groups (`.union_edges()`; the same as those of the first group if the groups have the same
   structure). Columns: `id`, `x`, `y`, `level` (row of the tree, 0 = items; `NA` in the other
   layouts), `side_x`, `side_y`, the unit vector to the free side of the variable: away from the
   loadings in the tree, away from the center of the graph elsewhere, and `turned`; `latent`, `shape`,
   `half_x`, `half_y`, `drawn_x`, `beyond` and `beyond_residual` are about the size of the nodes. Only `x` and `y` go to
   the widget. The y axis of vis.js points down.
   - `"auto"`: `.compute_xy()`, i.e. `igraph::layout_nicely()` with a fixed seed inside
     `withr::with_seed()`, which restores the random numbers of the user. Its unit is 125.
   - `"tree"`: `.layout_tree()`. `.tree_levels()` gives the rows (longest path along `=~`; observed
     variables without a loading on top). Within a row, `.spread()` moves the variables as little as
     possible (least squares) from the middle of their indicators to the minimum distance. The tree
     is computed as positions along and across the rows; `direction` only maps them to x and y. In
     `"right"` and `"left"` the boxes of a row are closer, unless arcs within the row or loops with an interval need
     room. All middles are at multiples of 25, the usual grid (entry 110): `.on_grid()` rounds distances up, those within a
     row to 50, so that the middle of two neighbors is on the grid too, and `.spread()` rounds the places. Symmetric rows stay
     symmetric. In `.place_parts()`, parts straight beside or below their variable are on the grid as well, and the parts of a
     column start at its widest drawn box (`reach_x`).
     Composites (`<~`) are in the row of the first-order factors if they have no `=~`, at its end and
     with as much space as their indicators need in the top row. They have nothing below them, so
     their free side is that of the items (`turned`).
   - `"circle"`: `.layout_circle()`. A data frame is checked by `.check_layout_table()`.
3. `.set_curvature()` (`plot_cfa_helpers.R`) sets the arcs from the layout and `curvature`. It replaces
   the column `smooth` of the edges by `smooth.enabled`, `smooth.type` and `smooth.roundness`, which
   vis.js reads per edge. Outside the tree and without `curvature` it returns the edges unchanged, so
   the widget keeps its earlier settings. An arc between a `turned` composite and a factor takes the
   free side of the factor, so that it does not cross the loadings. In trees to the right or left, `.side_bends()` gives
   the default curvature of arcs that end at the sides of boxes; see "Ends of the lines".
4. `covariances = FALSE` drops the covariances only after step 3, so the positions, and the widths
   from `.rescale()`, do not depend on it. The column `color.color` (`colors`, by the sign of the
   estimate) is added after step 5, and only if one of the two colors is not black.
5. `.diagram_parts()` (`plot_cfa_attached.R`) lists the variances and intercepts to be drawn as
   "parts": `loop`, `residual` or `intercept`, one row per group. `<~` does not make a variable
   endogenous: a composite is an exact weighted sum, and its `~~` is a variance unless it is also the
   outcome of a regression. `.named_variances()` has this rule, also for the tooltips of the variables (*Var* or
   *Resid. Var*). Intercepts fixed to 0 are found in
   the parameter table (`.zero_intercepts()`). `.label_parts()` (`plot_cfa_text.R`) adds from `value_place` and
   `part_labels` whether the value is on the line (`on_line`) and what is in the node (`text`; by default the value of a
   residual and `"1"` for an intercept). The tree makes room for the parts in step 2; the other
   layouts do not depend on them. `.add_parts()` adds them to the nodes and edges:
   - `.place_parts()` searches the places within 90 degrees around the free side of the variable, away
     from edges, labels and other nodes, the same in all groups. It runs twice if there are
     covariances of residuals: they are obstacles too, but only once the residuals have their places.
     Where arcs end at the side of a box (`arc_ends`, in `plot_cfa_mi()` also those of the indices, `.mi_arc_ends()`), the
     loop is in the middle above or below the box, and other arrows keep 12 units from the middle of the side. This is
     the only way in which the indices change something of the model.
   - With values on the arrows of residuals, a variable can have two of them next to each other. `.place_parts()` then
     also compares the rectangles of all values, nodes and arrows (`crowded()`, `clash()`, `overlap_of()`), and tries longer
     arrows for the residuals. In the tree, `place_row()` gives all variables of a row with the same kinds of parts one
     pattern, a pair of numbers of the same candidates: first as few variables as possible that it makes overlap
     something, then the lowest sum of the costs. Overlaps between two variables of the row depend only on their
     distance, so they are computed once per distance (`between()`). Variables that cannot have the pattern get their own places last
     (`place_one()` with `like`). If arcs move to the residuals, the second run keeps the variances and looks for
     a common pattern of the intercepts. `.layout_tree()` gives the items more distance (`.value_half()` is the size of the values) and the
     rows too. Without them, nothing of this runs, so the default places are those from before.
   - The line of a residual has a missing `label` if its value is in the node, and so has that of an intercept. Everything
     about values goes by this: `.value_op()` turns `"residual"` into `"~~"` for stars and intervals, `with_value` in
     `.plot_cfa()` are the shapes of nodes with values for the texts below the diagram.
   - Residual covariances get the ids of the residual nodes as ends. Their curvature is set again for
     the new ends; component and row are still those of the variables.
   - `.loop_angle()` avoids angles at which vis.js draws the arrowheads of a loop in the wrong place.
   - New edges have the `op` `"~~"` (loops, `from` equals `to`), `"residual"` or `"~1"` and a constant
     width. They are added after `.rescale()`.
   - Attached nodes have ids that no variable has (`.part_ids()`) and the column `attached_to` with the
     name of their variable.

   With `stars` or `ci`, `.extend_values()` then adds them to `label` of the edges of the selected operators.
   `.check_ops()` turns both arguments into operators, and `.shown_extras()` decides for each estimate; the text
   below the diagram and the room for loops and intercepts (`.has_wide_parts()`) follow it.
   `.has_inference()` says which estimates have a test and an interval; a fixed parameter has neither (its
   standard error is 0 or missing). The interval is a second line of the value, which has consequences:
   - `.place_parts(wide = TRUE)` puts the values of intercepts further out, because the values of a loop and an
     intercept do not fit beside each other.
   - The column `font.strokeWidth` makes the white border of the text smaller, which would cover the line above.
   - The value of a loop moves out until neither its variable nor the arrowheads hide it
     (`drawLoopValue()` in `.js_edit_edges()`), and `.js_fit_arcs()` leaves more room.

   `value_size` adds the column `font.size` to all edges, only if it is not 14, the size of vis.js. The border of
   the text, the places of `.place_parts()`, the values of loops and the room in `.js_fit_arcs()` follow it. The
   distances between the variables do not. vis.js draws text paler below 5 pixels on the screen and not at all
   below 4 (`scaling.label.drawThreshold`).

   `.extras_caption()` is the text below the diagram: `.js_caption()` shows it, an `onRender()` call after the
   tabs that exists only with such a text. In `plot_cfa_mi()` it is part of the caption of the indices.
6. `.vis_network()` draws one panel.
   - vis.js sizes a circle by its label. The latent variables have the column `widthConstraint.minimum`
     instead, so that all have the same diameter (`.node_defaults`). `.label_font()` chooses a font size with
     which the label stays inside, from a table of character widths; a wider text would enlarge the circle.
     With `node_labels` or `node_style`, the columns `width` and `height` replace this column.
   - With the columns of step 3 or with loops, `.js_fit_arcs()` extends `fit()` of the network: vis.js
     fits the view to the nodes and would cut off arcs and loops outside them.
   - `.js_resize()` extends `fit()` too, for a change of the size: visNetwork calls `fit()` before vis.js
     knows the new size of its canvas, so vis.js moved the centered view once more. `fit()` now updates the
     size first and keeps a view that the user has zoomed or moved, or repeats the view of the button *Center*
     (`net.lavDiagCenter()`). It is set before the first
     drawing, because `.js_fit_arcs()` uses its `net.lavDiagKeepView()`. The tests cannot check the effect;
     compare a resized diagram with one loaded at the same size in a browser, after the size has settled.
   - With attached nodes, `.js_drag_attached()` moves them together with their variable. The handlers
     read `attached_to` and the positions at the start of every drag and keep nothing in between, so the
     nodes of the network may change between two drags. The tests cannot check this; it needs real
     mouse input in a browser.
   - `.js_edge_tooltips()` decides which edge gets the tooltip: the one whose label is under the pointer,
     otherwise the nearest line as drawn. Nodes come first, circles and ellipses only where they are drawn: it
     replaces `isOverlappingWith()` of these nodes, which clicks and drags use too. It is an `htmlwidgets::onRender()` call, not part of the data of
     the widget. It replaces `_checkShowPopup()` and `_checkHidePopup()` of the `interactionHandler` of
     this one network, never the prototypes of vis.js, so other networks on the page stay as they are.
     It also lets the mouse pass through the box of the tooltip. The effect needs a browser too.
   - `.js_edit_edges()` (`plot_cfa_edit.R`), a second `onRender()` call, lets the user drag values,
     lines, ends of lines and loops. It replaces the entries of `body.eventListeners` of this network and passes on
     everything that does not start on an edge. `net.lavDiagEdgeAt()` and `net.lavDiagNodeAt()` of
     `.js_edge_tooltips()` say what is under the pointer.
     - Curvature and angle are written to the data of the edge, in the form of `.set_curvature()` and
       `.add_parts()`. The position of the value has no option in vis.js, which always takes
       `getPoint(0.5)`; `drawLabel()` of each edge runs with another point. Its position is a share of
       the visible line (`visibleOf()`): `getPoint()` runs from the center of a node, or from the base
       of an arrowhead, so its middle is not that of the line that can be seen. `getArrowData()` of
       every `edgeType` is wrapped to know where the arrowheads end. The value is drawn after the
       arrowheads of its edge (`drawArrows()`), which would cover it on very short lines, unless it
       would cover a node: vis.js draws the arrowheads after the nodes.
     - `net.lavDiagEdits` keeps the edits by variables and operator, because the tabs replace the edges:
       `smooth`, `skew`, `label` (0 to 1 along the visible line), `angle` (radians),
       `from_angle` and `to_angle` (degrees). `net.lavDiagEdited()` applies them to the data of an edge, except
       `label` and the last two, which are read while drawing. The same objects have the changes of color, width
       and value; see "Look of single elements" below.
     - The curves `curvedCW` and `curvedCCW` of vis.js lean to one end, because their control point is
       turned around the start of the line. `net.lavDiagVia()` puts it above the middle at the same
       height, moved along the line by `skew`. It replaces `_getViaCoordinates()` of the `edgeType` of
       every edge, also without edits. vis.js makes a new `edgeType` when a straight line becomes a
       curve, so this is repeated before every drawing. `.edge_points()` has the same formula in R.
     - Curvature and skew have no limits. `heightOf()` and `.bend_height()` give the height of the control point
       as a share of the distance, `bendFor()` and `.bend_for()` are the inverse: from -1 to 1 the formula of
       vis.js, beyond it the curvature itself. Curves with a curvature above 1 or a skew above 0.5 are
       "strong" (`net.lavDiagIsStrong()`). They can cross their own variable, so `correctArrow()` searches
       the border from the end of the curve and measures the arrowhead along the curve, and
       `.js_fit_arcs()` includes the whole curve, not only its middle. All other curves are drawn and fitted
       exactly as before these limits were removed.
     - Ends of lines at a fixed place on the border: see "Ends of the lines" below.
     - Loops get their angle from the table `.loop_angles()`, which is only in widgets with loops,
       because `.loop_angle()` cannot be called in the browser.
   - `.js_edit_nodes()` (`plot_cfa_nodes.R`), a third `onRender()` call, draws the frame of the drawing
     area, the outlines of nodes that were selected with Shift, and the grid (`net.lavDiagGrid`,
     switched by the button of `.js_export()`). It wraps the listeners that `.js_edit_edges()` left, so
     the order of the calls matters. For the grid, it passes on the event with the pointer at the
     place that belongs to the snapped node; vis.js and `.js_drag_attached()` then move everything by
     the same way. Lines, their ends and values snap in `move()` of `.js_edit_edges()` (`bendToGrid()`, `shareOnGrid()`,
     `angleAt()` with the distance of the grid, `net.lavDiagGridStep`). They have the same form in `net.lavDiagEdits` as without the
     grid; its three decimals keep them within 1 unit of it. The grid and the outlines are left out while `net.lavDiagSaving` is set.
     The units are the argument `grid`, in the data of `.js_edit_edges()`. Thin lines less than 5 pixels apart are left out, and of
     the dark ones as many as needed. The stops without the grid are 5 or 6 pixels wide at any step, so with a
     small step they win close to them.
   - `.js_resize()`, `.js_node_sizes()`, `.js_fit_arcs()`, `.js_drag_attached()`, `.js_edge_tooltips()`, `.js_edit_edges()`,
     `.js_edit_nodes()` and `.js_svg()` use internals of vis.js 9.1.0 (`body.nodes`, `body.edges`, `body.eventListeners`,
     `body.view`, `canvas`, `renderer`, `edgeType`, `labelModule`, `drawLabel`, `_getViaCoordinates`, `getArrowData`, `fromPoint`, `getFormattingValues`, `popupTimer`, `interactionHandler`, `selectionHandler`). Check them when visNetwork moves to another version.
   - A list given as `layout` (`plot_cfa_export.R`) is a layout plus edits. `.check_layout_list()` checks
     its form, `.match_layout()` finds its names in the parameter table. Steps 2 to 5 run for its
     `type`; only then `.move_nodes()` moves the nodes, so that arcs and default places are those of
     the diagram that was edited. The edits of the edges go to `.js_edit_edges()` as data and are
     applied in the browser, so the edges in the widget keep their defaults and a double click
     restores them. The same holds for the looks of nodes (`.override_data()`).
   - The last `onRender()` calls are `.js_svg()`, `.js_center()` and, unless `export = FALSE`, `.js_export()`. Each
     needs what the one before it adds. `.js_export()` puts its buttons into the bar of `.js_center()`. It writes such
     a list as R code from `net.lavDiagEdits`, `net.lavDiagLooks` and the current positions: all variables, and attached
     nodes only if they are not at their default place (`net.lavDiagHome`) or have a look of their own. The names are
     those of lavaan syntax (`net.lavDiagName()`); `.match_layout()` and `code()` in `.js_export()` must agree on them
     and on the sign of the curvature.
   - `.js_center()` (`plot_cfa_center.R`) adds the bar of buttons with the button *Center*. The bar is at the end of the
     row of the controls of `.js_mi()`, in one row with the tabs, or beside the heading, so it never covers the
     canvas. *Center* fits the view to `net.lavDiagExtent()`, the rectangle around the drawing of `.js_svg()`. It is the
     true size of what is shown (only the group and the lines that are visible), while `.js_fit_arcs()` estimates
     the size of all groups and views. The first view after loading is still that of `.js_fit_arcs()`.
   - `.js_svg()` (`plot_cfa_svg.R`) is in every diagram. It adds `net.lavDiagSVG()`, which returns the
     diagram as SVG, and `net.lavDiagExtent()`. It replaces `canvas.getContext()` for one call of `renderer._redraw()` by an
     object that has the methods of a canvas context and writes SVG elements. The scale is 1 during
     this call, and `canvas.DOMtoCanvas()` is replaced too, because vis.js leaves out nodes outside
     the visible part. `net.lavDiagSaving` turns off the highlighting of `.js_edit_edges()`. A new
     shape or style of nodes or edges can need methods that the object does not have.
7. With `groups = "tabs"`, `.vis_tabs()` (`plot_cfa_tabs.R`) makes one widget instead. It contains the
   nodes of all groups; those that the shown group does not have are hidden. The nodes and edges of
   every group are the data of an `htmlwidgets::onRender()` call (`.js_tabs()`):
   - Changing the group replaces all edges, and updates the nodes with the columns of the new group and
     their current positions. There is only one position per node, also for hidden ones, which
     therefore move along with their variable.
   - vis.js cuts the decimals of positions in the data, so the exact positions are set again after the
     update.
   - `.js_fit_arcs()` gets the edges of all groups through `net.lavDiagGroups` and fits the view to all
     of them.
   - Before a change, `net.lavDiagCalm()` (`.js_edit_nodes()`) ends the highlighting of a clicked node with `myclick()` of
     visNetwork. The highlighting keeps changed colors and labels in the data, which would otherwise mix with the new
     group.

### Places of the values

`plot_cfa_values.R`, entry 93. The default place of a value is the middle of the visible line, or `label_at`.
`.js_value_places()`, part of `.js_edit_edges()`, gives values that overlap another place on their line
(`edge.lavDiagShare`). `labelAt()` takes the place from the user first (`net.lavDiagEdits`), then this one, then the
default.

- **When.** `placeValues()` runs before a drawing if `isStale` is set: after every change of the data of nodes or edges
  (controls, groups, edits) and at the end of a drag, never during one. While a node is clicked, visNetwork removes
  the values of other lines from the data; nothing is computed until they are back, so no value jumps.
- **What is known.** vis.js computes the sizes of nodes and the ends of lines while it draws. `placeValues()` does it before,
  so the first drawing has the places already, and with the scale 1, so they do not depend on the zoom.
- **R code.** The automatic places are not in the code. They are the same when the layout is drawn from it, because
  `placeValues()` rounds the coordinates of the nodes to whole numbers, as the code does.
- **Order.** `net.lavDiagRank()` of `.js_mi()`: significant results 0, lines of the model 1, not significant 2. The
  highest rank and, within it, the line that is drawn last (the largest index) takes its place first.
- **Which place.** `costOf()` compares the places on the line. Hidden text counts most, no matter whether another value
  hides it or a node (`hiddenByNodes()`), because a value on a node is drawn behind it. Then follow a white border that
  touches a text, a place outside 15% to 85% of the line, and arrowheads. If a value still loses text, `makeWay()`
  moves up to two others that are not more important.
- **Turned values.** With `"along"`, the angle depends on the place (`turnAt()`), so each candidate has its own. Common
  areas are those of the turned rectangles. The background does not count: the border is the same at any opacity.
- **Drawing.** vis.js draws the arrowheads after the nodes, edge by edge, and a value follows those of its own edge. Values
  that have moved are drawn after the last edge (`late`), because dense places are full of arrowheads, and so are those
  that the user placed. A value that touches a node is drawn behind it, except one that the user placed and whose middle
  is outside: at 0.1 or 0.9 of a short line, the node would cut it off.

### Text: styles, Markdown, background and angle

`plot_cfa_text.R`, entry 97.

- **Markdown.** The data have the source text of own labels. `.parse_label()` and `.js_parse_label()` are the same parser;
  change both. In R it is used for the widths (`.line_widths()`) and the padding (`.pad_lines()`), with `own` for the
  labels to which it applies. In the browser, a label is an own one if its node is in `own` of `.override_data()` or has a
  label by hand, so abbreviated names are never parsed.
- **Widths.** Bold text counts 1.1 times as wide (`.bold_width`), sub- and superscripts 0.7 times (`.script_size`), in
  `.line_widths()` and `lineWidths()` alike.
- **Drawing.** `.js_label_text()` replaces `_processLabelText()` and `_drawBackground()` of the `labelModule` of each node
  (in `.js_override()`) and edge (`describe()` in `.js_edit_edges()`). It gives vis.js lines of blocks with their own font and
  `vadjust`; a text without style and marks goes through vis.js as before. The recorder of `.js_svg()` gets the same calls,
  so each block is a `<text>` of the SVG.
- **Where the settings are.** The style of a node is `font.style` in its data, a column that exists only if `node_style`
  has it. vis.js keeps unknown options of the font. The look of the values is not in the data of the edges, but in
  `net.lavDiagValues` (`.check_value_look()`, all lines) and `net.lavDiagEdits` (single lines, with the names of the columns
  `font_style`, `background` and `value_angle`). `net.lavDiagValueLook(key)` joins them.
- **Background.** At 1, vis.js draws its opaque rectangle and the white outline of the letters. Below, there is one
  rectangle of the size of both and no outline.
- **Angle.** `drawTurned()` turns the canvas around the middle of the value and lets vis.js draw as usual, so `getSize()`
  stays the rectangle before the turn. `edge.lavDiagTurn` is the angle of the last drawing. Do not use `getSize()` for
  the place of a value: `net.lavDiagBoxes` (`.js_value_boxes()`, set by `.js_edge_tooltips()`) has the turned rectangle and
  everything that compares it with points, nodes and other values. Without an angle, `covers()` and `overlap()` use the
  same formulas as before. `.js_fit_arcs()` turns its estimated room, with the direction between the ends for `"along"`.

### Ends of the lines

`plot_cfa_ends.R`, entries 88 and 93. By default, vis.js draws a line to the center of a node and ends it at the border. An end
can also have a fixed place, an angle in degrees in the node scaled to a square or circle.

- **Default at the sides of boxes.** In trees to the right or left, `.add_side_ends()` adds the column `side_end` to the
  edges of the model and of the indices: `"to"` for loadings, and `"from"`, `"to"` or `"both"` for arcs (`~~`, `~`,
  `<~`) within a column, depending on which ends are boxes. Residuals and other shapes have the usual end. Other layouts
  do not have the column. The side is chosen in the browser at every drawing (`angleOf()`). For loadings it is the one
  that faces the other node, or none if that is above or below the box. For arcs it is the one to which they bulge
  (`arcSide()`); a straight one has none, and neither has one that does not come to this side from outside because the
  nodes were moved apart. `.side_points()` has the same rule in R for the default places, so that `.place_parts()`
  keeps clear of the lines as they are drawn.
- **Height of these arcs.** `.side_bends()`: 14 units and 0.175 of the distance, more if a box between the ends (its
  `drawn_x`) is wider or if the arc would come to one of its own boxes from inside. `curvature` replaces it.
- **Bending such an arc.** Its curvature is measured between ends that depend on its direction. `move()` therefore tries
  both directions, each with its own ends, and takes the one whose bend has the same direction. The zone between the two
  sides is the stop at the straight line, so the ends never alternate. `bendToGrid()` leaves out lines of the grid that
  are not outside the sides.
- **Given places** are `from_angle` and `to_angle` in `net.lavDiagEdits`. They are not in the data of the edge. The keys
  name variables, so the angle also holds for the residual node at which a covariance ends. `edge.lavDiagMovable` is
  false for loops and for the arrows of residuals and intercepts; `.match_layout()` gives a warning for them.
- **How vis.js gets the place.** `use()` of `.js_line_ends()` turns `from` and `to` of the `edgeType` into accessors. For a
  fixed end they return an object made from the node, with the place as `x` and `y` and the distance 0 to its border. They
  survive `setOptions()` and `connect()` of vis.js; a new `edgeType` is changed again by `useVia()` before the
  next drawing. `edge.from` and `edge.to` stay the nodes: use those for what belongs to the node, and the ones of
  `edgeType` for the geometry of the line.
- **First drawing.** vis.js draws a line between the points that it computed in the drawing before.
  `refresh()` computes them before each drawing, only for edges with a fixed end.
- **Curves** are measured between `edgeType.from` and `edgeType.to`. When an automatic end becomes a fixed one,
  `formFrom()` converts curvature and skew to the shorter curve, and `diagonalCross` to a usual curve.
- **Arrowheads.** `correctEnd()` puts the tip at the place. If the arrowhead would lie on its own node, because the line
  comes from behind it, it points to the border from outside. `.js_fit_arcs()` leaves room for it.
- **Stops of a dragged end** (`angleAt()`): every 45 degrees of the angle, i.e. the middles of the sides and the corners
  of a box. A stop attracts from 6 pixels, but at most from a quarter of the way to the next one, so that there are free
  places on small nodes and in a small zoom too. The values have stops at 0.1, 0.25, 0.5, 0.75 and 0.9 of the visible
  line with the same rule and 5 pixels (`move()` of `.js_edit_edges()`). At a corner, `inward()` is the diagonal. With the
  grid, the stops come before its crossings.
- **What a drag hits** (`pick()`): the handles of the selected edge, except where its value is closer than the handle at an
  end (`isOnValue()`), then nodes, then values and lines. Without a selection
  an end counts within 9 pixels outside its node and 4 inside, less in small nodes, and only if no other line ends
  there and the line is at least 40 pixels long.

### Look of the nodes (`node_labels`, `node_style`)

`plot_cfa_style.R` has the checks of both arguments and everything about shapes and sizes. Nothing else in R may
assume that latent variables are circles or that nodes have a certain size.

- **One table.** `.node_defaults` has the usual shapes, sizes and fonts. `.node_looks()` applies the style of one
  kind of nodes to labels and returns `shape`, `width`, `height` (`NA` where vis.js makes a box as large as its
  text), `least_x` and `least_y` (the smallest size of such a box), `font`, `half_x` and `half_y`. The last two are half the size for the layouts,
  estimated from the widths of the characters where vis.js finds the size. With an abbreviated label and without a style,
  they are the usual sizes (boxes of 100 x 50), whatever the label is, so the default places do not depend on it.
  Residuals and intercepts have two rows each, with the value in the node or on the line; `.part_kind()` gives the name.
- **Text and size** (`text_fit`, entry 110). `.add_text_fit()` adds the element `fit` to the style of the kinds for which it is not
  the one in `.node_defaults`, so it goes everywhere where the style goes, also to the browser. With `"grow"`, `.grown_size()`
  computes circles, ellipses and triangles; boxes are left to vis.js, which measures the text (`widthConstraint.minimum` and
  `heightConstraint.minimum` are the usual size without the 5 units on each side, `.least_text()`). Residuals of a default diagram
  are also left to vis.js, with the same result. `.part_sizes()` takes the largest residual and intercept of all groups, so large
  values get room too. Spaces at the ends of lines, e.g. those of `.pad_lines()`, count only for the width of boxes.
- **Decimal places.** `.check_numbers()` turns `digits` and `drop_leading_zero` into the list `numbers`, which all functions
  that write numbers get; `numbers$tooltip` are the decimal places in tooltips. `.value_text()` is the only function that
  writes values of the diagram, by the operator of the parameter; `.fnum()` itself knows nothing of this. More than two
  decimal places (`.longer_by()`) make values wider in `.value_half()`. The tree then has larger distances, arcs beside residuals are higher, and `loopValueAt()` keeps values of loops out of the
  variable (`is_long` in the data of `.js_edit_edges()`). Fewer than two change no place. For a residual or an intercept with its value whose size is changed by hand, `number` of
  `.override_data()` is the text that stands for all values (`'0.00'` without it), the same as in `.override_shifts()`: the places
  must be the same in all groups.
- **Text in triangles.** vis.js puts it below. `.js_triangle_text()` (`plot_cfa_text.R`) wraps `draw()` of every node and
  draws it inside, at the same distance from all three sides; the triangle branch of `.label_font()` and `labelFont()` is the same
  geometry. The bounding box leaves the text out.
- **Layout.** `.compute_layout()` gets the table of the variables and returns it with the coordinates, so
  `.place_parts()` and `.set_curvature()` find it there. `.part_sizes()` gives the size of residuals and
  intercepts, one for all. In the tree, `distances()` gives each pair of neighbors at least the usual distance, and
  `beyond` is how much further than usual the largest node of a row reaches out of it: the rows are that much
  further apart, and arcs without a given curvature that much higher (`.bend_higher()`, also in
  `.mi_clear_boxes()`). For arcs between residuals, it is `beyond_residual` (`.beyond_ends()`).
- **Data for the browser.** Only with one of the arguments (or another `text_fit`), the nodes have the columns `width` and `height`, and
  `font.color` and `borderWidth` if they are given (`.add_style()`). Without them, the data of the widget are exactly
  those from before the arguments existed.
- **Drawn size.** vis.js makes each shape at least as large as its label and computes ellipses from it.
  `.js_node_sizes()`, part of the handler before the first drawing (`.js_before_drawing()`), wraps `resize()` of
  the shape of each node and sets the size afterwards. It also moves the arrowheads out of wide borders, which
  vis.js draws with the same width at every zoom.
- **Geometry in the browser.** `isOverlappingWith()` and `distanceToBorder()` of the nodes know the real shape;
  `covers()`, `isInside()`, the outlines of selected nodes and `.js_fit_arcs()` use them or `node.shape`.
- **Loops.** `.loop_angle()` avoids the errors of vis.js only for the usual sizes. For all others, `correctLoop()`
  in `.js_edit_edges()` searches both ends of the loop from its outer end and replaces what is more than 2 units
  off. The radius is smaller at flat nodes, so that the loop meets the border.
- **Which node is what.** Intercepts are the only triangles; every other node with `attached_to` is a residual,
  whatever its shape.

### Look of single elements (*Override global settings*)

`plot_cfa_override.R`, entries 95 and 97. The panel (`.js_override_panel()`) is in every diagram unless `export = FALSE`
(`panel` of `.override_data()`). The changes from a list are applied in any case.
`.js_override()` is an `onRender()` call after `.js_tabs()` and `.js_caption()` and before `.js_mi()`.

- **Where the changes are.** `net.lavDiagLooks` has those of nodes by their id, and `net.lavDiagEdits` those of lines
  beside their form. The names are those of the columns in `.override_columns`. The data of the widget keep the global
  look; `labels` of `.override_data()` are the kinds of nodes that have a label and not their value
  (`net.lavDiagHasLabel()`): only these labels can be changed, have Markdown and stay in faded views. `.override_data()` and `.edits_data()` pass the changes from a list, and the browser applies them like changes
  with the panel. Without changes, the call has only what the browser needs to compute sizes: `.node_defaults`,
  `.character_widths`, the names with own labels and the sizes from `node_style`. Its `defaults` have only the rows for the chosen
  places of the values.
- **One way to the data.** `net.lavDiagNode()` and `net.lavDiagLine()` turn an item of the data into the one that is
  shown: global look (`lavDiagBase`, `lavDiagPlain`), form (`net.lavDiagEdited()`), state of the controls
  (`net.lavDiagShown()`, `net.lavDiagShownNode()`), changes by hand. They can be applied again to their result. The
  tabs, the controls, the double click and the panel all use them, so use them for any new change of the data too.
  `net.lavDiagHasOwnLook()` of `.js_mi()` says when a line keeps the color, width and opacity of the view.
- **vis.js keeps options.** `net.lavDiagSetNodes()` and `net.lavDiagSetLines()` therefore write `null` for an option
  of a node that goes, and remove an empty value from the options of its line. Another shape is a new object in
  vis.js, so `.js_node_size()` runs again for the node.
- **Sizes are computed twice.** `.js_node_looks()` has the formulas of `.override_style()`, `.node_looks()`,
  `.label_font()`, `.grown_size()` and `.border_distance()`, because the font and the places have to follow while the user types.
  Change both. `.override_shifts()` in R and `follow()` in the browser move residuals and intercepts by the change of
  the distance between middle and border, in their direction, with the same rounding.
- **Loops** follow in vis.js. Only their radius depends on the size (`net.lavDiagLoopSize()`), as in `.add_parts()`.
- **Ends at the sides** (`side_end`) hold only while the node is a box. A node that becomes a box keeps the usual
  ends.
- **Variances.** The loop (`~~`) and the arrow of the residual (`residual`) have two keys but are one parameter in the
  R code, so `net.lavDiagRestyle()` changes both. Columns about the value are left out for a line without one
  (`hasValue()`, `.match_layout()`).
- **Highlighting.** visNetwork greys all other nodes after a click and keeps their colors in the data. Every change
  ends this first (`myclick()`). While the panel is open (`net.lavDiagIsEditing`), `net.lavDiagCalm()` leaves the
  nodes selected, and they have the outline of `.js_edit_nodes()`. The SVG is drawn without a selection, because
  vis.js draws selected nodes above the others.
- **Edited values** (`plot_cfa_edited_values.R`, entry 102). The data keep the estimates; `net.lavDiagTexts` has the texts by the label of
  the group (`""` for one group, `net.lavDiagGroupNow()` is the one on screen) and the name of the parameter in lavaan syntax,
  not by the key of a line, so that a text stays when `value_place` changes. `.match_values()` finds the names in the groups, and
  `.shown_texts()` leaves out what the diagram does not show and what is the same as the value. `net.lavDiagLine()` and
  `net.lavDiagNode()` put the texts into the label, with the font and border that R would give, so everything that measures values
  knows them. Lines get them only where they have their own look (not faded), and nothing gets them while `net.lavDiagHasResults()` (view
  *Constraints*). `lines` of `.js_label_text()` reads their Markdown, and all outlines
  of such a text are drawn before all letters (vis.js alternates, so an outline would cover the block before it). The note and the marks of *Show which* are drawn by
  `.js_edited_values()`, without changing the data; the marks are left out while `net.lavDiagSaving`. Without texts, neither the
  data nor the page change.
- **Annotations**: text boxes and arrows (`plot_cfa_annotations.R` for what they have in common, `plot_cfa_text_boxes.R`,
  `plot_cfa_arrows.R`; entries 103 and 107). `layout$texts` and `layout$arrows` are checked by `.check_annotations()` and go to the
  browser as `boxes` and `arrows` of `.override_data()`, only if there are any. R does nothing else with them. `.js_annotations()` is
  called in `.js_override()` and makes a node of vis.js of each, with `annotation` (`"text"` or `"arrow"`) in its data, so that
  selecting, dragging, the grid and the fit of the view work as for other nodes. Content and look are in its `store`, not in the
  data. The methods `draw()`, `resize()`, `updateBoundingBox()`, `isOverlappingWith()` and `distanceToBorder()` of the node are
  replaced; everything is drawn in `afterDrawing`, above all values and arrowheads, arrows before text boxes, and with the same
  commands into the SVG.
  - `.js_text_boxes()` and `.js_arrows()` return objects with the same functions (`make`, `first`, `row`, `lookOf`, `sync`, `draw`,
    `isHit`, ...). Another kind of annotation needs such an object, its fields in `shown` of the panel, and its table in R.
  - Lines of text are broken only in `wrap()` in the browser. R knows no widths, and the R code has the text without these breaks.
  - The node of an arrow is at its start; `dx` and `dy` lead to its end. An arrow that is linked with a text box (`link` in `store`,
    `from_text` in R, entry 109) has its node at its tip, and `lineOf()` computes its start at every use from the box, so a box that
    changes needs no update. `remove()` deletes the arrows of a deleted box. Its handles have their own listeners, which come before all
    others and take what they need from `net.lavDiagCurves` of `.js_edit_edges()`.
  - New code that goes through all nodes must leave out annotations if it means variables: `net.lavDiagIsAnnotation(id)`. These do:
    the places of values (`shownNodes()` in `.js_edit_edges()`), the change of the group in `.js_tabs()`, *Select all nodes*, and `code()` in
    `.js_export()`. Code for nodes with `attached_to` needs nothing.
  - With `export = FALSE`, `isOverlappingWith()` is always false, so that the mouse reaches what is under an annotation.
  - Boxes without a text are removed by `purge()` when the panel closes or shows something else.
- **Lining up** (`lineUpNodes()` in the panel, entry 107) moves nodes as a drag does, with what is attached to them, and emits
  `lavDiagMoved`, after which the places of the values are computed again. `net.lavDiagSelectAll()` makes the same state as a selection
  with Shift.
- **Resetting places** (`plot_cfa_places.R`, entry 109). `.js_places()` is called in `.js_override()` before the looks are applied and keeps
  the drawn arrangement: places, and the form of the lines (`smooth`, `skew`, `label`, `angle`, `from_angle`, `to_angle` of
  `net.lavDiagEdits`; a new name of this kind must be added there). The button *Reset layout* of `.js_export()` and the one of the panel ask
  `net.lavDiagLayout` after every drawing whether there is anything to reset. Residuals and intercepts are kept as distances from their
  variable, compared with `net.lavDiagHome` by the rule of the R code. `net.lavDiagShowAll()` of `.js_center()` changes the view only if something is outside.
- **Cursor.** `setHover()` of `.js_edit_edges()` sets it for lines and nodes, `.js_arrows()` only while a handle is dragged.
- **When the panel opens.** At every click on an element, and after a selection with Shift: `mark()` of `.js_edit_nodes()`
  emits `lavDiagMarked`, and the panel waits until the key is released. A drag emits nothing. Only an open panel has
  chosen elements. For 300 ms, as long as vis.js waits for the second click of a double click, the panel lets
  clicks pass through to the canvas.

### Modification indices in the diagram (`plot_cfa_mi()`)

`plot_cfa_mi()` calls `modification_indices()` once. `.mi_layer()` (`plot_cfa_mi_helpers.R`) turns the
table into the argument `mi` of `.plot_cfa()`: `table`, `lines` (one row per line) and `data` for the
browser. With `mi = NULL`, `.plot_cfa()` does what `plot_cfa()` did before (`dev/decisions.md`, entry 60).
Significance in both views uses `alpha`; `level` goes to `.mi_tooltip()` and `.plot_cfa()` for the intervals.

- **Which rows are lines.** `lhs` and `rhs` are two variables (`=~`, `~`, `~~`), and the tested index is
  above the machine precision, as in `.mi_epc_se()`. Other significant rows are named in the caption.
  So are the kinds of parameters that `op` selected (`.mi_op_text()`), unless it leaves out none.
  Variables that a group does not have get no lines.
- **Order.** `.mi_edges()` runs after steps 1 to 5 above and before the nodes are moved to the places of
  a given layout; `.mi_add_edges()` adds the result after the colors of the model. Nothing of the model
  depends on it. Edges are drawn in the order of the data: pale lines, the model, significant lines.
- **Columns.** `layer` is `"model"`, `"mi"`, or `NA` for the hidden helper edges. The lines have
  `mi_width`, `epc_width`, `mi_label`, `epc_label` and `significant`; `width`, `label` and `hidden` are
  those of the first view. `mi_weak_label` and `epc_weak_label` are the values of lines that are not significant, for
  *Show with values*. Outside the tree, `smooth` of the model's edges is replaced by the three
  columns of `.set_curvature()` with the values that `.vis_network()` sets for all edges, because the
  lines need them.
- **Ends and arcs.** Covariances end at the residual nodes, as in `.add_parts()`. `.set_curvature()` sets
  the arcs. In trees to the right or left, `.mi_clear_boxes()` makes them higher: the tree has made no
  room for them. `.mi_bends()` then gives every further line between the same two nodes a curvature
  that is at least 0.15 away from the others. Curvatures are compared as seen from the same node,
  because an arc from the other end with the same value lies on the other side. The model's lines
  are never changed; the curve `diagonalCross` of vis.js counts as an arc of its height
  (`.edge_bends()`).
- **Values** of loadings and regressions are at 0.7 of the line (`label_at`, read by
  `.js_edit_edges()`): the values of the model's loadings are all at half the height of the tree.
- **Dashes.** No edge has the column `dashes` in R. The browser sets it, with one width and opacity, for the lines of the
  model when they are faded, and for those without results beside the constraints.
- **Controls** (`plot_cfa_controls.R`, entry 93). `.js_mi()` is an `onRender()` call after `.js_tabs()` and before
  `.js_svg()`; it contains `.js_mi_controls()`, which makes the radio buttons. The state has three parts: `model`
  (`"hide"`, `"fade"`, `"show"`), `added` (`"mi"`, `"epc"`, `"equal"`, `"none"`) and `weak` (`"hide"`, `"show"`,
  `"values"`). `net.lavDiagShown()` derives `hidden`, `width`, `label` and color of an edge from it, and
  `net.lavDiagShownNode()` color and font of residuals and intercepts, which get pale when the model is faded or
  hidden. `.js_tabs()` applies both to a new group. The look from R is kept in the data of edges and nodes as
  `lavDiagModel`. The number in a node becomes transparent and is not removed, because a circle has the size of
  the text; a label gets pale like the border. vis.js ignores an empty label and keeps the old one, so `net.lavDiagSetLines()` removes it from the options
  of the edge first. `.js_fit_arcs()` gets the lines of all states
  through `net.lavDiagGroups`, so a refit in any view leaves room for all of them. Controls and caption
  make the graph lower, so the canvas is resized and the view fitted once more after all
  `onRender()` calls.
- **Edits.** The keys of `net.lavDiagEdits` have a fourth part `"mi"` for these lines. In the R code a line
  has the plain name of its parameter; only if the parameter is in the model too, it gets the mark
  `[MI]`. `.match_layout()` looks for a name in the model first, then among the indices.

**View of the equality constraints** (`plot_cfa_mi_constraints.R`, entry 69). It adds no lines.

- `.mi_constraints()` returns `NULL` without equalities in the parameter table, without a set that has
  expected values, and, with a warning, if `.ct_tests()` stops. Otherwise it calls `.ct_plot_test()` and
  `.ct_plot_epv(n_max = Inf)`, which gives one row per parameter of a set, and `.ct_tooltip()`. The
  additional columns `held_equal` and `one_df` give the tooltip two lines that `constraint_plot()` does
  not need, because it has the sets on its axis.
- `.mi_layer()` puts the result into `mi$constraints`. If no index can be drawn, `mi$lines` is `NULL`, which
  is an error only without constraints.
- `.mi_add_constraints()` runs in `.plot_cfa()` after `.mi_add_edges()`, when it is known what is drawn. It matches
  edges and parameters by group, operator and variables; a residual or an intercept stands for its variable
  (`attached_to`). The edges of the model get the columns `ct_width`, `ct_label`, `ct_weak_label`, `ct_color`, `ct_opacity`,
  `ct_title` and `ct_significant`, `NA` for all that do not belong to a tested set. The scale of the widths and the
  caption depend on what is drawn.
- **Data for the browser.** `data$constraints` has `index` (is there a line of an index?), `tests` and `caption`.
  It is missing without this view, and `.js_mi()` then does what it did before.
- **Look of the lines.** `net.lavDiagShown()` also sets width, value, tooltip and color of the lines of the model,
  whatever the choice *Model* is; its radio buttons are disabled in this view and keep their value.
  *Nonsignificant: Hide* hides the lines with `ct_significant` = `false`, as it does for the indices.
- **Heading.** "Raw estimates" or "Standardized (...)" would be wrong for differences, so the heading
  changes. `.js_mi()` changes the titles in the objects that `.js_tabs()` reads, which needs no change in
  `.js_tabs()`. Its regular expression has to fit the titles in `.plot_cfa()`.
- **Texts below the diagram.** Both are in one cell of a grid and one is visible, so the height of the
  diagram, and with it the zoom, does not depend on the view.
- **Tooltips of residuals and intercepts** are those of their lines: a handler for `showPopup` replaces the
  text after visNetwork has filled its box.

## Comparison of models (`compare_fit()`)

`compare_fit()` returns a plain tibble with one row per model, in the order of the arguments, and
columns in snake_case without dots (`dev/decisions.md`, entry 62).

- **Checks.** `.cf_check_comparable()` stops at the first difference in: observed variables, ordered
  variables, groups, cases per group, estimator (with `likelihood = "wishart"`), test, `missing`, cluster
  variable, mean structure, fixed exogenous covariates (rows `~~` with `exo = 1` in the parameter
  table), `conditional.x`, sample statistics. `.cf_same_sampstat()` matches the statistics by name, because their
  order depends on the syntax, and compares them on the scale of the standard deviations (limit 1e-6).
- **Test statistic.** `.cf_test_name()` is the first test with a scaling factor, which is also the one that
  `fitMeasures()` and `lavTestLRT()` use, or `"standard"`. The option `test` is not compared: lavaan adds tests
  such as `browne.residual.nt.model` to it, depending on the model.
- **Variant.** Robust CFI, TLI and RMSEA if all three are finite for every model, otherwise scaled if the
  models have a scaled test, otherwise standard. `chisq`, `df` and `p_value` are scaled whenever there is a
  scaled test, so with `missing = "ml"` and plain ML the indices are robust and the test is standard. Of the
  warnings of `fitMeasures()`, only that of `lav_fit_catml_warn()` (no robust indices) is dropped. It is
  recognized by the name of this function, which lavaan does not translate.
- **Nesting.** Element `[i, j]` of `lavTestNET()$nested` says whether model i is nested in model j. lavaan
  orders the models by degrees of freedom and fills only the row of the model with more of them, or
  both directions if they have the same number. `.cf_nested()` reads these elements by name.
- **Test of the difference.** `lavTestLRT(check_nested = FALSE)` for each pair, in `.cf_lrt()`, which
  `constraint_tests(refit = TRUE)` also uses. Where lavaan would choose `"satorra.bentler.2001"` (first scaled test
  `satorra.bentler`, `yuan.bentler` or `yuan.bentler.mplus`, not PML), the method is `"satorra.2000"`
  (`dev/decisions.md`, entry 67); `scaled_shifted = TRUE` and `a_method = "delta"` are lavaan's defaults.
  lavaan 0.7-4 has no such test for clustered data with sampling weights. If the scaled test fails,
  lavaan stops or returns the unscaled one with a warning;
  `.cf_lrt()` sees this in the attribute `scaled` and returns no test. ULS and DWLS fits without a scaled
  test get none either: `lavTestLRT()` would refer their statistic to a chi-square distribution that
  it does not have.
- **Local fit.** One call of `resid_cor()` per model. With `conditional.x = TRUE` the residuals of the slopes count
  as well.
- **Warnings** of lavaan are collected (`.cf_try()`) and passed on once each, with the names of the models.

## Parallelism

| Where | Mechanism | Plan set by |
|---|---|---|
| `factor_scores()` | lavaan's own loop over the distinct response patterns (`lavaan::lavPredict(parallel = , ncpus = , cl = )`); only for models with ordinal items | no `future` plan: `.fs_parallel()` |
| `.prepare_ordinal()` | `future.apply::future_lapply()` over (group x latent) tasks | `.set_future_plan(plan, workers, cluster)` in `prepare()` |
| `item_data()` | `furrr::future_map()` over (draw x group x item) GAM fits | `.set_future_plan(plan, workers, cluster)` |
| `item_fit()`, only for models with Q1 | `furrr::future_map()` over the simulated datasets | `.set_future_plan(plan, workers, cluster)` |
| `person_fit()` | `furrr::future_map()` over chunks of answer patterns, and over the groups for the mgcv models; not for models with continuous indicators only | `.set_future_plan(plan, workers, cluster)`, with `plan = "auto"` only as many workers as `.person_fit_workers()` says |

`factor_scores()` does not use `future`. `.fs_parallel(workers, has_ord,
n_patterns)` returns the mode and the number of workers:

- no workers for continuous-only models, for `workers = 1`, and, when `workers`
  is `NULL`, for fewer than `.fs_min_patterns` (1000) distinct response
  patterns, the threshold of lavaan's `parallel = "auto"`;
- otherwise `.n_local_workers(workers)` workers, at most one per pattern:
  `"multicore"` where `parallelly::supportsMulticore()`, else `"snow"` with a
  cluster from `parallel::makePSOCKcluster()` (`.fs_start_cluster()`), which
  `factor_scores()` stops on exit (`.fs_stop_cluster()`).

`.fs_lavaan_scores()` always passes `parallel` and, when parallel, `ncpus` (and
`cl`), so lavaan's defaults are never used: `parallel = "auto"` would fork
`min(2, detectCores() - 2)` processes on Unix. The re-scoring of extreme
scores runs sequentially (few rows). `item_data()` and `prepare()` call
`factor_scores()` before they set their plan, with
`workers = .fs_workers(plan, workers)` (1 for `plan = "sequential"` or
`"none"`), so the workers of the scoring are gone before a `future` pool
starts.

Rules for the `future` plans, all implemented in `set_future_plan.R` (CRAN
policy, issue #16):

- The number of local workers comes from `.n_local_workers()`: by default
  `parallelly::availableCores(omit = 1)`, which honours `mc.cores`/`MC_CORES`,
  `_R_CHECK_LIMIT_CORES_`, job schedulers and cgroups (1 on CRAN). An explicit
  `workers` above `parallelly::availableCores()` is capped with a warning.
  `parallel::detectCores()` is never used. One worker means a sequential plan.
- For `plan = "cluster"`, `item_data()`, `item_fit()`, `person_fit()` and `prepare()` validate an existing
  cluster before computing scores. `.set_future_plan()` checks it again
  before calling `future::plan()`. Numeric counts and character host names
  would let the backend create new workers outside the local limit. The
  caller controls the size and lifetime of the existing cluster.
- `plan = "auto"` (the default) keeps a parallel plan that the user set with
  `future::plan()` and starts no workers. Only when the current plan is
  sequential (the default, or an explicit `future::plan(sequential)`, which
  cannot be told apart) does it use `multisession` with `.n_local_workers()`
  workers. With an explicit `workers`, `"auto"` means `multisession` with that
  many workers. `plan = "none"` keeps the current plan.
- A function sets its plan once and passes `.inner_plan()` (`"auto"` if the
  current plan is parallel, `"sequential"` otherwise) to the lavDiag functions
  it calls, so they run under the same plan instead of starting their own
  workers. `item_data()` computes the factor scores (`factor_scores()`, passed
  to `augment(data = )`), then sets its plan, calls `prepare()` and fits the
  GAMs: one pool of workers at a time. `prepare()` likewise computes
  the factor scores once for both branches before it sets its plan.
- `local_cran_cores()` in `tests/testthat/helper-cores.R` combines a custom
  32-core source in parallelly with `mc.cores = 2` and neutral `min`, `omit` and
  `max` options, so the parallelly settings of the user have no effect (issue
  #38). Tests that inspect or
  simulate predictions replace `.fs_predict()` in lavDiag. The bindings in
  parallel and lavaan stay unchanged.

The worker functions of `item_data()`, `item_fit()`, `person_fit()` and `.prepare_ordinal()` call lavDiag's
internal helpers, so workers must load lavDiag itself: they get the installed
version, not code loaded with `devtools::load_all()` (see
`dev/development.md`). The workers of `factor_scores()` run lavaan's code
only.

## Known issues

Confirmed problems to fix in separate tasks. Remove an entry when it is fixed,
and keep the numbers of the others, because notes and pull requests refer to
them.

7. **Value coverage is uneven.** Factor scores, ordinal predictions and item
   curves have numerical checks. Some continuous and residual diagnostics
   still have mostly structural tests.
