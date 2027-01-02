# Simulation studies

Index of the simulation studies in this directory: the question each one
answers, its design, its main result and its files. Developer material, not
part of the built package (`dev/` is in `.Rbuildignore`). The decisions that
rest on these studies are in `dev/decisions.md`; the numbers in the last column
of the index are its entries.

## Index

| Study | Question | Files | Decisions |
|---|---|---|---|
| Share of re-scored cases | From which share of re-scored factor scores do the item curves of `item_data()` show misfit that is not in the data? | `extreme_share.R`, `extreme_share.csv` | 12 |
| Misfit on plausible values | How large does the real misfit of an item look on plausible values? | `pv_misfit.R` | 11 |
| Reference band for the hopper plot | How large are the largest residual correlations of a correct model, and does a reference band hold its level? | `hopper-reference/` (with its own `README.md`) | 13-19, 31 |
| Envelope for the residual Q-Q plot | Which points of the Q-Q plot should its reference band compare, does the band hold its level, and which information matrix should the reference use? | `resid-qq-envelope/` (with its own `README.md`) | 26-31 |
| Largest residual or envelope | Has the envelope test of `hopper_plot()` more power than the test of the largest residual if the misfit is spread over many pairs? Yes, with normal and ordinal data by .18 to .40 for cross-loadings and most method factors; the largest residual has more, by .06 to .13, for one omitted residual covariance. Both hold the level; using whichever is significant does not (up to .086). | `hopper-power/` (with its own `README.md`) | 66 |
| Computing time of the residual functions | How much time do calls and errors save if lavaan computes only what lavDiag reads? With 30 indicators, `resid_cor()` takes about 40% less, calls with a reference 9-21% less, their errors 45-84% less. | `reference-timing/` (with its own `README.md`) | 34 |
| Versions of lavaan | Which is the oldest version of lavaan with which lavDiag works? Not a simulation: the test suite and 175 calls of the exported functions with lavaan 0.6-19 to 0.7-4. All tests pass with 0.7-4 only; one test fails with 0.7-3, 110 of 270 with 0.7-2 and 127 or 128 with 0.6. | `lavaan-versions/` (with its own `README.md`) | 36 |
| Category labels in `lavPredict(newdata = )` | For which codings of ordinal items does the re-scoring of `factor_scores()` fail with the development version of lavaan (0.7-4.3537), which matches `newdata` to the labels of the fitted data? Not a simulation: 21 fixed data sets, both versions of lavaan, before and after the change. Before, 12 data sets were not re-scored and 2 were re-scored with the scores of other response patterns; after, all 21 give the results of lavaan 0.7-4. | `newdata-labels/` (with its own `README.md`) | 38 |
| Reference for the fit of single items | Does a test of the binned residuals of an item, with a reference simulated from the fitted model, hold its level with fixed or with refitted parameters, how much power does it have, and with which scores and which form of the statistic? Does this hold for two and five categories and for two groups with equality constraints? | `item-fit-reference/` (with its own `README.md`) | 44, 45, 46 |
| Statistics for the fit of single items | Which statistic finds a misfitting item most often with the reference of `item_fit()`, and what happens if the factor is not normal? Statistics from the posterior distribution of the factor find it in .74 to .84 of the datasets, the current one, Q1 over 5 plausible values, in .58. With a factor of skewness 1 all of them also reject items that follow the model, .21 now and .39 to .47 with the new ones. | `item-fit-statistics/` (with its own `README.md`) | none of its own (105 rests on it as well) |
| Choosing the statistic for the fit of single items | Should `item_fit()` use `max20`, `chi_post` or its present statistic, can its p-value do without the second fit, and should it be adjusted for a skewed factor? Both candidates find more than the present statistic (.24 and .22 against .14) and keep the level in all 32 situations with a p-value that needs no second fit. The rules fixed before the run point to `max20` by a small margin; with p-values that also hold after Holm's correction they point to `chi_post`. No adjustment, only a warning. | `item-fit-confirm/` (with its own `README.md`) | 101 (candidates), 105 (outcome) |
| The finished `item_fit()` | Does the function keep its level where the model is almost certain of the answer to an item, and in models that the studies above did not cover? Does it give the rates of the study above for the same data? It keeps it in all 36 correct models (.041 to .061 of the items with `"sum"`, .045 to .065 with `"max"`), once bins with rare answers are joined; without this `"max"` flags up to .676 with steep items of two categories. An item that is curved in one of two groups is flagged only there. | `item-fit-function/` (with its own `README.md`) | 108 |
| `item_fit()` with other factors, models and missing values (design, not run) | Can the test do without a normal factor? Are the items of the other factors worth using? Does the new test work in models with cross-loadings or correlated errors, and with more missing values? | `item-fit-robustness/` (with its own `README.md`) | none yet |
| `item_fit()` with missing data | Does `item_fit()` with its defaults keep its level when data are missing completely at random or at random, and how much power is lost compared with complete data? The level is kept, except for ordinal items (pairwise deletion) with data missing at random and N = 1000; power falls with the share of missing values. | `item-fit-missing/` (with its own `README.md`) | none yet (open question) |
| Error rates and power of modification indices | Do the p-values of `modification_indices()` hold their level under a correct model, without and with Holm's correction, and does its `power` match the actual rejection rate? Yes, if the estimator suits the data; plain ML with heavy-tailed data rejects far too often, also after the correction. | `modification-indices/` (with its own `README.md`) | 40 |
| Reference band or Holm's correction for modification indices | Would a reference band by rank in `modification_plot()` detect misspecified models more often than Holm's correction? Not reliably; a step-down test of the maximum gains a little in every cell. | `modification-band/` (with its own `README.md`) | 50 |
| Scaled difference tests | Which scaled chi-square difference test is reliable with MLR? The default of `lavaan::lavTestLRT()` rejects .097 (1 degree of freedom) and .204 (12) of the correct models with heavy tails; `"satorra.2000"` rejects .058 and .037, the scaled score test .056. | `scaled-difference-test/` (with its own `README.md`) | 67 |
| Band of `item_fit_plot()` | Which band should the plot of `item_fit()` show by default, and how often does it disagree with the test? About 40% of the items of a correct model have a point outside a pointwise band, 5% outside a simultaneous one, which agrees with Q1 for about 95% of these items. | `item-fit-plot-band/` (with its own `README.md`) | 64 |
| Residuals of models with a covariate | Are the standard errors of the residuals of lavaan right with `conditional.x = TRUE` and with `FALSE`? Yes for both, also for a covariate with two values. | `conditional-x-residuals/` (with its own `README.md`) | 63, 65 |
| Person fit | Which reference gives p-values for the fit of single persons, how much power does the test have, and what do missing answers, careless persons in the sample and wrong assumptions change? With ordinal or mixed items, simulated persons whose distances are standardized at the same factor scores keep the level in 25 of 26 designs with known and in all 30 cells with estimated parameters, chi-square in none. Careless persons make the test too cautious; fitting again without the flagged ones undoes most of this. | `person-fit/` (with its own `README.md`) | 70-77 |
| The finished `person_fit()` | Does the function give the rates of the study on person fit for the same data, and does it keep the level in models that this study did not cover? How exact and fast is its distance? The rates agree within .002. The default keeps the level in all 15 cells, also with cross-loadings, correlated errors, second-order factors, two groups, and mixed items with missing answers; the comparison with all simulated persons fails for items with two categories. In the scatter plot, .047 to .050 of the persons have extreme factor scores, but fewer on short scales of items with two categories. | `person-fit-function/` (with its own `README.md`) | 79-84, 87, 92, 96 |
| Factor scores with estimated weights (plan, not run) | How much too precise does `score_precision()` show factor scores in small samples, and which correction removes the error? | `score-precision-weights/` (with its own `README.md`) | open question on `score_precision()` |

What our simulations on the fit of single items cover, and which studies come next, is in `item-fit-plan.md`.

## Share of re-scored cases

- **Question:** cases without a finite ML factor score are re-scored with EBM
  by `factor_scores()`. From which share of such cases do the empirical item
  curves of `item_data(scores = "ml")` show misfit although the model is
  correct?
- **Design:** correct one-factor models for ordinal items, N = 1000, WLSMV; 3,
  4, 6, 9 or 12 items, 2, 3 or 5 equally likely categories, standardized
  loadings 0.5 or 0.8; 20 replications per cell, 600 data sets. Each data set
  goes through `item_data()` with the default scores, with the true latent
  values in place of the scores, and with plausible values (two draws).
  Measures, averaged over the items: the RMSE between the model-implied and the
  empirical curve as a share of the item's range (`rmse_*`), and the share of
  cases at which the model-implied curve lies outside the 95% band of the
  empirical curve (`out_*`).
- **Main result** (RMSE in percent of the item's range, by share of re-scored
  cases):

  | Share re-scored | Data sets | True values | ML scores | Plausible values |
  |---|---|---|---|---|
  | 2.5-5% | 85 | 1.30 | 1.06 | 0.87 |
  | 5-10% | 91 | 1.34 | 1.89 | 0.91 |
  | 10-20% | 125 | 1.43 | 6.61 | 0.86 |
  | 20-40% | 130 | 1.77 | 16.55 | 1.14 |

  Up to 5% re-scored cases the curves on ML scores agree with the model at
  least as well as the curves on the true values; above that they are worse,
  and quickly so. Plausible values stay at or below the reference. The whole
  table, with the second measure and the caveats (scales of three items, large
  N), is in `dev/architecture.md`, "Re-scored cases and item curves".
- **Files:** `extreme_share.R` (the header describes the design) and
  `extreme_share.csv` (one row per data set). The script prints the summary
  tables; they are means of the CSV columns by bins of `share_rescored` and by
  design cell, so they can be recomputed from the CSV.
- **Run:** `Rscript dev/simulations/extreme_share.R` from the repository root;
  with `SIM_WORKERS=6` about 35 minutes, sequentially about 3 hours (script
  header).

## Misfit on plausible values

- **Question:** plausible values are drawn under the fitted model. How large
  does the misfit of an item that does not follow the model look on them,
  compared with the true latent values and with the default factor scores?
- **Design:** one factor, ordinal items with three categories, N = 3000, 6 or
  12 items, 3 replications per scale length, WLSMV. All items but the last are
  linear in the latent variable; the last has a quadratic component, and the
  one-factor model is fitted as if it were linear. `item_data()` runs on the
  default scores, on the true latent values and on 5 plausible values. Measure:
  cases are split into 20 quantile bins of the latent column; RMSE over the
  bins of the mean observed minus the mean model-implied item score, in
  percent of the item's range.
- **Main result:** on plausible values the misfitting item reaches 5.9 (6
  items) and 9.0 (12 items) against 12.8 and 12.9 on the true values, that is
  46% and 70% of its size there. It still stands out against the other items
  (about 2.5): the ratio is 2.3 and 3.6.
- **Files:** `pv_misfit.R` only. The script prints its tables and stores no
  output, so these numbers come from the table in `dev/architecture.md`, "Real
  misfit on plausible values", and cannot be checked against a tracked result
  file. Rerun the script to reproduce them.
- **Run:** `Rscript dev/simulations/pv_misfit.R` from the repository root,
  about 10 minutes (script header).

## Reference band for the hopper plot

`hopper-reference/README.md` describes the designs, the commands, the results,
the limitations and the stored runs. In short:

- **Question:** `hopper_plot()` shows the largest absolute residual
  correlations of a model. How can they be compared with those of a correct
  model: does a reference band hold its nominal level, and how much power does
  it have against a small misspecification?
- **Design:** three-factor CFA models, the 15 largest residuals, nominal level
  0.05; the misspecified models omit one residual covariance of 0.10
  (N = 500).

  | Study | Design | Results |
  |---|---|---|
  | First | 9 indicators; normal, heavy-tailed and ordinal data; N = 200, 500, 1000; 500 replicates (300 ordinal). Compares parametric simulation, a centred bootstrap and asymptotic draws with Gamma from the data ("robust") or from normal theory. | `results/summary.csv`, `results/band.csv` |
  | Missing data | 9 continuous indicators (normal, heavy-tailed), MCAR and MAR, FIML with MLR; 500 replicates. | `results_missing/summary.csv` |
  | Extended | 9 and 30 indicators; normal, heavy-tailed, two kinds of skewed data, ordinal data; 1000 replicates (500 ordinal); 5000 draws; one- and two-sided global rank envelopes; an elliptical correction. | `results_extended/summary.csv`, `results_extended/pooled.csv` |
  | Information matrix | 9 normal indicators, N = 300, 2000 replicates; complete data with MLR, FIML under MCAR and MAR; four definitions of the normal-theory reference. | `results_information/summary.csv` |
  | Number of draws | Two datasets (9 and 30 indicators), 2000 to 20000 draws, 200 seeds: variation of the limits and time of a call. | `results_draws/summary.csv`, `results_draws/limits.csv` |

- **Main results** (rejection rates of a correct model unless stated):
  - The robust reference never exceeds the nominal level beyond Monte Carlo
    error, with complete and with missing data, and is as accurate as the
    bootstrap without refitting the model.
  - With non-normal continuous data it is conservative, more so in larger
    models: with 30 indicators its upper limit for the largest residual is
    6-27% too high.
  - References that assume normality reject 66-70% of the correct models with
    heavy tails (first study, test of the largest residual).
  - The one-sided envelope has more power than the two-sided one (.339 against
    .270 for 9 normal indicators). Power is low in large models: .140 with 30
    normal indicators, where a test with the exact null distribution reaches
    .05-.18 over the data types.
  - For the normal-theory reference of MLR and FIML fits, the expected
    information holds the level with complete data and under MCAR (.046,
    .057) but not under MAR (.093); the observed information gives .023-.026
    and the robust reference .035-.038.
  - With 10000 draws, the default, the simultaneous limits vary by 0.8% (9 indicators)
    and 0.4% (30) of their size between seeds, with 5000 draws by 1.1% and 0.5%.
- **Other files:** `check_envelope_get.R` compares the envelope code of the
  package with the GET package (GET is not a dependency); the `check_*.R` and
  `verify_extended.R` scripts verify the code of the studies.

## Largest residual or envelope

`hopper-power/README.md` describes the tests, the design, the commands, the results and the limitations. In
short:

- **Question:** the reference of `hopper_plot()` gives the p-value of an envelope over the 15 largest residuals.
  The studies above omitted one residual covariance, and the test of the largest residual had more power there.
  Which test has more power if the misfit is spread over many pairs, and what happens if a user looks at both?
- **Design:** one factor with 10 items, three factors with 9 or 30 items; normal data with ML, heavy tails with
  MLR, ordinal data with WLSMV. Level: N = 200, 500, 1000, 2000 replicates in each of 27 cells. Power: N = 500, one
  omitted residual covariance, cross-loadings, an omitted factor or a method factor of the reverse-worded items,
  1000 replicates in each of 30 cells. Also Holm's correction in `resid_cor()`, SRMR = 0 and the chi-square test.
- **Main results** (nominal level .05; `hopper-power/results_actions/level.csv`, `power.csv`):
  - Both tests hold the level (at most .054 and .052) and are conservative with heavy tails, where they have little
    power (at most .14).
  - One omitted covariance: .43 to .51 for the largest residual against .30 to .38 for the envelope (normal data).
    Cross-loadings: .18 and .34 against .57 and .59. Method factor of 5 of 10 items: .19 against .59.
  - Reporting whichever is significant rejects up to .086 of the correct models; with .025 for each test at most
    .046, and the power is up to .11 below that of the better test.
  - Both miss an omitted factor in the model with 30 items, which the standardized residuals and the chi-square
    test find.
- **Workflow:** `.github/workflows/item-fit-study.yaml` with `study=hopper-power`.

## Envelope for the residual Q-Q plot

`resid-qq-envelope/README.md` describes the designs, the commands, the results, the
limitations and the stored runs. In short:

- **Question:** `resid_qq()` plots the ordered z-statistics of all residual correlations.
  Which of these points should a reference band compare with those of a correct model,
  and does the band hold its nominal level? Which information matrix should the reference
  of `resid_qq()` and `hopper_plot()` use for MLR and FIML fits?
- **Design:** three-factor CFA models with 9 and 30 indicators, nominal level 0.05, 13
  candidate statistics for the Q-Q plot and the test of `hopper_plot()` on the same
  datasets.

  | Study | Design | Results |
  |---|---|---|
  | Main | Datasets of the extended hopper plot study: normal, heavy-tailed and ordinal data; N = 200, 500, 1000; 300 to 1000 replicates; ML, MLR and WLSMV; one omitted residual covariance of 0.10. | `results/summary.csv`, `results/limits.csv` |
  | Missing data | Normal data, N = 300, MLR; complete, MCAR and MAR; 200 to 2000 replicates; an omitted residual covariance of 0.20 and cross-loading of 0.30. | `results_missing/summary.csv` |
  | Plain ML, missing data or observed information | The same datasets, correct model only, fitted with ML and standard errors that are not robust; the complete datasets also with standard errors from the observed information; 300 to 1000 replicates. | `results_missing_ml/summary.csv` |
  | Number of draws | Datasets of the main study with N = 500, 1000 to 10000 draws, 200 seeds. | `results/stability_limits.csv`, `results/stability_tests.csv` |

- **Main results** (rejection rates of a correct model unless stated):
  - A band over all points rejects up to .325 of the correct models with 30 ordinal
    indicators, because their z-statistics have a small negative mean. The chosen
    statistic removes the mean and compares the lowest and the highest 10% of the
    points; it rejects .000 to .060 with the defaults of the package.
  - It has less power against one local misfit than the test of `hopper_plot()`: .219
    against .335 with 9 normal indicators, .107 against .140 with 30 (MLR).
  - The observed information makes the limits of `hopper_plot()` too high in small
    samples; the expected one does not, and under MAR neither test rejected too many
    correct models beyond Monte Carlo error.
  - Normal theory does not fit the z-statistics of MLR: .490 of the correct models with
    30 normal indicators are rejected at N = 200.
  - For plain ML fits with missing values, normal theory rejects .190 (MCAR) and .180 (MAR)
    of the correct models with 30 indicators, although the data are normal; the robust
    reference rejects .010 to .023. With complete data and standard errors from the observed
    information, normal theory rejects .2733 (`information = "observed"`) and
    .2467 (`missing = "ml"`).
  - `resid_qq()` therefore offers `reference = "normal"` only for ML fits of complete data, or
    of a covariance matrix, with standard errors that are not robust and use the expected
    information. `hopper_plot()` still offers it for all fits of this study.
  - With 5000 draws, the limits vary by 1.1 to 1.9% of their size between seeds, and a
    p-value near .05 has a standard deviation of .008 to .016; with 10000 draws, the
    default, 0.9 to 1.4% and .005 to .011.

## Reference for the fit of single items

`item-fit-reference/README.md` describes the design, the commands, the results, the limitations and
the stored runs. In short:

- **Question:** `item_data()` compares the model-implied curve of an item with an empirical one and
  gives no reference for their disagreement. Can the residuals of an item, averaged in bins of
  cases, be tested against datasets simulated from the fitted model, without refitting the model to
  them?
- **Design:** one factor with 4, 6 or 12 items and three factors with 3 items each; continuous
  items or three categories; N = 300 and 1000; a correct model or one item that is quadratic, has a
  ceiling, or has an omitted cross-loading. ML scores, plausible values and the true values; RMSD
  and Q1 (sum of squared standardized mean residuals) in 16 forms; references with fixed parameters
  and with the model refitted. 52 cells, 100 to 300 datasets with a correct model and 50 to 150
  with a misfitting item. In addition, with the refit reference only: items with two (50/50, 80/20)
  or five categories (symmetric, skewed), and two groups with equal loadings and intercepts or
  thresholds and a misfit in one group, 68 cells.
- **Main results** (nominal level 0.05, 10 bins; `results*/summary.csv`):
  - Fixed parameters are conservative: .003 to .011 of the items of correct models are rejected
    with 5 plausible values, .013 to .024 with ML scores.
  - With refitted models and plausible values the rate is .032 to .053 in all 16 designs (RMSD).
    With ML scores it is .003 to .012 for 4 ordinal items or 3 per factor.
  - With ordinal items the power depends on the number of items per factor. For the RMSD at N = 1000
    it is .86 and 1.00 with 12 items, .45 and .70 with 6, .07 and .31 with 4, and .04 and .08 with 3
    per factor.
  - Q1 reaches the power of a test with the exact null distribution, the RMSD does not (means of .46
    against .48, and of .36 against .52, with 6 ordinal items).
  - An omitted cross-loading is not detected, with continuous or ordinal items.
  - The level also holds for two and five categories with 4, 6 and 12 items (Q1 .041 to .061). Five
    symmetric categories give more power than three. With two categories there is almost none unless the
    scale is long: Q1 finds the misfit in .03 to .13 (50/50) and .02 to .05 (80/20) of the datasets with
    6 items, also at N = 1000; with 12 items at N = 1000 in .64 and .78 (50/50) and .12 and .28 (80/20).
  - Q1 has more power than the RMSD in most cells with five categories, and with two (50/50) and 12
    items. With 80/20 the RMSD has more power for the item with a ceiling.
  - Two groups: the configural model needs no simulation of its own, because it gives the same
    statistics as separate one-group analyses (`check_limits.R`, `check_limits_fork.log`). With
    equality constraints the level holds in both groups, but an item that misfits in group 1 only is
    also rejected in group 2, in up to .36 of the datasets (Q1). The shared parameters fit neither
    group, so this is no false positive, but a rejection does not say in which group the item deviates.
  - With ML scores of ordinal items, p-values can depend on the machine and the version of lavaan
    (`compare_platform.csv`, `results_cran/compare_lavaan.csv`).
- **Decision:** Q1 is the test, the RMSD the size of the misfit (`dev/decisions.md`, entry 44); the
  reference refits the model, and the scores are 5 plausible values (entry 45). The number of bins and
  the correction are still open there.
- **Workflow:** `.github/workflows/item-fit-study.yaml` runs the study on GitHub, started by hand.

## Statistics for the fit of single items

`item-fit-statistics/README.md` describes the statistics, the design, the rules for the choice, the results and the
limitations. In short:

- **Question:** is there a statistic for the fit of single items that finds more misfit than that of `item_fit()` and keeps
  the level, and what do the candidates do if the factor is not normal or several items misfit?
- **Design:** one factor with 4, 6 or 12 items, continuous or with two, three or five categories, N = 300 and 1000, twelve
  conditions. Part 1 takes the critical values from datasets with the correct model (30 designs, 114,600 datasets). Part 2
  simulates and fits again 99 datasets for every dataset, as `item_fit()` does (132 cells, 13,200 datasets).
- **Main results** (`results_part1/p1_rates.csv`, `results_part2/p2_rates.csv`): with 99 refitted datasets and the same level, the
  misfitting item is found in .58 of the datasets by the current statistic and in .74 to .84 by those from the posterior
  distribution. By the rules written before the run, `chi_post` and `cvm_post` remain and count as equal. The current
  statistic changes its verdict on the misfitting item in .20 of the datasets if the plausible values are drawn again.
  With a factor of skewness 1, .21 of the items that follow the model are rejected by the current statistic and .39 to .47
  by the new ones.
- **Decision:** two candidates for a new test (`dev/decisions.md`, entry 101); `item-fit-confirm/` compares them with the
  current one.
- **Workflow:** the same as above, with `study=item-fit-statistics`.

## Choosing the statistic for the fit of single items

`item-fit-confirm/README.md` describes the fast p-value, the pilot, the design, the rules, the results and the limitations. In
short:

- **Question:** which of `max20`, `chi_post` and the current statistic should `item_fit()` use, can its p-value do without the
  second fit of the model, and should the test be adjusted for the skewness of the factor?
- **Design:** one factor with 4, 6 or 12 items and three factors with 4 items each, continuous or with two, three or five
  categories whose thresholds differ between items, N = 200 to 1000. Four kinds of misfit of the same size (.05, .10 and .15 SD).
  Four parts: level, power, map of the power, skewed factor; 240,560 datasets.
- **Main results** (`rules.csv`, `results_part*/rates.csv`, `after_*.csv`): all tests with the fast p-value keep the level in all 32
  situations (at most .061). With misfits of .10 SD and N = 500 `chi_post` finds the misfitting item in .242 of the datasets,
  `max20` in .225 and the current test in .137; by the rules a difference below .02 speaks for `max20`. After Holm's correction,
  however, `max20` needs p-values of another kind, with which the difference is .024. With a factor of skewness 1 the candidates
  reject .38 and .32 of the items that follow the model, with an adjustment .07 and .08, but up to .28 in the worst cell, so the
  rules leave the adjustment out.
- **Decision:** `chi_post` by default, `max20` on request, no adjustment but a warning (`dev/decisions.md`, entry 105).
- **Workflow:** the same as above, with `study=item-fit-confirm`, one run per part.

## The finished `item_fit()`

`item-fit-function/README.md` describes the problem of rare answers, the design, the results and the limitations. In short:

- **Question:** does `item_fit()` with its new tests `"sum"` (`chi_post`) and `"max"` (`max20`) give the rates of the study above
  for the same data, and does it keep its level with rare answers, steep items and long scales, two groups, missing values, mixed
  items and three items per factor? Which reference does `"sum"` need?
- **Design:** the datasets of eight cells of the study above; five correct models with rare answers or steep items, with and
  without joined bins; twelve further correct models and three kinds of misfit in two groups; both references of `"sum"`. N = 200
  to 5000, 62 cells, 34,900 datasets.
- **Main results** (`results/rates.csv`): with joined bins .041 to .061 (`"sum"`) and .045 to .065 (`"max"`) of the items that
  follow the model are flagged in the 36 correct models; without them `"max"` flags .144 to .676 with many or steep items of two
  categories. An item that is curved in group 1 is found there in .973 (continuous) and .613 (five categories) of the datasets and
  flagged in group 2 in .057 and .057. Violated equality constraints are not seen. With 200 and 300 cases and many or steep items
  of two categories, `"sum"` flags at least one good item after Holm's correction in .028 to .048 of the datasets with sums of
  drawn cases and in .060 to .078 with normal draws.
- **Decision:** `dev/decisions.md`, entry 108.
- **Workflow:** the same as above, with `study=item-fit-function`.

## item_fit() with missing data

`item-fit-missing/README.md` describes the design, the commands and the checks of the code. In short:

- **Question:** does `item_fit()`, called with its defaults, keep its level with missing data, and how
  much power is lost? The study above used complete data and its own code for the statistic.
- **Design:** one factor with 6 continuous or ordinal items or 4 ordinal items, N = 300 and 1000, a
  correct model or one misfitting item as in the study above; complete data, 15% or 30% missing
  completely at random, or missing depending on item 1. The four kinds of missingness use the same
  complete datasets. 56 cells, 300 datasets with a correct model and 150 with a misfitting item.
- **Main results** (nominal level 0.05; `results_actions/summary.csv`): with complete data and data
  missing completely at random .039 to .063 of the items of correct models are rejected, with data
  missing at random .054 and .056 for continuous items (FIML). For ordinal items (pairwise deletion)
  with data missing at random it is .050 and .052 with N = 300, but .076 and .080 with N = 1000. This
  is consistent with the inconsistency of pairwise deletion under MAR, but the study does not prove
  that this is the cause. With 30% missing completely at random and N = 1000 the power falls from .84
  and .69 to .61 and .43 for continuous and from .63 and .81 to .23 and .36 for ordinal items.
- **Decision:** none; the questions that stay open are in `dev/decisions.md`, "Open questions".
- **Workflow:** the same as above, with `study=item-fit-missing`.

## Error rates and power of modification indices

`modification-indices/README.md` describes the design, the commands, the results and the
limitations. In short:

- **Question:** do `p_value` and `p_adjusted` of `modification_indices()` hold their level under a
  correct model, and does `power` match the actual rejection rate of an omitted parameter?
- **Design:** two correlated factors with four items each, 36 parameters that could be freed.
  Level: normal data with ML (one and two groups), heavy-tailed data with ML and MLR, complete and
  with 10% missing values, ordinal data with WLSMV; N = 300, some cells also N = 1000. Power: an
  omitted standardized cross-loading of 0.15 with ML, MLR and WLSMV, N = 300. 1000 replicates per
  cell.
- **Main results** (`modification-indices/results/level.csv`, `power.csv`):
  - With an estimator that suits the data, the uncorrected tests hold the level .05 (.047 to .053). At
    least one of the 36 is significant in about three of four tables; with Holm's correction in .027
    to .057 of them.
  - Plain ML with t(5) data rejects .183 of the parameters, and .490 of the tables have a significant
    index after Holm's correction.
  - `power` is close to the actual rejection rate: .671 against .717 (normal, ML), .396 against .419
    (t(5), MLR), .475 against .521 (ordinal, WLSMV). The power from the unscaled index is .669 for the
    MLR fits.

## Reference band or Holm's correction for modification indices

`modification-band/README.md` describes the design, the commands, the results and the limitations. In
short:

- **Question:** would a reference band by rank, like that of `hopper_plot()`, detect misspecified models
  more often than Holm's correction in `modification_plot()`, at the same level? If so, is it the use of
  the dependence of the indices or the shape of the band? A step-down test of the maximum (maxT) uses the
  same joint distribution but decides on single parameters.
- **Design:** four models with 15 to 270 indices; normal data with ML, t(5) data with MLR, ordinal data
  with WLSMV. Level: N = 300 and 1000, 2000 replicates per cell. Power: one omitted parameter or several
  small ones, N = 300, 1000 replicates per cell.
- **Main results** (`modification-band/results/level.csv`, `power.csv`, `paired.csv`):
  - All methods hold the level with normal data (.033 to .060) and are conservative with t(5) data.
    With 20 ordinal items and N = 300 they reject .075 to .090 of the correct models.
  - Without the chain model, a band of the 15 largest indices changes the rejection rate by +.002 on
    average (-.041 to +.057 per cell), one of the 5 largest by +.025, maxT by +.020 (+.006 to +.037).
    maxT is never worse than Holm's correction.
  - The bands gain much more in the chain model (up to +.277), where equivalent parameters have identical
    indices. There they flag only some of these identical indices in .28 to .42 of the datasets.
  - The bands flag 1.4 to 10 times as many parameters that were not omitted.

## Band of item_fit_plot()

`item-fit-plot-band/README.md` describes the design, the results and the limitations. In short:

- **Question:** which band should `item_fit_plot()` show by default, and how often do the band and the test of
  `item_fit()` disagree about an item?
- **Design:** one factor, 6 continuous or ordinal items, N = 300; correct model or one curved item; 60 or 40
  datasets per cell with the settings of `item_fit()`. Two simultaneous bands and a pointwise one.
- **Main result** (`item-fit-plot-band/summary.csv`): the pointwise band has a point outside for .38 to .41 of the
  items of correct models, the simultaneous one for .05. The latter and Q1 come to the same decision for
  .95 to .96 of these items and for .80 to .83 of the curved ones.

## Person fit

`person-fit/README.md` describes the design, the rules for the decisions, which were fixed beforehand, and the results. In
short:

- **Question:** which reference gives the p-values of the residual-based distance of single persons for ordinal and mixed
  items, so that persons with average and with extreme factor values are wrongly flagged equally often? How much power is
  there against careless answers and against response styles, and what do missing answers, one statistic per factor, a
  correction over persons, fitting again without the flagged persons, and wrong assumptions change?
- **Design:** part 1 with known parameters, 31 designs; parts 2 to 4 with estimated parameters, 205 cells and 30,300 datasets
  with N = 300 or 1000.
- **Part 1** (`person-fit/results_part1/`): of the 26 designs with ordinal or mixed items, the level is kept in 25 with
  simulated persons whose distances are standardized at the same factor scores, in 19 with replicates of every person drawn
  from the posterior or around the corrected scores, in 12 with all simulated persons, and in none with chi-square.
  Averaged over five kinds of answers, standardizing costs power with two or three categories only; random answers are
  also found less often with five skewed ones (by .05). Of the persons who answer at random, a third are found with
  six items of two or three categories, and about .9 with 12 items of five categories. Testing every factor separately
  as well does not pay off.
- **Parts 2 to 4** (`person-fit/results_parts2to4/`): with estimated parameters the standardized distances keep the level in
  all 30 ordinal and mixed cells, the two kinds of replicates in 24 and 25, all simulated persons in 18 and chi-square in
  none; with missing answers they do so in all 12 cells. At the same level they find .58 of the deviating persons, all
  simulated persons .61. With 30% careless persons only about half of them are found; after fitting again without the
  persons with p <= .01 it is .84. For continuous items chi-square is right, unless the errors are not normal (.09 to .10
  wrongly flagged instead of .05) or the items are ordinal and skewed (.09 to .11, very unequally over the factor values).
- **Seeds** (`person-fit/results_seeds/`): with 20,000 simulated persons, p-values near .05 have a standard deviation of .004
  to .005 between seeds, and about .01 for the lowest and highest scores; 100,000 persons halve this.
- **Known before the run** (`person-fit/design_checks.log`): the exact distance agrees with the
  Monte Carlo average of lavaan; with missing ordinal answers lavaan returns the distance over all items; for six items, a
  comparison with all simulated persons is right on average only: it flags .009 to .073 of the persons who follow the
  model in groups between -2 and 2 SD of the factor, and .001 to .039 beyond. Response styles are flagged, too, but not
  all: persons who prefer the end categories often, persons who avoid them never, and agreement and identical answers to
  all items only if some items are worded negatively. Persons who mostly tick the middle category are hardly ever flagged.

## The finished `person_fit()`

`person-fit-function/README.md` describes the cells, the rule, which was fixed beforehand, and the results. In short:

- **Question:** the study "Person fit" ran with its own code. Does the finished function give the same rates, and does it keep the
  level in the models that it accepts beyond that study?
- **Design:** 19 cells with 100 datasets of 1000 persons, computed with `person_fit()` and its default of 100,000 simulated persons.
- **Level** (`person-fit-function/results/level.csv`): the default flags .049 to .051 of the persons who follow the model, and .043
  to .062 in the groups of factor values between -2 and 2 SD, in all 15 cells. Persons who are unusual on several factors at
  once are treated alike, too (.048 to .055). The comparison with all simulated persons flags
  .008 to .072 in these groups; it fails in the two cells with two categories.
- **Careless persons** (`person-fit-function/results/power.csv`): with 10% random answers and 15% of the answers missing, one fit
  finds .77 of the careless persons and fitting again .87.
- **Accuracy** (`person-fit-function/distance_checks.log`): the error of the distance is .001 to .006 of its SD, except in two
  difficult models with two categories (.06). lavaan has .014 to .030 with its default and takes about 100 to 170 times as long.
- **Ordinal items analyzed as continuous** (`person-fit-function/categories.csv`): chi-square treats persons unequally with 5 to 20
  categories alike.
- **Extreme factor scores in the scatter plot** (`person-fit-function/extreme_scores.log`): .047 to .050 of the persons who follow the model
  have p <= .05, also with missing answers, for which the scores are compared with those from the same items. With 12 items of two
  categories on one factor it is .034 and .037. With nine of them and 30% missing answers it depends on the number of answers: .090 if none
  is missing, .015 if five or more are.

## Adding a study

- Give the study its own directory here with a `README.md`: the question, the
  design, how to run it, the main results with the file each number comes
  from, the limitations, what is tracked, and notes on the stored run (machine,
  versions of R and lavaan, dates, anything irregular). The two oldest studies
  are single scripts in this directory with a header comment instead; they
  predate this rule.
- A checklist for planning and reporting a study, with formulas for Monte Carlo
  standard errors and for the number of replications, is in Siepe et al. (2024;
  `dev/sources.md`, section G).
- Add a row to the index above, and record the decisions that follow from the
  study in `dev/decisions.md`, in the same pull request.
- Fix the seeds per cell and replicate, so that a rerun reproduces the stored
  results and all methods analyse the same data sets.
- Track scripts, summary tables (CSV), run logs and the README. Per-cell
  result files (`*.rds`) and smoke runs (`results*_smoke/`) are ignored by
  `.gitignore` (decision 24). Before you remove a worktree in which a study
  ran, copy them to `simulation-results/<study>/` in the main checkout, which
  is ignored too. No absolute paths in tracked files; the scripts
  run from the repository root.
- The number of worker processes must not exceed the cores available on the
  machine. Workers load the installed lavDiag, not the code of the working
  tree (`dev/development.md`, "Parallel code and `load_all()`"): install the
  version under study before the run, and do not reinstall the package while a
  study is running.
