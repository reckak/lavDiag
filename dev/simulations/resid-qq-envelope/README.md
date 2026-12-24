# Envelope for the residual Q-Q plot: simulation studies

Developer material, not part of the built package (`dev/` is in `.Rbuildignore`).

`resid_qq()` plots the ordered z-statistics of the Bentler residual correlations
against N(0, 1) quantiles. Its reference band shows where the tails of these points
would lie if the model were correct: residual vectors are drawn from their asymptotic
distribution N(0, V), divided by standard errors, ordered, and summarized by a global
envelope (extreme rank length; Myllymäki & Mrkvička, 2024). The code is
`.resid_qq_reference()` in `R/resid_qq_helpers.R`. The covariance matrix V and the
envelope are those of `hopper_plot()`, which were studied in `../hopper-reference/`.

These studies chose the statistic that the envelope compares. The result is
**`ctail10`**: the mean of the points is removed, and the lowest and the highest 10 % of
them are compared (see "Results"). The decisions are entries 26 to 31 of
`dev/decisions.md`.

## Questions

1. Does the envelope hold its nominal level of 95 % when the model is correct, i.e.
   does some point leave it in about 5 % of the datasets?
2. How often does it detect a misspecified model?
3. Are the limits and the simulated median those of the true distribution of the
   ordered z-statistics? How often does the diagonal of the plot leave the envelope?
4. Which points should the envelope cover, and should it ignore the location of the
   curve? Questions 1 and 2 are answered for all candidate statistics listed under
   "Tests".
5. Should the reference for MLR fits use the expected instead of the observed
   information matrix? Questions 1 to 4 and the test of `hopper_plot()` are evaluated
   for both.
6. What changes with missing data, in particular if the values are not missing
   completely at random, which the expected information assumes?
7. Do the references hold their level for plain ML fits with missing data, or with standard
   errors from the observed information? These fits display other z-statistics than MLR
   fits, and `resid_qq()` offered `reference = "normal"` for them when the study was made.
8. How much do the limits and the p-value vary between runs for 1000 to 10000 draws,
   and how long do they take? This is the evidence for the default of `n_draws`.

## Design

### Main study: questions 1 to 5 (`envelope_run.R`)

The datasets are those of the extended hopper plot study (`ext_cells()` and
`ext_gen_data()` in `../hopper-reference/extended_common.R`, the same cell index and
replicate numbers, hence the same data). Three-factor models with

- 9 or 30 indicators;
- normal, heavy-tailed (`nonnormal`: 10 % of the rows have 9 times the variance) or
  ordinal data (4 categories);
- the correct model at N = 200, 500 and 1000, and a model that omits a residual
  covariance of 0.10 at N = 500.

This gives 24 cells. Replicates per cell:

| Indicators | continuous | ordinal |
|---|---|---|
| 9 | 1000 | 500 |
| 30 | 300 | 400 |

Variants, all with `level = 0.95`, 5000 draws and the same seed within a replicate:

| Variant | Fit | `reference` | `information` | Standard errors of the displayed z | Divisor of the simulated residuals | In `resid_qq()` |
|---|---|---|---|---|---|---|
| `A_robust` | ML | `"robust"` | `"expected"` | lavaan, normal theory | the same | yes, default |
| `A_normal` | ML | `"normal"` | `"expected"` | lavaan, normal theory | those of the reference | yes |
| `B_robust` | MLR | `"robust"` | `"observed"` | lavaan, from the data | the same | yes |
| `B_hybrid` | MLR | `"robust"` | `"expected"` | lavaan, from the data | the same | yes, default |
| `B_normal` | MLR | `"normal"` | `"expected"` | lavaan, from the data | those of the reference | no, an error |
| `robust` (ordinal data) | WLSMV | `"robust"` | no effect | lavaan, from the data | the same | yes, default |

"Default" is the default of `information` for that fit when `reference = "robust"`.

- `A_robust` with heavy-tailed data is the case in which the z-statistics have a
  variance above 1 although the model is correct, so that the envelope should be
  steeper than the diagonal.
- `A_normal` with heavy-tailed data shows what happens if the normality assumption is
  wrong.
- `B_robust` and `B_hybrid` differ in the covariance matrix V only. For MLR fits,
  lavaan's standard errors use the observed information, which depends on the sample
  moments. When the study was planned, `B_robust` was the reference of the package; the
  argument `information` with the default `"expected"` followed from the results.
- `B_normal` stays in the study as the evidence for the rule that `resid_qq()` rejects
  this combination. The package no longer prepares it, so `qq_prepare()` in
  `envelope_common.R` does. The divisor was chosen after a check with heavy-tailed data
  (9 indicators, N = 500, 150 replicates): with lavaan's standard errors from the data,
  72 % of the correct models were rejected, against 2.7 % with those of the reference.

`A_normal` and `B_normal` share the point estimates, hence also the simulated curves;
only the observed z-statistics differ. In the same way, `B_hybrid` has the covariance
matrix of `A_robust` and the z-statistics of `B_robust`.

### Missing data: question 6 (`envelope_missing.R`)

Normal data, N = 300, three factors with 9 or 30 indicators (loadings 0.7, factor
correlations 0.3), always fitted with `estimator = "MLR"`; with missing values,
`missing = "ml"`. The correct model, and a model that omits a residual covariance of 0.20
and a cross-loading of 0.30. Three data conditions that start from the same complete
datasets:

- complete;
- MCAR: every variable (9 indicators: y4 to y9) or block of five variables (30
  indicators: y11 to y30) is missing with probability 0.20, 13 % of all values;
- MAR: the same units are missing with probability plogis(-1.4 + 1.5 y1), 18 % of all
  values.

This gives 12 cells with 2000 replicates (9 indicators), 400 (30, correct model) and 200
(30, misspecified model), 2000 draws. Variants: `robust` (`"observed"` information),
`hybrid` (`"expected"`, the default of the package) and `normal`, which corresponds to
`B_normal` and is therefore available in `hopper_plot()` but not in `resid_qq()`.

### Plain ML with missing data or the observed information: question 7 (`envelope_missing_ml.R`)

The datasets of the previous study with the correct model, the same seeds and the same
three variants, but fitted with `estimator = "ML"` and standard errors that are not robust.
1000 replicates per cell with 9 indicators and 300 with 30. Tests: `ctail10` and `hopper15`
only.

By default, lavaan computes the standard errors of these fits from the observed information
if `missing = "ml"`, and otherwise from the expected one. To separate this from the effect of
missing values, the complete datasets are fitted in three ways:

| Cells | Data | Options | Standard errors | `"normal"` in `resid_qq()` |
|---|---|---|---|---|
| `p.._complete_null` | complete | lavaan's defaults | expected information | yes |
| `p.._complete_ml_null` | complete | `missing = "ml"` | observed information | no, an error |
| `p.._complete_observed_null` | complete | `information = "observed"` | observed information | no, an error |
| `p.._MCAR_null`, `p.._MAR_null` | incomplete | `missing = "ml"` | observed information | no, an error |

The errors followed from the results. Like `B_normal`, the variant is prepared by
`qq_prepare()` where the package does not offer it. `hopper_plot()` offers all variants.

### Draws: question 8 (`envelope_stability.R`)

Datasets of the six cells of the main study with the correct model and N = 500: replicate 1
with every variant that `resid_qq()` offers, and for the default variants also the replicate
whose p-value is closest to .05, where the error of the p-value matters most. 1000, 2000,
5000 and 10000 draws, each with 200 seeds. The part of the engine that depends on the fit
runs once per dataset and variant, so all differences between the seeds are Monte Carlo
error of the draws.

### Tests

**Candidates for the Q-Q plot.** All candidates use the same observed and simulated
curves of ordered z-statistics. They differ in the positions that the envelope covers
and in a transformation of the values (`QQ_STATISTICS` in `envelope_common.R`). m is the
number of points of a group; the studies have one group, with 36 or 435 points.

| Name | Positions | Transformation | Alternative |
|---|---|---|---|
| `full` | all | none | two-sided |
| `centred` | all | minus the mean of the curve over all m points | two-sided |
| `tail05` | lowest and highest ceiling(0.05 m) | none | two-sided |
| `tail10` | lowest and highest ceiling(0.10 m) | none | two-sided |
| `k10` | lowest and highest min(10, floor(m / 2)) | none | two-sided |
| `k20` | lowest and highest min(20, floor(m / 2)) | none | two-sided |
| `out10` | as `tail10` | lower tail multiplied by -1 | greater |
| `outk10` | as `k10` | lower tail multiplied by -1 | greater |
| `ctail05` | as `tail05` | as `centred` | two-sided |
| **`ctail10`** | as `tail10` | as `centred` | two-sided |
| `ctail25` | lowest and highest ceiling(0.25 m) | as `centred` | two-sided |
| `ck10` | as `k10` | as `centred` | two-sided |
| `cout10` | as `tail10` | as `centred`, then lower tail multiplied by -1 | greater |

`ctail10` is the statistic of `.resid_qq_reference()`. With 9 indicators `k20` covers all
36 points and equals `full`. The package also leaves out positions at which the centred
curves do not vary (`.resid_qq_envelope()`); the models of these studies have none.

**`hopper15`**, the 14th test, is the one of `hopper_plot()`: the one-sided envelope test
of the 15 largest absolute residual correlations, with the covariance matrix of the
variant and the same seed. It uses the residual correlations, not the z-statistics, so
no divisors are involved.

The candidates came in two steps. An exploration with 100 to 200 replicates per cell
showed that `full` rejects correct models too often with 30 ordinal indicators and too
rarely with 30 indicators and MLR. The first full runs therefore had the first eight
candidates and `hopper15`. In them the centred curves repaired the level for ordinal data
and the tails had more power, so the five tails of the centred curves (`ctail05` to
`cout10`) were added and both studies were run again with all 14 tests.

Every runner compares `ctail10` and `hopper15` in replicate 1 of every cell with
`.resid_qq_reference()` and `.hopper_reference()` and stops if they are not identical
(`qq_check_variant()`).

## Results

Rejection rates (column `rej`) at a nominal level of .05. The Monte Carlo standard error of
a rate of .05 is .007 (1000 replicates), .010 (500), .011 (400) and .013 (300) in the main
study, and .005 (2000) and .011 (400) with missing data and MLR. No fit failed and none was
left out; the few replicates with a negative variance estimate are included (at most 37 of
1000, column `n_neg_var`; rates without them in `rej_admissible`).

### Level and choice of the statistic (`results/summary.csv`)

Correct model, N = 200 / 500 / 1000, for the default of the package (`B_hybrid`, for
ordinal data `robust`):

| Indicators | Data | `full` | `centred` | `ctail10` | `hopper15` |
|---|---|---|---|---|---|
| 9 | normal | .045 / .046 / .045 | .039 / .047 / .050 | .038 / .055 / .047 | .041 / .051 / .052 |
| 9 | heavy tails | .025 / .032 / .041 | .025 / .023 / .045 | .015 / .017 / .043 | .022 / .020 / .033 |
| 9 | ordinal | .070 / .046 / .060 | .050 / .038 / .060 | .060 / .034 / .058 | .032 / .048 / .060 |
| 30 | normal | .047 / .063 / .033 | .027 / .040 / .033 | .030 / .050 / .027 | .020 / .070 / .023 |
| 30 | heavy tails | .010 / .020 / .030 | .073 / .030 / .030 | .010 / .013 / .020 | .000 / .003 / .010 |
| 30 | ordinal | .325 / .170 / .085 | .040 / .038 / .025 | .048 / .030 / .022 | .022 / .035 / .048 |

- **Why the mean is removed.** With 30 ordinal indicators the z-statistics of correct
  models have a small negative mean: -.062 / -.040 / -.028, while the mean of a simulated
  curve has a standard deviation of only .008 / .005 / .005 (columns `mean_z`,
  `sd_mean_sim`). N times the mean residual correlation is almost constant
  (`n_mean_cor`), so this is a bias of order 1 / N, which the asymptotic distribution does
  not contain. It moves the whole curve, and with 435 points the envelope is very narrow
  in the centre: `full` rejects up to a third of the correct models.
- **Why only the tails.** With the observed information (`B_robust`), `centred` rejected
  .190 (heavy tails) and .087 (normal data) of the correct models with 30 indicators at
  N = 200; `ctail10` stayed at .010 and .047. For normal and ordinal data, `centred` also
  has the lowest power of all candidates, or is within .001 of it.
- The table with all 13 candidates is in `dev/decisions.md`, entry 27. `ctail05` did
  about as well as `ctail10`. The one-sided tests (`out10`, `outk10`, `cout10`) have more
  power, but reject up to .102 of the correct models with ordinal data.

### Power (`results/summary.csv`)

One omitted residual covariance of 0.10, N = 500:

| Indicators | Data | Variant | `full` | `centred` | `ctail10` | `hopper15` |
|---|---|---|---|---|---|---|
| 9 | normal | `A_robust` | .129 | .130 | .177 | .335 |
| 9 | normal | `B_hybrid` | .169 | .158 | .219 | .335 |
| 9 | heavy tails | `B_hybrid` | .033 | .037 | .043 | .075 |
| 9 | ordinal | `robust` | .138 | .120 | .160 | .224 |
| 30 | normal | `A_robust` | .057 | .037 | .067 | .140 |
| 30 | normal | `B_hybrid` | .097 | .073 | .107 | .140 |
| 30 | heavy tails | `B_hybrid` | .027 | .037 | .020 | .013 |
| 30 | ordinal | `robust` | .172 | .045 | .072 | .102 |

The rate of `full` with 30 ordinal indicators is no power: this test rejects .170 of the
correct models. For one local misfit, the test of `hopper_plot()` is the better one.

### Information matrix and normal theory (`results/summary.csv`)

- `ctail10` keeps the nominal level with both types of information. For `hopper15` the
  observed information made the limits too high; that decided the default (entry 26).
- `reference = "normal"` rejects .685 to 1.000 of the correct models with heavy-tailed data
  and plain ML (`A_normal`). With MLR (`B_normal`) it rejects .490 / .137 / .067 of the
  correct models with 30 *normal* indicators: the z-statistics that MLR displays vary less
  in finite samples than this reference assumes (standard deviation .889 / .951 / .969
  within a dataset, against .999; columns `sd_z`, `mean_sd_sim`). `resid_qq()` therefore
  rejects this combination (entry 28).
- `A_normal` with 30 normal indicators at N = 500 rejects .087, 2.9 standard errors above
  .05; at N = 200 and 1000 it is .047 and .043.

### Limits (`results/limits.csv`)

The limits of `ctail10` are not stored; these are the limits of `tail10`, which covers the
same points without centring. At the outermost point on each side, the outer limit of the
default variants is 0.87 to 1.11 times that of the true distribution for normal data, 0.86
to 1.04 times for ordinal data, and 0.85 to 1.20 times for heavy-tailed data and MLR. For
plain ML with heavy-tailed data (`A_robust`) it is 1.03 to 1.38 times that of the true
distribution, i.e. always too far out, which agrees with the low rejection rates there.
The limits of the true distribution are themselves imprecise, because only about 2.5 % of
300 to 1000 curves lie outside them on each side.

For plain ML with heavy-tailed data the envelope is steeper than the diagonal: with 30
indicators, the diagonal leaves the envelope of `full` in .367 of the correct models at
N = 200 and in all of them at N = 500 and 1000 (column `diag_leaves` of `summary.csv`).
The displayed z-statistics follow the envelope there: their standard deviation is 1.59 to
1.66, and 1.56 to 1.64 under the reference.

### Missing data (`results_missing/summary.csv`)

`ctail10`, complete / MCAR / MAR:

| Model | Indicators | expected (`hybrid`) | observed (`robust`) | normal theory (`normal`) |
|---|---|---|---|---|
| correct | 9 | .0465 / .0510 / .0435 | .0480 / .0400 / .0395 | .0450 / .0365 / .0390 |
| correct | 30 | .0350 / .0275 / .0375 | .0350 / .0175 / .0175 | .2225 / .1200 / .1700 |
| misspecified | 9 | .9605 / .8445 / .6670 | .9230 / .7665 / .5595 | .9120 / .7520 / .5450 |
| misspecified | 30 | .9850 / .9200 / .8700 | .9550 / .8600 / .6850 | .9700 / .8650 / .7350 |

- `ctail10` with the expected information does not reject too many correct models, not even
  under MAR, where its assumption is wrong. It has more power than with the observed
  information.
- `full` with the expected information rejects .1375 (MCAR) and .2375 (MAR) of the correct
  models with 30 indicators.
- `hopper15` is discussed in entry 26 of `dev/decisions.md`. With normal theory it rejects
  .0975 (9 indicators) and .1575 (30) of the correct models under MAR.

### Plain ML with missing data or the observed information (`results_missing_ml/summary.csv`)

**`resid_qq(reference = "normal")` is available only for ML fits of complete data, or of a
covariance matrix, whose standard errors are not robust and use the expected information**
(`dev/decisions.md`, entries 28 and 30). For all other fits of these studies it is an error
that points to `"robust"`. This section and `B_normal` are the evidence.

Correct model, default fits, complete / MCAR / MAR. The Monte Carlo standard error of a rate
of .05 is .007 with 9 and .013 with 30 indicators.

| Test | Indicators | expected (`hybrid`) | observed (`robust`) | normal theory (`normal`) |
|---|---|---|---|---|
| `ctail10` | 9 | .0450 / .0480 / .0340 | .0510 / .0420 / .0390 | .0550 / .0410 / .0320 |
| `ctail10` | 30 | .0167 / .0100 / .0200 | .0633 / .0133 / .0233 | .0533 / .1900 / .1800 |
| `hopper15` | 9 | .0560 / .0540 / .0590 | .0420 / .0460 / .0380 | .0620 / .0600 / .0940 |
| `hopper15` | 30 | .0500 / .0300 / .0633 | .0133 / .0200 / .0167 | .0733 / .0533 / .1533 |

- `reference = "robust"` does not reject too many correct models with either type of
  information. With 30 indicators and missing values, `ctail10` is conservative.
- `reference = "normal"` keeps the level of `ctail10` with complete data (standard errors
  from the expected information) and with 9 indicators. With 30 indicators and missing values it rejects .19 (MCAR) and .18 (MAR) of
  the correct models, although the data are normal and MCAR is what this reference assumes.
- The displayed z-statistics vary less than this reference assumes, as with MLR (see
  above): with 30 indicators, their standard deviation within a dataset is 1.001 with
  complete data, .935 under MCAR and .932 under MAR, against 1.000 under the reference
  (columns `sd_z`, `mean_sd_sim`). lavaan computes their standard errors with the observed
  information if values are missing and with the expected one if the data are complete;
  this reference always uses the expected one. The next table shows that this is enough to
  break the level, without any missing value.
- `hopper15` does not use standard errors. With normal theory it holds its level under MCAR
  and rejects .0940 (9 indicators) and .1533 (30) under MAR, as in the previous study.
- `reference = "robust"` with the expected information and `"normal"` warned in every
  replicate with missing values that these are assumed to be missing completely at random
  (column `n_mcar_warning`). `resid_qq()` now stops for `"normal"` before it could warn.

The complete datasets with the three kinds of fits:

| Test | Indicators | Standard errors | expected (`hybrid`) | observed (`robust`) | normal theory (`normal`) | SD of z |
|---|---|---|---|---|---|---|
| `ctail10` | 9 | expected information | .0450 | .0510 | .0550 | .994 |
| `ctail10` | 9 | observed, `information = "observed"` | .0520 | .0470 | .0580 | .922 |
| `ctail10` | 9 | observed, `missing = "ml"` | .0470 | .0560 | .0540 | .922 |
| `ctail10` | 30 | expected information | .0167 | .0633 | .0533 | 1.001 |
| `ctail10` | 30 | observed, `information = "observed"` | .0233 | .0467 | .2733 | .920 |
| `ctail10` | 30 | observed, `missing = "ml"` | .0233 | .0567 | .2467 | .920 |

- With standard errors from the observed information, normal theory rejects
  .2733 and .2467 of the correct models with 30 indicators, more than with missing
  values. With 9 indicators it holds its level.
- `reference = "robust"` does not reject too many correct models for these fits either.
- The two ways to get the observed information differ only by the random numbers of the
  draws: `missing = "ml"` adds a mean structure to the model.

### Number of draws (`results/stability_limits.csv`, `results/stability_tests.csv`)

Ranges over the datasets and variants. "SD of the limits": standard deviation over the
seeds of the outer limit at the smallest and the largest point, relative to the limit
itself. "SD of p": standard deviation of the p-value over the seeds for the borderline
datasets with a mean p-value below .10. "Seconds": a complete call of the engine without
the plot, main process alone on the machine.

| Indicators | Draws | SD of the limits | SD of p | Seconds |
|---|---|---|---|---|
| 9 | 1000 | 2.8-4.0 % | .014-.021 | 0.11-0.15 |
| 9 | 2000 | 2.0-3.0 % | .011-.015 | 0.11-0.16 |
| 9 | 5000 | 1.2-1.7 % | .008-.009 | 0.12-0.17 |
| 9 | 10000 | 0.9-1.3 % | .005-.007 | 0.16-0.23 |
| 30 | 1000 | 2.7-4.2 % | .019-.032 | 0.78-1.67 |
| 30 | 2000 | 1.8-3.2 % | .013-.024 | 0.94-1.76 |
| 30 | 5000 | 1.1-1.9 % | .009-.016 | 1.34-2.19 |
| 30 | 10000 | 0.9-1.4 % | .006-.011 | 1.98-2.92 |

- The limits differ little in the plot: with 5000 draws, the standard deviation of a limit
  is 2.7 to 4.0 % of half the width of the band on average over the points (`mean_rel_sd`),
  with 10000 draws 1.9 to 3.0 %.
- The p-value varies 2.1 to 4.4 times as much as the share of as many independent draws
  would (`sd_p` / `sd_binomial`, without the variant whose p-value is always the smallest
  possible one). Near .05 this matters: with 5000 draws and 30 ordinal indicators, the
  p-value of one dataset lay between .027 and .115, depending on the seed, and 17 % of the
  seeds rejected the model; with 10000 draws it lay between .039 and .094.
- With 30 indicators, few draws also give a slightly narrow band: at the six points of
  `stability_limits.csv`, its width with 1000 draws is 0.92 to 1.01 times that with 10000
  draws, with 5000 draws 0.98 to 1.00 times.
- The default of the package is 10000 draws in `resid_qq()`, `hopper_plot()` and
  `resid_reference()` (`dev/decisions.md`, entry 31). The other studies on this page used
  5000 draws, or 2000 with missing data.

## Limitations

- Three-factor models with simple structure and one group; the test over several groups
  was not simulated.
- N of at least 200; N = 300 only with missing data.
- Two kinds of misspecification, each of one size. A test of the tails is sensitive to
  residuals that are too large or too small, but other kinds of misfit were not tried.
- Missing data: normal data and N = 300 only, one MCAR and one MAR mechanism; for plain ML
  the correct model only.
- One heavy-tailed distribution; skewed data were not studied.
- Only `level = 0.95`.
- The statistic was chosen with the same simulations that describe its level and power, so
  the rates of the chosen one can look slightly better than they are. The differences that
  ruled out `full` and `centred` are far larger than the Monte Carlo error; those between
  the tails of the centred curves are not.

## Files

| File | Contents |
|---|---|
| `envelope_common.R` | design, variants, tests, fits, one replicate, definition of the stored values, checks against the installed package |
| `envelope_run.R` | runner of the main study |
| `envelope_summarise.R` | `results/summary.csv` and `results/limits.csv`; the columns are explained in its header |
| `envelope_missing.R` | missing-data study, runner and summary: `results_missing/summary.csv`, columns explained at `miss_summary()` |
| `envelope_missing_ml.R` | the same datasets fitted with plain ML, with the expected and the observed information for the complete ones, runner and summary: `results_missing_ml/summary.csv`, columns explained at `ml_summary_rows()` |
| `envelope_stability.R` | `results/stability_limits.csv` and `results/stability_tests.csv`, explained in its header |

## Running the studies

From the repository root. The scripts use the **installed** lavDiag and stop if its
helper functions differ from those in `R/` of the checkout. `<workers>` must be below
the number of cores that `parallelly::availableCores()` reports.

```sh
Rscript -e "devtools::install(upgrade = FALSE)"

# smoke runs: at most 3 replicates per cell or 5 seeds, written to results_smoke/,
# results_missing_smoke/ and results_missing_ml_smoke/; the runners end with the predicted
# time of the full run
Rscript dev/simulations/resid-qq-envelope/envelope_run.R run <workers> 3
Rscript dev/simulations/resid-qq-envelope/envelope_missing.R run <workers> 3
Rscript dev/simulations/resid-qq-envelope/envelope_missing_ml.R run <workers> 3
Rscript dev/simulations/resid-qq-envelope/envelope_stability.R <workers> 5

# main study
Rscript dev/simulations/resid-qq-envelope/envelope_run.R run <workers>
Rscript dev/simulations/resid-qq-envelope/envelope_run.R status
Rscript dev/simulations/resid-qq-envelope/envelope_summarise.R

# missing data (the run also writes the summary)
Rscript dev/simulations/resid-qq-envelope/envelope_missing.R run <workers>
Rscript dev/simulations/resid-qq-envelope/envelope_missing.R summary

# plain ML fits with missing data or the observed information (the run also writes the summary)
Rscript dev/simulations/resid-qq-envelope/envelope_missing_ml.R run <workers>
Rscript dev/simulations/resid-qq-envelope/envelope_missing_ml.R summary

# number of draws
Rscript dev/simulations/resid-qq-envelope/envelope_stability.R <workers>
```

All runners can be interrupted and restarted with the same command: finished cells are
skipped. Move the files in the results folders away after a change of the engine, the
variants or the tests; otherwise the old results are kept. (`envelope_run.R`,
`envelope_missing.R` and their summaries notice a different set of tests and stop with an
error, but nothing else.) `envelope_stability.R` measures times, so it should not run at
the same time as another job.

Every replicate sets its own seeds, so the results do not depend on the number of
workers.

## What is tracked in git

Scripts, this file, the summary tables (`*.csv` in the three results folders) and the
logs. The per-cell files (`*.rds`) and the smoke runs are ignored by `.gitignore` and exist
only on the machine that ran the studies; rerun the scripts to recreate them.

## Notes on the stored runs

- Windows 11, 6 physical and 12 logical cores, 10 workers, R 4.6.2, lavaan 0.7.4.
- **First full runs, nine tests** (without `ctail05` to `cout10`): main study 2026-12-22
  19:02 to 22:12, missing data 22:13 to 2026-12-23 00:25. They are not kept.
- **Stored runs, 14 tests.** Main study: started 2026-12-23 00:44, stopped at the
  maintainer's request after one cell, resumed 14:18, finished 18:07. `progress.log`
  therefore has two START lines. Missing data: 18:08 to 20:09. All values that both runs
  have in common are identical.
- At 16:55, during the main study, another session reinstalled lavDiag from `origin/main`
  through a git hook, which has been disabled since. The workers had loaded the package
  before and kept running. Every value shared with the first run is identical, and the
  final check against the package passed.
- The runs were made before the package had the argument `information` and the final
  statistic; the scripts then compared `full` with the package, which the CHECK lines of
  the logs show. The scripts were adapted afterwards. With the adapted scripts and the
  final package, replicates 1 to 4 of all 36 cells gave identical values (the 14 tests of
  every variant, the statistics per replicate and all z-statistics), the final checks
  passed, and the summary tables were reproduced byte for byte.
- Other work ran on the machine during the missing-data study, so its seconds per
  replicate (`sec`) are upper bounds.
- **Number of draws:** 2026-12-23 20:54 to 21:23, alone on the machine.
- **Plain ML:** 2026-12-23 21:28 to 22:13, alone on the machine, the six cells with the
  default fits. The four cells with the observed information in complete data were added
  afterwards, 23:15 to 23:37, with short scripts running at the same time.
  `progress.log` therefore has two START lines; the second run skipped the six cells, and
  their rows in `summary.csv` did not change. In between, `reference = "normal"` became an
  error in `resid_qq()` for four of the six (missing values). With the changed package and
  scripts, replicates 1 and 2 of the six cells gave identical values.

## References

- Myllymäki, M., & Mrkvička, T. (2024). GET: Global envelopes in R. *Journal of
  Statistical Software*, 111(3).
