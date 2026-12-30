# Scaled chi-square difference tests

Developer material, not part of the built package (`dev/` is in `.Rbuildignore`).

**Status: finished (2026-12-30).** Evidence for the method `"satorra.2000"` of the difference tests of
`constraint_tests(refit = TRUE)` and `compare_fit()` (`dev/decisions.md`, entry 67).

## Question

`constraint_tests(refit = TRUE)` and `compare_fit()` compare models with `lavaan::lavTestLRT()`. For fits with the
estimator `"MLR"` its default method is `"satorra.bentler.2001"`. In one example the release of a
loading in one group gave 10.01 with this method, 3.96 with `"satorra.2000"`, 4.02 for the scaled score test and
3.17 without scaling. Which of the scaled tests is reliable, for one and for several degrees of freedom?

## Cause in the example

The default method divides the difference of the unscaled statistics by
`cd = (d0 * c0 - d1 * c1) / (d0 - d1)`, with the degrees of freedom `d` and the scaling factors `c` of the two
models. With d0 = 96 and d1 = 95, a small difference between c0 = 0.9778 and c1 = 0.9847 is multiplied by about 95,
so cd = 0.316 and 3.165 / 0.316 = 10.01. If cd is negative there is no scaled test, and lavaan returns the
unscaled one with a warning.

## Design

- Correct model: three factors with three indicators each (standardized loadings .7, correlations .3), three
  groups of 100 cases, estimator `"MLR"`. Normal data, and heavy tails (multivariate t with 5 degrees of freedom).
  Level .05.
- One released parameter: loadings and intercepts are equal across the groups, and the loading of `x3` is released
  in one group (1 degree of freedom, the model has 96). 440 datasets per distribution.
- All loadings: equal against free loadings (12 degrees of freedom). 450 other datasets per distribution.
- `raw`: unscaled difference; `sb`: `"satorra.bentler.2001"`; `s2000`: `"satorra.2000"`; `score`: scaled score
  test of `lavTestScore()`. With several degrees of freedom `"satorra.2000"` has two forms: `shift`, scaled and
  shifted (default of lavaan), and `mean`, with `scaled.shifted = FALSE`. With one they are the same.

## Results: one released parameter

`summary.csv`, computed from `datasets.csv` (one row per dataset). Without the datasets that have no scaled test
with the default method:

| Data | Test | Rejected | Mean | Largest | Other decision than the score test |
|---|---|---|---|---|---|
| normal | `raw` | .045 | 0.97 | 8.1 | .018 |
| normal | `sb` | .052 | 1.01 | 12.4 | .016 |
| normal | `s2000` | .048 | 0.94 | 7.9 | .007 |
| normal | `score` | .045 | 0.95 | 8.2 | |
| heavy tails | `raw` | .153 | 1.99 | 16.7 | .102 |
| heavy tails | `sb` | .097 | 1.97 | 144.4 | .056 |
| heavy tails | `s2000` | .058 | 0.96 | 11.8 | .016 |
| heavy tails | `score` | .056 | 0.99 | 9.5 | |

- With normal data all tests hold the level.
- With heavy tails the default method rejects about twice as many correct models as it should. Of the 431 datasets,
  20 are rejected by `sb` only and 3 by `s2000` only. In 6 datasets the statistic is above 20.
- In 9 of 440 datasets with heavy tails the scaling factor is negative, so that the default method has no scaled test.
- `s2000` and the score test hold the level and nearly always agree.

## Results: all loadings

`summary_loadings.csv`, computed from `datasets_loadings.csv`. With heavy tails 16 datasets have no result (no
convergence or an error of lavaan), and 3 have no scaled test with the default method.

| Data | Test | Rejected | Mean (12 expected) | Largest |
|---|---|---|---|---|
| normal | `raw` | .069 | 12.6 | 33.8 |
| normal | `sb` | .058 | 12.2 | 34.6 |
| normal | `shift` | .040 | 12.0 | 32.0 |
| normal | `mean` | .049 | 12.0 | 32.8 |
| heavy tails | `raw` | .626 | 27.1 | 107.6 |
| heavy tails | `sb` | .204 | 16.8 | 349.3 |
| heavy tails | `shift` | .037 | 12.1 | 45.8 |
| heavy tails | `mean` | .056 | 12.0 | 54.3 |

- The problem of the default method is not limited to one degree of freedom: with heavy tails it rejects .204 of the
  correct models.
- Both forms of `"satorra.2000"` hold the level. `shift` is slightly conservative, within or close to the Monte Carlo
  error. It is the default of lavaan and the test that lavaan uses for WLSMV.

## Limitations

- One model, one sample size (100 cases per group), two distributions, no misspecification, no power. The standard
  error of a rejection rate of .05 is .010.
- Not studied: WLSMV, for which lavaan uses `"satorra.2000"` by default, FIML, and larger samples, where the methods
  should differ less.

## Files and run

`run.R` (one released parameter) and `run_loadings.R` (all loadings) run one process each; `summarise.R` writes the
CSV files. The `.rds` files in `results/` are not tracked.

```sh
Rscript dev/simulations/scaled-difference-test/run.R 1    # likewise 2, 3 and 4
Rscript dev/simulations/scaled-difference-test/run_loadings.R 1    # likewise 2 to 6
Rscript dev/simulations/scaled-difference-test/summarise.R
```

Stored run: 2026-12-30, Windows desktop computer, R 4.6.2, lavaan 0.7-4; 4 processes with 110 datasets per
distribution, 7.5 minutes, and 6 processes with 75, 10 minutes. It was made with prototypes of the scripts; the
cleaned scripts give the same numbers (checked for the first 10 and 6 datasets of process 1).
