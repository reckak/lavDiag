# Computing time of the residual functions

Developer material, not part of the built package (`dev/` is in `.Rbuildignore`).

For large models with missing values, the residual functions spend a considerable part of
their time in `lavaan::lavResiduals()`. This study measures what two changes save. Neither
changes a value that a function returns.

1. `resid_cor()` calls `lavResiduals()` with `summary = FALSE`, and `resid_corrplot()`,
   which draws the residuals only, also with `se = FALSE, zstat = FALSE`. For its summary,
   lavaan computes the covariance matrix of all residuals once more.
2. If the requested reference is not available, `resid_qq()`, `hopper_plot()` and
   `resid_reference()` look for one that works and name it in the error. They now try the
   other references without comparing the standard errors with those of lavaan, and for the
   hopper table without lavaan's table of standard errors (`dev/decisions.md`, entry 34).

## Question

How long do calls that work and calls that end in an error take before and after the two
changes?

## Design

- **States.** Before: commit `edd83f3` of `main`. After: the pull request that adds this
  study.
- **Model and data.** Three factors with ten normal indicators each, N = 500: the first
  dataset of the cell `p30_normal_null_N500` of `../hopper-reference/extended_common.R`.
  Complete, and with 5% and 15% of the values of every indicator removed completely at
  random (238 and 484 patterns of missing values). Fitted with ML; the incomplete datasets
  with `missing = "ml"`.
- **Calls that work.** `resid_cor()`, `resid_corrplot()`, and `hopper_plot()`, `resid_qq()`
  and `resid_reference()` with `reference = "robust"` and their defaults.
- **Calls that end in an error.** `hopper_plot()` and `resid_reference()` with
  `reference = "normal", information = "observed"`, a combination that does not exist.
  `resid_qq()` with `reference = "normal"`, which it does not offer for fits with missing
  values; for complete data, where this works, the combination above.
- **Not measured separately.** `resid_reference(plot = "qq")` runs the same internal function
  as `resid_qq()`.
- **Measurement.** Elapsed seconds of the call, one R process, no parallel workers. The plots
  of `ggplot2` are created but not drawn; `resid_corrplot()` draws on a null device. Every
  call runs once on a small model first, so that loading packages is not measured. Five
  repetitions for the complete data, one for the incomplete ones.

## Results

Seconds, from `before.csv` and `after.csv` (column `seconds`; for the complete data the
median of the five repetitions):

| Call | Complete | 5% missing | 15% missing |
|---|---|---|---|
| `resid_cor()` | 0.65 → 0.39 | 9.70 → 5.62 | 19.83 → 12.13 |
| `resid_corrplot()` | 0.64 → 0.02 | 9.58 → 0.02 | 19.56 → 0.01 |
| `hopper_plot()` | 2.34 → 2.08 | 24.64 → 20.42 | 47.98 → 41.14 |
| `resid_qq()` | 2.87 → 2.60 | 24.57 → 20.91 | 50.02 → 43.75 |
| `resid_reference()` | 2.35 → 2.06 | 25.08 → 21.64 | 49.39 → 38.81 |
| `hopper_plot()`, error | 1.31 → 0.27 | 22.11 → 3.88 | 45.00 → 7.03 |
| `resid_qq()`, error | 1.38 → 0.71 | 26.29 → 14.45 | 53.93 → 26.13 |
| `resid_reference()`, error | 1.27 → 0.27 | 21.86 → 3.70 | 44.62 → 7.14 |

- `resid_cor()` takes about 40% less time, and `resid_corrplot()` hardly any.
- Calls with a reference that work take 9 to 21% less. They still need the standard errors of
  lavaan twice, for the residuals and for the comparison, the covariance matrix of the
  residuals and the simulated curves.
- Errors of `hopper_plot()` and `resid_reference()` take about 80% less time, those of
  `resid_qq()` about half. The Q-Q plot needs the standard errors of lavaan to know whether a
  reference works, the hopper table does not.
- Before, an error could take longer than a call that works (`resid_qq()`, incomplete data).

## Limitations

- One computer, one size of the model and of the sample, one dataset. The shares depend on
  all of them: the time of `lavResiduals()` grows with about the cube of the number of moments
  (see `.resid_ref_max_moments` in `R/resid_reference_helpers.R`).
- One repetition for the incomplete data. `hopper_plot()` and `resid_reference()` do almost
  the same work, so that the difference between their times shows how much a single
  measurement varies: up to 6%.
- The two changes were measured together. In the calls with an error both contribute.
- Only ML with standard errors that are not robust. With robust ones, the comparison with
  lavaan needs no second call of `lavResiduals()`.

## Files

| File | Contents |
|---|---|
| `timing.R` | the measurement; its arguments are the directory of the package source and the output file |
| `before.csv`, `after.csv` | one row per measured call: `data`, `patterns` (of missing values), `call`, `outcome` (`works` or `error`), `repetition`, `seconds` |
| `before.log`, `after.log` | output of the script, with the versions and the time of the run |

All of them are tracked in git.

## Running the study

From the repository root. The script loads the package source with `pkgload::load_all()`; an
installed lavDiag is not used. Run nothing else at the same time. The data and the simulated
curves have fixed seeds.

```sh
# a copy of the state before, outside the repository
mkdir <directory>
git archive edd83f3 R DESCRIPTION NAMESPACE | tar -x -C <directory>

Rscript dev/simulations/reference-timing/timing.R <directory> dev/simulations/reference-timing/before.csv > dev/simulations/reference-timing/before.log
Rscript dev/simulations/reference-timing/timing.R . dev/simulations/reference-timing/after.csv > dev/simulations/reference-timing/after.log
```

## Notes on the stored run

- Windows 11, AMD Ryzen 5 5600 (6 physical and 12 logical cores), R 4.6.2, lavaan 0.7.4.
- 2026-12-24, 15:17 to 15:28 (before) and 15:28 to 15:34 (after). A check every ten seconds
  found no other R process.
