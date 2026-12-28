# Error rates and power of `modification_indices()`

Developer material, not part of the built package (`dev/` is in `.Rbuildignore`).

**Status: finished on 2026-12-28.** The decision it supports is entry 40 of `dev/decisions.md`.

## Question

`modification_indices()` adds p-values, Holm-corrected p-values and the power of each test to the
modification indices of lavaan (`dev/decisions.md`, entry 40).

1. Do `p_value` and `p_adjusted` hold their level when the model is correct, for normal,
   heavy-tailed, incomplete and ordinal data, with the estimator that suits the data and with
   plain ML for heavy-tailed data?
2. Does `power` match the actual rejection rate for a misspecification of known size? How far off
   is the power from the unscaled index, which `lavaan::modindices(power = TRUE)` reports also for
   robust fits?

## Design

- **Population.** Eight items, two factors with four items each, all standardized loadings 0.7,
  factor correlation 0.4, item variances 1.
- **Fitted model.** The two-factor CFA with lavaan's defaults. It has 36 parameters that could be
  freed per group: 8 cross-loadings and 28 residual covariances.
- **Data.** Multivariate normal; multivariate t with 5 degrees of freedom, rescaled to the same
  covariance matrix; or ordinal, the normal variables cut at -0.8, 0.3 and 1.2 into four categories.
- **Level cells** (correct model):

  | Cell | Data | Estimator | N |
  |---|---|---|---|
  | `normal_ml_300` | normal | ML | 300 |
  | `normal_ml_2g` | normal, two groups with the same population | ML | 300 per group |
  | `t5_ml_300` | t(5) | ML | 300 |
  | `t5_mlr_300`, `t5_mlr_1000` | t(5) | MLR | 300, 1000 |
  | `t5_fiml_300` | t(5), 10% of the values missing completely at random | MLR, `missing = "ml"` | 300 |
  | `ord_wlsmv_300`, `ord_wlsmv_1000` | ordinal | WLSMV | 300, 1000 |

- **Power cells.** The same population plus a loading of 0.15 of item x5 on factor 1, which the
  fitted model omits; the residual variance of x5 is reduced so that its variance stays 1.
  `pow_normal_ml` (normal, ML), `pow_t5_mlr` (t(5), MLR), `pow_ord_wlsmv` (ordinal, WLSMV), N = 300.
- **Replicates.** 1000 per cell.
- **Seeds.** 10000 times the number of the dataset series (`data` in `mi_cells()`) plus the
  replicate. The cells `t5_ml_300`, `t5_mlr_300` and `t5_fiml_300` have the same series: they analyse
  the same data, the last one after deleting values.
- **Measures, level** (`level.csv`; alpha = .05, two groups separately): the mean share of parameters
  with p < .05 (`per_test`); the share of tables with at least one p < .05 without correction
  (`fwer_none`), with Holm (`fwer_holm`, the column `p_adjusted`) and with BH (`any_bh`, which under a
  correct model is also the false discovery rate); the per-test rate and the rate with Holm for the
  unscaled index `mi`.
- **Measures, power** (`power.csv`), for the row `f1 =~ x5`: the rejection rate of the uncorrected test
  (`rejected`), the mean of `power` with `delta` = 0.15 (`power`), the same with `delta` = the mean of
  `sepc.all` over the replicates (`power_at_mean_sepc`), and both computed from `mi`
  (`power_unscaled*`). The mean of `sepc.all` is reported because the expected value of the EPC need
  not be the omitted loading: the EPC approximates the change of one parameter with the others as
  estimated under the wrong model.
- **Monte Carlo standard errors** are in the columns `*_se`. Every measure is first computed per
  replicate, because the tests of one replicate depend on each other. With 1000 replicates the standard
  error of a rate of .05 is .007.
- **Fits that are not analysed.** Fits that did not converge and errors are counted in `runs.csv` and
  left out of the other tables. Improper solutions are analysed and counted.

lavaan restores the state of the random number generator when it finishes. Data generated inside the
call, as in `cfa(model, generate())`, are therefore identical in every replicate. `run.R` creates the
data before the call and stops if two replicates have the same indices.

## Running it

From the repository root. Each cell is one R process, which loads the code of the working tree with
`pkgload::load_all()`; lavDiag need not be installed. In a POSIX shell, with at most eight processes at
a time (not more than the machine has cores):

```sh
D=dev/simulations/modification-indices
Rscript $D/run.R | tr -d '\r' | xargs -P 8 -I{} Rscript $D/run.R {} 1000 $D/results
Rscript $D/summarise.R $D/results
```

`run.R` without arguments prints the ids of the cells. It does not overwrite a result file. For a trial
run use few replicates and the directory `results_smoke`, which git ignores.

## Results

Rates in percent, Monte Carlo standard errors in parentheses. All 11,000 fits converged without an error.

**Level** (`results/level.csv`). Share of the parameters with p < .05, and share of the tables with at
least one significant parameter:

| Cell | Tests, uncorrected | Tables, uncorrected | Tables, Holm | Tables, BH |
|---|---|---|---|---|
| `normal_ml_300` | 4.9 (0.1) | 73.3 (1.4) | 4.4 (0.6) | 4.9 (0.7) |
| `normal_ml_2g`, group 1 | 5.1 (0.2) | 74.3 (1.4) | 5.0 (0.7) | 5.1 (0.7) |
| `normal_ml_2g`, group 2 | 5.0 (0.1) | 75.9 (1.4) | 4.0 (0.6) | 4.5 (0.7) |
| `t5_mlr_300` | 4.7 (0.1) | 74.6 (1.4) | 2.7 (0.5) | 3.0 (0.5) |
| `t5_mlr_1000` | 4.7 (0.1) | 74.4 (1.4) | 3.2 (0.6) | 3.4 (0.6) |
| `t5_fiml_300` | 4.9 (0.1) | 77.8 (1.3) | 2.8 (0.5) | 3.0 (0.5) |
| `ord_wlsmv_300` | 5.3 (0.2) | 72.5 (1.4) | 5.7 (0.7) | 6.1 (0.8) |
| `ord_wlsmv_1000` | 5.2 (0.2) | 72.5 (1.4) | 4.9 (0.7) | 5.1 (0.7) |
| `t5_ml_300` | 18.3 (0.3) | 98.5 (0.4) | 49.0 (1.6) | 51.6 (1.6) |

- With an estimator that suits the data, the single tests hold their level, and Holm's correction keeps
  the familywise error rate at or below about 5%. Without a correction, about three of four correct
  models show at least one significant index.
- Plain ML with heavy-tailed data does not hold the level, and the correction does not repair it.
- The robust fits need the scaled index: from the unscaled one, tables with t(5) data and MLR have a
  significant index after Holm's correction in 49.0% (N = 300) and 61.4% (N = 1000) of the cases.

**Power** (`results/power.csv`). Rejection rate of the omitted cross-loading of .15 against the mean of
the computed power:

| Cell | Rejected | `power`, `delta` = .15 | `delta` = mean `sepc.all` | From the unscaled index, `delta` = .15 | Mean `sepc.all` |
|---|---|---|---|---|---|
| `pow_normal_ml` | 71.7 (1.4) | 67.1 (0.2) | 72.6 (0.2) | 67.1 (0.2) | 0.160 (0.002) |
| `pow_t5_mlr` | 41.9 (1.6) | 39.6 (0.4) | 45.6 (0.5) | 66.8 (0.3) | 0.165 (0.004) |
| `pow_ord_wlsmv` | 52.1 (1.6) | 47.5 (0.3) | 53.5 (0.3) | 49.4 (0.3) | 0.162 (0.003) |

- `power` is within 5 percentage points of the rejection rate. It is a little too low with `delta` = .15,
  because the mean of `sepc.all` is .160 to .165, and with that value it is a little too high.
- For t(5) data and MLR, the power from the unscaled index, which `lavaan::modindices(power = TRUE)`
  reports, is far too high.

## Limitations

- One small model with equal loadings, one size of misspecification and one omitted parameter. With
  several misspecifications the EPC of a single parameter can be biased (Saris et al., 2009, p. 574).
- The study looks at single tables. It does not cover sequences of model changes.
- The accuracy of `power` was studied for one parameter and N = 300 only.
- Only the t-distribution with 5 degrees of freedom stands for non-normal continuous data, and
  missing values are missing completely at random.

## What is tracked

`run.R`, `summarise.R`, this file, and from `results/` the tables `runs.csv`, `level.csv` and
`power.csv`. The per-replicate results `results/*.rds` are ignored by git (`dev/decisions.md`,
entry 24).

## Stored run

2026-12-28, AMD Ryzen 5 5600 (6 cores, 12 threads), Windows 11, R 4.6.2, lavaan 0.7-4, eight processes
at a time with `OMP_NUM_THREADS=1`. Versions and time per cell are in `results/runs.csv` (265 to 1000
seconds per cell). `with_message` counts replicates with a warning of lavaan: one
dataset, analysed in `t5_ml_300` and `t5_mlr_300`, with a negative estimated residual variance.
