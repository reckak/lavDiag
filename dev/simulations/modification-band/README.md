# Reference band or Holm's correction for modification indices

Developer material, not part of the built package (`dev/` is in `.Rbuildignore`).

**Status: finished (2026-12-29).** The study is the evidence for the decision
that `modification_plot()` keeps Holm's correction (`dev/decisions.md`, entry 50). The package is unchanged.

## Question

`modification_plot()` shows the largest modification indices in decreasing order. Filled points are
significant after Holm's correction. The indices of one table depend strongly on each other: the 54
indices of a CFA with three factors and nine items have a correlation matrix of rank 24, the degrees of
freedom of the model. Holm's correction ignores that.

1. Would a reference band by rank, like that of `hopper_plot()`, detect misspecified models more
   often than Holm's correction, at the same level?
2. If so, is it the use of the dependence or the shape of the band? A step-down test of the maximum
   uses the same joint distribution as the band but, like Holm, decides on single parameters.

## Joint distribution of the indices

A modification index is the square of z = sqrt(n) s / sqrt(v), with the score s of a fixed parameter
and its variance v. Take the model in which all fixed parameters are added, with the expected
information I partitioned into the added (1) and the free (2) parameters, and

    C = [ -I22^-1 I21 ; I ],   V = C' M C,   z_j = sqrt(n) s_j / sqrt(V_jj),   R = cov2cor(V).

M is the "meat" of lavaan for a robust fit (`lavaan:::lav_test_meat()`) and I otherwise. For a correct
model z is asymptotically N(0, R). This follows the source of `lavaan::modindices()` in lavaan
0.7-4: z_j^2 is `mi.scaled` for MLR and WLSMV and `mi` for ML. **`run.R` checks this in every
replicate**: the same parameters as `modification_indices()`, and z^2 equal to the tested index (relative
tolerance 1e-6, absolute 1e-8). A replicate that fails gets the status `mismatch` and is counted.

`mb_joint()` calls internal functions of lavaan. That is acceptable in a study only: code of the
package would have to use exported functions, and these scripts may fail with another version of lavaan.

## Methods

All methods analyse the same dataset, fit and draws, at the level alpha = .05. There are 1999 draws Z
from N(0, R), so that alpha (draws + 1) = 100 is a whole number. m is the number of indices and
|z_(1)| >= ... >= |z_(m)|. Probabilities are estimated by (1 + number of draws) / 2000.

| Method | Definition | Flagged parameters |
|---|---|---|
| `holm` | `p_adjusted` of `modification_indices()` | p < alpha, the filled points of `modification_plot()` |
| `maxt1` | single-step test of the maximum: p_j = P(max_k \|Z_k\| >= \|z_j\|) | p <= alpha |
| `maxt` | step-down version: p_(i) = max over l <= i of P(max_(k >= l) \|Z_(k)\| >= \|z_(l)\|), where Z_(k) belongs to the parameter with the k-th largest index | p <= alpha |
| `band15` | one-sided global envelope test of the 15 largest \|z\| by rank (all if m < 15), `.global_envelope()` with the extreme rank length measure, as in `hopper_plot()` | the points above the simultaneous limit at their rank |
| `band5` | the same with the 5 largest | the same |
| `chisq` | chi-square test of the model: `pvalue` for ML, `pvalue.scaled` for MLR (Yuan-Bentler) and WLSMV (scaled and shifted) | none; a global benchmark |

- `maxt1`: Hothorn, Bretz & Westfall (2008), Sec. 3.1, Eq. 5, and Sec. 3.2, p. 5 of the technical
  report (`dev/sources.md`). That stepwise extensions improve single-step procedures: ibid., pp. 5-6.
- `band15`, `band5`: Myllymäki & Mrkvička (2024), Definition 2.1 (p. 8) and Appendix A.2 (p. 36); see the
  documentation of `.global_envelope()` in `R/resid_reference_helpers.R`.
- The smallest p-values of `maxt1` and `maxt` are the same, so their global decisions are always equal.
  They can differ in the number of flagged parameters only.
- The band compares the points in the order of the rows of `modification_indices()`.
- p-values that are multiples of 1/2000 are compared with alpha as whole numbers.

**A point above the band is not a test of that parameter.** The band is one joint test of the whole
model. Its points above the limit show at which ranks the indices are larger than those of a correct model.
`holm`, `maxt1` and `maxt` decide on single parameters. "Detected" below means "flagged" for all of
them, but the statement behind it is weaker for the band.

## Design

- **Models** (one group; loadings .7, factor and item variances 1):

  | Model | Structure | Indices | df |
  |---|---|---|---|
  | `one6` | one factor, 6 items | 15 | 9 |
  | `three9` | three factors with 3 items each, correlations .4 | 54 | 24 |
  | `chain9` | f1 -> f2 -> f3 with 3 items each, standardized paths .5 | 59 | 25 |
  | `five20` | five factors with 4 items each, correlations .3 | 270 | 160 |

  `chain9` has equivalent modifications with identical indices: `f3 ~ f1`, `f1 ~ f3`, `f2 ~ f3`,
  `f1 ~~ f3` and `f2 ~~ f3`, and six pairs of a cross-loading on f2 and a residual covariance (for
  example `f2 =~ x1` and `x2 ~~ x3`). In the other models no two indices are identical.
- **Data and estimators:** `normal`, multivariate normal, ML; `t5`, multivariate t with 5 degrees of
  freedom, rescaled to the same covariance matrix, MLR; `ord`, the normal variables cut at -0.8, 0.3
  and 1.2 into four categories, WLSMV.
- **Scenarios:** `null`, the fitted model is correct, N = 300 and 1000 (24 cells); `one`, one omitted
  parameter, N = 300 (12 cells); `several`, several smaller ones, N = 300 (12 cells).
- **Sizes of the omitted parameters.** Standardized loadings and paths; for `~~` residual covariances,
  which are on the scale of correlations because the item variances are 1. The residual variances are
  reduced so that every item variance stays 1, and in `chain9` the disturbance of f3 so that its variance
  stays 1. All populations are positive definite (`check.R`).

  | Model | `one` | Pilot | `several` | Pilot |
  |---|---|---|---|---|
  | `one6` | `x1 ~~ x2` .10 | .458 | `x1 ~~ x2` .07, `x3 ~~ x4` .07 | .444 |
  | `three9` | `f1 =~ x4` .22 | .552 | `f1 =~ x4` .15, `x2 ~~ x5` .10, `x3 ~~ x9` .10 | .490 |
  | `chain9` | `f3 ~ f1` .28 | .488 | `f3 ~ f1` .20, `x2 ~~ x5` .09, `x3 ~~ x9` .09 | .490 |
  | `five20` | `f1 =~ x5` .20 | .508 | `f1 =~ x5` .15, `x2 ~~ x10` .10, `x7 ~~ x15` .10, `x12 ~~ x18` .10 | .540 |

  "Pilot" is the share of tables with at least one significant index after Holm's correction, with
  normal data, ML, N = 300 and 500 replicates per size (standard error .022). `pilot.R` tried two to four
  sizes per model and scenario, with other seeds than the study (`results_pilot/pilot_*.csv`), and the
  sizes were chosen for a rate between .4 and .6. The other data types use the same sizes.
- **Replicates:** 2000 per `null` cell, 1000 per other cell, 72,000 in total.
- **Seeds:** data 10000 times the number of the cell (`data` in `mb_cells()`) plus the replicate,
  draws 1000000 more. They do not depend on the split into tasks. The cells do not share datasets.
- **Order of the steps:** lavaan restores the state of the random number generator when it finishes and
  evaluates its arguments lazily. The data are therefore created before the call, and `summarise.R`
  stops if two replicates of a cell have the same largest index.

## Measures

One row per replicate and method (`methods` in the `.rds` files): the global decision (`reject`) and
p-value (`p`); the number of flagged parameters (`n_flagged`); whether each omitted parameter is flagged
(`detect_1` to `detect_4`, in the order of the table above); the number of flagged parameters that are not
among the omitted ones (`n_other`), and how many of these have the same index as an omitted one
(`n_equivalent`, `chain9` only).

`n_other` **is not a number of errors.** In a misspecified model the omitted parameter also shifts
other indices, and equivalent parameters cannot be told apart by the data.

`summarise.R` writes four tables. Columns that end in `_se` are Monte Carlo standard errors; with 2000
replicates the one of a rate of .05 is .005, with 1000 replicates the one of a rate of .5 is .016.

- `runs.csv`: replicates by status, missing replicates, improper solutions (analysed and counted),
  replicates with a warning, bands whose p-value and points disagree (`band_disagree`, must be 0),
  replicates without a scaled chi-square statistic (`chisq_missing`), number of indices, rank of R, time,
  versions.
- `level.csv` (`null`): rejection rate and mean number of flagged parameters per method. `share_p05` is the
  share of indices with an uncorrected p < .05, the same for all methods; it should be near .05.
- `power.csv` (`one`, `several`): rejection rate; detection, as the mean over the omitted parameters
  (`detect`), of at least one of them (`detect_any`) and of each; means of `n_flagged`, `n_other` and
  `n_equivalent`.
- `paired.csv` (all cells): the difference of each method to `holm` on the same datasets, in rejection and
  in detection, with the standard error of the paired difference and the numbers of replicates in which
  only one of the two rejects, or one of the two detects more.

Replicates that did not converge, ended in an error or have the status `mismatch` are counted in
`runs.csv` and left out of the other tables. For MLR with t(5) data, lavaan sometimes
returns no scaled chi-square statistic, because the estimated scaling factor is negative (60 of 24,000
replicates with t(5) data, 11 of them with N = 1000). Such a replicate is left out of the rows of `chisq`
only, whose `reps` is then smaller.

## Running it

From the repository root, in a POSIX shell, with at most eight processes at a time (not more than the
machine has cores). Each task is one R process, which loads the code of the working tree with
`pkgload::load_all()`; lavDiag need not be installed.

```sh
export OMP_NUM_THREADS=1
D=dev/simulations/modification-band
Rscript $D/check.R
Rscript $D/run.R | tr -d '\r' | xargs -P 8 -I{} sh -c "Rscript $D/run.R {} $D/results"
Rscript $D/summarise.R $D/results
```

`run.R` without arguments prints the tasks of the full study, `<cell> <first replicate> <last
replicate>`, slow ones first. A task whose file exists is skipped, so the same command continues a run that
was stopped. `summarise.R` stops if a replicate occurs twice and reports missing ones.

A trial run with 4 replicates of every cell, in a directory that git ignores:

```sh
Rscript $D/run.R | tr -d '\r' | cut -d ' ' -f 1 | sort -u |
  xargs -P 6 -I{} sh -c "Rscript $D/run.R {} 1 4 $D/results_smoke"
Rscript $D/summarise.R $D/results_smoke
```

Time of the full study: 95 minutes with eight processes ("Stored run"). The estimate before the run was
65 to 85 minutes (extrapolated from 30 or 60 replicates per null cell, with six processes on an AMD Ryzen 5 5600
with 6 cores and 12 threads). The 12 cells of `five20` take about half of it. The 180 tasks take 2 to 7
minutes each.

`check.R` (about a minute) tests the populations, z^2 against `lavaan::modindices()` for the four models
and three estimators, R against the correlations of z over simulated datasets, the tests of the maximum
against a naive implementation, the ordered draws against `.resid_reference_curves()`, and that one task
and two tasks give identical results. If mvtnorm is installed, it also compares probabilities of the
maximum with numerical integration.

## Results

All numbers are from `results/level.csv`, `power.csv` and `paired.csv`, unless another file is named.

**Short answer.** The band is no general improvement over Holm's correction. Its clear gain in rejections
is limited to `chain9`, where identical indices of equivalent parameters fill the first ranks. The
step-down test of the maximum (`maxt`) detects a little more than Holm in every cell. So the dependence of
the indices is worth a small gain, and the shape of the band is not what brings it.

### Level

Rejection rate for correct models, mean over the four models (standard error of one cell about .005):

| Data | N | `holm` | `maxt` | `band15` | `band5` | `chisq` |
|---|---|---|---|---|---|---|
| normal, ML | 300 | .045 | .053 | .048 | .048 | .062 |
| normal, ML | 1000 | .040 | .048 | .051 | .048 | .054 |
| t(5), MLR | 300 | .030 | .037 | .024 | .028 | .362 |
| t(5), MLR | 1000 | .033 | .041 | .028 | .034 | .208 |
| ordinal, WLSMV | 300 | .058 | .070 | .064 | .068 | .049 |
| ordinal, WLSMV | 1000 | .047 | .057 | .056 | .056 | .050 |

- With normal data all four methods for the indices hold the level: .033 to .060 per cell.
- With t(5) data they are conservative, most of all in `five20` at N = 300 (`holm` .021, `band15` .011).
- With ordinal data and N = 300 they reject somewhat too often in `five20`: `holm` .075, `maxt` .083,
  `band15` .082, `band5` .090. At N = 1000 the rates there are .054 to .067.
- The uncorrected tests reject .047 to .054 of the parameters (`share_p05`).
- `chisq` rejects .101 to .737 of the correct models with t(5) data and is no benchmark there.

### Misspecified models, N = 300

Means over the six cells of a model (three data types, `one` and `several`):

| Model | Measure | `holm` | `maxt` | `band15` | `band5` |
|---|---|---|---|---|---|
| `one6` | rejected | .288 | .304 | .266 | .312 |
| `three9` | rejected | .292 | .320 | .319 | .330 |
| `chain9` | rejected | .356 | .401 | .557 | .527 |
| `five20` | rejected | .286 | .301 | .286 | .299 |
| `one6` | omitted parameters detected | .164 | .171 | .128 | .181 |
| `three9` | omitted parameters detected | .148 | .160 | .166 | .170 |
| `chain9` | omitted parameters detected | .195 | .216 | .347 | .295 |
| `five20` | omitted parameters detected | .152 | .158 | .147 | .155 |
| `one6` | other parameters flagged per table | .14 | .16 | .69 | .50 |
| `three9` | other parameters flagged per table | .27 | .31 | 1.61 | .71 |
| `chain9` | other parameters flagged per table | 1.01 | 1.16 | 4.02 | 1.43 |
| `five20` | other parameters flagged per table | .10 | .11 | .95 | .39 |

Differences to `holm` on the same datasets, in the 18 cells without `chain9`. "Higher" and "lower" count
the cells in which the difference is larger than two of its standard errors:

| Method | Rejection: mean, range | higher / lower | Detection: mean, range | higher / lower |
|---|---|---|---|---|
| `maxt` | +.020, +.006 to +.037 | 18 / 0 | +.008, +.003 to +.026 | 17 / 0 |
| `band15` | +.002, -.041 to +.057 | 6 / 5 | -.007, -.121 to +.084 | 8 / 7 |
| `band5` | +.025, -.020 to +.056 | 11 / 2 | +.014, -.065 to +.070 | 11 / 3 |

- **The band against Holm.** With normal data the band does better with several small misspecifications in
  the larger models and worse with a single one: in `one_five20_normal_300` `band15` detects the omitted loading in .389 of
  the datasets, `holm` in .490. This fits its construction, which compares many ranks at once. With t(5)
  data and `five20` both bands reject less often than Holm.
- **More flagged parameters.** The band also flags many more parameters that were not omitted: 4 to 10 times
  as many as `holm` for `band15`, 1.4 to 3.9 times for `band5`. Many of these may have real misfit caused
  by the omitted parameter, but they are not what a user should change.
- **`chain9`.** The gain of the band is large here (rejection up to +.277), and it comes with a defect. The
  five parameters equivalent to `f3 ~ f1` have identical indices, but the limit of the band depends on the
  rank. In the cells with one omitted parameter, `band15` and `band5` flag some of these five and not the
  others in .277 to .418 of the datasets (computed from the per-replicate results). Which ones they flag
  depends on rounding errors. `holm`, `maxt1` and `maxt` never do this.
- **`maxt` against Holm.** Never worse, and better by a small amount. The largest gains are in `chain9` with
  ordinal data (rejection .502 against .436, detection .317 against .277). `maxt1` and `maxt` differ by at
  most .004 in detection.

### What follows

The maintainer decided to keep Holm's correction (`dev/decisions.md`, entry 50):

- No band in `modification_plot()`: no reliable gain, a weaker statement per point, and arbitrary marks for
  equivalent parameters.
- No `maxt` either. It would be the better way to use the dependence, but its gain of about .02 in rejections
  does not justify draws, a seed and a joint distribution that at present needs internal functions of lavaan.

## Limitations

- Models with equal loadings, one size of each misspecification, and N = 300 for the power.
- The sizes were chosen for Holm's correction with normal data and ML. With other data its power is
  different, and the comparison between data types is not one of equal difficulty.
- The study looks at single tables, not at sequences of model changes.
- Identical indices (`chain9`) have an arbitrary order, decided by rounding errors, while the limit of
  the band depends on the rank. The band can therefore flag one of two equivalent parameters and not the
  other. The detection of `f3 ~ f1` by the band depends on this; `n_equivalent` shows its extent.
  `holm`, `maxt1` and `maxt` give equivalent parameters the same p-value, up to rounding errors.
- R and the draws rest on the asymptotic distribution at the estimated parameters; the null cells show
  how good this is at N = 300 and 1000.
- `chisq` is no valid benchmark for the t(5) data. The scaled test of MLR rejects far too many correct
  models there: in a trial with `chain9` and N = 300 it rejected .28 of 200, against .065 for the scaled test
  of `estimator = "MLM"` on the same data. Compare it with the other methods only where its rate in
  `level.csv` is near .05.
- Only one distribution stands for non-normal continuous data. Missing values and several groups are not
  covered.

## What is tracked

`common.R` (design, populations, joint distribution, methods), `run.R`, `summarise.R`, `check.R`,
`pilot.R`, this file, the tables `results_pilot/pilot_*.csv`, and from `results/` the tables `runs.csv`,
`level.csv`, `power.csv` and `paired.csv`. The per-replicate results `results/*.rds` are ignored by git
(`dev/decisions.md`, entry 24).

## Stored run

- 2026-12-29, 12:19 to 13:54 local time (95 minutes), eight processes on an AMD Ryzen 5 5600 (6 cores, 12
  threads) under Windows 11, 12.2 hours of process time. Other programs ran at the same time. R 4.6.2,
  lavaan 0.7-4 from CRAN, lavDiag 0.2.0.9000 (`main` at d225f38).
- 72,000 replicates, none missing, 71,997 analysed, no errors (`results/runs.csv`). Two did not converge
  (`null_five20_t5_1000`, replicate 1910; `several_chain9_t5_300`, replicate 766).
- One replicate has the status `mismatch` (`several_five20_t5_300`, replicate 634). Its solution is
  improper: the covariance matrix of the factors is not positive definite. `lavaan::modindices()` returns
  268 of the 275 parameters that `mb_joint()` finds; the 268 common indices are equal. The other seven
  have indices below .08. The replicate is left out.
- 35 improper solutions were analysed. `band_disagree` is 0 in every cell.
- 60 of the 24,000 replicates with t(5) data have no scaled chi-square statistic (`chisq_missing`).
