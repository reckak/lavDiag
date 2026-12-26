# Reference for the fit of single items

Developer material, not part of the built package (`dev/` is in `.Rbuildignore`).

**Status: the scripts are written and checked; the full study has not been run.** This file
holds the design, the pilot, the checks of the code and the timings. The section "Results" is a
placeholder.

## Question

`item_data()` compares the model-implied curve of an item with an empirical curve and gives no
reference for how large their disagreement is under a correct model. A cheap test could compare
the residuals y - E[y | scores], averaged in bins of cases and summarized per item, with those of
datasets simulated from the fitted model **with the parameters fixed at their estimates, without
refitting the model**. Does this reference hold the nominal level of 5% for a correct model, how
much power does it have, and which form of the statistic should be used? How much of the
difference from the nominal level and from the best possible power disappears when the model is
refitted to every simulated dataset?

## Design

- **Models.** One factor with 4, 6 or 12 items; three factors with 3 items each and correlations
  of 0.3. Standardized loadings evenly spaced from 0.5 to 0.8 over the items of a factor. N = 300
  or 1000. Continuous items (ML with a mean structure) or items with three equally likely
  categories, coded 1, 2, 3 (WLSMV, delta parameterization).
- **Data.** Correct model, or one misfitting item, always the last item of the first factor
  (loading 0.8), y* = its systematic part + e:
  - `quadratic`: a eta + b (eta^2 - 1) / sqrt(2) with a^2 + b^2 = 0.64, as in `../pv_misfit.R`;
    size = b^2 / 0.64, the share of the systematic variance that is quadratic;
  - `ceiling`: 0.8 min(eta, size);
  - `crossload` (three factors only): 0.8 eta_1 + size eta_2.

  The fitted model is always the linear one without the cross-loading. 52 cells (`fi_cells()` in
  `common.R`).
- **Scores.** `ml`: `factor_scores()` with its defaults; `pv`: `plausible_values()` with 5 draws,
  statistics pooled over the draws (root of the mean squared RMSD, mean of Q1); `pv1`: the first
  draw only; `true`: the true latent values, observed statistics only.
- **Statistics** (`binned_stat.R`): RMSD of the mean residuals and Q1, the sum of the squared
  standardized mean residuals; 5, 10, 20 or `"auto"` bins, max(2, min(20, floor(N / 50), number of
  distinct values)); bins of cases or a sliding window; cases ordered by the prediction or by the
  score of the item's factor. 32 variants.
- **References.** R datasets of N cases (replicates) simulated from the fitted model. Scores (new
  plausible values too), predictions and statistics are computed by the same package functions,
  - `fixed`: with the parameters of the observed fit;
  - `refit`: with the parameters of the same model fitted to the replicate.

  Both use the same replicates, so that they are paired. The refit reference was added after a
  preliminary run (119 replicates, not stored) in which the fixed one rejected correct models in
  only 0.3 to 3.4% of the cases and had less power than the test below. p = (1 + number of replicates >= observed) / (R + 1). R is the
  smallest number, at least 99, at which Holm's correction over the items can reject at all
  (1 / (R + 1) <= 0.05 / items): 99, 119, 179 and 239 for 4, 6, 9 and 12 items.
- **Test with the exact null distribution**, the benchmark for power: its critical value is the
  95% quantile of the observed statistic of the same item over the datasets with the correct model.
- **Seeds.** Every cell and dataset has its own seed (`fi_seed()`); all scores and statistics use
  the same datasets. Within a dataset, the observed statistics, the replicates with the fixed
  reference, and the refit reference have seeds of their own, so that neither reference depends on
  whether the other one is computed. Results do not depend on the number of workers or on the size
  of the blocks between two saves. They depend on R, since one stream of random numbers gives all
  replicates of a dataset.
- **Datasets that are not analysed**: no convergence, an improper solution (plausible values need a
  proper one) or an absent category. `datasets.csv` counts them.

Prediction and score order the cases of these models in the same way, because every item loads on
one factor and all loadings are positive. `summary.csv` therefore has one row, `by = "both"`,
where the two give identical values. The study cannot decide between them.

## Reference with fixed parameters

The functions of the package read the data of a fit from its data slot. `fi_with_data()` replaces
this slot and leaves everything else as it is; it costs nothing, and lavaan computes no sample
statistics. With fixed parameters the cases do not influence each other, so that

- many replicates are stacked in one object,
- every distinct pattern of ordinal responses is scored once per dataset,
- one call of `augment()` serves all draws.

`fi_fixed_object()` builds the same object through the interface of lavaan: a parameter table
without free parameters, fixed at the estimates, `se = "none"`, `test = "none"` and
`optim.force.converged = TRUE` (lavaan reports a model without free parameters as not converged,
and the package refuses it).

`check.R` compares them for all designs with N = 300 and for 6 ordinal items with N = 1000
(`check.log`):

| Comparison | Largest absolute difference of scores, plausible values, `augment()` and statistics |
|---|---|
| Object with fixed parameters against the original fit, observed data | 0 |
| `fi_with_data()` against that object, two replicates | 0 |
| Shortcuts above against plain calls | 0 |
| Control: one loading changed by 1e-6 | 2.7e-06 |

It also checks `item_bin_stat()` against values computed by hand, the fast code of the study
against `item_bin_stat()` (relative difference up to 4.4e-15), the moments of simulated data
against lavaan's model-implied ones, and p-values against a plain loop over the replicates.

**A replicate that lacks a category** cannot be used: `lavaan()` accepts it with obscure warnings,
and the re-scoring of extreme scores fails with a warning, so that the ML scores are kept. Such a
replicate is drawn again and counted (`fixed_redrawn` in `datasets.csv`). An observed dataset
without the category is not analysed either, so both sides have the same condition. With three
equally likely categories and N >= 300 this practically never happens; `check.R` provokes it with a
category of probability 0.00135 (109 datasets drawn again for 50 kept ones, 100 expected).

## Reference with refitted models

`fi_reference_refit()` treats every replicate like an observed dataset: it fits the model, and
computes scores, plausible values, predictions and statistics from this fit. Nothing can be
stacked or shared between replicates, except that each distinct ordinal pattern is scored once
within a replicate.

- **Fit.** The call of the observed fit, but without standard errors, tests and baseline model. The
  estimates are identical (difference 0) and the fit takes about two thirds of the time. Starting
  values from the observed fit are not used: they save no time and change the estimates slightly
  (up to 2e-06).
- **Replicates that cannot be used.** The rules are those for observed datasets (`fi_try_fit()`):
  a missing category, an error of lavaan, no convergence, an improper solution. Such a replicate is
  replaced by a new one simulated from the observed fit, and counted by reason (`refit_redrawn` in
  `datasets.csv`). The two references then differ in this replicate. This matters for the
  three-factor model: where improper solutions are frequent, the reference is conditional on a
  proper solution, as the analysis of the observed dataset is.

`check.R` (sections 7 and 8, `check.log`) compares it with plain calls: the full fit of each
replicate, the package functions on that fit, one `augment()` per draw, `item_bin_stat()`, and
pooling by hand; ML scores, plausible values and first draw, all 32 variants, 3 replicates, 6 items
and three factors, continuous and ordinal, N = 300. The largest relative difference is 4.7e-15. It
also checks that replicates are drawn again and counted, and that references computed in separate
runs equal those computed together.

## Another lavaan

`lavPredict()` of lavaan 0.7-4 scores ordinal items slowly. The maintainer's fork,
<https://github.com/reckak/lavaan>, commit `fc0401c` (version 0.7-4.3533, based on the master branch
of lavaan), finds the ML scores of all response patterns at once by Newton-Raphson. `SIM_LAVAAN_LIB`,
the path of a library that holds such a lavaan, makes the main process and all workers use it. The
default library stays as it is:

```sh
git clone https://github.com/reckak/lavaan lavaan_fork && git -C lavaan_fork checkout fc0401c
mkdir lavaan_lib && R CMD INSTALL --library=lavaan_lib lavaan_fork
SIM_LAVAAN_LIB=/path/to/lavaan_lib SIM_CELLS=_ord_ Rscript dev/simulations/item-fit-reference/run_study.R
```

- **Record.** `progress.log` and every cell hold the version and whether it came from
  `SIM_LAVAAN_LIB`; `summary.csv` and `datasets.csv` have a column `lavaan`. A run stops before it
  computes anything if one of its cells was stored with another version. Cells stored without a
  version are from lavaan 0.7-4 of the default library. The commit is not recorded, only the version.
- **Codes 1, 2, 3.** Since commit 5e80114, the master branch of lavaan, and so the fork, matches the
  values of ordinal items in `lavPredict(newdata = )` by label. `factor_scores()` passes the codes
  1..K there when it scores extreme cases again. With data coded 0, 1, 2 this fails, a warning is
  given and the extreme ML scores are kept. The data of the study are therefore coded 1, 2, 3. The
  pilot and older smoke runs used 0, 1, 2. With lavaan 0.7-4 the codes make no difference beyond
  rounding: in 16 datasets (`one06_ord_N300_correct`, R = 119, both references) the RMSD differ by at
  most 6e-17 and no p-value changes.
- **Failed re-scoring** is recorded for the observed data and for the replicates
  (`rescore_failed_*` in `datasets.csv`, must be 0), and `run_study.R` reports it. `check.R` (section
  5) provokes it.

**Fork against lavaan 0.7-4**, `one06_ord_N300_correct`, 16 datasets, R = 119, both references, the
same codes (not stored). The estimates, everything based on plausible values, and the
re-scored cases (371 of 4800 observed ones) are the same. The ML scores differ by less than
1e-4, because the two optimizers stop at slightly different points:

| Largest difference | ml | pv, pv1 |
|---|---|---|
| Observed RMSD, statistics in bins | 3.5e-06 | 0 |
| Observed RMSD, sliding windows | 3.5e-03 | 0 |
| p-values, fixed / refit | 0.083 / 0.092 | 0 / 0 |
| p-values that differ, fixed / refit, of 3072 each | 44 / 44 | 0 / 0 |
| Decisions at 0.05 that differ | 0 | 0 |

The large differences come from the window statistics of one dataset, in which two response patterns
with almost equal scores change places. All other p-values differ by at most one replicate (1 / 120).

## Pilot: sizes of the misfit

Aim: power of the test with the exact null distribution between about 0.5 and 0.9 at N = 1000,
with 6 items (9 for the cross-loading). 200 datasets with the correct model, 100 per size, own
seeds. Power with RMSD / Q1 in 10 bins (`results_pilot/pilot_<part>.csv`; chosen sizes in bold):

| Items | Misfit | Size | ml | pv | true |
|---|---|---|---|---|---|
| continuous | quadratic | 0.01 | .34 / .36 | .53 / .50 | .58 / .58 |
| | | **0.02** | .76 / .74 | .80 / .77 | .94 / .90 |
| | | 0.03 | .88 / .87 | .96 / .96 | 1.00 / 1.00 |
| | ceiling | 0.75 | 1.00 / 1.00 | 1.00 / 1.00 | 1.00 / 1.00 |
| | | 1.00 | .87 / .86 | .98 / .96 | 1.00 / 1.00 |
| | | **1.25** | .66 / .67 | .79 / .71 | .95 / .95 |
| ordinal | quadratic | 0.03 | .03 / .04 | .07 / .11 | .23 / .44 |
| | | 0.05 | .14 / .12 | .12 / .14 | .49 / .67 |
| | | 0.10 | .32 / .29 | .28 / .31 | .92 / .99 |
| | | **0.15** | .62 / .59 | .51 / .60 | 1.00 / 1.00 |
| | ceiling | 0.25 | .98 / .70 | .96 / .89 | 1.00 / 1.00 |
| | | **0.50** | .81 / .33 | .90 / .77 | 1.00 / 1.00 |
| | | 0.75 | .34 / .06 | .46 / .44 | .99 / 1.00 |
| continuous | crossload | 0.10 | .00 / .02 | .01 / .09 | .23 / .35 |
| | | **0.15** | .00 / .00 | .00 / .09 | .39 / .71 |
| | | 0.20 | .00 / .00 | .00 / .12 | .63 / .96 |
| ordinal | crossload | 0.10 | not computed | .01 / .04 | .34 / .53 |
| | | **0.15** | not computed | .00 / .10 | .54 / .76 |
| | | 0.20 | not computed | .00 / .12 | .70 / .96 |

- **The sizes differ between continuous and ordinal items.** No common size keeps both in the
  range: 0.03 is found in .88 of the datasets with continuous items and in .03 with ordinal ones.
- **The omitted cross-loading is not detected at any size tried**, except on the true values. Given the item's own factor, the second
  factor adds only a linear trend, and the loading of the item absorbs it. The size was therefore
  chosen by the power on the true values, and smaller than their RMSD alone would suggest, because
  larger cross-loadings push the loading of the item towards 1: at N = 300, 92% (continuous) and
  75% (ordinal) of the solutions are proper with 0.15, but 71% and 59% with 0.20
  (`results_pilot/pilot_improper.csv`, 150 datasets each).

## Timings

`results_timing/timing.csv`, medians in seconds of three repetitions (one for N = 4000), one R
process. One dataset or replicate:

| Step | cont 6, 300 | cont 6, 1000 | cont 12, 300 | cont 12, 1000 | ord 6, 300 | ord 6, 1000 | ord 12, 300 | ord 12, 1000 | ord 20, 4000 |
|---|---|---|---|---|---|---|---|---|---|
| Generate the data | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.02 |
| Fit | 0.05 | 0.05 | 0.06 | 0.07 | 0.12 | 0.16 | 0.27 | 0.32 | 1.36 |
| `fi_fixed_object()` | 0.03 | 0.04 | 0.04 | 0.03 | 0.08 | 0.08 | 0.12 | 0.14 | 0.50 |
| `fi_with_data()` | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| ML scores | 0.01 | 0.02 | 0.02 | 0.03 | 0.29 | 0.63 | 0.49 | 1.41 | 6.75 |
| Plausible values, 5 draws | 0.03 | 0.02 | 0.03 | 0.03 | 0.19 | 0.58 | 0.37 | 1.04 | 6.80 |
| `augment()`, ML scores | 0.02 | 0.03 | 0.03 | 0.01 | 0.03 | 0.03 | 0.03 | 0.03 | 0.07 |
| `augment()`, 5 draws | 0.04 | 0.01 | 0.02 | 0.03 | 0.04 | 0.04 | 0.05 | 0.07 | 0.41 |
| All statistics, ML / 5 draws | 0.00 / 0.00 | 0.00 / 0.01 | 0.00 / 0.02 | 0.01 / 0.02 | 0.00 / 0.00 | 0.00 / 0.00 | 0.01 / 0.00 | 0.01 / 0.01 | 0.02 / 0.04 |
| Refit, full output of lavaan | 0.05 | 0.07 | 0.06 | 0.06 | 0.13 | 0.14 | 0.28 | 0.32 | 1.31 |

The whole reference with 20 replicates (`ref20_*`, one repetition), and the time of the refit
reference with the default R, extrapolated from it:

| Design | fixed | refit | of it: fits | ML scores | plausible values | default R | refit, default R |
|---|---|---|---|---|---|---|---|
| one04_cont_N300 | 0.1 | 2.5 | 0.9 | 0.2 | 0.5 | 99 | 13 |
| one04_cont_N1000 | 0.2 | 2.8 | 1.0 | 0.2 | 0.5 | 99 | 14 |
| one06_cont_N300 | 0.2 | 3.2 | 1.0 | 0.3 | 0.5 | 119 | 19 |
| one06_cont_N1000 | 0.5 | 3.0 | 1.0 | 0.3 | 0.6 | 119 | 18 |
| one12_cont_N300 | 0.4 | 3.2 | 1.1 | 0.3 | 0.5 | 239 | 39 |
| one12_cont_N1000 | 1.0 | 3.6 | 1.1 | 0.4 | 0.6 | 239 | 43 |
| three09_cont_N300 | 0.2 | 3.3 | 1.1 | 0.4 | 0.6 | 179 | 29 |
| three09_cont_N1000 | 0.4 | 3.4 | 1.1 | 0.3 | 0.6 | 179 | 31 |
| one04_ord_N300 | 2.6 | 8.7 | 1.5 | 2.9 | 3.0 | 99 | 43 |
| one04_ord_N1000 | 7.4 | 13.8 | 1.6 | 2.9 | 7.8 | 99 | 68 |
| one06_ord_N300 | 4.2 | 12.4 | 1.7 | 5.6 | 3.8 | 119 | 74 |
| one06_ord_N1000 | 11.7 | 29.3 | 2.5 | 13.2 | 11.9 | 119 | 174 |
| one12_ord_N300 | 14.9 | 24.4 | 3.8 | 11.0 | 7.6 | 239 | 291 |
| one12_ord_N1000 | 43.7 | 55.8 | 4.6 | 27.9 | 20.8 | 239 | 667 |
| three09_ord_N300 | 45.1 | 76.4 | 2.4 | 66.7 | 5.7 | 179 | 684 |
| three09_ord_N1000 | 103.3 | 252.4 | 3.4 | 230.0 | 17.0 | 179 | 2259 |

- With ordinal items nearly all the time goes into the scores. The statistics cost next to nothing.
- The refit reference takes about 0.15 seconds per replicate with continuous items, and 0.4 to 13
  seconds with ordinal ones. Its time is proportional to R. The time of the fixed reference grows
  more slowly than R, because ML scores are computed once per distinct pattern of all replicates.
- With continuous items the refit reference is many times slower than the fixed one, but cheap.
  With ordinal items it is 1.3 to 3.4 times slower at 20 replicates. The most expensive design is
  the three-factor model with ordinal items, because of its ML scores.
**With the fork**, ordinal items (`results_timing/timing_fork.csv`). It was measured while a run with 6
workers kept all cores busy, which made the same steps with lavaan 0.7-4 about 1.4 to 2 times slower
than in the table above (`timing_part.csv`, three designs). The times are therefore those to expect
in a run with 6 workers, and comparisons with the table above understate the gain. `ref20` as above;
the last two columns are extrapolated to the default R:

| Design | ML scores, one dataset | fixed | refit | of it: fits | ML scores | plausible values | fixed, default R | refit, default R |
|---|---|---|---|---|---|---|---|---|
| one04_ord_N300 | 0.05 | 3.3 | 8.6 | 2.0 | 0.9 | 3.9 | 17 | 43 |
| one04_ord_N1000 | 0.05 | 10.1 | 16.4 | 2.6 | 0.9 | 10.8 | 50 | 81 |
| one06_ord_N300 | 0.06 | 4.6 | 11.4 | 2.7 | 1.1 | 5.5 | 27 | 68 |
| one06_ord_N1000 | 0.07 | 13.8 | 21.1 | 3.2 | 1.2 | 14.3 | 82 | 126 |
| one12_ord_N300 | 0.06 | 10.5 | 20.2 | 5.8 | 1.5 | 10.0 | 126 | 242 |
| one12_ord_N1000 | 0.11 | 29.5 | 40.0 | 7.3 | 1.9 | 27.2 | 352 | 477 |
| three09_ord_N300 | 0.08 | 7.0 | 14.8 | 3.4 | 1.5 | 7.5 | 62 | 133 |
| three09_ord_N1000 | 0.16 | 22.8 | 35.4 | 5.8 | 3.1 | 22.8 | 204 | 316 |

- With the fork, the ML scores no longer matter: 88 to 93% of the time of the fixed reference goes into
  drawing plausible values, which do not use `lavPredict()`.
- The gain is large for three factors and small for 4 items.
- The clock has steps of about 0.01 to 0.02 seconds, so smaller values are not reliable.

## How to run

From the repository root. All processes load the code of the working tree (`pkgload::load_all()`),
not the installed lavDiag: do not change `R/` or `common.R` during a run.

```sh
Rscript dev/simulations/item-fit-reference/check.R      # 5 minutes
Rscript dev/simulations/item-fit-reference/timing.R     # 15 minutes; timing_fork.csv with SIM_LAVAAN_LIB
SIM_WORKERS=2 Rscript dev/simulations/item-fit-reference/pilot.R <part>   # parts in its header
SIM_WORKERS=6 Rscript dev/simulations/item-fit-reference/run_study.R      # the full study
Rscript dev/simulations/item-fit-reference/summarise.R
```

`run_study.R` takes its settings from environment variables (all in its header): `SIM_WORKERS`,
`SIM_DATASETS`, `SIM_DATASETS_MISFIT`, `SIM_R`, `SIM_CELLS`, `SIM_REFERENCE`, `SIM_BLOCK`,
`SIM_LAVAAN_LIB`, `SIM_MODE`, `SIM_OUT`. Cells run one after another, the datasets of a cell in parallel.

**Choosing the references.** `SIM_REFERENCE` is `fixed,refit` (default), `fixed` or `refit`. Every
stored dataset holds the references computed for it. A later run computes only what is missing: with
`SIM_REFERENCE=refit` it adds the refit reference to stored datasets and leaves the fixed one as it
is. It must use the same R. It computes the observed statistics again and stops if they differ from
the stored ones, which would mean that the code or lavaan has changed. A cell may hold the refit
reference for some of its datasets only (`fixed` and `refit` in `datasets.csv`, `n` in
`summary.csv`).

**Stopping and resuming.** Stop the main process at any time (Ctrl+C). To resume, start the same
command again: finished datasets are skipped. The file of a cell is written after every block of
datasets, and only the block in progress is lost. The first block of a cell has one dataset per
worker; its time sets the size of the next ones, so that a block takes at most about 10 minutes, or
one dataset per worker where a dataset takes longer than that. `SIM_BLOCK` (default 8 datasets per
worker) is the upper limit. After the main process has ended, the worker processes (`Rscript`) may
run on until each has finished its current dataset; they save nothing. The results do not
depend on blocks or interruptions, because the seeds belong to the datasets: three cells with 14
datasets each (R = 19) were identical, except for the times, with one worker and blocks of 1, with
two workers and blocks of up to 8, and with a run that was stopped by force and resumed (there the
workers ended within a second).

A smoke run writes to `results_smoke/`, or to the directory named by `SIM_OUT` (summary with the same
variable, e.g. `SIM_MODE=smoke Rscript .../summarise.R`):

```sh
SIM_OUT=results_refit_smoke SIM_WORKERS=2 SIM_DATASETS=16 SIM_DATASETS_MISFIT=16 \
  SIM_CELLS='one06_cont_N300_(correct|quadratic)' \
  Rscript dev/simulations/item-fit-reference/run_study.R
```

## Files

| File | Contents |
|---|---|
| `binned_stat.R` | the statistic: `item_bin_stat()` and the fast version of the study |
| `common.R` | design, data generators, reference, analysis of one dataset |
| `check.R`, `check.log`, `check_fork.log` | checks of the code and their output with lavaan 0.7-4 and with the fork |
| `pilot.R`, `results_pilot/*.csv` | sizes of the misfit |
| `timing.R`, `results_timing/timing.csv`, `timing_fork.csv`, `timing_part.csv` | computing times with lavaan 0.7-4, with the fork, and with lavaan 0.7-4 under the load of the fork timing |
| `run_study.R` | runner; one `.rds` per cell and `progress.log` in `results/` |
| `summarise.R` | `results/summary.csv` (columns in its header) and `results/datasets.csv` |

Tracked: scripts, README, the check logs, the CSV files and, after the full run, `progress.log`. Not
tracked (`.gitignore`): `*.rds` and directories `results*_smoke/`.

## Results

**PLACEHOLDER: the full study has not been run.** To be filled from `results/summary.csv` and
`results/datasets.csv`. Smoke runs are not evidence and are not reported here.

## Limitations

- The fixed reference ignores that the parameters are estimated from the same data. The refit
  reference repeats the estimation, but simulates from the estimates, not from the true parameters.
- Both references discard replicates that cannot be used, the refit reference also those with an
  improper solution, so its results hold for datasets with a proper solution.
- The three-factor model has three items per factor. Its results for `crossload` hold for the proper
  solutions only.
- In designs with one factor per item, ordering by prediction and by score cannot be told apart.
- Q1 is not defined when Var(y | scores) is 0 for a whole bin, which happens when a residual variance
  is almost zero. Such values are counted (`nonfinite`, `nonfinite_ref`).
- The critical value of the exact test is estimated from the datasets with the correct model; its
  error is not part of the standard errors.
- One size per misfit and item type, equally likely categories, normal latent variables, complete
  data, one group.

## Notes on the stored runs

`check.log`, `results_pilot/` and `results_timing/`: 24 and 25 December 2026, Windows 11, 6 physical
cores (12 logical), R 4.6.2, lavaan 0.7-4, lavDiag from the working tree at commit `399a18c`; pilot
with 2 workers. After the parts `one06`, `one06_ord` and `three09_cont` of the pilot, the formula for
Var(y | scores) of ordinal items was replaced by an algebraically equal one that cannot become
negative by rounding; these parts were not run again. `check.log` and `results_timing/` were made
again after the refit reference was added, and `check.log` once more, with `check_fork.log`, after the
codes of the ordinal items were changed to 1, 2, 3. `timing.csv` was measured with codes 0, 1, 2.

## Running on GitHub Actions

The study can also run on the machines of GitHub. A cell is divided into chunks of datasets, because
a job there may take 6 hours at most. The seeds belong to the datasets, so the division does not
change the results.

- `chunk_plan.R` divides the cells into chunks and prints them as the job matrix of the workflow, or
  as a table with `SIM_PLAN=table`.
- `run_chunk.R` computes the datasets `SIM_FROM` to `SIM_TO` of the cell `SIM_CELL` and writes
  `<SIM_OUT>/chunks/<cell>_<from>-<to>.rds`.
- `merge_chunks.R` checks the chunks and writes one `.rds` per cell in the format of `run_study.R`,
  `chunks.csv` and `progress.log`. `summarise.R` then works with the same `SIM_OUT`.
- `.github/workflows/item-fit-study.yaml` runs them: job `plan`, one job `run` per chunk, job `merge`.

The settings are in the headers of the scripts. The three scripts were tested on Windows. The
workflow itself has not been run yet.

**Limits** (read on 2026-12-26 in
<https://docs.github.com/en/actions/reference/limits> and
<https://docs.github.com/en/actions/reference/runners/github-hosted-runners>):

- 6 hours per job; the workflow stops a job after 350 minutes;
- 20 jobs at the same time on the Free plan;
- 256 jobs per matrix; `chunk_plan.R` stops if the plan has more;
- standard runners for public repositories have 4 processors and 16 GB of memory, and are free and
  unlimited;
- 500 MB of artifacts on the Free plan. The stored cells take 4 to 18 KB per dataset, and the workflow
  stores every dataset twice, in a chunk and in the merged cell. The artifacts are kept for 14 days.

**Size of the chunks.** The defaults (cells `_ord_`, refit reference, 100 datasets per job) give 60
jobs. A job lost to the time limit saves nothing. The times below are computed from the tables in
"Timings" for 4 workers; the speed of the runners has not been measured, so try one cell first.

| Slowest design | Lavaan, references | Seconds per dataset | Hours for 100 datasets |
|---|---|---|---|
| one12_ord_N1000 | fork, refit | 477 | 3.3 |
| one12_ord_N1000 | fork, both | 829 | 5.8 (use `chunk` = 50) |
| three09_ord_N1000 | 0.7-4, refit | 2259 | 15.7 (use `chunk` = 25) |

**Starting a run.** In the Actions tab, choose `item-fit-study.yaml` and "Run workflow", or:

```sh
gh workflow run item-fit-study.yaml --ref <branch> \
  -f cells='one06_ord_N300_correct' -f datasets=20 -f chunk=10 -f out=results_actions
```

`--ref` names the branch whose code is used. To our knowledge, a workflow with `workflow_dispatch`
can be started only once its file is on the default branch (not verified). The input `lavaan` is a
reference for the package pak, or `cran` for the CRAN release. The default is the commit of the fork
described in "Another lavaan".

**When a job fails.** `merge` runs only if all chunks succeeded. Use "Re-run failed jobs" on the page
of the run, or `gh run rerun <run-id> --failed`. To our knowledge this also runs `merge` afterwards
and keeps the finished chunks (not verified). If a job failed because of the time limit, start a new
run with a smaller `chunk`.

**Merging locally.** Download the chunks into the directory `chunks` of a results directory and merge
them. Subdirectories, which `gh` makes for every artifact, are read too:

```sh
gh run download <run-id> --pattern 'chunk-*' --dir dev/simulations/item-fit-reference/results_actions/chunks
SIM_OUT=results_actions Rscript dev/simulations/item-fit-reference/merge_chunks.R
SIM_OUT=results_actions Rscript dev/simulations/item-fit-reference/summarise.R
```

The merge stops if chunks of a cell differ in R, size of the misfit, version of lavaan or references,
if a dataset occurs twice, or if one is missing before the largest one found. It cannot notice
missing datasets after the largest one.

**Another platform.** Results from the Linux runners need not be bit-identical to those computed on
Windows, because the numerical libraries differ (BLAS, libm). Every chunk therefore records its R
version, operating system and source of lavaan, and `chunks.csv` lists them. Keep such results in a
directory of their own (`SIM_OUT`), and do not mix platforms within a cell.
