# item_fit() with missing data

Simulation study of the level and the power of `item_fit()` when data are missing. **Status: the code is
ready and checked (`check.log`); the study has not been run yet.**

## Question

`item_fit()` tests for every item whether its responses follow the item curve of the model. Its
p-values come from datasets simulated from the fitted model, to which the model is fitted again. With
missing data, every simulated dataset gets the missing cells of the observed data, and an item is
judged on the cases in which it is observed (`dev/decisions.md`, entry 46). The study
`../item-fit-reference/`, on which the function rests, used complete data only.

1. Does `item_fit()`, called with its defaults, keep its level when data are missing?
2. How much power is lost compared with complete data?
3. Do its results for complete data agree with the rates of the earlier study, which used its own code
   for the statistic and the reference?

## Design

Every dataset is analysed by **one call of the exported `item_fit()`** with its defaults (10 bins, 5
plausible values, 99 simulated datasets for 4 items and 120 for 6, Holm's correction), a seed and
`plan = "sequential"`. Only the datasets are distributed over worker processes.

**Population models and misfits** are those of `../item-fit-reference/` (its README, "Design"): one factor
with 6 items, continuous (`cont`) or ordinal with three equally likely categories (`ord`), and one factor
with 4 ordinal items; standardized loadings from .5 to .8; the last item is quadratic, has a ceiling, or
follows the model. N = 300 and 1000.

**Kinds of missingness**, applied to the complete data:

| Kind | Cells that are missing |
|---|---|
| `none` | none |
| `mcar15`, `mcar30` | every cell independently with probability .15 or .30 |
| `mar` | items 1 and 2: none; every other item, independently given item 1, with probability .10, .25 and .40 in the lowest, middle and highest third of item 1 |

The thirds of item 1 are its three categories, or for continuous items the thirds of its population
distribution N(0, 1), not of the sample. On average 25% of the cells of the affected items are missing,
which is 17% of all cells with 6 items and 12.5% with 4. Missingness depends on an observed variable only, so
the data are missing at random (MAR).

**Cells:**

| Model | Items | N | Missingness | Item 6 | Cells |
|---|---|---|---|---|---|
| `one06` | `cont`, `ord` | 300, 1000 | all four | correct, quadratic, ceiling | 48 |
| `one04` | `ord` | 300, 1000 | all four | correct only | 8 |

Default numbers of datasets: 300 per cell with the correct model, 150 with a misfitting item, together
12000. The id of a cell is for example `one06_ord_N300_mcar15_quadratic`; without the kind of missingness
(`one06_ord_N300_quadratic`) it is called a base cell.

**Fits:** `lavaan::cfa(model, data, std.lv = TRUE, missing = "ml")` for continuous items (full information
maximum likelihood) and `lavaan::cfa(model, data, std.lv = TRUE, ordered = TRUE, missing = "pairwise")` for
ordinal ones, also for complete data, where they give the same estimates as without `missing`
(`check.R`, section 5). Latent variables are identified by a variance of 1, as in the earlier study.

**Pairwise deletion under MAR.** The estimator for ordinal items computes every threshold from the cases in which the
item is observed and every polychoric correlation from the cases in which both are
(`?lavaan::lavOptions`, `missing`). It does not use item 1 to correct for the missing cells, so under
`mar` the estimates of a correct model do not converge to the population values. With 200000 cases the
largest error is .067 for a threshold and .018 for a loading, against at most .009 under `none` and
`mcar30`; for continuous items it is at most .005 under all three (`check.log`, section 9). If the level
is not kept in the cells `one06_ord_*_mar_correct` and `one04_ord_*_mar_correct`, the estimator is one
possible reason, and the simulated datasets, whose missing cells do not depend on their item 1, another.

**Seeds: a paired design.** The complete data of dataset `rep` depend on the base cell and `rep` only, so
that the four kinds of missingness delete cells from the same complete datasets. The missing cells and
`item_fit()` have seeds of their own for every cell and `rep`. The complete data are not those of the
earlier study, whose seeds are different, so the rates of `none` are an independent replication.

**Datasets that cannot be analysed** are counted with their reason and not replaced: an ordinal item without one of
its categories among the observed values (`missing category`), an error of lavaan (`fit error`), no
convergence, an improper solution (`lavInspect(fit, "post.check")`), an error of `item_fit()` (with its
message). Warnings of lavaan and of `item_fit()` are stored.

**Stored per dataset:** the table of `item_fit()`, `n_sim`, the simulated datasets that were drawn again,
by reason, the number of simulated values of Q1 that are not finite, the share of missing cells, the number
of cases lavaan used (it drops cases without any observed item), the warnings and the seconds.

**The generator is taken from `../item-fit-reference/common.R`, not copied**, so that both studies have the same
data by construction. `common.R` evaluates only the 12 definitions it needs (`fm_import()`), in an
environment of their own; the rest of that file, with its settings, does not run. Every chunk stores an
MD5 sum of that file, of `common.R` here and of `R/`, and only chunks with the same sum are merged. A
change to any of them therefore requires a cell to be computed again as a whole.

## How to run

From the repository root. All processes load the code of the working tree (`pkgload::load_all()`), not
an installed lavDiag: do not change `R/` or either `common.R` during a run.

```sh
Rscript dev/simulations/item-fit-missing/check.R         # 4 minutes
SIM_PLAN=table Rscript dev/simulations/item-fit-missing/chunk_plan.R      # lists the cells

export SIM_OUT=results_local
SIM_CELL=one06_cont_N300_none_correct SIM_FROM=1 SIM_TO=20 SIM_WORKERS=4 \
  Rscript dev/simulations/item-fit-missing/run_chunk.R    # one call per chunk
Rscript dev/simulations/item-fit-missing/merge_chunks.R
Rscript dev/simulations/item-fit-missing/summarise.R
```

The settings are in the headers of the scripts.

### Running on GitHub Actions

`.github/workflows/item-fit-study.yaml` runs this study with the input `study=item-fit-missing`. The
steps, the limits of GitHub, what to do when a job fails and how to merge the chunks locally are
described in `../item-fit-reference/README.md`, "Running on GitHub Actions"; only the directory differs.
The inputs `reference` and `ml` have no effect here.

```sh
gh workflow run item-fit-study.yaml --ref <branch> -f study=item-fit-missing -f lavaan=cran \
  -f cells='^one06_cont_' -f chunk=100 -f out=results_actions_cont
```

- Run all four kinds of missingness of a base cell in the same run: `paired.csv` compares cells of one
  results directory.
- `lavaan=cran` is needed because the default of the workflow is the fork of the earlier study.

### Computing time

Seconds per dataset in a trial of 4 datasets per cell (2026-12-29, Ryzen 5 5600, Windows 11, R 4.6.2,
lavaan 0.7-4, 4 worker processes at a time), correct model:

| Items | N | `none` | `mcar15` | `mcar30` | `mar` |
|---|---|---|---|---|---|
| 6 `cont` | 300 | 11 | 20 | 25 | 12 |
| 6 `cont` | 1000 | 11 | 21 | 32 | 17 |
| 6 `ord` | 300 | 39 | 39 | 38 | 41 |
| 6 `ord` | 1000 | 88 | 88 | 87 | 88 |
| 4 `ord` | 300 | 25 | 26 | 25 | 24 |
| 4 `ord` | 1000 | 58 | 61 | 51 | 62 |

Single cells vary: the same trial gave 18 seconds for `one06_cont_N300_mar_ceiling` and 47 to 49 for
three cells `one06_ord_N300_*_quadratic`. Computed from the table, not measured: the 12000 datasets take
about 140 hours with one process, and a job of 100 datasets of `one06_ord_N1000` about 37 minutes with 4
processes of this machine. The times on GitHub are not known yet.

### What `check.R` checks

1. The shares of missing cells per item, and per third of item 1 for `mar`, with 200000 cases; the
   indicators of missingness are uncorrelated within a third. All seeds are different.
2. The kinds of missingness of a base cell have the same complete data, and the observed cells of the
   incomplete data equal those of the complete data (14 base cells, 3 datasets each).
3. A dataset computed twice, and a cell computed as one chunk with 1 worker or as two chunks with 2,
   give identical results.
4. The stored table and metadata equal those of a direct call of `item_fit()`.
5. With complete data the fits with `missing` have the same estimates as those without it.
6. Datasets that cannot be analysed are recorded with their reason (all reasons except `not converged`).
7. `summary.csv` and `paired.csv` equal a computation by hand from the chunks: a tiny real run and invented
   results with datasets not analysed, undefined Q1 and a cell without any dataset analysed.
8. `merge_chunks.R` refuses a cell with a missing chunk, or with chunks of different versions of lavaan or of
   the code.
9. Estimates of the correct model with 200000 cases, for "Pairwise deletion under MAR".

Sections 3, 4 (ordinal) and 7 use 19 simulated datasets per call (`SIM_N_SIM`) instead of the default.

## Files

| File | Contents |
|---|---|
| `common.R` | design, seeds, missing cells, fit, analysis of one dataset |
| `check.R`, `check.log` | checks of the code and their output |
| `chunk_plan.R` | division of the cells into chunks, matrix of the workflow |
| `run_chunk.R` | computes one chunk |
| `merge_chunks.R` | checks the chunks and writes one `.rds` per cell, `chunks.csv` and `progress.log` |
| `summarise.R` | `summary.csv` (one row per cell) and `paired.csv` (differences from complete data); columns in its header |

Tracked: scripts, README, `check.log`, the CSV files and `progress.log`. Not tracked (`.gitignore`): `*.rds` and
directories `results*_smoke/`.

## Results

**Not yet run.** The sections below are placeholders.

### Complete data against the earlier study

Not yet run. The rates of the earlier study for the same cells (Q1, 10 bins, 5 plausible values, refit
reference), with which `none` is to be compared:

| Base cell | Correct: rejected | Quadratic: power | Ceiling: power |
|---|---|---|---|
| `one06_cont_N300` | .048 | .353 | .280 |
| `one06_cont_N1000` | .059 | .800 | .753 |
| `one06_ord_N300` | .048 | .213 | .187 |
| `one06_ord_N1000` | .054 | .647 | .787 |
| `one04_ord_N300` | .058 | not in this study | not in this study |
| `one04_ord_N1000` | .046 | not in this study | not in this study |

Source: `../item-fit-reference/results/summary.csv` (6 items) and
`../item-fit-reference/results_actions_one04/summary.csv` (4 items), columns `reject` and `power`; 300
datasets for the correct model, 150 for the others. The ordinal cells were computed with a fork of lavaan, the
continuous ones with lavaan 0.7-4, and all with one simulated dataset fewer for 6 items (119).

### Level with missing data

Not yet run.

### Power with missing data

Not yet run.

### Datasets not analysed

Not yet run.

## Limitations

- One factor, one group, 4 or 6 items; ordinal items with three equally likely categories only.
- Missingness depends on nothing or on one observed item. Data that are missing depending on the
  unobserved response itself (not at random) are not studied.
- Multiple imputation and listwise deletion are not studied. With listwise deletion `item_fit()` sees
  complete cases only.
- With 300 datasets the standard error of a level of .05 over 6 items was about .005 in the earlier study
  (`reject_se`), and that of a power of .5 with 150 datasets is .04. The paired differences are what the
  study is most precise about.

## Notes on the stored runs

None yet.
