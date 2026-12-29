# item_fit() with missing data

Simulation study of the level and the power of `item_fit()` when data are missing. In short: the level
is kept with data missing completely at random, and for continuous items also with data missing at
random; for ordinal items with data missing at random it is not kept with 1000 cases. Power falls with
the share of missing values. See "Conclusions".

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
which is 17% of all cells with 6 items and 12.5% with 4. Missingness depends on an observed variable
only, so the data are missing at random (MAR).

**Cells:**

| Model | Items | N | Missingness | Item 6 | Cells |
|---|---|---|---|---|---|
| `one06` | `cont`, `ord` | 300, 1000 | all four | correct, quadratic, ceiling | 48 |
| `one04` | `ord` | 300, 1000 | all four | correct only | 8 |

Default numbers of datasets: 300 per cell with the correct model, 150 with a misfitting item, together
12000. The id of a cell is for example `one06_ord_N300_mcar15_quadratic`; without the kind of missingness
(`one06_ord_N300_quadratic`) it is called a base cell.

**Fits:** `lavaan::cfa(model, data, std.lv = TRUE, missing = "ml")` for continuous items (full
information maximum likelihood) and `lavaan::cfa(model, data, std.lv = TRUE, ordered = TRUE, missing =
"pairwise")` for ordinal ones, also for complete data, where they give the same estimates as without
`missing` (`check.R`, section 5). Latent variables are identified by a variance of 1, as in the earlier
study.

**Pairwise deletion under MAR.** The estimator for ordinal items computes every threshold from the cases
in which the item is observed and every polychoric correlation from the cases in which both are
(`?lavaan::lavOptions`, `missing`). It does not use item 1 to correct for the missing cells, so under
`mar` the estimates of a correct model do not converge to the population values. With 200000 cases the
largest error is .067 for a threshold and .018 for a loading, against at most .009 under `none` and
`mcar30`; for continuous items it is at most .005 under all three (`check.log`, section 9). A second
feature of `item_fit()` matters under `mar`: the missing cells of the simulated datasets do not depend
on their own item 1. For the results see "Level with missing data".

**Seeds: a paired design.** The complete data of dataset `rep` depend on the base cell and `rep` only, so
that the four kinds of missingness delete cells from the same complete datasets. The missing cells and
`item_fit()` have seeds of their own for every cell and `rep`. The complete data are not those of the
earlier study, whose seeds are different, so the rates of `none` are an independent replication.

**Datasets that cannot be analysed** are counted with their reason and not replaced: an ordinal item
without one of its categories among the observed values (`missing category`), an error of lavaan (`fit
error`), no convergence, an improper solution (`lavInspect(fit, "post.check")`), an error of
`item_fit()` (with its message). Warnings of lavaan and of `item_fit()` are stored.

**Stored per dataset:** the table of `item_fit()`, `n_sim`, the simulated datasets that were drawn
again, by reason, the number of simulated values of Q1 that are not finite, the share of missing cells,
the number of cases lavaan used (it drops cases without any observed item), the warnings and the
seconds.

**The generator is taken from `../item-fit-reference/common.R`, not copied**, so that both studies have
the same data by construction. `common.R` evaluates only the 12 definitions it needs (`fm_import()`), in
an environment of their own; the rest of that file, with its settings, does not run. Every chunk stores
an MD5 sum of that file, of `common.R` here and of `R/`, and only chunks with the same sum are merged. A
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
Rscript dev/simulations/item-fit-missing/readme_tables.R    # tables of this file, from results_actions/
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
three cells `one06_ord_N300_*_quadratic`. The files of the trial are not in the repository.

On GitHub (`results_actions/summary.csv`, column `sec`, correct model), also with 4 worker processes:

<!-- readme_tables: seconds -->

| Design | `none` | `mcar15` | `mcar30` | `mar` |
|---|---|---|---|---|
| `one06_cont_N300` | 6 | 17 | 42 | 12 |
| `one06_cont_N1000` | 9 | 21 | 40 | 14 |
| `one06_ord_N300` | 26 | 36 | 24 | 32 |
| `one06_ord_N1000` | 82 | 77 | 68 | 70 |
| `one04_ord_N300` | 17 | 19 | 20 | 17 |
| `one04_ord_N1000` | 43 | 51 | 42 | 41 |

<!-- end seconds -->

Computed from the same column, all datasets together would take 116 hours with one process.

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
7. `summary.csv` and `paired.csv` equal a computation by hand from the chunks: a tiny real run and
   invented results with datasets not analysed, undefined Q1 and a cell without any dataset analysed.
8. `merge_chunks.R` refuses a cell with a missing chunk, or with chunks of different versions of lavaan
   or of the code.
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
| `readme_tables.R` | tables of this file, between the comments `readme_tables: ...` and `end ...`, and the ranges quoted in its text |
| `results_actions/` | results of the run on GitHub: `summary.csv`, `paired.csv`, `chunks.csv`, `progress.log` |

Tracked: scripts, README, `check.log`, the CSV files and `progress.log`. Not tracked (`.gitignore`):
`*.rds` and directories `results*_smoke/`.

## Results

All rates are for the statistic Q1 at the level .05; numbers in parentheses are Monte Carlo standard
errors. The tables are written by `readme_tables.R`. Source, unless another one is named:
`results_actions/summary.csv`.

### How it was run

GitHub Actions run 52564676919 of 29 December 2026: workflow `item-fit-study.yaml` at commit 5f2c66d with
`study=item-fit-missing`, `lavaan=cran`, `cells=.`, `datasets=300`, `datasets_misfit=150`, `chunk=100`,
`out=results_actions`. R 4.6.2, lavaan 0.7-4, lavDiag 0.2.0.9000, Linux; the same code in all 136 chunks
(`results_actions/chunks.csv`). All 56 cells are complete: 12000 datasets, 14 of them not analysed.

### Complete data against the earlier study

Columns `reject` and `power` of the cells `none`, and the same rates in
`../item-fit-reference/results/summary.csv` (6 items) and
`../item-fit-reference/results_actions_one04/summary.csv` (4 items) for Q1 with 10 bins, 5 plausible
values and the refit reference. Both studies have 300 datasets with the correct model and 150 with a
misfitting item, but not the same ones. The standard error of a difference is the root of the sum of the
squared standard errors.

<!-- readme_tables: earlier -->

| Design | Model | Rate | Earlier study | This study | Difference |
|---|---|---|---|---|---|
| `one06_cont_N300` | correct | level | .048 (.005) | .054 (.005) | +.006 (.007) |
| `one06_cont_N300` | quadratic | power | .353 (.039) | .247 (.035) | -.107 (.053) |
| `one06_cont_N300` | ceiling | power | .280 (.037) | .273 (.037) | -.007 (.052) |
| `one06_cont_N1000` | correct | level | .059 (.005) | .049 (.005) | -.009 (.007) |
| `one06_cont_N1000` | quadratic | power | .800 (.033) | .840 (.030) | +.040 (.044) |
| `one06_cont_N1000` | ceiling | power | .753 (.035) | .687 (.038) | -.067 (.052) |
| `one06_ord_N300` | correct | level | .048 (.005) | .043 (.005) | -.004 (.007) |
| `one06_ord_N300` | quadratic | power | .213 (.034) | .153 (.030) | -.060 (.045) |
| `one06_ord_N300` | ceiling | power | .187 (.032) | .240 (.035) | +.053 (.047) |
| `one06_ord_N1000` | correct | level | .054 (.005) | .049 (.005) | -.005 (.007) |
| `one06_ord_N1000` | quadratic | power | .647 (.039) | .633 (.039) | -.013 (.056) |
| `one06_ord_N1000` | ceiling | power | .787 (.034) | .807 (.032) | +.020 (.047) |
| `one04_ord_N300` | correct | level | .058 (.006) | .049 (.007) | -.008 (.009) |
| `one04_ord_N1000` | correct | level | .046 (.006) | .042 (.006) | -.004 (.008) |

<!-- end earlier -->

`item_fit()` gives rates close to those of the code of the earlier study. The largest difference is 2.0
standard errors, one of 14 comparisons. The earlier ordinal cells were computed with a fork of lavaan, and
all earlier cells with 6 items with 119 simulated datasets per dataset instead of 120.

### Level with missing data

Share of rejected items of the correct model, over all items (`reject`):

<!-- readme_tables: level -->

| Design | `none` | `mcar15` | `mcar30` | `mar` |
|---|---|---|---|---|
| `one06_cont_N300` | .054 (.005) | .051 (.005) | .051 (.005) | .056 (.005) |
| `one06_cont_N1000` | .049 (.005) | .039 (.005) | .047 (.005) | .054 (.006) |
| `one06_ord_N300` | .043 (.005) | .039 (.005) | .051 (.005) | .052 (.005) |
| `one06_ord_N1000` | .049 (.005) | .062 (.006) | .043 (.005) | .080 (.006) |
| `one04_ord_N300` | .049 (.007) | .063 (.007) | .043 (.006) | .050 (.006) |
| `one04_ord_N1000` | .042 (.006) | .044 (.006) | .049 (.006) | .076 (.008) |

<!-- end level -->

Differences from complete data over the datasets analysed in both cells (`results_actions/paired.csv`,
`diff`):

<!-- readme_tables: paired_level -->

| Design | `mcar15` | `mcar30` | `mar` |
|---|---|---|---|
| `one06_cont_N300` | -.003 (.008) | -.003 (.007) | +.002 (.007) |
| `one06_cont_N1000` | -.011 (.007) | -.003 (.007) | +.005 (.007) |
| `one06_ord_N300` | -.004 (.007) | +.007 (.007) | +.008 (.007) |
| `one06_ord_N1000` | +.012 (.008) | -.006 (.007) | +.031 (.008) |
| `one04_ord_N300` | +.013 (.010) | -.008 (.009) | +.001 (.009) |
| `one04_ord_N1000` | +.002 (.008) | +.007 (.009) | +.034 (.009) |

<!-- end paired_level -->

Share of datasets with at least one item rejected after Holm's correction (`holm_any`):

<!-- readme_tables: holm -->

| Design | `none` | `mcar15` | `mcar30` | `mar` |
|---|---|---|---|---|
| `one06_cont_N300` | .057 (.013) | .050 (.013) | .067 (.014) | .033 (.010) |
| `one06_cont_N1000` | .047 (.012) | .040 (.011) | .067 (.014) | .043 (.012) |
| `one06_ord_N300` | .023 (.009) | .033 (.010) | .033 (.010) | .033 (.010) |
| `one06_ord_N1000` | .040 (.011) | .077 (.015) | .050 (.013) | .070 (.015) |
| `one04_ord_N300` | .040 (.011) | .044 (.012) | .042 (.012) | .057 (.013) |
| `one04_ord_N1000` | .007 (.005) | .030 (.010) | .057 (.013) | .093 (.017) |

<!-- end holm -->

- **Complete data and data missing completely at random:** .039 to .063 in 18 cells, without a pattern
  in the share of missing values.
- **Missing at random, continuous items (FIML):** .056 and .054.
- **Missing at random, ordinal items (pairwise deletion):** .052 and .050 with N = 300, but .080 and .076
  with N = 1000, .031 and .034 more than with the same data without missing values.
- **After Holm's correction** the difference is less clear: at least one item is rejected in .070 and
  .093 of the datasets of these two cells. The second is the highest rate of all cells, but the first is
  not above that of the same design with `mcar15` (.077).

**Cause.** The excess is consistent with the inconsistency of pairwise deletion under MAR ("Design";
`check.log`, section 9): the estimates of a correct model are then biased, a fixed bias shows more in a
larger sample, and the level is kept for continuous items, whose estimator is consistent under MAR. The
study does not prove this. No consistent estimator for ordinal items was run with these data, so it
cannot separate the estimator from the way `item_fit()` gives missing cells to the simulated datasets.

### Power with missing data

Share of datasets in which the misfitting item is rejected (`power`):

<!-- readme_tables: power -->

| Design | Item 6 | `none` | `mcar15` | `mcar30` | `mar` |
|---|---|---|---|---|---|
| `one06_cont_N300` | quadratic | .247 (.035) | .253 (.036) | .180 (.031) | .207 (.033) |
| `one06_cont_N300` | ceiling | .273 (.037) | .160 (.030) | .153 (.030) | .107 (.025) |
| `one06_cont_N1000` | quadratic | .840 (.030) | .753 (.035) | .607 (.040) | .627 (.040) |
| `one06_cont_N1000` | ceiling | .687 (.038) | .587 (.040) | .433 (.041) | .447 (.041) |
| `one06_ord_N300` | quadratic | .153 (.030) | .093 (.024) | .107 (.025) | .107 (.025) |
| `one06_ord_N300` | ceiling | .240 (.035) | .153 (.030) | .113 (.026) | .120 (.027) |
| `one06_ord_N1000` | quadratic | .633 (.039) | .393 (.040) | .227 (.034) | .547 (.041) |
| `one06_ord_N1000` | ceiling | .807 (.032) | .507 (.041) | .360 (.039) | .347 (.039) |

<!-- end power -->

Differences from complete data over the datasets analysed in both cells (`results_actions/paired.csv`,
`diff`):

<!-- readme_tables: paired_power -->

| Design | Item 6 | `mcar15` | `mcar30` | `mar` |
|---|---|---|---|---|
| `one06_cont_N300` | quadratic | +.007 (.043) | -.067 (.040) | -.040 (.040) |
| `one06_cont_N300` | ceiling | -.113 (.037) | -.120 (.045) | -.167 (.042) |
| `one06_cont_N1000` | quadratic | -.087 (.040) | -.233 (.043) | -.213 (.039) |
| `one06_cont_N1000` | ceiling | -.100 (.046) | -.253 (.047) | -.240 (.047) |
| `one06_ord_N300` | quadratic | -.060 (.036) | -.047 (.038) | -.047 (.036) |
| `one06_ord_N300` | ceiling | -.087 (.044) | -.127 (.042) | -.120 (.042) |
| `one06_ord_N1000` | quadratic | -.240 (.053) | -.407 (.049) | -.087 (.050) |
| `one06_ord_N1000` | ceiling | -.300 (.052) | -.447 (.047) | -.460 (.042) |

<!-- end paired_power -->

After Holm's correction (`power_holm`):

<!-- readme_tables: power_holm -->

| Design | Item 6 | `none` | `mcar15` | `mcar30` | `mar` |
|---|---|---|---|---|---|
| `one06_cont_N300` | quadratic | .113 (.026) | .107 (.025) | .073 (.021) | .093 (.024) |
| `one06_cont_N300` | ceiling | .073 (.021) | .053 (.018) | .027 (.013) | .027 (.013) |
| `one06_cont_N1000` | quadratic | .560 (.041) | .540 (.041) | .380 (.040) | .447 (.041) |
| `one06_cont_N1000` | ceiling | .467 (.041) | .327 (.038) | .180 (.031) | .187 (.032) |
| `one06_ord_N300` | quadratic | .047 (.017) | .027 (.013) | .013 (.009) | .020 (.011) |
| `one06_ord_N300` | ceiling | .047 (.017) | .040 (.016) | .027 (.013) | .027 (.013) |
| `one06_ord_N1000` | quadratic | .340 (.039) | .167 (.031) | .053 (.018) | .240 (.035) |
| `one06_ord_N1000` | ceiling | .593 (.040) | .280 (.037) | .140 (.028) | .140 (.028) |

<!-- end power_holm -->

- **Power falls with the share of missing values**, with N = 1000 more for ordinal than for continuous
  items: with 30% missing from .840 and .687 to .607 and .433 for continuous, and from .633 and .807 to
  .227 and .360 for ordinal items.
- **With N = 300** the power is low already with complete data (.153 to .273) and .107 to .180 with 30%
  missing. The two quadratic designs do not fall from each kind to the next; the differences are within
  the standard errors.
- **Missing at random:** the power of the ordinal cells with N = 1000 (.547 and .347) cannot be compared
  with the other kinds, because the level is not kept there.
- The other items, which follow the model, were rejected at .032 to .069 (continuous) and .037 to .076
  (ordinal) (`others`).

### Datasets not analysed

14 of 12000 datasets, all because of an improper solution (`improper_solution`), all with 4 ordinal
items and N = 300: 2 of 300 with `mcar15`, 11 with `mcar30` and 1 with `mar`. No dataset lacked a
category, and there was no error of lavaan or of `item_fit()` and no fit without convergence.

`item_fit()` draws a simulated dataset again if it cannot be used. The only reason here was an improper
solution. Mean number per dataset, with the correct model (99 simulated datasets for 4 items, 120 for 6;
`redrawn_improper_solution`):

<!-- readme_tables: redrawn -->

| Design | `none` | `mcar15` | `mcar30` | `mar` |
|---|---|---|---|---|
| `one06_cont_N300` | 0.00 | 0.00 | 0.00 | 0.00 |
| `one06_cont_N1000` | 0.00 | 0.00 | 0.00 | 0.00 |
| `one06_ord_N300` | 0.00 | 0.09 | 0.88 | 0.31 |
| `one06_ord_N1000` | 0.00 | 0.00 | 0.00 | 0.00 |
| `one04_ord_N300` | 1.05 | 2.65 | 7.84 | 2.53 |
| `one04_ord_N1000` | 0.00 | 0.00 | 0.19 | 0.00 |

<!-- end redrawn -->

`fit_warnings` counts the datasets for which lavaan gave a warning. The stored messages (in the `.rds`
files, not tracked) are of two kinds: "some cases are empty and will be ignored", for cases without any
observed item, and "some estimated ov variances are negative", for the 14 datasets above. `item_fit()`
gave no warning (`item_fit_warnings`), and Q1 was defined and finite in all observed and simulated
datasets (`q1_na`, `q1_inf`, `nonfinite_ref`).

## Conclusions

1. `item_fit()` with its defaults keeps its level with 15% and 30% of the values missing completely at
   random, for continuous items fitted with FIML and for ordinal items fitted with pairwise deletion.
2. With data missing at random it keeps its level for continuous items fitted with FIML. For ordinal
   items fitted with pairwise deletion it keeps it with 300 cases, but rejects about 8% instead of 5% of
   the items of a correct model with 1000. The result is consistent with the inconsistency of the
   estimator, which the study does not prove to be the cause.
3. Power falls with the share of missing values. A test without a rejection says even less than with
   complete data.
4. With complete data `item_fit()` agrees with the earlier study.

What follows for the package is not decided (`dev/decisions.md`, "Open questions").

## Limitations

- One family of models: one factor, one group, 4 or 6 items. Two groups and several factors are not
  studied.
- Ordinal items with three equally likely categories only.
- Two sample sizes. Whether the excess under MAR grows further with more than 1000 cases is not known.
- One MAR mechanism, which depends on one observed item of the model. Data that are missing
  depending on the unobserved response itself (MNAR) are not studied.
- Listwise deletion, multiple imputation and other estimators for ordinal items are not studied.
- Power was studied with 6 items only, for one misfitting item, with 150 datasets per cell; the standard
  error of a power of .5 is then .04.

## Notes on the stored runs

- The jobs took place between 16:32 and 19:58 UTC; the longest took 1 h 49 min (`gh run view`).
- A trial (run 52549626919, 9 cells with 8 datasets each) only tested the workflow and is not kept.
- 116 of the datasets (29 cells, datasets 1 to 4) had been computed on Windows with the same code and
  lavaan 0.7-4 for "Computing time". All p-values were identical to those of the run on Linux; Q1 and
  the RMSD differed by a relative 1.5e-8 at most. This was compared once, from `.rds` files that are not
  tracked.
