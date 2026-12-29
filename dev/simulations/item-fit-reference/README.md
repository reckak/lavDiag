# Reference for the fit of single items

Developer material, not part of the built package (`dev/` is in `.Rbuildignore`).

**Status: the study has run** (25 and 26 December 2026): 50 of its 52 cells, on two machines; which
cells, where and with how many datasets is in "Results". No decision about the package has been
taken; the questions are listed in `dev/decisions.md`, "Open questions". 68 cells with other
response formats and with two groups were added on 29 December 2026 ("Design", "Limits of
validity"). **They have not been computed yet**; "Results" and "Limitations" describe the first 52
cells only.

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

  The fitted model is always the linear one without the cross-loading. 52 cells (rows 1 to 52 of
  `fi_cells()` in `common.R`; for the others see "Limits of validity").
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
  only 0.3 to 3.4% of the cases and had less power than the test below. p = (1 + number of
  replicates >= observed) / (R + 1). R is the smallest number, at least 99, at which Holm's
  correction over the items can reject at all (1 / (R + 1) <= 0.05 / items): 99, 119, 179 and 239
  for 4, 6, 9 and 12 items.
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

### Limits of validity

Rows 53 to 120 of `fi_cells()`, for the refit reference and without ML scores (`SIM_ML=0`; `pv`,
`pv1`, `true` and the exact test remain). Everything not mentioned here is as above.

**Other response formats**, one group, 56 cells. The thresholds are the same for all items and give
these proportions for a standard normal y\*:

| Type | Categories | Proportions in % |
|---|---|---|
| `ord2` | 2 | 50 / 50 |
| `ord2s` | 2 | 80 / 20 |
| `ord5` | 5 | 10 / 20 / 40 / 20 / 10 |
| `ord5s` | 5 | 40 / 30 / 15 / 10 / 5 |

Each type with 6 and 12 items, N = 300 and 1000, and the conditions `correct`, `quadratic` and
`ceiling`; with 4 items, N = 300 and 1000, `correct` only. The sizes of the misfits are those of the
items with three categories (0.15 and 0.50). They were not chosen again for each format, so the power
for different formats must not be compared as if the misfit were equally visible in all of them.

**Two groups**, model `one06g2`, 12 cells: 6 items, continuous or with three equally likely
categories, total N = 600 or 1000 in two groups of equal size, `correct`, `quadratic` and `ceiling`.

- **Data.** Loadings, intercepts or thresholds, and residual variances of y\* are the same in both
  groups. The latent variable is N(0, 1) in group 1 and N(0.5, 1.2^2) in group 2. Only the last item
  in group 1 misfits; group 2 follows the model.
- **Fitted model.** `std.lv = TRUE` with `group.equal = c("loadings", "intercepts")`, for ordinal items
  `c("loadings", "intercepts", "thresholds")`. Free in group 2 only: the mean and variance of the
  latent variable and, with ordinal items, the 6 scale factors `~*~`. The residual variances of
  continuous items are free in both groups. `"intercepts"` is needed for ordinal items too: with
  loadings and thresholds alone, lavaan frees the 6 intercepts in group 2 and fixes the latent mean at
  0 there. That is a weaker model, and the generated latent values (`true`) would not be on its scale.
- **Unit of analysis**: an item in a group, 12 per dataset, each with its own statistic and p-value.
  Residuals are averaged in bins of the cases of that group (`"auto"` uses the size of the group).
  Holm's correction runs over the 12 units, so R = 239. Every group needs all categories of an item.
- **Summaries.** In `summary.csv`, `power` is the rate for the misfitting item in group 1,
  `same_item_g2` that for the same item in group 2, and `others` that for the 10 other units;
  `reject_g1` and `reject_g2` give the level of the correct model by group. These columns exist only in
  directories that have cells with two groups. `units.csv` has the rates of every single unit, with the
  columns `item`, `group` and `role`.

`check_limits.R` checks the code for these cells (`check_limits.log`, `check_limits_fork.log`):

- the proportions, means and variances of generated data in each group, and those of data simulated
  from a fit against the model-implied values of lavaan in each group, scale factors included;
- a two-group model without equality constraints against one-group analyses of the data of each group:
  with the same estimates and scores the statistics are identical;
- `fi_with_data()` with two groups against an object made through the interface of lavaan: no
  difference in scores, plausible values and `augment()`;
- the refit reference and the observed statistics against plain calls, for all new types and two
  groups: relative differences of the statistics below 1e-12;
- results without ML scores are identical to those with them;
- dataset 1 of cells computed on 25 and 26 December is reproduced exactly.

### Order of the cases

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

**Fork against lavaan 0.7-4.** `one06_ord_N300_correct` was computed with both, on the same machine:
300 datasets, both references. `compare_lavaan.R` compares them (`results_cran/compare_lavaan.csv`,
one row per scores, method, statistic and reference, 14,400 p-values each):

| | ml | pv, pv1 | true |
|---|---|---|---|
| Largest relative difference of an observed statistic, bins / windows | 0.42 / 0.20 | 0 / 0 | 0 / 0 |
| p-values that differ, bins / windows | 1.0 to 1.1% / 1.4 to 1.7% | 0 / 0 | - |
| Largest difference of a p-value, bins / windows | 0.175 / 0.108 | 0 / 0 | - |
| Decisions at 0.05 that differ, of 14,400 | 0 to 2 | 0 | - |
| Largest difference of a rejection rate, points | 0.014 | 0 | - |

**In this cell, results based on plausible values do not depend on the version of lavaan at all**:
the draws use the estimates, not `lavPredict()`, and the estimates are the same. With ML scores the
rejection rates agree, single p-values need not. The scores of the two versions differ by less than
1e-4 (measured in 16 datasets, not stored), because the optimizers stop at slightly different
points. This can create or break ties and swap cases with almost equal scores (see "Another
platform"); it was not traced for these 300 datasets. The share of re-scored cases is the same (0.0797).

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

## Pilot: the item against the other items

With plausible values the tested item enters its own scores through the model under test. This pilot
measures what the statistic finds if the item is compared with what the **other** items predict
(`rest`). Such a score cannot simply be put into the item's curve: given the other items it does not
depend on the item, so that y - E[y | score] has a systematic trend even for a correct model
(`check_rest.log`, section 2: mean residual of up to 0.11 in a bin, 91 standard errors). The residual
used here is the predictive one. With the parameters of the usual fit to all items,

- m = E[y_j | the other items], v = Var(y_j | the other items), r = y_j - m; the other items are all
  other items of the model, also those of other factors;
- the cases are ordered by m, and r and v enter the same RMSD and Q1 in bins (`binned_stat.R`).

**Continuous items.** With the model-implied means mu and covariance matrix S, and P = S^-1:
v = 1 / P_jj and r_j = [P (y - mu)]_j / P_jj. **Ordinal items** (scores 1 to K):
P(y_j = c | y_-j) is the integral of P(y_j = c | eta) over p(eta | y_-j), which is proportional to
phi(eta; alpha, Phi) times the product of P(y_k | eta) over k != j, with
P(y_k <= c | eta) = pnorm((tau_c - lambda_k' eta) / sqrt(theta_kk)). It is computed as a sum over
equally spaced nodes: 121 for one factor, 21 for each of three factors (`rest_stat.R`).

**Design.** Cells 1 to 52, 300 datasets with the correct model and 150 with a misfit in every cell, the
same datasets as in the study, lavaan from the fork. `pv` (5 plausible values) and `true` are the
statistics of the study. Only the test with the exact null distribution was computed: the critical
value of an item is the 95% quantile of its statistic over the datasets with the correct model, so its
level is 5% by construction. **No reference was simulated**: whether a bootstrap keeps the level of
`rest` is not known. `pilot_rest.R`, 37 minutes with 10 processes.

**Checks** (`check_rest.log`, `results_pilot/pilot_rest.log`):

- m and v of ordinal items against 1e7 and 2e7 cases simulated from a fit and grouped by the responses
  to the other items (4 items: all 27 patterns; three factors: the 8 most frequent for 3 items):
  means differ by at most 0.006 and at most 2.5 standard errors, variances by at most 0.007.
  Continuous items against a regression in 1e6 cases: at most 0.011.
- Correct model with the true parameters, 1e5 or 1e6 cases: the mean of r is within 2.5 standard errors
  of 0 for every item, and within 3.2 in every one of 10 bins.
- The statistics equal those of `item_bin_stat()` on r, v and m (relative difference up to 1e-15).
- Three factors: 21 instead of 41 or more nodes per factor change m and v by up to 1.4e-06 and the
  statistics by up to 4e-06 (relative); 15 nodes change single statistics by up to 42%.
- `pv` and `true` are identical to the stored results of the study in all datasets computed on this
  machine (32 cells). For the 18 ordinal cells from GitHub they differ by up to 1.2e-06 (relative); in
  two datasets a Q1 is infinite on one machine and finite on the other.

Power for the misfitting item, 10 bins (`results_pilot/pilot_rest.csv`; also 5, 20 and `"auto"` bins).
Standard errors are at most .04. The differences are paired, on the same datasets. Their first
standard error takes the critical values as known, the second includes their error (bootstrap over the
datasets with the misfit and with the correct model). The two cells of a design share their critical
values.

| Design | Misfit | n | Q1: rest | pv | true | rest - pv (SE; SE with critical values) | RMSD: rest | pv | true |
|---|---|---|---|---|---|---|---|---|---|
| one04_cont_N300 | quadratic | 150 | .11 | .23 | .21 | -.12 (.04; .06) | .12 | .19 | .29 |
| one04_cont_N300 | ceiling | 150 | .19 | .15 | .17 | .04 (.04; .05) | .17 | .17 | .31 |
| one04_cont_N1000 | quadratic | 150 | .39 | .71 | .89 | -.32 (.05; .08) | .40 | .75 | .90 |
| one04_cont_N1000 | ceiling | 150 | .39 | .62 | .88 | -.23 (.05; .09) | .35 | .65 | .88 |
| one04_ord_N300 | quadratic | 150 | .17 | .11 | .47 | .06 (.04; .06) | .11 | .19 | .49 |
| one04_ord_N300 | ceiling | 150 | .11 | .08 | .45 | .03 (.03; .04) | .13 | .23 | .79 |
| one04_ord_N1000 | quadratic | 150 | .34 | .19 | .99 | .15 (.05; .09) | .21 | .21 | 1.00 |
| one04_ord_N1000 | ceiling | 150 | .59 | .41 | 1.00 | .19 (.05; .09) | .47 | .54 | 1.00 |
| one06_cont_N300 | quadratic | 150 | .22 | .40 | .35 | -.18 (.05; .06) | .21 | .38 | .39 |
| one06_cont_N300 | ceiling | 150 | .19 | .33 | .35 | -.15 (.04; .06) | .16 | .31 | .35 |
| one06_cont_N1000 | quadratic | 150 | .68 | .77 | .90 | -.09 (.04; .08) | .71 | .82 | .91 |
| one06_cont_N1000 | ceiling | 150 | .59 | .69 | .89 | -.10 (.05; .09) | .57 | .81 | .91 |
| one06_ord_N300 | quadratic | 150 | .37 | .25 | .58 | .12 (.05; .08) | .23 | .29 | .63 |
| one06_ord_N300 | ceiling | 150 | .34 | .19 | .57 | .15 (.04; .07) | .28 | .37 | .83 |
| one06_ord_N1000 | quadratic | 150 | .74 | .67 | 1.00 | .07 (.05; .06) | .61 | .57 | 1.00 |
| one06_ord_N1000 | ceiling | 150 | .89 | .82 | 1.00 | .07 (.03; .06) | .86 | .85 | 1.00 |
| one12_cont_N300 | quadratic | 150 | .21 | .45 | .37 | -.24 (.04; .05) | .22 | .45 | .39 |
| one12_cont_N300 | ceiling | 150 | .30 | .40 | .33 | -.10 (.04; .06) | .33 | .51 | .37 |
| one12_cont_N1000 | quadratic | 150 | .78 | .94 | .92 | -.16 (.03; .05) | .79 | .93 | .93 |
| one12_cont_N1000 | ceiling | 150 | .85 | .96 | .93 | -.11 (.03; .04) | .82 | .96 | .95 |
| one12_ord_N300 | quadratic | 150 | .47 | .57 | .69 | -.09 (.04; .05) | .35 | .46 | .65 |
| one12_ord_N300 | ceiling | 150 | .63 | .65 | .77 | -.02 (.05; .06) | .67 | .80 | .91 |
| one12_ord_N1000 | quadratic | 150 | .97 | .99 | 1.00 | -.03 (.01; .02) | .91 | .97 | 1.00 |
| one12_ord_N1000 | ceiling | 150 | 1.00 | 1.00 | 1.00 | .00 (.00; .00) | .99 | 1.00 | 1.00 |
| three09_cont_N300 | quadratic | 149 | .14 | .23 | .18 | -.09 (.04; .06) | .15 | .16 | .29 |
| three09_cont_N300 | ceiling | 150 | .13 | .11 | .12 | .03 (.04; .05) | .11 | .09 | .20 |
| three09_cont_N300 | crossload | 143 | .06 | .07 | .38 | -.01 (.03; .04) | .04 | .00 | .10 |
| three09_cont_N1000 | quadratic | 150 | .28 | .67 | .80 | -.39 (.05; .09) | .27 | .63 | .90 |
| three09_cont_N1000 | ceiling | 150 | .19 | .43 | .73 | -.24 (.05; .08) | .13 | .39 | .85 |
| three09_cont_N1000 | crossload | 148 | .05 | .07 | .65 | -.02 (.03; .03) | .02 | .00 | .41 |
| three09_ord_N300 | quadratic | 147 | .14 | .06 | .10 | .08 (.03; .04) | .12 | .10 | .24 |
| three09_ord_N300 | ceiling | 142 | .09 | .06 | .03 | .04 (.03; .04) | .05 | .20 | .59 |
| three09_ord_N300 | crossload | 119 | .03 | .08 | .21 | -.05 (.03; .04) | .02 | .00 | .11 |
| three09_ord_N1000 | quadratic | 150 | .18 | .09 | .96 | .09 (.04; .05) | .13 | .21 | .98 |
| three09_ord_N1000 | ceiling | 150 | .31 | .10 | .97 | .21 (.04; .07) | .25 | .43 | 1.00 |
| three09_ord_N1000 | crossload | 141 | .12 | .05 | .74 | .07 (.04; .04) | .08 | .00 | .50 |

- **Q1, continuous items:** `rest` finds less than `pv` in 14 of the 16 cells with a quadratic or
  ceiling item by more than two paired standard errors (in 9 by more than two of the larger ones). The
  largest difference is -.39 (`three09_cont_N1000_quadratic`).
- **Q1, ordinal items with 4 or 6 items or 3 per factor:** `rest` finds more than `pv` in all 12 such
  cells, by .03 to .21; by more than two paired standard errors in 7, by more than two of the larger
  ones in one (`three09_ord_N1000_ceiling`). It stays far below `true`: .34 and .59 against .99 and 1.00
  with 4 items at N = 1000.
- **Q1, 12 ordinal items:** `rest` is below or equal to `pv` in all 4 cells, by more than two paired
  standard errors in the two quadratic ones.
- **RMSD:** `rest` has no such advantage with ordinal items. It exceeds `pv` by more than two standard
  errors in none of the cells with a quadratic or ceiling item, and is below it by more than that in 8
  of the 16 ordinal ones. With 4 ordinal items the mean power is .30 for Q1 with `rest`, .20 for Q1 with `pv` and .29 for the RMSD with
  `pv`; with 3 per factor .18, .08 and .24.
- **Omitted cross-loading:** `rest` rejects the item in .03 to .12 of the datasets (Q1), `pv` in .05 to
  .08, `true` in .21 to .74. The highest rate of `rest`, .12, is in `three09_ord_N1000_crossload`.
- **The other items**, which follow the model, exceed their critical value more often with `rest` when
  one of few ordinal items misfits: in .14 and .16 of the cases with 4 items at N = 1000 (`pv`: .08 and
  .10) and in .08 and .09 with 3 per factor at N = 1000 (`pv`: .06); in the other cells in .04 to .09
  (Q1; columns `others_*`). The misfitting item is one of the items that predict them.
- In a few datasets with three factors, Q1 of `pv` is not a number (Var(y | scores) = 0 in a bin). The
  differences leave these out. The statistics of `rest` are always finite.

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

**What the study took.** Seconds per dataset and process (`sec_per_dataset` in `datasets.csv`, for
GitHub the range over the chunks in `chunks.csv`), and the time of the runs (`progress.log`):

| Cells | References, lavaan | Processes | Seconds per dataset | Time |
|---|---|---|---|---|
| 26 continuous | both, 0.7-4 | 6, this machine | 23 to 61 | 9.3 hours |
| `one06_ord_N300` / `N1000` | both, fork | 10, this machine | 92 to 95 / 201 to 215 | 5.1 hours together |
| `one06_ord_N300_correct` | both, 0.7-4 | 10, this machine | 144 | |
| `one04_ord_N300` / `N1000` | refit, fork | 4 per job, GitHub | 21 to 35 / 36 to 61 | |
| `one12_ord_N300` / `N1000` | refit, fork | 4 per job, GitHub | 115 to 198 / 290 to 379 | |
| `three09_ord_N300` / `N1000` | refit, fork | 4 per job, GitHub | 75 to 133 / 170 to 227 | |

- The fork reduced the time of `one06_ord_N300_correct` from 144 to 92 seconds per dataset, that of
  the ML scores of the refitted replicates from 58 to 6 (`sec_refit_ml_scores`).
- On this machine (6 physical cores), 10 workers were faster than 6: 30 datasets of
  `one06_ord_N300_correct`, refit reference, fork, took 3.2 minutes instead of 4.8 (64.5 instead of
  57.6 seconds per dataset and process). The results were identical. This benchmark is not tracked.

**Cells of "Limits of validity"** (`timing_limits.R`, `results_timing/timing_limits.csv`): refit
reference with the default R, fork, no ML scores, this machine with 6 workers, two datasets of each
correct model, 29 December 2026. Mean seconds per dataset (the two differ by at most 3%):

| Design | N = 300 | N = 1000 |
|---|---|---|
| `one04_ord2s` / `one04_ord5s` | 34 / 29 | 67 / 72 |
| `one06_ord2` / `ord2s` / `ord5` / `ord5s` | 50 / 52 / 56 / 54 | 100 / 112 / 124 / 118 |
| `one12_ord2` / `ord2s` / `ord5` / `ord5s` | 184 / 195 / 209 / 192 | 372 / 403 / 480 / 458 |
| `one06g2_cont`, N = 600 and 1000 | 40 | 42 |
| `one06g2_ord`, N = 600 and 1000 | 181 | 245 |
| for comparison: `one12_ord` | 191 | 399 |

- More categories cost little: with 12 items and N = 1000, 5 categories take 15 to 20% longer than
  three, which take 7% longer than `ord2`.
- `one12_ord` took 115 to 198 (N = 300) and 290 to 379 seconds (N = 1000) on GitHub, with ML scores.
  The times above are thus close to those of the slowest jobs there.
- All 52 datasets were analysed. Replicates were drawn again in 4 of them, 7 in all, each because of an
  improper solution (`one04_ord2s`, `one06_ord2_N300`); no replicate lacked a category.

## How to run

From the repository root. All processes load the code of the working tree (`pkgload::load_all()`),
not the installed lavDiag: do not change `R/` or `common.R` during a run.

```sh
Rscript dev/simulations/item-fit-reference/check.R      # 5 minutes
Rscript dev/simulations/item-fit-reference/check_limits.R      # 6 to 8 minutes
Rscript dev/simulations/item-fit-reference/timing.R     # 15 minutes; timing_fork.csv with SIM_LAVAAN_LIB
SIM_WORKERS=2 Rscript dev/simulations/item-fit-reference/pilot.R <part>   # parts in its header
SIM_WORKERS=6 Rscript dev/simulations/item-fit-reference/run_study.R      # the full study
Rscript dev/simulations/item-fit-reference/summarise.R
```

`run_study.R` takes its settings from environment variables (all in its header): `SIM_WORKERS`,
`SIM_DATASETS`, `SIM_DATASETS_MISFIT`, `SIM_R`, `SIM_CELLS`, `SIM_REFERENCE`, `SIM_BLOCK`,
`SIM_ML`, `SIM_LAVAAN_LIB`, `SIM_MODE`, `SIM_OUT`. Cells run one after another, the datasets of a cell in
parallel.

**Choosing the references.** `SIM_REFERENCE` is `fixed,refit` (default), `fixed` or `refit`. Every
stored dataset holds the references computed for it. A later run computes only what is missing: with
`SIM_REFERENCE=refit` it adds the refit reference to stored datasets and leaves the fixed one as it
is. It must use the same R. It computes the observed statistics again and stops if they differ from
the stored ones, which would mean that the code or lavaan has changed. A cell may hold the refit
reference for some of its datasets only (`fixed` and `refit` in `datasets.csv`, `n` in
`summary.csv`).

**Without ML scores.** `SIM_ML=0` leaves the ML scores out of the observed statistics and of both
references. The results for `pv`, `pv1` and `true` are identical, because ML scores use no random
numbers (`check_limits.R`, section 3). Every cell and chunk records the setting (`ml`; files without
it have ML scores). `run_study.R` does not continue a cell that has the other setting,
`merge_chunks.R` does not combine chunks with different settings, and `summary.csv` has no rows `ml`
for cells without ML scores.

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
| `check_limits.R`, `check_limits.log`, `check_limits_fork.log` | the same for the other response formats, two groups and `SIM_ML=0`; dataset 1 of earlier cells |
| `pilot.R`, `results_pilot/pilot_*.csv` except `pilot_rest.csv` | sizes of the misfit |
| `rest_stat.R`, `pilot_rest.R`, `results_pilot/pilot_rest.csv`, `pilot_rest.log` | the item against the other items: statistic, pilot, power, tables by cell and comparison with the study |
| `check_rest.R`, `check_rest.log` | checks of `rest_stat.R` |
| `timing.R`, `results_timing/timing.csv`, `timing_fork.csv`, `timing_part.csv` | computing times with lavaan 0.7-4, with the fork, and with lavaan 0.7-4 under the load of the fork timing |
| `timing_limits.R`, `results_timing/timing_limits.csv` | computing times of the cells of "Limits of validity", with the fork |
| `run_study.R` | runner; one `.rds` per cell and `progress.log` in `results/` |
| `summarise.R` | `summary.csv` (columns in its header) and `datasets.csv` of a results directory, `units.csv` if it has cells with two groups |
| `run_chunk.R`, `merge_chunks.R`, `chunk_plan.R` | the study in chunks, see "Running on GitHub Actions" |
| `readme_tables.R`, `variants.csv` | tables of "Results"; means over groups of cells for every form of the statistic |
| `compare_lavaan.R` | the same cell with two versions of lavaan: `results_cran/compare_lavaan.csv` |
| `compare_platform.R`, `compare_platform.csv`, `compare_platform_ties.csv` | four datasets on Linux and on Windows; near-ties of the scores |
| `results/` | continuous cells and `one06_ord_*` |
| `results_actions_one04/`, `results_actions_one12_n300/`, `results_actions_three09_n300/`, `results_actions_n1000/` | the other ordinal cells, computed on GitHub; also `chunks.csv` |
| `results_cran/` | `one06_ord_N300_correct` with lavaan 0.7-4 |

Tracked: scripts, README, the check logs, the CSV files and `progress.log`. Not tracked
(`.gitignore`): `*.rds` and directories `results*_smoke/`. The two comparison scripts need the
`.rds` files.

## Results

All numbers come from the `summary.csv`, `datasets.csv` and `chunks.csv` of the directories in the
next table, or from `variants.csv`. `readme_tables.R` prints the tables by design and by cell and
writes `variants.csv`. Rates are in percent, power is a proportion. "Level" is the rate at which
single items are rejected at 0.05 when the model is correct, over all items; "power" is the rate for
the misfitting item. "Exact" is the test with the exact null distribution. Unless stated otherwise,
the statistics use 10 bins of cases.

### Which cells ran where

| Cells | Datasets, correct / misfit | References | lavaan | Machine | Directory |
|---|---|---|---|---|---|
| 26 cells with continuous items | 300 / 150 | fixed, refit | 0.7-4 | Windows, 6 workers | `results/` |
| 6 cells `one06_ord_*` | 300 / 150 | fixed, refit | fork | the same, 10 workers | `results/` |
| 6 cells `one04_ord_*` | 300 / 150 | refit | fork | GitHub (Linux), 4 workers per job | `results_actions_one04/` |
| 3 cells `one12_ord_N300_*` | 200 / 100 | refit | fork | GitHub | `results_actions_one12_n300/` |
| 3 cells `three09_ord_N300_*`, no cross-loading | 200 / 100 | refit | fork | GitHub | `results_actions_three09_n300/` |
| 6 cells `one12_ord_N1000_*`, `three09_ord_N1000_*`, no cross-loading | 100 / 50 | refit | fork | GitHub | `results_actions_n1000/` |
| `one06_ord_N300_correct` again | 300 | fixed, refit | 0.7-4 | Windows, 10 workers | `results_cran/` |

50 of the 52 cells were computed. Left out on purpose: the two cells `three09_ord_*_crossload`,
because the pilot and the cells with continuous items show that the statistic does not detect an
omitted cross-loading; and the fixed reference for the ordinal designs other than `one06`, because
it was conservative in every design in which it was computed. The last row serves the comparison in
"Another lavaan" only and enters no table below.

### Level of the correct model

RMSD, 10 bins; last column Q1. Standard errors (`reject_se`) are at most 0.8 points.

| Design | Datasets | fixed ml | fixed pv | fixed pv1 | refit ml | refit pv | refit pv1 | refit pv, Q1 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| one04_cont_N300 | 300 | 1.4 | 0.8 | 2.2 | 2.5 | 3.2 | 4.3 | 4.6 |
| one04_cont_N1000 | 300 | 1.8 | 0.3 | 2.8 | 5.0 | 5.3 | 3.9 | 5.8 |
| one06_cont_N300 | 300 | 2.4 | 0.5 | 2.4 | 4.2 | 3.8 | 5.6 | 4.8 |
| one06_cont_N1000 | 300 | 2.4 | 1.1 | 3.4 | 5.2 | 5.3 | 6.2 | 5.9 |
| one12_cont_N300 | 300 | 1.9 | 0.7 | 2.1 | 4.7 | 4.5 | 5.1 | 5.0 |
| one12_cont_N1000 | 300 | 1.8 | 0.6 | 2.3 | 4.9 | 4.8 | 5.0 | 4.8 |
| three09_cont_N300 | 299 | 1.7 | 0.8 | 2.6 | 3.0 | 3.6 | 3.9 | 5.3 |
| three09_cont_N1000 | 300 | 1.9 | 0.6 | 2.8 | 3.9 | 3.6 | 5.2 | 4.5 |
| one04_ord_N300 | 300 | - | - | - | 0.9 | 3.9 | 3.6 | 5.8 |
| one04_ord_N1000 | 300 | - | - | - | 1.2 | 4.5 | 5.3 | 4.6 |
| one06_ord_N300 | 300 | 1.3 | 0.6 | 2.9 | 3.3 | 4.8 | 5.1 | 4.8 |
| one06_ord_N1000 | 300 | 1.8 | 0.3 | 2.6 | 3.1 | 5.3 | 4.9 | 5.4 |
| one12_ord_N300 | 200 | - | - | - | 4.9 | 3.8 | 4.5 | 4.4 |
| one12_ord_N1000 | 100 | - | - | - | 5.9 | 4.8 | 5.4 | 5.1 |
| three09_ord_N300 | 191 | - | - | - | 1.2 | 3.9 | 3.8 | 4.9 |
| three09_ord_N1000 | 100 | - | - | - | 0.3 | 3.8 | 4.7 | 4.4 |

- **Fixed parameters: conservative in all 10 designs in which they were used**, most of all with 5
  plausible values (0.3 to 1.1%), less with ML scores (1.3 to 2.4%) or one plausible value (2.1 to
  3.4%).
- **Refit, 5 plausible values: 3.2 to 5.3% in all 16 designs** (3.2 to 5.3% continuous, 3.8 to 5.3%
  ordinal); with Q1 4.4 to 5.9%. No rate exceeds 5% by two standard errors or more; the lowest ones
  are below 5% by more than that. Over all 16 forms of the statistic the rates are 1.7 to 6.0%; the
  low ones belong to the RMSD with 20 narrow bins or windows.
- **Refit, one plausible value:** 3.6 to 6.2%; over all forms 3.1 to 6.7%. In 6 of 256 combinations
  of design and form the rate exceeds 5% by more than two standard errors, at most by 1.7 points.
- **Refit, ML scores:** 2.5 to 5.2% with continuous items and 3.1 to 5.9% with 6 or 12 ordinal ones,
  but only **0.3 to 1.2% with 4 ordinal items or 3 per factor**.
- **After Holm's correction**, at least one item of a correct model is rejected in 0 to 0.7% of the
  datasets with the fixed reference and 5 plausible values, and in 1.5 to 8.3% with the refit
  reference (`holm_any`, RMSD; standard errors up to 2.7 points; the largest rate,
  `one06_cont_N1000`, has a standard error of 1.6).

### Power for the misfitting item

RMSD, 10 bins; last three columns Q1. Standard errors (`power_se`) are at most .04 with about 150
datasets, .05 with about 100 and .07 with 50. "exact true" uses the true latent values.

| Design | Misfit | n | fixed pv | refit ml | refit pv | refit pv1 | exact pv | exact true | refit pv, Q1 | exact pv, Q1 | exact true, Q1 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| one04_cont_N300 | quadratic | 150 | .09 | .10 | .19 | .11 | .19 | .29 | .25 | .23 | .21 |
| one04_cont_N300 | ceiling | 150 | .06 | .09 | .13 | .10 | .17 | .31 | .17 | .15 | .17 |
| one04_cont_N1000 | quadratic | 150 | .53 | .43 | .63 | .36 | .75 | .90 | .67 | .71 | .89 |
| one04_cont_N1000 | ceiling | 150 | .32 | .30 | .53 | .25 | .65 | .88 | .57 | .62 | .88 |
| one06_cont_N300 | quadratic | 150 | .13 | .15 | .27 | .14 | .38 | .39 | .35 | .40 | .35 |
| one06_cont_N300 | ceiling | 150 | .11 | .19 | .24 | .15 | .31 | .35 | .28 | .33 | .35 |
| one06_cont_N1000 | quadratic | 150 | .60 | .63 | .79 | .42 | .82 | .91 | .80 | .77 | .90 |
| one06_cont_N1000 | ceiling | 150 | .51 | .65 | .74 | .40 | .81 | .91 | .75 | .69 | .89 |
| one12_cont_N300 | quadratic | 150 | .19 | .26 | .38 | .25 | .45 | .39 | .39 | .45 | .37 |
| one12_cont_N300 | ceiling | 150 | .17 | .30 | .36 | .19 | .51 | .37 | .37 | .40 | .33 |
| one12_cont_N1000 | quadratic | 150 | .79 | .79 | .91 | .68 | .93 | .93 | .92 | .94 | .92 |
| one12_cont_N1000 | ceiling | 150 | .80 | .77 | .95 | .66 | .96 | .95 | .95 | .96 | .93 |
| three09_cont_N300 | quadratic | 149 | .14 | .03 | .13 | .09 | .16 | .29 | .26 | .23 | .18 |
| three09_cont_N300 | ceiling | 150 | .05 | .05 | .08 | .06 | .09 | .20 | .13 | .11 | .12 |
| three09_cont_N1000 | quadratic | 150 | .42 | .25 | .59 | .30 | .63 | .90 | .63 | .67 | .80 |
| three09_cont_N1000 | ceiling | 150 | .24 | .10 | .38 | .18 | .39 | .85 | .41 | .43 | .73 |
| one04_ord_N300 | quadratic | 150 | - | .01 | .06 | .06 | .19 | .49 | .16 | .11 | .47 |
| one04_ord_N300 | ceiling | 150 | - | .02 | .10 | .08 | .23 | .79 | .14 | .08 | .45 |
| one04_ord_N1000 | quadratic | 150 | - | .02 | .07 | .08 | .21 | 1.00 | .21 | .19 | .99 |
| one04_ord_N1000 | ceiling | 150 | - | .06 | .31 | .17 | .54 | 1.00 | .43 | .41 | 1.00 |
| one06_ord_N300 | quadratic | 150 | .04 | .09 | .13 | .11 | .29 | .63 | .21 | .25 | .58 |
| one06_ord_N300 | ceiling | 150 | .03 | .12 | .15 | .11 | .37 | .83 | .19 | .19 | .57 |
| one06_ord_N1000 | quadratic | 150 | .18 | .53 | .45 | .21 | .57 | 1.00 | .65 | .67 | 1.00 |
| one06_ord_N1000 | ceiling | 150 | .40 | .35 | .70 | .33 | .85 | 1.00 | .79 | .82 | 1.00 |
| one12_ord_N300 | quadratic | 100 | - | .27 | .36 | .16 | .46 | .64 | .61 | .59 | .66 |
| one12_ord_N300 | ceiling | 100 | - | .43 | .56 | .30 | .80 | .93 | .63 | .64 | .76 |
| one12_ord_N1000 | quadratic | 50 | - | .92 | .86 | .54 | .98 | 1.00 | 1.00 | 1.00 | 1.00 |
| one12_ord_N1000 | ceiling | 50 | - | .96 | 1.00 | .84 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| three09_ord_N300 | quadratic | 97 | - | .02 | .02 | .04 | .07 | .21 | .05 | .05 | .12 |
| three09_ord_N300 | ceiling | 95 | - | .03 | .05 | .05 | .15 | .61 | .09 | .08 | .03 |
| three09_ord_N1000 | quadratic | 50 | - | .00 | .04 | .06 | .28 | .96 | .12 | .08 | .78 |
| three09_ord_N1000 | ceiling | 50 | - | .02 | .08 | .12 | .52 | 1.00 | .12 | .06 | .90 |

With 5 plausible values and the refit reference:

- **Continuous items:** .08 to .38 at N = 300 and .38 to .95 at N = 1000. Three items per factor
  give the lowest power, 12 items the highest.
- **Ordinal items: the power depends strongly on the number of items per factor.** With 12 items it
  is .36 and .56 at N = 300, and .86 and 1.00 at N = 1000. With 6 items it is .13 and .15, then .45
  and .70. With 4 items it is at most .10 at N = 300, and .07 (quadratic) and .31 (ceiling) at
  N = 1000. With 3 per factor it is at most .08. On the true values the same misfit is found with 4
  items or 3 per factor in all or nearly all datasets at N = 1000 (.96 to 1.00).
- **RMSD loses power against its exact benchmark, Q1 hardly any.** Means over the cells with a
  quadratic or ceiling item:

  | Cells | RMSD, refit | RMSD, exact | Q1, refit | Q1, exact |
  |---|---|---|---|---|
  | continuous, 16 cells | .46 | .51 | .49 | .51 |
  | ordinal, 6 items, 4 cells | .36 | .52 | .46 | .48 |
  | ordinal, 12 items, 4 cells | .70 | .81 | .81 | .81 |
  | ordinal, 4 items, 4 cells | .14 | .29 | .23 | .20 |
  | ordinal, 3 per factor, 4 cells | .05 | .25 | .10 | .07 |

  In every one of the 32 cells Q1 has at least the power of the RMSD with this reference. With 4
  items or 3 per factor, however, the benchmark of Q1 is low itself: there the misfit is hardly
  visible in Q1 on plausible values with any reference, and only partly in the RMSD.
- **One plausible value** has less power than five, for example .42 against .79
  (`one06_cont_N1000_quadratic`), except in cells where both have almost none (at most .12).
- **ML scores** have more power than 5 plausible values in two cells only
  (`one06_ord_N1000_quadratic`, .53 against .45, and `one12_ord_N1000_quadratic`, .92 against .86). With 4 ordinal items or 3 per factor they have almost no power (.00 to .06).
- **The fixed reference** has less power than the refit reference with 5 plausible values in all
  cells but one (`three09_cont_N300_quadratic`, .14 against .13).

**The other items**, which follow the model, are rejected at about the nominal rate with the refit
reference and 5 plausible values: 2.7 to 5.8% (continuous) and 2.8 to 7.8% (ordinal) with the RMSD,
3.6 to 6.2% and 3.8 to 8.7% with Q1 (`others`; the highest values are from 4 ordinal items at
N = 1000). With ML scores and 4 continuous items at N = 1000 they are rejected in 8.9 and 11.3% of
the cases (RMSD), with 6 continuous items in 8.0 and 8.7%. The exact test shows it too (8.0 and
11.1%, 8.9 and 8.9%), so it is not an error of the reference: the misfitting item also enters the
scores with which the others are judged.

### Forms of the statistic

Refit reference, 5 plausible values; each group holds the same cells in all rows (level: 8, 4 and 4
designs; power: 16, 8 and 8 cells with a quadratic or ceiling item). Source: `variants.csv`, which
also has the other scores and the fixed reference. `"auto"` gives 6 bins at N = 300 and 20 at
N = 1000. Level in percent / power / power of the exact test:

| Statistic | Cases | Number | continuous: level / power / exact | ordinal, 6 and 12 items: level / power / exact | ordinal, 4 items or 3 per factor: level / power / exact |
| --- | --- | --- | --- | --- | --- |
| RMSD | bins | 5 | 4.6 / .43 / .48 | 4.9 / .61 / .68 | 4.7 / .13 / .22 |
| RMSD | bins | 10 | 4.3 / .46 / .51 | 4.7 / .53 / .67 | 4.0 / .09 / .27 |
| RMSD | bins | 20 | 3.5 / .40 / .44 | 4.2 / .39 / .60 | 3.6 / .07 / .27 |
| RMSD | bins | auto | 4.2 / .44 / .46 | 4.3 / .48 / .63 | 3.9 / .09 / .27 |
| RMSD | window | 5 | 4.7 / .38 / .41 | 4.6 / .60 / .67 | 4.0 / .14 / .25 |
| RMSD | window | 10 | 4.1 / .35 / .40 | 4.6 / .54 / .67 | 3.6 / .10 / .28 |
| RMSD | window | 20 | 2.9 / .31 / .41 | 3.9 / .44 / .65 | 2.7 / .06 / .30 |
| RMSD | window | auto | 3.8 / .35 / .42 | 4.4 / .51 / .64 | 3.7 / .09 / .28 |
| Q1 | bins | 5 | 4.8 / .45 / .44 | 4.8 / .65 / .65 | 5.3 / .18 / .16 |
| Q1 | bins | 10 | 5.1 / .49 / .51 | 4.9 / .63 / .65 | 4.9 / .17 / .13 |
| Q1 | bins | 20 | 5.0 / .47 / .48 | 5.2 / .56 / .54 | 5.1 / .11 / .10 |
| Q1 | bins | auto | 5.1 / .47 / .47 | 4.8 / .61 / .61 | 5.0 / .13 / .12 |
| Q1 | window | 5 | 5.1 / .40 / .39 | 4.6 / .63 / .64 | 4.4 / .16 / .16 |
| Q1 | window | 10 | 5.1 / .39 / .39 | 5.1 / .64 / .61 | 4.6 / .15 / .13 |
| Q1 | window | 20 | 5.0 / .39 / .40 | 4.9 / .59 / .57 | 4.8 / .15 / .14 |
| Q1 | window | auto | 5.0 / .41 / .40 | 4.8 / .60 / .60 | 4.9 / .16 / .14 |

- **RMSD or Q1.** Q1 keeps the level at about 5% whatever the number of bins (4.4 to 5.3%). The RMSD
  becomes conservative with 20 bins or windows. Q1 has the higher mean power in all 24 pairs.
- **Number of bins.** With continuous items 10 bins have the highest mean power, with ordinal items
  5 bins. For the RMSD with ordinal items the choice matters most: .61, .53 and .39 with 5, 10 and
  20 bins (6 and 12 items). `"auto"` is never the best choice for bins in this table.
- **Bins or window.** With continuous items windows have less power than bins (Q1, 10: .39 against
  .49). With ordinal items the two are close: windows are at most .05 better and .02 worse.
- **Ordering the cases by the prediction or by the score** (`by`) cannot be compared here, because
  the two orders are the same in these models. `summary.csv` has one row, `both`, where the results
  are identical, and rows `pred` and `score` otherwise; the tables use `both` and `pred`, so that
  every cell counts once. The rows differ in some ordinal cells only, and the rates by at most .021
  (ML scores), .001 (5 plausible values) and .010 (one plausible value): rounding decides there
  which cases are tied, see "Another platform".

### Omitted cross-loading

Continuous items only. Rate at which the item with the omitted cross-loading of 0.15 is rejected,
refit reference, 10 bins, RMSD / Q1:

| Cell | n | ml | pv | pv1 | exact pv | exact true |
|---|---|---|---|---|---|---|
| three09_cont_N300_crossload | 143 | .00 / .02 | .01 / .06 | .02 / .07 | .00 / .07 | .10 / .38 |
| three09_cont_N1000_crossload | 148 | .01 / .01 | .01 / .05 | .01 / .01 | .00 / .07 | .41 / .65 |

The statistic does not detect it: the rates are at or below the nominal level, also with the exact
null distribution, which does better on the true values only. No form of the statistic exceeds .10
(refit reference) or .11 (exact test) on estimated scores. The reason is given in "Pilot". The
pilot found the same with ordinal items.

### Datasets not analysed, and re-scored cases

- **Datasets.** The cells of the tables have 8,700 datasets. 28 were not analysed, all because of
  an improper solution and all with three factors: 11 with continuous items
  (`three09_cont_N300_correct` 1 of 300, `_quadratic` 1 of 150, `_crossload` 7 of 150;
  `three09_cont_N1000_crossload` 2 of 150) and 17 with ordinal ones at N = 300 (`_correct` 9 of
  200, `_quadratic` 3 of 100, `_ceiling` 5 of 100).
- **Replicates drawn again** (`refit_redrawn`) are frequent only with three factors at N = 300:
  5,668 for the 34,189 used ones of `three09_ord_N300_correct`, 2,310 for the 53,521 of
  `three09_cont_N300_correct`. The refit reference is then conditional on a proper solution.
- **Re-scored cases.** `factor_scores()` scores cases without a finite ML score again with EBM.
  Their share is 2.0 to 2.6% with 12 ordinal items, 6.1 to 8.0% with 6, 11.5 to 14.4% with 4, and
  **47 to 50% with 3 per factor** (`rescored_share`). The re-scoring never failed
  (`rescore_failed_*` = 0). The share is highest in the designs in which the ML scores give a very
  conservative test. The study does not show whether it is the cause.
- **Q1 is not finite** in at most 0.4% of the observed statistics (`three09_ord_N300_*`;
  `nonfinite`) and 0.11% of the replicates (`nonfinite_ref`).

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
  error is not part of the standard errors. With 100 datasets (`one12_ord_N1000`,
  `three09_ord_N1000`) it is rough.
- One size per misfit and item type, so the power says how the forms of the test compare, not how
  large a misfit has to be. The sizes differ between continuous and ordinal items, so their power
  must not be compared with each other.
- Ordinal items have three equally likely categories only; more categories, two, or skewed ones were
  not studied. Normal latent variables, complete data, one group.
- Monte Carlo error: standard errors are in `summary.csv`. The large ordinal cells have fewer
  datasets (50 with a misfitting item at N = 1000 with 12 items or three factors: up to .07), so
  differences of less than about .15 between two such cells mean little. Forms of the statistic are
  compared on the same datasets, which makes their differences more precise than the standard
  errors suggest.
- The ordinal cells were computed on two platforms, the fixed reference for ordinal items with 6
  items only.

## Notes on the stored runs

`check.log`, `results_pilot/` and `results_timing/`: 24 and 25 December 2026, Windows 11, 6 physical
cores (12 logical), R 4.6.2, lavaan 0.7-4, lavDiag from the working tree at commit `399a18c`; pilot
with 2 workers. After the parts `one06`, `one06_ord` and `three09_cont` of the pilot, the formula for
Var(y | scores) of ordinal items was replaced by an algebraically equal one that cannot become
negative by rounding; these parts were not run again. `check.log` and `results_timing/` were made
again after the refit reference was added, and `check.log` once more, with `check_fork.log`, after the
codes of the ordinal items were changed to 1, 2, 3. `timing.csv` was measured with codes 0, 1, 2.

The study, all with R 4.6.2:

- `results/`, continuous cells: the same machine, 25 December 15:40 to 26 December 00:56, 6 workers,
  lavaan 0.7-4, without interruption.
- `results/`, `one06_ord_*`: the same machine, 26 December 14:03 to 19:08, 10 workers, fork. Started
  again once, before the last cell; finished cells were skipped.
- `results_cran/`: the same machine, 26 December, 10 workers, lavaan 0.7-4. Interrupted and resumed
  after 210 datasets, so that `progress.log` gives the time of the last 90 only.
- `results_actions_*/`: GitHub, 26 December, fork, commit in `chunks.csv`; runs in "Running on
  GitHub Actions".
- `compare_lavaan.R`, `compare_platform.R`, `readme_tables.R`: the same machine, 26 December.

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

The settings are in the headers of the scripts.

**Runs so far**, all on 26 December 2026 and all successful:

| Run | Cells | Directory | Jobs `run` | Datasets per job | Longest job |
|---|---|---|---|---|---|
| 51972613374 | trial: `one06_ord_N300_correct`, 16 datasets | not kept | 2 | 8 | 3 min |
| 51979088841 | `three09_ord_N300_*` | `results_actions_three09_n300/` | 8 | 50 | 28 min |
| 51979020437 | `one12_ord_N1000_*`, `three09_ord_N1000_*` | `results_actions_n1000/` | 8 | 50 | 1 h 22 min |
| 51994626906 | `one04_ord_*` | `results_actions_one04/` | 14 | 50 or 100 | 27 min |
| 51994661066 | `one12_ord_N300_*` | `results_actions_one12_n300/` | 8 | 50 | 44 min |

The times of the jobs were read from GitHub (`gh run view`) and include the setup. These runs were
started by a push, with a temporary trigger that has been removed; the workflow has not yet been
started by hand.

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

**Size of the chunks.** The defaults (cells `_ord_`, refit reference, 100 datasets per job) gave 60
jobs. They now give 74, because `_ord_` also matches the cells `one06g2_ord_*`; the first 26 ordinal
cells are `^(one|three)[0-9]+_ord_`. A job lost to the time limit saves nothing. With 4 processes a
job takes about a quarter of the number of datasets times the seconds per dataset ("What the study took" in "Timings"). The
slowest design, `one12_ord_N1000`, took 290 to 379 seconds with the fork and the refit reference,
that is 2.0 to 2.6 hours for 100 datasets. Computed from the timings, not measured: both references
with the fork, 829 seconds or 5.8 hours for 100 datasets (use `chunk` = 50); `three09_ord_N1000`
with lavaan 0.7-4, 2259 seconds or 15.7 hours (use `chunk` = 25). Jobs of the same cell differed by
up to 1.8 times in speed.

For the cells of "Limits of validity" the slowest design is `one12_ord5_N1000`. At the speed of this
machine 50 datasets of it take about 1.7 hours with 4 processes, and 100 datasets of `one12_*_N300`
or `one06g2_ord_*` 1.5 and 1.7 hours at most (computed from the timings, not measured).

**Starting a run.** In the Actions tab, choose `item-fit-study.yaml` and "Run workflow", or:

```sh
gh workflow run item-fit-study.yaml --ref <branch> \
  -f cells='one06_ord_N300_correct' -f datasets=20 -f chunk=10 -f out=results_actions
```

`--ref` names the branch whose code is used. The workflow can be started in this way only once its
file is on the default branch
(<https://docs.github.com/en/actions/how-tos/manage-workflow-runs/manually-run-a-workflow>, read on
2026-12-26). The input `lavaan` is a reference for the package pak, or `cran` for the CRAN release.
The default is the commit of the fork described in "Another lavaan". The input `ml` is `SIM_ML`: `1`
(default) or `0`, without ML scores, as intended for the cells of "Limits of validity":

```sh
gh workflow run item-fit-study.yaml --ref <branch> \
  -f cells='^one06g2_' -f ml=0 -f out=results_actions_g2
```

**When a job fails.** `merge` runs only if all chunks succeeded. Use "Re-run failed jobs" on the
page of the run, or `gh run rerun <run-id> --failed`, within 30 days. GitHub then also runs the
jobs that depend on them, here `merge`
(<https://docs.github.com/en/actions/how-tos/manage-workflow-runs/re-run-workflows-and-jobs>, read
on 2026-12-26; not tried here). If a job failed because of the time limit, start a new run with a
smaller `chunk`.

**Merging locally.** Download the chunks into the directory `chunks` of a results directory and merge
them. Subdirectories, which `gh` makes for every artifact, are read too:

```sh
gh run download <run-id> --pattern 'chunk-*' --dir dev/simulations/item-fit-reference/results_actions/chunks
SIM_OUT=results_actions Rscript dev/simulations/item-fit-reference/merge_chunks.R
SIM_OUT=results_actions Rscript dev/simulations/item-fit-reference/summarise.R
```

The merge stops if chunks of a cell differ in R, size of the misfit, version of lavaan, references or
`SIM_ML`, if a dataset occurs twice, or if one is missing before the largest one found. It cannot notice
missing datasets after the largest one.

**Another platform.** Every chunk records its R version, operating system and source of lavaan, and
`chunks.csv` lists them. Keep such results in a directory of their own (`SIM_OUT`), and do not mix
platforms within a cell. `compare_platform.R` recomputed four datasets from GitHub (Linux) on this
machine (Windows) with the same fork and the refit reference (`compare_platform.csv`):

| Datasets | ml, bins | ml, windows | pv, pv1 |
|---|---|---|---|
| `one12_ord_N1000_correct` 1 | equal up to rounding, 0 of 192 p-values differ | the same | the same, 0 of 768 |
| `three09_ord_N300_correct` 1, 2, 57: observed statistics | differ by up to 24% | equal up to rounding | equal up to rounding |
| the same: p-values that differ | 310 of 432, by up to 0.27 | 0 of 432 | 12 of 1728, all Q1, by up to 0.011 |
| the same: decisions at 0.05 that differ | 3 of 432 | 0 | 0 |

"Equal up to rounding" is a relative difference below 1e-13.

**The cause is a property of the statistic with ML scores, not of GitHub.** In bins, cases with
equal values of the ordering variable stay together, and equal means exactly equal. With three
factors and ordinal items, many cases have ML scores that ought to be equal but differ in the last
digits: in the three datasets, 186 pairs of neighbouring scores differ by 3e-18 to 5e-11
(`compare_platform_ties.csv`). Whether two such cases count as tied, and so share a bin, depends on
the last bits, which depend on the numerical libraries. Two checks support this:

- Rounding the scores and predictions to 10 decimals, on one machine, changes statistics in bins by
  up to 90%, and those in windows by nothing beyond rounding.
- In all 186 pairs the two cases have the same responses to the items of the factor, so their
  residuals are equal and their order is irrelevant for a window; in bins they move the limits.

Dataset 1 of `one12_ord_N1000_correct` has no such pair, and plausible values have none in any of
the four datasets. Consequences:

- Single p-values of the statistic in bins with ML scores of ordinal items cannot be reproduced
  across machines or versions of lavaan. Rejection rates agreed to 0.014 points for two versions
  of lavaan in one cell ("Another lavaan"); for two platforms they were not compared.
- Plausible values do not have this problem: all p-values of the RMSD were identical. A few of Q1
  differed by one or two replicates; why was not examined.
- A tolerance for ties would remove the dependence, but would change the statistic. The study uses
  the statistic as it is; the question is open (`dev/decisions.md`).
