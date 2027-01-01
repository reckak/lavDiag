# Choosing the statistic for the fit of single items, with a faster p-value

Developer material, not part of the built package (`dev/` is in `.Rbuildignore`).

**Status: programmed and checked, the run on GitHub is under way.** On 2027-01-01 the maintainer agreed to compare `max20` and
`chi_post` with the present test and to try a faster p-value, approved the design below and set the two limits of rule 1. The
studies planned after this one are in `../item-fit-plan.md`.

## Questions

1. **Which statistic should `item_fit()` use:** `max20`, `chi_post` or the present one (`pv5`)? They are defined in
   `../item-fit-statistics/README.md`. `max20` found the most there, but it was chosen after the results were known, and its
   critical values came from the true model, which nobody has who analyses real data.
2. **Can the p-value do without the second fit?** The second fit takes 25 to 407 seconds per dataset for 6 and 12 ordinal items
   (`dev/decisions.md`, "Open questions") and makes every simulation study expensive.
3. **Should the test be adjusted for the skewness of the factor?** With a skewed factor all statistics flag many items that follow
   the model. The fast p-value can take the skewness out at no cost of time.

All are answered on new data and in situations that the earlier studies left out: 200 cases, items with different thresholds and
in no order of their loadings, a misfitting item with a low loading, three factors, and misfits that have the same size for all
types of items.

## A p-value without a second fit

Robins, van der Vaart & Ventura (2000, Theorem 1, p. 1146) show why a reference with fixed parameters rejects too rarely: the
parameters are estimated from the same data and take a part of the residuals with them. One of their ways out (Sec. 4.1, p. 1150)
needs no second fit. The residual is replaced by what is left after its projection on the scores of the parameters, and an error
in the estimates then no longer matters in large samples. That this also holds for the estimates of WLSMV, which do not maximize
the likelihood, is our inference from their Theorem 3 (pp. 1151-1152). Two works on item fit use the same projection with a normal
reference for ML and report mixed results (`dev/research_notes/item_fit.md`, "Reference distribution"), so it has to be tested in
our models.

For item $j$ and bin $b$ of 20 (notation of `../item-fit-statistics/README.md`), case $i$ contributes

- $d_{ijb} = \sum_q w_{iq} s_{qb} (y_{ij} - \mu_j(x_q))$ to the residual, and
- $`S_i = \sum_q w_{iq} \, \partial \log p(y_i \mid x_q) / \partial \vartheta`$ to the scores of the parameters $\vartheta$ of
  all items.

From cases simulated from the fitted model come $C = E(S S')^{-1} E(S d')$, the projected contributions
$`d^*_{ij} = d_{ij} - S_i C`$ and their covariance matrix $\Sigma_j$. The observed sums
$`D^*_{jb} = \sum_i d_{ijb} - (\sum_i S_i) C`$ are compared with

- `norm`: draws from $N(0, N \Sigma_j)$, as many as one likes, or
- `sim`: the sums of datasets of $N$ cases simulated from the fitted model, without fitting them.

`chi_post` is $`\sum_b D^{*2}_{jb} / V_{jb}`$ over 10 bins with the model-implied variance $V_{jb}$, and `max20` is
$`\max_b |D^*_{jb}| / \sqrt{N \Sigma_{j,bb}}`$ over 20 bins. Bins in which the answer to an item is certain are left out; they
occur if an item is fitted almost without residual variance, as happens with 200 cases. With several factors, every factor is
treated as a one-factor model of its own items, with the parameters of the full model.

**Adjusted for skewness:** the score for a skewed factor, $l_i = \sum_q w_{iq} h_3(x_q)$ with the third Hermite polynomial $h_3$,
is added to $S_i$. The residuals then do not react to a small skewness of the factor either. What remains is the deviation of an
item from what it shares with the other items of its factor; a skewed factor and the same curvature in all items cannot be told
apart (Molenaar et al., 2010). The sum of the $l_i$, after its projection on $S_i$, is a test of the skewness with one degree of
freedom. It can serve as a warning, or decide whether the adjustment is made at all.

## Pilot

`pilot.R` ran on one computer on 2027-01-01 with the functions of `quick.R`, which `check.R` checks. Its parts `same` and `kinds`
use datasets of `../item-fit-statistics/`, so that the p-values can be compared dataset by dataset. The numbers of datasets are
small (30 to 300 per cell). The pilot served to plan the study, not to decide.

**The fast p-value agrees with the second fit** (`pilot_same.csv`). With the correct model, 4 and 6 items and N = 300, `chi_post`
rejects .043 of the items with the second fit, .049 with `norm` and .052 with `sim`; without the projection it would be .001.
`max20` rejects .047 and .049. The two p-values of `chi_post` correlate by .96 to .99 and lead to the same decision for .98 of the
items. An item that is quadratic or has a ceiling (18 designs) is found in .83 of the datasets with the second fit and in .85 with
`norm`. The fast p-values took 0.04 to 2.7 seconds per dataset, 99 second fits take 7 to 47
(`../item-fit-statistics/results_part2/timing.csv`).

**`max20` loses its lead** (`pilot_kinds.csv`). Rate of the misfitting item with the fast p-value, mean over 9 designs with N =
300. In brackets: the same designs with the critical values of the true model (`../item-fit-statistics/results_part1/`).

| | `chi_post` | `max20` | present test (`pv5`) |
|---|---|---|---|
| quadratic | .67 (.69) | .56 (.64) | (.36) |
| ceiling | .69 (.71) | .62 (.76) | (.37) |
| cubic | .23 (.25) | .27 (.35) | (.11) |
| wave | .31 (.36) | .42 (.54) | (.19) |
| **all four** | .48 (.50) | .47 (.58) | (.26) |

Both candidates still find almost twice as many as the present test. For that one the two kinds of critical values agree: .37 with
both in the 18 cells with N = 300 that the two parts of the earlier study share.

The critical values of the true model were too favourable for `max20` if the items are ordinal. A misfitting item gets a smaller
loading (.67 instead of .80 for a ceiling, 4 items and three categories), and then the residuals in the outer bins vary three to
four times as much as in the true model (own calculation with one dataset of 60,000 cases, not stored). An analysis of real data
has no other reference than the fitted model.

**A skewed factor** (`pilot_kinds.csv`). Rates with the adjustment made never, always, or only if the test of the skewness
rejects:

| never / always / only if the test of the skewness rejects | `chi_post` | `max20` |
|---|---|---|
| skewness 1, items that follow the model, N = 300 | .23 / .05 / .05 | .19 / .06 / .06 |
| the same, N = 1000 | .57 / .07 / .07 | .50 / .09 / .09 |
| normal factor, misfitting item, N = 300: quadratic | .67 / .54 / .59 | .56 / .46 / .50 |
| ceiling | .69 / .60 / .64 | .62 / .53 / .56 |
| all four kinds | .48 / .43 / .44 | .47 / .41 / .43 |
| normal factor, two quadratic items, N = 300: these two | .63 / .34 / .38 | .54 / .30 / .34 |
| the items that follow the model | .07 / .11 / .10 | .07 / .09 / .09 |

- The test of the skewness rejects in .90 of the datasets with skewness 1 and N = 300 and in 1.00 with N = 1000, with a normal
  factor and a correct model in .04.
- The adjustment has a price, above all with 4 items: what two items have in common looks like a skewed factor. With one
  misfitting item, making it only after a significant test of the skewness saves a part of this price.
- The adjustment does not suffice for strong skewness (`pilot_skew.csv`, 6 items, N = 500): with the mixture of Woods & Thissen
  (2006), whose skewness is 1.57, `chi_post` still rejects .36 instead of .71 of the items that follow the model, and `max20` .44
  instead of .72.

**Missing values and several factors.** With three categories, N = 1000 and values missing at random, where `item_fit()` rejects
.076 and .080 of the items of a correct model (`../item-fit-missing/README.md`), the new tests reject .047 to .051
(`pilot_mar.csv`). With three factors of 4 items and N = 300 the rates are .044 to .052 (`pilot_three.csv`).

## Design

### Data

- **Models:** one factor with 4, 6 or 12 items, and three factors with 4 items each that correlate .5. Loadings of four successive
  items: .7, .5, .8, .6 (6 items: and .65, .55).
- **Items:** continuous (`cont`), or ordinal with 2, 3 or 5 categories (`ord2v`, `ord3v`, `ord5v`). The thresholds are those of
  two or three equally frequent categories and of 10 / 20 / 40 / 20 / 10% for five, shifted by -.5, 0 and .5 for successive items,
  so that the items differ in difficulty.
- **Size of a misfit:** the root mean square distance between the expected score of the item and the closest curve of the fitted
  kind of model, in SDs of the item, if the factor were known. The sizes are .05, .10 and .15. In the earlier studies they were
  .06 to .53 on this scale, and more than .50 for the wave in ordinal items (`sizes.csv`), so that the kinds of misfit could not
  be compared with each other.
- **Kinds of misfit of one item:** `quadratic` (bends in one direction), `ceiling` (flat above a point), `scurve` (flattens at
  both ends), `wave`. The item is the second one (loading .5) or the third one (.8), with three factors of the first factor.
  With a loading of .5, a ceiling cannot reach the size .15 for items with two or three categories; these cells are left out.
- **Skewed factor:** with three factors all three are skewed and still correlate .5 (transformed normal variables).
- **Fits:** ML with a mean structure for continuous items, WLSMV for ordinal ones, `std.lv = TRUE`.

### Parts

| Part | Question | Cells | Datasets | Reference |
|---|---|---|---|---|
| A, level | Do the tests keep .05? | 4 models x 4 types x N = 200, 1000, correct model: 32 | 1000; 300 with the second fit | `norm`, `sim`, and the second fit with 99 datasets |
| B, power | Which statistic finds more, and is the fast p-value as good? | 4 models x `cont`, `ord3v`, `ord5v` x 4 kinds of size .10 x bad item with loading .5 or .8, N = 500: 96 | 60 | `norm`, and the second fit with 99 datasets |
| C, map of the power | What can be found with how many cases, and what does the adjustment cost? | 4 models x 4 types x 4 kinds x sizes .05, .10, .15 x loading .5 or .8 x N = 200, 500, 1000: at most 1152 | 100 | `norm`, with and without the adjustment |
| D, skewed factor | Does the adjustment keep the level, and what does it do if two items misfit? | 4 models x `cont`, `ord3v`, `ord5v` x N = 200, 500, 1000 x skewness 1 (chi-square) or 1.57 (mixture of Woods & Thissen, 2006, p. 288) x no misfit or a ceiling of size .10 in an item with loading .8: 144; in addition a normal factor and two quadratic items of size .10: 36 | 500 | `norm`, with and without the adjustment |

- `norm` takes the covariance matrix from 20,000 simulated cases and its p-values from 10,000 draws, `sim` uses 99 datasets.
- With the second fit, `max20` is standardized with the mean and the SD of every bin over the 99 datasets and the observed one.
- `pv5`, the present test, is computed with the second fit. In the cells with three factors it is `item_fit()` itself, and in part
  B only, because its level with three factors is known (`../item-fit-reference/`).
- `cvm_post` and the RMSD are computed as well, for information and for the later choice of a size.
- Part D had 200 datasets per cell when the design was approved. They were raised to 500 before the run, because rule 4 depends on
  the largest of 72 cells: if the true rate were .08 in the 24 cells with N = 1000, at least one of them would be above .10 by
  chance with a probability of about .3 with 200 datasets and .02 with 500.

### Rules, fixed before the run

1. **Level** (part A): the aim for a test, i.e. a statistic with a reference, is a rate of at most .075 in every cell. Up to .10
   is tolerated: the test passes, and the cells above .075 are named with the result. With more than .10 in a cell it is out.
   The mean over the cells has to be .04 to .06.
2. **Reference:** the fast p-value replaces the second fit if it passes rule 1 and its mean power in part B is at most .02 lower.
   If it fails only for 200 cases or only with 4 items, the maintainer decides.
3. **Statistic:** among the candidates that pass, the one with the higher mean power in part B, with the reference from rule 2.
   If they differ by less than .02, `max20`, because then the test always agrees with the plot. A candidate is out if, on
   average over the designs, it finds less than the present test in one of the four kinds of misfit. If the winner is above .075
   in a cell and the other one is not, the maintainer decides.
4. **Skewed factor:** the adjustment can be made always, or only if the test of the skewness rejects at .05. A way passes if it
   flags, with skewness 1, at most .10 of the items that follow the model in every cell and .075 on average (part D), passes rule
   1 with a normal factor, and costs at most .05 of mean power there (part C). If both pass, the one with more power is taken. If
   none passes, `item_fit()` makes no adjustment and only warns when the test of the skewness rejects. The rates with two
   misfitting items are reported with the decision.
5. If no candidate passes rule 1, the present test stays.

Apart from rule 4, part C decides nothing. It gives the help page numbers on what the test can find.

How `rules.R` reads the details, also fixed before the run: a mean outside .04 to .06 puts a test out. Rule 2 "fails only for 200
cases" means that the test would pass rule 1 without the cells with N = 200, and "only with 4 items" that it would pass without
`one04` and `three12`. "Every cell" of rule 4 includes those with a ceiling in one item; the cells without misfit are reported
separately.

### Cost

Seconds per dataset, measured on one computer with nine processes at a time: 0.3 to 19 for the fast p-values, 9 to 53 for 99
second fits, and up to 154 with `item_fit()` in the ordinal cells with three factors. Estimated processor hours on GitHub: part A
73, part B 54, part C 40 and part D 38, together about 205 in 156 jobs of at most 45 minutes. With 20 jobs of 4 processors at a
time, this takes about three hours.

## Files

| File | Content |
|---|---|
| `quick.R` | the fast p-value, with and without the adjustment, for several factors and missing values |
| `sizes.R`, `sizes.csv` | size of a misfit, sizes of the earlier studies, and the curves for the sizes of this study |
| `check.R` | checks of these functions: numerical derivatives, plain loops, equal patterns, missing values, several factors |
| `pilot.R`, `pilot_*.csv` | the pilot, one file per part |
| `common.R` | cells, conditions, seeds, data, fit, second fit and analysis of one dataset |
| `chunk_plan.R`, `run_chunk.R` | jobs of one part, and the computation of one job |
| `summarise.R` | tables of one part; its header explains the columns |
| `rules.R` | numbers of the rules and the decision that follows from them |
| `check_study.R` | checks of these scripts: seeds, plan, data, sizes, second fit against a plain loop, summary and rules with made-up results |

## Run

```sh
Rscript dev/simulations/item-fit-confirm/check.R
Rscript dev/simulations/item-fit-confirm/check_study.R
Rscript dev/simulations/item-fit-confirm/sizes.R
SIM_WORKERS=4 Rscript dev/simulations/item-fit-confirm/pilot.R same      # kinds, mar, three, skew; `same` needs the stored results of part 2
```

The study runs on GitHub, one run per part. `datasets` and `chunk` must be given, because their defaults belong to another study:

```sh
gh workflow run item-fit-study.yaml --ref <branch> -f study=item-fit-confirm -f cells='^A_' -f datasets=1000 -f chunk=auto -f lavaan=cran -f out=results_partA
# the same with ^B_ and results_partB, ^C_ and results_partC, ^D_ and results_partD
Rscript dev/simulations/item-fit-confirm/rules.R                         # when the tables of all parts are in place
```
