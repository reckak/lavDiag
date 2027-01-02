# Choosing the statistic for the fit of single items, with a faster p-value

Developer material, not part of the built package (`dev/` is in `.Rbuildignore`).

**Status: finished, decided (`dev/decisions.md`, entry 105) and built into `item_fit()` (entry 108).** On 2027-01-01 the maintainer agreed to
compare `max20` and `chi_post` with the present test and to try a faster p-value, approved the design below and set the two
limits of rule 1. The study ran on GitHub on the same day. The studies planned after this one are in `../item-fit-plan.md`.

## Questions

1. **Which statistic should `item_fit()` use:** `max20`, `chi_post` or the present one (`pv5`)? They are defined in
   `../item-fit-statistics/README.md`. `max20` found the most there, but it was chosen after the results were known, and its
   critical values came from the true model, which nobody has who analyses real data.
2. **Can the p-value do without the second fit?** The second fit takes 25 to 407 seconds per dataset for 6 and 12 ordinal items
   (`dev/decisions.md`, entry 105) and makes every simulation study expensive.
3. **Should the test be adjusted for the skewness of the factor?** With a skewed factor all statistics flag many items that follow
   the model. The fast p-value can take the skewness out at no cost of time.

**Answers** (details in "Results" and "What follows"):

1. **`chi_post`, and `max20` on request.** Both are clearly better than the present test, and the choice between them is close.
   With N = 500 and a misfit of .10 SD `chi_post` finds the misfitting item in .242 of the datasets, `max20` in .225 and the
   present test in .137. By the letter of the rules below this difference does not count, and `max20` would be taken because it
   always agrees with the plot. But with p-values that hold for Holm's correction as well, the difference is .024 and counts.
2. **Yes.** The fast p-value keeps the level of .05 in all 32 situations (at most .061), finds at least as much as the
   second fit and takes seconds.
3. **No, only a warning.** With a factor of skewness 1 `chi_post` flags .38 and `max20` .32 of the items that follow the
   model, with the adjustment .07 and .08. But in the worst situation it is still .26 and .28, where .10 was the limit.

All were studied on new data and in situations that the earlier studies left out: 200 cases, items with different
thresholds and in no order of their loadings, a misfitting item with a low loading, three factors, and misfits that have
the same size for all types of items.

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
`norm`. The fast p-values took 0.03 to 1.5 seconds per dataset, 99 second fits take 7 to 47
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

The run took 145 processor hours on GitHub (`timing.csv`: part A 59.3, part B 46.5, part C 21.3, part D 18.2) in 156 jobs.
With 20 jobs of 4 processors at a time this was 2 hours and 41 minutes.

## Results

Run on GitHub on 2027-01-01 (runs 53179211207, 53179222743, 53179235519 and 53179248712, commit 41db0e1, R 4.6.2, lavaan
0.7-4, Linux). Of the 240,560 datasets, 874 could not be analysed (`failures.csv`): 612 improper solutions, 260 with a
category that nobody chose, and 2 in which the fast p-value failed (see "Limits"). In no condition were more than 14%
lost. The tables were computed again from the files of the single datasets with separate code, and the rules with a second
script; both agree.

"Rate" is the share of items with p <= .05. All rates are means over the cells named.

### Level (rule 1, part A)

Items of the correct model (`results_partA/rates.csv`, `rules.csv`):

| Test | mean of 32 cells | lowest cell | highest cell | rule 1 |
|---|---|---|---|---|
| `max20`, fast p-value | .051 | .043 | .061 (12 items, two categories, N = 200) | keeps |
| `chi_post`, fast p-value | .050 | .041 | .057 (4 items, three categories, N = 200) | keeps |
| `max20`, second fit | .034 | .006 (4 items, two categories, N = 200) | .050 | out: the mean is below .04 |
| `chi_post`, second fit | .043 | .034 | .058 | keeps |
| present test, second fit (24 cells with one factor) | .049 | .035 | .062 | keeps |

**No test exceeds the strict limit of .075 in any cell**, so there is no cell to name. The standard error of a cell is at
most .005 with the fast p-value (1000 datasets) and .007 with the second fit (300). With the adjustment for skewness the
rates stay between .031 and .063. Single items of a cell are slightly higher with `max20`: up to .08 for items with
loading .8 among 12 items of two or three categories (own calculation from the files of the single datasets; `chi_post` at
most .07).

### The fast p-value (rule 2, parts A and B)

- It finds more than the second fit, not less: `chi_post` .242 against .227, `max20` .225 against .185. So **rule 2
  chooses the fast p-value for both.**
- In part B the p-values of `chi_post` with both references correlate by .97 and lead to the same decision for .95 of the
  items with misfit and .98 of the others. For `max20` it is .92, .91 and .97 (`results_partB/agree.csv`).
- `max20` gains .07 with three categories and .04 with five, but .01 with continuous items. With ordinal items its second
  fit is too strict: at N = 200 it rejects .013 to .035 of the items of correct models, with continuous ones .040.
- The estimates are the probable reason. Those of WLSMV carry more error than those of ML, and this error makes the
  residuals of the outer bins vary more from one simulated dataset to the next. The projection removes it (inference). The
  fast p-value is not too liberal when an item misfits: in three cells of part B it finds .36 of the quadratic items; if
  the projected statistic gets a reference of its own from 99 refitted datasets, .34, and the two p-values correlate by
  .99. The second fit of the study finds .21 there (`after_refit.csv`).
- Time per dataset, with one process and everything included: .1 to 1.9 seconds (medians of the cells of parts C and D),
  against 5 to 103 seconds with 99 second fits (part B). With 200 cases and two categories the second fit also had to draw
  up to 20 datasets per 99 again, because they could not be used (`results_partA/timing.csv`).

### The statistic (rule 3, part B)

Rate of the misfitting item, size .10, N = 500, mean over 96 cells (`results_partB/rates.csv`):

| | present test | `chi_post` | `max20` |
|---|---|---|---|
| quadratic | .26 | .47 | .39 |
| ceiling | .14 | .25 | .23 |
| S-curve | .10 | .17 | .20 |
| wave | .05 | .07 | .08 |
| **all four** | **.137** | **.242** | **.225** |
| 4 / 6 / 12 items | .10 / .12 / .23 | .18 / .23 / .34 | .17 / .23 / .32 |
| three factors with 4 items each | .10 | .21 | .19 |
| continuous / 3 / 5 categories | .19 / .10 / .12 | .29 / .20 / .24 | .25 / .20 / .22 |
| loading .5 / .8 | .14 / .14 | .23 / .25 | .19 / .26 |
| items that follow the model | .05 | .05 | .05 |

- Both candidates find more than the present test in each of the four kinds.
- `chi_post` leads by .017 (standard error .004, paired within datasets), which is less than .02. So **rule 3 chooses
  `max20`**, but only just; see "After the run". In part C, with other sizes and numbers of cases, the lead is .004
  (standard error .001).
- `chi_post` is better if the curve bends in one direction, `max20` if it bends in two.
- In single cells a candidate can find less than the present test: `max20` in 12 of 96, by .12 at most (quadratic item
  with loading .8 among 12 continuous items), `chi_post` in 5, by .03 at most.

### A skewed factor (rule 4, parts A, C and D)

Adjustment made never / always / only if the test of the skewness rejects (`rules.csv`, `results_partD/rates.csv`):

| | `max20` | `chi_post` | limit |
|---|---|---|---|
| items that follow the model, skewness 1, mean of 72 cells | .317 / .083 / .086 | .383 / .071 / .075 | .075 |
| ... largest cell without a misfitting item | .76 / .20 / .20 | .84 / .11 / .11 | .10 |
| ... largest cell with a ceiling in one item | .74 / .28 / .28 | .82 / .26 / .26 | .10 |
| power with a normal factor (part C) | .224 / .207 / .208 | .227 / .207 / .208 | .05 less |
| items that follow the model, mixture with skewness 1.57 | .61 / .35 / .35 | .61 / .29 / .29 | |
| normal factor, two quadratic items: these two | .42 / .26 / .28 | .49 / .30 / .33 | |
| ... the items that follow the model | .06 / .09 / .07 | .06 / .10 / .08 | |

- **Neither way passes, for neither statistic.** So by rule 4 `item_fit()` makes no adjustment and only warns when the
  test of the skewness rejects.
- The adjustment removes most of the false alarms, but not enough. It fails with continuous items: these are 13 of the 14
  cells above .10 of `max20`, always adjusted, and 8 of the 10 of `chi_post`. With ordinal items and without a misfitting
  item the largest cells are .08 and .07.
- Without an adjustment the false alarms grow with the number of cases: with skewness 1 and no misfitting item `max20`
  flags .14, .30 and .52 with N = 200, 500 and 1000, `chi_post` .18, .38 and .60.
- The test of the skewness works as a warning. It rejects for .050 of the normal factors with a correct model (.037 to
  .065 by cell), and for .78, .95 and .99 of the factors with skewness 1 at N = 200, 500 and 1000. It can also react to a
  single misfitting item: in the models with one factor it rejects in .36 of the datasets with a quadratic item of size
  .15 and N = 1000, in .21 with a ceiling and in .05 with an S-curve or a wave (`results_partC/rates.csv`).

### What the test finds (part C)

Rate of the misfitting item, `chi_post` / `max20` with the fast p-value, mean over 4 models, 4 types of items and 2 loadings
(`results_partC/rates.csv`; no correction for several items). The size is the distance between the curve of the item and the
curve of the model in SDs of the item:

| Size | N | quadratic | ceiling | S-curve | wave |
|---|---|---|---|---|---|
| .05 | 200 | .09 / .09 | .05 / .05 | .06 / .06 | .05 / .05 |
| .05 | 500 | .15 / .13 | .06 / .07 | .07 / .08 | .06 / .06 |
| .05 | 1000 | .22 / .19 | .09 / .10 | .11 / .12 | .06 / .06 |
| .10 | 200 | .21 / .18 | .11 / .10 | .08 / .11 | .06 / .07 |
| .10 | 500 | .41 / .35 | .23 / .21 | .14 / .17 | .07 / .08 |
| .10 | 1000 | .66 / .58 | .39 / .37 | .25 / .31 | .09 / .10 |
| .15 | 200 | .39 / .33 | .25 / .20 | .14 / .18 | .07 / .07 |
| .15 | 500 | .69 / .63 | .52 / .46 | .26 / .31 | .09 / .12 |
| .15 | 1000 | .88 / .84 | .74 / .70 | .43 / .51 | .14 / .17 |

- With 200 cases the test finds little, and a misfit of size .05 is hardly found even with 1000. A result that is not
  significant therefore says little in small samples.
- Waves are hardly found at all. The answers to a few items do not place a person precisely enough to show them (inference).
- More items help: for size .15 and N = 500 `chi_post` finds .30, .37 and .54 with 4, 6 and 12 items. So do more
  categories: .19, .33 and .47 with two, three and five, and .51 with continuous items. `max20` differs from these rates
  by .02 at most.

### After the run: p-values that also hold for Holm's correction

Unless told otherwise, `item_fit()` corrects its p-values by Holm's method. The smallest of J p-values then has to be
below .05 / J, so a test can keep the level of .05 and still fail after the correction. The rules do not cover this.
`after_run.R` checked it when the results above were known.

- **`chi_post` keeps the level after the correction** (`after_holm.csv`): at least one item that follows the model is
  rejected in .047 of the datasets of part A, in no cell in more than .064.
- **`max20` does not, in long scales of items with few categories:** .136 and .125 with 12 items of two and three
  categories and N = 200, .090 and .082 with N = 1000. In the other 28 cells it is at most .066.
- The normal draws are the reason. Only few cases contribute to the outer bins, and the sums of ordinal items with a high
  loading are skewed there. With sums of the right shape the level holds, still without a second fit. Two ways were tried:
  - sums of 999 simulated datasets: .031 to .048 in the three cells tried, but up to 30 seconds per dataset
    (`after_sums.csv`);
  - sums of N cases, drawn with replacement from the 20,000 cases that are simulated anyway: .034 to .054 in six cells,
    and 0.1 to 5.5 seconds per dataset (`after_draws.csv`).
- **With such p-values rule 3 turns to `chi_post`.** In part B `max20` then finds .218 and `chi_post` .243. The difference
  is .024 (standard error .004) and no longer below .02.
- The correction costs much power: after it `max20` finds .066 and `chi_post` .086 of the misfitting items of part B
  (drawn sums). The present test cannot be compared here: with 99 second fits its smallest p-value is .01, which is too
  large after the correction in scales of more than four items. (`item_fit()` itself uses more second fits for them.)

### After the run: several tests next to each other

Should the result of `item_fit()` show both new tests, and the present one as well? `after_several.csv` answers this from the
stored p-values. An item counts as flagged as soon as one of the tests rejects.

| Tests | items that follow the model, p <= .05 | misfitting items, all at the same level of .05 |
|---|---|---|
| `chi_post` | .050 | .243 |
| `max20` | .051 | .221 |
| present test | .049 | .137 |
| `chi_post` or `max20` | .070 | .244 |
| any of the three | .107 | .230 |

The first column is the mean over the 24 cells of part A that have all tests, the second one the mean over part B, with one limit
for the p-values per row that gives the level of .05 in part A.

- **Several tests cost more than they bring.** Two tests flag .070 instead of .050 of the items that follow the model. If the level
  is kept, they find as much as `chi_post` alone, and three find less.
- **The present test sees hardly anything that the others miss.** Of the misfitting items of part B that neither `chi_post` nor
  `max20` flags, it flags .050, of the items that follow the model .036.

## What follows

**Decided by the maintainer on 2027-01-02** (`dev/decisions.md`, entry 105): `chi_post` is the default and `max20` a choice; the
result shows one test only. The band of `item_fit_plot()` is the one of `max20`. A skewed factor leads to a warning and not to an
adjustment. The present test stays only for the models that the new one cannot handle yet.

Since 2027-01-02 this is how `item_fit()` works (entry 108). The study of the finished function, `../item-fit-function/`, changed
two details: bins in which the model is almost certain of the answer are joined, and `chi_post` takes its p-values from drawn sums
in groups of at most 500 cases.

The decision rests on the following.

**Settled by the rules:** one of the two candidates replaces the present test, its p-value needs no second fit, and there
is no adjustment for skewness, only a warning.

**Which of the two** was open. The rules point to `max20`, by a small margin and with p-values from normal draws. These fail
after Holm's correction, which is the default of `item_fit()`. With p-values that hold there, the same rule points to
`chi_post`, again by a small margin.

| | `chi_post` | `max20` |
|---|---|---|
| finds in part B, p-values from drawn sums | .243 | .218 |
| ... after Holm's correction | .086 | .066 |
| is better for | curves that bend in one direction (quadratic, ceiling) | S-curves |
| finds less than the present test | in 5 of 96 cells, by .03 at most | in 14 of 96 cells, by .12 at most |
| level after Holm's correction | kept with normal draws | needs drawn sums |
| test and plot (own calculation from the files of the single datasets) | say the same for .96 of the items that follow the model and .89 of those with misfit | always say the same |
| support in the literature (`dev/research_notes/item_fit.md`) | its type is the best studied one | only for single points of the curve |

**For `chi_post`** speaks that it finds more, above all of the misfits that are the most likely ones in questionnaires (answers
that stop at the end of the scale; inference), that it needs the simplest p-value, and that it has no weak spot in the 32
situations of part A. Its price: the band of `item_fit_plot()` belongs to the largest deviation, so the plot can differ from the
test for some items, as it does now (`dev/decisions.md`, entry 64).

The function also takes groups, missing values, mixed items and factors with three items, which are left out here (see "Limits").
`../item-fit-function/` checked the level there; studies 3 and 4 of `../item-fit-plan.md` go on. The help page says what the test
finds with how many cases (part C), and that it flags many items that follow the model if the factor is skewed.

**What neither candidate solves is the skewed factor.** Both are more sensitive to it than the present test: with skewness
1 they flag .36 (`chi_post`) and .33 (`max20`) of the items that follow the model, the present test .19
(`../item-fit-statistics/README.md`). Therefore it is also proposed to move question 1 of study 2, an estimated
distribution of the factor, forward.

## Limits

- **Models:** every item has one factor, and every factor at least four items. No groups, no equality constraints, no
  cross-loadings, no correlated errors, no continuous and ordinal items together. Complete data; missing values only in
  the pilot. The fast p-value is programmed for these models only.
- At most 1000 cases, one misfitting item (two in one condition of part D), and misfits up to .15 SD.
- The p-values from drawn sums ("After the run") were checked in six situations with a correct model and in part B, not in
  parts C and D.
- The standard error of a single rate of part B is up to .065 (60 datasets), of part C up to .05 (100). Compare means, not
  single cells.
- **Nearly improper solutions:** in two datasets of part C (three factors, two categories, N = 200) one item had a loading
  of almost 1 and a residual variance below .0001. The scores of the parameters then depend on each other, and the fast
  p-value cannot be computed. A function for users needs a message for this case.
- With the second fit `max20` is computed from the mean residuals of the bins, with the fast p-value from their sums. The
  two are not exactly the same statistic.
- `chi_post` and the present test with the second fit use the code of `../item-fit-statistics/`, which does not leave out
  bins in which the answer is certain. In a check this changed the p-value of at most 7 of about 1500 items (4 items, N =
  200), towards less power.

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
| `results_partA/` to `results_partD/` | tables of the stored run: `rates.csv`, `agree.csv` (parts A and B), `rmsd.csv`, `timing.csv`, `failures.csv` |
| `rules.csv` | the numbers of the rules |
| `after_run.R`, `after_*.csv` | checks made after the run: Holm's correction (`holm`), several tests next to each other (`several`), p-values from the sums of 999 simulated datasets (`sums`) and from drawn sums (`draws`), the fast p-value against its own refitted reference (`refit`) |

The files with the results of single datasets (`results_part*/chunks/*.rds`) are not tracked (`dev/decisions.md`, entry
24). Those of the stored run are in `simulation-results/item-fit-confirm/` of the main checkout; `summarise.R` and the
parts `holm` and `several` of `after_run.R` read them.

## Run

```sh
Rscript dev/simulations/item-fit-confirm/check.R
Rscript dev/simulations/item-fit-confirm/check_study.R
Rscript dev/simulations/item-fit-confirm/sizes.R
SIM_WORKERS=4 Rscript dev/simulations/item-fit-confirm/pilot.R same      # kinds, mar, three, skew; `same` needs the stored results of part 2
```

The study ran on GitHub, one run per part. `datasets` and `chunk` must be given, because their defaults belong to another
study:

```sh
gh workflow run item-fit-study.yaml --ref <branch> -f study=item-fit-confirm -f cells='^A_' -f datasets=1000 -f chunk=auto -f lavaan=cran -f out=results_partA
# the same with ^B_ and results_partB, ^C_ and results_partC, ^D_ and results_partD
Rscript dev/simulations/item-fit-confirm/rules.R                         # when the tables of all parts are in place
SIM_ROOT=<directory with results_partA/chunks, ...> Rscript dev/simulations/item-fit-confirm/after_run.R holm         # and several
SIM_WORKERS=5 Rscript dev/simulations/item-fit-confirm/after_run.R refit                  # and sums, draws
```
