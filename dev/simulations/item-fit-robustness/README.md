# `item_fit()` with factors that are not normal, in further models and with missing values

Developer material, not part of the built package (`dev/` is in `.Rbuildignore`).

**Status:** design of 2027-01-02, waits for the approval of the maintainer. No simulation has run. It covers studies 3 and 4 of
`../item-fit-plan.md` and, from study 2, factors that are not normal.

## Questions

The test of `item_fit()` (`dev/decisions.md`, entries 105 and 108) looks at every factor by itself. The answers to its own items tell
where a person is on the factor, and the factor is assumed to be normal.

1. **Factors that are not normal.** If the factor is skewed, the test flags most of the items that follow the model. Does it keep its
   level if it assumes nothing about the distribution, always or only when the data speak against a normal factor? What does this
   cost? (Parts A and B)
2. **Several factors.** Is it worth using the items of the other factors, too, to find where a person is? (Parts A, B and D)
3. **Models that still get Q1:** cross-loadings, correlated errors within a factor, factors with two items. Does the new test work
   there, so that Q1 can go? (Part C)
4. **A model that is wrong elsewhere.** What does the test say if the items follow their curves, but another part of the model is
   wrong? (Part D)
5. **Missing values.** Is the level kept with more missing values, with a stronger dependence on the answers and with 2000 cases? How
   much power is lost? (Part E)

## Variants of the test

Two things are varied:

| | Name | Meaning |
|---|---|---|
| Items that locate a person | `own` | those of the factor itself, as now |
| | `all` | those of all factors of the model |
| Distribution of the factor | `normal` | as now |
| | `free` | nothing is assumed |
| | `checked` | `normal` if a first test does not find that the factor is not normal, otherwise `free` |

This makes six variants. `own` with `normal` is the present function. Only four have to be computed, because `checked` takes its p-values
from two others.

### `free`: nothing is assumed about the distribution

With a wrong distribution the persons are put into the wrong bins of the factor, and the residuals of an item that follows the model
no longer add up to 0. Ma & Genton (2010, pp. 480-481) show how to avoid this without estimating the distribution: from a statistic
that is calculated with any assumed distribution, one removes its part that is the expectation of a function of the factor, given the
answers. The rest has the mean 0 whatever the distribution is. They use this for the estimation of parameters; the use for residuals is ours.

- **For `item_fit()` this is a longer regression.** The residuals are already replaced by what is left after their regression on the
  scores of the item parameters. `free` adds the posterior probabilities of the 20 bins to the predictors. In words: how many persons
  are in every bin is left open.
- **Ordinal items:** the estimates of lavaan assume a normal factor as well and are biased without one. So the loadings and
  thresholds are corrected first, in two steps, with scores from which the same part has been removed. The corrected values are used
  for the test only.
- **Continuous items:** loadings, intercepts and residual variances need no correction. Without missing values there is an exact
  solution: the Bartlett score of the factor contains all that the items say about it, and the residuals from it do not depend on the factor
  (Ma & Genton, 2010, Theorem 1, pp. 481-483). With missing values, the longer regression is used as for ordinal items.

`free` has a price. A skewed factor and items that are all curved in the same way look the same (Woods & Thissen, 2006, p. 281;
Molenaar et al., 2010, p. 311). Without an assumption about the factor, an item can only be compared with the other items of its factor.
With few items little is left to test, with three items of two categories nothing.

### `checked`: a first test of the factor

The first test compares the number of persons in each of the 20 bins, the sum of their posterior probabilities, with the number that a
normal factor would give. These are the posterior residuals of Monroe (2021, pp. 377-380). Here they get the regression on the scores of
the item test, are summed as squares over the bins, and have a simulated reference. If this test rejects at .05, the items of the factor
are tested with `free`, otherwise with `normal`.

With `all`, one factor that is rejected after Holm's correction is enough to go back to `own` with `checked`.

### `all`: the items of all factors

Where a person is on a factor follows from the answers to all items of the model. What the other items say about the factor is
summarized by a normal distribution for every person. For continuous items this is exact, for ordinal ones an approximation, the one from
which `score_precision()` starts for scores from all items. The items of the factor itself enter exactly. The residuals are regressed
on the scores of all parameters of the model, with `free` also on the bin probabilities of all factors. So `free` leaves the distribution
of every single factor open here, but not how the factors depend on each other.

In the models that get Q1 now this is the only way. An item with several loadings is then judged along its own combination of the
factors, and correlated errors are part of the model. `checked` goes back to `all` with `free` there, because `own` does not exist.

## What is known before the run

`expected.R` calculates the expected rates in small models without simulated datasets. It works with the probabilities of all possible
answers, for continuous items with points that have the right moments. The numbers hold for large samples and say nothing about the error
of the estimates in small ones. All rates are in `expected.csv`; those below belong to `"sum"` unless stated otherwise. A second,
independent calculation of the first two tables gave the same rates within .01.

**Factors that are not normal.** Items that are flagged although they follow the model, N = 1000, `normal` / `free` / `checked`, all with
`own`:

| Model | `normal` | `skew1` | `skew157` | `skew2` | `flat` | `heavy` | `bottom` | `groups` |
|---|---|---|---|---|---|---|---|---|
| `one04`, `cont` | .05 / .05 / .04 | .76 / .05 / .05 | .95 / .06 / .06 | .97 / .05 / .05 | .10 / .05 / .06 | .34 / .05 / .05 | .64 / .04 / .04 | .13 / .06 / .07 |
| `one04`, `ord3v` | .05 / .05 / .04 | .59 / .05 / .05 | .87 / .04 / .04 | .98 / .04 / .04 | .07 / .05 / .05 | .08 / .05 / .05 | .32 / .05 / .07 | .08 / .05 / .05 |
| `one04`, `ord5v` | .05 / .05 / .04 | .84 / .05 / .05 | .99 / .04 / .04 | 1.00 / .04 / .04 | .10 / .05 / .06 | .19 / .05 / .06 | .60 / .05 / .06 | .13 / .05 / .07 |
| `one06`, `cont` | .05 / .05 / .05 | .61 / .05 / .05 | .89 / .05 / .05 | .94 / .05 / .04 | .09 / .05 / .05 | .24 / .05 / .05 | .59 / .04 / .04 | .14 / .06 / .07 |
| `one06`, `ord3v` | .05 / .05 / .04 | .60 / .05 / .05 | .90 / .04 / .04 | .98 / .04 / .04 | .07 / .05 / .06 | .10 / .05 / .06 | .39 / .06 / .06 | .10 / .05 / .06 |
| `one12`, `ord2v` | .05 / .05 / .05 | .34 / .05 / .05 | .60 / .04 / .04 | .86 / .04 / .04 | .07 / .05 / .06 | .07 / .05 / .05 | .33 / .06 / .06 | .10 / .05 / .05 |

- The present test flags .34 to .84 of the items if the skewness is 1. With 300 cases it is .14 to .38, with 5000 nearly all.
- `free` flags .04 to .06 in every cell, also with 5000 cases, where a wrong method would show most.
- `checked` flags .04 to .08, single items up to .13. Its highest rates belong to `bottom` and `groups`, which the first test finds
  only in larger samples.
- `"max"` flags at most .08 with `free`. With `checked` it reaches .10 with up to 1000 cases and .14 with 5000.
- A first test of the skewness and the kurtosis alone would not do: with `groups` and 5000 cases up to .49 of the items would be flagged.

**Price.** How often the misfitting item is found with a normal factor and N = 500, mean over the six misfits of part B, and how many of
the other items are flagged:

| Model | misfitting item: `normal` | `free` | `checked` | other items: `normal` | `free` | `checked` |
|---|---|---|---|---|---|---|
| `one04`, `cont` | .31 | .26 | .28 | .05 | .07 | .05 |
| `one04`, `ord3v` | .18 | .10 | .14 | .06 | .05 | .04 |
| `one04`, `ord5v` | .25 | .18 | .20 | .05 | .06 | .04 |
| `one06`, `cont` | .34 | .31 | .32 | .05 | .06 | .05 |
| `one06`, `ord3v` | .26 | .20 | .23 | .05 | .06 | .04 |
| `one12`, `ord2v` | .30 | .26 | .29 | .05 | .05 | .05 |

- `free` finds .03 to .08 less than the present test (.05 on average), `checked` .01 to .05 less (.03).
- With four continuous items the misfit spreads. Next to a quadratic item with loading .8, `free` flags .13 of the other items, `checked`
  .08 and the present test .06.
- If the first test rejected at .20 instead of .05, `checked` would find .06 less than the present test, no better than `free`.

**Items of all factors.** Two factors with three or four items of three categories each. Power as above; level with skewness 1.57 and
N = 1000:

| Model, correlation | power: `own` `normal` | `own` `free` | `own` `checked` | `all` `normal` | `all` `free` | level: `own` `free` | `own` `checked` | `all` `free` |
|---|---|---|---|---|---|---|---|---|
| `two06`, .3 | .14 | .06 | .09 | .15 | .08 | .04 | .05 | .07 |
| `two06`, .6 | .14 | .06 | .09 | .18 | .11 | .04 | .05 | .13 |
| `two08`, .3 | .19 | .11 | .14 | .19 | .13 | .05 | .05 | .06 |
| `two08`, .6 | .19 | .11 | .14 | .22 | .16 | .05 | .05 | .10 |

- The items of the other factor help if the factors correlate .6 (.04 to .06 more), but hardly if they correlate .3 (.01 to .02).
- `all` with `free` does not keep the level with correlated skewed factors, because it leaves only the distribution of every single factor open.

**Missing values.** Level in `one04`, where items 2 to 4 have missing values of the kinds of part E (in `expected.csv`: `mcar`, `mar`,
`mar_steep` and `mar_listwise`), `normal` / `free` / `checked`:

| Items, factor, N | `mcar30` | `mar` | `mar_strong` | `listwise` |
|---|---|---|---|---|
| `ord3v`, `normal`, 1000 | .05 / .05 / .04 | .06 / .06 / .05 | .08 / .07 / .05 | .07 / .05 / .05 |
| `ord3v`, `normal`, 5000 | .05 / .05 / .04 | .07 / .06 / .05 | .09 / .07 / .06 | .15 / .07 / .07 |
| `ord3v`, `skew1`, 1000 | .43 / .05 / .06 | .51 / .06 / .06 | .47 / .07 / .08 | .40 / .05 / .06 |
| `ord3v`, `skew1`, 5000 | .97 / .05 / .05 | .98 / .06 / .06 | .96 / .10 / .10 | .94 / .06 / .06 |
| `ord5v`, `normal`, 1000 | .05 / .05 / .04 | .05 / .05 / .04 | .06 / .05 / .05 | .05 / .05 / .04 |
| `ord5v`, `normal`, 5000 | .05 / .05 / .04 | .05 / .05 / .04 | .08 / .06 / .06 | .06 / .05 / .04 |
| `ord5v`, `skew1`, 1000 | .73 / .05 / .05 | .74 / .05 / .05 | .66 / .05 / .05 | .49 / .05 / .05 |
| `ord5v`, `skew1`, 5000 | 1.00 / .05 / .05 | 1.00 / .05 / .05 | 1.00 / .05 / .05 | .98 / .05 / .05 |

- With five categories the level is kept with `free` and `checked`.
- With three categories and up to 5000 cases it rises to .09 (present test, normal factor) and .10 (`free`, skewed factor) if the missing
  values depend strongly on the answers.
- After listwise deletion the remaining cases are a selection, in which a normal factor is no longer normal. The present test then flags
  up to .15 of the items, `free` at most .07.

So `free` and `checked` are worth a simulation. What the calculation cannot show is whether the correction of the loadings and thresholds works with
300 cases and short scales, and what happens in models with cross-loadings, correlated errors and more factors.

## Design

### Data

- **Loadings, thresholds and sizes of the misfit** are those of study 1 (`../item-fit-confirm/README.md`, "Data"): loadings .7, .5, .8, .6
  (.65, .55), and for ordinal items thresholds that differ from item to item.
- **Types of items:** continuous (`cont`); ordinal with 2, 3 or 5 categories (`ord2v`, `ord3v`, `ord5v`); `mixed`: items 1, 3, 5, ...
  continuous, the others with five categories.
- **Models:** `one04`, `one06`, `one12`: one factor with 4, 6 or 12 items; `two06`, `three09`, `three12`, `three18`, `five15`: two, three or five
  factors and the number of all items. The factors correlate .5 unless stated otherwise.
- **Misfit:** item 2 (loading .5) or item 3 (.8), in models with several factors of the first factor, with a curve of size .10: `quadratic`
  (bends in one direction), `ceiling` or `scurve` (flattens at both ends). Waves are left out, because study 1 hardly ever found them.
- **Shapes of the factor**, all with mean 0 and variance 1. With several factors all have the same shape.

  | Name | Distribution |
  |---|---|
  | `normal` | normal |
  | `skew1` | skewness 1, a chi-square distribution (study 1) |
  | `skew157` | skewness 1.57, the mixture of Woods & Thissen (2006, p. 288) |
  | `skew2` | skewness 2, exponential |
  | `flat` | the flat mixture of Woods & Thissen (2006, p. 288) |
  | `heavy` | heavy tails, t with 5 degrees of freedom |
  | `bottom` | a quarter of the persons far below the others, as persons without any symptom |
  | `groups` | three separate groups with 1/6, 2/3 and 1/6 of the persons; skewness and kurtosis are those of a normal distribution |

- **Fits** as a user would do them: ML with a mean structure, FIML with missing values, WLSMV for ordinal items (pairwise deletion with
  missing values), `std.lv = TRUE`.
- **Every dataset** has its own seed and is analysed with all variants and both tests, `"sum"` and `"max"`. The p-values come from 9999 normal draws, as
  those of `"sum"` in large groups now; the finished function is checked with its own reference afterwards (see "After the run").
  The p-value of the first test is stored for every factor.
- **Datasets that cannot be analysed**, with an improper solution or a category that nobody chose, are counted and left out, as in study 1.

### Parts

| Part | Question | Cells | Datasets per cell |
|---|---|---|---|
| A, level | 1, 2 | correct model: `one04`, `one12`, `three09`, `three12` x 4 types x 8 shapes x N = 300, 1000: 256; N = 5000 with `one04` and `one12`, `cont` and `ord5v`, `skew157`, `flat` and `groups`: 12 | 300; 150 with N = 5000 |
| B, power | 1, 2 | one misfitting item, N = 500, 3 kinds x 2 items. Normal factors: `one04`, `one06`, `one12`, and the five models with several factors that correlate .3 or .6, x 5 types: 390. Skewness 1: `one06`, `three12` x 4 types: 48 | 100 |
| C, models with Q1 | 3 | five models x `cont`, `ord3v`, `ord5v`. Correct model, N = 300 and 1000: 30; the same with skewness 1, N = 1000: 15; a quadratic item or a ceiling in an ordinary or in a special item, N = 500: 60 | 300; 100 with a misfit |
| | | Q1 on the same data, `cont` and `ord5v`, N = 500: correct model, a quadratic ordinary or special item: 30 | 50 |
| D, wrong elsewhere | 2, 4 | seven cases x `cont`, `ord5v` x N = 300, 1000: 28 | 200 |
| E, missing values | 5 | correct model: `one04`, `one06`, `three12` x `cont`, `ord3v`, `ord5v` x N = 300, 1000, 2000 x the six kinds below: 153; three kinds with skewness 1, `one06`, `three12`, N = 1000: 18 | 300 |
| | | item 3 quadratic or with a ceiling, N = 1000, complete data and three kinds: 66 | 100 |

**Models of part C**

| Name | Model | Special item |
|---|---|---|
| `cross` | `three12`, one item also loads .3 on another factor | the item with two loadings |
| `complex` | `three12` with two cross-loadings (.3) and three correlated errors (.3, -.3, .4), as `c10` of `../person-fit-function/` | an item with two loadings |
| `errors` | `one06`, the errors of two items correlate .3 | one of the two |
| `bifactor` | 12 items, a general and three specific factors, as `c13` of `../person-fit-function/` | none; two items of different specific factors |
| `pair` | three factors with 4, 4 and 2 items | an item of the factor with 2 items |

**Cases of part D.** The data have something that the fitted model lacks:

| Name | In the data | Fitted model |
|---|---|---|
| `no_cross` | one item also loads .3 on another factor | `three12` |
| `no_error` | the errors of two items of one factor correlate .3 | `three12` |
| `no_error_other` | the errors of two items of different factors correlate .3 | `three12` |
| `two_as_one` | two factors with 4 items each that correlate .7 | one factor |
| `curved_path` | the second factor is a curved function of the first one, plus a normal rest | `three12` |
| `all_curved` | a normal factor, all items curved in the same way | `one06` |
| `half_curved` | a normal factor, half of the items curved in the same way | `one06` |

**Kinds of missing values in part E**

| Name | What is missing |
|---|---|
| `mcar30` | 30% of the values, completely at random |
| `mar` | item 1 is complete. The others are missing at random: the higher item 1, the more often, from 10 to 40%, much as in `../item-fit-missing/` |
| `mar_strong` | the same with twice the slope: from 4 to 57% |
| `forms` | three forms of the questionnaire, each without every third item, starting with item 1, 2 or 3 (not with `one04`) |
| `listwise` | `mar` in items 2 to 4 only, and the model is fitted to the complete cases, as lavaan does by default. N counts the cases before |
| `not_random` | every item is missing more often, the higher its own value is, from 10 to 40% |

The power is studied with `mcar30`, `mar` and `forms`, skewed factors with `mcar30`, `mar` and `mar_strong`.

**Precision** (Monte Carlo standard errors). A level of .05 in a cell with 300 datasets and four items has a standard error of .006 if the
items of a dataset are independent, and of at most .013. For a mean over 32 cells it is at most .003. The power in a cell has a standard error
of up to .05, its mean over the cells of part B of less than .003. The variants are compared on the same datasets, which makes differences
between them more precise still.

### Rules, fixed before the run

"Rate" is the share of items with p <= .05. The rules are applied to `"sum"`, the default test. Mean levels in part A are means over the cells
with N = 300 and 1000. Mean power is the rate of the misfitting item, averaged over the cells of each model and then over the models, so that
every model has the same weight.

1. **Level with normal factors** (part A): a variant passes if it flags .04 to .06 of the items on average and at most .10 in every cell. Cells
   above .075 are named. These are the limits of study 1.
2. **Level with other shapes** (part A): a variant passes if, for each of the seven shapes, it flags at most .075 on average and at most .10
   in every cell, N = 5000 included. If only single cells are above .10, the maintainer decides.
3. **Choice** among the variants that pass 1 and 2, by the mean power with normal factors (part B), in two steps. First, `checked` is taken
   instead of `free` if it finds at least .01 more on average over all models; the calculation above expects .02. Then `all` is taken instead
   of `own` if it finds at least .03 more on average over the models with several factors, because it is the larger change of the function.
4. **Price:** the chosen variant may find at most .05 less than the present function on average (part B, normal factors). If it finds less, the
   maintainer decides between it and the present function with its warning.
5. **Wrong elsewhere** (part D, the four cases with three factors): if `all` is chosen but flags on average over .03 more of the items than
   `own`, `own` stays.
6. **Q1 goes** if `all`, with the distribution chosen in 3, passes rule 1 in the models of part C and finds at least as much there as Q1 on
   average. For a kind of model in which it fails, the maintainer decides between Q1 and no test. If it flags more than .075 on average with
   skewness 1, the warning about skewed factors stays for these models.
7. **Missing values** (part E): if the chosen variant flags more than .075 on average or more than .10 in a cell for one of the first four kinds,
   `item_fit()` warns there. For the other two kinds there is no limit. They show what the help page has to say and
   whether `item_fit()` should warn after listwise deletion.
8. **`"max"`** follows the choice made for `"sum"` if it passes rules 1 and 2 with it. If it fails with `checked`, it gets `free`. If it fails
   with `free`, too, the maintainer decides.

Items for which nothing is left to test get no result (`NA`). Their share is reported. They are left out of the level, and for the power they
count as not found, so that a variant has no advantage from items that it cannot test.

Without a rule, for the help page: how many other items a misfitting one takes with it (same factor, other factors), part D for the chosen
variant, and the power lost with missing values.

## Before the run

- The variants are written as internal options of the package code, so that the study checks the code of the later function.
- `check.R` compares them with exact results: the rates of `expected.R`, derivatives, integrals on a fine grid for `all`, and the
  present function for `own` with `normal`.
- A trial with other seeds measures the time and fixes the details of `free` that the calculation leaves open. They are then noted here:
  - how small a part of the bin probabilities still counts in the longer regression. They are almost collinear, so that the smallest parts
    are left out, and the limit moves single rates by .01 to .02 (own calculation, not stored);
  - whether two steps of the correction are enough, and how far a step may go if the data say little about a parameter;
  - from which point on nothing worth testing is left and the item gets `NA`.

## After the run

1. The chosen variant becomes `item_fit()`, the code of the others is deleted. With the same seeds the function has to give the p-values of the run.
   If it is `checked`, the result says for every factor whether a normal distribution was assumed, and the warning about skewed factors goes.
2. A second, smaller run checks the finished function with its own reference (sums of drawn cases) in the cells with a correct model, also after
   Holm's correction, as `../item-fit-function/` did.
3. Q1 is removed, if rule 6 says so, and the help page gets the numbers.

## Cost

About 300 to 400 processor hours for 206,000 datasets, which is 6 to 8 hours on GitHub with 20 jobs of 4 processors at a time (study 1:
145 hours, 2 hours and 41 minutes). This is a rough estimate: about 3 seconds per dataset with one factor, 4 to 12 with several factors, and
30 hours for the refits of Q1. It rests on the times of `../item-fit-function/` (.4 to 1.2 seconds for one test with normal draws and 1000
cases) and on a measurement of the approximation for `all` (1.4 to 3.4 seconds for 21,000 persons and 12 to 30 items). The trial gives the
time per cell.

## Left out

- **Estimating the distribution of the factor**, as in Woods & Thissen (2006), which the plan proposed. `free` makes it unnecessary: it removes
  the influence of every distribution, needs no choice among curves (the likelihood ratio test of Woods & Thissen rejects a normal factor in
  .095 of the datasets, p. 290) and no second estimation. It stays the way out if `free` fails.
- **Calibrating `checked`:** with a normal factor it flags a little less than .05, because its two tests tend to reject together. Its p-values
  could be corrected for this. The gain would be small (inference), so it is not tried.
- **Why the new test keeps its level with values missing at random**, where Q1 did not. The plan wanted to repeat six cells with the second fit. This would
  not change any decision.
- **Groups and second-order factors:** the level is known (`../item-fit-function/`), and every group is tested by itself.
- Ordinal answers analysed as continuous, careless persons and a residual variance that changes with the factor stay in study 2, several
  misfitting items in study 5.

## Limits

- All factors of a model have the same shape and are related by transformed normal variables.
- One misfitting item, one size and N = 500 for the power; study 1 has the map over sizes and N.
- Distributions between `normal` and `free`, for example with an open skewness and kurtosis only, are not tried. They might find more with few items.
- With values missing at random the simulated cases get their missing cells independently of their answers, as now. If a cell of part E fails,
  drawing these cells given the answers would be the next thing to try.

## Files

| File | Content |
|---|---|
| `expected.R`, `expected.csv` | expected rates in small models, without simulated datasets |

```sh
Rscript dev/simulations/item-fit-robustness/expected.R          # expected.csv, 16 minutes with 4 processes
Rscript dev/simulations/item-fit-robustness/expected.R check    # checks of the calculation, 2 minutes
```

The code of the study follows after the approval of this design.
