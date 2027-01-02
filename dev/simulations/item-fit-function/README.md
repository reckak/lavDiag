# The finished `item_fit()`: rare answers, further models, and the data of study 1

Developer material, not part of the built package (`dev/` is in `.Rbuildignore`).

**Status:** finished, run on GitHub on 2027-01-02. Both tests of `item_fit()` keep their level in all 36 situations with a correct
model: they flag .041 to .061 (`"sum"`) and .045 to .065 (`"max"`) of the items that follow the model. Two parts of the method
changed because of this study: bins with rare answers are joined, and `"sum"` takes its reference from sums of drawn cases in
groups of at most 500 cases (`dev/decisions.md`, entry 108).

## Questions

Study 1 (`../item-fit-confirm/`) chose the test of `item_fit()` (`dev/decisions.md`, entry 105). It ran with its own code, for one
group, complete data, items of one type and at least four items per factor. The function is new code and accepts more models. Open
were:

1. **Same results.** Does the function give the rates of study 1 for the same data? (Part a)
2. **Rare answers.** What happens where the model is almost certain of the answer to an item? The question came up when the
   finished function was checked: with steep items of two categories `test = "max"` flagged many items that follow the model.
   (Part b)
3. **Further models.** Does the test keep its level with groups, equality constraints, missing values, continuous and ordinal
   items together, and three items per factor? In which group does it show a misfit? (Part c)
4. **The reference of `"sum"`.** Are normal draws good enough, or does it need sums of drawn cases, as `"max"` does? (Part d)

This is a check of the function. The planned studies 3 and 4 (`../item-fit-plan.md`) look at more models and at the power there.

**Rule**, that of study 1: at most .075 of the items that follow the model are flagged in a situation. Up to .10 is tolerated and
named.

## Rare answers

The residuals of an item are summed in bins of the factor and divided by their standard deviation, which comes from at least
20,000 simulated cases. Take a steep item of two categories and a bin in which nearly everybody solves it. If a wrong answer has a
probability of one in a million there, none of the about 1000 simulated cases of this bin gives one. Their residuals are then all
positive and hardly differ, so their standard deviation is far too small and their mean is not 0. Every observed dataset without a
wrong answer in this bin gets a large standardized residual. `"sum"` divides by the exact variance given the factor and suffers
less.

**Solution.** Bins are joined with their neighbours until the model expects at least one answer in each that is not the most
probable one, and at least 20 such answers among the simulated cases (the second limit matters above 1000 cases). This is the
usual rule for small expected counts in chi-square tests. An item with fewer than three bins left is not tested, because two bins
say nothing about the shape of the curve that the slope and the threshold do not take up.

Another way would be to add a constant to the variance of every bin. In a first trial, which is not stored, it kept the level as
well. Joining was chosen because users know it from other tests, and because the standard errors and the pointwise band of
`item_fit_plot()` are right only then.

## Design

| Part | Cells | Datasets |
|---|---|---|
| a | four cells of part A (correct model) and four of part C (up to 24 kinds and sizes of misfit) of study 1, the same datasets | 1000, in part C 100 per misfit |
| b | five correct models with rare answers or steep items, N = 300 and 1000, two of them also 5000; these two also with a misfitting item. Every dataset with and without joined bins | 500, with N = 5000 and with the misfit 200 |
| c | twelve correct models that study 1 did not have, N = 300 and 1000; three kinds of misfit in two groups of 500 | 400, with a misfit 300 |
| d | two correct models of part b, N = 200, 300, 500 and 1000, `"sum"` with both references | 500 |

- **Every dataset** is fitted with lavaan as a user would do it (ML with a mean structure, FIML with missing values, WLSMV with
  ordinal items) and tested with `item_fit()` and its default settings, once with `test = "sum"` and once with `test = "max"`. The
  reference of `"sum"` therefore consists of sums of drawn cases in groups of at most 500 cases and of normal draws otherwise,
  here in the cells with one group and N = 1000 or 5000.
- **Loadings** are .5 to .8 unless stated otherwise. Five categories have 10 / 20 / 40 / 20 / 10% of the answers, shifted from
  item to item. The items with two categories are solved by 7 to 93% of the persons in the scale with 10 items and by 2 to 98% in
  the one with 24.
- **Two groups** have half of the cases each. The second one has the mean .3 and the SD 1.2.
- **Missing at random:** the first item is complete, and the higher its value, the more often the others are missing, 30% on
  average. So a quarter of all values is missing, as in the models with values missing completely at random.
- **Misfit in part b:** 5% of the persons fail item 3 whatever their value of the factor is, as by carelessness. The size of this
  misfit, as defined in study 1, is .17 SD (10 items) and .14 SD (24 items).
- **Misfit in part c:** item 3 is curved in group 1 (the quadratic part has 6% of the variance of its true score), or its
  intercept is .25 higher in group 2, or its loading there is .5 instead of .8. The fitted model holds loadings and intercepts
  (thresholds) equal in all three cases. The size of the curvature is .20 SD for continuous items and .11 SD for items with five
  categories.
- **Not used** are datasets whose fit does not converge or is improper, or in which a category is empty in one group: 34,900
  datasets were drawn and 34,542 analysed (`cells.csv`).

## Results

Numbers from `results/rates.csv`, unless stated otherwise. Rates are shares of the items with p <= .05. **"/"** separates them
from the share of the datasets in which at least one item that follows the model is flagged after Holm's correction (within a
group). Standard errors are at most .006 and .020 for the correct models, and .034 for the rate of a misfitting item.

### Rare answers (part b)

| Model | N | `"sum"`: joined | not joined | `"max"`: joined | not joined | Bins left | Items not tested |
|---|---|---|---|---|---|---|---|
| 10 items, two categories, loadings .9 | 300 | .050 / .058 | .042 / .071 | .045 / .052 | .505 / 1.000 | 4.9, 8.3 | .043, .001 |
|  | 1000 | .049 / .049 | .055 / .140 | .046 / .041 | .597 / 1.000 | 5.7, 10.4 | .011, .000 |
|  | 5000 | .061 / .070 | .075 / .175 | .065 / .085 | .676 / 1.000 | 5.6, 10.5 | .001, .000 |
| 24 items, two categories, loadings .7 and .8 | 300 | .043 / .037 | .040 / .084 | .048 / .045 | .144 / .792 | 6.4, 10.8 | .028, .014 |
|  | 1000 | .048 / .062 | .056 / .220 | .050 / .066 | .286 / 1.000 | 7.3, 13.4 | .002, .000 |
|  | 5000 | .052 / .045 | .067 / .190 | .047 / .065 | .398 / 1.000 | 7.3, 13.2 | .011, .000 |
| 6 items, two categories, the rarer answer given by 3 to 9% | 300 | .045 / .029 | .051 / .038 | .049 / .034 | .069 / .114 | 5.3, 7.2 | .190, .099 |
|  | 1000 | .061 / .052 | .061 / .052 | .054 / .040 | .070 / .104 | 6.8, 11.1 | .065, .017 |
| 6 items, five categories, most answers in the lowest | 300 | .052 / .054 | .052 / .054 | .049 / .056 | .048 / .054 | 9.2, 17.7 | .000, .000 |
|  | 1000 | .048 / .048 | .048 / .048 | .048 / .048 | .049 / .048 | 9.7, 19.0 | .000, .000 |
| 8 items, five categories, loadings .9 | 300 | .051 / .040 | .051 / .040 | .048 / .048 | .047 / .062 | 10.0, 19.5 | .000, .000 |
|  | 1000 | .056 / .058 | .056 / .058 | .054 / .068 | .054 / .068 | 10.0, 20.0 | .000, .000 |

"Bins left": mean number after joining, of 10 (`"sum"`) and 20 (`"max"`). "Items not tested": `"sum"`, `"max"`.

- **Without joined bins `"max"` cannot be used** for many or steep items of two categories: it flags .144 to .676 of the items
  that follow the model. With joined bins it is .045 to .065.
- **`"sum"` suffers less:** without joined bins it flags .040 to .075 of these items, but after Holm's correction at least one of
  them in .071 to .220 of the datasets.
- **Items with five categories** need hardly any joined bins, and nothing changes.
- **Some items are left out.** With 300 cases and a rarer answer given by 3 to 9% of them, .190 (`"sum"`) and .099 (`"max"`) of
  the items are not tested.

With a misfitting item (in brackets: the other items):

| Model | N | `"sum"`: joined | not joined | `"max"`: joined | not joined |
|---|---|---|---|---|---|
| 10 items, two categories, loadings .9 | 300 | .811 (.046) | .833 (.042) | .754 (.048) | .775 (.450) |
|  | 1000 | 1.000 (.058) | 1.000 (.066) | 1.000 (.064) | .989 (.593) |
| 24 items, two categories, loadings .7 and .8 | 300 | .303 (.047) | .359 (.048) | .247 (.053) | .338 (.161) |
|  | 1000 | .870 (.042) | .870 (.050) | .765 (.048) | .735 (.270) |

- **Joining costs some power for this misfit**, which sits just where the model is almost certain of the answer. With 300 cases
  `"sum"` finds the item in .811 instead of .833 of the datasets (10 items) and in .303 instead of .359 (24 items), with 1000
  cases equally often. For `"max"` there is nothing to compare: without joined bins it also flags .161 to .593 of the other items.

### Further models (part c)

| Model | `"sum"`: N = 300 | N = 1000 | `"max"`: N = 300 | N = 1000 |
|---|---|---|---|---|
| two groups, all parameters free, continuous | .051 / .028, .035 | .050 / .045, .033 | .049 / .037, .025 | .048 / .045, .030 |
| two groups, equal loadings and intercepts, continuous | .048 / .045, .022 | .051 / .045, .040 | .045 / .040, .020 | .048 / .062, .065 |
| two groups, equal loadings and thresholds, five categories | .054 / .049, .041 | .050 / .065, .045 | .048 / .049, .049 | .052 / .040, .058 |
| continuous items and items with five categories | .051 / .043 | .052 / .060 | .053 / .030 | .046 / .028 |
| three factors with three items each, continuous | .052 / .035 | .054 / .050 | .048 / .033 | .055 / .058 |
| the same, five categories | .055 / .050 | .046 / .070 | .056 / .048 | .053 / .058 |
| a quarter of the values missing completely at random, continuous (FIML) | .053 / .045 | .051 / .043 | .053 / .058 | .052 / .052 |
| a quarter missing at random, continuous (FIML) | .046 / .037 | .049 / .037 | .049 / .050 | .052 / .040 |
| a quarter missing at random, five categories (pairwise) | .051 / .030 | .049 / .050 | .060 / .045 | .045 / .028 |
| second-order factor, continuous | .046 / .060 | .041 / .020 | .052 / .033 | .045 / .035 |
| two correlated errors of different factors, continuous | .046 / .043 | .044 / .028 | .045 / .037 | .046 / .037 |
| equal loadings of all items, continuous | .046 / .058 | .052 / .050 | .048 / .033 | .052 / .048 |

With two groups the second number is given for each group.

- **The level is kept everywhere.** Over all 36 correct models of parts b and c `"sum"` flags .050 and `"max"` .050 on average,
  with p <= .01 .010 and .010. After Holm's correction at least one item is flagged in .045 and .046 of the datasets on average,
  at most .070 and .085.

Misfit in one of two groups with equal loadings and intercepts (thresholds), item 3 and in brackets the other items:

| Misfit | `"sum"`: group 1 | group 2 | `"max"`: group 1 | group 2 |
|---|---|---|---|---|
| item 3 curved in group 1, continuous | .973 (.069) | .057 (.053) | .957 (.065) | .037 (.047) |
| item 3 curved in group 1, five categories | .613 (.055) | .057 (.049) | .563 (.057) | .060 (.043) |
| intercept of item 3 higher in group 2, continuous | .057 (.049) | .067 (.064) | .053 (.050) | .060 (.055) |
| intercept of item 3 higher in group 2, five categories | .057 (.049) | .063 (.051) | .043 (.047) | .070 (.045) |
| loading of item 3 lower in group 2, continuous | .060 (.040) | .063 (.055) | .080 (.039) | .063 (.047) |
| loading of item 3 lower in group 2, five categories | .027 (.054) | .070 (.046) | .033 (.051) | .070 (.039) |

- **The test shows the group.** An item that is curved in group 1 is found there in .973 (continuous) and .613 (five categories)
  of the datasets, and flagged in group 2 in .057 and .057. Study 1 found this kind of misfit as often in one group of 500 cases:
  .95 with continuous items and the size .15, .59 with five categories and the size .10 (6 items, loading .8;
  `../item-fit-confirm/results_partC/rates.csv`). The older test with Q1 flags such an item in the other group as well, in up to
  .36 of the datasets (`../item-fit-reference/results_actions_groups/summary.csv`).
- **It does not see violated equality constraints.** An item whose intercept or loading differs between the groups is flagged in
  .027 to .080. This is intended: the test is about the shape of the curve. `constraint_tests()` is made for the constraints.

### The data of study 1 (part a)

Means over the kinds and sizes of misfit, from `results/study.csv`:

| Data | Items | `"sum"`: function | study 1 | `"max"`: function | study 1 |
|---|---|---|---|---|---|
| 6 items, two categories, N = 200 | follow the model | .047 | .048 | .047 | .049 |
| 12 items, two categories, N = 1000 | follow the model | .048 | .049 | .045 | .052 |
| 12 items, three categories, N = 200 | follow the model | .048 | .051 | .046 | .060 |
| 3 x 4 items, five categories, N = 1000 | follow the model | .049 | .049 | .049 | .050 |
| 6 items, two categories, N = 200, with a misfit | misfitting | .076 | .080 | .070 | .081 |
|  | follow the model | .051 | .051 | .050 | .052 |
| 12 items, two categories, N = 500, with a misfit | misfitting | .220 | .231 | .212 | .245 |
|  | follow the model | .052 | .055 | .052 | .060 |
| 4 items, three categories, N = 500, with a misfit | misfitting | .156 | .159 | .153 | .157 |
|  | follow the model | .059 | .060 | .055 | .058 |
| 6 continuous items, N = 500, with a misfit | misfitting | .277 | .278 | .257 | .264 |
|  | follow the model | .052 | .053 | .051 | .053 |

- **The function repeats the study.** With a misfit `"sum"` finds .182 of the items instead of .187, averaged over the four cells.
- **`"max"` finds slightly less with two categories,** .141 instead of .163 (`"sum"`: .148 and .155). The study used normal draws
  for it, which reject a little too often there, and did not join bins.

### The reference of `"sum"` (part d)

Items with p <= .05 / with p <= .01 / datasets with an item flagged after Holm's correction (standard error at most .013):

| Model | N | sums of drawn cases | normal draws |
|---|---|---|---|
| 10 items, two categories, loadings .9 | 200 | .037 / .008 / .048 | .042 / .012 / .065 |
|  | 300 | .038 / .008 / .037 | .040 / .011 / .060 |
|  | 500 | .043 / .007 / .025 | .048 / .008 / .042 |
|  | 1000 | .047 / .008 / .040 | .048 / .011 / .055 |
| 24 items, two categories, loadings .7 and .8 | 200 | .048 / .010 / .047 | .051 / .012 / .078 |
|  | 300 | .046 / .008 / .028 | .049 / .010 / .067 |
|  | 500 | .043 / .007 / .036 | .046 / .009 / .054 |
|  | 1000 | .045 / .008 / .040 | .046 / .010 / .058 |

- **With 200 and 300 cases normal draws flag slightly too much.** After Holm's correction at least one item that follows the model
  is flagged in .060 to .078 of the datasets; in the first run (see "Stored run") it was .094 with other datasets of the first
  scale and N = 300. Holm's correction needs exact p-values below .005, and there the normal distribution is not exact enough for
  the skewed sums of so few cases.
- **Sums of drawn cases stay below .05**, with 200 to 500 cases at .025 to .048. They are slightly too strict instead.
- **With 500 and 1000 cases normal draws are good enough** (.042 to .058), and they are faster, above all in large groups. The
  limit of 500 cases is on the safe side.

### Test of the skewness

With a correct model it warns in .028 to .069 of the datasets (`results/cells.csv`), about as often as it should. It also reacts
to a single misfitting item: in .557 of the datasets with the curved continuous item in group 1, and in .946 if 5% of 1000 persons
fail one of ten steep items whatever their value of the factor is. The factor is normal in both cases. In the second one the nine
other items are not flagged more often than usual (after Holm's correction at least one of them in .048 of the datasets). So a
warning together with one flagged item points to the item, not to the factor.

## What follows

- `item_fit()` joins bins with rare answers, and `"sum"` takes its reference from sums of drawn cases in groups of at most 500
  cases (entry 108).
- The help page says for which models the level was checked, that violated equality constraints are not seen, and that items with
  very rare answers are not tested.
- Studies 3 and 4 can take the level of these models as known and look at the power, at more factors, at stronger forms of missing
  values and at the models that still get Q1.

## Limits

- **Power** was not studied for the further models, except for one form of misfit in two groups and one in scales of two
  categories.
- One strength of missing values, two groups, at most three factors, one misfitting item, normal factors and errors.
- At most 1000 cases, apart from two models with 5000.
- Models with cross-loadings, with correlated errors within a factor or with fewer than three items per factor still get Q1 and
  are not in this study.

## Files

| File | Content |
|---|---|
| `common.R` | cells, data, fits, and the analysis of one dataset with `item_fit()` |
| `chunk_plan.R`, `run_chunk.R` | division into jobs, and one job |
| `summarise.R` | tables from the results of the jobs |
| `results/rates.csv` | rates per cell, condition, variant, test, kind of item and group, with standard errors |
| `results/study.csv` | part a next to study 1 |
| `results/cells.csv` | datasets analysed and left out, warnings for skewness, seconds per call |

## How to run it

The study runs the code of the working tree, not the installed package. One cell:

```sh
SIM_CELL=b_steep2_N300 SIM_FROM=1 SIM_TO=20 SIM_WORKERS=4 Rscript dev/simulations/item-fit-function/run_chunk.R
SIM_PLAN=table Rscript dev/simulations/item-fit-function/chunk_plan.R     # all cells and jobs
```

All of it on GitHub, 65 jobs, with the branch that holds the code under study:

```sh
gh workflow run item-fit-study.yaml --ref <branch> -f study=item-fit-function -f cells=. -f datasets=1000 -f chunk=auto -f lavaan=cran -f out=results
```

**Stored run:** run [53304487357](https://github.com/reckak/lavDiag/actions/runs/53304487357) on GitHub Actions on 2027-01-02, 65
jobs with 4 cores each, 1 h 55 min, R 4.6.2, lavaan 0.7-4 from CRAN, code of commit `6c2b1f3`. A first run of parts a to c in the
night before, with normal draws as the reference of `"sum"` for all N and 100 instead of 200 datasets with N = 5000, led to part
d. Its tables are not stored; its rates for `"max"` were practically the same, and those for `"sum"` close to the present ones.
The raw results of the stored run are in `simulation-results/item-fit-function/` of the main checkout, which is not tracked.
