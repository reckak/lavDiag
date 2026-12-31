# The finished `person_fit()`: level in further models, accuracy and speed

Developer material, not part of the built package (`dev/` is in `.Rbuildignore`).

**Status:** run on 2026-12-31. For the same data `person_fit()` gives the rates of the earlier study. Its default reference
`"conditional"` keeps the level in all 15 cells without deviating persons, also with cross-loadings, correlated errors, second-order
factors, a bifactor model, two groups, and mixed items with missing answers. `"marginal"` fails in the two cells with items of two
categories; the function warns there. No model has to be rejected. The decisions are entries 79 to 84, 87, 92 and 96 of
`dev/decisions.md`.

## Questions

The study `../person-fit/` chose the method of `person_fit()` (`dev/decisions.md`, entries 70 to 77). It ran with its own
code, which covers one group and items that load on one factor each, with uncorrelated errors. The function computes the
distance in another way and accepts more models. Open were:

1. Does the function give the same rates as the earlier study for the same data?
2. Does it keep the level in the models that the earlier study did not cover?
3. How exact and how fast is its distance, how much do the p-values depend on the smoothing over the scores, and what do
   parallel workers save? (`distance_checks.R`, `timing.R`)
4. Up to how many categories is chi-square wrong for ordinal items that are analyzed as continuous? (`categories.R`)
5. How many of the persons who follow the model have extreme factor scores in `person_fit_plot(type = "scatter")`, also if answers
   are missing? (`extreme_scores.R`)

**Rule**, fixed with the plan of the function before the run and the same as in the earlier study: the level is kept if
.04 to .06 of the persons who follow the model are flagged at p <= .05, and .025 to .075 in every inner group. These are
the four groups of true factor values between -2 and 2 SD and, with several factors, the three groups of persons below the
95% quantile of the squared distance of the factor values from their mean. If a model fails, the function rejects it or the
help page says so; the maintainer decides.

## Design

19 cells with 100 datasets of 1000 persons each. Every dataset is drawn from the model of its cell. The same model is
then fitted with lavaan (ML with a mean structure for continuous items, otherwise WLSMV, without standard errors and
tests), and `person_fit()` tests all persons with its default of 100,000 simulated ones.

Tests: **C** `reference = "conditional"`, **M** `"marginal"`, **X** chi-square, **R** fitting again (`refit = TRUE`) with the
reference before it.

| Cell | Model | Items | Deviating persons | Missing answers | Tests |
|---|---|---|---|---|---|
| `c01`* | one factor, 12 items | five categories | | | C, M |
| `c02`* | three factors, 4 items each | three categories | | | C, M |
| `c03`* | three factors, 4 items each | mixed | | | C, M |
| `c04`* | three factors, 4 items each | five categories | | 30% | C |
| `c05`* | one factor, 12 items | five categories | 30% random answers | | C, C + R |
| `c06`* | three factors, 4 items each | five categories | 10% random answers | | C, C + R |
| `c07`* | three factors, 4 items each | continuous | 30% random answers | | X, X + R |
| `c08` | one factor, 12 items | mixed | | 15% | C |
| `c09` | three factors, 4 items each | mixed | | 30% | C |
| `c10` | three factors, two cross-loadings (.3), three correlated errors (.3, -.3, .4) | five categories | | | C, M |
| `c11` | as `c10` | three categories | | 15% | C |
| `c12` | second-order factor (loadings .6 to .8) over four factors, 3 items each | five categories | | | C, M |
| `c13` | bifactor: general factor and three specific ones (loadings .3 to .5), 12 items | five categories | | | C, M |
| `c14` | one factor, 12 items; two groups of 500 with other factor means (0, .5) and variances (1, 1.4); two items with other loadings and thresholds | five categories | | | C, M |
| `c15` | five factors, 4 items each, correlations from -.3 to .6 | three categories | | | C, M |
| `c16` | one factor, 12 items | ten categories | | | C, M |
| `c17` | one factor, 12 items, two pairs with error correlations of .6 | two categories | | | C, M |
| `c18` | one factor, 12 items | five categories | 10% random answers | 15% | C, C + R |
| `c19` | one factor, 12 items of similar difficulty (thresholds -.2, 0, .2) | two categories | | | C, M |

\* The data of the earlier study: the same persons for the same model.

- **Not in the table:** loadings are evenly spaced from .5 to .8 within a factor, factors correlate by .3, and the
  thresholds of three successive items are shifted by -.5, 0 and .5, unless stated otherwise. The percentages of the
  categories are those of the earlier study (five categories: 10 / 20 / 40 / 20 / 10). Ten categories have evenly spaced
  thresholds from -1.6 to 1.6. "Mixed" is continuous and five categories in turn. Answers are missing completely at random.
- **Groups of true factor values** have the borders -2, -1, 0, 1 and 2 SD of the sum of the factors (`c13`: of the general
  factor; `c14`: within the own group). With several factors there are four more groups, by the squared distance of the factor
  values from their mean, with borders at its 50, 80 and 95% quantiles. The last ones hold the persons who are unusual on
  several factors at once.
- **Standard errors** come from the variation between datasets (`*_se` in the tables). They are at most .0007 for the overall
  rates, .0023 in the inner groups and .0055 in the outer ones.
- **Not analyzed** are datasets in which a category is missing or the fit does not converge or is improper. They are counted
  in `results/cells.csv` and not replaced.

## Results

### Level

Share of the persons who follow the model with p <= .05 (`results/level.csv`): overall, lowest and highest of the four groups of
true factor values between -2 and 2 SD, and below -2 / above 2 SD. Bold: outside the limits of the rule.

| Cell | | C: overall | -2 to 2 SD | below / above | M: overall | -2 to 2 SD | below / above |
|---|---|---|---|---|---|---|---|
| `c01` | one factor, five categories | .051 | .050 to .053 | .051 / .058 | .051 | .038 to .060 | .013 / .011 |
| `c02` | three factors, three categories | .050 | .044 to .060 | .056 / .067 | .050 | .033 to .059 | .008 / .012 |
| `c03` | three factors, mixed | .050 | .048 to .052 | .045 / .057 | .050 | .045 to .054 | .031 / .041 |
| `c04` | three factors, five categories, 30% missing | .051 | .047 to .051 | .058 / .061 | | | |
| `c08` | one factor, mixed, 15% missing | .050 | .049 to .052 | .055 / .054 | | | |
| `c09` | three factors, mixed, 30% missing | .049 | .048 to .051 | .053 / .057 | | | |
| `c10` | cross-loadings, correlated errors | .050 | .049 to .053 | .061 / .055 | .050 | .042 to .055 | .022 / .018 |
| `c11` | the same, three categories, 15% missing | .050 | .045 to .060 | .055 / .053 | | | |
| `c12` | second-order factor | .050 | .047 to .054 | .060 / .055 | .050 | .043 to .056 | .022 / .022 |
| `c13` | bifactor | .051 | .049 to .052 | .054 / .059 | .051 | .040 to .059 | .018 / .018 |
| `c14` | two groups | .051 | .048 to .056 | .048 / .056 | .051 | .033 to .061 | .011 / .008 |
| `c15` | five factors, three categories | .051 | .047 to .059 | .062 / .060 | .050 | .038 to .058 | .014 / .011 |
| `c16` | ten categories | .050 | .049 to .053 | .063 / .054 | .050 | .039 to .056 | .019 / .018 |
| `c17` | two categories, correlated errors | .051 | .043 to .055 | .031 / .020 | .051 | **.013 to .072** | .000 / .001 |
| `c19` | two categories, similar difficulty | .049 | .047 to .062 | .029 / .041 | .050 | **.008 to .072** | .000 / .000 |

- **C, the default, keeps the level in all 15 cells.** It flags .049 to .051 of the persons overall and .043 to .062 in the
  groups between -2 and 2 SD. With p <= .01 it flags .008 to .011 (`rate_01`).
- **Persons who are unusual on several factors at once** (`distance_1` to `distance_4`): in the nine cells with several factors, C
  flags .048 to .055 of the persons in the three inner groups and .041 to .056 beyond the 95% quantile. M flags .026 to .067
  and .013 to .038; in `c02` it is close to the limit (.026).
- **M keeps it in 9 of 11 cells.** It fails in both cells with two categories, where it flags at most .001 of the persons beyond
  2 SD. In the other cells it flags average persons more often than those with low or high factor values, as in the earlier
  study. The maintainer decided that the function measures this for the model at hand and warns (`dev/decisions.md`, entry
  87). It warns in all 100 datasets of `c02`, `c15`, `c17` and `c19`, which have two or three categories, in 46 of `c14` and in
  none of the six others (`warned` in `results/cells.csv`). The second group of `c14` has a higher mean, so that its answers
  are skewed.
- **M on other scales** (`distance_checks.log`, section 8: one factor, known parameters): it fails for 6, 12 and 24 items of two
  categories. For 12 items it keeps the level as soon as two of them have five categories or one is continuous. It fails also
  without any item of two categories, with three (.022 to .065) and with five skewed categories (.009 to .071).
- **What the function measures about M** (`distance_checks.log`, section 9: 88 scales, known parameters): it groups the simulated
  persons by their factor scores, not by the true factor values, which an analysis does not know. By scores the
  differences are larger, so the warning is stricter than the rule above. It comes for all 34 scales that break the rule, among
  them nearly all with two or three categories and all with strongly skewed answers. It also comes for 8 of the 54 scales
  that keep it: `c02`, `c15`, and six whose four or five categories are used equally often. No scale with four to ten
  categories and more answers in the middle gets a warning unless the answers are skewed.
- **Range in the plot** (`plot_range.log`): with `range = "narrowest"`, the default of `person_fit_plot()`, .2 to 2.3% of the
  answers of persons who follow the model are outside the 95% range, and with `"central"` 0 to .8% (2 to 7 categories). Of random
  answers it is 10 to 23% and 4 to 16% with five or seven categories, but hardly any with two.
- **Beyond 2 SD** C flags .045 to .067 of the persons, but only .020 to .041 with two categories. The rule does not cover these
  groups, which hold 2% of the persons each.
- **Scores that explain much of the distances** do no harm to the level: in `c19` they explain .81 of the variance
  (`distance_checks.log`, section 6).
- **Persons with complete answers although many are missing:** with 30% of the answers missing, C flags .027 and .031 of the
  persons without any missing answer (1.4% of the sample), but .052 and .054 of those with three or more (`missing_1`,
  `missing_3`; standard errors .005 and .001). The earlier study had the same for `c04` (.032 and .054). The number of missing
  answers enters the standardization as a linear term, which fits the rare persons at the edge less well.
- **Two groups:** .050 and .051 (C), .050 and .052 (M).

### Deviating persons and fitting again

`results/power.csv`, `results/refit.csv`; `"conditional"` and, for `c07`, chi-square.

| Cell | | Found: one fit | fitting again | Wrongly flagged: one fit | fitting again | Rounds, persons left out |
|---|---|---|---|---|---|---|
| `c05` | one factor, five categories, 30% random | .545 | .879 | .002 | .027 | 4.7, 215 |
| `c06` | three factors, five categories, 10% random | .761 | .865 | .015 | .046 | 2.0, 77 |
| `c07` | three factors, continuous, 30% random | .441 | .736 | .002 | .017 | 4.5, 154 |
| `c18` | one factor, five categories, 10% random, 15% missing | .766 | .872 | .016 | .046 | 2.0, 77 |

Fitting again finds more of the careless persons also if answers are missing (`c18`), which the earlier study did not cover, and
flags at most .046 of the others. It settled in every dataset, after at most seven rounds.

### Compared with the earlier study

For the same data (`c01` to `c07`; `results/comparison.csv`) the rates overall and the shares found differ by at most .002, the
rates in the inner groups by at most .0014, and in the outer ones by at most .004. The function uses 100,000 simulated
persons instead of 20,000 and another calculation of the distance.

### Accuracy, speed and smoothing

`distance_checks.log`, with known parameters:

- **Accuracy** (sections 1 and 2): the RMS error of the distance is .001 to .006 of its SD in eight of ten models, with up to ten
  factors and 60 items. It is .06 in two difficult models with two categories (error correlations of .6; loadings up to .98 on
  three factors). Twice as many nodes reduce it by at most two fifths.
- **lavaan** (sections 3 and 4): with its default of 2000 draws the error is .014 to .030 for ordinal and mixed items, and a person
  takes 5 to 10 instead of .03 to .10 milliseconds. For continuous items both agree to 1e-14, except where lavaan 0.7-4 is not
  right: second-order factors, one missing answer in a pair of items with correlated errors, and no answer to any item of a
  factor.
- **Speed** (section 5; `timing.log`): the distances of 100,000 persons take 3 to 8 seconds with 12 items of five categories and
  24 seconds with 60 items or ten factors. The whole function takes 6 seconds for 12 items and 12 for 25, with fitting again
  about twice as long. Four workers save a third at most.
- **Smoothing** (section 6): half or twice the basis dimension of the smooth terms changes the p-values near .05 by .04 to .05 (RMS)
  for items with two categories, by .01 to .02 with three and by at most .005 with five. The decision at .05 changes for 2.6 to
  3.8%, .5 to 1.2% and at most .2% of the persons. The share of flagged persons stays between .047 and .051.
- **Scores that determine the distances** (section 7): their share of the variance is 1.00 with three items of two categories, and
  with 6, 12 or 24 of them if all thresholds are 0. The function stops above .90.

### Ordinal items analyzed as continuous

`categories.csv`: more categories do not help. With 40% of the answers in the lowest category, chi-square flags .10 of the persons
overall with 5 categories and .12 with 20, and .23 and .31 of those between 1 and 2 SD, but hardly anybody below -1 SD. With
symmetric answers the overall rate is right (.046 to .047), but .020 to .029 are flagged between 1 and 2 SD and at most .005 beyond.
Only three categories with 87% of the answers in the middle one are different: .40 and .57 of the persons beyond 2 SD are flagged.

### Extreme factor scores in the scatter plot

`extreme_scores.log`. The horizontal axis of `person_fit_plot(type = "scatter")` is a p-value for the distance of a person's factor
scores from the mean. It should be at most .05 for 5% of the persons who follow the model.

- **Two definitions, known parameters** (section 1). With complete answers they give the same decision at .05 for all but 0 to 1.6%
  of the persons. With missing answers only the first one treats persons alike, because scores from fewer answers lie closer to the mean.
  Share with p <= .05 by number of missing answers: lowest and highest value over seven scales (5, 3 or 2 categories, skewed or mixed
  items; one, three or five factors). The standard error of a value is .002 to .015, because some groups have only 200 persons:

  | Covariance matrix of the scores | 10% missing: none | one | two or more | 30% missing: none | one | two or more |
  |---|---|---|---|---|---|---|
  | of persons with the same answered items (`person_fit()`) | .050 to .061 | .046 to .054 | .033 to .078 | .038 to .057 | .052 to .073 | .044 to .062 |
  | of all simulated persons | .055 to .078 | .046 to .059 | .005 to .053 | .055 to .144 | .058 to .114 | .017 to .098 |

- **Nine items with two categories** on one factor, the eighth scale, have few different scores. With complete answers nobody is extreme,
  because the lowest and the highest score are not rare enough. With 10% of the answers missing it is .035 of the persons, .053 without and .008 to
  .029 with one to three missing answers. With 30% missing it is .048, but this is the mean of very different shares: .090 without missing
  answers, .076 and .062 with one and two, .015 with five or more. On this scale persons with more and with fewer answers are not
  comparable, also with the definition of `person_fit()`; with the other one they differ even more (.119 with one missing answer, .000 with
  five or more).
- **`person_fit()` with estimated parameters** (section 2: 19 cells, 20 datasets of 1000 persons each): .047 to .050 of the persons have
  p <= .05 and .009 to .011 have p <= .01, with continuous, ordinal and mixed items, in both groups of `c14` and with 15 or 30% of
  the answers missing. The two cells with 12 items of two categories on one factor have fewer (`c17` .034, `c19` .037, and nobody with p <= .01).
  Both p-values are at most .05 for .0011 to .0032 of the persons (.0025 with two independent tests), and for nobody in these two
  cells.

### Checks of the results

- All rates of `level.csv` and `power.csv` were calculated again from the chunks with separate code: same numbers.
- Two datasets of each of 12 cells were computed again on Windows, with mgcv 1.9-5 instead of 1.9-4: the same number of flagged
  persons in every case.
- A program in another language (own distance, own simulated persons, regression splines instead of mgcv; not stored) gave the
  same decision at .05 for all persons of two datasets of the earlier study with five categories, and another one for .7% of the
  persons with three and 2.2% with two categories. For p-values between .02 and .10 the RMS difference was .002, .008 and .024.

### Notes on the stored run

GitHub Actions, run 52977241120 of 2026-12-31, commit 3801c4d: Ubuntu, 4 workers per cell, lavaan 0.7-4, mgcv 1.9-4, no dataset
lost (`results/cells.csv`). The only warnings of the function are those about `"marginal"`. The 19 jobs took 2 to 14 minutes each.
Two earlier runs on the same day gave the same counts in all 1900 datasets: the first one (52866605505, commit bbd4085) lacked
the groups by squared distance, the second one (52874608229, commit ffdadf4) the measure of `"marginal"`. `distance_checks.log`, `categories.csv` and
`timing.log` come from a Windows computer that was busy with other work.

## How to run

From the repository root. Settings are environment variables, described in the headers of the scripts. The workers load the
package with `pkgload::load_all()`, so nothing has to be installed, except for `timing.R`.

```sh
SIM_PLAN=table Rscript dev/simulations/person-fit-function/chunk_plan.R         # lists the cells
SIM_OUT=results_local SIM_CELL=c08_one12_mixed_mcar15 SIM_FROM=1 SIM_TO=100 SIM_WORKERS=4 \
  Rscript dev/simulations/person-fit-function/run_chunk.R                       # one cell
SIM_OUT=results_local Rscript dev/simulations/person-fit-function/summarise.R

Rscript dev/simulations/person-fit-function/distance_checks.R > dev/simulations/person-fit-function/distance_checks.log
Rscript dev/simulations/person-fit-function/categories.R
Rscript dev/simulations/person-fit-function/plot_range.R > dev/simulations/person-fit-function/plot_range.log
Rscript dev/simulations/person-fit-function/extreme_scores.R > dev/simulations/person-fit-function/extreme_scores.log
Rscript dev/simulations/person-fit-function/timing.R <library with lavDiag> > dev/simulations/person-fit-function/timing.log
```

On GitHub with `.github/workflows/item-fit-study.yaml`; the steps and limits are described in
`../item-fit-reference/README.md`, "Running on GitHub Actions":

```sh
gh workflow run item-fit-study.yaml --ref <branch> -f study=person-fit-function -f cells='^c' -f datasets=100 \
  -f chunk=100 -f lavaan=cran -f out=results
```

| File | Content |
|---|---|
| `common.R` | cells, models, data and analysis of one dataset; uses the models and persons of `../person-fit/` |
| `chunk_plan.R`, `run_chunk.R` | the study in chunks |
| `summarise.R` | puts the chunks together, writes the tables and applies the rule |
| `results/level.csv` | cells without deviating persons: rates overall, by factor value, squared distance of the factor values, missing answers and group |
| `results/power.csv`, `results/refit.csv` | cells with deviating persons: shares found and wrongly flagged; rounds of fitting again |
| `results/comparison.csv` | the rates of this and of the earlier study for the same data |
| `results/cells.csv` | datasets, reasons for lost ones, versions, seconds, warnings |
| `distance_checks.R`, `distance_checks.log` | accuracy and speed of the distance, lavaan in comparison, smoothing, share of the variance explained by the scores, `"marginal"` if only some items have two categories, what the function measures about it |
| `categories.R`, `categories.csv` | chi-square for ordinal items with 3 to 20 categories |
| `plot_range.R`, `plot_range.log` | share of the answers outside the range of `person_fit_plot()`, with three definitions of the range for ordinal items |
| `extreme_scores.R`, `extreme_scores.log` | share of the persons with extreme factor scores in the scatter plot of `person_fit_plot()`, two definitions |
| `timing.R`, `timing.log` | seconds of the whole function with one and four processes |

The files with the results of single datasets (`results/chunks/*.rds`) are not tracked (`dev/decisions.md`, entry 24).

## Limits

- 100 datasets per cell show whether the level is kept within wide limits, not small differences.
- One sample size, and mostly models that are right. Wrong models and errors that are not normal: `../person-fit/`.
- Answers at random are the only kind of carelessness here; for others see `../person-fit/`.
