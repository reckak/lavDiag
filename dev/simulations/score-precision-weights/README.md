# Correcting the precision of factor scores for estimated weights

Developer material, not part of the built package (`dev/` is in `.Rbuildignore`).

**Status: plan, waits for the approval of the maintainer. Nothing has been run.** Only the population values in `cells.csv` were
computed; no dataset was simulated or fitted. The open question is in `dev/decisions.md` (about `score_precision()`), the literature in
`dev/research_notes/score_precision.md`, "Estimated weights".

## Questions

`score_precision()` reports how closely factor scores and sum scores follow the factor (`r2_factor`, the squared correlation). It takes
the estimates of the model as the true values. In small samples this favors factor scores, whose weights were estimated from the
same data.

1. **How large is the error** of `r2_factor`, and of the difference between the two scores, for continuous and ordinal items?
2. **Which correction removes it,** if any?
3. **If none does, below which sample size** should the function warn?
4. **Do the answers hold for scores from all items of a model** with correlated factors (`r2_all_items`)?

## What is estimated

For one dataset with the estimates $`\hat\vartheta`$:

- **Apparent value:** $`R(\hat\vartheta)`$, the squared correlation of the factor scores with the factor if $`\hat\vartheta`$ were true. This is the
  present `r2_factor`.
- **Value reached (target):** $`r(\hat\vartheta;\vartheta)`$, the squared correlation with the factor in the population if persons are scored with
  $`\hat\vartheta`$. The sum score has no estimated weights, so that its target is the population value $`S(\vartheta)`$.
- **Difference (main target):** $`r(\hat\vartheta;\vartheta)-S(\vartheta)`$, because users choose between the two scores by it.

Factor scores are regression scores for continuous items and EAP scores for ordinal ones, as in the function. All three values are computed
exactly: by formula for continuous items, and from the probabilities of all patterns of answers for ordinal ones. No new persons are simulated,
so that the only random part is the dataset.

**Two kinds of factor scores with several factors** (part B):

- **own:** from the items of the factor alone. This is `r2_factor`, and describes ML and Bartlett scores.
- **all:** from the items of all factors, as EAP (`"EBM"`) and regression scores use them. This is the column `r2_all_items`, which is added to the function in
  a pull request of its own and has to be merged before the run. These scores depend on the estimated correlations of the factors as well, which is a further source of error.

For both, the difference is taken to the sum of the items of the factor. With five categories there are too many patterns of 12 items. There, the
values of **all** come from 2,000 persons simulated anew for every dataset, with their posterior distributions on a grid of the three factors. Their error
averages out over the datasets.

## Corrections to compare

| Name | Corrected value of the factor score | Fits per dataset |
|---|---|---|
| `none` | $`R(\hat\vartheta)`$ | 1 |
| `boot` | $`R(\hat\vartheta)`$ minus the mean of $`R(\hat\vartheta^*)-r(\hat\vartheta^*;\hat\vartheta)`$ over samples of size N simulated from the fitted model and fitted again | 51 |
| `draws` | $`R(\hat\vartheta)`$ minus twice the mean loss $`R(\hat\vartheta)-r(\vartheta^*;\hat\vartheta)`$ over 200 draws $`\vartheta^*`$ from the normal distribution of the estimates | 1 |
| `browne` | formula of Browne (1975, p. 85 with eq. 3.3) with the number of items as the number of predictors | 1 |

- `boot` corrects the sum score by the same rule, by the mean of $`S(\hat\vartheta^*)-S(\hat\vartheta)`$. The other two leave it as it is.
- `browne` was made for regression. For ordinal items it is a trial without theory.
- **Samples of `boot` without an admissible solution** are left out (`boot`), or fitted again with limits that keep every residual variance positive
  (`boot_lim`). The function refuses inadmissible models, so that leaving them out imitates what users see. Whether lavaan can set such limits for
  WLSMV has to be checked in the trial; if not, `boot_lim` is used for continuous items only.
- **50 bootstrap samples are enough here.** What matters is the mean over the datasets. In the pilot (`dev/research_notes/score_precision_estimated_weights.R`) the error of a single dataset had an SD of about
  .05 at N = 100; the mean of 50 such errors adds 1% to it.

Also computed, but without a part in the decision: the formula of Budescu (1983), which aims at the population value; the loss subtracted once; factor
scores from a model with equal loadings (Strauss, 2026); and a 90% interval for the difference from the SD of the 50 bootstrap errors.

## Design

A correct model, normal factors, complete data. `design.R` writes the cells and their population values to `cells.csv`.

**Part A, one factor:**

| Factor | Levels |
|---|---|
| Items per factor | 4, 6, 12 |
| Type | `cont` (ML), `ord2` and `ord5` (two and five categories, WLSMV) |
| Communalities | `low` (.2 to .4), `equal` (.36), `mid` (.25 to .64, i.e. loadings from .5 to .8), `wide` (.2 to .8) |
| N | 50, 100, 200, 500 |

All combinations except 12 items with five categories, whose 244 million patterns cannot be enumerated: 128 cells.

**Part B, three factors** that correlate .5, with 4 items each: the three types, `low` and `mid`, the four N: 24 cells. Every factor has the items and
thresholds of the cells with one factor and 4 items in part A.

Both kinds of factor scores are judged, **own** and **all**.

**Why mostly one factor?** For `r2_factor` every factor is treated on its own, with its own items. Its population values are therefore the same with one
factor and with three. What can differ is the error of the estimates: with correlated factors the other items help to estimate the loadings of a factor, but
there are more parameters, and small samples have an admissible solution less often. Part B tests whether the corrections work there as well. The
results of the three factors of a dataset are averaged. For `browne`, the number of predictors is that of the items used: 4 for **own** and 12 for
**all**.

Together **152 cells**.

- The thresholds are those of `../item-fit-confirm/`, shifted by -.5, 0 and .5 for successive items. The rarest category of `ord5` has a probability
  of .037, so that it is often missing with N = 50. lavaan then fits fewer categories, and a person in the population with such an answer
  is scored as if it were the nearest category that was observed.
- **Datasets:** 500 per cell with an admissible solution, out of at most 1,500 drawn. The share without one is a result of its own. Such datasets are
  fitted again with limits, as far as possible, and reported separately, because leaving them out makes the error look smaller (Aguirre-Urreta et
  al., 2019, supplement, Table E1).
- Every correction gets the same datasets. The seeds are fixed per cell and dataset.

**What is at stake.** Population values of the squared correlation with the factor, 6 items (all in `cells.csv`):

| Communalities | `cont`: factor score, sum | `ord2` | `ord5` |
|---|---|---|---|
| low | .729, .716 | .572, .562 | .698, .685 |
| equal | .771, .771 | .621, .620 | .743, .742 |
| mid | .828, .803 | .669, .650 | .797, .773 |
| wide | .899, .851 | .732, .700 | .867, .823 |

Over all cells the best factor score is ahead of the sum by 0 to .075. With equal communalities the sum is as good as the best factor score, so
that every clear advantage that the function shows there is an error. `mid` is closest to usual scales (our judgement): the advantage of .015 to .035 is real, but small
enough to be lost in a small sample.

Part B, three factors with 4 items each (`ord5`, all items: from 100,000 simulated persons, standard error below .001):

| Communalities | Score | `cont` | `ord2` | `ord5` |
|---|---|---|---|---|
| low | own items | .639 | .469 | .604 |
| | all items | .677 | .528 | .646 |
| | sum | .628 | .462 | .593 |
| mid | own items | .784 | .594 | .745 |
| | all items | .801 | .638 | .767 |
| | sum | .749 | .570 | .712 |

## Results to report

- **Bias** of every correction: mean of the corrected minus the reached value, for the factor score and for the difference.
- **RMSE** of the same errors.
- **Choice of the score:** share of datasets in which a correction names the better score, and the mean precision lost by following it, next to always
  taking the sum or always the factor score.
- Share of datasets and of bootstrap samples without an admissible solution; coverage of the interval.

**Monte Carlo error.** From the SDs of the pilot, the standard error of a bias with 500 datasets is about .004 for N = 50, .002 for N = 100 and .0016
for N = 200 (factor score, continuous items). It should be smaller for the difference. The standard errors are reported.

## Rules, to be fixed before the run

1. **Bias:** a correction passes for a type of items if the bias of the difference is at most .01 in size in every cell of parts A and B with N of 100 and more, and at most
   .02 with N = 50. Up to twice as much is tolerated: the correction passes, and the cells are named with the result.
2. **Noise:** averaged over the cells of the type, its RMSE of the difference is not larger than that of `none`.
3. **Choice:** among those that pass for all three types, the one with the smallest mean size of the bias. If they differ by less than .003, the
   cheaper one: `browne`, then `draws`, then `boot`. If none passes for all types, the best one for each type is proposed to the maintainer.
4. **If none passes for a type,** the function gets no correction for it, only a warning.
5. **Warning:** the smallest N from which the bias of `none` is at most .01 in every cell of the type is the limit for a message, also if a
   correction is added later. If it is not reached at N = 500, this is reported.
6. **Several factors:** if a correction passes in part A and fails only in part B, it is proposed for models with one factor only, and the maintainer decides.
7. **Scores from all items** (`r2_all_items`, part B only) are judged separately by rules 1 to 5. Their result does not change the one for
   `r2_factor`. If the corrections differ, both are proposed. Part B has one correlation and one number of factors, so that a correction that passes is proposed with this
   limit.

In the pilot the bias of the difference without a correction was .061 with N = 60, .033 with N = 100 and .016 with N = 200 (6 continuous items, `low`).
The limits therefore ask for a clear improvement.

How a correction would appear in the function (argument, default, columns) is a decision of its own, after the results.

## Checks before the run

1. The values of `r2_all_items` agree with `cells.csv` within .005, and those from a grid of 21 values per factor with those from 41 within .001.
2. The precision from all patterns equals that of `score_precision()` up to the error of its 20,000 simulated persons (.001 to .003), and the sum score up to .0001.
   Two models were compared for this plan: .7318 and .7321, .8665 and .8665.
3. The value reached equals the squared correlation of `lavPredict()` scores with the factor in one sample of a million persons, one model per type.
4. Table 1 of Browne (1975, p. 83) and Table 1 of Budescu (1983, p. 974) are reproduced.
5. The errors for 5 items with loadings of .6 and N = 50 agree with Aguirre-Urreta et al. (2019, Table 4, p. 242): 4.4% and -5.0%. They judge the same
   persons, so that the check does so too.
6. With N = 20,000 all corrections change the value by less than .001.

## Run

1. **Code and checks**, then a trial of 10 datasets in each cell with N = 50 and N = 500 for the times and for the limits of inadmissible solutions. The
   rules are not changed after it.
2. **Run on GitHub Actions** with the workflow `item-fit-study.yaml`, where the study has to be added to the list. Expected time: about 220 processor hours,
   which is three to four hours with 20 jobs of 4 processors. It rests on the times of earlier studies: 0.05 to 0.11 seconds per fit with continuous items, 0.10 to
   0.16 with 4 or 6 ordinal ones and 0.29 to 0.37 with 12 (three factors with 9 items: 0.17 to 0.29) (`../item-fit-reference/README.md`; `../item-fit-statistics/results_part2/timing.csv`). The time for
   scoring is a guess, above all for the 15,625 patterns of 6 items with five categories and for the scores from all items with five categories (about 25 hours).
3. **Results, decision and documentation** in one pull request.

## What the study leaves out

- **Precision at single values of the factor.** The curves of the function stay uncorrected, whatever the result. They are the next step if a correction passes.
- More than three factors, other correlations, cross-loadings; mixed items.
- A wrong model, a skewed factor, missing data. All corrections assume that the model is right.
- Groups, and 12 items with five categories.

## Files

| File | Content |
|---|---|
| `design.R` | cells and population values |
| `cells.csv` | its result: `factor` and `sum` are the squared correlations of the best factor score from the items of the factor and of the sum score with the factor, `factor_all` is that of the score from all items (part B) |
