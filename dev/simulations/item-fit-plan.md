# Fit of single items: what the simulations cover and what comes next

Developer material, not part of the built package (`dev/` is in `.Rbuildignore`).

**Status:** proposals of 2027-01-01, written at the maintainer's request. Study 1 has run; its results are in
`item-fit-confirm/README.md`, and what follows from them are entries 105 and 107 of `dev/decisions.md`. The finished function was
checked in `item-fit-function/`. The others get a directory and a full design when it is their turn. The gaps are those of our own
studies; those of the literature are in `../research_notes/item_fit.md`, "What no work answers".

## What our studies cover

"Present test": Q1 over 5 plausible values with refitted datasets, which `item_fit()` used until 2027-01-02 and now uses only for
some models. `chi_post` and `max20` are its tests `"sum"` and `"max"`. Sources: `item-fit-reference/`, `item-fit-missing/`,
`item-fit-statistics/`, `item-fit-confirm/`, and for the models marked with * `item-fit-function/`, which looked at the level
there and hardly at the power.

| Situation | Present test | `chi_post`, `max20` |
|---|---|---|
| Items per factor | 4, 6, 12; 3 and 4 with three factors | 4, 6, 12; 4 with three factors; 8, 10 and 24, and 3 with three factors* |
| Factors | one; three that correlate .3 or .5 | one; three that correlate .5; a second-order factor* |
| Groups | two with equal parameters, 6 items | two with free or equal parameters, 6 items* |
| Cases | 200, 300, 500 and 1000; two groups: 600 and 1000 | 200, 300, 500 and 1000; 5000 for two models* |
| Types of items | continuous; 2, 3 and 5 categories, also skewed | the same; rare answers and steep items* |
| Items of a scale | the same or different thresholds, loadings in increasing or in no order | the same |
| Continuous and ordinal items together | none | one factor with 6 items* |
| Missing values | 15 and 30% completely at random, or at random given another item; one factor, continuous or three categories | a pilot with three categories (`item-fit-confirm/pilot_mar.csv`); a quarter of the values missing completely at random or at random, one factor, continuous or five categories* |
| Kinds of misfit | quadratic, ceiling, cubic, S-curve, wave, omitted cross-loading | quadratic, ceiling, cubic, S-curve, wave |
| ... with a reference that real data have | quadratic, ceiling, S-curve, wave, omitted cross-loading | quadratic, ceiling, S-curve, wave |
| Size of the misfit | one per kind, from .06 to .53 SD of the item (`item-fit-confirm/sizes.csv`); .10 for four kinds | the same, and .05 and .15 for four kinds |
| Misfitting items | one; two in one condition | the same |
| Which item misfits | the last one, with the highest loading (.8); the second or third one, with a loading of .5 or .8 | the same |
| Shape of the factor | normal; skewness 1 and 2 | normal; skewness 1, 1.57 and 2, with and without an adjustment |
| Errors | normal; heavy tails, skewed, one correlated pair | the same; one correlated pair of different factors in the model* |
| Ordinal answers analysed as continuous | none | none |
| Careless persons | none | none |

## The studies

| | Study | Gap | Decides | Computing |
|---|---|---|---|---|
| 1 | Choosing the statistic, with a faster p-value (**finished**) | no realistic reference for `max20`, one factor, equal thresholds, 300 cases and more; no cheap remedy for a skewed factor | the statistic, the reference and the adjustment for skewness in `item_fit()` | 145 processor hours |
| 2 | Wrong assumptions | other shapes of the factor, ordinal answers as continuous, careless persons, uneven residual variance | when `item_fit()` has to warn | about 40 |
| 3 | Models of our users | several factors, groups, mixed items, cross-loadings, correlated errors | how an item is judged in a model with several factors | about 60 |
| 4 | Missing data | with the new statistics only the level, for one share of missing values; the present test fails for ordinal items and data missing at random | whether the new test keeps its level with more missing values, and its power | about 40 |
| 5 | Kinds, number and size of the misfits | one size, the strongest item, at most two bad items, at most 1000 cases | advice for users: what the test finds, what to do with several flagged items, which size matters | about 40 |

**Result of study 1** (`item-fit-confirm/README.md`, `dev/decisions.md`, entry 105): `chi_post` is the new test and `max20` a choice,
both with the fast p-value. A skewed factor leads to a warning, not to an adjustment. The present test stays only for the models that
the new one cannot handle yet, and goes after studies 3 and 4.

**The finished function** (`item-fit-function/README.md`, entry 107) keeps its level in all 36 correct models, among them two
groups, missing values, mixed items and factors with three items. So question 2 of study 3 and the first half of question 1 of
study 4 are answered for these models. Two things were changed on the way: bins with rare answers are joined, and `chi_post` takes
its p-values from drawn sums in small groups.

**Order.** Study 1 came first, because it fixes the statistic and, with the fast p-value, makes the others cheap. The new test is
in the package since 2027-01-02. Studies 3 and 4 run with the finished function, so that they check the code as well, as
`person-fit-function/` did for `person_fit()`; the function is released only after them, because `item_fit()` accepts such models
and data today. Studies 2 and 5 can follow later; their results go to warnings and to the help page. Studies 3 and 4 can run at
the same time, and so can 2 and 5. All of them compute both candidates: this costs next to nothing, and if the chosen statistic
fails somewhere, the other one can replace it without a new run. They also report how often Holm's correction, the default of
`item_fit()`, leaves an item that follows the model rejected: study 1 found that a test can keep the level of .05 and still fail
there.

**Proposed after study 1:** question 1 of study 2, the estimated distribution of the factor, moves forward and runs together with
studies 3 and 4. A skewed factor is the largest error that is left, and the adjustment of study 1 did not solve it.

All studies use the sizes of misfit, the thresholds and the loadings of study 1, unless stated otherwise, and its rule for the
level: the aim is .075 in every cell, up to .10 is tolerated and named, and .04 to .06 on average. The costs of studies 2 to 5
are rough and assume the fast p-value, which takes up to a few seconds per dataset. With a second fit they would be 10 to 100
times as high, and the designs would have to shrink.

### 2. Wrong assumptions

**What we know.** A skewed factor is the largest known error of all tests. Study 1 tried an adjustment that is exact only for a
small skewness. With skewness 1 and no misfitting item it lowers the rate of the items that follow the model from .39 to .06
(`chi_post`) and from .32 to .07 (`max20`) on average. But in the worst cell, with continuous items and 1000 cases, it is still .11
and .20, and .26 and .28 if another item has a ceiling. With a skewness of 1.57 it is .29 and .35 on average
(`item-fit-confirm/README.md`, "A skewed factor"). Heavy tails or skewness of the errors and one correlated pair of errors matter
little, except for the tails with 4 items and 1000 cases (`item-fit-statistics/README.md`, "Factor or errors that are not
normal").

**Questions**

1. Skewness of 1 and more: does it help to estimate the distribution of the factor together with the curves of its items, as in
   Woods & Thissen (2006), before the residuals are computed?
2. Does the test, adjusted for skewness, keep its level if the factor is not normal in another way?
3. What does it say if answers with 5 or 7 categories are analysed as continuous, as is common?
4. What do 5 or 10% careless persons do to the items that follow the model?
5. Does a residual variance that changes with the factor look like a curved item?

**Design**

| Part | Conditions |
|---|---|
| Factor | skewness 1, 1.57 and 2; the flat mixture of Woods & Thissen (2006, p. 288); heavy tails; a mixture with many persons at the bottom, as with symptoms |
| Cause or item | a normal factor with all items curved in the same way, which looks the same as a skewed factor, or with half of them |
| Categories as continuous | 5 and 7 categories, symmetric, skewed, and one skewed item among symmetric ones, fitted with ML |
| Careless persons | 5 and 10% answer at random |
| Residual variance | grows with the factor as in Hessen & Dolan (2009), continuous items |

4, 6 and 12 items; continuous, three and five categories; N = 300 and 1000; 300 datasets per cell, about 300 cells.

**Rule.** A condition that flags more than .10 of the items that follow the model goes to the help page, and `item_fit()` warns if
the data show that it is there (for example, few categories analysed as continuous).

### 3. Models of our users

**What we know.** The new test keeps its level with two groups, mixed items, three items per factor, a second-order factor and
correlated errors of different factors (`item-fit-function/README.md`). With equal loadings and intercepts in two groups, an item
that is curved in one group is flagged only there. The power was not studied, and models with cross-loadings or correlated errors
within a factor still get the present test.

**Questions**

1. Several factors: is an item judged on the posterior distribution from the items of its own factor or of the whole model? The
   first is simple and fast for any number of factors, the second uses more information.
2. Does the test keep its level in all models that `item_fit()` accepts?
3. Where else does the misfit of one item show: in the other items of its factor, in other factors, in the other group?

**Design**

| Part | Models |
|---|---|
| Several factors | 2, 3 and 5 factors with 3, 4 or 6 items, correlations .3 and .6 |
| Other structures | cross-loadings, correlated errors, a second-order factor, a bifactor model (as `c10` to `c13` of `person-fit-function/`) |
| Groups | two groups, all parameters free or equal loadings and thresholds, misfit in one group |
| Mixed items | continuous items and items with two and five categories in one scale |

Continuous items, five categories and mixed; N = 300 and 1000; correct model (300 datasets) and one item with a ceiling (200);
about 200 cells.

**Rule.** The whole model is used if it finds at least .03 more on average; otherwise the items of the own factor.

### 4. Missing data

**What we know.** The present test keeps its level, except for ordinal items with values missing at random and 1000 cases (.076
and .080), where the estimates of pairwise deletion are biased. In the pilot of study 1 the new tests rejected .047 to .051 there
(`item-fit-confirm/pilot_mar.csv`), and the finished function .045 to .060 with five categories and a quarter of the values
missing (`item-fit-function/results/rates.csv`).

**Questions**

1. Does the new test keep its level with missing values, and does it stay there with 2000 cases?
2. If so, is this because of the projection? (The same data with the second fit, in six cells.)
3. How much power do missing values cost?

**Design.** Complete data; 15 and 30% missing completely at random; missing at random given another item, as in
`item-fit-missing/`, and twice as strong; three forms of a questionnaire that leave out a third of the items each. One factor with
4 and 6 items, three factors with 4 items each; continuous (FIML), three and five categories (pairwise); N = 300, 1000 and 2000;
correct model (400 datasets), for N = 1000 also one item with a ceiling (200).

**Rule.** If the level is not kept in a kind of cells, `item_fit()` warns there.

### 5. Kinds, number and size of the misfits

**Questions**

1. Which problems of real questionnaires does the test find: a middle category that also means "I do not know", a reversed item
   that some persons misread, an item that persons at the top reject again, answers that stop at the end of the scale?
2. Is the mean answer enough, or should all categories be compared, as in the statistic of Stone (2000)?
3. Several bad items: how many good items are flagged, and is it better to remove the worst item and fit again than to test all at
   once?
4. Which size matters? With thousands of cases every small misfit is significant. How large is the RMSD then, and how much do
   factor scores and correlations change?

**Design**

| Part | Conditions |
|---|---|
| Problems of questionnaires | the four above in three strengths; three and five categories; 6 and 12 items; N = 300 and 1000 |
| Several bad items | 1 to 3 of 6 and 1 to 4 of 12 items, curved in the same or in opposite directions; N = 300 and 1000 |
| Size | misfits of 0, .02, .05 and .10 SD; N = 2000, 5000 and 10,000 |

200 datasets per cell, about 280 cells.

**Rules.** All categories are compared if this finds at least .10 more of the problems in the first part and loses at most .05 for
the curved items of study 1. The help page recommends one item at a time if this flags fewer good items and finds as many bad
ones. There is no rule for the size; its numbers go to the help page.
