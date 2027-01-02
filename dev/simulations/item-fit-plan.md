# Fit of single items: what the simulations cover and what comes next

Developer material, not part of the built package (`dev/` is in `.Rbuildignore`).

**Status:** proposals of 2027-01-01, written at the maintainer's request. Study 1 has run; its results are in
`item-fit-confirm/README.md`, and what follows from them are entries 105 and 108 of `dev/decisions.md`. The finished function was
checked in `item-fit-function/`. Studies 3 and 4 and the skewed factor of study 2 are designed in `item-fit-robustness/` and wait for
the maintainer's approval. Studies 2 and 5 get a directory and a full design when it is their turn. The gaps are those of our own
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
| 2 | Wrong assumptions | ordinal answers as continuous, careless persons, uneven residual variance; shapes of the factor are now in `item-fit-robustness/` | when `item_fit()` has to warn | about 25 |
| 3, 4 | Models of our users, missing data, and factors that are not normal (**designed**: `item-fit-robustness/`) | several factors with few items, cross-loadings, correlated errors, more and stronger forms of missing values, skewed factors | whether the test can do without a normal factor, which items locate a person, whether Q1 can go, when to warn about missing values | 300 to 400 |
| 5 | Kinds, number and size of the misfits | one size, the strongest item, at most two bad items, at most 1000 cases | advice for users: what the test finds, what to do with several flagged items, which size matters | about 40 |

**Result of study 1** (`item-fit-confirm/README.md`, `dev/decisions.md`, entry 105): `chi_post` is the new test and `max20` a choice,
both with the fast p-value. A skewed factor leads to a warning, not to an adjustment. The present test stays only for the models that
the new one cannot handle yet, and goes after `item-fit-robustness/`.

**The finished function** (`item-fit-function/README.md`, entry 108) keeps its level in all 36 correct models, among them two
groups, missing values, mixed items and factors with three items. So question 2 of study 3 and the first half of question 1 of
study 4 are answered for these models. Two things were changed on the way: bins with rare answers are joined, and `chi_post` takes
its p-values from drawn sums in small groups.

**Order.** Study 1 came first, because it fixes the statistic and, with the fast p-value, makes the others cheap. The new test is
in the package since 2027-01-02. Next is `item-fit-robustness/`; the function is released only after it, because `item_fit()` accepts
such models and data today. Studies 2 and 5 can follow later and can run at the same time; their results go to warnings and to the
help page. All studies compute both tests: this costs next to nothing, and if the chosen statistic fails somewhere, the other one
can replace it without a new run. Those that check the finished function also report how often Holm's correction, the default of
`item_fit()`, leaves an item that follows the model rejected: study 1 found that a test can keep the level of .05 and still fail
there.

**A skewed factor** is the largest error that is left. Study 1 tried an adjustment, which did not solve it, and the plan was then to
estimate the distribution of the factor. `item-fit-robustness/` has a simpler way: everything that depends on this distribution is
removed from the residuals, always or only if a first test finds that the factor is not normal.

All studies use the sizes of misfit, the thresholds and the loadings of study 1, unless stated otherwise, and its rule for the
level: the aim is .075 in every cell, up to .10 is tolerated and named, and .04 to .06 on average. The costs of the studies to come
are rough and assume the fast p-value, which takes up to a few seconds per dataset. With a second fit they would be 10 to 100
times as high, and the designs would have to shrink.

### 2. Wrong assumptions

**What we know.** Heavy tails or skewness of the errors and one correlated pair of errors matter little, except for the tails with 4
items and 1000 cases (`item-fit-statistics/README.md`, "Factor or errors that are not normal"). Factors that are not normal are
studied in `item-fit-robustness/`.

**Questions**

1. What does the test say if answers with 5 or 7 categories are analysed as continuous, as is common?
2. What do 5 or 10% careless persons do to the items that follow the model?
3. Does a residual variance that changes with the factor look like a curved item?

**Design**

| Part | Conditions |
|---|---|
| Categories as continuous | 5 and 7 categories, symmetric, skewed, and one skewed item among symmetric ones, fitted with ML |
| Careless persons | 5 and 10% answer at random |
| Residual variance | grows with the factor as in Hessen & Dolan (2009), continuous items |

4, 6 and 12 items; continuous, three and five categories; N = 300 and 1000; 300 datasets per cell, about 200 cells.

**Rule.** A condition that flags more than .10 of the items that follow the model goes to the help page, and `item_fit()` warns if
the data show that it is there (for example, few categories analysed as continuous).

### 3 and 4. Models of our users and missing data

The design is in `item-fit-robustness/README.md`, together with factors that are not normal. It differs from the first sketch in
four points:

- **Groups, second-order factors and mixed items** keep the level (`item-fit-function/README.md`), so only mixed items are left, for the power.
- **Items of the own factor or of all factors:** by exact calculation the items of the other factors help little with continuous items,
  but clearly if the factors correlate .6 and have three or four items with three categories.
- **Models with cross-loadings or correlated errors within a factor**, which still get the present test, are included, so that Q1 can go.
- **Left out** is the question why the new test keeps its level with values missing at random. It would not change any decision.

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
