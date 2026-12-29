# Person fit: reference, power and missing data

Developer material, not part of the built package (`dev/` is in `.Rbuildignore`).

**Status: design. The study has not been run and its code has not been written.** The only script here is
`design_checks.R`. It compares the distance of lavaan with an exact calculation, measures computing times, counts
the cells, and computes a few rates that need no simulation. Its output, `design_checks.log`, holds the numbers
marked [log 1] to [log 8] (sections).

## Questions

A function is planned that tests for every person whether their answers fit the model. Its statistic is the
residual-based Mahalanobis distance d_r² of `lavaan::lavPredict()`: it is large if the answers of a person do not
follow the model, whatever their factor values are. The literature is summarized in
`dev/research_notes/person_fit.md`, the open points in `dev/decisions.md`, "Open questions". For continuous normal
items chi-square gives the p-values. For ordinal items it flags too few persons, and the articles disagree about
the remedy. The study has to answer:

1. **Which reference gives the p-values for ordinal and mixed items**, so that a person who follows the model is
   flagged with a probability of about .05, whether their factor values are average or extreme? (main question)
2. **How much power** does the test have, depending on the scale, the type of the items and the way in which persons
   answer carelessly? How much is lost because of the statistic, and how much because the scale is short?
3. **What do missing answers change?**
4. Is one statistic for all factors enough, or is one per factor needed as well?
5. How should the p-values be corrected over persons?
6. Are persons tested once, or is the model fitted again without the flagged ones?
7. What happens if items or factors are not normal, or if the model is slightly wrong?

Only large distances count as misfit. The name, arguments and output of the function are not part of the study.

## What the design rests on

### The distance of ordinal items

lavaan 0.7-4 averages it by Monte Carlo, with 2000 draws for every distinct pattern of answers. `pf_distance()` in
`design_checks.R` computes the same average without Monte Carlo. The two differ by .05 to .07 (root mean square),
which is the Monte Carlo error of lavaan, and by .014 with 40,000 draws; the standard deviation over persons is 1.7
to 3.9 [log 1]. Between two seeds of lavaan, the distance of a single person changes by up to .75 [log 1]. The
exact calculation takes .03 to .06 milliseconds per pattern, lavaan 3 to 15 [log 4]. **The study uses the exact
one**; with that of lavaan most of it would take too long. It needs uncorrelated errors and items that load on one
factor each, and is written for one and three factors.

### Missing answers

If the model has ordinal items (mixed models included), lavaan returns the distance over *all* items, with the
missing answers averaged out, and not the distance over the answered items [log 2]:

- Its mean is the number of all items minus the number of factors, whatever is missing (about 9 for 12 items on 3
  factors). Chi-square with the degrees of freedom of the answered items does not belong to it.
- Among persons with the same missing items it orders the persons almost like the distance over the answered items
  (rank correlation .954 to 1.000). A person without any item of a factor gets a usable value.
- If all items of the model are continuous, lavaan does use the answered items only, and returns 0 for a person
  without any item of a factor (`dev/research_notes/person_fit.md`, "Missing data").

### Exact rates for the shortest scale

With six items every pattern of answers can be listed, so that the rates for known parameters are sums and not
estimates [log 7]. The references are explained in the next section.

Share of flagged persons among those who **follow the model**, by group of factor values: the lowest and the
highest of the four groups between -2 and 2, and in brackets the lower one of the two groups beyond:

| Reference | 2 categories | 3 categories | 5 categories | 5 categories, skewed |
|---|---|---|---|---|
| `chisq` | .000-.000 (.000) | .001-.006 (.000) | .017-.029 (.004) | .002-.023 (.000) |
| `pop` | .022-.068 (.004) | .020-.067 (.002) | .037-.058 (.012) | .009-.073 (.001) |
| `scaled` | .021-.065 (.005) | .039-.065 (.021) | .047-.054 (.046) | .044-.058 (.020) |
| `post` | .019-.049 (.002) | .018-.052 (.002) | .043-.053 (.021) | .018-.058 (.005) |
| `ctad` | .021-.056 (.004) | .028-.055 (.008) | .051-.055 (.031) | .023-.058 (.006) |
| `true` (benchmark) | .043-.047 (.028) | .048-.050 (.041) | .050-.050 (.049) | .048-.050 (.041) |

Share found of the persons who **answer at random**:

| Reference | 2 categories | 3 categories | 5 categories | 5 categories, skewed |
|---|---|---|---|---|
| `chisq` | .000 | .121 | .640 | .326 |
| `pop` | .359 | .392 | .720 | .487 |
| `scaled` | .328 | .339 | .711 | .411 |
| `post` | .312 | .354 | .715 | .440 |
| `ctad` | .328 | .364 | .722 | .449 |
| best possible test | .359 | .446 | .734 | .622 |

- A comparison with all simulated persons (`pop`) is right on average (.050) but not in the single groups: persons
  with extreme factor values are flagged too rarely, most others too often.
- With three or five categories `scaled` comes closest to .05, also beyond 2 SD. It is a new proposal without
  literature, so it needs the study most. With two categories (64 patterns) none of the references works.
- Treating persons equally costs power: of the persons who answer at random, `scaled` finds .01 to .08 less than
  `pop`.
- Much of the missing power is due to the short scale: with two or three categories even the best possible test
  finds less than half.

What is not known: whether this holds for longer scales, several factors, mixed items, estimated parameters,
careless persons in the sample and missing answers. That is what the study is for.

### Fitting again

Patton et al. (2019, p. 313) removed all persons with p <= .05, fitted the model again, and repeated this until the
flags were stable. For continuous normal items and large samples one can calculate what this does if nobody is
careless [log 8]: every round makes the errors look smaller than they are, and in the end .076 to .078 of the
persons are flagged (9 and 11 degrees of freedom). If only persons with p <= .01 are removed, it is .055.

### Careless persons hide themselves

In an exploratory pilot (one factor, 12 items with 5 categories, N = 1000, 40 datasets; not stored, so no evidence)
the share found by `pop` fell from .80 to .62 when 20% instead of 5% of the persons answered at random, and only
.007 of the others were flagged: the estimates are biased by the careless persons. Part 2 therefore fits the model
to the contaminated sample.

## References

All of them take the estimates of the fitted model as given; the model is not fitted again to simulated data. That
the item parameters are estimated matters much less than that the trait is, unless the sample is small (Molenaar &
Hoijtink, 1990, pp. 103-104; Glas & Dagohoy, 2007, p. 175); part 2 shows whether N = 300 is enough. Every simulated
person is scored like an observed one. With R simulated distances, p = (1 + number of them that are at least as
large) / (1 + R), where differences below 1e-9 count as equal.

| Name | The distance of a person is compared with | Reason |
|---|---|---|
| `chisq` | chi-square, items minus factors degrees of freedom | no simulation; preferred by Mansolf & Reise (2018, p. 97) |
| `pop` | 20,000 persons simulated from the fitted model | the simplest simulation; Molenaar & Hoijtink (1990, p. 102) object that it confuses an unusual trait value with an unusual pattern |
| `scaled` | the same 20,000, after every distance is standardized by the mean and SD of the distances at the same factor scores | equal treatment at all scores, as fast as `pop`; works for several factors and missing answers |
| `post` | 500 replicates of the person, factor values drawn from their posterior given the answers | posterior predictive; `plausible_values()` draws such values |
| `ctad` | 500 replicates of the person, factor values drawn around the score after its shrinkage has been undone | de la Torre & Deng (2008, p. 163), also used later (Conijn et al., 2014, p. 124; Sinharay, 2016b) |
| `true` | persons with the true factor values of the person | benchmark in [log 7], impossible with real data |

- **`scaled`.** With ν = items minus factors, u = ((d² / ν)^(1/3) - (1 - 2 / (9ν))) / sqrt(2 / (9ν)) is close to
  standard normal if d² follows chi-square (the transformation of Wilson and Hilferty, used for a related statistic
  by Ferrando, Vigil-Colet & Lorenzo-Seva, 2016, Eq. 12, p. 4). Two additive models, fitted to the simulated
  persons with `mgcv`, give the mean of u and the variance (squared residuals, gamma distribution with log link) as
  smooth functions of the factor scores, one term with the default basis (k = 10) per factor. The standardized
  values are compared with those of all simulated persons. The idea comes from Molenaar & Hoijtink (1990, p. 105),
  who suggest to compare persons with similar estimates. The assumption is that the *shape* of the distribution is
  the same at all scores. The result also depends a little on the smoother: with a kernel in place of the two
  models, six items with 3 categories give .040 to .057 in the four groups between -2 and 2 if the kernel is narrow
  and .030 to .060 if it is wide (SD .15 and .3; not stored). Part 1 therefore also reports k = 5 and 20.
- **`ctad`.** With J the information matrix of the items and Φ the covariance matrix of the factors, the score s
  becomes s\* = (I + J(s)⁻¹ Φ⁻¹) s, and factor values are drawn from N(s\*, (Φ⁻¹ + J(s\*))⁻¹). For one factor these
  are Eqs. 5-6 and step 4 of the article; the form for several factors is ours (inference). Sinharay (2016b, p. 66)
  gives the variance as the inverse of J only, which is not what the article does.
- **`post`** draws from the grid of `pf_distance()` with the posterior weights of the person. `plausible_values()`
  with its default thinning would take two to three times as long as the replicates themselves (not stored).
- **20,000** is the smallest number with which a p-value corrected by Holm over 1000 persons can be below .05, the
  rule of `item_fit()`. With 500 replicates the smallest p-value is .002.
- **Scores** are posterior means from the same calculation as the distance.
- **Left out:** a comparison with the simulated persons who have the most similar scores, without a model. With few
  patterns these are mostly persons with the same answers: with the most similar 2.5% it flags .002 to .013 (2
  categories) and .019 to .042 (3 categories) of the persons in the four groups between -2 and 2 [log 7, `near`].
  Also other references with replicates, which Sinharay (2016b, p. 76) found equally good for practical purposes,
  for another statistic.

## Models, items and persons

| Model | Factors × items | Loadings | Used in |
|---|---|---|---|
| `one06`, `one12`, `one24` | 1 × 6, 12, 24 | .5 to .8 | parts 1 and 2 |
| `three12`, `three24` | 3 × 4, 8 | .5 to .8 | parts 1 and 2 |
| `one12w`, `three12w` | as `one12`, `three12` | .3 to .6 (weak) | parts 1 and 2 |
| `five20` | 5 × 4 | .5 to .8 | part 1 |

Parts 3 and 4 use `one12` and `three12`. Loadings are evenly spaced within a factor. Factors are standard normal
and correlate by .3; other correlations are not studied, because they had little effect in Conijn et al. (2014, pp.
125, 127).

| Items | Categories, percentages with average thresholds |
|---|---|
| `cont` | continuous, normal |
| `ord2`, `ord3` | two or three equally likely categories |
| `ord5` | 10 / 20 / 40 / 20 / 10 |
| `ord5s` | 40 / 30 / 15 / 10 / 5 (skewed) |
| `mixed` | `cont` and `ord5` in turn |

The thresholds of three successive items are shifted by -.5, 0 and .5, so that items differ in difficulty (`ord5`:
from 4 / 12 / 36 / 27 / 22 to 22 / 27 / 36 / 12 / 4) [log 3].

**Fits:** ML with a mean structure for continuous items, WLSMV for ordinal and mixed ones, latent variances fixed
at 1, without standard errors and tests, which do not change the estimates.

**Careless persons** are drawn like all others; then their answers are replaced:

| Kind | Answers |
|---|---|
| `random` | every category equally likely, independently for every item |
| `half` | as `random`, on every second item only |
| `one_factor` | as `random`, on the items of factor 1 only (several factors) |
| `midpoint` | around the middle: 25 / 50 / 25 or 5 / 25 / 40 / 25 / 5 (three or five categories) |
| `reversed` | reversed on every second item, as if its negative wording had been overlooked |
| `straight` | one category for all items, every one equally likely |
| `straight_rev` | as `straight`, but every second item is worded negatively and recoded, so that its answer is reversed |
| `extreme` | from the model, but with the thresholds of every item pulled towards their mean by the factor exp(-.8) = .45, so that the end categories are chosen more often (three or five categories) |

For a continuous item the category is found first, with the thresholds of `ord5`; the value is then drawn from the
normal distribution of the item within this category (`extreme`: the pulled thresholds decide only which category
it is). Continuous and ordinal items thus have the same careless persons, and their power can be compared.

Uniform and midpoint answers follow Meade & Craig (2012, p. 448; the article does not give the spread of the
latter), middle, reversed and identical ones Hong, Steedle & Cheng (2020, pp. 319-322), extreme ones Emons (2008,
Eq. 5, p. 230). The usual share is 10%, about that found by Meade & Craig among students (10-12%, p. 452).
`straight` is expected to be missed; the share of these persons with p >= .95 is reported too, because an unusually
*small* distance may point to them. `extreme` shows whether the test flags a response style, which a user could
mistake for carelessness.

## Part 1: known parameters

No model is fitted. This part compares the references in their pure form and decides which ones go on.

- **31 designs.** `one06` with `ord2`, `ord3`, `ord5` and `ord5s` by listing all patterns, as in [log 7]. By
  simulation: `one12`, `one24`, `three12` and `three24` with the same four types; `one12` and `three12` with
  `mixed`; `one12w` and `three12w` with `ord5`; `five20` with `ord3` and `ord5`. In addition the five models with
  loadings from .5 to .8 with `cont`, for `chisq` only.
- **Level:** 20,000 persons in each of six groups of factor values, bounded by -2, -1, 0, 1 and 2, drawn from the
  population within the group; 2000 for `post` and `ctad`. With several factors the groups are those of the mean of
  the factor values, standardized. The overall rate is the mean weighted by the size of the groups in the
  population.
- **Power:** 20,000 careless persons of every kind (2000 for `post` and `ctad`); with several factors also with one
  statistic per factor (part 2).
- **Benchmarks for the power:** l_z, a standard statistic of item response theory, with the reference `pop`; and
  the best possible test, the likelihood ratio of "careless in this way" against "follows the model" with known
  parameters. By the lemma of Neyman and Pearson no test with the same overall level finds more. The gap to it
  shows what the statistic loses; what the best test misses, no method can find on such a scale.
- **New references for every block:** the persons are divided into 20 blocks, each with its own 20,000 simulated
  persons, so that the rates do not depend on a single simulated sample.

`pf_distance()` has to be extended for `five20`: factors with equal correlations are independent given one common
factor, which keeps the grid small.

## Part 2: estimated parameters, with and without careless persons

The model is fitted to the whole sample, careless persons included, as with real data. 300 datasets with N = 300 or
100 with N = 1000, that is 90,000 to 100,000 persons per cell. 127 cells:

| Block | Models | Items | N | Careless persons | Cells |
|---|---|---|---|---|---|
| 2a level | the five with loadings .5 to .8 | `cont`, `ord5` | 300, 1000 | none | 20 |
| | `one06`, `one12`, `three12` | `ord3` | 300, 1000 | none | 6 |
| | `one12`, `three12` | `ord2`, `ord5s`, `mixed` | 300, 1000 | none | 12 |
| | `one12w`, `three12w` | `cont`, `ord5` | 1000 | none | 4 |
| 2b kinds | `one12`, `three12` | `cont`, `ord3`, `ord5` | 1000 | 10% `random`, `half`, `midpoint`, `reversed`, `straight_rev`, `extreme` | 36 |
| | `three12` | `cont`, `ord3`, `ord5` | 1000 | 10% `one_factor` | 3 |
| | `one12`, `three12` | `cont`, `ord3`, `ord5` | 300 | 10% `random` | 6 |
| 2c shares | `one12`, `three12` | `cont`, `ord5` | 1000 | 5, 20, 30%, `random` and `half` | 24 |
| 2d scales | `one06`, `one24`, `three24`, `one12w`, `three12w` | `cont`, `ord5` | 1000 | 10% `random` | 10 |
| | `one12`, `three12` | `ord2`, `ord5s`, `mixed` | 1000 | 10% `random` | 6 |

The same datasets answer three more questions:

- **One statistic per factor** (three factors). The distance splits exactly into one part per factor (Ferrando,
  2009, Eq. 5, p. 113), each with its own reference (`scaled`: standardized at the scores of all factors). Compared
  are the overall test, the three parts, and all four together. Several tests of a person are corrected first, by
  Benjamini-Hochberg as in Conijn et al. (2014, p. 124) or by Holm; a correction over persons uses the smallest
  corrected p-value of every person.
- **Correction over persons:** none, Holm, Benjamini-Hochberg.
- **Fitting again** (36 cells: `one12`, `three12` with `cont`, `ord5` and N = 1000; no careless persons, or 5, 10,
  20, 30% `random` or `half`). The model is fitted without the persons with p <= .01, all persons are tested again,
  and so on, until at most 1% of them change (Patton et al., 2019, p. 313) or 10 rounds are over. A second version
  removes the persons who are flagged at .05 after Benjamini-Hochberg. A reference with replicates is used in the
  last round only, because of its time; the rounds before it use `pop`.

**Number of simulated persons and seeds.** For two datasets (`one12` and `three12`, `ord5`, N = 1000): 2000, 5000,
10,000, 20,000 and 100,000 simulated persons, 100 seeds each, and 2000 persons with the distance of lavaan instead
of the exact one, 20 seeds. Measures: the standard deviation of p-values near .05 and the share of persons whose
decision changes, with and without a correction. This takes about an hour.

## Part 3: missing answers

`one12` and `three12` with `cont` and `ord5`, N = 300 and 1000, without careless persons or with 10% `random`; 48
cells. The complete datasets are those of part 2. As in `../item-fit-missing/`, 15% or 30% of the answers are
missing completely at random (`mcar15`, `mcar30`), or depending on item 1 (`mar`): items 1 and 2 are always
answered, and every other answer is missing with probability .10, .25 or .40 if the answer to item 1 is in the
categories 1-2, 3 or 4-5 (`cont`: in the corresponding interval). Fits: FIML for continuous items, pairwise
deletion for ordinal ones, whose estimates are not consistent under `mar` (`../item-fit-missing/README.md`).

- **Continuous items:** the distance over the answered items with chi-square; degrees of freedom are the answered
  items minus the factors with at least one answered item. For persons without any item of a factor, where lavaan
  returns 0, the study computes the distance itself. With four items per factor and 30% missing, this concerns 2.4%
  of the persons.
- **Ordinal items**, with both distances (over all items as in lavaan, and over the answered items):
  - `chisq`, with the degrees of freedom that belong to the distance;
  - `pop` and `scaled`, where every simulated person gets the missing items of a randomly drawn observed person,
    and the two models of `scaled` contain the number of missing answers per factor as linear terms besides the
    scores. This costs no more than with complete data;
  - only if `scaled` does not keep the level: the better one of `post` and `ctad`, whose replicates get the missing
    items of the person themselves. This respects every pattern exactly, but takes the longest. For persons without
    any item of a factor `ctad` is not defined (J is singular); they get `post`.

## Part 4: wrong assumptions

`one12` and `three12`, N = 1000, no careless persons; only the share of wrongly flagged persons is of interest. 16
cells:

| Violation | Items |
|---|---|
| errors with a t(5) distribution | `cont` |
| skewed errors: standardized chi-square with 4 degrees of freedom (skewness 1.4) | `cont` |
| skewed factors: normal factors, each transformed to the same skewed distribution | `cont`, `ord5` |
| wrong model: residual correlations of .3 in three pairs of items (`one12`), or one omitted cross-loading of .3 and two residual correlations of .3 (`three12`); RMSEA .068 and .065, CFI .950 and .935 with continuous items [log 3] | `cont`, `ord5` |
| `ord5` and `ord5s` analysed as continuous | `cont` |

## Measures

- **Wrongly flagged:** share of the persons who follow the model with p <= .05 (also .01), overall and by group of
  *true* factor values. The six groups are those of part 1. With several factors there are four more, by the
  squared distance of the factor values from their mean, bounded by its 50, 80 and 95% quantiles. The same by
  estimated scores, which is what a user sees, but this does not enter the rules. In part 3 also by the number of
  missing answers (0, 1-2, 3 or more).
- **Power:** share of the careless persons with p <= .05, once with the p-values as they are, once with the cut-off
  at which 5% of the other persons of the same cell are flagged. The second one compares references at the same
  level, as Rupp (2013, pp. 19-20) advises. For `half`, `one_factor`, `reversed` and `extreme`, where the factor
  values still matter, also by group of factor values.
- **After a correction over persons:** share found, share of wrongly flagged persons among all flagged ones, share
  of datasets with at least one wrongly flagged person.
- **Fitting again:** the same rates, rounds needed, bias of the loadings before and after.
- **Standard errors** come from the variation between datasets. As a guide: a rate of .05 among 2300 persons, the
  number above 2 in a cell of 100,000, has a standard error of .005.
- **Datasets that are not analysed** (no convergence, improper solution, a category that nobody chose) are counted
  by reason and not replaced.

## Rules for the decisions

They are fixed before the run, so that the results cannot choose the criterion. The numbers in them are proposals,
and the maintainer decides in the end.

**The level is kept** in a design or cell if .04 to .06 of the persons who follow the model are flagged overall,
and .025 to .075 in every inner group: the four groups between -2 and 2, and with several factors the three below
the 95% quantile of the squared distance. In [log 7], `scaled` meets this for three of the four types of items,
`ctad` for two, `pop` and `post` for one, `chisq` for none. The **largest deviation** is that from .05 over *all*
groups, the outer ones included.

1. **Which references go on from part 1?** `chisq` and `pop` in any case, for comparison. `scaled` (with k = 10),
   `post` and `ctad` are ranked by the number of the 26 ordinal and mixed designs in which they keep the level, and
   if this is equal by the mean of their largest deviations. The first one goes on, and the second one too if it
   keeps the level in at least half of the designs.
2. **Which reference does the function get?** For each one the number of the 30 ordinal and mixed cells of 2a in
   which it keeps the level is counted. Among those within two cells of the best, the one with the smallest mean of
   the largest deviations is taken; among those within .005 of it, the one with the most power at the same level,
   averaged over 2b to 2d; then the fastest. If the best one keeps the level in fewer than 23 cells, there is no
   proposal and the tables go to the maintainer.
3. **One statistic per factor** is added if the overall test and the parts together, corrected within the person by
   Benjamini-Hochberg, find on average at least .05 more of the `one_factor` persons and at most .05 less of the
   `random` and `half` ones, both in part 1 (`three12`, `three24`) and in 2b.
4. **Correction over persons.** Three candidates: Holm, the default of the other functions, passes if it finds on
   average at least half of the persons found without a correction. Benjamini-Hochberg passes if at most .06 of all
   flagged persons are wrongly flagged. No correction always passes. The default is the first one that passes for
   continuous *and* for ordinal items. Continuous items: the cells of 2b to 2d. Ordinal items: samples of 1000
   persons from part 1, 10% of them `random` and the others drawn with the weights of their groups; the 20
   references of a design are pooled to 400,000 simulated persons. The two are judged apart because few patterns
   hardly ever give a p-value as small as Holm's correction needs: with six items and no simulation error, `pop`
   would find .000 to .145 of the random answers instead of .359 to .720 [log 7].
5. **Fitting again** is offered as an option if one of its versions finds on average at least .05 more in the 16
   cells with 20 or 30% careless persons, and wrongly flags at most .075 in each of the 36 cells.
6. **Missing answers.** Judged on the eight cells per item type with `mcar15` or `mcar30` and no careless persons,
   where the level also has to be kept by the number of missing answers. First the distance for ordinal items: that
   of lavaan, unless the one over the answered items keeps the level in at least two cells more. Then the
   reference: the one of rule 2 (continuous items: `chisq`) is used if it keeps the level in at least six of the
   eight cells. If it does not, `post` or `ctad` is run for ordinal items, and the help page gives its time. `mar`
   is reported only, because the estimates of ordinal items are biased there.
7. **Wrong assumptions:** more than .075 wrongly flagged leads to a warning on the help page. More than .10 for
   items with five categories analysed as continuous, which is common, leads to a message of the function or to a
   new question: a reference for such items.

**Rules 1 and 2 put equal treatment of persons above power. This is a choice of values, not of statistics**, and it
decides the main question: if power came first, `pop` would probably win, since it finds up to .08 more of the
persons who answer at random than `scaled` (table above). The proposal is to keep the order, because the function
judges single persons: with `pop`, the chance to be flagged without a reason would depend on the factor values, and
misfit at the extremes would be overlooked more often.

## Size and computing time

191 cells in parts 2 to 4 with 28,900 datasets and 18.6 million persons, and 31 designs in part 1. Hours with one
process, from times measured with five processes at once [log 5, log 6]:

| Part | Hours | With one reference with replicates (`post` or `ctad`) in parts 2 to 4 |
|---|---|---|
| 1 | 13 | 13 |
| 2 | 14 | 133 |
| 3 | 5 | 29 |
| 4 | 0.3 | 4 |
| Together | 32 | 179 |

With 6 processes on the maintainer's computer this is about 5 or 30 hours. MetaCentrum is not needed; GitHub
Actions would work as for the item-fit studies.

## Order of work

1. Write the code and `check.R`.
2. Run part 1 (about 2 hours with 6 processes). **Stop:** the maintainer confirms which references go on.
3. Trial with 4 datasets per cell: times, errors, datasets that are not analysed.
4. Run parts 2 to 4.
5. Write the results into this file, the decisions into `dev/decisions.md`; then the function.

`check.R` has to show, before anything is run:

- the exact distance against lavaan (complete, missing, mixed, one and three factors), and that of continuous items
  against lavaan and against the formula;
- the code of part 1 against the exact rates of [log 7], for all references;
- shares, distributions and seeds of the generated data; the same datasets for all methods and kinds of missingness;
- `post` drawn from the grid against `plausible_values()`, and the p-values of `scaled` with the default scores of
  lavaan instead of posterior means;
- the summary tables against a calculation by hand from invented results.

Planned files: `common.R`, `check.R`, `part1.R`, `run_chunk.R`, `merge_chunks.R`, `summarise.R` and `results*/`
with CSV tables. Per dataset only the counts for the tables are stored; single p-values for the first 10 datasets
of a cell.

## What the study will not show

- **Models** with cross-loadings, correlated errors, second-order factors or covariates in the fitted model. The
  distance of lavaan covers them, the exact calculation does not.
- **Several groups.** The reference is simulated for every group with its own parameters, so that nothing new is
  expected; the tests of the package have to check it.
- **Real careless answers**, which are harder to find than simulated ones (Niessen et al., 2016, p. 8), and persons
  with two or more kinds of carelessness.
- **Answers missing depending on the unobserved answer itself.**
- **Which calculation the package will use.** This depends on the reference: with the distance of lavaan, 20,000
  simulated persons and 12 items take about 2 minutes, 500 replicates of 1000 persons about an hour [log 4]. The
  exact calculation would need about 1.5 and 30 to 40 seconds [log 5], but it is code of our own that has to be
  maintained.
