# Person fit: reference, power and missing data

Developer material, not part of the built package (`dev/` is in `.Rbuildignore`).

**Status: all parts have been run** ("Results of part 1", "Results of parts 2 to 4"). The new reference `scaled`
keeps the level in 25 of 26 designs with known parameters and in all 30 ordinal and mixed cells with estimated
ones. The two references with replicates do so in 19 designs each and in 24 and 25 cells, a comparison with all
simulated persons in 12 and 18, and chi-square in none. The rules fixed before the run therefore propose `scaled` for
ordinal and mixed items and chi-square for continuous ones, no correction over persons by default, and fitting again
without the flagged persons as an option. The maintainer followed all proposals and lets the user choose `pop` as well
(`dev/decisions.md`, entries 70 to 77). The function is `person_fit()`, written after this study and checked in
`../person-fit-function/`.

The design rests on `design_checks.R`. It compares the distance of lavaan with an exact calculation, measures
computing times, counts the cells, and computes a few rates that need no simulation. Its output,
`design_checks.log`, holds the numbers marked [log 1] to [log 9] (sections).

## Questions

A function is planned that tests for every person whether their answers fit the model. Its statistic is the
residual-based Mahalanobis distance d_r² of `lavaan::lavPredict()`: it is large if the answers of a person do not
follow the model, whatever their factor values are. The literature is summarized in
`dev/research_notes/person_fit.md`, the open points in `dev/decisions.md`, "Open questions". For continuous normal
items chi-square gives the p-values. For ordinal items it flags too few persons, and the articles disagree about
the remedy. The study has to answer:

1. **Which reference gives the p-values for ordinal and mixed items**, so that a person who follows the model is
   flagged with a probability of about .05, whether their factor values are average or extreme? (main question)
2. **How much power** does the test have, depending on the scale, the type of the items and the way in which
   persons depart from the model: careless answers or a response style? How much is lost because of the statistic,
   and how much because the scale is short?
3. **What do missing answers change?**
4. Is one statistic for all factors enough, or is one per factor needed as well?
5. How should the p-values be corrected over persons?
6. Are persons tested once, or is the model fitted again without the flagged ones?
7. What happens if items or factors are not normal, if the model is slightly wrong, or if all people differ in
   their response styles?

Only large distances count as misfit. The name, arguments and output of the function are not part of the study.

## What the design rests on

### The distance of ordinal items

lavaan 0.7-4 averages it by Monte Carlo, with 2000 draws for every distinct pattern of answers. `pf_distance()` in
`common.R` computes the same average without Monte Carlo. The two differ by .05 to .07 (root mean square),
which is the Monte Carlo error of lavaan, and by .014 with 40,000 draws; the standard deviation over persons is 1.7
to 3.9 [log 1]. Between two seeds of lavaan, the distance of a single person changes by up to .75 [log 1]. The
exact calculation takes .03 to .06 milliseconds per pattern, lavaan 3 to 15 [log 4]. **The study uses the exact
one**; with that of lavaan most of it would take too long. It needs uncorrelated errors and items that load on one
factor each. It is written for one and three factors, and for more if they all correlate equally.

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
| best possible test | .365 | .447 | .734 | .622 |
| best possible test, same rate at all scores | .267 | .386 | .728 | .483 |

The best possible test flags the patterns that are much more frequent among these persons than among others. In the
last row it has to flag equally many persons in each of 20 groups of the factor score. This is the fairer limit for
a test of fit, because otherwise an unusual score counts as misfit.

- A comparison with all simulated persons (`pop`) is right on average (.050) but not in the single groups: persons
  with extreme factor values are flagged too rarely, most others too often.
- With three or five categories `scaled` comes closest to .05, also beyond 2 SD. It is a new proposal without
  literature, so it needs the study most. With two categories (64 patterns) none of the references works.
- Treating persons equally costs power: of the persons who answer at random, `scaled` finds .01 to .08 less than
  `pop`. In part this cannot be avoided, since the best possible test loses .01 to .14, too.
- Much of the missing power is due to the short scale: with two or three categories even the best possible test
  finds less than half.

What is not known: whether this holds for longer scales, several factors, mixed items, estimated parameters,
careless persons in the sample and missing answers. That is what the study is for.

### Response styles

Careless persons do not attend to the items. Persons with a response style do, but they use the scale in their own
way (Kline, 2023, pp. 396-397): they prefer the end categories, avoid them, or agree whatever the item says. The
rates for six items are exact again [log 9]; the kinds are defined in "Models, items and persons". Share flagged
with `scaled`, in brackets the best possible test with the same rate at all scores:

| Answers | 3 categories | 5 categories | 5 categories, skewed |
|---|---|---|---|
| `random`, for comparison | .339 (.386) | .711 (.728) | .411 (.483) |
| `extreme`: prefers the ends | .154 (.200) | .514 (.581) | .334 (.385) |
| `moderate`: avoids the ends | .004 (.338) | .000 (.425) | .000 (.543) |
| `agree`: all items worded in one direction | .037 (.081) | .044 (.136) | .048 (.145) |
| `agree_rev`: every second item worded negatively | .253 (.724) | .578 (.902) | .443 (.810) |

- **A flagged person is not necessarily careless.** Extreme answers are flagged about half (3 categories) to four
  fifths as often as random ones.
- **Agreement as a style is found only if some items are worded negatively.** Otherwise it looks like a higher
  factor value: the scores are 1.0 to 1.2 SD too high, and even the best possible test of fit finds only .081 to
  .145.
- **Persons who avoid the ends are never flagged**, because their distances are too small. The lower tail (p >=
  .95) would find .21 to .52 of them.
- Equal treatment costs more here: with 3 categories `scaled` finds .253 of the `agree_rev` persons, `ctad` .318
  and `pop` .431.
- Answers that are too favourable on some of the items (faking, social desirability) leave the same trace as
  `agree_rev`: a shift by c on every second item is found about as often as one by c/2 up and down in turn (.077
  and .094, .163 and .163, .150 and .138). They get no cells of their own.

Styles are differences of degree among all people rather than a property of a few. If everybody has one and the
model is fitted without it, `scaled` flags, with six items of five categories [log 9]:

- **extreme style, SD .4:** .098 instead of .05, and .443 of the persons who are more than 1.5 SD above the mean of
  the style. Nothing else points to it, since the correlations and loadings hardly change (largest residual
  correlation .02);
- **agreement, SD .2, every second item worded negatively:** .052. With continuous items, by formula, it is .072
  with 6 and .095 with 24 items. This model fits worse (RMSEA .06 [log 3]), and with an SD of .3 so badly (.11 to
  .12) that a user would notice;
- **agreement, all items worded in one direction:** .050. It is hidden in the loadings, which become too high (.55
  to .82 instead of .50 to .80).

An SD of .4 is about what Plieninger (2017, pp. 46-47) estimated for 50 Big Five items (a variance of 1.02 on the
logit scale) [log 9], so that `extreme` persons, with a factor of exp(-.8), are 2 SD above the mean. The size of
agreement differs between questionnaires. In the same data it changes the mean answer as much as a shift of all
thresholds with an SD of .09 [log 9]; the SD is about .2 in the BFI-2 (Martins et al., 2023, not in `sources/`;
only an excerpt was read) and .32 to .36 in a test of optimism (10 to 13% of the item variance; Maydeu-Olivares &
Coffman, 2006, p. 353). A part of it may come from a few careless persons and not from a style of everybody: in
another sample with the revised test, the share of such a factor in the common variance fell from 20 to 6% when
6.5% of the persons were removed (Arias et al., 2024, pp. 3253-3254). The study takes .2.

### Careless persons who prefer some categories

Careless answers need not be random. Arias et al. (2024, Table 2, p. 3246) simulate persons who ignore the items
but prefer the upper categories, the middle one, or the upper and lower ones in turn. Exact rates for six items
[log 9], again with `scaled` and in brackets with the best possible test with the same rate at all scores:

| Answers | 3 categories | 5 categories | 5 categories, skewed |
|---|---|---|---|
| `random`, for comparison | .339 (.386) | .711 (.728) | .411 (.483) |
| `yes`: upper categories, whatever the item says | - | .401 (.518) | .218 (.456) |
| `yes_rev`: the same, every second item worded negatively | - | .883 (.963) | .605 (.888) |
| `alternate`: upper and lower categories in turn | - | .786 (.899) | .481 (.810) |
| `midpoint`: 40% in the middle category (50% of three) | .168 (.353) | .223 (.422) | .040 (.423) |
| `middle`: 80% in the middle category | - | .039 (.520) | .006 (.936) |
| `straight`: one category for all items | .000 (.392) | .000 (.928) | .000 (.810) |
| `straight_rev`: the same, every second item worded negatively | .667 (1.000) | .400 (.928) | .400 (1.000) |

- **Persons who give the same answer to every item are never flagged if all items are worded in one direction.** Of
  those who mostly tick the middle hardly any are flagged, whatever the wording; how many are found depends on how
  often they leave the middle. The best possible test would find many of both, so they are a matter for other
  indices, such as the length of a run of identical answers.
- **Careless agreement with items worded in one direction shows only in its exceptions.** With the probabilities of
  Arias et al. every tenth answer is in the two lowest categories, and .401 of the persons are found. Of those who
  never use these two categories it is .064.
- Persons whose answers contradict each other (`yes_rev`, `alternate`) are found more often than those who answer
  at random.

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
  the same at all scores. The result also depends on the smoother: with a kernel in place of the two
  models, six items with 3 categories give .040 to .057 in the four groups between -2 and 2 if the kernel is narrow
  and .030 to .060 if it is wide (SD .15 and .3; not stored). On short scales a single frequent pattern close to the
  limit can change the rate of a group: with six `ord5s` items the two lowest groups get .020 and .048 with
  `mgcv::bam(discrete = TRUE)`, which the study uses, and .035 and .064 with `mgcv::gam()` (not stored). Part 1
  therefore also reports k = 5 and 20.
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

**Persons who do not follow the model** are drawn like all others. Then the answers of the careless ones are
replaced, and those with a response style get other thresholds:

| Careless | Answers |
|---|---|
| `random` | every category equally likely, independently for every item |
| `half` | as `random`, on every second item only |
| `one_factor` | as `random`, on the items of factor 1 only (several factors) |
| `midpoint` | around the middle: 25 / 50 / 25 or 5 / 25 / 40 / 25 / 5 (three or five categories) |
| `middle` | mostly the middle category: 2.5 / 7.5 / 80 / 7.5 / 2.5 (five categories) |
| `reversed` | reversed on every second item, as if its negative wording had been overlooked |
| `straight` | one category for all items, every one equally likely |
| `straight_rev` | as `straight`, but every second item is worded negatively and recoded, so that its answer is reversed |
| `yes` | upper categories, whatever the item says: 5 / 5 / 10 / 40 / 40 (five categories) |
| `yes_rev` | as `yes`, but every second item is worded negatively and recoded, so that its answer is reversed |
| `alternate` | upper and lower categories in turn: 5 / 5 / 20 / 35 / 35 and 35 / 35 / 20 / 5 / 5 (five categories) |

| Response style | Thresholds of the person |
|---|---|
| `extreme` | pulled towards their mean by the factor exp(-.8) = .45, so that the end categories are chosen more often (three or five categories) |
| `moderate` | pushed away from their mean by the factor exp(.8) = 2.2, so that the end categories are avoided (three or five categories) |
| `agree` | lowered by 1 SD of the latent response; all items are worded in one direction |
| `agree_rev` | as `agree`, but every second item is worded negatively and recoded, so that its thresholds are raised by 1 SD |

For a continuous item the category is found first, with the thresholds of `ord5`; the value is then drawn from the
normal distribution of the item within this category (`extreme` and `moderate`: the changed thresholds decide only
which category it is). `agree` and `agree_rev` shift the value itself. Continuous and ordinal items thus have the
same persons, and their power can be compared.

Uniform and midpoint answers follow Meade & Craig (2012, p. 448; the article does not give the spread of the
latter), midpoint, reversed and identical ones Hong, Steedle & Cheng (2020, pp. 319-322), `middle`, `yes` and
`alternate` Arias et al. (2024, Table 2, p. 3246), extreme answers Emons (2008, Eq. 5, p. 230), who describes
`moderate` as their opposite without simulating it. A shift of thresholds was used by Zijlstra et al. (2011, p.
198) for faking on 6 of 12 items. Disagreement is the mirror image of agreement and needs no cells. The usual share
is 10%, about that found by Meade & Craig among students (10-12%, p. 452), and the same for the styles, so that the
kinds can be compared. `straight` and most of `middle` are missed [log 9]; the share with p >= .95 is reported for
them and for `moderate`, because an unusually *small* distance may point to them. `middle`, `yes`, `yes_rev` and
`alternate` are in part 1 only, and no rule uses them: part 2 already has a kind near the middle (`midpoint`) and
one that contradicts itself (`straight_rev`).

## Part 1: known parameters

No model is fitted. This part compares the references in their pure form and decides which ones go on.

- **31 designs.** `one06` with `ord2`, `ord3`, `ord5` and `ord5s` by listing all patterns, as in [log 7]. By
  simulation: `one12`, `one24`, `three12` and `three24` with the same four types; `one12` and `three12` with
  `mixed`; `one12w` and `three12w` with `ord5`; `five20` with `ord3` and `ord5`. In addition the five models with
  loadings from .5 to .8 with `cont`, for `chisq` only.
- **Level:** 20,000 persons in each of six groups of factor values, bounded by -2, -1, 0, 1 and 2, drawn from the
  population within the group. With several factors the groups are those of the mean of the factor values,
  standardized. The overall rate is the mean weighted by the size of the groups in the population.
- **Power:** 20,000 persons of every kind that the number of categories allows, `agree_rev` also with a shift of .5
  SD (`agree_rev_half`); with several factors also with one statistic per factor (part 2). `post` and `ctad` are
  computed for the kinds that the rules need: `random`, `half`, `one_factor`, `extreme` and `agree_rev`.
- **All references judge the same persons.** The first version of this design had only 2000 persons per group for
  `post` and `ctad`, because of their time. This would have judged them less precisely than `scaled`. It was changed
  before the first run.
- **The four exact designs** (`one06`) treat `post` and `ctad` as if they had unlimited replicates. With 500
  replicates, persons with the same answers get different p-values, which matters for the power at the same level:
  with 3 categories `post` finds .43 instead of the exact .51 of the `agree_rev` persons with factor values between 0
  and 1 (not stored).
- **Benchmarks for the power:** l_z, a standard statistic of item response theory, with the reference `pop`; and
  the best possible test, the likelihood ratio of "departs in this way" against "follows the model" with known
  parameters. By the lemma of Neyman and Pearson no test with the same overall level finds more. It is computed
  freely and with the same rate in 20 groups of the factor score (several factors: of the mean score). The gap to
  the second version shows what the statistic loses; what this version misses, no test of fit can find on such a
  scale. Both are also computed for `cont`.
  - l_z is the log-likelihood of the answers at the scores of the person, minus its expectation, divided by its SD
    (Sinharay, 2016a, Eqs. 16, 20, 21 and 24, pp. 995-996). Every item is evaluated at the score of its own factor,
    and expectation and variance are summed over all items (Drasgow et al., 1991, Eq. 12, p. 174). Small values are
    unusual.
  - The likelihoods are averaged over the factor values of the population. The critical value of the ratio is taken
    from the simulated persons of the reference. If many persons have exactly this value, they count partly, so that
    the level is .05 also with few patterns.
- **New references for every block:** the persons are divided into 20 blocks, each with its own 20,000 simulated
  persons, so that the rates do not depend on a single simulated sample. The kinds of deviating persons of a block
  are the same persons with different answers.
- **Several factors:** the factors correlate equally, so that they are independent given one common factor. The
  distance is computed in this way, because a grid over five factors would be too large.

## Part 2: estimated parameters, with and without deviating persons

The model is fitted to the whole sample, deviating persons included, as with real data. 300 datasets with N = 300 or
100 with N = 1000, that is 90,000 to 100,000 persons per cell. The references are `chisq` for continuous items, and
`chisq`, `pop`, `scaled`, `post` and `ctad` for ordinal and mixed ones.

**The same persons in many cells.** The factor values and latent responses of a dataset depend only on the model, N
and the number of the dataset. All types of items, kinds of deviating persons and kinds of missing answers start
from them, so that cells can be compared within pairs of datasets. The deviating persons are always the first ones
of the dataset, and those of a small share are among those of a larger one. Their number is fixed (5, 10, 20 or 30%
of N).

133 cells:

| Block | Models | Items | N | Deviating persons | Cells |
|---|---|---|---|---|---|
| 2a level | the five with loadings .5 to .8 | `cont`, `ord5` | 300, 1000 | none | 20 |
| | `one06`, `one12`, `three12` | `ord3` | 300, 1000 | none | 6 |
| | `one12`, `three12` | `ord2`, `ord5s`, `mixed` | 300, 1000 | none | 12 |
| | `one12w`, `three12w` | `cont`, `ord5` | 1000 | none | 4 |
| 2b kinds | `one12`, `three12` | `cont`, `ord3`, `ord5` | 1000 | 10% `random`, `half`, `midpoint`, `reversed`, `straight_rev`, `extreme`, `agree_rev` | 42 |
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
- **Fitting again** (44 cells: `one12`, `three12` with `cont`, `ord5` and N = 1000; no deviating persons, 5, 10,
  20, 30% `random` or `half`, or 10% `extreme` or `agree_rev`, because removal reduced the bias under random
  answers but usually not under extreme ones in Zijlstra et al., 2011, p. 205). The model is fitted without the
  persons with p <= .01, all persons are tested again, and so on, until at most 1% of them change (Patton et al.,
  2019, p. 313) or 10 rounds are over. A second version removes the persons who are flagged at .05 after
  Benjamini-Hochberg. "Change" means that a person was removed for this round and is not flagged now, or the other
  way round. The p-values of the last round count, for all persons, also the removed ones. `chisq` (continuous
  items), `pop` and `scaled` have rounds of their own. A reference with replicates is used in the last round only,
  because of its time; the rounds before it use `pop`.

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
  - `post` and `ctad`, whose replicates get the missing items of the person themselves. This respects every pattern
    exactly, but takes the longest. For persons without any item of a factor `ctad` is not defined (J is singular);
    they get `post`.

## Part 4: wrong assumptions, and response styles in all people

`one12` and `three12`, N = 1000, no careless persons; only the share of flagged persons is of interest. 24 cells:

| Violation | Items |
|---|---|
| errors with a t(5) distribution | `cont` |
| skewed errors: standardized chi-square with 4 degrees of freedom (skewness 1.4) | `cont` |
| skewed factors: normal factors, each transformed to the same skewed distribution | `cont`, `ord5` |
| wrong model: residual correlations of .3 in three pairs of items (`one12`), or one omitted cross-loading of .3 and two residual correlations of .3 (`three12`); RMSEA .068 and .065, CFI .950 and .935 with continuous items [log 3] | `cont`, `ord5` |
| `ord5` and `ord5s` analysed as continuous | `cont` |
| everybody prefers or avoids the end categories to some degree: thresholds stretched by exp(-v), v normal with SD .4 | `cont`, `ord5` |
| everybody agrees to some degree, with every second item worded negatively: shift normal with SD .2; RMSEA .063 and .062, CFI .952 and .927 with continuous items [log 3] | `cont`, `ord5` |

## Details of parts 2 to 4 that the code settles

Written down before the run.

- **Nodes of the grid.** Estimates can need a finer grid than the population values: a small residual variance or
  strongly correlated factors make the integrand narrow. The step is at most 1.45 times the standard deviation of
  the posterior in its narrowest direction, computed as if all items were continuous, and never larger than in
  part 1. The error of the distance then stays below about 2e-4 (`check.R`, section 11).
- **All three factors at once.** If the estimated correlations of three factors do not come from one common factor,
  which part 1 uses to save time, the grid covers all three factors. In the run this was so for 0 to 7% of the
  datasets of a cell with N = 300, and for none with N = 1000.
- **Fitting again.** All rounds of a dataset start from the same random numbers as its first analysis, so that a
  round does not differ from the one before by simulation error alone. If nobody is removed at first, the first
  p-values count as those of the last round. An error in a round makes only this version of this dataset fail.
- **`ctad`** gives way to `post` whenever the answered items hold no information about a factor.
- **The persons of part 4** are those of part 2. The errors of the violations are transformed from the normal ones by
  their quantiles, so that the violations can be compared within pairs of datasets.
- **Skewed factors.** Their groups use the skewed values. The lowest possible value is -1.41, so that the group
  below -2 is empty with one factor. The transformation lowers the correlation of the factors from .30 to .28.
- **Groups of estimated scores.** The mean of a person's scores is divided by its standard deviation under the
  model: that of the simulated persons, or for continuous items the one that follows from the estimates.
- **Bias of the loadings.** It is not computed for `ord5` and `ord5s` analysed as continuous, whose loadings have
  another scale. For rule 5, "careless persons" are the cells with `random` and `half`, "styles" those with `extreme`
  and `agree_rev`; the absolute values of the mean errors are averaged over the cells.
- **Rule 4 with `post` or `ctad`.** Part 1 has no corrections for these two: with 500 replicates no p-value is below
  .002, so that Holm's correction could not find anybody among 1000 persons. If one of them wins rule 2, the rule
  makes no proposal for ordinal items, and the maintainer gets the tables of part 2 instead.
- **Rule 6, a tie.** If `post` and `ctad` keep the level in equally many of the eight cells, the one with the smaller
  mean of the largest deviations is used. If `chisq` keeps it in fewer than six for continuous items, there is no
  proposal.

## Measures

- **Wrongly flagged:** share of the persons who follow the model with p <= .05 (also .01), overall and by group of
  *true* factor values. The six groups are those of part 1. With several factors there are four more, by the
  squared distance of the factor values from their mean, bounded by its 50, 80 and 95% quantiles. The same by
  estimated scores, which is what a user sees, but this does not enter the rules. In part 3 also by the number of
  missing answers (0, 1-2, 3 or more).
- **Power:** share of the deviating persons with p <= .05, once with the p-values as they are, once with the
  cut-off at which 5% of the other persons of the same cell are flagged. The second one compares references at the
  same level, as Rupp (2013, pp. 19-20) advises. For `half`, `one_factor`, `reversed` and the styles, where the
  factor values still matter, also by group of factor values. The cut-off is found in part 1 within every block, from
  its persons who follow the model, weighted by the shares of their groups in the population. In parts 2 to 4 a
  dataset is too small for this; there the p-values are counted in steps of .001 and added up over the datasets of a
  cell. Persons whose p-value is exactly the cut-off count partly.
- **Unusually small distances:** share of persons for whom at most .05 of the simulated distances are as small as
  theirs. This is what "p >= .95" means here; it differs from 1 - p if many persons have the same distance.
- **After a correction over persons:** share found, share of wrongly flagged persons among all flagged ones, share
  of datasets with at least one wrongly flagged person.
- **Fitting again:** the same rates, rounds needed, bias of the loadings before and after.
- **Styles in all people** (part 4): share flagged overall and by the strength of the style (below -1.5, within .5
  and above 1.5 SD).
- **Standard errors** come from the variation between datasets, because the persons of a dataset share its
  estimates; the usual formulas hold for independent repetitions (Siepe et al., 2024, p. 6; Table 3, p. 7). If the
  persons were independent, a rate of .05 would have a standard error of .0007 in a cell of 100,000 persons, .001
  to .002 in the groups between -2 and 2 and .005 in the groups beyond, and the power among 10,000 deviating
  persons one of at most .005. The limits in the rules are several times as large (.01 for the overall rate, .025
  for a group, .02 between references). This is the reason for 300 and 100 datasets.
- **Differences between references** are computed within the datasets, since all references see the same persons.
- **Datasets that are not analysed** (no convergence, improper solution, a category that nobody chose) are counted
  by cell and reason and not replaced. All references use the same fit, so that a dataset is missing for all of
  them or for none; otherwise a method that fails on difficult data could look better than it is (Siepe et al.,
  2024, p. 6). If the model cannot be fitted again in a later round, the dataset counts as failed for this version
  of fitting again, and the versions are compared on the datasets that all of them finished.

## Rules for the decisions

They are fixed before the run, so that the results cannot choose the criterion. This matters here, because `scaled`
is our own proposal, and a new method easily looks too good if it is tested under conditions that favour it (Siepe
et al., 2024, p. 5). Changes of this plan after the first run are listed in this file with their reason. The
numbers in the rules are proposals, and the maintainer decides in the end.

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
   which it keeps the level is counted. Those within two cells of the best one are candidates. The candidate with
   the most power at the same level, averaged over the ordinal and mixed cells of 2b to 2d, is taken; among those
   within .02 of it, the one with the smallest mean of the largest deviations; then the fastest. If the best one
   keeps the level in fewer than 23 cells, there is no proposal and the tables go to the maintainer.
3. **One statistic per factor** is added if the overall test and the parts together, corrected within the person by
   Benjamini-Hochberg, find on average at least .05 more of the `one_factor` persons and at most .05 less of the
   `random` and of the `half` ones, both in part 1 (`three12`, `three24`) and in 2b. This is judged for the reference
   of rule 2, with the p-values as they are, over all ordinal and mixed designs or cells of these models.
4. **Correction over persons.** Three candidates: Holm, the default of the other functions, passes if it finds on
   average at least half of the persons found without a correction. Benjamini-Hochberg passes if at most .06 of all
   flagged persons are wrongly flagged. No correction always passes. The default is the first one that passes for
   continuous *and* for ordinal items. Continuous items: the cells of 2b to 2d. Ordinal items: samples of 1000
   persons from part 1, 10% of them `random` and the others drawn with the weights of their groups; the 20
   references of a design are pooled to 400,000 simulated persons. 1000 such samples are drawn for each of the 26
   ordinal and mixed designs, with replacement, and the averages are taken over the designs. The two are judged
   apart because few patterns hardly ever give a p-value as small as Holm's correction needs: with six items and no
   simulation error, `pop` would find .000 to .145 of the random answers instead of .359 to .720 [log 7].
5. **Fitting again** is offered as an option if one of its versions finds on average at least .05 more in the 16
   cells with 20 or 30% careless persons, and wrongly flags at most .075 in each of the 44 cells. The help page
   says whether it made the bias of the loadings smaller or larger, separately for careless persons and for styles.
6. **Missing answers.** Judged on the eight cells per item type with `mcar15` or `mcar30` and no careless persons,
   where the level also has to be kept by the number of missing answers. First the distance for ordinal items: that
   of lavaan, unless the one over the answered items keeps the level in at least two cells more. Then the
   reference: the one of rule 2 (continuous items: `chisq`) is used if it keeps the level in at least six of the
   eight cells. If it does not, the better one of `post` and `ctad` is used for ordinal items, and the help page
   gives its time. `mar` is reported only, because the estimates of ordinal items are biased there.
7. **Wrong assumptions:** more than .075 wrongly flagged leads to a warning on the help page. More than .10 for
   items with five categories analysed as continuous, which is common, leads to a message of the function or to a
   new question: a reference for such items.
8. **Response styles.** The help page says in any case that a flagged person is not necessarily careless, and that
   the test does not find persons who avoid the ends of the scale or stay in its middle, nor, if all items are
   worded in one direction, agreement and identical answers to all items. It gives the share of flagged persons to
   expect if people differ in their styles (part 4). There is no limit for this share, because persons with a
   strong style do not follow the model.

**Rules 1 and 2 put equal treatment of persons above power. This is a choice of values, not of statistics**, and it
decides the main question. A reference has to keep the level to be a candidate at all, and power decides only among
the candidates. If power alone counted, `pop` would probably win: it finds up to .08 more of the persons who answer
at random than `scaled`, and with 3 categories .18 more of the `agree_rev` persons (tables above). The reason for
the order is that the function judges single persons: with `pop`, the chance to be flagged without a reason would
depend on the factor values, and misfit at the extremes would be overlooked more often. **The maintainer confirmed
this order on 30 December 2026, before the first run.**

## Size and computing time

205 cells in parts 2 to 4 with 30,300 datasets and 20.0 million persons, and 31 designs in part 1. Hours with one
process, rounded:

| Part | Hours | `post` in addition | `ctad` in addition |
|---|---|---|---|
| 1 | 12, measured, with `post` and `ctad` | | |
| 2 | 16 | 21 | 17 |
| 3 | 5 | 4 | 3 |
| 4 | 0.6 | 1.3 | 1.1 |

Parts 2 to 4 are estimates from times measured with five processes at once [log 5, log 6]; the run took 58 hours
(39, 17 and 2.4). The two references with replicates were measured again with the code of part 1: 500 replicates of
1000 persons with estimated parameters and five categories take 5 to 7 seconds with `post` and 4 to 6 with `ctad`
for 12 and 24 items (four processes at once; not stored). With the first version of `pf_distance()` it was 34 to 46
seconds, and the design had assumed 163 hours for one of them.

The study runs on GitHub Actions (decision of the maintainer, 30 December 2026), where up to 80 processes work at the
same time.

**lavaan:** version 0.7-4 from CRAN. The maintainer's fork gives the same estimates and distances (`check_fork.log`).
It would hardly save time, because the distances and scores of the study come from `pf_distance()`: fitting the models
takes about 3 hours of parts 2 to 4.

## Order of work

1. Code of part 1 and its checks (`check.R`, output in `check.log`, with the fork in `check_fork.log`). Done.
2. Part 1. Done. **Stop:** the maintainer confirms which references go on. Done.
3. Code of parts 2 to 4 and its checks; trial with 4 datasets per cell: times, errors, datasets that are not
   analysed. Done.
4. Parts 2 to 4. Done.
5. Results into this file, decisions into `dev/decisions.md` (entries 70 to 77). Done. Then the function.

`check.R` has to show, before anything is run:

- the exact distance against lavaan (complete, missing, mixed, one, three and five factors), and that of continuous
  items against lavaan and against the formula;
- the code of part 1 against the exact rates of [log 7] and [log 9], for all references;
- shares, distributions and seeds of the generated data; the same datasets for all methods and kinds of missingness;
- `post` drawn from the grid against `plausible_values()`, and the p-values of `scaled` with the default scores of
  lavaan instead of posterior means;
- the summary tables against a calculation by hand from invented results.

## How to run

From the repository root. The study needs lavaan and mgcv; lavDiag is needed for section 4 of `check.R` only, which
loads it from the working tree. Settings are environment variables, described in the headers of the scripts.

```sh
Rscript dev/simulations/person-fit/check.R 1                         # sections 1 to 14, up to 2 minutes each
SIM_CELLS='^p1_' SIM_PLAN=table Rscript dev/simulations/person-fit/chunk_plan.R    # lists the cells of part 1

export SIM_OUT=results_local
SIM_CELL=p1_one12_ord3 SIM_FROM=1 SIM_TO=20 SIM_WORKERS=6 Rscript dev/simulations/person-fit/run_chunk.R
Rscript dev/simulations/person-fit/summarise.R
unset SIM_OUT
Rscript dev/simulations/person-fit/readme_tables.R                   # tables of this file, from results_part1/
Rscript dev/simulations/person-fit/readme_tables_2to4.R              # from results_parts2to4/ and results_seeds/

SIM_WORKERS=4 Rscript dev/simulations/person-fit/seeds.R             # writes results_seeds/seeds.csv, 18 minutes
```

On GitHub with `.github/workflows/item-fit-study.yaml`; the steps and limits are described in
`../item-fit-reference/README.md`, "Running on GitHub Actions":

```sh
gh workflow run item-fit-study.yaml --ref <branch> -f study=person-fit -f cells='^p1_' -f lavaan=cran \
  -f out=results_part1
gh workflow run item-fit-study.yaml --ref <branch> -f study=person-fit -f cells='^p[234]_' -f chunk=300 \
  -f lavaan=cran -f out=results_parts2to4
```

`chunk=300` makes one job of every cell, 205 in all; GitHub allows 256. `summarise.R` works on part 1 or on parts 2
to 4, never on both in one directory.

| File | Content |
|---|---|
| `design_checks.R`, `design_checks.log` | what the design rests on |
| `common.R` | models, persons, distance, references; settings, cells and seeds |
| `part1.R` | one block of part 1, and the exact version for six items |
| `parts2to4.R` | one dataset of parts 2 to 4: data, fit, tests, fitting again |
| `chunk_plan.R`, `run_chunk.R` | the study in chunks |
| `summarise.R`, `summary_functions.R` | put the chunks together, write the tables and apply the rules |
| `seeds.R` | how much the p-values depend on the simulated persons and the seed |
| `check.R`, `check.log`, `check_fork.log` | checks of the code; the last one with the maintainer's fork of lavaan |
| `readme_tables.R`, `readme_tables_2to4.R`, `readme_functions.R` | tables of the two sections with results, between the comments `readme_tables: ...` and `end ...`, and the numbers quoted in the text |
| `results_part1/`, `results_parts2to4/`, `results_seeds/` | tables of `summarise.R` and `seeds.R` |

## Results of part 1

Part 1 ran on 30 December 2026 on GitHub Actions (run 52773592554): 31 designs in 544 blocks, 12.3 hours with one
process, 21 minutes in all. The numbers come from the CSV files in `results_part1/`, and `readme_tables.R` writes
the tables. "Designs" are the 26 with ordinal or mixed items unless stated otherwise, and means are taken over
designs. The standard error of an overall rate is at most .001, that of a share found mostly at most .005.

- **Level.** `scaled` keeps the level in 25 of the 26 designs, `ctad` and `post` in 19 each, `pop` in 12 and
  `chisq` in none.
- **Rule 1.** `scaled` goes on. The second one is `ctad`: it equals `post` in the number of designs, but its largest
  deviations are smaller on average (.024 and .031).
- **Power.** Equal treatment costs power only if items have two or three categories. Most of all, power depends on the
  length of the scale and on the number of categories.
- **Rule 3.** One statistic per factor is not added.
- **Rule 4, ordinal items.** With `scaled`, only "no correction" passes.

### Level

In how many designs the level is kept. A design is near a limit if the decision could be another one after a change of
the rates by two standard errors.

<!-- readme_tables: kept -->

| Reference | `ord2` (5) | `ord3` (6) | `ord5` (8) | `ord5s` (5) | `mixed` (2) | All (26) | Near a limit | Mean largest deviation |
|---|---|---|---|---|---|---|---|---|
| `chisq` | 0 | 0 | 0 | 0 | 0 | 0 | 0 | .046 |
| `pop` | 0 | 2 | 8 | 0 | 2 | 12 | 2 | .039 |
| `scaled` | 4 | 6 | 8 | 5 | 2 | 25 | 0 | .016 |
| `post` | 0 | 5 | 8 | 4 | 2 | 19 | 0 | .031 |
| `ctad` | 2 | 4 | 7 | 4 | 2 | 19 | 4 | .024 |

<!-- end kept -->

- **`chisq`** flags far too few persons with ordinal items (.000 to .025) and too few with mixed ones (.038).
- **`pop`** is right on average (.049 to .052), but not for single persons: it flags .009 to .075 in the groups
  between -2 and 2, and .000 to .050 beyond.
- **`scaled`** flags .049 to .052 overall, .021 to .065 between -2 and 2, and .005 to .081 beyond. It fails only
  with six items of two categories, where it flags .021 of the persons between -2 and -1.
- **`post`** never flags too many persons (at most .051 overall), but too few with two categories (.038 to .039)
  and in two of the other designs with six items.
- **`ctad`** flags too many persons if there are several factors: .053 to .070 overall, against .042 to .054 with one
  factor. Four designs are near a limit, three of which pass.

Mean rate by group of factor values, and beyond the 95% quantile of their squared distance (several factors only):

<!-- readme_tables: groups -->

| Items | Reference | below -2 | -2 to -1 | -1 to 0 | 0 to 1 | 1 to 2 | above 2 | Distance above 95% |
|---|---|---|---|---|---|---|---|---|
| all | `chisq` | .005 | .009 | .013 | .015 | .012 | .006 | .008 |
| `ord2` | `pop` | .003 | .020 | .062 | .066 | .023 | .003 | .006 |
| `ord2` | `scaled` | .056 | .054 | .047 | .050 | .056 | .046 | .037 |
| `ord2` | `post` | .005 | .021 | .047 | .048 | .022 | .004 | .007 |
| `ord2` | `ctad` | .012 | .035 | .059 | .062 | .037 | .011 | .022 |
| `ord3` | `pop` | .007 | .028 | .060 | .062 | .031 | .007 | .014 |
| `ord3` | `scaled` | .053 | .053 | .046 | .048 | .060 | .063 | .039 |
| `ord3` | `post` | .014 | .034 | .049 | .050 | .036 | .015 | .018 |
| `ord3` | `ctad` | .029 | .049 | .060 | .061 | .050 | .028 | .039 |
| `ord5` | `pop` | .020 | .042 | .056 | .056 | .042 | .020 | .029 |
| `ord5` | `scaled` | .058 | .053 | .049 | .050 | .053 | .056 | .049 |
| `ord5` | `post` | .033 | .047 | .051 | .052 | .047 | .033 | .036 |
| `ord5` | `ctad` | .047 | .055 | .056 | .056 | .055 | .047 | .053 |
| `ord5s` | `pop` | .002 | .013 | .041 | .070 | .071 | .042 | .023 |
| `ord5s` | `scaled` | .048 | .057 | .053 | .046 | .046 | .052 | .046 |
| `ord5s` | `post` | .012 | .029 | .047 | .053 | .051 | .038 | .027 |
| `ord5s` | `ctad` | .021 | .039 | .053 | .057 | .056 | .050 | .042 |
| `mixed` | `pop` | .039 | .048 | .053 | .054 | .049 | .039 | .040 |
| `mixed` | `scaled` | .059 | .053 | .049 | .051 | .054 | .056 | .050 |
| `mixed` | `post` | .048 | .050 | .050 | .052 | .051 | .047 | .044 |
| `mixed` | `ctad` | .049 | .052 | .052 | .054 | .052 | .049 | .044 |

<!-- end groups -->

Overall rate by design, in bold if the level is kept in all groups that count, with "?" if the design is near a limit:

<!-- readme_tables: level -->

| Design | `chisq` | `pop` | `scaled` | `post` | `ctad` |
|---|---|---|---|---|---|
| `one06_ord2` | .000 | .050 | .049 | .039 | .042 |
| `one06_ord3` | .004 | .050 | **.050** | .040 | **.044** |
| `one06_ord5` | .025 | **.050** | **.050** | **.049** | **.052** |
| `one06_ord5s` | .015 | .050 | **.050** | .045 | .048 |
| `one12_ord2` | .000 | .050 | **.051** | .039 | .047? |
| `one12_ord3` | .002 | .049 | **.050** | **.044** | **.049** |
| `one12_ord5` | .022 | **.050** | **.050** | **.049** | **.052** |
| `one12_ord5s` | .013 | .051 | **.050** | **.046** | **.049** |
| `one24_ord2` | .000 | .049 | **.049** | .039 | **.045** |
| `one24_ord3` | .001 | .049 | **.051** | **.046** | **.050** |
| `one24_ord5` | .021 | **.050** | **.050** | **.050** | **.052** |
| `one24_ord5s` | .011 | .051 | **.050** | **.047** | **.051** |
| `three12_ord2` | .000 | .050 | **.051** | .038 | .065 |
| `three12_ord3` | .003 | **.051**? | **.052** | **.045** | .063 |
| `three12_ord5` | .023 | **.051** | **.051** | **.050** | **.058** |
| `three12_ord5s` | .014 | .050 | **.051** | **.046** | **.057** |
| `three24_ord2` | .000 | .050 | **.051** | .038 | **.059**? |
| `three24_ord3` | .002 | .051 | **.050** | **.046** | **.060**? |
| `three24_ord5` | .022 | **.051** | **.052** | **.050** | **.056** |
| `three24_ord5s` | .012 | .050 | **.050** | **.047** | **.056** |
| `one12_mixed` | .038 | **.052** | **.052** | **.051** | **.053** |
| `three12_mixed` | .038 | **.051** | **.051** | **.051** | **.053** |
| `one12w_ord5` | .021 | **.051** | **.051** | **.050** | **.054** |
| `three12w_ord5` | .024 | **.051** | **.050** | **.049** | .062 |
| `five20_ord3` | .003 | **.049**? | **.049** | **.044** | .070 |
| `five20_ord5` | .023 | **.051** | **.051** | **.050** | **.060**? |

<!-- end level -->

### Power

Share found with p <= .05. `best_equal` is the best possible test that flags equally many persons at all scores,
`best` the one without this condition. `post` and `ctad` were computed for five kinds only.

<!-- readme_tables: power -->

| Answers | Designs | `chisq` | `pop` | `scaled` | `post` | `ctad` | `lz` | `best_equal` | `best` |
|---|---|---|---|---|---|---|---|---|---|
| `random` | 26 | .499 | .740 | .697 | .711 | .726 | .780 | .748 | .797 |
| `half` | 26 | .345 | .556 | .507 | .524 | .539 | .577 | .657 | .694 |
| `one_factor` | 12 | .164 | .303 | .294 | .290 | .325 | .318 | .513 | .523 |
| `midpoint` | 21 | .143 | .261 | .221 |  |  | .466 | .709 | .791 |
| `middle` | 15 | .013 | .022 | .018 |  |  | .100 | .936 | .971 |
| `reversed` | 26 | .455 | .722 | .664 |  |  | .760 | .882 | .922 |
| `straight` | 26 | .000 | .000 | .002 |  |  | .000 | .811 | .961 |
| `straight_rev` | 26 | .467 | .641 | .629 |  |  | .707 | .984 | 1.000 |
| `yes` | 15 | .398 | .490 | .547 |  |  | .559 | .827 | .971 |
| `yes_rev` | 15 | .906 | .948 | .932 |  |  | .962 | .988 | .992 |
| `alternate` | 15 | .829 | .895 | .871 |  |  | .924 | .971 | .980 |
| `extreme` | 21 | .379 | .520 | .572 | .541 | .576 | .392 | .693 | .718 |
| `moderate` | 21 | .000 | .000 | .000 |  |  | .004 | .854 | .891 |
| `agree` | 26 | .012 | .037 | .053 |  |  | .036 | .208 | .523 |
| `agree_rev` | 26 | .438 | .647 | .615 | .624 | .639 | .598 | .930 | .953 |
| `agree_rev_half` | 26 | .085 | .196 | .183 |  |  | .179 | .641 | .656 |

<!-- end power -->

- **Random answers:** `scaled` finds .70, `best_equal` .75, so that most of what is missing is due to the short
  scales. With five categories `scaled` finds at most .06 less than `best_equal`, with three up to .14 less.
- **For the other kinds the statistic loses more**, because it is not made for any of them: `half` .51 instead of .66,
  `one_factor` .29 instead of .51, `agree_rev` .61 instead of .93.
- **Not found** are `moderate` and `straight`, and hardly ever `middle` and `agree`, as with six items [log 9].

At the same level, that is with the cut-off at which 5% of the persons who follow the model are flagged. The four
exact designs are left out, because they treat `post` and `ctad` as if they had unlimited replicates:

<!-- readme_tables: power_same -->

| Answers | Designs | `chisq` | `pop` | `scaled` | `post` | `ctad` | `lz` | `best_equal` |
|---|---|---|---|---|---|---|---|---|
| `random` | 22 | .785 | .785 | .741 | .769 | .762 | .826 | .799 |
| `half` | 22 | .589 | .589 | .539 | .571 | .561 | .612 | .703 |
| `one_factor` | 12 | .302 | .302 | .293 | .300 | .300 | .317 | .513 |
| `extreme` | 18 | .554 | .554 | .611 | .585 | .602 | .418 | .744 |
| `agree_rev` | 22 | .695 | .695 | .666 | .688 | .679 | .646 | .976 |
| mean | 96 | .616 | .616 | .597 | .612 | .609 | .596 | .772 |

<!-- end power_same -->

- `scaled` finds .04 to .05 less than `pop` of the persons who answer at random on all or on half of the items, and
  .06 more of those who prefer the end categories.
- **The loss comes from short formats.** Averaged over the five kinds, `scaled` finds .34 instead of .43 with two
  categories and .45 instead of .48 with three. With five categories (.75 and .74), skewed ones (.65 and .66) and
  mixed items (.71 and .71) the two are alike. With skewed ones this is a balance: `scaled` finds .05 less of the random
  answers and .06 less of those on half of the items, but .10 more of the persons who prefer the end categories.

Share found of the persons who answer at random, with `scaled` (`cont`: `chisq`), in brackets `best_equal`:

<!-- readme_tables: scales -->

| Model | `ord2` | `ord3` | `ord5` | `ord5s` | `mixed` | `cont` |
|---|---|---|---|---|---|---|
| `one06` | .328 (.267) | .339 (.386) | .711 (.728) | .411 (.483) |  | .703 (.759) |
| `one12` | .444 (.460) | .508 (.589) | .924 (.933) | .649 (.732) | .920 (.942) | .923 (.948) |
| `one24` | .682 (.692) | .723 (.822) | .997 (.997) | .873 (.930) |  | .996 (.998) |
| `three12` | .404 (.487) | .466 (.594) | .872 (.894) | .633 (.726) | .853 (.903) | .857 (.911) |
| `three24` | .704 (.755) | .716 (.854) | .994 (.996) | .870 (.941) |  | .992 (.996) |
| `one12w` |  |  | .791 (.821) |  |  |  |
| `three12w` |  |  | .722 (.779) |  |  |  |
| `five20` |  | .624 (.767) | .966 (.976) |  |  |  |

<!-- end scales -->

- With two or three categories and six items a third is found, with 24 items .7. With five categories it is .71 with
  six items, .87 to .92 with 12 and more than .99 with 24. Continuous items are not better than five categories.
- Skewed answers cost up to .30, weak loadings .13 to .15.
- With six items of two categories `scaled` finds more than `best_equal`, because it does not treat all scores equally
  there.

### One statistic per factor

Models `three12` and `three24` with ordinal or mixed items (nine designs). "Parts" are the three distances per factor,
corrected within the person by Benjamini-Hochberg:

<!-- readme_tables: parts -->

| Reference | Answers | Overall | Parts (BH) | Overall and parts (BH) | Difference (SE) |
|---|---|---|---|---|---|
| `chisq` | `one_factor` | .172 | .189 | .177 | +.005 (.001) |
| `chisq` | `random` | .512 | .381 | .420 | -.093 (.001) |
| `chisq` | `half` | .372 | .259 | .288 | -.084 (.001) |
| `pop` | `one_factor` | .320 | .372 | .359 | +.038 (.001) |
| `pop` | `random` | .772 | .683 | .721 | -.051 (.001) |
| `pop` | `half` | .600 | .514 | .541 | -.058 (.001) |
| `scaled` | `one_factor` | .310 | .325 | .318 | +.007 (.001) |
| `scaled` | `random` | .724 | .635 | .668 | -.056 (.001) |
| `scaled` | `half` | .542 | .453 | .479 | -.062 (.001) |
| `post` | `one_factor` | .305 | .340 | .327 | +.022 (.001) |
| `post` | `random` | .742 | .638 | .679 | -.062 (.001) |
| `post` | `half` | .563 | .464 | .494 | -.070 (.001) |
| `ctad` | `one_factor` | .339 | .348 | .339 | +.000 (.001) |
| `ctad` | `random` | .767 | .649 | .696 | -.071 (.001) |
| `ctad` | `half` | .589 | .473 | .509 | -.080 (.001) |

<!-- end parts -->

**No reference passes rule 3.** The parts together with the overall test find at most .04 more of the persons with
random answers on one factor (`pop`; `scaled` .01) instead of the .05 required, and .05 to .09 less of the others.
Because the rule has to be met in part 1 and in part 2, it is decided.

### Correction over persons

Samples of 1000 persons, 100 of whom answer at random:

<!-- readme_tables: corrected -->

| Reference | Correction | Found | Found, relative to none | Wrong among the flagged, mean (highest) | Samples with a wrong flag |
|---|---|---|---|---|---|
| `pop` | none | .740 | 1.000 | .389 (.555) | 1.000 |
| `pop` | Holm | .212 | .287 | .009 (.070) | .042 |
| `pop` | Benjamini-Hochberg | .423 | .572 | .050 (.079) | .709 |
| `scaled` | none | .697 | 1.000 | .409 (.576) | 1.000 |
| `scaled` | Holm | .163 | .234 | .041 (.339) | .052 |
| `scaled` | Benjamini-Hochberg | .344 | .493 | .068 (.287) | .584 |

<!-- end corrected -->

Share of them found, by type of items:

<!-- readme_tables: corrected_type -->

| Reference | Correction | `ord2` | `ord3` | `ord5` | `ord5s` | `mixed` |
|---|---|---|---|---|---|---|
| `pop` | none | .601 | .627 | .874 | .742 | .891 |
| `pop` | Holm | .035 | .068 | .429 | .180 | .304 |
| `pop` | Benjamini-Hochberg | .152 | .222 | .679 | .428 | .666 |
| `scaled` | none | .512 | .564 | .872 | .688 | .887 |
| `scaled` | Holm | .014 | .035 | .396 | .053 | .266 |
| `scaled` | Benjamini-Hochberg | .049 | .129 | .663 | .263 | .654 |

<!-- end corrected_type -->

- **No correction:** about 40% of the flagged persons are flagged wrongly.
- **Holm** does not pass rule 4: it finds .29 (`pop`) and .23 (`scaled`) of those found without a correction, less
  than half.
- **Benjamini-Hochberg** passes with `pop` (.050 of the flagged are wrong, the limit is .06), but not with `scaled`
  (.068). The mean is raised by eight designs with two, three or skewed categories, in which less than .05 of the
  persons with random answers are found after the correction (.109); in the 17 designs with more it is .049. In
  `one06_ord2` nobody is flagged.
- With `scaled`, "no correction" is therefore the only one left for ordinal items, whatever part 2 shows for
  continuous ones.

### How much `scaled` depends on the smoother

<!-- readme_tables: basis -->

| Reference | Level kept (of 26) | Mean largest deviation | Found, `random` | Found, `agree_rev` |
|---|---|---|---|---|
| `scaled_k5` | 24 | .016 | .697 | .612 |
| `scaled` | 25 | .016 | .697 | .615 |
| `scaled_k20` | 25 | .015 | .696 | .609 |

<!-- end basis -->

- The number of basis functions hardly matters. The same holds for natural splines in place of `mgcv`: in a separate
  simulation with other code (22 designs, 10,000 persons per group; not stored) the overall rates differed by at most
  .003, those of the six groups by at most .013, and the same designs kept the level.
- **Weak point: scores that few simulated persons have.** There the p-value of a person depends on the simulated
  sample. Over 20 samples of 20,000 (`one12_ord5`, `three12_ord5` and `three12_ord5s`, 4000 persons who follow the
  model; not stored), p-values between .02 and .10 have a standard deviation of .003 to .005 for the middle two
  thirds of the scores and of .010 to .019 for the outermost .5% at either end; with `pop` it is .002. A person who
  ticks the highest category of every item of `three12_ord5s` gets p-values from .03 to .57 (`pop`: .69 to .70).
- **Few patterns:** the `straight_rev` persons have only two patterns with two categories, and their p-values are
  close to .05. In `one12_ord2` .93 of them are flagged with k = 5, .98 with k = 10, .03 with k = 20, and none with
  the other splines.
- **Convergence:** all 440 fits of `scaled` for the overall distance converged. In 24 of the 800 fits for the parts
  `mgcv` warned that the algorithm did not converge (counted afterwards with the same simulated persons; not
  stored). In five of them the decision differed from that of `mgcv::gam()` for .002 to .007 of the persons, in
  five fits without a warning for .003 to .007. The code of part 2 has to record such warnings.

### Unusually small distances

Share of persons for whom at most .05 of the simulated distances (`chisq`: of the chi-square distribution) are as
small as their own:

<!-- readme_tables: small -->

| Persons | Designs | `chisq` | `pop` | `scaled` |
|---|---|---|---|---|
| follow the model | 26 | .008 | .047 | .048 |
| `moderate` | 21 | .398 | .700 | .685 |
| `middle` | 15 | .180 | .366 | .317 |
| `midpoint` | 21 | .011 | .052 | .042 |
| `straight` | 26 | .271 | .526 | .412 |
| `agree` | 26 | .005 | .071 | .037 |

<!-- end small -->

The lower tail would find a third to two thirds of the persons who avoid the ends of the scale, stay in its middle
or give the same answer to all items, hardly any of whom the test finds. No rule uses it.

### Continuous items

`chisq`, in brackets `best_equal`. The level is kept in all five designs:

<!-- readme_tables: cont -->

| Model | Follow the model | `random` | `half` | `extreme` | `agree_rev` | `random`, `lz` |
|---|---|---|---|---|---|---|
| `one06` | .050 | .703 (.759) | .490 (.597) | .463 (.651) | .729 (.952) | .701 |
| `one12` | .049 | .923 (.948) | .703 (.820) | .664 (.886) | .918 (.999) | .921 |
| `one24` | .051 | .996 (.998) | .903 (.968) | .818 (.990) | .993 (1.000) | .996 |
| `three12` | .051 | .857 (.911) | .667 (.792) | .618 (.886) | .930 (.999) | .857 |
| `three24` | .051 | .992 (.996) | .900 (.968) | .855 (.992) | .996 (1.000) | .992 |

<!-- end cont -->

### Checks of the results

- A separate simulation with other code (27 designs, 10,000 persons per group, for `post` and `ctad` 400; not
  stored) gave the same rates within the errors of simulation, apart from the persons with one answer to all items,
  or with this answer reversed in every second item, whose few patterns depend on the smoother. The counts for rule
  1 and the results of rules 3 and 4 were recalculated from the CSV files.
- Two designs were also computed on Windows, with mgcv 1.9-5 instead of 1.9-4 (two blocks of `three12_ord3`, and
  `one06_ord3`): the same persons were flagged.

### What follows for parts 2 to 4

By rule 1, `chisq`, `pop`, `scaled` and `ctad` go on. **The maintainer decided on 30 December 2026 that `post` goes
on as well.** It keeps the level in as many designs as `ctad`, the two err in opposite directions (`post` flags too
few persons with two categories, `ctad` too many with several factors), and both together cost about 48 hours with
one process instead of the 163 that the design had assumed for one.

## Changes of the plan after part 1

1. **`post` goes on besides `scaled` and `ctad`**, although rule 1 lets only two of them (decision of the
   maintainer, see above). It adds a competitor for `scaled` and does not favour it.
2. **`post` and `ctad` are computed in part 3 from the start**, and not only if `scaled` does not keep the level. They
   have become cheap, and rule 2 may choose one of them.
3. **The comparison of seeds in part 2 looks at the persons with the lowest and the highest scores separately**,
   because the p-values of `scaled` are least stable there. Few of the 1000 persons of a dataset have such a score
   and a p-value near .05, so that 20,000 more are drawn from the model. `post` and `ctad` are compared as well,
   with 500 and 2000 replicates.

The rules for the decisions were not changed.

## Results of parts 2 to 4

Parts 2 to 4 ran on 30 December 2026 on GitHub Actions (run 52807771191): 205 cells with 30,300 datasets, 58 hours
with one process, 1 hour and 49 minutes in all. The numbers come from the CSV files in `results_parts2to4/`, and
`readme_tables_2to4.R` writes the tables. Means are taken over cells. The standard error of an overall rate is at
most .001, that of a share found at most .008, and at the same level mostly at most .006 (highest .018).

- **Rule 2.** The reference is `scaled`. It keeps the level in all 30 ordinal and mixed cells, `ctad` in 25, `post`
  in 24, `pop` in 18 and `chisq` in none. No other one is within two cells of it, so that power does not enter.
- **Rule 3.** One statistic per factor is not added. This was decided in part 1.
- **Rule 4.** The default is no correction over persons, because with `scaled` nothing else passed in part 1.
- **Rule 5.** Fitting again is offered, and both versions pass. With 20 or 30% careless persons, the one with p <=
  .01 finds .19 more of them, the one with Benjamini-Hochberg .12 more.
- **Rule 6.** With missing answers the distance of lavaan over all items is used with `scaled`, and for continuous
  items the one over the answered items with `chisq`. Both keep the level in all eight cells.
- **Rule 7.** The help page has to warn if continuous items have heavy-tailed or skewed errors. Skewed ordinal items
  analysed as continuous need a message, or a reference of their own.
- **Rule 8.** If people differ in how much they prefer the ends of the scale, .10 to .14 of all persons are flagged.

**The maintainer followed all of these proposals on 30 December 2026** (`dev/decisions.md`): entries 70 and 72 (rule
2), 73 (rule 3), 74 (rule 4), 75 (rule 5), 76 (rule 6), 71 and 77 (rule 7). In addition the user can choose `pop`
instead of `scaled` if no answers are missing, and the function warns about all ordinal items that are analysed as
continuous, not only about skewed ones. What the function says about response styles (rule 8) is still open.

### Level with estimated parameters

In how many of the cells without deviating persons the level is kept. The power is the mean over the 57 ordinal and
mixed cells of 2b to 2d, at the same level.

<!-- readme_tables: rule2 -->

| Reference | `ord2` (4) | `ord3` (6) | `ord5` (12) | `ord5s` (4) | `mixed` (4) | All (30) | Near a limit | Mean largest deviation | Found at the same level | Seconds per dataset |
|---|---|---|---|---|---|---|---|---|---|---|
| `chisq` | 0 | 0 | 0 | 0 | 0 | 0 | 0 | .044 | .607 | .0 |
| `pop` | 0 | 2 | 12 | 0 | 4 | 18 | 1 | .037 | .607 | .2 |
| `scaled` | 4 | 6 | 12 | 4 | 4 | 30 | 0 | .012 | .578 | 1.1 |
| `post` | 0 | 4 | 12 | 4 | 4 | 24 | 4 | .029 | .598 | 2.9 |
| `ctad` | 2 | 4 | 11 | 4 | 4 | 25 | 3 | .021 | .592 | 2.6 |

<!-- end rule2 -->

- **Estimating the parameters hardly matters**, not even with N = 300: the overall rates of `chisq`, `pop` and
  `scaled` differ from those of part 1 by at most .003, on average by less than .001.
- **`scaled`** flags .050 to .052 overall, .041 to .062 in the groups that count and .019 to .069 beyond them. The
  only design in which it failed in part 1, six items with two categories, is not among the 30 cells.
- **The others** err as in part 1. `pop` is right on average (.049 to .052), but flags .011 to .075 in the single
  groups. `post` flags too few persons with two or three categories (.039 to .046), `ctad` too many with three
  factors (.051 to .066).

Mean rate by group of true factor values, beyond the 95% quantile of their squared distance (several factors only),
and by the estimated score:

<!-- readme_tables: groups2 -->

| Items | Reference | Overall | below -2 | -2 to -1 | -1 to 0 | 0 to 1 | 1 to 2 | above 2 | Distance above 95% | Score below -2 | Score above 2 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `cont` | `chisq` | .050 | .050 | .049 | .050 | .051 | .048 | .047 | .049 | .050 | .045 |
| ordinal, mixed | `chisq` | .016 | .006 | .012 | .017 | .019 | .014 | .008 | .009 | .005 | .006 |
| ordinal, mixed | `pop` | .050 | .014 | .032 | .055 | .061 | .041 | .020 | .023 | .010 | .014 |
| ordinal, mixed | `scaled` | .050 | .051 | .053 | .049 | .050 | .052 | .053 | .046 | .043 | .046 |
| ordinal, mixed | `post` | .047 | .023 | .038 | .050 | .053 | .041 | .027 | .029 | .018 | .021 |
| ordinal, mixed | `ctad` | .054 | .033 | .047 | .057 | .058 | .050 | .037 | .042 | .026 | .031 |

<!-- end groups2 -->

With `pop` a person with a very low or high *score* is flagged with a probability of only .010 to .014, with
`scaled` of .043 to .046.

### Power with estimated parameters

Share found at the same level, in brackets with the p-values as they are. N = 1000, 10% deviating persons, means
over `one12` and `three12` (`one_factor`: `three12`). The five columns on the right are about `ord3` and `ord5`:

<!-- readme_tables: kinds2 -->

| Answers | `cont`, `chisq` | `chisq` | `pop` | `scaled` | `post` | `ctad` |
|---|---|---|---|---|---|---|
| `random` | .882 (.775) | .706 (.405) | .706 (.619) | .663 (.577) | .693 (.596) | .685 (.615) |
| `half` | .641 (.539) | .492 (.239) | .491 (.418) | .452 (.382) | .479 (.395) | .468 (.417) |
| `one_factor` | .325 (.277) | .251 (.106) | .252 (.219) | .246 (.213) | .252 (.211) | .253 (.244) |
| `midpoint` | .315 (.266) | .254 (.096) | .254 (.222) | .206 (.181) | .236 (.199) | .221 (.207) |
| `reversed` | .602 (.507) | .595 (.268) | .595 (.508) | .525 (.442) | .573 (.476) | .553 (.489) |
| `straight_rev` | .458 (.408) | .558 (.537) | .559 (.537) | .542 (.537) | .549 (.537) | .545 (.537) |
| `extreme` | .642 (.548) | .444 (.241) | .443 (.387) | .483 (.427) | .465 (.399) | .478 (.436) |
| `agree_rev` | .788 (.665) | .488 (.215) | .488 (.419) | .444 (.378) | .475 (.394) | .462 (.414) |

<!-- end kinds2 -->

- **Equal treatment costs power if there are few or skewed categories.** At the same level, `scaled` finds .12 less
  than `pop` of the persons who answer at random with two categories, .08 less with three or with five skewed ones,
  and less than .01 less with five symmetric ones or mixed items.
- Of the persons who prefer the ends of the scale, `scaled` finds .06 more with five categories and .02 more with
  three.

By share of deviating persons:

<!-- readme_tables: shares -->

| Model | Answers | Share | `cont`, `chisq`: wrongly flagged | `cont`, `chisq`: found | `cont`, `chisq`: found at the same level | `ord5`, `scaled`: wrongly flagged | `ord5`, `scaled`: found | `ord5`, `scaled`: found at the same level |
|---|---|---|---|---|---|---|---|---|
| `one12` | nobody | 0% | .050 |  |  | .051 |  |  |
| `one12` | `random` | 5% | .025 | .885 | .922 | .027 | .890 | .929 |
| `one12` | `random` | 10% | .013 | .820 | .917 | .015 | .830 | .919 |
| `one12` | `random` | 20% | .004 | .682 | .908 | .005 | .693 | .901 |
| `one12` | `random` | 30% | .001 | .518 | .895 | .002 | .546 | .881 |
| `one12` | `half` | 5% | .033 | .640 | .691 | .036 | .619 | .667 |
| `one12` | `half` | 10% | .024 | .551 | .654 | .027 | .537 | .636 |
| `one12` | `half` | 20% | .015 | .402 | .583 | .018 | .402 | .574 |
| `one12` | `half` | 30% | .010 | .279 | .507 | .013 | .295 | .510 |
| `three12` | nobody | 0% | .050 |  |  | .050 |  |  |
| `three12` | `random` | 5% | .027 | .801 | .856 | .027 | .828 | .872 |
| `three12` | `random` | 10% | .015 | .729 | .846 | .015 | .761 | .864 |
| `three12` | `random` | 20% | .005 | .589 | .829 | .005 | .625 | .841 |
| `three12` | `random` | 30% | .002 | .441 | .813 | .002 | .488 | .818 |
| `three12` | `half` | 5% | .034 | .604 | .652 | .035 | .585 | .630 |
| `three12` | `half` | 10% | .024 | .528 | .627 | .026 | .516 | .607 |
| `three12` | `half` | 20% | .013 | .404 | .588 | .015 | .396 | .570 |
| `three12` | `half` | 30% | .009 | .296 | .539 | .011 | .298 | .526 |

<!-- end shares -->

**Careless persons hide themselves.** The more there are, the more the estimates are those of a mixture. With 30%
random answers, only .002 of the other persons are flagged, and .49 to .55 of the careless ones instead of .83 to
.89 with 5%. At the same level the test would still find .82 to .88. The order of the persons is thus still right,
but the p-values are too large. This is the reason for fitting again.

### Statistics per factor in part 2

`three12`, N = 1000, 10% deviating persons. Share found with the p-values as they are, in brackets wrongly flagged.
`parts`: the three distances per factor, `all`: these and the overall one, corrected within the person:

<!-- readme_tables: factors2 -->

| Items | Reference | Answers | `overall` | `parts_bh` | `parts_holm` | `all_bh` | `all_holm` |
|---|---|---|---|---|---|---|---|
| `cont` | `chisq` | `one_factor` | .277 (.035) | .296 (.039) | .292 (.039) | .280 (.033) | .267 (.030) |
| `cont` | `chisq` | `random` | .729 (.015) | .629 (.018) | .614 (.018) | .661 (.015) | .635 (.013) |
| `cont` | `chisq` | `half` | .528 (.024) | .445 (.027) | .433 (.027) | .462 (.023) | .436 (.021) |
| `ord3` | `scaled` | `one_factor` | .139 (.043) | .126 (.045) | .123 (.044) | .123 (.040) | .113 (.038) |
| `ord3` | `scaled` | `random` | .348 (.030) | .283 (.036) | .270 (.035) | .301 (.031) | .276 (.029) |
| `ord3` | `scaled` | `half` | .238 (.037) | .195 (.042) | .188 (.041) | .199 (.036) | .184 (.034) |
| `ord5` | `scaled` | `one_factor` | .286 (.036) | .315 (.039) | .313 (.039) | .303 (.034) | .292 (.032) |
| `ord5` | `scaled` | `random` | .761 (.015) | .658 (.021) | .642 (.020) | .695 (.017) | .675 (.016) |
| `ord5` | `scaled` | `half` | .516 (.026) | .416 (.031) | .404 (.030) | .444 (.026) | .422 (.024) |

<!-- end factors2 -->

As in part 1, the parts bring little even for the kind they are made for: the overall test and the parts together
(`all_bh`) find .02 more of the `one_factor` persons with five categories, as many with continuous items, .02 less
with three categories, and .04 to .07 less of the others.

### Correction over persons in part 2

Means over the cells of 2b to 2d, with 5 to 30% deviating persons:

<!-- readme_tables: corrections2 -->

| Items | Reference | None: found | None: wrong among the flagged | Holm: found | Holm: wrong among the flagged | Holm: datasets with a wrong flag | BH: found | BH: wrong among the flagged |
|---|---|---|---|---|---|---|---|---|
| `cont` | `chisq` | .570 | .236 | .099 | .002 | .004 | .215 | .011 |
| ordinal, mixed | `chisq` | .366 | .165 | .024 | .000 | .000 | .066 | .000 |
| ordinal, mixed | `pop` | .518 | .320 | .074 | .068 | .008 | .191 | .080 |
| ordinal, mixed | `scaled` | .491 | .345 | .058 | .081 | .009 | .168 | .089 |
| ordinal, mixed | `post` | .501 | .317 | .000 |  | .000 | .087 | .005 |
| ordinal, mixed | `ctad` | .520 | .345 | .000 |  | .000 | .094 | .005 |

<!-- end corrections2 -->

- **No correction:** on average .24 of the flagged persons are flagged wrongly with continuous items and .34 with
  `scaled`. This depends on how many careless persons there are: with five categories it is .45 with 5% of them
  (`random` and `half`), .23 with 10% and .05 with 30%.
- **Holm** finds .17 of the persons found without a correction with continuous items and .12 with `scaled`.
- **Benjamini-Hochberg** passes for continuous items (.011 of the flagged are wrong, the limit is .06). With
  `scaled` the mean of .089 comes from the cells in which it finds less than .05 of the deviating persons, so that
  a few wrong flags weigh heavily. In the 29 cells with more, at most .040 of the flagged are wrong. Rule 4 judges
  ordinal items by part 1, though, where `scaled` had .068.
- **`post` and `ctad`:** with 500 replicates no p-value is below .002, so that Holm's correction never finds anybody.

### Fitting again

Three numbers per column: the first fit, fitting again without the persons with p <= .01, and without those flagged
after Benjamini-Hochberg. Means over `one12` and `three12`, N = 1000. The bias is the mean error of the loadings.
Continuous items, `chisq`:

<!-- readme_tables: refit_cont -->

| Answers | Share | Wrongly flagged | Found | Bias of the loadings | Refits |
|---|---|---|---|---|---|
| nobody | 0% | .050 / .055 / .050 |  | -.001 / +.000 / -.001 | 1.0 / .0 |
| `random` | 5% | .026 / .048 / .040 | .843 / .890 / .878 | -.018 / -.003 / -.008 | 1.3 / 1.0 |
| `random` | 10% | .014 / .045 / .037 | .775 / .882 / .865 | -.036 / -.006 / -.012 | 2.0 / 2.0 |
| `random` | 20% | .004 / .035 / .029 | .635 / .858 / .836 | -.072 / -.015 / -.022 | 3.1 / 3.9 |
| `random` | 30% | .001 / .022 / .015 | .479 / .806 / .699 | -.110 / -.033 / -.060 | 4.7 / 5.1 |
| `half` | 5% | .033 / .046 / .038 | .622 / .674 / .643 | -.015 / -.007 / -.012 | 1.0 / 1.0 |
| `half` | 10% | .024 / .041 / .029 | .539 / .641 / .578 | -.029 / -.014 / -.024 | 1.7 / 1.0 |
| `half` | 20% | .014 / .027 / .016 | .403 / .545 / .434 | -.059 / -.036 / -.054 | 2.2 / 1.0 |
| `half` | 30% | .010 / .016 / .010 | .288 / .402 / .298 | -.090 / -.069 / -.088 | 2.2 / .8 |
| `extreme` | 10% | .023 / .042 / .031 | .548 / .622 / .584 | +.013 / +.022 / +.018 | 1.5 / 1.1 |
| `agree_rev` | 10% | .020 / .044 / .028 | .665 / .885 / .772 | -.020 / -.003 / -.013 | 2.5 / 1.7 |

<!-- end refit_cont -->

`ord5`, `scaled`:

<!-- readme_tables: refit_ordinal -->

| Answers | Share | Wrongly flagged | Found | Bias of the loadings | Refits |
|---|---|---|---|---|---|
| nobody | 0% | .050 / .055 / .051 |  | -.001 / +.003 / -.001 | 1.0 / .1 |
| `random` | 5% | .027 / .050 / .041 | .859 / .904 / .891 | -.032 / -.002 / -.011 | 1.3 / 1.1 |
| `random` | 10% | .015 / .047 / .039 | .796 / .896 / .882 | -.060 / -.006 / -.016 | 2.0 / 2.0 |
| `random` | 20% | .005 / .037 / .032 | .659 / .875 / .862 | -.114 / -.019 / -.027 | 3.0 / 3.8 |
| `random` | 30% | .002 / .025 / .024 | .517 / .837 / .814 | -.166 / -.042 / -.051 | 4.5 / 6.3 |
| `half` | 5% | .036 / .047 / .039 | .602 / .654 / .620 | -.021 / -.007 / -.017 | 1.0 / .9 |
| `half` | 10% | .026 / .041 / .030 | .527 / .621 / .556 | -.041 / -.017 / -.035 | 1.6 / 1.0 |
| `half` | 20% | .017 / .028 / .018 | .399 / .523 / .420 | -.079 / -.047 / -.074 | 2.1 / .9 |
| `half` | 30% | .012 / .018 / .012 | .296 / .389 / .305 | -.115 / -.088 / -.112 | 1.9 / .7 |
| `extreme` | 10% | .025 / .045 / .033 | .647 / .709 / .675 | -.005 / +.012 / +.003 | 1.6 / 1.1 |
| `agree_rev` | 10% | .030 / .041 / .031 | .540 / .682 / .553 | -.034 / -.013 / -.032 | 1.8 / .6 |

<!-- end refit_ordinal -->

- **It undoes much of the hiding.** With 30% random answers .81 to .84 of the careless persons are found instead of
  .48 to .52, while less than .03 of the others are flagged.
- **It costs little if nobody deviates:** .055 instead of .050 are flagged with p <= .01, .050 to .051 with
  Benjamini-Hochberg. The highest rate of all 44 cells is .055 (limit .075).
- **p <= .01 is the better version here:** it finds more in every row.
- **Bias, careless persons:** the mean absolute bias of the loadings falls from .066 to .026 (p <= .01) and .039
  (Benjamini-Hochberg).
- **Bias, styles:** it falls from .018 to .013 and .016. With `extreme`, however, the loadings become too large
  (`cont`: .022 instead of .013; `ord5`: .012 instead of -.005).
- **Carelessness on half of the items** remains a problem. With 30% of such persons .39 to .40 are found, and the
  loadings are still .07 to .09 too low.
- The model is fitted again one to six times on average. All but 4% of the datasets of one cell (continuous items,
  30% random answers, Benjamini-Hochberg) settle within ten rounds.

### Missing answers

MCAR: 15 or 30% missing completely at random, MAR: depending on item 1. Rates by number of missing answers with
MCAR and without deviating persons, power with 10% `random`:

<!-- readme_tables: missing2 -->

| Items | Reference | Distance | MCAR: level kept (of 8) | Near a limit | Mean largest deviation | 0 missing | 1-2 missing | 3 or more missing | MAR: level kept (of 4) | MCAR: found at the same level (as they are) | MAR: found at the same level (as they are) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `cont` | `chisq` | `answered` | 8 | 0 | .007 | .048 | .050 | .049 | 4 | .775 (.659) | .759 (.640) |
| `ord5` | `chisq` | `all` | 0 | 0 | .047 | .025 | .017 | .010 | 0 | .795 (.520) | .781 (.504) |
| `ord5` | `chisq` | `answered` | 0 | 0 | .043 | .025 | .023 | .025 | 0 | .793 (.593) | .777 (.572) |
| `ord5` | `pop` | `all` | 4 | 4 | .034 | .073 | .061 | .042 | 0 | .795 (.690) | .780 (.670) |
| `ord5` | `pop` | `answered` | 0 | 0 | .117 | .167 | .082 | .022 | 0 | .743 (.641) | .717 (.625) |
| `ord5` | `scaled` | `all` | 8 | 2 | .013 | .040 | .047 | .054 | 4 | .792 (.688) | .777 (.661) |
| `ord5` | `scaled` | `answered` | 8 | 0 | .013 | .051 | .051 | .051 | 1 | .787 (.682) | .771 (.659) |
| `ord5` | `post` | `all` | 8 | 0 | .020 | .051 | .050 | .049 | 1 | .795 (.688) | .781 (.665) |
| `ord5` | `post` | `answered` | 8 | 0 | .021 | .051 | .050 | .049 | 1 | .790 (.683) | .776 (.661) |
| `ord5` | `ctad` | `all` | 8 | 0 | .010 | .056 | .055 | .052 | 0 | .791 (.697) | .776 (.673) |
| `ord5` | `ctad` | `answered` | 8 | 0 | .010 | .056 | .056 | .055 | 0 | .790 (.701) | .775 (.679) |

<!-- end missing2 -->

- **`scaled` keeps the level with both distances** in the eight MCAR cells. Over all items it does so in the four
  MAR cells, too, over the answered ones in one of them.
- With the distance over all items, persons with many missing answers are flagged slightly more often than those
  without any (.054 and .040), with the one over the answered items equally often. The two cells near a limit have
  three factors and 30% missing, where only 1.4% of the persons have no missing answer; .028 and .032 of these are
  flagged.
- **`pop` does not work with missing answers**, because it compares persons with different numbers of answers. It
  flags persons without missing answers .073 (all items) or .167 (answered items) of the time.
- With MAR, persons without missing answers are flagged more often with every reference, also with `chisq` and
  continuous items (.064 to .068). This is a property of the design: persons with a low answer to item 1 have few
  missing answers and larger distances. With known parameters, a separate simulation gives .065 as well (not
  stored).

### Wrong assumptions

`!`: more than .075 wrongly flagged, `!!`: more than .10 for ordinal items analysed as continuous.

<!-- readme_tables: violations -->

| Violation | Items | Model | `chisq` | `pop` | `scaled` | `post` | `ctad` |
|---|---|---|---|---|---|---|---|
| `t5` | `cont` | `one12` | .094! |  |  |  |  |
| `t5` | `cont` | `three12` | .087! |  |  |  |  |
| `skew_errors` | `cont` | `one12` | .104! |  |  |  |  |
| `skew_errors` | `cont` | `three12` | .094! |  |  |  |  |
| `skew_factors` | `cont` | `one12` | .050 |  |  |  |  |
| `skew_factors` | `cont` | `three12` | .050 |  |  |  |  |
| `skew_factors` | `ord5` | `one12` | .025 | .055 | .052 | .052 | .054 |
| `skew_factors` | `ord5` | `three12` | .025 | .052 | .052 | .051 | .059 |
| `wrong_model` | `cont` | `one12` | .053 |  |  |  |  |
| `wrong_model` | `cont` | `three12` | .052 |  |  |  |  |
| `wrong_model` | `ord5` | `one12` | .025 | .054 | .055 | .053 | .056 |
| `wrong_model` | `ord5` | `three12` | .027 | .055 | .055 | .054 | .062 |
| `ord5_as_cont` | `cont` | `one12` | .047 |  |  |  |  |
| `ord5_as_cont` | `cont` | `three12` | .044 |  |  |  |  |
| `ord5s_as_cont` | `cont` | `one12` | .114!! |  |  |  |  |
| `ord5s_as_cont` | `cont` | `three12` | .085! |  |  |  |  |

<!-- end violations -->

- **Continuous items need normal errors.** With heavy tails .09 are flagged, with skewed errors .09 to .10; .04 to .05
  have p <= .01. With skewed errors the rate is about the same for all factor values, but not for all estimated
  scores: .03 to .04 below -2 and .21 to .23 above 2.
- **Skewed factors and a slightly wrong model hardly matter:** .050 to .055 with `chisq` for continuous items and
  `scaled` for ordinal ones. With skewed factors, however, `scaled` flags .07 of the persons between -2 and -1, and
  .03 to .04 of those between 1 and 2.
- **Ordinal items analysed as continuous are treated very unequally**, even if the overall rate is right. With
  symmetric answers (.044 to .047 overall) hardly any persons beyond 2 SD are flagged (.001 to .018). With skewed
  ones (.085 to .114) it is at most .01 of the persons below -1 and .20 to .30 of those above 1.

### Response styles in all people

Share flagged by the strength of the style, in standard deviations of the style:

<!-- readme_tables: styles2 -->

| Style | Items | Model | Reference | Overall | below -1.5 | -1.5 to -.5 | -.5 to .5 | .5 to 1.5 | above 1.5 |
|---|---|---|---|---|---|---|---|---|---|
| `all_extreme` | `cont` | `one12` | `chisq` | .116 | .000 | .005 | .059 | .245 | .511 |
| `all_extreme` | `cont` | `three12` | `chisq` | .102 | .000 | .005 | .052 | .212 | .446 |
| `all_extreme` | `ord5` | `one12` | `scaled` | .140 | .000 | .001 | .048 | .316 | .682 |
| `all_extreme` | `ord5` | `three12` | `scaled` | .127 | .000 | .001 | .045 | .280 | .628 |
| `all_agree_rev` | `cont` | `one12` | `chisq` | .054 | .136 | .047 | .033 | .049 | .137 |
| `all_agree_rev` | `cont` | `three12` | `chisq` | .053 | .130 | .048 | .031 | .050 | .135 |
| `all_agree_rev` | `ord5` | `one12` | `scaled` | .053 | .112 | .048 | .037 | .050 | .118 |
| `all_agree_rev` | `ord5` | `three12` | `scaled` | .054 | .114 | .050 | .036 | .049 | .120 |

<!-- end styles2 -->

- **Preference for the ends:** .10 to .14 are flagged, and .45 to .68 of the persons whose style is more than 1.5
  SD above the mean. Persons who avoid the ends are hardly ever flagged (at most .005).
- **Agreement, if every second item is worded negatively:** .053 to .054 are flagged overall, .11 to .14 at both ends.

### Unusually small distances in part 2

Share of persons for whom at most .05 of the simulated distances are as small as their own:

<!-- readme_tables: small2 -->

| Items | Reference | Follow the model | `random` | `half` | `one_factor` | `midpoint` | `reversed` | `straight_rev` | `extreme` | `agree_rev` |
|---|---|---|---|---|---|---|---|---|---|---|
| `cont` | `chisq` | .050 | .000 | .002 | .012 | .012 | .004 | .149 | .009 | .000 |
| ordinal, mixed | `chisq` | .010 | .000 | .000 | .002 | .004 | .001 | .263 | .000 | .000 |
| ordinal, mixed | `pop` | .048 | .003 | .007 | .019 | .035 | .006 | .263 | .003 | .002 |
| ordinal, mixed | `scaled` | .049 | .004 | .008 | .021 | .036 | .006 | .263 | .003 | .002 |
| ordinal, mixed | `post` | .043 | .003 | .007 | .018 | .034 | .006 | .263 | .002 | .002 |
| ordinal, mixed | `ctad` | .044 | .003 | .006 | .016 | .033 | .006 | .263 | .003 | .002 |

<!-- end small2 -->

The kinds that have small distances (`moderate`, `straight` and `middle` in part 1) are not in part 2. Of the
others only `straight_rev` stands out.

### Number of simulated persons and seeds

Two datasets with 1000 persons, 10% of them `random`, tested with 100 seeds (`post`, `ctad` and the distance of
lavaan: 20). SD of p: standard deviation over the seeds for p-values around .05 (.02 to .10), for 20,000 additional
persons who follow the model and for the 2.5% of them with the lowest and the highest scores (one number: for the
1000 persons of the dataset). Other decision: probability that two seeds decide differently about a person, without
a correction, with Holm and with Benjamini-Hochberg:

<!-- readme_tables: seeds -->

| Reference | Distance | Size | `one12`: SD of p (all / lowest / highest scores) | `one12`: other decision (none / Holm / BH) | `three12`: SD of p (all / lowest / highest scores) | `three12`: other decision (none / Holm / BH) |
|---|---|---|---|---|---|---|
| `pop` | exact | 2,000 | .0056 / .0059 / .0055 | .0031 / .0000 / .0053 | .0051 / .0053 / .0052 | .0055 / .0000 / .0082 |
| `pop` | exact | 5,000 | .0033 / .0035 / .0032 | .0022 / .0000 / .0034 | .0036 / .0038 / .0037 | .0042 / .0000 / .0055 |
| `pop` | exact | 10,000 | .0023 / .0024 / .0023 | .0018 / .0000 / .0021 | .0024 / .0025 / .0024 | .0034 / .0000 / .0036 |
| `pop` | exact | 20,000 | .0017 / .0018 / .0017 | .0015 / .0064 / .0015 | .0015 / .0016 / .0016 | .0024 / .0060 / .0031 |
| `pop` | exact | 100,000 | .0007 / .0007 / .0007 | .0012 / .0029 / .0007 | .0008 / .0008 / .0008 | .0013 / .0030 / .0012 |
| `pop` | lavaan | 2,000 | .0048 | .0027 / .0000 / .0053 | .0048 | .0050 / .0000 / .0087 |
| `scaled` | exact | 2,000 | .0095 / .0255 / .0265 | .0039 / .0000 / .0072 | .0127 / .0249 / .0234 | .0093 / .0000 / .0085 |
| `scaled` | exact | 5,000 | .0064 / .0154 / .0167 | .0023 / .0000 / .0047 | .0095 / .0168 / .0194 | .0064 / .0000 / .0052 |
| `scaled` | exact | 10,000 | .0046 / .0102 / .0115 | .0015 / .0000 / .0022 | .0068 / .0118 / .0123 | .0049 / .0000 / .0029 |
| `scaled` | exact | 20,000 | .0036 / .0116 / .0098 | .0011 / .0038 / .0012 | .0051 / .0089 / .0102 | .0035 / .0067 / .0021 |
| `scaled` | exact | 100,000 | .0017 / .0053 / .0044 | .0001 / .0021 / .0001 | .0028 / .0052 / .0060 | .0016 / .0037 / .0011 |
| `scaled` | lavaan | 2,000 | .0123 | .0034 / .0000 / .0030 | .0133 | .0090 / .0000 / .0071 |
| `post` | exact | 500 | .0096 | .0046 / .0000 / .0238 | .0103 | .0084 / .0000 / .0000 |
| `post` | exact | 2,000 | .0052 | .0023 / .0000 / .0056 | .0052 | .0050 / .0000 / .0058 |
| `ctad` | exact | 500 | .0102 | .0055 / .0000 / .0236 | .0100 | .0087 / .0000 / .0000 |
| `ctad` | exact | 2,000 | .0054 | .0023 / .0000 / .0055 | .0049 | .0048 / .0000 / .0062 |

<!-- end seeds -->

- **With 20,000 simulated persons**, as in the study, p-values around .05 have an SD of .002 with `pop` and of .004
  to .005 with `scaled`, which is .009 to .012 at the lowest and highest scores. Two seeds decide differently about
  .1 to .3% of the persons of the dataset, and about .3 to .5% of the 20,000 others.
- **100,000** halve this (.002 to .003 and .004 to .006) and take 2 to 3 seconds.
- Holm's correction cannot find anybody among 1000 persons with fewer than 20,000.
- 500 replicates (`post`, `ctad`) give an SD of .010, 2000 of .005.
- **The distance of lavaan** is as good as the exact one with equally many simulated persons, but takes 25 seconds
  for 2000 of them instead of .2 to .5.

### Datasets that were not analysed

40 of the 30,300 datasets, all with N = 300 and none because of an error in the analysis:

<!-- readme_tables: lost -->

| Cell | Planned | Analysed | Missing category | Improper solution |
|---|---|---|---|---|
| `p2_one24_ord5_N300_none` | 300 | 299 | 1 | 0 |
| `p2_three12_ord3_N300_none` | 300 | 299 | 0 | 1 |
| `p2_three12_ord2_N300_none` | 300 | 292 | 0 | 8 |
| `p2_one12_ord5s_N300_none` | 300 | 294 | 6 | 0 |
| `p2_three12_ord5s_N300_none` | 300 | 289 | 11 | 0 |
| `p3_three12_cont_N300_none_mcar30` | 300 | 299 | 0 | 1 |
| `p3_three12_ord5_N300_none_mcar30` | 300 | 297 | 0 | 3 |
| `p3_three12_ord5_N300_none_mar` | 300 | 298 | 1 | 1 |
| `p3_three12_cont_N300_random10_mcar30` | 300 | 299 | 0 | 1 |
| `p3_three12_ord5_N300_random10_mcar30` | 300 | 297 | 0 | 3 |
| `p3_three12_ord5_N300_random10_mar` | 300 | 297 | 0 | 3 |

<!-- end lost -->

The two additive models of `scaled` gave a warning in 4 of 22,651 analyses, those for the parts per factor in 3%.

### Checks of parts 2 to 4

- All tables and rules were calculated again from the chunks with separate code: same numbers.
- The first four datasets of every cell were also computed on Windows, with mgcv 1.9-5 instead of 1.9-4: all 6.7
  million decisions at .05 are the same.
- A program in another language, with its own data, distance and references, gave the same rates within the errors
  of simulation in the nine cells that were tried, and the same p-values for the same persons in six datasets (not
  stored).
- `chisq` flags .049 to .051 of the persons with continuous items, as it must.

## What the study will not show

The study of the finished function, `../person-fit-function/`, covers some models of the first point, two groups, and the
calculation of the package (last point).

- **Models** with cross-loadings, correlated errors, second-order factors, covariates, or a factor for agreement in
  the fitted model. The last one is a remedy if some items are worded negatively (Maydeu-Olivares & Coffman, 2006,
  p. 349). The distance of lavaan covers them, the exact calculation does not.
- **Several groups.** The reference is simulated for every group with its own parameters, so that nothing new is
  expected; the tests of the package have to check it.
- **Real careless answers**, which are harder to find than simulated ones (Niessen et al., 2016, p. 8), and persons
  who combine several kinds of carelessness or styles.
- **Why a person is flagged.** The test does not tell carelessness from a style. Ferrando & Lorenzo-Seva (2016, p.
  475) suggest a second step, the regression of the answers on their expected values, whose slope is flat for
  random and steep for extreme answers. Whether the function offers it is an open question (`dev/decisions.md`).
- **Answers missing depending on the unobserved answer itself.**
- **Which calculation the package will use.** With the distance of lavaan, the 20,000 simulated persons of `scaled`
  take 2 to 3 minutes for 12 items ([log 4]; `results_seeds/seeds.csv`: 25 seconds for 2000 simulated and 1000
  observed ones). The exact calculation takes up to a second, but it is code of our own that has to be maintained,
  and it covers only uncorrelated errors and items on one factor each.
