# Item fit: what the literature says for `item_fit()`

Which statistic finds an item that does not follow a fitted lavaan model, with which reference, and which one suits which
situation? The answer rests on 56 works (31 core, 25 context) and on our own simulation studies. Files and citations of the works
are in `dev/sources.md`, section D4, the decisions about `item_fit()` in `dev/decisions.md`, entries 44 to 46 and 64 and "Open
questions". "Our study" is [`item-fit-statistics`](../simulations/item-fit-statistics/README.md); the other own studies are named.

**How far this is checked.** The works were read by subagents by the protocol in [README.md](README.md), one of them (Rayner et
al., 2009) only in part. They copied 6,131 numbers from the tables, each of them twice and independently, without a difference;
5,139 of them were compared with the pages of the PDFs, without an error. The errors of the readers were in sentences, for example
a wrong range or a comparison turned round. Those that were found are corrected. Every claim about a work in this part was
compared with its PDF, and every breakdown says in its last line what was compared. "(inference)" marks conclusions that no work
states.

**State.** The literature is worked through. On 2027-01-01 the maintainer chose two candidates, `max20` and `chi_post`, which a
second [simulation study](../simulations/item-fit-confirm/README.md) has compared with the present test. Both find more, and their
p-values need no second fit; an adjustment for a skewed factor did not pass. On 2027-01-02 the maintainer chose `chi_post` as the
default and `max20` on request (`dev/decisions.md`, entry 105). Since the same day they are the tests `"sum"` and `"max"` of `item_fit()`
(entry 108), which a [third study](../simulations/item-fit-function/README.md) has checked. "Present test" below means the earlier one with Q1.

## In short

1. **Statistics from the posterior distribution of the factor find the most.** They spread every person over the factor by the
   posterior distribution instead of using one estimated score. In the seven works that compare `X2*`, `RMSD` or `Wald` with
   `S-X2` and in which both keep their level, they have more power in 254 of 291 pairs of conditions, the same in 27 and less in
   10; an eighth work finds no gain with 10 items (Chon et al., 2010). In our study they find the misfitting item in .59 to .69 of
   the datasets and the present test in .34, at the same level. The highest rate, that of `max20`, was too optimistic (see
   "Shortlist"). In the second study, with smaller misfits, it is .24 for `chi_post`, .22 for `max20` and .14 for the present test.
2. **The p-value has to allow for the parameters being estimated from the same data.** Datasets that are simulated from the fitted
   model and fitted again do this, and this reference kept the level of every statistic it was used with. Without the second fit
   most tests are far too strict. References without simulation exist, but only for maximum likelihood and for items with
   categories. A shortcut that saves the second fit (Robins et al., 2000) is tried for items by none of these works. In our second
   study it keeps the level in all 32 situations, finds at least as much as the second fit and takes seconds.
3. **One test, one size and one plot are enough.** The best candidates are close to each other and rest on the same residuals, so
   a second test would mostly repeat the first and tempt users to pick the result they like.
4. **Two things break every test in short scales:** a factor that is not normal, and other items that misfit. A flag is relative
   to the model and to the other items.
5. **The literature does not cover the models of our users.** No work tests a single continuous item, none uses WLSMV, and none
   studies a test from the posterior distribution with estimated parameters and fewer than 8 items. For these models only our own
   studies speak.

## What to use when

Basis: L+ = several works, L = one or two works, O = our studies, i = inference. Numbers without a source are means over the
designs of our study, in the order present test / `chi_post` / `max20`, at the exact level of .05. Those of `max20` are too
favourable for ordinal items (see "Shortlist", "After the pilot").

| Situation | What is known | What follows | Basis |
|---|---|---|---|
| **Default, any type of item** | Posterior statistics are ahead of sum scores, plausible values and estimated scores; in the literature only a reference with a second fit keeps the level of all of them | A statistic from the posterior distribution with the fast reference of our second study or with refitted datasets, its size and a plot with a band | L+, O |
| **N up to 300** | Weak power with every statistic. 10 items, N = 250: at most .23 for the best statistic when one of ten items misfits (Sueiro & Abad, 2011). Strong forms are an exception: a curve that is not monotone is found in .38 to .69 even with 5 items (Ranger & Kuhn, 2012). Our study, N = 300: .22 / .46 / .55; second study, N = 200 and misfits of .05 / .10 / .15 SD: .06 / .12 / .21 with `chi_post` | "Not significant" says little. Look at the plot and the size | L+, O |
| **N from 500 to 1,000** | 10 items, one badly misfitting item: `X2*` .80 to 1.00, `S-X2` .25 to .95 (Chalmers & Ng, 2017) | The range where a test is most useful | L+, O |
| **3 to 5 items per factor** | Only tests without the posterior distribution were studied with 5 items, none with 3 or 4. Our study with 4 items: .17 / .46 / .58. With three factors of 3 items the present test finds .05 to .63 | The gain over the present test is largest here, and so is the influence of one bad item on the others | L, O |
| **6 to 12 items per factor** | Best studied range. Our study: .30 / .58 / .70 with 6 items, .54 / .75 / .79 with 12 | The default | L+, O |
| **More than 12 items** | The advantage over `S-X2` grows. `Wald` keeps its level without simulation from 10 binary items on | The default; `Wald` could later save computing time for ML and binary items | L+ |
| **Two categories** | Most works. Misfit at the ends (guessing, an upper limit) is hardly visible. Our study, answers 80 to 20%: .03 / .31 / .47 | The default | L+, O |
| **Three or more categories** | `S-X2` keeps its level with 5 to 10 items if sparse cells are merged (at most .08), but not with 20 items of 5 categories and N = 500 (up to .20; Kang & Chen, 2011) | The default; the simulated reference takes care of sparse cells | L+, O |
| **Continuous items** | No work tests the line of a single item. One curved item leaves the chi-square of the whole model untouched (Bauer, 2005), and curved items are not rare: in a questionnaire 5 of 10 items left the line visibly (Ferrando, 2004). Our study: .39 / .55 / .59 | The default, and always the plot | L, O, i |
| **Several factors** | `S-X2` with the sum over all factors rejects too often, up to .21 in scales like ours and .72 elsewhere. With three factors the present test and, in the second study, both candidates keep the level; with 4 items per factor the candidates find twice as much as the present test (.21 and .19 against .10) | Judge an item on the posterior distribution of its own factor, with the parameters of the whole model | L+, O, i |
| **Several groups** | One work, on size only. The present test keeps its level with two groups and equal loadings; a misfit in one group is then flagged in the other as well | Test the configural model first | O |
| **Missing data** | Sum scores fail: `S-X2` rejects .11 and .16 of good items with 10 and 20% missing, 10 items (Zhang & Wang, 2022). `Wald` keeps its level with half of the answers missing at random (Kondratek, 2022). The present test keeps it too, except with ordinal items, data missing at random and N = 1,000 (.08) | Use the answers that are there, and put the same gaps into the simulated datasets | L, O |
| **Factor not normal** | Good items are rejected, more with larger N and fewer items: `S-X2` .21 to .71 with 10 items and skewness 1.6 (Monroe, 2021); our study with skewness 1: .19 / .36 / .33 | Warn. If many items are flagged in the same way, suspect the factor first. An adjustment for skewness removes most of the false alarms, but not enough with continuous items | L+, O |
| **Several items misfit** | Good items are flagged, bad ones are missed. The misfitting item has the smallest p-value in .71 to .75 of our datasets | Handle the worst item, fit the model again, test again | L+, O, i |
| **ML or WLSMV** | All references without simulation need the likelihood | The simulated reference works for both | O, i |

Two limits hold in all rows. First, a test of item fit does not see everything: an item that belongs to another factor or a
missing cross-loading stays hidden (see "Which forms of misfit are found"). Second, significant is not the same as important: in
long educational tests the consequences were small (see "Size of the misfit and its consequences").

## Shortlist

Five roles need an answer. The test and its reference are decided (`dev/decisions.md`, entry 105).

| Role | Proposal | Why |
|---|---|---|
| Test | `chi_post`; `max20` on request | Both find more than the present test, `chi_post` by .02 more than `max20`, which in turn always agrees with the plot |
| Reference | datasets simulated from the model, without a second fit (see "Reference distribution") | It keeps the level and finds at least as much as the second fit. That one takes 25 to 407 seconds per dataset with 6 and 12 ordinal items (`dev/decisions.md`, entry 105), the shortcut takes a few |
| Size | `RMSD` from the posterior distribution, shown next to its value under the model | No common limit holds: the value of an item that fits depends on N and on the number of items. The simulated datasets give the comparison for free (inference) |
| Plot | curve of the item with a simultaneous band from the same simulated datasets | It is the only form in which plot and test can agree |
| Warning | a test of the skewness of the factor, from the same simulated cases | The largest threat to all candidates. The test finds a skewness of 1 in .78 to .99 of the datasets with N = 200 to 1,000 and rejects .05 of the normal factors |

**Candidates for the test.** All three use the posterior distribution and a simulated reference, and all can be defined for
continuous, ordinal and mixed items, several factors, groups and missing data.

| | `chi_post` | `cvm_post` | `max20` |
|---|---|---|---|
| Idea | squared residuals in 10 bins, summed | cumulated residuals, squared and summed | the largest standardized residual in 20 bins |
| Level with 99 refitted datasets, 30 designs | .046 on average, at most .059 | .045, at most .056 | not known |
| Power, four forms of misfit (now .34) | .59 | .62 | .69 |
| with 4 / 6 / 12 items (now .17 / .30 / .54) | .46 / .58 / .75 | .50 / .61 / .75 | .58 / .70 / .79 |
| weakest form of misfit | cubic .41, wave .49 | cubic .45, wave .57 | cubic .49, quadratic .62 |
| Power in the pilot, N = 300 (now .26), with a reference that real data have; in brackets with that of the rows above | .48 (.50) | – | .47 (.58) |
| Second study, without a second fit: level in 32 situations | .050, at most .057 | – | .051, at most .061 |
| ... datasets with a good item flagged after Holm's correction, normal draws | .047, at most .064 | – | .058, at most .136 |
| ... power, misfits of .10 SD, N = 500 (now .137) | .242 | – | .225 |
| Largest loss against the present test in one of 120 cells | .03 | .05 | .05 |
| Support in the literature | the best of all: seven core works on its type `X2*`, one of them with rates from refitted datasets | none for items | only for single points of the curve (Haberman et al., 2013) |
| Agreement with the plot | close, not exact | none: the plot does not show cumulated residuals | exact: an item is flagged if and only if its curve leaves the band |
| Reservation | sums over bins, so a narrow deviation is diluted | harder to explain to users | chosen after the results were known; its lead vanished in the pilot |

**After the pilot.** The powers above rest on critical values of the true model, which nobody has who analyses real data. They
were too favourable for `max20`. With a reference from the fitted model the two candidates are level: `chi_post` finds more curves
that bend in one direction (.68 against .59 for `quadratic` and `ceiling`), `max20` more waves (.42 against .31). For `chi_post`
speaks that its type is the best studied one, for `max20` that it cannot contradict the plot. `cvm_post` has no advantage over
both that a user would see (inference).

**After the second study** ([results](../simulations/item-fit-confirm/README.md#results)). The order is the same: `chi_post` finds
more curves that bend in one direction (.47 against .39 for `quadratic`), `max20` more S-curves (.20 against .17). On average
`chi_post` leads by .017, and the rules, fixed before the run, take `max20` if the difference is below .02. But the p-values of
`max20` from normal draws fail after Holm's correction, the default of `item_fit()`, in scales of 12 items with two or three
categories: at least one good item is flagged in up to .136 of the datasets (`chi_post`: at most .064). With p-values that hold
there the lead of `chi_post` is .024. So `chi_post` is the default.

**Why not the other families.** "Scales like ours" are those with at most 12 items per factor and N from 200 to 1,000.

| Family | Level | Power | Scope and effort | Verdict |
|---|---|---|---|---|
| Estimated score (`Q1`, `G2`) | with a chi-square reference median .84 and .49 in scales like ours | – | any item | out: the level |
| Plausible values (`PV-Q1*`; the present test) | kept, rather too low (.005 to .037) | never above `X2*` in 24 conditions (Chalmers & Ng, 2017); .34 against .59 in our study. Another set of 5 draws changes the verdict in .20 of our datasets | any item | replaced by the posterior distribution itself |
| Sum score (`S-X2` and relatives) | kept with one factor, a normal factor and complete data | below the posterior statistics and `tails`; its own stricter versions find even less | categories only; no missing data; fails with several factors | out: the scope. Good as a yardstick in simulations |
| `Wald` | kept without simulation (.037 to .080) | above `S-X2`, but misses waves with 3 intervals | ML and binary items; from 10 items on | later, if computing time is a problem |
| `RISE` (kernel smoothing) | kept, even with a skewed factor in tests of 30 and 60 items | like `S-X2` with 10 items; below posterior weights in 22 of 24 conditions (Sueiro & Abad, 2011) | needs a bandwidth and a score for smoothing | out: no gain in short scales |
| Score tests (`tails`, `LM`) | kept without misfit; `LM` flags up to .58 of good items next to bad ones at N = 1,000 | `tails` never below `S-X2` in 20 pairs, strong for an upper limit in tests of 20 or more items | ML; for WLSMV a new derivation or simulation | later |
| Smooth score tests (`S2` to `S234`, our study) | kept | strong for smooth curves, weak for waves (.15 to .39) | any item | out as the default; their adjusted form is the only candidate that kept its level with a moderately skewed factor |
| Two estimates (`Hausman`, `IM`) | `IM` kept, `Hausman` up to .14 at N = 250 | mixed | ML, only binary items studied; `Hausman` flags up to .54 of good items next to bad ones | out |
| Posterior predictive checks | too strict | below `S-X2` or equal in all 28 pairs (Sinharay, 2006) | needs draws of the parameters | out |
| Outliers among the `RMSD` of the items (von Davier & Bezirhan, 2023) | .06 to .25 of good items flagged | – | simulated with 30 items only | out |

## Criteria for the choice of a statistic

Fixed on 2027-01-01, before the works were compared. They hold for the conditions of our users: 3 to 12 items per factor, N from 200 to
1,000.

1. **Level** at .05, as the share of items that are rejected although they follow the model:

   | Rate in a condition | Consequence |
   |---|---|
   | up to .075 | in order |
   | .075 to .10 | the method stays, with the note "slightly too liberal" |
   | above .10 | it does not keep the level in this condition and is out of the choice |

   The mean over the conditions is at most .06. A level that is too low does not exclude a method; it shows as less power.
2. **Power** within a study is not lower than that of S-X² and of the present test. Forms of misfit that a method does not see are named.
3. **Scope:** it can be defined for continuous, ordinal and mixed items, several factors, groups and missing data.
4. **Feasibility:** it works with the estimators of lavaan (ML and WLSMV) and a simulated reference in reasonable time.
5. **Clarity:** the test and `item_fit_plot()` do not contradict each other.

Why .10 and not .075 excludes a method: about half of the studies have only 100 replications. With so few, a test with a level of
exactly .05 exceeds .075 for a single item in 13% of the cases and .10 in 1% (own calculation). The limits .025 to .075 are the
"liberal" criterion of Bradley (1978), cited and used by Monroe (2021, p. 385) and Chalmers & Ng (2017, p. 380, both checked). For
the test that the package finally offers, .075 in every condition is the aim, and up to .10 is tolerated with a note (the
maintainer, 2027-01-01). The reason for the aim: with a level of .10, at least one of 10 items that fit would be rejected in 65%
of the scales instead of 40% (own calculation, independent items, no correction).

## Names of the statistics

One name for each statistic, here and in the tables. The works use different names for the same thing. The family groups the statistics
in the map of the evidence.

| Name | Family | What it does | Defined in |
|---|---|---|---|
| `Q1`, `G2` | estimated score | groups persons by their estimated score; Pearson or likelihood-ratio form | Yen (1981) |
| `infit`, `outfit`, `infit-t`, `outfit-t` | estimated score | mean squared residual of the persons, with or without weights; with `-t` as a test statistic, without it compared with a limit | Köhler et al. (2020) |
| `PV-Q1`, `PV-Q1*` | plausible values | Q1 on plausible values; with a star, the p-value comes from simulated datasets. This is the present test of `item_fit()` | Chalmers & Ng (2017) |
| `S-X2`, `S-G2` | sum score | groups persons by the sum score | Orlando & Thissen (2000); ordinal items: Kang & Chen (2008) |
| `S-R2`, `LI`, `residual-Wald` | sum score | residuals of the score groups: their sum of squares, the same without rescaling to the observed scores, one residual alone | Ranger & Brauer (2022) |
| `X2*`, `G2*` | posterior | spreads every person over the factor by the posterior distribution, then compares as Q1 does; `chi_post` in our study | Stone (2000) |
| `RMSD` | posterior | mean distance between the curve from posterior weights and the curve of the model; `rmsd_post` in our study | Köhler et al. (2020) |
| `Wald` | posterior | squared differences between these two curves in a few intervals, weighted by their covariance matrix | Kondratek (2022), Liao et al. (2025) |
| `point residual` | posterior | difference between these two curves at one point, divided by its standard error | Haberman et al. (2013) |
| `LM` | score test | score (Lagrange multiplier) test of one item, with score groups | Glas (1999) |
| `tails` | score test | score test that lets both ends of the curve deviate; called S2 by its authors | Ranger & Kuhn (2012) |
| `smooth` | score test | score tests for curves of low polynomial order; `S2`, `S23`, `S234` in our study | our study |
| `IM` | two estimates | compares two estimates of the information of one item parameter | Ranger & Kuhn (2012) |
| `Hausman` | two estimates | compares two estimates of the item parameters | Ranger & Much (2020) |
| `RISE` | smoothed curve | distance between a kernel-smoothed curve and the curve of the model | Douglas & Cohen (2001); Wells & Bolt (2008) |
| `semiparametric` | smoothed curve | item curve of splines, chosen by a penalty | Köhler et al. (2021) |
| `cvm_post`, `max20` | cumulated, largest | cumulated residuals of the item; largest standardized deviation of its curve | our study |
| `adj-X2/df` | – | compares the frequencies of the answers with those expected; no test, a limit of 3 | LaHuis et al. (2011) |
| `PPC(...)` | that of the statistic in brackets | posterior predictive p-value of the statistic in brackets | Sinharay (2006) |

## What the works say, by subtopic

Every subtopic ends with its contradictions. The breakdowns of the works stand in the same order at the end of this document.

### Statistics: what they find and when they fail

**Estimated scores.** `Q1` and `G2` group persons by one estimated score. With a chi-square reference they reject most good items
in scales like ours. The cause is the error of the scores: with the true values of the factor the same statistic rejects .042 to
.073 of good items, with estimated ones .746 to 1.000 in a test of 8 items, .152 to .882 with 16 and still .071 to .251 with 32
(Stone & Hansen, 2000).

**Sum scores.** `S-X2` needs no estimated score, and its level is in order in scales like ours: median .050, highest .093 in 59
cells of 14 works. It needs a sum score of all items, so it has no form for continuous items or missing answers.

**Posterior distribution.** `X2*`, `RMSD` and `Wald` compare the curve of the model with a curve for which every person counts at
every value of the factor, as likely as that value is for this person. In seven works they have more power than `S-X2` in 254 of
291 pairs, the same in 27 and less in 10, all ten in Liao et al. (2025). The eighth work, Chon et al. (2010), is not in this
count, because `X2*` does not keep its level in all of its conditions. Where it does, it is above `S-X2` in 22 of 24 pairs with 20
and 40 items, but only in 3 of 12 with 10 items. Three cautions:

- In 69 of these pairs the misfit was made by moving the estimates after the fit (LaHuis et al., 2011; Sueiro & Abad, 2009; a part
  of Stone & Zhang, 2003). The data follow the model there, so this is not power against a wrong curve. Without them it is 199 of
  222, with 13 equal.
- Several authors test their own statistic (Stone, Köhler et al., Kondratek, Liao et al.). Chalmers & Ng (2017) are the exception
  that helps: they proposed plausible values, and `X2*` beat their statistic.
- With 10 items the advantage is not certain: none in Chon et al. (2010), a large one in the other works (see the contradictions).

**Posterior distribution or plausible values.** `X2*` is above `PV-Q1*` in 14 and equal in 10 of 24 conditions. The gap is largest
in the shortest test: .88 against .41 for a curve that is not monotone, with 10 items and N = 500 (Chalmers & Ng, 2017). In our
study the mean power is .34 with 5 draws, .45 with 30 draws and .59 with the posterior distribution itself. Plausible values are a
noisy way to use the same information (inference).

**Posterior weights or kernel smoothing.** With the same bootstrap the `RMSD` from posterior weights is above both kernel versions
in 22 of 24 conditions; with 10 items the difference is small, −.01 to .10 (Sueiro & Abad, 2011). In tests of 10 items `RISE` is
close to `S-X2` (.08 to .25 against .10 to .17; Wells & Bolt, 2008).

**Score tests.** `tails` lets both ends of the curve bend. It is never below `S-X2` in 20 pairs and far above it for an upper
limit of .7 in tests of 20 items (.78 against .31 at N = 1,000; Ranger & Much, 2020), but with 5 items no test sees such a limit
(at most .17; Ranger & Kuhn, 2012). `LM` cuts the sum of the other items into groups and flags many good items next to bad ones,
up to .58 at N = 1,000 (Glas & Suárez-Falcón, 2003). In our study the smooth score tests are strong for smooth curves (`S23`: .85
for a ceiling, .66 for a quadratic and .58 for a cubic curve) and weak for waves (.30; `S2` .15).

**Two estimates.** `Hausman` and `IM` ask whether two estimates of the same parameter agree. `Hausman` flags up to .54 of good
items next to curves that are not monotone (Ranger & Much, 2020). The power of `IM` depends much on which parameter is used
(Ranger & Kuhn, 2012).

**Which forms of misfit are found.** The numbers of different works cannot be compared with each other, only within one cell.

| Form of misfit | Literature, 10 items, N = 500 | Our study: present test / `chi_post` / `max20` |
|---|---|---|
| Not monotone | `X2*` .88, `S-X2` .77, `PV-Q1*` .41 (Chalmers & Ng); `Wald` .63, `S-X2` .38 (Kondratek) | not studied |
| Upper limit of .7; ceiling | `X2*` 1.00, `PV-Q1*` .89, `S-X2` .48 (Chalmers & Ng); `Wald` .23, `S-X2` .13 (Kondratek) | .47 / .81 / .90 |
| Flat in the middle | `X2*` .80, `PV-Q1*` .59, `S-X2` .25 (Chalmers & Ng); `Wald` .52, `S-X2` .22 (Kondratek); `S-X2` .25, `PPC(S-X2)` .11 (Sinharay) | not studied |
| Lower limit in all items (3PL data, 2PL fitted) | `Wald` .24, `S-X2` .07 (Kondratek); `X2*` .13, `S-X2` .07 (Stone & Zhang); both .04 (Chon et al.) | not studied |
| Quadratic, cubic | not studied | .45 / .67 / .62 and .18 / .41 / .49 |
| Wave | 20 items: `Wald` .07 with 3 and .22 with 5 intervals, `S-X2` .16 (Liao et al.) | .25 / .49 / .73 |
| Item of another, unrelated factor | `S-X2` .12 (Kang & Chen, 2011) | not studied |
| Missing cross-loading of .15 | not studied | present test .01 to .06 ([`item-fit-reference`](../simulations/item-fit-reference/README.md)) |
| Locally dependent items | 20 items, N = 250: `Hausman` .33, all others .05 (Ranger & Much) | not flagged: .05 / .06 / .08 |

A wrong curve is found, a wrong place of the item in the model is not. For that there are `modification_indices()` and
`resid_cor()`.

**Contradictions**

- **Level of `X2*`.** .01 to .05 in LaHuis et al. (2011) and Sueiro & Abad (2009), .03 to .06 in Stone & Zhang (2003), but .11 to
  .19 in Chon et al. (2010) for the 3PL model with 10 items. All four use a scaled chi-square without a second fit and repair it
  by subtracting the item parameters from the df. This repair can err in both directions. With a second fit the level is .044 to
  .064 in all 24 conditions, also for the 3PL model with 10 items (Chalmers & Ng, 2017). Resolved: the reference makes the
  difference, not the statistic (inference).
- **Power of `X2*` with 10 items.** No gain over `S-X2` in Chon et al. (2010), a gain of .25 under the same kind of misfit in
  Stone & Zhang (2003; 2PL data, 1PL fitted, N = 500: .51 against .26). A part comes from the level, which is only .01 to .03 for
  these models in Chon et al. The rest is not explained.
- **Level of `S-X2` for graded items.** .01 to .03 in LaHuis et al. (2011), but .04 to .06 in Sueiro & Abad (2009) and .030 to
  .078 in Kang & Chen (2011, without the sparse cell). The model, N and number of items are alike, the programs differ. Not
  explained.

### Reference distribution: where the p-value comes from

**Simulated from the fitted model and fitted again.** This is the only reference that kept the level of every statistic it was
used with:

- `X2*` .044 to .064 and `PV-Q1*` .005 to .050 (24 conditions each; Chalmers & Ng, 2017; that the model was fitted again for `X2*`
  too follows from their definition of the bootstrap on p. 377, the text on `X2*` does not say it),
- `RISE` .026 to .054 for good items next to bad ones (72 conditions, 48 of them with a skewed factor; Liang et al., 2014),
- in our studies .012 to .065 for 11 statistics in 30 designs, and .044 to .059 for the present test in 16 designs
  ([`item-fit-reference`](../simulations/item-fit-reference/README.md)).

**Simulated without a second fit.** The simulated statistics are too large, because the estimates were fitted to the observed data
but not to the simulated ones. In Stone (2000, p. 68) their mean is 8.06 to 9.73 instead of 3.75 to 5.02. So the test is too
strict: good items are rejected in .011 on average with the `RMSD` (Sueiro & Abad, 2011), in .014 with `PPC(RMSD)` (Kim et al.,
2026) and in .003 to .011 with the `RMSD` over five plausible values in `item-fit-reference`. Posterior predictive checks share
this property (Sinharay, 2006: .03 to .05, and less power than `S-X2` in 20 of 28 conditions). Köhler et al. (2020) have .061 to
.065 and do not say whether they fitted the model again.

**Why the second fit is needed.** Robins et al. (2000) give the theory. If the mean of a statistic depends on the parameters of
the model, the parameters estimated from the same data take a part Ω out of its variance σ², and datasets simulated with fixed
parameters do not know of it. At a nominal level of .05 the true level is then 1 − Φ(1.645 / τ) with τ² = (σ² − Ω) / σ² (Theorem
1, p. 1146; Corollary 1, p. 1147). Drawing the parameters from their posterior distribution does not help, it makes the test even
stricter: τ² = (σ² − Ω) / (σ² + Ω). If the mean does not depend on the parameters, the p-value is right in large samples. A
residual whose parameters are estimated again in every simulated dataset is of this kind (p. 1150).

**How the second fit could be saved.** Robins et al. (2000, p. 1150) name two shortcuts: one Newton step from the original
estimates in every simulated dataset, or to subtract from every residual its projection on the scores of the parameters, after
which the simulated datasets need no new estimates at all. Both are right in large samples for a normally distributed statistic;
for chi-square limits the extension is called immediate (p. 1145), and there is no simulation. Two works on item fit use the
projection for their standard errors, with mixed results: with the normal distribution as reference, single points of the curve
are rejected in .10 to .17 at N = 500 (Haberman et al., 2013), while the `Wald` test has a level of .050 to .080 with 20 and 40
items and N from 200 on (Liao et al., 2025).

For `item_fit()` the projection can be combined with a covariance matrix from simulated cases. It should work with WLSMV as well,
because a projected residual does not react to the error of any consistent estimate (inference from Theorem 3, pp. 1151–1152).
None of the works tries this. Our [second study](../simulations/item-fit-confirm/README.md#results) does, with 4, 6 and 12 items,
one and three factors, ML and WLSMV, and N = 200 and 1,000. Of the items of correct models `chi_post` rejects .050 on average and
at most .057 in one of 32 situations, `max20` .051 and at most .061. Two things may explain why it works better here than in
Haberman et al. (2013): the sums over whole bins instead of single points, and a covariance matrix from simulated cases
(inference). For the very small p-values that Holm's correction needs, normal draws are good enough for `chi_post`, but not for
`max20` with ordinal items; there the sums have to be drawn from the simulated cases.

**Without simulation.** `Wald`, `tails`, `IM`, `S-R2` and `LI` keep their level (.037 to .080) because their covariance matrix or
df allow for the estimated parameters. All of them are derived for maximum likelihood and for items with categories. For WLSMV and
for continuous items they would have to be derived again (inference).

- In the `Wald` test the correction for estimated parameters changes almost nothing with 20 and 40 items: at most .004 of the
  level and .02 of the power (Liao et al., 2025). For short scales this is open.
- `S-X2` is not exactly chi-square distributed, because its parameters do not come from the grouped data (Sinharay, 2006, p. 433).
  The version of Han et al. (2023) lowers the level from .051–.092 to .035–.054 and costs .05 of the power on average. One step of
  its derivation (Eq. 21 to 22) is doubtful.
- Sparse cells decide about the level of `S-X2` with 5 categories: .068 to .126 without merging, .045 to .076 when expected counts
  of at least 1 are required, .052 to .383 with at least 5 (Ranger & Brauer, 2022).

**How many simulated datasets?** The works use 100 to 1,000. None of them varied the number with a second fit. With 99 datasets
p-values are multiples of .01.

**Contradiction.** Sinharay & Monroe (2025, p. 721) write that Kondratek (2022) proved the chi-square distribution of his
statistic. Kondratek assumes a normal distribution of the means and a consistent covariance matrix and says so (p. 477); the
evidence is his simulation. Resolved by reading the source.

### Factor that is not normal

**What happens.** If the factor is skewed and the model assumes a normal one, good items are rejected, more with larger N and
fewer items:

- `S-X2`: .21, .43 and .71 with 10 items at N = 500, 1,000 and 2,000; with 40 items .07, .09 and .14 (Monroe, 2021; the skewed
  mixture of Woods & Thissen, 2006, p. 288, with skewness 1.57 and kurtosis 6.5). In tests of 30 and 60 items of mixed types it is
  above .10 in 42 of 48 conditions (Liang et al., 2014).
- `X2*`: .156 with skewness .75, 12 items and N = 1,000, even with known item parameters (Stone, 2003).
- Our study, skewness 1: present test .19, `chi_post` .36, `cvm_post` .35, `max20` .33. The worst design has 4 continuous items
  and N = 1,000: now .59, the new ones .73 to .81.

A flat factor does little harm (`S-X2` at most .078; Monroe, 2021), and neither do errors with heavy tails or skewness in our
study, except for some statistics with 4 items and N = 1,000.

**Can the factor be checked?** Three tests exist for binary or ordinal items under ML. That of Monroe (2021) finds his skewed
factor in .996 to 1.000 of the datasets, already with 10 items and N = 500. But it also reacts to wrong item curves (.298 to
1.000), so it does not say what is wrong. That of Li & Cai (2018) finds another mixture with 12 items and N = 500 in only .13 to
.21, so a result that is not significant proves nothing. That of Woods & Thissen (2006, p. 290) compares a normal factor with one
estimated by splines; it finds the skewed factor of Monroe always, but rejects .095 of the normal ones (25 items, N = 1,000).

**Can it be repaired?** Estimated distributions of the factor exist for item response models (splines, Davidian curves, empirical
histograms, mixtures; Woods & Thissen, 2006; Smits et al., 2020; Wall et al., 2012). No work combines them with a test of items,
and lavaan estimates no such distribution. The parameters themselves suffer little from a skewness of .5 or .75 (bias at most
.04), but much from many persons without any symptom (slopes too high by .54 to 2.32; Smits et al., 2020). With skewness 1.57 the
slopes of binary items are too low by .14 to .24 and the thresholds of easy items by .32 (Woods & Thissen, 2006, Table 2).

- In our study the adjusted statistic `S2a` flags .05 to .06 of good items with skewness 1 and .10 with skewness 2. With 99
  datasets it has .09 less power than `S2`, and it flags .19 of the good items if two others misfit.
- The skewness of the factor is easy to see in the simulated datasets: in a trial with skewness 1 and N = 1,000 the matching score
  of the data lay 6 to 11 standard deviations from that of the simulated ones. This is the basis for the warning in the shortlist
  (inference).
- With the fast p-value the adjustment comes from thousands of simulated cases instead of 99 datasets. In the
  [second study](../simulations/item-fit-confirm/README.md#results) it brings the rate of good items with skewness 1 from .39 to
  .06 (`chi_post`) and from .32 to .07 (`max20`) on average, if no item misfits, and costs .02 of power with a normal factor. But
  with continuous items and N = 1,000 the rate is still up to .11 and .20, and up to .26 and .28 if another item has a ceiling.
  With a skewness of 1.57 it does not suffice (.29 and .35 on average). So the rules of the study leave it out.
- What remains is a test that does not assume a normal factor. One way is to estimate its distribution, as the works above do. A
  simpler one is to remove everything from the residuals that depends on this distribution (Ma & Genton, 2010, p. 480, for the estimation
  of parameters; its use for residuals is our inference). By [exact calculation](../simulations/item-fit-robustness/README.md) this
  keeps the level even with a skewness of 2. A simulation is planned there.

**Factor or items?** In a factor model a skewed factor cannot be told from the same curvature in all items (Molenaar et al., 2010;
Smits et al., 2016). Woods & Thissen (2006, p. 281) say the same of binary items. If all items of a factor deviate in the same
way, the factor is the likely cause; if one item deviates, or some bend up and others down, it is not (Molenaar et al., 2010, p.
311).

**Contradictions**

- **`S-X2` and a skewed factor.** In our study it flags only .06 of good items with skewness 1 and .11 with skewness 2, in the
  literature up to .71 and 1.00. In our study all items of a design have the same thresholds. A skewed factor then bends all
  curves alike, and `S-X2`, which compares an item with the sum of the others, hardly notices it (inference). A quick check of our
  own with binary items whose thresholds differ supports this; it is not stored as a study. So `S-X2` is no safe choice with a
  skewed factor, and the next study has to vary the thresholds.
- **`RISE` keeps its level** with a skewness of .95 in tests of 30 and 60 items (Liang et al., 2014), where `S-X2` does not. The
  paper gives no reason. Its parametric curve is fitted to the smoothed one, not to the data, so an error shared by both curves
  cancels (inference). Short scales were not studied.

### Several items with misfit

**Good items are flagged next to bad ones**, more with larger N, more bad items and shorter tests:

- one or two of 10 items: `S-X2` .08 to .12 (Sinharay, 2006); one of 6 items: `X2*` up to .17 at N = 2,000 (Stone, 2003); one of 5
  items at N = 1,000: .15 to .25 with four different tests (Ranger & Kuhn, 2012);
- 30% of 50 items: `RMSD` .076 to .236, `S-X2` .072 to .385 (Köhler et al., 2020).

The reason is in the model, not in the test: the bad items bend the estimates and the scores with which the good ones are judged.
In the population the `RMSD` of a bad item falls and that of a good one rises with every further bad item (Robitzsch, 2022, Table
2). With strong shifts of the difficulty a good item can look worse than a bad one (.065 against .062; Table 5).

**Is the worst item a bad one?** With 10 items the largest `S-X2`/df belongs to the single bad item in 56 to 66% of the tests,
with 80 items and N = 2,000 in 94% (Orlando & Thissen, 2003). In our study the misfitting item has the smallest p-value in .71 to
.77 of the datasets with the statistics from the posterior distribution, and in .45 with the present test.

**What to do.** Orlando & Thissen (2003, p. 296) and Johansson (2025, p. 31) advise to take one item at a time, the worst first,
and to fit the model again. Nobody has simulated this.

With two misfitting items our study flags .09 to .10 of the others (now .06), and with 4 items and N = 1,000 .17 to .20 (now .08).
So the new statistics need this advice more than the present one.

### Several factors, groups and missing data

**Several factors.** All works on tests with several factors use `S-X2` or `S-G2` with the sum over all items:

- It rejects too many good items: .05 to .14 with items on one factor each, up to .43 with cross-loadings (Zhang & Stone, 2008);
  .080 to .166 in a second-order model (Zhang et al., 2018); .10 to .72 with three factors, four categories and N = 500 (Su et
  al., 2021).
- With a separate model for each factor it keeps its level (.04 to .11; Su et al., 2021).
- It does not see a wrong structure. Items of a bifactor model are flagged in .070 to .143, the good items beside them in .085 to
  .123 (Zhang et al., 2018). One factor fitted to two that correlate .8 is noticed in .10 to .13 of the items (Li & Rupp, 2011).

For lavaan models the posterior distribution of the item's own factor is the natural choice, because it uses the whole model with
its correlations. Only our study `item-fit-reference` speaks here: with three factors of 3 items each the present test keeps its
level (.044 to .053), but finds a misfitting ordinal item in at most .12.

**Groups.** One work, and only on size: with 5 items and 50 groups the `RMSD` of an invariant item is .005 to .047 (Buchholz &
Hartig, 2019). In `item-fit-reference` the present test keeps its level with two groups and equal loadings (.039 to .056). A
misfit in one group is then flagged for the same item in the other group as well, in .03 to .36 of the datasets, because both
share the parameters.

**Missing data.**

- Sum scores fail. With 10 items `S-X2` rejects .066, .108 and .164 of good items with 1, 10 and 20% missing completely at random,
  with 40 items and 20% all of them (Zhang & Wang, 2022). If answers are missing at random and incomplete cases are deleted, it
  reaches .52 to .61 (Lee & Jung, 2026).
- Imputing the missing answers repairs this with 40 items (at most .098) but not with 10 (.106 and .178 with 10 and 20% missing),
  even if the best of several methods is taken for every condition (Zhang & Wang, 2022).
- The posterior distribution uses the answers that are there. `Wald` keeps its level with half of the answers missing (.041 to
  .048, 20 and 40 items; Kondratek, 2022), and the `RMSD` of good items does not change with 40 and 80% missing in very large
  samples (Kim et al., 2026). Both studied data missing at random without any relation to the answers.
- The present test keeps its level (.039 to .063) with 15 and 30% missing completely at random, and reaches .08 with ordinal
  items, data missing at random and N = 1,000 ([`item-fit-missing`](../simulations/item-fit-missing/README.md)).

**Contradiction.** `S-X2` with several factors is always too liberal in Zhang et al. (2018: .080 to .166 in 54 conditions), but
close to its level in Li & Rupp (2011: .05 to .10) and for simple structure in Zhang & Stone (2008: .05 to .14). Zhang et al.
estimate with MCMC, the others with ML or least squares. Whether this is the cause cannot be seen from the papers. The large
values of Su et al. (2021) have another cause: the authors blame score groups that are too sparse.

### Curved continuous items

**No work tests whether a single continuous item follows its line.** What the literature offers:

- Why such a test is needed: with one quadratic item among five linear ones the chi-square of the model cannot react at all,
  because the linear model reproduces all means and covariances. Two curved items show up only as a residual covariance, and
  groups with different means seem to have different loadings (Bauer, 2005).
- How common curved items are: Ferrando (2004) smoothed 10 items of a neuroticism questionnaire (answers on a line of 110 mm, N =
  456) against a score from 49 binary items. Five items stay close to the line. The other five differ from it by .051 to .078 on a
  scale from 0 to 1 (root of the mean squared distance). Some curves bend at the ends like an S, one is flat at the top, two have
  humps. These are the forms of our study (inference).
- Tests of the whole model: a likelihood ratio test for curvature in all items at once (5 items, N = 300 to 500: power .36 to .57
  for small and .96 to 1.00 for medium effects; Molenaar et al., 2010), and a chi-square test of a nonlinear model (Yalcin &
  Amemiya, 2001; its level was not studied).
- A plot: the item against a prediction from the other items, with a smooth line (Bauer, 2005), without a band, or the smoothed
  curve with a pointwise 90% band (Ferrando, 2004).
- The other form of misfit, a residual variance that changes with the factor: Hessen & Dolan (2009) test it for all items at once
  with a likelihood ratio test (5 to 15 items, N = 300 to 500: level .045 to .061). If the variance of one item grows five times
  between −2 and +2 on the factor, the test finds it in .77 to .98 of the datasets, if it doubles in .22 to .44. The chi-square of
  the model sees nothing of it (.04 to .08). A test of single items is proposed (p. 70), but not studied. `item_fit()` compares
  means, so it does not test this (inference).

Only our study gives numbers for a test of single items. With continuous items all candidates keep their level with 99 refitted
datasets (.044 to .056 for `chi_post` and `cvm_post`) and have .55 to .59 of power against .39 now.

### Size of the misfit and its consequences

**The `RMSD` has no common limit.**

- If the item fits, the value is above 0 and falls with N: .038, .027 and .012 at N = 500, 1,000 and 5,000 with 50 items (Köhler
  et al., 2020), .039 to .044 at N = 125 and .010 to .011 at N = 2,000 with 9 items (Robitzsch, 2022). It rises with the number of
  items (Köhler et al., 2020, 2021; Kim et al., 2026).
- If the item misfits, short tests hide a part of it: a true value of .05 appears as .014 to .029 with 20 items (Köhler et al.,
  2021).
- The limits in use differ widely: .1 and .3 in PISA 2015 (Buchholz & Hartig, 2019, p. 244), .12 and .15 in PISA and PIAAC (Köhler
  et al., 2020, p. 252), .055 proposed for 5 ordinal items (Buchholz & Hartig, 2019), .013 to .051 as the best cut-off for 20 to
  100 items (Kim et al., 2026).

So an `RMSD` says something only next to its value under the model. The datasets of the reference give this value without further
work, and its square can be subtracted from the observed square, as the correction that Robitzsch (2022) recommends does
(inference for our reference).

**Consequences are often small for groups and larger for persons.** Without the misfitting items the scores of two basic skills
tests correlate .99 with the old ones, and 2.4 and 3.3% of the pass–fail decisions change, against 1.8 and 2.8% when as many
random items are dropped (Sinharay & Haberman, 2014). In a reading test 19 to 24% of the persons change their proficiency level
(Fährmann et al., 2022). In a questionnaire of 10 items that loses 7 of them, the mean moves by d = 0.15 and the scores correlate
.83 with the old ones (the same work). Short scales with few bad items were hardly studied.

**Advice for the help page:** a flag is a reason to look at the plot and to compare the results with and without the item, not to
delete it. Both works say so, and the newest review of the field names the judgement of practical significance as an open question
(Sinharay & Monroe, 2025, p. 728).

**Contradiction.** According to Köhler et al. (2020, p. 257) the number of misfitting items hardly matters for the `RMSD` of good
items; according to Robitzsch (2022) it matters much. Köhler et al. have at least 50 items, Robitzsch 9. Resolved: in short tests
every bad item weighs more.

## What no work answers

This is what our simulations have to fill in. Which planned study answers what is in
[item-fit-plan.md](../simulations/item-fit-plan.md). **Answered by our second study**
([results](../simulations/item-fit-confirm/README.md#results)):

- **`max20` or `chi_post`?** Both keep the level on new data and find more than the present test. They differ by .02; `chi_post` is
  the default (see "Shortlist").
- **A faster reference:** the projection of Robins et al. (2000) replaces the second fit. The number of refitted datasets no longer
  matters then.
- **Thresholds and loadings that differ between the items of a scale:** the level is kept.
- **A warning of a skewed factor:** the test of the skewness finds a skewness of 1 in .78 to .99 of the datasets. Single wrong
  curves cause false alarms only if they bend in one direction (.36 and .21 with one factor, a misfit of .15 SD and N = 1,000).
- **The adjusted statistics** keep the level with ordinal items if no other item misfits, but not with continuous ones.

**Still open:**

1. **Several factors with 3 to 5 items each**, the usual model of our users. Three factors with 4 items each are done; other
   numbers, cross-loadings and correlated errors are not.
2. **A skewed factor:** does a test that does not assume a normal factor keep its level, and what does it cost? With the mixture of Woods &
   Thissen (2006, p. 288) the results can be compared with those of Monroe (2021).
3. **Several misfitting items** and the advice to handle one at a time.
4. **Missing data and groups** with the new statistics.
5. **Models with continuous and ordinal items together.**
6. **A residual variance that changes with the factor** (continuous items). No test of a single item has been studied.

## The numbers of the works

Levels and powers at .05 from the tables of 27 core works: 5,927 numbers in `item_fit_rates.csv`. `item_fit_designs.csv` holds the
design of every study, also of those without rates and of our own. The three tables of this section and the map of the evidence
are written by `item_fit_rates.R`, which also checks the files (see [README.md](README.md)). Numbers that a work only cites from
another one or prints twice are left out.

### Level

<!-- item_fit_rates.R: level -->

How often items that follow the model are rejected at .05 when no item misfits. A cell is one printed number. "Scales like ours" have at most 12 items per factor and N from 200 to 1,000; the columns on the right hold all other cells, also those with N below 200. Factor normal (or its distribution not stated), no missing data.

| Family | Version | Works | Scales like ours: cells | median | highest | above .075 | above .10 | Larger N or longer scales: cells | median | highest | above .075 | above .10 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| estimated score | G2 | 5 | 31 | .490 | .970 | 29 of 31 | 27 of 31 | 95 | .118 | 1.000 | 63 of 95 | 52 of 95 |
|  | Q1 | 5 | 17 | .840 | .990 | 17 of 17 | 17 of 17 | 58 | .108 | 1.000 | 36 of 58 | 31 of 58 |
|  | infit-t | 1 | – | – | – | – | – | 3 | .000 | .000 | 0 of 3 | 0 of 3 |
|  | outfit-t | 1 | – | – | – | – | – | 3 | .001 | .001 | 0 of 3 | 0 of 3 |
| plausible values | PV-Q1 | 1 | 6 | .000 | .004 | 0 of 6 | 0 of 6 | 18 | .002 | .022 | 0 of 18 | 0 of 18 |
|  | PV-Q1* | 1 | 6 | .015 | .037 | 0 of 6 | 0 of 6 | 18 | .038 | .050 | 0 of 18 | 0 of 18 |
| sum score | S-X2 | 16 | 59 | .050 | .093 | 8 of 59 | 0 of 59 | 175 | .050 | .203 | 9 of 175 | 2 of 175 |
|  | S-G2 | 4 | 17 | .060 | .090 | 6 of 17 | 0 of 17 | 64 | .060 | .130 | 6 of 64 | 3 of 64 |
|  | S-X2, score over all factors | 3 | 36 | .097 | .210 | 28 of 36 | 16 of 36 | 90 | .093 | .720 | 65 of 90 | 36 of 90 |
|  | S-G2, score over all factors | 1 | 18 | .068 | .128 | 7 of 18 | 3 of 18 | 36 | .059 | .151 | 16 of 36 | 8 of 36 |
|  | PPC(S-X2) | 1 | 2 | .030 | .030 | 0 of 2 | 0 of 2 | 13 | .040 | .050 | 0 of 13 | 0 of 13 |
|  | S-X2, Rao-Robson | 1 | 2 | .039 | .042 | 0 of 2 | 0 of 2 | 10 | .048 | .054 | 0 of 10 | 0 of 10 |
|  | LI | 1 | 4 | .053 | .060 | 0 of 4 | 0 of 4 | 5 | .055 | .061 | 0 of 5 | 0 of 5 |
|  | S-R2 | 1 | 4 | .051 | .059 | 0 of 4 | 0 of 4 | 5 | .046 | .052 | 0 of 5 | 0 of 5 |
|  | S-X2, expected >= 5 | 1 | 4 | .094 | .159 | 2 of 4 | 2 of 4 | 5 | .258 | .383 | 4 of 5 | 4 of 5 |
|  | S-X2, no pooling | 1 | 4 | .098 | .117 | 3 of 4 | 2 of 4 | 5 | .110 | .126 | 5 of 5 | 4 of 5 |
|  | PPC(S-G2) | 1 | – | – | – | – | – | 3 | .050 | .050 | 0 of 3 | 0 of 3 |
| posterior | X2*, no refit | 4 | 16 | .030 | .190 | 2 of 16 | 2 of 16 | 62 | .030 | .130 | 3 of 62 | 2 of 62 |
|  | G2*, no refit | 2 | 12 | .020 | .180 | 2 of 12 | 2 of 12 | 51 | .030 | .140 | 2 of 51 | 2 of 51 |
|  | X2*, refit | 1 | 6 | .053 | .061 | 0 of 6 | 0 of 6 | 18 | .055 | .064 | 0 of 18 | 0 of 18 |
|  | Wald, one interval more than parameters | 1 | 2 | .040 | .042 | 0 of 2 | 0 of 2 | 7 | .047 | .051 | 0 of 7 | 0 of 7 |
|  | Wald, 3 intervals | 1 | – | – | – | – | – | 6 | .055 | .061 | 0 of 6 | 0 of 6 |
|  | Wald, 3 intervals, uncorrected | 1 | – | – | – | – | – | 6 | .055 | .060 | 0 of 6 | 0 of 6 |
|  | Wald, 5 intervals | 1 | – | – | – | – | – | 6 | .061 | .080 | 2 of 6 | 0 of 6 |
|  | Wald, 5 intervals, uncorrected | 1 | – | – | – | – | – | 6 | .061 | .078 | 1 of 6 | 0 of 6 |
|  | X2*, known parameters | 1 | 4 | .058 | .066 | 0 of 4 | 0 of 4 | 2 | .060 | .072 | 0 of 2 | 0 of 2 |
|  | RMSD, refit not stated | 1 | – | – | – | – | – | 3 | .063 | .065 | 0 of 3 | 0 of 3 |
|  | X2*, analytic | 1 | 2 | .000 | .000 | 0 of 2 | 0 of 2 | 1 | .010 | .010 | 0 of 1 | 0 of 1 |
| score test | LM, 5 groups | 1 | 2 | .050 | .050 | 0 of 2 | 0 of 2 | 7 | .060 | .090 | 1 of 7 | 0 of 7 |
|  | LM, 9 groups | 1 | 2 | .070 | .080 | 1 of 2 | 0 of 2 | 7 | .060 | .110 | 1 of 7 | 1 of 7 |
|  | tails | 1 | 2 | .055 | .060 | 0 of 2 | 0 of 2 | 7 | .050 | .060 | 0 of 7 | 0 of 7 |
| two estimates | Hausman | 1 | 3 | .070 | .140 | 1 of 3 | 1 of 3 | 27 | .060 | .100 | 8 of 27 | 0 of 27 |
|  | Hausman, bootstrap covariance | 1 | 2 | .050 | .050 | 0 of 2 | 0 of 2 | 27 | .050 | .080 | 3 of 27 | 0 of 27 |
|  | IM, discrimination | 1 | 2 | .050 | .050 | 0 of 2 | 0 of 2 | 7 | .050 | .050 | 0 of 7 | 0 of 7 |
|  | IM, intercept | 1 | 2 | .050 | .050 | 0 of 2 | 0 of 2 | 7 | .050 | .060 | 0 of 7 | 0 of 7 |

The same for a factor that is not normal and for missing data, any N and number of items:

| Version | Situation | Works | Cells | Median | Highest |
|---|---|---|---|---|---|
| S-X2 | factor uniform | 1 | 18 | .061 | .225 |
| S-X2 | factor skewed | 1 | 9 | .170 | .709 |
| S-X2 | factor platykurtic | 1 | 9 | .063 | .078 |
| Wald, one interval more than parameters | missing data MCAR 0.5 | 1 | 4 | .044 | .048 |

<!-- end -->

### Items that follow the model next to items that do not

<!-- item_fit_rates.R: others -->

How often items that follow the model are rejected at .05 when other items of the test misfit: median (highest) by the share of items with misfit and N. Factor normal (or not stated), no missing data. Left out, because their median level is above .10 even without misfit: G2; Q1.

| Version | Works | Share up to .10, N up to 1,000 | Share up to .10, N above 1,000 | Share above .10 to .20, N up to 1,000 | Share above .10 to .20, N above 1,000 | Share above .20, N up to 1,000 | Share above .20, N above 1,000 |
|---|---|---|---|---|---|---|---|
| infit-t | 1 | .000 (.000) | .000 (.000) | – | – | .000 (.000) | .000 (.000) |
| outfit-t | 1 | .030 (.033) | .043 (.049) | – | – | .033 (.045) | .047 (.086) |
| Q1, refit not stated | 1 | – | – | .075 (.200) | – | .045 (.050) | – |
| S-X2 | 10 | .058 (.120) | .060 (.100) | .050 (.300) | .049 (.185) | .080 (.160) | .150 (.385) |
| S-X2, score over all factors | 3 | .087 (.740) | .090 (.220) | .092 (.118) | .097 (.128) | .092 (.125) | .098 (.263) |
| S-G2 | 2 | .080 (.170) | .160 (.200) | .080 (.130) | .135 (.230) | .100 (.130) | .160 (.190) |
| S-G2, score over all factors | 1 | .042 (.079) | .055 (.104) | .044 (.102) | .065 (.172) | .058 (.208) | .099 (.386) |
| PPC(S-X2) | 1 | .030 (.040) | .040 (.050) | .030 (.040) | .045 (.050) | – | – |
| LI | 1 | – | – | .089 (.110) | – | – | – |
| LI, pooled | 1 | – | – | .078 (.103) | – | – | – |
| S-R2 | 1 | – | – | .066 (.067) | – | – | – |
| S-R2, pooled | 1 | – | – | .050 (.058) | – | – | – |
| X2*, known parameters | 1 | .059 (.076) | .066 (.093) | .066 (.102) | .076 (.170) | – | – |
| Wald, 3 intervals | 1 | .056 (.062) | – | – | – | – | – |
| Wald, 3 intervals, uncorrected | 1 | .055 (.062) | – | – | – | – | – |
| Wald, 5 intervals | 1 | .057 (.081) | – | – | – | – | – |
| Wald, 5 intervals, uncorrected | 1 | .056 (.079) | – | – | – | – | – |
| G2*, no refit | 1 | – | – | – | – | .045 (.070) | .110 (.200) |
| PPC(RMSD) | 1 | .010 (.020) | .010 (.040) | .010 (.030) | .030 (.080) | – | – |
| X2*, no refit | 1 | – | – | – | – | .060 (.080) | .110 (.210) |
| RMSD, no refit | 1 | .003 (.028) | .001 (.001) | .010 (.085) | .001 (.002) | – | – |
| RMSD, refit not stated | 1 | .070 (.087) | .088 (.091) | – | – | .096 (.101) | .144 (.236) |
| tails | 2 | – | – | .070 (.330) | – | .050 (.050) | – |
| LM, 5 groups | 1 | .115 (.180) | .140 (.310) | .140 (.390) | .315 (.780) | – | – |
| LM, 9 groups | 1 | .135 (.450) | .265 (.920) | .170 (.580) | .460 (.990) | – | – |
| IM, discrimination | 1 | – | – | .070 (.190) | – | – | – |
| IM, intercept | 1 | – | – | .075 (.230) | – | – | – |
| Hausman | 1 | – | – | .090 (.540) | – | .135 (.140) | – |
| Hausman, bootstrap covariance | 1 | – | – | .125 (.520) | – | .100 (.130) | – |
| RISE, no refit | 1 | .006 (.016) | .006 (.019) | .013 (.049) | .011 (.048) | – | – |
| RISE, refit | 1 | – | – | .040 (.052) | .041 (.053) | – | – |

Not in the table are numbers that are means over several shares of items with misfit: S-X2 .050 (.060) in 12 cells; RISE, refit not stated .050 (.060) in 24 cells.

<!-- end -->

### Power against S-X²

<!-- item_fit_rates.R: power -->

Power of each statistic against that of S-X2 in the same conditions of the same work, for scales like ours (at most 12 items per factor, N from 200 to 1,000). Both tables hold only conditions with a normal factor (or its distribution not stated) and without missing data; the others are in neither. Power can only be compared where both keep their level: `yes` up to .075, `slightly too high` up to .10, judged by the higher of the two highest levels. A star marks a level from items that follow the model next to items with misfit, because the work prints no level without misfit for this statistic and these scales.

| Version | Work | Pairs | Higher / equal / lower | Median difference | Median power | of S-X2 | Highest level | of S-X2 | Level kept |
|---|---|---|---|---|---|---|---|---|---|
| X2*, no refit | Sueiro & Abad (2009) | 6 | 6 / 0 / 0 | +.30 | .98 | .62 | .030 | .060 | yes |
| G2*, no refit | Sueiro & Abad (2009) | 6 | 6 / 0 / 0 | +.30 | .98 | .62 | .020 | .060 | yes |
| X2*, no refit | LaHuis, Clark & O'Brien (2011) | 10 | 9 / 1 / 0 | +.24 | .99 | .67 | .020 | .020 | yes |
| X2*, no refit | Stone & Zhang (2003) | 10 | 10 / 0 / 0 | +.21 | .75 | .54 | .050 | .040 | yes |
| Wald, one interval more than parameters | Kondratek (2022) | 12 | 12 / 0 / 0 | +.19 | .50 | .30 | .042 | .048 | yes |
| IM, intercept | Ranger & Kuhn (2012) | 4 | 4 / 0 / 0 | +.10 | .43 | .25 | .050 | .050 | yes |
| tails | Ranger & Kuhn (2012) | 4 | 4 / 0 / 0 | +.07 | .37 | .25 | .060 | .050 | yes |
| RISE, refit not stated | Wells & Bolt (2008) | 6 | 4 / 1 / 1 | +.03 | .17 | .13 | .060\* | .060\* | yes |
| S-R2, pooled | Ranger & Brauer (2022) | 2 | 1 / 0 / 1 | +.02 | .26 | .24 | .058\* | .056 | yes |
| IM, discrimination | Ranger & Kuhn (2012) | 4 | 2 / 0 / 2 | +.01 | .27 | .25 | .050 | .050 | yes |
| LI | Ranger & Brauer (2022) | 2 | 0 / 0 / 2 | -.08 | .16 | .24 | .060 | .056 | yes |
| X2*, analytic | Stone & Zhang (2003) | 10 | 1 / 0 / 9 | -.09 | .38 | .54 | .000 | .040 | yes |
| S-R2 | Ranger & Brauer (2022) | 2 | 0 / 0 / 2 | -.10 | .13 | .24 | .059 | .056 | yes |
| X2*, refit | Chalmers & Ng (2017) | 6 | 6 / 0 / 0 | +.40 | .98 | .59 | .061 | .093 | slightly too high |
| tails | Ranger & Much (2020) | 2 | 2 / 0 / 0 | +.31 | .80 | .49 | .060\* | .090\* | slightly too high |
| PV-Q1* | Chalmers & Ng (2017) | 6 | 4 / 0 / 2 | +.28 | .78 | .59 | .037 | .093 | slightly too high |
| S-G2 | Sueiro & Abad (2009) | 6 | 4 / 0 / 2 | +.08 | .70 | .62 | .080 | .060 | slightly too high |
| S-G2 | Orlando & Thissen (2000) | 3 | 3 / 0 / 0 | +.02 | .54 | .52 | .090 | .070 | slightly too high |
| S-G2 | Chon, Lee & Dunbar (2010) | 6 | 5 / 1 / 0 | +.01 | .16 | .14 | .080 | .080 | slightly too high |
| S-X2, Rao-Robson | Han, Sinharay, Johnson & Liu (2023) | 6 | 0 / 0 / 6 | -.08 | .23 | .30 | .042 | .092 | slightly too high |
| PPC(S-X2) | Sinharay (2006) | 6 | 0 / 0 / 6 | -.16 | .21 | .36 | .030 | .090 | slightly too high |
| PV-Q1 | Chalmers & Ng (2017) | 6 | 0 / 0 / 6 | -.19 | .24 | .59 | .004 | .093 | slightly too high |

Left out, because one of the two is above .10 in these scales: G2 (Orlando & Thissen, 2000; Sueiro & Abad, 2009; Chon, Lee & Dunbar, 2010; Kang & Chen, 2008; Wells & Bolt, 2008); Q1 (Orlando & Thissen, 2000; Chalmers & Ng, 2017; Sueiro & Abad, 2009); LI, pooled (Ranger & Brauer, 2022); G2*, no refit (Chon, Lee & Dunbar, 2010); X2*, no refit (Chon, Lee & Dunbar, 2010); S-G2, score over all factors (Zhang, Wang & Tao, 2018); Hausman (Ranger & Much, 2020).

The same for larger or smaller N and longer scales:

| Version | Work | Pairs | Higher / equal / lower | Median difference | Median power | of S-X2 | Highest level | of S-X2 | Level kept |
|---|---|---|---|---|---|---|---|---|---|
| X2*, refit | Chalmers & Ng (2017) | 18 | 17 / 1 / 0 | +.34 | 1.00 | .66 | .064 | .067 | yes |
| PV-Q1* | Chalmers & Ng (2017) | 18 | 16 / 2 / 0 | +.34 | 1.00 | .66 | .050 | .067 | yes |
| Wald, one interval more than parameters | Kondratek (2022) | 51 | 49 / 2 / 0 | +.21 | .87 | .63 | .051 | .050 | yes |
| X2*, no refit | Stone & Zhang (2003) | 35 | 35 / 0 / 0 | +.21 | .80 | .53 | .060 | .060 | yes |
| RISE, refit | Liang, Wells & Hambleton (2014) | 24 | 19 / 5 / 0 | +.20 | .87 | .42 | .053\* | .064\* | yes |
| RISE, refit not stated | Wells & Bolt (2008) | 18 | 18 / 0 / 0 | +.20 | .36 | .14 | .060\* | .060\* | yes |
| PV-Q1 | Chalmers & Ng (2017) | 18 | 14 / 1 / 3 | +.20 | .91 | .66 | .022 | .067 | yes |
| X2*, no refit | LaHuis, Clark & O'Brien (2011) | 20 | 16 / 4 / 0 | +.15 | 1.00 | .78 | .030 | .030 | yes |
| G2*, no refit | Sueiro & Abad (2009) | 21 | 12 / 9 / 0 | +.14 | 1.00 | .84 | .040 | .060 | yes |
| X2*, no refit | Sueiro & Abad (2009) | 21 | 12 / 9 / 0 | +.13 | 1.00 | .84 | .050 | .060 | yes |
| tails | Ranger & Kuhn (2012) | 8 | 6 / 2 / 0 | +.08 | .91 | .72 | .060 | .060 | yes |
| S-G2 | Chon, Lee & Dunbar (2010) | 30 | 29 / 1 / 0 | +.03 | .16 | .14 | .070 | .060 | yes |
| Wald, 3 intervals | Liao, van Rijn & Sinharay (2025) | 42 | 30 / 4 / 8 | +.03 | .12 | .08 | .061 | .050 | yes |
| Wald, 3 intervals, uncorrected | Liao, van Rijn & Sinharay (2025) | 42 | 29 / 5 / 8 | +.02 | .12 | .08 | .060 | .050 | yes |
| IM, intercept | Ranger & Kuhn (2012) | 8 | 5 / 2 / 1 | +.02 | .81 | .72 | .060 | .060 | yes |
| S-G2 | Sueiro & Abad (2009) | 21 | 7 / 9 / 5 | .00 | .83 | .84 | .070 | .060 | yes |
| S-X2, Rao-Robson | Han, Sinharay, Johnson & Liu (2023) | 30 | 0 / 1 / 29 | -.04 | .31 | .35 | .054 | .074 | yes |
| X2*, analytic | Stone & Zhang (2003) | 5 | 0 / 0 / 5 | -.10 | .71 | .81 | .010 | .060 | yes |
| IM, discrimination | Ranger & Kuhn (2012) | 8 | 4 / 0 / 4 | -.27 | .28 | .72 | .050 | .060 | yes |
| RMSD, refit not stated | Köhler, Robitzsch & Hartig (2020) | 18 | 17 / 1 / 0 | +.40 | .79 | .24 | .065 | .079 | slightly too high |
| outfit-t | Köhler, Robitzsch & Hartig (2020) | 18 | 10 / 0 / 8 | +.05 | .35 | .24 | .001 | .079 | slightly too high |
| Wald, 5 intervals | Liao, van Rijn & Sinharay (2025) | 42 | 35 / 5 / 2 | +.05 | .16 | .08 | .080 | .050 | slightly too high |
| Wald, 5 intervals, uncorrected | Liao, van Rijn & Sinharay (2025) | 42 | 35 / 5 / 2 | +.05 | .15 | .08 | .078 | .050 | slightly too high |
| G2 | Wells & Bolt (2008) | 9 | 6 / 1 / 2 | +.03 | .18 | .14 | .090\* | .060\* | slightly too high |
| PPC(S-X2) | Sinharay (2006) | 22 | 0 / 8 / 14 | -.02 | .92 | .95 | .050 | .080 | slightly too high |
| infit-t | Köhler, Robitzsch & Hartig (2020) | 18 | 0 / 0 / 18 | -.24 | .00 | .24 | .000 | .079 | slightly too high |

Left out, because one of the two is above .10 in these scales: Q1 (Chalmers & Ng, 2017; Orlando & Thissen, 2000; Sueiro & Abad, 2009); G2 (Kang & Chen, 2008; Orlando & Thissen, 2000; Chon, Lee & Dunbar, 2010; Sueiro & Abad, 2009; Liang, Wells & Hambleton, 2014); Hausman (Ranger & Much, 2020); Hausman, bootstrap covariance (Ranger & Much, 2020); S-G2 (Orlando & Thissen, 2000); tails (Ranger & Much, 2020); G2*, no refit (Chon, Lee & Dunbar, 2010); X2*, no refit (Chon, Lee & Dunbar, 2010); S-G2, score over all factors (Zhang, Wang & Tao, 2018); Q1, refit not stated (Ranger & Much, 2020).

<!-- end -->

## Map of the evidence

<!-- item_fit_rates.R: map -->

Number of works that studied a statistic of the family (columns) in the situation (lines); in brackets the number of our own simulation studies, which are not in the first number. A number in a line does not mean that the situation was combined with the others, say 5 items with N = 250. What a work does not state is not counted, except that a factor without a stated distribution counts as normal.

|   | Situation | estimated score | plausible values | sum score | posterior | score test | two estimates | smoothed curve | cumulated, largest |
|---|---|---|---|---|---|---|---|---|---|
| Items per factor | up to 5 | 1 | – (3) | 4 (1) | 1 (1) | 1 (1) | 1 | – | – (1) |
|  | 6 to 12 | 11 | 1 (3) | 21 (1) | 11 (1) | 3 (1) | 1 | 2 | – (1) |
|  | more than 12 | 16 | 1 | 27 | 14 | 3 | 2 | 4 | – |
| N | up to 300 | 3 | – (3) | 5 (1) | 3 (1) | 2 (1) | 2 | 2 | – (1) |
|  | 301 to 1,000 | 16 | 1 (3) | 27 (1) | 17 (1) | 4 (1) | 2 | 4 | – (1) |
|  | more than 1,000 | 9 | – | 20 | 13 | 2 | 2 | 3 | – |
| Answers | two categories | 13 | 1 (2) | 21 (1) | 13 (1) | 4 (1) | 2 | 4 | – (1) |
|  | three or more categories | 5 | – (3) | 9 (1) | 8 (1) | – (1) | – | 1 | – (1) |
|  | continuous | – | – (3) | – | – (1) | – (1) | – | – | – (1) |
| Structure | one factor | 16 | 1 (3) | 25 (1) | 17 (1) | 4 (1) | 2 | 4 | – (1) |
|  | several factors | – | – (1) | 5 | – | 1 | 1 | – | – |
|  | several groups | – | – (1) | – | 1 | – | – | – | – |
| Factor | normal | 16 | 1 (3) | 27 (1) | 17 (1) | 4 (1) | 2 | 4 | – (1) |
|  | not normal | 1 | – (1) | 3 (1) | 1 (1) | – (1) | – | 1 | – (1) |
| Data | complete | 15 | 1 (3) | 26 (1) | 14 (1) | 4 (1) | 2 | 3 | – (1) |
|  | missing | 1 | – (1) | 2 | 2 | – | – | – | – |
| Estimator | ML | 15 | 1 (3) | 24 | 14 (1) | 4 (1) | 2 | 2 | – (1) |
|  | Bayes | – | – | 2 | – | – | – | – | – |
|  | WLSMV | – | – (3) | – (1) | – (1) | – (1) | – | – | – (1) |
| Items with misfit | none | 11 | 1 (3) | 22 (1) | 13 (1) | 3 (1) | 2 | 1 | – (1) |
|  | up to 20% | 8 | 1 (3) | 19 (1) | 12 (1) | 4 (1) | 2 | 4 | – (1) |
|  | more than 20% | 9 | – (3) | 19 (1) | 10 (1) | 1 (1) | 1 | 2 | – (1) |
| p-value | from a distribution, no simulation | 14 | 1 | 26 (1) | 4 | 4 | 2 | – | – |
|  | simulated, parameters fixed | – | – (1) | 1 | 8 | – | – | 1 | – (1) |
|  | simulated, model fitted again | – | 1 (3) | – | 2 (1) | – (1) | 1 | 1 | – (1) |
|  | none, only a size | 2 | – | 1 | 6 | – | – | 1 | – |

<!-- end -->

## Works and their relevance

The grades are explained in [README.md](README.md); files and citations are in `dev/sources.md`, section D4. Every core and context work has its breakdown at the end of this document. Robins et al. (2000), used for the reference distribution, belongs to section E2 of the map and is described there.

### Core (31)

| Work | Title | For which question |
|---|---|---|
| [Stone (2000)](#stone-2000) | Monte Carlo based null distribution for an alternative goodness-of-fit test statistic in IRT models | Statistic and reference; the source of the chi-square from posterior expectations (`X2*`) |
| [Stone (2003)](#stone-2003) | Empirical power and type I error rates for an IRT fit statistic that considers the precision of ability estimates | Statistic; factor that is not normal; 6 and 12 items |
| [Stone & Zhang (2003)](#stone--zhang-2003) | Assessing goodness of fit of item response theory models: A comparison of traditional and alternative procedures | Statistic; posterior expectations against S-X² |
| [LaHuis, Clark & O'Brien (2011)](#lahuis-clark--obrien-2011) | An examination of item response theory item fit indices for the graded response model | Statistic; ordinal items |
| [Chon, Lee & Dunbar (2010)](#chon-lee--dunbar-2010) | A comparison of item fit statistics for mixed IRT models | Statistic; binary and ordinal items, 10 and more |
| [Sueiro & Abad (2009)](#sueiro--abad-2009) | Bondad de ajuste en ítems politómicos: tasas de error tipo I y potencia de tres índices de ajuste | Statistic; ordinal items |
| [Chalmers & Ng (2017)](#chalmers--ng-2017) | Plausible-value imputation statistics for detecting item misfit | Statistic and reference; the present test of `item_fit()` |
| [Köhler, Robitzsch & Hartig (2020)](#köhler-robitzsch--hartig-2020) | A bias-corrected RMSD item fit statistic: An evaluation and comparison to alternatives | Statistic, reference and size (RMSD) |
| [Robitzsch (2022)](#robitzsch-2022) | Statistical properties of estimators of the RMSD item fit statistic | Size; bias of the RMSD |
| [Kim, Cai & Kim (2026)](#kim-cai--kim-2026) | Evaluation of item fit with output from the EM algorithm: RMSD index based on posterior expectations | Size (limits for the RMSD); reference without refitting; missing data |
| [Wells & Bolt (2008)](#wells--bolt-2008) | Investigation of a nonparametric procedure for assessing goodness-of-fit in item response theory | Statistic; kernel smoothing (`RISE`) |
| [Liang, Wells & Hambleton (2014)](#liang-wells--hambleton-2014) | An assessment of the nonparametric approach for evaluating the fit of item response models | Statistic; factor that is not normal |
| [Sueiro & Abad (2011)](#sueiro--abad-2011) | Assessing goodness of fit in item response theory with nonparametric models: A comparison of posterior probabilities and kernel-smoothing approaches | Statistic; posterior expectations against kernel smoothing |
| [Kondratek (2022)](#kondratek-2022) | Item-fit statistic based on posterior probabilities of membership in ability groups | Statistic and reference without simulation; missing data |
| [Liao, van Rijn & Sinharay (2025)](#liao-van-rijn--sinharay-2025) | An evaluation of item fit based on generalized residual item response functions | Statistic and reference without simulation |
| [Glas (1999)](#glas-1999) | Modification indices for the 2-PL and the nominal response model | Statistic; score tests of one item |
| [Glas & Suárez-Falcón (2003)](#glas--suárez-falcón-2003) | A comparison of item-fit statistics for the three-parameter logistic model | Statistic; several items with misfit |
| [Ranger & Kuhn (2012)](#ranger--kuhn-2012) | Assessing fit of item response models using the information matrix test | Statistic; 5 items; several items with misfit |
| [Ranger & Much (2020)](#ranger--much-2020) | Analyzing the fit of IRT models with the Hausman test | Statistic and reference without simulation |
| [Orlando & Thissen (2000)](#orlando--thissen-2000) | Likelihood-based item-fit indices for dichotomous item response theory models | Statistic; the source of S-X² |
| [Orlando & Thissen (2003)](#orlando--thissen-2003) | Further investigation of the performance of S-X²: An item fit index for use with dichotomous item response theory models | Statistic; does the worst item come first? |
| [Han, Sinharay, Johnson & Liu (2023)](#han-sinharay-johnson--liu-2023) | The standardized S-X² statistic for assessing item fit | Reference of S-X² |
| [Kang & Chen (2008)](#kang--chen-2008) | Performance of the generalized S-X² item fit index for polytomous IRT models | Statistic; ordinal items; 5 items |
| [Kang & Chen (2011)](#kang--chen-2011) | Performance of the generalized S-X² item fit index for the graded response model | Statistic; ordinal items; 5 items; factor that is not normal |
| [Ranger & Brauer (2022)](#ranger--brauer-2022) | On the generalized S − X²-test of item fit: Some variants, residuals, and a graphical visualization | Reference without simulation; ordinal items; 5 items |
| [Zhang & Stone (2008)](#zhang--stone-2008) | Evaluating item fit for multidimensional item response models | Several factors |
| [Zhang, Wang & Tao (2018)](#zhang-wang--tao-2018) | Assessing item-level fit for higher order item response theory models | Several factors (second-order model) |
| [Su, Wang & Weiss (2021)](#su-wang--weiss-2021) | Performance of the S-χ² statistic for the multidimensional graded response model | Several factors; ordinal items |
| [Zhang & Wang (2022)](#zhang--wang-2022) | Modified item-fit indices for dichotomous IRT models with missing data | Missing data |
| [Sinharay (2006)](#sinharay-2006) | Bayesian item fit analysis for unidimensional item response theory models | Reference without refitting |
| [Monroe (2021)](#monroe-2021) | Testing latent variable distribution fit in IRT using posterior residuals | Factor that is not normal |

### Context (25)

| Work | Title | What we need from it |
|---|---|---|
| [Yen (1981)](#yen-1981) | Using simulation results to choose a latent trait model | Definition of Q1, on which the present statistic rests |
| [Stone & Hansen (2000)](#stone--hansen-2000) | The effect of errors in estimating ability on goodness-of-fit tests for IRT models | Why estimated scores need a simulated reference |
| [von Davier & Bezirhan (2023)](#von-davier--bezirhan-2023) | A robust method for detecting item misfit in large-scale assessments | Size; RMSD of an item compared with those of the other items, for tests with many items |
| [Buchholz & Hartig (2019)](#buchholz--hartig-2019) | Comparing attitudes across groups: An IRT-based item-fit statistic for the analysis of measurement invariance | Values of the RMSD in a scale of 5 ordinal items; its subject is invariance over 50 groups |
| [Köhler et al. (2021)](#köhler-et-al-2021) | A semiparametric approach for item response function estimation to detect item misfit | A method without a p-value that needs large samples |
| [Haberman, Sinharay & Chon (2013)](#haberman-sinharay--chon-2013) | Assessing item fit for unidimensional item response theory models using residuals from estimated item response functions | Residuals at single points, no test of an item |
| [Louis (1982)](#louis-1982) | Finding the observed information matrix when using the EM algorithm | Formula of the score, needed only if a score test is chosen |
| [Rayner, Thas & Best (2009)](#rayner-thas--best-2009) | Smooth tests of goodness of fit: Using R | Theory of smooth tests, needed only if one is chosen |
| [Li & Rupp (2011)](#li--rupp-2011) | Performance of the S − χ² statistic for full-information bifactor models | What S-X² does not show if the structure of the factors is wrong |
| [Lee & Jung (2026)](#lee--jung-2026) | Evaluation of residual-based fit statistics for item response theory models in the presence of non-responses | Missing data; its tables of results are not in the PDF |
| [Johansson (2025)](#johansson-2025) | Detecting item misfit in Rasch models | Several items with misfit; its tests hold for Rasch models only |
| [Li & Cai (2018)](#li--cai-2018) | Summed score likelihood–based indices for testing latent variable distribution fit in item response theory | A test of the distribution of the factor |
| [Smits, Öğreden, Garnier-Villarreal, Terwee & Chalmers (2020)](#smits-öğreden-garnier-villarreal-terwee--chalmers-2020) | A study of alternative approaches to non-normal latent trait distributions in item response theory models used for health outcome measurement | Estimating the distribution of the factor; ordinal items |
| [Wall, Guo & Amemiya (2012)](#wall-guo--amemiya-2012) | Mixture factor analysis for approximating a nonnormally distributed continuous latent factor with continuous and dichotomous observed variables | Estimating the distribution of the factor; continuous and binary items |
| [Woods & Thissen (2006)](#woods--thissen-2006) | Item response theory with estimation of the latent population distribution using spline-based densities | A skewed factor for simulations, and what the assumption of a normal one does to binary items |
| [Ma & Genton (2010)](#ma--genton-2010) | Explicit estimating equations for semiparametric generalized linear latent variable models | Statistics that do not depend on the distribution of the factor |
| [Molenaar, Dolan & Verhelst (2010)](#molenaar-dolan--verhelst-2010) | Testing and modelling non-normality within the one-factor model | Skewed factor against curved items |
| [Smits, Timmerman & Stegeman (2016)](#smits-timmerman--stegeman-2016) | Modelling non-normal data: The relationship between the skew-normal factor model and the quadratic factor model | Skewed factor against curved items |
| [Bauer (2005)](#bauer-2005) | The role of nonlinear factor-to-indicator relationships in tests of measurement equivalence | Curved continuous items |
| [Ferrando (2004)](#ferrando-2004) | Kernel-smoothing estimation of item characteristic functions for continuous personality items: An empirical comparison with the linear and the continuous-response models | Curves of single continuous items in real data |
| [Yalcin & Amemiya (2001)](#yalcin--amemiya-2001) | Nonlinear factor analysis as a statistical method | Curved continuous items |
| [Hessen & Dolan (2009)](#hessen--dolan-2009) | Heteroscedastic one-factor models and marginal maximum likelihood estimation | Residual variance that changes with the factor, the other misfit of a continuous item |
| [Sinharay & Haberman (2014)](#sinharay--haberman-2014) | How often is the misfit of item response theory models practically significant | Consequences of misfit |
| [Fährmann et al. (2022)](#fährmann-et-al-2022) | Practical significance of item misfit and its manifestations in constructs assessed in large-scale studies | Consequences of misfit; short questionnaires |
| [Sinharay & Monroe (2025)](#sinharay--monroe-2025) | Assessment of fit of item response theory models: A critical review of the status quo and some future directions | The newest review of the field |

### Not relevant (8)

These works are left out of the review.

| Work | Title | Why not |
|---|---|---|
| van Rijn, Sinharay, Haberman & Johnson (2016) | Assessment of fit of item response theory models used in large-scale educational survey assessments | Large surveys with thousands of persons; residuals at single points, no test of an item |
| Falk & Monroe (2018) | On Lagrange multiplier tests in multidimensional item response theory: Information matrices and model misspecification | Tests of omitted cross-loadings, not of the form of an item curve. May serve `modification_indices()` |
| Guastadisegni, Cagnone, Moustaki & Vasdekis (2022) | Use of the Lagrange multiplier test for assessing measurement invariance under model misspecification | Tests of differences between groups, not of the form of an item curve. May serve `constraint_tests()` |
| Kreiner (2011) | A note on item–restscore association in Rasch models | For Rasch models only, and without a simulation |
| Mooijaart & Satorra (2009) | On insensitivity of the chi-square model test to nonlinear misspecification in structural equation models | Relations between factors; Bauer (2005) shows the same for items |
| Mooijaart & Satorra (2012) | Moment testing for interaction terms in structural equation modeling | Interactions between factors; curved items are not treated |
| Ames & Penfield (2015) | An NCME instructional module on item-fit statistics for item response theory models | A teaching text without results of its own and with errors in its examples |
| Thissen (2013) | The meaning of goodness-of-fit tests: Commentary on "Goodness-of-fit assessment of item response theory models" | A comment on tests of the whole model, nothing on a test of an item |

## The works one by one

The form of a breakdown is described in [README.md](README.md). The works stand under the subtopic for which they matter most.

### Statistics and their comparison

#### Orlando & Thissen (2000)

- **Title:** Likelihood-based item-fit indices for dichotomous item response theory models.
- **Question:** Do fit indices that group persons by the number-correct score keep their level and find misfit better than indices that group by estimated θ?
- **Statistics:**
  - `S-X2` (Eq. 13, p. 54): Σ over scores k = 1 to n − 1 of N_k (O_ik − E_ik)² / (E_ik (1 − E_ik)); n items, O and E the observed and expected proportions of correct answers to item i in score group k. Scores 0 and n are left out because O is fixed there.
  - `S-G2` (Eq. 14, p. 54): 2 Σ N_k [O ln(O/E) + (1 − O) ln((1 − O)/(1 − E))] over the same groups.
  - E_ik = ∫T_i S*i_(k−1) φ dθ / ∫S_k φ dθ (Eq. 12, p. 54); T_i is the item curve, S_k the likelihood of score k on all items, S*i the same without item i, φ the density of θ. Rectangular quadrature, equally spaced from −4.5 to 4.5.
  - Recursion (Lord & Wingersky, 1984; Thissen et al., 1995): start with S_0 = 1 − T_1 and S_1 = T_1; add one item at a time, S_k = T_i S*_(k−1) + (1 − T_i) S*_k, with S_0 = (1 − T_i) S*_0 and S_i = T_i S*_(i−1) at the ends (Eqs. 6–11, p. 53).
  - Collapsing (p. 56): score groups are merged from both ends toward the middle until all expected counts are large enough; observed counts are merged alike. The minimum is 1.
  - df = groups left after merging − number of item parameters (p. 56). The authors say that the df is unclear because the items' tables depend on each other (p. 52).
  - `Q1` and `G2` (their Q1-X², Q1-G²): persons ordered by MAP estimate into 10 intervals of about 100; E is the model value at the median MAP of the interval (p. 55). df = groups left − item parameters (p. 56). Yen's original uses the mean predicted probability (p. 51).
- **Design:**
  - Fitted: 1PL, 2PL, 3PL in MULTILOG, with priors on all item parameters (p. 55). One factor, binary items. The distribution of θ in the data is not stated.
  - N = 1,000; 10, 40, 80 items; 100 replications per cell, 18 cells (p. 54).
  - Items drawn at random: a lognormal(0, .5), b N(0, 1), c logit-normal(−1.1, .5) (pp. 54–55).
  - Level: fitted model equals generating model. Power: 1PL fitted to 2PL or 3PL data, 2PL fitted to 3PL data (Fig. 1, p. 55). So the whole test follows the more complex model.
- **Reference:** chi-square; no simulation, no refit.
- **Results:**
  - Level (Table 1, p. 57): S-X² .04–.07 (mean .054) in all nine cells. S-G² .05–.13, above .10 with 80 items (.12–.13). Q1 .06–.96 and G² .10–.97; with 10 items .95–.96 and .96–.97.
  - Power of S-X² (Table 1): 1PL fitted to 3PL data .52–.58; 1PL to 2PL data .46–.57; 2PL to 3PL data .11–.13. The authors see no effect of test length (p. 58). The power of the other three indices is not useful because their level is inflated (p. 58).
  - S-X² depends on which item it is (Table 2, p. 59; not in the CSV). 1PL to 2PL data: .69–.89 for slopes in the outer quartiles, .05–.33 in the middle ones. 1PL to 3PL data: .64–.95 in the top slope quartile, .09–.47 in the second. 2PL to 3PL data: .07–.09 for easier and .15–.17 for harder items.
  - Misfit where θ is sparse is hard to find: the item of Fig. 4 (2PL fitted to 3PL data, p. 62) is not flagged, while that of Fig. 2 is flagged although much of its misfit is at the extremes (p. 61).
  - Sparse cells (p. 56): in preliminary runs (not tabulated) S-X² did reasonably well with a minimum of 1, S-G² did not. A minimum of 4 helped S-G² somewhat but left too few groups for a positive df for several items. The authors think that a much larger N than 1,000 would be needed to use a minimum of 5 with S-G² (p. 61).
  - Moments (p. 57–58; details only in Orlando, 1997): the chi-square approximation of S-X² improved with test length and was worse for the 3PL.
- **Short tests:** the shortest test has 10 items. There S-X² keeps its level; Q1 and G² are judged unfit for 10 items (p. 60). Nothing is said about fewer than 10 items.
- **Limits:**
  - The authors test their own statistics.
  - One N. They say that other N, smaller ones with sparse cells above all, and tests over 80 items are open, as are multidimensionality and non-monotone curves (pp. 62–63).
  - No item follows the fitted model next to misfitting ones, so false alarms beside misfit are not studied. All items misfit, to very different degrees.
  - Q1 and G² are the authors' versions (p. 60 notes that the computation differs from earlier studies).
  - The text refers to Table 1 for the result on b under 3PL and 2PL (p. 60); it is in Table 2. Page 58 says that in almost all cases low b gives more rejections in the third and fourth slope quartile; in the third this holds only for 40 items (Table 2).
- **For lavDiag:**
  - (inference) S-X² is the natural baseline for binary items; its level at N = 1,000 is good from 10 items on. The paper says nothing about N = 200–500 or 3–9 items.
  - (inference) The df shown with the examples (Figs. 2–4: 8, 51, 26) fit "one parameter for the 1PL, two for the 2PL", and show that many score groups are merged in long tests (51 df with 80 items).
  - (inference) Q1 with a chi-square reference is unusable for short tests, as for grouping by point estimates in general.
  - (inference) The derivation needs local independence and one θ: with several factors it applies factor by factor at best, and it has no form for continuous items or missing answers.
- **Checked:** 2027-01-01, every number of Table 1, the ranges from Table 2 and the text of pp. 52–61.

#### Kang & Chen (2008)

- **Title:** Performance of the generalized S-X² item fit index for polytomous IRT models.
- **Question:** Does S-X², generalized to ordinal items, keep its level and find misfit under partial credit type models?
- **Statistics:**
  - `S-X2` (Eqs. 5–6, p. 394): Σ over scores k = Z_i to F − Z_i and categories z = 0 to Z_i of N_k (O_ikz − E_ikz)² / E_ikz; Z_i the top score of item i, F the top test score. E_ikz = ∫P_i(z|θ) f*i(k − z|θ) φ(θ) dθ / ∫f(k|θ) φ(θ) dθ, with f the score distribution and f*i the one without item i (generalized recursion of Thissen et al., 1995).
  - Extreme scores (pp. 394, 396): 0 and F are excluded. Scores below Z_i join group Z_i and scores above F − Z_i join F − Z_i, because some categories are impossible there. K_i = F − 2Z_i + 1 groups.
  - Collapsing (p. 396): not whole score groups but neighbouring categories within a group, until each expected count is at least 1; no order is given (the example joins the top categories to category 2). The authors reject merging score groups because their example item would keep only two groups.
  - df = K_i Z_i − m − C_i; m item parameters, C_i merged categories (p. 396). Example: 33 × 4 − 5 − 61 = 66. Without subtracting m the test was slightly more conservative in a preliminary comparison (mean differences .004–.006; pp. 400–401).
  - `G2` of PARSCALE (Eq. 2, p. 393): likelihood ratio over groups of θ estimates, model value at the group mean; groups merged to expected values of at least 5; df not reduced by m (pp. 393, 400). The appendix code asks for 10 groups.
- **Design:**
  - Fitted: rating scale (RSM), partial credit (PCM), generalized partial credit (GPCM) in PARSCALE, marginal maximum likelihood, 100 EM cycles, 40 quadrature points (p. 398; appendix). One factor, no missing data mentioned.
  - 5, 10, 20 items, all with 5 categories; N = 500, 1,000, 2,000, 5,000; θ from N(0, 1); 100 replications, new items each time (p. 397).
  - GPCM items: slopes lognormal(0, .5²); step parameters normal with SD .5 and means −1.5, −.5, .5, 1.5 (p. 397).
  - Misfit: a simpler model fitted than the generating one (PCM data/RSM, GPCM data/RSM, GPCM data/PCM; Fig. 1, p. 398). All items of a power test misfit.
  - Some misfitted runs did not converge and were left out; at worst 24 of 100 (20 items, N = 2,000, PCM fitted to GPCM data) (p. 398).
- **Reference:** chi-square; no simulation, no refit.
- **Results:**
  - Level of S-X² (Table 2, p. 399): .040–.065 except 20 items at N = 500 (.095, .098, .126). Mean over 36 cells .058; 3 cells above .075, 1 above .10.
  - Level of G² (Table 2): 5 items .31–1.00; 10 items .034–.926; 20 items .015–.213, and .015–.061 up to N = 1,000.
  - Power of S-X² (Table 3, p. 400), at N = 500 / 1,000 / 2,000 / 5,000 over the three lengths: PCM/RSM .29–.37 / .47–.61 / .67–.81 / .89–.94; GPCM/RSM .57–.62 / .74–.83 / .89–.94 / .97–.98; GPCM/PCM .25–.34 / .41–.46 / .55–.63 / .714–.755. GPCM/RSM is highest in all 12 cells.
  - Longer tests do not help: 5 items beat 20 items in 11 of 12 comparisons at the same N and model pair.
  - Authors on N (pp. 402–403): 1,000 is adequate for GPCM/RSM; 2,000 or more for PCM/RSM (with 20 items it is .67 there); 5,000 for GPCM/PCM to exceed .7.
  - Null distribution (pp. 401–402; Fig. 2): the df vary between replications with the merging (25–47 for 5 items, N = 5,000; 25–172 for 20 items, N = 500). At the most frequent df, moments and Q-Q plot are near chi-square with 5 items (mean 41.0 at df 42); with 20 items and N = 500 the mean is 107.6 at df 102.
- **Items and persons:** the authors call the index promising and superior to G² for 5 and 10 items (p. 403), and blame the inflation with 20 items and N = 500 on sparse expected counts (p. 401). They state no minimum N or test length. The smallest test they ran has 5 items, the smallest N is 500.
- **Limits:**
  - All items misfit in the power study; the authors name partly misfitting tests, other numbers of categories, non-normal θ and mixed formats as open (p. 403).
  - The graded response model is not studied.
  - G² power is left blank where its level is called considerably inflated (Table 3 note), but the rule is not applied evenly: 6 of the 14 printed values belong to cells with a level above .075, two of them above .10 (.213 and .118 at 20 items, N = 5,000).
  - Preliminary df comparison is reported only as mean differences.
- **For lavDiag:**
  - (inference) For 5 ordinal items and N = 500–1,000, S-X² keeps its level under these models, with a normal θ.
  - (inference) Power against a wrong discrimination (PCM fitted to GPCM data) is low at our N: .25–.46.
  - (inference) Merging categories within score groups is the rule to reproduce; the paper leaves the order open, so implementations can differ.
  - (inference) Nothing is shown about N = 200, 3 or 4 items, or categories other than 5.
- **Checked:** 2027-01-01, every number of Tables 2 and 3 and the text of pp. 393–403.

#### Kang & Chen (2011)

- **Title:** Performance of the generalized S-X² item fit index for the graded response model.
- **Question:** Does S-X² for ordinal items keep its level and find a misfitting item under the graded response model?
- **Statistics:** `S-X2` (pp. 89–90):
  - Persons are grouped by the sum score k. For each group and category z of item i, observed and expected proportions are compared: Σ_k Σ_z N_k (O − E)² / E, with k from Z to F − Z (Eq. 1, p. 90). Z is the top item score, F the top test score.
  - E comes from the model curve of the item and the score distribution of the other items, integrated over θ (Eq. 2, p. 90; recursion of Thissen et al., 1995).
  - Sparse cells: scores below Z are collapsed into group Z, scores above F − Z into group F − Z. Within a group, adjacent categories are merged until the expected frequency is at least 1. The order of merging is not given.
  - df = (F − 2Z + 1)Z − m − C; m item parameters, C merged cells (p. 90).
- **Design:**
  - Fitted: graded response model, MULTILOG 7.03, EM (p. 92). One factor, no missing data mentioned. 100 replications.
  - Level: 5, 10, 20 items; N = 500, 1,000, 2,000; 3 or 5 categories; θ from N(0,1) or U(−3,3) (pp. 90–91).
  - Power: 5 categories, θ normal only, exactly one misfitting item per test (pp. 91–92).
  - M-type item: it measures a second factor that is uncorrelated with the first (two-dimensional graded response model, Eq. 3, p. 92).
  - D-type item: every boundary curve is a step function with two steps (0, .5, 1) instead of the logistic curve (Fig. 2, p. 92; reading of the figure: steps 0.7 below and above the threshold). Fixed parameters: slope 2, thresholds −2.1, −0.7, 0.7, 2.1.
  - Extra power study: N = 5,000, 10,000, 20,000 (p. 95).
- **Reference:** chi-square with the df above. No simulation and no refit for the p-value.
- **Results:**
  - Level, θ normal: .030–.078, except .203 with 20 items, 5 categories, N = 500 (Table 1, p. 93). With 3 categories there it is .071.
  - Level, θ uniform: .036–.225. At N = 500 it reaches .080 (5 items), .120 (10) and .225 (20), all with 5 categories. At N = 2,000 it is .042–.062 (Table 1).
  - The authors tie the inflation to many score groups for the sample size (p. 92).
  - Power, D-type: N = 500: .11 (5 items), .28 (10). N = 1,000: .18, .32, .83 (5, 10, 20 items). N = 2,000: .41, .64, .97. Not reported for 20 items at N = 500 because the level is inflated (Table 2, p. 93).
  - Power, M-type: .05–.13 up to N = 2,000; .73–.74 only at N = 20,000 (Tables 2 and 5, pp. 93, 96).
  - Fitting items next to the misfitting one: .038–.085 up to N = 2,000 (Table 2). With 5 items they reach .130 and .185 (D-type, N = 10,000 and 20,000) and .115 (M-type, N = 20,000) (Table 5, p. 96).
- **Limits:**
  - One misfitting item only; no power for 3 categories or for a non-normal θ (pp. 95–96).
  - D-type misfit is one fixed, extreme shape.
  - 100 replications: one power value rests on 100 tests.
  - Text and table differ in one value (.650 on p. 94, .640 in Table 2), and Table 1 marks .064 as outside its interval of .031 to .069.
- **For lavDiag:**
  - (inference) With 5–10 ordinal items and N = 500–1,000, S-X² finds even a step-shaped item in only .11–.32 of cases. It is a weak baseline there.
  - (inference) An item of a second, unrelated factor is practically invisible to S-X² in our range of N.
  - (inference) A simulated reference should remove the inflation from sparse cells; the paper does not study this.
- **Checked:** 2027-01-01, every number and every claim.

#### Stone & Zhang (2003)

- **Title:** Assessing goodness of fit of item response theory models: A comparison of traditional and alternative procedures.
- **Question:** How do three newer item-fit procedures compare in level, power and practical demands (with Bock's statistic as a reference)?
- **Statistics:**
  - `S-X2` (Orlando & Thissen, pp. 334–335, program GOODFIT): observed and expected proportions by total score, collapsed to expected
    counts of at least 1 (p. 338), chi-square with df printed as T − m (T score categories, m item parameters).
  - `X2*` (Stone, pp. 335–336): posterior pseudo-counts, 11 points in −2 to 2, .0000001 added to empty cells, 200 resamples (p. 338);
    X²*/γ against chi-square with ν − m df. The resamples use the estimated parameters; no refit is described.
  - `X2*` with the analytic null distribution of Donoghue & Hombo ("QDH", pp. 336–337): the same statistic as a weighted sum of chi-squares
    over response patterns (Davies, 1980). It treats item parameters as known. Only 10 items (computing time).
  - Bock (1972), a `Q1`-type statistic with the median of θ estimates in each group, chi-square (p. 332); number of groups not stated.
- **Design:**
  - Fitted: 1PL or 2PL in MULTILOG, parameters estimated in every dataset (p. 339); binary items; one factor; θ from N(0,1).
  - 10, 20, 40 items (b from −2 to 2, slopes 1.2 and 2.2 with D = 1, ten items copied, p. 338); N = 500, 1,000, 2,000. 100, 50, 25 datasets,
    so 100 tests per base item; rates are means over items. Each statistic had its own datasets (p. 339).
  - Misfit of the whole test: 2PL data with 1PL fitted; 3PL data (c = .25 for 8 of 10 items) with 1PL or 2PL fitted.
  - Misfit of two items: after estimation the slope is lowered by .5 (items a = 1.2, b = −1 and a = 2.2, b = 0) or the threshold by .25
    (a = 1.2, b = 0 and a = 2.2, b = −1) in the computation of the statistic; the data follow the 2PL model (p. 339).
- **Reference:** as under Statistics; no refit.
- **Results** (.05):
  - Level (Table 1, p. 342): S-X² .04–.06, Stone .03–.06, Donoghue and Hombo .00–.01 (10 items). With true parameters the latter gives
    .05 (10 items, N = 1,000; p. 343). Bock .84–1.00 with 10 items, .16–.95 with 20, .06–.32 with 40.
  - 2PL data, 1PL fitted (Table 2, p. 344): S-X² .22–.26, .40–.53, .75–.81 at N = 500, 1,000, 2,000; Stone .51–.56, .75–.78, .94–.96.
  - 3PL data, 1PL fitted: S-X² .35–.42, .59–.65, .75–.77; Stone .67–.69, .80–.82, .87–.90. 3PL data, 2PL fitted: S-X² .06–.09, .07–.10,
    .12–.17; Stone .13–.15, .25–.30, .44–.46; the authors find no method adequate here (p. 344).
  - Two altered items (Table 3, p. 346): slope: S-X² .27–.96, Stone .65–1.00; threshold: S-X² .38–.97, Stone .66–1.00.
  - Donoghue and Hombo (10 items) is below Stone everywhere and below S-X² in 14 of 15 conditions. Stone is above S-X² in all 45, by .02 to .41.
    The smallest gaps are with 10 items and N = 2,000 for altered parameters (.96 against .98, .97 against 1.00). Printed ties occur only at .10 and .01.
  - Single item: 20 items, N = 1,000, altered slope: S-X² finds the a = 1.2 item in .98 and the a = 2.2 item in .28 (p. 345); Stone's
    mean there is .83. (inference) So S-X² may beat Stone for one item; Stone's item values are not given. The authors think that
    stronger collapsing for the second item may play a part, but say the reason is not clear.
  - Test length: S-X² has less power with 40 than with 10 items in 12 of 15 conditions, Stone in 8 (Tables 2–3; drops up to .29 and .16).
- **Authors' advice** (no single winner):
  - S-X²: reasonable level, fast (under 1 minute up to 40 items), but adequate power only from N = 2,000; needs comparable total scores,
    so not for adaptive tests; missing data and polytomous software are problems (pp. 346–347).
  - Stone: usable with different items per person, missing data and mixed item types; needs N of at least 1,000; slow (about 12, 21,
    40 minutes for 10, 20, 40 items at N = 1,000) and relies on a normal θ (p. 348). 100 resamples gave similar results (pp. 348–349).
  - Donoghue and Hombo: not usable with estimated parameters and slow beyond 10 items (pp. 349–350).
  - Open: polytomous items, samples such as N = 500, several misfitting items (p. 350).
- **Limits:**
  - The first author compares their own method. No refit, binary items, normal θ, one factor.
  - In Table 3 the data follow the model, so this is sensitivity to a wrong parameter, not power against a misfitting item. Rates of the
    other items are not reported, and whether 2 or more items are altered in the 20- and 40-item tests is not clear.
  - The text says the advantage of Stone shrinks with N (p. 344). On average it does, but with 3PL data and 2PL fitted it grows
    (.04–.09 at N = 500, .27–.32 at 2,000).
  - The text says Stone has adequate power except with 40 items at N = 500 (p. 345). At .05 it is also .74 and .72 for the altered slope
    with 10 and 20 items at N = 500. "Adequate" is not defined there.
  - The note of Table 2 names the 8-item averages "3-P simulated, 1-P evaluated"; by p. 343 it must be 2-P evaluated.
- **For lavDiag:**
  - (inference) For binary items and 10 or more of them, a posterior-based statistic whose df are reduced for the estimated parameters finds more
    than S-X² under the same level. Nothing here covers fewer than 10 items or ordinal items.
  - (inference) A reference that ignores estimation of the item parameters is very conservative and loses power. Our refit avoids this.
- **Checked:** 2027-01-01, every number of Tables 1 to 3 at .05 and the text of pp. 334–350.

#### Sueiro & Abad (2009)

- **Title:** Bondad de ajuste en ítems politómicos: tasas de error tipo I y potencia de tres índices de ajuste (Spanish).
- **Question:** Which keeps its level and finds misfit best for ordinal items: grouping by estimated θ, by posterior probabilities or by total score?
- **Statistics** (each as Pearson χ² and as likelihood ratio, p. 639):
  - `Q1`, `G2`: ten groups by deciles of estimated θ, expected values at the group mean; cells with an expected frequency of 2 or less are merged, first categories, then groups. Chi-square (p. 641). The df formula is Q(K − 1) − m (p. 639).
  - `X2*`, `G2*` (Stone, 2000): pseudo-counts from posterior probabilities (p. 640); 100 bootstrap samples give the scaling constants; p from the scaled chi-square (p. 641).
  - `S-X2`, `S-G2`: groups by observed total score, cells merged as for Q1; chi-square (p. 641). The Method says the computation was like the traditional one with total score in place of θ; the introduction gives the Orlando–Thissen recursion (p. 640). Whether expected values come from the recursion is not clearly said.
- **Design:**
  - Fitted: graded response model, MULTILOG 7.0 (p. 641), indices by the authors' program MRFITIT. θ from N(0,1), one factor, no missing data mentioned.
  - 10, 20, 40 items; 3, 4, 5 categories; N = 500, 1,000, 2,000; 100 replications. Slopes 1.2 and 2.2; 20 and 40 items repeat the 10-item set (p. 641, Table 1).
  - Misfit: estimates altered after calibration, in one item of ten the slope (−.5), in one all thresholds (−.25), in one both. The text says 33% of items; the listed items are 30% (p. 641). The data follow the model.
- **Reference:** chi-square (Q1, S-X²) or scaled chi-square from a bootstrap (X²*); whether the bootstrap refits the model is not said.
- **Results:**
  - Level (Table 2, p. 642): X²* .01–.05, G²* .01–.04 (conservative, most with 10 items: X²* mean .020 against .042 with 40). S-X² .04–.06, S-G² .05–.08. Q1 .05–.89, G² .07–.93.
  - Fitting items next to altered ones (Table 3, p. 643): X²* .03–.21, S-X² .06–.19. They grow with N: at N = 500 X²* .03–.07 and S-X² .06–.08; at N = 2,000 .08–.21 and .13–.19. X²* is at most .10 in 21 of 27 conditions, S-X² in 17; at most .075 in 16 and 6.
  - Q1 and G² next to altered items reach .94 and .97.
  - Power (Table 4, p. 644), three kinds of change pooled: at N = 500 X²* .63–.95, S-X² .31–.50, S-G² .43–.61. At N = 1,000: .92–1.00, .77–.89, .77–.87. At N = 2,000 all are 1.00.
  - X²* is above S-X² and S-G² in all nine cells at N = 500 and at N = 1,000. With 10 items and N = 500: .94, .95, .84 against .31, .42, .47 (3, 4, 5 categories).
  - The power of X²* falls with test length (mean .97, .93, .88) and slightly with categories; that of S-X² shows neither trend.
  - The authors prefer Stone's index: adequate error rates and power, little dependence on conditions (p. 643). Its drawback is the unknown distribution; they ask whether the success comes from the bootstrap itself (p. 643). S-X² is called slightly inferior, with problems of sparse cells, computing time and reliance on the total score (pp. 643–644). Q1 is rejected (p. 643).
- **Limits:**
  - Misfit exists only in the parameters, not in the data; the authors ask for other forms, such as data from another model (p. 644).
  - No separate results for the three kinds of change.
  - 100 replications (p. 644). θ normal only; at least 10 items.
  - The text calls the new indices near nominal next to misfit (p. 642) and Stone's index robust across conditions (p. 643); Table 3 has up to .21 at N = 2,000.
- **For lavDiag:**
  - (inference) The clearest advantage of posterior expectations over sum scores among these conditions is at N = 500, and it is not bought by a higher level.
  - (inference) Items that fit are flagged beside bad ones by both families at large N; a flag is relative.
- **Checked:** 2027-01-01, every number of Tables 2 to 4, the method (p. 641) and the conclusions (pp. 642–644).

#### Chon, Lee & Dunbar (2010)

- **Title:** A comparison of item fit statistics for mixed IRT models.
- **Question:** How do the level and power of five item fit statistics behave in tests that mix binary and three-category items (pp. 319–320)?
- **Statistics:**
  - `G2`: PARSCALE's likelihood ratio on groups of estimated θ (11 intervals requested; merged below an expected frequency of 5; df not reduced for item parameters) (Eq. 1, p. 320; p. 324).
  - `S-X2`, `S-G2`: summed-score groups, generalized to mixed items (Eqs. 2–4, pp. 320–321); cells collapsed to an expected frequency of at least 1 (p. 336).
  - `X2*`, `G2*` (Stone, 2000): pseudo-counts from posterior expectations at quadrature points (Eqs. 5–6, pp. 321–322). Eq. 6 lacks the weight of the group size as printed. The article does not say how the scaling factor and the df are obtained, how many points or resamples are used, or whether the model is fitted again. It names the IRTFIT macro, df reduced by the number of item parameters (p. 324), and resampling (p. 331).
- **Design:**
  - Fitted: 1PL with partial credit, 2PL or 3PL with generalized partial credit; PARSCALE, marginal ML, 101 points, priors on slopes (p. 324).
  - 10, 20, 40 items, always 70% binary and 30% with three categories (the share is not varied); N = 500, 1,000, 2,000, 4,000; 100 replications; θ from N(0,1); one factor; no missing data (pp. 322–324, 336).
  - Level: generating model equals fitted model. Power: 2PL data fitted by 1PL, 3PL by 1PL, 3PL by 2PL (Table 1, p. 323); all items are counted as misfitting (pp. 322, 336). Polytomous items are partial credit or generalized partial credit.
- **Reference:** `G2`, `S-X2`, `S-G2`: chi-square. `X2*`, `G2*`: rescaled chi-square by resampling; refit not stated (the macro does not refit according to LaHuis et al., 2011, p. 20).
- **Results:**
  - Level (Table 2, p. 325): S-χ² .02–.08, S-G² .03–.08. χ²* .01–.03 when 1PL or 2PL is fitted; under 3PL .11–.19 with 10 items, .06–.09 with 20, .02–.05 with 40. G² .00–.96 and unusable.
  - The authors see the 3PL inflation in the binary items only (Fig. 1, a figure; pp. 326–327). They cite Stone & Yin (2006): the df correction may overcorrect (p. 331). No reason is given for the low level under 1PL and 2PL. (The df correction lowers df and so cannot explain it. inference)
  - Power (Table 3, p. 328), 2PL data by 1PL: S-χ² .07–.46, χ²* .09–.61. 3PL data by 1PL: .14–.65 and .23–.75. 3PL by 2PL: .02–.13 and .03–.11.
  - At N = 500 no S-χ² value exceeds .22 and no χ²* value .34.
  - By length: with 10 items χ²* − S-χ² lies between −.04 and .03 (S-χ² higher in 7 of 12 cells); with 20 items χ²* is higher in 10, lower in 1; with 40 items higher in all 12, by up to .29 (2PL data, N = 4,000: .61 against .32).
  - S-χ² finds as much as or more than χ²* in 11 of 36 cells: 9 with 10 items (2PL by 1PL at N = 500 and 1,000; 3PL by 1PL at 1,000 to 4,000; all four 3PL by 2PL) and 2 with 20 items (3PL by 2PL, N = 1,000 and 2,000). In all other cells χ²* is higher.
  - The gap in long tests looks larger for the polytomous items than for the binary ones (Fig. 2, a figure). (inference)
  - Recommendation: S-χ² and S-G², for level, speed and use in short tests (pp. 330–332); χ²* and G²* for 10 mixed items under 3PL should wait; one dataset of 40 items and N = 4,000 took about 40 minutes (p. 331).
- **Limits:**
  - All items misfit, so there is no information on items that fit next to bad ones (p. 336). Only a too simple model is studied (p. 336).
  - In "3PL by 2PL" the polytomous items are generated and fitted by the same model; 30% of the counted items have no misfit of their own. (inference)
  - Normal θ, complete data; the authors say results may not carry over (pp. 336–337). Collapsing rules may change results (p. 336).
  - The text on p. 330 gives .65 to .75 as the power at N = 4,000 for 3PL by 1PL; Table 3 has .48 to .75 for the four statistics.
- **For lavDiag:**
  - (inference) With 10 items the choice between S-X² and posterior expectations hardly matters for misfit of this kind; both are weak below N = 1,000.
  - (inference) A scaled chi-square without refit can err in both directions; this supports a simulated reference with refit, which the study does not test.
- **Checked:** 2027-01-01, every number of Tables 2 and 3 and the text of pp. 320–332.

#### LaHuis, Clark & O'Brien (2011)

- **Title:** An examination of item response theory item fit indices for the graded response model.
- **Question:** Which of S-χ², Stone's χ²* and adjusted χ²/df ratios keeps its Type I error and finds misfit under the graded response model (p. 11)?
- **Statistics:**
  - `S-X2`: observed and expected frequencies in groups of the summed score; expected values by the recursion of Thissen et al. (1995) (Eq. 9, p. 13, printed in the binary form only). df is given as the number of score groups minus the number of item parameters; cells are collapsed to an expected frequency of at least 1 (p. 13).
  - `X2*` (Stone, 2000): every person is spread over θ by the posterior distribution (Eq. 10, p. 13); the resulting pseudo-counts are compared with the model. Resampling gives a scaling factor and effective df; df also loses the number of item parameters (pp. 13–14).
  - adjusted χ²/df (Drasgow et al., 1995): observed against expected marginal category frequencies of an item, a pair or a triple, no grouping on θ (Eq. 11, p. 14), rescaled to N = 3,000 (Eq. 12, p. 14). Cells collapsed to an expected frequency of at least 5. Misfit if the ratio exceeds 3. This is a cut-off, not a test at .05.
- **Design:**
  - Fitted: graded response model, Multilog 7.0; S-χ² and χ²* by the SAS macro IRTFIT (p. 16). One factor, no missing data mentioned, θ from N(0,1), 5 categories (p. 15).
  - 10 or 20 items; N = 500, 1,000, 2,000; 100 samples. Slopes from N(1.25, .07); lowest threshold from N(−1.7, .45), the others 1.2, 2.4 and 3.6 above it (p. 15).
  - Misfit by altered estimates: after calibration the slope, or the last threshold, of two items is lowered by .25 or .50 (p. 15). The data still follow the model.
  - Misfit by another model: all items generated by the generalized graded unfolding model (pp. 15–16).
- **Reference:** `S-X2`: chi-square. `X2*`: scaled chi-square from resampling with item parameters not re-estimated (the macro lacks that step, p. 20). The number of resamples and of intervals is not stated (p. 13 cites 100 resamples as enough).
- **Results:**
  - Level: both .01–.03 in all six cells (Table 1, p. 17). Items that fit next to misfitting ones are not reported.
  - Slope −.25 (Table 2, p. 18): S-χ² .04–.93, χ²* .95–1.00. Slope −.50: .94–1.00 and 1.00.
  - Last threshold −.25: S-χ² .03–.36, χ²* .25–.99. At N = 500: .07 against .41 (10 items), .03 against .25 (20). Threshold −.50: .46–1.00 and .99–1.00.
  - Unfolding data (all items counted): S-χ² .69–.92, χ²* .85–.97.
  - χ²* is above S-χ² in 25 of 30 power cells and equal in 5. Both lose power from 10 to 20 items in most cells that are not at the ceiling; in the four altered-parameter conditions the share of altered items halves too.
  - Adjusted ratios of single items without cross-validation: rejections of fitting items 0 in all cells; power .95–1.00 (slope −.25), .69–.99 (threshold −.25), .04–.58 (unfolding data) (pp. 17–18). With cross-validation the error rates of singles are .50–.68 (Table 1), so power was not computed (p. 17).
  - Recommendation: χ²*, or the adjusted ratios of singles, doubles and triples together, without cross-validation (p. 21; p. 19 names χ²* or doubles and triples). The authors prefer a single-item index for locating the bad item, and note the computing cost of χ²* (p. 19).
- **Limits:**
  - In four of five misfit conditions no data with a misfitting item exist: the estimates are changed after the fit. A fitted model would not carry such an error. (inference)
  - θ normal only (p. 21); 5 categories only; no items that fit in data with misfit.
  - Both tests are far below .05 in all cells, so power is that of conservative tests. The authors guess at a loss of df specific to the graded model (p. 19); they do not test this.
  - The ratios of single items compare marginal frequencies; their high power for altered parameters is tied to the design. (inference)
  - S-χ² level here (.01–.03) is not what other works find for this model (compare the breakdowns of Kang & Chen, 2011, and Sueiro & Abad, 2009). (inference)
- **For lavDiag:**
  - (inference) The comparison favours posterior expectations over sum scores for a shifted slope or threshold, but only for errors put into the parameters.
  - (inference) Data from the unfolding model are the only realistic misfit here; the gap there is small (at most .16 in Table 2: 10 items .88/.74, 20 items .85/.69 at N = 500).
- **Checked:** 2027-01-01, every number of Tables 1 and 2 that is used here and the text of pp. 13–21.

#### Chalmers & Ng (2017)

- **Title:** Plausible-value imputation statistics for detecting item misfit.
- **Question:** Do plausible values and a parametric bootstrap repair Q1 in short tests, and how do level and power compare with Q1, S-X² and Stone's statistic? (pp. 372–373)
- **Statistics:**
  - `Q1`: persons are ranked by the EAP estimate and split into 10 subgroups; the expected count is n_b times the model probability at the mean estimate of the subgroup. Pearson sum over subgroups and categories (Eq. 2, p. 374). Chi-square reference.
  - `PV-Q1`: M sets of plausible values, Q1 for each, mean of the M values (Eq. 3). The df is the mean of the M df, compared with chi-square (p. 376). In the study M = 100 (p. 379); the authors say as few as 30 give stable p-values (p. 376). Each plausible value is a normal draw with the EAP estimate as mean and the posterior SD as SD (p. 379), a normal approximation of the posterior (p. 376). Subgroups with an expected value below 2 are omitted in Q1 and PV-Q1, and the df is adjusted (p. 379). The formula of the df of one Q1 is not given.
  - `PV-Q1*` (p. 377): (1) fit and take the p-value of PV-Q1; (2) draw N values of θ from N(0,1); (3) simulate data with the estimates; (4) fit the same model again; (5) compute PV-Q1 and its p-value; repeat R times. Result: (1 + number of simulated p-values below the observed one) / (1 + R). p-values are compared instead of statistics, because the number of omitted subgroups varies. R = 1,000 (p. 379).
  - `S-X2` (sum scores; cells with expected values below 1 collapsed, p. 379; chi-square).
  - `X2*` (Stone's χ²*): observed and expected pseudo-counts at 11 nodes from −2 to 2, p-value from 1,000 parametric bootstrap samples (pp. 377–379). Whether the model is fitted again for it is not spelled out; p. 385 names non-convergence of the samples as a concern for both bootstrapped statistics, so presumably it is (inference).
- **Design:**
  - Fitted: 1PL, 2PL or 3PL, mirt 1.17.1, marginal MAP with EM and priors on the item parameters; EAP with prior N(0,1) (pp. 378–379).
  - Binary items, one factor, θ from N(0,1), no missing data. N = 500, 1,000; 10, 20, 40, 80 items.
  - Level: data from the fitted model, 200 replications, mean over the first 10 items (p. 379).
  - Power: 3PL data and fitted model, exactly one atypical item per test, 500 replications (p. 381). Forms of Orlando & Thissen (2003), with fixed parameters (pp. 380–382, Fig. 1): BAD1 is not monotone (dip below a lower asymptote of .25), BAD2 has an upper asymptote of .7, BAD3 has two steps with a flat middle.
- **Reference:** chi-square for Q1, PV-Q1, S-X²; simulated for PV-Q1* (model fitted again) and χ²*.
- **Results, level** (Table 1, p. 380; the authors judge by the liberal criterion of Bradley, 1978, and mark power in bold where the level exceeds .075, p. 381):
  - χ²*: .044–.064 in all 24 cells.
  - PV-Q1*: .005–.050 (mean .033), never too liberal, but below .025 in 7 of 24 cells, all of them 2PL or 3PL with 10 or 20 items. Mean .019 with 10 items, .044 with 80.
  - PV-Q1: .000–.022 (mean .004). S-X²: .038–.093 (mean .057); above .075 in 3 cells, all with 10 items (1PL N = 500; 3PL N = 500 and 1,000). Q1: .050–.968; above .075 in 21 of 24 cells.
- **Results, power** (Table 2, p. 383):
  - 10 items, N = 500, in the order BAD1, BAD2, BAD3: χ²* .882, 1.000, .804; PV-Q1* .406, .890, .588; S-X² .770, .484, .248.
    PV-Q1 is far behind (.016–.404). At N = 1,000 the order is the same (χ²* at least .976, PV-Q1* .688–.928).
  - With 20 or more items PV-Q1* reaches .942–1.000 and χ²* .968–1.000. χ²* is at least as high as PV-Q1* and as S-X² in all 24 conditions. PV-Q1* is above S-X² in 20, equal in 2 and below in 2 (BAD1 with 10 items, where S-X² is also too liberal). PV-Q1 is above S-X² in 14 of 18 conditions with 20 or more items and never above PV-Q1*. Q1 has high power only together with its inflated level.
- **Items that follow the model in tests with a misfitting item:** not reported.
- **What the authors conclude:**
  - Using the item response functions directly gives more information than expected values from sum scores (p. 382). χ²* had the best level and power in every condition; the best approach may be to use the response functions directly, allow for the uncertainty of θ and avoid binning persons into frequency tables (p. 384).
  - PV-Q1* may be conservative because of the normal approximation of the posterior; MCMC draws might help in short tests (p. 383, not studied).
  - They recommend PV-Q1 and S-X² with 20 or more items as quick, weaker tests, and χ²*, then PV-Q1*, where bootstrapping is feasible (p. 384).
  - Plausible-value statistics work with much missing data, as χ²* does (p. 384). This is an argument, not a result; no condition had missing data.
- **Limits:**
  - The authors test their own statistic. Binary items, one misfitting item, normal θ; polytomous items, several misfitting items and a wrong distribution of θ are named as open (p. 385).
  - Three extreme curve forms with fixed parameters; power is at or near 1 in many cells. χ²* uses only −2 to 2, which the authors say could miss misfit in the ends (p. 378).
  - Text and tables differ: Page 384 gives χ²* the best level in every condition, but PV-Q1* is closer to .05 in some cells (.050 against .064: 3PL, N = 500, 80 items). Bradley's criterion is said to be met with 20 items under the 2PL (p. 380), but PV-Q1* has .013 at N = 500. Page 384 says the plausible-value statistics show no loss of power with test length; PV-Q1 falls from .404 to .272 (BAD2, N = 500, 10 to 20 items). In Table 2, Q1 for BAD2 with 80 items is not bold although its level is above .075.
- **For lavDiag:**
  - (inference) The article is no argument for plausible values over posterior weights: χ²* is never behind PV-Q1* in power and has the better level in short tests.
  - (inference) `item_fit()` is a relative of PV-Q1*, not the same test: 5 draws from a Gibbs sampler instead of 100 normal draws, bins by expected value, standardized mean residuals, and the reference compares the statistics, not their p-values (`R/item_fit.R`). The level and power of this paper therefore do not carry over one to one.
  - (inference) With 10 items and N = 500 even PV-Q1* misses a non-monotone item in about 6 of 10 cases; nothing is known here for 3–9 items.
- **Checked:** 2027-01-01, every number of Tables 1 and 2 and the text of pp. 375–385.

#### Köhler, Robitzsch & Hartig (2020)

- **Title:** A bias-corrected RMSD item fit statistic: An evaluation and comparison to alternatives.
- **Question:** Is the sample RMSD biased, can a bootstrap remove the bias, and can the RMSD be used as a test of one item (p. 254)?
- **Statistics:**
  - `RMSD`: square root of Σ_t w_t (observed curve − fitted 2PL curve)² over quadrature nodes, w_t normalized normal density (Eqs. 3, 6, pp. 253–254). The observed curve at a node is the posterior-weighted proportion of correct answers (Eq. 5, p. 254). Eq. 4 prints the posterior without the prior.
  - Bias correction: persons are resampled with replacement, R = 200; corrected value = 2·RMSD − mean of the bootstrap RMSDs (Eq. 10, p. 260), on the unsquared scale.
  - Test (`RMSD`, parametric bootstrap): 200 datasets from the estimated item parameters with θ from N(0, σ̂²); critical value is their 95th percentile, one-sided (p. 261). The paper does not say explicitly that the model is fitted again to each dataset, neither here nor for the correction.
  - Compared with `S-X2`, and with infit and outfit as mean squares (cut-off 1.15, not a .05 test) and as t values (pp. 261–263).
- **Design:**
  - Fitted: 2PL, TAM, 31 nodes from −5 to 5 (pp. 257, 262). Binary items, one factor, θ from N(0,1), no missing data in the simulations.
  - Misfit: items from a 3PL model (lower asymptote) or with a non-monotone curve (Eqs. 8–9, p. 256). Size by population RMSD: small .02–.05, medium .05–.08, large .08 or more (p. 256).
  - Study 1 (size only): N = 500, 5,000, 100,000; 50, 200, 500 items; 1, 10, 20 misfitting items; 500, 350, 20 replications (p. 255).
  - Study 2: 50 items; N = 500, 1,000, 5,000; 0, 5, 15 misfitting items; 1,000 replications; item parameters of the misfitting items fixed over replications (p. 262).
- **Reference:** RMSD: simulated (above). S-X²: chi-square.
- **Results:**
  - Size, Study 1 (Figures 1–2, pp. 258–259, described only): items that fit have RMSD above 0 that falls with N and rises with the number of items; the number of misfitting items hardly matters (p. 257). Misfitting items with population RMSD .05 are over- or underestimated.
  - Size, 50 items, no misfit: .038, .027, .012 at N = 500, 1,000, 5,000; corrected .023, .016, .007 (Table 1, p. 263).
  - The correction lowers all values but leaves items that fit above 0 (Tables 1–2, pp. 263–264). The authors say it does not recover the population value as an effect size and should not be used for exact inference (p. 263); they report high power but strongly inflated type I error for it (p. 268), with no table of these rates in the article.
  - Level, no misfit (Table 3, p. 264): RMSD .061–.065; S-X² .073–.079; infit and infit t 0; outfit t .001.
  - Items that fit next to misfit (Table 4, p. 265; 3PL misfit): 10% misfit: RMSD .063–.091, S-X² .073–.092. 30%: RMSD .076–.236, S-X² .072–.385. Above .075 in 14 of 18 cells for each, above .10 in 4 (RMSD) and 5 (S-X²). RMSD is higher than S-X² in 7 cells and lower in 11.
  - Power (Table 5, p. 266; 3PL misfit): RMSD .381–1.000 (mean .754), S-X² .073–1.000 (mean .396), outfit t .232–.540, infit t at most .135. RMSD is at least as high as S-X² in all 18 cells (equal in one).
  - At N = 500: RMSD .381–.868, S-X² .073–.466. At N = 1,000: .427–.992 and .088–.709. With small misfit and N = 500: .468 (10%) and .381 (30%) against .073 and .075.
  - 30% instead of 10% misfit lowers the power of RMSD in 8 of 9 cells (equal in one) and of S-X² in 8 of 9.
  - Non-monotone misfit: tables only in the online appendix (p. 264); the authors call the two types' results almost identical (p. 269).
  - PISA 2009 example (88 and 93 items, N = 3,820 and 5,233): the bootstrap test flags 38 and 55 items although no RMSD exceeds .058. The authors call this conservative and suggest a stricter level such as .01 as an option (pp. 266–267).
- **Recommendation of the authors:** critical values from the parametric bootstrap (p. 268). On fixed cut-offs they note that none is generally accepted (p. 254; PISA uses .12, PIAAC .15, p. 252).
- **Limits:**
  - One test length (50) for the test, binary items, normal θ, no missing data; polytomous items, multidimensional models and other θ distributions are future work (p. 269).
  - The authors propose the test they evaluate. The online appendix was not available.
  - Table 2 looks wrong for misfitting items: their mean RMSD falls from "small" (.048–.057) over "medium" (.030–.039) to "large" (.014–.028), while power rises. The labels of small and large are perhaps swapped (inference).
  - Table 1 (no misfit) is about 1.4 times the values of items that fit in Table 2 (.027–.028, .019–.020, .009–.011), although Study 1 finds that misfit hardly matters. The paper does not explain this.
- **For lavDiag:**
  - (inference) The posterior-weighted RMSD with a simulated reference is much stronger than S-X² here and keeps its level without misfit.
  - (inference) Flags on items that fit are as much a problem as for S-X²; with 5–12 items this is untested.
  - (inference) An RMSD value cannot be read against a fixed cut-off without N and the number of items.
- **Checked:** 2027-01-01, every number of Tables 1 to 5 that is used here and the whole text.

#### Wells & Bolt (2008)

- **Title:** Investigation of a nonparametric procedure for assessing goodness-of-fit in item response theory.
- **Question:** Does the distance between a kernel-smoothed item curve and a 2PL curve (Douglas & Cohen, 2001) keep its level, and how does its power compare with G² and S-X²?
- **Statistics:**
  - `RISE`: square root of the mean squared difference between the 2PL and the smoothed curve at Q evaluation points, without weights (Eq. 1, p. 23). Q is not reported. Uniform kernel (p. 30).
  - `RISE`, variant RISE*: Gaussian kernel. The 2PL curve is the best fit to the smoothed curve by maximum likelihood with weights from the latent density (Bolt, 2002) (pp. 30–31). How the 2PL curve of plain RISE is found is not described.
  - Ability for smoothing: the total score on the operational items, without the tested item (p. 33). How the score is placed on the θ scale is not stated.
  - Bandwidth: chosen to come close to the program TESTGRAF, "related to" 1.1 N^−.2 (p. 33).
  - `G2`: BILOG 3, persons in intervals of the estimated ability, df = number of intervals (Eq. 2, pp. 24–25).
  - `S-X2`: sum-score groups, df = groups − item parameters (Eq. 3, p. 25); MULTILOG with GF98 (p. 33).
- **Design:**
  - Fitted: 2PL; binary items; one factor; θ from N(0,1); no missing data mentioned. 100 replications (p. 33).
  - 10, 20, 40, 80 operational items; N = 250, 500, 1,000; 0, 10, 30, 50% of the operational items misfit (p. 31).
  - Only 40 "pilot" items are tested, each calibrated alone with the operational items (p. 33). So each test has one item more than the number of operational items.
  - Misfitting pilot items: 1–6 from a two-class mixture nominal model (flat middle or dip, Eq. 5); 7–9 from the hyperbolic cosine model (curve falls at the top, Eq. 6); 10–31 from the 3PL with c = .10–.40 that a 2PL cannot follow (pp. 28–33, Table 1). 32–40 follow the 2PL (a = .5, 1, 1.5; b = −1, 0, 1).
  - The 3PL items were kept if the weighted distance to the best 2PL curve reached .020 (Eq. 4, pp. 26–27).
- **Reference:** parametric bootstrap: M datasets (an example of M = 500 is given) from the model-based curve with N new θ from N(0,1); p is the share of simulated RISE above the observed one (pp. 23–24). The M used in the study and whether curves and parameters are estimated again in each dataset are not stated. G² and S-X²: chi-square.
- **Results:** (rates are averaged over items and over the share of misfit among the operational items)
  - Level: S-X² .04–.06, RISE .04–.06, RISE* .04–.05. G² .11–.67 with 10 items, .03–.09 with 20 items (.09 at N = 1,000), .03–.05 with 40 and 80 (Table 2, p. 34).
  - Power: S-X² .08–.31, RISE .08–.64, RISE* .10–.69 (Table 3, p. 35).
  - Mean power over test lengths at N = 250, 500, 1,000: S-X² .09, .14, .26; RISE .17, .29, .47; RISE* .18, .31, .50 (p. 35).
  - 10 operational items: S-X² .10–.17, RISE .08–.20, RISE* .10–.25 (Table 3).
  - RISE is above S-X² in 11 of 12 cells; with 10 items and N = 250 it is below (.08 against .10). The text says the nonparametric methods had more power "across all conditions" (p. 36).
  - RISE* is above RISE in all 12 cells, by .01–.05.
  - S-X² gains nothing from 40 to 80 items, RISE and RISE* keep gaining (p. 35, Figure 4).
  - By kind of misfit (Figure 5 and p. 35, figure only): RISE is higher for the mixture nominal items, RISE* for the 3PL items; both are above S-X² for all three kinds.
  - The share of misfitting operational items did not visibly change level or power (p. 34).
- **Limits:**
  - The tested item is not part of the score that places persons. In a short scale where every item is in the score, this does not hold.
  - One tested item at a time; means over items, of which 22 of 31 are 3PL items. No rates by item or by share of misfit.
  - Binary items, normal θ. The authors name local independence as an assumption, say that step-shaped curves may not suit smoothing, and did not study large N (p. 38).
  - The text calls the slope of items 32–34 .050; the design says .50 (pp. 33–34).
- **For lavDiag:**
  - (inference) With about 10 items and N up to 1,000, RISE found these items in at most a quarter of the cases, not much more often than S-X².
  - (inference) The advantage of RISE is shown for longer tests, which are outside our range.
  - (inference) RISE* tests the shape of the curve against the best curve of the same family, not against the estimates of the fitted model.
- **Checked:** 2027-01-01, every number of Tables 2 and 3 and the text of pp. 23–38. Figure 5 was not read again.

#### Sueiro & Abad (2011)

- **Title:** Assessing goodness of fit in item response theory with nonparametric models: A comparison of posterior probabilities and kernel-smoothing approaches.
- **Question:** Is the distance between item curves better computed from posterior probabilities or from kernel smoothing?
- **Statistics:** all three are the root of the squared difference between the fitted 2PL curve and an empirical curve, weighted by the normal density (Eq. 2, p. 837), at 21 quadrature points (p. 841).
  - `RISE`, KS1: kernel regression of the item on ability (Eq. 1, p. 836); ability is the normal quantile of the percentile rank of the total score (p. 837).
  - `RISE`, KS2: the same, with ranks taken from EAP estimates, three iterations (pp. 837, 841).
  - Both use h = 1.1 N^−1/5 (p. 841). Which kernel was used is not stated.
  - `RMSD` (their RISE PP): the curve at node q is the sum of the posterior probabilities of the persons who answered correctly, divided by the sum over all persons (Eqs. 3–5, pp. 838–839).
- **Design:**
  - Fitted: 2PL, MULTILOG, priors b ~ N(0, 1.5) and a ~ N(1.1, 0.6) (p. 841). One factor, binary items, θ normal, no missing data mentioned.
  - 10, 20, 30 items; N = 250, 500, 1,000, 2,000; 10 or 20% of items misfit; 100 replications (p. 839).
  - Three kinds of misfit (p. 840): non-monotone curve (Wainer & Thissen, 1987); upper asymptote .7; a monotone curve with a plateau (`flat middle`). Rates are averaged over the kinds.
  - The text says each kind appears equally often except with 10 items (p. 841); 2 or 4 items of a 20-item test cannot be split into three.
  - (inference) The formula of the non-monotone curve as printed gives values above 1; the sign of d is probably wrong.
- **Reference:** parametric bootstrap, 500 datasets with new θ from N(0,1) (pp. 838, 841). The item parameters are not estimated again: the estimates from the sample are used to generate and to compute the distance (p. 843).
- **Results:**
  - Level (items that follow the 2PL, next to misfitting ones): .000–.049 for both KS forms; .000–.085 for PP, with one value above .05 (N = 250, 30 items, 20%). Means: KS1 .016, KS2 .008, PP .011 (Table 2, p. 844).
  - The authors call the level acceptable, though deflated, and suggest the reuse of the estimates as a cause (pp. 843–844).
  - Power over all cells: KS1 .125–.878, KS2 .125–.892, PP .145–.923 (Table 2).
  - Mean power at N = 250, 500, 1,000, 2,000: KS1 .19, .41, .71, .81; KS2 .23, .47, .72, .82; PP .32, .54, .79, .86.
  - 10 items: all three .125–.23 at N = 250, .25–.32 at N = 500, .525–.64 at N = 1,000, .735–.79 at N = 2,000.
  - PP is above both KS forms in 22 of 24 cells (the text says 23, p. 843). The exceptions have 10 items: .275 against .280 (N = 500) and .780 against .790 (N = 2,000).
  - PP minus the better KS form: −.01 to .10 with 10 items (mean .03), .018 to .15 with 20 and 30 items.
  - KS2 is above KS1 in 19 cells, equal in 1, below in 4 (the text says superior in 21, p. 843).
  - The text says power was above .50 except with 10 items and N = 250 (p. 844). With 20 items and N = 500 the KS forms reach only .41–.475.
  - The share of misfitting items had no effect (p. 843). Sample size mattered most, then test length, then the method (ANOVA, p. 843).
  - Mean distance of fitting items: PP .006–.044, KS1 .033–.077; of misfitting items: PP .038–.082, KS1 .068–.097 (Table 1, p. 842).
- **Recommendations of the authors:** PP in tests of 20 and 30 items; in short tests the three perform similarly; KS2 beats KS1 but costs much more (p. 846).
- **Limits:**
  - The authors test their own proposal.
  - No chi-square statistic as a comparator; polytomous items and non-normal θ are left to later studies (pp. 846–847).
  - Nothing by kind of misfit.
  - Level this far below .05 means that the power shown is lower than a calibrated test could have (inference).
- **For lavDiag:**
  - (inference) Their PP statistic is an RMSD from posterior weights with a bootstrap. It is a candidate that needs no kernel or bandwidth.
  - (inference) Without estimating the parameters again the test is strongly conservative; our reference with refitting should be compared with this.
  - (inference) With 10 items the choice between posterior weights and smoothing matters little, and N of 1,000 or more is needed for power above .5.
- **Checked:** 2027-01-01, every number of Table 2, the ranges from Table 1 and the text of pp. 836–846.

#### Glas (1999)

- **Title:** Modification indices for the 2-PL and the nominal response model.
- **Question:** Can score (Lagrange multiplier) tests that need only the estimates of the fitted model find a wrong item curve and local dependence in the 2PL and nominal response models?
- **Statistics** (item curve only; the tests for pairs of items, Sec. 5, are left out), name `LM`:
  - Score of the observed data = sum over persons of the posterior expectation of the complete-data score (Eq. 5, p. 275, after Louis, 1982).
  - The persons are grouped by the unweighted sum score on the *other* items, cut into S_i score ranges that may differ between items (Eqs. 17–18, p. 277). As printed, Eq. 18 leaves the top score out of the last range (inference: a misprint).
  - Alternative model: in score group s, item i has slopes α + γ and difficulties β + δ; γ and δ of the last group are zero (Eq. 19, p. 278). The other items stay as fitted. Scores in Eqs. 21–24 (p. 278); the element for δ is observed minus expected count in the group and category.
  - LM = h'W⁻¹h with W = H22 − H21 H11⁻¹ H12, which allows for the estimated parameters (Eq. 15, p. 276).
  - H is the observed information by Louis (Eqs. 11–12, p. 275; terms of item i in Table 1, p. 279), or the sum of cross-products of the individual scores (Eq. 13, pp. 275–276). Eq. 11 as printed has a minus before the covariance term; by the identity of Louis (1982, Eq. 3.2) it should be a plus (inference).
  - Three tests, df for a nominal item with m + 1 categories: both sets 2m(S − 1); slopes only m(S − 1); difficulties only m(S − 1) (p. 279). Generalized partial credit: (m + 1)(S − 1), S − 1, m(S − 1). With 2PL and 4 groups: 6, 3, 3 (p. 286).
  - A one-step estimate of the freed parameters (modification index, Eq. 16, p. 277) shows in which score group the curve departs (Table 7, Fig. 1, pp. 288–289).
- **Extensions:** Bayes modal estimation with fixed or estimated priors (Sec. 6, pp. 281–283). Several populations and incomplete designs with data missing at random (Sec. 7, pp. 283–284), but the curve tests only for groups of persons who took the same set of items (booklets), with score ranges set per booklet (p. 284).
- **Design** (Sec. 9, p. 290):
  - Fitted: 2PL, marginal maximum likelihood, the author's own software (p. 292). N = 1,000; 9 binary items; one factor; θ from N(0,1); complete data; 100 replications per condition.
  - Slopes .5, .5, .5, 1, 1, 1, 1.5, 1.5, 1.5; difficulties −1, 0, 1 repeated.
  - Misfit in one item only (item 5): slope and difficulty shifted over four score groups with alternating signs, by .10, .25 or .50, slope only, difficulty only or both, in two sign patterns. The boundaries of the groups are not given.
- **Reference:** chi-square. No simulation, no refit.
- **Results** (Table 8, p. 290): all rates are at the **.10** level; there is no result at .05, so no number is in the table of numbers.
  - No misfit: .09–.11 for the six tests (three tests, two covariance matrices).
  - Slope only: .06–.29 (shift .10), .17–.36 (.25), .50–.84 (.50; the test of both sets .72–.77).
  - Difficulty only: .21–.32 (.10), .52–.88 (.25), .97–1.00 (.50).
  - Both: .27–.47 (.10), .84–1.00 (.25; the test of both sets .95–.97), .99–1.00 (.50).
  - Observed and approximated information give similar rates (means .61 and .60 over the 18 misfit conditions; single cells differ by up to .16).
  - Rates of the items that follow the model next to item 5 are not reported.
  - The tests do not tell slope from difficulty misfit; the author calls them caution indices (p. 291). For slope-only misfit the difficulty test is stronger than the slope test in 8 of 12 comparisons and weaker in 4.
- **Example** (10 items, N = 2,039, 4 groups): the approximated information gives values close to the exact ones (Tables 4–5, pp. 285–286); priors change some decisions at the .10 level (Table 6, pp. 286–287). Choose groups of comparable size; by analogy with Pearson's test, minimum frequencies between 1 and 5 are suggested (pp. 285–286).
- **Limits:**
  - One N, one test length, one misfitting item; the author calls the study far from exhaustive (p. 290). The author tests their own statistic.
  - The misfit has the form of the alternative model, and it depends on the sum score, not on θ. How such data were generated is not described. A smooth or monotone wrong curve was not studied.
  - If the model is badly violated, the sum score of the other items may no longer order persons by ability (p. 292).
  - The worked example on p. 290 gives study 18 (listed as pattern 2) the signs of pattern 1.
- **For lavDiag:**
  - (inference) Needs no simulation, but it needs the likelihood, casewise scores and information of an ML fit. The paper says nothing about limited-information estimators such as WLSMV.
  - (inference) Grouping by the sum score is not defined for continuous items or for persons with scattered missing values. With 3 binary items the other two give only three scores, so four groups are impossible.
  - (inference) The paper gives no evidence at .05 and none on false alarms next to a misfitting item; for both see Glas & Suárez-Falcón (2003).
- **Checked:** 2027-01-01, every number of Table 8 and the text of pp. 275–291. Tables 1 and 4 to 7 were not read again.

#### Glas & Suárez-Falcón (2003)

- **Title:** A comparison of item-fit statistics for the three-parameter logistic model.
- **Question:** Which tests of single items keep their level under the 3PL model and find a wrong item curve or local dependence?
- **Statistics** (item curve only):
  - `LM` with 5 or 9 groups: persons are grouped by the number correct on the other items, the score range split into equal parts (Eqs. 6–7, p. 90; p. 93). The alternative model shifts the item difficulty in each group (Eq. 8). LM = h'Σ⁻¹h (Eqs. 9–10, p. 90), chi-square with groups − 1 df (p. 91).
  - Σ accounts for the estimated item parameters (Eq. 5, p. 89) and can be approximated by cross-products of individual scores (p. 105).
  - `S-G2`: persons grouped by the total number correct; expected proportions by the Lord–Wingersky recursion (p. 92). df and collapsing are not stated.
  - `G2` (their Q1-G²): persons sorted by MAP estimate into 10 groups of equal size (Eq. 12, p. 91; p. 93). Groups are reduced until expected values are at least 2 (p. 94). Run in their own program and in Bilog-MG.
  - The Pearson forms were very close and are not reported (p. 93).
- **Design:**
  - Fitted: 3PL, Bilog-MG, marginal likelihood with priors on guessing and discrimination (p. 93). θ from N(0,1); binary items; one factor.
  - 10, 20, 40 items; N = 500, 1,000, 4,000; guessing .20; 200 replications (p. 93).
  - Misfit (p. 95): 10% or 20% of items; difficulty shifted by score group as (−β, β, −β, 0) for one half of the misfitting items and (β, −β, β, 0) for the other. β = .25 or .50 is the size of the shift on the scale of b: a zigzag over the score levels.
  - Misfitting items are those with a and b closest to 1.0 and 0.0.
- **Reference:** chi-square; no simulation, no refit.
- **Results:**
  - Level (Table 1, p. 94): LM 5 groups .04–.09, LM 9 groups .04–.11, S-G² .05–.08. G² .00–.99 in their own program and .04–.99 in Bilog-MG, so its power cannot be used.
  - Power at N = 500 and 1,000, β = .25 (Tables 2–3, pp. 95–96): LM5 .10–.39, LM9 .08–.50, S-G² .06–.30.
  - Power there, β = .50 (Tables 4–5, pp. 97–98): LM5 .23–.58, LM9 .20–.98, S-G² .09–.77.
  - 10 items, N = 1,000, β = .50, 10% (Table 4): LM5 .46, LM9 .98, S-G² .77; fitting items .18, .45, .17.
  - Fitting items next to misfit (Tables 2–5): LM5 .05–.78, LM9 .07–.99, S-G² .05–.23. Worst with 10 items, 20%, β = .50, N = 4,000.
  - 10 items, 2 of them with misfit of size .50, N = 1,000 (Table 5): fitting items are rejected in .39 (LM5), .58 (LM9) and .13 (S-G²).
  - The authors read these false alarms as a sign of bias in the estimates of the fitting items. They prefer S-G² to LM because LM has more of them (p. 97).
  - The text contradicts the tables in places: it says 5 groups detect slightly more than 9 (pp. 96–97) and that hits rise with test length (p. 96). In Table 4 at N = 1,000, S-G² falls from .77 to .09 between 10 and 40 items. Page 103 gives 50% hits for S-G² with 40 items where Table 5 has .60.
- **Limits:**
  - The misfit has the same form as the alternative of the LM test, and the first author's own test is compared.
  - The shift depends on the score on the other items, not on θ, so it is not an ordinary wrong item curve.
  - Hits are not size-corrected and sit next to inflated false alarms.
  - Normal θ, binary items, 3PL only.
  - Page 93 says 200 replications, but p. 94 counts 100 × K observations per proportion.
- **For lavDiag:**
  - (inference) Grouping by estimated score with a chi-square reference is not usable.
  - (inference) Items that fit are flagged beside misfitting ones in short tests, also by S-G². A flag is relative.
  - (inference) The evidence on LM against S-G² holds for this wavy, score-dependent misfit only.
- **Checked:** 2027-01-01, every number and every claim.

#### Ranger & Kuhn (2012)

- **Title:** Assessing fit of item response models using the information matrix test.
- **Question:** Does the information matrix test find misfit of single items and of the whole scale, and how does it compare with existing tests?
- **Statistics:**
  - `IM`: at the true model, E[gg' + H] = 0, with g the score vector and H the Hessian of one response pattern (Eq. 2, p. 250). The sample mean r of chosen elements at the ML estimates gives T = n r'Σ⁻¹r, chi-square with df = number of elements (Eqs. 3, 5, pp. 250–251).
  - Σ = E[dd'] − E[dg'] (E[gg'])⁻¹ E[gd'] (Lancaster, 1984; Eq. 4, p. 251); d holds the elements of gg' + H. The authors prefer model expectations to sample means (p. 251).
  - IM3 uses the diagonal element of the item intercept, IM4 that of its discrimination; df = 1 each (Eq. 11, p. 255; printed without the factor n).
  - `tails` (their S2): the logit η of the tested item is replaced by ((η + 1)^λ1 − 1)/λ1 for η > 0 and by a second branch with λ2 otherwise (Czado, 1994; Eq. 7, p. 253). Score test of λ1 = λ2 = 1, df = 2 (p. 255). The second branch is printed without a leading minus and then does not reduce to the 2PL model.
  - `S-X2`: sum scores 1 to T − 1, df = G − 1 − k for G items and k item parameters (Eq. 10, p. 254). No collapsing is described.
  - GF2 (score test of local dependence) and IM7, IM8 (off-diagonal elements) test pairs of items (p. 255).
- **Design:**
  - Fitted: 2PL, marginal likelihood, R package ltm; θ from N(0,1); binary items; one factor; no missing data mentioned (pp. 255–256).
  - 5, 20, 50 items; N = 250, 1,000, and 5,000 for the level only. 500 samples (stated for study 1, p. 255).
  - Intercepts −1 to 1, discriminations .8 to 1.6 (p. 256).
  - Study 3, non-monotone curve (Eq. 12, p. 260). Study 4, upper asymptote of .7 (Eq. 13, p. 262). In both, 20% of items misfit: 1 of 5, 4 of 20, 10 of 50.
  - Study 2 (testlets, local dependence) concerns pairs of items.
- **Reference:** chi-square, no bootstrap, model not refitted. For 20 and 50 items, Σ is approximated with response patterns simulated from the estimates. The text names 10,000 and 50,000 patterns but also says that the item tests did not need so many (p. 256). For S2 the paper does not say how the covariance is computed; for the score tests of the whole model it points to the observed information, as in Glas & Suárez-Falcón (2003) (p. 258).
- **Results:**
  - Level at .05, averaged over items: .05–.06 for S-X², S2, IM3, IM4 in all nine cells (Table 1, p. 257).
  - Non-monotone curve (Table 3, p. 261), 5 items, N = 250: S-X² .44, S2 .60, IM3 .69, IM4 .38. N = 1,000: .94, .99, 1.00, .73. With 20 or 50 items, S2 and IM3 reach 1.00; IM4 falls with test length (.17–.35).
  - Fitting items there: .06–.33 across tests, at most .33 (S2), .30 (S-X²), .23 (IM3) and .19 (IM4). With 5 items: .07–.13 at N = 250 and .15–.25 at N = 1,000. So the level is not kept next to this misfit.
  - Upper asymptote (Table 4, p. 263), 5 items: .05–.17. N = 250: .06–.28. N = 1,000, 20 or 50 items: S2 .81, .76; IM4 .81, .71; IM3 .61, .61; S-X² .38, .60. Fitting items: .03–.09.
  - The authors rate IM3 best in study 3, with S-X² very close (p. 262), and S2 strongest in study 4 (p. 262).
- **Limits:**
  - The authors test their own statistic (IM).
  - Item tests were chosen because they keep their level (p. 258).
  - No non-normal θ, no ordinal items; extensions are only said to be possible (p. 265).
  - One shape per kind of misfit; results averaged over items.
  - With 5 items and N = 250, extreme estimates made S2 impossible to compute in up to 20 of the samples and IM in 2 (pp. 256, 260, 262). The paper does not say how these are counted.
  - IM is numerically unstable with extreme discriminations (p. 252).
- **For lavDiag:**
  - (inference) A score test with few df (`tails`) is a strong candidate: it is at most .09 behind the best test in any cell of Tables 3 and 4, and clearly ahead of S-X² for the upper asymptote with long tests. Next to the non-monotone item it rejects fitting items about as often as S-X².
  - (inference) With 5 items no test here finds an upper asymptote of .7.
  - (inference) IM needs the first and second derivatives of the marginal likelihood, which WLSMV does not use. The choice of element (IM3 or IM4) changes power a lot.
- **Checked:** 2027-01-01, every number and every claim.

#### Ranger & Much (2020)

- **Title:** Analyzing the fit of IRT models with the Hausman test.
- **Question:** Can Hausman's specification test, which compares two estimates of the same parameters, be used to test the fit of single items and of the whole model?
- **Statistics:**
  - `Hausman` (their H_g, pp. 3–4): d = limited-information estimate minus marginal maximum likelihood (MML) estimate of the intercept and slope of item g. H_g = d'd (Eq. 1, p. 4).
  - The limited-information estimator chooses the parameters that minimize the sum of squared differences between observed and expected frequencies of a positive response to both items of each pair (p. 4). It is consistent but not efficient.
  - If the model holds, both estimators are consistent and d has mean zero; under misfit they need not agree (pp. 3–4). The paper does not derive in which direction they move apart for a wrong curve.
  - Covariance of d = covariance of the limited-information estimator minus that of MML, 2 × 2 blocks for the item (p. 4), from the expected information and from Maydeu-Olivares and Joe (2005), preferably at the same parameter values (p. 5).
  - d'd is a mixture of chi-squares; it is approximated by a·χ²(b) with a = Σλ²/Σλ and b = (Σλ)²/Σλ², λ the two eigenvalues (Eq. 2, p. 4). So the covariance matrix is not inverted. b is not a whole number; with two positive eigenvalues it lies between 1 and 2 (inference).
  - Bootstrap version: the covariance of d is the sample covariance over 200 parametric bootstrap samples, each estimated both ways (p. 5). The p-value still comes from Eq. 2.
  - The test of the whole model uses the slopes only (Eq. 3, p. 4).
  - Compared with: `Q1` of the R package ltm (10 groups by default, p. 11; bootstrap p-value), `S-X2` (mirt) and the score test of Ranger and Kuhn (2012), here `tails` (p. 7).
- **Design:**
  - Fitted: 2PL (also two-dimensional), MML with ltm. Binary items. The distribution of θ is not stated. No missing data. 250 replications.
  - Level: 20 items, N = 1,000, 20 combinations of slope .6–1.8 and intercept (Table 1); 10, 20, 40 items × N = 250, 1,000, 10,000 (Table 2); two factors, 20 items, N = 1,000 (Table 3).
  - Power: 20 items, N = 250 and 1,000. Curve misfit in 4 items (20%): non-monotone (Eq. 4) or upper asymptote .7 (Eq. 5, p. 7). Local dependence by a normal copula (.50) in the listed pairs (p. 9). Two factors, same two curves, N = 1,000 (pp. 9–10).
- **Reference:** scaled chi-square without refit; the bootstrap version refits only to get the covariance.
- **Results:**
  - Level, original: Table 1 .04–.09. Table 2: .10–.14 at N = 250, .06–.07 at 1,000, .05–.06 at 10,000. The authors recommend the bootstrap below N = 1,000 (p. 11).
  - Level, bootstrap: Table 1 .03–.08; Table 2 .05–.06 in all nine cells. Two factors, original: .05 (Table 3, p. 7).
  - Non-monotone curve (Table 4, p. 8): Hausman .98–.99, `tails` .99, S-X² .80, Q1 .76 at N = 250; all 1.00 at N = 1,000. But the fitting items are rejected in .30 and .54 (original), .18 and .52 (bootstrap), S-X² .06 and .17, Q1 .09 and .20, `tails` .07 and .08.
  - Upper asymptote (Table 4): N = 250: `tails` .25, S-X² .11, Hausman .06 and .02, Q1 .04. N = 1,000: .78, .31, .20 and .18, .14. Fitting items .04–.08.
  - Local dependence (Table 5, p. 9): Hausman .24–.45; the three other item tests .05–.07. Fitting items: Hausman .07–.14, others .04–.05.
  - Two factors (Table 6, p. 10): non-monotone: Hausman .21, S-X² .68, `tails` .94; asymptote: .12, .30, .66. Fitting items .05–.10.
  - The authors rank the item test below the score test and similar to S-X² for wrong curves, at least with one factor, and best for local dependence (p. 11).
- **Limits:**
  - The authors test their own proposal.
  - Missing data were not studied; long tests and small slopes were (p. 11). The 3PL and other models are left for later (p. 11).
  - No computing times. Limited-information estimation is called computationally intensive above 100 items (p. 6); bootstrap for two factors was too expensive (pp. 7, 9). Both estimators had convergence problems for two factors in small samples (p. 9).
  - Only binary items were studied, although use for polytomous and mixed responses is said to be possible (pp. 4, 11).
  - Text and design disagree: 10 of 190 pairs are said to be dependent, but 8 pairs are listed (p. 9), which is 16 of 20 items.
  - Eqs. 4 and 5 are printed without "1 +" in a denominator (p. 7).
  - The authors put the many false alarms of the original version down to its being liberal (p. 8); the bootstrap version keeps the level without misfit and still reaches .52 (inference: the misfitting items bias the estimates of the others).
- **For lavDiag:**
  - (inference) A flag does not locate the misfit: next to a non-monotone item fitting items are rejected up to .54. For an upper asymptote the test is weaker than S-X² and `tails`.
  - (inference) The pairwise estimator as described uses only G(G − 1)/2 joint frequencies for 2G parameters, so it cannot be identified below 5 binary items. 3 to 12 items were mostly not studied (the shortest test has 10).
  - (inference) With WLSMV, ML and WLSMV would not be an efficient and inefficient pair on the same likelihood: the difference of the covariance matrices would not hold, so the covariance would need a bootstrap with two fits per sample, and the links must match (probit). lavaan has no ready MML counterpart for every model.
  - (inference) For continuous items both estimators of a linear factor model use only means and covariances, so a comparison would react to a wrong covariance structure, hardly to a curved item.
- **Checked:** 2027-01-01, every number of Tables 1 to 6 and the text of pp. 2–11.

#### Yen (1981)

- **Title:** Using simulation results to choose a latent trait model.
- **What we need:** the definition of Q1, binary items (`Q1`, Eqs. 1–3, p. 246).
  - Persons are ordered by the trait estimate and cut into 10 cells of about equal size. Q1 = Σ_j N_j (O_j − E_j)² / [E_j (1 − E_j)], with O_j the proportion passing and E_j the mean of the predicted probabilities P(θ̂) of the persons in the cell.
  - Reference: chi-square with 10 − m df, m the item parameters. The argument is informal: nothing is subtracted for the trait estimates on long tests, and cells that depend on the estimates may distort the distribution (pp. 247–248).
  - `Q3*` (Eq. 9, p. 249): 10 cells; the denominator is E_j (1 − E_j) minus the variance of P(θ̂) in the cell. It is the author's change of the Wright–Mead Q3 (Eqs. 6–7, pp. 248–249: score groups, at most 6 cells, factor 1/J). It correlated 1.0 with Q1 in all nine analyses, slopes 1.00–1.02, intercepts −.06 to .06 (p. 251).
  - Distribution: with fitted = generating model, mean Q1 over 36 items is 7.9, 8.9, 10.0 for df 7, 8, 9 (3PL, 2PL, 1PL; Table 2, p. 252), and a test of the 36 values against chi-square gives p = .60, .25, .60 (Table 3, p. 252). The author calls Q1 approximately chi-square for N about 1,000 and 36 items; the means above df suggest that perhaps too many df were subtracted (p. 259).
- **Design:** data from 1PL, 2PL and 3PL, each analysed with all three (LOGIST, traits and items estimated); 36 binary items, 1,000 persons from two normal groups with different means, one dataset per generating model (p. 250). Real data: eight tests of 20–48 items, 999 students (pp. 250–251).
- **Limits:** no rejection rates for items, so neither level nor power of the item test. One dataset per model. 2PL fitted to 3PL data is not detected (mean Q1 10.0); the trait scale is stretched instead (Table 2; pp. 252–260). Not studied: short tests, other N.
- **For lavDiag:**
  - (inference) For binary items the Q1 of `item_fit()` has the denominator of Q3*: its variance of a bin mean is the sum of p(1 − p) over the persons. It differs from the paper in ordering by the expected value, in using plausible values and a simulated reference.
  - (inference) The chi-square argument rests on long tests and does not carry over to 3–12 items.
- **Checked:** 2027-01-01, the text of pp. 246–252. Tables 2 and 3 were not read again.

#### Haberman, Sinharay & Chon (2013)

- **Title:** Assessing item fit for unidimensional item response theory models using residuals from estimated item response functions.
- **What we need:** a residual of the item curve at one point θ.
  - Curve from the data: mean of the item score, each person weighted by the estimated posterior density at θ (Eqs. 36–38, p. 423), minus the fitted curve; divided by its standard error (Eq. 49, p. 424). One residual per category for polytomous items (Eqs. 58–64, pp. 427–428).
  - The reference is N(0,1) and accounts for estimated parameters: from each person's weighted residual the projection on that person's score vector is removed (Eqs. 45–48, p. 424). Marginal ML, latent density taken as known (pp. 419, 421–422).
  - Level at nominal .05, share of points with |t| > 1.96, without misfit (Table 2, p. 430): N = 500: .10–.17; 1,000: .06–.14; 4,000: .04–.08; above .10 in 8 of 18 conditions. It rises with test length and at extreme θ (Fig. 2, p. 431); .06 with 40 items and N = 20,000 (p. 431).
  - No N is recommended; convergence is slow, especially for long tests (p. 431), and large |θ| needs more persons (p. 438).
  - Graphs: t against θ, or the fitted curve against a pointwise band of the data curve ± 2 SE (p. 425). The band shrinks to zero at extreme θ (pp. 434–435). Judge practical significance besides (pp. 436–438).
  - No test for the whole item and no correction for many points; a chi-square summary (p. 438) and an integrated residual (Eq. 65, p. 439) are left for later.
- **Design:** 10, 20, 40 items (70% binary, 30% three categories), N = 500, 1,000, 4,000, normal θ, 100 replications, PARSCALE, 30 points from −3 to 3; misfit = simpler model than the generating one, for all items (pp. 428–430).
- **Limits:** authors test their own residual. Power per point (|t| > 2) .11–.56, only .11–.17 for 3PL data fitted by 2PL (Table 3, p. 432), partly at an inflated level; little power against two dimensions correlated .7 or more (numbers not shown, p. 433). The text calls the level unsatisfactory overall (p. 431) and asymptotically satisfactory (p. 433). Fewer than 10 items not studied.
- **For lavDiag:** (inference) an analytic pointwise band is too narrow at N = 500 and gives no item p-value; it supports the simulated reference with refit. (inference) In `item_fit_plot()` the ends of the curve deserve the most caution.
- **Checked:** 2027-01-01, the design (p. 429) and the statements that the review uses.

#### Köhler et al. (2021)

- **Title:** A semiparametric approach for item response function estimation to detect item misfit.
- **What we need:**
  - Idea: logit of the curve = 2PL part + quadratic B-splines (4 functions, knots −3, 0, 3) with a group lasso per item, penalized EM (Eqs. 7–9, pp. 161–162; p. 164). An item is flagged when its spline part is not zero, i.e. `RMSD` against the 2PL curve above .01; no test or p-value (p. 165).
  - Compared: this `RMSD`, the `RMSD` from posterior weights (`rmsd_post`) and the one from kernel smoothing (`RISE`) (p. 164). True (population) `RMSD` of every misfitting item: .05.
  - Posterior weights underestimate: .014–.053 over all cells, .014–.029 with 20 items; items that fit: .005–.034, larger with more items and smaller N. Kernel smoothing overestimates: .071–.208, and .048–.096 for items that fit (Table 4, p. 169).
  - Semiparametric, mean over detected items only: .037–.084; .071–.084 with 20 items and N = 500 or 1,000 (Table 3, p. 168).
  - Selection by AIC: items that fit flagged .000–.247, power .210–.996; at 20 items and N = 500 .018–.026 and .288–.289. Cross-validation finds more but flags up to .663 of fitting items (Table 2, p. 166).
- **Design:** 20, 60, 100 binary items; N = 500, 1,000, 5,000; 0, 10, 30% misfit (3PL or a dip); θ ~ N(0,1); 1,000 replications (pp. 163–164).
- **Limits:** binary items; the other items fit exactly; no comparison with S-X² or a tested `RMSD` (p. 171). Advice on N differs: AIC suits N > 1,000 with over 100 items, or N > 5,000 (p. 168), against N ≥ 1,000 (p. 171). The generating parameters are in an online appendix that is not in the PDF.
- **For lavDiag:** (inference)
  - A shown `RMSD` is not an unbiased size of misfit: with 20 items, misfit of .05 appears as .014–.029, and the value of a fitting item moves with N and the number of items. Report it next to its simulated reference, not against a fixed limit.
  - The mean over detected items is conditional on detection, so it does not show that the estimate is unbiased where power is low. The study does not cover 3 to 12 items or N = 200.
- **Checked:** 2027-01-01, Table 4 and the statements that the review uses.

#### Sinharay & Monroe (2025)

- **Title:** Assessment of fit of item response theory models: A critical review of the status quo and some future directions.
- **What we need:** a narrative review, mainly of one-dimensional models with binary items (p. 712); no simulation of its own. Item fit is Section 2.5 (pp. 717–721). It does not name one statistic for single items to use.
  - Standardized residuals in groups of estimated ability have inflated type I error (p. 718). So do Bock's and Yen's chi-square statistics, above all in short to moderate tests (p. 720). Rules of thumb for infit and outfit may be inappropriate (p. 719).
  - Reference: S-X² has no asymptotic chi-square distribution and is slightly inflated; the corrected version of Han et al. (2023) holds the level better with slightly less power (pp. 720–721). On posterior pseudo-counts, Kondratek (2022) holds the level and beats S-X² (his simulations); Stone (2000) needs a simulated null distribution, and Sinharay & Lu (2008) found it highly inflated under the 3PL (p. 721). Posterior predictive p-values are conservative (p. 723).
  - Plots: residuals of the item curve from posterior weights (Haberman et al., 2013), approximately N(0, 1), drawn with a pointwise 95% band (pp. 718–720, Fig. 1).
  - Latent distribution: if it is wrong, item-fit results can suffer; tests of it exist (pp. 721–722).
  - Size of misfit: what to do after a significant item test is not always clear; more research on effect sizes is needed (p. 721). Judge by the intended use, not by universal cut-offs (pp. 724–728, cut-offs on p. 727).
  - Ordinal items and several dimensions: extensions exist for some methods, e.g. S-X² and generalized residuals (pp. 727–728). Missing data: not discussed.
- **Open questions named** (p. 728): a statistic or interpretation for practical significance; statistics for misfit that matters but is hard to detect (e.g. vertical scales); which item features lead to misfit; fit tools for adaptive tests.
- **Limits:** the authors say they left out, among others, the Hausman test (p. 727). RMSD, score (LM) tests, plausible values, multiple testing, purification and several misfitting items do not appear. The one example (170 binary items, N = 1,644, with suspected cheating) shows rejection rates only: S-X² .353 (Rasch) and .071 (2PL), Yen .606 and .212 (Table 2, p. 726). On p. 724 the PROMIS study is credited to Zhao and Hambleton (2017); by the reference list it is Zhao (2017).
- **For lavDiag:** (inference) The review gives no evidence for short scales, continuous items, WLSMV or missing data, so it cannot settle the choice of the statistic. It supports advice to users: judge a flag by the use of the scores.
- **Checked:** 2027-01-01, the text of pp. 720–721 and 727–728.

### Reference distribution

#### Stone (2000)

- **Title:** Monte Carlo based null distribution for an alternative goodness-of-fit test statistic in IRT models.
- **Question:** Can the null distribution of the item-fit statistic from posterior expectations be found without fitting the model again
  to every simulated dataset (made for short tests, where θ is estimated imprecisely; pp. 59–60)?
- **Statistics** (`X2*`, `G2*`; pp. 60–64, no equation numbers):
  - Every person n is spread over K points X_k of θ by the posterior of the whole response pattern, P(x_n | X_k) A(X_k) / P(x_n). A is
    the normal density weight. The sum over persons with response j gives the pseudo-count r_jk (p. 61).
  - The sum over j gives r_.k, the pseudo-number of persons at X_k. The expected count is r_.k times the model probability of category j
    at X_k (pp. 62–63). Column totals equal the observed category frequencies (p. 63).
  - Pearson (X²*) or likelihood-ratio (G²*) statistic "by standard formulae" over this table of points by categories (p. 64; not printed).
  - Points: 20 from −4 to 4 in the example (Tables 1–2, pp. 62–63); 11, 21 or 41 in the reanalysis (p. 69). Points with expected counts
    near 0 may have to be left out, e.g. only −2 to 2 are used (p. 64).
  - Weights could also be estimated from the data; all results use the normal prior (p. 62).
- **Reference:** the counts are dependent, so no chi-square applies (p. 64).
  - Earlier method (Stone et al., 1993): simulate from the estimates with θ from N(0,1), fit again in MULTILOG, recompute, 1,000 times
    (p. 65). The refitted distribution is close to a scaled chi-square γχ²(ν) (Q-Q plots, pp. 65–67).
  - Moments: mean = γν and variance = 2νγ². In the example, mean 4.483 and variance 4.143 give γ = .462 and ν = 9.703 (pp. 65–66).
  - Proposed method: the same, but the statistic of every simulated dataset uses the original item estimates, with no refit. G²*/γ is
    compared with chi-square, and ν is reduced for the estimated item parameters, as in Yen (1981) (pp. 66–67).
  - Without refit, the simulated mean and variance are larger: for 8 items of one form, means 8.06–9.73 and variances 10.18–13.91
    against 3.75–5.02 and 2.96–5.48 with refit (p. 68). The author's answer is the reduction of df, not a refit (pp. 68, 72).
- **Design:**
  - Fitted: graded response model, MULTILOG, one factor, θ normal. Items with five categories (performance assessment).
  - Level check: parameters of 8 items, 500 datasets, N = 400, 200 resamples each (p. 68).
  - Reanalysis: 62 real items from two administrations, N = 372–459 per form (pp. 69, 72); 100, 200 or 400 resamples.
- **Results:**
  - Level: 52, 22 and 4 rejections in 500 datasets at .10, .05 and .01, i.e. .104, .044, .008 (pp. 68–69). The text suggests that this
    is for one item (that of Figure 3). No table. The Q-Q plot has slope 1.06 and intercept −.81, mean ν = 12.58.
  - Power: not studied.
  - Real data: the earlier method flagged 18 of 62 items. At .05 the two methods disagree on 3–6 items per analysis; agreement .90–.95,
    kappa .76–.88 (Table 3, p. 71). Points and number of resamples matter little (p. 70).
  - Disagreements are mostly items flagged only with the refit (30 against 4 over the nine analyses, Table 3). The author calls this
    slightly less power; most of these items would be flagged at .10 (pp. 70, 72).
- **Limits:**
  - One N and one test form in the check. The paper does not say whether the 500 datasets were calibrated first, how many points were
    used, or whether ν was reduced there. (inference) ν = 12.58 is near the unreduced values implied by p. 68, not those minus 5.
  - Real items have no known truth: agreement only. Kappa is .79–.88 on p. 70, but .76–.88 in Table 3 and on p. 72.
  - A wrong ability distribution in the resamples can lead to false rejections (p. 64); non-normal θ is left for later work (p. 72).
    Multidimensionality and speededness are also open (p. 72).
- **For lavDiag:**
  - (inference) This defines `X2*`: posterior weights over fixed points, observed pseudo-counts against r_.k times the model probability.
  - (inference) The shortcut does not support dropping the refit in our package: it needs a df correction that the paper checks, at most,
    in one setting, and its rejections differ from those with refit.
  - (inference) A p-value from refitted datasets needs no scaling and no df rule; the scaling only saves simulations.
- **Checked:** 2027-01-01, the whole text and Table 3.

#### Stone (2003)

- **Title:** Empirical power and type I error rates for an IRT fit statistic that considers the precision of ability estimates.
- **Question:** Does the statistic from posterior expectations, with the resampling shortcut of Stone (2000), keep its level and find
  altered item parameters in short tests?
- **Statistics:** `X2*` and `G2*` (pp. 568–569): posterior probabilities of each person over discrete θ points are summed to pseudo-counts
  by point and category; expected counts are model probabilities times the pseudo-number at the point. 11 points from −2 to 2 (p. 574).
  Normal prior weights (p. 582). For 8 items of five categories, pseudo-counts at adjacent points correlate up to .92 (Table 2, p. 572).
- **Reference:** 200 simulated datasets; scale factor and df from the mean and variance of the statistic; rescaled statistic against
  chi-square (pp. 572–573, 576). No refit. The df are not reduced, because the item parameters are the generating ones in data and
  resamples and are never estimated (note 1, p. 582).
- **Design:**
  - Model: graded response, known parameters. Six NAEP reading items, five binary and one with three categories (Table 3, p. 575),
    copied to 12 (and 24) items (p. 574). N = 500, 1,000, 2,000; 100 replications. θ normal, or skewness .75 with kurtosis 0 (p. 576).
  - Misfit: a parameter of one item is altered in the computation of the statistic, not in the data (p. 576). Slope +.3 or +.5 for item 3
    (binary) or item 6 (three categories); threshold +.25 for item 3, or b1 or b2 of item 6. A shift of .5 in a threshold is announced
    (p. 574) but not studied (p. 578).
- **Results** (all at .05, X²*, θ normal; Tables 4–5, pp. 578–579):
  - Level without misfit: .042–.049 with 12 items, .066–.072 with 6.
  - Items that follow the model next to the altered one: .047–.093 with 12 items (mean .062; 2 of 21 means above .075, none above .10)
    and .048–.170 with 6 items (mean .074; 9 of 21 above .075, 2 above .10). The worst is a shift of b1 of item 6 with 6 items:
    .076, .102, .170 at N = 500, 1,000, 2,000.
  - Power, 12 items: slope +.3 .45–.94; slope +.5 .81–1.00; threshold .74–1.00.
  - Power, 6 items: slope +.3 .26–.78; slope +.5 .45–.99; threshold .69–1.00.
  - 12 items beat 6 items in 14 of 21 cells, tie in 5 and lose in 2 (mean difference .11). The two- and three-category items have no
    consistent order.
  - 24 items, N = 500, item 3: .48 (slope +.3) and .71 (+.5), against .45 and .81 with 12 items (p. 580).
  - G²* has similar level and slightly less power; one example: .76 against .81 (pp. 579–580).
  - Skewness .75 with normal weights and resamples: 12 items, N = 1,000, level 26.1, 15.6, 15.4% at α = .10, .05, .01, as printed
    (.05 and .01 nearly equal: misprint? inference).
    It gets worse with larger N and fewer items; power was therefore not studied (p. 580). No table. The author asks for a study of weights
    estimated from the data (p. 582).
- **Authors' conclusion:** level holds with normal θ; with 12 or more items power is adequate from N = 500 (slope +.5, threshold +.25)
  and high from 1,000; 6 items are less encouraging (p. 580).
- **Limits:**
  - Known item parameters, no estimation: neither level nor power of the test in use.
  - The data always follow the graded model; "misfit" is a wrong parameter in the computation. The paper does not say clearly whether the
    posterior weights and the resamples use the altered or the generating value.
  - One altered item; the effect of several is said to be unknown (p. 577).
  - The text says for 6 items that the level holds except in one case (p. 578). Three means there (and one with 12 items) lie above .09,
    the upper limit of the author's interval for 100 tests (p. 577).
  - Suspicious repeats (inference: copying errors): in Table 5, item 6 with slope +.3 has the same six values at N = 1,000 and 2,000, and
    with slope +.5 the same three power values at N = 500 and 1,000. In Table 4 the other-items rows of item 3 and item 6 under slope +.3
    are identical. The last row of Table 5 is misaligned in print, but its nine values can be read.
- **For lavDiag:**
  - (inference) With 6 items one altered threshold can push the rejection of the other items above .10 at large N. A flag is relative.
  - (inference) A skewed factor breaks a reference that assumes a normal one. This is one of the early warnings, with a single reported cell.
  - (inference) The power figures are upper bounds of little use for estimated parameters.
- **Checked:** 2027-01-01, every number of Tables 4 and 5 and the text of pp. 566–582.

#### Sinharay (2006)

- **Title:** Bayesian item fit analysis for unidimensional item response theory models.
- **Question:** Do posterior predictive checks with the sum-score statistics of Orlando and Thissen keep their level and find misfitting items?
- **Statistics:**
  - `S-X2`, `S-G2`: persons grouped by raw score 1 to I − 1; observed against expected proportion correct (Eqs. 1–2, p. 431); expected values by the Lord–Wingersky recursion (Eq. 4, p. 432). Frequentist form: chi-square with I − 4 df for the 3PL, score groups pooled until the expected count is at least 1 (p. 431).
  - `PPC(S-X2)`, `PPC(S-G2)`: the same quantities as discrepancy measures (p. 436). The posterior predictive p-value is the share of draws in which the statistic of a replicated dataset reaches the statistic of the observed data, both computed at the same drawn parameters (Eq. 8, p. 434).
  - Item fit plot: observed proportion per raw score against boxes of replicated proportions, whiskers at the 2.5th and 97.5th percentiles (p. 435; Figs. 1, 2, 6, 7). It has no decision rule for the whole item.
- **Design:**
  - Fitted by MCMC: 2,000 burn-in, 10,000 iterations, every 10th kept; priors on slope, difficulty and guessing (pp. 436–437). 100 datasets per condition. Binary items, one factor, no missing data. The distribution of θ is not stated.
  - Study 1: 30 items, N = 2,500; 1PL, 2PL, 3PL data, fitted with the same or a simpler model (p. 436).
  - Study 2 (pp. 440–441): 3PL fitted; 10, 30, 78 items; N = 500 to 4,000; then 10% or 20% of items with a wrong curve: non-monotone at low θ (type 1), upper asymptote .7 (type 2), plateau in the middle (type 3), difficulty shifting by score group (type 4, Glas & Suárez-Falcón). With 10 items only types 2–4 occur.
- **Reference:** posterior predictive distribution; parameters are drawn from the posterior and one dataset is replicated per draw; the model is not fitted again.
- **Results:**
  - Level, study 1: .04–.05 for X², .05 for G². Power: 2PL data under 1PL .60 (G² .62), 3PL data under 1PL .62 (.64), 3PL data under 2PL .12 (.11) (Table 1, p. 437). The Rasch model misses items whose true slope is near the common one (Fig. 4, p. 439).
  - Level, study 2: PPC .03–.04 in all 12 cells; S-X² with chi-square .05–.09, with 10 items .07–.09 (Table 2, p. 441).
  - Fitting items next to misfit: PPC .03–.05; S-X² .04–.12, with 10 items .08–.12 (mean .106) (Tables 3–4, p. 442).
  - Power: PPC is never higher than S-X² (lower in 20 of 28 cells, equal in 8). Mean gap .101 at N = 500, .086 at 1,000, .043 at 2,000, .009 at 4,000; largest .21.
  - 10 items, N = 500: .28 against .49 (type 4), .11 against .25 (type 3), .10 against .28 (types 2 and 3). At N = 1,000: .71/.83, .18/.32, .23/.40.
  - Computing: 4.5 hours (10 items, N = 500) to 230 hours (78 items, N = 4,000) on a Pentium 4 (Table 2); apparently per cell of 100 datasets (inference from p. 437). With a posterior sample already stored, minutes to a couple of hours per assessment (p. 447).
- **Author's conclusions** (pp. 447–448): PPC keeps level and false alarm rate, and is conservative. With 30 or more items and 1,000 or more persons S-X² is reasonable, at least as powerful and preferable because it costs less. The Bayesian measures are for few items or persons. The author explains the low power by the conservatism of the method and the flexibility of the 3PL (pp. 442–443).
- **Argument on the chi-square reference** (p. 433): by Chernoff and Lehmann, S-X² with item parameters estimated from ungrouped data has no limiting χ²(I − 4); its quantiles lie between those of χ²(I − 4) and χ²(I − 1).
- **Limits:**
  - S-X² uses other estimates (marginal ML, PARSCALE), and the two tests do not have equal level, so the power gap mixes method and size.
  - Smallest N 500, smallest test 10 items; binary items; 100 datasets per condition.
  - Study 2 fits the 3PL only; with 10 items one or two items misfit.
  - Section 6.1 says 40 items where the generating list and Table 2 have 30 (p. 440).
  - The NAEP example (p. 446) has no known truth; flags of S-X² in subsets are called wrong by comparison with the full data.
- **For lavDiag:**
  - (inference) A simulated reference with fixed or drawn parameters and no refit can be conservative; it held the level here on a sum-score statistic.
  - (inference) This paper does not compare with a bootstrap that refits, so it does not show that refitting is needed or not.
  - (inference) For 10 items and N = 500 the price in power is large for the subtler forms of misfit.
- **Checked:** 2027-01-01, every number of Tables 1 to 4 and the text of pp. 431–448.

#### Kondratek (2022)

- **Title:** Item-fit statistic based on posterior probabilities of membership in ability groups.
- **Question:** Can a Wald test on posterior-weighted item means in intervals of the latent variable test single items without resampling, and how do its level and power compare with S-X² and Stone's statistic?
- **Statistics:**
  - `Wald` (their χ²w): r intervals Δk cover the whole θ axis (Eq. 4, p. 465). τ_ki is the posterior probability of person i for Δk, given all responses including the tested item (Eq. 6, p. 465).
  - Observed: mean of the item response weighted by τ (Eqs. 7, 14, pp. 466–467). Expected: the τ-weighted mean of e_jki, the probability of a correct answer given the *other* items and θ in Δk (Eqs. 11, 12, 15, pp. 466–467). So it is not the model curve averaged over the interval.
  - V: τ_ki τ_hi (y − O_k)(y − O_h), summed over persons, divided by the two sums of τ (Eqs. 10, 16, pp. 466–467). W = (O − E) V⁻¹ (O − E)' (Eqs. 5, 13). V has no term for the estimated item parameters; their only account is df = r − q, q the estimated parameters behind E (pp. 465, 467).
  - Intervals are specific to the item: m_k π_k(1 − π_k) about equal over intervals, π_k the model proportion in the interval and m_k the expected count (Eqs. 18–19, p. 468). Equally probable intervals failed for a very easy item (Figure 1, pp. 469–470).
  - r = q + 1 for 2PL and 3PL (df = 1). 1PL: r = 3 if the criterion exceeds 20, else 2 (p. 470).
  - Binary items, one factor. The author says Eq. 5 applies to ordinal items and several factors too, and calls this straightforward (pp. 465, 476); neither is derived in detail or studied.
  - `S-X2`: computed with uirt (p. 468); chi-square reference (df and collapsing not described). `X2*` (Stone): not run here; numbers copied from Stone & Zhang (2003), p-values by resampling (p. 464).
- **Design:**
  - uirt (Stata), EM, 51 quadrature points (pp. 467–468). θ from N(0,1) in all studies. 10,000 replications.
  - Study 1 (number of intervals): 1PL, 2PL, 3PL; 10 and 40 items; N = 400, 4,000; marginal difficulty .5, .9 (.3 for 3PL) (p. 470).
  - Study 2: 10, 20, 40 items; N = 500, 1,000, 2,000; slopes 1.2 and 2.2, difficulties −2 to 2; 3PL data with c = .25 except the easiest items (p. 471). Level: 2PL data and model. Misfit: 2PL data/1PL, 3PL data/1PL, 3PL data/2PL fitted. Missing: 50% of the answers to each item removed at random, only 20 and 40 items with N = 1,000, 2,000 (p. 471).
  - Study 3: one bad item in 10, 20, 40, 80 items; N = 500–2,000 (p. 476). BAD1: not monotone at the low end (fitted as 3PL with priors). BAD2: upper asymptote .7. BAD3: two-term curve (see Limits). Other items 2PL.
- **Reference:** chi-square with r − q df; no simulation, no refit.
- **Results:**
  - Level, mean over items: `Wald` .037–.051 with complete data, .041–.048 with 50% missing; S-X² .047–.050 (Table 1, p. 472). For slope 2.2 and medium difficulty `Wald` is conservative, less so in longer tests (Figure 3, pp. 473, 475).
  - Power, Study 2 (Table 2, p. 474): `Wald` is above S-X² in 27 of 27 cells. 3PL data/2PL fitted: `Wald` .21–.62, S-X² .07–.17. At N = 500, 10 items: 2PL/1PL .35 against .24; 3PL/1PL .48 against .37; 3PL/2PL .24 against .07.
  - Study 3 (Table 3, p. 475): higher in 34 of 36 cells, equal (1.000) in 2. At N = 500, 10 items: BAD1 .63 against .38, BAD2 .23 against .13, BAD3 .52 against .22.
  - Against the copied `X2*` (Table 2): `Wald` is higher in 11 of 27 cells, all 9 of 3PL/2PL and 2 with 40 items for 2PL/1PL. With 10 and 20 items and a 1PL fitted, `X2*` is higher in every cell (by up to .21). The author: power of `X2*` seems not to depend on test length, so it is useful for short tests (p. 475).
  - Missing data: power with 50% missing is .06–.37 below complete data of the same N and length, and within .02 of complete data with half the N and half the items (Table 2).
  - Number of intervals (Figure 2, p. 471; one item of difficulty .5, 3PL data): with a 1PL fitted and N = 400, power falls from 2–3 to 10 intervals. With a 2PL fitted it falls somewhat for 10 items but not for 40 items. The level rises clearly only for N = 400 with 40 items. The text says this also holds elsewhere, most for difficult items in small samples (online supplement, p. 470).
  - Caution for very easy or hard items in small samples; m_k π_k(1 − π_k) > 20 is suggested as a guide (p. 470).
- **Limits:**
  - The author tests his own statistic. Normality of O and consistency of V are assumed, not proved; the effect of using ML estimates is not derived (p. 477).
  - No factor that is not normal (other quadrature is only suggested, pp. 476–477), no ordinal items, no several factors, at least 10 items, at most one bad item in Study 3. No rates for items that fit next to misfitting ones.
  - `X2*` comes from another study with about 100 replications (p. 475) and is printed without decimals.
  - Missing completely at random only (inference from "random", p. 471).
  - The text gives the level of `Wald` as .037–.045 (p. 475); Table 1 goes to .051.
  - The printed BAD3 puts a falling term at b − d = −4, so over the bulk of θ the curve is a logistic curve with upper asymptote .55. Sinharay (2006, p. 441) and Liao et al. (2025, p. 10) print the same item with two rising terms, which gives a plateau, so this is a misprint (inference). The slopes "1.7, 2.5" etc. probably mean 1.7 times 2.5 (inference from Liao et al.).
  - In 3PL/2PL some items have c = 0 and so follow the fitted model; the tables seem to average over all items (inference).
- **For lavDiag:**
  - (inference) A test without resampling that beats S-X² for binary items under ML. Nothing here covers 3–8 items, and where `X2*` is ahead, it is most ahead in short tests.
  - (inference) With WLSMV, r − q df has no basis. One would have to linearise O − E in the estimates with the influence function of lavaan's estimator (thresholds and loadings), add that to V, and take df from the rank of the resulting matrix; or use a simulated reference with refit. The posterior under the probit model replaces τ and e.
  - (inference) For ordinal items the response becomes category indicators or the item score; df and the interval rule would have to be chosen anew.
- **Checked:** 2027-01-01, every number of Tables 1 to 3 and the text of pp. 463–477. The online supplement was not read.

#### Liao, van Rijn & Sinharay (2025)

- **Title:** An evaluation of item fit based on generalized residual item response functions.
- **Question:** Can the residuals of the item curve be summed into one chi-square test per item that accounts for the estimated item parameters, and how does it perform for the 2PL model?
- **Statistics:**
  - `Wald`, corrected (X̂²w): K intervals; observed proportion weighted by the posterior probability of the interval (Eqs. 21–22, p. 6). Expected: the model curve integrated over the interval with the normal density (Eq. 23, p. 6), not Kondratek's expectation from the other items.
  - V̂: as Kondratek's, but each residual y − Ô has a correction c'∇ℓ_i from the person's score vector and the cross-product information matrix (Eqs. 24–25, p. 7; after Haberman et al., 2013). X̂² = (Ô − Ê)' V̂⁻¹ (Ô − Ê), chi-square with K − p df, p = 2 (Eq. 26, p. 7). So 1 df for K = 3 and 3 df for K = 5. No derivation of the df is given.
  - `Wald`, uncorrected (X²w): the same without the correction; the authors call it close to Kondratek's (p. 7).
  - Intervals: adaptive as in Kondratek (2022), n_k E_k(1 − E_k) equal over intervals (pp. 4, 7); 3 or 5.
  - `S-X2` and `Q1`: R package mirt (p. 7); their settings are not described.
- **Design:**
  - Fitted: 2PL (estimation software not stated). θ from N(0,1); binary items; one factor; no missing data. 200 replications.
  - 20 and 40 items; N = 200, 500, 1,000; log a ~ N(0, 0.25), b ~ N(0, 0.8) (pp. 7–8).
  - Misfit (p. 10): all items 3PL (c ~ Beta(8, 32)) or 4PL (also d ~ Beta(32, 8)); 10% of items 3PL or 4PL; or one added bad item: not monotone at the low end, flat in the middle, or wavy (curves in Figure 2).
- **Reference:** chi-square; no simulation, no refit.
- **Results:**
  - Level, mean over items (Table 1, p. 8): corrected .050–.061 with 3 intervals (mean .056) and .050–.080 with 5 (mean .065); above .075 in 2 of 6 cells with 5, both N = 200. Uncorrected .049–.060 and .050–.078. S-X² .043–.050. `Q1` up to .52 (20 items, N = 1,000); it was left out of the power study (p. 9).
  - At N = 200 the authors report inflation for very difficult items, presumably from few persons in some intervals (p. 9). Figure 1 shows smoothed mean p-values, not rejection rates.
  - All items 3PL (Table 2, p. 11): `Wald` .10–.29, S-X² .05–.07. All 4PL: .06–.09 against .04–.06. The 2PL adapts more easily to the more symmetric 4PL curves (pp. 11–12).
  - 10% of items (Table 3, p. 12): 3PL: `Wald` .08–.23, S-X² .07–.12. 4PL: .06–.12 against .04–.10. S-X² is higher in the two cells with 20 items, N = 200 and 1,000 (4PL, both K).
  - Bad items (Table 4, p. 13): not monotone: `Wald` .96–1.00, S-X² .79–1.00. Flat middle: .33–.99 with 3 and .36–.99 with 5 intervals, S-X² .16–.86.
  - Wavy item: with 3 intervals `Wald` .04–.09 and S-X² .07–.33, S-X² higher in all 6 cells. With 5 intervals `Wald` .07–.69, at or above S-X² (.07–.33) in all 6; at N = 200 both are .07–.09.
  - Over all 84 power cells the corrected statistic is above S-X² in 65, equal in 9, below in 10.
  - Items that follow the model next to misfit (Tables 3–4): `Wald` .049–.062 with 3 and .052–.081 with 5 intervals (the high values at N = 200); S-X² .038–.060. They exceed the matching level cells of Table 1 by less than .01, so these misfits hardly spill over.
  - Corrected and uncorrected differ by at most .0037 in level and in items that fit, and .02 in power; corrected is never lower.
- **Limits:**
  - The authors test their own statistic. Binary items, 2PL, normal θ, 20 and 40 items, at most 10% or one item with misfit apart from the model-wide cases. No Stone statistic, no RMSD; the authors call the comparisons limited (p. 14).
  - The small "gain" of the correction comes with equally higher rejection of fitting items; power is not size-corrected. The abstract's "slightly better results in small samples" does not hold for the level: at N = 200 the corrected statistic rejects more (Table 1).
  - The discussion calls the power considerably larger than that of S-X² (p. 14); for the wavy item with 3 intervals and in two 4PL cells it is lower.
  - Formulas as printed need checking before use (inference): Eq. 23 lacks the division by the probability of the interval (compare Eq. 8); Eq. 25 has no weight τ, unlike Eq. 19; Eqs. 11–12 do not normalise e, unlike Kondratek's Eq. 11.
  - The paper does not say how bins, integrals and X̂² were computed, or whether a bad item is among or on top of the 20 or 40.
  - The authors' advice: none on the number of intervals. Extension to multidimensional and multigroup models is planned, not done (p. 14).
- **For lavDiag:**
  - (inference) In this design the correction of V changes almost nothing, even at N = 200. That does not show the same for 3–12 items, where the parameters and the posterior depend more on the tested item.
  - (inference) The number of intervals trades level at small N against power for wavy curves: 5 intervals find waves but reach .08 at N = 200.
  - (inference) Low power for 3PL and 4PL data means lower and upper asymptotes are largely absorbed by the estimates.
- **Checked:** 2027-01-01, every number of Tables 1 to 4 and the text of pp. 2–14.

#### Ranger & Brauer (2022)

- **Title:** On the generalized S − X²-test of item fit: some variants, residuals, and a graphical visualization.
- **Question:** Do other versions of S-X² for ordinal items keep the level without pooling cells, and how can the form of a misfit be shown?
- **Statistics:** all compare, for one item, the joint counts of response category x and total sum score s (all items) with their expectation at the ML estimates.
  - `S-X2`: Pearson form over s = M to S − M, with expected counts rescaled to the observed number at each score (Eq. 4, p. 207; M highest category, S highest score). Chi-square with M(S − 2M + 1) − (M + 1) df, on heuristic grounds (p. 207). Three variants: no pooling, pooled to expected counts of at least 1 (the mirt default) or at least 5 (pp. 212–213).
  - `LI`: sum of squared differences of observed and expected joint counts, divided by N, without rescaling (Eq. 5, p. 208). It therefore also reacts to a misfit of the score distribution (p. 226).
  - `S-R2`: sum of the squared S-X² residuals without the highest category, divided by N (Eqs. 7–8, pp. 209–210). Their covariance matrix comes from the delta method.
  - p-values of LI and S-R²: gamma with shape c₂/2 and scale 2c₁, where c₁ = Σλ²/Σλ and c₂ = (Σλ)²/Σλ² from the eigenvalues λ of the covariance matrix (Eqs. 6, 9, pp. 208–210).
  - Post hoc: a Wald test of each residual (one score, one category) (p. 213).
- **Design:**
  - Fitted: graded response model, marginal ML in mirt; 5 categories; one factor, normal; no missing data mentioned; 1,000 replications (pp. 212–213).
  - Level: 5, 10, 20 items; N = 125, 250, 1,000.
  - Power: 10 items and N = 1,000 only; items 3 and 8 misfit (pp. 216, 219–220).
  - A, "heteroscedastic": the residual SD of the latent response is multiplied by exp(0.25 θ) (p. 216).
  - B, "not monotone": the expected latent response falls quadratically up to θ = 0 and rises linearly above (p. 219).
- **Reference:** chi-square or gamma as above. Nothing is simulated or fitted again.
- **Results:**
  - Level, mean over items (Table 1, p. 214): S-R² .043–.059, LI .048–.061 (both without pooling).
  - S-X²: no pooling .068–.126 (above .10 in 6 of 9 cells); at least 1: .045–.076 (highest with 20 items, N = 125); at least 5: .052–.383 (at N = 125: .258–.383).
  - Power A (Table 2, p. 217): S-X² .324, S-R² .232, LI .206 with pooling; .172 (S-R²) and .190 (LI) without. Fitting items: .041–.068.
  - Power B (Table 3, p. 220): LI .418, S-R² .283, S-X² .146 with pooling; .091 (S-R²) and .126 (LI) without.
  - Fitting items in B: LI .103 (pooled) and .110, S-R² .058 and .067, S-X² .057. The authors call LI unspecific and S-R² with pooling better in this respect (p. 221).
  - Wald tests of residuals (Figs. 1, 2, 4, figures only): level near .05 except at rare extreme scores (p. 214); for misfit B the rate reaches only about .20 (p. 221).
- **Display** (pp. 210–212): a latent value and logistic errors are drawn until the simulated pattern has the person's response to the item and the person's rest score; the error of the item is kept. The errors and their squares are plotted against the rest score with a loess curve and the expected value (0 and π²/3). No band of any kind (Figs. 3, 5, 6). The authors offer it as a supplement to tests (pp. 210–211).
- **Limits:**
  - Power from one test length, one N, two shapes of misfit, always 2 of 10 items. The pooling rule for LI and S-R² in the power study is not given exactly (p. 216).
  - No correction for many tests (p. 217).
  - The text gives .393 as the power of S-R² at .05 (p. 221); Table 3 has .283, and .393 is its value at .10.
  - The online appendices (covariance matrices, item parameters, curves) are not in the PDF.
  - Software: S-X² is in mirt; the authors' R scripts are available on request (p. 216).
  - The authors conclude that S-R² keeps the level in small samples and up to 20 items (p. 226).
- **For lavDiag:**
  - (inference) S-R² with pooling is a reference without simulation that keeps the level from 5 items. Its power against S-X² is mixed: lower in A, higher in B.
  - (inference) The covariance matrices rest on ML; for WLSMV they need the influence of that estimator on the item parameters and have to be derived again.
  - (inference) Continuous items have no cells of category by sum score; statistic and covariance would be a new construction. Missing data and several factors (which sum score) are not covered either.
  - (inference) With a parametric bootstrap none of these derivations is needed. The display draws errors conditional on the rest score, so it also needs new work for WLSMV (normal errors) and has no test in it.
- **Checked:** 2027-01-01, every number of Tables 1 to 3 and the text of pp. 205–226. The online appendices were not read.

#### Han, Sinharay, Johnson & Liu (2023)

- **Title:** The standardized S-X² statistic for assessing item fit.
- **Question:** Can S-X² be standardized so that it has a known asymptotic chi-square distribution, and what does that change in level and power?
- **Statistics** (binary items only):
  - `S-X2`: J − 1 groups by sum score (scores 0 and J drop out); S-X² = v'v, with v the standardized differences of observed and expected proportions correct (Eqs. 3–5, p. 5). df = J − L − 1, L parameters of the item (p. 11). Groups with an expected size below 5 are merged (p. 5).
  - Why chi-square is not exact: item parameters come from marginal ML on the ungrouped data, not from the grouped data (minimum chi-square). For Pearson's statistic, Chernoff and Lehmann showed that the result is then larger than chi-square with K − L − 1 df (Eq. 8, p. 6). The authors carry this over to S-X² by analogy (pp. 6–7).
  - `S-X2`, variant Rao-Robson: v'Σ⁻¹v, chi-square with J − 1 df (Eq. 24, p. 10).
  - Σ ≈ I + 2 A B⁻¹A' + A Σ_η A' (Eq. 23, p. 10). A: derivatives of the expected proportions with respect to the tested item's parameters, scaled by group size and binomial variance (Eq. 13, p. 8). B: Hessian of the grouped log-likelihood (p. 10). Σ_η: covariance matrix of the item's estimates from the IRT program (p. 8; mirt is named as one that gives it, p. 17).
  - So Σ accounts for the estimation of the tested item's parameters. Merging is left out of the derivation (p. 5).
- **Design:**
  - Fitted: Rasch, 2PL, 3PL data with the generating model (level, 2PL only); Rasch to 2PL data, Rasch and 2PL to 3PL data (power). Marginal ML; the program is not named (p. 11).
  - 10, 20, 40 items; N = 500, 1,000, 2,000, 4,000; 100 replications; slopes U(1, 2), difficulties U(−3, 3), guessing U(.05, .3), drawn anew in each replication (p. 11).
  - One factor, normal (stated as a limit, p. 14). No missing data mentioned.
  - Misfit only as a wrong model family for the whole test (p. 11). No test with some misfitting and some fitting items.
- **Reference:** chi-square; no simulation, no refit.
- **Results:**
  - Level (Table 1, p. 7): S-X² .051–.092, above .05 in all 12 cells, highest with 10 items and N = 500. Rao-Robson .035–.054, lower than S-X² in all 12 cells; with 10 items .035–.044.
  - Power (Table 2, p. 12): Rao-Robson is never higher (equal in 1 of 36 cells). It loses 0–.14, on average .050. Largest loss: 3PL data, Rasch fitted, 10 items, N = 4,000 (.82 against .68).
  - Rasch fitted: at N up to 1,000, S-X² finds .17–.49 and Rao-Robson .17–.40; at N = 4,000 .77–.82 and .66–.76.
  - 3PL data, 2PL fitted: S-X² .06–.15, Rao-Robson .04–.13. The authors explain this by the 2PL being able to absorb most 3PL curves (p. 12).
  - Real test, 46 binary items, N = 2,000: flagged by S-X² / Rao-Robson: Rasch 33/31, 2PL 18/12, 3PL 6/3 (Table 3, p. 13).
  - The authors find Rao-Robson closer to the nominal level but slightly conservative, and advise using it together with graphics and tests of item pairs (p. 14).
- **Limits:**
  - The authors test their own statistic; 100 replications.
  - Power is not adjusted for size. That S-X² is ahead only because of its higher level is the authors' guess ("likely", pp. 11–12), not tested.
  - Text against tables: "closer to .05 across conditions" (p. 14) fails in 2 of 12 cells (20 and 40 items, N = 4,000). Power does not come near 1.0 (p. 12); the highest value is .82.
  - Polytomous and mixed items, non-normal and multidimensional latent variables are left open (p. 14).
  - The parameters of the other items, which enter the expected proportions, are not in Σ (inference from p. 5 and Eq. 23).
  - The step from Eq. 21 to 22 drops a covariance because two estimates agree in large samples. A grows with √N, so this is not evident. The usual Rao-Robson argument for a full ML estimate gives I − A Σ_η A', which is not Eq. 23 (inference; check before any implementation).
- **For lavDiag:**
  - (inference) The correction removes the liberal level of short tests but finds nothing that S-X² does not. With a simulated reference it is not needed for the level.
  - (inference) Eq. 23 cannot be taken over for WLSMV, ordinal or continuous items; it would have to be derived again, with all parameters that enter the expected values.
- **Checked:** 2027-01-01, every number of Tables 1 and 2 and the text of pp. 5–14.

#### Stone & Hansen (2000)

- **Title:** The effect of errors in estimating ability on goodness-of-fit tests for IRT models.
- **What we need:** how often `Q1` on estimated scores (10 groups, EAP, expectation at the group median) rejects items that follow the model, at .05, with chi-square of 40 df (Table 4, p. 985; items 2, 4 and 7):
  - 8 items: .746–1.000; mean of the statistic 63.7–150.1 instead of 40 (N = 1,000 and 2,000).
  - 16 items: .152–.882; mean 45.8–71.0.
  - 32 items: .071–.098 at N = 1,000 and .137–.251 at N = 2,000; mean 41.6–48.8.
  - With the true θ the same statistic rejects .042–.073 (Table 3, p. 982), so the authors trace a noteworthy part of the problem to the uncertainty of θ (p. 986): persons land in the wrong group (p. 978). They suggest that shrinkage of Bayesian estimates at the extremes, magnified by N, may explain the rest (pp. 984–985). `G2` is worse: .142–.396 with 32 items (Table 5, p. 986).
  - No test length is recommended. The problem is called serious for 8 and 16 items and for any instrument that measures the trait imprecisely (p. 990). With 32 items and N = 1,000 the authors find Pearson close to the results with true θ (p. 984).
- **Design:** graded response model, five categories, 8, 16, 32 items (16 and 32 repeat the 8 parameter sets), N = 1,000 and 2,000, θ N(0,1), true item parameters, 1,000 replications; a constant of .000001 replaces zero observed cells (pp. 979–981).
- **Limits:** level only, no misfit; item parameters not estimated; no test shorter than 8 or N below 1,000; three of eight items shown. The alternative statistic from posterior pseudo-counts (pp. 987–989) is only described; that resampling keeps its level is cited from Stone (2000), not shown here.
- **For lavDiag:** (inference) with 3–12 items per factor, a statistic on point scores with a chi-square reference is unusable; the reference must reproduce the error of the scores, as a simulated one with the same scoring does. (inference) The paper says nothing about power.
- **Checked:** 2027-01-01, Tables 3 and 4 and the statements that the review uses.

#### Louis (1982)

- **Title:** Finding the observed information matrix when using the EM algorithm.
- **What we need:** the score and the observed information of the observed data from complete-data quantities (p. 227).
  - Notation: S, S* = gradients of the complete-data and observed-data log-likelihoods; B = the negative second derivative matrix for the complete data; X ∈ R = the complete data that agree with the observed y.
  - Eq. 3.1: S*(y, θ) = E_θ[S(X, θ) | X ∈ R], and S*(y, θ̂) = 0.
  - Eq. 3.2: I_Y(θ) = E_θ{B(X, θ) | X ∈ R} − E_θ{S(X, θ) Sᵀ(X, θ) | X ∈ R} + S*(y, θ) S*ᵀ(y, θ). So: plus the expected complete information, minus the expected outer product of the complete score, plus the outer product of the observed score.
  - The appendix (p. 232) derives the same signs: the second derivative is E(λ″) + E(SSᵀ) − S*S*ᵀ (λ = complete log-likelihood), and Eq. 3.2 is its negative.
  - Eq. 3.3: at θ̂, I_Y = I_X − I_{X|Y} (information of the complete data minus the missing information).
  - Independent cases (p. 228): the score is the sum of the individual conditional scores (Eq. 3.1′). Eq. 3.2′, at θ̂: Σ E{B_i} − Σ E{S_i S_iᵀ} − 2 Σ_{i<j} E{S_i} E{S_j}ᵀ, each expectation given case i (or j).
- **Limits:** formulas for maximum likelihood with regularity conditions (p. 227). No item response or factor model, no test statistic, no simulation of a test.
- **For lavDiag:** (inference) Eq. 3.1 gives the score of an extra item parameter from the posterior distribution at the fitted values. It assumes an ML fit; for WLSMV estimates that score does not sum to zero over the estimated parameters by construction, and this paper says nothing on it.
  - (inference) Because the summed score is zero at θ̂, Eq. 3.2′ equals Σ E{B_i} − Σ E{S_i S_iᵀ} + Σ S*_i S*_iᵀ, which needs no double sum. The printed "2 Σ_{i<j}" is to be read for matrices as the sum over all i ≠ j.
- **Checked:** 2027-01-01, the formulas (pp. 227–228 and 232).

#### Rayner, Thas & Best (2009)

- **Title:** Smooth tests of goodness of fit: Using R (2nd ed.).
- **What we need:** theory of smooth tests for independent observations from one distribution.
  - Definition: the null density f is multiplied by exp(θ₁h₁ + … + θ_k h_k), with h orthonormal under f. The score test of θ = 0 is S_k = ΣU_i², U_i = Σ_j h_i(X_j)/√n, asymptotically χ² with k df if f is fully specified (Theorem 4.2.2, pp. 56–59). Estimated parameters change the covariance of the score (Theorem 6.1.3, p. 100).
  - Order: the test sees only the projection of a deviation on its k functions. A further function adds sensitivity in its direction and takes some from the first k ("dilution", p. 59). Low order, typically up to about 4, plus a look at the components (pp. 60–61). For normality with n = 20, orders 3 to 6 together find three alternatives clearly more often than orders 3 and 4 alone, and are never clearly worse (Table 6.1 and text, p. 104).
  - Order from the data (a BIC rule): with χ²₁ critical values the level is too high, so simulated ones are needed (pp. 60–61); with estimated parameters convergence is called extremely slow (pp. 101–102).
  - Components: the variance of component r depends on moments up to 2r, so a large one need not mean a deviation of order r (pp. 59, 189); its mean reflects any of the first r moments (p. 190). Rescaled components repair this only asymptotically. In their simulation at n = 1,000 the rescaled 4th component rejects a true logistic model in .10–.17 (Table 9.4, pp. 197–198), and the authors see little practical value in rescaling (p. 198). Say a component "suggests" or "reflects" a deviation (p. 223).
  - Reference: with ML estimates of a normal model, χ² critical values are not fully satisfactory even at n = 90; the simulated 5% points are about χ²(1 − 1.6/√n) for n ≥ 15, so χ² is conservative there (p. 104). Where simulation studies were done, convergence was slow enough that parametric bootstrap p-values are recommended (p. 223; also p. 61). Recipe: estimate, simulate B samples (e.g. 10,000) of size n, take the share of statistics at least as large as observed (p. 247).
  - Pearson classes: uniformity, n = 20, equiprobable classes, approximate (noncentral χ²) powers: 10 classes are inferior for alternatives of low order, e.g. .374 against .609 with 2 classes; for two others 10 classes are best (Tables 5.2, 5.3; pp. 69–71). The authors advise many classes with only the first few components, or 2–4 classes if only Pearson's statistic is used (p. 71).
- **Limits:** no latent variables and no items; none found by text search. Read in part; the authors write about their own family of tests; the powers of Table 6.1 rest on 200 samples (p. 104).
- **For lavDiag:** (inference) Supports a sum of a few low-order components with a simulated reference that re-estimates in each sample, and no verbal diagnosis from one component. The numbers do not carry over to item curves.
- **Checked:** 2027-01-01, pp. 59–61, 69–72, 102–104 and 223. The rest was not read again.

### Factor that is not normal

#### Liang, Wells & Hambleton (2014)

- **Title:** An assessment of the nonparametric approach for evaluating the fit of item response models.
- **Question:** Does `RISE` keep its level and find misfitting items in long tests of mixed format, also with a skewed latent variable, compared with G² and S-X²?
- **Statistics:**
  - `RISE`: square root of the mean, over K − 1 curves of the item, of the mean squared difference between smoothed and parametric curve at Q points (e.g. 100) (Eq. 1, pp. 3–4).
  - Curves are smoothed by kernel smoothing with a fast Fourier transform (p. 3). The kernel, the bandwidth and the ability values used for smoothing are not stated.
  - The parametric curve is fitted to the smoothed curve, not taken from a fit of the IRT model to the data (p. 3): 2PL and graded response by maximum likelihood (EM, Newton–Raphson) with smoothed probabilities in place of proportions and weights per point; 3PL by a chi-square merit function; generalized partial credit by least squares on the adjacent-category logits.
  - `G2` from PARSCALE; `S-X2` from the SAS macro IRTFIT (p. 9).
- **Design:**
  - Tests of 30 or 60 items: two thirds 3PL, one sixth 2PL, one sixth five-category generalized partial credit or graded response items (p. 8). The shortest test has 30 items.
  - N = 500, 2,000, 10,000; θ normal or with skewness .95 or −.95 (pp. 6–7); one factor; no missing data mentioned; 100 replications.
  - 20% of the items follow "empirical" curves smoothed from a statewide test (p. 9, Figure 1). The share is not varied (pp. 7–8).
  - The other 80% of the same datasets give the type I error rate (p. 8). No dataset is free of misfit.
- **Reference:** parametric bootstrap: data from the fitted parametric curves with N θ from N(0,1); smoothing and parametric fit are repeated in each of M datasets (e.g. 100); the item is flagged above the 95th percentile (pp. 4–6). G² and S-X²: chi-square.
- **Results:** (items that follow their model)
  - `RISE` .026–.054 in all 72 cells, normal or skewed (Tables 1, 3, 5, pp. 6, 8, 10).
  - `G2` .06–1.000; above .10 in 47 of 72 cells.
  - `S-X2`, normal θ: .001–.064, mean .022, so mostly conservative (Table 1).
  - `S-X2`, skewed θ: .015–1.000; above .10 in 42 of 48 cells (Tables 3, 5). With N = 500 and 30 items it is .19–.98 (skewness −.95) and .26–.83 (.95). With 60 items it is .015–.045 (−.95) and .027–.211 (.95).
  - The authors say that S-X² kept its level under skew with N = 500 and 60 items (p. 15). Table 5 shows .211 and .198 there for the polytomous items.
- **Results:** (power)
  - Normal θ, N = 500, 2,000, 10,000: `RISE` .270–.369, .596–.910, .998–1.000; `S-X2` .010–.150, .053–.830, .969–1.000 (Table 2, p. 7).
  - Skewed θ, N = 500: `RISE` .289–.689 (−.95, Table 4, p. 9) and .488–.656 (.95, Table 6, p. 12). This is above the normal case; the authors do not discuss it.
  - `RISE` is never below `S-X2` where the authors count S-X² (they cross out cells with inflated level).
  - `RISE` is below `G2` in 2 of the 8 normal-θ cells that the authors count (3PL items, 60 items: .369 against .489 at N = 500, .612 against .636 at N = 2,000). The text says RISE had more power than the valid values of G² (p. 11).
- **Why the level holds under skew:** the paper gives no explanation for `RISE`. It says that the failure of S-X² may come from its assumption about the distribution (p. 15).
  - (inference) RISE compares two curves from the same smoothed data and needs no item parameters estimated under a normal prior. The paper does not test this, and without the ability values used for smoothing it cannot be checked.
- **Real data:** 42 items, N = 10,000: RISE flags 7, S-X² 8, G² 40 (Table 7, p. 13); replacing them hardly changes the score distribution (Table 8, p. 14).
- **Recommendations:** none for practice beyond calling RISE convincing for the studied conditions; other smoothers, 1PL models and estimation methods are left open (pp. 15–16).
- **Limits:**
  - Long tests only; one share of misfit; 100 replications; a co-author proposed the extensions that are tested.
  - The rows "3PL" and "2PL" do not say whether they come from the test with partial credit or with graded response items, or from both.
  - Cells are crossed out above .07 (p. 11), but four G² cells at .072–.074 are not.
- **For lavDiag:**
  - (inference) The result under skew is the reason to consider RISE, but it rests on 30 and 60 items and on a procedure that is not fully described.
  - (inference) A statistic with sum-score groups and a normal assumption (S-X²) can reject most items that fit if the factor is skewed.
  - (inference) To use RISE we would have to fix the ability values, kernel and bandwidth ourselves, and study them.
- **Checked:** 2027-01-01, every number of Tables 1 to 6 at .05 and the text of pp. 2–15.

#### Monroe (2021)

- **Title:** Testing latent variable distribution fit in IRT using posterior residuals.
- **Question:** Can the average of the persons' posterior distributions, compared with the assumed distribution of θ, show that this distribution is wrong?
- **Statistics:**
  - Posterior residual z(θ): mean over persons of the posterior density at θ minus the assumed density, divided by its standard error (Eq. 20, p. 379). It is a generalized residual (Haberman & Sinharay, 2013); the variance removes the regression on the item score vectors, with the cross-product information matrix (pp. 377–380). Referred to N(0, 1); no quadratic form, no df.
  - z_B: the largest |z(θ)| over 31 points from −3 to 3 with a Bonferroni correction (pp. 380, 383).
  - Compared with the summed-score statistic of Li and Cai (2018; Eq. 10, p. 377), M₂, and `S-X2` (flexMIRT).
- **Design:**
  - Fitted always: unidimensional 2PL with standard normal θ, EM (pp. 382–383). Binary items; no missing data; 500 replications.
  - 10, 20, 40 items; N = 500, 1,000, 2,000 (p. 381).
  - θ: normal; skewed and platykurtic normal mixtures of Woods and Thissen (2006); two normal dimensions with correlation .9, half of the items on each (pp. 381–382). Mixture parameters and skewness are not printed; Fig. 2 shows the skewed one with a narrow peak and a long right tail. Bimodal and heavy-tailed θ are not studied.
  - Wrong items: 3PL data (guessing from Beta(8, 32)) with normal θ (p. 382).
- **Reference:** standard normal for z, chi-square for the others; no simulation, no refit.
- **Criterion for the level** (p. 385): 95% interval for 500 replications .031–.069; Bradley's (1978) liberal limits .025–.075. Tables 2–4 mark rates whose level under the null exceeds these.
- **Results:**
  - Level (Table 2, p. 386): z(θ) .052–.083 (mean over points); z_B .024–.126, liberal at N = 500 with 20 (.086) and 40 items (.126); Li–Cai .030–.072; S-X² (mean over items) .045–.057.
  - Power of z_B (Table 3, p. 387): skewed .996–1.00; platykurtic .058 (10 items, N = 500) to .802 (40 items, N = 2,000); two dimensions .016–.138, the top value with an inflated level.
  - **S-X² of items that follow the 2PL under a skewed θ** (Table 3): 10 items .205, .432, .709 at N = 500, 1,000, 2,000; 20 items .092, .170, .381; 40 items .074, .087, .139.
  - S-X² under platykurtic θ: .053–.078. Under two dimensions: .044–.057.
  - Under skew the fitted curves are off: slope bias −.145 to −.156 with 20 items, and the distance of the fitted from the true curve exceeds that of the null condition (Table 1, p. 384).
  - The author attributes the highest S-X² rates with 10 items to the summed-score probabilities being most affected there (pp. 388–389), and knows of no earlier study of S-X² under a wrong θ distribution (p. 388).
  - **Wrong item curves** (3PL data, Table 4, p. 390): z_B .298 (10 items, N = 500) to 1.00; z(θ) .339–.872; S-X² .065–.196.
- **Author's advice** (pp. 394–395): a non-significant z_B gives no ground to call the distribution or the item models poor; a significant one can come from either. Revision should follow theory, convenience and parsimony: a more flexible distribution if subpopulations are known, a 3PL if guessing is believed. No correction of item tests is proposed. Refitting with such a model is not studied.
- **Limits:**
  - The author tests their own statistic.
  - S-X² rates are means over items, so the worst items are not shown.
  - Only binary 2PL, at least 10 items, one skewed shape of unstated skewness.
  - The text on p. 388 gives .13 (M₂) and .41 (S-X²) for 20 items, N = 2,000; Table 3 has .124 and .381.
- **For lavDiag:**
  - (inference) With a skewed factor and short scales, a flag by S-X² need not mean that the item's curve family is wrong. The risk grows with N and falls with the number of items.
  - (inference) Summed over bins of the factor, the posterior residuals can serve as a first test that decides whether the test of an item may assume a normal factor. This is the variant `checked` in [item-fit-robustness](../simulations/item-fit-robustness/README.md).
  - (inference) Tests of single items in short scales need a check of the factor distribution beside them, or a reference that does not assume a normal factor.
  - (inference) The test of the distribution also reacts to wrong item curves, so neither test alone says which part of the model is wrong.
  - (inference) With fewer than 10 items the paper gives no evidence.
- **Checked:** 2027-01-01, every number of Tables 2 to 4 that is used here and the text of pp. 376–395.

#### Li & Cai (2018)

- **Title:** Summed score likelihood–based indices for testing latent variable distribution fit in item response theory.
- **What we need:** a test of the normal distribution of the factor from the sum scores.
  - Statistic: N Σ_s (p_s − π_s)² / π_s over the S sum scores, p observed and π model-implied proportions (Eq. 23, p. 866). It is not asymptotically chi-square (p. 868). It is referred to chi-square with S − 1 − 2 df, as it is or rescaled by its expected value, which needs the Jacobian and the information matrix of the item parameters (Eqs. 25–26, p. 868).
  - Level at .05: rescaled .04–.06, unscaled .03–.06, M₂ .03–.08 (Tables 2–3, pp. 871–872).
  - Power against the mixture, rescaled. 2PL: 12 items .14–.19 (N = 500) and .34–.51 (N = 1,500); 24 items .68–.73 (N = 1,500). Graded model: .13–.21, .37–.58, .57–.67 (Tables 4–5, pp. 874–875). M₂: .03–.10.
  - Second dimension: .03–.09, while M₂ reaches .60–1.00 (Tables 6–7, pp. 876–877).
  - Wrong item curves: not studied. The claim of insensitivity to other misfit rests on multidimensionality only (abstract, p. 873).
  - Remedy: the intro advises this cheap test before more expensive density estimation (p. 860). In the example (12 five-category items, N = 2,717) the normal model is rejected (208.5; rescaled 179.3; df = 46); with an empirical histogram the values are 51.2 and 49.4, p > .1 (p. 873).
- **Design:** 2PL and graded model; 12, 24 items; N = 500, 1,000, 1,500; three sets of item parameters; θ normal, a 1:4 mixture of N(1, SD 0.4) and N(0, SD 1), or two dimensions with r = .9; EM; 1,000 attempted replications (Table 1, p. 869; pp. 869–870). The tables show selected cells only (12 items at N = 500 and 1,500, 24 items at N = 1,500).
- **Limits:** one non-normal shape and one kind of other misfit, with r = .9 close to one dimension; ML only; the authors test their own statistic. They name the approximate reference, the few conditions and ML only as limits (p. 879).
- **For lavDiag:**
  - (inference) With 12 items and N = 500 the test misses the mixture in 79% of datasets or more. A non-significant result does not show that the factor is normal, least of all with 3–12 items.
  - (inference) A rejection alone does not say that the distribution is at fault, because wrong curves were not tried. The sum score needs complete responses and one factor.
- **Checked:** 2027-01-01, Tables 4 to 6 and the text of p. 873.

#### Smits, Öğreden, Garnier-Villarreal, Terwee & Chalmers (2020)

- **Title:** A study of alternative approaches to non-normal latent trait distributions in item response theory models used for health outcome measurement.
- **What we need:** what a wrong normal assumption does to ordinal items, and what repairs it.
  - Compared with the normal graded response model: only a zero-inflation mixture (ZIM-GRM: a normal θ plus a point mass at −100, Eq. 3) for zero inflation, and a Davidian curve (DC-GRM: squared polynomial times the normal, t = 2–5 chosen by HQC, Eq. 4) for skewness (p. 1033). Empirical histogram, transformations and general mixtures are not compared.
  - Zero inflation, N = 500: the normal model overestimates a by 0.54–0.98 (10% zeros) and 1.29–2.32 (25%) for 5–50 items; b1 by 0.75–1.01 and 1.33–1.62; b4 is too low, −0.23 to −0.44. N = 1,000 is alike. The bias grows with the number of items. ZIM-GRM: |bias| at most 0.05 (Tables 1–2, p. 1044). Trait scores at the low end are too high by up to 2.00 (Table 3, p. 1045).
  - Skewness 0.50 and 0.75: normal model |bias| at most 0.04 in every a and b. DC-GRM is mostly alike and worse for b4 with 25–50 items; its b4 bias reaches 0.08 (N = 500, 50 items, skewness 0.75) (Tables 6–7, pp. 1046–1047).
  - Authors: the skew result may follow from their Fleishman data with zero kurtosis; earlier studies with kurtotic mixtures found bias. HQC may let the curve overfit (p. 1039). For item banks, consider subpopulations and ZIM-GRM (p. 1040).
  - Software: mirt 1.29 (Davidian curves, added by the authors), Mplus 7.4 for ZIM-GRM (p. 1035).
- **Design:** N = 500, 1,000; 5, 25, 50 items; 5 categories; one factor; zeros 0, 10, 25% or skewness 0, 0.50, 0.75; a from U(0.75, 1.33); MML; 100 replications (pp. 1033–1034).
- **Limits:** no item curves and no fit test are studied. The zero-inflation repair is fitted with exactly the generating model (p. 1039). The text calls b4 "overestimated" (p. 1036); Table 1 and p. 1038 show underestimation.
- **For lavDiag:**
  - (inference) Moderate skew without excess kurtosis barely moves graded-response parameters; this says nothing on the level of item tests, or on WLSMV.
  - (inference) Many all-lowest answer patterns distort slopes and thresholds strongly, also with 5 items. Worth a remark to users with symptom scales.
- **Checked:** 2027-01-01, Table 1 and the statements that the review uses.

#### Wall, Guo & Amemiya (2012)

- **Title:** Mixture factor analysis for approximating a nonnormally distributed continuous latent factor with continuous and dichotomous observed variables.
- **What we need:** what a wrongly assumed normal factor does, and whether a mixture repairs it.
  - Model: the factor is a mixture of K normals; loadings, intercepts and the logit of the binary outcome are the same in all components (Eqs. 1–3; pp. 283–285). ML by EM in Mplus 6.11, 15 quadrature points, robust standard errors (pp. 287–288), 100 random starts (p. 291).
  - Continuous loading: the normal model shows no bias, even with strong skew. The mixture gives a smaller RMSE under skew (Table 2, p. 293).
  - Slope γ of the binary item (true 1), normal model: bias −0.22 to −0.24 under the Beta factor at all N, coverage falling from .79 to .39; −0.06 to −0.07 under χ²(1) at N ≥ 200. Four components at N = 1,000: 0.02 and 0.00, coverage .94 and .97 (Table 2).
  - Cost: Beta factor, RMSE of γ for K = 4 against K = 1: 1.18/0.48 (N = 100), 0.72/0.34 (200), 0.34/0.27 (500), 0.20/0.27 (1,000) (Table 2). So at N = 500 the mixture is still worse, against the wording "500 or greater" (pp. 299, 308).
  - Testing γ = 0 stays sound under the normal model: Type I .047, power .89 at γ = 0.25 (four components .93), N = 1,000 (Table 4, p. 300).
  - Authors: choose K by BIC, at most 4; useful from N = 500 (pp. 308–309). Four components failed to converge in 10–16% of datasets at N = 100 (Table 5, p. 301).
- **Design:** one factor, three continuous indicators and one binary outcome; factor standardized Beta(.1, 30) (skew 6, kurtosis 52), χ²(1) (2.8, 12) or normal; N = 100–1,000; 200 converged datasets, non-converged ones replaced (pp. 289–291, 301).
- **Limits:** one binary variable only; nothing is reported on its threshold; no ordinal items, no WLSMV, one factor, no fit test. The skew is extreme. With more dichotomous items the authors expect mixtures to be harder to identify (p. 310, not studied).
- **For lavDiag:**
  - (inference) A mixture is no ready reference with an estimated distribution for `item_fit()`: it needs large N, many starts and ML.
  - (inference) Linear loadings of continuous items stay unbiased, but that does not show that an item test which uses the factor distribution keeps its level.
- **Checked:** 2027-01-01, the rows of Table 2 that are quoted.

#### Woods & Thissen (2006)

- **Title:** Item response theory with estimation of the latent population distribution using spline-based densities.
- **What we need:** the distributions, and what a wrongly assumed normal factor does to a 2PL.
  - Distributions (p. 288), each a mixture of two normals, printed with mean 0 and SD 1. Skewed: μ = −0.253, 2.192; σ = 0.609, 1.045; proportions .897, .103; printed skew 1.57, kurtosis 6.52 (3 = normal). Platykurtic: μ = −0.695, 0.695; σ = 0.718, 0.720; proportions .5, .5; skew 0, kurtosis 2.53.
  - Own calculation with σ as SD: skewed mean −0.0012, SD 0.9987, skew 1.567, kurtosis 6.531; platykurtic SD 1.0000, skew 0.003, kurtosis 2.533. σ as variance does not reproduce the moments. Rescaling of the draws is not described.
  - Density (Eqs. 5–8, p. 285): g ∝ exp(∫ B-spline); equally spaced breaks 2–6, order (degree + 1) up to 6; coefficients m = degree + 1 + breaks − 2. Order 2 with 2 breaks is the normal curve. A diffuse normal prior centred on the normal curve, SD 75 to 500, keeps estimation from failing (pp. 286–287). Mean 0 and SD 1 by standardizing the expected counts in each E step (p. 287).
  - Choice among curves: likelihood ratio test against the normal curve, or BIC (p. 288). "RMSE-best" and "KS-best" use the true density.
  - Test of the shape: normality rejected by LR / BIC in 9.5% / 1.2% (normal), 56.7% / 12.5% (platykurtic), 100% / 100% (skewed) of replications; nominal .05 (Table 1, p. 290). n = 1,000, 25 items.
  - Normal model, skewed factor (Table 2, p. 293): bias of a −.24, −.19, −.14 for large, medium, small a (LR-best .02, .01, .00); bias of b −.32 for b ≤ −1, .05 central, .02 for b ≥ 1 (LR-best −.00, .00, .03). RMSE for b ≤ −1: .38 against .15. BIC-best is worse than normal for a (bias .27, .21, .16).
  - EAP scores, skewed (Table 3, p. 294), normal against LR-best: bias −.39 against −.09 (θ ≥ 1), .05 against −.01 (central), −.01 against .23 (θ ≤ −1); RMSE .72/.60, .33/.27, .36/.39.
  - Platykurtic: item estimates virtually the same from all models (p. 291); bias of the normal model for a .02–.05, for b .00 (Table 2).
  - Wrong curve or wrong distribution: a normal density with non-logistic curves and a non-normal density with logistic curves can fit equally well; which to estimate depends on purpose (p. 281, stated without proof).
- **Design:** 10 or 25 binary items, n = 500 or 1,000, three shapes, 1,000 replications; a ~ N(1.7, SD .3), b ~ N(0, 1) cut at ±2, drawn anew each time (pp. 288–289); only n = 1,000, k = 25 printed, others called similar. Thresholds are the b of the 2PL; no graded items.
- **Limits:**
  - No minimum number of items or persons; recovery tends to improve with both (p. 291). No standard errors; one dimension only (p. 298); choosing a curve is hard (pp. 297–298). Thresholds of graded items not studied (p. 297).
  - LR-selected curves reject a true normal density too often (9.5%).
  - Example (13 items, n = 5,913; pp. 294–295): the LR-best curve has skew −0.63, the BIC-best 1.04.
  - Errors: Table 3 gives n = 1,036,000 for RC_LR, above the 1,000 × 1,000 scores; the left numbers of Figure 3 are twice the differences of log likelihoods that the caption names.
- **For lavDiag:**
  - (inference) The skewed mixture can be used as printed in our simulation (skew about 1.57, stronger than our skewness 1).
  - (inference) Skew biases slopes and low thresholds under ML with a normal factor, so curves can look wrong in all items although the curves are logistic. This says nothing about the level of an item test.
- **Checked:** 2027-01-01, Tables 1 to 3, the constants of the mixtures (p. 288, moments recomputed) and the text of pp. 285–298.

#### Ma & Genton (2010)

- **Title:** Explicit estimating equations for semiparametric generalized linear latent variable models.
- **What we need:** how a statistic can be made independent of the distribution of the factor, without estimating this distribution.
  - Model: continuous (normal) and binary (logistic) items, one or several latent variables with any density (Eq. 1, p. 476).
  - The scores for an unknown density are the expectations E{h(Z)|X} of all functions h of the latent variable Z, given the answers X. A
    statistic g(X) is free of the density if E{g(X)|Z} = 0 at every value of Z (p. 480; derivation in Appendix A.3, pp. 493–494).
  - To get such a statistic, they subtract E*{a(Z)|X} from the score, with the function a that solves
    E{S*(X)|Z} = E[E*{a(Z)|X}|Z] (Eq. 3, p. 480). The asterisk means: calculated with an assumed density, for example the normal one. The result has
    mean 0 even if this density is wrong, because the condition holds at every value of Z (p. 481).
  - Solving Eq. 3 is not easy and sometimes unstable, they say with reference to Tsiatis & Ma (2004) (p. 481). In their models there is a
    sufficient and complete statistic W for Z (Theorem 1, pp. 481–482), and the part to subtract is simply E(S*|W) (p. 483). In other models the
    way over Eq. 3 is still valid (p. 492).
  - Simulation: three continuous and two binary items, n = 500, 1,000 datasets (pp. 488–489). ML with a normal factor is right for the continuous
    items whatever the density is, but biased for the binary ones: with a gamma density their slopes are 1.11 and 1.43 instead of 1.4 and 2,
    and the 95% intervals of their parameters cover in .598 to .815 of the datasets. With a mixture and a t distribution it is .749 to .867. The
    intervals of the new estimator cover in .937 to .969 with all four densities (Tables 2 and 3). With a normal factor both are almost equally precise.
- **Limits:** no ordinal items with more than two categories, no probit curves. A test of fit is not proposed; the authors call it important and very
  challenging (p. 488). They study their own estimator.
- **For lavDiag:**
  - (inference) The same subtraction makes the residuals of an item independent of the distribution of its factor. This is the variant `free` in
    [item-fit-robustness](../simulations/item-fit-robustness/README.md). For continuous items the Bartlett score is the sufficient statistic. For probit
    curves there is none, so Eq. 3 is solved numerically.
  - (inference) The estimates of WLSMV rest on a normal factor as those of ML do here, so the parameters of ordinal items need a correction, too.
- **Checked:** 2027-01-02, the text of pp. 475–494 with Eq. 3, Theorem 1 and Appendix A.3, and Tables 2 and 3.

### Several items with misfit

#### Orlando & Thissen (2003)

- **Title:** Further investigation of the performance of S − X²: an item fit index for use with dichotomous item response theory models.
- **Question:** Does S-X² find one item with a non-logistic curve in an otherwise well-fitting test, at several N and test lengths?
- **Statistics:** `S-X2` and `Q1` (Pearson forms), computed as in Orlando & Thissen (2000) (p. 293). S-G² is dropped because of its inflated level (p. 290). Page 297 describes Q1 with 10 equally spaced θ bins, and a minimum expected count of 0.1 for S-X²; the 2000 paper has groups of equal size and a minimum of 1.
- **Design:**
  - Fitted: 3PL, MULTILOG (p. 293). One factor, binary items. The distribution of θ in the data is not stated; a normal θ was used to choose the bad items' parameters (p. 293).
  - 10, 40, 80 items; N = 500, 1,000, 2,000; 100 replications in each of 27 cells; one bad item per test, the others 3PL (p. 293).
  - Bad item 1, not monotone (Eq. 1, p. 291): T = c / [1 + exp(1.7a(θ − (b − d)))] + 1 / [1 + exp(−1.7a(θ − b))]; a = 2.5, b = 1, c = .25, d = 1.5. The curve starts at .25, dips to near zero around θ = 0 and then rises to 1 (Fig. 1, p. 292).
  - Bad item 2, upper asymptote (Eq. 2): T = c + (1 − c) d / [1 + exp(−1.7a(θ − b))]; a = 2, b = .5, c = 0, d = .7. An S-curve that levels off at .7.
  - Bad item 3, plateau (Eq. 3): T = c + x / [1 + exp(−1.7a(θ − b))] + y / [1 + exp(−1.7a(θ − (b + d)))]; a = 3.5, b = −1, c = 0, d = 3, x = .55, y = .45. Two steps with a flat part at .55 in the middle (Fig. 1).
  - The parameters were made stronger after a trial run in which neither index found the first versions much above chance (pp. 291, 293).
- **Reference:** none in the results. ROC curves plot the hit rate (bad item) against the false-alarm rate (good items) over all cutoffs, shown from 0 to .1 (p. 293). Whether the chi-square p-value keeps its level is not reported.
- **Results (ROC curves only, Figs. 2–4, pp. 294–296; no level or power at .05, so the CSV is empty):**
  - Dip (p. 294): S-X² improves with N and length; marginal at N = 500, reasonable at 1,000, favourable at 2,000. Q1 does poorly with 10 items and well with 80.
  - Upper asymptote (pp. 294–295): with 10 items S-X² is marginal and erratic. With 40 and 80 items marginal at N = 500 and favourable above.
  - Plateau (p. 295): S-X² is not acceptable with 10 items at any N, nor with N = 500 at any length; with 40 and 80 items marginal at N = 1,000 and favourable at 2,000.
  - Q1 has the advantage with 80 items at N = 500 (all bad items) and at N = 1,000 (items 1 and 3) (p. 297). The authors explain it by more exact θ estimates than sum scores and by the heavier merging of S-X² (p. 297, as a likely cause).
  - Largest index/df in the test is the bad item (Table 1, p. 297), at N = 500 / 1,000 / 2,000: S-X² 10 items 56 / 66 / 66%, 40 items 25 / 58 / 90%, 80 items 19 / 59 / 94%. Q1: 8 / 9 / 12, 8 / 16 / 33, 29 / 47 / 61%. Q1 is higher in only 1 of 9 cells (80 items, N = 500).
- **Removing items (p. 296):** each item affects the fit of all others, most in short tests. The authors suggest that test refinement could remove the worst item, calibrate again and test again, and give Table 1 as a measure of how useful this would be. They did not run such a procedure.
- **Conclusion of the authors:** routine use of S-X² can be recommended in many circumstances, above all for shorter tests; at N ≥ 1,000 it is about as good as Q1 even with long tests (p. 298).
- **Limits:**
  - The authors test their own statistic.
  - One shape per kind of misfit, one bad item, no 20-item test (pp. 297–298).
  - Rates of the good items are not reported apart from the ROC axis, although the design text names them as a sign of the damage done by the bad item (p. 293).
  - A ROC curve compares ranking, not the test at .05 that a user applies.
  - Table 1 gives no split by bad item; it apparently averages over the three (inference).
- **For lavDiag:**
  - (inference) With 10 items and any N, the worst S-X²/df is the bad item in only about 56–66% of tests, so one-at-a-time removal can drop a good item.
  - (inference) A middle plateau is nearly invisible to sum-score grouping in short tests.
  - (inference) The paper gives no evidence on the level of any test and should not enter the table of numbers.
- **Checked:** 2027-01-01, every number of Table 1, the curves of the bad items (pp. 291–293) and the text of pp. 291–298.

#### Johansson (2025)

- **Title:** Detecting item misfit in Rasch models (preprint).
- **What we need:** detection of misfitting items with simulated cut-offs, several misfitting items, advice for practice.
  - Statistics: conditional `infit` and `outfit` (Eqs. 2–4, p. 4) with cut-offs from a parametric bootstrap; item-restscore gamma with Benjamini–Hochberg p < .05, no simulation (pp. 12–13); a bootstrap of item-restscore and Andersen's global LR test.
  - The model is fitted again to every simulated dataset (conditional ML; persons drawn from their weighted likelihood estimates; pp. 3–4). Cut-offs are the range of the simulated values after trimming at the .001 and .999 quantiles (p. 5). Trimming at .005/.995 finds more and flags more (p. 16).
  - One misfitting item of 20, infit with 100 draws, N = 150/250/500/1,000: 80/97/100/100% on target, 45/71/96/100% at −2 logits (Tables 5–7). Item-restscore: 66/95/100/100% and 33/62/98/100% (Tables 14–16). Outfit is much worse (p. 12).
  - Fitting items next to it, infit 100 draws: at most 3.8% up to N = 250, 8.2% at N = 500, 16% at N = 1,000 (Tables 5–7). More draws give fewer flags and less detection (pp. 7, 12).
  - Three misfitting items of 20: detection falls (N = 150, infit: 59, 52 and 19% for the items at 0, −1 and −2 logits; each alone: 80, 78 and 45%) and fitting items are flagged up to 8.6% (N = 500), 19% (1,000) and 48% (2,000), here with 200 draws from N = 500 (p. 14); item-restscore 9.8, 24 and 61% (Tables 18, 20). The false flags of item-restscore indicate overfit, with two exceptions (pp. 18–19).
  - 10 items, one misfitting, N = 150/250/500/1,000: infit 65/90/99.5/100%, item-restscore 49/84/99.8/100% (Fig. 20, p. 27). 40 items detect more (Fig. 21, p. 28).
  - Advice: remove one item at a time, the most underfitting first, and analyse again; several at once if residual analyses show a clear cluster (p. 31). N < 500: infit with 100 draws; near 500: item-restscore; above 500: its bootstrap (p. 32).
- **Design:** dichotomous Rasch items, locations in (−2, 2), θ normal with SD 1.5; misfitting items load on a second dimension (correlation .15); 200 to 1,000 replications by study (pp. 3, 5, 13, 23, 28).
- **Limits:** preprint. No condition without a misfitting item, so no level as such. Detection is not compared at equal false-flag rates. Stepwise removal is advised but not simulated. The bootstrapped item-restscore gives shares of resamples without a decision rule; for fitting items the 95th percentile reaches 59% (Table 3, p. 21). p. 30 says the LR test beats infit at −2 logits; with 100 draws infit is higher at N = 150 and 250 (45 and 71% against 36 and 67%; Fig. 22, Table 7). Polytomous items not simulated (p. 32).
- **For lavDiag:** (inference) Tell users that one misfitting item can make others be flagged, more so with large N, and that items are best handled one at a time with a refit. Range-of-draws cut-offs tie the level to the number of draws; a p-value avoids this. The conditional statistics need the Rasch sum score and do not carry over to our models.
- **Checked:** 2027-01-01, the text of pp. 14 and 30–32. The numbers of the other tables were not read again.

### Several factors and missing data

#### Zhang & Stone (2008)

- **Title:** Evaluating item fit for multidimensional item response models.
- **Question:** Can S-X² of Orlando and Thissen (2000) test single items of a two-dimensional IRT model, with level and power, in two kinds of structure (p. 183)?
- **Statistics:** `S-X2`, carried over to two factors (pp. 184–185):
  - Persons are grouped by the total score of all items, not by a score per factor. Expected proportions integrate the item curve and the score likelihood without the item over a bivariate normal density (Eq. 6), by rectangular quadrature; the recursion of Thissen et al. (1995) gives the likelihoods.
  - Σ_k N_k (O − E)² / (E(1 − E)) (Eq. 7); df = K − m, K the number of score categories, m = 3 item parameters. No collapsing of sparse scores is described.
- **Design:**
  - Data: compensatory two-dimensional 2PL with constant 1.7 (Eq. 1). First discrimination U(.4, 2); angle U(0°, 20°) for approximate simple structure, U(20°, 45°) for complex structure; d and θ normal (pp. 185–186).
  - 20 and 40 binary items; N = 500, 1,000, 4,000; correlation 0, .3, .6, .9; 100 replications per condition (pp. 185–186).
  - Estimator: NOHARM, unweighted least squares on a polynomial approximation of the normal ogive (p. 188). The paper does not say whether the analysis was exploratory or confirmatory, or whether the correlation was estimated.
  - Misfit, one item per test (p. 186): a dip (non-monotone surface, Eq. 8, a = 1, .4, d = −1, c = .25, e = 3), or a guessing parameter of .25 that the 2PL ignores.
- **Reference:** chi-square; no simulation, no refit. For power in the complex structure, cut-offs come from a ROC analysis of fitting against misfitting items at a false-positive rate of .05 (pp. 189–190).
- **Results:** rates at .05.
  - Level, simple structure (Table 1, p. 189): .05–.14, mean .071; one cell above .10 (.14: 20 items, N = 4,000, correlation .9), otherwise at most .09. At N = 500 it is .05–.07.
  - Level, complex structure (Table 2, p. 190): .05–.43, mean .144; above .10 in 12 of 24 cells. It rises with the correlation (mean .068, .087, .157, .263 for 0, .3, .6, .9) and, at high correlation, with N. At N = 500 it is .06–.20. The authors give no reason; they say the chi-square approximation would have to be adjusted or redefined (p. 189).
  - Dip, simple structure (Table 3, p. 191): .31–.80 at N = 500, .70–.99 at 1,000, 1.00 at 4,000; lowest at correlation 0 (mean .68 against .84–.91 for .3–.9, over all N).
  - Dip, complex structure (Table 4, p. 191; ROC cut-offs): .37–.65, .74–.93, .98–1.00.
  - Guessing, simple structure (Table 5, p. 192): .08–.30, .14–.30, .39–.80.
  - Guessing, complex structure (Table 6, p. 193; ROC cut-offs): .28–.42, .30–.61, .45–.78.
  - Items that follow the model next to the misfitting one, simple structure only: dip .05–.08 at N = 500 and up to .19 at N = 4,000 with 20 items (40 items: .05–.07); guessing .05–.07 at N = 500 and up to .22 with 20 items (40 items: .05–.08) (Tables 3 and 5).
- **Authors' conclusions:** the chi-square reference is suitable for approximate simple structure and too liberal for complex structure; identify the structure first; one possibility is a Monte Carlo reference as in Stone (2003) (pp. 192–193). Power is similar to the unidimensional case, and much higher for non-monotonicity than for guessing (p. 193). The misfitting item disturbs the others when the test is short and N large (p. 193).
- **Limits:**
  - The authors name: two dimensions only, two kinds of misfit, normal traits (pp. 193–194).
  - One misfitting item; no item assigned to a wrong factor; test length of 20 or more.
  - Power of Tables 4 and 6 uses cut-offs that need to know which items misfit, so it is not available to a user and not comparable with Tables 3 and 5.
  - Eq. 8 as printed cannot be right: with the signs shown, the two logistic terms add up to 1.25 at high θ, unlike the surface in Figure 1 (inference).
  - The note of Table 1 says two cells are outside the 95% interval (.01–.09 at .05); they are the .14 and the .22 at .10. A value of .04 at .01 is also outside the stated 0–.03.
  - The text calls power at N = 500 .31–.80 (p. 190); that is Table 3 only.
- **For lavDiag:**
  - (inference) Grouping by the total score across factors keeps the level in this study when items load mainly on one factor, which is the usual CFA case. It is not evidence for a sum score per factor.
  - (inference) The inflation with cross-loadings grows with N, so it is hardly sparse cells. A difference between the fitted and the generating model (NOHARM, unknown specification) may cause it; the paper does not let us decide.
  - (inference) A simulated reference with refit is the natural remedy; the paper only suggests it.
- **Checked:** 2027-01-01, every number of Tables 1 to 6 and the text of pp. 183–194.

#### Zhang, Wang & Tao (2018)

- **Title:** Assessing item-level fit for higher order item response theory models.
- **Question:** Do Q1, G², S-X² and S-G² find misfitting items in a model with a second-order factor, whether the misfit lies in the item curve or in the factor structure (p. 646)?
- **Statistics:** for binary items.
  - `Q1`, `G2`: 10 equal groups by estimated overall ability (Eqs. 3–4, p. 647); df = 10 − m, m the item parameters plus 1 for the second-order loading.
  - `S-X2`, `S-G2`: persons grouped by the number correct on the whole test, not per domain; expected proportions integrate over the domain factors and the overall factor (Eq. 5, p. 647), with Cai's (2015) version 2.0 of the Lord–Wingersky recursion (p. 648). Sums over scores 1 to I − 1; df = I − m − 1 (Eqs. 8–9, p. 649). No collapsing is described.
- **Design:**
  - Data: 1PL, 2PL or 3PL items, each on one domain; domain factor = λ × overall factor + residual, λ = √ρ, ρ = .5, .7, .9; all normal (pp. 646, 650). a ~ logN(0, .5), b ~ N(0, 1), c ~ Beta(8, 32).
  - Test structure (items/domains): 40/4, 40/2, 20/2; N = 1,000 and 2,000; 100 replications (pp. 649–650).
  - Estimator: MCMC, 10,000 iterations, half burn-in (p. 649). Priors and program are not given.
  - Study 1: 10, 20 or 40% of the items in each domain follow a more complex model than the fitted one (3PL/2PL, 3PL/1PL, 2PL/1PL).
  - Study 2 (N = 1,000, 40/4): the misfitting items have a bifactor structure; also all data from a bifactor or a correlated-factors model (pp. 652–655).
- **Reference:** chi-square; no simulation, no refit.
- **Results:** rates at .05. Q1 and G² had much larger false positive rates and are only in a supplement (p. 650).
  - Level, fitted model true (Table 2, p. 651): S-X² .080–.166 (mean .111), above .075 in all 54 cells and above .10 in 31. S-G² .036–.151 (mean .071). S-G² with 3PL: .077–.151; with 1PL or 2PL: .036–.052 for 40 items and .054–.101 for 20 items.
  - Items that follow the model next to misfit (Table 3, p. 652): S-X² .041–.263 (mean .094), S-G² .029–.386 (mean .074). S-G² rises with 40% of 3PL items under a fitted 1PL (mean .180).
  - Power (Table 4, p. 653), S-X² then S-G²:
    - 3PL data, 2PL fitted: .127–.403; .082–.370.
    - 3PL data, 1PL fitted: .446–.848; .379–.845.
    - 2PL data, 1PL fitted: .291–.693; .283–.686.
  - S-X² is above S-G² in 119 of 162 cells (3 ties), hardly at all for 2PL/1PL (mean difference −.004). Power rises with N and with ρ (.9 above .5 in 107 of 108 pairs), falls with the share of misfitting items for the two 3PL cases and does not change with it for 2PL/1PL. By structure the mean for S-X² is .52 (20/2), .49 (40/2), .44 (40/4).
  - Bifactor items among the others (Table 6, p. 655): S-X² finds them in .070–.143 with .085–.123 on the fitting items; S-G² .030–.160 with .040–.058.
  - All data from another structure (p. 656, text): bifactor .285 (S-X²), .257 (S-G²); correlated factors .147, .098.
- **Authors' conclusions:** S-G² is recommended for higher-order models because of the lower false positive rate and adequate power; both statistics are poor for guessing and for a wrong factor structure, good for unequal discriminations (p. 656).
- **Limits:**
  - No explanation or control of the S-X² inflation, which is present with the true model. It may come from the MCMC estimates (inference).
  - The text contradicts the tables: it says lower correlation and a higher share of misfit raise power (p. 651; Table 4 shows the opposite for correlation and no rise for share), and that 40/2 has the largest power (the mean is largest for 20/2). For Table 6 it says S-X² mostly has lower power than S-G² (p. 655), but it is higher in 7 of 9 cells, and gives its range as .083–.143.
  - The second panel of Table 3 is labelled 40/4 and should be 40/2 (inference from Table 4).
  - Correlated factors with all correlations .5 (p. 655) are the same as a second-order model with equal loadings √.5, so .147 and .098 look like levels, not power (inference). The authors call the low rate expected (p. 656).
  - Normal factors, binary items, at least 10 items per domain, N from 1,000. Bold marks in Tables 2–4 mark extremes, not rejection of the level.
- **For lavDiag:**
  - (inference) Our limits exclude S-X² here (level above .10 in many cells with the true model) and S-G² with 3PL or with 20 items. This differs from other S-X² studies and should not be read as a property of the second-order structure without a check.
  - (inference) A wrong factor structure of single items is practically invisible to total-score statistics.
  - (inference) Nothing here is for ordinal items, ML/WLSMV, or fewer than 10 items per factor.
- **Checked:** 2027-01-01, every number of Tables 2 and 6, 144 of the 648 numbers of Tables 3 and 4, and the text of pp. 645–656.

#### Su, Wang & Weiss (2021)

- **Title:** Performance of the S-χ² statistic for the multidimensional graded response model.
- **Question:** What are the level and power of S-X² for ordinal items on several correlated factors, when all items misfit or only a few (pp. 499–500)?
- **Statistics:** `S-X2`, generalized to polytomous items, computed by flexMIRT (pp. 498–499):
  - Persons are grouped by the summed score of all items; observed and expected proportions of each category in each score group (Eq. 5). Expected values integrate over the factors (Eq. 6), with Cai's (2015b) recursion for simple structure (Eq. 7).
  - Score groups are collapsed when an expected frequency is below 1 (p. 499). df is printed as S − K_j − q_j (S top test score, K_j top item score, q_j free item parameters, p. 498).
  - Eq. 5 is printed with E(1 − E) in the denominator and summed over all categories, unlike the Pearson form of Kang & Chen (2011). That and the df may be misprints (inference).
- **Design:**
  - Fitted: multidimensional graded response model, simple structure, marginal ML by EM, 21 quadrature points (p. 499).
  - Data: 3 factors, 4 categories, D = 1, slopes U(1.1, 2.8), thresholds in −2 to 2; normal factors, correlation .5 or .7 (p. 500). 30, 60, 90 items (10, 20, 30 per factor); N = 500 and 2,000; 100 replications (p. 502). No missing data mentioned.
  - Study 1, all items misfit (pp. 501–502): bifactor data; partial credit data; all slopes fixed to 1 in the fit; categories reordered in three ways.
  - Study 2, 10% of items (pp. 507–509): category slopes multiplied by 1.2, 1.0, 0.8; or categories reordered.
- **Reference:** chi-square; no simulation, no refit.
- **Results:** rates at .05.
  - Level (Table 2, p. 504): N = 500: .10–.11 (30 items), .31–.39 (60), .66–.72 (90). N = 2,000: .06–.07, .08–.12, .13–.14.
  - N = 5,000 and 10,000 (Table 7, p. 515): .05–.09. The authors call the inflation resolved at very large N.
  - Cause: the authors name sparse score groups as the number of score groups grows with test length (pp. 514, 518) and rule out errors of item estimates (bias of slopes 0–.03, thresholds 0; pp. 515).
  - Bifactor data (Table 4, p. 505): .19–.71; higher at N = 500 than at 2,000 for 60 and 90 items, which follows the inflated level.
  - Partial credit data and slopes fixed to 1: detection rises mostly together with false positives (Figures 2–3, pp. 506–507; figures only).
  - Reordered categories: detection high (Figures 4 and 7, pp. 508, 513; figures only).
  - Unequal category slopes: hardly detected (Figure 6, p. 512; figure only). The authors relate this to the small area between the curves, .25–.26 against 1.71–1.76 for reordering (p. 512), and say kind and size of misfit cannot be separated (p. 519).
  - Items that follow the model next to 10% misfit (Tables 5–6, pp. 510–511): the level of Table 2 again. With unequal slopes .06–.73, differing from Table 2 by −.04 to +.02. With reordering .05–.74; differences −.05 to +.02 for (2,1,3,4) and (1,2,4,3), and −.18 to 0 for (3,4,1,2) (our comparison).
  - Separate one-factor models per subscale (Table 8, p. 517; only reordering 3,4,1,2): items that follow the model .04–.11, above .10 in 1 of 36 cells; the misfitting item is found in all replications. Highest with 30 items per subscale at N = 500 (.08–.11).
- **Authors' recommendations:** with model-level misfit use model fit indices; for single items, ignore the correlations, fit a graded response model per subscale and use S-X² at a conservative level; or take N = 5,000 or 10,000 (p. 518). The usefulness of S-X² for this model is questioned and other statistics should be studied (p. 519). For sparse score groups they propose no other collapsing rule.
- **Limits:**
  - At least 10 items per factor, 30 in the multidimensional test; no short tests in the sense of lavDiag. Normal factors, 4 categories, simple structure.
  - Table 8 tests one gross misfit only, which is found in every case; it says nothing about power for smaller misfit.
  - Text and tables differ: TPR for bifactor data is said to rise with N for 30 and 90 items (p. 505), in Table 4 it falls for 90. The real-data example gives more items significant at .01 than at .05 (p. 499).
- **For lavDiag:**
  - (inference) S-X² with a chi-square reference is not usable when the total score has many levels relative to N: at N = 500 already 30 items with 4 categories give .10–.11.
  - (inference) Testing each factor with its own score (or its own one-factor model) keeps score groups few. Table 8 supports the level only, with 10 or 20 items and N = 500 (.05–.07).
  - (inference) A simulated reference with refit would handle sparse groups; the paper does not study it.
- **Checked:** 2027-01-01, every number of Tables 2 and 4 to 8 and the text of pp. 493–518. The figures were not read again.

#### Li & Rupp (2011)

- **Title:** Performance of the S−χ² statistic for full-information bifactor models.
- **What we need:** does `S-X2` react to a wrong factor structure, and does it keep its level with several factors?
  - Level at .05, averaged over items: .05–.09 for correct simple-structure models with two factors (Table 5) and .06–.10 for correct bifactor models (Table 6, p. 997). At .10 the bifactor values reach .19; three bifactor cells lie outside the authors' interval (Table 6). For the bifactor model the authors see no consistent effect of test length, N or loading pattern (p. 997).
  - One factor fitted to two-factor data: .99–1.00 with uncorrelated factors, .10–.33 with r = .4, .10–.13 with r = .8 (Table 7, p. 998).
  - One factor fitted to bifactor data: .94–1.00 where the group slopes are larger than the general slopes, .11–.17 otherwise (Table 8, p. 998).
  - Two correlated factors fitted to bifactor data: .11–.25 (Table 9, p. 999). Bifactor model fitted to two correlated factors: .12–.19 (Table 10, p. 1000).
  - At r = .4 the longer test rejected less (.24 to .15 at N = 1,000, .33 to .10 at N = 4,000; Table 7).
  - Advice: the average S-X² hardly helps to choose between the two multidimensional models; the authors point to theory about the factors (p. 1004).
- **Design:** 2PL, binary items; 40 or 80 items, 20 or 40 per factor; N = 1,000 and 4,000; normal factors; 100 replications; IRTPRO, marginal ML (pp. 992–996). "Power" is the rejection rate across all items under a wrong structure (p. 992). Reference: chi-square, df = score categories − item parameters (p. 997).
- **Limits:** no short scales, N below 1,000, ordinal items or single misfitting items (the authors name the last, p. 1004). The summary on p. 999 says that misfit is found when the general factor is the more discriminating one; Table 8 and pp. 998 and 1004 say the opposite.
- **For lavDiag:** (inference) A small S-X² rejection rate says nothing about the factor structure: with factors correlated .4 or more, a missing factor passes in most items. Users need the model-level and residual-correlation checks for this. The level results are for the chi-square reference and long tests.
- **Checked:** 2027-01-01, Tables 5 to 8.

#### Zhang & Wang (2022)

- **Title:** Modified item-fit indices for dichotomous IRT models with missing data.
- **Question:** Can S-X² and S-G² be used with missing answers if the sum score is taken from imputed data, and how do they then compare with Q1 and G²?
- **Statistics** (pp. 707–710):
  - `Q1`, `G2`: persons are ranked by their ML estimate of θ and cut into 10 groups; df = 10 − m, m item parameters (Eq. 2, p. 707).
  - `S-X2`, `S-G2`: groups by number-correct score 1 to I − 1 of I items, df = I − 1 − m (Eq. 3, p. 708). The paper does not say how the unmodified S-X² of the simulation treats missing answers.
  - Their M_impute-X² and -G² (`S-X2`, `S-G2` on imputed data): the model is estimated, the missing answers are imputed, persons are grouped by the completed sum score, and observed counts come from the completed data; expected proportions as for S-X² (Eqs. 4–6, pp. 708–709).
  - Imputation (pp. 709–710): person mean (SI); two-way with normal error (TW-E); corrected item mean with normal error (CIMS-E); response function (RF, a Bernoulli draw given the rest score). TW-E and CIMS-E values are rounded to an integer. Scoring every missing answer as wrong is also compared. TW-E, CIMS-E and RF are called multiple imputation, but no number of imputations or pooling rule is given.
  - No statistic from the posterior distribution is compared; Stone's statistics and posterior predictive checks are only mentioned (p. 706).
- **Design:**
  - Fitted: 1PL, 2PL or 3PL, EM in the R package mirt; one factor; θ from N(0,1); binary items (pp. 710–711).
  - 10 or 40 items; N = 500, 1,000; missing completely at random only, 1%, 10%, 20%; 500 replications.
  - Five scenarios with 10% or 40% misfitting items (Table 1, p. 711): (1) 2PL items among 1PL items; (2) 3PL among 1PL; (3) 3PL among 2PL; (4) upper asymptote from Beta(8,2) among 3PL; (5) non-monotone curve among 3PL (Eqs. 7–8, pp. 710–711). The model of the fitting items is fitted.
- **Reference:** chi-square with the df above; no simulation.
- **Results** (Tables 3–4, pp. 714–715; `M-X²` there is, cell by cell, the imputation method with the smallest false positive rate, and it is not named):
  - Level (items that fit, next to misfitting ones; there is no condition without misfit). Q1, 10 items: .119–.984, above .10 in all 60 cells, already .312–.984 with 1% missing. Q1, 40 items: .046–.373, above .10 in 29 of 60; in scenarios 4 and 5 all above .10.
  - S-X² unmodified, 10 items: mean .066, .108, .164 with 1%, 10%, 20% missing (maximum .325). 40 items: .050–.095 with 1%, .425–.998 with 10%, and 1 in every cell with 20%.
  - M-X², 40 items: .034–.098, no cell above .10, 22 of 60 above .075. 10 items: mean .070, .106, .178 with 1%, 10%, 20%; maximum .269; 31 of 60 above .10.
  - Detection, 10 items: Q1 .242–.888 (not usable, level broken); S-X² .070–.538; M-X² .044–.764. M-X² with 40 items: .143–.659 in scenarios 1–2, .017–.121 in scenarios 4–5.
  - The authors give no reason for the failure of Q1. For S-X² they argue that equal sum scores do not mean the same when different numbers of items were answered (p. 708).
  - Results for G², S-G² and M-G² are in the text only: the modified likelihood-ratio forms mostly have lower false positive and detection rates than the X² forms, and Q1 against G² differs by scenario (pp. 713, 716).
- **Authors' recommendation** (p. 716): TW-E imputation; Q1 and G² also for long tests; with very little missing data any of the indices; for scenarios 4–5 SI is not advised because it detects very little (p. 713).
- **Limits:**
  - The authors test their own indices.
  - M-X² is the best of several methods chosen by the observed false positive rate in each cell, so its level is optimistic and no single method has these rates.
  - The text does not fit the tables in places: "any" index at 1% missing (p. 716), yet Q1 with 10 items is .312–.984; Q1 recommended for long tests, yet .118–.373 in scenarios 4–5; non-monotone and slipping items are said to be detected well (p. 716), yet M-X² with 40 items has .017–.121 there; larger missingness is said to lower the false positive rates of long tests (p. 713), which the unmodified S-X² contradicts.
  - In the cells where S-X² has a false positive rate of 1, Table 4 shows no detection rate (a dash, "null" in its note), unexplained.
  - MCAR only, binary items, normal θ, one factor. The full results are in an online supplement that the PDF lacks.
- **For lavDiag:**
  - (inference) A sum-score statistic must not be computed on raw sum scores of incomplete answers.
  - (inference) Single imputation does not rescue short scales: with 10 items and 10–20% missing the level is broken on average.
  - (inference) A reference simulated with the same pattern of missing answers, pushed through the same steps, would be the way to test this; the paper does not study it.
- **Checked:** 2027-01-01, 212 of the 700 numbers of Tables 3 and 4 and the text of pp. 707–716.

#### Lee & Jung (2026)

- **Title:** Evaluation of residual-based fit statistics for item response theory models in the presence of non-responses.
- **What we need:** what deletion of incomplete answers does to the fit of single items (`S-X2`). The paper has no infit or outfit and no cut-offs; its item statistic is S-X² with a chi-square reference, next to M2 (whole model) and LD X² (item pairs) (pp. 605–607).
  - Only missing at random: three items are lost together by about 15% or 30% of persons, more often those with low scores on the other 18 (pp. 610–611). Both programs delete listwise for S-X² (Table 1, p. 608).
  - Observed proportions of the remaining cases drift from the model: .831, .861 and .902 with 0, 15 and 30% missing, expected .832 (Table 2, p. 609).
  - mirt, correct model: items with missing answers are rejected more often, up to .517 (item 7) and .515 (item 14) with 2 categories, N = 3,000, 30%; .199 and .128 with 3 categories (p. 617, Figs. 2–3). The items without missing answers in the extreme-slope group stay at .053–.084 in that condition (pp. 615–616).
  - flexMIRT, correct model: the reverse. Items with missing answers stay at .042–.075 (pp. 616–617); items without, with extreme slopes, have .154–.608 (2 categories, N = 3,000, 30%; p. 615). The authors suspect different rules for collapsing score groups (p. 617, a guess).
  - 1PL fitted to 2PL data: on the items with missing answers power falls with the missing share in flexMIRT and rises in mirt (p. 617).
  - Advice: interpret these statistics with extreme caution when answers are missing and know what the program deletes (pp. 621–622). Multiple imputation is suggested; it is not tested here (pp. 622–623).
- **Design:** 21 items with 2 or 3 categories, 2PL or graded model; N = 1,000 and 3,000; 1,000 replications; flexMIRT and mirt (pp. 610–611).
- **Limits:** no MCAR; one missingness pattern; no mixed item types (p. 623); the supplement with the tables is not in the PDF, many results are only in small figures.
- **For lavDiag:** (inference) Comparing observed and model-implied values in the cases that answered is biased under MAR unless the reference repeats how missingness depends on the answers. `item_fit()` puts the missing values into the same cells of each simulated dataset, unrelated to the answers (its documentation), so this paper supports warning users about MAR; it does not test our statistics or a simulated reference.
- **Checked:** 2027-01-01, the text of pp. 608–622. The figures were not read again.

### Curved continuous items

#### Bauer (2005)

- **Title:** The role of nonlinear factor-to-indicator relationships in tests of measurement equivalence.
- **What we need:** what a straight line does to a curved continuous item.
  - One quadratic item among five: the two-group linear model without equality constraints reproduces the population means and covariances exactly, so its chi-square cannot react (pp. 309–310; normal factor in each group).
  - The linear loading is λ + 2ωκ and the intercept τ + ω(φ − κ²), with κ and φ the factor mean and variance (Eqs. 6–8, p. 308); the residual variance grows by 2φ²ω² (Eq. A11, p. 316). Groups with different means so differ in loadings, although the curve is the same.
  - Two curved items get a residual covariance of 2φ²ω₁ω₂ (Eq. A12, p. 316), which can call for correlated residuals or an extra factor.
  - Test of equal loadings (4 df): at most about .25 for a mean difference of .25 or for ω = −.025 (read from the figure); .44 (N = 100) and .78 (N = 200 per group) for ω = −.10 and difference 1.0 (Fig. 2 and text, pp. 309–310). The following test of intercepts stays near .05, but the overall test of that model still rejects; freeing the curved item gives good fit (p. 310).
  - Advice (pp. 311–313): scatterplot matrix of the items with loess lines; then regress each suspect item on the linear-looking ones and plot it and its residuals against the prediction, with loess. Then transform the item or fit a nonlinear model.
- **Design:** population: 5 continuous items, loadings 1, residual variance .25, only x5 quadratic; ω = −.025 to −.10 (f² .005 to .080); mean difference .25 to 1.0; N = 100 to 800 per group; analytic power and 500 replications (pp. 308–309).
- **Limits:**
  - No test of curvature and no test of a single item; the plots have no band and were shown on one dataset.
  - Quadratic form, normal factor, reliable items (.80). Spurious curvature under a non-normal factor is only cited (p. 313).
- **For lavDiag:**
  - (inference) The global test cannot replace a test of item curves. A failed test of invariance between groups with different means can be due to one curved item.
  - (inference) A plot of the item against a prediction from the other items is a check of `item_fit_plot()` that does not use the item's own score.
- **Checked:** 2027-01-01, the text of pp. 309–313.

#### Ferrando (2004)

- **Title:** Kernel-smoothing estimation of item characteristic functions for continuous personality items: An empirical comparison with the linear and the continuous-response models.
- **What we need:** curves of single continuous items without a parametric form, against the linear model. Real data only.
  - Curve: Nadaraya–Watson regression of the response (rescaled to 0–1) on the factor (Eq. 1, p. 98), with the error-in-variables kernel of Fan and Truong (1993) (Eqs. 4–5, p. 98). Normal kernel and normal error give a normal kernel with variance c² = 1 − σ²ε/h² (Eq. 9, p. 100), so h must exceed σε.
  - Factor: the ML estimate from 49 separate binary items (2PL, item parameters taken as known; pp. 99, 103). Error variance: its average over −2 to +2, σ²ε = .116 (p. 103). The information must be about constant, so that the error is independent of the factor (p. 99).
  - Bandwidth: chosen by eye, the smallest that gives smooth curves; h = .45 after trials from .35 (pp. 100, 104). No automatic choice is known to the author for this case (p. 100).
  - Linear model: regression on the same estimate, slope times (1 + σ²ε) (Eqs. 11–12, p. 101). Continuous-response model: the same on the logit of the response (Eqs. 13–18, pp. 101–102).
  - Comparison: by eye, with pointwise 90% intervals around the kernel curve (Härdle, 1990; pp. 102, 104), and RISE, the root of the squared difference weighted by the density of the factor (Eq. 19, p. 102). No test, no simultaneous band, no stated limit for "fits".
  - RISE (Table 2, p. 106): linear .029 to .078 (mean .050), continuous-response .020 to .051 (mean .035, smaller for all 10 items). Five items (2, 5, 6, 8, 10) exceed .05 against the linear curve; for the other five the line lies within the band almost everywhere (p. 106).
  - Form: all curves are seen as sigmoid, and items 1, 2, 5 and 8 as better described by a sigmoid; 3, 4, 6, 7, 9 and 10 by a line (p. 106). Item 6 flattens above 0.5; items 8 and 9 have humps that the author does not interpret (p. 106). The largest pointwise deviation is not printed.
  - Ends: intervals are wider there because there are fewer persons; precise enough from −2 to +2 (p. 104). Lines of items 2, 5 and 8 fall below 0 at θ = −2 (own calculation from Table 1, p. 104: −.10, −.16, −.08).
  - Skewed item distributions: not reported or discussed. Short tests: only that h, and so the smoothing, depends on the number of items that estimate the factor (p. 100).
- **Design:** 456 students who also answered the 49 binary items (these: N = 1,162); 10 Neuroticism items selected from the 49, answered on a 110 mm line (pp. 102–103). Reliability not reported. Slopes of the line .09 to .19 (Table 1, p. 104).
- **Limits:**
  - One data set, true curves unknown, no simulation. The author calls the results specific to the data (p. 108).
  - The 10 continuous items are among the 49 that give the score (p. 102), yet errors and continuous responses are assumed independent (p. 99). The overlap is not discussed.
  - Text against text (p. 106): items 6 and 10 are "well described" by a line although their RISE is above .05; item 1 (.040) is counted as sigmoid.
  - How responses of exactly 0 or 1 enter the logit is not said.
- **For lavDiag:**
  - (inference) Not usable as a test as it stands. It would need a reference for RISE or for a largest deviation from data simulated from the fitted linear model and fitted again, an automatic bandwidth, and a replacement for the external score (own scores carry an error that depends on the item).
  - (inference) RISE of .03 to .08 on a 0–1 scale gives an idea of what a mild bend at floor or ceiling looks like in personality items; it is no limit.
- **Checked:** 2027-01-01, every number of Table 2 and the text of pp. 96–108.

#### Molenaar, Dolan & Verhelst (2010)

- **Title:** Testing and modelling non-normality within the one-factor model.
- **What we need:** whether a skewed factor, curved items and uneven residual variance can be told apart (continuous items).
  - Model (Eqs. 2–11, pp. 296–299), marginal ML: log residual variance linear in the factor (β_j1), skew-normal factor (ζ), loading linear in the factor (γ_j1), which is a quadratic factor model. Each is tested against 0 by a likelihood ratio or Wald test; β_j1 and γ_j1 belong to single items.
  - Identification, judged empirically (pp. 300–301): β_j1 can be estimated with γ_j1 or with ζ; γ_j1 for all items together with ζ cannot (ill-conditioned model).
  - Study 2 (Table 3, p. 307): skewed-factor data fitted without skew give γ of .12 to .13 in all five items; data with curved items fitted without curvature give a skewed factor (ζ = 3.65, SD 1.17). Neither shows up as β (means −.02 to .02).
  - Advice (p. 311): loadings that vary in the same direction in all variables may come from a skewed factor; if only some vary, or in opposite directions, the factor distribution is not the cause.
  - Power, likelihood ratio test over all five items, skewness .4 / .5 / .6, N = 300 to 500 (Table 2, p. 305): skew .60–.78, .77–.97, .94–.99; level-dependent loadings (.1 / .2 / .3) .36–.57, .96–1.00, 1.00.
  - N (p. 312): the authors find 300 enough to estimate the skewness; with 200, boundary estimates rose to at most 10%. Only 5 items were simulated; they expect no numerical problem with more.
- **Design:** one factor, 5 continuous items, all with the same effect; N = 300, 400, 500 (study 2: 400); 100 datasets per condition; true model fitted in study 1.
- **Limits:**
  - Power comes from noncentrality parameters, not from rejection counts (pp. 302–303). The per-item rejection counts of Table 2 are Shapiro–Wilk tests at .01, not tests of the model.
  - No level of the model tests, no test of one item alone. One factor only (p. 311). Identification was judged from runs, not proved.
- **For lavDiag:**
  - (inference) With a skewed factor, a linear model with a normal factor can show the same curve in every item. Curves of one shape in all items then say little about single items; one deviating item says more.
- **Checked:** 2027-01-01, Tables 2 and 3 and the text of pp. 300–301 and 311–312.

#### Smits, Timmerman & Stegeman (2016)

- **Title:** Modelling non-normal data: The relationship between the skew-normal factor model and the quadratic factor model.
- **What we need:** whether a skewed factor can be told from quadratic items (continuous items).
  - Not both in one model: this is the empirical finding of Molenaar et al. (2010), which the paper explains analytically (pp. 106, 109, 113).
  - For any skew-normal factor, a quadratic model with a normal factor has the same first three moments of an item's conditional mean (Proposition 1, pp. 116–117). L1 distance of the densities .027, .036, .047 for ζ = 1.81, 2.17, 2.62 (Table 1, p. 109).
  - The reverse needs quadratic terms that are small (about −.17 to .17 with linear loading 1) and equal over items (p. 110; Proposition 2, p. 119). In raw units: proportional to the linear loadings (our reading). Holds for several factors too (p. 111; Appendix D).
  - Skew left out: a quadratic model takes it up. Curvature left out: the linear estimates are biased (p. 114, citing Bauer, 2005). A linear model with normal factor stays consistent under a skewed factor, but may have problems in small samples (pp. 106, 114; cited).
  - Advice (pp. 111–112, 114): skew-normal model where the two cannot be told apart; quadratic model if the quadratic terms are large or differ between items.
  - Example, 8 SCL-90-R subscales, N = 1,842: AIC, BIC, SABIC and DIC prefer the quadratic model (Table 2, p. 112); quadratic loadings .11 to 1.65 (Table 3, p. 113). Divided by the linear ones they are .02 to .34 (own calculation).
- **Limits:**
  - Moments up to the third only. No simulation of estimation, level or power, so nothing on the N or number of items needed to tell the models apart.
  - Page 109 names 1.81, 2.17 and 3.50 as the three shape values; Table 1 and Figure 1 use 2.62.
- **For lavDiag:**
  - (inference) Curvature that has the same sign and the same size relative to the loading in all items of a factor cannot be told from a skewed factor. Curvature that differs between items speaks against skew as the only cause.
- **Checked:** 2027-01-01, the text of pp. 106–111.

#### Yalcin & Amemiya (2001)

- **Title:** Nonlinear factor analysis as a statistical method.
- **What we need:** models and tests for curved relations of continuous items.
  - Model (Eq. 8, p. 282): p − k items are any parametric functions g of the factors (polynomial, logistic); the other k items equal a factor plus error and fix its scale. Identification needs (p − k)(p − k + 1)/2 ≥ p (Eq. 9, p. 283).
  - Two iterative estimators: extended linear ML, with factor scores at each step and no assumed distributions (pp. 283–285), and an approximate conditional likelihood without scores, whose justification needs a roughly normal reference item or a small error in it (pp. 285–286).
  - Test: a generalized least squares residual sum, chi-square with (p − k)(p − k + 1)/2 − p df (pp. 284, 286). It tests the whole model, not one item. No test of curvature of single items.
  - Diagnosis: scatterplots of the observed variables (Fig. 1, p. 278) and fitted curves over them (Fig. 4, p. 291).
  - Example, 4 interest scales: linear one-factor model χ²(2) = 17.45, p = .0002 (p. 277); quadratic model χ²(2) = 4.37, p = .11 and 3.78, p = .15 (p. 289).
- **Design:** 4 items, 1 factor: one logistic, two quadratic, one reference item; N = 300, 500; error variance 10% or 20%; normal factor and errors; 1,000 replications (pp. 286–287).
- **Limits:**
  - The simulation judges only the estimates (Table 1, p. 288). Level and power of the test were not studied, and no N is recommended.
  - The first estimator gave outlying values with small N or large error variance (p. 287). Items are far more reliable than typical questionnaire items (own judgement).
- **For lavDiag:**
  - (inference) Nothing here gives a statistic for one item. It supports curved items as an alternative model and plots as the first check.
- **Checked:** 2027-01-01, the statements on tests and on the simulation (pp. 277–289).

#### Hessen & Dolan (2009)

- **Title:** Heteroscedastic one-factor models and marginal maximum likelihood estimation.
- **What we need:** a likelihood ratio test of constant residual variance for continuous items, one factor.
  - Model: y_i given η is normal with mean ν_i + λ_i η and variance exp(β_i0 + β_i1 η + … + β_ir η^r) (Eqs. 1–3, pp. 59–60); local independence; r = 1 is the "minimal" model (Eq. 8, p. 61). Marginal ML with a standard normal factor (Eq. 10, p. 61), Gauss–Hermite quadrature, own programs or Mx (pp. 59, 62).
  - Test: H0, all β except β_i0 are zero in all items; H1, at least one is not (Eqs. 19–21, p. 63). df = p·r, here p = 5, 10, 15.
  - One item: not part of the method that was simulated. The discussion proposes to free one variable at a time, 1 df each, with a correction for multiple tests, and expects more power than from the omnibus test (p. 70). No results for it. Any nested pair of variance functions can be tested (p. 70).
  - Factor: normality is assumed in every version shown (pp. 61, 63). A skewed factor and curved item regressions are neither simulated nor discussed.
  - Level (Table 2, p. 66): .045 to .061 in 9 conditions with the omnibus test.
  - Power, one heteroscedastic item (Table 2, p. 66), β11 = .1 / .2 / .3 / .4: .087–.128, .218–.443, .424–.837, .768–.983.
  - Power, all items (Table 3, p. 67), β = .1 / .2: .392–.984 and .948–1.000.
  - The usual chi-square of the linear model rejects .040–.080 with one such item (p. 66) and .057–.124 and .075–.361 with all (Table 3).
- **Design:** 5, 10, 15 items (five parameter sets, repeated); loadings 0.65 to 1.35, β_i0 −0.3 to 0.3 (Table 1, p. 64); true item reliabilities .363 to .574 under H0, mean .484 (p. 64). N = 300, 400, 500; factor N(0, 1); β11 = 0 to .4 in item 1 (study 1), .1 or .2 in all items (study 2); 1,000 replications; 40 nodes (p. 65). β = .4 means a variance ratio of 4.95 between η = +2 and −2 (own calculation). Example: 4 subtests, X² = 6.91, df = 4, p = .141 (p. 69).
- **Limits:**
  - Data are generated from the alternative model itself, with a normal factor. No check of which items a one-item test would flag.
  - Text against Table 2 (p. 66): power is said to be at least .50 for β = .3 and at least .80 for β = .4 in all conditions; it is .424 (5 items, N = 300) for .3 and .799 and .768 (10 and 15 items, N = 300) for .4.
  - Text against Table 3 (p. 67): the usual chi-square is said to exceed .20 only with 15 items and β = .2; it is .208 with 10 items and N = 400.
  - Power falls with N in places: .616 to .517 (5 items, β = .1, N = 400 to 500; Table 3), which the authors note but do not explain.
  - Example (p. 68): 170 pairs of twins, one person per pair, but a final sample of 85.
- **For lavDiag:**
  - (inference) This tests the spread around the line, not the line. It is no item-fit test of the regression, but it shows what the usual chi-square misses.
  - (inference) A 1-df version per item would need numerical ML outside lavaan and would not serve WLSMV or ordinal items. With a skewed factor or a curved item its level is unknown; see Molenaar et al. (2010).
- **Checked:** 2027-01-01, every number of Tables 2 and 3 and the text of pp. 58–70.

### Size of the misfit and its consequences

#### Robitzsch (2022)

- **Title:** Statistical properties of estimators of the RMSD item fit statistic.
- **Question:** How do the share of misfitting items and the sample size affect the RMSD, and which bias correction is best (pp. 488–489)?
- **Statistics** (`RMSD`, a size measure; no test):
  - Distance between the posterior-weighted observed curve and the fitted curve, weighted by the normal density (Eqs. 7–11, p. 490). It is meant for the form of the curve, not for local dependence or multidimensionality (pp. 489–490).
  - All three corrections work on the squared RMSD and take the root of the positive part (p. 493).
  - Analytical (abc): subtracts Σ_t f_t P_obs(1 − P_obs)/N (Eqs. 22–25, pp. 492–493); it assumes a long test. Implemented in the R package CDM (p. 492).
  - Bootstrap (bbc): persons resampled, 200 samples (Eqs. 26–27, p. 493). Jackknife (jbc): 50 parts (Eqs. 28–29, p. 493; p. 494).
- **Design:**
  - Binary items; difficulties −1, 0.5, 2 repeated; discrimination 1; θ normal; 1PL fitted; one factor; no missing data.
  - Study 1: correct model, 9 items, N = 125, 250, 500, 1,000, 2,000, 1,000 replications, item parameters known (p. 494).
  - Study 2: 2PL data, misfitting items with a = 0, .2, .4, .6; 1–3 of 9 items; one misfitting item in 6–15 items (p. 495).
  - Studies 3–4: difficulty shifted by δ (uniform DIF); item parameters known in Study 3 (p. 497); balanced and unbalanced shifts in Study 4 (p. 499).
- **Reference:** none. The paper has no test, no p-value and no rejection rate.
- **Results:**
  - Theory: with a correct model the population RMSD is 0 (Eqs. 12–13, p. 491); with misfit elsewhere it is above 0 for items that fit (pp. 491–492); the sample value is biased upward (Eq. 21, p. 492).
  - Items that fit, known parameters, 9 items (means, items 1–3; Table 1, p. 495): original .039–.044 (N = 125), .028–.031 (250), .019–.022 (500), .014–.015 (1,000), .010–.011 (2,000). abc .020–.023 down to .005–.006; bbc and jbc .012–.014 down to .003–.004.
  - Share of estimates of an item that fits above .05 at N = 125: .323 (original), .158 (abc), .114 (bbc), .105 (jbc); at 250: .100, .054, .038, .038; from 500 below .01 (p. 494).
  - Items that fit with estimated parameters in samples: not studied with a correct model. How the number of items affects them at finite N is not studied either.
  - Several misfitting items, a = .2, population (Table 2, p. 496): misfitting item 2 falls .061, .047, .033 with 1, 2, 3 such items; fitting item 5 rises .009, .015, .019. With a = 0: .079 → .036 and .012 → .021.
  - Difficulty shift δ = 1.0, population (Table 5, p. 498): item 2 falls .160, .146, .122; item 5 rises .026, .040, .065. With three shifted items, shifted item 3 (.062) is below fitting item 5 (.065).
  - One item with a = .2 (Table 3, p. 496): population RMSD .037, .061, .078, .090 with 6, 9, 12, 15 items, against .159 for the true curve. Items that fit: .006–.009.
  - Balanced shifts leave the misfitting items near their true-curve values and the fitting ones small; unbalanced shifts do not (Table 7, p. 499).
- **Recommendation of the author:** abc, as default (pp. 496, 498, 500): bbc and jbc remove more bias for items that fit but are more negatively biased for misfitting items, mainly in small samples. A general cut-off may not be justified, as values depend on test length and share of misfit (p. 500); .05 should likely be lowered to find misfit in discrimination (p. 495). RMSD is a relative fit measure (p. 500).
- **Limits:**
  - No test, no power; binary items, short tests, normal θ (the author names short tests and the 1PL as limits, p. 500).
  - The finite-sample results for misfit (Table 4, p. 497) do not fit the population values of Table 2: with three misfitting items, item 2 has .056 at N = 2,000 against .033, and item 5 .028 against .019. Table 6 agrees with Table 5. The paper does not explain this.
  - Page 498 names item 2 for the value .062; in Table 5 it is item 3.
  - The paper does not say how the parameters of Study 2 were obtained. An own computation gives the a = .2 columns of Table 2 for item difficulties and SD estimated by ML in the population, not for known parameters.
- **For lavDiag:**
  - (inference) An RMSD that we report should carry its bias: a correction such as abc, or a simulated reference.
  - (inference) In short scales with several deviating items the RMSD cannot tell which items are wrong.
- **Checked:** 2027-01-01, the whole text and all tables; the population values of Table 2 for a = .2 were computed again.

#### Kim, Cai & Kim (2026)

- **Title:** Evaluation of item fit with output from the EM algorithm: RMSD index based on posterior expectations.
- **Question:** How can the RMSD be interpreted: by a p-value from a predictive check without Bayesian estimation, or by cut-offs that depend on N and test length? (pp. 158–159)
- **Statistics:**
  - `RMSD` (pp. 160–162): each person's posterior probabilities over the quadrature points are summed, separately for all valid answers and for correct answers to item i (Eqs. 3–4; the E-table of the last EM iteration). Their ratio is the observed curve; a small constant such as .001 avoids division by zero. RMSD = √(e'We), e = observed minus model curve, W = normal density at the nodes, normalized to sum 1. Persons without an answer to the item do not contribute.
  - `PPC(RMSD)`, the "poor person's" predictive check of Lee et al. (2016) (pp. 163–164, 168): L = 100 vectors of item parameters are drawn from a normal distribution with the ML estimates as mean and their covariance matrix (supplemented EM). For each, one dataset is simulated, and the RMSD of the observed and of the simulated data are computed at the drawn parameters. p = share of draws where the simulated value is larger (Eq. 7); reject below α. No refit is described.
  - Cut-off (pp. 164–165, 169): the value that maximizes sensitivity + specificity − 1 (Youden's J) on the ROC curve of simulated RMSD values, one for each N and test length.
  - No other item-fit statistic is compared, only these two rules for the RMSD.
- **Design:**
  - Fitted: 2PL, flexMIRT, Bock–Aitkin EM, 81 nodes from −4 to 4 (p. 168). Binary items, one factor, θ normal.
  - Fitting items: 2PL, slopes LN(0, 0.5), difficulties N(0, 1), both cut at the 2.5th and 97.5th percentiles (p. 166).
  - Misfitting items: monotone polynomial logistic curves with a lower asymptote or plateaus (Eqs. 9–10), drawn from parameter sets whose population RMSD against the closest 2PL curve exceeds .05 (pp. 166–168).
  - No condition without a misfitting item. Study 1: N = 500, 1,000, 5,000; 20, 40, 100 items; 5, 10, 20% misfitting; 1,000, 500, 100 replications (p. 166).
  - Study 2: N = 10,000, 20,000, 50,000; 100, 200, 400 items; same shares; 0, 40, 80% of each person's answers missing at random; 200, 100, 40 replications (pp. 174–175). Cut-offs were chosen on complete data only.
- **Reference:** posterior predictive with parameters drawn from their approximate sampling distribution, no refit; or a fixed cut-off.
- **Results, PPC(RMSD)** (Table 1, p. 172; study 1 only):
  - Fitting items next to misfit (the paper's type I error): .00–.08 (mean .014); 8 of 27 cells are .00, 23 are below .025, one is above .05 (.08: N = 5,000, 100 items, 20% misfit). By test length: .00–.01 (20 items), .01–.03 (40), .02–.08 (100).
  - Power, by N and 20 / 40 / 100 items: N = 500: .23–.24 / .47–.50 / .61–.65; N = 1,000: .54 / .80–.82 / .89–.91; N = 5,000: .97–1.00 / 1.00 / 1.00. The share of misfitting items hardly matters (p. 172).
- **Why the level is so low:** the authors say that PPP values concentrate near .5 when the data carry little information, citing Gilbride & Lenk (2010) (p. 170); distributions are figures (Fig. 3, p. 171). They call the type I error well controlled (p. 184). (inference) The drawn parameters come from the same data that are then compared with them, and a predictive p-value of this kind is not uniform under the model; a level this far below .05 costs power.
- **Results, cut-offs** (Table 2, p. 174):
  - They fall with N and rise with the number of items: with 20 items from .025 (N = 500) to .013 (N = 5,000), with 100 items
    from .051 to .028. For very large N the best cut-off is an interval, e.g. .018–.028 with 100 items and N = 50,000.
  - An interval means that all values in it classify equally well; the authors advise the lower end because of missing data (pp. 178–179).
  - Rates of the cut-off rule in study 1 (Table 1; not a test at .05): false positives .15–.18 and true positives .73–.83 at N = 500; .05–.12 and .83–.93 at N = 1,000; .00–.02 and .97–1.00 at N = 5,000. False positives exceed .10 in 12 of 27 cells.
  - Prediction formula: polynomial in √n, √N, n, N, n^1.5, N^1.5 for n items (adjusted R² .942; Tables 6–7, pp. 181–183). With the printed coefficients it misses Table 2 (lower ends) by −.004 to +.002.
- **Missing data** (Tables 3–5, pp. 176–180; only the cut-off rule, no PPC results are reported):
  - Mean RMSD of fitting items: .004–.017 complete, .004–.018 with 40% and with 80% missing. Of misfitting items: .057–.070, .051–.068, .031–.059; the loss is largest with 100 items (.031–.033 at 80%).
  - False positives stay at .00 (one cell .01). True positives are 1.00 complete and with 40% missing, .75–1.00 with 80%; .75–.78 for N = 10,000 with 100 items, otherwise at least .83 (p. 179).
- **What the authors conclude:** the cut-off rule gains more true positives than it adds false positives (pp. 174, 186); the predictive check is the choice where false alarms are costly (p. 186). Their table does not bear out the first claim everywhere: at N = 1,000 with 100 items the cut-off adds .01–.02 true positives and .03–.05 false positives.
- **Limits:**
  - Binary items, 2PL, normal θ, monotone misfit only, random missingness. Polytomous items, 3PL, non-monotone curves, missing not at random, multidimensionality, local dependence and non-normal θ are named as not studied (p. 185).
  - Shortest test 20 items; smallest N 500.
  - (inference) The cut-offs are chosen and evaluated on the same simulated datasets, and they hold for this mix of misfit curves.
  - (inference) No null datasets: the level of a test in which all items fit is not known from this paper.
- **For lavDiag:**
  - (inference) The size of the RMSD that separates items depends on N and test length, so one fixed cut-off is not justified.
  - (inference) The cut-off table and formula must not be used for our 3–12 items and N from 200: this is extrapolation. At 5 items and N = 1,000 the formula gives .0045.
  - (inference) A predictive check without refit on the posterior-weight RMSD is very conservative with 20 items (level .00–.01, power .23–.24 at N = 500). It does not meet our aim for short scales.
- **Checked:** 2027-01-01, every number of Tables 1 and 2, the ranges from Tables 3 to 5 and the text of pp. 158–186.

#### Buchholz & Hartig (2019)

- **Title:** Comparing attitudes across groups: An IRT-based item-fit statistic for the analysis of measurement invariance.
- **What we need:** the size of the `RMSD` per item and group in a scale of 5 items with 4 categories (Table 3, p. 247).
  - Item 1 invariant (baseline): .005–.047, median .018, 90th percentile .026.
  - Location of Item 1 varies over groups, SD .25/.50/.75/1.00: median .030/.050/.073/.093; share above .1: .004/.136/.321/.451; above .3: .000/.000/.001/.010.
  - Slope varies, same SDs: median .021/.030/.045/.063; share above .1: .000/.025/.082/.165; above .3: .000/.000/.003/.009.
  - Cut-offs: PISA 2015 used .1 (cognitive scales) and .3 (questionnaires) (p. 244). The authors suggest .055 as a conservative value: above the baseline maximum, it finds 80% at location SD 1.00 and about 58% at slope SD 1.00; smaller violations less often (p. 248).
  - Why one limit is not enough: .3 finds at most 1%; the same SD gives a smaller `RMSD` for slopes than for locations (the scales of the two differ); .055 is tied to the distributions of this design (pp. 247–248).
- **Design:** generalized partial credit model, 5 items, 50 groups of 1,000, equal item parameters fitted in mdltm; group means drawn from N(0, 0.5), group SDs from U(0.8, 1.2); only Item 1 non-invariant; 100 replications (pp. 244–245).
- **Limits:**
  - Random non-invariance over all groups, not a few deviant groups (p. 248). One N and one test length; threshold differences not studied (p. 249).
  - No results for the four invariant items next to Item 1. A "share above a limit" mixes groups with small and large deviations, so it is not power for a given size of misfit (inference).
  - The paper does not say how the observed curve is computed or how categories are combined (Eq. 3, p. 244).
- **For lavDiag:** (inference) a limit of .1 or .3 would pass most misfit of short ordinal scales. The baseline values hold for 1,000 per group and this model; do not carry them to N = 200 or other models.
- **Checked:** 2027-01-01, Table 3 and the text of pp. 246–248.

#### von Davier & Bezirhan (2023)

- **Title:** A robust method for detecting item misfit in large-scale assessments.
- **What we need:** a flag for an item whose `RMSD` is an outlier among the other items' `RMSD` (pp. 746–747). No p-value.
  - MAD = 1.4826 · median |δ_i − median| (Eq. 5); an item is flagged if (δ_i − median)/MAD > k, upper side only (Eqs. 7–8, p. 747). A pairwise-distance version is defined (MoPAD, Eq. 6) but not used in the results. k = 3, 2.5, 2 are cited as very conservative, moderately conservative and liberal (Miller, 1991); 2.5 is the cited default (p. 747).
  - Minimum number of items: none given. The MAD is called not very stable with few items (p. 746). Misfitting items are assumed to be a small share (p. 743). Items with different numbers of categories may need separate reference sets (p. 748).
- **Design:** 30 items of one PIRLS 2016 booklet (2PL, 3PL, GPCM), parameters fixed at their PIRLS values, only the population estimated (mirt); θ ~ N(0,1); N = 750, 1,500, 3,000; 100 replications; misfit: non-monotone curve (3 sizes) or location shift −1.5 to 1.5 of a 2PL item at 3 slopes (pp. 755–757). The number of misfitting items per dataset and the k of the simulation are not stated.
- **Results:**
  - Non-monotone item: MAD flags it always; the fixed limit .15 never for small misfit, 3% (N = 1,500) and 15% (N = 750) for medium (pp. 757–758, Fig. 7).
  - False flags of fitting items: MAD .06–.17 (non-monotone, p. 758) and .12–.25 (shift, p. 759); the fixed limit almost none.
  - Shift .3: MAD finds nothing. Shift −.3: high only for the large slope (Fig. 9, p. 760, read from the figure).
  - PIRLS: MAD (k = 2.5) flags 515 of 6,991 item-by-country values, the limit .15 flags 212 (p. 755).
- **Limits:**
  - The smallest set studied has 30 items. The item parameters are known, so misfit cannot distort them.
  - MAD beats .15 while flagging far more fitting items; power is not compared at equal error rates (inference).
  - Text against tables: agreement of flags at k = 2.5 is given as .79–1.00 (binary) and .67–1.00 (partial credit) (p. 750), Tables 1–2 hold .00 and .60. Lowest detection of reverse-coded items is given as .975, Table 3 has .950 (p. 753).
- **For lavDiag:** (inference) not usable for 3 to 12 items: untested, the authors warn of an unstable MAD, and a factor may have several misfitting items. It ranks items against each other, so it cannot say that an item fits.
- **Checked:** 2027-01-01, the text of pp. 746–747 and 755–759.

#### Sinharay & Haberman (2014)

- **Title:** How often is the misfit of item response theory models practically significant?
- **What we need:** how often significant misfit changes the use of a test. Real operational data; no simulation. The model fitted none of the data sets, the size of the consequences varied (abstract, p. 23; p. 33). Fit is judged by item curve residuals and generalized residuals, each approximately N(0, 1) in large samples (Eq. 1, p. 24; appendix, p. 34).
  - English test (2PL and GPCM, about 1,500 per form): 16 items per form with substantial misfit, about 23%. Dropping five misfitting anchor items changed the equating by less than 0.5 raw score points except at very low scores, and pass–fail status for 0.0003% on average over random cut scores (pp. 26–28, Fig. 5).
  - State test (six data sets, 31,000–75,000; 1PL in use; for the first subject both the 1PL and the restricted 3PL misfit almost all items): the two models' equatings differ by more than 0.5 points at some scores in all three subjects; proficiency status is the same in two subjects and differs for 2.4% in the third (pp. 29–31, Fig. 8).
  - Two basic skills tests (40 and 38 items, 2,000–3,000): significant misfit for several items (nine in the first). Without the five worst, scores correlate .99 with the old ones; 3.3% and 2.4% of pass–fail decisions change, against 2.8% and 1.8% without five random items (pp. 31–33).
- **Advice of the authors** (pp. 24–25, Fig. 2): after a significant result, compare the decisions with those from a better-fitting model or without a few misfitting items. If they agree, keep the scores. If not, revise items or use a more general model during development; in operation, drop a few items (keeping reliability adequate), merge rare categories or, less preferably, drop persons. How large a difference matters is the investigator's judgement. Users should try at least some such check.
- **Limits:** long educational tests only; pattern scoring and adaptive testing not studied; some data sets had lost poor items at pretesting (pp. 33–34). The cut scores applied to persons are unknown and drawn at random. No effect size or cut-off for single items. The legend of Fig. 5 says the 23 remaining anchor items show no substantial misfit, but Figs. 3–4 also plot anchor items 52, 53, 57 and 64 among the misfitting ones.
- **For lavDiag:** (inference) A flag from `item_fit()` is a reason to compare results with and without the item (or under a better model), not to delete it. In short scales one item carries much more weight, so the small effects found here need not carry over.
- **Checked:** 2027-01-01, the text of pp. 26–33.

#### Fährmann et al. (2022)

- **Title:** Practical significance of item misfit and its manifestations in constructs assessed in large-scale studies. Authors: Katharina Fährmann, Carmen Köhler, Johannes Hartig, Jörg-Henrik Heine.
- **What we need:** consequences of removing items chosen by the size of the RMSD. Real data (German PISA 2018 field trial), 2PL/GPCM; no simulation. The cut-offs are the authors' working choice, not a recommendation (p. 9, footnote 6; p. 11).
  - Reading (N = 1,890; 402 items in a matrix design, 7–111 answers per person; RMSD .010–.329): RMSD > .06 removes 136 items (34%), > .08 removes 79 (20%). Rank correlations of abilities .92 and .93; no significant change of mean or variance (p. 14). Persons do move: by Table 2, 24% and 19% change proficiency level (our computation from the counts, p. 15).
  - Fear of failure (5 items, N = 772, RMSD .014–.063): without the 2 items above .04, r = .99, mean unchanged (d < 0.01), variance smaller, correlation with gender −.19 → −.21 (p. 16, Table 3).
  - School climate (10 items, N = 804, RMSD .018–.068): without the 7 items above .04, r = .83, mean shift d = 0.154, gender subgroups d = 0.19 and 0.11, correlation with gender hardly changes (pp. 16–17, Table 3).
- **From which size on:** the paper gives no threshold. It says no single quantity or threshold for practical significance exists; it depends on the use of the test (p. 2).
- **Advice of the authors:** weigh overall model checks (dimensionality, DIF, local independence) and item content (p. 7). If consequences appear, the two versions measure somewhat different constructs and content decides; without consequences, one or a few misfitting items in a medium or large set can stay if content needs them; if many misfit, look first at the largest (p. 18).
- **Limits:** one field trial, truth unknown, only the chosen outcomes (pp. 18–19). No comparison with random removal, so misfit and shorter tests are mixed (p. 19). Printing errors: in Table 3 the school climate mean before removal (0.33) cannot be right beside subgroup means of 0.10 and −0.03; the female difference (0.07) does not match its means; in Table 2 the counts of level 6 at .06 add to 30, not 34.
- **For lavDiag:** (inference) Group means and correlations changed little (a small mean shift after removing 7 of 10 items), person-level results more; say on the help page that it depends on what the scores are used for. The RMSD values and cut-offs are from IRT and PISA, not from lavaan models, and should not become defaults.
- **Checked:** 2027-01-01, Table 2 and the text of pp. 14–17.
