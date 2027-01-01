# Item fit: what the literature says for `item_fit()`

Notes for the function `item_fit()`, which tests whether single items follow a fitted lavaan model. What is decided about it
is in `dev/decisions.md`, entries 44 to 46 and 64, and what is open is listed there under "Open questions". Single works:
`dev/sources.md`, section D4; a work from another section carries its letter, e.g. (1998, D3). "The study" is our simulation
study `dev/simulations/item-fit-statistics/`; its results are in its `README.md`.

**How far this is checked.** 61 articles and reports were read in full (Widmann et al., 2019, without most of the appendix)
and one book (Rayner et al., 2009) in part, in December 2026 and January 2027, all of them by subagents: the 50 works of
section D4 and 12 from other sections. Numbers marked (checked) were compared with the PDFs a second time. Before a formula
goes into code, read it in the article. "(inference)" marks conclusions that no work states.

**Being rewritten.** The review is being turned into the document of its topic by the protocol in [README.md](README.md). New so far are the
next three sections and the last one, "The works one by one". The text between them is the first review. It still uses works that are
now graded as not relevant; they will be taken out.

## Criteria for the choice of a statistic

Fixed on 2027-01-01, before the works are compared. They hold for the conditions of our users: 3 to 12 items per factor, N from 200 to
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
the test that the package finally offers, .075 is the limit: with a level of .10, at least one of 10 items that fit would be rejected
in 65% of the scales instead of 40% (own calculation, independent items, no correction).

## Names of the statistics

One name for each statistic, here and in the table of numbers. The works use different names for the same thing.

| Name | What it does | Defined in |
|---|---|---|
| `Q1`, `G2` | groups persons by their estimated score; Pearson or likelihood-ratio form | Yen (1981) |
| `PV-Q1`, `PV-Q1*` | Q1 on plausible values; with a star, the p-value comes from simulated datasets. This is the present test of `item_fit()` | Chalmers & Ng (2017) |
| `S-X2`, `S-G2` | groups persons by the sum score | Orlando & Thissen (2000); ordinal items: Kang & Chen (2008) |
| `X2*`, `G2*` | spreads every person over the factor by the posterior distribution, then compares as Q1 does; `chi_post` in our study | Stone (2000) |
| `RMSD` | mean distance between the curve from posterior weights and the curve of the model; `rmsd_post` in our study | Köhler et al. (2020) |
| `Wald` | squared differences between these two curves in a few intervals, weighted by their covariance matrix | Kondratek (2022), Liao et al. (2025) |
| `LM` | score (Lagrange multiplier) test of one item, with score groups | Glas (1999) |
| `tails` | score test that lets both ends of the curve deviate; called S2 by its authors | Ranger & Kuhn (2012) |
| `smooth` | score tests for curves of low polynomial order; `S2`, `S23`, `S234` in our study | our study |
| `IM` | compares two estimates of the information of one item parameter | Ranger & Kuhn (2012) |
| `RISE` | distance between a kernel-smoothed curve and the curve of the model | Wells & Bolt (2008), Liang et al. (2014) |
| `Hausman` | compares two estimates of the item parameters | Ranger & Much (2020) |
| `PPC(...)` | posterior predictive p-value of the statistic in brackets | Sinharay (2006) |
| `cvm_post`, `max20` | cumulated residuals of the item; largest standardized deviation of its curve | our study |

## In short

1. **Statistic:** seven articles compare S-X² with statistics that spread every person over the latent variable by the
   posterior distribution. Where misfit can be found at all, the latter find more, with two exceptions: a wavy curve if only
   three intervals are used, and tests of 10 items in one of the five articles that have them. They also find at least as
   much as plausible values, the present choice of `item_fit()`, in the only article that compares these two.
2. **Score tests with few degrees of freedom** are the other strong candidate. One that lets the curve bend smoothly keeps
   its level with 5 items and finds more than S-X². Such tests see the deviations for which they are made; in the study they
   miss waves.
3. **Reference:** a p-value from datasets that are simulated from the model and fitted again keeps its level. Without the
   refit such tests are too conservative.
4. **Factor that is not normal:** the tests of single items then reject items that follow the model, in the worst conditions
   nearly always. This is the largest risk for users. Of the tests of item curves only one, in one article, kept its level
   with a skewed factor.
5. **Items with misfit disturb the others:** items that fit are flagged too, in a scale of five items already if one item
   deviates strongly. A flag means that an item differs from the others, not that it is wrong.
6. **Size:** fixed cut-offs of the RMSD such as .05 or .08 are not justified, because its value for items that fit depends on
   N and on the number of items.
7. **Not covered:** no work tests single *continuous* items, and only six simulate scales with fewer than 8 items. For these
   cases our own studies are nearly the only evidence.

## Which statistic

All comparisons of a statistic from the posterior distribution of the latent variable with S-X² or with plausible values
(power at .05 for N = 500 and the shortest test of the article; checked):

| Source | Items | Misfit | Posterior | Plausible values | S-X² |
|---|---|---|---|---|---|
| Stone & Zhang (2003, Table 2) | 10 binary | 1PL fitted to 2PL data; to 3PL data | .51; .69 | – | .26; .35 |
| LaHuis et al. (2011, Table 2) | 10 with five categories | slope −.25; last threshold −.25 | .98; .41 | – | .15; .07 |
| Chalmers & Ng (2017, Table 2) | 10 binary | three atypical items | .88; 1.00; .80 | .41; .89; .59 | .77; .48; .25 |
| Köhler et al. (2020, Table 5) | 50 binary | 10% of the items, medium size | .56 (RMSD) | – | .25 |
| Kondratek (2022, Table 2) | 10 binary | 1PL fitted to 2PL data; to 3PL data | .35; .48 (Wald) | – | .24; .37 |
| Chon et al. (2010, Table 3) | 10, 30% with three categories | 1PL fitted to 2PL data; to 3PL data; 2PL fitted to 3PL data | .09; .23; .04 | – | .10; .22; .04 |
| Liao et al. (2025, Table 4) | 20 binary | curve flat in the middle; curve with waves | .70; .07 (Wald, 3 intervals), .76; .22 (5 intervals) | – | .28; .16 |

- In the first five articles the order is the same in every other condition of these tables, apart from ties near 1.00
  (checked). In Liao et al. it reverses for the waves with 3 intervals, and it varies where no test has power (4PL data).
- Chon et al. use Stone's statistic in a conservative form (level .01–.03 with 1PL and 2PL). With 10 items it finds about as
  much as S-X² (differences up to .04), with 20 and 40 items more in 22 of 24 conditions, up to .61 against .32 (checked).
- `item_fit()` averages Q1 over 5 plausible values with a refitted reference, that is the statistic PV-Q1* of Chalmers & Ng
  (pp. 376–377). They conclude (p. 384) that using the item response functions directly, with the uncertainty of the latent
  variable and without binning persons, may be the best approach. Drawing values adds random noise that the posterior
  expectation averages out (inference; the study confirms it). Computing the statistic for each set of values and averaging
  the results, not the values, is the right order (von Davier et al., 2009, B, p. 23, checked). Strictly, our statistic is
  not Yen's Q1 but Q3*: its denominator allows for the spread of the expected values within a bin. In Yen's data the two are
  almost the same (Yen, 1981, pp. 249, 251, checked).
- **Few or many intervals.** More intervals lower the power against simple misfit: Kondratek (p. 470; Fig. 2, p. 471)
  recommends one interval more than the item has parameters. Few intervals miss local misfit: with 3 intervals, a curve with
  waves is found in 4–9% of the samples, with 5 in 7–69%, by S-X² in 7–33% (Liao et al., 2025, Table 4, checked). Ten classes
  of Pearson's statistic are too many against simple alternatives (Rayner et al., p. 69).
- **Score tests.** The score of the observed data is the posterior expectation of the complete-data score (Louis, 1982,
  Eq. 3.1, p. 227; Glas, 1999, Eq. 5, p. 275). So a score test of one item needs only the fitted model. Glas lets slope and
  location differ between score groups. Ranger & Kuhn (2012) use a test that lets both tails of the curve deviate smoothly
  (S2, 2 df). With 5 to 50 binary items its level is .05–.06 from N = 250 on, and it finds more than S-X² in 10 of 12
  conditions and as much (1.00) in the other two: .60 against .44 with 5 items and N = 250 (curve that is not monotone), .81
  against .38 with 20 items and N = 1,000 (upper asymptote below 1) (Tables 1, 3, 4, checked). The statistics `S2`, `S23` and
  `S234` of the study are of this kind: Glas' score with the smooth tests of Rayner et al. (inference).
- **How many smooth components.** Orders up to about 4 are enough for most purposes (Rayner et al., pp. 60–61), and every
  further component lowers the power against the first ones (p. 59). A choice of the order from the data is possible but
  needs simulated critical values (pp. 60–61, 101–102).
- **A component does not show the form of the misfit.** The variance of component r depends on moments up to 2r, so a large
  component need not mean a deviation of that order (Rayner et al., pp. 59, 189–198, 223). A plot has to show the form.
- **Sum or largest deviation.** No work tests the largest deviation of an item curve. In other tests the sum of squares finds
  more than the maximum in all 64 conditions of Merkle & Zeileis (2013, D3, Table 1, checked), who test parameters along an
  observed variable. In the three regression models of Stute et al. (1998, D3, Tables 1, 2 and 5–7, checked) it finds much
  more in one, a little more in the second and a little less in the third. In the study the largest deviation, tried after
  the run, finds more, above all for curves with a ceiling or waves. Which of the two is better depends on the form of the
  misfit (inference). Of the two only the maximum gives simultaneous limits for a plot.
- **Smoothed curves.** RISE, the distance between a kernel-smoothed curve and the parametric curve fitted to it, has a
  power of .27–.37 against .01–.15 for S-X² with N = 500 and 30 or 60 items (Liang et al., 2014, Table 2). The bandwidth
  is not reported. The semiparametric curve of Köhler et al. (2021) selects items by a penalty and gives no p-value; with
  N = 500 and 20 items it finds .29 of the items with misfit and flags .02 of the others (AIC, Table 2, checked).
- **Without bins and bandwidth.** Cumulated residuals need neither (Stute et al., 1998; `cvm_post` of the study). The theory
  takes the regressor as known, so the p-value would have to come from our simulated datasets (inference). The same holds for
  the kernel test of Widmann et al. (2019, D3) of whether predicted probabilities of several classes are right. Applied to
  the probabilities that the model derives for an ordinal item from the other items, it would need no scores (inference).
- **Residuals at single points** give no test of an item, and too many are significant at .05 without misfit: .10–.17 with
  N = 500 (Haberman et al., 2013, Table 2), .08–.14 in large assessments, near the ends of the scale up to .40 (van Rijn
  et al., 2016, Table 1 and Fig. 2; all checked).

## Reference distribution

- **Not the chi-square distribution for scores that are estimated.** With 8 items of five categories it rejects .75–1.00 of
  the items that fit, with 16 items .15–.88, with 32 still .07–.25 (Stone & Hansen, 2000, Table 4, checked).
- **Fit again.** With parameters fixed at their estimates, the reference values are too large (Stone, 2000, p. 68: means of
  8.06–9.73 against 3.75–5.02), so the test is conservative. Our entry 45 found the same: 0.25–1.1% of the items of correct
  models rejected at .05. Kim et al. (2026) draw parameters from their sampling distribution without fitting again: with 20
  items the level is .00–.01 and the power .23–.24 with N = 500 (Table 1, checked). Posterior predictive checks do not fit
  again either: S-X² with this reference finds .28 instead of .49 of the items with misfit (10 items, N = 500; Sinharay,
  2006, Table 3, checked).
- **Tests with simulated references keep their level:** .044–.064 (Stone's statistic in Chalmers & Ng, Table 1), .061–.065
  (RMSD, Köhler et al., 2020, Table 3), .029–.053 (RISE, Liang et al., Table 1, checked). Rayner et al. recommend the
  parametric bootstrap because smooth tests approach the chi-square distribution slowly (pp. 61, 223).
- **References without simulation** exist for binary or ordinal items: Kondratek (level 3.7–5.1%), Liao et al. (5.0–8.0%),
  Ranger & Kuhn (5–6%), and two variants of S-X² with a matched gamma distribution (Ranger & Brauer, 2022, Table 1, checked:
  .043–.061 with 5 to 20 items of five categories and N from 125). They would save the refits, but they rest on maximum
  likelihood theory and would have to be derived for WLSMV and for continuous items (inference). For *pairs* of ordinal items
  there is such a test also with limited-information estimates, but a single item leaves no degrees of freedom
  (Maydeu-Olivares & Joe, 2006, D2, pp. 717, 722–724, checked).
- **S-X² has no exact reference.** With the chi-square distribution it is slightly liberal, .092 with 10 items and N = 500; a
  correction brings it to .035 and costs up to .14 of power (Han et al., 2023, Tables 1–2, checked). With many score groups
  it fails: .31–.39 with 60 ordinal items on three factors and N = 500 (Su et al., 2021, Table 2, checked).
- **Score tests with an asymptotic reference** depend on the information matrix: the cross-product form rejects too often in
  small samples (up to .195 with 50 items and N = 200), the Hessian can make the statistic negative, and the sandwich form is
  weak with 10 items and N = 200 (Falk & Monroe, 2018, Figs. 4–9). A simulated reference needs none of them.
- **Faster than refitting?** A multiplier bootstrap weights the casewise influences at random instead of fitting again, in
  one example in 98 instead of 14,970 seconds (Kojadinovic & Yan, 2012, E2, Table 5). With several variables it is
  conservative in small samples and can stay weaker at n = 500 (.69 against .86; Tables 2–3, checked). It is worked out for
  continuous data without latent variables.
- **Number of datasets.** With a fixed number of simulations, decisions near the limit depend on the seed: of 3,465
  hypotheses tested together, 349 changed in more than 1% of the repetitions with 100 simulations and 107 with 1,000 (Gandy
  & Hahn, 2016, E2, Table 1, checked). With 99 datasets the simulation error of a p-value of .05 is .022, with 999 it is .007
  (inference).

## Factor that is not normal

`item_fit()` assumes a normal factor, as lavaan does. Items that follow the model are then rejected (at .05, checked):

| Source | Factor | Test | Items | N | Rejected |
|---|---|---|---|---|---|
| Stone (2003, p. 580) | skewness .75 | posterior expectations, item parameters known | 12 | 1,000 | .156 |
| Liang et al. (2014, Tables 3, 5) | skewness ±.95 | S-X² | 30 | 500 | .19–.98 |
| | | RISE | 30, 60 | 500–10,000 | .026–.054 |
| Monroe (2021, Table 3) | skewed, size not given | S-X² | 10 | 500; 1,000; 2,000 | .21; .43; .71 |
| | | S-X² | 40 | 500; 1,000; 2,000 | .07; .09; .14 |
| Guastadisegni et al. (2022, Table 4) | skew-normal, shape 3 | score tests of group differences | 10, 20 | 200–1,000 | up to .20 (Hessian), .29 (cross-product); .00–.05 (sandwich) |
| Kang & Chen (2011, Table 1) | uniform | S-X² | 5, 10, 20 ordinal | 500; 1,000 and 2,000 | .07–.23 (normal factor: .05–.20); .04–.09 (.03–.08) |

- The problem grows with N and shrinks with the number of items (Monroe; Stone, p. 580). Short scales are hit most. A uniform
  factor raises the level by at most .06 (Kang & Chen).
- **It is no artefact of a statistic.** Linear items with a skewed factor are close to items with a quadratic term and a
  normal factor (Smits et al., 2016, pp. 108–111, 116–119). Skewness of the factor and level-dependent loadings cannot be
  estimated in one model (Molenaar et al., 2010, pp. 300–301). The items can tell only one thing: a skewed factor bends all
  items in the same direction. If only some items are bent, or in opposite directions, the factor is not the cause
  (Molenaar et al., p. 311).
- **Tests of the distribution** of the factor exist (Monroe, 2021; Li & Cai, 2018). Monroe's finds a skewed factor in more
  than .99 of the samples with 10 items and N = 500, but it also rejects a normal factor if the items have wrong curves (.30
  with 10 items and N = 500, 1.00 with 20 and N = 2,000; Table 4, p. 390). So it cannot tell the two apart (pp. 394–395).
  Such a test next to `item_fit()` would be a warning, not a diagnosis.
- **Statistics that kept their level:** of the tests of item curves only RISE. Its parametric curve is fitted to the smoothed
  one, so part of the change by the factor may go into the item parameters (inference). It was studied with 30 and 60 items
  only. The sandwich form of the score tests of group differences did not reject too often either, but it is conservative.
- **Remedies in the literature** are a more flexible distribution of the latent variable, for example an empirical histogram
  (Li & Cai, p. 873; Monroe, p. 395). No work read estimates the distribution first and then tests the items. A mixture of
  linear models can separate a skewed predictor from a curved relation, but this is shown between latent variables and with
  one dataset each (Pek et al., 2009, C, pp. 418–420, checked).

## Several items with misfit

Rejection of items that follow the model, next to items with misfit (at .05):

| Source | Test | Design | Rejected |
|---|---|---|---|
| Glas & Suárez-Falcón (2003, Table 5, checked) | score test, 5 score groups | 10 items, 2 with large misfit, N = 1,000; 4,000 | .39; .78 |
| Ranger & Kuhn (2012, Table 3, checked) | S2; S-X² | 5 items, 1 with a curve that is not monotone, N = 250; 1,000 | .13; .25 (S2), .07; .15 (S-X²) |
| | | 20 and 50 items, 20% with this curve, N = 1,000 | .10 and .33 (S2), .24 and .30 (S-X²) |
| Köhler et al. (2020, Table 4) | RMSD; S-X² | 50 items, 15 with large misfit, N = 5,000 | .24; .39 |
| Zhang & Stone (2008, Table 3, checked) | S-X² | 20 items, 1 with a dip, N = 4,000 | .12–.19 |
| Stone (2003, Table 5, checked) | posterior expectations, item parameters known | 6 items, 1 with a changed threshold, N = 500; 1,000; 2,000 | .08; .10; .17 |
| Falk & Monroe (2018, p. 673, checked) | score tests of cross-loadings | 40% of the items misspecified | .31–.44 |
| Ranger & Brauer (2022, Table 3, checked) | S-R²; LI | 10 items, 2 with misfit, N = 1,000 | .06; .10 |
| Kang & Chen (2011, Table 2, checked) | S-X² | 5 ordinal items, 1 with a step function, N = 500; 1,000; 2,000 | .04; .05; .08 |

- The RMSD behaves the same way: with more items with misfit, that of the items that fit rises and that of the items with
  misfit falls (Robitzsch, 2022, Tables 2 and 5).
- The problem grows with N, with the share of items with misfit and with the size of the misfit. Next to one item with
  moderate misfit and N up to 1,000 it is small: .04–.10 (Zhang & Stone, 20 items; Stone, 6 items; Kang & Chen, 5 items).
  Next to one that deviates strongly it is not (Ranger & Kuhn, 5 items). With 10% of 30 to 90 ordinal items it is not seen:
  S-X² flags at most .02 more of the items that fit (Su et al., 2021, Tables 2, 5, 6, checked), but its level is too high
  there anyway.
- With 5 items S2 flags more of the other items than S-X², with 20 items fewer, and it finds at least as much misfit in both
  cases (Ranger & Kuhn, Table 3). The choice of the statistic can ease this problem but not solve it (inference).
- **Does the worst item come first?** With one item with misfit among 10, it has the largest S-X²/df of its test in 56, 66
  and 66% of the samples (N = 500, 1,000, 2,000), among 80 items in 19, 59 and 94% (Orlando & Thissen, 2003, Table 1,
  checked). They suggest removing the worst item and fitting again (p. 296). No work read studies such a stepwise procedure.
- **Remove or remodel?** Kreiner (2011, p. 560) names stepwise removal as the usual advice if there are many items, and
  prefers to model the misfit if there are few. Liu & Maydeu-Olivares (2014, D2, pp. 368–369, checked) also advise against
  dropping items of a short scale. In their example with 12 items, dropping the two worst hardly improved the fit, allowing
  for four pairs of related items did.
- A flagged item is thus one that differs from the rest of the scale. The sensible reading is by order: look at the item with
  the smallest p-value first, change the model or drop the item, and test again (inference).

## Short scales, and ordinal or continuous items

- **Tests with fewer than 10 items:** Glas (1999) has 9 items, Stone (2000) and Stone & Hansen (2000) 8, Stone (2003) 6, Kang
  & Chen (2008, 2011), Ranger & Kuhn (2012), Buchholz & Hartig (2019) and Ranger & Brauer (2022) 5. Examples of power: .45 to
  .99 for a slope changed by .5 with 6 items and N from 500 to 2,000 (Stone, 2003, Table 5, known item parameters); only .11,
  .18 and .41 for a step function with 5 ordinal items and N = 500, 1,000 and 2,000 (S-X²; Kang & Chen, 2011, Table 2,
  checked).
- **Ordinal items** are studied by LaHuis et al. (2011), Kang & Chen (2008, 2011), Chon et al. (2010), Ranger & Brauer
  (2022), Liang et al. (2014), Buchholz & Hartig (2019), Su et al. (2021), Lee & Jung (2026), Stone (2000, 2003) and Stone
  & Hansen (2000), always with marginal maximum likelihood or known parameters, never with WLSMV.
- **Continuous items:** no test of single items in any work. Molenaar et al. (2010) and Smits et al. (2016) fit nonlinear
  factor models to all items at once.
- **A good global fit does not speak against a flagged item.** If one continuous item has a quadratic term and the factor is
  normal, the linear model reproduces means and covariances exactly (Bauer, 2005, p. 309, checked); two such items leave a
  residual covariance (Eq. A12, p. 316). Mooijaart & Satorra (2009, Corollary 1, p. 450, checked) prove the same for curved
  relations between latent variables if the structural part is saturated. There the information is in the third-order moments
  (Mooijaart & Satorra, 2012, pp. 73–77). So a test of single continuous items needs the raw data (inference).
- **Curved items look like items that are not invariant** between groups with different factor means: equal loadings are
  rejected in .44 and .78 of the samples with 100 and 200 persons per group, means 1 SD apart and a curve of f² = .08 (Bauer,
  2005, p. 310, checked). Bauer recommends a plot of the item against its prediction from the other items with a smoothed
  line (pp. 312–313), not a test.

## Several factors and missing data

- S-X² for several factors groups persons by the sum of all items. With items on two factors its level goes up to .43
  (Zhang & Stone, 2008, Table 2, checked). `item_fit()` orders persons by the prediction of the item itself, which avoids
  such a sum (inference).
- **No flagged item does not mean one factor.** A one-factor model for 40 or 80 items on two factors correlated .4 or .8 is
  noticed in only .10–.33 of the items, for most bifactor data in .11–.17 (S-X², N = 1,000 and 4,000; Li & Rupp, 2011,
  Tables 7–8). An item that measures something else is flagged in .05–.13 of the samples up to N = 2,000 (Kang & Chen, 2011,
  Table 2; all checked).
- S-X² breaks down with missing data: with 10% missing completely at random and 40 items it rejects .43–1.00 of the items
  that fit (Zhang & Wang, 2022, Table 3, checked). If persons with gaps are left out and the gaps depend on the other
  answers, it goes up to .52 or .61 with N = 3,000 (Lee & Jung, 2026, pp. 615–617, checked). Statistics from the posterior
  distribution need no complete cases. Kondratek (2022) and Kim et al. (2026, pp. 179–180) find no harm for the level with up
  to 50% and 80% missing at random.
- **Ordinal items with pairwise WLSMV:** the estimates are consistent if missing values depend at most on covariates;
  otherwise Asparouhov & Muthén (2010, A, pp. 2–5, 8, checked) advise maximum likelihood, Bayes or multiple imputation. If
  all persons with a high sum on six items miss the other six (25% missing), the loadings of these items are off by 14–35%
  and their thresholds by 37–71%, and the chi-square of a correct model averages 164 instead of 54 with N = 1,000. After
  multiple imputation the estimates are off by at most 8 and 11% (Shi et al., 2020, A, Tables 2–3, checked). This agrees with
  the raised level in our study `item-fit-missing`, which does not prove its cause. A test that keeps its level would not
  repair the estimates (inference).

## Size of the misfit

- The RMSD of items that fit is above 0. With 9 items and known parameters its mean falls from .042 (N = 125) to .010
  (N = 2,000) (Robitzsch, 2022, Table 1, checked). Cut-offs that separate items with and without misfit best are .025, .020
  and .013 with 20 items and N = 500, 1,000 and 5,000, and about twice as large with 100 items (Kim et al., Table 2). With 5
  items of four categories and 1,000 persons the RMSD of an item that fits is .018 in the median and at most .047, and it
  reacts less to slopes than to locations (Buchholz & Hartig, 2019, Table 3, checked).
- Corrections exist. Robitzsch recommends an analytical one (pp. 496, 500); Köhler et al. (2020, p. 260) find a correction by
  the bootstrap unsuitable for inference.
- `item_fit()` has the simulated datasets anyway. It could show the RMSD next to the value that items of a correct model
  reach, for example the mean or the 95% quantile of the simulated RMSDs, without further computation (inference).
- In practice, misfit often changed little: dropping items with misfit changed at most 3.3% of decisions, hardly more than
  dropping random items (Sinharay & Haberman, 2014, pp. 32–33). In four surveys with 26–75% significant residuals, 32 to 47
  of 48 reported means and percentages stayed the same without the nine worst items (van Rijn et al., 2016, Table 6 and
  p. 20, checked). In short questionnaires it can matter: without 7 of 10 items the scores correlated .83 with the old ones
  (Fährmann et al., 2022, p. 17).
- What counts is whether the model fails in a way that harms its planned use (Thissen, 2013, p. 125; Sinharay & Monroe, 2025,
  pp. 724–728). No statistic shows this by itself. A comparison of the results with and without the flagged items does, as in
  the three works above.

## Consequences for `item_fit()`

Nothing here is decided. For our models (lavaan, WLSMV, continuous items, short scales) the study weighs more than the
literature; its results and open questions are in its `README.md` and in `dev/decisions.md`.

1. Replace Q1 over plausible values by a statistic from the posterior distribution. The literature and the study agree on
   this; by the rules of the study `chi_post` and `cvm_post` are equal. A smooth score test finds more of the misfit for
   which it is made, but misses other forms. The largest deviation has not been studied for item curves before and needs new
   data.
2. Keep the reference that simulates and fits again. Tell users that a p-value near the limit can change with the seed, and
   that more datasets make it stable.
3. Say on the help page, prominently, that a factor that is not normal makes good items look bad, and that many flagged items
   in a short scale point to the factor rather than to the items. A more sensitive statistic makes this more important.
   Consider a check of the factor from the same simulated datasets, shown as a warning.
4. Say that flags are relative. Recommend to start with the item with the smallest p-value, to look for a better model before
   dropping items of a short scale, and to compare the scores with and without a flagged item.
5. Say that a good global fit does not speak against a flagged item, and that no flagged item does not show one factor.
6. Say that for ordinal items whose missing answers depend on other answers the estimates are biased, not only the test.
7. Show the RMSD with its value under the model, and give no fixed cut-off.
8. Do not name the form of the misfit from a component of a smooth test; point to `item_fit_plot()`.

## What no work answers

- Level and power for continuous items, for WLSMV, and for scales with 3 or 4 items. Here we have only our own studies.
- Whether a test can be made insensitive to a skewed factor without losing the power to find a curved item, by an adjusted
  statistic (tried in the study) or by a reference with an estimated distribution of the factor.
- Whether a stepwise procedure finds the right items if several misfit.
- Tests of single items in models with cross-loadings, correlated errors, a second-order factor, or several groups with
  constraints. For several factors there is only S-X², with 20 or more binary or 30 or more ordinal items; for several groups
  there are tests of differences between the groups and the RMSD of each group, but no test of the common curve.

The newest review of the field (Sinharay & Monroe, 2025) treats none of these questions. It names a wrong distribution of the
latent variable as a danger for tests of items and describes tests of that distribution, but no remedy (pp. 721–722).

## The works one by one

The form of a breakdown is described in [README.md](README.md). So far it has been tried on three core works; the others follow.
