# Item fit: what the literature says for `item_fit()`

Notes for the function `item_fit()`, which tests whether single items follow a fitted lavaan model. What is decided about it
is in `dev/decisions.md`, entries 44 to 46 and 64, and what is open is listed there under "Open questions". Single works:
`dev/sources.md`, section D4. "The study" is our simulation study `dev/simulations/item-fit-statistics/`; its results are in
its `README.md`.

**How far this is checked.** 30 articles were read in full and one book (Rayner et al., 2009) in part, in December 2026 and
January 2027, all of them by subagents. Numbers marked (checked) were compared with the PDFs a second time. Before a formula
goes into code, read it in the article. "(inference)" marks conclusions that no work states.

## In short

1. **Statistic:** six articles compare S-X² with statistics that spread every person over the latent variable by the
   posterior distribution. The latter find more misfit, except for a wavy curve if only three intervals are used. They also
   find at least as much as plausible values, the present choice of `item_fit()`, in the only article that compares these two.
2. **Reference:** a p-value from datasets that are simulated from the model and fitted again keeps its level. Without the
   refit such tests are too conservative.
3. **Factor that is not normal:** the tests of single items then reject items that follow the model, in the worst conditions
   nearly always. This is the largest risk for users. Only one statistic of one article kept its level.
4. **Several items with misfit:** the items that fit are flagged too. A flag means that an item differs from the others, not
   that it is wrong.
5. **Size:** fixed cut-offs of the RMSD such as .05 or .08 are not justified, because its value for items that fit depends
   on N and on the number of items.
6. **Not covered:** no work tests single *continuous* items, and only three test items of scales with fewer than 8 items. For
   these cases our own studies are nearly the only evidence.

## Which statistic

All comparisons of a statistic from the posterior distribution with S-X² or with plausible values (power at .05 for N = 500
and the shortest test of the article; checked):

| Source | Items | Misfit | Posterior | Plausible values | S-X² |
|---|---|---|---|---|---|
| Stone & Zhang (2003, Table 2) | 10 binary | 1PL fitted to 2PL data; to 3PL data | .51; .69 | – | .26; .35 |
| LaHuis et al. (2011, Table 2) | 10 with five categories | slope −.25; last threshold −.25 | .98; .41 | – | .15; .07 |
| Chalmers & Ng (2017, Table 2) | 10 binary | three atypical items | .88; 1.00; .80 | .41; .89; .59 | .77; .48; .25 |
| Köhler et al. (2020, Table 5) | 50 binary | 10% of the items, medium size | .56 (RMSD) | – | .25 |
| Kondratek (2022, Table 2) | 10 binary | 1PL fitted to 2PL data; to 3PL data | .35; .48 (Wald) | – | .24; .37 |
| Liao et al. (2025, Table 4) | 20 binary | curve flat in the middle; curve with waves | .70; .07 (Wald, 3 intervals), .76; .22 (5 intervals) | – | .28; .16 |

- In the first five articles the order is the same in every other condition of these tables, apart from ties near 1.00
  (checked). In Liao et al. it reverses for the waves with 3 intervals, and it varies where no test has power (4PL data).
- `item_fit()` averages Q1 over 5 plausible values with a refitted reference, that is the statistic PV-Q1* of Chalmers & Ng
  (pp. 376–377). They conclude (p. 384) that using the item response functions directly, with the uncertainty of the latent
  variable and without binning persons, may be the best approach. Drawing values adds random noise that the posterior
  expectation averages out (inference; the study shows it).
- **Few or many intervals.** More intervals lower the power against simple misfit: Kondratek (p. 470; Fig. 2, p. 471)
  recommends one interval more than the item has parameters. Few intervals miss local misfit: with 3 intervals, a curve with
  waves is found in 4–9% of the samples, with 5 in 7–69%, by S-X² in 7–33% (Liao et al., 2025, Table 4, checked). Ten classes of Pearson's
  statistic are too many against simple alternatives (Rayner et al., p. 69).
- **Score tests.** The score of the observed data is the posterior expectation of the complete-data score (Louis, 1982,
  Eq. 3.1, p. 227; Glas, 1999, Eq. 5, p. 275). So a score test of one item needs only the fitted model. Glas lets slope and
  location differ between score groups; none of the works tests a smooth change of the curve, such as a quadratic term. The
  statistics `S2`, `S23` and `S234` of the study combine Glas' score with the smooth tests of Rayner et al. (inference).
- **How many smooth components.** Orders up to about 4 are enough for most purposes (Rayner et al., pp. 60–61), and every
  further component lowers the power against the first ones (p. 59). A choice of the order from the data is possible but
  needs simulated critical values (pp. 60–61, 101–102).
- **A component does not show the form of the misfit.** The variance of component r depends on moments up to 2r, so a large
  component need not mean a deviation of that order (Rayner et al., pp. 59, 189–198, 223). A plot has to show the form.
- **Smoothed curves.** RISE, the distance between a kernel-smoothed curve and the parametric curve fitted to it, has a
  power of .27–.37 against .01–.15 for S-X² with N = 500 and 30 or 60 items (Liang et al., 2014, Table 2). The bandwidth
  is not reported. The semiparametric curve of Köhler et al. (2021) selects items by a penalty and gives no p-value; with
  N = 500 and 20 items it finds .29 of the items with misfit and flags .02 of the others (AIC, Table 2, checked).
- **Residuals at single points** (Haberman et al., 2013) give no test of an item, and without misfit .10–.17 of them are
  significant at .05 with N = 500 (Table 2, checked).

## Reference distribution

- **Fit again.** With parameters fixed at their estimates, the reference values are too large (Stone, 2000, p. 68: means of
  8.06–9.73 against 3.75–5.02), so the test is conservative. Our entry 45 found the same: 0.25–1.1% of the items of correct
  models rejected at .05. Kim et al. (2026) draw parameters from their sampling distribution without fitting again: with 20
  items the level is .00–.01 and the power .23–.24 with N = 500 (Table 1, checked).
- **Tests with simulated references keep their level:** .044–.064 (Stone's statistic in Chalmers & Ng, Table 1), .061–.065
  (RMSD, Köhler et al., 2020, Table 3), .029–.053 (RISE, Liang et al., Table 1, checked). Rayner et al. recommend the
  parametric bootstrap because smooth tests approach the chi-square distribution slowly (pp. 61, 223).
- **References without simulation** exist for binary or ordinal items: Kondratek (level 3.7–5.1%), Liao et al. (5.0–8.0%),
  and two variants of S-X² with a matched gamma distribution (Ranger & Brauer, 2022, Table 1, checked: .043–.061 with 5 to
  20 items of five categories and N from 125). They would save the refits, but they rest on maximum likelihood theory and
  would have to be derived for WLSMV and for continuous items (inference).
- **Score tests with an asymptotic reference** depend on the information matrix: the cross-product form rejects too often in
  small samples (up to .195 with 50 items and N = 200), the Hessian can make the statistic negative, and the sandwich form is
  weak with 10 items and N = 200 (Falk & Monroe, 2018, Figs. 4–9). A simulated reference needs none of them.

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

- The problem grows with N and shrinks with the number of items (Monroe; Stone, p. 580). Short scales are hit most.
- **It is no artefact of a statistic.** Linear items with a skewed factor are close to items with a quadratic term and a
  normal factor (Smits et al., 2016, pp. 108–111, 116–119). Skewness of the factor and level-dependent loadings cannot be
  estimated in one model (Molenaar et al., 2010, pp. 300–301). The items can tell only one thing: a skewed factor bends all
  items in the same direction. If only some items are bent, or in opposite directions, the factor is not the cause
  (Molenaar et al., p. 311).
- **Tests of the distribution** of the factor exist (Monroe, 2021; Li & Cai, 2018). Monroe's finds a skewed factor in more
  than .99 of the samples with 10 items and N = 500, but it also rejects a normal factor if the items have wrong curves (.30
  with 10 items and N = 500, 1.00 with 20 and N = 2,000; Table 4, p. 390). He concludes that the test cannot tell the two
  apart (pp. 394–395). Such a test next to `item_fit()` would be a warning, not a diagnosis.
- **Statistics that kept their level:** only RISE. Its parametric curve is fitted to the smoothed one, so part of the change
  by the factor may go into the item parameters (inference). It was studied with 30 and 60 items only.
- **Remedies in the literature** are a more flexible distribution of the latent variable, for example an empirical histogram
  (Li & Cai, p. 873; Monroe, p. 395). No work estimates the distribution first and then tests the items (among those read).

## Several items with misfit

Rejection of items that follow the model, next to items with misfit (at .05):

| Source | Test | Design | Rejected |
|---|---|---|---|
| Glas & Suárez-Falcón (2003, Table 5, checked) | score test, 5 score groups | 10 items, 2 with large misfit, N = 1,000; 4,000 | .39; .78 |
| Köhler et al. (2020, Table 4) | RMSD; S-X² | 50 items, 15 with large misfit, N = 5,000 | .24; .39 |
| Zhang & Stone (2008, Table 3, checked) | S-X² | 20 items, 1 with a dip, N = 4,000 | .12–.19 |
| Stone (2003, Table 5, checked) | posterior expectations, item parameters known | 6 items, 1 with a changed threshold, N = 500; 1,000; 2,000 | .08; .10; .17 |
| Falk & Monroe (2018, p. 673, checked) | score tests of cross-loadings | 40% of the items misspecified | .31–.44 |
| Ranger & Brauer (2022, Table 3, checked) | S-R²; LI | 10 items, 2 with misfit, N = 1,000 | .06; .10 |

- The RMSD behaves the same way: with more items with misfit, that of the items that fit rises and that of the items with
  misfit falls (Robitzsch, 2022, Tables 2 and 5).
- The problem grows with N, with the share of items with misfit and in short tests. With one item with misfit and N up to
  1,000 it is small: .07–.10 (Zhang & Stone, 20 items; Stone, 6 items).
- A flagged item is thus one that differs from the rest of the scale. The sensible reading is by order: look at the item with
  the smallest p-value first, change the model or drop the item, and test again (inference). No work read studies such a
  stepwise procedure.

## Short scales, and ordinal or continuous items

- **Tests with fewer than 10 items:** Stone (2000) has 8 items, Glas (1999) 9, Stone (2003) 6, Kang & Chen (2008) and Ranger
  & Brauer (2022) 5. Power there is reported by Glas, Stone (2003) and Kang & Chen, for example .45 to .99 for a slope
  changed by .5 with 6 items and N from 500 to 2,000 (Stone, 2003, Table 5, known item parameters).
- **Ordinal items** are studied by LaHuis et al. (2011), Kang & Chen (2008), Ranger & Brauer (2022), Liang et al. (2014) and
  Stone (2000, 2003), always with marginal maximum likelihood, never with WLSMV.
- **Continuous items:** no test of single items in any work. Molenaar et al. (2010) and Smits et al. (2016) fit nonlinear
  factor models to all items at once.
- The global test does not replace a test of single items. Mooijaart & Satorra (2009, Corollary 1, p. 450, checked) prove
  that the chi-square test of the model has no power against an omitted interaction or quadratic effect *between latent
  variables* if the structural part is saturated. They do not study nonlinear relations between a factor and its items.

## Several factors and missing data

- S-X² for several factors groups persons by the sum of all items. With items on two factors its level goes up to .43
  (Zhang & Stone, 2008, Table 2, checked). `item_fit()` orders persons by the prediction of the item itself, which avoids
  such a sum (inference).
- S-X² breaks down with missing data: with 10% missing completely at random and 40 items it rejects .43–1.00 of the items
  that fit (Zhang & Wang, 2022, Table 3, checked). Statistics from the posterior distribution need no complete cases.
  Kondratek (2022) and Kim et al. (2026, pp. 179–180) find no harm for the level with up to 50% and 80% missing at random.

## Size of the misfit

- The RMSD of items that fit is above 0. With 9 items and known parameters its mean falls from .042 (N = 125) to .010
  (N = 2,000) (Robitzsch, 2022, Table 1, checked). Cut-offs that separate items with and without misfit best are .025, .020
  and .013 with 20 items and N = 500, 1,000 and 5,000, and about twice as large with 100 items (Kim et al., Table 2).
- Corrections exist. Robitzsch recommends an analytical one (pp. 496, 500); Köhler et al. (2020, p. 260) find a correction by
  the bootstrap unsuitable for inference.
- `item_fit()` has the simulated datasets anyway. It could show the RMSD next to the value that items of a correct model
  reach, for example the mean or the 95% quantile of the simulated RMSDs, without further computation (inference).
- In practice, misfit often changed little: dropping items with misfit changed at most 3.3% of decisions, hardly more than
  dropping random items (Sinharay & Haberman, 2014, pp. 32–33). In short questionnaires it can matter: without 7 of 10
  items the scores correlated .83 with the old ones (Fährmann et al., 2022, p. 17). Both advise judging the consequences
  for the actual use, and plots.

## Consequences for `item_fit()`

Nothing here is decided. The choice of the statistic also needs the results of the study.

1. Replace Q1 over plausible values by a statistic from the posterior distribution. The literature supports the change in
   general, but not one statistic for our models: that is the question of the study.
2. Keep the reference that simulates and fits again.
3. Say on the help page, prominently, that a factor that is not normal makes good items look bad, and that many flagged items
   in a short scale point to the factor rather than to the items. Consider a check of the factor from the same simulated
   datasets, shown as a warning.
4. Say that flags are relative, and recommend to start with the item with the smallest p-value.
5. Show the RMSD with its value under the model, and give no fixed cut-off.
6. Do not name the form of the misfit from a component of a smooth test; point to `item_fit_plot()`.

## What no work answers

- Level and power for continuous items, for WLSMV, and for scales with 3 to 6 items after estimating the parameters.
- Whether a statistic can be made insensitive to a skewed factor without losing the power to find a curved item.
- Whether a stepwise procedure finds the right items if several misfit.
- Tests of single items in models with several factors, cross-loadings, correlated errors, a second-order or bifactor
  structure, or several groups with constraints.
