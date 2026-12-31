# Person fit: what the literature says for `person_fit()`

Notes for the function `person_fit()`, which tests how well the responses of single persons fit a lavaan model. They
were written before the function. What is decided about it is in `dev/decisions.md`, entries 70 to 77, 79 to 84, 87, 89 to 92, 94 and 96, and what
is open is listed there under "Open questions". Single articles: `dev/sources.md`, sections F1 to F3. "The study" is our simulation
study `dev/simulations/person-fit/`; its results are in its `README.md`.

**How far this is checked.** 63 articles were read in full in December 2026, 62 of them by subagents. The
formulas and passages marked (checked) and a sample of the reported numbers were compared with the PDFs a
second time. Before a formula goes into code, read it in the article. "(inference)" marks conclusions that no
article states.

## Statistic: residual-based Mahalanobis distance

With $p$ items, $q$ factors, Bartlett scores $\hat f_i$ and residuals $\hat e_i = x_i - \mu - \Lambda\hat f_i$
(Yuan & Hayashi, 2010, Eqs. 3-4, p. 337; Eqs. 10-12, pp. 338-339, checked; the same $d_r$ in Yuan & Zhong, 2008,
p. 341, checked):

$$d_{ri}^2 = (L\hat e_i)'(L\Omega_{\hat e}L')^{-1}(L\hat e_i), \qquad
\Omega_{\hat e} = \Theta - \Lambda(\Lambda'\Theta^{-1}\Lambda)^{-1}\Lambda'$$

$$d_{fi}^2 = \hat f_i'\,\Omega_{\hat f}^{-1}\hat f_i, \qquad
\Omega_{\hat f} = \Delta + (\Lambda'\Theta^{-1}\Lambda)^{-1}, \quad \Delta = \mathrm{Cov}(f_i)$$

- $d_r$ is large if the responses do not follow the model, $d_f$ if the factor scores are extreme. The
  total distance mixes the two. Yuan, Fung & Reise (2004, p. 163) prefer $d_r$ for this reason. The case-wise
  likelihood is the total distance plus a constant (Coffman & Millsap, 2006, Eq. 16, p. 6), so it also flags
  persons who are only extreme.
- Regression scores do not separate them (Yuan & Hayashi, 2010, p. 338, checked; Yuan & Zhong, 2008, p. 342). With one
  factor, the distance of the residuals from regression scores equals the total distance (Schuster & Lübbe, 2020,
  pp. 167-168).
- With uncorrelated errors, $d_r^2$ is the statistic *lco* of Ferrando for one factor (2007, Eq. 10, p. 488; 2010,
  Eq. 11, p. 223; proof in Mansolf & Reise, 2018, pp. 99-100) and *M-lco* for several (2009, Eq. 4, p. 112).
- Ordinal items: Mansolf & Reise (2018, Eq. 9, p. 89, checked) take the expected distance of the latent
  responses over the region of the observed response pattern.

lavaan 0.7-4 computes both distances: `attr(lavPredict(fit, type =, method = "ML", mdist = TRUE), "mdist")`
with `type = "resid"` ($d_r^2$) and `type = "lv"` ($d_f^2$). Checked on 2026-12-29 with a three-factor CFA of
the Holzinger-Swineford data: both agree with the equations above, and
$d_r^2 + d_f^2 = (x-\mu)'\Sigma^{-1}(x-\mu)$, to 1e-13. For ordinal items its code averages the *squared*
distance by Monte Carlo (`mdist_draws = 2000`); the notation of the article leaves open whether the distance
or its square is averaged. The values depend on the random seed: in samples of 300 persons, two seeds changed the distance of single persons by up to .75.
If the errors are uncorrelated and every item loads on one factor, the average can be computed exactly, more than 100 times faster
(`pf_distance()` in `dev/simulations/person-fit/common.R`; `design_checks.log` there, sections 1 and 4). With `newdata`,
lavaan stops if a category of an item does not occur in it, so observed and simulated persons have to be scored in one call.
The function has to fix `method = "ML"`: with
`method = "regression"` lavaan 0.7-4 returned neither the residual nor the total distance for the same CFA (checked).

## Reference distribution

**Continuous items.** $d_r^2 \sim \chi^2_{p-q}$ for normal data and known parameters; with estimates this is an
approximation (Yuan & Hayashi, 2010, p. 339, checked; derivation in Ferrando, 2007, pp. 506-507, and 2009,
pp. 132-133). For known parameters it holds exactly and for every trait value, because the Bartlett residuals
do not depend on the factors (inference). In simulations with non-skewed 5-point items and N from 200 to 1,000,
means and variances were close to theory also with estimated parameters (Ferrando, 2007, Tables 2-3, pp. 495-496;
2009, Table 7, p. 124), but neither article reports a rejection rate.

Block et al. (2025, Table 3, p. 1135, checked) simulated 100,000 persons from a four-factor model of 10 subtests with
known parameters: 5.05% were rejected at .05, mean and variance were 6.00 and 12.04 with 6 degrees of freedom. In the real
norm sample of 2,200 persons it was 6.5%, with a variance of 15.89.

It breaks down for skewed items with few categories that are analysed as continuous: the SD of *lco* was up to 2
to 3 times the expected one (Ferrando, 2010, Table 1, p. 230), 16.95 instead of 8.25 in real data (p. 231). With a
skewness of -0.75 the variance of *M-lco* was about 1.4 to 2.2 times the expected one (Ferrando, 2009, Tables 4, 6
and 8; the text on p. 121, checked, calls the fit still acceptable).

**Ordinal items.** The expected distance varies less than chi-square, so chi-square flags too few persons
(Mansolf & Reise, 2018, pp. 92-94). The sources disagree about the remedy:

- Mansolf & Reise (p. 97, checked) prefer the chi-square critical values. With a few uninformative items,
  a critical value from the null distribution would flag patterns that are hardly worse than the others. They
  add that a proper Type I error rate requires a simulated critical value.
- Reise et al. (2016, p. 834, checked) advise the bootstrap if error rates matter, especially for ordinal data,
  but would rather use the distances as guidelines than as tests. Reise & Widaman (1999, p. 19), Meijer & Sijtsma
  (2001, pp. 117, 129), Tendeiro & Meijer (2014, p. 255), Sinharay (2016b) and `PerFit` (Tendeiro et al., 2016,
  p. 15) use or recommend simulated references for other statistics.

**From which persons to simulate.** The literature does not settle this; it was the main question of the study.

| Reference | Used by | Property |
|---|---|---|
| Persons from the fitted population | none of the articles for this statistic | right level on average only. Molenaar & Hoijtink (1990, p. 102, checked) object: it confuses an unusual trait value with an unusual pattern |
| Replicates at the person's estimate, not scored again | van Krimpen-Stoop & Meijer (1999, p. 338, checked) | ignores that the trait is estimated. For another statistic this gave a level of .004-.014 instead of .05 (Glas & Dagohoy, 2007, Table 1, p. 167, checked) |
| Replicates around the person's score, scored again | de la Torre & Deng (2008, p. 163, checked), Sinharay (2016b, p. 68), Hong, Monroe & Falk (2020, note 3, p. 440), Conijn et al. (2014, p. 124) | aims at the level for each trait value: .019-.061 at .05 with 10, 30 or 50 binary items (de la Torre & Deng, Table 3, pp. 167-168) |
| Conditional on the sufficient total score | Molenaar & Hoijtink (1990, pp. 93-102) | free of the trait and its distribution, but exact only in the Rasch model. For other models they suggest groups of persons with similar estimates (p. 105, checked) |
| Posterior predictive | Glas & Meijer (2003, p. 223); theory in Gelman et al. (1996) | about .03 at the level .05 with n of 400 or more, far too liberal with n = 100 (Tables 1-2, p. 225) |

- de la Torre & Deng first undo the shrinkage of the score and draw the trait of every replicate from an
  approximate posterior around it. The formula is for one factor with a standard normal prior (Eqs. 5-6, p. 163,
  checked). lavaan's default scores for ordinal items (EBM) shrink too.
- **A cheaper candidate (inference, not in any article):** draw one large sample of persons from the fitted model,
  score it once, and compare each observed person with the simulated persons who have similar factor scores. This is
  the grouping of Molenaar & Hoijtink applied to one shared reference. With few answer patterns it fails, because
  similar persons mostly have the same answers. It works better to standardize the distances of all simulated persons
  by their mean and SD at the same scores. In the study this reference (`scaled`) kept the level in 25 of 26 designs
  with known and in all 30 cells with estimated parameters, more than replicates around the score (19 and 25), from
  the posterior (19 and 24), all simulated persons (12 and 18) and chi-square (none).
- For ordinal items the level has to be examined **by trait value**. Even replicates at the person's score drift
  with 10 items (Sinharay, 2016b, Figure 1, p. 71), and overall rates hide deviations: with a wrong model the
  overall rate was at most .080, but up to about .27 at extreme trait values (Hong, Monroe & Falk, 2020, Table 3,
  p. 430; p. 433).
- Item parameters fixed at their estimates matter much less than the estimated trait (Molenaar & Hoijtink, 1990,
  pp. 103-104; Glas & Dagohoy, 2007, p. 175), as long as they do not come from a small sample.

## Several factors

- One statistic over all items is the usual way (Drasgow et al., 1991; Hong, Lin & Cheng, 2021), but it
  can miss misfit in a single scale. Conijn et al. (2014, Table 1, p. 126; p. 127) recommend the overall
  statistic together with one per scale, corrected by Benjamini-Hochberg within the person. With 30 items
  and one scale answered at random, this found .55 of the persons, the overall statistic .32.
- For independent clusters (every item on one factor, uncorrelated errors), the statistic splits exactly into one
  part per factor, each chi-square with $p_s - 1$ degrees of freedom (Ferrando, 2009, Eq. 5, p. 113, checked). The article
  studies neither their power nor a correction for several tests.
- $d_r$ does not use the correlations of the factors, so an unlikely combination of factor scores shows
  only in $d_f$ (inference).
- Structural models: latent disturbances can count as factors or as errors, with different degrees of freedom
  and different flagged persons (Yuan & Hayashi, 2010, pp. 340-341; Yuan & Zhong, 2008, pp. 363-366).

## Missing data

**Continuous items.** The distance over the observed items has $p_i - q$ degrees of freedom, which differ between persons.
Block et al. (2025, Table 3, p. 1135, checked) used exactly this with `lavPredict(mdist = TRUE)` and simulated the missing
patterns of real patients: with 6 to 9 of 10 subtests, 5.00 to 5.02% were rejected at .05. With 8, 7 and 6 subtests 98, 75 and
79% of the persons had a value; for the others mostly a factor with two indicators lacked data (p. 1134). The parameters were
known; they did not study power.

Checked on 2026-12-29 in lavaan 0.7-4 (three factors, nine items, 0 to 4 items missing completely at random, N = 4,000,
FIML): if a person has at least one item of every factor, the values equal the equations above for the observed items, and
5.2% were rejected at .05. **If all items of a factor are missing, lavaan returns the distance 0, not `NA`.** Such a person
would look like a perfect fit. The function has to return `NA` for them, or compute the distance over the other factors
itself.

**Ordinal items.** No article found. For them lavaan 0.7-4 does something else than for continuous items: it returns
the distance over **all** items, with the missing answers averaged out, not the one over the observed items (checked,
`dev/simulations/person-fit/design_checks.log`, section 2). Its mean is $p - q$ whatever is missing, so chi-square
with $p_i - q$ degrees of freedom does not belong to it. Given which items are missing, it orders persons almost like
the distance over the observed items (rank correlations of .954 to 1.000). A person without any item of a factor gets
a usable value, not 0. A simulated reference has to take the missing answers into account (inference). In the study it
was enough to give every simulated person those of a random observed person, and to put the number of missing answers
per factor into the two models that standardize the distances.

**Other statistics.** Zhang & Walker (2008) compared four treatments of binary items missing completely at random. Using
only the observed items was best (p. 476, checked) and scoring missing answers as wrong was worst. Whatever the treatment,
persons with incomplete answers were flagged more often (p. 478, checked). The article gives areas under ROC curves, no
rejection rates.

## Aberrant persons in the sample

- They bias the estimates and hide themselves (masking; Rousseeuw & van Zomeren, 1990, p. 633). With 10-20%
  random responders, discriminations were about 13% too low (Braeken & van Laar, 2026, p. 123). With 30% aberrant
  persons the Type I error at the level .05 was .00-.01 (Conijn et al., 2014, Table 1, p. 126). A reference
  simulated from these estimates inherits the bias.
- The distance of the raw items suffers most: with 10, 20 and 30% of the persons answering all items at random, it
  found .80, .26 and .02 of them (Hong, Steedle & Cheng, 2020, Table 5, p. 324). It estimates mean and covariance from
  the same sample, while $l_z$ got the true item parameters in that study, so the two are not comparable. In the study
  $d_r$ found .83 to .89 of the persons who answered 12 items with five categories at random if they were 5% of the
  sample, .62 to .69 if they were 20%, and .49 to .55 if they were 30%.
- Outliers and bad leverage cases distort estimates and the test statistic, good leverage cases hardly change it
  (Yuan & Zhong, 2008, pp. 335-336). One outlier in 50 cases raised T from 2.70 to 16.69 with 8 degrees of freedom
  (Yuan & Bentler, 2000, Table 5, p. 53).
- Yuan & Hayashi (2010, pp. 347-348) and Yuan & Zhong (2008) therefore use robust estimates. Mansolf & Reise (2018,
  p. 95) knew of no robust estimator for ordinal items. Removing flagged persons and fitting again is an old
  suggestion without a guarantee (Braeken & van Laar, 2026, p. 113). Removing single conspicuous answers helped
  $l_z$ for binary items, but let the level rise to .35 in some conditions (Qiu et al., 2024, Table 3, p. 72).
- The best evidence for fitting again is Patton et al. (2019), for $l_z^*$ and 40 binary items: fit without the
  flagged persons, test **all** persons again, repeat until the flags are stable. With 30% of persons answering at
  random, false positives rose from .005 to .065 (level .05) and detection from .76 to above .99 (Table 1, p. 316,
  checked). With less extreme carelessness detection reached only .44 to .46 (Table 2, p. 330, checked). With 10%
  careless persons the procedure flagged too many. In the study, with $d_r$ and without the persons with p <= .01, it
  did not (at most .055), and with 30% random answers it found .81 to .84 instead of .48 to .52.
- Whether removal helps depends on the kind of carelessness. It reduced the bias of alpha and of a validity correlation under
  random answers, but usually not under faking or extreme responding (Zijlstra et al., 2011, Table 2, p. 203; p. 205). The
  change in global fit
  after removal is no evidence of correct detection (inference; compare Beck et al., 2019, p. 384).

## Power, and what the statistic misses

- Power is low on short scales. 5-point items treated as continuous, answers at random on 20% of the items:
  .09 to .23 with 10 items and .19 to .42 with 30, at the level .05 (Ferrando, 2010, Table 2, p. 231, checked).
  With 10 to 24 items on 2 to 4 factors: .15 to .27 (Ferrando, 2009, Tables 3-4, p. 120). For ordinal items on 12-item
  scales other statistics found .40 to .61 of the persons with half of the answers random (Emons, 2008, Table 2, p. 236,
  checked).
- **It depends on how careless persons answer.** The raw-item distance found almost all persons with uniform random
  answers, but almost none who gave random answers around the midpoint to all items, and .23 to .49 of those who did
  so to a quarter of them (Meade & Craig, 2012, Tables 10-11, pp. 449-450, the latter checked).
  Real careless responding is harder to find than simulated random answers (Niessen et al., 2016, p. 8).
- The same answer to every item is another kind of carelessness. The raw-item distance found at most .14 of such
  persons, the longest string all of them (Hong, Steedle & Cheng, 2020, Table 5, p. 324). Its correlation with the
  longest string was -.4 in one study (Niessen et al., 2016, Table 4, p. 8) and .22 in another (Meade & Craig, 2012,
  Table 4, p. 444). So a large $d_r$ should not be expected to show it (inference).
- An unusually **small** distance may point to it. In real data small misfit overlapped with long strings (phi about .5; Jones
  et al., 2023, Table 6, p. 380), but that is agreement with another index, not a detection rate, and in their simulation the
  groups hardly differed (Table 5, p. 379: .11 to .15). It depends on the items being keyed in one direction (inference), and
  very consistent attentive persons have small values too. The longest string found almost all of them (AUC .999, Figure 1,
  p. 375), so the help page should point to it.
- Reversed answers to all of 12 items are hard to find with any of the statistics compared by Emons (2008, Table 4, p. 239:
  .17 to .26 at the level .05, checked). An extreme response style on all 12 items was found more often: .30 to .55 with 3
  and .46 to .73 with 5 categories; on half of the items only .12 to .32 (Table 3, p. 237, checked).
- In real data with one instructed item as the criterion, the areas under the curve were only .51 to .66 for all statistics
  (Beck et al., 2019, p. 380; no residual distance among them).

## Response styles

Persons with a response style attend to the items but use the scale in their own way: they prefer the end categories, avoid them,
or agree or disagree whatever the item says (Kline, 2023, pp. 396-397). Arias et al. (2024) also call answers that ignore the
content response styles; here such persons count as careless.

- **A flag does not mean carelessness.** In real data (IPIP-50, N = 6250) the number of end categories a person chose
  explained most of what could be explained of $l_z$ (summed over the scales): R² rose from .06 to .52 when it was added to twelve other variables
  (Conijn et al., 2014, Table 3, p. 130; p. 131).
- **Extreme answers** change the spread of the residuals, not their order. A mean-square residual close to ours was
  therefore better at finding them than correlations between the answers and the item means (Ferrando et al., 2016, pp. 5,
  7).
- **Agreement** can be separated from the trait only if some items are worded negatively (Reise et al., 2016, p. 818). It
  then shows as a difference between the residuals of the positively and the negatively worded items (Ferrando, 2010, p.
  220).
- **Faking and social desirability** show on the items they concern (Ferrando, 2010, p. 220). The Mahalanobis distance of
  the answers found only .03 to .09 of such persons (Zijlstra et al., 2011, Table 1, p. 199); it is not the residual
  distance.
- **Exact rates of the residual distance** for six items: `dev/simulations/person-fit/README.md`, "Response styles" and
  "Careless persons who prefer some categories". Persons who avoid the ends are never flagged, and a preference for the
  middle category is hardly ever found. The same holds for agreement and for identical answers to all items if all items
  are worded in one direction.
- **How strong are styles?** The preference for the end categories differs much between people. Its variance was 1.02 on
  the logit scale in 50 Big Five items, whose traits had .54 to 1.20 (Plieninger, 2017, pp. 46-47, checked). For ordinal
  items in the factor model this means thresholds stretched by about exp(-.4 v), v standard normal (`design_checks.log` of
  the study, section 9). Agreement is weaker and differs between questionnaires: a variance of .14 in the same data; 10 to
  13% of the variance of the items in a test of optimism (Maydeu-Olivares & Coffman, 2006, p. 353); .04 to .05 in the
  BFI-2 (Martins et al., 2023; only an excerpt read).
- **A few careless persons can look like a style of everybody.** In a Dutch sample with the revised test of optimism, a
  random intercept took 20% of the common variance. After 6.5% of the persons had been flagged by a mixture model and
  removed it was 6%, and the RMSEA of the one-factor model fell from .162 to .063 (Arias et al., 2024, Table 6, p. 3253;
  p. 3254). The persons were chosen by a model that looks for this pattern, so a part of the change is not surprising
  (inference).
- **Do styles bias the results?** Hardly, if they are unrelated to the trait: on average, alpha and correlations between
  scales change by about .01, rarely by more than .05; much more if they are related (Plieninger, 2017, p. 40; Tables 1-2,
  pp. 41, 43). In the data above the correlations were -.19 to .11 (p. 47). So a style alone is no reason to remove a
  person (inference).
- **Styles can be modelled instead**, so that the test finds what is left (Ferrando et al., 2016, p. 11): agreement by a
  random intercept, i.e. one more factor whose loadings are all 1, or -1 for recoded items (Maydeu-Olivares & Coffman,
  2006, pp. 349, 362).

## Alternatives

**$l_z^*$.** A closed form without simulation, with a good level at .05 for each trait value from 12 polytomous items
(.044-.056; Sinharay, 2016a, Table 2, p. 1006, checked), but too liberal at .01. With 8 binary and 4 three-category
items it reached about .08 at the level .05 for a high trait value (Sinharay, 2018, Figure 2, p. 375, read from the
figure). For binary items Gorney, Sinharay & Eckerly (2024, p. 585) recommend a skewness correction at levels below
.10. "Mixed format" means binary and polytomous items in all these articles; none mixes continuous and ordinal items.
For ordinal items, $l_z$ and the residual distance correlated beyond -.95 (Mansolf & Reise, 2018, p. 94).

Do not copy the formulas without a check. The factor $\sqrt p$ in Hong, Lin & Cheng (2021, Eq. 44) looks like an error:
Albers et al. (2016, p. 279) have no such factor (inference). The divisor 12 in the Cornish-Fisher correction of Gorney
(2024, Eq. 16) is no misprint, because Gorney, Sinharay & Eckerly (2024, Eqs. 20 and 25, and their R code) use it too, but
the usual expansion has 6 (inference). Magis et al. (2012) have a wrong sign in Eq. 40 (inference); their worked example
(p. 73) can serve as a test value.

**Nonparametric statistics** (Guttman errors, $U3$, $H^T$). They often did as well as or better than $l_z$ (Karabatsos,
2003, p. 287; Emons, 2008; Tendeiro & Meijer, 2014, pp. 250-252), but these comparisons do not cover a residual distance,
continuous items or several factors. Two of them were not made at equal levels: Karabatsos reports only areas under ROC
curves, and in Tendeiro & Meijer $l_z^*$ had about 2% false positives against 5 to 6% for the others. They do not depend on
the fitted model, which is what `person_fit()` is about (inference).

**Targeted tests.** A score test asks whether the trait is the same in two sets of items (Glas & Dagohoy, 2007, Eqs. 5-10,
pp. 162-164; Klauer & Rettig, 1990, Eq. 1, pp. 197-198). It has one degree of freedom per additional set. It needs a
hypothesis about the sets and does not replace a global statistic.

**Mixture model.** Arias et al. (2024) fit two latent classes to the whole sample; in the careless one all items have the
same intercept and the same loading (p. 3244). With 14 items, half of them worded negatively, this found .60 to .86 of the
careless persons at a specificity of .96 to .99 (Table 4, p. 3249). Without negatively worded items it is no alternative:
.40 to .74 were found, and in data without any careless person 13% were flagged, mostly with scores above the mean (Table
5, p. 3250; p. 3251). The five kinds of careless persons were mixed, and results by kind are not reported. It needs
software for mixture models (Mplus in the article).

**Existing software.** The R package `semdiag` draws the plot of $d_r$ against $d_f$ and the Q-Q plot, with robust estimates
(Yuan & Zhang, 2012, pp. 688-696). It needs EQS syntax or the package `sem`. The article does not mention ordinal items or
missing data. New in lavDiag would be: lavaan fits, ordinal and mixed items, a simulated reference.

## Follow-up of a flagged person

1. Standardized residuals of the items (Ferrando, 2010, Eqs. 21-22, p. 225; Yuan & Hayashi, 2010, p. 347). For ordinal
   items, observed minus expected score divided by the model standard deviation (Ferrando & Lorenzo-Seva, 2016, Eqs. 2
   and 15, pp. 473 and 478); the normal reference is a poor approximation there (p. 478).
2. Observed against expected answers with a regression line; a flat or negative slope is read as random or reversed
   answers (Ferrando & Lorenzo-Seva, 2016, pp. 474-475). How well this names the kind of misfit has not been studied.
3. A person-response function over items ordered by difficulty (Emons, Sijtsma & Meijer, 2005). It is descriptive, was
   shown for 45 to 65 binary items, and Eq. 12 (p. 111) counts the wrong pairs (inference).

## Consequences for the function and its help page

1. The statistic is $d_r^2$, as in lavaan with `method = "ML"`. lavDiag computes it itself, because lavaan needs minutes for
   the simulated persons and is wrong in some cases (`dev/decisions.md`, entry 80).
2. The plot of $d_r$ against $d_f$ (Yuan & Hayashi, 2010, p. 339) can use `type = "lv"` directly.
3. For continuous items chi-square with $p - q$ degrees of freedom; for ordinal and mixed items a simulated reference
   in which every simulated person is scored again: by default the one with standardized distances, on request all
   simulated persons (`dev/decisions.md`, entries 70 and 72). If ordinal items are analysed as continuous, the
   function warns (entry 71). One test over all factors, no correction over persons by default, fitting again without
   the flagged persons as an option, missing answers: entries 73 to 76.
4. The help page should say: check the model and the items first (Meijer & Tendeiro, 2012, p. 759); a flag does
   not give the reason and is no ground for removing a person (Niessen et al., 2016, p. 10; Molenaar & Hoijtink, 1990,
   p. 102, checked); person misfit and influence on the results are different things (Pek & MacCallum, 2011, pp. 225-226;
   Sterba & Pek, 2012, p. 583); who is flagged depends on the number of factors (Reise et al., 2016, pp. 825-827); power is
   low on short scales; repeated identical answers are not covered.

## What a simulation study has to answer

The design that follows from this list is in `dev/simulations/person-fit/README.md`. All of it has been run except
several groups, which the tests of the package have to check.

- Level overall **and by trait value**: chi-square, persons from the population, simulated persons with similar
  scores, replicates at the person's score that are scored again.
- Level and power by number of items, categories and factors; overall statistic against one per factor.
- Skewed items that are analysed as continuous; non-normal latent variables.
- Mixed items, several groups, and missing data with ordinal items: in no article for this statistic.
- Shares of aberrant persons from 0 to 30%, with the model estimated from the contaminated sample.
- Several kinds of careless answers: uniform random, around the midpoint, reversed, the same category, a preference for
  some categories, on some or all items.
- Response styles: what is flagged besides carelessness, and what is overlooked.
- One-pass flags against fitting again without the flagged persons.

Rupp (2013) reviews the designs of 2000-2010 and gives advice for ours: decide how many and which persons, how, how many and
which items are aberrant (p. 12); estimate from the contaminated data (p. 12); vary the share of aberrant persons, which few
studies did (p. 13); include short scales (p. 17) and non-normal traits (pp. 16-17); report by trait level (p. 19); set the
cut-offs so that the level holds before comparing power (pp. 19-20).

## Works not yet in `sources/`

The literature is sufficient to start the simulation study. Get these works only if a special question comes up. None has
been read in full; excerpts were read of the first four.

| Work | Question |
|---|---|
| Martins et al. (2023), https://doi.org/10.1590/1413-82712023280401 (open access) | size of agreement in the BFI-2 |
| Curran & Denison (2019, preprint), https://doi.org/10.31234/osf.io/ge6fa | do simulated careless answers resemble real ones? |
| Steinmann, Strietholt & Braeken (2022), https://doi.org/10.1037/met0000392 | share of persons who answer negatively worded items inconsistently (7 to 20% in five samples of pupils) |
| Nazari, Leite & Huggins-Manley (2023), https://doi.org/10.1177/00131644221129577 (open access) | person fit and social desirability, binary items |
| Woods (2006), https://doi.org/10.1007/s10862-005-9004-7 | effect of careless persons on a one-factor CFA |
| Kim, Reise & Bentler (2018), https://doi.org/10.1080/10705511.2017.1379881; Mavridis & Moustaki (2008), https://doi.org/10.1080/00273170802285909; Hong & Cheng (2019), https://doi.org/10.3758/s13428-018-1150-4 | robust estimation, masking |
| Sijtsma & Meijer (2001), https://doi.org/10.1007/bf02294835 | plot of the person-response function |
| Huang et al. (2012), https://doi.org/10.1007/s10869-011-9231-8 | more indices of careless responding |
| Drasgow, Levine & Williams (1985), https://doi.org/10.1111/j.2044-8317.1985.tb00817.x; Sinharay (2016), https://doi.org/10.1111/bmsp.12067 | $l_z^*$ |
