# Person fit: what the literature says for a planned function

Notes for a function that tests how well the responses of single persons fit a lavaan model. The
function does not exist yet and nothing here is decided; the open points are listed in
`dev/decisions.md`, "Open questions". Single articles: `dev/sources.md`, section F.

**How far this is checked.** The 21 articles were read in full by subagents in December 2026. The
formulas marked (checked) and a sample of the reported numbers were compared with the PDFs a second time.
Before a formula goes into code, read it in the article. "(inference)" marks conclusions that no
article states.

## Statistic: residual-based Mahalanobis distance

With $p$ items, $q$ factors, Bartlett scores $\hat f_i$ and residuals $\hat e_i = x_i - \mu - \Lambda\hat f_i$
(Yuan & Hayashi, 2010, Eqs. 3-4, p. 337; Eqs. 10-12, pp. 338-339, checked):

$$d_{ri}^2 = (L\hat e_i)'(L\Omega_{\hat e}L')^{-1}(L\hat e_i), \qquad
\Omega_{\hat e} = \Theta - \Lambda(\Lambda'\Theta^{-1}\Lambda)^{-1}\Lambda'$$

$$d_{fi}^2 = \hat f_i'\,\Omega_{\hat f}^{-1}\hat f_i, \qquad
\Omega_{\hat f} = \Delta + (\Lambda'\Theta^{-1}\Lambda)^{-1}, \quad \Delta = \mathrm{Cov}(f_i)$$

- $d_r$ is large if the responses do not follow the model, $d_f$ if the factor scores are extreme. The
  total distance mixes the two. Yuan, Fung & Reise (2004, p. 163) prefer $d_r$ for this reason.
- Regression scores do not separate them (Yuan & Hayashi, 2010, p. 338, checked).
- With one factor and uncorrelated errors, $d_r^2$ is the statistic *lco* of Ferrando (2010, Eq. 11,
  p. 223); the proof is in Mansolf & Reise (2018, pp. 99-100).
- Ordinal items: Mansolf & Reise (2018, Eq. 9, p. 89, checked) take the expected distance of the latent
  responses over the region of the observed response pattern.

lavaan 0.7-4 computes both distances: `attr(lavPredict(fit, type =, method = "ML", mdist = TRUE), "mdist")`
with `type = "resid"` ($d_r^2$) and `type = "lv"` ($d_f^2$). Checked on 2026-12-29 with a three-factor CFA of
the Holzinger-Swineford data: both agree with the equations above, and
$d_r^2 + d_f^2 = (x-\mu)'\Sigma^{-1}(x-\mu)$, to 1e-13. For ordinal items its code averages the *squared*
distance by Monte Carlo (`mdist_draws = 2000`); the notation of the article leaves open whether the distance
or its square is averaged. The values depend on the random seed.

## Reference distribution

**Continuous items.** $d_r^2 \sim \chi^2_{p-q}$ for normal data and known parameters; with estimates this is an
approximation (Yuan & Hayashi, 2010, p. 339, checked). It breaks down for skewed items with few categories
that are analysed as continuous: the SD of *lco* was up to 2 to 3 times the expected one (Ferrando, 2010,
Table 1, p. 230), and 16.95 instead of 8.25 in real data (p. 231).

**Ordinal items.** The expected distance varies less than chi-square, so chi-square flags too few persons
(Mansolf & Reise, 2018, pp. 92-94). The sources disagree about the remedy:

- Mansolf & Reise (p. 97, checked) prefer the chi-square critical values. With a few uninformative items,
  a critical value from the null distribution would flag patterns that are hardly worse than the others. They
  add that a proper Type I error rate requires a simulated critical value.
- Reise & Widaman (1999, p. 19), Meijer & Sijtsma (2001, pp. 117, 129), Sinharay (2016b) and `PerFit`
  (Tendeiro et al., 2016, p. 15) use or recommend simulated references for likelihood-based statistics.

**From which persons to simulate.** This is the main open question about the plan.

| Reference | Used by | Property |
|---|---|---|
| Persons from the fitted population | none of the articles for this statistic | right level on average only (inference) |
| Replicates at or around the score of the person, scored again | Sinharay (2016b, p. 68), Hong, Monroe & Falk (2020, note 3, p. 440), Conijn et al. (2014, p. 124) | aims at the level for each trait value |
| Posterior predictive | Glas & Meijer (2003, p. 223) | about .03 at the level .05 with n of 400 or more, far too liberal with n = 100 (Tables 1-2, p. 225) |

For continuous normal items the question does not arise, because the Bartlett residuals do not depend on the
factor (inference). For ordinal items the level has to be examined **by trait value**. Even replicates at the
person's score drift with 10 items (Sinharay, 2016b, Figure 1, p. 71), and overall rates hide deviations: with
a wrong model the overall rate was at most .080, but up to about .27 at extreme trait values (Hong, Monroe &
Falk, 2020, Table 3, p. 430; p. 433).

## Several factors

- One statistic over all items is the usual way (Drasgow et al., 1991; Hong, Lin & Cheng, 2021), but it
  can miss misfit in a single scale. Conijn et al. (2014, Table 1, p. 126; p. 127) recommend the overall
  statistic together with one per scale, corrected by Benjamini-Hochberg within the person. With 30 items
  and one scale answered at random, this found .55 of the persons, the overall statistic .32.
- With simple structure and uncorrelated errors, $d_r^2$ splits exactly into one part per factor with
  $p_s - 1$ degrees of freedom (inference). The parts would cost almost nothing.
- $d_r$ does not use the correlations of the factors, so an unlikely combination of factor scores shows
  only in $d_f$ (inference).
- Structural models: latent disturbances can count as factors or as errors, with different degrees of freedom
  and different flagged persons (Yuan & Hayashi, 2010, pp. 340-341).

## Aberrant persons in the sample

- They bias the estimates and hide themselves. With 10-20% random responders, discriminations were about 13%
  too low (Braeken & van Laar, 2026, p. 123). With 30% aberrant persons the Type I error at the level .05 was
  .00-.01 (Conijn et al., 2014, Table 1, p. 126). A reference simulated from these estimates inherits the bias.
- Yuan & Hayashi (2010, pp. 347-348) therefore advise robust estimates. Mansolf & Reise (2018, p. 95) knew of
  no robust estimator for ordinal items. Removing flagged persons and fitting again is an old
  suggestion without a guarantee (Braeken & van Laar, 2026, p. 113).

## Power, and what the statistic misses

- Power is low on short scales. 5-point items treated as continuous, answers at random on 20% of the items:
  .09 to .23 with 10 items and .19 to .42 with 30, at the level .05 (Ferrando, 2010, Table 2, p. 231, checked).
- Real careless responding is harder to find than simulated random answers (Niessen et al., 2016, p. 8).
- The same answer to every item is another kind of carelessness. The Mahalanobis distance of the raw items
  correlated -.4 with the longest string (Niessen et al., 2016, Table 4, p. 8), so $d_r$ should not be expected
  to find it (inference).

## Alternative: $l_z^*$

A closed form without simulation, with a good level at .05 for each trait value from 12 polytomous items
(.044-.056; Sinharay, 2016a, Table 2, p. 1006, checked), but too liberal at .01. It covers ordinal items
only; no article covers models that mix continuous and ordinal items. For ordinal items, $l_z$ and the
residual distance correlated beyond -.95 (Mansolf & Reise, 2018, p. 94). Do not copy the formulas without a
check: the divisor 12 in Gorney (2024, Eq. 16) and the factor $\sqrt p$ in Hong, Lin & Cheng (2021, Eq. 44) look
wrong or inconsistent (inference).

## Consequences for the function and its help page

1. Take $d_r^2$ from lavaan; no own statistic is needed.
2. The plot of $d_r$ against $d_f$ (Yuan & Hayashi, 2010, p. 339) can use `type = "lv"` directly.
3. For follow-up, show the standardized residuals of the items of a person (Ferrando, 2010, Eqs. 21-22, p. 225;
   Yuan & Hayashi, 2010, p. 347).
4. The help page should say: check the model and the items first (Meijer & Tendeiro, 2012, p. 759); a flag does
   not give the reason and is no ground for removing a person (Niessen et al., 2016, p. 10); person misfit and
   influence on the results are different things (Pek & MacCallum, 2011, pp. 225-226); power is low on short
   scales; repeated identical answers are not covered.

## What a simulation study has to answer

- Level overall **and by trait value**: chi-square, persons from the population, replicates at the
  person's score.
- Level and power by number of items, categories and factors; overall statistic against one per factor.
- Skewed items that are analysed as continuous; non-normal latent variables.
- Mixed items, several groups and missing data: in no article for this statistic.
- Shares of aberrant persons from 0 to 20-30%, and kinds other than uniform random answers.

## Works not yet in `sources/`

All were found in the reference lists of the articles and exist in the Scite database; none has been read.

| Work | Why | Priority |
|---|---|---|
| de la Torre & Deng (2008), *J. Educ. Meas.*, 45, 159-177, https://doi.org/10.1111/j.1745-3984.2008.00058.x | the original reference with replicates at the person's score | high |
| Ferrando (2007), *Multivar. Behav. Res.*, 42, 481-507, https://doi.org/10.1080/00273170701382583 | derivation of *lco* and its distribution with estimated parameters | high |
| Ferrando (2009), *Struct. Equ. Modeling*, 16, 109-133, https://doi.org/10.1080/10705510802561352 | the same for several factors | high |
| Yuan & Zhong (2008), *Sociol. Methodol.*, 38, 329-368, https://doi.org/10.1111/j.1467-9531.2008.00198.x | general theory of $d_r$ and $d_f$ with several factors | high |
| Zhang & Walker (2008), *Appl. Psychol. Meas.*, 32, 466-479, https://doi.org/10.1177/0146621607307692 | missing data | high |
| van Krimpen-Stoop & Meijer (1999), *Appl. Psychol. Meas.*, 23, 327-345, https://doi.org/10.1177/01466219922031446 | simulated null distributions with estimated scores | medium |
| Zijlstra, van der Ark & Sijtsma (2011), *J. Educ. Behav. Stat.*, 36, 186-212, https://doi.org/10.3102/1076998610366263 | outliers in questionnaires, whether to remove them | medium |
| Meade & Craig (2012), *Psychol. Methods*, 17, 437-455, https://doi.org/10.1037/a0028085 | standard reference on careless responding | medium |
| Drasgow, Levine & Williams (1985), https://doi.org/10.1111/j.2044-8317.1985.tb00817.x; Molenaar & Hoijtink (1990), https://doi.org/10.1007/BF02294745; Albers, Meijer & Tendeiro (2016), https://doi.org/10.1177/0146621615622832 | formulas of $l_z$ and its corrections | only if $l_z^*$ is implemented |
