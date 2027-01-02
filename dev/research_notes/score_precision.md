# Precision of factor scores and sum scores: what the literature says

How precisely does a scale measure at a given value of the factor, if the person gets a factor score, and if the person gets
a sum score or an item mean? The answer is the basis for `score_precision()` (`dev/decisions.md`, entry 104). Files and citations of the
works are in `dev/sources.md`, section B. Nothing here is a decision.

**How far this is checked.** Nine works were read by subagents by the protocol in [README.md](README.md), the monograph of
Samejima (1969) and chapter 5 of Lord (1980) by the main session. Every equation in "Formulas" and every number in this
document was compared with the page of the PDF or computed again, except where a line says so.
The 17 works on estimated weights came on 2027-01-02 from three searches (one of our own, one by Gemini, one by ChatGPT, all
commissioned by the maintainer). Subagents read nine of them in full or in the parts named in the breakdowns, and the relevant parts of the
others; the main session compared with the PDF what the lines "Checked" name.
[`score_precision_checks.R`](score_precision_checks.R) computes published values again and tests the relations between the
definitions; "check 1" to "check 10" are its parts. "(inference)" marks what no work states.

## In short

1. **Yes, both can be computed from the fitted model**, for factor scores and for sum scores, and for ordinal items exactly as for
   binary ones.
2. **Show the precision on the scale of the factor.** The error in points of the sum score is small at the ends of the scale
   because nearly everybody gets the same answer there, not because the scale measures well. On the scale of the factor both kinds
   of scores can be compared.
3. **A sum score never has more information than the answers themselves** (Lord, 1980, Theorem 5.3.2, p. 71; Samejima, 1969,
   eq. 6-32, p. 45). The loss can be small: in our example with six ordinal items it is 9 to 17% (check 3).
4. **"Conditional reliability" has two definitions that contradict each other in shape.** The one of Nicewander is low at the ends
   of the scale, that of Raju et al. for sum scores is high there. Only the first answers our question, but its mean is not the
   reliability of the score.
5. **One published formula should not be used:** $`(I-1)/I`$ for maximum likelihood scores (see "Contradictions").
6. No work treats continuous or mixed items, several factors, or correlated errors at single values of the factor.
7. **With estimated parameters the sum score can be the more precise one.** All formulas below take the parameters as known. In a
   simulation with continuous items, factor scores were better with 400 persons, above all if the loadings differ much. With 30
   persons sum scores were better or equal, with 60 persons better for low loadings (Liu & Pek, 2026).
8. **No work has a tested correction for this.** The precision computed from the estimates is too high, the precision reached is lower than
   the best possible one, and the one published correction for factor scores (Budescu, 1983) removes only the first error. A correction that
   counts the loss twice has a proven model in the prediction of random effects, and came close in a pilot of ours. See "Estimated weights".

## Formulas

$`\eta`$ is the factor with variance $`\phi`$, $`P_{jk}(\eta)`$ the probability of category $`k`$ of item $`j`$, $`s_{jk}`$
the score of the category, and a prime a derivative by $`\eta`$. All formulas assume that the model is right and its
parameters are known. Those that add up items also assume that the items are independent given the factor.

| What | Formula | Source |
|---|---|---|
| Information of the answers (factor scores) | $`I(\eta)=\sum_j\sum_k P'_{jk}(\eta)^2/P_{jk}(\eta)`$ | Samejima (1969), eq. 6-8, p. 39 |
| Standard error of a maximum likelihood score | $`1/\sqrt{I(\eta)}`$, for long tests | Lord (1980), eq. 5-5 and Theorem 5.3.1, p. 71, asymptotic; Cheng & Yuan (2010), eq. 5, p. 282 |
| Expected sum score | $`\tau(\eta)=\sum_j\sum_k s_{jk}P_{jk}(\eta)`$ | Wang et al. (2000), eq. 3, p. 145; Nicewander (2018), eqs. 6 and 12, p. 353 |
| Error of the sum score in points (CSEM) | $`\sqrt{V(\eta)}`$, $`V(\eta)=\sum_j\left[\sum_k s_{jk}^2P_{jk}(\eta)-\tau_j(\eta)^2\right]`$ | Nicewander (2019), eqs. 1 and 2 and item 4, p. 6; Wang et al. (2000), eq. 4 |
| Information of the sum score | $`I_S(\eta)=\tau'(\eta)^2/V(\eta)`$ | Lord (1980), pp. 67 and 73 (eq. 5-13, binary items); Nicewander (2018), eq. 10, p. 353, any number of categories |
| Error of the sum score on the scale of the factor | $`1/\sqrt{I_S(\eta)}=\sqrt{V(\eta)}/\tau'(\eta)`$ | Nicewander (2019), eq. 4, p. 6 |
| Conditional reliability | $`I/(I+1)`$ with $`I`$ or $`I_S`$, for $`\phi=1`$; in general $`\phi I/(\phi I+1)`$ (inference) | Nicewander (2018), eqs. 22 and 30, pp. 353 and 354 |
| Reliability of the sum score as a whole | variance of $`\tau(\eta)`$ / (variance of $`\tau(\eta)`$ + mean of $`V(\eta)`$) | Wang et al. (2000), eqs. 8 and 10; the same value as Green & Yang (2009), eq. 21, p. 160 (check 2) |
| Reliability of EAP scores as a whole | variance of the scores / $`\phi`$ | Sung & Liu (2026), eq. 16, preprint p. 9 |
| Distribution of the sum score given the factor | recursion over the items | Thissen et al. (1995), eq. 16, p. 42; Wang et al. (2000), eqs. 6 and 7, p. 146 |
| Factor score and its SD for every sum score | mean and SD of the posterior distribution | Thissen et al. (1995), eqs. 7 and 8, p. 40 |

For a **continuous item** with loading $`\lambda`$ and residual variance $`\theta`$, the information is $`\lambda^2/\theta`$
at every value of the factor. It adds $`\lambda`$ to the slope and $`\theta`$ to the variance of a sum (inference). With
residual covariances, the information of all items is $`\lambda'\Theta^{-1}\lambda`$, whose inverse root is the standard
error that lavaan gives for Bartlett scores (check 6). Precision is then a flat line, and a plot is worthwhile for ordinal
and mixed models only.

### Scores from all items of the model

Regression and EAP scores of correlated factors also use the items of the other factors; ML and Bartlett scores do not if every item loads on
one factor. None of the works gives the precision of such scores for the models of lavDiag. What `score_precision()` computes as
`r2_all_items` is our own derivation (inference):

- **Continuous items:** the regression scores are $`\Phi\Lambda'\Sigma^{-1}(y-\mu)`$. Their covariance matrix and their covariances with the
  factors are both $`\Phi\Lambda'\Sigma^{-1}\Lambda\Phi`$, so the squared correlation of a score with its factor is the element on
  the diagonal divided by the variance of the factor.
- **Ordinal and mixed items:** for the mean of the posterior distribution, the variance of the scores divided by $`\phi`$ is one minus the mean
  posterior variance divided by $`\phi`$, as with one factor. The squared correlation as a ratio of these variances is in Liu et al.
  (2025, eq. 32).
- **The gain is never negative.** It is large for short or coarse scales with highly correlated factors: from .33 to .47 for three factors with
  three items of rare categories each and correlations of .9, but from .763 to .776 for two factors with four items of five categories, loadings of .7
  and a correlation of .5 (check 10).
- **At a given value of the factor** such scores are pulled toward the value that the other factors predict. Their precision there
  depends on the values of all factors, so one curve per factor does not describe it.
- The correlations of the factors count as known, like all other parameters.

## Two definitions of the information of a sum score

Lord and Nicewander use the slope and the variance of the sum, $`\tau'^2/V`$. Samejima (1969, eq. 6-28, p. 45) uses the
distribution of the sum, $`I^*=\sum_s P'_s(\eta)^2/P_s(\eta)`$. They are not the same:

```math
\frac{\tau'(\eta)^2}{V(\eta)}\;\le\;I^*(\eta)\;\le\;I(\eta)
```

Samejima proves the second part (eqs. 6-24 to 6-32, pp. 43 to 45) for every grouping of the answers, graded items included.
Lord (1980, Theorem 5.3.2, p. 71) proves that $`\tau'^2/V`$ of any score is at most $`I`$, from the Cramér-Rao inequality.
The first part follows if the same inequality is applied to the distribution of the sum (inference; check 3 finds no
exception in 300 random tests). In our example the two differ by 3.5% at two SD below the mean and by 1% or less elsewhere.

The first definition fits a plot better: it is simple, and its inverse root is the error in points divided by the slope, so
that the reader can see where the number comes from (inference).

## Contradictions and how they are resolved

**Is the reliability highest at the ends of the scale or in the middle?** Both, depending on the definition.

- Raju et al. (2007, eq. 10, p. 172) compare the error with the variance of the scores in the group: $`1-V(\eta)/\sigma^2_X`$. Its
  mean is the reliability of the score (eq. 11). For sum scores it is high at the ends, for scores on the scale of the factor high
  in the middle; the authors describe this themselves (p. 174).
- Nicewander (2018, eq. 11, p. 353) compares the error with the slope at this value. At the ends the curve is flat, so the value is
  low for the sum score too.
- Nicewander (2019) shows with a test of 25 items that the error in points alone points to the wrong part of the scale as the most
  precise one (Figure 3, p. 11).

**Is the mean of the conditional reliabilities the reliability of the score?** By the definition of Raju et al. yes, by that
of Nicewander no: it is a mean of ratios (2018, p. 355). The two papers of Nicewander judge the difference differently. In
the first it is small (.84 and .85, Figure 2), in the second the mean is .03 to .14 lower (.67 and .70, .59 and .73; Table
A1, p. 17). In our example it is .753 and .793 (check 4). A plot should therefore show the reliability of the score as a
number of its own.

**$`I/(I+1)`$ or $`(I-1)/I`$ for maximum likelihood scores?** Nicewander (2018, eq. 31, p. 354) gives the second form, but it
does not follow from his own definition, the squared correlation with the factor (eq. 24). He takes the error variance
$`1/I`$ for a factor with infinite variance (eq. 29) and sets it against a factor variance of 1. An unbiased score with error
variance $`1/I`$ has the squared correlation $`I/(I+1)`$; for $`I=1`$ a simulation gives .50, where eq. 31 gives 0 (check 5).
Eq. 15 of Raju et al. avoids the error, because it has the variance of the scores in the denominator, not that of the factor.
So one formula serves all kinds of scores (inference).

**Which item information belongs to graded items?** Nicewander (2018, eqs. 8 and 9) builds the information of the answers
from the slope and the variance of the item score. For graded items this is less than the sum over categories of Samejima
(inference, by the inequality above with one item). For factor scores use Samejima's formula.

**Are factor scores always at least as precise as sum scores?** With known parameters yes, with estimated ones no. Table 1 of Liu &
Pek (2026, p. 832) has population values: the reliabilities of sum scores and Bartlett scores are .72 and .73 with low communalities, .93
and .94 with high ones, and .85 and .90 if they range from .2 to .8 (check 7). In their simulation the error of the sum score hardly
depends on the sample, while that of factor scores grows if the sample gets smaller (p. 834). A gain of .01 is easily lost, a gain of .05
is not: with 60 persons factor scores were still better with the wide range of communalities (Figures 2 and 3, pp. 835 and 836).

**Is $`1/\sqrt I`$ large enough at the ends of the scale?** No. In the simulation of Cheng & Yuan (2010, Tables 1 and 2, pp.
286 and 287; 40 binary items) it agrees with the observed scatter of the scores in the middle, with ratios from .95 to 1.05
for 2,000 persons in the calibration sample, but the ratio is .64 at two SD above the mean. Their correction for the
uncertainty of the item parameters raises it to .94 there, and to .79 at 1.5 SD. The scatter itself hardly depends on the
size of the calibration sample (.86 with 2,000 persons, .89 with 200), so this uncertainty is probably not the only cause
(inference). The cause stays open. A plot should say that it shows the precision for known parameters.

## Points in units of the items

The expected sum score divided by the number of items is an item mean that the model predicts from the factor score. It is
the "true scale score" of Wang et al. (2000, eq. 3, p. 145), and for ordinal items a curved, rising function of the factor if
all loadings are positive. The maintainer proposed on 2027-01-02 to offer it in `factor_scores()`. `augment()` already
returns the expected answer to each item. Four points are known (inference):

- The expected mean at the estimated score is not the mean of the expected score over the posterior distribution, because the curve is
  not straight.
- Its standard error by the delta method is the slope times the standard error of the score, and is small at the ends for the same
  reason as the error of the sum.
- Items with negative loadings have to be reversed first. Items with different numbers of categories have no common unit;
  Thissen et al. (1995, p. 48) warn of adding points of different kinds of items.
- Items that load on several factors make the expected mean depend on all of them.

## Estimated weights

Three values have to be kept apart. All are squared correlations with the factor.

| Value | Meaning | Compared with the population value |
|---|---|---|
| population | scores with the best weights, from the true parameters | |
| apparent | computed from the estimates of one sample, as `score_precision()` does | too high |
| reached | scores with the weights of this sample, judged in the population | lower |

**Both errors are documented and about equally large.** With 50 persons and five items with loadings of .6, the estimated maximal reliability
is 4.4% above the population value and the value reached 5.0% below it; with 25 persons and three items they are 18.2% and 8.9%. For the sum score
the two differ from the population value by 4.9% at most (Aguirre-Urreta et al., 2019, Tables 3 and 4, p. 242). Maximal reliability is the squared
correlation of regression factor scores with one factor.

**Samples without an admissible solution make it worse.** The numbers above leave them out. With such samples fitted again under the
constraint of positive residual variances, the two errors for 25 persons and three items are 28.4% and 14.1%; with five items and 50 persons hardly
anything changes (4.5% and 5.0%; supplement, Table E1). Factor scores from a model whose negative residual variance was fixed to zero correlated .69 with
the factor, the sum .79 (Strauss, 2026, p. 16). A correction judged on admissible samples only looks better than it is.

**When the sum score wins.** If the loadings are low, close to each other or the sample is small (Liu & Pek, 2026; Aguirre-Urreta et al., 2019;
Rhemtulla & Savalei, 2025, p. 611). With 250 persons and loadings of .40 to .85 factor scores were better (.89 and .87 on the same page). Their
second example, loadings of .05 to .40 with .20 for factor scores and .47 for the sum, does not show a loss of this size: most of it comes from
samples in which the factor got the opposite sign. With the sign set right the two are about equal (inference, check 9). Among admissible solutions
with 30 to 200 persons the means differed by .03 at most (Strauss, 2026, pp. 13 and 20).

**A way in between.** Factor scores from a model with equal loadings but free residual variances reach about the same correlation as those with free
loadings, and the model nearly always has an admissible solution (Strauss, 2026, pp. 10 and 18). lavaan can fit it, so that it needs nothing new in
lavDiag.

**The same persons or new ones?** With weights from a model it hardly matters: with 250 persons and more, the correlation with the factor was
practically the same in the sample that gave the weights and in another one (Nguyen, 2025, Figure 11, p. 79). So studies that judge the
scores of the same persons can be used for our question. This was not studied for smaller samples.

**What the published corrections estimate.**

| Correction | Aims at | Made for | Limits for us |
|---|---|---|---|
| Budescu (1983), eq. 3, p. 973 | population value | determinacy, by analogy to regression | takes the number of items as free weights; not enough for binary items with high loadings: .92 after correction, .85 reached (Beauducel et al., 2023, Table 3, p. 13) |
| Browne (1975), p. 85 | value reached | regression with an observed criterion | as above; nothing for ordinal items or single values of the factor |
| Penev & Raykov (2010), eq. 11, p. 170 | population value | maximal reliability, binary items | treats the weights as fixed, so our problem is left out (inference); 400 persons and more |
| Prasad & Rao (1990), eq. 5.7, p. 166 | error reached | predicted random effects | no factor model; derivatives needed |
| Hall & Maiti (2006), eq. 2.18, p. 228 | error reached | predicted random effects | no factor model; model fitted again in two nested levels |
| Kubokawa & Nagashima (2011), eqs. 2.3 to 2.9, pp. 4 and 5 | error reached | predicted random effects | no factor model; model fitted again in one level |

**Why the loss is counted twice.** Random effects are not observed either, as the factor is not. Prasad & Rao (1990, p. 166) show that the
error computed from the estimates is too small by $`g_3`$, and that the predictor with estimated variances has an error that is larger by
$`g_3`$. An estimator of the error reached therefore adds $`2g_3`$. For factor scores the same follows from a short argument (inference): the
weights are the best ones under the estimates, so that in second order

```math
\text{apparent}-\text{population}\;\approx\;\text{loss of the estimated weights}+\text{bias for the same weights if fixed}
```

The last term is small, and nearly the same for the sum score, so that it cancels in the comparison of the two scores. This holds for the weights
that maximize the correlation, that is for regression and Bartlett scores of one factor with continuous items. Whether it carries over to EAP
scores of ordinal items is open.

**The simplest version by simulation** (inference). Simulate samples of the same size from the fitted model, fit the model to each, and subtract
from the apparent value the mean of: value computed from the new estimates, minus value that the new weights reach under the first fit. The same rule
serves the sum score. ChatGPT proposed it in the search for the maintainer; written out, it is the same as the correction that we had
derived from Kubokawa & Nagashima. It needs no derivatives and no count of free weights, and also removes the bias of fixed weights.

**Pilot** (not a simulation study). One factor, six continuous items, 500 samples,
[`score_precision_estimated_weights.R`](score_precision_estimated_weights.R). The loss was taken from draws of the parameters around the estimates, without
fitting again.

| N | Communalities | Population | Reached | Apparent | Budescu | Browne | Loss once | Loss twice | Sum score, population |
|---|---|---|---|---|---|---|---|---|---|
| 30 | .2 to .4 | .729 | .649 | .798 | .758 | .692 | .750 | .703 | .716 |
| 60 | .2 to .4 | .729 | .697 | .754 | .733 | .701 | .728 | .702 | .716 |
| 100 | .2 to .4 | .729 | .712 | .742 | .729 | .710 | .726 | .711 | .716 |
| 200 | .2 to .4 | .729 | .721 | .737 | .731 | .722 | .729 | .722 | .716 |
| 30 | .2 to .8 | .899 | .879 | .915 | .900 | .870 | .899 | .883 | .851 |
| 60 | .2 to .8 | .899 | .890 | .907 | .899 | .886 | .899 | .890 | .851 |
| 100 | .2 to .8 | .899 | .894 | .905 | .900 | .893 | .900 | .895 | .851 |
| 200 | .2 to .8 | .899 | .897 | .901 | .899 | .895 | .899 | .896 | .851 |

With the low communalities the sum score is the better one up to N = 100, but the apparent value of the factor score is above that of the sum (about
.71) at every N.

Budescu and the single loss come close to the population value, Browne and the doubled loss to the value reached. With N = 30 and low
communalities all of them stay too high.

**What only a simulation can answer.**

- Does the correction work with ordinal and mixed items, at single values of the factor, and with several correlated factors?
- Does it work with fewer than 100 persons, where estimates are often inadmissible? What happens to such samples, in the study and in the bootstrap?
- Do factor scores from a model with equal loadings need the correction at all?
- How often does it name the better of the two scores, and how uncertain is the difference?
- Is it robust to a wrong model, items that are not normal, and missing data?
- Which version is best: fitting again, draws of the parameters, or Browne for continuous items?

## What no work answers

- Precision at single values of the factor for continuous and mixed items, with several factors, or with correlated errors. Green & Yang (2009)
  treat both of the latter for the reliability as a whole: all common factors count as true variance (eq. 15), correlated errors
  enter the denominator only (p. 160).
- The precision of scores of short ordinal scales compared with $`1/\sqrt I`$. Maximum likelihood scores of the lowest and highest
  patterns are infinite, so that their error at a given value is not defined without a rule for these cases. The exact
  error of EAP scores can be computed for short scales by going through all patterns (inference).
- Standard errors of the curves for models fitted with WLSMV. Sung & Liu (2026) give standard errors for the reliability as a whole, for a
  logistic model and maximum likelihood.

- The precision that factor scores with estimated weights reach, estimated from the same sample: see the end of "Estimated weights".

## Advice for the implementation

All of it is inference from the works and the checks.

- Take differences of category probabilities in the tail where they are small. Otherwise $`1-1`$ gives categories without
  probability, and the information is not a number. This happened in the first version of our script.
- Tests with known values: Table 3 of Thissen et al. (1995), Table 1 of Green & Yang (2009), the standard error of Bartlett scores
  in lavaan, and the reliability of the sum score computed in two ways.
- Every group needs its own curve with its own factor variance.
- Where the slope of the expected sum is nearly zero, the error on the scale of the factor grows without limit. The plot needs a limit.

## Works and their relevance

| Work | Relevance |
|---|---|
| Samejima (1969), Lord (1980, ch. 5), Nicewander (2018), Nicewander (2019), Green & Yang (2009), Wang, Kolen & Harris (2000), Liu & Pek (2026) | core |
| On estimated weights: Aguirre-Urreta et al. (2019), Budescu (1983), Browne (1975), Prasad & Rao (1990), Hall & Maiti (2006), Kubokawa & Nagashima (2011), Beauducel et al. (2023), Nguyen (2025), Rhemtulla & Savalei (2025), Strauss (2026) | core |
| Thissen et al. (1995), Raju et al. (2007), Kim (2012), Sung & Liu (2026), Cheng & Yuan (2010) | context |
| On estimated weights: Das et al. (2004), Beauducel & Hilger (2022), Ferrando & Lorenzo-Seva (2021), Penev & Raykov (2010), Drasgow et al. (1979), Rosset & Tibshirani (2020), Liu et al. (2025) | context |

## The works one by one

"Checked" says what the main session compared with the PDF on 2027-01-02.

#### Samejima (1969)

- **Title:** Estimation of latent ability using a response pattern of graded scores.
- **Question:** how to estimate a latent variable from graded items, and what is lost by using the sum.
- **Formulas:** information of a graded item, eq. 6-6, and of a test, eq. 6-8, both p. 39; of a grouping of the answers, eq. 6-28,
  p. 45. The second derivatives drop out of the sum over categories (eq. 6-7, p. 39).
- **Results:** no grouping has more information than the answers (eq. 6-32, p. 45). For equivalent binary items the sum loses
  nothing (eq. 6-33, p. 46). Splitting a category never lowers the information (eq. 6-23, p. 42).
- **Limits:** no standard error of the form $`1/\sqrt I`$ was found by a search of the text; take it from Lord (1980).
- **Checked:** pp. 39, 41, 43, 45 and 46 on the images, p. 42 in the text.

#### Lord (1980)

- **Title:** Applications of item response theory to practical testing problems. Only chapter 5 was read, and of it pp. 66 to 68 and 71
  to 76.
- **Question of the chapter:** how much does a score tell about the ability, and which weights of the items tell most?
- **Formulas:** information of a score as the squared ratio of the slope to the standard error of measurement, p. 67; of the sum of
  binary items, eq. 5-13, p. 73; of a weighted sum, eq. 5-12, p. 73; of a test, eq. 5-6, p. 71.
- **Results:** the information of the test is the upper limit for every score (Theorem 5.3.2, p. 71). Two tests whose true scores are
  not linearly related cannot be compared by their standard errors of measurement alone (p. 68), which is a reason to use the
  scale of the factor.
- **Limits:** binary items. The theorem is stated for long tests.
- **Checked:** pp. 71 to 73 and 75 on the images, pp. 66 to 68 in the text.

#### Nicewander (2018)

- **Title:** Conditional reliability coefficients for test scores.
- **Question:** can the reliability at a value of the factor be computed from the information?
- **Formulas:** eqs. 6 to 22, p. 353, for sum scores with any number of categories; eqs. 24 to 31, p. 354, for scores from the answers.
- **Limits:** the true variance at a value is the squared slope times the variance of the factor (eq. 18), so the coefficient is the
  reliability of a scale that is as steep everywhere as at this value (inference). Factor variance 1, one factor. Eq. 31 is not
  usable, see "Contradictions".
- **Checked:** pp. 353 and 354 on the images, p. 355 and Figure 2 in the text.

#### Nicewander (2019)

- **Title:** Conditional precision of measurement for test scores: Are conditional standard errors sufficient?
- **Question:** does the error in points show where a test measures well?
- **Results:** no, see "Contradictions". The approximation is worst where the curve of the expected score bends, above all with
  steep items (p. 9, in the text).
- **Limits:** one real test of 25 binary items and six variants of it.
- **Checked:** pp. 6, 11 and 17 on the images.

#### Green & Yang (2009)

- **Title:** Reliability of summed item scores using structural equation modeling: An alternative to coefficient alpha.
- **Question:** what is the reliability of the sum of ordinal items under a factor model with thresholds?
- **Formulas:** eqs. 13 to 21, pp. 159 and 160. Implemented in semTools (`compRelSEM()`).
- **Results:** the linear coefficient differs from it if the linear model does not fit, most with items skewed in both directions: .474
  instead of .591 for four binary items (Table 1, p. 162).
- **Limits:** nothing on single values of the factor.
- **Checked:** pp. 159, 160 and 162 on the images; two values of Table 1 and the relation to Wang et al. computed again (check 2).

#### Wang, Kolen & Harris (2000)

- **Title:** Psychometric properties of scale scores and performance levels for performance assessments using polytomous IRT.
- **Question:** error and reliability of sum scores and of scores derived from them, for items with several categories.
- **Formulas:** eqs. 2 to 9, pp. 144 to 146; eq. 10, p. 147. They hold for the graded model too (p. 144).
- **Limits:** the curve of the error is shown for rounded levels only, not for the sum itself (reader).
- **Checked:** pp. 144 to 146 on the images; eq. 10 in the text and by check 2.

#### Thissen et al. (1995)

- **Title:** Item response theory for scores on tests including polytomous items with ordered responses.
- **For lavDiag:** a factor score and its SD for every sum score. This SD describes the persons with this sum score. It is not the error at
  a given value of the factor, and the two do not belong in one curve (inference).
- **Results:** for three items the factor scores of persons with the sum 3 range from -.18 to 1.10 (Table 3, p. 46).
- **Checked:** pp. 40, 42 and 46 on the images; Table 3 computed again (check 1).

#### Raju et al. (2007)

- **Title:** Standardized conditional SEM: A case for conditional reliability.
- **For lavDiag:** the other definition of conditional reliability, see "Contradictions". It can be negative (p. 172).
- **Limits:** binary items. The reader found errors in the last rows of Tables 2 and 3; do not use them as test values (not checked).
- **Checked:** pp. 172 to 174 on the images.

#### Kim (2012)

- **Title:** A note on the reliability coefficients for item response model-based ability estimates.
- **For lavDiag:** the reliability of a score as a whole is the correlation of parallel forms or the squared correlation with the
  factor. The first is never lower (eq. 32, p. 160). They differ because estimates are biased (eq. 16, p. 157). No conditional
  reliability and no numbers.
- **Checked:** pp. 157, 160 and 161 on the images.

#### Sung & Liu (2026)

- **Title:** Asymptotic standard errors for reliability coefficients in item response theory.
- **For lavDiag:** names and definitions of the two kinds of reliability (eqs. 14 and 16, preprint p. 9). For EAP scores of 4, 8 and 16 graded items
  they are close: .697 and .699, .801 and .804, .889 and .891 (Table 1, preprint p. 18).
- **Limits:** logistic model, one normal factor, maximum likelihood.
- **Checked:** eqs. 14 and 16 and Table 1 in the text of the preprint. The article itself was not seen.

#### Liu & Pek (2026)

- **Title:** Summed versus estimated factor scores: Considering uncertainties when using observed scores.
- **Question:** which scores come closest to the factor, sort persons best and give the best slopes between factors, if the
  parameters are estimated and the model is not exactly right?
- **Formulas:** linear factor model, each item on one factor. Reliability of any weighted sum, eq. 13, p. 829, with the weights of the sum
  score, Bartlett scores and regression scores in eqs. 14 to 16. For the sum score it is coefficient omega. It is the squared correlation with
  the expected score, not with the factor (p. 829). The parameters count as known in these formulas.
- **Design:** three factors with six continuous items each; communalities low (.2 to .4), high (.6 to .8) or wide (.2 to .8);
  N = 30, 60, 400; population RMSEA 0, .03 or .09, from six omitted cross-loadings or from noise in the covariances (Cudeck & Browne, 1992);
  2,000 replications (pp. 830 to 832). The estimator is not stated.
- **Results, right model** (Figures 2 and 3, pp. 835 and 836, read off the figures): with N = 30 the sum score had the smallest error
  at all communalities. Share of persons sorted correctly into the upper 40% and lower 60%, low communalities: about .81 or .82 for the
  sum score and .79 for factor scores with N = 30, .82 and .81 with N = 60, equal with N = 400. With the wide range, factor scores were better
  from N = 60 on.
- **Results, wrong model:** noise changed little (pp. 834 and 835). Large omitted cross-loadings (RMSEA .09) raised the error of all scores.
  With low communalities the sum score then sorted persons best at every N (Figure 3), but its error was not the
  smallest with N = 400 (Figure 2).
- **Recommendation of the authors:** factor scores with large samples and a model that fits well, sum scores with small samples or poor
  fit (p. 841).
- **Limits:** continuous items, six per factor, nothing at single values of the factor. The error in Figure 2 also contains errors of the scale of
  the factor scores, which do not change the order of persons (inference); the sorting in Figure 3 does not have this problem.
  Samples without an admissible solution were left out, 14 to 39% with N = 30 and low communalities (Table 3, p. 834: 60.75 to 85.95%
  converged). The text gives more than 95% for the wide range with N = 30 (p. 833), Table 3 has 88 to 94%. The formulas for the slopes
  on p. 833 hold only if the direct path is zero (inference), so Figures 4 to 6 were not used. The online supplement was not read.
- **Checked:** pp. 827 to 841 on the images; the reliabilities of Table 1 computed again (check 7).

#### Aguirre-Urreta, Rönkkö & McIntosh (2019)

- **Title:** A cautionary note on the finite sample behavior of maximal reliability.
- **Question:** is the reliability with the best weights a good measure in small samples?
- **Formulas:** weights and estimated maximal reliability, eqs. 12 and 13, p. 239. It equals the squared multiple correlation of the factor with
  the items, which is why it is biased upwards.
- **Design:** one factor; 3 to 9 normal items; loadings around .6, .7 or .8, equal or not; N = 25 to 1,000; maximum likelihood in lavaan; 10,000
  replications. Inadmissible solutions are left out in the article and fitted again with a constraint in the supplement (Tables E1 and E2). The value reached is the squared correlation with the factor in the same sample.
- **Results:** Tables 3 and 4, p. 242, see "Estimated weights". Shrinkage formulas of Shieh (2008) and their bootstrapped versions
  helped little, sometimes overcorrected, and do not address the value reached (p. 250).
- **Limits:** one factor, continuous items, right model. Appendix G with the trial of corrections is missing in the supplement of the publisher, which ends with
  appendix F. So we know its result from one paragraph only.
- **Checked:** pp. 239 and 242 on the images, p. 250, Table E1 and the code in the text.

#### Budescu (1983)

- **Title:** The estimation of factor indeterminacy.
- **Formulas:** adjusted squared correlation, eq. 2, p. 972, taken from a textbook on regression; bias, eq. 3, p. 973. In eq. 2 the square of the
  last $`1-R^2`$ is missing in print; eq. 3 has it.
- **Limits:** no derivation for a factor model and no simulation, only values computed from eq. 3 (Table 1, p. 974). The number of predictors is
  the number of all items.
- **Checked:** pp. 972 to 975 on the images.

#### Browne (1975)

- **Title:** Predictive validity of a linear regression equation.
- **Formulas:** expected squared correlation in the population with the weights of a sample, eqs. 2.8 and 2.9, p. 82; its estimator, p. 85 with
  eq. 3.3.
- **Results:** the approximation is close to simulated means even for N = 20 with 10 predictors (Table 1, p. 83); the author advises it for
  $`N-p\ge 10`$. With N = 30 more predictors raise the apparent value and, from four on, lower the one reached (Table 3, p. 84).
- **Limits:** least squares, normal predictors, observed criterion.
- **Checked:** pp. 82 to 85 on the images.

#### Prasad & Rao (1990)

- **Title:** The estimation of the mean squared error of small-area estimators.
- **Formulas:** estimated error with $`2g_3`$, eqs. 5.7, p. 166, and 5.15, p. 167; the reason, p. 166.
- **Results:** with 20 areas the relative bias is below 7% with normal errors, and up to 19% with skewed ones; without $`g_3`$ the error is
  severely underestimated (p. 168). Results with $`g_3`$ counted once are not given.
- **Limits:** linear mixed models, unbiased estimators of the variances, large number of areas. The factor 2 is not guaranteed for other estimators.
- **Checked:** pp. 166 to 168 on the images.

#### Hall & Maiti (2006)

- **Title:** On parametric bootstrap methods for small area prediction.
- **Formulas:** bias of the bootstrap error, eqs. 2.12 to 2.15, p. 227; recommended form that cannot become negative, eq. 2.18, p. 228.
- **Results** (Table 1, p. 231; 15 areas, 1,000 samples, 100 and 50 bootstrap samples): median relative bias in the normal case with large
  variability 1.27 for Prasad & Rao and .24 for the recommended form; in the simple normal case .057 and .078.
- **Limits:** the model is fitted 5,000 times for one result.
- **Checked:** pp. 227, 228 and 231 on the images.

#### Kubokawa & Nagashima (2011)

- **Title:** Parametric bootstrap methods for bias correction in linear mixed models.
- **Formulas:** twice the value at the estimates minus the bootstrap mean, eqs. 2.3 and 2.4, p. 4; added error of refitted weights judged under
  the fitted model, eqs. 2.8 and 2.9, p. 5. They cover maximum likelihood estimates (p. 4).
- **Limits:** mixed models. Only pp. 1 to 8 were read.
- **Checked:** pp. 3 to 5.

#### Beauducel, Hilger & Weide (2023)

- **Title:** Bias of determinacy coefficients in confirmatory factor analysis based on categorical variables.
- **Design:** 3 or 5 factors with 5 or 10 items of 2 to 8 categories, symmetric thresholds, N = 300 and 900, 1,000 samples. The standard is the
  correlation with the factor in the same sample.
- **Results** (Table 3, p. 13; correlations; N = 300, two categories): reached, apparent and corrected by Budescu .65, .71 and .67 for loadings of .4; .85, .93 and
  .92 for loadings of .8. WLSMV parameters in the formula for continuous items overstate the value even in the population.
- **For lavDiag:** `score_precision()` uses the probabilities of the categories and not that formula, so that the second error does not
  concern it (inference).
- **Checked:** eq. 9, p. 6, and Table 3 on the images.

#### Nguyen (2025)

- **Title:** A comparison of factor score indeterminacy when using sum score and common factor score estimators.
- **Design:** three factors with 5 or 20 items, binary or five categories, treated as continuous (ULS in lavaan); N = 250 and 600; the first 50
  samples with an admissible solution in each of 432 conditions. Weights of one sample were applied to another one, 25 pairs per condition (p. 53).
- **Results:** same persons minus new persons: median about 0 for factor scores (Figure 11, p. 79). Only sums whose items were chosen by a
  limit of .40 for the loading lost clearly. All model formulas gave too high correlations, also with population parameters (p. 86), which
  the treatment as continuous explains (inference).
- **Limits:** N of 250 and more, selected samples.
- **Checked:** pp. 48 to 55, 77 and 83 to 87 in the text, 79 and 82 on the images.

#### Rhemtulla & Savalei (2025)

- **Title:** Estimated factor scores are not true factor scores.
- **Results:** with known loadings factor scores are never worse than the sum. With three items, N = 200 and loadings drawn anew from .2 to 1 for each of
  1,000 datasets, the mean correlation with the factor was .82, for the sum .79 (p. 606). For five items and N = 250 see "Estimated weights".
- **Limits:** the spread of the 1,000 datasets mixes sampling error with different populations. The low value for weak loadings is mostly a matter of
  signs, see "Estimated weights".
- **Checked:** pp. 606 and 611 on the images.

#### Strauss (2026)

- **Title:** Factor scores in small samples: Recommendations and solutions.
- **Design:** two factors with correlations of .2 to .6 and 5 or 10 normal items each; loadings of .8, .6 and .8, or .4 to .8; residual variances tied to the
  loadings or not; N = 30 to 200; 1,000 samples (pp. 6 and 7). Regression scores with free and with equal loadings, and sum scores, judged by the
  correlation with the factor in the same sample.
- **Results:** differences of .03 at most among admissible solutions, in favor of factor scores if the loadings range from .4 to .8 and determine the
  residual variances; in several other conditions the sum was slightly ahead at N = 30 (pp. 10 to 13). In one condition with N = 30, 76% of the
  models with free loadings had an admissible solution and 99% of those with equal ones (p. 10). Residual variances fixed to zero: see
  "Estimated weights".
- **Limits:** no coefficient computed from the model, and no correction. Ordinal items are left to later work (p. 21).
- **Checked:** pp. 6 to 21 in the text; the figures were not read.

#### Das, Jiang & Rao (2004)

- **Title:** Mean squared error of empirical predictor.
- **For lavDiag:** eq. 1.9 with $`2g_3`$ is nearly unbiased, eq. 1.10 with $`g_3`$ once is not. With maximum likelihood another term is needed
  (p. 4 of the preprint), which the bootstrap of Kubokawa & Nagashima contains.
- **Checked:** eqs. 1.9 and 1.10. Only the introduction was read.

#### Beauducel & Hilger (2022)

- **Title:** Coefficients of factor score determinacy for mean plausible values of Bayesian factor analysis.
- **For lavDiag:** continuous items, three factors with six items, loadings of .4, N = 200: reached .708, apparent .748, corrected by Budescu .719 (Table 1,
  preprint p. 7). With five factors and correlated factors the correction goes a little too far (.738 reached, .726 corrected; reader).
- **Checked:** the first three numbers. The published version has a second study and was not read.

#### Ferrando & Lorenzo-Seva (2021)

- **Title:** The appropriateness of sum scores as estimates of factor scores in the multiple factor analysis of ordered-categorical responses.
- **For lavDiag:** closed formula for the correlation of a sum of ordinal items with the factor, eqs. 5 and 6, p. 210. Eq. 6 as printed lacks the
  standard deviations of the items (inference, check 8).
- **Limits:** estimates are compared with true values for N = 1,000 only. The limit of .90 for a good sum score is a convention (p. 210).
- **Checked:** pp. 210 and 212 on the images.

#### Penev & Raykov (2010)

- **Title:** A method of bias correction for maximal reliability with dichotomous measures.
- **For lavDiag:** eqs. 9 to 11, pp. 169 and 170, are the bias of a correlation of two observed scores with given weights. The estimation of
  the weights does not enter (inference). In simulations with N = 400 to 1,000 the mean squared error fell by up to a tenth (Table 1, p. 173).
- **Checked:** pp. 168 and 169 on the images, pp. 170 to 174 in the text.

#### Drasgow, Dorans & Tucker (1979)

- **Title:** Estimators of the squared cross-validity coefficient: A Monte Carlo investigation.
- **For lavDiag:** the formula of Browne was nearly unbiased with 4 to 12 predictors and N = 30 to 240 (reader; the tables are hardly legible).
- **Checked:** eqs. 4 to 6, p. 389.

#### Rosset & Tibshirani (2020)

- **Title:** From fixed-X to random-X regression: Bias-variance decompositions, covariance penalties, and prediction error estimation.
- **For lavDiag:** in regression with random predictors the optimism is about twice the loss in large samples and more in small ones
  (reader and inference), so that doubling may be too little there.
- **Checked:** nothing by the main session; only Sections 2.3 to 4.2 were read.

#### Liu, Pek & Maydeu-Olivares (2025)

- **Title:** Understanding measurement precision from a regression perspective.
- **For lavDiag:** the squared correlation of EAP scores with the factor is the variance of the scores divided by that of the factor (eq. 32, preprint
  p. 23). Parameters count as known; estimated ones are left to later work (preprint p. 46, reader).
- **Checked:** eq. 32 in the text.
