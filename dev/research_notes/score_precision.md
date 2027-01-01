# Precision of factor scores and sum scores: what the literature says

How precisely does a scale measure at a given value of the factor, if the person gets a factor score, and if the person gets
a sum score or an item mean? The answer is the basis for a function that is not designed yet. Files and citations of the
works are in `dev/sources.md`, section B. Nothing here is a decision.

**How far this is checked.** Nine works were read by subagents by the protocol in [README.md](README.md), the monograph of
Samejima (1969) and chapter 5 of Lord (1980) by the main session. Every equation in "Formulas" and every number in this
document was compared with the page of the PDF or computed again, except where a line says so.
[`score_precision_checks.R`](score_precision_checks.R) computes published values again and tests the relations between the
definitions; "check 1" to "check 6" are its parts. "(inference)" marks what no work states.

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

## What no work answers

- Precision at single values of the factor for continuous and mixed items, with several factors, or with correlated errors. Green & Yang (2009)
  treat both of the latter for the reliability as a whole: all common factors count as true variance (eq. 15), correlated errors
  enter the denominator only (p. 160).
- The precision of scores of short ordinal scales compared with $`1/\sqrt I`$. Maximum likelihood scores of the lowest and highest
  patterns are infinite, so that their error at a given value is not defined without a rule for these cases. The exact
  error of EAP scores can be computed for short scales by going through all patterns (inference).
- Standard errors of the curves for models fitted with WLSMV. Sung & Liu (2026) give standard errors for the reliability as a whole, for a
  logistic model and maximum likelihood.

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
| Samejima (1969), Lord (1980, ch. 5), Nicewander (2018), Nicewander (2019), Green & Yang (2009), Wang, Kolen & Harris (2000) | core |
| Thissen et al. (1995), Raju et al. (2007), Kim (2012), Sung & Liu (2026), Cheng & Yuan (2010) | context |
| Samejima (1968) | not relevant: the draft of the monograph of 1969; its title page asks not to cite it |
| Hambleton & Swaminathan (1981) | not relevant: a review of the book of Lord (1980) without formulas |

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
- **Checked:** pp. 39, 41, 43, 45 and 46 on the images, p. 42 in the text. The draft of 1968 has the same numbers of equations on
  other pages.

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
