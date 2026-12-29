# Reference values for the largest residual correlations / local-dependence statistics in IRT, Rasch and Bayesian psychometrics

> Several papers were read in full after the search; lines marked **Update** say what changed. Where a note and the [review](../../reports/Novost%20p%C3%A1su%20pro%20rezidu%C3%A1ln%C3%AD%20korelace.md) differ, the review holds. [`dev/sources.md`](../../sources.md) describes the papers that are available locally.

Date of search: 2026-12-23. Evidence levels used below:

- **[FT]** read in full text (or the relevant sections of it)
- **[DOC]** package manual or source code read
- **[ABS]** abstract or search excerpt only
- **[INF]** inference

Method being assessed: **(a)** absolute residual correlations sorted from largest to smallest; **(b)** null residual vectors drawn from their asymptotic normal distribution with a robust covariance matrix, no refit; **(c)** median and upper limit per rank, pointwise and simultaneous (one-sided extreme-rank-length global envelope with a joint p-value).

## Which predecessors are closest, and which of (a), (b), (c) do they have?

### Takeaway
No source found combines (a), (b) and (c). Each component, however, has a close relative in this literature, and three of them must be cited: Christensen, Makransky & Horton (2017), Debelak & Koller (2020) and the R package easyRasch2 (2026). Claims such as "first simulation-based reference for the largest residual correlations", "first Q-Q-type plot of local-dependence statistics with a band" or "first multiplicity-adjusted simulated reference" would be false.

### Cited Findings

| Predecessor | (a) sorted / ranks | (b) null vectors without refit | (c) limits | Evidence |
|---|---|---|---|---|
| [Christensen, Makransky & Horton 2017](https://doi.org/10.1177/0146621616677520) | Rank 1 only (signed maximum, and maximum minus mean). Extension to the largest and second largest is **suggested in one sentence, not done** | No: data sets simulated, item and person parameters re-estimated in each | 95th/99th percentile of the maximum; median and percentiles per *item pair* (Table 2). No simultaneous band over ranks | FT |
| [Debelak & Koller 2020](https://doi.org/10.1177/0146621619835501) | **Yes, for p-values**: Q-Q plot of the p-values of all item pairs against the uniform distribution | No model refit, but a different mechanism: MCMC samples of 0/1 matrices with fixed margins | Dashed band drawn in the Q-Q plot; its type and level are not stated. No joint test, no p-value | FT + figure viewed |
| [easyRasch2](https://cran.r-project.org/web/packages/easyRasch2/refman/easyRasch2.html) (CRAN, 1.5.0, 2026-12-15) | Pairs sorted by departure from their own simulated median; reference is per *pair*, not per *rank* | No: parametric bootstrap with refit | Simulated median and interval per pair (pointwise) **plus** Westfall-Young step-down p-values, family-wise over all pairs | DOC + source |
| [RASCHplot](https://github.com/ERRTG/RASCHplot) `simRASCHq3()` (GitHub) | Stores the whole Q3 matrix of every replicate, but plots only max, min and max minus mean | No: refit in each replicate | Quantiles of the maximum / minimum | DOC (source) |
| [Raîche 2005](https://rasch.org/rmt/rmt191h.htm) (eigenvalues of Rasch residuals) | **Yes, per rank**: ordered eigenvalues 1 to 5 | Random normal deviates, no Rasch model fitted | **5th percentile, mean, 95th percentile per rank**; pointwise only | FT |
| [Chen, de la Torre & Zhang 2013](https://doi.org/10.1111/j.1745-3984.2012.00185.x) (cognitive diagnosis models) | Rank 1 only (largest absolute z of residual correlations) | Analytic: z-scores, no refit | Bonferroni limit for the maximum | ABS + excerpts of citing papers; key parts FT later |
| [Liu & Maydeu-Olivares 2013](https://doi.org/10.1177/0013164412453841) | No | **Covariance matrix yes**: joint asymptotic normal distribution of all bivariate residuals; used one pair at a time, never sampled | Pairwise tests; no adjustment found in the text | FT (searched and read in part) |
| [blavaan `ppmc()`](https://cran.r-project.org/web/packages/blavaan/refman/blavaan.html) | Residual table can be sorted by size or PPP value | Replicated data from posterior draws | PPP value and interval per *pair*; not simultaneous | DOC |

### Inferences
- [INF] The parts for which no precedent was found in this literature are: limits indexed by *rank* of the absolute residual correlations; drawing residual vectors from the asymptotic normal distribution instead of simulating data; robust covariance, so that continuous, ordinal, mixed and incomplete data are covered; and an extreme-rank-length envelope with a joint p-value for the sorted curve.
- [INF] The honest novelty claim is therefore a *combination and extension*: known idea (reference distribution of the largest residual correlation) extended from the maximum to all ranks, made simultaneous, and made cheap by avoiding refits.
- [INF] A reviewer from the Rasch community could object that easyRasch2 already gives family-wise control *and* names the offending pairs, which a rank-based envelope does not do directly. The article should explain what the rank view adds (many moderately large residuals, no single extreme one).

### Gaps
- Absence of a match is not proof. Paywalled papers were checked only by abstract (listed under each question).

## How are critical values for the maximum of Yen's Q3 obtained by parametric bootstrap?

### Takeaway
Christensen et al. (2017) simulate complete data sets from the fitted Rasch model, re-estimate the parameters in each, and keep the largest Q3. They calibrate the maximum only, but state outright that the approach could be extended to the largest and second largest value. This sentence is the most important single finding for the novelty claim.

### Cited Findings
- **What is simulated:** item responses without local dependence. In each data set: pairwise conditional estimation of item parameters, weighted likelihood estimation of person parameters, residuals, correlation matrix, then the largest value is extracted. So the model **is** refitted. [Christensen et al. 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5978551/) [FT]
- **Scale of the study:** 204 set-ups with 10,000 data sets each, plus an empirical example (9 items, 566 children) with 10,000 data sets simulated from the estimated parameters. [Same source](https://pmc.ncbi.nlm.nih.gov/articles/PMC5978551/) [FT]
- **Statistics:** Q3,max (largest signed correlation) and Q3,* (Q3,max minus the average correlation). Percentiles reported: 95th and 99th. In the example the critical values of Q3,max were 0.19 and 0.24, against an observed 0.34. [Same source](https://pmc.ncbi.nlm.nih.gov/articles/PMC5978551/) [FT]
- **Extension to further ranks, suggested only:** the authors write that such a bootstrap "could be extended" from Q3,max to the empirical distribution of the largest and second largest Q3 value. No results are given. [Same source, section on the empirical example](https://pmc.ncbi.nlm.nih.gov/articles/PMC5978551/) [FT]
- **Per-pair reference:** Table 2 gives the median and four percentiles of Q3 for each item pair, meant for a pair chosen in advance. [Same source](https://pmc.ncbi.nlm.nih.gov/articles/PMC5978551/) [FT]
- **No universal cut-off:** percentiles depend on the number of items, sample size and number of response categories; about 0.2 above the average correlation was reasonably stable in the conditions studied. [Same source](https://pmc.ncbi.nlm.nih.gov/articles/PMC5978551/) [FT]
- **Older root:** Chen & Thissen (1997) already used empirically determined critical values of Q3 from simulated locally independent data, because the normal-theory values had poor Type I error, especially in the tails. They called it impractical for applied use, since each sample size and test composition needs a large simulation. These were critical values for individual pairs, not for the maximum. [Chen & Thissen 1997](https://doi.org/10.3102/10769986022003265), pp. 283-285 [FT, local PDF]
- **Independent evaluation:** Debelak & Koller found that this bootstrap flagged the fewest item pairs of all methods compared, and describe it as conservative at pair level because the critical value comes from the maximum. [Debelak & Koller 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7003184/) [FT]
- **Permutation alternative:** Finch & Jeffers (2016) test each pair's Q3 with a permutation test; no maximum, no ranks, no multiplicity correction mentioned in this short paper. [Finch & Jeffers 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC5982171/) [FT as indexed]

**Software**
- **RASCHplot** (GitHub, last commit 2026-11-10): `simRASCHq3()` simulates responses, refits in each replicate and stores the full Q3 matrix. `plot.RASCHq3()` offers only `extreme = "max"`, `"min"` or `"star"` and shows a density with upper or lower quantiles. [Source code](https://github.com/ERRTG/RASCHplot/tree/HEAD/R) [DOC]
- **easyRasch2** (first archived CRAN version 0.8.0 is dated 2026-06-08): `RMlocdepQ3Cutoff()` fits the generating model once, then simulates and **refits** in each iteration (default 400). It returns percentiles of max minus mean (suggested cut-off: 99th percentile) and an interval for each pair. [Manual](https://cran.r-project.org/web/packages/easyRasch2/refman/easyRasch2.html); [CRAN archive](https://cran.r-project.org/src/contrib/Archive/easyRasch2/) [DOC]
- **easyRasch2, multiplicity:** `RMlocdepQ3()` gives one-sided bootstrap p-values corrected over all pairs, by default with the Westfall-Young step-down on the studentised maximum. Its NEWS lists the option under 1.0.0 (CRAN 2026-07-05); it became the default flagging rule in 1.2.0 (2026-08-23). [Manual](https://cran.r-project.org/web/packages/easyRasch2/refman/easyRasch2.html); [NEWS](https://cran.r-project.org/web/packages/easyRasch2/news/news.html) [DOC]
- **easyRasch2, plot:** `RMlocdepQ3Plot()` draws, for each item pair, the simulated values, median and interval with the observed Q3 overlaid. With `n_pairs` set, pairs are ordered by absolute departure from their simulated median. The manual says the intervals are per pair and not corrected for multiple pairs. [Manual](https://cran.r-project.org/web/packages/easyRasch2/refman/easyRasch2.html) [DOC]
- **easyRasch2, a simultaneous envelope exists for another purpose:** `RMlocdepGammaSlope()` (experimental, new in 1.5.0, December 2026) contains an internal helper that widens pointwise quantiles to a common level until the required share of simulated profiles lies entirely inside, and returns the median, lower and upper limits. The horizontal axis is the rest score of *one* item pair, and the reference is constant dependence, not local independence. [Package source, `R/ld_gamma_slope.R`, function `.lgs_envelope`](https://cran.r-project.org/src/contrib/easyRasch2_1.5.0.tar.gz) [DOC]
- **rasch** (CRAN): `residual_correlations()` reports Q3 and adjusted Q3 with a threshold supplied by the user; its vignette says adjusted Q3 has no universal critical value. [Vignette](https://cran.r-project.org/web/packages/rasch/vignettes/plant-and-detect.html) [DOC]
- **iarm** (CRAN): bootstrap p-values exist for infit/outfit (`boot_fit()`); local dependence is tested with partial gamma (`partgam_LD()`). No Q3 simulation was found in its manual. [Manual](https://cran.r-project.org/web/packages/iarm/refman/iarm.html) [DOC]

### Inferences
- [INF] Going from "maximum" to "all ranks" is an extension that the authors of the main predecessor foresaw. It should be credited to them as a suggestion, and the article should present the simultaneous band and the refit-free sampling as its own contribution.
- [INF] Q3 correlates person-level residuals (observed minus expected response given estimated ability). SEM residual correlations are observed minus model-implied correlations. The null distributions differ: Q3 has a negative mean of roughly -1/(k-1) for k items, SEM residual correlations are centred near zero. The Rasch cut-offs therefore cannot be carried over, but the logic can.
- [INF] Q3,max is one-sided and signed (positive dependence only); the assessed method uses absolute values.

### Gaps
- The older easyRasch / RISEkbmRasch package was seen only through its author's [tutorial](https://pgmj.github.io/simcutoffs.html), which works with the mean, maximum and their difference. Its source was not read.
- Johansson (2026), [PsyArXiv 7pqz4_v2](https://doi.org/10.31234/osf.io/7pqz4_v2): the DOI is verified, but neither abstract nor text could be loaded for this note. The abstract was read for [citations_and_software.md](citations_and_software.md): it is about *item fit*, not Q3.

## How do multiplicity-adjusted local-dependence tests handle many item pairs?

### Takeaway
The standard answer is pairwise tests plus a generic p-value correction (Holm, Benjamini-Hochberg). Tests based on the maximum residual correlation exist for cognitive diagnosis models, and Holm-type global tests exist in TAM. None of them uses ordered ranks beyond the minimum p-value or gives an envelope.

### Cited Findings
- **Chen & Thissen (1997):** X2 and G2 per item pair, close to chi-square with 1 df but somewhat conservative. On multiple comparisons they only remark that this conservatism may be acceptable. [DOI](https://doi.org/10.3102/10769986022003265), pp. 287-288 [FT, local PDF]
- **Liu & Maydeu-Olivares (2013, EPM 73(2), 254-274):** under maximum likelihood the vector of univariate and bivariate residual moments is asymptotically normal with a known covariance matrix; the standardized residual uses its diagonal. Score tests and standardized residuals had the highest power, and both need the information matrix. Their example reports all pairs with unadjusted p-values. [Author PDF](https://www.ub.edu/gdne/documents/local_dependence_epm12.pdf) [FT, in part]
- **Maydeu-Olivares & Liu (2015):** z and generalized X2 statistics for univariate and bivariate margins, including guidelines on controlling for multiple testing. **Update:** read later. An overall test comes first, then z for the pairs with Bonferroni or, preferably, Benjamini-Hochberg (pp. 280, 284); there is no reference for the largest residuals. [DOI](https://doi.org/10.1037/a0039015) [ABS; FT later]
- **Liu & Thissen (2014):** score tests and other local-dependence diagnostics compared for the graded response model. [DOI](https://doi.org/10.1111/bmsp.12030) [title only]
- **TAM `tam.modelfit()`:** adjusted Q3 (aQ3 = Q3 minus its average), Holm-adjusted p-value for each pair, a global model test with a Holm-adjusted p-value, and a second global test from the multiplicity-corrected chi-square statistics. The effect size MADaQ3 is the *mean* of |aQ3|, not the maximum. The output also has `maxaQ3`, the |aQ3| of the pair with the smallest p-value, with its Holm-adjusted p-value, see [citations_and_software.md](citations_and_software.md). [Manual, version 4.3-25](https://cran.r-project.org/web/packages/TAM/refman/TAM.html) [DOC]
- **mirt `residuals()`:** types `LD`, `LDG2`, `Q3`, `JSI`; `p.adjust` defaults to `"none"`; `suppress` hides values below a cut-off set by the user. No simulated reference. [Manual](https://cran.r-project.org/web/packages/mirt/refman/mirt.html) [DOC]
- **Edwards, Houts & Cai (2018):** jackknife slope index, based on parameter stability when items are removed; it requires re-estimation. [DOI](https://doi.org/10.1037/met0000121) [ABS]
- **Chen, de la Torre & Zhang (2013):** residuals of Fisher-transformed correlations and log-odds ratios of item pairs. Later papers describe the procedure as using the p-value of the *maximum* z-score to judge absolute fit. **Update:** the paper itself compares the largest z with a Bonferroni limit (p. 128). [DOI](https://doi.org/10.1111/j.1745-3984.2012.00185.x) [ABS; key parts FT later]; [Nájera et al. 2021](https://doi.org/10.3389/fpsyg.2021.614470) [excerpt]; [Shi et al. 2021](https://doi.org/10.3390/psych3040052) [excerpt]
- **GDINA (CRAN):** implements these statistics with Holm as the default correction and draws a heat map of item pairs. [Manual](https://cran.r-project.org/web/packages/GDINA/refman/GDINA.html) [DOC]
- **Latent class analysis:** bivariate residuals with parametric bootstrap p-values, adjusted by Benjamini-Hochberg in an example with 10 pairs. [Oberski 2016](https://doi.org/10.1007/s11634-015-0211-0) [excerpt]
- **Debelak & Koller (2020)** advise against testing all pairs at once because the correction would cost too much power; they recommend hypotheses about selected pairs with a Holm correction. [PMC7003184](https://pmc.ncbi.nlm.nih.gov/articles/PMC7003184/) [FT]

### Inferences
- [INF] Component (b) has a clear theoretical ancestor here: the joint normal distribution of the residual vector is in Liu & Maydeu-Olivares (2013), but only for ML with binary items, and only its diagonal is used. Drawing from the full joint distribution to get order statistics is a small step mathematically; nobody was found who took it in this literature.
- [INF] The Holm-adjusted smallest p-value is a valid test of "is there any misfit", so the *existence* of a joint test for the largest residual is not new. What the envelope adds is use of the dependence among residuals and sensitivity to ranks beyond the first.

### Gaps
- Full texts of Maydeu-Olivares & Liu (2015), Edwards et al. (2018), Chen et al. (2013) and Liu & Thissen (2014) were not accessible. **Update:** Maydeu-Olivares & Liu (2015) and the key parts of Chen et al. (2013) were read later, see above.

## What do posterior predictive checks and Bayesian SEM offer?

### Takeaway
Bayesian work gives each item pair its own reference distribution from replicated data and typically reports pairwise PPP values. No published use of the maximum, of ordered residuals, or of a simultaneous band was found, although blavaan would let a user program such a check.

### Cited Findings
- **Levy, Mislevy & Sinharay (2009):** posterior predictive checks of multidimensionality with a range of discrepancy measures. [DOI](https://doi.org/10.1177/0146621608329504) [ABS; FT later]. **Update:** posterior predictive p-values for each pair, no multiplicity control and no ordered statistic.
- **Levy's dissertation (2006),** the longer version of that work: covers Q3, residual covariance, model-based covariance and log odds ratios per item pair; displays pairs as a matrix of contour ellipses coding PPP values. A text search for "largest", "maximum", "sorted", "ordered", "Q-Q" and "multiple comparison" found no use of an extreme or ordered pairwise statistic. [UMD DRUM](https://drum.lib.umd.edu/handle/1903/3483) [FT, keyword search and selected pages]
- **Levy, Xu, Yel & Svetina (2015):** the standardized generalized dimensionality discrepancy measure (SGDDM) and the standardized model-based covariance, on a correlation-like scale. [DOI](https://doi.org/10.1111/jedm.12070) [ABS]. TAM's manual describes the mean absolute Q3 as similar to SGDDM. [Manual](https://cran.r-project.org/web/packages/TAM/refman/TAM.html) [DOC]
- **Zhu & Stone (2011):** pairwise measures were more powerful than test- or item-level ones for detecting violations of unidimensionality and local independence in graded response models. [DOI](https://doi.org/10.1111/j.1745-3984.2011.00132.x) [ABS]
- **Sinharay, Johnson & Stern (2006):** posterior predictive assessment of IRT models. [DOI](https://doi.org/10.1177/0146621605285517) [record verified, text not read]
- **easyRaschBayes `q3_statistic()` / `q3_post()`** (CRAN, 2026): observed and replicated Q3 for each posterior draw; summary per pair with PPP value; plot of pairs *sorted* by the difference between observed and replicated Q3, optionally only the top `n_pairs`, with the replicated distribution behind each. **Update:** since version 0.4.0 (CRAN, 2026-11-10) `q3_post()` also gives `q3_p_adj`, a one-sided single-step max-T adjustment over the item pairs ([CRAN manual](https://cran.r-project.org/web/packages/easyRaschBayes/refman/easyRaschBayes.html)). The manual page read for this note did not describe it. [Manual page](https://rdrr.io/cran/easyRaschBayes/man/q3_post.html) [DOC]
- **blavaan `ppmc()`:** accepts any function of a lavaan object. The manual's example uses `lavResiduals()` for standardized and correlation residuals, and shows how to export them as a table sorted by average size or PPP value. [Manual](https://cran.r-project.org/web/packages/blavaan/refman/blavaan.html) [DOC]
- **Muthén & Asparouhov (2012):** replace exact zero residual correlations and cross-loadings with small-variance priors; model testing by posterior predictive checking. [DOI](https://doi.org/10.1037/a0026802) [ABS]

### Inferences
- [INF] In blavaan, a user function returning `sort(abs(residual correlations), decreasing = TRUE)` would give PPP values and intervals *per rank*. A Bayesian version of (a) + pointwise (c) is thus a few lines of code away, though the manual does not show it. It should be mentioned as related work.
- [INF] Small-variance priors estimate residual correlations as parameters; they answer "how large is this one", not "how large would the k-th largest be if the model were right".

### Gaps
- Full texts of the Levy and Sinharay journal articles were not accessible during the search. **Update:** Levy et al. (2009) was read later.

## Is there any plot of ordered residual correlations, or a Q-Q plot of local-dependence statistics, with an envelope?

### Takeaway
Yes for p-values: Debelak & Koller (2020) published a Q-Q plot of the p-values of all item pairs with a dashed band. No such plot was found for the residual correlations themselves, and none with a simultaneous envelope or a joint test.

### Cited Findings
- **Debelak & Koller (2020), APM 44(2), 103-117, Figures 1 and 2:** Q-Q plots comparing the p-values of all item pairs with a uniform distribution. Figure 1 shows simulated data with and without a testlet effect, Figure 2 an empirical example with five items. Both show a reference line with dashed limits on both sides; the article does not say how the limits are defined. The authors propose the plot for detecting multidimensionality that no single pair reveals. [Article](https://pmc.ncbi.nlm.nih.gov/articles/PMC7003184/) [FT + figure viewed]
- **How the band was made:** with the R packages car (Q-Q plot) and corrplot. [Same source](https://pmc.ncbi.nlm.nih.gov/articles/PMC7003184/) [FT]. car's Q-Q plot draws a *pointwise* confidence envelope. [car manual](https://cran.r-project.org/web/packages/car/refman/car.html) [DOC]
- **Limits stated by the authors:** the underlying tests work only for the dichotomous Rasch model and need complete data. [Same source](https://pmc.ncbi.nlm.nih.gov/articles/PMC7003184/) [FT]
- **They credit earlier plots** of the p-value matrix (circles) to Sinharay (2005) and Bechger & Maris (2015). [Same source](https://pmc.ncbi.nlm.nih.gov/articles/PMC7003184/) [FT]
- **Raîche (2005):** for eigenvalues of Rasch residual correlation matrices, gives 5th percentile, mean and 95th percentile for each of the first five ranks, and recommends taking criteria from simulations matched to the data. [Rasch Measurement Transactions](https://rasch.org/rmt/rmt191h.htm) [FT]
- **Ludlow (1986):** compares empirical Rasch residuals graphically with baseline residuals from data simulated from the estimates and recalibrated. An early instance of the "what would residuals look like under a correct model" idea. [DOI](https://doi.org/10.1177/014662168601000301) [ABS; FT later]. **Update:** the ordered values in Fig. 1 are residuals of single responses, not of item pairs. Ludlow also compares the eigenvalues of the inter-item residual correlation matrix with those from one simulated data set, partly in a Q-Q plot (pp. 225-227), without a band.
- **Generalized residuals for factor models:** pointwise z statistics with 95% pointwise bands plus overall chi-square-type tests, for the latent density, mean and variance functions. The horizontal axis is the latent variable, not residual rank. [Psychometrika 2025](https://doi.org/10.1017/psy.2025.10037) [FT, keyword search and selected passages]; it extends [Haberman & Sinharay 2013](https://doi.org/10.1080/01621459.2013.835660) [record verified]
- **Sánchez, Houseman & Ryan (2009):** in SEM, graphical residual checks whose null distribution is approximated by efficient simulation. They target distributional and linearity assumptions, using subject-specific residuals. [DOI](https://doi.org/10.1111/j.1541-0420.2008.01022.x) [ABS; FT later]

### Inferences
- [INF] car's envelope is computed as if the points were independent. P-values of item pairs that share items are dependent, so that band is only approximate. Drawing residuals from their joint distribution removes exactly this weakness; this is a concrete argument for the new method.
- [INF] The published plot puts ordering + reference line + band for local-dependence statistics in print six years earlier. The remaining differences are the statistic (correlation size, not p-value), the dependence among pairs, simultaneity, the joint p-value, and data types beyond the dichotomous Rasch model.
- [INF] Rank-wise percentiles of ordered eigenvalues (parallel analysis) are the natural analogy for rank-wise limits of ordered residual correlations and are familiar to the target readership.

### Gaps
- Sinharay (2005) and Bechger & Maris (2015, [DOI](https://doi.org/10.1007/s11336-014-9408-y)) were not read, so their figures are known only from the description by Debelak & Koller.

## What is new in 2022-2026, including preprints?

### Takeaway
The active line is simulation-based cut-offs. easyRasch2 (2026) is the closest recent development and is changing quickly, so it should be rechecked before submission.

### Cited Findings
- **easyRasch2** (2026): see above. [CRAN](https://cran.r-project.org/web/packages/easyRasch2/index.html) [DOC]
- **irtDFI** (APM, online 2026-11-13): dynamic cut-offs for RMSEA, SRMSR, CFI and TLI in polytomous IRT by simulating with increasing local dependence and refitting. Global indices only. [DOI](https://doi.org/10.1177/01466216261506862) [ABS]
- **Yazdani et al. (2026), arXiv preprint on rubric rewards:** an appendix uses a parametric bootstrap with refit for a leave-pair-out Q3; the flag threshold is the 95th percentile of |Q3| over replicates, so about 5% of pairs are flagged under the null. Not a maximum, no ranks. [arXiv 2609.35646](https://arxiv.org/abs/2609.35646) [FT of the appendix]
- **Nason & DeMars (2025):** Q3 values below the usual 0.2 cut-off were still associated with meaningful bias in estimates. [DOI](https://doi.org/10.1111/jedm.12432) [ABS]
- **Noventa et al. (2026):** review and systematization of local-dependence models. [DOI](https://doi.org/10.1017/psy.2026.10099) [ABS]
- **Applied use:** a 2026 validation study compares the observed maximum adjusted Q3 with 95% critical values from a 500-replicate parametric bootstrap, showing that the Christensen approach is used in practice. [DOI](https://doi.org/10.3352/jeehp.2026.23.26) [excerpt]

### Inferences
- [INF] Nason & DeMars is a useful reminder for the article: "within the envelope" means compatible with a correct model, not harmless.

### Gaps
- PsyArXiv/OSF could not be searched directly.

## Which queries were run, and which found nothing?

### Takeaway
The searches for a global envelope, a simulated envelope or a half-normal plot of item-pair residuals in psychometrics returned no match. The Debelak & Koller plot was found only by reading the article, which shows that such figures can be missed by keyword search.

### Cited Findings
Productive:
- Scite: "Critical values for Yen's Q3 local dependence Rasch residual correlations parametric bootstrap"; "posterior predictive model checking residual correlation Q3 SGDDM local dependence item pairs"; "local dependence diagnostics IRT binary data bivariate residuals standardized polytomous multiple testing"; "maximum Fisher-transformed residual correlation cognitive diagnosis absolute fit item pairs Bonferroni log-odds ratio"; "Bayesian structural equation modeling approximate zero residual covariances ..."; "bivariate residuals latent class local dependence parametric bootstrap multiple testing ..."
- Web: R packages simulating Q3 cut-offs; Bayesian maximum/largest Q3 discrepancy; Levy/Mislevy/Sinharay pairwise plots; Raîche eigenvalues; Ludlow 1986; 2024-2026 preprints on simulated reference distributions.
- [PubMed](https://pubmed.ncbi.nlm.nih.gov/): local dependence / independence in titles with IRT or Rasch; Q3 with local dependence and bootstrap, critical value or simulation (3 hits: Christensen; Debelak & Koller; Finch & Jeffers).

No relevant match:
- Web: "Q-Q plot local dependence statistics simulation envelope item pairs IRT residual correlations ordered".
- Web: "global envelope test psychometrics item response theory OR structural equation residuals".
- Web (extended): "half-normal plot / normal probability plot / Q-Q plot, bivariate residuals item pairs latent trait, simulated envelope"; only general regression tools such as hnp.
- PubMed: simulation, simulated or global envelope combined with psychometrics, latent variable, IRT or factor analysis (0 hits).
- PubMed: residual correlations with factor analysis, SEM or IRT and bootstrap, multiple testing, maximum, envelope or quantile (9 hits, none a method of this kind).
- Crossref: "simultaneous test of all pairs local dependence ... max statistic"; "parametric bootstrap largest residual correlations Rasch model"; "global envelope residual correlations factor analysis" (nothing beyond papers already listed).
- Scite: "Q3-based permutation test ..." returned unrelated papers; the article was found by web search.

### Inferences
- [INF] Confidence that no IRT/Rasch/Bayesian paper has the full combination (a)+(b)+(c): fairly high, not certain.

### Gaps
- The arXiv API returned no output (technical failure), so arXiv was covered only through general web search.
- DOIs verified through Scite for: Christensen et al., Debelak & Koller, Finch & Jeffers, Chen et al. 2013, Liu & Maydeu-Olivares, Maydeu-Olivares & Liu, Chen & Thissen, Levy et al. 2009 and 2015, Edwards et al., Muthén & Asparouhov, Johansson 2026, Yen 1984 ([DOI](https://doi.org/10.1177/014662168400800201)), Ludlow, Zhu & Stone, Nason & DeMars, Liu & Thissen, Sinharay et al. 2006, Sánchez et al., Haberman & Sinharay, the 2025 Psychometrika paper, and easyRasch2. The other DOIs come from PubMed, Crossref or Scite search records.
- Year of publication: Scite lists online-first years (Christensen 2016, Debelak & Koller 2019, Finch & Jeffers 2015, Liu & Maydeu-Olivares 2012, Oberski 2015). Issue years are used in these notes.
