# Envelopes, max-type tests and resampling without refitting: relatives of a simultaneous band for ordered absolute residual correlations

> Several papers were read in full after the search; lines marked **Update** say what changed. Where a note and the [review](../../reports/Novost%20p%C3%A1su%20pro%20rezidu%C3%A1ln%C3%AD%20korelace.md) differ, the review holds. [`dev/sources.md`](../../sources.md) describes the papers that are available locally.

Method assessed: (a) sorted absolute residual correlations of a fitted SEM/CFA; (b) null draws from N(0, Q Gamma Q'/n), robust Gamma, no refitting; (c) per-rank median plus pointwise and simultaneous upper limits, the latter a one-sided extreme-rank-length (ERL) global envelope with a joint p-value.

Evidence labels: **[FT]** = relevant passages read in full text (not necessarily the whole paper). **[ABS]** = abstract, publisher page, documentation or an automated page summary only. **[2nd]** = known only through another paper that was read. Unlabelled statements under "Inferences" do not come from a source. Searched 2026-12-23. The SEM/psychometric literature proper is covered in the other three notes in this folder and is touched here only where it surfaced.

**Overall verdict.** No source found has (a)+(b)+(c) together, inside or outside SEM. Every ingredient has a clear precedent. The defensible claim is a new *combination and application*, not a new statistical principle. Closest relatives:

| Relative | (a) ordered abs. (residual) correlations | (b) null draws, no refit, estimation accounted for | (c) per-rank median + simultaneous band + joint p | Evidence |
|---|---|---|---|---|
| Hills 1969 | Yes, but raw correlations, no model | No (independent-normal reference) | No | ABS; FT later |
| Christensen, Makransky & Horton 2017 (Q3) | Only the maximum; extension to largest and second largest suggested in one sentence | No: parametric bootstrap with re-estimation | No (percentiles of the maximum) | FT |
| Atkinson 1981; hnp (Moral et al. 2017) | Same plot form, regression residuals | No: simulate and refit (Atkinson: standard normal responses, no estimated parameters needed) | Pointwise envelope only | 2nd / ABS; FT later |
| Aldor-Noiman et al. 2013; Buja & Rolke 2006 | Order statistics of iid data; Buja & Rolke also bootstrap intervals for raw correlations | Simulation of iid order statistics; other resampling in Buja & Rolke | Simultaneous band, yes; not ERL | FT / ABS; FT later |
| Warton 2022 | Sorted regression residuals (signed) | No: parametric bootstrap with refit | Global envelope via GET (studentized MAD, not ERL) | FT |
| Myllymaki et al. 2017; GET 2024 | No | No (composite nulls: two-stage simulation) | Yes; the one-sided ERL envelope only in GET 2024 | FT |
| Lin, Wei & Ying 2002; gof (Holst 2015); Sanchez et al. 2009 | No: cumulative casewise residuals | Yes, including for SEM | Supremum test; gof plots a "95% prediction band" (pointwise or simultaneous is not stated) | FT for gof, ABS for others; FT later |
| Guo & Tang 2021 | Maximum discrepancy of the covariance of estimated residuals vs a structure | Yes: multiplier bootstrap adjusted for estimation | Maximum only | ABS; FT later |
| Leung & Drton 2018 | Maximum studentized tetrad, one-factor model included | Multiplier bootstrap, no model fit at all | Maximum only | ABS; FT later |
| Mosaic permutation test 2024 | Mean, or a quantile, of per-variable maximum abs. residual correlations; factor model with preset loadings | Permutation, no asymptotics | Scalar p-value | FT |
| Heiny, Mikosch & Yslas 2021 | k largest entries of a correlation matrix (order statistics) | Analytic limit, independence null | Joint test of k largest (signed entries); no plot | ABS; FT later |
| Horn 1965 parallel analysis | Ordered eigenvalues, not residuals | Simulated null data | Per-rank mean only; percentiles came later | ABS; FT later |

## 1. Half-normal and Q-Q plots with envelopes, and their use on correlations

### Takeaway
A graphical screen of ordered absolute correlations against a null reference is at least as old as Hills (1969), and simultaneous simulation-calibrated bands for ordered statistics date from Buja & Rolke (2006) and Aldor-Noiman et al. (2013). No application of a simulated envelope, pointwise or simultaneous, to residual correlations was found.

### Cited Findings
- **Earliest precedent for (a).** Hills proposes half-normal plotting to pick out coefficients in a large correlation matrix that are too large to come from zero population values; the second technique in the paper is visual clustering of variables. [ABS] — [Hills 1969, Biometrika 56:249-253, publisher page](https://academic.oup.com/biomet/article-abstract/56/2/249/218626?redirectedFrom=fulltext)
- According to a search-engine extract of the paper (the full text could not be opened), Hills plots Fisher-z values, acknowledges that the 78 values from a 13-variable matrix are not independent, and ignores that dependence; the example has 48 students. **Update:** confirmed in the full text (p. 249). The reference is a straight line; there is no band, simulation or fitted model. [ABS, extract; FT later] — [Hills 1969, Semantic Scholar record](https://www.semanticscholar.org/paper/On-looking-at-large-correlation-matrices-Hills/027fe66527334cc21927756bbc96a2e578e130f4)
- P-value plots for many tests (Schweder & Spjotvoll 1982) are described, in a search extract, as closely related to the half-normal plot of Daniel (1959) and to its application to correlation coefficients by Hills. [ABS, extract] — [Schweder & Spjotvoll 1982](https://doi.org/10.1093/biomet/69.3.493); [Daniel 1959](https://doi.org/10.1080/00401706.1959.10489866)
- Atkinson (1981) used simulation to establish an envelope for a half-normal plot of regression residuals. **Update:** read later. The envelope is the minimum and maximum of 19 samples of standard normal responses; using it as a test would need further simulations to find its size (p. 15). [2nd, stated in Aldor-Noiman et al., p. 253; FT later] — [Atkinson 1981](https://doi.org/10.1093/biomet/68.1.13); [Aldor-Noiman et al. 2013](https://doi.org/10.1080/00031305.2013.847865)
- Moral, Hinde & Demetrio (hnp) build *pointwise* envelopes around half-normal plots by simulating responses, refitting and recomputing residuals; Warton warns that pointwise envelopes do not correct for multiplicity. [2nd, stated in Warton; FT later] — [hnp, JSS 81(10)](https://doi.org/10.18637/jss.v081.i10); [Warton, arXiv:2208.01811](https://arxiv.org/pdf/2208.01811)
- Aldor-Noiman et al.: per-order-statistic Beta intervals, with a common local level calibrated by simulation so that the whole band has simultaneous coverage. This is equal local levels applied to order statistics of an iid sample. They present it as a special case of Buja & Rolke's "Calibration for Simultaneity" and call the result tail-sensitive (TS) bands. Sec. 2.3 extends it to a normal distribution with estimated mean and SD. [FT, secs. 2.1 and 2.3] — [Aldor-Noiman et al. 2013](https://doi.org/10.1080/00031305.2013.847865)
- Buja & Rolke (2006, unpublished manuscript): choose, from a one-parameter family of nested regions, the one whose estimated simultaneous coverage hits the target; meant for Q-Q curves, CDFs, smooths and functional data, with resampling or permutation. **Update:** read later. Sec. 5.5 (pp. 22-24) builds simultaneous bootstrap intervals for the three pairwise correlations of three variables, i.e. raw correlations, neither residual nor ordered. The PDF has no date; 2006 is the year used by Aldor-Noiman et al. [ABS; FT later] — [Buja & Rolke manuscript](https://faculty.wharton.upenn.edu/wp-content/uploads/2012/05/Paper-sim.pdf)
- The R package qqconf gives equal-local-level simultaneous bands for Q-Q plots. [ABS; FT later] — [Weine, McPeek & Abney 2023, JSS 106(10)](https://doi.org/10.18637/jss.v106.i10)
- **Closest graphical analogue with a global envelope on sorted model residuals:** Warton defines the test function as the sorted residual and puts a GET global envelope around the Q-Q plot. It is for univariate-response regression, simulates data, refits every time, and uses the studentized MAD envelope (`type = "st"`), not ERL. He notes that the method is often conservative with estimated parameters. [FT, secs. 2.1 and 3] — [Warton, arXiv:2208.01811](https://arxiv.org/pdf/2208.01811); published version [The American Statistician](https://doi.org/10.1080/00031305.2022.2139294)
- **Closest existing software plot for factor-analysis residuals:** `psych::plot.residuals()` draws a normal Q-Q plot of (standardized) residual correlations, or their squares against chi-square(1), with a `qqline` and labels on the worst pairs. No simulated or theoretical band is drawn. [ABS: automated summary of source code] — [psych source](https://rdrr.io/cran/psych/src/R/residuals.psych.R); [psych help page](https://search.r-project.org/CRAN/refmans/psych/html/plot.psych.html)

### Inferences
- Hills is the necessary citation for (a). The step from Hills to the assessed method is: model residuals instead of raw correlations, a reference that respects dependence and parameter estimation, and a simultaneous band.
- The one-sided ERL band is close in spirit to a one-sided equal-local-levels band, with simulated instead of analytic marginals. "First simultaneous band for ordered statistics" would be false.
- Classical Q-Q or half-normal references assume independent, identically distributed points. Residual correlations have unequal variances and strong dependence (they are linearly constrained by the fit), which is the real argument for simulating the joint law.

### Gaps
- Hills 1969 was not readable in full during the search. **Update:** read later, see above.
- Atkinson (1985, book) was neither read nor verified.
- Not all papers citing Hills could be listed (Semantic Scholar refused the request), so a successor that uses residual correlations cannot be excluded.

## 2. Global envelope tests and extremal depth

### Takeaway
The ERL envelope, its one-sided form and its p-value come entirely from the GET literature. No application to correlation matrices, residual correlations, covariance structures, factor analysis, networks or psychometrics was found.

### Cited Findings
- Myllymaki et al. (2017) introduce the rank envelope and, in sec. 6.1, the rank-length/rank-count ordering that refines the extreme rank. The application area is spatial point processes. [FT] — [Myllymaki et al. 2017, JRSS B](https://doi.org/10.1111/rssb.12172)
- They warn that plugging in estimated parameters can make the Monte Carlo test conservative, and adapt a two-stage correction (sec. 7). [FT] — [Myllymaki et al. 2017](https://doi.org/10.1111/rssb.12172)
- GET (2024) says that with estimated parameters the classical Monte Carlo test can be liberal *or* conservative; `GET.composite()` implements a two-stage adjustment (sec. 3.3, App. C). ERL is defined there also for one-sided alternatives (App. A). [FT] — [Myllymaki & Mrkvicka 2024, JSS 111(3)](https://doi.org/10.18637/jss.v111.i03)
- GET (2024) already discusses Q-Q envelopes and compares itself with Aldor-Noiman et al.; the authors report, from an unpublished study, that the composite version of Aldor-Noiman's test misses its nominal level. [FT, secs. 1.2 and 3.3] — [Myllymaki & Mrkvicka 2024](https://doi.org/10.18637/jss.v111.i03)
- GET (2024) frames global envelopes as a general solution to multiple testing in Monte Carlo tests. [FT] — [Myllymaki & Mrkvicka 2024](https://doi.org/10.18637/jss.v111.i03)
- A keyword search of both local GET PDFs for correlation matrices, residual correlations, factor analysis, covariance structures, psychometrics and networks gave no hits. [FT search] — [Myllymaki et al. 2017](https://doi.org/10.1111/rssb.12172); [Myllymaki & Mrkvicka 2024](https://doi.org/10.18637/jss.v111.i03)
- Applications that surfaced in searches were functional ANOVA, functional GLM, quantile regression and tests of independence. [ABS] — [functional GLM](https://arxiv.org/pdf/1902.04926); [one-way functional ANOVA](https://arxiv.org/pdf/1612.03608); [quantile regression](https://link.springer.com/article/10.1007/s11222-025-10774-9); [graphical independence tests](https://arxiv.org/pdf/2008.06327)
- Extremal depth (Narisetty & Nair 2016) is a related ordering of functions that yields simultaneous central regions. Existence verified; paper not read. — [Narisetty & Nair 2016](https://doi.org/10.1080/01621459.2015.1110033)

### Inferences
- The composite-null warning matters for the article. Drawing from N(0, Q Gamma Q'/n) builds first-order parameter estimation into the null through Q, so the usual plug-in problem is addressed differently from two-stage simulation. The remaining error comes from finite n and from estimating Gamma. This needs a size simulation, not an assertion.
- Exact Monte Carlo level statements in GET require exchangeability of observed and simulated vectors, so here the test is only asymptotically valid.

### Gaps
- Two independent queries for ERL/global envelopes in psychometric or covariance settings found nothing. The absence is evidence from searching, not proof.

## 3. Max-type tests of correlation or covariance structure, and the Gaussian multiplier bootstrap

### Takeaway
Rank 1 of the proposed band is a max-type test, and max tests of residual covariance against a structure with estimated parameters already exist (Guo & Tang 2021). Outside SEM, the ordered-k-largest idea exists asymptotically for an independence null (Heiny et al. 2021). Neither yields a band over all ranks for a fitted factor model.

### Cited Findings
- **Independence null, maximum only:** Jiang (2004) gives the limit law of the largest entry of a sample correlation matrix; Cai & Jiang (2011) extend this to coherence and covariance-structure testing; Drton, Han & Shi (2020) treat maxima of rank correlations. Titles and DOIs verified; not read. — [Jiang 2004](https://doi.org/10.1214/105051604000000143); [Cai & Jiang 2011](https://doi.org/10.1214/11-aos879); [Drton, Han & Shi 2020](https://doi.org/10.1214/19-aos1926)
- Cai, Liu & Xia (2013) concern two-sample covariance testing and support recovery, so they are more distant. Verified; not read. — [Cai, Liu & Xia 2013](https://doi.org/10.1080/01621459.2012.758041)
- **Ordered k largest:** Heiny, Mikosch & Yslas give the joint limit of the k largest off-diagonal entries of the sample correlation matrix (Cor. 3.8) and propose tests based on the k largest entries and on spacings (sec. 4.3), for iid components. **Update:** checked in the PDF. The results concern signed entries, not absolute values; Cor. 3.8 covers correlations, and the tests in sec. 4.3 are written for covariances. There are no figures. [ABS: automated summary of most of the HTML version; FT later] — [Heiny et al., arXiv:2002.07771](https://ar5iv.arxiv.org/html/2002.07771); [AAP 2021](https://doi.org/10.1214/20-aap1597)
- **Engine for simulated maxima:** Chernozhukov, Chetverikov & Kato (2013) approximate the maximum of a high-dimensional sum by the maximum of a Gaussian vector with the same covariance, with a multiplier bootstrap when the covariance is unknown. [ABS; confirmed in the PDF later] — [Chernozhukov et al. 2013](https://doi.org/10.1214/13-aos1161)
- **Closest max-type relative for covariance *structure* with estimated parameters:** Guo & Tang test covariance structures when the vectors of interest are model residuals and the specification has nuisance parameters. The statistic is a maximum discrepancy, and, according to the abstract, the multiplier bootstrap is adjusted for both sources of estimation error. **Update:** the formulas have explicit terms only for the variances behind correlations (Eq. 7) and for the nuisance parameters (Eq. 13). The error in the estimated regression or factor part is assumed to be small enough (Assumptions 4-6). [ABS; FT later] — [Guo & Tang 2021, Biometrika 108:335-351](https://doi.org/10.1093/biomet/asaa073)
- **Closest max-type relative for the one-factor model:** Leung & Drton test Gaussian latent tree models, including the star tree (one-factor model), with the maximum studentized tetrad and a multiplier bootstrap. The model is never fitted and ordered statistics are not plotted. [ABS: automated summary of the HTML full text; checked in the PDF later] — [Leung & Drton 2018, arXiv:1810.11526](https://arxiv.org/html/1810.11526)
- **Closest use of residual correlations in a factor model:** the mosaic permutation test uses the mean, over variables, of each variable's maximum absolute residual correlation, and sec. 5 adds a *quantile* of those maxima with an adaptive choice of quantile. The exposures (loadings) are preset, not estimated from the same data, and the output is a p-value, not a rank plot. [FT, secs. 1.2, 2.2, 5.1] — [Spector et al. 2024, arXiv:2404.15017](https://arxiv.org/pdf/2404.15017)
- The same paper shows that a *naive* bootstrap of this statistic (rows of the estimated residuals resampled, no refitting) gives a false positive rate near 100% in its simulation, because estimated residuals have a different covariance from true ones and p is not small relative to T. [FT, secs. 1.3 and 2.2] — [Spector et al. 2024](https://arxiv.org/pdf/2404.15017)
- Fan, Shao & Zhou (2018) derive the null law of the maximum spurious correlation, also for residuals from regularized fits, by multiplier bootstrap. They tabulate the observed value next to the bootstrap *median and upper quantile* for models of different size s. [FT, abstract, secs. 5 and 6.5, Table 5 in sec. 6.5] — [Fan, Shao & Zhou, arXiv:1502.04237](https://arxiv.org/pdf/1502.04237); [Annals of Statistics 2018](https://doi.org/10.1214/17-aos1575)

### Inferences
- With only rank 1 kept, the method reduces to a standard single-step max test under a simulated Gaussian law, i.e. nothing new in principle. What the further ranks add is sensitivity to several moderate residuals and a display; whether that adds power over max or SRMR-type tests must be shown.
- Drawing from N(0, Q Gamma-hat Q'/n) with an empirical fourth-moment Gamma is, to first order, equivalent to a Gaussian multiplier bootstrap of the projected casewise contributions. The article should say so and cite Chernozhukov et al. and Lin et al.
- The mosaic paper's bootstrap failure is a warning for large p relative to n, where a fixed-p asymptotic normal law for residuals may be poor. It does not directly refute a fixed-p SEM approximation that includes Q.

### Gaps
- Guo & Tang could not be read in full during the search. **Update:** read later, without the online supplement. Section 2.3 covers a latent factor model estimated by principal components; SEM and CFA are not mentioned. The bootstrap subtracts the first-order effect of the estimated nuisance parameters, see above. Only the maximum is used, with no lower ranks and no band.

## 4. Resampling from the asymptotic law without refitting

### Takeaway
Ingredient (b) is an established diagnostic principle, already applied to latent variable models, but to cumulative casewise residuals rather than residual correlations.

### Cited Findings
- Lin, Wei & Ying (2002) is the source credited for simulating the null process of cumulative residuals. [2nd, via Holst; FT later] — [Lin, Wei & Ying 2002](https://doi.org/10.1111/j.0006-341x.2002.00001.x)
- The gof package expands the residual process around the true parameter, substitutes the score-based expression for the estimation error and multiplies casewise terms by N(0,1) variables. It therefore accounts for parameter estimation without refitting. P-values use Kolmogorov-Smirnov and Cramer-von Mises functionals. [FT, sec. 2.1, eqs. 6-9 for generalized linear models, eqs. 10-11 for the test statistics] — [Holst 2015, arXiv:1507.01173](https://arxiv.org/pdf/1507.01173)
- gof covers linear SEMs fitted with the lava package (secs. 2.2, 3.2). Its plots show null realizations and a 95% prediction band for the simulated processes; the article does not say whether it is pointwise or simultaneous. The residuals are individual-level and target functional form, links and covariate effects. [FT] — [Holst 2015](https://arxiv.org/pdf/1507.01173)
- Sanchez, Houseman & Ryan (2009) extend subject-specific residual tests to SEMs, with graphical displays and null distributions from efficient simulation. They contrast this with classical SEM diagnostics based on aggregated data. **Update:** read later. Normality is tested with an approximate parametric bootstrap, linearity with a multiplier method (Su & Wei 1991; Pan & Lin 2005), both without refitting (sec. 3). The Q-Q plots have pointwise 95% intervals (Fig. 3). [ABS; FT later] — [Sanchez et al. 2009, Biometrics](https://doi.org/10.1111/j.1541-0420.2008.01022.x)
- Hothorn, Bretz & Westfall (2008) give the general framework for simultaneous inference from asymptotically normal parameter estimates. **Update:** checked later. The limits come from the multivariate normal or t distribution, not from resampling. — [Hothorn et al. 2008](https://doi.org/10.1002/bimj.200810425)

### Inferences
- "Simulated reference for SEM residuals without refitting" is not new as a phrase; Sanchez et al. and gof must be cited. The new element is the target: the p(p-1)/2 model-level residual correlations, ordered.
- Simultaneous limits for residual correlations could also be had from a max-T approach in the Hothorn et al. framework. A max-T limit is one cut-off for all pairs on the z scale; on the scale of the residual correlations it is a multiple of the SE of each pair. The ERL band varies by rank. This is a natural comparator.

### Gaps
- Westfall & Young's resampling-based max-T (book) was not searched or verified separately.
- Sanchez et al.'s simulation details were not readable during the search (403 on the open copy). **Update:** the paper was read later; its residuals are those of single persons, not residual correlations.

## 5. Ordered statistic with a reference: parallel analysis and visual inference

### Takeaway
Parallel analysis is the best-known analogue in factor analysis: ordered quantities plotted against a per-rank null reference. The references found are pointwise and concern eigenvalues.

### Cited Findings
- Parallel analysis (Horn 1965) compares the observed scree with that of random data of the same size. **Update:** read later. Horn averages the roots of each rank over K random data sets and uses K = 1 in the example; there are no percentiles. [ABS, via the psych documentation; FT later] — [Horn 1965](https://doi.org/10.1007/bf02289447); [psych::fa.parallel](https://search.r-project.org/CRAN/refmans/psych/html/fa.parallel.html)
- Buja & Eyuboglu (1992) is a further methodological discussion of parallel analysis. **Update:** read later. It gives null quantiles and p-values for each rank, no joint band or test, and calls the inference "quasi" for all ranks but the first (p. 510). Tests of later eigenvalues also lose power because the eigenvalues have a fixed sum (p. 518). — [Buja & Eyuboglu 1992](https://doi.org/10.1207/s15327906mbr2704_2)
- Stata's scree-plot confidence intervals are documented as not adjusted for simultaneous inference. [ABS, search extract] — [Stata mvscreeplot](https://www.stata.com/manuals/mvscreeplot.pdf)
- Buja et al. (2009) formalize inference for plots used in exploratory analysis and model diagnostics. Verified; not read. — [Buja et al. 2009](https://doi.org/10.1098/rsta.2009.0120)

### Inferences
- "Parallel analysis for residual correlations, with a simultaneous band" is a helpful description for applied readers and signals honest borrowing. The null differs: the fitted model is correct, not that variables are independent.

### Gaps
- One query for a simultaneous or global-envelope band around a scree plot found none; this side question was not pursued further.

## 6. Psychometrics and networks: largest residual (partial) correlations

### Takeaway
The nearest psychometric precedent is the simulated null distribution of the *maximum* residual correlation for Rasch models, whose authors explicitly mention going on to the second largest. This is the strongest threat to a broad novelty claim. No equivalent was found for network models.

### Cited Findings
- **Closest precedent found.** Christensen, Makransky & Horton simulate data under a fitted Rasch model, re-estimate item and person parameters, compute the residual correlation matrix and take its largest value, giving 95th and 99th percentiles. They recommend a parametric bootstrap for each application. [FT, accepted manuscript] — [White Rose manuscript](https://eprints.whiterose.ac.uk/id/eprint/106017/1/Critical%20Values%20for%20Yen%E2%80%99s%20Q3.%20Identification%20of%20Local%20Dependence%20in%20the%20Rasch%20model%20using%20Residual%20Correlations.pdf); [DOI 10.1177/0146621616677520](https://doi.org/10.1177/0146621616677520)
- In the empirical example they remark that the bootstrap could be extended from the maximum to the distribution of the largest and second-largest Q3. They do not carry it out, and offer no band or joint test. [FT] — [same manuscript](https://eprints.whiterose.ac.uk/id/eprint/106017/1/Critical%20Values%20for%20Yen%E2%80%99s%20Q3.%20Identification%20of%20Local%20Dependence%20in%20the%20Rasch%20model%20using%20Residual%20Correlations.pdf)
- Differences from the assessed method: signed Q3 (largest positive value), Rasch person-item residuals, and full simulation with re-estimation. [FT] — [same manuscript](https://eprints.whiterose.ac.uk/id/eprint/106017/1/Critical%20Values%20for%20Yen%E2%80%99s%20Q3.%20Identification%20of%20Local%20Dependence%20in%20the%20Rasch%20model%20using%20Residual%20Correlations.pdf)
- In SEM, Maydeu-Olivares (2017) recommends examining the largest residual correlations and accounting for multiple testing, for instance with Bonferroni. No ordered reference is given in the passages read. [FT, passages] — [Maydeu-Olivares 2017, Psychometrika](https://doi.org/10.1007/s11336-016-9552-7)
- Gaussian graphical models: Drton & Perlman (2007) select edges by multiple testing of (partial) correlations with error control. [ABS] — [Drton & Perlman 2007](https://doi.org/10.1214/088342307000000113)
- Le, Zhong & Leng test whether a given graph is adequate, with a Gumbel limit under the null. [ABS] — [arXiv:2212.06931](https://arxiv.org/abs/2212.06931)
- The psychometric Network Comparison Test is a permutation test of two groups' networks (structure, edges, global strength), not a check of one model's residuals. [ABS] — [van Borkulo et al. 2023](https://doi.org/10.1037/met0000476)

### Inferences
- An honest novelty sentence: "Reference distributions for the largest residual correlation have been simulated in Rasch models (Christensen et al., 2017), and half-normal plots have been used for raw correlations (Hills, 1969); we extend these to all ranks of the residual correlations of a fitted SEM, draw the reference from the asymptotic law without refitting, and add a simultaneous global envelope."
- Avoid "first simulated reference for residual correlations" and "first test of the largest residual correlation".

### Gaps
- Two queries for bands or max tests on residual partial correlations in psychometric networks found nothing. Posterior predictive checks of item-pair association in IRT were searched once without a relevant hit, although that literature exists and may contain ordered displays.

## 7. What is borrowed, what appears new, and the search log

### Takeaway
Borrowed: the ordered-correlation display, the asymptotic null draws and the ERL envelope. Apparently new: their combination for ordered absolute residual correlations of a fitted SEM.

### Cited Findings
- Borrowed for (a): [Hills 1969](https://doi.org/10.1093/biomet/56.2.249); half-normal envelopes from [Atkinson 1981](https://doi.org/10.1093/biomet/68.1.13).
- Borrowed for (b): [Lin, Wei & Ying 2002](https://doi.org/10.1111/j.0006-341x.2002.00001.x), [Holst 2015](https://arxiv.org/pdf/1507.01173), [Chernozhukov et al. 2013](https://doi.org/10.1214/13-aos1161).
- Borrowed for (c): [Myllymaki et al. 2017](https://doi.org/10.1111/rssb.12172), [Myllymaki & Mrkvicka 2024](https://doi.org/10.18637/jss.v111.i03); global envelopes on sorted residuals from [Warton 2022](https://doi.org/10.1080/00031305.2022.2139294).

### Inferences
- Reviewers will probably ask for comparisons with (i) the maximum alone, (ii) Bonferroni/Holm on standardized residuals, (iii) an SRMR/CRMR exact-fit test and (iv) a parametric bootstrap with refitting.
- Confidence that no exact equivalent exists outside SEM: moderate. Searches were broad but keyword-based, and two key papers (Hills; Guo & Tang) were not readable in full. **Update:** both were read later, and the conclusion did not change.

### Gaps
- **DOI checks.** All DOIs cited above for journal articles were confirmed with Scite's reference checker. For Aldor-Noiman et al. use 10.1080/00031305.2013.847865 (also printed in the local PDF); 10.1080/00031305.2014.970871 is a separate 2014 item that repeats the article's citation as its title (probably a correction notice, not read). Buja & Rolke (2006) is an unpublished manuscript without a DOI.
- **Year.** Several items have different online and print years (Myllymaki 2016/2017, Guo & Tang 2020/2021, Christensen 2016/2017, Warton 2022/2023).
- **Queries that found relevant items:** Hills + half-normal + correlation matrices (2 variants); simulated envelope half-normal residual correlations factor analysis SEM (found Warton, no SEM use); maximum residual correlation test factor model bootstrap (mosaic); Gaussian multiplier bootstrap covariance structure estimated parameters; Drton/Leung maxima and latent trees; Guo & Tang; Heiny/Mikosch/Yslas; Sanchez/Houseman/Ryan; largest residual correlation parametric bootstrap local dependence (Christensen); psych residual Q-Q plot; Buja & Rolke; Drton & Perlman.
- **Queries that found no equivalent:** "global envelope" with correlation matrix / residual correlations / factor analysis / structural equation; "extreme rank length" with network / covariance / psychometrics / item response; Q-Q plot of pairwise or partial correlations with a confidence band; scree plot with a simultaneous band or global envelope; simultaneous max-statistic test of standardized residual covariances in SEM; psychometric network largest residual partial correlation; GGM fit with ordered residual plot; ordered bivariate residuals under a latent trait model with a reference band; sorted residual correlations against a simulated per-rank 95% quantile; LISREL Q-Q plot of standardized residuals (no primary source surfaced).
- Two Scite keyword searches (half-normal plot of correlations; cumulative residuals in latent variable models) returned almost only irrelevant hits and carry no weight as negative evidence.
