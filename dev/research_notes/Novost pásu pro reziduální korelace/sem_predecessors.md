# SEM / factor-analysis predecessors of a reference band for the largest residual correlations

> Several papers were read in full after the search; lines marked **Update** say what changed. Where a note and the [review](../../reports/Novost%20p%C3%A1su%20pro%20rezidu%C3%A1ln%C3%AD%20korelace.md) differ, the review holds. [`dev/sources.md`](../../sources.md) describes the papers that are available locally.

Date: 2026-12-23. Evidence tags on every finding:
**[FT]** = relevant passage read in full text (not necessarily the whole paper); **[EX]** = only an indexed excerpt or search snippet; **[AB]** = abstract only; **[DOC]** = software documentation; **[2nd]** = reported by another paper that was read.

Components of the method being assessed: **(a)** ordered absolute residual correlations (hopper plot); **(b)** residual vectors drawn from N(0, Q Gamma Q'/n) with robust Gamma, no refitting; **(c)** per-rank median and upper limit, pointwise and simultaneous (one-sided extreme-rank-length global envelope with a joint p-value).

## Summary table: closest predecessors

### Takeaway
No SEM/CFA publication with (a)+(b)+(c) was found, and none with (b)+(c) for ordered residuals. The closest precedent is in Rasch/IRT, not SEM: Christensen et al. (2017) simulate the null distribution of the largest residual correlation (Q3,max) and explicitly suggest extending this to the largest and second largest. A claim such as "first reference distribution for the largest residual correlation in latent variable modelling" would be false; a claim limited to SEM residual correlations, all ranks, simultaneous band and no refitting survived this search.

### Cited Findings

| Predecessor | (a) ordered abs. residuals | (b) draws from asymptotic null, robust Gamma, no refit | (c) per-rank limits, simultaneous + joint p | What it has instead |
|---|---|---|---|---|
| [Christensen, Makransky & Horton 2017](https://doi.org/10.1177/0146621616677520) [FT] (Rasch) | Partly: maximum only; 2nd largest suggested in one sentence | No: full parametric bootstrap, 10,000 simulated data sets | Partly: 95th/99th percentile of the maximum, i.e. a valid global test for rank 1; no plot by rank, no envelope | Null distribution of Q3,max and of Q3,max minus mean Q3 |
| [easyRasch2 (CRAN 1.5.0, 2026-12-15)](https://cran.r-project.org/web/packages/easyRasch2/refman/easyRasch2.html) [DOC] (Rasch) | Partly: can show the n pairs with the largest departure | No: simulates data sets and recomputes Q3 | Partly: per-pair simulated intervals (explicitly not corrected) plus Westfall-Young step-down adjusted p-values | Simultaneous test by pair, not by rank |
| [Fife, Brunwasser & Merkle 2023](https://doi.org/10.1037/met0000468) [FT of author manuscript] | **Yes** (origin) | No | No | Zero-centred +/- abs(residual) lines; overlay of a second model |
| [Maydeu-Olivares 2017](https://doi.org/10.1007/s11336-016-9552-7) [FT] | Partly: advises reporting the six largest | Asymptotic distribution of the residual vector is there, used for single z tests and SRMR/CRMR; no draws | No: Bonferroni advised; personal limit abs(r) < .10 | Theory needed for (b) |
| [Maydeu-Olivares & Shi 2017](https://doi.org/10.1027/1614-2241/a000129) [FT] | Partly: "inspect the largest" | As above (NT and ADF) | No: Bonferroni over all t residuals applied in the example; Benjamini-Hochberg mentioned | Multiplicity-corrected tests of individual residuals |
| [Shi, Maydeu-Olivares & DiStefano 2018](https://doi.org/10.1080/00273171.2018.1476221) [FT of accepted ms.] | Partly: studies the largest abs. standardized residual covariance | No: population values only | No: population reference value for the maximum, explicitly not a sample cutoff | **Cutoff for the largest residual** (.10 close, .15 acceptable), with SRMR |
| [McNeish 2025](https://doi.org/10.1080/10705511.2025.2473342) [FT of 2024 preprint] | No | No: analytic Opdyke distribution, sample size does not enter, no simulation | No: element-wise percentiles, approximate fit | Element-specific replacement of the .10 rule |
| [Ogasawara 2001](https://doi.org/10.1007/bf02294443) [FT] | No | Supplies the asymptotic covariances under normal-theory ML; the discussion outlines other estimators and distributions (pp. 432-433) | No | Standard errors of residuals and residual-based indices |
| Joreskog & Sorbom's LISREL Q-plot, via Kline (2023, 5th ed.), p. 146 [2nd] | Partly: all signed standardized residuals, ordered against normal quantiles | No | No band; Kline calls its reading "rather subjective" | Visual reference line for ordered residuals |
| [Mplus note on standardized residuals 2007](https://www.statmodel.com/download/StandardizedResiduals.pdf) [FT] | No | No | No: warns that with > 20 residuals at least one abs(z) > 1.96 is expected | States the multiplicity and dependence problem |
| [Thoemmes, Rosseel & Textor 2018](https://doi.org/10.1037/met0000147) [EX; FT later, passage] | No | No | No: Bonferroni-Holm for 27 tetrad tests | Multiplicity-corrected local fit tests (tetrads, d-separation) |
| [Meyer 2025, dissertation](https://api.drum.lib.umd.edu/server/api/core/bitstreams/d1fcfbb3-6f12-4e7e-9fce-baeb696e7048/content) [FT, parts] | No | No | No | "Misfit proportion test": share of global misfit in a chosen subset of constraints |
| [blavaan `ppmc()`](https://rdrr.io/cran/blavaan/man/ppmc.html) [DOC] | Partly: summary table sortable by mean residual or PPP | No: MCMC posterior predictive | No: element-wise PPP, no correction described; a user-written max discrepancy would be possible | Simulated reference for each residual |

### Inferences
- The combination is new as far as this search shows; the ingredients are not. (a) is Fife et al.; the asymptotic theory in (b) is Browne/Ogasawara/Maydeu-Olivares; the idea of a simulated null for the largest residual correlation is Christensen et al.
- The safest novelty statement: a rank-wise and simultaneous reference band for *all* ordered absolute residual correlations of a fitted SEM/CFA, computed without refitting and usable for continuous, ordinal, mixed and incomplete data.

### Gaps
- Absence of evidence from keyword search is not proof. Not read: LISREL manuals, textbooks other than Kline, SEMNET, conference abstracts, non-English literature (the Japanese literature is a plausible blind spot).

## Q1. Test, critical value or cutoff for the largest residual, and multiplicity-corrected tests of individual residuals

### Takeaway
Yes for rules of thumb and for corrected individual tests; no for a sampling-based critical value of the maximum in SEM. The Bonferroni advice in Maydeu-Olivares (2017) and Maydeu-Olivares & Shi (2017) already is a (conservative) simultaneous test of the largest standardized residual, so a paper must compare with it.

### Cited Findings
- Hu and Bentler (1995, p. 98) already give a rule for the largest residual: if the largest observed-reproduced correlation discrepancy is also small, "say .10", the model is only marginally wrong for some variables. [2nd: quoted in McNeish] — [McNeish preprint, Sec. 3.2](https://doi.org/10.31234/osf.io/v4xsu)
- Shi et al. (2018) propose a two-index strategy: largest absolute standardized residual covariance plus SRMR relative to average communality. Acceptable fit: maximum <= .15 with SRMR <= .10 times mean R2; close fit: maximum <= .10 with SRMR <= .05 times mean R2. [FT] — [accepted manuscript](https://par.nsf.gov/servlets/purl/10099156)
- The same paper states that these are population values and "not sample cutoffs", that comparing the sample maximum with them may be improper unless n is very large, and that sampling variability should be handled with CIs or tests, with Bonferroni or Benjamini-Hochberg when several residuals are considered. It calls for further work on using individual standardized residuals to judge overall fit. [FT] — [same](https://par.nsf.gov/servlets/purl/10099156)
- Maydeu-Olivares (2017, p. 552): decide with CIs or z statistics which residuals can be attributed to chance, and "it is necessary to account for multiple testing", for instance by Bonferroni. Close fit in his view: CRMR <= .05 provided no statistically significant residual correlation exceeds .10 in absolute value. [FT] — [Psychometrika](https://doi.org/10.1007/s11336-016-9552-7)
- Maydeu-Olivares (2017, p. 554): report the six largest standardized residual covariances (or residual correlations) with significance or CIs; .10 is his "personal criterion" for the largest. [FT] — [Psychometrika](https://doi.org/10.1007/s11336-016-9552-7)
- Maydeu-Olivares & Shi (2017, pp. 23-24, 28): many z tests are examined at once, so control the error rate; Bonferroni over all nonredundant covariances is the most convenient way. Applied in their example as .05/28 = .0018; Benjamini-Hochberg named as more precise. [FT] — [Methodology](https://doi.org/10.1027/1614-2241/a000129)
- Mplus documentation (2007): residual z tests are dependent, "standard multiple testing theory" should be used, and with more than 20 residuals at least one value above 1.96 is expected even for a correct model. [FT] — [Standardized Residuals in Mplus](https://www.statmodel.com/download/StandardizedResiduals.pdf)
- Thoemmes et al. (2018): Bonferroni-Holm applied to 27 tetrad tests; because local tests are dependent, adjustments that do not assume independence should be used. [EX; the 27 tests confirmed in the full text later] — [Psychological Methods](https://doi.org/10.1037/met0000147)
- Smith & Cribbie (2013): Bonferroni is overly conservative for SEM because tests are correlated; they adjust it for the dependence. This concerns *parameters*, not residuals. [FT, parts] — [SEM](https://doi.org/10.1080/10705511.2013.742385)
- Kline (2023): absolute correlation residuals above .10 may signal appreciable disagreement, but it is hard to say how many are "too many" (p. 119). [FT] — Kline (2023), 5th ed.; entry in [`dev/sources.md`](../../sources.md)
- Christensen et al. (2017), Rasch: common practice is to look at the maximum residual correlation, Q3,max. They simulate under the fitted model, take the largest value per data set, and use the 95th/99th percentile. In their example the critical values are .19 and .24 against an observed .34. The percentiles rise with the number of items and fall with sample size. [FT of accepted ms.] — [APM](https://doi.org/10.1177/0146621616677520)
- **Key sentence** in the same paper: the parametric bootstrap "could be extended from looking at the maximum value" to the distribution of the "largest and the second largest Q3 value". [FT] — [accepted manuscript](https://eprints.whiterose.ac.uk/id/eprint/106017/)
- easyRasch2: bootstrap p-values per item pair for Q3 with Westfall-Young step-down FWER as default (its news file lists this under version 1.0.0). The per-pair intervals in the plot are "not corrected for testing many pairs". [DOC] — [reference manual](https://cran.r-project.org/web/packages/easyRasch2/refman/easyRasch2.html), [news](https://cran.r-project.org/web/packages/easyRasch2/news/news.html)

### Inferences
- Christensen et al. use Q3 (correlations of person residuals in a Rasch model) and signed maxima; the method assessed here uses observed minus model-implied correlations and absolute values. The logic (null distribution of the largest) is the same, and reviewers from IRT will know it.
- Westfall-Young step-down is built on the distribution of the maximum, so it is conceptually near the simultaneous limit at rank 1.
- Bonferroni on z statistics and an envelope on raw residual correlations rank pairs differently: the first standardizes each pair by its own SE, the second does not.

### Gaps
- No SEM paper was found that computes the null distribution, critical value or simultaneous CI of the maximum residual. Hu & Bentler (1995) was not read directly.

## Q2. Simulated or bootstrapped ordered residuals; envelope on a Q-Q or normal plot in SEM

### Takeaway
Nothing found in SEM. The LISREL Q-plot shows ordered standardized residuals against a line but, as described by Kline, without a band.

### Cited Findings
- LISREL can print Q-Q plots of standardized residuals; in a correct model points should lie on the diagonal; reading such plots "can be rather subjective". No band is mentioned. [2nd] — Kline (2023, 5th ed.), p. 146
- Global simulation envelopes for diagnostic plots, including Q-Q plots, exist for *regression* models. [EX] — [arXiv 2208.01811](https://arxiv.org/pdf/2208.01811)
- Song & Hong (2026) bootstrap under a fitted-correlation reference state (Bollen-Stine-type transformation, resample, **refit**) to correct CFI-type indices. The largest absolute residual correlation ("Max |res|") appears only as a descriptive column in tables. [FT, parts] — [arXiv 2610.13968](https://arxiv.org/pdf/2610.13968)
- Ichikawa & Konishi (1997) bootstrap the overall goodness-of-fit statistic in factor analysis, not residuals. [AB] — [Behaviormetrika](https://doi.org/10.2333/bhmk.24.27)
- Zhang, Templin & Mintz (2022) compare posterior predictive distributions of item-pair correlations with those of a saturated model by a Kolmogorov-Smirnov statistic; they name missing cutoffs as a limitation. [FT, parts; text extraction was partly garbled] — [SEM](https://doi.org/10.1080/10705511.2021.2012682)
- Oberski, van Kollenburg & Vermunt (2013) bootstrap *individual* bivariate residuals in latent class models. [EX] — [ADAC](https://doi.org/10.1007/s11634-013-0146-2)

### Inferences
- A Q-Q envelope for standardized SEM residuals is probably also unpublished, but the evidence is a handful of null searches.

### Gaps
- LISREL manuals and Joreskog & Sorbom's texts were not available; interpretive guidance on slopes or outlying points cannot be ruled out there.

## Q3. What the named authors say about individual or largest residuals

### Takeaway
Theory for single residuals is complete (Ogasawara; Maydeu-Olivares); advice on the largest is verbal or based on fixed values. Hildreth and Bollen & Arminger deal with case-level residuals, a different object.

### Cited Findings
- **Maydeu-Olivares (2017), Maydeu-Olivares & Shi (2017):** see Q1. The second also reports accurate CIs for standardized residual covariances from N = 100. [FT] — [Methodology](https://doi.org/10.1027/1614-2241/a000129)
- **Ogasawara (2001):** asymptotic SEs for covariance, standardized and correlation residuals and for RMR/SRMR-type indices. A text search found no mention of largest residuals, multiple testing or simultaneous inference. [FT, searched] — [Psychometrika](https://doi.org/10.1007/bf02294443)
- **Pavlov et al. (2020):** simulation study of the exact-fit test based on SRMR that Maydeu-Olivares (2017) proposed; it did better than the likelihood ratio test under normality and worse than its corrected version with non-normal data. A text search found nothing on the largest residual or on multiple testing of residuals. [FT, searched] — [EPM](https://doi.org/10.1177/0013164420926231)
- **Bollen & Arminger (1991):** unstandardized and standardized *observational* residuals and tests of their significance, for outliers and influential cases. [EX] — [Sociological Methodology](https://doi.org/10.2307/270937)
- Fife et al. cite Bollen & Arminger (1991) for the need to adjust p-values when testing each element of the residual correlation matrix. [FT] — [preprint](https://doi.org/10.31234/osf.io/qm7kj)
- **Hildreth (2013 dissertation; JSM 2014 with Lorenz):** residual plots and an extension of Cook's distance built on case-level residual estimators, for outliers and influential observations. No residual correlations. [EX for the dissertation; FT, searched, for JSM 2014] — [dissertation](https://doi.org/10.31274/etd-180810-3494), [JSM 2014](https://ww2.amstat.org/meetings/proceedings/2014/data/assets/pdf/311715_88005.pdf)
- **Asparouhov & Muthen, SRMR in Mplus (2018):** SRMR "is not a test"; approximate fit needs SRMR < .08 *and* no large residuals; the largest residuals locate the misfit. No critical value for "large" in the passages read. [FT, parts] — [note](https://www.statmodel.com/download/SRMR2.pdf)
- **Asparouhov & Muthen, Web Note 26 (2025):** residual *partial* correlations as a localized diagnostic; Mplus computes no SE or significance test for them. [FT, parts] — [Web Note 26](https://statmodel.com/examples/webnotes/webnote%2026.pdf)
- **McNeish & Wolf (2023), dynamic fit index cutoffs:** simulation-based, model-specific cutoffs for *global* indices (SRMR, RMSEA, CFI). No extension to individual or largest residuals was found. [AB/EX; keyword search of the full text later] — [Psychological Methods](https://doi.org/10.1037/met0000425); extension to arbitrary covariance structures: ["Direct discrepancy" dynamic cutoffs, 2024](https://doi.org/10.1080/10705511.2024.2308005) [EX]

### Inferences
- The Fife et al. citation of Bollen & Arminger for the residual correlation matrix looks loose, since that paper concerns case-level residuals; check the original before repeating it. **Update:** checked. The paper concerns case-level residuals and mentions covariance residuals only as a contrast (p. 236). Fife et al. cite it for plots of the residual matrix (p. 1458), which it does not support, but also for the adjustment of p-values (p. 1457), and it does discuss a Bonferroni correction, for residuals of persons (p. 243).

### Gaps
- The Hildreth dissertation and the dynamic fit index papers were not read in full. **Update:** Bollen & Arminger (1991) was read later, see above.

## Q4. Fife et al.: reference line, band, simulated comparison, stated limitation?

### Takeaway
No reference line, band or simulated comparison. They do name the underlying problem in the introduction, but do not list the missing band as a limitation of hopper plots.

### Cited Findings
- Definition (manuscript p. 8): residual size plotted against rank-ordered correlations; dots are residuals, lines are plus and minus the absolute residual. Residuals below .01 are hidden by default. Interpretation is verbal: ideally the top of the hopper is narrow. [FT] — [preprint](https://doi.org/10.31234/osf.io/qm7kj)
- Introduction (manuscript p. 3): "it is unclear when a non-zero residual correlation should be interpreted as meaningful"; a cutoff is one approach; z tests need a p-value adjustment because the matrix has many elements. [FT] — [preprint](https://doi.org/10.31234/osf.io/qm7kj)
- The limitation they state for hopper plots is a different one: they "only show compressed data", which motivates trail plots (p. 8). [FT] — [preprint](https://doi.org/10.31234/osf.io/qm7kj)
- The only comparison offered is another fitted model overlaid on the same plot (Figs. 13 and 20). [FT] — [preprint](https://doi.org/10.31234/osf.io/qm7kj)

### Inferences
- The p. 3 sentence is a good quotation to motivate the band: the originators pose the question that the band answers.

### Gaps
- The author manuscript was read, not the typeset article; wording and pages may differ. **Update:** the passages on hopper plots in the published version were read later; they contain no band or reference either. The passages quoted above are there on p. 1457 (introduction) and p. 1460 (definition, compressed data), with small changes in wording. Later versions of the flexplavaan package were not checked for a band.

## Q5. Work from 2022-2026 on local fit or residual diagnostics with cutoffs

### Takeaway
Local fit is an active topic, and the nearest recent competitor is McNeish (2025). It answers a different question: approximate fit per element, without sampling error, multiplicity or ordering.

### Cited Findings
- McNeish (2025; preprint 2024): replaces the fixed .10 rule by percentiles of an Opdyke distribution centred at each observed correlation. "Sample size does not affect" the distribution; it is analytic, with no random sampling; the suggested 40th-60th percentile band is tied to reproducing .10; intended for variables treated as continuous. The section on exact local fit repeats the Bonferroni advice of Maydeu-Olivares (2017). [FT of preprint, parts] — [SEM](https://doi.org/10.1080/10705511.2025.2473342), [preprint](https://doi.org/10.31234/osf.io/v4xsu)
- McNeish also raises an objection relevant to (b): the asymptotic SEs assume the fitted model is true, which he calls somewhat circular when testing that model. [FT of preprint] — [preprint](https://doi.org/10.31234/osf.io/v4xsu)
- Meyer (2025, University of Maryland dissertation): test of whether a chosen subset of constraints carries a disproportionate share of misfit; an omnibus test of even dispersion is left to future work. [FT, parts] — [dissertation](https://api.drum.lib.umd.edu/server/api/core/bitstreams/d1fcfbb3-6f12-4e7e-9fce-baeb696e7048/content)
- Kline (2024): tutorial on evaluating and describing residuals in large models. **Update:** read in full later. It corrects the p-values of the residuals by Bonferroni or Benjamini-Hochberg and flags pairs that are significant and above .10 in absolute value; it has no reference for the largest residuals. [FT] — [Int. J. Psychology](https://doi.org/10.1002/ijop.13252)
- Sung, Han & Liu (2025): generalized residuals for common factor models with pointwise z and overall chi-square statistics; residuals are conditional on latent variable values, not residual correlations. [FT, parts] — [Psychometrika](https://doi.org/10.1017/psy.2025.10037), [arXiv](https://arxiv.org/pdf/2405.15204)
- Padgett (2020, updated 2024): Bayesian (Laplace) approximation of probabilities for local fit, illustrated on omitted residual covariances. [AB/EX] — [PsyArXiv](https://doi.org/10.31234/osf.io/3ptya)
- Ximenez et al. (2022): cutoffs for the unbiased SRMR based on communality (global index). Title and record only. — [SEM](https://doi.org/10.1080/10705511.2021.1992596)
- Johansson (2026): iterations and multiplicity correction for simulation-based cutoffs of Rasch *item fit*. Title verified, text not read. — [PsyArXiv](https://doi.org/10.31234/osf.io/7pqz4_v2)

### Inferences
- Answer to the circularity objection: drawing from the null distribution is what an exact-fit test needs, since the band shows what a correct model would give.
- Papers to discuss at minimum: Fife et al. 2023; Maydeu-Olivares 2017; Maydeu-Olivares & Shi 2017; Shi et al. 2018; Christensen et al. 2017; McNeish 2025. Bonferroni/Holm on residual z statistics is the natural baseline for a simulation.

### Gaps
- Beribisky & Hancock's local RMSEA (cited by Meyer as 2023) could not be located.
- Kline (2024) was not accessible during the search. **Update:** read later, see above.

## Search log

### Takeaway
Web search, Scite literature search and local PDFs, 2026-12-23. "Null" means nothing on a reference distribution, band or simultaneous test for the largest residuals in SEM.

### Cited Findings
Web searches (paraphrased where long):
1. maximum absolute standardized residual covariance, SEM, bootstrap, critical value, simultaneous: null (led to Shi et al. 2018)
2. Hildreth residual analysis for SEM (two variants): case-level residuals only
3. local fit, residual correlations, dynamic cutoffs, largest residual, 2024-2025: null (led to Kline 2024)
4. Q-Q plot, standardized residuals, LISREL, envelope: null in SEM
5. Bonferroni / Holm / FDR, standardized residuals, CFA: Maydeu-Olivares & Shi; Meyer
6. parametric bootstrap, maximum residual correlation, Q3: **Christensen et al. 2017**
7. max-type test, idiosyncratic components, factor model: econometric tests of alphas and dense vs sparse regression only
8. Bollen & Arminger 1991 residuals, Bonferroni: record only
9. individual residuals, equivalence testing, simultaneous CIs: null
10. posterior predictive checks, maximum residual, blavaan: element-wise only
11. adjusted Bonferroni / Holm, maximum modification index: parameter tests; no distribution of the maximum found
12. global envelope, simulation envelope or lineup protocol with SEM/CFA: null (regression and mixed models only)
13. SRMR in Mplus, individual or largest residual: descriptive advice
14. number of factors, maximum residual correlation, simulated null: null
15. 2025-2026 preprints, local misfit, multiple testing, reference distribution, ordinal: null for the target
16. Thoemmes, Rosseel & Textor, multiple testing: Bonferroni-Holm for tetrads
17. Bollen-Stine bootstrap of individual or largest residuals: null
18. bivariate residuals, latent class, bootstrap, maximum: individual residuals only
19. Mplus Web Note 20: individual-level residual plots
20. dynamic fit index with local misfit or residual correlations: null
21. simulated Q3 cutoffs in R: easyRasch2
22. LISREL Qplot documentation: null
23. Johansson 2026 Westfall-Young Q3: easyRasch2 documentation
24. McNeish 2025 Opdyke local fit (three variants): McNeish 2025
25. Beribisky & Hancock local RMSEA: not located
26. Padgett local fit probabilities: preprint located

Scite searches: largest standardized residual with multiple testing; title search on factor analysis/SEM with residuals and maximum/largest/simultaneous/bootstrap/local fit/cutoffs (2 hits: Kline 2024, Song & Hong 2026); hopper plot with residual correlations (only Fife et al. relevant); residual correlation, bootstrap null, largest residual (null); Q-plot with LISREL (null); simulated cutoff for CFA residual correlations since 2020 (null); max statistic for residuals in *Psychometrika* (null); local fit and residual cutoffs in *Structural Equation Modeling* since 2019 (null for the target); author searches for McNeish and Padgett.

### Inferences
- The title search and the hopper-plot search suggest that no indexed paper has taken up hopper plots methodologically, but Scite coverage is not complete.

### Gaps
- Forward citation tracking of Fife et al., Christensen et al. and Maydeu-Olivares & Shi was not part of this note. It was done separately, see [citations_and_software.md](citations_and_software.md).
- DOIs checked with Scite (record exists, title matches): all DOIs cited above except 10.31234/osf.io/3ptya, which was seen in the search record only. Kline (2023) was read from the local PDF.
