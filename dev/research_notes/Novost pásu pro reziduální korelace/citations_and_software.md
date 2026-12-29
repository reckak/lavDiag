# Forward citation tracking and software survey: is there already a reference band or simultaneous test for the largest absolute residual correlations of a SEM/CFA?

> Several papers were read in full after the search; lines marked **Update** say what changed. Where a note and the [review](../../reports/Novost%20p%C3%A1su%20pro%20rezidu%C3%A1ln%C3%AD%20korelace.md) differ, the review holds. [`dev/sources.md`](../../sources.md) describes the papers that are available locally.

Search date: 2026-12-23. Evidence labels used below:

- **[FULL]** relevant part of the full text or the source code read.
- **[DOC]** official documentation (some pages were read through a page-reading tool that answers questions about the page, marked "via reader").
- **[ABS]** abstract only.
- **[EXC]** search excerpt or a sentence in a citing paper only.
- **[TITLE]** screened by title only.

The method assessed: (a) sorted absolute residual correlations (hopper plot); (b) draws from N(0, Q Gamma Q'/n) with a robust Gamma and no refitting; (c) rank-wise median, a pointwise limit and a simultaneous limit from a one-sided extreme-rank-length (ERL) global envelope test with a joint p-value.

## Q1. Who cites Fife, Brunwasser & Merkle, and does anybody add a reference to hopper plots?

### Takeaway
Ten unique citing works were found and none of them, judged by title and the few available snippets, adds a reference band or test to hopper plots. The original paper itself gives no reference: it only filters by a fixed size.

### Cited Findings
- The verified record is Fife, Brunwasser & Merkle, *Psychological Methods*, DOI 10.1037/met0000468 (2023 in the Scite record); preprint DOI 10.31234/osf.io/qm7kj — [DOI](https://doi.org/10.1037/met0000468), [preprint](https://doi.org/10.31234/osf.io/qm7kj)
- [FULL, local PDF] A hopper plot shows residual size against the rank-ordered correlations, with the largest at the top. By default only residuals above 0.01 in absolute value are shown. The text says that the top of the hopper should ideally be narrow, but gives no criterion, SE, band or test. The authors offer it as an alternative to stem-and-leaf displays of residuals — [Fife et al.](https://doi.org/10.1037/met0000468)
- [FULL, local PDF] The only "reference" in the paper is a second model: two models' residuals can be overlaid in one plot (Figures 13 and 20) — [Fife et al.](https://doi.org/10.1037/met0000468)
- Citing works (12 edges, 10 unique works):

| Citing work | Level read | Relevant? |
|---|---|---|
| [New Frontiers in Prevention Research Models (2023)](https://doi.org/10.1007/s11121-023-01508-2) | TITLE | no |
| [Non-specific risk indicators ... psychosis-spectrum liability (2025)](https://doi.org/10.1007/s12144-025-08195-y) | TITLE | no |
| [Physical Activity Flow Propensity (2022)](https://doi.org/10.1007/s41042-022-00071-5) | EXC | applied; the snippet mentions 80% intervals for residual correlations, each on its own, no maximum |
| [Impact of Informative Priors on Model Fit Indices in Bayesian CFA (2022)](https://doi.org/10.1080/10705511.2022.2126359) | TITLE | global indices |
| [Effect Size Interpretation in SEM (2025)](https://doi.org/10.1080/10705511.2025.2459768) | TITLE | full text not seen |
| [Beyond Fit Indices: A Standards-Informed Multi-Criterion Appraisal Framework (2026)](https://doi.org/10.1080/15366367.2026.2768924) | TITLE (no abstract, restricted) | **Update:** read later (Kyriazos & Poga); proposes nothing similar |
| [Spurious Multidimensionality in Psychological Measures (2026)](https://doi.org/10.1525/collabra.172569) | ABS | the maintainer's own co-authored paper; the abstract mentions shared residual patterns, no band |
| [Chronic pain ... Ayurveda (2023)](https://doi.org/10.15406/ijcam.2023.16.00650) | TITLE | no |
| [Psychological capital, Swedish solo self-employed (2026)](https://doi.org/10.3389/fpsyg.2026.1780099) | EXC | applied use |
| [Inattention symptoms ... school refusal (2024)](https://doi.org/10.3389/fpubh.2024.1450935) | EXC | applied use |

### Inferences
- The hopper plot has had almost no methodological follow-up. An extension with a reference distribution appears not to have been published among the works that cite it.

### Gaps
- The Scite citation graph resolves only citers with DOIs. It flagged the preprint DOI as low coverage. Google Scholar was not searched, so theses, blogs and packages without DOIs could be missing.

## Q2. Who cites Maydeu-Olivares (2017) and Maydeu-Olivares & Shi (2017) in work on individual residuals, their maximum, or multiplicity?

### Takeaway
Multiplicity control for individual SEM residuals is **already established advice**: Bonferroni (Maydeu-Olivares 2017; Maydeu-Olivares & Shi 2017), Benjamini-Hochberg (mentioned in 2017 and, by secondary evidence, compared in Kline 2024). None of the 294 citing titles pointed to a band for ordered residuals or to a calibrated joint distribution of the largest ones. Three citers come close in purpose (Kline 2024, McNeish 2025, Meyer 2025) but use different constructions.

### Cited Findings
**What the two source papers already say**
- [FULL, local PDF] Maydeu-Olivares (2017, pp. 552 and 554) says that residuals should be judged with CIs or z statistics, that multiple testing must be accounted for, for instance by Bonferroni, and that the largest absolute residual correlations must be examined because the CRMR is roughly an average. On p. 554 he also urges authors to report the six largest standardized residual covariances or residual correlations with their significance or CIs — [Maydeu-Olivares 2017](https://doi.org/10.1007/s11336-016-9552-7)
- [FULL, local PDF] Maydeu-Olivares & Shi (2017) recommend a Bonferroni level based on the number of non-redundant elements and apply it in an example (28 residuals, 0.05/28 = 0.0018). They name Benjamini-Hochberg as a more precise alternative and stress inspecting the largest significant residuals — [Maydeu-Olivares & Shi 2017](https://doi.org/10.1027/1614-2241/a000129)
- Consequence: a Bonferroni test of "is any residual correlation non-zero" is equivalent to a test of the largest |z|. It is on the z scale, not the scale of the sorted absolute residual correlations.

**Screened citers that touch on local fit**

| Paper | Level read | What it does | Overlap with the method |
|---|---|---|---|
| [Kline 2024, How to evaluate local fit (residuals) in large SEMs](https://doi.org/10.1002/ijop.13252) | ABS + EXC (Wiley and ResearchGate returned 403) | Tutorial on describing local fit in large models. Excerpts say that it contrasts Bonferroni with Benjamini-Hochberg and combines corrected significance with an absolute residual above .10. An [applied paper](https://doi.org/10.3389/fpsyg.2025.1642607) states that it used BH "following Kline's (2024) recommendations" | Closest in purpose: multiplicity for many SEM residuals. No sign of a band, simulation or plot of ranks. **Update:** the full text was read later and confirms this |
| [McNeish 2025, Less heuristic approximate local fit](https://doi.org/10.1080/10705511.2025.2473342) ([preprint](https://doi.org/10.31234/osf.io/v4xsu)) | FULL preprint text, searched by keyword and read in parts | Places each model-implied correlation at a percentile of an "Opdyke distribution" for the observed correlation. Suggests about the 40th-60th percentile as a counterpart of ±.10. Also shows delta-method z tests and marks the Dunn-Bonferroni level in the example. R package `opdyke` | Element by element, approximate-fit benchmark. No maximum, ranks or joint band |
| [Meyer 2025, dissertation, Univ. of Maryland](https://doi.org/10.13016/zzdm-gbc5) | FULL, searched by keyword and read in parts | "Misfit proportion test": ratio of a difference chi-square for a chosen constraint subset to the model chi-square, with a beta reference distribution. Null is evenly dispersed misfit. Discusses the familywise error of screening many modification indices. Names an omnibus test as future work | Works on constraints and modification indices, not residual correlations. No maximum of residuals, no plot band |
| [Padgett 2020, Assessing local fit by approximating probabilities](https://doi.org/10.31234/osf.io/3ptya) | ABS | Bayesian approximation for local fit within model components | No maximum or ordering mentioned |
| [Song & Hong 2026, Reference-state bootstrap correction ... residual-based fit indices](https://doi.org/10.48550/arxiv.2610.13968) | ABS (via reader) | Bootstrap from a population that reproduces the fitted correlation matrix, with refitting. Corrects CFI_u and a kernel CFI | Global indices only, no individual residuals |
| [Chang et al. 2026, unexplained genetic correlations across 14 disorders](https://doi.org/10.64898/2026.01.14.26344089) | ABS | Ranks the largest residual genetic correlations of a genomic SEM and propagates uncertainty by Monte Carlo from reported SEs | Ranked residuals plus simulation, but it quantifies uncertainty of the estimates; the abstract mentions no null reference |
| [Abandon All Thumbs, CFA tutorial (2025)](https://doi.org/10.1525/collabra.147248) | TITLE | Tutorial on model fit | not read |
| [When Fit Is Not Enough (2026)](https://doi.org/10.1080/15366367.2026.2705323) | TITLE (restricted) | Item design and local dependence | **Update:** read later (Black); proposes nothing similar |
| [DMAR R package (2026)](https://doi.org/10.32614/cran.package.dmar) | TITLE | General design/measurement package | manual not read |

**Found by search rather than by citation**
- [ABS + EXC] Sung, Han & Liu (2025) extend generalized residuals to common factor models. They offer z statistics for single residuals and a quadratic-form statistic for several residuals together. The accessible part shows no max-type statistic, multiplicity correction or simultaneous band; about 40,000 characters of the page were not read. **Update:** a keyword search of the whole PDF confirms this — [Psychometrika 90(4)](https://doi.org/10.1017/psy.2025.10037)
- [ABS] Thoemmes, Rosseel & Textor (2018) do local fit through d-separation and trek separation, i.e. tests of model implications rather than residual correlations of the fitted model — [DOI](https://doi.org/10.1037/met0000147)
- [FULL of the citing preprint] Hu and Bentler (1995), as quoted by McNeish, already tie approximate fit to the *largest* discrepancy between observed and reproduced correlations being small, about .10. This is a fixed, not a calibrated, reference for the maximum — [McNeish preprint](https://doi.org/10.31234/osf.io/v4xsu)

### Inferences
- A claim such as "no guidance exists on multiplicity for SEM residuals" would be false. A defensible claim is that existing guidance adjusts element-wise z tests and does not show what the ordered absolute residual correlations of a correct model look like.
- A Bonferroni comparator is therefore required in any article: reviewers will ask what the envelope adds over Bonferroni or Holm z tests.

### Gaps
- Coverage: 309 citation links, 294 unique works, not truncated (243 links to the first paper, 66 to the second). All 294 titles were read. Only those in the table were opened further. A relevant section in a paper with an uninformative title would be missed.
- Kline (2024) was the highest-risk unread paper in this list. **Update:** read in full later; it recommends corrected tests of single residuals and the limit .10, and has no reference for the largest residuals.
- Scite reports 83 citing links for Kline (2024) and 4 for McNeish (2025). A keyword filter over the titles showed no residual-band method. These were not all read.

## Q3. Who cites Christensen, Makransky & Horton (2017) in factor analysis or SEM rather than Rasch, and what is the state of the art on the Q3 side?

### Takeaway
**This is where the closest prior art is.** Simulating the null distribution of the *maximum* residual correlation under a fitted model has existed for Rasch models since 2017. The CRAN package easyRasch2 (2026) adds per-pair p-values with Westfall-Young familywise correction. No transfer of this to CFA/SEM residual correlations was found among the citers.

### Cited Findings
- [FULL of a citing paper describing it] Christensen et al. estimate the model, simulate many datasets from it, take the maximum Q3 of each and use the 95th or 99th percentile as the critical value; they also do so for Q3 minus the average Q3. Debelak & Koller call the approach flexible but computationally intensive and conservative — [Debelak & Koller 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7003184/); original: [Christensen et al.](https://doi.org/10.1177/0146621616677520)
- [ABS + part of FULL] Debelak & Koller (2020; online 2019) add two quasi-exact, nonparametric Q3-based tests of local independence for the Rasch model — [DOI](https://doi.org/10.1177/0146621619835501)
- [DOC, via reader] easyRasch2 `RMlocdepQ3Cutoff()` runs a parametric bootstrap with refitting, stores max(Q3) − mean(Q3) for each replicate and uses its 99th percentile as the suggested global cutoff. It also stores the simulated Q3 of each pair — [help page](https://rdrr.io/cran/easyRasch2/man/RMlocdepQ3Cutoff.html)
- [DOC, via reader] easyRasch2 `RMlocdepQ3()` returns one-sided, upper-tail bootstrap p-values. By default they get a Westfall-Young studentised-max step-down correction over all k(k−1)/2 pairs; BH and BY are options. `n_pairs` can limit the table to the pairs that depart most from expectation. The page says at least 400 iterations are needed — [help page](https://rdrr.io/cran/easyRasch2/man/RMlocdepQ3.html)
- [DOC, via reader] The package also has `RMlocdepQ3Plot()` (observed against simulated values per pair) and `RMdimCFACutoff()`, a simulated reference for an ordinal one-factor CFA. The latter covers fit indices and loadings, not residual correlations — [README](https://rdrr.io/cran/easyRasch2/f/README.md)
- [ABS] Johansson (2026) studies the familywise error of simulation intervals and recommends Westfall-Young-corrected bootstrap p-values. The abstract is about Rasch *item fit*, not Q3 — [preprint](https://doi.org/10.31234/osf.io/7pqz4_v2)
- [ABS] Nason & DeMars (2025) question the .2 threshold for Q3: smaller values already gave meaningful bias — [DOI](https://doi.org/10.1111/jedm.12432)
- [ABS] Han (2022) compares WLSMV fit indices with PCA of residuals for Rasch data; global indices only — [DOI](https://doi.org/10.1371/journal.pone.0271992)
- [TITLE] The remaining citers with "factor analysis" or "structural equation" in the title are applied scale validations.

### Inferences
- How the assessed method differs from the Q3 line: a different residual (observed minus implied correlation, not the correlation of person-level residuals); general SEM/CFA instead of Rasch/PCM; draws from the asymptotic normal distribution instead of simulation plus refitting; a robust Gamma instead of data generated by the model; all ranks instead of only the maximum or each pair; a graphical envelope instead of a table.
- What is *not* new: the idea of calibrating the largest residual correlation by simulating from the fitted model, and joint error control over all pairs by a resampling max-type method. The article must cite both.

### Gaps
- Coverage: 944 unique citing works, not truncated. A keyword filter over all titles gave 51 hits, which were read. The other titles that lack typical scale-validation words (about 430 lines) were read as well. The rest, filtered out by words such as "Rasch", "validation", "scale" or "questionnaire", were **not** read individually.
- The full text of Christensen et al. (2017) was not read for this note; the description comes from Debelak & Koller. The full text is used in [irt_local_dependence.md](irt_local_dependence.md) and [sem_predecessors.md](sem_predecessors.md).

## Q4. Do papers citing the global envelope literature come from psychometrics, SEM or factor analysis?

### Takeaway
None of 359 citing titles is on SEM, factor analysis or IRT. The nearest are an R package for dyadic multilevel models, used in psychology, which applies ERL envelopes to residual checks, and Warton's general envelopes for regression diagnostics.

### Cited Findings
- [DOC, manual text read] dyadMLM (CRAN, 2026) builds simulation-based residual checks for dyadic multilevel models and states that its global envelopes use extreme-rank-length ordering (Myllymäki et al. 2017). It simulates full datasets with parameters fixed at their estimates and calls the checks descriptive, not significance tests — [manual](https://cran.r-project.org/web/packages/dyadMLM/dyadMLM.pdf)
- [DOC, manual text read] The same package's `check_partner_dependence()` compares observed response variances and partner correlations with those simulated from the fitted model. This is a model-implied-correlation check, but not for SEM and not for ordered residuals — [manual](https://cran.r-project.org/web/packages/dyadMLM/dyadMLM.pdf)
- [EXC] Warton (2022) constructs global simulation envelopes for residual plots from any fitted model with the method of Myllymäki et al. (the studentized envelope, `type = "st"`, not ERL); implemented in the R package ecostats (`plotenvelope`; the package also has `qqenvelope`, which the article does not mention) — [DOI](https://doi.org/10.1080/00031305.2022.2139294), [arXiv](https://arxiv.org/abs/2208.01811)
- Citing titles are dominated by spatial point processes, ecology, functional data and imaging — [Myllymäki et al. 2017](https://doi.org/10.1111/rssb.12172), [Myllymäki & Mrkvička 2024](https://doi.org/10.18637/jss.v111.i03)

### Inferences
- The ERL envelope as such, and envelopes for residual diagnostics in general, are not new. Applying them to the ordered residual correlations of an SEM appears to be new.

### Gaps
- Coverage: 449 links, 359 unique citing works, not truncated; includes the arXiv versions of both papers. One was listed as low coverage (arXiv 1307.0239). All titles were read, cut to about 110 characters. A few records had no title.

## Q5. What does SEM/IRT/factor-analysis software offer for individual or largest residuals?

### Takeaway
Listing or plotting the largest residuals is old and common (EQS, LISREL, SAS, psych, lavaan). A null reference for the largest one exists only in IRT/CDM software: **TAM and CDM report the largest residual-type statistic with a Holm-adjusted p-value**, and easyRasch2 uses simulation. No SEM program surveyed gives a reference for the maximum or for ordered residuals.

### Cited Findings

| Software | Lists or plots the largest? | SE / z / p | Multiplicity | Reference for the maximum or ordered residuals | Evidence |
|---|---|---|---|---|---|
| **lavaan** 0.7-4 `lavResiduals()` | Yes: table sorted by absolute size (`output="table"`, `maximum_number`); text output shows the `n_largest = 5` largest | SE and z | none documented | none | DOC, installed help — [CRAN](https://cran.r-project.org/package=lavaan) |
| **semTools** 0.5-10 | No residual-screening help topic | – | – | none | DOC, topic names only — [CRAN](https://cran.r-project.org/package=semTools) |
| **blavaan** 0.6-1 `ppmc()` | Table of residuals sortable by size or by posterior predictive p; histograms and scatterplots per element | Posterior predictive p per element | none documented | Not provided. A user can pass any discrepancy function, so a maximum could be coded by hand (inference) | DOC, installed help — [CRAN](https://cran.r-project.org/package=blavaan) |
| **flexplavaan** `residual_plots()` | Yes: hopper plot, fixed filter `max_val = .01` | none | none | none | FULL paper + EXC of README — [GitHub](https://github.com/dustinfife/flexplavaan) |
| **psych** 2.6.9 `plot(resid(fa))` | Yes: normal Q-Q plot (default), chi-square Q-Q, histogram, correlation plot; labels the `bad = 4` worst pairs | "Standardized" means divided by the SD of the residuals themselves, not by a sampling SE | none | `qqline` only, no band | DOC + installed source code — [CRAN](https://cran.r-project.org/package=psych) |
| **EFAtools** | `residuals()` returns the matrix; README output shows the largest absolute residual | Standardized only with bootstrap SEs | none seen | none seen | DOC via reader + EXC — [help](https://rdrr.io/cran/EFAtools/man/residuals.efa.html), [README](https://cran.r-project.org/web/packages/EFAtools/readme/README.html) |
| **mirt** 1.48 `residuals()` | Shows only pairs above a user value (`suppress`) | LD X2/G2 with p; Q3; jackknife slope index | **Yes**, `p.adjust` argument (default none) | none | DOC, installed help — [CRAN](https://cran.r-project.org/package=mirt) |
| **TAM** `tam.modelfit()` | **Reports `maxaQ3`**, the adjusted Q3 of the pair with the smallest p | Two-sided Fisher-z test with sqrt(N−3) | **Holm** over all pairs | **Yes: Holm p-value attached to the largest absolute adjusted Q3** | Source via reader — [source](https://raw.githubusercontent.com/alexanderrobitzsch/TAM/master/R/tam.modelfit.R), [help](https://rdrr.io/cran/TAM/man/tam.modelfit.html) |
| **CDM** `modelfit.cor()` | **Reports `max(X2)` and `abs(fcor)`**, the largest absolute difference of Fisher-z observed and model-implied item correlations | z with SE 1/sqrt(n−3). **Update:** the p-value of `fcor` is `1 - pnorm(abs(z))`, half of the usual two-sided one | **Holm** (also FDR per pair) | **Yes: Holm p-value for the maximum** | DOC + source via reader — [help](https://rdrr.io/cran/CDM/man/modelfit.cor.html), [source](https://raw.githubusercontent.com/alexanderrobitzsch/CDM/master/R/modelfit.cor.R) |
| **sirt** `Q3()` | Descriptive statistics of Q3 include the maximum | none | none | none | DOC via reader — [help](https://rdrr.io/cran/sirt/man/Q3.html) |
| **easyRasch2** | Yes, table and plot | Bootstrap p per pair | **Westfall-Young**, BH, BY | **Yes: simulated max − mean Q3** (Rasch/PCM only) | DOC via reader — see Q3 |
| **semPlot** | Exports `semCors` (observed and implied correlation display) | none known | none known | none known | Export list only, help not read — [CRAN](https://cran.r-project.org/package=semPlot) |
| **performance / see** 0.20.0 / 0.15.0 | `check_residuals()` is for case-level simulated residuals of regression models. For lavaan only global indices (RMR, SRMR etc.) | – | – | none for SEM | DOC, installed help — [CRAN](https://cran.r-project.org/package=performance) |
| **OpenMx** | `summary()` shows global fit; no residual listing in the help read | – | – | none seen | DOC, installed help — [CRAN](https://cran.r-project.org/package=OpenMx) |
| **dynamic** 1.1.0 | Exports only `cfaHB`, `cfaOne`, `equivTest`, `exactFit` (cutoffs for global indices); the CRAN manual also lists `nnorOne`, `likertOne`, `catOne` | – | – | none for residuals | Installed exports + EXC of manual — [CRAN](https://cran.r-project.org/package=dynamic) |
| **dagitty** `localTests()` | Tests of model implications with CIs; plot function | Estimates, CIs | not mentioned | none | DOC via reader — [help](https://rdrr.io/cran/dagitty/man/localTests.html) |
| **Mplus** RESIDUAL / TECH10 | TECH10 gives a z-score per cell of uni- and bivariate tables, plus the number of cells above 1.96 | z | Its authors warn about multiple testing and expect about 1 in 20 misfitted cells; no adjustment | none | DOC, note read — [Tech10 note](https://www.statmodel.com/download/Tech10.pdf) |
| **LISREL** | Q-Q plot of standardized residuals as an option | standardized residuals | none known | Diagonal line of the Q-Q plot, read by eye | Secondary: Kline (2023, 5th ed., p. 146), who calls the interpretation of Q-Q plots rather subjective. That LISREL also lists the smallest and largest residuals was seen only in an excerpt of an unofficial guide and has to be checked in the manual |
| **EQS 6** | **Prints the 20 largest standardized residuals, ordered by absolute size**, and their frequency distribution | none (the manual says significance based on Ogasawara may come in future) | none | "Ideally" symmetric around zero | DOC, manual text read, pp. 111-112 — [manual](https://academicweb.nd.edu/~kyuan/courses/sem/EQS-Manual6.pdf) |
| **AMOS** | Matrix of standardized residual covariances | residual / SE | none | Rule: most should be below 2 in absolute value | EXC of help text reproduced in a [supplement](https://www.frontiersin.org/api/v4/articles/1347163/file/Data_Sheet_1.pdf/1347163_supplementary-materials_datasheets_1_pdf/3) |
| **SAS PROC CALIS** | **Rank order of the largest residuals**, bar chart, density plots | asymptotically standardized and normalized | not mentioned | not mentioned | DOC via reader — [SAS/STAT](https://support.sas.com/documentation/cdl/en/statug/68162/HTML/default/statug_calis_details208.htm), [older version](https://www.sfu.ca/sasdoc/sashtml/stat/chap19/sect34.htm) |
| **Stata** `estat residuals` | Matrices only; no sorting option | normalized and standardized | none | none. Usually does not work with missing values | DOC, manual text read — [manual](https://www.stata.com/manuals/semestatresiduals.pdf) |

- [ABS] The CDM/TAM approach goes back to Chen, de la Torre & Zhang (2013), who used residuals of item-pair correlations and log-odds ratios for absolute fit; both help pages cite it — [DOI](https://doi.org/10.1111/j.1745-3984.2012.00185.x). **Update:** key parts read later. They compare the largest z with a Bonferroni limit; the SE 1/sqrt(N−3) ignores parameter estimation, and the test was conservative (a true model was rejected in at most 1% of replications at the 5% level), which the authors link to the Bonferroni correction (p. 134). Eq. 9 prints the SE without the minus sign in the exponent.

### Inferences
- **CDM's `abs(fcor)` is the closest software equivalent of a simultaneous test of the largest absolute correlation residual**, since it compares observed with model-implied item correlations. It is for cognitive diagnosis models and rests on SE 1/sqrt(n−3), which takes no account of parameter estimation, whereas Q Gamma Q' does. It also uses Holm instead of the joint distribution. The same holds for TAM's `maxaQ3`. (The comparison with Q Gamma Q' is an inference from the code, not a statement in the documentation.)
- Sorted lists (EQS, SAS, lavaan) and Q-Q plots (LISREL, psych) are the historical ancestors of the plot. The gap they share is that nothing shows how large the top residuals would be under a correct model.

### Gaps
- Not checked: **simsem** documentation and any tool named **simulateDFI** (a search for the latter returned nothing under that name). The FCO package appeared in search results and was not opened.
- Current official manuals of LISREL and AMOS were not read. The Mplus User's Guide was seen only in excerpts, and the Mplus note on standardized residuals returned HTTP 429 (it was read for [sem_predecessors.md](sem_predecessors.md)).
- The number of residuals in the SAS "rank order" list was not stated on the pages read.
- For TAM and CDM the code was read through a reader tool, not run. Neither package was installed.

## Q6. Is there any R package or preprint from 2023-2026, or an older method, with bootstrap/simulation cutoffs for SEM residuals or local fit?

### Takeaway
No package or preprint with simulated cutoffs for SEM *residual correlations* was found. The nearest items are simulation-based tools for global indices (dynamic, misty), for Rasch Q3 (easyRasch2), and a 2022 dissertation that simulates the three largest absolute residuals in a multivariate growth model.

### Cited Findings
- [FULL, relevant section read] **Byukusenge (2022), Linköping dissertation: closest precedent for the ranked part.** For the GMANOVA-MANOVA model (an extended growth curve model) the author uses a parametric bootstrap to get the distributions of the largest, second and third largest residual elements in absolute value, and tabulates 95% and 99% cutoffs for each (10,000 samples). The text stresses that these are extreme values of dependent, non-identically distributed quantities. The residuals concern the mean structure, not correlations; no joint error control across the three ranks and no band over all ranks was seen — [dissertation](https://doi.org/10.3384/9789179292850)
- [EXC] misty `item.dfi()` and dynamic simulate cutoffs for global fit indices of CFA models — [misty](https://rdrr.io/cran/misty/man/item.dfi.html), [dynamic](https://cran.r-project.org/package=dynamic)
- [DOC, via reader] easyRasch2 (2026): simulated cutoffs for Q3, item fit and one-factor ordinal CFA indices and loadings — [README](https://rdrr.io/cran/easyRasch2/f/README.md)
- [FULL, abstract and front matter read] Hildreth & Lorenz (2014) propose residual plots for SEM, but for case-level outliers; a text search of the paper for "envelope" and "band" found nothing — [JSM proceedings](https://ww2.amstat.org/meetings/proceedings/2014/data/assets/pdf/311715_88005.pdf)
- [EXC] A search for max-type tests in high-dimensional factor models returned tests with Gumbel limits for independence and for pricing errors, e.g. [maxima of rank correlations](https://arxiv.org/abs/1812.06189) and [adaptive pricing tests](https://arxiv.org/abs/2611.25549). None was described as a test of residual correlations of a fitted factor model.

### Inferences
**Overall novelty judgement from this strand** (component by component):

| Component | Already exists? | Nearest prior work |
|---|---|---|
| Sorting absolute residual correlations, hopper plot | Yes | Fife et al. 2023; EQS and SAS lists |
| Familywise or FDR control for SEM residuals | Yes, element-wise | Maydeu-Olivares 2017; Maydeu-Olivares & Shi 2017; Kline 2024 |
| Test of the largest residual-type correlation | Yes, in IRT/CDM | CDM `abs(fcor)`, TAM `maxaQ3` (Holm); Christensen et al. 2017 (simulation) |
| Resampling max-type control over all pairs | Yes, in Rasch | easyRasch2 |
| Reference for the 1st, 2nd, 3rd largest residual | Yes, in another model class | Byukusenge 2022 |
| Global envelope for a model diagnostic plot | Yes, in regression and multilevel models | Warton 2022 (studentized envelope, not ERL); dyadMLM (ERL) |
| All of these for ordered SEM/CFA residual correlations, from N(0, Q Gamma Q'/n) with robust Gamma, no refitting, continuous/ordinal/mixed/incomplete data, with one joint p-value | **Not found** | – |

- So the defensible claim is a new *combination and transfer to SEM*, not the first test of the largest residual correlation. Suggested wording: "to our knowledge, no reference band for the ordered absolute residual correlations of a fitted SEM has been proposed; related max-type tests exist for Rasch and cognitive diagnosis models."

### Gaps
- "Not found" rests on DOI-based citation data, general web search and Scite. Google Scholar, ProQuest, and non-English literature were not searched. The econometric literature on testing a diagonal idiosyncratic covariance matrix got one query only and deserves a separate check.
- To read by hand before submission: Kline (2024); Christensen et al. (2017); Chen et al. (2013); Kyriazos & Poga (2026, "Beyond Fit Indices"); Black (2026, "When Fit Is Not Enough"). **Update:** all were read later (Chen et al. in its key parts), and the conclusion did not change.

### Query log
Citation graph (direction "in", depth 1):
- 10.1037/met0000468 + 10.31234/osf.io/qm7kj: 10 unique citers.
- 10.1007/s11336-016-9552-7 + 10.1027/1614-2241/a000129: 294 unique citers.
- 10.1177/0146621616677520: 944 unique citers.
- 10.1111/rssb.12172 + 10.18637/jss.v111.i03 (arXiv versions added automatically): 359 unique citers.
- 10.1002/ijop.13252, 10.1080/10705511.2025.2473342, 10.31234/osf.io/v4xsu, 10.1111/j.1745-3984.2012.00185.x: 300 unique citers, keyword filter on titles only.

Scite literature searches:
- flexplavaan hopper plot visualizing latent variable models (only the paper and its preprint were relevant)
- "residual correlations" "structural equation" bootstrap/simulation "maximum absolute"/"largest absolute" cutoff local misfit test (**nothing on a maximum**)
- Kline 2024 local fit Benjamini-Hochberg correlation residuals
- generalized residuals, common factor model, maximum, simultaneous, confidence band

Web searches:
- simultaneous test, largest absolute standardized residual correlation, factor analysis/SEM, familywise (**no direct hit**)
- simulation-based cutoffs residual correlations CFA local fit R package bootstrap 2024 2025 preprint (led to easyRasch2)
- "less heuristic approximate local fit" (led to the Meyer dissertation)
- Johansson 2026 Rasch bootstrap Westfall-Young Q3
- Kline 2024 local fit with Benjamini-Hochberg/Q-Q plot terms (two variants)
- Chen, de la Torre & Zhang 2013 maximum transformed correlation
- max-type test, diagonal idiosyncratic covariance, latent factor model (**no direct hit**)
- posterior predictive check, largest residual correlation, maximum discrepancy, familywise (**no maximum-type check in factor analysis found**)
- parametric bootstrap, maximum absolute correlation residual, CFA, envelope (**nothing for CFA**; led to the GMANOVA dissertation)
- "global envelope"/"extreme rank length" with psychometrics, IRT, factor analysis, SEM (**no psychometric use found**)
- Q-plot of standardized residuals, LISREL, simultaneous band (**no band found**)
- Thoemmes, Rosseel & Textor, multiple testing correction (not confirmed)
- software-specific queries for SAS, LISREL (two), EQS, AMOS, Mplus, flexplavaan, EFAtools/sirt, dynamic/simulateDFI
