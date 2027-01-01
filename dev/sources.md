# lavDiag reference sources

Map of methodological articles, textbooks, and technical documentation stored
in subfolders of `sources/` (216 indexed PDFs). The `sources/` directory is listed in
`.gitignore` and `.Rbuildignore`, so copyrighted PDFs and large books stay out
of Git and out of built package tarballs, while this index stays tracked in the
repository.

## Folders

Every section of this map has one subfolder. A work that fits several sections is stored once, in the folder of its
section; the quick lookup below names it under every topic.

| Section | Folder | Contents |
|---|---|---|
| A | `sources/sem_measurement_models/` | SEM foundations, `lavaan`, and ordinal/mixed measurement models |
| B | `sources/factor_scores/` | Factor scores, plausible values, and regression with factor scores |
| C | `sources/item_curves_gam/` | GAMs, nonparametric item curves, and separation |
| D1 | `sources/local_fit_sem/` | Residuals, size of misfit and local fit in SEM |
| D2 | `sources/local_dependence_irt/` | Local dependence and residuals in IRT |
| D3 | `sources/case_and_generalized_residuals/` | Case-level, cumulative and generalized residuals, and tests from casewise scores or predicted probabilities |
| D4 | `sources/item_fit/` | Fit of single items: statistics, their references, what a non-normal factor does to them, and curved items |
| E1 | `sources/envelopes_qq_plots/` | Graphical goodness-of-fit tests, Q-Q bands and global envelopes |
| E2 | `sources/simulated_reference_max_tests/` | Simulated references, maximum-type tests and multiplicity |
| F1 | `sources/person_fit_distances/` | Person fit from distances and factor analysis, outliers and influential cases |
| F2 | `sources/person_fit_irt/` | Person fit in IRT: statistics and their reference distributions |
| F3 | `sources/careless_responding/` | Careless responding, response styles, and what to do with flagged persons |
| G | `sources/simulation_studies/` | Design and reporting of simulation studies |

## Conventions

- **File naming:** `<firstauthor>_<year>_<short_title>.pdf` in lowercase ASCII
  `snake_case` (no diacritics, no spaces, matching `^[a-z0-9_]+\.pdf$`; e.g.,
  `muthen_2002_latent_variable_categorical_outcomes.pdf`,
  `wood_2017_generalized_additive_models_2ed.pdf`). The year is the one printed in the journal or book, not that of a
  download or preprint; `_<n>ed` marks the edition of a book. Surnames are transliterated (`muthen`, `myllymaki`,
  `ten_berge`, `maydeu_olivares`). In PowerShell use `-LiteralPath` for raw file names, which may contain `[` or `]`.
- **One copy:** Store a file once, in the folder of the section that fits best. Look for duplicates by DOI and title: copies
  downloaded at different times differ in their hashes because of watermarks.
- **Relevance:** The first line of an entry grades the work for the topic of its section: core, context or not relevant, the
  last with the reason. What the grades mean is in `dev/research_notes/README.md`. So far only section D4 is graded.
- **Breakdown:** A work is described in one place only. Once it has its breakdown in the document of its topic, a link to it
  replaces the lines "What to find here" and "Key sections".
- **Finding a file:** File names are unique across the folders. Only the *File* lines of this map give a path;
  elsewhere cite a work by author and year or by its bare file name, so that moving a file breaks nothing.
  `list.files("sources", "<name>", recursive = TRUE)` finds it in any folder. The files exist only in the main checkout, not in git worktrees.
- **Moving a file:** Change its path in the *File* line and move the entry to the section of the new folder.
- **Keeping the map in sync:** Whenever you add, replace, or remove a file in
  `sources/`, update its entry here with the exact filename, full verified
  citation, `lavDiag` mapping, relevance, and the link to its breakdown (or key sections, equations and pages, as long as
  its topic has no document).
- **Usage in code/docs:** Cite exact equations or section numbers when adding
  statistical formulas, defaults, or diagnostic criteria in `R/` and
  `dev/architecture.md`.
- **Check** (from the repository root; every line must print `character(0)`, no output of
  `git ls-files sources` is allowed):

  ```r
  map <- readLines("dev/sources.md", encoding = "UTF-8")
  map <- sub(".*`sources/([a-z0-9_/]+\\.pdf)`.*", "\\1", grep("^- \\*\\*File:\\*\\* `sources/[a-z0-9_]+/[a-z0-9_]+\\.pdf`", map, value = TRUE))
  pdf <- list.files("sources", recursive = TRUE)
  setdiff(pdf, map)                                      # not in the map
  setdiff(map, pdf)                                      # broken path
  pdf[!grepl("^[a-z0-9_]+/[a-z0-9_]+\\.pdf$", pdf)]       # wrong name or folder
  basename(pdf)[duplicated(basename(pdf))]                # name used twice
  ```

## Quick lookup by lavDiag topic

| Topic / `lavDiag` functions | Primary sources |
|---|---|
| `lavaan` architecture, syntax, LISREL all-y matrices (`lambda`, `theta`, `psi`, `beta`), `lavInspect()`, `lavPredict()`, `lavResiduals()` | Rosseel (2012), Kline (2023) |
| Incomplete data (FIML, two-stage, MI) & robust SE/test options in `lavaan` (`MLM`, `MLR`, observed vs. expected information, sandwich SEs, FIML-C/TS RMSEA & CFI, MI-pooled ordinal SRMR/RMSEA) | Savalei & Rosseel (2022), Zhang & Savalei (2023), Shi et al. (2024), Estabrook & Neale (2013) |
| Missing data with ordinal items (`missing = "pairwise"`): when pairwise WLSMV is consistent, its bias if missingness depends on other items, multiple imputation: `item_fit()`, `factor_scores()`, `resid_cor()` | Asparouhov & Muthén (2010), Shi et al. (2020) |
| Ordinal & mixed CFA parameterization (`delta` vs. `theta`, scale factors $\Delta$, thresholds $\tau$, $\theta_{jj}$), WLSMV/WLS, multi-group invariance: `ordinal_helpers.R`, `augment()`, `prepare()`, `model_info()` | Muthén & Asparouhov (2002), Muthén (1984), Millsap & Yun-Tein (2004), Muthén (1998–2004, App. 1–2, 4), Kline (2023, Ch. 18 & 22) |
| Invariance of single parameters along a variable or between groups: `constraint_tests()` | Merkle & Zeileis (2013, score-based, without forming groups), Bauer (2005, a curved item looks not invariant), Buchholz & Hartig (2019, RMSD per group), Millsap & Yun-Tein (2004, ordinal items), Guastadisegni et al. (2022, score tests if other assumptions fail) |
| CFA–IRT equivalence (2PL / GRM conversions, scaling constant $D = 1.702$, limited- vs. full-information estimation) | Kamata & Bauer (2008), Forero & Maydeu-Olivares (2009), Muthén & Asparouhov (2002), Chalmers (2012, `mirt`) |
| Factor scores (ML/Bartlett, Regression, MAP/EBM, posterior $p(\eta_i \mid y_i)$, SE caveats, missing data, indeterminacy): `factor_scores()`, `plausible_values()` | Muthén (1998–2004, App. 11), Estabrook & Neale (2013), Grice (2001), Skrondal & Laake (2001) |
| Plausible values: meaning, combining results over the sets, drawing them for ordinal items: `plausible_values()`, `item_data(scores = "pv")` | von Davier et al. (2009), Albert & Chib (1993, data augmentation), Chalmers & Ng (2017, statistics of item fit) |
| Correlation-/moment-preserving factor scores (`factor_scores(transform = TRUE)`) | ten Berge et al. (1999), Grice (2001) |
| Regression with estimated factor scores (attenuation, consistency, nonlinear/GLM caution): `item_data()` | Skrondal & Laake (2001), Estabrook & Neale (2013) |
| Empirical GAM curves (`mgcv::gam`, thin-plate splines, basis dimension `k`, `edf`, REML/LAML, link-scale SEs & Bayesian CIs): `item_data()`, `item_plot()` | Wood (2017, 2nd ed.), Wood (2006, 1st ed.), Wood, Pya & Säfken (2016) |
| Extended GAM families (`ocat`, `betar`) & bounded-scale squeezing transformation `.sv01()`: `item_data()`, `item_data_helpers.R` | Wood, Pya & Säfken (2016), Wood (2017, Ch. 6–7), Smithson & Verkuilen (2006) |
| Nonparametric vs. parametric item curves, latent-scale alignment, curve distance metrics (`rmse`, `mae`, `r2`): `item_data()`, `item_plot()`, `prepare()` | Ramsay (1991), Douglas & Cohen (2001) |
| Complete/quasicomplete separation & non-finite ML estimates: `.gam_separation()`, `.fs_correct_extremes()` | Albert & Anderson (1984) |
| Residual covariances/correlations (`cor.bentler`, `cor`, `cov`), SRMR/CRMR (close- & exact-fit tests), local vs. global fit workflow: `resid_cor()`, `resid_corrplot()`, `resid_qq()`, `hopper_plot()` | Maydeu-Olivares (2017), Maydeu-Olivares & Shi (2017), Pavlov et al. (2020), Shi et al. (2024), Fife et al. (2023, `flexplavaan`), Kline (2023, Ch. 9, 10, 14, 17, 18, 23), Kline (2024), Thoemmes et al. (2018), Muthén (1998–2004, App. 5) |
| Asymptotic SEs of residuals & summary indices; ADF / non-normal inference ($\Gamma_{\text{ADF}}$, sandwich SEs, kurtosis corrections) | Ogasawara (2001), Browne (1984), Maydeu-Olivares (2017), Maydeu-Olivares & Shi (2017), Savalei & Rosseel (2022) |
| Power-informed misspecification detection (MI + EPC) & local item dependence (LID: $X^2$, $G^2$, $Q_3$) | Saris, Satorra & van der Veld (2009, `modification_indices()`, `modification_plot()`), Chen & Thissen (1997), Yen (1984), Liu & Maydeu-Olivares (2013, 2014), Maydeu-Olivares & Liu (2015), Maydeu-Olivares & Joe (2006, M2 of item pairs, also with limited-information estimates), Falk & Monroe (2018, score tests of cross-loadings if other items are misspecified) |
| Null reference for the largest or ordered residual correlations: `resid_reference()`, `hopper_plot()` | Christensen et al. (2017), Guo & Tang (2021), Chen et al. (2013), Hills (1969), Debelak & Koller (2020), Byukusenge (2022, Sec. 3.5), Byukusenge et al. (2022), Ludlow (1986), Levy et al. (2009, per pair, Bayesian), Spector et al. (2024, estimated residuals are dependent) |
| Practical size of local misfit (.10 and .15 reference values, limits of fixed cut-offs): `hopper_plot(cutoff = )`, `resid_cor()` | Shi et al. (2018), Kline (2024), McNeish (2025), McNeish & Wolf (2023), Nason & DeMars (2025), Meyer (2025) |
| Simulated reference without refitting, cumulative and generalized residuals: `resid_reference()`, `item_plot()` | Sánchez et al. (2009), Lin et al. (2002), Holst (2015), Haberman & Sinharay (2013), Sung et al. (2025), Stute et al. (1998, wild bootstrap of a residual process), Kojadinovic & Yan (2012, multiplier bootstrap against refitting) |
| Fit of single items: overview | Sinharay & Monroe (2025) |
| Fit of single items: chi-square statistics on estimated scores, statistics from posterior expectations or plausible values, RMSD, smoothed curves, Wald tests, their references and power: `item_fit()` | Yen (1981, Q1), Stone & Hansen (2000), Stone (2000, 2003), Stone & Zhang (2003), LaHuis et al. (2011, ordinal items), Chon et al. (2010, binary and ordinal items), Chalmers & Ng (2017, plausible values), Köhler et al. (2020, RMSD; 2021), Robitzsch (2022, RMSD), Kim et al. (2026, RMSD), Buchholz & Hartig (2019, RMSD of 5 ordinal items), Liang et al. (2014), Kondratek (2022), Liao et al. (2025), Haberman et al. (2013), Sueiro & Abad (2009, ordinal items; 2011, against kernel smoothing), Wells & Bolt (2008, kernel smoothing), von Davier & Bezirhan (2023, RMSD of outlying items) |
| Fit of single items: score (LM) tests, smooth tests, information matrix test, S-X², posterior predictive checks: `item_fit()` | Glas (1999), Glas & Suárez Falcón (2003), Louis (1982), Rayner et al. (2009, smooth tests), Ranger & Kuhn (2012, few degrees of freedom, 5 items), Ranger & Much (2020, Hausman test), Orlando & Thissen (2000, 2003), Han et al. (2023), Kang & Chen (2008, 2011, ordinal items), Ranger & Brauer (2022, ordinal items), Sinharay (2006, posterior predictive) |
| Fit of single items: items that fit flagged next to items with misfit, stepwise removal, several factors, missing data: `item_fit()` | Several items: Glas & Suárez Falcón (2003), Ranger & Kuhn (2012), Köhler et al. (2020), Sinharay (2006), Su et al. (2021), Orlando & Thissen (2003, does the worst item come first?), Johansson (2025, Rasch models). Several factors: Zhang & Stone (2008), Li & Rupp (2011, bifactor), Zhang et al. (2018, second-order factor), Su et al. (2021, ordinal items). Missing data: Zhang & Wang (2022), Lee & Jung (2026), Kondratek (2022) |
| Statistics without bins: processes of cumulated residuals, kernel tests of predicted category probabilities: ideas for `item_fit()` | Stute et al. (1998), Lin et al. (2002), Holst (2015), Widmann et al. (2019) |
| Non-normal factor: what it does to tests of single items, tests of its distribution, skewed factor against curved items: `item_fit()` | Stone (2003), Liang et al. (2014), Monroe (2021), Li & Cai (2018), Smits et al. (2016), Molenaar et al. (2010), Kang & Chen (2011, uniform factor). Models that estimate the distribution: Smits et al. (2020), Wall et al. (2012) |
| Practical significance of misfit | Sinharay & Haberman (2014), Fährmann et al. (2022), Sinharay & Monroe (2025) |
| Curved relations: what a linear model and its global test do not show, how a curve can be told from a skewed factor: `item_fit()`, `item_plot()` | Bauer (2005, items), Yalcin & Amemiya (2001, nonlinear factor analysis), Pek et al. (2009, latent variables), Molenaar et al. (2010), Smits et al. (2016) |
| Rank-by-rank simulated reference for ordered statistics (parallel analysis): `resid_reference()`, `hopper_plot()` | Horn (1965), Buja & Eyuboglu (1992) |
| Person-level residuals of observed variables and latent disturbances: `augment()` | Bollen & Arminger (1991), Sánchez et al. (2009), Ferrando (2010, item residuals of one person) |
| Person fit, residual-based Mahalanobis distance (definition, chi-square reference, one or several factors, ordinal items as in `lavPredict(mdist = TRUE)`): planned person-fit function | Yuan & Hayashi (2010), Yuan & Zhong (2008), Mansolf & Reise (2018), Block et al. (2025, with lavaan), Yuan, Fung & Reise (2004), Ferrando (2007, 2009, 2010), Ferrando et al. (2016), Schuster & Lübbe (2020), Yuan & Zhang (2012, R package `semdiag`) |
| Outliers, good and bad leverage cases, masking, robust estimation, distance plots | Yuan & Zhong (2008), Yuan & Hayashi (2010), Rousseeuw & van Zomeren (1990), Yuan & Bentler (2000), Reise et al. (2016) |
| Person fit, standardized log-likelihood $l_z$ and its corrections for estimated scores and short tests | Snijders (2001), Magis et al. (2012, tutorial), Sinharay (2016a, 2018), Gorney (2024), Gorney, Sinharay & Eckerly (2024), Reise & Widaman (1999), Sinharay (2016c, `lzstarMix`) |
| Person fit with several factors or subtests | Ferrando (2009), Conijn et al. (2014), Albers et al. (2016), Hong, Lin & Cheng (2021), Drasgow et al. (1991), Glas & Dagohoy (2007) |
| Person fit, choice of the reference (population, replicates at the person's score, conditional on the score, posterior predictive), level by trait value | Molenaar & Hoijtink (1990), de la Torre & Deng (2008), van Krimpen-Stoop & Meijer (1999), Sinharay (2016b), Glas & Meijer (2003), Gelman et al. (1996), Hong, Monroe & Falk (2020), Tendeiro et al. (2016, `PerFit`) |
| Person fit, targeted tests and follow-up of a flagged person (item residuals, person-response function, invariance over item subsets) | Ferrando & Lorenzo-Seva (2016), Emons et al. (2005), Glas & Dagohoy (2007), Klauer & Rettig (1990) |
| Person fit, nonparametric statistics and comparisons of many statistics | Karabatsos (2003), Emons (2008), Tendeiro & Meijer (2014), Meijer & Sijtsma (2001), Beck et al. (2019) |
| Person fit with missing responses; uncertainty of the item parameters | Block et al. (2025, residual distance), Zhang & Walker (2008); Cheng & Yuan (2010) |
| Design of a simulation study on person fit | Rupp (2013) |
| Planning and reporting any simulation study: checklist, number of replications, Monte Carlo standard errors, failed fits, studies of one's own method | Siepe et al. (2024) |
| Careless responding, aberrant persons in the sample, what to do with flagged persons | Meade & Craig (2012), Hong, Steedle & Cheng (2020), Patton et al. (2019, refitting without flagged persons), Zijlstra et al. (2007, 2011), Jones et al. (2023), Niessen et al. (2016), Braeken & van Laar (2026), Qiu et al. (2024), Reise et al. (2016), Meijer & Tendeiro (2012) |
| Response styles (preferring or avoiding the end categories, agreement): definitions, size, effect on results, power of person-fit statistics, modelling | Kline (2023, pp. 396–397), Plieninger (2017, size and bias), Conijn et al. (2014, share of person misfit explained), Emons (2008), Zijlstra et al. (2011), Ferrando, Vigil-Colet & Lorenzo-Seva (2016, seven kinds of inconsistent answers), Reise et al. (2016, p. 818), Maydeu-Olivares & Coffman (2006, random intercept), Arias et al. (2024, answers that ignore the content) |
| Influence of single cases on estimates and model comparisons (not the same as person fit) | Pek & MacCallum (2011), Sterba & Pek (2012), Lee & Wang (1996), Poon et al. (1999, ordinal items), Coffman & Millsap (2006, share of a case in the chi-square) |
| Local misfit beyond global fit, causes of local dependence: `resid_cor()`, `hopper_plot()` | Kyriazos & Poga (2026), Black (2026), Thoemmes et al. (2018) |
| Maximum-type tests, multiplier bootstrap, multiplicity control: `resid_reference()`, `hopper_plot()` | Guo & Tang (2021), Maydeu-Olivares & Liu (2015, pairwise z with Bonferroni/BH), Hothorn et al. (2008), Chernozhukov et al. (2013), Fan et al. (2018), Heiny et al. (2021), Leung & Drton (2018), Smith & Cribbie (2013) |
| Visual LVM diagnostics (`hopper_plot()` origin, trail plots, disturbance-dependence, measurement & crosshair plots): `hopper_plot()`, `modification_plot()`, `item_plot()`, `plausible_values()` | Fife et al. (2023, `flexplavaan`), Buja et al. (2009, inference from plots) |
| Simultaneous Q–Q confidence bands, global envelope tests (`rank`, `erl`, `cont`, `area`, `qdir`, `st`), combined & composite-hypothesis envelopes: `resid_qq()`, `item_plot()` | Myllymäki & Mrkvička (2024, `GET`), Myllymäki et al. (2017), Aldor-Noiman et al. (2013), Warton (2023), Weine et al. (2023, `qqconf`), Buja & Rolke (n.d.), Atkinson (1981, min-max envelope), Moral et al. (2017, pointwise, `hnp`) |
| Bootstrap hypothesis testing guidelines ($H_0$-consistent resampling, pivotal/Studentized statistics) | Hall & Wilson (1991) |
| Number of simulated datasets when several items are tested, decisions that depend on the seed: `item_fit()`, `person_fit()` | Gandy & Hahn (2016) |

---

## A. SEM foundations, `lavaan`, and ordinal/mixed measurement models

Folder: `sources/sem_measurement_models/`

### [x] Rosseel (2012) — `lavaan` R package for SEM
- **File:** `sources/sem_measurement_models/rosseel_2012_lavaan_r_package_sem.pdf`
- **Citation:** Rosseel, Y. (2012). lavaan: An R Package for Structural Equation Modeling. *Journal of Statistical Software*, 48(2), 1–36.
- **Type & length:** Journal article; 36 pages (pp. 1–36).
- **Used in:** Package-wide (`model_info()`, `.assert_lavaan_fit()`, `factor_scores()`, `augment()`, `prepare()`, `resid_cor()`, `parameter_estimates()`, `plausible_values()`).
- **What to find here:**
  - Architecture and motivation of `lavaan` (v0.4-14 for continuous observed data; categorical support planned for v0.5), including `mimic` options (`"Mplus"`, `"EQS"`).
  - Model syntax (`=~`, `~`, `~~`, `~ 1`, `:=`, `==`, `<`, `>`), automatic defaults for `cfa()`/`sem()` (`auto.var`, `auto.fix.first`, `int.ov.free`, `std.lv`), and core S4 methods (`parTable()`, `fitted()`, `resid()`, `vcov()`, `predict()`, `parameterEstimates()` with `std.lv`/`std.all`/`std.nox`).
  - Internal "all-y" LISREL matrix representation (`lambda`, `theta`, `psi`, `beta`) exposed via `inspect()`.
  - Multiple-group SEM (`group`, `group.equal`, `group.partial`), non-normal continuous inference (WLS/ADF, robust SEs, Satorra-Bentler `MLM`, Bollen-Stine bootstrap), FIML missing data, constraints, and `:=` delta-method SEs.
- **Key sections / equations / pages:** Sec. 3.2 & Table 1 (syntax, pp. 5–8); Sec. 4 & Tables 2–4 (`parTable()`, defaults, methods, `parameterEstimates()`, pp. 8–17); Sec. 5.2 & 5.4 (`inspect()` all-y LISREL matrices, pp. 20–25); Sec. 6 (multiple groups, pp. 25–26); Sec. 7.1–7.4 (WLS/ADF discrepancy p. 27, robust SEs, FIML, constraints, delta method, pp. 26–33).

### [x] Muthén & Asparouhov (2002) — Categorical outcomes, Delta vs. Theta
- **File:** `sources/sem_measurement_models/muthen_2002_latent_variable_categorical_outcomes.pdf`
- **Citation:** Muthén, B., & Asparouhov, T. (2002, December 9). *Latent Variable Analysis With Categorical Outcomes: Multiple-Group And Growth Modeling In Mplus.* Mplus Web Notes: No. 4, Version 5. Muthén & Muthén.
- **Type & length:** Technical web note; 23 PDF pages (numbered 0–22).
- **Used in:** `R/ordinal_helpers.R` (`.ordinal_params()`, `.ordinal_predict()`), `augment()` (`.augment_ordinal()`), `prepare()` (`.prepare_ordinal()`), `plausible_values()`, `item_data()`.
- **What to find here:**
  - Contrasts Conditional Probability (CP) / IRT and Latent Response Variable (LRV) formulations ($y^*_i = \nu + \lambda \eta_i + \epsilon_i$ with thresholds $\tau_c$), deriving exact algebraic conversions between them.
  - Defines the scaling factor $\Delta = 1/\sqrt{\sigma^*}$ and LRV identification (up to $p(p-1)/2 + r$ identifiable parameters per group).
  - Details Mplus's **Delta** ($\theta_g = \Delta_g^{-2} - \lambda_g^2\psi_g$ as remainder) vs. **Theta** ($\theta_g$ free, $\Delta_g^{-2} = \lambda_g^2\psi_g + \theta_g$ as remainder) parameterizations for multiple-group and longitudinal models, plus MIMIC DIF modeling.
  - Compares Mplus with 3-stage LISREL/PRELIS and reports WLSMV Monte Carlo simulations (500 replications), recommending Delta first unless sample size is very large.
- **Key sections / equations / pages:** Sec. 2.1–2.4 (CP vs. LRV, identification, Eqs. 1–22, pp. 2–7); Sec. 4.1 Delta approach (Eqs. 23–25, pp. 8–9); Sec. 4.2 Theta approach (Eq. 26, p. 9); Sec. 4.3 multi-group invariance & standardization (Eqs. 27–28, pp. 9–10); Sec. 6–8 (growth & LISREL comparison, Eqs. 29–38, pp. 11–16); Sec. 9 (MC simulations, Eqs. 39–47, pp. 16–20).

### [x] Muthén (1984) — General SEM with continuous, binary, and ordinal indicators
- **File:** `sources/sem_measurement_models/muthen_1984_general_sem_categorical_continuous.pdf`
- **Citation:** Muthén, B. (1984). A general structural equation model with dichotomous, ordered categorical, and continuous latent variable indicators. *Psychometrika*, 49(1), 115–132.
- **Type & length:** Journal article; 18 pages (pp. 115–132).
- **Used in:** Mixed continuous/ordinal/binary indicator framework (`augment()`, `prepare()`, `ordinal_helpers.R`, `plausible_values()`, `resid_cor()`).
- **What to find here:**
  - General multiple-group SEM combining dichotomous, ordered polytomous, and continuous indicators via latent response variables $y^* = \nu + \Lambda\eta + \varepsilon$ and structural equations $\eta = \alpha + B\eta + \Gamma x + \zeta$ (Case A: no $x$; Case B: conditional on $x$).
  - Conditional moments of $y^*$ and diagonal scaling matrix $\text{diag}(\Delta) = [\text{diag}(V(y^* \mid x))]^{-1/2}$.
  - Three-stage limited-information GLS (WLS) estimation (foundation of WLSMV): Stage 1 univariate ML, Stage 2 bivariate ML (tetrachoric, polychoric, polyserial, Pearson correlations), Stage 3 WLS minimization $F_3$ with asymptotic covariance weight matrix $W^{(g)}$.
  - Two empirical applications (two-group ordinal Likert attitudes; longitudinal binary indicators with covariates) including bivariate normality checks.
- **Key sections / equations / pages:** Sec. 2 (general model & $\Delta$ scaling, Eqs. 1–10, pp. 116–117); Sec. 3.1–3.4 ($\sigma_1, \sigma_2, \sigma_3$ & 3-stage WLS estimation, Eqs. 11–25, pp. 117–120); Sec. 4.1–4.2 (examples, Tables 1–6, pp. 120–131); Sec. 5 (conclusion, pp. 131–132).

### [x] Muthén (1998–2004) — Mplus Technical Appendices (Version 3)
- **File:** `sources/sem_measurement_models/muthen_2004_mplus_technical_appendices.pdf`
- **Citation:** Muthén, B. O. (1998–2004). *Mplus Technical Appendices* (Version 3, March 2004). Los Angeles, CA: Muthén & Muthén.
- **Type & length:** Technical documentation / appendices; 64 PDF pages (front matter 4 pp., numbered pp. 1–58 covering Appendices 1–12, References pp. 51–55, Index pp. 57–58).
- **Used in:** `factor_scores()`, `plausible_values()`, `R/ordinal_helpers.R`, `augment()`, `prepare()`, `resid_cor()`, `parameter_estimates()`.
- **What to find here:**
  - Unified documentation of Mplus Version 3 across 12 appendices: categorical regression, general latent-response framework, standardization, ML/GLS/WLS/WLSMV estimators, fit tests/residuals, missing data, growth, mixture, complex/two-level sampling, factor scores, and Monte Carlo simulation.
  - Exact Delta-parameterization residual-variance identity $\text{diag}[\Theta] = \Delta^{-2} - \text{diag}[\Lambda(I - B)^{-1}\Psi(I - B)'^{-1}\Lambda']$.
  - Robust sandwich covariance estimation with diagonal weight matrix $W$ (WLSM/WLSMV), Satorra-Bentler $G_M$ / $G_{MV}$, SRMR/RMSR/WRMR, and MI/EPC.
  - Bayesian factor score posterior $g(\eta_i \mid y_i, x_i) \propto \phi(\eta_i \mid x_i) f(y_i \mid \eta_i, x_i)$ yielding regression scores for all-continuous models and MAP (EBM) scores under conditional independence for categorical/mixed indicators.
- **Key sections / equations / pages:** App. 1 (categorical regression, Eqs. 1–32, pp. 1–5); App. 2 (general framework, $\Delta$ & $\Theta$ Eq. 43–44, thresholds Eqs. 47–53, pp. 7–14); App. 3 (standardized parameters, Eqs. 65–93, pp. 15–16); App. 4 (estimators & WLSMV, Eqs. 94–110, pp. 17–20); App. 5 (fit indices, correlation residuals, SRMR/WRMR Eqs. 128–130, pp. 21–24); App. 6 (MAR FIML, Eqs. 131–133, pp. 25–26); App. 11 (*Estimation of Factor Scores*, Eqs. 222–232, pp. 47–48).

### [x] Millsap & Yun-Tein (2004) — Factorial invariance in ordered-categorical measures
- **File:** `sources/sem_measurement_models/millsap_2004_factorial_invariance_ordered_categorical.pdf`
- **Citation:** Millsap, R. E., & Yun-Tein, J. (2004). Assessing factorial invariance in ordered-categorical measures. *Multivariate Behavioral Research*, 39(3), 479–515. https://doi.org/10.1207/S15327906MBR3903_4
- **Type & length:** Journal article; 38 PDF pages (cover + pp. 479–515).
- **Used in:** `model_info()`, `ordinal_helpers.R`, `augment()` (`.augment_ordinal()`), `prepare()` (`.prepare_ordinal()`), `plausible_values()`, `parameter_estimates()`.
- **What to find here:**
  - Formal definition of factorial invariance for ordered-categorical items through conditional response probabilities $P_k(X_{ijk} = x \mid \xi_{ik})$, covering thresholds, intercepts, loadings, and unique variances while allowing $(\kappa_k, \Phi_k)$ to differ across groups.
  - Minimal sufficient identification proofs across four cases (polytomous vs. dichotomous $\times$ congeneric vs. non-congeneric) under both $\text{diag}(\Sigma_k^*) = I$ (delta-style) and theta ($\Theta_k = I$ in reference group) parameterizations.
  - Detailed comparison of LISREL 8.52 vs. Mplus 2.12 baseline *df* and simulation results ($n_k = 5000$), showing how Mplus separates threshold, loading, and unique-variance non-invariance.
- **Key sections / equations / pages:** Model & invariance (Eqs. 1–11, pp. 480–484); Model identification (pp. 484–487); LISREL vs. Mplus, Delta vs. Theta (Eqs. 12–14, Table 1, pp. 487–491); Illustrations & Discussion (Tables 2–7, pp. 492–499); Appendix A (identification proofs, Eqs. A1–A31, pp. 502–513); Appendix B (simulation design, Eqs. B1–B3, pp. 513–515).

### [x] Kamata & Bauer (2008) — Relation between factor analytic and IRT models
- **File:** `sources/sem_measurement_models/kamata_2008_relation_factor_analytic_irt_models.pdf`
- **Citation:** Kamata, A., & Bauer, D. J. (2008). A Note on the Relation Between Factor Analytic and Item Response Theory Models. *Structural Equation Modeling: A Multidisciplinary Journal*, 15(1), 136–153. https://doi.org/10.1080/10705510701758406
- **Type & length:** Journal article (Teacher's Corner); 19 PDF pages (cover + pp. 136–153).
- **Used in:** `ordinal_helpers.R`, `augment()`, `prepare()`, `item_data()`, `item_plot()` (bridging `delta`/`theta` CFA and IRT metrics).
- **What to find here:**
  - $2 \times 2$ taxonomy of binary FA parameterizations crossing latent-response scaling (marginal / delta vs. conditional / theta) with factor scaling (reference indicator vs. standardized factor).
  - Exact general conversion formulas from any binary FA parameterization (including estimated $E(\xi), V(\xi)$) to 2PL IRT slope $\alpha_i$ and intercept $\beta_i$ (noting extension to ordinal FA / GRM in footnote 3).
  - Empirical verification on LSAT6 ($N = 1,000$, 5 items) against BILOG-MG, illustrating how tests on untransformed parameters depend on scaling constraints.
- **Key sections / equations / pages:** Binary FA parameterizations (Eq. 1a–1b, Table 1, Fig. 1, pp. 137–140); Relation to 2PL IRT (pp. 140–141); Transformation formulas (Eqs. 2–3, Table 2, footnote 3, pp. 141–144); LSAT6 example (Tables 3–5, pp. 143–147); Appendix SAS `NLMIXED` code (pp. 149–153).

### [x] Forero & Maydeu-Olivares (2009) — Limited vs. full information GRM estimation
- **File:** `sources/sem_measurement_models/forero_2009_limited_vs_full_info_irt_graded_response.pdf`
- **Citation:** Forero, C. G., & Maydeu-Olivares, A. (2009). Estimation of IRT Graded Response Models: Limited Versus Full Information Methods. *Psychological Methods*, 14(3), 275–299. https://doi.org/10.1037/a0015825
- **Type & length:** Journal article; 25 pages (pp. 275–299).
- **Used in:** `ordinal_helpers.R`, `augment()`, `prepare()`, `item_data()`, `resid_cor()` (categorical CFA/WLSMV vs. IRT GRM trade-offs).
- **What to find here:**
  - Exact bidirectional conversions between Samejima's normal-ogive GRM (with logistic scaling $D = 1.702$) and CIFA under both unstandardized/`theta` and standardized/`delta` parameterizations.
  - 324-condition Monte Carlo comparison (1,000 replications each) of EM-FIML vs. 3-stage limited-information CIFA–ULS: comparable accuracy in most conditions, CIFA–ULS vastly faster for multidimensional models (7 s vs. 167 s mean in 3D), FIML preferred in harsh settings ($N = 200$, 3 binary items/factor, low loadings, high skewness).
  - Shows why standardized parameterization simplifies optimization and reduces improper solutions vs. unstandardized correlation constraints.
- **Key sections / equations / pages:** Normal GRM & CIFA formulation (Eqs. 1–9, pp. 277–278); FIML vs. CIFA estimation (Eq. 10, footnote 6, pp. 278–280); Simulation design (footnote 13 `delta`/`theta`, pp. 282–284); Results & method guidance (Tables 2–9, Fig. 2, pp. 284–293); Appendix technical details & conversions (Eqs. A.1–A.19, pp. 297–299).

### [x] Kline (2023) — *Principles and Practice of Structural Equation Modeling* (5th ed.)
- **File:** `sources/sem_measurement_models/kline_2023_principles_practice_sem_5ed.pdf`
- **Citation:** Kline, R. B. (2023). *Principles and Practice of Structural Equation Modeling* (5th ed.). The Guilford Press. (Methodology in the Social Sciences.) ISBN 978-1-4625-5191-0 (paperback); 978-1-4625-5200-9 (hardcover).
- **Type & length:** Textbook; 514 PDF pages (front matter pp. i–xviii, text & back matter pp. 1–494).
- **Used in:** Applied guidance across `resid_cor()`, `resid_corrplot()`, `resid_qq()`, `hopper_plot()`, `factor_scores()`, `augment()`, `prepare()`, and documentation/vignettes.
- **What to find here:**
  - Modern `lavaan`-centered SEM textbook covering covariance-based SEM, composite SEM, and Pearl's SCM.
  - Strong emphasis on routine local fit diagnostics: correlation residuals (`"cor.bollen"` vs. `"cor.bentler"`), standardized/normalized/mean residuals, Q–Q plots, and small-sample `lavResiduals()` tests alongside global fit indices.
  - Full coverage of continuous, ordered-categorical (`delta` vs. `theta`, DWLS/WLSMV), and mixed indicators; multi-group measurement invariance; FIML vs. multiple imputation; Heywood cases; factor score indeterminacy and FSR.
- **Key chapters / sections / pages:**
  - Ch. 3 *Steps and Reporting* (pp. 32–45; JARS-Quant local-fit reporting Table 3.1, pp. 39–41).
  - Ch. 4 *Data Preparation* (pp. 46–66; missing data, screening, App. 4.A MI).
  - Ch. 9 *Global Estimation and Mean Structures* (pp. 131–155; residuals & Q–Q plots pp. 145–147, Topic Box 9.3 `"cor.bollen"` vs. `"cor.bentler"` p. 147, App. 9.A info matrices).
  - Ch. 10 *Model Testing and Indexing* (pp. 156–181; scaled $\chi^2$/robust SEs, RMSEA/CFI/SRMR, tips for inspecting residuals p. 173).
  - Ch. 12 *Comparing Groups* (pp. 203–213; group-wise residuals Tables 12.4–12.5).
  - Ch. 14 *Confirmatory Factor Analysis* (pp. 229–262; factor score indeterminacy p. 230, residuals Table 14.4 p. 243, estimation problems pp. 246–249).
  - Ch. 17 *Analyses in Small Samples* (pp. 309–318; FSR p. 310, `lavResiduals()` CRMR/SRMR & $z$-tests pp. 316–317).
  - Ch. 18 *Categorical CFA* (pp. 319–330; `delta` vs. `theta` pp. 323–324, WLSMV, mixed indicators p. 325, polychoric residuals Table 18.3 p. 328, IRT–CFA p. 329).
  - Ch. 22 *Measurement Invariance* (pp. 393–413; categorical invariance `delta`/`theta` pp. 409–410).
  - Ch. 23 *Best Practices in SEM* (pp. 414–424; local-fit reporting & tabulation).

### [x] Maydeu-Olivares & Coffman (2006) — Random intercept item factor analysis
- **File:** `sources/sem_measurement_models/maydeu_olivares_2006_random_intercept_item_factor_analysis.pdf`
- **Citation:** Maydeu-Olivares, A., & Coffman, D. L. (2006). Random intercept item factor analysis. *Psychological Methods, 11*(4), 344–362. https://doi.org/10.1037/1082-989X.11.4.344. The free version on SSRN (https://doi.org/10.2139/ssrn.1019956) is a draft of 2003 with fewer models and without the simulation; do not use it.
- **Type & length:** Journal article (model, example, small simulation study); 19 PDF pages (pp. 344–362).
- **Used in:** planned person-fit function and its simulation study: size of agreement in real data, and how to model it instead of flagging persons.
- **What to find here:**
  - Model: the intercept of every item varies over persons by the same amount, y_ij = μ_i + ζ_j + λ_i′η_j + e_ij with var(ζ) = φ (Eqs. 4–5, p. 347). Covariance matrix φ11′ + ΛΨΛ′ + Θ (Eq. 7, p. 348).
  - In software: one more factor with all loadings 1 and a free variance, uncorrelated with the others. The data cannot tell it from a substantive factor of this form (p. 349; proof pp. 361–362).
  - Not invariant to recoding: recoded items need the loading −1 (p. 349; p. 362). To be fitted to covariances, not correlations (p. 349).
  - Meant for idiosyncratic use of the scale, agreement and social desirability (pp. 344–345). Limit: the intercept has to be uncorrelated with the factors (pp. 347, 359).
  - Example: Life Orientation Test, N = 389, 7 items with 5 categories treated as continuous, not recoded. Chi-square (df): one factor 185.78 (14), random intercept 19.63 (13), two factors 16.99 (13), bifactor 7.82 (7), CT-C(M−1) 10.02 (10) (Table 3, p. 352).
  - **Size:** variance of the intercept .13 (SE .01), i.e. 10 to 13% of the variance of the items; the optimism factor explains 29 to 58% (p. 353).
  - Power of the chi-square test to tell the models apart (8 items, ML, 1000 replications; Table 8, p. 358). If a random intercept with φ = .05 is left out, .93 of the samples with N = 200 reject the one-factor model. Two factors instead of a random intercept with φ = .15 are rejected in .27, .54, .77 and .97 (N = 200, 400, 600, 1000), a bifactor model hardly ever.
  - ζ of a single person is not estimated with the model (p. 347).
- **Key sections / equations / pages:** model pp. 346–349; ordinal items pp. 349–350; example pp. 350–355; simulation pp. 356–358; discussion pp. 358–360; appendix pp. 361–362.

### [x] Savalei & Rosseel (2022) — Incomplete-data SEs and test statistics in `lavaan`
- **File:** `sources/sem_measurement_models/savalei_2022_computational_options_incomplete_data_sem.pdf`
- **Citation:** Savalei, V., & Rosseel, Y. (2022). Computational Options for Standard Errors and Test Statistics with Incomplete Normal and Nonnormal Data in SEM. *Structural Equation Modeling: A Multidisciplinary Journal*, 29(2), 163–181. https://doi.org/10.1080/10705511.2021.1877548 *(Published online October 8, 2021.)*
- **Type & length:** Journal article; 20 PDF pages (cover + pp. 163–181).
- **Used in:** `parameter_estimates()`, `augment()`, `model_info()`, `resid_cor()` / `resid_qq()` (`vcov(fit)` and `lavaan` `se`, `test`, `information`, `h1.information`, `missing = "ML"`, `"MLM"`, `"MLR"` options).
- **What to find here:**
  - Casewise and pattern-grouped FIML derivatives, observed vs. expected information matrices ($A_\beta, A_\theta, W_j$), and outer-product score matrices ($B_\beta, B_\theta$) under MCAR/MAR and normality/nonnormality.
  - Catalog of consistent asymptotic parameter covariance estimators under $H_0$ true vs. false (Table 3), showing only the Huber–White sandwich $\hat{A}_\theta^{-1}\hat{B}_\theta\hat{A}_\theta^{-1}$ stays consistent under misspecification.
  - Scaling correction variants ($c_0, a_0$) for mean-corrected ($T_M$) and mean-and-variance-adjusted ($T_{MV}$) chi-square tests, mapping all `lavaan` 0.6–8 options (Tables 4–10) and `lavInspect()` code for custom combinations.
- **Key sections / equations / pages:** Log-likelihood derivatives & information matrices (Eqs. 1–28, Table 1, pp. 164–167); SEs & `lavaan` options (Eqs. 29–34, Tables 2–5, pp. 167–170); Test-statistic scaling corrections & `"MLM"`/`"MLR"` defaults (Eqs. 35–40, Tables 6–10, pp. 171–174); Appendix Parts A–D (pp. 179–181).

### [x] Asparouhov & Muthén (2010) — Weighted least squares with missing data
- **File:** `sources/sem_measurement_models/asparouhov_2010_weighted_least_squares_missing_data.pdf`
- **Citation:** Asparouhov, T., & Muthén, B. (2010, August 14). *Weighted least squares estimation with missing data* [Mplus technical report]. No DOI.
- **Type & length:** Technical note with a consistency proof and one small simulation; 10 PDF pages (pp. 1–10).
- **Used in:** `item_fit()`, `factor_scores()`, `resid_cor()` with `missing = "pairwise"`: pairwise WLSMV for ordinal items is shown to be consistent only if missingness depends on covariates at most.
- **What to find here:**
  - MCAR: the missing pattern depends on nothing; MARX: on the covariates only; MAR: also on the observed outcomes; NMAR: also on the missing ones. Without covariates MARX equals MCAR (pp. 2–3).
  - First stage (thresholds, slopes) from each variable's observed cases, second stage (correlations) from the cases with both variables, i.e. pairwise deletion. Consistent under MARX (pp. 4–5); standard errors as for complete data (pp. 5–6). The same holds for WLSMV, WLSM and ULSMV (pp. 3–4).
  - Simulation: 3 binary items, 1 factor regressed on a covariate, missingness from the covariate only (MARX), about 26% per item, 100 datasets; N is not reported (p. 7).
  - Pairwise: absolute bias ≤ .03, coverage .93–.99, MSE .004–.024. Listwise: bias ≤ .05, coverage .92–.97, MSE .012–.050 (Table 1, p. 8).
  - Under MAR the authors refer to another report for the weaknesses of WLS and advise ML, Bayes, or multiple imputation followed by WLS (p. 8). WLS cannot be used for NMAR models; covariates that predict missingness can make MARX more plausible (pp. 8–9).
  - Limits: no simulation under MCAR, MAR or NMAR; no test of fit.
- **Key sections / equations / pages:** definitions (pp. 2–3); proof (Eqs. 1–4, pp. 4–6); simulation (p. 7, Table 1, p. 8); discussion (pp. 7–9).

### [x] Shi, Lee, Fairchild & Maydeu-Olivares (2020) — Missing data in ordinal factor analysis
- **File:** `sources/sem_measurement_models/shi_2020_ordinal_factor_analysis_missing_data.pdf`
- **Citation:** Shi, D., Lee, T., Fairchild, A. J., & Maydeu-Olivares, A. (2020). Fitting ordinal factor analysis models with missing data: A comparison between pairwise deletion and multiple imputation. *Educational and Psychological Measurement*, 80(1), 41–66. https://doi.org/10.1177/0013164419845039
- **Type & length:** Simulation study; 26 PDF pages (pp. 41–66).
- **Used in:** `item_fit()`, `factor_scores()` with `missing = "pairwise"`: pairwise estimates, on which both rest, are strongly biased when missingness depends on other items, and the chi-square test then rejects a correct model.
- **What to find here:**
  - Design: one factor fitted to 12 items (loadings .70) from one factor or two factors of 6 (correlation .9, .8, .7, .6); 2 or 5 categories; N = 200, 500, 1,000; 15, 25, 50% missing in items 7–12; completely at random, or at random: every case beyond a percentile of the sum of items 1–6 loses items 7–12, an extreme mechanism (our reading); 500 replications; WLSMV in Mplus 7.4, pairwise against 100 latent-variable imputations (pp. 44–46).
  - Outcome: absolute relative difference from the complete-data average, largest over the items of a block, for loadings and thresholds (pp. 46–48). Completely at random: all below 10% (Table 1, pp. 49–50).
  - At random, 25% missing, items with missing values: pairwise, loadings 21.8–34.5% (binary) and 14.3–24.7% (5 categories), thresholds 43.1–69.1% and 36.8–71.2%; imputation, loadings 3.0–7.6% and 0.6–1.8%, thresholds 6.0–10.7% and 1.7–3.8% (Table 2, p. 51). Complete items are little affected.
  - Fit completely at random, true model: pairwise chi-square near complete data; imputation (averaged statistics) inflated, e.g. 80.76 against 54.06 (25%, N = 1,000, binary). With misfit, pairwise is too small (332.53 against 418.50). At random, pairwise is inflated, e.g. 163.66 against 54.06 (Table 3, p. 52). No rejection rates are reported.
  - RMSEA and WRMR follow the chi-square; CFI and TLI from imputation stay close to complete data except for some cells with 50% missing (Tables 4–7, pp. 53–59).
  - Recommendation: pairwise if completely at random, otherwise imputation; judge fit after imputation by CFI and TLI (p. 60). Limits: 2 or 5 categories, one size of model; asymmetric items left open (p. 61).
- **Key sections / equations / pages:** design (pp. 44–47); Tables 1–2 (pp. 49–51); Tables 3–7 (pp. 52–59); recommendations (p. 60). Table 2 is titled "Completely at Random" but shows missing at random, and its binary entries for correlation .6 with N = 1,000 repeat those for correlation 1.0 with N = 200.

### [x] Chalmers (2012) — `mirt` R package
- **File:** `sources/sem_measurement_models/chalmers_2012_mirt_r_package.pdf`
- **Citation:** Chalmers, R. P. (2012). mirt: A multidimensional item response theory package for the R environment. *Journal of Statistical Software, 48*(6), 1–29. DOI not printed (http://www.jstatsoft.org/).
- **Type & length:** Software article; 29 PDF pages (pp. 1–29).
- **Used in:** related software; parameterization reference for a possible cross-check of ordinal item curves (`item_data()`, `item_plot()`) against a full-information fit. Not a source for person fit.
- **What to find here:**
  - Logistic 3PL and Samejima graded model in slope–intercept form with D "usually 1.702" (Eqs. 1–2, p. 3). The nominal and partial credit models are only mentioned (p. 4); nominal and rating-scale methods are listed as future work (p. 22).
  - Marginal ML: fixed-quadrature EM for exploratory and bifactor models, MH-RM for exploratory and confirmatory ones (pp. 4–8); multivariate discrimination and intercept (Eqs. 21–22, p. 13).
  - Diagnostics described: G², RMSEA, LD pair statistic of Chen & Thissen with Cramér's V, observed and expected frequencies of response patterns, item plots, EAP/MAP scores with SE (pp. 9–11, 26–28).
  - **No item-fit and no person-fit statistic is described.** Limited-information fit statistics, EM standard errors and multiple groups are future work (p. 22).
  - Comparison on simulated data (30 items, 3 factors): RMSD .047 `polymirt()`, .060 `mirt()`, .085 MCMCpack, .107 TESTFACT (p. 21); times in Table 1 (p. 20).
  - Limits: describes the 2012 version (functions `polymirt()`, `confmirt()`); says nothing about current mirt.
- **Key sections / equations / pages:** Eqs. 1–5 models and likelihood (pp. 3–4); Eqs. 6–16 EM (pp. 5–7); Eqs. 18–20 linear constraints (p. 8); LD and pattern residuals (pp. 10–11); Eqs. 21–22 (p. 13).

### [x] Shen & Leite (2022) — `SEMsens`, sensitivity of SEM paths to an omitted confounder
- **File:** `sources/sem_measurement_models/shen_2022_semsens_sensitivity_analysis.pdf`
- **Citation:** Shen, Z., & Leite, W. L. (2022). SEMsens: An R package for sensitivity analysis of structural equation models with the ant colony optimization algorithm. *Applied Psychological Measurement, 46*(2), 159–161. https://doi.org/10.1177/01466216211063233
- **Type & length:** Software note (Computer Program Exchange); 3 PDF pages (pp. 159–161).
- **Used in:** nothing in lavDiag; at most a mention of related lavaan-based software (sensitivity to an omitted confounder, not fit diagnostics).
- **What to find here:**
  - Sensitivity of path coefficients to a missing confounder, specified as a phantom variable without indicators; models with and without it are compared (p. 159).
  - Ant colony optimization searches the sensitivity parameters for objectives based on p-values, estimates or fit (p. 159).
  - Functions `sa.aco` and `sens.tables` (five summary tables); works with lavaan, raw data or covariance matrices; on CRAN (pp. 159–160).
  - No formulas, no example, no simulation or numerical results; the method is in Leite et al. (in press there).
- **Key sections / equations / pages:** whole text pp. 159–160; no equations, tables or figures.

---

## B. Factor scores and regression with factor scores

Folder: `sources/factor_scores/`

### [x] Skrondal & Laake (2001) — Regression among factor scores
- **File:** `sources/factor_scores/skrondal_2001_regression_among_factor_scores.pdf`
- **Citation:** Skrondal, A., & Laake, P. (2001). Regression among factor scores. *Psychometrika*, 66(4), 563–576. *(PDF contains pp. 563–575.)*
- **Type & length:** Journal article; 13 PDF pages (numbered pp. 563–575).
- **Used in:** `factor_scores()` (`method = "ml"` / Bartlett vs. `"regression"`), `item_data()` (regressing items on estimated factor scores), `transform = TRUE` distinction.
- **What to find here:**
  - Proves that *conventional* blockwise factor score regression (Regression for both $\xi,\eta$, or Bartlett for both) yields inconsistent $\hat{\Gamma}$ (attenuated toward zero) and severely underestimated $\rho^2$ and SEs.
  - Proves *revised* blockwise FSR (Regression scores for explanatory $\xi$, Bartlett scores for response $\eta$) is consistent for $\Gamma, \Psi, \rho_u^2$ and nearly as efficient as FIML in finite samples.
  - Shows *factorwise* Bartlett–Regression FSR is consistent only when explanatory factors are uncorrelated, with one explanatory factor, or in independent-clusters MIMIC models.
  - Explicit caution (Sec. 8, p. 574) that factor score regression performs very badly for **nonlinear** models (e.g., polynomial regression or GLMs) and differs from covariance-preserving scoring.
- **Key sections / equations / pages:** Sec. 2 (LR model, Eqs. 1–6, pp. 564–565); Sec. 3 (Regression & Bartlett scoring, Eqs. 7–18, pp. 565–566); Sec. 4 (conventional FSR, Theorem 1 & Corollary 1, Fig. 1, pp. 566–568); Sec. 5 (revised FSR, Theorem 2, Eqs. 19–22, pp. 569–570); Sec. 6 (MC study, Table 1, pp. 570–572); Sec. 7 (factorwise FSR, Theorem 3, Eq. 23–24, pp. 572–573); Sec. 8 (nonlinear/GLM caution, pp. 574–575).

### [x] Grice (2001) — Computing and evaluating factor scores
- **File:** `sources/factor_scores/grice_2001_computing_evaluating_factor_scores.pdf`
- **Citation:** Grice, J. W. (2001). Computing and evaluating factor scores. *Psychological Methods*, 6(4), 430–450. https://doi.org/10.1037//1082-989X.6.4.430
- **Type & length:** Journal article; 21 pages (pp. 430–450).
- **Used in:** `factor_scores()` (method trade-offs, indeterminacy, `transform = TRUE`), `item_data()`.
- **What to find here:**
  - Mathematics of factor score indeterminacy ($\rho, \rho^2, 2\rho^2 - 1$ minimum correlation between competing score sets).
  - Side-by-side comparison of refined methods (Thurstone regression, Anderson–Rubin, McDonald/ten Berge correlation-preserving, Bartlett, Harman) and coarse unit-weighted sum scores on *validity*, *univocality*, and *correlational accuracy*.
  - Practical SAS IML evaluation examples on WISC-III ($N = 215$) and guidance on constructing coarse scores from factor score weights rather than structure coefficients.
- **Key sections / equations / pages:** Indeterminacy (Eqs. 1–3, pp. 432–433); Factor score approximations (Eqs. 4–11, pp. 433–435); Evaluation criteria & examples (Tables 1–2, Fig. 1, Eqs. 12–14, pp. 435–441); Discussion & **Table 3** (properties comparison of refined methods, p. 443); Appendices A–E (pp. 446–450).

### [x] ten Berge, Krijnen, Wansbeek & Shapiro (1999) — Correlation-preserving factor scores
- **File:** `sources/factor_scores/ten_berge_1999_correlation_preserving_factor_scores.pdf`
- **Citation:** ten Berge, J. M. F., Krijnen, W. P., Wansbeek, T., & Shapiro, A. (1999). Some new results on correlation-preserving factor scores prediction methods. *Linear Algebra and its Applications*, 289, 311–318. *(PII `S0024-3795(97)10007-6`.)*
- **Type & length:** Journal article; 8 pages (pp. 311–318).
- **Used in:** `factor_scores(transform = TRUE)` (theoretical background for moment-/covariance-preserving linear transformations).
- **What to find here:**
  - General characterization of linear correlation-preserving (LCP) predictors satisfying $A'\Sigma A = \Phi$, comparing Anderson–Rubin–McDonald, Green (trace MSE), and Krijnen–Wansbeek–ten Berge (determinant MSE).
  - Closed-form determinant-minimizing LCP solution $C_d = \Sigma^{-1/2} L (L'\Sigma^{-1} L)^{-1/2}$ where $L = \Lambda\Phi^{1/2}$ (removing the need for iteration and handling singular $\Psi$).
  - Proofs showing equivalence with McDonald (when $\Psi$ is nonsingular) and Green (when $\Phi$ commutes with $\Lambda'\Sigma^{-1}\Lambda$, e.g., orthogonal factors), plus Löwner-ordering MSE comparison against Bartlett scores.
- **Key sections / equations / pages:** Sec. 2 (three LCP methods, Eqs. 3–7, p. 313); Sec. 3 (closed-form $C_d$, Lemma 1, Theorem 1, Eqs. 8–17, pp. 314–316); Sec. 4 (equivalences, Theorems 2–3, Corollary 1, Eqs. 18–21, pp. 316–317); Sec. 5 (comparison with Bartlett, pp. 317–318).

### [x] Estabrook & Neale (2013) — Factor score estimation with missing data
- **File:** `sources/factor_scores/estabrook_2013_factor_score_estimation_missing_data.pdf`
- **Citation:** Estabrook, R., & Neale, M. (2013). A Comparison of Factor Score Estimation Methods in the Presence of Missing Data: Reliability and an Application to Nicotine Dependence. *Multivariate Behavioral Research*, 48, 1–27. https://doi.org/10.1080/00273171.2012.730072
- **Type & length:** Journal article; 27 pages (pp. 1–27).
- **Used in:** `factor_scores()` (missing data behavior, ML/EBM/EAP vs. Bartlett, `se = TRUE` caveat), `item_data()`.
- **What to find here:**
  - Compares rescaled sum scores, subsetted Bartlett scores, unweighted row-FIML, and full ML (posterior-weighted FIML with multivariate normal factor prior) under complete data, MCAR, and MAR missingness.
  - Shows full ML achieves significantly higher reliability under missing data; explains differences via implicit imputation (Bartlett imputes population mean 0, sum scores impute person mean, full ML avoids imputation).
  - Predicts reliability from Guttman's communality ($R^2 = 0.996$ complete data) and $\text{Communality}^{1/(1 - P(\text{Miss}))}$ under missingness; warns that two-stage factor score SEs ignore parameter estimation uncertainty and overstate precision.
- **Key sections / equations / pages:** Scoring methods (Eqs. 1–5, pp. 2–4); Expected posterior ML (Eqs. 6–10, pp. 4–6); Simulation & reliability prediction (Tables 2–4, Eqs. 18–20, pp. 10–16); Empirical nicotine-dependence example (Table 5, p. 17); Discussion (implicit imputation & two-stage SE caveat, pp. 17–21); Appendices A–B (pp. 22–27).

### [x] Cheng & Yuan (2010) — Uncertain item parameters and trait recovery
- **File:** `sources/factor_scores/cheng_2010_fallible_item_parameters_trait_recovery.pdf`
- **Citation:** Cheng, Y., & Yuan, K.-H. (2010). The impact of fallible item parameter estimates on latent trait recovery. *Psychometrika, 75*(2), 280–291. https://doi.org/10.1007/s11336-009-9144-x
- **Type & length:** Journal article (derivation and simulation); 13 PDF pages (pp. 280–291).
- **Used in:** planned person-fit function: how much the uncertainty of item parameters matters for a reference with fixed estimates.
- **What to find here:**
  - Upward correction of the SE of the ML trait estimate for item parameters estimated in an independent calibration sample (pseudo-ML), 2PL (pp. 282–284).
  - Simulation: 40 real math items, calibration N = 200 or 2000, 200 scored persons at each θ = −2(0.5)2 (p. 285).
  - N = 2000: information SE / empirical SE .95–1.05 for θ in [−1.5, 0.5], but .79 at −2 and .64 at 1.5 and 2; corrected .87, .79, .94 (Table 1, p. 286).
  - N = 200: empirical SEs only slightly larger than with 2000 (at θ = 0 both .21; at 2: .89 vs .86); uncorrected ratio .60–.78 for θ ≥ 1 (Table 2, p. 287).
  - The authors: trait recovery is fairly robust to calibration size here, possibly because of the 2PL and the long test (p. 287).
  - Same-sample calibration and scoring needs an extra covariance term, not derived (p. 289).
- **Key sections / equations / pages:** Eqs. 3–6 (information SE), pp. 281–282; Eqs. 7–12, pp. 282–283; Eqs. 13–14, p. 284; Tables 1–2, pp. 286–287.

### [x] von Davier, Gonzalez & Mislevy (2009) — What plausible values are and why to use them
- **File:** `sources/factor_scores/von_davier_2009_what_are_plausible_values.pdf`
- **Citation:** von Davier, M., Gonzalez, E., & Mislevy, R. J. (2009). What are plausible values and why are they useful? *IERI Monograph Series: Issues and Methodologies in Large-Scale Assessments*, 2, 9–36. No DOI. (Year and volume are not printed in the PDF; they come from the name and the date of the file.)
- **Type & length:** Non-technical tutorial with a worked example and one simulated dataset; 28 PDF pages (pp. 9–36).
- **Used in:** `plausible_values()`, `item_data(scores = "pv")`: compute each statistic in each set of values and average the results, never average the values of a person.
- **What to find here:**
  - Plausible values are random draws from the posterior of a person's proficiency given the answers and background variables; they are not individual scores (pp. 11, 22–23, 35).
  - Combining: average the statistic over K sets; total variance = (1 + 1/K) × variance between the sets + mean sampling variance (Eq. 1, p. 23). Usually 5 sets, more are possible (p. 23).
  - Design: 4,000 cases in 2 × 2 groups, latent SD 1, binary items from a pool of 56; each person answers 24, 16 or 8; items calibrated with Parscale; 5 plausible values; one dataset, no replications (pp. 25–26).
  - Overall SD, truth 0.99; with 24/16/8 items: EAP .96/.94/.87, Warm ML 1.05/1.06/1.02, average of the values .95/.94/.88, per set .99/.99/.97 (Table 13, p. 30).
  - Low-status group with 8 items, truth mean −0.71 and SD 0.70: EAP without groups −0.55 and 0.67; average of the values −0.67 and 0.57; per set −0.67 and 0.69 (Table 15, p. 31).
  - Percentiles with 8 items: sum of squared errors .007 per set, .030 for the average of the values, .047 for EAP, .013 for Warm ML (Table 18, p. 33; by group, Table 19, p. 34).
  - Limits: says nothing about tests, p-values, item fit, a non-normal latent variable or what happens to a variable left out of the model that draws the values. No correlations are studied. On p. 30 the text on Warm ML contradicts Table 13.
- **Key sections / equations / pages:** example (pp. 12–22); combining (Eq. 1, p. 23); design (pp. 25–26); Tables 13–19 (pp. 30–34); conclusion (pp. 35–36).

### [x] Albert & Chib (1993) — Gibbs sampling with latent responses for binary and ordinal data
- **File:** `sources/factor_scores/albert_1993_bayesian_binary_polychotomous_data.pdf`
- **Citation:** Albert, J. H., & Chib, S. (1993). Bayesian analysis of binary and polychotomous response data. *Journal of the American Statistical Association*, 88(422), 669–679. https://doi.org/10.1080/01621459.1993.10476321 (not printed in the PDF)
- **Type & length:** Methodological article with three data examples and no simulation study; 12 PDF pages (JSTOR cover, then pp. 669–679).
- **Used in:** `plausible_values()`: the source of the data augmentation step for ordinal items.
- **What to find here:**
  - Binary probit regression: a latent normal response with variance 1 per case. It is drawn from a normal distribution truncated at 0 according to the answer (Eq. 6, p. 671). The regression coefficients are then drawn from a normal posterior, with a flat or a conjugate normal prior (Eq. 5, p. 671).
  - Ordered categories: latent responses truncated between the two thresholds (Eq. 17), each threshold uniform on the interval left by the latent responses and the neighbouring thresholds (Eq. 18), coefficients from Eq. 5. The first threshold is fixed at 0; the start is the ML estimate (p. 673).
  - Other links: a t link as a scale mixture of normals (Eqs. 7–11, p. 672); the logit is close to t with 8 df (pp. 672, 676). Unordered categories: multinomial probit (pp. 673–674).
  - One long chain: a short burn-in (10–40 cycles in their examples), strong positive autocorrelation, values taken every n cycles if independent ones are needed (p. 670). Batch means for the simulation error (p. 671). In a 7-coefficient example with 10,000 cycles, lag-one autocorrelations were .502–.919 (Table 2, p. 677).
  - Residuals for outliers use the posterior of the answer minus its fitted probability, not the latent responses (p. 677, Fig. 7).
  - Limits: regression with observed predictors, not factor models; no item fit; convergence is said to depend on the application (p. 670).
- **Key sections / equations / pages:** Gibbs sampler (Sec. 2, pp. 670–671); binary (Eqs. 3–6, p. 671); t link (pp. 671–672); ordered (Eqs. 15–18, p. 673); residuals (pp. 670, 677).

---

## C. GAMs, nonparametric item curves, and separation

Folder: `sources/item_curves_gam/`

### [x] Wood (2017) — *Generalized Additive Models: An Introduction with R* (2nd ed.)
- **File:** `sources/item_curves_gam/wood_2017_generalized_additive_models_2ed.pdf`
- **Citation:** Wood, S. N. (2017). *Generalized Additive Models: An Introduction with R* (2nd ed.). Texts in Statistical Science. Boca Raton, FL: CRC Press / Taylor & Francis Group. ISBN 978-1-4987-2833-1.
- **Type & length:** Textbook; xx + 476 pp. (497 PDF pages).
- **Used in:** `item_data()`, `item_plot()`, `R/item_data_helpers.R` (primary `mgcv` reference cited in `DESCRIPTION`).
- **What to find here:**
  - Complete modern reference for `mgcv`: thin plate regression splines, identifiability constraints, Demmler–Reinsch parameterization, effective degrees of freedom (`edf = tr(F)`), and choosing/checking basis dimension `k` (`gam.check()`).
  - Laplace-approximate REML (`Vr`, noting superiority over GCV against overfitting), stable $\log |S_\lambda|_+$ computation, Fellner–Schall updates, and direct nested iteration for extended/non-GLM likelihoods (`ocat`, `tw`, `nb`, beta models).
  - Overhauled inference: Nychka's across-the-function CI coverage argument, `seWithMean = TRUE` for individual smooths, smoothing-parameter uncertainty (`vcov(..., unconditional = TRUE)`), corrected conditional AIC, and Wood (2013) approximate $p$-values.
  - Practical `mgcv` workflows including `predict.gam(..., se = TRUE, type = "lpmatrix" / "response" / "terms")` and an explicit `ocat(R = 3)` example.
- **Key chapters / sections / pages:**
  - Ch. 4 *Introducing GAMs* (pp. 161–193; `mgcv` control Table 4.1 p. 185).
  - Ch. 5 *Smoothers* (pp. 195–247; identifiability & `edf` Sec. 5.4 pp. 210–214; TPRS Sec. 5.5.1 pp. 215–219; choosing `k` Sec. 5.9 p. 242).
  - Ch. 6 *GAM theory* (pp. 249–323; PIRLS & `edf` Sec. 6.1 pp. 249–255; REML vs. GCV Sec. 6.2.5–6.2.8 pp. 261–268; nested iteration for extended families Sec. 6.6 pp. 280–283 [beta/ocat mentioned p. 283]; posterior & CIs Sec. 6.10 pp. 293–301; smoothing-parameter uncertainty & corrected AIC Sec. 6.11 pp. 301–304 [beta p. 303]; approximate $p$-values Sec. 6.12 pp. 304–305).
  - Ch. 7 *GAMs in Practice: mgcv* (pp. 325–403; `predict.gam` & `lpmatrix` Sec. 7.2.6–7.2.7 pp. 339–342; `family = ocat(R = 3)` example p. 393).

### [x] Wood (2006) — *Generalized Additive Models: An Introduction with R* (1st ed.)
- **File:** `sources/item_curves_gam/wood_2006_generalized_additive_models_1ed.pdf`
- **Citation:** Wood, S. N. (2006). *Generalized Additive Models: An Introduction with R* (1st ed.). Texts in Statistical Science. Boca Raton, FL: Chapman & Hall/CRC. ISBN 978-1-4200-1040-4 (eBook); 1-58488-474-6 / 978-1-58488-474-3 (print).
- **Type & length:** Textbook; 404 PDF pages (front matter pp. i–xvii, text & bibliography pp. 1–383; Index listed in TOC p. 385 is omitted in PDF).
- **Used in:** Historical/supplementary `mgcv` reference alongside Wood (2017) (`item_data()`, `item_data_helpers.R`).
- **What to find here:**
  - Original presentation of penalized regression splines, thin plate regression splines, P-IRLS, GCV/UBRE/OCV smoothness selection (performance vs. outer iteration), and REML introduced in Ch. 6 (mixed models/GAMMs).
  - Bayesian posterior covariance and credible interval coverage simulations (useful for comparing changes introduced in the 2nd edition).
- **Key chapters / sections / pages:** Ch. 3 *Introducing GAMs* (p. 121); Ch. 4 *Some GAM Theory* (p. 145: TPRS Sec. 4.1.5 pp. 154–160, choosing `k` Sec. 4.1.7 p. 161, `edf` Sec. 4.4 p. 170, GCV/UBRE Sec. 4.5–4.7 pp. 172–189, Bayesian posterior & CI coverage Sec. 4.8–4.9 pp. 189–202); Ch. 5 *GAMs in Practice: mgcv* (p. 221: `predict.gam` & `lpmatrix` Sec. 5.2.6–5.2.7 pp. 243–246); Ch. 6 *Mixed Models and GAMMs* (REML Sec. 6.2.5 p. 298, GAMMs Sec. 6.6 pp. 316–318).

### [x] Wood, Pya & Säfken (2016) — Extended GAM families (`ocat`, `betar`, LAML)
- **File:** `sources/item_curves_gam/wood_2016_smoothing_parameter_general_smooth_models.pdf`
- **Citation:** Wood, S. N., Pya, N., & Säfken, B. (2016). Smoothing Parameter and Model Selection for General Smooth Models. *Journal of the American Statistical Association*, 111(516), 1548–1563. https://doi.org/10.1080/01621459.2016.1180986
- **Type & length:** Journal article; 17 PDF pages (cover + journal pp. 1548–1563; note: PDF ends on the first page of Kneib's discussion comment).
- **Used in:** `item_data()`, `R/item_data_helpers.R` (`.fit_gam_models()`, `.predict_gam_cols()`, `.predict_ocat_ci_delta()`, `.gam_separation()`).
- **What to find here:**
  - Numerically stable Laplace approximate marginal likelihood (LAML) Newton optimization for general regular likelihoods beyond exponential families — the theoretical core behind `mgcv::ocat()` and `mgcv::betar()` (`gam.fit4`).
  - Orthogonal reparameterization of $\log |S^\lambda|_+$ and pivoted-Cholesky dropping of unidentifiable parameters; implicit differentiation of $\hat{\beta}$ w.r.t. $\log \lambda$.
  - Smoothing-parameter-uncertainty-corrected posterior covariance $V_\beta' = V_\beta + V' + V''$ and corrected conditional AIC.
  - Explicit `ocat` cut-point parameterization $(-\infty, -1], (-1, \theta], (\theta, \infty)$ (explaining why `R = 2` leaves no free cut point) and benchmarks vs. `gamlss` (`beta`) and `BayesX` (`ocat`).
- **Key sections / equations / pages:** Sec. 2 (general framework, `edf`, Eqs. 1–2, pp. 1549–1550); Sec. 3.1 (LAML & implicit differentiation, Eq. 3, pp. 1550–1553); Sec. 3.3 & App. A (extended GAMs incl. `beta` & `ocat`, Eqs. A.1–A.4, pp. 1554–1555, 1561–1562); Sec. 4–5 (smoothing parameter uncertainty & corrected AIC, Eqs. 5–10, pp. 1555–1557); Sec. 6–7 (`beta`/`ocat` benchmarks & example, Figs. 4 & 6, pp. 1558–1559).

### [x] Smithson & Verkuilen (2006) — Beta regression for bounded scales
- **File:** `sources/item_curves_gam/smithson_2006_beta_regression_lemon_squeezer.pdf`
- **Citation:** Smithson, M., & Verkuilen, J. (2006). A Better Lemon Squeezer? Maximum-Likelihood Regression With Beta-Distributed Dependent Variables. *Psychological Methods*, 11(1), 54–71. https://doi.org/10.1037/1082-989X.11.1.54
- **Type & length:** Journal article; 18 pages (pp. 54–71).
- **Used in:** `item_data()` (`fam_cont = mgcv::betar(link = "logit")`), `.rescale_01()` and `.sv01()` in `R/item_data_helpers.R`.
- **What to find here:**
  - Rationale against normal-theory OLS for bounded psychological variables with skewness, heteroscedasticity, and ceiling/floor effects.
  - Mean–precision reparameterization ($\mu \in (0, 1)$, $\phi = \omega + \tau > 0$) with logit location link and negative-log precision link.
  - The exact two-step squeezing transformation implemented in `.sv01()`: $y' = (y - a)/(b - a)$ and $y'' = [y'(N - 1) + 0.5]/N$ mapping $[a, b]$ to $(0, 1)$.
  - Criteria contrasting beta regression vs. ordinal regression (recommending ordinal for coarse 4–5 point discrete scales).
- **Key sections / equations / pages:** Introduction & squeezing transformation (pp. 54–55, repeated p. 61); Model & ML estimation (Eqs. 1–6, pp. 57–60); Inference & diagnostics (pp. 60–61); Example 2 vs. `lowess` (Figs. 5–6, pp. 64–65); Conclusion: beta vs. ordinal/Tobit (pp. 67–70).

### [x] Ramsay (1991) — Kernel smoothing nonparametric ICCs
- **File:** `sources/item_curves_gam/ramsay_1991_kernel_smoothing_nonparametric_icc.pdf`
- **Citation:** Ramsay, J. O. (1991). Kernel Smoothing Approaches to Nonparametric Item Characteristic Curve Estimation. *Psychometrika*, 56(4), 611–630.
- **Type & length:** Journal article; 20 pages (pp. 611–630).
- **Used in:** Conceptual foundation for `item_data()` and `item_plot()`.
- **What to find here:**
  - Noniterative RESS procedure (Rank, Enumerate, Sort, Smooth) using Nadaraya-Watson kernel smoothing for nonparametric item/option characteristic curves (ICCs/OCCs).
  - Non-identifiability of the latent metric under strictly monotonic transformations, analytical pointwise confidence limits, and additive smooth formulation for multidimensional traits ($\eta[P(\theta)] = \sum_s f_s(\theta_s)$).
  - Equating parametric and nonparametric curves on a common continuum (expected total score) for visual misfit inspection.
- **Key sections / equations / pages:** Parametric limitations (Eqs. 1–4, pp. 612–613); Identifiability (Eqs. 6–8, pp. 614–615); RESS & kernel smoothing (Eqs. 9–14, pp. 615–618); Pointwise confidence limits (Eqs. 15–16, p. 619); GRE equating (Eq. 18, Fig. 6, pp. 624–627); Multidimensional additive ICCs (pp. 626–627).

### [x] Douglas & Cohen (2001) — Nonparametric IRFs for parametric model fit
- **File:** `sources/item_curves_gam/douglas_2001_nonparametric_irf_parametric_fit.pdf`
- **Citation:** Douglas, J., & Cohen, A. (2001). Nonparametric Item Response Function Estimation for Assessing Parametric Model Fit. *Applied Psychological Measurement*, 25(3), 234–243.
- **Type & length:** Journal article; 10 pages (pp. 234–243).
- **Used in:** Conceptual foundation for `item_data()`, `item_plot()`, `prepare()` grids, and agreement metrics (`rmse`, `mae`, `r2`).
- **What to find here:**
  - Comparing kernel-smoothed nonparametric IRFs against the closest approximating parametric IRF on the exact same latent distribution $F$.
  - Root Integrated Squared Error ($\text{RISE}$) discretized over a finite $\theta$ grid (analogous to `lavDiag`'s curve discrepancy metrics).
  - 3-step parametric bootstrap for item-level $p$-values and diagnostic examples showing nonmonotonicity, asymptote failures, and small-sample bandwidth trade-offs.
- **Key sections / equations / pages:** Nonparametric IRF (Eq. 1, pp. 235–236); Graphical inspection & RISE (Eq. 2, p. 237); Bootstrap significance procedure (pp. 237–238); Simulated & real-data examples (Eqs. 3–4, Figs. 1–2, pp. 238–242).

### [x] Pek, Sterba, Kok & Bauer (2009) — Semiparametric curves between latent variables
- **File:** `sources/item_curves_gam/pek_2009_nonlinear_relations_latent_variables.pdf`
- **Citation:** Pek, J., Sterba, S. K., Kok, B. E., & Bauer, D. J. (2009). Estimating and visualizing nonlinear relations among latent variables: A semiparametric approach. *Multivariate Behavioral Research*, 44(4), 407–436. https://doi.org/10.1080/00273170903103290
- **Type & length:** Tutorial with software, two artificial datasets and a real example; 31 PDF pages (cover, then pp. 407–436).
- **Used in:** `item_data()`, `item_plot()`, `item_fit()`: a mixture model can separate a skewed predictor from a curved relation, here between latent variables, not between a factor and its items.
- **What to find here:**
  - Mixture of K linear SEMs; the curve is the sum of the within-class lines weighted by the class probability given the latent predictor (Eqs. 3–6, pp. 413–414). The measurement model is linear and equal across classes (pp. 412–413).
  - The latent predictor is a mixture of normals, so its normality is not assumed (p. 410); residuals are normal within class.
  - Linearity is not rejected unless two likelihood ratio tests are both significant: equal predictor distribution across classes and equal lines across classes (p. 414).
  - Demonstration (N = 500, 3 + 3 indicators, one dataset each): a standardized χ²(3) predictor with a linear relation gives Δχ²(2) = 67.07 for the distribution and 1.28 (ns) for the lines; a quadratic relation rejects both (pp. 418–420).
  - Classes are chosen by BIC and similar indices; equal variances help estimation (pp. 409, 413); 100 random starts (p. 418). No advice on sample size.
  - Display: curve over model-implied contours with marginal densities, plus class probabilities; R package plotSEMM and an online utility (pp. 415–418). No confidence intervals, named as a limitation (p. 430).
- **Key sections / equations / pages:** method (Eqs. 1–6, pp. 411–414); software (pp. 415–418); examples (pp. 418–429); limitations (p. 430). Table 1 (p. 422) gives a higher BIC for two classes than for one for positive emotions, against the text.

### [x] Albert & Anderson (1984) — Separation and existence of MLEs
- **File:** `sources/item_curves_gam/albert_1984_existence_mle_logistic_regression.pdf`
- **Citation:** Albert, A., & Anderson, J. A. (1984). On the existence of maximum likelihood estimates in logistic regression models. *Biometrika*, 71(1), 1–10. Stable URL: https://www.jstor.org/stable/2336390
- **Type & length:** Journal article; 11 PDF pages (JSTOR cover + pp. 1–10).
- **Used in:** `.gam_separation()` and `.gam_fit_warning()` (`R/item_data_helpers.R`); `.fs_correct_extremes()` (`R/factor_scores_helpers.R`, `factor_scores()`).
- **What to find here:**
  - Exhaustive classification of binary and multinomial logistic regression data into *complete separation*, *quasicomplete separation*, and *overlap*.
  - Proofs that finite MLEs do not exist under complete (Theorem 1) or quasicomplete (Theorem 2) separation, and exist uniquely under overlap (Theorem 3).
  - Empirical detection rules (checking maximum predicted probability approaching 1 and diverging dispersion matrix elements) and note on extension to binary probit / concave link models.
- **Key sections / equations / pages:** Complete separation (Sec. 3.2, Theorem 1, Eq. 4, pp. 3–4); Quasicomplete separation (Sec. 3.3, Lemma 1, Theorem 2, Eqs. 6–14, pp. 4–6); Overlap (Sec. 3.4, Theorem 3, Eq. 15, p. 7); Separation detection (Sec. 4, Eqs. 16–18, pp. 7–8); Probit/generalization discussion (Sec. 5, pp. 9–10).

---

## D1. Residuals, size of misfit and local fit in SEM

Folder: `sources/local_fit_sem/`

### [x] Maydeu-Olivares (2017) — Assessing the size of model misfit in SEM
- **File:** `sources/local_fit_sem/maydeu_olivares_2017_assessing_size_model_misfit_sem.pdf`
- **Citation:** Maydeu-Olivares, A. (2017). Assessing the size of model misfit in structural equation models. *Psychometrika*, 82(3), 533–558. https://doi.org/10.1007/s11336-016-9552-7
- **Type & length:** Journal article (Psychometric Society Presidential Address); 26 pages (pp. 533–558).
- **Used in:** `resid_cor()`, `resid_corrplot()`, `resid_qq()`, `hopper_plot()`, and motivation for `item_data()`/`item_plot()` (individual residuals vs. expected values).
- **What to find here:**
  - Treats standardized residual covariances, residual correlations, SRMR, and CRMR as standardized effect sizes of SEM misfit.
  - Asymptotic distributions and SEs of raw, standardized, and correlation residuals under local alternatives for GLS/ML/ADF, plus asymptotically unbiased SRMR/CRMR estimators, CIs, and close-/exact-fit tests.
  - Shows CRMR is invariant to model size $p$ whereas population RMSEA shrinks with larger $p$ under constant misfit.
  - Practical workflow: order variables to match the fitted model, inspect largest $|e_{ij}|$ with multiplicity control, inspect per-item mean $|e_{ij}|$, and note CRMR application to ordinal/IRT bivariate misfit.
- **Key sections / equations / pages:** SRMR/CRMR (Sec. 3.1, Eqs. 7–8, pp. 537–539); Asymptotic distributions of residuals & Jacobian $\mathbf{F}$ (Sec. 5.1, Eqs. 11–17, pp. 540–542; App. Eqs. 34–36, pp. 555–556); Unbiased SRMR/CRMR & tests (Sec. 5.2–7, Eqs. 18–30, pp. 542–543; App. Eqs. 37–40); Simulation (Tables 1–3, pp. 544–547); RMSEA vs. CRMR (Sec. 8.1–9, Fig. 2, pp. 545–550); Applied workflow & ordinal note (Sec. 10 & 12, pp. 550–554).

### [x] Maydeu-Olivares & Shi (2017) — Effect sizes of model misfit (residual covariances & correlations)
- **File:** `sources/local_fit_sem/maydeu_olivares_2017_effect_sizes_model_misfit_residuals.pdf`
- **Citation:** Maydeu-Olivares, A., & Shi, D. (2017). Effect sizes of model misfit in structural equation models: Standardized residual covariances and residual correlations. *Methodology*, 13(Supplement), 23–30. https://doi.org/10.1027/1614-2241/a000129
- **Type & length:** Journal article; 8 pages (pp. 23–30).
- **Used in:** `resid_cor()`, `resid_corrplot()`, `resid_qq()`, `hopper_plot()`.
- **What to find here:**
  - Concise summary of $\mathrm{acov}(\mathbf{e}_u)$, $\mathrm{acov}(\mathbf{e}_s)$, and $\mathrm{acov}(\mathbf{e}_r)$ under both NT ($\Gamma_{\text{NT}}$) and ADF ($\Gamma_{\text{ADF}}$), emphasizing that ML with robust SEs must use the sandwich form (Eq. 6), not the AO simplification (Eq. 7).
  - Proof that standardized residual $z$-stats equal unstandardized residual $z$-stats ($z_s = z_u$), and are nearly identical to correlation residual $z$-stats when $\hat{\sigma}_{ii} \approx s_{ii}$.
  - 16-condition MC study showing residual $z$-tests and MIs have nearly identical Type I error and power; under non-normality, ADF SEs hold nominal coverage (~0.94–0.95 even at $N=100, p=30$) while NT SEs undercover (median 0.86).
  - Worked LOT example ($N = 389$) with factor-ordered matrix, Bonferroni adjustment, 90% CIs, and comparison to MIs.
- **Key sections / equations / pages:** Statistical theory & $\mathrm{acov}(\mathbf{e}_u)$ (Eqs. 1–7, pp. 24–25); Standardized & correlation residual SEs (Eqs. 8–9, p. 25); CIs, Wald $z$, & $z_s = z_u$ (Eqs. 10–12, p. 25); MC study (Tables 1–3, pp. 25–28); LOT example & discussion (Tables 4–6, pp. 27–30).

### [x] Ogasawara (2001) — Standard errors of fit indices using residuals
- **File:** `sources/local_fit_sem/ogasawara_2001_se_fit_indices_residuals_sem.pdf`
- **Citation:** Ogasawara, H. (2001). Standard errors of fit indices using residuals in structural equation modeling. *Psychometrika*, 66(3), 421–436.
- **Type & length:** Journal article; 16 pages (pp. 421–436).
- **Used in:** `resid_cor()` (`cor.bentler`, `cor`, `cov`), `resid_qq()` (foundational SE derivation cited by Maydeu-Olivares 2017 & Maydeu-Olivares & Shi 2017).
- **What to find here:**
  - Implicit-differentiation derivation of $\mathrm{acov}(\mathbf{u})$ for raw covariance residuals under normal-theory ML, explaining why LISREL5's normalized residuals overestimate SEs (ignoring $\mathrm{cov}(s_{ij}, \hat{\sigma}_{ij})$).
  - Exact delta-method asymptotic covariances/SEs for Bentler's standardized residuals ($b_{ij}$), correlation residuals ($v_{ij}$), RMR, SRMR, CRMR, and structured-means residuals ($m_j$, RMMR, SRMMR, $\mathrm{acov}(m_i, u_{jk})$).
  - Slight-misspecification extension $E(u_{ij}) = O(1/\sqrt{N})$ and GLS/LS/ADF discussion.
- **Key sections / equations / pages:** RMR/SRMR/correlation/LISREL5 residuals (Eqs. 1–4, pp. 421–423); Covariance residuals $\mathrm{acov}(\mathbf{u})$ (Eqs. 5–11, pp. 423–424); Standardized residuals $\mathrm{acov}(b_{ij}, b_{kl})$ & SRMR (Eqs. 12–14, pp. 424–425); Correlation residuals & CRMR (Eqs. 15–22, p. 425); Mean residuals (Eqs. 23–32, pp. 426–427); Simulations (Tables 1–6, pp. 427–432); GLS/LS/ADF & Appendix (Eqs. 34–39, A1–A5, pp. 432–435).

### [x] Browne (1984) — Asymptotically distribution-free methods
- **File:** `sources/local_fit_sem/browne_1984_adf_covariance_structures.pdf`
- **Citation:** Browne, M. W. (1984). Asymptotically distribution-free methods for the analysis of covariance structures. *British Journal of Mathematical and Statistical Psychology*, 37, 62–83.
- **Type & length:** Journal article; 22 pages (pp. 62–83).
- **Used in:** Theoretical foundation for `lavaan` WLS/ADF/robust inference and ADF residual covariance matrix $\Gamma_{\text{ADF}}$ in `resid_cor()` / `resid_qq()`.
- **What to find here:**
  - General asymptotic theory under finite fourth-order moments for GLS quadratic-form estimators and MWL, including sandwich covariance matrices under misspecified weight matrices and BGLS efficiency.
  - Residual-based ADF quadratic-form test statistic $c(\hat{\gamma}, S, \hat{\Upsilon})$ valid for any consistent, differentiable estimator (MWL, OLS, etc.).
  - Biased and unbiased ($k$-statistic) sample estimators of $\bar{\Upsilon}$ (fourth-order central moments) and simpler elliptical-distribution kurtosis corrections using rescaled Mardia kurtosis $\hat{\eta}$.
- **Key sections / equations / pages:** General theory, sandwich $\mathrm{L\,cov}$, residual-based test $c(\hat{\gamma}, S, \hat{\Upsilon})$ (Sec. 2, Eqs. 2.1–2.21b, Props. 1–4, pp. 63–71); ADF estimators of $\bar{\Upsilon}$ & Gauss-Newton algorithm (Sec. 3, Eqs. 3.1–3.13, pp. 71–73); Elliptical kurtosis corrections (Sec. 4, Eqs. 4.1–4.17, Prop. 5, pp. 73–77); Simulation (Sec. 5–6, Tables 1–4, pp. 77–82).

### [x] Saris, Satorra & van der Veld (2009) — Power-informed misspecification detection
- **File:** `sources/local_fit_sem/saris_2009_testing_sem_detection_misspecifications.pdf`
- **Citation:** Saris, W. E., Satorra, A., & van der Veld, W. M. (2009). Testing Structural Equation Models or Detection of Misspecifications? *Structural Equation Modeling*, 16(4), 561–582. https://doi.org/10.1080/10705510903203433
- **Type & length:** Journal article; 23 PDF pages (cover + pp. 561–582).
- **Used in:** `modification_indices()` (standard error and limits of the EPC, Eqs. 6–8; power, Eqs. 9–11; `decision`, Table 6; defaults of `delta` and `high_power`, pp. 571, 575 and 580); `modification_plot()` (index, interval of the EPC and `delta`); help pages of `resid_reference()`, `resid_qq()` and `hopper_plot()` (what a significant or non-significant result means).
- **What to find here:**
  - Demonstrates why global $\chi^2$ and fit indices (RMSEA, CFI, AGFI, SRMR) vary strongly with incidental parameters unrelated to misspecification size.
  - Derives EPC standard error $\sigma = \text{EPC}/\sqrt{\text{MI}}$, 95% CI, and noncentrality parameter / test power for a minimum substantively relevant misspecification $\delta$ (suggesting $\delta = 0.1$ for structural/error covariances, $\delta = 0.4$ for loadings, power cutoff $0.75$).
  - $2 \times 2$ decision matrix (MI significance $\times$ MI power) classifying parameters as misspecification, no misspecification, inspect EPC, or inconclusive.
- **Key sections / equations / pages:** Global fit critique (Eqs. 1–5b, Tables 1–3, pp. 562–569); EPC SE & power (Eqs. 6–11, Tables 4–5, pp. 570–573); Decision matrix (Table 6, pp. 572–575); School career illustration (Tables 8–9, pp. 575–579); Appendices A–B (p. 582).

### [x] Pavlov, Maydeu-Olivares & Shi (2020) — SRMR for exact fit in SEM
- **File:** `sources/local_fit_sem/pavlov_2020_srmr_exact_fit_sem.pdf`
- **Citation:** Pavlov, G., Maydeu-Olivares, A., & Shi, D. (2020). Using the Standardized Root Mean Squared Residual (SRMR) to Assess Exact Fit in Structural Equation Models. *Educational and Psychological Measurement* [final author version]. https://doi.org/10.1177/0013164420926231 *(Pre-typeset manuscript; volume/issue/journal pages not printed in PDF.)*
- **Type & length:** Journal article (final author version); 36 PDF pages (cover + abstract + MS pp. 1–34).
- **Used in:** `resid_cor()`, `resid_corrplot()`, `resid_qq()`, `hopper_plot()` (standardized residual covariance definitions across software, SRMR bias and exact-fit limitations).
- **What to find here:**
  - Contrasts LISREL/EQS sample SRMR ($t = p(p+1)/2$) with Mplus default `SRMSR*` (dividing by $t + p$ and standardizing by model-implied SDs), warning about saturated mean structures.
  - Explains why unbiased $\text{SRMR}_u$ cannot test exact fit (zero-inflation when population SRMR $= 0$) and evaluates Maydeu-Olivares's (2017) exact-fit $z$-test using sample SRMR across 36 simulation conditions ($N = 100\text{–}1000$, $p = 10, 30, 60$).
  - Shows accurate Type I error under normality ($p \le 30$), whereas under non-normality and $p \ge 30$ the one-term asymptotic SD $\sigma_{\text{SRMR}}$ overestimates empirical SD under ADF and underestimates it under NT.
- **Key sections / equations / pages:** LISREL/EQS vs. Mplus `SRMSR*` (Eqs. 3–6, MS pp. 5–7); $\text{SRMR}_u$ & exact-fit $z$-test (Eqs. 7–14, MS pp. 7–10); Simulation design & rejection rates (Tables 1–2, MS pp. 10–16, 30–31); MV-corrected SRMR, empirical moments & normality (Eq. 15, Table 3, Figs. 1–2, MS pp. 16–21, 32–34).

### [x] Zhang & Savalei (2023) — RMSEA and CFI following FIML and TS estimation
- **File:** `sources/local_fit_sem/zhang_2023_rmsea_cfi_fiml_ts_missing_data.pdf`
- **Citation:** Zhang, X., & Savalei, V. (2023). New Computations for RMSEA and CFI Following FIML and TS Estimation With Missing Data. *Psychological Methods*, 28(2), 263–283. https://doi.org/10.1037/met0000445 *(Published Online First January 10, 2022; © 2022 APA.)*
- **Type & length:** Journal article; 21 pages (pp. 263–283).
- **Used in:** Missing-data global vs. local fit context alongside `resid_cor()`, `resid_corrplot()`, `resid_qq()`, `hopper_plot()`, `model_info()`, `factor_scores()`, and `plausible_values()` (`lavaan` `missing = "fiml"` / `"two-stage"`).
- **What to find here:**
  - Explains why standard FIML RMSEA/CFI converge to distorted population limits depending on missingness mechanism/proportion rather than complete-data limits.
  - Defines **FIML-corrected (FIML-C)** (V1–V6, plugging EM saturated estimates into $F_c$) and **two-stage (TS)** RMSEA/CFI (TS V1–V2) with small-sample and non-normal corrections ($k, k_B, c, c_B$).
  - Recommends **TS V2** under TS estimation and **FIML-C V3** (non-normal robust) or **FIML-C V6** under FIML, noting failure cases under severe misfit ($\text{RMSEA} > .15$, $\text{CFI} < .75$) with $\ge 50\%$ strong MAR missingness.
- **Key sections / equations / pages:** Current ML & FIML AFIs (Eqs. 1–10, pp. 264–266); FIML-C variants (Eqs. 11–13, Table 1, pp. 266–267); TS variants (Eqs. 14–15, Table 2, p. 268); MC studies & `HolzingerSwineford1939` example (Tables 3–4, Figs. 1–8, pp. 268–279); Appendices A–B (derivations & `lavaan` `mimic = "Mplus"` notes, pp. 282–283).

### [x] Shi, Zhang, Liu & Jiang (2024) — Close fit in ordinal FA with multiply imputed data
- **File:** `sources/local_fit_sem/shi_2024_close_fit_ordinal_fa_multiply_imputed_data.pdf`
- **Citation:** Shi, D., Zhang, B., Liu, R., & Jiang, Z. (2024). Evaluating Close Fit in Ordinal Factor Analysis Models With Multiply Imputed Data. *Educational and Psychological Measurement*, 84(1), 171–189. https://doi.org/10.1177/00131644231158854 *(© 2023.)*
- **Type & length:** Journal article; 19 pages (pp. 171–189).
- **Used in:** `resid_cor()`, `resid_corrplot()`, `resid_qq()`, `hopper_plot()` (ordinal polychoric SRMR & missing-data strategies); conceptual link to Rubin's-rules pooling in `item_data(scores = "pv")` / `plausible_values()`.
- **What to find here:**
  - Rubin's-rules pooled point estimates and CIs for unbiased ordinal **SRMR** and bias-corrected ULS **RMSEA** across $m$ multiply imputed datasets (extending complete-data unbiased ordinal SRMR and Lai's $\hat{G}_{BC}$).
  - 144-condition MC simulation ($N = 200, 500, 1000$; 2 vs. 5 categories; MCAR/MAR; 15%–50% missingness; $m = 100$ imputations, ULS in `lavaan`): accurate recovery except upward bias and lower SRMR CI coverage under minor misfit with small $N$, binary items, and 50% missingness.
  - Longitudinal CES-D example ($N = 1,000$, 14 four-category items, 30% attrition) and note on inconsistency of sample CFI under ULS/WLSMV (p. 186).
- **Key sections / equations / pages:** Ordinal unbiased SRMR & ULS RMSEA (Eqs. 1–7, pp. 175–176); Rubin's-rules MI pooling & CIs (Eqs. 8–12, pp. 176–177); Simulation design & results (Tables 1–4, pp. 177–184); Empirical CES-D example & limitations (pp. 182, 185–186).

### [x] Fife, Brunwasser & Merkle (n.d.) — Visualizing LVMs with `flexplavaan`
- **File:** `sources/local_fit_sem/fife_nd_visualizing_latent_variable_models_flexplavaan.pdf`
- **Citation:** Fife, D. A., Brunwasser, S., & Merkle, E. C. (n.d.). *Seeing the Impossible: Visualizing Latent Variable Models with flexplavaan* [Unpublished draft manuscript]. https://github.com/dustinfife/flexplavaan *(No year or DOI printed in PDF; latest cited reference is 2021.)*
- **Type & length:** Draft manuscript (with Appendix); 35 pages (pp. 1–35).
- **Used in:** `hopper_plot()` (direct origin), `resid_cor()`, `resid_corrplot()`, `item_data()`, `item_plot()`, `factor_scores()`, `plausible_values()`.
- **What to find here:**
  - Motivates visual local-fit diagnostics beyond global fit indices (Anscombe's-quartet-style nonlinear and equivalent-model failures).
  - Introduces five `flexplavaan` diagnostics: **hopper plots** (rank-ordered residual correlations), **trail plots**, **disturbance-dependence plots (DDPs)**, **measurement plots** (EBM factor scores vs. $z$-scored indicators with implied slope vs. loess), and **structural / cross-hair plots** (using `semTools::plausibleValues()` uncertainty intervals).
  - Highlights how measurement plots detect misfit even in just-identified/equivalent models, plus multi-model "ghost line" comparisons and case-influence checks.
- **Key sections / equations / pages:** *(Unnumbered sections.)* Global fit critique & prior approaches (pp. 1–6, Figs. 1–2); Hopper plots (pp. 8–9, Fig. 5); Trail & DDP plots (pp. 8–13, Figs. 6–9); Measurement plots (pp. 13–14, Fig. 10); Structural/cross-hair plots (pp. 15–16, Fig. 11); Model comparisons (pp. 16–20, Figs. 12–17, Table 1); Applied example & influence (pp. 20–27, Figs. 18–25); Appendix `flexplavaan` usage (pp. 34–35).

### [x] Fife, Brunwasser & Merkle (2023) — Visualizing LVMs with `flexplavaan` (published version)
- **File:** `sources/local_fit_sem/fife_2023_visualizing_latent_variable_models.pdf`
- **Citation:** Fife, D. A., Brunwasser, S. M., & Merkle, E. C. (2023). Seeing the impossible: Visualizing latent variable models with flexplavaan. *Psychological Methods*, 28(6), 1456–1477. https://doi.org/10.1037/met0000468. *Published version; cite this one instead of the manuscript in the entry above.*
- **Type & length:** Journal article; 22 pages (pp. 1456–1477).
- **Used in:** `hopper_plot()` (origin of the plot), `modification_plot()` (form of the plot; its use for modification indices is not in the paper), `item_plot()`, `plausible_values()`.
- **What to find here:**
  - Same content areas as the manuscript above; page numbers here are those to cite. Hopper plots show the size of the residuals against their rank order, as an alternative to stem-and-leaf plots of the residual matrix.
  - Limits for `lavDiag`: no reference distribution, critical value or band for the hopper plot was found. The authors stress that it shows only compressed data (p. 1460).
- **Key sections / equations / pages:** hopper plots (p. 1460; Fig. 5, p. 1461); hopper plot for two models (p. 1465; Fig. 13, p. 1466); applied example (p. 1468; Fig. 20, p. 1472). *(Only the passages on hopper plots were read in this version.)*

### [x] Shi, Maydeu-Olivares & DiStefano (2018) — SRMR and model misspecification
- **File:** `sources/local_fit_sem/shi_2018_srmr_model_misspecification.pdf`
- **Citation:** Shi, D., Maydeu-Olivares, A., & DiStefano, C. (2018). The relationship between the standardized root mean square residual and model misspecification in factor analysis models. *Multivariate Behavioral Research*, 53(5), 676–694. https://doi.org/10.1080/00273171.2018.1476221. *Author manuscript (Word layout with "Insert Figure" placeholders); the journal reference and DOI are printed, but the version is not named.*
- **Type & length:** Journal article (population-level study and example); 54 PDF pages; manuscript page numbers equal PDF pages.
- **Used in:** `resid_cor()`, `hopper_plot()`, `resid_qq()`: the largest absolute standardized residual detects localized misfit that SRMR averages away.
- **What to find here:**
  - Population covariance matrices, ML in lavaan: two-factor population with ignored dimensionality, omitted cross-loadings or omitted residual correlations; loadings .4/.6/.8; p = 12 to 144.
  - With omitted residual correlations SRMR shrinks strongly with p, while the largest residual barely depends on p but falls with higher loadings (one omitted .40: .313 at λ = .4, .139 at λ = .8).
  - Reference values: close fit is largest |standardized residual| ≤ .10 and SRMR ≤ .05 × mean R²; acceptable fit is ≤ .15 and ≤ .10 × mean R². They rest on the authors' judgement of ignorable misfit (close: factor r ≥ .90, omitted parameters ≤ .10; acceptable: .80 and .20).
  - **Status of .10/.15:** they are population values for the standardized residual covariance of Eq. 2, not sample cut-offs. The authors say not to compare sample values with them unless N is very large, and to use CIs or close-fit tests with multiplicity control (pp. 30–31).
- **Key sections / equations / pages:** definition of ignorable misfit (pp. 7–9); SRMR theory (Eqs. 1–7, pp. 10–12); design (pp. 12–15); results (pp. 15–22; .10 supported on p. 20 for cross-loadings and p. 22 for residual correlations); SPSI-R example, N = 601, 52 items (pp. 23–25); .10 criteria (p. 28) and .15 (p. 29), also in the Abstract (p. 2); caveats (pp. 30–31); App. 1, SRMR bias (pp. 32–33); App. 2, check of the close-fit values only (pp. 34–36); Table 1, SRMR reference values (p. 44); Tables 2–3 (pp. 45–46); Figures 1–8 (pp. 47–54, plots not inspected).

### [x] Kline (2024) — Evaluating local fit (residuals) in large SEMs
- **File:** `sources/local_fit_sem/kline_2024_local_fit_large_sem.pdf`
- **Citation:** Kline, R. B. (2024). How to evaluate local fit (residuals) in large structural equation models. *International Journal of Psychology*, 59(6), 1293–1306. https://doi.org/10.1002/ijop.13252. *Publisher's version of record (Wiley, open access, CC BY-NC-ND).*
- **Type & length:** Journal tutorial; 14 PDF pages (pp. 1293–1306).
- **Used in:** `resid_cor()` (correlation residuals and their z-tests) and `hopper_plot()` (the `cutoff = .10` line; a simultaneous alternative to element-wise screening). Only background for `resid_qq()` and `resid_reference()`, and no direct link to `item_plot()`.
- **What to find here:**
  - Methods:
    - Global fit plus local fit reporting.
    - For large models, correct residual p-values by Bonferroni (BF) or Benjamini–Hochberg (BH).
    - Flag pairs that are both significant and have |correlation residual| > .10 (or a field-specific value), then tally them and judge qualitatively.
  - Example: CES-D, 20 ordinal items, N = 2814, four-factor categorical CFA (DWLS, lavaan).
    - χ²_S(164) = 1329.946, p < .001; CFI = .961, RMSEA = .050, SRMR = .053.
    - 190 residuals, 11 with |r| > .10, maximum .244.
    - Significant at .05: 84 uncorrected, 66 BH, 35 BF. All 11 large residuals are significant under BF.
  - Reporting devices: residual-by-p scatterplot, histograms of all and of significant residuals, and a table of the 25 pairs with the smallest p-values.
  - Limits:
    - There is no automatic reject rule, and residuals have no certain link to the type or severity of misspecification.
    - The paper is a tutorial with one example. It has no simulation study of the screening rule.
- **Key sections / equations / pages:**
  - Table 1 (assessment steps), p. 1295.
  - Residual types and the .10 rule, pp. 1296–1297.
  - "How to deal with the residuals for large models", pp. 1297–1299; Table 2, p. 1298.
  - Example, pp. 1298–1303: Tables 4–5, p. 1300; Figures 1–2, p. 1301; Table 6, p. 1302.
  - Appendix A, pp. 1304–1306; Eqs. A1–A2 (RMSEA, CFI), p. 1306.
  - Data S1 (also https://osf.io/8vbm5/, p. 1299) was not read.

### [x] McNeish (2025) — Less heuristic approximate local fit
- **File:** `sources/local_fit_sem/mcneish_2025_approximate_local_fit.pdf`
- **Citation:** McNeish, D. (2025). Less heuristic approximate local fit evaluation in structural equation models. *Structural Equation Modeling*, 32(4), 590–605. https://doi.org/10.1080/10705511.2025.2473342. *The PDF is an author manuscript, apparently a pre-acceptance preprint (file dated September 2024; the text says "should this paper be accepted"); it prints no journal data or DOI.*
- **Type & length:** Methodological article (manuscript); 37 PDF pages (title page plus MS pp. 1–36).
- **Used in:** `resid_cor()`, `resid_qq()`, `hopper_plot()`: argues against one fixed |residual correlation| threshold such as .10 for all pairs.
- **What to find here:**
  - The fixed ±.10 rule ignores bounds, skew and positive-definiteness restrictions. The proposal locates each model-implied correlation as a percentile of an Opdyke distribution centred (median) on the observed correlation, via polar angles.
  - Holzinger–Swineford example (6 items, 2 factors, N = 301): the ±.10 interval covers 25% to 53% of the distribution depending on the pair; Spearman correlation with the raw residuals is .98 for the percentiles and .65 for the z statistics.
  - Tentative guide: 40th–60th percentile roughly matches ±.10 when restrictions are minimal; explicitly not a test or firm cut-off.
  - Limits: the distribution does not depend on N, so it is not a sampling distribution; continuous data only (polychorics untested); no simulation study of performance; software is the `opdyke` R package (GitHub at time of writing).
- **Key sections / equations / pages (MS p. = PDF page − 1):** exact local fit (§3.1, Eq. 3, pp. 7–8); ±.10 sources (§3.2, p. 8); hyperspherical decomposition (§5, Eqs. 4–5, pp. 11–12); polar-angle density (Eq. 6, p. 12); Opdyke distribution (§5.4, Eqs. 7–13, pp. 14–15); use for local fit (§6, p. 18); example (§6.2, Eqs. 17–19, pp. 20–22); interpretation (§6.3, pp. 23–24); Discussion (pp. 24–27); Tables 1–2 (pp. 32–33); Figures 1–3 (pp. 34–36).

### [x] McNeish & Wolf (2023) — Dynamic fit index cutoffs for CFA models
- **File:** `sources/local_fit_sem/mcneish_2023_dynamic_fit_index_cutoffs.pdf`
- **Citation:** McNeish, D., & Wolf, M. G. (2023). Dynamic fit index cutoffs for confirmatory factor analysis models. *Psychological Methods*, 28(1), 61–88. https://doi.org/10.1037/met0000425. *Published version.*
- **Type & length:** Journal article (simulation-based method with a Shiny app); 28 PDF pages (pp. 61–88).
- **Used in:** `resid_reference()`, `hopper_plot()` (related work: reference values simulated for the model at hand instead of one fixed cut-off, but for global indices, not for residuals).
- **What to find here:**
  - Algorithm: add a path of known size to the standardized estimates, generate 500 multivariate normal data sets, refit the empirical model to each, and take the 5th percentile of SRMR and RMSEA (95th of CFI) as the cut-off. The step is repeated with the empirical model as the true model, and a cut-off is reported only if the false positive and false negative rates are both at most 5% (or, failing that, 10%).
  - Several levels of misspecification give a set of cut-offs. In one-factor models the added misspecification is one or more residual correlations of .30.
  - Residual matrix as a follow-up: in a 7-item example one residual correlation of .19 (items 6 and 7) locates the misfit.
  - Limits for `lavDiag`: covers SRMR, RMSEA and CFI only; the reference is a misspecified model, not a null distribution of residuals; the model is refitted to every data set.
- **Key sections / equations / pages:** algorithm Steps 1–5 (p. 68); simulated example (pp. 69–74; Tables 4–6, pp. 72–73); fit indices as a continuum and the residual matrix (pp. 74–75); levels of misspecification (pp. 76–77, Table 9); one-factor models (pp. 79–82; Table 12, p. 82); model modification with the residual matrix (pp. 82–83); comparison with equivalence testing (p. 84). *(Read selectively, not in full.)*

### [x] Kyriazos & Poga (2026) — Beyond fit indices: multi-criterion appraisal of reflective CFA/SEM models
- **File:** `sources/local_fit_sem/kyriazos_2026_beyond_fit_indices.pdf`
- **Citation:** Kyriazos, T. A., & Poga, M. L. (2026). Beyond fit indices: A standards-informed multi-criterion appraisal framework for reflective measurement models in CFA and SEM. *Measurement: Interdisciplinary Research and Perspectives*. Advance online publication. https://doi.org/10.1080/15366367.2026.2768924. *Publisher's online version of record (Taylor & Francis, published 15 Dec 2026; no volume or issue).*
- **Type & length:** Conceptual and methodological article with a worked illustration; 21 PDF pages (cover sheet, then printed pp. 1–20).
- **Used in:** Background only, for `resid_cor()` and `hopper_plot()` (local misfit can hide behind acceptable global fit). No direct link to `resid_reference()`, `resid_qq()` or `item_plot()`.
- **What to find here:**
  - Methods:
    - Three phases: standards appraisal before modelling, internal-structure appraisal, and integration into a validity argument.
    - Four internal-structure criteria: BIC weights, posterior predictive model checking (PPMC), cross-validation of held-out correlations, and parameter stability across specifications.
    - The CV loss is the Euclidean norm of the off-diagonal held-out correlation residuals (p. 7).
  - Example: HolzingerSwineford1939, N = 301, nine indicators, MLR in lavaan 0.7-2, Bayesian fits in blavaan 0.5-10, five candidate models (Table 4, p. 12).
    - Cross-loading and x7~~x8 models: BIC weights .609 and .391, PPP = .016 for both, CV loss .860 and .859.
    - Three-factor model: ΔBIC 27.22, PPP < .001, CV loss .929.
    - No candidate is judged sufficient for score interpretation (p. 14).
  - Residuals: PPMC discrepancy functions can target individual residual correlations (p. 10). The example does not do this; it uses the default likelihood-ratio discrepancy.
  - Limits (pp. 15–16): no simulation study of error rates or operating characteristics; no automated decision rule; the implementation assumes continuous indicators and ML. Supplementary Appendix A (code, fold results, Table A2) is not in the PDF and was not read.
- **Key sections / equations / pages (printed pages; PDF page = printed + 1):** research questions (p. 2); Tables 1–2 (p. 6); BIC, PPMC and cross-validation (pp. 5–8); formal notation, unnumbered equations (pp. 8–9); Table 3 (p. 11); Table 4 (p. 12); appraisal record (p. 14); limitations (pp. 15–16). Headings are unnumbered, although the text cites "Section 4.1" and similar.

### [x] Black (2026) — Item design, local dependence and underdetermination in measurement-model validation
- **File:** `sources/local_fit_sem/black_2026_when_fit_is_not_enough.pdf`
- **Citation:** Black, R. A. (2026). When fit is not enough: Item design, local dependence, and underdetermination in measurement-model validation. *Measurement: Interdisciplinary Research and Perspectives*. Advance online publication. https://doi.org/10.1080/15366367.2026.2705323. *Publisher's online version of record (Taylor & Francis, published 30 Jul 2026; no volume or issue).*
- **Type & length:** Methodological article (workflow, toy derivation, public-data demonstrations, simulation); 19 PDF pages (cover sheet, then printed pp. 1–18).
- **Used in:** Background for interpreting large residual correlations flagged by `resid_cor()` or `hopper_plot()`: item wording and design can produce local dependence. No direct link to `resid_reference()`, `resid_qq()` or `item_plot()`.
- **What to find here:**
  - Methods:
    - An "item-design baseline": an item-pair matrix built before fitting from text similarity, design codes or blind ratings, used to predict item associations.
    - Residual covariance sets are chosen from design thresholds, not from modification indices (pp. 7–8).
    - A toy example shows that a two-factor model and a general factor plus same-domain dependence imply the same off-diagonal covariances (pp. 6–7).
  - DASS-42, N = 39,775, WLSMV in lavaan:
    - Text plus design features (no subscale): apparent R² = .432, leave-one-item-out R² = .372; with subscale membership, .622 and .573 (Table 4, p. 8).
    - Three-factor model: CFI = .943, RMSEA = .066, SRMR = .041. Adding 44 planned residual covariances gives .958, .059, .037 (Tables 5–6, p. 10).
  - Simulation (p. 13): general factor plus content local dependence gave a "domain-positive" rate of 1.000, the same as true domains. A pure general factor gave 0.000.
  - Limits (pp. 15–16): opportunistic public data; no blind human ratings; planned residual models can become parameter-heavy. Leave-domain-pair-out prediction was poor in some regions, e.g. Depression–Depression R² = −4.038 (p. 8). The supplement was not read.
- **Key sections / equations / pages (printed pages; PDF page = printed + 1):** workflow and four evidence layers (pp. 2–4; Tables 1–2, p. 4); equivalence demonstration (pp. 6–7; Table 3, p. 7); Table 4 (p. 8); Figs. 2–3 (p. 9); Tables 5–6 (p. 10); Fig. 4 and bifactor diagnostics (p. 11); Table 7 (p. 12); Table 8 (p. 13); reporting checklist, Table 9 (p. 15). No numbered equations.

### [x] Thoemmes, Rosseel & Textor (2018) — Local fit evaluation of SEMs using graphical criteria
- **File:** `sources/local_fit_sem/thoemmes_2018_local_fit_graphical_criteria.pdf`
- **Citation:** Thoemmes, F., Rosseel, Y., & Textor, J. (2018). Local fit evaluation of structural equation models using graphical criteria. *Psychological Methods*, 23(1), 27–41. https://doi.org/10.1037/met0000147. *PDF is an accepted manuscript ("This article is in press… not the copy of record", copyright 2017 APA), so page numbers below are MS pages, not journal pages.*
- **Type & length:** Journal article (tutorial with software); 28 PDF pages (text MS pp. 1–16, references pp. 16–17, R code appendix pp. 18–28).
- **Used in:** `resid_cor()`, `hopper_plot()` (inspecting local rather than only global misfit) and `item_plot()` (precedent for using a flexible regression to separate nonlinearity from structural misfit).
- **What to find here:**
  - Two kinds of local tests read off the model graph: conditional independencies (d-separation) and vanishing tetrads (t-separation). They can be tested by significance, CI or close-fit test (e.g. against .05), even before fitting or when the model does not converge. Software is the R package `dagitty`.
  - Path-model example (N = 1000): χ²(4) = 311.2, CFI = .821, RMSEA = .277, SRMR = .129. Local tests isolate r(M2,M3 | X) = .46 and r(X,Y | M1,M2,M3) = .33, while the other two partial correlations are .02.
  - Latent example: χ²(8) = 263, CFI = .892, RMSEA = .179, but SRMR = .049; 27 implied tetrads, 12 violated after Holm correction. A nonlinear example shows the linear partial correlation of –.32 dropping to –.02 with LOESS.
  - Limits: simplified single-dataset illustrations, not a simulation comparison; tetrad counts grow quickly and need multiplicity control; t-separation applies only to linear models without cycles.
- **Key sections / equations / pages:** d-separation (MS pp. 3–5, Table 1, Fig. 1); trek separation and tetrads (pp. 5–6, Fig. 2, Eq. 3); effect sizes and close-fit tests (pp. 6–7); software (p. 8); examples (pp. 8–13, Figs. 3–7; comparison with modification indices and standardized residuals pp. 9–11, 13); single-implication models, RMSEA-P and local RMSEA (pp. 13–15, Fig. 8, Table 2); multiplicity and summary (pp. 15–16).

### [x] Meyer (2025) — Unsystematic dispersion of misfit in SEM (dissertation)
- **File:** `sources/local_fit_sem/meyer_2025_dispersion_misfit_sem.pdf`
- **Citation:** Meyer, C. T. (2025). *Characterizing unsystematic dispersion of misfit in structural equation models* [Doctoral dissertation, University of Maryland, College Park]. https://doi.org/10.13016/zzdm-gbc5. *PDF is the dissertation itself; its title page says "Anticipated 2025"..*
- **Type & length:** Doctoral dissertation; 120 PDF pages (printed pp. 1–110 = PDF pp. 11–120).
- **Used in:** `resid_cor()`, `hopper_plot()`, `resid_reference()` (background on what size of local misfit to tolerate when the model is only approximately correct; it does not treat residual reference distributions directly).
- **What to find here:**
  - "Evenly dispersed misfit": the misfit proportion χ²_diff/χ² for releasing a constraints in a model with df degrees of freedom is asymptotically Beta(a/2, (df − a)/2), independent of global χ²; exceeding the 1 − α quantile signals concentrated misfit. Under unevenly dispersed approximation error it follows a doubly noncentral beta.
  - Example with df = 100 and 100 effective tests under evenly dispersed error (RMSEA .05): Bonferroni-type correction of exact-fit MI tests gives familywise error .752 (N = 401) and .990 (N = 801); the proportion test (threshold .115) keeps it at .05 under the assumed dependence.
  - Simulations (CFA, latent path, repeated-measures CFA; df = 25, 86, 133; N = 101–1601; RMSEA 0–.10): mostly converged by N = 201; largest relative bias 38% at N = 101 and 17% from N = 401.
  - Limits: assumes sampling and approximation error behave alike; often underpowered with small N and small RMSEA; only continuous normal data, linear models and NT-ML.
- **Key sections / equations / pages:** equations are unnumbered. Abstract (front matter); purpose (Ch. 1, pp. 1–4); exact and approximate fit (Ch. 2, pp. 5–10); theory (Ch. 3, pp. 23–29); test and applications incl. the MI example (pp. 30–36); simulation design (Ch. 4, pp. 37–53); false-positive results (pp. 53–57, Table 1 p. 61, Figs. 4–6); power (from p. 62, Figs. 7–12, Table 2 p. 73); discussion, comparison with local RMSEA and McNeish's Opdyke intervals, omnibus ideas, conclusion (Ch. 5, pp. 74–88); Appendices A–D pp. 89–99.
- **Read coverage:** read abstract, contents, Ch. 1 (pp. 1–4), Ch. 2 (pp. 5–10 only), Ch. 3, Ch. 4 design and false-positive results (to about p. 57), Ch. 5 (pp. 75–88, plus the start of p. 74). The power results (pp. 62–73) were only skimmed as filtered lines. **Not read:** Ch. 2 pp. 11–22, Appendices A–D, references.

### [x] Smith & Cribbie (2013) — Multiplicity control in SEM with parameter dependencies
- **File:** `sources/local_fit_sem/smith_2013_multiplicity_control_sem.pdf`
- **Citation:** Smith, C. E., & Cribbie, R. A. (2013). Multiplicity control in structural equation modeling: Incorporating parameter dependencies. *Structural Equation Modeling*, 20(1), 79–85. https://doi.org/10.1080/10705511.2013.742385. *PDF is the published version (Taylor & Francis, with a cover page).*
- **Type & length:** Journal article (Monte Carlo study); 8 PDF pages (cover + pp. 79–85).
- **Used in:** `hopper_plot()`, `resid_cor()`, `resid_qq()`, `modification_indices()` (background for flagging many dependent tests; the paper itself studies tests of free parameters, not residuals or modification indices).
- **What to find here:**
  - Two Bonferroni adjustments using the mean absolute correlation |r̄_j| of parameter j with the other parameters: AB1: α_FW / [k − (k−1)·√|r̄_j|]; AB2: α_FW / k^(1 − √|r̄_j|).
  - Simulation: structural parameters in two latent models (k = 15 and 29; 237 and 565 df), N = 100 and 400, 1,000 replications; results discussed for Model B only.
  - Familywise error exceeded .25 without control and was about .01 with Bonferroni; AB1 gave .02–.03, AB2 only slightly above Bonferroni. At N = 100 and latent r = .35, per-parameter power exceeded Bonferroni by 11% (AB1) and 28% (AB2); at N = 400 gains were 2–5% and 5–15%.
  - Limits: heuristic corrections with no proof of familywise control, tested only on structural paths; error stayed below the nominal .05.
- **Key sections / equations / pages:** AB1 and AB2 formulas (unnumbered, p. 81, checked on the page image); Method (pp. 81–82, Figs. 1–2); Results (pp. 82–84, Figs. 3–4); Discussion incl. remark on Holm and on other parts of the model (pp. 84–85).

---

## D2. Local dependence and residuals in IRT

Folder: `sources/local_dependence_irt/`

### [x] Chen & Thissen (1997) — Local dependence indexes for item pairs in IRT
- **File:** `sources/local_dependence_irt/chen_1997_local_dependence_indexes_irt.pdf`
- **Citation:** Chen, W.-H., & Thissen, D. (1997). Local Dependence Indexes for Item Pairs Using Item Response Theory. *Journal of Educational and Behavioral Statistics*, 22(3), 265–289.
- **Type & length:** Journal article; 25 pages (pp. 265–289).
- **Used in:** Local item dependence (LID) diagnostics and comparison with pairwise residual correlations (`resid_cor()`, `resid_corrplot()`, `hopper_plot()`).
- **What to find here:**
  - Four pairwise LD indexes from observed vs. expected $2 \times 2$ item-pair tables ($X^2$, $G^2$, $\phi_{\text{diff}}$, $\tau_{\text{diff}}$) plus signed $X^2$/$G^2$, compared against Yen's residual correlation $Q_3$ under underlying LD (ULD, multidimensionality) and surface LD (SLD, response copying).
  - Shows $X^2$/$G^2$ behave close to $\chi^2(1)$ under local independence; shows Fisher-$z$ normal approximation for $Q_3$ is poor and $|Q_3| > 0.2$ is conservative/low-power for long tests, while with empirical null cutpoints $Q_3$ outperforms $G^2$ for ULD.
- **Key sections / equations / pages:** Yen's $Q_3$ (Eqs. 3–4, p. 267); LD indexes (Eqs. 5–12, Table 2, pp. 267–271); ULD & SLD models (Eqs. 13–14, pp. 271–273); Type I error & power simulations (Tables 5–16, Figs. 1–3, pp. 273–287).

### [x] Yen (1984) — Local item dependence, Q2 and Q3
- **File:** `sources/local_dependence_irt/yen_1984_local_item_dependence.pdf`
- **Citation:** Yen, W. M. (1984). Effects of local item dependence on the fit and equating performance of the three-parameter logistic model. *Applied Psychological Measurement*, 8(2), 125–145. https://doi.org/10.1177/014662168400800201. *Scan of the published article with a text layer, from the University of Minnesota Digital Conservancy (http://purl.umn.edu/93227).*
- **Type & length:** Journal article (simulated and real data); 21 PDF pages (pp. 125–145).
- **Used in:** `resid_cor()`, `hopper_plot()`, `resid_reference()` (original source of Q3, the correlation of item residuals; its theoretical null distribution did not hold).
- **What to find here:**
  - Defines Q3 as the correlation over examinees of the residuals d_ik = u_ik − P̂_i(θ̂_k) (Eqs. 7–8, p. 127), alongside the cell-based Q2 and signed Q2. Proposes Fisher's z of Q3 with variance 1/(N − 3) as a possible null distribution (p. 127).
  - Unidimensional simulation (N = 1,000; 20 and 40 items): mean Q3 was −.05 and −.02, and normality of z with that variance was rejected (p < .001) in both; the correlations were more negative than expected (p. 132). The z transforms also departed from the null in all real data sets (p. 134).
  - Two-dimensional simulations and Grade 3 and 6 mathematics tests: dependence is positive within content sets and negative between them when the estimated trait mixes several traits (pp. 133–134, 141–142). Q3 and signed Q2 behave very similarly (r = .70–.94 simulated, .78–.93 real).
  - High Q3 occurred only for item pairs with similar parameters, but similarity was not sufficient (pp. 136–138, 142). Equating showed substantial unsystematic error, and systematic error only for quite different dimensions (pp. 138, 143–144).
  - Limits: 3PL with LOGIST estimates and dichotomous items. No .2 cut-off was found in the text.
- **Key sections / equations / pages:** Method, fit measures Q1, Q2, Q3 (pp. 125–127; Eqs. 3–6, p. 126; Eqs. 7–8, p. 127); two-dimensional model (Eq. 9, p. 128); simulation results (pp. 132–134; Table 5, p. 133); real data (pp. 134–138; Tables 6–7, pp. 135–136; Figs. 1–2, pp. 137–138); Tables 8–11 (pp. 139–141); Discussion (pp. 139–144).

### [x] Christensen, Makransky & Horton (2017) — Critical values for Yen's Q3
- **File:** `sources/local_dependence_irt/christensen_2017_critical_values_yen_q3.pdf`
- **Citation:** Christensen, K. B., Makransky, G., & Horton, M. (2017). Critical values for Yen's Q3: Identification of local dependence in the Rasch model using residual correlations. *Applied Psychological Measurement*, 41(3), 178–194. https://doi.org/10.1177/0146621616677520. *Accepted Version (White Rose Research Online), not the publisher's layout.*
- **Type & length:** Journal article (Monte Carlo study and empirical example); 37 PDF pages including a cover sheet; no printed page numbers seen.
- **Used in:** `resid_reference()`, `resid_cor()`, `hopper_plot()`: precedent for a parametric-bootstrap reference for the largest residual correlation instead of a fixed cut-off.
- **What to find here:**
  - Simulated: Rasch data without local dependence, dichotomous or 4-category items, I = 10/15/20, N = 200 to 1000 in steps of 50, θ ~ N(μ, 1) with μ = 0 or 2; 204 setups with 10,000 data sets each. Each data set: pairwise conditional item estimation, WML person estimates, raw residuals, Pearson correlations, maximum.
  - Statistics: Q3,max and Q3,* = Q3,max minus the mean Q3. Null percentiles depend on N, I and categories; Q3,* is more stable. The authors suggest that Q3,* > 0.2 indicates local dependence within the parameter ranges tested.
  - Empirical bootstrap (9 items, 566 children): Q3,max 95th/99th percentiles 0.19/0.24, observed 0.34; Q3,* critical values 0.26 (5%) and 0.31 (1%), observed 0.46. Pair-wise percentiles are for a priori pairs only.
  - Beyond the maximum, one sentence, not studied: the bootstrap could be extended to "looking at the empirical distribution of largest and the second largest Q3 value" (PDF p. 17).
  - Limits: Rasch models with their own person estimates, not factor models or lavaan factor scores; no power study.
- **Key sections / equations / pages (PDF pages):** Q3 (Eqs. 2–3, p. 6); Q3,max (Eq. 4, p. 7); mean and Q3,* (Eqs. 5–6, p. 9); simulation design (Eqs. 7–10, pp. 10–11); simulation results (pp. 11–13); empirical bootstrap (pp. 13–17); Discussion and Recommendations (pp. 18–20); Figures 1–7 (pp. 28–34); Tables 1–3 (pp. 35–37). Plotted values in Figures 1–6 were not read.

### [x] Debelak & Koller (2020) — Quasi-exact Q3 tests of local independence in the Rasch model
- **File:** `sources/local_dependence_irt/debelak_2020_local_independence_q3_tests.pdf`
- **Citation:** Debelak, R., & Koller, I. (2020). Testing the local independence assumption of the Rasch model with Q3-based nonparametric model tests. *Applied Psychological Measurement*, 44(2), 103–117. https://doi.org/10.1177/0146621619835501. *Publisher's typeset version (SAGE, © The Author(s) 2019).*
- **Type & length:** Journal article (method and simulation); 15 PDF pages (pp. 103–117).
- **Used in:** `resid_qq()` (precedent for a Q–Q plot over all item pairs), `resid_cor()`, `hopper_plot()`, `resid_reference()` (simulation-based reference for pairwise residual correlations).
- **What to find here:**
  - Two quasi-exact tests, Q3h (high) and Q3l (low). Data matrices with the observed row and column sums are sampled by MCMC (Verhelst, 2008; `eRm`), response probabilities are averaged over the samples, and Q3 is the residual correlation. No item or person parameters are estimated.
  - Simulations: 1,000 replications, N = 100–1,000, 10–40 items, 500 sampled matrices (burn-in 3,200, step 16). Type I error was at or below nominal. Q3h had the highest power for response dependence (d = 0.3, 0.5); Q3l and Q3h were the most powerful under testlet effects (variance 0.5, 0.75). The parametric bootstrap of Christensen et al. (2017) was conservative. Detailed rates are only in the Online Appendix, which is not in the PDF.
  - **Q–Q plot, Figure 1 (p. 112, text pp. 111–112):** sample quantiles of the Q3l p-values for all item pairs against the uniform distribution, for two simulated data sets (N = 500, 20 items): no violation (left) and testlet effect with variance 0.75 (right). It shows a solid red reference line and two dashed red band lines. Software: R package `car` (Fox & Weisberg, 2011); the circle matrices above use `corrplot`. The number of p-values is not stated and the points are too dense to count. **The band's type and level are not stated anywhere in the paper.**
  - **Figure 2 (p. 113):** the same display for Q3h p-values in the ZAREKI-R data (n = 221, 5 items). The page image shows about 25 points, which matches all 25 cells of the 5 × 5 matrix (each pair twice, plus 5 diagonal cells as zeros) rather than the 10 distinct pairs. This is inferred from the figure; the paper does not say it. Holm-corrected p = .002 for items 1–2 and < .001 for items 3–4.
  - Limits: dichotomous Rasch model only and no missing data (p. 114). The authors advise testing pairs chosen in advance rather than all pairs at once, and suggest the Q–Q plot as a graphical check for multidimensionality (p. 114).
- **Key sections / equations / pages:** X², G² and Q3 (pp. 104–105); quasi-exact framework, T1 statistics, Q3h/Q3l (pp. 105–107); simulation settings (p. 108); Studies I–III (pp. 108–111; Eq. 1, the Rasch model, and Eq. 2, response dependence, p. 109); Figs. 1–2 (pp. 112–113); Discussion (p. 114); Software (p. 115).

### [x] Nason & DeMars (2025) — Is .2 an appropriate cut-off for Yen's Q3?
- **File:** `sources/local_dependence_irt/nason_2025_yen_q3_cutoff.pdf`
- **Citation:** Nason, K., & DeMars, C. (2025). Another look at Yen's Q3: Is .2 an appropriate cut-off? *Journal of Educational Measurement*, 62(2), 345–359. https://doi.org/10.1111/jedm.12432. *Publisher's version of record (Wiley), open access, CC BY-NC-ND.*
- **Type & length:** Journal article (simulation); 15 PDF pages (pp. 345–359).
- **Used in:** `resid_cor()`, `hopper_plot()`, `resid_reference()` (argument against fixed cut-offs for residual correlations; practical size is a separate question from significance).
- **What to find here:**
  - Design: testlet IRT model, 48 dichotomous items (24 in testlets), N = 5,000, 200 replications, testlet SD 0, .7, .9, 1.1, testlet length 2, 3, 4, 6, 8; common discrimination 1.7; unidimensional model fitted with `mirt` (MML, EAP).
  - Within-testlet mean Q3 was below .2 at SD = .7, near or just above .2 at SD = .9 and above .2 at SD = 1.1 (Fig. 1, p. 350), yet estimates were already biased at SD = .7.
  - Model-based reliability is overestimated: for three testlets of 8 items, .937 vs. empirical .893 at SD = .7 and .933 vs. .844 at SD = 1.1; for 12 pairs at SD = 1.1, .932 vs. .924 (Table 1, p. 351). Discriminations of testlet items are underestimated.
  - No new threshold is proposed (a value below .2 "may be more appropriate"). Recommendation: avoid binary decisions and compare the unidimensional and testlet models (pp. 356–357). Limits: one discrimination value, one test length, testlets known in advance (p. 357).
- **Key sections / equations / pages:** Testlet model (Eq. 1, p. 346); Q3 and the history of .2 (p. 347); Simulation design (pp. 347–348); Analysis (p. 349); Results (pp. 349–355; Fig. 1, p. 350; Table 1, p. 351; Figs. 2–4, pp. 352, 353, 355); Discussion (pp. 354–357).

### [x] Chen, de la Torre & Zhang (2013) — Largest residual correlation as an absolute fit test in CDMs
- **File:** `sources/local_dependence_irt/chen_2013_fit_evaluation_cognitive_diagnosis.pdf`
- **Citation:** Chen, J., de la Torre, J., & Zhang, Z. (2013). Relative and absolute fit evaluation in cognitive diagnosis modeling. *Journal of Educational Measurement*, 50(2), 123–140. https://doi.org/10.1111/j.1745-3984.2012.00185.x. *Published version (JSTOR copy with a cover page).*
- **Type & length:** Journal article (simulation study, empirical example); 19 PDF pages (cover + pp. 123–140).
- **Used in:** `resid_reference()`, `hopper_plot()`: precedent for testing the largest residual correlation with a Bonferroni critical value, and an example of how conservative that is.
- **What to find here:**
  - Residual $|Z(\text{observed } r) - Z(\text{predicted } r)|$ for each item pair, with predicted responses generated from the fitted model and SE $= [N-3]^{-1/2}$, which does not account for parameter estimation. The maximum z is compared with the critical value for $\alpha^* = 2\alpha/\{J(J-1)\}$. Log-odds ratios are treated the same way.
  - Simulation (15 or 30 items, N = 500 or 1,000, 500 replications, α = .05): rejection rates of the true model were at most .01, so the test is conservative. Most misspecified models were rejected in at least 91% of replications; the exceptions include over-specified Q-matrices and two conditions with .71–.83.
  - Limits: cognitive diagnosis models for binary items; only the maximum, no ordered values, plot or band.
- **Key sections / equations / pages:** fit statistics and SEs (Eqs. 5–10, pp. 126–127); maximum z and Bonferroni correction (p. 128); design (pp. 128–129); absolute fit results (Table 8, pp. 133–134); discussion (p. 137). *(Read selectively, not in full.)*

### [x] Maydeu-Olivares & Joe (2006) — Limited-information tests M_r for tables and subtables
- **File:** `sources/local_dependence_irt/maydeu_olivares_2006_limited_information_gof_testing.pdf`
- **Citation:** Maydeu-Olivares, A., & Joe, H. (2006). Limited information goodness-of-fit testing in multidimensional contingency tables. *Psychometrika*, 71(4), 713–732. https://doi.org/10.1007/s11336-005-1295-9
- **Type & length:** Theoretical article with small simulations and two examples; 21 PDF pages (pp. 713–732 and a copyright page).
- **Used in:** `item_fit()`: a test of item pairs that is valid with limited-information estimates; it cannot test a single item.
- **What to find here:**
  - M_r: N times a quadratic form of the residuals of the margins up to order r, projected off the derivatives of the parameters; df = number of moments s(r) − q (Eqs. 3.1–3.2, p. 718).
  - Valid for any root-N consistent, asymptotically normal estimator, also from marginal tables, Muthén's estimators included (p. 717). The model must be identified from the margins (pp. 718, 728).
  - Subtables: M_r of a subset has df = cells − 1 − its parameters. A single item is not identified (p. 724). A pair has 2 df with 3 and 14 with 5 categories. Pearson's X² on subtables is not chi-square (p. 723).
  - Level at .05 (graded logistic model, 5 or 10 items, 3 or 5 categories, N = 300–3,000, 1,000 replications): M2 .039–.064 with ML; X² .37–.48 for 10 items with 5 categories (Table 1, p. 720). Composite likelihood estimator: .036–.056 (Table 2, p. 721).
  - Power against a common-slope model, 5 items with 3 categories: M2 .31, .29, .09, .26 and X² .12, .13, .05, .09 (Table 3, p. 722).
  - Source of misfit: standardized margin residuals and M_2 of pairs, with Bonferroni in one example (pp. 722–726). In Tables 4 and 7 some marks of significance do not agree with the critical values.
- **Key sections / equations / pages:** M_r (pp. 718–719); subtables (pp. 722–723, Eq. 3.8); examples (pp. 724–726); limits (p. 728); note on simulating the latent variable (pp. 730–731).

### [x] Liu & Maydeu-Olivares (2013) — Local dependence diagnostics for binary IRT
- **File:** `sources/local_dependence_irt/liu_2013_local_dependence_diagnostics_irt.pdf`
- **Citation:** Liu, Y., & Maydeu-Olivares, A. (2013). Local dependence diagnostics in IRT modeling of binary data. *Educational and Psychological Measurement*, 73(2), 254–274. https://doi.org/10.1177/0013164412453841. *Published version (SAGE layout, © 2012).*
- **Type & length:** Journal article (theory, simulation, example); 21 PDF pages, pp. 254–274.
- **Used in:** `resid_cor()`, `hopper_plot()`: standardized bivariate residuals need an SE that accounts for parameter estimation; contrast with Q3.
- **What to find here:**
  - Compares Chen–Thissen X², standardized bivariate residual z, two score tests, M3 on triplets, trivariate X², and a new sum-score statistic R2; fitted model is always the 2PL with ML.
  - Null case (10 items, N = 300 and 1,000, 1,000 replications): z and M3 keep Type I error even at N = 300; bivariate X² under-rejects and trivariate X² over-rejects.
  - Power (N = 1,000, α = .05): z .96–.99 for the dependent pairs under the bifactor alternative and about .80 for between-factor pairs (1,2) and (3,4) under the two-factor alternative; M3 and R2 are weak.
  - Limits: binary items, two forms of local dependence only; expected information is impractical for long tests (the authors give about 30 items).
- **Key sections / equations / pages:** Q3 (Eq. 4, p. 256); X² (Eq. 5, p. 257); score tests (Eqs. 7–11, pp. 257–258); residual asymptotics (Eqs. 12–14, p. 259); standardized bivariate residual (Eq. 15, p. 260); Mk, M2 (Eqs. 16–18, pp. 260–261); M3 (Eqs. 20–23, pp. 261–262); R2 (Eq. 24, pp. 262–263); Tables 1–4 (pp. 265–268); LSAT-7 example (Tables 5–8, pp. 268–270); App. B, expected vs. observed information (pp. 272–273).

### [x] Liu & Maydeu-Olivares (2014) — Which item pairs misfit
- **File:** `sources/local_dependence_irt/liu_2014_identifying_source_of_misfit_irt.pdf`
- **Citation:** Liu, Y., & Maydeu-Olivares, A. (2014). Identifying the source of misfit in item response theory models. *Multivariate Behavioral Research*, 49(4), 354–371. https://doi.org/10.1080/00273171.2014.910744
- **Type & length:** Methodological article with simulations and two data examples; 19 PDF pages (cover, then pp. 354–371). The supplement with code is not in the PDF.
- **Used in:** `resid_cor()`, `hopper_plot()` and `modification_indices()`: standardized residuals of item pairs and what they detect; `item_fit()`: pair statistics are weak or untested for a wrong curve or a non-normal factor.
- **What to find here:**
  - Statistics on the bivariate table: M_ij (Eq. 7), R_ij with the pseudoinverse of the residual covariance (Eq. 8), mean and variance adjusted Pearson X² (Eqs. 11–13), and z of the residual of the product moment E(Y_i Y_j), z_ij or z_ord (Eqs. 14–18); their covariance uses the information matrix of the item parameters (Eq. 5) (pp. 357–359).
  - Design: graded model (5 categories) or 2PL, 10 items, ML (Mplus), observed and cross-product (XPD) information, normal factor, N = 300 and 1,000, 1,000 replications. Power only at N = 1,000: two factors (r = .7), a 50/50 mixture of N(0,1) and N(2,1), or a lower asymptote of .2 in all items (pp. 360–364).
  - Level: with observed information z, R_ij and adjusted X² are accurate, also at N = 300; with XPD information z_ord has negative variances and rejects too often (Figs. 1–2, pp. 361–363). R_ij has a very large variance (Table 1, p. 361).
  - Power at α = .05, read from Fig. 3 (p. 365), ordinal: two factors, pairs within a factor, z_ord about .89–1.00, adjusted X² .27–.82, M_ij at the level; mixture all below .30; guessing R_ij about 1.00, z_ord .59–.82, M_ij .48–.88. Binary (Fig. 4, p. 366): guessing z_ij about .10–.17, adjusted X² at the level, R_ij .65–.88.
  - Recommended: z with observed information; adjusted X² if only XPD; R_ij if guessing is the concern (pp. 365, 369).
  - Limits: no short test, no misfit of a single item; thresholds are symmetric (p. 360). In the PROMIS example the text counts 15 of 23 pairs; there are 28 pairs, and not all R_ij with item 8 are flagged (Table 4, p. 368).
- **Key sections / equations / pages:** statistics (Eqs. 4–21, pp. 357–360); Type I error (pp. 360–363); power (pp. 363–366); examples (pp. 356–357, 367–369).

### [x] Maydeu-Olivares & Liu (2015) — Item diagnostics in multivariate discrete data
- **File:** `sources/local_dependence_irt/maydeu_olivares_2015_item_diagnostics_discrete_data.pdf`
- **Citation:** Maydeu-Olivares, A., & Liu, Y. (2015). Item diagnostics in multivariate discrete data. *Psychological Methods*, 20(2), 276–292. https://doi.org/10.1037/a0039015. *The online supplement (detailed Type I error tables, ordinal factor analysis results) is not in the PDF.*
- **Type & length:** Journal article (methods, small simulation, two examples); 17 PDF pages (pp. 276–292).
- **Used in:** `resid_cor()`, `hopper_plot()`: standardized residuals of item pairs and multiplicity control for binary and ordinal items.
- **What to find here:**
  - z statistics for items and item pairs: residual mean or cross-product divided by an SE that includes parameter estimation. They extend Reiser's binary statistics to ordinal items scored 0, 1, …, K − 1; the authors advise caution in interpreting them for polytomous items (p. 279).
  - **Multiplicity:** Bonferroni is the simplest correction, Benjamini–Hochberg is more powerful and is used in the examples. An overall test (such as M2) should come first; the pairwise check is recommended even when the model is not rejected (pp. 280, 284). No reference for the largest or the ordered residuals.
  - Pearson's X² for a pair with the df of M_ij rejects too often under a correct model (.08–.10 at α = .05); z and M_ij keep the level at N = 100 and 1,000 (Table 3).
  - Power at N = 1,000: z for pairs is 1.00–.99 for items of the same dimension with K = 2; z is generally more powerful than M_ij (Table 4). An overall test can reject a model while the pairwise statistics lack the power to find the source (p. 283).
  - Example with 12 binary items: the four largest z (6.5 to 11.82) are pairs that the authors attribute to similar wording; four doublet dimensions reduce M2 from 484.2 (54 df) to 157.45 (50 df) (pp. 285–286).
  - Limits: unidimensional 2PL and graded response models estimated by ML with expected information; 6 or 9 items; statistics are on the scale of proportions and cross-products, not polychoric residual correlations.
- **Key sections / equations / pages:** X² and M_n (Eqs. 1–5, pp. 277–278); z for binary items (Eqs. 6–7, p. 279); z for ordinal items (Eqs. 8–11, p. 279); z for categories vs. standardized residuals (Eqs. 12–13, p. 280); controlling the overall Type I error (p. 280); simulation (Tables 3–5, pp. 281–284); guidelines (p. 284); examples (Tables 6–10, pp. 285–288); covariance matrix of the residuals and SEs (Appendix, Eqs. 16–29, pp. 290–291).

### [x] Levy, Mislevy & Sinharay (2009) — PPMC for multidimensionality in IRT
- **File:** `sources/local_dependence_irt/levy_2009_ppmc_multidimensionality.pdf`
- **Citation:** Levy, R., Mislevy, R. J., & Sinharay, S. (2009). Posterior predictive model checking for multidimensionality in item response theory. *Applied Psychological Measurement*, 33(7), 519–537. https://doi.org/10.1177/0146621608329504. *Published article (journal layout).*
- **Type & length:** Journal article (simulation study); 19 PDF pages (pp. 519–537).
- **Used in:** `resid_reference()` (Bayesian per-pair analogue of a simulated reference), `resid_cor()` (Q3 and residual covariance as pair measures), `hopper_plot()` (related work).
- **What to find here:**
  - Pair measures compared by posterior predictive p values: X², G², covariance, model-based covariance (MBC), Q3, residual covariance, log odds ratio, standardized log odds ratio residual, Mantel–Haenszel (MH) (Eqs. 4–6, pp. 527–528).
  - Design: 2PL fitted to 3-dimensional data, 32 items (496 pairs), N = 250, 750, 2500; 147 conditions, 50 replications, 500 posterior draws (pp. 525–527).
  - Unidimensional data: empirical Type I error at nominal .10 was .08 for MBC and Q3 and .10 for MH; the other measures were well below .10 (pp. 529–530, Fig. 3).
  - MH, MBC and Q3 had the most power; X² and G² are nondirectional and had minimal power. Power depends on loading strength, factor correlation, share of multidimensional items and N (Table 2, p. 531; Table 3, p. 535; pp. 532–534).
  - Limits: PPP values are treated as diagnostics, not tests (p. 525); dichotomous items, unidimensional fitted model (p. 536).
- **Key sections / equations / pages:** PPMC and PPP value (Eq. 3, p. 524); discrepancy measures (pp. 527–528); null results (pp. 528–530; Fig. 3, p. 529); Table 2 (p. 531); median-PPP contour display of all pairs (Fig. 4, p. 533; text p. 531–532); computation (p. 534); conclusions (pp. 534–536).

### [x] Ludlow (1986) — Graphical analysis of IRT residuals against simulated baselines
- **File:** `sources/local_dependence_irt/ludlow_1986_graphical_analysis_irt_residuals.pdf`
- **Citation:** Ludlow, L. H. (1986). Graphical analysis of item response theory residuals. *Applied Psychological Measurement*, 10(3), 217–229. https://doi.org/10.1177/014662168601000301. *Scan of the published article with a text layer.*
- **Type & length:** Journal article (method illustrated on real data); 13 PDF pages (pp. 217–229).
- **Used in:** Early precedent for `resid_reference()` (simulate from the fitted model, refit, compare residual patterns), `hopper_plot()` (ordered quantities against a simulated baseline) and `augment()` (person-by-item standardized residuals).
- **What to find here:**
  - "Tailored" data are generated from the empirical parameter estimates and calibrated separately; their residuals are the baseline (pp. 217–219).
  - Rating scale Rasch model, 19 attitude items, 4 categories, N = 222; three tailored simulations, results of only one presented. The author suggests three to five may suffice for major irregularities (pp. 218–220).
  - Ordered empirical vs. tailored residuals (Q-Q, shown as a Tukey sum–difference plot) reveal too many large negative residuals (p. 220; Fig. 1, p. 221). Box plots, density-difference and dot plots trace them to a start-up and an interviewer effect (pp. 221–225).
  - Principal components of the inter-item residual correlation matrix: first eigenvalue 2.96 empirical vs. 1.63 tailored (pp. 225–227; Fig. 7).
  - Limits: visual and subjective, no error rate; how many replications and how to combine them is left open (pp. 218, 228).
- **Key sections / equations / pages:** Graphical residual analysis and tailored simulations (pp. 218–219); probability distributions (p. 220); Figs. 1–3 (pp. 221–223); Fig. 4 (p. 224); Figs. 5–6 (pp. 225–226); structural differences and Fig. 7 (pp. 225–228); conclusions (p. 228). The displayed model formulas are missing from the text layer and were not checked on page images.

---

## D3. Case-level, cumulative and generalized residuals

Folder: `sources/case_and_generalized_residuals/`

### [x] Byukusenge (2022) — Residual analysis in the GMANOVA-MANOVA model
- **File:** `sources/case_and_generalized_residuals/byukusenge_2022_residual_analysis_gmanova_manova.pdf`
- **Citation:** Byukusenge, B. (2022). *Residual analysis in the GMANOVA-MANOVA model* (Doctoral dissertation, Linköping Studies in Science and Technology, Dissertations No. 2221). Linköping University. https://doi.org/10.3384/9789179292850 *(Published dissertation, electronic version; the appended papers are removed for copyright reasons.)*
- **Type & length:** Doctoral dissertation, summary part only; 60 PDF pages (roman front matter, then arabic pages; printed page = PDF page − 14 in the body).
- **Used in:** `resid_reference()`, `hopper_plot()`: precedent for parametric-bootstrap cut-offs for the ordered largest absolute residuals (in a growth-curve model, not SEM).
- **What to find here:**
  - Defines $R_1 = X(I - P_{C_2':C_1'})$ (individuals deviating from their group mean) and $R_2 = (I - P_{A,S})XP_{Q_{C_2'}C_1'}$ (fit of the mean structure).
  - Bootstrap (Algorithm 1): draw $E^* \sim N_{p,n}(0,\hat\Sigma, I_n)$, set $X^* = A\hat B_1C_1 + \hat B_2C_2 + E^*$, and compute the largest, second and third largest absolute elements of $R_2^*$.
  - Table 3.1 ($m = 10{,}000$) gives **marginal** quantiles for **only the three largest ordered absolute elements** ${}_1R_2$, ${}_2R_2$, ${}_3R_2$. 95%: 0.37, 0.36, 0.191. 99%: 0.473, 0.470, 0.25. Observed values 1.028, 0.94, 0.87 exceed both, so the linear growth model is judged inappropriate.
  - Limits: no joint distribution of the three, no simultaneous limit or joint $p$-value, nothing beyond the third rank, and no study of level or power was found in the summary part. Cut-offs are specific to the data set and fitted model.
- **Key sections / equations / pages:** Abstract (p. v); residual definitions (Sec. 3.2, Def. 3.1, Eqs. 3.4–3.7, p. 17); moments (Sec. 3.4, Theorems 3.2–3.4, pp. 18–20); bootstrap (Sec. 3.5, Eqs. 3.14–3.15, Def. 3.2, pp. 21–23; Algorithm 1 and Table 3.1, p. 23; marginal bootstrap distributions are referred to as Fig. 3.3); Conclusions and future research (Ch. 4, pp. 31–32).

### [x] Byukusenge, von Rosen & Singull (2022) — Extreme elements in a GMANOVA-MANOVA residual (book chapter)
- **File:** `sources/case_and_generalized_residuals/bekker_2022_innovations_multivariate_statistical_modeling.pdf`
- **Citation:** Byukusenge, B., von Rosen, D., & Singull, M. (2022). On the identification of extreme elements in a residual for the GMANOVA-MANOVA model. In A. Bekker, J. T. Ferreira, M. Arashi, & D.-G. Chen (Eds.), *Innovations in Multivariate Statistical Modeling* (pp. 119–135). Springer. https://doi.org/10.1007/978-3-031-13971-0_6. *The PDF is the whole edited book; only this chapter is indexed and was read.*
- **Type & length:** Book chapter; pp. 119–135 = PDF pp. 126–142 (book: 434 PDF pages).
- **Used in:** `resid_reference()`, `hopper_plot()`: published version of the bootstrap cut-offs for ordered largest absolute residuals (see also the dissertation, Byukusenge 2022).
- **What to find here:**
  - Parametric bootstrap from the fitted model (10,000 samples) for the three largest absolute elements of $R_2$, the residual of the mean structure; 95% and 99% quantiles of each **marginal** distribution are the cut-offs. As printed in Eq. 9, the projection $P_{A,S}$ is taken from the data and not recomputed in each sample.
  - Two examples. A fitting model: observed 0.39, 0.24, 0.14 against 95% cut-offs 0.96, 0.70, 0.55 (Table 1). A linear model fitted to data with a quadratic group mean: 5.77, 4.37, 2.33 against 2.02, 1.63, 1.23 (Table 2).
  - The authors call the choice of three elements arbitrary, say that three values tell more than one, and name as an open problem the case in which only the second largest is flagged but not the largest (p. 130). A simultaneous limit with one joint decision addresses this problem (inference).
  - Limits: growth-curve models with normal errors; no joint distribution, simultaneous limit or joint $p$-value; two data examples and no study of level or power.
- **Key sections / equations / pages:** model and estimators (Eqs. 1–7, pp. 121–122); residuals (Definition 2, p. 122); bootstrap (Eqs. 8–9, Definition 3, Algorithm 1, p. 124); fitting example (pp. 124–128, Table 1); misfitting example (pp. 128–130, Table 2); concluding remarks (p. 130).

### [x] Bollen & Arminger (1991) — Observational residuals in factor analysis and SEM
- **File:** `sources/case_and_generalized_residuals/bollen_1991_observational_residuals.pdf`
- **Citation:** Bollen, K. A., & Arminger, G. (1991). Observational residuals in factor analysis and structural equation models. *Sociological Methodology*, 21, 235–262. https://doi.org/10.2307/270937. *JSTOR copy of the published chapter (cover page plus original layout).*
- **Type & length:** Methodological article (derivations, two simulations, two empirical examples); 29 PDF pages (cover + pp. 235–262).
- **Used in:** `augment()` (standardized casewise residuals from factor scores, for both observed variables and latent disturbances). Not a source for `resid_cor()` or `hopper_plot()`: covariance residuals are mentioned only as a contrast (p. 236), although Fife et al. (2023, p. 1458) cite it next to plots of them.
- **What to find here:**
  - Unstandardized residuals e_i = (I − ΛW)y_i with regression or Bartlett weights W (Eqs. 8–13, pp. 238–239); standardize by the variance of e_i, not by Θ (Eqs. 19–25, pp. 240–242).
  - Chi-square test across variables for one case and a Bonferroni correction across cases (Eqs. 26–27, pp. 242–243).
  - Simulation 1 (N = 100, 100 samples): the expected count of significant residuals is 5. Naive standardization gave means of 0.1–2.5; correct standardization with sample estimates gave 4.5–5.0 (Tables 1–2, p. 245).
  - Simulation 2: planted outliers are detected (mean standardized residual about 2.4) but induce small opposite-signed residuals on variables of the same factor (Tables 3–4, p. 247; pp. 248–249).
  - Limits: normality and large-sample approximation; a small residual does not rule out high influence (p. 261).
- **Key sections / equations / pages:** Secs. 1–3 (pp. 237–243); Sec. 4 (pp. 243–249); cloud-cover example with index plots and a Heywood case (Sec. 5, pp. 249–252; Fig. 1, p. 251); general SEM (Sec. 6, pp. 252–254; Eqs. 40–48); industrialization–democracy example with stem-and-leaf and box plots (pp. 254–260; Figs. 2–4).

### [x] Sánchez, Houseman & Ryan (2009) — Residual-based diagnostics for SEMs
- **File:** `sources/case_and_generalized_residuals/sanchez_2009_residual_diagnostics_sem.pdf`
- **Citation:** Sánchez, B. N., Houseman, E. A., & Ryan, L. M. (2009). Residual-based diagnostics for structural equation models. *Biometrics*, 65(1), 104–115. https://doi.org/10.1111/j.1541-0420.2008.01022.x. *Publisher's version (journal layout and pagination).*
- **Type & length:** Methodological journal article; 12 PDF pages (pp. 104–115).
- **Used in:** Related work for `resid_reference()` / `hopper_plot()` (simulated null reference that accounts for estimation) and `resid_qq()` (Q-Q with limits). Conceptually related to `item_plot()` (linearity of item–latent relations). The diagnostics are casewise, not residual correlations.
- **What to find here:**
  - Methods:
    - Standardized marginal, conditional and latent-variable residuals for each subject in linear SEMs with continuous indicators.
    - KS and CvM tests of normality.
    - Cumulative-residual sup and L2 tests of linearity, covariate form, item bias and links.
  - Simulation design: p = 6 indicators, 2 latent variables, 2 covariates, n = 200 or 300, 30% or 50% measurement error, fitted in Mplus. Size used 2000 data sets and power 1000, each with 1000 null realizations.
  - Results:
    - Empirical size of the normality tests at nominal .05 is about .039–.061.
    - CvM is described as more powerful than KS, and L2 more powerful than sup.
    - Omnibus power can be low (e.g., .11 for a skewed latent error, n = 200, 30% error, CvM), against .99 for the component test.
    - Link tests had at most 30% power.
  - Limits:
    - Linear, normal-theory ML models only; nothing for ordinal items.
    - Normality tests assume a correct mean and variance structure.
    - The order of diagnostics is left open (p. 114).
- **Key sections / equations / pages:**
  - Model, Eqs. 1–4, p. 105.
  - Residuals, Eqs. 5–7, pp. 106–107.
  - ECDFs and simulated null, Eqs. 8–11, p. 107.
  - Cumulative sums, Eqs. 12–17, pp. 107–108.
  - Simulations, pp. 108–112: Table 2, p. 109; Tables 3–4, pp. 111–112.
  - Fetal lead example (n = 209), pp. 111–114: Fig. 2 (cumulative sums), p. 110; Fig. 3 (Q-Q), p. 113.
  - Web Appendices A–E and the R code are not in the PDF and were not read.

### [x] Stute, González Manteiga & Presedo Quindimil (1998) — Wild bootstrap for the marked residual process
- **File:** `sources/case_and_generalized_residuals/stute_1998_bootstrap_model_checks_regression.pdf`
- **Citation:** Stute, W., González Manteiga, W., & Presedo Quindimil, M. (1998). Bootstrap approximations in model checks for regression. *Journal of the American Statistical Association*, 93(441), 141–149. https://doi.org/10.1080/01621459.1998.10474096 (not printed in the PDF)
- **Type & length:** Theory article with three simulation studies and one data example; 10 PDF pages (JSTOR cover, then pp. 141–149).
- **Used in:** `item_fit()`: a test without bins and smoothing, from cumulated residuals along a regressor, with a bootstrap that allows unequal variances.
- **What to find here:**
  - Process: $R^1_n(x)=n^{-1/2}\sum_i 1\{X_i\le x\}[Y_i-m_{\theta_n}(X_i)]$ (p. 142). Statistics: Kolmogorov–Smirnov $D_n=\sup|R^1_n|$ and Cramér–von Mises $W^2_n=\int (R^1_n)^2\,dF_{1n}$ (p. 145).
  - Wild bootstrap: $X_i^*=X_i$, $Y_i^*$ = fitted value + residual × $V_i^*$ (mean 0, variance 1, bounded); the parameters are estimated again in every sample (pp. 142–143). It is consistent (Theorem 1, p. 144). The classical and the smooth bootstrap are not, because one term does not vanish (p. 144). The residual bootstrap needs equal error variances (p. 143).
  - Conditions: linear model with least squares (Eqs. 6–9, p. 143); several regressors allowed, proofs for one (pp. 144, 148); nonlinear smooth models and other root-n estimators are stated as possible (Remark 1, p. 144). Continuity of the response is not among the assumptions. Regressors with error or estimated regressors are not treated.
  - Design: $\alpha=.05$; Models 1 (equal variances) and 2 (unequal) with n = 25, 50, 100, 200, 1,000 samples, 500 bootstrap samples; Model 3 (two regressors) with n = 50, 100, 500 samples, 300 bootstrap samples (pp. 146–147).
  - Level with the wild bootstrap: 5.0–6.7% (D) and 5.1–6.8% (W²) in Model 1, 5.1–8.0% (D) and 5.0–8.1% (W²) in Model 2, 3.8–6.8% in Model 3. With unequal variances the residual bootstrap gives 3.5–4.9% (D) and only 0.6–1.5% (W²) (Tables 1–2, 5–7, pp. 143–147).
  - Power: D slightly above W² in Model 1; W² above D in Model 2 (87.3 against 77.9%, $\sigma^2=1$, a = 1, n = 200) and far above in Model 3 (79.4 against 49.2%, $\sigma^2=1$, a = 5, n = 100). No simulation compares with tests that smooth or bin; their low power is only cited (p. 141).
- **Key sections / equations / pages:** process (pp. 141–142, Eq. 3); bootstraps (pp. 142–143, Eqs. 4–5); Theorem 1 (p. 144); statistics (p. 145); Tables 1–7 (pp. 143–147).

### [x] Lin, Wei & Ying (2002) — Model checking with cumulative residuals
- **File:** `sources/case_and_generalized_residuals/lin_2002_cumulative_residuals.pdf`
- **Citation:** Lin, D. Y., Wei, L. J., & Ying, Z. (2002). Model-checking techniques based on cumulative residuals. *Biometrics*, 58(1), 1–12. https://doi.org/10.1111/j.0006-341x.2002.00001.x
- **Type & length:** Journal article (theory, three data examples); 12 PDF pages (pp. 1–12).
- **Used in:** `resid_reference()`, `hopper_plot()`: precedent for a simulated reference of residuals that accounts for estimated parameters without refitting the model; `item_plot()`: check of functional form.
- **What to find here:**
  - Residuals $e_i$ of a generalized linear model are cumulated over a covariate or the fitted values, $W_j(x) = n^{-1/2}\sum_i I(X_{ji} \le x)e_i$. The null process is simulated by multiplying each person's term by an independent standard normal $Z_i$ while the data stay fixed; the term with $\eta'(x;\hat\beta)\,\mathcal{I}^{-1}(\hat\beta)$ in Eq. 2.6 carries the effect of estimating $\beta$.
  - The observed curve is plotted with a few simulated curves (20 in Fig. 1), and one p-value comes from the supremum of the absolute process (10,000 realizations in the examples). There is no simultaneous band. The authors compare the plots to Atkinson's simulation envelopes and say that empirical quantiles could be drawn instead of the curves (p. 10).
  - Moving sums and moving averages with block size b: large b for global, small b for local misspecification; b should be prespecified for a formal test (p. 10). Fig. 2 shows typical patterns for wrong functional forms.
  - All the plots check the whole model: a pattern against one covariate can be an artifact of another correlated covariate (p. 6).
  - Limits: regression residuals of persons, not residual correlations; no SEM. The size and power results are mentioned in one or two sentences without tables (pp. 4, 7).
- **Key sections / equations / pages:** GLM and estimator (Sec. 2.1, Eqs. 2.1–2.3, p. 3); processes and simulated null (Sec. 2.2, Eqs. 2.4–2.6, pp. 3–4); supremum test (p. 4); moving sums (Eqs. 2.7–2.9, p. 4); link function (Eq. 2.10, p. 5); consistency and model-building strategy (pp. 5–6); dependent observations, GEE (Sec. 3, Eqs. 3.1–3.6, pp. 7–8); discussion (Sec. 4, p. 10); weak convergence (Appendix, pp. 11–12).

### [x] Holst (2015) — Cumulative-residual model diagnostics (R package `gof`)
- **File:** `sources/case_and_generalized_residuals/holst_2015_cumulative_residuals_gof.pdf`
- **Citation:** Holst, K. K. (2015). *Model diagnostics based on cumulative residuals: The R-package gof*. arXiv:1507.01173. https://arxiv.org/abs/1507.01173 *(Preprint, arXiv:1507.01173v1 [stat.ME], 5 Jul 2015.)*
- **Type & length:** Preprint (software paper); 19 PDF pages, printed pp. 1–19.
- **Used in:** `item_plot()`: person-level residual processes as a formal check of item-curve and functional-form misfit; related simulation-reference idea for `resid_reference()` and `hopper_plot()`.
- **What to find here:**
  - Cumulative residual process $W_j(x) = n^{-1/2}\sum_i 1\{x_{ji}\le x\}e_i$. Its null distribution is imitated by Gaussian-multiplier realizations that account for parameter estimation, with supremum (KS) and Cramér–von Mises $p$-values.
  - SEM version (linear, normal; `lava`): predicted measurement errors $\hat\epsilon_{ik}$ and latent disturbances $\hat\zeta_{ig}$ are cumulated against covariates or predicted values to detect wrong functional form or item bias.
  - GLM examples: wrong link gives KS $p = .014$, CvM $p$ reported as 0. A quadratic effect in a Poisson model gives $p = .001$ when ordered by $x$, but $p = .453$ when ordered by predicted values, so the ordering variable matters.
  - Limits: no simulation study of size or power; no ordinal indicators; no multiplicity adjustment across several processes; construction of the plotted 95% "prediction band" is not explained.
- **Key sections / equations / pages:** GLM theory (Sec. 2.1, Eqs. 1–12, pp. 2–4); SEM (Sec. 2.2, Eqs. 13–19, pp. 4–6); Cox (Sec. 2.3, Eqs. 20–35, pp. 6–8); GLM examples (Sec. 3.1, Figs. 1–2, pp. 9–13); SEM example (Sec. 3.2, Eqs. 39–41, Fig. 3, pp. 13–16).

### [x] Merkle & Zeileis (2013) — Score-based tests of invariance along an ordering variable
- **File:** `sources/case_and_generalized_residuals/merkle_2013_measurement_invariance_without_subgroups.pdf`
- **Citation:** Merkle, E. C., & Zeileis, A. (2013). Tests of measurement invariance without subgroups: A generalization of classical methods. *Psychometrika*, 78(1), 59–82. https://doi.org/10.1007/s11336-012-9302-4
- **Type & length:** Methodological article with theory, a simulation and a data example; 25 PDF pages (pp. 59–82 and a permission notice).
- **Used in:** `constraint_tests()`: score-based tests of single loadings or intercepts along an observed variable, without forming groups; `item_fit()`: an example of simultaneous limits for a cumulative sum of scores. Ordering the persons by a score of the same items is not covered (our reading).
- **What to find here:**
  - Casewise score: derivative of one person's log-likelihood by each parameter (Eq. 6, p. 60). Persons are ordered by V, scores are summed, and the sums are multiplied by the inverse square root of the information and by n^(-1/2); under constancy they tend to a k-dimensional Brownian bridge (Eqs. 13–14, p. 64).
  - Double maximum: largest absolute value over persons and parameters. Cramér–von Mises: sum of squares divided by n. Maximum LM: largest sum of squares over parameters divided by t(1−t), within trimmed limits (Eqs. 15–17, p. 65). Any subset of parameters can be tested.
  - p-values: closed form for the double maximum (Eq. 18, p. 66); tables for the other two (Nyblom, Hansen; strucchange).
  - Design: 2 factors, 6 continuous scales, 19 parameters; the 3 verbal loadings differ by d = 0 to 4 standard errors between the lower and upper half of V; n = 50, 100, 200, 500; 5,000 replications; 3 or all 19 parameters tested (pp. 68–71).
  - Level at d = 0: double maximum 1.2–4.2%, Cramér–von Mises 3.4–5.2%, maximum LM 5.2–7.7%. At n = 200, d = 2, 3 loadings: 30.7, 46.1, 36.6% power. The double maximum is below Cramér–von Mises in all 64 cells with a violation (Table 1, p. 74; our count). Testing all 19 lowers power; at n = 50 power falls again for large d (pp. 72–73).
  - Only the double maximum names a parameter (p. 67). How well it does so is not simulated; in one example one of three changed loadings crosses the limit (pp. 69–72).
  - Limits: maximum likelihood and a correct model are assumed; non-normality may give spurious results (p. 61); results depend slightly on the identification constraints (p. 78).
- **Key sections / equations / pages:** process and statistics (Eqs. 13–18, pp. 64–66); locating (p. 67); simulation (pp. 70–74); ordinal or categorical V (Eq. 26, p. 79); software (p. 80).

### [x] Haberman & Sinharay (2013) — Generalized residuals for contingency-table and IRT models
- **File:** `sources/case_and_generalized_residuals/haberman_2013_generalized_residuals_irt.pdf`
- **Citation:** Haberman, S. J., & Sinharay, S. (2013). Generalized residuals for general models for contingency tables with application to item response theory. *Journal of the American Statistical Association*, 108(504), 1435–1444. https://doi.org/10.1080/01621459.2013.835660. *JSTOR copy of the published article (cover page plus journal layout).*
- **Type & length:** Journal article (theory and two real-data applications); 11 PDF pages (cover + pp. 1435–1444).
- **Used in:** `resid_cor()`, `hopper_plot()` (asymptotic z for observed minus model-implied joint proportions of item pairs); theory behind generalized residuals relevant to `item_plot()` / `item_data()` and to Sung et al. (2025).
- **What to find here:**
  - Residual z = (O − Ê)/s, approximately N(0,1) under a correct model (p. 1435). Theorem 1 gives the variance accounting for ML estimation, plus an easier "Louis" version z_LN (p. 1436).
  - Applied to IRT: item pairs, sum-score distribution and conditional versions O − mean of E(·|X_i) (Eqs. 45–55, pp. 1439–1440). For 1PL/2PL with the conditional adjustment, the four cells of an item pair give the same residual up to sign (p. 1440).
  - 2PL, 45 items, N = 8686: |z_LN| > 5 for 66 of 990 pairs, 18 of them among the 28 pairs of items 38–45, all positive. Items 44–45: z = 23.35, observed vs. model-implied correlation .341 vs. .125 (p. 1441).
  - 1PL, 65 items, N = 45,787: sum-score distribution residuals below −30 for sums 6–13 (p. 1441). The authors stress that significance does not imply practical impact (pp. 1440–1442).
  - Limits: asymptotic normality needs few parameters relative to N and a condition on d(x) (p. 1437); no simulation study of Type I error or power was seen in this article.
- **Key sections / equations / pages:** Sec. 2, Theorems 1–3 (pp. 1436–1437); Sec. 3.3 (pp. 1439–1440; Eqs. 44–51); Sec. 3.4 (Eqs. 52–55, p. 1440); Sec. 4 (pp. 1440–1442); Sec. 5 (p. 1442); proofs (pp. 1442–1443).

### [x] Sung, Han & Liu (2025) — Generalized residuals for common factor model fit
- **File:** `sources/case_and_generalized_residuals/sung_2025_generalized_residuals_factor_models.pdf`
- **Citation:** Sung, Y., Han, Y., & Liu, Y. (2025). A new fit assessment framework for common factor models using generalized residuals. *Psychometrika*, 90(4), 1419–1444. https://doi.org/10.1017/psy.2025.10037. *PDF is the published open-access version (CC BY); it prints "Psychometrika (2025), 90, 1419–1444".*
- **Type & length:** Journal article (theory and methods); 26 PDF pages (pp. 1419–1444).
- **Used in:** `item_plot()`, `item_data()` (formal, inferential counterpart of plotting item means and residual spread against the latent variable); `resid_reference()` only as related work on model-based reference values.
- **What to find here:**
  - Extends Haberman–Sinharay generalized residuals to continuous-indicator factor models: asymptotically normal pointwise z statistics and a quadratic-form χ² summary (df s can be 1), with the covariance matrix estimated by Monte Carlo (M = 10,000).
  - Three diagnostics on a grid of latent values: latent density (z1, T1), linearity of the item mean function (z2, T2), homoscedasticity (z3, T3). Conditioning uses posterior-density weights, not factor scores.
  - Type I error was well controlled at N = 100–1000. Power for the latent density summary test was .18, .58, .85 at N = 100, 500, 1000; for quadratic means (QMCV) .27, .79, .97. Satorra–Bentler χ², CFI, TLI, SRMR and RMSEA essentially missed these misspecifications.
  - Limits: needs ML and a correct likelihood elsewhere in the model; rejects trivial misfit in large N (no effect size); robustness to mixed misspecification untested; grids become costly with many latent variables.
- **Key sections / equations / pages:** common factor model (Sec. 2.1, Eqs. 1–10, pp. 1421–1423); asymptotic distribution (Sec. 2.2, Eqs. 11–18, pp. 1423–1424; Eq. 15 is the key result); z and χ² statistics (Sec. 2.3, Eqs. 19–23, pp. 1424–1425); latent density (Eqs. 24–29, p. 1426); linearity (Eqs. 30–40, pp. 1426–1427); variance (Eqs. 43–46, p. 1428; Table 1, p. 1429); simulations (Sec. 3, pp. 1429–1437, Figs. 1–7, Tables 2–4); response-time example, N = 744, 8 items (Sec. 4, pp. 1437–1440, Table 5, Figs. 8–10); limitations (Sec. 5, pp. 1440–1442). The supplement with proofs and code is not in the PDF.

### [x] Widmann, Lindsten & Zachariah (2019) — Kernel tests of calibration for several classes
- **File:** `sources/case_and_generalized_residuals/widmann_2019_calibration_tests_multiclass.pdf`
- **Citation:** Widmann, D., Lindsten, F., & Zachariah, D. (2019). Calibration tests in multi-class classification: A unifying framework. *Advances in Neural Information Processing Systems*, 32, 12236–12246. The file is the corrected version with the supplement, https://arxiv.org/abs/1910.11385v2 (16 March 2020); it does not print the conference, which is named on arXiv.
- **Type & length:** Machine learning article with long appendix; 64 PDF pages, main text pp. 1–9.
- **Used in:** `item_fit()`: a test of category probabilities against observed categories without bins.
- **What to find here:**
  - Null hypothesis: among cases with the same vector of predicted probabilities, the classes occur with these frequencies (Eqs. 2–3, pp. 3–4).
  - $h_{ij}=(e_{Y_i}-g_i)^\top k(g_i,g_j)(e_{Y_j}-g_j)$; estimators of the squared kernel calibration error: mean of all pairs (biased), of pairs $i<j$ (unbiased), of disjoint pairs (linear, unbiased) (Table 1, p. 6). No bins.
  - p-values: distribution-free upper bounds (Lemma 2, p. 6); normal limit for the linear estimator (Lemma 3, p. 7); weighted sum of chi-squares for the quadratic one, approximated by a bootstrap of the U statistic (pp. 7, 20–21). The predictor g is treated as fixed; fitting it to the same data is not considered (p. 6).
  - Design: n = 250, 10,000 data sets; tests for 2 and 10 classes; kernel $\exp(-\lVert x-y\rVert/\nu)I$ with total variation distance, $\nu$ by the median heuristic (p. 7) or the mean distance (appendix).
  - Results only as curves: the bounds almost never reject; both asymptotic approximations follow the nominal level; the quadratic one has power near 1 in M2 and M3, the linear one much less in M3. A resampling test with the binned calibration error rejects the true model nearly always with 10 classes (Fig. 2, p. 9) but keeps the level with 2 (Figs. 35–37, p. 46).
  - Power depends much on how the predictions and the misfit are generated (e.g. 10 classes, half of the labels uniform: low in Fig. 67, near 1 in Fig. 68, pp. 56–57); the effect of the kernel and bandwidth is left to future work (p. 9).
- **Key sections / equations / pages:** definitions (pp. 3–5); estimators and tests (pp. 6–7); experiments (pp. 7–9, Figs. 1–2); limit of the quadratic estimator (Theorem G.2, p. 20).

---

## D4. Fit of single items

Folder: `sources/item_fit/`

What the works say together is in `dev/research_notes/item_fit.md`; our own comparison of statistics is in `dev/simulations/item-fit-statistics/`.
The first line of every entry grades the work for `item_fit()`: 31 works are core, 21 context and 8 not relevant (meaning of the
grades: `dev/research_notes/README.md`). The works that are not relevant stand apart at the end of the section.

In this order: chi-square statistics on estimated scores, statistics from posterior expectations and plausible values, the RMSD
and smoothed curves, Wald tests and residuals of the curve, score tests, the information matrix test and the Hausman test, S-X², several
factors and missing data, posterior predictive checks, the distribution of the latent variable, curved items, practical significance,
reviews.

### [x] Yen (1981) — Q1 and the choice of a latent trait model
- **Relevance:** context: definition of Q1, on which the present statistic rests.
- **File:** `sources/item_fit/yen_1981_simulation_results_latent_trait_model.pdf`
- **Citation:** Yen, W. M. (1981). Using simulation results to choose a latent trait model. *Applied Psychological Measurement*, 5(2), 245–262. https://doi.org/10.1177/014662168100500212 (not printed in the PDF)
- **Type & length:** Methodological article with a simulation and eight real achievement tests; 18 PDF pages (pp. 245–262).
- **Used in:** `item_fit()`: the source of Q1; for binary items the statistic of `item_fit()` has the denominator of the variant Q3* (Eq. 9, p. 249), which subtracts the variance of the probabilities within a cell. In Yen's data the two are almost the same (correlation 1.0, regression slopes 1.00–1.02, p. 251).
- **What to find here:**
  - Q1: persons ordered by the trait estimate, 10 cells of about equal size, sum of N_j (O − E)² / [E(1 − E)], E the mean predicted probability in the cell (Eqs. 1–2, p. 246); binary items; df = 10 − number of item parameters, nothing for the estimated trait on long tests (pp. 247–248).
  - Bock: any number of cells and E at the median; Wright and Mead: score groups, at most 6 cells, variance of the probabilities subtracted from the denominator, factor 1/J (pp. 248–249).
  - One dataset per generating model (1PL, 2PL, 3PL), 36 items, N = 1,000. When the fitted model is the generating one, mean Q1 is 7.9, 8.9 and 10.0 for df 7, 8 and 9 (3PL, 2PL, 1PL; Tables 2–3, p. 252; p. 259). No rejection rates per item.
  - 2PL fitted to 3PL data: mean Q1 10.0, not detected; the trait scale is stretched instead (pp. 252–260).
  - Simulated data serve as a pattern: mean Q1 of three fitted models and plots of estimates of one model against another are compared with those of real data (two-step rule, p. 261). The plots are not item curves.
- **Key sections / equations / pages:** Eqs. 1–3 (p. 246); df (pp. 247–248); other statistics (Eqs. 4–10, pp. 248–249); design (p. 250); Tables 1–5 (pp. 251–257); consequences (pp. 259–261).

### [x] Stone & Hansen (2000) — Chi-square item fit when ability is estimated
- **Relevance:** context: why estimated scores need a simulated reference.
- **File:** `sources/item_fit/stone_2000_errors_estimating_ability.pdf`
- **Citation:** Stone, C. A., & Hansen, M. A. (2000). The effect of errors in estimating ability on goodness-of-fit tests for IRT models. *Educational and Psychological Measurement*, 60(6), 974–991. https://doi.org/10.1177/00131640021970907 (not printed in the PDF)
- **Type & length:** Methodological article with one simulation study; 18 PDF pages (pp. 974–991).
- **Used in:** `item_fit()`: why a statistic on estimated scores of a short scale must not be compared with a chi-square distribution.
- **What to find here:**
  - Graded response model, 8, 16 or 32 items with five categories, N = 1,000 or 2,000, 1,000 replications, N(0,1), known item parameters, 10 groups on EAP or true ability, expected values at the group median (pp. 978–981). Results for items 2, 4 and 7 only; df = 40.
  - True ability: Pearson mean 39.6–41.7, rejection .042–.073 at .05; G² .058–.097 (Table 3, p. 982).
  - EAP, Pearson, 8 items: mean 63.7–150.1, variance 138–366 (expected 40 and 80), rejection .746–1.000. 16 items: mean 45.8–71.0, rejection .152–.882. 32 items: mean 41.6–48.8, rejection .071–.251 (Table 4, p. 985). G² is worse (Table 5, p. 986).
  - The inflation grows with N and falls with test length.
  - Alternative: each person is spread over quadrature points by the posterior (normal prior); the sums are pseudo-counts, compared with model expectations (pp. 987–988, example in Table 6, p. 989). A chi-square reference cannot be assumed; resampling is proposed by reference to Stone (2000). The article reports no level and no power for it.
- **Key sections / equations / pages:** design (pp. 978–981); Tables 3–5 (pp. 982, 985, 986); alternative statistic (pp. 987–989, no equation numbers).

### [x] Stone (2000) — Item fit from posterior expectations with a resampled null distribution
- **Relevance:** core: statistic and reference; the source of the chi-square from posterior expectations (`X2*`).
- **File:** `sources/item_fit/stone_2000_monte_carlo_null_distribution_item_fit.pdf`
- **Citation:** Stone, C. A. (2000). Monte Carlo based null distribution for an alternative goodness-of-fit test statistic in IRT models. *Journal of Educational Measurement*, 37(1), 58–75. https://doi.org/10.1111/j.1745-3984.2000.tb01076.x (the PDF, a JSTOR copy, does not print the DOI)
- **Type & length:** Methodological article with a reanalysis of real data and a small check by simulation; 19 PDF pages (JSTOR cover, then pp. 58–75).
- **Used in:** `item_fit()`: source of the statistic from posterior expectations (`chi_post` in `dev/simulations/item-fit-statistics/`).
- **What to find here:**
  - Every response is spread over quadrature points by the posterior given the whole response pattern; the sums are compared with the expected ones by X²* or G²* (pp. 60–64). Made for short tests, in which the latent variable is estimated with large error.
  - The sums are dependent, so the chi-square distribution does not apply; a scaled chi-square is fitted to a simulated null distribution by its first two moments (pp. 64–67).
  - Fixed item parameters give a larger statistic than parameters estimated again in every resample: for 8 items, means 8.06–9.73 against 3.75–5.02 (p. 68). This agrees with our choice to fit the model again.
  - Type I error with N = 400, 8 graded items, 200 resamples: 52, 22 and 4 rejections in 500 datasets at .10, .05 and .01 (pp. 68–69).
  - Reanalysis of 62 items: 11, 21 or 41 points and 100, 200 or 400 resamples matter little (pp. 69–72).
  - Limits: no study of power; non-normal ability is named as future work (p. 72).
- **Key sections / equations / pages:** posterior expectations (pp. 60–62); example (Tables 1–2, pp. 62–63); resampling and moments (pp. 64–67); fixed against estimated parameters (pp. 68–71, Table 3); discussion (pp. 71–72).

### [x] Stone (2003) — Fit statistic that allows for the imprecision of ability estimates
- **Relevance:** core: statistic; factor that is not normal; 6 and 12 items.
- **File:** `sources/item_fit/stone_2003_irt_fit_statistic_precision_of_ability.pdf`
- **Citation:** Stone, C. A. (2003). Empirical power and type I error rates for an IRT fit statistic that considers the precision of ability estimates. *Educational and Psychological Measurement*, 63(4), 566–583. https://doi.org/10.1177/0013164402251034
- **Type & length:** Short methodological article with a simulation study; 18 PDF pages, pp. 566–583.
- **Used in:** `item_fit()`: a posterior-weighted chi-square with a simulated reference distribution, and an early case of inflated error under a skewed factor.
- **What to find here:**
  - Statistic: each person is spread over 11 points between −2 and +2 with posterior probabilities (normal prior). These pseudo-counts are compared with the model expectation by a Pearson (X²*) or likelihood-ratio (G²*) statistic (pp. 568–569, 574). The pseudo-counts are dependent, so there is no ordinary chi-square reference (p. 570).
  - Reference: the full procedure generates data from the estimates with normal ability, refits, recomputes and takes percentiles (p. 571). The article studies a shortcut without refitting: 200 resamples, scale factor and df from their mean and variance, rescaled statistic compared with a chi-square (pp. 572–573, 576).
  - Design: 6 or 12 binary and 3-category graded items (some runs with 24), N = 500, 1,000, 2,000, 100 replications, one item misfits. Misfit means that a slope (+.3, +.5) or threshold (+.25) used to compute the statistic is altered. Item parameters are never estimated (p. 576; note 1, p. 582).
  - Normal ability, α = .05: type I error without misfit 4.2–4.9% (12 items) and 6.6–7.2% (6 items). Power for slope +.5 is 81–100% (12 items) and 45–99% (6 items) (Tables 4–5, pp. 578–579). G²* is slightly less powerful than X²* (pp. 579–580).
  - Skewed ability (skewness .75) with the normal assumption in weights and resamples: 12 items, N = 1,000, type I error 26.1, 15.6 and 15.4% at α = .10, .05, .01, as printed (p. 580). No table; worse with larger N and fewer items.
  - Limits: parameters treated as known; one misfitting item only, and the effect of more is called unknown (p. 577). The last row of Table 5 is garbled in print.
- **Key sections / equations / pages:** procedure pp. 571–573; design pp. 573–577; Tables 4–5, pp. 578–579; skewed ability pp. 580, 582.

### [x] Stone & Zhang (2003) — Traditional and alternative procedures for item fit
- **Relevance:** core: statistic; posterior expectations against S-X².
- **File:** `sources/item_fit/stone_2003_goodness_of_fit_irt_comparison.pdf`
- **Citation:** Stone, C. A., & Zhang, B. (2003). Assessing goodness of fit of item response theory models: A comparison of traditional and alternative procedures. *Journal of Educational Measurement*, 40(4), 331–352. https://doi.org/10.1111/j.1745-3984.2003.tb01150.x (the PDF, a JSTOR copy, does not print the DOI)
- **Type & length:** Review and simulation study; 23 PDF pages (JSTOR cover, then pp. 331–352).
- **Used in:** `item_fit()`: power of the statistic from posterior expectations against S-X² for binary items, also in tests with 10 items.
- **What to find here:**
  - Compares S-X², Stone's rescaled X²*, the analytic distribution of the same statistic by Donoghue and Hombo, and Bock's method (pp. 334–337, 341).
  - Design: binary 2PL items, 10, 20, 40 items, N = 500, 1,000, 2,000; Stone's method with 11 groups in θ = ±2 and 200 resamples (pp. 337–339).
  - Type I error at .05, 10 items: S-X² 4, 4, 5%; Stone 5, 4, 3%; Donoghue and Hombo 0, 0, 1%, because the estimation of the item parameters is ignored; Bock 84–100% (Table 1, p. 342; p. 343).
  - Stone's method is the most powerful; for 10 items and N = 500, 51% against 26% of S-X² (1PL fitted to 2PL data) and 69% against 35% (1PL fitted to 3PL data) (Table 2, p. 344).
  - Limits: binary items; changed parameters were used after the calibration, so no data with a misfitting item were generated in these conditions (pp. 339–340); rates of the items that fit are not reported.
- **Key sections / equations / pages:** alternative procedures (pp. 334–337); method (pp. 337–341); Tables 1–3 (pp. 342, 344, 346); advantages, disadvantages and computing time (pp. 346–350).

### [x] LaHuis, Clark & O'Brien (2011) — Item-fit indices for the graded response model
- **Relevance:** core: statistic; ordinal items.
- **File:** `sources/item_fit/lahuis_2011_item_fit_graded_response_model.pdf`
- **Citation:** LaHuis, D. M., Clark, P., & O'Brien, E. (2011). An examination of item response theory item fit indices for the graded response model. *Organizational Research Methods*, 14(1), 10–23. https://doi.org/10.1177/1094428109350930
- **Type & length:** Simulation study; 14 PDF pages (pp. 10–23).
- **Used in:** `item_fit()`: compares Stone's statistic from posterior expectations with S-X² for items with five ordered categories.
- **What to find here:**
  - S-χ², Stone's χ²* (SAS macro IRTFIT, item parameters fixed in the resampling, p. 20) and adjusted χ²/df for single items, pairs and triples (pp. 12–16).
  - Design: 10 or 20 items, N = 500, 1,000, 2,000, 100 samples per condition. Misfit: slope or last threshold of two items changed by .25 or .50 after the calibration, or data from an unfolding model (pp. 15–16).
  - Type I error of S-χ² and χ²* .01–.03, below the nominal .05 (Table 1, p. 17).
  - Power of χ²* far above that of S-χ²: slope −.25, 10 items, N = 500: 98% against 15%; threshold −.25: 41% against 7% (Table 2, p. 18).
  - Limits: normal latent variable only (p. 21); numbers of intervals and resamples of χ²* not stated.
- **Key sections / equations / pages:** graded response model (Eqs. 1–6, pp. 11–12); indices (Eqs. 7–12, pp. 12–14); design (pp. 15–16); Tables 1–2 (pp. 17–18); discussion (pp. 19–21).

### [x] Chon, Lee & Dunbar (2010) — Item fit statistics for mixed-format tests
- **Relevance:** core: statistic; binary and ordinal items, 10 and more.
- **File:** `sources/item_fit/chon_2010_item_fit_mixed_irt_models.pdf`
- **Citation:** Chon, K. H., Lee, W.-C., & Dunbar, S. B. (2010). A comparison of item fit statistics for mixed IRT models. *Journal of Educational Measurement*, 47(3), 318–338. https://doi.org/10.1111/j.1745-3984.2010.00116.x (not printed in the PDF)
- **Type & length:** Methodological article with a Type I error and a power study; 22 PDF pages (JSTOR cover, then pp. 318–338).
- **Used in:** `item_fit()`: a comparison of Stone's statistic with S-X² for 10, 20 and 40 mixed-format items.
- **What to find here:**
  - S-X² and S-G² on summed-score groups (Eqs. 2–4, pp. 320–321); Stone's χ²* and G²* on posterior pseudo-counts at quadrature points (Eqs. 5–6, pp. 321–322), computed by the SAS macro IRTFIT with df reduced by the number of item parameters (p. 324). The article gives no number or range of points, no number of resamples and does not say whether resamples are re-estimated; resampling is mentioned on p. 331.
  - Design: 10, 20, 40 items (70% binary, 30% with three categories); N = 500, 1,000, 2,000, 4,000; 1PL/PCM, 2PL/GPCM, 3PL/GPCM; 100 replications; normal latent variable; PARSCALE marginal ML with item priors. In the power study a simpler model is fitted to all items (pp. 322–324).
  - Type I error (Table 2, p. 325): S-X² .02–.08; χ²* .01–.03 when 1PL or 2PL is fitted; with 3PL, χ²* .11–.19 for 10 items, .06–.09 for 20 and .02–.05 for 40.
  - Power (Table 3, p. 328), our count over 36 cells: χ²* above S-X² in 25, equal in 3, below in 8. With 10 items the two differ by at most .04 and S-X² is higher in 7 of 12 cells; with 40 items χ²* is higher in all 12.
  - The authors recommend S-X² and S-G² for their level and speed, especially for short tests (pp. 327, 331); they give no reason for the differences in power.
  - Limits (our reading): in "3PL/GPCM fitted by 2PL/GPCM" the polytomous items are generated and fitted by the same model, so 30% of the items counted for power have no misfit of their own. PARSCALE's G² shows .00 at N = 4,000 with 10 items next to .92 at N = 2,000 (Table 2).
- **Key sections / equations / pages:** Eqs. 1–6 (pp. 320–322); design (pp. 322–324); Table 2 and Fig. 1 (pp. 325–326); Table 3 and Fig. 2 (pp. 328–329); df adjustment and computing time (p. 331); limitations (pp. 333–337).

### [x] Sueiro & Abad (2009) — Item fit for polytomous items
- **Relevance:** core: statistic; ordinal items.
- **File:** `sources/item_fit/sueiro_2009_item_fit_polytomous_items.pdf`
- **Citation:** Sueiro, M. J., & Abad, F. J. (2009). Bondad de ajuste en ítems politómicos: tasas de error tipo I y potencia de tres índices de ajuste [Goodness of fit in polytomous items: Type I error rates and empirical power for three fit indexes]. *Psicothema*, 21(4), 639–645. https://www.psicothema.com/pdf/3684.pdf (no DOI in the PDF)
- **Type & length:** Simulation study in Spanish with an English abstract; 7 PDF pages (pp. 639–645).
- **Used in:** `item_fit()`: a chi-square on posterior expectations against statistics on estimated and on sum scores, for items with 3 to 5 categories in tests of 10 to 40 items.
- **Breakdown:** not yet; graded by its abstract and design.

### [x] Chalmers & Ng (2017) — Plausible-value statistics for item misfit
- **Relevance:** core: statistic and reference; the present test of `item_fit()`.
- **File:** `sources/item_fit/chalmers_2017_plausible_value_item_misfit.pdf`
- **Citation:** Chalmers, R. P., & Ng, V. (2017). Plausible-value imputation statistics for detecting item misfit. *Applied Psychological Measurement*, 41(5), 372–387. https://doi.org/10.1177/0146621617692079
- **Type & length:** Methodological article with simulations; 16 PDF pages (pp. 372–387).
- **Used in:** `item_fit()`: its present test (Q1 averaged over plausible values, p-value from refitted datasets) is of the type PV-Q1*; the article compares it with Stone's statistic from posterior expectations.
- **What to find here:**
  - PV-Q1 is the mean of Yen's Q1 over M sets of plausible values; PV-Q1* adds a parametric bootstrap in which the model is fitted again (pp. 376–377). Plausible values come from a normal approximation of the posterior (pp. 376, 379).
  - Design: binary items (1PL, 2PL, 3PL), 10, 20, 40, 80 items, N = 500 and 1,000, 100 sets of plausible values (30 gave stable results, p. 376), 1,000 bootstrap samples; power for one atypical item among 3PL items (pp. 378–381).
  - Type I error: Stone's χ²* .044–.064, PV-Q1* .005–.050, PV-Q1 .000–.022, Q1 up to .968 (Table 1, p. 380).
  - Power: χ²* is at least as powerful as PV-Q1* in every condition (Table 2, p. 383). For 10 items and N = 500, three atypical items: χ²* .882, 1.000, .804; PV-Q1* .406, .890, .588; S-X² .770, .484, .248.
  - Discussion (p. 384): using the item response functions directly, with an account of the uncertainty of the latent variable and without binning persons, may be the best approach.
  - Limits: binary items, one misfitting item, normal latent variable (p. 385); the rates of the items that fit are not reported.
- **Key sections / equations / pages:** posterior (Eq. 1, p. 373); Q1 (Eq. 2, p. 374); PV-Q1 (Eq. 3, p. 376); bootstrap (p. 377); relation to χ²* (pp. 377–378); Table 1 (p. 380); atypical items (pp. 380–382, Fig. 1); Table 2 (p. 383); discussion (pp. 382–385).

### [x] Köhler, Robitzsch & Hartig (2020) — Bias-corrected RMSD of single items
- **Relevance:** core: statistic, reference and size (RMSD).
- **File:** `sources/item_fit/kohler_2020_bias_corrected_rmsd_item_fit.pdf`
- **Citation:** Köhler, C., Robitzsch, A., & Hartig, J. (2020). A bias-corrected RMSD item fit statistic: An evaluation and comparison to alternatives. *Journal of Educational and Behavioral Statistics*, 45(3), 251–273. https://doi.org/10.3102/1076998619890566
- **Type & length:** Methodological article with two simulation studies and a PISA example; 24 PDF pages (JSTOR cover, then pp. 251–273). The online appendix is not in the PDF.
- **Used in:** `item_fit()`: the RMSD from posterior weights as a measure of size, and as a test statistic with a parametric bootstrap.
- **What to find here:**
  - RMSD: weighted root mean square of the differences between the observed curve, computed with posterior weights, and the fitted curve at the quadrature nodes, with normal weights (Eqs. 2–6, pp. 253–254; 31 nodes from −5 to 5, p. 256). Eq. 4 as printed has no prior in the posterior.
  - The RMSD of items that fit is above 0; it falls with N and rises with the number of items (Study 1, pp. 257–259). A correction by a nonparametric bootstrap works only partly and is not recommended for inference (Eq. 10, p. 260; Table 1).
  - Test: 200 datasets from the estimated parameters, 95th percentile as the critical value (p. 261). The article does not say explicitly whether the item parameters are estimated again.
  - Study 2: 50 binary items, N = 500, 1,000, 5,000, 0, 5 or 15 items with misfit, 1,000 replications. Without misfit, type I error .061–.065 (RMSD) and .073–.079 (S-X²) (Table 3, p. 264). With 30% of items with large misfit and N = 5,000, items that fit are flagged at .236 (RMSD) and .385 (S-X²) (Table 4, p. 265).
  - Power (misfit from a 3PL model) above S-X², infit and outfit, e.g. .563 against .245 with S-X² for 10% of items, medium misfit and N = 500; infit .000 (Table 5, p. 266).
  - Limits: binary items, one test length in Study 2, normal latent variable; other distributions are named as future work (p. 269).
- **Key sections / equations / pages:** definition (Eqs. 2–6, pp. 253–254); bias (Eq. 7, p. 254); bootstraps (pp. 259–261); design (pp. 262–263); Tables 1–5 (pp. 263–266); limitations (pp. 268–269). In Table 2 (p. 264) the labels of the sizes of misfit look exchanged.

### [x] Robitzsch (2022) — Estimators of the RMSD and their bias
- **Relevance:** core: size; bias of the RMSD.
- **File:** `sources/item_fit/robitzsch_2022_estimators_rmsd_item_fit.pdf`
- **Citation:** Robitzsch, A. (2022). Statistical properties of estimators of the RMSD item fit statistic. *Foundations*, 2, 488–503. https://doi.org/10.3390/foundations2020032
- **Type & length:** Article with analytical results and four numerical experiments; 16 PDF pages (pp. 488–503).
- **Used in:** `item_fit()`: the RMSD of one item is relative to the other items and is biased upward in small samples.
- **What to find here:**
  - Population RMSD is 0 for a correct model, but items that fit get values above 0 when other items misfit (Eqs. 12–17, p. 491); the sample value is biased upward (Eq. 21, p. 492).
  - Four estimators: original, analytical correction (Eq. 25), nonparametric bootstrap (200 samples, Eq. 27) and jackknife (50 parts, Eq. 29), all on the squared scale (pp. 492–494).
  - Correct 1PL, 9 binary items, known item parameters, N = 125 to 2,000, 1,000 replications: mean of item 1 falls from .042 to .010 (original) and from .020 to .005 (analytical); values above .05 occur in .323 of cases at N = 125 and .100 at N = 250 (original), below .01 from N = 500 (pp. 494–495, Table 1).
  - With one misfitting item (2PL data, 1PL fitted) its population RMSD rises from .037 (6 items) to .090 (15 items), against .159 for the true curve (Table 3, p. 496). With more items with misfit it falls, and the items that fit rise (Tables 2 and 5, pp. 496, 498).
  - The analytical correction is recommended: less negative bias for items with misfit than bootstrap and jackknife, although they remove more bias for items that fit (pp. 496, 500). A general cut-off may not be justified (p. 500); .05 is probably too high to find misfit in discrimination (p. 495).
  - Limits: binary items, short tests, normal latent variable, no test and no power. Table 4 does not agree with the population values of Table 2, and the text on p. 498 cites the value of item 3 in Table 5 as that of item 2.
- **Key sections / equations / pages:** definition (Eqs. 3–11, pp. 489–491); bias (pp. 491–492); corrections (Eqs. 22–29, pp. 492–493); Tables 1–7 (pp. 495–499); discussion (p. 500).

### [x] Kim, Cai & Kim (2026) — Cut-off values and predictive p-values for the RMSD
- **Relevance:** core: size (limits for the RMSD); reference without refitting; missing data.
- **File:** `sources/item_fit/kim_2026_rmsd_posterior_expectations.pdf`
- **Citation:** Kim, Y.-K., Cai, L., & Kim, Y. (2026). Evaluation of item fit with output from the EM algorithm: RMSD index based on posterior expectations. *Educational and Psychological Measurement*, 86(1), 156–190. https://doi.org/10.1177/00131644251369532
- **Type & length:** Methodological article with two simulation studies and an empirical example; 35 PDF pages (pp. 156–190). Published online in 2025. The online supplement is not in the PDF.
- **Used in:** `item_fit()`: the size of the RMSD that items that fit reach, and a test without refitting that is very conservative in short tests.
- **What to find here:**
  - RMSD: observed curve from the posterior probabilities of the last E-step, fitted 2PL curve, squared differences weighted by the normalized normal density (pp. 160–162); 81 nodes from −4 to 4 (p. 168). This is the usual posterior-weight RMSD.
  - Test by a "poor person's" posterior predictive check: 100 parameter vectors from a normal approximation, one replicated dataset each, statistic computed at the drawn vector (pp. 164, 168); no refit is described.
  - Study 1: 20, 40, 100 binary items, N = 500, 1,000, 5,000, 5, 10 or 20% items with monotone misfit (population RMSD above .05, pp. 166–168). Type I error .00–.08; power .23–.24 with N = 500 and 20 items, .97–1.00 with N = 5,000 (Table 1, p. 172).
  - Cut-offs from ROC curves (Youden's J) on the same simulated data: .025, .020, .013 for 20 items at N = 500, 1,000, 5,000; .051, .042, .028 for 100 items (Table 2, p. 174). False positives reach .18 and true positives .73 with N = 500 and 20 items (Table 1). A polynomial in N and test length predicts the cut-off (Tables 6–7, pp. 181–183).
  - Study 2: N = 10,000–50,000, 100–400 items, 0, 40 or 80% answers missing at random. Items that fit keep means of .004–.018; items with misfit shrink with missingness, to about .03 with 100 items and 80% missing (Tables 3–4, pp. 176–177).
  - Limits: binary items, 2PL, normal latent variable; ordinal items, nonmonotone curves and non-normality are not studied (p. 185).
- **Key sections / equations / pages:** RMSD (Eqs. 3–4, pp. 160–162); predictive check (Eqs. 5–7, pp. 163–164); cut-offs (pp. 164–165); Tables 1–2 (pp. 172, 174); Tables 3–5 (pp. 176–180); limitations (p. 185).

### [x] von Davier & Bezirhan (2023) — Robust detection of item misfit
- **Relevance:** context: size; RMSD of an item compared with those of the other items, for tests with many items.
- **File:** `sources/item_fit/von_davier_2023_robust_item_misfit_large_scale.pdf`
- **Citation:** von Davier, M., & Bezirhan, U. (2023). A robust method for detecting item misfit in large-scale assessments. *Educational and Psychological Measurement*, 83(4), 740–765. https://doi.org/10.1177/00131644221105819
- **Type & length:** Methodological article with a simulation study and an application; 26 PDF pages (pp. 740–765).
- **Used in:** `item_fit()`: an alternative to fixed limits for the RMSD, which flags items that are outliers among the items of a test.
- **Breakdown:** not yet; graded by its abstract and design.

### [x] Wells & Bolt (2008) — Nonparametric test of item fit
- **Relevance:** core: statistic; kernel smoothing (`RISE`).
- **File:** `sources/item_fit/wells_2008_nonparametric_goodness_of_fit_irt.pdf`
- **Citation:** Wells, C. S., & Bolt, D. M. (2008). Investigation of a nonparametric procedure for assessing goodness-of-fit in item response theory. *Applied Measurement in Education*, 21(1), 22–40. https://doi.org/10.1080/08957340701796464
- **Type & length:** Simulation study; 20 PDF pages (cover, then pp. 22–40).
- **Used in:** `item_fit()`: distance between a smoothed curve and the curve of the model with a bootstrap, against S-X² and G², by test length, N and share of items with misfit.
- **Breakdown:** not yet; graded by its abstract and design.

### [x] Buchholz & Hartig (2019) — RMSD for invariance of items of a short scale
- **Relevance:** context: values of the RMSD in a scale of 5 ordinal items; its subject is invariance over 50 groups.
- **File:** `sources/item_fit/buchholz_2019_rmsd_measurement_invariance.pdf`
- **Citation:** Buchholz, J., & Hartig, J. (2019). Comparing attitudes across groups: An IRT-based item-fit statistic for the analysis of measurement invariance. *Applied Psychological Measurement*, 43(3), 241–250. https://doi.org/10.1177/0146621617748323
- **Type & length:** Article with one simulation study; 10 PDF pages (pp. 241–250).
- **Used in:** `item_fit()`: values of the RMSD for a scale of 5 ordinal items, and how much less it reacts to slopes than to locations.
- **What to find here:**
  - RMSD: square root of the integral of the squared difference between observed and model curve, weighted by the density of the latent variable, one value per item and group (Eq. 3, p. 244). The article does not say how the observed curve is computed, how categories are combined, or whether the latent mean and variance are estimated per group.
  - Design: generalized partial credit model, 5 items with 4 categories, 50 groups, 1,000 persons, 100 replications; group means and SDs differ (Eqs. 4–7, p. 244). Only Item 1 is non-invariant: its location or its slope is drawn per group with SD 0, .25, .50, .75 or 1.00 (Table 1, p. 245). Equal item parameters are fitted in mdltm.
  - Invariant Item 1: RMSD .005–.047, median .018, 90th percentile .026 (Fig. 1 and Table 3, pp. 246–247).
  - Location, SD .25/.50/.75/1.00: median .030/.050/.073/.093; share above .1: .004/.136/.321/.451. Slope: median .021/.030/.045/.063; share above .1: .000/.025/.082/.165. At most .010 exceed the .30 of PISA 2015 (Table 3, p. 247).
  - The authors suggest .055 as a conservative cut-off: above the largest invariant value, it finds 80% of cases with location SD 1.00 and about 58% with slope SD 1.00; smaller violations are found less often (p. 248).
  - Limits: random non-invariance over all groups, not a few deviant groups (p. 248); no results for the four invariant items next to Item 1; one N and one test length; threshold differences not studied (p. 249).
- **Key sections / equations / pages:** RMSD (Eq. 3, p. 244); design (pp. 244–245); Tables 1–3 (pp. 245–247); cut-off and limits (pp. 248–249).

### [x] Köhler et al. (2021) — Semiparametric item curves with a group lasso
- **Relevance:** context: a method without a p-value that needs large samples.
- **File:** `sources/item_fit/kohler_2021_semiparametric_item_response_function.pdf`
- **Citation:** Köhler, C., Robitzsch, A., Fährmann, K., von Davier, M., & Hartig, J. (2021). A semiparametric approach for item response function estimation to detect item misfit. *British Journal of Mathematical and Statistical Psychology*, 74, 157–175. https://doi.org/10.1111/bmsp.12224
- **Type & length:** Methodological article with a simulation study; 19 PDF pages (pp. 157–175). The appendix with the generating parameters is not in the PDF.
- **Used in:** `item_fit()`: an alternative that selects items by a penalty; it gives no p-value and needs large samples.
- **What to find here:**
  - Logit of the curve = 2PL part plus quadratic B-splines (4 basis functions, knots −3, 0, 3), group lasso on the spline coefficients of each item, penalized EM (Eqs. 7–9, pp. 161–162; p. 164).
  - The penalty is chosen from .01 to .30 (step .01) by AIC, BIC or cross-validation; an item is flagged when its RMSD between the semiparametric and the 2PL curve exceeds .01, that is, when its spline part is not zero (pp. 164–165). No test, bootstrap or p-value.
  - 20, 60, 100 binary items, N = 500, 1,000, 5,000, 0, 10 or 30% items with misfit (3PL or a dip, population RMSD .05), 1,000 replications (pp. 163–164).
  - AIC: items that fit flagged at .000–.247, power .210–.996; at N = 500 and 20 items .018–.026 and .288–.289. Cross-validation has more power but flags up to .663 of the items that fit (Table 2, p. 166).
  - The RMSD from posterior weights stays below .05 for items with misfit in most cells (.014–.053) and kernel smoothing lies above it (.071–.208) (Table 4, p. 169); the semiparametric RMSD of detected items is .037–.084 (Table 3, p. 168).
  - Limits: binary items, normal latent variable, all other items fit perfectly; no comparison of level or power with S-X² or a tested RMSD (p. 171).
- **Key sections / equations / pages:** model and penalty (Eqs. 7–9, pp. 161–162); choice of penalty (pp. 162–165); design (pp. 163–165); Tables 2–4 (pp. 166–169); limitations (p. 171).

### [x] Liang, Wells & Hambleton (2014) — Nonparametric item fit (RISE)
- **Relevance:** core: statistic; factor that is not normal.
- **File:** `sources/item_fit/liang_2014_nonparametric_approach_item_fit.pdf`
- **Citation:** Liang, T., Wells, C. S., & Hambleton, R. K. (2014). An assessment of the nonparametric approach for evaluating the fit of item response models. *Journal of Educational Measurement*, 51(1), 1–17. https://doi.org/10.1111/jedm.12031 (not printed in the PDF).
- **Type & length:** Simulation study and an empirical example; 18 PDF pages (JSTOR cover, then pp. 1–17).
- **Used in:** `item_fit()`: distance between a smoothed and a parametric item curve with a parametric bootstrap, which kept its level with skewed abilities.
- **What to find here:**
  - RISE: root of the mean squared difference between kernel-smoothed and parametric curves at Q points (e.g., 100), averaged over K − 1 categories (Eq. 1, pp. 3–4). The parametric parameters are fitted to the smoothed curve (p. 3). The bandwidth, the kernel and the ability values used for smoothing are not stated.
  - Test: M datasets (e.g., 100) from those parameters with N(0, 1) abilities; curves are smoothed and parameters computed again in each; 95th percentile (pp. 4–6).
  - Design: mixed tests of 30 or 60 items (3PL, 2PL, five-category GPCM or GRM), N = 500, 2,000, 10,000, normal or skewed (±.95) abilities, 20% of items from empirical curves, 100 replications (pp. 6–9).
  - Type I error at α = .05: RISE .029–.053 (normal) and .026–.054 (skewed). PARSCALE G² reaches 1.000. S-X² is conservative under normality (.001–.064) and often far too high with skew, up to 1.000 (Tables 1, 3, 5, pp. 6, 8, 10).
  - Power at α = .05, normal: RISE .270–.369 (N = 500), .596–.910 (2,000), .998–1.000 (10,000); S-X² .010–.150, .053–.830, .969–1.000 (Table 2, p. 7).
  - Real data (42 items, N = 10,000): RISE flags 7, S-X² 8, G² 40 items; replacing them hardly changes the score distribution (Tables 7–8, pp. 13–14).
- **Key sections / equations / pages:** Eq. 1 and bootstrap pp. 3–6; Tables 1–6, pp. 6–12; consequences pp. 11, 13–14.

### [x] Sueiro & Abad (2011) — Posterior probabilities or kernel smoothing
- **Relevance:** core: statistic; posterior expectations against kernel smoothing.
- **File:** `sources/item_fit/sueiro_2011_posterior_probabilities_kernel_smoothing.pdf`
- **Citation:** Sueiro, M. J., & Abad, F. J. (2011). Assessing goodness of fit in item response theory with nonparametric models: A comparison of posterior probabilities and kernel-smoothing approaches. *Educational and Psychological Measurement*, 71(5), 834–848. https://doi.org/10.1177/0013164410393238
- **Type & length:** Simulation study; 15 PDF pages (pp. 834–848).
- **Used in:** `item_fit()`: the same distance between two curves, once with the posterior distribution and once with kernel smoothing, each with a bootstrap.
- **Breakdown:** not yet; graded by its abstract and design.

### [x] Kondratek (2022) — Wald test of item fit from posterior probabilities
- **Relevance:** core: statistic and reference without simulation; missing data.
- **File:** `sources/item_fit/kondratek_2022_item_fit_posterior_probabilities.pdf`
- **Citation:** Kondratek, B. (2022). Item-fit statistic based on posterior probabilities of membership in ability groups. *Applied Psychological Measurement*, 46(6), 462–478. https://doi.org/10.1177/01466216221108061
- **Type & length:** Methodological article with three simulation studies; 17 PDF pages (pp. 462–478). The online supplement is not in the PDF.
- **Used in:** `item_fit()`: an asymptotic test of one item without resampling; effect of the number of intervals on power.
- **What to find here:**
  - Quadratic form of observed minus expected proportions in intervals of the latent variable, persons weighted by the posterior probability of the interval; df = intervals − item parameters (Eqs. 5, 14–16, pp. 465–467). The estimation of the item parameters enters only through the df.
  - More intervals lower the power and in the end inflate the type I error (p. 470, Fig. 2, p. 471); one more interval than item parameters is recommended.
  - 10,000 replications, normal latent variable, 10, 20, 40 binary items, N = 500, 1,000, 2,000: type I error 3.7–5.1% (Table 1, p. 472); power above S-X² in all conditions (Tables 2–3, pp. 474–475).
  - Stone's statistic is especially useful for short tests, because its power hardly depends on their length (p. 475; numbers of Stone & Zhang, 2003).
  - Works with 50% of answers missing at random.
  - Limits: asymptotic normality is assumed, not proved; caution with very easy or hard items in small samples (p. 470).
- **Key sections / equations / pages:** statistic (Eqs. 4–12, pp. 465–466); estimated parameters (Eqs. 13–16, p. 467); intervals (Eqs. 18–19, p. 468); Tables 1–3 (pp. 472–475); limitations (pp. 476–477).

### [x] Liao, van Rijn & Sinharay (2025) — Item fit from generalized residuals
- **Relevance:** core: statistic and reference without simulation.
- **File:** `sources/item_fit/liao_2025_item_fit_generalized_residuals.pdf`
- **Citation:** Liao, X., van Rijn, P., & Sinharay, S. (2025). *An evaluation of item fit based on generalized residual item response functions* (Research Report No. RR-25-13). ETS. https://doi.org/10.64634/b68vz316
- **Type & length:** Research report with two simulation studies; 19 PDF pages (printed pp. 1–16).
- **Used in:** `item_fit()`: the statistic of Kondratek (2022) with a covariance that accounts for the estimated item parameters.
- **What to find here:**
  - Observed minus expected proportions in K intervals, quadratic form with df = K − item parameters (Eqs. 21–26, pp. 5–7).
  - Design: 2PL fitted, 20 and 40 binary items, N = 200, 500, 1,000, 3 or 5 intervals, 200 replications. Type I error 5.0–6.1% with 3 and 5.0–8.0% with 5 intervals (Table 1, p. 8).
  - Nearly the same type I error and power as the statistic without the correction (Tables 1–4).
  - Low power for data from a 3PL or 4PL model, because the 2PL adapts to them; a curve with local waves is hardly found with 3 intervals (4–9%, S-X² 7–33%) and better with 5 (7–69%) (Tables 2–4, pp. 11–13).
  - Limits: binary items, normal latent variable; no comparison with Stone's statistic or a bootstrapped RMSD.
- **Key sections / equations / pages:** known parameters (Eqs. 4–14, pp. 4–5); estimated parameters (Eqs. 15–26, pp. 5–7); Tables 1–4 (pp. 8–13); discussion (p. 14).

### [x] Haberman, Sinharay & Chon (2013) — Residuals of estimated item response functions
- **Relevance:** context: residuals at single points, no test of an item.
- **File:** `sources/item_fit/haberman_2013_item_fit_residuals_item_response_functions.pdf`
- **Citation:** Haberman, S. J., Sinharay, S., & Chon, K. H. (2013). Assessing item fit for unidimensional item response theory models using residuals from estimated item response functions. *Psychometrika*, 78(3), 417–440. https://doi.org/10.1007/s11336-012-9305-1
- **Type & length:** Methodological article with a simulation study and an application; 25 PDF pages (pp. 417–440 and one notice page).
- **Used in:** `item_fit()`: pointwise residual of the item curve with a standard error that accounts for estimated parameters.
- **What to find here:**
  - Residual at one point: ratio estimate of the curve (mean of the item score weighted by each person's estimated posterior density there) minus the fitted curve, divided by its standard error (Eqs. 36–38, 44, 49, pp. 422–424); for polytomous items one residual per category (Eqs. 57–64, pp. 427–428).
  - Standard error: the weighted residual of each person minus its projection on that person's score vector, with the information estimated from outer products of the scores (Eqs. 46–48, p. 424); asymptotically N(0, 1). The plot has a pointwise 95% band (p. 425).
  - No summary statistic per item and no correction for many points or items; a chi-square summary is left for later work (p. 438).
  - Design: 10, 20, 40 items (70% binary, 30% with three categories), N = 500, 1,000, 4,000, 100 replications, normal latent variable, residuals at 30 points from -3 to 3 (pp. 428–430).
  - Proportion of significant residuals at nominal 5% without misfit: .04–.17, worse for long tests and at extreme points; .06 with 40 items and N = 20,000 (Table 2, p. 430; p. 431; Fig. 2, p. 431).
  - Power per point (counted as |residual| > 2) is .11–.56; .11–.17 for a 3PL/GPCM generator fitted by 2PL/GPCM (Table 3, p. 432). Little power against two dimensions correlated .7 or more (numbers not shown, p. 433).
  - Real English test (2PL and GPCM, 70 items, N about 2,000): many items with significant residuals, some near 10 in absolute value (pp. 433–437). For large samples the authors advise judging practical significance (pp. 436–438).
- **Key sections / equations / pages:** known parameters (Eqs. 10–18, pp. 420–421); estimated parameters (Eqs. 36–50, pp. 423–425); polytomous (pp. 426–428); Tables 2–3 (pp. 430, 432); application (pp. 433–437); limits (pp. 437–439).

### [x] Glas (1999) — Lagrange multiplier tests for the 2PL and nominal response model
- **Relevance:** core: statistic; score tests of one item.
- **File:** `sources/item_fit/glas_1999_modification_indices_2pl_nominal.pdf`
- **Citation:** Glas, C. A. W. (1999). Modification indices for the 2-PL and the nominal response model. *Psychometrika*, 64(3), 273–294. https://doi.org/10.1007/BF02294296 (not printed in the PDF)
- **Type & length:** Methodological article with a data example and a small simulation; 22 PDF pages (pp. 273–294).
- **Used in:** `item_fit()`: score tests of the form of an item curve that need only the fitted model.
- **What to find here:**
  - The score of the observed data is the posterior expectation of the complete-data score, summed over persons (Eq. 5, p. 275; Eqs. 21–24, p. 278); basis of the statistics from the posterior distribution.
  - LM = h'W⁻¹h with W corrected for the estimated parameters (Eqs. 14–16, pp. 276–277), chi-square distribution.
  - Test of the curve: slope and location of the item may differ between groups by the sum score of the other items (Eqs. 17–19, pp. 277–278). No smooth alternative, e.g. a quadratic term, is considered.
  - Simulation: 9 binary items, N = 1,000, 100 replications, α = .10: rejection .09–.11 without violation; .95–.97 with both parameters shifted by .25, .72–.77 with the slope shifted by .50 (Tables 8–9, pp. 290–292).
  - Limits: the kind of violation cannot be told from the tests (p. 291); normal latent variable.
- **Key sections / equations / pages:** LM test (Secs. 2–3, pp. 275–277); item curve (Sec. 4, pp. 277–279); local independence (Sec. 5, pp. 279–281); example (Sec. 8, pp. 284–288); simulation (Sec. 9, pp. 290–292).

### [x] Glas & Suárez-Falcón (2003) — Item-fit statistics for the 3PL model compared
- **Relevance:** core: statistic; several items with misfit.
- **File:** `sources/item_fit/glas_2003_item_fit_three_parameter_logistic.pdf`
- **Citation:** Glas, C. A. W., & Suárez Falcón, J. C. (2003). A comparison of item-fit statistics for the three-parameter logistic model. *Applied Psychological Measurement*, 27(2), 87–106. https://doi.org/10.1177/0146621602250530
- **Type & length:** Simulation study; 20 PDF pages (pp. 87–106).
- **Used in:** `item_fit()`: items with misfit make items that fit be flagged, above all in short tests.
- **What to find here:**
  - LM test with 5 or 9 groups by the score of the other items (Eqs. 8–10, p. 90), S-G² and Q1-G².
  - Design: 10, 20, 40 binary items, N = 500, 1,000, 4,000, misfit of size .25 or .50 in 10% or 20% of the items (p. 93).
  - Type I error without misfit: LM .04–.11, S-G² .05–.08, Q1-G² up to .99 (Table 1, p. 94).
  - With misfitting items, items that fit are flagged often: 10 items, 20% with misfit .50, N = 1,000: .39 (LM, 5 groups), .58 (9 groups), .13 (S-G²); N = 4,000: .78, .99, .23 (Tables 2–5, pp. 95–98). The authors attribute it to bias of the estimates of these items (p. 97).
  - Limits: normal latent variable; text and tables disagree on 5 against 9 groups (p. 96).
- **Key sections / equations / pages:** LM test (Eqs. 4–10, pp. 89–91); S statistics (pp. 91–92); Tables 1–5 (pp. 94–98); local independence (pp. 98–103, Tables 6–10); conclusions (pp. 103–104).

### [x] Louis (1982) — Observed information with the EM algorithm
- **Relevance:** context: formula of the score, needed only if a score test is chosen.
- **File:** `sources/item_fit/louis_1982_observed_information_em_algorithm.pdf`
- **Citation:** Louis, T. A. (1982). Finding the observed information matrix when using the EM algorithm. *Journal of the Royal Statistical Society: Series B (Methodological)*, 44(2), 226–233. https://doi.org/10.1111/j.2517-6161.1982.tb01203.x (not printed in the PDF).
- **Type & length:** Methodological article; 9 PDF pages (JSTOR cover, then pp. 226–233).
- **Used in:** `item_fit()`: the score and the observed information of a latent variable model from quantities of the complete data, e.g. for a score test of one item.
- **What to find here:**
  - Score of the observed data = conditional expectation of the complete-data score given the observed data; it is zero at the maximum likelihood estimate (Eq. 3.1, p. 227).
  - Observed information = E(complete-data information) − E(SSᵀ) + S*S*ᵀ, all expectations given the observed data (Eq. 3.2, p. 227).
  - Short form: information of the complete data minus the information lost, I_Y = I_X − I_{X|Y} (Eq. 3.3, p. 227).
  - Independent cases: sums over persons with cross-products of the individual scores (Eqs. 3.1′ and 3.2′, p. 228).
  - Examples: a multinomial model (377.5 = 435.3 − 57.8, p. 229) and a mixture of two normals (p. 230). No item response or factor model and no test statistic.
- **Key sections / equations / pages:** Eqs. 3.1–3.3 (p. 227); Eqs. 3.1′, 3.2′, 3.4 (p. 228); derivation (Appendix, p. 232).

### [x] Rayner, Thas & Best (2009) — Smooth tests of goodness of fit
- **Relevance:** context: theory of smooth tests, needed only if one is chosen.
- **File:** `sources/item_fit/rayner_2009_smooth_tests_goodness_of_fit_2ed.pdf`
- **Citation:** Rayner, J. C. W., Thas, O., & Best, D. J. (2009). *Smooth tests of goodness of fit: Using R* (2nd ed.). John Wiley & Sons (Asia). ISBN 978-0-470-82442-9 (DOI not printed in the PDF).
- **Type & length:** Monograph; 290 PDF pages. Printed page numbers are not a fixed offset from PDF pages. Read in part (see the chapters below).
- **Used in:** `item_fit()`: theory of the smooth score test behind a statistic that projects item residuals on Hermite polynomials of orders 2 to 4.
- **What to find here:**
  - Smooth test of order k: the null density is multiplied by the exponential of a combination of k functions that are orthonormal under it; the score statistic is the sum of k squared standardized sums, asymptotically chi-square with k df (Theorem 4.2.2, pp. 56-59).
  - Estimated parameters change the covariance of the score (Theorems 6.1.3-6.1.4, pp. 99-101). For the normal distribution with ML estimates, orders 1 and 2 vanish and the statistic is the sum of squared Hermite components from order 3 (pp. 102-103).
  - Components are not diagnostic: the variance of component r depends on moments up to 2r (p. 59). Rescaled components need samples that rarely occur in practice (pp. 189-198).
  - Order: low fixed orders, up to about 4, with a look at the components (pp. 60-61); higher orders dilute power (p. 59). Data-driven choice by BIC needs simulated critical values (pp. 60-61, 101-102).
  - P-values by parametric bootstrap are recommended because convergence to chi-square is slow (pp. 61, 104, 223; Appendix B, p. 247).
  - Limits: independent observations from one distribution; nothing on latent variables, and no smooth test for conditional or regression models in the parts read or found by text search.
- **Key sections / equations / pages:** Neyman and order (4.1-4.3, pp. 53-61); partition of Pearson's X² and class construction (5.1-5.5, pp. 65-89); nuisance parameters and normality (6.1-6.2, pp. 95-109; Table 6.1, p. 104); categorized composite null (7.1-7.2, pp. 137-143); diagnostic components (9.5, pp. 189-198); data-driven tests (10.4, pp. 211-218); bootstrap (p. 223; Appendix B, p. 247); polynomial recurrence (Appendix A, pp. 243-246).

### [x] Ranger & Kuhn (2012) — Information matrix test of item fit
- **Relevance:** core: statistic; 5 items; several items with misfit.
- **File:** `sources/item_fit/ranger_2012_information_matrix_test.pdf`
- **Citation:** Ranger, J., & Kuhn, J.-T. (2012). Assessing fit of item response models using the information matrix test. *Journal of Educational Measurement*, 49(3), 247–268. https://doi.org/10.1111/j.1745-3984.2012.00174.x (not printed in the PDF)
- **Type & length:** Methodological article with four simulation studies and two data examples; 23 PDF pages (JSTOR cover, then pp. 247–268).
- **Used in:** `item_fit()`: a statistic for one item that needs only score and second derivatives of the fitted model, with a chi-square reference and no refit.
- **What to find here:**
  - At the true model, the mean of the outer product of the score vector plus the Hessian is zero (Eqs. 2–3, p. 250). Chosen elements r form T = n r'Σ⁻¹r, with Σ from Lancaster (1984), chi-square with df = number of elements (Eqs. 4–5, p. 251). For one item: one diagonal element, intercept (IM3) or discrimination (IM4), df = 1 (Eq. 11, p. 255). Off-diagonal elements test item pairs (IM7, IM8).
  - Expectations in Σ use 10,000 (20 items) or 50,000 (50 items) response patterns simulated from the estimates (p. 256). No bootstrap and no refit of the model.
  - Design: 2PL fitted (R package ltm), normal latent variable, 5, 20, 50 binary items, 500 samples, N = 250, 1,000 (5,000 only without misfit). Misfit: testlet factors, a non-monotone curve, or an upper asymptote of .7, in 20% of the items for the two curve studies (pp. 255–262). Competitors: S-X², the score test S2 of Czado (1994) for a link whose two tails may each differ from the logistic curve (Eq. 7, p. 253; p. 255; df = 2), and a score test of local dependence.
  - Type I error of the item tests at α = .05, averaged over items: .05–.06 for S-X², S2, IM3, IM4 in all nine cells (Table 1, p. 257).
  - Non-monotone curve (Table 3, p. 261): IM3 has power .69 (5 items, N = 250) to 1.00; IM4 only .17–.73. Items that fit are flagged at up to .33 (S2), .30 (S-X²), .23 (IM3) at α = .05; next to one misfitting item among 5, N = 1,000, at .25, .15 and .23.
  - Upper asymptote (Table 4, p. 263): all item tests are weak with 5 items (.05–.17) and at N = 250 (.06–.28); at N = 1,000 with 20 or 50 items S2 .76–.81, IM4 .71–.81, IM3 .61, S-X² .38–.60.
  - Limits: binary 2PL only (polytomous and multidimensional models are only said to be possible, p. 265); no non-normal latent variable; unstable with extreme discriminations (p. 252).
- **Key sections / equations / pages:** test (Eqs. 1–5, pp. 250–251); item versions (Eq. 11, p. 255); design (pp. 255–262); Tables 1–5 (pp. 257–264).

### [x] Ranger & Much (2020) — Hausman test of item fit
- **Relevance:** core: statistic and reference without simulation.
- **File:** `sources/item_fit/ranger_2020_hausman_test_irt_fit.pdf`
- **Citation:** Ranger, J., & Much, S. (2020). Analyzing the fit of IRT models with the Hausman test. *Frontiers in Psychology*, 11, 149. https://doi.org/10.3389/fpsyg.2020.00149
- **Type & length:** Methodological article with a simulation study; 14 PDF pages.
- **Used in:** `item_fit()`: a test of one item and of the whole model from the difference between two estimates of the parameters.
- **Breakdown:** not yet; graded by its abstract and design.

### [x] Orlando & Thissen (2000) — S-X²
- **Relevance:** core: statistic; the source of S-X².
- **File:** `sources/item_fit/orlando_2000_likelihood_based_item_fit.pdf`
- **Citation:** Orlando, M., & Thissen, D. (2000). Likelihood-based item-fit indices for dichotomous item response theory models. *Applied Psychological Measurement*, 24(1), 50–64. https://doi.org/10.1177/01466216000241003 (not printed in the PDF)
- **Type & length:** Methodological article with a simulation; 15 PDF pages (pp. 50–64).
- **Used in:** `item_fit()`: definition of S-X², which groups persons by the sum score instead of an estimate of the latent variable.
- **What to find here:**
  - S-X² over the scores 1 to n − 1 (Eq. 13, p. 54) with expected proportions from the Lord–Wingersky recursion (Eqs. 6–12, pp. 53–54); score groups are merged from both ends until every expected count is at least 1; df = groups − item parameters (p. 56; not derived, p. 52).
  - N = 1,000, 10, 40, 80 binary items, 100 replications: type I error .04–.07; power .46–.58 for a 1PL model fitted to 2PL or 3PL data, .11–.13 for a 2PL model fitted to 3PL data (Table 1, p. 57). Q1 rejects .95–.97 with 10 items.
  - Limits: one sample size, binary items.
- **Key sections / equations / pages:** recursion and expected proportions (pp. 53–54); merging (p. 56); Tables 1–2 (pp. 57, 59); limits (pp. 62–63).

### [x] Orlando & Thissen (2003) — S-X² with one nonlogistic item
- **Relevance:** core: statistic; does the worst item come first?.
- **File:** `sources/item_fit/orlando_2003_further_investigation_s_x2.pdf`
- **Citation:** Orlando, M., & Thissen, D. (2003). Further investigation of the performance of S-X²: An item fit index for use with dichotomous item response theory models. *Applied Psychological Measurement*, 27(4), 289–298. https://doi.org/10.1177/0146621603027004004 (Crossref; the PDF prints 10.1177/0146621603253011)
- **Type & length:** Simulation study; 10 PDF pages (pp. 289–298).
- **Used in:** `item_fit()`: S-X² against Yen's Q1 when a single item of a short or long test has a wrong curve.
- **What to find here:**
  - Design: 3PL fitted in MULTILOG; 10, 40, 80 binary items; N = 500, 1,000, 2,000; one atypical item per test (dip, upper asymptote of .7, or mid-range plateau; Eqs. 1–3, pp. 290–293); 100 replications of 27 conditions (p. 293).
  - Results are shown only as ROC curves for false alarm rates from 0 to .1 (Figs. 2–4, pp. 294–296). No rejection rates at a nominal level are reported.
  - S-X² generally improves with N and test length. The plateau item is hardly found with 10 items at any N, or with N = 500 (p. 295).
  - Q1 (10 bins on point estimates of θ) is near chance with 10 items. It does better than S-X² with 80 items and N = 500 (pp. 296–297).
  - The atypical item has the largest S-X²/df of a 10-item test in 56%, 66% and 66% of tests (Q1: 8, 9, 12%) (Table 1, p. 297). The authors mention removing the worst item and refitting, but do not study it (p. 296).
  - Limits: one version of each atypical item, no 20-item test, binary items; θ normal in the choice of the item parameters (pp. 293, 297–298).
- **Key sections / equations / pages:** atypical items (Eqs. 1–3, pp. 290–293); design (p. 293); Figs. 2–4 (pp. 294–296); Table 1 (p. 297).

### [x] Han, Sinharay, Johnson & Liu (2023) — Standardized S-X² (Rao–Robson)
- **Relevance:** core: reference of S-X².
- **File:** `sources/item_fit/han_2023_standardized_s_x2.pdf`
- **Citation:** Han, Z., Sinharay, S., Johnson, M. S., & Liu, X. (2023). The standardized S-X² statistic for assessing item fit. *Applied Psychological Measurement*, 47(1), 3–18. https://doi.org/10.1177/01466216221108077
- **Type & length:** Method article with simulation and a real example; 16 PDF pages (pp. 3–18).
- **Used in:** `item_fit()`: an analytic correction of the reference of a grouped chi-square statistic for estimated item parameters.
- **What to find here:**
  - S-X² uses marginal ML estimates from the ungrouped data, so it has no known asymptotic distribution (Chernoff–Lehmann); it is stochastically larger than the assumed chi-square, that is liberal (Eq. 8, pp. 6–7).
  - Corrected statistic $v^\top \Sigma^{-1} v$, with $\Sigma \approx I_K + 2 A_0 B_0^{-1} A_0^\top + A_0 \Sigma_{\hat\eta} A_0^\top$ (Eqs. 23–24, p. 10); $A_0$ holds scaled derivatives of the expected proportions with respect to the item's parameters, $B_0$ is the Hessian of the grouped log-likelihood, $\Sigma_{\hat\eta}$ the covariance of the item estimates. Reference: chi-square with J − 1 df.
  - Design: Rasch, 2PL, 3PL; 10, 20, 40 binary items; N = 500, 1,000, 2,000, 4,000; 100 replications; misfit only by fitting a too simple model (p. 11).
  - Level at .05, 2PL only (Table 1, p. 7): S-X² .051–.092 (highest with 10 items and N = 500), corrected .035–.054 (.035–.044 with 10 items).
  - Power (Table 2, p. 12): the corrected statistic is never higher; it loses up to .14 (3PL data, Rasch model, 10 items, N = 4,000: .68 against .82). Both stay at .15 or less for 3PL data fitted with the 2PL. No size-corrected power.
  - Real test, 46 items, N = 2,000: flagged by S-X² / corrected: Rasch 33/31, 2PL 18/12, 3PL 6/3 (Table 3, p. 13). Limits: dichotomous, unidimensional, normal ability only (p. 14).
- **Key sections / equations / pages:** Eqs. 3–5 (p. 5), 8 (p. 6), 23–24 (p. 10); Tables 1–3 (pp. 7, 12, 13).

### [x] Kang & Chen (2008) — S-X² for polytomous items
- **Relevance:** core: statistic; ordinal items; 5 items.
- **File:** `sources/item_fit/kang_2008_generalized_s_x2_polytomous.pdf`
- **Citation:** Kang, T., & Chen, T. T. (2008). Performance of the generalized S-X² item fit index for polytomous IRT models. *Journal of Educational Measurement*, 45(4), 391–406. https://doi.org/10.1111/j.1745-3984.2008.00071.x (the PDF, a JSTOR copy, does not print the DOI)
- **Type & length:** Simulation study; 17 PDF pages (JSTOR cover, then pp. 391–406).
- **Used in:** `item_fit()`: form of S-X² for ordinal items, the usual competitor (`sx2` in `dev/simulations/item-fit-statistics/`).
- **What to find here:**
  - Definition with the expected proportions from the score distributions with and without the item (Eqs. 5–6, p. 394). Scores 0 and F are left out; scores below the maximum Z of the item are pooled into Z, those above F − Z into F − Z; within a score group neighbouring categories are merged until every expected count is at least 1 (p. 396; the order is not specified); df = cells − groups − item parameters.
  - Design: rating scale, partial credit and generalized partial credit model, 5, 10, 20 items with 5 categories, N = 500 to 5,000, 100 replications (pp. 396–398).
  - Type I error .040–.065, but .095–.126 for 20 items and N = 500 (Table 2, p. 399). Power .25–.98, rising with N (Table 3, p. 400).
  - Limits: in the power conditions the whole test follows another model; normal latent variable, others named as future work (p. 403); the graded response model is not studied.
- **Key sections / equations / pages:** S-X² (Eqs. 3–6, pp. 393–394); example (Table 1, p. 395); merging and df (p. 396); Tables 2–3 (pp. 399–401); conclusions (p. 403).

### [x] Kang & Chen (2011) — Generalized S-X² for the graded response model
- **Relevance:** core: statistic; ordinal items; 5 items; factor that is not normal.
- **File:** `sources/item_fit/kang_2011_generalized_s_x2_graded_response.pdf`
- **Citation:** Kang, T., & Chen, T. T. (2011). Performance of the generalized S-X² item fit index for the graded response model. *Asia Pacific Education Review*, 12, 89–96. https://doi.org/10.1007/s12564-010-9082-4
- **Type & length:** Simulation study; 8 PDF pages (pp. 89–96).
- **Used in:** `item_fit()`: level and power of S-X² for ordinal items, 5 to 20 items, normal and uniform latent variable.
- **What to find here:**
  - S-X² sums over total-score groups and categories; cells with expected frequency below 1 are merged over adjacent categories; df = (F − 2Z + 1)Z − m − C, with F the maximum total score, Z the item maximum, m item parameters, C merged cells (Eqs. 1–2, p. 90).
  - Type I error design: 5, 10, 20 items; N = 500, 1,000, 2,000; 3 or 5 categories; θ from N(0,1) or U(−3,3); 100 replications (pp. 90–91).
  - Level .030–.078 with normal θ except .203 (20 items, 5 categories, N = 500); .036–.225 with uniform θ (Table 1, p. 93).
  - Power for one step-function item (5 categories, normal θ): 5 items .11 and .18 at N = 500 and 1,000; 10 items .28 and .32; 20 items .83 at N = 1,000 (Table 2, p. 93).
  - An item driven by an uncorrelated second factor is flagged at .05–.13 up to N = 2,000 (Table 2, p. 93) and needs N = 20,000 for about .74 (Table 5, p. 96).
  - Limits: one misfitting item; no power for non-normal θ; estimation by marginal maximum likelihood only (pp. 92, 95–96).
- **Key sections / equations / pages:** statistic (Eqs. 1–2, p. 90); design (pp. 90–92); Tables 1–2 (p. 93); Table 5 (p. 96); limitations (pp. 95–96). Table 1 marks .064 as outside an interval of .031–.069; the text (p. 94) gives .650 where Table 2 has .640.

### [x] Ranger & Brauer (2022) — Variants and residuals of the generalized S-X²
- **Relevance:** core: reference without simulation; ordinal items; 5 items.
- **File:** `sources/item_fit/ranger_2022_generalized_s_x2_variants_residuals.pdf`
- **Citation:** Ranger, J., & Brauer, K. (2022). On the generalized S − X²-test of item fit: Some variants, residuals, and a graphical visualization. *Journal of Educational and Behavioral Statistics*, 47(2), 202–230. https://doi.org/10.3102/10769986211050304
- **Type & length:** Methodological article with a small simulation study and an example; 29 PDF pages (pp. 202–230). The online appendices are not in the PDF.
- **Used in:** `item_fit()`: sums of squared residuals with a moment-matched reference distribution, an alternative to simulation; a plot of surrogate residuals.
- **What to find here:**
  - S-X²: observed and expected counts of each category by sum score, referred to chi-square with M(S − 2M + 1) − (M + 1) df on heuristic grounds (Eq. 4, p. 207; M = highest category, S = highest sum score).
  - LI test: sum of squared differences of observed and expected joint counts of score and category (Eq. 5, p. 208). S-R²: the same for the S-X² residuals, whose covariance comes from the delta method (Eqs. 7–8, pp. 209–210). Both are referred to a gamma distribution matched to the eigenvalues of the covariance matrix (Eqs. 6, 9).
  - Level: graded response model, five categories, 5, 10, 20 items, N = 125, 250, 1,000, 1,000 replications, normal trait. At 5%, S-R² .043–.059 and LI .048–.061 without merging cells; S-X² .068–.126 without merging, .045–.076 with expected counts of at least 1, .052–.383 with at least 5 (Table 1, p. 214).
  - Power: 10 items, N = 1,000, items 3 and 8 misfit. Heteroscedastic latent response: S-X² .324, S-R² .232, LI .206 (merged cells; Table 2, p. 217). Non-monotone curve: LI .418, S-R² .283, S-X² .146; the fitting items are flagged at .103, .058 and .057 (Table 3, p. 220). The text on p. 221 gives .393 for S-R², which is the value at the 10% level in Table 3.
  - Plot: surrogate (augmented) logistic residuals and their squares against the sum of the other items, with a loess curve and the expected value; no confidence limits (pp. 210–212; Figs. 3, 5, 6). Wald tests of single residuals are pointwise (Figs. 1, 2, 4).
  - Limits: power from one test length and one N; no correction for multiple testing (p. 217); no single variant is named as the recommendation.
- **Key sections / equations / pages:** S-X² (pp. 205–207); LI and S-R² (Eqs. 5–9, pp. 208–210); plot (pp. 210–212); Tables 1–3 (pp. 214, 217, 220); example (pp. 221–225); discussion (pp. 225–226).

### [x] Zhang & Stone (2008) — S-X² for multidimensional IRT models
- **Relevance:** core: several factors.
- **File:** `sources/item_fit/zhang_2008_item_fit_multidimensional_irt.pdf`
- **Citation:** Zhang, B., & Stone, C. A. (2008). Evaluating item fit for multidimensional item response models. *Educational and Psychological Measurement*, 68(2), 181–196. https://doi.org/10.1177/0013164407301547
- **Type & length:** Simulation article; 16 PDF pages (pp. 181–196).
- **Used in:** `item_fit()`: grouping by a total score with several factors, and what cross-loadings do to the level of such a test.
- **What to find here:**
  - Persons are grouped by the total score of all items (both dimensions together); expected proportions are integrated over a bivariate normal trait (Eqs. 5–7, pp. 184–185); df = score groups − item parameters (3 per item).
  - Design: compensatory two-dimensional 2PL, binary items, 20 or 40 items, N = 500, 1,000, 4,000, correlation 0, .3, .6, .9, 100 replications; items mostly on one dimension (angle 0–20°) or clearly on both (20–45°); NOHARM estimation (pp. 183–188).
  - Level at 5%: .05–.09 with approximate simple structure, one cell .14 (Table 1, p. 189); .05–.43 with complex structure, rising with correlation and N (Table 2, p. 190).
  - Power for one item with a dip in the curve, simple structure: .31–.80 at N = 500, .70–.99 at 1,000, 1.00 at 4,000; lowest at correlation 0 (Table 3, p. 191). For ignored guessing: .08–.30 at N = 500, .14–.30 at 1,000 (Table 5, p. 192). Complex structure (Tables 4, 6) uses cut-offs from ROC analysis, so it is not comparable.
  - With one misfitting item, the fitting items of the 20-item test are rejected at up to .19 (dip) and .22 (guessing) at N = 4,000 (Tables 3, 5).
  - Limits: no wrong assignment of items to dimensions, only two dimensions, one misfitting item, normal traits (p. 194).
- **Key sections / equations / pages:** statistic (pp. 184–185); design and misfit (pp. 185–186); Tables 1–6 (pp. 189–193); discussion (pp. 192–194).

### [x] Li & Rupp (2011) — S-X² for full-information bifactor models
- **Relevance:** context: what S-X² does not show if the structure of the factors is wrong.
- **File:** `sources/item_fit/li_2011_s_x2_bifactor_models.pdf`
- **Citation:** Li, Y., & Rupp, A. A. (2011). Performance of the S − χ² statistic for full-information bifactor models. *Educational and Psychological Measurement*, 71(6), 986–1005. https://doi.org/10.1177/0013164410392031
- **Type & length:** Simulation study; 20 PDF pages (pp. 986–1005).
- **Used in:** `item_fit()`: what S-X² sees when the number or structure of factors is wrong.
- **What to find here:**
  - Total-score groups; expected proportions integrate the item curve and the score likelihoods over all factors (Eqs. 5–8, pp. 991–992); df = score categories − item parameters (p. 997).
  - Design: binary 2PL items, 40 or 80 items on two factors (bifactor: general plus two group factors), N = 1,000 or 4,000, normal factors, 100 replications, IRTPRO with marginal maximum likelihood (pp. 992–996).
  - Level at α = .05, averaged over items: .05–.09 for the simple-structure model and .06–.10 for the bifactor model (Tables 5–6, p. 997).
  - A one-factor model is rejected at .99–1.00 with uncorrelated factors, .10–.33 with r = .4 and .10–.13 with r = .8; for bifactor data .94–1.00 only if group slopes exceed general slopes, else .11–.17 (Tables 7–8, p. 998).
  - The simple-structure and bifactor models are hardly told apart: .11–.25 (Tables 9–10, pp. 999–1000).
  - Limits: long tests, large N, results only averaged over items, no misfit of a single item (p. 1004).
- **Key sections / equations / pages:** Eqs. 5–8 (pp. 991–992); design (Tables 1–4, pp. 992–996); Tables 5–10 (pp. 997–1000). A summary on p. 999 names the wrong column of Table 8; Table 2 lists two of the three slope structures.

### [x] Zhang, Wang & Tao (2018) — Item fit for second-order models
- **Relevance:** core: several factors (second-order model).
- **File:** `sources/item_fit/zhang_2018_item_fit_higher_order_irt.pdf`
- **Citation:** Zhang, X., Wang, C., & Tao, J. (2018). Assessing item-level fit for higher order item response theory models. *Applied Psychological Measurement*, 42(8), 644–659. https://doi.org/10.1177/0146621618762740
- **Type & length:** Simulation study; 16 PDF pages (pp. 644–659).
- **Used in:** `item_fit()`: Q1, G², S-X² and S-G² in a model with a second-order factor, by share of items with misfit and with a wrong structure of the factors.
- **Breakdown:** not yet; graded by its abstract and design.

### [x] Su, Wang & Weiss (2021) — S-X² for the multidimensional graded response model
- **Relevance:** core: several factors; ordinal items.
- **File:** `sources/item_fit/su_2021_s_x2_multidimensional_graded_response.pdf`
- **Citation:** Su, S., Wang, C., & Weiss, D. J. (2021). Performance of the S-χ² statistic for the multidimensional graded response model. *Educational and Psychological Measurement*, 81(3), 491–522. https://doi.org/10.1177/0013164420958060
- **Type & length:** Simulation study; 32 PDF pages (pp. 491–522).
- **Used in:** `item_fit()`: level of S-X² for ordinal items with several factors, and why it breaks with many summed-score groups.
- **What to find here:**
  - S-X² by summed score, with the Lord–Wingersky recursion and integration over the factors (Eqs. 5–7, p. 498). flexMIRT; marginal ML by EM, 21 quadrature points (p. 499). Score groups are collapsed when an expected frequency is below 1 (p. 499). The printed df is S − K_j − q_j (p. 498).
  - Design: 3 factors, simple structure, 4 categories, 30, 60 or 90 items, N = 500 or 2,000, factor correlation .5 or .7, normal factors, 100 replications (pp. 500–502).
  - Level at .05 when the model is right (Table 2, p. 504): .10–.11 (30 items, N = 500), .06–.07 (30, 2,000), .31–.39 (60, 500), .08–.12 (60, 2,000), .66–.72 (90, 500), .13–.14 (90, 2,000). With N = 5,000 or 10,000, .05–.09 (Table 7, p. 515). The authors blame sparse score groups and rule out errors of the item estimates (pp. 514–515).
  - All items misfit: detection at .05 is .19–.71 for bifactor data (Table 4, p. 505). For partial credit data and for equal slopes it rises mostly together with the false positive rate (Figs. 2–3, pp. 506–507). It is high for reordered categories (Fig. 4, p. 508).
  - 10% of items misfit: unequal category slopes are hardly detected (Fig. 6, p. 512), reordered categories almost always (Fig. 7, p. 513). The items that fit are flagged at most .02 more often than without misfit, and up to .18 less often with one reordering (Tables 2, 5, 6, pp. 504, 510–511; our comparison).
  - Separate unidimensional models per subscale (10, 20, 30 items), one reordering only: false positive rate at .05 of .04–.11, detection 1.00 (Table 8, p. 517). Smallest tests: 30 items in total, or 10 per subscale.
- **Key sections / equations / pages:** Eqs. 5–7 (p. 498); Table 2 (p. 504); Tables 5–6 (pp. 510–511); Tables 7–8 (pp. 515, 517).

### [x] Zhang & Wang (2022) — Item fit with missing responses
- **Relevance:** core: missing data.
- **File:** `sources/item_fit/zhang_2022_item_fit_missing_data.pdf`
- **Citation:** Zhang, X., & Wang, C. (2022). Modified item-fit indices for dichotomous IRT models with missing data. *Applied Psychological Measurement*, 46(8), 705–719. https://doi.org/10.1177/01466216221125176
- **Type & length:** Methodological article with a simulation study; 15 PDF pages, pp. 705–719. The online supplement is not in the PDF.
- **Used in:** `item_fit()`: score-based statistics break down when responses are missing.
- **What to find here:**
  - M_impute-X² and -G²: S-X² and S-G² on data completed by imputation: person mean (SI), two-way with error (TW-E), corrected item-mean with error (CIMS-E) or response function (RF); df = I − 1 − m (Eqs. 4–6, pp. 708–710).
  - Design: MCAR only; 1, 10, 20% missing; 10 or 40 binary items; N = 500, 1,000; 10 or 40% misfitting items; five kinds of misfit; 500 replications (pp. 710–711, Table 1).
  - Unmodified S-X² with 40 items: false positive rate .425–.999 at 10% missing and 1 at 20%. Q1 with 10 items: .119–.984 (Table 3, p. 714).
  - Modified indices: .034–.098 with 40 items, but .051–.269 with 10 items (Table 3). Detection with 10 items is .04–.76 (Table 4, p. 715).
  - Tables 3–4 show in each cell the imputation method with the smallest false positive rate, without naming it, so these rates are optimistic. TW-E is recommended; Q1 and G² also for long tests (pp. 713, 716).
- **Key sections / equations / pages:** Eqs. 4–6, pp. 708–709; design pp. 710–711; Tables 3–4, pp. 714–715.

### [x] Lee & Jung (2026) — Residual-based fit statistics with non-responses
- **Relevance:** context: missing data; its tables of results are not in the PDF.
- **File:** `sources/item_fit/lee_2026_residual_fit_statistics_non_responses.pdf`
- **Citation:** Lee, M., & Jung, J. (2026). Evaluation of residual-based fit statistics for item response theory models in the presence of non-responses. *Educational and Psychological Measurement*, 86(3), 602–626. https://doi.org/10.1177/00131644251393444
- **Type & length:** Simulation study; 25 PDF pages (pp. 602–626). The supplement with the tables of results is not in the PDF.
- **Used in:** `item_fit()`: what deletion of incomplete answers does to the level of fit statistics under missingness at random.
- **What to find here:**
  - Statistics: M2* (called M2; Eq. 4, p. 605), S-X² (Eqs. 5–6, p. 606), LD X² of item pairs (Eqs. 7–8, p. 607). Defaults: S-X² uses listwise deletion in flexMIRT and mirt; M2 pairwise (flexMIRT) or listwise (mirt); LD pairwise (Table 1, p. 608).
  - Design (pp. 610–611): 21 items with 2 or 3 categories, 2PL or graded model, N = 1,000 and 3,000, 1,000 replications. Missing at random only: three items lost together by 15% or 30% of persons, more often those with low scores on the other 18. Misfit: 1PL fitted to 2PL data; bifactor data.
  - S-X² level, mirt: items without missing answers stay near .05; items with them reach .52 (item 7, binary, N = 3,000, 30%) (pp. 615–617, Figs. 2–3).
  - S-X² level, flexMIRT: the opposite. Items with missing answers stay at .042–.075; the other items with extreme slopes reach .154–.608 (binary, N = 3,000, 30%; p. 615). The authors suspect different rules for merging score groups (p. 617).
  - S-X² power moves both ways with missingness, by program and by kind of item (p. 617), so it cannot be compared with complete data.
  - M2 and LD are strongly inflated, often more by missingness than by misfit (pp. 612–614, 618–620). Multiple imputation and a jackknife slope index are proposed, not simulated for item fit (p. 622).
- **Key sections / equations / pages:** defaults (Table 1, p. 608); bias of proportions (Table 2, p. 609); design (pp. 610–611, Table 3); S-X² (Figs. 2–3, pp. 615–617); alternatives (p. 622).

### [x] Johansson (2025) — Item misfit in Rasch models
- **Relevance:** context: several items with misfit; its tests hold for Rasch models only.
- **File:** `sources/item_fit/johansson_2025_item_misfit_rasch_models.pdf`
- **Citation:** Johansson, M. (2025). *Detecting item misfit in Rasch models* [Preprint]. https://doi.org/10.31219/osf.io/j8fg2_v2 (DOI from Crossref, not in the PDF; the PDF, made on 2025-03-05, says "under peer-review". According to Crossref printed in *Educational Methods & Psychometrics*, 3, 18.)
- **Type & length:** Preprint with six simulation studies; 58 PDF pages.
- **Used in:** `item_fit()`: limits from simulated data, and the advice to remove one item at a time and fit again.
- **Breakdown:** not yet; graded by its abstract and design.

### [x] Sinharay (2006) — Bayesian item fit with posterior predictive checks
- **Relevance:** core: reference without refitting.
- **File:** `sources/item_fit/sinharay_2006_bayesian_item_fit.pdf`
- **Citation:** Sinharay, S. (2006). Bayesian item fit analysis for unidimensional item response theory models. *British Journal of Mathematical and Statistical Psychology*, 59(2), 429–449. https://doi.org/10.1348/000711005X66888
- **Type & length:** Methodological article with two sets of simulations and a NAEP example; 21 PDF pages (pp. 429–449). The issue number is shown only in the download watermark.
- **Used in:** `item_fit()`: a simulated reference without refitting keeps the level on a summed-score statistic but loses power against S-X².
- **What to find here:**
  - Statistics: Orlando and Thissen's S-X² and S-G² (Eqs. 1–2, p. 431; expected proportions from the Lord–Wingersky recursion, Eq. 4, p. 432). Their reference is the posterior predictive distribution: MCMC fit, 1,000 retained draws (10,000 iterations after 2,000 burn-in, every 10th), one replicated dataset per draw, and the share of draws in which the replicated statistic is at least the realized one (Eq. 8, p. 434; pp. 436–437). The model is not fitted again.
  - Study 1: 30 binary items, N = 2,500, 100 datasets, 1PL/2PL/3PL generated and fitted. Type I error .04–.05; power .60 (1PL on 2PL), .62 (1PL on 3PL), .12 (2PL on 3PL) (Table 1, p. 437).
  - Study 2: 3PL fitted; 10, 30, 78 items; N = 500–4,000; 100 datasets. Type I error .03–.04 (posterior predictive) against .05–.09 (S-X² with chi-square); .09 for 10 items and N = 500 or 1,000 (Table 2, p. 441).
  - With 10% or 20% of misfitting items, items that fit are flagged at .03–.05 against .04–.12 for S-X². Power is never above S-X², e.g. 10 items, N = 500: .28 against .49 and .11 against .25 (Tables 3–4, p. 442).
  - Item fit plot: observed proportion correct per raw score against boxes of replicated proportions with whiskers at the 2.5th and 97.5th percentiles, so one interval per score group; no decision rule for the whole plot (p. 435; Figs. 1, 6, 7).
  - Limits: binary items only; smallest N = 500 and smallest test 10 items; no non-normal latent variable and no multidimensional data; S-X² comes from a different estimator (PARSCALE), so the power comparison is not at equal level or equal estimation (our reading).
- **Key sections / equations / pages:** statistics (Eqs. 1–4, pp. 431–432); Chernoff–Lehmann argument on the chi-square reference (p. 433); plot and p-values (pp. 435–436); Tables 1–4 (pp. 437–442); NAEP (Table 5, p. 446); conclusions (pp. 446–449). Section 6.1 says 40 items where the design and Table 2 have 30 (p. 440).

### [x] Monroe (2021) — Posterior residuals for the fit of the latent distribution
- **Relevance:** core: factor that is not normal.
- **File:** `sources/item_fit/monroe_2021_latent_distribution_fit_posterior_residuals.pdf`
- **Citation:** Monroe, S. (2021). Testing latent variable distribution fit in IRT using posterior residuals. *Journal of Educational and Behavioral Statistics*, 46(3), 374–398. https://doi.org/10.3102/1076998620953764
- **Type & length:** Methodological article with a simulation study and three data examples; 26 PDF pages (JSTOR cover, then pp. 374–398).
- **Used in:** `item_fit()`: a wrong latent distribution can make a statistic of item fit reject items whose curve is right.
- **What to find here:**
  - Residual at a point of θ: the sample mean of the persons' posterior densities minus the assumed density, divided by its standard error (Eq. 20, p. 379). The variance is that of a Louis-type generalized residual: each posterior density is adjusted by its regression on the score vectors of the item parameters, with the cross-product information matrix (Eqs. 9, 13–16, pp. 377–380).
  - Each point is referred to N(0, 1). There is no quadratic form and no df; the overall test z_B is the largest |z| over 31 points from −3 to 3 with a Bonferroni correction (pp. 380, 383).
  - Design: 2PL with normal θ fitted; 10, 20, 40 binary items; N = 500, 1,000, 2,000; θ normal, skewed, platykurtic or two dimensions with correlation .9; also 3PL items with normal θ; 500 replications (pp. 381–382). Bimodal and heavy-tailed θ are not studied.
  - Level: pointwise .052–.083; z_B .024–.126, liberal at N = 500 with 20 (.086) and 40 items (.126); the summed score statistic of Li & Cai .030–.072 (Table 2, p. 386).
  - Power of z_B: skewed .996–1.00; platykurtic .058 (10 items, N = 500) to .802 (40 items, N = 2,000); two dimensions .016–.138, the upper value with an inflated level (Table 3, p. 387).
  - Skewed θ: S-X² rejects the items, which all have the right curve, at .205, .432, .709 (10 items, N = 500, 1,000, 2,000) and .074–.139 with 40 items; platykurtic θ .053–.078 (Table 3). Slopes are biased by about −.15 with 20 items (Table 1, p. 384).
  - 3PL items with normal θ: z_B also rejects, .298 (10 items, N = 500) to 1.00, so it cannot tell a wrong density from wrong items (Table 4, p. 390; p. 394).
- **Key sections / equations / pages:** residual (Eqs. 18–20, pp. 379–380); design (pp. 381–383); Tables 1–4 (pp. 384–390); advice (pp. 394–395). The text on p. 388 gives .13 (M₂) and .41 (S-X²) where Table 3 has .124 and .381.

### [x] Li & Cai (2018) — Fit of the latent distribution from summed scores
- **Relevance:** context: a test of the distribution of the factor.
- **File:** `sources/item_fit/li_2018_summed_score_likelihood_latent_distribution.pdf`
- **Citation:** Li, Z., & Cai, L. (2018). Summed score likelihood–based indices for testing latent variable distribution fit in item response theory. *Educational and Psychological Measurement*, 78(5), 857–886. https://doi.org/10.1177/0013164417717024
- **Type & length:** Methodological article with a simulation study and a data example; 30 PDF pages (pp. 857–886).
- **Used in:** `item_fit()`: a cheap test of the normality assumption from the distribution of the sum score.
- **What to find here:**
  - Pearson statistic of observed against model-implied proportions of the S summed scores (Eq. 23, p. 866). It is not asymptotically chi-square. It is referred to chi-square with S − 1 − 2 df, as it is or rescaled by its expected value, which uses the Jacobian and the information matrix of the item parameters (Eqs. 24–26, pp. 867–868).
  - Design: 2PL and graded model; 12, 24 items; N = 500, 1,000, 1,500; equal, random or dispersed item parameters; θ normal, a 1:4 mixture of N(1, SD 0.4) and N(0, 1), or two dimensions with correlation .9; 1,000 replications (Table 1, p. 869). The tables show only selected cells.
  - Level at .05: rescaled .04–.06, unscaled .03–.06, the low values with dispersed or random parameters (Tables 2–3, pp. 871–872).
  - Power against the mixture, rescaled, 2PL: 12 items, N = 500: .14–.19; N = 1,500: .34–.51; 24 items, N = 1,500: .68–.73. Graded model: .13–.21, .37–.58, .57–.67 (Tables 4–5, pp. 874–875). M₂ has almost none (.03–.10).
  - No power against the second dimension (.03–.09 at .05), where M₂ reaches 1.00 (Tables 6–7, pp. 876–877). Wrong item curves are not studied.
  - Data example (12 ordinal items, N = 2,717): normal θ rejected (208.5 and 179.3, df = 46); with an empirical histogram 51.2 and 49.4, p > .1 (p. 873).
- **Key sections / equations / pages:** statistic and df (Eqs. 23–26, pp. 866–868); design (pp. 869–870); Tables 2–7 (pp. 871–877); limitations (p. 879); algorithm for the Jacobian (pp. 880–883).

### [x] Smits, Öğreden, Garnier-Villarreal, Terwee & Chalmers (2020) — Latent traits that are not normal
- **Relevance:** context: estimating the distribution of the factor; ordinal items.
- **File:** `sources/item_fit/smits_2020_non_normal_latent_trait_distributions.pdf`
- **Citation:** Smits, N., Öğreden, O., Garnier-Villarreal, M., Terwee, C. B., & Chalmers, R. P. (2020). A study of alternative approaches to non-normal latent trait distributions in item response theory models used for health outcome measurement. *Statistical Methods in Medical Research*, 29(4), 1030–1048. https://doi.org/10.1177/0962280220907625
- **Type & length:** Simulation study; 19 PDF pages (pp. 1030–1048).
- **Used in:** `item_fit()`: what a skewed or zero-inflated latent variable does to the estimates of the graded response model, and whether a Davidian curve or a mixture repairs it.
- **Breakdown:** not yet; graded by its abstract and design.

### [x] Wall, Guo & Amemiya (2012) — Mixture factor analysis for a factor that is not normal
- **Relevance:** context: estimating the distribution of the factor; continuous and binary items.
- **File:** `sources/item_fit/wall_2012_mixture_factor_analysis_nonnormal_factor.pdf`
- **Citation:** Wall, M. M., Guo, J., & Amemiya, Y. (2012). Mixture factor analysis for approximating a nonnormally distributed continuous latent factor with continuous and dichotomous observed variables. *Multivariate Behavioral Research*, 47(2), 276–313. https://doi.org/10.1080/00273171.2012.658339
- **Type & length:** Methodological article with a simulation study and an application; 39 PDF pages (cover, then pp. 276–313).
- **Used in:** `item_fit()`: a factor model whose factor is a mixture of normal distributions, a candidate for a reference with an estimated distribution.
- **Breakdown:** not yet; graded by its abstract and design.

### [x] Molenaar, Dolan & Verhelst (2010) — Non-normality within the one-factor model
- **Relevance:** context: skewed factor against curved items.
- **File:** `sources/item_fit/molenaar_2010_non_normality_one_factor_model.pdf`
- **Citation:** Molenaar, D., Dolan, C. V., & Verhelst, N. D. (2010). Testing and modelling non-normality within the one-factor model. *British Journal of Mathematical and Statistical Psychology*, 63(2), 293–317. https://doi.org/10.1348/000711009X456935
- **Type & length:** Methodological article with two simulation studies and an application; 25 PDF pages (pp. 293–317).
- **Used in:** `item_fit()`: a skewed factor and items with level-dependent loadings (curvature) cannot be separated in one model.
- **What to find here:**
  - Marginal ML model for continuous items with three effects: residual variance that depends on the factor ($\beta_{j1}$, Eq. 3), a skew-normal factor ($\zeta$, Eq. 5) and a loading that depends on the factor ($\gamma_{j0} + \gamma_{j1}\eta$, Eq. 10), which equals a quadratic factor model (Eq. 11).
  - Identification, judged empirically (pp. 300–301): heteroscedasticity can be estimated together with either of the other two; level-dependent loadings and skewness of the factor cannot.
  - A skewed factor causes level dependency in the same direction in all variables. If only some variables show it, or in opposite directions, the distribution of the factor is not the cause (p. 311).
  - Study 1 (5 items, N = 300, 400, 500; skewness .4, .5, .6; 100 datasets per condition): power of the likelihood ratio test of a skewed factor .60–.77, .77–.97, .94–.99; of level-dependent loadings .36–.57, .96–1.00, 1.00 (Table 2, p. 305). These are power values from the noncentrality parameter, not rejection rates.
  - Study 2 (N = 400, medium effects): skewness and level dependency absorb each other; neither appears as heteroscedasticity (Table 3, p. 307).
  - Limits: one factor, five continuous items; no type I error rates of the tests, and no test of a single item was studied (pp. 311–312).
- **Key sections / equations / pages:** model (Secs. 2.1–2.3, Eqs. 2–11, pp. 296–299); estimation (Eqs. 12–14, pp. 299–300); identification (Sec. 2.5, pp. 300–301); simulations (Sec. 3, pp. 301–307, Tables 1–3); IQ data (Sec. 4, pp. 306–311, Tables 4–6); discussion (pp. 311–312).

### [x] Smits, Timmerman & Stegeman (2016) — Skew-normal and quadratic factor model
- **Relevance:** context: skewed factor against curved items.
- **File:** `sources/item_fit/smits_2016_skew_normal_quadratic_factor_model.pdf`
- **Citation:** Smits, I. A. M., Timmerman, M. E., & Stegeman, A. (2016). Modelling non-normal data: The relationship between the skew-normal factor model and the quadratic factor model. *British Journal of Mathematical and Statistical Psychology*, 69(2), 105–121. https://doi.org/10.1111/bmsp.12062
- **Type & length:** Methodological article (proofs, numerical illustration, empirical example); 17 PDF pages (pp. 105–121).
- **Used in:** `item_fit()`: linear items with a skewed factor can look like quadratic items with a normal factor, so curvature in all items is not evidence against single items.
- **What to find here:**
  - Continuous items: linear one-factor model with a skew-normal factor (Eqs. 1–2) and quadratic model with a normal factor (Eq. 6), normal residuals in both.
  - For every skew-normal factor there is a quadratic model with the same first three moments of the conditional mean of an item (Proposition 1, pp. 116–118). The reverse holds only if the quadratic loadings are equal to each other and within certain bounds (abstract; p. 110; Proposition 2, p. 119). The proofs standardize every item to intercept 0 and linear loading 1, so on the raw scale this means quadratic loadings proportional to the linear ones (our reading, not the authors' wording).
  - The two are close: L1 distance of the densities .027, .036, .047 for skewness parameters 1.81, 2.17, 2.62 (Table 1, p. 109).
  - Advice (pp. 112–114): the skew-normal model where the two cannot be told apart; the quadratic one if the quadratic terms are large or differ between items.
  - Example: 8 subscales of the SCL-90-R, N = 1,842; AIC, BIC, SABIC and DIC prefer the quadratic model, whose quadratic loadings range from 0.11 to 1.65 (Tables 2–3, pp. 112–113).
  - Limits: moments up to the third only; continuous items; no simulation of estimation, type I error or power.
- **Key sections / equations / pages:** models (Secs. 2.1–2.2, pp. 106–108); equivalence (Sec. 2.3, Table 1, Figs. 1–2, pp. 108–111); choice between the models (Sec. 2.4, pp. 111–112); example (Sec. 3, pp. 112–113); discussion (pp. 113–114); proofs, also for several factors (Appendices A–D, pp. 116–121).

### [x] Bauer (2005) — Nonlinear items and measurement invariance
- **Relevance:** context: curved continuous items.
- **File:** `sources/item_fit/bauer_2005_nonlinear_factor_indicator_invariance.pdf`
- **Citation:** Bauer, D. J. (2005). The role of nonlinear factor-to-indicator relationships in tests of measurement equivalence. *Psychological Methods*, 10(3), 305–316. https://doi.org/10.1037/1082-989X.10.3.305
- **Type & length:** Methodological article with derivations and a small power study; 12 PDF pages (pp. 305–316). The web supplement (Mplus input) is not in the PDF.
- **Used in:** `item_fit()`, `item_plot()`: one curved continuous item is invisible to the linear model within a group, and looks like an item that is not invariant between groups with different factor means.
- **What to find here:**
  - Quadratic item with a normal factor (mean κ, variance φ). The linear model gets loading λ* = λ + 2ωκ and intercept τ* = τ + ω(φ − κ²) (Eqs. 6–8, p. 308); group differences are in Eq. 9 (p. 308). The residual variance becomes θ + 2φ²ω² (Eq. A11, p. 316). Two quadratic items get a residual covariance of 2φ²ω₁ω₂ (Eq. A12).
  - Design: 5 continuous items, only x5 quadratic, loadings 1, residual variance .25, normal factor with variance 1; ω = −.025 to −.10 (Cohen's f² .005, .020, .045, .080), mean difference .25 to 1.0, N = 100 to 800 per group; analytic power (Satorra–Saris) and 500 replications (Eq. 10, pp. 308–309).
  - Weak invariance test (4 df): power at most about .25 for a mean difference of .25; .44 (N = 100) and .78 (N = 200) for ω = −.10 and difference 1.0; at most about .25 for ω = −.025 (Fig. 2, p. 310, and text). The test of intercepts after equal loadings stays near .05 (p. 310).
  - With x5 free in both groups the model fits well in all conditions; the configural model reproduces the population moments exactly (pp. 309–310).
  - Diagnosis: scatterplot matrix with loess lines; then raw scores and residuals of the suspect item against its prediction from the other, linear-looking items, with loess (Figs. 3–4, pp. 311–313). No test, no band.
  - Limits: one quadratic item, normal factor within groups, no study of ordinal items or of a non-normal factor. Spurious nonlinearity under non-normality is only cited (p. 313).
- **Key sections / equations / pages:** linear approximation (Eqs. 6–9, p. 308); design (pp. 308–309); power (Fig. 2, p. 310); plots and two-step strategy (pp. 311–313); Appendix (pp. 315–316).

### [x] Yalcin & Amemiya (2001) — Nonlinear factor analysis
- **Relevance:** context: curved continuous items.
- **File:** `sources/item_fit/yalcin_2001_nonlinear_factor_analysis.pdf`
- **Citation:** Yalcin, I., & Amemiya, Y. (2001). Nonlinear factor analysis as a statistical method. *Statistical Science*, 16(3), 275–294. https://doi.org/10.1214/ss/1009213729 (DOI from Crossref, not in the PDF)
- **Type & length:** Methodological article with a simulation study and an example; 21 PDF pages (JSTOR cover, then pp. 275–294).
- **Used in:** `item_fit()`: models and tests of fit for continuous items with curved relations to the factor.
- **Breakdown:** not yet; graded by its abstract and design.

### [x] Sinharay & Haberman (2014) — Practical significance of misfit
- **Relevance:** context: consequences of misfit.
- **File:** `sources/item_fit/sinharay_2014_misfit_practically_significant.pdf`
- **Citation:** Sinharay, S., & Haberman, S. J. (2014). How often is the misfit of item response theory models practically significant? *Educational Measurement: Issues and Practice*, 33(1), 23–35. https://doi.org/10.1111/emip.12024 (DOI seen only in the Wiley download stamp)
- **Type & length:** Applied article on operational tests; 13 PDF pages, pp. 23–35.
- **Used in:** `item_fit()`: a significant misfit need not change decisions.
- **What to find here:**
  - Fit is judged with item residuals and generalized residuals that are asymptotically N(0, 1) (Eq. 1, p. 24; appendix, p. 34).
  - Practical significance: do equating and pass–fail or proficiency decisions change under a better-fitting model or without the misfitting items (pp. 24–26, Figure 2)?
  - English test (about 1,500 per form): 16 items with substantial misfit; dropping five anchor items changes pass–fail status by 0.0003% (pp. 26–28).
  - State test (31,000–75,000): severe misfit of the 1PL; a restricted 3PL changes no proficiency status in two subjects and 2.4% in the third (pp. 30–31).
  - Basic skills tests (2,000–3,000): dropping five misfitting items changes 3.3% and 2.4% of decisions, against 2.8% and 1.8% for five random items (pp. 32–33).
  - Limits: long educational tests; pattern scoring and adaptive testing not studied (p. 33). No item-level effect size or cut-off is proposed.
- **Key sections / equations / pages:** approach pp. 24–26; examples pp. 26–33; conclusions p. 33.

### [x] Fährmann et al. (2022) — Practical significance of item misfit
- **Relevance:** context: consequences of misfit; short questionnaires.
- **File:** `sources/item_fit/fahrmann_2022_practical_significance_item_misfit.pdf`
- **Citation:** Fährmann, K., Köhler, C., Hartig, J., & Heine, J.-H. (2022). Practical significance of item misfit and its manifestations in constructs assessed in large-scale studies. *Large-scale Assessments in Education*, 10, Article 7. https://doi.org/10.1186/s40536-022-00124-w
- **Type & length:** Methodological article with two real-data examples (German PISA 2018 field trial); 22 PDF pages (pages 1–21 of the article).
- **Used in:** `item_fit()`: the size of misfit should be judged by what changes in the results, not only by a p-value.
- **What to find here:**
  - Practical significance: the decisions or estimates of interest change when the misfitting items are removed; there is no single threshold (pp. 2–7).
  - Misfit is measured by the RMSD under the 2PL or generalized partial credit model, with cut-offs .06 and .08 (cognitive, p. 9) and .04 (questionnaire, p. 11).
  - Reading (N = 1,890, 402 items, RMSD .010–.329): removing 136 or 79 items gives rank correlations of abilities .92 and .93 and no change in mean or variance; many individuals change proficiency level (pp. 13–15, Table 2).
  - Fear of failure (5 items, N = 772, RMSD .014–.063): removing 2 items gives r = .99, no change in the mean, a smaller variance (pp. 16–17, Table 3).
  - School climate (10 items, N = 804, RMSD .018–.068): removing 7 items gives r = .83 and a small mean shift (d = 0.154); the correlation with gender hardly changes (pp. 16–17).
  - Limits: the truth is unknown, so the effect of removal mixes misfit with shorter tests; Table 3 and the text do not fully agree (e.g. the means of ST223).
- **Key sections / equations / pages:** criteria (pp. 3–7, Fig. 1); methods (pp. 8–12); Tables 1–3 (pp. 13, 15, 16); advice (p. 18); limitations (pp. 18–19).

### [x] Sinharay & Monroe (2025) — Review of fit assessment for IRT models
- **Relevance:** context: the newest review of the field.
- **File:** `sources/item_fit/sinharay_2025_assessment_of_fit_irt_models.pdf`
- **Citation:** Sinharay, S., & Monroe, S. (2025). Assessment of fit of item response theory models: A critical review of the status quo and some future directions. *British Journal of Mathematical and Statistical Psychology*, 78(3), 711–733. https://doi.org/10.1111/bmsp.12378
- **Type & length:** Invited narrative review with one real data example; 23 PDF pages (pp. 711–733). No simulations of its own.
- **Used in:** `item_fit()`: a current map of the item-fit families and of their known problems with level.
- **What to find here:**
  - Scope: mainly unidimensional models and binary items (pp. 712, 727–728). Item fit is Section 2.5 (pp. 717–721).
  - Residuals and chi-square statistics on estimated ability (Bock, Yen) have inflated type I error, above all in short and moderately long tests (pp. 718, 720). Infit and outfit rules of thumb are doubtful (p. 719).
  - S-X² has no asymptotic chi-square distribution (Chernoff–Lehmann), and simulations find a slightly inflated type I error. The correction of Han et al. (2023) keeps the level better with slightly less power (pp. 720–721).
  - Posterior pseudo-counts: Kondratek's (2022) statistic keeps the level and beats S-X²; Stone's (2000) needs a simulated null distribution (p. 721). Generalized residuals are asymptotically normal (pp. 715–716), also as item curves with a 95% band (pp. 718–720, Fig. 1).
  - A wrong latent distribution can harm item-fit results; tests of that distribution exist (pp. 721–722). Posterior predictive p-values are conservative (p. 723).
  - Example: 170 binary items, N = 1,644. Items flagged under the Rasch model and the 2PL: S-X² .353 and .071, Yen's statistic .606 and .212; item pairs with local dependence .291 and .098 (Table 2, p. 726).
  - Not treated: RMSD/MD, score (LM) tests, plausible values, multiple testing, missing data, purification or stepwise removal, several misfitting items.
  - Advice: judge whether the misfit matters for the decisions made with the scores, not by universal cut-offs (pp. 724–728). More research on effect sizes of item misfit is needed (p. 721).
- **Key sections / equations / pages:** item fit (Eqs. 12–16, pp. 717–721); latent distribution (pp. 721–722); practical significance (p. 724); example (pp. 725–727); recommendations and future work (pp. 727–728).

### Not relevant for the fit of single items

Not used in `dev/research_notes/item_fit.md`. The PDFs stay in the folder.

### [x] van Rijn, Sinharay, Haberman & Johnson (2016) — Item residuals for large-scale assessments
- **Relevance:** **not relevant** for the fit of single items: large surveys with thousands of persons; residuals at single points, no test of an item.
- **File:** `sources/item_fit/van_rijn_2016_fit_irt_large_scale_assessments.pdf`
- **Citation:** van Rijn, P. W., Sinharay, S., Haberman, S. J., & Johnson, M. S. (2016). Assessment of fit of item response theory models used in large-scale educational survey assessments. *Large-scale Assessments in Education*, 4, Article 10. https://doi.org/10.1186/s40536-016-0025-3
- **Type & length:** Methodological article with simulations and four NAEP datasets; 23 PDF pages (numbered 1–23).
- **Used in:** `item_fit()`: asymptotic residuals of the item curve with estimated parameters can stay far above the level even with thousands of answers.
- **What to find here:**
  - Item residual: posterior-weighted observed curve minus fitted curve at a point, over a standard error that accounts for estimated parameters; approximately N(0,1) (Eqs. 7–8, pp. 6–7). Generalized residual: (observed − model-predicted summary)/SE, for single-item and item-pair proportions (pp. 8–9).
  - Latent variable: latent regression, normal given covariates, estimated jointly with the items (Eqs. 3–4, p. 3). The study drops the covariates (multivariate normal, p. 3; a year dummy in the data analysis, p. 15). Simulated data are normal with a mean per year and variance 1 (p. 11). No non-normal latent variable is studied.
  - Simulation from the constrained 3PL/GPCM estimates with the booklet design, 25 replications. Average Type I error per point 8–14% at 11 or 31 points (Table 1, p. 11), near 5% in the middle and up to nearly 40% at the ends (Fig. 2, p. 12).
  - Power (161 binary items, 16 misfitting, 25 replications), share of significant points over −3 to 3: 74, 96, 86, 52% for four curve shapes (Table 2, p. 14). With the fitted model equal to the generating one, 9% (1PL), 11% (2PL), 20% (3PL) (Table 3, p. 14).
  - Item-pair residuals keep the level (5–6%, 5 replications); single-item proportions carry no information for most models (pp. 14–15).
  - NAEP: 26–75% of item residuals significant (Table 6, p. 16), yet dropping the 9 worst items left 32–47 of 48 reported figures unchanged, the others moving by 1 (p. 20).
  - Limits: large samples only (11,100 to 314,700 in the data; the size of the Math subset used for simulation is not given); booklets, items per person not stated; bands are pointwise (f̄ ± 2 SE, p. 7); no item-level decision or multiplicity correction.
- **Key sections / equations / pages:** model (Eqs. 1–4, pp. 2–3); residuals (Eqs. 7–8, pp. 6–7; pp. 8–9); practical significance (pp. 9–10, 20–21); Tables 1–6 (pp. 11–16).

### [x] Falk & Monroe (2018) — Lagrange multiplier tests under misspecification
- **Relevance:** **not relevant** for the fit of single items: tests of omitted cross-loadings, not of the form of an item curve. May serve `modification_indices()`.
- **File:** `sources/item_fit/falk_2018_lagrange_multiplier_multidimensional_irt.pdf`
- **Citation:** Falk, C. F., & Monroe, S. (2018). On Lagrange multiplier tests in multidimensional item response theory: Information matrices and model misspecification. *Educational and Psychological Measurement*, 78(4), 653–678. https://doi.org/10.1177/0013164417714506
- **Type & length:** Methodological article with one simulation study; 26 PDF pages (pp. 653–678).
- **Used in:** `item_fit()`: the choice of the information matrix of a score test, and what such a test says about one item when other items are misspecified.
- **What to find here:**
  - Tests of one omitted cross-loading in a two-factor 2PL model. Three versions: observed cross-product, observed Hessian, and the generalized ("sandwich") test (Eqs. 8, 12, 13, 15, pp. 660–662). The expected information is described but not simulated.
  - Design: binary items, 10, 20, 50; N = 200, 500, 1,000; factor correlation .3; no cross-loading, or cross-loadings of .5, .75, 1 on 1 item, 20% or 40% of the items; 100 datasets per condition (pp. 663–664). Normal latent variables.
  - Level without misspecification: cross-product up to .195 (50 items, N = 200); Hessian .048–.076; sandwich .014–.055 (Fig. 4, p. 666).
  - The Hessian version can give a negative statistic, in up to .98 of the tests with 10 items and large misspecification; such cases were counted as non-rejections (p. 665; Figs. 8–9, pp. 671–672).
  - Cross-loadings that are truly zero are rejected on average in .11–.16 of tests with one misspecified item, .21–.29 with 20% and .31–.44 with 40%; with 40% this is close to the rejection rate of the true cross-loadings (Figs. 5–7, pp. 668–670; p. 673).
  - The authors recommend the sandwich version (p. 674). It has low power with 10 items and N = 200 (.101–.183 with one cross-loading).
- **Key sections / equations / pages:** theory (Eqs. 4–15, pp. 659–662); design (pp. 663–664); Figs. 4–9 (pp. 666, 668–672); averages (p. 673); limitations (pp. 674–675).

### [x] Guastadisegni, Cagnone, Moustaki & Vasdekis (2022) — Lagrange multiplier tests under misspecification
- **Relevance:** **not relevant** for the fit of single items: tests of differences between groups, not of the form of an item curve. May serve `constraint_tests()`.
- **File:** `sources/item_fit/guastadisegni_2022_lagrange_multiplier_model_misspecification.pdf`
- **Citation:** Guastadisegni, L., Cagnone, S., Moustaki, I., & Vasdekis, V. (2022). Use of the Lagrange multiplier test for assessing measurement invariance under model misspecification. *Educational and Psychological Measurement*, 82(2), 254–280. https://doi.org/10.1177/00131644211020355
- **Type & length:** Methodological article with simulation studies and a data example; 27 PDF pages (pp. 254–280). The supplement with the results for a correct model is not in the PDF.
- **Used in:** `item_fit()`: a test of one item can lose its level and power when other assumptions of the model fail.
- **What to find here:**
  - Score tests for differential item functioning (not for the shape of the curve) with the observed Hessian, LM(H), the cross-product matrix, LM(CP), the sandwich, LM(S), and a jackknife version, GS(J) (Eqs. 5–14, pp. 258–262).
  - Design: binary 2PL items, p = 10, 20, n = 200, 500, 1,000, 500 replications; local dependence in 20% or 50% of items, or a wrong latent distribution: a mixture of two normals or skew-normal with shape 1 or 3 (pp. 262–269).
  - False positives with skew-normal shape 3: LM(H) up to .198, LM(CP) up to .293, LM(S) .002–.054; with the mixture LM(H) and LM(S) stay near .05 (Table 4, p. 269).
  - Power for one item (shift of 0.7), p = 10, n = 200: mixture .316, .396, .324 (H, CP, S); shape 3: .129, .186, .030; at n = 1,000: .406, .402, .328 (Table 5, p. 270).
  - Strong local dependence raises false positives of all three up to about .98 (Table 1, p. 266); the text does not say whether the tested items are among the dependent ones.
  - LM(H) is often negative and then excluded: 0.2–43.4% of replications with skewed θ (p. 269). GS(J) is costly and never better (pp. 272–273, 277).
- **Key sections / equations / pages:** statistics (pp. 258–262); definitions of the error rates (p. 263); Tables 1–8 (pp. 266–273); bootstrap example (pp. 274–276); discussion (pp. 276–277).

### [x] Kreiner (2011) — Observed against expected item–restscore association
- **Relevance:** **not relevant** for the fit of single items: for Rasch models only, and without a simulation.
- **File:** `sources/item_fit/kreiner_2011_item_restscore_association_rasch.pdf`
- **Citation:** Kreiner, S. (2011). A note on item–restscore association in Rasch models. *Applied Psychological Measurement*, 35(7), 557–561. https://doi.org/10.1177/0146621611410227
- **Type & length:** Brief report with a data example, no simulation; 5 PDF pages (pp. 557–561).
- **Used in:** `item_fit()`: a one-number test of whether an item relates to the other items more or less strongly than the model says.
- **What to find here:**
  - Goodman and Kruskal's gamma between the item score and the sum of the other items (Eq. 2, p. 558).
  - Expected gamma comes from the model probabilities of (item, restscore); they use the sufficiency of the total score, with the score distribution taken from the data, so no latent distribution is assumed (Eqs. 1 and 3, pp. 557–558).
  - Observed gamma is compared with expected gamma as asymptotically normal; the standard error is not given in the note (Agresti, 1984) (p. 558).
  - Example: 6 binary items, N = 731; observed .901–.994 against expected .948–.969; Benjamini–Hochberg over the 6 items (Table 2, p. 559).
  - Large sparse tables make the asymptotics poor; Monte Carlo tests or a parametric bootstrap given the total score are proposed, not studied (p. 559).
  - Also for loglinear Rasch models with uniform local dependence or DIF (pp. 559–560). Local dependence can look like unequal slopes; modelling it or removing one item removes the misfit (p. 560, Table 3).
- **Key sections / equations / pages:** statistic (Eqs. 1–3, pp. 557–558); Tables 1–3 (pp. 558–560); purification (p. 560).

### [x] Mooijaart & Satorra (2009) — The chi-square test and nonlinear terms
- **Relevance:** **not relevant** for the fit of single items: relations between factors; Bauer (2005) shows the same for items.
- **File:** `sources/item_fit/mooijaart_2009_insensitivity_chi_square_nonlinear.pdf`
- **Citation:** Mooijaart, A., & Satorra, A. (2009). On insensitivity of the chi-square model test to nonlinear misspecification in structural equation models. *Psychometrika*, 74(3), 443–455. https://doi.org/10.1007/s11336-009-9112-5
- **Type & length:** Theoretical article with a small simulation; 13 PDF pages (pp. 443–455).
- **Used in:** `item_fit()`: a test based on means and covariances can be blind to a nonlinear relation, so fit of the covariance matrix does not show that relations are linear.
- **What to find here:**
  - Result (Corollary 1, p. 450): the normal-theory chi-square keeps its chi-square limit if (ξ, ζ) is independent of the errors, the errors are normal, and the structural part is saturated (Condition U, p. 448). An omitted interaction of latent regressors then gives no power.
  - Proof: the model is equivalent to a factor model with a free factor covariance matrix, to which asymptotic robustness applies (Lemmas 1–2, p. 449; Theorem A.1, p. 454).
  - Simulation: three factors with three indicators each, interaction explaining 33% of the variance of the dependent factor, N = 500, 1,000 datasets, skewed or normal regressors. Mean of the statistic 31.99–32.43 at df = 32, variance 61.7–68.6 (Table 1, p. 446).
  - The result also holds for distribution-free and Satorra–Bentler statistics, several groups, and non-normal errors with independent components and free variances (pp. 451–452).
  - The measurement part is linear throughout. Nonlinear relations between a factor and its indicators are not studied.
  - No new statistic is proposed. Other approaches are only listed: product indicators, maximum likelihood, two-stage least squares, Bayes, higher-order moments, mixtures (pp. 451–452).
- **Key sections / equations / pages:** simulation (Eqs. 1–5, pp. 444–446); Condition U (p. 448); Corollary 1 (p. 450); discussion (pp. 451–453); appendix (pp. 453–454).

### [x] Mooijaart & Satorra (2012) — Third-order moment tests for interaction terms
- **Relevance:** **not relevant** for the fit of single items: interactions between factors; curved items are not treated.
- **File:** `sources/item_fit/mooijaart_2012_moment_testing_interaction.pdf`
- **Citation:** Mooijaart, A., & Satorra, A. (2012). Moment testing for interaction terms in structural equation modeling. *Psychometrika*, 77(1), 65–84. https://doi.org/10.1007/s11336-011-9232-6
- **Type & length:** Theoretical article with small simulations; 21 PDF pages (pp. 65–84 and a notice page).
- **Used in:** `item_fit()`: theory for the power of tests that add third-order moments to the means and covariances.
- **What to find here:**
  - Products and squares of latent predictors in the structural equations; the measurement equations are linear (Eqs. 1–3, p. 66). Curved factor-to-indicator relations are not treated as such.
  - Moment test of zero third moments, T = n s₃' Γ̂₃₃⁻¹ s₃, df = number of moments, noncentrality n σ₃' Γ₃₃⁻¹ σ₃; no model is fitted (Eqs. 7–8, pp. 68–69).
  - Theorem 1 (p. 72): its noncentrality equals that of the model test of the linear model. Needs a saturated linear structural part, normal predictors, symmetric errors independent of the factors, block-diagonal weights and no cross-constraints (pp. 70–72, 76, 80). The df differ, so the moment test has more power (p. 76).
  - Moments with the outcome in degree 1 or 2 gain power with the interaction; y³ does not do so monotonically; moments of predictors only carry no information (pp. 73–77, Table 3).
  - Simulation (Kenny–Judd, n = 600, 500 replications, model test df = 8): with V1V3V5 type I error 4.4%, power 31.2% (β = .2), 75.6% (.4), 97.0% (.7); with V5³ 4.6%, 32.4%, 42.6%, 38.4% (Tables 1–2, pp. 69–70). Forward selection (β = .4, 250 replications): theoretical power .81, .84, .84 for 1–3 moments, .73 for 15 (Table 4, p. 75).
  - Limits: only normal predictors are simulated; no real data; small-sample behaviour and selection rules are left open (p. 77).
- **Key sections / equations / pages:** tests (Eqs. 4–8, pp. 67–69); Condition 1, Theorem 1 (pp. 70–73); classes of moments (pp. 73–75); selection (pp. 75–76); discussion (pp. 76–77).

### [x] Ames & Penfield (2015) — NCME module on item-fit statistics
- **Relevance:** **not relevant** for the fit of single items: a teaching text without results of its own and with errors in its examples.
- **File:** `sources/item_fit/ames_2015_instructional_module_item_fit.pdf`
- **Citation:** Ames, A. J., & Penfield, R. D. (2015). An NCME instructional module on item-fit statistics for item response theory models. *Educational Measurement: Issues and Practice*, 34(3), 39–48. https://doi.org/10.1111/emip.12067 (the DOI appears only in the download watermark, not in the article text)
- **Type & length:** Teaching module (no new results); 10 PDF pages (pp. 39–48).
- **Used in:** `item_fit()`: textbook background for the help page; its worked examples contain errors and should not be cited for values.
- **What to find here:**
  - Presents residual plots, Yen's Q1, Bock's χ², G², S-X², S-G², infit, outfit and posterior predictive checks for binary items (pp. 40–46; taxonomy in Fig. 4, p. 44).
  - Q1 and Bock's χ²: grouping on estimated θ leaves the reference distribution unknown, groups depend on the sample, and very high Type I error is cited for short tests (pp. 42–43). S-X² groups by summed score (pp. 43–44).
  - Plots need a subjective judgement (p. 41). Rules of thumb for infit/outfit (0.5–1.5) and their t values are to be read with care in large samples (pp. 44–45).
  - No fit measure is agreed on; use several sources; fit is necessary but not sufficient for validity (p. 46).
  - No advice on multiple testing, small samples or practical significance; no non-normal latent variable; no effect of one misfitting item on others.
  - Errors: the S-X² example prints 9.55, but its terms give about 4.38, below the critical 7.81, so the decision flips (Eq. 6, p. 44). G² is 8.77 in Table 2 and 8.44 in the text (pp. 42–43). The posterior predictive example calls an item misfitting at p = .96 for S-X² (p. 46), although Sinharay (2006, p. 436) takes only values near 0 as misfit for this statistic.
- **Key sections / equations / pages:** residuals (Eqs. 2–3, pp. 40–41); chi-square and likelihood-ratio forms (Eqs. 4–5, p. 42); S-X² (pp. 43–44); infit/outfit (pp. 44–45); posterior predictive checks (pp. 45–46).

### [x] Thissen (2013) — What goodness-of-fit tests mean
- **Relevance:** **not relevant** for the fit of single items: a comment on tests of the whole model, nothing on a test of an item.
- **File:** `sources/item_fit/thissen_2013_meaning_goodness_of_fit_tests.pdf`
- **Citation:** Thissen, D. (2013). The meaning of goodness-of-fit tests: Commentary on "Goodness-of-fit assessment of item response theory models". *Measurement: Interdisciplinary Research and Perspectives*, 11(3), 123–126. https://doi.org/10.1080/15366367.2013.835205
- **Type & length:** Commentary on an article by Maydeu-Olivares; 5 PDF pages (cover, then pp. 123–126). No data or simulation of its own.
- **Used in:** `item_fit()`: wording of the help page on what a significant result does and does not say.
- **What to find here:**
  - A test of overall fit is reassuring but not necessary; linear models have long been useful without one (p. 123).
  - For contingency tables a non-significant test has a clear meaning. For structural equation models it is less clear, because a model can fail in many ways that matter differently, and tests of exact fit are rarely non-significant (p. 124).
  - Sources of misfit in IRT: more dimensions, another form of the item curve, another population distribution, item parameters that vary over persons (pp. 124–125). How much each raises RMSEA is largely unknown.
  - For pairs of items, read the direction of the residual dependence and the content of the items; negative dependence may point to misspecification elsewhere (p. 125).
  - What is needed is a statistic that shows failure that matters for the planned use of the model, such as the RMSD of Dorans and Holland (2000) for test linking (p. 125).
- **Key sections / equations / pages:** necessity (p. 123); meaning (pp. 124–125); pairs and content (p. 125); conclusion (p. 125).

---

## E1. Graphical goodness-of-fit tests, Q-Q bands and global envelopes

Folder: `sources/envelopes_qq_plots/`

### [x] Myllymäki & Mrkvička (2024) — `GET`: Global Envelopes in R
- **File:** `sources/envelopes_qq_plots/myllymaki_2024_get_global_envelopes_in_r.pdf`
- **Citation:** Myllymäki, M., & Mrkvička, T. (2024). GET: Global Envelopes in R. *Journal of Statistical Software*, 111(3), 1–40. https://doi.org/10.18637/jss.v111.i03
- **Type & length:** Journal article (software paper); 40 pages (pp. 1–40).
- **Used in:** Potential/future global envelope bands for `resid_qq()` (simultaneous Q–Q / ECDF envelopes), `item_plot()` (simultaneous item-curve bands), and multi-item combined tests.
- **What to find here:**
  - Formalizes **Intrinsic Graphical Interpretation (IGI)** for $100(1-\alpha)\%$ global envelopes across central regions, Monte Carlo/permutation tests (FWER and FDR), and bootstrap/Bayesian confidence bands.
  - Defines all seven FWER envelope types in `GET` (`"rank"`, `"erl"`, `"cont"`, `"area"`, `"qdir"`, `"st"`, `"unscaled"`), with guidance on selecting `"erl"`/`"area"` vs. `"cont"`/`"qdir"`.
  - One-step and two-step combined global envelopes for multiple curve sets and 7-step adjusted global envelopes (`GET.composite()`) for composite null hypotheses with estimated parameters (including a graphical normality test and comparison noting Aldor-Noiman et al.'s composite version did not hit nominal level in an unpublished check, p. 17).
- **Key sections / equations / pages:** Applications & comparison (Sec. 1.1–1.2, pp. 2–7); IGI Def. 2.1, Table 1, core functions (Sec. 2.1–2.3, Eq. 2, pp. 7–11); `GET.composite()` normality example (Sec. 3.3, Fig. 7, pp. 17–19); Bootstrap global bands (Sec. 3.7, Fig. 16, p. 28); Mathematical definitions of all 7 envelopes (App. A, Eqs. 7–15, pp. 35–38); Combined envelopes (App. B, Eq. 16, pp. 38–39); Composite algorithm (App. C, pp. 39–40).

### [x] Myllymäki, Mrkvička, Grabarnik, Seijo & Hahn (2017) — Global envelope tests
- **File:** `sources/envelopes_qq_plots/myllymaki_2017_global_envelope_tests_spatial_processes.pdf`
- **Citation:** Myllymäki, M., Mrkvička, T., Grabarnik, P., Seijo, H., & Hahn, U. (2017). Global envelope tests for spatial processes. *Journal of the Royal Statistical Society: Series B (Statistical Methodology)*, 79(2), 381–404. https://doi.org/10.1111/rssb.12172 *(copyright line © 2016 Royal Statistical Society on p. 381)*.
- **Type & length:** Journal article; 24 pages (pp. 381–404).
- **Used in:** Theoretical foundation behind `GET` global envelopes for `resid_qq()`, `item_plot()`, and composite-hypothesis simulation diagnostics.
- **What to find here:**
  - Generalizes Barnard's Monte Carlo test to functional statistics, introducing the extreme rank envelope test (Theorem 1 one-to-one correspondence between $p$-interval and exiting the envelope; recommends $s \ge 2500$ simulations at $\alpha = 0.05$).
  - Studentized and directional-quantile scaled MAD envelopes (handling unequal pointwise variance/asymmetry with smaller $s$).
  - Tie-breaking rank length / rank count orderings (precursors to ERL) and Dao–Genton two-stage level adjustment for composite hypotheses.
- **Key sections / equations / pages:** Definition (Eq. 1, p. 382); Generalized Barnard test (Sec. 3, Eqs. 2–5, pp. 385–387); Rank envelope & Theorem 1 (Sec. 4, Eqs. 6–16, pp. 387–390); Scaled MAD envelopes (Sec. 5, Eqs. 17–22, Theorem 2, pp. 390–392); Rank length/count (Sec. 6, Eqs. 23–29, pp. 393–394); Composite hypotheses (Sec. 7, Eq. 30, pp. 394–395); Summary & power (Sec. 8, Table 1, Fig. 3, pp. 395–399).

### [x] Aldor-Noiman, Brown, Buja, Rolke & Stine (2013) — Tail-Sensitive Q–Q normality bands
- **File:** `sources/envelopes_qq_plots/aldor_noiman_2013_graphical_test_normality.pdf`
- **Citation:** Aldor-Noiman, S., Brown, L. D., Buja, A., Rolke, W., & Stine, R. A. (2013). The Power to See: A New Graphical Test of Normality. *The American Statistician*, 67(4), 249–260. https://doi.org/10.1080/00031305.2013.847865
- **Type & length:** Journal article; 13 PDF pages (cover + pp. 249–260).
- **Used in:** `resid_qq()` (simultaneous Q–Q confidence bands and caveats on composite/dependent residual Q–Q plots).
- **What to find here:**
  - **Tail-Sensitive (TS)** simultaneous confidence bands for normal Q–Q plots via Beta order-statistic intervals calibrated for simultaneity (CfS), contrasting sharply with Kolmogorov–Smirnov bands that flare to $\pm\infty$ in the tails.
  - Composite normality extension using simulated standardization (especially robust median + Croux–Rousseeuw $Q_n$ estimators matching Shapiro–Wilk power).
  - Explicit caveat (Sec. 4, p. 259) that the method assumes i.i.d. observations and does not strictly apply unmodified to dependent/heteroscedastic regression residuals (see also Myllymäki & Mrkvička 2024, p. 17).
- **Key sections / equations / pages:** Classical tests review (Sec. 1.1, Eqs. 1–2, pp. 252–253); CfS & TS algorithm (Sec. 2.1, Eq. 3, pp. 253–254); TS vs. KS geometry (Sec. 2.2, Figs. 4–7, pp. 254–256); Composite extension (Sec. 2.3, pp. 256–257); Power studies & $Q_n$ (Sec. 3, Tables 1–2, Figs. 8–9, pp. 257–259); Caveats (Sec. 4, p. 259).

### [x] Warton (2023) — Global simulation envelopes for regression diagnostics
- **File:** `sources/envelopes_qq_plots/warton_2023_global_simulation_envelopes.pdf`
- **Citation:** Warton, D. I. (2023). Global simulation envelopes for diagnostic plots in regression models. *The American Statistician*, 77(4), 425–431. https://doi.org/10.1080/00031305.2022.2139294. *PDF is the arXiv preprint arXiv:2208.01811v2 [stat.ME], 24 Oct 2022, not the published version.*
- **Type & length:** Methods article (preprint); 23 PDF pages. Page numbers below are those of the preprint.
- **Used in:** `resid_reference()` / `hopper_plot()` (simulation-based simultaneous limits) and `resid_qq()` (possible global Q–Q envelope).
- **What to find here:**
  - **Envelope type:** studentized MAD global envelope, `GET::global_envelope_test(type = "st")`, after Myllymäki et al. (2017). Implemented in `ecostats::plotenvelope` (default 95%, B = 199) for Q–Q, residual-vs-fitted and scale–location plots.
  - **The model is refitted** to every simulated response (parametric bootstrap: simulate, refit, recompute residuals). For smoother-based plots the linear predictors stay fixed at their observed values.
  - **Simulations:** lm, Poisson GLM and Poisson GLMM; n = 10, 20, 40, 80; 1000 datasets per scenario, 999 simulations per envelope. Type I error was controlled, sometimes conservatively. Q–Q envelopes were comparable to Shapiro–Wilk and beat P–P envelopes. Power results are shown only graphically.
  - **Limits:** exact only up to Monte Carlo error for simple hypotheses, often conservative for composite ones; refitting is costly; results depend on residual type, plot scale and smoother; leaving the envelope says nothing about practical importance.
- **Key sections / equations / pages:** pointwise vs global (Sec. 1, pp. 3–4); MAD and studentized MAD envelopes (Sec. 2.1, unnumbered equations, pp. 4–6); plot functions T(r) (Sec. 2.2, pp. 6–7); refitting algorithm (Sec. 2.3, p. 8); software (Sec. 2.4, pp. 9–10; Fig. 1, p. 11); simulations (Sec. 3, pp. 10–17; Fig. 2, p. 16); Discussion (Sec. 4, pp. 17–20).

### [x] Hills (1969) — Half-normal plot of a correlation matrix
- **File:** `sources/envelopes_qq_plots/hills_1969_large_correlation_matrices.pdf`
- **Citation:** Hills, M. (1969). On looking at large correlation matrices. *Biometrika*, 56(2), 249–253. https://doi.org/10.1093/biomet/56.2.249. *Published version.*
- **Type & length:** Journal article (short methods note); 5 pages (pp. 249–253).
- **Used in:** `hopper_plot()`, `resid_qq()`: early plot of ordered absolute correlations against a null reference.
- **What to find here:**
  - Fisher-transforms the correlations, orders them by absolute value and plots them against half-normal quantiles; the reference is a straight line whose slope is the theoretical SE. Example: 13 physiological differences, 48 students, 78 correlations; values above |z| = 0.3 leave the line, and the plot is repeated without the 16 largest.
  - The dependence between correlations is ignored. The note argues that it probably matters little, and calls the method graphical and "in no way 'exact'" (p. 252).
  - Limits: raw correlations against zero population values, no fitted model or residuals, no band, no error rate and no simulation.
- **Key sections / equations / pages:** half-normal plot (pp. 249–250, Figs. 1–2); correlation matrix (Table 1, p. 251); dependence (pp. 250, 252); visual clustering (pp. 252–253, Fig. 3).

### [x] Atkinson (1981) — Half-normal plots with simulated envelopes for regression diagnostics
- **File:** `sources/envelopes_qq_plots/atkinson_1981_two_graphical_displays.pdf`
- **Citation:** Atkinson, A. C. (1981). Two graphical displays for outlying and influential observations in regression. *Biometrika*, 68(1), 13–20. https://doi.org/10.1093/biomet/68.1.13. *Published version (publisher's scan).*
- **Type & length:** Journal article; 8 pages (pp. 13–20).
- **Used in:** `resid_reference()`, `hopper_plot()`, `resid_qq()`: early source of the simulated envelope around ordered absolute diagnostics on a half-normal plot.
- **What to find here:**
  - Two half-normal plots in multiple regression: absolute jackknife (deletion) residuals and a modified Cook statistic, chosen to limit overinterpretation.
  - **Envelope:** 19 samples of standard normal y with the data's X matrix. The statistics are recomputed for each sample and ordered, and the envelope is the min and max at each order position.
  - Examples: a 2^4 factorial plus centre point with planted errors (jackknife residual 7.67 for a bad y). In the stack loss data (n = 21, p = 4), observation 21 falls outside the envelope of the Cook plot but not of the residual plot. Logging the response and adding terms removes the sign of a bad value, though observation 21 stays influential.
  - **Limits:** the size of the envelope as a test is not determined. Only single-case deletion is covered. The setting is linear regression with normal errors, with no correlations or latent variable models.
- **Key sections / equations / pages:** jackknife residual (Sec. 2, Eq. 2, p. 14); Cook statistic (Eq. 3, p. 14) and its modified form (unnumbered, p. 15); envelope and test caveat (Sec. 3, p. 15); examples (Sec. 4, pp. 16–18; Figs. 1–6, p. 17); transformations (Sec. 5, pp. 18–19); Discussion (Sec. 6, p. 19).

### [x] Moral, Hinde & Demétrio (2017) — Half-normal plots with simulated envelopes (`hnp`)
- **File:** `sources/envelopes_qq_plots/moral_2017_half_normal_plots_hnp.pdf`
- **Citation:** Moral, R. A., Hinde, J., & Demétrio, C. G. B. (2017). Half-normal plots and overdispersed models in R: The hnp package. *Journal of Statistical Software*, 81(10). https://doi.org/10.18637/jss.v081.i10. *Published version.*
- **Type & length:** Journal article (software paper); 23 pages (pp. 1–23).
- **Used in:** `resid_qq()` and `resid_reference()` (background and contrast: pointwise, refitted simulation envelope).
- **What to find here:**
  - **Algorithm:** fit, take sorted absolute diagnostics, simulate 99 (or more) responses, refit each, and take percentiles (e.g., 2.5 and 97.5) at each order statistic. Atkinson's variant uses 19 simulations and the min/max.
  - The envelope is **pointwise**, and the authors present it as a guide to what a well-fitted model produces, not as an acceptance or rejection region.
  - Covers GLMs, overdispersed, zero-inflated and mixed models; other classes need user-supplied diagnostic, simulation and fitting functions. lavaan/SEM is not among the listed classes.
  - **Limits:** no simultaneity correction or error-rate study; refitting can be slow; envelopes change between runs; residual choice for mixed models is unsettled.
- **Key sections / equations / pages:** purpose of the envelope (Sec. 1, pp. 1–3); expected half-normal and normal order statistics (Sec. 3, Eqs. 7–8, p. 5); algorithm (p. 6); simulation procedures (Sec. 3.2, pp. 6–7); overdispersion examples (Secs. 4.1–4.2, Figs. 1–2, pp. 7–12); new model classes (Sec. 4.3, Figs. 3–6, pp. 12–19); Discussion (Sec. 5, pp. 18–20).

### [x] Weine, McPeek & Abney (2023) — Equal local levels Q–Q testing bands (`qqconf`)
- **File:** `sources/envelopes_qq_plots/weine_2023_qqconf_testing_bands.pdf`
- **Citation:** Weine, E., McPeek, M. S., & Abney, M. (2023). Application of equal local levels to improve Q-Q plot testing bands with R package qqconf. *Journal of Statistical Software*, 106(10). https://doi.org/10.18637/jss.v106.i10. *Published version.*
- **Type & length:** Journal article (software paper); 31 pages (pp. 1–31).
- **Used in:** `resid_qq()` (candidate simultaneous bands, with the caveat that lavaan residuals are dependent).
- **What to find here:**
  - **ELL:** the same pointwise level η at every order statistic, chosen to give global level α; bounds come from Beta quantiles. η depends only on n and α when the null distribution is fully known. Computed with FFT-based boundary crossing, look-up tables and an asymptotic formula (n > 100K), without simulation.
  - **Unknown normal parameters:** median + Sn is the default. Type I error at nominal 0.05 was .043, .044, .050 for n = 100, 500, 10,000; sample SD gave .001–.011 (very conservative); MAD about .10.
  - Better tail sensitivity than Kolmogorov–Smirnov: in the t(3) regression example (n = 100) ELL detects non-normality and KS does not.
  - **Limits:** assumes i.i.d. data; non-normal references with estimated parameters tend to be conservative in small samples; dependent data are named as a possible extension (simulation-based, known or estimated covariance).
- **Key sections / equations / pages:** local levels and two-sided ELL (Secs. 2.1–2.3, Eqs. 1–4, pp. 3–5); large-n approximation (Sec. 2.4, Eq. 5, pp. 5–6); one-sided ELL (Sec. 2.5, Eq. 6, p. 6); parameter estimation (Sec. 2.6, Table 1, pp. 7–8); regression residuals (Sec. 3.1, Figs. 1–5, pp. 8–12); p-value calibration (Sec. 3.2, pp. 13–16); GWAS (Sec. 3.3, pp. 16–20); Discussion (Sec. 4, pp. 20–21); algorithms (Apps. A–B, pp. 24–30).

### [x] Buja & Rolke (n.d.) — Calibration for simultaneity
- **File:** `sources/envelopes_qq_plots/buja_nd_calibration_simultaneity.pdf`
- **Citation:** Buja, A., & Rolke, W. (n.d.). *Calibration for simultaneity: (Re)sampling methods for simultaneous inference with applications to function estimation and functional data.* *Unpublished manuscript; the PDF prints no date, venue or DOI; often cited as 2006, but the latest reference in it is from 2003, so check the year before citing.*
- **Type & length:** Unpublished manuscript (partial survey and method); 37 pages (pp. 1–37).
- **Used in:** `resid_reference()` / `hopper_plot()` (rationale for calibrated simultaneous limits) and `resid_qq()`, `item_plot()` (simultaneous bands).
- **What to find here:**
  - **CfS:** restrict to a one-parameter family of nested bands (e.g., pointwise quantiles) and pick the member whose simulated simultaneous coverage equals 1 − α. Applies to fixed, permutation, bootstrap, posterior and predictive distributions.
  - **Numbers:** normal Q–Q with 506 values needs pointwise level about 0.0012 for simultaneous 0.10; ACE bootstrap bands at 1,006 points need 99.94% pointwise coverage for 90% simultaneous (equivalent Bonferroni factor 167).
  - Defines pointwise, adjusted and simultaneous p-values, the last being the minimum of the adjusted ones. Gives an equivalent rank-based calibration after Besag et al. (1995).
  - **Limits:** power and choice of statistics are not addressed; high coverage pushes far into the marginal tails; bootstrap bands are only approximate and regression confidence bands have bias problems; analytic Beta bands are not strictly valid after standardization.
- **Key sections / equations / pages:** idea (Sec. 1, pp. 1–3); history and band shapes (Sec. 2, Fig. 1, pp. 3–6); objections (Sec. 3, pp. 7–8); settings covered (Sec. 4, pp. 8–12); normal Q–Q (Sec. 5.1, Fig. 3, pp. 12–13); other applications (Secs. 5.2–5.5, pp. 13–24); framework (Secs. 6.1–6.3, Eq. 1, pp. 24–29); computation (Secs. 6.4–6.5, pp. 29–32); p-values (Sec. 7, pp. 32–34); Conclusions (p. 35); references (pp. 35–37).

### [x] Buja, Cook, Hofmann, Lawrence, Lee, Swayne & Wickham (2009) — Statistical inference for exploratory data analysis and model diagnostics
- **File:** `sources/envelopes_qq_plots/buja_2009_inference_model_diagnostics.pdf`
- **Citation:** Buja, A., Cook, D., Hofmann, H., Lawrence, M., Lee, E.-K., Swayne, D. F., & Wickham, H. (2009). Statistical inference for exploratory data analysis and model diagnostics. *Philosophical Transactions of the Royal Society A*, 367(1906), 4361–4383. https://doi.org/10.1098/rsta.2009.0120 *(Published journal version, downloaded from the Royal Society site.)*
- **Type & length:** Journal article (theme issue); 23 PDF pages, printed pp. 4361–4383.
- **Used in:** `hopper_plot()`, `resid_qq()`, `item_plot()`: rationale for judging a diagnostic plot against plots from data simulated under the fitted model.
- **What to find here:**
  - Plots act as test statistics and the viewer as the test. The null reference for composite hypotheses comes from conditional sampling, parametric bootstrap, or Bayesian posterior predictive sampling.
  - "Rorschach" protocol (null plots only) measures the analyst's family-wise false-discovery rate. "Lineup" protocol (real plot among 19 nulls) gives $p = 0.05$; with $K$ independent viewers, $p = P(X \ge k)$, $X \sim B(K, 1/20)$.
  - Examples cover permutation nulls, simulated normal histograms and residual rotation for linear-model residuals. An aside contrasts lineups with null-band envelopes, which lose curve-to-curve variation.
  - Limits: validity requires a viewer who has not seen the real plot; results depend on instructions and viewer; no SEM or latent-variable application.
- **Key sections / equations / pages:** Sec. 1 (pp. 4361–4364); discoveries as rejections and multiplicity (Sec. 2, pp. 4365–4367); reference distributions (Sec. 3, pp. 4367–4368); Rorschach (Sec. 4, pp. 4368–4369); lineup (Sec. 5, pp. 4369–4370); examples and solutions (Sec. 6, Figs. 3–8, pp. 4370–4380); null-band aside (p. 4380); caveats (Sec. 7, pp. 4380–4381). No numbered equations seen.

---

## E2. Simulated references, maximum-type tests and multiplicity

Folder: `sources/simulated_reference_max_tests/`

### [x] Hall & Wilson (1991) — Two guidelines for bootstrap hypothesis testing
- **File:** `sources/simulated_reference_max_tests/hall_1991_two_guidelines_bootstrap_hypothesis_testing.pdf`
- **Citation:** Hall, P., & Wilson, S. R. (1991). Two Guidelines for Bootstrap Hypothesis Testing. *Biometrics*, 47(2), 757–762. Stable URL: https://www.jstor.org/stable/2532163
- **Type & length:** Journal article; 7 PDF pages (JSTOR cover + pp. 757–762).
- **Used in:** Simulation/bootstrap-based diagnostic testing (ensuring null-consistent resampling and Studentized/pivotal statistics).
- **What to find here:**
  - **Guideline 1:** Resample in a way that reflects $H_0$ (e.g., parametric bootstrap from the fitted `lavaan` null model, or centred residuals); violating this causes power to collapse when $H_0$ is far from true.
  - **Guideline 2:** Use asymptotically pivotal (Studentized / bootstrap-pivoted) statistics $(\hat{\theta}^* - \hat{\theta})/\hat{\sigma}^*$ to improve level accuracy when a stable scale estimator exists.
- **Key sections / equations / pages:** Guidelines 1 & 2, Eq. 2.1 (Sec. 2, pp. 758–759); Worked examples incl. centred residuals & LR pivoting (Sec. 3, Tables 1–3, pp. 759–762).

### [x] Gelman, Meng & Stern (1996) — Posterior predictive assessment with realized discrepancies
- **File:** `sources/simulated_reference_max_tests/gelman_1996_posterior_predictive_assessment.pdf`
- **Citation:** Gelman, A., Meng, X.-L., & Stern, H. (1996). Posterior predictive assessment of model fitness via realized discrepancies. *Statistica Sinica, 6*(4), 733–760. No DOI printed (JSTOR stable URL https://www.jstor.org/stable/24306036).
- **Type & length:** Journal article (theory, examples); 29 PDF pages (JSTOR cover + pp. 733–760). The article's first page prints 733–807 (with discussion); the file ends at p. 760 with the start of D. Draper's comment; discussion and rejoinder are not in it.
- **Used in:** planned person-fit function: theory for the choice of reference distribution (parameters at estimates vs. drawn; realized vs. minimum discrepancy).
- **What to find here:**
  - Posterior predictive p-value = classical p-value averaged over the posterior (Eq. 5, p. 738); identical to the sampling one if the statistic is pivotal (p. 738).
  - Discrepancies may depend on parameters, $D(y;\theta)$; simulate θ from the posterior, then data, compare $D(y^{rep};\theta)$ with $D(y;\theta)$ (Eqs. 6–7, p. 740; steps p. 741; scatterplot recommended, pp. 741–742).
  - Linear model, flat prior: realized χ² discrepancy is referred to $\chi^2_n-\chi^2_k$ instead of $\chi^2_{n-k}$, hence larger p-values (p. 743); example n = 250, k = 200, observed 80: 3 SD out vs. unremarkable.
  - With an informative prior the minimum-discrepancy p-value is unchanged in the linear case; realized and average ones then measure fit of prior and likelihood (p. 744).
  - Plug-in simulation at the MLE (mortality data): p = 16%, called conservative because the MLE lies on the constraint boundary; posterior predictive 10%, realized 6.3% (pp. 746, 749–750). So the ordering of realized and minimum is not general with constraints or priors.
  - Replication type must be chosen: same θ, new θ from the prior, or new θ from fixed hyperparameters (Fig. 1a–c, p. 739; pp. 754–755).
  - Limits: no simulation of Type I error; the paper calls the frequentist properties generally reasonable and refers to Meng (1994) (p. 754); nothing on person fit.
- **Key sections / equations / pages:** Eqs. 2–5, pp. 737–738; Eqs. 6–7, p. 740; $D_{min}$, $D_{avg}$, p. 741; Eqs. 8–9, p. 742; linear-model result, p. 743; §4, pp. 754–758.

### [x] Horn (1965) — Parallel analysis for the number of factors
- **File:** `sources/simulated_reference_max_tests/horn_1965_number_of_factors.pdf`
- **Citation:** Horn, J. L. (1965). A rationale and test for the number of factors in factor analysis. *Psychometrika*, 30(2), 179–185. https://doi.org/10.1007/bf02289447. *Published version (scan).*
- **Type & length:** Journal article; 7 pages (pp. 179–185).
- **Used in:** `resid_reference()`, `hopper_plot()`: origin of comparing ordered sample quantities rank by rank with a simulated null. It concerns eigenvalues, not residual correlations.
- **What to find here:**
  - **Rationale:** sampling error and least-squares "bias" inflate the leading latent roots even for unrelated variables, so the root-greater-than-one rule needs correcting.
  - **Method:** generate K random data matrices (m variables by N subjects), average the first roots, the second roots and so on, and take the number of factors where the real-data curve meets the random curve.
  - **Example:** 65 measures, N = 297, one random matrix only (K = 1). There are 16 real roots above 1.0, but the method indicates 9 factors (root 9: 1.62 vs 1.61; root 10: 1.39 vs 1.56).
  - **Limits:** offered as a temporary expedient until theory exists. There are no quantiles, error rate or allowance for dependence between roots, and the normality of the random data matters for the expectations.
- **Key sections / equations / pages:** rationale (Sec. 1, pp. 179–181; Fig. 1, p. 180); procedure (Sec. 2, pp. 181–182); example (Sec. 3, pp. 182–184; Table 1, p. 183; Fig. 2, p. 184). There are no numbered equations.

### [x] Buja & Eyuboglu (1992) — Quasi-inferential and permutation parallel analysis
- **File:** `sources/simulated_reference_max_tests/buja_1992_remarks_parallel_analysis.pdf`
- **Citation:** Buja, A., & Eyuboglu, N. (1992). Remarks on parallel analysis. *Multivariate Behavioral Research*, 27(4), 509–540. https://doi.org/10.1207/s15327906mbr2704_2. *Published version (Taylor & Francis scan with a cover page).*
- **Type & length:** Journal article (methods and simulation); 33 PDF pages (cover plus pp. 509–540; PDF page = printed page − 507).
- **Used in:** `resid_reference()`, `hopper_plot()`: rank-wise null quantiles and p-values for ordered statistics, and the caveat on reading ranks after the first.
- **What to find here:**
  - **Methods:** null quantiles replace Horn's means. The null is generated by permuting each column independently (or from normal deviates), with p = (number of null values ≥ observed + 1)/(R + 1) at each rank.
  - **Example** (15 items, N = 28, R = 499): the first three eigenvalues are 5.54, 2.46 and 1.81, with p = .002, .026 and .524. Null medians for ranks 1 and 2 are 2.53 and 2.10.
  - **Robustness:** with four non-normal distributions and 1000 replications, null quantiles stayed within ±0.04 of the normal ones in all but 3 of 1280 cases (maximum 0.07).
  - **Limits:** inference is "quasi" for all ranks but the first, and no joint band or joint test across ranks is given. Appendix tables cover N from 20 to 200 (2500 replications).
- **Key sections / equations / pages:** aims and quasi-inference (pp. 510–512); permutation scheme and algorithm (pp. 512–515); PCA results (Table 1, p. 516; Figs. 1–2, pp. 517–518); summation constraint (pp. 518–519); principal factor analysis (pp. 519–522; Table 2, p. 519); resistant correlations (pp. 522–525); loadings (pp. 525–527; Table 5); marginal distributions (pp. 528–529); tables (pp. 529–530); Summary (p. 530); Appendix (pp. 533–540; eigenvalue quantiles pp. 533–536).

### [x] Hothorn, Bretz & Westfall (2008) — Simultaneous inference in general parametric models
- **File:** `sources/simulated_reference_max_tests/hothorn_2008_simultaneous_inference.pdf`
- **Citation:** Hothorn, T., Bretz, F., & Westfall, P. (2008). Simultaneous inference in general parametric models. *Biometrical Journal*, 50(3), 346–363. https://doi.org/10.1002/bimj.200810425 *(The PDF is Technical Report Number 019, Department of Statistics, University of Munich, dated February 15, 2008, not the journal version.)*
- **Type & length:** Technical report (methods and software paper, `multcomp`); 25 PDF pages, printed pp. 1–23 in the body (printed page = PDF page − 2).
- **Used in:** `resid_reference()`, `hopper_plot()`, `resid_qq()`: theory for max-type, family-wise error controlling limits for many correlated, asymptotically normal residual statistics.
- **What to find here:**
  - Requires only an asymptotically normal $\hat\vartheta_n$ with a consistent covariance estimate. Linear functions $K\theta$ are standardized and referred to $N_k(0,\mathbf{R})$, or to multivariate $t$ in the exact linear-model case.
  - Single-step max-$|t|$ test: global $p = 1 - g(\mathbf{R}_n, \max|t|)$, adjusted $p_j = 1 - g(\mathbf{R}_n, |t_j|)$, and simultaneous CIs with one critical value $q_\alpha$. Closed-testing step-down extensions always improve on it.
  - Alpha-synuclein example: $q = 2.3718$. The "long − short" adjusted $p$ changes from .0615 to .0227 with a sandwich covariance, so the choice of covariance estimator matters.
  - Limits: inference is asymptotic except in the normal linear model. The illustrations are applied examples, and no simulation study was found of error rates. SEM and residual statistics are not treated.
- **Key sections / equations / pages:** Model and limit distribution (Sec. 2, Eqs. 1–4, pp. 1–3); global max-$t$ (Sec. 3.1, Eq. 5, pp. 4–5); adjusted $p$-values, simultaneous CIs, closed testing (Sec. 3.2, pp. 5–6); applications including robust covariance (Sec. 4, pp. 6–8); `glht()` (Sec. 5, pp. 8–9); examples (Sec. 6.1–6.5, pp. 9–19; Figs. 1–4); Conclusion (Sec. 7, pp. 19–20).

### [x] Gandy & Hahn (2016) — A framework for Monte Carlo based multiple testing
- **File:** `sources/simulated_reference_max_tests/gandy_2016_monte_carlo_multiple_testing.pdf`
- **Citation:** Gandy, A., & Hahn, G. (2016). A framework for Monte Carlo based multiple testing. *Scandinavian Journal of Statistics*, 43(4), 1046–1063. https://doi.org/10.1111/sjos.12228
- **Type & length:** Methodological article (theory with proofs and one real-data example); 19 PDF pages (JSTOR cover, then pp. 1046–1063).
- **Used in:** `item_fit()`: how many simulated datasets are needed before the Holm decisions no longer depend on the random draws.
- **What to find here:**
  - Aim: get the same rejections as with exact p-values. Each p-value has a confidence sequence; the multiple testing procedure is applied once to the upper and once to the lower limits, giving sets of rejected, not rejected and undecided hypotheses (Algorithm 1, p. 1049; p. 1052).
  - The guarantee needs a monotone procedure. Convergence also needs it to be "well-behaved" (Condition 1, pp. 1050–1051) and the intervals to shrink (Theorem 1, p. 1051). Bonferroni, Šidák, Holm, Hochberg, Rom, Benjamini–Hochberg, Benjamini–Yekutieli and Shaffer qualify (pp. 1054–1055); Hommel does not (p. 1063).
  - "Improved naive method": Lai's (1976) sequence, the two roots in p of $(n+1)\binom{n}{x}p^x(1-p)^{n-x}=\beta$, with $\beta=\epsilon/m$. All decisions made are correct with probability at least $1-\epsilon$, also when stopping at a fixed number of samples (pp. 1049–1052).
  - Real data, m = 3465, Benjamini–Hochberg, 1,000 repetitions: with a fixed 100, 1,000 and 10,000 samples per hypothesis, 349, 107 and 33 hypotheses change their decision in more than 1% of runs; with the method (ε = .01) none, but 3303.2, 591.5 and 191.4 stay undecided with the plug-in threshold, and 3093.0, 320.5 and 106.0 with the Hoeffding interval (Table 1, p. 1056).
  - Samples are said to be drawn separately for each hypothesis (p. 1046); datasets shared by all hypotheses are not discussed. Our reading: the union bound (p. 1052) does not need independence between hypotheses, the Hoeffding interval of Example 2 (p. 1053) does.
  - Nothing on (b + 1)/(B + 1) against b/B; the guarantee concerns the decisions of the exact p-values, not the level of a test with few samples.
- **Key sections / equations / pages:** Algorithm 1 (p. 1049); Lemma 1, Condition 1, Theorem 1 (pp. 1050–1051); recipe (p. 1052); step-up and step-down procedures (Eqs. 2–3, Condition 2, pp. 1053–1055); Table 1 (p. 1056). The text gives m as 3466 on p. 1047 and 3465 on p. 1056.

### [x] Guo & Tang (2021) — Maximum-type specification tests for covariance structures
- **File:** `sources/simulated_reference_max_tests/guo_2021_specification_tests_covariance_structures.pdf`
- **Citation:** Guo, X., & Tang, C. Y. (2021). Specification tests for covariance structures in high-dimensional statistical models. *Biometrika*, 108(2), 335–351. https://doi.org/10.1093/biomet/asaa073. *Published version; the supplementary material (proofs, further simulations, least-squares details) is not in the PDF.*
- **Type & length:** Journal article (theory, simulations, data example); 18 PDF pages (pp. 335–351).
- **Used in:** `resid_reference()`, `hopper_plot()`: closest theoretical precedent for a simulated reference of the **largest** residual covariance or correlation that includes parameter estimation and does not refit the model.
- **What to find here:**
  - Statistic $\max\sqrt{T}\,|\hat\sigma_{ij} - \sigma_{ij}(\hat\theta)|$ (and the version for correlations) for a covariance structure with estimated parameters. The null distribution comes from a Gaussian multiplier bootstrap whose summands subtract the first-order effect of $\hat\theta$, $\partial\sigma_{ij}/\partial\theta^\top\, \hat g$ (Eqs. 12–13). Without that term the level is far from nominal (Fig. 1, p. 348).
  - Covers errors of an additive model with observed regressors and, in Sec. 2.3, a latent factor model estimated by principal components. There the tested matrix is the covariance of the estimated errors $\hat u = y - \tilde B\tilde z$, not observed minus model-implied correlations.
  - Relation to `lavDiag` (inference, not stated in the paper): with $\Sigma(\theta)$ of a CFA in Eq. 11 the multiplier draws have the covariance $Q\hat\Gamma Q^\top$ with the distribution-free $\hat\Gamma$, so the reference for the first rank is a special case of the same idea. The paper does not mention SEM or CFA; its examples are homogeneous variance, autoregressive and equal-correlation structures.
  - Limits: only the maximum, no lower ranks and no band; continuous data with exponential tails; the latent-factor version needs large p (weaker results for small p, p. 348); the maximum is sensitive to sparse strong deviations (Theorem 3) and less sensitive to many small ones than tests based on squared differences (p. 349).
- **Key sections / equations / pages:** settings and hypotheses (Sec. 2.1, Eqs. 1–2, pp. 337–338); maximum statistic, correction term and multiplier bootstrap (Sec. 2.2, Eqs. 3–10, Theorems 1–5, pp. 338–342); latent factor models (Sec. 2.3, Theorem 6, pp. 342–343); nuisance parameters (Sec. 2.4, Eqs. 11–15, Theorems 7–10, pp. 343–347); simulations with T = 200 and 500 replications (Sec. 3, Figs. 1–2, pp. 347–349); weather data (Sec. 4, pp. 348–349).

### [x] Chernozhukov, Chetverikov & Kato (2013) — Gaussian approximation and multiplier bootstrap for maxima
- **File:** `sources/simulated_reference_max_tests/chernozhukov_2013_gaussian_approximations_maxima.pdf`
- **Citation:** Chernozhukov, V., Chetverikov, D., & Kato, K. (2013). Gaussian approximations and multiplier bootstrap for maxima of sums of high-dimensional random vectors. *The Annals of Statistics*, 41(6), 2786–2819. https://doi.org/10.1214/13-aos1161 *(PDF version: arXiv:1212.6906v6 [math.ST], 23 Jan 2018, marked "Submitted to the Annals of Statistics", with appendices.)*
- **Type & length:** Journal article (theory), arXiv version; 68 PDF pages.
- **Used in:** `hopper_plot()`, `resid_reference()`: theoretical background for calibrating a maximum of many dependent statistics by simulation that keeps their correlation.
- **What to find here:**
  - The maximum of a normalized sum of independent p-vectors is approximated by the maximum of a Gaussian vector with the same covariance, even for p much larger than n. The Kolmogorov distance is at most Cn^(-c) under moment and growth conditions, with no restriction on the correlations between coordinates.
  - A Gaussian multiplier (wild) bootstrap estimates the quantiles when the covariance is unknown. Theorem 3.2 covers statistics that are only approximately averages, and Theorem 5.1 gives a stepdown procedure with strong FWER control using estimated influence functions.
  - Simulations concern Dantzig selector prediction error, not test size. With non-Gaussian, heteroscedastic noise, σ0 = 0.5 and ρ = 0, the error is 0.656 (canonical penalty), 0.252 (Gaussian approximation) and 0.393 (multiplier bootstrap).
  - Limits: the results concern maxima of (approximate) sample means. They do not treat residual correlations of a fitted SEM or lower-ranked order statistics.
- **Key sections / equations / pages:** Introduction, Eqs. 1–6, Figure 1 (pp. 1–5); Theorem 2.1 (p. 7); Lemma 2.1 and Theorem 2.2 (p. 8); Corollary 2.1 (p. 10); Lemma 3.1 (p. 11); Eqs. 12–13 and Theorem 3.1 (pp. 11–12); Eqs. 14–15 and Theorem 3.2 (p. 13); stepdown, Eqs. 20–23 (pp. 21–22); Theorem 5.1 (p. 23); Monte Carlo, Appendix G, Tables 1–2 (pp. 42–45).

### [x] Kojadinovic & Yan (2012) — Multiplier bootstrap instead of the parametric bootstrap
- **File:** `sources/simulated_reference_max_tests/kojadinovic_2012_weighted_bootstrap_goodness_of_fit.pdf`
- **Citation:** Kojadinovic, I., & Yan, J. (2012). Goodness-of-fit testing based on a weighted bootstrap: A fast large-sample alternative to the parametric bootstrap. *The Canadian Journal of Statistics*, 40(3), 480–500. https://doi.org/10.1002/cjs.11135 (the PDF prints only 10.1002/cjs)
- **Type & length:** Methodological article with theory, simulations and a financial example; 22 PDF pages (JSTOR cover, then pp. 480–500).
- **Used in:** `item_fit()`: a possible faster reference that does not fit the model again.
- **What to find here:**
  - Statistics from the difference between the empirical and the fitted distribution function: Cramér–von Mises and Kolmogorov–Smirnov, also evaluated only at the data points (Eqs. 2, 3, 6, 7, pp. 481, 486).
  - Replicate: $n^{-1/2}\sum_i (Z_i-\bar Z)\{1(X_i\le x)-\psi_{\theta_n}(X_i)^\top \dot F_{\theta_n}(x)\}$ with random Z of mean 0 and variance 1 (Eq. 5, p. 485). The influence function $\psi$ and the gradient $\dot F$ are needed once; the estimator must be asymptotically linear (A5, p. 484); for maximum likelihood $\psi$ = inverse information × score (p. 487).
  - Design: absolutely continuous distributions in 1, 2 and 3 dimensions, n = 100–500, 1,000 samples, 5% level, normal multipliers; the number of multiplier or bootstrap replicates is not stated (pp. 486–492).
  - One dimension: levels near 5% already at n = 100; the parametric bootstrap has more power at small n (normal fitted, logistic data, n = 100: 21.1 against 14.4%), and the gap mostly closes with n (Table 1, p. 489).
  - Two and three dimensions: the multiplier test is conservative at small n (down to 1.6% in three dimensions). In two dimensions the gap to the parametric bootstrap remains at n = 500 for Clayton data (69.0 against 85.8%; 26.8 against 36.5%), although the text says it tends to vanish (Tables 2–3, pp. 490–492). With a t distribution with 3 df in three dimensions it is liberal, 8.6–12.9% (Table 4, p. 493).
  - Time on one processor: 9 against 14–43 s (one variable), 98 against 14,970 s (two), 256 against 59,902 s (three) (Table 5, p. 494).
  - Limits: independent, identically distributed continuous data; no discrete data, latent variables or conditional distributions.
- **Key sections / equations / pages:** assumptions (A1–A5, pp. 483–484); procedure (pp. 485–486); Tables 1–3 (pp. 489–492); times (pp. 494–495).

### [x] Fan, Shao & Zhou (2018) — Maximum spurious correlations
- **File:** `sources/simulated_reference_max_tests/fan_2018_maximum_spurious_correlations.pdf`
- **Citation:** Fan, J., Shao, Q.-M., & Zhou, W.-X. (2018). Are discoveries spurious? Distributions of maximum spurious correlations and their applications. *The Annals of Statistics*, 46(3). https://doi.org/10.1214/17-aos1575 *(PDF version: arXiv:1502.04237v4 [math.ST], 21 Jul 2017, marked "Submitted to the Annals of Statistics", with supplementary material.)*
- **Type & length:** Journal article (theory, simulations, data example), arXiv version; 66 PDF pages.
- **Used in:** `hopper_plot()`, `resid_reference()`: shows that a largest absolute correlation is large under the null and must be judged against a simulated reference, also when it is computed from fitted residuals.
- **What to find here:**
  - Derives the null distribution of the largest (multiple) correlation between a variable and the best s of p covariates (Theorem 3.1), and a multiplier bootstrap for it (Theorem 3.2), with a corrected version that stays between 0 and 1.
  - Estimated residuals: after sparse regression (oracle or one-step LLA fit), the limit of the maximum residual–covariate correlation is governed by the Schur complement covariance (Theorems 4.1–4.2). The bootstrap must be adjusted by first regressing the unselected covariates on the selected ones (Eq. 5.9).
  - Simulations with p = 2000 and n = 400–1200 (200 data sets): at nominal 10% the mean sizes are 8.67–9.97% (isotropic, Table 1) and 9.04–10.48% (anisotropic, Table 2). At nominal 5% they are 3.78–5.62% and 4.39–5.71%.
  - Limits: concerns correlations between a response or residual and many covariates in regression, not all pairs of residuals from a factor model. Requires sub-Gaussian data and growth conditions on p.
- **Key sections / equations / pages:** Introduction (pp. 1–6); Conditions 2.1–2.2 (p. 7); Theorem 3.1 (pp. 8–9); Eqs. 3.9–3.12 and Theorem 3.2 (pp. 11–12); sparse linear models, Theorems 4.1–4.2 (pp. 12–15); applications, exogeneity test Eqs. 5.5–5.9 (pp. 15–19); simulations and gene data, Tables 1–5 (pp. 19–26); supplementary Table 6 (p. 66).

### [x] Heiny, Mikosch & Yslas (2021) — Extremes of off-diagonal sample covariances and correlations
- **File:** `sources/simulated_reference_max_tests/heiny_2021_off_diagonal_entries.pdf`
- **Citation:** Heiny, J., Mikosch, T., & Yslas, J. (2021). Point process convergence for the off-diagonal entries of sample covariance matrices. *The Annals of Applied Probability*, 31(2), 538–560. https://doi.org/10.1214/20-aap1597 *(PDF version: arXiv:2002.07771v2 [math.PR], 9 Nov 2020.)*
- **Type & length:** Journal article (probability theory), arXiv version; 22 PDF pages.
- **Used in:** `hopper_plot()`, `resid_reference()`: asymptotic background on the joint behaviour of the k largest of all pairwise correlations, the ranked quantities the functions compare.
- **What to find here:**
  - Point process convergence of the off-diagonal sample covariances (Theorem 3.2) and correlations (Theorem 3.7) to a Poisson limit. The maximum is therefore asymptotically Gumbel, and the k largest values converge jointly (Corollaries 3.3 and 3.8).
  - Under a finite s-th moment the results need p = O(n^((s−2)/4)). Lighter tails allow faster growth of p.
  - Proposes independence tests based on the k largest entries or their spacings (Sec. 4.3).
  - Limits: assumes iid entries, or at least independent components. It has no model fitting or estimated residuals, and no simulations were found. Asymptotic in p and n.
- **Key sections / equations / pages:** Introduction and Jiang's Gumbel limits, Eqs. 1.1–1.5 (pp. 1–3); centering d_p, Eq. 2.2, and Theorem 2.1 (p. 4); Theorem 3.2 (p. 6); Corollary 3.3 (p. 7); Theorem 3.7 and Corollary 3.8 (p. 9); independence test (p. 11); proof of Theorem 3.7 (pp. 17–18).

### [x] Leung & Drton (2018) — Algebraic tests of Gaussian latent tree models
- **File:** `sources/simulated_reference_max_tests/leung_2018_gaussian_latent_tree_tests.pdf`
- **Citation:** Leung, D., & Drton, M. (2018). Algebraic tests of general Gaussian latent tree models. arXiv:1810.11526. https://arxiv.org/abs/1810.11526 *(PDF version: arXiv:1810.11526v1 [math.ST], 26 Oct 2018, marked "Preprint. Work in progress.")*
- **Type & length:** Preprint (conference-style paper with supplement); 11 PDF pages.
- **Used in:** `hopper_plot()`, `resid_reference()`: related approach that tests a one-factor model with a maximum statistic calibrated by multiplier bootstrap.
- **What to find here:**
  - Gives polynomial equality and inequality constraints that characterize Gaussian latent tree models. For the star tree (one factor) the equalities are the vanishing tetrads.
  - Test statistic: the maximum studentized unbiased tetrad estimate, with a batched multiplier bootstrap (batch size 3, 1000 multiplier sets). The model is not fitted, so no estimated residuals are involved.
  - 500 replications, shown in figures only. For (m, n) = (20, 250) and (20, 500), the test is conservative at practical levels in the regular setup and behaves better than the likelihood ratio test near singularities. For m = 100 and n = 250 (10,000 randomly chosen tetrads), the likelihood ratio test fails to control type I error.
  - Limits: experiments cover only one-factor Gaussian models and test size (no power). The theory is not adapted to this application, and batch size choice is left open.
- **Key sections / equations / pages:** Introduction (pp. 1–2); Lemma 2.1 and Corollary 2.2 (pp. 3–4); one-factor model and tetrads, Eqs. 3.1–3.2 (p. 4); bootstrap test, Eqs. 3.3–3.8 (pp. 5–6); experiments, Figures 4.1–4.2 (pp. 6–8); Discussion (pp. 8–9).

### [x] Spector, Barber, Hastie, Kahn & Candès (2024) — Mosaic permutation test for factor models
- **File:** `sources/simulated_reference_max_tests/spector_2024_mosaic_permutation_test.pdf`
- **Citation:** Spector, A., Barber, R. F., Hastie, T., Kahn, R. N., & Candès, E. (2024). The mosaic permutation test: an exact and nonparametric goodness-of-fit test for factor models. arXiv:2404.15017. https://arxiv.org/abs/2404.15017 *(PDF version: arXiv:2404.15017v2 [stat.ME], 26 Sep 2024; dated September 30, 2024.)*
- **Type & length:** Preprint (method, theory, application); 42 PDF pages.
- **Used in:** `hopper_plot()`, `resid_reference()`: warns that estimated residuals are dependent even under a correct model, so naive permutation or bootstrap of the largest residual correlations is invalid.
- **What to find here:**
  - With OLS residuals, a naive permutation test and a naive bootstrap give essentially 100% false positives in a semisynthetic example (T = 350, p = 183, k = 18).
  - Mosaic test: estimate residuals separately in tiles (batches of observations × groups of variables) and permute rows within tiles. The p-value is exact in finite samples for any test statistic under local exchangeability (Theorem 3.2), including maximum and quantile-of-maximum absolute correlation statistics.
  - Simulations with T = 50: little power loss against an oracle test on OLS residuals (average difference 3%, maximum 10%). The application is to the BlackRock equity risk model.
  - Limits: the exposures (loadings) must be known and locally constant, and the regressions must be unregularized. It therefore does not transfer directly to SEMs with estimated loadings (inference; the authors list psychology as a possible domain for pre-existing factor models, p. 24).
- **Key sections / equations / pages:** Motivation and maximum-correlation statistic (pp. 1–4); invalid naive tests, Eqs. 2.3–2.5 (pp. 9–10); two-group version, Theorem 3.1 (pp. 11–12); Algorithm 1, Theorem 3.2, default tiling (pp. 12–15); application (pp. 15–20); adaptive statistics, Eq. 5.1, Algorithm 2, Lemma 5.1 (pp. 21–23); power simulations, Figure 10 (pp. 23–25); Discussion (pp. 24–25).

---

## F1. Person fit from distances and factor analysis, outliers and influential cases

Folder: `sources/person_fit_distances/`

Synthesis of sections F1 to F3 for `person_fit()`, with the formulas and open questions:
`dev/research_notes/person_fit.md`.

### [x] Yuan, Fung & Reise (2004) — Three Mahalanobis distances and unidimensionality
- **File:** `sources/person_fit_distances/yuan_2004_three_mahalanobis_distances.pdf`
- **Citation:** Yuan, K.-H., Fung, W. K., & Reise, S. P. (2004). Three Mahalanobis distances and their role in assessing unidimensionality. *British Journal of Mathematical and Statistical Psychology, 57*, 151–165. https://doi.org/10.1348/000711004849231 *(DOI not printed in the PDF; scan without a text layer.)*
- **Type & length:** Journal article (method and three real-data illustrations; no simulation); 15 PDF pages (pp. 151–165; scan without text layer).
- **Used in:** planned person-fit function: the original derivation of the residual-based distance and why it is preferred to the total distance.
- **What to find here:**
  - Compares d_c (saturated μ, Σ), d_s (structured covariance) and d_r (Bartlett residuals) in a one-factor model (pp. 153–155).
  - d_s grows with an extreme factor score or with deviation from the model; only d_r isolates the latter (pp. 154–155).
  - Distances are used as Huber-type case weights in iteratively reweighted least squares, not as a test (pp. 156–157).
  - Data: six spatial tests (N = 145), six NEO extraversion facets (N = 830), 12 somatization items scored 1–4 (N = 419); φ = .05–.20 (pp. 158–163).
  - Downweighting by d_r always reduced the mean absolute standardized residual, e.g. ×10 from .421 to .363 in example 1 (Table 1, p. 159); d_c and d_s did not do so consistently.
  - d_r downweighted 38, 191 and 222 cases at φ = .2 (pp. 160–161). The authors do not know whether flagged cases are true outliers (p. 163).
- **Key sections / equations / pages:** eqs. 1–2 (d_c, one-factor model, p. 153); eqs. 3–5 (d_s, p. 154); d_r (p. 155); weights and IRLS, eq. 6 (p. 156); reliability, eqs. 7–9 (p. 157); Tables 1–3 (pp. 159–162); limits (p. 163).

### [x] Yuan & Zhong (2008) — Outliers, leverage observations and influential cases in factor analysis
- **File:** `sources/person_fit_distances/yuan_2008_outliers_leverage_factor_analysis.pdf`
- **Citation:** Yuan, K.-H., & Zhong, X. (2008). Outliers, leverage observations, and influential cases in factor analysis: Using robust procedures to minimize their effect. *Sociological Methodology, 38*, 329–368. https://doi.org/10.1111/j.1467-9531.2008.00198.x *(journal, volume and DOI are not printed in the scan; taken from the Scite record.)*
- **Type & length:** Journal article (analysis plus manipulated real-data examples; no Monte Carlo study); 41 PDF pages (pp. 329–368 and one contributors page), scan without text layer.
- **Used in:** planned person-fit function: definitions of outlier and good/bad leverage case, the multi-factor residual distance, and the masking warning.
- **What to find here:**
  - Definitions, by analogy with regression (pp. 332–334): leverage observation = factor vector f_i far from the centre; good if e_i is small, bad if e_i is large; outlier = large e_i whatever f_i; influential = its inclusion changes the estimates or the model assessment.
  - Effect under normal-theory ML (pp. 335–336, 361–362): good leverage cases enlarge factor (co)variances but leave T_ML essentially unchanged; outliers and bad leverage cases bias the estimates in general and distort T_ML.
  - Holzinger–Swineford, 9 variables, 3 factors, n = 145, 5 changed cases (pp. 345–352): T_ML (df = 24) is 51.187 original, 83.144 with 5 rescaled cases, 48.870 with good leverage, 227.605 with bad leverage (Tables 1a, 2–4). With Huber weights on the residual distance (φ = .25): 46.481, 47.799, 43.332, 48.770.
  - Better-fitting model with one cross-loading (df = 23, pp. 353–356): T_ML 28.098 original (p = .212), 54.431, 27.511 and 150.762 (Tables 5–8); the robust statistics stay between 21.8 and 29.0.
  - Three robust IRLS estimators (pp. 342–344, 361–362): weights from the total distance d_c downweight all outlying cases; from the structured-covariance distance d_s also, telling good from bad leverage only partly; only the residual distance d_r leaves good leverage cases alone.
  - Masking (Data Set 7, n = 155; pp. 357–361, Tables 9–10): all 5 bad leverage cases are in the top 15 of each robust method; the ML regression-score residual distance and case-weight perturbation find 4 of them; the former ranks case 151 71st.
  - Limits (pp. 362–363): χ² reference for the robust T may not control Type I error (bootstrap advised); φ between .05 and .25 suggested; examples only, continuous variables only.
- **Key sections / equations / pages:** model and definitions Eqs. (1)–(2), pp. 333–334; ML effect pp. 335–336; distances d_c, d_i, d_s pp. 337–339, Eqs. (6)–(8); d_r Eq. (9) and Ω, p. 341; regression-score residual Eq. (10), p. 342; Huber weights and IRLS Eqs. (11a–b), pp. 342–343; robust LR statistic Eq. (12), p. 345; contamination schemes Eqs. (14)–(16), pp. 348–351; Tables 9–10, pp. 358–360; general SEM Eqs. (18)–(19), pp. 363–366.

### [x] Yuan & Hayashi (2010) — SEM diagnosis using two scatter plots
- **File:** `sources/person_fit_distances/yuan_2010_diagnosis_two_scatter_plots.pdf`
- **Citation:** Yuan, K.-H., & Hayashi, K. (2010). Fitting data to model: Structural equation modeling diagnosis using two scatter plots. *Psychological Methods, 15*(4), 335–351. https://doi.org/10.1037/a0020140
- **Type & length:** Journal article (method and two real-data illustrations; no simulation study); 17 PDF pages (pp. 335–351; PDF page = printed page − 334).
- **Used in:** `person_fit()` (residual distance, `.person_fit_distance()`) and `person_fit_plot(type = "scatter")` (plot 1 with p-values instead of distances; distance of the factor scores, `.person_fit_extreme()`).
- **What to find here:**
  - Plot 1: d_r (vertical) against d_f (horizontal) with .01 chi critical lines; four quadrants: normal cases, good leverage, outliers, bad leverage (both) (p. 339).
  - Plot 2: ordered d_r against quantiles of chi with p − q df; potential outliers are read as isolated clusters, not only as points over a line (p. 340).
  - Bartlett rather than regression scores: regression-score residuals mix outliers with leverage (p. 338; Appendix A, p. 350).
  - All parameters are estimated robustly (Huber-type weights) to avoid masking; φ = .05 even for near-normal data; .05–.20 makes little difference (pp. 338, 341, 347).
  - Data set 1 (Mardia et al., n = 88, 5 tests): case 81 is a good leverage case under two factors (cut-offs x = 3.035, y = 3.368) and an outlier under one factor (d_r = 4.845) (pp. 342–344; Table 6, p. 348).
  - Data set 2 (n = 335, 10 variables, SEM, df = 29): T_ML falls from 48.960 to 32.431 after removing 19 cases (about 6%) (Table 4, p. 346).
  - Advice: judge clusters by the change in T_ML; do not keep removing past about 10% of cases, respecify the model or use multiple-group or mixture models (pp. 346–347).
- **Key sections / equations / pages:** eqs. 3–5 (Bartlett score, residual, p. 337); eqs. 6–8, 10 (distances, Huber weights, p. 338); eqs. 11–12 (residual distance, p. 339); two plots (pp. 339–340); eqs. 13–17 and LISREL mapping (pp. 340–341); Figs. 2–3 (pp. 342–343), 5–6 (pp. 345–346).

### [x] Mansolf & Reise (2018) — Mahalanobis distances of cases for ordered categorical data
- **File:** `sources/person_fit_distances/mansolf_2018_case_diagnostics_ordered_categorical.pdf`
- **Citation:** Mansolf, M., & Reise, S. P. (2018). Case diagnostics for factor analysis of ordered categorical data with applications to person-fit measurement. *Structural Equation Modeling: A Multidisciplinary Journal, 25*(1), 86–100. https://doi.org/10.1080/10705511.2017.1367926
- **Type & length:** Journal article (method, small illustrative simulation, real data); 16 PDF pages (cover + pp. 86–100; PDF page = printed page − 84).
- **Used in:** planned person-fit function: the residual-based distance for ordinal items (expected d_r over the latent responses) and its chi-square calibration.
- **What to find here:**
  - Four distances (saturated d_c, model-implied d_s, factor-score d_f, residual d_r) and their Monte Carlo versions d_c\*, d_s\*, d_f\*, d_r\* for ordinal data (pp. 88–89).
  - d_r equals Ferrando's lco when residuals are locally independent; d_r also allows correlated residuals (p. 90; proof pp. 99–100).
  - Simulation: parameters of the 10-item, 4-category Rosenberg scale (one factor, DWLS in lavaan, N = 46,546); 10,000 simulated persons; 5, 10 and 40 items; true and estimated traits (p. 92).
  - The standardized d_rz\* is centred near 0 but has variance below 1 in all conditions; skewed with 5 items, near normal in shape with 10 or 40 (pp. 92–93, Figs. 1–2). Only histograms; no means, variances or rejection rates are tabulated.
  - d_rz\* and z_h correlate below −.95 in all conditions (p. 94); both are nearly unrelated to trait level, with better fit for extreme trait values (p. 94, Figs. 3–4).
  - Real data, 99% chi critical values: 5.7% flagged by continuous d_r vs. 3.6% by d_r\* (unidimensional model); r = .95 (p. 96). Of d_r flags 61.2% are also d_r\* flags; of d_r\* flags 99% are d_r flags (p. 96).
  - Limits: one instrument, no factorial design, missing data deleted (p. 92), no multigroup or mixed-item evaluation.
- **Key sections / equations / pages:** Eqs. 1–7 (distances, p. 88); eqs. 8–9 (ordinal expectation, p. 89); eqs. 10–14 (lco, log-likelihood, d_r\*, p. 90); eqs. 15–18 (z_h comparison, pp. 90–91); eq. 19 (normal transform, p. 92); Table 2 (loadings, p. 96); discussion of critical values (p. 97); appendix (pp. 99–100).

### [x] Ferrando (2007) — Residual statistic *lco* for one factor
- **File:** `sources/person_fit_distances/ferrando_2007_response_pattern_scalability.pdf`
- **Citation:** Ferrando, P. J. (2007). Factor-analytic procedures for assessing response pattern scalability. *Multivariate Behavioral Research, 42*(3), 481–507. https://doi.org/10.1080/00273170701382583
- **Type & length:** Journal article (method, simulation, example); 28 PDF pages including a publisher cover page (pp. 481–507).
- **Used in:** planned person-fit function: derivation and χ² reference of the residual statistic with one factor; follow-up of flagged persons.
- **What to find here:**
  - Statistic *lco*: sum of squared item residuals at the Bartlett score divided by the residual variances (Eqs. 4–5, 10, pp. 485, 488); reference χ²(n − 1) for n items, proof in the Appendix (pp. 506–507). Normal approximation *lcz* (Eq. 6, p. 486).
  - Assumptions: one factor, local independence, normal residuals with constant variance, correct model, known item parameters (pp. 484, 490). The author proposes it for exploratory screening, not strict tests (p. 491).
  - Ideal conditions (7 and 14 items, 5,000 simulated cases): with Bartlett scores, mean/variance of *lco* 6.04/12.09 (expected 6/12) and 13.10/26.70 (13/26) (Table 1, p. 493).
  - Non-skewed 5-point items analysed as continuous, loading .6; 10, 20, 30 items; N = 200, 500, 1,000; 50 replications: means and variances close to theory with known and with MINRES-estimated parameters (Tables 2–3, pp. 495–496). Only mean, variance and Kolmogorov–Smirnov results are given: **no Type I error rate, no power, no skewed items**.
  - Real data (14 items, N = 657): 95th percentile 37.8 against 22.4 for χ²(13) (Table 4, p. 497); removing flagged patterns (about 6%) changed validity correlations very little (Table 5, p. 502).
  - Follow-up: Bartlett-based standardized item residuals (Bollen & Arminger) and a person response curve, expected against kernel-smoothed observed responses (pp. 489, 491–492).
- **Key sections / equations / pages:** model Eqs. 1–3 (p. 484); *lco*, Bartlett score Eqs. 4–5 (p. 485); *lcz* Eq. 6 (p. 486); residual form Eqs. 7–11 (pp. 487–488); Appendix Eqs. 14–17 (pp. 506–507). PDF page = printed page − 479.

### [x] Ferrando (2009) — Residual statistic *M-lco* for several factors
- **File:** `sources/person_fit_distances/ferrando_2009_multidimensional_scalability.pdf`
- **Citation:** Ferrando, P. J. (2009). Multidimensional factor-analysis-based procedures for assessing scalability in personality measurement. *Structural Equation Modeling, 16*(1), 109–133. https://doi.org/10.1080/10705510802561352
- **Type & length:** Journal article (method, simulation, example); 26 PDF pages including a publisher cover page (pp. 109–133).
- **Used in:** planned person-fit function: reference with several factors (df = items − factors), one part per factor, behaviour with Likert and skewed items.
- **What to find here:**
  - *M-lco*, residual sum of squares at the Bartlett scores, referred to χ²(n − k) (Eq. 4, p. 112; Appendix, pp. 132–133); *M-lcz* (Eq. 9, p. 114). With pure independent clusters it is the sum of one *lco* per factor with n_m − 1 df each (Eq. 5, p. 113); the simulations have cross-loadings and do not study these parts.
  - Design: 10 items/2 factors, 18/3, 24/4; main loading .6, all other loadings .2 (p. 117). Correct model, known parameters: M-lco mean/variance 8.02/16.19, 15.01/31.30, 20.10/40.15 (Table 1, p. 118).
  - Detection at the 5% level, random answers on 20–25% of items: 16%, 27%, 38% (Table 2, p. 118); 5-point non-skewed Likert 15%, 21%, 25% (Table 3, p. 120); skewed 17%, 23%, 27% (Table 4, p. 120); known parameters.
  - Skewed 5-point items (skewness −0.75) analysed as continuous: means stay right, variances about 23, 54, 85 against 16, 30, 40, with known and with estimated parameters (Table 4, p. 120; Tables 6 and 8, pp. 123, 125); var(M-lcz) about 1.5 to 2.5 instead of 1.
  - Non-skewed Likert items, samples of 200–1,000: variances close to theory (Tables 5 and 7, pp. 122, 124). **No rejection rate of consistent persons is reported in any table.**
  - Follow-up: person response curve on items ordered by intercept, item residuals (Eq. 10, p. 116), standardized Bartlett residuals (p. 116). Example: CAR scale, 18 items, 2 factors, N = 734, mean/SD of M-lco 15.92/9.06 against 16/5.66, both tails heavier than expected (pp. 126–127).
- **Key sections / equations / pages:** model Eqs. 1–3 (p. 111); Eqs. 4–5 (pp. 112–113); likelihood form Eqs. 6–8, *M-lcz* Eq. 9 (p. 114); limits (pp. 115–116); Appendix Eqs. 11–19 (pp. 132–133). PDF page = printed page − 107.

### [x] Ferrando (2010) — Person-fit statistics for continuous-response models
- **File:** `sources/person_fit_distances/ferrando_2010_person_fit_continuous_response.pdf`
- **Citation:** Ferrando, P. J. (2010). Some statistics for assessing person-fit based on continuous-response models. *Applied Psychological Measurement, 34*(4), 219–237. https://doi.org/10.1177/0146621609343288
- **Type & length:** Journal article (method, simulations, empirical example); 19 PDF pages (pp. 219–237).
- **Used in:** planned person-fit function: the chi-square form of the residual statistic for continuous items, and item-level follow-up statistics.
- **What to find here:**
  - Global statistic lco = sum of squared Bartlett-score residuals over error variances, asymptotically χ²(n−1); lcz is its normal approximation (Eqs. 11–12, p. 223). Both also for Samejima's continuous response model (Eqs. 13–14).
  - Follow-up measures: jackknife relative variance of the score (Eqs. 15–18, p. 224), standardized item residual (Eqs. 20–22, p. 225), change of the score when an item is deleted (Eqs. 25–29, p. 226). Outlying and influential item responses are kept apart.
  - Simulations: one factor, N = 500, ULS, parameters estimated (p. 227). With 5-point items treated as continuous the lco mean stays at its expectation, but the SD exceeds it for skewed, discriminating items, more so in longer tests (p. 228; Table 1, p. 230): e.g., 30 items, linear model, strong skew, SD 14.09–20.48 against 7.62 expected.
  - Flag rates, symmetric items, linear model, α = 5% (Table 2, p. 231): consistent respondents 4.4–5.1%; inconsistent respondents (6% of the sample, random on 20% of items) 9.1% (10 items, a = 0.75), 23.4% (10 items, a = 1.33), 18.6% (30 items, a = 0.75), 41.5% (30 items, a = 1.33).
  - Real data (35-item Extraversion scale, 5-point, N = 426): lco mean 33.83 (expected 34), SD 16.95 (expected 8.25), both tails heavy; very low values came from respondents using only adjacent categories (pp. 231, 233).
  - The author advises screening use, not strict tests (p. 235).
- **Key sections / equations / pages:** model and two-stage setup (pp. 220–222, Eqs. 1–8); Bartlett score variance Eq. 10 (p. 223); Eqs. 11–12 (p. 223); Eqs. 21–22 (p. 225); Study 3, Tables 1–2 (pp. 228–231); Figure 1 (p. 232).

### [x] Ferrando, Vigil-Colet & Lorenzo-Seva (2016) — Practical person fit in linear factor analysis
- **File:** `sources/person_fit_distances/ferrando_2016_practical_person_fit_linear_fa.pdf`
- **Citation:** Ferrando, P. J., Vigil-Colet, A., & Lorenzo-Seva, U. (2016). Practical person-fit assessment with the linear FA model: New developments and a comparative study. *Frontiers in Psychology, 7*, Article 1973. https://doi.org/10.3389/fpsyg.2016.01973
- **Type & length:** Journal article (simulation study); 14 PDF pages (13 article pages plus a licence page).
- **Used in:** planned person-fit function: a mean-square version of the residual statistic, cut-offs, and evidence on power.
- **What to find here:**
  - New weighted mean-square lico (Eq. 8, p. 4), standardized licz (Wilson–Hilferty, Eq. 12, p. 4, with a variance the authors propose to obtain by simulation); compared with Bollen's a_ii, personal correlation r_pg and its model-based version r_pm (pp. 2–5).
  - Design: one factor, 5-point items, loadings .3–.8, intercepts 1.5–4.5, N = 500/1000, n = 20/40/60, 5/15/25% inconsistent respondents, 5/10/20/30% items affected, seven inconsistency types, 500 replications, known vs. sample-calibrated (ULS) item parameters (pp. 5–6).
  - The seven kinds (pp. 5–6): random, low person reliability, sabotage, answers too low or too high on some items (faking, or agreement on balanced scales), extreme answers in the expected direction, the same with 20% of the items reversed. r_pg was the best index overall, but lico was better for low reliability and, above all, for extreme answers in the expected direction (p. 7; Fig. 3, p. 8).
  - Sample calibration: lico mean/SD 0.940/0.268 for consistent and 1.397/0.614 for inconsistent respondents (g = 1.35, vs. 1.99 with known parameters); licz −0.088/0.890; r_pg g = 1.77 (Table 1, p. 7).
  - AUC at 20 items: lico 0.74, r_pg 0.76; at 60 items both 0.82 (p. 7). At 5% inconsistent respondents lico 0.90 vs. r_pg 0.82; at 30% inconsistent items lico 0.76 vs. r_pg 0.98 (p. 7; Figs. 4–6, pp. 9–10).
  - Recommendation: flag with lico plus r_pg as an auxiliary; cut-off 1 + 2/√n for lico (Eq. 11, p. 4); expected to work well with at least about 25 items and under about 10% inconsistent respondents (p. 10). No strict cut-offs claimed (pp. 10–11).
  - Example: balanced dogmatism scale, N = 346, 6-point items; the cut-off 1.47 flagged 55 respondents (16%), which the authors find possibly too sensitive (pp. 8, 10–11). The text says both 18 and 11 items; 1.47 matches 18 (inference).
  - Limits: unidimensional only; type I error rates are not reported. Figure 2B (p. 8) gives a higher lico AUC for sample calibration (.886) than Figure 2A for known parameters (.791), which conflicts with Table 1 and the text.
- **Key sections / equations / pages:** Eqs. 5, 7 (pp. 2–3); Eqs. 8–12 (p. 4); Eqs. 13–15 (p. 5); Table 1 (p. 7); Table 2 cut-offs (p. 10).

### [x] Ferrando & Lorenzo-Seva (2016) — Sources of person misfit by regression
- **File:** `sources/person_fit_distances/ferrando_2016_sources_person_misfit_regression.pdf`
- **Citation:** Ferrando, P. J., & Lorenzo-Seva, U. (2016). A comprehensive regression-based approach for identifying sources of person misfit in typical-response measures. *Educational and Psychological Measurement, 76*(3), 470–486. https://doi.org/10.1177/0013164415594659
- **Type & length:** Journal article (method, software, empirical example; no simulation); 17 PDF pages (pp. 470–486).
- **Used in:** planned person-fit function: follow-up of a flagged person (standardized item residuals, observed against expected responses).
- **What to find here:**
  - Second step after a global flag, for binary, graded and continuous models, one or more factors: regression of observed on model-expected item scores, both divided by the conditional SD (Eqs. 1–8, pp. 473–475).
  - F test of intercept 0 and slope 1 (Eqs. 9–10, p. 475); negative, flat or steep slopes are read as sabotage, random or one-category answering, and extreme responding.
  - Mean-square outfit MST = within part MSW + between part MSB (Eqs. 11, 13, p. 476), stated null expectations 1, 1, 0.
  - Local misfit: Nadaraya–Watson smoother with confidence bands (Eq. 14, p. 477); single responses: Pearson residual (Eq. 15, p. 478).
  - Limits: works from about 20 items in a unidimensional test (authors' experience, p. 479); multidimensional use only tentative (pp. 479, 483). Program REG-PERFIT (Matlab).
  - Example: 24 items, 5 categories, graded response model with parameters from an earlier study, n = 384; MST > 1.5 flags 35 persons (9%); three cases shown (Figures 1–3, pp. 481–483).
- **Key sections / equations / pages:** Eqs. 1–3 (p. 473); 4–7 (p. 474); 8–10 (p. 475); 11–13 (p. 476); 14 (p. 477); 15 (p. 478). PDF page = printed page − 469.

### [x] Block et al. (2025) — Residual distance for WAIS-IV profiles with missing subtests
- **File:** `sources/person_fit_distances/block_2025_person_fit_wais_iv.pdf`
- **Citation:** Block, J. M., Reise, S. P., Widaman, K. F., Montoya, A. K., Loring, D. W., Umfleet, L. G., Bauer, R. M., Gullett, J. M., Wolff, B., Drane, D. L., Enriquez, K., & Bilder, R. M. (2025). Model-based person fit statistics applied to the Wechsler Adult Intelligence Scale IV. *Educational and Psychological Measurement, 85*(6), 1123–1151. https://doi.org/10.1177/00131644251339444
- **Type & length:** Journal article (simulation and clinical application); 29 PDF pages (pp. 1123–1151; PDF page = printed page − 1122).
- **Used in:** planned person-fit function: the closest precedent; the residual distance from `lavPredict(mdist = TRUE)`, its chi-square reference and missing data.
- **What to find here:**
  - Comparison model: four correlated factors, 10 WAIS-IV subtests (3, 3, 2 and 2 indicators), ML/FIML in lavaan, standardization sample N = 2,200; χ²(29) = 283.05, RMSEA .063, SRMR .026, CFI .977 (Table 1, p. 1129). Persons are then scored with all parameters fixed (pp. 1130–1131).
  - Reference: chi-square with p_i − q degrees of freedom, p_i the number of subtests of person i (p. 1130).
  - Simulation with 100,000 persons for each number of subtests and the missing patterns of the clinical sample: 5.05, 5.00, 5.01, 5.01 and 5.02% rejected at .05 with 10, 9, 8, 7 and 6 subtests; means and variances equal df and 2 df (Table 3, p. 1135). Normal data, known parameters.
  - The distance could be computed for 100, 100, 98.2, 74.8 and 79.2% of these persons; mostly a factor with two indicators had no scores (p. 1134; Table 3).
  - Standardization sample: 6.5% rejected, variance 15.89 instead of 12, put down to non-normality and a few persons with large misfit (p. 1131; Table 3). Clinical sample: 12.76, 4.00, 7.53, 7.23 and 5.51% (Table 3).
  - It reacts to discrepancies within a factor, not between factors (pp. 1130, 1145); for the latter use the distance of the factor scores, chi-square with q df (note 2, p. 1147; Appendix, p. 1145).
  - Limits: persons with five or fewer subtests left out (p. 1134); power not studied (p. 1144); continuous scores only. A significant value is a reason to look closer and may have clinical causes (pp. 1143–1144).
- **Key sections / equations / pages:** Eqs. 2–5 (scores, residuals, distance, p. 1130); lavaan calls (pp. 1130–1131); Tables 3 (p. 1135) and 4 (worst profiles, p. 1142); limits (p. 1144); Shiny app (p. 1145). Printing errors (inference): Ω is said to have rank p − 1 and A to be p × q (p. 1130); with q factors it is p − q and p × (p − q), as in Yuan & Zhong (2008, p. 341).

### [x] Reise & Widaman (1999) — Person fit under IRT and covariance structure models
- **File:** `sources/person_fit_distances/reise_1999_fit_measurement_models_individual_level.pdf`
- **Citation:** Reise, S. P., & Widaman, K. F. (1999). Assessing the fit of measurement models at the individual level: A comparison of item response theory and covariance structure approaches. *Psychological Methods, 4*(1), 3–21. DOI not printed in this PDF (the reference list of Ferrando et al., 2016, gives 10.1037/1082-989X.4.1.3).
- **Type & length:** Journal article (real-data study with one simulated data set per scale); 19 PDF pages (pp. 3–21).
- **Used in:** planned person-fit function: background for case-wise likelihood indices and for using a simulated reference instead of a theoretical one.
- **What to find here:**
  - INDCHI = a case's contribution to the model chi-square: −2 × (case log-likelihood under the one-factor model minus that under the saturated model) (p. 8, p. 10; case log-likelihood Eq. 10, p. 7). The IRT comparator is the standardized log-likelihood Z_l (Eqs. 3–6, p. 6).
  - Data: N = 3,245, three MPQ scales as 9, 10 and 10 parcels with 3 or 4 categories (p. 9); graded response model vs. linear one-factor ML model. Simulated data were generated from the IRT estimates, one set of 3,245 per scale (p. 10).
  - In the simulated data INDCHI has mean .008–.016, SD .179–.283, kurtosis 2.4–6.6 (Table 4, p. 13); in real data mean about .22–.28 and SD about 1.15–1.20 (Table 3, p. 12).
  - Z_l is not standard normal even in simulated data: mean about 0, SD about 1, but skew −0.65 to −0.97 (Table 4, p. 13).
  - INDCHI and Z_l correlate only −.17 to −.20; both are nearly uncorrelated with the trait estimate (|r| ≤ .17), raw log-likelihoods are not (Table 6, p. 16). Only 7 of the 25 worst cases are shared (p. 18; Table 7, p. 17).
  - Advice: do not run formal tests with Z_l or INDCHI; judge values against simulations, or set aside a fixed percentage (e.g., 1%) for inspection (p. 19).
  - Limits: unidimensional scales, parcels, no aberrant respondents simulated, so no type I error or power results.
- **Key sections / equations / pages:** Eqs. 3–6 (p. 6); Eqs. 7–10 (p. 7); definition of INDCHI (pp. 8, 10); Tables 3–4 (pp. 12–13); Table 6 (p. 16); Tables 7–8 (pp. 17–18); recommendation (p. 19).

### [x] Coffman & Millsap (2006) — Individual fit statistics in latent growth curve models
- **File:** `sources/person_fit_distances/coffman_2006_latent_growth_individual_fit.pdf`
- **Citation:** Coffman, D. L., & Millsap, R. E. (2006). Evaluating latent growth curve models using individual fit statistics. *Structural Equation Modeling, 13*(1), 1–27. https://doi.org/10.1207/s15328007sem1301_1
- **Type & length:** Journal article (illustration with simulated and empirical data); 28 PDF pages (cover + pp. 1–27).
- **Used in:** planned person-fit function: the casewise-likelihood indices (−2 log-likelihood, IND_CHI) as alternatives that measure something else than the residual distance.
- **What to find here:**
  - Casewise −2 log-likelihood = constant + Mahalanobis distance of the raw scores from the implied means (Eq. 16, p. 6). IND_CHI = its value under the model minus under the saturated model; the values sum to the model chi-square but are not chi-square distributed (p. 6).
  - Design: one sample of N = 500, 5 time points, data with a small quadratic component, linear model fitted (pp. 7–8). Linear model χ²(10) = 88.84, RMSEA = .13; quadratic χ²(6) = 4.32 (p. 9). With a predictor: χ²(14) = 81.76, RMSEA = .10 (p. 13).
  - The cases with the largest −2 log-likelihood (52.6 and 58.2) had visibly curved trajectories (p. 11, Fig. 3). IND_CHI correlated only .159 with −2 log-likelihood, and large IND_CHI did not mark the least linear cases (p. 11, Fig. 4).
  - Empirical example: NLSY behaviour problems, 748 children, 4 waves; χ²(8) = 37.73, RMSEA = .07 (p. 16); largest −2 log-likelihood 85.06 (p. 17).
  - Limits: one data set per condition, no cutoff, no reference distribution, no error rates or power; cases are picked from index plots and judged by eye.
- **Key sections / equations / pages:** Eqs. 10–11 residuals of Bollen & Arminger (p. 4); Eq. 12 factor scores, Eq. 14 casewise RMSR (p. 5); Eqs. 15–17 casewise likelihood, IND_CHI (pp. 5–6); Eq. 18 percentage share (p. 7); Tables 1–3 percentiles of −2 log-likelihood and distances (pp. 10, 14, 17).

### [x] Rousseeuw & van Zomeren (1990) — Unmasking multivariate outliers and leverage points
- **File:** `sources/person_fit_distances/rousseeuw_1990_unmasking_multivariate_outliers.pdf`
- **Citation:** Rousseeuw, P. J., & van Zomeren, B. C. (1990). Unmasking multivariate outliers and leverage points. *Journal of the American Statistical Association, 85*(411), 633–639. DOI not printed (JSTOR stable URL https://www.jstor.org/stable/2289995).
- **Type & length:** Journal article (method with data examples); 8 PDF pages (JSTOR cover and pp. 633–639).
- **Used in:** planned person-fit function: origin of the two-distance diagnostic plot, the good/bad leverage terms and the masking argument.
- **What to find here:**
  - Classical Mahalanobis distances from the sample mean and covariance are masked by groups of outliers; the remedy is distances from the minimum volume ellipsoid (MVE), breakdown point nearly 50% (pp. 633, 638). M-estimators tolerate at most a fraction 1/(p + 1) (p. 633).
  - Regression plot of robust standardized residuals (least median of squares) against robust distances of the predictors: regular points, vertical outliers, good and bad leverage points (pp. 635–637, Figs. 2, 3, 5).
  - Hawkins–Bradu–Kass data (n = 75, p = 3): 14 planted outliers; classical distances exceed the cut-off only for cases 12 and 14, robust ones for all 14 (p. 634; Table 3, p. 635); 4 good and 10 bad leverage points (p. 636).
  - Cut-offs √χ²_{p,.975} for distances and ±2.5 for residuals, called partly arbitrary (p. 636); the distribution of robust distances was still being studied by simulation (p. 637).
  - Small samples: use the MVE only with n/p > 5 (p. 634); small-sample factor c²_{n,p} = (1 + 15/(n − p))² (p. 638).
  - Limits: discrete or functionally related variables need further work (p. 637); no removal of outliers is advocated, the plot is a starting point (p. 637).
- **Key sections / equations / pages:** distance Eq. (1), p. 633; hat values h_ii = MD_i²/(n−1) + 1/n, Eq. (2), p. 635; LMS Eqs. (3)–(4), pp. 635–636; MVE, robust distance, reweighting and algorithms, Appendix Eqs. (A.3)–(A.12), pp. 637–638.

### [x] Yuan & Bentler (2000) — Robust mean and covariance structure analysis by IRLS
- **File:** `sources/person_fit_distances/yuan_2000_robust_mean_covariance_irls.pdf`
- **Citation:** Yuan, K.-H., & Bentler, P. M. (2000). Robust mean and covariance structure analysis through iteratively reweighted least squares. *Psychometrika, 65*(1), 43–58. DOI not printed.
- **Type & length:** Journal article (method with five data examples); 16 PDF pages (pp. 43–58).
- **Used in:** planned person-fit function: background on contamination of estimates and masking; not a source for the statistic.
- **What to find here:**
  - Each case is weighted by the distance of its first and second moments from the *structural* model (not the saturated mean and covariance), with Campbell's weights, solved by IRLS (pp. 45–47, Eqs. 4–12); corrected standard errors and a χ² test (pp. 47–49).
  - Holzinger–Swineford 3-factor model (Table 2, p. 50): T = 51.19 (ML), 57.92 (ADF), 45.46 (Huber-type), 37.84 (redescending), df = 24; 29 cases downweighted by the first, 43 set to weight zero by the second (p. 51).
  - 12 variables, n = 350 (Table 4, p. 52; p. 51): T_ML = 247.9, ADF 121.58, IRLS 98.71; 115 cases downweighted.
  - One artificial outlier, n = 50 with it (Table 5, p. 53): T_ML = 16.69 against 2.70 without it (df = 8); robust values 5.05 and 3.48.
  - Mardia open–closed book data, n = 88, one case multiplied by k (Table 6, p. 54): ML goes from T = 2.07 to 20.19 (k = 5) with Heywood estimates; IRLS stays between 1.88 and 2.47.
  - Limits (pp. 56–57): efficiency, power and behaviour under a wrong model for most of the data are untested; the redescending version often fails to converge (p. 49).
- **Key sections / equations / pages:** Campbell weights Eqs. (6)–(8), p. 46; Γ Eq. (9), p. 46; IRLS Eqs. (10)–(12), pp. 46–47; covariance of estimates Eqs. (16)–(17) and test statistic T, pp. 48–49; discussion of outlier detection, masking and groups, pp. 56–57.

### [x] Reise, Kim, Mansolf & Widaman (2016) — Bifactor model or implausible responses?
- **File:** `sources/person_fit_distances/reise_2016_bifactor_implausible_responses.pdf`
- **Citation:** Reise, S. P., Kim, D. S., Mansolf, M., & Widaman, K. F. (2016). Is the bifactor model a better model or is it just better at modeling implausible responses? Application of iteratively reweighted least squares to the Rosenberg Self-Esteem Scale. *Multivariate Behavioral Research, 51*(6), 818–838. https://doi.org/10.1080/00273171.2016.1243461
- **Type & length:** Journal article (methodological application to real data); 22 PDF pages (cover + pp. 818–838).
- **Used in:** planned person-fit function: residual distance in real ordinal data; how aberrant patterns affect model comparison; wording of advice.
- **What to find here:**
  - Data: 10 four-point items, N = 46,546 (internet); items treated as continuous; one-factor, two-factor and bifactor models with ML, ADF and IRLS (pp. 820-824).
  - Two distances: d_s (all means and cross-products against the model, used for case weights) and d_r (Bartlett residual distance, "unmodelability") (pp. 824-825).
  - About 31% of persons were down-weighted in all three models (26% with weight .50-.99, 5% at .50 or below); d_s values of the models correlated > .99 (p. 825).
  - d_r² beyond the χ² .025 value (df 9, 8, 7): 14%, 12%, 11% of persons for the three models (Fig. 2, p. 827); about 86% fit one factor, 3% more need a multidimensional model, 11% fit none (p. 826).
  - ADF within weight groups (Table 4, p. 828): weight 1 (N = 32,036): factor correlation .95, ω_H .92; weight below .50 (N = 2,611): factor correlation -.04, general loadings of reversed items -.07 to .07, ω_H .36.
  - Part of the better fit of the bifactor model comes from implausible patterns (pp. 828-831): e.g. pattern 12111 44444 has d_r² 69.34 (one factor) against 11.23 (bifactor) and adds 15.64 to the likelihood ratio statistic (p. 831).
- **Key sections / equations / pages:** Eqs. 1-3 (estimating equations) p. 823; Eqs. 4-7 (case weights) p. 824; Eqs. 8-9 (residual, d_r²) pp. 824-825; Tables 2-3 (loadings, fit) pp. 822-823; Table 4 p. 828; Tables 5-7 (example patterns) pp. 830-832; distribution and Type I error discussion p. 834.

### [x] Pek & MacCallum (2011) — Case influence in SEM
- **File:** `sources/person_fit_distances/pek_2011_sensitivity_analysis_cases_influence.pdf`
- **Citation:** Pek, J., & MacCallum, R. C. (2011). Sensitivity analysis in structural equation models: Cases and their influence. *Multivariate Behavioral Research, 46*(2), 202–228. https://doi.org/10.1080/00273171.2011.561068
- **Type & length:** Journal article (method illustration on two real data sets); 28 PDF pages (cover plus pp. 202–228).
- **Used in:** planned person-fit function: interpretation and documentation; poor person fit, outlyingness and influence are different things.
- **What to find here:**
  - Deletion measures: change in χ² (Eq. 4, p. 206), generalized Cook's distance (Eq. 6) and standardized change of one parameter (Eq. 7, p. 207); all need N refits.
  - Outlyingness is model-free: Mahalanobis distance from sample mean and covariance, χ²(p) under multivariate normality (Eq. 9, p. 208). Influence is defined by the effect on a fitted model (p. 209).
  - "Good" cases worsen fit when removed, "bad" cases improve it (pp. 204, 214); the label depends on the model.
  - Holzinger–Swineford two-factor CFA, subsample N = 100 built to contain the 10 largest distances (p. 211): case 92 had little effect on χ² but the largest effect on the estimates and the factor correlation (pp. 216–217).
  - Industrialization–democracy SEM, N = 75: the case most influential on fit was not an outlier (case 74: Δχ² = −4.282, MD = 10.868; p. 221); one deletion could change the outcome of the exact-fit test (pp. 220–221).
  - Advice: do not delete outliers before fitting; study influence with several measures (pp. 225–226).
  - Limits: two illustrations, no simulation, no cut-offs or error rates; influence shrinks as N grows (p. 226).
- **Key sections / equations / pages:** Eqs. 1–5 (pp. 205–206); Eqs. 6–8 (p. 207); Eqs. 9–11 (pp. 208–209); Figures 1–4 (pp. 214–218); discussion (pp. 225–226).

### [x] Sterba & Pek (2012) — Individual influence on model selection
- **File:** `sources/person_fit_distances/sterba_2012_individual_influence_model_selection.pdf`
- **Citation:** Sterba, S. K., & Pek, J. (2012). Individual influence on model selection. *Psychological Methods, 17*(4), 582–599. https://doi.org/10.1037/a0029253
- **Type & length:** Journal article (method, simulated and empirical examples, small simulation); 18 PDF pages (pp. 582–599).
- **Used in:** planned person-fit function: to delimit person fit from case influence on a model comparison (help page, follow-up).
- **What to find here:**
  - Screening indices without refitting: ΔindCHI_i = casewise −2 log-likelihood ratio of two models (Eq. 16, p. 587), its BIC and AIC forms (Eqs. 18–19, p. 588). A case is flagged against the sample-level threshold d = Δχ² − χ²_crit, not against other cases; confirm by deleting the case (pp. 586–588).
  - Approximation versus exact deletion: r ≥ .99, Kendall's tau-b .99, .94, .97 in three examples (p. 587, Fig. 1).
  - Longitudinal invariance with ordinal items (ML with numerical integration), N = 599: Δχ²(14) = 24.79; without case 195 it is 20.62 and no longer significant (pp. 590–591, Fig. 2).
  - One case decides the number of factors: 75 one-factor cases plus one two-factor case with a factor-score difference of −2.19; Δχ²(1) = 9.76 falls to 0.25 without it. A case with difference −.70 has no influence (p. 593, Figs. 5–6).
  - Simulation: 1PL vs. 2PL, 10 binary items, 500 samples, N = 100, 500, 750, 1000. Samples with at least one flagged case: at most 17% (small N, small effect), little for large N or large effect (pp. 594–595, Fig. 7).
  - Limits: FIML (casewise likelihood) required; masking by clumps of cases is not detected (p. 597); no thorough study of the approximation (p. 587, note 5; p. 597).
- **Key sections / equations / pages:** Eqs. 1–3 casewise likelihood (p. 584); Eqs. 9–13 exact deletion (p. 586); Eqs. 14–17 indCHI (pp. 586–587); Eqs. 18–19 (p. 588); person fit versus influence (pp. 583, 596); causes of influence (pp. 592–595).

### [x] Schuster & Lübbe (2020) — Residual distances from Thomson and Bartlett scores
- **File:** `sources/person_fit_distances/schuster_2020_note_residual_m_distances.pdf`
- **Citation:** Schuster, C., & Lübbe, D. (2020). A note on residual M-distances for identifying aberrant response patterns. *British Journal of Mathematical and Statistical Psychology, 73*(1), 164–169. https://doi.org/10.1111/bmsp.12161 (the issue number is only in the publisher's download stamp)
- **Type & length:** Journal note (algebra and a small numerical example, no simulation); 6 PDF pages (pp. 164–169).
- **Used in:** planned person-fit function: why the residual distance uses Bartlett and not regression scores.
- **What to find here:**
  - One-factor model with a standardized factor and diagonal Ψ (Eq. 1, p. 165). d_si is the distance of the raw vector from μ under the model-implied Σ (Eq. 2, p. 166); d_ri is the distance of the Bartlett residuals (p. 166).
  - Result: d_si² equals the distance of the Thomson (regression) residuals with their own covariance ΨΣ⁻¹Ψ, which has full rank (Eqs. 3–5, pp. 167–168).
  - Numerical example with 5 items, loadings .6, Ψ = I, one residual vector at factor values 0, 1, 2: d_s = 0.221, 0.805, 1.592, d_r = 0.219 each time (Table 1, p. 167; unsquared distances).
  - No reference distribution, degrees of freedom or cut-off is given for either distance.
  - Recommendation (pp. 168–169): d_s if normality of the factor is assumed and extreme trait values should count as untypical; Bartlett-based d_r if the normal prior is implausible or not wanted.
  - States that the derivation of d_s carries over to several factors (p. 168); shows nothing for mixed, ordinal or incomplete data.
- **Key sections / equations / pages:** §2 Eqs. 1–2 (pp. 165–166); §3 d_ri (p. 166); Table 1 (p. 167); §5 Eqs. 3–5 (pp. 167–168); §6 (pp. 168–169).

### [x] Yuan & Zhang (2012) — SEM diagnostics with the R package semdiag
- **File:** `sources/person_fit_distances/yuan_2012_sem_diagnostics_semdiag.pdf`
- **Citation:** Yuan, K.-H., & Zhang, Z. (2012). Structural equation modeling diagnostics using R package semdiag and EQS. *Structural Equation Modeling: A Multidisciplinary Journal, 19*(4), 683–702. https://doi.org/10.1080/10705511.2012.713282
- **Type & length:** Journal article (software tutorial with two simulated data sets); 21 PDF pages (cover sheet + pp. 683–702).
- **Used in:** planned person-fit function: existing software, plot design, cut-offs.
- **What to find here:**
  - Two plots: d_r (vertical) against d_f (horizontal), and a QQ plot of the ordered d_r against χ quantiles with p−q df; plus case-profile plots of mean-centred values (`semdiag.cpp`, pp. 691–696, Figs. 4–8). Distances are unsquared (χ, not χ²).
  - Cut-offs: dashed lines at the .01 critical values of χ_q (leverage) and χ_{p−q} (outlier); `alpha = .01` is the default in `semdiag.plot` and `semdiag.summary` (pp. 691, 702). No correction for multiple testing.
  - Robust estimation: d_f from a two-stage robust fit (Huber-type weights on the raw-data distance, then ML on the robust moments), d_r from a direct robust fit that downweights large residual distances only; `varphi = .10` by default, .05–.25 said to work (pp. 688–690, Eqs. 2–3, p. 701).
  - Software: models in EQS syntax (EQS 6.1 needed) or through the R package `sem`; installation from the authors' repository; prediction errors can count as factors or errors (pp. 687–688, 691, 697, 701).
  - Demonstration (n = 100, 9 indicators, 3 factors; 15 cases altered in the second data set, pp. 690–695): no case flagged in the clean data; in the altered data all 10 cases with added errors lie above the d_r line (Figs. 6a, 7a). LR with 24 df: 91.68 ML, 45.64 two-stage robust, 36.82 direct robust (p. 700). One illustration, no rates.
  - Scope: continuous indicators in all examples; ordinal items and missing data are not mentioned at all; for several known groups apply it to each sample separately (p. 697); no diagnostics for mixtures.
- **Key sections / equations / pages:** elements and Figs. 1–3 (pp. 685–688); robust methods and distances (pp. 688–690); plots (pp. 691–695); advice (pp. 696–697); Appendix C, function arguments (pp. 701–702).

### [x] Lee & Wang (1996) — Influence of cases in covariance structure models
- **File:** `sources/person_fit_distances/lee_1996_sensitivity_analysis_sem.pdf`
- **Citation:** Lee, S.-Y., & Wang, S. J. (1996). Sensitivity analysis of structural equation models. *Psychometrika, 61*(1), 93–108. (No DOI printed.)
- **Type & length:** Journal article (method with illustrative examples); 16 PDF pages (pp. 93–108).
- **Used in:** help page of the person-fit function: influence is a different question from person fit.
- **What to find here:**
  - Cook's (1986) local influence with case weights in the GLS function: the largest-curvature direction h_max, one element per case (Eqs. 6, 10–15, pp. 95–97).
  - A generalized Cook's distance for deleting one case by a one-step approximation, without refitting; also given for ML (Eqs. 26–29, pp. 98–99).
  - It is determined only by the part of the moment residual projected onto the tangent space of σ(θ), not by the orthogonal part (p. 99).
  - Examples: open/closed book data (n = 88, 5 variables), case 81 is most influential; 99 normal cases plus 1 from another distribution, case 100 is found (pp. 100–104, Figs. 1–4). Case 36, one of the 99, also stands out in Figs. 3–4.
  - No cut-off or reference distribution: cases are judged from index plots. Influential cases and outliers are said not to be the same (p. 102).
  - Also sensitivity of parameters (which parameter changes the fit most), pp. 102–106. Continuous data, covariance structure only.
- **Key sections / equations / pages:** §2–3 Eqs. 1–15 (pp. 94–97); §4 Eqs. 16–29 (pp. 97–99); relation to the empirical influence function Eqs. 30–36 (pp. 99–100); Figs. 1–4 (pp. 101–104).

### [x] Poon, Wang & Lee (1999) — Influence analysis for polytomous SEM
- **File:** `sources/person_fit_distances/poon_1999_influence_analysis_polytomous_sem.pdf`
- **Citation:** Poon, W.-Y., Wang, S.-J., & Lee, S.-Y. (1999). Influence analysis of structural equation models with polytomous variables. *Psychometrika, 64*(4), 461–473. (No DOI printed.)
- **Type & length:** Journal article (method with two real-data examples); 13 PDF pages (pp. 461–473).
- **Used in:** help page / possible later influence diagnostic for ordinal items; not part of person fit.
- **What to find here:**
  - The unit is a cell of the contingency table (a response pattern), not a person: its frequency f_k is perturbed (Eq. 8, p. 464; reasons pp. 461–463).
  - Three measures: influence on thresholds and polychoric correlations (Eq. 15, p. 465), on polychorics only (Eqs. 16–18, pp. 465–466), and on structural parameters after the GLS stage (Eqs. 22–29, pp. 466–467; a term of order n^(-1/2) is omitted).
  - Example 1 (two 5-category variables, N = 1779): cell (5,5) is most influential; adding or removing 30 of its 305 persons moves the polychoric correlation from .4017 to .4183 or .3840 (Tables 1–3, pp. 468–469).
  - Example 2 (four 3-category items, 81 cells, N = 739, two-factor CFA): cell (2,2,2,2) dominates for all unstructured parameters, cell (1,1,1,1) for polychorics and structural parameters (pp. 470–472, Figs. 1–3).
  - No cut-off or reference distribution; index plots only. Developed for the estimator of Lee, Poon & Bentler (1995); for other multistage estimators the matrices have to be derived anew (p. 472).
  - Warns that treating polytomous answers as continuous and weighting single persons may show little effect when many persons share the same values (p. 472).
- **Key sections / equations / pages:** §2 Eqs. 4–8 (pp. 463–464); §3 Eqs. 9–18 (pp. 464–466); §4 Eqs. 19–29 (pp. 466–467); Tables 1–3 (pp. 468–469).

---

## F2. Person fit in IRT: statistics and their reference distributions

Folder: `sources/person_fit_irt/`

### [x] Meijer & Sijtsma (2001) — Methodology review of person fit
- **File:** `sources/person_fit_irt/meijer_2001_methodology_review_person_fit.pdf`
- **Citation:** Meijer, R. R., & Sijtsma, K. (2001). Methodology review: Evaluating person fit. *Applied Psychological Measurement, 25*(2), 107–135. DOI not printed in the PDF.
- **Type & length:** Journal article (narrative methodological review, no new data); 29 PDF pages (pp. 107–135; PDF page = printed page − 106).
- **Used in:** planned person-fit function: map of person-fit statistics, their null distributions and limits; background for documentation.
- **What to find here:**
  - Taxonomy (Table 1, p. 108): group-based/nonparametric, Rasch, 2PLM/3PLM and CAT statistics. Almost all are weighted sums of item residuals (Eqs. 16–18, pp. 114–115). Mostly dichotomous items.
  - l_z (Eqs. 27–30, pp. 116–117) is standard normal only with true θ. With estimated θ its variance is too small and the test conservative, especially for about 50 items or fewer (p. 117). Snijders' correction was satisfactory at α = .05 and .10 (8 and 15 items, 2PLM) but liberal at smaller α (p. 118).
  - Detection depends on the type of misfit, test length and θ level (pp. 126, 130). Longer tests, wider difficulty spread and higher discrimination help (pp. 113, 126). One study found at most 67% of misfitting patterns detected (Li & Olejnik, p. 125); optimal indices beat practical ones by 50–200% for average θ (p. 125).
  - Contamination: misfitting persons in the calibration sample bias the parameters and lower detection; iterative removal and re-estimation helped (Meijer, 1996, p. 113). Studies disagree on how serious this is (6–7% vs. 20% misfitting, p. 126).
  - Removing misfitting persons changed validity little (pp. 129); it improved item fit to the Rasch model (pp. 127–128). In one simulation about 40% of misfitting patterns stayed in the sample even in the best case (p. 129).
  - Diagnosis: person response function (PRF) over difficulty-ordered item subsets (pp. 121–123) and tests against a specified alternative (pp. 120–121), which are more powerful and easier to interpret than global statistics (p. 129).
  - Actions after flagging (Smith, 1985; p. 130): report several subtest-based θ estimates, edit the pattern and re-estimate, retest, or accept if the impact is small.
- **Key sections / equations / pages:** Table 1 p. 108; general form Eqs. 16–18 pp. 114–115; residual statistics U, W Eqs. 19–23 p. 115; l_0, l_z Eqs. 27–30 pp. 116–117; l_zm Eq. 34 p. 118; PRF Eqs. 56–62 p. 122; research on detection pp. 124–128; "Discussion and Conclusions" pp. 129–131.

### [x] Molenaar & Hoijtink (1990) — The many null distributions of person-fit indices
- **File:** `sources/person_fit_irt/molenaar_1990_many_null_distributions_person_fit.pdf`
- **Citation:** Molenaar, I. W., & Hoijtink, H. (1990). The many null distributions of person fit indices. *Psychometrika, 55*(1), 75–106. DOI not printed in the PDF.
- **Type & length:** Journal article (theory, exact calculations, small simulation); 32 PDF pages (pp. 75–106).
- **Used in:** planned person-fit function: the basic choice of the reference distribution (fixed estimate, population, conditional on score) and wording of the help page.
- **What to find here:**
  - Three null distributions of the log-likelihood L in the Rasch model (pp. 82–83): true θ set to θ̂; θ integrated over the population g(θ); conditional on the total score r. The authors recommend conditioning on r (pp. 75, 102–103).
  - The three give different orderings and p-values of the same patterns (4-item example, Table 1, p. 81); under a population reference p depends strongly on the mean and SD of θ (Figures 3–4, pp. 90–91), less on its shape.
  - Simulation by Hoijtink (pp. 92–95; 20 items, 2,500 patterns per cell): the percentile cutoffs of L and its standardized version over the whole sample depend on the distributions of difficulties and abilities (Figures 5–6).
  - Conditional on r: exact enumeration (Eqs. 26–27, pp. 93, 95) or a shifted and scaled chi-square matched to three moments (Eqs. 23–24, p. 87; Eq. 45, p. 98), accurate except for r near 0 or k, gaps or equal spacing of difficulties (pp. 98–101); Monte Carlo for very long tests (p. 101).
  - The normal approximation of standardized L is strongly conservative in short tests (p. 87); person fit is not recommended below 15–20 items (p. 78).
  - Item parameters estimated from large samples matter much less than replacing θ by θ̂ (pp. 103–104). No Type I error or power study.
- **Key sections / equations / pages:** probability, value and decision steps, Eqs. 4–8 (pp. 77–78); fixed θ, moments and chi-square approximation, Eqs. 10–24 (pp. 83–87); population (pp. 89–93); conditional, Eqs. 26–45 (pp. 93–98); discussion (pp. 101–105).

### [x] Klauer & Rettig (1990) — Standardized person test of invariance over subtests
- **File:** `sources/person_fit_irt/klauer_1990_approximately_standardized_person_test.pdf`
- **Citation:** Klauer, K. C., & Rettig, K. (1990). An approximately standardized person test for assessing consistency with a latent trait model. *British Journal of Mathematical and Statistical Psychology, 43*, 193–206. DOI and issue not printed in the PDF. (The file name says "klauert": the PDF has a dagger after "Klauer"; the author is Klauer and there is a second author, Rettig.)
- **Type & length:** Journal article (method, Monte Carlo study, two applications); 14 PDF pages (pp. 193–206).
- **Used in:** planned person-fit function: background for a follow-up test against a specific alternative (different trait value in subsets of items).
- **What to find here:**
  - H0: the person's θ is the same in K subtests. Score, Wald and likelihood-ratio statistics, asymptotically χ²(K-1) and approximately independent of θ, for one response pattern (pp. 196–199).
  - Design (p. 199): 80 SAT items, 3PL/2PL/1PL with known parameters, splits by discrimination, difficulty or guessing, θ = -1, -.5, 0, .5, 1, 1,000 patterns per cell, ML estimates truncated at ±25.
  - Score test fits the chi-square best, Wald worst (conservative) (Table 1, p. 200; p. 201).
  - K = 2 by θ: the clear deviations are at θ = -1 and conservative; e.g. 2PL, difficulty split: 5.8%, 3.9%, 1.3% at nominal 10%, 5%, 1% (p. 200; Table 2).
  - K = 3, score test, over all cells: 7.8–12.0% at 10%, 3.5–6.5% at 5%, 0.2–2.6% at 1% (Table 3, p. 202).
  - Limits: binary items, 40 or about 27 items per subtest; the asymptotics need long tests (p. 196); no power study.
- **Key sections / equations / pages:** score statistic, Eq. 1 (pp. 197–198); Wald and LR (p. 198); Tables 1–3 (pp. 200, 202); 3PL efficient score and applications (pp. 203–204).

### [x] van Krimpen-Stoop & Meijer (1999) — Null distribution of person-fit statistics, fixed and adaptive tests
- **File:** `sources/person_fit_irt/van_krimpen_stoop_1999_null_distribution_person_fit.pdf`
- **Citation:** van Krimpen-Stoop, E. M. L. A., & Meijer, R. R. (1999). The null distribution of person-fit statistics for conventional and adaptive tests. *Applied Psychological Measurement, 23*(4), 327–345. DOI not printed in the PDF.
- **Type & length:** Journal article (three simulation studies); 19 PDF pages (pp. 327–345).
- **Used in:** planned person-fit function: evidence on normal versus bootstrap references by trait value and test length.
- **What to find here:**
  - 2PL, true item parameters, WMLE; paper-and-pencil (P&P) tests of 20, 50, 80 items and computerized adaptive tests (CAT); 10,000 patterns per θ level, θ = -2(.5)2 and θ ~ N(0, 1) (p. 332).
  - l_z at θ̂, P&P, a ~ N(1.0, .2): the simulated 5% critical value ranges over θ from -1.08 to -1.62 (20 items), -1.23 to -1.67 (50), -1.21 to -1.68 (80) instead of -1.65 (Table 1, p. 334).
  - Snijders l_z*: 5% critical values -1.65 to -1.75 at all θ and lengths; 1% values -2.42 to -2.73 instead of -2.33, skewness stays negative (Table 2, p. 335).
  - Parametric bootstrap per person (Study 2, pp. 338–340; 400 persons, 1,000 replicates): for P&P tests the p-values are about uniform with θ or θ̂ (lowest decile .078–.115 with θ̂, .103–.145 with θ); for CAT with θ̂ they are not (.030–.058) (Table 4, p. 339).
  - l_z and l_z*, normal cutoff -1.65, 10/20/50 items (Table 5, p. 342; 200 patterns per cell): model-fitting patterns flagged .02–.09; random guessing is detected (e.g. l_z* .27/.65/.96 in the a ~ N(1.0, .2) block), changing θ and local dependence hardly (mostly ≤ .11, at most .20).
  - CAT: the normal reference fails (5% critical values -1.10 to -1.35 even for l_z*).
- **Key sections / equations / pages:** l_0, l_z, Eqs. 2–5 (p. 328); l_z* and WMLE, Eqs. 6–12 (pp. 329–330); two ways to simulate, Eqs. 13–14 (p. 331); Tables 1–5 (pp. 334, 335, 337, 339, 342). Two problems to watch: Eq. 9 is printed without the square on the bracket (inference: misprint); the text on p. 341 assigns the Table 5 results to the wrong discrimination block (the labels 1.0 and 1.5 are swapped between text and table).

### [x] Snijders (2001) — Null distribution of person-fit statistics with an estimated person parameter
- **File:** `sources/person_fit_irt/snijders_2001_null_distribution_person_fit.pdf`
- **Citation:** Snijders, T. A. B. (2001). Asymptotic null distribution of person fit statistics with estimated person parameter. *Psychometrika, 66*(3), 331–342. (DOI not printed in the PDF; Gorney 2024 lists it as 10.1007/BF02294437.)
- **Type & length:** Journal article (theory + small simulation); 12 PDF pages (pp. 331–342).
- **Used in:** planned person-fit function: basis of the $l_z^*$ alternative (correction for an estimated trait value).
- **What to find here:**
  - Dichotomous items, one trait, item parameters treated as known (p. 332). Any linear statistic; estimator must solve $r_0(\hat\theta)+\sum_i (X_i-p_i(\hat\theta))r_i(\hat\theta)=0$: ML, Warm's WLE, posterior mode (p. 333).
  - Estimating $\theta$ shrinks the null variance, so uncorrected $l_z$ with N(0,1) is conservative; this does not vanish with more items (pp. 335, 340).
  - 2PL simulation, ML, 100,000 runs per $\theta\in\{0,.5,1,1.5,2\}$, n = 8, 15 (Table 1, p. 339), 50, 100 (Table 2, p. 340). Variance ratio $\tau^2/\sigma^2$: .857 to .457 (n = 8), .954 to .525 (n = 15).
  - Type I error at nominal .05, $\theta=0\to2$ (Table 1, p. 339): n = 8 uncorrected .045→.019, corrected .053→.069; n = 15 uncorrected .050→.024, corrected .053→.061.
  - Corrected statistic is liberal in the far tail because of skewness: at nominal .01, .021–.023 (n = 8), .017–.025 (n = 15) (p. 339; conclusion p. 341).
  - All-0/all-1 patterns (ML infinite) were scored 0, i.e. not misfitting; 18.9 % of patterns at $\theta=2$, n = 8 (p. 339).
  - Extends to any bounded items by replacing $p_i(1-p_i)$ with $\mathrm{Var}_\theta(X_i)$ (p. 341; stated, not simulated).
- **Key sections / equations / pages:** linear statistic and estimator, eqs. (1)–(6), pp. 332–333; corrected weights and moments, eqs. (7)–(14), p. 334; $l_z$, p. 335; Theorem 1 with regularity conditions, pp. 335–337; Corollary 1, eq. (21), pp. 337–338; Tables 1–2, pp. 339–340.

### [x] Magis, Raîche & Béland (2012) — Didactic presentation of l_z\*
- **File:** `sources/person_fit_irt/magis_2012_didactic_snijders_lz.pdf`
- **Citation:** Magis, D., Raîche, G., & Béland, S. (2012). A didactic presentation of Snijders's l_z* index of person fit with emphasis on response model selection and ability estimation. *Journal of Educational and Behavioral Statistics, 37*(1), 57–81. https://doi.org/10.3102/1076998610396894
- **Type & length:** Journal article (tutorial with worked example and R code); 25 PDF pages (pp. 57–81).
- **Used in:** planned person-fit function: l_z* for binary items by type of factor score; worked example usable as a test value.
- **What to find here:**
  - Step-by-step l_z* for 1PL, 2PL, 3PL with ML, MAP and weighted likelihood scores (Eqs. 14–21, pp. 63–64; scheme Figure 1, p. 70). Binary items only; no correction for polytomous items existed then (p. 76).
  - Only r_0 depends on the estimator; r_i depends on the item model (pp. 65–68). Any estimator satisfying Eq. 14 qualifies; for EAP this is hard to establish (p. 67).
  - Worked example, 85-item 2PL test, 1,373 students (Tables 1–2, pp. 72, 74): θ̂ = 0.98, c_n = 1.55, r_0 = −0.62, W = −4.85, l_z = −0.99, l_z* = −2.57 (p. 73). The subagent that read the article reproduced it from Table 1 with R.
  - In the real data neither l_z nor l_z* looked standard normal (Figure 2, p. 75); the authors suggest a misfitting model as one explanation (p. 73). No simulation study.
  - Printing errors: the sign of P'' (p. 68) and so of Eq. 40; the denominator of c_n in Figure 1 (p. 70), which must be ΣP'r as in Eq. 15; the R code in the Appendix (pp. 77–78) has "<–" where "<- -" is meant.
- **Key sections / equations / pages:** Eqs. 5–7 (p. 61); Eqs. 14–21 (pp. 63–64); r_0 Eqs. 24, 27, 29, 33 (pp. 65–66); Eqs. 36–40 (pp. 67–68); example pp. 71–75.

### [x] Sinharay (2016a) — Correct standardization of l_z for polytomous items
- **File:** `sources/person_fit_irt/sinharay_2016_asymptotically_correct_person_fit.pdf`
- **Citation:** Sinharay, S. (2016). Asymptotically correct standardization of person-fit statistics beyond dichotomous items. *Psychometrika, 81*(4), 992–1013. https://doi.org/10.1007/s11336-015-9465-x
- **Type & length:** Journal article (theory, simulation, real data); 22 PDF pages (pp. 992–1013).
- **Used in:** planned person-fit function: formulas for polytomous and mixed dichotomous/polytomous $l_z^*$.
- **What to find here:**
  - Extends Snijders' $l_z^*$ to polytomous and mixed-format tests; ML, WLE and MAP; common models (PCM, GPCM, GRM) meet the conditions for bounded item parameters (pp. 997–1003). Item parameters known, no missing scores (pp. 993, 997 footnote 3).
  - Simulation: GPCM, 12/36/72 items, one third each with 3, 4, 5 categories; 100,000 examinees at each of nine $\theta$ from −2 to 2 (pp. 1004–1005); ML bounded to ±4.
  - 12 items, nominal .05 (Table 2, p. 1006): $l_z$ .000–.042, $l_z^*$ .044–.056. Variance ratio .95 at $\theta=0$, .24–.26 at $\theta=\pm2$.
  - 12 items, nominal .01: $l_z$ .000–.012, $l_z^*$ .010–.020 (liberal; tail heavier than normal, p. 1007).
  - Power at .05 with 12 items is low for lack of motivation: .08–.19 (1/6 of items), .09–.36 (1/3) (Tables 3–4, p. 1008). Item disclosure 1/6: 1.0 at $\theta=-2$, .47 at 0, .10 at 2 (Table 5, p. 1009). $l_z^*$ power ≥ $l_z$ in all cells.
  - Results for ML and WLE very similar (p. 1006); tests mixing dichotomous and polytomous items gave similar results (not tabulated, p. 1008).
  - NEO neuroticism, three 16-item subtests, N = 1,168, flagged at 5 %: $l_z$ 10.0–11.0 %, $l_z^*$ 11.4–11.6 % (p. 1011).
- **Key sections / equations / pages:** review of Snijders, eqs. (1)–(15), pp. 993–995; polytomous $l_z$, eqs. (16)–(24), pp. 995–996; estimating equation and $s_0$ for ML/MAP/WLE, eqs. (28)–(30), p. 998; correction, eqs. (32)–(41), pp. 999–1000; theorems pp. 1001–1003; side-by-side formula table, Table 1, p. 1004; Table 2, p. 1006; Tables 3–6, pp. 1008–1009.

### [x] Gorney (2024) — Skewness corrections of person-fit statistics for polytomous items
- **File:** `sources/person_fit_irt/gorney_2024_corrections_person_fit_polytomous.pdf`
- **Citation:** Gorney, K. (2024). Three new corrections for standardized person-fit statistics for tests with polytomous items. *British Journal of Mathematical and Statistical Psychology, 77*(3), 634–650. https://doi.org/10.1111/bmsp.12342 (issue number from the Wiley download stamp in the margin).
- **Type & length:** Journal article (method + simulation, real data); 17 PDF pages (pp. 634–650). Appendices A–C are referred to but are not in the PDF.
- **Used in:** planned person-fit function: skewness corrections of $l_z^*$ for short ordinal scales.
- **What to find here:**
  - Uncorrected $l_z$ with 10 items and estimated $\theta$: mean .20, variance .66, skewness −.68; $l_z^*$: .16, .95, −.59 (Table 1, p. 637).
  - Adds Cornish–Fisher, χ² and Edgeworth skewness corrections on top of $l_z^*$ (pp. 639–641); implemented in the R package `aberrance` (p. 640).
  - Simulation: GPCM, 10/20/40 items × 3/4/5 categories, one million patterns per condition, $\theta\sim N(0,1)$, known item parameters, WL/ML/MAP (p. 641).
  - 10 items, nominal .05, values read approximately from Figure 2 (p. 643): $l_z$ about .025–.033, $l_z^*$ about .045–.047, three new ones about .031–.039. Nominal .01: $l_z^*$ about .013–.014 (inflated), new ones about .006–.008.
  - By trait quintile (4 categories, Figure 3, p. 644): $l_z$ is very conservative in quintiles 1 and 5; corrected statistics are roughly flat. Number of categories matters little for corrected statistics.
  - Power, 10 items, 4 categories, .05 (Table 3, p. 645), $l_z$ / $l_z^*$ / CF: motivation 10 % of items .084/.128/.115; 30 % .210/.285/.263; disclosure 10 % .198/.280/.258; 30 % .481/.576/.554.
  - With estimated item parameters, means rise, variances fall, Type I error and power drop (p. 649, Appendix C not available).
- **Key sections / equations / pages:** class of statistics, eqs. (2)–(8), pp. 636–637; $l_z^*$ correction and ML/MAP/WL terms, eqs. (9)–(13), pp. 638–639; skewness, eqs. (14)–(15), pp. 639–640; three corrections, eqs. (16)–(19), pp. 640–641; Figures 1–3, pp. 642–644; Tables 2–3, p. 645.

### [x] Gorney, Sinharay & Eckerly (2024) — Skewness corrections of person-fit statistics for binary items
- **File:** `sources/person_fit_irt/gorney_2024_efficient_corrections_person_fit.pdf`
- **Citation:** Gorney, K., Sinharay, S., & Eckerly, C. (2024). Efficient corrections for standardized person-fit statistics. *Psychometrika, 89*(2), 569–591. https://doi.org/10.1007/s11336-024-09960-x
- **Type & length:** Journal article (method, simulation study, data example, R code); 23 PDF pages (pp. 569–591).
- **Used in:** planned person-fit function: l_z* with a correction for short tests (dichotomous items only).
- **What to find here:**
  - Combines Snijders's mean and variance correction with three skewness corrections: Cornish–Fisher (CF), χ², Edgeworth (Eqs. 24–28, p. 577).
  - Recommendation (p. 585): plain T* (l_z*) for α ≥ .10; the CF version T*_CF for α < .10.
  - Level of l_z* → l_z* with CF (Figure 4, p. 581; read from the plot, approximate). At .05: 12 items .054 → .046; 36: .052 → .048; 72: .052 → .048. At .01: 12: .016 → .009; 36: .014 → .010; 72: .013 → .0105.
  - By ability quintile, 12 items (Figure 5, p. 582; approximate): at .05 l_z* .047–.058, CF .041–.049; at .01 l_z* .013–.017, CF .0075–.010. Quintiles are coarse; no fixed extreme trait values.
  - Power of l_z* → CF (Tables 1–2, p. 583): lack of motivation on 1/6 of 12 items, .341 → .318 at .05 and .190 → .142 at .01.
  - Design (p. 578): 12, 36, 72 3PL items, true item parameters, θ ~ N(0,1), 1 million patterns per length, 10% aberrant. Limits (pp. 585–586): unidimensional, dichotomous only, item parameters known.
- **Key sections / equations / pages:** T and moments Eqs. 2–10 (pp. 570–571); Snijders Eqs. 13–18 and r0, r_i (pp. 573–574); CF, χ², Edgeworth Eqs. 19–23 (pp. 574–575) and 24–28 (p. 577); recommendation p. 585; R code Appendix A (pp. 586–588); ML/MAP results Appendix B (pp. 589–590).

### [x] Sinharay (2018) — Extension of caution indices to mixed-format tests
- **File:** `sources/person_fit_irt/sinharay_2018_caution_indices_mixed_format.pdf`
- **Citation:** Sinharay, S. (2018). Extension of caution indices to mixed-format tests. *British Journal of Mathematical and Statistical Psychology, 71*(2), 363–386. https://doi.org/10.1111/bmsp.12124 (issue number from the Wiley download stamp).
- **Type & length:** Journal article (derivation, simulation study, two data examples); 24 PDF pages (pp. 363–386).
- **Used in:** planned person-fit function: corrected statistics for dichotomous plus polytomous items; level of l_z* by test length and trait value.
- **What to find here:**
  - "Mixed format" means dichotomous plus polytomous items (p. 363; notation p. 365); continuous items are not covered.
  - Extends the caution indices ζ1, ζ2 to such tests (Eqs. 19–20, p. 369) and corrects them for the estimated ability, like l_z* (Eqs. 22–23, p. 370; asymptotically N(0, 1)).
  - Design (pp. 371–372): 12, 30, 60 items, one third of them three-category GPCM, the rest 3PL; true item parameters; 1,000 data sets of 1,000 persons; levels .05 and .01 at nine abilities from −2 to 2.
  - Level (Figure 2, p. 375; values read from the plot, approximate): 12 items, .05: l_z* about .047 to .079 (highest at θ = 2), ζ1* up to about .072 (θ = −2); 12 items, .01: l_z* and ζ1* up to about .031; 60 items, .05: all below .06 (p. 376).
  - Type I error did not depend on ML (truncated at ±4), weighted likelihood (WLE) or MAP (p. 373); with estimated item parameters (N = 1,000) it was very similar, power slightly lower (p. 381).
  - Power at .05 (Figures 4–7, pp. 378–382): low on 12 items in several conditions; no statistic is best everywhere (p. 378).
- **Key sections / equations / pages:** general standardized statistic Eqs. 9–10 (p. 366); correction Eqs. 11–15 (p. 367) and 16–18 (p. 368); null distributions of short tests Figure 3 (p. 377); estimated parameters §4.8 (pp. 379–381).

### [x] Sinharay (2016c) — `lzstarMix`, R function for mixed-format tests
- **File:** `sources/person_fit_irt/sinharay_2016_lzstarmix_mixed_format.pdf`
- **Citation:** Sinharay, S. (2016). lzstarMix: Assessment of person fit for mixed-format tests. *Applied Psychological Measurement, 40*(1), 76–77. https://doi.org/10.1177/0146621615599078
- **Type & length:** Software note (Computer Program Exchange); 2 PDF pages (pp. 76–77).
- **Used in:** planned person-fit function: possible external comparison for l_z* (only on request from the author).
- **What to find here:**
  - An R function computing l_z and l_z* for dichotomous (3PL and special cases) and polytomous (GPCM, partial credit) items (p. 76).
  - "Mixed format" = dichotomous plus polytomous items; no continuous items (p. 76).
  - Input: item parameter estimates, item scores, and ML or weighted likelihood ability estimates (p. 76). The graded response model is not listed.
  - Not on a public repository according to the article: a copy is obtained from the author (p. 76).
  - No formulas and no simulation results.
- **Key sections / equations / pages:** pp. 76–77; no equations.

### [x] de la Torre & Deng (2008) — Corrected ability estimate and simulated reference for l_z
- **File:** `sources/person_fit_irt/de_la_torre_2008_improving_person_fit_assessment.pdf`
- **Citation:** de la Torre, J., & Deng, W. (2008). Improving person-fit assessment by correcting the ability estimate and its reference distribution. *Journal of Educational Measurement, 45*(2), 159–177. DOI not printed in the PDF (JSTOR stable URL 20461887).
- **Type & length:** Journal article (method and simulation study); 20 PDF pages (JSTOR cover + pp. 159–177).
- **Used in:** planned person-fit function: design of a per-person simulated reference and of the check of Type I error by trait value.
- **What to find here:**
  - Nine-step algorithm (p. 163): EAP estimate, correction for unreliability (Eqs. 5–6), l_z at the corrected value, θ drawn around it, patterns simulated and scored again in the same way, p = share of simulated l_z at or below the observed one. 1,000 draws per response pattern (p. 164).
  - Design (pp. 164–165, Tables 1–2): 3PL, known item parameters, J = 10, 30, 50 (10 items replicated), θ = -2.5(.5)2.5, 5,000 patterns per θ and length; cheating, lack of motivation, speeding on 10% or 30% of items.
  - Type I error at .05 across θ (Table 3, pp. 167–168), proposed method: .019–.061 (J = 10), .021–.057 (J = 30), .022–.055 (J = 50); normal reference with EAP: .002–.037, .000–.044, .000–.046; Snijders: .020–.067, .047–.060, .031–.057; posterior predictive check: conservative almost everywhere, down to .000.
  - Mean absolute deviation from .05, weighted over θ ~ N(0, 1), J = 10/30/50 (Table 4, p. 169): proposed .006/.004/.003; uncorrected resampling .008/.006/.005; Snijders .005/.002/.002; normal .023/.021/.021.
  - Power (Tables 5–8, pp. 171–174), α = .05, θ = 0, proposed method, J = 10/30/50: cheating on 10% .213/.540/.802; speeding on 30% .059/.047/.045. Proposed and Snijders are similar at .05; posterior predictive is lowest.
  - Limits: binary items, one dimension, item parameters known (p. 175).
- **Key sections / equations / pages:** Eqs. 1–2 (p. 160), Snijders Eqs. 3–4 (p. 161), Eqs. 5–6 and algorithm (p. 163), Table 3 (pp. 167–168), Table 4 (p. 169), Tables 5–8 (pp. 171–174). Apparent misprint: in Table 3, J = 50, α = .10, θ = 1.5, 2.0, 2.5 the rows repeat the α = .02 rows; do not quote them.

### [x] Sinharay (2016b) — Person fit with resampling-based references
- **File:** `sources/person_fit_irt/sinharay_2016_person_fit_resampling.pdf`
- **Citation:** Sinharay, S. (2016). Assessment of person fit using resampling-based approaches. *Journal of Educational Measurement, 53*(1), 63–85. (No DOI is printed in this PDF; it is a JSTOR copy, stable URL https://www.jstor.org/stable/43940604. The reference list of Braeken & van Laar gives 10.1111/jedm.12101.)
- **Type & length:** Journal article (two simulation studies and three real data sets); 24 PDF pages (JSTOR cover + pp. 63–85).
- **Used in:** planned person-fit function: how to build a simulated reference for a statistic computed at an estimated trait (which θ to simulate from, re-estimation per replicate, level by θ).
- **What to find here:**
  - A generalized scheme: estimate θ, compute statistic S, then N times draw θ_n, simulate y_rep, re-estimate θ from y_rep and recompute S; p = share of replicated S ≤ observed S (p. 68). θ_n comes from a normal approximation of the person's posterior (MC), is fixed at the person's estimate (parametric bootstrap), or comes from MCMC draws of the person's posterior (pp. 67–68). No variant draws from the population distribution.
  - Design: dichotomous items only, 3PL, item parameters known and equal to the true ones; 10, 30, 50 items; true θ on 11 points from −2.5 to 2.5 with 100,000 examinees each; N = 1,000 replicates; levels 1% and 5% (pp. 68–70).
  - Overall type I error of l_z\* (weighted by the standard normal density over the 11 θ points, Eq. 6): .010–.012 at 1% and .049–.057 at 5% for all five approaches (Table 2, p. 72). For comparison, l_z\* against N(0, 1) with 10 items at 1% and θ = 1.0 has .023 (p. 73).
  - By trait level the level is not exact for short tests: with 10 items it moves away from nominal toward |θ| = 2.5, in opposite directions for different approaches (at 5% roughly .025 to .075, read from Figure 1, p. 71); with 30 and especially 50 items the curves are close to nominal.
  - Power at 5% (Table 3, p. 72) is nearly the same for all approaches and depends on the misfit type and length: cheating on 30% of items .39–.45 (10 items) to .88–.89 (50); cheating on 10% .16–.18 to .61–.62; guessing on 10% .09–.12 to .21; speeding on 30% .03–.04, below the level. Power also varies strongly with θ (Figures 2–3, pp. 74–75).
  - Choice of ability estimate (WMLE, MLE, EAP, corrected EAP) and resampling method matters little (pp. 73, 76, 81). Real data: 4.8–6.6% flagged at 5% (Table 5, p. 73).
  - Limits: known item parameters, no polytomous items, one dimension, no missing data (pp. 64, 82).
- **Key sections / equations / pages:** l, E(l), Var(l) Eqs. 1–3 (p. 64); l_z Eq. 4 and l_z\* Eq. 5 (p. 65); corrected EAP and the CTAD steps (p. 66); generalized steps (p. 68); design (pp. 68–70); EAP and MCMC settings (p. 70); Figure 1 and Eq. 6 (p. 71); Tables 2–4 (p. 72); Table 5 (p. 73).

### [x] Glas & Meijer (2003) — Bayesian (posterior predictive) person fit
- **File:** `sources/person_fit_irt/glas_2003_bayesian_person_fit.pdf`
- **Citation:** Glas, C. A. W., & Meijer, R. R. (2003). A Bayesian approach to person fit analysis in item response theory models. *Applied Psychological Measurement, 27*(3), 217–233. https://doi.org/10.1177/0146621603252216
- **Type & length:** Journal article (method and simulation studies); 17 PDF pages (pp. 217–233).
- **Used in:** planned person-fit function: the alternative that carries uncertainty of θ and item parameters; evidence on calibration sample size and on contamination of the estimates.
- **What to find here:**
  - Posterior predictive check: MCMC (Gibbs) draws of item and person parameters from their posterior; at each kept draw the statistic is computed for the observed and for a replicated pattern at the same parameter values; p = share of draws with T(y_rep, ξ) ≥ T(y, ξ) (Eq. 17, pp. 223–224). θ is not re-estimated; item parameters are not fixed. 4,000 iterations, 1,000 burn-in, every 5th kept = 600 draws (p. 224).
  - Design: dichotomous 3-parameter normal ogive; k = 30 or 60 items; n = 100, 400, 1,000; θ from N(0, 1); random or fixed item parameters (γ = .20); 100 replications for type I error, 50 for detection; α = .05 (pp. 224–227).
  - Type I error (Tables 1–2, p. 225): far too high for n = 100 (.07–.26 with random and .08–.26 with fixed item parameters); for n = 400 and 1,000 it is .00–.09, mostly at or below .05 (e.g. l and W .02–.04; UB .00–.04). The authors summarize about .03 at nominal .05 (p. 231). Not reported by trait level.
  - 10% aberrant persons kept in the calibration (n = 400, 1,000). Detection of guessing (Table 3, p. 228) **falls** as more items are affected: for l, .47/.50 at 1/6 of 30 items and .19/.18 at 1/2; θ error of aberrant persons grows to 1.75–1.95 (MAE, 1/3 and 1/2 corrupted) against .73–1.01 at 1/6.
  - Item disclosure (Table 5, p. 229): detection rises with the share of affected items, ζ2 best (.84–.87 with 60 items and 1/3–1/2). Local dependence between adjacent items (Table 7, p. 230): power is negligible, except T1 (.07–.37), whose false alarms also rise.
  - False alarms among normal persons are mostly .01–.05 (Tables 4, 6, 8), with exceptions such as T1 under disclosure with 30 items (.27–.29).
  - Contamination also affects the normal persons' θ: MAE .31–.36 (k = 30) and .25–.35 (k = 60) under guessing (Table 3), against .30 and .22–.23 without aberrant persons (Table 2). (inference: the comparison with Table 2 is mine; the authors compare with Table 1, p. 227.)
- **Key sections / equations / pages:** 3PNO model Eq. 1 and general statistic V(θ) Eq. 2; W Eq. 3, UB Eq. 4, ζ1\*, ζ2\* Eqs. 5–6 (p. 219); l, l_z Eqs. 7–11 (p. 220); Tlag model Eq. 12 (p. 221); Gibbs sampler Eqs. 13–16 (pp. 222–223); Bayes p Eq. 17 (p. 223); Tables 1–2 (p. 225), 3–4 (p. 228), 5–6 (p. 229), 7–8 (p. 230); discussion (pp. 230–231).

### [x] Glas & Dagohoy (2007) — Lagrange multiplier person-fit test for polytomous items
- **File:** `sources/person_fit_irt/glas_2007_person_fit_test_polytomous_irt.pdf`
- **Citation:** Glas, C. A. W., & Dagohoy, A. V. T. (2007). A person fit test for IRT models for polytomous items. *Psychometrika, 72*(2), 159–180. https://doi.org/10.1007/s11336-003-1081-5 (DOI as printed)
- **Type & length:** Journal article (derivation, simulations, empirical example); 23 PDF pages (pp. 159–180).
- **Used in:** planned person-fit function: background for a targeted score test (same trait on two item subsets?) and for the effect of estimated person and item parameters.
- **What to find here:**
  - Score (LM) test of $\delta = 0$ in a model where the trait is shifted by $\delta_g$ on item subset g; GRM, sequential model, GPCM, also multidimensional; df = number of $\delta$'s (pp. 162–164, Appendix A pp. 176–178).
  - Level at .05, 2PL, 20/40/60 items, N = 100–4000: ignoring estimation of θ gives .004–.014; correcting for θ gives .041–.055 with estimated item parameters; adding the item-parameter correction changes little (Table 1, p. 167).
  - Level for polytomous models .030–.057, also with the wrong one of the three models fitted (Table 3, p. 169).
  - Power is low for a trait shift on dichotomous items (.07–.26 with 40–60 items, shift 1.0) and higher for guessing (.55–.86) (Table 2, p. 167); five categories, 20 items: .12–.15 (shift −0.5), .34–.43 (−1.0); 40 items: .23–.32 and .62–.68 (Table 4, p. 170).
  - Three dimensions, 16 items each: level .043–.055 with the correct model, up to .138 with a wrong one; using all subscales to estimate θ adds little power (Table 6, p. 173).
  - Real data (NEO neuroticism): the three models agree only moderately on who is flagged (kappa .37–.55, Table 8, p. 174).
  - Limits: 100 replications; one split (first half / second half); level not reported by trait value; logistic models only.
- **Key sections / equations / pages:** Eqs. 5–7 (LM statistic), p. 162; Eqs. 8–9, p. 163; Eqs. 10–11, p. 164; Eq. 12 and the matrix with item parameters, p. 165; Eqs. 13–14, pp. 176–177; Tables 1–4 pp. 167–170; Table 6 p. 173.

### [x] Braeken & van Laar (2026) — Calibration bias and a mixture expansion
- **File:** `sources/person_fit_irt/braeken_2026_calibration_bias_mixture_person_fit.pdf`
- **Citation:** Braeken, J., & van Laar, S. (2026). Reducing calibration bias for person fit assessment by mixture model expansion. *Educational and Psychological Measurement, 86*(1), 111–134. https://doi.org/10.1177/00131644251364252
- **Type & length:** Journal article (method and simulation study); 24 PDF pages (pp. 111–134). Copyright line 2025, issue 2026.
- **Used in:** planned person-fit function: size of the bias in item parameters when random responders stay in the calibration sample, and what a remedy buys.
- **What to find here:**
  - Person fit as a mixture: a graded response model for typical persons plus a class with uniform random answers (probability 1/K per category, fixed); one extra parameter, the class proportion; a person is flagged if the posterior probability of the random class exceeds that of the typical class (pp. 114–117).
  - Design: 8 items, 4 categories; random responders 0, 10, 20%; n = 1,000 or 4,000; loadings .4 or .7; skewed, modal or uniform thresholds; 36 conditions, 100 replications; Mplus, marginal ML (pp. 118–122). Comparison: individual likelihood ratio with a cut at the 95% quantile from the conditions without random responders (p. 118).
  - Calibration bias of the plain GRM (pp. 123–125): with 10–20% random responders, discriminations are underestimated by about 13% on average (about .07 on the loading scale) and thresholds are biased by about 7% toward a more even category distribution; the bias grows with prevalence and does not noticeably depend on n. Exception: skewed thresholds with loading .4, where loadings are overestimated (Figure 2). The mixture model has near-zero bias.
  - Test information is distorted: down to about 46% (modal) and 58% (uniform thresholds) of the true value on average; with skewed thresholds it can be overestimated (p. 126).
  - Classification: positive predictive value 80% (mixture) vs 75% (likelihood ratio) on p. 127, but 79% vs 74% on p. 129; at 10% prevalence 78% vs 65% (p. 128); negative predictive value 94% for both. False positive rate without random responders 6% (range 5–10%) for the likelihood ratio (p. 127); the mixture flagged nobody in 90% of replications, else at most 2.5% (p. 126).
  - Prevalence: mixture about −3%; likelihood ratio +6% at zero prevalence to −6% at higher prevalence (p. 126, Figure 4).
  - Limits: only uniform random responding over the whole scale; the aberrant model must be specified in advance (pp. 118, 130). Not suitable alone for high-stakes decisions about individuals (pp. 127–128, 129). Type I error by trait level is not reported.
- **Key sections / equations / pages:** individual likelihood ratio Eq. 1 (p. 112); calibration bias and iterative purification (p. 113); mixture likelihood (p. 114, unnumbered); posterior odds Eq. 2 (p. 114); GRM and random model Eqs. 3–4 (p. 116); Eq. 5 (p. 117); Figures 2–3 (pp. 124–125), Table 1 (p. 125), Figures 4–5 (pp. 127–128); discussion (pp. 129–130).

### [x] Qiu, Huang, Wang & Wang (2024) — Iterative purification for l_z
- **File:** `sources/person_fit_irt/qiu_2024_iterative_purification_lz.pdf`
- **Citation:** Qiu, X., Huang, S.-Y., Wang, W.-C., & Wang, Y.-G. (2024). An iterative scale purification procedure on l_z for the detection of aberrant responses. *Multivariate Behavioral Research, 59*(1), 62–77. https://doi.org/10.1080/00273171.2023.2211564
- **Type & length:** Journal article (simulation study and empirical example); 17 PDF pages (cover + pp. 62–77).
- **Used in:** planned person-fit function: whether to purify person and item estimates; contamination of estimates by aberrant persons.
- **What to find here:**
  - Purification removes single *item responses* of a person (squared standardized residual Z² > C; C = 1.64, 2.71, 3.84, called C80, C90, C95), re-estimates the person, repeats until the flagged set is unchanged twice or a maximum (text: say 10; Fig. 1: 30), then re-estimates item parameters and computes l_z on all items (pp. 65-66).
  - Design: 40 dichotomous items, Rasch and 3PL; share of aberrant items (PIAR) 0-.4; difficult-item cheating, random cheating, guessing with success .2; known items (θ = -3 to 3) or estimated items, N = 1,000, share of aberrant persons (PEAR) .1-.5 (Rasch), .05-.2 (3PL); 100 replications; level .05 (pp. 66-67).
  - Level with clean data and estimated items: l_z 4.8%; purified 5.3-5.8% (Rasch), 6.3-6.6% (3PL) (p. 71). Rasch with aberrant persons: mostly conservative, down to 0% (Table 2, p. 71). 3PL: purified rates reach 35.1% and l_z 8.4% at PEAR .2 (Table 3, p. 72).
  - Power, known 3PL items, PIAR .1, θ = 0 (p. 68-69): difficult-item cheating l_z .305, C80 .914, C90 .693, C95 .483; random cheating .084, .473, .281, .168. Power depends strongly on θ, for difficult-item cheating down to near 0 for l_z at θ = 3 (Figs. 3-4, pp. 69-70).
  - Power, estimated items, falls with the share of aberrant persons (Figs. 5-6, pp. 73-74, values read from the figures, approximate): Rasch, difficult-item cheating, PIAR .1, PEAR .1 to .5: l_z about .81 to .03, C80 about .94 to .09. 3PL, PEAR .05/.10/.15: l_z about .51/.04/.03, C95 about .90/.75/.48. Guessing at PIAR .1: about .05-.30 for all methods.
  - Empirical example (26 items, N = 1,000, 3PL, level .05): flagged 5.5% (l_z), 6.1% (C95), 7.6% (C90), 8.1% (C80) (p. 74).
- **Key sections / equations / pages:** Eqs. 1-5 (l_0, 3PL, l_z) pp. 63-64; Eq. 6 and the 7-step algorithm p. 65; flowchart p. 66; Fig. 2 (level by θ) p. 68; Tables 2-3 pp. 71-72; limits pp. 75-76.

### [x] Hong, Lin & Cheng (2021) — Corrected person fit for several factors and mixed item types
- **File:** `sources/person_fit_irt/hong_2021_person_fit_multidimensional_mixed_items.pdf`
- **Citation:** Hong, M., Lin, L., & Cheng, Y. (2021). Asymptotically corrected person fit statistics for multidimensional constructs with simple structure and mixed item types. *Psychometrika, 86*(2), 464–488. https://doi.org/10.1007/s11336-021-09756-3
- **Type & length:** Journal article (derivation, simulation, real-data example); 26 PDF pages (pp. 464–488).
- **Used in:** planned person-fit function: the one-statistic-over-all-factors alternative (corrected l_z for several factors, simple structure).
- **What to find here:**
  - One corrected log-likelihood statistic l\*_zm over all items of a multidimensional graded response model with simple structure; reduces to Sinharay's l\*_z (one factor) and to Albers et al. (dichotomous) (p. 473). Corrections for ML (main text), MAP and WLE (Appendix A, pp. 486–487).
  - Simulation: 2–5 categories, 1–5 traits, 16/32/64 items per trait, θ ∈ {−2,…,2}, ML bounded to [−3, 3], **item parameters known**, 100,000 replications (pp. 476–477). Only ML was simulated; factor correlation was not a design factor.
  - Type I error of l\*_zm at α = .05 (θ = 0 only): .027–.058 with 16 items per trait, .030–.054 with 32, .033–.052 with 64; at α = .01: .006–.013 (Tables 2–4, pp. 478–479). Uncorrected l_zm is conservative, down to .000 for dichotomous items with ≥ 2 traits.
  - l\*_zm tends to get more conservative with more traits and more categories, mainly in short scales; the pattern is not monotone (Tables 2–4).
  - Power (50 % random responses, θ = 0, α = .05, 16 items per trait; Table 5, p. 481): 2 categories .254 (1 trait), .530 (2), .869 (3); 5 categories .316 (1), .555 (2), .908 (5). More items per trait raise power (Tables 6–7, pp. 481–482).
  - Big Five data (5 × 10 items, 5 categories; 15,000 calibration, rest tested): l\*_zm flags .165 overall, l\*_z .104–.132 per subscale (Table 8, p. 483); indicators of flags correlate on average .258 between subscales and .490 with the overall flag (pp. 483–484).
  - Limits: simple structure only, known item parameters, no missing data, no continuous items.
- **Key sections / equations / pages:** l_z mixed format Eqs. 5–9 (pp. 466–467); summed l_zm Eq. 10 (p. 467); multidimensional Eqs. 11–18 (pp. 467–468); l\*_z Eqs. 19–29 (pp. 469–470); l\*_zm Eqs. 30–46 (pp. 471–473); Tables 2–7 (pp. 478–482); Appendix A Eqs. 63–71 (pp. 486–487).

### [x] Conijn, Emons & Sijtsma (2014) — l_z-based person fit for multiscale measures
- **File:** `sources/person_fit_irt/conijn_2014_lz_person_fit_multiscale.pdf`
- **Citation:** Conijn, J. M., Emons, W. H. M., & Sijtsma, K. (2014). Statistic lz-based person-fit methods for noncognitive multiscale measures. *Applied Psychological Measurement, 38*(2), 122–136. https://doi.org/10.1177/0146621613497568
- **Type & length:** Journal article (simulation study and three empirical applications); 15 PDF pages (pp. 122–136).
- **Used in:** planned person-fit function: how to combine evidence over short subscales (overall, per factor, both with FDR).
- **What to find here:**
  - Five strategies (pp. 123–124): l_z on all items as one dimension; l_z per subscale (any significant); sum of subscale l_z values (l_zm); all subsets of subscales; "selection" = overall sum plus each single subscale. p-values by parametric bootstrap; multiple tests controlled by Benjamini–Hochberg.
  - Design (p. 125): graded response model, 5 categories, 5 subscales of 6 or 12 items, factor correlation .4/.6/.8, 10 % or 30 % aberrant persons (random responding), parameters estimated from the contaminated data; 10,000 persons, 50 replications; plus a bifactor condition.
  - Type I error (nominal .05): .01–.05 with 10 % aberrant persons, .00–.01 with 30 % (pp. 125, 127; Table 1, p. 126). Cause: slopes underestimated by 0.13 and 0.32. With true item parameters: .05 (per subscale), .05 (sum), .03 (subsets), .04 (selection) (p. 127).
  - Detection (Table 1, 30 items, 10 % aberrant, r = .6): 40 % random items everywhere: sum .84, per subscale .70, selection .76; one subscale 100 % random: per subscale .56, sum .32, selection .55. With 60 items and one subscale 100 % random: .88 vs .54 vs .87.
  - Sum best for global misfit, per-subscale best for local misfit, selection the recommended compromise (p. 127). Factor correlation and bifactor structure had little effect (pp. 125, 127).
  - Real data (IPIP-50, BSI, BSI-18): 4.5–17.3 % flagged (Table 2, p. 129); removing them changed model fit only slightly (e.g. IPIP RMSEA .115 → .109–.113).
  - Response styles (IPIP-50, N = 6,250): twelve person variables explained .06 of the variance of the summed l_z, and .52 together with the number of end categories chosen (Table 3, p. 130; p. 131). Styles were left out of the simulation (p. 125).
- **Key sections / equations / pages:** method definitions pp. 123–124 (no numbered equations; l_z formulas are in an online appendix, not in the PDF); Table 1 p. 126; Table 2 p. 129; General Discussion pp. 132–133.

### [x] Drasgow, Levine & McLaughlin (1991) — Appropriateness measurement for multidimensional batteries
- **File:** `sources/person_fit_irt/drasgow_1991_appropriateness_multidimensional_batteries.pdf`
- **Citation:** Drasgow, F., Levine, M. V., & McLaughlin, M. E. (1991). Appropriateness measurement for some multidimensional test batteries. *Applied Psychological Measurement, 15*(2), 171–191. DOI not printed in the PDF.
- **Type & length:** Journal article (simulation and real-data study); 21 PDF pages (pp. 171–191).
- **Used in:** planned person-fit function: origin of the multitest statistic; evidence on squared-residual indices and pooling over factors.
- **What to find here:**
  - Multitest versions of six standardized indices (z3, zp, T2, T4, F1, F2) by summing numerators, means and variances over unidimensional subtests; plus an optimal likelihood-ratio index that uses the trait correlation (pp. 173–176).
  - Data: two subtests of 30 and 50 four-option items (ASVAB), trait correlation .8; spuriously high (answers made correct) or low (random) on 15 % or 30 % of items (pp. 177–178). Study 2: real data.
  - Pooling helps: very low ability, 15 % spuriously high, 5 % false positives: optimal index .46 (30 items), .57 (50 items), .72 (both) (p. 179).
  - Practical indices fall clearly short of the optimal one in the multitest case (at 1 % false positives, 30 % spuriously high: best practical/optimal = .85; .47 in the low-average range) (p. 182).
  - Standardization over trait levels (real data, Figure 3, p. 185; text p. 184): z_p, F1 and the regression residual are not consistently well standardized; z3 reasonably, F2 fairly, T2 and T4 well except at very high ability.
  - Real data give more extreme values among ordinary persons than simulated data: z3 < −2 in 3.4 % vs 1.6 % (p. 184).
  - Only correlation .8 and two subtests were studied (authors' limitation, p. 188).
- **Key sections / equations / pages:** Eqs. 5–7 (p. 173), 8–12 (pp. 173–174), 13–19 (p. 174), likelihood ratio Eqs. 20–30 (pp. 175–176); Figures 1–2 (pp. 180–181), 3 (p. 185), 4–5 (pp. 186–187).

### [x] Albers, Meijer & Tendeiro (2016) — l_z\* for tests with several subtests
- **File:** `sources/person_fit_irt/albers_2016_multiple_subtests_person_fit.pdf`
- **Citation:** Albers, C. J., Meijer, R. R., & Tendeiro, J. N. (2016). Derivation and applicability of asymptotic results for multiple subtests person-fit statistics. *Applied Psychological Measurement, 40*(4), 274–288. https://doi.org/10.1177/0146621615622832
- **Type & length:** Journal article (derivation and simulation study); 15 PDF pages (pp. 274–288).
- **Used in:** planned person-fit function: combining person fit over several factors with simple structure.
- **What to find here:**
  - Two statistics for S subtests with binary items: l_zm*(D), pooled and then standardized, ~ N(0, 1); l_zm*(C), the sum of the subtest l_z*, ~ N(0, S), S being the variance (pp. 279–280).
  - Design (p. 280): 4 subtests of 10, 25, 50, 100 2PL items, latent correlations .4 to 1.0, ML scores, estimated item parameters (p. 281), 100 replications of 1,000 persons.
  - Level at .05 (Table 1, p. 282): l_zm*(C) and (D) .036–.038 with 10 items per subtest, .040–.042 with 25 or more; independent of the correlation.
  - One l_z* over all items ignoring the subtests (Table 1): .053–.056 with 10 items per subtest, but .096 at ρ = .4 with 100; acceptable for long subtests only at correlations above about .7–.8 (p. 286).
  - Without the correction the level is down to less than half the nominal value (p. 283; Table 2 for moments).
  - Limits: means stay above 0 (up to 0.34 for (D) at 10 items) and the distribution is skewed (pp. 281–282, 284); no numbers for level .01, no results by trait value.
- **Key sections / equations / pages:** l_z* Eqs. 5–8 (pp. 276–277); l_zm Eqs. 9–11 (pp. 277–278); null distributions pp. 278–280; Table 1 (p. 282), Figure 3 (p. 285).

### [x] Hong, Monroe & Falk (2020) — Person fit under model misspecification
- **File:** `sources/person_fit_irt/hong_2020_person_fit_model_misspecification.pdf`
- **Citation:** Hong, S. E., Monroe, S., & Falk, C. F. (2020). Performance of person-fit statistics under model misspecification. *Journal of Educational Measurement, 57*(3), 423–442. https://doi.org/10.1111/jedm.12207
- **Type & length:** Journal article (simulation study and two empirical examples); 21 PDF pages (JSTOR cover + pp. 423–442).
- **Used in:** planned person-fit function: why the level must be checked conditional on the trait and why model fit matters; documentation warning.
- **What to find here:**
  - Unidimensional, 40 dichotomous items; 1PL/2PL/3PL generating with equal or simpler analysis model (2PL–1PL, 3PL–1PL, 3PL–2PL); two parameter sets; calibration N = 5,000; 5,000 persons overall and at each θ = −2(.5)2; l\*_z and ζ\*_2, MAP/WLE, normal or person-specific resampling reference (pp. 427–428).
  - Correct model: conditional rates .03–.07 at α = .05 and .005–.020 at α = .01 (p. 431; Figures 2–3); resampling controls α = .01 better than N(0,1) (p. 430).
  - Misspecified, overall: rates only modestly raised, at most .080 at α = .05 and .023 at α = .01 (3PL–1PL; Table 3, p. 430).
  - Misspecified, conditional: about .02 to .27 at α = .05 (3PL–1PL, simulated parameters; p. 433). Approximate values from Figures 4–5 (pp. 434–435): 3PL–1PL, θ = −2: .14–.27 (α = .05), up to about .11 (α = .01); 2PL–1PL, θ = +2: about .15 (α = .05), .03–.05 (α = .01), conservative at low θ for the empirical parameters; 3PL–2PL, θ = −2: about .11–.13 (α = .05), .03–.05 (α = .01). Middle range (−.5 to .5) fairly accurate.
  - 3PL–2PL inflates the rates at extreme θ although global fit hardly shows it (Table 2, p. 429; p. 438).
  - No statistic, estimator or reference distribution was robust to the misspecification (pp. 433, 438). Recommendation: compare conditional rejection rates across alternative models, e.g. by sum score (Figures 6–7, pp. 436–439).
- **Key sections / equations / pages:** Eqs. 1–5 (pp. 425–426); Tables 2–4 (pp. 429, 430, 436); Figures 2–5 (pp. 431, 432, 434, 435); resampling scheme in note 3 (p. 440).

### [x] Meijer & Tendeiro (2012) — l_z, l_z\* and model misspecification
- **File:** `sources/person_fit_irt/meijer_2012_lz_model_misspecification.pdf`
- **Citation:** Meijer, R. R., & Tendeiro, J. N. (2012). The use of the l_z and l_z\* person-fit statistics and problems derived from model misspecification. *Journal of Educational and Behavioral Statistics, 37*(6), 758–766. https://doi.org/10.3102/1076998612466144
- **Type & length:** Journal article (short commentary with empirical examples); 10 PDF pages (JSTOR cover + pp. 758–766).
- **Used in:** planned person-fit function: documentation warning to check model and item fit first; short-scale limits of asymptotic references.
- **What to find here:**
  - Check model and item fit before person fit: misfit of a pattern may come from the model, not the person, and model misfit changes the statistic's distribution (p. 759).
  - Data: two dichotomized NPV-J personality scales, N = 866, 28 and 13 items, 2PLM with good S-X² and local-dependence fit (pp. 760–762). l_z has a too light left tail (conservative); l_z\* is close to N(0,1), e.g. at l_z\* < −1.65 (p. 762).
  - With 6-item scales both l_z and l_z\* are far from normal (p. 763, Fig. 2 p. 764); exact enumeration is an alternative, but it is doubtful whether short tests carry enough information (p. 763).
  - Fitting a wrong model (all discriminations fixed at 1.29) thickens the left tail of both statistics (pp. 763–764, Fig. 1C).
  - Little spread in item difficulties gives poor conditions for detection (p. 762).
  - Interpretation is the main problem: little evidence that person-fit values mean something psychologically; external information such as interviews is needed; withholding a score on statistics alone is problematic (pp. 759–760, 764).
  - Results are shown as density plots only; no rejection rates are tabulated.
- **Key sections / equations / pages:** no equations. Item parameters Tables 1–2 (pp. 761–762); distributions Fig. 1 (p. 763), Fig. 2 (p. 764); "Interpretation of Misfit" (pp. 764–765).

### [x] Zhang & Walker (2008) — Missing data, person fit and trait estimation
- **File:** `sources/person_fit_irt/zhang_2008_missing_data_person_fit.pdf`
- **Citation:** Zhang, B., & Walker, C. M. (2008). Impact of missing data on person-model fit and person trait estimation. *Applied Psychological Measurement, 32*(6), 466–479. https://doi.org/10.1177/0146621607307692
- **Type & length:** Journal article (simulation study); 14 PDF pages (pp. 466–479).
- **Used in:** planned person-fit function: what to do with missing responses (use the observed items, no zero-scoring or imputation).
- **What to find here:**
  - 2PL, dichotomous items, MCAR; 10/20/40 items, N = 500/1000/2000, 20% of persons with missing data at 15/30/50% nonresponse, 100 replications (p. 470). Item parameters from MULTILOG on the incomplete data (p. 471). Statistics H^T and D(θ) (pp. 469–470).
  - Four treatments: pairwise deletion (statistic from observed items), missing = incorrect, hot-deck, expected-value imputation (pp. 470–471).
  - No Type I error rates: the criterion is the ROC area between the statistic of fitting persons with and without missing data (.5 = same distribution) (p. 472).
  - Missing = incorrect is worst: areas about .61–.88 (read from Figs. 1–2, pp. 473–474). Pairwise deletion is near .5–.6 at 15–30% but not exact at 50% (up to about .67 for H^T with 40 items); hot-deck is similar or closer to .5 for H^T.
  - Power against simulated cheating (10% of 1000 persons) falls as missingness rises, most with 10 items; D(θ), pairwise, 10 items: area about .93 → .85 from 0% to 50% missing (Fig. 6, p. 478).
  - Trait RMSE: missing = incorrect about 1.0 at 50% missing; omitted about .34–.60 (read from Fig. 3, p. 475).
  - Limit: only MCAR (p. 477); no result for MAR or not-reached items.
- **Key sections / equations / pages:** Eqs. 1–3 (H^T, D(θ)), p. 469; design pp. 470–472; Figs. 1–2 (model-fitting persons), pp. 473–474; Figs. 5–6 (power), pp. 477–478. All figure values are read from graphs, approximate.

### [x] Karabatsos (2003) — Comparing thirty-six person-fit statistics
- **File:** `sources/person_fit_irt/karabatsos_2003_thirty_six_person_fit_statistics.pdf`
- **Citation:** Karabatsos, G. (2003). Comparing the aberrant response detection performance of thirty-six person-fit statistics. *Applied Measurement in Education, 16*(4), 277-298. https://doi.org/10.1207/S15324818AME1604_2
- **Type & length:** Journal article (simulation study); 23 PDF pages (publisher cover page + pp. 277-298).
- **Used in:** planned person-fit function: background on the ranking of statistics; no critical values or levels to take over.
- **What to find here:**
  - 11 nonparametric and 25 parametric statistics, dichotomous Rasch data; 60 data sets of 500 persons: 5 behaviours (cheating, creative, lucky guessing, careless, random) x 5/10/25/50% aberrant x 17/33/65 items (pp. 279-284). Parameters estimated from the contaminated data (p. 284).
  - Criterion is the area under the ROC curve only; no nominal level, type I error or detection rate at a level (pp. 284-285). Results are given only as figures (pp. 286-289), no table of values.
  - Overall order: H^T first; D(theta), C, MCI, U3 tied second; most of the rest tied third (p. 287). Read from Figure 4, approximate: H^T .81, D(theta) .78, C, MCI, U3 .76-.77, l_z .73, G .59, G* .57.
  - Creative and cheating respondents are hardest, careless and random easiest (p. 285; Figure 1). Detection is similar at 5-25% aberrant and collapses at 50% (p. 286; Figure 2); it rises with test length (p. 287; Figure 3, H^T about .78 at 17 items and .84 at 65).
  - "Optimal" cut-offs from the pooled ROC: H^T <= .22, D(theta) >= .55, C >= .53, MCI >= .26, U3 >= .25 (p. 288), recommended to practitioners (pp. 288-289).
  - Limits stated: Rasch only, simulated data, no study of sample size (p. 291). Internal inconsistency: the text gives 40,000 simulated persons (pp. 287-289), while the design and the subgroup counts (6,000, 7,500, 10,000) give 30,000.
- **Key sections / equations / pages:** design (pp. 282-284); Figures 1-4 (pp. 286-289); common form of C, MCI, U3, Eq. 2 (p. 289); formulas of all statistics, Appendices A and B (pp. 294-298).

### [x] Emons, Sijtsma & Meijer (2005) — Global, local and graphical person fit with person-response functions
- **File:** `sources/person_fit_irt/emons_2005_person_response_functions.pdf`
- **Citation:** Emons, W. H. M., Sijtsma, K., & Meijer, R. R. (2005). Global, local, and graphical person-fit analysis using person-response functions. *Psychological Methods, 10*(1), 101-119. https://doi.org/10.1037/1082-989X.10.1.101
- **Type & length:** Journal article (method proposal with a real-data example, no new simulation); 19 PDF pages (pp. 101-119).
- **Used in:** planned person-fit function: follow-up of a flagged person (where on the difficulty scale the pattern departs).
- **What to find here:**
  - Three steps: flag with U3; plot the kernel-smoothed person-response function (PRF: probability of a correct answer against item difficulty 1 - pi_j); test local increases with the number of Guttman errors in an item subset (pp. 102, 108-111).
  - U3 is used only descriptively (the top 5% are selected), because its theoretical sampling distribution did not always keep the nominal level (pp. 108-109).
  - Kernel: standard normal; bandwidth tried .05, .09, .13; .05 was too noisy (many false alarms), .13 nearly linear, .09 a compromise (p. 110). The example used .08 and .09 and a 90% jackknife envelope (p. 112).
  - Local test: the Wilcoxon rank-sum distribution gives an upper bound of the p-value under invariant item ordering (p. 111). The type I error is often .02-.03 at .05 according to an earlier simulation (Emons, 2003; cited on p. 111).
  - Example: RAKIT, N = 1,641, four dichotomous subtests with 50, 50, 65 and 45 items, H^T .60-.74 (p. 111); six flagged cases with PRFs and local tests (Tables 1-2, pp. 112, 117; Figures 8-10, pp. 114-116).
  - Limits: dichotomous items; needs non-intersecting item response functions (argued robust to mild violations, pp. 106-108); auxiliary information is needed to interpret the shape (pp. 104, 117-118).
- **Key sections / equations / pages:** U3, Eqs. 3-4 (p. 108); PRF, Eqs. 5-8 (p. 109); discrete PRF, Eqs. 9-11 (p. 110); local Guttman count, Eq. 12 (p. 111); Figures 1 (p. 103), 9 (p. 115), 10 (p. 116).

### [x] Emons (2008) — Nonparametric person fit for polytomous items
- **File:** `sources/person_fit_irt/emons_2008_nonparametric_person_fit_polytomous.pdf`
- **Citation:** Emons, W. H. M. (2008). Nonparametric person-fit analysis of polytomous item scores. *Applied Psychological Measurement, 32*(3), 224-247. https://doi.org/10.1177/0146621607302479
- **Type & length:** Journal article (simulation study and real-data example); 24 PDF pages (pp. 224-247).
- **Used in:** planned person-fit function: benchmark for ordinal items, power expected on short questionnaires, a simple descriptive alternative.
- **What to find here:**
  - Statistics: Guttman errors over item steps G^p, its normed form G^p_N, generalized U3^p, against the standardized log-likelihood l_z^p (pp. 227-232).
  - Design: GRM, J = 12 or 24, 3 or 5 categories (M = 2 or 4), trait variance 1.0 or 1.6; random responding, extreme response style, reversed scoring on 6 to all items; parameters from 1,000 clean persons, then 3,000 clean and 3,000 aberrant persons (pp. 228-234). Critical values are quantiles of the clean sample for all four statistics (pp. 233-234), so the level holds by construction.
  - Random responding, alpha .05, low discrimination, G^p / G^p_N / U3^p / l_z^p: J = 12, 6 items, 5 categories .49/.43/.41/.52; J = 24, 12 items .73/.68/.63/.80; J = 24, 18 items .90/.86/.81/.93 (Table 2, p. 236). l_z^p is ahead of G^p by .01-.11 (p. 234).
  - Extreme response style, all 12 items, alpha .05, low discrimination: 3 categories .39/.47/.55/.47, 5 categories .57/.71/.73/.60 (Table 3, p. 237): the normed statistics beat l_z^p. With 6 of 12 items all four are at or below .32.
  - Reversed scoring, 6 of 12 items, 5 categories, low discrimination, alpha .05: .40/.30/.25/.38; all 12 items: .22/.22/.19/.18 (Table 4, p. 239).
  - G^p depends on the sum score, G^p_N and U3^p much less; patterns with scores near the extremes were discarded (p. 234; Figure 3, p. 235). Real data: 8 four-category items, 828 persons, 153 excluded for extreme scores; 44 flagged by at least one nonparametric statistic, 23 by all three (pp. 240-241).
- **Key sections / equations / pages:** G^p Eq. 1 (p. 227); G^p_N Eq. 2 and U3^p Eq. 3 (p. 228); l_z^p Eq. 6 (p. 232); Table 1 item parameters (p. 233); Tables 2-4 (pp. 236, 237, 239); Appendix: recursion for the maxima (pp. 243-245).

### [x] Tendeiro & Meijer (2014) — Usefulness of simple nonparametric statistics
- **File:** `sources/person_fit_irt/tendeiro_2014_nonparametric_invalid_test_scores.pdf`
- **Citation:** Tendeiro, J. N., & Meijer, R. R. (2014). Detection of invalid test scores: The usefulness of simple nonparametric statistics. *Journal of Educational Measurement, 51*(3), 239-259. (The article's DOI is not printed; the JSTOR copy gives the stable URL https://www.jstor.org/stable/24018123.)
- **Type & length:** Journal article (review and simulation study); 22 PDF pages (JSTOR cover page + pp. 239-259).
- **Used in:** planned person-fit function: comparison with l_z*, effect of test length and discrimination, how to obtain critical values, advice for the help page.
- **What to find here:**
  - Design: 3PLM, N = 1,000; 15, 25, 40 items; low, high or mixed discrimination; 5/10/25% aberrant persons; 20/40/50% aberrant items; spuriously low, high, mixed; scattered or consecutive items; 100 replications (pp. 248-249).
  - Critical values of the nonparametric indices: 5% quantiles from a separate clean calibration set of 10,000 persons per condition (p. 249).
  - False positives: nominal 5% kept, except l_z* about 2% and H^T about 6% (p. 250).
  - Scattered misfit: H^T best, then U3, C*, U1; l_z* and the probability of exceedance (15 items only) below them; CUSUM far lower (pp. 250-252). Read from Figure 1 (p. 251), approximate, high discrimination: H^T .62-.68, l_z* about .38-.46; low discrimination: about .27-.30 against .17-.21.
  - Discrimination and test length have large effects; the share of aberrant persons has no relevant effect on the nonparametric indices but lowers l_z* (pp. 250, 252).
  - Consecutive aberrant items: CUSUM statistics are best, especially with low to moderate discrimination; H^T catches up with high discrimination (pp. 252-255; Figure 2, p. 253). No tables of detection rates, only figures and omega-squared.
- **Key sections / equations / pages:** C (Eq. 1) and C* (p. 241); U1, U3, H^T (p. 242); probability of exceedance, Eq. 2 (p. 243); CUSUM (pp. 244-246); design (pp. 247-249); Figures 1-2 (pp. 251, 253); guidelines (pp. 254-256).

### [x] Tendeiro, Meijer & Niessen (2016) — `PerFit` R package
- **File:** `sources/person_fit_irt/tendeiro_2016_perfit_r_package.pdf`
- **Citation:** Tendeiro, J. N., Meijer, R. R., & Niessen, A. S. M. (2016). PerFit: An R package for person-fit analysis in IRT. *Journal of Statistical Software, 74*(5), 1–27 (page range taken from the PDF pagination). https://doi.org/10.18637/jss.v074.i05
- **Type & length:** Software article; 27 PDF pages (printed page = PDF page).
- **Used in:** planned person-fit function: model for the interface (result object, simulated cut-off, flagged cases, plots, missing data) and a possible comparison target for l_z.
- **What to find here:**
  - 18 statistics in version 1.4 (Table 2, p. 6): group-based (Guttman errors, U3, H^T and others, polytomous G^p, G^p_n, U3^p) and parametric l_z, l_z^p (polytomous), l_z\* (dichotomous only). Each has a stated misfit tail.
  - Input is an N × I matrix of 0…m−1 scores, same number of categories for all items; defaults 2PLM with ML θ (dichotomous), graded response model with EAP (polytomous) (pp. 10–12). No factor models, no multidimensionality, no groups.
  - `cutoff()` (p. 15): simulates `Nreps` = 1000 model-fitting vectors (parametric or nonparametric; abilities or total scores resampled from the sample; parameters not re-estimated in the description), then bootstraps the quantile `Blvl` = .05 (`Breps` = 1000); cut-off = median, with SE and CI. The cut-off varies between runs.
  - Missing data (pp. 11–12): pairwise, hot-deck, nonparametric-model or parametric-model imputation; with many missing values better not to compute the statistic. The text calls both "Pairwise" and "NPModel" the default; the printed signatures show "Pairwise".
  - PRF (`PRFplot()`, pp. 19–20): dichotomous only; Gaussian kernel over item difficulty 1 − π_i, bandwidth h = .09 (0.07–0.11 advised), jackknife variability bands.
  - Claims simple group-based statistics (H^T, U3) do as well as or better than most model-based ones (p. 9, citing Karabatsos, 2003; Tendeiro & Meijer, 2014); no own simulation.
  - Person fit rarely identifies the cause of misfit; follow up with interviews or covariates (p. 5); check IRT model fit first (p. 4).
- **Key sections / equations / pages:** log-likelihood Eqs. 1–2 p. 6; C, C*, U3 Eqs. 3–5 p. 7; A/D/E, H^T Eqs. 6–7 p. 8; U3^p, G^p, G^p_n Eqs. 8–10 p. 9; arguments and missing data pp. 10–12; output object pp. 12–13; `PerFit.PFS`, `PerFit.SE` p. 14; `cutoff` pp. 15–16; `flagged.resp` pp. 16–18; `summary` p. 18; `PRFplot` pp. 19–20; `plot` pp. 20–21.

### [x] Rupp (2013) — Review of simulation designs in person-fit research
- **File:** `sources/person_fit_irt/rupp_2013_review_person_fit_simulation_design.pdf`
- **Citation:** Rupp, A. A. (2013). A systematic review of the methodology for person fit research in Item Response Theory: Lessons about generalizability of inferences from the design of simulation studies. *Psychological Test and Assessment Modeling, 55*(1), 3–38. (No DOI printed.)
- **Type & length:** Journal article (systematic review of methodology); 36 PDF pages (pp. 3–38; printed page = PDF page + 2).
- **Used in:** planned person-fit function: checklist for the design of the simulation study.
- **What to find here:**
  - Searches work from 2000 to 2010 on unidimensional parametric and nonparametric IRT (and some factor analysis): 44 peer-reviewed sources (p. 8), 25 in the simulation tables (p. 8), 29 applied sources (p. 21). Adaptive testing and multilevel regression are not analysed in detail (p. 8).
  - Five questions that define the generation of aberrance: how many persons, which persons, how, to how many items, to which items (p. 12). Table 1 (pp. 10–11) gives each study's values.
  - Share of aberrant persons manipulated in only five of the reviewed simulation papers; detection falls as the share grows; in Karabatsos, 5%, 10% and 25% gave similarly high rates, 50% clearly weaker power (p. 13). Share of affected items ranges from 8% to 100% (p. 14).
  - Common design: N = 1,000 persons in about half of the studies; only about a third vary N (p. 16). Test length about 20–60 items (p. 17). Difficulties mostly about −2 to 2, discriminations about .75 to 2 (p. 17). Normal trait is usual, about a third also use non-normal (mostly uniform); only two studies use both (p. 16).
  - No consensus on replications (p. 18). Type I level .05 in all but one study (p. 19). Best practice for power: empirical cut-offs that hold the nominal level (pp. 19–20).
  - Limits: the review reports ranges and advice, no pooled power figures (p. 21); it gives no recommended number of replications, share of aberrant persons or test length.
- **Key sections / equations / pages:** no equations. Table 1 (pp. 10–11, operationalizations), Table 2 (p. 15, generating models, trait distribution, item parameters, statistics), Table 3 (pp. 22–24, applied studies); five questions p. 12; design factors pp. 16–21; discussion pp. 27–31.

---

## F3. Careless responding, response styles, and what to do with flagged persons

Folder: `sources/careless_responding/`

### [x] Meade & Craig (2012) — Identifying careless responses in survey data
- **File:** `sources/careless_responding/meade_2012_identifying_careless_responses.pdf`
- **Citation:** Meade, A. W., & Craig, S. B. (2012). Identifying careless responses in survey data. *Psychological Methods, 17*(3), 437–455. https://doi.org/10.1037/a0028085
- **Type & length:** Journal article (empirical study and simulation study); 19 PDF pages (pp. 437–455).
- **Used in:** planned person-fit function: what a distance statistic finds among other carelessness indices; share of careless respondents; help-page advice.
- **What to find here:**
  - Study 1: N = 386 students, 1-7 items, long web survey (mainly 300 IPIP items plus other scales and bogus items). Latent profile analysis: 89% careful, 9% inconsistent, 2% long strings of one answer (Table 6, p. 445). Factor mixture model: 45 careless against 336 (p. 446). Overall about 10-12% (p. 452).
  - Distance here is the Mahalanobis distance of the raw items, computed per broad factor (60 items) and averaged (p. 442). It correlated -.57 with even-odd consistency and with psychometric synonyms, .39 with bogus items, .10 and .22 with average and maximum LongString (Table 4, p. 444). Mean distance: careful 53.09, inconsistent 100.20, long-string 69.84 (Table 6).
  - Predicting the careless class (Table 8, p. 447), sensitivity: psychometric synonyms 73.3%, even-odd and bogus items 64.4%, distance 31.3%, LongString 4.4%. The classes were defined with several of these indices as covariates.
  - Study 2: 100 items (5 factors of 20), graded response model, 7 categories, N = 1,000, 100 replications; 5-20% careless, all or about 25% of items random, uniform or normal random answers (pp. 447-448).
  - Uniform random answers: distance near perfect when all items are random (sensitivity about 99.9%, specificity 100%); 75-87% when 25% are (Table 10, p. 449). Normal (midpoint-centred) answers on all items: sensitivity .38% at 5% prevalence and 0% above; on 25% of items: 23-49% (Table 11, p. 450). Classification is by logistic regression with one index as predictor, so the cutoff is fitted to the true labels (not usable in practice; inference).
  - Recommendations (p. 452): instructed-response items (about one per 50-100 items, at most three), even-odd consistency, maximum LongString and Mahalanobis distance together; no single index is enough. Cutoffs need judgment.
- **Key sections / equations / pages:** indices pp. 442-443; Tables 4-8 pp. 444-447; simulation Tables 10-13 pp. 449-451; recommendations p. 452. No numbered equations.

### [x] Niessen, Meijer & Tendeiro (2016) — Detecting careless respondents
- **File:** `sources/careless_responding/niessen_2016_detecting_careless_respondents.pdf`
- **Citation:** Niessen, A. S. M., Meijer, R. R., & Tendeiro, J. N. (2016). Detecting careless respondents in web-based questionnaires: Which method to use? *Journal of Research in Personality, 63*, 1–11 (no issue printed). https://doi.org/10.1016/j.jrp.2016.04.010
- **Type & length:** Journal article (experimental data with instructed careless responding + simulation); 11 PDF pages (printed page = PDF page).
- **Used in:** planned person-fit function: what a Mahalanobis-type and person-fit statistics detect and miss; recommended handling of flagged cases.
- **What to find here:**
  - Design: 100-item IPIP Big Five (5 × 20 items, 5 categories recoded to 4), 266 students: 196 honest, 70 told to respond quickly without care (pp. 4–6). Compared: self-report "use my data", bogus and instructed items, response time, maximum longstring, even-odd index, Mahalanobis distance over all observed items, and subscale-summed Guttman errors (G^p_m) and l^p_zm (PerFit).
  - Rational cut-offs, sensitivity/specificity (Table 2, p. 7): use-me .49/.86; instructed item .81/.29; bogus .51/.60; response time (< 6 min) .21/.97; longstring (> 7) .19/.94; even-odd (< .30) .20/.95.
  - Empirical cut-offs, sensitivity at 5/10/20% careless (Table 3, p. 7; level equals that share, so specificity .95/.90/.80 by design; .90/.90/.80 for time and longstring): response time .46/.46/.51; longstring .31/.31/.36; even-odd .20/.25/.30; Mahalanobis .12/.22/.43; G^p_m .31/.33/.40; l^p_zm .32/.36/.39.
  - Correlations (Table 4, p. 8): Mahalanobis with G^p_m .8, with l^p_zm −.7, with maximum longstring −.4; longstring with G^p_m −.1.
  - Simulation (random answers on 10/25/50% of items, 5/10/20% random persons; Fig. 1, p. 9): person-fit detection rises to about 1.0 at 50% random items; at 10% items it is about .1–.45. Mahalanobis is lower, especially at 5% random persons (about .1 even with 50% random items; read from the figure). Uniform random answering is much easier to detect than real careless answering (p. 8).
  - Recommendation (p. 8): quick checks with longstring (extreme cases) and response time; person fit for inconsistency; G^p sum preferred for fewer restrictions. Overall sensitivity of all methods is low.
  - Handling (p. 10): do not blindly remove; report results on the full and cleaned data; say why cases were removed; preferably preregister statistics and cut-offs.
- **Key sections / equations / pages:** method descriptions pp. 2–5; design and cut-offs pp. 4–6; Table 1 p. 6; Tables 2–3 p. 7; Table 4 p. 8; Fig. 1 p. 9; "How should we handle careless respondents?" p. 10; Guttman-error worked example, Appendix A, pp. 10–11. No equations.

### [x] Hong, Steedle & Cheng (2020) — Methods of detecting insufficient effort responding
- **File:** `sources/careless_responding/hong_2020_insufficient_effort_responding.pdf`
- **Citation:** Hong, M., Steedle, J. T., & Cheng, Y. (2020). Methods of detecting insufficient effort responding: Comparisons and practical recommendations. *Educational and Psychological Measurement, 80*(2), 312–345. https://doi.org/10.1177/0013164419865316
- **Type & length:** Journal article (simulation study and applied analysis); 34 PDF pages (pp. 312–345).
- **Used in:** planned person-fit function: power of a distance statistic against l_z and simple indices on ordinal items; masking by the share of aberrant persons.
- **What to find here:**
  - Indices: mean absolute difference between positive and negative items (MAD), intraindividual SD (IRV), long string, psychometric antonyms, Mahalanobis distance (MD) of the raw items, l_z with the true IRT model (pp. 315-317). Design: three-factor graded response model, 6 categories, 27/54/108 items, N = 500 and 5,000, 10/20/30% aberrant persons, 25/50/100% of items affected; middle, uniform random, reversed and same-category answers; 100 replications (pp. 319-322). Tables show only 54 items, N = 5,000.
  - MD did not follow chi-square: on 6-category data the variance was much larger, and the chi-square cutoff flagged almost half of a clean sample in some conditions; a parametric-bootstrap cutoff at .01 was used (71.59, 118.71, 206.35 for 27, 54, 108 items; Table 3, p. 320).
  - Random answers, sensitivity at prevalence 10/20/30% (Table 5, p. 324): MD .194/.071/.020 (25% of items), .541/.195/.041 (50%), .804/.262/.024 (100%); l_z about .47, .87, .99 at each severity, unaffected by prevalence.
  - Same-category answers: long string 1.000 everywhere; MD .000-.137; l_z .41-.55. Middle answers: MD at most .079; l_z .15-.50. Reversed answers: MD at most .023 (Table 5).
  - Combining MAD, IRV, long string and l_z kept specificity at .955 or above; flagging by all six went down to .865 (Tables 4-5, pp. 323-324; p. 325). Under IER at 25/50/100% of items the combined sensitivity averaged .14/.40/.76 (p. 325).
  - Real data (N = 48,448, 108 items): flagged .146 by long string, .136 IRV, .072 MAD, .004 l_z; removing all flagged dropped 36.1% and lowered the total-score correlation with GPA from .500 to .470 (Tables 6-7, pp. 336-337; p. 337). The text also says about 33.0% (p. 338).
- **Key sections / equations / pages:** MD and l_z definitions p. 317; cutoffs Table 3 p. 320; specificity and sensitivity Tables 4-5 pp. 323-324; validity effects pp. 326-334; discussion pp. 338-340. No numbered equations.

### [x] Patton, Cheng, Hong & Diao (2019) — Iterative cleansing of careless responders with l_z*
- **File:** `sources/careless_responding/patton_2019_detection_treatment_careless_responses.pdf`
- **Citation:** Patton, J. M., Cheng, Y., Hong, M., & Diao, Q. (2019). Detection and treatment of careless responses to improve item parameter estimation. *Journal of Educational and Behavioral Statistics, 44*(3), 309–341. https://doi.org/10.3102/1076998618825116
- **Type & length:** Journal article (simulation study and real-data example); 34 PDF pages with the JSTOR cover (pp. 309–341; PDF page = printed page − 307).
- **Used in:** planned person-fit function: what contamination of the calibration sample does to level, power and item parameters, and what refitting without flagged persons gains.
- **What to find here:**
  - Iterative procedure (p. 313): fit the 2PL by marginal ML, estimate every person's trait (ML or WL), flag l_z* < −1.65, refit without the flagged, score and test **all** persons again; stop when at most .01 of persons change class. The one-step version flags once and refits once (the text gives −1.64 for it). The critical value is from N(0,1); nothing is simulated.
  - Design: 40 binary items (10, 20, 30 in Study 3), N = 500 or 3,000, 100 replications. Study 1: 10% or 30% of persons answer all items at random (p = .5). Study 2: of the 10% or 30% careless, 80% give 1–10 random answers and 20% give 30–40 (pp. 314, 322, 324).
  - Study 1, one step → iterative, false-positive rate (nominal .05) and power: 10% careless .014 → .070 and .96 → >.99; 30% careless .005 → .065 and .76 → >.99 (Table 1, p. 316).
  - Study 2: false positives .029 → .059 (10%) and .013 → .050 (30%); power for moderately careless .23 → .33 and .14 → .30, extremely careless .97 → .98 and .93 → .99, all careless .37 → .46 and .30 → .44 (Table 2, p. 330).
  - Contamination lowers the discriminations, most for high ones: up to about −1.5 (10%) and −2.5 (30%) in Study 1, −.75 and −1.5 in Study 2 (mean true a = 1.76; pp. 318, 320, 324), and makes their empirical SEs too small. One step is enough at 10%; at 30% only the iterative version removes the bias. At 10% the iterative one over-flags and slightly over-corrects (pp. 318–322, 327).
  - Limits: meant for 20 items or more (power much lower below); sparse categories can stop the iterations from converging; not meant for 50% or more careless persons; 2% (10% careless) and 5 of 100 (30%) Study 1 replications did not converge and were dropped (pp. 316, 320, 331, 334–335).
  - Real data (19 items dichotomized, N = 6,457, 5 iterations): flagged 8.39% without cleansing, 13.11% after one step, 17.39% iteratively; several discriminations rise, one from 2.27 to 2.92 to 3.95 (pp. 332–333, Table 3).
- **Key sections / equations / pages:** Eq. 1 (2PL, p. 311), Eq. 2 (l_z, p. 311), correction for l_z* (p. 312, unnumbered), algorithm p. 313, Tables 1 (p. 316), 2 (p. 330), 3 (p. 333), Figure 9 (l_z* against the trait estimate, p. 331), Discussion pp. 334–336.

### [x] Zijlstra, van der Ark & Sijtsma (2007) — Outlier scores and discordancy tests for item data
- **File:** `sources/careless_responding/zijlstra_2007_outlier_detection_questionnaire_data.pdf`
- **Citation:** Zijlstra, W. P., van der Ark, L. A., & Sijtsma, K. (2007). Outlier detection in test and questionnaire data. *Multivariate Behavioral Research, 42*(3), 531–555. https://doi.org/10.1080/00273170701384340
- **Type & length:** Journal article (method proposal, ten real data sets; no simulation); 26 PDF pages with the publisher's cover (pp. 531–555; PDF page = printed page − 529).
- **Used in:** planned person-fit function: model-free comparison statistics, and how to judge whether flagged persons change results.
- **What to find here:**
  - Two scores without a latent variable model: O+ (how often a person picks unpopular categories, Eqs. 1–2, p. 535) and G+ (weighted Guttman errors, Eq. 4, p. 537).
  - Suspected cases by Tukey's fences (above Q3 + 1.5 IQR); formal test by the generalized ESD with outward consecutive testing against masking and swamping, after a Box-Cox transformation (pp. 539–542, Eqs. 5–7).
  - Ten data sets (6–60 items, 2–7 categories, N = 425–1,641): fences flagged 0% to 8.7%; ESD found none in 14 of the 20 cases (Table 3, p. 547; p. 549).
  - The transformation reached normality (Shapiro–Wilk) in only 3 of 20 cases, because of few distinct values, one dominant value or a flat distribution (pp. 548–551).
  - Removing flagged cases was compared with removing as many random cases (1,000 times, 2.5th–97.5th percentile; pp. 542–543). Removal by O+ mostly lowered alpha and scalability coefficients (cases from the tails of the total score), removal by G+ mostly raised them (Table 4, p. 550).
  - Recommendation: inspect outliers; delete only if there is a reasonable explanation that the case is not from the population; otherwise consider that the model is wrong, or use robust estimation or a transformation (p. 552). Level and detection rates are unknown (real data; p. 551).
- **Key sections / equations / pages:** Eqs. 1–2 (p. 535), 3 (p. 535), 4 (p. 537), 5–6 (ESD and its p-value bound, p. 540), 7 (Box-Cox, p. 541), Tables 3 (p. 547) and 4 (p. 550), Discussion pp. 550–552.

### [x] Zijlstra, van der Ark & Sijtsma (2011) — Can outliers be detected and should they be removed?
- **File:** `sources/careless_responding/zijlstra_2011_outliers_questionnaire_data_removal.pdf`
- **Citation:** Zijlstra, W. P., van der Ark, L. A., & Sijtsma, K. (2011). Outliers in questionnaire data: Can they be detected and should they be removed? *Journal of Educational and Behavioral Statistics, 36*(2), 186–212. https://doi.org/10.3102/1076998610366263
- **Type & length:** Journal article (four simulation studies and a real-data example); 28 PDF pages with the JSTOR cover (pp. 186–212; PDF page = printed page − 184).
- **Used in:** planned person-fit function: level and detection of the raw-item Mahalanobis distance on 5-category items, and whether removing flagged persons reduces bias.
- **What to find here:**
  - Six statistics: MD² of the raw items, local outlier factor (LOF), O+, G+, variance of the person's answers, count of extreme answers; all tested with the ESD, critical value 2.5758, nominal specificity .99, outward testing with mean and SD recomputed at each step (pp. 190–196).
  - Design: graded response model, 12 items, 5 categories, a = 1.3, N = 500, 1,000 replications; 5, 10, 20% extreme, uniformly random or faking respondents (pp. 196–198).
  - Without contaminants, mean specificity: LOF .939, E+ .960, MD² .968, G+ .973, O+ .982, variance .993 (p. 197).
  - Detection by MD² at 5/10/20%: random .775/.744/.618, extreme .519/.468/.340, faking .085/.051/.032; G+ random .788/.764/.651; LOF random .864/.837/.619 (Table 1, p. 199). The fall with the share is attributed to masking (p. 200).
  - Effect of contaminants without removal at 5/10/20%: bias of alpha (.836 clean) random −.017/−.036/−.077, extreme −.001/−.002/−.005; bias of the validity correlation (.459 clean) random −.016/−.034/−.066 (Table 2, p. 203).
  - Removal by MD² reduced the bias under random answering (alpha at 20%: −.077 → −.017; validity −.066 → −.028), made it larger under extreme responding (alpha −.005 → .015) and in clean data shifted percentile ranks (mean absolute difference 0.173) and alpha (+.008) (Table 2, p. 203).
  - Recommendation: MD² and G+ best; removal helps for random answering, usually not for faking or extreme responding, and should be avoided in regular data; the researcher decides, and robust statistics are an alternative (pp. 205–210).
- **Key sections / equations / pages:** MD² (p. 191, unnumbered), LOF Eqs. 1–3 (pp. 191–192), O+ Eqs. 4–5 (p. 193), G+ Eqs. 6–8 (pp. 193–194), ESD Eq. 9 (p. 195), Tables 1 (p. 199), 2 (p. 203), 4 (p. 209).

### [x] Beck, Albano & Smith (2019) — Person fit as an index of inattentive responding
- **File:** `sources/careless_responding/beck_2019_person_fit_inattentive_responding.pdf`
- **Citation:** Beck, M. F., Albano, A. D., & Smith, W. M. (2019). Person-fit as an index of inattentive responding: A comparison of methods using polytomous survey data. *Applied Psychological Measurement, 43*(5), 374–387. https://doi.org/10.1177/0146621618798666
- **Type & length:** Journal article (empirical study, no simulation); 14 PDF pages (pp. 374–387).
- **Used in:** planned person-fit function: caution on power in real 5-point data and on removing flagged persons.
- **What to find here:**
  - Statistics: H^T, U3, normed Guttman errors, l_z (graded response model, EAP scores) and total response time (pp. 376–380). No Mahalanobis or residual distance.
  - Data: 34 five-point attitude items in four factors (10, 7, 7, 10), two online low-stakes administrations, N = 1,368 and 3,831 (p. 379).
  - Criterion for inattention: one instructed item ("choose Choice 4"), about two thirds through (p. 379). It is a proxy (p. 385).
  - AUC in the two administrations: H^T .66/.66; l_z .59/.61; response time .61/.57; normed Guttman .51/.52; U3 .51/.51 (p. 380). All poor or worse by the authors' scale.
  - CFA (four factors, ML, lavaan) fit is poor throughout; full data CFI .742/.730, RMSEA .065/.066, SRMR .064/.063; without instructed-item failures .770/.749, .062/.064, .057/.058; n 1,236 to 1,111 and 3,505 to 3,176 (Table 1, p. 382).
  - Effect of removal depends on the cut-off (Tables 1–3, pp. 382–383): l_z raised CFI in all six comparisons (.752–.866); others sometimes lowered it (e.g. U3 .618 and Guttman .642 at the max-AUC cut-off, admin 1).
- **Key sections / equations / pages:** Eqs. 1–2 (U3, p. 376), Eq. 3 (H^T, p. 377), Eq. 4 (l_z, p. 377); method pp. 379–380; Figure 1 (ROC, p. 381); Tables 1–3 (pp. 382–383), Table 4 (cut-offs, p. 384).

### [x] Jones, Wind, Tsai & Ge (2023) — Person fit and traditional indices for careless patterns
- **File:** `sources/careless_responding/jones_2023_person_fit_traditional_careless_indices.pdf`
- **Citation:** Jones, E. A., Wind, S. A., Tsai, C.-L., & Ge, Y. (2023). Comparing person-fit and traditional indices across careless response patterns in surveys. *Applied Psychological Measurement, 47*(5-6), 365–385. https://doi.org/10.1177/01466216231194358
- **Type & length:** Journal article (simulation and empirical study); 21 PDF pages (pp. 365–385).
- **Used in:** planned person-fit function: what (too) low misfit can and cannot say about repeated identical answers.
- **What to find here:**
  - Indices: Rasch infit and outfit MSE, polytomous l_z (partial credit model), raw-item Mahalanobis D, LongString, validity items, completion time (pp. 370–372).
  - Simulation: PCM, 30 items, 4 categories, N = 2,000, θ ~ N(0,1), difficulties N(0, .5); careless of each of two types 0, 5, 10, 20% (total up to 40%), on 50–100% of items; constant = one random category on a consecutive block; random = new random category on random items; 100 replications (pp. 372–373).
  - AUC, constant responders, at 5/10/20%: LongString .999; infit .893/.899/.895; outfit .870/.874/.865; l_z .769/.768/.745; Mahalanobis .750/.803/.864 (Figure 1, p. 375; text p. 378).
  - AUC, random responders: Mahalanobis .977/.977/.970; l_z .938/.915/.835; infit .925/.902/.813; outfit .927/.903/.809; LongString .649/.650/.650 (Figure 1, p. 375).
  - Real data: 2,049 students, 4-point teaching survey, 29 items in 7 subdomains plus 3 validity items; 16% gave the same answer to the whole scale (pp. 373, 376).
  - Limits: two patterns only, complete data, unidimensional Rasch, cut-offs not studied (p. 381).
- **Key sections / equations / pages:** D (p. 368), infit, outfit, l_z (p. 369), all unnumbered; Table 1 (cut-offs, p. 371); bootstrap (pp. 373–374); Figure 1 (p. 375); Tables 3–6 (pp. 377–380).

### [x] Plieninger (2017) — How much do response styles bias results?
- **File:** `sources/careless_responding/plieninger_2017_mountain_molehill_response_styles.pdf`
- **Citation:** Plieninger, H. (2017). Mountain or molehill? A simulation study on the impact of response styles. *Educational and Psychological Measurement, 77*(1), 32–53. https://doi.org/10.1177/0013164416636655 (the PDF prints 2016 above Vol. 77(1)).
- **Type & length:** Journal article (simulation study and empirical example); 22 PDF pages (pp. 32–53).
- **Used in:** planned person-fit function and its simulation study: size of response styles in real data; help page (styles are no reason to remove persons).
- **What to find here:**
  - Model: multidimensional rating-scale model in which a style is one more dimension of all items (pp. 34–36). Weights of the five categories: extreme style 1 0 0 0 1, agreement 0 0 0 1 1, reversed items 4 3 2 1 0 (pp. 36, 39).
  - Design: trait variance 1, style variance 0 to 1, 200 persons, 10 items per trait with 0 to 5 reversed ones, random correlations of style and trait, 100,000 replications (pp. 37–39).
  - If style and trait are unrelated, bias is small: on average, alpha is .01 too high under agreement and .00 under the extreme style (Table 1, p. 41), correlations of two scales by .01 and .00 (Table 2, p. 43); it rarely exceeds .05 (p. 40). It grows fast if they are related.
  - Style variance as large as that of the trait: r of true and observed scores .93 without a style, .92 with the extreme style, .93 / .92 / .89 with agreement and 4 / 2 / 0 reversed items (Fig. 5, p. 45).
  - **Size in real data** (pp. 46–47): 50 Big Five items, N = 8,745, partial credit model. Variances: traits .54 to 1.20, extreme style 1.02, agreement .14. Correlations with the traits −.19 to .04 and −.09 to .11, between the styles .26. With the weights 2 1 0 1 2 the variance of the extreme style is .35 (p. 50), so sizes depend on the coding.
  - Advice: about one third of reversed items controls agreement well (p. 48); they do not help against the extreme style (pp. 48–49).
  - Limits: model fit, loadings and thresholds were not studied; nothing on finding single persons.
- **Key sections / equations / pages:** weights p. 36; design pp. 37–39; Tables 1–2 pp. 41, 43; example pp. 46–47; limits pp. 48–49.

### [x] Arias et al. (2024) — Factor mixture model for answers that ignore the content
- **File:** `sources/careless_responding/arias_2024_non_content_response_styles_factor_mixture.pdf`
- **Citation:** Arias, V. B., Ponce, F. P., Garrido, L. E., Nieto-Cañaveras, M. D., Martínez-Molina, A., & Arias, B. (2024). Detecting non-content-based response styles in survey data: An application of mixture factor analysis. *Behavior Research Methods, 56*, 3242–3258. https://doi.org/10.3758/s13428-023-02308-w
- **Type & length:** Journal article, open access (simulation study and one real data set); 17 PDF pages (pp. 3242–3258).
- **Used in:** planned person-fit function and its simulation study: probabilities for careless persons who prefer some categories; an alternative to person-fit statistics; how a few careless persons can look like a style of everybody.
- **What to find here:**
  - Careless persons, probabilities of the categories 1 to 5 (Table 2, p. 3246): acquiescent .05 .05 .10 .40 .40, dis-acquiescent the reverse, middle .025 .075 .80 .075 .025, random .20 each, patterned .05 .05 .20 .35 .35 for odd and .35 .35 .20 .05 .05 for even items. The authors call all of them response styles.
  - Model: one factor, two latent classes. In the careless class all intercepts are equal and all loadings are equal (p. 3244; Fig. 1). Negatively worded items are not recoded; a person is flagged if the probability of this class is at least .50 (p. 3245).
  - Simulation: 14 items with 5 categories, parameters from the answers of 203,090 persons, N = 500, 2000, 5000, 3 to 40% careless persons with the five kinds in equal parts, 100 datasets per cell (pp. 3246–3247). Results by kind are not reported.
  - Half of the items worded negatively: .60 to .86 of the careless persons found, the more the larger their share; specificity .96 to .99 (Table 4, p. 3249). In data without careless persons .4% are flagged, unrelated to the factor score (r = .06, p. 3249).
  - No negatively worded items: .40 to .74 found, specificity .67 to .98 (Table 5, p. 3250). In data without careless persons 13% are flagged, mostly with scores above the mean (r = .51, p. 3251). The authors advise against it (p. 3254).
  - Real data: optimism (LOT-R), 6 items, N = 5928, 6.5% flagged. Without them the RMSEA of the one-factor model is .063 instead of .162 (Table 6, p. 3253), and the share of a random intercept in the common variance 6 instead of 20% (p. 3254).
  - Limits: the factor model has to be right; ordinal answers are treated as continuous (p. 3255). No comparison with person-fit statistics or other indices.
- **Key sections / equations / pages:** model pp. 3244–3245; Tables 1–2 p. 3246; Table 3 p. 3247; Tables 4–5 pp. 3249–3250; real data pp. 3251–3254; limits pp. 3254–3255. Link to the Mplus code and the data: p. 3246.

---

## G. Design and reporting of simulation studies

Folder: `sources/simulation_studies/`

### [x] Siepe et al. (2024) — Planning, preregistering and reporting simulation studies
- **File:** `sources/simulation_studies/siepe_2024_simulation_studies_template.pdf`
- **Citation:** Siepe, B. S., Bartoš, F., Morris, T. P., Boulesteix, A.-L., Heck, D. W., & Pawel, S. (2024). Simulation studies for methodological research in psychology: A standardized template for planning, preregistration, and reporting. *Psychological Methods.* Advance online publication. https://doi.org/10.1037/met0000695
- **Type & length:** Journal article (review of 100 simulation studies, template, worked example); 22 PDF pages (cover and pp. 1–21; printed page = PDF page − 1).
- **Used in:** all studies in `dev/simulations/`: checklist for the design and the README, Monte Carlo standard errors.
- **What to find here:**
  - Checklist ADEMP: aims, data-generating mechanism, estimands and other targets, methods, performance measures (Table 1, p. 3; pp. 3–6). Ways to combine conditions: all, some, one at a time (pp. 4–5).
  - Monte Carlo standard errors and number of repetitions for bias, (R)MSE, empirical SE, coverage, rejection rates and means (Table 3, p. 7). Rejection rate: √(p(1 − p)/n), so n = p(1 − p)/SE². They hold for independent repetitions (p. 6). Several persons or items per dataset, and methods compared on the same datasets, are not treated (our reading).
  - Number of repetitions: from the precision that is needed; for unknown values assume one, take the worst case (.50) or use a pilot (pp. 6–7). Example: 10,000 for a standard error of .005 at .50 (p. 13).
  - Failed fits: report how often, where and for which method. Leaving them out only for the method that failed can make it look better (p. 6).
  - Before the run: say which difference matters and what is acceptable (p. 7). Changes of the plan are possible if they are disclosed (p. 14).
  - Authors who evaluate their own method may choose conditions that favour it (p. 5). Report all conditions, not only the favourable ones (p. 7).
  - Seeds, also for parallel processes; `sessionInfo()`, operating system, code and intermediate results (p. 8).
  - Review of 100 studies: 8% gave a reason for the number of repetitions, 77% no Monte Carlo error, 19% reported convergence (p. 11), 64% had no available code (p. 12).
  - Template: https://github.com/bsiepe/ADEMP-PreReg (p. 12). The article does not print its questions.
- **Key sections / equations / pages:** ADEMP pp. 3–8; Table 3 p. 7; pitfalls Table 4, p. 11; example pp. 12–15; recommendations Table 5, p. 16.

---

## Optional / not yet downloaded

None of the works below has been read, except for abstracts. The first one has not been checked against a database.

- **Bollen, K. A. (1989).** *Structural Equations with Latent Variables.* Wiley. *(Classic reference for LISREL matrix algebra, residual definitions, and delta-method derivations.)*
- **Morris, T. P., White, I. R., & Crowther, M. J. (2019).** Using simulation studies to evaluate statistical methods. *Statistics in Medicine, 38*(11), 2074–2102. https://doi.org/10.1002/sim.8086 (open access). *(Origin of ADEMP and of the formulas in Siepe et al., 2024, who refer to it for more measures, p. 6. Only needed for a measure that Siepe et al. do not cover.)*

**On the fit of single items.** From the reference lists of the works in section D4 and from searches. None has been read; the
reasons rest on titles, abstracts and the citing works. References checked with Crossref on 2027-01-01 (that of Bradley, 1978,
as printed in Meyer, 2025); "free" means that OpenAlex or the journal has an open copy.

*Level of a test in a simulation:*

- **Bradley, J. V. (1978).** Robustness? *British Journal of Mathematical and Statistical Psychology, 31*(2), 144–152. https://doi.org/10.1111/j.2044-8317.1978.tb00581.x. *(Source of the limits .025 to .075 for the level at .05, which `dev/research_notes/item_fit.md` uses; so far known only from Monroe, 2021, p. 385, and Chalmers & Ng, 2017, p. 380.)*

*Distribution of the factor:*

- **Guastadisegni, L., Cagnone, S., Moustaki, I., & Vasdekis, V. (2025).** The generalized Hausman test for detecting non-normality in the latent variable distribution of the two-parameter IRT model. *British Journal of Mathematical and Statistical Psychology, 78*(3), 734–756. https://doi.org/10.1111/bmsp.12379. Free. *(A test of the factor that its authors find better than the earlier ones; a check next to `item_fit()`.)*
- **Zwinderman, A. H., & van den Wollenberg, A. L. (1990).** Robustness of marginal maximum likelihood estimation in the Rasch model. *Applied Psychological Measurement, 14*(1), 73–81. https://doi.org/10.1177/014662169001400107. Free. *(A skewed factor hardly harms the estimates but strongly harms tests of fit; cited for this by Sinharay & Monroe, 2025.)*
- **Foldnes, N., & Grønneberg, S. (2020).** Pernicious polychorics: The impact and detection of underlying non-normality. *Structural Equation Modeling, 27*(4), 525–543. https://doi.org/10.1080/10705511.2019.1673168. Free. *(Bootstrap test of the normality that polychoric correlations assume, which WLSMV needs.)*
- **Woods, C. M. (2006).** Ramsay-curve item response theory (RC-IRT) to detect and correct for nonnormal latent variables. *Psychological Methods, 11*(3), 253–270. https://doi.org/10.1037/1082-989X.11.3.253. *(Density of the latent variable estimated with the item parameters; needed if a statistic is to allow for a factor that is not normal.)*
- **Woods, C. M. (2007).** Empirical histograms in item response theory with ordinal data. *Educational and Psychological Measurement, 67*(1), 73–87. https://doi.org/10.1177/0013164406288163. *(The same with a histogram, ordinal items.)*
- **Woods, C. M., & Lin, N. (2009).** Item response theory with estimation of the latent density using Davidian curves. *Applied Psychological Measurement, 33*(2), 102–117. https://doi.org/10.1177/0146621608319512. *(The same with a smooth density.)*

*Statistics and references:*

- **Tijmstra, J., Bolsinova, M., Liaw, Y.-L., Rutkowski, L., & Rutkowski, D. (2020).** Sensitivity of the RMSD for detecting item-level misfit in low-performing countries. *Journal of Educational Measurement, 57*(4), 566–583. https://doi.org/10.1111/jedm.12263. *(RMSD if the latent variable lies far from the item.)*
- **Sinharay, S., Johnson, M. S., & Stern, H. S. (2006).** Posterior predictive assessment of item response theory models. *Applied Psychological Measurement, 30*(4), 298–321. https://doi.org/10.1177/0146621605285517.
- **Stute, W. (1997).** Nonparametric model checks for regression. *The Annals of Statistics, 25*(2), 613–641. https://doi.org/10.1214/aos/1031833666. Free. *(Theory behind the residual process of Stute et al., 1998.)*
- **Besag, J., & Clifford, P. (1991).** Sequential Monte Carlo p-values. *Biometrika, 78*(2), 301–304. https://doi.org/10.1093/biomet/78.2.301. *(Stopping the simulation early when an item clearly fits.)*

*Curved items, size and consequences, missing data:*

- **Bauer, D. J., Baldasaro, R. E., & Gottfredson, N. C. (2012).** Diagnostic procedures for detecting nonlinear relationships between latent variables. *Structural Equation Modeling, 19*(2), 157–177. https://doi.org/10.1080/10705511.2012.659612. *(Compares plots of factor scores with the mixture approach of Pek et al., 2009.)*
- **Crişan, D. R., Tendeiro, J. N., & Meijer, R. R. (2017).** Investigating the practical consequences of model misfit in unidimensional IRT models. *Applied Psychological Measurement, 41*(6), 439–455. https://doi.org/10.1177/0146621617695522. Free.
- **Köhler, C., & Hartig, J. (2017).** Practical significance of item misfit in educational assessments. *Applied Psychological Measurement, 41*(5), 388–400. https://doi.org/10.1177/0146621617692978. Free.
- **Liu, Y., & Sriutaisuk, S. (2020).** Evaluation of model fit in structural equation models with ordinal missing data: An examination of the D₂ method. *Structural Equation Modeling, 27*(4), 561–583. https://doi.org/10.1080/10705511.2019.1662307. *(Multiple imputation instead of pairwise WLSMV.)*

Candidates on person fit, with reasons and priorities: `dev/research_notes/person_fit.md`,
"Works not yet in `sources/`".

---

## Template for adding new sources

Copy this block into the matching thematic section and add a row to the Quick
lookup table above if it introduces a new topic:

```markdown
### [x] Author (Year) — Short title
- **Relevance:** core, context or not relevant: for which question of the topic, or why not.
- **File:** `sources/<folder>/<firstauthor>_<year>_<short_title>.pdf`
- **Citation:** Full bibliographic reference (include DOI/ISBN if available).
- **Type & length:** e.g., Journal article; N pages (pp. X–Y).
- **Used in:** Relevant `lavDiag` functions or `R/` files.
- **Breakdown:** link to the breakdown in `dev/research_notes/<topic>.md`.
```

If the topic has no document yet, use these lines instead of the last one:

```markdown
- **What to find here:**
  - Bullet summary of methods, derivations, or diagnostics covered.
- **Key sections / equations / pages:** e.g., Sec. 3 (Eqs. 4–7, pp. 12–15).
```
