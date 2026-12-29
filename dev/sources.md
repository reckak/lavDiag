# lavDiag reference sources

Map of methodological articles, textbooks, and technical documentation stored
locally in `sources/` (98 indexed PDFs). The `sources/` directory is listed in
`.gitignore` and `.Rbuildignore`, so copyrighted PDFs and large books stay out
of Git and out of built package tarballs, while this index stays tracked in the
repository.

## Conventions

- **File naming:** `<firstauthor>_<year>_<short_title>.pdf` in lowercase ASCII
  `snake_case` (no diacritics, no spaces, matching `^[a-z0-9_]+\.pdf$`; e.g.,
  `muthen_2002_latent_variable_categorical_outcomes.pdf`,
  `wood_2017_generalized_additive_models_2ed.pdf`).
- **Keeping the map in sync:** Whenever you add, replace, or remove a file in
  `sources/`, update its entry here with the exact filename, full verified
  citation, `lavDiag` mapping, and key sections, equations, or pages.
- **Usage in code/docs:** Cite exact equations or section numbers when adding
  statistical formulas, defaults, or diagnostic criteria in `R/` and
  `dev/architecture.md`.

## Quick lookup by lavDiag topic

| Topic / `lavDiag` functions | Primary sources |
|---|---|
| `lavaan` architecture, syntax, LISREL all-y matrices (`lambda`, `theta`, `psi`, `beta`), `lavInspect()`, `lavPredict()`, `lavResiduals()` | Rosseel (2012), Kline (2023) |
| Incomplete data (FIML, two-stage, MI) & robust SE/test options in `lavaan` (`MLM`, `MLR`, observed vs. expected information, sandwich SEs, FIML-C/TS RMSEA & CFI, MI-pooled ordinal SRMR/RMSEA) | Savalei & Rosseel (2022), Zhang & Savalei (2023), Shi et al. (2024), Estabrook & Neale (2013) |
| Ordinal & mixed CFA parameterization (`delta` vs. `theta`, scale factors $\Delta$, thresholds $\tau$, $\theta_{jj}$), WLSMV/WLS, multi-group invariance: `ordinal_helpers.R`, `augment()`, `prepare()`, `model_info()` | Muthén & Asparouhov (2002), Muthén (1984), Millsap & Yun-Tein (2004), Muthén (1998–2004, App. 1–2, 4), Kline (2023, Ch. 18 & 22) |
| CFA–IRT equivalence (2PL / GRM conversions, scaling constant $D = 1.702$, limited- vs. full-information estimation) | Kamata & Bauer (2008), Forero & Maydeu-Olivares (2009), Muthén & Asparouhov (2002) |
| Factor scores (ML/Bartlett, Regression, MAP/EBM, posterior $p(\eta_i \mid y_i)$, SE caveats, missing data, indeterminacy): `factor_scores()`, `plausible_values()` | Muthén (1998–2004, App. 11), Estabrook & Neale (2013), Grice (2001), Skrondal & Laake (2001) |
| Correlation-/moment-preserving factor scores (`factor_scores(transform = TRUE)`) | ten Berge et al. (1999), Grice (2001) |
| Regression with estimated factor scores (attenuation, consistency, nonlinear/GLM caution): `item_data()` | Skrondal & Laake (2001), Estabrook & Neale (2013) |
| Empirical GAM curves (`mgcv::gam`, thin-plate splines, basis dimension `k`, `edf`, REML/LAML, link-scale SEs & Bayesian CIs): `item_data()`, `item_plot()` | Wood (2017, 2nd ed.), Wood (2006, 1st ed.), Wood, Pya & Säfken (2016) |
| Extended GAM families (`ocat`, `betar`) & bounded-scale squeezing transformation `.sv01()`: `item_data()`, `item_data_helpers.R` | Wood, Pya & Säfken (2016), Wood (2017, Ch. 6–7), Smithson & Verkuilen (2006) |
| Nonparametric vs. parametric item curves, latent-scale alignment, curve distance metrics (`rmse`, `mae`, `r2`): `item_data()`, `item_plot()`, `prepare()` | Ramsay (1991), Douglas & Cohen (2001) |
| Complete/quasicomplete separation & non-finite ML estimates: `.gam_separation()`, `.fs_correct_extremes()` | Albert & Anderson (1984) |
| Residual covariances/correlations (`cor.bentler`, `cor`, `cov`), SRMR/CRMR (close- & exact-fit tests), local vs. global fit workflow: `resid_cor()`, `resid_corrplot()`, `resid_qq()`, `hopper_plot()` | Maydeu-Olivares (2017), Maydeu-Olivares & Shi (2017), Pavlov et al. (2020), Shi et al. (2024), Fife et al. (2023, `flexplavaan`), Kline (2023, Ch. 9, 10, 14, 17, 18, 23), Kline (2024), Thoemmes et al. (2018), Muthén (1998–2004, App. 5) |
| Asymptotic SEs of residuals & summary indices; ADF / non-normal inference ($\Gamma_{\text{ADF}}$, sandwich SEs, kurtosis corrections) | Ogasawara (2001), Browne (1984), Maydeu-Olivares (2017), Maydeu-Olivares & Shi (2017), Savalei & Rosseel (2022) |
| Power-informed misspecification detection (MI + EPC) & local item dependence (LID: $X^2$, $G^2$, $Q_3$) | Saris, Satorra & van der Veld (2009, `modification_indices()`, `modification_plot()`), Chen & Thissen (1997), Yen (1984), Liu & Maydeu-Olivares (2013), Maydeu-Olivares & Liu (2015) |
| Null reference for the largest or ordered residual correlations: `resid_reference()`, `hopper_plot()` | Christensen et al. (2017), Guo & Tang (2021), Chen et al. (2013), Hills (1969), Debelak & Koller (2020), Byukusenge (2022, Sec. 3.5), Byukusenge et al. (2022), Ludlow (1986), Levy et al. (2009, per pair, Bayesian), Spector et al. (2024, estimated residuals are dependent) |
| Practical size of local misfit (.10 and .15 reference values, limits of fixed cut-offs): `hopper_plot(cutoff = )`, `resid_cor()` | Shi et al. (2018), Kline (2024), McNeish (2025), McNeish & Wolf (2023), Nason & DeMars (2025), Meyer (2025) |
| Simulated reference without refitting, cumulative and generalized residuals: `resid_reference()`, `item_plot()` | Sánchez et al. (2009), Lin et al. (2002), Holst (2015), Haberman & Sinharay (2013), Sung et al. (2025) |
| Rank-by-rank simulated reference for ordered statistics (parallel analysis): `resid_reference()`, `hopper_plot()` | Horn (1965), Buja & Eyuboglu (1992) |
| Person-level residuals of observed variables and latent disturbances: `augment()` | Bollen & Arminger (1991), Sánchez et al. (2009), Ferrando (2010, item residuals of one person) |
| Person fit, residual-based Mahalanobis distance (definition, chi-square reference, plot against the distance of the factor scores, ordinal items as in `lavPredict(mdist = TRUE)`): planned person-fit function | Yuan & Hayashi (2010), Mansolf & Reise (2018), Yuan, Fung & Reise (2004), Ferrando (2010), Ferrando et al. (2016) |
| Person fit, standardized log-likelihood $l_z$ and its corrections for estimated scores, several factors | Snijders (2001), Sinharay (2016a), Gorney (2024), Hong, Lin & Cheng (2021), Drasgow et al. (1991), Conijn et al. (2014), Reise & Widaman (1999) |
| Person fit, simulated or posterior predictive reference, level by trait value | Sinharay (2016b), Glas & Meijer (2003), Hong, Monroe & Falk (2020), Tendeiro et al. (2016, `PerFit`) |
| Person fit in practice (contaminated estimates, careless responding, influence, what to do with flagged persons) | Meijer & Sijtsma (2001), Meijer & Tendeiro (2012), Braeken & van Laar (2026), Niessen et al. (2016), Pek & MacCallum (2011) |
| Local misfit beyond global fit, causes of local dependence: `resid_cor()`, `hopper_plot()` | Kyriazos & Poga (2026), Black (2026), Thoemmes et al. (2018) |
| Maximum-type tests, multiplier bootstrap, multiplicity control: `resid_reference()`, `hopper_plot()` | Guo & Tang (2021), Maydeu-Olivares & Liu (2015, pairwise z with Bonferroni/BH), Hothorn et al. (2008), Chernozhukov et al. (2013), Fan et al. (2018), Heiny et al. (2021), Leung & Drton (2018), Smith & Cribbie (2013) |
| Visual LVM diagnostics (`hopper_plot()` origin, trail plots, disturbance-dependence, measurement & crosshair plots): `hopper_plot()`, `modification_plot()`, `item_plot()`, `plausible_values()` | Fife et al. (2023, `flexplavaan`), Buja et al. (2009, inference from plots) |
| Simultaneous Q–Q confidence bands, global envelope tests (`rank`, `erl`, `cont`, `area`, `qdir`, `st`), combined & composite-hypothesis envelopes: `resid_qq()`, `item_plot()` | Myllymäki & Mrkvička (2024, `GET`), Myllymäki et al. (2017), Aldor-Noiman et al. (2013), Warton (2023), Weine et al. (2023, `qqconf`), Buja & Rolke (n.d.), Atkinson (1981, min-max envelope), Moral et al. (2017, pointwise, `hnp`) |
| Bootstrap hypothesis testing guidelines ($H_0$-consistent resampling, pivotal/Studentized statistics) | Hall & Wilson (1991) |

---

## A. SEM foundations, `lavaan`, and ordinal/mixed measurement models

### [x] Rosseel (2012) — `lavaan` R package for SEM
- **File:** `sources/rosseel_2012_lavaan_r_package_sem.pdf`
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
- **File:** `sources/muthen_2002_latent_variable_categorical_outcomes.pdf`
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
- **File:** `sources/muthen_1984_general_sem_categorical_continuous.pdf`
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
- **File:** `sources/muthen_2004_mplus_technical_appendices.pdf`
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
- **File:** `sources/millsap_2004_factorial_invariance_ordered_categorical.pdf`
- **Citation:** Millsap, R. E., & Yun-Tein, J. (2004). Assessing factorial invariance in ordered-categorical measures. *Multivariate Behavioral Research*, 39(3), 479–515. https://doi.org/10.1207/S15327906MBR3903_4
- **Type & length:** Journal article; 38 PDF pages (cover + pp. 479–515).
- **Used in:** `model_info()`, `ordinal_helpers.R`, `augment()` (`.augment_ordinal()`), `prepare()` (`.prepare_ordinal()`), `plausible_values()`, `parameter_estimates()`.
- **What to find here:**
  - Formal definition of factorial invariance for ordered-categorical items through conditional response probabilities $P_k(X_{ijk} = x \mid \xi_{ik})$, covering thresholds, intercepts, loadings, and unique variances while allowing $(\kappa_k, \Phi_k)$ to differ across groups.
  - Minimal sufficient identification proofs across four cases (polytomous vs. dichotomous $\times$ congeneric vs. non-congeneric) under both $\text{diag}(\Sigma_k^*) = I$ (delta-style) and theta ($\Theta_k = I$ in reference group) parameterizations.
  - Detailed comparison of LISREL 8.52 vs. Mplus 2.12 baseline *df* and simulation results ($n_k = 5000$), showing how Mplus separates threshold, loading, and unique-variance non-invariance.
- **Key sections / equations / pages:** Model & invariance (Eqs. 1–11, pp. 480–484); Model identification (pp. 484–487); LISREL vs. Mplus, Delta vs. Theta (Eqs. 12–14, Table 1, pp. 487–491); Illustrations & Discussion (Tables 2–7, pp. 492–499); Appendix A (identification proofs, Eqs. A1–A31, pp. 502–513); Appendix B (simulation design, Eqs. B1–B3, pp. 513–515).

### [x] Kamata & Bauer (2008) — Relation between factor analytic and IRT models
- **File:** `sources/kamata_2008_relation_factor_analytic_irt_models.pdf`
- **Citation:** Kamata, A., & Bauer, D. J. (2008). A Note on the Relation Between Factor Analytic and Item Response Theory Models. *Structural Equation Modeling: A Multidisciplinary Journal*, 15(1), 136–153. https://doi.org/10.1080/10705510701758406
- **Type & length:** Journal article (Teacher's Corner); 19 PDF pages (cover + pp. 136–153).
- **Used in:** `ordinal_helpers.R`, `augment()`, `prepare()`, `item_data()`, `item_plot()` (bridging `delta`/`theta` CFA and IRT metrics).
- **What to find here:**
  - $2 \times 2$ taxonomy of binary FA parameterizations crossing latent-response scaling (marginal / delta vs. conditional / theta) with factor scaling (reference indicator vs. standardized factor).
  - Exact general conversion formulas from any binary FA parameterization (including estimated $E(\xi), V(\xi)$) to 2PL IRT slope $\alpha_i$ and intercept $\beta_i$ (noting extension to ordinal FA / GRM in footnote 3).
  - Empirical verification on LSAT6 ($N = 1,000$, 5 items) against BILOG-MG, illustrating how tests on untransformed parameters depend on scaling constraints.
- **Key sections / equations / pages:** Binary FA parameterizations (Eq. 1a–1b, Table 1, Fig. 1, pp. 137–140); Relation to 2PL IRT (pp. 140–141); Transformation formulas (Eqs. 2–3, Table 2, footnote 3, pp. 141–144); LSAT6 example (Tables 3–5, pp. 143–147); Appendix SAS `NLMIXED` code (pp. 149–153).

### [x] Forero & Maydeu-Olivares (2009) — Limited vs. full information GRM estimation
- **File:** `sources/forero_2009_limited_vs_full_info_irt_graded_response.pdf`
- **Citation:** Forero, C. G., & Maydeu-Olivares, A. (2009). Estimation of IRT Graded Response Models: Limited Versus Full Information Methods. *Psychological Methods*, 14(3), 275–299. https://doi.org/10.1037/a0015825
- **Type & length:** Journal article; 25 pages (pp. 275–299).
- **Used in:** `ordinal_helpers.R`, `augment()`, `prepare()`, `item_data()`, `resid_cor()` (categorical CFA/WLSMV vs. IRT GRM trade-offs).
- **What to find here:**
  - Exact bidirectional conversions between Samejima's normal-ogive GRM (with logistic scaling $D = 1.702$) and CIFA under both unstandardized/`theta` and standardized/`delta` parameterizations.
  - 324-condition Monte Carlo comparison (1,000 replications each) of EM-FIML vs. 3-stage limited-information CIFA–ULS: comparable accuracy in most conditions, CIFA–ULS vastly faster for multidimensional models (7 s vs. 167 s mean in 3D), FIML preferred in harsh settings ($N = 200$, 3 binary items/factor, low loadings, high skewness).
  - Shows why standardized parameterization simplifies optimization and reduces improper solutions vs. unstandardized correlation constraints.
- **Key sections / equations / pages:** Normal GRM & CIFA formulation (Eqs. 1–9, pp. 277–278); FIML vs. CIFA estimation (Eq. 10, footnote 6, pp. 278–280); Simulation design (footnote 13 `delta`/`theta`, pp. 282–284); Results & method guidance (Tables 2–9, Fig. 2, pp. 284–293); Appendix technical details & conversions (Eqs. A.1–A.19, pp. 297–299).

### [x] Kline (2023) — *Principles and Practice of Structural Equation Modeling* (5th ed.)
- **File:** `sources/kline_2023_principles_practice_sem_5ed.pdf`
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

### [x] Savalei & Rosseel (2022) — Incomplete-data SEs and test statistics in `lavaan`
- **File:** `sources/savalei_2022_computational_options_incomplete_data_sem.pdf`
- **Citation:** Savalei, V., & Rosseel, Y. (2022). Computational Options for Standard Errors and Test Statistics with Incomplete Normal and Nonnormal Data in SEM. *Structural Equation Modeling: A Multidisciplinary Journal*, 29(2), 163–181. https://doi.org/10.1080/10705511.2021.1877548 *(Published online October 8, 2021.)*
- **Type & length:** Journal article; 20 PDF pages (cover + pp. 163–181).
- **Used in:** `parameter_estimates()`, `augment()`, `model_info()`, `resid_cor()` / `resid_qq()` (`vcov(fit)` and `lavaan` `se`, `test`, `information`, `h1.information`, `missing = "ML"`, `"MLM"`, `"MLR"` options).
- **What to find here:**
  - Casewise and pattern-grouped FIML derivatives, observed vs. expected information matrices ($A_\beta, A_\theta, W_j$), and outer-product score matrices ($B_\beta, B_\theta$) under MCAR/MAR and normality/nonnormality.
  - Catalog of consistent asymptotic parameter covariance estimators under $H_0$ true vs. false (Table 3), showing only the Huber–White sandwich $\hat{A}_\theta^{-1}\hat{B}_\theta\hat{A}_\theta^{-1}$ stays consistent under misspecification.
  - Scaling correction variants ($c_0, a_0$) for mean-corrected ($T_M$) and mean-and-variance-adjusted ($T_{MV}$) chi-square tests, mapping all `lavaan` 0.6–8 options (Tables 4–10) and `lavInspect()` code for custom combinations.
- **Key sections / equations / pages:** Log-likelihood derivatives & information matrices (Eqs. 1–28, Table 1, pp. 164–167); SEs & `lavaan` options (Eqs. 29–34, Tables 2–5, pp. 167–170); Test-statistic scaling corrections & `"MLM"`/`"MLR"` defaults (Eqs. 35–40, Tables 6–10, pp. 171–174); Appendix Parts A–D (pp. 179–181).

---

## B. Factor scores and regression with factor scores

### [x] Skrondal & Laake (2001) — Regression among factor scores
- **File:** `sources/skrondal_2001_regression_among_factor_scores.pdf`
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
- **File:** `sources/grice_2001_computing_evaluating_factor_scores.pdf`
- **Citation:** Grice, J. W. (2001). Computing and evaluating factor scores. *Psychological Methods*, 6(4), 430–450. https://doi.org/10.1037//1082-989X.6.4.430
- **Type & length:** Journal article; 21 pages (pp. 430–450).
- **Used in:** `factor_scores()` (method trade-offs, indeterminacy, `transform = TRUE`), `item_data()`.
- **What to find here:**
  - Mathematics of factor score indeterminacy ($\rho, \rho^2, 2\rho^2 - 1$ minimum correlation between competing score sets).
  - Side-by-side comparison of refined methods (Thurstone regression, Anderson–Rubin, McDonald/ten Berge correlation-preserving, Bartlett, Harman) and coarse unit-weighted sum scores on *validity*, *univocality*, and *correlational accuracy*.
  - Practical SAS IML evaluation examples on WISC-III ($N = 215$) and guidance on constructing coarse scores from factor score weights rather than structure coefficients.
- **Key sections / equations / pages:** Indeterminacy (Eqs. 1–3, pp. 432–433); Factor score approximations (Eqs. 4–11, pp. 433–435); Evaluation criteria & examples (Tables 1–2, Fig. 1, Eqs. 12–14, pp. 435–441); Discussion & **Table 3** (properties comparison of refined methods, p. 443); Appendices A–E (pp. 446–450).

### [x] ten Berge, Krijnen, Wansbeek & Shapiro (1999) — Correlation-preserving factor scores
- **File:** `sources/ten_berge_1999_correlation_preserving_factor_scores.pdf`
- **Citation:** ten Berge, J. M. F., Krijnen, W. P., Wansbeek, T., & Shapiro, A. (1999). Some new results on correlation-preserving factor scores prediction methods. *Linear Algebra and its Applications*, 289, 311–318. *(PII `S0024-3795(97)10007-6`.)*
- **Type & length:** Journal article; 8 pages (pp. 311–318).
- **Used in:** `factor_scores(transform = TRUE)` (theoretical background for moment-/covariance-preserving linear transformations).
- **What to find here:**
  - General characterization of linear correlation-preserving (LCP) predictors satisfying $A'\Sigma A = \Phi$, comparing Anderson–Rubin–McDonald, Green (trace MSE), and Krijnen–Wansbeek–ten Berge (determinant MSE).
  - Closed-form determinant-minimizing LCP solution $C_d = \Sigma^{-1/2} L (L'\Sigma^{-1} L)^{-1/2}$ where $L = \Lambda\Phi^{1/2}$ (removing the need for iteration and handling singular $\Psi$).
  - Proofs showing equivalence with McDonald (when $\Psi$ is nonsingular) and Green (when $\Phi$ commutes with $\Lambda'\Sigma^{-1}\Lambda$, e.g., orthogonal factors), plus Löwner-ordering MSE comparison against Bartlett scores.
- **Key sections / equations / pages:** Sec. 2 (three LCP methods, Eqs. 3–7, p. 313); Sec. 3 (closed-form $C_d$, Lemma 1, Theorem 1, Eqs. 8–17, pp. 314–316); Sec. 4 (equivalences, Theorems 2–3, Corollary 1, Eqs. 18–21, pp. 316–317); Sec. 5 (comparison with Bartlett, pp. 317–318).

### [x] Estabrook & Neale (2013) — Factor score estimation with missing data
- **File:** `sources/estabrook_2013_factor_score_estimation_missing_data.pdf`
- **Citation:** Estabrook, R., & Neale, M. (2013). A Comparison of Factor Score Estimation Methods in the Presence of Missing Data: Reliability and an Application to Nicotine Dependence. *Multivariate Behavioral Research*, 48, 1–27. https://doi.org/10.1080/00273171.2012.730072
- **Type & length:** Journal article; 27 pages (pp. 1–27).
- **Used in:** `factor_scores()` (missing data behavior, ML/EBM/EAP vs. Bartlett, `se = TRUE` caveat), `item_data()`.
- **What to find here:**
  - Compares rescaled sum scores, subsetted Bartlett scores, unweighted row-FIML, and full ML (posterior-weighted FIML with multivariate normal factor prior) under complete data, MCAR, and MAR missingness.
  - Shows full ML achieves significantly higher reliability under missing data; explains differences via implicit imputation (Bartlett imputes population mean 0, sum scores impute person mean, full ML avoids imputation).
  - Predicts reliability from Guttman's communality ($R^2 = 0.996$ complete data) and $\text{Communality}^{1/(1 - P(\text{Miss}))}$ under missingness; warns that two-stage factor score SEs ignore parameter estimation uncertainty and overstate precision.
- **Key sections / equations / pages:** Scoring methods (Eqs. 1–5, pp. 2–4); Expected posterior ML (Eqs. 6–10, pp. 4–6); Simulation & reliability prediction (Tables 2–4, Eqs. 18–20, pp. 10–16); Empirical nicotine-dependence example (Table 5, p. 17); Discussion (implicit imputation & two-stage SE caveat, pp. 17–21); Appendices A–B (pp. 22–27).

---

## C. GAMs, nonparametric item curves, and separation

### [x] Wood (2017) — *Generalized Additive Models: An Introduction with R* (2nd ed.)
- **File:** `sources/wood_2017_generalized_additive_models_2ed.pdf`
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
- **File:** `sources/wood_2006_generalized_additive_models_1ed.pdf`
- **Citation:** Wood, S. N. (2006). *Generalized Additive Models: An Introduction with R* (1st ed.). Texts in Statistical Science. Boca Raton, FL: Chapman & Hall/CRC. ISBN 978-1-4200-1040-4 (eBook); 1-58488-474-6 / 978-1-58488-474-3 (print).
- **Type & length:** Textbook; 404 PDF pages (front matter pp. i–xvii, text & bibliography pp. 1–383; Index listed in TOC p. 385 is omitted in PDF).
- **Used in:** Historical/supplementary `mgcv` reference alongside Wood (2017) (`item_data()`, `item_data_helpers.R`).
- **What to find here:**
  - Original presentation of penalized regression splines, thin plate regression splines, P-IRLS, GCV/UBRE/OCV smoothness selection (performance vs. outer iteration), and REML introduced in Ch. 6 (mixed models/GAMMs).
  - Bayesian posterior covariance and credible interval coverage simulations (useful for comparing changes introduced in the 2nd edition).
- **Key chapters / sections / pages:** Ch. 3 *Introducing GAMs* (p. 121); Ch. 4 *Some GAM Theory* (p. 145: TPRS Sec. 4.1.5 pp. 154–160, choosing `k` Sec. 4.1.7 p. 161, `edf` Sec. 4.4 p. 170, GCV/UBRE Sec. 4.5–4.7 pp. 172–189, Bayesian posterior & CI coverage Sec. 4.8–4.9 pp. 189–202); Ch. 5 *GAMs in Practice: mgcv* (p. 221: `predict.gam` & `lpmatrix` Sec. 5.2.6–5.2.7 pp. 243–246); Ch. 6 *Mixed Models and GAMMs* (REML Sec. 6.2.5 p. 298, GAMMs Sec. 6.6 pp. 316–318).

### [x] Wood, Pya & Säfken (2016) — Extended GAM families (`ocat`, `betar`, LAML)
- **File:** `sources/wood_2016_smoothing_parameter_general_smooth_models.pdf`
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
- **File:** `sources/smithson_2006_beta_regression_lemon_squeezer.pdf`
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
- **File:** `sources/ramsay_1991_kernel_smoothing_nonparametric_icc.pdf`
- **Citation:** Ramsay, J. O. (1991). Kernel Smoothing Approaches to Nonparametric Item Characteristic Curve Estimation. *Psychometrika*, 56(4), 611–630.
- **Type & length:** Journal article; 20 pages (pp. 611–630).
- **Used in:** Conceptual foundation for `item_data()` and `item_plot()`.
- **What to find here:**
  - Noniterative RESS procedure (Rank, Enumerate, Sort, Smooth) using Nadaraya-Watson kernel smoothing for nonparametric item/option characteristic curves (ICCs/OCCs).
  - Non-identifiability of the latent metric under strictly monotonic transformations, analytical pointwise confidence limits, and additive smooth formulation for multidimensional traits ($\eta[P(\theta)] = \sum_s f_s(\theta_s)$).
  - Equating parametric and nonparametric curves on a common continuum (expected total score) for visual misfit inspection.
- **Key sections / equations / pages:** Parametric limitations (Eqs. 1–4, pp. 612–613); Identifiability (Eqs. 6–8, pp. 614–615); RESS & kernel smoothing (Eqs. 9–14, pp. 615–618); Pointwise confidence limits (Eqs. 15–16, p. 619); GRE equating (Eq. 18, Fig. 6, pp. 624–627); Multidimensional additive ICCs (pp. 626–627).

### [x] Douglas & Cohen (2001) — Nonparametric IRFs for parametric model fit
- **File:** `sources/douglas_2001_nonparametric_irf_parametric_fit.pdf`
- **Citation:** Douglas, J., & Cohen, A. (2001). Nonparametric Item Response Function Estimation for Assessing Parametric Model Fit. *Applied Psychological Measurement*, 25(3), 234–243.
- **Type & length:** Journal article; 10 pages (pp. 234–243).
- **Used in:** Conceptual foundation for `item_data()`, `item_plot()`, `prepare()` grids, and agreement metrics (`rmse`, `mae`, `r2`).
- **What to find here:**
  - Comparing kernel-smoothed nonparametric IRFs against the closest approximating parametric IRF on the exact same latent distribution $F$.
  - Root Integrated Squared Error ($\text{RISE}$) discretized over a finite $\theta$ grid (analogous to `lavDiag`'s curve discrepancy metrics).
  - 3-step parametric bootstrap for item-level $p$-values and diagnostic examples showing nonmonotonicity, asymptote failures, and small-sample bandwidth trade-offs.
- **Key sections / equations / pages:** Nonparametric IRF (Eq. 1, pp. 235–236); Graphical inspection & RISE (Eq. 2, p. 237); Bootstrap significance procedure (pp. 237–238); Simulated & real-data examples (Eqs. 3–4, Figs. 1–2, pp. 238–242).

### [x] Albert & Anderson (1984) — Separation and existence of MLEs
- **File:** `sources/albert_1984_existence_mle_logistic_regression.pdf`
- **Citation:** Albert, A., & Anderson, J. A. (1984). On the existence of maximum likelihood estimates in logistic regression models. *Biometrika*, 71(1), 1–10. Stable URL: https://www.jstor.org/stable/2336390
- **Type & length:** Journal article; 11 PDF pages (JSTOR cover + pp. 1–10).
- **Used in:** `.gam_separation()` and `.gam_fit_warning()` (`R/item_data_helpers.R`); `.fs_correct_extremes()` (`R/factor_scores_helpers.R`, `factor_scores()`).
- **What to find here:**
  - Exhaustive classification of binary and multinomial logistic regression data into *complete separation*, *quasicomplete separation*, and *overlap*.
  - Proofs that finite MLEs do not exist under complete (Theorem 1) or quasicomplete (Theorem 2) separation, and exist uniquely under overlap (Theorem 3).
  - Empirical detection rules (checking maximum predicted probability approaching 1 and diverging dispersion matrix elements) and note on extension to binary probit / concave link models.
- **Key sections / equations / pages:** Complete separation (Sec. 3.2, Theorem 1, Eq. 4, pp. 3–4); Quasicomplete separation (Sec. 3.3, Lemma 1, Theorem 2, Eqs. 6–14, pp. 4–6); Overlap (Sec. 3.4, Theorem 3, Eq. 15, p. 7); Separation detection (Sec. 4, Eqs. 16–18, pp. 7–8); Probit/generalization discussion (Sec. 5, pp. 9–10).

---

## D. Residual diagnostics, asymptotic SEs, ADF, and local dependence

### [x] Maydeu-Olivares (2017) — Assessing the size of model misfit in SEM
- **File:** `sources/maydeu_olivares_2017_assessing_size_model_misfit_sem.pdf`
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
- **File:** `sources/maydeu_olivares_2017_effect_sizes_model_misfit_residuals.pdf`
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
- **File:** `sources/ogasawara_2001_se_fit_indices_residuals_sem.pdf`
- **Citation:** Ogasawara, H. (2001). Standard errors of fit indices using residuals in structural equation modeling. *Psychometrika*, 66(3), 421–436.
- **Type & length:** Journal article; 16 pages (pp. 421–436).
- **Used in:** `resid_cor()` (`cor.bentler`, `cor`, `cov`), `resid_qq()` (foundational SE derivation cited by Maydeu-Olivares 2017 & Maydeu-Olivares & Shi 2017).
- **What to find here:**
  - Implicit-differentiation derivation of $\mathrm{acov}(\mathbf{u})$ for raw covariance residuals under normal-theory ML, explaining why LISREL5's normalized residuals overestimate SEs (ignoring $\mathrm{cov}(s_{ij}, \hat{\sigma}_{ij})$).
  - Exact delta-method asymptotic covariances/SEs for Bentler's standardized residuals ($b_{ij}$), correlation residuals ($v_{ij}$), RMR, SRMR, CRMR, and structured-means residuals ($m_j$, RMMR, SRMMR, $\mathrm{acov}(m_i, u_{jk})$).
  - Slight-misspecification extension $E(u_{ij}) = O(1/\sqrt{N})$ and GLS/LS/ADF discussion.
- **Key sections / equations / pages:** RMR/SRMR/correlation/LISREL5 residuals (Eqs. 1–4, pp. 421–423); Covariance residuals $\mathrm{acov}(\mathbf{u})$ (Eqs. 5–11, pp. 423–424); Standardized residuals $\mathrm{acov}(b_{ij}, b_{kl})$ & SRMR (Eqs. 12–14, pp. 424–425); Correlation residuals & CRMR (Eqs. 15–22, p. 425); Mean residuals (Eqs. 23–32, pp. 426–427); Simulations (Tables 1–6, pp. 427–432); GLS/LS/ADF & Appendix (Eqs. 34–39, A1–A5, pp. 432–435).

### [x] Browne (1984) — Asymptotically distribution-free methods
- **File:** `sources/browne_1984_adf_covariance_structures.pdf`
- **Citation:** Browne, M. W. (1984). Asymptotically distribution-free methods for the analysis of covariance structures. *British Journal of Mathematical and Statistical Psychology*, 37, 62–83.
- **Type & length:** Journal article; 22 pages (pp. 62–83).
- **Used in:** Theoretical foundation for `lavaan` WLS/ADF/robust inference and ADF residual covariance matrix $\Gamma_{\text{ADF}}$ in `resid_cor()` / `resid_qq()`.
- **What to find here:**
  - General asymptotic theory under finite fourth-order moments for GLS quadratic-form estimators and MWL, including sandwich covariance matrices under misspecified weight matrices and BGLS efficiency.
  - Residual-based ADF quadratic-form test statistic $c(\hat{\gamma}, S, \hat{\Upsilon})$ valid for any consistent, differentiable estimator (MWL, OLS, etc.).
  - Biased and unbiased ($k$-statistic) sample estimators of $\bar{\Upsilon}$ (fourth-order central moments) and simpler elliptical-distribution kurtosis corrections using rescaled Mardia kurtosis $\hat{\eta}$.
- **Key sections / equations / pages:** General theory, sandwich $\mathrm{L\,cov}$, residual-based test $c(\hat{\gamma}, S, \hat{\Upsilon})$ (Sec. 2, Eqs. 2.1–2.21b, Props. 1–4, pp. 63–71); ADF estimators of $\bar{\Upsilon}$ & Gauss-Newton algorithm (Sec. 3, Eqs. 3.1–3.13, pp. 71–73); Elliptical kurtosis corrections (Sec. 4, Eqs. 4.1–4.17, Prop. 5, pp. 73–77); Simulation (Sec. 5–6, Tables 1–4, pp. 77–82).

### [x] Saris, Satorra & van der Veld (2009) — Power-informed misspecification detection
- **File:** `sources/saris_2009_testing_sem_detection_misspecifications.pdf`
- **Citation:** Saris, W. E., Satorra, A., & van der Veld, W. M. (2009). Testing Structural Equation Models or Detection of Misspecifications? *Structural Equation Modeling*, 16(4), 561–582. https://doi.org/10.1080/10705510903203433
- **Type & length:** Journal article; 23 PDF pages (cover + pp. 561–582).
- **Used in:** `modification_indices()` (standard error and limits of the EPC, Eqs. 6–8; power, Eqs. 9–11; `decision`, Table 6; defaults of `delta` and `high_power`, pp. 571, 575 and 580); `modification_plot()` (index, interval of the EPC and `delta`); help pages of `resid_reference()`, `resid_qq()` and `hopper_plot()` (what a significant or non-significant result means).
- **What to find here:**
  - Demonstrates why global $\chi^2$ and fit indices (RMSEA, CFI, AGFI, SRMR) vary strongly with incidental parameters unrelated to misspecification size.
  - Derives EPC standard error $\sigma = \text{EPC}/\sqrt{\text{MI}}$, 95% CI, and noncentrality parameter / test power for a minimum substantively relevant misspecification $\delta$ (suggesting $\delta = 0.1$ for structural/error covariances, $\delta = 0.4$ for loadings, power cutoff $0.75$).
  - $2 \times 2$ decision matrix (MI significance $\times$ MI power) classifying parameters as misspecification, no misspecification, inspect EPC, or inconclusive.
- **Key sections / equations / pages:** Global fit critique (Eqs. 1–5b, Tables 1–3, pp. 562–569); EPC SE & power (Eqs. 6–11, Tables 4–5, pp. 570–573); Decision matrix (Table 6, pp. 572–575); School career illustration (Tables 8–9, pp. 575–579); Appendices A–B (p. 582).

### [x] Chen & Thissen (1997) — Local dependence indexes for item pairs in IRT
- **File:** `sources/chen_1997_local_dependence_indexes_irt.pdf`
- **Citation:** Chen, W.-H., & Thissen, D. (1997). Local Dependence Indexes for Item Pairs Using Item Response Theory. *Journal of Educational and Behavioral Statistics*, 22(3), 265–289.
- **Type & length:** Journal article; 25 pages (pp. 265–289).
- **Used in:** Local item dependence (LID) diagnostics and comparison with pairwise residual correlations (`resid_cor()`, `resid_corrplot()`, `hopper_plot()`).
- **What to find here:**
  - Four pairwise LD indexes from observed vs. expected $2 \times 2$ item-pair tables ($X^2$, $G^2$, $\phi_{\text{diff}}$, $\tau_{\text{diff}}$) plus signed $X^2$/$G^2$, compared against Yen's residual correlation $Q_3$ under underlying LD (ULD, multidimensionality) and surface LD (SLD, response copying).
  - Shows $X^2$/$G^2$ behave close to $\chi^2(1)$ under local independence; shows Fisher-$z$ normal approximation for $Q_3$ is poor and $|Q_3| > 0.2$ is conservative/low-power for long tests, while with empirical null cutpoints $Q_3$ outperforms $G^2$ for ULD.
- **Key sections / equations / pages:** Yen's $Q_3$ (Eqs. 3–4, p. 267); LD indexes (Eqs. 5–12, Table 2, pp. 267–271); ULD & SLD models (Eqs. 13–14, pp. 271–273); Type I error & power simulations (Tables 5–16, Figs. 1–3, pp. 273–287).

### [x] Pavlov, Maydeu-Olivares & Shi (2020) — SRMR for exact fit in SEM
- **File:** `sources/pavlov_2020_srmr_exact_fit_sem.pdf`
- **Citation:** Pavlov, G., Maydeu-Olivares, A., & Shi, D. (2020). Using the Standardized Root Mean Squared Residual (SRMR) to Assess Exact Fit in Structural Equation Models. *Educational and Psychological Measurement* [final author version]. https://doi.org/10.1177/0013164420926231 *(Pre-typeset manuscript; volume/issue/journal pages not printed in PDF.)*
- **Type & length:** Journal article (final author version); 36 PDF pages (cover + abstract + MS pp. 1–34).
- **Used in:** `resid_cor()`, `resid_corrplot()`, `resid_qq()`, `hopper_plot()` (standardized residual covariance definitions across software, SRMR bias and exact-fit limitations).
- **What to find here:**
  - Contrasts LISREL/EQS sample SRMR ($t = p(p+1)/2$) with Mplus default `SRMSR*` (dividing by $t + p$ and standardizing by model-implied SDs), warning about saturated mean structures.
  - Explains why unbiased $\text{SRMR}_u$ cannot test exact fit (zero-inflation when population SRMR $= 0$) and evaluates Maydeu-Olivares's (2017) exact-fit $z$-test using sample SRMR across 36 simulation conditions ($N = 100\text{–}1000$, $p = 10, 30, 60$).
  - Shows accurate Type I error under normality ($p \le 30$), whereas under non-normality and $p \ge 30$ the one-term asymptotic SD $\sigma_{\text{SRMR}}$ overestimates empirical SD under ADF and underestimates it under NT.
- **Key sections / equations / pages:** LISREL/EQS vs. Mplus `SRMSR*` (Eqs. 3–6, MS pp. 5–7); $\text{SRMR}_u$ & exact-fit $z$-test (Eqs. 7–14, MS pp. 7–10); Simulation design & rejection rates (Tables 1–2, MS pp. 10–16, 30–31); MV-corrected SRMR, empirical moments & normality (Eq. 15, Table 3, Figs. 1–2, MS pp. 16–21, 32–34).

### [x] Zhang & Savalei (2023) — RMSEA and CFI following FIML and TS estimation
- **File:** `sources/zhang_2023_rmsea_cfi_fiml_ts_missing_data.pdf`
- **Citation:** Zhang, X., & Savalei, V. (2023). New Computations for RMSEA and CFI Following FIML and TS Estimation With Missing Data. *Psychological Methods*, 28(2), 263–283. https://doi.org/10.1037/met0000445 *(Published Online First January 10, 2022; © 2022 APA.)*
- **Type & length:** Journal article; 21 pages (pp. 263–283).
- **Used in:** Missing-data global vs. local fit context alongside `resid_cor()`, `resid_corrplot()`, `resid_qq()`, `hopper_plot()`, `model_info()`, `factor_scores()`, and `plausible_values()` (`lavaan` `missing = "fiml"` / `"two-stage"`).
- **What to find here:**
  - Explains why standard FIML RMSEA/CFI converge to distorted population limits depending on missingness mechanism/proportion rather than complete-data limits.
  - Defines **FIML-corrected (FIML-C)** (V1–V6, plugging EM saturated estimates into $F_c$) and **two-stage (TS)** RMSEA/CFI (TS V1–V2) with small-sample and non-normal corrections ($k, k_B, c, c_B$).
  - Recommends **TS V2** under TS estimation and **FIML-C V3** (non-normal robust) or **FIML-C V6** under FIML, noting failure cases under severe misfit ($\text{RMSEA} > .15$, $\text{CFI} < .75$) with $\ge 50\%$ strong MAR missingness.
- **Key sections / equations / pages:** Current ML & FIML AFIs (Eqs. 1–10, pp. 264–266); FIML-C variants (Eqs. 11–13, Table 1, pp. 266–267); TS variants (Eqs. 14–15, Table 2, p. 268); MC studies & `HolzingerSwineford1939` example (Tables 3–4, Figs. 1–8, pp. 268–279); Appendices A–B (derivations & `lavaan` `mimic = "Mplus"` notes, pp. 282–283).

### [x] Shi, Zhang, Liu & Jiang (2024) — Close fit in ordinal FA with multiply imputed data
- **File:** `sources/shi_2024_close_fit_ordinal_fa_multiply_imputed_data.pdf`
- **Citation:** Shi, D., Zhang, B., Liu, R., & Jiang, Z. (2024). Evaluating Close Fit in Ordinal Factor Analysis Models With Multiply Imputed Data. *Educational and Psychological Measurement*, 84(1), 171–189. https://doi.org/10.1177/00131644231158854 *(© 2023.)*
- **Type & length:** Journal article; 19 pages (pp. 171–189).
- **Used in:** `resid_cor()`, `resid_corrplot()`, `resid_qq()`, `hopper_plot()` (ordinal polychoric SRMR & missing-data strategies); conceptual link to Rubin's-rules pooling in `item_data(scores = "pv")` / `plausible_values()`.
- **What to find here:**
  - Rubin's-rules pooled point estimates and CIs for unbiased ordinal **SRMR** and bias-corrected ULS **RMSEA** across $m$ multiply imputed datasets (extending complete-data unbiased ordinal SRMR and Lai's $\hat{G}_{BC}$).
  - 144-condition MC simulation ($N = 200, 500, 1000$; 2 vs. 5 categories; MCAR/MAR; 15%–50% missingness; $m = 100$ imputations, ULS in `lavaan`): accurate recovery except upward bias and lower SRMR CI coverage under minor misfit with small $N$, binary items, and 50% missingness.
  - Longitudinal CES-D example ($N = 1,000$, 14 four-category items, 30% attrition) and note on inconsistency of sample CFI under ULS/WLSMV (p. 186).
- **Key sections / equations / pages:** Ordinal unbiased SRMR & ULS RMSEA (Eqs. 1–7, pp. 175–176); Rubin's-rules MI pooling & CIs (Eqs. 8–12, pp. 176–177); Simulation design & results (Tables 1–4, pp. 177–184); Empirical CES-D example & limitations (pp. 182, 185–186).

### [x] Fife, Brunwasser & Merkle (n.d.) — Visualizing LVMs with `flexplavaan`
- **File:** `sources/fife_nd_visualizing_latent_variable_models_flexplavaan.pdf`
- **Citation:** Fife, D. A., Brunwasser, S., & Merkle, E. C. (n.d.). *Seeing the Impossible: Visualizing Latent Variable Models with flexplavaan* [Unpublished draft manuscript]. https://github.com/dustinfife/flexplavaan *(No year or DOI printed in PDF; latest cited reference is 2021.)*
- **Type & length:** Draft manuscript (with Appendix); 35 pages (pp. 1–35).
- **Used in:** `hopper_plot()` (direct origin), `resid_cor()`, `resid_corrplot()`, `item_data()`, `item_plot()`, `factor_scores()`, `plausible_values()`.
- **What to find here:**
  - Motivates visual local-fit diagnostics beyond global fit indices (Anscombe's-quartet-style nonlinear and equivalent-model failures).
  - Introduces five `flexplavaan` diagnostics: **hopper plots** (rank-ordered residual correlations), **trail plots**, **disturbance-dependence plots (DDPs)**, **measurement plots** (EBM factor scores vs. $z$-scored indicators with implied slope vs. loess), and **structural / cross-hair plots** (using `semTools::plausibleValues()` uncertainty intervals).
  - Highlights how measurement plots detect misfit even in just-identified/equivalent models, plus multi-model "ghost line" comparisons and case-influence checks.
- **Key sections / equations / pages:** *(Unnumbered sections.)* Global fit critique & prior approaches (pp. 1–6, Figs. 1–2); Hopper plots (pp. 8–9, Fig. 5); Trail & DDP plots (pp. 8–13, Figs. 6–9); Measurement plots (pp. 13–14, Fig. 10); Structural/cross-hair plots (pp. 15–16, Fig. 11); Model comparisons (pp. 16–20, Figs. 12–17, Table 1); Applied example & influence (pp. 20–27, Figs. 18–25); Appendix `flexplavaan` usage (pp. 34–35).

### [x] Fife, Brunwasser & Merkle (2023) — Visualizing LVMs with `flexplavaan` (published version)
- **File:** `sources/fife_2023_visualizing_latent_variable_models.pdf`
- **Citation:** Fife, D. A., Brunwasser, S. M., & Merkle, E. C. (2023). Seeing the impossible: Visualizing latent variable models with flexplavaan. *Psychological Methods*, 28(6), 1456–1477. https://doi.org/10.1037/met0000468. *Published version; cite this one instead of the manuscript in the entry above.*
- **Type & length:** Journal article; 22 pages (pp. 1456–1477).
- **Used in:** `hopper_plot()` (origin of the plot), `modification_plot()` (form of the plot; its use for modification indices is not in the paper), `item_plot()`, `plausible_values()`.
- **What to find here:**
  - Same content areas as the manuscript above; page numbers here are those to cite. Hopper plots show the size of the residuals against their rank order, as an alternative to stem-and-leaf plots of the residual matrix.
  - Limits for `lavDiag`: no reference distribution, critical value or band for the hopper plot was found. The authors stress that it shows only compressed data (p. 1460).
- **Key sections / equations / pages:** hopper plots (p. 1460; Fig. 5, p. 1461); hopper plot for two models (p. 1465; Fig. 13, p. 1466); applied example (p. 1468; Fig. 20, p. 1472). *(Only the passages on hopper plots were read in this version.)*

### [x] Shi, Maydeu-Olivares & DiStefano (2018) — SRMR and model misspecification
- **File:** `sources/shi_2018_srmr_model_misspecification.pdf`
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
- **File:** `sources/kline_2024_local_fit_large_sem.pdf`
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
- **File:** `sources/mcneish_2025_approximate_local_fit.pdf`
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
- **File:** `sources/mcneish_2023_dynamic_fit_index_cutoffs.pdf`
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
- **File:** `sources/kyriazos_2026_beyond_fit_indices.pdf`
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
- **File:** `sources/black_2026_when_fit_is_not_enough.pdf`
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
- **File:** `sources/thoemmes_2018_local_fit_graphical_criteria.pdf`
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
- **File:** `sources/meyer_2025_dispersion_misfit_sem.pdf`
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
- **File:** `sources/smith_2013_multiplicity_control_sem.pdf`
- **Citation:** Smith, C. E., & Cribbie, R. A. (2013). Multiplicity control in structural equation modeling: Incorporating parameter dependencies. *Structural Equation Modeling*, 20(1), 79–85. https://doi.org/10.1080/10705511.2013.742385. *PDF is the published version (Taylor & Francis, with a cover page).*
- **Type & length:** Journal article (Monte Carlo study); 8 PDF pages (cover + pp. 79–85).
- **Used in:** `hopper_plot()`, `resid_cor()`, `resid_qq()`, `modification_indices()` (background for flagging many dependent tests; the paper itself studies tests of free parameters, not residuals or modification indices).
- **What to find here:**
  - Two Bonferroni adjustments using the mean absolute correlation |r̄_j| of parameter j with the other parameters: AB1: α_FW / [k − (k−1)·√|r̄_j|]; AB2: α_FW / k^(1 − √|r̄_j|).
  - Simulation: structural parameters in two latent models (k = 15 and 29; 237 and 565 df), N = 100 and 400, 1,000 replications; results discussed for Model B only.
  - Familywise error exceeded .25 without control and was about .01 with Bonferroni; AB1 gave .02–.03, AB2 only slightly above Bonferroni. At N = 100 and latent r = .35, per-parameter power exceeded Bonferroni by 11% (AB1) and 28% (AB2); at N = 400 gains were 2–5% and 5–15%.
  - Limits: heuristic corrections with no proof of familywise control, tested only on structural paths; error stayed below the nominal .05.
- **Key sections / equations / pages:** AB1 and AB2 formulas (unnumbered, p. 81, checked on the page image); Method (pp. 81–82, Figs. 1–2); Results (pp. 82–84, Figs. 3–4); Discussion incl. remark on Holm and on other parts of the model (pp. 84–85).

### [x] Yen (1984) — Local item dependence, Q2 and Q3
- **File:** `sources/yen_1984_local_item_dependence.pdf`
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
- **File:** `sources/christensen_2017_critical_values_yen_q3.pdf`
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
- **File:** `sources/debelak_2020_local_independence_q3_tests.pdf`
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
- **File:** `sources/nason_2025_yen_q3_cutoff.pdf`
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
- **File:** `sources/chen_2013_fit_evaluation_cognitive_diagnosis.pdf`
- **Citation:** Chen, J., de la Torre, J., & Zhang, Z. (2013). Relative and absolute fit evaluation in cognitive diagnosis modeling. *Journal of Educational Measurement*, 50(2), 123–140. https://doi.org/10.1111/j.1745-3984.2012.00185.x. *Published version (JSTOR copy with a cover page).*
- **Type & length:** Journal article (simulation study, empirical example); 19 PDF pages (cover + pp. 123–140).
- **Used in:** `resid_reference()`, `hopper_plot()`: precedent for testing the largest residual correlation with a Bonferroni critical value, and an example of how conservative that is.
- **What to find here:**
  - Residual $|Z(\text{observed } r) - Z(\text{predicted } r)|$ for each item pair, with predicted responses generated from the fitted model and SE $= [N-3]^{-1/2}$, which does not account for parameter estimation. The maximum z is compared with the critical value for $\alpha^* = 2\alpha/\{J(J-1)\}$. Log-odds ratios are treated the same way.
  - Simulation (15 or 30 items, N = 500 or 1,000, 500 replications, α = .05): rejection rates of the true model were at most .01, so the test is conservative. Most misspecified models were rejected in at least 91% of replications; the exceptions include over-specified Q-matrices and two conditions with .71–.83.
  - Limits: cognitive diagnosis models for binary items; only the maximum, no ordered values, plot or band.
- **Key sections / equations / pages:** fit statistics and SEs (Eqs. 5–10, pp. 126–127); maximum z and Bonferroni correction (p. 128); design (pp. 128–129); absolute fit results (Table 8, pp. 133–134); discussion (p. 137). *(Read selectively, not in full.)*

### [x] Liu & Maydeu-Olivares (2013) — Local dependence diagnostics for binary IRT
- **File:** `sources/liu_2013_local_dependence_diagnostics_irt.pdf`
- **Citation:** Liu, Y., & Maydeu-Olivares, A. (2013). Local dependence diagnostics in IRT modeling of binary data. *Educational and Psychological Measurement*, 73(2), 254–274. https://doi.org/10.1177/0013164412453841. *Published version (SAGE layout, © 2012).*
- **Type & length:** Journal article (theory, simulation, example); 21 PDF pages, pp. 254–274.
- **Used in:** `resid_cor()`, `hopper_plot()`: standardized bivariate residuals need an SE that accounts for parameter estimation; contrast with Q3.
- **What to find here:**
  - Compares Chen–Thissen X², standardized bivariate residual z, two score tests, M3 on triplets, trivariate X², and a new sum-score statistic R2; fitted model is always the 2PL with ML.
  - Null case (10 items, N = 300 and 1,000, 1,000 replications): z and M3 keep Type I error even at N = 300; bivariate X² under-rejects and trivariate X² over-rejects.
  - Power (N = 1,000, α = .05): z .96–.99 for the dependent pairs under the bifactor alternative and about .80 for between-factor pairs (1,2) and (3,4) under the two-factor alternative; M3 and R2 are weak.
  - Limits: binary items, two forms of local dependence only; expected information is impractical for long tests (the authors give about 30 items).
- **Key sections / equations / pages:** Q3 (Eq. 4, p. 256); X² (Eq. 5, p. 257); score tests (Eqs. 7–11, pp. 257–258); residual asymptotics (Eqs. 12–14, p. 259); standardized bivariate residual (Eq. 15, p. 260); Mk, M2 (Eqs. 16–18, pp. 260–261); M3 (Eqs. 20–23, pp. 261–262); R2 (Eq. 24, pp. 262–263); Tables 1–4 (pp. 265–268); LSAT-7 example (Tables 5–8, pp. 268–270); App. B, expected vs. observed information (pp. 272–273).

### [x] Maydeu-Olivares & Liu (2015) — Item diagnostics in multivariate discrete data
- **File:** `sources/maydeu_olivares_2015_item_diagnostics_discrete_data.pdf`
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
- **File:** `sources/levy_2009_ppmc_multidimensionality.pdf`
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
- **File:** `sources/ludlow_1986_graphical_analysis_irt_residuals.pdf`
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

### [x] Byukusenge (2022) — Residual analysis in the GMANOVA-MANOVA model
- **File:** `sources/byukusenge_2022_residual_analysis_gmanova_manova.pdf`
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
- **File:** `sources/bekker_2022_innovations_multivariate_statistical_modeling.pdf`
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
- **File:** `sources/bollen_1991_observational_residuals.pdf`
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
- **File:** `sources/sanchez_2009_residual_diagnostics_sem.pdf`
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

### [x] Lin, Wei & Ying (2002) — Model checking with cumulative residuals
- **File:** `sources/lin_2002_cumulative_residuals.pdf`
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
- **File:** `sources/holst_2015_cumulative_residuals_gof.pdf`
- **Citation:** Holst, K. K. (2015). *Model diagnostics based on cumulative residuals: The R-package gof*. arXiv:1507.01173. https://arxiv.org/abs/1507.01173 *(Preprint, arXiv:1507.01173v1 [stat.ME], 5 Jul 2015.)*
- **Type & length:** Preprint (software paper); 19 PDF pages, printed pp. 1–19.
- **Used in:** `item_plot()`: person-level residual processes as a formal check of item-curve and functional-form misfit; related simulation-reference idea for `resid_reference()` and `hopper_plot()`.
- **What to find here:**
  - Cumulative residual process $W_j(x) = n^{-1/2}\sum_i 1\{x_{ji}\le x\}e_i$. Its null distribution is imitated by Gaussian-multiplier realizations that account for parameter estimation, with supremum (KS) and Cramér–von Mises $p$-values.
  - SEM version (linear, normal; `lava`): predicted measurement errors $\hat\epsilon_{ik}$ and latent disturbances $\hat\zeta_{ig}$ are cumulated against covariates or predicted values to detect wrong functional form or item bias.
  - GLM examples: wrong link gives KS $p = .014$, CvM $p$ reported as 0. A quadratic effect in a Poisson model gives $p = .001$ when ordered by $x$, but $p = .453$ when ordered by predicted values, so the ordering variable matters.
  - Limits: no simulation study of size or power; no ordinal indicators; no multiplicity adjustment across several processes; construction of the plotted 95% "prediction band" is not explained.
- **Key sections / equations / pages:** GLM theory (Sec. 2.1, Eqs. 1–12, pp. 2–4); SEM (Sec. 2.2, Eqs. 13–19, pp. 4–6); Cox (Sec. 2.3, Eqs. 20–35, pp. 6–8); GLM examples (Sec. 3.1, Figs. 1–2, pp. 9–13); SEM example (Sec. 3.2, Eqs. 39–41, Fig. 3, pp. 13–16).

### [x] Haberman & Sinharay (2013) — Generalized residuals for contingency-table and IRT models
- **File:** `sources/haberman_2013_generalized_residuals_irt.pdf`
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
- **File:** `sources/sung_2025_generalized_residuals_factor_models.pdf`
- **Citation:** Sung, Y., Han, Y., & Liu, Y. (2025). A new fit assessment framework for common factor models using generalized residuals. *Psychometrika*, 90(4), 1419–1444. https://doi.org/10.1017/psy.2025.10037. *PDF is the published open-access version (CC BY); it prints "Psychometrika (2025), 90, 1419–1444".*
- **Type & length:** Journal article (theory and methods); 26 PDF pages (pp. 1419–1444).
- **Used in:** `item_plot()`, `item_data()` (formal, inferential counterpart of plotting item means and residual spread against the latent variable); `resid_reference()` only as related work on model-based reference values.
- **What to find here:**
  - Extends Haberman–Sinharay generalized residuals to continuous-indicator factor models: asymptotically normal pointwise z statistics and a quadratic-form χ² summary (df s can be 1), with the covariance matrix estimated by Monte Carlo (M = 10,000).
  - Three diagnostics on a grid of latent values: latent density (z1, T1), linearity of the item mean function (z2, T2), homoscedasticity (z3, T3). Conditioning uses posterior-density weights, not factor scores.
  - Type I error was well controlled at N = 100–1000. Power for the latent density summary test was .18, .58, .85 at N = 100, 500, 1000; for quadratic means (QMCV) .27, .79, .97. Satorra–Bentler χ², CFI, TLI, SRMR and RMSEA essentially missed these misspecifications.
  - Limits: needs ML and a correct likelihood elsewhere in the model; rejects trivial misfit in large N (no effect size); robustness to mixed misspecification untested; grids become costly with many latent variables.
- **Key sections / equations / pages:** common factor model (Sec. 2.1, Eqs. 1–10, pp. 1421–1423); asymptotic distribution (Sec. 2.2, Eqs. 11–18, pp. 1423–1424; Eq. 15 is the key result); z and χ² statistics (Sec. 2.3, Eqs. 19–23, pp. 1424–1425); latent density (Eqs. 24–29, p. 1426); linearity (Eqs. 30–40, pp. 1426–1427); variance (Eqs. 43–46, p. 1428; Table 1, p. 1429); simulations (Sec. 3, pp. 1429–1437, Figs. 1–7, Tables 2–4); response-time example, N = 744, 8 items (Sec. 4, pp. 1437–1440, Table 5, Figs. 8–10); limitations (Sec. 5, pp. 1440–1442). The supplement with proofs and code is not in the PDF.

---

## E. Graphical goodness-of-fit tests, global envelopes, and bootstrap

### [x] Myllymäki & Mrkvička (2024) — `GET`: Global Envelopes in R
- **File:** `sources/myllymaki_2024_get_global_envelopes_in_r.pdf`
- **Citation:** Myllymäki, M., & Mrkvička, T. (2024). GET: Global Envelopes in R. *Journal of Statistical Software*, 111(3), 1–40. https://doi.org/10.18637/jss.v111.i03
- **Type & length:** Journal article (software paper); 40 pages (pp. 1–40).
- **Used in:** Potential/future global envelope bands for `resid_qq()` (simultaneous Q–Q / ECDF envelopes), `item_plot()` (simultaneous item-curve bands), and multi-item combined tests.
- **What to find here:**
  - Formalizes **Intrinsic Graphical Interpretation (IGI)** for $100(1-\alpha)\%$ global envelopes across central regions, Monte Carlo/permutation tests (FWER and FDR), and bootstrap/Bayesian confidence bands.
  - Defines all seven FWER envelope types in `GET` (`"rank"`, `"erl"`, `"cont"`, `"area"`, `"qdir"`, `"st"`, `"unscaled"`), with guidance on selecting `"erl"`/`"area"` vs. `"cont"`/`"qdir"`.
  - One-step and two-step combined global envelopes for multiple curve sets and 7-step adjusted global envelopes (`GET.composite()`) for composite null hypotheses with estimated parameters (including a graphical normality test and comparison noting Aldor-Noiman et al.'s composite version did not hit nominal level in an unpublished check, p. 17).
- **Key sections / equations / pages:** Applications & comparison (Sec. 1.1–1.2, pp. 2–7); IGI Def. 2.1, Table 1, core functions (Sec. 2.1–2.3, Eq. 2, pp. 7–11); `GET.composite()` normality example (Sec. 3.3, Fig. 7, pp. 17–19); Bootstrap global bands (Sec. 3.7, Fig. 16, p. 28); Mathematical definitions of all 7 envelopes (App. A, Eqs. 7–15, pp. 35–38); Combined envelopes (App. B, Eq. 16, pp. 38–39); Composite algorithm (App. C, pp. 39–40).

### [x] Myllymäki, Mrkvička, Grabarnik, Seijo & Hahn (2017) — Global envelope tests
- **File:** `sources/myllymaki_2017_global_envelope_tests_spatial_processes.pdf`
- **Citation:** Myllymäki, M., Mrkvička, T., Grabarnik, P., Seijo, H., & Hahn, U. (2017). Global envelope tests for spatial processes. *Journal of the Royal Statistical Society: Series B (Statistical Methodology)*, 79(2), 381–404. https://doi.org/10.1111/rssb.12172 *(copyright line © 2016 Royal Statistical Society on p. 381)*.
- **Type & length:** Journal article; 24 pages (pp. 381–404).
- **Used in:** Theoretical foundation behind `GET` global envelopes for `resid_qq()`, `item_plot()`, and composite-hypothesis simulation diagnostics.
- **What to find here:**
  - Generalizes Barnard's Monte Carlo test to functional statistics, introducing the extreme rank envelope test (Theorem 1 one-to-one correspondence between $p$-interval and exiting the envelope; recommends $s \ge 2500$ simulations at $\alpha = 0.05$).
  - Studentized and directional-quantile scaled MAD envelopes (handling unequal pointwise variance/asymmetry with smaller $s$).
  - Tie-breaking rank length / rank count orderings (precursors to ERL) and Dao–Genton two-stage level adjustment for composite hypotheses.
- **Key sections / equations / pages:** Definition (Eq. 1, p. 382); Generalized Barnard test (Sec. 3, Eqs. 2–5, pp. 385–387); Rank envelope & Theorem 1 (Sec. 4, Eqs. 6–16, pp. 387–390); Scaled MAD envelopes (Sec. 5, Eqs. 17–22, Theorem 2, pp. 390–392); Rank length/count (Sec. 6, Eqs. 23–29, pp. 393–394); Composite hypotheses (Sec. 7, Eq. 30, pp. 394–395); Summary & power (Sec. 8, Table 1, Fig. 3, pp. 395–399).

### [x] Aldor-Noiman, Brown, Buja, Rolke & Stine (2013) — Tail-Sensitive Q–Q normality bands
- **File:** `sources/aldor_noiman_2013_graphical_test_normality.pdf`
- **Citation:** Aldor-Noiman, S., Brown, L. D., Buja, A., Rolke, W., & Stine, R. A. (2013). The Power to See: A New Graphical Test of Normality. *The American Statistician*, 67(4), 249–260. https://doi.org/10.1080/00031305.2013.847865
- **Type & length:** Journal article; 13 PDF pages (cover + pp. 249–260).
- **Used in:** `resid_qq()` (simultaneous Q–Q confidence bands and caveats on composite/dependent residual Q–Q plots).
- **What to find here:**
  - **Tail-Sensitive (TS)** simultaneous confidence bands for normal Q–Q plots via Beta order-statistic intervals calibrated for simultaneity (CfS), contrasting sharply with Kolmogorov–Smirnov bands that flare to $\pm\infty$ in the tails.
  - Composite normality extension using simulated standardization (especially robust median + Croux–Rousseeuw $Q_n$ estimators matching Shapiro–Wilk power).
  - Explicit caveat (Sec. 4, p. 259) that the method assumes i.i.d. observations and does not strictly apply unmodified to dependent/heteroscedastic regression residuals (see also Myllymäki & Mrkvička 2024, p. 17).
- **Key sections / equations / pages:** Classical tests review (Sec. 1.1, Eqs. 1–2, pp. 252–253); CfS & TS algorithm (Sec. 2.1, Eq. 3, pp. 253–254); TS vs. KS geometry (Sec. 2.2, Figs. 4–7, pp. 254–256); Composite extension (Sec. 2.3, pp. 256–257); Power studies & $Q_n$ (Sec. 3, Tables 1–2, Figs. 8–9, pp. 257–259); Caveats (Sec. 4, p. 259).

### [x] Hall & Wilson (1991) — Two guidelines for bootstrap hypothesis testing
- **File:** `sources/hall_1991_two_guidelines_bootstrap_hypothesis_testing.pdf`
- **Citation:** Hall, P., & Wilson, S. R. (1991). Two Guidelines for Bootstrap Hypothesis Testing. *Biometrics*, 47(2), 757–762. Stable URL: https://www.jstor.org/stable/2532163
- **Type & length:** Journal article; 7 PDF pages (JSTOR cover + pp. 757–762).
- **Used in:** Simulation/bootstrap-based diagnostic testing (ensuring null-consistent resampling and Studentized/pivotal statistics).
- **What to find here:**
  - **Guideline 1:** Resample in a way that reflects $H_0$ (e.g., parametric bootstrap from the fitted `lavaan` null model, or centred residuals); violating this causes power to collapse when $H_0$ is far from true.
  - **Guideline 2:** Use asymptotically pivotal (Studentized / bootstrap-pivoted) statistics $(\hat{\theta}^* - \hat{\theta})/\hat{\sigma}^*$ to improve level accuracy when a stable scale estimator exists.
- **Key sections / equations / pages:** Guidelines 1 & 2, Eq. 2.1 (Sec. 2, pp. 758–759); Worked examples incl. centred residuals & LR pivoting (Sec. 3, Tables 1–3, pp. 759–762).

### [x] Warton (2023) — Global simulation envelopes for regression diagnostics
- **File:** `sources/warton_2023_global_simulation_envelopes.pdf`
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
- **File:** `sources/hills_1969_large_correlation_matrices.pdf`
- **Citation:** Hills, M. (1969). On looking at large correlation matrices. *Biometrika*, 56(2), 249–253. https://doi.org/10.1093/biomet/56.2.249. *Published version.*
- **Type & length:** Journal article (short methods note); 5 pages (pp. 249–253).
- **Used in:** `hopper_plot()`, `resid_qq()`: early plot of ordered absolute correlations against a null reference.
- **What to find here:**
  - Fisher-transforms the correlations, orders them by absolute value and plots them against half-normal quantiles; the reference is a straight line whose slope is the theoretical SE. Example: 13 physiological differences, 48 students, 78 correlations; values above |z| = 0.3 leave the line, and the plot is repeated without the 16 largest.
  - The dependence between correlations is ignored. The note argues that it probably matters little, and calls the method graphical and "in no way 'exact'" (p. 252).
  - Limits: raw correlations against zero population values, no fitted model or residuals, no band, no error rate and no simulation.
- **Key sections / equations / pages:** half-normal plot (pp. 249–250, Figs. 1–2); correlation matrix (Table 1, p. 251); dependence (pp. 250, 252); visual clustering (pp. 252–253, Fig. 3).

### [x] Atkinson (1981) — Half-normal plots with simulated envelopes for regression diagnostics
- **File:** `sources/atkinson_1981_two_graphical_displays.pdf`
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
- **File:** `sources/moral_2017_half_normal_plots_hnp.pdf`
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
- **File:** `sources/weine_2023_qqconf_testing_bands.pdf`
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
- **File:** `sources/buja_nd_calibration_simultaneity.pdf`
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
- **File:** `sources/buja_2009_inference_model_diagnostics.pdf`
- **Citation:** Buja, A., Cook, D., Hofmann, H., Lawrence, M., Lee, E.-K., Swayne, D. F., & Wickham, H. (2009). Statistical inference for exploratory data analysis and model diagnostics. *Philosophical Transactions of the Royal Society A*, 367(1906), 4361–4383. https://doi.org/10.1098/rsta.2009.0120 *(Published journal version, downloaded from the Royal Society site.)*
- **Type & length:** Journal article (theme issue); 23 PDF pages, printed pp. 4361–4383.
- **Used in:** `hopper_plot()`, `resid_qq()`, `item_plot()`: rationale for judging a diagnostic plot against plots from data simulated under the fitted model.
- **What to find here:**
  - Plots act as test statistics and the viewer as the test. The null reference for composite hypotheses comes from conditional sampling, parametric bootstrap, or Bayesian posterior predictive sampling.
  - "Rorschach" protocol (null plots only) measures the analyst's family-wise false-discovery rate. "Lineup" protocol (real plot among 19 nulls) gives $p = 0.05$; with $K$ independent viewers, $p = P(X \ge k)$, $X \sim B(K, 1/20)$.
  - Examples cover permutation nulls, simulated normal histograms and residual rotation for linear-model residuals. An aside contrasts lineups with null-band envelopes, which lose curve-to-curve variation.
  - Limits: validity requires a viewer who has not seen the real plot; results depend on instructions and viewer; no SEM or latent-variable application.
- **Key sections / equations / pages:** Sec. 1 (pp. 4361–4364); discoveries as rejections and multiplicity (Sec. 2, pp. 4365–4367); reference distributions (Sec. 3, pp. 4367–4368); Rorschach (Sec. 4, pp. 4368–4369); lineup (Sec. 5, pp. 4369–4370); examples and solutions (Sec. 6, Figs. 3–8, pp. 4370–4380); null-band aside (p. 4380); caveats (Sec. 7, pp. 4380–4381). No numbered equations seen.

### [x] Horn (1965) — Parallel analysis for the number of factors
- **File:** `sources/horn_1965_number_of_factors.pdf`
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
- **File:** `sources/buja_1992_remarks_parallel_analysis.pdf`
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
- **File:** `sources/hothorn_2008_simultaneous_inference.pdf`
- **Citation:** Hothorn, T., Bretz, F., & Westfall, P. (2008). Simultaneous inference in general parametric models. *Biometrical Journal*, 50(3), 346–363. https://doi.org/10.1002/bimj.200810425 *(The PDF is Technical Report Number 019, Department of Statistics, University of Munich, dated February 15, 2008, not the journal version.)*
- **Type & length:** Technical report (methods and software paper, `multcomp`); 25 PDF pages, printed pp. 1–23 in the body (printed page = PDF page − 2).
- **Used in:** `resid_reference()`, `hopper_plot()`, `resid_qq()`: theory for max-type, family-wise error controlling limits for many correlated, asymptotically normal residual statistics.
- **What to find here:**
  - Requires only an asymptotically normal $\hat\vartheta_n$ with a consistent covariance estimate. Linear functions $K\theta$ are standardized and referred to $N_k(0,\mathbf{R})$, or to multivariate $t$ in the exact linear-model case.
  - Single-step max-$|t|$ test: global $p = 1 - g(\mathbf{R}_n, \max|t|)$, adjusted $p_j = 1 - g(\mathbf{R}_n, |t_j|)$, and simultaneous CIs with one critical value $q_\alpha$. Closed-testing step-down extensions always improve on it.
  - Alpha-synuclein example: $q = 2.3718$. The "long − short" adjusted $p$ changes from .0615 to .0227 with a sandwich covariance, so the choice of covariance estimator matters.
  - Limits: inference is asymptotic except in the normal linear model. The illustrations are applied examples, and no simulation study was found of error rates. SEM and residual statistics are not treated.
- **Key sections / equations / pages:** Model and limit distribution (Sec. 2, Eqs. 1–4, pp. 1–3); global max-$t$ (Sec. 3.1, Eq. 5, pp. 4–5); adjusted $p$-values, simultaneous CIs, closed testing (Sec. 3.2, pp. 5–6); applications including robust covariance (Sec. 4, pp. 6–8); `glht()` (Sec. 5, pp. 8–9); examples (Sec. 6.1–6.5, pp. 9–19; Figs. 1–4); Conclusion (Sec. 7, pp. 19–20).

### [x] Guo & Tang (2021) — Maximum-type specification tests for covariance structures
- **File:** `sources/guo_2021_specification_tests_covariance_structures.pdf`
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
- **File:** `sources/chernozhukov_2013_gaussian_approximations_maxima.pdf`
- **Citation:** Chernozhukov, V., Chetverikov, D., & Kato, K. (2013). Gaussian approximations and multiplier bootstrap for maxima of sums of high-dimensional random vectors. *The Annals of Statistics*, 41(6), 2786–2819. https://doi.org/10.1214/13-aos1161 *(PDF version: arXiv:1212.6906v6 [math.ST], 23 Jan 2018, marked "Submitted to the Annals of Statistics", with appendices.)*
- **Type & length:** Journal article (theory), arXiv version; 68 PDF pages.
- **Used in:** `hopper_plot()`, `resid_reference()`: theoretical background for calibrating a maximum of many dependent statistics by simulation that keeps their correlation.
- **What to find here:**
  - The maximum of a normalized sum of independent p-vectors is approximated by the maximum of a Gaussian vector with the same covariance, even for p much larger than n. The Kolmogorov distance is at most Cn^(-c) under moment and growth conditions, with no restriction on the correlations between coordinates.
  - A Gaussian multiplier (wild) bootstrap estimates the quantiles when the covariance is unknown. Theorem 3.2 covers statistics that are only approximately averages, and Theorem 5.1 gives a stepdown procedure with strong FWER control using estimated influence functions.
  - Simulations concern Dantzig selector prediction error, not test size. With non-Gaussian, heteroscedastic noise, σ0 = 0.5 and ρ = 0, the error is 0.656 (canonical penalty), 0.252 (Gaussian approximation) and 0.393 (multiplier bootstrap).
  - Limits: the results concern maxima of (approximate) sample means. They do not treat residual correlations of a fitted SEM or lower-ranked order statistics.
- **Key sections / equations / pages:** Introduction, Eqs. 1–6, Figure 1 (pp. 1–5); Theorem 2.1 (p. 7); Lemma 2.1 and Theorem 2.2 (p. 8); Corollary 2.1 (p. 10); Lemma 3.1 (p. 11); Eqs. 12–13 and Theorem 3.1 (pp. 11–12); Eqs. 14–15 and Theorem 3.2 (p. 13); stepdown, Eqs. 20–23 (pp. 21–22); Theorem 5.1 (p. 23); Monte Carlo, Appendix G, Tables 1–2 (pp. 42–45).

### [x] Fan, Shao & Zhou (2018) — Maximum spurious correlations
- **File:** `sources/fan_2018_maximum_spurious_correlations.pdf`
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
- **File:** `sources/heiny_2021_off_diagonal_entries.pdf`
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
- **File:** `sources/leung_2018_gaussian_latent_tree_tests.pdf`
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
- **File:** `sources/spector_2024_mosaic_permutation_test.pdf`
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

## F. Person fit and case diagnostics

Synthesis for the planned function, with the formulas and open questions:
`dev/research_notes/person_fit.md`.

### [x] Meijer & Sijtsma (2001) — Methodology review of person fit
- **File:** `sources/meijer_2001_methodology_review_person_fit.pdf`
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

### [x] Yuan, Fung & Reise (2004) — Three Mahalanobis distances and unidimensionality
- **File:** `sources/yuan_2004_three_mahalanobis_distances.pdf`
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

### [x] Yuan & Hayashi (2010) — SEM diagnosis using two scatter plots
- **File:** `sources/yuan_2010_diagnosis_two_scatter_plots.pdf`
- **Citation:** Yuan, K.-H., & Hayashi, K. (2010). Fitting data to model: Structural equation modeling diagnosis using two scatter plots. *Psychological Methods, 15*(4), 335–351. https://doi.org/10.1037/a0020140
- **Type & length:** Journal article (method and two real-data illustrations; no simulation study); 17 PDF pages (pp. 335–351; PDF page = printed page − 334).
- **Used in:** planned person-fit function: the optional plot of residual distance against factor-score distance, its cut-off lines, and the extension to structural models.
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
- **File:** `sources/mansolf_2018_case_diagnostics_ordered_categorical.pdf`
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

### [x] Ferrando (2010) — Person-fit statistics for continuous-response models
- **File:** `sources/ferrando_2010_person_fit_continuous_response.pdf`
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
- **File:** `sources/ferrando_2016_practical_person_fit_linear_fa.pdf`
- **Citation:** Ferrando, P. J., Vigil-Colet, A., & Lorenzo-Seva, U. (2016). Practical person-fit assessment with the linear FA model: New developments and a comparative study. *Frontiers in Psychology, 7*, Article 1973. https://doi.org/10.3389/fpsyg.2016.01973
- **Type & length:** Journal article (simulation study); 14 PDF pages (13 article pages plus a licence page).
- **Used in:** planned person-fit function: a mean-square version of the residual statistic, cut-offs, and evidence on power.
- **What to find here:**
  - New weighted mean-square lico (Eq. 8, p. 4), standardized licz (Wilson–Hilferty, Eq. 12, p. 4, with a variance the authors propose to obtain by simulation); compared with Bollen's a_ii, personal correlation r_pg and its model-based version r_pm (pp. 2–5).
  - Design: one factor, 5-point items, loadings .3–.8, intercepts 1.5–4.5, N = 500/1000, n = 20/40/60, 5/15/25% inconsistent respondents, 5/10/20/30% items affected, seven inconsistency types, 500 replications, known vs. sample-calibrated (ULS) item parameters (pp. 5–6).
  - Sample calibration: lico mean/SD 0.940/0.268 for consistent and 1.397/0.614 for inconsistent respondents (g = 1.35, vs. 1.99 with known parameters); licz −0.088/0.890; r_pg g = 1.77 (Table 1, p. 7).
  - AUC at 20 items: lico 0.74, r_pg 0.76; at 60 items both 0.82 (p. 7). At 5% inconsistent respondents lico 0.90 vs. r_pg 0.82; at 30% inconsistent items lico 0.76 vs. r_pg 0.98 (p. 7; Figs. 4–6, pp. 9–10).
  - Recommendation: flag with lico plus r_pg as an auxiliary; cut-off 1 + 2/√n for lico (Eq. 11, p. 4); expected to work well with at least about 25 items and under about 10% inconsistent respondents (p. 10). No strict cut-offs claimed (pp. 10–11).
  - Example: balanced dogmatism scale, N = 346, 6-point items; the cut-off 1.47 flagged 55 respondents (16%), which the authors find possibly too sensitive (pp. 8, 10–11). The text says both 18 and 11 items; 1.47 matches 18 (inference).
  - Limits: unidimensional only; type I error rates are not reported. Figure 2B (p. 8) gives a higher lico AUC for sample calibration (.886) than Figure 2A for known parameters (.791), which conflicts with Table 1 and the text.
- **Key sections / equations / pages:** Eqs. 5, 7 (pp. 2–3); Eqs. 8–12 (p. 4); Eqs. 13–15 (p. 5); Table 1 (p. 7); Table 2 cut-offs (p. 10).

### [x] Reise & Widaman (1999) — Person fit under IRT and covariance structure models
- **File:** `sources/reise_1999_fit_measurement_models_individual_level.pdf`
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

### [x] Pek & MacCallum (2011) — Case influence in SEM
- **File:** `sources/pek_2011_sensitivity_analysis_cases_influence.pdf`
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

### [x] Snijders (2001) — Null distribution of person-fit statistics with an estimated person parameter
- **File:** `sources/snijders_2001_null_distribution_person_fit.pdf`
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

### [x] Sinharay (2016a) — Correct standardization of l_z for polytomous items
- **File:** `sources/sinharay_2016_asymptotically_correct_person_fit.pdf`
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
- **File:** `sources/gorney_2024_corrections_person_fit_polytomous.pdf`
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

### [x] Sinharay (2016b) — Person fit with resampling-based references
- **File:** `sources/sinharay_2016_person_fit_resampling.pdf`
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
- **File:** `sources/glas_2003_bayesian_person_fit.pdf`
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

### [x] Braeken & van Laar (2026) — Calibration bias and a mixture expansion
- **File:** `sources/braeken_2026_calibration_bias_mixture_person_fit.pdf`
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

### [x] Hong, Lin & Cheng (2021) — Corrected person fit for several factors and mixed item types
- **File:** `sources/hong_2021_person_fit_multidimensional_mixed_items.pdf`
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
- **File:** `sources/conijn_2014_lz_person_fit_multiscale.pdf`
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
- **Key sections / equations / pages:** method definitions pp. 123–124 (no numbered equations; l_z formulas are in an online appendix, not in the PDF); Table 1 p. 126; Table 2 p. 129; General Discussion pp. 132–133.

### [x] Drasgow, Levine & McLaughlin (1991) — Appropriateness measurement for multidimensional batteries
- **File:** `sources/drasgow_1991_appropriateness_multidimensional_batteries.pdf`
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

### [x] Hong, Monroe & Falk (2020) — Person fit under model misspecification
- **File:** `sources/hong_2020_person_fit_model_misspecification.pdf`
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
- **File:** `sources/meijer_2012_lz_model_misspecification.pdf`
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

### [x] Tendeiro, Meijer & Niessen (2016) — `PerFit` R package
- **File:** `sources/tendeiro_2016_perfit_r_package.pdf`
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

### [x] Niessen, Meijer & Tendeiro (2016) — Detecting careless respondents
- **File:** `sources/niessen_2016_detecting_careless_respondents.pdf`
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

---

## Optional / not yet downloaded

The reference below has not been checked against a database, and the book has not
been read.

- **Bollen, K. A. (1989).** *Structural Equations with Latent Variables.* Wiley. *(Classic reference for LISREL matrix algebra, residual definitions, and delta-method derivations.)*

Candidates on person fit, with reasons and priorities: `dev/research_notes/person_fit.md`,
"Works not yet in `sources/`".

---

## Template for adding new sources

Copy this block into the matching thematic section and add a row to the Quick
lookup table above if it introduces a new topic:

```markdown
### [x] Author (Year) — Short title
- **File:** `sources/<firstauthor>_<year>_<short_title>.pdf`
- **Citation:** Full bibliographic reference (include DOI/ISBN if available).
- **Type & length:** e.g., Journal article; N pages (pp. X–Y).
- **Used in:** Relevant `lavDiag` functions or `R/` files.
- **What to find here:**
  - Bullet summary of methods, derivations, or diagnostics covered.
- **Key sections / equations / pages:** e.g., Sec. 3 (Eqs. 4–7, pp. 12–15).
```
