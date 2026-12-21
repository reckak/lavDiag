# lavDiag reference sources

Map of methodological articles, textbooks, and technical documentation stored
locally in `sources/` (34 PDFs). The `sources/` directory is listed in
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
| Residual covariances/correlations (`cor.bentler`, `cor`, `cov`), SRMR/CRMR (close- & exact-fit tests), local vs. global fit workflow: `resid_cor()`, `resid_corrplot()`, `resid_qq()`, `hopper_plot()` | Maydeu-Olivares (2017), Maydeu-Olivares & Shi (2017), Pavlov et al. (2020), Shi et al. (2024), Fife et al. (n.d., `flexplavaan`), Kline (2023, Ch. 9, 10, 14, 17, 18, 23), Muthén (1998–2004, App. 5) |
| Asymptotic SEs of residuals & summary indices; ADF / non-normal inference ($\Gamma_{\text{ADF}}$, sandwich SEs, kurtosis corrections) | Ogasawara (2001), Browne (1984), Maydeu-Olivares (2017), Maydeu-Olivares & Shi (2017), Savalei & Rosseel (2022) |
| Power-informed misspecification detection (MI + EPC) & local item dependence (LID: $X^2$, $G^2$, $Q_3$) | Saris, Satorra & van der Veld (2009), Chen & Thissen (1997) |
| Visual LVM diagnostics (`hopper_plot()` origin, trail plots, disturbance-dependence, measurement & crosshair plots): `hopper_plot()`, `item_plot()`, `plausible_values()` | Fife et al. (n.d., `flexplavaan`) |
| Simultaneous Q–Q confidence bands, global envelope tests (`rank`, `erl`, `cont`, `area`, `qdir`, `st`), combined & composite-hypothesis envelopes: `resid_qq()`, `item_plot()` | Myllymäki & Mrkvička (2024, `GET`), Myllymäki et al. (2017), Aldor-Noiman et al. (2013) |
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
- **Used in:** Local misfit/misspecification diagnostics alongside `resid_cor()`, `resid_corrplot()`, `resid_qq()`, `hopper_plot()`, `parameter_estimates()`.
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

---

## Optional / not yet downloaded

- **Bollen, K. A. (1989).** *Structural Equations with Latent Variables.* Wiley. *(Classic reference for LISREL matrix algebra, residual definitions, and delta-method derivations.)*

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
