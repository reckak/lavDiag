# lavDiag reference sources

Map of methodological articles, books and technical notes stored locally in
`sources/`. The `sources/` directory is listed in `.gitignore` and
`.Rbuildignore`, so copyrighted PDFs and large books stay out of Git and out of
built package tarballs, while this index stays tracked in the repository.

## Conventions

- **File naming:** `<firstauthor>_<year>_<short-topic>.pdf` (lowercase ASCII,
  e.g. `muthen_2002_categorical_webnote4.pdf`, `wood_2017_gam_2ed.pdf`).
- **Keeping the map in sync:** Whenever you download a file into `sources/`,
  update its status to `[x]`, fill in the exact filename, and add the key
  pages, sections or equations worth returning to.
- **Usage in code/docs:** Cite exact equations or section numbers when adding
  statistical formulas or defaults in `R/` and `dev/architecture.md`.

## Quick lookup by lavDiag topic

| Topic / lavDiag functions | Primary sources |
|---|---|
| Ordinal CFA parameterization (`delta` vs. `theta`, $\Delta$, $\tau$, $\theta_{jj}$): `ordinal_helpers.R`, `augment()`, `prepare()` | Muthén & Asparouhov (2002), Muthén (1984), Millsap & Yun-Tein (2004) |
| Factor scores (ML/Bartlett, Regression, EBM, SEs, extreme patterns, `transform = TRUE`): `factor_scores()` | Muthén (1998–2004, App. 11), Estabrook & Neale (2013), Skrondal & Laake (2001), Grice (2001), ten Berge et al. (1999) |
| `lavaan` matrix representation (LISREL), `lavInspect()`, `lavPredict()`, `lavResiduals()` | Rosseel (2012), Bollen (1989) |
| Empirical GAM curves (`mgcv::gam`, `ocat`, `betar`, REML/LAML, `k`, `edf`, CIs): `item_data()`, `item_plot()` | Wood (2017), Wood, Pya & Säfken (2016), Smithson & Verkuilen (2006) |
| Nonparametric vs. parametric item curves and item-fit discrepancies: `item_data()`, `item_plot()` | Ramsay (1991), Douglas & Cohen (2001) |
| Separation in binary/ordinal models & non-finite ML estimates: `.gam_separation()`, `.fs_correct_extremes()` | Albert & Anderson (1984) |
| Residual correlations (`cor.bentler`, `cor`, z-stats, local vs. global fit): `resid_cor()`, `resid_corrplot()`, `resid_qq()`, `hopper_plot()` | Maydeu-Olivares (2017), Maydeu-Olivares & Shi (2017), Kline (2023), Saris et al. (2009), Chen & Thissen (1997) |
| CFA–IRT equivalence (GRM / 2PL, thresholds and discrimination) | Kamata & Bauer (2008), Forero & Maydeu-Olivares (2009) |

---

## Priority 1: Core methods (download first)

### [ ] Muthén & Asparouhov (2002) — Categorical outcomes, Delta vs. Theta
- **File:** `sources/` *(not downloaded yet)*
- **Citation:** Muthén, B., & Asparouhov, T. (2002). *Latent Variable Analysis with Categorical Outcomes: Multiple-Group and Growth Modeling in Mplus.* Mplus Web Note No. 4.
- **Used in:** `R/ordinal_helpers.R`, `augment()`, `prepare()`.
- **What to find here:**
  - Underlying response variable $y^*$, threshold model, scale factors $\Delta$.
  - Exact relationship between `delta` and `theta` parameterizations, residual variances $\theta_{jj} = \Delta_j^{-2} - [\Lambda (I - B)^{-1} \Psi (I - B)^{-T} \Lambda']_{jj}$.
  - Multi-group identification constraints for categorical indicators.
- **Key pages / equations:** *(add after downloading)*

### [ ] Muthén (1998–2004) — Mplus Technical Appendices
- **File:** `sources/` *(not downloaded yet)*
- **Citation:** Muthén, B. O. (1998–2004). *Mplus Technical Appendices.* Los Angeles, CA: Muthén & Muthén.
- **Used in:** `factor_scores()`, `R/factor_scores_helpers.R`.
- **What to find here:**
  - Appendix 11 (*Estimation of Factor Scores*): closed-form continuous scores vs. iterative ML / MAP (EBM) estimation for categorical indicators, matching `lavaan::lavPredict()`.
- **Key pages / equations:** *(add after downloading)*

### [ ] Rosseel (2012) — lavaan paper & technical docs
- **File:** `sources/` *(not downloaded yet)*
- **Citation:** Rosseel, Y. (2012). lavaan: An R Package for Structural Equation Modeling. *Journal of Statistical Software*, 48(2), 1–36.
- **Used in:** Package-wide (`model_info()`, `augment()`, `resid_cor()`, `factor_scores()`).
- **What to find here:**
  - `lavaan` LISREL matrix notation, parameter table conventions, estimators (ML, WLSMV/DWLS), `lavInspect()`, `lavPredict()`, `lavResiduals()`.
- **Key pages / equations:** *(add after downloading)*

### [ ] Wood (2017) — Generalized Additive Models (2nd ed.)
- **File:** `sources/` *(not downloaded yet)*
- **Citation:** Wood, S. N. (2017). *Generalized Additive Models: An Introduction with R* (2nd ed.). Chapman & Hall/CRC.
- **Used in:** `item_data()`, `R/item_data_helpers.R`, `item_plot()`.
- **What to find here:**
  - Thin-plate regression splines, basis dimension `k`, effective degrees of freedom `edf`, REML smoothness selection.
  - Link-scale prediction standard errors (`predict.gam(..., se.fit = TRUE)`), Bayesian posterior covariance and confidence bands.
- **Key pages / equations:** *(add after downloading)*

### [ ] Wood, Pya & Säfken (2016) — Extended GAM families (`ocat`, `betar`)
- **File:** `sources/` *(not downloaded yet)*
- **Citation:** Wood, S. N., Pya, N., & Säfken, B. (2016). Smoothing Parameter and Model Selection for General Smooth Models. *Journal of the American Statistical Association*, 111(516), 1548–1563.
- **Used in:** `item_data()`, `R/item_data_helpers.R`.
- **What to find here:**
  - Extended non-exponential families in `mgcv`, specifically ordered categorical (`ocat`) and Beta (`betar`) regression.
  - Laplace approximate marginal likelihood (LAML) and `gam.fit4` optimization behavior.
- **Key pages / equations:** *(add after downloading)*

### [ ] Maydeu-Olivares (2017) & Maydeu-Olivares & Shi (2017) — SEM residual effect sizes
- **File:** `sources/` *(not downloaded yet)*
- **Citation:**
  - Maydeu-Olivares, A. (2017). Assessing the Size of Model Misfit in Structural Equation Models. *Psychometrika*, 82(3), 533–558.
  - Maydeu-Olivares, A., & Shi, D. (2017). Effect Sizes of Model Misfit in Structural Equation Models: Standardized Residual Covariances and Residual Correlations. *Methodology*, 13(Suppl 1), 23–30.
- **Used in:** `resid_cor()`, `resid_corrplot()`, `resid_qq()`, `hopper_plot()`.
- **What to find here:**
  - Definitions and asymptotic SEs of standardized residual covariances, Bentler correlation residuals (`cor.bentler`), and z-statistics.
  - Local vs. global fit evaluation; why inspecting largest residual correlations complements SRMR/CRMR.
- **Key pages / equations:** *(add after downloading)*

---

## Priority 2: Specific methodological problems addressed by lavDiag

### [ ] Smithson & Verkuilen (2006) — Beta regression for bounded scales
- **File:** `sources/` *(not downloaded yet)*
- **Citation:** Smithson, M., & Verkuilen, J. (2006). A better lemon squeezer? Maximum-likelihood regression with beta-distributed dependent variables. *Psychological Methods*, 11(1), 54–71.
- **Used in:** `item_data()` (`fam_cont = mgcv::betar(link = "logit")`), `.sv01()` in `R/item_data_helpers.R`.
- **What to find here:**
  - Squeezing transformation `(y * (n - 1) + 0.5) / n` mapping $[0, 1]$ into $(0, 1)$ for Beta regression on bounded psychological items.
- **Key pages / equations:** *(add after downloading)*

### [ ] Ramsay (1991) & Douglas & Cohen (2001) — Nonparametric vs. parametric item curves
- **File:** `sources/` *(not downloaded yet)*
- **Citation:**
  - Ramsay, J. O. (1991). Kernel smoothing approaches to nonparametric item characteristic curve estimation. *Psychometrika*, 56(4), 611–630.
  - Douglas, J., & Cohen, A. (2001). Nonparametric item response function estimation for assessing parametric model fit. *Applied Psychological Measurement*, 25(3), 234–243.
- **Used in:** Conceptual foundation for `item_data()` and `item_plot()`.
- **What to find here:**
  - Estimating empirical item curves nonparametrically and measuring their discrepancy against parametric model-implied curves.
- **Key pages / equations:** *(add after downloading)*

### [ ] Skrondal & Laake (2001) & Grice (2001) — Factor score methods and regression bias
- **File:** `sources/` *(not downloaded yet)*
- **Citation:**
  - Skrondal, A., & Laake, P. (2001). Regression among factor scores. *Psychometrika*, 66(4), 563–575.
  - Grice, J. W. (2001). Computing and evaluating factor scores. *Psychological Methods*, 6(4), 430–450.
- **Used in:** `factor_scores()`, `item_data()` (regressing items on estimated factor scores).
- **What to find here:**
  - Bartlett/ML vs. regression factor scores, factor-score indeterminacy, attenuation/bias when factor scores are used as predictors in downstream models.
- **Key pages / equations:** *(add after downloading)*

### [ ] Estabrook & Neale (2013) & ten Berge et al. (1999) — Missing data & moment-preserving scores
- **File:** `sources/` *(not downloaded yet)*
- **Citation:**
  - Estabrook, R., & Neale, M. (2013). A Comparison of Factor Score Estimation Methods in the Presence of Missing Data: Reliability and an Application to Nicotine Dependence. *Multivariate Behavioral Research*, 48(1), 1–27.
  - ten Berge, J. M. F., Krijnen, W. P., Wansbeek, T. J., & Shapiro, A. (1999). Some new results on correlation-preserving factor scores prediction methods. *Linear Algebra and its Applications*, 289(1–3), 311–318.
- **Used in:** `factor_scores()` (missing data behavior, `transform = TRUE`).
- **What to find here:**
  - Factor-score reliability under missing data; closed-form linear transformations preserving model-implied factor covariances/correlations.
- **Key pages / equations:** *(add after downloading)*

### [ ] Albert & Anderson (1984) — Separation in logistic/categorical regression
- **File:** `sources/` *(not downloaded yet)*
- **Citation:** Albert, J. A., & Anderson, J. A. (1984). On the existence of maximum likelihood estimates in logistic regression models. *Biometrika*, 71(1), 1–10.
- **Used in:** `.gam_separation()` (`R/item_data_helpers.R`), `.fs_correct_extremes()` (`R/factor_scores_helpers.R`).
- **What to find here:**
  - Complete and quasi-complete separation, monotone likelihood, and non-existence of finite ML estimates.
- **Key pages / equations:** *(add after downloading)*

---

## Priority 3: Reference textbooks and broader context

### [ ] Muthén (1984) — General SEM with continuous, binary and ordinal indicators
- **File:** `sources/` *(not downloaded yet)*
- **Citation:** Muthén, B. (1984). A general structural equation model with dichotomous, ordered categorical, and continuous latent variable indicators. *Psychometrika*, 49(1), 115–132.
- **Used in:** Mixed continuous + ordinal indicator framework (`augment()`, `prepare()`).
- **What to find here:** Three-stage WLS/WLSMV estimation and joint latent-response formulation for mixed indicator types.
- **Key pages / equations:** *(add after downloading)*

### [ ] Millsap & Yun-Tein (2004) — Multi-group ordinal invariance
- **File:** `sources/` *(not downloaded yet)*
- **Citation:** Millsap, R. E., & Yun-Tein, J. (2004). Assessing factorial invariance in ordered-categorical measures. *Multivariate Behavioral Research*, 39(3), 479–515.
- **Used in:** Multi-group ordinal models in `ordinal_helpers.R`, `augment()`, `prepare()`.
- **What to find here:** Identification rules for thresholds, scale factors and residual variances across groups.
- **Key pages / equations:** *(add after downloading)*

### [ ] Kamata & Bauer (2008) & Forero & Maydeu-Olivares (2009) — Categorical CFA and IRT
- **File:** `sources/` *(not downloaded yet)*
- **Citation:**
  - Kamata, A., & Bauer, D. J. (2008). A Note on the Relation Between Factor Analytic and Item Response Theory Models. *Structural Equation Modeling*, 15(1), 136–153.
  - Forero, C. G., & Maydeu-Olivares, A. (2009). Estimation of IRT graded response models: Limited versus full information methods. *Psychological Methods*, 14(3), 275–299.
- **Used in:** Relating ordinal CFA item curves and thresholds to GRM/2PL IRT curves.
- **What to find here:** Conversion formulas between CFA loadings/thresholds and IRT discrimination/difficulty; limited- vs. full-information estimation trade-offs.
- **Key pages / equations:** *(add after downloading)*

### [ ] Bollen (1989) & Kline (2023) — General SEM reference textbooks
- **File:** `sources/` *(not downloaded yet)*
- **Citation:**
  - Bollen, K. A. (1989). *Structural Equations with Latent Variables.* Wiley.
  - Kline, R. B. (2023). *Principles and Practice of Structural Equation Modeling* (5th ed.). Guilford Press.
- **Used in:** General SEM notation, delta-method derivations, local fit assessment workflow.
- **What to find here:** LISREL matrix algebra and residual definitions (Bollen); applied local fit diagnostics and correlation residual guidelines (Kline).
- **Key pages / equations:** *(add after downloading)*

### [ ] Saris, Satorra & van der Veld (2009) & Chen & Thissen (1997) — Local misspecification & LID
- **File:** `sources/` *(not downloaded yet)*
- **Citation:**
  - Saris, W. E., Satorra, A., & van der Veld, W. M. (2009). Testing Structural Equation Models or Detection of Misspecifications? *Structural Equation Modeling*, 16(4), 561–582.
  - Chen, W.-H., & Thissen, D. (1997). Local dependence indexes for item pairs using item response theory. *Journal of Educational and Behavioral Statistics*, 22(3), 265–289.
- **Used in:** Future extensions of residual / local dependence diagnostics.
- **What to find here:** Power-informed misspecification detection (EPC/MI); item-pair local dependence indices for categorical items.
- **Key pages / equations:** *(add after downloading)*

---

## Template for adding new sources

Copy this block into the appropriate section and add a row to the Quick lookup
table above if it introduces a new topic:

```markdown
### [x] Author (Year) — Short title
- **File:** `sources/<firstauthor>_<year>_<short-topic>.pdf`
- **Citation:** Full bibliographic reference (include DOI/ISBN if available).
- **Used in:** Relevant `lavDiag` functions or `R/` files.
- **What to find here:**
  - Bullet summary of methods, derivations or diagnostics covered.
- **Key pages / equations:** e.g. pp. 12–15, Eq. (4)–(7).
```
