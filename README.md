# lavDiag

**Diagnostics and Visualization for Latent Variable Models**

---

## Overview

**lavDiag** extends the [`lavaan`](https://lavaan.ugent.be/) ecosystem with a suite of
diagnostic, visualization, and empirical-fit tools for latent variable models
(CFA, SEM, and related frameworks). It provides fast, parallel-safe computation
of factor scores, model-based predictions, and empirical versus model fit curves
for both continuous and ordinal indicators.

All functions are designed to work seamlessly with single-group and multi-group
models, returning tidy `tibble` outputs ready for plotting or downstream analysis.

---

## Key Features

* 🔹 **Tidy factor scores**
  `factor_scores()` — factor scores from `lavaan::lavPredict()` in one table with the same
  columns for every model, re-scoring of extreme ML scores of ordinal models, optional parallel scoring.

* 🔹 **Plausible values**
  `plausible_values()` — random draws from the posterior distribution of the latent variables
  given each case's responses, for continuous, ordinal and mixed indicators.

* 🔹 **Augmentation and diagnostics**
  `augment()` — attaches model predictions, residuals, SEs, and CIs to observed data.

* 🔹 **Model-based grids**
  `prepare()` — generates smooth latent grids and model-based item curves for continuous,
  ordinal, and mixed indicators.

* 🔹 **Empirical vs. model item curves**
  `item_data()` + `item_plot()` — compare model-implied and empirical (GAM-based) curves
  with metrics like R², RMSE, and MAE, fitted to factor scores or to plausible values
  (`scores = "pv"`, pooled over the draws).

* 🔹 **Fit of single items**
  `item_fit()` — a test for every item of whether its responses follow the item curve of the model,
  with p-values from simulated datasets to which the model is fitted again, and the RMSD as the size
  of the misfit. `item_fit_plot()` shows where an item deviates, with a band from the same datasets.

* 🔹 **Fit of single persons**
  `person_fit()` — a test for every person of whether their answers contradict each other according to the
  model, for example because of careless answers. Persons with similar factor scores are compared.
  `refit = TRUE` fits the model again without the conspicuous persons, who distort the estimates.
  `person_fit_plot()` shows their answers next to those that the model expects, for a few persons in detail
  or for many in an overview, or all persons in a scatter plot of unusual answers against extreme factor scores.

* 🔹 **Precision of scores**
  `score_precision()` — how precisely a factor score and the sum or mean of the items measure at each value of the
  factor: standard error, information and conditional reliability, and the reliability of both scores as a whole.
  `score_precision_plot()` shows the standard errors, on request with a second axis for the reliability or the information.

* 🔹 **Residual diagnostics**

  * `resid_cor()` — extract residual correlations
  * `resid_corrplot()` — visualize residual correlation matrices
  * `resid_qq()` — Q–Q plots of residual z-statistics, optionally with a reference band for the
    tails under a correct model
  * `hopper_plot()` — largest absolute residual correlations, optionally with a reference band
    that shows how large they would be under a correct model
  * `resid_reference()` — the numbers behind the band of either plot as a table, with the p-value of
    a joint test and, for the largest residuals, that of the largest one alone

* 🔹 **Modification indices**

  * `modification_indices()` — modification indices and expected parameter changes from lavaan as a
    tibble, with p-values corrected for multiple testing, confidence limits, power and a decision
    for each parameter
  * `modification_plot()` — the largest indices, or the largest standardized expected changes with
    their confidence intervals

* 🔹 **Tests of equality constraints**

  * `constraint_tests()` — a score test for every set of parameters that the model holds equal, for
    example loadings and intercepts across groups, with p-values corrected for multiple testing and
    the values that the parameters are expected to have if they were free. `free` tests several sets
    together or releases parameters in single groups; `refit = TRUE` also fits the released models and
    compares them with the original one
  * `constraint_plot()` — the tests with the smallest p-values, or how far each group is expected to be
    from the common estimate

* 🔹 **Interactive plots**
  `hopper_plot()`, `modification_plot()`, `constraint_plot()`, `resid_qq()` and `person_fit_plot()` with
  `interactive = TRUE` — HTML widgets with names, labels and the statistics of a point, or the probabilities
  of the answers of a person, in a tooltip (needs the package ggiraph).

* 🔹 **Model summaries and estimates**
  `model_info()` and `parameter_estimates()` — consistent schema for metadata and estimates.

* 🔹 **Comparison of models**
  `compare_fit()`: global fit indices and the largest residual correlations of several models in one
  table, with the differences from a reference model and chi-square difference tests for nested models.

* 🔹 **CFA visualization**

  * `plot_cfa()` — clean diagrams using `visNetwork`
  * `plot_cfa_mi()` — the same diagram with the modification indices as additional lines, the tests of
    equality constraints on the lines of the equal parameters, and controls that fade or hide each of them

---

## Installation

### From GitHub

```r
# install.packages("remotes")
remotes::install_github("reckak/lavDiag")
```

### From CRAN (once accepted)

```r
install.packages("lavDiag")
```

---

## Quick Example

```r
library(lavaan)
library(lavDiag)

# Example CFA
HS.model <- '
  visual  =~ x1 + x2 + x3
  textual =~ x4 + x5 + x6
  speed   =~ x7 + x8 + x9
'

fit <- cfa(HS.model, data = HolzingerSwineford1939, meanstructure = TRUE)

# Augment observed data with model predictions and residuals
aug <- augment(fit)

# Compute and visualize item-level empirical fit
it <- item_data(fit)
item_plot(it)

# Test the fit of single items (simulates datasets and fits the model to each of them)
fit_items <- item_fit(fit, seed = 1)
fit_items
item_fit_plot(fit_items)

# Persons whose answers do not fit the model
fit_persons <- person_fit(fit, seed = 1)
head(fit_persons[order(fit_persons$p_value), ])
person_fit_plot(fit_persons)
person_fit_plot(fit_persons, type = "overview")
person_fit_plot(fit_persons, type = "scatter")

# Precision of factor scores and sum scores over the factor (flat lines for continuous items as here)
precision <- score_precision(fit)
score_precision_plot(precision, secondary = "reliability")

# Residual correlation plot
resid_corrplot(fit, type = "cor.bentler")

# Largest residual correlations against those expected under a correct model
hopper_plot(fit, reference = "robust", seed = 1)
resid_reference(fit, seed = 1)
```

---

## Parallelization

`item_data()`, `item_fit()`, `person_fit()` and `prepare()` use [`future`](https://cran.r-project.org/package=future)
and [`furrr`](https://cran.r-project.org/package=furrr) backends; choose the backend with their
`plan` and `workers` arguments or with `future::plan()`. `factor_scores()` uses the parallel
scoring built into `lavaan::lavPredict()` and has a `workers` argument. No function starts more
local workers than `parallelly::availableCores()` allows. For `plan = "cluster"`,
pass an existing cluster object to `cluster` and manage its size and lifetime yourself.

---

## Dependencies

Core dependencies include:

* `lavaan` (0.7-4 or later), `dplyr`, `tidyr`, `purrr`, `tibble`
* `future`, `furrr`, `mgcv`, `corrplot`, `ggplot2`, `visNetwork`

All functions use consistent tidy-style output and `rlang`-safe programming.

---

## Contributing

Issues, pull requests, and feedback are welcome!

* 📬 **Report bugs:** [GitHub Issues](https://github.com/reckak/lavDiag/issues)
* 💡 **Feature requests:** open an issue or start a discussion

---

## Citation

Run `citation("lavDiag")` for the citation of your installed version.

> Rečka, K. (2026). *lavDiag: Latent Variable Models Diagnostics* (R package version 0.2.0).
> [https://github.com/reckak/lavDiag](https://github.com/reckak/lavDiag)

---

## Acknowledgment

This work was supported by the Czech Science Foundation (GACR), project no. GA26-22982S 
(*Advancing the Psychometrics of Reverse-Coded Items*).

---

## License

MIT License © 2025 [Karel Rečka](mailto:reckak@muni.cz)
