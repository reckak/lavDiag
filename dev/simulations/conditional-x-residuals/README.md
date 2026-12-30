# Residuals of models with a covariate, with `conditional.x = TRUE` and `FALSE`

## Question

When the study was run, `resid_cor()` and the plots of residuals did not support models fitted with
`conditional.x = TRUE` and recommended `conditional.x = FALSE` (`dev/decisions.md`, entry 63). They support them
since entry 65; the reference bands still need `conditional.x = FALSE`.

1. Does the recommendation work: are the standard errors that lavaan gives for the residuals with
   `conditional.x = FALSE` right, also for a covariate with two values, for which lavaan warns that the
   covariance matrix of the estimates is not positive definite?
2. Could lavDiag support `conditional.x = TRUE`: are the standard errors of `res.cov` and `res.slopes`
   right?

## Design

- One factor with four items (loadings .8, .7, .6 and .9, residual variances 1) and one covariate with
  the effect .5 on the factor; the fitted model is correct.
- Items ordinal (three categories, WLSMV) or continuous (ML); covariate normal or with two values
  (50/50); `conditional.x` `TRUE` or `FALSE` for the same data.
- 400 data sets of 500 cases per cell. Bentler residuals of `lavaan::lavResiduals()`: the 6 pairs of items
  and the 4 pairs of an item and the covariate (`res.slopes` with `conditional.x = TRUE`).
- One further data set of 2000 cases with ordinal items and a direct effect of .4 of the covariate on
  `y4`, which the model leaves out.

## Running it

From the repository root: `Rscript dev/simulations/conditional-x-residuals/run.R`. It uses lavaan only, not
lavDiag, and at most 8 processes. It took 2 minutes.

## Results

`summary.csv` has one row per cell and pair: `sd_resid`, the standard deviation of the residual over the data
sets; `mean_se`, the mean standard error of lavaan; `ratio`, the second divided by the first;
`rejected_05`, the share of data sets with a z-statistic beyond 1.96.

- With `conditional.x = FALSE` the ratio is between .929 and 1.076 and the share of rejections between .025
  and .073. For ordinal items and a covariate with two values: .940 to 1.037 and .033 to .073. The warning
  of lavaan is thus harmless for the residuals.
- With `conditional.x = TRUE` the ratio is between .927 and 1.080 and the share of rejections between .023
  and .073, for the pairs of items and for the slopes.
- One of the 400 data sets with ordinal items and a covariate with two values did not converge with
  `conditional.x = FALSE` (`n_converged`).
- The omitted direct effect (`direct_effect.csv`) gives the largest z-statistic for the pair of `y4` and the
  covariate: 6.4 for the slope with `conditional.x = TRUE`, 6.1 for the correlation with `FALSE`. The
  residual correlations of the items alone (`res.cov`) reach 3.9. A table of `res.cov` alone would
  leave out the residual that shows the cause.

## Limitations

One model, one sample size, one covariate and one group. A share of .05 from 400 data sets has a standard
error of .011.

## What is tracked

`run.R`, `summary.csv`, `direct_effect.csv` and this file.

## The stored run

2026-12-30, Windows 11, R 4.6.2, lavaan 0.7-4, 8 processes. The data sets have fixed seeds.
