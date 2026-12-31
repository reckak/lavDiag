#' Compare the fit of several models
#'
#' Puts the fit of two or more models side by side, for example of the models of a measurement
#' invariance analysis: global fit indices, the largest residual correlations, the differences from a
#' reference model, and the chi-square difference test for nested models. Models that cannot be compared,
#' for example because they were fitted to different cases, are an error.
#'
#' @param ... Two or more fitted `lavaan` objects. The names of the arguments are the names of the models in
#'   the table; for an argument without a name it is the expression, as in [lavaan::lavTestLRT()]. The rows
#'   of the table keep the order of the arguments. Not supported are multilevel models, models fitted
#'   with [lavaan::sam()] and `blavaan` models.
#' @param reference The model with which each model is compared: `"previous"` (default), the one before
#'   it, or `"first"`, the first one.
#'
#' @section Which models can be compared:
#' All models must have been fitted to the same data in the same way. The function stops with an error that
#' names the models if they differ in
#'
#' * the observed variables, or which of them are treated as ordered;
#' * the groups or the number of cases in them;
#' * the estimator, the test statistic, the treatment of missing values or the cluster variable;
#' * the mean structure (one model with it and another one without);
#' * the exogenous covariates that are treated as fixed (`fixed.x` and `conditional.x` of lavaan). The likelihood
#'   is then the one given these covariates, so AIC and BIC of `y ~ x` and `x ~ y` are not
#'   comparable. With `fixed.x = FALSE` in all models they are;
#' * the sample statistics (means, covariances, thresholds), although the number of cases is the same.
#'
#' To compare a model with one that omits a variable, keep the variable in both models and fix its
#' loadings or regressions to zero.
#'
#' @section Fit indices:
#' All models get the same variant of CFI, TLI and RMSEA, given in the column `variant`:
#'
#' * `"robust"` (`cfi.robust` etc. in [lavaan::fitMeasures()]) if lavaan can compute all three for every model;
#' * otherwise `"scaled"` (`cfi.scaled` etc.) if the models have a scaled test statistic;
#' * otherwise `"standard"`.
#'
#' For example, for ordinal items lavaan has no robust indices for models with equal thresholds, so a
#' comparison with such a model uses the scaled ones throughout. An index in this table can therefore
#' differ from the one that is reported for a single model.
#'
#' `chisq`, `df` and `p_value` are those of the scaled test if the models have one, whatever `variant` says, and
#' of the standard test otherwise. `srmr`, `aic` and `bic` have no variants. AIC and BIC are `NA` for estimators
#' without a likelihood, such as `"WLSMV"` and `"ULS"`.
#'
#' The function applies no cut-offs and does not say which model to choose.
#'
#' @section Local fit:
#' Global indices can hide a few large residuals. `max_abs_resid` and `n_resid_sig` summarize the residual
#' correlations of [resid_cor()] with its default arguments, over all groups. See [resid_cor()] for the
#' pairs behind them. `n_resid_sig` depends on the sample size, as every number of significant results does.
#'
#' If the residuals have no p-values, for example with `se = "bootstrap"`, `n_resid_sig` is `NA`, with a warning.
#' With `conditional.x = TRUE`, the default of lavaan for ordinal items with exogenous covariates, both
#' columns also cover the residuals of the slopes on the covariates (see *Models with covariates* in
#' [resid_cor()]). For large models the standard errors of the residuals take most of the time.
#'
#' @section Test of the difference:
#' [lavaan::lavTestNET()] checks whether one of the two models is nested in the other, and
#' [lavaan::lavTestLRT()] tests the difference.
#'
#' * For fits with the scaled tests of the estimators `"MLR"` and `"MLM"` the method is `"satorra.2000"`,
#'   which lavaan also uses for `"WLSMV"`, and not lavaan's default for these fits,
#'   `"satorra.bentler.2001"`. The result therefore differs from `lavTestLRT(fit1, fit2)` and is the
#'   same as `lavTestLRT(fit1, fit2, method = "satorra.2000")`. The scaling factor of the default can be
#'   far too small or negative. In simulations with heavy-tailed data the default rejected too many
#'   correct models. All other fits use lavaan's default. lavaan cannot compute `"satorra.2000"` for fits
#'   with both a cluster variable and sampling weights; the test is then `NA`, with a warning.
#' * It does not matter which of the two models is the more restricted one: `chisq_diff` and `df_diff` always
#'   belong to the more restricted model minus the other one. The differences `d_*` are always the model
#'   of the row minus its reference.
#' * With a scaled test, `chisq_diff` is not the difference of the two values in `chisq`.
#' * The test is `NA` if the models are not nested (`nested` is `FALSE`) or if they are equivalent
#'   (`nested` is `TRUE` and both have the same degrees of freedom).
#' * If lavaan cannot decide, `nested` and the test are `NA`, with a warning. The test is also `NA` with a
#'   warning if lavaan cannot compute it (another `method` of [lavaan::lavTestLRT()] may work), and for
#'   the estimators ULS and DWLS without a scaled test, whose statistic does not have a chi-square
#'   distribution.
#' * The p-values are not corrected for the number of comparisons.
#' * The chi-square difference grows with the sample size. In large samples, differences without practical
#'   importance are significant too.
#'
#' @return
#' A tibble with one row per model, in the order of the arguments. Columns:
#'
#' * `model`: name of the model.
#' * `npar`: number of free parameters.
#' * `chisq`, `df`, `p_value`: chi-square test of the model.
#' * `variant`: variant of the next three columns, `"robust"`, `"scaled"` or `"standard"`.
#' * `cfi`, `tli`, `rmsea`, `srmr`, `aic`, `bic`: fit indices of [lavaan::fitMeasures()].
#' * `max_abs_resid`: largest absolute residual correlation; with `conditional.x = TRUE`, the largest absolute
#'   residual of the correlations and the standardized slopes (see *Local fit*).
#' * `n_resid_sig`: number of these residuals that are significant (`p_adjusted < 0.05`, Holm's correction
#'   within each group).
#' * `d_cfi`, `d_tli`, `d_rmsea`, `d_srmr`, `d_aic`, `d_bic`, `d_max_abs_resid`: this model minus its reference.
#' * `nested`: is one of the two models nested in the other?
#' * `chisq_diff`, `df_diff`, `p_value_diff`: chi-square difference test between the model and its reference.
#'
#' The columns from `d_cfi` on are `NA` in the first row.
#'
#' @seealso [resid_cor()] and [hopper_plot()] for the residual correlations of one model,
#'   [modification_indices()] for changes that would improve it, [constraint_tests()] for the equality
#'   constraints behind a difference between two models, [lavaan::fitMeasures()],
#'   [lavaan::lavTestLRT()] and [lavaan::lavTestNET()]. The function `compareFit()` of the package
#'   semTools has a similar purpose, with more fit indices and without the residual correlations.
#'
#' @examples
#' # Measurement invariance across two schools
#' HS.model <- '
#'   textual =~ x4 + x5 + x6
#'   speed   =~ x7 + x8 + x9
#' '
#' d <- lavaan::HolzingerSwineford1939
#' configural <- lavaan::cfa(HS.model, data = d, group = "school")
#' metric     <- lavaan::cfa(HS.model, data = d, group = "school", group.equal = "loadings")
#' scalar     <- lavaan::cfa(HS.model, data = d, group = "school",
#'                           group.equal = c("loadings", "intercepts"))
#' fits <- compare_fit(configural, metric, scalar)
#' fits
#' fits[c("model", "cfi", "d_cfi", "chisq_diff", "df_diff", "p_value_diff")]
#'
#' \donttest{
#' # Each model compared with the first one
#' compare_fit(configural, metric, scalar, reference = "first")
#'
#' # Models that are not nested: no chi-square difference test, but AIC and BIC
#' three <- lavaan::cfa("visual  =~ x1 + x2 + x3
#'                       textual =~ x4 + x5 + x6
#'                       speed   =~ x7 + x8 + x9", data = d)
#' two   <- lavaan::cfa("f1 =~ x1 + x2 + x3 + x4
#'                       f2 =~ x5 + x6 + x7 + x8 + x9", data = d)
#' compare_fit("three factors" = three, "two factors" = two)[
#'   c("model", "aic", "bic", "max_abs_resid", "d_aic", "d_bic", "nested")
#' ]
#' }
#'
#' @export
compare_fit <- function(..., reference = c("previous", "first")) {

  fits <- list(...)
  names(fits) <- .cf_names(names(fits), as.list(substitute(list(...)))[-1L])
  reference <- match.arg(reference)
  .cf_check_models(fits)
  .cf_check_comparable(fits)

  n     <- length(fits)
  out   <- .cf_global(fits)
  local <- .cf_local(fits)
  out$max_abs_resid <- local$max_abs_resid
  out$n_resid_sig   <- local$n_resid_sig

  ref <- if (reference == "first") rep(1L, n) else c(1L, seq_len(n - 1L))
  for (v in c("cfi", "tli", "rmsea", "srmr", "aic", "bic", "max_abs_resid")) {
    d <- out[[v]] - out[[v]][ref]
    d[1L] <- NA_real_
    out[[paste0("d_", v)]] <- d
  }
  tibble::as_tibble(cbind(out, .cf_tests(fits, ref)))
}
