# Fits that several tests need, each computed once
cf_cache <- new.env()
cf_fit <- function(name) {
  if (is.null(cf_cache[[name]])) {
    school <- function(...) .fit_hs_cont(group = "school", ...)
    ordinal <- function(...) .fit_hs_ord(group = "school", ...)
    cf_cache[[name]] <- switch(
      name,
      configural     = school(),
      metric         = school(group.equal = "loadings"),
      scalar         = school(group.equal = c("loadings", "intercepts")),
      mlr_configural = school(estimator = "MLR"),
      mlr_metric     = school(group.equal = "loadings", estimator = "MLR"),
      ord_configural = ordinal(),
      ord_thresholds = ordinal(group.equal = "thresholds"),
      ord_loadings   = ordinal(group.equal = c("thresholds", "loadings")),
      three          = .fit_hs_cont(),
      orthogonal     = .fit_hs_cont(orthogonal = TRUE),
      two            = .fit_hs_cont("f1 =~ x1 + x2 + x3 + x4\nf2 =~ x5 + x6 + x7 + x8 + x9")
    )
  }
  cf_cache[[name]]
}

cf_test_cols <- c("chisq_diff", "df_diff", "p_value_diff")

# Fit measures of lavaan in the columns of the table, with a suffix for the indices and the test
expect_measures <- function(r, i, fit, index = "", test = "") {
  fm <- unclass(suppressWarnings(lavaan::fitMeasures(fit)))
  expect_equal(
    unname(unlist(r[i, c("npar", "chisq", "df", "p_value", "cfi", "tli", "rmsea", "srmr", "aic", "bic")])),
    as.numeric(fm[c("npar", paste0(c("chisq", "df", "pvalue"), test),
                    paste0(c("cfi", "tli", "rmsea"), index), "srmr", "aic", "bic")]),
    tolerance = 1e-10
  )
}

# The test of two models by lavaan
expect_lrt <- function(r, i, fit1, fit0, method = "default") {
  lrt <- lavaan::lavTestLRT(fit1, fit0, method = method)
  expect_equal(unname(unlist(r[i, cf_test_cols])),
               as.numeric(unlist(lrt[2, c("Chisq diff", "Df diff", "Pr(>Chisq)")])), tolerance = 1e-10)
}

test_that("ML: values of fitMeasures(), lavTestLRT() and resid_cor()", {
  r <- compare_fit(configural = cf_fit("configural"), metric = cf_fit("metric"))
  expect_identical(class(r), c("tbl_df", "tbl", "data.frame"))
  expect_named(r, c("model", "npar", "chisq", "df", "p_value", "variant", "cfi", "tli", "rmsea", "srmr",
                    "aic", "bic", "max_abs_resid", "n_resid_sig", "d_cfi", "d_tli", "d_rmsea", "d_srmr",
                    "d_aic", "d_bic", "d_max_abs_resid", "nested", cf_test_cols))
  expect_identical(r$model, c("configural", "metric"))
  expect_identical(r$variant, rep("standard", 2))
  expect_measures(r, 1, cf_fit("configural"))
  expect_measures(r, 2, cf_fit("metric"))
  expect_identical(r$nested, c(NA, TRUE))
  expect_lrt(r, 2, cf_fit("configural"), cf_fit("metric"))
  resid <- resid_cor(cf_fit("metric"))
  expect_equal(r$max_abs_resid[2], max(resid$abs_cor))
  expect_identical(r$n_resid_sig[2], sum(resid$p_adjusted < 0.05))
  for (v in c("cfi", "tli", "rmsea", "srmr", "aic", "bic", "max_abs_resid")) {
    expect_equal(r[[paste0("d_", v)]], c(NA, diff(r[[v]])))
  }
})

test_that("MLR: robust indices with the scaled test", {
  r <- compare_fit(cf_fit("mlr_configural"), cf_fit("mlr_metric"))
  expect_identical(r$variant, rep("robust", 2))
  expect_measures(r, 1, cf_fit("mlr_configural"), ".robust", ".scaled")
  expect_measures(r, 2, cf_fit("mlr_metric"), ".robust", ".scaled")
  expect_lrt(r, 2, cf_fit("mlr_configural"), cf_fit("mlr_metric"), method = "satorra.2000")
})

test_that("WLSMV: scaled indices for all models if one has no robust ones", {
  expect_silent(r <- compare_fit(cf_fit("ord_configural"), cf_fit("ord_loadings")))
  expect_identical(r$variant, rep("scaled", 2))
  expect_measures(r, 1, cf_fit("ord_configural"), ".scaled", ".scaled")
  expect_measures(r, 2, cf_fit("ord_loadings"), ".scaled", ".scaled")
  expect_lrt(r, 2, cf_fit("ord_configural"), cf_fit("ord_loadings"))
})

test_that("rows keep the order given, and `reference` chooses the model to compare with", {
  skip_on_cran()
  m <- list(scalar = cf_fit("scalar"), metric = cf_fit("metric"), configural = cf_fit("configural"))
  previous <- do.call(compare_fit, m)
  first    <- do.call(compare_fit, c(m, reference = "first"))
  expect_identical(previous$model, names(m))
  expect_identical(first[1:14], previous[1:14])
  # from the restricted to the free model: the test keeps its sign, the differences do not
  expect_lrt(previous, 2, m$metric, m$scalar)
  expect_lrt(previous, 3, m$configural, m$metric)
  expect_lrt(first, 3, m$configural, m$scalar)
  expect_identical(first$df_diff, c(NA, 6, 12))
  expect_equal(first$d_cfi, c(NA, first$cfi[2:3] - first$cfi[1]))
  expect_gt(first$d_cfi[3], 0)
})

test_that("no difference test for models that are not nested or are equivalent", {
  skip_on_cran()
  expect_silent(r <- compare_fit(cf_fit("three"), cf_fit("two")))
  expect_identical(r$nested, c(NA, FALSE))
  expect_true(all(is.na(r[cf_test_cols])))
  expect_equal(r$d_aic[2], stats::AIC(cf_fit("two")) - stats::AIC(cf_fit("three")))
  # equal thresholds of items with three categories are no restriction
  expect_silent(r <- compare_fit(cf_fit("ord_configural"), cf_fit("ord_thresholds")))
  expect_identical(r$nested, c(NA, TRUE))
  expect_true(all(is.na(r[cf_test_cols])))
  # lavaan does not check ordinal models with another order of the variables
  one <- .fit_hs_ord("visual =~ x1 + x2 + x3 + x4")
  other <- .fit_hs_ord("visual =~ x1 + x3 + x2 + x4")
  expect_warning(r <- compare_fit(one, other), "`one` and `other`.*different variable order")
  expect_identical(r$nested, c(NA, NA))
})

test_that("saturated models", {
  skip_on_cran()
  model <- "visual =~ %sx1 + %sx2 + %sx3"
  sat <- .fit_hs_cont(gsub("%s", "", model), estimator = "MLR")
  equal <- .fit_hs_cont(gsub("%s", "a*", model), estimator = "MLR")
  expect_silent(r <- compare_fit(sat, equal))
  expect_equal(r$max_abs_resid[1], 0, tolerance = 1e-6)
  expect_identical(r$n_resid_sig[1], 0L)
  expect_identical(r$variant, rep("robust", 2))
  expect_lrt(r, 2, sat, equal, method = "satorra.2000")
})

test_that("a test or p-values that lavaan cannot compute are NA with its message", {
  skip_on_cran()
  # lavaan has no Gamma matrix for clustered data with sampling weights
  d <- .hs_cont()
  d$cluster <- rep(1:43, each = 7)
  d$weight  <- 1 + d$sex / 4
  one <- "visual =~ x1 + x2 + x3 + x4"
  fit <- function(model) {
    suppressWarnings(lavaan::cfa(model, d, estimator = "MLR", cluster = "cluster", sampling.weights = "weight"))
  }
  free <- fit(paste0(one, "\nx1 ~~ x4"))
  restricted <- fit(one)
  w <- testthat::capture_warnings(r <- compare_fit(free, restricted))
  expect_match(w, "`free` and `restricted`.*no chi-square difference test.*sampling weights", all = FALSE)
  expect_identical(r$nested[2], TRUE)
  expect_true(all(is.na(r[cf_test_cols])))
  # with lavaan's default method the scaling factor of these data is negative
  d <- withr::with_seed(63, as.data.frame(matrix(stats::rt(360, 3), 60)) + stats::rt(60, 3))
  one <- "f =~ V1 + V2 + V3 + V4 + V5 + V6"
  free <- lavaan::cfa(paste0(one, "\nV1 ~~ V2"), d, estimator = "MLR")
  restricted <- lavaan::cfa(one, d, estimator = "MLR")
  expect_lrt(compare_fit(free, restricted), 2, free, restricted, method = "satorra.2000")

  # the statistic of ULS without a scaled test is not chi-square distributed
  uls <- .fit_hs_cont(estimator = "ULS")
  uls0 <- .fit_hs_cont(estimator = "ULS", orthogonal = TRUE)
  expect_warning(r <- compare_fit(uls, uls0), "ULS.*does not have a chi-square distribution")
  expect_true(all(is.na(r[cf_test_cols])))
  expect_true(all(is.na(r[c("aic", "bic")])))

  boot <- suppressWarnings(.fit_hs_cont(se = "bootstrap", bootstrap = 5))
  w <- testthat::capture_warnings(r <- compare_fit(a = boot, b = boot))
  expect_length(w, 1)
  expect_match(w, "`a`, `b`: `n_resid_sig` is NA.*bootstrap")
  expect_identical(r$n_resid_sig, c(NA_integer_, NA_integer_))
  expect_equal(r$max_abs_resid[1], max(resid_cor(cf_fit("three"))$abs_cor), tolerance = 1e-6)

  covariate <- lavaan::sem("visual =~ x1 + x2 + x3\nvisual ~ ageyr", .hs_cont(), conditional.x = TRUE)
  r <- compare_fit(a = covariate, b = covariate)
  expect_equal(r$max_abs_resid[1], max(resid_cor(covariate)$abs_cor))
  expect_identical(r$n_resid_sig[1], sum(resid_cor(covariate)$p_adjusted < 0.05))
})

test_that("models that are not comparable are errors", {
  hs <- cf_fit("three")
  expect_error(compare_fit(hs, b = .fit_hs_cont("visual =~ x1 + x2 + x3")), "observed variables.*`hs`: x4")
  expect_error(compare_fit(hs, b = lavaan::cfa(.model_hs_ord, .hs_cont()[-1, ])),
               "number of cases.*`hs`: 301; `b`: 300")

  skip_on_cran()
  differ <- function(..., pattern) expect_error(compare_fit(...), pattern)
  differ(hs, .fit_hs_ord(), pattern = "ordered")
  differ(hs, cf_fit("configural"), pattern = "groups")
  differ(hs, .fit_hs_cont(estimator = "GLS"), pattern = "estimator.*ML.*GLS")
  differ(hs, .fit_hs_cont(estimator = "MLR"), pattern = "test statistic.*same estimator and test")
  differ(hs, .fit_hs_cont(missing = "ml"), pattern = "missing values")
  differ(hs, .fit_hs_cont(meanstructure = TRUE), pattern = "mean structure")
  mlr <- .fit_hs_cont(estimator = "MLR")
  clustered <- suppressWarnings(lavaan::cfa(.model_hs_ord, .hs_cont(), cluster = "agemo"))
  differ(mlr, clustered, pattern = "cluster")
  # the same moments, but one value of a variable moved to another case
  d <- .hs_cont()
  d$x9[1:2] <- d$x9[2:1]
  differ(hs, b = lavaan::cfa(.model_hs_ord, d), pattern = "different data.*`b`.*`hs`")
  # the likelihood given x2 and the one given x1
  path <- function(model, ...) lavaan::sem(model, .hs_cont(), ...)
  differ(a = path("x1 ~ x2 + x3"), b = path("x2 ~ x1 + x3"), pattern = "fixed.*`a`: x2; `b`: x1")
  r <- compare_fit(a = path("x1 ~ x2 + x3", fixed.x = FALSE), b = path("x2 ~ x1 + x3", fixed.x = FALSE))
  expect_equal(r$d_aic[2], 0, tolerance = 1e-6)
})

test_that("the order of the variables in the syntax does not matter", {
  skip_on_cran()
  model <- "speed =~ x9 + x8 + x7\ntextual =~ x6 + x5 + x4\nvisual =~ x3 + x2 + x1"
  fiml <- function(...) .fit_hs_cont(..., missing = "ml", n_miss = 30)
  expect_silent(r <- compare_fit(a = fiml(), b = fiml(model)))
  expect_identical(r$nested[2], TRUE)
  expect_equal(r$d_aic[2], 0, tolerance = 1e-3)
})

test_that("names of the models and invalid arguments", {
  hs <- cf_fit("three")
  expect_error(compare_fit(hs), "two or more")
  expect_error(compare_fit(hs, hs), "different names.*`hs`")
  expect_error(compare_fit(hs, b = 1), "Model `b`.*lavaan")
  expect_error(compare_fit(hs, cf_fit("two"), reference = "last"), "should be one of")

  skip_on_cran()
  r <- compare_fit(hs, "not correlated" = cf_fit("orthogonal"), cf_fit("two"))
  expect_identical(r$model, c("hs", "not correlated", "cf_fit(\"two\")"))
  expect_error(compare_fit(hs, b = lavaan::sam(.model_hs_ord, .hs_cont())), "`b`.*sam\\(\\)")
  none <- .fit_hs_cont(test = "none")
  expect_error(compare_fit(a = none, b = none), "test = \"none\"")
})
