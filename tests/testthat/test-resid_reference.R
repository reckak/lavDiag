# resid_reference(): the exported tables of the reference for the largest residual
# correlations (plot = "hopper") and for the Q-Q plot (plot = "qq"). The engines are tested
# in test-resid_reference_helpers.R and test-resid_qq_helpers.R; test-resid_qq.R compares
# the table for the Q-Q plot with the plot.

# Fits used by several tests, fitted once
.ref_cache <- new.env()
ref_fit <- function(nm) {
  if (is.null(.ref_cache[[nm]])) {
    .ref_cache[[nm]] <- switch(
      nm,
      ml     = .fit_hs_cont(),
      mlr    = .fit_hs_cont(estimator = "MLR"),
      fiml   = .fit_hs_cont(missing = "ml", n_miss = 30),
      mg     = .fit_hs_cont(group = "school", group.equal = "loadings"),
      mixed  = .fit_mixed(),
      ord    = .fit_hs_ord(),
      rescov = .fit_rescov()
    )
  }
  .ref_cache[[nm]]
}

ref_cols <- c("rank", "pair", "abs_cor", "median", "pointwise", "simultaneous", "p_value",
              "p_largest")
ref_cols_qq <- c("pair", "z", "expected", "median", "tail", "lower", "upper", "p_value")

# Observed part of the table against resid_cor(). The tolerance is needed for
# pairs without sampling variance only, whose residuals are set to exactly zero.
expect_observed <- function(ref, fit) {
  r   <- resid_cor(fit)
  key <- function(x) if ("group" %in% names(x)) paste(x$group, x$pair) else x$pair
  i   <- match(key(ref), key(r))
  expect_false(anyNA(i))
  expect_equal(ref$abs_cor, r$abs_cor[i], tolerance = 1e-6)
}

test_that("columns, order and types for a single group", {
  fit <- ref_fit("ml")
  x <- resid_reference(fit, n_draws = 200, seed = 1)
  expect_s3_class(x, "tbl_df")
  expect_named(x, ref_cols)
  expect_type(x$rank, "integer")
  expect_type(x$pair, "character")
  for (v in ref_cols[-(1:2)]) expect_type(x[[v]], "double")
  expect_identical(x$rank, 1:15)
  r <- resid_cor(fit)[1:15, ]
  expect_identical(x$pair, r$pair)
  expect_identical(x$abs_cor, r$abs_cor)
})

test_that("columns, order and types for several groups", {
  fit <- ref_fit("mg")
  x <- resid_reference(fit, n_max = 4, n_draws = 200, seed = 1)
  expect_named(x, c("group", ref_cols))
  # labels and type of resid_cor(), groups in the order of the fit
  expect_type(x$group, typeof(resid_cor(fit)$group))
  expect_identical(x$group, rep(c("Pasteur", "Grant-White"), each = 4))
  expect_identical(x$rank, rep(1:4, 2))
  r <- resid_cor(fit)
  for (g in unique(x$group)) {
    expect_identical(x$pair[x$group == g], r$pair[r$group == g][1:4])
    expect_identical(x$abs_cor[x$group == g], r$abs_cor[r$group == g][1:4])
  }
  # one joint test
  expect_length(unique(x$p_value), 1)
})

test_that("the table holds the values of .hopper_reference()", {
  same <- function(fit, ...) {
    x <- resid_reference(fit, ..., seed = 3)
    expect_identical(x, .hopper_reference(fit, ..., seed = 3)[names(x)])
  }
  same(ref_fit("ml"), n_draws = 200)
  same(ref_fit("ml"), n_max = 6, reference = "normal", level = 0.9, n_draws = 300)
  same(ref_fit("mg"), n_max = 6, level = 0.8, n_draws = 100)
  same(ref_fit("mlr"), n_draws = 200, information = "observed")
  skip_on_cran()
  # defaults: the robust reference, 95 percent, 15 ranks, expected information
  # (the number of draws is tested in test-resid_qq.R)
  expect_identical(
    resid_reference(ref_fit("mlr"), n_draws = 200, seed = 1),
    resid_reference(ref_fit("mlr"), 15, "robust", 0.95, 200, 1, "expected", "hopper")
  )
})

test_that("`plot = \"hopper\"` is the default", {
  skip_on_cran()
  for (nm in c("ml", "mg")) {
    fit <- ref_fit(nm)
    expect_identical(resid_reference(fit, n_draws = 100, seed = 1, plot = "hopper"),
                     resid_reference(fit, n_draws = 100, seed = 1))
  }
  expect_error(resid_reference(fit, plot = "none"), "should be one of")
})

test_that("`plot = \"qq\"`: one row per point of the Q-Q plot", {
  check <- function(x, r) {
    expect_s3_class(x, "tbl_df")
    for (v in c("pair", "tail")) expect_type(x[[v]], "character")
    for (v in setdiff(ref_cols_qq, c("pair", "tail"))) expect_type(x[[v]], "double")
    # the points: all pairs with the z-statistics of lavaan, from the lowest
    expect_identical(x$z, sort(r$z))
    expect_identical(x$z, r$z[match(x$pair, r$pair)])
    m <- nrow(r)
    k <- ceiling(m / 10)
    expect_equal(x$expected, stats::qnorm(stats::ppoints(m)))
    # limits for the lowest and the highest tenth of the points, the median for all
    expect_identical(x$tail, rep(c("lower", NA, "upper"), c(k, m - 2 * k, k)))
    expect_identical(is.na(x$lower), is.na(x$tail))
    expect_identical(is.na(x$upper), is.na(x$tail))
    expect_false(anyNA(x$median))
  }
  fit <- ref_fit("ml")
  x <- resid_reference(fit, n_draws = 200, seed = 1, plot = "qq")
  expect_named(x, ref_cols_qq)
  check(x, resid_cor(fit))
  expect_length(unique(x$p_value), 1)

  fit <- ref_fit("mg")
  x <- resid_reference(fit, n_draws = 200, seed = 1, plot = "qq")
  expect_named(x, c("group", ref_cols_qq))
  r <- resid_cor(fit)
  # labels and type of resid_cor(), groups in the order of the fit
  expect_type(x$group, typeof(r$group))
  expect_identical(x$group, rep(c("Pasteur", "Grant-White"), each = 36))
  for (g in unique(x$group)) check(x[x$group == g, ], r[r$group == g, ])
  # one joint test
  expect_length(unique(x$p_value), 1)
})

test_that("`plot = \"qq\"` returns the values of .resid_qq_reference()", {
  skip_on_cran()    # test-resid_qq.R compares the table with the plot
  same <- function(fit, ...) {
    x <- resid_reference(fit, ..., seed = 3, plot = "qq")
    expect_identical(x, .resid_qq_reference(fit, ..., seed = 3)[names(x)])
  }
  same(ref_fit("ml"), n_draws = 200)
  same(ref_fit("mg"), reference = "normal", level = 0.8, n_draws = 100)
  same(ref_fit("mlr"), n_draws = 200, information = "observed")
  for (nm in c("mixed", "ord", "rescov")) same(ref_fit(nm), n_draws = 100)
  # defaults
  expect_identical(
    resid_reference(ref_fit("mlr"), n_draws = 200, seed = 1, plot = "qq"),
    resid_reference(ref_fit("mlr"), 15, "robust", 0.95, 200, 1, "expected", "qq")
  )
})

test_that("`n_max` is not used with `plot = \"qq\"`", {
  skip_on_cran()
  fit <- ref_fit("ml")
  x   <- resid_reference(fit, n_draws = 50, seed = 1, plot = "qq")
  for (n_max in list(3, "a")) {
    expect_no_condition(y <- resid_reference(fit, n_max, n_draws = 50, seed = 1, plot = "qq"))
    expect_identical(y, x)
  }
})

test_that("`plot = \"qq\"` follows the rules of resid_qq() for `reference`", {
  # normal theory: available for the table of the largest residuals, not for this one
  mlr <- ref_fit("mlr")
  expect_s3_class(resid_reference(mlr, reference = "normal", n_draws = 20, seed = 1), "tbl_df")
  expect_error(resid_reference(mlr, reference = "normal", plot = "qq"),
               paste0("not available for the Q-Q plot of a model with robust standard errors.*",
                      "information = \"expected\", plot = \"qq\"\\)`\\.$"))
  skip_on_cran()
  fiml <- ref_fit("fiml")
  expect_error(resid_reference(fiml, reference = "normal", plot = "qq"),
               "Q-Q plot of a model fitted to data with missing values")
  # the MCAR warning
  expect_warning(resid_reference(fiml, n_draws = 20, seed = 1, plot = "qq"),
                 "missing completely at random", class = "lavdiag_mcar_warning")
  expect_no_warning(resid_reference(fiml, n_draws = 20, seed = 1, information = "observed",
                                    plot = "qq"))
})

test_that("`information` selects the limits, not the residuals", {
  skip_on_cran()
  fit <- ref_fit("mlr")
  x <- resid_reference(fit, n_draws = 1000, seed = 1)
  y <- resid_reference(fit, n_draws = 1000, seed = 1, information = "observed")
  observed <- c("rank", "pair", "abs_cor")
  expect_identical(x[observed], y[observed])
  # the limits belong to the standard errors of lavaan for information = "expected" and
  # for the MLR fit itself, of which the latter are larger for this fit
  se <- function(...) {
    unname(sum(lavaan::lavResiduals(.fit_hs_cont(estimator = "MLR", ...), type = "cor.bentler",
                                    se = TRUE, summary = FALSE)$cov.se^2))
  }
  expect_gt(se(), se(information = "expected"))
  expect_gt(mean(y$simultaneous), mean(x$simultaneous))
  expect_gt(mean(y$pointwise), mean(x$pointwise))
  # no effect for least squares
  expect_identical(resid_reference(ref_fit("ord"), n_draws = 200, seed = 1),
                   resid_reference(ref_fit("ord"), n_draws = 200, seed = 1,
                                   information = "observed"))
  expect_error(resid_reference(fit, reference = "normal", information = "observed"),
               "`information = \"observed\"` is not available with `reference = \"normal\"`")
  expect_error(resid_reference(fit, information = "default"), "should be one of")
})

test_that("missing values: a warning about MCAR with the expected information", {
  skip_on_cran()
  fit <- ref_fit("fiml")
  for (ref in c("robust", "normal")) {
    expect_warning(resid_reference(fit, reference = ref, n_draws = 20, seed = 1),
                   "missing completely at random", class = "lavdiag_mcar_warning")
  }
  expect_no_warning(resid_reference(fit, n_draws = 20, seed = 1, information = "observed"))
  expect_no_warning(resid_reference(ref_fit("mlr"), n_draws = 20, seed = 1))
})

test_that("limits, p-value and observed values are consistent", {
  skip_on_cran()
  # n_draws: (1 - level) * (n_draws + 1) is not a whole number, so that the
  # comparison of p_value with 1 - level does not depend on rounding
  check <- function(fit, level = 0.95, ...) {
    x <- resid_reference(fit, level = level, n_draws = 500, seed = 1, ...)
    expect_true(all(x$simultaneous >= x$pointwise))
    expect_true(all(x$pointwise >= x$median))
    expect_true(all(x$median >= 0))
    expect_length(unique(x$p_value), 1)
    expect_true(x$p_value[1] > 0 && x$p_value[1] <= 1)
    expect_identical(any(x$abs_cor > x$simultaneous), x$p_value[1] <= 1 - level)
    expect_observed(x, fit)
    x
  }
  for (nm in c("ml", "mg", "mixed", "ord", "rescov")) check(ref_fit(nm))
  check(ref_fit("ml"), reference = "normal")
  check(ref_fit("mixed"), level = 0.8)
  expect_equal(nrow(check(ref_fit("mixed"), n_max = 1)), 1)
  expect_equal(nrow(check(ref_fit("mg"), n_max = 1)), 2)
  # more ranks than pairs: all pairs
  expect_equal(nrow(check(ref_fit("mixed"), n_max = 100)), 15)
  x <- check(ref_fit("mg"), n_max = 100)
  expect_equal(as.integer(table(x$group)), c(36, 36))
})

test_that("the p-value separates a misspecified from a correct model", {
  # data with a residual correlation of 0.5 between r1 and r2
  wrong <- lavaan::cfa("F =~ r1 + r2 + r3 + r4", .make_rescov_data(),
                       ordered = paste0("r", 1:4), estimator = "WLSMV")
  x <- resid_reference(wrong, n_draws = 500, seed = 1)
  expect_lt(x$p_value[1], 0.01)
  expect_gt(x$abs_cor[1], x$simultaneous[1])
  x <- resid_reference(ref_fit("rescov"), n_draws = 500, seed = 1)
  expect_gt(x$p_value[1], 0.05)
  expect_true(all(x$abs_cor <= x$simultaneous))
  # data simulated from a model of this form
  expect_gt(resid_reference(ref_fit("mixed"), n_draws = 500, seed = 1)$p_value[1], 0.05)
})

test_that("`seed` makes the tables reproducible and leaves the session's RNG alone", {
  skip_on_cran()
  fit <- ref_fit("mixed")
  for (plot in c("hopper", "qq")) {
    ref <- function(seed = NULL) resid_reference(fit, n_draws = 200, seed = seed, plot = plot)
    withr::local_seed(5)
    before <- .Random.seed
    a <- ref(1)
    expect_identical(ref(1), a)
    expect_false(identical(ref(2)$median, a$median))
    expect_identical(.Random.seed, before)
    b <- ref()
    expect_false(identical(.Random.seed, before))
    set.seed(5)
    expect_identical(ref(), b)
  }
})

test_that("a model fitted to a covariance matrix has the normal-theory reference only", {
  s   <- stats::cov(.hs_cont()[paste0("x", 1:9)])
  fit <- lavaan::cfa(.model_hs_ord, sample.cov = s, sample.nobs = 301)
  expect_error(resid_reference(fit), "raw data.*Use `resid_reference\\(fit, reference = \"normal\"")
  # and it is that of the same model fitted to the data
  x <- resid_reference(fit, reference = "normal", n_draws = 2000, seed = 1)
  y <- resid_reference(ref_fit("ml"), reference = "normal", n_draws = 2000, seed = 1)
  expect_identical(x$pair, y$pair)
  expect_equal(x$abs_cor, y$abs_cor, tolerance = 1e-5)
  # Monte Carlo error: about 1 percent
  expect_equal(x$pointwise, y$pointwise, tolerance = 0.1)
})

test_that("unsupported models and invalid arguments are errors", {
  expect_error(resid_reference(lm(x1 ~ x2, .hs_cont())), "must be a fitted lavaan")
  expect_error(resid_reference(.fit_cont()), "zero degrees of freedom")
  expect_error(resid_reference(.fit_hs_cont(estimator = "GLS")), "estimator \"GLS\"")
  expect_error(resid_reference(ref_fit("ord"), reference = "normal"), "categorical indicators")
  fit <- ref_fit("mixed")
  expect_error(resid_reference(fit, reference = "none"), "should be one of")
  expect_error(resid_reference(fit, n_max = 0), "`n_max` must be")
  expect_error(resid_reference(fit, level = 95), "`level` must be")
  expect_error(resid_reference(fit, n_draws = 10), "at least 19")
  expect_error(resid_reference(fit, seed = "a"), "`seed` must be")
})
