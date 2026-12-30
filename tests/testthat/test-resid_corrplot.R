test_that("resid_corrplot records a plot object", {
  fit <- .fit_mixed(n = 100)
  rec <- resid_corrplot(fit, type = "cor.bentler", order = "hclust", record = TRUE)
  expect_true(inherits(rec, "recordedplot"))
})

test_that("resid_corrplot handles multi-group with common_scale", {
  fit <- .fit_mixed_mg(n = 200)
  rec <- resid_corrplot(fit, type = "cor.bentler", common_scale = TRUE, record = TRUE)
  expect_true(inherits(rec, "recordedplot") || is.list(rec))
})

test_that("only the residuals are requested from lavaan, and these are plotted", {
  drawn <- list()
  local_mocked_bindings(
    corrplot.mixed = function(corr, ...) drawn[[length(drawn) + 1L]] <<- corr,
    .package = "corrplot"
  )
  for (fit in list(.fit_hs_cont(), .fit_hs_cont(group = "school"))) {
    drawn <- list()
    calls <- residual_calls(resid_corrplot(fit, type = "cor"))
    expect_length(calls, 1)
    for (a in c("se", "zstat", "summary")) expect_identical(calls[[1]][[a]], FALSE)
    # lavaan's default call, with z-statistics and summary
    x <- lavaan::lavResiduals(fit, type = "cor")
    if (lavaan::lavInspect(fit, "ngroups") == 1L) x <- list(x)
    expect_identical(drawn, unname(lapply(x, function(g) as.matrix(g$cov))))
  }
})

test_that("conditional.x = TRUE: the residuals given the covariates are plotted, and the title says so", {
  skip_on_cran()
  drawn <- list()
  testthat::local_mocked_bindings(
    corrplot.mixed = function(corr, title, ...) drawn[[length(drawn) + 1L]] <<- list(corr, title),
    .package = "corrplot"
  )
  model <- "visual =~ x1 + x2 + x3 + x4\nvisual ~ ageyr"
  one <- lavaan::sem(model, .hs_cont(), conditional.x = TRUE)
  two <- lavaan::sem(model, .hs_cont(), conditional.x = TRUE, group = "school")
  resid_corrplot(one)
  resid_corrplot(two)
  x <- lavaan::lavResiduals(one, type = "cor.bentler", summary = FALSE)
  y <- lavaan::lavResiduals(two, type = "cor.bentler", summary = FALSE)
  expect_equal(drawn[[1]], list(as.matrix(x$res.cov), "Residuals given ageyr"))
  expect_equal(drawn[[3]], list(as.matrix(y[[2]]$res.cov), "Grant-White: Residuals given ageyr"))
})

test_that("fits with bootstrap standard errors can be plotted", {
  fit <- withr::with_seed(1, suppressWarnings(.fit_hs_cont(se = "bootstrap", bootstrap = 5)))
  expect_s3_class(resid_corrplot(fit, record = TRUE), "recordedplot")
  # lavaan has no standard errors for their residuals; they used to be requested
  skip_on_cran()
  expect_error(lavaan::lavResiduals(fit), "bootstrap")
})

test_that("every value of `type` draws the residuals of lavaan of that type", {
  drawn <- list()
  is_corr <- logical(0)
  local_mocked_bindings(
    corrplot.mixed = function(corr, ...) {
      drawn[[length(drawn) + 1L]] <<- corr
      is_corr[[length(is_corr) + 1L]] <<- list(...)$is.corr
    },
    .package = "corrplot"
  )
  fits <- list(.fit_hs_cont(model = model_hs_equal_var), .fit_hs_cont(group = "school"))
  for (type in resid_types) {
    for (fit in fits) {
      drawn <- list()
      is_corr <- logical(0)
      calls <- residual_calls(resid_corrplot(fit, type = type))
      expect_length(calls, 1)
      expect_identical(calls[[1]]$type, type)
      x <- lavaan::lavResiduals(fit, type = type)
      if (lavaan::lavInspect(fit, "ngroups") == 1L) x <- list(x)
      expect_identical(drawn, unname(lapply(x, function(g) as.matrix(g$cov))))
      # residual covariances are not drawn as correlations
      expect_identical(is_corr, rep(type != "raw", length(x)))
    }
  }
  # the types differ for the first fit, so the drawn matrices are not all the same
  bentler <- lavaan::lavResiduals(fits[[1]], type = "cor.bentler")$cov
  raw     <- lavaan::lavResiduals(fits[[1]], type = "raw")$cov
  expect_gt(max(abs(bentler - raw)), 0.05)
})

test_that("ordinal, mixed and multi-group models are plotted", {
  skip_on_cran()
  is_plot <- function(x) inherits(x, "recordedplot")
  for (fit in list(.fit_hs_ord(), .fit_mixed(n = 300))) {
    expect_true(is_plot(resid_corrplot(fit, order = "original", common_scale = TRUE, record = TRUE)))
    expect_true(is_plot(resid_corrplot(fit, order = "hclust", common_scale = FALSE, record = TRUE)))
  }
  fit <- .fit_hs_cont(group = "school")
  rec <- resid_corrplot(fit, type = "raw", record = TRUE)
  expect_named(rec, lavaan::lavInspect(fit, "group.label"))
  expect_true(all(vapply(rec, is_plot, logical(1))))
  expect_null(resid_corrplot(.fit_hs_cont()))
})
