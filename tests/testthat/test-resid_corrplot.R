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

test_that("every value of `type` gives a plot", {
  is_plot <- function(x) inherits(x, "recordedplot")
  fit    <- .fit_hs_cont()
  fit_mg <- .fit_hs_cont(group = "school")
  for (type in resid_types) {
    expect_true(is_plot(resid_corrplot(fit, type = type, record = TRUE)))
    rec <- resid_corrplot(fit_mg, type = type, record = TRUE)
    expect_named(rec, lavaan::lavInspect(fit_mg, "group.label"))
    expect_true(all(vapply(rec, is_plot, logical(1))))
    expect_null(resid_corrplot(fit, type = type))
  }
  skip_on_cran()
  for (type in resid_types) {
    for (order in c("original", "hclust")) {
      for (common_scale in c(TRUE, FALSE)) {
        expect_true(is_plot(resid_corrplot(.fit_hs_ord(), type = type, order = order,
                                           common_scale = common_scale, record = TRUE)))
        expect_true(is_plot(resid_corrplot(.fit_mixed(n = 300), type = type, order = order,
                                           common_scale = common_scale, record = TRUE)))
      }
    }
    rec <- resid_corrplot(suppressWarnings(.fit_mixed_mg(n = 400)), type = type, record = TRUE)
    expect_true(all(vapply(rec, is_plot, logical(1))))
  }
})
