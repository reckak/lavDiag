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
