test_that("resid_cor returns residual correlation table with cor and z/se", {
  fit1 <- .fit_cont(n = 60)
  r1 <- resid_cor(fit1)
  expect_s3_class(r1, "data.frame")
  expect_true(all(c("pair","cor") %in% names(r1)))
  expect_true(any(c("z","se") %in% names(r1)))

  fit2 <- .fit_ord(n = 100)
  r2 <- resid_cor(fit2)
  expect_s3_class(r2, "data.frame")
  expect_true(all(c("pair","cor") %in% names(r2)))
  expect_true(any(c("z","se") %in% names(r2)))
})

test_that("the values are those of lavaan's default call, which adds a summary", {
  same <- function(fit, type) {
    x <- suppressWarnings(lavaan::lavResiduals(fit, type = type, se = TRUE))
    r <- resid_cor(fit, type = type)
    if ("group" %in% names(r)) {
      labels <- lavaan::lavInspect(fit, "group.label")
    } else {
      x <- list(x)
      r$group <- labels <- "1"
    }
    for (g in seq_along(labels)) {
      expect_true("summary" %in% names(x[[g]]))
      rg <- r[r$group == labels[g], ]
      ij <- cbind(rg$v1, rg$v2)
      p  <- nrow(x[[g]]$cov)
      expect_equal(nrow(rg), p * (p - 1) / 2)
      expect_equal(rg$cor, unclass(x[[g]]$cov)[ij], tolerance = 1e-12)
      expect_equal(rg$se, unclass(x[[g]]$cov.se)[ij], tolerance = 1e-12)
      expect_equal(rg$z, unclass(x[[g]]$cov.z)[ij], tolerance = 1e-12)
      expect_false(anyNA(rg$z))
    }
  }
  same(.fit_hs_cont(), "cor.bentler")
  same(.fit_hs_cont(group = "school"), "cor")
  skip_on_cran()
  for (type in c("cor.bentler", "cor")) {
    same(.fit_hs_ord(), type)
    same(.fit_mixed(), type)
    same(.fit_hs_cont(missing = "ml", n_miss = 30), type)
    same(.fit_hs_cont(estimator = "MLR", missing = "ml", n_miss = 30, group = "school"), type)
  }
})

test_that("the summary of lavaan is not computed", {
  for (fit in list(.fit_hs_cont(), .fit_hs_cont(group = "school"))) {
    calls <- residual_calls(resid_cor(fit))
    expect_length(calls, 1)
    expect_identical(calls[[1]]$summary, FALSE)
    expect_identical(calls[[1]]$se, TRUE)
  }
})

test_that(".resid_cor_table(se = FALSE) returns the same residuals without standard errors", {
  for (fit in list(.fit_hs_cont(estimator = "MLR"), .fit_hs_cont(group = "school"))) {
    r <- resid_cor(fit)
    calls <- residual_calls(x <- .resid_cor_table(fit, "cor.bentler", se = FALSE))
    expect_identical(x, r[setdiff(names(r), c("se", "z"))])
    expect_length(calls, 1)
    for (a in c("se", "zstat", "summary")) expect_identical(calls[[1]][[a]], FALSE)
  }
})
