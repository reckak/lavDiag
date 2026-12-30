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

# resid_cor(fit, type) against lavaan's default call of the same type, which adds a summary:
# residuals, standard errors and z-statistics of every pair in every group
same <- function(fit, type) {
  x <- suppressWarnings(lavaan::lavResiduals(fit, type = type, se = TRUE))
  r <- resid_cor(fit, type = type)
  expect_named(r, c("v1", "v2", "pair", "cor", "abs_cor", "se", "z", "p_value", "p_adjusted",
                    if (lavaan::lavInspect(fit, "ngroups") > 1L) "group"))
  expect_identical(r$abs_cor, abs(r$cor))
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

test_that(".resid_cor_table(se = FALSE) returns the same residuals without standard errors", {
  skip_on_cran()
  for (fit in list(.fit_hs_cont(estimator = "MLR"), .fit_hs_cont(group = "school"))) {
    r <- resid_cor(fit)
    calls <- residual_calls(x <- .resid_cor_table(fit, "cor.bentler", se = FALSE))
    expect_identical(x, r[setdiff(names(r), c("se", "z", "p_value", "p_adjusted"))])
    expect_length(calls, 1)
    for (a in c("se", "zstat", "summary")) expect_identical(calls[[1]][[a]], FALSE)
  }
})

# p-values -----------------------------------------------------------------------------

# Holm's step-down correction by hand
holm <- function(p) {
  o <- order(p)
  pmin(1, cummax((length(p) - seq_along(p) + 1) * p[o]))[order(o)]
}

test_that("p_value is the two-sided normal p-value of z, p_adjusted the one after Holm", {
  r <- resid_cor(.fit_hs_cont())
  expect_equal(r$p_value, 2 * (1 - stats::pnorm(abs(r$z))), tolerance = 1e-8)
  expect_equal(r$p_adjusted, holm(r$p_value), tolerance = 1e-12)
  # the correction makes a difference in this model
  expect_gt(sum(r$p_value < 0.05), sum(r$p_adjusted < 0.05))
  expect_gt(sum(r$p_adjusted < 0.05), 0)
})

test_that("in multi-group models each group is corrected separately", {
  r <- resid_cor(.fit_hs_cont(group = "school"))
  for (g in unique(r$group)) {
    i <- r$group == g
    expect_equal(sum(i), 36)
    expect_equal(r$p_adjusted[i], holm(r$p_value[i]), tolerance = 1e-12)
  }
  # not one correction over all groups
  expect_true(any(abs(r$p_adjusted - holm(r$p_value)) > 1e-4))
})

test_that("every method of stats::p.adjust() works and changes only p_adjusted", {
  fit <- .fit_hs_cont()
  r <- resid_cor(fit)
  expect_identical(resid_cor(fit, p_adjust = "holm"), r)
  for (method in stats::p.adjust.methods) {
    x <- resid_cor(fit, p_adjust = method)
    expect_equal(x$p_adjusted, stats::p.adjust(r$p_value, method), tolerance = 1e-12)
    expect_identical(x[names(x) != "p_adjusted"], r[names(r) != "p_adjusted"])
  }
  expect_identical(resid_cor(fit, p_adjust = "none")$p_adjusted, r$p_value)
  expect_error(resid_cor(fit, p_adjust = "tukey"), "should be one of")
})

test_that("p-values of missing and absent z-statistics", {
  x <- tibble::tibble(z = c(3, NA, 1), group = "a")
  p <- .resid_cor_p_values(x, "bonferroni")
  # a missing z is not a test
  expect_equal(p$p_adjusted, c(2, NA, 2) * p$p_value)
  expect_identical(is.na(p$p_value), c(FALSE, TRUE, FALSE))
  expect_named(p, c("z", "p_value", "p_adjusted", "group"))
  expect_identical(.resid_cor_p_values(x["group"], "holm"), x["group"])
})

test_that("a residual that is zero by construction has a p-value of 1", {
  skip_on_cran()
  # uncorrelated factors with three indicators each: the pairs within a factor are saturated
  fit <- .fit_hs_cont(model = "visual =~ x1 + x2 + x3\ntextual =~ x4 + x5 + x6\nvisual ~~ 0*textual")
  r <- resid_cor(fit)
  zero <- r$pair %in% c("x1-x2", "x1-x3", "x2-x3", "x4-x5", "x4-x6", "x5-x6")
  expect_equal(r$p_value[zero], rep(1, 6), tolerance = 1e-4)
  expect_equal(r$p_adjusted, holm(r$p_value), tolerance = 1e-12)
})

# Values of `type` ---------------------------------------------------------------------

test_that("resid_cor() and resid_corrplot() take the documented values of `type`", {
  expect_identical(eval(formals(resid_cor)$type), resid_types)
  expect_identical(eval(formals(resid_corrplot)$type), resid_types)
  # the default is the first value; every value is kept as it is
  expect_identical(.resid_type(resid_types), "cor.bentler")
  for (type in resid_types) expect_identical(.resid_type(type), type)
  # the beginning of exactly one value is completed, as by match.arg()
  expect_identical(.resid_type("r"), "raw")
  expect_identical(.resid_type("cor.be"), "cor.bentler")
})

test_that("every value of `type` gives the residuals of lavaan of that type", {
  for (type in resid_types) {
    same(.fit_hs_cont(model = model_hs_equal_var), type)
    same(.fit_hs_cont(group = "school"), type)
  }
})

test_that("the residuals are those of lavaan for every kind of model", {
  skip_on_cran()
  # `type` is only passed on to lavaan, so that one type for each model is enough
  same(.fit_hs_ord(), "cor.bentler")
  same(.fit_hs_ord(parameterization = "theta"), "raw")
  same(.fit_mixed(), "cor")
  same(suppressWarnings(.fit_mixed_mg(n = 400)), "cor.bentler")
  same(.fit_hs_cont(missing = "ml", n_miss = 30), "cor.bollen")
  same(.fit_hs_cont(estimator = "MLR", missing = "ml", n_miss = 30, group = "school"),
       "cor.bentler")
})

test_that("the types are the residuals that the help page describes", {
  fit   <- .fit_hs_cont(model = model_hs_equal_var)
  S     <- unclass(lavaan::lavInspect(fit, "sampstat")$cov)
  Sigma <- unclass(lavaan::lavInspect(fit, "implied")$cov)
  sd_obs <- sqrt(diag(S))
  by_hand <- list(
    # both matrices divided by the observed standard deviations
    cor.bentler = (S - Sigma) / tcrossprod(sd_obs),
    # each matrix as a correlation matrix of its own
    cor.bollen  = stats::cov2cor(S) - stats::cov2cor(Sigma),
    raw         = S - Sigma
  )
  r <- lapply(stats::setNames(nm = resid_types), function(type) {
    x <- resid_cor(fit, type = type)
    x[order(x$pair), ]
  })
  for (type in names(by_hand)) {
    ij <- cbind(r[[type]]$v1, r[[type]]$v2)
    expect_equal(r[[type]]$cor, by_hand[[type]][ij], tolerance = 1e-10)
  }
  # this model does not reproduce the observed variances, so the three types differ
  expect_gt(max(abs(r$cor.bentler$cor - r$cor.bollen$cor)), 0.05)
  expect_gt(max(abs(r$cor.bentler$cor - r$raw$cor)), 0.05)
  expect_gt(max(abs(r$cor.bollen$cor - r$raw$cor)), 0.05)
})

test_that("`type = \"cor\"` is the Bollen type, and the Bentler type with mimic = \"EQS\"", {
  fit <- .fit_hs_cont(model = model_hs_equal_var)
  expect_identical(resid_cor(fit, type = "cor"), resid_cor(fit, type = "cor.bollen"))
  expect_false(identical(resid_cor(fit, type = "cor"), resid_cor(fit, type = "cor.bentler")))

  eqs <- .fit_hs_cont(model = model_hs_equal_var, mimic = "EQS")
  expect_identical(resid_cor(eqs, type = "cor"), resid_cor(eqs, type = "cor.bentler"))
  expect_false(identical(resid_cor(eqs, type = "cor"), resid_cor(eqs, type = "cor.bollen")))
})

test_that("for ordinal items the three types are the same residuals", {
  skip_on_cran()
  # also with free scales in the second group: lavaan's model-implied matrix of ordinal
  # items is a correlation matrix under both parameterizations
  invariant <- function(parameterization) {
    suppressWarnings(.fit_hs_ord(parameterization = parameterization, group = "school",
                                 group.equal = c("loadings", "thresholds")))
  }
  fits <- list(.fit_hs_ord(), .fit_hs_ord(parameterization = "theta"),
               invariant("delta"), invariant("theta"))
  for (fit in fits) {
    r <- lapply(c("cor.bentler", "cor.bollen", "raw"), function(type) resid_cor(fit, type = type))
    expect_equal(r[[2]], r[[1]], tolerance = 1e-10)
    expect_equal(r[[3]], r[[1]], tolerance = 1e-10)
  }
})

test_that("the values of `type` that lavaan never accepted are an error of lavDiag", {
  fit <- .fit_hs_cont()
  for (type in c("cor.sample", "cov", "cov.sample")) {
    for (f in list(resid_cor, resid_corrplot)) {
      calls <- residual_calls(msg <- tryCatch(f(fit, type = type), error = conditionMessage))
      # lavaan is not asked, the message names the value and the values that work
      expect_length(calls, 0)
      expect_match(msg, paste0("`type = \"", type, "\"` is no longer a value"), fixed = TRUE)
      expect_match(msg, "never worked", fixed = TRUE)
      expect_match(msg, "one of \"cor.bentler\", \"cor.bollen\", \"cor\" or \"raw\"", fixed = TRUE)
      # "raw" is recommended for "cov" only: the other two have no counterpart in lavaan
      expect_identical(grepl("Use `type = \"raw\"`", msg, fixed = TRUE), type == "cov")
    }
  }
  expect_error(resid_cor(fit, type = "cov"), class = "rlang_error")

  # the reason: lavaan itself has no such types
  skip_on_cran()
  for (type in c("cor.sample", "cov", "cov.sample")) {
    expect_error(lavaan::lavResiduals(fit, type = type), "unknown argument for type")
  }
})

test_that("any other value of `type` is an error that names the argument", {
  fit <- .fit_hs_cont()
  for (f in list(resid_cor, resid_corrplot)) {
    expect_error(f(fit, type = "pearson"), "`type` must be one of .*, not \"pearson\"")
    # the beginning of two values
    expect_error(f(fit, type = "cor."), "`type` must be one of .*, not \"cor[.]\"")
    expect_error(f(fit, type = "COR"), "`type` must be one of")
    expect_error(f(fit, type = c("cor", "raw")), "`type` must be one of")
    expect_error(f(fit, type = NA_character_), "`type` must be one of")
    expect_error(f(fit, type = 1), "`type` must be one of")
    expect_error(f(fit, type = NULL), "`type` must be one of")
  }
})

test_that("the rows are in the order that the help page describes", {
  r <- resid_cor(.fit_hs_cont())
  expect_identical(order(-r$abs_cor), seq_len(nrow(r)))
  expect_false(identical(order(r$pair), seq_len(nrow(r))))

  # groups by label, not in the order of the model; the largest residuals first in each
  fit <- .fit_hs_cont(group = "school")
  labels <- lavaan::lavInspect(fit, "group.label")
  expect_identical(labels, c("Pasteur", "Grant-White"))
  mg <- resid_cor(fit)
  expect_identical(unique(mg$group), c("Grant-White", "Pasteur"))
  for (g in labels) {
    a <- mg$abs_cor[mg$group == g]
    expect_identical(order(-a), seq_along(a))
  }
})

# Residuals of the model `fit` (one group) with conditional.x = TRUE by hand, from the observed and the
# implied moments: list with the matrices `cov` and `slopes`
rc_conditional <- function(fit, raw = FALSE) {
  obs <- lapply(lavaan::lavInspect(fit, "sampstat"), unclass)
  imp <- lapply(lavaan::fitted(fit), unclass)
  s_y <- if (raw) 1 + 0 * diag(obs$res.cov) else sqrt(diag(obs$res.cov))
  s_x <- if (raw) 1 + 0 * diag(obs$cov.x) else sqrt(diag(obs$cov.x))
  list(cov    = (obs$res.cov - imp$res.cov) / outer(s_y, s_y),
       slopes = (obs$res.slopes - imp$res.slopes) * outer(1 / s_y, s_x))
}

test_that("conditional.x = TRUE: residuals given the covariates and residuals of the slopes", {
  model <- "visual =~ x1 + x2 + x3 + x4\nvisual ~ ageyr + sex"
  items <- paste0("x", 1:4)
  # the default of lavaan for ordinal items with covariates
  ord <- lavaan::sem(model, .hs_ord(), ordered = items)
  expect_true(lavaan::lavInspect(ord, "options")$conditional.x)
  fits <- list(ord, lavaan::sem(model, .hs_cont(), conditional.x = TRUE))
  for (fit in fits) for (type in c("cor.bentler", "raw")) {
    r    <- resid_cor(fit, type = type)
    hand <- rc_conditional(fit, raw = type == "raw")
    expect_identical(as.vector(table(r$kind)), c(6L, 8L))
    a <- r[r$kind != "slope", ]
    expect_equal(a$cor, hand$cov[cbind(a$v1, a$v2)], tolerance = 1e-6)
    b <- r[r$kind == "slope", ]    # the names are in alphabetical order: ageyr, sex, x1, ...
    expect_equal(b$cor, hand$slopes[cbind(b$v2, b$v1)], tolerance = 1e-6)

    x <- lavaan::lavResiduals(fit, type = type, se = TRUE, summary = FALSE)
    expect_equal(b$se, unclass(x$res.slopes.se)[cbind(b$v2, b$v1)])
    expect_equal(a$z, unclass(x$res.cov.z)[cbind(a$v1, a$v2)])
    expect_equal(b$z, b$cor / b$se)
    expect_equal(r$p_adjusted, stats::p.adjust(r$p_value, "holm"))
    expect_false(is.unsorted(-r$abs_cor))
  }
  expect_setequal(resid_cor(ord, "raw")$kind, c("covariance", "slope"))
  # the column is there only for these models
  expect_false("kind" %in% names(resid_cor(.fit_hs_cont())))
})

test_that("conditional.x = TRUE: several groups, and the plots", {
  skip_on_cran()
  withr::local_pdf(NULL)
  model <- "visual =~ x1 + x2 + x3 + x4\nvisual ~ ageyr"
  sem   <- function(...) lavaan::sem(model, .hs_ord(), ordered = paste0("x", 1:4), ...)
  fit <- sem(group = "school")
  r   <- resid_cor(fit)
  x   <- lavaan::lavResiduals(fit, type = "cor.bentler", summary = FALSE)
  for (g in names(x)) {
    s <- r[r$group == g & r$kind == "slope", ]
    expect_equal(s$cor, unclass(x[[g]]$res.slopes)[cbind(s$v2, s$v1)])
    expect_equal(s$z, unclass(x[[g]]$res.slopes.z)[cbind(s$v2, s$v1)])
  }

  # both plots show all rows and say what they are
  for (fit in list(fit, sem())) {
    r <- resid_cor(fit)
    p <- hopper_plot(fit, n_max = 20)
    expect_setequal(p$data$abs_cor, r$abs_cor)
    expect_match(p$labels$caption, "Residuals given ageyr; pairs with a covariate: standardized slopes")
    expect_match(p$labels$y, "or slope")
    p <- resid_qq(fit)
    expect_setequal(p$data$z, r$z)
    expect_match(p$labels$caption, "Residuals given ageyr")
  }
  # the tooltips do not call a slope a correlation
  tip <- .resid_tooltip(r, r, "holm", NULL, FALSE)
  expect_identical(grepl("res.\u00a0slope", tip, fixed = TRUE), r$kind == "slope")

  # no reference; the advice of the error works
  for (f in list(resid_qq, hopper_plot, resid_reference)) {
    expect_error(f(fit, reference = "robust"), "refit the model with `conditional.x = FALSE`")
  }
  fit <- sem(conditional.x = FALSE)
  expect_s3_class(hopper_plot(fit, reference = "robust", n_draws = 200, seed = 1), "ggplot")
  expect_null(resid_qq(fit)$labels$caption)
})
