# Fits that several tests need, each computed once
mi_cache <- new.env()
mi_fit <- function(name) {
  if (is.null(mi_cache[[name]])) {
    mi_cache[[name]] <- switch(
      name,
      ml     = .fit_hs_cont(),
      mlr    = .fit_hs_cont(estimator = "MLR"),
      wlsmv  = .fit_hs_ord(),
      groups = .fit_hs_cont(group = "school")
    )
  }
  mi_cache[[name]]
}

mi_columns <- c("lhs", "op", "rhs", "mi", "mi_scaled", "epc", "epc_se", "epc_lower", "epc_upper",
                "sepc_lv", "sepc_all", "sepc_nox", "p_value", "p_adjusted", "delta", "power",
                "decision")
# Columns that need the distribution of the index
mi_tested <- c("epc_se", "epc_lower", "epc_upper", "p_value", "p_adjusted", "power")

# One label per parameter, the same for x1 ~~ x4 and x4 ~~ x1
mi_key <- function(lhs, op, rhs) {
  swap <- op == "~~" & lhs > rhs
  paste0(ifelse(swap, rhs, lhs), op, ifelse(swap, lhs, rhs))
}

# Indices and p-values against the univariate score tests of lavaan::lavTestScore()
expect_score_tests <- function(fit, scaled) {
  r <- modification_indices(fit)
  u <- lavaan::lavTestScore(fit, add = paste0(r$lhs, r$op, r$rhs))$uni
  part <- strsplit(u$lhs, "(?<=[a-z0-9])(?=[=~])|(?<=~)(?=[a-z0-9])", perl = TRUE)
  part <- do.call(rbind, part)
  k <- match(mi_key(r$lhs, r$op, r$rhs), mi_key(part[, 1], part[, 2], part[, 3]))
  expect_false(anyNA(k))
  expect_lt(max(abs(r$mi - u$X2[k])), 5e-4)
  if (scaled) {
    expect_lt(max(abs(r$mi_scaled - u$X2.scaled[k])), 5e-4)
    expect_lt(max(abs(r$p_value - u$p.value.scaled[k])), 5e-4)
    # the two indices differ, so the test shows which one is used
    expect_gt(max(abs(r$mi - r$mi_scaled)), 1)
  } else {
    expect_identical(r$mi_scaled, rep(NA_real_, nrow(r)))
    expect_lt(max(abs(r$p_value - u$p.value[k])), 5e-4)
  }
}

test_that("indices and p-values are those of lavTestScore() for ML", {
  expect_score_tests(mi_fit("ml"), scaled = FALSE)
})

test_that("robust fits use the scaled index", {
  expect_score_tests(mi_fit("mlr"), scaled = TRUE)
  expect_score_tests(mi_fit("wlsmv"), scaled = TRUE)
})

test_that("the table is a plain tibble in the documented order", {
  skip_on_cran()
  r <- modification_indices(mi_fit("ml"))
  expect_identical(class(r), c("tbl_df", "tbl", "data.frame"))
  expect_named(r, mi_columns)
  expect_identical(names(attributes(r)), names(attributes(tibble::tibble(a = 1))))
  expect_false(is.unsorted(-r$mi))
  # the values of lavaan, matched by parameter
  x <- lavaan::modindices(mi_fit("ml"))
  k <- match(paste(r$lhs, r$op, r$rhs), paste(x$lhs, x$op, x$rhs))
  lavaan_names <- c(mi = "mi", epc = "epc", sepc_lv = "sepc.lv", sepc_all = "sepc.all",
                    sepc_nox = "sepc.nox")
  for (v in names(lavaan_names)) expect_identical(r[[v]], x[[lavaan_names[[v]]]][k])
})

test_that("power and decision are those of lavaan for ML", {
  fit <- mi_fit("ml")
  codes <- c("**(m)**" = "m", "(nm)" = "nm", "*epc:m*" = "epc:m", "epc:nm" = "epc:nm", "(i)" = "i")
  # with 0.4 all five decisions occur
  for (delta in c(0.1, 0.4)) {
    r <- modification_indices(fit, delta = delta)
    x <- lavaan::modindices(fit, power = TRUE, delta = delta, delta_std = "std.all")
    k <- match(paste(r$lhs, r$op, r$rhs), paste(x$lhs, x$op, x$rhs))
    expect_equal(r$power, x$power[k], tolerance = 1e-10)
    expect_identical(r$decision, unname(codes[x$decision[k]]))
    expect_identical(r$delta, rep(delta, nrow(r)))
  }
  expect_setequal(r$decision, codes)

  # another significance level: the limits of the EPC and the p-values stay
  strict <- modification_indices(fit, delta = 0.4, alpha = 0.01)
  x <- lavaan::modindices(fit, power = TRUE, delta = 0.4, delta_std = "std.all", alpha = 0.01)
  k <- match(paste(r$lhs, r$op, r$rhs), paste(x$lhs, x$op, x$rhs))
  expect_equal(strict$power, x$power[k], tolerance = 1e-10)
  expect_identical(strict$decision, unname(codes[x$decision[k]]))
  expect_false(identical(strict$decision, r$decision))
  same <- setdiff(names(r), c("power", "decision"))
  expect_identical(strict[same], r[same])
  # `level` alone sets both
  expect_equal(modification_indices(fit, level = 0.99),
               modification_indices(fit, level = 0.99, alpha = 0.01), tolerance = 1e-12)
})

test_that("standard error, limits and power by hand, from the scaled index", {
  r <- modification_indices(mi_fit("mlr"), level = 0.9, delta = 0.2)
  se <- abs(r$epc) / sqrt(r$mi_scaled)
  expect_equal(r$epc_se, se, tolerance = 1e-12)
  expect_equal(r$epc_lower, r$epc - stats::qnorm(0.95) * se, tolerance = 1e-12)
  expect_equal(r$epc_upper, r$epc + stats::qnorm(0.95) * se, tolerance = 1e-12)
  # power of a two-sided z-test of the standardized EPC
  shift <- 0.2 / (se * r$sepc_all / r$epc)
  crit  <- stats::qnorm(0.95)
  expect_equal(r$power, stats::pnorm(shift - crit) + stats::pnorm(-shift - crit), tolerance = 1e-8)
  # the limits exclude zero exactly when the test is significant at 1 - level
  expect_identical(r$epc_lower > 0 | r$epc_upper < 0, r$p_value < 0.1)
  # high_power is the limit between high and low power
  i <- which(r$decision == "nm")[1]
  higher <- modification_indices(mi_fit("mlr"), level = 0.9, delta = 0.2, high_power = r$power[i])
  expect_identical(higher$decision[i], "i")
})

test_that("p-values are corrected within each group", {
  r <- modification_indices(mi_fit("groups"))
  expect_named(r, append(mi_columns, "group", after = 3))
  labels <- lavaan::lavInspect(mi_fit("groups"), "group.label")
  expect_identical(unique(r$group), labels)
  x <- lavaan::modindices(mi_fit("groups"))
  for (g in seq_along(labels)) {
    i <- r$group == labels[g]
    expect_identical(r$mi[i], sort(x$mi[x$group == g], decreasing = TRUE))
    expect_equal(r$p_adjusted[i], stats::p.adjust(r$p_value[i], "holm"), tolerance = 1e-12)
  }
  expect_true(any(abs(r$p_adjusted - stats::p.adjust(r$p_value, "holm")) > 1e-4))
  bh <- modification_indices(mi_fit("groups"), p_adjust = "BH")
  i <- bh$group == labels[2]
  expect_equal(bh$p_adjusted[i], stats::p.adjust(bh$p_value[i], "BH"), tolerance = 1e-12)
})

test_that("`op` selects the rows before the correction", {
  skip_on_cran()
  all <- modification_indices(mi_fit("ml"))
  r <- modification_indices(mi_fit("ml"), op = "=~")
  same <- setdiff(names(r), "p_adjusted")
  expect_identical(r[same], all[all$op == "=~", same])
  expect_equal(r$p_adjusted, stats::p.adjust(r$p_value, "holm"), tolerance = 1e-12)
  expect_lt(r$p_adjusted[1], all$p_adjusted[all$op == "=~"][1])
  # an operator without rows
  none <- modification_indices(mi_fit("ml"), op = "~")
  expect_identical(none, all[0, ])
})

test_that("operators that `delta` does not name have no power and no decision", {
  skip_on_cran()
  r <- modification_indices(mi_fit("ml"), delta = c("=~" = 0.3))
  loading <- r$op == "=~"
  expect_identical(r$delta, ifelse(loading, 0.3, NA_real_))
  expect_identical(is.na(r$power), !loading)
  expect_identical(is.na(r$decision), !loading)
  expect_false(anyNA(r$p_adjusted))
  # the defaults
  r <- modification_indices(mi_fit("ml"))
  expect_identical(r$delta, ifelse(loading, 0.4, 0.1))
})

test_that("ULS and DWLS fits without robust corrections have no p-values", {
  skip_on_cran()
  dwls <- lavaan::cfa(.model_hs_ord, data = .hs_ord(), ordered = paste0("x", 1:9),
                      se = "none", test = "none")
  uls <- .fit_hs_cont(estimator = "ULS", se = "standard", test = "standard")
  for (fit in list(dwls, uls)) {
    w <- testthat::capture_warnings(r <- modification_indices(fit))
    expect_length(w, 1)
    expect_match(w, "chi-square.*robust standard errors.*WLSMV")
    for (v in c("mi_scaled", mi_tested)) expect_identical(r[[v]], rep(NA_real_, nrow(r)))
    expect_identical(r$decision, rep(NA_character_, nrow(r)))
    expect_false(anyNA(r[c("mi", "epc", "sepc_lv", "sepc_all", "sepc_nox", "delta")]))
    expect_false(is.unsorted(-r$mi))
  }
  # a robust ULS fit is tested
  expect_no_warning(r <- modification_indices(.fit_hs_cont(estimator = "ULSMV")))
  expect_false(anyNA(r))
})

test_that("a fixed variance has no power and no decision", {
  skip_on_cran()
  # sepc.all of lavaan is the standardized fixed value, here 0, not the expected change
  fit <- .fit_hs_cont(model = paste(.model_hs_ord, "\nx7 ~~ 0*x7\nx1 ~~ 0.5*x1"))
  r <- modification_indices(fit, delta = 0.1)
  variance <- r$lhs == r$rhs
  expect_setequal(r$lhs[variance], c("x1", "x7"))
  expect_lt(r$p_value[r$lhs == "x7" & variance], 0.001)
  # and a covariance with an item without residual variance is no correlation
  no_scale <- variance | (r$op == "~~" & (r$lhs == "x7" | r$rhs == "x7"))
  expect_identical(is.na(r$power), no_scale)
  expect_identical(is.na(r$decision), no_scale)
})

test_that("an index of zero gives NA, not NaN or Inf", {
  skip_on_cran()
  # sex and ageyr are fixed exogenous covariates: the model reproduces their covariance
  fit <- lavaan::sem(paste(.model_hs_ord, "\nspeed ~ visual + sex\nvisual ~ ageyr"),
                     data = .hs_cont())
  r <- modification_indices(fit)
  zero <- r$lhs %in% c("sex", "ageyr") & r$rhs %in% c("sex", "ageyr")
  expect_equal(r$p_value[zero], rep(1, sum(zero)))
  expect_true(all(is.na(r[zero, c("epc_se", "epc_lower", "epc_upper", "power", "decision")])))
  expect_false(anyNA(r[!zero, setdiff(names(r), "mi_scaled")]))
  for (v in names(r)[vapply(r, is.numeric, logical(1))]) {
    expect_false(any(is.nan(r[[v]]) | is.infinite(r[[v]])))
  }
  # exact zeros and missing values
  expect_identical(.mi_epc_se(c(0, 1, 1, NA), c(1, 0, 4, 1)), c(NA, NA, 0.5, NA))
  expect_identical(.mi_power(1, 1, 0, 0.1, 0.05), NA_real_)
})

test_that("a saturated model gives an empty table with the same columns", {
  skip_on_cran()
  empty <- modification_indices(mi_fit("ml"))[0, ]
  # lavaan lists parameters for this model, but none that could be freed
  expect_identical(modification_indices(.fit_cont()), empty)
  # here it lists none and warns
  fit <- lavaan::sem("x1 ~~ x1 + x2\nx2 ~~ x2", data = .hs_cont())
  expect_warning(r <- modification_indices(fit), "saturated")
  expect_identical(r, empty)
})

test_that("the warning of lavaan about equality constraints is passed on", {
  skip_on_cran()
  fit <- .fit_hs_cont(group = "school", group.equal = "loadings")
  expect_warning(modification_indices(fit), "equality constraints")
})

test_that("invalid arguments are errors", {
  fit <- mi_fit("ml")
  expect_error(modification_indices(1), "lavaan")
  for (op in list("=", c("=~", NA), character(0), 1)) {
    expect_error(modification_indices(fit, op = op), "`op` must be")
  }
  expect_error(modification_indices(fit, p_adjust = "tukey"), "should be one of")
  for (x in list(0, 1, NA_real_, c(0.5, 0.9), "0.9", NULL)) {
    expect_error(modification_indices(fit, level = x), "`level` must be")
    expect_error(modification_indices(fit, alpha = x), "`alpha` must be")
    expect_error(modification_indices(fit, high_power = x), "`high_power` must be")
  }
  for (delta in list(0, -0.1, Inf, NA_real_, "0.1", numeric(0), NULL)) {
    expect_error(modification_indices(fit, delta = delta), "positive finite")
  }
  for (delta in list(c(0.1, 0.4), c("=~" = 0.4, "=~" = 0.1), c("=~" = 0.4, 0.1), c(loading = 0.4))) {
    expect_error(modification_indices(fit, delta = delta), "operators as names")
  }
})
