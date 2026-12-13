# Ordinal items keep the user's category codes.
#
# lavaan stores an ordinal item as the codes 1..K of its categories
# (lavInspect(fit, "data")) and keeps the original labels only in
# lavaan::varTable(fit)$lnam. lavDiag used to report observed values, E[Y],
# CIs, residuals and curves on the codes 1..K, so items coded 0, 1, 2 came back
# as 1, 2, 3. The fits below see the same codes, so every model quantity is
# identical and the outputs differ by the coding only.

.m_visual <- "visual =~ x1 + x2 + x3"
.ord3     <- c("x1", "x2", "x3")

test_that("model_info() stores the category labels and values of ordinal items", {
  info0 <- model_info(.fit_hs_ord(.m_visual, first = 0L))
  expect_equal(info0$ov_ordinal_levels, list(x1 = c("0", "1", "2"), x2 = c("0", "1", "2"),
                                             x3 = c("0", "1", "2")))
  expect_equal(info0$ov_ordinal_scores, list(x1 = c(0, 1, 2), x2 = c(0, 1, 2), x3 = c(0, 1, 2)))

  info1 <- model_info(.fit_hs_ord(.m_visual))
  expect_equal(info1$ov_ordinal_scores$x1, c(1, 2, 3))

  # Unequally spaced numeric codes are kept
  d <- .hs_ord(first = 0L)
  d$x1 <- c(0, 1, 5)[d$x1 + 1L]
  fit <- lavaan::cfa(.m_visual, data = d, ordered = .ord3)
  expect_equal(model_info(fit)$ov_ordinal_scores$x1, c(0, 1, 5))

  # Non-numeric labels: the categories are numbered 1..K
  d <- .hs_ord()
  d[.ord3] <- lapply(d[.ord3], factor, levels = 1:3, labels = c("lo", "mid", "hi"),
                     ordered = TRUE)
  info_f <- model_info(lavaan::cfa(.m_visual, data = d))
  expect_equal(info_f$ov_ordinal_levels$x1, c("lo", "mid", "hi"))
  expect_equal(info_f$ov_ordinal_scores$x1, c(1, 2, 3))

  # Continuous-only model: empty lists
  info_c <- model_info(.fit_cont())
  expect_equal(info_c$ov_ordinal_scores, stats::setNames(list(), character()))
})

test_that("lavPredict_parallel() returns ordinal items on their original codes", {
  d0 <- .hs_ord(first = 0L)
  fit0 <- .fit_hs_ord(.m_visual, first = 0L)
  fit1 <- .fit_hs_ord(.m_visual)
  out0 <- lavPredict_parallel(fit0, plan = "sequential")
  out1 <- lavPredict_parallel(fit1, plan = "sequential")
  expect_equal(as.matrix(out0[.ord3]), as.matrix(d0[.ord3]), ignore_attr = TRUE)
  expect_equal(out0$visual, out1$visual, tolerance = 1e-12)

  # Mixed model: continuous items are unchanged
  m_mix <- paste(.m_visual, "\n textual =~ x4 + x5 + x6")
  fit_mix <- .fit_hs_ord(m_mix, first = 0L, ordinal = .ord3)
  out_mix <- lavPredict_parallel(fit_mix, plan = "sequential")
  expect_equal(as.matrix(out_mix[.ord3]), as.matrix(d0[.ord3]), ignore_attr = TRUE)
  expect_equal(as.matrix(out_mix[c("x4", "x5", "x6")]),
               as.matrix(lavaan::HolzingerSwineford1939[c("x4", "x5", "x6")]),
               ignore_attr = TRUE)

  # Two groups, both return types
  fit_mg <- .fit_hs_ord(.m_visual, first = 0L, group = "school")
  out_mg <- lavPredict_parallel(fit_mg, plan = "sequential", return_type = "data")
  d_mg   <- d0[order(match(d0$school, lavaan::lavInspect(fit_mg, "group.label"))), ]
  expect_equal(as.matrix(out_mg[.ord3]), as.matrix(d_mg[.ord3]), ignore_attr = TRUE)
  out_ls <- lavPredict_parallel(fit_mg, plan = "sequential", return_type = "list")
  expect_true(all(vapply(out_ls, function(x) all(x$x1 %in% 0:2), logical(1))))

  # type = "yhat": the item columns hold lavaan's predictions, not codes
  out_yhat <- lavPredict_parallel(fit0, plan = "sequential", type = "yhat")
  expect_equal(as.matrix(out_yhat[.ord3]),
               unclass(lavaan::lavPredict(fit0, type = "yhat", method = "ml"))[, .ord3],
               ignore_attr = TRUE, tolerance = 1e-8)
})

test_that("chunked lavPredict_parallel() returns ordinal items on their original codes", {
  skip_on_cran()  # starts two background R processes
  local_restore_plan()
  withr::local_options(mc.cores = 2L)
  d0   <- .hs_ord(first = 0L)
  fit0 <- .fit_hs_ord(.m_visual, first = 0L)
  out_par <- lavPredict_parallel(fit0, return_type = "data", workers = 2,
                                 correct_extremes = FALSE)
  out_seq <- lavPredict_parallel(fit0, return_type = "data", plan = "sequential",
                                 correct_extremes = FALSE)
  expect_equal(out_par, out_seq, tolerance = 1e-10)
  expect_equal(as.matrix(out_par[.ord3]), as.matrix(d0[.ord3]), ignore_attr = TRUE)
})

test_that("augment() reports ordinal items, E[Y] and CIs on the original codes", {
  d0   <- .hs_ord(first = 0L)
  fit0 <- .fit_hs_ord(.m_visual, first = 0L)
  fit1 <- .fit_hs_ord(.m_visual)
  a0 <- augment(fit0, data = lavPredict_parallel(fit0, plan = "sequential"))
  a1 <- augment(fit1, data = lavPredict_parallel(fit1, plan = "sequential"))

  expect_equal(as.matrix(a0[.ord3]), as.matrix(d0[.ord3]), ignore_attr = TRUE)
  for (j in .ord3) {
    for (p in c(".yhat_", ".yhat_lwr_", ".yhat_upr_")) {
      expect_equal(a0[[paste0(p, j)]], a1[[paste0(p, j)]] - 1, tolerance = 1e-10)
    }
    for (p in c(".se_yhat_", ".resid_", ".ystar_")) {
      expect_equal(a0[[paste0(p, j)]], a1[[paste0(p, j)]], tolerance = 1e-10)
    }
    # Probability columns are named after the category values
    pr0 <- paste0(".pr_X", 0:2, "__", j)
    expect_true(all(pr0 %in% names(a0)))
    expect_equal(unname(as.matrix(a0[pr0])),
                 unname(as.matrix(a1[paste0(".pr_X", 1:3, "__", j)])), tolerance = 1e-12)
    # E[Y] = sum of category values times probabilities; residual = y - E[Y]
    expect_equal(a0[[paste0(".yhat_", j)]], drop(as.matrix(a0[pr0]) %*% 0:2), tolerance = 1e-10)
    expect_equal(a0[[paste0(".resid_", j)]], a0[[j]] - a0[[paste0(".yhat_", j)]], tolerance = 1e-12)
  }

  # Two groups
  fit0_mg <- .fit_hs_ord(.m_visual, first = 0L, group = "school")
  fit1_mg <- .fit_hs_ord(.m_visual, group = "school")
  a0_mg <- augment(fit0_mg, data = lavPredict_parallel(fit0_mg, plan = "sequential"))
  a1_mg <- augment(fit1_mg, data = lavPredict_parallel(fit1_mg, plan = "sequential"))
  expect_equal(a0_mg$x1, a1_mg$x1 - 1)
  expect_equal(a0_mg$.yhat_x1, a1_mg$.yhat_x1 - 1, tolerance = 1e-10)
  expect_equal(a0_mg$.resid_x1, a1_mg$.resid_x1, tolerance = 1e-10)
})

test_that("augment() uses unequally spaced codes; SE matches lavaan's delta method", {
  # x1 coded 0, 1, 5: E[Y | eta] = P(Y >= 1) + 4 P(Y >= 2)
  # = Phi((l1 eta - a1) / s) + 4 Phi((l1 eta - a2) / s) with s = sqrt(1 - l1^2)
  # (single group, delta parameterization, std.lv = TRUE).
  d <- .hs_ord(first = 0L)
  d$x1 <- c(0, 1, 5)[d$x1 + 1L]
  m <- '
    visual =~ l1*x1 + l2*x2 + l3*x3
    x1 | a1*t1 + a2*t2
    ey_lo := pnorm((l1 * -1.2 - a1) / sqrt(1 - l1^2)) + 4 * pnorm((l1 * -1.2 - a2) / sqrt(1 - l1^2))
    ey_hi := pnorm((l1 *  0.7 - a1) / sqrt(1 - l1^2)) + 4 * pnorm((l1 *  0.7 - a2) / sqrt(1 - l1^2))
  '
  fit <- lavaan::cfa(m, data = d, ordered = .ord3, estimator = "WLSMV", std.lv = TRUE)
  pe  <- lavaan::parameterEstimates(fit)
  pe  <- pe[pe$op == ":=", ]
  ey  <- pe$est[match(c("ey_lo", "ey_hi"), pe$lhs)]

  dat <- data.frame(x1 = c(0, 5), x2 = c(0L, 2L), x3 = c(1L, 2L), visual = c(-1.2, 0.7))
  aug <- augment(fit, data = dat)
  expect_equal(aug$.yhat_x1,    ey, tolerance = 1e-8)
  expect_equal(aug$.se_yhat_x1, pe$se[match(c("ey_lo", "ey_hi"), pe$lhs)], tolerance = 1e-6)
  expect_equal(aug$.resid_x1,   c(0, 5) - ey, tolerance = 1e-8)
  expect_true(all(c(".pr_X0__x1", ".pr_X1__x1", ".pr_X5__x1") %in% names(aug)))

  # Data on another coding than the fitted one is rejected
  expect_error(augment(fit, data = transform(dat, x1 = c(1, 3))), "category values")
})

test_that("ordinal items with non-numeric labels are numbered 1..K", {
  d <- .hs_ord()
  d[.ord3] <- lapply(d[.ord3], factor, levels = 1:3, labels = c("lo", "mid", "hi"),
                     ordered = TRUE)
  fit_f <- lavaan::cfa(.m_visual, data = d, estimator = "WLSMV")
  fit1  <- .fit_hs_ord(.m_visual)
  a_f <- augment(fit_f, data = lavPredict_parallel(fit_f, plan = "sequential"))
  a_1 <- augment(fit1,  data = lavPredict_parallel(fit1,  plan = "sequential"))
  expect_equal(a_f$x1, a_1$x1)
  expect_equal(a_f$.yhat_x1, a_1$.yhat_x1, tolerance = 1e-10)
  expect_true(all(paste0(".pr_X", 1:3, "__x1") %in% names(a_f)))
})

test_that("binary items coded 0/1: E[Y] is P(Y = 1)", {
  fit <- .fit_bin(n = 500)
  aug <- augment(fit, data = lavPredict_parallel(fit, plan = "sequential"))
  expect_true(all(aug$b1 %in% c(0, 1)))
  expect_equal(aug$.yhat_b1, aug$.pr_X1__b1, tolerance = 1e-12)
  expect_equal(aug$.resid_b1, aug$b1 - aug$.pr_X1__b1, tolerance = 1e-12)
})

test_that("prepare() gives ordinal curves on the original codes", {
  fit0 <- .fit_hs_ord(.m_visual, first = 0L)
  fit1 <- .fit_hs_ord(.m_visual)
  p0 <- prepare(fit0, length.out = 11, plan = "sequential")
  p1 <- prepare(fit1, length.out = 11, plan = "sequential")
  for (pre in c("m_est_", "m_lwr_", "m_upr_")) {
    nm <- paste0(pre, "x1_visual")
    expect_equal(p0[[nm]], p1[[nm]] - 1, tolerance = 1e-10)
  }
})

test_that("item_data() gives model and empirical curves on the original codes", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fit0 <- .fit_hs_ord(.m_visual, first = 0L)
  fit1 <- .fit_hs_ord(.m_visual)
  r0 <- item_data(fit0, plan = "sequential", progress = FALSE, verbose = FALSE)
  r1 <- item_data(fit1, plan = "sequential", progress = FALSE, verbose = FALSE)

  meta0 <- attr(r0, "lavdiag_item_meta")
  expect_equal(meta0$ord_value_map$x1, c(0, 1, 2))
  expect_equal(meta0$rng_by_item$x1, c(0, 2))

  od0 <- r0$original_data
  od1 <- r1$original_data
  expect_equal(od0$x1, od1$x1 - 1)
  for (pre in c("m_est_yhat_", "m_lwr_yhat_", "m_upr_yhat_",
                "e_est_yhat_", "e_lwr_yhat_", "e_upr_yhat_")) {
    expect_equal(od0[[paste0(pre, "x1")]], od1[[paste0(pre, "x1")]] - 1, tolerance = 1e-6)
  }
  for (pre in c("m_est_", "e_est_", "e_lwr_", "e_upr_")) {
    nm <- paste0(pre, "x1_visual")
    expect_equal(r0$new_data[[nm]], r1$new_data[[nm]] - 1, tolerance = 1e-6)
  }
  # Fit metrics do not depend on a shift of the codes
  expect_equal(r0$metrics$rmse, r1$metrics$rmse, tolerance = 1e-6)
  expect_equal(r0$metrics$r2,   r1$metrics$r2,   tolerance = 1e-6)
})
