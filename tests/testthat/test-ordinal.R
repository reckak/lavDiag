# Value tests of the ordinal branch of augment() and prepare().
# lavaan's model: P(Y_j = c | eta) = Phi((tau_c - nu_j - lambda_j' eta) / sqrt(theta_jj))
#                                  - Phi((tau_{c-1} - nu_j - lambda_j' eta) / sqrt(theta_jj))
# under both parameterizations (see R/ordinal_helpers.R).

# Observed items plus lavaan's factor scores, in the format lavPredict_parallel() had in lavDiag 0.1.0
# (one data frame, or a list named by group); avoids the parallel code path.
ord_fs_data <- function(fit) {
  gl  <- lavaan::lavInspect(fit, "group.label")
  dat <- lavaan::lavInspect(fit, "data")
  fs  <- lavaan::lavPredict(fit)
  if (!length(gl)) return(cbind(as.data.frame(dat), as.data.frame(fs)))
  stats::setNames(lapply(seq_along(gl), function(g) {
    cbind(as.data.frame(dat[[g]]), as.data.frame(fs[[g]]))
  }), gl)
}

# Columns of augment() / prepare() output that must not depend on the parameterization
# (y* is on a different scale under "delta" and "theta").
invariant_cols <- function(x) {
  grep("^(\\.pr_|\\.yhat_|\\.se_yhat_|\\.resid_|m_est_|m_lwr_|m_upr_)", names(x), value = TRUE)
}

test_that("ordinal model probabilities reproduce observed category proportions (WLSMV)", {
  # In a single-group WLSMV model the thresholds are unconstrained, so the
  # model-implied marginal category proportions equal the observed ones.
  # Integrate P(Y = c | eta) over eta ~ N(alpha, psi) on a fine grid.
  d  <- .hs_ord()
  z  <- seq(-8, 8, length.out = 801)
  w  <- stats::dnorm(z); w <- w / sum(w)
  ov <- paste0("x", 1:9)

  for (param in c("delta", "theta")) {
    fit   <- .fit_hs_ord(parameterization = param)
    lv    <- lavaan::lavNames(fit, "lv")
    psi   <- lavaan::lavInspect(fit, "cov.lv")
    alpha <- lavaan::lavInspect(fit, "mean.lv")

    nodes <- as.data.frame(lapply(stats::setNames(lv, lv), function(k) alpha[[k]] + sqrt(psi[k, k]) * z))
    items <- as.data.frame(lapply(stats::setNames(ov, ov), function(j) rep_len(1:3, length(z))))
    aug   <- augment(fit, data = cbind(items, nodes),
                     yhat = FALSE, resid = FALSE, ci = FALSE, se_yhat = FALSE)

    for (j in ov) {
      pr       <- as.matrix(aug[paste0(".pr_X", 1:3, "__", j)])
      model_p  <- colSums(pr * w)
      observed <- as.numeric(prop.table(table(factor(d[[j]], levels = 1:3))))
      expect_equal(unname(model_p), observed, tolerance = 1e-4,
                   label = paste0("marginal model proportions of ", j, " (", param, ")"))
    }
  }
})

test_that("delta and theta parameterizations give the same ordinal predictions and SEs", {
  # With std.lv = TRUE both fits use the same latent metric, so P(Y = c | eta),
  # E[Y | eta] and its delta-method SE must agree for the same eta.
  fd  <- .fit_hs_ord(parameterization = "delta", std.lv = TRUE)
  ft  <- .fit_hs_ord(parameterization = "theta", std.lv = TRUE)
  dat <- ord_fs_data(fd)

  ad <- augment(fd, data = dat)
  at <- augment(ft, data = dat)
  cols <- invariant_cols(ad)
  expect_true(length(grep("^\\.se_yhat_", cols)) == 9L)
  expect_equal(as.data.frame(ad[cols]), as.data.frame(at[cols]), tolerance = 1e-4)

  pd <- prepare(fd, data = dat, plan = "none", length.out = 11)
  pt <- prepare(ft, data = dat, plan = "none", length.out = 11)
  cols <- invariant_cols(pd)
  expect_true(length(cols) == 27L)
  expect_equal(as.data.frame(pd[cols]), as.data.frame(pt[cols]), tolerance = 1e-4)
})

test_that("delta and theta agree in a multi-group model with free scale factors", {
  skip_on_cran()
  # Equal loadings and thresholds: under "delta" the scale factors of group 2 are
  # free parameters (and enter theta_jj), under "theta" the residual variances are.
  m  <- "visual =~ x1 + x2 + x3"
  fd <- .fit_hs_ord(m, parameterization = "delta", group = "school",
                    group.equal = c("loadings", "thresholds"), std.lv = TRUE)
  ft <- .fit_hs_ord(m, parameterization = "theta", group = "school",
                    group.equal = c("loadings", "thresholds"), std.lv = TRUE)
  expect_true(any(lavaan::parTable(fd)$op == "~*~" & lavaan::parTable(fd)$free > 0))
  dat <- ord_fs_data(fd)

  ad <- augment(fd, data = dat)
  at <- augment(ft, data = dat)
  cols <- invariant_cols(ad)
  expect_false(anyNA(ad[grep("^\\.se_yhat_", cols, value = TRUE)]))
  expect_equal(as.data.frame(ad[cols]), as.data.frame(at[cols]), tolerance = 1e-4)

  pd <- prepare(fd, data = dat, plan = "none", length.out = 11)
  pt <- prepare(ft, data = dat, plan = "none", length.out = 11)
  cols <- invariant_cols(pd)
  expect_equal(as.data.frame(pd[cols]), as.data.frame(pt[cols]), tolerance = 1e-4)
})

test_that("ordinal SE of E[Y | eta] matches lavaan's delta method for a defined parameter", {
  # Single group, delta parameterization, std.lv = TRUE: theta_11 = 1 - l1^2.
  # E[Y | eta] with scores 1, 2, 3 is 1 + Phi((l1 eta - a1) / s) + Phi((l1 eta - a2) / s).
  m <- '
    visual =~ l1*x1 + l2*x2 + l3*x3
    x1 | a1*t1 + a2*t2
    ey_lo := 1 + pnorm((l1 * -1.2 - a1) / sqrt(1 - l1^2)) + pnorm((l1 * -1.2 - a2) / sqrt(1 - l1^2))
    ey_hi := 1 + pnorm((l1 *  0.7 - a1) / sqrt(1 - l1^2)) + pnorm((l1 *  0.7 - a2) / sqrt(1 - l1^2))
  '
  fit <- .fit_hs_ord(m, parameterization = "delta", std.lv = TRUE)
  pe  <- lavaan::parameterEstimates(fit)
  pe  <- pe[pe$op == ":=", ]

  dat <- data.frame(x1 = c(1L, 2L), x2 = c(1L, 3L), x3 = c(2L, 3L), visual = c(-1.2, 0.7))
  aug <- augment(fit, data = dat)
  expect_equal(aug$.yhat_x1,    pe$est[match(c("ey_lo", "ey_hi"), pe$lhs)], tolerance = 1e-8)
  expect_equal(aug$.se_yhat_x1, pe$se[match(c("ey_lo", "ey_hi"), pe$lhs)],  tolerance = 1e-6)
})

test_that("ordinal indicators in a regression are rejected with a clear error", {
  # lavaan represents an ordinal outcome of a regression by a phantom latent
  # variable; its residual variance is not in theta.
  m   <- "visual =~ x1 + x2 + x3\n textual =~ x4 + x5 + x6\n x7 ~ visual"
  fit <- .fit_hs_ord(m)
  expect_error(.ordinal_params(fit), "x7")
})

test_that("augment() passes vcov_type to the ordinal branch", {
  # Previously only the continuous branch received vcov_type; the ordinal
  # branch silently used vcov(fit).
  m <- '
    visual =~ l1*x1 + l2*x2 + l3*x3
    l12 := l1 * l2
  '
  fit <- .fit_hs_ord(m, std.lv = TRUE)
  dat <- ord_fs_data(fit)

  # An invalid type now reaches lavaan::vcov() and fails with its message.
  expect_error(augment(fit, data = dat, vcov_type = "sandwich"), "sandwich")

  # "user" adds rows for defined parameters after the free ones: same SEs.
  a_def  <- augment(fit, data = dat)
  a_user <- augment(fit, data = dat, vcov_type = "user")
  se_cols <- grep("^\\.se_yhat_", names(a_def), value = TRUE)
  expect_length(se_cols, 3L)
  expect_equal(as.data.frame(a_user[se_cols]), as.data.frame(a_def[se_cols]))
})
