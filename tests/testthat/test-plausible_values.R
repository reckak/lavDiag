# plausible_values(): draws from the posterior of the latent variables given
# each case's responses, with the model parameters fixed at their estimates.
#
# Monte Carlo tolerances. For D independent draws from a posterior with mean
# m and SD s, the mean of the draws has standard error s / sqrt(D), and their
# SD has a relative standard error of about 1 / sqrt(2 (D - 1)).
# expect_posterior() standardizes the per-case differences from a reference
# by these errors (z, and the SD ratio r) and requires, over all cases and
# latent variables,
#   * max |z| < 5 (at most about 1000 values; for normal z, P(max > 5) < 0.001),
#   * |mean(z^2) - 1| < 0.3 (its SD is at most sqrt(2 / n), 0.08 for 301
#     cases, so about 4 SD; a posterior that is too narrow or too wide, or
#     shifted, moves it far beyond),
#   * |mean(z)| < 4 / sqrt(n) for each latent variable (systematic shift),
#   * max |r - 1| < 5 / sqrt(2 (D - 1)) (wrong posterior variance).
# Kept draws of the Gibbs sampler are nearly independent at the thinning used
# here (pooled lag-1 autocorrelation below 0.03, checked in the tests), which
# inflates the standard errors by less than 4%, well inside these bounds.
# The draws are reproducible (fixed seeds), so the tests are deterministic.

.pv_m2   <- "visual =~ x1 + x2 + x3\n textual =~ x4 + x5 + x6"
.pv_m3   <- paste(.pv_m2, "\n speed =~ x7 + x8 + x9")
.pv_ord3 <- c("x1", "x2", "x3")

# Fits used by several tests, fitted once
.pv_cache <- new.env()
pv_fit <- function(nm) {
  if (is.null(.pv_cache[[nm]])) {
    hs <- lavaan::HolzingerSwineford1939
    .pv_cache[[nm]] <- switch(
      nm,
      cont     = lavaan::cfa(.pv_m3, hs, meanstructure = TRUE),
      cont_mg  = lavaan::cfa(.pv_m2, hs, group = "school", meanstructure = TRUE),
      ord      = .fit_hs_ord(.pv_m2),
      mixed    = .fit_hs_ord(.pv_m2, ordinal = .pv_ord3),
      # equal loadings, thresholds and intercepts: free latent means in group 2
      mixed_mg = .fit_hs_ord(.pv_m2, ordinal = .pv_ord3, group = "school",
                             group.equal = c("loadings", "thresholds", "intercepts"))
    )
  }
  .pv_cache[[nm]]
}

# lavaan's per-group output stacked into one plain matrix
pv_stack <- function(x) {
  do.call(rbind, lapply(.fs_as_list(x), function(m) unclass(as.matrix(m))))
}

# lavaan's standard errors, one row per case
pv_lav_se <- function(pred) {
  n <- vapply(.fs_as_list(pred), NROW, integer(1))
  s <- attr(pred, "se")
  do.call(rbind, lapply(seq_along(s), function(g) {
    m <- unclass(as.matrix(s[[g]]))
    if (nrow(m) == 1L) m[rep(1L, n[g]), , drop = FALSE] else m
  }))
}

# Posterior mean and SD per case from lavaan::lavPredict()
pv_lav_ref <- function(fit, method, lv) {
  pred <- suppressWarnings(lavaan::lavPredict(fit, method = method, se = "standard"))
  list(mean = pv_stack(pred)[, lv, drop = FALSE], sd = pv_lav_se(pred)[, lv, drop = FALSE])
}

# lavaan's EAP scores: posterior means and SDs by numerical integration.
# Skipped where the installed lavaan has no method "EAP".
pv_lav_eap <- function(fit, lv) {
  tryCatch(pv_lav_ref(fit, "EAP", lv), error = function(e) {
    if (grepl("method", conditionMessage(e), ignore.case = TRUE)) {
      skip(paste("lavaan::lavPredict() has no method \"EAP\":", conditionMessage(e)))
    }
    stop(e)
  })
}

# Per-case mean and SD of the draws of each latent variable (cases in the
# order of draw 1)
pv_moments <- function(pv, lv) {
  meta  <- attr(pv, "lavdiag_pv_meta")
  draws <- lapply(stats::setNames(lv, lv), function(k) matrix(pv[[k]], nrow = meta$n_rows))
  list(mean    = vapply(draws, rowMeans, numeric(meta$n_rows)),
       sd      = vapply(draws, function(x) apply(x, 1L, stats::sd), numeric(meta$n_rows)),
       n_draws = meta$n_draws)
}

# Draws against a reference posterior mean and SD per case (see the top of
# the file for the bounds). Cases with an NA reference are left out.
expect_posterior <- function(pv, lv, ref, label) {
  mo  <- pv_moments(pv, lv)
  ok  <- stats::complete.cases(ref$mean)
  z   <- (mo$mean - ref$mean)[ok, , drop = FALSE] /
    (ref$sd[ok, , drop = FALSE] / sqrt(mo$n_draws))
  r   <- (mo$sd / ref$sd)[ok, , drop = FALSE]
  n   <- sum(ok)
  expect_lt(max(abs(z)), 5, label = paste(label, "max |z|"))
  expect_lt(abs(mean(z^2) - 1), 0.3, label = paste(label, "|mean(z^2) - 1|"))
  expect_lt(max(abs(colMeans(z))), 4 / sqrt(n), label = paste(label, "max |mean(z)|"))
  expect_lt(max(abs(r - 1)), 5 / sqrt(2 * (mo$n_draws - 1)), label = paste(label, "max |sd ratio - 1|"))
  invisible(list(z = z, r = r))
}

# Pooled lag-1 autocorrelation of the kept draws of one latent variable
# (cases without draws, i.e. with every indicator missing, are left out)
pv_acf1 <- function(pv, k) {
  meta <- attr(pv, "lavdiag_pv_meta")
  x <- matrix(pv[[k]], nrow = meta$n_rows)
  x <- x[stats::complete.cases(x), , drop = FALSE]
  x <- x - rowMeans(x)
  sum(x[, -1L] * x[, -ncol(x)]) / sum(x^2)
}

# Structure ---------------------------------------------------------------------

test_that("plausible_values() returns the layout of factor_scores() with a .draw column", {
  fits <- list(cont = .fit_cont(), ord = .fit_ord(), mixed_mg = pv_fit("mixed_mg"))
  for (nm in names(fits)) {
    fit <- fits[[nm]]
    lv  <- lavaan::lavNames(fit, "lv")
    ov  <- colnames(.fs_as_list(lavaan::lavInspect(fit, "data"))[[1L]])
    n   <- sum(lavaan::lavInspect(fit, "nobs"))
    pv  <- plausible_values(fit, n_draws = 3, seed = 1)

    expect_identical(names(pv), c(".rid", ".gid", ".group", ".draw", lv, ov), info = nm)
    expect_identical(class(pv), c("lavdiag_plausible_values", "tbl_df", "tbl", "data.frame"),
                     info = nm)
    expect_equal(nrow(pv), 3L * n, info = nm)
    types <- vapply(pv, typeof, character(1))
    expect_identical(unname(types[c(".rid", ".gid", ".group", ".draw")]),
                     c("integer", "integer", "character", "integer"), info = nm)
    expect_true(all(types[c(lv, ov)] == "double"), info = nm)
    expect_true(all(vapply(pv, function(x) is.null(attributes(x)), logical(1))), info = nm)
    expect_true(all(is.finite(as.matrix(pv[lv]))), info = nm)

    # draw 1 for all cases, then draw 2, ...; within a draw the rows, anchors
    # and observed values of factor_scores()
    expect_identical(pv$.draw, rep(1:3, each = n), info = nm)
    fs <- as.data.frame(.fs_plain(factor_scores(fit)))[c(".rid", ".gid", ".group", ov)]
    for (d in 1:3) {
      one <- as.data.frame(.fs_plain(pv[pv$.draw == d, ]))[c(".rid", ".gid", ".group", ov)]
      rownames(one) <- NULL
      expect_identical(one, fs, info = paste(nm, d))
    }
    # the draws differ
    expect_false(isTRUE(all.equal(pv[[lv[1]]][pv$.draw == 1], pv[[lv[1]]][pv$.draw == 2])),
                 info = nm)

    meta <- attr(pv, "lavdiag_pv_meta")
    chain <- nm != "cont"
    expect_identical(meta, list(n_draws = 3L,
                                burnin  = if (chain) 100L else NA_integer_,
                                thin    = if (chain) 30L else NA_integer_,
                                seed    = 1,
                                n_rows  = as.integer(n)), info = nm)
  }
})

test_that("ordinal items are returned on their category values", {
  # The draws use lavaan's codes 1..K; items coded 0, 1, 2 give the same draws
  model <- "visual =~ x1 + x2 + x3"
  pv0 <- plausible_values(.fit_hs_ord(model, first = 0L), n_draws = 2, seed = 4)
  pv1 <- plausible_values(.fit_hs_ord(model, first = 1L), n_draws = 2, seed = 4)
  expect_equal(pv0$visual, pv1$visual, tolerance = 1e-10)
  expect_identical(pv0$x2, rep(as.numeric(.hs_ord(first = 0L)$x2[pv0$.rid[pv0$.draw == 1]]), 2))
  expect_identical(pv1$x2, pv0$x2 + 1)
})

test_that("seed makes the draws reproducible and keeps the session's random numbers", {
  fit <- .fit_ord()
  withr::local_seed(42)
  before <- get(".Random.seed", envir = globalenv())
  a <- plausible_values(fit, n_draws = 2, seed = 3)
  expect_identical(get(".Random.seed", envir = globalenv()), before)
  expect_identical(plausible_values(fit, n_draws = 2, seed = 3), a)
  expect_false(isTRUE(all.equal(plausible_values(fit, n_draws = 2, seed = 4)$F1, a$F1)))

  # seed = NULL draws from the session's generator
  set.seed(5)
  b <- plausible_values(fit, n_draws = 2)
  expect_false(identical(get(".Random.seed", envir = globalenv()), before))
  set.seed(5)
  expect_identical(plausible_values(fit, n_draws = 2), b)
  expect_null(attr(b, "lavdiag_pv_meta")$seed)
  expect_true("seed" %in% names(attr(b, "lavdiag_pv_meta")))
})

test_that("print() writes the numbers of draws and cases above the table", {
  pv <- plausible_values(.fit_ord(), seed = 1)
  printed <- capture.output(print(pv, n = 3))
  expect_identical(printed[1L], paste0("# Plausible values: 5 draws for each of 120 cases ",
                                       "(Gibbs sampler, burn-in 100, thinning 30)."))
  expect_match(printed[2L], "A tibble")
  expect_identical(length(printed),
                   length(capture.output(print(tibble::as_tibble(.fs_plain(pv)), n = 3))) + 1L)
  # counted in the table, so a filtered table is described correctly
  expect_match(capture.output(print(pv[pv$.draw == 2, ], n = 1))[1L],
               "^# Plausible values: 1 draw for each of 120 cases ")

  pv_c <- plausible_values(.fit_cont(), n_draws = 2, seed = 1)
  expect_identical(capture.output(print(pv_c, n = 1))[1L],
                   "# Plausible values: 2 draws for each of 120 cases (exact draws).")
})

# Values: continuous indicators (exact draws) -----------------------------------

test_that("continuous models: the draws have the posterior moments of lavaan's regression scores", {
  # With continuous indicators the posterior is normal; its mean is lavaan's
  # regression score and its SD the standard error of that score.
  hs <- lavaan::HolzingerSwineford1939
  fits <- list(
    meanstructure    = pv_fit("cont"),
    no_meanstructure = lavaan::cfa(.pv_m3, hs),   # nu from the sample means
    two_groups       = pv_fit("cont_mg"),
    # latent means in group 2 and a latent regression: the prior is
    # N(mean.lv, cov.lv), not N(alpha, psi)
    latent_regression = lavaan::cfa(paste(.pv_m2, "\n textual ~ visual"), hs, group = "school",
                                    group.equal = c("loadings", "intercepts"),
                                    meanstructure = TRUE),
    second_order     = lavaan::cfa(paste(.pv_m3, "\n g =~ visual + textual + speed"), hs,
                                   meanstructure = TRUE)
  )
  expect_null(lavaan::lavInspect(fits$no_meanstructure, "est")$nu)
  mean_lv <- lavaan::lavInspect(fits$latent_regression, "mean.lv")[[2L]]
  alpha   <- lavaan::lavInspect(fits$latent_regression, "est")[[2L]]$alpha
  expect_gt(abs(mean_lv[["textual"]] - alpha["textual", 1]), 0.05)
  for (nm in names(fits)) {
    fit <- fits[[nm]]
    lv  <- lavaan::lavNames(fit, "lv")
    pv  <- plausible_values(fit, n_draws = 1000, seed = 10)
    expect_posterior(pv, lv, pv_lav_ref(fit, "regression", lv), label = nm)
  }
})

test_that("continuous models with missing data: draws given the observed items", {
  d <- lavaan::HolzingerSwineford1939
  d[c(3, 10), paste0("x", 1:6)] <- NA           # nothing observed
  d[12, .pv_ord3] <- NA                         # no indicator of visual
  d$x1[5] <- NA
  d$x5[c(7, 8)] <- NA
  fit <- suppressWarnings(lavaan::cfa(.pv_m2, d, missing = "ml"))
  lv  <- c("visual", "textual")
  pv  <- plausible_values(fit, n_draws = 1000, seed = 11)
  expect_identical(attr(pv, "lavdiag_pv_meta")$burnin, NA_integer_)

  empty <- pv$.rid %in% c(3L, 10L)
  expect_true(all(is.na(as.matrix(pv[empty, lv]))))
  expect_true(all(is.finite(as.matrix(pv[!empty, lv]))))
  ref <- pv_lav_ref(fit, "regression", lv)
  expect_true(all(is.na(ref$mean[c(3, 10), ])))
  expect_posterior(pv, lv, ref, label = "missing = \"ml\"")
})

# Values: ordinal and mixed indicators (Gibbs sampler) ---------------------------

test_that("one factor: the draws follow the exact posterior", {
  # Exact posterior of each response pattern on a fine grid: the normal prior
  # times the product of the category probabilities. Cases with the same
  # pattern have the same posterior; their chains are independent, so their
  # draws are pooled.
  fit  <- .fit_hs_ord("visual =~ x1 + x2 + x3")
  pv   <- plausible_values(fit, n_draws = 300, thin = 5, seed = 12)
  expect_lt(abs(pv_acf1(pv, "visual")), 0.03)

  est  <- lavaan::lavInspect(fit, "est")
  al   <- as.numeric(lavaan::lavInspect(fit, "mean.lv"))
  sd0  <- sqrt(as.numeric(lavaan::lavInspect(fit, "cov.lv")))
  grid <- al + sd0 * seq(-10, 10, length.out = 4001)
  Y    <- lavaan::lavInspect(fit, "data")
  post <- function(y) {
    lw <- stats::dnorm(grid, al, sd0, log = TRUE)
    for (j in colnames(Y)) {
      # lavaan lists the thresholds of an item as t1, t2, ...
      tt <- c(-Inf, est$tau[startsWith(rownames(est$tau), paste0(j, "|t")), 1], Inf)
      mu <- est$nu[j, 1] + est$lambda[j, 1] * grid
      s  <- sqrt(est$theta[j, j])
      lw <- lw + log(stats::pnorm((tt[y[j] + 1] - mu) / s) - stats::pnorm((tt[y[j]] - mu) / s))
    }
    w <- exp(lw - max(lw))
    w <- w / sum(w)
    m <- sum(w * grid)
    c(mean = m, sd = sqrt(sum(w * (grid - m)^2)))
  }

  x   <- matrix(pv$visual, nrow = nrow(Y))
  key <- apply(Y, 1L, paste, collapse = "")
  res <- t(vapply(split(seq_len(nrow(Y)), key), function(ix) {
    p <- post(Y[ix[1L], ])
    c(n = length(ix) * ncol(x), p, pv_mean = mean(x[ix, ]), pv_sd = stats::sd(as.vector(x[ix, ])))
  }, numeric(5)))
  z <- (res[, "pv_mean"] - res[, "mean"]) / (res[, "sd"] / sqrt(res[, "n"]))
  r <- res[, "pv_sd"] / res[, "sd"]
  expect_gt(nrow(res), 20L)
  expect_lt(max(abs(z)), 4.5)
  expect_lt(abs(mean(z)), 4 / sqrt(nrow(res)))
  # pooled per pattern: at least 900 draws each
  expect_lt(max(abs(r - 1)), 5 / sqrt(2 * (min(res[, "n"]) - 1)))
})

test_that("ordinal and mixed models: the draws have the moments of lavaan's EAP scores", {
  skip_on_cran()   # EAP by numerical integration and 3100 iterations per model
  for (nm in c("ord", "mixed", "mixed_mg")) {
    fit <- pv_fit(nm)
    lv  <- c("visual", "textual")
    ref <- pv_lav_eap(fit, lv)
    # thin = 10: the lag-1 autocorrelation of the kept draws is below 0.03
    pv  <- plausible_values(fit, n_draws = 300, thin = 10, seed = 13)
    expect_lt(max(abs(vapply(lv, function(k) pv_acf1(pv, k), numeric(1)))), 0.03, label = nm)
    expect_posterior(pv, lv, ref, label = nm)
  }
})

test_that("strongly discriminating binary items: the defaults give independent draws", {
  skip_on_cran()   # 3100 iterations for 500 cases
  # b6 has a standardized loading of about 0.94. Consecutive iterations of the
  # chain are strongly autocorrelated; at the default thinning the kept draws
  # are not.
  fit <- .fit_bin()
  pv  <- plausible_values(fit, n_draws = 100, seed = 14)
  expect_lt(abs(pv_acf1(pv, "F")), 0.03)
  expect_gt(pv_acf1(plausible_values(fit, n_draws = 100, thin = 1, seed = 14), "F"), 0.5)
  expect_posterior(pv, "F", pv_lav_eap(fit, "F"), label = ".fit_bin()")
})

test_that("delta and theta parameterizations give the same draws", {
  # With std.lv = TRUE both fits have the same latent metric. The latent
  # responses differ by a scale factor per item that cancels from the
  # posterior of eta, so the same random numbers give the same draws (up to
  # the convergence of the two fits).
  lv <- c("visual", "textual")
  for (group in list(NULL, "school")) {
    fd <- .fit_hs_ord(.pv_m2, std.lv = TRUE, group = group)
    ft <- .fit_hs_ord(.pv_m2, std.lv = TRUE, group = group, parameterization = "theta")
    pd <- plausible_values(fd, n_draws = 3, seed = 15)
    pt <- plausible_values(ft, n_draws = 3, seed = 15)
    expect_lt(max(abs(as.matrix(pd[lv]) - as.matrix(pt[lv]))), 1e-3)
    expect_gt(stats::sd(pd$visual), 0.3)
  }
})

test_that("ordinal models with missing data: missing responses are not truncated", {
  skip_on_cran()   # EAP by numerical integration
  d <- .hs_ord()
  d[c(3, 10), paste0("x", 1:6)] <- NA
  d[12, .pv_ord3] <- NA
  d$x2[7] <- NA
  d$x5[20:25] <- NA
  fit <- suppressWarnings(lavaan::cfa(.pv_m2, d, ordered = paste0("x", 1:6),
                                      missing = "pairwise"))
  lv  <- c("visual", "textual")
  pv  <- plausible_values(fit, n_draws = 300, thin = 10, seed = 16)
  empty <- pv$.rid %in% c(3L, 10L)
  expect_true(all(is.na(as.matrix(pv[empty, lv]))))
  expect_true(all(is.finite(as.matrix(pv[!empty, lv]))))
  expect_posterior(pv, lv, pv_lav_eap(fit, lv), label = "missing = \"pairwise\"")
})

test_that("residual covariances: draws of the latent responses item by item", {
  skip_on_cran()   # EAP by numerical integration, 1000 cases
  # Standardized residual covariance of about 0.46 between r1 and r2.
  # lavaan's EAP scores take it into account (local_independence = FALSE)
  # and differ from those that ignore it by up to 0.12, about four Monte Carlo
  # standard errors of the means. A sampler that ignored the residual
  # covariance when drawing y* gave mean(z^2) = 2.1 here.
  fit <- .fit_rescov()
  expect_gt(lavaan::lavInspect(fit, "est")$theta["r1", "r2"], 0.2)
  pv  <- plausible_values(fit, n_draws = 200, thin = 10, seed = 17)
  expect_lt(abs(pv_acf1(pv, "F")), 0.03)
  ref <- pv_lav_eap(fit, "F")
  out <- expect_posterior(pv, "F", ref, label = "r1 ~~ r2")

  # the comparison detects ignoring the residual covariance
  li <- lavaan::lavPredict(fit, method = "EAP", local_independence = TRUE)
  z_li <- (pv_moments(pv, "F")$mean - pv_stack(li)[, "F"]) / (ref$sd / sqrt(200))
  expect_gt(mean(z_li^2), mean(out$z^2) + 0.3)
})

test_that("residual covariance between an ordinal and a continuous item, with missing values", {
  skip_on_cran()   # 3100 iterations for 600 cases, item by item
  # Exact posterior of each case on a fine grid, without lavaan's scoring:
  # log prior + normal log densities of the observed continuous items + log
  # category probabilities of y2 and y1. The residuals of y1* and y3
  # correlate, so for a case with y3 observed y1* is normal given y3 with mean
  # mu1 + Theta13 / Theta33 * (y3 - mu3) and variance
  # Theta11 - Theta13^2 / Theta33; with y3 missing, y1* has its marginal
  # distribution. Every item has missing values.
  fit <- .fit_mixed_rescov()
  est <- lavaan::lavInspect(fit, "est")
  Th  <- est$theta
  expect_gt(Th["y1", "y3"] / sqrt(Th["y1", "y1"] * Th["y3", "y3"]), 0.3)
  Y <- lavaan::lavInspect(fit, "data")
  expect_true(all(colSums(is.na(Y)) > 0))
  both <- !is.na(Y[, "y1"]) & !is.na(Y[, "y3"])
  expect_gt(sum(both), 300L)

  al   <- as.numeric(lavaan::lavInspect(fit, "mean.lv"))
  sd0  <- sqrt(as.numeric(lavaan::lavInspect(fit, "cov.lv")))
  grid <- al + sd0 * seq(-10, 10, length.out = 4001)
  nu   <- est$nu[, 1]
  lam  <- est$lambda[, 1]
  mu   <- function(v) nu[[v]] + lam[[v]] * grid
  lcat <- function(v, k, m, s) {
    tt <- c(-Inf, est$tau[startsWith(rownames(est$tau), paste0(v, "|t")), 1], Inf)
    log(stats::pnorm((tt[k + 1] - m) / s) - stats::pnorm((tt[k] - m) / s))
  }
  ref <- t(apply(Y, 1L, function(y) {
    if (all(is.na(y))) return(c(NA_real_, NA_real_))
    lp <- stats::dnorm(grid, al, sd0, log = TRUE)
    for (v in c("y3", "y4", "y5")) {
      if (!is.na(y[[v]])) lp <- lp + stats::dnorm(y[[v]], mu(v), sqrt(Th[v, v]), log = TRUE)
    }
    if (!is.na(y[["y2"]])) lp <- lp + lcat("y2", y[["y2"]], mu("y2"), sqrt(Th["y2", "y2"]))
    if (!is.na(y[["y1"]])) {
      m1 <- mu("y1")
      s1 <- sqrt(Th["y1", "y1"])
      if (!is.na(y[["y3"]])) {
        m1 <- m1 + Th["y1", "y3"] / Th["y3", "y3"] * (y[["y3"]] - mu("y3"))
        s1 <- sqrt(Th["y1", "y1"] - Th["y1", "y3"]^2 / Th["y3", "y3"])
      }
      lp <- lp + lcat("y1", y[["y1"]], m1, s1)
    }
    w <- exp(lp - max(lp))
    w <- w / sum(w)
    m <- sum(w * grid)
    c(m, sqrt(sum(w * (grid - m)^2)))
  }))

  pv <- plausible_values(fit, n_draws = 300, thin = 10, seed = 23)
  expect_identical(is.na(pv$f[pv$.draw == 1]), is.na(ref[, 1]))
  expect_lt(abs(pv_acf1(pv, "f")), 0.03)
  expect_posterior(pv, "f", list(mean = ref[, 1, drop = FALSE], sd = ref[, 2, drop = FALSE]),
                   label = "y1 ~~ y3 with missing values")
})

test_that("the item-by-item sampler equals the vectorised one for a diagonal Theta", {
  fit  <- pv_fit("mixed")
  info <- model_info(fit)
  Y    <- .fs_plain_matrix(lavaan::lavInspect(fit, "data"))
  Y[cbind(c(1, 2, 5, 5), c(1, 4, 2, 5))] <- NA   # missing ordinal and continuous cells
  par  <- .pv_group_params(.pv_est_list(fit)[[1L]], lavaan::lavInspect(fit, "mean.lv"),
                           lavaan::lavInspect(fit, "cov.lv"), Y,
                           ov_ord = info$ov_ordinal, lv = info$latent_variables)
  run <- function(general, Theta = par$Theta) {
    withr::with_seed(18, .pv_gibbs(Y, ord = par$ord, L = par$L, nu = par$nu, Theta = Theta,
                                   tau = par$tau, alpha = par$alpha, Phi = par$Phi,
                                   n_draws = 4, burnin = 10, thin = 3, general = general))
  }
  a <- run(TRUE)
  b <- run(FALSE)
  expect_identical(dim(a), c(nrow(Y), 2L, 4L))
  expect_lt(max(abs(a - b)), 1e-10)
  expect_identical(run(NULL), b)   # chosen automatically for a diagonal Theta

  Theta <- par$Theta
  Theta["x4", "x5"] <- Theta["x5", "x4"] <- 0.05
  expect_error(run(FALSE, Theta), "diagonal Theta")
})

test_that("the truncated normal sampler is exact far in the tails", {
  # Mean of N(0, 1) truncated to (a, b], computed on the log scale in the tail
  # that holds the interval
  tn_mean <- function(a, b) {
    if (a > 0) return(-tn_mean(-b, -a))
    if (is.infinite(b)) {
      return(exp(stats::dnorm(a, log = TRUE) - stats::pnorm(a, lower.tail = FALSE, log.p = TRUE)))
    }
    la <- stats::pnorm(a, log.p = TRUE)
    lb <- stats::pnorm(b, log.p = TRUE)
    da <- stats::dnorm(a, log = TRUE)
    db <- stats::dnorm(b, log = TRUE)
    exp(db - lb) * expm1(da - db) / (-expm1(la - lb))
  }
  withr::local_seed(19)
  n <- 20000
  intervals <- list(c(-0.5, 1.2), c(-1, Inf), c(-Inf, 1), c(8, 9), c(-9, -8), c(30, 30.5),
                    c(40, Inf), c(-Inf, -40), c(99, 100), c(-100, -99), c(100, Inf),
                    c(-Inf, -100))
  for (iv in intervals) {
    x <- .pv_rtn(rep(0, n), rep(1, n), rep(iv[1], n), rep(iv[2], n))
    lab <- paste0("(", iv[1], ", ", iv[2], "]")
    expect_true(all(is.finite(x)), label = lab)
    expect_true(all(x >= iv[1] & x <= iv[2]), label = lab)
    expect_lt(abs(mean(x) - tn_mean(iv[1], iv[2])), 5 * stats::sd(x) / sqrt(n), label = lab)
  }
  # location and scale, vectorised over different intervals
  x <- .pv_rtn(rep(c(2, -1), n / 2), rep(c(0.5, 3), n / 2), rep(c(4, -Inf), n / 2),
               rep(c(Inf, -31), n / 2))
  x1 <- x[c(TRUE, FALSE)]
  x2 <- x[c(FALSE, TRUE)]
  expect_true(all(x1 >= 4) && all(x2 <= -31))
  expect_lt(abs(mean(x1) - (2 + 0.5 * tn_mean(4, Inf))), 5 * stats::sd(x1) / sqrt(n / 2))
  expect_lt(abs(mean(x2) - (-1 + 3 * tn_mean(-Inf, -10))), 5 * stats::sd(x2) / sqrt(n / 2))
  # distribution on a moderate interval
  x <- .pv_rtn(rep(0.3, n), rep(0.7, n), rep(-0.5, n), rep(1.2, n))
  cdf <- function(q) {
    (stats::pnorm(q, 0.3, 0.7) - stats::pnorm(-0.5, 0.3, 0.7)) /
      (stats::pnorm(1.2, 0.3, 0.7) - stats::pnorm(-0.5, 0.3, 0.7))
  }
  expect_gt(suppressWarnings(stats::ks.test(x, cdf)$p.value), 0.001)
  # no bounds: a plain normal draw
  x <- .pv_rtn(rep(2, n), rep(3, n), rep(-Inf, n), rep(Inf, n))
  expect_gt(stats::ks.test(x, "pnorm", 2, 3)$p.value, 0.001)
})

test_that("calibration: within bins of the draws, responses scatter around E[Y | draw]", {
  skip_on_cran()   # 4000 cases
  # Under the model, a plausible value and the responses have the joint
  # distribution of eta and the responses: given the draw, Y has the model's
  # distribution given eta = draw. Within bins of the draws the standardized
  # sum of y - E[Y | draw] (variance from the model) is then about N(0, 1).
  # Point scores fail the check (EBM below).
  calib_z <- function(fit, scores, n_bins = 10) {
    info <- model_info(fit)
    est  <- lavaan::lavInspect(fit, "est")
    par  <- .ordinal_params(fit, info)[[1L]]
    Y    <- lavaan::lavInspect(fit, "data")
    eta  <- as.matrix(scores[info$latent_variables])
    vapply(colnames(Y), function(j) {
      k <- colnames(est$lambda)[est$lambda[j, ] != 0]
      bins <- ceiling(rank(eta[, k], ties.method = "first") * n_bins / nrow(eta))
      if (j %in% info$ov_ordinal) {
        cats <- seq_along(par[[j]]$tau)
        cats <- c(cats, length(cats) + 1L)
        pr <- .ordinal_predict(par[[j]], eta, scores = cats)
        ey <- pr$mu
        vy <- drop(pr$probs %*% cats^2) - ey^2
      } else {
        ey <- est$nu[j, 1] + drop(eta[, colnames(est$lambda), drop = FALSE] %*% est$lambda[j, ])
        vy <- rep(est$theta[j, j], nrow(eta))
      }
      tapply(Y[, j] - ey, bins, sum) / sqrt(tapply(vy, bins, sum))
    }, numeric(n_bins))
  }
  # 60 standardized bin sums per model: P(max |z| > 4) < 0.004 for normal z
  fit_b <- .fit_bin(n = 4000)
  expect_lt(max(abs(calib_z(fit_b, plausible_values(fit_b, n_draws = 1, seed = 20)))), 4)
  ebm <- as.data.frame(unclass(lavaan::lavPredict(fit_b, method = "EBM")))
  expect_gt(max(abs(calib_z(fit_b, ebm))), 8)

  fit_m <- .fit_mixed(n = 4000, n_cat = 3, thr = c(-0.5, 0.5))
  expect_lt(max(abs(calib_z(fit_m, plausible_values(fit_m, n_draws = 1, seed = 20)))), 4)
})

# Errors --------------------------------------------------------------------------

test_that("plausible_values() rejects unsupported models with clear errors", {
  hs <- lavaan::HolzingerSwineford1939
  # Heywood cases
  expect_error(plausible_values(lavaan::cfa("visual =~ x1 + x2 + x3\n x1 ~~ 0*x1", hs)),
               "Theta.*not positive definite: zero or negative variance of x1")
  expect_error(plausible_values(suppressWarnings(
    lavaan::cfa(paste(.pv_m2, "\n visual ~~ 0*visual"), hs))),
    "latent variables.*not positive definite: zero or negative variance of visual")
  expect_error(plausible_values(suppressWarnings(
    lavaan::cfa(paste(.pv_m2, "\n visual ~~ 1*textual"), hs, std.lv = TRUE))),
    "latent variables.*not positive definite \\(smallest eigenvalue")
  expect_error(plausible_values(suppressWarnings(.fit_hs_ord(paste(.pv_m2, "\n x1 ~~ x2")))),
               "Theta.*not positive definite \\(smallest eigenvalue")
  expect_error(.pv_check_pd(matrix(c(1, 0, 0, -2), 2, dimnames = list(c("a", "b"), c("a", "b"))),
                            "M", " in group 'g'"),
               "M in group 'g' is not positive definite: zero or negative variance of b \\(-2\\)")
  # phantom latent variables: an indicator regressed on another
  expect_error(plausible_values(lavaan::cfa(paste(.pv_m2, "\n x1 ~ x4"), hs)),
               "enter a regression.*phantom latent variables\\): x1, x4")
  # exogenous observed covariates, conditional.x
  expect_error(plausible_values(lavaan::cfa("visual =~ x1 + x2 + x3\n visual ~ ageyr", hs)),
               "exogenous observed covariates \\(ageyr\\)")
  fit_cx <- .fit_hs_ord("visual =~ x1 + x2 + x3\n visual ~ x4", ordinal = .pv_ord3)
  expect_true(lavaan::lavInspect(fit_cx, "options")$conditional.x)
  expect_error(plausible_values(fit_cx), "covariates \\(x4\\) or with `conditional.x = TRUE`")
  # formative / composite latent variables
  fit_co <- suppressWarnings(lavaan::sem("comp <~ x1 + x2 + x3\n textual =~ x4 + x5 + x6\n textual ~ comp", hs))
  expect_error(plausible_values(fit_co), "formative or composite latent variables.*: comp\\.")
  # multilevel models
  fit_ml <- lavaan::sem("level: 1\n fw =~ y1 + y2 + y3\n level: 2\n fb =~ y1 + y2 + y3",
                        data = lavaan::Demo.twolevel, cluster = "cluster")
  expect_error(plausible_values(fit_ml), "Multilevel")
  # no raw data
  fit_ss <- lavaan::cfa("visual =~ x1 + x2 + x3", sample.cov = stats::cov(hs[.pv_ord3]),
                        sample.nobs = 301)
  expect_error(plausible_values(fit_ss), "needs the raw data")
  expect_error(plausible_values(list()), "lavaan")
})

test_that("plausible_values() checks its arguments", {
  fit <- .fit_cont()
  for (v in list(0, 1.5, "a", NA, c(1, 2), Inf)) {
    expect_error(plausible_values(fit, n_draws = v), "`n_draws` must be a single whole number")
  }
  expect_error(plausible_values(fit, burnin = -1), "`burnin` must be a single whole number of at least 0")
  expect_error(plausible_values(fit, burnin = 2.5), "`burnin`")
  expect_error(plausible_values(fit, thin = 0), "`thin` must be a single whole number of at least 1")
  for (v in list("a", 1.5, NA, c(1, 2), TRUE)) {
    expect_error(plausible_values(fit, seed = v), "`seed` must be NULL or a single whole number")
  }
  expect_no_error(plausible_values(fit, n_draws = 1, seed = -3, burnin = 0, thin = 1))
})

# Reuse by augment() and prepare() ----------------------------------------------

test_that("augment() and prepare() take one draw and refuse several", {
  for (nm in c("cont", "mixed_mg")) {
    fit <- pv_fit(nm)
    lv  <- lavaan::lavNames(fit, "lv")
    pv  <- plausible_values(fit, n_draws = 3, seed = 21)
    expect_error(augment(fit, data = pv), "holds 3 draws of plausible values", info = nm)
    expect_error(augment(fit, data = pv), "data\\[data\\$\\.draw == 1, \\]", info = nm)
    # detected by the column, also without the class
    expect_error(augment(fit, data = .fs_plain(pv)), "3 draws", info = nm)
    expect_error(augment(fit, data = split(.fs_plain(pv), pv$.gid)), "3 draws", info = nm)

    # One draw is used like factor scores: the same as a factor_scores() table
    # with these values
    one <- pv[pv$.draw == 2, ]
    fs  <- factor_scores(fit)
    fs[lv] <- one[lv]
    aug <- augment(fit, data = one)
    expect_equal(aug, augment(fit, data = fs), info = nm)
    expect_identical(class(aug), c("tbl_df", "tbl", "data.frame"), info = nm)
    expect_false(".draw" %in% names(aug), info = nm)
    expect_equal(prepare(fit, data = one, length.out = 5, plan = "sequential"),
                 prepare(fit, data = fs, length.out = 5, plan = "sequential"), info = nm)
  }
})
