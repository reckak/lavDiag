test_that("item_data returns list with original_data + metrics", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fit <- .fit_mixed(n = 500, n_cat = 4, thr = c(-1, 0, 1))  # mixed gives both branches to exercise code paths
  res <- item_data(fit, store_fits = FALSE, progress = FALSE, verbose = FALSE)
  expect_true(is.list(res))
  expect_true(all(c("original_data","metrics") %in% names(res)))
  expect_s3_class(res$original_data, "data.frame")
  expect_s3_class(res$metrics, "data.frame")
  expect_true(all(c("r2","rmse","mae") %in% names(res$metrics)))
})

# The metadata used to be the element `meta` and filled the console whenever
# the result was printed; they now live in an attribute that print() omits.
test_that("item_data stores the metadata in an attribute that print() omits", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fit <- .fit_cont()
  res <- item_data(fit, store_fits = FALSE, plan = "sequential",
                   progress = FALSE, verbose = FALSE)
  expect_s3_class(res, "lavdiag_item_data")
  expect_true(is.list(res))
  expect_identical(names(res), c("original_data", "metrics", "new_data"))

  meta <- attr(res, "lavdiag_item_meta", exact = TRUE)
  expect_type(meta, "list")
  expect_identical(meta$.meta_version, 1L)
  expect_setequal(meta$items, lavaan::lavNames(fit, "ov.ind"))
  expect_setequal(meta$latent, lavaan::lavNames(fit, "lv"))
  expect_identical(meta$prefixes$new_data$model,
                   c(est = "m_est_", lwr = "m_lwr_", upr = "m_upr_"))

  out <- utils::capture.output(ret <- withVisible(print(res)))
  expect_false(ret$visible)
  expect_identical(ret$value, res)
  expect_true(any(grepl("$original_data", out, fixed = TRUE)))
  expect_true(any(grepl("$metrics", out, fixed = TRUE)))
  expect_true(any(grepl("$new_data", out, fixed = TRUE)))
  expect_false(any(grepl("$meta", out, fixed = TRUE)))
  expect_false(any(grepl("loads_overall|prefixes|ord_value_map", out)))
  expect_false(any(grepl("attr(,", out, fixed = TRUE)))
  expect_identical(utils::tail(out, 1L),
                   "Metadata for item_plot(): attr(x, \"lavdiag_item_meta\")")
  # new_data is NULL with store_fits = FALSE
  expect_identical(out[which(out == "$new_data") + 1L], "NULL")

  # Arguments reach the print methods of the elements (n: tibble rows)
  out_n <- utils::capture.output(print(res, n = 2))
  expect_true(any(grepl("more rows", out_n, fixed = TRUE)))
  expect_lt(length(out_n), length(out))
})

# The empirical curves on the latent grid (new_data) come from the same GAM and
# the same transformation as those of the cases. The grid used to be scored as
# an ordered-categorical GAM for every mgcv extended family (all have
# getTheta()): for mgcv::betar(), the default for continuous items, its
# precision parameter served as a cut point and the curve was wrong, and for
# ordinal items under fam_ord = mgcv::betar() item_data() stopped.
test_that("item_data scores the latent grid of betar items with the betar GAM", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fit <- .fit_cont()
  res <- item_data(fit, plan = "sequential", progress = FALSE, verbose = FALSE)
  od  <- res$original_data
  nd  <- res$new_data
  sel <- nd$.latent_var == "F2"
  z   <- stats::qnorm(0.975)
  # mgcv's extended families keep theta in the environment of the family
  # object, which all fits of one item_data() call share in a sequential run:
  # each betar fit starts from the theta of the previous one and stops at a
  # slightly different optimum than a fresh fit. The first GAM (c3) starts
  # from the default, as the fits below do.
  for (j in c("c3", "c2", "c1")) {
    tol <- if (j == "c3") 1e-8 else 1e-5
    y  <- od[[j]]
    rj <- range(y)
    n  <- length(y)
    # Item rescaled to (0, 1) and squeezed away from 0 and 1, as for betar
    y01  <- ((y - rj[1]) / diff(rj) * (n - 1) + 0.5) / n
    back <- function(p) pmin(rj[2], pmax(rj[1], pmin(pmax(p, 1e-6), 1 - 1e-6) * diff(rj) + rj[1]))
    g <- mgcv::gam(y01 ~ s(F2), data = data.frame(y01 = y01, F2 = od$F2),
                   family = mgcv::betar(link = "logit"), method = "REML")
    expect_equal(od[[paste0("e_est_yhat_", j)]],
                 back(as.numeric(stats::predict(g, type = "response"))), tolerance = tol)
    pr <- stats::predict(g, newdata = data.frame(F2 = nd$F2[sel]), type = "link", se.fit = TRUE)
    expect_equal(nd[[paste0("e_est_", j, "_F2")]][sel], back(stats::plogis(pr$fit)),
                 tolerance = tol, info = j)
    expect_equal(nd[[paste0("e_lwr_", j, "_F2")]][sel], back(stats::plogis(pr$fit - z * pr$se.fit)),
                 tolerance = tol, info = j)
    expect_equal(nd[[paste0("e_upr_", j, "_F2")]][sel], back(stats::plogis(pr$fit + z * pr$se.fit)),
                 tolerance = tol, info = j)
  }
})

test_that("item_data works with fam_ord = mgcv::betar() and scores the grid with it", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fit <- .fit_hs_ord(model = "visual =~ x1 + x2 + x3")
  # 55 of 301 cases are re-scored (see the tests of the warning at the end)
  expect_warning(res <- item_data(fit, fam_ord = mgcv::betar(link = "logit"), plan = "sequential",
                                  progress = FALSE, verbose = FALSE), "re-scored with EBM")
  od  <- res$original_data
  nd  <- res$new_data
  # Items coded 1, 2, 3 rescaled to (0, 1) and squeezed away from 0 and 1
  n    <- nrow(od)
  y01  <- ((od$x1 - 1) / 2 * (n - 1) + 0.5) / n
  back <- function(p) pmin(3, pmax(1, pmin(pmax(p, 1e-6), 1 - 1e-6) * 2 + 1))
  g <- mgcv::gam(y01 ~ s(visual), data = data.frame(y01 = y01, visual = od$visual),
                 family = mgcv::betar(link = "logit"), method = "REML", select = TRUE)
  expect_equal(od$e_est_yhat_x1, back(as.numeric(stats::predict(g, type = "response"))),
               tolerance = 1e-8)
  expect_equal(nd$e_est_x1_visual,
               back(as.numeric(stats::predict(g, newdata = data.frame(visual = nd$visual),
                                              type = "response"))),
               tolerance = 1e-8)
})

test_that("item_data(plan = 'sequential') requests no local workers anywhere", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  local_mocked_bindings(.n_local_workers = function(...) stop("local workers requested"))
  local_restore_plan()
  fit <- .fit_mixed(n = 300, n_cat = 4, thr = c(-1, 0, 1))
  res <- item_data(fit, plan = "sequential", progress = FALSE, verbose = FALSE)
  expect_false(is.null(res$new_data))  # prepare() ran inside item_data()
  expect_true(inherits(future::plan(), "sequential"))
})

# Binary items: mgcv::ocat() cannot be fitted with two categories ("not enough
# finite derivatives"), so item_data() fits them with a logistic GAM.

test_that("item_data fits binary ordinal items with a logistic GAM", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fit <- .fit_bin(n = 500)
  # Six items: enough distinct factor scores for the default basis, so no
  # warning about the basis. One warning is about b6, which dominates the
  # factor (standardized loading 0.94): see the separation tests below. The
  # other is about the 105 of 500 cases re-scored with EBM.
  w <- character(0L)
  res <- withCallingHandlers(
    item_data(fit, plan = "sequential", progress = FALSE, verbose = FALSE),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  expect_length(w, 2L)
  expect_match(w[1L], "^item_data\\(\\): 105 of 500 cases \\(21%\\) .* re-scored with EBM")
  expect_match(w[2L], "(almost) determine the responses to: b6 (73% of cases).", fixed = TRUE)
  od  <- res$original_data
  items <- paste0("b", 1:6)

  # The items keep their codes 0 and 1. The empirical curve is P(y = 1 | F)
  # from a logistic GAM with the arguments of gam_args_ord.
  expect_true(all(od$b1 %in% c(0, 1)))
  g <- mgcv::gam(b1 ~ s(F), data = od, family = stats::binomial(),
                 method = "REML", select = TRUE)
  expect_equal(od$e_est_yhat_b1, as.numeric(stats::fitted(g)), tolerance = 1e-8)

  # The intercept is not penalized, so the mean fitted probability equals the
  # observed proportion: mean(e_est) = mean(y) for every item.
  for (j in items) {
    expect_equal(mean(od[[paste0("e_est_yhat_", j)]]), mean(od[[j]]), tolerance = 1e-6)
    expect_true(all(od[[paste0("e_lwr_yhat_", j)]] <= od[[paste0("e_est_yhat_", j)]] &
                      od[[paste0("e_est_yhat_", j)]] <= od[[paste0("e_upr_yhat_", j)]]))
  }
  expect_true(all(is.finite(res$metrics$r2)))
  expect_true(all(is.finite(res$metrics$c_e)))

  # The latent grid is scored with the same GAM
  nd <- res$new_data
  expect_false(is.null(nd))
  expect_equal(nd$e_est_b1_F,
               as.numeric(stats::predict(g, newdata = data.frame(F = nd$F), type = "response")),
               tolerance = 1e-8)
  expect_true(all(nd$e_lwr_b1_F <= nd$e_est_b1_F & nd$e_est_b1_F <= nd$e_upr_b1_F))
})

test_that("item_data fits binary ordinal items in each group", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fit <- .fit_bin(n = 1000, groups = TRUE)
  expect_warning(res <- item_data(fit, plan = "sequential", progress = FALSE, verbose = FALSE),
                        "217 of 1000 cases .* re-scored with EBM")
  od  <- res$original_data
  expect_equal(nrow(res$metrics), 12L)
  for (g in 1:2) {
    rows <- od$.gid == g
    for (j in paste0("b", 1:6)) {
      expect_equal(mean(od[[paste0("e_est_yhat_", j)]][rows]), mean(od[[j]][rows]),
                   tolerance = 1e-6)
    }
  }
})

test_that("item_data(fam_cont = 'ocat') fits two-valued continuous items with a logistic GAM", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fit <- .fit_bin(n = 500, ordered = FALSE)  # 0/1 items fitted as continuous
  res <- item_data(fit, fam_cont = "ocat", plan = "sequential",
                   progress = FALSE, verbose = FALSE)
  od  <- res$original_data

  # Continuous items keep their 0/1 values: the curve is P(y = 1 | F)
  g <- mgcv::gam(b1 ~ s(F), data = od, family = stats::binomial(), method = "REML")
  expect_equal(od$e_est_yhat_b1, as.numeric(stats::fitted(g)), tolerance = 1e-8)
  for (j in paste0("b", 1:6)) {
    expect_equal(mean(od[[paste0("e_est_yhat_", j)]]), mean(od[[j]]), tolerance = 1e-6)
  }
  nd <- res$new_data
  expect_equal(nd$e_est_b1_F,
               as.numeric(stats::predict(g, newdata = data.frame(F = nd$F), type = "response")),
               tolerance = 1e-8)
})

# Few distinct factor scores: a smooth needs at least as many distinct
# covariate values as its basis dimension (mgcv default k = 10).

test_that(".gam_formula limits the basis dimension to the distinct scores", {
  d <- data.frame(F1 = rep(1:20, 2), F2 = rep(c(-1, 0, 0.5, 1, 2), 8),
                  F3 = rep(c(-1, 1), 20), F4 = rep(1:3, length.out = 40))
  f <- .gam_formula(d, c("F1", "F2", "F3", "F4"))
  expect_equal(deparse(f[[3L]]), "s(F1) + s(F2, k = 5) + F3 + s(F4, k = 3)")
  expect_equal(deparse(f[[2L]]), "y_resp")
  # Missing and non-finite scores do not count as distinct values
  d$F2[1:3] <- c(NA, Inf, NaN)
  expect_equal(deparse(.gam_formula(d, "F2")[[3L]]), "s(F2, k = 5)")
})

test_that("item_data works with a factor of three binary items (8 distinct scores)", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fit <- .fit_ord(n = 500)  # o1-o3 binary: at most 2^3 = 8 distinct factor scores
  # Collect warnings: lavDiag's, and mgcv's about the unstable REML fits
  w <- character(0L)
  res <- withCallingHandlers(
    item_data(fit, plan = "sequential", progress = FALSE, verbose = FALSE),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  od  <- res$original_data
  n_u <- length(unique(od$F1))
  expect_lt(n_u, 10L)
  expect_true(any(grepl(sprintf("fewer than 10 distinct values: F1 (%d)", n_u), w, fixed = TRUE)))

  g <- suppressWarnings(mgcv::gam(I(o1 - 1) ~ s(F1, k = n_u), data = od,
                                  family = stats::binomial(), method = "REML", select = TRUE))
  expect_equal(od$e_est_yhat_o1, 1 + as.numeric(stats::fitted(g)), tolerance = 1e-8)
  for (j in c("o1", "o2", "o3")) {
    expect_equal(mean(od[[paste0("e_est_yhat_", j)]]), mean(od[[j]]), tolerance = 1e-6)
  }
  expect_true(all(is.finite(res$metrics$c_e)))
  expect_equal(res$new_data$e_est_o1_F1,
               1 + as.numeric(stats::predict(g, newdata = data.frame(F1 = res$new_data$F1),
                                             type = "response")),
               tolerance = 1e-8)
})

test_that("item_data works with binary and continuous items in one model", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fit <- .fit_binary_mixed()
  expect_no_warning(
    res <- item_data(fit, plan = "sequential", progress = FALSE, verbose = FALSE)
  )
  od  <- res$original_data
  expect_equal(nrow(res$metrics), 6L)
  expect_true(all(is.finite(res$metrics$r2)))
  # Rows without factor scores get no prediction; over the fitted rows the
  # logistic GAM reproduces the observed proportion
  for (j in c("o1", "o2", "o3")) {
    e  <- od[[paste0("e_est_yhat_", j)]]
    ok <- is.finite(e)
    expect_identical(ok, is.finite(od$F1))
    expect_equal(mean(e[ok]), mean(od[[j]][ok]), tolerance = 1e-6)
  }
})

test_that("item_data warns and returns NA curves for an item whose GAM cannot be fitted", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  # With the factor scores of extreme_rule = "mad" (the default before the rule
  # "se"), which keeps the arbitrary ML values of many cases without an ML
  # estimate, the scores of speed separate the three categories of x9 but for
  # one case, and the ordered-categorical GAM has no finite estimate. mgcv
  # stopped item_data() with "inner loop 1; can't correct step size".
  fit <- .fit_hs_ord()
  fs  <- factor_scores(fit, extreme_rule = "mad", workers = 1)
  w <- character(0L)
  res <- withCallingHandlers(
    item_data(fit, data = fs, plan = "sequential", progress = FALSE, verbose = FALSE),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  od <- res$original_data
  s  <- od$speed[order(od$speed)]
  y9 <- od$x9[order(od$speed)]
  expect_lte(sum(diff(y9) < 0), 1L)  # x9 is (almost) a step function of the score

  # The other items are fitted as before
  items <- paste0("x", 1:8)
  expect_true(all(vapply(od[paste0("e_est_yhat_", items)], function(x) all(is.finite(x)), logical(1L))))
  g8 <- suppressWarnings(mgcv::gam(x8 ~ s(speed), data = od, family = mgcv::ocat(R = 3),
                                   method = "REML", select = TRUE))
  expect_equal(od$e_est_yhat_x8,
               as.numeric(stats::predict(g8, type = "response") %*% 1:3), tolerance = 1e-8)

  # x9: if mgcv cannot fit the GAM (it may in another version), one warning
  # names the item with mgcv's message and its empirical results are NA
  skip_if(all(is.finite(od$e_est_yhat_x9)), "mgcv fitted the GAM of x9")
  w9 <- grep("could not be fitted for: x9 (mgcv: ", w, fixed = TRUE, value = TRUE)
  expect_length(w9, 1L)
  expect_true(all(is.na(unlist(od[paste0(c("e_est", "e_lwr", "e_upr"), "_yhat_x9")]))))
  m9 <- res$metrics[res$metrics$item == "x9", ]
  expect_true(all(is.na(unlist(m9[c("c_e", "r2", "rmse", "mae", "r2_pen", "rmse_pen", "mae_pen")]))))
  expect_true(all(is.finite(res$metrics$r2[res$metrics$item != "x9"])))
  expect_true(all(is.finite(od$m_est_yhat_x9)))
  nd <- res$new_data
  expect_true(all(is.na(unlist(nd[paste0(c("e_est", "e_lwr", "e_upr"), "_x9_speed")]))))
  expect_true(all(is.finite(nd$e_est_x8_speed[nd$.latent_var == "speed"])))
  expect_s3_class(item_plot(res, latent = "speed"), "ggplot")
})

# These two warning tests use identical scores and vary only the GAM step.
mixed_fixture <- local({
  fixture <- NULL
  function() {
    if (is.null(fixture)) {
      fit <- .fit_mixed_mg()
      fixture <<- list(fit = fit, data = factor_scores(fit, se = TRUE, workers = 1))
    }
    fixture
  }
})

test_that("item_data reports GAM failures by item and group and keeps other errors", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fit <- mixed_fixture()$fit
  d   <- mixed_fixture()$data
  j   <- model_info(fit)$observed_variables[1L]
  lab <- model_info(fit)$group_labels
  real_fit <- .fit_gam_models
  n_call <- 0L
  # The first GAM (first item, first group) fails as mgcv would
  testthat::local_mocked_bindings(.fit_gam_models = function(...) {
    n_call <<- n_call + 1L
    if (n_call == 1L) {
      stop(structure(class = c("lavdiag_gam_fit_error", "error", "condition"),
                     list(message = "inner loop 1; can't correct step size", call = NULL)))
    }
    real_fit(...)
  })
  w <- character(0L)
  res <- withCallingHandlers(
    item_data(fit, data = d, plan = "sequential", progress = FALSE, verbose = FALSE),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(any(grepl(
    sprintf("could not be fitted for: %s, group %s (mgcv: inner loop 1; can't correct step size).", j, lab[1L]),
    w, fixed = TRUE)))
  od <- res$original_data
  e  <- od[[paste0("e_est_yhat_", j)]]
  expect_true(all(is.na(e[od$.gid == 1L])))
  expect_true(any(is.finite(e[od$.gid == 2L])))
  expect_identical(is.na(res$metrics$r2), res$metrics$item == j & res$metrics$.gid == 1L)

  # An error that does not come from mgcv::gam() is not turned into a warning
  testthat::local_mocked_bindings(.fit_gam_models = function(...) stop("some other error"))
  expect_error(
    suppressWarnings(item_data(fit, data = d, plan = "sequential", progress = FALSE, verbose = FALSE)),
    "some other error"
  )
})

test_that(".fit_gam_models signals mgcv errors with a class and mgcv's message", {
  d <- data.frame(y_resp = rep(c(0, 1), 10), F1 = rep(1:5, 4))
  # A basis larger than the number of distinct covariate values: mgcv stops
  e <- tryCatch(
    .fit_gam_models(d, y_resp ~ s(F1, k = 10), stats::gaussian(), list(method = "REML")),
    error = function(e) e
  )
  expect_s3_class(e, "lavdiag_gam_fit_error")
  expect_match(conditionMessage(e), "fewer unique covariate combinations")
})

test_that(".gam_separation gives the share of cases with fitted probability 1", {
  set.seed(1)
  x <- seq(-2, 2, length.out = 200)
  # A step at 0 with two cases out of order (with none, mgcv may stop): most
  # cases get their observed category with probability 1
  d <- data.frame(y_resp = as.integer(x > 0), F1 = x)
  d$y_resp[c(99L, 102L)] <- c(1L, 0L)
  g <- suppressWarnings(mgcv::gam(y_resp ~ s(F1), data = d, family = stats::binomial(), method = "REML"))
  expect_gt(.gam_separation(g), .gam_separation_share)
  # A moderate logistic curve: no case does
  d$y_resp <- stats::rbinom(200, 1, stats::plogis(x))
  g <- mgcv::gam(y_resp ~ s(F1), data = d, family = stats::binomial(), method = "REML")
  expect_identical(.gam_separation(g), 0)
  # Ordered categories: the share is that of P(observed category) > 1 - eps
  d$y_resp <- findInterval(x + stats::rlogis(200), c(-1, 1)) + 1L
  g <- mgcv::gam(y_resp ~ s(F1), data = d, family = mgcv::ocat(R = 3), method = "REML")
  P <- stats::predict(g, type = "response")
  p <- P[cbind(seq_len(200), d$y_resp)]
  expect_identical(.gam_separation(g), 0)
  expect_identical(.gam_separation(g, eps = 0.5), mean(p > 0.5))
  expect_gt(.gam_separation(g, eps = 0.5), 0)
  # Not defined for other families and for missing fits
  g <- mgcv::gam(F1 ~ s(y_resp, k = 3), data = d)
  expect_identical(.gam_separation(g), NA_real_)
  expect_identical(.gam_separation(NULL), NA_real_)
})

test_that("item_data warns when a fitted GAM is a step function of the factor scores", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  # With parameterization = "theta" mgcv fits the GAM of x9 that it cannot fit
  # with "delta" (see the test above): the "mad" scores separate the
  # categories of x9 in the same way and the fit has a second cut point above
  # 100.
  fit <- .fit_hs_ord(parameterization = "theta")
  fs  <- factor_scores(fit, extreme_rule = "mad", workers = 1)
  w <- character(0L)
  res <- withCallingHandlers(
    item_data(fit, data = fs, plan = "sequential", progress = FALSE, verbose = FALSE),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  od <- res$original_data
  skip_if(anyNA(od$e_est_yhat_x9), "mgcv did not fit the GAM of x9")
  ws <- grep("(almost) determine the responses to: ", w, fixed = TRUE, value = TRUE)
  expect_length(ws, 1L)
  # x9 only, with the share of .gam_separation() for the same GAM
  g <- suppressWarnings(mgcv::gam(x9 ~ s(speed), data = od, family = mgcv::ocat(R = 3),
                                  method = "REML", select = TRUE))
  share <- .gam_separation(g)
  expect_gt(share, .gam_separation_share)
  expect_match(ws, sprintf("responses to: x9 (%.0f%% of cases). ", 100 * share), fixed = TRUE)
  # The results are kept: the curve is that of the GAM, the metrics are finite
  expect_equal(od$e_est_yhat_x9,
               as.numeric(stats::predict(g, type = "response") %*% 1:3), tolerance = 1e-6)
  expect_true(all(is.finite(res$metrics$r2)))
})

test_that("item_data names the group of a step-function GAM", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fit <- mixed_fixture()$fit
  d   <- mixed_fixture()$data
  lab <- model_info(fit)$group_labels
  testthat::local_mocked_bindings(.gam_separation = function(fit, ...) {
    if (identical(fit$family$family, "binomial")) 0.8 else NA_real_
  })
  w <- character(0L)
  res <- withCallingHandlers(
    item_data(fit, data = d, plan = "sequential", progress = FALSE, verbose = FALSE),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  ws <- grep("(almost) determine the responses to: ", w, fixed = TRUE, value = TRUE)
  expect_length(ws, 1L)
  expect_match(ws, sprintf("o3, group %s (80%% of cases); o3, group %s (80%% of cases); o2, group %s",
                           lab[1L], lab[2L], lab[1L]), fixed = TRUE)
  expect_false(grepl("c1", ws, fixed = TRUE))  # continuous items are not checked
})

# Plausible values (scores = "pv") ---------------------------------------------

# One run per fixture, reused by the tests below
pv_fixture <- local({
  cache <- list()
  function(name) {
    if (is.null(cache[[name]])) {
      cache[[name]] <<- switch(
        name,
        cont = {
          fit <- .fit_cont()
          list(fit = fit, pv = plausible_values(fit, n_draws = 5, seed = 11),
               res = item_data(fit, scores = "pv", seed = 11, fam_cont = stats::gaussian(),
                               plan = "sequential", progress = FALSE, verbose = FALSE))
        },
        bin = {
          fit <- .fit_bin(n = 300)
          list(fit = fit, pv = plausible_values(fit, n_draws = 5, seed = 3),
               res = suppressWarnings(item_data(fit, scores = "pv", seed = 3, plan = "sequential",
                                                progress = FALSE, verbose = FALSE)))
        }
      )
    }
    cache[[name]]
  }
})

# Rubin's rules with the asymmetric interval of item_data(), computed here
# from the per-draw curves (columns = draws)
rubin_by_hand <- function(est, lwr, upr, level = 0.95) {
  M <- ncol(est)
  z <- stats::qnorm(1 - (1 - level) / 2)
  q <- rowMeans(est)
  W <- rowMeans(((upr - lwr) / (2 * z))^2)
  B <- apply(est, 1L, stats::var)
  Tt <- W + (1 + 1 / M) * B
  df <- (M - 1) * (1 + W / ((1 + 1 / M) * B))^2
  r <- stats::qt(1 - (1 - level) / 2, df) * sqrt(Tt) / (z * sqrt(W))
  list(est = unname(q), lwr = unname(q - r * (q - rowMeans(lwr))),
       upr = unname(q + r * (rowMeans(upr) - q)))
}

test_that("item_data(scores = 'pv') returns one block of rows per draw", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fx  <- pv_fixture("cont")
  res <- fx$res
  od  <- res$original_data
  n   <- lavaan::lavInspect(fx$fit, "nobs")
  expect_s3_class(res, "lavdiag_item_data")
  expect_identical(names(od)[1:4], c(".rid", ".gid", ".group", ".draw"))
  expect_type(od$.draw, "integer")
  expect_identical(od$.draw, rep(1:5, each = n))
  expect_identical(od$.rid, rep(fx$pv$.rid[fx$pv$.draw == 1L], 5))
  # The latent column holds the plausible values of each draw
  expect_identical(od$F2, fx$pv$F2)
  # Each draw's model-based predictions are augment() on that draw
  aug3 <- augment(fx$fit, data = fx$pv[fx$pv$.draw == 3L, ])
  expect_equal(od$m_est_yhat_c3[od$.draw == 3L], aug3$.yhat_c3, tolerance = 1e-12)

  meta <- attr(res, "lavdiag_item_meta")
  expect_identical(meta[c("scores", "n_draws", "seed")], list(scores = "pv", n_draws = 5L, seed = 11))
  m <- res$metrics
  expect_identical(names(m), c(".gid", ".group", "item", "type", "n_eff", "c_m", "c_e", "k_eff",
                               "r2", "rmse", "mae", "r2_pen", "rmse_pen", "mae_pen"))
  # n_eff counts the cases of one draw, not cases x draws
  expect_identical(m$n_eff, rep(as.integer(n), 3L))
  # Metrics: per draw from original_data, then pooled
  for (j in m$item) {
    per <- vapply(1:5, function(d) {
      x <- od[[paste0("m_est_yhat_", j)]][od$.draw == d]
      y <- od[[paste0("e_est_yhat_", j)]][od$.draw == d]
      c(r2 = stats::cor(x, y)^2, mse = mean((y - x)^2), mae = mean(abs(y - x)))
    }, numeric(3L))
    mj <- m[m$item == j, ]
    expect_equal(mj$r2, mean(per["r2", ]), tolerance = 1e-12, info = j)
    expect_equal(mj$rmse, sqrt(mean(per["mse", ])), tolerance = 1e-12, info = j)
    expect_equal(mj$mae, mean(per["mae", ]), tolerance = 1e-12, info = j)
  }

  # Factor scores: no .draw, and the metadata say so
  ml <- item_data(fx$fit, plan = "sequential", store_fits = FALSE, progress = FALSE, verbose = FALSE)
  expect_false(".draw" %in% names(ml$original_data))
  expect_identical(attr(ml, "lavdiag_item_meta")[c("scores", "n_draws", "seed")],
                   list(scores = "ml", n_draws = NA_integer_, seed = NULL))
})

test_that("item_data(scores = 'pv') pools the draws by Rubin's rules on one grid", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fx <- pv_fixture("cont")
  nd <- fx$res$new_data
  pv <- fx$pv
  # The grid spans the intersection of the ranges of the draws
  lo <- max(tapply(pv$F2, pv$.draw, min))
  hi <- min(tapply(pv$F2, pv$.draw, max))
  expect_equal(range(nd$F2), c(lo, hi))
  for (d in 1:5) {
    expect_true(all(nd$F2 >= min(pv$F2[pv$.draw == d]) & nd$F2 <= max(pv$F2[pv$.draw == d])))
  }
  # Per-draw Gaussian GAMs, computed here, and their pooled curve
  z <- stats::qnorm(0.975)
  for (j in c("c3", "c1")) {
    per <- lapply(1:5, function(d) {
      g <- mgcv::gam(stats::as.formula(paste(j, "~ s(F2)")), data = pv[pv$.draw == d, ], method = "REML")
      p <- stats::predict(g, newdata = data.frame(F2 = nd$F2), se.fit = TRUE)
      cbind(est = p$fit, lwr = p$fit - z * p$se.fit, upr = p$fit + z * p$se.fit)
    })
    pick <- function(s) sapply(per, function(p) p[, s])
    hand <- rubin_by_hand(pick("est"), pick("lwr"), pick("upr"))
    expect_equal(nd[[paste0("e_est_", j, "_F2")]], hand$est, tolerance = 1e-8, info = j)
    expect_equal(nd[[paste0("e_lwr_", j, "_F2")]], hand$lwr, tolerance = 1e-8, info = j)
    expect_equal(nd[[paste0("e_upr_", j, "_F2")]], hand$upr, tolerance = 1e-8, info = j)
    # Not narrower than the mean per-draw interval
    expect_true(all(nd[[paste0("e_lwr_", j, "_F2")]] <= rowMeans(pick("lwr")) + 1e-12))
    expect_true(all(nd[[paste0("e_upr_", j, "_F2")]] >= rowMeans(pick("upr")) - 1e-12))
  }
})

test_that("item_data(scores = 'pv') keeps the asymmetry of logistic intervals", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fx <- pv_fixture("bin")
  nd <- fx$res$new_data
  pv <- fx$pv
  z  <- stats::qnorm(0.975)
  per <- lapply(1:5, function(d) {
    g <- mgcv::gam(b2 ~ s(F), data = pv[pv$.draw == d, ], family = stats::binomial(),
                   method = "REML", select = TRUE)
    p <- stats::predict(g, newdata = data.frame(F = nd$F), type = "link", se.fit = TRUE)
    cbind(est = stats::plogis(p$fit), lwr = stats::plogis(p$fit - z * p$se.fit),
          upr = stats::plogis(p$fit + z * p$se.fit))
  })
  pick <- function(s) sapply(per, function(p) p[, s])
  hand <- rubin_by_hand(pick("est"), pick("lwr"), pick("upr"))
  hand$lwr <- pmax(0, hand$lwr)
  hand$upr <- pmin(1, hand$upr)
  expect_equal(nd$e_est_b2_F, hand$est, tolerance = 1e-7)
  expect_equal(nd$e_lwr_b2_F, hand$lwr, tolerance = 1e-7)
  expect_equal(nd$e_upr_b2_F, hand$upr, tolerance = 1e-7)
  expect_true(all(nd$e_lwr_b2_F >= 0 & nd$e_upr_b2_F <= 1))
  # The pooled interval is asymmetric where the per-draw intervals are
  asym <- (nd$e_upr_b2_F - nd$e_est_b2_F) / (nd$e_est_b2_F - nd$e_lwr_b2_F)
  expect_gt(max(abs(log(asym))), 0.2)
})

test_that("item_data(scores = 'pv') with one draw gives that draw's curves", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fit <- .fit_cont()
  res <- item_data(fit, scores = "pv", n_draws = 1, seed = 5, plan = "sequential",
                   progress = FALSE, verbose = FALSE)
  # The same draw, without .draw, used as factor scores
  pv1 <- plausible_values(fit, n_draws = 1, seed = 5)
  pv1 <- tibble::as_tibble(.fs_plain(pv1))[setdiff(names(pv1), ".draw")]
  one <- item_data(fit, data = pv1, plan = "sequential", progress = FALSE, verbose = FALSE)
  expect_identical(res$new_data, one$new_data)
  expect_identical(res$metrics, one$metrics)
  expect_identical(res$original_data[setdiff(names(res$original_data), ".draw")],
                   one$original_data)
})

test_that("item_data(scores = 'pv') is reproducible with seed", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fit <- .fit_cont()
  run <- function(...) {
    item_data(fit, scores = "pv", n_draws = 2, store_fits = FALSE, plan = "sequential",
              progress = FALSE, verbose = FALSE, ...)
  }
  a <- run(seed = 7)
  expect_identical(run(seed = 7), a)
  expect_false(identical(run(seed = 8)$original_data$F2, a$original_data$F2))
  expect_false(identical(run()$original_data$F2, run()$original_data$F2))
})

test_that("item_data resolves scores, data, n_draws and seed", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fit <- .fit_cont()
  pv  <- plausible_values(fit, n_draws = 2, seed = 1)
  fs  <- factor_scores(fit, se = TRUE)
  run <- function(...) {
    item_data(fit, ..., store_fits = FALSE, plan = "sequential", progress = FALSE, verbose = FALSE)
  }
  # data with .draw and no `scores`: plausible values, draws from the table
  r <- run(data = pv)
  expect_identical(attr(r, "lavdiag_item_meta")[c("scores", "n_draws", "seed")],
                   list(scores = "pv", n_draws = 2L, seed = 1))
  expect_identical(unique(r$original_data$.draw), 1:2)
  # ... also without the class and the attribute; then the seed is unknown
  r <- run(data = tibble::as_tibble(.fs_plain(pv)))
  expect_identical(attr(r, "lavdiag_item_meta")$seed, NULL)
  expect_identical(attr(r, "lavdiag_item_meta")$n_draws, 2L)
  # ... and with draws other than 1, 2, ...
  r <- run(data = pv[pv$.draw == 2L, ])
  expect_identical(unique(r$original_data$.draw), 2L)
  # data with .draw and scores = "ml": error; scores = "pv" is fine
  expect_error(run(data = pv, scores = "ml"), "holds plausible values")
  expect_no_warning(run(data = pv, scores = "pv"))
  # data with .draw and n_draws or seed: ignored, with a warning
  expect_warning(run(data = pv, n_draws = 3), "`n_draws` and `seed` are ignored")
  expect_warning(run(data = pv, seed = 2), "`n_draws` and `seed` are ignored")
  # data without .draw and scores = "pv": error
  expect_error(run(data = fs, scores = "pv"), "has no column `.draw`")
  # scores = "ml" with n_draws or seed: ignored, with a warning
  expect_warning(run(n_draws = 3), "used only with `scores = \"pv\"`")
  # invalid n_draws and seed
  expect_error(run(scores = "pv", n_draws = 0), "`n_draws` must be")
  expect_error(run(scores = "pv", n_draws = 1.5), "`n_draws` must be")
  expect_error(run(scores = "pv", seed = "a"), "`seed` must be")
  expect_error(run(scores = "pv", seed = c(1, 2)), "`seed` must be")
  expect_error(run(scores = "nope"), "should be one of")
})

test_that("item_data(scores = 'pv') pools over the draws in which the GAM was fitted", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fit <- .fit_bin(n = 300)
  pv  <- plausible_values(fit, n_draws = 3, seed = 3)
  real_fit <- .fit_gam_models
  n_call <- 0L
  # The tasks run item by item within a draw (six items, one GAM each): b1
  # fails in draw 2 (call 7), b2 in all three draws (calls 2, 8, 14)
  testthat::local_mocked_bindings(.fit_gam_models = function(...) {
    n_call <<- n_call + 1L
    if (n_call %in% c(2L, 7L, 8L, 14L)) {
      stop(structure(class = c("lavdiag_gam_fit_error", "error", "condition"),
                     list(message = "inner loop 1; can't correct step size", call = NULL)))
    }
    real_fit(...)
  })
  w <- character(0L)
  res <- withCallingHandlers(
    item_data(fit, data = pv, plan = "sequential", progress = FALSE, verbose = FALSE),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  wf <- grep("could not be fitted for: ", w, fixed = TRUE, value = TRUE)
  expect_length(wf, 1L)
  expect_match(wf, "b1 (1 of 3 draws; mgcv: inner loop 1; can't correct step size); b2 (3 of 3 draws; mgcv: inner loop 1; can't correct step size).", fixed = TRUE)
  expect_match(wf, "pooled over the other draws", fixed = TRUE)
  od <- res$original_data
  expect_true(all(is.na(od$e_est_yhat_b1[od$.draw == 2L])))
  expect_true(all(is.finite(od$e_est_yhat_b1[od$.draw != 2L])))
  expect_true(all(is.na(od$e_est_yhat_b2)))
  # b1: pooled over draws 1 and 3, computed here
  nd <- res$new_data
  z  <- stats::qnorm(0.975)
  per <- lapply(c(1L, 3L), function(d) {
    g <- mgcv::gam(b1 ~ s(F), data = pv[pv$.draw == d, ], family = stats::binomial(),
                   method = "REML", select = TRUE)
    p <- stats::predict(g, newdata = data.frame(F = nd$F), type = "link", se.fit = TRUE)
    cbind(est = stats::plogis(p$fit), lwr = stats::plogis(p$fit - z * p$se.fit),
          upr = stats::plogis(p$fit + z * p$se.fit))
  })
  pick <- function(s) sapply(per, function(p) p[, s])
  hand <- rubin_by_hand(pick("est"), pick("lwr"), pick("upr"))
  expect_equal(nd$e_est_b1_F, hand$est, tolerance = 1e-7)
  expect_equal(nd$e_lwr_b1_F, pmax(0, hand$lwr), tolerance = 1e-7)
  expect_equal(nd$e_upr_b1_F, pmin(1, hand$upr), tolerance = 1e-7)
  # b2: no curve, NA metrics
  expect_true(all(is.na(unlist(nd[paste0(c("e_est", "e_lwr", "e_upr"), "_b2_F")]))))
  m <- res$metrics
  expect_true(all(is.na(unlist(m[m$item == "b2", c("c_e", "r2", "rmse", "mae")]))))
  expect_identical(m$n_eff[m$item == "b2"], 0L)
  expect_true(all(is.finite(m$r2[m$item != "b2"])))
  expect_identical(m$n_eff[m$item == "b1"], 300L)
})

test_that(".item_data_pool handles one draw, zero variances and bounds", {
  est <- cbind(c(0.5, 0.2, 0.9), c(0.5, 0.3, 0.95))
  lwr <- est - 0.1
  upr <- est + 0.1
  # One draw: unchanged
  one <- .item_data_pool(est[, 1, drop = FALSE], lwr[, 1, drop = FALSE], upr[, 1, drop = FALSE])
  expect_identical(one, list(est = est[, 1], lwr = lwr[, 1], upr = upr[, 1]))
  # B = 0 in row 1: the mean interval; the others are widened
  p <- .item_data_pool(est, lwr, upr)
  expect_equal(p$est, rowMeans(est))
  expect_equal(c(p$lwr[1], p$upr[1]), c(0.4, 0.6))
  expect_true(all(p$upr[2:3] - p$lwr[2:3] > 0.2))
  # Bounds clamp the interval
  pb <- .item_data_pool(est, lwr, upr, bounds = c(0, 1))
  expect_identical(pb$upr[3], 1)
  # W = 0 (zero-width intervals): symmetric t interval, no NaN
  p0 <- .item_data_pool(est, est, est)
  expect_false(anyNA(unlist(p0)))
  expect_equal(c(p0$lwr[1], p0$upr[1]), c(0.5, 0.5))
  B <- apply(est, 1, stats::var)
  expect_equal(p0$upr[2] - p0$est[2], stats::qt(0.975, 1) * sqrt(1.5 * B[2]))
})

test_that("item_data(scores = 'pv') runs for ordinal, mixed and multi-group models", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fits <- list(
    ordinal = .fit_hs_ord(model = "visual =~ x1 + x2 + x3\n textual =~ x4 + x5 + x6"),
    mixed   = .fit_mixed(n = 300, n_cat = 4, thr = c(-1, 0, 1)),
    mg      = .fit_bin(n = 400, groups = TRUE)
  )
  for (nm in names(fits)) {
    fit  <- fits[[nm]]
    info <- model_info(fit)
    res  <- suppressWarnings(item_data(fit, scores = "pv", n_draws = 2, seed = 1,
                                       plan = "sequential", progress = FALSE, verbose = FALSE))
    od <- res$original_data
    n  <- sum(unlist(lavaan::lavInspect(fit, "nobs")))
    expect_identical(nrow(od), 2L * n, info = nm)
    expect_identical(nrow(res$metrics), length(info$observed_variables) * info$n_groups, info = nm)
    expect_true(all(res$metrics$n_eff > 0L), info = nm)
    nd <- res$new_data
    ecols <- grep("^e_(est|lwr|upr)_", names(nd), value = TRUE)
    expect_gt(length(ecols), 0L)
    for (cn in grep("^e_est_", ecols, value = TRUE)) {
      lw <- sub("^e_est_", "e_lwr_", cn); up <- sub("^e_est_", "e_upr_", cn)
      ok <- !is.na(nd[[cn]])
      expect_true(any(ok), info = paste(nm, cn))
      expect_true(all(nd[[lw]][ok] <= nd[[cn]][ok] + 1e-10 & nd[[cn]][ok] <= nd[[up]][ok] + 1e-10),
                  info = paste(nm, cn))
    }
    # Grid within every draw's range, per group
    for (g in seq_len(info$n_groups)) {
      for (k in info$latent_variables) {
        x <- nd[[k]][nd$.gid == g & nd$.latent_var == k]
        for (d in 1:2) {
          s <- od[[k]][od$.gid == g & od$.draw == d]
          expect_true(min(x) >= min(s, na.rm = TRUE) && max(x) <= max(s, na.rm = TRUE),
                      info = paste(nm, g, k, d))
        }
      }
    }
    expect_s3_class(item_plot(res, latent = info$latent_variables[1]), "ggplot")
  }
})

# Factor scores that mix ML and EBM ---------------------------------------------

test_that("item_data(scores = 'ml') warns once when many cases were re-scored", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fit <- .fit_hs_ord()
  fs  <- factor_scores(fit, workers = 1)
  meta <- attr(fs, "lavdiag_fs_meta")
  expect_identical(c(meta$n_corrected, meta$n_rows), c(170L, 301L))
  collect <- function(expr) {
    w <- character(0L)
    withCallingHandlers(expr, warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    })
    w
  }
  is_mix <- function(w) grepl("were re-scored with EBM", w, fixed = TRUE)
  run <- function(...) {
    item_data(fit, ..., store_fits = FALSE, plan = "sequential", progress = FALSE, verbose = FALSE)
  }
  # Computed scores and passed-in scores: one warning each
  for (w in list(collect(run()), collect(run(data = fs)))) {
    expect_identical(sum(is_mix(w)), 1L)
    expect_match(w[is_mix(w)], paste0(
      "^item_data\\(\\): 170 of 301 cases \\(56%\\) had extreme or non-finite ML factor scores .*",
      "misfit that is not in the data.* scores = \"pv\" \\(plausible values\\) avoids this\\.$"))
  }
  # Scores without the attribute, and plausible values: no such warning
  expect_false(any(is_mix(collect(run(data = tibble::as_tibble(.fs_plain(fs)))))))
  expect_false(any(is_mix(collect(run(scores = "pv", n_draws = 1, seed = 1)))))
  # At or below the share: no warning (8 of 500 cases)
  fit_few <- .fit_mixed(n = 500, n_cat = 4, thr = c(-1, 0, 1))
  expect_false(any(is_mix(collect(
    item_data(fit_few, store_fits = FALSE, plan = "sequential", progress = FALSE, verbose = FALSE)
  ))))
  # Continuous model: no re-scoring, no warning
  expect_no_warning(item_data(.fit_cont(), store_fits = FALSE, plan = "sequential",
                              progress = FALSE, verbose = FALSE))
})

test_that("item_data(scores = 'pv') warns and gives no grid when the draws do not overlap", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fit <- .fit_cont()
  pv  <- plausible_values(fit, n_draws = 2, seed = 4)
  # Draw 2 shifted beyond the range of draw 1
  shifted <- pv
  in2 <- shifted$.draw == 2L
  shifted$F2[in2] <- shifted$F2[in2] - min(shifted$F2[in2]) + max(shifted$F2[!in2]) + 1
  w <- character(0L)
  res <- withCallingHandlers(
    item_data(fit, data = shifted, plan = "sequential", progress = FALSE, verbose = FALSE),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  expect_identical(w, paste0(
    "item_data(): the ranges of the draws of plausible values do not overlap for: F2. ",
    "No latent grid covers all draws there, so new_data is NULL; original_data and ",
    "the metrics are computed as usual."))
  expect_null(res$new_data)
  expect_identical(nrow(res$original_data), nrow(pv))
  expect_true(all(is.finite(res$original_data$e_est_yhat_c3)))
  expect_true(all(is.finite(res$metrics$rmse)))
  # Touching ranges (one common point) give no grid either
  touch <- pv
  touch$F2[in2] <- touch$F2[in2] - min(touch$F2[in2]) + max(touch$F2[!in2])
  expect_warning(res2 <- item_data(fit, data = touch, plan = "sequential", progress = FALSE,
                                   verbose = FALSE), "do not overlap for: F2")
  expect_null(res2$new_data)
  # Without a grid (store_fits = FALSE) there is nothing to warn about
  expect_no_warning(item_data(fit, data = shifted, store_fits = FALSE, plan = "sequential",
                              progress = FALSE, verbose = FALSE))
})

test_that("item_data(scores = 'pv') names the group whose draws do not overlap", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fit <- .fit_bin(n = 400, groups = TRUE)
  pv  <- plausible_values(fit, n_draws = 2, seed = 4)
  sel <- pv$.draw == 2L & pv$.gid == 2L
  ref <- pv$.draw == 1L & pv$.gid == 2L
  pv$F[sel] <- pv$F[sel] - min(pv$F[sel]) + max(pv$F[ref]) + 1
  lab <- lavaan::lavInspect(fit, "group.label")[2]
  w <- character(0L)
  res <- withCallingHandlers(
    item_data(fit, data = pv, plan = "sequential", progress = FALSE, verbose = FALSE),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  hit <- grep("do not overlap", w, value = TRUE)
  expect_length(hit, 1L)
  expect_match(hit, sprintf("do not overlap for: F (group %s). ", lab), fixed = TRUE)
  expect_null(res$new_data)
})
