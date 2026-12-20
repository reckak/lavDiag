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
  res <- item_data(fit, fam_ord = mgcv::betar(link = "logit"), plan = "sequential",
                   progress = FALSE, verbose = FALSE)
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
  # warning about the basis. The only warning is about b6, which dominates the
  # factor (standardized loading 0.94): see the separation tests below.
  w <- character(0L)
  res <- withCallingHandlers(
    item_data(fit, plan = "sequential", progress = FALSE, verbose = FALSE),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  expect_length(w, 1L)
  expect_match(w, "(almost) determine the responses to: b6 (73% of cases).", fixed = TRUE)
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
  res <- item_data(fit, plan = "sequential", progress = FALSE, verbose = FALSE)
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
