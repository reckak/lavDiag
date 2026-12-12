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
  res <- item_data(fit, plan = "sequential", progress = FALSE, verbose = FALSE)
  od  <- res$original_data
  items <- paste0("b", 1:6)

  # augment() codes the two categories 1 and 2. The empirical curve is
  # 1 + P(y = 2 | F) from a logistic GAM with the arguments of gam_args_ord.
  g <- mgcv::gam(I(b1 - 1) ~ s(F), data = od, family = stats::binomial(),
                 method = "REML", select = TRUE)
  expect_equal(od$e_est_yhat_b1, 1 + as.numeric(stats::fitted(g)), tolerance = 1e-8)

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
               1 + as.numeric(stats::predict(g, newdata = data.frame(F = nd$F), type = "response")),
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
