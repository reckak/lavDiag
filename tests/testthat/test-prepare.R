test_that("prepare builds latent grids and m_est_* curves (continuous)", {
  fit <- .fit_cont(n = 60)
  prp <- prepare(fit, length.out = 21)
  expect_s3_class(prp, "data.frame")
  expect_true(all(c(".rid",".gid",".group",".latent_var") %in% names(prp)))
  ov <- lavaan::lavNames(fit, "ov")[1]
  expect_true(any(grepl(paste0("^m_est_", ov, "_"), names(prp))))
})

test_that("prepare merges branches for mixed model", {
  fit <- .fit_mixed(n = 100)
  prp <- prepare(fit, length.out = 15)
  expect_true(all(c(".rid",".gid",".group",".latent_var") %in% names(prp)))
})

test_that("prepare works with 2 available cores on a many-core machine (issue #16)", {
  local_cran_cores()
  local_restore_plan()
  fit  <- .fit_mixed(n = 100)
  info <- model_info(fit)
  prp  <- prepare(fit, length.out = 15)
  expect_true(any(grepl(paste0("^m_est_", info$ov_ordinal[1], "_"), names(prp))))
  expect_true(any(grepl(paste0("^m_est_", info$ov_continuous[1], "_"), names(prp))))

  fit_o <- .fit_ord(n = 100)
  prp_o <- prepare(fit_o, length.out = 11)
  expect_true(any(grepl(paste0("^m_est_", lavaan::lavNames(fit_o, "ov")[1], "_"), names(prp_o))))
  expect_true(inherits(future::plan(), "sequential"))
})

test_that("prepare(plan = 'sequential') requests no local workers", {
  local_mocked_bindings(.n_local_workers = function(...) stop("local workers requested"))
  local_restore_plan()
  fit <- .fit_mixed(n = 100)
  expect_no_error(prepare(fit, length.out = 11, plan = "sequential"))
})

test_that("prepare reports the real error of a failing branch", {
  local_cran_cores()
  fit_o <- .fit_ord(n = 100)
  err <- expect_error(prepare(fit_o, length.out = 1), "ordinal indicators failed")
  expect_match(conditionMessage(err$parent), "length.out")

  fit_m <- .fit_mixed(n = 100)
  err <- expect_error(prepare(fit_m, length.out = 1), "continuous indicators failed")
  expect_match(conditionMessage(err$parent), "length.out")
})

# grid_range (used by item_data(scores = "pv")): the grid of a (group, latent)
# block runs from `lower` to `upper`; without it, over the range of the scores.

test_that("prepare without grid_range spans the range of the scores", {
  fit <- .fit_mixed(n = 300, n_cat = 4, thr = c(-1, 0, 1))
  fs  <- factor_scores(fit, workers = 1)
  prp <- prepare(fit, data = fs, length.out = 11, plan = "sequential")
  expect_identical(prepare(fit, data = fs, length.out = 11, plan = "sequential", grid_range = NULL), prp)
  for (k in c("F1", "F2")) {
    other <- setdiff(c("F1", "F2"), k)
    blk <- prp[prp$.latent_var == k, ]
    expect_equal(blk[[k]], seq(min(fs[[k]]), max(fs[[k]]), length.out = 11), tolerance = 1e-14)
    expect_equal(blk[[other]], rep(mean(fs[[other]]), 11), tolerance = 1e-14)
  }
  # Continuous item: nu + lambda * eta on the grid
  est <- lavaan::lavInspect(fit, "est")
  blk <- prp[prp$.latent_var == "F2", ]
  expect_equal(blk$m_est_c2_F2, unname(est$nu["c2", 1] + est$lambda["c2", "F2"] * blk$F2),
               tolerance = 1e-10)
})

test_that("prepare(grid_range = ) restricts the grid of the given blocks only", {
  fit <- .fit_mixed(n = 300, n_cat = 4, thr = c(-1, 0, 1))
  fs  <- factor_scores(fit, workers = 1)
  prp <- prepare(fit, data = fs, length.out = 11, plan = "sequential")
  gr  <- data.frame(.gid = 1L, .latent_var = c("F1", "F2"), lower = c(-0.5, -1), upper = c(0.25, 0.5))
  prr <- prepare(fit, data = fs, length.out = 11, plan = "sequential", grid_range = gr)
  expect_identical(names(prr), names(prp))
  est <- lavaan::lavInspect(fit, "est")
  for (i in seq_len(nrow(gr))) {
    k <- gr$.latent_var[i]
    other <- setdiff(c("F1", "F2"), k)
    blk <- prr[prr$.latent_var == k, ]
    expect_equal(blk[[k]], seq(gr$lower[i], gr$upper[i], length.out = 11), tolerance = 1e-14)
    # The other latent variable stays at its mean in data
    expect_equal(blk[[other]], prp[[other]][prp$.latent_var == k], tolerance = 1e-14)
  }
  blk <- prr[prr$.latent_var == "F2", ]
  expect_equal(blk$m_est_c2_F2, unname(est$nu["c2", 1] + est$lambda["c2", "F2"] * blk$F2),
               tolerance = 1e-10)
  # The ordinal curve on the restricted grid is the model's E[Y | eta] there,
  # as augment() computes it for cases with these scores
  blk <- prr[prr$.latent_var == "F1", ]
  fs_k <- fs[seq_len(11), ]
  fs_k$F1 <- blk$F1
  fs_k$F2 <- blk$F2
  aug <- augment(fit, data = fs_k, se_yhat = FALSE, ci = FALSE, resid = FALSE)
  expect_equal(blk$m_est_o2_F1, aug$.yhat_o2, tolerance = 1e-10)

  # A range equal to the range of the scores changes nothing
  full <- data.frame(.gid = 1L, .latent_var = c("F1", "F2"),
                     lower = c(min(fs$F1), min(fs$F2)), upper = c(max(fs$F1), max(fs$F2)))
  expect_identical(prepare(fit, data = fs, length.out = 11, plan = "sequential", grid_range = full), prp)
})

test_that("prepare(grid_range = ) applies per group", {
  fit <- .fit_bin(n = 400, groups = TRUE)
  fs  <- factor_scores(fit, workers = 1)
  prp <- prepare(fit, data = fs, length.out = 7, plan = "sequential")
  prr <- prepare(fit, data = fs, length.out = 7, plan = "sequential",
                 grid_range = data.frame(.gid = 2, .latent_var = "F", lower = -1, upper = 1))
  expect_identical(prr[prr$.gid == 1L, ], prp[prp$.gid == 1L, ])
  expect_equal(prr$F[prr$.gid == 2L], seq(-1, 1, length.out = 7), tolerance = 1e-14)
  expect_equal(range(prp$F[prp$.gid == 2L]), range(fs$F[fs$.gid == 2L]))
})

test_that("prepare rejects an invalid grid_range", {
  fit <- .fit_cont(n = 60)
  bad <- list(
    list(gr = list(.gid = 1, .latent_var = "F2", lower = 0, upper = 1), msg = "must be a data frame"),
    list(gr = data.frame(.gid = 1, lower = 0, upper = 1), msg = "must be a data frame"),
    list(gr = data.frame(.gid = 2, .latent_var = "F2", lower = 0, upper = 1), msg = "group numbers from 1 to 1"),
    list(gr = data.frame(.gid = 1, .latent_var = "F9", lower = 0, upper = 1), msg = "not: F9"),
    list(gr = data.frame(.gid = 1, .latent_var = "F2", lower = 1, upper = 1), msg = "lower < upper"),
    list(gr = data.frame(.gid = 1, .latent_var = "F2", lower = NA, upper = 1), msg = "lower < upper"),
    list(gr = data.frame(.gid = 1, .latent_var = c("F2", "F2"), lower = 0, upper = 1), msg = "more than one row")
  )
  for (b in bad) {
    err <- expect_error(prepare(fit, length.out = 5, grid_range = b$gr), "continuous indicators failed")
    expect_match(conditionMessage(err$parent), b$msg, fixed = TRUE)
  }
})
