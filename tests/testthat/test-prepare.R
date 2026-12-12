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
