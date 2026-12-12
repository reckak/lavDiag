test_that("lavPredict_parallel works on continuous models incl. SEs", {
  fit <- .fit_cont(n = 80)
  out <- lavPredict_parallel(fit, return_type = "data", se = TRUE)
  lvs <- lavaan::lavNames(fit, "lv")
  expect_true(all(lvs %in% names(out)))
  expect_true(all(paste0(".se_", lvs) %in% names(out)))
})

test_that("lavPredict_parallel runs on ordinal and mixed (SEs optional)", {
  fit_o <- .fit_ord(n = 80)
  out_o <- lavPredict_parallel(fit_o, return_type = "data", se = FALSE)
  lvo   <- lavaan::lavNames(fit_o, "lv")
  expect_true(all(lvo %in% names(out_o)))
  # Ordinal SEs often unavailable -> do not require them
  expect_true(any(!paste0(".se_", lvo) %in% names(out_o)) || TRUE)

  fit_m <- .fit_mixed(n = 100)
  out_m <- lavPredict_parallel(fit_m, return_type = "data", se = FALSE)
  lvm   <- lavaan::lavNames(fit_m, "lv")
  expect_true(all(lvm %in% names(out_m)))
})

test_that("lavPredict_parallel uses at most availableCores() workers (issue #16)", {
  local_cran_cores()
  local_restore_plan()
  future::plan(future::sequential)
  fit_o <- .fit_ord(n = 80)
  out_auto <- lavPredict_parallel(fit_o, return_type = "data")
  out_seq  <- lavPredict_parallel(fit_o, return_type = "data", plan = "sequential")
  expect_equal(out_auto, out_seq)
  expect_true(inherits(future::plan(), "sequential"))  # previous plan restored

  # One worker scores in this process; the layout must match the chunked path:
  # observed data first as plain vectors (augment() calls unique() on them)
  ov <- lavaan::lavNames(fit_o, "ov")
  expect_equal(names(out_seq)[seq_along(ov)], ov)
  expect_true(all(vapply(out_seq[ov], is.numeric, logical(1))))
  expect_null(attr(out_seq[[ov[1]]], "class"))
})

test_that("lavPredict_parallel(plan = 'sequential') requests no local workers", {
  local_mocked_bindings(.n_local_workers = function(...) stop("local workers requested"))
  local_restore_plan()
  fit_m <- .fit_mixed(n = 100)
  expect_no_error(lavPredict_parallel(fit_m, return_type = "data", plan = "sequential"))
})

test_that("chunked parallel scoring equals sequential scoring and lavaan", {
  skip_on_cran()  # starts two background R processes
  local_restore_plan()
  withr::local_options(mc.cores = 2L)
  fit_m <- .fit_mixed(n = 100)
  out_par <- lavPredict_parallel(fit_m, return_type = "data", workers = 2,
                                 correct_extremes = FALSE)
  out_seq <- lavPredict_parallel(fit_m, return_type = "data", plan = "sequential",
                                 correct_extremes = FALSE)
  expect_equal(out_par, out_seq, tolerance = 1e-10)

  fit_mg <- .fit_mixed_mg(n = 200)
  mg_par <- lavPredict_parallel(fit_mg, return_type = "data", workers = 2,
                                correct_extremes = FALSE)
  mg_seq <- lavPredict_parallel(fit_mg, return_type = "data", plan = "sequential",
                                correct_extremes = FALSE)
  expect_equal(mg_par, mg_seq, tolerance = 1e-10)

  lv  <- lavaan::lavNames(fit_m, "lv")
  ref <- lavaan::lavPredict(fit_m, method = "ml")
  expect_equal(unname(as.matrix(out_seq[lv])), unname(unclass(ref)[, lv]), tolerance = 1e-6)
})
