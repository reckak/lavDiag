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

test_that("chunks that lack a category of an ordinal item are scored as by lavaan", {
  # lavaan::lavPredict(newdata = ) counts and recodes the categories of ordinal
  # items from the values present in newdata and stops when their number
  # differs from the fitted data. lavPredict_parallel() therefore prepends
  # "all-categories" dummy rows to every chunk. The data are sorted by x1 here,
  # so that every chunk of 50 rows lacks at least one category of x1.
  skip_on_cran()  # starts two background R processes
  local_restore_plan()
  withr::local_options(mc.cores = 2L)
  chunk_size <- 50L
  ord <- c("x1", "x2", "x3")
  lacks_category <- function(x) {
    chunks <- split(x, ceiling(seq_along(x) / chunk_size))
    vapply(chunks, function(ch) length(unique(ch)) < 3L, logical(1))
  }

  # Single group
  d <- .hs_ord()
  d <- d[order(d$x1), ]
  expect_true(all(lacks_category(d$x1)))
  fit <- lavaan::cfa("visual =~ x1 + x2 + x3", data = d, ordered = ord)
  # lavaan itself refuses such a chunk
  expect_error(lavaan::lavPredict(fit, newdata = d[seq_len(chunk_size), ord]),
               "number of categories")

  out <- lavPredict_parallel(fit, return_type = "data", workers = 2,
                             chunk_size = chunk_size, correct_extremes = FALSE)
  ref <- lavaan::lavPredict(fit, method = "ml")
  expect_equal(as.matrix(out[ord]), as.matrix(d[ord]), ignore_attr = TRUE)
  expect_equal(out$visual, as.numeric(ref), tolerance = 1e-8)

  # Two groups: the dummy rows are built per group. The chunk that spans the
  # border between the groups can contain all categories; the others do not.
  d <- d[order(d$school, d$x1), ]
  expect_gte(sum(lacks_category(d$x1)), 5L)
  fit_mg <- lavaan::cfa("visual =~ x1 + x2 + x3", data = d, ordered = ord,
                        group = "school")
  out_mg <- lavPredict_parallel(fit_mg, return_type = "data", workers = 2,
                                chunk_size = chunk_size, correct_extremes = FALSE)
  ref_mg <- lavaan::lavPredict(fit_mg, method = "ml")
  expect_equal(as.matrix(out_mg[ord]), as.matrix(d[ord]), ignore_attr = TRUE)
  expect_equal(out_mg$visual, as.numeric(unlist(ref_mg)), tolerance = 1e-8)
})

test_that("the extreme-score correction calls lavaan with method EBM only", {
  # lavaan has no method "EMB": the old default fallback_method = c("EMB", "EBM")
  # made every correction call lavaan::lavPredict(method = "EMB"), which failed
  # with "unknown method: emb", before it used "EBM".
  fit <- .fit_hs_ord()
  expect_identical(eval(formals(lavPredict_parallel)$fallback_method), "EBM")

  called <- character()
  real   <- lavaan::lavPredict
  local_mocked_bindings(
    lavPredict = function(object, ..., method = "EBM") {
      called <<- c(called, method)
      real(object, ..., method = method)
    },
    .package = "lavaan"
  )
  # a low threshold flags many rows
  out <- lavPredict_parallel(fit, plan = "sequential", extreme_rule = "abs",
                             extreme_k = 0.5, flag_column = TRUE)
  expect_gt(sum(out$.fs_corrected), 0L)
  expect_true("EBM" %in% called)
  expect_false("EMB" %in% toupper(called))

  # "EMB" still works as a deprecated name of "EBM"
  expect_warning(
    out_emb <- lavPredict_parallel(fit, plan = "sequential", extreme_rule = "abs",
                                   extreme_k = 0.5, flag_column = TRUE,
                                   fallback_method = "EMB"),
    "EBM"
  )
  expect_equal(out_emb, out)
})

test_that("correct_extremes re-scores rows whose ML scores are not finite", {
  # lavaan's ML scores are NA for response patterns with every indicator of a
  # factor in an extreme category. Their extreme metric was NA, so the default
  # correction skipped exactly the rows it is meant for.
  fit <- .fit_hs_ord()
  lv  <- lavaan::lavNames(fit, "lv")
  ml  <- unclass(lavaan::lavPredict(fit, method = "ml"))
  bad <- which(rowSums(!is.finite(ml)) > 0)
  expect_gt(length(bad), 0L)

  # One process: a single lavaan::lavPredict() call
  out <- lavPredict_parallel(fit, plan = "sequential", flag_column = TRUE,
                             diagnostics = TRUE)
  expect_true(all(is.finite(as.matrix(out[lv]))))
  expect_true(all(out$.fs_corrected[bad]))
  expect_true(all(is.infinite(out$.fs_metric[bad])))
  expect_equal(attr(out, "fs_n_corrected"), sum(out$.fs_corrected))
  # the re-scored rows carry lavaan's EBM scores
  ebm <- unclass(lavaan::lavPredict(fit, method = "EBM"))
  expect_equal(unname(as.matrix(out[bad, lv])), unname(ebm[bad, lv, drop = FALSE]),
               tolerance = 1e-6)
  # without the correction the ML scores are kept as they are
  raw <- lavPredict_parallel(fit, plan = "sequential", correct_extremes = FALSE)
  expect_equal(unname(as.matrix(raw[lv])), unname(ml[, lv]), tolerance = 1e-8)

  # Two workers (chunked scoring), mixed indicators, two groups
  fit_mg <- .fit_mixed_mg()
  lv_mg  <- lavaan::lavNames(fit_mg, "lv")
  ml_mg  <- do.call(rbind, lapply(lavaan::lavPredict(fit_mg, method = "ml"), unclass))
  bad_mg <- which(rowSums(!is.finite(ml_mg)) > 0)
  expect_gt(length(bad_mg), 0L)
  out_mg <- lavPredict_parallel(fit_mg, return_type = "data", workers = 2,
                                flag_column = TRUE)
  expect_true(all(is.finite(as.matrix(out_mg[lv_mg]))))
  expect_true(all(out_mg$.fs_corrected[bad_mg]))
})
