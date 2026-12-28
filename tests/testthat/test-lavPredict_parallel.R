# lavPredict_parallel() is deprecated: a thin wrapper around factor_scores().
# The scoring itself is tested in test-factor_scores.R.

test_that("lavPredict_parallel() is deprecated and returns factor_scores()", {
  fit <- lavaan::cfa("visual =~ x1 + x2 + x3", lavaan::HolzingerSwineford1939, meanstructure = TRUE)
  expect_warning(out <- lavPredict_parallel(fit, se = TRUE), class = "deprecatedWarning")
  expect_warning(lavPredict_parallel(fit), "factor_scores\\(\\)")
  expect_equal(out, factor_scores(fit, se = TRUE))

  # Ordinal model: all arguments of the correction are passed on
  fit_o <- .fit_hs_ord("visual =~ x1 + x2 + x3")
  out_o <- suppressWarnings(lavPredict_parallel(
    fit_o, extreme_rule = "abs", extreme_k = 1, flag_column = TRUE, diagnostics = TRUE,
    transform = TRUE, prefix_se_fs = "se.", se = TRUE
  ))
  expect_equal(out_o, factor_scores(
    fit_o, extreme_rule = "abs", extreme_k = 1, flag_column = TRUE, diagnostics = TRUE,
    transform = TRUE, prefix_se_fs = "se.", se = TRUE
  ))
})

test_that("lavPredict_parallel() returns multi-group models as a list or one tibble", {
  skip_on_cran()
  fit <- .fit_hs_ord("visual =~ x1 + x2 + x3", group = "school")
  fs  <- factor_scores(fit, flag_column = TRUE)
  gl  <- lavaan::lavInspect(fit, "group.label")

  out_data <- suppressWarnings(lavPredict_parallel(fit, return_type = "data", flag_column = TRUE))
  expect_equal(out_data, fs)

  # The default: one plain tibble per group, in the order of the model
  out_list <- suppressWarnings(lavPredict_parallel(fit, flag_column = TRUE))
  expect_type(out_list, "list")
  expect_identical(names(out_list), gl)
  for (g in gl) {
    expect_identical(class(out_list[[g]]), c("tbl_df", "tbl", "data.frame"))
    expect_equal(as.data.frame(out_list[[g]]),
                 as.data.frame(.fs_plain(fs))[fs$.group == g, , drop = FALSE],
                 ignore_attr = TRUE)
  }
  expect_identical(attr(out_list, "lavdiag_fs_meta"), attr(fs, "lavdiag_fs_meta"))
  # augment() takes it, as it took the list of lavDiag 0.1.0
  expect_equal(augment(fit, data = out_list), augment(fit, data = fs))
})

test_that("lavPredict_parallel(plan = 'sequential') requests no local workers", {
  local_mocked_bindings(
    .n_local_workers  = function(...) stop("local workers requested"),
    .fs_start_cluster = function(...) stop("cluster started")
  )
  fit <- .fit_hs_ord("visual =~ x1 + x2 + x3")
  expect_no_error(suppressWarnings(lavPredict_parallel(fit, plan = "sequential", workers = 4)))
})

test_that("lavPredict_parallel() warns about the arguments it no longer uses", {
  fit <- lavaan::cfa("visual =~ x1 + x2 + x3", lavaan::HolzingerSwineford1939, meanstructure = TRUE)
  warned <- function(expr) {
    msgs <- character()
    withCallingHandlers(expr, warning = function(w) {
      msgs <<- c(msgs, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    msgs
  }
  # default call: only the deprecation
  expect_length(warned(lavPredict_parallel(fit)), 1L)
  expect_length(warned(lavPredict_parallel(fit, plan = "sequential")), 1L)

  msgs <- warned(lavPredict_parallel(fit, chunk_size = 50, distinct = "always", progress = TRUE,
                                     distinct_threshold = 10, plan = "multisession"))
  expect_length(msgs, 2L)
  expect_match(msgs[2L], "no longer uses: plan, chunk_size, progress, distinct, distinct_threshold")

  # Only factor scores: other kinds of predictions are lavaan's
  expect_error(suppressWarnings(lavPredict_parallel(fit, type = "yhat")), "lavaan::lavPredict")
  expect_no_error(suppressWarnings(lavPredict_parallel(fit, type = "lv")))
})

test_that("fallback_method = 'EMB' still works as a deprecated name of 'EBM'", {
  # lavaan has no method "EMB": the old default fallback_method = c("EMB", "EBM")
  # made every correction call lavaan::lavPredict(method = "EMB"), which failed
  # with "unknown method: emb", before it used "EBM".
  fit <- .fit_hs_ord("visual =~ x1 + x2 + x3")
  expect_identical(eval(formals(lavPredict_parallel)$fallback_method), "EBM")
  out <- suppressWarnings(lavPredict_parallel(fit, extreme_rule = "abs", extreme_k = 0.5,
                                              flag_column = TRUE))
  expect_gt(sum(out$.fs_corrected), 0L)
  expect_warning(
    expect_warning(
      out_emb <- lavPredict_parallel(fit, extreme_rule = "abs", extreme_k = 0.5,
                                     flag_column = TRUE, fallback_method = "EMB"),
      class = "deprecatedWarning"
    ),
    "EBM"
  )
  expect_equal(out_emb, out)
})
