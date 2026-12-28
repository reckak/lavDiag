# The .data pronoun in dplyr/tidyselect calls.
#
# `.data$col` inside tidyselect verbs (select(), relocate()) is deprecated since
# tidyselect 1.2.0 and warns; a later version may turn the warning into an
# error. With lifecycle_verbosity = "error", any deprecated use fails here
# instead of warning once per session.

test_that("resid_cor() and resid_qq() use no deprecated tidyselect syntax", {
  withr::local_options(lifecycle_verbosity = "error")
  fit <- lavaan::cfa("visual =~ x1 + x2 + x3\n textual =~ x4 + x5 + x6",
                     data = lavaan::HolzingerSwineford1939)
  expect_no_error(r <- resid_cor(fit))
  expect_true(all(c("pair", "cor", "abs_cor", "se", "z") %in% names(r)))
  expect_identical(match("abs_cor", names(r)), match("cor", names(r)) + 1L)
  expect_no_error(resid_qq(fit))
})

# `rlang::.data$col` (with the namespace) is not the data-mask pronoun and
# fails inside dplyr verbs: lavPredict_parallel(distinct = "always") of lavDiag
# 0.1.0 stopped with "Can't subset `.data` outside of a data mask context".
# factor_scores() leaves duplicated response patterns to lavaan, which scores
# each pattern once; its own dplyr code builds the dummy rows for re-scoring
# extreme scores, per group with `.data[[group_var]]`.
test_that("factor_scores() uses no deprecated tidyselect syntax", {
  withr::local_options(lifecycle_verbosity = "error")
  fit <- .fit_hs_ord("visual =~ x1 + x2 + x3")   # 301 rows, 27 response patterns
  expect_no_error(out <- factor_scores(fit, flag_column = TRUE))
  expect_gt(sum(out$.fs_corrected), 0L)
  # each response pattern has one score
  key <- paste(out$x1, out$x2, out$x3)
  expect_true(all(tapply(out$visual, key, function(x) length(unique(x))) == 1L))

  skip_on_cran()
  fit_mg <- .fit_hs_ord("visual =~ x1 + x2 + x3\n textual =~ x4 + x5 + x6",
                        ordinal = c("x1", "x2", "x3"), group = "school")
  expect_no_error(out_mg <- factor_scores(fit_mg, flag_column = TRUE))
  expect_gt(sum(out_mg$.fs_corrected), 0L)
})
