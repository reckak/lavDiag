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
# fails inside dplyr verbs: lavPredict_parallel(distinct = "always"), and
# distinct = "auto" with at least distinct_threshold rows, stopped with
# "Can't subset `.data` outside of a data mask context".
test_that("lavPredict_parallel(distinct = 'always') scores as without distinct", {
  skip_on_cran()  # starts two background R processes
  local_restore_plan()
  withr::local_options(mc.cores = 2L)
  fit <- .fit_hs_ord("visual =~ x1 + x2 + x3")   # 301 rows, 27 response patterns
  out_d <- lavPredict_parallel(fit, return_type = "data", workers = 2,
                               distinct = "always", correct_extremes = FALSE)
  out_n <- lavPredict_parallel(fit, return_type = "data", workers = 2,
                               distinct = "never", correct_extremes = FALSE)
  expect_equal(out_d, out_n, tolerance = 1e-10)

  fit_mg <- .fit_hs_ord("visual =~ x1 + x2 + x3", group = "school")
  mg_d <- lavPredict_parallel(fit_mg, return_type = "data", workers = 2,
                              distinct = "always", correct_extremes = FALSE)
  mg_n <- lavPredict_parallel(fit_mg, return_type = "data", workers = 2,
                              distinct = "never", correct_extremes = FALSE)
  expect_equal(mg_d, mg_n, tolerance = 1e-10)
})
