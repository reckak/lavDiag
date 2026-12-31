# constraint_plot(): tests of equality constraints or expected values after their release. The
# numbers are tested in test-constraint_tests.R; here the plots are compared with that table through
# the data of the layers. The tooltips are tested in test-plot_interactive.R.

# Fits that several tests need, each computed once
cp_cache <- new.env()
cp_fit <- function(name) {
  if (is.null(cp_cache[[name]])) {
    three <- .hs_cont()
    three$g <- ifelse(three$school == "Pasteur", "a", ifelse(three$sex == 1, "b", "c"))
    cp_cache[[name]] <- switch(
      name,
      two    = .fit_hs_cont(group = "school", group.equal = c("loadings", "intercepts")),
      three  = lavaan::cfa(.model_hs_ord, three, group = "g", group.label = c("a", "b", "c"),
                           group.equal = "loadings"),
      labels = .fit_hs_cont("visual =~ x1 + a*x2 + a*x3 + a*x7\ntextual =~ x4 + b*x5 + b*x6")
    )
  }
  cp_cache[[name]]
}

# What a plot draws: the data of the layers by geom, and the labels of the x axis by panel
cp <- function(p) {
  withr::local_pdf(NULL)
  expect_silent({
    b <- ggplot2::ggplot_build(p)
    ggplot2::ggplot_gtable(b)
  })
  names(b$data) <- vapply(p$layers, function(l) class(l$geom)[1], "")
  c(b$data, list(
    panels = as.character(b$layout$layout$kind),
    labels = lapply(b$layout$panel_params, function(x) as.character(x$x$get_labels()))
  ))
}

cp_label  <- function(r) trimws(paste(r$lhs, r$op, r$rhs))
cp_shape  <- function(p) ifelse(p < 0.05, 19, 21)
cp_colour <- c("#0072B2", "#D55E00", "#009E73")

test_that("two groups: the plot shows the statistics of constraint_tests()", {
  r <- constraint_tests(cp_fit("two"))
  p <- constraint_plot(cp_fit("two"), n_max = 8, title = "A")
  h <- cp(p)
  top <- r[1:8, ]
  expect_equal(h$GeomPoint$y, top$x2)
  expect_identical(h$labels[[1]], cp_label(top))
  expect_equal(h$GeomPoint$shape, cp_shape(top$p_adjusted))
  expect_setequal(h$GeomPoint$shape, c(19, 21))
  expect_identical(h$GeomPoint$colour, cp_colour[ifelse(top$op == "=~", 1, 2)])
  expect_equal(h$GeomHline$yintercept, stats::qchisq(0.95, 1))
  expect_identical(p$labels$y, "Score statistic")
  expect_identical(p$labels$title, "A")
  # the correction covers all rows
  expect_match(p$labels$caption, "level 0.05 \\(df = 1\\)\n.*Holm correction for 15 tests")

  skip_on_cran()
  p <- constraint_plot(cp_fit("two"), n_max = 8, alpha = 0.001)
  h <- cp(p)
  expect_equal(h$GeomPoint$shape, ifelse(top$p_adjusted < 0.001, 19, 21))
  expect_false(identical(h$GeomPoint$shape, cp_shape(top$p_adjusted)))
  expect_equal(h$GeomHline$yintercept, stats::qchisq(0.999, 1))
  expect_match(p$labels$caption, "level 0.001 \\(df = 1\\)\n.*p < 0.001 after")
})

test_that("two groups: differences from the common estimate, one panel per kind", {
  r <- constraint_tests(cp_fit("two"))
  p <- constraint_plot(cp_fit("two"), y = "epv", n_max = 8)
  h <- cp(p)
  top <- r[1:8, ]
  expect_identical(h$panels, c("Loadings", "Intercepts"))
  for (i in 1:2) {
    x <- top[top$op == c("=~", "~1")[i], ]
    expect_identical(h$labels[[i]], cp_label(x))
    d <- h$GeomPoint[h$GeomPoint$PANEL == i, ]
    expect_equal(d$y, unlist(x$epv, use.names = FALSE) - rep(x$est, each = 2))
    expect_equal(d$shape, rep(cp_shape(x$p_adjusted), each = 2))
    # the first group in blue on the left; the line spans both
    expect_identical(d$colour, rep(cp_colour[1:2], nrow(x)))
    expect_true(all(diff(as.numeric(d$x)) > 0))
    line <- h$GeomLinerange[h$GeomLinerange$PANEL == i, ]
    expect_equal(line$ymax - line$ymin, abs(vapply(x$epv, diff, 0)))
  }
  expect_equal(unique(h$GeomHline$yintercept), 0)
  expect_match(p$labels$caption, "not a confidence interval")
})

# A table of tests as from .ct_tests(); the difference tests have the statistics in reverse order
cp_tests <- function(x2, df, refit_df = df) {
  p <- stats::pchisq(x2, df, lower.tail = FALSE)
  list(table = tibble::tibble(x2 = x2, df = as.integer(df), p_value = p, p_adjusted = p,
                              x2_refit = rev(x2),
                              p_refit = stats::pchisq(x2_refit, refit_df, lower.tail = FALSE),
                              p_refit_adjusted = p_refit),
       df_refit = refit_df, scaled = c(score = FALSE, refit = TRUE))
}

test_that("statistics with different df are converted to 1 df", {
  x2 <- c(9, 9, 2, NA, 0.5)
  df <- c(4, 1, 2, 1, 3)
  t <- .ct_plot_test(cp_tests(x2, df), FALSE, 0.1)
  expect_true(t$converted)
  # through the p-value itself, which is no problem for ordinary values
  expect_equal(t$one_df, stats::qchisq(stats::pchisq(x2, df, lower.tail = FALSE), 1, lower.tail = FALSE))
  expect_identical(t$one_df[2], 9)
  expect_equal(t$critical, stats::qchisq(0.9, 1))
  expect_identical(t$order, order(t$p_value)[1:4])
  # p-values that are zero as numbers keep their order and a finite value
  t <- .ct_plot_test(cp_tests(c(2000, 2004, 2001), c(1, 3, 2)), FALSE, 0.05)
  expect_identical(t$p_value, c(0, 0, 0))
  log_p <- function(x, df) stats::pchisq(x, df, lower.tail = FALSE, log.p = TRUE)
  expect_equal(log_p(t$one_df, 1), log_p(c(2000, 2004, 2001), c(1, 3, 2)), tolerance = 1e-12)
  expect_identical(t$order, order(-t$one_df))
  # the same df: nothing is converted, not even with rows without a test
  t <- .ct_plot_test(cp_tests(c(5, NA, 7), c(2, 1, 2)), FALSE, 0.05)
  expect_false(t$converted)
  expect_equal(t$critical, stats::qchisq(0.95, 2))
  # degrees of freedom that lavaan estimates (PML)
  tests <- cp_tests(c(5, 7), c(2, 2), refit_df = c(1.7, 1.9))
  t <- .ct_plot_test(tests, TRUE, 0.05)
  expect_true(t$converted)
  expect_equal(stats::pchisq(t$one_df, 1, lower.tail = FALSE), t$p_value)
  # the order is that of the test which is shown
  expect_identical(t$order, 1:2)
  expect_identical(.ct_plot_test(tests, FALSE, 0.05)$order, 2:1)
})

test_that("three groups: the original statistic with 2 df, and the refitted models", {
  skip_on_cran()
  fit <- cp_fit("three")
  r <- constraint_tests(fit, refit = TRUE)
  h <- cp(constraint_plot(fit))
  expect_equal(h$GeomPoint$y, r$x2)
  expect_equal(h$GeomHline$yintercept, stats::qchisq(0.95, 2))
  # one kind of parameters: no colours
  expect_identical(unique(h$GeomPoint$colour), "black")

  o <- r[order(r$p_refit), ]
  p <- constraint_plot(fit, refit = TRUE)
  h <- cp(p)
  expect_equal(h$GeomPoint$y, o$x2_refit)
  expect_equal(h$GeomPoint$shape, cp_shape(o$p_refit_adjusted))
  expect_identical(h$labels[[1]], cp_label(o))
  expect_identical(p$labels$y, "Chi-square difference")
  h <- cp(constraint_plot(fit, y = "epv", refit = TRUE, n_max = 2))
  expect_equal(h$GeomPoint$y, unlist(o$est_refit[1:2], use.names = FALSE) - rep(o$est[1:2], each = 3))
  expect_identical(h$GeomPoint$colour, rep(cp_colour, 2))
})

test_that("releases with different df: the conversion does not depend on `n_max`", {
  skip_on_cran()
  fit <- cp_fit("three")
  free <- tibble::tribble(
    ~release, ~parameter,                        ~group,
    "long_name_of_a_release", c("visual =~ x3", "speed =~ x9"), NA,
    NA,       "speed =~ x9",                     "a",
    NA,       "textual =~ x5",                   NA
  )
  r <- constraint_tests(fit, free = free)
  expect_setequal(r$df, c(4, 1, 2))
  one <- stats::qchisq(r$p_value, 1, lower.tail = FALSE)
  for (n in c(1, 15)) {
    p <- constraint_plot(fit, free = free, n_max = n, abbreviate = 3)
    h <- cp(p)
    expect_equal(h$GeomPoint$y, utils::head(one, n))
    expect_equal(h$GeomHline$yintercept, stats::qchisq(0.95, 1))
    expect_match(p$labels$y, "converted to 1 df")
    expect_match(p$labels$caption, "1 df that has the same p-value")
  }
  # `abbreviate` changes variables only, no names of the user
  expect_setequal(h$labels[[1]], c("long_name_of_a_release", "spd=~x9.a", "txt=~x5"))

  # one position per release and set; members that stay equal are shown
  h <- cp(constraint_plot(fit, y = "epv", free = free))
  expect_setequal(h$labels[[1]], c("visual=~x3\n(long_name_of_a_release)", "speed=~x9\n(long_name_of_a_release)",
                                   "speed=~x9.a", "textual=~x5"))
  expect_equal(h$GeomPoint$y, unlist(r$epv, use.names = FALSE) - unlist(r$est, use.names = FALSE))
  at <- which(h$labels[[1]] == "speed=~x9.a")
  y <- h$GeomPoint$y[round(as.numeric(h$GeomPoint$x)) == at]
  expect_equal(y[2], y[3], tolerance = 1e-6)
  expect_gt(abs(y[1] - y[2]), 0.1)
})

test_that("sets of different parameters: their names are at the points", {
  skip_on_cran()
  r <- constraint_tests(cp_fit("labels"))
  h <- cp(constraint_plot(cp_fit("labels"), y = "epv"))
  expect_identical(h$labels[[1]], cp_label(r))
  expect_identical(h$GeomTextRepel$label, unlist(strsplit(r$rhs, ", ")))
  expect_equal(h$GeomTextRepel$y, h$GeomPoint$y)
  expect_identical(h$GeomTextRepel$x, h$GeomPoint$x)
  expect_identical(unique(h$GeomPoint$colour), "black")
  # sets of 2 and 3 parameters
  expect_equal(cp(constraint_plot(cp_fit("labels")))$GeomPoint$y,
               stats::qchisq(r$p_value, 1, lower.tail = FALSE))

  # the same parameters in two groups; a parameter with two sets, which need the groups
  both <- .fit_hs_cont("visual =~ x1 + c(a, a)*x2 + c(a, a)*x3", group = "school")
  h <- cp(constraint_plot(both, y = "epv"))
  expect_identical(h$GeomTextRepel$label, c("x2", "x3", "x2", "x3"))
  expect_identical(h$GeomPoint$colour, cp_colour[c(1, 1, 2, 2)])
  d <- .hs_cont()
  d$g <- paste0("g", 1 + (d$school == "Pasteur") + 2 * (d$sex == 1))
  pairs <- lavaan::cfa("visual =~ x1 + c(a, a, b, b)*x2 + x3", d, group = "g",
                       group.label = paste0("g", 1:4))
  expect_setequal(cp(constraint_plot(pairs))$labels[[1]],
                  c("visual =~ x2 (g1, g2)", "visual =~ x2 (g3, g4)"))
})

test_that("names of sets", {
  set <- function(lhs, op, rhs) data.frame(lhs = lhs, op = op, rhs = rhs)
  expect_identical(.ct_set_name(set("f", "=~", paste0("x", 1:5)), NULL), "f =~ x1, x2, x3, 2 more")
  expect_identical(.ct_set_name(set(c("x1", "x2"), "~1", ""), NULL), "x1, x2 ~1")
  expect_identical(.ct_set_name(set(c("f", "g"), "=~", c("x1", "x2")), c(f = "F")), "F =~ x1, g =~ x2")
  # a threshold is no variable
  expect_identical(.ct_set_name(set("x1", "|", c("t1", "t2")), c(x1 = "x", t1 = "t")), "x | t1, t2")
  kinds <- .ct_kind(list(set(c("x1", "x2"), "~1", ""), set("f", "~1", ""), set("f", c("=~", "~"), "x1")), "f")
  expect_identical(as.character(kinds), c("Intercepts", "Latent means", "Several kinds"))
})

test_that("ordinal items: scaled statistic, thresholds", {
  skip_on_cran()
  fit <- .fit_hs_ord("visual =~ x1 + x2 + x3 + x4", group = "school",
                     group.equal = c("thresholds", "loadings"))
  r <- constraint_tests(fit)
  p <- constraint_plot(fit, y = "x2")
  expect_identical(p$labels$y, "Scaled score statistic")
  expect_equal(cp(p)$GeomPoint$y, r$x2[!is.na(r$x2)])
  h <- cp(constraint_plot(fit, y = "epv", op = "|"))
  expect_identical(h$labels[[1]], cp_label(constraint_tests(fit, op = "|")))
})

test_that("rows without a test are not drawn, with the warning of constraint_tests()", {
  skip_on_cran()
  fit <- .fit_hs_cont(group = "school", group.equal = c("loadings", "intercepts"),
                      group.partial = c("x1 ~ 1", "x2 ~ 1"))
  for (y in c("x2", "epv")) {
    w <- testthat::capture_warnings(p <- constraint_plot(fit, y = y))
    expect_length(w, 1)
    expect_match(w, "No test for x3~1")
    expect_false("x3 ~1" %in% unlist(cp(p)$labels))
    expect_match(p$labels$caption, "for 12 tests")
  }
  suppressWarnings(expect_error(constraint_plot(fit, y = "epv", free = "x3 ~ 1"), "nothing to plot"))

  # no p-values at all: the expected values in the order of the table
  uls <- .fit_hs_cont(group = "school", group.equal = "loadings", estimator = "ULS",
                      se = "standard", test = "standard")
  suppressWarnings(expect_error(constraint_plot(uls), "nothing to plot.*`y = \"epv\"`"))
  w <- testthat::capture_warnings(p <- constraint_plot(uls, y = "epv"))
  expect_length(w, 1)
  h <- cp(p)
  r <- suppressWarnings(constraint_tests(uls))
  expect_identical(h$labels[[1]], cp_label(r))
  expect_null(p$scales$get_scales("shape"))
  expect_match(p$labels$caption, "No tests: .*chi-square")
  expect_no_match(p$labels$caption, "Filled|Open")
})

test_that("nothing to plot and invalid arguments are errors", {
  fit <- cp_fit("labels")
  expect_error(constraint_plot(.fit_cont()), "no equality constraints")
  expect_error(constraint_plot(fit, op = "~"), "operator in `op`")
  expect_error(constraint_plot(fit, y = "est"), "should be one of")
  expect_error(constraint_plot(fit, n_max = 0), "`n_max` must be")
  expect_error(constraint_plot(fit, level = 95), "`level` must be")
  expect_error(constraint_plot(fit, alpha = 5), "`alpha` must be")
  expect_error(constraint_plot(fit, abbreviate = NA), "`abbreviate` must be")
  expect_error(constraint_plot(fit, refit = NA), "`refit` must be")
})
