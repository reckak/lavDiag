# modification_plot(): largest modification indices or expected parameter changes. The
# numbers are tested in test-modification_indices.R; here the plots are compared with that
# table through the data of the layers.

# Fits that several tests need, each computed once
mp_cache <- new.env()
mp_fit <- function(name) {
  if (is.null(mp_cache[[name]])) {
    mp_cache[[name]] <- switch(
      name,
      ml     = .fit_hs_cont(),
      mlr    = .fit_hs_cont(estimator = "MLR"),
      groups = .fit_hs_cont(estimator = "MLR", group = "school")
    )
  }
  mp_cache[[name]]
}

# What a plot draws: the geoms in drawing order, the data of the layers, and for each panel
# its group and the labels of the x axis from left to right. The y axis must include zero in
# every panel; `low` is its lower limit, and `drawn` leaves out the blank layer that extends
# it. Drawing must be silent: ggplot2 reports dropped rows, lines with one point and unknown
# labels.
mp <- function(p) {
  withr::local_pdf(NULL)
  expect_silent({
    b <- ggplot2::ggplot_build(p)
    ggplot2::ggplot_gtable(b)
  })
  lay <- b$layout$layout
  geoms <- unname(vapply(p$layers, function(l) class(l$geom)[1], ""))
  for (x in b$layout$panel_params) {
    expect_lte(x$y.range[1], 0)
    expect_gte(x$y.range[2], 0)
  }
  list(
    geoms  = geoms,
    drawn  = setdiff(geoms, "GeomBlank"),
    low    = b$layout$panel_scales_y[[1]]$get_limits()[1],
    data   = b$data,
    group  = as.character(lay$group),
    labels = lapply(b$layout$panel_params[lay$PANEL], function(x) as.character(x$x$get_labels()))
  )
}

# Data of the layer with a geom in one panel, from left to right
mp_layer <- function(h, geom, panel = 1L) {
  k <- which(h$geoms == geom)
  stopifnot(length(k) == 1L)
  d <- h$data[[k]]
  d <- d[d$PANEL == panel, ]
  if ("x" %in% names(d)) d[order(d$x), ] else d
}

mp_label <- function(r) paste(r$lhs, r$op, r$rhs)
mp_red   <- "#F8766D"
mp_blue  <- "#00BFC4"
mp_shape <- function(r, level = 0.95) ifelse(r$p_adjusted < 1 - level, 19, 21)

test_that("the default plot shows the largest indices of modification_indices()", {
  r <- modification_indices(mp_fit("mlr"))
  p <- modification_plot(mp_fit("mlr"))
  h <- mp(p)
  top <- r[1:15, ]
  expect_identical(h$drawn, c("GeomHline", "GeomLine", "GeomPoint"))
  expect_equal(h$low, 0)
  expect_identical(h$labels[[1]], mp_label(top))
  for (g in c("GeomLine", "GeomPoint")) {
    d <- mp_layer(h, g)
    expect_equal(as.numeric(d$x), 1:15)
    expect_identical(d$y, top$mi_scaled)
  }
  # both signs and both shapes occur
  expect_identical(d$colour, ifelse(top$epc < 0, mp_red, mp_blue))
  expect_equal(d$shape, mp_shape(top))
  expect_length(unique(paste(d$colour, d$shape)), 4)
  line <- mp_layer(h, "GeomHline")
  expect_equal(line$yintercept, stats::qchisq(0.95, 1))
  expect_identical(line$linetype, "dashed")
  expect_identical(p$labels$y, "Scaled modification index")
  expect_match(p$labels$caption, "one test at the level 0.05.*Holm correction for 54 tests")
})

test_that("y = \"epc\" shows the standardized change with its interval", {
  r <- modification_indices(mp_fit("mlr"))
  r <- r[order(-abs(r$sepc_all)), ][1:15, ]
  p <- modification_plot(mp_fit("mlr"), y = "epc")
  h <- mp(p)
  expect_identical(h$drawn, c("GeomLinerange", "GeomErrorbar", "GeomPoint"))
  expect_identical(h$labels[[1]], mp_label(r))
  d <- mp_layer(h, "GeomPoint")
  expect_identical(d$y, abs(r$sepc_all))
  expect_equal(d$shape, mp_shape(r))
  # by hand: the standard error of the standardized change is abs(sepc_all) / sqrt(index)
  half <- stats::qnorm(0.975) * abs(r$sepc_all) / sqrt(r$mi_scaled)
  ci <- mp_layer(h, "GeomLinerange")
  expect_equal(ci$ymin, abs(r$sepc_all) - half, tolerance = 1e-10)
  expect_equal(ci$ymax, abs(r$sepc_all) + half, tolerance = 1e-10)
  expect_true(any(r$epc < 0))
  expect_equal(h$low, min(ci$ymin))
  expect_lt(h$low, 0)
  # delta differs by operator
  mark <- mp_layer(h, "GeomErrorbar")
  expect_identical(mark$ymin, ifelse(r$op == "=~", 0.4, 0.1))
  expect_identical(mark$ymax, mark$ymin)
  expect_setequal(r$op, c("=~", "~~"))
  expect_match(p$labels$caption, "95% confidence intervals.*delta.*Holm")
})

test_that("arguments are passed on to modification_indices()", {
  skip_on_cran()
  fit <- mp_fit("ml")
  p <- modification_plot(fit, op = "=~", level = 0.8, p_adjust = "BH", n_max = 100, title = "A")
  h <- mp(p)
  r <- modification_indices(fit, op = "=~", level = 0.8, p_adjust = "BH")
  d <- mp_layer(h, "GeomPoint")
  # all rows, with the index that is not scaled
  expect_identical(h$labels[[1]], mp_label(r))
  expect_identical(d$y, r$mi)
  expect_equal(d$shape, mp_shape(r, 0.8))
  expect_equal(mp_layer(h, "GeomHline")$yintercept, stats::qchisq(0.8, 1))
  expect_identical(p$labels$y, "Modification index")
  expect_identical(p$labels$title, "A")
  expect_match(p$labels$caption, "level 0.2\n.*Benjamini-Hochberg correction for 18 tests")

  # level is the one of the intervals too; operators without delta have no mark
  p <- modification_plot(fit, y = "epc", level = 0.8, delta = c("=~" = 0.3), p_adjust = "none")
  h <- mp(p)
  r <- modification_indices(fit)
  r <- r[order(-abs(r$sepc_all)), ][1:15, ]
  ci <- mp_layer(h, "GeomLinerange")
  expect_equal((ci$ymax - ci$ymin) / 2, stats::qnorm(0.9) * abs(r$sepc_all) / sqrt(r$mi),
               tolerance = 1e-10)
  mark <- mp_layer(h, "GeomErrorbar")
  expect_equal(as.numeric(mark$x), which(r$op == "=~"))
  expect_identical(unique(mark$ymin), 0.3)
  # nothing in the plot claims a correction
  expect_equal(mp_layer(h, "GeomPoint")$shape, ifelse(r$p_value < 0.2, 19, 21))
  expect_match(p$labels$caption, "p < 0.2, not corrected")
  expect_match(p$scales$get_scales("shape")$name, "not corrected")
})

test_that("alpha sets the significance and leaves the intervals", {
  skip_on_cran()
  fit <- mp_fit("ml")
  r <- modification_indices(fit, alpha = 0.001)
  p <- modification_plot(fit, alpha = 0.001)
  h <- mp(p)
  expect_equal(mp_layer(h, "GeomHline")$yintercept, stats::qchisq(0.999, 1))
  shape <- mp_shape(r[1:15, ], 0.999)
  expect_equal(mp_layer(h, "GeomPoint")$shape, shape)
  expect_false(identical(shape, mp_shape(r[1:15, ])))
  # what the tooltips show
  expect_identical(p$data[c("power", "decision")], r[1:15, c("power", "decision")])
  expect_match(p$labels$caption, "at the level 0.001\n.*p < 0.001 after")

  p <- modification_plot(fit, y = "epc", alpha = 0.001)
  expect_identical(mp_layer(mp(p), "GeomLinerange"),
                   mp_layer(mp(modification_plot(fit, y = "epc")), "GeomLinerange"))
  expect_match(p$labels$caption, "95% confidence intervals.*p < 0.001 after")
})

test_that("a plot with one parameter has no line and keeps colours and shapes", {
  skip_on_cran()
  h <- mp(modification_plot(mp_fit("mlr"), n_max = 1))
  expect_identical(h$drawn, c("GeomHline", "GeomPoint"))
  d <- mp_layer(h, "GeomPoint")
  # significant because of all 54 tests, not because of the one that is shown
  expect_equal(d[c("colour", "shape")], data.frame(colour = mp_blue, shape = 19))
  # the axis starts at zero also if the only interval lies above it
  h <- mp(modification_plot(mp_fit("mlr"), y = "epc", n_max = 1))
  expect_gt(mp_layer(h, "GeomLinerange")$ymin, 0)
  expect_equal(h$low, 0)
  # the correction does not depend on n_max: no point is filled at a strict level
  p <- modification_plot(mp_fit("mlr"), n_max = 1, level = 0.99999)
  expect_equal(mp_layer(mp(p), "GeomPoint")$shape, 21)
  expect_lt(modification_indices(mp_fit("mlr"))$p_value[1], 1e-5)
  expect_match(p$labels$caption, "Open points: p >= ")
})

test_that("each group has its own panel, in the order of the model", {
  skip_on_cran()
  fit <- mp_fit("groups")
  r <- modification_indices(fit)
  for (y in c("mi", "epc")) {
    p <- modification_plot(fit, y = y, n_max = 6)
    h <- mp(p)
    expect_identical(h$group, lavaan::lavInspect(fit, "group.label"))
    for (i in 1:2) {
      x <- r[r$group == h$group[i], ]
      height <- if (y == "mi") x$mi_scaled else abs(x$sepc_all)
      o <- order(-height)[1:6]
      expect_identical(h$labels[[i]], mp_label(x[o, ]))
      d <- mp_layer(h, "GeomPoint", i)
      expect_equal(as.numeric(d$x), 1:6)
      expect_identical(d$y, height[o])
      expect_equal(d$shape, mp_shape(x[o, ]))
    }
    expect_match(p$labels$caption, "54 tests in each group")
  }
})

test_that("`abbreviate` shortens the names of the variables in the labels", {
  skip_on_cran()
  fit <- mp_fit("groups")
  short <- function(x) sub("visual", "vsl", sub("textual", "txt", sub("speed", "spd", x)))
  full <- mp(modification_plot(fit, op = "=~", n_max = 18))
  expect_true(all(short(unlist(full$labels)) != unlist(full$labels)))
  # all parameters and a selection from another table: the same short forms, in the same order
  h <- mp(modification_plot(fit, op = "=~", n_max = 18, abbreviate = 3))
  expect_identical(h$labels, lapply(full$labels, short))
  few <- list(mp(modification_plot(fit, n_max = 4)),
              mp(modification_plot(fit, n_max = 4, abbreviate = 3)))
  expect_identical(few[[2]]$labels, lapply(few[[1]]$labels, short))
  # TRUE is a length of 8, which these names do not exceed
  expect_identical(mp(modification_plot(fit, n_max = 4, abbreviate = TRUE))$labels,
                   few[[1]]$labels)
})

test_that("short names stay different and thresholds stay whole", {
  # the second name is the short form of the first one; the fourth one has Czech letters
  x <- c("satisfaction_work", "stsfctn_", "satisfaction_home", "\u017eivotn\u00ed_spokojenost", "x1")
  expect_true("stsfctn_" %in% base::abbreviate(x[1], 8))
  expect_silent(s <- .short_names(c(x, x), 8))
  expect_named(s, x)
  expect_identical(anyDuplicated(s), 0L)
  expect_true(all(nchar(s) < nchar(x) | s == x))
  expect_identical(unname(s[c("stsfctn_", "x1")]), c("stsfctn_", "x1"))

  # a variable called like a threshold, and an intercept, which has no right side
  tab <- tibble::tibble(
    lhs = "threshold1", op = c("|", "~1", "~~"), rhs = c("t1", "", "t1"), mi = 3:1,
    mi_scaled = NA_real_, epc = 1, epc_lower = 0, epc_upper = 2, sepc_all = 1, p_adjusted = 1
  )
  short <- c(threshold1 = "th", t1 = "t")
  expect_identical(.mi_plot_data(tab, "mi", 15, 0.05, short)$label, c("th | t1", "th ~1", "th ~~ t"))
})

test_that("variances are left out for y = \"epc\", and missing intervals keep the point", {
  skip_on_cran()
  fit <- .fit_hs_cont(model = paste(.model_hs_ord, "\nx7 ~~ 0*x7\nx1 ~~ 0.5*x1"))
  r <- modification_indices(fit)
  shown <- mp(modification_plot(fit, n_max = 100))$labels[[1]]
  expect_true(all(c("x7 ~~ x7", "x1 ~~ x1") %in% shown))
  p <- modification_plot(fit, y = "epc", n_max = 100)
  usable <- r$lhs != r$rhs & !is.na(r$sepc_all)
  expect_setequal(mp(p)$labels[[1]], mp_label(r[usable, ]))
  # the correction still covers all rows
  expect_match(p$labels$caption, paste(nrow(r), "tests"))
  # a model with nothing but a fixed variance
  fit <- lavaan::sem("x1 ~~ 1*x1 + x2\nx2 ~~ x2", data = .hs_cont())
  expect_identical(mp(modification_plot(fit))$labels[[1]], "x1 ~~ x1")
  expect_error(modification_plot(fit, y = "epc"), "standardized expected change")

  # exogenous covariates: a change of zero without a standard error
  fit <- lavaan::sem(paste(.model_hs_ord, "\nspeed ~ visual + sex\nvisual ~ ageyr"),
                     data = .hs_cont())
  h <- mp(modification_plot(fit, y = "epc", n_max = 100))
  point <- h$labels[[1]] == "ageyr ~ sex"
  expect_identical(sum(point), 1L)
  expect_false(which(point) %in% as.numeric(mp_layer(h, "GeomLinerange")$x))
})

test_that("ties, signs, zero changes and names do not disturb the rows", {
  skip_on_cran()
  tab <- tibble::tibble(
    lhs = c("a___1", "a", "b", "c", "d", "a"), op = "~~", rhs = c("b", "b", "c", "d", "e", "b"),
    group = c("z", "z", "z", "z", "z", "a"),
    mi = c(9, 9, 9, 4, 0, 1), mi_scaled = NA_real_,
    epc = c(1, -1, 2, -2, 0, 1), epc_lower = c(0.5, -1.5, 1, -5, NA, -1),
    epc_upper = c(1.5, -0.5, 3, 1, NA, 3),
    sepc_all = c(0.5, -0.5, -1, 0, 0.1, 0.2), p_adjusted = 1, delta = 0.1
  )
  x <- .mi_plot_data(tab, "mi", 15, 0.05)
  expect_identical(x$label, paste(tab$lhs, tab$op, tab$rhs))
  expect_identical(as.character(unique(x$group)), c("z", "a"))
  # one position per row, in the order of the rows within each group
  expect_identical(anyDuplicated(x$position), 0L)
  expect_false(is.unsorted(as.integer(x$position)[1:5], strictly = TRUE))
  # epc and sepc_all with different signs (third row), a factor of zero (fourth)
  expect_equal(x$lower, c(0.25, 0.25, 0.5, NA, NA, -0.2))
  expect_equal(x$upper, c(0.75, 0.75, 1.5, NA, NA, 0.6))
})

test_that("ULS without robust corrections: no line, no intervals, no significance", {
  skip_on_cran()
  fit <- .fit_hs_cont(estimator = "ULS", se = "standard", test = "standard")
  geoms <- list(mi = c("GeomLine", "GeomPoint"), epc = c("GeomErrorbar", "GeomPoint"))
  for (y in names(geoms)) {
    expect_warning(p <- modification_plot(fit, y = y), "chi-square")
    h <- mp(p)
    expect_identical(h$drawn, geoms[[y]])
    expect_length(unique(mp_layer(h, "GeomPoint")$shape), 1)
    expect_null(p$scales$get_scales("shape"))
    expect_no_match(p$labels$caption, "Dashed|Vertical|Filled|Open")
    expect_match(p$labels$caption, "does not have a chi-square distribution")
  }
})

test_that("nothing to plot and invalid arguments are errors", {
  expect_error(modification_plot(.fit_cont()), "nothing to plot")
  fit <- mp_fit("ml")
  expect_error(modification_plot(fit, op = "~"), "operator in `op`")
  for (n in list(0, 1.5, NA_real_, Inf, c(5, 10), "5", NULL)) {
    expect_error(modification_plot(fit, n_max = n), "`n_max` must be")
  }
  for (x in list(NA, c(TRUE, FALSE), 0, 2.5, "8", NULL)) {
    expect_error(modification_plot(fit, abbreviate = x), "`abbreviate` must be")
  }
})
