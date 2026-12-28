# hopper_plot(): largest absolute residual correlations, with an optional
# reference band. vdiffr is not used; the plots are inspected through the layers.

# Fits used by several tests, fitted once
.hp_cache <- new.env()
hp_fit <- function(nm) {
  if (is.null(.hp_cache[[nm]])) {
    .hp_cache[[nm]] <- switch(
      nm,
      ml     = .fit_hs_cont(),
      mlr    = .fit_hs_cont(estimator = "MLR"),
      fiml   = .fit_hs_cont(missing = "ml", n_miss = 30),
      mg     = .fit_hs_cont(group = "school"),
      mixed  = .fit_mixed(),
      ord    = .fit_hs_ord(),
      rescov = .fit_rescov()
    )
  }
  .hp_cache[[nm]]
}

# What a plot draws: the geoms in drawing order, the data of the layers, and for
# each panel its group and the labels of its x axis from left to right. A plot is
# built only once, which takes most of the time of these tests.
hp <- function(p) {
  b   <- ggplot2::ggplot_build(p)
  lay <- b$layout$layout
  list(
    geoms  = unname(vapply(p$layers, function(l) class(l$geom)[1], "")),
    data   = b$data,
    group  = if (is.null(lay$group)) "1" else as.character(lay$group),
    labels = lapply(b$layout$panel_params[lay$PANEL], function(x) as.character(x$x$get_labels()))
  )
}

# Data of the layer with a geom in one panel, from left to right. `i` selects one
# of several layers with the same geom.
hp_layer <- function(h, geom, panel = 1L, i = NULL) {
  k <- which(h$geoms == geom)
  if (!is.null(i)) k <- k[i]
  stopifnot(length(k) == 1L)
  d <- h$data[[k]]
  d <- d[d$PANEL == panel, ]
  if ("x" %in% names(d)) d[order(d$x), ] else d
}

# ---- reference = "none" ------------------------------------------------------

test_that("the default plot shows the largest residual correlations of a single group", {
  fit <- hp_fit("ml")
  r   <- resid_cor(fit)
  for (k in c(10, 15, 1)) {
    p <- if (k == 15) hopper_plot(fit) else hopper_plot(fit, n_max = k)
    top <- r[seq_len(k), ]
    expect_s3_class(p, "ggplot")
    h <- hp(p)
    expect_identical(h$geoms, c("GeomLine", "GeomPoint"))
    expect_identical(h$labels[[1]], top$pair)
    for (g in c("GeomLine", "GeomPoint")) {
      d <- hp_layer(h, g)
      expect_equal(as.numeric(d$x), seq_len(k))
      expect_identical(d$y, top$abs_cor)
    }
    expect_identical(unique(d$size), 5)
    if (k > 1) expect_identical(d$colour == d$colour[top$cor < 0][1], top$cor < 0)
  }
  # more ranks than pairs
  expect_equal(nrow(hp_layer(hp(hopper_plot(fit, n_max = 100)), "GeomPoint")), 36)
})

test_that("the default plot has one panel per group", {
  fit <- hp_fit("mg")
  h   <- hp(hopper_plot(fit, n_max = 6))
  expect_identical(h$geoms, c("GeomLine", "GeomPoint"))
  expect_identical(h$group, c("Grant-White", "Pasteur"))
  r <- resid_cor(fit)
  for (i in 1:2) {
    top <- r[r$group == h$group[i], ][1:6, ]
    expect_identical(h$labels[[i]], top$pair)
    for (g in c("GeomLine", "GeomPoint")) {
      d <- hp_layer(h, g, i)
      expect_equal(as.numeric(d$x), 1:6)
      expect_identical(d$y, top$abs_cor)
    }
  }
})

test_that("title and axis labels", {
  p <- hopper_plot(hp_fit("ml"), title = "Residuals")
  expect_identical(p$labels$title, "Residuals")
  expect_identical(p$labels$x, "Variable pair")
  expect_identical(p$labels$y, "Absolute residual correlation")
  expect_identical(p$labels$colour, "Sign")
  expect_null(p$labels$caption)
  expect_null(hopper_plot(hp_fit("ml"))$labels$title)
  expect_identical(hopper_plot(hp_fit("mg"), "By school")$labels$title, "By school")
})

# ---- Reference band ----------------------------------------------------------

# Every panel of a plot with a band against the table of resid_reference(), in
# rank order: position, axis label, limit, median and observed value
expect_band <- function(p, ref, band = "simultaneous") {
  h <- hp(p)
  expect_identical(setdiff(h$geoms, "GeomHline"), c("GeomRibbon", "GeomLine", "GeomPoint"))
  if (!"group" %in% names(ref)) ref$group <- "1"
  expect_setequal(h$group, ref$group)
  for (i in seq_along(h$group)) {
    x <- ref[ref$group == h$group[i], ]
    x <- x[order(x$rank), ]
    expect_identical(h$labels[[i]], x$pair)
    ribbon   <- hp_layer(h, "GeomRibbon", i)
    med      <- hp_layer(h, "GeomLine", i, 1)
    observed <- hp_layer(h, "GeomLine", i, 2)
    points   <- hp_layer(h, "GeomPoint", i)
    for (d in list(ribbon, med, observed, points)) expect_equal(as.numeric(d$x), x$rank)
    # one ribbon and one line, not one per position
    for (d in list(ribbon, med, observed)) expect_length(unique(d$group), 1)
    expect_identical(ribbon$ymax, x[[band]])
    expect_true(all(ribbon$ymin == 0))
    expect_identical(med$y, x$median)
    expect_identical(unique(med$linetype), "dashed")
    expect_identical(observed$y, x$abs_cor)
    expect_identical(points$y, x$abs_cor)
  }
  invisible(h)
}

test_that("the band shows the values of resid_reference() (single group)", {
  fit <- hp_fit("ml")
  ref <- resid_reference(fit, n_draws = 200, seed = 1)
  h <- expect_band(hopper_plot(fit, reference = "robust", n_draws = 200, seed = 1), ref)
  # data on top of the band
  expect_identical(h$geoms, c("GeomRibbon", "GeomLine", "GeomLine", "GeomPoint"))
  # the points are those of the plot without a reference
  v <- c("x", "y", "colour", "size", "PANEL")
  expect_equal(hp_layer(h, "GeomPoint")[v], hp_layer(hp(hopper_plot(fit)), "GeomPoint")[v],
               ignore_attr = TRUE)
  # the two limits differ, so that the comparison can tell them apart
  expect_false(isTRUE(all.equal(ref$simultaneous, ref$pointwise)))
  p <- hopper_plot(fit, reference = "robust", band = "pointwise", n_draws = 200, seed = 1)
  expect_band(p, ref, "pointwise")
  # further arguments are passed on
  p <- hopper_plot(fit, reference = "normal", level = 0.8, n_max = 5, n_draws = 200, seed = 1)
  expect_band(p, resid_reference(fit, reference = "normal", level = 0.8, n_max = 5,
                                 n_draws = 200, seed = 1))
})

test_that("the band is in rank order within every panel of a multi-group plot", {
  fit <- hp_fit("mg")
  ref <- resid_reference(fit, n_max = 8, n_draws = 200, seed = 1)
  h   <- expect_band(
    hopper_plot(fit, n_max = 8, reference = "robust", n_draws = 200, seed = 1), ref
  )
  expect_identical(h$group, hp(hopper_plot(fit))$group)
  # the limits differ between the groups and decrease from left to right
  lim <- lapply(1:2, function(i) hp_layer(h, "GeomRibbon", i)$ymax)
  expect_false(identical(lim[[1]], lim[[2]]))
  for (y in lim) expect_true(all(diff(y) < 0))
})

test_that("pairs are placed by rank, not by row order or by tied residuals", {
  ref <- tibble::tibble(
    group = rep(c("b", "a"), c(4, 3)),
    rank  = c(1:4, 1:3),
    pair  = c("x9-y", "x7-y", "x3-y", "x1-y", "x7-y", "x9-y", "x1-y"),
    cor   = c(-0.2, 0.1, -0.1, 0, 0.3, 0, 0),
    abs_cor = abs(cor),      # ties at 0.1 and 0, not in alphabetical order
    median  = c(4:1, 3:1) / 40,
    pointwise    = c(4:1, 3:1) / 30,
    simultaneous = c(4:1, 3:1) / 20,
    p_value = 0.5
  )
  local_mocked_bindings(.hopper_reference = function(...) ref[c(6, 3, 1, 7, 4, 2, 5), ])
  expect_band(hopper_plot(hp_fit("mg"), reference = "robust"), ref)
  # the separator is used literally
  expect_band(hopper_plot(hp_fit("mg"), reference = "robust", sep = "."), ref)
  one <- ref[1:4, ]
  local_mocked_bindings(.hopper_reference = function(...) one[c(3, 1, 4, 2), ])
  expect_band(hopper_plot(hp_fit("ml"), reference = "robust"), one[names(one) != "group"])
})

# Bar, median and point of a panel with one rank; `x` is its row of the table
expect_bar <- function(h, x, panel = 1L) {
  bar <- hp_layer(h, "GeomCol", panel)
  med <- hp_layer(h, "GeomErrorbar", panel)
  pts <- hp_layer(h, "GeomPoint", panel)
  expect_equal(c(nrow(bar), nrow(med), nrow(pts)), c(1, 1, 1))
  expect_identical(c(bar$ymin, bar$ymax), c(0, x$simultaneous))
  expect_identical(c(med$ymin, med$ymax), rep(x$median, 2))
  expect_identical(pts$y, x$abs_cor)
  expect_identical(h$labels[[panel]], x$pair)
  # all at the same position
  expect_equal(as.numeric(c((bar$xmin + bar$xmax) / 2, (med$xmin + med$xmax) / 2, pts$x)),
               rep(1, 3))
}

test_that("a panel with one residual shows the limit as a bar", {
  skip_on_cran()
  fit <- hp_fit("ml")
  p <- hopper_plot(fit, n_max = 1, reference = "robust", n_draws = 200, seed = 1)
  h <- hp(p)
  expect_identical(h$geoms, c("GeomCol", "GeomErrorbar", "GeomPoint"))
  expect_bar(h, resid_reference(fit, n_max = 1, n_draws = 200, seed = 1))
  # drawn without a message about lines through single points
  expect_silent(ggplot2::ggplotGrob(p))

  # every group with one residual, limits joint over the groups
  fit <- hp_fit("mg")
  h   <- hp(hopper_plot(fit, n_max = 1, reference = "robust", n_draws = 200, seed = 1))
  ref <- resid_reference(fit, n_max = 1, n_draws = 200, seed = 1)
  for (i in 1:2) expect_bar(h, ref[ref$group == h$group[i], ], i)
})

test_that("panels with one and with several residuals can be combined", {
  skip_on_cran()
  fit <- hp_fit("mg")
  ref <- .hopper_reference(fit, n_max = 3, n_draws = 200, seed = 1)
  ref <- ref[ref$group == "Pasteur" | ref$rank == 1, ]
  local_mocked_bindings(.hopper_reference = function(...) ref)
  p <- hopper_plot(fit, reference = "robust")
  expect_silent(ggplot2::ggplotGrob(p))
  h <- hp(p)
  expect_identical(h$group, c("Grant-White", "Pasteur"))
  expect_bar(h, ref[ref$group == "Grant-White", ], 1)
  expect_equal(nrow(hp_layer(h, "GeomRibbon", 1)), 0)
  expect_equal(nrow(hp_layer(h, "GeomCol", 2)), 0)
  x <- ref[ref$group == "Pasteur", ]
  expect_identical(h$labels[[2]], x$pair)
  expect_equal(as.numeric(hp_layer(h, "GeomRibbon", 2)$x), 1:3)
  expect_identical(hp_layer(h, "GeomRibbon", 2)$ymax, x$simultaneous)
  expect_identical(hp_layer(h, "GeomLine", 2, 1)$y, x$median)
  expect_identical(hp_layer(h, "GeomLine", 2, 2)$y, x$abs_cor)
})

test_that("ordinal and mixed models", {
  skip_on_cran()
  for (nm in c("ord", "mixed", "rescov")) {
    fit <- hp_fit(nm)
    p <- hopper_plot(fit, reference = "robust", n_draws = 200, seed = 1)
    expect_band(p, resid_reference(fit, n_draws = 200, seed = 1))
  }
  expect_error(hopper_plot(hp_fit("ord"), reference = "normal"), "categorical indicators")
})

test_that("`information` selects the band as in resid_reference()", {
  skip_on_cran()
  fit <- hp_fit("mlr")
  top <- function(information) {
    p <- hopper_plot(fit, reference = "robust", n_draws = 200, seed = 1,
                     information = information)
    h <- expect_band(p, resid_reference(fit, n_draws = 200, seed = 1, information = information))
    hp_layer(h, "GeomRibbon")$ymax
  }
  expected <- top("expected")
  expect_false(identical(top("observed"), expected))
  p <- hopper_plot(fit, reference = "robust", n_draws = 200, seed = 1)
  expect_identical(hp_layer(hp(p), "GeomRibbon")$ymax, expected)
  expect_error(hopper_plot(fit, reference = "normal", information = "observed"),
               "`information = \"observed\"` is not available with `reference = \"normal\"`")
  # not used without a reference
  expect_equal(hp(hopper_plot(fit, information = "observed")), hp(hopper_plot(fit)))
})

test_that("missing values: a warning about MCAR only for a band with expected information", {
  skip_on_cran()
  fit <- hp_fit("fiml")
  for (ref in c("robust", "normal")) {
    expect_warning(hopper_plot(fit, reference = ref, n_draws = 20, seed = 1),
                   class = "lavdiag_mcar_warning")
  }
  expect_no_warning(hopper_plot(fit, reference = "robust", n_draws = 20, seed = 1,
                                information = "observed"))
  expect_no_warning(hopper_plot(fit))
})

test_that("`cutoff` draws a line in every panel, with and without a reference", {
  skip_on_cran()
  fit <- hp_fit("mg")
  h0  <- hp(hopper_plot(fit))
  p   <- hopper_plot(fit, cutoff = 0.1)
  h   <- hp(p)
  expect_identical(h$geoms, c("GeomHline", "GeomLine", "GeomPoint"))
  expect_equal(h$data[-1], h0$data)
  expect_null(p$labels$caption)
  line <- h$data[[1]]
  expect_identical(line$yintercept, c(0.1, 0.1))
  expect_equal(as.integer(line$PANEL), 1:2)
  expect_identical(unique(line$linetype), "dotted")

  h <- hp(hopper_plot(hp_fit("ml"), cutoff = 0.2))
  expect_identical(h$geoms, c("GeomHline", "GeomLine", "GeomPoint"))
  expect_identical(h$data[[1]]$yintercept, 0.2)

  h <- expect_band(
    hopper_plot(hp_fit("ml"), cutoff = 0, reference = "robust", n_draws = 200, seed = 1),
    resid_reference(hp_fit("ml"), n_draws = 200, seed = 1)
  )
  expect_identical(hp_layer(h, "GeomHline")$yintercept, 0)
})

test_that("the caption describes the band", {
  x <- .hopper_plot_caption("robust", "simultaneous", 0.95, FALSE)
  expect_match(x, "robust reference")
  expect_match(x, "simultaneous 95% limit, dashed line = median")
  x <- .hopper_plot_caption("normal", "pointwise", 0.975, FALSE)
  expect_match(x, "normal-theory reference")
  expect_match(x, "pointwise 97.5% limit")
  # one test for all panels, but only for the simultaneous band
  joint <- .hopper_plot_caption("robust", "simultaneous", 0.9, TRUE)
  expect_match(joint, "simultaneous 90% limit \\(joint over all groups\\)")
  expect_no_match(.hopper_plot_caption("robust", "pointwise", 0.9, TRUE), "joint")

  p <- hopper_plot(hp_fit("mg"), "Title", reference = "robust", level = 0.9, n_draws = 200)
  expect_identical(p$labels$title, "Title")
  expect_identical(p$labels$caption, joint)
  expect_null((p + ggplot2::labs(caption = NULL))$labels$caption)
})

test_that("`seed` makes the plot reproducible and leaves the session's RNG alone", {
  skip_on_cran()
  fit <- hp_fit("ml")
  withr::local_seed(5)
  before <- .Random.seed
  lim <- function(...) {
    h <- hp(hopper_plot(fit, n_max = 3, reference = "robust", n_draws = 200, ...))
    hp_layer(h, "GeomRibbon")$ymax
  }
  a <- lim(seed = 1)
  expect_identical(lim(seed = 1), a)
  expect_false(identical(lim(seed = 2), a))
  hopper_plot(fit)
  expect_identical(.Random.seed, before)
  lim()
  expect_false(identical(.Random.seed, before))
})

test_that("invalid arguments are errors", {
  fit <- hp_fit("ml")
  for (bad in list(-0.1, NA_real_, Inf, c(0.1, 0.2), "0.1", numeric(0), TRUE)) {
    expect_error(hopper_plot(fit, cutoff = bad), "`cutoff` must be")
    expect_error(hopper_plot(fit, reference = "robust", cutoff = bad), "`cutoff` must be")
  }
  expect_error(hopper_plot(fit, reference = "bootstrap"), "should be one of")
  expect_error(hopper_plot(fit, reference = "robust", band = "both"), "should be one of")
  expect_error(hopper_plot(fit, information = "default"), "should be one of")
  expect_error(hopper_plot(fit, reference = "robust", level = 95), "`level` must be")
  expect_error(hopper_plot(fit, reference = "robust", n_max = 0), "`n_max` must be")
  expect_error(hopper_plot(fit, reference = "robust", n_draws = 10), "at least 19")
  expect_error(hopper_plot(fit, reference = "robust", seed = 1.5), "`seed` must be")
  expect_error(hopper_plot(lm(x1 ~ x2, .hs_cont())), "must be a fitted lavaan")
  # no reference where none is available, but the plot itself still works
  expect_error(hopper_plot(.fit_cont(), reference = "robust"), "zero degrees of freedom")
  expect_s3_class(hopper_plot(.fit_cont()), "ggplot")
})
