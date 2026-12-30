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
# each panel its group and the labels of its x axis from left to right. The y axis
# must include zero in every panel; the blank layer that extends it is left out. A
# plot is built only once, which takes most of the time of these tests.
hp <- function(p) {
  b   <- ggplot2::ggplot_build(p)
  lay <- b$layout$layout
  for (x in b$layout$panel_params) {
    expect_lte(x$y.range[1], 0)
    expect_gte(x$y.range[2], 0)
  }
  geoms <- unname(vapply(p$layers, function(l) class(l$geom)[1], ""))
  drawn <- geoms != "GeomBlank"
  list(
    geoms  = geoms[drawn],
    data   = b$data[drawn],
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

# Filled (19) or open (21) point for each row of a table of resid_cor()
hp_shape <- function(r, level = 0.95) ifelse(r$p_adjusted < 1 - level, 19, 21)

# ---- reference = "none" ------------------------------------------------------

test_that("the default plot shows the largest residual correlations of a single group", {
  fit <- hp_fit("ml")
  r   <- resid_cor(fit)
  for (k in c(10, 15, 1)) {
    p <- if (k == 15) hopper_plot(fit) else hopper_plot(fit, n_max = k)
    top <- r[seq_len(k), ]
    expect_s3_class(p, "ggplot")
    h <- hp(p)
    # no line through a single point, and no message of ggplot2 about it
    expect_identical(h$geoms, c(if (k > 1) "GeomLine", "GeomPoint"))
    if (k == 1) expect_silent(ggplot2::ggplotGrob(p))
    expect_identical(h$labels[[1]], top$pair)
    for (g in h$geoms) {
      d <- hp_layer(h, g)
      expect_equal(as.numeric(d$x), seq_len(k))
      expect_identical(d$y, top$abs_cor)
    }
    expect_identical(unique(d$size), 4)
    # the same colour and shape of a pair for every n_max
    expect_identical(d$colour, ifelse(top$cor < 0, "#F8766D", "#00BFC4"))
    expect_equal(d$shape, hp_shape(top))
    if (k == 15) expect_length(unique(paste(d$colour, d$shape)), 4)
    expect_identical(p$labels$caption,
                     "Filled points: p < 0.05 after the Holm correction for 36 tests")
  }
  # more ranks than pairs
  expect_equal(nrow(hp_layer(hp(hopper_plot(fit, n_max = 100)), "GeomPoint")), 36)
})

test_that("the default plot has one panel per group", {
  fit <- hp_fit("mg")
  h   <- hp(hopper_plot(fit, n_max = 6))
  expect_identical(h$geoms, c("GeomLine", "GeomPoint"))
  # the order of the groups in the model, not the alphabet
  expect_identical(h$group, c("Pasteur", "Grant-White"))
  r <- resid_cor(fit)
  for (i in 1:2) {
    top <- r[r$group == h$group[i], ][1:6, ]
    # corrected within the group
    expect_equal(hp_layer(h, "GeomPoint", i)$shape, hp_shape(top))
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
  expect_null(hopper_plot(hp_fit("ml"))$labels$title)
  expect_identical(hopper_plot(hp_fit("mg"), "By school")$labels$title, "By school")
})

test_that("`level` and `p_adjust` set which points are filled", {
  skip_on_cran()
  fit <- hp_fit("ml")
  r <- resid_cor(fit, p_adjust = "none")[1:15, ]
  p <- hopper_plot(fit, level = 0.99, p_adjust = "none")
  shape <- hp_layer(hp(p), "GeomPoint")$shape
  expect_equal(shape, ifelse(r$p_value < 0.01, 19, 21))
  # neither the level nor the correction can be ignored without changing a point
  expect_false(identical(shape, ifelse(r$p_value < 0.05, 19, 21)))
  expect_false(identical(shape, hp_shape(resid_cor(fit)[1:15, ], 0.99)))
  expect_match(p$labels$caption, "p < 0.01, not corrected for multiple testing \\(36 tests\\)")
  expect_match(p$scales$get_scales("shape")$name, "not corrected")
})

test_that("residuals without a z-statistic", {
  skip_on_cran()
  fit <- hp_fit("ml")
  full <- .resid_cor_table(fit, "cor.bentler")
  # one is missing: an open point
  local_mocked_bindings(.resid_cor_table = function(...) dplyr::mutate(full, z = replace(z, 1, NA)))
  p <- hopper_plot(fit)
  expect_silent(ggplot2::ggplotGrob(p))
  expect_equal(hp_layer(hp(p), "GeomPoint")$shape[1:2], c(21, 19))
  expect_match(p$labels$caption, "35 tests")
  # all are missing, or there is no column: no distinction and no word about significance
  for (x in list(dplyr::mutate(full, z = NA_real_), dplyr::select(full, -"z"))) {
    local_mocked_bindings(.resid_cor_table = function(...) x)
    p <- hopper_plot(fit)
    expect_length(unique(hp_layer(hp(p), "GeomPoint")$shape), 1)
    expect_null(p$scales$get_scales("shape"))
    expect_null(p$labels$caption)
  }
})

test_that("`abbreviate` shortens the names of the two variables", {
  skip_on_cran()
  d <- .hs_cont()
  item <- paste0("satisfaction_", c("work", "home", "friends", "health"))
  names(d)[match(paste0("x", 1:4), names(d))] <- item
  fit <- lavaan::cfa(paste("f =~", paste(item, collapse = " + ")), data = d)
  full <- hp(hopper_plot(fit))$labels[[1]]
  expect_identical(full, resid_cor(fit)$pair)
  h <- hp(hopper_plot(fit, abbreviate = 6))
  short <- .plot_short_names(fit, 6)
  pairs <- strsplit(full, "-", fixed = TRUE)
  expect_identical(h$labels[[1]], vapply(pairs, function(x) paste(short[x], collapse = "-"), ""))
  expect_true(all(nchar(h$labels[[1]]) < nchar(full)))
  # the same short forms as in modification_plot()
  p <- modification_plot(fit, op = "~~", abbreviate = 6)
  other <- as.character(ggplot2::ggplot_build(p)$layout$panel_params[[1]]$x$get_labels())
  expect_setequal(unlist(strsplit(other, " ~~ ")), unlist(strsplit(h$labels[[1]], "-")))

  # names are not cut out of the pair, where a hyphen would be ambiguous
  tab <- tibble::tibble(v1 = c("a-b", "a"), v2 = c("c", "d-e"), pair = c("a-b-c", "a-d-e"),
                        cor = c(0.2, 0.1), abs_cor = cor)
  x <- .hopper_plot_data(tab, NULL, 15, 0.95, "1", c("a-b" = "X", "d-e" = "Y"))
  expect_identical(x$label, c("X-c", "a-Y"))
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
  # the points are those of the plot without a reference, also filled and open ones
  v <- c("x", "y", "colour", "shape", "size", "PANEL")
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
  expect_identical(h$group, c("Pasteur", "Grant-White"))
  # the limits differ between the groups and decrease from left to right
  lim <- lapply(1:2, function(i) hp_layer(h, "GeomRibbon", i)$ymax)
  expect_false(identical(lim[[1]], lim[[2]]))
  for (y in lim) expect_true(all(diff(y) < 0))
})

test_that("pairs are placed by rank, not by row order or by tied residuals", {
  ref <- tibble::tibble(
    group = rep(c("Pasteur", "Grant-White"), c(4, 3)),
    rank  = c(1:4, 1:3),
    pair  = c("x3-x9", "x2-x7", "x1-x3", "x1-x2", "x2-x7", "x3-x9", "x1-x2"),
    cor   = c(-0.2, 0.1, -0.1, 0, 0.3, 0, 0),
    abs_cor = abs(cor),      # ties at 0.1 and 0, not in alphabetical order
    median  = c(4:1, 3:1) / 40,
    pointwise    = c(4:1, 3:1) / 30,
    simultaneous = c(4:1, 3:1) / 20,
    p_value = 0.5,
    p_largest = 0.4
  )
  local_mocked_bindings(.hopper_reference = function(...) ref[c(6, 3, 1, 7, 4, 2, 5), ])
  expect_band(hopper_plot(hp_fit("mg"), reference = "robust"), ref)
  # the separator has no effect, also if it occurs in the labels
  expect_band(hopper_plot(hp_fit("mg"), reference = "robust", sep = "x"), ref)
  one <- ref[1:4, ]
  one$group <- "1"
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
  expect_identical(h$group, c("Pasteur", "Grant-White"))
  expect_bar(h, ref[ref$group == "Grant-White", ], 2)
  expect_equal(nrow(hp_layer(h, "GeomRibbon", 2)), 0)
  expect_equal(nrow(hp_layer(h, "GeomCol", 1)), 0)
  x <- ref[ref$group == "Pasteur", ]
  expect_identical(h$labels[[1]], x$pair)
  expect_equal(as.numeric(hp_layer(h, "GeomRibbon", 1)$x), 1:3)
  expect_identical(hp_layer(h, "GeomRibbon", 1)$ymax, x$simultaneous)
  expect_identical(hp_layer(h, "GeomLine", 1, 1)$y, x$median)
  expect_identical(hp_layer(h, "GeomLine", 1, 2)$y, x$abs_cor)
})

test_that("ordinal and mixed models", {
  skip_on_cran()
  for (nm in c("ord", "mixed", "rescov")) {
    fit <- hp_fit(nm)
    # lavaan computes its residuals, the slow part, only once for the band and the p-values
    calls <- residual_calls(p <- hopper_plot(fit, reference = "robust", n_draws = 200, seed = 1))
    expect_length(calls, 1)
    h <- expect_band(p, resid_reference(fit, n_draws = 200, seed = 1))
    # also for the residual of `rescov` that the reference sets to zero
    r <- resid_cor(fit)
    expect_equal(hp_layer(h, "GeomPoint")$shape, hp_shape(r[match(h$labels[[1]], r$pair), ]))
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
  expect_no_match(p$labels$caption, "correct model")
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
  ref <- tibble::tibble(rank = 1:3, p_value = 0.0202, p_largest = 0.0004)
  x <- .hopper_plot_caption(ref, "robust", "simultaneous", 0.95, FALSE)
  expect_match(x, "robust reference")
  expect_match(x, "simultaneous 95% limit, dashed line = median")
  x <- .hopper_plot_caption(ref, "normal", "pointwise", 0.975, FALSE)
  expect_match(x, "normal-theory reference")
  expect_match(x, "pointwise 97.5% limit")
  # one test for all panels, but only for the simultaneous band
  expect_match(.hopper_plot_caption(ref, "robust", "simultaneous", 0.9, TRUE),
               "simultaneous 90% limit \\(joint over all groups\\)")
  expect_no_match(.hopper_plot_caption(ref, "robust", "pointwise", 0.9, TRUE), "limit \\(joint")

  fit <- hp_fit("mg")
  p <- hopper_plot(fit, "Title", reference = "robust", level = 0.9, n_draws = 200, seed = 1)
  expect_identical(p$labels$title, "Title")
  # after the band the sentence about the points
  expect_identical(
    p$labels$caption,
    paste0(.hopper_plot_caption(resid_reference(fit, n_draws = 200, seed = 1), "robust",
                                "simultaneous", 0.9, TRUE),
           "\nFilled points: p < 0.1 after the Holm correction for 36 tests in each group")
  )
  expect_null((p + ggplot2::labs(caption = NULL))$labels$caption)
})

test_that("the caption gives the p-values of the envelope and of the largest residual", {
  last <- function(x) sub(".* = median\n", "", x)
  ref  <- tibble::tibble(rank = 1:3, p_value = 0.0202, p_largest = 0.0004)
  for (band in c("simultaneous", "pointwise")) {
    expect_identical(
      last(.hopper_plot_caption(ref, "robust", band, 0.95, FALSE)),
      "Envelope test of the 3 largest residuals: p = 0.020; largest residual alone: p < 0.001"
    )
  }
  # the largest number of residuals in a panel
  expect_identical(
    last(.hopper_plot_caption(ref[c(1:3, 1:2), ], "robust", "simultaneous", 0.95, TRUE)),
    paste0("Envelope test of the 3 largest residuals per group: p = 0.020,\n",
           "largest residual per group alone: p < 0.001 (both joint over all groups)")
  )
  # one residual per panel: one test
  one <- function(ref, ...) last(.hopper_plot_caption(ref, "robust", "simultaneous", 0.95, ...))
  expect_identical(one(ref[1, ], FALSE), "Test of the largest residual: p < 0.001")
  expect_identical(one(ref[c(1, 1), ], TRUE),
                   "Test of the largest residual per group: p < 0.001 (joint over all groups)")

  # rounding never moves a p-value to the other side of 1 - level
  expect_identical(.hopper_caption_p(0.0504, 0.95), "= 0.0504")
  expect_identical(.hopper_caption_p(0.0496, 0.95), "= 0.050")
  expect_identical(.hopper_caption_p(0.05, 0.95), "= 0.050")
  expect_identical(.hopper_caption_p(0.1, 0.9), "= 0.100")    # 1 - 0.9 < 0.1
  expect_identical(.hopper_caption_p(0.001, 0.95), "= 0.001")
  expect_identical(.hopper_caption_p(0.0008, 0.9995), "= 0.0008")
  expect_identical(.hopper_caption_p(0.00002, 0.9995), "< 0.0001")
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
  # `level` also sets which points are filled, so it matters without a reference
  for (ref in c("none", "robust")) {
    expect_error(hopper_plot(fit, reference = ref, level = 95), "`level` must be")
  }
  expect_error(hopper_plot(fit, p_adjust = "tukey"), "should be one of")
  expect_error(hopper_plot(fit, abbreviate = 0), "`abbreviate` must be")
  expect_error(hopper_plot(fit, reference = "robust", n_max = 0), "`n_max` must be")
  expect_error(hopper_plot(fit, reference = "robust", n_draws = 10), "at least 19")
  expect_error(hopper_plot(fit, reference = "robust", seed = 1.5), "`seed` must be")
  expect_error(hopper_plot(lm(x1 ~ x2, .hs_cont())), "must be a fitted lavaan")
  # no reference where none is available, but the plot itself still works
  expect_error(hopper_plot(.fit_cont(), reference = "robust"), "zero degrees of freedom")
  expect_s3_class(hopper_plot(.fit_cont()), "ggplot")
})
