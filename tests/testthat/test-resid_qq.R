# The plot. The engine is tested in test-resid_qq_helpers.R.

# Data of the layers with the geom `geom`, as drawn
qq_layer <- function(p, geom) {
  is <- vapply(p$layers, function(l) class(l$geom)[1] == geom, NA)
  ggplot2::layer_data(p, which(is))
}
qq_geoms <- function(p) unname(vapply(p$layers, function(l) class(l$geom)[1], ""))

test_that("resid_qq returns ggplot for single- and multi-group", {
  p1 <- resid_qq(.fit_cont(n = 100))
  expect_true(inherits(p1, "ggplot"))

  p2 <- resid_qq(.fit_ord(n = 200))
  expect_true(inherits(p2, "ggplot"))
})

test_that("without a reference, the plot shows the z-statistics of lavaan only", {
  text <- if (requireNamespace("ggrepel", quietly = TRUE)) "GeomTextRepel" else "GeomText"
  fits <- list(.fit_hs_cont(), .fit_hs_cont(group = "school"), .fit_mixed())
  for (fit in fits) {
    # the RNG is not used and the arguments for the band are not evaluated
    withr::local_seed(1)
    before <- .Random.seed
    p <- resid_qq(fit, n = 3, title = "T", level = 7, n_draws = 0, seed = "a")
    expect_identical(.Random.seed, before)
    expect_identical(qq_geoms(p), c("GeomAbline", "GeomPoint", text))
    expect_identical(p$labels$title, "T")
    expect_null(p$labels$caption)
    expect_identical(c(p$labels$x, p$labels$y), c("Theoretical", "Observed"))
    line <- qq_layer(p, "GeomAbline")
    expect_true(all(line$intercept == 0 & line$slope == 1))

    r <- resid_cor(fit)
    if (!"group" %in% names(r)) r$group <- "1"
    points <- qq_layer(p, "GeomPoint")
    labels <- qq_layer(p, text)
    # panels in the order of the model, not of the alphabet
    groups <- intersect(c("Pasteur", "Grant-White", "1"), r$group)
    for (g in seq_along(groups)) {
      rg <- r[r$group == groups[g], ]
      expect_equal(points$y[points$PANEL == g], sort(rg$z))
      expect_equal(points$x[points$PANEL == g], stats::qnorm(stats::ppoints(nrow(rg))))
      expect_setequal(labels$label[labels$PANEL == g],
                      rg$pair[order(-abs(rg$z))][1:3])
    }
  }
})

test_that("the band shows the values of the engine for the same seed", {
  fit <- .fit_hs_cont()
  p   <- resid_qq(fit, n = 4, reference = "robust", level = 0.9, n_draws = 200, seed = 3)
  ref <- .resid_qq_reference(fit, "robust", level = 0.9, n_draws = 200, seed = 3)
  expect_identical(qq_geoms(p)[1:4], c("GeomRibbon", "GeomAbline", "GeomLine", "GeomPoint"))

  points <- qq_layer(p, "GeomPoint")
  expect_equal(points$x, ref$expected)
  expect_equal(points$y, ref$z)
  median <- qq_layer(p, "GeomLine")
  expect_equal(median$x, ref$expected)
  expect_equal(median$y, ref$median)
  expect_identical(unique(median$linetype), "dashed")
  # one ribbon per tail; nothing between them
  ribbon <- qq_layer(p, "GeomRibbon")
  expect_length(unique(ribbon$group), 2)
  tails <- split(ribbon, ribbon$group)
  expect_equal(tails[[1]][c("x", "ymin", "ymax")],
               data.frame(x = ref$expected, ymin = ref$lower, ymax = ref$upper)[1:4, ],
               ignore_attr = TRUE)
  expect_equal(tails[[2]][c("x", "ymin", "ymax")],
               data.frame(x = ref$expected, ymin = ref$lower, ymax = ref$upper)[33:36, ],
               ignore_attr = TRUE)
  # points, diagonal and labels are those of the plot without a reference
  p0 <- resid_qq(fit, n = 4)
  for (i in c("GeomAbline", "GeomPoint", qq_geoms(p0)[3])) {
    drop <- function(d) d[setdiff(names(d), "group")]
    expect_equal(drop(qq_layer(p, i)), drop(qq_layer(p0, i)), ignore_attr = TRUE)
  }

  expect_identical(p$labels$caption, paste0(
    "Expected under a correct model (robust reference), after removing the mean:\n",
    "shaded = simultaneous 90% limits for the lowest and highest 10% of the points,\n",
    "dashed line = median. Test of these points: p = ", format(ref$p_value[1], digits = 3)
  ))
  expect_null((p + ggplot2::labs(caption = NULL))$labels$caption)
  p <- resid_qq(fit, title = "T", reference = "normal", n_draws = 200, seed = 3)
  expect_identical(p$labels$title, "T")
  expect_match(p$labels$caption, "(normal-theory reference)", fixed = TRUE)
  expect_equal(qq_layer(p, "GeomLine")$y,
               .resid_qq_reference(fit, "normal", n_draws = 200, seed = 3)$median)
})

test_that("several groups: two ribbons per panel and one test", {
  skip_on_cran()
  fit <- .fit_hs_cont(group = "school")
  p   <- resid_qq(fit, n = 2, reference = "robust", n_draws = 200, seed = 1)
  ref <- .resid_qq_reference(fit, n_draws = 200, seed = 1)
  ribbon <- qq_layer(p, "GeomRibbon")
  points <- qq_layer(p, "GeomPoint")
  median <- qq_layer(p, "GeomLine")
  for (g in 1:2) {
    x <- ref[ref$group == c("Pasteur", "Grant-White")[g], ]
    b <- ribbon[ribbon$PANEL == g, ]
    expect_length(unique(b$group), 2)
    expect_equal(sort(b$ymin), sort(x$lower))
    expect_equal(sort(b$ymax), sort(x$upper))
    expect_equal(points$y[points$PANEL == g], x$z)
    expect_equal(median$y[median$PANEL == g], x$median)
  }
  expect_match(p$labels$caption, "(joint over all groups)", fixed = TRUE)
  expect_match(p$labels$caption, paste("p =", format(ref$p_value[1], digits = 3)), fixed = TRUE)
  expect_equal(nrow(p$layers[[5]]$data), 4)
})

test_that("resid_reference(plot = \"qq\") returns the numbers that the plot shows", {
  same <- function(fit, ...) {
    p <- resid_qq(fit, ..., n_draws = 200, seed = 2)
    x <- resid_reference(fit, ..., n_draws = 200, seed = 2, plot = "qq")
    if (!"group" %in% names(x)) x$group <- "1"
    points <- qq_layer(p, "GeomPoint")
    median <- qq_layer(p, "GeomLine")
    ribbon <- qq_layer(p, "GeomRibbon")
    expect_equal(nrow(points), nrow(x))
    groups <- intersect(c("Pasteur", "Grant-White", "1"), x$group)
    for (g in seq_along(groups)) {
      xg   <- x[x$group == groups[g], ]
      tail <- xg[!is.na(xg$tail), ]
      expect_identical(points$x[points$PANEL == g], xg$expected)
      expect_identical(points$y[points$PANEL == g], xg$z)
      expect_identical(median$x[median$PANEL == g], xg$expected)
      expect_identical(median$y[median$PANEL == g], xg$median)
      # one ribbon per tail
      band <- ribbon[ribbon$PANEL == g, ]
      band <- band[order(band$x), ]
      expect_identical(band$x, tail$expected)
      expect_identical(band$ymin, tail$lower)
      expect_identical(band$ymax, tail$upper)
      expect_identical(match(band$group, unique(band$group)),
                       match(tail$tail, c("lower", "upper")))
    }
    expect_match(p$labels$caption, paste("p =", format(x$p_value[1], digits = 3)), fixed = TRUE)
  }
  same(.fit_hs_cont(), reference = "robust")
  same(.fit_hs_cont(group = "school"), reference = "normal", level = 0.8)
  skip_on_cran()
  same(.fit_hs_cont(), reference = "normal", level = 0.9)
  same(.fit_hs_cont(group = "school", group.equal = "loadings"), reference = "robust")
  same(.fit_hs_cont(estimator = "MLR"), reference = "robust", information = "observed")
  # missing values: one warning each
  fit <- .fit_hs_cont(missing = "ml", n_miss = 30)
  expect_length(testthat::capture_warnings(same(fit, reference = "robust")), 2)
  expect_no_warning(same(fit, reference = "robust", information = "observed"))
})

test_that("pairs without sampling variance are at zero, small tails are drawn as bars", {
  skip_on_cran()
  # 6 and 10 pairs: one point per tail
  for (fit in list(.fit_rescov(), .fit_mixed_rescov())) {
    p      <- resid_qq(fit, reference = "robust", n_draws = 200, seed = 1)
    ref    <- .resid_qq_reference(fit, n_draws = 200, seed = 1)
    m      <- nrow(ref)
    points <- qq_layer(p, "GeomPoint")
    expect_equal(points$y, ref$z)
    expect_true(any(points$y == 0))
    ribbon <- qq_layer(p, "GeomRibbon")
    ribbon <- ribbon[order(ribbon$x), ]
    expect_equal(ribbon$x, ref$expected[c(1, 1, m, m)] + c(-0.1, 0.1, -0.1, 0.1))
    expect_equal(ribbon$ymin, ref$lower[c(1, 1, m, m)])
    expect_equal(ribbon$ymax, ref$upper[c(1, 1, m, m)])
    expect_length(unique(ribbon$group), 2)
    expect_no_warning(ggplot2::ggplotGrob(p))
  }
})

test_that("a group with a single point has neither band nor median line", {
  ref <- tibble::tibble(
    group = c("a", "a", "a", "b"), pair = paste0("p", 1:4), z = c(-1, 0, 2, 1),
    expected = c(-0.8, 0, 0.8, 0), median = c(-1, 0, 1, 1), tail = c("lower", NA, "upper", NA),
    lower = c(-3, NA, 0, NA), upper = c(0, NA, 3, NA), p_value = 0.5
  )
  p <- .resid_qq_plot_band(ref, 5, TRUE)
  expect_no_warning(ggplot2::ggplotGrob(p))
  expect_identical(as.integer(unique(qq_layer(p, "GeomRibbon")$PANEL)), 1L)
  expect_identical(as.integer(unique(qq_layer(p, "GeomLine")$PANEL)), 1L)
  expect_equal(nrow(qq_layer(p, "GeomPoint")), 4)
})

test_that("ordinal and incomplete data", {
  skip_on_cran()
  fit <- .fit_hs_ord()
  a <- resid_qq(fit, reference = "robust", n_draws = 200, seed = 1)
  expect_equal(qq_layer(a, "GeomPoint")$y, sort(resid_cor(fit)$z))
  # no information matrix in the least-squares estimators
  b <- resid_qq(fit, reference = "robust", n_draws = 200, seed = 1, information = "observed")
  expect_equal(qq_layer(b, "GeomRibbon"), qq_layer(a, "GeomRibbon"))
  expect_error(resid_qq(fit, reference = "normal"), "categorical indicators")

  fit <- .fit_hs_cont(missing = "ml", n_miss = 30)
  expect_warning(p <- resid_qq(fit, reference = "robust", n_draws = 200, seed = 1),
                 class = "lavdiag_mcar_warning")
  ref <- suppressWarnings(.resid_qq_reference(fit, n_draws = 200, seed = 1))
  expect_equal(sort(qq_layer(p, "GeomRibbon")$ymax), sort(ref$upper))
  expect_no_warning(
    resid_qq(fit, reference = "robust", n_draws = 200, seed = 1, information = "observed")
  )
  expect_no_warning(resid_qq(fit))
  expect_error(resid_qq(fit, reference = "normal"), "data with missing values.*\"robust\"")
})

test_that("`information` changes the band of an MLR fit, not the points", {
  skip_on_cran()
  fit <- .fit_hs_cont(estimator = "MLR")
  p <- lapply(c(expected = "expected", observed = "observed"), function(i) {
    resid_qq(fit, reference = "robust", n_draws = 200, seed = 1, information = i)
  })
  expect_equal(qq_layer(resid_qq(fit, reference = "robust", n_draws = 200, seed = 1), "GeomRibbon"),
               qq_layer(p$expected, "GeomRibbon"))
  for (i in names(p)) {
    ref <- .resid_qq_reference(fit, n_draws = 200, seed = 1, information = i)
    expect_equal(sort(qq_layer(p[[i]], "GeomRibbon")$ymax), sort(ref$upper))
  }
  expect_false(isTRUE(all.equal(qq_layer(p$expected, "GeomRibbon")$ymax,
                                qq_layer(p$observed, "GeomRibbon")$ymax)))
  expect_equal(qq_layer(p$expected, "GeomPoint"), qq_layer(p$observed, "GeomPoint"))
})

test_that("the normal-theory reference is for default standard errors only", {
  skip_on_cran()
  for (est in c("MLR", "MLM")) {
    fit <- .fit_hs_cont(estimator = est)
    expect_error(resid_qq(fit, reference = "normal"), "model with robust standard errors")
    expect_s3_class(resid_qq(fit, reference = "robust", n_draws = 20, seed = 1), "ggplot")
  }
  fit <- .fit_hs_cont(missing = "ml")
  expect_error(resid_qq(fit, reference = "normal"), "observed information matrix.*\"robust\"")
  expect_s3_class(resid_qq(fit, reference = "robust", n_draws = 20, seed = 1), "ggplot")
  expect_s3_class(resid_qq(.fit_hs_cont(), reference = "normal", n_draws = 20, seed = 1), "ggplot")
})

test_that("`seed` makes the band reproducible and leaves the session's RNG alone", {
  skip_on_cran()
  fit <- .fit_hs_cont()
  band <- function(seed) {
    qq_layer(resid_qq(fit, reference = "robust", n_draws = 200, seed = seed), "GeomRibbon")
  }
  withr::local_seed(5)
  before <- .Random.seed
  a <- band(1)
  expect_identical(band(1), a)
  expect_false(identical(band(2), a))
  expect_identical(.Random.seed, before)
  band(NULL)
  expect_false(identical(.Random.seed, before))
})

test_that("the functions with a reference have the same default number of draws", {
  for (f in list(resid_qq, resid_reference, hopper_plot, .resid_qq_reference, .hopper_reference)) {
    expect_identical(formals(f)$n_draws, 10000)
  }
})

test_that("invalid arguments are errors", {
  fit <- .fit_hs_cont()
  expect_error(resid_qq(1), "lavaan")
  expect_error(resid_qq(fit, reference = "other"), "should be one of")
  expect_error(resid_qq(fit, information = "other"), "should be one of")
  expect_error(resid_qq(fit, reference = "robust", level = 95), "`level` must be")
  expect_error(resid_qq(fit, reference = "robust", n_draws = 1.5), "`n_draws` must be")
  expect_error(resid_qq(fit, reference = "robust", n_draws = 10), "at least 19")
  expect_error(resid_qq(fit, reference = "robust", seed = "a"), "`seed` must be")
  expect_error(resid_qq(fit, reference = "normal", information = "observed"), "is not available")
})
