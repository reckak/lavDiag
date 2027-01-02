# item_fit_plot(): the mean residuals of the bins of item_fit() with a band. The bins themselves are tested in
# test-item_fit.R and test-item_fit_q1.R. `cont` and `mg` are results with Q1 (q1_run() in helper-item_fit.R), `max` and
# `sum` those of the tests without a second fit.

.ifp_cache <- new.env()
ifp_res <- function(nm) {
  if (is.null(.ifp_cache[[nm]])) {
    run <- function(fit, ...) q1_run(fit, n_draws = 2, ...)
    .ifp_cache[[nm]] <- switch(
      nm,
      cont = run(.fit_hs_cont("visual =~ x1 + x2 + x3", meanstructure = TRUE), n_sim = 39),
      mg   = run(.fit_hs_cont("visual =~ x1 + x2 + x3", meanstructure = TRUE, group = "school"),
                 n_sim = 19, p_adjust = "none"),
      max  = item_fit(.fit_hs_cont(meanstructure = TRUE), test = "max", seed = 1),
      sum  = item_fit(.fit_hs_cont(meanstructure = TRUE, group = "school"), p_adjust = "none", seed = 1)
    )
  }
  .ifp_cache[[nm]]
}

# Draws the plot without a file; ggplot2 warns and sends messages at this step, too
expect_draws <- function(p) {
  withr::local_pdf(NULL)
  expect_silent(ggplot2::ggplotGrob(p))
}

panels <- function(p) levels(p$data$panel)

# A p-value with three decimals. round() first: p-values of "sum" and "max" are often ties such as 5 / 2000 = 0.0025, which
# sprintf() alone rounds differently on Linux and Windows
p3 <- function(p) sprintf("%.3f", round(p, 3))

test_that("with \"max\", a point is outside the band if and only if the p-value is at most 1 - level", {
  skip_on_cran()
  res  <- ifp_res("max")
  bins <- attr(res, "lavdiag_item_fit_bins")
  for (level in c(0.95, 0.5)) {
    p <- item_fit_plot(res, level = level)
    outside <- tapply(p$data$outside, factor(p$data$item, res$item), any)
    expect_identical(as.vector(outside), res$p_value <= 1 - level)
    expect_setequal(outside, c(TRUE, FALSE))
  }
  expect_draws(p)
  # Value number 100 of 1999 from the top: 1 + 99 larger values of 2000 are 0.05
  d <- item_fit_plot(res, items = "x5")$data
  b <- bins$observed[bins$observed$item == "x5", ]
  expect_equal(d$resid, b$resid)
  expect_equal(d$expected, b$expected)
  expect_equal(d$upper, sort(bins$largest[, "1:x5"], decreasing = TRUE)[100] * b$se)
  expect_equal(d$lower, -d$upper)
  # The statistic is the largest standardized point
  expect_equal(max(abs(b$resid / b$se)), res$statistic[res$item == "x5"])

  d <- item_fit_plot(res, items = "x5", band = "pointwise", level = 0.9)$data
  expect_equal(d$upper, stats::qnorm(0.95) * b$se)
  expect_error(item_fit_plot(res, level = 0.9999), "too high.* 1999 simulated values; the highest is 0\\.9995")
})

test_that("bins with hardly any case do not stretch the y axis", {
  skip_on_cran()
  # An exponential latent variable and a reliable scale: no case near the lowest bin
  d <- withr::with_seed(5, {
    x <- stats::rexp(500) - 1
    as.data.frame(outer(x, rep(0.7, 15)) + matrix(stats::rnorm(7500, sd = 0.7), 500))
  })
  fit <- lavaan::cfa(paste("f =~", paste(names(d), collapse = " + ")), d, meanstructure = TRUE)
  res <- suppressWarnings(item_fit(fit, test = "max", seed = 1))
  b   <- attr(res, "lavdiag_item_fit_bins")$observed
  expect_lt(min(b$n), 2)                                       # the model expects 25
  expect_lt(max(b$se) / stats::median(b$se), 10)
  expect_equal(as.vector(tapply(abs(b$resid / b$se), factor(b$item, res$item), max)), res$statistic)
})

test_that("panels and caption name the test that the p-value belongs to", {
  skip_on_cran()
  res <- ifp_res("max")
  p   <- item_fit_plot(res, items = "x1")
  expect_identical(panels(p), sprintf("x1\nmax: p = %s, corrected %s", p3(res$p_value[1]), p3(res$p_adjusted[1])))
  expect_match(p$labels$caption, "test \"max\", at most 0.05 if and only if a point is outside the band\ncorrected")
  expect_match(item_fit_plot(res, band = "pointwise")$labels$caption, "belongs to the simultaneous band")

  res <- ifp_res("sum")
  p   <- item_fit_plot(res, items = c("x3", "x1"))
  expect_draws(p)
  expect_identical(panels(p), sprintf("%s, %s\nsum: p = %s", rep(c("x3", "x1"), each = 2),
                                      c("Pasteur", "Grant-White"), p3(res$p_value[c(3, 12, 1, 10)])))
  expect_match(p$labels$caption, "test \"sum\", which can disagree with the band$")
})

test_that("points, band and filled points equal the values by hand", {
  res  <- ifp_res("cont")
  bins <- attr(res, "lavdiag_item_fit_bins")
  check <- function(p, limits) {
    expect_draws(p)
    b      <- ggplot2::ggplot_build(p)
    ribbon <- b$data[[1]]
    points <- b$data[[4]]
    for (k in 1:3) {
      o   <- bins$observed[bins$observed$item == res$item[k], ]
      y   <- as.vector(tapply(o$resid, o$bin, mean))
      lim <- limits(y, bins$simulated[, , k])
      pt  <- points[points$PANEL == k, ]
      rb  <- ribbon[ribbon$PANEL == k, ]
      expect_equal(pt$x, as.vector(tapply(o$expected, o$bin, mean)))
      expect_equal(pt$y, y)
      expect_equal(rb$x, pt$x)
      expect_equal(rbind(rb$ymin, rb$ymax), lim)
      expect_identical(pt$shape, ifelse(y < lim[1, ] | y > lim[2, ], 19, 21))
    }
    expect_setequal(points$shape, c(19, 21))
  }
  # At the level 0.8, the limits are the values number 4 and 36 of 39
  check(item_fit_plot(res, band = "pointwise", level = 0.8),
        function(y, sim) unname(apply(sim, 2, sort)[c(4, 36), ]))
  check(item_fit_plot(res, level = 0.8), function(y, sim) {
    env <- .global_envelope(y, sim, 0.8, "two.sided")
    rbind(env$lower, env$upper)
  })
})

test_that("arguments that cannot be used give clear errors", {
  res <- ifp_res("cont")
  expect_error(item_fit_plot(1), "`x` must be the table that item_fit\\(\\) returns")
  expect_error(item_fit_plot(as.data.frame(as.list(res))), "`x` must be the table")   # no attributes
  expect_error(item_fit_plot(res["item"]), "`x` must be the table")
  expect_error(item_fit_plot(res[0, ]), "no rows")
  expect_error(item_fit_plot(res[c(1, 1), ]), "different rows")
  expect_error(item_fit_plot(res, items = c("x1", "x7", "a")), "not found in `x`: x7, a")
  expect_error(item_fit_plot(res, items = 1), "`items`")
  expect_error(item_fit_plot(res, band = "none"), "arg")
  expect_error(item_fit_plot(res, level = 95), "`level`")
  for (x in list(NA, "free", c(TRUE, FALSE))) {
    expect_error(item_fit_plot(res, common_x = x), "`common_x` must be TRUE or FALSE")
  }

  # The smallest numbers of simulated datasets, also where 1 - level has a rounding error
  expect_error(item_fit_plot(res, level = 0.99), "39 simulated datasets.*`n_sim` of at least 99 ")
  for (level in c(0.8, 0.9, 0.95, 0.99)) {
    n <- round(1 / (1 - level))
    expect_no_error(.item_fit_plot_check_n_sim(n - 1, "simultaneous", level))
    expect_error(.item_fit_plot_check_n_sim(n - 2, "simultaneous", level), paste("at least", n - 1))
    expect_no_error(.item_fit_plot_check_n_sim(2 * n - 1, "pointwise", level))
    expect_error(.item_fit_plot_check_n_sim(2 * n - 2, "pointwise", level), paste("at least", 2 * n - 1))
  }
})

test_that("panels are the rows of x, also of a filtered x", {
  skip_on_cran()
  res <- ifp_res("cont")
  p   <- item_fit_plot(res, title = "Items")
  strip <- function(x) sprintf("%s\np = %.3f, corrected %.3f", x$item, x$p_value, x$p_adjusted)
  expect_identical(panels(p), strip(res))
  expect_identical(p$labels$title, "Items")
  expect_match(p$labels$caption, "simultaneous 95% band of each panel, from 39 simulated.*Holm")
  expect_identical(panels(item_fit_plot(res, items = c("x3", "x1"))), strip(res[c(3, 1), ]))
  # Ranges of the axes: x is common on request only, y always
  ranges <- function(p, axis) {
    unique(lapply(ggplot2::ggplot_build(p)$layout$panel_params, `[[`, paste0(axis, ".range")))
  }
  common <- item_fit_plot(res, common_x = TRUE)
  expect_length(ranges(p, "x"), 3L)
  expect_length(ranges(common, "x"), 1L)
  expect_length(ranges(p, "y"), 1L)
  expect_length(ranges(common, "y"), 1L)

  # Rows are matched by group and item, not by position
  one <- p$data[p$data$item == "x3", -1]
  for (x in list(res[res$item == "x3", ], dplyr::filter(res, .data$item == "x3"))) {
    p1 <- item_fit_plot(x)
    expect_identical(panels(p1), strip(res[3, ]))
    expect_identical(p1$data[-1], one)
  }
  expect_identical(panels(item_fit_plot(res[3:1, ])), strip(res[3:1, ]))
})

test_that("p is italic above the panels and in the caption", {
  skip_on_cran()
  withr::local_pdf(NULL)
  italic <- function(g) {
    if (inherits(g, "lavdiag_text_parts")) g <- grid::makeContent(g)
    if (inherits(g, "text")) return(if (isTRUE(g$gp$font[[1]] == 3L)) as.character(g$label))
    unlist(lapply(if (inherits(g, "gtable")) g$grobs else g$children, italic), use.names = FALSE)
  }
  g     <- ggplot2::ggplotGrob(item_fit_plot(ifp_res("cont")))
  below <- g$layout$name == "caption"
  expect_identical(unlist(lapply(g$grobs[!below], italic)), rep("p", 3))
  # "p = p-value of the test"
  expect_identical(unlist(lapply(g$grobs[below], italic)), c("p", "p"))
})

test_that("groups of an item stand side by side", {
  skip_on_cran()
  res <- ifp_res("mg")
  p   <- item_fit_plot(res)
  expect_draws(p)
  expect_identical(
    panels(p),
    sprintf("%s, %s\np = %.3f", rep(c("x1", "x2", "x3"), each = 2), c("Pasteur", "Grant-White"),
            res$p_value[c(1, 4, 2, 5, 3, 6)])
  )
  expect_identical(max(ggplot2::ggplot_build(p)$layout$layout$COL), 2L)
  expect_no_match(p$labels$caption, "corrected")
  # The items of the second group have their own residuals
  o <- attr(res, "lavdiag_item_fit_bins")$observed
  o <- o[o$.gid == 2 & o$item == "x3", ]
  p <- item_fit_plot(res[res$.gid == 2, ], items = "x3")
  expect_equal(p$data$resid, as.vector(tapply(o$resid, o$bin, mean)))
  expect_match(panels(p), "x3, Grant-White")
})

test_that("bins without a band, a single bin and an undefined Q1", {
  skip_on_cran()
  res  <- ifp_res("cont")
  bins <- attr(res, "lavdiag_item_fit_bins")
  # x1: no band at bin 4; x2: bin 1 not observed, a band at bin 2 only; x3: a single bin
  bins$simulated[1, 4, "1:x1"]    <- NA
  bins$simulated[3, 3:10, "1:x2"] <- NA
  bins$observed <- bins$observed[!(bins$observed$item == "x2" & bins$observed$bin == 1) &
                                   !(bins$observed$item == "x3" & bins$observed$bin != 2), ]
  x <- res
  x[3, c("statistic", "p_value", "p_adjusted")] <- NA
  attr(x, "lavdiag_item_fit_bins") <- bins
  for (band in c("simultaneous", "pointwise")) {
    p <- item_fit_plot(x, band = band)
    expect_draws(p)
    d <- p$data
    expect_identical(d$bin, c(1:10, 2:10, 2L))
    expect_identical(which(!is.na(d$lower)), c(1:3, 5:10, 11L, 20L))
    expect_false(any(d$outside[is.na(d$lower)]))
    # Ribbons left and right of bin 4, bars at the bins without neighbours
    expect_identical(nrow(ggplot2::layer_data(p, 1)), 9L)
    expect_identical(nrow(ggplot2::layer_data(p, 2)), 2L)
  }
  expect_identical(panels(p)[3], "x3\nQ1 not defined, no p-value")
  # The envelope is that of the other bins
  y   <- item_fit_plot(res)$data$resid[c(1:3, 5:10)]
  env <- .global_envelope(y, bins$simulated[, -4, "1:x1"], 0.95, "two.sided")
  d   <- item_fit_plot(x, items = "x1")$data
  expect_identical(d$upper[-4], env$upper)

  # More bins than cases: some numbers of bins do not occur
  few <- q1_run(.fit_hs_cont("visual =~ x1 + x2 + x3", meanstructure = TRUE), n_bins = 320, n_sim = 19,
                n_draws = 1)
  p <- item_fit_plot(few)
  expect_draws(p)
  expect_identical(nrow(p$data), 301L * 3L)
  expect_false(anyNA(p$data$lower))
})
