# Panel order of item_plot(): the item of each panel, in panel order
# (row-major for both facet_wrap() and facet_grid()).
.panel_items <- function(p) {
  lay <- ggplot2::ggplot_build(p)$layout$layout
  lay <- lay[order(lay$PANEL), , drop = FALSE]
  unique(as.character(lay$item))
}

test_that("item_plot orders the panels by the sort metric", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fit <- .fit_cont()
  res <- item_data(fit, plan = "sequential", progress = FALSE, verbose = FALSE)
  m <- res$metrics

  # auto: R2 descending, error metrics ascending
  expected <- list(
    r2   = m$item[order(m$r2, decreasing = TRUE)],
    rmse = m$item[order(m$rmse)],
    mae  = m$item[order(m$mae)]
  )
  expect_false(identical(expected$r2, sort(expected$r2)))  # differs from alphabetical
  # The metric labels must not change the order (they did: the panels came
  # out in alphabetical order whenever show_metrics = TRUE)
  for (s in names(expected)) {
    for (sm in c(TRUE, FALSE)) {
      p <- item_plot(res, latent = "F2", sort = s, show_metrics = sm)
      expect_identical(.panel_items(p), expected[[s]], info = paste(s, sm))
    }
  }
  p <- item_plot(res, latent = "F2", sort = "mae", sort_dir = "desc")
  expect_identical(.panel_items(p), rev(expected$mae))
  p <- item_plot(res, latent = "F2", sort = "r2", sort_dir = "asc")
  expect_identical(.panel_items(p), rev(expected$r2))
})

test_that("item_plot draws each metric label in the panel of its item", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fit <- .fit_cont()
  res <- item_data(fit, plan = "sequential", progress = FALSE, verbose = FALSE)
  m <- res$metrics

  p <- item_plot(res, latent = "F2", sort = "r2")
  b <- ggplot2::ggplot_build(p)
  k <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomText"), logical(1L)))
  expect_length(k, 1L)
  txt <- b$data[[k]]
  lay <- b$layout$layout
  txt_item <- as.character(lay$item[match(txt$PANEL, lay$PANEL)])
  expect_setequal(txt_item, m$item)
  for (i in seq_len(nrow(txt))) {
    j <- txt_item[i]
    expect_true(grepl(sprintf("%.3f", m$r2[m$item == j]), txt$label[i], fixed = TRUE), info = j)
    expect_true(grepl(sprintf("%.3f", m$rmse[m$item == j]), txt$label[i], fixed = TRUE), info = j)
  }
})

test_that("item_plot(sort = 'none') keeps the order of items", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fit <- .fit_cont()
  res <- item_data(fit, plan = "sequential", progress = FALSE, verbose = FALSE)

  p <- item_plot(res, latent = "F2")
  expect_identical(.panel_items(p), c("c1", "c2", "c3"))  # order in the model
  for (sm in c(TRUE, FALSE)) {
    p <- item_plot(res, latent = "F2", items = c("c3", "c1", "c2"), show_metrics = sm)
    expect_identical(.panel_items(p), c("c3", "c1", "c2"), info = paste("show_metrics =", sm))
  }
})

test_that("item_plot keeps items without metrics when sorting and puts them last", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fit <- .fit_cont()
  res <- item_data(fit, plan = "sequential", progress = FALSE, verbose = FALSE)
  res$metrics <- res$metrics[res$metrics$item != "c1", , drop = FALSE]
  m <- res$metrics

  p <- item_plot(res, latent = "F2", sort = "rmse")
  expect_identical(.panel_items(p), c(m$item[order(m$rmse)], "c1"))
})

test_that("item_plot sorts multi-group rows by the metric averaged over groups", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fit <- .fit_bin(n = 1000, groups = TRUE)
  res <- item_data(fit, plan = "sequential", progress = FALSE, verbose = FALSE)
  m <- res$metrics
  expect_equal(nrow(m), 12L)

  r2_mean  <- tapply(m$r2, m$item, mean)
  expected <- names(sort(r2_mean, decreasing = TRUE))
  expect_false(identical(expected, sort(expected)))  # the test would not tell otherwise

  for (sm in c(TRUE, FALSE)) {
    p   <- item_plot(res, latent = "F", sort = "r2", show_metrics = sm)
    lay <- ggplot2::ggplot_build(p)$layout$layout
    lay <- lay[order(lay$ROW, lay$COL), , drop = FALSE]
    expect_identical(unique(as.character(lay$item)), expected, info = paste("show_metrics =", sm))
    expect_identical(length(unique(lay$COL)), 2L)
  }
})
