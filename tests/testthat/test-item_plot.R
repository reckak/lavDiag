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
  expect_identical(.panel_items(p), c("c3", "c2", "c1"))  # order in the model
  for (sm in c(TRUE, FALSE)) {
    p <- item_plot(res, latent = "F2", items = c("c3", "c1", "c2"), show_metrics = sm)
    expect_identical(.panel_items(p), c("c3", "c1", "c2"), info = paste("show_metrics =", sm))
  }
})

test_that("item_plot reads the metadata from the attribute and from older results", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fit  <- .fit_cont()
  res  <- item_data(fit, plan = "sequential", progress = FALSE, verbose = FALSE)
  meta <- attr(res, "lavdiag_item_meta", exact = TRUE)
  p    <- item_plot(res, latent = "F2", sort = "r2")

  # Structure of results from lavDiag <= 0.1.0: plain list with element `meta`
  old <- unclass(res)
  attr(old, "lavdiag_item_meta") <- NULL
  old$meta <- meta
  p_old <- item_plot(old, latent = "F2", sort = "r2")
  expect_identical(.panel_items(p_old), .panel_items(p))

  attr(res, "lavdiag_item_meta") <- NULL
  expect_error(item_plot(res, latent = "F2"), "Missing metadata")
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
  expect_warning(res <- item_data(fit, plan = "sequential", progress = FALSE, verbose = FALSE),
                        "re-scored with EBM")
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

test_that("item_plot orders the group columns as the groups in lavaan", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  # Group 1 in lavaan (first in the data) is "zeta": alphabetical order differs
  d <- .make_bin_data(n = 1000, groups = TRUE)
  d$group <- ifelse(d$group == 1, "zeta", "alpha")
  fit <- lavaan::cfa(.model_bin, data = d, ordered = paste0("b", 1:6),
                     group = "group", meanstructure = TRUE)
  expect_identical(lavaan::lavInspect(fit, "group.label"), c("zeta", "alpha"))
  expect_warning(res <- item_data(fit, plan = "sequential", progress = FALSE, verbose = FALSE),
                        "re-scored with EBM")
  m   <- res$metrics
  n_g <- table(res$original_data$.group)

  for (sm in c(TRUE, FALSE)) {
    p   <- item_plot(res, latent = "F", show_metrics = sm)
    b   <- ggplot2::ggplot_build(p)
    lay <- b$layout$layout
    lay <- lay[order(lay$COL, lay$ROW), , drop = FALSE]
    expect_identical(unique(as.character(lay$.group)), c("zeta", "alpha"),
                     info = paste("show_metrics =", sm))
    expect_identical(unique(as.character(lay$item)), paste0("b", 1:6))

    # Every panel shows the points of its own group
    k   <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomPoint"), logical(1L)))
    pts <- b$data[[k]]
    grp <- as.character(lay$.group[match(pts$PANEL, lay$PANEL)])
    expect_equal(as.vector(table(grp)[c("zeta", "alpha")]),
                 6 * as.vector(n_g[c("zeta", "alpha")]))

    # ... and the metric labels of its own item and group
    if (sm) {
      k   <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomText"), logical(1L)))
      txt <- b$data[[k]]
      i   <- match(txt$PANEL, lay$PANEL)
      expect_equal(nrow(txt), 12L)
      for (r in seq_len(nrow(txt))) {
        r2 <- m$r2[m$item == lay$item[i[r]] & m$.group == lay$.group[i[r]]]
        expect_true(grepl(sprintf("%.3f", r2), txt$label[r], fixed = TRUE))
      }
    }
  }
})

# Plausible values: original_data holds every case once per draw; the points
# show the first draw present, the curves are pooled over the draws.
test_that("item_plot shows the points of one draw of plausible values", {
  skip_on_cran() # mgcv + GAMs can be slower on CRAN
  fit <- .fit_cont()
  res <- item_data(fit, scores = "pv", n_draws = 3, seed = 2, plan = "sequential",
                   progress = FALSE, verbose = FALSE)
  od  <- res$original_data
  n   <- sum(od$.draw == 1L)
  points_of <- function(p) {
    b <- ggplot2::ggplot_build(p)
    k <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomPoint"), logical(1L)))
    lay <- b$layout$layout
    pts <- b$data[[k]]
    split(pts$x, as.character(lay$item[match(pts$PANEL, lay$PANEL)]))
  }
  pts <- points_of(item_plot(res, latent = "F2"))
  expect_setequal(names(pts), c("c3", "c2", "c1"))
  for (j in names(pts)) expect_equal(sort(pts[[j]]), sort(od$F2[od$.draw == 1L]), info = j)
  expect_true(all(lengths(pts) == n))

  # A result filtered to other draws shows the first of those
  sub <- res
  sub$original_data <- od[od$.draw %in% c(2L, 3L), ]
  pts <- points_of(item_plot(sub, latent = "F2"))
  for (j in names(pts)) expect_equal(sort(pts[[j]]), sort(od$F2[od$.draw == 2L]), info = j)
  sub$original_data <- od[od$.draw == 3L, ]
  pts <- points_of(item_plot(sub, latent = "F2"))
  for (j in names(pts)) expect_equal(sort(pts[[j]]), sort(od$F2[od$.draw == 3L]), info = j)
})
