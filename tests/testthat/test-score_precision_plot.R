# score_precision_plot(): positions of the curves and of the ticks on the right, limits, and what cannot be plotted.

.spp_cache <- new.env()
spp_res <- function(nm) {
  if (is.null(.spp_cache[[nm]])) {
    .spp_cache[[nm]] <- switch(
      nm,
      ord = score_precision(.fit_hs_ord("f =~ x1 + x2 + x3 + x4"), length.out = 31),
      mg  = score_precision(.fit_hs_cont("visual =~ x1 + x2 + x3\n speed =~ x7 + x8 + x9", group = "school"),
                            length.out = 5)
    )
  }
  .spp_cache[[nm]]
}

# Draws the plot without a file; ggplot2 warns and sends messages at this step, too
expect_draws <- function(p) {
  withr::local_pdf(NULL)
  expect_silent(ggplot2::ggplotGrob(p))
}
spp_y <- function(p) ggplot2::ggplot_build(p)$layout$panel_params[[1]]
# Standard errors at the ticks on the right, and their labels
spp_right <- function(p) {
  axis <- spp_y(p)$y.sec
  at   <- axis$get_breaks()
  list(at = at[!is.na(at)], label = axis$get_labels()[!is.na(at)])
}

test_that("curves are in SDs of the factor, or in units of the model", {
  res <- spp_res("mg")
  sd  <- attr(res, "lavdiag_score_precision_meta")$groups$sd
  d   <- score_precision_plot(res)$data
  expect_equal(d$y, res$se / rep(sd, each = 10))
  expect_equal(d$x, rep(seq(-3, 3, length.out = 5), 8))
  d <- score_precision_plot(res, unit = "model")$data
  expect_equal(d$y, res$se)
  expect_equal(d$x, res$eta)
})

test_that("`x` and arguments that cannot be used give clear errors", {
  res <- spp_res("mg")
  expect_error(score_precision_plot(mtcars), "must be the table that score_precision\\(\\) returns")
  expect_error(score_precision_plot(tibble::as_tibble(as.data.frame(res))), "must be the table")
  expect_error(score_precision_plot(dplyr::select(res, "eta", "se")), "must be the table")
  expect_error(score_precision_plot(res[0, ]), "no rows")
  expect_error(score_precision_plot(res[1, ]), "at least two values")
  expect_error(score_precision_plot(dplyr::bind_rows(res, res)), "different rows")
  # The groups differ in the variance of the factor
  expect_error(score_precision_plot(res, "reliability", unit = "model"), "same variance.*unit = \"sd\"")
})

test_that("ticks on the right are at the standard errors of the values in their labels", {
  skip_on_cran()
  res <- spp_res("ord")
  phi <- attr(res, "lavdiag_score_precision_meta")$groups$sd^2
  number <- function(x) as.numeric(gsub(",", "", x))
  check <- function(p, se) {
    right <- spp_right(p)
    size  <- diff(spp_y(p)$y.range)
    expect_gte(length(right$at), 4)
    # ggplot2 places the ticks of a second axis with a precision of 1/1000 of the axis
    expect_lt(max(abs(right$at - se(number(right$label)))), 0.002 * size)
    expect_gt(min(abs(diff(right$at))), 0.06 * size)
  }
  check(score_precision_plot(res, "reliability"), function(r) sqrt(1 / r - 1))
  check(score_precision_plot(res, "information"), function(i) 1 / sqrt(i))
  check(score_precision_plot(res, "reliability", "model"), function(r) sqrt(phi * (1 / r - 1)))
  check(score_precision_plot(res, "information", "model"), function(i) 1 / sqrt(i))
  # Other limits, set later
  zoom <- ggplot2::coord_cartesian(ylim = c(0.6, 0.7))
  check(score_precision_plot(res, "reliability") + zoom, function(r) sqrt(1 / r - 1))
  check(score_precision_plot(res, "information") + zoom, function(i) 1 / sqrt(i))
})

test_that("the y axis starts at 0 and ends at 1.5 SD at most, without removing rows", {
  skip_on_cran()
  res <- spp_res("ord")
  sd  <- attr(res, "lavdiag_score_precision_meta")$groups$sd
  p   <- score_precision_plot(res)
  expect_gt(max(p$data$y), 1.5)
  expect_equal(spp_y(p)$y.range, c(0, 1.5 * 1.05))
  expect_identical(nrow(ggplot2::layer_data(p)), nrow(res))
  expect_equal(spp_y(score_precision_plot(res, unit = "model"))$y.range, c(0, 1.5 * 1.05 * sd))
  # Lower curves use the whole panel
  res <- spp_res("mg")
  p   <- score_precision_plot(res)
  expect_equal(spp_y(p)$y.range, c(0, 1.05 * max(p$data$y)))
})

test_that("all combinations draw without warnings; text of the panels and of the caption", {
  skip_on_cran()
  res <- spp_res("mg")
  for (secondary in c("none", "reliability", "information")) {
    expect_draws(score_precision_plot(res, secondary))
    expect_draws(score_precision_plot(res[res$.gid == 1 & res$factor == "speed", ], secondary, "model"))
  }
  expect_draws(score_precision_plot(res, "information", "model", title = "Title"))
  # Curves that go to infinity
  expect_draws(score_precision_plot(
    score_precision(.fit_hs_ord("f =~ x1 + x2 + x3 + x4"), range = c(-100, 100)), "reliability"
  ))

  r2 <- .fnum(attr(res, "lavdiag_score_precision_total")$r2_factor)
  p  <- score_precision_plot(res)
  expect_identical(levels(p$data$panel)[1:2], paste0(
    "visual, ", c("Pasteur", "Grant-White"), "\nr\u00b2 = ", r2[c(1, 5)], " (factor), ", r2[c(2, 6)], " (sum)"
  ))
  expect_match(p$labels$caption, "parameters of the model as known")
  # In units of the model, the groups share the x axis if there is only one factor
  free <- function(p) p$facet$params$free$x
  expect_true(free(score_precision_plot(res, unit = "model")))
  expect_false(free(score_precision_plot(res[res$factor == "speed", ], unit = "model")))
  expect_false(free(p))
  # Rows chosen with dplyr: one factor, one group, one kind of score; then there is no legend
  p <- score_precision_plot(dplyr::filter(res, .data$factor == "speed", .data$.gid == 2, .data$score == "sum"))
  expect_draws(p)
  expect_identical(levels(p$data$panel), "speed, Grant-White")
  expect_match(p$labels$caption, paste0(r2[8], " for sum scores"), fixed = TRUE)
  legend <- function(p) {
    g <- ggplot2::ggplotGrob(p)
    !all(vapply(g$grobs[startsWith(g$layout$name, "guide-box")], inherits, NA, "zeroGrob"))
  }
  withr::local_pdf(NULL)
  expect_false(legend(p))
  expect_true(legend(score_precision_plot(res)))
})
