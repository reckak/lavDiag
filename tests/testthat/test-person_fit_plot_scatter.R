# Scatter plot of person_fit_plot(): one point per tested person, both axes are p-values on the scale
# of normal quantiles.

.pfs_cache <- new.env()
pfs_res <- function(nm) {
  if (is.null(.pfs_cache[[nm]])) {
    two <- "f1 =~ x1 + x2 + x3\n f2 =~ x4 + x5 + x6"
    .pfs_cache[[nm]] <- switch(
      nm,
      # Persons 3 and 4 have one answer to the items of the model and cannot be tested
      cont = {
        d <- .hs_cont()
        d[3:4, paste0("x", 2:6)] <- NA
        person_fit(lavaan::cfa(two, d, missing = "ml"))
      },
      mg   = person_fit(.fit_hs_cont(two, group = "school"), p_adjust = "holm")
    )
  }
  .pfs_cache[[nm]]
}
# The result with other p-values: `p` for the answers and `scores` for the factor scores of the first persons
pfs_with <- function(p, scores = NULL) {
  res   <- pfs_res("cont")[-(3:4), ]
  model <- attr(res, "lavdiag_person_fit_model")
  res$p_value[seq_along(p)] <- p
  model$extreme[[1]]$p[match(res$.rid[seq_along(scores)], model$rid[[1]])] <- scores
  attr(res, "lavdiag_person_fit_model") <- model
  res
}
pfs_labels <- function(p) p$data$.rid[!is.na(p$data$label)]
# Ticks of an axis, named by their labels, and what is drawn in the layer with the geom `geom`
pfs_ticks  <- function(p, axis) {
  at <- ggplot2::ggplot_build(p)$layout$panel_params[[1]][[axis]]
  stats::setNames(at$get_breaks(), at$get_labels())
}
pfs_layer  <- function(p, geom) {
  ggplot2::layer_data(p, which(vapply(p$layers, function(l) inherits(l$geom, geom), NA)))
}
# The label layers, one per field of the panel, and the labels that each of them shows
pfs_text   <- function(p) {
  layers <- unname(Filter(function(l) inherits(l$geom, "GeomTextRepel"), p$layers))
  shown  <- lapply(layers, function(l) l$data$label[nzchar(l$data$label)])
  list(layers = layers, shown = shown)
}
q <- function(p) stats::qnorm(p, lower.tail = FALSE)

test_that("points: positions, limits and triangles", {
  res <- pfs_res("cont")
  p   <- .person_fit_plot_scatter(res)
  d   <- p$data
  ext <- attr(res, "lavdiag_person_fit_model")$extreme[[1]]
  expect_identical(d$.rid, res$.rid[-(3:4)])
  expect_named(d, c(names(res), "scores_d2", "scores_df", "scores_p", "x", "y", "beyond", "label"))
  expect_equal(d$scores_p, ext$p[-(3:4)])
  expect_equal(d$scores_d2, ext$d2[-(3:4)])
  expect_identical(d$scores_df, ext$df[-(3:4)])
  expect_equal(d$y, q(pmin(res$p_value[-(3:4)], 0.999)))
  points <- pfs_layer(p, "GeomPoint")
  expect_equal(points$x, q(pmin(d$scores_p, 0.999)))
  expect_identical(unique(points$shape), 19)
  # Smaller and lighter points in a panel with more than 1500 of them
  look <- function(p) unique(unlist(pfs_layer(p, "GeomPoint")[c("size", "alpha")]))
  expect_identical(look(p), c(1.8, 0.6))
  local_mocked_bindings(.person_fit_scatter_points = utils::modifyList(.person_fit_scatter_points, list(many = 298L)))
  expect_identical(look(.person_fit_plot_scatter(res)), c(1.2, 0.35))
  expect_match(p$labels$caption, paste0(
    "^Each point is a person. Dashed lines: p = 0.05. By chance, about 5% of the persons are beyond each line.\n",
    "Above the line: the answers do not fit the model.\n"
  ))
  expect_no_match(p$labels$caption, "Triangle|correction")

  # The smallest p-value of 100,000 simulated persons is inside of the axis
  p <- .person_fit_plot_scatter(pfs_with(c(1 / 100001, 1e-6, 0.5, 1), c(0.5, 0.5, 1e-20, 0.01)))
  end <- q(1 / 100001)
  expect_equal(p$data$y[1:4], c(end, end, 0, q(0.999)))
  expect_equal(p$data$x[1:4], c(0, 0, end, q(0.01)))
  expect_identical(which(p$data$beyond), 2:3)
  expect_identical(pfs_layer(p, "GeomPoint")$shape[1:4], c(19, 17, 17, 19))
  expect_match(p$labels$caption, "\nTriangle: p < 0.00001, beyond the end of the axis.\n", fixed = TRUE)
  expect_equal(p$data$scores_p[3], 1e-20)
})

test_that("ticks are p-values, always with that of the lines", {
  skip_on_cran()
  res <- pfs_with(c(1e-6, 1), c(1e-6, 1))
  all <- c("0.99", "0.9", "0.5", "0.05", "0.01", "0.001", "0.0001", "0.00001")
  p   <- .person_fit_plot_scatter(res)
  for (axis in c("x", "y")) {
    expect_identical(names(pfs_ticks(p, axis)), all)
    expect_equal(unname(pfs_ticks(p, axis)), q(as.numeric(all)))
  }
  lines <- list(pfs_layer(p, "GeomHline"), pfs_layer(p, "GeomVline"))
  expect_equal(c(lines[[1]]$yintercept, lines[[2]]$xintercept), q(c(0.05, 0.05)))
  expect_identical(c(lines[[1]]$linetype, lines[[2]]$linetype), c("dashed", "dashed"))
  geoms <- vapply(p$layers, function(l) class(l$geom)[1], "", USE.NAMES = FALSE)
  expect_identical(unique(geoms), c("GeomHline", "GeomVline", "GeomPoint", "GeomTextRepel"))

  # 0.1 is added; 0.05 is 0.36 away from it, but only 0.2 from 0.035
  p <- .person_fit_plot_scatter(res, level = 0.9)
  expect_identical(names(pfs_ticks(p, "y")), append(all, "0.1", 3))
  expect_equal(pfs_layer(p, "GeomHline")$yintercept, q(0.1))
  expect_match(p$labels$caption, "Dashed lines: p = 0.1. By chance, about 10% of", fixed = TRUE)
  expect_identical(names(pfs_ticks(.person_fit_plot_scatter(res, level = 0.965), "y")), sub("0.05", "0.035", all))

  # Only ticks in the range of the data, which always contains the line
  few <- res[res$p_value > 0.2 & res$p_value < 0.85, ]
  p   <- .person_fit_plot_scatter(few)
  expect_identical(names(pfs_ticks(p, "y")), c("0.5", "0.05"))
  # A level beyond the end of the axis moves the end, so that no point is on the wrong side
  p <- .person_fit_plot_scatter(res, level = 1 - 1e-7)
  expect_identical(which(p$data$y >= pfs_layer(p, "GeomHline")$yintercept), integer())
})

test_that("labels: the smallest p-values, `n`, `persons`, persons who were not tested", {
  skip_on_cran()
  res  <- pfs_res("cont")
  best <- order(res$p_value)
  p    <- .person_fit_plot_scatter(res)
  expect_identical(pfs_labels(p), sort(best[1:10]))
  expect_identical(p$data$label[!is.na(p$data$label)], as.character(sort(best[1:10])))
  # All label layers together show every person once
  expect_identical(sort(as.integer(unlist(pfs_text(p)$shown))), sort(best[1:10]))
  expect_match(p$labels$caption, "\nNumbers: rows of the 10 persons with the smallest p-values of the answers.", fixed = TRUE)
  p <- .person_fit_plot_scatter(res, n = 1)
  expect_identical(pfs_labels(p), best[1])
  expect_match(p$labels$caption, "Number: row of the person with the smallest p-value of the answers.", fixed = TRUE)
  p <- .person_fit_plot_scatter(res, n = 1000)
  expect_length(pfs_labels(p), 299)
  expect_match(p$labels$caption, "Numbers: rows of all 299 persons.", fixed = TRUE)
  p <- .person_fit_plot_scatter(res, n = 0)
  expect_length(pfs_labels(p), 0)
  expect_length(pfs_text(p)$layers, 0)
  expect_no_match(p$labels$caption, "Number")
  # Of equal p-values, the larger distance
  tied <- pfs_with(rep(1e-9, 3))
  tied$d2[1:3] <- c(100, 300, 200)
  expect_identical(pfs_labels(.person_fit_plot_scatter(tied, n = 2)), tied$.rid[2:3])

  # A label stays in the field of its person; p = 0.05 is beyond the line
  four <- pfs_with(c(0.05, 0.001, 0.5, 0.5), c(0.05, 0.5, 0.001, 0.5))
  p    <- .person_fit_plot_scatter(four, persons = four$.rid[1:4])
  text <- pfs_text(p)
  text$layers <- text$layers[order(as.integer(unlist(text$shown)))]
  low  <- c(NA, q(0.05))
  high <- c(q(0.05), NA)
  expect_equal(lapply(text$layers, function(l) l$geom_params$xlim), list(high, low, high, low))
  expect_equal(lapply(text$layers, function(l) l$geom_params$ylim), list(high, high, low, low))
  expect_identical(unique(vapply(text$layers, function(l) nrow(l$data), 0L)), nrow(four))

  p <- .person_fit_plot_scatter(res, persons = c(20, 7))
  expect_identical(pfs_labels(p), c(7L, 20L))
  expect_identical(nrow(p$data), 299L)
  expect_match(p$labels$caption, "Numbers: rows of the 2 chosen persons.", fixed = TRUE)
  expect_warning(p <- .person_fit_plot_scatter(res, persons = c(4, 20, 3)), "could not be tested: 4, 3")
  expect_identical(pfs_labels(p), 20L)
  expect_match(p$labels$caption, "Number: row of the chosen person.", fixed = TRUE)
  expect_match(p$labels$caption, "Not shown: 2 persons who could not be tested.", fixed = TRUE)
  expect_warning(p <- .person_fit_plot_scatter(res, persons = 4), "tested: 4")
  expect_no_match(p$labels$caption, "Number")
})

test_that("rows of the result and groups: values belong to the right persons", {
  skip_on_cran()
  res  <- pfs_res("mg")
  full <- .person_fit_plot_scatter(res)$data
  ext  <- attr(res, "lavdiag_person_fit_model")
  expect_equal(full$scores_p[match(ext$rid[[2]], full$.rid)], ext$extreme[[2]]$p)
  some <- c(300, 7, 20, 250)
  for (x in list(res[some, ], dplyr::filter(res, .data$.rid %in% some))) {
    d <- .person_fit_plot_scatter(x)$data
    expect_identical(d$.rid, x$.rid)
    expect_equal(d$scores_p, full$scores_p[match(x$.rid, full$.rid)])
  }
  # Panels in the order of `.gid`, which is not that of the alphabet
  p <- .person_fit_plot_scatter(res[301:1, ])
  strips <- function(p) unlist(ggplot2::get_strip_labels(p)$facets, use.names = FALSE)
  expect_identical(strips(p), c("Pasteur", "Grant-White"))
  expect_identical(ggplot2::layer_data(p, 3)$PANEL, factor(res$.gid[301:1]))
  expect_match(p$labels$caption, "far from the mean of the group, which is no misfit.", fixed = TRUE)
  expect_identical(strips(.person_fit_plot_scatter(res[res$.gid == 2, ])), "Grant-White")
  one <- .person_fit_plot_scatter(pfs_res("cont"))
  expect_s3_class(one$facet, "FacetNull")
  expect_match(one$labels$caption, "far from the mean, which is no misfit.", fixed = TRUE)
})

test_that("errors", {
  res <- pfs_res("cont")
  expect_error(.person_fit_plot_scatter(1), "`x` must be the table")
  expect_error(.person_fit_plot_scatter(res[0, ]), "no rows")
  err <- expect_error(.person_fit_plot_scatter(res[3:4, ]), "nobody in `x` has a p-value")
  expect_no_match(conditionMessage(err), "`persons`")
  expect_error(.person_fit_plot_scatter(res, n = -1), "`n` must be .* 0 for no labels")
  expect_error(.person_fit_plot_scatter(res, persons = 1, n = 0), "either `persons` or `n`")
  expect_error(.person_fit_plot_scatter(res, persons = 999), "not found.*: 999")
  attr(res, "lavdiag_person_fit_model")$extreme <- NULL
  expect_error(.person_fit_plot_scatter(res), "Run person_fit\\(\\) again")
})

test_that("the plot is drawn silently, fits into 7 inches and leaves the random numbers alone", {
  skip_on_cran()
  withr::local_pdf(NULL, width = 7, height = 5)
  inches <- function(u) grid::convertWidth(u, "inches", valueOnly = TRUE)
  mg <- pfs_res("mg")
  attr(mg, "lavdiag_person_fit_model")$extreme[[1]]$p[1] <- 1e-9
  mg$p_value[2:3] <- NA
  set.seed(1)
  before <- .Random.seed
  plots  <- list(.person_fit_plot_scatter(pfs_res("cont"), n = 0), .person_fit_plot_scatter(mg, level = 0.9999))
  expect_identical(.Random.seed, before)
  for (p in plots) {
    expect_silent(ggplot2::ggplotGrob(p))
    g  <- ggplot2::ggplotGrob(p + ggplot2::theme_grey())     # the caption as one text
    at <- g$layout$name == "caption"
    right <- 7 - sum(inches(g$widths[-seq_len(g$layout$r[at])]))
    expect_lt(inches(grid::grobWidth(g$grobs[at][[1]]$children[[1]])), right)
  }
  # The caption with all lines, the first one with a long number
  lines <- strsplit(plots[[2]]$labels$caption, "\n")[[1]]
  expect_length(lines, 7)
  expect_match(lines[1], "p = 0.0001. By chance, about 0.01% of the persons", fixed = TRUE)
  expect_identical(lines[2], "All p-values are before the Holm correction.")
})
