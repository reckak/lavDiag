# person_fit_plot(type = "scatter"): one point per tested person, both axes are p-values on the scale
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
pfs_plot   <- function(...) person_fit_plot(..., type = "scatter")
pfs_labels <- function(p) p$data$.rid[!is.na(p$data$label)]
pfs_marked <- function(p) p$data$.rid[p$data$marked]
# Ticks of an axis, named by their labels, and what is drawn in the first layer with the geom `geom`
pfs_ticks  <- function(p, axis) {
  at <- ggplot2::ggplot_build(p)$layout$panel_params[[1]][[axis]]
  stats::setNames(at$get_breaks(), at$get_labels())
}
pfs_layer  <- function(p, geom) {
  ggplot2::layer_data(p, which(vapply(p$layers, function(l) inherits(l$geom, geom), NA))[1])
}
# The red points: the layer above the others
pfs_red    <- function(p) ggplot2::layer_data(p, 4)
# The label layers, one per field of the panel, and the labels that each of them shows
pfs_text   <- function(p) {
  layers <- unname(Filter(function(l) inherits(l$geom, "GeomTextRepel"), p$layers))
  shown  <- lapply(layers, function(l) l$data$label[nzchar(l$data$label)])
  list(layers = layers, shown = shown)
}
# The line of the caption about the red points
pfs_line   <- function(p) grep("Red|Number", strsplit(p$labels$caption, "\n")[[1]], value = TRUE)
q <- function(p) stats::qnorm(p, lower.tail = FALSE)

# Texts of a plot, with font and angle, in the order of the layout: title of the x axis, of the y axis, caption
pfs_texts <- function(p) {
  walk <- function(g) {
    if (inherits(g, "lavdiag_text_parts")) g <- grid::makeContent(g)
    if (inherits(g, "text")) {
      return(data.frame(text = as.character(g$label), italic = isTRUE(g$gp$font[[1]] %in% 3:4), rot = g$rot))
    }
    do.call(rbind, lapply(if (inherits(g, "gtable")) g$grobs else g$children, walk))
  }
  walk(ggplot2::ggplotGrob(p))
}

test_that("points: positions, limits and triangles", {
  res <- pfs_res("cont")
  p   <- pfs_plot(res)
  d   <- p$data
  ext <- attr(res, "lavdiag_person_fit_model")$extreme[[1]]
  expect_identical(d$.rid, res$.rid[-(3:4)])
  expect_named(d, c(names(res), "scores_d2", "scores_df", "scores_p", "x", "y", "beyond", "marked", "label"))
  expect_equal(d$scores_p, ext$p[-(3:4)])
  expect_equal(d$scores_d2, ext$d2[-(3:4)])
  expect_identical(d$scores_df, ext$df[-(3:4)])
  expect_equal(d$y, q(pmin(res$p_value[-(3:4)], 0.999)))
  # The persons with the smallest p-values are red and on top of the others
  points <- pfs_layer(p, "GeomPoint")
  expect_equal(points$x, q(pmin(d$scores_p, 0.999))[!d$marked])
  expect_identical(unique(points$shape), 19)
  red <- pfs_red(p)
  expect_equal(red[c("x", "y")], as.data.frame(d[d$marked, c("x", "y")]), ignore_attr = TRUE)
  expect_identical(unique(red[c("shape", "fill", "size", "alpha")]),
                   data.frame(shape = 21, fill = "#E41A1C", size = 3.2, alpha = NA))
  # Smaller and lighter points in a panel with more than 1500 of them
  look <- function(p) unique(unlist(pfs_layer(p, "GeomPoint")[c("size", "alpha")]))
  expect_identical(look(p), c(1.8, 0.6))
  local_mocked_bindings(.person_fit_scatter_points = utils::modifyList(.person_fit_scatter_points, list(many = 298L)))
  expect_identical(look(pfs_plot(res)), c(1.2, 0.35))
  expect_identical(unique(pfs_red(pfs_plot(res))$size), 2.4)
  expect_match(p$labels$caption, paste0(
    "^Each point is a person. Dashed lines: p = 0.05. By chance, about 5% of the persons are beyond each line.\n",
    "Above the line: the answers do not fit the model.\n"
  ))
  expect_no_match(p$labels$caption, "Triangle|correction")

  # The smallest p-value of 100,000 simulated persons is inside of the axis
  four <- pfs_with(c(1 / 100001, 1e-6, 0.5, 1), c(0.5, 0.5, 1e-20, 0.01))
  p    <- pfs_plot(four, n = 0)
  end <- q(1 / 100001)
  expect_equal(p$data$y[1:4], c(end, end, 0, q(0.999)))
  expect_equal(p$data$x[1:4], c(0, 0, end, q(0.01)))
  expect_identical(which(p$data$beyond), 2:3)
  expect_identical(pfs_layer(p, "GeomPoint")$shape[1:4], c(19, 17, 17, 19))
  red <- pfs_red(pfs_plot(four, persons = four$.rid[c(3, 1)]))
  expect_identical(red$shape, c(21, 24))
  expect_equal(red$x, c(0, end))
  expect_match(p$labels$caption, "\nTriangle: p < 0.00001, beyond the end of the axis.", fixed = TRUE)
  expect_equal(p$data$scores_p[3], 1e-20)
})

test_that("ticks are p-values, always with that of the lines", {
  skip_on_cran()
  res <- pfs_with(c(1e-6, 1), c(1e-6, 1))
  all <- c("0.99", "0.9", "0.5", "0.05", "0.01", "0.001", "0.0001", "0.00001")
  p   <- pfs_plot(res)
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
  p <- pfs_plot(res, level = 0.9)
  expect_identical(names(pfs_ticks(p, "y")), append(all, "0.1", 3))
  expect_equal(pfs_layer(p, "GeomHline")$yintercept, q(0.1))
  expect_match(p$labels$caption, "Dashed lines: p = 0.1. By chance, about 10% of", fixed = TRUE)
  expect_identical(names(pfs_ticks(pfs_plot(res, level = 0.965), "y")), sub("0.05", "0.035", all))

  # Only ticks in the range of the data, which always contains the line
  few <- res[res$p_value > 0.2 & res$p_value < 0.85, ]
  p   <- pfs_plot(few)
  expect_identical(names(pfs_ticks(p, "y")), c("0.5", "0.05"))
  # A level beyond the end of the axis moves the end, so that no point is on the wrong side
  p <- pfs_plot(res, level = 1 - 1e-7)
  expect_identical(which(p$data$y >= pfs_layer(p, "GeomHline")$yintercept), integer())
})

test_that("red points and numbers: the smallest p-values, `n`, `persons`, `show_rid`, persons who were not tested", {
  skip_on_cran()
  res  <- pfs_res("cont")
  best <- order(res$p_value)
  p    <- pfs_plot(res)
  expect_identical(pfs_marked(p), sort(best[1:10]))
  expect_identical(pfs_labels(p), sort(best[1:10]))
  expect_identical(p$data$label[!is.na(p$data$label)], as.character(sort(best[1:10])))
  # All label layers together show every person once
  expect_identical(sort(as.integer(unlist(pfs_text(p)$shown))), sort(best[1:10]))
  expect_identical(pfs_line(p), paste("Red: the 10 persons with the smallest p-values of the answers.",
                                      "Numbers: their rows in the data."))
  p <- pfs_plot(res, show_rid = FALSE)
  expect_identical(pfs_marked(p), sort(best[1:10]))
  expect_identical(p$data$label, rep(NA_character_, 299))
  expect_length(pfs_text(p)$layers, 0)
  expect_identical(pfs_line(p), "Red: the 10 persons with the smallest p-values of the answers.")
  p <- pfs_plot(res, n = 1)
  expect_identical(pfs_marked(p), best[1])
  expect_identical(pfs_labels(p), best[1])
  expect_identical(pfs_line(p), paste("Red: the person with the smallest p-value of the answers.",
                                      "Number: the row in the data."))
  p <- pfs_plot(res, n = 1000)
  expect_length(pfs_labels(p), 299)
  expect_identical(nrow(pfs_red(p)), 299L)
  expect_identical(pfs_line(p), "Red: all 299 persons. Numbers: their rows in the data.")
  expect_identical(pfs_line(pfs_plot(res[1, ], show_rid = FALSE)), "Red: the person.")
  p <- pfs_plot(res, n = 0)
  expect_length(pfs_marked(p), 0)
  expect_length(pfs_labels(p), 0)
  # Lines and the points of everybody
  expect_length(p$layers, 3)
  expect_identical(pfs_line(p), character())
  # Of equal p-values, the larger distance
  tied <- pfs_with(rep(1e-9, 3))
  tied$d2[1:3] <- c(100, 300, 200)
  expect_identical(pfs_labels(pfs_plot(tied, n = 2)), tied$.rid[2:3])

  # A label stays in the field of its person; p = 0.05 is beyond the line
  four <- pfs_with(c(0.05, 0.001, 0.5, 0.5), c(0.05, 0.5, 0.001, 0.5))
  p    <- pfs_plot(four, persons = four$.rid[1:4])
  text <- pfs_text(p)
  text$layers <- text$layers[order(as.integer(unlist(text$shown)))]
  low  <- c(NA, q(0.05))
  high <- c(q(0.05), NA)
  expect_equal(lapply(text$layers, function(l) l$geom_params$xlim), list(high, low, high, low))
  expect_equal(lapply(text$layers, function(l) l$geom_params$ylim), list(high, high, low, low))
  # Every layer has the persons of its field, the bottom left one, if it is crowded, only the one with a number
  field <- table(factor(p$data$x >= q(0.05), c(TRUE, FALSE)), factor(p$data$y >= q(0.05), c(TRUE, FALSE)))
  sizes <- function(text) vapply(text$layers, function(l) nrow(l$data), 0L)
  expect_identical(sizes(text), as.vector(field))
  local({
    local_mocked_bindings(.person_fit_scatter_points = utils::modifyList(.person_fit_scatter_points,
                                                                         list(crowded = max(field) - 1L)))
    crowded <- pfs_text(pfs_plot(four, persons = four$.rid[1:4]))
    expect_setequal(sizes(crowded), c(field[field < max(field)], 1L))
    expect_setequal(unlist(crowded$shown), as.character(four$.rid[1:4]))
  })

  p <- pfs_plot(res, persons = c(20, 7))
  expect_identical(pfs_marked(p), c(7L, 20L))
  expect_identical(pfs_labels(p), c(7L, 20L))
  expect_identical(nrow(p$data), 299L)
  expect_identical(pfs_line(p), "Red: the 2 chosen persons. Numbers: their rows in the data.")
  expect_warning(p <- pfs_plot(res, persons = c(4, 20, 3)), "could not be tested: 4, 3")
  expect_identical(pfs_marked(p), 20L)
  expect_identical(pfs_labels(p), 20L)
  expect_identical(pfs_line(p), "Red: the chosen person. Number: the row in the data.")
  expect_match(p$labels$caption, "Not shown: 2 persons who could not be tested.", fixed = TRUE)
  expect_warning(p <- pfs_plot(res, persons = 4), "tested: 4")
  expect_length(pfs_marked(p), 0)
  expect_identical(pfs_line(p), character())
})

test_that("rows of the result and groups: values belong to the right persons", {
  skip_on_cran()
  res  <- pfs_res("mg")
  full <- pfs_plot(res)$data
  ext  <- attr(res, "lavdiag_person_fit_model")
  expect_equal(full$scores_p[match(ext$rid[[2]], full$.rid)], ext$extreme[[2]]$p)
  some <- c(300, 7, 20, 250)
  for (x in list(res[some, ], dplyr::filter(res, .data$.rid %in% some))) {
    d <- pfs_plot(x)$data
    expect_identical(d$.rid, x$.rid)
    expect_equal(d$scores_p, full$scores_p[match(x$.rid, full$.rid)])
  }
  # Panels in the order of `.gid`, which is not that of the alphabet
  p <- pfs_plot(res[301:1, ], n = 0)
  strips <- function(p) unlist(ggplot2::get_strip_labels(p)$facets, use.names = FALSE)
  expect_identical(strips(p), c("Pasteur", "Grant-White"))
  expect_identical(ggplot2::layer_data(p, 3)$PANEL, factor(res$.gid[301:1]))
  expect_match(p$labels$caption, "far from the mean of the group, which is no misfit.", fixed = TRUE)
  expect_identical(strips(pfs_plot(res[res$.gid == 2, ])), "Grant-White")
  one <- pfs_plot(pfs_res("cont"))
  expect_s3_class(one$facet, "FacetNull")
  expect_match(one$labels$caption, "far from the mean, which is no misfit.", fixed = TRUE)
})

test_that("errors", {
  res <- pfs_res("cont")
  expect_error(pfs_plot(1), "`x` must be the table")
  expect_error(pfs_plot(res[0, ]), "no rows")
  err <- expect_error(pfs_plot(res[3:4, ]), "nobody in `x` has a p-value")
  expect_no_match(conditionMessage(err), "`persons`")
  expect_error(pfs_plot(res, n = -1), "`n` must be .* at least 0")
  expect_error(pfs_plot(res, persons = 1, n = 0), "either `persons` or `n`")
  expect_error(pfs_plot(res, persons = 999), "not found.*: 999")
  expect_error(pfs_plot(res, show_rid = 1), "`show_rid` must be TRUE or FALSE")
  # Not an error from the default of `show_rid`
  expect_error(pfs_plot(res, interactive = "yes"), "`interactive` must be TRUE or FALSE")
  attr(res, "lavdiag_person_fit_model")$extreme <- NULL
  expect_error(pfs_plot(res), "Run person_fit\\(\\) again")
  # Arguments of the other types
  expect_warning(pfs_plot(pfs_res("cont"), items = "x1", range = "central", probability = "color",
                          show_observed = TRUE, show_expected = TRUE, bold_observed = TRUE, level = 0.9),
                 paste0("`items`, `range`, `probability`, `show_observed`, `show_expected`, `bold_observed` are ",
                        "not used for `type = \"scatter\"`"))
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
  plots  <- list(pfs_plot(pfs_res("cont"), n = 0), pfs_plot(mg, level = 0.9999), pfs_plot(mg, n = 250))
  expect_identical(.Random.seed, before)
  for (p in plots) {
    expect_silent(ggplot2::ggplotGrob(p))
    g  <- ggplot2::ggplotGrob(p + ggplot2::theme_grey())     # the caption as one text
    at <- g$layout$name == "caption"
    right <- 7 - sum(inches(g$widths[-seq_len(g$layout$r[at])]))
    expect_lt(inches(grid::grobWidth(g$grobs[at][[1]]$children[[1]])), right)
  }
  # The p of both axis titles is italic, that of the y axis with its angle, and every one of the caption. The
  # title is an ordinary text
  p    <- pfs_plot(pfs_res("cont"), title = "p = 1")
  expect_identical(p$labels$title, "p = 1")
  text <- pfs_texts(p)
  expect_identical(text$text[text$italic], c("p", "p", "p", "p"))
  expect_identical(text$rot[text$italic], c(0, 90, 0, 0))
  expect_identical(text$text[text$rot == 90], c("Unusual answers (", "p", "-value)"))

  # The caption with all lines, the first one with a long number
  lines <- strsplit(plots[[2]]$labels$caption, "\n")[[1]]
  expect_length(lines, 7)
  expect_match(lines[1], "p = 0.0001. By chance, about 0.01% of the persons", fixed = TRUE)
  expect_identical(lines[2], "All p-values are before the Holm correction.")

  # The halo of the numbers and the ring of the red points have the color of the panel in the theme of the session
  halo <- function(fill) {
    old <- ggplot2::theme_set(ggplot2::theme_grey() + ggplot2::theme(panel.background = fill))
    on.exit(ggplot2::theme_set(old))
    p    <- pfs_plot(pfs_res("cont"), n = 1)
    halo <- pfs_text(p)$layers[[1]]$aes_params$bg.colour
    expect_identical(pfs_red(p)$colour, halo)
    halo
  }
  expect_identical(halo(ggplot2::element_rect(fill = "#112233")), "#112233")
  for (fill in list(ggplot2::element_blank(), ggplot2::element_rect(fill = NA),
                    ggplot2::element_rect(fill = "transparent"))) expect_identical(halo(fill), "white")
})

# ---- interactive = TRUE ----------------------------------------------------------

# Tooltips in the order of the ids, which is that of the persons, HTML with ordinary spaces. The browser decodes
# the text twice before it sets it as HTML
pfs_tips <- function(w) {
  testthat::expect_s3_class(w, "girafe")
  html <- enc2utf8(w$x$html)
  html <- regmatches(html, gregexpr("<(circle|polygon)[^>]* title='[^']*'[^>]*", html))[[1]]
  out  <- sub(".* title='([^']*)'.*", "\\1", html)
  for (i in 1:2) {
    for (e in list(c("&lt;", "<"), c("&gt;", ">"), c("&quot;", "\""), c("&#39;", "'"), c("&amp;", "&"))) {
      out <- gsub(e[1], e[2], out, fixed = TRUE)
    }
  }
  tips <- data.frame(html = gsub("\u00a0", " ", out), raw = out, shape = sub("<([a-z]+) .*", "\\1", html),
                     id = as.integer(sub(".* data-id='([0-9]+)'.*", "\\1", html)),
                     fill = sub(".* fill='([^']*)'.*", "\\1", html))
  tips[order(tips$id), ]
}

test_that("tooltips: statistics, scores in SDs of the factor, labels of the factors, groups", {
  skip_on_cran()
  skip_if_not_installed("ggiraph")
  # The first factor is called "p", which is no symbol here; its label has to be escaped
  fit <- .fit_hs_cont("p =~ x1 + x2 + x3\n f2 =~ x4 + x5 + x6", group = "school")
  res <- person_fit(fit, p_adjust = "holm")
  # A triangle
  attr(res, "lavdiag_person_fit_model")$extreme[[1]]$p[1] <- 1e-9
  expect_no_warning(
    w <- pfs_plot(res, interactive = TRUE, labels = c(p = "a <b> & \"c\"", x1 = "Visual perception"))
  )
  tips <- pfs_tips(w)
  # Every person has an id, because points with the same one react together
  expect_identical(tips$id, 1:301)
  expect_identical(sub("</b>.*", "", tips$html), paste0("<b>Person ", 1:301))
  expect_identical(tips$shape == "polygon", res$.rid == 1L)
  red <- order(res$p_value)[1:10]
  expect_identical(which(tips$fill == "#E41A1C"), sort(red))
  # Under the cursor, a red point gets a red outline, the others keep their color
  hover <- regmatches(w$x$html, gregexpr("data-id = \"[0-9]+\"\\] \\{[^}]*", w$x$html))[[1]]
  expect_setequal(hover, paste0("data-id = \"", red, "\"] { stroke:#E41A1C;stroke-width:3px; "))
  expect_match(w$x$settings$hover$css, "{ stroke-width:3px; }", fixed = TRUE)
  # The numbers are in the tooltips, and in the plot only with `show_rid` (below)
  numbers <- function(w) as.integer(unlist(regmatches(w$x$html, gregexpr("(?<=>)[0-9]+(?=</text>)", w$x$html,
                                                                         perl = TRUE))))
  expect_length(numbers(w), 0)

  number <- function(x) sub("-", "\u2013", sprintf("%.2f", x))
  p_text <- function(p) ifelse(p < 0.001, "&lt; 0.001", sprintf("= %.3f", p))
  scores <- lavaan::lavPredict(fit)
  for (g in 1:2) {
    # Distance of the scores from their mean with the covariance matrix that they have under the model
    est <- lavaan::lavInspect(fit, "est")[[g]]
    phi <- lavaan::lavInspect(fit, "cov.lv")[[g]]
    s   <- sweep(unclass(scores[[g]]), 2, lavaan::lavInspect(fit, "mean.lv")[[g]])
    LP  <- est$lambda %*% phi
    d2  <- stats::mahalanobis(s, 0, t(LP) %*% solve(lavaan::fitted(fit)[[g]]$cov, LP))
    who <- which(res$.gid == g)
    p   <- stats::pchisq(d2, 2, lower.tail = FALSE)
    if (g == 1) p[1] <- 1e-9
    hand <- paste0(
      "<b>Person ", who, "</b><br>p: a &lt;b&gt; &amp; \"c\"<br>Group: ", c("Pasteur", "Grant-White")[g],
      "<br>Answers: <i>d</i>\u00b2 = ", number(res$d2[who]), ", <i>df</i> = 4, <i>p</i> ", p_text(res$p_value[who]),
      ", adj. <i>p</i> ", p_text(res$p_adjusted[who]),
      "<br>Factor scores: <i>d</i>\u00b2 = ", number(d2), ", <i>df</i> = 2, <i>p</i> ", p_text(p),
      "<br><i>SD</i>s from the mean: p = ", number(s[, "p"] / sqrt(phi["p", "p"])),
      ", f2 = ", number(s[, "f2"] / sqrt(phi["f2", "f2"]))
    )
    expect_identical(tips$html[who], hand)
  }
  # A name stays in the line of its value
  expect_match(tips$raw, "mean: p\u00a0=\u00a0[^ ]*, f2\u00a0=\u00a0[^ ]*$")
  below <- regmatches(w$x$html, gregexpr("<text[^>]*>[^<]*", w$x$html))[[1]]
  below <- gsub("\u00a0| +", " ", paste(sub("^[^>]*>", "", below), collapse = " "))
  expect_match(below, paste(
    "Tooltips: d \u00b2 = squared distance of the answers from the model, and of the factor scores from the mean;",
    "df = mean of d \u00b2 if the model is correct; SD = standard deviation of the factor;",
    "p = p -value without correction; adj. p = p after the Holm correction"
  ), fixed = TRUE)

  # A factor with loadings in the second group only: its label and score are in the tooltips of this group
  res <- person_fit(.fit_hs_cont(paste(
    "f1 =~ x1 + x2 + x3\n f2 =~ c(0, 1)*x4 + c(0, NA)*x5 + c(0, NA)*x6",
    "f2 ~~ c(1, NA)*f2\n f1 ~~ c(0, NA)*f2", sep = "\n"
  ), group = "school"))
  expect_no_warning(tips <- pfs_tips(pfs_plot(res, interactive = TRUE, labels = c(f2 = "Verbal"))))
  model <- attr(res, "lavdiag_person_fit_model")
  last  <- vapply(1:2, function(g) {
    s <- model$extreme[[g]]$scores[1, ]
    paste0(names(s), " = ", number(s / sqrt(diag(model$par[[g]]$Phi)[names(s)])), collapse = ", ")
  }, "")
  one <- tips$html[match(1:2, res$.gid)]
  expect_match(one[1], "</b><br>Group: Pasteur<br>")
  expect_match(one[2], "</b><br>f2: Verbal<br>Group: Grant-White<br>")
  expect_match(last, "^f1 = [^,]*(, f2 = .*)?$")
  expect_identical(sub(".* from the mean: ", "", one), last)

  # One group, no correction; labels of items only are no reason for a warning, other names are
  res <- pfs_res("cont")
  expect_no_warning(tips <- pfs_tips(pfs_plot(res, interactive = TRUE, labels = c(x1 = "Visual perception"))))
  expect_match(tips$html[1], "^<b>Person 1</b><br>Answers: [^A-Z]*, <i>p</i> = 0.[0-9]{3}<br>Factor scores: ")
  expect_warning(pfs_plot(res, interactive = TRUE, labels = c(a = "b")), "no label for any variable")
  expect_false("tooltip" %in% names(pfs_plot(res, labels = 1)$data))

  # No number covers the center of a red point. In the SVG, a digit is 4.7 wide and 6.1 high
  who  <- c(10, 28, 64, 150, 172, 219, 240, 275)
  w    <- pfs_plot(res, persons = who, interactive = TRUE, show_rid = TRUE)
  expect_setequal(numbers(w), who)
  find <- function(tag) regmatches(w$x$html, gregexpr(tag, w$x$html))[[1]]
  at   <- function(tags, name) as.numeric(sub(paste0(".* ", name, "='([0-9.]+)'.*"), "\\1", tags))
  text <- find("<text[^>]*>[0-9]+</text>")
  red  <- find("<circle[^>]*fill='#E41A1C'[^>]*")
  expect_length(red, 8)
  right  <- outer(at(red, "cx"), at(text, "x"), "-")
  above  <- -outer(at(red, "cy"), at(text, "y"), "-")
  digits <- nchar(gsub("<[^>]*>", "", text))[col(right)]
  expect_false(any(right > 0 & right < 4.7 * digits & above > 0 & above < 6.1))
})
