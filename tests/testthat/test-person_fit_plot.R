# person_fit_plot(): the distribution of every answer given the other answers of the person, compared
# with lavaan and with sums over a fine grid, and what is drawn.

.pfp_cache <- new.env()
pfp_two <- "f1 =~ x1 + x2 + x3\n f2 =~ x4 + x5 + x6"
pfp_res <- function(nm) {
  if (is.null(.pfp_cache[[nm]])) {
    run <- function(fit, ...) {
      person_fit(fit, ..., n_sim = 1000, seed = 1, plan = "sequential", verbose = FALSE)
    }
    .pfp_cache[[nm]] <- switch(
      nm,
      cont  = run(.fit_hs_cont(pfp_two)),
      mg    = run(.fit_hs_cont(pfp_two, group = "school"), p_adjust = "holm"),
      # Categories 0, 1 and 2; person 1 has no answer to x2
      ord   = {
        d <- .hs_ord(first = 0L)
        d$x2[1] <- NA
        run(lavaan::cfa("f =~ x1 + x2 + x3 + x4", d, ordered = TRUE, missing = "pairwise"))
      },
      # One factor, y1 and y2 ordinal, the errors of y1 and y3 correlated, missing answers
      mixed = run(.fit_mixed_rescov())
    )
  }
  .pfp_cache[[nm]]
}
pfp_model <- function(nm) attr(pfp_res(nm), "lavdiag_person_fit_model")
pfp_own   <- function(m, person) m$data[[1]][match(person, m$rid[[1]]), ]
pfp_plot  <- function(.nm, ...) person_fit_plot(pfp_res(.nm), ...)

# Draws the plot without a file; ggplot2 warns and sends messages at this step, too
expect_draws <- function(p) {
  withr::local_pdf(NULL)
  expect_silent(ggplot2::ggplotGrob(p))
}
# Data of the layer with the geom `geom`, the `i`-th one if there are several
pfp_layer <- function(p, geom, i = 1L) {
  is <- vapply(p$layers, function(l) inherits(l$geom, geom), NA)
  ggplot2::layer_data(p, which(is)[i])
}

test_that("continuous items: expected answers equal lavPredictY(), points are filled outside the range", {
  fit <- .fit_hs_cont("f1 =~ x1 + x2 + x3 + x4\n f2 =~ x4 + x5 + x6\n x1 ~~ x5", meanstructure = TRUE)
  p   <- person_fit_plot(person_fit(fit), persons = c(262, 1, 105), level = 0.8)
  d   <- p$data
  ov  <- paste0("x", 1:6)
  expect_identical(d$.rid, rep(c(262L, 1L, 105L), each = 6))
  expect_identical(d$item, rep(ov, 3))
  S   <- unclass(lavaan::fitted(fit)$cov)[ov, ov]
  for (j in ov) {
    hand <- lavaan::lavPredictY(fit, ynames = j, xnames = setdiff(ov, j))
    expect_equal(d$expected[d$item == j], hand[c(262, 1, 105)], tolerance = 1e-6)
    expect_equal(unique(round(d$sd[d$item == j], 8)), round(1 / sqrt(solve(S)[j, j]), 8))
  }
  expect_equal(d$upper - d$expected, stats::qnorm(0.9) * d$sd)
  expect_equal(d$expected - d$lower, stats::qnorm(0.9) * d$sd)
  out <- abs(d$answer - d$expected) > stats::qnorm(0.9) * d$sd
  expect_setequal(out, c(TRUE, FALSE))
  points <- pfp_layer(p, "GeomPoint")
  points <- points[order(points$PANEL, -points$y), ]
  expect_identical(points$shape, ifelse(out, 19, 21))
  # Implied moments of the items: x axis in SDs from the mean
  m <- lavaan::fitted(fit)$mean[ov]
  expect_equal(points$x, unname((d$answer - rep(m, 3)) / rep(sqrt(diag(S)), 3)), tolerance = 1e-6)
})

test_that("ordinal items: probabilities and range equal a sum over a grid", {
  m   <- pfp_model("ord")
  par <- m$par[[1]]
  eta <- seq(-6, 6, length.out = 1001) * sqrt(par$Phi[1])
  at  <- lapply(1:4, function(j) {
    P <- stats::pnorm(outer(-par$L[j, 1] * eta, c(-Inf, par$tau[[j]], Inf), `+`) / sqrt(par$Theta[j, j]))
    P[, -1] - P[, -ncol(P)]
  })
  ids  <- c(1, 262)
  hand <- lapply(ids, function(i) {
    y <- pfp_own(m, i)
    lapply(1:4, function(j) {
      w <- stats::dnorm(eta, 0, sqrt(par$Phi[1]))
      for (k in setdiff(which(!is.na(y)), j)) w <- w * at[[k]][, y[k]]
      colSums(at[[j]] * w) / sum(w)
    })
  })
  p <- unlist(hand)
  expect_true(is.na(pfp_own(m, 1)[2]))
  plot <- pfp_plot("ord", persons = ids, level = 0.8)
  d    <- plot$data
  tile <- pfp_layer(plot, "GeomTile")
  tile <- tile[order(tile$PANEL, -tile$y, tile$x), ]
  shown <- .person_fit_plot_probabilities(
    transform(.person_fit_plot_cells(pfp_res("ord")[ids, ], paste0("x", 1:4), m, "detail", 0.95),
              panel = 1, kind = 1, row = 1)
  )
  expect_lt(max(abs(shown$probability - p)), 5e-4)
  expect_identical(nrow(tile), 24L)
  # The numbers are the labels 0, 1 and 2
  P <- matrix(p, 3)
  e <- colSums(P * 0:2)
  expect_equal(d$expected, e, tolerance = 1e-3)
  expect_equal(d$sd, sqrt(colSums(P * (0:2)^2) - e^2), tolerance = 1e-3)
  # No category has a probability of .8: two neighbors (0 and 1, or 1 and 2) or all three
  expect_lt(max(P), 0.8)
  two <- pmin(P[1, ], P[3, ]) <= 0.2
  expect_setequal(two, c(TRUE, FALSE))
  expect_equal(d$lower, ifelse(two & P[1, ] < P[3, ], 1, 0))
  expect_equal(d$upper, ifelse(two & P[1, ] > P[3, ], 1, 2))
  central <- pfp_plot("ord", persons = ids, level = 0.8, range = "central")
  expect_equal(central$data$lower, ifelse(P[1, ] <= 0.1, 1, 0))
  expect_equal(central$data$upper, ifelse(P[3, ] <= 0.1, 1, 2))
  expect_match(plot$labels$caption, "outside the range of 80%")
  expect_match(central$labels$caption, "outside the central range of 80%")
  expect_identical(d$answer[2], NA_real_)
  expect_false(d$outside[2])
  expect_match(plot$labels$caption, "Item without a point: no answer")
  axis <- ggplot2::ggplot_build(plot)$layout$panel_params[[1]]$x$get_labels()
  expect_identical(axis[!is.na(axis)], c("0", "1", "2"))
})

test_that("mixed items with correlated errors: distributions equal sums over a grid", {
  skip_on_cran()
  m   <- pfp_model("mixed")
  par <- m$par[[1]]
  ids <- which(rowSums(!is.na(m$data[[1]])) == 5L)[1:3]
  y   <- m$data[[1]][ids, ]
  y[3, "y2"] <- NA
  got <- .person_fit_expected(y, par)
  dim(got) <- dim(y)
  eta <- seq(-6, 6, length.out = 401) * sqrt(par$Phi[1])
  L   <- par$L[, 1]
  th  <- diag(par$Theta)
  b   <- par$Theta[1, 3] / th[3]                             # error of y1 given that of y3
  cat_p <- function(j, k, mean, sd) {
    cuts <- c(-Inf, par$tau[[j]], Inf)
    stats::pnorm(cuts[k + 1], mean, sd) - stats::pnorm(cuts[k], mean, sd)
  }
  # Probability of category k of y1 given eta and y3
  one <- function(k, y3) {
    cat_p(1, k, L[1] * eta + b * (y3 - par$nu[3] - L[3] * eta), sqrt(th[1] - b * par$Theta[1, 3]))
  }
  normal <- function(j, y) stats::dnorm(y, par$nu[j] + L[j] * eta, sqrt(th[j]))
  for (i in 1:3) {
    a <- y[i, ]
    w <- stats::dnorm(eta, 0, sqrt(par$Phi[1])) * normal(4, a[4]) * normal(5, a[5])
    if (!is.na(a[2])) w <- w * cat_p(2, a[2], L[2] * eta, sqrt(th[2]))
    p1 <- vapply(1:3, function(k) sum(w * normal(3, a[3]) * one(k, a[3])), 0)
    expect_lt(max(abs(got[[i, 1]]$p - p1 / sum(p1))), 2e-3)
    at <- seq(-3, 7, length.out = 401)
    f3 <- vapply(at, function(v) sum(w * normal(3, v) * one(a[1], v)), 0)
    f3 <- f3 / sum(f3)
    mean3 <- sum(f3 * at)
    expect_equal(.person_fit_moments(got[[i, 3]]), c(mean3, sqrt(sum(f3 * (at - mean3)^2))), tolerance = 2e-3)
    q <- .person_fit_range(got[[i, 3]], 0.9)
    expect_equal(vapply(q, function(v) sum(got[[i, 3]]$w * stats::pnorm(v, got[[i, 3]]$m, got[[i, 3]]$s)), 0),
                 c(0.05, 0.95), tolerance = 1e-6)
  }
})

test_that("missing answers, groups and refitting: the right parameters are used", {
  skip_on_cran()
  # Conditional normal distribution given the answered items
  given <- function(S, m, y, j) {
    o <- setdiff(which(!is.na(y)), j)
    b <- S[j, o] %*% solve(S[o, o])
    c(m[j] + b %*% (y[o] - m[o]), sqrt(S[j, j] - b %*% S[o, j]))
  }
  check <- function(d, y, S, m) {
    for (j in seq_along(y)) {
      expect_equal(c(d$expected[j], d$sd[j]), given(S, m, y, j), tolerance = 1e-6)
    }
  }
  ov  <- paste0("x", 1:6)
  fit <- .fit_hs_cont(pfp_two, missing = "ml", n_miss = 60)
  y   <- as.matrix(.hs_cont(60)[ov])
  i   <- which(rowSums(is.na(y)) == 2)[1]
  imp <- lavaan::fitted(fit)
  check(person_fit_plot(person_fit(fit), persons = i)$data, y[i, ], unclass(imp$cov)[ov, ov], imp$mean[ov])

  y   <- as.matrix(.hs_cont()[ov])
  res <- pfp_res("mg")
  imp <- lavaan::fitted(.fit_hs_cont(pfp_two, group = "school"))
  for (i in c(1, 301)) {
    g <- imp[[res$.group[i]]]
    check(person_fit_plot(res, persons = i)$data, y[i, ], unclass(g$cov)[ov, ov], g$mean[ov])
  }

  again <- person_fit(.fit_hs_cont(pfp_two), refit = TRUE, verbose = FALSE)
  gone  <- which(again$removed)
  expect_gt(length(gone), 0)
  imp <- lavaan::fitted(lavaan::cfa(pfp_two, .hs_cont()[-gone, ], meanstructure = TRUE))
  d   <- person_fit_plot(again, persons = gone[1])$data
  expect_equal(d$expected, vapply(1:6, function(j) given(unclass(imp$cov)[ov, ov], imp$mean[ov], y[gone[1], ], j)[1], 0),
               tolerance = 1e-4)
})

test_that("persons and items: choice, order, labels and errors", {
  res   <- pfp_res("cont")
  shown <- function(p) unique(p$data$.rid)
  best  <- res$.rid[order(res$p_value)]
  expect_identical(shown(person_fit_plot(res)), best[1:4])
  expect_identical(shown(person_fit_plot(res, "overview")), best[1:20])
  expect_identical(shown(person_fit_plot(res, n = 2)), best[1:2])
  p <- person_fit_plot(res, persons = c(105, 3), items = c("x6", "x1"), title = "Two")
  expect_identical(shown(p), c(105L, 3L))
  expect_identical(p$data$item, c("x6", "x1", "x6", "x1"))
  expect_identical(levels(p$data$panel), sprintf("Person %d\np = %.3f", c(105, 3), res$p_value[c(105, 3)]))
  expect_identical(p$labels$title, "Two")
  # The items that are not shown are used
  full <- person_fit_plot(res, persons = 3)$data
  expect_equal(p$data$expected[3:4], full$expected[c(6, 1)])
  # Rows of the result
  some <- c(300, 7, 20)
  for (x in list(res[some, ], dplyr::filter(res, .data$.rid %in% some))) {
    expect_identical(shown(person_fit_plot(x)), as.integer(some[order(res$p_value[some])]))
  }
  # Corrected p-values and groups
  p <- person_fit_plot(pfp_res("mg"), persons = 301)
  expect_match(levels(p$data$panel), "^Person 301, Grant-White\np = [0-9.]+, corrected [0-9.]+$")
  expect_match(p$labels$caption, "Holm correction")

  # Persons without a p-value
  res$p_value[best[1:2]] <- NA
  expect_identical(shown(person_fit_plot(res, n = 1)), best[3])
  p <- person_fit_plot(res, persons = best[1])
  expect_match(levels(p$data$panel), "not tested")
  expect_error(person_fit_plot(res[best[1:2], ]), "Nobody in `x` has a p-value")

  expect_error(person_fit_plot(1), "`x` must be the table that person_fit\\(\\) returns")
  expect_error(person_fit_plot(as.data.frame(as.list(res))), "`x` must be the table")
  expect_error(person_fit_plot(res["d2"]), "`x` must be the table")
  expect_error(person_fit_plot(res[0, ]), "no rows")
  expect_error(person_fit_plot(res[c(1, 1), ]), "different rows")
  expect_error(person_fit_plot(res, persons = 1, n = 1), "either `persons` or `n`")
  expect_error(person_fit_plot(res, persons = c(1, 999)), "not found.*: 999")
  expect_error(person_fit_plot(res, persons = "1"), "`persons` must be")
  expect_error(person_fit_plot(res, n = 0), "`n` must be")
  expect_error(person_fit_plot(res, items = c("x1", "a")), "not found in the model: a")
  expect_error(person_fit_plot(res, items = 1), "`items`")
  expect_error(person_fit_plot(res, level = 95), "`level`")
  expect_error(person_fit_plot(res, probability = "size"), "arg")
  expect_error(person_fit_plot(res, "overview", bold_observed = NA), "`bold_observed` must be TRUE or FALSE")
  # Arguments of the other type
  expect_error(person_fit_plot(res, range = "wide"), "arg")
  expect_warning(person_fit_plot(res, "overview", level = 0.9, range = "central", probability = "color"),
                 "`level`, `range`, `probability` are not used for `type = \"overview\"`")
  expect_warning(person_fit_plot(res, show_expected = TRUE, show_rid = TRUE),
                 "`show_expected`, `show_rid` are not used")
  for (type in c("detail", "overview")) expect_no_warning(person_fit_plot(res, type, items = "x1"))
})

test_that("heights and colors of type = \"detail\" are the probabilities and densities", {
  skip_on_cran()
  fill <- function(p, geom) pfp_layer(p, geom)$fill
  # "auto" is color for ordinal and height for continuous items
  expect_identical(fill(pfp_plot("ord"), "GeomTile"), fill(pfp_plot("ord", probability = "color"), "GeomTile"))
  same <- c("ymin", "ymax", "x")
  expect_equal(pfp_layer(pfp_plot("cont"), "GeomRibbon")[same],
               pfp_layer(pfp_plot("cont", probability = "height"), "GeomRibbon")[same])

  tiles <- pfp_plot("ord", probability = "color")
  bars  <- pfp_plot("ord", probability = "height")
  # Bars inside and outside both ranges
  for (rule in c("narrowest", "central")) {
    p    <- pfp_plot("ord", probability = "height", range = rule)
    rect <- do.call(rbind, lapply(Filter(function(l) inherits(l$geom, "GeomRect"), p$layers), `[[`, "data"))
    d    <- p$data[match(paste(rect$panel, rect$item), paste(p$data$panel, p$data$item)), ]
    expect_identical(rect$inside, rect$category - 1 >= d$lower & rect$category - 1 <= d$upper)
  }
  expect_match(tiles$labels$caption, "Color: probability")
  tile  <- Find(function(l) inherits(l$geom, "GeomTile"), tiles$layers)$data
  rect  <- do.call(rbind, lapply(Filter(function(l) inherits(l$geom, "GeomRect"), bars$layers), `[[`, "data"))
  both  <- merge(tile, rect, by = c("panel", "item", "category"))
  expect_identical(nrow(both), nrow(tile))
  # One scale for all rows and persons, and the points below the bars
  expect_equal((both$top - both$row.y) / (both$top - both$row.y)[1], both$probability.x / both$probability.x[1])
  expect_true(all(pfp_layer(bars, "GeomPoint")$y %% 1 > 0.7))
  expect_match(bars$labels$caption, sprintf("highest bar: %.0f%%", 100 * max(tile$probability)))

  # Curve and strip of a continuous item: normal density, x in SDs of the item
  p   <- pfp_plot("cont", persons = 1, items = c("x1", "x5"))
  crv <- Find(function(l) inherits(l$geom, "GeomRibbon"), p$layers)$data
  S   <- lavaan::fitted(.fit_hs_cont(pfp_two))$cov
  for (j in c("x1", "x5")) {
    d <- p$data[p$data$item == j, ]
    v <- crv[crv$item == j, ]
    s <- d$sd / sqrt(S[j, j])
    m <- d$x - (d$answer - d$expected) / sqrt(S[j, j])
    expect_equal(v$density, stats::dnorm(v$x, m, s), tolerance = 1e-6)
    expect_equal(v$top - v$row, 0.95 * v$density / max(crv$density))
  }
  p <- pfp_plot("cont", persons = 1, items = c("x1", "x5"), probability = "color")
  v <- Find(function(l) inherits(l$geom, "GeomTile"), p$layers)$data
  expect_equal(v$fill, v$density / stats::ave(v$density, v$item, FUN = max))
  expect_match(p$labels$caption, "Color: the darker, the more probable")
})

test_that("overview: numbers, colors and captions", {
  skip_on_cran()
  p <- pfp_plot("ord", type = "overview", persons = 1:12)
  d <- p$data
  expect_equal(d$deviation, (d$answer - d$expected) / d$sd)
  text <- function(p, i = 1L) pfp_layer(p, "GeomText", i)
  n_text <- function(p) sum(vapply(p$layers, function(l) inherits(l$geom, "GeomText"), NA))
  # By default the answers (labels 0, 1, 2) in regular type; no number for the missing one
  expect_identical(n_text(p), 1L)
  expect_identical(text(p)$label, as.character(d$answer[-2]))
  expect_identical(unique(text(p)$fontface), "plain")
  expect_match(p$labels$caption, "^Number: answer.\n.*White: no answer.\n12 of 301 persons.$")
  both <- pfp_plot("ord", type = "overview", persons = 1:12, show_expected = TRUE, bold_observed = TRUE)
  expect_identical(unique(text(both)$fontface), "bold")
  expect_identical(text(both, 2)$label, sprintf("%.1f", d$expected))
  expect_true(all(text(both, 2)$y < round(text(both, 2)$y)))
  expect_match(both$labels$caption, "^Bold number: answer, small number: answer expected")
  one <- pfp_plot("ord", type = "overview", persons = 1:12, show_observed = FALSE, show_expected = TRUE)
  expect_identical(n_text(one), 1L)
  expect_equal(as.numeric(text(one)$y), as.numeric(text(p)$y)[c(1, 1:47)])
  expect_match(one$labels$caption, "^Number: answer expected")
  none <- pfp_plot("ord", type = "overview", persons = 1:12, show_observed = FALSE)
  expect_identical(n_text(none), 0L)
  expect_match(none$labels$caption, "^Blue")

  # Blue above, red below, white without an answer, first person at the top
  tile <- pfp_layer(p, "GeomTile")
  rgb  <- grDevices::col2rgb(tile$fill)
  clear <- !is.na(d$deviation) & abs(d$deviation) > 0.5
  expect_identical((rgb["blue", ] > rgb["red", ])[clear], (d$deviation > 0)[clear])
  expect_identical(tile$fill[2], "white")
  expect_identical(levels(d$row)[12], as.character(d$row[1]))
  # The number has the color with the higher contrast
  expect_identical(.person_fit_plot_text_colour(c("#000000", "#ffffff", "white", "#1757ac", "#ec7a7b")),
                   c("#ffffff", "#262626", "#262626", "#ffffff", "#262626"))

  # Continuous items: three digits, as many decimals for the expected answer
  p <- pfp_plot("cont", type = "overview", show_expected = TRUE)
  expect_identical(text(p)$label, sprintf("%.2f", p$data$answer))
  expect_identical(text(p, 2)$label, sprintf("%.2f", p$data$expected))
  expect_match(p$labels$caption, "The 20 persons with the smallest p-values of 301.$")
  expect_match(person_fit_plot(pfp_res("cont")[1:30, ], "overview")$labels$caption,
               "smallest p-values of 30 selected persons")
})

test_that("both types are drawn for ordinal, continuous and mixed items", {
  skip_on_cran()
  # Names on the y axis of every panel
  names_y <- function(p) {
    lapply(ggplot2::ggplot_build(p)$layout$panel_params, function(x) {
      at <- x$y$get_breaks()
      as.vector(x$y$get_labels())[!is.na(at) & at >= x$y.range[1] & at <= x$y.range[2]]
    })
  }
  for (nm in c("ord", "cont", "mixed")) {
    for (how in c("auto", "color", "height")) {
      p <- pfp_plot(nm, probability = how, n = 1)
      expect_draws(p)
      # The panel of the curves has no name of an ordinal item
      if (nm == "mixed") expect_identical(names_y(p), list(c("y2", "y1"), c("y5", "y4", "y3")))
    }
    expect_draws(pfp_plot(nm, type = "overview", n = 2, show_expected = TRUE))
  }
  p <- pfp_plot("mixed", n = 3)
  b <- ggplot2::ggplot_build(p)$layout
  expect_identical(nrow(b$layout), 6L)
  # The two panels of a person side by side, each with its own x axis
  labels <- lapply(b$panel_params, function(x) stats::na.omit(x$x$get_labels()))
  expect_equal(as.vector(labels[[1]]), c("1", "2", "3"))
  expect_true("0" %in% labels[[2]])
  expect_identical(as.character(b$layout$panel[1:2]), rep(levels(p$data$panel)[1], 2))
  # Names without room are turned
  guide <- function(...) .person_fit_plot_guide(...)
  expect_s3_class(guide(paste0("a_long_name_", 1:9)), "Guide")
  expect_s3_class(guide(paste0("x", 1:9)), "waiver")
})

test_that("the lines of the caption fit into a figure of 7 inches", {
  skip_on_cran()
  withr::local_pdf(NULL, width = 7, height = 5)
  inches <- function(u) grid::convertWidth(u, "inches", valueOnly = TRUE)
  for (type in c("detail", "overview")) {
    p     <- pfp_plot("cont", type = type) + ggplot2::theme_grey()   # the caption as one text
    g     <- ggplot2::ggplotGrob(p)
    at    <- g$layout$name == "caption"
    # The caption ends at the right edge of the panels and begins at the left border at the earliest
    right <- 7 - sum(inches(g$widths[-seq_len(g$layout$r[at])]))
    expect_lt(inches(grid::grobWidth(g$grobs[at][[1]]$children[[1]])), right)
  }
})

# Texts of a plot, their font size, whether they are italic, and their height
pfp_texts <- function(p) {
  walk <- function(g) {
    if (inherits(g, "lavdiag_text_parts")) g <- grid::makeContent(g)
    if (inherits(g, "text")) {
      return(data.frame(text = as.character(g$label), size = g$gp$fontsize,
                        italic = isTRUE(g$gp$font[[1]] %in% 3:4), y = as.numeric(g$y)))
    }
    do.call(rbind, lapply(if (inherits(g, "gtable")) g$grobs else g$children, walk))
  }
  walk(ggplot2::ggplotGrob(p))
}

test_that("p and SD are italic in labels and titles, also after changes of the theme", {
  skip_on_cran()
  withr::local_pdf(NULL)
  italic <- function(p) with(pfp_texts(p), text[italic])
  size   <- function(p) unique(with(pfp_texts(p), size[italic]))
  # A group with the name SD: upright, as the s of the plural and the second p-value
  res <- pfp_res("mg")
  res$.group[res$.gid == 2] <- "SD"
  detail   <- person_fit_plot(res, persons = 301)
  overview <- person_fit_plot(res, "overview", persons = c(300, 301))
  x <- pfp_texts(detail)
  expect_identical(x$text[x$italic], c("p", "SD"))
  expect_identical(italic(person_fit_plot(res, "overview", n = 1)), c("p", "SD", "p"))   # "p-values" in the caption
  expect_true(all(c("Person 301, SD", "s from the mean of the item)") %in% x$text[!x$italic]))
  x <- pfp_texts(overview)
  expect_identical(x$text[x$italic], c("p", "p", "SD"))
  expect_true(all(c("300, SD,", "301, SD,", "s)") %in% x$text[!x$italic]))
  expect_length(unique(x$y[x$text == "p"]), 2)

  # Changes of the element or of its parent
  change <- function(p, new, ...) p + do.call(ggplot2::theme, stats::setNames(rep(list(new), ...length()), c(...)))
  large  <- ggplot2::element_text(size = 13)
  none   <- ggplot2::element_blank()
  for (e in list(c("strip.text", "axis.title"), c("strip.text.x", "axis.title.x"))) {
    p <- change(detail, large, e[1], e[2])
    expect_identical(italic(p), c("p", "SD"))
    expect_equal(size(p), 13)
    expect_length(italic(change(detail, none, e[1], e[2])), 0)
  }
  for (e in c("axis.text", "axis.text.y")) {
    p <- change(overview, large, e, "legend.title")
    expect_identical(italic(p), c("p", "p"))
    expect_equal(size(p), 13)
    expect_identical(italic(change(overview, none, e)), "SD")
  }
  expect_length(italic(overview + ggplot2::theme_bw()), 0)

  # The theme of the session: a complete one keeps the italics, a blank element stays blank
  old <- ggplot2::theme_set(ggplot2::theme_bw() + ggplot2::theme(strip.text = none))
  withr::defer(ggplot2::theme_set(old))
  expect_identical(italic(person_fit_plot(res, persons = 301)), "SD")
})

# ---- interactive = TRUE ----------------------------------------------------------

# Elements <tag> of the SVG of a widget; NULL without any
pfp_svg <- function(w, tag) {
  x <- regmatches(w$x$html, gregexpr(paste0("<", tag, " [^>]*>"), w$x$html))[[1]]
  value <- function(name) {
    ifelse(grepl(paste0(" ", name, "='"), x), sub(paste0(".* ", name, "='([^']*)'.*"), "\\1", x), NA)
  }
  list(value = value, number = function(name) as.numeric(value(name)))
}
# Tooltips, HTML with ordinary spaces, and position of the rectangles that have them. The browser decodes
# the text twice before it sets it as HTML
pfp_tips <- function(w) {
  testthat::expect_s3_class(w, "girafe")
  s    <- pfp_svg(w, "rect")
  html <- enc2utf8(s$value("title"))
  for (i in 1:2) {
    for (e in list(c("&lt;", "<"), c("&gt;", ">"), c("&quot;", "\""), c("&#39;", "'"), c("&amp;", "&"))) {
      html <- gsub(e[1], e[2], html, fixed = TRUE)
    }
  }
  out <- data.frame(html = gsub("\u00a0", " ", html), left = s$number("x"), top = s$number("y"),
                    right = s$number("x") + s$number("width"), bottom = s$number("y") + s$number("height"),
                    id = s$value("data-id"))
  out <- out[!is.na(out$html), ]
  testthat::expect_identical(anyDuplicated(out$id), 0L)
  out
}
# How many points are in each rectangle of `x`, with their whole radius?
pfp_points_inside <- function(w, x) {
  s <- pfp_svg(w, "circle")
  # In points of 4 / 3 pixels, e.g. "2.56pt"; the other numbers are in pixels
  testthat::expect_match(s$value("r"), "^[0-9.]+pt$")
  r <- as.numeric(sub("pt", "", s$value("r"))) * 4 / 3
  vapply(seq_len(nrow(x)), function(i) {
    sum(s$number("cx") - r > x$left[i] & s$number("cx") + r < x$right[i] &
          s$number("cy") - r > x$top[i] & s$number("cy") + r < x$bottom[i])
  }, 0L)
}
# Text below the plot, with ordinary spaces
pfp_below <- function(w) {
  x <- regmatches(w$x$html, gregexpr("<text[^>]*>[^<]*", w$x$html))[[1]]
  gsub("\u00a0| +", " ", paste(sub("^[^>]*>", "", x), collapse = " "))
}
pfp_minus   <- function(x) sub("-", "\u2013", sprintf("%.2f", x))
pfp_percent <- function(p) {
  ifelse(p < 0.001, "&lt; 0.1%", ifelse(p > 0.999, "&gt; 99.9%", sprintf("%.1f%%", 100 * p)))
}

test_that("tooltips of continuous items equal lavPredictY() and the normal distribution, at their points", {
  skip_if_not_installed("ggiraph")
  fit <- .fit_hs_cont(pfp_two, meanstructure = TRUE)
  ids <- c(262, 1)
  ov  <- paste0("x", 1:6)
  S   <- unclass(lavaan::fitted(fit)$cov)[ov, ov]
  y   <- as.vector(t(as.matrix(.hs_cont()[ids, ov])))
  e   <- as.vector(t(vapply(ov, function(j) {
    lavaan::lavPredictY(fit, ynames = j, xnames = setdiff(ov, j))[ids]
  }, numeric(2))))
  s     <- rep(1 / sqrt(diag(solve(S))), 2)
  lower <- stats::pnorm(y, e, s)
  tail  <- function(name, p) {
    paste0("<i>P</i>(", name, ")", ifelse(p < 0.001 | p > 0.999, " ", " = "), pfp_percent(p))
  }
  low   <- tail("lower", lower)
  high  <- tail("higher", 1 - lower)
  bold  <- function(x) paste0("<b>", x, "</b>")
  label <- c(x5 = "a <b> & \"c\" 'd'")
  head  <- paste0("<b>Person ", rep(ids, each = 6), ", ", ov, "</b><br>",
                  ifelse(ov == "x5", "x5: a &lt;b&gt; &amp; \"c\" 'd'<br>", ""),
                  "Observed = ", pfp_minus(y), ", expected = ", pfp_minus(e))
  w <- pfp_plot("cont", persons = ids, interactive = TRUE, labels = label)
  x <- pfp_tips(w)
  expect_identical(x$html, paste0(head, "<br>", ifelse(lower < 0.5, bold(low), low), ", ",
                                  ifelse(lower < 0.5, high, bold(high))))
  expect_match(x$html[5], "<i>P</i>(lower) &gt; 99.9%, <b><i>P</i>(higher) &lt; 0.1%</b>", fixed = TRUE)
  # The point of the item is in the rectangle, at the place of the answer: x axis in SDs from the mean
  expect_identical(pfp_points_inside(w, x), rep(1L, 12))
  at <- pfp_svg(w, "circle")$number("cx")
  z <- (y - lavaan::fitted(fit)$mean[ov]) / sqrt(diag(S))
  expect_equal(stats::cor(at - x$left, z), 1, tolerance = 1e-6)

  w <- pfp_plot("cont", type = "overview", persons = ids, interactive = TRUE, labels = label)
  expect_identical(pfp_tips(w)$html, paste0(
    head, ", <i>SD</i> = ", pfp_minus(s),
    "<br>Difference = ", pfp_minus(y - e), " (", pfp_minus((y - e) / s), " <i>SD</i>s)"
  ))
})

test_that("tooltips of ordinal items: probabilities, labels of the categories and range", {
  skip_on_cran()
  skip_if_not_installed("ggiraph")
  # `shown`: names on the axis, `label`: list of texts in parentheses per item
  expected <- function(p, shown, label, range = "95% range") {
    tile <- Find(function(l) inherits(l$geom, "GeomTile"), p$layers)$data
    d    <- p$data
    vapply(seq_len(nrow(d)), function(i) {
      prob  <- tile$probability[tile$panel == d$panel[i] & tile$item == d$item[i]]
      lines <- paste0(shown, label[[d$item[i]]], ": ", pfp_percent(prob))
      own   <- d$answer[i] + 1
      if (!is.na(own)) lines[own] <- paste0("<b>", lines[own], "</b>")
      ends  <- shown[unique(c(d$lower[i], d$upper[i])) + 1]
      paste(c(paste0("<b>Person ", d$.rid[i], ", ", d$item[i], "</b>"), if (d$item[i] == "x1") "x1: Visual",
              if (is.na(own)) "No answer", lines, paste0(range, ": ", paste(ends, collapse = " to "))),
            collapse = "<br>")
    }, "")
  }
  # Value labels as haven stores them: some codes only, also one that is not in the model; codes as strings
  d <- data.frame(x1 = 0, x2 = 0, x3 = 0, x4 = 0)
  d$x1 <- structure(0, label = "Visual", labels = c(never = 0, "often <&>" = 2, "no answer" = 9),
                    class = c("haven_labelled", "vctrs_vctr", "double"))
  attr(d$x3, "labels") <- c("0" = "0", some = "1")
  label <- list(x1 = c(" (never)", "", " (often &lt;&amp;&gt;)"), x2 = "", x3 = c("", " (some)", ""), x4 = "")
  ids <- c(1, 262)
  p   <- pfp_plot("ord", persons = ids, labels = d)
  expect_false("tooltip" %in% names(p$data))
  html <- pfp_tips(pfp_plot("ord", persons = ids, interactive = TRUE, labels = d))$html
  expect_identical(html, expected(p, 0:2, label))
  expect_identical(grepl("No answer", html), is.na(p$data$answer))
  p <- pfp_plot("ord", persons = ids, range = "central", level = 0.8)
  expect_identical(pfp_tips(pfp_plot("ord", persons = ids, range = "central", level = 0.8, interactive = TRUE,
                                     labels = d))$html,
                   expected(p, 0:2, label, "Central 80% range"))

  p    <- pfp_plot("ord", type = "overview", persons = ids)$data
  html <- pfp_tips(pfp_plot("ord", type = "overview", persons = ids, interactive = TRUE, labels = d))$html
  own  <- mapply(function(j, k) rep_len(label[[j]], 3)[k + 1], p$item, p$answer)
  sds  <- paste0("expected = ", sprintf("%.2f", p$expected), ", <i>SD</i> = ", sprintf("%.2f", p$sd))
  expect_identical(sub(".*</b><br>(x1: Visual<br>)?", "", html), ifelse(
    is.na(p$answer), paste0("No answer, ", sds),
    paste0("Observed = ", p$answer, own, ", ", sds, "<br>Difference = ", pfp_minus(p$answer - p$expected), " (",
           pfp_minus(p$deviation), " <i>SD</i>s)")
  ))
})

test_that("tooltips with the texts of a factor, on the axis or in parentheses", {
  skip_on_cran()
  skip_if_not_installed("ggiraph")
  res  <- pfp_res("ord")
  text <- function(levels, ...) {
    attr(res, "lavdiag_person_fit_model")$levels[names(levels)] <- levels
    gsub("</?b>|: [&0-9][^<]*%", "", pfp_tips(person_fit_plot(res, persons = 262, interactive = TRUE, ...))$html)
  }
  same <- text(stats::setNames(rep(list(c("no", "<?>", "yes")), 4), paste0("x", 1:4)))
  expect_match(same, "^Person 262, x[1-4]<br>no<br>&lt;\\?&gt;<br>yes<br>95% range: ")
  expect_match(text(list(x1 = c("no", "<?>", "yes")))[1:2],
               "1 \\((no|0)\\)<br>2 \\((&lt;\\?&gt;|1)\\)<br>3 \\((yes|2)\\)<br>95% range: [1-3]( to [23])?$")
  # Value labels come before the texts of the factor
  d <- data.frame(x1 = 0)
  attr(d$x1, "labels") <- c(never = 0)
  expect_match(text(list(x1 = c("no", "0", "yes")), labels = d)[1], "1 (no)<br>2 (never)<br>3 (yes)", fixed = TRUE)
  html <- pfp_tips(person_fit_plot(res, "overview", persons = 262, items = "x2", interactive = TRUE))$html
  expect_match(html, "Observed = [0-2], ")
})

# Persons with a missing answer to an ordinal item, to a continuous item, and with all answers
pfp_missing <- function() {
  y <- pfp_model("mixed")$data[[1]]
  c(which(is.na(y[, 1]) & !is.na(y[, 3]))[1], which(is.na(y[, 4]))[1], which(rowSums(is.na(y)) == 0)[1])
}

test_that("mixed items and missing answers: every tooltip is at its item", {
  skip_on_cran()
  skip_if_not_installed("ggiraph")
  ids <- pfp_missing()
  d   <- pfp_plot("mixed", persons = ids, probability = "height")$data
  d   <- d[order(d$panel, d$kind), ]
  w   <- pfp_plot("mixed", persons = ids, probability = "height", interactive = TRUE)
  x   <- pfp_tips(w)
  x   <- x[match(paste0("<b>Person ", d$.rid, ", ", d$item), sub("</b>.*", "", x$html)), ]
  # Panels from left to right and from top to bottom, the items of a panel one below the other
  panel <- round(stats::ave(x$top, d$panel, d$kind, FUN = min))
  expect_identical(order(panel, x$left, x$top), 1:15)
  # One point in every rectangle whose item has an answer
  expect_identical(pfp_points_inside(w, x), as.integer(!is.na(d$answer)))
  expect_identical(grepl("<br>No answer", x$html), is.na(d$answer))
  # Two bold parts: heading, and answer or tail
  expect_identical(lengths(regmatches(x$html, gregexpr("<b>", x$html))), ifelse(is.na(d$answer), 1L, 2L))

  cont <- d$kind == "Continuous items"
  k    <- which(cont & is.na(d$answer))
  # Three decimals, because no number of y4 has a digit before the point
  expect_lt(max(abs(c(d$answer, d$expected)[d$item == "y4"]), na.rm = TRUE), 1)
  number <- sub("-", "\u2013", sprintf("%.3f", d$expected[k]))
  expect_match(x$html[k], paste0("</b><br>No answer, expected = ", number, "$"))
  # The tails of a mixture of distributions: an answer outside the range of 95% has less than 2.5% beyond it
  few <- grepl("<b><i>P</i>\\((lower|higher)\\) (= [01]\\.|= 2\\.[0-4]|&lt;)", x$html)
  expect_identical(few[cont], d$outside[cont])
  expect_match(pfp_below(w), paste0(
    "Tooltips: probabilities of the answers to ordinal items, the observed one in bold; expected = mean of the ",
    "answers under the model; P (lower), P (higher) = probability of a lower or higher answer, the smaller one in bold"
  ), fixed = TRUE)
})

test_that("the numbers of a continuous item have as many decimals as its tiles and its SD need", {
  skip_on_cran()
  cells <- tibble::tibble(.rid = 1:2, .group = NA, item = c("a", "b"), ordinal = FALSE, category = NA_real_,
                          answer = c(1200, 12.34), expected = c(1200.05, 15), sd = c(0.034, 4))
  html <- .person_fit_tooltip(cells, "overview", 0.95, "narrowest", NULL, list(), list())
  expect_identical(gsub("\u00a0", " ", sub(".*</b><br>", "", html)), c(
    "Observed = 1200.000, expected = 1200.050, <i>SD</i> = 0.034<br>Difference = \u20130.050 (\u20131.47 <i>SD</i>s)",
    "Observed = 12.3, expected = 15.0, <i>SD</i> = 4.0<br>Difference = \u20132.7 (\u20130.66 <i>SD</i>s)"
  ))
})

test_that("overview with missing answers, groups: tooltips at the tiles", {
  skip_on_cran()
  skip_if_not_installed("ggiraph")
  ids <- pfp_missing()
  w <- pfp_plot("mixed", type = "overview", persons = ids, interactive = TRUE)
  x <- pfp_tips(w)
  s <- pfp_svg(w, "rect")
  place <- function(left, top) paste(round(left), round(top))
  expect_true(all(place(x$left, x$top) %in% place(s$number("x"), s$number("y"))[is.na(s$value("title"))]))
  expect_identical(order(round(x$top), x$left), 1:15)
  expect_identical(sub("</b>.*", "", x$html), paste0("<b>Person ", rep(ids, each = 5), ", y", 1:5))
  # The second person has no answer to y4
  expect_match(x$html[9], "</b><br>No answer, expected = [^,]*, <i>SD</i> = [0-9.]+$")
  expect_match(pfp_below(w), "Tooltips: expected, SD = mean and standard deviation of the answer", fixed = TRUE)

  w    <- pfp_plot("mg", persons = c(301, 1), items = "x2", interactive = TRUE, labels = c(x2 = "Cubes"))
  html <- pfp_tips(w)$html
  expect_match(html, "</b><br>x2: Cubes<br>Group: (Pasteur|Grant-White)<br>Observed")
  expect_identical(grepl("Grant-White", html), c(TRUE, FALSE))
})

test_that("the layer with the tooltips changes no scale and covers what the model expects of an item", {
  skip_on_cran()
  skip_if_not_installed("ggiraph")
  scales <- function(p) {
    lapply(ggplot2::ggplot_build(p)$layout$panel_params, function(x) list(x$x.range, x$y.range, x$x$get_labels()))
  }
  # How far tiles, strips and bars reach above the line of the item; curves: 0.8, as the points need room
  above <- list(auto = c(0.44, 0.8), color = c(0.44, 0.44), height = c(0.6, 0.8))
  for (how in names(above)) {
    p   <- pfp_plot("mixed", n = 2, probability = how)
    new <- .person_fit_hover(p, rep("a", nrow(p$data)), "detail", how)
    expect_equal(scales(new), scales(p))
    d <- new$layers[[length(new$layers)]]$data
    expect_true(all(d$ymax - d$row >= above[[how]][as.integer(d$kind)] - 1e-9 & d$ymin < d$point))
    # No gaps between the rows
    one <- d[d$panel == d$panel[1] & d$kind == "Continuous items", ]
    expect_equal(sort(one$ymin)[-1], sort(one$ymax)[-nrow(one)])
  }
  for (n_items in c(1, 4)) {
    p <- pfp_plot("ord", n = 2, items = paste0("x", seq_len(n_items)))
    expect_equal(scales(.person_fit_hover(p, rep("a", nrow(p$data)), "detail", "auto")), scales(p))
  }
  p <- pfp_plot("cont", type = "overview", n = 3)
  expect_equal(scales(.person_fit_hover(p, rep("a", nrow(p$data)), "overview", "auto")), scales(p))
})

test_that("`interactive` and `labels`: checks before the computation, size of the widget", {
  skip_on_cran()
  skip_if_not_installed("ggiraph")
  # Not used and not checked without `interactive`
  expect_equal(pfp_plot("ord", labels = 1)$data, pfp_plot("ord")$data)
  local({
    local_mocked_bindings(.person_fit_expected = function(...) stop("slow part"))
    expect_error(pfp_plot("ord", interactive = NA), "`interactive` must be TRUE or FALSE")
    expect_error(pfp_plot("ord", interactive = TRUE, labels = "a"), "`labels` must be")
    d <- data.frame(x1 = 0:2, other = 1)
    expect_warning(expect_error(pfp_plot("ord", interactive = TRUE, labels = d), "slow part"), "no label for any")
    # Value labels are labels, too
    attr(d$x1, "labels") <- c(never = 0)
    expect_no_warning(expect_error(pfp_plot("ord", interactive = TRUE, labels = d), "slow part"))
  })
  # Room for every row and column
  size <- function(n_persons, n_items, ...) {
    cells <- expand.grid(item = paste0("i", seq_len(n_items)), .rid = seq_len(n_persons), stringsAsFactors = FALSE)
    cells$ordinal <- TRUE
    .person_fit_widget_size(cells, "1, p = 0.001", ...)
  }
  expect_gt(size(4, 30, "detail", "auto")[2], 2 * 30 * 0.24)
  expect_gt(size(4, 30, "detail", "height")[2], 2 * 30 * 0.32)
  expect_equal(size(1, 3, "detail", "auto")[1], 8)
  expect_equal(size(4, 3, "detail", "auto")[1], 9.5)     # two columns
  expect_equal(size(9, 3, "detail", "auto")[1], 11.5)
  expect_gt(size(50, 30, "overview", "auto")[1], 30 * 0.55)
  expect_gt(size(50, 30, "overview", "auto")[2], 50 * 0.3)
  expect_equal(size(1, 3, "overview", "auto"), c(8, 4))
})

test_that("range of ordinal items: narrowest run of neighboring categories, central range", {
  range <- function(..., level = 0.95) .person_fit_range(list(p = c(...)), level)
  expect_equal(range(0.04, 0.30, 0.40, 0.20, 0.06), c(2, 5))   # .96, and .94 for categories 1 to 4
  expect_equal(range(0.40, 0.02, 0.58), c(1, 3))               # 1 and 3 have .98, but are no neighbors
  expect_equal(range(0.97, 0.02, 0.01), c(1, 1))
  expect_equal(range(0.02, 0.48, 0.48, 0.02), c(2, 3))
  expect_equal(range(0.03, 0.47, 0.47, 0.03), c(1, 3))         # two runs with .97: the lower one
  expect_equal(range(0.01, 0.48, 0.48, 0.03), c(2, 3))
  expect_equal(range(0.04, 0.96), c(2, 2))
  expect_equal(range(0.05, 0.95), c(2, 2))                     # exactly the level
  expect_equal(range(0.06, 0.94), c(1, 2))
  expect_equal(range(0.01, 0.98, 0.01, level = 0.9999), c(1, 3))
  expect_equal(range(0.1, 0.5, 0.4, level = 0.5), c(2, 2))

  central <- function(..., level = 0.95) .person_fit_range(list(p = c(...)), level, "central")
  expect_equal(central(0.04, 0.30, 0.40, 0.20, 0.06), c(1, 5))
  expect_equal(central(0.40, 0.02, 0.58), c(1, 3))
  expect_equal(central(0.97, 0.02, 0.01), c(1, 2))
  expect_equal(central(0.02, 0.48, 0.48, 0.02), c(2, 3))
  expect_equal(central(0.01, 0.015, 0.95, 0.025), c(3, 3))     # tails of exactly .025
  expect_equal(central(0.04, 0.96), c(1, 2))
})

test_that("numbers of the categories are the labels only if these are short increasing numbers", {
  values <- function(...) .person_fit_plot_values(list(a = c(...)), c(a = 3L))$a
  expect_identical(values("0", "1", "2"), c(0, 1, 2))
  expect_identical(values("100", "200", "300"), c(1, 2, 3))
  expect_identical(values("no", "?", "yes"), c(1, 2, 3))
  expect_identical(values("3", "2", "1"), c(1, 2, 3))
  expect_identical(values(NULL), c(1, 2, 3))
})
