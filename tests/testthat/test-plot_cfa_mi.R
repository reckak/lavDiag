# plot_cfa_mi(): lines of the modification indices, read from the data of the widget. What the buttons
# do needs a browser; here only the data that they use are checked.

# Fits and diagrams that several tests need, each computed once
pm_cache <- new.env()
pm_fit <- function(name) {
  if (is.null(pm_cache[[name]])) {
    pm_cache[[name]] <- switch(
      name,
      cfa = .fit_hs_cont(estimator = "MLR", meanstructure = TRUE),
      groups = .fit_hs_cont(estimator = "MLR", group = "school"),
      # Several indices between the same variables, and three fixed parameters that have a line of the
      # model too: a loading, a covariance and a regression
      sem = .fit_hs_cont("visual =~ x1 + x2 + x3
                          speed  =~ x7 + 1*x8 + x9
                          speed ~ visual + ageyr
                          visual ~ grade
                          x1 ~~ 0*x7
                          x2 ~ 0*ageyr", meanstructure = TRUE),
      # A variance fixed to 0 that is significant
      variance = .fit_hs_cont("f =~ x1 + x2 + x3 + x4\n x1 ~~ 0*x1", meanstructure = TRUE)
    )
  }
  pm_cache[[name]]
}
pm_plot <- function(name, ...) {
  key <- paste(c(name, deparse(list(...))), collapse = " ")
  if (is.null(pm_cache[[key]])) pm_cache[[key]] <- plot_cfa_mi(pm_fit(name), ...)
  pm_cache[[key]]
}

pm_edges <- function(w, layer = "mi") {
  e <- if (is.data.frame(w)) w else as.data.frame(w$x$edges)
  e <- e[e$layer %in% layer, ]
  if (length(layer) == 1L) rownames(e) <- paste(e$from, e$op, e$to)
  e
}
# Table of lavaan with the names of the edges ("from op to") for one group, without what is no line
pm_lavaan <- function(fit, group = NULL) {
  m <- as.data.frame(lavaan::modindices(fit))
  if (!is.null(group)) m <- m[m$group == group, ]
  m$index <- if (is.null(m$mi.scaled)) m$mi else m$mi.scaled
  m$p <- stats::p.adjust(stats::pchisq(m$index, 1, lower.tail = FALSE), "holm")
  m <- m[m$lhs != m$rhs & m$op %in% c("=~", "~", "~~") & m$index > 1e-10, ]
  names <- ifelse(m$op == "~", paste(m$rhs, m$op, m$lhs), paste(m$lhs, m$op, m$rhs))
  if (!anyDuplicated(names)) rownames(m) <- names
  m
}
# Data of the controls: the hook after those of the diagram and, with tabs, of the groups
pm_data <- function(w) {
  hooks <- w$jsHooks$render
  hooks[[which(vapply(hooks, function(h) identical(c(h$code), .js_mi()), NA))]]$data
}

test_that("the lines have the indices, signs and p-values of lavaan", {
  ref <- pm_lavaan(pm_fit("cfa"))
  e <- pm_edges(pm_plot("cfa")[[1]])
  expect_setequal(rownames(e), rownames(ref))
  e <- e[rownames(ref), ]
  yes <- ref$p < 0.05
  expect_true(any(yes) && any(!yes))
  # The scaled index; its largest value has the largest width
  expect_equal(e$width, 1 + 4 * (ref$index - min(ref$index)) / diff(range(ref$index)))
  expect_identical(e$label, ifelse(yes, sprintf("%.2f", ref$index), NA))
  expect_identical(e$significant, yes)
  expect_equal(e$color.opacity, ifelse(yes, 1, 0.2))
  expect_identical(e$color.color, ifelse(ref$epc < 0, "#F8766D", "#00BFC4"))
  expect_identical(e$arrows, ifelse(ref$op == "~~", "to;from", "to"))
  expect_identical(e$dashes, ref$op == "~~")
  # The values of the other statistic, which the browser needs
  expect_equal(e$epc_width, .rescale(abs(ref$sepc.all), c(1, 5)))
  expect_identical(e$epc_label, ifelse(yes, sub("-", "\u2013", sprintf("%.2f", ref$sepc.all)), NA))
  expect_match(e["visual =~ x9", "title"], sprintf("<b>visual =~ x9</b><br>MI\u00a0=\u00a0%.2f", ref["visual =~ x9", "mi"]), fixed = TRUE)
  # Pale lines are below those of the model, significant ones above
  order <- rle(ifelse(is.na(pm_plot("cfa")[[1]]$x$edges$significant), "model",
                      pm_plot("cfa")[[1]]$x$edges$significant))$values
  expect_identical(order, c("FALSE", "model", "TRUE"))
})

test_that("y = \"epc\" starts with the standardized change", {
  skip_on_cran()
  mi  <- pm_edges(pm_plot("cfa")[[1]])
  epc <- pm_edges(pm_plot("cfa", y = "epc")[[1]])
  expect_identical(epc$width, mi$epc_width)
  expect_identical(epc$label, mi$epc_label)
  expect_identical(pm_data(pm_plot("cfa", y = "epc")[[1]])$y, "epc")
  # Covariances with x1, whose variance is 0, have no standardized change
  e <- pm_edges(plot_cfa_mi(pm_fit("variance"), y = "epc")[[1]])
  ref <- pm_lavaan(pm_fit("variance"))[rownames(e), ]
  expect_true(anyNA(ref$sepc.all))
  expect_identical(e$hidden, is.na(ref$sepc.all))
  expect_false(any(c(e$label, e$epc_label) %in% "NA"))
})

test_that("each group has its own indices, on one scale, in separate diagrams and in tabs", {
  skip_on_cran()
  sep  <- pm_plot("groups", p_adjust = "BH")
  tabs <- pm_plot("groups", p_adjust = "BH", groups = "tabs")
  expect_length(tabs, 1)
  all <- pm_lavaan(pm_fit("groups"))$index
  data <- tabs[[1]]$jsHooks$render[[4]]$data
  for (g in 1:2) {
    ref <- pm_lavaan(pm_fit("groups"), group = g)
    e <- pm_edges(sep[[g]])
    expect_setequal(rownames(e), rownames(ref))
    expect_equal(e[rownames(ref), "width"], 1 + 4 * (ref$index - min(all)) / diff(range(all)))
    expect_match(e$title, paste0("Group: ", data[[g]]$label), fixed = TRUE)
    tab <- as.data.frame(lapply(data[[g]]$edges, unclass), check.names = FALSE)
    expect_equal(pm_edges(tab)[rownames(e), ], e, ignore_attr = TRUE)
  }
})

test_that("the nodes and the lines of the model are those of plot_cfa()", {
  skip_on_cran()
  for (args in list(list(variances = "nodes", intercepts = TRUE), list(layout = "auto"),
                    list(covariances = FALSE, colors = c("blue", "red")))) {
    with    <- do.call(pm_plot, c("sem", args))[[1]]
    without <- do.call(plot_cfa, c(list(pm_fit("sem")), args))[[1]]
    expect_identical(with$x$nodes, without$x$nodes)
    expect_identical(with$x$main, without$x$main)
    e0 <- as.data.frame(without$x$edges)
    e1 <- as.data.frame(with$x$edges)
    e1 <- e1[!e1$layer %in% "mi", ]
    # Only the hidden helper edges have no layer
    expect_identical(is.na(e1$layer), e1$hidden)
    same <- setdiff(names(e0), "smooth")
    expect_equal(e1[same], e0[same], ignore_attr = TRUE)
  }
  # `covariances` is about the model only
  expect_true("~~" %in% pm_edges(with)$op)
  expect_false("~~" %in% pm_edges(with, "model")$op)
})

test_that("several lines between the same variables do not coincide", {
  middle <- function(e, n) {
    p <- .edge_points(e, n[e$from, c("x", "y")], n[e$to, c("x", "y")])
    p[p$t == 0.5, c("x", "y")]
  }
  for (direction in c("down", "right")) {
    w <- pm_plot("sem", direction = direction)[[1]]
    n <- as.data.frame(w$x$nodes)
    rownames(n) <- n$id
    e <- pm_edges(w, c("mi", "model"))
    m <- middle(e, n)
    pairs <- split(seq_len(nrow(e)), paste(pmin(e$from, e$to), pmax(e$from, e$to)))
    pairs <- pairs[lengths(pairs) > 1L]
    # A fixed loading, covariance and regression; three lines of a pair without a path
    expect_true(all(c("speed x8", "x1 x7", "ageyr x2", "ageyr visual") %in% names(pairs)))
    apart <- vapply(pairs, function(i) {
      length <- sqrt(diff(n[unlist(e[i[1], c("from", "to")]), "x"])^2 +
                       diff(n[unlist(e[i[1], c("from", "to")]), "y"])^2)
      min(stats::dist(m[i, ])) / length
    }, numeric(1))
    expect_gt(min(apart), 0.05)
    # The model keeps its lines
    expect_identical(e$smooth.roundness[e$layer == "model" & e$op == "=~"], rep(0, 6))
  }
})

test_that("lines avoid the curves that vis.js draws in the other layouts", {
  # diagonalCross from (0, 0) to (100, 0): the control point is (50, -50), an arc of the height 0.5
  bend <- .edge_bends(data.frame(smooth = c(TRUE, FALSE)), data.frame(x = c(0, 0), y = 0),
                      data.frame(x = c(100, 100), y = 0))
  expect_equal(.bend_height(bend), c(0.5, 0), tolerance = 1e-3)
  e <- pm_edges(pm_plot("sem", layout = "auto")[[1]], c("mi", "model"))
  expect_identical(unique(e$smooth.type[e$layer == "model" & e$op == "~~"]), "diagonalCross")
  expect_true(all(e$smooth.type[e$layer == "mi"] %in% c("curvedCW", "curvedCCW")))
})

test_that("covariances connect the residuals of their variables", {
  skip_on_cran()
  w <- pm_plot("cfa", op = c("=~", "~~"), variances = "nodes")[[1]]
  n <- as.data.frame(w$x$nodes)
  owner <- stats::setNames(n$attached_to, n$id)
  e <- pm_edges(w)
  cov <- e[e$op == "~~", ]
  expect_false(anyNA(owner[c(cov$from, cov$to)]))
  ref <- pm_lavaan(pm_fit("cfa"))
  expect_setequal(paste(owner[cov$from], "~~", owner[cov$to]), rownames(ref)[ref$op == "~~"])
  expect_true(all(is.na(owner[c(e$from, e$to)[rep(e$op == "=~", 2)]])))
})

test_that("without a chi-square distribution there are no tests", {
  skip_on_cran()
  fit <- .fit_hs_cont(estimator = "ULS", se = "none", test = "none", meanstructure = TRUE)
  expect_warning(w <- plot_cfa_mi(fit), "chi-square")
  e <- pm_edges(w[[1]])
  expect_identical(unique(e$color.opacity), 0.5)
  expect_true(all(is.na(e$label)) && all(is.na(e$significant)))
  expect_false(pm_data(w[[1]])$tests)
  expect_match(pm_data(w[[1]])$caption, "No tests")
})

test_that("the caption explains the lines and names what is significant but not drawn", {
  caption <- function(...) pm_data(pm_plot(...)[[1]])$caption
  text <- caption("cfa")
  expect_match(text, "scaled modification index", fixed = TRUE)
  expect_match(text, "Opaque lines with a value: <i>p</i> &lt; 0.05 after the Holm correction for 54 tests",
               fixed = TRUE)
  expect_match(text, "Tooltips: MI", fixed = TRUE)
  expect_no_match(text, "not drawn")

  # What `op` selected: the lines and the tests
  expect_no_match(text, "included")
  loadings <- caption("cfa", op = "=~")
  expect_match(loadings, "if it were free; only loadings (=~) are included. Width", fixed = TRUE)
  expect_match(loadings, "correction for 18 tests", fixed = TRUE)
  expect_match(caption("cfa", op = c("~~", "=~", "~~")),
               "; only loadings (=~) and covariances (~~) are included.", fixed = TRUE)

  ref <- lavaan::modindices(pm_fit("variance"))
  mi  <- ref$mi[ref$lhs == "x1" & ref$rhs == "x1"]
  expect_match(caption("variance"), sprintf("not drawn as a line: x1 ~~ x1 (MI = %.2f)", mi), fixed = TRUE)
  expect_false("x1 ~~ x1" %in% rownames(pm_edges(pm_plot("variance")[[1]])))

  # By group; labels are text, not HTML
  tab <- modification_indices(pm_fit("variance"))
  tab <- rbind(cbind(tab, group = "a <b>"), cbind(tab, group = "c"))
  text <- function(op) .mi_layer(tab, "mi", op, "holm", 0.95)$data$caption
  expect_match(text(NULL), "a &lt;b&gt;: x1 ~~ x1 (MI", fixed = TRUE)
  expect_match(text(c("|", "~", "=~")), "only loadings (=~), regressions (~) and thresholds (|) are", fixed = TRUE)
  expect_identical(text(.mi_operators), text(NULL))
})

test_that("a layout can contain lines of the indices", {
  edges <- data.frame(edge = c("x7 ~~ x1", "x7~~x1 [MI]", "visual =~ x9", "speed ~ visual"),
                      curvature = c(0.1, 0.2, 0.3, 0.4))
  w <- plot_cfa_mi(pm_fit("sem"), layout = list(type = "tree", edges = edges), export = TRUE)[[1]]
  edits <- w$jsHooks$render[[2]]$data$edits
  # x1 ~~ x7 is in the model with the value 0: without the mark, it is the line of the model. A
  # covariance in the other order bends to the other side.
  expect_identical(vapply(edits, function(e) paste(e$from, e$op, e$to, e$layer), ""),
                   c("x1 ~~ x7 ", "x1 ~~ x7 mi", "visual =~ x9 mi", "visual ~ speed "))
  expect_equal(vapply(edits, `[[`, 0, "curvature"), c(-0.1, -0.2, 0.3, 0.4))
  # The code of the buttons gets the names that need the mark
  both <- c(w$jsHooks$render[[length(w$jsHooks$render)]]$data$both)
  expect_setequal(both, c("x1 ~~ x7", "x2 ~ ageyr", "speed =~ x7", "speed =~ x8"))

  skip_on_cran()
  expect_warning(plot_cfa(pm_fit("sem"), layout = list(edges = edges)),
                 "ignored: x7~~x1 [MI], visual =~ x9", fixed = TRUE)
  expect_error(plot_cfa_mi(pm_fit("sem"), layout = list(edges = edges[c(2, 2), ])), "more than one row")
})

test_that("arguments of plot_cfa() keep their defaults, and wrong ones are errors", {
  defaults <- as.list(formals(plot_cfa))
  expect_identical(as.list(formals(.plot_cfa))[names(defaults)], defaults)
  fit <- pm_fit("cfa")
  expect_error(plot_cfa_mi(fit, laout = "circle"), "Unknown argument: `laout`")
  expect_error(plot_cfa_mi(fit, "mi", NULL, "holm", 0.95, 0.1, "std.all"), "must have names")
  expect_error(plot_cfa_mi(fit, y = "power"), "should be one of")
  expect_error(plot_cfa_mi(structure(list(), class = c("blavaan", "lavaan"))), "blavaan")
  expect_error(plot_cfa_mi(.fit_cont()), "nothing to plot")
  expect_warning(plot_cfa_mi(fit, layout = "circle", direction = "up"), "`direction` is ignored")
  # Rows, but none of them is a line
  skip_on_cran()
  mean0 <- .fit_hs_cont("f =~ x1 + x2 + x3 + x4\n x1 ~ 0*1", meanstructure = TRUE)
  expect_error(plot_cfa_mi(mean0, op = "~1"), "can be drawn as a line")
})
