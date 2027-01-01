# plot_cfa_mi(): lines of the modification indices and view of the constraints, read from the data of
# the widget. What the controls do needs a browser; here only the data that they use are checked.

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
      variance = .fit_hs_cont("f =~ x1 + x2 + x3 + x4\n x1 ~~ 0*x1", meanstructure = TRUE),
      equal = .fit_hs_cont(group = "school", group.equal = c("loadings", "intercepts")),
      # Sets of two and of three parameters in one group; the regression runs against its line
      sets = .fit_hs_cont("visual =~ x1 + a*x2 + a*x3
                           speed  =~ x7 + x8 + x9
                           speed ~ b*visual + b*ageyr
                           x1 ~~ c*x1\n x2 ~~ c*x2\n x3 ~~ c*x3", meanstructure = TRUE)
    )
  }
  pm_cache[[name]]
}
pm_plot <- function(name, ...) {
  key <- paste(c(name, deparse(list(...))), collapse = " ")
  if (is.null(pm_cache[[key]])) pm_cache[[key]] <- pm_quiet(plot_cfa_mi(pm_fit(name), ...))
  pm_cache[[key]]
}
# Without the warning of lavaan that modindices() leaves out equality constraints
pm_quiet <- function(x) {
  withCallingHandlers(x, warning = function(w) {
    if (grepl("ignores equality constraints", conditionMessage(w))) invokeRestart("muffleWarning")
  })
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
  # Only the browser makes lines dashed: those of the model without results
  expect_false("dashes" %in% names(e))
  # The values of the other statistic, which the browser needs
  expect_equal(e$epc_width, .rescale(abs(ref$sepc.all), c(1, 5)))
  epc <- sub("-", "\u2013", sub("-0.00", "0.00", sprintf("%.2f", ref$sepc.all), fixed = TRUE))
  expect_identical(e$epc_label, ifelse(yes, epc, NA))
  # The values of the other lines, which it shows only on request
  expect_identical(e$mi_weak_label, ifelse(yes, NA, sprintf("%.2f", ref$index)))
  expect_identical(e$epc_weak_label, ifelse(yes, NA, epc))
  expect_match(e["visual =~ x9", "title"], sprintf("<b>visual =~ x9</b><br>MI\u00a0=\u00a0%.2f", ref["visual =~ x9", "mi"]), fixed = TRUE)
  # Pale lines are below those of the model, significant ones above
  order <- rle(ifelse(is.na(pm_plot("cfa")[[1]]$x$edges$significant), "model",
                      pm_plot("cfa")[[1]]$x$edges$significant))$values
  expect_identical(order, c("FALSE", "model", "TRUE"))
})

test_that("in a tree to the right, added lines end at the sides of the boxes too", {
  skip_on_cran()
  w <- pm_plot("cfa", direction = "right", variances = "loops")[[1]]
  e <- pm_edges(w, c("mi", "model"))
  e_loops <- e[e$from == e$to, ]
  e <- e[e$from != e$to, ]
  between_items <- e$op == "~~" & grepl("^x", e$from)
  expect_identical(e$side_end, ifelse(e$op == "=~", "to", ifelse(between_items, "both", NA)))
  expect_true(all(c("mi", "model") %in% e$layer[e$side_end %in% "to"]))
  expect_true("mi" %in% e$layer[e$side_end %in% "both"])
  # The loops of the items make room for the added arcs
  items <- grepl("^x", e_loops$from)
  expect_equal(abs(sin(e_loops$selfReference.angle)), as.numeric(items))
})

test_that("y = \"epc\" starts with the standardized change", {
  skip_on_cran()
  mi  <- pm_edges(pm_plot("cfa")[[1]])
  epc <- pm_edges(pm_plot("cfa", y = "epc")[[1]])
  expect_identical(epc$width, mi$epc_width)
  expect_identical(epc$label, mi$epc_label)
  expect_identical(pm_data(pm_plot("cfa", y = "epc")[[1]])$y, "epc")
  # Another number of decimal places, and covariances without the zero before the point
  other <- pm_edges(pm_plot("cfa", digits = 3, drop_leading_zero = "~~")[[1]])
  ref <- pm_lavaan(pm_fit("cfa"))[rownames(other), ]
  value <- sub("-", "\u2013", sub("-0.000", "0.000", sprintf("%.3f", ref$sepc.all), fixed = TRUE))
  value <- ifelse(ref$op == "~~", sub("0.", ".", value, fixed = TRUE), value)
  expect_identical(dplyr::coalesce(other$epc_label, other$epc_weak_label), value)
  expect_match(other["visual =~ x9", "title"], sprintf("MI\u00a0=\u00a0%.3f", ref["visual =~ x9", "mi"]), fixed = TRUE)
  # Covariances with x1, whose variance is 0, have no standardized change
  e <- pm_edges(plot_cfa_mi(pm_fit("variance"), y = "epc")[[1]])
  ref <- pm_lavaan(pm_fit("variance"))[rownames(e), ]
  expect_true(anyNA(ref$sepc.all))
  expect_identical(e$hidden, is.na(ref$sepc.all))
  expect_false(any(c(e$label, e$epc_label, e$epc_weak_label) %in% "NA"))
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
  # The text below the view of the constraints names the nodes with estimates
  numbers <- function(...) pm_data(pm_plot("equal", variances = "nodes", intercepts = TRUE, ...)[[1]])$constraints$caption
  expect_match(numbers(), "Numbers in circles: estimates", fixed = TRUE)
  expect_match(numbers(value_place = "node"), "Numbers in circles and triangles: estimates", fixed = TRUE)
  expect_no_match(numbers(value_place = "line"), "Numbers in")
  # `covariances` is about the model only
  expect_true("~~" %in% pm_edges(with)$op)
  expect_false("~~" %in% pm_edges(with, "model")$op)
})

test_that("stars, intervals and their level are those of plot_cfa(), only for the model", {
  skip_on_cran()
  mi <- pm_plot("equal", ci = TRUE, stars = TRUE, level = 0.9, scale_lines = "none")[[1]]
  e  <- pm_edges(mi, "model")
  ref <- as.data.frame(plot_cfa(pm_fit("equal"), ci = TRUE, stars = TRUE, level = 0.9,
                                scale_lines = "none")[[1]]$x$edges)
  expect_identical(e[c("label", "title", "width")], ref[!ref$hidden, c("label", "title", "width")],
                   ignore_attr = TRUE)
  # The added lines and the view of the constraints have neither
  plain <- pm_edges(pm_plot("equal", level = 0.9)[[1]])
  expect_identical(pm_edges(mi)[names(plain)], plain)
  expect_no_match(stats::na.omit(e$ct_label), "[*[]")
  expect_match(pm_data(mi)$caption, "<br>Values of the model: \\* .* 90% confidence interval$")
  expect_no_match(pm_data(mi)$constraints$caption, "Brackets")
  # Size and angle of the values are those of all lines
  w <- pm_plot("cfa", value_size = 18, value_angle = "along", grid = c(step = 10))[[1]]
  expect_identical(unique(as.data.frame(w$x$edges)$font.size), 18)
  expect_identical(w$jsHooks$render[[2]]$data$values$value_angle, "along")
  expect_identical(w$jsHooks$render[[2]]$data$grid$step, 10)
})

test_that("alpha sets the significance in both views and leaves the intervals", {
  skip_on_cran()
  strict <- pm_plot("equal", ci = TRUE, intercepts = TRUE, alpha = 0.001)[[1]]
  usual  <- pm_plot("equal", ci = TRUE, intercepts = TRUE)[[1]]
  look <- c("label", "title", "width")
  expect_identical(pm_edges(strict, "model")[look], pm_edges(usual, "model")[look])
  mi <- pm_quiet(modification_indices(pm_fit("equal"), alpha = 0.001))
  mi <- mi[mi$group == "Pasteur" & mi$lhs != mi$rhs & mi$op != "~1", ]
  e  <- pm_edges(strict)[paste(mi$lhs, mi$op, mi$rhs), ]
  expect_identical(e$significant, mi$p_adjusted < 0.001)
  power <- sub(".*power\u00a0=\u00a0([0-9.]+).*", "\\1", e$title)
  expect_identical(power, sprintf("%.2f", mi$power))
  # The same for the sets of equal parameters, of which one line each is in this group
  yes <- function(w) sum(pm_edges(w, "model")$ct_significant, na.rm = TRUE)
  p <- constraint_tests(pm_fit("equal"))$p_adjusted
  expect_identical(c(yes(strict), yes(usual)), c(sum(p < 0.001), sum(p < 0.05)))
  expect_lt(yes(strict), yes(usual))
  for (text in list(pm_data(strict)$caption, pm_data(strict)$constraints$caption)) {
    expect_match(text, "<i>p</i> (&lt;|>=) 0.001 after")
  }
  expect_match(pm_data(strict)$caption, "95% confidence interval$")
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
  # With a curvature above 1, the next line is further out
  e <- data.frame(from = "a", to = "b", op = c("~", "~~"))
  model <- data.frame(from = "a", to = "b", bend = 2)
  expect_equal(.mi_bends(e, c(0, 2), c(TRUE, TRUE), model), c(0, 2.2))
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

test_that("with node_style, the lines end at the same nodes and pass beside wide boxes", {
  skip_on_cran()
  draw <- function(...) pm_plot("equal", op = c("=~", "~~"), variances = "nodes", ...)[[1]]
  boxes <- draw(node_style = list(residual = list(shape = "box", width = 60)))
  ends  <- c("from", "to", "op", "mi_label")
  expect_identical(pm_edges(boxes)[ends], pm_edges(draw())[ends])
  expect_match(pm_data(boxes)$constraints$caption, "Numbers in boxes")
  expect_match(pm_data(draw())$constraints$caption, "Numbers in circles")

  # An arc reaches half the height of its control point, measured from the sides of the boxes, whatever their width is
  reach <- function(...) {
    w <- pm_plot("cfa", direction = "right", ...)[[1]]
    e <- pm_edges(w)
    n <- as.data.frame(w$x$nodes)
    e <- e[e$op == "~~" & e$from %in% n$id[!n$latent], ]
    y <- function(id) n$y[match(id, n$id)]
    .bend_height(e$smooth.roundness) * abs(y(e$to) - y(e$from)) / 2
  }
  wide <- reach(node_style = list(observed = list(width = 300)))
  expect_equal(wide, reach())
})

test_that("without a chi-square distribution there are no tests", {
  skip_on_cran()
  fit <- .fit_hs_cont(estimator = "ULS", se = "none", test = "none", meanstructure = TRUE)
  expect_warning(w <- plot_cfa_mi(fit), "chi-square")
  e <- pm_edges(w[[1]])
  expect_identical(unique(e$color.opacity), 0.5)
  expect_true(all(is.na(e[c("label", "mi_weak_label", "epc_weak_label", "significant")])))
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
  text <- function(op) .mi_layer(tab, "mi", op, "holm", 0.95, 0.05)$data$caption
  expect_match(text(NULL), "a &lt;b&gt;: x1 ~~ x1 (MI", fixed = TRUE)
  expect_match(text(c("|", "~", "=~")), "only loadings (=~), regressions (~) and thresholds (|) are", fixed = TRUE)
  expect_identical(text(.mi_operators), text(NULL))
})

test_that("a layout can contain lines of the indices", {
  edges <- data.frame(edge = c("x7 ~~ x1", "x7~~x1 [MI]", "visual =~ x9", "speed ~ visual"),
                      curvature = c(0.1, 0.2, 0.3, 0.4), color = c(NA, "red", "blue", NA))
  w <- plot_cfa_mi(pm_fit("sem"), layout = list(type = "tree", edges = edges))[[1]]
  edits <- w$jsHooks$render[[2]]$data$edits
  # x1 ~~ x7 is in the model with the value 0: without the mark, it is the line of the model. A
  # covariance in the other order bends to the other side.
  expect_identical(vapply(edits, function(e) paste(e$from, e$op, e$to, e$layer), ""),
                   c("x1 ~~ x7 ", "x1 ~~ x7 mi", "visual =~ x9 mi", "visual ~ speed "))
  expect_equal(vapply(edits, `[[`, 0, "curvature"), c(-0.1, -0.2, 0.3, 0.4))
  expect_identical(lapply(edits, `[[`, "color"), list(NULL, "#FF0000", "#0000FF", NULL))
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
  expect_error(plot_cfa_mi(fit, "mi", NULL, "holm", 0.95, 0.05, 0.1, TRUE, "std.all"), "must have names")
  expect_error(plot_cfa_mi(fit, constraints = "no"), "must be TRUE or FALSE")
  expect_error(plot_cfa_mi(fit, y = "power"), "should be one of")
  expect_error(plot_cfa_mi(structure(list(), class = c("blavaan", "lavaan"))), "blavaan")
  expect_error(plot_cfa_mi(.fit_cont()), "nothing to plot")
  expect_warning(plot_cfa_mi(fit, layout = "circle", direction = "up"), "`direction` is ignored")
  # Rows, but none of them is a line
  skip_on_cran()
  mean0 <- .fit_hs_cont("f =~ x1 + x2 + x3 + x4\n x1 ~ 0*1", meanstructure = TRUE)
  expect_error(plot_cfa_mi(mean0, op = "~1"), "can be drawn as a line")
})

# ---- Equality constraints ------------------------------------------------------------------------

# One row per parameter of a tested set from the public table: names of the edges ("from op to"), group,
# difference, statistic and corrected p-value. For sets of one parameter in several groups.
pm_epv <- function(tab) {
  do.call(rbind, lapply(seq_len(nrow(tab)), function(i) {
    x <- tab[i, ]
    from <- if (x$op == "~1") paste0("intercept:", x$lhs) else x$lhs
    data.frame(edge = paste(from, x$op, if (x$op == "~1") x$lhs else x$rhs), group = names(x$epv[[1]]),
               expected = unname(x$epv[[1]]), diff = unname(x$epv[[1]]) - x$est, x2 = x$x2, p = x$p_adjusted)
  }))
}

test_that("the constraints have the values, signs and tests of constraint_tests() in each group", {
  ref  <- pm_epv(constraint_tests(pm_fit("equal")))
  tabs <- pm_plot("equal", intercepts = TRUE, groups = "tabs")[[1]]
  sep  <- pm_plot("equal", intercepts = TRUE)
  data <- tabs$jsHooks$render[[4]]$data
  signs <- character()
  for (g in 1:2) {
    r <- ref[ref$group == data[[g]]$label, ]
    e <- pm_edges(as.data.frame(lapply(data[[g]]$edges, unclass), check.names = FALSE), "model")
    expect_setequal(rownames(e)[!is.na(e$ct_width)], r$edge)
    # The markers and covariances of the factors belong to no set
    expect_true(all(is.na(e[c("visual =~ x1", "visual ~~ speed"), c("ct_title", "ct_color", "ct_label")])))
    e <- e[r$edge, ]
    yes <- r$p < 0.05
    expect_true(any(yes) && any(!yes))
    expect_identical(e$ct_significant, yes)
    expect_identical(e$ct_opacity, ifelse(yes, 1, 0.35))
    expect_identical(e$ct_color, ifelse(r$diff < 0, "#F8766D", "#00BFC4"))
    # One scale for both groups, from 1 for a statistic of zero
    expect_equal(e$ct_width, 1 + 4 * r$x2 / max(ref$x2))
    value <- sub("-", "\u2013", sprintf("%+#.3g", r$diff))
    expect_identical(e$ct_label, ifelse(yes, value, NA))
    expect_identical(e$ct_weak_label, ifelse(yes, NA, value))
    expect_match(e["intercept:x3 ~1 x3", "ct_title"], fixed = TRUE, sprintf(
      "<b>x3 ~1</b><br>Group: %s<br>common\u00a0=\u00a0%.2f, expected\u00a0=\u00a0%.2f, diff.\u00a0=\u00a0%s",
      data[[g]]$label, with(r[r$edge == "intercept:x3 ~1 x3", ], expected - diff),
      r$expected[r$edge == "intercept:x3 ~1 x3"], sub("+", "", value[r$edge == "intercept:x3 ~1 x3"], fixed = TRUE)
    ))
    # Separate diagrams have the same lines
    other <- pm_edges(sep[[g]], "model")[r$edge, ]
    columns <- grep("^ct_", names(e), value = TRUE)
    expect_equal(other[columns], e[columns], ignore_attr = TRUE)
    signs <- c(signs, e["intercept:x3 ~1 x3", "ct_color"])
  }
  expect_length(unique(signs), 2)
  # The browser replaces this beginning of the heading, because the values are no estimates
  expect_match(data[[1]]$title, "^Raw estimates, ")
  expect_match(.js_mi(), "^(Raw estimates|Standardized", fixed = TRUE)
})

test_that("sets in one group and of different size: names, conversion, and variances in both forms", {
  skip_on_cran()
  tab  <- constraint_tests(pm_fit("sets"))
  df1  <- stats::qchisq(tab$p_value, 1, lower.tail = FALSE)
  row  <- c(a = which(tab$op == "=~"), b = which(tab$op == "~"), c = which(tab$op == "~~"))
  expect_identical(tab$df[row], c(1L, 1L, 2L))
  width <- 1 + 4 * df1 / max(df1)
  for (variances in c("nodes", "loops")) {
    w <- pm_plot("sets", variances = variances)[[1]]
    e <- pm_edges(w, "model")
    loops <- if (variances == "nodes") paste0("residual:x", 1:3, " residual x", 1:3) else paste0("x", 1:3, " ~~ x", 1:3)
    lines <- c("visual =~ x2", "visual =~ x3", "visual ~ speed", "ageyr ~ speed", loops)
    expect_setequal(rownames(e)[!is.na(e$ct_width)], lines)
    expect_equal(e[lines, "ct_width"], width[row[c("a", "a", "b", "b", "c", "c", "c")]])
    diff <- unlist(lapply(row, function(i) tab$epv[[i]] - tab$est[i]))
    expect_identical(e[lines, "ct_color"], unname(ifelse(diff < 0, "#F8766D", "#00BFC4")))
  }
  expect_match(e["x1 ~~ x1", "ct_title"], "Held equal: x1 ~~ x1, x2 ~~ x2, x3 ~~ x3<br>", fixed = TRUE)
  expect_match(e["x1 ~~ x1", "ct_title"], sprintf("\u03c7\u00b2\u00a0=\u00a0%.2f, <i>df</i>\u00a0=\u00a02", tab$x2[row["c"]]), fixed = TRUE)
  expect_match(e["x1 ~~ x1", "ct_title"], sprintf("1-<i>df</i>\u00a0\u03c7\u00b2\u00a0=\u00a0%.2f", df1[row["c"]]), fixed = TRUE)
  expect_match(pm_data(w)$constraints$caption, "score statistic, converted to 1 df (same <i>p</i>-value)", fixed = TRUE)
  expect_no_match(pm_data(pm_plot("equal")[[1]])$constraints$caption, "converted")
})

test_that("the caption names what is significant but not drawn", {
  skip_on_cran()
  tab  <- constraint_tests(pm_fit("equal"))
  text <- pm_data(pm_plot("equal")[[1]])$constraints$caption
  yes  <- which(tab$p_adjusted < 0.05)
  expect_identical(unique(tab$op[yes]), "~1")
  expect_match(text, paste0("not drawn as a line: ", paste0(
    tab$lhs[yes], " ~1 (\u03c7\u00b2 = ", sprintf("%.2f", tab$x2[yes]), ")", collapse = "; "
  )), fixed = TRUE)
  expect_match(text, "Pale lines: <i>p</i> >= 0.05 after the Holm correction for 15 tests.", fixed = TRUE)
  # Without a significant line too: its value can be shown
  expect_match(text, "Value: expected minus common, in the units of the variables. Gray dashed lines: all other", fixed = TRUE)
  expect_no_match(pm_data(pm_plot("equal", intercepts = TRUE, groups = "tabs")[[1]])$constraints$caption, "not drawn")

  # Thresholds never have a line. One of x2 differs between the schools.
  d <- .hs_cont()[c("x1", "x2", "x3", "x4", "school")]
  d[1:4] <- lapply(d[1:4], function(x) as.integer(cut(rank(x), 4)))
  d$x2[d$x2 == 2 & d$school == "Pasteur" & seq_len(nrow(d)) %% 5 > 0] <- 3L
  fit <- lavaan::cfa("f =~ x1 + x2 + x3 + x4", d, ordered = TRUE, group = "school",
                     group.equal = c("loadings", "thresholds"))
  tab <- pm_quiet(constraint_tests(fit))
  yes <- which(tab$p_adjusted < 0.05)
  expect_true(all(tab$op[yes] == "|") && "x2" %in% tab$lhs[yes])
  text <- pm_data(pm_quiet(plot_cfa_mi(fit))[[1]])$constraints$caption
  expect_match(text, sprintf("not drawn as a line: %s | %s (", tab$lhs[yes[1]], tab$rhs[yes[1]]), fixed = TRUE)
})

test_that("without indices to draw, the view of the constraints remains, and the reverse", {
  skip_on_cran()
  data <- function(...) pm_data(pm_quiet(plot_cfa_mi(pm_fit("equal"), ...))[[1]])
  # `op` applies to both
  only <- data(op = "~1", intercepts = TRUE)
  expect_false(only$constraints$index)
  expect_match(only$caption, "No modification index can be drawn")
  expect_match(only$constraints$caption, "only intercepts (~1) are included", fixed = TRUE)
  expect_match(only$constraints$caption, "for 9 tests", fixed = TRUE)
  expect_null(data(op = "~~")$constraints)
  expect_error(data(op = "|"), "nothing to plot")
  # Tests, but no line with one
  expect_match(data(op = c("~1", "~~"))$constraints$caption, "^No line of this diagram.*Significant: <i>p</i> &lt; 0.05")
})

test_that("without constraints, or with constraints = FALSE, only the indices are drawn", {
  skip_on_cran()
  # `constraints` is silent where there are none
  expect_no_warning(w <- plot_cfa_mi(pm_fit("cfa")))
  expect_identical(w[[1]]$x$edges, plot_cfa_mi(pm_fit("cfa"), constraints = FALSE)[[1]]$x$edges)
  expect_named(pm_data(w[[1]]), c("y", "tests", "caption"))
  off <- pm_quiet(plot_cfa_mi(pm_fit("equal"), constraints = FALSE))[[1]]
  expect_named(pm_data(off), c("y", "tests", "caption"))
  # The view changes nothing else
  on <- pm_plot("equal")[[1]]
  expect_false(any(startsWith(names(off$x$edges), "ct_")))
  expect_equal(on$x$edges[names(off$x$edges)], off$x$edges)
  expect_identical(on$x$nodes, off$x$nodes)
  expect_identical(pm_data(on)$caption, pm_data(off)$caption)
  # No argument of plot_cfa() can be taken for it
  expect_false(any(startsWith("constraints", names(formals(plot_cfa)))))
})

test_that("models that constraint_tests() rejects are drawn with a warning", {
  skip_on_cran()
  fit <- .fit_hs_cont("f =~ x1 + a*x2 + a*x3 + b*x4\n b > a", meanstructure = TRUE)
  expect_warning(w <- pm_quiet(plot_cfa_mi(fit)), "cannot be tested.*inequality constraints")
  expect_null(pm_data(w[[1]])$constraints)
  expect_no_warning(pm_quiet(plot_cfa_mi(fit, constraints = FALSE)))
})

test_that("constraints without a chi-square distribution have no tests", {
  skip_on_cran()
  fit <- .fit_hs_cont("f =~ x1 + a*x2 + a*x3 + x4", estimator = "ULS", se = "none", test = "none",
                      meanstructure = TRUE)
  w <- suppressWarnings(plot_cfa_mi(fit))[[1]]
  e <- pm_edges(w, "model")[c("f =~ x2", "f =~ x3"), ]
  expect_identical(e$ct_opacity, c(0.5, 0.5))
  expect_identical(e$ct_width, c(2.5, 2.5))
  expect_true(all(is.na(e[c("ct_label", "ct_weak_label", "ct_significant")])))
  expect_false(pm_data(w)$constraints$tests)
  expect_match(pm_data(w)$constraints$caption, "No tests: the score statistic", fixed = TRUE)
})
