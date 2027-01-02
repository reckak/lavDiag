# plot_cfa(): positions and arcs, read from the data of the widget (w$x$nodes, w$x$edges).
# The y axis of vis.js points down.

# Fits that several tests need, each computed once
pc_cache <- new.env()
pc_fit <- function(name) {
  if (is.null(pc_cache[[name]])) {
    pc_cache[[name]] <- switch(
      name,
      small = .fit_cont(),
      cfa = .fit_hs_cont(paste0(.model_hs_ord, "\n x1 ~~ x3\n x6 ~~ x9"), meanstructure = TRUE),
      second = .fit_hs_cont(paste0(.model_hs_ord, "\n g =~ visual + textual + speed"),
                            meanstructure = TRUE),
      bifactor = .fit_hs_cont("g  =~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8 + x9
                               s1 =~ x1 + x2 + x3
                               s2 =~ x4 + x5 + x6",
                              orthogonal = TRUE, std.lv = TRUE, meanstructure = TRUE),
      mimic = .fit_hs_cont("visual  =~ x1 + x2 + x3
                            textual =~ x4 + x5 + x6
                            textual ~ visual + ageyr
                            visual  ~ grade", meanstructure = TRUE),
      # Exogenous: visual, ageyr. Residual covariance x1 ~~ x7; x2 ~~ ageyr has one residual.
      sem = .fit_hs_cont("visual =~ x1 + x2 + x3
                          speed  =~ x7 + x8 + x9
                          speed ~ visual + ageyr
                          x1 ~~ x7
                          x2 ~~ ageyr", meanstructure = TRUE),
      groups = .fit_hs_cont(group = "school", group.equal = c("loadings", "intercepts")),
      # Different variables in the groups
      unequal = lavaan::cfa("group: 1\n f =~ x1 + x2 + x3
                             group: 2\n f =~ x1 + x2 + x3 + x4",
                            .hs_cont(), group = "school", meanstructure = TRUE),
      # A variance fixed to 0 (single indicator)
      zero = .fit_hs_cont("v =~ x1\n x1 ~~ 0*x1\n f =~ x4 + x5 + x6", meanstructure = TRUE),
      path = lavaan::sem("x1 ~ x2 + x3", .hs_cont(), meanstructure = TRUE),
      # A composite that predicts a factor, and two composites without a factor
      composite = .fit_hs_cont("f <~ x1 + x2 + x3
                                g =~ x4 + x5 + x6
                                g ~ f", meanstructure = TRUE),
      composites = .fit_hs_cont("a <~ x1 + x2 + x3
                                 b <~ x4 + x5 + x6
                                 b ~ a"),
      # No columns for standard errors, tests and intervals
      no_se = .fit_hs_cont("visual =~ x1 + x2 + x3", se = "none", meanstructure = TRUE),
      # Not identified: standard errors only for the fixed parameters
      no_vcov = suppressWarnings(.fit_hs_cont("f <~ x1 + x2 + x3\n f =~ x4 + x5 + x6"))
    )
  }
  pc_cache[[name]]
}

# Diagram of one of these fits; the same call is computed once
pc_plot <- function(name, ...) {
  key <- paste(c(name, deparse(list(...))), collapse = " ")
  if (is.null(pc_cache[[key]])) pc_cache[[key]] <- plot_cfa(pc_fit(name), ...)
  pc_cache[[key]]
}

pc_nodes <- function(w) {
  n <- as.data.frame(w[[1]]$x$nodes)
  rownames(n) <- n$id
  n
}

# Visible edges with the names "from op to"
pc_edges <- function(w) {
  e <- as.data.frame(w[[1]]$x$edges)
  e <- e[!e$hidden, ]
  rownames(e) <- paste(e$from, e$op, e$to)
  e
}

# Side to which an arc bulges, as a unit vector: curvedCW bulges to the left of the way from
# `from` to `to`
pc_side <- function(w, edge) {
  n <- pc_nodes(w)
  e <- pc_edges(w)[edge, ]
  d <- c(n[e$to, "x"] - n[e$from, "x"], n[e$to, "y"] - n[e$from, "y"])
  s <- c(d[2], -d[1]) / sqrt(sum(d^2))
  if (e$smooth.type == "curvedCW") s else -s
}

# Data of the tabs: label, title, nodes and edges of every group
pc_tabs <- function(w) {
  lapply(w[[1]]$jsHooks$render[[4]]$data, function(g) {
    for (k in c("nodes", "edges")) {
      g[[k]] <- as.data.frame(lapply(g[[k]], unclass), check.names = FALSE)
    }
    g
  })
}

pc_items <- paste0("x", 1:9)

test_that("repeated calls give the same positions and leave the random numbers alone", {
  fit <- pc_fit("small")
  set.seed(1)
  before <- .Random.seed
  a <- plot_cfa(fit, layout = "auto")
  expect_identical(.Random.seed, before)
  runif(1)
  b <- plot_cfa(fit, layout = "auto")
  expect_identical(pc_nodes(a), pc_nodes(b))
  expect_true(all(is.finite(c(pc_nodes(a)$x, pc_nodes(a)$y))))
  # Without `curvature`, this layout keeps the plain setting of the edges
  expect_true("smooth" %in% names(a[[1]]$x$edges))

  # No seed is left behind in a session without one
  old <- .Random.seed
  rm(".Random.seed", envir = globalenv())
  on.exit(assign(".Random.seed", old, envir = globalenv()))
  .compute_xy(data.frame(id = c("a", "b")), data.frame(from = "a", to = "b"))
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
})

test_that("the default tree has items in model order below the middle of their factor", {
  n <- pc_nodes(pc_plot("cfa"))
  expect_equal(pc_plot("cfa"), pc_plot("cfa", layout = "tree"))
  # Without latent variables, the default is another layout
  expect_equal(pc_plot("path"), pc_plot("path", layout = "auto"))
  expect_identical(n$id[!n$latent][order(n$x[!n$latent])], pc_items)
  expect_length(unique(n[pc_items, "y"]), 1)
  expect_length(unique(n[c("visual", "textual", "speed"), "y"]), 1)
  expect_lt(n["visual", "y"], n["x1", "y"])
  expect_equal(n["visual", "x"], mean(n[c("x1", "x2", "x3"), "x"]))
  expect_equal(n["speed", "x"], mean(n[c("x7", "x8", "x9"), "x"]))
  # Circles of 100 units for all factors, whatever their label, which gets smaller if it is wide, and boxes of at least
  # 100 x 50. vis.js adds 5 units on each side
  expect_identical(n$widthConstraint.minimum, rep(90, nrow(n)))
  expect_identical(n$heightConstraint.minimum, ifelse(n$latent, NA, 40))
  expect_identical(n$font.size[n$latent], rep(40L, 3))
  expect_identical(.label_font(c("g", "F1", "\u010dtn")), rep(40L, 3))
  # The corners of the letters are 45 away from the middle
  expect_identical(.label_font("MMM"), as.integer(45 / sqrt((1.05 * 3 * 0.84 / 2)^2 + 0.4^2)))
  # Rounded distances keep a row symmetric, and the order with its smallest distances
  expect_equal(.spread(c(-60, -12.5, 12.5, 60), c(50, 50, 50)), c(-75, -25, 25, 75))
  expect_equal(.spread(c(-112.5, 37.5), 100), c(-100, 50))
  expect_equal(.on_grid(c(80, 100, 100.4, 102)), c(100, 100, 100, 125))

  skip_on_cran()
  # All variables of a tree are on the grid, and residuals straight beside or below them too
  for (name in c("cfa", "second", "bifactor", "mimic", "composite")) for (d in c("down", "right")) {
    n <- suppressWarnings(pc_nodes(pc_plot(name, variances = "nodes", direction = d)))
    along <- if (d == "down") "x" else "y"
    at <- n[is.na(n$attached_to) | n[[along]] == n[n$attached_to, along], ]
    expect_equal(c(at$x, at$y) %% 25, rep(0, 2 * nrow(at)), info = paste(name, d))
    # Composites are at the end of the row, above their own indicators
    if (name == "composite") next
    items <- n[grepl("^x[0-9]$", n$id), along]
    expect_equal(sort(items), sort(2 * mean(range(items)) - items), info = paste(name, d))
  }
})

test_that("the tree has rows for higher-order factors and observed predictors", {
  skip_on_cran()
  rows <- function(name) {
    n <- pc_nodes(plot_cfa(pc_fit(name), layout = "tree"))
    expect_false(anyNA(n[c("x", "y")]))
    expect_identical(anyDuplicated(round(n[c("x", "y")], 3)), 0L)
    # Minimum distance within a row
    expect_gt(min(unlist(tapply(n$x, n$y, function(x) diff(sort(x))))), 99)
    # Rows from the top to the bottom, variables from left to right
    unname(lapply(split(n, n$y), function(d) d$id[order(d$x)]))
  }
  expect_identical(rows("second"), list("g", c("visual", "textual", "speed"), pc_items))
  # The middles of g and s2 coincide
  expect_identical(rows("bifactor"), list(c("s1", "g", "s2"), pc_items))
  expect_identical(rows("mimic"),
                   list(c("grade", "ageyr"), c("visual", "textual"), pc_items[1:6]))
})

test_that("the four directions are the same tree, with arcs on the free side", {
  skip_on_cran()
  scale01 <- function(x) (x - min(x)) / diff(range(x))
  trees <- lapply(c(down = "down", up = "up", right = "right", left = "left"), function(d) {
    pc_plot("cfa", layout = "tree", direction = d)
  })
  down <- pc_nodes(trees$down)
  # Along the rows, and from the factors to the items
  along  <- list(up = "x", right = "y", left = "y")
  across <- list(up = -1, right = 1, left = -1)
  for (d in names(along)) {
    n <- pc_nodes(trees[[d]])
    expect_equal(scale01(n[[along[[d]]]]), scale01(down$x))
    expect_equal(scale01(across[[d]] * n[[setdiff(c("x", "y"), along[[d]])]]), scale01(down$y))
  }
  items <- list(down = c(0, 1), up = c(0, -1), right = c(1, 0), left = c(-1, 0))
  for (d in names(items)) {
    expect_equal(pc_side(trees[[d]], "x1 ~~ x3"), items[[d]])
    expect_equal(pc_side(trees[[d]], "visual ~~ speed"), -items[[d]])
  }
})

test_that("in trees to the right and left, loadings and arcs end at the sides of boxes", {
  e <- pc_edges(pc_plot("cfa", layout = "tree", direction = "right"))
  between_items <- e$op == "~~" & grepl("^x", e$from)
  expect_identical(e$side_end, ifelse(e$op == "=~", "to", ifelse(between_items, "both", NA)))
  # Not in the other trees and layouts
  expect_false("side_end" %in% names(pc_edges(pc_plot("cfa"))))
  expect_false("side_end" %in% names(pc_edges(pc_plot("cfa", layout = "circle"))))

  skip_on_cran()
  # The shape counts, not the kind of the variable: factors of the first order as boxes, items as ellipses.
  # Also with a list as `layout`
  e <- pc_edges(plot_cfa(
    pc_fit("second"), direction = "left", layout = list(nodes = data.frame(id = "x1", x = 0, y = 0)),
    node_style = list(latent = list(shape = "box"), observed = list(shape = "ellipse"))
  ))
  expect_identical(e$side_end, ifelse(e$op == "=~" & e$from == "g", "to", NA))
  # Covariances end at the residuals, where there are any
  e <- pc_edges(pc_plot("cfa", direction = "left", variances = "nodes"))
  expect_identical(e$side_end, ifelse(e$op == "=~", "to", NA))
  e <- .add_side_ends(
    data.frame(from = c("a", "a", "a", "residual:b", "a"), op = c("~", "~", "~~", "~~", "~~"),
               to = c("b", "f", "c", "a", "a")),
    data.frame(id = c("a", "b", "c", "f"), shape = c("box", "box", "ellipse", "box"), level = c(0, 0, 0, 1))
  )
  expect_identical(e$side_end, c("both", NA, "from", "to", NA))

  # In R, a loading ends at the side that faces the other end; above or below the box, there is none. An arc ends
  # at the side to which it bulges, a straight line at none
  edges <- data.frame(from = "b", to = "a", op = rep(c("=~", "~~"), each = 4), smooth.enabled = TRUE,
                      smooth.type = rep(c("curvedCW", "curvedCCW"), c(5, 3)), smooth.roundness = c(rep(0.4, 7), 0),
                      side_end = c("to", "to", "to", NA, "both", "both", "from", "both"))
  at <- .side_points(edges, data.frame(x = c(-300, 300, 20, 300, 0, 0, 0, 0), y = 0),
                     data.frame(x = rep(0, 8), y = 100),
                     data.frame(id = c("a", "b"), half_x = 50, drawn_x = c(40, 60)))
  expect_equal(at$end$x, c(-50, 50, 0, 0, 40, -40, 0, 0))
  expect_equal(at$start$x, c(-300, 300, 20, 300, 60, -60, -60, 0))
})

test_that("arcs at the sides of boxes pass beside the other boxes, and longer ones are higher", {
  skip_on_cran()
  widths <- c(40, 150, 40, 90, 40)
  coords <- data.frame(id = letters[1:5], x = 0, y = 80 * (1:5), level = 0, shape = "box", half_x = 50,
                       half_y = 20, drawn_x = widths)
  pairs <- expand.grid(from = letters[1:5], to = letters[1:5], stringsAsFactors = FALSE)
  pairs <- pairs[pairs$from < pairs$to, ]
  for (side in c(1, -1)) {
    a <- coords[match(pairs$from, coords$id), ]
    b <- coords[match(pairs$to, coords$id), ]
    yes <- rep(TRUE, nrow(pairs))
    bend <- .side_bends(pairs, coords, a, b, yes, yes, rep(side, nrow(pairs)))
    a$x <- side * a$drawn_x
    b$x <- side * b$drawn_x
    edges <- data.frame(smooth.enabled = TRUE, smooth.type = if (side > 0) "curvedCW" else "curvedCCW",
                        smooth.roundness = bend)
    p <- .edge_points(edges, a, b)
    p$line <- rep(seq_len(nrow(pairs)), length.out = nrow(p))
    for (k in 1:5) {
      others <- !(pairs$from == letters[k] | pairs$to == letters[k])[p$line]
      expect_false(any(others & side * p$x < widths[k] & abs(p$y - coords$y[k]) < 20))
    }
    # The arcs come to their own boxes from outside
    expect_true(all(side * p$x[p$t == 0.025] > side * a$x))
    expect_true(all(side * p$x[p$t == 0.975] > side * b$x))
  }
  coords$drawn_x <- 40
  one <- data.frame(from = "a", to = letters[2:5])
  yes <- rep(TRUE, 4)
  height <- .bend_height(.side_bends(one, coords, coords[c(1, 1, 1, 1), ], coords[2:5, ], yes, yes, 1 + 0 * (1:4)))
  expect_equal(height * 80 * (1:4) / 2, 14 + 0.175 * 80 * (1:4), tolerance = 1e-3)
})

test_that("loops and intercepts keep clear of the sides where arcs end", {
  skip_on_cran()
  w <- pc_plot("cfa", direction = "right", variances = "loops", intercepts = TRUE)
  e <- pc_edges(w)
  n <- pc_nodes(w)
  items <- paste0("x", 1:9)
  with_arc <- items %in% c("x1", "x3", "x6", "x9")
  angle <- e[paste(items, "~~", items), "selfReference.angle"]
  # In the middle above or below the box, otherwise closer to the free side
  expect_equal(abs(sin(angle[with_arc])), rep(1, 4))
  expect_true(all(cos(angle[!with_arc]) > 0.5))
  slope <- function(id) {
    triangle <- n[n$attached_to %in% id & n$shape == "triangle", ]
    abs(triangle$y - n[id, "y"]) / (triangle$x - n[id, "x"])
  }
  # The arrow meets the border at least 12 units from the middle of the side
  expect_true(all(50 * vapply(items[with_arc], slope, 1) >= 12))
  # Values with an interval fit between two boxes
  n <- pc_nodes(pc_plot("small", direction = "right", variances = "loops", ci = TRUE))
  expect_gte(min(diff(sort(n$y[!n$latent]))), 90)
})

test_that("curvature changes only the covariances of its component", {
  skip_on_cran()
  tree <- function(curvature) {
    e <- pc_edges(pc_plot("mimic", layout = "tree", curvature = curvature))
    stats::setNames(ifelse(e$smooth.enabled, e$smooth.roundness, 0), rownames(e))
  }
  default <- tree(NULL)
  # Covariance of the observed predictors, and a regression within the row of the factors
  # (textual on visual; the names of the edges are "from op to")
  arcs <- c(intersect(c("grade ~~ ageyr", "ageyr ~~ grade"), names(default)), "visual ~ textual")
  expect_equal(unname(default[arcs]), c(0.35, 0.35))
  expect_true(all(default[setdiff(names(default), arcs)] == 0))
  expect_equal(unname(tree(0.6)[arcs]), c(0.6, 0.35))
  expect_equal(unname(tree(0)[arcs]), c(0, 0.35))
  expect_identical(tree(c(factors = 0.6)), default)

  e <- pc_edges(pc_plot("cfa", layout = "tree", curvature = c(residuals = 0.1)))
  expect_equal(e["x1 ~~ x3", "smooth.roundness"], 0.1)
  expect_equal(e["visual ~~ speed", "smooth.roundness"], 0.35)

  # Other layouts: arcs bulge away from the center, the rest keeps its setting
  w <- pc_plot("cfa", layout = "circle", curvature = c(factors = 0.5))
  e <- pc_edges(w)
  n <- pc_nodes(w)
  for (i in rownames(e)[e$op == "~~" & grepl("^[a-z]+$", e$from)]) {
    ends <- unlist(e[i, c("from", "to")])
    middle <- colMeans(n[ends, c("x", "y")]) - colMeans(n[c("x", "y")])
    expect_gt(sum(pc_side(w, i) * middle), 0)
    expect_equal(e[i, "smooth.roundness"], 0.5)
  }
  expect_identical(e["x1 ~~ x3", "smooth.type"], "diagonalCross")
  expect_false(any(e$smooth.enabled[e$op == "=~"]))
})

test_that("arrows of regressions point from the predictor to the outcome", {
  arrows <- function(w) {
    e <- pc_edges(w)
    e <- e[e$op == "~", ]
    expect_identical(unique(e$arrows), "to")
    rownames(e)[order(rownames(e))]
  }
  # Factor on factor and on an observed variable; observed on observed variables
  expect_identical(arrows(pc_plot("sem")), c("ageyr ~ speed", "visual ~ speed"))
  expect_identical(arrows(pc_plot("path")), c("x2 ~ x1", "x3 ~ x1"))
  # The arc in the tree stays on the side without loadings, here above the factors
  w <- pc_plot("sem", layout = "tree")
  expect_equal(pc_side(w, "visual ~ speed"), c(0, -1))
  # The value belongs to the right pair of variables
  est <- lavaan::parameterEstimates(pc_fit("sem"))
  expect_equal(pc_edges(w)["ageyr ~ speed", "est"],
               est$est[est$lhs == "speed" & est$op == "~" & est$rhs == "ageyr"])
})

test_that("arrows point from the indicators of a composite to the composite", {
  fit <- pc_fit("composite")
  for (std in c("none", "std.all")) {
    ref <- if (std == "none") {
      lavaan::parameterEstimates(fit)
    } else {
      dplyr::rename(lavaan::standardizedSolution(fit), est = "est.std")
    }
    ref <- ref[ref$op == "<~", ]
    e <- pc_edges(pc_plot("composite", standardized = std))
    e <- e[paste(ref$rhs, "<~ f"), ]
    expect_equal(e$est, ref$est)
    expect_identical(unique(e$arrows), "to")
    expect_match(e$title[2], paste0("Coef</i> = ", .ci(ref$est, ref$ci.lower, ref$ci.upper)[2]),
                 fixed = TRUE)
    expect_match(e$title[2], paste0("SE</i> = ", .fnum(ref$se[2], digits = 3)), fixed = TRUE)
  }
})

test_that("composites have their indicators next to them in every layout", {
  skip_on_cran()
  # Tree: the indicators above the composite, which stands at their middle
  for (name in c("composite", "no_vcov", "composites")) {
    n <- pc_nodes(suppressWarnings(pc_plot(name)))
    f <- if (name == "composites") "a" else "f"
    expect_equal(n[f, "x"], mean(n[c("x1", "x2", "x3"), "x"]))
    expect_lt(max(n[c("x1", "x2", "x3"), "y"]), n[f, "y"])
  }
  # The factor stays above its items, and two composites have room for their indicators
  n <- pc_nodes(pc_plot("composite"))
  expect_equal(n["g", "x"], mean(n[c("x4", "x5", "x6"), "x"]))
  n <- pc_nodes(suppressWarnings(pc_plot("composites")))
  expect_equal(n["b", "x"], mean(n[c("x4", "x5", "x6"), "x"]))
  expect_equal(diff(n[paste0("x", 1:6), "x"]), rep(150, 5))
  # Arcs run on the side without other arrows: below two composites, but above a factor
  expect_equal(pc_side(suppressWarnings(pc_plot("composites")), "a ~ b"), c(0, 1))
  expect_equal(pc_side(pc_plot("composite"), "f ~ g"), c(0, -1))
  right <- suppressWarnings(pc_plot("composites", direction = "right", variances = "loops", ci = TRUE))
  expect_equal(pc_side(right, "a ~ b"), c(1, 0))

  # Circle: composite, its indicators, factor, its items
  n <- pc_nodes(pc_plot("composite", layout = "circle"))
  clockwise <- n$id[order(atan2(n$x, -n$y) %% (2 * pi))]
  expect_identical(clockwise, c("f", "x1", "x2", "x3", "g", "x4", "x5", "x6"))
  # Other layouts have the arrows too
  arrows <- paste0("x", 1:3, " <~ f")
  expect_true(all(arrows %in% rownames(pc_edges(pc_plot("composite", layout = "auto")))))
})

test_that("a composite and its indicators have variances, not residuals", {
  skip_on_cran()
  w <- pc_plot("composite", variances = "nodes")
  e <- pc_edges(w)
  loop <- e[e$op == "~~" & e$from == e$to, ]
  expect_setequal(loop$from, c("f", "x1", "x2", "x3"))
  expect_setequal(e$to[e$op == "residual"], c("g", "x4", "x5", "x6"))
  # Below the composite, away from the arrows of its indicators
  expect_equal(sin(loop$selfReference.angle[loop$from == "f"]), -1)
  # The variance is that of the weighted sum
  weights <- e[paste0("x", 1:3, " <~ f"), "est"]
  s <- lavaan::lavInspect(pc_fit("composite"), "sampstat")$cov[paste0("x", 1:3), paste0("x", 1:3)]
  expect_equal(loop$est[loop$from == "f"], drop(weights %*% s %*% weights), tolerance = 1e-5)
})

test_that("the tabs contain the arrows of composites", {
  skip_on_cran()
  fit <- .fit_hs_cont("f <~ x1 + x2 + x3\n g =~ x4 + x5 + x6\n g ~ f", group = "school")
  tabs <- pc_tabs(suppressWarnings(plot_cfa(fit, groups = "tabs")))
  ref  <- lavaan::parameterEstimates(fit)
  for (g in 1:2) {
    e <- tabs[[g]]$edges
    expect_equal(e$est[e$op %in% "<~"], ref$est[ref$op == "<~" & ref$group == g])
  }
})

test_that("arcs are symmetric, on the side of their type and higher with more curvature", {
  arcs <- data.frame(smooth.enabled = TRUE,
                     smooth.type = c("curvedCW", "curvedCCW", "curvedCW", "curvedCCW"),
                     smooth.roundness = c(0.35, 0.35, 1, 3))
  # From left to right; the y axis points down
  p <- .edge_points(arcs, data.frame(x = rep(0, 4), y = 0), data.frame(x = rep(100, 4), y = 0))
  p$edge <- rep(1:4, length.out = nrow(p))
  for (i in 1:4) {
    line <- p[p$edge == i, ]
    expect_equal(line$x, 100 - rev(line$x))
    expect_equal(line$y, rev(line$y))
  }
  # The curve reaches half the height of its control point
  middle <- p$y[p$t == 0.5]
  expect_equal(middle, 100 * c(-1, 1, -1, 1) * c(rep(0.675 * sin(0.35 * pi / 2), 2), 1, 3) / 2)
  # Without a jump at 1, and with an inverse
  expect_equal(.bend_height(c(1, 1 + 1e-9)), c(1, 1))
  bends <- c(-2.5, -1, -0.4, 0, 0.7, 1, 1.2)
  expect_equal(.bend_for(.bend_height(bends)), bends)
})

test_that("a table sets the coordinates", {
  fit <- pc_fit("small")
  xy <- data.frame(id = c("c1", "c2", "c3", "F2"), x = c(10, 20, 30, 20), y = c(5, 5, 5, 0),
                   note = "ignored")
  n <- pc_nodes(plot_cfa(fit, layout = xy))
  expect_equal(n[xy$id, c("x", "y")], xy[c("x", "y")], ignore_attr = TRUE)
  expect_false("note" %in% names(n))

  expect_error(plot_cfa(fit, layout = xy[c("id", "x")]), "Missing: y")
  expect_error(plot_cfa(fit, layout = xy[-1, ]), "without coordinates: c1")
  expect_error(plot_cfa(fit, layout = xy[c(1:4, 2), ]), "more than one row for: c2")
  expect_error(plot_cfa(fit, layout = rbind(xy, transform(xy[1, ], id = "zz"))),
               "not in the model: zz")
  expect_error(plot_cfa(fit, layout = transform(xy, x = c(1, 2, NA, 4))), "column x .* finite")
  expect_error(plot_cfa(fit, layout = transform(xy, y = letters[1:4])), "column y .* finite")
})

# Edits that the widget passes to the browser, with the names "from op to"
pc_edits <- function(w) {
  edits <- w[[1]]$jsHooks$render[[2]]$data$edits
  names(edits) <- vapply(edits, function(e) paste(e$from, e$op, e$to), "")
  edits
}

test_that("a list sets positions, curvatures, places of values and angles of loops", {
  before <- pc_nodes(pc_plot("sem", variances = "nodes", intercepts = TRUE))
  layout <- list(
    type  = "tree",
    nodes = data.frame(id = c("speed", "x1", "x2 ~1", "x3 ~~ x3"), x = c(7, 10, 20, 30),
                       y = c(-400, 15, 25, 35)),
    edges = data.frame(
      # A covariance in the order of the model (x1 ~~ x7) and in the other one
      edge = c("x7~~x1", "ageyr ~~ x2", "speed ~ visual", "visual =~ x2", "x1 ~1", "x1 ~~ x1",
               "visual ~~ visual"),
      curvature = c(0.5, NA, 0.4, NA, -0.2, -3, NA),
      skew = c(0.1, NA, -0.2, NA, NA, 1.5, NA),
      label = c(0.2, 0.3, NA, 0.7, NA, NA, NA),
      angle = c(NA, NA, NA, NA, NA, NA, 90),
      from_angle = c(10, NA, 20, NA, NA, NA, NA),
      to_angle = c(-90, NA, NA, 180, NA, NA, NA)
    )
  )
  w <- plot_cfa(pc_fit("sem"), layout = layout, variances = "nodes", intercepts = TRUE)
  n <- pc_nodes(w)
  at <- function(n, id) unname(unlist(n[id, c("x", "y")]))
  expect_equal(at(n, "speed"), c(7, -400))
  expect_equal(at(n, "intercept:x2"), c(20, 25))
  expect_equal(at(n, "residual:x3"), c(30, 35))
  # Attached nodes without a place follow their variable; all others stay
  expect_equal(at(n, "residual:x1") - at(n, "x1"), at(before, "residual:x1") - at(before, "x1"))
  expect_equal(at(n, "x2"), at(before, "x2"))

  edits <- pc_edits(w)
  # The curvature is positive to the left of the way from the start to the end
  expect_equal(edits[["x1 ~~ x7"]][c("curvature", "skew", "label", "from_angle", "to_angle")],
               list(curvature = -0.5, skew = -0.1, label = 0.8, from_angle = -90, to_angle = 10))
  cov <- lavaan::parameterEstimates(pc_fit("sem"))
  first <- cov$lhs[cov$op == "~~" & cov$lhs != cov$rhs & (cov$lhs == "ageyr" | cov$rhs == "ageyr")]
  expect_equal(edits[[grep("^(x2 ~~ ageyr|ageyr ~~ x2)$", names(edits))]]$label,
               if (first == "ageyr") 0.3 else 0.7)
  # From the predictor to the outcome
  expect_equal(edits[["visual ~ speed"]][c("curvature", "skew", "from_angle")],
               list(curvature = 0.4, skew = -0.2, from_angle = 20))
  expect_equal(edits[["visual =~ x2"]][c("label", "to_angle")], list(label = 0.7, to_angle = 180))
  expect_equal(edits[["x1 ~1 x1"]]$curvature, -0.2)
  expect_equal(edits[["x1 residual x1"]][c("curvature", "skew")], list(curvature = -3, skew = 1.5))
  expect_equal(sin(edits[["visual ~~ visual"]]$angle), 1)
  # The edges keep their defaults in the data, which a double click restores
  expect_equal(pc_edges(w), pc_edges(pc_plot("sem", variances = "nodes", intercepts = TRUE)))
})

# Changes of the look of nodes, which the browser applies
pc_override <- function(w) {
  is_override <- vapply(w$jsHooks$render, function(h) identical(c(h$code), .js_override()), NA)
  w$jsHooks$render[[which(is_override)]]$data
}
pc_looks <- function(w, part = "looks") {
  name  <- if (part == "looks") "id" else "name"
  looks <- pc_override(w[[1]])[[part]]
  names(looks) <- vapply(looks, `[[`, "", name)
  lapply(looks, function(look) look[names(look) != name])
}

test_that("a list changes the look of single nodes and lines", {
  skip_on_cran()
  before <- pc_plot("sem", variances = "nodes", intercepts = TRUE)
  layout <- list(
    nodes = data.frame(id = c("x1", "x2 ~~ x2", "x2 ~1", "speed", "x3", "x3 ~~ x3"),
                       x = c(NA, NA, NA, NA, NA, 5), y = c(NA, NA, NA, NA, NA, 300),
                       label = c("a \"b\"\r\n\\c", rep(NA, 5)), shape = c(NA, "box", NA, "circle", NA, NA),
                       width = c(160, NA, 60, NA, 200, NA), height = c(100, NA, NA, 50, NA, NA),
                       font_size = c(NA, 20, 12, NA, NA, NA), font_style = c("bold", rep(NA, 5)), border_width = c(0, NA, NA, NA, NA, NA),
                       fill = c("steelblue4", NA, "#FF000080", NA, NA, NA)),
    edges = data.frame(edge = c("x7 ~~ x1", "visual ~~ visual", "x1 ~~ x1"), label = c(0.2, NA, NA),
                       color = c("red", NA, "blue"), width = c(NA, 3, NA), opacity = c(0, NA, 1),
                       font_size = c(20, NA, NA), font_style = c("italic", NA, "bold"), background = c(0, NA, 0.5),
                       value_angle = c("30", "along", "along"), value = c(NA, FALSE, TRUE))
  )
  w <- plot_cfa(pc_fit("sem"), layout = layout, variances = "nodes", intercepts = TRUE)
  expect_equal(pc_looks(w), list(
    x1 = list(label = "a \"b\"\n\\c", width = 160, height = 100, font_style = "bold", border_width = 0,
              fill = "#36648B"),
    "residual:x2" = list(shape = "box", font_size = 20), "intercept:x2" = list(width = 60, font_size = 12, fill = "#FF0000"),
    speed = list(shape = "circle", height = 50), x3 = list(width = 200)
  ))
  edits <- pc_edits(w)
  look  <- c("label", "color", "opacity", "font_size", "font_style", "background", "value_angle", "width", "value")
  expect_equal(edits[["x1 ~~ x7"]][look[1:7]],
               list(label = 0.8, color = "#FF0000", opacity = 0, font_size = 20, font_style = "italic", background = 0,
                    value_angle = 30))
  # A variance can be a loop or the arrow of a residual, which has no value by default
  expect_equal(edits[["visual ~~ visual"]][c("value_angle", "width", "value")],
               list(value_angle = "along", width = 3, value = FALSE))
  expect_identical(intersect(names(edits[["visual residual visual"]]), look), "width")
  expect_equal(edits[["x1 residual x1"]][intersect(names(edits[["x1 residual x1"]]), look)],
               list(color = "#0000FF", opacity = 1))

  # The global look stays in the data. The gap between a changed variable and what is attached to it stays too
  n <- pc_nodes(w)
  old <- pc_nodes(before)
  expect_identical(n[setdiff(names(n), c("x", "y"))], old[setdiff(names(old), c("x", "y"))])
  offset <- function(n, id, of) unlist(n[id, c("x", "y")]) - unlist(n[of, c("x", "y")])
  gap <- function(n, id, of, half) {
    d <- offset(n, id, of)
    sqrt(sum(d^2)) - min(half / abs(d / sqrt(sum(d^2))))
  }
  for (id in c("residual:x1", "intercept:x1")) {
    expect_equal(gap(n, id, "x1", c(80, 50)), gap(old, id, "x1", c(50, 25)), tolerance = 0.03)
    expect_equal(prop.table(offset(n, id, "x1")), prop.table(offset(old, id, "x1")), tolerance = 0.05)
  }
  # The triangle has 60 units instead of 36.8
  away <- function(n) sqrt(sum(offset(n, "intercept:x2", "x2")^2))
  expect_equal(away(n) - away(old), 11.6, tolerance = 0.1)
  # A given place counts, whatever the sizes are, and all others stay
  expect_equal(unlist(n["residual:x3", c("x", "y")]), c(x = 5, y = 300))
  same <- setdiff(n$id, c("residual:x1", "intercept:x1", "residual:x2", "intercept:x2", "residual:speed",
                          "intercept:x3", "residual:x3"))
  expect_identical(n[same, ], old[same, ])

  # With the values on the lines, and labels in the nodes
  layout <- list(nodes = data.frame(id = c("x1 ~~ x1", "x1 ~1"), label = c("*d*", "2"), font_size = c(NA, 9)),
                 edges = data.frame(edge = c("x1 ~~ x1", "x1 ~1"), label = c(0.3, 0.6), background = 0))
  w <- expect_no_warning(plot_cfa(pc_fit("sem"), layout = layout, variances = "nodes", intercepts = TRUE, value_place = "line"))
  expect_equal(pc_looks(w), list("residual:x1" = list(label = "*d*"), "intercept:x1" = list(label = "2", font_size = 9)))
  expect_equal(pc_edits(w)[["x1 residual x1"]][c("label", "background")], list(label = 0.3, background = 0))
  expect_warning(w <- plot_cfa(pc_fit("sem"), layout = layout, variances = "nodes", intercepts = TRUE, value_place = "node"),
                 "ignored: label of x1 ~~ x1, label of x1 ~1.", fixed = TRUE)
  expect_equal(pc_looks(w), list("intercept:x1" = list(font_size = 9)))
  # Only for the loop that the same variance would be
  expect_named(pc_edits(w), "x1 ~~ x1")

  # Texts that replace values: on lines and in nodes, not those that the diagram does not show or that are the same
  est  <- lavaan::parameterEstimates(pc_fit("sem"))
  same <- sprintf("%.2f ", est$est[est$lhs == "visual" & est$rhs == "x2"])
  values <- data.frame(edge = c("x7~~x1", "x1 ~~ x1", "x1 ~1", "visual =~ x2", "visual =~ x3", "speed ~ visual"),
                       text = c("a\r\n\"b\"", "0.5", "1", same, NA, "*c*"))
  for (place in c("node", "line")) {
    w <- expect_no_warning(plot_cfa(pc_fit("sem"), layout = list(values = values), variances = "nodes", value_place = place))
    expect_equal(pc_looks(w, "texts"), list("x1 ~~ x7" = list(group = "", text = "a\n\"b\""),
                                            "x1 ~~ x1" = list(group = "", text = "0.5"),
                                            "speed ~ visual" = list(group = "", text = "*c*")))
    expect_equal(w[[1]]$x$edges$label, pc_plot("sem", variances = "nodes", value_place = place)[[1]]$x$edges$label)
  }
  # With several groups, each text belongs to one of them
  labels <- lavaan::lavInspect(pc_fit("groups"), "group.label")
  values <- data.frame(edge = "visual =~ x2", group = c(labels, "zz", NA), text = c("one", "two", "three", "four"))
  draw   <- function(values, ...) plot_cfa(pc_fit("groups"), layout = list(values = values), ...)
  expect_warning(expect_warning(w <- draw(values), "ignored: visual =~ x2.", fixed = TRUE), "ignored: visual =~ x2 (group zz)", fixed = TRUE)
  expect_identical(vapply(w, function(w) pc_override(w)$group, ""), labels)
  expect_identical(vapply(pc_override(w[[2]])$texts, `[[`, "", "text"), c("one", "two"))
  expect_null(pc_override(draw(values[1:2, ], groups = "tabs")[[1]])$group)
  expect_error(draw(values[c(1, 1), ]), "more than one row for: visual =~ x2 (group", fixed = TRUE)
})

test_that("text boxes and arrows of a list reach the browser without a change of the model", {
  skip_on_cran()
  fit  <- pc_fit("groups")
  text <- "  \"a\" \\* \u017e\n**b** "
  draw <- function(..., n = 2) plot_cfa(fit, layout = list(texts = data.frame(text = rep(text, n), x = 1:2, y = 0, ...)))
  for (groups in c("separate", "tabs")) {
    plain <- plot_cfa(fit, groups = groups, variances = "nodes")
    texts <- data.frame(text = c(text, "c"), x = 1:2, y = 0, align = c(NA, "right"), fill = c("red", NA), width = c(80, NA))
    arrows <- data.frame(from_x = 0, from_y = 1:2, to_x = 5, to_y = 9, curvature = c(NA, -2), heads = c("both", NA))
    w <- plot_cfa(fit, groups = groups, variances = "nodes", layout = list(texts = texts, arrows = arrows))
    expect_identical(lapply(w, function(w) w$x[c("nodes", "edges")]), lapply(plain, function(w) w$x[c("nodes", "edges")]))
    expect_null(pc_override(plain[[1]])$boxes)
    for (one in w) {
      expect_equal(pc_override(one)$boxes, list(list(text = text, x = 1, y = 0, width = 80, fill = "#FF0000"),
                                                list(text = "c", x = 2, y = 0, align = "right")))
      expect_equal(pc_override(one)$arrows, list(list(from_x = 0, from_y = 1, to_x = 5, to_y = 9, heads = "both"),
                                                 list(from_x = 0, from_y = 2, to_x = 5, to_y = 9, curvature = -2)))
    }
  }
  expect_equal(plot_cfa(fit, layout = list(texts = data.frame())), plot_cfa(fit))
  expect_error(draw(align = "justify"), "align .*\"center\".* row 1, row 2")
  expect_error(draw(width = c(1, 0)), "width .* larger than 0 or NA: row 2")
  expect_error(draw(shape = "circle", width = 50, height = 60), "one size.* row 1, row 2")
  expect_error(draw(id = "a"), "Unknown: id")
  expect_error(plot_cfa(fit, layout = list(texts = data.frame(text = "a", x = 1))), "Missing: y")
  expect_error(plot_cfa(fit, layout = list(texts = data.frame(text = " ", x = 1, y = 1))), "not empty")
  expect_error(plot_cfa(fit, layout = list(texts = data.frame(text = "a", x = NA, y = 1))), "column x .* finite")
  arrow <- function(..., to_y = 3) plot_cfa(fit, layout = list(arrows = data.frame(from_x = 1, from_y = 3, to_x = 1:2, to_y = to_y, ...)))
  expect_error(arrow(), "same place: row 1")
  expect_error(arrow(to_y = Inf), "column to_y .* finite")
  expect_error(arrow(to_y = 5, line_type = "dash"), "line_type .*\"dotted\".* row 1")
  expect_error(arrow(to_y = 5, heads = "left"), "heads .*\"start\"")
  expect_error(arrow(to_y = 5, curvature = -Inf), "curvature .* finite")
  expect_error(arrow(to_y = 5, x = 1), "Unknown: x")
  # An arrow starts at a text box or at a place
  link <- function(...) plot_cfa(fit, layout = list(texts = data.frame(text = "a", x = 0, y = 0),
                                                    arrows = data.frame(to_x = 5, to_y = 9, ...)))
  expect_equal(pc_override(link(from_text = 1)[[1]])$arrows, list(list(to_x = 5, to_y = 9, from_text = 1)))
  expect_equal(pc_override(link(from_text = c(1, NA), from_x = c(NA, 1), from_y = c(NA, 2))[[1]])$arrows[[2]],
               list(from_x = 1, from_y = 2, to_x = 5, to_y = 9))
  expect_error(link(from_text = 2), "no such row for .*row 1")
  expect_error(link(from_text = 1.5), "from_text .* numbers of rows")
  expect_error(link(from_text = 1, from_x = 0), "not both.*row 1")
  expect_error(link(from_text = c(1, NA), from_x = c(NA, 1)), "needed without from_text.*row 2")
  expect_error(link(from_x = 1), "Missing: from_y")
})

test_that("wrong changes of the look are errors, and those that do not apply are ignored with a warning", {
  fit <- pc_fit("small")
  draw <- function(..., edge = "F2 =~ c1") plot_cfa(fit, layout = list(edges = data.frame(edge = edge, ...)))
  node <- function(..., id = "c1") plot_cfa(fit, layout = list(nodes = data.frame(id = id, ...)), variances = "nodes")
  expect_error(node(width = 0), "column width of .*larger than 0 or NA: c1")
  expect_error(node(border_width = c(1, -1), id = c("c1", "c2")), "border_width .* from 0 or NA: c2")
  expect_error(node(font_size = "a"), "font_size .* numbers or NA: c1")
  expect_error(node(shape = "star"), "shape .*\"ellipse\".* c1")
  expect_error(node(font_style = "underlined"), "font_style .*\"bold.italic\".* c1")
  expect_error(node(label = 1), "label .* texts")
  expect_error(node(fill = "reddd"), "layout$nodes$fill` contains \"reddd\", which is not a color in R: c1", fixed = TRUE)
  expect_error(node(fill = 2), "fill .* colors")
  # A circle by default, and one by hand
  expect_error(node(width = 50, height = 60, id = "F2"), "one size.* F2")
  expect_error(node(width = 50, height = 60, shape = "circle"), "one size.* c1")
  expect_error(node(x = 1, y = NA, fill = "red"), "same rows")
  expect_error(draw(opacity = 1.1), "opacity of .* from 0 to 1 or NA: F2 =~ c1")
  expect_error(draw(background = -1), "background of .* from 0 to 1 or NA: F2 =~ c1")
  for (bad in list(200, "across", TRUE)) expect_error(draw(value_angle = bad), "value_angle of .* 180, \"along\"")
  expect_error(draw(width = Inf), "width .* larger than 0")
  expect_error(draw(value = "no"), "value .* TRUE, FALSE or NA")

  skip_on_cran()
  # Missing values stand for the global settings
  expect_equal(node(x = NA, y = NA, fill = NA, label = NA), plot_cfa(fit, variances = "nodes"))
  expect_warning(w <- node(label = "a", fill = "red", id = c("c1 ~~ c1", "c1")), "ignored: label of c1 ~~ c1.",
                 fixed = TRUE)
  expect_equal(pc_looks(w), list("residual:c1" = list(fill = "#FF0000"), c1 = list(label = "a", fill = "#FF0000")))
})

test_that("a list can be incomplete, and unknown names are left out with a warning", {
  skip_on_cran()
  fit <- pc_fit("small")
  expect_equal(plot_cfa(fit, layout = list()), plot_cfa(fit))
  expect_equal(plot_cfa(fit, layout = list(type = "circle")), plot_cfa(fit, layout = "circle"))
  expect_equal(plot_cfa(pc_fit("path"), layout = list()), pc_plot("path"))
  xy <- data.frame(id = c("c1", "c2", "c3", "F2"), x = c(10, 20, 30, 20), y = c(5, 5, 5, 0))
  expect_equal(plot_cfa(fit, layout = list(type = "table", nodes = xy)), plot_cfa(fit, layout = xy))
  expect_error(plot_cfa(fit, layout = list(type = "table", nodes = xy[-1, ])), "coordinates: c1")

  expect_warning(
    w <- plot_cfa(fit, layout = list(nodes = data.frame(id = c("zz", "c1"), x = 1, y = 2),
                                     edges = data.frame(edge = c("F2 =~ zz", "F2 =~ c2"), label = 0.2))),
    "ignored: zz, F2 =~ zz"
  )
  expect_equal(pc_nodes(w)["c1", "x"], 1)
  expect_named(pc_edits(w), "F2 =~ c2")
  # In the model, but not in the diagram
  expect_no_warning(plot_cfa(fit, layout = list(edges = data.frame(edge = "c1 ~~ c1", angle = 5))))

  edge <- function(...) list(edges = data.frame(...))
  expect_error(plot_cfa(fit, layout = list(1)), "elements type, nodes, edges, values, texts and arrows")
  expect_error(plot_cfa(fit, layout = list(type = "star")), "layout$type", fixed = TRUE)
  values <- data.frame(edge = "F2 =~ c1", text = "a")
  expect_error(plot_cfa(fit, layout = list(values = "a")), "must be a data frame")
  expect_error(plot_cfa(fit, layout = list(values = values["edge"])), "Missing: text")
  expect_error(plot_cfa(fit, layout = list(values = cbind(values, label = 1))), "Unknown: label")
  expect_error(plot_cfa(fit, layout = list(values = transform(values, text = 0.5))), "column text .* texts")
  expect_error(plot_cfa(fit, layout = list(nodes = xy[c("id", "x")])), "Missing: y")
  expect_error(plot_cfa(fit, layout = edge(edge = "F2 =~ c1", bend = 1)), "Unknown: bend")
  expect_error(plot_cfa(fit, layout = edge(edge = "F2 =~ c1", curvature = Inf)), "finite numbers.")
  expect_error(plot_cfa(fit, layout = edge(edge = "F2 =~ c1", label = 2)), "from 0 to 1")
  expect_error(plot_cfa(fit, layout = edge(edge = "F2 =~ c1", to_angle = Inf)), "to_angle .* finite numbers.")
  expect_warning(w <- plot_cfa(fit, layout = edge(edge = c("c1 ~~ c1", "F2 =~ c1"), from_angle = 5)),
                 "two variables; they are ignored for: c1 ~~ c1.", fixed = TRUE)
  expect_named(pc_edits(w), "F2 =~ c1")
  expect_error(plot_cfa(fit, layout = edge(edge = "F2 =~ c1", label = "a")), "must contain numbers")
  expect_error(plot_cfa(fit, layout = edge(edge = c("F2 =~ c1", "F2=~c1"), label = 0.2)),
               "more than one row for: F2=~c1")
})

test_that("every diagram has the button Center and, unless export = FALSE, those that save it", {
  skip_on_cran()
  hook  <- function(w) w$jsHooks$render[[length(w$jsHooks$render)]]
  # The last ones: each needs what the one before it adds
  codes <- function(w, n) vapply(utils::tail(w$jsHooks$render, n), function(h) c(h$code), "")
  without <- plot_cfa(pc_fit("small"), export = FALSE)[[1]]
  expect_identical(codes(without, 2), c(.js_svg(), .js_center()))
  expect_identical(without$x, pc_plot("small")[[1]]$x)
  # Without a way to save the changes, there is no panel for them
  has_panel <- function(w) unlist(lapply(w$jsHooks$render, function(h) if (is.list(h$data)) h$data$panel))
  expect_identical(c(has_panel(without), has_panel(pc_plot("small")[[1]])), c(FALSE, TRUE))
  # What the code of the buttons needs from R: the layout, places that are not the default, and the
  # group for the name of the file (with tabs, the browser knows it)
  layout <- list(type = "circle", nodes = data.frame(id = c("x1 ~1", "x2 ~~ x2"), x = 1, y = 2))
  for (groups in c("separate", "tabs")) {
    widgets <- plot_cfa(pc_fit("groups"), layout = layout, groups = groups, variances = "nodes",
                        intercepts = TRUE)
    expect_identical(vapply(widgets, function(w) hook(w)$data$label, ""),
                     if (groups == "tabs") "" else lavaan::lavInspect(pc_fit("groups"), "group.label"))
    for (w in widgets) {
      expect_identical(codes(w, 3), c(.js_svg(), .js_center(), .js_export()))
      expect_identical(hook(w)$data$type, "circle")
      expect_identical(c(hook(w)$data$placed), c("x1 ~1", "x2 ~~ x2"))
    }
  }
  xy <- pc_nodes(pc_plot("small"))[c("id", "x", "y")]
  expect_identical(hook(plot_cfa(pc_fit("small"), layout = xy)[[1]])$data$type, "table")
})

test_that("grid sets the units of the grid in both ways to show groups", {
  skip_on_cran()
  units <- function(...) plot_cfa(pc_fit("groups"), ...)[[1]]$jsHooks$render[[2]]$data$grid
  expect_identical(units(), list(step = 25, major = 4))
  expect_identical(units(grid = c(major = 1)), list(step = 25, major = 1))
  expect_identical(units(grid = c(major = 2, step = 10), groups = "tabs"), list(step = 10, major = 2))
})

test_that("invalid arguments are errors", {
  fit <- pc_fit("small")
  expect_error(plot_cfa(fit, layout = "star"), "`layout` must be")
  expect_error(plot_cfa(fit, layout = "tree", direction = "sideways"), "should be one of")
  expect_warning(plot_cfa(fit, layout = "circle", direction = "up"), "`direction` is ignored")
  expect_warning(plot_cfa(pc_fit("path"), direction = "up"), "`direction` is ignored")
  for (bad in list(Inf, -0.1, NA_real_)) {
    expect_error(plot_cfa(fit, curvature = bad), "positive finite number")
  }
  for (bad in list("0.3", c(0.1, 0.2), numeric())) {
    expect_error(plot_cfa(fit, curvature = bad), "one number")
  }
  expect_error(plot_cfa(fit, curvature = c(factor = 0.1)), "names of `curvature`")
  expect_error(plot_cfa(fit, curvature = c(factors = 0.1, factors = 0.2)), "names of `curvature`")
  expect_error(pc_plot("path", layout = "tree"), "layout = \"auto\"", fixed = TRUE)
  expect_error(plot_cfa(fit, variances = "circles"), "should be one of")
  expect_error(plot_cfa(fit, covariances = NA), "`covariances` must be TRUE or FALSE")
  expect_error(plot_cfa(fit, intercepts = "yes"), "`intercepts` must be TRUE or FALSE")
  expect_error(plot_cfa(fit, groups = "both"), "should be one of")
  for (bad in list("red", c("red", NA), c(1, 2), c(plus = "red", minus = "blue"))) {
    expect_error(plot_cfa(fit, colors = bad), "`colors` must be two colors")
  }
  expect_error(plot_cfa(fit, colors = c("red", "reddd")), "reddd")
  expect_error(plot_cfa(fit, export = NA), "`export` must be TRUE or FALSE")
  for (bad in list("all", c("both", "none"), character(), TRUE, c("~~" = NA))) {
    expect_error(plot_cfa(fit, scale_lines = bad), "`scale_lines` must be")
  }
  for (bad in list(c("~1" = "none"), c("~" = "none", "~" = "width"), c("~" = "none", "width"))) {
    expect_error(plot_cfa(fit, scale_lines = bad), "names of `scale_lines`")
  }
  for (bad in list(0, 1, c(0.05, 0.05), c(0.05, NA), numeric(), "0.05")) {
    expect_error(plot_cfa(fit, star_levels = bad), "`star_levels` must be")
  }
  for (bad in list(NA, character(), c("=~", "|"), c("=~", NA), 1, c(TRUE, FALSE))) {
    expect_error(plot_cfa(fit, ci = bad), "`ci` must be .*\"~~\"")
  }
  expect_error(plot_cfa(fit, stars = "yes"), "`stars` must be .*\"~~\"")
  expect_error(plot_cfa(fit, level = 95), "`level` must be one number")
  for (bad in list(0, Inf, NA_real_, c(10, 12), "14")) {
    expect_error(plot_cfa(fit, value_size = bad), "`value_size` must be")
  }
  for (bad in list(5, -1, 1.5, NA_real_, c(1, 2), "2", NULL)) {
    expect_error(plot_cfa(fit, digits = bad), "`digits` must be .* 0 to 4")
  }
  expect_error(plot_cfa(fit, drop_leading_zero = "yes"), "`drop_leading_zero` must be .*\"~~\"")
  expect_error(plot_cfa(fit, value_style = "slanted"), "`value_style` must be .*\"bold.italic\"")
  for (bad in list(1.1, -0.1, NA_real_, c(0, 1), TRUE)) {
    expect_error(plot_cfa(fit, value_background = bad), "`value_background` must be")
  }
  for (bad in list(181, "across", NA_real_, c(0, 90), "30")) {
    expect_error(plot_cfa(fit, value_angle = bad), "`value_angle` must be .*\"along\"")
  }
  for (bad in list(25, c(size = 25), c(step = 5, step = 10), c(step = "5"), NULL)) {
    expect_error(plot_cfa(fit, grid = bad), "`grid` must be .*\"major\"")
  }
  for (bad in list(c(step = 0), c(major = 2.5), c(step = NA_real_), c(step = Inf))) {
    expect_error(plot_cfa(fit, grid = bad), "whole numbers of at least 1")
  }
  for (bad in list("inside", c("node", "line"), character(), NA_character_, 1)) {
    expect_error(plot_cfa(fit, value_place = bad), "`value_place` must be \"node\" or \"line\"")
  }
  expect_error(plot_cfa(fit, value_place = c(residuals = "line")), "names of `value_place`")
  for (bad in list("e", list(variance = "e"), c(residual = "a", residual = "b"), NULL)) {
    expect_error(plot_cfa(fit, part_labels = bad), "`part_labels` must be .*\"residual\"")
  }
  for (bad in list(list(residual = 1), list(residual = c("a", "b")), c(residual = NA_character_))) {
    expect_error(plot_cfa(fit, part_labels = bad), "`part_labels$residual` must be one text", fixed = TRUE)
  }
  expect_error(plot_cfa(fit, variances = "nodes", value_place = "line", part_labels = list(residual = nchar)),
               "`part_labels$residual` must return one text for each of the 3", fixed = TRUE)
  expect_warning(plot_cfa(fit, variances = "nodes", part_labels = c(residual = "e")), "`part_labels` for residuals is ignored")
})

test_that("a factor without indicators and circular loadings do not break the rows", {
  loadings <- tibble::tibble(from = c("f", "f", "g", "g"), to = c("a", "g", "b", "f"), op = "=~")
  level <- .tree_levels(c("a", "b", "z"), c("f", "g", "h"), loadings)
  expect_identical(level[c("a", "b", "h")], c(a = 0L, b = 0L, h = 1L))
  expect_identical(level[["z"]], max(level[c("f", "g", "h")]) + 1L)
})

test_that("the groups share one layout and have only their own variables", {
  skip_on_cran()
  positions <- function(p) p$x$nodes[c("id", "x", "y")]
  # Groups with the same structure: the layout of one group
  p <- lapply(plot_cfa(.fit_hs_cont(group = "school", meanstructure = TRUE)), positions)
  expect_length(p, 2)
  expect_identical(p[[1]], p[[2]])
  expect_equal(p[[1]], positions(plot_cfa(.fit_hs_cont(meanstructure = TRUE))[[1]]))

  # x4 is an item only in the second group
  fit <- pc_fit("unequal")
  w <- plot_cfa(fit, layout = "tree")
  p <- lapply(w, positions)
  expect_setequal(p[[1]]$id, c("f", "x1", "x2", "x3"))
  expect_setequal(p[[2]]$id, c("f", "x1", "x2", "x3", "x4"))
  expect_equal(p[[2]][match(p[[1]]$id, p[[2]]$id), ], p[[1]], ignore_attr = TRUE)
  expect_error(plot_cfa(fit, layout = p[[1]]), "without coordinates: x4")

  tabs <- plot_cfa(fit, layout = "tree", groups = "tabs")
  n <- pc_nodes(tabs)
  expect_identical(n$id[n$hidden], "x4")
  expect_false("x4" %in% pc_tabs(tabs)[[1]]$nodes$id)
})

test_that("tabs show the values of every group in one widget", {
  skip_on_cran()
  fit <- pc_fit("groups")
  sep <- pc_plot("groups", standardized = "std.all", layout = "tree", variances = "nodes",
                 intercepts = TRUE)
  w <- pc_plot("groups", standardized = "std.all", layout = "tree", variances = "nodes",
               intercepts = TRUE, groups = "tabs")
  expect_length(w, 1)
  # Both kinds of diagrams correct the tooltips of the edges and let the user edit edges and nodes
  # (the effect needs a browser); the code for the nodes relies on that for the edges
  for (p in c(sep, w)) {
    expect_identical(p$jsHooks$render[[1]]$code, .js_edge_tooltips(), ignore_attr = TRUE)
    expect_identical(p$jsHooks$render[[2]]$code, .js_edit_edges(), ignore_attr = TRUE)
    expect_identical(p$jsHooks$render[[3]]$code, .js_edit_nodes(), ignore_attr = TRUE)
    # A change of the window size: the code that fits the view needs that for the size
    expect_identical(p$x$OnceEvents$beforeDrawing, .js_resize(), ignore_attr = TRUE)
    expect_identical(p$x$OnceEvents$afterDrawing, .js_fit_arcs(), ignore_attr = TRUE)
  }
  tabs <- pc_tabs(w)
  expect_identical(vapply(tabs, `[[`, "", "label"), lavaan::lavInspect(fit, "group.label"))
  ref <- lavaan::standardizedSolution(fit)
  for (g in 1:2) {
    # The same nodes (with their positions) and edges as in the separate diagram
    expect_equal(tabs[[g]]$nodes, as.data.frame(sep[[g]]$x$nodes), ignore_attr = TRUE)
    expect_equal(tabs[[g]]$edges, as.data.frame(sep[[g]]$x$edges), ignore_attr = TRUE)
    e <- tabs[[g]]$edges
    r <- ref[ref$group == g, ]
    expect_equal(e$est[e$op %in% "=~"], r$est.std[r$op == "=~"])
    expect_match(tabs[[g]]$title, tabs[[g]]$label, fixed = TRUE)
  }
  # The widget starts with the first group; means that only the second group has are hidden
  n <- pc_nodes(w)
  expect_setequal(n$id[!n$hidden], tabs[[1]]$nodes$id)
  expect_setequal(n$attached_to[n$hidden], c("visual", "textual", "speed"))
  expect_equal(n[tabs[[2]]$nodes$id, c("x", "y")], tabs[[2]]$nodes[c("x", "y")], ignore_attr = TRUE)
})

# Rows of a table of lavaan, named by variable
pc_lavaan <- function(tab, op, group = 1L) {
  if (is.null(tab$group)) tab$group <- 1L
  tab <- tab[tab$op == op & tab$group == group & (op != "~~" | tab$lhs == tab$rhs), ]
  stats::setNames(if (is.null(tab$est.std)) tab$est else tab$est.std, tab$lhs)
}

test_that("residual variances are nodes, variances of exogenous variables are loops", {
  fit <- pc_fit("sem")
  endogenous <- c("x1", "x2", "x3", "x7", "x8", "x9", "speed")
  exogenous  <- c("visual", "ageyr")
  for (std in c("none", "std.all")) {
    ref <- pc_lavaan(
      if (std == "none") lavaan::parameterEstimates(fit) else lavaan::standardizedSolution(fit),
      "~~"
    )
    w <- plot_cfa(fit, standardized = std, layout = "tree", variances = "nodes")
    e <- pc_edges(w)
    n <- pc_nodes(w)
    res <- e[e$op == "residual", ]
    expect_setequal(res$to, endogenous)
    expect_equal(res$est, unname(ref[res$to]))
    expect_true(all(is.na(res$label)))
    # The value is in the node
    expect_equal(as.numeric(sub("\u2013", "-", n[res$from, "label"])), unname(round(ref[res$to], 2)))
    expect_identical(n[res$from, "attached_to"], res$to)
    # The tooltips of the variables use the same names
    own <- n[is.na(n$attached_to), ]
    expect_setequal(own$id[grepl("<i>Resid. Var</i> = ", own$title, fixed = TRUE)], endogenous)
    expect_setequal(own$id[grepl("<i>Var</i> = ", own$title, fixed = TRUE)], exogenous)

    loop <- e[e$op == "~~" & e$from == e$to, ]
    expect_setequal(loop$from, exogenous)
    expect_equal(loop$est, unname(ref[loop$from]))
  }
  loops <- pc_edges(plot_cfa(fit, standardized = std, variances = "loops"))
  loops <- loops[loops$from == loops$to, ]
  expect_equal(loops$est, unname(ref[loops$from]))
  expect_setequal(loops$from, c(endogenous, exogenous))
})

test_that("covariances connect the residuals and keep their side", {
  skip_on_cran()
  w <- pc_plot("sem", layout = "tree", variances = "nodes", intercepts = TRUE)
  e <- pc_edges(w)
  n <- pc_nodes(w)
  cov <- e[e$op == "~~" & e$from != e$to, ]
  owner <- function(id) ifelse(is.na(n[id, "attached_to"]), id, n[id, "attached_to"])
  ends <- lapply(seq_len(nrow(cov)), function(i) {
    ids <- unlist(cov[i, c("from", "to")], use.names = FALSE)
    ids[order(owner(ids))]
  })
  names(ends) <- vapply(ends, function(x) paste(owner(x), collapse = " "), "")
  residual <- function(v) n$id[n$attached_to %in% v & n$shape == "circle"]
  expect_identical(ends[["x1 x7"]], c(residual("x1"), residual("x7")))
  expect_identical(ends[["ageyr x2"]], c("ageyr", residual("x2")))
  # Below the row of the items, with the curvature of residuals
  i <- rownames(cov)[cov$from == residual("x1")]
  expect_gt(pc_side(w, i)[2], 0)
  expect_equal(cov[i, "smooth.roundness"], 0.35)
})

test_that("intercepts are triangles, without those that are fixed to 0", {
  skip_on_cran()
  fit <- pc_fit("groups")
  w <- pc_plot("groups", standardized = "std.all", layout = "tree", variances = "nodes",
               intercepts = TRUE)
  for (g in 1:2) {
    ref <- pc_lavaan(lavaan::standardizedSolution(fit), "~1", group = g)
    e <- pc_edges(w[g])
    e <- e[e$op %in% "~1", ]
    expect_equal(e$est, unname(ref[e$to]))
    # Means of the factors: fixed to 0 in the first group, free in the second
    expect_setequal(e$to, c(pc_items, if (g == 2) c("visual", "textual", "speed")))
    expect_identical(unique(pc_nodes(w[g])[e$from, "shape"]), "triangle")
  }
  # Ordinal items have no free intercepts, a covariate has a mean from the data
  ord <- plot_cfa(.fit_ord(), intercepts = TRUE)
  expect_false("triangle" %in% pc_nodes(ord)$shape)
  expect_true("ageyr" %in% pc_edges(pc_plot("mimic", intercepts = TRUE))$to)
  # Without a mean structure
  expect_warning(none <- plot_cfa(.fit_hs_cont(), intercepts = TRUE), "meanstructure")
  expect_false("triangle" %in% pc_nodes(none)$shape)
})

test_that("fixed parameters have a value and a tooltip without missing numbers", {
  skip_on_cran()
  w <- pc_plot("zero", variances = "nodes", intercepts = TRUE)
  n <- pc_nodes(w)
  x1 <- n[n$attached_to %in% "x1" & n$shape == "circle", ]
  expect_identical(x1$label, "0.00")
  expect_match(x1$title, "Resid. Var</i> = 0.00", fixed = TRUE)
  e <- pc_edges(w)
  added <- c(n$title[!is.na(n$attached_to)], e$title[e$from == e$to])
  expect_false(any(is.na(added) | grepl("NA", added)))
  # Edges: a loading fixed to 1, and the covariance of exogenous covariates (no SE, no test)
  e <- pc_edges(pc_plot("mimic", intercepts = TRUE))
  covariates <- e$op == "~~" & e$from %in% c("ageyr", "grade")
  expect_identical(e["visual =~ x1", "title"], "<i>Coef</i> = 1.00 [1.00, 1.00]")
  expect_match(e$title[covariates], paste("Coef</i> =", e$label[covariates]), fixed = TRUE)
  expect_false(any(is.na(e$title) | grepl("NA", e$title)))
})

test_that("models without standard errors are drawn with their estimates", {
  for (name in c("no_se", "no_vcov")) {
    for (std in c("none", "std.all")) {
      fit <- pc_fit(name)
      ref <- suppressWarnings(parameter_estimates(fit, standardized = std))
      w <- suppressWarnings(plot_cfa(fit, standardized = std, variances = "loops"))
      n <- pc_nodes(w)
      e <- pc_edges(w)
      x2 <- ref[ref$op == "=~", ][2, ]
      # A free loading has only its estimate, also when other parameters have more
      expect_identical(e[paste(x2$lhs, "=~", x2$rhs), "title"],
                       paste0("<i>Coef</i> = ", .fnum(x2$est)))
      # The estimate of the variance is in the tooltip of the variable
      v <- ref$est[ref$op == "~~" & ref$lhs == x2$rhs & ref$rhs == x2$rhs]
      expect_match(n[x2$rhs, "title"], paste0("Var</i> = ", .fnum(v), "<br>"), fixed = TRUE)
      expect_false(anyNA(e$title) || any(grepl("NA", c(e$title, n$title))))
    }
  }
  w <- pc_plot("no_se", variances = "nodes", intercepts = TRUE)
  expect_match(pc_nodes(w)["x1", "title"], "Int</i> = 4.94", fixed = TRUE)
  expect_identical(pc_edges(w)[["title"]][pc_edges(w)$op == "~1"][1], "<i>Int</i> = 4.94")
})

test_that("variances, intercepts and covariances do not change the rest", {
  skip_on_cran()
  own  <- pc_nodes(pc_plot("cfa", layout = "auto"))[c("id", "x", "y")]
  own$y <- own$y + 10
  same <- c("from", "to", "op", "est", "width", "color.opacity", "label")
  for (layout in list("auto", own)) {
    w0 <- pc_plot("cfa", layout = layout)
    n0 <- pc_nodes(w0)
    e0 <- pc_edges(w0)
    w  <- pc_plot("cfa", layout = layout, variances = "nodes", intercepts = TRUE)
    n  <- pc_nodes(w)
    expect_identical(n[n0$id, c("x", "y")], n0[c("x", "y")])
    expect_identical(sort(pc_edges(w)[rownames(e0)[e0$op == "=~"], "width"]),
                     sort(e0$width[e0$op == "=~"]))
  }
  for (layout in c("auto", "tree")) {
    with    <- pc_plot("cfa", layout = layout)
    without <- pc_plot("cfa", layout = layout, covariances = FALSE)
    expect_identical(pc_nodes(without), pc_nodes(with))
    e <- pc_edges(with)
    expect_identical(pc_edges(without)[same], e[e$op != "~~", same])
  }
  # Loops do not depend on `covariances`
  loops <- pc_edges(pc_plot("cfa", covariances = FALSE, variances = "loops"))
  expect_identical(sum(loops$op == "~~"), 12L)
})

test_that("colors show the sign of loadings, weights, regressions and covariances", {
  skip_on_cran()
  for (name in c("mimic", "composite", "cfa")) {
    e <- pc_edges(pc_plot(name, colors = c("steelblue4", "#FF000080"), variances = "loops",
                          intercepts = TRUE))
    paths <- e$from != e$to & e$op != "~1"
    expect_true(any(e$est[paths] < 0))
    # steelblue4 is a color name of R that browsers do not know
    expect_identical(e$color.color,
                     ifelse(!paths, "#000000", ifelse(e$est < 0, "#FF0000", "#36648B")))
  }
  named <- c(negative = "#FF0000", positive = "steelblue4")
  expect_identical(.check_colors(named), c(positive = "#36648B", negative = "#FF0000"))
  # The default changes nothing in the data of the diagram
  expect_false("color.color" %in% names(pc_edges(pc_plot("cfa"))))
})

test_that("scale_lines turns off width or opacity of one kind of lines and changes no other", {
  skip_on_cran()
  line <- function(...) {
    e <- pc_edges(pc_plot("sem", variances = "loops", intercepts = TRUE, ...))
    list(op = ifelse(e$from == e$to, "loop", e$op), width = e$width, opacity = e$color.opacity)
  }
  all <- line()
  one <- line(scale_lines = c("~~" = "none", "~" = "width"))
  expect_identical(one$width, ifelse(all$op == "~~", 2, all$width))
  expect_identical(one$opacity, ifelse(all$op %in% c("~~", "~"), 1, all$opacity))
  scaled <- all$op %in% c("=~", "~", "~~")
  one <- line(scale_lines = "opacity")
  expect_identical(one$width, ifelse(scaled, 2, all$width))
  expect_identical(one$opacity, all$opacity)
})

test_that("value_size is the font size of all values, and the default adds nothing", {
  skip_on_cran()
  before <- pc_plot("sem", variances = "nodes", intercepts = TRUE)
  expect_false(any(startsWith(names(pc_edges(before)), "font")))
  w <- pc_plot("sem", variances = "nodes", intercepts = TRUE, value_size = 21)
  e <- pc_edges(w)
  expect_identical(unique(e$font.size), 21)
  # The white border grows too; it is thinner around two lines
  expect_equal(unique(e$font.strokeWidth), 15)
  e <- pc_edges(pc_plot("sem", ci = TRUE, value_size = 7))
  expect_equal(e$font.strokeWidth, ifelse(grepl("\n", e$label), 1, 5))
  # The variables stay and the numbers in the circles keep their size; intercepts are further away
  n0 <- pc_nodes(before)
  n  <- pc_nodes(w)
  own <- is.na(n0$attached_to)
  expect_identical(n[own, ], n0[own, ])
  expect_identical(n$font.size, n0$font.size)
  far <- function(n) abs(n["intercept:x3", "y"] - n["x3", "y"])
  expect_gt(far(n), far(n0))
  # The browser gets the rest of the look for all values together; nothing else changes
  look  <- list(font_style = "bold", background = 0.5, value_angle = "along")
  w <- pc_plot("small", value_style = look[[1]], value_background = look[[2]], value_angle = look[[3]])[[1]]
  expect_identical(w$jsHooks$render[[2]]$data$values, look)
  expect_identical(w$x[c("nodes", "edges")], pc_plot("small")[[1]]$x[c("nodes", "edges")])
})

# Values that the lines should have, from a table of lavaan, with the names "from op to". Only free
# parameters have a standard error above 0. `no_zero` are the operators without the zero before the point.
pc_values <- function(tab, levels = c(0.05, 0.01, 0.001), digits = 2, no_zero = character()) {
  if (!is.null(tab$est.std)) tab$est <- tab$est.std
  tab <- tab[tab$op %in% c("=~", "~", "~~"), ]
  number <- function(x) {
    out <- sub("-", "\u2013", sprintf("%.*f", digits, x))
    ifelse(tab$op %in% no_zero & abs(x) < 1, sub("0.", ".", out, fixed = TRUE), out)
  }
  tested <- !is.na(tab$se) & tab$se > 0
  stars <- vapply(tab$pvalue, function(p) strrep("*", sum(p < levels, na.rm = TRUE)), "")
  out <- paste0(number(tab$est), stars, ifelse(
    tested, paste0("\n[", number(tab$ci.lower), ", ", number(tab$ci.upper), "]"), ""
  ))
  turned <- tab$op == "~"
  stats::setNames(out, paste(ifelse(turned, tab$rhs, tab$lhs), tab$op, ifelse(turned, tab$lhs, tab$rhs)))
}

test_that("value_place moves the values of residuals and intercepts, and part_labels replaces them in the nodes", {
  fit <- pc_fit("sem")
  draw <- function(...) pc_plot("sem", variances = "nodes", intercepts = TRUE, stars = TRUE, ci = TRUE, ...)
  caption <- function(w) w[[1]]$jsHooks$render[[4]]$data$caption
  # One text for all residuals, and one for each intercept in the order of the model
  w <- draw(value_place = "line", part_labels = list(intercept = function(x) paste0("i~", seq_along(x), "~")))
  e <- pc_edges(w)
  n <- pc_nodes(w)
  tab <- lavaan::parameterEstimates(fit)
  ref <- pc_values(tab)
  residual <- e[e$op == "residual", ]
  expect_identical(residual$label, unname(ref[paste(residual$to, "~~", residual$to)]))
  expect_identical(unique(n[residual$from, "label"]), "e")
  expect_equal(unique(n[residual$from, "width"]), 50)
  int <- e[e$op == "~1", ]
  ids <- intersect(lavaan::lavNames(fit, "ov"), int$to)
  expect_identical(n[int$from, "label"], paste0("i~", match(int$to, ids), "~"))
  expect_match(caption(w), "interval$")

  skip_on_cran()
  # The values of intercepts in their nodes, which are larger, without stars and intervals
  w <- draw(value_place = c(intercept = "node"))
  e <- pc_edges(w)
  n <- pc_nodes(w)
  expect_true(all(is.na(e$label[e$op %in% c("residual", "~1")])))
  est <- pc_lavaan(tab, "~1")
  expect_identical(n[int$from, "label"], .fnum(unname(est[int$to])))
  expect_equal(unique(2.3 * n[int$from, "size"]), 62.8)
  expect_match(caption(w), "Numbers in circles and triangles have no stars and no interval$")
  # Without the nodes, or as far as they are the defaults, the arguments change nothing. Triangles have "1" by default
  expect_equal(draw(value_place = c(residual = "node", intercept = "line"), part_labels = c(intercept = "1")), draw())
  expect_no_warning(w <- plot_cfa(fit, value_place = "line", part_labels = c(residual = "u", intercept = "i")))
  expect_equal(w[[1]]$x, pc_plot("sem")[[1]]$x)
  # The same labels in groups with different variables
  w <- plot_cfa(pc_fit("unequal"), variances = "nodes", value_place = "line", part_labels = list(residual = toupper))
  for (g in 1:2) {
    n <- pc_nodes(w[g])
    n <- n[!is.na(n$attached_to), ]
    expect_identical(n$label, toupper(n$attached_to))
  }
  # Inside the triangle, below its upper corner: the text has room, and less of it gets a larger font
  font <- .label_font(c("1", "\u201312.34", "1\n2"), "triangle", 36.8, NA)
  expect_true(font[1] > font[3] && font[3] > font[2])
  n <- pc_nodes(draw(value_place = "node", node_style = list(intercept = list(font_size = 11, font_color = "red", width = 92))))
  expect_equal(c(unique(n[int$from, "font.size"]), unique(n[int$from, "size"])), c(11, 40))
  expect_identical(unique(n[int$from, "font.color"]), "#FF0000")
})

test_that("digits and drop_leading_zero change the numbers of the diagram", {
  numbers <- .check_numbers(2, "~~")
  expect_identical(.value_text(c(0.56, -0.25, 1, 10.5, 0, -0.001, 1e5, NA), "~~", numbers),
                   c(".56", "\u2013.25", "1.00", "10.50", ".00", ".00", "100000.00", NA))
  expect_identical(.value_text(c(0.56, 0.56), c("~~", "=~"), numbers), c(".56", "0.56"))
  expect_identical(.value_text(c(0.4, -0.4, 12.6), "~~", .check_numbers(0, TRUE)), c("0", "0", "13"))
  # Estimates and intervals of lavaan, also on the arrows of residuals. Tooltips keep the zero
  tab <- lavaan::parameterEstimates(pc_fit("sem"))
  draw <- function(digits, ...) {
    pc_plot("sem", variances = "nodes", intercepts = TRUE, digits = digits, drop_leading_zero = "~~", ...)
  }
  w <- draw(4, value_place = "line", stars = TRUE, ci = TRUE)
  e <- pc_edges(w)
  e <- e[e$op != "~1", ]
  ref <- pc_values(tab, digits = 4, no_zero = "~~")
  names <- ifelse(e$op == "residual", paste(e$to, "~~", e$to), gsub("residual:", "", rownames(e)))
  expect_identical(e$label, unname(ref[names]))
  x2 <- tab[tab$op == "=~" & tab$rhs == "x2", ]
  expect_match(e["visual =~ x2", "title"], fixed = TRUE, sprintf(
    "%.4f [%.4f, %.4f]<br><i>SE</i> = %.5f<br>", x2$est, x2$ci.lower, x2$ci.upper, x2$se
  ))

  skip_on_cran()
  # In nodes: triangles keep their size, unless they grow with the text; the tooltips have at least two
  est <- pc_lavaan(tab, "~1")
  for (digits in c(1, 4)) {
    w <- draw(digits, value_place = "node", text_fit = c(intercept = if (digits == 4) "grow" else "shrink"))
    n <- pc_nodes(w)
    int <- n[n$shape %in% "triangle", ]
    expect_identical(int$label, .fnum(unname(est[int$attached_to]), digits))
    expect_match(n$label[n$attached_to %in% "x1"][1], if (digits == 4) "^\\.\\d{4}$" else "^\\.\\d$")
    expect_match(n["x1", "title"], if (digits == 4) "Var</i> = 0\\.\\d{4} \\[" else "Var</i> = 0\\.\\d{2} \\[")
    expect_true(all(if (digits == 4) 2.3 * int$size > 62.8 - 1e-6 else abs(2.3 * int$size - 62.8) < 1e-6))
    expect_identical(unique(int$font.size), 13L)
    # Circles have room for three decimal places and grow with more: five digits of 0.56 and a point of 0.28 font sizes
    size <- .part_sizes(list(), tibble::tibble(part = "residual", on_line = FALSE, text = .fnum(0.5, digits)))
    expect_equal(size$residual$half_x, if (digits == 4) (5 * 0.56 + 0.28) * 16 / 2 + 5 else 25)
  }
})

test_that("stars and intervals are those of lavaan for the displayed estimates", {
  fit <- pc_fit("sem")
  w <- pc_plot("sem", stars = TRUE, ci = TRUE, variances = "loops", intercepts = TRUE)
  e <- pc_edges(w)
  ref <- pc_values(lavaan::parameterEstimates(fit))
  lines <- e[e$op != "~1", ]
  expect_identical(lines$label, unname(ref[rownames(lines)]))
  # A fixed loading has only its value; stars of several levels
  expect_identical(e["visual =~ x1", "label"], "1.00")
  stars <- nchar(gsub("[^*]", "", lines$label))
  expect_true(all(c(0, 3) %in% stars))
  expect_match(e$label[e$op == "~1"], "^[^\n]+\\*{3}\n\\[.+, .+\\]$")
  hook <- w[[1]]$jsHooks$render[[4]]
  expect_identical(c(hook$code), .js_caption())
  expect_identical(hook$data$caption, paste0(
    "* <i>p</i> &lt; 0.05, ** <i>p</i> &lt; 0.01, *** <i>p</i> &lt; 0.001. Brackets: 95% confidence interval"
  ))

  skip_on_cran()
  # Another level and other stars, in any order; standardized, where the marker has a test
  w <- pc_plot("sem", standardized = "std.all", stars = TRUE, ci = TRUE, level = 0.8,
               star_levels = c(1e-5, 0.3), variances = "nodes")
  e <- pc_edges(w)
  tab <- lavaan::standardizedSolution(fit, level = 0.8)
  ref <- pc_values(tab, c(0.3, 1e-5))
  paths <- rownames(e)[e$op %in% c("=~", "~")]
  expect_identical(e[paths, "label"], unname(ref[paths]))
  expect_match(w[[1]]$jsHooks$render[[4]]$data$caption,
               "^\\* <i>p</i> &lt; 0.3, \\*\\* <i>p</i> &lt; 0.00001. Brackets: 80% confidence interval$")
  # The circles have only the value; the level holds for the tooltips of nodes and lines
  n <- pc_nodes(w)
  expect_no_match(n$label[n$attached_to %in% "x1"], "[*[]")
  v <- tab[tab$lhs == "x1" & tab$rhs == "x1", ]
  expect_match(n["x1", "title"], .ci(v$est.std, v$ci.lower, v$ci.upper), fixed = TRUE)
  l <- tab[tab$lhs == "visual" & tab$rhs == "x2", ]
  expect_match(e["visual =~ x2", "title"], .ci(l$est.std, l$ci.lower, l$ci.upper), fixed = TRUE)
})

test_that("stars and intervals can be limited to some operators", {
  skip_on_cran()
  parts <- function(...) pc_plot("sem", variances = "loops", intercepts = TRUE, ...)
  caption <- function(w) w[[1]]$jsHooks$render[[4]]$data$caption
  none <- pc_edges(parts())
  all  <- pc_edges(parts(stars = TRUE, ci = TRUE))
  w <- parts(stars = c("~~", "~1", "~~"), ci = c("=~", "<~"))
  e <- pc_edges(w)
  # The values with everything are those of lavaan (test above): the first or the second line of them
  expect_identical(e$label, ifelse(
    e$op == "=~", gsub("*", "", all$label, fixed = TRUE),
    ifelse(e$op == "~", none$label, sub("\n.*", "", all$label))
  ))
  expect_identical(e$title, all$title)
  expect_equal(e$font.strokeWidth, ifelse(grepl("\n", e$label), 2, 10))
  expect_match(caption(w), fixed = TRUE, paste0(
    "0.001, only for variances and covariances (~~) and intercepts (~1). ",
    "Brackets: 95% confidence interval, only for loadings (=~)"
  ))
  # Loops and intercepts without intervals stay where they are, others get more room
  expect_identical(pc_nodes(w), pc_nodes(parts()))
  expect_false(identical(pc_nodes(parts(ci = "~1")), pc_nodes(parts())))
  # A kind that the diagram does not have changes nothing, without a warning
  expect_no_warning(w <- parts(stars = "<~", ci = "<~"))
  expect_identical(w[[1]]$x, parts()[[1]]$x)
  expect_length(w[[1]]$jsHooks$render, length(parts()[[1]]$jsHooks$render))
  # Stars are explained also if there are none
  w <- parts(stars = "~", star_levels = 1e-8)
  expect_false(any(grepl("*", pc_edges(w)$label, fixed = TRUE)))
  expect_match(caption(w), "^\\* <i>p</i> &lt; 0.00000001, only for regressions \\(~\\)$")
  # Without loops and intercepts, "~~" are covariances. Nothing is added if no kind is left out
  w <- pc_plot("sem", stars = c("=~", "~~", "~1"), ci = c("=~", "~", "~~"))
  expect_match(caption(w), "0.001, only for loadings (=~) and covariances (~~). Brackets", fixed = TRUE)
  expect_match(caption(w), "interval$")
  w <- suppressWarnings(pc_plot("composite", ci = c("<~", "~", "=~")))
  expect_match(caption(w), "interval$")
  w <- suppressWarnings(pc_plot("composite", ci = "<~", covariances = FALSE, variances = "loops"))
  expect_match(caption(w), "only for weights (&lt;~)", fixed = TRUE)
})

test_that("each group has its own stars and intervals, separately and in tabs", {
  skip_on_cran()
  ref <- lavaan::parameterEstimates(pc_fit("groups"))
  sep <- pc_plot("groups", ci = TRUE, stars = TRUE)
  tabs <- pc_plot("groups", ci = TRUE, stars = TRUE, groups = "tabs")
  for (g in 1:2) {
    e <- pc_edges(sep[g])
    expect_identical(e$label, unname(pc_values(ref[ref$group == g, ])[rownames(e)]))
    expect_identical(pc_tabs(tabs)[[g]]$edges$label, as.data.frame(sep[[g]]$x$edges)$label)
  }
  # After the tabs and before the buttons, which it leaves where they are
  code <- vapply(tabs[[1]]$jsHooks$render, function(h) c(h$code), "")
  expect_identical(code[4:7], c(.js_tabs(), .js_caption(), .js_override(), .js_svg()))
})

test_that("one warning says that a model has no p-values or intervals", {
  skip_on_cran()
  warned <- capture_warnings(w <- plot_cfa(pc_fit("no_se"), stars = TRUE, ci = TRUE))
  expect_match(warned, "no p-values and no confidence intervals")
  expect_length(warned, 1)
  expect_identical(w, plot_cfa(pc_fit("no_se")), ignore_attr = TRUE)
})

test_that("attached nodes in the tree are on the free side and do not overlap", {
  skip_on_cran()
  for (d in c("down", "left")) {
    n <- pc_nodes(pc_plot("cfa", layout = "tree", direction = d,
                           variances = "nodes", intercepts = TRUE))
    a <- n[!is.na(n$attached_to), ]
    out <- if (d == "down") a$y - n[a$attached_to, "y"] else n[a$attached_to, "x"] - a$x
    expect_gt(min(out), 40)
    expect_gt(min(stats::dist(a[c("x", "y")])), 45)
    # Values on both arrows have room: the middles of the arrows are apart by the size of a value
    w <- pc_plot("cfa", direction = d, variances = "nodes", intercepts = TRUE, value_place = "line", stars = TRUE)
    n <- pc_nodes(w)
    a <- n[!is.na(n$attached_to), ]
    at <- (a[c("x", "y")] + n[a$attached_to, c("x", "y")]) / 2
    apart <- pmax(abs(outer(at$x, at$x, "-")) / 48, abs(outer(at$y, at$y, "-")) / 16)
    expect_gt(min(apart[upper.tri(apart)]), 1)
    expect_gt(min(stats::dist(a[c("x", "y")])), 42)
  }
  # All items have the same pattern, also with residual covariances and with intervals: then, residuals are straight
  # below the items in the tree down, and the values of both are above each other in that to the left
  offsets <- function(name, ids, ...) {
    n <- pc_nodes(pc_plot(name, variances = "nodes", intercepts = TRUE, value_place = "line", ...))
    a <- n[n$attached_to %in% ids, ]
    unique(round(data.frame(x = a$x - n[a$attached_to, "x"], y = a$y - n[a$attached_to, "y"],
                            sides = ifelse(a$shape == "circle", 0, 3)), 6))
  }
  down <- offsets("cfa", pc_items, ci = TRUE)
  expect_identical(nrow(down), 2L)
  expect_equal(unlist(down[down$sides == 0, ]), c(x = 0, y = 200, sides = 0))
  expect_gt(down$x[down$sides == 3], 60)
  left <- offsets("cfa", pc_items, ci = TRUE, direction = "left")
  expect_identical(nrow(left), 2L)
  expect_equal(c(diff(left$x), sum(left$y)), c(0, 0))
  expect_identical(nrow(offsets("cfa", pc_items, stars = TRUE)), 2L)
  # The factors of a row too
  expect_identical(nrow(offsets("second", c("visual", "textual", "speed"), ci = TRUE)), 1L)
})

test_that("only attached nodes need the handlers for dragging, and their ids are unique", {
  fit <- pc_fit("small")
  expect_null(plot_cfa(fit, variances = "none")[[1]]$x$events)
  expect_named(plot_cfa(fit, variances = "nodes")[[1]]$x$events,
               c("dragStart", "dragging", "dragEnd"), ignore.order = TRUE)
  # An interaction term of lavaan has a colon in its name
  vars <- c("a", "residual:a", ".intercept:a")
  ids  <- .part_ids(c("residual", "intercept"), c("a", "a"), vars)
  expect_identical(anyDuplicated(c(vars, ids)), 0L)
  # Nothing to change with one group
  expect_equal(plot_cfa(fit, groups = "tabs"), plot_cfa(fit))
  # visNetwork reads the title as HTML
  expect_identical(.vis_network(data.frame(id = 1, x = 0, y = 0), NULL, "a <b> & c")$x$main$text,
                   "a &lt;b&gt; &amp; c")
})

test_that("loops point to the free side", {
  skip_on_cran()
  e <- pc_edges(pc_plot("small", layout = "tree", variances = "loops"))
  # The factor is above the items; vis.js measures the angle counterclockwise from the right
  expect_equal(sin(e["F2 ~~ F2", "selfReference.angle"]), 1)
  expect_equal(sin(e["c1 ~~ c1", "selfReference.angle"]), -1)
  # Only diagrams with loops have the table of angles for dragging them: the same directions as
  # asked for, in steps of 5 degrees, with full turns added
  angles <- function(...) plot_cfa(pc_fit("small"), ...)[[1]]$jsHooks$render[[2]]$data$angles
  expect_null(angles())
  for (a in angles(variances = "loops")) {
    expect_equal((a * 180 / pi) %% 360, seq(0, 355, by = 5))
  }
  # A loop next to residual nodes of other factors
  e <- pc_edges(pc_plot("second", layout = "tree", variances = "nodes"))
  expect_equal(sin(e["g ~~ g", "selfReference.angle"]), 1)
})

# ---- node_labels and node_style ------------------------------------------------------------------

test_that("node_labels replaces the names in the diagram and nothing else", {
  fit <- pc_fit("cfa")
  before <- pc_nodes(pc_plot("cfa"))
  own <- c(visual = "Visual\nability", x1 = "Cubes", x2 = "A label that is longer than others")
  n <- pc_nodes(pc_plot("cfa", node_labels = own))
  # Not abbreviated; short labels of boxes are padded on both sides, as the default ones are
  expect_identical(n["visual", "label"], "Visual\nability")
  expect_identical(n["x1", "label"], "  Cubes  ")
  expect_identical(n["x2", "label"], own[["x2"]])
  others <- setdiff(n$id, names(own))
  expect_identical(n[others, "label"], before[others, "label"])
  expect_identical(n$title, before$title)
  # The text fits into the circle: at most as wide as its chord, measured in units of the font
  expect_lt(n["visual", "font.size"], 40)
  expect_equal(n["visual", "width"], 100)
  # The long label has room, the row stays symmetric
  expect_gt(n["x3", "x"] - n["x2", "x"], 250)
  expect_equal(mean(range(n[pc_items, "x"])), 0)
  expect_identical(pc_edges(pc_plot("cfa", node_labels = own))$label, pc_edges(pc_plot("cfa"))$label)

  skip_on_cran()
  expect_identical(pc_nodes(plot_cfa(fit, node_labels = as.list(own))), n)
  n <- pc_nodes(plot_cfa(fit, node_labels = toupper))
  expect_identical(trimws(n$label), toupper(n$id))
  expect_warning(w <- plot_cfa(fit, node_labels = c(zz = "a", x1 = "Cubes")), "ignored: zz")
  expect_identical(pc_nodes(w)["x1", "label"], "  Cubes  ")
})

test_that("own labels can have a few marks of Markdown", {
  # Bold characters in capital letters, italic ones after "/", subscripts after "_" and superscripts after "^"
  show <- function(label) {
    p <- .parse_label(label)
    paste0(c("", "_", "^")[match(p$script, c("", "sub", "super"))], ifelse(p$italic, "/", ""),
           ifelse(p$bold, toupper(p$char), p$char), collapse = "")
  }
  expect <- c("*it*" = "/i/t", "**bo**" = "BO", "***b***" = "/B", "f~1~x^2^" = "f_1x^2", "**f~1~**" = "F_1",
              "~*a*~" = "_/a", "**a *b***" = "A /B", "***a** b*" = "/A/ /b", "**a\nb**" = "A\nB",
              "\\*a\\*\\~\\b" = "*a*~\\b",
              # Without a partner, or no marks
              "x1 ~~ x1" = "x1 ~~ x1", "a * b*" = "a * b*", "5*" = "5*", "**a*" = "**a*", "x~a b~" = "x~a b~",
              "a_b_ <i>" = "a_b_ <i>", "****" = "****")
  expect_identical(vapply(names(expect), show, ""), expect)

  skip_on_cran()
  # The font and the padding depend on what is shown, those of names not on their characters
  expect_equal(.line_widths(c("**ab**~1~\nc", "a*"), c(TRUE, FALSE)), list(c(2 * 0.56 * 1.1 + 0.56 * 0.7, 0.56), 1.56))
  expect_identical(.pad_lines("**a~1~**\nlong line"), "   **a~1~**   \nlong line")
  n <- pc_nodes(pc_plot("cfa", node_labels = c(visual = "**V~1~**", x1 = "*Cubes*")))
  expect_identical(n[c("visual", "x1"), "label"], c("**V~1~**", "  *Cubes*  "))
  expect_equal(n["visual", "font.size"], 40)
})

test_that("node_style sets shape, size, font and colors of each kind of nodes", {
  w <- pc_plot("cfa", variances = "nodes", intercepts = TRUE, node_style = list(
    latent    = list(shape = "ellipse", width = 140, height = 70, fill = "steelblue4"),
    observed  = list(width = 40, font_color = "red", font_style = "bold", border_width = 0),
    residual  = list(shape = "box", height = 50, font_size = 20),
    intercept = list(width = 46, border = "#FF000080")
  ))
  n <- pc_nodes(w)
  kind <- ifelse(n$latent, "latent", ifelse(is.na(n$attached_to), "observed",
                                            ifelse(n$shape == "triangle", "intercept", "residual")))
  one <- function(column, of) unique(n[[column]][kind == of])
  expect_identical(one("shape", "latent"), "ellipse")
  expect_equal(c(one("width", "latent"), one("height", "latent")), c(140, 70))
  expect_identical(one("color.background", "latent"), "#36648B")
  # The font of the names fits into the given width; the height stays the usual one
  expect_identical(one("shape", "observed"), "box")
  expect_equal(c(one("width", "observed"), one("height", "observed")), c(40, 50))
  expect_equal(one("font.size", "observed"), floor((40 / 2 - 5) / (1.05 * 2 * 0.56 * 1.1 / 2)))
  expect_identical(one("font.color", "observed"), "#FF0000")
  expect_identical(c(one("font.style", "observed"), one("font.style", "latent")), c("bold", NA))
  expect_equal(one("borderWidth", "observed"), 0)
  # The width of a box of a residual depends on its value
  expect_identical(one("shape", "residual"), "box")
  expect_equal(c(one("width", "residual"), one("height", "residual")), c(NA, 50))
  expect_equal(one("font.size", "residual"), 20)
  # vis.js draws a triangle 2.3 times as wide as its size
  expect_equal(one("size", "intercept"), 20)
  expect_identical(one("color.border", "intercept"), "#FF0000")
  # What is not given stays
  expect_identical(one("color.border", "observed"), "black")
  expect_identical(one("borderWidth", "latent"), NA_real_)

  skip_on_cran()
  # Default sizes of the other shapes, one size for circles, and loops that fit to flat nodes
  look <- function(...) .node_looks("latent", "abc", .check_node_style(list(latent = list(...)))$latent)
  expect_equal(unlist(look(shape = "box")[c("width", "height")]), c(width = 100, height = 60))
  expect_equal(unlist(look(height = 50)[c("width", "height")]), c(width = 50, height = 50))
  loop <- pc_edges(plot_cfa(pc_fit("small"), variances = "loops",
                            node_style = list(observed = list(shape = "ellipse", height = 20))))
  expect_equal(loop["c1 ~~ c1", "selfReference.size"], 14)
  expect_equal(loop["F2 ~~ F2", "selfReference.size"], 28)
  # Two lines need a smaller font than one; the corners of the text are inside the ellipse
  font <- .label_font(c("Visual", "Visual\nability"), "ellipse", 120, 60)
  expect_gt(font[1], font[2])
  expect_lt(.label_font("Visual", "ellipse", 120, 60, font_style = "bold"), font[1])
  expect_lt((font[2] * 0.5 * .line_widths("ability")[[1]] / 60)^2 + (font[2] * 0.9 / 30)^2, 1)
})

test_that("text_fit decides whether the node or the font adapts to a long text", {
  fit  <- function(...) .add_text_fit(c(...), list())
  look <- function(kind, label, fit, ...) {
    as.list(.node_looks(kind, label, c(list(fit = fit), list(...)), TRUE)[c("width", "height", "font", "half_x")])
  }
  # Widths of the characters in units of the font
  wide <- .line_widths("Visual ability")[[1]]
  expect_equal(wide, 0.67 + 7 * 0.56 + 5 * 0.28)
  expect_equal(look("latent", "Visual ability", "grow")[1:3], list(width = 40 * wide + 10, height = 40 * wide + 10, font = 40))
  expect_equal(look("latent", "Visual ability", "shrink")[1:3],
               list(width = 100, height = 100, font = floor(45 / sqrt((1.05 * wide / 2)^2 + 0.4^2))))
  # The browser measures the text of boxes that grow; the layouts use an estimate
  expect_equal(look("observed", "Visual ability", "grow"), list(width = NA_real_, height = NA_real_, font = 30, half_x = 15 * wide + 5))
  expect_equal(look("observed", "Visual ability", "shrink")[1:3], list(width = 100, height = 50, font = floor(45 / (1.05 * wide / 2))))
  expect_equal(look("residual", "0.5678", "grow")[c(1, 3)], list(width = 3.08 * 16 + 10, font = 16))
  expect_equal(look("residual", "0.5678", "shrink")[c(1, 3)], list(width = 50, font = 12))
  # Two lines are inside the ellipse, which keeps its proportions
  two <- look("latent", "Visual\nability", "grow", shape = "ellipse")
  x <- 20 * max(.line_widths("Visual\nability")[[1]])
  expect_equal((x / (two$width / 2 - 5))^2 + (0.9 * 40 / (two$height / 2 - 5))^2, 1)
  expect_equal((two$width - 10) / (two$height - 10), 110 / 60)
  # A triangle in which the usual font just fits
  expect_identical(.label_font("long", "triangle", look("intercept", "long", "grow")$width + 1e-6, NA, 20), 16L)
  expect_equal(look("intercept", "long", "shrink")$width, 36.8)
  # Given sizes are exact, and a short text needs no more than the usual size
  expect_equal(look("latent", "Visual ability", "grow", width = 90, height = 90)$width, 90)
  expect_equal(look("latent", "Visual ability", "shrink", font_size = 40)[c(1, 3)], list(width = 100, font = 40))
  expect_equal(look("latent", "abc", "grow")$width, 100)

  # Only what is not the default is passed on
  expect_identical(fit("grow"), list(latent = list(fit = "grow"), intercept = list(fit = "grow")))
  expect_identical(fit(observed = "shrink", latent = "shrink"), list(observed = list(fit = "shrink")))
  for (wrong in list("large", character(), NA_character_, TRUE, c("grow", "shrink"))) {
    expect_error(plot_cfa(pc_fit("small"), text_fit = wrong), "`text_fit` must be")
  }
  expect_error(plot_cfa(pc_fit("small"), text_fit = c(factors = "grow")), "must be \"latent\", \"observed\"")

  skip_on_cran()
  # The tree makes room for larger nodes, but not if the font gets smaller
  n <- function(...) pc_nodes(pc_plot("cfa", node_labels = c(visual = "Visual ability", x1 = "Paragraph comprehension"), ...))
  grow   <- n(text_fit = "grow")
  shrink <- n(text_fit = "shrink")
  expect_equal(shrink[c("x", "y")], pc_nodes(pc_plot("cfa"))[c("x", "y")])
  expect_gt(grow["x2", "x"] - grow["x1", "x"], shrink["x2", "x"] - shrink["x1", "x"])
  expect_gt(grow["x1", "y"] - grow["visual", "y"], shrink["x1", "y"] - shrink["visual", "y"])
})

test_that("without changes, node_labels and node_style leave the diagram as it is", {
  none <- plot_cfa(pc_fit("small"), node_labels = character(), text_fit = c(latent = "shrink"),
                   node_style = list(latent = list(), observed = list(width = NULL)))
  expect_equal(none, plot_cfa(pc_fit("small")))
  expect_identical(none[[1]]$x$OnceEvents$beforeDrawing, .js_resize(), ignore_attr = TRUE)
})

test_that("large nodes get more distance in the tree and on the circle", {
  skip_on_cran()
  overlap <- function(n) {
    size <- function(given, latent, item) dplyr::coalesce(given, ifelse(n$latent, latent, item))
    half <- function(w) outer(w, w, "+") / 2
    # Intercepts have 36 units
    own <- is.na(n$attached_to)
    w <- ifelse(own, size(n$width, 100, 100), dplyr::coalesce(n$width, 36))
    h <- ifelse(own, size(n$height, 100, 50), dplyr::coalesce(n$height, 36))
    both <- abs(outer(n$x, n$x, "-")) < half(w) & abs(outer(n$y, n$y, "-")) < half(h)
    sum(both[upper.tri(both)])
  }
  large <- list(latent = list(shape = "box", width = 250, height = 200),
                observed = list(shape = "ellipse", width = 220, height = 130),
                residual = list(width = 80))
  for (args in list(list(), list(direction = "right"), list(layout = "circle"))) {
    draw <- function(...) pc_nodes(do.call(pc_plot, c(list("cfa", ...), args)))
    n <- draw(variances = "nodes", intercepts = TRUE, node_style = large)
    expect_identical(overlap(n), 0L)
    # The size of the text and colors move nothing
    same <- draw(node_style = list(latent = list(fill = "gray"), observed = list(font_size = 20)))
    expect_equal(same[c("x", "y")], draw()[c("x", "y")])
  }
  # The rows are further apart by the additional half heights, rounded up to the next line of the grid
  gap <- function(n) n["x1", "y"] - n["visual", "y"]
  flat <- list(latent = list(shape = "box", height = 108), observed = list(height = 100))
  expect_equal(gap(pc_nodes(pc_plot("cfa", node_style = flat))) - gap(pc_nodes(pc_plot("cfa"))), 25 * ceiling((4 + 25) / 25))
  # Other layouts and given coordinates keep the places
  xy <- pc_nodes(pc_plot("cfa"))[c("id", "x", "y")]
  for (layout in list("auto", xy)) {
    expect_identical(pc_nodes(pc_plot("cfa", layout = layout, node_style = large))[c("x", "y")],
                     pc_nodes(pc_plot("cfa", layout = layout))[c("x", "y")])
  }
})

test_that("wrong node_labels and node_style are errors", {
  fit <- pc_fit("small")
  for (bad in list(c(c1 = NA_character_), c(c1 = 1), list(c1 = c("a", "b")), TRUE)) {
    expect_error(plot_cfa(fit, node_labels = bad), "`node_labels` must be")
  }
  expect_error(plot_cfa(fit, node_labels = c("a", "b")), "must have names")
  expect_error(plot_cfa(fit, node_labels = c(c1 = "a", c1 = "b")), "more than one label for: c1")
  for (bad in list(function(x) x[1], nchar, function(x) NA_character_[seq_along(x)])) {
    expect_error(plot_cfa(fit, node_labels = bad), "must return one text")
  }

  style <- function(kind, ...) plot_cfa(fit, node_style = stats::setNames(list(list(...)), kind))
  expect_error(plot_cfa(fit, node_style = "box"), "`node_style` must be a list .*\"latent\"")
  expect_error(style("factors", width = 5), "Not allowed: \"factors\"")
  expect_error(style("latent", colour = "red"), "\"fill\".*Not allowed: \"colour\"")
  expect_error(style("latent", 5), "node_style$latent", fixed = TRUE)
  expect_error(style("intercept", shape = "box"), "names \"width\", \"font_size\".*Not allowed: \"shape\"")
  expect_error(style("latent", shape = "star"), "one of \"circle\"")
  expect_error(style("latent", font_style = "oblique"), "one of \"plain\"")
  expect_error(style("latent", width = 100, height = 50), "Use `shape = \"ellipse\"`")
  for (bad in list(0, -1, NA_real_, "20", c(1, 2), Inf)) {
    expect_error(style("observed", width = bad), "node_style$observed$width` must be one", fixed = TRUE)
  }
  expect_error(style("observed", border_width = -1), "0 or larger")
  expect_error(style("residual", fill = "reddd"), "reddd")
  expect_error(style("residual", fill = 2), "must be one color")
})
