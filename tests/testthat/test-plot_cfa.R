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
      path = lavaan::sem("x1 ~ x2 + x3", .hs_cont(), meanstructure = TRUE)
    )
  }
  pc_cache[[name]]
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

pc_items <- paste0("x", 1:9)

test_that("repeated calls give the same positions and leave the random numbers alone", {
  fit <- pc_fit("small")
  set.seed(1)
  before <- .Random.seed
  a <- plot_cfa(fit)
  expect_identical(.Random.seed, before)
  runif(1)
  b <- plot_cfa(fit)
  expect_identical(pc_nodes(a), pc_nodes(b))
  expect_true(all(is.finite(c(pc_nodes(a)$x, pc_nodes(a)$y))))
  # The default keeps the plain setting of the edges
  expect_true("smooth" %in% names(a[[1]]$x$edges))

  # No seed is left behind in a session without one
  old <- .Random.seed
  rm(".Random.seed", envir = globalenv())
  on.exit(assign(".Random.seed", old, envir = globalenv()))
  .compute_xy(data.frame(id = c("a", "b")), data.frame(from = "a", to = "b"))
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
})

test_that("the tree has items in model order below the middle of their factor", {
  n <- pc_nodes(plot_cfa(pc_fit("cfa"), layout = "tree"))
  expect_identical(n$id[!n$latent][order(n$x[!n$latent])], pc_items)
  expect_length(unique(n[pc_items, "y"]), 1)
  expect_length(unique(n[c("visual", "textual", "speed"), "y"]), 1)
  expect_lt(n["visual", "y"], n["x1", "y"])
  expect_equal(n["visual", "x"], mean(n[c("x1", "x2", "x3"), "x"]))
  expect_equal(n["speed", "x"], mean(n[c("x7", "x8", "x9"), "x"]))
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
    plot_cfa(pc_fit("cfa"), layout = "tree", direction = d)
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

test_that("curvature changes only the covariances of its component", {
  skip_on_cran()
  tree <- function(curvature) {
    e <- pc_edges(plot_cfa(pc_fit("mimic"), layout = "tree", curvature = curvature))
    stats::setNames(ifelse(e$smooth.enabled, e$smooth.roundness, 0), rownames(e))
  }
  default <- tree(NULL)
  # Covariance of the observed predictors, and a regression within the row of the factors
  arcs <- c(intersect(c("grade ~~ ageyr", "ageyr ~~ grade"), names(default)), "textual ~ visual")
  expect_equal(unname(default[arcs]), c(0.35, 0.35))
  expect_true(all(default[setdiff(names(default), arcs)] == 0))
  expect_equal(unname(tree(0.6)[arcs]), c(0.6, 0.35))
  expect_equal(unname(tree(0)[arcs]), c(0, 0.35))
  expect_identical(tree(c(factors = 0.6)), default)

  e <- pc_edges(plot_cfa(pc_fit("cfa"), layout = "tree", curvature = c(residuals = 0.1)))
  expect_equal(e["x1 ~~ x3", "smooth.roundness"], 0.1)
  expect_equal(e["visual ~~ speed", "smooth.roundness"], 0.35)

  # Other layouts: arcs bulge away from the center, the rest keeps its setting
  w <- plot_cfa(pc_fit("cfa"), layout = "circle", curvature = c(factors = 0.5))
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

test_that("invalid arguments of the layout are errors", {
  fit <- pc_fit("small")
  expect_error(plot_cfa(fit, layout = "star"), "`layout` must be")
  expect_error(plot_cfa(fit, layout = "tree", direction = "sideways"), "should be one of")
  expect_warning(plot_cfa(fit, direction = "up"), "`direction` is ignored")
  for (bad in list(1.2, -0.1, NA_real_)) {
    expect_error(plot_cfa(fit, curvature = bad), "between 0")
  }
  for (bad in list("0.3", c(0.1, 0.2), numeric())) {
    expect_error(plot_cfa(fit, curvature = bad), "one number")
  }
  expect_error(plot_cfa(fit, curvature = c(factor = 0.1)), "names of `curvature`")
  expect_error(plot_cfa(fit, curvature = c(factors = 0.1, factors = 0.2)), "names of `curvature`")
  expect_error(plot_cfa(pc_fit("path"), layout = "tree"), "layout = \"auto\"", fixed = TRUE)
})

test_that("a factor without indicators and circular loadings do not break the rows", {
  loadings <- tibble::tibble(from = c("f", "f", "g", "g"), to = c("a", "g", "b", "f"), op = "=~")
  level <- .tree_levels(c("a", "b", "z"), c("f", "g", "h"), loadings)
  expect_identical(level[c("a", "b", "h")], c(a = 0L, b = 0L, h = 1L))
  expect_identical(level[["z"]], max(level[c("f", "g", "h")]) + 1L)
})

test_that("the groups share one layout from the paths of all groups", {
  skip_on_cran()
  positions <- function(w) lapply(w, function(p) p$x$nodes[c("id", "x", "y")])
  hs <- .hs_cont()
  same <- .fit_hs_cont(group = "school", meanstructure = TRUE)
  p <- positions(plot_cfa(same))
  expect_length(p, 2)
  expect_identical(p[[1]], p[[2]])
  # Groups with the same structure: the layout of one group
  one <- .fit_hs_cont(meanstructure = TRUE)
  expect_equal(p[[1]], positions(plot_cfa(one))[[1]])

  # x4 is an item only in the second group
  model <- "group: 1
            f =~ x1 + x2 + x3
            group: 2
            f =~ x1 + x2 + x3 + x4"
  w <- plot_cfa(lavaan::cfa(model, hs, group = "school", meanstructure = TRUE), layout = "tree")
  p <- positions(w)
  expect_identical(p[[1]], p[[2]])
  y <- stats::setNames(p[[1]]$y, p[[1]]$id)
  expect_identical(y[["x4"]], y[["x1"]])
})
