# Layouts of plot_cfa(). In the tree, the middles of all variables are at multiples of 25, the default unit of the grid, as
# are the borders of nodes of the usual size (`.node_defaults`). Every layout is a tibble with one row per variable:
#   id              name of the variable
#   x, y            coordinates for vis.js; its y axis points down
#   level           row of the tree (0 = items), NA in the other layouts
#   side_x, side_y  unit vector that points away from the loadings in the tree, and away
#                   from the center of the graph in the other layouts
#   turned          TRUE for composites in the tree that have no `=~`: their free side is that
#                   of the items, because the arrows of their indicators come from above
#   latent, shape, half_x, half_y  is the variable latent, and shape and half the size of its node
#                   (`.variable_looks()`)
#   drawn_x         half the width of the node as it is drawn
#   beyond          how much further than usual the largest node of the row reaches, on each side of
#                   the row; 0 in the other layouts
#   beyond_residual the same for the residuals, and for more decimal places of the values on their arcs

#' Coordinates of the variables for one of the layouts of plot_cfa()
#'
#' @param observed,latent Names of the variables in model order.
#' @param edges Data frame with `from`, `to`, `op`: the union over the groups
#'   (`.union_edges()`), with the hidden helper edges.
#' @param layout `"auto"`, `"tree"`, `"circle"`, or a data frame checked by
#'   `.check_layout_table()`.
#' @param direction Direction from the factors to the items, for the tree only.
#' @param parts Variances and intercepts to be drawn (`.label_parts()`), or `NULL`. Only the
#'   tree makes room for them; the other layouts do not depend on them.
#' @param looks Tibble with `id` and the columns of `.node_looks()`, one row per variable. The tree and
#'   the circle make room for nodes that are larger than usual.
#' @param sizes List from `.part_sizes()`.
#' @param has_wide Do the values of loops have a second line with the confidence interval?
#' @param value_half Half the width and height of the values (`.value_half()`).
#' @param longer How many decimal places more than usual do the values have (`.longer_by()`)?
#' @param wide_paths Do the loadings have intervals?
#' @noRd
#' @keywords internal
.compute_layout <- function(observed, latent, edges, layout, direction = "down", parts = NULL, looks,
                            sizes, has_wide = FALSE, value_half = .value_half(), longer = 0,
                            wide_paths = FALSE) {
  looks <- looks[c("id", "latent", "shape", "half_x", "half_y", "drawn_x")]
  if (identical(layout, "tree")) {
    return(.layout_tree(observed, latent, edges, direction, parts, looks, sizes, has_wide, value_half, longer,
                        wide_paths))
  }
  xy <- if (is.data.frame(layout)) {
    layout
  } else if (identical(layout, "circle")) {
    .layout_circle(observed, latent, edges, looks)
  } else {
    .compute_xy(tibble::tibble(id = sort(c(latent, observed))), edges)
  }
  xy$level  <- NA_integer_
  xy$turned <- FALSE

  # Unit vectors away from the center; a node in the center gets "up"
  dx  <- xy$x - mean(xy$x)
  dy  <- xy$y - mean(xy$y)
  len <- sqrt(dx^2 + dy^2)
  mid <- len < 1e-8
  xy$side_x <- ifelse(mid, 0, dx / len)
  xy$side_y <- ifelse(mid, -1, dy / len)
  xy$beyond <- xy$beyond_residual <- 0
  dplyr::left_join(xy, looks, by = "id")
}

#' Edges of all groups without repetition
#'
#' An edge that a group has several times is kept as often (two factors with the same items
#' give the same hidden helper edges twice). The edges of groups with the same structure are
#' therefore exactly those of the first group.
#' @noRd
#' @keywords internal
.union_edges <- function(edges) {
  edges |>
    dplyr::select("group", "from", "to", "op") |>
    dplyr::group_by(.data$group, .data$from, .data$to, .data$op) |>
    dplyr::mutate(copy = dplyr::row_number()) |>
    dplyr::ungroup() |>
    dplyr::distinct(.data$from, .data$to, .data$op, .data$copy)
}

#' Compute 2D coordinates for nodes using igraph
#'
#' igraph::layout_nicely() starts from random positions. The fixed seed makes the result
#' reproducible; withr restores the random numbers of the user. The unit of igraph is 125, which gives nodes of the usual
#' size at least the gaps that they had with 100 when they were smaller (boxes 40 instead of 50 high).
#' @noRd
#' @keywords internal
.compute_xy <- function(nodes, edges) {
  # ensure required columns exist
  stopifnot(all(c("id") %in% names(nodes)))
  stopifnot(all(c("from","to") %in% names(edges)))

  # build an undirected graph for layout purposes
  verts <- unique(nodes["id"])
  el    <- edges[, c("from","to")]
  g     <- igraph::graph_from_data_frame(el, directed = FALSE, vertices = verts)

  xy <- withr::with_seed(
    1L,
    igraph::layout_nicely(g),
    .rng_kind        = "Mersenne-Twister",
    .rng_normal_kind = "Inversion",
    .rng_sample_kind = "Rejection"
  )

  tibble::tibble(
    id = igraph::V(g)$name,
    x  = as.numeric(xy[,1])*125,
    y  = as.numeric(xy[,2])*125
  )
}

#' Items (`to`) of the loadings in the order of their first factor in the model
#'
#' Returns the loadings with one row per item: that of its first factor.
#' @noRd
#' @keywords internal
.first_loadings <- function(loadings, latent) {
  loadings <- loadings[order(match(loadings$from, latent)), ]
  loadings[!duplicated(loadings$to), ]
}

#' Tree: items in one row, factors above them, observed predictors on top
#'
#' The indicators of a composite (`<~`) are placed like predictors of it. A composite without
#' `=~` has nothing below it; it gets as much space as its indicators need above it.
#'
#' The distances are made for nodes of the usual size. Larger ones, and larger residuals and intercepts,
#' get more, but smaller ones not less. Distances within a row are multiples of 50, so that the middle between two variables is on
#' the grid of 25 units too, and those of the rows are multiples of 25.
#' @noRd
#' @keywords internal
.layout_tree <- function(observed, latent, edges, direction, parts, looks, sizes, has_wide = FALSE,
                         value_half = .value_half(), longer = 0, wide_paths = FALSE) {
  horizontal <- direction %in% c("down", "up")
  # Half the size of the nodes along the rows, and how much more than usual they need across the rows
  size <- function(half, along) half[[if (along == horizontal) 1L else 2L]]
  half <- stats::setNames(size(looks[c("half_x", "half_y")], TRUE), looks$id)
  more <- function(ids, along) {
    has <- function(part) ids %in% parts$id[parts$part == part]
    max_residual <- max(0, size(sizes$residual[c("half_x", "half_y")], along) - .node_defaults$residual$half[1])
    has("residual") * max_residual + has("intercept") * sizes$intercept
  }
  loadings <- edges[edges$op %in% "=~", ]
  paths    <- edges[edges$op %in% c("~", "<~", "~~"), ]
  level    <- .tree_levels(observed, latent, loadings)
  top      <- max(level)

  # Composites that have no `=~`, and their indicators in the top row
  weights  <- paths[paths$op == "<~" & !paths$to %in% loadings$from, ]
  turned   <- names(level) %in% weights$to
  weights  <- weights[weights$from %in% names(level)[level == top], ]
  n_above  <- c(table(factor(weights$to[!duplicated(weights$from)], levels = names(level))))

  # Values on the arrows of residuals, and beside them those of intercepts
  on_line <- function(part) any(parts$on_line & parts$part == part)
  both <- on_line("residual") && length(intersect(parts$id[parts$part == "residual"],
                                                  parts$id[parts$part == "intercept" & parts$on_line])) > 0L

  # Coordinates along the rows. Boxes are wide and low, so a row that runs from left to right
  # needs more space per box than one that runs from top to bottom.
  row_spacing <- function(ids) {
    steps <- abs(match(paths$from, ids) - match(paths$to, ids))
    has   <- function(part) ids %in% parts$id[parts$part == part]
    if (horizontal) {
      # Arcs pass below or above the loops of the variables between their ends
      s <- if (any(has("loop")) && any(steps > 1L, na.rm = TRUE)) 200 else 150
      # The nodes are twice as far apart as the values in the middle of their arrows. Intervals are in two rows,
      # past which the arrows have to run
      # Two longer numbers per interval. Those of neighboring loadings are closer to each other than the items
      if (wide_paths) s <- s + 26 * longer
      if (both) s <- max(s, if (has_wide) 190 + 16 * longer else 4 * value_half[1] + 64)
      return(s)
    }
    if (ids[1] %in% latent) return(150)
    # Arcs between neighbors need room for their values
    s <- if (any(steps > 0L, na.rm = TRUE)) 150 else 100
    # Loops can be above the boxes (.place_parts()). Values of two lines keep 18 units from the box (loopValueAt()
    # of .js_edit_edges()) and must not reach the next one
    if (has_wide && any(has("loop"))) s <- max(s, 28 + 18 + 4 + 2 * .node_defaults$observed$half[2])
    # A variance and an intercept next to each other, also beside longer arcs and with the widest intervals
    if (any((has("residual") | has("loop")) & has("intercept"))) {
      s <- max(s, if (any(steps > 1L, na.rm = TRUE) || (has_wide && longer > 0)) 200 else 150)
    }
    s
  }
  # Distances between neighbors: at least `s`, and for large nodes a gap of 30, or in a column the usual
  # one, in which arcs and values have room
  distances <- function(ids, s) {
    if (length(ids) < 2L) return(numeric())
    i <- ids[-length(ids)]
    j <- ids[-1]
    usual <- .node_defaults[[if (ids[1] %in% latent) "latent" else "observed"]]$half[2]
    gap <- if (horizontal) 30 else s - 2 * usual
    unname(.on_grid(pmax(s, half[i] + half[j] + gap, s + more(i, TRUE) + more(j, TRUE)), 50))
  }

  pos <- stats::setNames(rep(NA_real_, length(level)), names(level))
  for (l in seq.int(0L, top)) {
    ids <- names(level)[level == l]
    if (length(ids) == 0L) next
    if (l == 0L) {
      # Items in model order, next to their first factor
      ids <- intersect(.first_loadings(loadings, latent)$to, ids)
      place <- cumsum(c(0, distances(ids, row_spacing(ids))))
      pos[ids] <- place - max(place) / 2
      next
    }
    # Factors: the mean over all their indicators. Observed predictors: the mean over the
    # variables that they predict or that predict them, and over their composites.
    if (ids[1] %in% latent) {
      near <- lapply(ids, function(i) loadings$to[loadings$from == i])
    } else {
      reg  <- paths[paths$op != "~~", ]
      near <- lapply(ids, function(i) c(reg$from[reg$to == i], reg$to[reg$from == i]))
    }
    wanted <- vapply(near, function(v) mean(pos[v], na.rm = TRUE), numeric(1))
    # Nothing to be placed next to: at the end of the row
    free <- is.na(wanted)
    wanted[free] <- if (all(free)) 0 else max(wanted[!free]) + 150
    by_place <- order(round(wanted, 6))
    ids    <- ids[by_place]
    wanted <- sort(wanted)
    space  <- distances(ids, row_spacing(ids))
    if (any(n_above[ids] > 0L)) {
      above <- names(level)[level == top]
      wide  <- pmax(1, n_above[ids]) * max(row_spacing(above), distances(above, row_spacing(above)))
      space <- .on_grid(pmax(space, (wide[-1] + wide[-length(wide)]) / 2), 50)
      # At the end of the row, without pushing the others away
      last <- sum(!free)
      if (last > 0L && any(free)) {
        wanted[-seq_len(last)] <- wanted[last] + cumsum(space[seq.int(last, length(space))])
      }
    }
    pos[ids] <- .spread(wanted, space)
  }

  # Distance of the rows: wide rows need more, for loadings that are not too flat and for
  # arcs that end below the next row
  gap   <- max(325, diff(range(pos)) / 4)
  # Room for nodes attached to factors, from which the arcs of the factors start
  if (any(parts$id %in% latent & parts$part != "loop")) {
    gap <- gap + 110 + 2 * max(more(latent, FALSE))
    if (on_line("residual")) gap <- gap + (if (both) 2 * (if (has_wide) 36 else 22) else 0) + if (has_wide) 75 else 25
  }
  gap <- .on_grid(gap)
  # Room for nodes that reach further than usual out of their row
  usual  <- ifelse(names(level) %in% latent, size(.node_defaults$latent$half, FALSE),
                   size(.node_defaults$observed$half, FALSE))
  across <- size(looks[c("half_x", "half_y")], FALSE)[match(names(level), looks$id)]
  beyond <- vapply(seq.int(0L, top), function(l) max(0, (across - usual)[level == l]), numeric(1))
  extra  <- cumsum(c(0, .on_grid(beyond[-1] + beyond[-length(beyond)])))
  depth <- -(level * gap + extra[level + 1L])

  # `depth` grows from the factors to the items
  sgn  <- if (direction %in% c("down", "right")) 1 else -1
  # Items have their free side away from the factors, all others away from the items, except
  # composites with nothing below them
  side <- ifelse(level == 0L | turned, sgn, -sgn)
  # Arcs that pass beside residuals with a wide value
  longer_x <- if (horizontal) 0 else (if (has_wide) 8 else 4) * longer
  tibble::tibble(
    id     = names(level),
    x      = unname(if (horizontal) pos else sgn * depth),
    y      = unname(if (horizontal) sgn * depth else pos),
    level  = unname(level),
    side_x = unname(if (horizontal) 0 * side else side),
    side_y = unname(if (horizontal) side else 0 * side),
    turned = turned,
    beyond = beyond[level + 1L],
    beyond_residual = max(0, size(sizes$residual[c("half_x", "half_y")], FALSE) - .node_defaults$residual$half[1]) + longer_x
  ) |>
    dplyr::left_join(looks, by = "id")
}

#' Rows of the tree
#'
#' Items are in row 0 and a factor is one row above its highest indicator (longest path along
#' `=~`). A latent variable without `=~` is in the row of the first-order factors. Observed
#' variables that measure no factor get the row on top.
#' @return Named integer vector.
#' @noRd
#' @keywords internal
.tree_levels <- function(observed, latent, loadings) {
  children <- split(loadings$to, factor(loadings$from, levels = latent))
  # `path` holds the factors above: a loading back to one of them (a cycle) is ignored
  level_of <- function(id, path = character()) {
    if (!id %in% latent) return(0L)
    path <- c(path, id)
    below <- setdiff(children[[id]], path)
    1L + max(0L, vapply(below, level_of, integer(1), path = path))
  }
  level <- vapply(c(observed, latent), level_of, integer(1))
  level[setdiff(observed, loadings$to)] <- max(level) + 1L
  level
}

#' Closest positions to the wanted ones with a minimum distance
#'
#' Least squares under the constraint that neighbors are at least `spacing` apart. After
#' subtracting the smallest allowed positions the constraint is monotonicity, so the
#' solution is an isotonic regression. Rounding it to multiples of 25 keeps the order, and with it the distances. As
#' `spacing` has multiples of 50, rounding is the same from both ends of the row, so symmetric positions stay symmetric.
#' @param wanted Sorted numeric vector.
#' @param spacing Minimum distances between the neighbors, multiples of 50, one less than `wanted` has values.
#' @noRd
#' @keywords internal
.spread <- function(wanted, spacing) {
  smallest <- cumsum(c(0, spacing))
  # round() takes the even one of two equally close numbers
  25 * round(round(stats::isoreg(wanted - smallest)$yf / 25, 6)) + smallest
}

#' Next multiple of the unit of the grid
#'
#' A unit too much is no reason for a larger distance.
#' @param x Distances.
#' @param step The unit.
#' @noRd
#' @keywords internal
.on_grid <- function(x, step = 25) step * ceiling((x - 1) / step)

#' Circle: every factor is followed by the items of which it is the first factor
#'
#' Clockwise from the top. The indicators of a composite (`<~`) follow it in the same way, unless
#' they are also items of a factor. All other variables come last. The circle is larger if neighbors would
#' otherwise be closer than 20 units.
#' @noRd
#' @keywords internal
.layout_circle <- function(observed, latent, edges, looks) {
  loadings <- edges[edges$op %in% "=~", c("from", "to")]
  weights  <- edges[edges$op %in% "<~", ]
  weights  <- weights[!weights$from %in% loadings$to, ]
  first <- .first_loadings(
    dplyr::bind_rows(loadings, tibble::tibble(from = weights$to, to = weights$from)), latent
  )
  first <- first[first$to %in% observed, ]
  ids   <- unlist(lapply(latent, function(f) c(f, first$to[first$from == f])))
  ids   <- c(ids, setdiff(observed, ids))

  n      <- length(ids)
  radius <- max(225, n * 200 / (2 * pi))
  angle  <- 2 * pi * (seq_len(n) - 1) / n
  if (n > 1L) {
    i <- match(ids, looks$id)
    j <- c(i[-1], i[1])
    # Way from one variable to the next on a circle with the radius 1. They need the gap in one direction.
    after  <- c(angle[-1], angle[1])
    way_x  <- abs(sin(after) - sin(angle))
    way_y  <- abs(cos(after) - cos(angle))
    needed <- pmin((looks$half_x[i] + looks$half_x[j] + 20) / way_x,
                   (looks$half_y[i] + looks$half_y[j] + 20) / way_y)
    radius <- max(radius, needed)
  }
  tibble::tibble(id = ids, x = radius * sin(angle), y = -radius * cos(angle))
}
