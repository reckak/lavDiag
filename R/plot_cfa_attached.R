# Variances and intercepts in plot_cfa(): loops, and nodes that are attached to a variable.
# "Parts" are the estimates to be drawn, one row per group and estimate:
#   part  "loop"      variance as a loop
#         "residual"  residual variance as a node
#         "intercept" intercept as a triangular node
#   id    the variable
# `.label_parts()` adds
#   on_line  is the value on the line (always for loops), or in the node?
#   text     what is in the node

#' Variances and intercepts to be drawn
#'
#' @param pe Table of `parameter_estimates()` with the column `group`.
#' @param variances `"none"`, `"loops"` or `"nodes"`.
#' @param zero Data frame with `group` and `lhs`: intercepts fixed to 0
#'   (`.zero_intercepts()`), or `NULL` to draw no intercepts.
#' @return Tibble with `group`, `id`, `part`, `name` (for the tooltip) and the columns of the
#'   estimates.
#' @noRd
#' @keywords internal
.diagram_parts <- function(pe, variances, zero) {
  key <- function(group, id) paste(group, id, sep = "\r")
  out <- pe[0, ]
  out$part <- character()
  out$name <- character()

  if (variances != "none") {
    v <- .named_variances(pe)
    v$part <- ifelse(v$name == "Resid. Var" & variances == "nodes", "residual", "loop")
    out <- v
  }
  if (!is.null(zero)) {
    i <- pe[pe$op == "~1", ]
    i <- i[!key(i$group, i$lhs) %in% key(zero$group, zero$lhs), ]
    i$part <- rep("intercept", nrow(i))
    i$name <- rep("Int", nrow(i))
    out <- dplyr::bind_rows(out, i)
  }
  tibble::as_tibble(out) |>
    dplyr::select("group", id = "lhs", "part", "name",
                  "est", "ci.lower", "ci.upper", "se", "z", "pvalue")
}

#' Variances with their names
#'
#' A variable is endogenous in a group, so that its variance is a residual variance, if it is an indicator there or the
#' outcome of a regression.
#' @param pe Table of `parameter_estimates()` with the column `group`.
#' @return The rows of the variances with the column `name`: `"Resid. Var"` or `"Var"`.
#' @noRd
#' @keywords internal
.named_variances <- function(pe) {
  key <- function(group, id) paste(group, id, sep = "\r")
  endogenous <- c(key(pe$group, pe$rhs)[pe$op == "=~"], key(pe$group, pe$lhs)[pe$op == "~"])
  out <- pe[pe$op == "~~" & pe$lhs == pe$rhs, ]
  out$name <- ifelse(key(out$group, out$lhs) %in% endogenous, "Resid. Var", "Var")
  out
}

#' Intercepts and means that the model fixes to 0
#'
#' Read from the parameter table: a free or constrained parameter can be estimated near 0, and
#' the mean of an exogenous covariate comes from the data (`exo`), although it is not free.
#' @noRd
#' @keywords internal
.zero_intercepts <- function(fit) {
  pt <- lavaan::parTable(fit)
  exo <- if (is.null(pt$exo)) 0L else pt$exo
  zero <- pt$op == "~1" & pt$free == 0L & exo == 0L & pt$est == 0
  data.frame(group = pt$group[zero], lhs = pt$lhs[zero])
}

#' Places of the variances and intercepts around their variables
#'
#' Every variable has at most two places: one for its variance and one for its intercept. The
#' places are the same in all groups. They are searched within 90 degrees around the free side
#' of the variable (`side_x`, `side_y` of the layout), so that they stay clear of the edges, of
#' the other variables and of each other; without obstacles they are symmetric.
#'
#' With values on the arrows of residuals, a variable can have two of them next to each other. Their rectangles, arrows and
#' nodes must then keep clear of each other and of everything else (`depth()`), and the arrow of a residual can be
#' longer than usual, so that its value is further out than that of the intercept. In this case, the variables of a row of
#' the tree with the same kinds of parts get the same directions and lengths (`place_row()`): the pattern that overlaps
#' something at as few of them as possible and has the lowest cost for the whole row. Only the variables where it
#' overlaps something get another place, as close to it as possible.
#'
#' @param parts Tibble from `.label_parts()`.
#' @param coords Layout from `.compute_layout()`.
#' @param lines Points on the edges that are drawn (`.edge_points()`).
#' @param fixed Result of an earlier call, whose places for the variances are kept: the
#'   covariances of residuals can only be in `lines` when the residuals have their places.
#' @param wide Do the values have a second line with the confidence interval? They are then about 90 units
#'   wide, so the value of an intercept is further out than that of a loop, not beside it.
#' @param value_size Font size of the values. Values larger than 14 get more room.
#' @param sizes List from `.part_sizes()`. Larger residuals and intercepts are further out.
#' @param has_stars Can the values have stars?
#' @param digits Decimal places of the values. With more than two, they get more room.
#' @param arc_ends Boxes at the middle of whose free side arcs end (trees to the right or left). Their loops are above or
#'   below them, and the arrows of residuals and intercepts end beside the middle.
#' @return Tibble with `id`, `part`, `x`, `y` and `angle` (radians, counterclockwise from the
#'   right, as vis.js measures the angle of loops).
#' @noRd
#' @keywords internal
.place_parts <- function(parts, coords, lines, fixed = NULL, wide = FALSE, value_size = 14,
                         sizes = .part_sizes(list(), parts), arc_ends = character(), has_stars = FALSE, digits = 2L) {
  on_line <- vapply(c(residual = "residual", intercept = "intercept"),
                    function(part) any(parts$on_line[parts$part == part]), NA)
  kinds <- lapply(split(parts$part, factor(parts$id, levels = coords$id)), unique)
  coords <- as.list(coords)
  labels <- as.list(lines[lines$t == 0.5, c("x", "y")])
  lines  <- as.list(lines[c("x", "y")])
  line_values <- labels

  # Approximate sizes of the variables, and of the parts: distance of the middle from the
  # border of the variable, and radius with some space
  half_x <- coords$half_x
  half_y <- coords$half_y
  # Names can be wider than the usual box. In a column, the widest one counts for all, so that the parts are in line
  is_column <- coords$side_x != 0 & !is.na(coords$level)
  reach_x <- half_x + is_column * stats::ave(pmax(0, coords$drawn_x - half_x), coords$level, FUN = max)
  usual  <- .node_defaults$residual$half[1]
  larger <- c(residual = max(0, sizes$residual$half_x - usual, sizes$residual$half_y - usual), loop = 0,
              intercept = sizes$intercept)
  far    <- c(residual = 75, loop = 15, intercept = 75)
  radius <- c(residual = usual + 6, loop = 34, intercept = 25) + larger
  # Values larger than the usual ones: how much larger, and the height and width that this adds
  more   <- max(value_size / 14, 1) - 1
  higher <- more * if (wide) 28 else 14
  wider  <- more * if (wide) 86 else 45

  # Half the size of the values, and how far the middle of a node is behind the end of its arrow
  value_half <- .value_half(wide, has_stars, value_size, digits)
  value_x <- value_half[1]
  value_y <- value_half[2]
  # More decimal places than usual make them wider
  longer_x <- value_x - .value_half(wide, has_stars, value_size)[1]
  wider    <- wider + 2 * longer_x
  label_wide <- (if (wide) 2.5 else 1) * value_x / (value_x - longer_x)
  behind  <- c(residual = usual, intercept = 16) + larger[c("residual", "intercept")]
  values  <- list(x = numeric(), y = numeric())
  solids  <- list(x = numeric(), y = numeric(), size = numeric())
  points  <- lines
  # How far rectangles around points overlap, in the direction in which it is less. One row per point of `a`
  depth <- function(a, b, half_x, half_y) {
    across <- function(u, v, half) rep(rep_len(half, length(v)), each = length(u)) - abs(outer(u, v, "-"))
    pmax(pmin(across(a$x, b$x, half_x), across(a$y, b$y, half_y)), 0)
  }
  # Points on the arrow of a part, as shares of the way between the borders
  arrow_points <- function(k, cand, share) {
    list(x = coords$x[k] + cand$dir_x * (cand$border + share * cand$length),
         y = coords$y[k] + cand$dir_y * (cand$border + share * cand$length))
  }
  # Cost of the candidates of a part next to everything that has its place already
  crowded <- function(k, cand, next_to) {
    one  <- function(half_x, half_y, b) rowSums(depth(cand$value, b, half_x, half_y))
    most <- function(m) if (ncol(m) > 0L) apply(m, 1L, max) else 0
    shares <- seq(0.1, 1, by = 0.15)
    out <- if (length(values$x) == 0L) 0 else {
      rowSums(depth(cand, values, value_x + cand$size + 3, value_y + cand$size + 3)) +
        Reduce(pmax, lapply(shares, function(share) {
          most(depth(arrow_points(k, cand, share), values, value_x + 3, value_y + 3))
        }))
    }
    if (is.null(cand$value)) return(3 * out)
    others <- list(x = coords$x[-k], y = coords$y[-k])
    nodes  <- list(x = c(taken$x, next_to$x), y = c(taken$y, next_to$y))
    radius_of <- c(taken$radius, rep(radius[["residual"]], length(next_to$x))) - 6
    3 * (out + one(half_x[-k] + value_x + 4, half_y[-k] + value_y + 4, others) +
           one(radius_of + value_x, radius_of + value_y, nodes) +
           one(2 * value_x + 4, 2 * value_y + 4, values) +
           most(depth(cand$value, points, value_x + 3, value_y + 3)))
  }
  # One of the candidates
  one_candidate <- function(cand, i) {
    lapply(cand, function(v) if (is.list(v)) lapply(v, `[`, i) else if (length(v) > 1L) v[i] else v)
  }
  # How far the parts `a` of one variable and `b` of another (or the same) one overlap. With `all`, one row per
  # candidate of `a` and one column per candidate of `b`, otherwise one number per candidate of both
  clash <- function(a, b, space = 1, all = TRUE) {
    less <- if (all) function(u, v) outer(u, v, "-") else `-`
    over <- function(p, q, half_x, half_y) pmax(pmin(half_x - abs(less(p$x, q$x)), half_y - abs(less(p$y, q$y))), 0)
    shares <- seq(0.1, 1, by = 0.15)
    # The end of an arrow at its own variable, where both arrows meet, does not count
    own  <- a$k == b$k
    if (own) shares <- shares[-1]
    points <- function(v, share) arrow_points(v$k, v, share)
    size <- a$size + b$size + space
    out  <- if (a$size > 0 && b$size > 0) over(a, b, size, size) else 0
    if (!is.null(a$value) && !is.null(b$value)) out <- out + over(a$value, b$value, 2 * value_x + space, 2 * value_y + space)
    if (!is.null(a$value)) out <- out + over(a$value, b, value_x + b$size + space, value_y + b$size + space)
    if (!is.null(b$value)) out <- out + over(a, b$value, value_x + a$size + space, value_y + a$size + space)
    for (share in shares) {
      p <- points(a, share)
      q <- points(b, share)
      if (!is.null(a$value)) out <- out + over(a$value, q, value_x + space, value_y + space)
      if (!is.null(b$value)) out <- out + over(p, b$value, value_x + space, value_y + space)
      if (a$size > 0 && !own) out <- out + over(a, q, a$size + space, a$size + space)
      if (b$size > 0 && !own) out <- out + over(p, b, b$size + space, b$size + space)
    }
    out
  }
  # The same for the parts of two variables with the same pattern, and the cost of being close
  between <- function(a, b, n) {
    sum_of <- function(space) {
      out <- matrix(0, n[1], n[2]) + clash(a[[1]], b[[1]], space, FALSE)
      if (length(a) > 1L) {
        out <- out + rep(clash(a[[2]], b[[2]], space, FALSE), each = n[1]) +
          as.vector(clash(a[[1]], b[[2]], space)) + as.vector(clash(b[[1]], a[[2]], space))
      }
      out
    }
    list(overlap = sum_of(1), close = 3 * sum_of(4))
  }
  # How far the parts of a variable overlap each other and everything that has its place already. A variance that
  # keeps its place does not count: the arcs between residuals end at it
  overlap_of <- function(k, one, two) {
    is_kept <- any(fixed$id == coords$id[k] & fixed$part == one$part)
    alone <- function(cand) {
      on <- function(p, b, half_x, half_y) rowSums(depth(p, b, half_x + 1, half_y + 1))
      boxes <- coords[c("x", "y")]
      out <- cand$hard
      if (cand$size > 0) {
        out <- out + on(cand, lapply(boxes, `[`, -k), half_x[-k] + cand$size, half_y[-k] + cand$size) +
          on(cand, solids, solids$size + cand$size, solids$size + cand$size) + on(cand, points, cand$size, cand$size) +
          on(cand, values, value_x + cand$size, value_y + cand$size)
        for (share in seq(0.1, 1, by = 0.15)) {
          p <- arrow_points(k, cand, share)
          out <- out + on(p, values, value_x, value_y) + on(p, solids, solids$size, solids$size)
        }
      }
      if (!is.null(cand$value)) {
        out <- out + on(cand$value, boxes, half_x + value_x, half_y + value_y) + on(cand$value, points, value_x, value_y) +
          on(cand$value, solids, solids$size + value_x, solids$size + value_y) +
          on(cand$value, values, 2 * value_x, 2 * value_y)
      }
      out
    }
    first <- if (is_kept) 0 * one$hard else alone(one)
    if (is.null(two)) return(as.matrix(first))
    outer(first, alone(two), "+") + clash(one, two)
  }

  # Residuals that get their place later. Nodes of the usual size leave enough room without this
  usual_x <- ifelse(coords$latent, .node_defaults$latent$half[1], .node_defaults$observed$half[1])
  usual_y <- ifelse(coords$latent, .node_defaults$latent$half[2], .node_defaults$observed$half[2])
  later <- if (any(larger > 0) || any(half_x != usual_x | half_y != usual_y)) {
    fixed[fixed$part == "residual", ]
  }

  degrees <- seq(-90, 90, by = 10)
  placed  <- list()
  taken   <- list(x = numeric(), y = numeric(), radius = numeric())
  # A variable whose parts get their places: the candidates, `candidates()`, and `first`, its variance, if there is one.
  # `group` are the variables that get theirs at the same time
  variable <- function(k, group = k) {
    kind <- kinds[[k]]
    # A variable can be exogenous in one group and endogenous in another
    first <- if ("residual" %in% kind) "residual" else if ("loop" %in% kind) "loop"

    # Directions of the candidates: 0 degrees is the free side; along the row of the tree, the
    # angle grows from left to right or from top to bottom
    next_to <- later[match(later$id, coords$id) > k & !later$id %in% coords$id[group], ]
    s <- c(coords$side_x[k], coords$side_y[k])
    t <- if (is.na(coords$level[k])) c(-s[2], s[1]) else abs(rev(s))
    a <- degrees * pi / 180
    dir_x <- cos(a) * s[1] + sin(a) * t[1]
    dir_y <- cos(a) * s[2] + sin(a) * t[2]
    border <- .border_distance(coords$shape[k], reach_x[k], half_y[k], dir_x, dir_y)

    candidates <- function(part) {
      # Longer arrows, if the values of the residual and the intercept would be next to each other
      longer <- if (part == "residual" && on_line[["residual"]] && on_line[["intercept"]] && "intercept" %in% kind) {
        rep(0:5 * (value_y + 3), each = length(degrees))
      } else {
        0
      }
      i <- rep_len(seq_along(degrees), max(length(longer), length(degrees)))
      degrees <- degrees[i]
      a       <- a[i]
      dir_x   <- dir_x[i]
      dir_y   <- dir_y[i]
      border  <- border[i]
      # The value of an intercept is in the middle of its arrow. It needs more space if the
      # arrow is flat.
      out <- far[[part]] + larger[[part]] + 0 * dir_x
      if (part == "residual") {
        res <- sizes$residual
        out <- far[[part]] + pmax(0, .border_distance(res$shape, res$half_x, res$half_y, dir_x, dir_y) - usual)
      }
      if (part != "loop" && on_line[[part]]) {
        out <- out + (if (wide) 75 else 25) * abs(dir_x) + wider * abs(dir_x) + higher * abs(dir_y) + longer
      }
      if (part == "intercept") {
        # Behind the value of the loop; if the free side is to the right or left, they are above each other
        if ("loop" %in% kind) out <- out + ((if (wide) 55 else 0) + 2 * higher) * abs(s[2])
      } else if (part == "residual" && "intercept" %in% kind && on_line[["intercept"]]) {
        # Behind the value of the intercept
        out <- out + 1.6 * higher * abs(dir_y)
      }
      # In the tree, a part that is straight beside or below its variable is on the grid, as the variable is
      if (part != "loop" && !is.na(coords$level[k])) {
        straight <- degrees == 0
        out[straight] <- .on_grid(border[straight] + out[straight]) - border[straight]
      }
      x <- coords$x[k] + dir_x * (border + out)
      y <- coords$y[k] + dir_y * (border + out)
      label_x <- coords$x[k] + dir_x * (border + out / 2)
      label_y <- coords$y[k] + dir_y * (border + out / 2)
      cost <- vapply(seq_along(a), function(i) {
        d_lines <- sqrt((lines$x - x[i])^2 + (lines$y - y[i])^2)
        d_nodes <- sqrt(pmax(abs(coords$x - x[i]) - half_x, 0)^2 +
                          pmax(abs(coords$y - y[i]) - half_y, 0)^2)[-k]
        d_parts <- c(sqrt((taken$x - x[i])^2 + (taken$y - y[i])^2) - taken$radius,
                     sqrt((next_to$x - x[i])^2 + (next_to$y - y[i])^2) - radius[["residual"]])
        d_label <- if (part != "loop") {
          sqrt(((labels$x - label_x[i]) / label_wide)^2 + (labels$y - label_y[i])^2)
        }
        # Values of the lines with an interval that the node would cover
        hidden <- if (wide && part != "loop") {
          pmin(value_x + behind[[part]] - abs(line_values$x - x[i]), value_y + behind[[part]] - abs(line_values$y - y[i]))
        }
        max(0, radius[[part]] - d_lines) + 0.5 * max(0, 32 + higher - d_label) + 2 * max(0, hidden) +
          2 * sum(pmax(0, radius[[part]] - c(d_nodes, d_parts)))
      }, numeric(1))
      at_middle <- rep(FALSE, length(a))
      if (coords$id[k] %in% arc_ends) {
        at_middle <- if (part == "loop") abs(degrees) < 90 else border * abs(sin(a)) < 12
        cost[at_middle] <- cost[at_middle] + 1000
      }
      cand <- list(x = x, y = y, cost = cost + 0.15 * abs(degrees) + (0.1 + 0.15 * abs(sin(a))) * longer, dir_x = dir_x, dir_y = dir_y,
                   degrees = degrees)
      if (!on_line[["residual"]]) return(cand)
      cand$k    <- k
      cand$part <- part
      cand$choice <- seq_along(a)
      cand$hard <- 1000 * at_middle
      # The visible part of the arrow, and the value in its middle
      cand$border <- border
      cand$size   <- if (part == "loop") 0 else behind[[part]]
      cand$length <- if (part == "loop") 0 * border else rep_len(out - behind[[part]], length(a))
      if (part == "loop") {
        # As far out as loopValueAt() of .js_edit_edges() puts it
        by <- border + pmax(28, if (wide || longer_x > 0) 18 + value_x * abs(dir_x) + value_y * abs(dir_y) else 0)
        cand$value <- list(x = coords$x[k] + dir_x * by, y = coords$y[k] + dir_y * by)
      } else if (on_line[[part]]) {
        cand$value <- arrow_points(k, cand, 0.5)
      }
      cand$cost <- cand$cost + crowded(k, cand, next_to)
      cand
    }
    need <- function() {
      # Large values beside a column of variables fit best if both are close to the free side
      beside <- more > 0 && abs(s[2]) < 0.5
      need <- if (first == "loop" && !beside) 55 else 40
      # These degrees are for a variable of the usual size; they are about 1.6 units each
      need <- need + 0.6 * (larger[[first]] + larger[["intercept"]] + longer_x)
      side <- function(x, y) .border_distance("box", x, y, s[1], s[2]) + far[[first]]
      need * side(usual_x[k], usual_y[k]) / side(half_x[k], half_y[k])
    }
    # Cost of each pair of candidates for the variance and the intercept: far enough from each other, and close to
    # the free side
    pairs <- function(one, two) {
      cost <- outer(one$cost, two$cost, "+") +
        2 * pmax(0, (if (on_line[["residual"]]) 20 else need()) - outer(one$degrees, two$degrees, function(i, j) j - i)) +
        0.1 * abs(outer(one$degrees, two$degrees, "+"))
      if (on_line[["residual"]]) cost <- cost + 3 * clash(one, two, 4)
      cost
    }
    list(k = k, first = first, pairs = pairs, overlap = function(one, two) overlap_of(k, one, two), has_intercept = "intercept" %in% kind, candidates = candidates,
         # Variance: only the earlier place, if there is one
         keep = fixed$choice[fixed$id == coords$id[k] & fixed$part %in% first])
  }
  add <- function(k, part, cand, i, choice = i) {
    loop <- part == "loop"
    placed[[length(placed) + 1L]] <<- tibble::tibble(
      id = coords$id[k], part = part, choice = choice, angle = atan2(-cand$dir_y[i], cand$dir_x[i]),
      x = if (loop) coords$x[k] else cand$x[i], y = if (loop) coords$y[k] else cand$y[i]
    )
    taken <<- list(x = c(taken$x, cand$x[i]), y = c(taken$y, cand$y[i]),
                   radius = c(taken$radius, radius[[part]]))
    if (!is.null(cand$value)) {
      values <<- list(x = c(values$x, cand$value$x[i]), y = c(values$y, cand$value$y[i]))
    }
    if (loop) return(invisible())
    solids <<- list(x = c(solids$x, cand$x[i]), y = c(solids$y, cand$y[i]), size = c(solids$size, behind[[part]]))
    # The node and its arrow are obstacles for the parts of the next variables
    w <- c(0.8, 0.6, 1)
    arrow <- list(x = coords$x[k] + w * (cand$x[i] - coords$x[k]),
                  y = coords$y[k] + w * (cand$y[i] - coords$y[k]))
    lines  <<- list(x = c(lines$x, arrow$x), y = c(lines$y, arrow$y))
    if (!is.null(cand$border)) for (share in seq(0.1, 1, by = 0.1)) {
      at <- arrow_points(k, lapply(cand, function(v) if (length(v) > 1L && is.numeric(v)) v[i] else v), share)
      points <<- list(x = c(points$x, at$x), y = c(points$y, at$y))
    }
    labels <<- list(x = c(labels$x, arrow$x[-1]), y = c(labels$y, arrow$y[-1]))
  }
  # `like` is the pattern of the other variables in the row, two numbers of candidates
  place_one <- function(k, like = NULL) {
    v <- variable(k)
    unlike <- function(cand, i) 0.1 * abs(cand$degrees - cand$degrees[i]) + 0.1 * abs(cand$length - cand$length[i])
    if (is.null(v$first) || !v$has_intercept) {
      part <- if (is.null(v$first)) "intercept" else v$first
      cand <- v$candidates(part)
      cost <- cand$cost
      if (!is.null(like)) cost <- cost + 3 * c(v$overlap(cand, NULL)) + unlike(cand, like[1])
      add(k, part, cand, if (length(v$keep)) v$keep else which.min(cost))
    } else {
      # Both: the variance first, then the intercept, far enough from each other
      one <- v$candidates(v$first)
      two <- v$candidates("intercept")
      if (length(v$keep)) one$cost[-v$keep] <- Inf
      cost <- v$pairs(one, two)
      if (!is.null(like)) {
        cost <- cost + 3 * v$overlap(one, two) + outer(unlike(one, like[1]), unlike(two, like[2]), "+")
      }
      best <- arrayInd(which.min(cost), dim(cost))
      add(k, v$first, one, best[1])
      add(k, "intercept", two, best[2])
    }
  }

  # The same pattern (direction and length of the arrows) for the variables of a row, as far as nothing overlaps
  place_row <- function(row) {
    all <- lapply(row, function(k) {
      v <- variable(k, row)
      parts <- c(v$first, if (v$has_intercept) "intercept")
      v$cand <- lapply(stats::setNames(nm = parts), v$candidates)
      # Only the earlier place, if there is one. It can be another one for each variable
      if (length(v$keep)) v$cand[[1]] <- one_candidate(v$cand[[1]], v$keep)
      v
    })
    count <- lengths(lapply(all[[1]]$cand, `[[`, "x"))
    n <- c(count, 1L)[1:2]
    # Cost of each pattern for the whole row, and how many variables cannot have it
    cost <- bad <- matrix(0, n[1], n[2])
    alone <- lapply(all, function(v) v$overlap(v$cand[[1]], if (length(v$cand) > 1L) v$cand[[2]]))
    for (m in seq_along(all)) {
      cand <- all[[m]]$cand
      cost <- cost + as.vector(if (length(cand) > 1L) all[[m]]$pairs(cand[[1]], cand[[2]]) else cand[[1]]$cost)
      bad  <- bad + as.vector(alone[[m]] > 0)
    }
    # Variables that are close to each other. In a regular row, most pairs have the same distance
    known <- list()
    place <- cbind(coords$x[row], coords$y[row], half_x[row], half_y[row])
    for (i in seq_along(row)[-1]) for (j in seq_len(i - 1L)) {
      way <- place[i, 1:2] - place[j, 1:2]
      if (sum(abs(way)) > 600) next
      key <- paste(c(round(way, 3), place[i, 3:4], place[j, 3:4], all[[i]]$keep, all[[j]]$keep), collapse = " ")
      if (is.null(known[[key]])) known[[key]] <- between(all[[i]]$cand, all[[j]]$cand, n)
      bad  <- bad + (known[[key]]$overlap > 0)
      cost <- cost + known[[key]]$close
    }
    best <- arrayInd(which.min(ifelse(bad == min(bad), cost, Inf)), dim(bad))
    other <- integer()
    for (m in seq_along(all)) {
      here <- Map(one_candidate, all[[m]]$cand, best[seq_along(all[[m]]$cand)])
      # Also next to those that have the pattern already
      if (alone[[m]][best] == 0 && overlap_of(row[m], here[[1]], if (length(here) > 1L) here[[2]]) == 0) {
        for (p in names(here)) add(row[m], p, here[[p]], 1L, choice = here[[p]]$choice)
      } else {
        other <- c(other, m)
      }
    }
    for (m in other) {
      like <- best
      if (length(all[[m]]$keep)) like[1] <- all[[m]]$keep
      place_one(row[m], like)
    }
  }

  rows <- which(lengths(kinds) > 0L)
  if (on_line[["residual"]] && !anyNA(coords$level)) {
    key <- vapply(rows, function(k) {
      paste(c(coords$level[k], coords$side_x[k], coords$side_y[k], sort(kinds[[k]])), collapse = " ")
    }, "")
    for (row in split(unname(rows), factor(key, unique(key)))) if (length(row) > 1L) place_row(row) else place_one(row)
  } else {
    for (k in rows) place_one(k)
  }
  out <- dplyr::bind_rows(placed)

  # Exogenous in one group only: the loop takes the place of the residual
  both <- names(kinds)[vapply(kinds, function(k) all(c("loop", "residual") %in% k), NA)]
  loops <- out[out$part == "residual" & out$id %in% both, ]
  loops$part <- rep("loop", nrow(loops))
  dplyr::bind_rows(out, loops)[c("id", "part", "x", "y", "angle", "choice")]
}

#' Height of the control point of an arc as a share of the distance between its ends
#'
#' The curve reaches half of this height. From -1 to 1, the formula is that of vis.js; further out, the
#' height is the curvature itself, which continues it (the height is 1 at 1). `heightOf()` in
#' `.js_edit_edges()` is the same.
#' @param bend Curvature, positive for `curvedCW`.
#' @noRd
#' @keywords internal
.bend_height <- function(bend) {
  ifelse(abs(bend) > 1, bend, (0.5 + abs(bend) / 2) * sin(bend * pi / 2))
}

#' Points on edges
#'
#' Arcs are computed like in `net.lavDiagVia()` of `.js_edit_edges()`: quadratic curves whose control
#' point is above the middle of the line, at the height `.bend_height()`.
#' @param edges Edges after `.set_curvature()`.
#' @param a,b Coordinates (`x`, `y`) of their ends, one row per edge.
#' @return Tibble with `x`, `y` and `t`, the position on the edge from 0 to 1.
#' @noRd
#' @keywords internal
.edge_points <- function(edges, a, b) {
  bend <- if (!"smooth.enabled" %in% names(edges)) {
    rep(0, nrow(edges))
  } else {
    is_arc <- edges$smooth.enabled & edges$smooth.type != "diagonalCross"
    ifelse(is_arc, edges$smooth.roundness, 0) * ifelse(edges$smooth.type == "curvedCW", 1, -1)
  }
  # Control point of the curve; in the middle of the line without bend
  height <- .bend_height(bend)
  via_x  <- (a$x + b$x) / 2 + height * (b$y - a$y)
  via_y  <- (a$y + b$y) / 2 - height * (b$x - a$x)
  t <- seq(0, 1, by = 0.025)
  curve <- function(p0, p1, p2) {
    as.vector(outer(p0, (1 - t)^2) + outer(p1, 2 * t * (1 - t)) + outer(p2, t^2))
  }
  tibble::tibble(x = curve(a$x, via_x, b$x), y = curve(a$y, via_y, b$y),
                 t = rep(t, each = nrow(edges)))
}

#' Ids for attached nodes that no variable has
#'
#' @param parts Names of the parts, e.g. `"residual"`.
#' @param ids Names of the variables they belong to.
#' @param variables Names of all variables of the model.
#' @noRd
#' @keywords internal
.part_ids <- function(parts, ids, variables) {
  out <- paste0(parts, ":", ids)
  # The same prefix for all, so that they stay different from each other
  while (any(out %in% variables)) out <- paste0(".", out)
  out
}

#' Add variances and intercepts to the nodes and edges
#'
#' @param nodes,edges Nodes with coordinates, and edges after `.set_curvature()`.
#' @param parts Tibble from `.label_parts()`.
#' @param curve Function that sets the curvature of edges for given coordinates of their ends.
#' @param arc_ends Variables at whose free side other lines will end (`.mi_arc_ends()`).
#' @param style List from `.check_node_style()`.
#' @param numbers List from `.check_numbers()`.
#' @inheritParams .place_parts
#' @return List with `nodes` and `edges`. Attached nodes have the name of their variable in
#'   `attached_to`.
#' @noRd
#' @keywords internal
.add_parts <- function(nodes, edges, parts, coords, latent, curve, wide = FALSE,
                       value_size = 14, style = list(), arc_ends = character(), has_stars = FALSE,
                       numbers) {
  parts$node  <- .part_ids(parts$part, parts$id, coords$id)
  sizes <- .part_sizes(style, parts)
  parts$title <- .estimate_title(parts, parts$name, numbers$tooltip)

  key   <- function(group, id) paste(group, id, sep = "\r")
  start <- coords[match(edges$from, coords$id), c("x", "y")]
  end   <- coords[match(edges$to, coords$id), c("x", "y")]

  # Covariances connect the residuals of their variables, where there are any
  residual <- parts[parts$part == "residual", c("group", "id", "node")]
  is_cov <- edges$op %in% "~~"
  from   <- ifelse(is_cov, match(key(edges$group, edges$from), key(residual$group, residual$id)), NA)
  to     <- ifelse(is_cov, match(key(edges$group, edges$to), key(residual$group, residual$id)), NA)
  moved  <- !is.na(from) | !is.na(to)

  # The default places at the sides of boxes, also those of the arcs
  is_arc <- edges$op %in% c("~~", "~", "<~") & !moved
  at     <- function(id, side) id[is_arc & edges[["side_end"]] %in% c(side, "both")]
  arc_ends <- union(arc_ends, c(at(edges$from, "from"), at(edges$to, "to")))

  # Edges are obstacles, with several groups only once
  once   <- !edges$hidden & !duplicated(edges[c("from", "to", "op")])
  points <- function(rows) {
    at <- .side_points(edges, start, end, coords)
    dplyr::bind_rows(.edge_points(edges[rows, ], at$start[rows, ], at$end[rows, ]),
                     .arc_starts(coords[coords$id %in% arc_ends, ]))
  }
  places <- .place_parts(parts, coords, points(once & !moved), wide = wide, value_size = value_size,
                         sizes = sizes, arc_ends = arc_ends, has_stars = has_stars, digits = numbers$digits)
  if (any(moved)) {
    residual <- dplyr::left_join(residual, places[places$part == "residual", ], by = "id")
    start[!is.na(from), ] <- residual[from[!is.na(from)], c("x", "y")]
    end[!is.na(to), ]     <- residual[to[!is.na(to)], c("x", "y")]
    edges  <- curve(edges, start, end, .beyond_ends(edges, coords, !is.na(from), !is.na(to)))
    edges$from <- dplyr::coalesce(residual$node[from], edges$from)
    edges$to   <- dplyr::coalesce(residual$node[to], edges$to)
    # Residuals have no fixed ends
    if ("side_end" %in% names(edges)) edges <- .add_side_ends(edges, coords)
    places <- .place_parts(parts, coords, points(once), fixed = places, wide = wide,
                           value_size = value_size, sizes = sizes, arc_ends = arc_ends, has_stars = has_stars,
                           digits = numbers$digits)
  }

  parts <- dplyr::left_join(parts, places, by = c("id", "part"))

  loop   <- parts$part == "loop"
  is_int <- parts$part == "intercept"
  new_edges <- parts |>
    dplyr::transmute(
      from = ifelse(loop, .data$id, .data$node),
      to   = .data$id,
      group = .data$group,
      op   = unname(c(loop = "~~", residual = "residual", intercept = "~1")[.data$part]),
      est = .data$est, ci.lower = .data$ci.lower, ci.upper = .data$ci.upper,
      se = .data$se, z = .data$z, pvalue = .data$pvalue,
      arrows = ifelse(loop, "to;from", "to"),
      hidden = FALSE,
      smooth = FALSE,
      width  = 1.5,
      `color.opacity` = 0.7,
      label  = ifelse(.data$on_line, .value_text(.data$est, ifelse(is_int, "~1", "~~"), numbers), NA_character_),
      title  = .data$title
    )
  if (any(loop)) {
    # The loop is 1.4 times as wide as a flat or narrow node, so that it always meets its border
    at <- match(parts$id, coords$id)
    new_edges$selfReference.size  <- ifelse(
      loop, pmin(28, 1.4 * pmin(coords$half_x, coords$half_y)[at]), NA
    )
    new_edges$selfReference.angle <- NA_real_
    # Many loops have the same angle
    turns <- dplyr::distinct(tibble::tibble(angle = parts$angle[loop],
                                            latent = parts$id[loop] %in% latent))
    turned <- mapply(.loop_angle, turns$angle, turns$latent)
    new_edges$selfReference.angle[loop] <- turned[
      match(paste(parts$angle[loop], parts$id[loop] %in% latent), paste(turns$angle, turns$latent))
    ]
    new_edges$selfReference.renderBehindTheNode <- ifelse(loop, TRUE, NA)
  }
  if ("smooth.enabled" %in% names(edges)) {
    new_edges$smooth <- NULL
    new_edges$smooth.enabled   <- FALSE
    new_edges$smooth.type      <- "curvedCW"
    new_edges$smooth.roundness <- 0
  }

  new_nodes <- parts[!loop, ] |>
    dplyr::transmute(
      group = .data$group,
      id = .data$node,
      latent = FALSE,
      label = .data$text,
      shape = ifelse(is_int[!loop], "triangle", "circle"),
      size  = ifelse(is_int[!loop], 16, NA),
      `font.size` = 16L,
      `color.background` = "white",
      `color.border`     = "black",
      title = .data$title,
      x = .data$x,
      y = .data$y,
      attached_to = parts$id[!loop]
    )
  if (nrow(new_nodes) > 0L) {
    on_line <- parts$on_line[!loop]
    is_int  <- is_int[!loop]
    # Without changes, the data of the diagram stay what they were
    if (length(style) == 0L && all(on_line == is_int)) {
      new_nodes$widthConstraint.minimum <- .least_text(.node_defaults$residual$sizes$circle[1], !is_int)
      if (any(is_int)) {
        labels <- new_nodes$label[is_int]
        new_nodes$font.size[is_int] <- .node_looks("intercept", labels, own = rep(TRUE, length(labels)))$font
      }
    } else {
      kind  <- ifelse(is_int, "intercept", "residual")
      looks <- .node_looks("residual", new_nodes$label, style$residual)
      for (k in unique(kind)) {
        here <- kind == k
        looks[here, ] <- .node_looks(.part_kind(k, on_line[here][1]), new_nodes$label[here], style[[k]], on_line[here])
      }
      new_nodes$shape <- looks$shape
      new_nodes$font.size <- looks$font
      # vis.js draws a triangle 2.3 times as wide as its size
      new_nodes$size[is_int] <- looks$width[is_int] / 2.3
      looks[is_int, c("width", "height")] <- NA
      new_nodes <- .add_style(new_nodes, kind, looks, style)
    }
    nodes <- dplyr::bind_rows(nodes, new_nodes)
  }
  list(nodes = nodes, edges = dplyr::bind_rows(edges, new_edges))
}

#' Points on the first part of arcs that start at the free sides of boxes, in both directions
#' @param coords Rows of the layout from `.compute_layout()`.
#' @return Tibble like that of `.edge_points()`.
#' @noRd
#' @keywords internal
.arc_starts <- function(coords) {
  out <- expand.grid(k = seq_len(nrow(coords)), step = c(0, 8, 16, 24), up = c(-1, 1))
  tibble::tibble(x = coords$x[out$k] + coords$side_x[out$k] * (coords$drawn_x[out$k] + out$step),
                 y = coords$y[out$k] + out$up * out$step, t = 0)
}

#' How much further than usual do the nodes at the ends of arcs reach?
#'
#' For `beyond` of `.set_curvature()`.
#' @param edges Edges between variables.
#' @param coords Layout from `.compute_layout()`.
#' @param from,to Does the edge start or end at the residual of its variable instead?
#' @noRd
#' @keywords internal
.beyond_ends <- function(edges, coords, from, to) {
  row <- match(edges$from, coords$id)
  pmax(ifelse(from & to, 0, coords$beyond[row]), ifelse(from | to, coords$beyond_residual[row], 0))
}

#' Angle of a loop at which vis.js finds the ends of its arrows
#'
#' vis.js searches the points where the loop meets the border of the node by bisection, on an
#' interval that depends on the angle and covers the circle more than three times. For some
#' angles and sizes of nodes it finds the wrong end, or none, and an arrowhead is drawn inside
#' the node. The loop is the same after full turns, but the interval is not. The function
#' repeats the search of vis.js (9.1.0, `_findBorderPositionCircle()`) for the circles of the
#' latent variables or for boxes, both of the usual sizes, and returns the angle plus the number of full
#' turns that works for most of them. For other nodes (`node_style`), `correctLoop()` in
#' `.js_edit_edges()` puts the arrowheads in their place.
#' @param angle Angle in radians.
#' @param latent Is the node a circle (or a box)?
#' @param size Radius of the loop.
#' @noRd
#' @keywords internal
.loop_angle <- function(angle, latent, size = 28) {
  nodes <- if (latent) {
    data.frame(w = .node_defaults$latent$sizes$circle[1], h = NA)
  } else {
    expand.grid(w = seq(100, 180, by = 1), h = c(46, 50, 54))
  }
  border <- function(a) {
    if (latent) return(nodes$w / 2)
    pmin(abs(nodes$w / 2 / cos(a)), abs(nodes$h / 2 / sin(a))) + 1.5
  }
  # Middle of the loop; y points up here
  x <- cos(angle) * border(angle)
  y <- sin(angle) * border(angle)
  # How far a point of the loop is inside the node
  depth <- function(t) {
    px <- x + size * cos(2 * pi * t)
    py <- y + size * sin(2 * pi * t)
    border(atan2(py, px)) - sqrt(px^2 + py^2)
  }
  # direction 1: the end where the loop leaves the node, -1: where it enters it
  works <- function(start, direction) {
    low  <- rep(start, nrow(nodes))
    high <- low + pi
    end  <- low
    done <- rep(FALSE, nrow(nodes))
    for (i in 1:10) {
      end  <- ifelse(done, end, (low + high) / 2)
      d    <- depth(end)
      done <- done | abs(d) < 0.05
      up   <- (d > 0) == (direction > 0)
      low  <- ifelse(up, end, low)
      high <- ifelse(up, high, end)
    }
    abs(depth(end)) < 2 & direction * (depth(end - 0.02) - depth(end + 0.02)) > 0
  }
  best <- c(angle = angle, share = -1)
  for (a in angle + 2 * pi * (0:15)) {
    share <- mean(works(a, 1) & works(a, -1))
    if (share > best[["share"]]) best <- c(angle = a, share = share)
    if (share == 1) break
  }
  best[["angle"]]
}

#' JavaScript that moves attached nodes together with their variable
#'
#' Handlers for `dragStart`, `dragging` and `dragEnd` (`this` is the network). The column
#' `attached_to` of the nodes says what belongs together; it is read at every start of a drag,
#' together with the current positions, so a node that was moved alone keeps its new place, and
#' the nodes of the network may change between two drags. Nodes that are selected themselves are
#' moved by vis.js.
#'
#' vis.js sends `dragging` before it moves the nodes. The new position is therefore computed
#' from the way of the pointer (in the coordinates of the graph, so at any zoom), and `dragEnd`
#' takes it from the final position of the variable. Positions are read from `body.nodes`,
#' because `getPositions()` rounds them and repeated drags would add up the rounding errors.
#' @noRd
#' @keywords internal
.js_drag_attached <- function() {
  list(
    dragStart = "function(event) {
    var net = this, nodes = net.body.nodes, moved = event.nodes, follow = [];
    if (moved.length) {
      net.body.data.nodes.forEach(function(node) {
        var from = nodes[node.id], to = nodes[node.attached_to];
        if (!from || !to || moved.indexOf(node.attached_to) < 0) return;
        if (moved.indexOf(node.id) >= 0) return;
        follow.push({id: node.id, to: node.attached_to, x: from.x, y: from.y,
                     dx: from.x - to.x, dy: from.y - to.y});
      });
    }
    net.lavDiagDrag = {start: event.pointer.canvas, follow: follow};
  }",
    dragging = "function(event) {
    var net = this, drag = net.lavDiagDrag;
    if (!drag) return;
    drag.follow.forEach(function(node) {
      net.moveNode(node.id, node.x + event.pointer.canvas.x - drag.start.x,
                   node.y + event.pointer.canvas.y - drag.start.y);
    });
  }",
    dragEnd = "function(event) {
    var net = this, drag = net.lavDiagDrag;
    if (!drag) return;
    net.lavDiagDrag = null;
    drag.follow.forEach(function(node) {
      var to = net.body.nodes[node.to];
      if (to) net.moveNode(node.id, to.x + node.dx, to.y + node.dy);
    });
  }"
  )
}
