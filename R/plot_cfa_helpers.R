#' Check a table of coordinates for plot_cfa()
#'
#' @param layout Data frame given as `layout`.
#' @param ids Names of all variables of the model.
#' @return Tibble with `id`, `x`, `y`.
#' @noRd
#' @keywords internal
.check_layout_table <- function(layout, ids) {
  absent <- setdiff(c("id", "x", "y"), names(layout))
  if (length(absent) > 0L) {
    rlang::abort(paste0(
      "`layout` must have the columns id, x and y. Missing: ", toString(absent), "."
    ))
  }
  id <- as.character(layout[["id"]])
  problems <- list(
    "variables of the model without coordinates" = setdiff(ids, id),
    "more than one row for"                      = unique(id[duplicated(id)]),
    "not in the model"                           = setdiff(id, ids)
  )
  problems <- problems[lengths(problems) > 0L]
  if (length(problems) > 0L) {
    rlang::abort(paste0(
      "The column id of `layout` must contain every variable of the model once: ",
      paste0(names(problems), ": ", vapply(problems, toString, ""), collapse = "; "), "."
    ))
  }
  for (v in c("x", "y")) {
    if (!is.numeric(layout[[v]]) || !all(is.finite(layout[[v]]))) {
      rlang::abort(paste0(
        "The column ", v, " of `layout` must contain finite numbers without missing values."
      ))
    }
  }
  tibble::tibble(id = id, x = as.numeric(layout[["x"]]), y = as.numeric(layout[["y"]]))
}

#' Check `curvature` of plot_cfa()
#'
#' @return Numeric vector with the names `factors` and `residuals`; `NA` = not supplied.
#' @noRd
#' @keywords internal
.check_curvature <- function(curvature) {
  out <- c(factors = NA_real_, residuals = NA_real_)
  if (is.null(curvature)) return(out)

  nms <- names(curvature)
  if (!is.numeric(curvature) || length(curvature) == 0L ||
      (is.null(nms) && length(curvature) != 1L)) {
    rlang::abort(paste0(
      "`curvature` must be NULL, one number, or a numeric vector with the names ",
      "\"factors\" and/or \"residuals\"."
    ))
  }
  if (!all(is.finite(curvature)) || any(curvature < 0)) {
    rlang::abort("`curvature` must be 0 (straight line) or a positive finite number.")
  }
  if (is.null(nms)) {
    out[] <- curvature
    return(out)
  }
  if (!all(nms %in% names(out)) || anyDuplicated(nms) > 0L) {
    rlang::abort(paste0(
      "The names of `curvature` must be \"factors\" and/or \"residuals\", each at most once."
    ))
  }
  out[nms] <- curvature
  out
}

#' Check `grid` of plot_cfa()
#'
#' @return Numeric vector with the names `step` and `major`.
#' @noRd
#' @keywords internal
.check_grid <- function(grid) {
  out <- c(step = 25, major = 4)
  nms <- names(grid)
  if (!is.numeric(grid) || length(grid) == 0L || is.null(nms) || !all(nms %in% names(out)) ||
      anyDuplicated(nms) > 0L) {
    rlang::abort(paste0("`grid` must be a numeric vector with the names \"step\" and/or \"major\", each at most once, ",
                        "e.g. c(step = 25, major = 4)."))
  }
  if (!all(is.finite(grid)) || any(grid < 1) || any(grid != round(grid))) {
    rlang::abort("`step` and `major` of `grid` must be whole numbers of at least 1.")
  }
  out[nms] <- grid
  out
}

#' Check `colors` of plot_cfa()
#'
#' @return Hexadecimal codes with the names `positive` and `negative`.
#' @noRd
#' @keywords internal
.check_colors <- function(colors) {
  sides <- c("positive", "negative")
  if (!is.character(colors) || length(colors) != 2L || anyNA(colors) ||
      (!is.null(names(colors)) && !setequal(names(colors), sides))) {
    rlang::abort(paste0(
      "`colors` must be two colors, for positive and for negative values, without names or with ",
      "the names \"positive\" and \"negative\"."
    ))
  }
  if (is.null(names(colors))) names(colors) <- sides
  vapply(colors[sides], .hex_color, character(1), name = "colors")
}

#' Check `scale_lines` of plot_cfa()
#'
#' @return Character vector with a value for each operator.
#' @noRd
#' @keywords internal
.check_scale_lines <- function(scale_lines) {
  out     <- c("=~" = "both", "~" = "both", "~~" = "both", "<~" = "both")
  choices <- c("both", "width", "opacity", "none")
  nms     <- names(scale_lines)
  if (!is.character(scale_lines) || length(scale_lines) == 0L || !all(scale_lines %in% choices) ||
      (is.null(nms) && length(scale_lines) != 1L)) {
    rlang::abort(paste0(
      "`scale_lines` must be \"both\", \"width\", \"opacity\" or \"none\", or a vector of these ",
      "values with operators as names, e.g. c(\"=~\" = \"both\", \"~~\" = \"none\")."
    ))
  }
  if (is.null(nms)) {
    out[] <- scale_lines
    return(out)
  }
  if (!all(nms %in% names(out)) || anyDuplicated(nms) > 0L) {
    rlang::abort(paste0(
      "The names of `scale_lines` must be \"=~\", \"~\", \"~~\" and/or \"<~\", each at most once."
    ))
  }
  out[nms] <- scale_lines
  out
}

#' Check `star_levels` of plot_cfa()
#'
#' @return The levels, the largest one first.
#' @noRd
#' @keywords internal
.check_star_levels <- function(star_levels) {
  if (!is.numeric(star_levels) || length(star_levels) == 0L || !all(is.finite(star_levels)) ||
      any(star_levels <= 0 | star_levels >= 1) || anyDuplicated(star_levels) > 0L) {
    rlang::abort("`star_levels` must be different numbers between 0 and 1.")
  }
  sort(star_levels, decreasing = TRUE)
}

# Kinds of parameters that have a value on a line
.value_ops <- c("=~", "<~", "~", "~~", "~1")

#' Check `stars`, `ci` or `drop_leading_zero` of plot_cfa()
#'
#' @param x `TRUE`, `FALSE` or operators.
#' @param name Name of the argument.
#' @return The operators; none for `FALSE`, all for `TRUE`.
#' @noRd
#' @keywords internal
.check_ops <- function(x, name) {
  if (isFALSE(x)) return(character())
  if (isTRUE(x)) return(.value_ops)
  if (!is.character(x) || length(x) == 0L || !all(x %in% .value_ops)) {
    rlang::abort(paste0(
      "`", name, "` must be TRUE, FALSE or a vector of operators: ",
      paste0("\"", .value_ops, "\"", collapse = ", "), "."
    ))
  }
  unique(x)
}

#' Check `digits` and `drop_leading_zero` of plot_cfa()
#'
#' With more than four decimal places, the layouts would have too little room for values and nodes.
#' @return List with `digits`, `no_zero`, the operators of the values without the zero, and `tooltip`, the decimal
#'   places of estimates in tooltips.
#' @noRd
#' @keywords internal
.check_numbers <- function(digits, drop_leading_zero) {
  if (!is.numeric(digits) || length(digits) != 1L || !digits %in% 0:4) {
    rlang::abort("`digits` must be one whole number from 0 to 4.")
  }
  list(digits = as.integer(digits), no_zero = .check_ops(drop_leading_zero, "drop_leading_zero"),
       tooltip = max(2L, as.integer(digits)))
}

#' Numbers in the diagram
#'
#' @param x Numeric vector, or numbers that are text already.
#' @param op Operators of their parameters, one or one for each.
#' @param numbers List from `.check_numbers()`.
#' @return Character vector, `NA` for missing numbers. A zero before the decimal point is left out if the user wants
#'   it for the operator, but not in 0 itself.
#' @noRd
#' @keywords internal
.value_text <- function(x, op, numbers) {
  if (is.numeric(x)) x <- .fnum(x, numbers$digits)
  ifelse(rep_len(op %in% numbers$no_zero, length(x)), sub("^([+\u2013]?)0\\.", "\\1.", x), x)
}

#' How many decimal places more than usual are there?
#'
#' The distances and sizes of the diagram are made for two decimal places. They grow with more, but fewer change nothing.
#' @noRd
#' @keywords internal
.longer_by <- function(digits) max(0, digits - 2)

#' Check `value_size` of plot_cfa()
#' @noRd
#' @keywords internal
.check_value_size <- function(value_size) {
  if (!is.numeric(value_size) || length(value_size) != 1L || !is.finite(value_size) || value_size <= 0) {
    rlang::abort("`value_size` must be one positive finite number.")
  }
}

#' Check a TRUE/FALSE argument
#' @noRd
#' @keywords internal
.check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    rlang::abort(paste0("`", name, "` must be TRUE or FALSE."))
  }
}

#' Set the curvature of the edges
#'
#' Replaces the column `smooth` by the settings that vis.js needs for arcs with a side and a
#' size: `smooth.enabled`, `smooth.type`, `smooth.roundness`. Without anything to change (no
#' `curvature` outside the tree) the edges are returned as they are.
#'
#' @param edges Edges of one or more groups.
#' @param coords Layout from `.compute_layout()`.
#' @param latent Names of the latent variables.
#' @param curvature Vector from `.check_curvature()`.
#' @param tree Is the layout the tree?
#' @param start,end Coordinates (`x`, `y`) at which the edges start and end, if these are not
#'   the variables `from` and `to` but nodes attached to them.
#' @param beyond How much further than usual the nodes of the row reach on the side of the arcs, by
#'   default the column of `coords`. The arcs without a given curvature are higher by the same distance.
#' @noRd
#' @keywords internal
.set_curvature <- function(edges, coords, latent, curvature, tree, start = NULL, end = NULL,
                           beyond = NULL) {
  if (!tree && all(is.na(curvature))) return(edges)

  from <- coords[match(edges$from, coords$id), ]
  to   <- coords[match(edges$to, coords$id), ]

  if (is.null(start)) start <- from
  if (is.null(end)) end <- to

  is_cov    <- edges$op %in% "~~"
  component <- ifelse(edges$from %in% latent & edges$to %in% latent, "factors", "residuals")
  roundness <- ifelse(is_cov, curvature[component], NA_real_)

  # Tree: a straight line within a row would run through the nodes between its ends
  same_row <- tree & edges$op %in% c("~~", "~", "<~") & from$level == to$level
  usual <- is.na(roundness) & same_row
  roundness[usual] <- 0.35
  if (is.null(beyond)) beyond <- from$beyond
  higher <- which(usual & beyond > 0)
  roundness[higher] <- .bend_higher(0.35, beyond, sqrt((end$x - start$x)^2 + (end$y - start$y)^2))[higher]

  # Side of the arc: the free side of the row, otherwise away from the center of the graph
  # A composite without items has the other free side than the factors in its row, whose
  # loadings an arc must not cross
  row    <- from
  use_to <- same_row & from$turned
  row[use_to, ] <- to[use_to, ]
  side_x <- ifelse(same_row, row$side_x, (start$x + end$x) / 2 - mean(coords$x))
  side_y <- ifelse(same_row, row$side_y, (start$y + end$y) / 2 - mean(coords$y))
  # "curvedCW" bulges to the left as seen from `from` to `to`, i.e. to (dy, -dx) with the
  # y axis of vis.js, which points down
  cw <- (end$y - start$y) * side_x - (end$x - start$x) * side_y >= 0

  # In a column, arcs start and end at the free sides of the boxes, not at their centers (.add_side_ends())
  box <- function(row, at) row$shape %in% "box" & at$x == row$x & at$y == row$y
  from_side <- usual & side_x != 0 & box(from, start)
  to_side   <- usual & side_x != 0 & box(to, end)
  i <- which(from_side | to_side)
  roundness[i] <- .side_bends(edges[i, ], coords, start[i, ], end[i, ], from_side[i], to_side[i], sign(side_x)[i])

  arc <- !is.na(roundness)
  # Covariances without a value keep the setting of .vis_network() outside the tree
  as_before <- !tree & is_cov & !arc

  edges$smooth <- NULL
  edges$smooth.enabled   <- (arc & roundness > 0) | as_before
  edges$smooth.type      <- ifelse(as_before, "diagonalCross", ifelse(cw, "curvedCW", "curvedCCW"))
  edges$smooth.roundness <- ifelse(as_before, 0.5, ifelse(arc, roundness, 0))
  edges
}

#' Curvature of an arc that is higher by a given distance
#'
#' @param bend Curvature, 0 or larger. The arc reaches half the height of its control point.
#' @param more How much higher.
#' @param distance Distance between the ends of the arc.
#' @noRd
#' @keywords internal
.bend_higher <- function(bend, more, distance) {
  .bend_for(.bend_height(bend) + 2 * more / distance)
}

#' JavaScript for a change of the size of the widget
#'
#' visNetwork then calls `fit()` without arguments. vis.js learns the new size of its canvas only later, and
#' moves the view that `fit()` has centered already once more, by half of the change. `net.fit()` therefore
#' updates the size first.
#'
#' A view that the user has zoomed or moved is kept: the zoom and the point in the middle stay. A call of
#' `fit()` with options, for example by `visNetwork::visFit()` in Shiny, still sets the view.
#' `net.lavDiagKeepView()` does both and tells whether the view was kept; `.js_fit_arcs()` needs it too.
#' `net.lavDiagCenter()` is for the button *Center*. It sets the view with a given function, now and at every change
#' of the size, until the user moves or zooms the view.
#' The function is an event handler before the first drawing (`this` is the network), so it runs before
#' `.js_fit_arcs()`.
#' @noRd
#' @keywords internal
.js_resize <- function() {
  "function() {
    var net = this, fit = net.fit, own = false, center = null, start;
    net.on('zoom', function() { own = true; });
    // Dragging a variable leaves the view as it is
    net.on('dragStart', function() { start = net.getViewPosition(); });
    net.on('dragEnd', function() {
      var end = net.getViewPosition();
      if (start && Math.hypot(end.x - start.x, end.y - start.y) * net.getScale() > 1) own = true;
    });
    net.lavDiagKeepView = function(options) {
      var frame = net.canvas.frame, scale = net.getScale();
      if (options) {
        own = !!options.nodes;
        center = null;
      }
      // In a hidden pane there is nothing to fit to
      if (!frame.clientWidth || !frame.clientHeight) return own || !!center;
      // Keeps the point in the middle, but changes the zoom
      net.canvas.setSize();
      if (options || !own && !center) return false;
      if (own) net.moveTo({position: net.getViewPosition(), scale: scale}); else center();
      return true;
    };
    net.lavDiagCenter = function(setView) {
      own = false;
      center = setView;
      net.fit();
    };
    net.fit = function(options) {
      if (!net.lavDiagKeepView(options)) fit.apply(net, arguments);
    };
  }"
}

#' JavaScript that makes the view include arcs and loops
#'
#' vis.js fits the view to the nodes only, so arcs outside the outer nodes would be cut off.
#' The view includes the middle of a curve with its value, also if it is turned, and all of a strong curve
#' (`net.lavDiagIsStrong()` of `.js_edit_edges()`).
#' With tabs, the view includes the nodes, arcs and loops of all groups (`net.lavDiagGroups`, set
#' by `.js_tabs()`), so that nothing is cut off after a change of the group.
#' The function is an event handler for the first drawing (`this` is the network). It extends
#' `fit()`, because visNetwork calls `fit()` again when the size of the widget changes (`.js_resize()`).
#' @noRd
#' @keywords internal
.js_fit_arcs <- function() {
  "function() {
    var net = this, fit = net.fit;
    net.fit = function(options) {
      if (net.lavDiagKeepView(options)) return;
      fit.apply(net, arguments);
      if (options && options.nodes) return;
      var canvas = net.canvas.frame.canvas;
      if (!canvas.clientWidth || !canvas.clientHeight) return;
      var x = [], y = [];
      // Half the width and height of the room for a value. One with an interval has two lines. `item` has the edge in
      // the data, and `a` and `b` are its ends
      function room(item, label, font, a, b) {
        var lines = String(label || '').split('\\n'), size = (font && font.size || 14) / 14,
            // A value that was edited by hand can have any length
            isEdited = !!label && net.lavDiagTextAt && net.lavDiagTextAt(net.lavDiagKey(item)) === label,
            longest = isEdited ? Math.max.apply(null, lines.map(function(line) { return line.length; })) :
              (lines[1] || '').length, width = Math.max(25, 3.5 * longest) * size,
            out = lines.length < 2 && width <= 25 * size ? {x: 25 * size, y: 15 * size, loop: 20 * size} :
              {x: width, y: (lines.length < 3 ? 25 : 8 * lines.length) * size, loop: 1.4 * width},
            angle = net.lavDiagValueLook(net.lavDiagKey(item)).value_angle;
        if (angle === 'along') angle = a === b ? 0 : net.lavDiagBoxes.along(b.x - a.x, b.y - a.y);
        if (!angle) return out;
        var c = Math.abs(Math.cos(angle * Math.PI / 180)), s = Math.abs(Math.sin(angle * Math.PI / 180));
        return {x: c * out.x + s * out.y, y: s * out.x + c * out.y, loop: c * out.loop + s * out.y};
      }
      // The value is at the middle of a curve. Strong ones are not cut off anywhere
      function addCurve(getPoint, size, isStrong) {
        var middle = getPoint(0.5);
        x.push(middle.x - size.x, middle.x + size.x);
        y.push(middle.y - size.y, middle.y + size.y);
        if (!isStrong) return;
        for (var i = 1; i < 20; i++) {
          var p = getPoint(i / 20);
          x.push(p.x - 10, p.x + 10);
          y.push(p.y - 10, p.y + 10);
        }
      }
      Object.values(net.body.nodes).forEach(function(node) {
        // A hidden node (of another group) is not drawn and has no size, except a given one
        var w = Math.max(50, (node.options.width || 0) / 2), h = Math.max(50, (node.options.height || 0) / 2),
            box = node.options.hidden ?
              {left: node.x - w, right: node.x + w, top: node.y - h, bottom: node.y + h} :
              node.shape.boundingBox;
        x.push(box.left, box.right);
        y.push(box.top, box.bottom);
      });
      Object.values(net.body.edges).forEach(function(edge) {
        if (edge.options.hidden || !edge.connected) return;
        var size = room(net.body.data.edges.get(edge.id), edge.options.label, edge.options.font, edge.from, edge.to);
        if (edge.from === edge.to) {
          var loop = edge.edgeType._getCircleData(), r = loop[2];
          x.push(loop[0] - r - size.loop, loop[0] + r + size.loop);
          y.push(loop[1] - r - size.y + 5, loop[1] + r + size.y - 5);
          return;
        }
        if (!edge.edgeType.fromPoint) return;
        // The arrowhead at a fixed place (.js_line_ends()) can be on the outer side of its node
        ['from', 'to'].forEach(function(side) {
          if (edge.edgeType[side] === edge[side]) return;
          var p = edge.edgeType[side + 'Point'];
          x.push(p.x - 10, p.x + 10);
          y.push(p.y - 10, p.y + 10);
        });
        addCurve(function(t) { return edge.edgeType.getPoint(t); }, size,
                 net.lavDiagIsStrong(net.lavDiagSmooth(edge)));
      });
      (net.lavDiagGroups || []).forEach(function(group) {
        group.edges.forEach(function(edge) {
          // With what was changed with the mouse
          edge = net.lavDiagEdited(edge);
          var a = net.body.nodes[edge.from], b = net.body.nodes[edge.to], px, py,
              size = room(edge, edge.label, edge.font, a, b),
              smooth = edge.smooth && edge.smooth.enabled && edge.smooth.type !== 'diagonalCross';
          if (edge.hidden || !a || !b) return;
          var ends = net.lavDiagEnds(edge);
          if (a === b) {
            // Approximate outer end of the loop with its value
            px = a.x + Math.max(110, (a.options.width || 0) / 2 + 60) * Math.cos(edge.selfReference.angle);
            py = a.y - Math.max(106, (a.options.height || 0) / 2 + 56) * Math.sin(edge.selfReference.angle);
            x.push(px - size.x, px + size.x);
            y.push(py - size.y, py + size.y);
          } else if (smooth || size.x > 25) {
            // As in .edge_points()
            a = ends.from;
            b = ends.to;
            var via = smooth ? net.lavDiagVia(a, b, edge.smooth) : {x: (a.x + b.x) / 2, y: (a.y + b.y) / 2};
            addCurve(function(t) {
              var u = 1 - t;
              return {x: u * u * a.x + 2 * t * u * via.x + t * t * b.x,
                      y: u * u * a.y + 2 * t * u * via.y + t * t * b.y};
            }, size, smooth && net.lavDiagIsStrong(edge.smooth));
          }
        });
      });
      var x0 = Math.min.apply(null, x), x1 = Math.max.apply(null, x),
          y0 = Math.min.apply(null, y), y1 = Math.max.apply(null, y);
      net.moveTo({
        position: {x: (x0 + x1) / 2, y: (y0 + y1) / 2},
        scale: Math.min(net.getScale(), canvas.clientWidth / (1.1 * (x1 - x0)),
                        canvas.clientHeight / (1.1 * (y1 - y0)))
      });
    };
    net.fit();
  }"
}

#' Estimates with all columns that the diagram uses
#'
#' lavaan leaves out the columns of standard errors, tests and intervals with `se = "none"`, and
#' returns logical columns if all their values are missing.
#' @param pe Table of `parameter_estimates()`.
#' @return `pe` with numeric columns, `NA` where lavaan gives no value.
#' @noRd
#' @keywords internal
.complete_estimates <- function(pe) {
  for (column in c("se", "z", "pvalue", "ci.lower", "ci.upper")) {
    pe[[column]] <- if (column %in% names(pe)) as.numeric(pe[[column]]) else NA_real_
  }
  pe
}

#' Estimate with its confidence interval, or alone where there is no interval
#' @noRd
#' @keywords internal
.est_ci <- function(est, lower, upper, digits) {
  dplyr::coalesce(.ci(est, lower, upper, digits), .fnum(est, digits))
}

#' Tooltip of a parameter
#'
#' Shows the estimate, and the confidence interval, the standard error and the test only where
#' lavaan gives them. Fixed parameters have no test and a standard error of 0 or none.
#' @param d Data frame with `est`, `ci.lower`, `ci.upper`, `se`, `z` and `pvalue`.
#' @param name Name of the parameter, one or one per row.
#' @param digits Decimal places of the estimate and the interval. Standard errors have one more.
#' @return Character vector (HTML); `NA` without an estimate.
#' @noRd
#' @keywords internal
.estimate_title <- function(d, name, digits) {
  has_se   <- !is.na(d$se) & d$se > 0
  has_test <- !is.na(d$z) & !is.na(d$pvalue)
  title <- paste0(
    "<i>", name, "</i> = ", .est_ci(d$est, d$ci.lower, d$ci.upper, digits),
    ifelse(has_se, paste0("<br><i>SE</i> = ", .fnum(d$se, digits = digits + 1)), ""),
    ifelse(has_test, paste0("<br><i>z</i> = ", .fnum(d$z), ", <i>p </i>",
                            .fnum(d$pvalue, pvalue = TRUE)), "")
  )
  ifelse(is.na(d$est), NA_character_, title)
}

#' Which estimates have a test, and which have a confidence interval?
#'
#' A fixed parameter has neither. Where lavaan gives it an interval, its two limits are the same.
#' @param d Data frame with `ci.lower`, `ci.upper`, `se`, `z` and `pvalue`.
#' @return List of two logical vectors, `test` and `interval`.
#' @noRd
#' @keywords internal
.has_inference <- function(d) {
  list(test     = !is.na(d$z) & !is.na(d$pvalue),
       interval = !is.na(d$se) & d$se > 0 & !is.na(d$ci.lower) & !is.na(d$ci.upper))
}

#' What the values on the lines show besides the estimate
#'
#' @param pe Table of `.complete_estimates()`.
#' @param stars,star_levels,ci Results of `.check_ops()` and `.check_star_levels()`.
#' @return List with `stars` and `ci` (operators) and `star_levels`, or `NULL` if the values are only the
#'   estimates. What no parameter of the model has is left out with a warning.
#' @noRd
#' @keywords internal
.value_extras <- function(pe, stars, star_levels, ci) {
  has <- lapply(.has_inference(pe), any)
  absent <- c(if (length(stars) > 0L && !has$test) "p-values",
              if (length(ci) > 0L && !has$interval) "confidence intervals")
  if (length(absent) > 0L) {
    rlang::warn(paste0("The estimates of the model have no ", paste(absent, collapse = " and no "),
                       ", so the diagram does not show them."))
  }
  if (!has$test) stars <- character()
  if (!has$interval) ci <- character()
  if (length(c(stars, ci)) > 0L) list(stars = stars, star_levels = star_levels, ci = ci)
}

#' Which estimates can have stars, and which show their interval?
#'
#' @param d Data frame with `op`, `label` and the columns for `.has_inference()`.
#' @param extras List from `.value_extras()`, or `NULL`.
#' @return List of two logical vectors, `stars` (also if they are not significant) and `ci`.
#' @noRd
#' @keywords internal
.shown_extras <- function(d, extras) {
  has <- .has_inference(d)
  op  <- .value_op(d)
  list(stars = has$test & op %in% extras$stars, ci = has$interval & op %in% extras$ci)
}

#' Do the loops or the arrows of intercepts need room for intervals?
#'
#' With all operators always, so that the places do not depend on which parameters are fixed.
#' @param parts Tibble from `.label_parts()`.
#' @param extras List from `.value_extras()`, or `NULL`.
#' @noRd
#' @keywords internal
.has_wide_parts <- function(parts, extras) {
  parts$op    <- unname(c(loop = "~~", residual = "residual", intercept = "~1")[parts$part])
  parts$label <- ifelse(parts$on_line, "", NA_character_)
  setequal(extras$ci, .value_ops) || any(.shown_extras(parts, extras)$ci)
}

#' About half the width and height of usual values
#' @param wide Do they have a second line with the confidence interval?
#' @param has_stars Can they have stars?
#' @param value_size Size of their font.
#' @param digits Decimal places.
#' @noRd
#' @keywords internal
.value_half <- function(wide = FALSE, has_stars = FALSE, value_size = 14, digits = 2L) {
  # A digit is 8 units wide, and an interval has two numbers
  x <- (if (wide) 45 else if (has_stars) 24 else 16) + (if (wide) 8 else 4) * .longer_by(digits)
  c(x, if (wide) 15 else 8) * value_size / 14
}

#' Operators of the values on the lines
#'
#' The arrow of a residual shows a variance, unless its value is in the node.
#' @param d Data frame with `op`, and `label`, which is missing for lines without a value.
#' @return Character vector, `NA` without a value.
#' @noRd
#' @keywords internal
.value_op <- function(d) ifelse(is.na(d$label), NA_character_, ifelse(d$op %in% "residual", "~~", d$op))

#' Add stars and confidence intervals to the values on the lines
#'
#' The interval is a second line of the value.
#' @param edges Edges with `label` and the columns of the estimates.
#' @param extras List from `.value_extras()`.
#' @param numbers List from `.check_numbers()`.
#' @return Labels of the edges; those without a value stay `NA`.
#' @noRd
#' @keywords internal
.extend_values <- function(edges, extras, numbers) {
  shown <- .shown_extras(edges, extras)
  below <- rowSums(outer(edges$pvalue, extras$star_levels, "<"))
  stars <- strrep("*", ifelse(shown$stars, below, 0))
  limit <- function(x) .value_text(x, .value_op(edges), numbers)
  interval <- ifelse(shown$ci, paste0("\n[", limit(edges$ci.lower), ", ", limit(edges$ci.upper), "]"), "")
  ifelse(is.na(edges$label), NA_character_, paste0(edges$label, stars, interval))
}

#' Names in a sentence: "a", "a and b", "a, b and c"
#' @noRd
#' @keywords internal
.and_list <- function(x) {
  last <- length(x)
  if (last > 1L) paste(toString(x[-last]), "and", x[last]) else x
}

#' For which kinds of parameters are stars or intervals shown?
#'
#' @param edges Edges that are drawn.
#' @param has Which of them have a p-value (or an interval)?
#' @param selected Operators that the user selected.
#' @return Second half of a sentence (HTML), or `""` if no kind is left out that could show them.
#' @noRd
#' @keywords internal
.only_for <- function(edges, has, selected) {
  variance <- edges$op %in% "residual" | edges$from == edges$to
  edges$op <- .value_op(edges)
  variance <- variance[has & edges$op %in% .value_ops]
  edges    <- edges[has & edges$op %in% .value_ops, ]
  if (all(edges$op %in% selected)) return("")
  kinds <- c("=~" = "loadings", "<~" = "weights", "~" = "regressions",
             "~~" = paste(c(if (any(variance)) "variances",
                            if (any(edges$op == "~~" & !variance)) "covariances"), collapse = " and "),
             "~1" = "intercepts")
  shown <- .value_ops[.value_ops %in% selected & .value_ops %in% edges$op]
  .escape_html(paste0(", only for ", .and_list(paste0(kinds[shown], " (", shown, ")"))))
}

#' Explanation of the stars and intervals
#'
#' @param edges Edges that are drawn.
#' @param extras List from `.value_extras()`.
#' @param level Confidence level of the intervals.
#' @param numbers Shapes of the nodes with values. As long as no intercept is among them, the text does not mention
#'   that they have neither stars nor intervals.
#' @return HTML, or `NULL` if no drawn value can have stars or an interval.
#' @noRd
#' @keywords internal
.extras_caption <- function(edges, extras, level, numbers = character()) {
  has   <- .has_inference(edges)
  shown <- lapply(.shown_extras(edges, extras), any)
  if (!shown$stars && !shown$ci) return(NULL)
  levels <- vapply(extras$star_levels, format, "", scientific = FALSE)
  paste(c(
    if (shown$stars) {
      paste0(paste0(strrep("*", seq_along(levels)), " <i>p</i> &lt; ", levels, collapse = ", "),
             .only_for(edges, has$test, extras$stars))
    },
    if (shown$ci) paste0("Brackets: ", format(100 * level), "% confidence interval",
                         .only_for(edges, has$interval, extras$ci)),
    if ("triangle" %in% numbers) {
      paste0("Numbers in ", .shape_names(numbers), " have no ",
             paste(c(if (shown$stars) "stars", if (shown$ci) "interval"), collapse = " and no "))
    }
  ), collapse = ". ")
}

#' Names of shapes in a sentence
#' @noRd
#' @keywords internal
.shape_names <- function(shapes) {
  .and_list(unname(c(circle = "circles", ellipse = "ellipses", box = "boxes", triangle = "triangles")[unique(shapes)]))
}

#' JavaScript for the text below the diagram of plot_cfa()
#'
#' In the style of the text of `.js_mi()`, which contains it for `plot_cfa_mi()`. The third argument in
#' JavaScript has `caption` (HTML).
#' @noRd
#' @keywords internal
.js_caption <- function() {
  "function(el, x, data) {
    var main = document.getElementById('maindiv' + el.id),
        net = document.getElementById('graph' + el.id).chart, caption = document.createElement('div');
    caption.className = 'lavdiag-caption';
    caption.style.cssText = 'flex: none; max-height: 35%; overflow: auto; margin: 6px 4px 2px 4px; ' +
      'font: 12px/1.35 sans-serif; color: #333;';
    caption.innerHTML = data.caption;

    // The graph gets the height that is left, as in .js_mi()
    el.insertBefore(caption, main.nextSibling);
    el.style.display = 'flex';
    el.style.flexDirection = 'column';
    main.style.flex = '1 1 0';
    main.style.minHeight = '0';
    main.style.height = 'auto';
    setTimeout(function() {
      net.canvas.setSize();
      net.fit();
    }, 0);
  }"
}

#' JavaScript for the tooltips of the edges
#'
#' A tooltip belongs to the edge whose label is under the pointer, otherwise to the nearest edge
#' within 10 units, the limit of vis.js. Nodes come first, as in vis.js, but circles and ellipses only
#' where they are drawn: vis.js takes the rectangle around them, also over labels beside them. Their
#' `isOverlappingWith()` is replaced, which also decides what a click or a drag hits. vis.js itself
#' - ignores the labels and measures the distance to a curve between the centers of the nodes, but
#'   draws the curve between their borders, so the label of an arc can be too far away;
#' - takes the last one of several near edges and keeps its tooltip on the label of another edge.
#'
#' The function also replaces two methods of the interaction handler of this one network. While they
#' run, only the right edge says that it is under the pointer. An edge without a tooltip then shows
#' none, not that of its neighbor.
#'
#' The box of visNetwork opens next to the pointer. It ignores the mouse here: after the pointer
#' had touched it, the box closed and did not open again on the same edge.
#' @noRd
#' @keywords internal
.js_edge_tooltips <- function() {
  paste0("function(el) {
    var graph = document.getElementById('graph' + el.id), net = graph.chart,
        handler = net.interactionHandler, boxes = (", .js_value_boxes(), ")();
    // For everything that needs the places of the values
    net.lavDiagBoxes = boxes;

    // Distance to the rectangle of the label, 0 inside
    function toLabel(edge, point) {
      return edge.labelModule.visible() ? boxes.distance(boxes.of(edge), point) : Infinity;
    }
    // Distance to the line as it is drawn
    function toLine(edge, point) {
      var type = edge.edgeType, steps = 20, distance = Infinity;
      if (edge.from === edge.to) return type.getDistanceToEdge(0, 0, 0, 0, point.x, point.y);
      for (var i = 0, a, b; i <= steps; i++, a = b) {
        b = type.getPoint(i / steps);
        if (i > 0) {
          var d = type._getDistanceToLine(a.x, a.y, b.x, b.y, point.x, point.y);
          if (d < distance) distance = d;
        }
      }
      return distance;
    }
    // Later edges are drawn on top, so they win ties. edgeIndices has no hidden edges.
    function closest(distance, limit, point) {
      var found = null;
      net.body.edgeIndices.forEach(function(id) {
        var edge = net.body.edges[id];
        if (!edge.connected) return;
        var d = distance(edge, point);
        if (d <= limit) {
          limit = d;
          found = edge;
        }
      });
      return found;
    }

    // Circles and ellipses: a rectangle overlaps if its closest point to the middle is inside
    Object.values(net.body.nodes).forEach(function(node) {
      var original = node.isOverlappingWith;
      node.isOverlappingWith = function(box) {
        if (node.options.shape !== 'circle' && node.options.shape !== 'ellipse') return original.apply(node, arguments);
        return Math.hypot(Math.max(box.left - node.x, 0, node.x - box.right) / (node.shape.width / 2),
                          Math.max(box.top - node.y, 0, node.y - box.bottom) / (node.shape.height / 2)) < 1;
      };
    });

    // Also for .js_edit_edges(): the edge at a point, and whether it is its value or its line
    net.lavDiagEdgeAt = function(point, limit) {
      var edge = closest(toLabel, 3, point);
      if (edge) return {edge: edge, part: 'label'};
      edge = closest(toLine, limit, point);
      return edge && {edge: edge, part: 'line'};
    };
    // nodeIndices has no hidden nodes. Annotations are above all others
    net.lavDiagNodeAt = function(point) {
      var box = {left: point.x, right: point.x, top: point.y, bottom: point.y}, found = net.body.nodeIndices.filter(function(id) {
        return net.body.nodes[id].isOverlappingWith(box);
      });
      return net.body.nodes[found.find(net.lavDiagIsAnnotation) || found[0]];
    };

    ['_checkShowPopup', '_checkHidePopup'].forEach(function(name) {
      var original = handler[name];
      handler[name] = function(pointer) {
        var point = net.canvas.DOMtoCanvas(pointer), edges = Object.values(net.body.edges),
            target = net.lavDiagEdgeAt(point, 10);
        function isTarget() { return target !== null && this === target.edge; }
        edges.forEach(function(edge) { edge.isOverlappingWith = isTarget; });
        try {
          return original.apply(handler, arguments);
        } finally {
          edges.forEach(function(edge) { delete edge.isOverlappingWith; });
        }
      };
    });

    Array.from(graph.children).forEach(function(child) {
      if (child.style.position === 'fixed') child.style.pointerEvents = 'none';
    });
  }")
}
