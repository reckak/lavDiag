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
  if (anyNA(curvature) || any(curvature < 0 | curvature > 1)) {
    rlang::abort("`curvature` must be between 0 (straight line) and 1, without missing values.")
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
  # The browser does not know all color names of R
  vapply(colors[sides], function(color) {
    rgb <- tryCatch(grDevices::col2rgb(color), error = function(e) {
      rlang::abort(paste0("`colors` contains \"", color, "\", which is not a color in R."))
    })
    grDevices::rgb(rgb[1], rgb[2], rgb[3], maxColorValue = 255)
  }, character(1))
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
#' @noRd
#' @keywords internal
.set_curvature <- function(edges, coords, latent, curvature, tree, start = NULL, end = NULL) {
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
  roundness[is.na(roundness) & same_row] <- 0.35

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

  arc <- !is.na(roundness)
  # Covariances without a value keep the setting of .vis_network() outside the tree
  as_before <- !tree & is_cov & !arc

  edges$smooth <- NULL
  edges$smooth.enabled   <- (arc & roundness > 0) | as_before
  edges$smooth.type      <- ifelse(as_before, "diagonalCross", ifelse(cw, "curvedCW", "curvedCCW"))
  edges$smooth.roundness <- ifelse(as_before, 0.5, ifelse(arc, roundness, 0))
  edges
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
#' The function is an event handler before the first drawing (`this` is the network), so it runs before
#' `.js_fit_arcs()`.
#' @noRd
#' @keywords internal
.js_resize <- function() {
  "function() {
    var net = this, fit = net.fit, own = false, start;
    net.on('zoom', function() { own = true; });
    // Dragging a variable leaves the view as it is
    net.on('dragStart', function() { start = net.getViewPosition(); });
    net.on('dragEnd', function() {
      var end = net.getViewPosition();
      if (start && Math.hypot(end.x - start.x, end.y - start.y) * net.getScale() > 1) own = true;
    });
    net.lavDiagKeepView = function(options) {
      var canvas = net.canvas.frame.canvas, scale = net.getScale();
      if (options) own = !!options.nodes;
      if (!canvas.clientWidth || !canvas.clientHeight) return own;
      // Keeps the point in the middle, but changes the zoom
      net.canvas.setSize();
      if (options || !own) return false;
      net.moveTo({position: net.getViewPosition(), scale: scale});
      return true;
    };
    net.fit = function(options) {
      if (!net.lavDiagKeepView(options)) fit.apply(net, arguments);
    };
  }"
}

#' JavaScript that makes the view include arcs and loops
#'
#' vis.js fits the view to the nodes only, so arcs outside the outer nodes would be cut off.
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
      Object.values(net.body.nodes).forEach(function(node) {
        // A hidden node (of another group) is not drawn and has no size
        var box = node.options.hidden ?
          {left: node.x - 45, right: node.x + 45, top: node.y - 45, bottom: node.y + 45} :
          node.shape.boundingBox;
        x.push(box.left, box.right);
        y.push(box.top, box.bottom);
      });
      Object.values(net.body.edges).forEach(function(edge) {
        if (edge.options.hidden || !edge.connected) return;
        if (edge.from === edge.to) {
          var loop = edge.edgeType._getCircleData(), r = loop[2];
          x.push(loop[0] - r - 20, loop[0] + r + 20);
          y.push(loop[1] - r - 10, loop[1] + r + 10);
          return;
        }
        if (!edge.edgeType.fromPoint) return;
        var top = edge.edgeType.getPoint(0.5);
        x.push(top.x - 25, top.x + 25);
        y.push(top.y - 15, top.y + 15);
      });
      (net.lavDiagGroups || []).forEach(function(group) {
        group.edges.forEach(function(edge) {
          // With what was changed with the mouse
          edge = net.lavDiagEdited(edge);
          var a = net.body.nodes[edge.from], b = net.body.nodes[edge.to], px, py;
          if (edge.hidden || !a || !b) return;
          if (a === b) {
            // Approximate outer end of the loop with its value
            px = a.x + 110 * Math.cos(edge.selfReference.angle);
            py = a.y - 100 * Math.sin(edge.selfReference.angle);
          } else if (edge.smooth && edge.smooth.enabled && edge.smooth.type !== 'diagonalCross') {
            // Middle of the curve, as in .edge_points()
            var via = net.lavDiagVia(a, b, edge.smooth);
            px = (a.x + b.x) / 4 + via.x / 2;
            py = (a.y + b.y) / 4 + via.y / 2;
          } else {
            return;
          }
          x.push(px - 25, px + 25);
          y.push(py - 15, py + 15);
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

#' Diameter of the circles of the latent variables in plot_cfa()
#' @noRd
#' @keywords internal
.factor_diameter <- 88

#' Font size with which a label fits into the circle of a latent variable
#'
#' vis.js makes a circle larger if its label is wider than the diameter minus 5 units on each
#' side. The text stays within a circle that is smaller by this margin, so all circles keep the
#' same size. The widths of the characters are those of Arial, the font of vis.js, rounded up in
#' groups, with a reserve for similar fonts.
#' @param label Labels of the latent variables.
#' @return Integer vector, at most 40.
#' @noRd
#' @keywords internal
.factor_font <- function(label) {
  # Widths as parts of the font size; characters that are not listed count as 1
  groups <- c("fijltI.,:;'|!/ " = 0.28, "r-()" = 0.34, "abcdeghknopqsuvxyz0123456789_J" = 0.56,
              "FLTZ" = 0.62, "ABEKPSVXY" = 0.67, "CDHNRUw" = 0.73, "GOQ" = 0.78, "Mm" = 0.84)
  chars  <- strsplit(names(groups), "")
  widths <- stats::setNames(rep(unname(groups), lengths(chars)), unlist(chars))

  width <- vapply(strsplit(label, ""), function(ch) {
    w <- unname(widths[ch])
    # Latin letters with diacritics, without the wide ones; Greek letters
    latin <- grepl("[\u00c0-\u017f]", ch) & !grepl("[\u00c6\u00e6\u0152\u0153\u0174]", ch)
    w[latin] <- ifelse(ch == tolower(ch), 0.62, 0.78)[latin]
    w[grepl("[\u0370-\u03ff]", ch)] <- 0.84
    sum(ifelse(is.na(w), 1, w))
  }, numeric(1))

  # Corners of the text, whose letters are up to 0.4 above and below its middle
  corner <- sqrt((1.05 * width / 2)^2 + 0.4^2)
  as.integer(pmin(40, floor((.factor_diameter / 2 - 5) / corner)))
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
.est_ci <- function(est, lower, upper) {
  dplyr::coalesce(.ci(est, lower, upper), .fnum(est))
}

#' Tooltip of a parameter
#'
#' Shows the estimate, and the confidence interval, the standard error and the test only where
#' lavaan gives them. Fixed parameters have no test and a standard error of 0 or none.
#' @param d Data frame with `est`, `ci.lower`, `ci.upper`, `se`, `z` and `pvalue`.
#' @param name Name of the parameter, one or one per row.
#' @return Character vector (HTML); `NA` without an estimate.
#' @noRd
#' @keywords internal
.estimate_title <- function(d, name) {
  has_se   <- !is.na(d$se) & d$se > 0
  has_test <- !is.na(d$z) & !is.na(d$pvalue)
  title <- paste0(
    "<i>", name, "</i> = ", .est_ci(d$est, d$ci.lower, d$ci.upper),
    ifelse(has_se, paste0("<br><i>SE</i> = ", .fnum(d$se, digits = 3)), ""),
    ifelse(has_test, paste0("<br><i>z</i> = ", .fnum(d$z), ", <i>p </i>",
                            .fnum(d$pvalue, pvalue = TRUE)), "")
  )
  ifelse(is.na(d$est), NA_character_, title)
}

#' JavaScript for the tooltips of the edges
#'
#' A tooltip belongs to the edge whose label is under the pointer, otherwise to the nearest edge
#' within 10 units, the limit of vis.js. Nodes come first, as in vis.js, but a circle only where it
#' is drawn: vis.js takes the square around it, also over labels beside the circle. vis.js itself
#' - ignores the labels and measures the distance to a curve between the centers of the nodes, but
#'   draws the curve between their borders, so the label of an arc can be too far away;
#' - takes the last one of several near edges and keeps its tooltip on the label of another edge.
#'
#' The function replaces two methods of the interaction handler of this one network. While they
#' run, only the right edge says that it is under the pointer. An edge without a tooltip then shows
#' none, not that of its neighbor.
#'
#' The box of visNetwork opens next to the pointer. It ignores the mouse here: after the pointer
#' had touched it, the box closed and did not open again on the same edge.
#' @noRd
#' @keywords internal
.js_edge_tooltips <- function() {
  "function(el) {
    var graph = document.getElementById('graph' + el.id), net = graph.chart,
        handler = net.interactionHandler;

    // Distance to the rectangle of the label (labels are horizontal), 0 inside
    function toLabel(edge, point) {
      if (!edge.labelModule.visible()) return Infinity;
      var box = edge.labelModule.getSize();
      return Math.hypot(Math.max(box.left - point.x, 0, point.x - box.left - box.width),
                        Math.max(box.top - point.y, 0, point.y - box.top - box.height));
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

    function isCircle(node) { return node.options.shape === 'circle'; }
    function isInCircle(node, point) {
      return Math.hypot(point.x - node.x, point.y - node.y) < node.shape.radius;
    }

    // Also for .js_edit_edges(): the edge at a point, and whether it is its value or its line
    net.lavDiagEdgeAt = function(point, limit) {
      var edge = closest(toLabel, 3, point);
      if (edge) return {edge: edge, part: 'label'};
      edge = closest(toLine, limit, point);
      return edge && {edge: edge, part: 'line'};
    };
    // nodeIndices has no hidden nodes
    net.lavDiagNodeAt = function(point) {
      var box = {left: point.x, right: point.x, top: point.y, bottom: point.y};
      return net.body.nodeIndices.some(function(id) {
        var node = net.body.nodes[id];
        return isCircle(node) ? isInCircle(node, point) : node.isOverlappingWith(box);
      });
    };

    ['_checkShowPopup', '_checkHidePopup'].forEach(function(name) {
      var original = handler[name];
      handler[name] = function(pointer) {
        var point = net.canvas.DOMtoCanvas(pointer), edges = Object.values(net.body.edges),
            circles = Object.values(net.body.nodes).filter(isCircle),
            target = net.lavDiagEdgeAt(point, 10);
        function isTarget() { return target !== null && this === target.edge; }
        function inCircle() { return isInCircle(this, point); }
        edges.forEach(function(edge) { edge.isOverlappingWith = isTarget; });
        circles.forEach(function(node) { node.isOverlappingWith = inCircle; });
        try {
          return original.apply(handler, arguments);
        } finally {
          edges.concat(circles).forEach(function(item) { delete item.isOverlappingWith; });
        }
      };
    });

    Array.from(graph.children).forEach(function(child) {
      if (child.style.position === 'fixed') child.style.pointerEvents = 'none';
    });
  }"
}
