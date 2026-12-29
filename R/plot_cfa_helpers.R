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
  same_row <- tree & edges$op %in% c("~~", "~") & from$level == to$level
  roundness[is.na(roundness) & same_row] <- 0.35

  # Side of the arc: the free side of the row, otherwise away from the center of the graph
  side_x <- ifelse(same_row, from$side_x, (start$x + end$x) / 2 - mean(coords$x))
  side_y <- ifelse(same_row, from$side_y, (start$y + end$y) / 2 - mean(coords$y))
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

#' JavaScript that makes the view include arcs and loops
#'
#' vis.js fits the view to the nodes only, so arcs outside the outer nodes would be cut off.
#' With tabs, the view includes the nodes, arcs and loops of all groups (`net.lavDiagGroups`, set
#' by `.js_tabs()`), so that nothing is cut off after a change of the group.
#' The function is an event handler for the first drawing (`this` is the network). It extends
#' `fit()`, because visNetwork calls `fit()` again when the size of the widget changes.
#' @noRd
#' @keywords internal
.js_fit_arcs <- function() {
  "function() {
    var net = this, fit = net.fit;
    net.fit = function(options) {
      fit.apply(net, arguments);
      if (options && options.nodes) return;
      var canvas = net.canvas.frame.canvas;
      if (!canvas.clientWidth || !canvas.clientHeight) return;
      var x = [], y = [];
      Object.values(net.body.nodes).forEach(function(node) {
        // A hidden node (of another group) is not drawn and has no size
        var box = node.options.hidden ?
          {left: node.x - 45, right: node.x + 45, top: node.y - 40, bottom: node.y + 40} :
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
          var a = net.body.nodes[edge.from], b = net.body.nodes[edge.to], px, py;
          if (edge.hidden || !a || !b) return;
          if (a === b) {
            // Approximate outer end of the loop with its value
            px = a.x + 110 * Math.cos(edge.selfReference.angle);
            py = a.y - 100 * Math.sin(edge.selfReference.angle);
          } else if (edge.smooth && edge.smooth.enabled && edge.smooth.type !== 'diagonalCross') {
            // Middle of the curve, as in .edge_points()
            var bend = edge.smooth.roundness * (edge.smooth.type === 'curvedCW' ? 1 : -1),
                size = (0.5 + Math.abs(bend) / 2) * Math.hypot(b.x - a.x, b.y - a.y),
                angle = Math.atan2(a.y - b.y, b.x - a.x) + (0.5 + bend / 2) * Math.PI;
            px = (a.x + b.x) / 4 + (a.x + size * Math.sin(angle)) / 2;
            py = (a.y + b.y) / 4 + (a.y + size * Math.cos(angle)) / 2;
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
