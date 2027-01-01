# Places where the lines of plot_cfa() touch their nodes.
#
# By default, vis.js draws a line towards the center of a node, and it ends where it meets the border. An end
# can also have a fixed place on the border. It is an angle in degrees, 0 = right and 90 = up, measured in the
# node after it was scaled to a square or circle: 0, 90, 180 and 270 are the middles of the sides, 45 is the
# corner of every box, and the place stays the same if the size of the node changes.
#
# In a tree to the right or left, lines have the column `side_end` (`.add_side_ends()`) if they end in the
# middle of a side of a box: loadings at the side that faces the factor, arcs within a column at the side to which
# they bulge. All other places come from the user, with the mouse or from `from_angle` and `to_angle` of a list
# given as `layout`.

#' Mark the lines that end in the middle of the side of a box
#'
#' Which side it is, is decided in the browser, because the nodes can be moved and the arcs bent.
#' @param edges Edges of the model or of the modification indices. An edge that ends at the residual of a variable has
#'   its node there, which keeps the usual end.
#' @param coords Layout from `.compute_layout()`.
#' @return `edges` with the column `side_end`, if there is such a line: `"from"`, `"to"`, `"both"` or `NA`.
#' @noRd
#' @keywords internal
.add_side_ends <- function(edges, coords) {
  from <- match(edges$from, coords$id)
  to   <- match(edges$to, coords$id)
  # The other end of an arc can be a residual, which belongs to the same column
  is_arc <- edges$op %in% c("~~", "~", "<~") & edges$from != edges$to &
    (coords$level[from] == coords$level[to]) %in% c(TRUE, NA)
  at_from <- is_arc & coords$shape[from] %in% "box"
  at_to   <- (is_arc | edges$op %in% "=~") & coords$shape[to] %in% "box"
  edges$side_end <- NULL
  if (any(at_from | at_to)) {
    edges$side_end <- ifelse(at_from & at_to, "both", ifelse(at_from, "from", ifelse(at_to, "to", NA)))
  }
  edges
}

#' Coordinates of the ends of the edges, with the default places at the sides of boxes
#'
#' The same rule as `angleOf()` in `.js_line_ends()`, for nodes at their default places. A loading ends at the side
#' that faces the other end of the line. If the other end is above or below the box, no side does, and the line
#' ends as all others. An arc ends at the side to which it bulges; a straight line has none.
#' @param edges Edges after `.set_curvature()`, with or without the column `side_end`.
#' @param start,end Coordinates (`x`, `y`) of the nodes at their ends, one row per edge.
#' @param coords Layout from `.compute_layout()`.
#' @return List with `start` and `end`, with `x` at the side of the box where the edge ends there.
#' @noRd
#' @keywords internal
.side_points <- function(edges, start, end, coords) {
  if ("side_end" %in% names(edges)) {
    from <- match(edges$from, coords$id)
    to   <- match(edges$to, coords$id)
    is_loading <- edges$op %in% "=~"
    dx   <- start$x - end$x
    half <- coords$half_x[to]
    bend <- edges$smooth.enabled * edges$smooth.roundness * ifelse(edges$smooth.type == "curvedCCW", -1, 1)
    side <- sign(bend * (end$y - start$y))
    start$x <- start$x + ifelse(edges$side_end %in% c("from", "both"), side * coords$drawn_x[from], 0)
    end$x   <- end$x + ifelse(!edges$side_end %in% c("to", "both"), 0,
                              ifelse(is_loading, ifelse(abs(dx) > half, sign(dx) * half, 0),
                                     side * coords$drawn_x[to]))
  }
  list(start = start, end = end)
}

#' Curvature of the arcs that end at the outer sides of boxes in a column
#'
#' Longer arcs are higher, so that arcs of different lengths stay apart, and there is always room for a value. The
#' arc passes beside the boxes between its ends, which can be wider, and meets its own boxes from outside.
#' @param edges Arcs between variables of the same column.
#' @param coords Layout from `.compute_layout()`.
#' @param start,end Coordinates (`x`, `y`) of the variables or their residuals at the ends of the arcs.
#' @param from_side,to_side Does the arc end at the side of a box there?
#' @param side Side of the arcs: 1 = right, -1 = left.
#' @return Curvatures.
#' @noRd
#' @keywords internal
.side_bends <- function(edges, coords, start, end, from_side, to_side, side) {
  vapply(seq_len(nrow(edges)), function(i) {
    from <- match(edges$from[i], coords$id)
    to   <- match(edges$to[i], coords$id)
    # Distances from the middle of the column to the side of the arc
    a <- side[i] * (start$x[i] - coords$x[from]) + from_side[i] * coords$drawn_x[from]
    b <- side[i] * (end$x[i] - coords$x[from]) + to_side[i] * coords$drawn_x[to]
    size   <- abs(end$y[i] - start$y[i])
    height <- 28 + 0.35 * size
    # The control point is further out than the ends
    ends <- c(a[from_side[i]], b[to_side[i]])
    height <- max(height, ends - (a + b) / 2 + 10)
    between <- which(coords$level == coords$level[from] & abs(coords$y - start$y[i]) < size &
                       abs(coords$y - end$y[i]) < size)
    for (k in setdiff(between, c(from, to))) {
      # The place on the arc at the upper and lower end of the box, as a share of its length
      t <- (abs(coords$y[k] - start$y[i]) + c(-1, 1) * (coords$half_y[k] + 4)) / size
      t <- pmin(0.95, pmax(0.05, t))
      height <- max(height, (coords$drawn_x[k] + 10 - a - t * (b - a)) / (2 * t * (1 - t)))
    }
    .bend_for(height / size)
  }, numeric(1))
}

#' JavaScript for the places where the lines touch their nodes
#'
#' A function of the network and the edits of `.js_edit_edges()`, whose code contains it. It returns:
#' - `use(edge)`: `from` and `to` of the `edgeType` of an edge are what vis.js draws the line between. Where the
#'   line has a fixed place, they become an object that is like the node, but at this place and without a
#'   size. vis.js then puts the arrowhead exactly there, and measures the curves from there. The `edgeType` keeps
#'   the nodes that vis.js sets when the data of the edge change.
#' - `refresh(edge, ctx)`: vis.js draws a line between points (`fromPoint`, `toPoint`) that it computes only
#'   afterwards, with the arrowheads. A line whose end has just moved would be drawn to the old place, so they are
#'   computed before every drawing. With `always`, this is done for all lines, so that their visible part is known
#'   before the first drawing and while a line is bent.
#' - `at(edge, side)`: the fixed place of an end (`side` is `from` or `to`), or null for the way of vis.js;
#'   `point()` is the same for an edge that is not drawn.
#' - `followsBend(edge)`: does the default place of an end depend on the direction in which the arc is bent?
#' - `angleAt(node, point, near, step)`: the angle of the place on the border closest to a point, with a stop
#'   every 45 degrees: the middles of the sides and the corners. With `step`, the distance of the lines of a grid, it is
#'   the closest place where the border crosses one of them, or a stop if it is near.
#' - `inward(node, point)`: the direction from a point of the border into the node.
#' @noRd
#' @keywords internal
.js_line_ends <- function() {
  "function(net, edits) {
    // The shape of a box can be changed by hand (.js_override())
    function isAtSide(line, side, node) {
      return (line.sideEnd === side || line.sideEnd === 'both') && node.options.shape === 'box';
    }
    // Degrees, or null for an end without a fixed place. `line` has the `key`, the `op`, the column `sideEnd` and
    // the form `smooth` of the edge
    function angleOf(line, side, node, other) {
      var edit = edits[line.key], given = edit && edit[side + '_angle'], dx = other.x - node.x;
      if (typeof given === 'number') return given;
      if (!isAtSide(line, side, node)) return null;
      // The side that faces the other end, also after one of the nodes was moved
      if (line.op === '=~') return Math.abs(dx) <= node.shape.width / 2 ? null : dx < 0 ? 180 : 0;
      return arcSide(line, side, node, other);
    }
    // Does the default place of an end depend on the direction of the arc?
    function followsBend(edge) {
      var edit = edits[edge.lavDiagKey] || {};
      return edge.lavDiagOp !== '=~' && ['from', 'to'].some(function(side) {
        return isAtSide({sideEnd: edge.lavDiagSideEnd}, side, edge[side]) && typeof edit[side + '_angle'] !== 'number';
      });
    }
    // The side to which an arc bulges. A straight line has none
    function arcSide(line, side, node, other) {
      var smooth = line.smooth, bend = smooth.type === 'curvedCCW' ? -smooth.roundness : smooth.roundness,
          from = side === 'from' ? node : other, to = side === 'from' ? other : node,
          out = Math.sign((bend || 0) * (to.y - from.y)), half = node.shape.width / 2;
      if (!out) return null;
      // Nodes that were moved apart: only if the arc comes to this side from outside
      if (Math.abs(to.x - from.x) >= half + other.shape.width / 2) {
        var via = net.lavDiagVia({x: from.x + (isAtSide(line, 'from', from) ? out * from.shape.width / 2 : 0), y: from.y},
                                 {x: to.x + (isAtSide(line, 'to', to) ? out * to.shape.width / 2 : 0), y: to.y}, smooth);
        if (out * (via.x - node.x) <= half) return null;
      }
      return out > 0 ? 0 : 180;
    }
    // As far from the border as vis.js ends its lines. With `ctx`, vis.js updates the size of the node first
    function pointOf(node, angle, ctx) {
      if (ctx) node.distanceToBorder(ctx, 0);
      var a = angle * Math.PI / 180, w = node.shape.width, h = node.shape.height;
      // A node that has never been drawn
      if (!(w > 0 && h > 0)) return null;
      var direction = Math.atan2(-Math.sin(a) * h, Math.cos(a) * w),
          distance = node.distanceToBorder(undefined, direction);
      return {x: node.x + distance * Math.cos(direction), y: node.y + distance * Math.sin(direction)};
    }
    function point(line, side, node, other, ctx) {
      var angle = node && other ? angleOf(line, side, node, other) : null;
      return angle === null ? null : pointOf(node, angle, ctx);
    }
    function at(edge, side, ctx) {
      if (!edge.lavDiagMovable) return null;
      var line = {key: edge.lavDiagKey, op: edge.lavDiagOp, sideEnd: edge.lavDiagSideEnd,
                  smooth: net.lavDiagSmooth(edge)};
      return point(line, side, edge[side], edge[side === 'from' ? 'to' : 'from'], ctx);
    }

    function use(edge) {
      var type = edge.edgeType;
      ['from', 'to'].forEach(function(side) {
        var node = type[side];
        Object.defineProperty(type, side, {
          get: function() {
            var p = at(edge, side), out;
            if (!p) return node;
            out = Object.create(node);
            out.x = p.x;
            out.y = p.y;
            out.distanceToBorder = function() { return 0; };
            return out;
          },
          set: function(value) { node = value; }
        });
      });
    }
    // The same steps as in drawArrows() of vis.js
    function refresh(edge, ctx, always) {
      if (!edge.connected || edge.options.hidden || edge.from === edge.to) return;
      if (!always && !at(edge, 'from', ctx) && !at(edge, 'to', ctx)) return;
      var type = edge.edgeType, values = edge.getFormattingValues(), via = type.getViaNode();
      type.fromPoint = type.from;
      type.toPoint = type.to;
      ['from', 'to'].forEach(function(side) {
        if (!values[side + 'Arrow']) return;
        type[side + 'Point'] =
          type.getArrowData(ctx, side, via, edge.selected, edge.hover, values).core;
      });
    }

    function limit(value) { return Math.min(1, Math.max(-1, value)); }
    function round(angle) { return Math.round((angle + 360) % 360 * 10) / 10 % 360; }
    // Closest crossing of the border and the grid, or null if no line of the grid crosses the node
    function crossingAt(node, p, step) {
      var size = {x: node.shape.width / 2, y: node.shape.height / 2}, isBox = node.options.shape === 'box',
          best = null, distance = Infinity;
      ['x', 'y'].forEach(function(axis) {
        var other = axis === 'x' ? 'y' : 'x';
        for (var i = Math.ceil((node[axis] - size[axis]) / step); i * step <= node[axis] + size[axis]; i++) {
          [-1, 1].forEach(function(side) {
            var u = (i * step - node[axis]) / size[axis], at = {}, angle, found, d;
            // pointOf() is a little outside the border, which moves the place along it too
            for (var k = 0; k < 3; k++) {
              at[axis] = limit(u);
              at[other] = side * (isBox ? 1 : Math.sqrt(1 - at[axis] * at[axis]));
              angle = Math.atan2(-at.y, at.x) * 180 / Math.PI;
              found = pointOf(node, angle);
              u += (i * step - found[axis]) / size[axis];
            }
            d = Math.hypot(found.x - p.x, found.y - p.y);
            if (d < distance) {
              distance = d;
              best = angle;
            }
          });
        }
      });
      return best;
    }
    function angleAt(node, p, near, step) {
      var a = node.shape.width / 2, b = node.shape.height / 2, isBox = node.options.shape === 'box',
          u = (p.x - node.x) / a, v = (node.y - p.y) / b;
      if (isBox && Math.max(Math.abs(u), Math.abs(v)) > 1) {
        u = limit(u);
        v = limit(v);
      } else if (isBox && a * (1 - Math.abs(u)) < b * (1 - Math.abs(v))) {
        u = u < 0 ? -1 : 1;
      } else if (isBox) {
        v = v < 0 ? -1 : 1;
      }
      var angle = Math.atan2(v, u) * 180 / Math.PI, before = Math.floor(angle / 45) * 45,
          here = pointOf(node, angle), first = pointOf(node, before), second = pointOf(node, before + 45),
          // Half of the way between two stops is always free, also on small nodes
          reach = Math.min(near, Math.hypot(first.x - second.x, first.y - second.y) / 4);
      if (Math.hypot(here.x - first.x, here.y - first.y) < reach) return round(before);
      if (Math.hypot(here.x - second.x, here.y - second.y) < reach) return round(before + 45);
      var crossing = step ? crossingAt(node, here, step) : null;
      return round(crossing === null ? angle : crossing);
    }
    function inward(node, p) {
      var u = (p.x - node.x) / node.shape.width, v = (p.y - node.y) / node.shape.height;
      if (node.options.shape === 'box') {
        // At a corner, along the diagonal
        if (Math.abs(Math.abs(u) - Math.abs(v)) < 0.005) return Math.atan2(-Math.sign(v), -Math.sign(u));
        return Math.abs(u) > Math.abs(v) ? Math.atan2(0, -u) : Math.atan2(-v, 0);
      }
      return Math.atan2(-v / node.shape.height, -u / node.shape.width);
    }
    return {at: at, point: point, followsBend: followsBend, use: use, refresh: refresh, angleAt: angleAt, inward: inward};
  }"
}
