# Places where the lines of plot_cfa() touch their nodes.
#
# By default, vis.js draws a line towards the center of a node, and it ends where it meets the border. An end
# can also have a fixed place on the border. It is an angle in degrees, 0 = right and 90 = up, measured in the
# node after it was scaled to a square or circle: 0, 90, 180 and 270 are the middles of the sides, 45 is the
# corner of every box, and the place stays the same if the size of the node changes.
#
# In a tree to the right or left, loadings have the column `side_end` (`.add_side_ends()`): their arrows end
# in the middle of the side of the box that faces the factor. All other places come from the user, with the mouse
# or from `from_angle` and `to_angle` of a list given as `layout`.

#' Mark the loadings whose arrows end in the middle of the side of a box
#'
#' Which side it is, is decided in the browser, because the nodes can be moved.
#' @param edges Edges of the model or of the modification indices.
#' @param coords Layout from `.compute_layout()`.
#' @return `edges` with the column `side_end` (`TRUE` or `NA`), if there is such a loading.
#' @noRd
#' @keywords internal
.add_side_ends <- function(edges, coords) {
  at_side <- edges$op %in% "=~" & coords$shape[match(edges$to, coords$id)] %in% "box"
  if (any(at_side)) edges$side_end <- ifelse(at_side, TRUE, NA)
  edges
}

#' Coordinates of the ends of the edges, with the default places at the sides of boxes
#'
#' The same rule as `angleOf()` in `.js_line_ends()`: the side faces the other end of the line. If the other end is
#' above or below the box, no side does, and the line ends as all others.
#' @param edges Edges, with or without the column `side_end`.
#' @param start,end Coordinates (`x`, `y`) of the nodes at their ends, one row per edge.
#' @param coords Layout from `.compute_layout()`.
#' @return `end`, with `x` at the side of the box where the edge ends there.
#' @noRd
#' @keywords internal
.side_points <- function(edges, start, end, coords) {
  if (!"side_end" %in% names(edges)) return(end)
  half <- coords$half_x[match(edges$to, coords$id)]
  dx   <- start$x - end$x
  end$x <- end$x + ifelse(edges$side_end %in% TRUE & abs(dx) > half, sign(dx) * half, 0)
  end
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
#' - `angleAt(node, point, near, step)`: the angle of the place on the border closest to a point, with a stop in the
#'   middle of the sides. With `step`, the distance of the lines of a grid, it is the closest place where the border
#'   crosses one of them, or the middle of a side if it is near.
#' - `inward(node, point)`: the direction from a point of the border into the node.
#' @noRd
#' @keywords internal
.js_line_ends <- function() {
  "function(net, edits) {
    // Degrees, or null for an end without a fixed place
    function angleOf(key, sideEnd, side, node, other) {
      var edit = edits[key], given = edit && edit[side + '_angle'];
      if (typeof given === 'number') return given;
      if (side !== 'to' || !sideEnd) return null;
      // The side that faces the other end, also after one of the nodes was moved
      var dx = other.x - node.x;
      return Math.abs(dx) <= node.shape.width / 2 ? null : dx < 0 ? 180 : 0;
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
    function point(key, sideEnd, side, node, other, ctx) {
      var angle = node && other ? angleOf(key, sideEnd, side, node, other) : null;
      return angle === null ? null : pointOf(node, angle, ctx);
    }
    function at(edge, side, ctx) {
      if (!edge.lavDiagMovable) return null;
      return point(edge.lavDiagKey, edge.lavDiagSideEnd, side, edge[side],
                   edge[side === 'from' ? 'to' : 'from'], ctx);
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
      var angle = Math.atan2(v, u) * 180 / Math.PI, side = Math.round(angle / 90) * 90,
          here = pointOf(node, angle), middle = pointOf(node, side),
          // Half the side, or for round nodes the smaller radius
          half = !isBox ? Math.min(a, b) : side % 180 === 0 ? b : a;
      // On small nodes, the stop leaves room for other places
      if (Math.hypot(here.x - middle.x, here.y - middle.y) < Math.min(near, 0.4 * half)) return round(side);
      var crossing = step ? crossingAt(node, here, step) : null;
      return round(crossing === null ? angle : crossing);
    }
    function inward(node, p) {
      var u = (p.x - node.x) / node.shape.width, v = (p.y - node.y) / node.shape.height;
      if (node.options.shape === 'box') {
        return Math.abs(u) > Math.abs(v) ? Math.atan2(0, -u) : Math.atan2(-v, 0);
      }
      return Math.atan2(-v / node.shape.height, -u / node.shape.width);
    }
    return {at: at, point: point, use: use, refresh: refresh, angleAt: angleAt, inward: inward};
  }"
}
