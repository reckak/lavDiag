# Editing the edges of plot_cfa() with the mouse: curvature, ends, position of the value, side of loops.

#' Angles of loops in steps of 5 degrees
#'
#' While a loop is dragged, its angle is only known in the browser, where `.loop_angle()` cannot
#' be called. The browser therefore takes the angles from this table.
#' @return List with the angles for circles and for boxes: element i is for 5 * (i - 1) degrees.
#' @noRd
#' @keywords internal
.loop_angles <- function() {
  angle <- seq(0, 355, by = 5) * pi / 180
  list(circle = vapply(angle, .loop_angle, numeric(1), latent = TRUE),
       box    = vapply(angle, .loop_angle, numeric(1), latent = FALSE))
}

#' JavaScript for editing the edges with the mouse
#'
#' - Dragging the value of an edge moves it along the edge.
#' - Dragging the line across its direction changes its curvature, and along its direction its skew,
#'   i.e. to which end the curve leans. A click selects an edge, which then has a handle
#'   for the same purpose, because the value can cover most of a short line.
#' - Dragging the start or the end of a line between two variables moves it along the border of its node
#'   (`.js_line_ends()`). A selected edge has a handle at both ends. They lie on the border, so they come before the
#'   node. The end of any other edge can be dragged from outside the node, or from very close to its border, and only
#'   if no second line ends there.
#' - Dragging a loop, or its value, moves it around the variable.
#' - A double click restores the edge.
#'
#' What a drag does is decided where it starts. After the handles, nodes come first; everywhere else vis.js moves the
#' view as before. With touch, only the selected edge can be edited, because there is no
#' highlighting under the pointer that announces it.
#'
#' The function replaces the event listeners of this one network and calls the original ones for
#' everything that does not belong to an edge. The curvature is written to the data of the edge in
#' the form of `.set_curvature()`. The curves `curvedCW` and `curvedCCW` of vis.js are not symmetric;
#' `net.lavDiagVia()` replaces their control point in every edge, also without edits.
#'
#' vis.js draws the value at `getPoint(0.5)`, halfway between the center of a variable, hidden behind
#' it, and the base of an arrowhead. This is not the middle of what can be seen of the line, the less
#' so the shorter it is. `drawLabel()` of every edge therefore runs with another `getPoint(0.5)`: a
#' point on the visible line from border to border, including the arrowheads. vis.js draws all values
#' first, then the nodes, then the arrowheads, which would cover the values of very short lines. Here
#' the value follows the arrowheads of its edge, unless it would cover a node.
#'
#' vis.js also misses the ends of some loops, depending on angle and size of the node. `.loop_angle()` avoids
#' this for nodes of the usual sizes; `correctLoop()` corrects what is left.
#'
#' Curvature and skew have no limits. A strong curve (`net.lavDiagIsStrong()`) can start backwards and cross
#' its own variable, or be many times longer than the straight line. The search of vis.js for its border and
#' the direction of its arrowhead are then wrong, and `correctArrow()` repeats them. All other curves are
#' left as vis.js draws them.
#'
#' Curvature and skew are measured between the points where the line starts and ends: the centers of the nodes, or
#' the fixed place of an end. `grab()` therefore converts them when an automatic end becomes a fixed one, so that
#' the curve does not jump. A straight line whose end was moved to the far side of its node runs behind it, and
#' `correctEnd()` turns the arrowhead, which vis.js draws above the nodes, so that it is outside.
#'
#' `net.lavDiagEdits` keeps the edits by variables and operator, not by the id of the edge, because
#' the tabs of the groups replace the edges. The lines of the modification indices (`.js_mi()`) have
#' keys of their own, because a fixed parameter can have a line of the model and one of its index.
#' `net.lavDiagEdited()` applies the edits to the data of an edge. It needs `net.lavDiagEdgeAt()` and
#' `net.lavDiagNodeAt()` of `.js_edge_tooltips()`.
#'
#' The third argument in JavaScript has `angles`, the result of `.loop_angles()` or null without
#' loops, and `edits`, those of a list given as `layout` (`.edits_data()`) or null. They are applied
#' like edits with the mouse, so a double click restores the default.
#' @noRd
#' @keywords internal
.js_edit_edges <- function() {
  paste0("function(el, x, start) {
    var net = document.getElementById('graph' + el.id).chart, canvas = net.canvas.frame.canvas,
        listeners = net.body.eventListeners, handler = net.interactionHandler,
        data = net.body.data, edits = {}, hover = null, selected = null, drag = null,
        ends = (", .js_line_ends(), ")(net, edits);
    net.lavDiagEdits = edits;

    function redraw() { net.body.emitter.emit('_requestRedraw'); }
    function clamp(value, low, high) { return Math.min(high, Math.max(low, value)); }
    function round(value) { return Math.round(value * 1000) / 1000; }
    function isLoop(edge) { return edge.from === edge.to; }
    function isEnd(part) { return part === 'from' || part === 'to'; }

    // The variables of an edge, also if it ends at a residual
    function owner(id) {
      var node = data.nodes.get(id);
      return node && node.attached_to || id;
    }
    function keyOf(item) {
      return JSON.stringify([owner(item.from), item.op, owner(item.to)]
        .concat(item.layer === 'mi' ? 'mi' : []));
    }
    function edgeOf(key) {
      return key && net.body.edgeIndices.map(function(id) { return net.body.edges[id]; })
        .find(function(edge) { return edge.lavDiagKey === key && edge.connected; });
    }

    net.lavDiagEdited = function(item) {
      var edit = edits[keyOf(item)], out = Object.assign({}, item);
      if (!edit) return out;
      out.lavDiagOriginal = item.lavDiagOriginal ||
        {smooth: item.smooth, selfReference: item.selfReference};
      if (edit.smooth) out.smooth = edit.smooth;
      if (edit.skew !== undefined && typeof out.smooth === 'object') {
        out.smooth = Object.assign({}, out.smooth, {skew: edit.skew});
      }
      if (edit.angle !== undefined) {
        out.selfReference = Object.assign({}, item.selfReference, {angle: edit.angle});
      }
      return out;
    };
    // Curvature, positive for 'curvedCW'
    // Curves of vis.js lean to one of the variables, because the position of their control point is
    // measured from the start of the line. Here it is above the middle, or moved from there by
    // `skew`: -0.5 is above the start of the line and 0.5 above its end. The height is that of vis.js,
    // as a share of the distance between the variables, and the curvature itself beyond 1, where that
    // formula ends. See also .bend_height() and .edge_points()
    function heightOf(bend) {
      if (Math.abs(bend) > 1) return bend;
      return (0.5 + Math.abs(bend) / 2) * Math.sin(bend * Math.PI / 2);
    }
    net.lavDiagVia = function(from, to, smooth) {
      var dx = to.x - from.x, dy = to.y - from.y, along = 0.5 + (smooth.skew || 0),
          height = heightOf(smooth.type === 'curvedCCW' ? -smooth.roundness : smooth.roundness);
      return {x: from.x + along * dx + height * dy, y: from.y + along * dy - height * dx};
    };
    // Curves that are bent or lean so much that they can start backwards, through their own variable
    net.lavDiagIsStrong = function(smooth) {
      return /^curvedC?CW$/.test(smooth.type) &&
        (smooth.roundness > 1 || Math.abs(smooth.skew || 0) > 0.5);
    };
    // Points between which the line of an edge in the data is measured. .js_fit_arcs() needs them
    net.lavDiagEnds = function(item) {
      var a = net.body.nodes[item.from], b = net.body.nodes[item.to], key = keyOf(item);
      return {from: ends.point(key, item.side_end, 'from', a, b) || a,
              to: ends.point(key, item.side_end, 'to', b, a) || b};
    };
    // Form of an edge as it is drawn. vis.js does not know `skew`
    net.lavDiagSmooth = function(edge) {
      var smooth = edge.edgeType.options.smooth, edit = edits[edge.lavDiagKey];
      return {type: smooth.type, roundness: smooth.enabled ? smooth.roundness : 0,
              skew: smooth.enabled && edit ? edit.skew : 0};
    };
    function useVia(edge) {
      var type = edge.edgeType, original = type._getViaCoordinates, arrow = type.getArrowData;
      if (type.lavDiagTips) return;
      // Where the arrowheads end, for visibleOf()
      type.lavDiagTips = {};
      type.getArrowData = function(ctx, position) {
        var out = arrow.apply(type, arguments);
        if (position !== 'middle') {
          if (isLoop(edge)) {
            correctLoop(edge, position, out);
          } else if (ends.at(edge, position)) {
            correctEnd(edge, position, out);
          } else if (net.lavDiagIsStrong(net.lavDiagSmooth(edge))) {
            correctArrow(edge, position, out);
          }
        }
        type.lavDiagTips[position] = out.point;
        return out;
      };
      ends.use(edge);
      if (!original) return;
      type._getViaCoordinates = function() {
        var smooth = type.options.smooth;
        if (smooth.type !== 'curvedCW' && smooth.type !== 'curvedCCW') return original.call(type);
        return net.lavDiagVia(type.from, type.to, net.lavDiagSmooth(edge));
      };
    }
    // vis.js searches the border of a variable by bisection over the whole curve, and takes the length of
    // an arrowhead as a share of the straight line. Both fail for a curve that crosses its variable more
    // than once or is much longer than the straight line. This is the crossing next to the end of the curve
    function correctArrow(edge, position, arrow) {
      var type = edge.edgeType, end = position === 'from' ? 0 : 1, other = 1 - end,
          tip = leave(type, end, other, function(p) { return isInside(edge[position], p); }), p, base;
      if (tip === null) return;
      p = type.getPoint(tip);
      base = leave(type, tip, other, function(q) { return Math.hypot(q.x - p.x, q.y - p.y) < arrow.length; });
      if (base === null) return;
      base = type.getPoint(base);
      arrow.angle = Math.atan2(p.y - base.y, p.x - base.x);
      setTip(arrow, p);
    }
    // At a fixed place, the arrowhead has the direction of the line, unless it would then lie on its own node
    function correctEnd(edge, position, arrow) {
      var type = edge.edgeType, p = type[position], end = position === 'from' ? 0 : 1, base = null;
      if (type.options.smooth.enabled) {
        base = leave(type, end, 1 - end, function(q) { return Math.hypot(q.x - p.x, q.y - p.y) < arrow.length; });
      }
      if (base !== null) {
        base = type.getPoint(base);
        arrow.angle = Math.atan2(p.y - base.y, p.x - base.x);
      }
      if (isInside(edge[position], {x: p.x - arrow.length / 2 * Math.cos(arrow.angle),
                                    y: p.y - arrow.length / 2 * Math.sin(arrow.angle)})) {
        arrow.angle = ends.inward(edge[position], p);
      }
      setTip(arrow, {x: p.x, y: p.y});
    }
    function setTip(arrow, p) {
      arrow.point = p;
      arrow.core = {x: p.x - 0.9 * arrow.length * Math.cos(arrow.angle),
                    y: p.y - 0.9 * arrow.length * Math.sin(arrow.angle)};
    }
    // Where a loop meets the border of its variable, seen from its outer end: 'from' is the end that is
    // reached counterclockwise. The direction of the arrowhead there is that of vis.js
    function correctLoop(edge, position, arrow) {
      var circle = edge.edgeType._getCircleData(), sign = position === 'from' ? 1 : -1,
          angle = edge.options.selfReference.angle, step = Math.PI / 90, i = 1, low, high;
      function at(turn) {
        return {x: circle[0] + circle[2] * Math.cos(angle + sign * turn),
                y: circle[1] - circle[2] * Math.sin(angle + sign * turn)};
      }
      while (i < 180 && !isInside(edge.from, at(i * step))) i++;
      if (i === 180) return;
      low = (i - 1) * step;
      high = i * step;
      for (i = 0; i < 12; i++) {
        var middle = (low + high) / 2;
        if (isInside(edge.from, at(middle))) high = middle; else low = middle;
      }
      var p = at(low);
      if (Math.hypot(p.x - arrow.point.x, p.y - arrow.point.y) < 2) return;
      arrow.angle = (position === 'from' ? 1.6 : 0.4) * Math.PI - angle - sign * low;
      setTip(arrow, p);
    }
    // First position in getPoint(), on the way from `start` to `end`, where a condition is not true any more
    function leave(type, start, end, isTrue) {
      var steps = 200, inside = start, outside = null, i, t;
      for (i = 1; i <= steps && outside === null; i++) {
        t = start + (end - start) * i / steps;
        if (isTrue(type.getPoint(t))) inside = t; else outside = t;
      }
      if (outside === null) return null;
      for (i = 0; i < 20; i++) {
        t = (inside + outside) / 2;
        if (isTrue(type.getPoint(t))) inside = t; else outside = t;
      }
      return outside;
    }
    function smoothOf(bend) {
      return {enabled: bend !== 0, type: bend < 0 ? 'curvedCCW' : 'curvedCW',
              roundness: Math.abs(bend)};
    }
    (start.edits || []).forEach(function(given) {
      var edit = {};
      if (given.curvature !== undefined) edit.smooth = smoothOf(given.curvature);
      if (given.skew !== undefined) edit.skew = given.skew;
      if (given.label !== undefined) edit.label = given.label;
      if (given.angle !== undefined) edit.angle = given.angle;
      if (given.from_angle !== undefined) edit.from_angle = given.from_angle;
      if (given.to_angle !== undefined) edit.to_angle = given.to_angle;
      edits[JSON.stringify([given.from, given.op, given.to].concat(given.layer || []))] = edit;
    });
    if (start.edits) data.edges.update(data.edges.get().map(net.lavDiagEdited));

    function change(edge, edit) {
      edits[edge.lavDiagKey] = Object.assign({}, edits[edge.lavDiagKey], edit);
      // The other edits are not in the data of the edge
      if (edit.smooth || edit.angle !== undefined) {
        data.edges.update(net.lavDiagEdited(data.edges.get(edge.id)));
        useVia(edge);
      }
      redraw();
    }
    function restore(edge) {
      var original = data.edges.get(edge.id).lavDiagOriginal;
      delete edits[edge.lavDiagKey];
      if (original) data.edges.update(Object.assign({id: edge.id}, original));
      useVia(edge);
      redraw();
    }

    // The visible line as a list of points, from the border of one variable to that of the other.
    // getPoint() starts at the center of a variable or at the base of an arrowhead.
    function isInside(node, p, depth) {
      var dx = p.x - node.x, dy = p.y - node.y;
      return Math.hypot(dx, dy) < node.distanceToBorder(undefined, Math.atan2(dy, dx)) - (depth || 0);
    }
    function visibleOf(edge) {
      var type = edge.edgeType, tips = type.lavDiagTips || {}, steps = 20, points = [], lengths = [0];
      function isHidden(node) { return function(p) { return isInside(node, p); }; }
      function borderAt(side, end) {
        var node = edge[side], hidden = end, shown = 0.5, behind;
        if (ends.at(edge, side)) {
          // The line starts at the border, but it can run behind its own node from there
          for (var j = 1; j <= 20 && behind === undefined; j++) {
            var s = end + (0.5 - end) * j / 20;
            if (isInside(node, type.getPoint(s), 1)) behind = s;
          }
          shown = behind === undefined ? null : leave(type, behind, 1 - end, isHidden(node));
          return shown === null ? end : shown;
        }
        if (!isInside(node, type.getPoint(end))) return end;
        if (net.lavDiagIsStrong(net.lavDiagSmooth(edge))) {
          shown = leave(type, end, 1 - end, isHidden(node));
          return shown === null ? end : shown;
        }
        for (var i = 0; i < 20; i++) {
          var t = (hidden + shown) / 2;
          if (isInside(node, type.getPoint(t))) hidden = t; else shown = t;
        }
        return shown;
      }
      var first = borderAt('from', 0), last = borderAt('to', 1);
      if (tips.from && first === 0) points.push(tips.from);
      for (var i = 0; i <= steps; i++) points.push(type.getPoint(first + (last - first) * i / steps));
      if (tips.to && last === 1) points.push(tips.to);
      for (i = 1; i < points.length; i++) {
        lengths.push(lengths[i - 1] +
                     Math.hypot(points[i].x - points[i - 1].x, points[i].y - points[i - 1].y));
      }
      return {points: points, lengths: lengths, total: lengths[lengths.length - 1]};
    }
    // Point at a share of the length of the visible line, and the share that is closest to a point
    function pointAt(line, share) {
      var i = 1, length = share * line.total;
      while (i < line.points.length - 1 && line.lengths[i] < length) i++;
      var a = line.points[i - 1], b = line.points[i],
          t = (length - line.lengths[i - 1]) / (line.lengths[i] - line.lengths[i - 1] || 1);
      return {x: a.x + t * (b.x - a.x), y: a.y + t * (b.y - a.y)};
    }
    function shareAt(line, point) {
      var near = closestTo(line.points, point), a = line.lengths[near.index];
      return (a + near.t * (line.lengths[near.index + 1] - a)) / (line.total || 1);
    }

    // Would the value of an edge with its middle at a point be closer to a node than `space`?
    function covers(edge, p, node, space) {
      var size = edge.labelModule.getSize(),
          dx = Math.max(Math.abs(p.x - node.x) - size.width / 2 - space, 0),
          dy = Math.max(Math.abs(p.y - node.y) - size.height / 2 - space, 0);
      dx /= node.shape.width / 2;
      dy /= node.shape.height / 2;
      if (/^(circle|ellipse)$/.test(node.options.shape)) return Math.hypot(dx, dy) < 1;
      return dx < 1 && dy < 1;
    }
    function isOnNode(edge, p) {
      return net.body.nodeIndices.some(function(id) { return covers(edge, p, net.body.nodes[id], 0); });
    }
    // The value of a loop is at its outer end. One with an interval, a large font or a small loop moves further
    // out, where neither the variable nor the arrowheads hide it
    function drawLoopValue(edge, drawLabel, values) {
      var angle = edge.options.selfReference.angle, pointOnCircle = edge._pointOnCircle;
      edge._pointOnCircle = function() {
        var p = pointOnCircle.apply(edge, arguments);
        for (var i = 0; i < 100 && covers(edge, p, edge.from, 18); i++) {
          p = {x: p.x + 2 * Math.cos(angle), y: p.y - 2 * Math.sin(angle)};
        }
        return p;
      };
      try {
        drawLabel.apply(edge, values);
      } finally {
        delete edge._pointOnCircle;
      }
    }

    // Position of the value: 0 = start of the visible line, 1 = end. The default is the middle, or
    // the column `label_at` of the edges (.mi_edges())
    function labelAt(edge) {
      var edit = edits[edge.lavDiagKey];
      return edit && edit.label !== undefined ? edit.label : edge.lavDiagLabelAt;
    }
    function prepare(ctx) {
      Object.values(net.body.edges).forEach(function(edge) {
        describe(edge);
        useVia(edge);
        ends.refresh(edge, ctx);
      });
    }
    // What is known about an edge from its data, and its value at another place
    function describe(edge) {
      if (edge.lavDiagKey) return;
      var item = data.edges.get(edge.id), drawLabel = edge.drawLabel, drawArrows = edge.drawArrows,
          waiting = null;
      if (!item) return;
      edge.lavDiagKey = keyOf(item);
      edge.lavDiagLabelAt = item.label_at || 0.5;
      // Not the short arrows of residuals and intercepts
      edge.lavDiagMovable = !isLoop(edge) && item.op !== 'residual' && item.op !== '~1';
      edge.lavDiagSideEnd = item.side_end === true;
      edge.drawLabel = function() {
        if (isLoop(edge)) {
          if (edge.labelModule.lineCount > 1 || edge.options.font.size > 14 ||
              edge.options.selfReference.size < 28) {
            return drawLoopValue(edge, drawLabel, arguments);
          }
          return drawLabel.apply(edge, arguments);
        }
        var place = pointAt(visibleOf(edge), labelAt(edge));
        if (isOnNode(edge, place)) drawValue(arguments, place); else waiting = arguments;
      };
      edge.drawArrows = function() {
        drawArrows.apply(edge, arguments);
        if (waiting) drawValue(waiting, pointAt(visibleOf(edge), labelAt(edge)));
        waiting = null;
      };
      function drawValue(values, place) {
        var type = edge.edgeType, getPoint = type.getPoint;
        type.getPoint = function(t, via) { return t === 0.5 ? place : getPoint.call(type, t, via); };
        try {
          drawLabel.apply(edge, values);
        } finally {
          delete type.getPoint;
        }
      }
    }
    net.on('beforeDrawing', prepare);
    // The update with the edits above has drawn the diagram and fitted the view already, but to the
    // curves of vis.js. Only strong ones, and those with moved ends, differ so much from them that they
    // would be cut off
    if (start.edits && (start.edits.some(function(given) {
      return given.from_angle !== undefined || given.to_angle !== undefined;
    }) || Object.values(net.body.edges).some(function(edge) {
      return net.lavDiagIsStrong(edge.options.smooth);
    }))) {
      prepare();
      setTimeout(function() { net.fit(); }, 0);
    }

    // Points on the line as it is drawn, and the position closest to a point
    function pointsOf(edge, steps) {
      var out = [];
      steps = steps || 40;
      for (var i = 0; i <= steps; i++) out.push(edge.edgeType.getPoint(i / steps));
      return out;
    }
    // Is a point hidden by one of the variables of the edge? Some lines start at their centers.
    function isCovered(edge, p, margin) {
      var box = {left: p.x - margin, right: p.x + margin, top: p.y - margin, bottom: p.y + margin};
      return edge.from.isOverlappingWith(box) || edge.to.isOverlappingWith(box);
    }
    // Closest point of a list of points joined by lines: `t` from point `index` to the next one
    function closestTo(points, point) {
      var best = {index: 0, t: 0}, distance = Infinity;
      for (var i = 1; i < points.length; i++) {
        var a = points[i - 1], dx = points[i].x - a.x, dy = points[i].y - a.y,
            t = clamp(((point.x - a.x) * dx + (point.y - a.y) * dy) / (dx * dx + dy * dy || 1), 0, 1),
            d = Math.hypot(a.x + t * dx - point.x, a.y + t * dy - point.y);
        if (d < distance) {
          distance = d;
          best = {index: i - 1, t: t};
        }
      }
      return best;
    }
    // Position in getPoint() that is closest to a point
    function closestAt(edge, point) {
      var points = pointsOf(edge), best = closestTo(points, point);
      return (best.index + best.t) / (points.length - 1);
    }

    // Position relative to the straight line between two points: `along` from 0 to 1, and the
    // distance `side`, positive on the side of 'curvedCW'; `size` is the length of the line
    function relativeTo(a, b, point) {
      var dx = b.x - a.x, dy = b.y - a.y, size = Math.hypot(dx, dy) || 1;
      return {along: ((point.x - a.x) * dx + (point.y - a.y) * dy) / (size * size),
              side: ((point.x - a.x) * dy - (point.y - a.y) * dx) / size, size: size};
    }
    function relative(edge, point) { return relativeTo(edge.edgeType.from, edge.edgeType.to, point); }
    // Control point with which the line goes through a point at the position t
    function viaFor(edge, t, point) {
      var a = edge.edgeType.getPoint(0), b = edge.edgeType.getPoint(1), u = 1 - t;
      return {x: (point.x - u * u * a.x - t * t * b.x) / (2 * t * u),
              y: (point.y - u * u * a.y - t * t * b.y) / (2 * t * u)};
    }
    // Curvature for this height of the control point
    function bendFor(height) {
      if (Math.abs(height) > 1) return round(height);
      var low = -1, high = 1;
      for (var i = 0; i < 20; i++) {
        var bend = (low + high) / 2;
        if (heightOf(bend) < height) low = bend; else high = bend;
      }
      return round((low + high) / 2);
    }

    // Where the line touches a node
    function endAt(edge, side) {
      var points = visibleOf(edge).points;
      return ends.at(edge, side) || points[side === 'from' ? 0 : points.length - 1];
    }
    // Handles of the selected edge: at its ends, and one for the curvature
    function handlesOf(edge) {
      if (!edge || isLoop(edge)) return [];
      var out = !edge.lavDiagMovable ? [] : ['from', 'to'].map(function(side) {
        var p = endAt(edge, side);
        return {part: side, x: p.x, y: p.y, radius: 6 / net.getScale()};
      });
      return out.concat(Object.assign(handleOf(edge, out), {part: 'line'}));
    }
    function handleAt(edge, point) {
      var found = null, distance = Infinity;
      handlesOf(edge).forEach(function(handle) {
        var d = Math.hypot(handle.x - point.x, handle.y - point.y), limit = 1.5 * handle.radius,
            node = isEnd(handle.part) && edge[handle.part];
        // Most of a small node still moves the node
        if (node && isInside(node, point)) {
          limit = Math.min(limit, node.shape.width / 3, node.shape.height / 3);
        }
        if (d > limit || d >= distance) return;
        distance = d;
        found = handle.part;
      });
      return found;
    }
    // Handle for the curvature: on the line, where it is clear of the value and of the handles at the
    // ends (`others`), otherwise beside the value
    function handleOf(edge, others) {
      var radius = 6 / net.getScale(), shown = edge.labelModule.visible(),
          box = shown && edge.labelModule.getSize(), type = edge.edgeType,
          a = type.getPoint(0), b = type.getPoint(1), found;
      [0.5, 0.4, 0.6, 0.3, 0.7, 0.2, 0.8].some(function(t) {
        var p = type.getPoint(t);
        if (isCovered(edge, p, 2 * radius)) return false;
        if (others.some(function(other) { return Math.hypot(other.x - p.x, other.y - p.y) < 3 * radius; })) {
          return false;
        }
        if (box && Math.hypot(Math.max(box.left - p.x, 0, p.x - box.left - box.width),
                              Math.max(box.top - p.y, 0, p.y - box.top - box.height)) < radius + 2) {
          return false;
        }
        found = {x: p.x, y: p.y, radius: radius};
        return true;
      });
      if (found) return found;
      var m = pointAt(visibleOf(edge), labelAt(edge)), dx = b.x - a.x, dy = b.y - a.y,
          size = Math.hypot(dx, dy) || 1,
          sign = relative(edge, m).side < 0 ? -1 : 1, nx = sign * dy / size, ny = -sign * dx / size,
          out = radius + 4;
      if (box) out += Math.abs(nx) * box.width / 2 + Math.abs(ny) * box.height / 2;
      return {x: m.x + nx * out, y: m.y + ny * out, radius: radius};
    }

    // What is under the pointer: {edge, part}
    function pick(point) {
      var edge = edgeOf(selected), part = handleAt(edge, point), found;
      if (part) return {edge: edge, part: part};
      var node = net.lavDiagNodeAt(point), scale = net.getScale();
      // Arrowheads end so close to the border that the pointer is easily inside
      if (node) return endOf(node, point, Math.min(4 / scale, node.shape.width / 6, node.shape.height / 6));
      found = net.lavDiagEdgeAt(point, 7 / scale);
      if (found && found.part === 'line') found.part = endNear(found.edge, point, 9 / scale) || 'line';
      // The lines end behind their arrowheads, so the tip can be too far from all of them
      if (!found) net.body.nodeIndices.some(function(id) {
        node = net.body.nodes[id];
        found = isInside(node, point, -9 / scale) ? endOf(node, point, 9 / scale) : null;
        return found;
      });
      return found;
    }
    function endOf(node, point, near) {
      var found = null;
      node.edges.some(function(edge) {
        var part = endNear(edge, point, near);
        if (part) found = {edge: edge, part: part};
        return part;
      });
      return found;
    }
    // The end of an edge that is at a point, unless another line ends there too, or the line is so short
    // that not enough of it would be left for its curvature
    function endNear(edge, point, near) {
      var scale = net.getScale();
      function isShown(edge) { return edge.connected && !edge.options.hidden && !isLoop(edge); }
      if (!edge.lavDiagMovable || !isShown(edge) || visibleOf(edge).total < 40 / scale) return null;
      return ['from', 'to'].find(function(side) {
        var p = endAt(edge, side), node = edge[side];
        function distance(q) { return Math.hypot(p.x - q.x, p.y - q.y); }
        return distance(point) < near && !node.edges.some(function(other) {
          return other !== edge && isShown(other) &&
            distance(endAt(other, other.from === node ? 'from' : 'to')) < 9 / scale;
        });
      });
    }

    // Highlighting
    net.on('afterDrawing', function(ctx) {
      // Not in the SVG
      if (net.lavDiagSaving) return;
      var scale = net.getScale(), active = drag || hover;
      [selected, active && active.key].forEach(function(key, i, keys) {
        var edge = edgeOf(key);
        if (!edge || i === 1 && key === keys[0]) return;
        ctx.save();
        ctx.setLineDash([]);
        ctx.strokeStyle = 'rgba(43, 124, 233, 0.35)';
        ctx.lineWidth = edge.options.width + 6 / scale;
        ctx.beginPath();
        if (isLoop(edge)) {
          var circle = edge.edgeType._getCircleData();
          ctx.arc(circle[0], circle[1], circle[2], 0, 2 * Math.PI);
        } else {
          // Not over the value and the variables, at whose center some edges start
          var box = edge.labelModule.visible() && edge.labelModule.getSize(), gap = true;
          pointsOf(edge, 100).forEach(function(p) {
            if (box && p.x > box.left && p.x < box.left + box.width && p.y > box.top &&
                p.y < box.top + box.height || isCovered(edge, p, 0)) {
              gap = true;
              return;
            }
            if (gap) ctx.moveTo(p.x, p.y); else ctx.lineTo(p.x, p.y);
            gap = false;
          });
        }
        ctx.stroke();
        ctx.restore();
      });
      ctx.save();
      ctx.setLineDash([]);
      ctx.strokeStyle = '#2B7CE9';
      ctx.lineWidth = 1.5 / scale;
      var edge = active && active.part === 'label' && edgeOf(active.key);
      if (edge && edge.labelModule.visible()) {
        var box = edge.labelModule.getSize(), out = 2 / scale;
        ctx.strokeRect(box.left - out, box.top - out, box.width + 2 * out, box.height + 2 * out);
      }
      // An end that is under the pointer or dragged is filled, also without a selection
      var handles = handlesOf(edgeOf(selected)), moved = active && isEnd(active.part) && edgeOf(active.key);
      if (moved) {
        handles = handles.filter(function(handle) {
          return active.key !== selected || handle.part !== active.part;
        }).concat(Object.assign({radius: 6 / scale, fill: '#2B7CE9'}, endAt(moved, active.part)));
      }
      handles.forEach(function(handle) {
        ctx.fillStyle = handle.fill || '#FFFFFF';
        ctx.beginPath();
        ctx.arc(handle.x, handle.y, handle.radius, 0, 2 * Math.PI);
        ctx.fill();
        ctx.stroke();
      });
      ctx.restore();
    });
    function setHover(target) {
      var next = target ? {key: target.edge.lavDiagKey, part: target.part} : null, cursor = '';
      if (target) {
        var a = target.edge.edgeType.from, b = target.edge.edgeType.to,
            dx = Math.abs(b.x - a.x), dy = Math.abs(b.y - a.y);
        cursor = target.part !== 'line' || isLoop(target.edge) ? 'grab' :
          dx > dy ? 'ns-resize' : 'ew-resize';
      }
      canvas.style.cursor = cursor;
      if (JSON.stringify(next) === JSON.stringify(hover)) return;
      hover = next;
      redraw();
    }

    // Dragging
    function pointOf(event, back) {
      return net.canvas.DOMtoCanvas(handler.getPointer(back ?
        {x: event.center.x - event.deltaX, y: event.center.y - event.deltaY} : event.center));
    }
    function loopAngle(edge, point) {
      return Math.atan2(edge.from.y - point.y, point.x - edge.from.x);
    }
    function grab(target, point) {
      var edge = target.edge;
      drag = {key: edge.lavDiagKey, part: target.part};
      if (isLoop(edge)) {
        drag.offset = edge.options.selfReference.angle - loopAngle(edge, point);
      } else if (target.part === 'label') {
        drag.offset = labelAt(edge) - shareAt(visibleOf(edge), point);
      } else if (isEnd(target.part)) {
        var tip = endAt(edge, target.part);
        drag.dx = tip.x - point.x;
        drag.dy = tip.y - point.y;
        drag.form = formFrom(edge, target.part, tip);
      } else {
        // The grabbed point of the line follows the pointer; near the ends, it could hardly move
        var edit = edits[edge.lavDiagKey], p;
        drag.at = clamp(closestAt(edge, point), 0.25, 0.75);
        p = edge.edgeType.getPoint(drag.at);
        drag.dx = p.x - point.x;
        drag.dy = p.y - point.y;
        // Other lines than these curves start symmetric
        drag.skew = (edit && edit.skew || 0) - relative(edge, viaFor(edge, drag.at, p)).along;
      }
    }
    // Curvature and skew with which a curve stays as it is when one of its ends gets a fixed place. Until then
    // it runs from the center of the node, and `tip` is on it. Its part from there has another control point.
    // A symmetric curve stays symmetric, although it then moves a little.
    // Curves of vis.js that change their side with the direction (`diagonalCross`) become usual ones
    function formFrom(edge, side, tip) {
      var type = edge.edgeType, smooth = type.options.smooth, isFixed = ends.at(edge, side) !== null,
          isUsual = /^curvedC?CW$/.test(smooth.type);
      if (!smooth.enabled || isFixed && isUsual) return {};
      var a = type.from, b = type.to, via = type._getViaCoordinates(), points = [], steps = 200, t = 0, from, form;
      function between(p, q, share) { return {x: p.x + share * (q.x - p.x), y: p.y + share * (q.y - p.y)}; }
      if (!isFixed) {
        for (var i = 0; i <= steps; i++) {
          points.push(between(between(a, via, i / steps), between(via, b, i / steps), i / steps));
        }
        t = closestTo(points, tip);
        t = (t.index + t.t) / steps;
        via = side === 'from' ? between(via, b, t) : between(a, via, t);
        if (side === 'from') a = tip; else b = tip;
      }
      form = relativeTo(a, b, via);
      return {smooth: smoothOf(bendFor(form.side / form.size)),
              skew: isUsual && !net.lavDiagSmooth(edge).skew ? 0 : round(form.along - 0.5)};
    }
    function move(point) {
      var edge = edgeOf(drag.key), near = 5 / net.getScale();
      if (!edge) return;
      if (isLoop(edge)) {
        var step = Math.round((loopAngle(edge, point) + drag.offset) * 36 / Math.PI),
            angles = start.angles[edge.from.options.shape === 'circle' ? 'circle' : 'box'];
        change(edge, {angle: angles[(step % 72 + 72) % 72]});
      } else if (drag.part === 'label') {
        var line = visibleOf(edge), at = clamp(shareAt(line, point) + drag.offset, 0.05, 0.95),
            p = pointAt(line, at), m = pointAt(line, 0.5);
        change(edge, {label: Math.hypot(p.x - m.x, p.y - m.y) < near ? 0.5 : round(at)});
      } else if (isEnd(drag.part)) {
        var edit = Object.assign({}, drag.form);
        edit[drag.part + '_angle'] =
          ends.angleAt(edge[drag.part], {x: point.x + drag.dx, y: point.y + drag.dy}, 1.2 * near);
        drag.form = {};
        change(edge, edit);
      } else {
        // Across the line: its curvature. Along the line: its skew, with a stop at the symmetric curve.
        var via = relative(edge, viaFor(edge, drag.at, {x: point.x + drag.dx, y: point.y + drag.dy})),
            size = via.size, share = 2 * drag.at * (1 - drag.at), skew = via.along + drag.skew,
            bend = Math.abs(via.side) * share < near ? 0 : bendFor(via.side / size);
        if (bend === 0 || Math.abs(skew) * size * share < 2 * near) skew = 0;
        change(edge, {smooth: smoothOf(bend), skew: round(skew)});
      }
    }

    function replace(name, listener) {
      var original = listeners[name];
      listeners[name] = function(event) { listener(event, original); };
    }
    replace('onDragStart', function(event, original) {
      var point = pointOf(event, true), target = event.srcEvent.shiftKey ? null : pick(point);
      if (target && event.pointerType === 'touch' && target.edge.lavDiagKey !== selected) target = null;
      if (!target) {
        setHover(null);
        return original(event);
      }
      net.body.emitter.emit('hidePopup');
      grab(target, point);
      canvas.style.cursor = 'grabbing';
      move(pointOf(event));
    });
    // A handle at an end covers a part of its node, which such a click does not mean
    ['onTap', 'onHold'].forEach(function(name) {
      replace(name, function(event, original) {
        var point = pointOf(event), target = pick(point);
        if (!target || !isEnd(target.part) || !net.lavDiagNodeAt(point)) original(event);
      });
    });
    replace('onDrag', function(event, original) {
      if (drag) move(pointOf(event)); else original(event);
    });
    replace('onDragEnd', function(event, original) {
      if (!drag) return original(event);
      drag = null;
      setHover(event.pointerType === 'touch' ? null : pick(pointOf(event)));
      redraw();
    });
    replace('onMouseMove', function(event, original) {
      if (drag) return;
      original(event);
      if (event.buttons) return;
      var point = net.canvas.DOMtoCanvas(handler.getPointer({x: event.clientX, y: event.clientY})),
          target = pick(point);
      // The tooltip of a node would cover the lines around the end that is about to be dragged
      if (target && isEnd(target.part) && net.lavDiagNodeAt(point)) {
        clearInterval(handler.popupTimer);
        net.body.emitter.emit('hidePopup');
      }
      setHover(target);
    });
    canvas.addEventListener('mouseleave', function() { if (!drag) setHover(null); });

    net.on('click', function(event) {
      var target = pick(event.pointer.canvas), key = target ? target.edge.lavDiagKey : null;
      if (key === selected) return;
      selected = key;
      redraw();
    });
    net.on('doubleClick', function(event) {
      var target = pick(event.pointer.canvas);
      if (target) restore(target.edge);
    });
  }")
}
