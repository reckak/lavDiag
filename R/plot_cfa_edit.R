# Editing the edges of plot_cfa() with the mouse: curvature, position of the value, side of loops.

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
#' - Dragging a loop, or its value, moves it around the variable.
#' - A double click restores the edge.
#'
#' What a drag does is decided where it starts. Nodes come first; everywhere else vis.js moves the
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
  "function(el, x, start) {
    var net = document.getElementById('graph' + el.id).chart, canvas = net.canvas.frame.canvas,
        listeners = net.body.eventListeners, handler = net.interactionHandler,
        data = net.body.data, edits = {}, hover = null, selected = null, drag = null;
    net.lavDiagEdits = edits;

    function redraw() { net.body.emitter.emit('_requestRedraw'); }
    function clamp(value, low, high) { return Math.min(high, Math.max(low, value)); }
    function round(value) { return Math.round(value * 1000) / 1000; }
    function isLoop(edge) { return edge.from === edge.to; }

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
          } else if (net.lavDiagIsStrong(net.lavDiagSmooth(edge))) {
            correctArrow(edge, position, out);
          }
        }
        type.lavDiagTips[position] = out.point;
        return out;
      };
      if (!original) return;
      type._getViaCoordinates = function() {
        var smooth = type.options.smooth;
        if (smooth.type !== 'curvedCW' && smooth.type !== 'curvedCCW') return original.call(type);
        return net.lavDiagVia(edge.from, edge.to, net.lavDiagSmooth(edge));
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
      edits[JSON.stringify([given.from, given.op, given.to].concat(given.layer || []))] = edit;
    });
    if (start.edits) data.edges.update(data.edges.get().map(net.lavDiagEdited));

    function change(edge, edit) {
      edits[edge.lavDiagKey] = Object.assign({}, edits[edge.lavDiagKey], edit);
      if (edit.label === undefined) {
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
    function isInside(node, p) {
      var dx = p.x - node.x, dy = p.y - node.y;
      return Math.hypot(dx, dy) < node.distanceToBorder(undefined, Math.atan2(dy, dx));
    }
    function visibleOf(edge) {
      var type = edge.edgeType, tips = type.lavDiagTips || {}, steps = 20, points = [], lengths = [0];
      function borderAt(node, end) {
        var hidden = end, shown = 0.5;
        if (!isInside(node, type.getPoint(end))) return end;
        if (net.lavDiagIsStrong(net.lavDiagSmooth(edge))) {
          shown = leave(type, end, 1 - end, function(p) { return isInside(node, p); });
          return shown === null ? end : shown;
        }
        for (var i = 0; i < 20; i++) {
          var t = (hidden + shown) / 2;
          if (isInside(node, type.getPoint(t))) hidden = t; else shown = t;
        }
        return shown;
      }
      var first = borderAt(edge.from, 0), last = borderAt(edge.to, 1);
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
    function prepare() {
      Object.values(net.body.edges).forEach(function(edge) {
        useVia(edge);
        if (edge.lavDiagKey) return;
        var item = data.edges.get(edge.id), drawLabel = edge.drawLabel, drawArrows = edge.drawArrows,
            waiting = null;
        if (!item) return;
        edge.lavDiagKey = keyOf(item);
        edge.lavDiagLabelAt = item.label_at || 0.5;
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
      });
    }
    net.on('beforeDrawing', prepare);
    // The update with the edits above has drawn the diagram and fitted the view already, but to the
    // curves of vis.js. Only strong ones differ so much from them that they would be cut off
    if (start.edits && Object.values(net.body.edges).some(function(edge) {
      return net.lavDiagIsStrong(edge.options.smooth);
    })) {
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

    // Position relative to the straight line between the variables: `along` from 0 to 1, and the
    // distance `side`, positive on the side of 'curvedCW'
    function relative(edge, point) {
      var a = edge.from, dx = edge.to.x - a.x, dy = edge.to.y - a.y, size = Math.hypot(dx, dy) || 1;
      return {along: ((point.x - a.x) * dx + (point.y - a.y) * dy) / (size * size),
              side: ((point.x - a.x) * dy - (point.y - a.y) * dx) / size};
    }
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

    // Handle of the selected edge: on the line, where it is clear of the value, otherwise beside
    // the value
    function handleOf(edge) {
      if (!edge || isLoop(edge)) return;
      var radius = 6 / net.getScale(), shown = edge.labelModule.visible(),
          box = shown && edge.labelModule.getSize(), type = edge.edgeType,
          a = type.getPoint(0), b = type.getPoint(1), found;
      [0.5, 0.4, 0.6, 0.3, 0.7, 0.2, 0.8].some(function(t) {
        var p = type.getPoint(t);
        if (isCovered(edge, p, 2 * radius)) return false;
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
      var edge = edgeOf(selected), handle = handleOf(edge);
      if (handle && Math.hypot(handle.x - point.x, handle.y - point.y) <= 1.5 * handle.radius) {
        return {edge: edge, part: 'line'};
      }
      if (net.lavDiagNodeAt(point)) return null;
      return net.lavDiagEdgeAt(point, 7 / net.getScale());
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
      var handle = handleOf(edgeOf(selected));
      if (handle) {
        ctx.fillStyle = '#FFFFFF';
        ctx.beginPath();
        ctx.arc(handle.x, handle.y, handle.radius, 0, 2 * Math.PI);
        ctx.fill();
        ctx.stroke();
      }
      ctx.restore();
    });
    function setHover(target) {
      var next = target ? {key: target.edge.lavDiagKey, part: target.part} : null, cursor = '';
      if (target) {
        var dx = Math.abs(target.edge.to.x - target.edge.from.x),
            dy = Math.abs(target.edge.to.y - target.edge.from.y);
        cursor = target.part === 'label' || isLoop(target.edge) ? 'grab' :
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
      } else {
        // Across the line: its curvature. Along the line: its skew, with a stop at the symmetric curve.
        var via = relative(edge, viaFor(edge, drag.at, {x: point.x + drag.dx, y: point.y + drag.dy})),
            size = Math.hypot(edge.to.x - edge.from.x, edge.to.y - edge.from.y) || 1,
            share = 2 * drag.at * (1 - drag.at), skew = via.along + drag.skew,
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
      setHover(pick(net.canvas.DOMtoCanvas(handler.getPointer({x: event.clientX, y: event.clientY}))));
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
  }"
}
