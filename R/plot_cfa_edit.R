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
#' - Dragging the value of an edge moves it along the edge, with stops at 0.1, 0.25, 0.5, 0.75 and 0.9 of the visible
#'   line.
#' - Dragging the line across its direction changes its curvature, and along its direction its skew,
#'   i.e. to which end the curve leans. A click selects an edge, which then has a handle
#'   for the same purpose, because the value can cover most of a short line.
#' - Dragging the start or the end of a line between two variables moves it along the border of its node
#'   (`.js_line_ends()`). A selected edge has a handle at both ends. They lie on the border, so they come before the
#'   node. The end of any other edge can be dragged from outside the node, or from very close to its border, and only
#'   if no second line ends there.
#' - Dragging a loop, or its value, moves it around the variable.
#' - A double click restores the edge, also its color, width and value (`.js_override()`).
#'
#' While the grid is shown (`net.lavDiagGrid`, see `.js_edit_nodes()`), what is dragged snaps to it (`bendToGrid()`,
#' `shareOnGrid()`, `angleAt()` of `.js_line_ends()`); the stops without a grid come first. Loops keep their steps.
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
#' Values that overlap move apart (`.js_value_places()`), but not while something is dragged: `placeValues()`
#' runs before a drawing if the data have changed or a drag has ended. A clicked node hides the values of other lines
#' only for a while, so it moves nothing.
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
#' A value can be turned around its middle (`turnAt()`), by an angle or along its line. `net.lavDiagValueLook()` gives its
#' style, background and angle: the global ones in `net.lavDiagValues` and the changes by hand. Everything that asks where
#' a value is uses `net.lavDiagBoxes` (`.js_value_boxes()`).
#'
#' `net.lavDiagEdits` keeps the edits by variables and operator, not by the id of the edge, because
#' the tabs of the groups replace the edges. The lines of the modification indices (`.js_mi()`) have
#' keys of their own, because a fixed parameter can have a line of the model and one of its index.
#' `net.lavDiagEdited()` applies the edits of its form to the data of an edge; `net.lavDiagLine()` of
#' `.js_override()` also those of its color, width and value. It needs `net.lavDiagEdgeAt()` and
#' `net.lavDiagNodeAt()` of `.js_edge_tooltips()`.
#'
#' The third argument in JavaScript has `angles`, the result of `.loop_angles()` or null without
#' loops, `edits`, those of a list given as `layout` (`.edits_data()`) or null, and `values`, the result of
#' `.check_value_look()`. The edits are applied like those with the mouse, so a double click restores the default.
#' @noRd
#' @keywords internal
.js_edit_edges <- function() {
  paste0("function(el, x, start) {
    var net = document.getElementById('graph' + el.id).chart, canvas = net.canvas.frame.canvas,
        listeners = net.body.eventListeners, handler = net.interactionHandler,
        data = net.body.data, edits = {}, hover = null, selected = null, drag = null,
        ends = (", .js_line_ends(), ")(net, edits),
        findPlaces = (", .js_value_places(), ")(net, {
          lineOf: visibleOf, pointAt: pointAt, middleOf: loopValueAt, hiddenByNodes: hiddenByNodes,
          startOf: labelAt, turnAt: turnAt,
          isPlaced: isPlaced
        }), isStale = true, late = [], lastEdge = null, boxes = net.lavDiagBoxes,
        styleText = ", .js_label_text(), ";
    net.lavDiagEdits = edits;
    net.lavDiagValues = start.values;
    // Look of the value of a line: the global one and what was changed by hand
    net.lavDiagValueLook = function(key) {
      var edit = edits[key] || {}, out = {};
      Object.keys(net.lavDiagValues).forEach(function(name) {
        out[name] = edit[name] === undefined ? net.lavDiagValues[name] : edit[name];
      });
      return out;
    };
    // Until .js_override() knows them
    net.lavDiagTextAt = function() { return undefined; };
    net.lavDiagIsAnnotation = function() { return false; };
    net.lavDiagGridStep = start.grid.step;
    // How many of these units are between two dark lines
    net.lavDiagGridMajor = start.grid.major;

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
    net.lavDiagKey = keyOf;
    // Name of the parameter in lavaan syntax. Lines of `~` and `<~` start at the variable on its right side
    net.lavDiagName = function(key) {
      var ends = JSON.parse(key), from = ends[0], op = ends[1], to = ends[2];
      return op === '~1' ? to + ' ~1' : op === 'residual' ? to + ' ~~ ' + to :
        op === '~' || op === '<~' ? to + ' ' + op + ' ' + from : from + ' ' + op + ' ' + to;
    };
    function edgeOf(key) {
      return key && net.body.edgeIndices.map(function(id) { return net.body.edges[id]; })
        .find(function(edge) { return edge.lavDiagKey === key && edge.connected; });
    }

    net.lavDiagEdited = function(item) {
      var edit = edits[keyOf(item)] || {}, out = Object.assign({}, item, item.lavDiagOriginal),
          size = item.from === item.to && net.lavDiagLoopSize ? net.lavDiagLoopSize(item.from) : null;
      if (!edits[keyOf(item)] && size === null) return out;
      out.lavDiagOriginal = item.lavDiagOriginal ||
        Object.assign({smooth: item.smooth}, item.selfReference && {selfReference: item.selfReference});
      if (edit.smooth) out.smooth = edit.smooth;
      if (edit.skew !== undefined && typeof out.smooth === 'object') {
        out.smooth = Object.assign({}, out.smooth, {skew: edit.skew});
      }
      if (size !== null) out.selfReference = Object.assign({}, out.selfReference, {size: size});
      if (edit.angle !== undefined) {
        out.selfReference = Object.assign({}, out.selfReference, {angle: edit.angle});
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
      var a = net.body.nodes[item.from], b = net.body.nodes[item.to], smooth = item.smooth || {},
          line = {key: keyOf(item), op: item.op, sideEnd: item.side_end, smooth: smooth.enabled ? smooth : {}};
      return {from: ends.point(line, 'from', a, b) || a, to: ends.point(line, 'to', b, a) || b};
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
      // Where the arrowheads end, for visibleOf(), and how long they are
      type.lavDiagTips = {};
      type.lavDiagHeads = {};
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
        type.lavDiagHeads[position] = out.length;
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
        base = leave(curveOf(type), end, 1 - end, function(q) {
          return Math.hypot(q.x - p.x, q.y - p.y) < arrow.length;
        });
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
    // getPoint() of an edge for many points of the same curve: vis.js computes the control point only once
    function curveOf(type) {
      var via = type.getViaNode();
      return {getPoint: function(t) { return type.getPoint(t, via); }};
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
      var edit = Object.assign({}, given);
      ['from', 'op', 'to', 'layer', 'curvature'].forEach(function(name) { delete edit[name]; });
      if (given.curvature !== undefined) edit.smooth = smoothOf(given.curvature);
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
      delete edits[edge.lavDiagKey];
      // Also its color, width and value
      net.lavDiagRestyle(edge.lavDiagKey, null);
      useVia(edge);
      isStale = true;
      redraw();
    }

    // The visible line as a list of points, from the border of one variable to that of the other.
    // getPoint() starts at the center of a variable or at the base of an arrowhead.
    function isInside(node, p, depth) {
      var dx = p.x - node.x, dy = p.y - node.y;
      return Math.hypot(dx, dy) < node.distanceToBorder(undefined, Math.atan2(dy, dx)) - (depth || 0);
    }
    function visibleOf(edge) {
      var type = curveOf(edge.edgeType), tips = edge.edgeType.lavDiagTips || {}, steps = 20, points = [], lengths = [0];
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

    // Angle of the value of an edge at a share of its visible line, in degrees. A loop has no line to follow
    function turnAt(edge, line, share) {
      var angle = net.lavDiagValueLook(edge.lavDiagKey).value_angle, a, b;
      if (angle !== 'along') return angle;
      if (isLoop(edge)) return 0;
      a = pointAt(line, clamp(share - 0.025, 0, 1));
      b = pointAt(line, clamp(share + 0.025, 0, 1));
      return boxes.along(b.x - a.x, b.y - a.y);
    }

    // Would the value of an edge with its middle at a point be closer to a node than `space`?
    function covers(edge, p, node, space, angle) {
      var size = edge.labelModule.getSize(), isRound = /^(circle|ellipse)$/.test(node.options.shape);
      if (angle) {
        // In a frame where the node is a circle or a square
        var corners = boxes.corners(p, size.width / 2 + space, size.height / 2 + space, angle).map(function(q) {
          return {x: (q.x - node.x) / (node.shape.width / 2), y: (q.y - node.y) / (node.shape.height / 2)};
        });
        return isRound ? boxes.reach(corners) < 1 : boxes.common(corners, boxes.corners({x: 0, y: 0}, 1, 1, 0)) > 0;
      }
      var dx = Math.max(Math.abs(p.x - node.x) - size.width / 2 - space, 0),
          dy = Math.max(Math.abs(p.y - node.y) - size.height / 2 - space, 0);
      dx /= node.shape.width / 2;
      dy /= node.shape.height / 2;
      return isRound ? Math.hypot(dx, dy) < 1 : dx < 1 && dy < 1;
    }
    // Without annotations, which can lie on everything
    function shownNodes() { return net.body.nodeIndices.filter(function(id) { return !net.lavDiagIsAnnotation(id); }); }
    function isOnNode(edge, p, angle) {
      return shownNodes().some(function(id) { return covers(edge, p, net.body.nodes[id], 0, angle); });
    }
    // Area of the text that is behind nodes, if the middle of the value is at a point: the share of 10 x 10 points
    // of its rectangle that are inside a node. Shapes other than circles and ellipses count as boxes
    function hiddenByNodes(edge, p, angle) {
      var size = edge.labelModule.getSize(), sum = 0;
      shownNodes().forEach(function(id) {
        var node = net.body.nodes[id];
        if (!covers(edge, p, node, 0, angle)) return;
        var parts = 10, inside = 0;
        for (var i = 0; i < parts; i++) for (var j = 0; j < parts; j++) {
          var q = boxes.turn({x: p.x + ((i + 0.5) / parts - 0.5) * size.width,
                              y: p.y + ((j + 0.5) / parts - 0.5) * size.height}, p, angle),
              x = (q.x - node.x) / (node.shape.width / 2), y = (q.y - node.y) / (node.shape.height / 2);
          if (/^(circle|ellipse)$/.test(node.options.shape)) x = Math.hypot(x, y);
          if (Math.max(Math.abs(x), Math.abs(y)) < 1) inside++;
        }
        // Also if none of the points is inside
        sum += Math.max(inside, 0.5) / parts / parts * size.width * size.height;
      });
      return sum;
    }
    // The value of a loop is at its outer end. One that is turned or has an interval, more decimal places than usual, a
    // large font, a small loop or a long text that was edited by hand moves further out, where neither the variable nor the arrowheads hide it
    function loopValueAt(edge) {
      var circle = edge.edgeType._getCircleData(), angle = edge.options.selfReference.angle, turn = turnAt(edge),
          p = {x: circle[0] + circle[2] * Math.cos(angle), y: circle[1] - circle[2] * Math.sin(angle)};
      if (net.lavDiagValues.is_long || edge.labelModule.lineCount > 1 || edge.options.font.size > 14 ||
           edge.options.selfReference.size < 28 || turn ||
          net.lavDiagTextAt(edge.lavDiagKey) !== undefined && edge.labelModule.getSize().width > 50) {
        for (var i = 0; i < 100 && covers(edge, p, edge.from, 18, turn); i++) {
          p = {x: p.x + 2 * Math.cos(angle), y: p.y - 2 * Math.sin(angle)};
        }
      }
      return p;
    }
    function drawLoopValue(edge, drawLabel, values) {
      edge._pointOnCircle = function() { return loopValueAt(edge); };
      try {
        drawTurned(edge, turnAt(edge), loopValueAt(edge), drawLabel, values);
      } finally {
        delete edge._pointOnCircle;
      }
    }
    // vis.js draws the value as usual, but on a canvas that is turned around its middle
    function drawTurned(edge, angle, place, drawLabel, values) {
      var ctx = values[0];
      edge.lavDiagTurn = angle;
      if (!angle) return drawLabel.apply(edge, values);
      ctx.save();
      ctx.translate(place.x, place.y);
      ctx.rotate(-angle * Math.PI / 180);
      ctx.translate(-place.x, -place.y);
      drawLabel.apply(edge, values);
      ctx.restore();
    }

    // Position of the value: 0 = start of the visible line, 1 = end. The default is the middle, or
    // the column `label_at` of the edges (.mi_edges()), or another place if the value would cover others there
    function isPlaced(edge) { return (edits[edge.lavDiagKey] || {}).label !== undefined; }
    function labelAt(edge) {
      var edit = edits[edge.lavDiagKey];
      return edit && edit.label !== undefined ? edit.label :
        edge.lavDiagShare === undefined ? edge.lavDiagLabelAt : edge.lavDiagShare;
    }
    function prepare(ctx) {
      late = [];
      lastEdge = net.body.edgeIndices.map(function(id) { return net.body.edges[id]; })
        .filter(function(edge) { return edge.connected; }).pop();
      Object.values(net.body.edges).forEach(function(edge) {
        describe(edge);
        useVia(edge);
        ends.refresh(edge, ctx);
      });
      if (ctx && isStale && !drag && !handler.drag.dragging) placeValues(ctx);
    }
    function placeValues(ctx) {
      if (data.edges.get({filter: function(item) { return item.isHardToRead === true; }}).length) return;
      isStale = false;
      var view = net.body.view, scale = view.scale, nodes = Object.values(net.body.nodes),
          edges = net.body.edgeIndices.map(function(id) { return net.body.edges[id]; })
            .filter(function(edge) { return edge.connected; });
      // The same places as from the R code of the layout, which has whole numbers
      nodes.forEach(function(node) {
        node.x = Math.round(node.x);
        node.y = Math.round(node.y);
        node.distanceToBorder(ctx, 0);
      });
      function refresh() { edges.forEach(function(edge) { ends.refresh(edge, ctx, true); }); }
      // Wide borders and thin lines depend on the zoom
      view.scale = 1;
      refresh();
      findPlaces(edges.filter(function(edge) {
        edge.lavDiagShare = undefined;
        if (!edge.options.label) return false;
        edge.labelModule.getTextSize(ctx, edge.selected, edge.hover);
        return true;
      }), edges.filter(function(edge) { return !edge.options.hidden && !isLoop(edge); }));
      view.scale = scale;
      refresh();
    }
    data.edges.on('*', function() { isStale = true; });
    data.nodes.on('*', function() { isStale = true; });
    net.on('dragEnd', function() { isStale = true; });
    net.body.emitter.on('lavDiagMoved', function() { isStale = true; });
    // What is known about an edge from its data, and its value at another place
    function describe(edge) {
      if (edge.lavDiagKey) return;
      var item = data.edges.get(edge.id), drawLabel = edge.drawLabel, drawArrows = edge.drawArrows,
          waiting = null;
      if (!item) return;
      edge.lavDiagKey = keyOf(item);
      styleText(edge.labelModule, function(text) {
        var look = net.lavDiagValueLook(edge.lavDiagKey);
        // A text that replaces the value can have Markdown (.js_edited_values())
        return {style: look.font_style, background: look.background,
                lines: text && net.lavDiagTextAt(edge.lavDiagKey) === text ? net.lavDiagParse(text) : null};
      });
      edge.lavDiagLabelAt = item.label_at || 0.5;
      // Not the short arrows of residuals and intercepts
      edge.lavDiagMovable = !isLoop(edge) && item.op !== 'residual' && item.op !== '~1';
      edge.lavDiagSideEnd = item.side_end;
      edge.lavDiagOp = item.op;
      edge.drawLabel = function() {
        if (isLoop(edge)) return drawLoopValue(edge, drawLabel, arguments);
        if (!edge.options.label) return drawLabel.apply(edge, arguments);
        var line = visibleOf(edge), place = pointAt(line, labelAt(edge)), angle = turnAt(edge, line, labelAt(edge));
        // Behind a node that it touches, so that it hides no name. One that the user has put beside a node stays readable
        if (isOnNode(edge, place, angle) && (!isPlaced(edge) || shownNodes().some(function(id) {
          return isInside(net.body.nodes[id], place);
        }))) {
          drawValue(arguments, place, angle);
        } else {
          waiting = arguments;
        }
      };
      edge.drawArrows = function() {
        drawArrows.apply(edge, arguments);
        if (waiting && edge.lavDiagShare === undefined && !isPlaced(edge)) drawWaiting();
        if (waiting) late.push(drawWaiting);
        // Values that have moved or were placed by the user are above the arrowheads of all lines, which would hide
        // their digits
        if (edge === lastEdge) late.splice(0).forEach(function(draw) { draw(); });
      };
      function drawWaiting() {
        var line = visibleOf(edge);
        drawValue(waiting, pointAt(line, labelAt(edge)), turnAt(edge, line, labelAt(edge)));
        waiting = null;
      }
      function drawValue(values, place, angle) {
        var type = edge.edgeType, getPoint = type.getPoint;
        type.getPoint = function(t, via) { return t === 0.5 ? place : getPoint.call(type, t, via); };
        try {
          drawTurned(edge, angle, place, drawLabel, values);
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
          box = shown && boxes.of(edge), type = edge.edgeType,
          a = type.getPoint(0), b = type.getPoint(1), found;
      [0.5, 0.4, 0.6, 0.3, 0.7, 0.2, 0.8].some(function(t) {
        var p = type.getPoint(t);
        if (isCovered(edge, p, 2 * radius)) return false;
        if (others.some(function(other) { return Math.hypot(other.x - p.x, other.y - p.y) < 3 * radius; })) {
          return false;
        }
        if (box && boxes.distance(box, p) < radius + 2) return false;
        found = {x: p.x, y: p.y, radius: radius};
        return true;
      });
      if (found) return found;
      var m = pointAt(visibleOf(edge), labelAt(edge)), dx = b.x - a.x, dy = b.y - a.y,
          size = Math.hypot(dx, dy) || 1,
          sign = relative(edge, m).side < 0 ? -1 : 1, nx = sign * dy / size, ny = -sign * dx / size,
          out = radius + 4;
      if (box) {
        // Half the size of the value in this direction
        var n = boxes.turn({x: nx, y: ny}, {x: 0, y: 0}, -box.angle);
        out += Math.abs(n.x) * box.width / 2 + Math.abs(n.y) * box.height / 2;
      }
      return {x: m.x + nx * out, y: m.y + ny * out, radius: radius};
    }

    // Is a point on the value of an edge and closer to its middle than to the handle at an end? A value can be so
    // close to the end that the handle would leave nothing of it to drag
    function isOnValue(edge, side, point) {
      if (!edge.labelModule.visible() || isInside(edge[side], point)) return false;
      var box = boxes.of(edge), end = endAt(edge, side), p = boxes.into(box, point),
          dx = Math.abs(p.x - box.left - box.width / 2), dy = Math.abs(p.y - box.top - box.height / 2);
      return dx < box.width / 2 && dy < box.height / 2 &&
        Math.hypot(dx, dy) < Math.hypot(point.x - end.x, point.y - end.y);
    }
    // What is under the pointer: {edge, part}
    function pick(point) {
      var edge = edgeOf(selected), part = handleAt(edge, point), found;
      if (part) return {edge: edge, part: isEnd(part) && isOnValue(edge, part, point) ? 'label' : part};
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

    // The selected line, and what the panel of .js_override() should not cover: handles, value, and the line itself
    net.lavDiagSelectedLine = function() { return selected; };
    net.lavDiagDropLine = function() { selected = null; };
    net.lavDiagLineAt = function(key) {
      var edge = edgeOf(key), handles = handlesOf(edge), value, circle;
      if (!edge) return null;
      value = edge.labelModule.visible() ? boxes.of(edge) : null;
      circle = isLoop(edge) && edge.edgeType._getCircleData();
      return {
        at: isLoop(edge) ? loopValueAt(edge) : handles[handles.length - 1], handles: handles,
        value: value && boxes.around(boxes.corners(value, value.width / 2, value.height / 2, value.angle)),
        points: circle ? [0, 1, 2, 3, 4, 5, 6, 7].map(function(i) {
          return {x: circle[0] + circle[2] * Math.cos(i * Math.PI / 4), y: circle[1] + circle[2] * Math.sin(i * Math.PI / 4)};
        }) : visibleOf(edge).points
      };
    };

    // For .js_arrows()
    net.lavDiagCurves = {smoothOf: smoothOf, bendFor: bendFor, relativeTo: relativeTo, closestTo: closestTo, leave: leave,
                         pointOf: pointOf};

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
          var box = edge.labelModule.visible() && boxes.of(edge), gap = true;
          pointsOf(edge, 100).forEach(function(p) {
            var q = box && boxes.into(box, p);
            if (box && q.x > box.left && q.x < box.left + box.width && q.y > box.top &&
                q.y < box.top + box.height || isCovered(edge, p, 0)) {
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
        var box = boxes.of(edge), out = 2 / scale;
        ctx.save();
        ctx.translate(box.x, box.y);
        ctx.rotate(-box.angle * Math.PI / 180);
        ctx.strokeRect(box.left - box.x - out, box.top - box.y - out, box.width + 2 * out, box.height + 2 * out);
        ctx.restore();
      }
      // An end that is under the pointer or dragged is filled, also without a selection
      var handles = handlesOf(edgeOf(selected)), moved = active && isEnd(active.part) && edgeOf(active.key);
      if (moved) {
        handles = handles.filter(function(handle) {
          return active.key !== selected || handle.part !== active.part;
        }).concat(Object.assign({radius: 6 / scale, fill: '#2B7CE9'}, endAt(moved, active.part)));
      }
      // The point of a dragged line that is on the grid
      if (drag && drag.mark) handles.push({x: drag.mark.x, y: drag.mark.y, radius: 4 / scale, fill: '#2B7CE9'});
      handles.forEach(function(handle) {
        ctx.fillStyle = handle.fill || '#FFFFFF';
        ctx.beginPath();
        ctx.arc(handle.x, handle.y, handle.radius, 0, 2 * Math.PI);
        ctx.fill();
        ctx.stroke();
      });
      ctx.restore();
    });
    // `node` is what would be moved instead of a line
    function setHover(target, node) {
      var next = target ? {key: target.edge.lavDiagKey, part: target.part} : null, cursor = node ? 'grab' : '';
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
    function toGrid(value) { return Math.round(value / net.lavDiagGridStep) * net.lavDiagGridStep; }
    // Moves a line that was just bent to the grid. The middle of a symmetric curve gets to the next line across its
    // direction, so that arcs can have the same height. The dragged point `p` of any other curve gets to the next
    // point of the grid. The visible curve starts at the arrowheads, whose places depend on the curve, so this takes
    // some steps
    function bendToGrid(edge, p) {
      var type = edge.edgeType, a = type.from, b = type.to, smooth = net.lavDiagSmooth(edge), isLeaning = !!smooth.skew,
          t = isLeaning ? drag.at : 0.5, axis = Math.abs(b.x - a.x) >= Math.abs(b.y - a.y) ? 'y' : 'x', goal, form,
          sign = smooth.type === 'curvedCCW' ? -1 : 1;
      for (var i = 0; i < 5; i++) {
        ends.refresh(edge, undefined, true);
        type = edge.edgeType;
        a = type.from;
        b = type.to;
        var q = type.getPoint(t), via = net.lavDiagVia(a, b, net.lavDiagSmooth(edge)), share = 2 * t * (1 - t);
        if (!goal) goal = isLeaning ? {x: toGrid(p.x), y: toGrid(p.y)} : {x: toGrid(q.x), y: toGrid(q.y)};
        if (Math.abs(goal[axis] - q[axis]) < 0.1 && (!isLeaning || Math.hypot(goal.x - q.x, goal.y - q.y) < 0.1)) break;
        if (isLeaning) {
          form = relativeTo(a, b, {x: via.x + (goal.x - q.x) / share, y: via.y + (goal.y - q.y) / share});
        } else {
          form = relativeTo(a, b, via);
          // How far the middle moves in the direction of the axis if the height grows by 1
          var part = (axis === 'y' ? a.x - b.x : b.y - a.y) / form.size;
          form.side += (goal[axis] - q[axis]) / share / part;
          // Not a line of the grid at or behind the sides of the boxes where the arc ends
          while (ends.followsBend(edge) && form.side * sign * share < 5) {
            goal[axis] += Math.sign(sign * part) * net.lavDiagGridStep;
            form.side += sign * net.lavDiagGridStep / share / Math.abs(part);
          }
        }
        change(edge, {smooth: smoothOf(bendFor(form.side / form.size)), skew: isLeaning ? round(form.along - 0.5) : 0});
      }
      // The middle of the others is seen without a mark, which would cover the value
      if (isLeaning) drag.mark = goal;
    }
    // The place of a value that is closest to `share`, where its line crosses the grid
    function shareOnGrid(line, share) {
      var best = share, distance = Infinity;
      for (var i = 1; i < line.points.length; i++) ['x', 'y'].forEach(function(axis) {
        var a = line.points[i - 1][axis], b = line.points[i][axis], step = net.lavDiagGridStep;
        // Not along a line of the grid
        if (a === b) return;
        for (var k = Math.ceil(Math.min(a, b) / step); k * step <= Math.max(a, b); k++) {
          var at = (line.lengths[i - 1] + (k * step - a) / (b - a) * (line.lengths[i] - line.lengths[i - 1])) /
                (line.total || 1), d = Math.abs(at - share);
          if (at < 0.05 || at > 0.95 || d >= distance) continue;
          distance = d;
          best = at;
        }
      });
      return best;
    }
    function move(point) {
      var edge = edgeOf(drag.key), near = 5 / net.getScale(), hasGrid = net.lavDiagGrid;
      if (!edge) return;
      if (isLoop(edge)) {
        var step = Math.round((loopAngle(edge, point) + drag.offset) * 36 / Math.PI),
            angles = start.angles[edge.from.options.shape === 'circle' ? 'circle' : 'box'];
        change(edge, {angle: angles[(step % 72 + 72) % 72]});
      } else if (drag.part === 'label') {
        // Half of the way between two stops is always free, also on short lines
        var line = visibleOf(edge), at = clamp(shareAt(line, point) + drag.offset, 0.05, 0.95),
            gap = at < 0.25 || at > 0.75 ? 0.15 : 0.25,
            stop = [0.1, 0.25, 0.5, 0.75, 0.9].find(function(share) {
              return Math.abs(at - share) * line.total < Math.min(near, gap * line.total / 4);
            });
        change(edge, {label: stop || round(hasGrid ? shareOnGrid(line, at) : at)});
      } else if (isEnd(drag.part)) {
        var edit = Object.assign({}, drag.form);
        edit[drag.part + '_angle'] =
          ends.angleAt(edge[drag.part], {x: point.x + drag.dx, y: point.y + drag.dy}, 1.2 * near,
                       hasGrid && net.lavDiagGridStep);
        drag.form = {};
        change(edge, edit);
      } else {
        // Across the line: its curvature. Along the line: its skew, with a stop at the symmetric curve.
        var goal = {x: point.x + drag.dx, y: point.y + drag.dy}, share = 2 * drag.at * (1 - drag.at), bend, skew;
        function follow() {
          var via = relative(edge, viaFor(edge, drag.at, goal));
          skew = via.along + drag.skew;
          bend = Math.abs(via.side) * share < near ? 0 : bendFor(via.side / via.size);
          if (bend === 0 || Math.abs(skew) * via.size * share < 2 * near) skew = 0;
        }
        // An arc that ends at the sides of boxes changes its ends with the direction in which it is bent. In
        // each direction, it is measured between the ends that it has there. Between the two, it is straight
        if (ends.followsBend(edge)) {
          var now = net.lavDiagSmooth(edge), last = now.type === 'curvedCCW' ? -1 : 1,
              isFound = [last, -last].some(function(sign) {
                if (sign !== last || !now.roundness) change(edge, {smooth: smoothOf(sign * 0.1), skew: 0});
                // The arrowheads, between which the line is drawn, move with it
                for (var i = 0; i < 3; i++) {
                  ends.refresh(edge, undefined, true);
                  follow();
                  if (bend * sign <= 0) return false;
                  change(edge, {smooth: smoothOf(bend), skew: round(skew)});
                }
                return true;
              });
          if (!isFound) bend = skew = 0;
        } else {
          follow();
        }
        change(edge, {smooth: smoothOf(bend), skew: round(skew)});
        drag.mark = null;
        if (hasGrid && bend !== 0) bendToGrid(edge, goal);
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
        original(event);
        if (handler.drag.dragging && handler.drag.nodeId !== undefined) canvas.style.cursor = 'grabbing';
        return;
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
      var point = pointOf(event), wasLine = !!drag;
      if (wasLine) {
        drag = null;
        isStale = true;
      } else {
        original(event);
      }
      if (event.pointerType === 'touch') setHover(null); else setHover(pick(point), net.lavDiagNodeAt(point));
      if (wasLine) redraw();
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
      setHover(target, net.lavDiagNodeAt(point));
    });
    canvas.addEventListener('mouseleave', function() { if (!drag && !handler.drag.dragging) setHover(null); });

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
