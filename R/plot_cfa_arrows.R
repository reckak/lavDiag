# Arrows of plot_cfa() that the user adds with the button *Add arrow* or with `layout$arrows`. What they have in common with
# text boxes is in plot_cfa_annotations.R.

# Columns of `layout$arrows` besides the places of both ends. Those that `layout$edges` has too mean the same
.arrow_columns <- c("curvature", "color", "width", "opacity", "line_type", "heads")

#' Check `layout$arrows`
#'
#' @param d The element, or `NULL`.
#' @return Tibble with `from_x`, `from_y`, `to_x`, `to_y` and the columns of `.arrow_columns`, `NA` for the usual look.
#' @noRd
#' @keywords internal
.check_layout_arrows <- function(d) {
  out   <- .check_annotations(d, "arrows", character(), c("from_x", "from_y", "to_x", "to_y"), .arrow_columns)
  # The browser rounds places to whole numbers
  empty <- round(out$from_x) == round(out$to_x) & round(out$from_y) == round(out$to_y)
  if (any(empty)) {
    rlang::abort(paste0("Arrows in `layout$arrows` must not start and end at the same place: ",
                        toString(paste("row", which(empty))), "."))
  }
  out
}

#' JavaScript for the arrows
#'
#' A function of the network, the annotations of `.js_annotations()`, `topAt()` of them, and whether they can be changed. It returns
#' the functions of this kind.
#'
#' - **Place.** The node is at the start of the arrow, and `dx` and `dy` are the way to its end, so a moved node moves the whole
#'   arrow, and on the grid its start snaps. `curvature` is measured as for lines (`net.lavDiagVia()`).
#' - **Handles** of the only selected arrow, at both ends and for the curvature, look and work like those of `.js_edit_edges()`,
#'   whose functions are in `net.lavDiagCurves`. The handle for the curvature is in the middle of the arrow, or beside it if
#'   the arrow is so short that nothing would be left to move it. The ends of other arrows can be dragged too, unless these are short.
#'   The listeners are wrapped after those of `.js_edit_nodes()` and come first.
#' - **Mouse.** An arrow is hit up to 7 pixels beside it, but hardly more than its width where a node of the model is, which would
#'   otherwise be difficult to reach.
#' - **Head.** Form and size are those of vis.js for a line of this width, but at most 0.8 of the distance between the ends.
#'   The line ends in the notch of the head.
#' @noRd
#' @keywords internal
.js_arrows <- function() {
  "function(net, store, topAt, canChange) {
    var curves = net.lavDiagCurves, canvas = net.canvas.frame.canvas, listeners = net.body.eventListeners, drag = null, hover = null;
    function lookOf(id) {
      return Object.assign({color: '#343434', width: 3, opacity: 1, line_type: 'solid', heads: 'end'}, store[id].look);
    }
    function lineOf(id) {
      var node = net.body.nodes[id], item = store[id], a = {x: node.x, y: node.y}, b = {x: a.x + item.dx, y: a.y + item.dy},
          via = net.lavDiagVia(a, b, curves.smoothOf(item.curvature));
      return {from: a, to: b, via: via, size: Math.hypot(item.dx, item.dy), getPoint: function(t) { return between(a, via, b, t, t); }};
    }
    // Point of the curve at s = t; otherwise the control point of its part from s to t
    function between(a, via, b, s, t) {
      var u = (1 - s) * (1 - t), v = s * (1 - t) + t * (1 - s), w = s * t;
      return {x: u * a.x + v * via.x + w * b.x, y: u * a.y + v * via.y + w * b.y};
    }
    function pointsOf(id) {
      var line = lineOf(id), out = [];
      for (var i = 0; i <= 24; i++) out.push(line.getPoint(i / 24));
      return out;
    }
    function headSize(line, look) {
      return Math.min(15 + 3 * look.width, 0.8 * line.size / (look.heads === 'both' ? 2 : 1));
    }
    function trace(ctx, id, first, last) {
      var line = lineOf(id), a = line.getPoint(first), b = line.getPoint(last), via = between(line.from, line.via, line.to, first, last);
      ctx.beginPath();
      ctx.moveTo(a.x, a.y);
      if (store[id].curvature) ctx.quadraticCurveTo(via.x, via.y, b.x, b.y); else ctx.lineTo(b.x, b.y);
    }
    function draw(ctx, id) {
      var look = lookOf(id), line = lineOf(id), size = headSize(line, look), ends = [0, 1], heads = [],
          width = Math.max(look.width, 0.3 / net.body.view.scale);
      ['start', 'end'].forEach(function(name, i) {
        if (look.heads !== name && look.heads !== 'both') return;
        var tip = line.getPoint(i), base;
        function at(distance) {
          return curves.leave(line, i, 1 - i, function(p) { return Math.hypot(p.x - tip.x, p.y - tip.y) < distance; });
        }
        base = line.getPoint(at(0.9 * size));
        // Dots are round and would reach into the head
        ends[i] = at(Math.min(0.9 * size + (look.line_type === 'dotted' ? width / 2 : 0), (look.heads === 'both' ? 0.5 : 0.95) * line.size));
        heads.push({tip: tip, x: (tip.x - base.x) / 0.9, y: (tip.y - base.y) / 0.9});
      });
      ctx.globalAlpha = look.opacity;
      ctx.strokeStyle = ctx.fillStyle = look.color;
      ctx.lineWidth = width;
      if (look.line_type === 'dashed') ctx.setLineDash([2 * width + 2, 2 * width + 1]);
      if (look.line_type === 'dotted') {
        ctx.lineCap = 'round';
        ctx.setLineDash([0, 2 * width + 1]);
      }
      trace(ctx, id, ends[0], ends[1]);
      ctx.stroke();
      heads.forEach(function(head) {
        ctx.beginPath();
        [[0, 0], [-1, 0.3], [-0.9, 0], [-1, -0.3]].forEach(function(p, i) {
          var x = head.tip.x + p[0] * head.x - p[1] * head.y, y = head.tip.y + p[0] * head.y + p[1] * head.x;
          if (i) ctx.lineTo(x, y); else ctx.moveTo(x, y);
        });
        ctx.closePath();
        ctx.fill();
      });
    }
    function outline(ctx, id) {
      ctx.save();
      ctx.strokeStyle = 'rgba(43, 124, 233, 0.35)';
      ctx.lineWidth = lookOf(id).width + 6 / net.getScale();
      trace(ctx, id, 0, 1);
      ctx.stroke();
      ctx.restore();
    }
    function sync(id) {
      var points = pointsOf(id), look = lookOf(id), out = Math.max(look.width / 2, look.heads === 'none' ? 0 : 0.3 * headSize(lineOf(id), look)),
          x = points.map(function(p) { return p.x; }), y = points.map(function(p) { return p.y; }), shape = net.body.nodes[id].shape,
          box = {left: Math.min.apply(null, x) - out, right: Math.max.apply(null, x) + out,
                 top: Math.min.apply(null, y) - out, bottom: Math.max.apply(null, y) + out};
      shape.boundingBox = box;
      shape.left = box.left;
      shape.top = box.top;
      shape.width = box.right - box.left;
      shape.height = box.bottom - box.top;
    }

    function isHit(id, point) {
      var points = pointsOf(id), near = curves.closestTo(points, point), a = points[near.index], b = points[near.index + 1],
          scale = net.getScale(), width = lookOf(id).width / 2,
          box = {left: point.x, right: point.x, top: point.y, bottom: point.y},
          isOnModel = net.body.nodeIndices.some(function(other) {
            return !net.lavDiagIsAnnotation(other) && net.body.nodes[other].isOverlappingWith(box);
          });
      return Math.hypot(a.x + near.t * (b.x - a.x) - point.x, a.y + near.t * (b.y - a.y) - point.y) <
        (isOnModel ? width + 2 / scale : Math.max(7 / scale, width + 3 / scale));
    }
    // The only selected one
    function active() {
      var ids = net.getSelectedNodes();
      return net.lavDiagIsMarked() && ids.length === 1 && store[ids[0]] && store[ids[0]].kind === 'arrow' ? ids[0] : null;
    }
    function gripsOf(id) {
      var line = lineOf(id), middle = line.getPoint(0.5), scale = net.getScale(), out = 14 / scale * (store[id].curvature < 0 ? -1 : 1);
      if (line.size * scale < 60) {
        middle.x += out * (line.to.y - line.from.y) / line.size;
        middle.y -= out * (line.to.x - line.from.x) / line.size;
      }
      return [Object.assign({part: 'from'}, line.from), Object.assign({part: 'to'}, line.to), Object.assign({part: 'line'}, middle)];
    }
    // The handle at a point
    function gripOf(id, point, parts) {
      var line = lineOf(id), along = curves.relativeTo(line.from, line.to, point).along, distance = 9 / net.getScale(), found = null;
      gripsOf(id).forEach(function(grip) {
        var d = Math.hypot(grip.x - point.x, grip.y - point.y);
        // The middle of a short arrow moves it
        if (parts.indexOf(grip.part) < 0 || d > distance || grip.part !== 'line' && along > 0.25 && along < 0.75) return;
        distance = d;
        found = {id: id, part: grip.part};
      });
      return found;
    }
    function gripAt(point) {
      var id = active();
      return id && gripOf(id, point, ['from', 'to', 'line']);
    }
    function pick(point, isTouch) {
      var found = gripAt(point), id = !found && !isTouch && topAt(point);
      return found || (id && store[id].kind === 'arrow' && lineOf(id).size * net.getScale() >= 40 ?
        gripOf(id, point, ['from', 'to']) : null);
    }
    function drawGrips(ctx) {
      var id = active(), now = drag || hover, scale = net.getScale(), grips = id ? gripsOf(id) : [];
      if (now && !store[now.id]) now = null;
      if (now && now.id !== id) grips = gripsOf(now.id).filter(function(grip) { return grip.part === now.part; });
      ctx.save();
      ctx.setLineDash([]);
      ctx.strokeStyle = '#2B7CE9';
      ctx.lineWidth = 1.5 / scale;
      grips.forEach(function(grip) {
        ctx.fillStyle = now && grip.part === now.part && grip.part !== 'line' ? '#2B7CE9' : '#FFFFFF';
        ctx.beginPath();
        ctx.arc(grip.x, grip.y, 6 / scale, 0, 2 * Math.PI);
        ctx.fill();
        ctx.stroke();
      });
      ctx.restore();
    }

    function redraw() { net.body.emitter.emit('_requestRedraw'); }
    function setHover(next) {
      if (JSON.stringify(next) === JSON.stringify(hover)) return;
      hover = next;
      redraw();
    }
    function move(point) {
      var item = store[drag.id], node = net.body.nodes[drag.id], line = lineOf(drag.id), near = 5 / net.getScale(),
          step = net.lavDiagGrid ? net.lavDiagGridStep : 1, p = {x: point.x + drag.dx, y: point.y + drag.dy};
      function snap(value) { return Math.round(value / step) * step; }
      if (drag.part === 'line') {
        // The middle of the curve goes half as far as its control point
        var middle = {x: (line.from.x + line.to.x) / 2, y: (line.from.y + line.to.y) / 2},
            axis = Math.abs(item.dx) >= Math.abs(item.dy) ? 'y' : 'x',
            part = (axis === 'y' ? -item.dx : item.dy) / line.size, side = curves.relativeTo(line.from, line.to, p).side;
        if (Math.abs(side) < near) side = 0;
        // As for symmetric lines: to the next line of the grid across the direction of the arrow
        if (side && net.lavDiagGrid) side = (snap(middle[axis] + part * side) - middle[axis]) / part;
        item.curvature = Math.abs(side) < near ? 0 : curves.bendFor(2 * side / line.size);
      } else {
        var other = drag.part === 'from' ? line.to : line.from;
        p = {x: snap(p.x), y: snap(p.y)};
        // An arrow has a direction
        if (Math.hypot(p.x - other.x, p.y - other.y) < 5) return;
        if (drag.part === 'from') {
          node.x = p.x;
          node.y = p.y;
        }
        item.dx = drag.part === 'from' ? other.x - p.x : p.x - other.x;
        item.dy = drag.part === 'from' ? other.y - p.y : p.y - other.y;
      }
      sync(drag.id);
      redraw();
    }
    function replace(name, listener) {
      var original = listeners[name];
      listeners[name] = function(event) { listener(event, original); };
    }
    if (canChange) {
      replace('onDragStart', function(event, original) {
        var point = curves.pointOf(event, true), found = event.srcEvent.shiftKey ? null : pick(point, event.pointerType === 'touch'),
            node, item;
        if (!found) {
          setHover(null);
          return original(event);
        }
        net.body.emitter.emit('hidePopup');
        // Whole numbers, as in the R code
        node = net.body.nodes[found.id];
        item = store[found.id];
        item.dx = Math.round(node.x + item.dx) - Math.round(node.x);
        item.dy = Math.round(node.y + item.dy) - Math.round(node.y);
        node.x = Math.round(node.x);
        node.y = Math.round(node.y);
        gripsOf(found.id).forEach(function(grip) {
          if (grip.part === found.part) drag = Object.assign({dx: grip.x - point.x, dy: grip.y - point.y}, found);
        });
        if (drag.part === 'line') {
          // The handle can be beside the arrow
          var middle = lineOf(drag.id).getPoint(0.5);
          drag.dx = middle.x - point.x;
          drag.dy = middle.y - point.y;
        }
        canvas.style.cursor = 'grabbing';
        move(curves.pointOf(event));
      });
      replace('onDrag', function(event, original) {
        if (drag) move(curves.pointOf(event)); else original(event);
      });
      replace('onDragEnd', function(event, original) {
        if (!drag) return original(event);
        drag = null;
        canvas.style.cursor = 'grab';
        setHover(event.pointerType === 'touch' ? null : pick(curves.pointOf(event)));
        redraw();
      });
      replace('onMouseMove', function(event, original) {
        if (drag) return;
        original(event);
        if (!event.buttons) setHover(pick(curves.pointOf({center: {x: event.clientX, y: event.clientY}})));
      });
      canvas.addEventListener('mouseleave', function() { if (!drag) setHover(null); });
    }

    return {
      columns: ['color', 'width', 'opacity', 'line_type', 'heads'],
      make: function(given) {
        return {x: given.from_x, y: given.from_y,
                content: {dx: given.to_x - given.from_x, dy: given.to_y - given.from_y, curvature: given.curvature || 0}};
      },
      // Horizontal, about 100 units long, with both ends on the grid
      first: function(at, step) {
        var x = Math.round((at.x - 50) / step) * step;
        return {x: x, y: at.y, from_x: x, from_y: at.y, to_x: x + Math.max(1, Math.round(100 / step)) * step, to_y: at.y};
      },
      row: function(id) {
        var line = lineOf(id);
        return {from_x: Math.round(line.from.x), from_y: Math.round(line.from.y), to_x: Math.round(line.to.x), to_y: Math.round(line.to.y),
                curvature: store[id].curvature || undefined};
      },
      lookOf: lookOf, sync: sync, draw: draw, outline: outline, isHit: isHit, gripAt: gripAt, drawGrips: drawGrips, pointsOf: pointsOf,
      distanceToBorder: function() { return 0; }
    };
  }"
}
