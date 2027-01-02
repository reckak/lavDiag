# Arrows of plot_cfa() that the user adds with the button *Add arrow* or with `layout$arrows`. What they have in common with
# text boxes is in plot_cfa_annotations.R.

# Columns of `layout$arrows` besides the places of both ends. Those that `layout$edges` has too mean the same
.arrow_columns <- c("curvature", "color", "width", "opacity", "line_type", "heads")

#' Check `layout$arrows`
#'
#' @param d The element, or `NULL`.
#' @param n_texts Number of text boxes in `layout$texts`.
#' @return Tibble with `from_x`, `from_y`, `to_x`, `to_y`, `from_text` and the columns of `.arrow_columns`, `NA` for the usual look.
#'   An arrow that is linked with a text box has only `from_text`, the others only `from_x` and `from_y`.
#' @noRd
#' @keywords internal
.check_layout_arrows <- function(d, n_texts) {
  start <- c("from_x", "from_y")
  # Without a link, every arrow needs both
  if (is.data.frame(d) && "from_text" %in% names(d)) d[setdiff(start, names(d))] <- rep(NA_real_, nrow(d))
  has_link <- is.data.frame(d) && "from_text" %in% names(d)
  out <- .check_annotations(d, "arrows", character(), c(if (!has_link) start, "to_x", "to_y"),
                            c(if (has_link) start, "from_text", .arrow_columns))
  out <- out[c(start, "to_x", "to_y", "from_text", .arrow_columns)]
  linked  <- !is.na(out$from_text)
  stop_at <- function(wrong, text) {
    if (any(wrong)) {
      rlang::abort(paste0(text, " in `layout$arrows`: ", toString(paste("row", which(wrong))), "."))
    }
  }
  stop_at(linked & out$from_text > n_texts,
          "The column from_text must contain the number of a row of `layout$texts`; there is no such row for")
  stop_at(linked & (!is.na(out$from_x) | !is.na(out$from_y)), "Use either from_text or from_x and from_y, not both,")
  stop_at(!linked & (is.na(out$from_x) | is.na(out$from_y)), "The columns from_x and from_y are needed without from_text")
  # The browser rounds places to whole numbers
  empty <- !linked & round(out$from_x) == round(out$to_x) & round(out$from_y) == round(out$to_y)
  if (any(empty)) {
    rlang::abort(paste0("Arrows in `layout$arrows` must not start and end at the same place: ",
                        toString(paste("row", which(empty))), "."))
  }
  out
}

#' JavaScript for the arrows
#'
#' A function of the network, the annotations of `.js_annotations()`, `topAt()` of them, whether they can be changed, the functions of
#' `.js_text_boxes()` and `ids()`. It returns the functions of this kind.
#'
#' - **Place.** The node is at the start of the arrow, and `dx` and `dy` are the way to its end, so a moved node moves the whole
#'   arrow, and on the grid its start snaps. `curvature` is measured as for lines (`net.lavDiagVia()`).
#' - **Link.** An arrow with a `link`, the id of a text box, starts at this box. Its node is at its tip, so that the arrow
#'   and its box can be dragged alone or together without moving twice. The line runs from the center of the box, where its curvature is
#'   measured too, but it is drawn only from the last place where it leaves the box (`lineOf()`). Everything is computed from the
#'   present place and size of the box, so nothing has to be updated. If the start of an arrow is dragged onto a box, it
#'   gets a link, and it loses it more than 10 pixels away from it. The curvature of a free arrow is that of the part that was seen.
#'   While a box is selected, the tips of its arrows have handles.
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
  "function(net, store, topAt, canChange, boxes, ids) {
    var data = net.body.data, curves = net.lavDiagCurves, canvas = net.canvas.frame.canvas, listeners = net.body.eventListeners, drag = null, hover = null;
    function lookOf(id) {
      return Object.assign({color: '#343434', width: 3, opacity: 1, line_type: 'solid', heads: 'end'}, store[id].look);
    }
    function lineOf(id) {
      var node = net.body.nodes[id], item = store[id], box = item.link && net.body.nodes[item.link], tip = {x: node.x, y: node.y}, out;
      if (!box) return curveOf(tip, {x: tip.x + item.dx, y: tip.y + item.dy}, null, item.curvature);
      out = curveOf({x: box.x, y: box.y}, tip, null, item.curvature);
      return cut(out, curves.leave(out, 1, 0, function(p) { return !boxes.contains(item.link, p, 0); }));
    }
    function curveOf(a, b, via, curvature) {
      via = via || net.lavDiagVia(a, b, curves.smoothOf(curvature));
      return {from: a, to: b, via: via, size: Math.hypot(b.x - a.x, b.y - a.y), first: 0,
              getPoint: function(t) { return between(a, via, b, t, t); }};
    }
    // The part of a line behind the position `first`. `whole` is the line that the curvature belongs to
    function cut(line, first) {
      return Object.assign(curveOf(line.getPoint(first), line.to, between(line.from, line.via, line.to, first, 1)),
                           {first: first, whole: line});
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
      // The box lies on the whole arrow
      if (line.size < 1) return;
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
    // The only selected one, or the text box
    function active(kind) {
      var ids = net.getSelectedNodes();
      return net.lavDiagIsMarked() && ids.length === 1 && store[ids[0]] && store[ids[0]].kind === kind ? ids[0] : null;
    }
    function arrowsOf(box) { return box ? ids('arrow').filter(function(id) { return store[id].link === box; }) : []; }
    function gripsOf(id) {
      var line = lineOf(id), middle = line.getPoint(0.5), scale = net.getScale(), out = 14 / scale * (store[id].curvature < 0 ? -1 : 1);
      if (line.size < 1) return [Object.assign({part: 'to'}, line.to)];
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
      var id = active('arrow'), found = id && gripOf(id, point, ['from', 'to', 'line']);
      arrowsOf(active('text')).forEach(function(id) { found = gripOf(id, point, ['to']) || found; });
      return found;
    }
    function pick(point, isTouch) {
      var found = gripAt(point), id = !found && !isTouch && topAt(point);
      return found || (id && store[id].kind === 'arrow' && lineOf(id).size * net.getScale() >= 40 ?
        gripOf(id, point, ['from', 'to']) : null);
    }
    function drawGrips(ctx) {
      var id = active('arrow'), now = drag || hover, scale = net.getScale(), grips = [], link;
      function add(id, part) {
        gripsOf(id).forEach(function(grip) { if (!part || grip.part === part) grips.push(Object.assign(grip, {id: id})); });
      }
      if (now && !store[now.id]) now = null;
      if (id) add(id);
      arrowsOf(active('text')).forEach(function(id) { add(id, 'to'); });
      if (now && !grips.some(function(grip) { return grip.id === now.id && grip.part === now.part; })) {
        if (now.id !== id) add(now.id, now.part);
      }
      ctx.save();
      ctx.setLineDash([]);
      ctx.strokeStyle = '#2B7CE9';
      // The box at which the dragged start is linked
      link = drag && drag.part === 'from' && store[drag.id].link;
      if (link) {
        var node = net.body.nodes[link], w = node.shape.width / 2 + 4 / scale, h = node.shape.height / 2 + 4 / scale;
        ctx.lineWidth = 3 / scale;
        ctx.beginPath();
        if (node.options.shape === 'box') ctx.rect(node.x - w, node.y - h, 2 * w, 2 * h);
        else ctx.ellipse(node.x, node.y, w, h, 0, 0, 2 * Math.PI);
        ctx.stroke();
      }
      ctx.lineWidth = 1.5 / scale;
      grips.forEach(function(grip) {
        ctx.fillStyle = now && grip.id === now.id && grip.part === now.part && grip.part !== 'line' ? '#2B7CE9' : '#FFFFFF';
        ctx.beginPath();
        ctx.arc(grip.x, grip.y, 6 / scale, 0, 2 * Math.PI);
        ctx.fill();
        ctx.stroke();
      });
      ctx.restore();
    }

    // Another arrow for a text box: toward the next variable, or beside the arrows that the box has
    function next(box, others) {
      var at = net.body.nodes[box], step = net.lavDiagGrid ? net.lavDiagGridStep : 1, goal = null, best = Infinity, found = null, tips;
      net.body.nodeIndices.forEach(function(id) {
        var node = net.body.nodes[id], angle = Math.atan2(node.y - at.y, node.x - at.x), size = Math.hypot(node.x - at.x, node.y - at.y);
        // What the box covers needs no arrow
        size -= boxes.distanceToBorder(box, angle) + Math.min(node.shape.width, node.shape.height) / 2;
        if (store[id] || data.nodes.get(id).attached_to || size < 30 || size >= best) return;
        best = size;
        goal = angle;
      });
      if (goal === null) goal = Math.PI / 2;
      tips = others.map(function(id) { return lineOf(id).to; });
      // Up to the variable, but not too long
      for (var length = Math.max(40, Math.min(100, best - 5)), i = 0; !found; length += 30) {
        for (i = 0; i < 12 && !found; i++) {
          var angle = goal + (i % 2 ? 1 : -1) * Math.ceil(i / 2) * Math.PI / 6, reach = boxes.distanceToBorder(box, angle) + length,
              tip = {x: Math.round((at.x + reach * Math.cos(angle)) / step) * step, y: Math.round((at.y + reach * Math.sin(angle)) / step) * step};
          if (!boxes.contains(box, tip, 20) && tips.every(function(p) {
            return Math.hypot(p.x - tip.x, p.y - tip.y) > 20 &&
              Math.abs(Math.sin((Math.atan2(p.y - at.y, p.x - at.x) - Math.atan2(tip.y - at.y, tip.x - at.x)) / 2)) > (length < 400 ? 0.12 : 0);
          })) found = tip;
        }
      }
      return {link: box, to_x: found.x, to_y: found.y};
    }

    function redraw() { net.body.emitter.emit('_requestRedraw'); }
    function setHover(next) {
      if (JSON.stringify(next) === JSON.stringify(hover)) return;
      hover = next;
      redraw();
    }
    function move(point) {
      var item = store[drag.id], node = net.body.nodes[drag.id], line = lineOf(drag.id), near = 5 / net.getScale(), before, box,
          step = net.lavDiagGrid ? net.lavDiagGridStep : 1, p = {x: point.x + drag.dx, y: point.y + drag.dy};
      function snap(value) { return Math.round(value / step) * step; }
      if (drag.part === 'line') {
        // Where a linked arrow leaves its box depends on the curvature
        for (var i = 0; i < (item.link ? 4 : 1); i++) {
          line = lineOf(drag.id);
          if (line.size < 1) break;
          // At the middle of what is seen, the curve is `share` of the height of the control point beside the straight line
          var whole = line.whole || line, t = (1 + line.first) / 2, share = 2 * t * (1 - t), dx = whole.to.x - whole.from.x,
              dy = whole.to.y - whole.from.y, axis = Math.abs(dx) >= Math.abs(dy) ? 'y' : 'x', middle = whole.from[axis] + t * (axis === 'x' ? dx : dy),
              part = (axis === 'y' ? -dx : dy) / whole.size, side = curves.relativeTo(whole.from, whole.to, p).side;
          if (Math.abs(side) < near) side = 0;
          // As for symmetric lines: to the next line of the grid across the direction of the arrow
          if (side && net.lavDiagGrid) side = (snap(middle + part * side) - middle) / part;
          item.curvature = Math.abs(side) < near ? 0 : curves.bendFor(side / share / whole.size);
        }
      } else {
        before = Object.assign({x: node.x, y: node.y}, item);
        if (drag.part === 'from') {
          box = ids('text').filter(function(id) {
            return !boxes.isEmpty(id) && boxes.contains(id, p, item.link === id ? 10 / net.getScale() : 0);
          }).pop();
          item.link = box || null;
          item.curvature = box ? drag.curvature : drag.seen;
        }
        p = {x: snap(p.x), y: snap(p.y)};
        if (item.link) {
          node.x = drag.part === 'to' ? p.x : drag.tip.x;
          node.y = drag.part === 'to' ? p.y : drag.tip.y;
        } else if (drag.part === 'to') {
          item.dx = p.x - node.x;
          item.dy = p.y - node.y;
        } else {
          node.x = p.x;
          node.y = p.y;
          item.dx = drag.tip.x - p.x;
          item.dy = drag.tip.y - p.y;
        }
        // An arrow has a direction, and something of it must be seen
        if (lineOf(drag.id).size < 5) {
          node.x = before.x;
          node.y = before.y;
          ['link', 'curvature', 'dx', 'dy'].forEach(function(name) { item[name] = before[name]; });
        }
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
        clearInterval(net.interactionHandler.popupTimer);
        net.body.emitter.emit('hidePopup');
        // Whole numbers, as in the R code
        node = net.body.nodes[found.id];
        item = store[found.id];
        if (!item.link) {
          item.dx = Math.round(node.x + item.dx) - Math.round(node.x);
          item.dy = Math.round(node.y + item.dy) - Math.round(node.y);
        }
        node.x = Math.round(node.x);
        node.y = Math.round(node.y);
        gripsOf(found.id).forEach(function(grip) {
          if (grip.part === found.part) drag = Object.assign({dx: grip.x - point.x, dy: grip.y - point.y}, found);
        });
        // The curvature with and without the part inside the box
        var line = lineOf(drag.id);
        drag.tip = {x: line.to.x, y: line.to.y};
        drag.curvature = drag.seen = item.curvature;
        if (item.link && item.curvature && line.size >= 1) {
          drag.seen = curves.bendFor(curves.relativeTo(line.from, line.to, line.via).side / line.size);
        }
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
        var curvature = given.curvature || 0;
        if (given.link) return {x: given.to_x, y: given.to_y, content: {link: given.link, curvature: curvature}};
        return {x: given.from_x, y: given.from_y,
                content: {link: null, dx: given.to_x - given.from_x, dy: given.to_y - given.from_y, curvature: curvature}};
      },
      next: next,
      // Horizontal, about 100 units long, with both ends on the grid
      first: function(at, step) {
        var x = Math.round((at.x - 50) / step) * step;
        return {x: x, y: at.y, from_x: x, from_y: at.y, to_x: x + Math.max(1, Math.round(100 / step)) * step, to_y: at.y};
      },
      // `saved` are the text boxes in the order of the R code
      row: function(id, saved) {
        var line = lineOf(id), link = store[id].link;
        return Object.assign(link ? {from_text: saved.indexOf(link) + 1} : {from_x: Math.round(line.from.x), from_y: Math.round(line.from.y)},
                             {to_x: Math.round(line.to.x), to_y: Math.round(line.to.y), curvature: store[id].curvature || undefined});
      },
      lookOf: lookOf, sync: sync, draw: draw, outline: outline, isHit: isHit, gripAt: gripAt, drawGrips: drawGrips, pointsOf: pointsOf,
      distanceToBorder: function() { return 0; }
    };
  }"
}
