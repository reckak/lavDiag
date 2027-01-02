# Help for moving the nodes of plot_cfa() with the mouse: frame, several nodes at once, grid.

#' JavaScript for moving several nodes at once, the grid and the frame of the drawing area
#'
#' - A thin frame shows where the drawing area ends. It takes no space.
#' - Shift and a click adds a node to the selected ones or removes it; Shift and dragging from an
#'   empty place selects the nodes in a rectangle, which vis.js can do itself. All selected nodes
#'   move with the one that is dragged (also by vis.js), and `.js_drag_attached()` moves what is
#'   attached to them. The diagram has no other sign of selected nodes, so they get an outline here,
#'   but only after Shift was used or while the panel marks them: a node that was only dragged looks as before. vis.js keeps it
#'   selected. A selection with Shift starts from what the user can see, so it drops such a node first (`dropUnseen()`).
#' - With `net.lavDiagGrid`, which the button of `.js_export()` switches, a grid is drawn behind the
#'   diagram and a dragged node moves from line to line. Several nodes keep their distances: the
#'   place of the dragged one counts. `.js_edit_edges()` does the same for lines, their ends and values.
#'
#' The function wraps the event listeners that `.js_edit_edges()` left, so it has to run after it. For
#' the grid, vis.js gets the event with a pointer at the place that belongs to the snapped node.
#' Everything that follows from the event, also the way of the attached nodes, is then right.
#' The grid and the outlines are not drawn while `net.lavDiagSVG()` runs (`net.lavDiagSaving`).
#' @noRd
#' @keywords internal
.js_edit_nodes <- function() {
  "function(el) {
    var graph = document.getElementById('graph' + el.id), net = graph.chart,
        handler = net.interactionHandler, selection = net.selectionHandler,
        listeners = net.body.eventListeners, box = net.body.selectionBox,
        minor = net.lavDiagGridStep, major = net.lavDiagGridMajor * minor, marked = false, isClicked = false;
    net.lavDiagGrid = false;
    graph.style.outline = '1px solid #cccccc';
    graph.style.outlineOffset = '-1px';

    // Grid
    net.on('beforeDrawing', function(ctx) {
      if (!net.lavDiagGrid || net.lavDiagSaving) return;
      var canvas = net.canvas.frame.canvas, scale = net.getScale(),
          a = net.canvas.DOMtoCanvas({x: 0, y: 0}),
          b = net.canvas.DOMtoCanvas({x: canvas.clientWidth, y: canvas.clientHeight});
      ctx.save();
      ctx.setLineDash([]);
      ctx.lineWidth = 1 / scale;
      [[minor, '#EEEEEE'], [major, '#D2D2D2']].forEach(function(lines, k) {
        var step = lines[0], i;
        // Lines that are too close to each other would be a gray area. Of the dark ones, some always stay
        if (k === 0 && (step * scale < 5 || major === minor)) return;
        while (step * scale < 5) step *= Math.max(2, major / minor);
        ctx.strokeStyle = lines[1];
        ctx.beginPath();
        for (i = Math.ceil(a.x / step); i * step <= b.x; i++) {
          ctx.moveTo(i * step, a.y);
          ctx.lineTo(i * step, b.y);
        }
        for (i = Math.ceil(a.y / step); i * step <= b.y; i++) {
          ctx.moveTo(a.x, i * step);
          ctx.lineTo(b.x, i * step);
        }
        ctx.stroke();
      });
      ctx.restore();
    });

    // Outlines of the selected nodes
    net.on('afterDrawing', function(ctx) {
      if (!marked || net.lavDiagSaving) return;
      var scale = net.getScale();
      ctx.save();
      ctx.setLineDash([]);
      ctx.strokeStyle = '#2B7CE9';
      ctx.lineWidth = 2 / scale;
      selection.getSelectedNodes().forEach(function(node) {
        if (node.lavDiagOutline) return node.lavDiagOutline(ctx);
        // Clear of a wide border, half of which is outside the shape
        var out = (4 + Math.max(0, node.options.borderWidth - 1.5) / 2) / scale,
            w = node.shape.width / 2 + out, h = node.shape.height / 2 + out;
        ctx.beginPath();
        if (node.options.shape === 'circle' || node.options.shape === 'ellipse') {
          ctx.ellipse(node.x, node.y, w, h, 0, 0, 2 * Math.PI);
        } else {
          ctx.rect(node.x - w, node.y - h, 2 * w, 2 * h);
        }
        ctx.stroke();
      });
      ctx.restore();
    });

    // Ends the highlighting of a clicked node, which makes all others pale: visNetwork keeps the changed colors and
    // labels in the data. The selected nodes stay selected while they are edited (.js_override())
    net.lavDiagCalm = function() {
      graph.myclick({nodes: []});
      if (!net.lavDiagIsEditing) net.unselectAll();
    };
    // Outlines of the selected nodes
    net.lavDiagMark = function(isMarked) {
      if (isMarked) graph.myclick({nodes: []});
      marked = isMarked;
      net.body.emitter.emit('_requestRedraw');
    };
    net.lavDiagIsMarked = function() { return marked; };
    // After a selection with Shift, for the panel of .js_override()
    function mark() {
      net.lavDiagMark(true);
      net.body.emitter.emit('lavDiagMarked');
    }
    // Selected nodes without an outline: those of a click are seen, because visNetwork makes the others pale if there is
    // no panel, but not one that was only dragged
    function dropUnseen() { if (!marked && !isClicked) net.unselectAll(); }
    function withShift(event, value) {
      return Object.assign({}, event, {srcEvent: {shiftKey: value}});
    }
    function replace(name, listener) {
      var original = listeners[name];
      listeners[name] = function(event) { listener(event, original); };
    }

    replace('onTap', function(event, original) {
      if (!event.srcEvent.shiftKey) {
        marked = false;
        isClicked = true;
        return original(event);
      }
      var pointer = handler.getPointer(event.center), node = selection.getNodeAt(pointer);
      if (!node) return;
      dropUnseen();
      if (node.isSelected()) selection.deselectObject(node); else selection.selectObject(node, false);
      selection.commitAndEmit(pointer, event);
      mark();
    });
    replace('onDragStart', function(event, original) {
      var pointer = handler.drag.pointer || handler.getPointer(event.center),
          node = selection.getNodeAt(pointer);
      if (event.srcEvent.shiftKey) dropUnseen();
      if (!node) return original(event);
      if (!event.srcEvent.shiftKey) {
        if (!node.isSelected()) marked = isClicked = false;
        return original(event);
      }
      // A node that is dragged with Shift joins the others; vis.js would also draw a rectangle
      if (!node.isSelected()) {
        selection.selectObject(node, false);
        selection.commitAndEmit(pointer, event);
      }
      net.lavDiagMark(true);
      original(withShift(event, false));
    });
    replace('onDrag', function(event, original) {
      var drag = handler.drag, scale = net.getScale();
      // The rectangle stays one if Shift is released before the mouse button
      if (box.show) return original(withShift(event, true));
      var start = net.lavDiagGrid && drag.dragging && drag.nodeId !== undefined &&
        drag.selection.find(function(item) { return item.id === drag.nodeId; });
      if (!start) return original(event);
      var pointer = handler.getPointer(event.center);
      function shift(from, moved) {
        var to = from + moved / scale;
        return (Math.round(to / minor) * minor - to) * scale;
      }
      original(Object.assign({}, event, {center: {
        x: event.center.x + shift(start.x, pointer.x - drag.pointer.x),
        y: event.center.y + shift(start.y, pointer.y - drag.pointer.y)
      }}));
    });
    replace('onDragEnd', function(event, original) {
      var selected = box.show;
      original(event);
      if (!selected) return;
      if (net.lavDiagHasFixedAnnotations) {
        selection.getSelectedNodes().forEach(function(node) {
          if (net.lavDiagIsAnnotation(node.id)) selection.deselectObject(node);
        });
        selection.commitAndEmit(handler.getPointer(event.center), event);
      }
      mark();
    });

    // With the corrections of .js_edit_edges()
    net.body.emitter.emit('_requestRedraw');
  }"
}
