# Back to the places where a diagram of plot_cfa() was drawn: the buttons *Reset layout* and *Reset position*.

#' JavaScript for resetting the arrangement of the diagram
#'
#' A function of the network, its element and the default distances of residuals and intercepts from their variables
#' (`net.lavDiagHome`). `.js_override()` calls it before anything can be changed by hand, so the arrangement at this time is the
#' drawn one, also if it comes from a list given as `layout`.
#'
#' - **Arrangement**: the places of all nodes of the model, in all groups, and the form of the lines (`names`), which
#'   `net.lavDiagEdits` has together with their look. Looks, edited values and annotations do not belong to it.
#' - **Residuals and intercepts** are kept as distances from their variable. One that was not moved has the distance in `home`,
#'   which follows the sizes of both nodes. So it gets exactly the place that it would have without any move, and no coordinates in the
#'   R code, whose rule for a moved node is the same.
#' - **Undo.** `net.lavDiagLayout.state()` compares `key()`, which is the same for the same arrangement. There is something to
#'   undo only as long as nothing has changed since the reset.
#' @noRd
#' @keywords internal
.js_places <- function() {
  "function(net, graph, home) {
    var data = net.body.data, nodes = net.body.nodes, edits = net.lavDiagEdits, owner = {}, undo = null,
        names = ['smooth', 'skew', 'label', 'angle', 'from_angle', 'to_angle'], first, firstKey;
    data.nodes.forEach(function(item) { if (!item.annotation) owner[item.id] = item.attached_to || null; });

    function distance(id) { return {x: nodes[id].x - nodes[owner[id]].x, y: nodes[id].y - nodes[owner[id]].y}; }
    function isMoved(id) {
      if (owner[id]) {
        var now = distance(id);
        return Math.hypot(now.x - home[id].x, now.y - home[id].y) > 0.75;
      }
      return ['x', 'y'].some(function(axis) { return Math.round(nodes[id][axis]) !== Math.round(first.places[id][axis]); });
    }
    function put(id, at, by) {
      nodes[id].x = at.x + (by ? by.x : 0);
      nodes[id].y = at.y + (by ? by.y : 0);
    }
    function formOf(edit) {
      var out = {};
      names.forEach(function(name) { if (edit && edit[name] !== undefined) out[name] = edit[name]; });
      return out;
    }
    function forms() {
      var out = {};
      Object.keys(edits).forEach(function(key) { out[key] = formOf(edits[key]); });
      return out;
    }
    function take() {
      var places = {};
      Object.keys(owner).forEach(function(id) {
        places[id] = owner[id] ? Object.assign({home: isMoved(id) ? null : Object.assign({}, home[id])}, distance(id)) :
          {x: nodes[id].x, y: nodes[id].y};
      });
      return {places: places, forms: forms()};
    }
    function key() {
      return JSON.stringify([Object.keys(owner).map(function(id) {
        var at = owner[id] ? distance(id) : nodes[id];
        return owner[id] && !isMoved(id) ? 0 : [Math.round(at.x), Math.round(at.y)];
      }), Object.entries(forms()).filter(function(form) { return Object.keys(form[1]).length; }).sort()]);
    }
    function redraw() {
      net.body.emitter.emit('lavDiagMoved');
      net.redraw();
    }
    function restore(state) {
      graph.myclick({nodes: []});
      Object.keys(owner).forEach(function(id) { if (!owner[id]) put(id, state.places[id]); });
      Object.keys(owner).forEach(function(id) {
        var place = state.places[id];
        if (!owner[id]) return;
        // Another size of one of the nodes since then
        if (place.home && (place.home.x !== home[id].x || place.home.y !== home[id].y)) place = home[id];
        put(id, nodes[owner[id]], place);
      });
      // In the order of the state, which is that of the R code
      Object.keys(Object.assign({}, state.forms, edits)).forEach(function(key) {
        var edit = Object.assign({}, edits[key]);
        names.forEach(function(name) { delete edit[name]; });
        Object.assign(edit, state.forms[key]);
        delete edits[key];
        if (Object.keys(edit).length) edits[key] = edit;
      });
      net.lavDiagSetLines(data.edges.get().map(net.lavDiagLine));
      redraw();
    }
    first = {places: {}};
    Object.keys(owner).forEach(function(id) { first.places[id] = {x: nodes[id].x, y: nodes[id].y}; });
    first = take();
    firstKey = key();

    net.lavDiagLayout = {
      // 'same' as drawn, 'changed', or 'undo' after a reset
      state: function() {
        var now = key();
        if (undo && now !== firstKey) undo = null;
        return undo ? 'undo' : now === firstKey ? 'same' : 'changed';
      },
      toggle: function() {
        var state = this.state(), before = undo;
        if (state === 'same') return;
        undo = state === 'changed' ? take() : null;
        restore(before || first);
        net.lavDiagShowAll();
      },
      isMoved: function(ids) { return ids.some(function(id) { return id in owner && isMoved(id); }); },
      // A variable takes along what is attached to it, as in a drag
      reset: function(ids) {
        var by = {};
        ids = ids.filter(function(id) { return id in owner; });
        Object.keys(owner).forEach(function(id) {
          if (!owner[id]) return;
          if (ids.indexOf(id) >= 0) by[id] = home[id];
          else if (ids.indexOf(owner[id]) >= 0) by[id] = isMoved(id) ? distance(id) : home[id];
        });
        ids.forEach(function(id) { if (!owner[id]) put(id, first.places[id]); });
        Object.keys(by).forEach(function(id) { put(id, nodes[owner[id]], by[id]); });
        redraw();
      }
    };
  }"
}
