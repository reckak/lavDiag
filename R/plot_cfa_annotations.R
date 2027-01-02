# Annotations of plot_cfa(): text boxes (plot_cfa_text_boxes.R) and arrows (plot_cfa_arrows.R) that the user adds with the
# buttons *Add text* and *Add arrow*, or with `layout$texts` and `layout$arrows`.
#
# They are no part of the model. R only checks them and passes them on; no layout, line or value depends on them. In the
# browser, each of them is a node of vis.js with `annotation` in its data, so that it is chosen, moved and deleted like a
# node, but its content and look are not in the data, and it is drawn here.

#' Check a table of annotations
#'
#' @param d The element of `layout`, or `NULL`.
#' @param part Its name.
#' @param texts,numbers Columns that are needed: texts that are not empty, and finite numbers.
#' @param columns Columns for the look, which `.check_override()` checks.
#' @return Tibble with all columns, `NA` for the usual look.
#' @noRd
#' @keywords internal
.check_annotations <- function(d, part, texts, numbers, columns) {
  if (is.null(d)) d <- data.frame()
  part_name <- paste0("`layout$", part, "`")
  if (!is.data.frame(d)) rlang::abort(paste0(part_name, " must be a data frame."))
  needed  <- c(texts, numbers)
  absent  <- if (ncol(d) > 0L) setdiff(needed, names(d))
  unknown <- setdiff(names(d), c(needed, columns))
  if (length(absent) > 0L || length(unknown) > 0L) {
    rlang::abort(paste0(
      part_name, " must have the columns ", toString(needed), " and can have ", toString(columns), ".",
      if (length(absent) > 0L) paste0(" Missing: ", toString(absent), "."),
      if (length(unknown) > 0L) paste0(" Unknown: ", toString(unknown), ".")
    ))
  }
  out <- list()
  for (column in texts) {
    value <- if (is.factor(d[[column]])) as.character(d[[column]]) else d[[column]]
    if (nrow(d) > 0L && (!is.character(value) || anyNA(value) || !all(nzchar(trimws(value))))) {
      rlang::abort(paste0("The column ", column, " of ", part_name, " must contain texts that are not empty."))
    }
    out[[column]] <- gsub("\r\n?", "\n", as.character(value))
  }
  for (column in numbers) {
    if (nrow(d) > 0L && (!is.numeric(d[[column]]) || !all(is.finite(d[[column]])))) {
      rlang::abort(paste0("The column ", column, " of ", part_name, " must contain finite numbers."))
    }
    out[[column]] <- as.numeric(d[[column]])
  }
  for (column in columns) {
    value <- if (column %in% names(d)) d[[column]] else rep(NA, nrow(d))
    out[[column]] <- .check_override(value, column, part, paste("row", seq_len(nrow(d))))
  }
  tibble::as_tibble(out)
}

#' Rows of a table as lists for the browser, without missing values
#' @param d Result of `.check_annotations()`.
#' @noRd
#' @keywords internal
.annotation_data <- function(d) {
  lapply(seq_len(nrow(d)), function(i) Filter(Negate(is.na), as.list(d[i, ])))
}

#' JavaScript for the annotations
#'
#' A function of the network, the data of `.override_data()` and `.js_parse_label()`. `start.boxes` are the rows of
#' `layout$texts`, `start.arrows` those of `layout$arrows`. It returns the functions that the panel of `.js_override()`
#' uses. `net.lavDiagAnnotations()` gives the rows of both tables for the R code.
#'
#' - **Kinds.** `.js_text_boxes()` and `.js_arrows()` return objects with the same functions for what is different: content,
#'   usual look, size, drawing and place of the pointer. Everything else is here.
#' - **Data.** `store` has the kind, the content and the look of each annotation by its id. The data of vis.js have only the
#'   id, the shape, the place and `annotation`. What goes through all nodes either does not apply to annotations, because they have
#'   no edges and no `attached_to`, or leaves them out (`net.lavDiagIsAnnotation()`): the values of lines, which move out
#'   of the way of nodes, the tabs, which hide the nodes of other groups, and the R code of `nodes`.
#' - **Drawing.** vis.js draws arrowheads and many values above all nodes. Annotations are therefore drawn after everything
#'   else, in `afterDrawing`, and the node itself draws nothing. It only knows its size (`sync()`), for the view, the
#'   outlines and the mouse. `net.lavDiagSVG()` and *Center* use the same drawing. Text boxes lie above arrows, so that an
#'   arrow that starts under a filled box seems to start at its border.
#' - **Mouse.** At every place, at most one annotation is hit, the uppermost one (`topAt()`), and it wins against the model.
#'   With `export = FALSE`, none is hit, and clicks reach what is under it.
#' @noRd
#' @keywords internal
.js_annotations <- function() {
  paste0("function(net, start, parse) {
    var store = {}, data = net.body.data, count = 0, order = ['arrow', 'text'],
        kinds = {text: (", .js_text_boxes(), ")(net, store, parse)};
    net.lavDiagIsAnnotation = function(id) { return Object.prototype.hasOwnProperty.call(store, id); };
    net.lavDiagHasFixedAnnotations = !start.panel;
    function kindOf(id) { return kinds[store[id].kind]; }
    function ids(kind) { return Object.keys(store).filter(function(id) { return store[id].kind === kind; }); }
    function topAt(point) {
      var grip = start.panel && kinds.arrow.gripAt(point), found = null;
      if (grip) return grip.id;
      if (start.panel) order.forEach(function(kind) {
        ids(kind).forEach(function(id) { if (kinds[kind].isHit(id, point)) found = id; });
      });
      return found;
    }
    kinds.arrow = (", .js_arrows(), ")(net, store, topAt, start.panel, kinds.text, ids);

    function insert(kind, given) {
      var id, node, look = {}, item = kinds[kind].make(given);
      do { id = kind + ':' + ++count; } while (data.nodes.get(id));
      kinds[kind].columns.forEach(function(name) {
        if (given[name] !== undefined && given[name] !== null) look[name] = given[name];
      });
      store[id] = Object.assign({kind: kind, look: look}, item.content);
      data.nodes.add({id: id, x: item.x, y: item.y, shape: look.shape || 'box', annotation: kind, physics: false});
      node = net.body.nodes[id];
      function sync() { kinds[kind].sync(id); }
      node.draw = function() {
        sync();
        return {};
      };
      node.updateBoundingBox = node.resize = sync;
      node.isOverlappingWith = function(box) {
        return topAt({x: (box.left + box.right) / 2, y: (box.top + box.bottom) / 2}) === id;
      };
      node.distanceToBorder = function(ctx, angle) { return kinds[kind].distanceToBorder(id, angle); };
      if (kinds[kind].outline) node.lavDiagOutline = function(ctx) { kinds[kind].outline(ctx, id); };
      sync();
      return id;
    }

    net.on('afterDrawing', function(ctx) {
      order.forEach(function(kind) {
        ids(kind).forEach(function(id) {
          ctx.save();
          ctx.setLineDash([]);
          kinds[kind].draw(ctx, id);
          ctx.restore();
        });
      });
      if (!net.lavDiagSaving) kinds.arrow.drawGrips(ctx);
    });
    function renew() {
      kinds.text.forget();
      order.slice().reverse().forEach(function(kind) { ids(kind).forEach(kinds[kind].sync); });
      if (ids('text').length) net.redraw();
    }
    if (document.fonts && document.fonts.addEventListener) document.fonts.addEventListener('loadingdone', renew);

    // Changes: `undefined` is the usual look
    function set(ids, changes) {
      ids.forEach(function(id) {
        var look = Object.assign({}, store[id].look, changes);
        if (kindOf(id).change) kindOf(id).change(store[id], look);
        Object.keys(look).forEach(function(name) { if (look[name] === undefined) delete look[name]; });
        store[id].look = look;
        data.nodes.update({id: id, shape: look.shape || 'box'});
        kindOf(id).sync(id);
      });
      net.redraw();
    }
    function reset(ids) {
      ids.forEach(function(id) { store[id].look = {}; });
      set(ids, {});
    }
    function arrowsOf(box) { return ids('arrow').filter(function(id) { return store[id].link === box; }); }
    // With the arrows of text boxes
    function remove(chosen) {
      var selection = net.selectionHandler, all = chosen.slice();
      chosen.forEach(function(box) {
        arrowsOf(box).forEach(function(id) { if (all.indexOf(id) < 0) all.push(id); });
      });
      all.forEach(function(id) {
        // vis.js would keep it among the selected nodes
        selection.deselectObject(net.body.nodes[id]);
        delete store[id];
      });
      selection._selectionAccumulator.commit();
      data.nodes.remove(all);
      net.canvas.frame.canvas.style.cursor = '';
      net.redraw();
    }
    // A new one in the middle of the view, beside another that is there already
    function add(kind) {
      var at = net.getViewPosition(), step = net.lavDiagGrid ? net.lavDiagGridStep : 1, by = Math.max(step, 20), first;
      function isTaken(id) { return Math.hypot(net.body.nodes[id].x - first.x, net.body.nodes[id].y - first.y) < by; }
      at = {x: Math.round(at.x / step) * step, y: Math.round(at.y / step) * step};
      first = kinds[kind].first(at, step);
      while (Object.keys(store).some(isTaken)) {
        at = {x: at.x + by, y: at.y + by};
        first = kinds[kind].first(at, step);
      }
      return insert(kind, first);
    }

    var boxes = (start.boxes || []).map(function(given) { return insert('text', given); });
    (start.arrows || []).forEach(function(given) {
      insert('arrow', Object.assign({}, given, {link: boxes[given.from_text - 1]}));
    });
    if (start.boxes || start.arrows) setTimeout(function() {
      net.redraw();
      net.fit();
    }, 0);
    function isEmpty(id) { return !!kindOf(id).isEmpty && kindOf(id).isEmpty(id); }
    net.lavDiagAnnotations = function(kind) {
      var boxes = ids('text').filter(function(id) { return !isEmpty(id); });
      return (kind === 'text' ? boxes : ids(kind).filter(function(id) {
        return !store[id].link || boxes.indexOf(store[id].link) >= 0;
      })).map(function(id) { return Object.assign(kinds[kind].row(id, boxes), store[id].look); });
    };
    return {
      add: add, set: set, reset: reset, remove: remove, has: net.lavDiagIsAnnotation,
      arrowsOf: arrowsOf,
      addArrowTo: function(box) {
        insert('arrow', kinds.arrow.next(box, arrowsOf(box)));
        net.redraw();
      },
      kind: function(id) { return store[id] && store[id].kind; },
      // Those without a content, except these
      purge: function(kept) {
        var empty = Object.keys(store).filter(function(id) { return isEmpty(id) && kept.indexOf(id) < 0; });
        if (empty.length) remove(empty);
      },
      given: function(id) { return Object.assign({text: store[id].text}, store[id].look); },
      now: function(id) { return Object.assign(kindOf(id).lookOf(id), {text: ''}); },
      // Points that the panel should not cover
      pointsOf: function(id) { return kinds.arrow.pointsOf(id); }
    };
  }")
}
