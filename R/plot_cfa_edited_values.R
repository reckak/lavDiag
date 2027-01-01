# Values of plot_cfa() that the user has replaced by another text, in the panel or with `layout$values`.
#
# The data of the diagram keep the estimates. The texts are beside them, by the label of the group (`""` for a single
# group) and the name of the parameter in lavaan syntax, e.g. "x1 ~~ x1". The name does not say whether the value is in a
# node or on a line, so a text stays if `value_place` changes. Unlike all other changes by hand, a text holds for one
# group, because the estimates of the groups are different.

# Reading a layout list ------------------------------------------------------------------------

#' Check `layout$values`
#'
#' @param d The element, or `NULL`.
#' @return Tibble with `name`, `group` (`NA` without the column) and `text`. Rows without a text are left out: they stand
#'   for the estimate, as `NA` in other tables stands for the default.
#' @noRd
#' @keywords internal
.check_layout_values <- function(d) {
  if (is.null(d)) d <- data.frame()
  if (!is.data.frame(d)) rlang::abort("`layout$values` must be a data frame.")
  columns <- c("edge", "group", "text")
  absent  <- if (ncol(d) > 0L) setdiff(columns[-2], names(d))
  unknown <- setdiff(names(d), columns)
  if (length(absent) > 0L || length(unknown) > 0L) {
    rlang::abort(paste0(
      "`layout$values` must have the columns edge, text and can have group.",
      if (length(absent) > 0L) paste0(" Missing: ", toString(absent), "."),
      if (length(unknown) > 0L) paste0(" Unknown: ", toString(unknown), ".")
    ))
  }
  text <- if (is.factor(d$text)) as.character(d$text) else d$text
  if (!is.character(text) && !all(is.na(text))) {
    rlang::abort("The column text of `layout$values` must contain texts or NA.")
  }
  out <- tibble::tibble(
    name  = as.character(d$edge),
    group = if (is.null(d$group)) rep(NA_character_, nrow(d)) else as.character(d$group),
    text  = gsub("\r\n?", "\n", as.character(text))
  )
  if (anyNA(out$name)) rlang::abort("The column edge of `layout$values` has missing values.")
  out[!is.na(out$text) & nzchar(trimws(out$text)), ]
}

#' Find the parameters and groups of `layout$values` in the model
#'
#' As in `.match_layout()`, what the model does not have is left out with a warning.
#' @param values Tibble from `.check_layout_values()`.
#' @param pe Table of `parameter_estimates()`.
#' @param groups Labels of the groups, `NULL` for a single group.
#' @return Tibble with `group`, `name` (as the browser writes it) and `text`.
#' @noRd
#' @keywords internal
.match_values <- function(values, pe, groups) {
  squash <- function(x) gsub("[[:space:]]+", "", x)
  key    <- function(group, name) paste(group, name, sep = "\r")
  known  <- pe[pe$op %in% .value_ops, ]
  known$rhs[known$op == "~1"] <- ""
  label  <- if (is.null(groups)) rep("", nrow(known)) else groups[known$group]
  name   <- squash(paste0(known$lhs, known$op, known$rhs))
  # A covariance can be written in both orders
  back   <- ifelse(known$op == "~~", squash(paste0(known$rhs, known$op, known$lhs)), NA)

  group <- if (is.null(groups)) dplyr::coalesce(values$group, "") else values$group
  asked <- key(group, squash(values$name))
  row   <- dplyr::coalesce(match(asked, key(label, name)), match(asked, ifelse(is.na(back), NA, key(label, back))))
  shown <- ifelse(is.na(values$group), values$name, paste0(values$name, " (group ", values$group, ")"))
  no_group <- !is.null(groups) & is.na(group)
  if (any(no_group)) {
    rlang::warn(paste0("The model has several groups, so `layout$values` needs the column group with their labels. ",
                       "These texts are ignored: ", toString(shown[no_group]), "."))
  }
  unknown <- is.na(row) & !no_group
  if (any(unknown)) {
    rlang::warn(paste0("`layout$values` contains parameters or groups that the model does not have; they are ignored: ",
                       toString(shown[unknown]), "."))
  }
  twice <- !is.na(row) & duplicated(row)
  if (any(twice)) {
    rlang::abort(paste0("`layout$values` contains more than one row for: ", toString(unique(shown[twice])), "."))
  }
  found <- row[!is.na(row)]
  tibble::tibble(group = label[found], name = trimws(paste(known$lhs, known$op, known$rhs))[found],
                 text = values$text[!is.na(row)])
}

#' Leave out the texts that change nothing
#'
#' These are texts for values that the diagram does not show, and texts that are the same as the value.
#' @param texts Tibble from `.match_values()`.
#' @param nodes,edges Nodes and edges of the model, with the final labels.
#' @param place Result of `.check_value_place()`.
#' @param groups Labels of the groups, `NULL` for a single group.
#' @noRd
#' @keywords internal
.shown_texts <- function(texts, nodes, edges, place, groups) {
  key      <- function(...) paste(..., sep = "\r")
  label    <- function(group) if (is.null(groups)) rep("", length(group)) else groups[group]
  attached <- nodes[["attached_to"]] %||% rep(NA_character_, nrow(nodes))
  owner    <- function(id) dplyr::coalesce(attached[match(key(edges$group, id), key(nodes$group, nodes$id))], id)
  from <- owner(edges$from)
  to   <- owner(edges$to)
  op   <- .value_op(edges)
  name <- ifelse(op %in% c("~", "<~"), paste(to, op, from),
                 ifelse(op %in% "~1", paste(to, "~1"), paste(from, op, to)))
  node <- nodes[.node_op(nodes) %in% c("~~", "~1")[place[c("residual", "intercept")] == "node"], ]
  in_node <- if (nrow(node) > 0L) {
    trimws(paste(node$attached_to, .node_op(node), ifelse(.node_op(node) == "~~", node$attached_to, "")))
  }
  key_of <- c(key(label(edges$group), name)[!is.na(op)], if (nrow(node) > 0L) key(label(node$group), in_node))
  value   <- c(edges$label[!is.na(op)], node$label)
  value   <- value[match(key(texts$group, texts$name), key_of)]
  # All kinds of minus signs are the same. So does `isSame()` in `.js_edited_values()`
  plain   <- function(x) gsub("[\u2013\u2212]", "-", trimws(x))
  texts[!is.na(value) & plain(texts$text) != plain(value), ]
}

# Browser --------------------------------------------------------------------------------------

#' JavaScript for values that were edited by hand
#'
#' A function of the element, the network, the data of `.override_data()` and functions of `.js_override()`, whose code
#' contains it. `start.texts` are the texts from `layout$values`, and `start.group` is the label of the group of a diagram of its own.
#' - `net.lavDiagTextAt(key)` is the text of the value of a line, and `textOf(item)` that of a line or node in the data;
#'   `undefined` for the estimate. They are those of the group on screen (`net.lavDiagGroupNow()`), and there are none as
#'   long as the lines show the results of constraints (`net.lavDiagHasResults()` of `.js_mi()`), also in the nodes.
#' - `setText(item, text)` changes a text. An empty one or the estimate itself is no edit. `forget(names)` removes texts of
#'   the group. Who calls them draws the diagram again.
#' - `wasEdited()`: was any value edited, now or before? Then the panel does not warn again.
#'
#' **Note.** While there is a text, `update()` shows a note in red below the diagram, above its caption. It is not a part of the
#' drawing, so the SVG does not have it. The diagram gets the height that is left, as in `.js_caption()`. The button
#' *Show which* draws red outlines around the edited values that can be seen. They are not in the data, and not in the SVG.
#' @noRd
#' @keywords internal
.js_edited_values <- function() {
  "function(el, net, start, tools) {
    var texts = Object.create(null), was = false, isMarked = false, isWaiting = false, data = net.body.data,
        main = document.getElementById('maindiv' + el.id), note = null, about, button;
    if (!net.lavDiagGroupNow) net.lavDiagGroupNow = function() { return start.group || ''; };

    function set(group, name, text) {
      if (text === undefined) {
        if (!texts[group]) return;
        delete texts[group][name];
        if (!Object.keys(texts[group]).length) delete texts[group];
        return;
      }
      texts[group] = texts[group] || {};
      texts[group][name] = text;
      was = true;
    }
    (start.texts || []).forEach(function(given) { set(given.group, given.name, given.text); });
    net.lavDiagTexts = texts;

    function isSame(a, b) {
      function plain(text) { return String(text || '').trim().replace(/[\\u2013\\u2212]/g, '-'); }
      return plain(a) === plain(b);
    }
    function nameAt(key) {
      var parts = JSON.parse(key);
      return parts[3] === 'mi' || !parts[1] || !tools.hasValue(parts[1]) ? null : net.lavDiagName(key);
    }
    // Name of the parameter whose value an element shows, or null
    function nameOf(item) {
      if (item.op) return nameAt(net.lavDiagKey(item));
      if (!item.attached_to || net.lavDiagHasLabel(item)) return null;
      return item.attached_to + (tools.kindOf(item) === 'intercept' ? ' ~1' : ' ~~ ' + item.attached_to);
    }
    function find(getName) {
      var all = texts[net.lavDiagGroupNow()];
      return all && !(net.lavDiagHasResults && net.lavDiagHasResults()) ? all[getName()] : undefined;
    }
    function textOf(item) { return find(function() { return nameOf(item); }); }
    net.lavDiagTextAt = function(key) { return find(function() { return nameAt(key); }); };
    // The value from R
    function realOf(item) {
      if (!item.op) return tools.baseOf(item).label;
      return (item.lavDiagModel || item.lavDiagPlain || item).label;
    }
    function setText(item, text) {
      var isEdit = text !== undefined && text.trim() !== '' && !isSame(text, realOf(item));
      set(net.lavDiagGroupNow(), nameOf(item), isEdit ? text : undefined);
      later();
    }
    function forget(names) {
      names.forEach(function(name) { if (name !== null) set(net.lavDiagGroupNow(), name, undefined); });
      later();
    }

    // The edited values on screen: [[element of vis.js, is it a line?]]
    function visible() {
      if (net.lavDiagHasOwnLook && !net.lavDiagHasOwnLook({layer: 'model'})) return [];
      return net.body.edgeIndices.map(function(id) { return net.body.edges[id]; }).filter(function(edge) {
        return edge.connected && !!edge.options.label && textOf(data.edges.get(edge.id)) !== undefined;
      }).map(function(edge) { return [edge, true]; }).concat(data.nodes.get().filter(function(item) {
        var node = net.body.nodes[item.id];
        return item.attached_to && node && !node.options.hidden && textOf(item) !== undefined;
      }).map(function(item) { return [net.body.nodes[item.id], false]; }));
    }
    net.on('afterDrawing', function(ctx) {
      if (!isMarked || net.lavDiagSaving) return;
      var scale = net.getScale(), out = 4 / scale;
      ctx.save();
      ctx.setLineDash([]);
      ctx.strokeStyle = '#C00000';
      ctx.lineWidth = 2 / scale;
      visible().forEach(function(shown) {
        var item = shown[0], box, w, h;
        ctx.save();
        ctx.beginPath();
        if (shown[1]) {
          box = net.lavDiagBoxes.of(item);
          ctx.translate(box.x, box.y);
          ctx.rotate(-box.angle * Math.PI / 180);
          ctx.rect(-box.width / 2 - out, -box.height / 2 - out, box.width + 2 * out, box.height + 2 * out);
        } else if (item.options.shape === 'triangle') {
          ctx.rect(item.x - 1.15 * item.options.size - out, item.y - item.options.size - out,
                   2.3 * item.options.size + 2 * out, 2 * item.options.size + 2 * out);
        } else {
          w = item.shape.width / 2 + out;
          h = item.shape.height / 2 + out;
          if (item.options.shape === 'box') ctx.rect(item.x - w, item.y - h, 2 * w, 2 * h);
          else ctx.ellipse(item.x, item.y, w, h, 0, 0, 2 * Math.PI);
        }
        ctx.stroke();
        ctx.restore();
      });
      ctx.restore();
    });

    // Note
    function make() {
      note = document.createElement('div');
      note.className = 'lavdiag-edited';
      note.style.cssText = 'flex: none; display: none; box-sizing: border-box; max-height: 35%; overflow: auto; ' +
        'margin: 6px 4px 2px 4px; text-align: left; font: 12px/1.35 sans-serif; color: #c00000;';
      about = document.createElement('span');
      about.setAttribute('role', 'status');
      button = document.createElement('button');
      button.type = 'button';
      button.textContent = 'Show which';
      button.title = 'Mark the edited values in the diagram; the marks are not saved';
      button.style.cssText = 'margin: 0 0 0 8px; padding: 1px 8px; font: inherit; border: 1px solid #c00000; ' +
        'border-radius: 4px;';
      button.addEventListener('click', function() {
        isMarked = !isMarked;
        update();
        net.redraw();
      });
      note.appendChild(about);
      note.appendChild(button);
    }
    function update() {
      var now = net.lavDiagGroupNow(), groups = Object.keys(texts), isTabs = !!net.lavDiagHasTabs,
          others = groups.filter(function(group) { return group !== now; }), isHere = groups.indexOf(now) >= 0,
          isShown = isHere || isTabs && others.length > 0, isNew, seen, text;
      if (!isShown) isMarked = false;
      if (!note && !isShown) return;
      if (!note) make();
      seen = visible().length > 0;
      text = 'Some values were edited by hand and may not show the actual estimates or statistics.';
      if (isHere && !seen) text += ' They are not visible in this view.';
      if (isTabs && others.length) {
        text += (isHere ? ' There are also edited values in the group' : ' They are in the group') +
          (others.length > 1 ? 's ' : ' ') + others.join(', ') + '.';
      }
      if (about.textContent !== text) about.textContent = text;
      button.disabled = !seen;
      button.setAttribute('aria-pressed', String(isMarked));
      button.style.cursor = seen ? 'pointer' : 'default';
      button.style.opacity = seen ? '1' : '0.5';
      button.style.background = isMarked && seen ? '#c00000' : '#fff';
      button.style.color = isMarked && seen ? '#fff' : '#c00000';
      isNew = (note.style.display !== 'none') !== isShown;
      if (isShown && main.nextSibling !== note) {
        el.insertBefore(note, main.nextSibling);
        isNew = true;
      }
      if (!isNew) return;
      note.style.display = isShown ? 'block' : 'none';
      // The graph gets the height that is left, as in .js_caption()
      el.style.display = 'flex';
      el.style.flexDirection = 'column';
      main.style.flex = '1 1 0';
      main.style.minHeight = '0';
      main.style.height = 'auto';
      resize();
    }
    function resize() {
      setTimeout(function() {
        net.canvas.setSize();
        net.redraw();
        net.fit();
      }, 0);
    }
    // After everything that belongs to one change, e.g. of the group or the view
    function later() {
      if (isWaiting) return;
      isWaiting = true;
      setTimeout(function() {
        isWaiting = false;
        update();
      }, 0);
    }
    data.edges.on('*', later);
    data.nodes.on('*', later);
    if (was) update();

    return {textOf: textOf, realOf: realOf, setText: setText, forget: forget, nameOf: nameOf, nameAt: nameAt,
            wasEdited: function() { return was; }};
  }"
}
