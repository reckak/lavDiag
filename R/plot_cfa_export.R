# The layout of plot_cfa() as a list: a layout that was edited in the browser, written as R code by
# the button of `export = TRUE`, and read again by the argument `layout`.
#   type   layout that was edited: "tree", "circle", "auto" or "table" (coordinates from `nodes`)
#   nodes  data frame: id, x, y, and any of the columns for the look of single nodes
#   edges  data frame: edge, and any of curvature, skew, label, angle, from_angle, to_angle and of the columns for the
#          look of single lines (`.override_columns`)
#   values data frame: edge, text, and with several groups group (its label): values that were replaced by a text. See
#          plot_cfa_edited_values.R
#   texts  data frame: text, x, y, and any of the columns for the look of a text box (`.text_columns`). See
#          plot_cfa_text_boxes.R
#   arrows data frame: from_x and from_y, or from_text (a row of texts), to_x, to_y, and any of `.arrow_columns`. See
#          plot_cfa_arrows.R
# Parameters have their names in lavaan syntax: "x1 ~~ x2", "f =~ x1", "y ~ x", "x1 ~1". In `nodes`,
# "x1 ~~ x1" is the residual and "x1 ~1" the intercept of x1. In plot_cfa_mi(), `edges` can also name
# lines of the modification indices. A parameter that is in the model, e.g. with a fixed value, can
# have two lines: "f =~ x2" is then the line of the model and "f =~ x2 [MI]" that of its index.

#' Check a list given as `layout` of plot_cfa()
#'
#' Checks only the form; whether the names are in the model is checked by `.match_layout()`.
#' @return List with `type` (or `NULL`), `nodes`, `edges`, `values`, `texts` and `arrows` (tibbles with all columns).
#' @noRd
#' @keywords internal
.check_layout_list <- function(layout) {
  parts <- c("type", "nodes", "edges", "values", "texts", "arrows")
  if (length(layout) > 0L && (is.null(names(layout)) || !all(names(layout) %in% parts))) {
    rlang::abort("A list given as `layout` can only have the elements type, nodes, edges, values, texts and arrows.")
  }
  type <- layout[["type"]]
  if (!is.null(type) &&
      (!is.character(type) || length(type) != 1L ||
       !type %in% c("tree", "circle", "auto", "table"))) {
    rlang::abort("`layout$type` must be \"tree\", \"circle\", \"auto\" or \"table\".")
  }

  # Data frame with the names in `name` and numbers in `columns`
  table <- function(part, name, columns, needed, limits = list()) {
    d <- layout[[part]]
    if (is.null(d)) d <- data.frame()
    if (!is.data.frame(d)) rlang::abort(paste0("`layout$", part, "` must be a data frame."))
    looks <- .override_columns[[part]]
    # A look needs no place
    if (any(looks %in% names(d)) && !any(needed %in% names(d))) d[needed] <- rep(NA_real_, nrow(d))
    absent <- if (ncol(d) > 0L) setdiff(c(name, needed), names(d))
    unknown <- setdiff(names(d), c(name, columns, looks))
    if (length(absent) > 0L || length(unknown) > 0L) {
      rlang::abort(paste0(
        "`layout$", part, "` must have the columns ", toString(c(name, needed)), " and can have ",
        toString(c(setdiff(columns, needed), looks)), ".",
        if (length(absent) > 0L) paste0(" Missing: ", toString(absent), "."),
        if (length(unknown) > 0L) paste0(" Unknown: ", toString(unknown), ".")
      ))
    }
    out <- tibble::tibble(name = as.character(d[[name]]))
    if (anyNA(out$name)) {
      rlang::abort(paste0("The column ", name, " of `layout$", part, "` has missing values."))
    }
    for (column in columns) {
      value <- if (column %in% names(d)) d[[column]] else rep(NA_real_, nrow(out))
      # NA means the default; a column with nothing else is logical
      if (!is.numeric(value) && !all(is.na(value))) {
        rlang::abort(paste0("The column ", column, " of `layout$", part, "` must contain numbers."))
      }
      limit <- if (is.null(limits[[column]])) c(-Inf, Inf) else limits[[column]]
      if (any(is.infinite(value) | value < limit[1] | value > limit[2], na.rm = TRUE)) {
        rlang::abort(paste0(
          "The column ", column, " of `layout$", part, "` must contain finite numbers",
          if (is.finite(limit[1])) paste0(" from ", limit[1], " to ", limit[2]), "."
        ))
      }
      out[[column]] <- as.numeric(value)
    }
    # Without both, a node stays at its default place
    half <- rowSums(is.na(out[needed]))
    if (any(half > 0L & half < length(needed))) {
      rlang::abort(paste0("The columns ", .and_list(needed), " of `layout$", part, "` must have missing values in ",
                          "the same rows."))
    }
    for (column in looks) {
      value <- if (column %in% names(d)) d[[column]] else rep(NA, nrow(out))
      out[[column]] <- .check_override(value, column, part, out$name)
    }
    out
  }
  list(
    type  = type,
    nodes = table("nodes", "id", c("x", "y"), needed = c("x", "y")),
    edges = table("edges", "edge", c("curvature", "skew", "label", "angle", "from_angle", "to_angle"),
                  needed = character(), limits = list(label = c(0, 1))),
    values = .check_layout_values(layout[["values"]]),
    texts  = .check_layout_texts(layout[["texts"]]),
    arrows = .check_layout_arrows(layout[["arrows"]], NROW(layout[["texts"]]))
  )
}

#' Find the names of a layout list in the model
#'
#' Names that the model does not have are left out with a warning, so that a layout can be used for
#' a similar model. What the model has but the diagram does not show is left out later without one.
#' @param layout List from `.check_layout_list()`.
#' @param ids Names of all variables of the model.
#' @param pe Table of `parameter_estimates()`.
#' @param mi Table of `modification_indices()`, or `NULL` in `plot_cfa()`.
#' @param place Result of `.check_value_place()`.
#' @return List with `variables` (`id`, `x`, `y`), `attached` (`id`, `op` with `"~~"` or `"~1"`,
#'   `x`, `y`), both only with nodes that have a place, `overrides` (`.match_overrides()`) and `edits` (`from`,
#'   `op`, `to` as in the edges of the diagram, `curvature`, `skew`, `label`, `angle` in radians, `from_angle`
#'   and `to_angle` in degrees, the columns of `.override_columns$edges`, and `layer`: `"mi"` for a
#'   line of a modification index, else `NA`).
#' @noRd
#' @keywords internal
.match_layout <- function(layout, ids, pe, mi = NULL, place) {
  squash <- function(x) gsub("[[:space:]]+", "", x)
  known <- pe[pe$op %in% c("=~", "<~", "~", "~~", "~1"), c("lhs", "op", "rhs")]
  known <- as.data.frame(dplyr::distinct(known))
  known$rhs[known$op == "~1"] <- ""
  known$layer <- rep(NA_character_, nrow(known))
  if (!is.null(mi)) {
    mi <- dplyr::distinct(mi[.mi_is_line(mi), c("lhs", "op", "rhs")])
    known <- rbind(known, data.frame(mi, layer = rep("mi", nrow(mi))))
  }

  nodes <- layout$nodes
  edges <- layout$edges
  key   <- squash(paste0(known$lhs, known$op, known$rhs))
  # A covariance can be written in both orders
  back  <- ifelse(known$op == "~~", squash(paste0(known$rhs, known$op, known$lhs)), NA)
  name  <- squash(edges$name)
  row   <- rep(NA_integer_, length(name))
  turned <- rep(TRUE, length(name))
  # The parameters of the model come first
  for (layer in unique(known$layer)) {
    here <- known$layer %in% layer
    if (!is.na(layer)) name <- sub("[MI]", "", name, fixed = TRUE)
    for (direction in list(ifelse(here, key, NA), ifelse(here, back, NA))) {
      found <- is.na(row) & name %in% direction
      row[found]    <- match(name[found], direction)
      turned[found] <- !name[found] %in% ifelse(here, key, NA)
    }
  }

  variable <- match(squash(nodes$name), squash(ids))
  own      <- known$op == "~1" | (known$op == "~~" & known$lhs == known$rhs)
  attached <- match(squash(nodes$name), ifelse(own, key, NA))

  unknown <- c(nodes$name[is.na(variable) & is.na(attached)], edges$name[is.na(row)])
  if (length(unknown) > 0L) {
    rlang::warn(paste0("`layout` contains names that the model does not have; they are ignored: ",
                       toString(unknown), "."))
  }
  twice <- c(nodes$name[!is.na(variable) & duplicated(variable)],
             nodes$name[!is.na(attached) & duplicated(attached)],
             edges$name[!is.na(row) & duplicated(row)])
  if (length(twice) > 0L) {
    rlang::abort(paste0("`layout` contains more than one row for: ", toString(unique(twice)), "."))
  }

  variables <- tibble::tibble(id = ids[variable], x = nodes$x, y = nodes$y)[!is.na(variable), ]
  parts <- tibble::tibble(id = known$lhs[attached], op = known$op[attached],
                          x = nodes$x, y = nodes$y)[!is.na(attached), ]
  variables <- variables[!is.na(variables$x), ]
  parts     <- parts[!is.na(parts$x), ]
  overrides <- .match_overrides(nodes, dplyr::coalesce(ids[variable], known$lhs[attached]),
                                ifelse(is.na(variable), known$op[attached], ""), place)

  edges$lhs <- known$lhs[row]
  edges$op  <- known$op[row]
  edges$rhs <- known$rhs[row]
  edges$layer <- known$layer[row]
  # Against the direction of the line, the other side is the positive one
  edges$curvature <- ifelse(turned, -edges$curvature, edges$curvature)
  edges$skew      <- ifelse(turned, -edges$skew, edges$skew)
  edges$label     <- ifelse(turned, 1 - edges$label, edges$label)
  start <- edges$from_angle
  edges$from_angle <- ifelse(turned, edges$to_angle, start)
  edges$to_angle   <- ifelse(turned, start, edges$to_angle)
  edges <- edges[!is.na(row), ]

  one_variable <- edges$op == "~1" | (edges$op == "~~" & edges$lhs == edges$rhs)
  no_ends <- one_variable & !(is.na(edges$from_angle) & is.na(edges$to_angle))
  if (any(no_ends)) {
    rlang::warn(paste0("`from_angle` and `to_angle` in `layout$edges` are only for lines between two ",
                       "variables; they are ignored for: ", toString(edges$name[no_ends]), "."))
    edges$from_angle[no_ends] <- edges$to_angle[no_ends] <- NA
  }
  against <- edges$op %in% c("~", "<~")
  edits <- tibble::tibble(
    from = ifelse(against, edges$rhs, edges$lhs), op = edges$op,
    to = ifelse(against | edges$op == "~1", edges$lhs, edges$rhs),
    curvature = edges$curvature, skew = edges$skew, label = edges$label, angle = edges$angle * pi / 180,
    from_angle = edges$from_angle, to_angle = edges$to_angle, edges[.override_columns$edges], layer = edges$layer
  )
  # A variance is a loop, or a line from the residual to the variable
  variance  <- edits$op == "~~" & edits$from == edits$to
  residuals <- edits[variance, ]
  residuals$op    <- rep("residual", nrow(residuals))
  residuals$angle <- rep(NA_real_, nrow(residuals))
  edits$curvature[variance] <- edits$skew[variance] <- edits$label[variance] <- NA
  edits$angle[!variance]    <- NA
  edits <- dplyr::bind_rows(edits, residuals)
  # Without a value on the arrow
  empty <- edits$op %in% c("residual", "~1")[place[c("residual", "intercept")] == "node"]
  for (column in c("label", .value_columns)) edits[[column]][empty] <- NA
  edits <- edits[rowSums(!is.na(edits[setdiff(names(edits), c("from", "op", "to", "layer"))])) > 0L, ]
  list(variables = variables, attached = parts, overrides = overrides, edits = edits)
}

#' Move the nodes to the places of a layout list
#'
#' Curvatures and the places of attached nodes are computed for the layout `type` before, as they
#' were when the diagram was edited. Attached nodes without a place follow their variable.
#' @param nodes Nodes of all groups with coordinates.
#' @param given List from `.match_layout()`.
#' @param shifts List from `.override_shifts()`, for attached nodes without a place.
#' @noRd
#' @keywords internal
.move_nodes <- function(nodes, given, shifts = list(x = 0, y = 0)) {
  owner <- if ("attached_to" %in% names(nodes)) nodes$attached_to else NA_character_
  owner <- dplyr::coalesce(owner, nodes$id)
  row <- match(owner, given$variables$id)
  first <- match(owner, nodes$id)
  dx <- given$variables$x[row] - nodes$x[first]
  dy <- given$variables$y[row] - nodes$y[first]
  nodes$x <- nodes$x + ifelse(is.na(dx), 0, dx) + shifts$x
  nodes$y <- nodes$y + ifelse(is.na(dy), 0, dy) + shifts$y

  row <- match(paste(owner, .node_op(nodes), sep = "\r"),
               paste(given$attached$id, given$attached$op, sep = "\r"))
  nodes$x <- dplyr::coalesce(given$attached$x[row], nodes$x)
  nodes$y <- dplyr::coalesce(given$attached$y[row], nodes$y)
  nodes
}

#' Edits of a layout list for `.js_edit_edges()`
#'
#' @param edits Tibble from `.match_layout()`.
#' @param latent Names of the latent variables.
#' @return List with one list per edge, without the missing values; `NULL` without edits.
#' @noRd
#' @keywords internal
.edits_data <- function(edits, latent) {
  if (nrow(edits) == 0L) return(NULL)
  lapply(seq_len(nrow(edits)), function(i) {
    edit <- as.list(edits[i, ])
    if (!is.na(edit$angle)) edit$angle <- .loop_angle(edit$angle, edit$from %in% latent)
    if (!edit$value_angle %in% c("along", NA)) edit$value_angle <- as.numeric(edit$value_angle)
    edit[!vapply(edit, is.na, logical(1))]
  })
}

#' JavaScript for the buttons: text boxes, arrows, selection, places, grid, diagram as SVG, layout as R code
#'
#' The grid itself is part of `.js_edit_nodes()`. It is off at first.
#'
#' The code contains the type of the layout, the positions of all variables (also those of other
#' groups), attached nodes that are not at their default place next to the variable (`net.lavDiagHome` of
#' `.js_override()`), the looks that were changed by hand, the edges that were edited, and the texts that replace
#' values (`net.lavDiagTexts`), with a column for the group if there are several, and the annotations (`net.lavDiagAnnotations()`). The third argument in
#' JavaScript has `type`, `placed`, the names of the
#' attached nodes whose place came from the argument `layout`, and `label`, the label of the group for
#' the name of the SVG file and the texts of edited values (empty with one group; with tabs, it is that of the shown group). In
#' `plot_cfa_mi()` it also has `both`, the names of the lines of modification indices whose parameter
#' is in the model too. They get the mark `[MI]` in the code, see `.match_layout()`.
#'
#' The buttons are in the bar of `.js_center()`, after *Center*.
#'
#' The text is selected and copied with the button "Copy". Where the browser does not allow a page
#' to write to the clipboard, the user copies the selected text.
#' @noRd
#' @keywords internal
.js_export <- function() {
  "function(el, x, data) {
    var graph = document.getElementById('graph' + el.id), net = graph.chart, home = net.lavDiagHome;
    // One of several diagrams
    if (data.label) net.lavDiagGroupNow = function() { return data.label; };

    function attached(node) {
      return node.attached_to + (node.shape === 'triangle' ? ' ~1' : ' ~~ ' + node.attached_to);
    }
    function offset(node) {
      var at = net.body.nodes[node.id], to = net.body.nodes[node.attached_to];
      return {x: at.x - to.x, y: at.y - to.y};
    }
    // R code
    function string(text) {
      return '\"' + String(text).replace(/\\\\/g, '\\\\\\\\').replace(/\"/g, '\\\\\"').replace(/\\n/g, '\\\\n')
        .replace(/\\t/g, '\\\\t') + '\"';
    }
    function number(value) {
      return value === undefined ? 'NA' : String(Math.round(value * 1000) / 1000 || 0);
    }
    function any(value) {
      return typeof value === 'string' ? string(value) : typeof value === 'boolean' ? String(value).toUpperCase() :
        number(value);
    }
    // Only the columns that have a value in at least one row
    function columns(names, rows) {
      return names.filter(function(name) {
        return rows.some(function(row) { return row[name] !== undefined; });
      }).map(function(name) { return column(name, rows.map(function(row) { return any(row[name]); })); });
    }
    function column(name, values) {
      var start = '    ' + name + ' = c(', indent = ' '.repeat(start.length), lines = [], line = start;
      values.forEach(function(value, i) {
        var item = value + (i < values.length - 1 ? ', ' : ')');
        if (line.length + item.length > 90 && line.trim() !== '' && i > 0) {
          lines.push(line.replace(/ +$/, ''));
          line = indent;
        }
        line += item;
      });
      return lines.concat(line).join('\\n');
    }
    function table(name, columns) {
      return '  ' + name + ' = data.frame(\\n' + columns.join(',\\n') + '\\n  )';
    }

    function code() {
      var nodes = [], edges = [], values = [], texts = net.lavDiagAnnotations('text'), arrows = net.lavDiagAnnotations('arrow'), edits = net.lavDiagEdits,
          looks = ['color', 'width', 'opacity', 'font_size', 'font_style', 'background', 'value_angle', 'value'];
      net.body.data.nodes.forEach(function(node) {
        if (node.annotation) return;
        var at = net.body.nodes[node.id], now = node.attached_to && offset(node), look = net.lavDiagLooks[node.id],
            isMoved = !now || data.placed.indexOf(attached(node)) >= 0 ||
              // More than what is rounded before a drawing
              Math.hypot(now.x - home[node.id].x, now.y - home[node.id].y) > 0.75;
        // At its default place, a residual or an intercept has no coordinates
        if (isMoved || look) nodes.push(Object.assign({}, look, {
          id: now ? attached(node) : node.id, x: isMoved ? at.x : undefined, y: isMoved ? at.y : undefined
        }));
      });
      Object.keys(edits).forEach(function(key) {
        var edit = edits[key], isIndex = JSON.parse(key)[3] === 'mi',
            row = {
              edge: net.lavDiagName(key), label: edit.label,
              curvature: edit.smooth &&
                edit.smooth.roundness * (edit.smooth.type === 'curvedCCW' ? -1 : 1),
              skew: edit.skew || undefined,
              angle: edit.angle === undefined ? undefined :
                (Math.round(edit.angle * 180 / Math.PI) % 360 + 360) % 360,
              from_angle: edit.from_angle, to_angle: edit.to_angle
            },
            same;
        looks.forEach(function(name) { row[name] = edit[name]; });
        if (isIndex && data.both.indexOf(row.edge) >= 0) row.edge += ' [MI]';
        same = edges.find(function(other) { return other.edge === row.edge; });
        // The loop and the residual of a variable that is exogenous in one group only
        if (same) {
          if (same.curvature === undefined) {
            same.curvature = row.curvature;
            same.skew = row.skew;
          }
          ['angle', 'label'].concat(looks).forEach(function(name) {
            if (same[name] === undefined) same[name] = row[name];
          });
        } else {
          edges.push(row);
        }
      });

      var parts = ['  type = ' + string(data.type)];
      nodes.forEach(function(node) {
        if (node.x !== undefined) node.x = Math.round(node.x);
        if (node.y !== undefined) node.y = Math.round(node.y);
      });
      parts.push(table('nodes', columns(['id', 'x', 'y', 'label', 'shape', 'width', 'height', 'font_size', 'font_color',
                                         'font_style', 'border_width', 'fill', 'border'], nodes)));
      if (edges.length) {
        parts.push(table('edges', columns(['edge', 'curvature', 'skew', 'label', 'angle', 'from_angle', 'to_angle']
          .concat(looks), edges)));
      }
      Object.keys(net.lavDiagTexts).forEach(function(group) {
        Object.keys(net.lavDiagTexts[group]).forEach(function(name) {
          values.push({edge: name, group: group || undefined, text: net.lavDiagTexts[group][name]});
        });
      });
      if (values.length) parts.push(table('values', columns(['edge', 'group', 'text'], values)));
      if (texts.length) {
        parts.push(table('texts', columns(['text', 'x', 'y', 'align', 'shape', 'width', 'height', 'font_size', 'font_color',
                                           'font_style', 'border_width', 'border', 'fill'], texts)));
      }
      if (arrows.length) {
        parts.push(table('arrows', columns(['from_text', 'from_x', 'from_y', 'to_x', 'to_y', 'curvature', 'color', 'width', 'opacity', 'line_type',
                                            'heads'], arrows)));
      }
      return '# Use it with: ' + (data.both ? 'plot_cfa_mi' : 'plot_cfa') +
        '(..., layout = my_layout)\\n' +
        'my_layout <- list(\\n' + parts.join(',\\n') + '\\n)\\n';
    }

    // Buttons and panel
    function make(tag, style) {
      var out = document.createElement(tag);
      out.style.cssText = style;
      return out;
    }
    function button(text) {
      var out = document.createElement('button');
      out.type = 'button';
      out.className = 'lavdiag-button';
      out.textContent = text;
      return out;
    }
    var bar = el.querySelector('.lavdiag-buttons'),
        add = button('Add text'), arrow = button('Add arrow'), all = button('Select all nodes'), places = button('Reset layout'), grid = button('Show grid: off'), save = button('SVG'), open = button('R code'),
        panel = make('div', 'display: none; position: absolute; right: 4px; z-index: 11; ' +
          'box-sizing: border-box; width: min(680px, calc(100% - 8px)); padding: 10px; background: #fff; ' +
          'border: 1px solid #999; border-radius: 4px; box-shadow: 0 2px 8px rgba(0, 0, 0, 0.3); ' +
          'flex-direction: column; gap: 8px;'),
        text = make('textarea', 'flex: 1 1 0; min-height: 0; resize: none; white-space: pre; ' +
          'font: 12px monospace;'),
        row = make('div', 'display: flex; gap: 8px; align-items: center; font: 13px sans-serif;'),
        copy = button('Copy'), close = button('Close'), status = make('span', 'color: #333;');
    add.title = 'Insert a text box';
    arrow.title = 'Insert an arrow that is not a part of the model';
    all.title = 'Select all variables, residuals and intercepts, to move, change or line them up together; a second click selects none';
    grid.title = 'Show a grid to which variables, lines, their ends and values snap when you move them; it is not saved';
    save.title = 'Save the diagram as an SVG file';
    open.title = 'Show the current layout as R code';
    open.setAttribute('aria-expanded', 'false');
    panel.setAttribute('role', 'dialog');
    panel.setAttribute('aria-label', 'Layout as R code');
    text.readOnly = true;
    text.setAttribute('aria-label', 'R code');
    status.setAttribute('role', 'status');
    [copy, close, status].forEach(function(item) { row.appendChild(item); });
    panel.appendChild(text);
    panel.appendChild(row);
    [add, arrow, all, places, grid, save, open].forEach(function(item) { bar.appendChild(item); });
    el.appendChild(panel);

    function toggle(show, keepsFocus) {
      // The code would not follow further changes
      if (show) net.lavDiagStopEditing();
      panel.style.display = show ? 'flex' : 'none';
      open.setAttribute('aria-expanded', String(show));
      status.textContent = '';
      if (show) {
        var top = bar.offsetTop + bar.offsetHeight + 4;
        panel.style.top = top + 'px';
        panel.style.height = 'min(380px, calc(100% - ' + (top + 8) + 'px))';
        text.value = code();
        text.focus();
        text.select();
        text.scrollTop = 0;
      } else if (!keepsFocus) {
        open.focus();
      }
    }
    function report(done) {
      status.textContent = done ? 'Copied' : 'Press Ctrl+C or Cmd+C to copy the selected text';
    }
    // For pages without access to the clipboard, e.g. opened from a file
    function copySelected() {
      text.focus();
      text.select();
      try {
        report(document.execCommand('copy'));
      } catch (error) {
        report(false);
      }
    }
    add.addEventListener('click', function() { net.lavDiagAdd('text'); });
    arrow.addEventListener('click', function() { net.lavDiagAdd('arrow'); });
    all.addEventListener('click', function() { net.lavDiagSelectAll(); });
    places.addEventListener('click', function() { net.lavDiagLayout.toggle(); });
    // The longer text
    if (places.offsetWidth) places.style.minWidth = places.offsetWidth + 'px';
    function showPlaces() {
      var state = net.lavDiagLayout.state(), text = state === 'undo' ? 'Undo reset' : 'Reset layout';
      places.disabled = state === 'same';
      if (places.textContent === text && places.title) return;
      places.textContent = text;
      places.title = state === 'undo' ? 'Back to the arrangement before the reset' :
        'Variables and lines back to the arrangement in which the diagram was drawn; looks, edited values, text boxes and arrows stay';
    }
    showPlaces();
    net.on('afterDrawing', function() { if (!net.lavDiagSaving) showPlaces(); });
    grid.addEventListener('click', function() {
      net.lavDiagGrid = !net.lavDiagGrid;
      grid.textContent = 'Show grid: ' + (net.lavDiagGrid ? 'on' : 'off');
      net.redraw();
    });
    // Covers the elements that are to be changed
    net.lavDiagHideCode = function() { if (panel.style.display !== 'none') toggle(false, true); };
    save.addEventListener('click', function() {
      var title = document.getElementById('title' + el.id).textContent,
          tab = el.querySelector('.lavdiag-tabs button[aria-selected=true]'),
          group = (tab ? tab.textContent : data.label).replace(/[^\\p{L}\\p{N}._-]+/gu, '_'),
          link = document.createElement('a'),
          url = URL.createObjectURL(new Blob([net.lavDiagSVG(title)], {type: 'image/svg+xml'}));
      link.href = url;
      link.download = 'plot_cfa' + (group ? '_' + group : '') + '.svg';
      document.body.appendChild(link);
      link.click();
      document.body.removeChild(link);
      setTimeout(function() { URL.revokeObjectURL(url); }, 10000);
    });
    open.addEventListener('click', function() { toggle(panel.style.display === 'none'); });
    close.addEventListener('click', function() { toggle(false); });
    panel.addEventListener('keydown', function(event) {
      event.stopPropagation();
      if (event.key === 'Escape') toggle(false);
    });
    copy.addEventListener('click', function() {
      if (navigator.clipboard && navigator.clipboard.writeText) {
        navigator.clipboard.writeText(text.value).then(function() { report(true); }, copySelected);
      } else {
        copySelected();
      }
    });
  }"
}
