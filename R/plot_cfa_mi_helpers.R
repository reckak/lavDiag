# plot_cfa_mi(): the modification indices as additional lines of the diagram of plot_cfa().
#
# The lines are edges with the column `layer` = "mi". Everything that depends on the shown statistic
# is in the edges twice (`mi_width`, `epc_width`, `mi_label`, `epc_label`), so that the browser can
# switch without R. The lines of the model have `layer` = "model"; hidden helper edges have none.
# The view of the equality constraints is in plot_cfa_mi_constraints.R.

# Values ---------------------------------------------------------------------------------------

#' Which rows of a table of modification indices belong to two different variables?
#' @param tab Tibble from [modification_indices()].
#' @return Logical vector.
#' @keywords internal
#' @noRd
.mi_is_line <- function(tab) tab$op %in% c("=~", "<~", "~", "~~") & tab$lhs != tab$rhs

#' What plot_cfa_mi() adds to the diagram
#'
#' An index that is numerically zero (see `.mi_epc_se()`) gets no line. The widths of each statistic
#' are on one scale for all groups.
#' @param tab Tibble from [modification_indices()].
#' @param y,op,p_adjust,level,alpha Arguments of [plot_cfa_mi()].
#' @param constraints Result of `.mi_constraints()`, or `NULL`. Without it, a table without a line is
#'   an error.
#' @return List with
#'   - `table`: `tab`, and `constraints`;
#'   - `lines`: one row per line, the weakest index first, with `lhs`, `op`, `rhs`, `group` (label),
#'     `significant` (`NA` without tests) and the columns of the edges that do not depend on the
#'     diagram; `NULL` without a line;
#'   - `data`: for `.js_mi()`: `y`, `tests` (are there any?) and `caption` (HTML).
#' @keywords internal
#' @noRd
.mi_layer <- function(tab, y, op, p_adjust, level, alpha, constraints = NULL) {
  index <- if (.mi_plot_scaled(tab)) tab$mi_scaled else tab$mi
  significant <- rep_len(unname(.plot_significant(tab$p_adjusted, alpha)), nrow(tab))
  drawn <- .mi_is_line(tab) & is.finite(index) & index > .Machine$double.eps
  if (!any(drawn)) {
    if (is.null(constraints)) {
      rlang::abort(paste0(
        "There is nothing to plot: no modification index of this table can be drawn as a line ",
        "between two variables. Use modification_indices() for the table."
      ))
    }
    text <- paste(c("No modification index can be drawn as a line between two variables",
                    .mi_not_drawn(tab, index, significant, drawn)), collapse = ". ")
    return(list(table = tab, constraints = constraints, lines = NULL,
                data = list(y = y, tests = FALSE, caption = .escape_html(text))))
  }

  shown   <- tab[drawn, ]
  tooltip <- .mi_tooltip(shown, p_adjust, level, labels = NULL, multi_group = "group" %in% names(tab))
  yes     <- significant[drawn] %in% "Yes"
  width   <- function(x) if (any(is.finite(x))) .rescale(x, c(1, 5)) else rep(NA_real_, length(x))
  lines <- tibble::tibble(
    shown[c("lhs", "op", "rhs", intersect("group", names(tab)))],
    significant = significant[drawn] == "Yes",
    title       = as.character(tooltip),
    mi_width    = width(index[drawn]),
    epc_width   = width(abs(shown$sepc_all)),
    mi_label    = ifelse(yes, .fnum(index[drawn]), NA_character_),
    epc_label   = ifelse(yes, .fnum(shown$sepc_all), NA_character_),
    `color.color`   = unname(.sign_colours[ifelse(shown$epc < 0, "Negative", "Positive")]),
    # Without tests, no line is more certain than another one
    `color.opacity` = ifelse(is.na(significant[drawn]), 0.5, ifelse(yes, 1, 0.2))
  )
  list(
    table = tab,
    constraints = constraints,
    lines = lines[order(index[drawn]), ],
    data  = list(
      y = y, tests = !all(is.na(significant)),
      caption = .mi_layer_caption(tab, index, significant, drawn, tooltip, op, p_adjust, alpha)
    )
  )
}

#' Text below the diagram of plot_cfa_mi()
#' @inheritParams .mi_layer
#' @param index,significant,drawn Vectors with one element per row of `tab`: the tested index,
#'   the result of `.plot_significant()`, and whether the row has a line.
#' @param tooltip Result of `.mi_tooltip()`.
#' @return HTML, one line per topic. Names of variables and groups are escaped.
#' @keywords internal
#' @noRd
.mi_layer_caption <- function(tab, index, significant, drawn, tooltip, op, p_adjust, alpha) {
  tests <- .plot_points_caption(
    significant[drawn], tab$p_value, tab[["group"]], p_adjust, alpha, marks = .mi_marks
  )
  .mi_caption_html(
    paste0("Added lines: ", .mi_sign_html("Positive"), ", ", .mi_sign_html("Negative"),
           " expected change (EPC) of a fixed parameter if it were free", .mi_op_text(op),
           ". Width and value: MI = ", if (.mi_plot_scaled(tab)) "scaled ",
           "modification index, Std. EPC = standardized change"),
    tests %||% .mi_no_tests,
    .mi_not_drawn(tab, index, significant, drawn),
    .tooltip_glossary(tooltip, p_adjust)
  )
}

# Lines that are significant and lines that are not
.mi_marks <- c(Yes = "Opaque lines with a value", No = "Pale lines")

#' A short line in the color of a sign, with its name
#' @param sign `"Positive"` or `"Negative"`.
#' @param name Text after the line.
#' @return HTML.
#' @keywords internal
#' @noRd
.mi_sign_html <- function(sign, name = tolower(sign)) {
  paste0("<b style=\"color:", .sign_colours[[sign]], "\">\u2501\u2501</b> ", name)
}

#' HTML of a text below the diagram
#' @param about What the lines show, HTML.
#' @param tests,absent,glossary Plain text about the tests, about what is significant but not drawn
#'   (`NULL` for nothing), and about the abbreviations.
#' @return Single string with three lines.
#' @keywords internal
#' @noRd
.mi_caption_html <- function(about, tests, absent, glossary) {
  italic <- function(x, pattern) gsub(paste0("(", pattern, ")"), "<i>\\1</i>", x, perl = TRUE)
  paste(c(
    about,
    # "<" of the text is escaped after the search for the italic p
    paste(c(gsub("< ", "&lt; ", italic(tests, .caption_italic), fixed = TRUE),
            if (!is.null(absent)) .escape_html(absent)), collapse = ". "),
    italic(.escape_html(glossary), .symbol_italic)
  ), collapse = "<br>")
}

#' Which significant modification indices have no line?
#' @inheritParams .mi_layer_caption
#' @return Plain text for the caption, or `NULL` if there are none.
#' @keywords internal
#' @noRd
.mi_not_drawn <- function(tab, index, significant, drawn) {
  missing <- which(!drawn & significant %in% "Yes")
  if (length(missing) == 0L) return(NULL)
  items <- paste0(trimws(paste(tab$lhs, tab$op, tab$rhs)), " (MI = ", .fnum(index), ")")[missing]
  group <- tab[["group"]]
  if (!is.null(group)) {
    by_group <- split(items, factor(group[missing], unique(group[missing])))
    items <- paste0(names(by_group), ": ", vapply(by_group, toString, ""))
  }
  paste0("Significant, but not drawn as a line: ", paste(items, collapse = "; "))
}

#' Which parameters did `op` select?
#' @param op Argument of [plot_cfa_mi()].
#' @return Second half of a sentence, or `""` if `op` leaves out nothing.
#' @keywords internal
#' @noRd
.mi_op_text <- function(op) {
  # The words of the help of modification_indices(), in the order of .mi_operators
  kinds <- c("=~" = "loadings", "~~" = "covariances", "~" = "regressions", "~1" = "intercepts",
             "|" = "thresholds", "~*~" = "response scales")
  chosen <- .mi_operators[.mi_operators %in% op]
  if (is.null(op) || length(chosen) == length(.mi_operators)) return("")
  paste0("; only ", .and_list(paste0(kinds[chosen], " (", chosen, ")")), " are included")
}

# Edges ----------------------------------------------------------------------------------------

#' Edges of the modification indices
#'
#' Directions are those of `.plot_cfa()`. Arcs are set by `.set_curvature()`, so they lie on the same
#' side as those of the model; outside the tree, covariances without a given curvature are flat arcs.
#' Several lines between the same two nodes are then bent apart (`.mi_bends()`).
#' @param lines Table from `.mi_layer()`.
#' @param nodes,edges Nodes and edges of the model after `.add_parts()`, at their default places.
#' @param coords,latent,curvature,tree See `.set_curvature()`.
#' @param group_labels Labels of the groups; the nodes have their numbers.
#' @return Tibble of edges; variables that a group does not have get none.
#' @keywords internal
#' @noRd
.mi_edges <- function(lines, nodes, edges, coords, latent, curvature, tree, group_labels) {
  against <- lines$op %in% c("~", "<~")
  is_cov  <- lines$op == "~~"
  out <- tibble::tibble(
    from   = ifelse(against, lines$rhs, lines$lhs),
    to     = ifelse(against, lines$lhs, lines$rhs),
    group  = if ("group" %in% names(lines)) match(lines$group, group_labels) else 1L,
    arrows = ifelse(is_cov, "to;from", "to"),
    dashes = is_cov,
    length = ifelse(lines$op == "=~", 150L, 50L),
    layer  = "mi",
    # The values of the loadings of the model are all at half the height, where they would be covered
    label_at = ifelse(is_cov, 0.5, 0.7),
    lines[setdiff(names(lines), c("lhs", "rhs", "group"))]
  )

  # Nodes at the ends: covariances connect the residuals, where there are any, as in .add_parts()
  key   <- function(group, id) paste(group, id, sep = "\r")
  own   <- key(nodes$group, nodes$id)
  attached <- nodes[["attached_to"]] %||% rep(NA, nrow(nodes))
  # Triangles are the intercepts, residuals can have any other shape
  owner <- ifelse(is.na(attached) | nodes$shape == "triangle", NA, key(nodes$group, attached))
  at <- function(id) {
    residual <- match(key(out$group, id), owner)
    dplyr::coalesce(ifelse(out$dashes, residual, NA), match(key(out$group, id), own))
  }
  from <- at(out$from)
  to   <- at(out$to)
  here <- !is.na(from) & !is.na(to)
  out  <- out[here, ]
  start <- nodes[from[here], c("id", "x", "y")]
  end   <- nodes[to[here], c("id", "x", "y")]

  given <- !is.na(curvature)
  if (!tree) curvature[!given] <- 0.2
  out  <- .set_curvature(out, coords, latent, curvature, tree, start = start, end = end,
                         beyond = .beyond_ends(out, coords, out$from != start$id, out$to != end$id))
  bend <- .edge_bends(out, start, end)
  if (tree) {
    both  <- out$from %in% latent & out$to %in% latent
    free  <- !given[ifelse(both, "factors", "residuals")] & out$from == start$id & out$to == end$id
    beside <- bend != 0 & free & abs(start$x - end$x) < 1e-6
    beyond <- coords$beyond[match(out$from, coords$id)][beside]
    bend[beside] <- .mi_clear_boxes(bend[beside], abs(start$y - end$y)[beside], both[beside], beyond)
  }

  out$from <- start$id
  out$to   <- end$id
  model <- edges[!edges$hidden & edges$from != edges$to, ]
  ends  <- function(id) nodes[match(key(model$group, id), own), c("x", "y")]
  model$bend <- .edge_bends(model, ends(model$from), ends(model$to))
  bend <- .mi_bends(out, bend, out$smooth.type == "curvedCW", model)
  out$smooth.enabled   <- bend != 0
  out$smooth.type      <- ifelse(bend < 0, "curvedCCW", "curvedCW")
  out$smooth.roundness <- abs(bend)
  out
}

#' Curvature of edges, positive for `curvedCW`
#'
#' For the curve `diagonalCross` of vis.js, it is that of an arc of the same height: its control point
#' lies half of the longer side of the rectangle between the nodes away from the start, in both
#' directions.
#' @param edges Edges with the columns of `.set_curvature()` or with `smooth`.
#' @param a,b Coordinates (`x`, `y`) of their ends.
#' @return Numeric vector.
#' @keywords internal
#' @noRd
.edge_bends <- function(edges, a, b) {
  if ("smooth.enabled" %in% names(edges)) {
    enabled <- edges$smooth.enabled
    bend  <- edges$smooth.roundness * ifelse(edges$smooth.type == "curvedCCW", -1, 1)
    cross <- enabled & edges$smooth.type == "diagonalCross"
  } else {
    enabled <- cross <- edges$smooth
    bend <- rep(0, nrow(edges))
  }
  dx <- b$x - a$x
  dy <- b$y - a$y
  out  <- pmax(abs(dx), abs(dy)) / 2
  side <- ifelse(dx < 0, -out, out) * dy - ifelse(dy <= 0, -out, out) * dx
  bend[cross] <- .bend_for((side / (dx^2 + dy^2))[cross])
  ifelse(enabled, bend, 0)
}

#' Curvature for a height of the control point, the inverse of `.bend_height()`
#' @param height Numeric vector.
#' @keywords internal
#' @noRd
.bend_for <- function(height) {
  bend <- seq(-1, 1, by = 0.01)
  if (length(height) == 0L) return(numeric())
  ifelse(abs(height) > 1, height, stats::approx(.bend_height(bend), bend, xout = height)$y)
}

#' More curvature for arcs beside a column of boxes
#'
#' In a tree from left to right, the rows are columns, and an arc of the usual curvature would run
#' behind the wide boxes. The tree makes room for the arcs of the model, but the indices must not move
#' the nodes.
#' @param bend Curvatures.
#' @param distance Distances between the ends.
#' @param latent Are the ends latent variables?
#' @param beyond How much wider than usual the nodes of the column are, on one side.
#' @keywords internal
#' @noRd
.mi_clear_boxes <- function(bend, distance, latent, beyond) {
  # Half the usual width of the node and some space; the arc reaches half the height of its control point
  out <- ifelse(latent, .node_defaults$latent$half[1], .node_defaults$observed$half[1]) + 12
  clear <- pmin(0.9, .bend_for(pmin(1, 2 * out / distance)))
  wide  <- which(beyond > 0)
  clear[wide] <- .bend_higher(clear, beyond, distance)[wide]
  sign(bend) * pmax(abs(bend), clear)
}

#' Curvatures with which no two lines between the same two nodes coincide
#'
#' In a model with regressions, `y ~ x`, `x ~ y` and `y ~~ x` can have an index at the same time, and
#' a fixed parameter has a line of the model too. The lines of the model keep their curvature. Every
#' other line takes the free curvature that is closest to its own one: arcs first further out on
#' their side, straight lines on both sides, up to the curvature 1 unless the user asked for more. The
#' result is the same in all groups.
#' @param edges Edges of the indices, with the nodes at which they end; the most important ones last.
#' @param bend Their curvatures.
#' @param cw Side of a straight line that is bent first: that of `curvedCW`?
#' @param model Edges of the model with the column `bend`.
#' @return Curvatures of `edges`, at least 0.15 apart from each other and from those of the model, as
#'   seen from the same node.
#' @keywords internal
#' @noRd
.mi_bends <- function(edges, bend, cw, model) {
  pair <- function(d) paste(pmin(d$from, d$to), pmax(d$from, d$to), sep = "\r")
  # Seen from the other end, a curve lies on the other side
  turn  <- function(d) ifelse(d$from <= d$to, 1, -1)
  taken <- split(model$bend * turn(model), pair(model))

  turns <- turn(edges)
  pairs <- pair(edges)
  line  <- paste(edges$from, edges$op, edges$to, sep = "\r")
  first <- rev(which(!duplicated(line, fromLast = TRUE)))
  chosen <- stats::setNames(numeric(length(first)), line[first])
  for (i in first) {
    side <- if (bend[i] == 0) c(-1, 1)[cw[i] + 1L] else sign(bend[i])
    more <- 0.2 * seq_len(10)
    limit <- if (abs(bend[i]) > 1) Inf else 1
    candidates <- if (bend[i] == 0) {
      as.vector(rbind(side * more, -side * more))
    } else {
      c(bend[i] + side * more, bend[i] - side * more)
    }
    candidates <- c(bend[i], candidates[abs(candidates) <= limit])
    used <- taken[[pairs[i]]]
    gap  <- vapply(candidates * turns[i], function(b) min(abs(b - used), Inf), numeric(1))
    best <- if (any(gap >= 0.15)) which(gap >= 0.15)[1] else which.max(gap)
    chosen[[line[i]]] <- candidates[best]
    taken[[pairs[i]]] <- c(used, candidates[best] * turns[i])
  }
  unname(chosen[line])
}

#' Add the edges of the modification indices to those of the model
#'
#' The order is that of the drawing: pale lines first, then the model, then the significant ones.
#' @param edges Edges of the model with their colours, if any.
#' @param lines Result of `.mi_edges()`, or `NULL` without a line.
#' @param y Statistic that is shown first.
#' @return Edges with the column `layer`.
#' @keywords internal
#' @noRd
.mi_add_edges <- function(edges, lines, y) {
  edges$layer <- ifelse(edges$hidden, NA, "model")
  if (!"color.color" %in% names(edges)) edges$`color.color` <- "#000000"
  if ("smooth" %in% names(edges)) {
    # The same curves as with the settings of .vis_network(), but written out for each edge
    edges$smooth.enabled   <- edges$smooth
    edges$smooth.type      <- "diagonalCross"
    edges$smooth.roundness <- 0.5
    edges$smooth <- NULL
  }
  if (is.null(lines)) return(edges)
  width <- lines[[paste0(y, "_width")]]
  lines$hidden <- is.na(width)
  lines$width  <- dplyr::coalesce(width, 1)
  lines$label  <- lines[[paste0(y, "_label")]]
  top <- lines$significant %in% TRUE
  dplyr::bind_rows(lines[!top, ], edges, lines[top, ])
}

#' Names of the lines whose parameter is in the model too
#' @param lines Table from `.mi_layer()`.
#' @param pe Table of `parameter_estimates()`.
#' @return Character vector such as `"f =~ x2"`, in the order of `lines`.
#' @keywords internal
#' @noRd
.mi_in_model <- function(lines, pe) {
  name  <- paste(lines$lhs, lines$op, lines$rhs)
  known <- c(paste(pe$lhs, pe$op, pe$rhs), paste(pe$rhs, pe$op, pe$lhs)[pe$op == "~~"])
  unique(name[name %in% known])
}

# Browser --------------------------------------------------------------------------------------

#' JavaScript for the controls and the caption of plot_cfa_mi()
#'
#' The controls have a row of their own above the diagram, below the tabs of the groups, and the
#' caption one below it, so they cover nothing. The third argument in JavaScript is `data` of
#' `.mi_layer()`.
#'
#' `net.lavDiagShown()` gives the data of an edge what follows from the state of the controls: whether
#' it is hidden, and for a line of an index its width and value. `.js_tabs()` calls it for the edges
#' of another group. Nothing else of an edge changes, so positions, zoom and edits with the mouse stay.
#' `.js_fit_arcs()` gets the lines of all states through `net.lavDiagGroups`, so that nothing is cut
#' off after a change. vis.js ignores hidden edges when it looks for what is under the pointer. It
#' keeps a value once it is set, so a line must have a value with both statistics or with none, and
#' `update()` removes the old value where the new one is empty.
#'
#' The view of the equality constraints exists if `data` has `constraints` (`.mi_add_constraints()`).
#' It changes width, value, tooltip and color of the lines of the model, which are kept in the
#' data of the edge as `lavDiagModel`. The heading above the diagram names the kind of the estimates, so it
#' changes too, through the titles of the groups that `.js_tabs()` shows. The texts of both kinds of views
#' lie on top of each other and only one is visible. The height of the diagram, and with it the zoom,
#' is then the same in all views.
#' @noRd
#' @keywords internal
.js_mi <- function() {
  "function(el, x, data) {
    var graph = document.getElementById('graph' + el.id),
        main = document.getElementById('maindiv' + el.id), net = graph.chart,
        equal = data.constraints, hasIndex = !equal || equal.index,
        state = {view: hasIndex ? 'both' : 'equal', y: data.y, weak: true};

    // Look of a line of the model with and without the results of the equality constraints
    function modelLine(edge) {
      var own = edge.lavDiagModel || {width: edge.width, label: edge.label || '', title: edge.title,
                                      color: edge.color},
          out = {lavDiagModel: own};
      if (state.view !== 'equal') return Object.assign(out, own);
      if (typeof edge.ct_width === 'number') {
        return Object.assign(out, {width: edge.ct_width, label: edge.ct_label || '', title: edge.ct_title,
                                   color: {color: edge.ct_color, opacity: edge.ct_opacity}});
      }
      return Object.assign(out, {width: 1, label: '', title: own.title,
                                 color: {color: '#DADADA', opacity: 1}});
    }
    net.lavDiagShown = function(edge) {
      var out = Object.assign({}, edge), width = edge[state.y + '_width'];
      if (edge.layer === 'model') {
        out.hidden = state.view === 'mi' ||
          state.view === 'equal' && !state.weak && edge.ct_significant === false;
        if (equal) Object.assign(out, modelLine(edge));
      } else if (edge.layer === 'mi') {
        out.hidden = state.view === 'model' || state.view === 'equal' || typeof width !== 'number' ||
          !state.weak && edge.significant === false;
        if (typeof width === 'number') out.width = width;
        if (edge[state.y + '_label']) out.label = edge[state.y + '_label'];
      }
      return out;
    };
    // A residual or intercept gets the tooltip of its line, which is the same in the other views.
    // visNetwork has filled its box with the title of the node before this runs.
    if (equal) net.on('showPopup', function(id) {
      var node = net.body.data.nodes.get(id), line = node && node.attached_to &&
            net.body.data.edges.get().find(function(edge) {
              return edge.layer === 'model' && edge.from === node.id && edge.to === node.attached_to;
            });
      if (line) Array.from(graph.children).forEach(function(child) {
        if (child.style.position === 'fixed') child.innerHTML = line.title;
      });
    });

    // The objects that .js_tabs() reads, or one for a single diagram
    var heading = document.getElementById('title' + el.id),
        titled = net.lavDiagGroups || [{title: heading.textContent}];
    titled.forEach(function(group) {
      group.own = group.title;
      group.equal = group.title.replace(/^(Raw estimates|Standardized \\(std\\.(all|lv)\\))/,
                                        'Expected minus common estimate');
    });
    function setTitle() {
      var shown = titled.find(function(group) { return group.title === heading.textContent; });
      titled.forEach(function(group) {
        group.title = state.view === 'equal' ? group.equal : group.own;
      });
      heading.textContent = shown.title;
    }
    net.lavDiagGroups = (net.lavDiagGroups || [{edges: net.body.data.edges.get()}]).map(function(group) {
      return {edges: group.edges.map(function(edge) {
        return Object.assign({}, edge, {hidden: !edge.layer});
      })};
    });
    function update() {
      var edges = net.body.data.edges;
      // Ends the highlighting of a clicked node, as in .js_tabs()
      graph.myclick({nodes: []});
      net.unselectAll();
      net.body.emitter.emit('hidePopup');
      var shown = edges.get().map(net.lavDiagShown);
      // vis.js would keep the old value
      shown.forEach(function(edge) {
        if (edge.label === '') net.body.edges[edge.id].options.label = undefined;
      });
      edges.update(shown);
      if (equal) setTitle();
      mark();
    }

    // Controls
    var row = document.createElement('div'), style = document.createElement('style'),
        caption = document.createElement('div'), choices = [];
    row.className = 'lavdiag-mi';
    style.textContent = '.lavdiag-mi {display: flex; flex-wrap: wrap; flex: none; gap: 4px 14px; ' +
      'align-items: center; margin: 2px 4px 6px 2px; font: 13px sans-serif; color: #333;} ' +
      '.lavdiag-mi [role=group] {display: flex; align-items: center;} ' +
      '.lavdiag-mi [role=group] span {margin-right: 6px;} ' +
      '.lavdiag-mi [role=group] button {font: 13px sans-serif; color: #333; background: #f2f2f2; ' +
      'border: 1px solid #999; padding: 4px 10px; margin: 0 0 0 -1px; cursor: pointer;} ' +
      '.lavdiag-mi [role=group] button:first-of-type {border-radius: 4px 0 0 4px; margin: 0;} ' +
      '.lavdiag-mi [role=group] button:last-of-type {border-radius: 0 4px 4px 0;} ' +
      '.lavdiag-mi [role=group] button:only-of-type {border-radius: 4px;} ' +
      '.lavdiag-mi [role=group] button[aria-pressed=true] {color: #000; background: #fff; ' +
      'box-shadow: inset 0 -3px 0 #2b7ce9;} ' +
      '.lavdiag-mi [role=group] button:disabled {color: #999; cursor: default; box-shadow: none;} ' +
      '.lavdiag-mi button:focus-visible {outline: 3px solid #2b7ce9; outline-offset: 1px; z-index: 1;}';
    function group(name) {
      var out = document.createElement('div');
      out.setAttribute('role', 'group');
      out.setAttribute('aria-label', name);
      row.appendChild(out);
      return out;
    }
    function button(parent, text, title, click) {
      var out = document.createElement('button');
      out.type = 'button';
      out.textContent = text;
      out.title = title;
      out.addEventListener('click', click);
      parent.appendChild(out);
      return out;
    }
    // Buttons of which one is pressed
    function choice(name, key, values) {
      var parent = group(name), label = document.createElement('span');
      label.textContent = name + ':';
      parent.appendChild(label);
      values.forEach(function(value) {
        choices.push({key: key, value: value[0], button: button(parent, value[1], value[2], function() {
          if (state[key] === value[0]) return;
          state[key] = value[0];
          update();
        })});
      });
    }
    choice('Show', 'view', [['model', 'Model', 'Only the lines of the model']].concat(hasIndex ? [
      ['both', 'Model + MI', 'The model and the modification indices'],
      ['mi', 'MI', 'Only the modification indices']
    ] : [], equal ? [
      ['equal', 'Constraints', 'Expected values of equal parameters minus their common estimate']
    ] : []));
    if (hasIndex) choice('Width and value', 'y', [
      ['mi', 'MI', 'Modification index'],
      ['epc', 'Std. EPC', 'Standardized expected parameter change']
    ]);
    var weak = (data.tests || equal && equal.tests) && button(group('Significance'), '', '', function() {
      state.weak = !state.weak;
      update();
    });
    function mark() {
      choices.forEach(function(item) {
        item.button.setAttribute('aria-pressed', String(state[item.key] === item.value));
        if (item.key === 'y') item.button.disabled = state.view === 'model' || state.view === 'equal';
      });
      Array.from(caption.children).forEach(function(part) {
        if (part.dataset.view) {
          part.style.visibility = (part.dataset.view === 'equal') === (state.view === 'equal') ?
            'visible' : 'hidden';
        }
      });
      if (!weak) return;
      weak.textContent = 'Nonsignificant: ' + (state.weak ? 'shown' : 'hidden');
      weak.title = (state.weak ? 'Hide' : 'Show') + ' the ' +
        (state.view === 'equal' ? 'constraints' : 'indices') + ' that are not significant';
      weak.disabled = state.view === 'model' || !(state.view === 'equal' ? equal.tests : data.tests);
    }

    caption.className = 'lavdiag-caption';
    caption.style.cssText = 'flex: none; max-height: 35%; overflow: auto; margin: 6px 4px 2px 4px; ' +
      'font: 12px/1.35 sans-serif; color: #333;';
    // Names are escaped in R
    if (equal) {
      caption.style.display = 'grid';
      [['index', data.caption], ['equal', equal.caption]].forEach(function(text) {
        var part = document.createElement('div');
        part.dataset.view = text[0];
        part.style.gridArea = '1 / 1';
        part.innerHTML = text[1];
        caption.appendChild(part);
      });
    } else {
      caption.innerHTML = data.caption;
    }
    if (state.view === 'equal') update(); else mark();

    // The graph gets the height that is left, as in .js_tabs()
    el.insertBefore(row, main);
    el.insertBefore(style, row);
    el.insertBefore(caption, main.nextSibling);
    el.style.display = 'flex';
    el.style.flexDirection = 'column';
    main.style.flex = '1 1 0';
    main.style.minHeight = '0';
    main.style.height = 'auto';
    // vis.js notices the new height only later and would keep the view of the old one. The buttons of
    // .js_export() can add a line to the row of the controls, so this waits for them.
    setTimeout(function() {
      net.canvas.setSize();
      net.fit();
    }, 0);
  }"
}
