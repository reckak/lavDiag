#' Variables that the model of each group contains
#'
#' With the syntax `group: 1`, `group: 2` the groups can have different variables.
#' @param ids Names of all variables of the model.
#' @return Data frame with `group` and `id`.
#' @noRd
#' @keywords internal
.group_variables <- function(fit, ids) {
  pt <- lavaan::parTable(fit)
  pt <- pt[pt$group > 0L & !pt$op %in% c("==", "<", ">", ":="), ]
  out <- unique(data.frame(group = rep(pt$group, 2L), id = c(pt$lhs, pt$rhs)))
  out[out$id %in% ids, ]
}

#' One widget for all groups, with a tab for each group
#'
#' The widget starts with the first group. It contains the nodes of all groups; those that are
#' not in the shown group are hidden, so they keep a position and move with their variable.
#' @param nodes,edges Lists with one data frame per group.
#' @param titles,labels Title of the diagram and label of the tab for each group.
#' @param edits,values,grid See `.vis_network()`.
#' @noRd
#' @keywords internal
.vis_tabs <- function(nodes, edges, titles, labels, edits = NULL, values = .check_value_look("plain", 1, 0),
                      grid = c(step = 25, major = 4)) {
  all_nodes <- dplyr::bind_rows(nodes)
  all_nodes <- all_nodes[!duplicated(all_nodes$id), ]
  all_nodes$hidden <- !all_nodes$id %in% nodes[[1]]$id

  # I() keeps columns with one row as arrays in JSON
  columns <- function(d) lapply(as.list(d), I)
  data <- lapply(seq_along(nodes), function(g) {
    list(label = labels[g], title = titles[g],
         nodes = columns(nodes[[g]]), edges = columns(edges[[g]]))
  })
  .vis_network(all_nodes, edges[[1]], titles[1], fit_arcs = TRUE, edits = edits, values = values, grid = grid) |>
    htmlwidgets::onRender(.js_tabs(), data = data)
}

#' JavaScript for the tabs of the groups
#'
#' Switching replaces the edges and the group-specific columns of the nodes. Positions are those
#' in the network at this moment, also of hidden nodes, so all groups share what was moved with
#' the mouse. vis.js cuts the decimals of positions that it reads from the data; therefore they
#' are set again after the update. Zoom and pan are not touched.
#'
#' Labels of groups are inserted as text, never as HTML. `net.lavDiagGroups` tells
#' `.js_fit_arcs()` the arcs and loops of all groups.
#' @noRd
#' @keywords internal
.js_tabs <- function() {
  "function(el, x, data) {
    var graph = document.getElementById('graph' + el.id),
        title = document.getElementById('title' + el.id),
        main = document.getElementById('maindiv' + el.id),
        net = graph.chart, active = 0;

    // Columns to one object per row; 'font.size' becomes font: {size: }
    function rows(columns) {
      var names = Object.keys(columns), out = [];
      for (var i = 0; i < columns[names[0]].length; i++) {
        var row = {};
        names.forEach(function(name) {
          var value = columns[name][i], path = name.split('.'), at = row;
          if (value === null || value === undefined) return;
          path.slice(0, -1).forEach(function(key) { at = at[key] = at[key] || {}; });
          at[path[path.length - 1]] = value;
        });
        out.push(row);
      }
      return out;
    }
    var groups = data.map(function(group) {
      var nodes = {};
      rows(group.nodes).forEach(function(node) { nodes[node.id] = node; });
      return {label: group.label, title: group.title, nodes: nodes, edges: rows(group.edges)};
    });
    net.lavDiagGroups = groups;
    // For the values that were edited by hand
    net.lavDiagHasTabs = true;
    net.lavDiagGroupNow = function() { return groups[active].label; };

    function show(index) {
      if (index === active) return;
      active = index;
      net.lavDiagCalm();
      net.body.emitter.emit('hidePopup');
      net.lavDiagDrag = null;

      var nodes = net.body.data.nodes, edges = net.body.data.edges, at = net.body.nodes,
          group = groups[index], place = {};
      nodes.getIds().forEach(function(id) { place[id] = {x: at[id].x, y: at[id].y}; });
      edges.clear();
      // With what was changed by hand and the state of the controls of .js_mi()
      net.lavDiagSetNodes(nodes.getIds().filter(function(id) { return !net.lavDiagIsAnnotation(id); }).map(function(id) {
        return Object.assign({}, net.lavDiagNode(group.nodes[id] || {id: id}), place[id], {hidden: !group.nodes[id]});
      }));
      edges.add(group.edges.map(net.lavDiagLine));
      Object.keys(place).forEach(function(id) {
        at[id].x = place[id].x;
        at[id].y = place[id].y;
      });
      net.redraw();
      mark();
    }

    // Tabs
    var bar = document.createElement('div'), style = document.createElement('style');
    bar.className = 'lavdiag-tabs';
    bar.setAttribute('role', 'tablist');
    bar.setAttribute('aria-label', 'Groups');
    style.textContent = '.lavdiag-tabs {display: flex; flex-wrap: wrap; flex: none; gap: 4px; ' +
      'border-bottom: 1px solid #999; margin-bottom: 6px;} ' +
      '.lavdiag-tabs button {font: 14px sans-serif; color: #333; background: #f2f2f2; ' +
      'border: 1px solid #999; border-bottom: none; border-radius: 4px 4px 0 0; ' +
      'padding: 5px 12px; margin: 3px 0 0 0; cursor: pointer;} ' +
      '.lavdiag-tabs button[aria-selected=true] {font-weight: bold; color: #000; ' +
      'background: #fff; box-shadow: inset 0 3px 0 #2b7ce9;} ' +
      '.lavdiag-tabs button:focus-visible {outline: 3px solid #2b7ce9; outline-offset: 1px;}';
    var tabs = groups.map(function(group, index) {
      var tab = document.createElement('button');
      tab.type = 'button';
      tab.id = el.id + '-tab-' + index;
      tab.textContent = group.label;
      tab.setAttribute('role', 'tab');
      tab.setAttribute('aria-controls', graph.id);
      tab.addEventListener('click', function() { show(index); });
      bar.appendChild(tab);
      return tab;
    });
    bar.addEventListener('keydown', function(event) {
      var last = tabs.length - 1, to = {
        ArrowRight: active === last ? 0 : active + 1,
        ArrowLeft: active === 0 ? last : active - 1,
        Home: 0, End: last
      }[event.key];
      if (to === undefined) return;
      event.preventDefault();
      show(to);
      tabs[to].focus();
    });
    function mark() {
      tabs.forEach(function(tab, index) {
        tab.setAttribute('aria-selected', index === active ? 'true' : 'false');
        tab.tabIndex = index === active ? 0 : -1;
      });
      graph.setAttribute('aria-labelledby', tabs[active].id);
      title.textContent = groups[active].title;
    }
    graph.setAttribute('role', 'tabpanel');
    mark();

    // The graph gets the height that the tabs and the title leave
    el.insertBefore(bar, el.firstChild);
    el.insertBefore(style, bar);
    el.style.display = 'flex';
    el.style.flexDirection = 'column';
    main.style.flex = '1 1 0';
    main.style.minHeight = '0';
    main.style.height = 'auto';
  }"
}

#' Text for a place that visNetwork fills with HTML
#' @noRd
#' @keywords internal
.escape_html <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  gsub(">", "&gt;", x, fixed = TRUE)
}
