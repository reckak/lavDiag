# plot_cfa_mi(): the controls above the diagram, and what they change.

#' JavaScript for the controls and the caption of plot_cfa_mi()
#'
#' The controls (`.js_mi_controls()`) have a row of their own above the diagram, below the tabs of the groups,
#' and the caption one below it, so they cover nothing. The third argument in JavaScript is `data` of
#' `.mi_layer()`. The state of the controls has three parts:
#' - `model`: `"hide"`, `"fade"` or `"show"`, the lines of the model;
#' - `added`: `"mi"` or `"epc"`, the statistic of the added lines, `"equal"`, the results of the equality
#'   constraints, or `"none"`;
#' - `weak`: `"hide"`, `"show"` or `"values"`, the lines that are not significant.
#'
#' `net.lavDiagShown()` gives the data of an edge what follows from the state: whether it is hidden, its width,
#' value, color and dashes. Dashed lines are always those of the model without results: when it is faded, and beside
#' the constraints. They have one width and one opacity, because they only show where the lines of the model are.
#' `net.lavDiagShownNode()` does it for residuals and intercepts, which stay when the lines of the model are faded
#' or hidden, because added lines can end there; they get pale and lose their value, but not a label (`part_labels`).
#' `net.lavDiagLine()` and `net.lavDiagNode()` of `.js_override()` call them, also for another group (`.js_tabs()`),
#' and add what was changed by hand. Nothing else changes, so positions, zoom and edits with the mouse
#' stay, and only values that overlap can move. The look of the model from R is kept in the data as `lavDiagModel`.
#'
#' `.js_fit_arcs()` gets the lines of all states through `net.lavDiagGroups`, so that nothing is cut
#' off after a change. vis.js ignores hidden edges when it looks for what is under the pointer. The value of a
#' residual becomes transparent instead, because its circle has the size of the text.
#'
#' The view of the equality constraints exists if `data` has `constraints` (`.mi_add_constraints()`).
#' It changes width, value, tooltip and color of the lines of the model, whatever `model` is. The heading above
#' the diagram names the kind of the estimates, so it
#' changes too, through the titles of the groups that `.js_tabs()` shows. The texts of both kinds of views
#' lie on top of each other and only one is visible. The height of the diagram, and with it the zoom,
#' is then the same in all views.
#' @noRd
#' @keywords internal
.js_mi <- function() {
  paste0("function(el, x, data) {
    var graph = document.getElementById('graph' + el.id),
        main = document.getElementById('maindiv' + el.id), net = graph.chart,
        equal = data.constraints, hasIndex = !equal || equal.index,
        state = {model: 'show', added: hasIndex ? data.y : 'equal', weak: 'show'},
        controls = (", .js_mi_controls(), ")(el, data, state, update),
        caption = document.createElement('div'), paper = document.createElement('canvas').getContext('2d');

    var dashes = [8, 7];
    // Which values stay in the middle of their lines if they overlap (.js_value_places())
    net.lavDiagRank = function(edge) {
      var item = net.body.data.edges.get(edge.id);
      if (item.layer === 'mi') return item.significant === false ? 2 : 0;
      return state.added !== 'equal' ? 1 : item.ct_significant === false ? 2 : 0;
    };
    // How the lines of the model look. The constraints are shown on all of them
    function modelLook() { return state.added === 'equal' ? 'show' : state.model; }
    function isHidden(significant) { return state.weak === 'hide' && significant === false; }
    // Value of a line with the statistic 'mi', 'epc' or 'ct'
    function valueOf(edge, statistic, significant) {
      if (significant !== false) return edge[statistic + '_label'] || '';
      return state.weak === 'values' && edge[statistic + '_weak_label'] || '';
    }
    function modelLine(edge) {
      var own = edge.lavDiagModel || {width: edge.width, label: edge.label || '', title: edge.title,
                                      color: edge.color, dashes: false},
          look = modelLook(),
          out = Object.assign({}, edge, own, {lavDiagModel: own, hidden: look === 'hide'});
      if (state.added !== 'equal') {
        if (look === 'show') return out;
        return Object.assign(out, {label: '', width: 1.5, dashes: dashes,
                                   color: Object.assign({}, own.color, {opacity: 0.35})});
      }
      if (typeof edge.ct_width === 'number') {
        return Object.assign(out, {
          hidden: isHidden(edge.ct_significant), width: edge.ct_width,
          label: valueOf(edge, 'ct', edge.ct_significant), title: edge.ct_title,
          color: {color: edge.ct_color, opacity: edge.ct_opacity}
        });
      }
      return Object.assign(out, {width: 1, label: '', dashes: dashes,
                                 color: {color: '#BDBDBD', opacity: 1}});
    }
    // Do the lines of the model show results and not estimates?
    net.lavDiagHasResults = function() { return state.added === 'equal'; };
    // Does a line have its own color and width in this view, and not those of the view?
    net.lavDiagHasOwnLook = function(edge) {
      return edge.layer !== 'model' || state.added !== 'equal' && state.model === 'show';
    };
    net.lavDiagShown = function(edge) {
      if (edge.layer === 'model') return modelLine(edge);
      if (edge.layer !== 'mi') return edge;
      var width = edge[state.added + '_width'], isLine = typeof width === 'number';
      return Object.assign({}, edge, {
        hidden: !isLine || isHidden(edge.significant), width: isLine ? width : edge.width,
        label: valueOf(edge, state.added, edge.significant)
      });
    };
    // A color with less contrast to the white background. It stays opaque, so that no line shines through
    function paler(color) {
      paper.fillStyle = color;
      return '#' + [1, 3, 5].map(function(at) {
        var part = Math.round(255 - 0.25 * (255 - parseInt(paper.fillStyle.slice(at, at + 2), 16)));
        return ('0' + part.toString(16)).slice(-2);
      }).join('');
    }
    net.lavDiagShownNode = function(node) {
      if (!node.attached_to) return node;
      var own = node.lavDiagModel || {color: node.color, font: node.font}, isPale = modelLook() !== 'show';
      return Object.assign({}, node, {
        lavDiagModel: own,
        color: isPale ? {background: paler(own.color.background), border: paler(own.color.border)} : own.color,
        font: Object.assign({}, own.font, {color: !isPale ? own.font.color || '#343434' :
          net.lavDiagHasLabel(node) ? paler(own.font.color || '#343434') : 'rgba(0, 0, 0, 0)'})
      });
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
        group.title = state.added === 'equal' ? group.equal : group.own;
      });
      heading.textContent = shown.title;
    }
    net.lavDiagGroups = (net.lavDiagGroups || [{edges: net.body.data.edges.get()}]).map(function(group) {
      return {edges: group.edges.map(function(edge) {
        return Object.assign({}, edge, {hidden: !edge.layer});
      })};
    });
    function update() {
      var nodes = net.body.data.nodes, edges = net.body.data.edges;
      net.lavDiagCalm();
      net.body.emitter.emit('hidePopup');
      net.lavDiagSetLines(edges.get().map(net.lavDiagLine));
      // Without coordinates, the nodes stay where they are
      net.lavDiagSetNodes(nodes.get().filter(function(node) { return node.attached_to; }).map(function(node) {
        return Object.assign(net.lavDiagNode(node), {x: undefined, y: undefined});
      }));
      if (equal) setTitle();
      mark();
    }
    function mark() {
      controls.mark();
      Array.from(caption.children).forEach(function(part) {
        if (part.dataset.view) {
          part.style.visibility = (part.dataset.view === 'equal') === (state.added === 'equal') ?
            'visible' : 'hidden';
        }
      });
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
    if (state.added === 'equal') update(); else mark();

    // The graph gets the height that is left, as in .js_tabs()
    el.insertBefore(controls.row, main);
    el.insertBefore(caption, main.nextSibling);
    el.style.display = 'flex';
    el.style.flexDirection = 'column';
    main.style.flex = '1 1 0';
    main.style.minHeight = '0';
    main.style.height = 'auto';
    // vis.js notices the new height only later and would keep the view of the old one. The buttons of
    // .js_center() can add a line to the row of the controls, so this waits for them.
    setTimeout(function() {
      net.canvas.setSize();
      net.fit();
    }, 0);
  }")
}

#' JavaScript that makes the controls of plot_cfa_mi()
#'
#' A function of the element, the data and the state of `.js_mi()`, whose code contains it, and of a function
#' that it calls after a change of the state. It returns the `row` and `mark()`, which disables the choices
#' without effect. These keep their value.
#'
#' The controls are radio buttons, one group per part of the state. Their names contain the id of the
#' widget, because a page can have several diagrams. A choice that the model does not allow is missing: *MI*,
#' *Std. EPC* and the choice *Model* without an index to draw, *Constraints* without equal parameters, and
#' *Nonsignificant* without tests.
#' @noRd
#' @keywords internal
.js_mi_controls <- function() {
  "function(el, data, state, change) {
    var equal = data.constraints, hasIndex = !equal || equal.index, groups = {},
        row = document.createElement('div'), style = document.createElement('style');
    row.className = 'lavdiag-mi';
    // Pages can have rules of their own for labels and inputs
    style.textContent = '.lavdiag-mi {display: flex; flex-wrap: wrap; flex: none; gap: 5px 18px; ' +
      'align-items: center; margin: 2px 4px 6px 2px; font: 13px sans-serif; color: #333;} ' +
      '.lavdiag-mi [role=radiogroup] {display: flex; flex-wrap: wrap; gap: 2px 8px; align-items: center;} ' +
      '.lavdiag-mi label {display: inline-flex; align-items: center; gap: 4px; margin: 0; ' +
      'font: inherit; color: inherit; white-space: nowrap; cursor: pointer;} ' +
      '.lavdiag-mi input {margin: 0; accent-color: #2b7ce9; cursor: inherit;} ' +
      '.lavdiag-mi input:focus-visible {outline: 2px solid #2b7ce9; outline-offset: 1px;} ' +
      '.lavdiag-mi [aria-disabled=true] {color: #999;} ' +
      '.lavdiag-mi [aria-disabled=true] label {cursor: default;}';
    row.appendChild(style);

    function choice(name, key, values) {
      var group = document.createElement('div'), heading = document.createElement('span');
      group.setAttribute('role', 'radiogroup');
      group.setAttribute('aria-label', name);
      heading.textContent = name + ':';
      group.appendChild(heading);
      values.forEach(function(value) {
        var label = document.createElement('label'), input = document.createElement('input');
        input.type = 'radio';
        input.name = el.id + '-' + key;
        input.value = value[0];
        input.checked = state[key] === value[0];
        input.addEventListener('change', function() {
          state[key] = value[0];
          change();
        });
        label.title = value[2];
        label.appendChild(input);
        label.appendChild(document.createTextNode(value[1]));
        group.appendChild(label);
      });
      groups[key] = group;
      row.appendChild(group);
    }
    if (hasIndex) choice('Model', 'model', [
      ['hide', 'Hide', 'Hide the lines of the model'],
      ['fade', 'Faded', 'Pale dashed lines of the model, without their values'],
      ['show', 'Show', 'Show the lines of the model']
    ]);
    choice('Added lines', 'added', (hasIndex ? [
      ['mi', 'MI', 'Modification indices'],
      ['epc', 'Std. EPC', 'Standardized expected parameter changes']
    ] : []).concat(equal ? [
      ['equal', 'Constraints', 'Expected values of equal parameters minus their common estimate, on the ' +
        'lines of the model']
    ] : [], [['none', 'None', 'Only the model']]));
    if (data.tests || equal && equal.tests) choice('Nonsignificant', 'weak', [
      ['hide', 'Hide', 'Hide the lines that are not significant'],
      ['show', 'Show', 'Pale lines; their values are in the tooltips'],
      ['values', 'Show with values', 'Pale lines with their values']
    ]);

    function disable(key, isDisabled) {
      if (!groups[key]) return;
      groups[key].setAttribute('aria-disabled', String(isDisabled));
      groups[key].querySelectorAll('input').forEach(function(input) { input.disabled = isDisabled; });
    }
    return {row: row, mark: function() {
      disable('model', state.added === 'equal');
      disable('weak', state.added === 'none' || !(state.added === 'equal' ? equal.tests : data.tests));
    }};
  }"
}
