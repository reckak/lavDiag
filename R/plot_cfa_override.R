# The look of single elements of plot_cfa(), changed by hand: the panel "Override global settings" in the browser,
# and the columns of a list given as `layout` in which these changes are saved.
#
# The data of the diagram keep the global look. The browser applies the changes, so that a reset brings it back.
# R only checks them and finds the places of the residuals and intercepts of variables with another size.

# Columns of `layout$nodes` and `layout$edges`
.override_columns <- list(
  nodes = c("label", "shape", "width", "height", "font_size", "font_color", "font_style", "border_width", "fill",
            "border"),
  edges = c("color", "width", "opacity", "font_size", "font_style", "background", "value_angle", "value")
)
# Those of `edges` that are about the value. Without effect for a residual or an intercept whose value is in its node
.value_columns <- c("font_size", "font_style", "background", "value_angle", "value")

# Reading a layout list ------------------------------------------------------------------------

#' Check one column with changes of the look in a list given as `layout`
#'
#' @param value The column; `NA` stands for the global setting.
#' @param column,part Its name and `"nodes"`, `"edges"`, `"texts"` or `"arrows"`.
#' @param rows Names of the rows for the error.
#' @return `value`: colors as hexadecimal codes, `TRUE` in the column `value` as `NA`, angles of values as texts.
#' @noRd
#' @keywords internal
.check_override <- function(value, column, part, rows) {
  if (is.factor(value)) value <- as.character(value)
  given <- !is.na(value)
  stop_for <- function(wrong, must) {
    if (any(wrong)) {
      rlang::abort(paste0("The column ", column, " of `layout$", part, "` must contain ", must, " or NA: ",
                          toString(rows[wrong]), "."))
    }
  }
  if (column == "value") {
    stop_for(given & !is.logical(value), "TRUE, FALSE")
    return(ifelse(value %in% FALSE, FALSE, NA))
  }
  if (column == "value_angle") {
    # Together with "along", R turns numbers into texts
    text   <- as.character(value)
    number <- suppressWarnings(as.numeric(text))
    stop_for(given & (is.logical(value) | !text %in% "along" & !(number >= -180 & number <= 180) %in% TRUE),
             "numbers from -180 to 180, \"along\"")
    return(text)
  }
  if (column %in% c("label", "shape", "align", "line_type", "heads", "font_style", "font_color", "fill", "border", "color")) {
    is_color <- !column %in% c("label", "shape", "align", "line_type", "heads", "font_style")
    stop_for(given & !is.character(value), if (is_color) "colors" else "texts")
    value <- as.character(value)
    if (column == "label") return(gsub("\r\n?", "\n", value))
    if (!is_color) {
      choices <- switch(column, shape = c("circle", "ellipse", "box"), align = c("left", "center", "right"),
                        line_type = c("solid", "dashed", "dotted"), heads = c("end", "both", "start", "none"), .font_styles)
      stop_for(given & !value %in% choices, paste0("\"", choices, "\"", collapse = ", "))
      return(value)
    }
    value[given] <- vapply(which(given), function(i) {
      .hex_color(value[i], paste0("layout$", part, "$", column), rows[i])
    }, "")
    return(value)
  }
  stop_for(given & !is.numeric(value), "numbers")
  value <- as.numeric(value)
  switch(
    column,
    border_width = stop_for(given & !(is.finite(value) & value >= 0), "finite numbers from 0"),
    from_text    = stop_for(given & !(is.finite(value) & value >= 1 & value == round(value)), "numbers of rows"),
    from_x       = ,
    from_y       = ,
    curvature    = stop_for(given & !is.finite(value), "finite numbers"),
    opacity      = ,
    background   = stop_for(given & !(value >= 0 & value <= 1), "numbers from 0 to 1"),
    stop_for(given & !(is.finite(value) & value > 0), "finite numbers larger than 0")
  )
  value
}

#' Changes of the look of nodes, without those that do not apply
#'
#' @param nodes `layout$nodes` of `.check_layout_list()`.
#' @param id,op The variable of each row (`NA` for unknown names), and `""` for the variable itself, `"~~"` for its
#'   residual or `"~1"` for its intercept.
#' @param place Result of `.check_value_place()`.
#' @return Tibble with `name`, `id`, `op` and the columns of `.override_columns$nodes`, only rows with a change.
#' @noRd
#' @keywords internal
.match_overrides <- function(nodes, id, op, place) {
  out <- nodes[c("name", .override_columns$nodes)]
  # A number in a node is an estimate, and a triangle has no other shape
  useless <- list("~~" = if (place[["residual"]] == "node") "label",
                  "~1" = c(if (place[["intercept"]] == "node") "label", "shape", "height"))
  ignored <- character()
  for (kind in names(useless)) {
    for (column in useless[[kind]]) {
      wrong <- which(op %in% kind & !is.na(out[[column]]))
      ignored <- c(ignored, if (length(wrong) > 0L) paste0(column, " of ", out$name[wrong]))
      out[[column]][wrong] <- NA
    }
  }
  if (length(ignored) > 0L) {
    rlang::warn(paste0("Residuals and intercepts do not have all columns of `layout$nodes`; these are ignored: ",
                       toString(ignored), "."))
  }
  given <- rowSums(!is.na(out[.override_columns$nodes])) > 0L
  tibble::add_column(out, id = id, op = op, .after = "name")[given & !is.na(id), ]
}

# Sizes ----------------------------------------------------------------------------------------

#' Style of one node: that of its kind with the changes by hand
#'
#' @param kind,style Kind of the node, and its element of the list from `.check_node_style()`.
#' @param look One row from `.match_overrides()`.
#' @return List like `style`. A circle has one size. `styleOf()` in `.js_node_looks()` is the same.
#' @noRd
#' @keywords internal
.override_style <- function(kind, style, look) {
  for (element in c("shape", "width", "height", "font_size", "font_style")) {
    if (!is.na(look[[element]])) style[[element]] <- look[[element]]
  }
  if (kind != "intercept" && (style$shape %||% .node_defaults[[kind]]$shape) == "circle") {
    size <- stats::na.omit(c(look$width, look$height, style$width, style$height))
    if (length(size) > 0L) style$width <- style$height <- size[[1]]
  }
  style
}

#' How far the residual or intercept of a variable moves if the size of one of them is changed by hand
#'
#' The distance between the two borders stays, in the same direction. `follow()` in `.js_node_looks()` does the
#' same after a change in the browser.
#' @param nodes Nodes with coordinates.
#' @param overrides Tibble from `.match_overrides()`.
#' @param looks Tibble from `.variable_looks()`.
#' @param own Names of the variables with a label from `node_labels`.
#' @param style List from `.check_node_style()`.
#' @param place Result of `.check_value_place()`.
#' @param digits Decimal places of the values.
#' @return List with `x` and `y`, one number per node, 0 for all others.
#' @noRd
#' @keywords internal
.override_shifts <- function(nodes, overrides, looks, own, style, place, digits) {
  out <- list(x = numeric(nrow(nodes)), y = numeric(nrow(nodes)))
  op  <- .node_op(nodes)
  # Distance from the middle to the border of a node, without and with the changes
  borders <- function(id, op, dir, shown) {
    look <- overrides[overrides$id == id & overrides$op == op, ]
    if (nrow(look) == 0L) return(c(0, 0))
    row  <- looks[looks$id == id, ]
    kind <- if (op == "~~") "residual" else if (op == "~1") "intercept" else if (row$latent) "latent" else "observed"
    changed <- .override_style(kind, style[[kind]], look)
    usual <- if (op == "") kind else .part_kind(kind, place[[kind]] == "line")
    # All numbers in residuals and intercepts count as equally long, because the places are the same in all groups
    has_label <- op == "" || place[[kind]] == "line"
    label <- if (!has_label) .fnum(0, digits) else if (op == "") row$label else shown
    new_label <- if (is.na(look$label)) label else if (kind == "observed") .pad_lines(look$label) else look$label
    is_own <- has_label && (op != "" || id %in% own)
    vapply(list(.node_looks(usual, label, style[[kind]], is_own),
                .node_looks(usual, new_label, changed, is_own || !is.na(look$label))),
           function(n) {
             .border_distance(if (kind == "intercept") "circle" else n$shape, n$half_x, n$half_y, dir[1], dir[2])
           }, numeric(1))
  }
  for (i in which(op != "")) {
    to  <- match(paste(nodes$group[i], nodes$attached_to[i]), paste(nodes$group, nodes$id))
    # vis.js cuts the decimals of places, and the browser rounds them after a change
    way <- trunc(c(nodes$x[i], nodes$y[i])) - trunc(c(nodes$x[to], nodes$y[to]))
    dir <- way / sqrt(sum(way^2))
    by  <- sum(diff(borders(nodes$attached_to[i], "", dir)),
               diff(borders(nodes$attached_to[i], op[i], -dir, nodes$label[i])))
    if (by == 0) next
    new <- floor(way + by * dir + 0.5)
    out$x[i] <- nodes$x[to] + new[1] - nodes$x[i]
    out$y[i] <- nodes$y[to] + new[2] - nodes$y[i]
  }
  out
}

#' Changes of the look of nodes for `.js_override()`
#'
#' @param overrides Tibble from `.match_overrides()`, or `NULL`.
#' @param nodes Nodes of all groups. Residuals and intercepts that are not drawn are left out.
#' @param own,style,place,digits See `.override_shifts()`.
#' @param panel Can the user open the panel?
#' @param texts Tibble from `.shown_texts()`, or `NULL`.
#' @param annotations List with the tibbles `texts` and `arrows` of `.check_layout_list()`, or `NULL`.
#' @return List with `defaults` and `characters`, the sizes and widths of characters that the browser needs to find the
#'   size of a node as in R; `labels`, which of `"residual"` and `"intercept"` have a label and not their value; `own` and `styles`, what `node_labels` and `node_style` have set; `looks`, one list
#'   per changed node; `panel`; and with other decimal places than two `number`, a text as long as usual values;
#'   and `texts`, `boxes` and `arrows`, as far as there are any.
#' @noRd
#' @keywords internal
.override_data <- function(overrides, nodes, own, style, place, panel = TRUE, digits = 2L,
                           texts = NULL, annotations = NULL) {
  looks <- list()
  if (!is.null(overrides)) {
    owner <- if ("attached_to" %in% names(nodes)) dplyr::coalesce(nodes$attached_to, nodes$id) else nodes$id
    row   <- match(paste(overrides$id, overrides$op, sep = "\r"), paste(owner, .node_op(nodes), sep = "\r"))
    looks <- lapply(which(!is.na(row)), function(i) {
      look <- as.list(overrides[i, .override_columns$nodes])
      c(list(id = nodes$id[row[i]]), look[!vapply(look, is.na, NA)])
    })
  }
  sizes  <- c("shape", "width", "height", "font_size", "font_style", "fit")
  styles <- lapply(style, function(s) s[names(s) %in% sizes])
  kinds  <- c("latent", "observed", "residual", "intercept")
  c(list(
    defaults = stats::setNames(unname(.node_defaults[c(kinds[1:2], .part_kind(names(place), place == "line"))]), kinds),
    labels = I(names(place)[place == "line"]),
    characters = list(names = names(.character_widths), widths = unname(.character_widths)),
    own = I(as.character(own)), styles = if (length(styles) > 0L) styles else list(), looks = looks, panel = panel
  ), if (digits != 2L) list(number = .fnum(0, digits)),
  if (NROW(texts) > 0L) list(texts = lapply(seq_len(nrow(texts)), function(i) as.list(texts[i, ]))),
  if (NROW(annotations$texts) > 0L) list(boxes = .annotation_data(annotations$texts)),
  if (NROW(annotations$arrows) > 0L) list(arrows = .annotation_data(annotations$arrows)))
}

#' Is a circle given two sizes?
#'
#' As in `node_style`. The shape can be the global one.
#' @param overrides Tibble from `.match_overrides()`.
#' @param latent Names of the latent variables.
#' @param style List from `.check_node_style()`.
#' @noRd
#' @keywords internal
.check_override_circles <- function(overrides, latent, style) {
  kind  <- ifelse(overrides$op == "~~", "residual", ifelse(overrides$id %in% latent, "latent", "observed"))
  usual <- vapply(kind, function(k) style[[k]]$shape %||% .node_defaults[[k]]$shape, "")
  shape <- dplyr::coalesce(overrides$shape, usual)
  wrong <- overrides$op != "~1" & shape == "circle" & (overrides$width != overrides$height) %in% TRUE
  if (any(wrong)) {
    rlang::abort(paste0("A circle has one size, but width and height in `layout$nodes` are different for: ",
                        toString(overrides$name[wrong]), ". Use the shape \"ellipse\"."))
  }
}

#' What is a node: `""` a variable, `"~~"` a residual, `"~1"` an intercept
#' @noRd
#' @keywords internal
.node_op <- function(nodes) {
  if (!"attached_to" %in% names(nodes)) return(rep("", nrow(nodes)))
  ifelse(is.na(nodes$attached_to), "", ifelse(nodes$shape == "triangle", "~1", "~~"))
}

# Browser --------------------------------------------------------------------------------------

#' JavaScript that finds the size and font of a node as in R
#'
#' A function of the data from `.override_data()` and of `.js_parse_label()`. It returns `styleOf()`, `lookOf()` and `border()`, the same as
#' `.override_style()`, `.node_looks()` and `.border_distance()`. If one of them changes, change the other one too.
#' @noRd
#' @keywords internal
.js_node_looks <- function() {
  paste0("function(data, parse) {
    function first(values) {
      return values.find(function(value) { return value !== undefined && value !== null; });
    }
    function widthOf(ch) {
      var i = data.characters.names.findIndex(function(name) { return name.indexOf(ch) >= 0; });
      if (i >= 0) return data.characters.widths[i];
      if (/[\\u00c0-\\u017f]/.test(ch) && !/[\\u00c6\\u00e6\\u0152\\u0153\\u0174]/.test(ch)) {
        return ch === ch.toLowerCase() ? 0.62 : 0.78;
      }
      return /[\\u0370-\\u03ff]/.test(ch) ? 0.84 : 1;
    }
    // Without the spaces at the ends of the lines, except for the size of a box
    function lineWidths(label, isOwn, style, all) {
      return (isOwn ? parse(label) : label.split('\\n').map(function(line) {
        return Array.from(line).map(function(ch) { return {ch: ch}; });
      })).map(function(line) {
        var ink = line.map(function(item) { return item.ch !== ' '; });
        return (all ? line : line.slice(Math.max(0, ink.indexOf(true)), ink.lastIndexOf(true) + 1)).reduce(function(sum, item) {
          return sum + widthOf(item.ch) * (item.bold || /bold/.test(style) ? ", .bold_width, " : 1) *
            (item.script ? ", .script_size, " : 1);
        }, 0);
      });
    }
    function labelFont(widths, shape, width, height, largest) {
      // null is a size that grows
      if (width === null) width = NaN;
      function room(size) { return typeof size === 'number' ? size / 2 - Math.min(5, size / 8) : NaN; }
      var n = widths.length, x = widths.map(function(w) { return 1.05 * w / 2; }),
          fits = shape === 'triangle' ? [(Math.sqrt(3) / 6 * width - Math.min(2.5, width / 16)) /
            (Math.sqrt(3) / 3 * Math.max.apply(null, x) + (n - 0.28) / 3)] :
            shape === 'box' ? [room(width) / Math.max.apply(null, x), 2 * room(height) / n] :
            x.map(function(x, i) {
              return room(width) / Math.hypot(x, (Math.abs(i - (n - 1) / 2) + 0.4) * room(width) / room(height));
            });
      return Math.max(1, Math.floor(Math.min.apply(null, [largest].concat(fits.filter(function(size) {
        return !isNaN(size);
      })))));
    }
    function styleOf(kind, look) {
      var style = data.styles[kind] || {}, out = Object.assign({}, style, look);
      if (kind !== 'intercept' && (out.shape || data.defaults[kind].shape) === 'circle') {
        out.width = out.height = first([look.width, look.height, style.width, style.height]);
      }
      return out;
    }
    function grownSize(widths, shape, font, least) {
      var n = widths.length, k, size;
      if (shape === 'triangle') {
        k = 2 * Math.sqrt(3) * (1.05 * Math.sqrt(3) / 3 * font * Math.max.apply(null, widths) / 2 + font * (n - 0.28) / 3 + 2.5);
        size = [k, k];
      } else {
        var room = least.map(function(size) { return size / 2 - 5; });
        k = Math.max.apply(null, widths.map(function(w, i) {
          var y = shape === 'circle' && n === 1 ? 0 : Math.abs(i - (n - 1) / 2) + 0.4;
          return Math.hypot(font * w / 2 / room[0], font * y / room[1]);
        }));
        size = room.map(function(room) { return 2 * (room * k + 5); });
      }
      return size[0] > least[0] + 1 ? size : least;
    }
    // Width and height are null where vis.js makes a box as large as its text, but at least as `least`; x and y are half
    // of them for the places of what is around the node
    function lookOf(kind, label, style, isOwn) {
      var usual = data.defaults[kind], shape = style.shape || usual.shape, least = usual.sizes[shape],
          widths = lineWidths(label, isOwn, style.font_style), hasFont = first([style.font_size]) !== undefined,
          given = [first([style.width]), first([style.height])], grows = (style.fit || usual.fit) === 'grow',
          free = given.map(function(size, i) {
            return grows && size === undefined && (shape === 'box' || given[1 - i] === undefined);
          }),
          size = given.map(function(size, i) { return size !== undefined ? size : free[i] ? null : least[i]; }), half, font, text;
      if (shape === 'triangle') size[1] = size[0];
      font = hasFont ? style.font_size : labelFont(widths, shape, size[0], size[1], usual.font);
      if (shape === 'box') {
        text = [Math.max.apply(null, lineWidths(label, isOwn, style.font_style, true)) * font + 10, widths.length * font + 10]
          .map(function(text, i) { return Math.max(text, least[i]); });
        if (free[1] && !free[0]) size[1] = text[1];
        half = size.map(function(size, i) {
          return (size !== null ? size : hasFont || shape !== usual.shape || isOwn ? text[i] : least[i]) / 2;
        });
      } else {
        if (free[0]) size = grownSize(widths, shape, font, least);
        half = size.map(function(size) { return size / 2; });
      }
      return {shape: shape, width: size[0], height: size[1], least: least, font: font, x: half[0], y: half[1]};
    }
    function border(look, dx, dy) {
      if (look.shape === 'circle') return look.x;
      if (look.shape === 'ellipse') return look.x * look.y / Math.hypot(look.y * dx, look.x * dy);
      return Math.min(look.x / Math.abs(dx), look.y / Math.abs(dy));
    }
    return {styleOf: styleOf, lookOf: lookOf, border: border};
  }")
}

#' JavaScript for changes of the look of single elements by hand
#'
#' - `net.lavDiagLooks` has the changes of the nodes by their id, with the names of the columns of `layout$nodes`. Those
#'   of the lines are in `net.lavDiagEdits`, together with their form, with the names of the columns of `layout$edges`.
#'   Both hold for all groups, because the ids and keys name variables.
#' - `net.lavDiagNode()` and `net.lavDiagLine()` make the data of a node or an edge as it is shown: the global look,
#'   which they keep in the data (`lavDiagBase`, `lavDiagPlain`), what follows from the controls of `.js_mi()`, and the
#'   changes by hand. A line of the model keeps the color, width and opacity of the view when it is faded or shows the
#'   constraints (`net.lavDiagHasOwnLook()`). What such a line or a pale node had before comes back with the view.
#' - `net.lavDiagSetNodes()` and `net.lavDiagSetLines()` give the data to vis.js, which keeps a value once it is set:
#'   `null` removes an option of a node, and an empty value of a line has to be removed from its options.
#' - `net.lavDiagRestyle(key, changes)` changes a line, or removes all changes of its look with `null`. The loop of a
#'   variance and the arrow of the residual are the same parameter, so they have the same look in all groups.
#' - A text that replaces a value (`.js_edited_values()`) changes the label of a node or line in the same two functions, and
#'   the font as in R. All texts in circles and triangles count as equally long for the places around them, like numbers.
#' - The font style of a node is `font.style` in its data. The style, background and angle of a value are not in the data
#'   of its line: `net.lavDiagValueLook()` of `.js_edit_edges()` reads them when the value is drawn.
#' - `follow()` keeps the distance between the borders of a variable and its residual or intercept when the size of
#'   one of them changes. The places before rounding are kept, so that going back to a size also restores them.
#'   `net.lavDiagHome` has the default places for the R code.
#'
#' The third argument in JavaScript is the result of `.override_data()`. R has moved the attached nodes for its `looks`.
#' The function runs after `.js_tabs()` and before `.js_mi()`, which use it for every change of the data.
#' @noRd
#' @keywords internal
.js_override <- function() {
  paste0("function(el, x, start) {
    var graph = document.getElementById('graph' + el.id), net = graph.chart, data = net.body.data,
        edits = net.lavDiagEdits, looks = {}, home = {}, exact = {}, setSize = ", .js_node_size(), ",
        placeText = ", .js_triangle_text(), ",
        isStyled = false, parse = ", .js_parse_label(), ", tools = (", .js_node_looks(), ")(start, parse),
        styleText = ", .js_label_text(), ",
        sizes = ['label', 'shape', 'width', 'height', 'font_size', 'font_style'],
        valueNames = ['font_size', 'font_style', 'background', 'value_angle', 'value'],
        lineNames = ['color', 'width', 'opacity'].concat(valueNames);
    net.lavDiagLooks = looks;
    net.lavDiagHome = home;
    net.lavDiagParse = parse;
    // Is the text of a residual or an intercept a label, and not its value?
    net.lavDiagHasLabel = function(item) { return start.labels.indexOf(kindOf(item)) >= 0; };
    var notes = (", .js_annotations(), ")(net, start, parse),
        values = (", .js_edited_values(), ")(el, net, start, {hasValue: hasValue, kindOf: kindOf, baseOf: baseOf});

    // Nodes
    function kindOf(item) {
      return item.annotation || (item.attached_to ? item.shape === 'triangle' ? 'intercept' : 'residual' :
        item.latent ? 'latent' : 'observed');
    }
    // As .least_text() in R
    function leastText(size) { return {minimum: size === null ? null : size - 10}; }
    function orNull(value) { return value === undefined ? null : value; }
    // The global look of a node in the data
    function baseOf(item) {
      var own = item.lavDiagModel || item;
      return item.lavDiagBase || {
        label: item.label, shape: item.shape, size: orNull(item.size), width: orNull(item.width),
        height: orNull(item.height), borderWidth: orNull(item.borderWidth), color: own.color,
        widthConstraint: item.widthConstraint || leastText(null), heightConstraint: item.heightConstraint || leastText(null),
        // Without null, vis.js would keep a style by hand after a reset
        font: Object.assign({color: '#343434', style: null}, own.font)
      };
    }
    // As .pad_lines() in R
    function pad(label) {
      var shown = parse(label);
      return label.split('\\n').map(function(line, i) {
        var spaces = ' '.repeat(Math.ceil(Math.max(0, 8 - shown[i].length) / 2));
        return spaces + line + spaces;
      }).join('\\n');
    }
    function labelOf(kind, base, look) {
      return look.label === undefined ? base.label || '' : kind === 'observed' ? pad(look.label) : look.label;
    }
    function isOwn(item, look) {
      return start.own.indexOf(item.id) >= 0 || look.label !== undefined || net.lavDiagHasLabel(item);
    }
    // Size of a node for the places around it
    function sizeOf(item, look) {
      var kind = kindOf(item), base = baseOf(item),
          // All numbers in residuals and intercepts count as equally long, because the places are the same in all groups
          isNumber = !!item.attached_to && !net.lavDiagHasLabel(item),
          size = tools.lookOf(kind, isNumber ? start.number || '0.00' : labelOf(kind, base, look), tools.styleOf(kind, look),
                              !isNumber && isOwn(item, look));
      return kind === 'intercept' ? {shape: 'circle', x: size.x, y: size.x} : size;
    }
    function hasSize(look) { return !!look && sizes.some(function(name) { return look[name] !== undefined; }); }
    net.lavDiagNode = function(item) {
      var look = looks[item.id], out = item, base, kind, size, text = item.shape ? values.textOf(item) : undefined;
      // Without a shape, the node belongs to another group
      if (item.shape && (look || text !== undefined || item.lavDiagBase)) {
        base = baseOf(item);
        kind = kindOf(item);
        out = Object.assign({}, item, base, {
          lavDiagBase: look || text !== undefined ? base : undefined, lavDiagModel: undefined
        });
        if (hasSize(look) || text !== undefined) {
          out.label = text === undefined ? labelOf(kind, base, look) : text;
          size = tools.lookOf(kind, out.label, tools.styleOf(kind, look || {}),
                              text !== undefined || isOwn(item, look));
          if (kind !== 'intercept') {
            Object.assign(out, {shape: size.shape, width: size.width, height: size.height,
                                widthConstraint: leastText(size.least[0]), heightConstraint: leastText(size.least[1])});
          } else {
            out.size = size.width / 2.3;
          }
          out.font = Object.assign({}, base.font, {size: size.font});
        }
        if (look) {
          if (look.font_color) out.font = Object.assign({}, out.font, {color: look.font_color});
          if (look.font_style) out.font = Object.assign({}, out.font, {style: look.font_style});
          if (look.border_width !== undefined) out.borderWidth = look.border_width;
          out.color = {background: look.fill || base.color.background, border: look.border || base.color.border};
        }
      }
      return net.lavDiagShownNode ? net.lavDiagShownNode(out) : out;
    };
    net.lavDiagSetNodes = function(items) {
      data.nodes.update(items);
      items.forEach(function(item) {
        var node = net.body.nodes[item.id];
        if (!looks[item.id] && !node.options.width && !node.options.height && !item.lavDiagBase) return;
        setSize(net, node);
        node.needsRefresh();
      });
    };
    net.lavDiagLoopSize = function(id) {
      var item = data.nodes.get(id), size;
      if (!item || !hasSize(looks[id])) return null;
      size = sizeOf(item, looks[id]);
      return Math.min(28, 1.4 * Math.min(size.x, size.y));
    };

    // Places of residuals and intercepts
    function offsetOf(item) {
      var at = net.body.nodes[item.id], to = net.body.nodes[item.attached_to];
      return {x: at.x - to.x, y: at.y - to.y};
    }
    function moved(offset, item, before, after) {
      var size = Math.hypot(offset.x, offset.y), dx = offset.x / size, dy = offset.y / size, by = 0;
      if (!size) return offset;
      [item.attached_to, item.id].forEach(function(id) {
        if (after[id]) by += tools.border(after[id], dx, dy) - tools.border(before[id], dx, dy);
      });
      size = Math.max(1, size + by);
      return {x: size * dx, y: size * dy};
    }
    function follow(before, after) {
      data.nodes.get().forEach(function(item) {
        if (!item.attached_to || !after[item.attached_to] && !after[item.id]) return;
        var now = offsetOf(item), last = exact[item.id] || now, to = net.body.nodes[item.attached_to];
        // Places are rounded before a drawing; anything else is a move by the user
        if (Math.hypot(now.x - last.x, now.y - last.y) > 1.5) last = now;
        exact[item.id] = moved(last, item, before, after);
        home[item.id] = moved(home[item.id], item, before, after);
        net.moveNode(item.id, to.x + exact[item.id].x, to.y + exact[item.id].y);
      });
    }

    // Changes the nodes with these ids. `undefined` is the global setting, and null instead of `changes` resets all
    function setLook(ids, changes) {
      var before = {}, after = {};
      graph.myclick({nodes: []});
      if (!changes) values.forget(ids.map(function(id) { return values.nameOf(data.nodes.get(id)); }));
      ids.forEach(function(id) {
        var item = data.nodes.get(id), look = Object.assign({}, looks[id], changes);
        if (!changes) look = {};
        // A circle has one size
        if (kindOf(item) !== 'intercept' && look.height !== undefined && shapeOf(item, look) === 'circle') {
          if (look.width === undefined) look.width = look.height;
          look.height = undefined;
        }
        Object.keys(look).forEach(function(name) { if (look[name] === undefined) delete look[name]; });
        before[id] = sizeOf(item, looks[id] || {});
        after[id] = sizeOf(item, look);
        if (Object.keys(look).length) looks[id] = look; else delete looks[id];
      });
      net.lavDiagSetNodes(ids.map(function(id) {
        return Object.assign({}, net.lavDiagNode(data.nodes.get(id)), {x: undefined, y: undefined});
      }));
      follow(before, after);
      net.lavDiagSetLines(data.edges.get().filter(function(item) {
        return item.from === item.to && ids.indexOf(item.from) >= 0;
      }).map(net.lavDiagLine));
    }
    function shapeOf(item, look) {
      return kindOf(item) === 'intercept' ? 'triangle' : look.shape || baseOf(item).shape;
    }

    // Lines. The value of a residual or an intercept is either on its arrow or in its node
    function hasValue(op) {
      var kind = {residual: 'residual', '~1': 'intercept'}[op];
      return !kind || start.labels.indexOf(kind) >= 0;
    }
    net.lavDiagLine = function(item) {
      var edit = edits[net.lavDiagKey(item)] || {}, out, plain,
          text = values.textOf(item), hasOwnLook = !net.lavDiagHasOwnLook || net.lavDiagHasOwnLook(item),
          isChanged = text !== undefined || lineNames.some(function(name) { return edit[name] !== undefined; });
      if (item.lavDiagPlain) item = Object.assign({}, item, item.lavDiagPlain, {lavDiagPlain: undefined});
      out = net.lavDiagEdited(item);
      plain = {color: out.color, width: out.width, label: out.label || '',
               font: Object.assign({size: 14, strokeWidth: 10}, out.font)};
      if (net.lavDiagShown) out = net.lavDiagShown(out);
      if (!isChanged) return out;
      out = Object.assign({}, out, {lavDiagPlain: plain, font: plain.font});
      // Faded lines have no value
      if (!hasOwnLook) text = undefined;
      if (text !== undefined) out.label = text;
      if (hasOwnLook) {
        out.color = Object.assign({}, out.color);
        if (edit.color) out.color.color = edit.color;
        if (edit.opacity !== undefined) out.color.opacity = edit.opacity;
        if (edit.width !== undefined) out.width = edit.width;
      }
      // The white border as in R: it must not cover the line above
      if (edit.font_size !== undefined || text !== undefined) {
        var size = edit.font_size === undefined ? plain.font.size : edit.font_size;
        out.font = {size: size, strokeWidth: (/\\n/.test(text === undefined ? plain.label : text) ? 2 : 10) * size / 14};
      }
      if (edit.value === false) out.label = '';
      return out;
    };
    net.lavDiagSetLines = function(items) {
      items.forEach(function(item) {
        if (item.label === '') net.body.edges[item.id].options.label = undefined;
      });
      data.edges.update(items);
    };
    net.lavDiagRestyle = function(key, changes) {
      var parts = JSON.parse(key), keys = [key];
      if (parts[0] === parts[2] && (parts[1] === '~~' || parts[1] === 'residual')) {
        parts[1] = parts[1] === '~~' ? 'residual' : '~~';
        keys.push(JSON.stringify(parts));
      }
      graph.myclick({nodes: []});
      if (!changes) values.forget([values.nameAt(key)]);
      keys.forEach(function(key) {
        var edit = Object.assign({}, edits[key]);
        lineNames.forEach(function(name) {
          if (!changes || name in changes) delete edit[name];
          if (valueNames.indexOf(name) >= 0 && !hasValue(JSON.parse(key)[1])) return;
          if (changes && changes[name] !== undefined) edit[name] = changes[name];
        });
        if (Object.keys(edit).length) edits[key] = edit; else delete edits[key];
      });
      net.lavDiagSetLines(data.edges.get().filter(function(item) {
        return keys.indexOf(net.lavDiagKey(item)) >= 0;
      }).map(net.lavDiagLine));
      if (!changes) net.body.emitter.emit('lavDiagRestored');
    };

    // Text of the nodes. The names of a group that is not shown are drawn later
    Object.values(net.body.nodes).forEach(function(node) {
      var item = data.nodes.get(node.id);
      if (item.annotation) return;
      placeText(node);
      // A node that belongs only to other groups has no shape yet
      function hasLabel() {
        var now = data.nodes.get(node.id);
        return !!now && !!now.attached_to && net.lavDiagHasLabel(now);
      }
      styleText(node.labelModule, function(text) {
        var now = data.nodes.get(node.id),
            isMarked = start.own.indexOf(node.id) >= 0 || (looks[node.id] || {}).label !== undefined || hasLabel() ||
              !!now && !!now.shape && values.textOf(now) === text;
        return {style: node.labelModule.fontOptions.style, lines: isMarked ? parse(text) : null};
      });
      // Drawn already with the source text
      if (node.shape.width && (start.own.indexOf(node.id) >= 0 || node.labelModule.fontOptions.style ||
                               item.attached_to && item.label && (item.shape === 'triangle' || hasLabel()))) isStyled = true;
      node.needsRefresh();
    });

    // Changes that are given in R
    data.nodes.forEach(function(item) { if (item.attached_to) home[item.id] = exact[item.id] = offsetOf(item); });
    (", .js_places(), ")(net, graph, home);
    start.looks.forEach(function(given) {
      looks[given.id] = Object.assign({}, given);
      delete looks[given.id].id;
    });
    if (start.looks.length || start.texts) {
      net.lavDiagSetNodes(data.nodes.get().filter(function(item) {
        return looks[item.id] || item.shape && values.textOf(item) !== undefined;
      }).map(function(item) {
        return Object.assign({}, net.lavDiagNode(item), {x: undefined, y: undefined});
      }));
    }
    if (start.looks.length || start.texts || isStyled) {
      // vis.js knows the new sizes only after a drawing
      setTimeout(function() {
        net.redraw();
        net.fit();
      }, 0);
    }
    if (Object.keys(edits).length || start.looks.length || start.texts) {
      net.lavDiagSetLines(data.edges.get().map(net.lavDiagLine));
    }

    if (start.panel) (", .js_override_panel(), ")(el, net, {
      looks: looks, setLook: setLook, kindOf: kindOf, baseOf: baseOf, shapeOf: shapeOf, hasValue: hasValue, values: values,
      notes: notes
    });
  }")
}

#' JavaScript for the panel *Override global settings*
#'
#' A function of the element, the network and functions of `.js_override()`, whose code contains it. With
#' `export = FALSE` there is no panel, and a click only highlights a node.
#'
#' - **Open.** A click on a node or a line opens the panel for it, and one on an empty place closes it. While it is open, it
#'   follows every further click, and a drag of another node; a drag does not open it. The highlighting of a clicked
#'   node hides the look of all others, so it ends, and the chosen nodes get the outline of `.js_edit_nodes()`. The panel
#'   stays open when the group or the view changes, unless the element is not shown there.
#' - **Shift.** While nodes are selected with the Shift key held down, the panel is hidden, because it could cover the next
#'   one. It opens for all of them when the key is released. If the page does not know that the key is down, because the
#'   keyboard belongs to another window or frame, it opens at once.
#' - **Double click.** The panel lets clicks pass through for a moment after it was opened, so that the second click
#'   reaches the line in a window that has no other place for the panel.
#' - **Place.** In the corner of the canvas where it covers the least of the chosen elements, or, if it covers something
#'   in all of them, at another place. It moves only if other elements are chosen or the size changes. The panel of the R
#'   code closes, and closes this one.
#' - **Fields.** An empty field stands for the global setting and shows the current value as a placeholder; so does the
#'   one of several nodes with different values. A wrong text is marked and changes nothing. Every other input changes
#'   the diagram at once. Fields are for all chosen nodes, so only those that all of them have are shown.
#' - **Values.** The field of a value shows the estimate, or the text that replaces it. It is read-only until the user has
#'   confirmed the warning that opens at the first click into it or the first key; after the first edit, there is no further
#'   warning. The fields follow the group and the view, because a text belongs to one group, and the results of constraints
#'   and of modification indices cannot be edited.
#' - **Keyboard.** The panel is not modal and does not take the focus. Escape closes it. The arrow keys change numbers,
#'   from the current value on.
#' @noRd
#' @keywords internal
.js_override_panel <- function() {
  "function(el, net, tools) {
    var data = net.body.data, graph = document.getElementById('graph' + el.id), canvas = net.canvas.frame.canvas,
        looks = tools.looks, edits = net.lavDiagEdits,
        values = tools.values, notes = tools.notes, chosen = {nodes: [], line: null}, built = '', isOpen = false, isDirty = false, isShift = false, isWaiting = false,
        clicked = null, passing = null, corner = null,
        size = {step: 5, min: 1, max: 2000}, font = {step: 1, min: 1, max: 500}, stroke = {step: 0.5, min: 0, max: 50},
        shapes = ['circle', 'ellipse', 'box'], fontStyles = ['plain', 'bold', 'italic', 'bold.italic'],
        fields = {
          box_text: {text: 'Text', type: 'lines', name: 'text',
                     about: '*italic*, **bold**, ~subscript~, ^superscript^; a backslash before * ~ ^ shows the character'},
          align: {text: 'Align', type: 'choice', choices: ['left', 'center', 'right']},
          label: {text: 'Label', type: 'lines',
                  about: '*italic*, **bold**, ~subscript~, ^superscript^; a backslash before * ~ ^ shows the character'},
          shape: {text: 'Shape', type: 'choice', choices: shapes},
          width: {text: 'Width', type: 'number', limit: size},
          height: {text: 'Height', type: 'number', limit: size},
          font_size: {text: 'Font size', type: 'number', limit: font},
          font_style: {text: 'Font style', type: 'choice', choices: fontStyles},
          font_color: {text: 'Font color', type: 'color'},
          border_width: {text: 'Border width', type: 'number', limit: stroke},
          border: {text: 'Border color', type: 'color'},
          fill: {text: 'Fill', type: 'color'},
          color: {text: 'Color', type: 'color'},
          line_width: {text: 'Width', type: 'number', name: 'width', limit: {step: 0.5, min: 0.1, max: 50}},
          opacity: {text: 'Opacity', type: 'number', limit: {step: 0.05, min: 0, max: 1}},
          value_size: {text: 'Font size', type: 'number', name: 'font_size', limit: font},
          value_style: {text: 'Font style', type: 'choice', name: 'font_style', choices: fontStyles},
          background: {text: 'Background', type: 'number', limit: {step: 0.1, min: 0, max: 1},
                       about: 'Opacity of the white background of the value: 0 is no background, 1 is opaque'},
          value_angle: {text: 'Angle', type: 'angle', limit: {step: 5, min: -180, max: 180},
                        about: 'Degrees, counterclockwise; 0 is horizontal'},
          line_type: {text: 'Line type', type: 'choice', choices: ['solid', 'dashed', 'dotted']},
          heads: {text: 'Heads', type: 'choice', choices: ['end', 'both', 'start', 'none']},
          value: {text: 'Show the value', type: 'check'},
          text: {text: 'Value', type: 'lines',
                 about: 'Replaces the estimate; empty: the estimate. *italic*, **bold**, ~subscript~, ^superscript^'}
        }, shown = {
          variable: ['label', 'shape', 'width', 'height', 'font_size', 'font_style', 'font_color', 'border_width',
                     'border', 'fill'],
          residual: ['label', 'text', 'shape', 'width', 'height', 'font_size', 'font_style', 'font_color', 'border_width', 'border',
                     'fill'],
          text: ['box_text', 'align', 'shape', 'width', 'height', 'font_size', 'font_style', 'font_color', 'border_width',
                 'border', 'fill'],
          arrow: ['color', 'line_width', 'opacity', 'line_type', 'heads'],
          intercept: ['label', 'text', 'width', 'font_size', 'font_style', 'font_color', 'border_width', 'border', 'fill']
        };

    function make(tag, className, text) {
      var out = document.createElement(tag);
      if (className) out.className = className;
      if (text) out.textContent = text;
      return out;
    }
    function button(text) {
      var out = make('button', 'lavdiag-button', text);
      out.type = 'button';
      return out;
    }
    var style = make('style'), panel = make('div', 'lavdiag-panel'),
        title = make('div', 'lavdiag-title', 'Override global settings'), about = make('div', 'lavdiag-about'),
        grid = make('div', 'lavdiag-fields'), note = make('div', 'lavdiag-note'),
        status = make('div', 'lavdiag-status'), row = make('div', 'lavdiag-row'), reset = button('Reset'), close = button('Close'),
        erase = button('Delete'), lineUp = make('div', 'lavdiag-row'), lineUpX = button('Line up vertically'),
        lineUpY = button('Line up horizontally'), back = button('Reset position'),
        arrows = make('div', 'lavdiag-row'), addArrow = button('Add arrow'), dropArrow = button('Delete arrow');
    style.textContent = '.lavdiag-panel {position: absolute; z-index: 11; display: none; box-sizing: border-box; ' +
      'width: 226px; max-width: calc(100% - 8px); overflow: auto; padding: 8px; background: #fff; border: 1px solid #999; ' +
      'border-radius: 4px; box-shadow: 0 2px 8px rgba(0, 0, 0, 0.3); font: 13px/1.3 sans-serif; color: #333;} ' +
      '.lavdiag-title {font-weight: bold;} .lavdiag-about {margin: 2px 0 6px 0; overflow-wrap: anywhere;} ' +
      '.lavdiag-fields {display: grid; grid-template-columns: auto minmax(0, 1fr); gap: 4px 8px; ' +
      'align-items: center;} ' +
      '.lavdiag-fields label {margin: 0; font: inherit; color: inherit; white-space: nowrap;} ' +
      '.lavdiag-fields input, .lavdiag-fields select, .lavdiag-fields textarea {box-sizing: border-box; width: 100%; ' +
      'min-width: 0; height: 24px; margin: 0; padding: 2px 4px; font: inherit; color: #000; background: #fff; ' +
      'border: 1px solid #999; border-radius: 3px;} ' +
      '.lavdiag-fields textarea {height: 40px; resize: vertical;} ' +
      '.lavdiag-fields ::placeholder {color: #767676; opacity: 1;} ' +
      '.lavdiag-fields input[type=checkbox] {width: 16px; height: 16px; accent-color: #2b7ce9;} ' +
      '.lavdiag-fields input[type=color] {flex: none; width: 30px; padding: 1px;} ' +
      '.lavdiag-fields [aria-invalid=true] {border-color: #c00; background: #fff0f0;} ' +
      '.lavdiag-fields .lavdiag-button {padding: 1px 6px;} ' +
      '.lavdiag-fields [aria-pressed=true] {color: #fff; background: #1a66cc; border-color: #1a66cc;} ' +
      '.lavdiag-panel :focus-visible {outline: 2px solid #2b7ce9; outline-offset: 1px;} ' +
      '.lavdiag-pair {display: flex; gap: 4px;} .lavdiag-warning {grid-column: 1 / -1; display: none; padding: 6px; ' +
      'font-size: 12px; background: #fff4e5; border: 1px solid #b35c00; border-radius: 3px;} .lavdiag-note {margin-top: 6px; font-size: 12px;} ' +
      '.lavdiag-status {font-size: 12px; color: #a00;} .lavdiag-row {display: flex; flex-wrap: wrap; gap: 6px; margin-top: 8px;}';
    title.id = el.id + '-override-title';
    about.id = el.id + '-override-about';
    // Not a dialog, which would have to take the focus
    panel.setAttribute('role', 'region');
    panel.setAttribute('aria-labelledby', title.id);
    panel.setAttribute('aria-describedby', about.id);
    status.setAttribute('role', 'status');
    erase.title = 'Delete the selected text boxes and arrows (or the Delete key)';
    lineUpX.title = 'One below the other: the centers get the same horizontal position';
    lineUpY.title = 'Side by side: the centers get the same vertical position';
    back.title = 'Back to the place where it was drawn; its look stays. Residuals and intercepts go back to their place beside the variable';
    addArrow.title = 'Add an arrow that starts at this text box and follows it';
    dropArrow.title = 'Delete the last arrow of this text box';
    [lineUpX, lineUpY, back].forEach(function(item) { lineUp.appendChild(item); });
    [addArrow, dropArrow].forEach(function(item) { arrows.appendChild(item); });
    [reset, erase, close].forEach(function(item) { row.appendChild(item); });
    [title, about, grid, note, status, arrows, lineUp, row].forEach(function(item) { panel.appendChild(item); });
    [style, panel].forEach(function(item) { el.appendChild(item); });

    // Colors as #rrggbb, or null for a text that is no color. The browser knows its names
    var paper = document.createElement('canvas').getContext('2d');
    function hex(text) {
      var found = ['#000000', '#ffffff'].map(function(before) {
        paper.fillStyle = before;
        paper.fillStyle = text;
        return paper.fillStyle;
      }), parts = /^rgba\\((\\d+), (\\d+), (\\d+), ([\\d.]+)\\)$/.exec(found[0]);
      if (found[0] !== found[1]) return null;
      if (!parts) return found[0].toUpperCase();
      return Number(parts[4]) === 0 ? null : '#' + parts.slice(1, 4).map(function(part) {
        return ('0' + Number(part).toString(16)).slice(-2);
      }).join('').toUpperCase();
    }
    function numberOf(text, limit) {
      var value = /^\\s*[-\\u2212]?(\\d+([.,]\\d*)?|[.,]\\d+)\\s*$/.test(text) ?
        Number(text.replace('\\u2212', '-').replace(',', '.')) : NaN;
      // Not -0
      value = Math.round(value * 1000) / 1000 + 0;
      return value >= limit.min && value <= limit.max ? value : null;
    }

    // The chosen elements
    function isShown(id) {
      var node = net.body.nodes[id];
      return !!node && !node.options.hidden;
    }
    function lineItem() {
      return data.edges.get().find(function(item) { return net.lavDiagKey(item) === chosen.line; });
    }
    // Is the line the loop of a variance?
    function isLoop() {
      var item = lineItem();
      return item.from === item.to;
    }

    // Current values, those by hand and those that an empty field would mean
    function currentOf(field) {
      if (chosen.line) {
        var item = lineItem(), own = item.lavDiagModel || item, given = edits[chosen.line] || {}, usual = net.lavDiagValues,
            now = {
              text: values.realOf(item),
              color: hex((own.color || {}).color || '#000000'),
              opacity: (own.color || {}).opacity === undefined ? 1 : own.color.opacity,
              value_size: (item.font || {}).size || 14, value_style: usual.font_style, background: usual.background,
              value_angle: isLoop() && usual.value_angle === 'along' ? 0 : usual.value_angle, line_width: own.width
            };
        return [{given: field.key === 'text' ? values.textOf(item) : given[field.name], now: now[field.key]}];
      }
      return chosen.nodes.map(function(id) {
        if (notes.has(id)) return {given: notes.given(id)[field.name], now: notes.now(id)[field.name]};
        var item = data.nodes.get(id), node = net.body.nodes[id], base = tools.baseOf(item), look = looks[id] || {},
            now;
        node.distanceToBorder(net.canvas.getContext(), 0);
        now = {
          text: base.label, label: (base.label || '').trim(), shape: base.shape, width: node.shape.width, height: node.shape.height,
          font_size: (item.font || {}).size, font_style: base.font.style || 'plain', font_color: hex(base.font.color),
          border_width: base.borderWidth === null ? 1.5 : base.borderWidth,
          border: hex(base.color.border), fill: hex(base.color.background)
        };
        if (item.shape === 'triangle') now.width = 2.3 * item.size;
        return {given: field.key === 'text' ? values.textOf(item) : look[field.name], now: now[field.key]};
      });
    }
    // The value that all have, or undefined
    function common(values, name) {
      return values.every(function(value) { return value[name] === values[0][name]; }) ? values[0][name] : undefined;
    }

    function change(field, value) {
      var changes = {}, ids = chosen.nodes;
      if (field.key === 'text') {
        ids = chosen.line ? lineItem() : data.nodes.get(ids[0]);
        values.setText(ids, value);
        graph.myclick({nodes: []});
        if (chosen.line) return net.lavDiagSetLines([net.lavDiagLine(ids)]);
        return net.lavDiagSetNodes([Object.assign({}, net.lavDiagNode(ids), {x: undefined, y: undefined})]);
      }
      changes[field.name] = value;
      if (chosen.line) return net.lavDiagRestyle(chosen.line, changes);
      // The height of circles is their width
      if (field.key === 'height') {
        ids = ids.filter(function(id) {
          return tools.shapeOf(data.nodes.get(id), looks[id] || {}) !== 'circle';
        });
      }
      apply(ids, changes);
    }
    // null instead of `changes` resets the look
    function apply(ids, changes) {
      var own = ids.filter(notes.has), others = ids.filter(function(id) { return !notes.has(id); });
      if (others.length) tools.setLook(others, changes);
      if (own.length) if (changes) notes.set(own, changes); else notes.reset(own);
    }

    // Fields
    Object.keys(fields).forEach(function(key) {
      var field = fields[key], id = el.id + '-override-' + key, isNumber = field.type === 'number' || field.type === 'angle';
      field.key = key;
      field.name = field.name || key;
      field.label = make('label', '', field.text);
      field.label.htmlFor = id;
      field.input = make(field.type === 'lines' ? 'textarea' : field.type === 'choice' ? 'select' : 'input');
      field.input.id = id;
      if (field.about) field.label.title = field.input.title = field.about;
      field.box = field.input;
      function pair(first, second) {
        field.box = make('div', 'lavdiag-pair');
        field.box.appendChild(first);
        field.box.appendChild(second);
      }
      function read() {
        var text = field.input.value, value;
        if (field.type === 'check') value = field.input.checked ? undefined : false;
        else if (text.trim() === '' && field.type !== 'lines' || text === '') value = undefined;
        else if (isNumber) value = numberOf(text, field.limit);
        else if (field.type === 'color') value = hex(text.trim());
        else value = text;
        field.input.setAttribute('aria-invalid', String(value === null));
        status.textContent = value !== null ? '' : field.type === 'color' ?
          'Not a color. Use a code such as #1F77B4.' :
          field.text + ' must be a number from ' + field.limit.min + ' to ' + field.limit.max + '.';
        if (value !== null) change(field, value);
      }
      field.input.addEventListener(field.type === 'check' || field.type === 'choice' ? 'change' : 'input', read);
      if (key === 'text') field.input.spellcheck = false;
      if (field.type === 'check') field.input.type = 'checkbox';
      if (isNumber || field.type === 'color') {
        field.input.type = 'text';
        field.input.autocomplete = 'off';
        field.input.spellcheck = false;
      }
      if (isNumber) {
        // Some keypads for numbers have no minus sign
        if (field.type === 'number') field.input.inputMode = 'decimal';
        field.input.addEventListener('keydown', function(event) {
          var sign = {ArrowUp: 1, ArrowDown: -1}[event.key], limit = field.limit, value;
          if (!sign) return;
          event.preventDefault();
          value = numberOf(field.input.value || field.input.placeholder, limit);
          if (value === null && field.type === 'angle' && field.input.value === '') value = 0;
          if (value === null) return;
          value = Math.min(limit.max, Math.max(limit.min, value + sign * limit.step));
          field.input.value = String(Math.round(value * 1000) / 1000);
          read();
        });
      }
      if (field.type === 'angle') {
        field.toggle = button('along');
        field.toggle.setAttribute('aria-label', 'Along the line');
        field.toggle.title = 'Along the line: the value is parallel to it and follows when it moves';
        field.toggle.addEventListener('click', function() {
          var isAlong = field.toggle.getAttribute('aria-pressed') === 'true', isUsual = net.lavDiagValues.value_angle === 'along';
          status.textContent = '';
          change(field, isAlong ? (isUsual ? 0 : undefined) : isUsual ? undefined : 'along');
          refresh(true);
        });
        pair(field.input, field.toggle);
      }
      if (field.type === 'color') {
        field.swatch = make('input');
        field.swatch.type = 'color';
        field.swatch.setAttribute('aria-label', field.text + ', color picker');
        field.swatch.addEventListener('input', function() {
          field.input.value = field.swatch.value.toUpperCase();
          read();
        });
        pair(field.swatch, field.input);
        if (key === 'fill') {
          field.none = button('none');
          field.none.setAttribute('aria-label', 'No fill');
          field.none.addEventListener('click', function() {
            field.input.value = '';
            read();
            refresh(true);
          });
          field.box.appendChild(field.none);
        }
      }
      if (field.type === 'choice') [''].concat(field.choices).forEach(function(choice) {
        var option = make('option', '', choice.replace('.', ' '));
        option.value = choice;
        field.input.appendChild(option);
      });
    });

    // Before the first edit of a value: a warning with a choice. Until then, its field is read-only
    var warning = make('div', 'lavdiag-warning'), anyway = button('Edit anyway'), cancel = button('Cancel'), isAllowed = false;
    (function() {
      var input = fields.text.input, text = make('div', '', 'The value will no longer follow the estimates of the model, ' +
            'and a saved SVG does not mark it.'), row = make('div', 'lavdiag-row');
      text.id = el.id + '-override-warning';
      warning.tabIndex = -1;
      warning.setAttribute('role', 'alertdialog');
      warning.setAttribute('aria-label', 'Edit a value');
      warning.setAttribute('aria-describedby', text.id);
      [anyway, cancel].forEach(function(item) { row.appendChild(item); });
      [text, row].forEach(function(item) { warning.appendChild(item); });
      function ask(event) {
        if (!input.readOnly) return;
        event.preventDefault();
        warning.style.display = 'block';
        place(true);
        // Not a button, which the next typed space would press
        warning.focus();
        warning.scrollIntoView({block: 'nearest'});
      }
      function answer(isYes) {
        isAllowed = isYes;
        warning.style.display = 'none';
        lock();
        place(true);
        input.focus();
        if (isYes) input.setSelectionRange(input.value.length, input.value.length);
      }
      ['click', 'paste', 'cut', 'drop'].forEach(function(name) { input.addEventListener(name, ask); });
      input.addEventListener('keydown', function(event) {
        var isTyped = event.key.length === 1 ? !(event.ctrlKey || event.metaKey) || event.altKey :
          ['Backspace', 'Delete', 'Enter', 'Process'].indexOf(event.key) >= 0;
        if (isTyped && !event.repeat) ask(event);
      });
      input.addEventListener('blur', function() {
        isAllowed = false;
        if (!isOpen || !grid.contains(input)) return;
        lock();
        // An emptied field shows the estimate again
        refresh(false);
      });
      anyway.addEventListener('click', function() { answer(true); });
      cancel.addEventListener('click', function() { answer(false); });
      warning.addEventListener('keydown', function(event) {
        if (event.key !== 'Escape') return;
        event.stopPropagation();
        answer(false);
      });
    })();
    function lock() { fields.text.input.readOnly = !(isAllowed || values.wasEdited()); }
    function hasResults() { return !!net.lavDiagHasResults && net.lavDiagHasResults(); }
    // What the fields depend on, besides the chosen elements
    function signature() { return JSON.stringify([net.lavDiagGroupNow(), hasResults()]); }

    function isAllNotes() { return chosen.nodes.length > 0 && chosen.nodes.every(notes.has); }

    // Lining up. What moves with its variable does not count, and arrows have no center
    function counted() {
      return chosen.nodes.filter(function(id) {
        return notes.kind(id) !== 'arrow' && chosen.nodes.indexOf(data.nodes.get(id).attached_to) < 0;
      });
    }
    function lineUpNodes(axis) {
      var ids = counted(), nodes = net.body.nodes, step = net.lavDiagGrid ? net.lavDiagGridStep : 1,
          places = ids.map(function(id) { return nodes[id][axis]; }),
          goal = Math.round((Math.min.apply(null, places) + Math.max.apply(null, places)) / 2 / step) * step;
      function move(id, by) {
        net.moveNode(id, nodes[id].x + (axis === 'x' ? by : 0), nodes[id].y + (axis === 'y' ? by : 0));
      }
      // As when a variable is dragged
      data.nodes.forEach(function(item) {
        var i = ids.indexOf(item.attached_to);
        if (i >= 0 && ids.indexOf(item.id) < 0) move(item.id, goal - places[i]);
      });
      ids.forEach(function(id, i) { move(id, goal - places[i]); });
      net.body.emitter.emit('lavDiagMoved');
      net.redraw();
    }
    // Buttons about places and linked arrows
    function setButtons() {
      var isBox = chosen.nodes.length === 1 && notes.kind(chosen.nodes[0]) === 'text', hasNodes = !chosen.nodes.every(notes.has);
      lineUpX.style.display = lineUpY.style.display = counted().length > 1 ? '' : 'none';
      back.style.display = hasNodes ? '' : 'none';
      back.disabled = !net.lavDiagLayout.isMoved(chosen.nodes);
      lineUp.style.display = hasNodes || counted().length > 1 ? '' : 'none';
      arrows.style.display = isBox ? '' : 'none';
      dropArrow.disabled = !isBox || !notes.arrowsOf(chosen.nodes[0]).length;
    }
    back.addEventListener('click', function() { net.lavDiagLayout.reset(chosen.nodes); });
    addArrow.addEventListener('click', function() { notes.addArrowTo(chosen.nodes[0]); });
    dropArrow.addEventListener('click', function() { notes.remove(notes.arrowsOf(chosen.nodes[0]).slice(-1)); });
    lineUpX.addEventListener('click', function() { lineUpNodes('x'); });
    lineUpY.addEventListener('click', function() { lineUpNodes('y'); });

    // The fields of the chosen elements
    function build() {
      var keys, item, kinds, names;
      built = signature();
      if (chosen.line) {
        item = lineItem();
        keys = ['color', 'line_width', 'opacity'].concat(!tools.hasValue(item.op) ? [] :
          ['text', 'value_size', 'value_style', 'background', 'value_angle', 'value']).filter(function(key) {
            return key !== 'text' || item.layer !== 'mi' && !hasResults();
          });
        names = (item.op === 'residual' ? 'Arrow of the residual: ' : 'Line: ') + net.lavDiagName(chosen.line) +
          (item.layer === 'mi' ? ' (modification index)' : '');
      } else {
        item = data.nodes.get(chosen.nodes[0]);
        kinds = chosen.nodes.map(function(id) {
          return tools.kindOf(data.nodes.get(id)).replace(/latent|observed/, 'variable');
        });
        keys = shown[kinds[0]].filter(function(key) {
          return kinds.every(function(kind) { return shown[kind].indexOf(key) >= 0; }) &&
            (key !== 'label' || kinds.length === 1 && (kinds[0] === 'variable' || net.lavDiagHasLabel(item))) &&
            (key !== 'text' || kinds.length === 1 && !net.lavDiagHasLabel(item) && !hasResults());
        });
        names = kinds.length > 1 ? kinds.length + ' selected elements' :
          notes.has(item.id) ? 'An annotation, not a part of the model' + (net.lavDiagHasTabs ? '; in all groups' : '') :
          {variable: 'Variable: ', residual: 'Residual of ', intercept: 'Intercept of '}[kinds[0]] +
          (item.attached_to || item.id);
      }
      title.textContent = !isAllNotes() ? 'Override global settings' : kinds.every(function(kind) { return kind === kinds[0]; }) ?
        {text: 'Text box', arrow: 'Arrow'}[kinds[0]] : 'Annotations';
      reset.title = isAllNotes() ? 'Back to the usual look; text, place and form stay' : 'Back to the global settings; the place stays';
      reset.style.display = keys.length ? '' : 'none';
      erase.style.display = chosen.nodes.some(notes.has) ? '' : 'none';
      setButtons();
      about.textContent = names;
      status.textContent = '';
      grid.textContent = '';
      keys.forEach(function(key) {
        fields[key].input.setAttribute('aria-invalid', 'false');
        grid.appendChild(fields[key].label);
        grid.appendChild(fields[key].box);
        if (key === 'text') grid.appendChild(warning);
      });
      warning.style.display = 'none';
      isAllowed = false;
      lock();
      refresh(true);
      place(false);
    }
    // The values of the fields. The one that is being edited keeps its text
    function refresh(isNew) {
      var all = chosen.nodes.map(function(id) { return tools.shapeOf(data.nodes.get(id), looks[id] || {}); }),
          isCircle = all.length > 0 && all.every(function(shape) { return shape === 'circle'; }), item,
          // Residuals and intercepts can be empty
          hasText = chosen.nodes.every(function(id) {
            var item = data.nodes.get(id);
            return !item.attached_to || !!item.label;
          });
      isDirty = false;
      Object.keys(fields).forEach(function(key) {
        var field = fields[key], input = field.input, values, given, now, isDifferent;
        if (!grid.contains(input)) return;
        values = currentOf(field);
        given = common(values, 'given');
        now = common(values, 'now');
        isDifferent = given === undefined && values.some(function(value) { return value.given !== undefined; });
        if (key === 'height') field.label.style.display = field.box.style.display = isCircle ? 'none' : '';
        if (/^font_/.test(key)) field.label.style.display = field.box.style.display = hasText ? '' : 'none';
        if (key === 'width') field.label.textContent = isCircle ? 'Size' : 'Width';
        if (field.type === 'check') {
          input.checked = given !== false;
        } else if (field.type === 'choice') {
          input.options[0].textContent = (isAllNotes() ? 'Default' : 'Global') + (now ? ' (' + now.replace('.', ' ') + ')' : '');
          input.value = given || '';
          if (isDifferent) input.selectedIndex = -1;
        } else {
          if (field.toggle) {
            field.toggle.setAttribute('aria-pressed', String((given === undefined ? now : given) === 'along'));
            field.toggle.style.display = isLoop() ? 'none' : '';
            if (given === 'along') {
              now = given;
              given = undefined;
            }
          }
          if (typeof now === 'number') now = Math.round(now * 100) / 100;
          // Boxes without these have no fill and the size of their text
          if (isAllNotes() && /^(fill|width|height)$/.test(key) && !now) now = key === 'fill' ? 'none' : 'auto';
          input.placeholder = isDifferent || now === undefined ? 'different' : now;
          if (isNew || document.activeElement !== input) {
            // The estimate is there to be changed
            input.value = given !== undefined ? given : key === 'text' ? now || '' : '';
            input.setAttribute('aria-invalid', 'false');
          }
          if (field.swatch) field.swatch.value = (given || (now === 'none' ? '#ffffff' : now) || '#000000').toLowerCase();
          if (field.none) field.none.style.display = isAllNotes() && given ? '' : 'none';
        }
      });
      item = chosen.line && lineItem();
      if (grid.contains(fields.text.input)) {
        var value = currentOf(fields.text)[0];
        note.textContent = (value.given === undefined ? '' : 'Estimate: ' + value.now.replace(/\\n/g, ' ') + '. ') +
          'Value: *italic*, **bold**, ~sub~, ^super^' +
          (net.lavDiagHasTabs ? '; only in the group ' + net.lavDiagGroupNow() : '') + '.';
      } else {
        note.textContent = item ? !tools.hasValue(item.op) ? '' : 'The value is a result and cannot be changed.' :
          grid.contains(fields.box_text.input) ? 'Text: *italic*, **bold**, ~sub~, ^super^. With a width, long lines are broken.' :
          grid.contains(fields.label.input) ? 'Label: *italic*, **bold**, ~sub~, ^super^' : '';
      }
      if (item && net.lavDiagHasOwnLook && !net.lavDiagHasOwnLook(item)) {
        note.textContent += ' This view has its own colors, widths and values; yours are shown with Model: Show.';
      }
    }

    // Places, in pixels from the upper left corner of the element
    function frame() {
      var a = el.getBoundingClientRect(), b = canvas.getBoundingClientRect();
      return {left: b.left - a.left - el.clientLeft, top: b.top - a.top - el.clientTop,
              width: b.width, height: b.height};
    }
    function rectOf(x0, y0, x1, y1, space) {
      var a = net.canvas.canvasToDOM({x: x0, y: y0}), b = net.canvas.canvasToDOM({x: x1, y: y1});
      return {left: a.x - space, top: a.y - space, right: b.x + space, bottom: b.y + space};
    }
    function overlapOf(a, b) {
      return Math.max(0, Math.min(a.right, b.right) - Math.max(a.left, b.left)) *
        Math.max(0, Math.min(a.bottom, b.bottom) - Math.max(a.top, b.top));
    }
    // What the panel should not cover: the chosen nodes; the handles, the value and the way of the chosen line; the
    // place of the click, where the second one of a double click will be
    function scene() {
      var line = chosen.line && net.lavDiagLineAt(chosen.line), arrows = chosen.nodes.filter(function(id) {
            return notes.kind(id) === 'arrow';
          }), out = chosen.nodes.filter(function(id) { return arrows.indexOf(id) < 0; }).map(function(id) {
        var node = net.body.nodes[id], w = node.shape.width / 2, h = node.shape.height / 2;
        return rectOf(node.x - w, node.y - h, node.x + w, node.y + h, 6);
      });
      function add(space) { return function(p) { out.push(rectOf(p.x, p.y, p.x, p.y, space)); }; }
      chosen.nodes.forEach(function(id) { if (notes.kind(id) === 'text') arrows = arrows.concat(notes.arrowsOf(id)); });
      arrows.forEach(function(id) { notes.pointsOf(id).forEach(add(10)); });
      if (line) {
        line.handles.concat(line.at).forEach(add(10));
        line.points.forEach(add(6));
        if (line.value) out.push(rectOf(line.value.left, line.value.top, line.value.right, line.value.bottom, 4));
      }
      if (clicked) add(10)(clicked);
      return out;
    }
    // Shares of the free width and height, the best places first: corners, sides, and all others
    var places = [[1, 0], [0, 0], [1, 1], [0, 1]], parts = [0.25, 0.5, 0.75];
    [1, 0].forEach(function(x) { parts.forEach(function(y) { places.push([x, y]); }); });
    [0, 1].forEach(function(y) { parts.forEach(function(x) { places.push([x, y]); }); });
    parts.forEach(function(x) { parts.forEach(function(y) { places.push([x, y]); }); });
    function place(isKept) {
      var area = frame(), covered, w, h, best = null, free, lowest;
      if (!isOpen) return;
      covered = scene();
      // A low canvas has no room for all fields. The panel then also covers what is above and below it
      panel.style.maxHeight = el.clientHeight - 8 + 'px';
      w = panel.offsetWidth;
      h = panel.offsetHeight;
      free = area.height - h - 8;
      lowest = el.clientHeight - h - 4;
      places.forEach(function(share, i) {
        var left = 4 + share[0] * (area.width - w - 8),
            top = free < 0 ? Math.min(4, lowest - area.top) : 4 + share[1] * free,
            box = {left: left, top: top, right: left + w, bottom: top + h},
            cost = covered.reduce(function(sum, other) { return sum + overlapOf(box, other); }, 0) +
              (i === corner ? 0 : 1 + i / 10 + (i < 4 ? 0 : i < 16 ? 50 : 200));
        if (isKept && i === corner) cost = -1;
        if (!best || cost < best.cost) best = {cost: cost, left: left, top: top, index: i};
      });
      corner = best.index;
      panel.style.left = Math.max(4, area.left + best.left) + 'px';
      panel.style.top = area.top + best.top + 'px';
    }

    function hide() {
      isWaiting = false;
      if (!isOpen) return;
      isOpen = net.lavDiagIsEditing = false;
      chosen = {nodes: [], line: null};
      panel.style.display = 'none';
      notes.purge([]);
      net.redraw();
    }
    // Opens the panel for these nodes or this line, or closes it if there are none. `point` is the place of a click
    function show(nodes, line, point) {
      nodes = nodes.filter(isShown);
      if (!nodes.length && line === null) return hide();
      if (!isOpen && net.lavDiagHideCode) net.lavDiagHideCode();
      chosen = {nodes: nodes, line: nodes.length ? null : line};
      notes.purge(nodes);
      clicked = point || null;
      isWaiting = false;
      isOpen = net.lavDiagIsEditing = true;
      panel.style.display = 'block';
      // The diagram can be drawn before the new fields are there
      grid.textContent = '';
      if (nodes.length) net.lavDiagMark(true);
      build();
      if (point) {
        // As long as vis.js waits for the second click
        panel.style.pointerEvents = 'none';
        clearTimeout(passing);
        passing = setTimeout(function() { panel.style.pointerEvents = ''; }, 300);
      }
      net.redraw();
    }
    net.lavDiagStopEditing = hide;
    // The only time that the panel takes the focus: the text is what comes next
    function focusText() {
      fields.box_text.input.focus();
      fields.box_text.input.select();
    }
    net.lavDiagAdd = function(kind) {
      var id;
      net.lavDiagCalm();
      net.lavDiagDropLine();
      notes.purge([]);
      id = notes.add(kind);
      net.selectNodes([id], false);
      show([id], null);
      if (kind === 'text') focusText();
    };
    // All nodes of the model that are shown, as with Shift; if they are selected already, none. Without annotations, which
    // the Delete key would remove
    net.lavDiagSelectAll = function() {
      var ids = net.body.nodeIndices.filter(function(id) { return isShown(id) && !notes.has(id); }),
          selected = net.getSelectedNodes(), isAll = net.lavDiagIsMarked() && selected.length === ids.length &&
            ids.every(function(id) { return selected.indexOf(id) >= 0; });
      hide();
      net.lavDiagCalm();
      net.lavDiagDropLine();
      if (isAll) return net.lavDiagMark(false);
      net.selectNodes(ids, false);
      show(ids, null);
    };
    net.on('doubleClick', function(event) {
      if (isOpen && chosen.nodes.length === 1 && notes.kind(chosen.nodes[0]) === 'text' &&
          String(event.nodes) === String(chosen.nodes)) focusText();
    });
    // Never a node of the model
    function removeNotes() {
      var others = chosen.nodes.filter(function(id) { return !notes.has(id); });
      notes.remove(chosen.nodes.filter(notes.has));
      show(others, null);
    }
    function onDelete(event) {
      if (!isOpen || !/^(Delete|Backspace)$/.test(event.key) || event.ctrlKey || event.metaKey || event.altKey) return;
      if (event.target.closest && event.target.closest('input, textarea, select, [contenteditable]')) return;
      if (!chosen.nodes.some(notes.has)) return;
      event.preventDefault();
      removeNotes();
    }

    // What is clicked and dragged. This runs after the handlers of visNetwork and .js_edit_edges()
    net.on('click', function(event) { show(event.nodes, net.lavDiagSelectedLine(), event.pointer.canvas); });
    net.body.emitter.on('lavDiagRestored', function() { if (isOpen && chosen.line) refresh(true); });
    net.on('dragEnd', function(event) {
      if (isOpen && event.nodes.length && String(event.nodes) !== String(chosen.nodes)) show(event.nodes, null);
    });
    // Selected with Shift
    net.body.emitter.on('lavDiagMarked', function() {
      if (!isShift) return show(net.getSelectedNodes(), null);
      hide();
      isWaiting = true;
    });
    function release() {
      isShift = false;
      if (isWaiting) show(net.getSelectedNodes(), null);
    }
    document.addEventListener('keydown', function(event) { if (event.key === 'Shift') isShift = true; }, true);
    document.addEventListener('keyup', function(event) { if (event.key === 'Shift') release(); }, true);
    // The key can be released where the page does not see it
    document.addEventListener('mousemove', function(event) { if (isShift && !event.shiftKey) release(); }, true);
    window.addEventListener('blur', release);

    data.nodes.on('*', function() { isDirty = true; });
    data.edges.on('*', function() { isDirty = true; });
    net.on('resize', function() { place(true); });
    net.on('afterDrawing', function() {
      if (net.lavDiagSaving || !isOpen) return;
      if (!(chosen.line ? net.lavDiagLineAt(chosen.line) : chosen.nodes.every(isShown))) {
        // Not in this group or view
        show(chosen.nodes, null);
      }
      if (isOpen && signature() !== built) build();
      if (isOpen && isDirty) refresh(false);
      if (isOpen) setButtons();
    });

    // The tooltip of the element would cover the panel
    panel.addEventListener('mouseenter', function() {
      clearInterval(net.interactionHandler.popupTimer);
      net.body.emitter.emit('hidePopup');
    });
    close.addEventListener('click', hide);
    erase.addEventListener('click', removeNotes);
    reset.addEventListener('click', function() {
      if (chosen.line) net.lavDiagRestyle(chosen.line, null); else apply(chosen.nodes, null);
      status.textContent = '';
      refresh(true);
    });
    panel.addEventListener('keydown', function(event) {
      if (event.key === 'Escape') hide();
      onDelete(event);
      event.stopPropagation();
    });
    document.addEventListener('keydown', onDelete);
    document.addEventListener('keydown', function(event) { if (event.key === 'Escape' && isOpen) hide(); });
  }"
}
