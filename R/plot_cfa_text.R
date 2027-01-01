# Text of plot_cfa(): font styles, the Markdown of own labels, and the background and angle of the values on lines.
#
# Own labels (`node_labels`, `label` in a list given as `layout`, the panel) can have *italic*, **bold**, ~subscript~ and
# ^superscript^. The data of the diagram keep the source text. `.parse_label()` and `.js_parse_label()` read it in the
# same way: if one of them changes, change the other one too.

.font_styles <- c("plain", "bold", "italic", "bold.italic")
# How much wider bold text counts, and the size of sub- and superscripts. `.js_label_text()` and `.js_node_looks()` get
# them too
.bold_width  <- 1.1
.script_size <- 0.7

# Arguments ------------------------------------------------------------------------------------

#' Check `value_style`, `value_background` and `value_angle` of plot_cfa()
#'
#' @return List with `font_style`, `background` and `value_angle`, the names of the columns of `layout$edges`.
#' @noRd
#' @keywords internal
.check_value_look <- function(value_style, value_background, value_angle) {
  if (!is.character(value_style) || length(value_style) != 1L || !value_style %in% .font_styles) {
    rlang::abort(paste0("`value_style` must be one of ", paste0("\"", .font_styles, "\"", collapse = ", "), "."))
  }
  is_number <- function(x, low, high) is.numeric(x) && length(x) == 1L && !is.na(x) && x >= low && x <= high
  if (!is_number(value_background, 0, 1)) {
    rlang::abort("`value_background` must be one number from 0 (no background) to 1 (opaque).")
  }
  if (!identical(value_angle, "along") && !is_number(value_angle, -180, 180)) {
    rlang::abort("`value_angle` must be one number of degrees from -180 to 180, or \"along\".")
  }
  list(font_style = value_style, background = value_background, value_angle = value_angle)
}

#' Check `value_place` of plot_cfa()
#'
#' @return Character vector with the names `residual` and `intercept`.
#' @noRd
#' @keywords internal
.check_value_place <- function(value_place) {
  out <- c(residual = "node", intercept = "line")
  nms <- names(value_place)
  if (!is.character(value_place) || length(value_place) == 0L || !all(value_place %in% c("node", "line")) ||
      (is.null(nms) && length(value_place) != 1L)) {
    rlang::abort(paste0("`value_place` must be \"node\" or \"line\", or a vector of these values with the names ",
                        "\"residual\" and/or \"intercept\"."))
  }
  if (is.null(nms)) {
    out[] <- value_place
    return(out)
  }
  if (!all(nms %in% names(out)) || anyDuplicated(nms) > 0L) {
    rlang::abort("The names of `value_place` must be \"residual\" and/or \"intercept\", each at most once.")
  }
  out[nms] <- value_place
  out
}

#' Check `part_labels` of plot_cfa()
#'
#' @param given Did the user give the argument?
#' @return List with `residual` and `intercept`, each a text or a function, and `given`, the names that the user gave.
#' @noRd
#' @keywords internal
.check_part_labels <- function(part_labels, given) {
  out <- list(residual = "e", intercept = "1")
  nms <- names(part_labels)
  if (!(is.character(part_labels) || is.list(part_labels)) || is.data.frame(part_labels) ||
      (length(part_labels) > 0L && (is.null(nms) || !all(nms %in% names(out)) || anyDuplicated(nms) > 0L))) {
    rlang::abort(paste0("`part_labels` must be a vector or list with the names \"residual\" and/or \"intercept\", ",
                        "each at most once, e.g. c(residual = \"e\", intercept = \"1\")."))
  }
  for (part in nms) {
    label <- part_labels[[part]]
    if (!is.function(label) && !(is.character(label) && length(label) == 1L && !is.na(label))) {
      rlang::abort(paste0("`part_labels$", part, "` must be one text, or a function that returns one text for each ",
                          "name of a variable."))
    }
    out[[part]] <- label
  }
  c(out, list(given = if (given) as.character(nms)))
}

#' Texts in the nodes of residuals and intercepts
#'
#' The value if it is there, otherwise the label. The names that a function gets are those of all groups in the order
#' of the model, observed variables first as in the parameter table of lavaan, so that the labels are the same in
#' all groups.
#' @param parts Tibble from `.diagram_parts()`.
#' @param place Result of `.check_value_place()`.
#' @param labels Result of `.check_part_labels()`.
#' @param variables Names of all variables in this order.
#' @param numbers List from `.check_numbers()`.
#' @return `parts` with the columns `on_line`, is the value on the line, and `text`, `NA` for loops.
#' @noRd
#' @keywords internal
.label_parts <- function(parts, place, labels, variables, numbers) {
  parts$on_line <- parts$part == "loop" | place[parts$part] %in% "line"
  parts$text    <- ifelse(parts$part == "loop", NA_character_,
                          .value_text(parts$est, ifelse(parts$part == "intercept", "~1", "~~"), numbers))
  for (part in names(place)) {
    here <- parts$part == part
    if (!any(here)) next
    if (place[[part]] == "node") {
      if (part %in% labels$given) {
        rlang::warn(paste0("`part_labels` for ", part, "s is ignored, because their values are in the nodes. Use ",
                           "`value_place = c(", part, " = \"line\")`."))
      }
      next
    }
    ids   <- intersect(variables, parts$id[here])
    label <- labels[[part]]
    if (is.function(label)) {
      label <- label(ids)
      if (!is.character(label) || length(label) != length(ids) || anyNA(label)) {
        rlang::abort(paste0("The function given as `part_labels$", part, "` must return one text for each of the ",
                            length(ids), " names of variables that it gets, without missing values."))
      }
    }
    label <- gsub("\r\n?", "\n", rep_len(as.vector(label), length(ids)))
    parts$text[here] <- label[match(parts$id[here], ids)]
  }
  parts
}

# Markdown -------------------------------------------------------------------------------------

#' Read the Markdown of an own label
#'
#' Only `*italic*`, `**bold**`, `***both***`, `~subscript~` and `^superscript^`; a backslash before `*`, `~` or `^`
#' shows this character. Several of the same characters are one marker: up to three `*`, but only one `~` or `^`.
#' A marker opens before a character that is no space and closes after one. It closes the last open marker of its kind;
#' `***` is `**` and `*` in any order. What was opened in between, or never finds its partner, stays as text. A space
#' or line break ends the search for the partner of `~` and `^`, and none of them can contain another one.
#' @param label One label.
#' @return List of vectors with one element per character that is shown, also `"\n"`: `char`, `bold`, `italic` and
#'   `script` (`""`, `"sub"` or `"super"`).
#' @noRd
#' @keywords internal
.parse_label <- function(label) {
  char <- strsplit(label, "")[[1]]
  n    <- length(char)
  bold <- italic <- dropped <- logical(n)
  script <- character(n)
  open <- list()
  is_space <- char %in% c(" ", "\t", "\n")
  is_mark  <- char %in% c("*", "~", "^")

  i <- 1L
  while (i <= n) {
    if (char[i] == "\\" && i < n && is_mark[i + 1L]) {
      dropped[i] <- TRUE
      i <- i + 2L
      next
    }
    if (is_space[i]) open <- open[vapply(open, function(o) o$char == "*", NA)]
    if (!is_mark[i]) {
      i <- i + 1L
      next
    }
    last <- i
    while (last < n && char[last + 1L] == char[i]) last <- last + 1L
    run  <- list(char = char[i], from = i, to = last)
    size <- function(x) x$to - x$from + 1L
    if (size(run) <= if (run$char == "*") 3L else 1L) {
      while (i > 1L && !is_space[i - 1L] && size(run) > 0L) {
        # A single star has no part in a double one
        k <- which(vapply(open, function(o) {
          o$char == run$char && (size(o) == size(run) || max(size(o), size(run)) == 3L)
        }, NA))
        if (length(k) == 0L) break
        k <- max(k)
        o <- open[[k]]
        used   <- min(size(o), size(run))
        inside <- seq_len(run$from - o$to - 1L) + o$to
        if (run$char == "*") {
          if (used != 2L) italic[inside] <- TRUE
          if (used != 1L) bold[inside] <- TRUE
        } else {
          script[inside] <- if (run$char == "~") "sub" else "super"
        }
        dropped[c(o$to - seq_len(used) + 1L, run$from + seq_len(used) - 1L)] <- TRUE
        o$to     <- o$to - used
        run$from <- run$from + used
        open <- c(open[seq_len(k - 1L)], if (size(o) > 0L) list(o))
        if (run$char != "*") open <- open[vapply(open, function(o) o$char == "*", NA)]
      }
      if (size(run) > 0L && last < n && !is_space[last + 1L]) open <- c(open, list(run))
    }
    i <- last + 1L
  }
  lapply(list(char = char, bold = bold, italic = italic, script = script), `[`, !dropped)
}

#' JavaScript that reads the Markdown of an own label
#'
#' A function of the label. It returns one array per line, with one object per character that is shown: `ch`, `bold`,
#' `italic` and `script`. The rules are those of `.parse_label()`.
#' @noRd
#' @keywords internal
.js_parse_label <- function() {
  "function(label) {
    var items = Array.from(label).map(function(ch) { return {ch: ch, bold: false, italic: false, script: ''}; }),
        n = items.length, open = [], i = 0, lines = [[]];
    function isSpace(i) { return /[ \\t\\n]/.test(items[i].ch); }
    function isMark(i) { return /[*~^]/.test(items[i].ch); }
    function isStar(run) { return run.ch === '*'; }
    function size(run) { return run.to - run.from + 1; }
    while (i < n) {
      if (items[i].ch === '\\\\' && i < n - 1 && isMark(i + 1)) {
        items[i].isDropped = true;
        i += 2;
        continue;
      }
      if (isSpace(i)) open = open.filter(isStar);
      if (!isMark(i)) {
        i++;
        continue;
      }
      var last = i, run, k, o, used, j;
      while (last < n - 1 && items[last + 1].ch === items[i].ch) last++;
      run = {ch: items[i].ch, from: i, to: last};
      if (size(run) <= (isStar(run) ? 3 : 1)) {
        while (i > 0 && !isSpace(i - 1) && size(run) > 0) {
          for (k = open.length - 1; k >= 0; k--) {
            // A single star has no part in a double one
            if (open[k].ch === run.ch && (size(open[k]) === size(run) || Math.max(size(open[k]), size(run)) === 3)) break;
          }
          if (k < 0) break;
          o = open[k];
          used = Math.min(size(o), size(run));
          for (j = o.to + 1; j < run.from; j++) {
            if (!isStar(run)) items[j].script = run.ch === '~' ? 'sub' : 'super';
            if (isStar(run) && used !== 2) items[j].italic = true;
            if (isStar(run) && used !== 1) items[j].bold = true;
          }
          for (j = 0; j < used; j++) items[o.to - j].isDropped = items[run.from + j].isDropped = true;
          o.to -= used;
          run.from += used;
          open = open.slice(0, size(o) > 0 ? k + 1 : k);
          if (!isStar(run)) open = open.filter(isStar);
        }
        if (size(run) > 0 && last < n - 1 && !isSpace(last + 1)) open.push(run);
      }
      i = last + 1;
    }
    items.forEach(function(item) {
      if (item.ch === '\\n') lines.push([]); else if (!item.isDropped) lines[lines.length - 1].push(item);
    });
    return lines;
  }"
}

# Browser --------------------------------------------------------------------------------------

#' JavaScript for the text in a triangle
#'
#' A function of a node. vis.js draws the label of a triangle below it, like that of all shapes of a given size. Here it is
#' inside, where it has the same distance from all three sides, or at least on the lower side, if it is too long.
#' `.label_font()` finds the font for this place. The text is drawn together with the triangle, so it is in the SVG too,
#' and it does not count for the size of the node.
#' @noRd
#' @keywords internal
.js_triangle_text <- function() {
  "function(node) {
    var draw = node.draw, update = node.updateBoundingBox;
    function hasText() { return node.options.shape === 'triangle' && !!node.options.label; }
    node.draw = function(ctx) {
      var drawn = draw.apply(node, arguments), module = node.labelModule, text, font, half, radius, height, space;
      if (!hasText()) return drawn;
      text = module.getTextSize(ctx, node.selected, node.hover);
      font = module.fontOptions.size;
      // vis.js draws a triangle 2.3 times as wide as its size; its middle is a little below that of the node
      half = 1.15 * node.options.size;
      radius = half / Math.sqrt(3);
      height = (text.lineCount - 0.28) * font;
      space = Math.max(0, radius - height / 3 - text.width / 2 / Math.sqrt(3));
      module.draw(ctx, node.x, node.y + 0.275 * half + radius - space - height / 2, node.selected, node.hover);
      node.updateBoundingBox(ctx);
      // The label below the triangle
      return Object.assign({}, drawn, {drawExternalLabel: undefined});
    };
    node.updateBoundingBox = function() {
      var box = node.shape.boundingBox, size = node.options.size;
      if (!hasText() || !box) return update.apply(node, arguments);
      box.left = node.x - size;
      box.right = node.x + size;
      box.top = node.y - size;
      box.bottom = node.y + size;
    };
  }"
}

#' JavaScript for text with a font style, Markdown or a paler background
#'
#' A function of the `labelModule` of one node or edge and of a function `lookOf(text)` that returns, whenever the text
#' is measured or drawn, `style` (one of `.font_styles`), `lines` (the result of `.js_parse_label()`, or null for a text
#' without Markdown) and `background`, the opacity of the background of a value.
#'
#' vis.js draws a line of text as blocks with a font, a width and a vertical shift each. Its own Markdown has neither
#' subscripts nor a style for the rest of the text, so `_processLabelText()` gets the blocks from here. They are drawn
#' as text, so the SVG has them too. Without anything special, vis.js does everything itself.
#'
#' vis.js draws the outline and the letters of one block after the other. With Markdown, the outline of a block would cover
#' the last letters of the block before it, so `_drawText()` then runs twice: for all outlines, and for all letters.
#'
#' The usual background is an opaque rectangle and a white outline around the letters. Both would be darker where they
#' overlap if they were not opaque, so below the opacity 1 there is one rectangle instead, as large as both together.
#' @noRd
#' @keywords internal
.js_label_text <- function() {
  paste0("function(module, lookOf) {
    var process = module._processLabelText, fillBackground = module._drawBackground, drawText = module._drawText,
        isMixed = false;
    module._processLabelText = function(ctx, selected, hover, text) {
      isMixed = false;
      if (typeof text !== 'string' || text === '') return process.apply(module, arguments);
      var look = lookOf(text), isPlain = !look.style || look.style === 'plain', lines = look.lines, values, out;
      if (lines && lines.map(function(line) {
        return line.map(function(item) { return item.bold || item.italic || item.script ? '' : item.ch; }).join('');
      }).join('\\n') === text) lines = null;
      if (isPlain && !lines && !(look.background < 1)) return process.apply(module, arguments);

      isMixed = !!lines;
      values = module.getFormattingValues(ctx, selected, hover, 'normal');
      out = (lines || text.split('\\n').map(function(line) {
        return Array.from(line).map(function(ch) { return {ch: ch}; });
      })).map(function(line) {
        var blocks = [], width = 0;
        line.forEach(function(item) {
          var last = blocks[blocks.length - 1], font = (item.italic || /italic/.test(look.style) ? 'italic ' : '') +
                (item.bold || /bold/.test(look.style) ? 'bold ' : ''), script = item.script || '';
          if (!last || last.style !== font || last.script !== script) {
            blocks.push(last = Object.assign({}, values, {text: '', style: font, script: script}));
            if (look.background < 1) last.strokeWidth = 0;
            // The text is drawn at its middle, which is 0.35 of the size above the baseline. That of a subscript is 0.18
            // of the size lower, that of a superscript 0.36 higher
            if (script) {
              last.size = Math.round(", .script_size, " * values.size * 100) / 100;
              last.vadjust += (script === 'sub' ? 0.285 : -0.255) * values.size;
            }
            last.font = font + last.size + 'px ' + values.face;
          }
          last.text += item.ch;
        });
        blocks.forEach(function(block) {
          ctx.font = block.font;
          block.width = ctx.measureText(block.text).width;
          width += block.width;
        });
        return {width: width, height: values.size, blocks: blocks};
      });
      values = {width: Math.max.apply(null, out.map(function(line) { return line.width; })),
                height: out.length * values.size, lines: out};
      // As vis.js does
      if (out[out.length - 1].width === 0) out.pop();
      return values;
    };
    module._drawText = function(ctx) {
      var all = arguments;
      function without(name) {
        // The object of .js_svg() has its own methods, a canvas those of its class
        var isOwn = Object.prototype.hasOwnProperty.call(ctx, name), original = ctx[name];
        ctx[name] = function() {};
        try {
          drawText.apply(module, all);
        } finally {
          if (isOwn) ctx[name] = original; else delete ctx[name];
        }
      }
      if (!isMixed || !(module.fontOptions.strokeWidth > 0)) return drawText.apply(module, all);
      without('fillText');
      without('strokeText');
    };
    module._drawBackground = function(ctx) {
      var opacity = lookOf('').background, size = module.getSize(), font = module.fontOptions,
          outX = font.strokeWidth / 2, outY = Math.max(1, font.strokeWidth / 2 - 0.2 * font.size);
      if (!(opacity < 1)) return fillBackground.apply(module, arguments);
      if (opacity === 0) return;
      ctx.fillStyle = 'rgba(255, 255, 255, ' + opacity + ')';
      // getSize() is 1 above the text
      ctx.fillRect(size.left - outX, size.top + 1 - outY, size.width + 2 * outX, size.height + 2 * outY);
    };
    module.labelDirty = true;
  }")
}

#' JavaScript for the rectangles of the values on lines, which can be turned
#'
#' Everything that needs to know where a value is uses these functions: tooltips, highlighting, handles, overlaps, the
#' view and the panel. Angles are in degrees and counterclockwise, as in R.
#' - `of(edge)`: the rectangle of the value as it was drawn last. `left`, `top`, `width` and `height` are those before it is
#'   turned by `angle` around its middle `x`, `y`.
#' - `turn(point, middle, angle)`: a point after a turn around another one. `into(box, point)` turns a point back, so that it
#'   can be compared with `left` and `top`.
#' - `distance(box, point)`: 0 inside.
#' - `corners(middle, x, y, angle)`: of a turned rectangle with half the width `x` and half the height `y`.
#'   `around(corners)` is the upright rectangle around them.
#' - `common(a, b)`: the common area of two convex shapes, given by their corners.
#' - `reach(corners)`: the distance of a convex shape from the origin, 0 if it is inside.
#' - `along(dx, dy)`: the angle of text that is parallel to a direction. It is never upside down, and text along a vertical
#'   line runs upwards, also if the line is not exactly vertical.
#' @noRd
#' @keywords internal
.js_value_boxes <- function() {
  "function() {
    function turn(p, middle, angle) {
      if (!angle) return p;
      var a = angle * Math.PI / 180, dx = p.x - middle.x, dy = p.y - middle.y;
      return {x: middle.x + Math.cos(a) * dx + Math.sin(a) * dy, y: middle.y - Math.sin(a) * dx + Math.cos(a) * dy};
    }
    function of(edge) {
      var size = edge.labelModule.getSize();
      // getSize() of vis.js is 1 above the text
      return {left: size.left, top: size.top, width: size.width, height: size.height, angle: edge.lavDiagTurn || 0,
              x: size.left + size.width / 2, y: size.top + 1 + size.height / 2};
    }
    function into(box, p) { return turn(p, box, -box.angle); }
    function distance(box, p) {
      p = into(box, p);
      return Math.hypot(Math.max(box.left - p.x, 0, p.x - box.left - box.width),
                        Math.max(box.top - p.y, 0, p.y - box.top - box.height));
    }
    function corners(middle, x, y, angle) {
      return [[-x, -y], [x, -y], [x, y], [-x, y]].map(function(at) {
        return turn({x: middle.x + at[0], y: middle.y + at[1]}, middle, angle);
      });
    }
    function around(points) {
      var x = points.map(function(p) { return p.x; }), y = points.map(function(p) { return p.y; });
      return {left: Math.min.apply(null, x), top: Math.min.apply(null, y),
              right: Math.max.apply(null, x), bottom: Math.max.apply(null, y)};
    }
    // On which side of the line from a to b is a point? Positive inside, in the order of corners()
    function side(a, b, p) { return (b.x - a.x) * (p.y - a.y) - (b.y - a.y) * (p.x - a.x); }
    function common(a, b) {
      var out = a;
      b.forEach(function(from, i) {
        var to = b[(i + 1) % b.length], before = out;
        out = [];
        before.forEach(function(p, j) {
          var q = before[(j + 1) % before.length], u = side(from, to, p), v = side(from, to, q);
          if (u >= 0) out.push(p);
          if (u * v < 0) out.push({x: p.x + u / (u - v) * (q.x - p.x), y: p.y + u / (u - v) * (q.y - p.y)});
        });
      });
      return out.reduce(function(sum, p, i) {
        var q = out[(i + 1) % out.length];
        return sum + (p.x * q.y - q.x * p.y) / 2;
      }, 0);
    }
    function reach(points) {
      var origin = {x: 0, y: 0}, isInside = true, best = Infinity;
      points.forEach(function(a, i) {
        var b = points[(i + 1) % points.length], dx = b.x - a.x, dy = b.y - a.y,
            t = Math.min(1, Math.max(0, -(a.x * dx + a.y * dy) / (dx * dx + dy * dy || 1)));
        if (side(a, b, origin) < 0) isInside = false;
        best = Math.min(best, Math.hypot(a.x + t * dx, a.y + t * dy));
      });
      return isInside ? 0 : best;
    }
    function along(dx, dy) {
      var angle = Math.round(Math.atan2(-dy, dx) * 18000 / Math.PI) / 100;
      if (angle > 90) angle -= 180;
      return angle < -89.5 ? Math.min(90, angle + 180) : angle;
    }
    return {of: of, turn: turn, into: into, distance: distance, corners: corners, around: around, common: common,
            reach: reach, along: along};
  }"
}
