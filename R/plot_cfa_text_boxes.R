# Text boxes of plot_cfa(): annotations that the user adds with the button *Add text* or with `layout$texts`.
#
# They are no part of the model. R only checks them and passes them on; no layout, line or value depends on them. In the
# browser, each box is a node of vis.js with `is_text` in its data, so that it is chosen, moved and deleted like a
# node, but its text and look are not in the data, and it is drawn here. Lines are broken only in the browser.

# Columns of `layout$texts` besides `text`, `x` and `y`. Those that `layout$nodes` has too mean the same
.text_columns <- c("align", "shape", "width", "height", "font_size", "font_color", "font_style", "border_width", "border",
                   "fill")

#' Check `layout$texts`
#'
#' @param d The element, or `NULL`.
#' @return Tibble with `text`, `x`, `y` and the columns of `.text_columns`, `NA` for the usual look.
#' @noRd
#' @keywords internal
.check_layout_texts <- function(d) {
  if (is.null(d)) d <- data.frame()
  if (!is.data.frame(d)) rlang::abort("`layout$texts` must be a data frame.")
  needed  <- c("text", "x", "y")
  absent  <- if (ncol(d) > 0L) setdiff(needed, names(d))
  unknown <- setdiff(names(d), c(needed, .text_columns))
  if (length(absent) > 0L || length(unknown) > 0L) {
    rlang::abort(paste0(
      "`layout$texts` must have the columns ", toString(needed), " and can have ", toString(.text_columns), ".",
      if (length(absent) > 0L) paste0(" Missing: ", toString(absent), "."),
      if (length(unknown) > 0L) paste0(" Unknown: ", toString(unknown), ".")
    ))
  }
  rows <- paste("row", seq_len(nrow(d)))
  text <- if (is.factor(d$text)) as.character(d$text) else d$text
  if (nrow(d) > 0L && (!is.character(text) || anyNA(text) || !all(nzchar(trimws(text))))) {
    rlang::abort("The column text of `layout$texts` must contain texts that are not empty.")
  }
  for (column in c("x", "y")) {
    if (nrow(d) > 0L && (!is.numeric(d[[column]]) || !all(is.finite(d[[column]])))) {
      rlang::abort(paste0("The column ", column, " of `layout$texts` must contain finite numbers."))
    }
  }
  out <- tibble::tibble(text = gsub("\r\n?", "\n", as.character(text)), x = as.numeric(d$x), y = as.numeric(d$y))
  for (column in .text_columns) {
    value <- if (column %in% names(d)) d[[column]] else rep(NA, nrow(d))
    out[[column]] <- .check_override(value, column, "texts", rows)
  }
  wrong <- out$shape %in% "circle" & (out$width != out$height) %in% TRUE
  if (any(wrong)) {
    rlang::abort(paste0("A circle has one size, but width and height in `layout$texts` are different for: ",
                        toString(rows[wrong]), ". Use the shape \"ellipse\"."))
  }
  out
}

#' JavaScript for the text boxes
#'
#' A function of the network, the data of `.override_data()` and `.js_parse_label()`. `start.boxes` are those of
#' `layout$texts`. It returns the functions that the panel of `.js_override()` uses. `net.lavDiagTextBoxes()` gives the boxes
#' with their places for the R code.
#'
#' - **Data.** `store` has the text and the look of each box by its id. The data of vis.js have only the id, the shape, the
#'   place and `is_text`. What goes through all nodes either does not apply to them, because they have no edges and no
#'   `attached_to`, or leaves them out by `is_text` (`net.lavDiagIsText()`): the values of lines, which move out of the way of nodes, the
#'   tabs, which hide the nodes of other groups, and the R code of `nodes`.
#' - **Drawing.** vis.js draws arrowheads and many values above all nodes. The boxes are therefore drawn after everything
#'   else, in `afterDrawing`, and the node itself draws nothing. It only knows its size (`sync()`), for the view, the outlines
#'   and the mouse. `net.lavDiagSVG()` and *Center* use the same drawing.
#' - **Lines of text.** `wrap()` breaks the text at spaces, and words that are too long between two characters. Own line breaks
#'   stay. Widths are measured with the font on a canvas of its own, so they do not depend on the zoom, and the SVG has
#'   the same lines. If a font is loaded later, everything is measured again.
#' - **Sizes.** Without a width, a box is as wide as its longest line. A given height is the lowest one: the box grows if the
#'   text needs more. So does a circle, whose width is its height. In ellipses and circles, all corners of the block of lines
#'   are inside. `candidates()` tries blocks of different widths, those without broken words first.
#' - **Mouse.** The box that is drawn last wins, above all variables. Without fill and border, the whole rectangle counts.
#'   With `export = FALSE`, a box cannot be hit, and clicks reach what is under it.
#' @noRd
#' @keywords internal
.js_text_boxes <- function() {
  paste0("function(net, start, parse) {
    var store = {}, data = net.body.data, paper = document.createElement('canvas').getContext('2d'), widths = {}, count = 0,
        padding = 5, columns = ['align', 'shape', 'width', 'height', 'font_size', 'font_color', 'font_style',
                                'border_width', 'border', 'fill'];
    net.lavDiagIsText = function(id) { return Object.prototype.hasOwnProperty.call(store, id); };

    function lookOf(id) {
      var own = store[id].look;
      return Object.assign({align: 'left', shape: 'box', font_size: 20, font_style: 'plain', font_color: '#343434',
                            // A color alone is enough to get a border
                            border_width: own.border === undefined ? 0 : 1.5, border: '#000000', fill: null}, own);
    }

    // Text with one font, and its width
    function measure(font, text) {
      var key = font + '\\n' + text;
      if (widths[key] === undefined) {
        paper.font = font;
        widths[key] = paper.measureText(text).width;
      }
      return widths[key];
    }
    function runsOf(items, look) {
      var out = [];
      items.forEach(function(item) {
        var last = out[out.length - 1], script = item.script || '',
            style = (item.italic || /italic/.test(look.font_style) ? 'italic ' : '') +
              (item.bold || /bold/.test(look.font_style) ? 'bold ' : '');
        if (!last || last.style !== style || last.script !== script) {
          // Sizes and places of sub- and superscripts as in .js_label_text()
          out.push(last = {text: '', style: style, script: script,
                           font: style + (script ? Math.round(", .script_size, " * look.font_size * 100) / 100 : look.font_size) +
                             'px arial',
                           y: script === 'sub' ? 0.285 * look.font_size : script ? -0.255 * look.font_size : 0});
        }
        last.text += item.ch;
      });
      out.forEach(function(run) { run.width = measure(run.font, run.text); });
      return out;
    }
    function widthOf(items, look) {
      return runsOf(items, look).reduce(function(sum, run) { return sum + run.width; }, 0);
    }
    function isSpace(item) { return item.ch === ' ' || item.ch === '\\t'; }
    // A part of the character before it
    function isJoined(items, i) {
      return /^[\\p{M}\\u200d\\ufe0f]/u.test(items[i].ch) || i > 0 && items[i - 1].ch === '\\u200d';
    }
    // Lines that are not wider than `limit`, if that is possible
    function wrap(id, look, limit) {
      var out = [], isBroken = false;
      function fits(items) { return widthOf(items, look) <= limit + 0.01; }
      function push(items) {
        var end = items.length;
        while (end > 0 && isSpace(items[end - 1])) end--;
        out.push(runsOf(items.slice(0, end), look));
      }
      parse(store[id].text).forEach(function(items) {
        var words = [], line = [];
        items.forEach(function(item, i) {
          if (i === 0 || isSpace(item) !== isSpace(items[i - 1])) words.push([]);
          words[words.length - 1].push(item);
        });
        words.forEach(function(word) {
          if (isSpace(word[0]) || fits(line.concat(word))) {
            line = line.concat(word);
            return;
          }
          if (!line.every(isSpace)) push(line);
          line = [];
          if (fits(word)) {
            line = word;
            return;
          }
          word.forEach(function(item, i) {
            if (line.length && !isJoined(word, i) && !fits(line.concat(item))) {
              push(line);
              line = [];
              isBroken = true;
            }
            line.push(item);
          });
        });
        push(line);
      });
      out = out.map(function(runs) {
        return {runs: runs, width: runs.reduce(function(sum, run) { return sum + run.width; }, 0)};
      });
      return {lines: out, isBroken: isBroken, height: out.length * 1.2 * look.font_size,
              width: Math.max.apply(null, out.map(function(line) { return line.width; }))};
    }
    // Blocks of lines for a round shape with this width inside, the widest first
    function candidates(id, look, width) {
      var out = [], whole;
      for (var share = 0.95; share > 0.25; share -= 0.05) out.push(wrap(id, look, share * width));
      whole = out.filter(function(block) { return !block.isBroken; });
      return whole.length ? whole : out;
    }
    function best(blocks, sizeOf) {
      return blocks.reduce(function(a, b) { return sizeOf(b) < sizeOf(a) - 0.01 ? b : a; });
    }
    // The block of lines and the size of a box
    function formOf(id) {
      var look = lookOf(id), key = JSON.stringify([store[id].text, look]), block, width, height, inner, room;
      if (store[id].form && store[id].form.key === key) return store[id].form;
      width = look.width || 0;
      height = look.height || 0;
      if (look.shape === 'circle') {
        width = height = width || height;
        inner = Math.max(1, width - 2 * padding);
        room = function(block) { return Math.hypot(block.width, block.height); };
        if (width) {
          block = candidates(id, look, inner);
          block = block.find(function(block) { return room(block) <= inner; }) || best(block, room);
        } else {
          block = wrap(id, look, Infinity);
        }
        width = height = Math.max(width, room(block) + 2 * padding);
      } else if (look.shape === 'ellipse') {
        inner = Math.max(1, width - 2 * padding);
        // Height of the ellipse around a block
        room = function(block) {
          return block.width < inner ? block.height / Math.sqrt(1 - Math.pow(block.width / inner, 2)) : Infinity;
        };
        block = width ? best(candidates(id, look, inner), room) : wrap(id, look, Infinity);
        if (!width || room(block) === Infinity) {
          width = Math.max(width, Math.SQRT2 * block.width + 2 * padding);
          inner = width - 2 * padding;
        }
        height = Math.max(height, (block.width ? room(block) : block.height) + 2 * padding);
      } else {
        block = wrap(id, look, width ? Math.max(1, width - 2 * padding) : Infinity);
        width = Math.max(width, block.width + 2 * padding);
        height = Math.max(height, block.height + 2 * padding);
      }
      // A new box has no text yet, but it must be seen
      if (!block.width) width = Math.max(width, 4 * look.font_size);
      return store[id].form = {key: key, look: look, block: block, width: width, height: height};
    }

    // What vis.js and all other functions know about the size
    function sync(id) {
      var node = net.body.nodes[id], form = formOf(id), shape = node.shape, x = form.width / 2, y = form.height / 2;
      shape.width = form.width;
      shape.height = form.height;
      shape.radius = x;
      shape.left = node.x - x;
      shape.top = node.y - y;
      shape.boundingBox = {left: node.x - x, right: node.x + x, top: node.y - y, bottom: node.y + y};
    }
    function isHit(id, box) {
      var node = net.body.nodes[id], form = formOf(id), look = form.look, x = form.width / 2, y = form.height / 2,
          dx = Math.max(box.left - node.x, 0, node.x - box.right) / x, dy = Math.max(box.top - node.y, 0, node.y - box.bottom) / y;
      if (!start.panel) return false;
      return look.shape !== 'box' && (look.fill || look.border_width > 0) ? Math.hypot(dx, dy) < 1 : dx < 1 && dy < 1;
    }
    function insert(given) {
      var id, node, look = {};
      do { id = 'text:' + ++count; } while (data.nodes.get(id));
      columns.forEach(function(name) { if (given[name] !== undefined && given[name] !== null) look[name] = given[name]; });
      store[id] = {text: given.text, look: look};
      data.nodes.add({id: id, x: given.x, y: given.y, shape: look.shape || 'box', is_text: true, physics: false});
      node = net.body.nodes[id];
      node.draw = function() {
        sync(id);
        return {};
      };
      node.updateBoundingBox = function() { sync(id); };
      node.resize = function() { sync(id); };
      node.isOverlappingWith = function(box) { return isHit(id, box); };
      node.distanceToBorder = function(ctx, angle) {
        var form = formOf(id);
        return Math.min(form.width / 2 / Math.abs(Math.cos(angle)), form.height / 2 / Math.abs(Math.sin(angle)));
      };
      sync(id);
      return id;
    }

    function outline(ctx, shape, x, y, w, h) {
      var k = 0.5522847498;
      ctx.beginPath();
      if (shape === 'box') return ctx.rect(x - w, y - h, 2 * w, 2 * h);
      // The object of .js_svg() has no ellipses
      ctx.moveTo(x - w, y);
      ctx.bezierCurveTo(x - w, y - k * h, x - k * w, y - h, x, y - h);
      ctx.bezierCurveTo(x + k * w, y - h, x + w, y - k * h, x + w, y);
      ctx.bezierCurveTo(x + w, y + k * h, x + k * w, y + h, x, y + h);
      ctx.bezierCurveTo(x - k * w, y + h, x - w, y + k * h, x - w, y);
      ctx.closePath();
    }
    net.on('afterDrawing', function(ctx) {
      Object.keys(store).forEach(function(id) {
        var node = net.body.nodes[id], form = formOf(id), look = form.look, block = form.block,
            // Lines are aligned in the box, or in the block in the middle of a round shape
            room = look.shape === 'box' ? form.width - 2 * padding : block.width;
        ctx.save();
        ctx.setLineDash([]);
        outline(ctx, look.shape, node.x, node.y, form.width / 2, form.height / 2);
        if (look.fill) {
          ctx.fillStyle = look.fill;
          ctx.fill();
        }
        if (look.border_width > 0) {
          // As wide on the screen at every zoom as all borders
          ctx.lineWidth = look.border_width / net.body.view.scale;
          ctx.strokeStyle = look.border;
          ctx.stroke();
        }
        ctx.fillStyle = look.font_color;
        ctx.textAlign = 'left';
        ctx.textBaseline = 'middle';
        block.lines.forEach(function(line, i) {
          var x = node.x - room / 2 + {left: 0, center: 0.5, right: 1}[look.align] * (room - line.width),
              y = node.y - block.height / 2 + (i + 0.5) * 1.2 * look.font_size;
          line.runs.forEach(function(run) {
            ctx.font = run.font;
            ctx.fillText(run.text, x, y + run.y);
            x += run.width;
          });
        });
        ctx.restore();
      });
    });
    function renew() {
      widths = {};
      Object.keys(store).forEach(function(id) {
        store[id].form = null;
        sync(id);
      });
      if (Object.keys(store).length) net.redraw();
    }
    if (document.fonts && document.fonts.addEventListener) document.fonts.addEventListener('loadingdone', renew);

    // Changes: `undefined` is the usual look
    function set(ids, changes) {
      ids.forEach(function(id) {
        var look = Object.assign({}, store[id].look, changes);
        if ('text' in changes) store[id].text = changes.text || '';
        delete look.text;
        // A circle has one size
        if (look.shape === 'circle' && look.height !== undefined) {
          if (look.width === undefined) look.width = look.height;
          look.height = undefined;
        }
        Object.keys(look).forEach(function(name) { if (look[name] === undefined) delete look[name]; });
        store[id].look = look;
        data.nodes.update({id: id, shape: look.shape || 'box'});
        sync(id);
      });
      net.redraw();
    }
    function reset(ids) {
      ids.forEach(function(id) { store[id].look = {}; });
      set(ids, {});
    }
    function remove(ids) {
      var selection = net.selectionHandler;
      ids.forEach(function(id) {
        // vis.js would keep it among the selected nodes
        selection.deselectObject(net.body.nodes[id]);
        delete store[id];
      });
      selection._selectionAccumulator.commit();
      data.nodes.remove(ids);
      net.redraw();
    }
    // A new box in the middle of the view, beside one that is there already
    function add() {
      var at = net.getViewPosition(), step = net.lavDiagGrid ? net.lavDiagGridStep : 1, by = Math.max(step, 20), nodes = net.body.nodes;
      function snap(value) { return Math.round(value / step) * step; }
      at = {x: snap(at.x), y: snap(at.y)};
      while (Object.keys(store).some(function(id) {
        return Math.hypot(nodes[id].x - at.x, nodes[id].y - at.y) < by;
      })) at = {x: at.x + by, y: at.y + by};
      return insert({text: '', x: at.x, y: at.y});
    }

    (start.boxes || []).forEach(insert);
    if (start.boxes) setTimeout(function() {
      net.redraw();
      net.fit();
    }, 0);
    net.lavDiagTextBoxes = function() {
      return Object.keys(store).filter(function(id) { return store[id].text.trim() !== ''; }).map(function(id) {
        var node = net.body.nodes[id];
        return Object.assign({text: store[id].text, x: Math.round(node.x), y: Math.round(node.y)}, store[id].look);
      });
    };
    return {
      add: add, set: set, reset: reset, remove: remove, isText: net.lavDiagIsText,
      // Boxes without a text, except these
      purge: function(ids) {
        var empty = Object.keys(store).filter(function(id) { return store[id].text.trim() === '' && ids.indexOf(id) < 0; });
        if (empty.length) remove(empty);
      },
      given: function(id) { return Object.assign({text: store[id].text}, store[id].look); },
      now: function(id) { return Object.assign(lookOf(id), {text: ''}); }
    };
  }")
}
