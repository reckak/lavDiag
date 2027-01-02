# Text boxes of plot_cfa() that the user adds with the button *Add text* or with `layout$texts`. What they have in common with
# arrows is in plot_cfa_annotations.R. Lines are broken only in the browser.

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
  out   <- .check_annotations(d, "texts", "text", c("x", "y"), .text_columns)
  wrong <- out$shape %in% "circle" & (out$width != out$height) %in% TRUE
  if (any(wrong)) {
    rlang::abort(paste0("A circle has one size, but width and height in `layout$texts` are different for: ",
                        toString(paste("row", which(wrong))), ". Use the shape \"ellipse\"."))
  }
  out
}

#' JavaScript for the text boxes
#'
#' A function of the network, the annotations of `.js_annotations()` and `.js_parse_label()`. It returns the functions of this
#' kind.
#'
#' - **Lines of text.** `wrap()` breaks the text at spaces, and words that are too long between two characters. Own line breaks
#'   stay. Widths are measured with the font on a canvas of its own, so they do not depend on the zoom, and the SVG has
#'   the same lines. If a font is loaded later, everything is measured again.
#' - **Sizes.** Without a width, a box is as wide as its longest line. A given height is the lowest one: the box grows if the
#'   text needs more. So does a circle, whose width is its height. In ellipses and circles, all corners of the block of lines
#'   are inside. `candidates()` tries blocks of different widths, those without broken words first.
#' - **Mouse.** Without fill and border, the whole rectangle counts.
#' @noRd
#' @keywords internal
.js_text_boxes <- function() {
  paste0("function(net, store, parse) {
    var paper = document.createElement('canvas').getContext('2d'), widths = {}, padding = 5;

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
    function isHit(id, point) {
      var node = net.body.nodes[id], form = formOf(id), look = form.look,
          dx = Math.abs(point.x - node.x) / form.width * 2, dy = Math.abs(point.y - node.y) / form.height * 2;
      return look.shape !== 'box' && (look.fill || look.border_width > 0) ? Math.hypot(dx, dy) < 1 : dx < 1 && dy < 1;
    }

    // Is a point inside the shape of a box, or not further than `margin` from it?
    function contains(id, point, margin) {
      var node = net.body.nodes[id], form = formOf(id), dx = Math.abs(point.x - node.x) / (form.width / 2 + margin),
          dy = Math.abs(point.y - node.y) / (form.height / 2 + margin);
      return form.look.shape === 'box' ? dx < 1 && dy < 1 : Math.hypot(dx, dy) < 1;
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
    function draw(ctx, id) {
      var node = net.body.nodes[id], form = formOf(id), look = form.look, block = form.block,
          // Lines are aligned in the box, or in the block in the middle of a round shape
          room = look.shape === 'box' ? form.width - 2 * padding : block.width;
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
    }

    return {
      columns: ['align', 'shape', 'width', 'height', 'font_size', 'font_color', 'font_style', 'border_width', 'border', 'fill'],
      make: function(given) { return {x: given.x, y: given.y, content: {text: given.text}}; },
      first: function(at) { return {text: '', x: at.x, y: at.y}; },
      row: function(id) {
        var node = net.body.nodes[id];
        return {text: store[id].text, x: Math.round(node.x), y: Math.round(node.y)};
      },
      isEmpty: function(id) { return store[id].text.trim() === ''; },
      change: function(item, look) {
        if ('text' in look) item.text = look.text || '';
        delete look.text;
        // A circle has one size
        if (look.shape === 'circle' && look.height !== undefined) {
          if (look.width === undefined) look.width = look.height;
          look.height = undefined;
        }
      },
      // A font was loaded
      forget: function() {
        widths = {};
        Object.keys(store).forEach(function(id) { store[id].form = null; });
      },
      distanceToBorder: function(id, angle) {
        var form = formOf(id), dx = Math.abs(Math.cos(angle)) / (form.width / 2), dy = Math.abs(Math.sin(angle)) / (form.height / 2);
        return 1 / (form.look.shape === 'box' ? Math.max(dx, dy) : Math.hypot(dx, dy));
      },
      lookOf: lookOf, sync: sync, draw: draw, isHit: isHit, contains: contains
    };
  }")
}
