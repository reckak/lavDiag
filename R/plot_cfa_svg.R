#' JavaScript that writes the diagram as SVG
#'
#' vis.js draws on a canvas and has no vector output. `net.lavDiagSVG()` lets it draw once more, on
#' an object that has the methods of a canvas context but writes SVG elements. The result is
#' therefore the diagram as it is shown, with all changes made with the mouse, but complete and at
#' the scale 1, whatever the zoom and the visible part. Highlighting is left out.
#'
#' `net.lavDiagExtent()` measures the same drawing for the button *Center* (`.js_center()`), so it knows the true
#' size of everything that is shown. Every widget therefore has this code, also without the button *SVG*.
#'
#' The object has the methods that vis.js 9.1.0 uses for the shapes, lines and labels of
#' `plot_cfa()`. It has no gradients, images and shadows, which these diagrams do not contain.
#' - The coordinates are transformed here, so the elements need no transformations, except rotated
#'   text.
#' - Colors with transparency become a color and an opacity, and the vertical position of text is
#'   that of the baseline, because not all programs read `rgba()` and `dominant-baseline`.
#' - Text stays text. Its width is measured with the fonts of the browser. Transparent text (`.js_mi()`) is left out.
#' @noRd
#' @keywords internal
.js_svg <- function() {
  "function(el) {
    var net = document.getElementById('graph' + el.id).chart;

    function escape(text) {
      return String(text).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;')
        .replace(/\"/g, '&quot;');
    }
    function number(value) { return String(Math.round(value * 100) / 100 || 0); }
    function tag(name, attributes, content) {
      var out = '<' + name;
      Object.keys(attributes).forEach(function(key) {
        var value = attributes[key];
        if (value === undefined) return;
        out += ' ' + key + '=\"' + escape(typeof value === 'number' ? number(value) : value) + '\"';
      });
      return out + (content === undefined ? '/>' : '>' + escape(content) + '</' + name + '>');
    }

    function Recorder() {
      var ctx = this, real = document.createElement('canvas').getContext('2d'), stack = [],
          matrix = [1, 0, 0, 1, 0, 0], dash = [], path = [], items = [],
          names = ['fillStyle', 'strokeStyle', 'lineWidth', 'lineCap', 'lineJoin', 'globalAlpha',
                   'font', 'textAlign', 'textBaseline'];
      names.forEach(function(name) { ctx[name] = real[name]; });

      // Coordinates: only moves, rotations and scales that keep the proportions
      function at(x, y) {
        return number(matrix[0] * x + matrix[2] * y + matrix[4]) + ' ' +
          number(matrix[1] * x + matrix[3] * y + matrix[5]);
      }
      function scale() { return Math.hypot(matrix[0], matrix[1]); }
      function multiply(m) {
        var a = matrix;
        matrix = [a[0] * m[0] + a[2] * m[1], a[1] * m[0] + a[3] * m[1],
                  a[0] * m[2] + a[2] * m[3], a[1] * m[2] + a[3] * m[3],
                  a[0] * m[4] + a[2] * m[5] + a[4], a[1] * m[4] + a[3] * m[5] + a[5]];
      }
      ctx.save = function() {
        var state = {matrix: matrix, dash: dash};
        names.forEach(function(name) { state[name] = ctx[name]; });
        stack.push(state);
      };
      ctx.restore = function() {
        var state = stack.pop();
        if (!state) return;
        matrix = state.matrix;
        dash = state.dash;
        names.forEach(function(name) { ctx[name] = state[name]; });
      };
      ctx.translate = function(x, y) { multiply([1, 0, 0, 1, x, y]); };
      ctx.scale = function(x, y) { multiply([x, 0, 0, y, 0, 0]); };
      ctx.rotate = function(a) {
        multiply([Math.cos(a), Math.sin(a), -Math.sin(a), Math.cos(a), 0, 0]);
      };
      // Used only for the pixels of the screen
      ctx.setTransform = function() { matrix = [1, 0, 0, 1, 0, 0]; };

      // Paths
      ctx.beginPath = function() { path = []; };
      ctx.closePath = function() { if (path.length) path.push('Z'); };
      ctx.moveTo = function(x, y) { path.push('M' + at(x, y)); };
      ctx.lineTo = function(x, y) { path.push((path.length ? 'L' : 'M') + at(x, y)); };
      ctx.quadraticCurveTo = function(a, b, x, y) { path.push('Q' + at(a, b) + ' ' + at(x, y)); };
      ctx.bezierCurveTo = function(a, b, c, d, x, y) {
        path.push('C' + at(a, b) + ' ' + at(c, d) + ' ' + at(x, y));
      };
      ctx.rect = function(x, y, w, h) {
        path.push('M' + at(x, y), 'L' + at(x + w, y), 'L' + at(x + w, y + h), 'L' + at(x, y + h), 'Z');
      };
      ctx.arc = function(x, y, r, from, to, back) {
        var full = 2 * Math.PI, sign = back ? -1 : 1, turn = sign * (to - from),
            size = number(r * scale());
        turn = turn >= full ? full : (turn % full + full) % full;
        ctx.lineTo(x + r * Math.cos(from), y + r * Math.sin(from));
        // An arc of SVG cannot be a full circle
        var parts = turn > Math.PI ? 2 : 1;
        for (var i = 1; i <= parts; i++) {
          var a = from + sign * turn * i / parts;
          path.push('A' + size + ' ' + size + ' 0 0 ' + (back ? 0 : 1) + ' ' +
                    at(x + r * Math.cos(a), y + r * Math.sin(a)));
        }
      };

      // Colors: the browser turns them into '#rrggbb' or 'rgba(r, g, b, a)'
      function paint(value, name, attributes) {
        real.fillStyle = '#000000';
        real.fillStyle = value;
        var parts = /^rgba\\((\\d+), (\\d+), (\\d+), ([\\d.]+)\\)$/.exec(real.fillStyle),
            opacity = ctx.globalAlpha * (parts ? Number(parts[4]) : 1);
        attributes[name] = parts ? '#' + parts.slice(1, 4).map(function(part) {
          return ('0' + Number(part).toString(16)).slice(-2);
        }).join('') : real.fillStyle;
        if (opacity < 1) attributes[name + '-opacity'] = opacity;
        return attributes;
      }
      function line(attributes) {
        paint(ctx.strokeStyle, 'stroke', attributes);
        attributes['stroke-width'] = ctx.lineWidth * scale();
        if (ctx.lineCap !== 'butt') attributes['stroke-linecap'] = ctx.lineCap;
        if (ctx.lineJoin !== 'miter') attributes['stroke-linejoin'] = ctx.lineJoin;
        if (dash.some(function(length) { return length > 0; })) {
          attributes['stroke-dasharray'] = dash.map(function(length) {
            return number(length * scale());
          }).join(' ');
        }
        return attributes;
      }
      function add(attributes) {
        var d = path.join(''), last = items[items.length - 1];
        if (!/[LQCA]/.test(d)) return;
        // Area and border of the same shape are one element
        if (attributes.fill === 'none' && last && last.d === d && !last.stroke) {
          delete attributes.fill;
          Object.assign(last, attributes);
        } else {
          items.push(Object.assign({d: d}, attributes));
        }
      }
      ctx.fill = function() { add(paint(ctx.fillStyle, 'fill', {})); };
      ctx.stroke = function() { add(line({fill: 'none'})); };
      function box(draw) {
        return function(x, y, w, h) {
          var before = path;
          path = [];
          ctx.rect(x, y, w, h);
          draw();
          path = before;
        };
      }
      ctx.fillRect = box(function() { ctx.fill(); });
      ctx.strokeRect = box(function() { ctx.stroke(); });
      ctx.clearRect = function() {};
      ctx.setLineDash = function(value) { dash = value.slice(); };
      ctx.getLineDash = function() { return dash.slice(); };

      // Text
      ctx.measureText = function(text) {
        real.font = ctx.font;
        return real.measureText(text);
      };
      function write(text, x, y, attributes) {
        var shown = String(text).trim(), font = /^(.*?)([\\d.]+)px\\s+(.+)$/.exec(ctx.font),
            width = function(part) { return ctx.measureText(part).width; };
        if (!shown || !font || attributes['fill-opacity'] === 0) return;
        // SVG drops spaces at the ends; the text starts at its left end in every program
        x += width(String(text).replace(/\\s+$/, '')) - width(shown);
        if (ctx.textAlign === 'center') x -= width(text) / 2;
        if (ctx.textAlign === 'right' || ctx.textAlign === 'end') x -= width(text);
        real.font = ctx.font;
        real.textBaseline = 'alphabetic';
        var above = real.measureText(shown).fontBoundingBoxAscent;
        real.textBaseline = ctx.textBaseline;
        y += above - real.measureText(shown).fontBoundingBoxAscent;
        var place = at(x, y).split(' '), angle = Math.atan2(matrix[1], matrix[0]) * 180 / Math.PI;
        items.push({text: shown, attributes: Object.assign({
          x: place[0], y: place[1],
          transform: Math.abs(angle) > 0.01 ?
            'rotate(' + number(angle) + ' ' + place.join(' ') + ')' : undefined,
          'font-family': /^arial$/i.test(font[3]) ? 'Arial, Helvetica, sans-serif' : font[3],
          'font-size': Number(font[2]) * scale(),
          'font-weight': /bold/.test(font[1]) ? 'bold' : undefined,
          'font-style': /italic/.test(font[1]) ? 'italic' : undefined
        }, attributes)});
      }
      ctx.fillText = function(text, x, y) { write(text, x, y, paint(ctx.fillStyle, 'fill', {})); };
      ctx.strokeText = function(text, x, y) { write(text, x, y, line({fill: 'none'})); };

      ctx.elements = function() {
        return items.map(function(item) {
          return item.text === undefined ? tag('path', item) : tag('text', item.attributes, item.text);
        });
      };
    }

    // The diagram as SVG elements, and the rectangle around them
    var start = '<svg xmlns=\"http://www.w3.org/2000/svg\"';
    function draw() {
      var view = net.body.view, scale = view.scale, translation = view.translation,
          recorder = new Recorder();
      net.lavDiagSaving = true;
      view.scale = 1;
      view.translation = {x: 0, y: 0};
      net.canvas.getContext = function() { return recorder; };
      // vis.js asks for the corners of the visible part, and leaves out what is outside
      net.canvas.DOMtoCanvas = function(point) {
        return {x: point.x < 0 ? -1e9 : 1e9, y: point.y < 0 ? -1e9 : 1e9};
      };
      try {
        net.renderer._redraw();
      } finally {
        delete net.canvas.getContext;
        delete net.canvas.DOMtoCanvas;
        view.scale = scale;
        view.translation = translation;
        net.lavDiagSaving = false;
        net.redraw();
      }
      return recorder.elements().join('\\n');
    }
    function measure(body) {
      var test = document.createElement('div');
      test.style.cssText = 'position: absolute; visibility: hidden; width: 0; height: 0; overflow: hidden;';
      test.innerHTML = start + '><g>' + body + '</g></svg>';
      el.appendChild(test);
      var box = test.querySelector('g').getBBox();
      el.removeChild(test);
      return box;
    }
    net.lavDiagExtent = function() { return measure(draw()); };

    net.lavDiagSVG = function(title) {
      net.lavDiagCalm();
      // vis.js draws selected nodes above all others. While they are edited, they stay selected
      var selected = net.getSelectedNodes();
      net.unselectAll();
      var body = draw(), box = measure(body), margin = 12,
          width = Math.ceil(box.width + 2 * margin), height = Math.ceil(box.height + 2 * margin);
      if (selected.length) net.selectNodes(selected, false);
      return start + ' width=\"' + width + '\" height=\"' + height + '\" viewBox=\"' +
        [box.x - margin, box.y - margin, width, height].map(number).join(' ') + '\">\\n' +
        '<title>' + escape(title) + '</title>\\n' + body + '\\n</svg>\\n';
    };
  }"
}
