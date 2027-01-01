# Places of the values on the lines of plot_cfa(), where they would cover each other.

#' JavaScript that moves values apart that overlap
#'
#' A function of the network, whose code is part of `.js_edit_edges()`, and of functions from there: `lineOf(edge)`,
#' the visible line; `pointAt(line, share)`; `middleOf(edge)`, the place of the value of a loop; `startOf(edge)`,
#' the share that the user gave or the default; `turnAt(edge, line, share)`, the angle of the value there;
#' `hiddenByNodes(edge, point, angle)`, the area of the text that is behind nodes. It returns a function that takes the
#' edges with a value that are shown and all lines with arrowheads, and
#' sets `edge.lavDiagShare` for the values that have to move. The sizes of nodes, lines and values must be known, so
#' it runs in a drawing.
#'
#' - Two values overlap if the white border around one of them reaches the text of the other, which it would hide.
#' - A value that overlaps no other one stays, also on a node, and so do those of loops and those that the user placed.
#' - All others get a place one after the other, the most important first: `net.lavDiagRank()` of `.js_mi()`, and
#'   within the same rank the one that is drawn last, i.e. with the largest index. Each takes the free place on its
#'   line that is closest to its default, from 15% to 85% of the line. The closer to an end, the less clear it is to
#'   which line a value belongs, because many lines start or end at the same variable.
#' - A free place hides no text, neither that of another value nor its own behind a node, and is not on an
#'   arrowhead. Without one, `costOf()` accepts, in this order: an arrowhead, above which values that have moved are
#'   drawn, a place from 5% to 95% of the line, the white border of a value on the edge of a text, and last the place
#'   with the least hidden text.
#' - What still loses text or touches a border then is tried again, at most three times, the least important first,
#'   because others have moved in the meantime. If a value still loses text, up to two others that are not more
#'   important move out of its way (`makeWay()`), if less is lost then.
#'
#' The result does not depend on the zoom, and nothing is random. It is a default, like `label_at`: it is not in the R
#' code of the layout.
#' @noRd
#' @keywords internal
.js_value_places <- function() {
  "function(net, tools) {
    var step = 3, low = 0.15, high = 0.85, lowest = 0.05, highest = 0.95, heads = [], boxes = net.lavDiagBoxes;
    function cornersOf(value, hasBorder) {
      return boxes.corners(value.at, value.x + (hasBorder ? value.gapX : 0), value.y + (hasBorder ? value.gapY : 0),
                           value.angle);
    }
    // Common area of two values, with or without the white border
    function overlap(a, b, hasBorder) {
      if (a.angle || b.angle) {
        // Too far from each other in any direction
        if (Math.hypot(a.at.x - b.at.x, a.at.y - b.at.y) >
            Math.hypot(a.x + a.gapX, a.y + a.gapY) + Math.hypot(b.x + b.gapX, b.y + b.gapY)) return 0;
        return Math.max(boxes.common(cornersOf(a, hasBorder), cornersOf(b, false)),
                        hasBorder ? boxes.common(cornersOf(a, false), cornersOf(b, true)) : 0);
      }
      var x = a.x + b.x + (hasBorder ? Math.max(a.gapX, b.gapX) : 0) - Math.abs(a.at.x - b.at.x),
          y = a.y + b.y + (hasBorder ? Math.max(a.gapY, b.gapY) : 0) - Math.abs(a.at.y - b.at.y);
      return x > 0 && y > 0 ? x * y : 0;
    }
    function sumOf(value, others, hasBorder) {
      return others.reduce(function(sum, other) {
        return sum + (other === value ? 0 : overlap(value, other, hasBorder));
      }, 0);
    }
    // Area of the text that a value loses or hides
    function textOf(value, others) {
      return tools.hiddenByNodes(value.edge, value.at, value.angle) + sumOf(value, others, false);
    }
    // Hidden text counts most, then borders: at least 1 if there is any of them, otherwise 0
    function lossOf(value, others) {
      var text = textOf(value, others), border = sumOf(value, others, true);
      return text > 0 || border > 0 ? 1 + 1e4 * text + border : 0;
    }
    function costOf(value, others, share) {
      return lossOf(value, others) + (share < low || share > high ? 0.2 : 0) + (isOnArrow(value) ? 0.1 : 0);
    }
    // Three points of each arrowhead
    function headsOf(edge) {
      var line = tools.lineOf(edge), out = [];
      ['from', 'to'].forEach(function(side) {
        var length = edge.edgeType.lavDiagHeads[side] || 0;
        if (length > 0) [0, 0.5, 1].forEach(function(part) {
          var share = part * length / (line.total || 1);
          out.push(tools.pointAt(line, side === 'from' ? share : 1 - share));
        });
      });
      return out;
    }
    function isOnArrow(value) {
      return heads.some(function(p) {
        p = boxes.turn(p, value.at, -value.angle);
        return Math.abs(p.x - value.at.x) < value.x && Math.abs(p.y - value.at.y) < value.y;
      });
    }
    function describe(edge, index) {
      var size = edge.labelModule.getSize(), font = edge.labelModule.fontOptions, isLoop = edge.from === edge.to,
          line = isLoop ? null : tools.lineOf(edge), start = tools.startOf(edge);
      return {
        edge: edge, index: index, line: line, start: start, rank: net.lavDiagRank ? net.lavDiagRank(edge) : 0,
        isFixed: isLoop || tools.isPlaced(edge), at: isLoop ? tools.middleOf(edge) : tools.pointAt(line, start),
        angle: tools.turnAt(edge, line, start),
        // Half the size, and how far the border around the letters reaches beyond it. The letters are lower than
        // their line
        x: size.width / 2, y: size.height / 2, gapX: font.strokeWidth / 2,
        gapY: Math.max(1, font.strokeWidth / 2 - 0.2 * font.size)
      };
    }
    // Other places on the line, the closest to the default first, and of two the one on the side of the middle
    function sharesOf(value) {
      var out = [], sign = value.start > 0.5 ? -1 : 1, by = step / value.line.total;
      for (var k = 1; k * by < 1; k++) out.push(value.start + sign * k * by, value.start - sign * k * by);
      return out.filter(function(share) { return share >= lowest && share <= highest; });
    }
    function put(value, share) {
      value.share = share;
      value.at = tools.pointAt(value.line, share === undefined ? value.start : share);
      value.angle = tools.turnAt(value.edge, value.line, share === undefined ? value.start : share);
    }
    function move(value, placed) {
      put(value, undefined);
      var best = {cost: lossOf(value, placed), share: undefined};
      if (best.cost === 0) return;
      sharesOf(value).some(function(share) {
        put(value, share);
        var cost = costOf(value, placed, share);
        if (cost < best.cost) best = {cost: cost, share: share};
        return cost === 0;
      });
      put(value, best.share);
    }
    // For a value that still loses text: a place that at most two others, not more important ones, can leave to it
    function makeWay(value, placed, moving) {
      var old = value.share, loss = lossOf(value, placed);
      function sum(values) {
        return values.reduce(function(sum, other) { return sum + lossOf(other, placed); }, 0);
      }
      var isDone = sharesOf(value).some(function(share) {
        put(value, share);
        var others = moving.filter(function(other) {
          return other !== value && other.rank >= value.rank && overlap(value, other, true) > 0;
        });
        if (others.length === 0 || others.length > 2 ||
            lossOf(value, placed.filter(function(other) { return others.indexOf(other) < 0; })) > 0) return false;
        var before = others.map(function(other) { return other.share; });
        put(value, old);
        var limit = loss + sum(others);
        put(value, share);
        others.forEach(function(other) { move(other, placed); });
        if (lossOf(value, placed) + sum(others) < limit) return true;
        others.forEach(function(other, i) { put(other, before[i]); });
        return false;
      });
      if (!isDone) put(value, old);
    }
    return function(edges, lines) {
      var values = edges.map(describe), placed, moving;
      values.forEach(function(value) {
        value.isFree = value.isFixed || !values.some(function(other) {
          return other !== value && overlap(value, other, true) > 0;
        });
      });
      placed = values.filter(function(value) { return value.isFree; });
      moving = values.filter(function(value) { return !value.isFree; });
      heads = moving.length ? [].concat.apply([], lines.map(headsOf)) : [];
      moving.sort(function(a, b) { return a.rank - b.rank || b.index - a.index; });
      moving.forEach(function(value) {
        move(value, placed);
        placed.push(value);
      });
      moving.reverse();
      for (var round = 0; round < 3; round++) {
        moving.filter(function(value) { return lossOf(value, placed) > 0; }).forEach(function(value) {
          move(value, placed);
          if (textOf(value, placed) > 0) makeWay(value, placed, moving);
        });
      }
      moving.forEach(function(value) { value.edge.lavDiagShare = value.share; });
    };
  }"
}
