#' JavaScript for the bar of buttons, with the button *Center*
#'
#' The button centers everything that is shown and zooms so that it just fits, with the same margin of 16
#' pixels to the closest sides (less in windows below 160 pixels). `net.lavDiagExtent()` of `.js_svg()` gives the
#' size. Small diagrams are enlarged to 150% at most. The usual `fit()` (`.js_fit_arcs()`) is different: it leaves
#' room for the lines of all groups and views, by estimated sizes, and never enlarges above 100%.
#'
#' Only the view changes. `net.lavDiagCenter()` of `.js_resize()` repeats it when the size of the widget changes,
#' until the user moves or zooms the view.
#'
#' The bar is at the end of the row of the controls of `.js_mi()`, otherwise in the upper right corner, beside the
#' heading or in one row with the tabs, and above them if the window is too narrow for both. It covers nothing there.
#' `.js_export()` adds its buttons to the bar.
#' @noRd
#' @keywords internal
.js_center <- function() {
  "function(el) {
    var graph = document.getElementById('graph' + el.id), net = graph.chart,
        tabs = el.querySelector('.lavdiag-tabs'),
        controls = el.querySelector('.lavdiag-mi'), bar = document.createElement('div'),
        style = document.createElement('style'), button = document.createElement('button');
    bar.className = 'lavdiag-buttons';
    style.textContent = '.lavdiag-buttons {position: absolute; top: 4px; right: 4px; z-index: 10; ' +
      'display: flex; flex: 0 1 auto; flex-wrap: wrap; justify-content: flex-end; gap: 4px; max-width: calc(100% - 8px);} ' +
      '.lavdiag-mi .lavdiag-buttons, .lavdiag-top .lavdiag-buttons {position: static; margin-left: auto;} ' +
      '.lavdiag-top {display: flex; flex-wrap: wrap-reverse; flex: none; gap: 4px; margin-bottom: 6px; ' +
      'border-bottom: 1px solid #999;} .lavdiag-top .lavdiag-tabs {border: none; margin: 0;} ' +
      '.lavdiag-top .lavdiag-buttons {align-self: center;} ' +
      '.lavdiag-button {font: 13px sans-serif; color: #333; background: #f2f2f2; border: 1px solid #999; ' +
      'border-radius: 4px; padding: 4px 10px; cursor: pointer; white-space: nowrap;} ' +
      '.lavdiag-button:disabled {color: #999; border-color: #ccc; cursor: default;}';
    bar.appendChild(style);
    button.type = 'button';
    button.className = 'lavdiag-button';
    button.textContent = 'Center';
    button.title = 'Center the diagram and resize it to the window';
    bar.appendChild(button);
    if (getComputedStyle(el).position === 'static') el.style.position = 'relative';
    if (controls) {
      controls.appendChild(bar);
    } else if (tabs) {
      var row = document.createElement('div');
      row.className = 'lavdiag-top';
      el.insertBefore(row, tabs);
      row.appendChild(tabs);
      row.appendChild(bar);
    } else {
      el.appendChild(bar);
    }

    // In a narrow window, the heading moves to the left, and below the buttons if there is no room beside them
    var isBelow = false;
    function placeHeading() {
      var title = document.getElementById('title' + el.id), main = document.getElementById('maindiv' + el.id),
          text = document.createRange(), room = bar.offsetWidth + 12, height = bar.offsetHeight + 4;
      if (!el.clientWidth) return;
      text.selectNodeContents(title);
      var free = el.clientWidth - text.getBoundingClientRect().width, below = free < room,
          left = !below && free < 2 * room;
      title.style.textAlign = left ? 'left' : 'center';
      title.style.marginRight = left ? room + 'px' : '';
      title.style.paddingTop = below ? height + 'px' : '';
      title.style.overflow = 'hidden';
      title.style.textOverflow = 'ellipsis';
      title.style.whiteSpace = 'nowrap';
      if (below === isBelow) return;
      isBelow = below;
      // Below a text (.js_caption()), the graph takes the height that is left without this
      if (main.style.height !== 'auto') main.style.height = below ? 'calc(95% - ' + height + 'px)' : '95%';
      net.fit();
    }
    if (!controls && !tabs && window.ResizeObserver) new ResizeObserver(placeHeading).observe(el);

    function center() {
      var canvas = net.canvas.frame.canvas, width = canvas.clientWidth, height = canvas.clientHeight,
          margin = Math.min(16, width / 10, height / 10), box = net.lavDiagExtent();
      net.moveTo({
        position: {x: box.x + box.width / 2, y: box.y + box.height / 2},
        scale: Math.min(1.5, (width - 2 * margin) / box.width, (height - 2 * margin) / box.height)
      });
    }
    button.addEventListener('click', function() { net.lavDiagCenter(center); });
    // Only if something is outside the window
    net.lavDiagShowAll = function() {
      var canvas = net.canvas.frame.canvas, box = net.lavDiagExtent(), a = net.canvas.DOMtoCanvas({x: 0, y: 0}),
          b = net.canvas.DOMtoCanvas({x: canvas.clientWidth, y: canvas.clientHeight});
      if (box.x < a.x || box.y < a.y || box.x + box.width > b.x || box.y + box.height > b.y) net.lavDiagCenter(center);
    };
  }"
}
