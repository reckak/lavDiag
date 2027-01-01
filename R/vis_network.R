#' Handler before the first drawing
#' @param sized Do the nodes have the columns `width` and `height`?
#' @noRd
#' @keywords internal
.js_before_drawing <- function(sized) {
  if (!sized) return(.js_resize())
  paste0("function() {\n(", .js_resize(), ").call(this);\n(", .js_node_sizes(), ").call(this);\n}")
}

#' Build a visNetwork widget with consistent styling
#' @param nodes Data frame with at least: id, label; optional: x,y,shape,font.size,...
#' @param edges Data frame with at least: from, to; optional: arrows,width,label,title,...
#' @param main  Character title shown above the network, as plain text.
#' @param fit_arcs Fit the view to arcs, loops and hidden nodes too? By default with the columns
#'   of .set_curvature() and .add_parts(), with values of two lines or of another size, which can
#'   be wider than the variables or are turned, and with given sizes of the nodes.
#' @param edits Edits of the edges from `.edits_data()`, or `NULL`.
#' @param has_looks Was the look of nodes changed by hand (`.override_data()`)?
#' @param values Style, background and angle of the values on the lines (`.check_value_look()`).
#' @param grid Units of the grid (`.check_grid()`).
#' @return htmlwidget (visNetwork)
#' @noRd
#' @keywords internal
.vis_network <- function(nodes, edges, main,
                         fit_arcs = any(c("smooth.roundness", "selfReference.size", "font.size") %in%
                                          names(edges)) || !is.null(edits) || has_looks ||
                           any(grepl("\n", edges$label, fixed = TRUE)) || "width" %in% names(nodes) ||
                           values$value_angle != 0,
                         edits = NULL, has_looks = FALSE, values = .check_value_look("plain", 1, 0),
                         grid = c(step = 25, major = 4)) {
  has_xy <- all(c("x","y") %in% names(nodes)) &&
    all(is.finite(nodes$x)) && all(is.finite(nodes$y))

  g <- visNetwork::visNetwork(nodes = nodes, edges = edges, main = .escape_html(main)) |>
    visNetwork::visPhysics(enabled = FALSE, stabilization = FALSE) |>
    visNetwork::visInteraction(dragNodes = TRUE, dragView = TRUE, zoomView = TRUE) |>
    visNetwork::visNodes(
      physics = FALSE, borderWidth = 1.5, chosen = FALSE, labelHighlightBold = FALSE,
      shapeProperties = list(borderRadius = 0),
      font = list(align = "center"),
      color = list(
        background = "#FFFFFF", border = "#000000",
        highlight = list(background = "#FFFFFF", border = "#000000"),
        hover     = list(background = "#FFFFFF", border = "#000000")
      )
    ) |>
    visNetwork::visEdges(
      smooth = list(type = "diagonalCross"),
      chosen = FALSE, labelHighlightBold = FALSE,
      color = list(color = "#000000", highlight = "#2B7CE9"),
      arrowStrikethrough = FALSE,
      font = list(background = "#FFFFFF", strokeWidth = 10, mono = TRUE)
    ) |>
    visNetwork::visOptions(highlightNearest = list(enabled = TRUE, degree = 0)) |>
    visNetwork::visEvents(type = "once", beforeDrawing = .js_before_drawing("width" %in% names(nodes)))

  if (fit_arcs) {
    g <- g |> visNetwork::visEvents(type = "once", afterDrawing = .js_fit_arcs())
  }
  if ("attached_to" %in% names(nodes)) {
    js <- .js_drag_attached()
    g <- g |> visNetwork::visEvents(
      dragStart = js$dragStart, dragging = js$dragging, dragEnd = js$dragEnd
    )
  }

  if (!has_xy) {
    # fallback only when x/y are missing
    g <- g |> visNetwork::visIgraphLayout()
  }
  angles <- if ("selfReference.size" %in% names(edges)) .loop_angles()
  g |>
    htmlwidgets::onRender(.js_edge_tooltips()) |>
    htmlwidgets::onRender(.js_edit_edges(), data = list(
      angles = angles, edits = edits, values = values, grid = as.list(grid)
    )) |>
    htmlwidgets::onRender(.js_edit_nodes())
}
