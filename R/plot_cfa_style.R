# Look of the variables in plot_cfa(): `node_labels` and `node_style`.
#
# `.node_looks()` computes shape, size and font once in R. Everything that depends on them uses its result:
# the layouts, the places of residuals and intercepts and the arcs (columns of the layout, see
# `.compute_layout()`), and the browser (columns `width` and `height` of the nodes, `.js_node_sizes()`).

# Usual look of the kinds of nodes. `sizes` are the width and height of the shapes: the exact ones with the `fit`
# "shrink", and the smallest ones with "grow" (argument `text_fit`). Variables and residuals fit the grid of 25 units.
# `half` are the half width and height of the usual shape, for which the distances in the layouts are made. Triangles are
# 1.15 times wider than the `size` of vis.js says, on both sides.
.node_defaults <- list(
  latent    = list(shape = "circle", font = 40L, fit = "shrink", half = c(50, 50),
                   sizes = list(circle = c(100, 100), ellipse = c(120, 70), box = c(100, 60))),
  observed  = list(shape = "box", font = 30L, fit = "grow", half = c(50, 25),
                   sizes = list(circle = c(70, 70), ellipse = c(120, 60), box = c(100, 50))),
  residual  = list(shape = "circle", font = 16L, fit = "grow", half = c(25, 25),
                   sizes = list(circle = c(50, 50), ellipse = c(60, 36), box = c(50, 30))),
  intercept = list(shape = "triangle", font = 16L, fit = "shrink", half = c(18.4, 18.4),
                   sizes = list(triangle = c(36.8, 36.8))),
  # With the value on the line, a residual has the size that it usually has with a value
  residual_label  = list(shape = "circle", font = 20L, fit = "grow", half = c(25, 25),
                         sizes = list(circle = c(50, 50), ellipse = c(60, 36), box = c(50, 30))),
  # Triangles with a value such as -12.34. Whole numbers wider than without it, so that the places are whole numbers too
  intercept_value = list(shape = "triangle", font = 13L, fit = "shrink", half = c(31.4, 31.4),
                         sizes = list(triangle = c(62.8, 62.8)))
)

#' Name in `.node_defaults` of a residual or intercept
#' @param kind `"residual"` or `"intercept"`; others are returned as they are.
#' @param on_line Is the value on the line? One or one for each of `kind`.
#' @noRd
#' @keywords internal
.part_kind <- function(kind, on_line) {
  ifelse(kind == "residual" & on_line, "residual_label",
         ifelse(kind == "intercept" & !on_line, "intercept_value", kind))
}

#' Check `node_labels` of plot_cfa()
#'
#' @param node_labels The argument.
#' @param ids Names of all variables of the model.
#' @return Named character vector, only of the variables that get an own label.
#' @noRd
#' @keywords internal
.check_node_labels <- function(node_labels, ids) {
  if (is.function(node_labels)) {
    out <- node_labels(ids)
    if (!is.character(out) || length(out) != length(ids) || anyNA(out)) {
      rlang::abort(paste0(
        "The function given as `node_labels` must return one text for each of the ", length(ids),
        " names of variables that it gets, without missing values."
      ))
    }
    out <- stats::setNames(as.vector(out), ids)
  } else {
    if (length(node_labels) == 0L) return(character())
    is_text <- if (is.list(node_labels)) {
      all(vapply(node_labels, function(x) is.character(x) && length(x) == 1L && !is.na(x), NA))
    } else {
      is.character(node_labels) && !anyNA(node_labels)
    }
    if (!is_text) {
      rlang::abort(paste0(
        "`node_labels` must be a function or a named vector or list of single texts without missing ",
        "values, e.g. c(x1 = \"Cubes\")."
      ))
    }
    out <- unlist(node_labels)
    nms <- names(node_labels)
    if (is.null(nms) || anyNA(nms) || !all(nzchar(nms))) {
      rlang::abort("All elements of `node_labels` must have names, those of the variables of the model.")
    }
    if (anyDuplicated(nms) > 0L) {
      rlang::abort(paste0("`node_labels` contains more than one label for: ",
                          toString(unique(nms[duplicated(nms)])), "."))
    }
    names(out) <- nms
    unknown <- setdiff(nms, ids)
    if (length(unknown) > 0L) {
      rlang::warn(paste0("`node_labels` contains names that the model does not have; they are ignored: ",
                         toString(unknown), "."))
    }
    out <- out[nms %in% ids]
  }
  gsub("\r\n?", "\n", out)
}

#' Check `node_style` of plot_cfa()
#'
#' @return List with those of the elements `latent`, `observed`, `residual` and `intercept` that change
#'   something. Colors are hexadecimal codes, and circles have the same `width` and `height`.
#' @noRd
#' @keywords internal
.check_node_style <- function(node_style) {
  kinds   <- c("latent", "observed", "residual", "intercept")
  known   <- c("shape", "width", "height", "font_size", "font_color", "font_style", "border_width", "fill", "border")
  allowed <- list(latent = known, observed = known, residual = known,
                  intercept = setdiff(known, c("shape", "height")))
  quoted  <- function(x) paste0("\"", x, "\"", collapse = ", ")
  check_names <- function(x, choices, name) {
    if (!is.list(x) || is.data.frame(x) ||
        (length(x) > 0L && (is.null(names(x)) || !all(names(x) %in% choices) ||
                            anyDuplicated(names(x)) > 0L))) {
      wrong <- if (is.list(x)) setdiff(names(x), c(choices, ""))
      rlang::abort(paste0(
        "`", name, "` must be a list with the names ", quoted(choices), ", each at most once.",
        if (length(wrong) > 0L) paste0(" Not allowed: ", quoted(wrong), ".")
      ))
    }
  }
  if (is.null(node_style)) return(list())
  check_names(node_style, kinds, "node_style")

  out <- lapply(stats::setNames(nm = names(node_style)), function(kind) {
    style <- node_style[[kind]]
    name  <- function(element) paste0("node_style$", kind, if (!is.null(element)) paste0("$", element))
    if (is.null(style)) return(NULL)
    check_names(style, allowed[[kind]], name(NULL))
    style <- style[!vapply(style, is.null, NA)]
    for (element in names(style)) {
      value <- style[[element]]
      if (element %in% c("shape", "font_style")) {
        choices <- if (element == "shape") c("circle", "ellipse", "box") else .font_styles
        if (!is.character(value) || length(value) != 1L || !value %in% choices) {
          rlang::abort(paste0("`", name(element), "` must be one of ", quoted(choices), "."))
        }
      } else if (element %in% c("font_color", "fill", "border")) {
        if (!is.character(value) || length(value) != 1L || is.na(value)) {
          rlang::abort(paste0("`", name(element), "` must be one color."))
        }
        style[[element]] <- .hex_color(value, name(element))
      } else if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || value < 0 ||
                 (value == 0 && element != "border_width")) {
        rlang::abort(paste0("`", name(element), "` must be one finite number, ",
                            if (element == "border_width") "0 or larger." else "larger than 0."))
      }
    }
    if ((style$shape %||% .node_defaults[[kind]]$shape) == "circle") {
      size <- unique(c(style$width, style$height))
      if (length(size) > 1L) {
        rlang::abort(paste0("A circle has one size, but `", name("width"), "` and `", name("height"),
                            "` are different. Use `shape = \"ellipse\"`."))
      }
      style$width <- style$height <- size
    }
    if (length(style) > 0L) style
  })
  out[lengths(out) > 0L]
}

#' Check `text_fit` of plot_cfa() and add it to the style
#'
#' @param text_fit `"grow"` or `"shrink"` for all kinds of nodes, or a vector with their names.
#' @param style List from `.check_node_style()`.
#' @return `style` with the element `fit` for the kinds for which it is not the default.
#' @noRd
#' @keywords internal
.add_text_fit <- function(text_fit, style) {
  kinds   <- c("latent", "observed", "residual", "intercept")
  nms     <- names(text_fit)
  if (!is.character(text_fit) || length(text_fit) == 0L || !all(text_fit %in% c("grow", "shrink")) ||
      (is.null(nms) && length(text_fit) != 1L)) {
    rlang::abort(paste0(
      "`text_fit` must be \"grow\" or \"shrink\", or a vector of these values with the kinds of nodes as names, ",
      "e.g. c(latent = \"shrink\", observed = \"grow\")."
    ))
  }
  if (is.null(nms)) text_fit <- stats::setNames(rep(unname(text_fit), length(kinds)), kinds)
  if (!all(names(text_fit) %in% kinds) || anyDuplicated(names(text_fit)) > 0L) {
    rlang::abort(paste0("The names of `text_fit` must be ", paste0("\"", kinds, "\"", collapse = ", "),
                        ", each at most once."))
  }
  for (kind in names(text_fit)) {
    if (text_fit[[kind]] != .node_defaults[[kind]]$fit) style[[kind]]$fit <- text_fit[[kind]]
  }
  style
}

#' Hexadecimal code of a color
#'
#' The browser does not know all color names of R. Transparency is dropped.
#' @param color One color.
#' @param name Name of the argument for the error.
#' @param row Name of its row, if it is a column.
#' @noRd
#' @keywords internal
.hex_color <- function(color, name, row = NULL) {
  rgb <- tryCatch(grDevices::col2rgb(color), error = function(e) {
    rlang::abort(paste0("`", name, "` contains \"", color, "\", which is not a color in R",
                        if (!is.null(row)) paste0(": ", row), "."))
  })
  grDevices::rgb(rgb[1], rgb[2], rgb[3], maxColorValue = 255)
}

# Widths of characters as a part of the font size. Those that are not listed count as 1. For `.line_widths()` and
# `lineWidths()` in `.js_node_looks()`
.character_widths <- c("fijltI.,:;'|!/ " = 0.28, "r-()" = 0.34, "abcdeghknopqsuvxyz0123456789_J\u2013" = 0.56,
                       "FLTZ" = 0.62, "ABEKPSVXY" = 0.67, "CDHNRUw" = 0.73, "GOQ" = 0.78, "Mm" = 0.84)

#' Widths of the lines of labels
#'
#' The widths of the characters are those of Arial, the font of vis.js, rounded up in groups, with a
#' reserve for similar fonts. Bold text counts as 10% wider, and sub- and superscripts have 70% of the size. Spaces at
#' the ends of the lines count only if they are drawn in a box that is as wide as its text.
#' @param label Character vector.
#' @param own Is it an own label, whose Markdown counts (`.parse_label()`)?
#' @param font_style One of `.font_styles`.
#' @param trim Without the spaces at the ends of the lines?
#' @return List with one numeric vector per label: the width of each line as a part of the font size.
#' @noRd
#' @keywords internal
.line_widths <- function(label, own = rep(FALSE, length(label)), font_style = "plain", trim = TRUE) {
  chars  <- strsplit(names(.character_widths), "")
  widths <- stats::setNames(rep(unname(.character_widths), lengths(chars)), unlist(chars))

  is_bold <- grepl("bold", font_style, fixed = TRUE)
  lapply(seq_along(label), function(i) {
    text <- if (own[i]) .parse_label(label[i]) else list(char = strsplit(label[i], "")[[1]], bold = FALSE, script = "")
    ch <- text$char
    w  <- unname(widths[ch])
    # Latin letters with diacritics, without the wide ones; Greek letters
    latin <- grepl("[\u00c0-\u017f]", ch) & !grepl("[\u00c6\u00e6\u0152\u0153\u0174]", ch)
    w[latin] <- ifelse(ch == tolower(ch), 0.62, 0.78)[latin]
    w[grepl("[\u0370-\u03ff]", ch)] <- 0.84
    w <- ifelse(is.na(w), 1, w) * ifelse(text$bold | is_bold, .bold_width, 1) * ifelse(text$script == "", 1, .script_size)
    is_break <- ch == "\n"
    line   <- factor(cumsum(is_break), levels = 0:sum(is_break))
    if (trim) {
      ink <- ch != " " & !is_break
      # Behind the first and before the last other character of the line
      w[!(stats::ave(ink, line, FUN = cumsum) > 0 & rev(stats::ave(rev(ink), rev(line), FUN = cumsum)) > 0)] <- 0
    }
    unname(vapply(split(w[!is_break], line[!is_break]), sum, numeric(1)))
  })
}

#' Font size with which a label fits into its node
#'
#' There are at least 5 units between the text and the border, less in very small nodes and in triangles. The text in
#' a triangle is where it has the same distance from all three sides (`.js_triangle_text()`).
#' @param label Labels.
#' @param shape `"circle"`, `"ellipse"`, `"box"` or `"triangle"`.
#' @param width,height Size of the node, `NA` where it grows with the text.
#' @param largest Largest font size.
#' @param own,font_style See `.line_widths()`.
#' @return Integer vector.
#' @noRd
#' @keywords internal
.label_font <- function(label, shape = "circle", width = 100, height = 100, largest = 40L,
                        own = rep(FALSE, length(label)), font_style = "plain") {
  room <- function(size) size / 2 - min(5, size / 8)
  out <- vapply(.line_widths(label, own, font_style), function(w) {
    # Corners of the lines, whose letters are up to 0.4 above and below their middle
    x <- 1.05 * w / 2
    y <- abs(seq_along(w) - (length(w) + 1) / 2) + 0.4
    fits <- if (shape == "triangle") {
      # Letters are 0.72 high. The radius of the circle inside the triangle is sqrt(3) / 6 of its width
      (sqrt(3) / 6 * width - min(2.5, width / 16)) / (sqrt(3) / 3 * max(x) + (length(w) - 0.28) / 3)
    } else if (shape == "box") {
      c(room(width) / max(x), 2 * room(height) / length(w))
    } else {
      room(width) / sqrt(x^2 + (y * (room(width) / room(height)))^2)
    }
    min(largest, fits, na.rm = TRUE)
  }, numeric(1))
  as.integer(pmax(1, floor(out)))
}

#' Size that a node needs for its label
#'
#' For the shapes that keep their proportions. Boxes get theirs from vis.js, which measures the text.
#' @param label,shape,own,font_style See `.label_font()`; not `"box"`.
#' @param font Font sizes, one for each label.
#' @param least Usual width and height, the smallest ones.
#' @return Matrix with the columns width and height. The text is 5 units or more away from the border, in triangles 2.5. One line in
#'   a circle counts with its width, as in vis.js. A unit too much is no reason to grow.
#' @noRd
#' @keywords internal
.grown_size <- function(label, shape, font, least, own, font_style) {
  lines <- .line_widths(label, own, font_style)
  t(vapply(seq_along(lines), function(i) {
    w <- lines[[i]]
    font <- font[i]
    x <- font * w / 2
    y <- font * if (shape == "circle" && length(w) == 1L) 0 else abs(seq_along(w) - (length(w) + 1) / 2) + 0.4
    size <- if (shape == "triangle") {
      # The inverse of the formula in `.label_font()`
      rep(2 * sqrt(3) * (1.05 * sqrt(3) / 3 * max(x) + font * (length(w) - 0.28) / 3 + 2.5), 2)
    } else {
      room <- least / 2 - 5
      2 * (room * max(sqrt((x / room[1])^2 + (y / room[2])^2)) + 5)
    }
    if (size[1] > least[1] + 1) size else least
  }, numeric(2)))
}

#' Shape, size and font of nodes
#'
#' A given width, height or font size is exact. Without a width and height, a node has the usual size; with the `fit`
#' `"grow"`, it is larger if the label needs it, so that the font keeps its size. With only one of them, the other one is the
#' usual one, and only boxes grow in its direction. Where the size does not follow the text, the font gets smaller.
#' @param kind One of the names of `.node_defaults`.
#' @param label Labels of the nodes.
#' @param style Element of the list from `.check_node_style()`, with that of `.add_text_fit()`, or `NULL`.
#' @param own Is the label one of `node_labels` or `part_labels`? Only these can have Markdown.
#' @return Tibble with `shape`, `width` and `height` (`NA` where vis.js makes a box as large as its text), `least_x` and
#'   `least_y` (the usual size, the smallest one in this case), `font`, and `half_x` and `half_y`: half the width and height
#'   for the layouts, estimated where vis.js finds the size. `drawn_x` is half the width with which the browser will draw
#'   the node, also with an abbreviated label.
#' @noRd
#' @keywords internal
.node_looks <- function(kind, label, style = NULL, own = rep(FALSE, length(label))) {
  usual  <- .node_defaults[[kind]]
  shape  <- style$shape %||% usual$shape
  least  <- usual$sizes[[shape]]
  grows  <- (style$fit %||% usual$fit) == "grow"
  font_style <- style$font_style %||% "plain"
  n <- length(label)
  free <- grows & if (shape == "box") c(is.null(style$width), is.null(style$height)) else {
    rep(is.null(style$width) && is.null(style$height), 2)
  }
  width  <- as.numeric(style$width %||% if (free[1]) NA else least[1])
  height <- if (shape == "triangle") width else as.numeric(style$height %||% if (free[2]) NA else least[2])
  font   <- if (is.null(style$font_size)) {
    .label_font(label, shape, width, height, usual$font, own, font_style)
  } else {
    rep(style$font_size, n)
  }
  width  <- rep(width, n)
  height <- rep(height, n)
  half_x <- drawn_x <- width / 2
  half_y <- height / 2
  if (shape == "box") {
    # What vis.js needs for the text
    lines  <- .line_widths(label, own, font_style, trim = FALSE)
    text_x <- pmax(vapply(lines, max, 0) * font + 10, least[1])
    text_y <- pmax(lengths(lines) * font + 10, least[2])
    if (free[2] && !free[1]) {
      height <- text_y
      half_y <- height / 2
    }
    # Boxes that grow with an abbreviated label count with their usual size, whatever the label is
    counted <- if (is.null(style$font_size) && shape == usual$shape) own else rep(TRUE, n)
    half_x  <- dplyr::coalesce(half_x, ifelse(counted, text_x, least[1]) / 2)
    half_y  <- dplyr::coalesce(half_y, ifelse(counted, text_y, least[2]) / 2)
    drawn_x <- dplyr::coalesce(drawn_x, text_x / 2)
  } else if (free[1] && n > 0L) {
    grown  <- .grown_size(label, shape, font, least, own, font_style)
    width  <- grown[, 1]
    height <- grown[, 2]
    half_x <- drawn_x <- width / 2
    half_y <- height / 2
  }
  tibble::tibble(shape = shape, width = width, height = height, least_x = rep(least[1], n), least_y = rep(least[2], n),
                 font = font, half_x = half_x, half_y = half_y, drawn_x = drawn_x)
}

#' Labels, shapes, sizes and fonts of all variables
#'
#' @param latent,observed Names of the variables.
#' @param own Labels from `.check_node_labels()`.
#' @param style List from `.check_node_style()`.
#' @return Tibble with `id`, `label`, `latent` and the columns of `.node_looks()`.
#' @noRd
#' @keywords internal
.variable_looks <- function(latent, observed, own, style) {
  looks <- function(kind, ids) {
    is_own <- ids %in% names(own)
    label  <- vapply(ids, .generate_node_labels, "", latent = kind == "latent", USE.NAMES = FALSE)
    label[is_own] <- own[ids[is_own]]
    if (kind == "observed") label[is_own] <- .pad_lines(label[is_own])
    dplyr::bind_cols(tibble::tibble(id = ids, label = label, latent = rep(kind == "latent", length(ids))),
                     .node_looks(kind, label, style[[kind]], is_own))
  }
  dplyr::bind_rows(looks("latent", latent), looks("observed", observed))
}

#' Pad every line of a label to at least the 8 characters of the default labels of observed variables
#'
#' With the same number of spaces on both sides, so that the text stays in the middle. For own labels: the
#' characters of their Markdown do not count.
#' @noRd
#' @keywords internal
.pad_lines <- function(label) {
  vapply(label, function(text) {
    # The space keeps empty lines at the end
    lines  <- strsplit(paste0(text, "\n "), "\n", fixed = TRUE)[[1]]
    lines  <- lines[-length(lines)]
    shown  <- .parse_label(text)$char == "\n"
    count  <- tabulate(cumsum(shown)[!shown] + 1L, length(lines))
    spaces <- strrep(" ", ceiling(pmax(0, 8 - count) / 2))
    paste0(spaces, lines, spaces, collapse = "\n")
  }, "", USE.NAMES = FALSE)
}

#' Columns of the nodes for a style
#'
#' @param nodes Nodes of one kind, or all variables.
#' @param kind Kind of each node.
#' @param looks Tibble from `.node_looks()` with one row per node.
#' @param style List from `.check_node_style()`.
#' @return `nodes` with the columns `width`, `height`, `font.color`, `font.style` and `borderWidth`, as far as they are
#'   needed, with the given colors and, for boxes that grow with their text, with their smallest size. `font.style` is not an option of vis.js; `.js_label_text()` reads it.
#' @noRd
#' @keywords internal
.add_style <- function(nodes, kind, looks, style) {
  given <- function(element, missing) {
    value <- lapply(style, `[[`, element)
    unlist(lapply(kind, function(k) value[[k]] %||% missing))
  }
  nodes$width  <- looks$width
  nodes$height <- looks$height
  nodes$widthConstraint.minimum  <- .least_text(looks$least_x, is.na(looks$width) & kind != "intercept")
  nodes$heightConstraint.minimum <- .least_text(looks$least_y, is.na(looks$height) & kind != "intercept")
  nodes$`color.background` <- given("fill", "white")
  nodes$`color.border`     <- given("border", "black")
  extra <- list(font.color = given("font_color", NA_character_), font.style = given("font_style", NA_character_),
                borderWidth = given("border_width", NA_real_))
  for (column in names(extra)) {
    if (!all(is.na(extra[[column]]))) nodes[[column]] <- extra[[column]]
  }
  nodes
}

#' Smallest width or height of the text with which vis.js makes a node at least as large as `least`
#'
#' It adds 5 units on each side.
#' @noRd
#' @keywords internal
.least_text <- function(least, needed) ifelse(needed, least - 10, NA_real_)

#' How much larger than usual are residuals and intercepts?
#'
#' The largest ones of all groups, so that the places are the same in all of them.
#' @param style List from `.check_node_style()`.
#' @param parts Tibble from `.label_parts()`.
#' @return List with `residual` (`shape`, `half_x`, `half_y`) and `intercept` (half the width that is added
#'   to the usual one).
#' @noRd
#' @keywords internal
.part_sizes <- function(style, parts) {
  largest <- function(part) {
    here  <- parts$part == part
    kind  <- .part_kind(part, all(parts$on_line[here]))
    looks <- .node_looks(kind, parts$text[here], style[[part]], own = parts$on_line[here])
    if (nrow(looks) == 0L) return(list(shape = "circle", half_x = 0, half_y = 0))
    list(shape = looks$shape[1], half_x = max(looks$half_x), half_y = max(looks$half_y))
  }
  residual  <- largest("residual")
  # Smaller ones do not get less room
  list(residual = residual, intercept = max(0, largest("intercept")$half_x - .node_defaults$intercept$half[1]))
}

#' Distance from the middle of a node to its border
#'
#' @param shape Shape of the node.
#' @param half_x,half_y Half its width and height.
#' @param dir_x,dir_y Directions, unit vectors.
#' @noRd
#' @keywords internal
.border_distance <- function(shape, half_x, half_y, dir_x, dir_y) {
  if (shape == "circle") return(rep(half_x, length(dir_x)))
  if (shape == "ellipse") return(half_x * half_y / sqrt((half_y * dir_x)^2 + (half_x * dir_y)^2))
  pmin(half_x / abs(dir_x), half_y / abs(dir_y))
}

#' JavaScript that gives nodes exactly the size of their columns `width` and `height`
#'
#' vis.js makes every shape at least as large as its label, and an ellipse twice as high as the text. For a
#' node with these columns, `resize()` of its shape sets the size afterwards, also if the text sticks out. A
#' missing value leaves the size of vis.js. The margins put the text into the middle, because vis.js draws it
#' at a distance from the left (and in boxes the upper) end.
#'
#' vis.js draws the border with the same width at every zoom, half of it outside the shape, but arrowheads
#' end at the edge of a circle or ellipse. With a wider border, they end outside it.
#'
#' The code runs in the event handler before the first drawing (`this` is the network), after
#' `.js_resize()`. `.js_override()` calls the function for one node, `.js_node_size()`, after a change by hand.
#' @noRd
#' @keywords internal
.js_node_sizes <- function() {
  paste0("function() {
    var net = this, setSize = ", .js_node_size(), ";
    Object.values(net.body.nodes).forEach(function(node) { setSize(net, node); });
  }")
}
.js_node_size <- function() {
  "function(net, node) {
      var shape = node.shape, resize = shape.resize, toBorder = shape.distanceToBorder,
          margin = shape.margin;
      // vis.js makes a new object for another shape
      if (node.options.shape === 'triangle' || shape.lavDiagSized) return;
      shape.lavDiagSized = true;
      shape.resize = function() {
        var width = node.options.width, height = node.options.height;
        if (margin) shape.margin = margin;
        resize.apply(shape, arguments);
        if (typeof width === 'number') shape.width = width;
        if (typeof height === 'number') shape.height = height;
        shape.radius = shape.width / 2;
        if (node.options.shape === 'circle') node.options.size = shape.radius;
        if (margin && shape.textSize) {
          var x = (shape.width - shape.textSize.width) / 2, y = (shape.height - shape.textSize.height) / 2;
          shape.margin = {left: x, right: x, top: y, bottom: y};
        }
      };
      shape.distanceToBorder = function() {
        var out = toBorder.apply(shape, arguments), wide = node.options.borderWidth - 1.5;
        return node.options.shape === 'box' || !(wide > 0) ? out : out + wide / 2 / net.getScale();
      };
      node.needsRefresh();
    }"
}
