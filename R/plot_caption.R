# Text below hopper_plot(), modification_plot(), constraint_plot(), resid_qq() and item_fit_plot() ---
#
# ggplot2 draws a caption in one font. The theme element of this file draws the same caption with
# an italic p before a relation sign and in "p-value" (APA style). In the interactive versions it also draws a
# second column on the left, with the abbreviations of the tooltips, and wraps the lines of both
# columns. person_fit_plot() and item_fit_plot() use the element also for other texts: labels of the
# panels and persons, titles of the axes and of the legend. The labels of the plot are ordinary strings
# in all cases.

# Italic in captions and labels: p before a relation sign, not at the end of a longer word, and the p of
# "p-value" and "p-values"
.caption_italic <- "(?<![\\p{L}\\p{N}_.])p(?= (?:<|>|=)|-values?(?![\\p{L}\\p{N}_]))"

# Italic in the title of an axis or legend: SD, also in the plural, whose s stays upright
.sd_italic <- "(?<![\\p{L}\\p{N}_.])SD(?=s?(?![\\p{L}\\p{N}_]))"

# Italic in the tooltips and in the list of their abbreviations: statistical symbols as words, and the d of a
# squared distance
.symbol_italic <- "(?<![\\p{L}\\p{N}_])(?:(?:Mdn|SD|SE|df|P|p|r|z)(?![\\p{L}\\p{N}_])|d(?=\u00b2))"

#' Add the caption of a plot, with italics and the abbreviations of the tooltips
#'
#' A theme set by the user can leave out the captions or draw them with an element of another
#' package. The caption is then left to it, without italics and abbreviations.
#' @param p A ggplot object.
#' @param caption Single string, or `NULL` for none.
#' @param glossary Single string for the left column (`.tooltip_glossary()`), or `NULL` for a plot
#'   without tooltips.
#' @return `p` with a caption; unchanged if there is no text.
#' @keywords internal
#' @noRd
.plot_add_caption <- function(p, caption, glossary = NULL) {
  if (is.null(caption) && is.null(glossary)) return(p)
  theme <- ggplot2::theme_get()
  if (!.is_plain_text(theme[["plot.caption"]])) return(p + ggplot2::labs(caption = caption))

  # ggplot2 draws nothing at all without a label
  p <- p + ggplot2::labs(caption = caption %||% "")
  if (is.null(glossary)) return(p + ggplot2::theme(plot.caption = .text_element(.caption_italic)))
  margin <- ggplot2::calc_element("plot.margin", theme + p$theme)
  p + ggplot2::theme(
    plot.caption          = .text_element(.caption_italic, glossary, margin[c(2L, 4L)]),
    plot.caption.position = "plot"
  )
}

#' Draw symbols in other texts of a plot in italics
#'
#' A user's `element_text()` replaces the element that it changes. In ggplot2 4.0, the text keeps our class
#' if either the drawn element or its parent has it. With both, for example `strip.text.x` and
#' `strip.text`, the italics therefore survive a change of one of them. Other children of the parent, for
#' example `axis.text.x`, get our class, too, so `italic` must not match their labels.
#' @param p A ggplot object.
#' @param elements Names of theme elements: the one that is drawn, after its parent if that has to be set.
#' @param italic Regular expression (PCRE) for the italic parts.
#' @return `p` with the elements in its theme. Unchanged if the theme of the session leaves out the text or
#'   draws it with an element of another package.
#' @keywords internal
#' @noRd
.plot_add_italics <- function(p, elements, italic) {
  theme <- ggplot2::theme_get()
  if (!.is_plain_text(ggplot2::calc_element(elements[length(elements)], theme))) return(p)
  for (name in elements) {
    users <- theme[[name]]
    if (!.is_plain_text(users)) next
    # As in the complete themes of ggplot2: `theme(axis.text = element_blank())` removes the text
    new <- .text_element(italic, inherit_blank = users$inherit.blank %||% TRUE)
    p   <- p + do.call(ggplot2::theme, stats::setNames(list(new), name))
  }
  p
}

#' Can our element take the place of this one?
#' @param element Element of a theme, or `NULL` if the theme does not set it.
#' @return `FALSE` for `element_blank()` and for elements of other packages.
#' @keywords internal
#' @noRd
.is_plain_text <- function(element) {
  is.null(element) || identical(class(element), class(ggplot2::element_text()))
}

#' Theme element for text with italic parts
#'
#' The order of the classes matters, because it has to satisfy two rules of ggplot2 4.0:
#' * `element_text()` can be merged into an element only if it inherits from the first class of
#'   that element. The first class must therefore be one of ggplot2's, or a user's
#'   `theme(plot.caption = element_text(size = 12))` would be an error.
#' * ggplot2 has a method of `element_grob()` for the class `ggplot2::element_text`, but none for
#'   its synonym `element_text`. With the synonym first and our class second, our method is found.
#'
#' If ggplot2 finds a method for the first class (as versions before 4.0 do) or if the user
#' replaces the element, the text is drawn as ordinary text.
#' @param italic Regular expression (PCRE) for the italic parts.
#' @param glossary Text of the left column of a caption, or `NULL`.
#' @param side_margins Right and left margin of the plot, a unit; only with `glossary`.
#' @param inherit_blank Does `element_blank()` in the parent remove the text?
#' @return An element for `ggplot2::theme()`.
#' @keywords internal
#' @noRd
.text_element <- function(italic, glossary = NULL, side_margins = NULL, inherit_blank = FALSE) {
  e <- ggplot2::element_text(inherit.blank = inherit_blank)
  class(e) <- unique(c("element_text", "lavdiag_text", class(e)))
  attr(e, "lavdiag_italic")       <- italic
  attr(e, "lavdiag_glossary")     <- glossary
  attr(e, "lavdiag_side_margins") <- side_margins
  e
}

#' Draw the element of `.text_element()`
#'
#' ggplot2 makes the grob. Without a second column only its text is replaced, so position, angle and
#' size are those of ggplot2.
#' @param element,label,... See [ggplot2::element_grob()]. `label` can have several elements (axis).
#' @return A grob.
#' @keywords internal
#' @noRd
#' @exportS3Method ggplot2::element_grob
element_grob.lavdiag_text <- function(element, label = "", ...) {
  grob     <- NextMethod()
  italic   <- attr(element, "lavdiag_italic", exact = TRUE)
  glossary <- attr(element, "lavdiag_glossary", exact = TRUE)
  text     <- is.character(label) && length(label) > 0L && !anyNA(label)
  i        <- length(grob$children)
  if (!text || !i || !inherits(grob$children[[i]], "text")) return(grob)
  old <- grob$children[[i]]

  if (!is.null(glossary) && length(label) == 1L) {
    return(grid::gTree(
      glossary = glossary, caption = label, italic = italic,
      margin = element@margin, side_margins = attr(element, "lavdiag_side_margins", exact = TRUE),
      text_gp = old$gp, cl = "lavdiag_caption_columns"
    ))
  }
  if (!any(grepl(italic, label, perl = TRUE)) || isTRUE(old$check.overlap) ||
      length(old$x) != length(label) || length(old$y) != length(label)) {
    return(grob)
  }
  new <- grid::gTree(
    label = label, italic = italic, x = old$x, y = old$y, hjust = old$hjust, vjust = old$vjust, rot = old$rot,
    text_gp = old$gp, name = old$name, cl = "lavdiag_text_parts"
  )
  grid::setChildren(grob, do.call(grid::gList, c(unclass(grob$children)[-i], list(new))))
}

# Lines and their parts -----------------------------------------------------------------------

#' Split a line into words, and words into plain and italic parts
#' @param line Single string.
#' @param italic Regular expression (PCRE) for the italic parts.
#' @return Data frame with one row per part: `text` (without spaces), `italic`, `word` (number of the
#'   word) and `space` (is there a space before the part?). A no-break space separates parts, but not
#'   words. Spaces are never drawn as text, because devices and browsers cut them off.
#' @keywords internal
#' @noRd
.caption_parts <- function(line, italic) {
  char <- strsplit(line, "")[[1]]
  n    <- length(char)
  gap  <- char %in% c(" ", "\u00a0")
  if (all(gap)) {
    return(data.frame(text = character(), italic = logical(), word = integer(), space = logical()))
  }
  at   <- gregexpr(italic, line, perl = TRUE)[[1]]
  is_italic <- rep(FALSE, n)
  for (i in which(at > 0L)) {
    is_italic[seq(at[i], length.out = attr(at, "match.length")[i])] <- TRUE
  }
  # A new part begins at a change of the font and after a space
  part  <- cumsum(c(TRUE, is_italic[-1L] != is_italic[-n] | gap[-n]))
  part[gap] <- NA
  first <- which(!is.na(part) & !duplicated(part))
  data.frame(
    text   = vapply(split(char, part), paste, "", collapse = "", USE.NAMES = FALSE),
    italic = is_italic[first],
    word   = cumsum(char == " ")[first],
    space  = c(FALSE, gap[-n])[first]
  )
}

#' Font of the italic parts
#' @param gp Graphical parameters of the plain text.
#' @return `gp` with an italic font; bold text stays bold.
#' @keywords internal
#' @noRd
.caption_italic_gp <- function(gp) {
  gp$font <- c(3L, 4L, 3L, 4L)[gp$font %||% 1L]
  gp
}

#' Widths of texts on the current device
#' @param text Character vector.
#' @param italic Logical vector.
#' @param gp Graphical parameters of the plain text.
#' @return Numeric vector in inches.
#' @keywords internal
#' @noRd
.caption_widths <- function(text, italic, gp) {
  fonts <- list(gp, .caption_italic_gp(gp))
  key   <- paste(italic, text)
  first <- which(!duplicated(key))
  width <- vapply(first, function(i) {
    grid::convertWidth(grid::grobWidth(grid::textGrob(text[i], gp = fonts[[1L + italic[i]]])),
                       "inches", valueOnly = TRUE)
  }, 0)
  width[match(key, key[first])]
}

#' Width of a space and distance of two lines on the current device
#'
#' As differences of two sizes, because devices do not agree on spaces at the end of a text.
#' @param gp Graphical parameters.
#' @return Named numeric vector in inches: `space`, `line` and `one`, the height of one line.
#' @keywords internal
#' @noRd
.caption_sizes <- function(gp) {
  height <- function(x) {
    grid::convertHeight(grid::grobHeight(grid::textGrob(x, gp = gp)), "inches", valueOnly = TRUE)
  }
  width <- .caption_widths(c("x x", "xx"), c(FALSE, FALSE), gp)
  one   <- height("M")
  c(space = width[1] - width[2], line = height("M\nM") - one, one = one)
}

#' Break a text into lines that fit a width
#' @param text Single string; a line break in it stays.
#' @param italic See `.caption_parts()`.
#' @param width Width in inches; `Inf` for no further breaks.
#' @param gp Graphical parameters of the plain text.
#' @param space Width of a space in inches.
#' @return List with one data frame per line, see `.caption_parts()`, each with the widths of the
#'   parts in `width`. A single word that is too wide has a line of its own.
#' @keywords internal
#' @noRd
.caption_wrap <- function(text, italic, width, gp, space) {
  lines <- strsplit(text, "\n", fixed = TRUE)[[1]]
  out <- lapply(lines, function(line) {
    parts <- .caption_parts(line, italic)
    if (!nrow(parts)) return(list(cbind(parts, width = numeric())))
    parts$width <- .caption_widths(parts$text, parts$italic, gp)
    id    <- match(parts$word, unique(parts$word))
    inner <- parts$space & duplicated(id)   # no-break spaces
    words <- as.vector(tapply(parts$width + space * inner, id, sum))
    row   <- integer(length(words))
    now   <- 1L
    used  <- 0
    for (i in seq_along(words)) {
      if (i > 1L && used + space + words[i] > width) {
        now  <- now + 1L
        used <- 0
      }
      used   <- used + words[i] + if (used > 0) space else 0
      row[i] <- now
    }
    lapply(unname(split(parts, row[id])), function(x) {
      x$space[1L] <- FALSE
      x
    })
  })
  unlist(out, recursive = FALSE)
}

#' Width of each line of `.caption_wrap()`
#' @keywords internal
#' @noRd
.caption_line_widths <- function(lines, space) {
  vapply(lines, function(x) sum(x$width) + space * sum(x$space), 0)
}

#' Text grobs for lines with plain and italic parts
#'
#' The position of a line is the one that R gives the line of a text with several lines. Parts of
#' the same font are drawn as one text, so a line without italics is drawn as by ggplot2.
#' @param lines Result of `.caption_wrap()`.
#' @param x,y,hjust,vjust Position of the text in inches, and its justification.
#' @param gp,sizes Graphical parameters of the plain text, and `.caption_sizes()` for them.
#' @param rot Angle in degrees. The text is turned around its position (`x`, `y`), as R does it.
#' @return List of text grobs.
#' @keywords internal
#' @noRd
.caption_grobs <- function(lines, x, y, hjust, vjust, gp, sizes, rot = 0) {
  fonts <- list(gp, .caption_italic_gp(gp))
  n     <- length(lines)
  grobs <- lapply(seq_len(n), function(i) {
    parts <- lines[[i]]
    if (!nrow(parts)) return(NULL)
    run    <- cumsum(c(TRUE, diff(parts$italic) != 0))
    first  <- !duplicated(run)
    italic <- parts$italic[first]
    text   <- paste0(ifelse(parts$space & !first, " ", ""), parts$text)
    text   <- vapply(split(text, run), paste, "", collapse = "")
    width  <- .caption_widths(text, italic, gp)
    start  <- cumsum(parts$space[first] * sizes[["space"]]) + c(0, cumsum(width)[-length(width)])
    start  <- x - hjust * (max(start) + width[length(width)]) + start
    at     <- rep(y + ((1 - vjust) * (n - 1) - (i - 1)) * sizes[["line"]], length(text))
    if (rot != 0) {
      right <- start - x
      up    <- at - y
      angle <- rot * pi / 180
      start <- x + right * cos(angle) - up * sin(angle)
      at    <- y + right * sin(angle) + up * cos(angle)
    }
    lapply(seq_along(text), function(j) {
      grid::textGrob(text[j], x = grid::unit(start[j], "inches"), y = grid::unit(at[j], "inches"),
                     hjust = 0, vjust = vjust, rot = rot, gp = fonts[[1L + italic[j]]])
    })
  })
  unlist(grobs, recursive = FALSE)
}

# One column: text as ggplot2 places it -------------------------------------------------------

#' @keywords internal
#' @noRd
#' @exportS3Method grid::makeContent
makeContent.lavdiag_text_parts <- function(x) {
  n     <- length(x$label)
  at_x  <- grid::convertX(x$x, "inches", valueOnly = TRUE)
  at_y  <- grid::convertY(x$y, "inches", valueOnly = TRUE)
  hjust <- rep_len(x$hjust, n)
  vjust <- rep_len(x$vjust, n)
  rot   <- rep_len(x$rot, n)
  # A theme can give every label of an axis its own font or color; grid recycles them
  fonts <- lapply(seq_len(max(1L, lengths(x$text_gp))), function(i) x$text_gp[i])
  sizes <- lapply(fonts, .caption_sizes)
  font  <- rep_len(seq_along(fonts), n)
  grobs <- lapply(seq_len(n), function(i) {
    gp    <- fonts[[font[i]]]
    size  <- sizes[[font[i]]]
    lines <- .caption_wrap(x$label[i], x$italic, Inf, gp, size[["space"]])
    .caption_grobs(lines, at_x[i], at_y[i], hjust[i], vjust[i], gp, size, rot[i])
  })
  grid::setChildren(x, do.call(grid::gList, unlist(grobs, recursive = FALSE)))
}

# Two columns: abbreviations and caption ------------------------------------------------------

#' Lines of the two columns for a width
#'
#' The caption gets the share of the width that makes the higher column as low as possible, and
#' never more than it needs. Its lines are aligned on the left, so that the beginnings of its
#' sentences can be seen although lines are broken; the longest line ends at the right margin. A
#' line break after a comma, inside of a sentence, counts as a space. Together with the breaks
#' made here it would leave single words in a line.
#' @param x Grob of `element_grob.lavdiag_text()`.
#' @param width Width of both columns in inches.
#' @return List with `left` and `right` (lines), `right_width`, `sizes` and `height` in inches.
#' @keywords internal
#' @noRd
.caption_columns <- function(x, width) {
  gp    <- x$text_gp
  sizes <- .caption_sizes(gp)
  wrap  <- function(text, italic, width) .caption_wrap(text, italic, width, gp, sizes[["space"]])
  gap   <- 2 * sizes[["line"]]
  caption <- gsub(",\n", ", ", x$caption, fixed = TRUE)
  best  <- NULL
  if (!nzchar(caption)) {
    best <- list(left = wrap(x$glossary, .symbol_italic, width), right = list(), right_width = 0)
  } else {
    for (share in c(0.5, 0.45, 0.55, 0.4, 0.6)) {
      right <- wrap(caption, x$italic, share * (width - gap))
      right_width <- max(.caption_line_widths(right, sizes[["space"]]))
      left  <- wrap(x$glossary, .symbol_italic, width - gap - right_width)
      if (is.null(best) || max(length(left), length(right)) < best$n) {
        best <- list(left = left, right = right, right_width = right_width,
                     n = max(length(left), length(right)))
      }
    }
  }
  n <- max(length(best$left), length(best$right))
  best$sizes <- sizes
  # Below the last line, room for letters such as g and p
  best$height <- sizes[["one"]] + (n - 1) * sizes[["line"]] + 0.4 * sizes[["one"]]
  best
}

#' Height of the row for the two columns
#'
#' ggplot2 uses the height of the grob as the height of a row of its layout. grid asks for it when
#' it computes the layout, in the viewport of the whole plot, whose width is then known.
#' @keywords internal
#' @noRd
#' @exportS3Method grid::heightDetails
heightDetails.lavdiag_caption_columns <- function(x) {
  inches <- function(u) sum(grid::convertWidth(u, "inches", valueOnly = TRUE))
  width  <- inches(grid::unit(1, "npc")) - inches(x$side_margins)
  grid::unit(.caption_columns(x, width)$height, "inches") + x$margin[1L] + x$margin[3L]
}

#' @keywords internal
#' @noRd
#' @exportS3Method grid::makeContent
makeContent.lavdiag_caption_columns <- function(x) {
  width <- grid::convertWidth(grid::unit(1, "npc"), "inches", valueOnly = TRUE)
  top   <- grid::convertY(grid::unit(1, "npc") - x$margin[1L], "inches", valueOnly = TRUE)
  cols  <- .caption_columns(x, width)
  draw  <- function(lines, at) .caption_grobs(lines, at, top, 0, 1, x$text_gp, cols$sizes)
  grid::setChildren(x, do.call(
    grid::gList, c(draw(cols$left, 0), draw(cols$right, width - cols$right_width))
  ))
}
