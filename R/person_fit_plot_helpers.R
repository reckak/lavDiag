# Internal helpers of person_fit_plot(): persons and items to show, the table that is drawn, the layers of
# `type = "detail"` and `"overview"`, and the texts (`"scatter"`: person_fit_plot_scatter.R). The distributions
# come from person_fit_expected.R, the answers and the estimates from the attribute `lavdiag_person_fit_model` of
# the result of person_fit().

# Size of the expected answers relative to the answers
.person_fit_plot_small <- 0.62

# Probabilities from low to high; curve outside and inside the range; deviations from low to high; numbers
.person_fit_colours <- list(
  ramp      = c("#f1f6fd", "#cce3fd", "#84b9f3", "#338ced", "#1757ac"),
  curve     = c(outside = "#dbe7f5", inside = "#84b9f3"),
  deviation = c("#b82a2b", "#ec7a7b", "#efefef", "#519ced", "#1757ac"),
  text      = c(dark = "#262626", light = "#ffffff")
)

# What is shown -------------------------------------------------------------------------

#' Persons to show, in the order of the panels or rows; for `type = "scatter"` those with a number
#'
#' @param x,type,persons,n Arguments of person_fit_plot().
#' @return Rows of `x`, none for `n = 0`, which only `type = "scatter"` allows. Aborts if `x` cannot be plotted.
#' @noRd
#' @keywords internal
.person_fit_plot_rows <- function(x, type, persons, n) {
  model <- attr(x, "lavdiag_person_fit_model", exact = TRUE)
  if (!is.data.frame(x) || is.null(model) || is.null(attr(x, "lavdiag_person_fit_meta", exact = TRUE)) ||
      !all(c(".rid", ".gid", ".group", "d2", "p_value", "p_adjusted") %in% names(x))) {
    rlang::abort(paste0(
      "`x` must be the table that person_fit() returns, or rows of it chosen with `[` or ",
      "dplyr::filter(). Other operations can remove its attributes, which hold the answers."
    ))
  }
  if (!nrow(x)) rlang::abort("There is nothing to plot: `x` has no rows.")
  if (anyDuplicated(x$.rid) || !all(x$.rid %in% unlist(model$rid))) {
    rlang::abort("The rows of `x` must be different rows of one result of person_fit().")
  }
  # Here it does not help to choose persons
  if (type == "scatter" && all(is.na(x$p_value))) {
    rlang::abort("There is nothing to plot: nobody in `x` has a p-value.")
  }
  if (!is.null(persons)) {
    if (!is.null(n)) rlang::abort("Use either `persons` or `n`, not both.")
    if (!is.numeric(persons) || !length(persons) || anyNA(persons) || anyDuplicated(persons)) {
      rlang::abort("`persons` must be NULL or different numbers of persons, values of the column `.rid`.")
    }
    if (!all(persons %in% x$.rid)) {
      rlang::abort(paste0("`persons` not found in the column `.rid` of `x`: ",
                          paste(setdiff(persons, x$.rid), collapse = ", "), "."))
    }
    return(x[match(persons, x$.rid), ])
  }
  least <- if (type == "scatter") 0 else 1
  if (is.null(n)) n <- c(detail = 4, overview = 20, scatter = 10)[[type]]
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < least || n != round(n)) {
    rlang::abort(paste0("`n` must be NULL or a single whole number of at least ", least, "."))
  }
  x <- x[!is.na(x$p_value), ]
  if (!nrow(x)) {
    rlang::abort("Nobody in `x` has a p-value. Choose the persons to show with `persons`.")
  }
  # The smallest p-value from simulated persons is often that of several persons
  x <- x[order(x$p_value, -x$d2), ]
  x[seq_len(min(n, nrow(x))), ]
}

#' Items to show, in this order
#' @param items Argument of person_fit_plot().
#' @param all Names of the items of the model.
#' @return Character vector.
#' @noRd
#' @keywords internal
.person_fit_plot_items <- function(items, all) {
  if (is.null(items)) return(all)
  if (!is.character(items) || !length(items) || anyDuplicated(items)) {
    rlang::abort("`items` must be NULL or a character vector with different names of items.")
  }
  if (!all(items %in% all)) {
    rlang::abort(paste0("`items` not found in the model: ", paste(setdiff(items, all), collapse = ", "), "."))
  }
  items
}

#' Numbers that stand for the categories of every ordinal item
#'
#' The labels, if they are increasing numbers with at most two characters, for example 0 to 3, otherwise
#' 1, 2, ...: the answer and the expected answer need the same scale, and long numbers have no room.
#' @param levels Labels of the categories, a named list with one element per ordinal item.
#' @param n Named numbers of categories.
#' @return List like `n`.
#' @noRd
#' @keywords internal
.person_fit_plot_values <- function(levels, n) {
  Map(function(item, n) {
    label <- levels[[item]]
    value <- suppressWarnings(as.numeric(label))
    if (length(label) == n && !anyNA(value) && all(diff(value) > 0) && all(nchar(label) <= 2L)) value else {
      as.numeric(seq_len(n))
    }
  }, names(n), n)
}

#' Answers and expected answers, one row per person and item
#'
#' @param rows Result of `.person_fit_plot_rows()`.
#' @param items Names of the items.
#' @param model Attribute `lavdiag_person_fit_model`.
#' @param type,level,range Arguments of person_fit_plot().
#' @return Tibble, the items of a person one after another: `.rid`, `.gid`, `.group`, `item`, `ordinal`,
#'   `category` (number of the category, `NA` for continuous items), `answer`, `expected` and `sd`
#'   (ordinal items: in the numbers of `.person_fit_plot_values()`), `item_mean` and `item_sd` (moments
#'   of the item in the group; continuous items) and the list `dist` (`.person_fit_expected()`). For
#'   `type = "detail"` also `lower`, `upper` (range of the expected answers), `from`, `to` (the same as
#'   numbers of categories) and `outside`.
#' @noRd
#' @keywords internal
.person_fit_plot_cells <- function(rows, items, model, type, level, range = "narrowest") {
  n_items <- length(items)
  tau     <- model$par[[1L]]$tau
  values  <- .person_fit_plot_values(model$levels, lengths(tau)[model$par[[1L]]$ord] + 1L)
  parts <- lapply(unique(rows$.gid), function(g) {
    par <- model$par[[g]]
    who <- which(rows$.gid == g)
    y   <- model$data[[g]]
    j   <- match(items, colnames(y))
    y   <- y[match(rows$.rid[who], model$rid[[g]]), , drop = FALSE]
    dist <- .person_fit_expected(y, par, j, R = .person_fit_expected_n[[type]])
    item <- rep(seq_len(n_items), each = length(who))
    ord  <- par$ord[j][item]
    own  <- as.numeric(y[, j])
    number  <- lapply(items[item], function(j) values[[j]])
    moments <- vapply(seq_along(dist), function(i) .person_fit_moments(dist[[i]], number[[i]]), numeric(2))
    in_numbers <- function(k) {
      k[ord] <- as.numeric(unlist(Map(function(k, number) number[k], k[ord], number[ord])))
      k
    }
    out <- tibble::tibble(
      person = rep(who, n_items), item = item, ordinal = ord,
      category = ifelse(ord, own, NA),
      answer   = in_numbers(own),
      expected = moments[1L, ], sd = moments[2L, ],
      item_mean = (par$nu + drop(par$L %*% par$alpha))[j][item],
      item_sd   = sqrt(rowSums((par$L %*% par$Phi) * par$L) + diag(par$Theta))[j][item],
      dist = dist
    )
    if (type == "overview") return(out)
    limits <- vapply(dist, .person_fit_range, numeric(2), level = level, rule = range)
    out$outside <- !is.na(own) & (own < limits[1L, ] | own > limits[2L, ])
    out$from    <- limits[1L, ]
    out$to      <- limits[2L, ]
    out$lower   <- in_numbers(limits[1L, ])
    out$upper   <- in_numbers(limits[2L, ])
    out
  })
  out <- do.call(rbind, parts)
  out <- out[order(out$person, out$item), ]
  tibble::tibble(rows[out$person, c(".rid", ".gid", ".group")], item = items[out$item],
                 out[setdiff(names(out), c("person", "item"))])
}

#' Text for a person: number, group and p-values
#' @param x Rows of the result of person_fit().
#' @param p_adjust Method of the correction, see person_fit().
#' @param sep,sep_p Separators between the person and the p-values, and between the two p-values.
#' @return Character vector.
#' @noRd
#' @keywords internal
.person_fit_plot_label <- function(x, p_adjust, sep, sep_p = ", ") {
  p <- paste0("p ", .fnum(x$p_value, pvalue = TRUE))
  if (p_adjust != "none") p <- paste0(p, sep_p, "corrected ", .tooltip_p(x$p_adjusted))
  paste0(x$.rid, ifelse(is.na(x$.group), "", paste0(", ", x$.group)), sep,
         ifelse(is.na(x$p_value), "not tested", p))
}

#' Axis with turned labels, if they have no room side by side
#' @param labels Character vector.
#' @param columns Number of panels side by side.
#' @return Argument `guide` of a scale.
#' @noRd
#' @keywords internal
.person_fit_plot_guide <- function(labels, columns = 1) {
  # About 80 characters of an axis fit into a figure of 7 to 8 inches
  crowded <- length(labels) * (max(nchar(labels)) + 1) > 80 / columns
  if (crowded) ggplot2::guide_axis(angle = 90) else ggplot2::waiver()
}

#' Parts of the theme that the colors need: a white background without grid lines
#' @noRd
#' @keywords internal
.person_fit_plot_theme <- function() {
  ggplot2::theme(panel.background = ggplot2::element_rect(fill = "white", colour = NA),
                 panel.grid = ggplot2::element_blank())
}

# type = "detail" -----------------------------------------------------------------------

#' Plot with one panel per person, or two if there are ordinal and continuous items
#'
#' @param cells Result of `.person_fit_plot_cells()`.
#' @param rows Result of `.person_fit_plot_rows()`.
#' @param p_adjust Method of the correction, see person_fit().
#' @param probability Argument of person_fit_plot().
#' @param levels Labels of the categories, a named list with one element per ordinal item.
#' @return A ggplot object without caption.
#' @noRd
#' @keywords internal
.person_fit_plot_detail <- function(cells, rows, p_adjust, probability, levels) {
  both   <- length(unique(cells$ordinal)) == 2L
  n_col  <- .person_fit_plot_columns(nrow(rows), both)
  labels <- paste("Person", .person_fit_plot_label(rows, p_adjust, "\n", if (n_col > 2) "\n" else ", "))
  # Rows from top to bottom; the items of a panel are next to each other
  items <- unique(cells$item[order(!cells$ordinal)])
  kinds <- c("Ordinal items", "Continuous items")
  cells$row   <- length(items) + 1 - match(cells$item, items)
  cells$panel <- factor(labels[match(cells$.rid, unique(cells$.rid))], levels = labels)
  cells$kind  <- factor(kinds[2L - cells$ordinal], levels = kinds)
  cells$x     <- ifelse(cells$ordinal, cells$category, (cells$answer - cells$item_mean) / cells$item_sd)
  # The point must not hide the bar of the answer, so it is below the line on which the bars stand
  bars        <- probability == "height"
  cells$point <- cells$row - 0.21 * (bars & cells$ordinal)
  ordinal     <- cells[cells$ordinal, ]
  continuous  <- cells[!cells$ordinal, ]
  categories  <- .person_fit_plot_categories(ordinal, levels)

  # One x scale for both kinds of panels: the numbers of the categories begin at 1, and the axis of the
  # curves always contains 0
  breaks <- function(limits) if (limits[1L] > 0) seq_len(floor(limits[2L])) else pretty(limits, 5)
  text   <- function(at) {
    if (any(at == 0, na.rm = TRUE)) ifelse(is.na(at), NA, format(at, trim = TRUE)) else categories[at]
  }
  # Free y scales, too: the highest curve can reach the row above it, whose item is in the other panel. The limits
  # include the expansion
  rows_shown <- function(limits) seq(ceiling(limits[1L]), floor(limits[2L] - 0.25))
  shown <- !is.na(cells$x)
  hidden <- c("ordinal", "category", "item_mean", "item_sd", "dist", "from", "to")
  ggplot2::ggplot(cells[setdiff(names(cells), hidden)]) +
    list(
      if (nrow(ordinal)) if (bars) .person_fit_plot_bars(ordinal) else .person_fit_plot_tiles(ordinal),
      if (nrow(continuous)) {
        if (probability == "color") {
          .person_fit_plot_strips(continuous, ordinal)
        } else {
          .person_fit_plot_curves(continuous)
        }
      },
      # Shape 21 has a filling, which hides the color behind an open point
      ggplot2::geom_point(ggplot2::aes(x = .data$x, y = .data$point, shape = .data$outside),
                          data = function(d) d[shown, ], size = if (bars && nrow(ordinal)) 2 else 2.6,
                          stroke = 0.9, fill = "white")
    ) +
    ggplot2::scale_shape_manual(values = c(`TRUE` = 19, `FALSE` = 21), guide = "none") +
    ggplot2::scale_x_continuous(breaks = breaks, labels = text, expand = ggplot2::expansion(add = 0.1),
                                guide = .person_fit_plot_guide(categories %||% "", n_col)) +
    ggplot2::scale_y_continuous(breaks = rows_shown, labels = function(at) rev(items)[at],
                                expand = ggplot2::expansion(add = 0.25)) +
    (if (both) {
      # The same label above both panels of a person
      ggplot2::facet_wrap(ggplot2::vars(.data$panel, .data$kind), scales = "free", ncol = n_col,
                          labeller = function(labels) list(as.character(labels[[1L]])))
    } else {
      ggplot2::facet_wrap(ggplot2::vars(.data$panel), ncol = n_col)
    }) +
    ggplot2::labs(x = paste0("Answer (", paste(c(
      if (nrow(ordinal)) "category", if (nrow(continuous)) "SDs from the mean of the item"
    ), collapse = ", or "), ")"), y = NULL) +
    .person_fit_plot_theme()
}

#' Number of panels side by side
#' @param n Number of persons.
#' @param both Are there ordinal and continuous items, so that a person has two panels?
#' @return Single number.
#' @noRd
#' @keywords internal
.person_fit_plot_columns <- function(n, both) {
  if (both) 2 * ceiling(sqrt(n / 2)) else ggplot2::wrap_dims(n)[2L]
}

#' Labels of the categories on the x axis
#' @param cells Rows with ordinal items.
#' @param levels See `.person_fit_plot_detail()`.
#' @return The labels, if all items have the same ones, otherwise the numbers of the categories; `NULL`
#'   without ordinal items.
#' @noRd
#' @keywords internal
.person_fit_plot_categories <- function(cells, levels) {
  if (!nrow(cells)) return(NULL)
  labels <- unique(unname(levels[unique(cells$item)]))
  n      <- max(vapply(cells$dist, function(d) length(d$p), 0L))
  if (length(labels) == 1L && length(labels[[1L]]) == n) labels[[1L]] else as.character(seq_len(n))
}

#' Probabilities of the categories, one row per person, item and category
#' @param cells Rows of the data of `.person_fit_plot_detail()` with ordinal items.
#' @return Tibble with `panel`, `kind`, `row`, `item`, `category`, `probability` and `inside`.
#' @noRd
#' @keywords internal
.person_fit_plot_probabilities <- function(cells) {
  n   <- vapply(cells$dist, function(d) length(d$p), 0L)
  one <- rep(seq_along(n), n)
  out <- tibble::tibble(cells[one, c("panel", "kind", "row", "item")], category = sequence(n),
                        probability = unlist(lapply(cells$dist, `[[`, "p")))
  out$inside <- out$category >= cells$from[one] & out$category <= cells$to[one]
  out
}

#' Lines on which the bars and curves stand
#' @noRd
#' @keywords internal
.person_fit_plot_lines <- function(cells) {
  ggplot2::geom_hline(ggplot2::aes(yintercept = .data$row), data = cells, colour = "grey88", linewidth = 0.3)
}

#' Layers of the ordinal items: one bar per category, its height is the probability
#' @inheritParams .person_fit_plot_probabilities
#' @return List of layers.
#' @noRd
#' @keywords internal
.person_fit_plot_bars <- function(cells) {
  d     <- .person_fit_plot_probabilities(cells)
  d$top <- d$row + 0.6 * d$probability / max(d$probability)   # the rest of the row is for the points above
  bar <- function(d, fill) {
    ggplot2::geom_rect(ggplot2::aes(xmin = .data$category - 0.44, xmax = .data$category + 0.44,
                                    ymin = .data$row, ymax = .data$top), data = d, fill = fill)
  }
  list(.person_fit_plot_lines(cells),
       bar(d[!d$inside, ], .person_fit_colours$curve[["outside"]]),
       bar(d[d$inside, ], .person_fit_colours$curve[["inside"]]))
}

#' Layers of the ordinal items: one tile per category, colored by its probability
#' @inheritParams .person_fit_plot_probabilities
#' @return List of layers and scales.
#' @noRd
#' @keywords internal
.person_fit_plot_tiles <- function(cells) {
  tiles <- .person_fit_plot_probabilities(cells)
  list(
    ggplot2::geom_tile(ggplot2::aes(x = .data$category, y = .data$row, fill = .data$probability),
                       data = tiles, width = 0.96, height = 0.88),
    ggplot2::scale_fill_gradientn(colours = .person_fit_colours$ramp, limits = c(0, NA),
                                  labels = function(x) paste0(100 * x, "%"),
                                  name = "Probability\nof the answer")
  )
}

#' Density of an answer to a continuous item
#' @param cell One row of the data of `.person_fit_plot_detail()`.
#' @param x Answers in SDs from the mean of the item.
#' @return Density with respect to `x`.
#' @noRd
#' @keywords internal
.person_fit_plot_density <- function(cell, x) {
  d <- cell$dist[[1L]]
  cell$item_sd * vapply(cell$item_mean + cell$item_sd * x, function(a) sum(d$w * stats::dnorm(a, d$m, d$s)), 0)
}

#' Range of the x axis of the continuous items, the same for all persons
#'
#' The panels have free x axes if there are ordinal items, too.
#' @param cells Rows of the data of `.person_fit_plot_detail()` with continuous items.
#' @return `list(range, layer)`: the range of the answers and of the densities, and an invisible layer.
#' @noRd
#' @keywords internal
.person_fit_plot_ends <- function(cells) {
  middle <- (cells$expected - cells$item_mean) / cells$item_sd
  width  <- 3.3 * cells$sd / cells$item_sd
  range  <- range(-3, 3, middle - width, middle + width, cells$x, na.rm = TRUE)
  persons <- levels(cells$panel)
  ends <- tibble::tibble(panel = factor(rep(persons, each = 2L), levels = persons), kind = cells$kind[1L],
                         row = cells$row[1L], x = rep(range, length(persons)))
  list(range = range, layer = ggplot2::geom_blank(ggplot2::aes(x = .data$x, y = .data$row), data = ends))
}

#' Layers of the continuous items: a strip per item, colored by the density
#'
#' The color is the density relative to its largest value in the row. A plot has one scale for the
#' filling only, so with ordinal items the strips use the colors of their probabilities.
#' @param cells Rows of the data of `.person_fit_plot_detail()` with continuous items.
#' @param ordinal The rows with ordinal items.
#' @return List of layers and scales.
#' @noRd
#' @keywords internal
.person_fit_plot_strips <- function(cells, ordinal) {
  ends <- .person_fit_plot_ends(cells)
  x    <- seq(ends$range[1L], ends$range[2L], length.out = 201L)
  most <- if (nrow(ordinal)) max(unlist(lapply(ordinal$dist, `[[`, "p"))) else 1
  strips <- do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
    density <- .person_fit_plot_density(cells[i, ], x)
    tibble::tibble(cells[i, c("panel", "kind", "row", "item")], x = x, density = density,
                   fill = most * density / max(density))
  }))
  list(
    ends$layer,
    # A little wider than their distance, so that no gaps are seen
    ggplot2::geom_tile(ggplot2::aes(x = .data$x, y = .data$row, fill = .data$fill), data = strips,
                       width = 1.1 * (x[2L] - x[1L]), height = 0.88),
    if (!nrow(ordinal)) {
      ggplot2::scale_fill_gradientn(colours = .person_fit_colours$ramp, limits = c(0, 1), breaks = c(0, 1),
                                    labels = c("low", "high"), name = "Probability\nof the answer")
    }
  )
}

#' Layers of the continuous items: the density as a curve on the line of the item
#' @inheritParams .person_fit_plot_ends
#' @return List of layers.
#' @noRd
#' @keywords internal
.person_fit_plot_curves <- function(cells) {
  curves <- do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
    cell <- cells[i, ]
    at   <- sort(c(cell$expected + cell$sd * seq(-3.3, 3.3, by = 0.05), cell$lower, cell$upper))
    x    <- (at - cell$item_mean) / cell$item_sd
    tibble::tibble(cell[c("panel", "kind", "row", "item")], x = x, density = .person_fit_plot_density(cell, x),
                   inside = at >= cell$lower & at <= cell$upper)
  }))
  # The highest curve almost reaches the next line
  curves$top <- curves$row + 0.95 * curves$density / max(curves$density)
  area <- function(d, fill) {
    ggplot2::geom_ribbon(ggplot2::aes(x = .data$x, ymin = .data$row, ymax = .data$top, group = .data$row),
                         data = d, fill = fill)
  }
  list(
    .person_fit_plot_ends(cells)$layer,
    .person_fit_plot_lines(cells),
    area(curves, .person_fit_colours$curve[["outside"]]),
    area(curves[curves$inside, ], .person_fit_colours$curve[["inside"]])
  )
}

# type = "overview" ---------------------------------------------------------------------

#' Plot with one row per person and one column per item
#' @param cells Result of `.person_fit_plot_cells()`.
#' @param labels Labels of the persons, in their order.
#' @param observed,expected,bold Arguments `show_observed`, `show_expected` and `bold_observed` of
#'   person_fit_plot().
#' @return A ggplot object without caption.
#' @noRd
#' @keywords internal
.person_fit_plot_overview <- function(cells, labels, observed, expected, bold) {
  items <- unique(cells$item)
  data  <- cells[c(".rid", ".gid", ".group", "item", "answer", "expected", "sd")]
  data$deviation <- (cells$answer - cells$expected) / cells$sd
  data$column    <- factor(cells$item, levels = items)
  data$row       <- factor(labels[match(cells$.rid, unique(cells$.rid))], levels = rev(labels))
  data[c("answer_text", "expected_text")] <- .person_fit_plot_numbers(cells)

  fill <- ggplot2::scale_fill_gradientn(
    colours = .person_fit_colours$deviation, limits = c(-3, 3), breaks = -3:3,
    labels = c("-3 or less", -2:2, "3 or more"), oob = function(x, ...) pmin(pmax(x, -3), 3),
    na.value = "white", name = "Answer minus\nexpected answer\n(SDs)"
  )
  data$text_colour <- .person_fit_plot_text_colour(fill$map(data$deviation))
  size <- if (any(!cells$ordinal)) 3.6 else 3.9
  text <- function(what, size, x, y, face) {
    d <- data[!is.na(data[[what]]), ]
    if (!nrow(d)) return(NULL)
    ggplot2::geom_text(ggplot2::aes(label = .data[[what]], colour = .data$text_colour), data = d,
                       size = size, fontface = face, nudge_x = x, nudge_y = y)
  }
  # The expected answer in a corner, not close to the answer: 3 with the index 3.2 would read as 33.2
  both <- observed && expected
  ggplot2::ggplot(data, ggplot2::aes(x = .data$column, y = .data$row)) +
    ggplot2::geom_tile(ggplot2::aes(fill = .data$deviation), width = 0.96, height = 0.92) +
    list(
      if (observed) text("answer_text", size, -0.13 * both, 0.1 * both, if (bold) "bold" else "plain"),
      if (expected) text("expected_text", .person_fit_plot_small * size, 0.22 * both, -0.2 * both, "plain")
    ) +
    fill +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_x_discrete(guide = .person_fit_plot_guide(items)) +
    ggplot2::labs(x = NULL, y = "Person") +
    .person_fit_plot_theme()
}

#' Numbers in the tiles
#'
#' Ordinal items: the answer as a whole number and the expected answer with one decimal. Continuous
#' items: three significant digits of the largest number of the item, the same decimals for all.
#' @param cells Result of `.person_fit_plot_cells()`.
#' @return `list(answer, expected)`: two character vectors, `NA` for a missing answer.
#' @noRd
#' @keywords internal
.person_fit_plot_numbers <- function(cells) {
  digits <- .person_fit_plot_digits(cells)
  list(answer   = .person_fit_plot_number(cells$answer, ifelse(cells$ordinal, 0, digits)),
       expected = .person_fit_plot_number(cells$expected, ifelse(cells$ordinal, 1, digits)))
}

#' Decimals that give the largest number of a continuous item three significant digits
#' @inheritParams .person_fit_plot_numbers
#' @return Numeric vector, one element per row of `cells`.
#' @noRd
#' @keywords internal
.person_fit_plot_digits <- function(cells) {
  largest <- stats::ave(pmax(abs(cells$answer), abs(cells$expected), na.rm = TRUE), cells$item, FUN = max)
  pmin(pmax(2 - floor(log10(largest)), 0), 6)
}

#' Format numbers, each with its own number of decimals
#' @param x,digits Numeric vectors.
#' @return Character vector; `NA` stays.
#' @noRd
#' @keywords internal
.person_fit_plot_number <- function(x, digits) {
  ifelse(is.na(x), NA, sprintf("%.*f", as.integer(digits), round(x, digits) + 0))         # + 0: no "-0"
}

#' Dark or light text, whichever has the higher contrast with the color behind it
#'
#' Contrast (L1 + .05) / (L2 + .05) and relative luminance L of the Web Content Accessibility Guidelines
#' (WCAG) 2.1.
#' @param fill Colors as `"#rrggbb"`, or `"white"`.
#' @return Colors of the same length.
#' @noRd
#' @keywords internal
.person_fit_plot_text_colour <- function(fill) {
  luminance <- function(hex) {
    hex <- sub("^white$", "#ffffff", hex)
    rgb <- vapply(c(2L, 4L, 6L), function(i) strtoi(substr(hex, i, i + 1L), 16L) / 255, numeric(length(hex)))
    rgb <- matrix(ifelse(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055)^2.4), ncol = 3L)
    drop(rgb %*% c(0.2126, 0.7152, 0.0722))
  }
  text  <- .person_fit_colours$text
  back  <- luminance(fill)
  light <- (luminance(text[["light"]]) + 0.05) / (back + 0.05)
  dark  <- (back + 0.05) / (luminance(text[["dark"]]) + 0.05)
  unname(ifelse(light > dark, text[["light"]], text[["dark"]]))
}

# Captions ------------------------------------------------------------------------------

#' Caption of person_fit_plot()
#' @param cells Result of `.person_fit_plot_cells()`.
#' @param type,level,range,probability Arguments of person_fit_plot().
#' @param p_adjust Method of the correction, see person_fit().
#' @param observed,expected,bold See `.person_fit_plot_overview()`.
#' @param who Sentence about the persons shown in the overview.
#' @return Single string.
#' @noRd
#' @keywords internal
.person_fit_plot_caption <- function(cells, type, level, range, probability, p_adjust, observed, expected,
                                     bold, who) {
  gone    <- anyNA(cells$answer)
  correct <- if (p_adjust != "none") {
    paste0("corrected = after the ", .p_adjust_name(p_adjust), " correction.")
  }
  lines <- if (type == "detail") {
    c(
      paste0("Point: answer, filled if it is outside the ",
             if (range == "central" && any(cells$ordinal)) "central ", "range of ", format(100 * level),
             "% of the answers that the model expects."),
      if (gone) "Item without a point: no answer.",
      if (any(cells$ordinal)) {
        if (probability == "height") {
          most <- max(unlist(lapply(cells$dist, `[[`, "p")))
          paste0("Bars: probability, given the other answers of the person (highest bar: ", round(100 * most),
                 "%); darker inside the range.")
        } else {
          "Color: probability of every answer under the model, given the other answers of the person."
        }
      },
      if (!all(cells$ordinal)) {
        if (probability == "color") {
          paste0(if (any(cells$ordinal)) "Strips" else "Color",
                 ": the darker, the more probable the answer, given the other answers of the person.")
        } else {
          "Curve: density of the answers, given the other answers of the person; darker inside the range."
        }
      },
      "The test judges all answers of a person together: a person can be flagged although no point is filled."
    )
  } else {
    other <- "from the other answers of the person"
    c(
      if (observed && expected) {
        paste0(if (bold) "Bold" else "Large", " number: answer, small number: answer expected ", other, ".")
      } else if (observed) {
        paste0(if (bold) "Bold number" else "Number", ": answer.")
      } else if (expected) {
        paste0("Number: answer expected ", other, ".")
      },
      # Short: ggplot2 cuts off lines that are longer than a figure of 7 inches has room for
      paste0("Blue: answer higher than expected", if (!expected) paste0(" ", other), ", red: lower."),
      if (gone) "White: no answer.",
      who
    )
  }
  paste(c(lines, correct), collapse = "\n")
}

#' Sentence about the persons in the overview
#' @param x,persons Arguments of person_fit_plot().
#' @param n Number of persons shown.
#' @param total Number of persons in the result of person_fit() before rows were chosen.
#' @return Single string.
#' @noRd
#' @keywords internal
.person_fit_plot_who <- function(x, persons, n, total) {
  if (!is.null(persons)) return(paste0(n, " of ", total, " persons."))
  tested <- sum(!is.na(x$p_value))
  among  <- paste(if (nrow(x) < total) "selected", if (tested < nrow(x)) "tested", "persons")
  among  <- gsub("  ", " ", trimws(among))
  if (n == tested) return(paste0("All ", n, " ", among, "."))
  paste0("The ", n, " persons with the smallest p-values of ", tested,
         if (among == "persons") "" else paste0(" ", among), ".")
}
