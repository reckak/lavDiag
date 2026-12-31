# Helpers of constraint_plot() -------------------------------------------------------------

# Kinds of parameters by operator, in the order of the panels, with colours that differ also for
# colour-blind readers (Okabe & Ito, without their yellow and with a dark red). The first ones, which
# are the most frequent, differ most. Groups take the same colours in this order.
.ct_kinds <- c("=~" = "Loadings", "~1" = "Intercepts", "|" = "Thresholds",
               "~~" = "(Co)variances", "~" = "Regressions", "mean" = "Latent means",
               "~*~" = "Response scales", "<~" = "Weights", "several" = "Several kinds")
.ct_colours <- c("#0072B2", "#D55E00", "#009E73", "#E69F00", "#882255", "#56B4E9", "#CC79A7",
                 "grey55", "black")

#' Kind of the parameters of each set
#' @param members List of data frames with the columns `lhs` and `op`.
#' @param lv Names of the latent variables: `~1` is then a mean and no intercept.
#' @return Factor with the levels `.ct_kinds`.
#' @keywords internal
#' @noRd
.ct_kind <- function(members, lv) {
  kind <- vapply(members, function(m) {
    op <- unique(ifelse(m$op == "~1" & m$lhs %in% lv, "mean", m$op))
    if (length(op) == 1L) op else "several"
  }, character(1))
  factor(.ct_kinds[kind], levels = .ct_kinds)
}

# Labels -----------------------------------------------------------------------------------

#' The first names of a longer list
#' @keywords internal
#' @noRd
.ct_first <- function(x, collapse = ", ", n = 3L) {
  x <- unique(x)
  more <- length(x) - n
  paste(c(utils::head(x, n), if (more > 0L) paste(more, "more")), collapse = collapse)
}

#' Names of parameters
#' @param x Data frame with the columns `lhs`, `op` and `rhs`.
#' @param short Result of `.plot_short_names()`.
#' @param sep `" "` as in the other plots, or `""` as in the names that [constraint_tests()] gives
#'   to releases.
#' @return Character vector.
#' @keywords internal
#' @noRd
.ct_par_names <- function(x, short, sep = " ") {
  x <- .ct_shorten(x, short)
  trimws(paste(x$lhs, x$op, x$rhs, sep = sep))
}

.ct_shorten <- function(x, short) {
  x$lhs <- .use_short_names(x$lhs, short)
  # The right side of `|` is a threshold, not a variable
  x$rhs <- ifelse(x$op == "|", x$rhs, .use_short_names(x$rhs, short))
  x
}

#' Name of a set of equal parameters, for example "visual =~ x2, x3"
#'
#' Names on one side are only joined if every combination of the two sides belongs to the set.
#' @param x Data frame with the members, see `.ct_tests()`.
#' @inheritParams .ct_par_names
#' @param n Number of names to show.
#' @return Single string.
#' @keywords internal
#' @noRd
.ct_set_name <- function(x, short, sep = " ", n = 3L) {
  x   <- unique(x[c("lhs", "op", "rhs")])
  all <- nrow(x) == length(unique(x$lhs)) * length(unique(x$rhs)) && length(unique(x$op)) == 1L
  if (!all) return(.ct_first(.ct_par_names(x, short, sep), n = n))
  x <- .ct_shorten(x, short)
  trimws(paste(.ct_first(x$lhs, n = n), x$op[1L], .ct_first(x$rhs, n = n), sep = sep))
}

#' Name that [constraint_tests()] gives to a release, for example "x3~1.Pasteur + x7~1.Pasteur"
#' @param x Data frame `asked`, see `.ct_tests()`.
#' @inheritParams .ct_set_name
#' @keywords internal
#' @noRd
.ct_release_name <- function(x, short, n = 4L) {
  .ct_first(paste0(.ct_par_names(x, short, ""), ifelse(is.na(x$group), "", paste0(".", x$group))),
            " + ", n)
}

#' Labels of the rows of the table
#' @param tests List from `.ct_tests()`.
#' @inheritParams .ct_set_name
#' @return Character vector. Sets with the same parameters in different groups also have the groups.
#' @keywords internal
#' @noRd
.ct_row_labels <- function(tests, short, n = 3L) {
  if (!is.null(tests$asked)) {
    return(ifelse(tests$named, tests$table$release,
                  vapply(tests$asked, .ct_release_name, character(1), short, n + 1)))
  }
  out  <- vapply(tests$members, .ct_set_name, character(1), short, n = n)
  same <- out %in% out[duplicated(out)]
  if (any(same)) out[same] <- paste0(out[same], " (", tests$table$groups[same], ")")
  out
}

#' Break long labels at spaces; line breaks stay
#' @keywords internal
#' @noRd
.ct_wrap <- function(x, width) {
  vapply(strsplit(x, "\n", fixed = TRUE), function(lines) {
    paste(unlist(lapply(lines, strwrap, width = width)), collapse = "\n")
  }, character(1))
}

# Data ---------------------------------------------------------------------------------------

#' The test that the plot shows, and the order of the rows
#'
#' The value of the chi-square distribution with 1 df that has the same p-value is found from the
#' logarithm of the p-value, so that very small p-values do not become zero. The degrees of freedom are
#' those of the test. For the difference test they can differ from the column `df` of the table: lavaan
#' estimates them for the estimator PML.
#' @param tests List from `.ct_tests()`.
#' @param refit Show the difference test instead of the score test?
#' @param alpha Argument of [constraint_plot()].
#' @return A list: the vectors `x2`, `df`, `p_value`, `p_adjusted`, `significant` and `one_df` (statistic
#'   converted to 1 df) with one value per row of the table; `converted`, do the tests of
#'   the whole table have different degrees of freedom; `critical`, the critical value of one test;
#'   `scaled`; and `order`, the rows with a test by increasing p-value, or all rows without any test.
#' @keywords internal
#' @noRd
.ct_plot_test <- function(tests, refit, alpha) {
  tab <- tests$table
  out <- if (refit) {
    list(x2 = tab$x2_refit, df = tests$df_refit, p_value = tab$p_refit,
         p_adjusted = tab$p_refit_adjusted, scaled = tests$scaled[["refit"]])
  } else {
    list(x2 = tab$x2, df = as.numeric(tab$df), p_value = tab$p_value,
         p_adjusted = tab$p_adjusted, scaled = tests$scaled[["score"]])
  }
  out$significant <- rep_len(.plot_significant(out$p_adjusted, alpha), nrow(tab))
  tested <- which(!is.na(out$p_value))

  log_p <- stats::pchisq(out$x2, out$df, lower.tail = FALSE, log.p = TRUE)
  other <- tested[out$df[tested] != 1]
  out$one_df <- out$x2
  out$one_df[other] <- stats::qchisq(log_p[other], 1, lower.tail = FALSE, log.p = TRUE)

  df <- range(out$df[tested], 1)   # 1 only if there is no test
  if (length(tested) > 0L) df <- range(out$df[tested])
  out$converted <- df[2L] - df[1L] > 1e-8
  out$critical  <- stats::qchisq(1 - alpha, if (out$converted) 1 else df[1L])
  out$order <- if (length(tested) > 0L) tested[order(-out$one_df[tested])] else seq_len(nrow(tab))
  out
}

#' Points of constraint_plot(y = "x2")
#' @param tests List from `.ct_tests()`.
#' @param test List from `.ct_plot_test()`.
#' @param n_max Argument of [constraint_plot()].
#' @param short Result of `.plot_short_names()`.
#' @param lv Names of the latent variables.
#' @return Data frame for `.plot_ranked()` with the additional columns `row` (of the table) and `kind`.
#' @keywords internal
#' @noRd
.ct_plot_x2 <- function(tests, test, n_max, short, lv) {
  row <- utils::head(test$order, n_max)
  tibble::tibble(
    row = row, rank = seq_along(row), position = factor(rank), group = factor("1"),
    label = .ct_wrap(.ct_row_labels(tests, short)[row], 30),
    height = (if (test$converted) test$one_df else test$x2)[row],
    significant = test$significant[row],
    kind = .ct_kind(lapply(tests$members[row], function(m) m[m$released, ]), lv)
  )
}

#' Points of constraint_plot(y = "epv")
#'
#' A release can touch several sets, each with its own common estimate, so there is one position per
#' release and set.
#' @inheritParams .ct_plot_x2
#' @param refit Show the estimates of the refitted models instead of the expected values?
#' @param groups Labels of the groups of the model, `NULL` for a single group.
#' @return Data frame with one row per member of a set: `row`, `position`, `label`, `kind`,
#'   `significant`, `member` (number within the set), `par` (full name), `group` (factor), `value`,
#'   `common`, `height` (their difference), `expected` (from the score test), `stays_equal` and `text`, which tells different parameters of
#'   a set apart and is `NA` in other sets.
#' @keywords internal
#' @noRd
.ct_plot_epv <- function(tests, test, n_max, refit, short, lv, groups) {
  tab    <- tests$table
  values <- if (refit) tab$est_refit else tab$epv
  usable <- !vapply(values, anyNA, NA)
  rows   <- utils::head(test$order[usable[test$order]], n_max)
  name   <- .ct_row_labels(tests, short)
  free   <- !is.null(tests$asked)

  points <- lapply(rows, function(i) {
    m <- tests$members[[i]]
    m$row    <- i
    m$value  <- unname(values[[i]])
    m$expected <- unname(tab$epv[[i]])
    m$common <- unname(if (is.list(tab$est)) tab$est[[i]] else rep(tab$est[i], nrow(m)))
    sets <- lapply(split(m, m$set), function(s) {
      par     <- .ct_par_names(s, NULL)
      several <- length(unique(par)) > 1L
      x       <- .ct_shorten(s, short)
      s$member <- seq_len(nrow(s))
      s$par    <- par
      s$text   <- if (!several) NA_character_ else if (length(unique(paste(s$lhs, s$op))) == 1L) {
        x$rhs
      } else if (length(unique(paste(s$op, s$rhs))) == 1L) x$lhs else .ct_par_names(s, short)
      # The parameter first, because the values belong to it
      s$label  <- if (free && (tests$named[i] || m$set[nrow(m)] > 1L)) {
        paste0(.ct_set_name(s[s$released, ], short, ""), "\n(", name[i], ")")
      } else name[i]
      s$kind   <- .ct_kind(list(s), lv)
      s
    })
    do.call(rbind, sets)
  })
  if (length(points) == 0L) return(tibble::tibble())
  out <- tibble::as_tibble(do.call(rbind, points))
  position <- paste(out$row, out$set)
  out$position <- factor(position, unique(position))
  out$label    <- .ct_wrap(out$label, 30)
  out$group    <- if (!is.null(groups)) factor(out$group, groups)
  out$height   <- out$value - out$common
  out$significant <- test$significant[out$row]
  out
}

# Drawing ------------------------------------------------------------------------------------

#' Name of the statistic
#' @param test List from `.ct_plot_test()`.
#' @param refit Is it the difference test?
#' @keywords internal
#' @noRd
.ct_statistic <- function(test, refit) {
  name <- if (refit) "chi-square difference" else "score statistic"
  if (isTRUE(test$scaled)) paste("scaled", name) else name
}

.ct_capital <- function(x) paste0(toupper(substr(x, 1L, 1L)), substring(x, 2L))

#' Draw the data of `.ct_plot_x2()`
#' @param df Tibble from `.ct_plot_x2()`.
#' @param test List from `.ct_plot_test()`.
#' @param refit Argument of [constraint_plot()].
#' @param corrected Are the p-values corrected for multiple testing?
#' @param x Title of the x axis.
#' @return A ggplot object without title and caption.
#' @keywords internal
#' @noRd
.ct_draw_x2 <- function(df, test, refit, corrected, x) {
  layers <- list(
    ggplot2::geom_hline(yintercept = test$critical, linetype = "dashed", colour = "grey30"),
    .plot_ranked_line(df)
  )
  one_kind <- length(unique(df$kind)) == 1L
  .plot_ranked(
    df, layers, corrected, x = x,
    y = paste0(.ct_capital(.ct_statistic(test, refit)), if (test$converted) ", converted to 1 df"),
    colour  = "Parameters",
    mapping = if (one_kind) ggplot2::aes() else ggplot2::aes(colour = .data$kind),
    colours = stats::setNames(.ct_colours, .ct_kinds)
  )
}

#' Draw the data of `.ct_plot_epv()`
#' @param df Tibble from `.ct_plot_epv()`.
#' @inheritParams .ct_draw_x2
#' @return A ggplot object without title and caption.
#' @keywords internal
#' @noRd
.ct_draw_epv <- function(df, refit, corrected, x) {
  tests <- !all(is.na(df$significant))
  # Slight also with few positions, which are far apart
  dodge <- ggplot2::position_dodge(width = min(0.5, 0.06 * nlevels(df$position)))
  mapping <- ggplot2::aes(group = .data$member)
  if (!is.null(df[["group"]])) mapping["colour"] <- ggplot2::aes(colour = .data$group)
  if (tests) mapping["shape"] <- ggplot2::aes(shape = .data$significant)
  named <- df[!is.na(df$text), ]
  groups <- levels(df[["group"]])
  # Long names in lines, so that the legend leaves room for the plot
  lines  <- function(x) .ct_wrap(x, 28)

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$position, y = .data$height)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey30") +
    ggplot2::stat_summary(geom = "linerange", fun.min = min, fun.max = max, colour = "grey50",
                          linewidth = 0.4) +
    .plot_points(df, mapping, size = 2.5, stroke = 1, fill = "white", position = dodge) +
    (if (nrow(named)) ggrepel::geom_text_repel(
      ggplot2::aes(label = .data$text, group = .data$member), data = named, position = dodge,
      size = 3, seed = 1, max.overlaps = Inf, point.size = 3, box.padding = 0.35,
      min.segment.length = 0.3, segment.colour = "grey50"
    )) +
    (if (tests) .plot_shape_scale(corrected)) +
    (if (length(groups)) list(
      if (length(groups) < length(.ct_colours)) {
        ggplot2::scale_colour_manual(values = stats::setNames(.ct_colours[seq_along(groups)], groups),
                                     labels = lines)
      } else {
        ggplot2::scale_colour_viridis_d(end = 0.9, labels = lines)
      },
      if (any(lines(groups) != groups)) {
        ggplot2::theme(legend.key.spacing.y = grid::unit(5, "pt"))
      },
      ggplot2::guides(colour = ggplot2::guide_legend(order = 1)),
      ggplot2::labs(colour = "Group")
    )) +
    .plot_position_axis(df$position, df$label) +
    ggplot2::labs(x = x, y = paste(if (refit) "Refitted" else "Expected value", "minus common estimate"))
  if (length(unique(df$kind)) > 1L) p <- p + ggplot2::facet_wrap(~kind, scales = "free")
  p
}

# Sentence of the captions for fits whose score statistic has no known distribution
.ct_no_tests <- "No tests: the score statistic of this fit does not have a chi-square distribution"

#' Caption that explains the lines and points of constraint_plot()
#' @param significant Column of the shown points.
#' @param test List from `.ct_plot_test()`.
#' @inheritParams constraint_plot
#' @return Single string.
#' @keywords internal
#' @noRd
.ct_plot_caption <- function(significant, test, y, refit, p_adjust, alpha) {
  points <- .plot_points_caption(significant, test$p_value, NULL, p_adjust, alpha)
  df <- test$df[test$order[1L]]
  paste(c(
    if (y == "x2") c(
      if (test$converted) "Points: chi-square value with 1 df that has the same p-value",
      paste0("Dashed line: critical value of one test at the level ", format(alpha),
             " (df = ", if (test$converted) 1 else format(df, digits = 3), ")")
    ) else {
      c("Zero: common estimate of the set", "Vertical lines: range of the set, not a confidence interval")
    },
    if (is.null(points)) {
      if (refit) {
        "No tests: there is no chi-square difference test for this fit"
      } else {
        .ct_no_tests
      }
    },
    points
  ), collapse = "\n")
}
