# interactive = TRUE and `labels` of hopper_plot(), modification_plot(), constraint_plot() and
# resid_qq(), and the text below the plots (plot_caption.R). person_fit_plot() is tested in its own
# file. The plots themselves are tested in the files of the functions; here the tooltips are read from
# the finished widget and compared with resid_cor(), modification_indices() and constraint_tests().

# Fits that several tests need, each computed once
pi_cache <- new.env()
pi_fit <- function(name) {
  if (is.null(pi_cache[[name]])) {
    pi_cache[[name]] <- switch(
      name,
      ml = .fit_hs_cont(),
      mg = .fit_hs_cont(estimator = "MLR", group = "school")
    )
  }
  pi_cache[[name]]
}

pi_decode <- function(x) {
  for (e in list(c("&lt;", "<"), c("&gt;", ">"), c("&quot;", "\""), c("&#39;", "'"),
                 c("&amp;", "&"))) {
    x <- gsub(e[1], e[2], x, fixed = TRUE)
  }
  x
}

# HTML of the tooltips in a widget, in the order of the points. The browser decodes it twice
# before it sets it as HTML: as an attribute of the SVG element and in the code of ggiraph.
pi_tooltips <- function(w) {
  expect_s3_class(w, "girafe")
  html <- enc2utf8(w$x$html)
  x <- regmatches(html, gregexpr("<circle[^>]* title='[^']*'", html))[[1]]
  pi_decode(pi_decode(sub(".* title='([^']*)'$", "\\1", x)))
}

# The height of each point must be the number that its tooltip shows for it
expect_heights <- function(w, value) {
  y <- regmatches(w$x$html, gregexpr("<circle[^>]* title=", w$x$html))[[1]]
  y <- as.numeric(sub(".* cy='([^']*)'.*", "\\1", y))
  expect_equal(stats::cor(y, value), -1, tolerance = 1e-4)   # y runs downwards in SVG
}

# The lines of each tooltip as the reader sees them. No-break spaces inside of a statistic stay.
pi_lines <- function(w) {
  lapply(strsplit(pi_tooltips(w), "<br>", fixed = TRUE), function(x) {
    pi_decode(gsub("</?[bi]>", "", x))
  })
}
pi_spaces <- function(x) gsub("\u00a0", " ", as.vector(x), fixed = TRUE)

# What follows the symbol `name` in each tooltip, e.g. "0.012" or "[0.1, 0.2]"; NA without it. The
# statistics of a line are separated by a comma and an ordinary space.
pi_value <- function(lines, name) {
  vapply(lines, function(x) {
    x <- pi_spaces(unlist(strsplit(x, ", ", fixed = TRUE)))
    x <- x[startsWith(x, paste0(name, " ")) & grepl("^ (=|<|\\[)", substring(x, nchar(name) + 1L))]
    if (length(x)) sub("^= ", "", substring(x, nchar(name) + 2L)) else NA_character_
  }, "")
}
pi_number <- function(lines, name) {
  as.numeric(sub("\u2013", "-", sub("^< ", "", pi_value(lines, name))))
}
pi_interval <- function(lower, upper, format) {
  ifelse(is.na(lower), NA, paste0("[", format(lower), ", ", format(upper), "]"))
}

# The abbreviations that are explained below the plot
pi_glossary <- function(w) {
  x <- regmatches(w$x$html, gregexpr("<text[^>]*>[^<]*", w$x$html))[[1]]
  x <- paste(sub("^[^>]*>", "", x), collapse = " ")
  x <- sub("(Expected under|Dashed line|Filled points|Open points|No tests).*", "",
           sub(".*Tooltips: ", "", x))
  trimws(sub(" = .*", "", strsplit(x, ";", fixed = TRUE)[[1]]))
}
pi_first <- function(lines) vapply(lines, `[`, "", 1L)
pi_group <- function(lines) {
  sub("Group: ", "", vapply(lines, function(x) x[startsWith(x, "Group: ")], ""))
}
# A tooltip shows p-values below 0.001 as 0.001
pi_p <- function(p) pmax(p, 0.001)

# ---- Labels and formatting ---------------------------------------------------

test_that("labels come from the attribute of the columns or from a named vector", {
  fit <- pi_fit("ml")
  expect_null(.plot_item_labels(fit, NULL))

  d <- lavaan::HolzingerSwineford1939
  attr(d$x1, "label")  <- "Visual perception"
  attr(d$x2, "labels") <- "a value label"          # must not be taken for `label`
  attr(d$x3, "label")  <- ""
  attr(d$x4, "label")  <- c("two", "strings")
  attr(d$sex, "label") <- "not in the model"
  expect_identical(.plot_item_labels(fit, d), c(x1 = "Visual perception"))

  v <- c(speed = "Speed factor", other = "not in the model", x2 = "Cubes", x3 = NA)
  expect_identical(.plot_item_labels(fit, v), v[c("speed", "x2")])

  expect_warning(expect_null(.plot_item_labels(fit, d["x2"])), "no label for any variable")
  for (bad in list("Cubes", c(x1 = "a", x1 = "b"), c(x1 = 1), list(x1 = "a"), c(x1 = "a", "b"))) {
    expect_error(.plot_item_labels(fit, bad), "`labels` must be")
  }
})

test_that("`interactive` is checked, and ggiraph is asked for before the computation", {
  fit <- pi_fit("ml")
  local_mocked_bindings(check_installed = function(pkg, ...) stop(pkg, " is missing"),
                        .package = "rlang")
  local_mocked_bindings(.resid_cor_table = function(...) stop("slow part"),
                        modification_indices = function(...) stop("slow part"))
  for (f in list(hopper_plot, modification_plot, constraint_plot, resid_qq)) {
    expect_error(f(fit, interactive = NA), "`interactive` must be TRUE or FALSE")
    expect_error(f(fit, interactive = TRUE), "ggiraph is missing")
    expect_error(f(fit, interactive = TRUE, labels = "a"), "`labels` must be")
  }
})

test_that("numbers of the tooltips are rounded one by one", {
  expect_identical(
    .tooltip_signif(c(0.5, 12, 1234.5, -0.012345, 0.00001, 2e7, 0, NA)),
    c("0.500", "12.0", "1230", "\u20130.0123", "1.00e-05", "2.00e+07", "0", NA)
  )
  expect_identical(.tooltip_p(c(0.0001, 0.0123, 1, NA)), c("< 0.001", "0.012", "1.000", NA))
  expect_identical(.fnum(-0.0001, 3), "0.000")
})

# ---- hopper_plot() -------------------------------------------------------------

test_that("hopper_plot(): a tooltip has the labels and statistics of its pair", {
  skip_if_not_installed("ggiraph")
  fit    <- pi_fit("ml")
  labels <- c(x2 = "<b>Kostky</b> & \"\u017elu\u0165ou\u010dk\u00fd\" 'k\u016f\u0148'",
              x7 = "Speeded addition")
  w <- hopper_plot(fit, n_max = 4, interactive = TRUE, labels = labels, abbreviate = 1)
  # the labels are escaped once, so that the browser shows them as they are
  expect_match(pi_tooltips(w)[1], "x2: &lt;b&gt;Kostky&lt;/b&gt; &amp; \"\u017elu", fixed = TRUE)

  r <- resid_cor(fit)[1, ]
  expect_identical(r$pair, "x2-x7")
  num <- function(x, digits) sub("-", "\u2013", sprintf(paste0("%.", digits, "f"), x))
  expect_identical(pi_spaces(pi_lines(w)[[1]]), c(
    "x2-x7",
    paste("x2:", labels[["x2"]]),
    "x7: Speeded addition",
    paste0("res. r = ", num(r$cor, 3), ", SE = ", num(r$se, 3)),
    paste0("z = ", num(r$z, 2), ", p < 0.001, adj. p = ", num(r$p_adjusted, 3))
  ))
  # APA style: symbols in italics; a symbol stays in the line of its value
  expect_match(pi_tooltips(w)[1], "adj.\u00a0<i>p</i>\u00a0=\u00a00.", fixed = TRUE)
  expect_identical(pi_glossary(w), c("res. r", "SE", "z", "p", "adj. p"))
})

test_that("hopper_plot() with a reference: groups, median and limit of the rank", {
  skip_on_cran()
  skip_if_not_installed("ggiraph")
  fit <- pi_fit("mg")
  args <- list(fit, n_max = 36, reference = "robust", n_draws = 100, seed = 1)
  w   <- do.call(hopper_plot, c(args, interactive = TRUE, p_adjust = "BH"))
  x   <- pi_lines(w)
  expect_heights(w, abs(pi_number(x, "res. r")))
  expect_identical(pi_glossary(w), c("res. r", "SE", "z", "p", "adj. p", "Mdn"))
  ref <- do.call(resid_reference, args)
  tab <- resid_cor(fit, p_adjust = "BH")

  # every pair occurs in both groups
  key <- paste(pi_group(x), pi_first(x))
  expect_setequal(key, paste(tab$group, tab$pair))
  tab <- tab[match(key, paste(tab$group, tab$pair)), ]
  ref <- ref[match(key, paste(ref$group, ref$pair)), ]
  expect_equal(pi_number(x, "res. r"), round(tab$cor, 3))
  expect_equal(pi_number(x, "SE"), round(tab$se, 3))
  expect_equal(pi_number(x, "z"), round(tab$z, 2))
  expect_equal(pi_number(x, "p"), round(pi_p(tab$p_value), 3))
  expect_equal(pi_number(x, "adj. p"), round(pi_p(tab$p_adjusted), 3))
  expect_equal(pi_number(x, "Mdn"), round(ref$median, 3))
  expect_equal(pi_number(x, "95% limit"), round(ref$simultaneous, 3))
  heading <- paste0("Rank ", ref$rank, " in a correct model:")
  expect_true(all(mapply(function(line, l) line %in% l, heading, x)))
})

# ---- modification_plot() ---------------------------------------------------------

test_that("modification_plot(): the tooltips have the numbers of modification_indices()", {
  skip_on_cran()
  skip_if_not_installed("ggiraph")
  fit <- pi_fit("mg")
  tab <- modification_indices(fit)
  w   <- modification_plot(fit, n_max = 100, interactive = TRUE,
                           labels = c(visual = "Visual ability", x9 = "Capitals"))
  x   <- pi_lines(w)
  expect_heights(w, pi_number(x, "scaled MI"))
  expect_identical(pi_glossary(w), c("MI", "scaled MI", "EPC", "SE", "CI", "p", "adj. p", "std.",
                                     "delta", "decision based on p and power"))
  key <- paste(pi_group(x), pi_first(x))
  par <- paste(tab$group, tab$lhs, tab$op, tab$rhs)
  expect_setequal(key, par)
  tab <- tab[match(key, par), ]
  expect_equal(pi_number(x, "MI"), round(tab$mi, 2))
  expect_equal(pi_number(x, "scaled MI"), round(tab$mi_scaled, 2))
  expect_equal(pi_number(x, "p"), round(pi_p(tab$p_value), 3))
  expect_equal(pi_number(x, "adj. p"), round(pi_p(tab$p_adjusted), 3))
  expect_equal(pi_number(x, "EPC"), signif(tab$epc, 3))
  expect_equal(pi_number(x, "SE"), signif(tab$epc_se, 3))
  expect_identical(pi_value(x, "95% CI"),
                   pi_interval(tab$epc_lower, tab$epc_upper, .tooltip_signif))
  expect_equal(pi_number(x, "std. EPC"), round(tab$sepc_all, 3))
  expect_equal(pi_number(x, "delta"), tab$delta)
  expect_equal(pi_number(x, "power"), round(tab$power, 2))
  decision <- c("m" = "misspecified", "nm" = "not misspecified", "i" = "inconclusive",
                "epc:m" = "misspecified, |std. EPC| > delta",
                "epc:nm" = "not relevant, |std. EPC| \u2264 delta")
  expect_identical(vapply(x, function(l) l[startsWith(l, "Decision: ")], ""),
                   paste("Decision:", decision[tab$decision]))

  i <- which(key == "Grant-White visual =~ x9")
  expect_identical(x[[i]][2:4], c("visual: Visual ability", "x9: Capitals", "Group: Grant-White"))
})

test_that("tooltips leave out what does not exist", {
  df <- tibble::tibble(
    group = "1", lhs = "x1", op = c("~~", "|"), rhs = c("x1", "t1"), mi = 4, mi_scaled = NA_real_,
    epc = -0.5, epc_se = NA_real_, epc_lower = NA_real_, epc_upper = NA_real_,
    sepc_all = c(-1, NA), delta = NA_real_,
    p_value = NA_real_, p_adjusted = NA_real_, power = NA_real_, decision = NA_character_
  )
  labels <- c(x1 = "Item", t1 = "not a variable here")
  # sepc_all of a variance is no standardized change; a variable has one line
  tip <- .mi_tooltip(df, "none", 0.95, labels, FALSE)
  expect_identical(
    pi_spaces(tip),
    paste0("<b>x1 ", c("~~ x1", "| t1"), "</b><br>x1: Item<br>MI = 4.00<br>EPC = \u20130.500")
  )
  expect_identical(
    pi_spaces(.tooltip_glossary(tip, "none")),
    "Tooltips: MI = modification index; EPC = expected parameter change"
  )
  # A value that is missing for one point only
  expect_identical(pi_spaces(.tooltip_line(z = c("1.00", NA), p = c("< 0.001", "0.012"))),
                   c("<i>z</i> = 1.00, <i>p</i> &lt; 0.001", "<i>p</i> = 0.012"))
  # lavaan returned neither standard errors nor z
  tab <- tibble::tibble(v1 = "x1", v2 = "x2", pair = "x1-x2", cor = 0.1, abs_cor = 0.1)
  expect_identical(pi_spaces(.resid_tooltip(tab, tab, "holm", NULL, FALSE)),
                   "<b>x1-x2</b><br>res. <i>r</i> = 0.100")
})

# ---- constraint_plot() -----------------------------------------------------------

test_that("constraint_plot(): the tooltips have the numbers of constraint_tests()", {
  skip_on_cran()
  skip_if_not_installed("ggiraph")
  model <- "visual =~ x1 + c(a, a)*x2 + c(a, a)*x3\ntextual =~ x4 + c(b, b)*x5 + x6"
  fit <- .fit_hs_cont(model, group = "school")
  tab <- constraint_tests(fit, refit = TRUE)
  tab <- tab[order(tab$p_refit), ]
  labels <- c(x2 = "Cubes", textual = "Verbal")
  # tests with 3 and 1 df: the original statistics and the converted one, which is the height
  w <- constraint_plot(fit, refit = TRUE, interactive = TRUE, labels = labels)
  x <- pi_lines(w)
  expect_heights(w, pi_number(x, "1-df \u03c7\u00b2"))
  numbers <- function(x2, df, p, adj) {
    p <- ifelse(p < 0.001, "< 0.001", sprintf("= %.3f", p))
    adj <- ifelse(adj < 0.001, "< 0.001", sprintf("= %.3f", adj))
    paste0("\u03c7\u00b2 = ", sprintf("%.2f", x2), ", df = ", df, ", p ", p, ", adj. p ", adj)
  }
  score <- numbers(tab$x2, tab$df, tab$p_value, tab$p_adjusted)
  lrt   <- numbers(tab$x2_refit, tab$df, tab$p_refit, tab$p_refit_adjusted)
  i <- which(tab$df == 3)
  expect_identical(pi_spaces(x[[i]])[1:5], c(
    "visual =~ x2, x3", "x2: Cubes", "Groups: Pasteur, Grant-White",
    paste("Score test:", score[i]), paste0("Refitted: \u0394", lrt[i])
  ))
  expect_identical(pi_spaces(x[[3 - i]])[2], "textual: Verbal")

  # one point per member of a set
  w <- constraint_plot(fit, y = "epv", refit = TRUE, interactive = TRUE)
  x <- pi_lines(w)
  expect_identical(pi_first(x), c(rep(c("visual =~ x2", "visual =~ x3"), 2), rep("textual =~ x5", 2))
                   [if (i == 1) 1:6 else c(5:6, 1:4)])
  expect_identical(pi_group(x)[pi_first(x) == "textual =~ x5"], c("Pasteur", "Grant-White"))
  expect_equal(pi_number(x, "common"), signif(rep(tab$est, tab$df + 1), 3))
  expect_equal(pi_number(x, "expected"), signif(unlist(tab$epv, use.names = FALSE), 3))
  expect_equal(pi_number(x, "refitted"), signif(unlist(tab$est_refit, use.names = FALSE), 3))
  expect_heights(w, pi_number(x, "diff."))
  expect_identical(pi_spaces(x[[1]])[4:5], c(paste("Score test:", score[1]),
                                             paste0("Refitted: \u0394", lrt[1])))

  # a release: its name, what it releases and which parameters stay equal
  free <- list("my release" = "visual =~ x2")
  x <- pi_lines(constraint_plot(fit, free = free, interactive = TRUE))
  expect_identical(x[[1]][1:2], c("my release", "Released: visual=~x2"))
  x <- pi_lines(constraint_plot(fit, y = "epv", free = free, interactive = TRUE))
  equal <- vapply(x, function(l) any(startsWith(l, "Stays equal")), NA)
  expect_identical(equal, pi_first(x) == "visual =~ x3")
  expect_true(all(vapply(x, function(l) "Release: my release" %in% l, NA)))
})

# ---- resid_qq() ------------------------------------------------------------------

test_that("resid_qq(): the tooltips belong to the points, with and without a reference", {
  skip_on_cran()
  skip_if_not_installed("ggiraph")
  fit <- pi_fit("mg")
  tab <- resid_cor(fit)
  ref <- resid_reference(fit, plot = "qq", n_draws = 100, seed = 1)
  for (reference in c("none", "robust")) {
    w   <- resid_qq(fit, reference = reference, n_draws = 100, seed = 1,
                    interactive = TRUE, labels = c(x1 = "Visual perception"))
    x   <- pi_lines(w)
    expect_heights(w, pi_number(x, "z"))
    key <- paste(pi_group(x), pi_first(x))
    expect_setequal(key, paste(tab$group, tab$pair))
    r <- tab[match(key, paste(tab$group, tab$pair)), ]
    e <- ref[match(key, paste(ref$group, ref$pair)), ]
    expect_equal(pi_number(x, "res. r"), round(r$cor, 3))
    expect_equal(pi_number(x, "SE"), round(r$se, 3))
    expect_equal(pi_number(x, "z"), round(r$z, 2))
    expect_equal(pi_number(x, "expected z"), round(e$expected, 2))
    expect_equal(pi_number(x, "adj. p"), round(pi_p(r$p_adjusted), 3))
    expect_identical(pi_glossary(w), c("res. r", "SE", "z", "expected z", "p", "adj. p",
                                       if (reference != "none") "Mdn"))
    expect_identical(vapply(x, function(l) "x1: Visual perception" %in% l, NA), r$v1 == "x1")
  }
  # the last pass had a reference; only the points of the tails have limits
  expect_equal(pi_number(x, "Mdn"), round(e$median, 2))
  expect_identical(pi_value(x, "95% limits"), pi_interval(e$lower, e$upper, .fnum))
})

test_that("resid_qq() for a single group: z computed from the standard errors, random numbers", {
  skip_on_cran()
  skip_if_not_installed("ggiraph")
  fit <- pi_fit("ml")
  tab <- dplyr::select(resid_cor(fit), !c("z", "p_value", "p_adjusted"))
  local_mocked_bindings(resid_cor = function(...) tab)
  set.seed(1)
  state <- .Random.seed
  w <- resid_qq(fit, interactive = TRUE)
  x <- pi_lines(w)
  # ggrepel draws random numbers for the positions of its labels
  expect_identical(.Random.seed, state)
  i <- match(pi_first(x), tab$pair)
  expect_equal(pi_number(x, "z"), round((tab$cor / tab$se)[i], 2))
  expect_true(all(is.na(pi_value(x, "p"))))
  expect_identical(pi_glossary(w), c("res. r", "SE", "z", "expected z"))
})

# ---- Text below the plot -------------------------------------------------------------

# Grob of the caption in a plot
pi_caption <- function(p) {
  g <- ggplot2::ggplotGrob(p)
  g$grobs[[which(g$layout$name == "caption")]]
}

test_that("p is italic in the caption, whose label stays a string", {
  withr::local_pdf(NULL)
  p <- hopper_plot(pi_fit("ml"))
  label <- "Filled points: p < 0.05 after the Holm correction for 36 tests"
  expect_identical(p$labels$caption, label)
  parts <- grid::makeContent(pi_caption(p)$children[[1]])$children
  expect_identical(vapply(parts, function(x) x$label, "", USE.NAMES = FALSE),
                   c("Filled points:", "p", sub(".* p ", "", label)))
  expect_identical(vapply(parts, function(x) x$gp$font == 3L, NA, USE.NAMES = FALSE),
                   c(FALSE, TRUE, FALSE))
  # The row is as high as ggplot2 makes it for an ordinary caption
  plain  <- p + ggplot2::theme_grey()
  height <- function(p) grid::convertHeight(grid::grobHeight(pi_caption(p)), "cm", valueOnly = TRUE)
  expect_equal(height(p), height(plain))

  # Changes of the user: an ordinary caption where the element is replaced, and no error
  small <- ggplot2::theme(plot.caption = ggplot2::element_text(size = 6))
  expect_lt(height(p + small), height(p))
  expect_s3_class(pi_caption(plain)$children[[1]], "text")
  expect_s3_class(pi_caption(p + ggplot2::labs(caption = "top = 1"))$children[[1]], "text")
  expect_s3_class(pi_caption(p + ggplot2::labs(caption = quote(p < x)))$children[[1]], "text")

  # The theme of the session can leave out captions
  old <- ggplot2::theme_set(
    ggplot2::theme_grey() + ggplot2::theme(plot.caption = ggplot2::element_blank())
  )
  withr::defer(ggplot2::theme_set(old))
  expect_s3_class(pi_caption(hopper_plot(pi_fit("ml"))), "zeroGrob")
})

test_that("rotated text with italic parts: the horizontal text, turned around its position", {
  withr::local_pdf(NULL, width = 8, height = 6)
  label <- "Unusual (p-value),\nsecond line: p < x"
  # The parts of the text in an element with the angles `rot`, one row per part
  parts <- function(rot, hjust = 0.3, vjust = 0.8) {
    n <- length(rot)
    e <- ggplot2::calc_element("axis.title.x", ggplot2::theme_grey() + ggplot2::theme(
      axis.title.x = .text_element(.caption_italic)
    ))
    g <- ggplot2::element_grob(e, rep(label, n), x = grid::unit(rep(3, n), "inches"),
                               y = grid::unit(rep(2, n), "inches"), hjust = hjust, vjust = vjust)
    g <- g$children[[1]]
    expect_s3_class(g, "lavdiag_text_parts")
    g$rot <- rot
    do.call(rbind, lapply(grid::makeContent(g)$children, function(x) {
      data.frame(text = x$label, x = as.numeric(x$x), y = as.numeric(x$y), rot = x$rot, font = x$gp$font[[1]],
                 vjust = x$vjust, width = grid::convertWidth(grid::grobWidth(grid::textGrob(x$label, gp = x$gp)),
                                                             "inches", valueOnly = TRUE))
    }))
  }
  flat <- parts(0)
  expect_identical(flat$text, c("Unusual (", "p", "-value),", "second line:", "p", "< x"))
  expect_identical(flat$font, c(1L, 3L, 1L, 1L, 3L, 1L))
  # Every label of an axis can have its own angle
  turned <- parts(c(90, 0, -35))
  same   <- c("text", "font", "vjust", "width")
  for (i in 1:3) {
    rot  <- c(90, 0, -35)[i]
    part <- turned[6 * (i - 1) + 1:6, ]
    a    <- rot * pi / 180
    expect_equal(part[same], flat[same], ignore_attr = TRUE)
    expect_identical(part$rot, rep(rot, 6))
    expect_equal(part$x, 3 + (flat$x - 3) * cos(a) - (flat$y - 2) * sin(a))
    expect_equal(part$y, 2 + (flat$x - 3) * sin(a) + (flat$y - 2) * cos(a))
  }

  # In a plot: angle, position and size of the title are those of ggplot2
  p <- ggplot2::ggplot() + ggplot2::labs(y = "Unusual answers (p-value)")
  title <- function(p) {
    g <- ggplot2::ggplotGrob(p)
    g$grobs[[which(g$layout$name == "ylab-l")]]
  }
  own   <- title(.plot_add_italics(p, "axis.title.y", .caption_italic))
  plain <- title(p)
  size  <- function(x) c(grid::convertWidth(sum(x$widths), "inches"), grid::convertHeight(sum(x$heights), "inches"))
  expect_equal(size(own), size(plain))
  old   <- plain$children[[1]]
  drawn <- grid::makeContent(own$children[[1]])$children
  expect_identical(unique(vapply(drawn, function(x) x$rot, 0)), 90)
  inches <- function(x, how) how(x, "inches", valueOnly = TRUE)
  expect_equal(inches(drawn[[1]]$x, grid::convertX), inches(old$x, grid::convertX))
  # The parts are as long as the whole text, except for the changed font of one letter
  height <- function(x) inches(grid::grobHeight(x), grid::convertHeight)
  ends   <- inches(old$y, grid::convertY) + c(-0.5, 0.5) * height(old)
  last   <- drawn[[length(drawn)]]
  expect_equal(c(inches(drawn[[1]]$y, grid::convertY), inches(last$y, grid::convertY) + height(last)), ends,
               tolerance = 0.01)
})

test_that("the two columns below an interactive plot wrap and do not overlap", {
  withr::local_pdf(NULL, width = 8, height = 5)
  glossary <- paste0("Tooltips: ", strrep("MI = modification index; ", 8), "SE\u00a0= error")
  caption  <- paste0("Dashed line: critical value of one test\nFilled points: p < 0.05 after the ",
                     "Benjamini-Hochberg correction for 54 tests in each group")
  x <- pi_caption(.plot_add_caption(ggplot2::ggplot(), caption, glossary))
  text <- function(lines) {
    paste(vapply(lines, function(l) paste(l$text, collapse = " "), ""), collapse = " ")
  }
  n <- integer()
  for (width in c(7.8, 4.8)) {
    cols   <- .caption_columns(x, width)
    widths <- lapply(cols[c("left", "right")], .caption_line_widths, cols$sizes[["space"]])
    expect_lt(max(widths$left) + max(widths$right), width)
    # nothing is lost
    expect_identical(text(cols$left), sub("\u00a0", " ", glossary))
    expect_identical(text(cols$right), sub("\n", " ", caption))
    n <- c(n, max(lengths(cols[c("left", "right")])))
  }
  expect_gt(n[2], n[1])
  # a break after a comma is inside of a sentence and does not stay, other breaks do
  x$caption <- "a:\nb,\nc"
  expect_identical(vapply(.caption_columns(x, 7.8)$right, function(l) text(list(l)), ""),
                   c("a:", "b, c"))
  x$caption <- caption
  # The row of the plot has the height of the wrapped text, here for a width of 8 and of 5 inches
  height <- function(width) {
    grid::pushViewport(grid::viewport(width = grid::unit(width, "inches")))
    on.exit(grid::popViewport())
    grid::convertHeight(grid::grobHeight(x), "inches", valueOnly = TRUE)
  }
  line <- .caption_sizes(x$text_gp)[["line"]]
  expect_equal(height(5) - height(8), (n[2] - n[1]) * line, tolerance = 0.01)
})

# ---- The widget --------------------------------------------------------------------

test_that("points stay plain without `interactive` and differ in the widget", {
  skip_if_not_installed("ggiraph")
  fit <- pi_fit("ml")
  for (f in list(hopper_plot, modification_plot, resid_qq)) {
    # `labels` is not used without `interactive`, so it is not checked
    p <- f(fit, labels = 1)
    expect_s3_class(p, "ggplot")
    expect_true("GeomPoint" %in% vapply(p$layers, function(l) class(l$geom)[1], ""))
    expect_false("tooltip" %in% names(p$data))
  }
  w   <- hopper_plot(fit, n_max = 5, interactive = TRUE)
  ids <- regmatches(w$x$html, gregexpr("data-id='[^']*'", w$x$html))[[1]]
  expect_length(unique(ids), 5)
  # open and filled points differ, so hovering must not fill them
  expect_no_match(w$x$settings$hover$css, "fill")
  expect_identical(w$x$settings$select$type, "none")
  # a floating toolbar would cover points
  expect_identical(w$x$settings$toolbar[c("position", "fixed")],
                   list(position = "bottomleft", fixed = TRUE))
})

test_that("the size of the widget follows the panels, or the chunk while knitr runs", {
  skip_on_cran()
  skip_if_not_installed("ggiraph")
  expect_identical(.plot_widget_size(1), c(8, 5))
  expect_identical(.plot_widget_size(4), c(10, 8.5))   # two rows of two panels
  # the width is limited by the height of the window times the ratio of the plot
  w <- .plot_widget(ggplot2::ggplot(), 4)
  expect_equal(w$x$ratio, 10 / 8.5)
  expect_match(w$jsHooks$render[[1]]$code, "maxWidth.*max[(]200px.*100vh.*x[.]ratio")
  # a high plot stays legible: 75 pixels per inch of its width, also of that of a chunk (default: 7 inches)
  lowest <- function() {
    w <- .plot_widget(ggplot2::ggplot(), size = c(10, 17), min_ppi = 75)
    sub(".*max[(]([0-9]+)px.*", "\\1", w$jsHooks$render[[1]]$code)
  }
  expect_identical(lowest(), "750")
  expect_identical(withr::with_options(list(knitr.in.progress = TRUE), lowest()), "525")
  local_mocked_bindings(girafe = function(...) list(...), .package = "ggiraph")
  size <- function() .plot_widget(ggplot2::ggplot(), 4)[c("width_svg", "height_svg")]
  withr::local_options(knitr.in.progress = NULL)
  expect_identical(size(), list(width_svg = 10, height_svg = 8.5))
  # ggiraph takes the size of the figures of the chunk if it gets none
  withr::local_options(knitr.in.progress = TRUE)
  expect_identical(size(), list(width_svg = NULL, height_svg = NULL))
})
