# interactive = TRUE and `labels` of hopper_plot(), modification_plot() and resid_qq(). The
# plots themselves are tested in the files of the three functions; here the tooltips are read
# from the finished widget and compared with resid_cor() and modification_indices().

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

# The lines of each tooltip as the reader sees them
pi_lines <- function(w) {
  lapply(strsplit(pi_tooltips(w), "<br>", fixed = TRUE), function(x) {
    pi_decode(gsub("</?[bi]>", "", x))
  })
}

# Numbers after `name` in the lines of each tooltip; NA without such a line
pi_number <- function(lines, name) {
  vapply(lines, function(x) {
    x <- x[startsWith(x, paste0(name, ": "))]
    if (!length(x)) return(NA_real_)
    as.numeric(sub("\u2013", "-", sub("^< ", "", sub(" \\(.*", "", sub("^[^:]*: ", "", x)))))
  }, 0)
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
  for (f in list(hopper_plot, modification_plot, resid_qq)) {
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
  expect_identical(pi_lines(w)[[1]], c(
    "x2-x7",
    paste("x2:", labels[["x2"]]),
    "x7: Speeded addition",
    paste("Residual correlation:", num(r$cor, 3)),
    paste("SE:", num(r$se, 3)),
    paste("z:", num(r$z, 2)),
    "p: < 0.001",
    paste("Corrected p (Holm):", num(r$p_adjusted, 3))
  ))
})

test_that("hopper_plot() with a reference: groups, median and limit of the rank", {
  skip_on_cran()
  skip_if_not_installed("ggiraph")
  fit <- pi_fit("mg")
  args <- list(fit, n_max = 36, reference = "robust", n_draws = 100, seed = 1)
  w   <- do.call(hopper_plot, c(args, interactive = TRUE, p_adjust = "BH"))
  x   <- pi_lines(w)
  expect_heights(w, abs(pi_number(x, "Residual correlation")))
  ref <- do.call(resid_reference, args)
  tab <- resid_cor(fit, p_adjust = "BH")

  # every pair occurs in both groups
  key <- paste(pi_group(x), pi_first(x))
  expect_setequal(key, paste(tab$group, tab$pair))
  tab <- tab[match(key, paste(tab$group, tab$pair)), ]
  ref <- ref[match(key, paste(ref$group, ref$pair)), ]
  expect_equal(pi_number(x, "Residual correlation"), round(tab$cor, 3))
  expect_equal(pi_number(x, "SE"), round(tab$se, 3))
  expect_equal(pi_number(x, "z"), round(tab$z, 2))
  expect_equal(pi_number(x, "p"), round(pi_p(tab$p_value), 3))
  expect_equal(pi_number(x, "Corrected p (Benjamini-Hochberg)"), round(pi_p(tab$p_adjusted), 3))
  expect_equal(pi_number(x, "Median"), round(ref$median, 3))
  expect_equal(pi_number(x, "Simultaneous 95% limit"), round(ref$simultaneous, 3))
  heading <- paste("Absolute residual of rank", ref$rank, "in a correct model")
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
  expect_heights(w, pi_number(x, "Scaled modification index"))
  key <- paste(pi_group(x), pi_first(x))
  par <- paste(tab$group, tab$lhs, tab$op, tab$rhs)
  expect_setequal(key, par)
  tab <- tab[match(key, par), ]
  expect_equal(pi_number(x, "Modification index"), round(tab$mi, 2))
  expect_equal(pi_number(x, "Scaled modification index"), round(tab$mi_scaled, 2))
  expect_equal(pi_number(x, "p"), round(pi_p(tab$p_value), 3))
  expect_equal(pi_number(x, "Corrected p (Holm)"), round(pi_p(tab$p_adjusted), 3))
  expect_equal(pi_number(x, "EPC"), signif(tab$epc, 3))
  expect_equal(pi_number(x, "Standardized EPC"), round(tab$sepc_all, 3))
  expect_equal(pi_number(x, "Delta"), tab$delta)
  expect_equal(pi_number(x, "Power"), round(tab$power, 2))

  i <- which(key == "Grant-White visual =~ x9")
  expect_identical(x[[i]][2:4], c("visual: Visual ability", "x9: Capitals", "Group: Grant-White"))
  epc <- signif(unlist(tab[i, c("epc", "epc_se", "epc_lower", "epc_upper")]), 3)
  expect_equal(
    as.numeric(regmatches(x[[i]], gregexpr("[0-9.]+(?!%|[0-9.])", x[[i]], perl = TRUE))[[
      which(startsWith(x[[i]], "EPC"))
    ]]),
    unname(epc)
  )
  expect_identical(tab$decision[i], "epc:m")
  expect_true("Decision (p and power): misspecification, EPC above delta" %in% x[[i]])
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
  expect_identical(
    .mi_tooltip(df, "none", 0.95, labels, FALSE),
    paste0("<b>x1 ", c("~~ x1", "| t1"),
           "</b><br>x1: Item<br>Modification index: 4.00<br>EPC: \u20130.500")
  )
  # lavaan returned neither standard errors nor z
  tab <- tibble::tibble(v1 = "x1", v2 = "x2", pair = "x1-x2", cor = 0.1, abs_cor = 0.1)
  expect_identical(.resid_tooltip(tab, tab, "holm", NULL, FALSE),
                   "<b>x1-x2</b><br>Residual correlation: 0.100")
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
    expect_equal(pi_number(x, "Residual correlation"), round(r$cor, 3))
    expect_equal(pi_number(x, "SE"), round(r$se, 3))
    expect_equal(pi_number(x, "z"), round(r$z, 2))
    expect_equal(pi_number(x, "Theoretical quantile"), round(e$expected, 2))
    expect_equal(pi_number(x, "Corrected p (Holm)"), round(pi_p(r$p_adjusted), 3))
    expect_identical(vapply(x, function(l) "x1: Visual perception" %in% l, NA), r$v1 == "x1")
  }
  # the last pass had a reference; only the points of the tails have limits
  expect_equal(pi_number(x, "Median"), round(e$median, 2))
  limits <- vapply(x, function(l) {
    paste(l[startsWith(l, "Simultaneous 95% limits")], collapse = "")
  }, "")
  expect_identical(limits, ifelse(
    is.na(e$lower), "",
    paste0("Simultaneous 95% limits: ", .fnum(e$lower), " to ", .fnum(e$upper))
  ))
})

test_that("resid_qq() for a single group: z computed from the standard errors, random numbers", {
  skip_on_cran()
  skip_if_not_installed("ggiraph")
  fit <- pi_fit("ml")
  tab <- dplyr::select(resid_cor(fit), !c("z", "p_value", "p_adjusted"))
  local_mocked_bindings(resid_cor = function(...) tab)
  set.seed(1)
  state <- .Random.seed
  x <- pi_lines(resid_qq(fit, interactive = TRUE))
  # ggrepel draws random numbers for the positions of its labels
  expect_identical(.Random.seed, state)
  i <- match(pi_first(x), tab$pair)
  expect_equal(pi_number(x, "z"), round((tab$cor / tab$se)[i], 2))
  expect_false(any(startsWith(unlist(x), "p: ")))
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
  expect_match(w$jsHooks$render[[1]]$code, "maxWidth.*100vh.*x[.]ratio")
  local_mocked_bindings(girafe = function(...) list(...), .package = "ggiraph")
  size <- function() .plot_widget(ggplot2::ggplot(), 4)[c("width_svg", "height_svg")]
  withr::local_options(knitr.in.progress = NULL)
  expect_identical(size(), list(width_svg = 10, height_svg = 8.5))
  # ggiraph takes the size of the figures of the chunk if it gets none
  withr::local_options(knitr.in.progress = TRUE)
  expect_identical(size(), list(width_svg = NULL, height_svg = NULL))
})
