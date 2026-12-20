#' Plot model-implied vs empirical item curves by latent factor (single- or multi-group)
#'
#' @description
#' Given the output list of `item_data()`, draw smooth curves of the
#' model-implied relation and the empirical GAM-based relation between a chosen
#' latent factor (x-axis) and all items that load on it (y-axis). Works for
#' continuous, ordinal, and mixed models; supports single- and multi-group fits.
#'
#' @param x An object returned by `item_data()`. Results of older versions,
#'   which stored the metadata in the element `meta`, are accepted too. For a
#'   result of `item_data(scores = "pv")`, the points show the cases with the
#'   plausible values of one draw, the first one in `original_data` (column
#'   `.draw`; also when you filter it to other draws); the curves are those
#'   pooled over all draws.
#' @param latent Character scalar: latent factor ID shown on x-axis.
#' @param items Optional character vector of item names to include; inferred if `NULL`.
#' @param show_model,show_empirical,show_points Logical toggles to draw the model curve,
#'   the empirical curve, and raw datapoints (all `TRUE` by default).
#' @param show_metrics Logical: print per-item fit metrics inside each facet (default `TRUE`).
#' @param metrics_pad Additional top padding for facets when `show_metrics = TRUE`.
#'   Controls the gap between metric labels and the plotting area (default `0.05`).
#' @param point_size Numeric size of points (defaults chosen for legibility).
#' @param line_width Numeric linewidth for model/empirical curves (defaults chosen for legibility).
#' @param color_points,color_model,color_empirical Colors for points, model curve/ribbon, empirical curve/ribbon
#'   (defaults chosen for legibility).
#' @param alpha_points,alpha_ribbon Alphas for points and ribbons (defaults chosen for legibility).
#' @param jitter_sd Vertical jitter SD (on the data scale); normally distributed.
#'   The applied jitter is truncated to ±3·SD to avoid extreme outliers.
#' @param jitter_seed Optional integer seed for deterministic vertical jitter.
#' @param sample_frac Optional fraction in (0,1] to thin raw datapoints before plotting (default 1 = no thinning).
#' @param point_shape Integer/character ggplot2 shape for points (choose a fast filled shape, default 16).
#' @param ribbons Logical: draw CI ribbons when available (default `TRUE`).
#' @param penalized Logical: use penalized metrics in facet captions (default `FALSE`).
#' @param facet One of `"wrap"`, `"grid"`. Multi-group inputs always use grid,
#'   with one column per group in the order of the groups in the model.
#' @param ncol,nrow Optional layout hints used when `facet = "wrap"`.
#' @param scales Facet scales (passed to ggplot2 facets). Default `"fixed"`.
#' @param sort Item ordering by a metric; one of `"none"`, `"r2"`, `"r2_pen"`,
#'   `"rmse"`, `"rmse_pen"`, `"mae"`, `"mae_pen"` (default `"none"`). For multi-group,
#'   the metric is averaged across groups. Items without metrics are placed last.
#'   With `"none"`, the panels follow the order of `items` (by default, the order
#'   of the items in the model).
#' @param sort_dir Direction of sort if `sort != "none"`; one of `"auto"`,
#'   `"asc"`, `"desc"`. `auto` sorts R²-like metrics descending and error metrics ascending.
#'
#' @return A `ggplot2` object (single-group) or a faceted `ggplot2` object (multi-group).
#'   The plot is returned (and printed if not assigned) and can be further modified with `+`.
#'
#' @examples
#' \donttest{
#' HS.model <- '
#'   visual  =~ x1 + x2 + x3
#'   textual =~ x4 + x5 + x6
#'   speed   =~ x7 + x8 + x9
#' '
#' fit <- lavaan::cfa(HS.model,
#'                    data = lavaan::HolzingerSwineford1939,
#'                    meanstructure = TRUE)
#' idata <- item_data(fit)
#' item_plot(idata, latent = 'visual')
#'
#' # Multi-group example (facet grid, sort by R2)
#' fit_mg <- lavaan::cfa(HS.model,
#'                       data = lavaan::HolzingerSwineford1939,
#'                       group = 'school', meanstructure = TRUE)
#' idata_mg <- item_data(fit_mg)
#' item_plot(idata_mg, latent = 'visual', facet = 'grid', sort = 'r2')
#' }
#'
#' @seealso \link{item_data}, \link{augment}, \link{prepare}
#' @family lavDiag-visualization
#' @export
item_plot <- function(
    x,
    latent,
    items           = NULL,
    show_model      = TRUE,
    show_empirical  = TRUE,
    show_points     = TRUE,
    show_metrics    = TRUE,
    metrics_pad     = 0.05,
    point_size      = 1.2,
    line_width      = 0.9,
    color_points    = "black",
    color_model     = "blue",
    color_empirical = "red",
    alpha_points    = 0.05,
    alpha_ribbon    = 0.20,
    jitter_sd       = 0.05,
    jitter_seed     = NULL,
    sample_frac     = 1,
    point_shape     = 16,
    ribbons         = TRUE,
    penalized       = FALSE,
    facet           = c("wrap","grid"),
    ncol            = NULL,
    nrow            = NULL,
    scales          = c("fixed","free_y","free","free_x"),
    sort            = c("none","r2","r2_pen","rmse","rmse_pen","mae","mae_pen"),
    sort_dir        = c("auto","asc","desc")
) {
  facet    <- match.arg(facet)
  scales   <- match.arg(scales)
  sort_dir <- match.arg(sort_dir)
  sort     <- match.arg(sort)

  stopifnot(is.null(jitter_seed) || (is.numeric(jitter_seed) && length(jitter_seed) == 1L && is.finite(jitter_seed)))
  if (!is.numeric(sample_frac) || length(sample_frac) != 1L || !is.finite(sample_frac) || sample_frac <= 0) sample_frac <- 1
  sample_frac <- min(sample_frac, 1)
  if (!is.numeric(metrics_pad) || length(metrics_pad) != 1L || !is.finite(metrics_pad) || metrics_pad < 0) metrics_pad <- 0.05

  stopifnot(is.list(x), "original_data" %in% names(x))
  orig <- x$original_data
  new  <- x$new_data
  mets <- x$metrics

  # Plausible values: original_data holds every case once per draw. The points
  # show one draw, the first one present (also in a result filtered to other
  # draws); the curves in new_data are pooled over all draws.
  if (".draw" %in% names(orig) && any(!is.na(orig[[".draw"]]))) {
    first_draw <- min(orig[[".draw"]], na.rm = TRUE)
    orig <- orig[which(orig[[".draw"]] == first_draw), , drop = FALSE]
  }

  if (is.null(new)) stop("x$new_data is NULL.")
  if (!latent %in% names(new)) stop(sprintf("Latent '%s' not found as a column in new_data.", latent))
  if (!".latent_var" %in% names(new)) stop("new_data must contain .latent_var (from prepare()).")

  # ---- metadata (attribute first; element `meta` of results from older versions) ----
  meta <- attr(x, "lavdiag_item_meta", exact = TRUE)
  if (is.null(meta) && "meta" %in% names(x)) meta <- x$meta
  if (is.null(meta)) stop("Missing metadata (attr(x, 'lavdiag_item_meta')). Re-run item_data().")

  # Prefixes for new_data prediction columns (no guessing)
  pref_m <- meta$prefixes$new_data$model
  pref_e <- meta$prefixes$new_data$empirical
  if (is.null(pref_m) || is.null(pref_e)) stop("meta$prefixes$new_data is missing.")

  # ---- default items: derive from stored loadings (no regex guessing) ----
  if (is.null(items)) {
    loads <- meta$loads_overall
    if (!is.list(loads)) stop("meta$loads_overall is missing or not a list.")
    items <- names(loads)[vapply(loads, function(v) is.character(v) && latent %in% v, logical(1L))]

    # If loadings vary by group, include items loading on latent in any group
    if (isTRUE(meta$vary_by_group) && is.list(meta$loads_by_group)) {
      any_g <- unique(unlist(lapply(meta$loads_by_group, function(li) {
        if (!is.list(li)) return(character(0L))
        nm <- names(li)
        keep <- vapply(li, function(v) is.character(v) && latent %in% v, logical(1L))
        nm[keep]
      }), use.names = FALSE))
      items <- unique(c(items, any_g))
    }

    if (!length(items)) stop("No items found for this latent in metadata (loads_overall/loads_by_group).")
  }
  items <- unique(as.character(items))

  # ---- optional sort by metrics (mean across groups) ----
  if (!identical(sort, "none") && !is.null(mets) && nrow(mets)) {
    metric <- sort
    agg <- mets |>
      dplyr::filter(.data$item %in% items) |>
      dplyr::group_by(.data$item) |>
      dplyr::summarise(score = mean(.data[[metric]], na.rm = TRUE), .groups = "drop")

    auto_desc <- grepl("^r2", metric)
    dir <- switch(sort_dir, auto = if (auto_desc) "desc" else "asc", asc = "asc", desc = "desc")
    agg <- if (identical(dir, "desc")) dplyr::arrange(agg, dplyr::desc(.data$score)) else dplyr::arrange(agg, .data$score)
    # Items without metrics are kept and drawn last
    items <- c(agg$item, setdiff(items, agg$item))
  }

  # Only rows where the requested latent is the x-axis varied factor
  new_lat <- dplyr::filter(new, .data$.latent_var == latent)
  if (!nrow(new_lat)) stop("No rows for the requested latent (.latent_var == latent).")

  core_cols <- intersect(c(".rid", ".gid", ".group", ".latent_var"), names(new_lat))
  x_vec <- new_lat[[latent]]

  # Helper to build expected column names using prefixes from metadata
  col_nm <- function(pref, stat, item, lat) {
    # pref is named vector c(est=..., lwr=..., upr=...)
    paste0(pref[[stat]], item, "_", lat)
  }

  # ---- build curves deterministically (no regex parsing) ----
  curves <- dplyr::bind_rows(lapply(items, function(it) {
    m_est <- m_lwr <- m_upr <- e_est <- e_lwr <- e_upr <- rep(NA_real_, nrow(new_lat))

    if (isTRUE(show_model)) {
      cn <- col_nm(pref_m, "est", it, latent); if (cn %in% names(new_lat)) m_est <- as.numeric(new_lat[[cn]])
      cn <- col_nm(pref_m, "lwr", it, latent); if (cn %in% names(new_lat)) m_lwr <- as.numeric(new_lat[[cn]])
      cn <- col_nm(pref_m, "upr", it, latent); if (cn %in% names(new_lat)) m_upr <- as.numeric(new_lat[[cn]])
    }
    if (isTRUE(show_empirical)) {
      cn <- col_nm(pref_e, "est", it, latent); if (cn %in% names(new_lat)) e_est <- as.numeric(new_lat[[cn]])
      cn <- col_nm(pref_e, "lwr", it, latent); if (cn %in% names(new_lat)) e_lwr <- as.numeric(new_lat[[cn]])
      cn <- col_nm(pref_e, "upr", it, latent); if (cn %in% names(new_lat)) e_upr <- as.numeric(new_lat[[cn]])
    }

    tibble::tibble(
      !!!new_lat[, core_cols, drop = FALSE],
      x     = x_vec,
      item  = it,
      m_est = m_est, m_lwr = m_lwr, m_upr = m_upr,
      e_est = e_est, e_lwr = e_lwr, e_upr = e_upr
    )
  })) |>
    dplyr::mutate(
      .group = dplyr::if_else(is.na(.data$.group) & is.finite(.data$.gid), as.character(.data$.gid), .data$.group)
    )

  if (".group" %in% names(curves)) {
    ug <- unique(stats::na.omit(curves$.group))
    if (length(ug) <= 1L) curves$.group <- NULL
  }

  # Panel order is set by factor levels (see the metric labels below): items in
  # the order of `items`, groups in the order of the model (.gid), not by label
  curves$item <- factor(curves$item, levels = items)
  if (".group" %in% names(curves)) {
    grp_levels    <- unique(curves$.group[order(curves$.gid)])
    curves$.group <- factor(curves$.group, levels = grp_levels[!is.na(grp_levels)])
  }

  # ---- raw points ----
  keep_items <- intersect(items, names(orig))
  if (length(keep_items) == 0L) show_points <- FALSE

  pts_long <- NULL
  if (isTRUE(show_points)) {
    pts_long <- orig |>
      dplyr::select(dplyr::any_of(c(".gid", ".group", latent, keep_items))) |>
      tidyr::pivot_longer(cols = tidyselect::all_of(keep_items), names_to = "item", values_to = "y") |>
      dplyr::mutate(item = factor(.data$item, levels = items))

    if (sample_frac < 1 && nrow(pts_long) > 0) {
      grp_vars <- intersect(c(".gid", ".group", "item"), names(pts_long))
      pts_long <- pts_long |>
        dplyr::group_by(dplyr::across(tidyselect::all_of(grp_vars))) |>
        dplyr::slice_sample(prop = sample_frac) |>
        dplyr::ungroup()
    }

    if (".group" %in% names(curves)) {
      map_tbl <- dplyr::distinct(curves, dplyr::across(dplyr::all_of(c(".gid", ".group"))))
      if (".group" %in% names(pts_long)) pts_long <- dplyr::select(pts_long, - .group)
      pts_long <- dplyr::left_join(pts_long, map_tbl, by = ".gid")
    }

    # Safe numeric jitter (handles ordered factors) with ±3·SD truncation
    jitter_draw <- function(n, sd) {
      eps <- stats::rnorm(n, sd = sd)
      lim <- 3 * sd
      if (is.finite(lim) && lim > 0) eps <- pmax(pmin(eps, lim), -lim)
      eps
    }

    y_num <- if (is.numeric(pts_long$y)) pts_long$y else as.numeric(pts_long$y)
    eps <- if (!is.null(jitter_seed)) withr::with_seed(jitter_seed, jitter_draw(nrow(pts_long), jitter_sd)) else jitter_draw(nrow(pts_long), jitter_sd)
    pts_long$y_jit <- y_num + eps
  }

  # ---- plot ----
  p <- ggplot2::ggplot(curves, ggplot2::aes(x = .data$x))

  if (isTRUE(show_points) && !is.null(pts_long) && nrow(pts_long) > 0) {
    p <- p + ggplot2::geom_point(
      data = pts_long,
      ggplot2::aes(x = !!rlang::sym(latent), y = .data$y_jit),
      inherit.aes = FALSE,
      color = color_points,
      alpha = alpha_points,
      size  = point_size,
      shape = point_shape,
      show.legend = FALSE
    )
  }

  if (isTRUE(show_model)) {
    if (isTRUE(ribbons) && any(!is.na(curves$m_lwr))) {
      p <- p + ggplot2::geom_ribbon(
        ggplot2::aes(ymin = .data$m_lwr, ymax = .data$m_upr, fill = "Model"),
        alpha = alpha_ribbon
      )
    }
    p <- p + ggplot2::geom_line(ggplot2::aes(y = .data$m_est, color = "Model"), linewidth = line_width)
  }

  if (isTRUE(show_empirical)) {
    if (isTRUE(ribbons) && any(!is.na(curves$e_lwr))) {
      p <- p + ggplot2::geom_ribbon(
        ggplot2::aes(ymin = .data$e_lwr, ymax = .data$e_upr, fill = "Empirical"),
        alpha = alpha_ribbon
      )
    }
    p <- p + ggplot2::geom_line(ggplot2::aes(y = .data$e_est, color = "Empirical"), linewidth = line_width)
  }

  # ---- Fit metric annotations (R², RMSE, MAE) ----
  ann <- NULL
  if (isTRUE(show_metrics) && !is.null(mets) && nrow(mets) > 0) {

    met_cols <- if (isTRUE(penalized)) c("r2_pen", "rmse_pen", "mae_pen") else c("r2", "rmse", "mae")

    # Keep only what we need and format numbers; IMPORTANT: keep "NA" as text so cap isn't NA
    lab_tbl <- mets |>
      dplyr::filter(.data$item %in% items) |>
      dplyr::select(dplyr::any_of(c(".gid", ".group", "item", met_cols))) |>
      dplyr::mutate(dplyr::across(dplyr::all_of(met_cols), ~ ifelse(is.na(.x), "NA", sprintf("%.3f", .x))))

    # x position for the label within each facet (midpoint of x range in curves)
    x_mid_tbl <- curves |>
      dplyr::group_by(dplyr::across(dplyr::any_of(c(".gid", ".group", "item")))) |>
      dplyr::summarise(x_mid = mean(range(.data$x, na.rm = TRUE)), .groups = "drop")

    ann <- dplyr::left_join(lab_tbl, x_mid_tbl, by = intersect(names(lab_tbl), names(x_mid_tbl)))

    # Build plotmath label (parse=TRUE)
    ann <- ann |>
      dplyr::mutate(
        cap = paste0(
          "italic(R)^2*\" = ", .data$r2, "\"*\", \"~",
          "plain(\"RMSE\")*\" = ", .data$rmse, "\"*\", \"~",
          "plain(\"MAE\")*\" = ", .data$mae,  "\"*\".\""
        )
      )

    # Safety: drop rows where x_mid missing
    ann <- ann[is.finite(ann$x_mid), , drop = FALSE]

    # ggplot2 combines the facet variables of all layers with vctrs::vec_rbind();
    # a character `item` or `.group` here would turn the combined variable into
    # character, and the panels would be ordered alphabetically.
    ann$item <- factor(ann$item, levels = items)
    if (".group" %in% names(curves) && ".group" %in% names(ann)) {
      ann$.group <- factor(ann$.group, levels = levels(curves$.group))
    }
  }


  # Faceting
  if (".group" %in% names(curves)) {
    p <- p + ggplot2::facet_grid(rows = ggplot2::vars(.data$item), cols = ggplot2::vars(.data$.group), scales = scales)
  } else {
    if (identical(facet, "grid")) {
      p <- p + ggplot2::facet_grid(rows = ggplot2::vars(.data$item), cols = ggplot2::vars(.data$.latent_var), scales = scales)
    } else {
      p <- p + ggplot2::facet_wrap(ggplot2::vars(.data$item), ncol = ncol, nrow = nrow, scales = scales)
    }
  }

  if (!is.null(ann) && nrow(ann) > 0) {
    p <- p + ggplot2::geom_text(
      data = ann,
      ggplot2::aes(x = .data$x_mid, y = Inf, label = .data$cap),
      inherit.aes = FALSE,
      vjust = 1.15,
      size  = 3.2,
      parse = TRUE
    )
  }

  p <- p +
    ggplot2::scale_color_manual(values = c(Model = color_model, Empirical = color_empirical)) +
    ggplot2::scale_fill_manual(values  = c(Model = color_model, Empirical = color_empirical)) +
    ggplot2::labs(x = latent, y = "Item prediction", color = NULL, fill = NULL)

  p
}


utils::globalVariables(c(".group", "item"))



