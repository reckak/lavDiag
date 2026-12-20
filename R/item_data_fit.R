# Internal helpers of item_data(): the (draw x group x item) GAM task that runs
# on the workers, and the assembly of its results into `original_data`,
# `metrics` and `new_data`. See "Empirical curves (item_data())" in
# dev/architecture.md.

# Latent variables an item loads on in a group ---------------------------------

#' Latent variables with a non-zero loading of item `j` in group `g`
#'
#' @param g Group number.
#' @param j Item name.
#' @param loads `list(overall, by_group, vary_by_group)` from item_data():
#'   latent variables per item over all groups and per group.
#' @return Character vector of latent names, or `NULL` when the item has no
#'   loading.
#' @noRd
#' @keywords internal
.item_rel_lats <- function(g, j, loads) {
  if (isTRUE(loads$vary_by_group)) {
    li_g <- loads$by_group[[as.character(g)]] %||% loads$by_group[[g]]
    (if (!is.null(li_g)) li_g[[j]] else NULL) %||% loads$overall[[j]]
  } else {
    loads$overall[[j]]
  }
}

# Expected category value from an expected category index ----------------------

#' Map an expected category index (1..R) to the category values `vals`
#'
#' Linear interpolation between neighbouring category values.
#' @noRd
#' @keywords internal
.emap_expect <- function(E_index, vals) {
  R <- length(vals)
  lo <- pmax(1, pmin(R - 1, floor(E_index)))
  hi <- lo + 1
  w  <- E_index - lo
  vals[lo] + w * (vals[hi] - vals[lo])
}

# The task run on the workers --------------------------------------------------

#' GAM of one (draw, group, item) task and its predictions
#'
#' Runs on the workers of item_data(). It returns numeric vectors only, so
#' that no `mgcv::gam` object travels back to the main process.
#'
#' A GAM that mgcv cannot fit (e.g. "inner loop 1; can't correct step size"
#' when the scores separate the categories of an item) must not stop the other
#' items: the task returns `NA` curves and mgcv's message in `error`, which
#' item_data() reports in one warning. Other errors are not caught.
#'
#' @param task List with `d` (draw), `g` (group), `j` (item), `rel_lats`
#'   (latent variables of the GAM), `df` (the item and `rel_lats` for the
#'   cases of the group in the draw) and `grid` (`NULL`, or one element per
#'   latent variable `k` of the latent grid: `k`, `rows` of `new_data`, `nd`
#'   with the grid values of the latent variables the item loads on).
#' @param spec List of the settings shared by all tasks (families, GAM
#'   arguments, level, item ranges and category values).
#' @return `NULL` for a task without data, else a list with `d`, `g`, `j`,
#'   `mu`, `lwr`, `upr` (predictions for the rows of `df`), `ce` (effective
#'   degrees of freedom), `sep` (`.gam_separation()`), `bin_vals` (category
#'   values of a logistic GAM), `grid` (predictions on the latent grid) and
#'   `error`.
#' @noRd
#' @keywords internal
.item_data_fit <- function(task, spec) {
  if (is.null(task)) return(NULL)
  tryCatch(
    .item_data_fit_task(task, spec),
    lavdiag_gam_fit_error = function(e) {
      na <- rep(NA_real_, nrow(task$df))
      list(d = task$d, g = task$g, j = task$j, mu = na, lwr = na, upr = na,
           ce = NA_real_, sep = NA_real_, bin_vals = NULL, grid = NULL,
           error = conditionMessage(e))
    }
  )
}

#' Body of .item_data_fit() (no error handling)
#'
#' Each branch (family and item type) fits the GAM and defines `predict_curve()`,
#' which maps values of the latent variables to the expected item score and its
#' CI on the item's scale. The same function predicts the cases and the rows
#' of the latent grid, so both are on the same scale.
#' @noRd
#' @keywords internal
.item_data_fit_task <- function(task, spec) {
  j        <- task$j
  rel_lats <- task$rel_lats
  df_g     <- task$df
  nd       <- df_g[, rel_lats, drop = FALSE]
  level    <- spec$level
  ov_cont  <- spec$ov_cont
  is_ocat_any  <- spec$is_ocat_any
  is_ocat_cont <- spec$is_ocat_cont
  ord_value_map <- spec$ord_value_map
  gam_args_cont <- spec$gam_args_cont
  gam_args_ord  <- spec$gam_args_ord

  fam_j <- if (j %in% ov_cont) spec$fam_cont else spec$fam_ord
  rj    <- spec$rng_by_item[[j]]
  bin_vals <- NULL  # set when a two-category item gets a logistic GAM

  ok    <- stats::complete.cases(df_g[, c(j, rel_lats), drop = FALSE])
  df_ok <- df_g[ok, , drop = FALSE]
  # Smooth of each latent, with a basis no larger than its distinct scores
  fml <- .gam_formula(df_ok, rel_lats)
  na_result <- function() {
    n <- nrow(df_g)
    list(d = task$d, g = task$g, j = j,
         mu  = rep(NA_real_, n),
         lwr = rep(NA_real_, n),
         upr = rep(NA_real_, n),
         ce  = NA_real_, sep = NA_real_, bin_vals = NULL, grid = NULL)
  }
  if (!nrow(df_ok)) return(na_result())

  is_ocat_family <- function(f) {
    (is.character(f) && identical(f, "ocat")) ||
      (isTRUE(inherits(f, "family")) && identical(f$family, "ocat"))
  }
  enough <- nrow(df_ok) >= length(rel_lats) + 2L
  X_fit  <- df_ok[, rel_lats, drop = FALSE]
  clamp_rj <- function(x) pmin(rj[2], pmax(rj[1], x))
  to_original_scale <- function(p01) { d <- rj[2] - rj[1]; p01 * d + rj[1] }
  as_curve <- function(est, lwr, upr) {
    list(mu = as.numeric(est), lwr = as.numeric(lwr), upr = as.numeric(upr))
  }
  # Logistic GAM of a two-category item: E[Y] = lo + p (hi - lo)
  binary_curve <- function(nd_new) {
    p <- .predict_binary_cols(dat = nd_new, fit = fit_gam, values = bin_vals,
                              prefixes = c("est", "lwr", "upr"), suffix = "",
                              level = level)
    as_curve(p[[1L]], p[[2L]], p[[3L]])
  }
  # Ordered-categorical GAM: E[Y] from the category probabilities and the
  # category values `vals`, CI by the delta method (.predict_ocat_ci_delta())
  ocat_curve <- function(nd_new, vals) {
    oc <- .predict_ocat_ci_delta(fit_gam, newdata = nd_new, level = level)
    pr_mat <- try(suppressWarnings(stats::predict(fit_gam, newdata = nd_new, type = "response")), silent = TRUE)
    if (is.matrix(pr_mat) && !is.null(vals) && ncol(pr_mat) == length(vals)) {
      as_curve(pr_mat %*% vals, .emap_expect(oc$E_lwr, vals), .emap_expect(oc$E_upr, vals))
    } else if (is.null(vals)) {
      R <- length(fit_gam$family$getTheta(trans = TRUE)) + 1L
      to_original_from_scores <- function(E) {
        if (!is.finite(rj[1]) || !is.finite(rj[2]) || R <= 1L) return(E)
        rj[1] + (E - 1) * ((rj[2] - rj[1]) / (R - 1))
      }
      as_curve(to_original_from_scores(oc$E_est), to_original_from_scores(oc$E_lwr),
               to_original_from_scores(oc$E_upr))
    } else {
      as_curve(.emap_expect(oc$E_est, vals), .emap_expect(oc$E_lwr, vals),
               .emap_expect(oc$E_upr, vals))
    }
  }
  # GAM of the item rescaled to (0, 1): back to the item's range
  rescaled_curve <- function(nd_new) {
    p <- .predict_gam_cols(dat = nd_new, fit = fit_gam,
                           prefixes = c(".tmp_est_", ".tmp_lwr_", ".tmp_upr_"),
                           suffix = "", level = level)
    as_curve(to_original_scale(.clamp01(p[[1L]])), to_original_scale(.clamp01(p[[2L]])),
             to_original_scale(.clamp01(p[[3L]])))
  }
  # GAM of the raw item (e.g. Gaussian)
  raw_curve <- function(nd_new) {
    p <- .predict_gam_cols(dat = nd_new, fit = fit_gam,
                           prefixes = c(".tmp_est_", ".tmp_lwr_", ".tmp_upr_"),
                           suffix = "", level = level)
    as_curve(p[[1L]], p[[2L]], p[[3L]])
  }
  clamped <- function(curve) {
    function(nd_new) lapply(curve(nd_new), clamp_rj)
  }
  fit_cat <- function(y, family, args) {
    .fit_gam_models(data = cbind(y_resp = y, X_fit), formula = fml,
                    family = family, args = args)
  }

  fit_gam <- NULL
  predict_curve <- NULL
  if (j %in% ov_cont) {
    # If fam_cont = "ocat", treat the observed values as ordered categories
    # even if the CFA declared the item as continuous.
    use_ocat_cont_j <- is_ocat_cont && is_ocat_family(fam_j)
    no_values <- FALSE
    if (use_ocat_cont_j) {
      vals <- ord_value_map[[j]]
      if (is.null(vals) || length(vals) < 2L) {
        no_values <- TRUE
      } else if (length(vals) > spec$max_cat) {
        warning(sprintf("item_data(): item '%s' has %d unique values (>%d); skipping ocat and using Gaussian instead.", j, length(vals), spec$max_cat))
        use_ocat_cont_j <- FALSE
        # Important: also replace the family object, otherwise the downstream
        # Gaussian branch would still try to use 'ocat' and fail.
        fam_j <- stats::gaussian()
      }
    }

    if (no_values || !enough) {
      # no category values, or too few cases: no curve
    } else if (use_ocat_cont_j) {
      y_fit <- match(df_ok[[j]], vals)
      if (length(unique(y_fit)) == 2L) {
        # Two observed values: ocat cannot be fitted, use the logistic GAM
        bc <- .binary_gam_curve(y_code = y_fit, values = vals, X = X_fit, newdata = nd,
                                formula = fml, args = gam_args_cont, level = level)
        fit_gam  <- bc$fit
        bin_vals <- bc$values
        predict_curve <- binary_curve
      } else {
        fit_gam <- fit_cat(y_fit, mgcv::ocat(link = "identity", R = length(vals)), gam_args_cont)
        predict_curve <- clamped(function(nd_new) ocat_curve(nd_new, vals))
      }
    } else {
      # If fam_cont was set to "ocat" and we are not using ocat for this item,
      # make sure we do not pass 'ocat' further downstream.
      if (is_ocat_family(fam_j)) fam_j <- stats::gaussian()
      use_beta <- isTRUE(inherits(fam_j, "family")) && identical(fam_j$family, "Beta regression")
      if (use_beta) {
        fit_gam <- fit_cat(.sv01(.rescale_01(df_ok[[j]])), fam_j, gam_args_cont)
        predict_curve <- clamped(rescaled_curve)
      } else {
        fit_gam <- fit_cat(df_ok[[j]], fam_j, gam_args_cont)
        predict_curve <- raw_curve
      }
    }
  } else if (is_ocat_any) {
    y_ord <- df_ok[[j]]
    if (!is.ordered(y_ord)) y_ord <- ordered(y_ord)
    y_fit <- as.integer(y_ord)
    binary_j <- length(unique(y_fit)) == 2L && is_ocat_family(fam_j)

    if (!enough) {
      # too few cases: no curve
    } else if (binary_j) {
      # Two observed categories: ocat cannot be fitted, use the logistic GAM.
      # Category values on the item's scale, as in ord_value_map.
      lev_vals <- suppressWarnings(as.numeric(levels(y_ord)))
      if (!all(is.finite(lev_vals))) lev_vals <- seq_len(nlevels(y_ord))
      bc <- .binary_gam_curve(y_code = y_fit, values = lev_vals, X = X_fit, newdata = nd,
                              formula = fml, args = gam_args_ord, level = level)
      fit_gam  <- bc$fit
      bin_vals <- bc$values
      predict_curve <- clamped(binary_curve)
    } else {
      fam_use <- fam_j
      if (is_ocat_family(fam_j)) {
        Rj <- nlevels(y_ord)
        if (!is.finite(Rj) || Rj < 2L) stop(sprintf("ocat needs at least 2 categories for item '%s'", j))
        fam_use <- mgcv::ocat(link = "identity", R = Rj)
      }
      fit_gam <- fit_cat(y_fit, fam_use, gam_args_ord)
      vals <- ord_value_map[[j]]
      predict_curve <- clamped(function(nd_new) ocat_curve(nd_new, vals))
    }
  } else if (enough) {
    fit_gam <- fit_cat(.sv01(.rescale_01(df_ok[[j]])), fam_j, gam_args_ord)
    predict_curve <- clamped(rescaled_curve)
  }

  if (is.null(fit_gam)) return(na_result())

  cases <- predict_curve(nd)
  grid  <- if (length(task$grid)) {
    lapply(task$grid, function(gk) {
      p <- predict_curve(gk$nd)
      list(k = gk$k, rows = gk$rows, est = p$mu, lwr = p$lwr, upr = p$upr)
    })
  }

  # Curves of all branches but the raw one (e.g. Gaussian) stay within the
  # item's range (clamped, or between the two values of a binary item)
  list(d = task$d, g = task$g, j = j,
       mu = cases$mu, lwr = cases$lwr, upr = cases$upr,
       ce = sum(fit_gam$edf, na.rm = TRUE), sep = .gam_separation(fit_gam),
       bin_vals = bin_vals, grid = grid,
       bounded = !identical(predict_curve, raw_curve))
}

# Task data -------------------------------------------------------------------

#' Rows of the latent grid that a task predicts
#'
#' One element per latent variable `k` the item loads on (in the order of the
#' grid): the rows of `new_data` in group `g` where `k` varies, and the grid
#' values of the latent variables of the item there.
#'
#' @param new_data Output of prepare().
#' @param g Group number.
#' @param rel_lats Latent variables the item loads on (`.item_rel_lats()`).
#' @return A list, or `NULL` when the group has no grid rows for the item.
#' @noRd
#' @keywords internal
.item_data_grid_rows <- function(new_data, g, rel_lats) {
  rel_lats <- rel_lats %||% character(0L)
  if (!length(rel_lats)) return(NULL)
  rows_ng <- which(new_data$.gid == g)
  if (!length(rows_ng)) return(NULL)
  lat_in_row <- as.character(new_data$.latent_var[rows_ng])
  out <- list()
  for (k in unique(lat_in_row)) {
    if (!k %in% rel_lats) next
    sel_k <- which(lat_in_row == k)
    if (!length(sel_k)) next
    out[[length(out) + 1L]] <- list(
      k    = k,
      rows = rows_ng[sel_k],
      nd   = new_data[rows_ng[sel_k], rel_lats, drop = FALSE]
    )
  }
  if (length(out)) out else NULL
}

# Assembly ----------------------------------------------------------------------

#' Find the result of the task (d, g, j)
#' @noRd
#' @keywords internal
.item_data_result_index <- function(results) {
  keys <- vapply(results, function(r) {
    if (is.null(r)) NA_character_ else paste(r$d, r$g, r$j, sep = "\r")
  }, character(1L))
  function(d, g, j) {
    i <- match(paste(d, g, j, sep = "\r"), keys)
    if (is.na(i)) NULL else results[[i]]
  }
}

#' Write the empirical predictions of the cases into `original_data`
#'
#' Columns `e_est_yhat_<item>`, `e_lwr_yhat_<item>`, `e_upr_yhat_<item>`,
#' added in the order of the tasks; rows without a prediction are `NA`.
#'
#' @param out Augmented data (all draws).
#' @param results Task results of .item_data_fit().
#' @param rows_by List per draw of lists per group (names "1", "2", ...) of
#'   the rows of `out`.
#' @noRd
#' @keywords internal
.item_data_write_cases <- function(out, results, rows_by) {
  n <- nrow(out)
  new_cols <- list()
  for (res in results) {
    if (is.null(res)) next
    rows <- rows_by[[res$d]][[as.character(res$g)]]
    vals <- list(est = res$mu, lwr = res$lwr, upr = res$upr)
    for (s in names(vals)) {
      nm <- paste0("e_", s, "_yhat_", res$j)
      if (nm %in% names(out)) {
        out[[nm]][rows] <- vals[[s]]
      } else {
        if (is.null(new_cols[[nm]])) new_cols[[nm]] <- rep(NA_real_, n)
        new_cols[[nm]][rows] <- vals[[s]]
      }
    }
  }
  for (nm in names(new_cols)) out[[nm]] <- new_cols[[nm]]
  out
}

#' Agreement metrics between model-based and empirical predictions
#'
#' Per group and item, and per draw: `n_eff`, R^2, MSE and MAE over the cases
#' with both predictions; then pooled over the draws (see item_data(),
#' section *Plausible values*). With one draw the pooled values are those of
#' the draw.
#'
#' @return Tibble with one row per group and item.
#' @noRd
#' @keywords internal
.item_data_metrics <- function(out, results, rows_by, ov_all, ov_cont, n_groups,
                               gvar, info, loads, thr_counts_by_group) {
  find_res <- .item_data_result_index(results)
  n_draws  <- length(rows_by)
  mean_fin <- function(x) {
    x <- x[is.finite(x)]
    if (length(x)) mean(x) else NA_real_
  }

  metrics <- list()
  for (g in seq_len(n_groups)) {
    rows_g1 <- rows_by[[1L]][[as.character(g)]]

    g_label <- if (n_groups > 1L) {
      if (gvar %in% names(out)) {
        gvals <- out[[gvar]][rows_g1]
        idx   <- which(!is.na(gvals) & nzchar(as.character(gvals)))
        if (length(idx)) as.character(gvals[idx[1]]) else as.character(g)
      } else {
        if (!is.null(info$group_labels) && length(info$group_labels) >= g) {
          as.character(info$group_labels[g])
        } else {
          as.character(g)
        }
      }
    } else {
      if (!is.null(info$group_labels) && length(info$group_labels) >= 1L) {
        as.character(info$group_labels[1L])
      } else {
        "1"
      }
    }

    for (j in ov_all) {
      mcol <- paste0("m_est_yhat_", j)
      ecol <- paste0("e_est_yhat_", j)
      if (!all(c(mcol, ecol) %in% names(out))) next

      # Per draw
      per_draw <- lapply(seq_len(n_draws), function(d) {
        rows_g <- rows_by[[d]][[as.character(g)]]
        x <- out[rows_g, mcol, drop = TRUE]
        y <- out[rows_g, ecol, drop = TRUE]
        ok <- is.finite(x) & is.finite(y)
        n_eff <- sum(ok)
        if (n_eff < 2L || (stats::sd(x[ok]) == 0 && stats::sd(y[ok]) == 0)) {
          r2 <- mse <- mae <- NA_real_
        } else {
          r  <- suppressWarnings(stats::cor(x[ok], y[ok]))
          r2 <- if (is.finite(r)) r^2 else NA_real_
          dif <- y[ok] - x[ok]
          mse <- mean(dif^2)
          mae <- mean(abs(dif))
        }
        res <- find_res(d, g, j)
        list(n_eff = n_eff, r2 = r2, mse = mse, mae = mae,
             ce = if (is.null(res)) NA_real_ else res$ce)
      })
      # Pooled over the draws with predictions (one draw: that draw's values)
      n_eff_d <- vapply(per_draw, function(p) p$n_eff, integer(1L))
      use <- n_eff_d > 0L
      if (!any(use)) use <- rep(TRUE, n_draws)
      n_eff <- max(n_eff_d[use])
      r2    <- mean_fin(vapply(per_draw[use], function(p) p$r2,  numeric(1L)))
      mse   <- mean_fin(vapply(per_draw[use], function(p) p$mse, numeric(1L)))
      mae   <- mean_fin(vapply(per_draw[use], function(p) p$mae, numeric(1L)))
      rmse  <- sqrt(mse)
      ce    <- mean_fin(vapply(per_draw, function(p) p$ce, numeric(1L)))

      rel_lats <- .item_rel_lats(g, j, loads) %||% character(0L)
      n_rel <- length(rel_lats)

      if (j %in% ov_cont) {
        cm <- n_rel + 1L
        type_j <- "continuous"
      } else {
        thr_gc <- thr_counts_by_group[[as.character(g)]]
        n_thr_all  <- if (!is.null(thr_gc)) as.integer(thr_gc$all[[j]]  %||% 0L) else 0L
        n_thr_free <- if (!is.null(thr_gc)) as.integer(thr_gc$free[[j]] %||% 0L) else 0L
        n_thr <- if (is.finite(n_thr_all) && n_thr_all > 0L) n_thr_all else n_thr_free
        if (!is.finite(n_thr) || n_thr <= 0L) {
          xj <- out[[j]]
          if (is.factor(xj)) n_thr <- max(0L, nlevels(xj) - 1L) else n_thr <- 0L
        }
        cm <- n_rel + n_thr
        type_j <- "ordinal"
      }

      if (is.finite(ce)) {
        k_eff <- cm + ce
      } else {
        k_eff <- cm
      }

      if (is.finite(r2) && n_eff > (k_eff + 1)) {
        r2_pen <- 1 - (1 - r2) * (n_eff - 1) / max(1, n_eff - k_eff - 1)
      } else {
        r2_pen <- NA_real_
      }
      if (is.finite(rmse) && n_eff > k_eff) {
        mse <- rmse^2
        rmse_pen <- sqrt(mse * n_eff / max(1, n_eff - k_eff))
      } else {
        rmse_pen <- NA_real_
      }
      if (is.finite(mae) && n_eff > k_eff) {
        mae_pen <- mae * sqrt(n_eff / max(1, n_eff - k_eff))
      } else {
        mae_pen <- NA_real_
      }

      metrics[[length(metrics) + 1L]] <- list(
        .gid      = g,
        .group    = g_label,
        item      = j,
        type      = type_j,
        n_eff     = n_eff,
        c_m       = as.numeric(cm),
        c_e       = as.numeric(if (is.finite(ce)) ce else NA_real_),
        k_eff     = as.numeric(k_eff),
        r2        = r2,
        rmse      = rmse,
        mae       = mae,
        r2_pen    = r2_pen,
        rmse_pen  = rmse_pen,
        mae_pen   = mae_pen
      )
    }
  }
  if (length(metrics)) {
    tibble::as_tibble(do.call(rbind, lapply(metrics, tibble::as_tibble_row)))
  } else {
    tibble::tibble(
      .gid   = integer(),
      .group = character(),
      item   = character(),
      type   = character(),
      n_eff  = integer(),
      c_m    = double(),
      c_e    = double(),
      k_eff  = double(),
      r2     = double(),
      rmse   = double(),
      mae    = double(),
      r2_pen   = double(),
      rmse_pen = double(),
      mae_pen  = double()
    )
  }
}

#' Write the empirical curves on the latent grid into `new_data`
#'
#' Columns `e_est_<item>_<latent>`, `e_lwr_...`, `e_upr_...`, added in the
#' order group, item, latent variable. With several draws of plausible values
#' the curves of the draws in which the GAM was fitted are pooled
#' (`.item_data_pool()`); with one such draw, its curve is taken as it is.
#' Items without a fitted GAM in any draw get no columns here.
#'
#' @param new_data Output of prepare() (one grid for all draws).
#' @param results Task results of .item_data_fit().
#' @param n_draws Number of draws.
#' @param level Confidence level of the intervals.
#' @param rng_by_item Range of each item, for clamping the pooled intervals
#'   of curves that are bounded by it.
#' @noRd
#' @keywords internal
.item_data_write_grid <- function(new_data, results, ov_all, n_groups, n_draws = 1L,
                                  level = 0.95, rng_by_item = NULL) {
  find_res <- .item_data_result_index(results)
  n <- nrow(new_data)
  new_cols <- list()
  for (g in seq_len(n_groups)) {
    for (j in ov_all) {
      res_d <- lapply(seq_len(n_draws), function(d) find_res(d, g, j))
      res_d <- Filter(function(r) !is.null(r) && !is.null(r$grid), res_d)
      if (!length(res_d)) next
      bounds <- if (all(vapply(res_d, function(r) isTRUE(r$bounded), logical(1L)))) {
        rng_by_item[[j]]
      }
      for (gk in res_d[[1L]]$grid) {
        if (length(res_d) == 1L) {
          pooled <- gk[c("est", "lwr", "upr")]
        } else {
          parts <- lapply(res_d, function(r) {
            Filter(function(x) identical(x$k, gk$k), r$grid)[[1L]]
          })
          pick <- function(s) do.call(cbind, lapply(parts, `[[`, s))
          pooled <- .item_data_pool(pick("est"), pick("lwr"), pick("upr"),
                                    level = level, bounds = bounds)
        }
        for (s in c("est", "lwr", "upr")) {
          cn <- paste0("e_", s, "_", j, "_", gk$k)
          if (is.null(new_cols[[cn]])) new_cols[[cn]] <- rep(NA_real_, n)
          new_cols[[cn]][gk$rows] <- pooled[[s]]
        }
      }
    }
  }
  for (cn in names(new_cols)) new_data[[cn]] <- new_cols[[cn]]
  new_data
}

#' Pool the empirical curves of several draws of plausible values
#'
#' Rubin's rules (Rubin, 1987, *Multiple Imputation for Nonresponse in
#' Surveys*, Wiley, doi:10.1002/9780470316696), row by row: the estimate is
#' the mean of the draws' estimates; with `se_m = (upr_m - lwr_m) / (2 z)` the
#' within-draw variance is `W = mean(se_m^2)`, the between-draw variance `B`
#' the variance of the estimates, the total variance
#' `T = W + (1 + 1/M) B`, and Rubin's degrees of freedom
#' `df = (M - 1) (1 + W / ((1 + 1/M) B))^2` (`Inf` for `B = 0`). The per-draw
#' intervals are asymmetric when they were computed on a link scale or
#' clamped, so their averaged half-widths are widened by the factor
#' `t_df sqrt(T) / (z sqrt(W))` instead of replacing them by
#' `est +- t_df sqrt(T)`. For symmetric intervals of equal width the two
#' agree. When `W = 0` (all intervals of zero width) the interval is
#' `est +- t_df sqrt(T)`.
#'
#' @param est,lwr,upr Matrices (grid rows x draws) of the draws in which the
#'   GAM was fitted; one column gives that draw's curve unchanged.
#' @param level Confidence level of the per-draw and the pooled intervals.
#' @param bounds `NULL` or the range `c(min, max)` of the item, to which the
#'   pooled interval is clamped (as the per-draw intervals were).
#' @return `list(est, lwr, upr)`.
#' @noRd
#' @keywords internal
.item_data_pool <- function(est, lwr, upr, level = 0.95, bounds = NULL) {
  est <- as.matrix(est); lwr <- as.matrix(lwr); upr <- as.matrix(upr)
  M <- ncol(est)
  if (M == 1L) return(list(est = est[, 1L], lwr = lwr[, 1L], upr = upr[, 1L]))
  z    <- stats::qnorm(1 - (1 - level) / 2)
  qbar <- rowMeans(est)
  lbar <- rowMeans(lwr)
  ubar <- rowMeans(upr)
  W  <- rowMeans(((upr - lwr) / (2 * z))^2)
  B  <- rowSums((est - qbar)^2) / (M - 1)
  Bp <- (1 + 1 / M) * B
  df <- (M - 1) * (1 + W / Bp)^2
  df[!is.na(Bp) & Bp == 0] <- Inf
  tq <- stats::qt(1 - (1 - level) / 2, df)
  Tv <- W + Bp
  wide <- !is.na(W) & W > 0
  r  <- tq * sqrt(Tv) / (z * sqrt(W))
  lo <- ifelse(wide, qbar - r * (qbar - lbar), qbar - tq * sqrt(Tv))
  hi <- ifelse(wide, qbar + r * (ubar - qbar), qbar + tq * sqrt(Tv))
  if (!is.null(bounds)) {
    lo <- pmin(bounds[2], pmax(bounds[1], lo))
    hi <- pmin(bounds[2], pmax(bounds[1], hi))
  }
  list(est = qbar, lwr = lo, upr = hi)
}
