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
  if (!nrow(df_ok)) {
    n <- nrow(df_g)
    return(list(d = task$d, g = task$g, j = j,
                mu  = rep(NA_real_, n),
                lwr = rep(NA_real_, n),
                upr = rep(NA_real_, n),
                ce  = NA_real_, sep = NA_real_, bin_vals = NULL, grid = NULL))
  }

  na_curve <- function() {
    n <- nrow(df_g)
    list(mu = rep(NA_real_, n), lwr = rep(NA_real_, n), upr = rep(NA_real_, n),
         ce = NA_real_, fit = NULL)
  }
  is_ocat_family <- function(f) {
    (is.character(f) && identical(f, "ocat")) ||
      (isTRUE(inherits(f, "family")) && identical(f$family, "ocat"))
  }
  clamp_rj <- function(x) pmin(rj[2], pmax(rj[1], x))
  to_original_scale <- function(p01) { d <- rj[2] - rj[1]; p01 * d + rj[1] }

  fit_gam <- NULL
  if (j %in% ov_cont) {
    # If fam_cont = "ocat", treat the observed values as ordered categories
    # even if the CFA declared the item as continuous.
    use_ocat_cont_j <- is_ocat_cont && is_ocat_family(fam_j)
    res <- NULL

    if (use_ocat_cont_j) {
      vals <- ord_value_map[[j]]
      if (is.null(vals) || length(vals) < 2L) {
        res <- na_curve()
      } else if (length(vals) > spec$max_cat) {
        warning(sprintf("item_data(): item '%s' has %d unique values (>%d); skipping ocat and using Gaussian instead.", j, length(vals), spec$max_cat))
        use_ocat_cont_j <- FALSE
        # Important: also replace the family object, otherwise the downstream
        # Gaussian branch would still try to use 'ocat' and fail.
        fam_j <- stats::gaussian()
      }
    }

    if (!is.null(res)) {
      # no category values: NA curve (set above)
    } else if (use_ocat_cont_j) {
      y_fit <- match(df_ok[[j]], vals)
      X_fit <- df_ok[, rel_lats, drop = FALSE]
      if (nrow(X_fit) >= length(rel_lats) + 2L && length(unique(y_fit)) == 2L) {
        # Two observed values: ocat cannot be fitted, use the logistic GAM
        bc <- .binary_gam_curve(y_code = y_fit, values = vals, X = X_fit,
                                newdata = nd, formula = fml,
                                args = gam_args_cont, level = level)
        bin_vals <- bc$values
        res <- list(mu = bc$mu, lwr = bc$lwr, upr = bc$upr, ce = bc$ce, fit = bc$fit)
      } else if (nrow(X_fit) >= length(rel_lats) + 2L) {
        fam_use <- mgcv::ocat(link = "identity", R = length(vals))
        fit_gam <- .fit_gam_models(
          data    = cbind(y_resp = y_fit, X_fit),
          formula = fml,
          family  = fam_use,
          args    = gam_args_cont
        )
        oc <- .predict_ocat_ci_delta(fit_gam, newdata = nd, level = level)
        pr_mat <- try(suppressWarnings(stats::predict(fit_gam, newdata = nd, type = "response")), silent = TRUE)
        if (is.matrix(pr_mat) && ncol(pr_mat) == length(vals)) {
          mu  <- as.numeric(pr_mat %*% vals)
          lwr <- as.numeric(.emap_expect(oc$E_lwr, vals))
          upr <- as.numeric(.emap_expect(oc$E_upr, vals))
        } else {
          mu  <- as.numeric(.emap_expect(oc$E_est, vals))
          lwr <- as.numeric(.emap_expect(oc$E_lwr, vals))
          upr <- as.numeric(.emap_expect(oc$E_upr, vals))
        }
        res <- list(mu = clamp_rj(mu), lwr = clamp_rj(lwr), upr = clamp_rj(upr),
                    ce = sum(fit_gam$edf, na.rm = TRUE), fit = fit_gam)
      } else {
        res <- na_curve()
      }
    } else {
      # If fam_cont was set to "ocat" and we are not using ocat for this item,
      # make sure we do not pass 'ocat' further downstream.
      if (is_ocat_family(fam_j)) fam_j <- stats::gaussian()

      use_beta <- isTRUE(inherits(fam_j, "family")) && identical(fam_j$family, "Beta regression")
      X_fit <- df_ok[, rel_lats, drop = FALSE]
      if (nrow(X_fit) < length(rel_lats) + 2L) {
        res <- na_curve()
      } else if (use_beta) {
        y_fit <- .sv01(.rescale_01(df_ok[[j]]))
        fit_gam <- .fit_gam_models(
          data    = cbind(y_resp = y_fit, X_fit),
          formula = fml,
          family  = fam_j,
          args    = gam_args_cont
        )
        pred_df <- .predict_gam_cols(dat = nd, fit = fit_gam,
                                     prefixes = c(".tmp_est_", ".tmp_lwr_", ".tmp_upr_"),
                                     suffix   = "", level = level)
        mu  <- to_original_scale(.clamp01(pred_df[[1L]]))
        lwr <- to_original_scale(.clamp01(pred_df[[2L]]))
        upr <- to_original_scale(.clamp01(pred_df[[3L]]))
        res <- list(mu = clamp_rj(mu), lwr = clamp_rj(lwr), upr = clamp_rj(upr),
                    ce = sum(fit_gam$edf, na.rm = TRUE), fit = fit_gam)
      } else {
        y_fit <- df_ok[[j]]
        fit_gam <- .fit_gam_models(
          data    = cbind(y_resp = y_fit, X_fit),
          formula = fml,
          family  = fam_j,
          args    = gam_args_cont
        )
        pred_df <- .predict_gam_cols(dat = nd, fit = fit_gam,
                                     prefixes = c(".tmp_est_", ".tmp_lwr_", ".tmp_upr_"),
                                     suffix   = "", level = level)
        res <- list(mu = pred_df[[1L]], lwr = pred_df[[2L]], upr = pred_df[[3L]],
                    ce = sum(fit_gam$edf, na.rm = TRUE), fit = fit_gam)
      }
    }
  } else if (is_ocat_any) {
    y_ord <- df_ok[[j]]
    if (!is.ordered(y_ord)) y_ord <- ordered(y_ord)
    y_fit <- as.integer(y_ord)
    X_fit <- df_ok[, rel_lats, drop = FALSE]
    binary_j <- length(unique(y_fit)) == 2L && is_ocat_family(fam_j)

    if (nrow(X_fit) >= length(rel_lats) + 2L && binary_j) {
      # Two observed categories: ocat cannot be fitted, use the logistic GAM.
      # Category values on the item's scale, as in ord_value_map.
      lev_vals <- suppressWarnings(as.numeric(levels(y_ord)))
      if (!all(is.finite(lev_vals))) lev_vals <- seq_len(nlevels(y_ord))
      bc <- .binary_gam_curve(y_code = y_fit, values = lev_vals, X = X_fit,
                              newdata = nd, formula = fml,
                              args = gam_args_ord, level = level)
      bin_vals <- bc$values
      res <- list(mu = clamp_rj(bc$mu), lwr = clamp_rj(bc$lwr), upr = clamp_rj(bc$upr),
                  ce = bc$ce, fit = bc$fit)
    } else if (nrow(X_fit) >= length(rel_lats) + 2L) {
      fam_use <- fam_j
      if (is_ocat_family(fam_j)) {
        Rj <- nlevels(y_ord)
        if (!is.finite(Rj) || Rj < 2L) stop(sprintf("ocat needs at least 2 categories for item '%s'", j))
        fam_use <- mgcv::ocat(link = "identity", R = Rj)
      }
      fit_gam <- .fit_gam_models(
        data    = cbind(y_resp = y_fit, X_fit),
        formula = fml,
        family  = fam_use,
        args    = gam_args_ord
      )
      oc <- .predict_ocat_ci_delta(fit_gam, newdata = nd, level = level)
      pr_mat <- try(suppressWarnings(stats::predict(fit_gam, newdata = nd, type = "response")), silent = TRUE)
      vals <- ord_value_map[[j]]
      if (is.matrix(pr_mat) && !is.null(vals) && ncol(pr_mat) == length(vals)) {
        mu  <- as.numeric(pr_mat %*% vals)
        lwr <- as.numeric(.emap_expect(oc$E_lwr, vals))
        upr <- as.numeric(.emap_expect(oc$E_upr, vals))
      } else if (is.null(vals)) {
        R <- length(fit_gam$family$getTheta(trans = TRUE)) + 1L
        to_original_from_scores <- function(E) {
          if (!is.finite(rj[1]) || !is.finite(rj[2]) || R <= 1L) return(E)
          rj[1] + (E - 1) * ((rj[2] - rj[1]) / (R - 1))
        }
        mu  <- to_original_from_scores(oc$E_est)
        lwr <- to_original_from_scores(oc$E_lwr)
        upr <- to_original_from_scores(oc$E_upr)
      } else {
        mu  <- .emap_expect(oc$E_est, vals)
        lwr <- .emap_expect(oc$E_lwr, vals)
        upr <- .emap_expect(oc$E_upr, vals)
      }
      res <- list(mu = clamp_rj(mu), lwr = clamp_rj(lwr), upr = clamp_rj(upr),
                  ce = sum(fit_gam$edf, na.rm = TRUE), fit = fit_gam)
    } else {
      res <- na_curve()
    }
  } else {
    y_fit <- .sv01(.rescale_01(df_ok[[j]]))
    X_fit <- df_ok[, rel_lats, drop = FALSE]
    if (nrow(X_fit) >= length(rel_lats) + 2L) {
      fit_gam <- .fit_gam_models(
        data    = cbind(y_resp = y_fit, X_fit),
        formula = fml,
        family  = fam_j,
        args    = gam_args_ord
      )
      pred_df <- .predict_gam_cols(dat = nd, fit = fit_gam,
                                   prefixes = c(".tmp_est_", ".tmp_lwr_", ".tmp_upr_"),
                                   suffix   = "", level = level)
      mu  <- to_original_scale(.clamp01(pred_df[[1L]]))
      lwr <- to_original_scale(.clamp01(pred_df[[2L]]))
      upr <- to_original_scale(.clamp01(pred_df[[3L]]))
      res <- list(mu = clamp_rj(mu), lwr = clamp_rj(lwr), upr = clamp_rj(upr),
                  ce = sum(fit_gam$edf, na.rm = TRUE), fit = fit_gam)
    } else {
      res <- na_curve()
    }
  }

  fit_gam <- res$fit
  grid <- NULL
  if (!is.null(fit_gam) && length(task$grid)) {
    grid <- lapply(task$grid, function(gk) {
      p <- .item_data_grid_predict(fit_gam, gk$nd, j = j, bin_vals = bin_vals, spec = spec)
      list(k = gk$k, rows = gk$rows, est = p$est, lwr = p$lwr, upr = p$upr)
    })
  }

  list(d = task$d, g = task$g, j = j,
       mu = as.numeric(res$mu), lwr = as.numeric(res$lwr), upr = as.numeric(res$upr),
       ce = res$ce, sep = .gam_separation(fit_gam), bin_vals = bin_vals, grid = grid)
}

#' Empirical curve of a fitted GAM on rows of the latent grid
#'
#' @param fit_gj Fitted GAM of item `j`.
#' @param nd_pred Grid values of the latent variables of the GAM.
#' @param bin_vals Category values of a logistic GAM (two categories), or
#'   `NULL`.
#' @return `list(est, lwr, upr)`.
#' @noRd
#' @keywords internal
.item_data_grid_predict <- function(fit_gj, nd_pred, j, bin_vals, spec) {
  level <- spec$level
  fam_j <- if (j %in% spec$ov_cont) spec$fam_cont else spec$fam_ord
  use_beta <- isTRUE(inherits(fam_j, "family")) && identical(fam_j$family, "Beta regression")
  # mgcv::ocat() provides getTheta(); relying on fam$family string is brittle
  fam <- fit_gj$family
  is_ocat_fit <- isTRUE(inherits(fam, "family")) && is.function(fam$getTheta)

  if (!is.null(bin_vals)) {
    # Two-category item fitted with the logistic GAM
    pred_df <- .predict_binary_cols(dat = nd_pred, fit = fit_gj, values = bin_vals,
                                    prefixes = c("est", "lwr", "upr"), suffix = "",
                                    level = level)
    return(list(est = pred_df[[1L]], lwr = pred_df[[2L]], upr = pred_df[[3L]]))
  }
  if (is_ocat_fit) {
    oc <- .predict_ocat_ci_delta(fit_gj, newdata = nd_pred, level = level)
    pr_mat <- try(suppressWarnings(stats::predict(fit_gj, newdata = nd_pred, type = "response")), silent = TRUE)
    vals <- spec$ord_value_map[[j]]
    if (is.matrix(pr_mat) && !is.null(vals) && ncol(pr_mat) == length(vals)) {
      return(list(est = as.numeric(pr_mat %*% vals),
                  lwr = .emap_expect(oc$E_lwr, vals),
                  upr = .emap_expect(oc$E_upr, vals)))
    }
    if (is.null(vals)) {
      R  <- length(fit_gj$family$getTheta(trans = TRUE)) + 1L
      rj <- spec$rng_by_item[[j]]
      to_original_from_scores <- function(E) {
        if (!is.finite(rj[1]) || !is.finite(rj[2]) || R <= 1L) return(E)
        rj[1] + (E - 1) * ((rj[2] - rj[1]) / (R - 1))
      }
      return(list(est = to_original_from_scores(oc$E_est),
                  lwr = to_original_from_scores(oc$E_lwr),
                  upr = to_original_from_scores(oc$E_upr)))
    }
    return(list(est = .emap_expect(oc$E_est, vals),
                lwr = .emap_expect(oc$E_lwr, vals),
                upr = .emap_expect(oc$E_upr, vals)))
  }
  pred_df <- .predict_gam_cols(dat = nd_pred, fit = fit_gj,
                               prefixes = c("est", "lwr", "upr"), suffix = "",
                               level = level)
  est <- pred_df[[1L]]; lwr <- pred_df[[2L]]; upr <- pred_df[[3L]]
  if ((j %in% spec$ov_ord && !spec$is_ocat_any) || use_beta) {
    rj <- spec$rng_by_item[[j]]
    to_original_scale <- function(p01) { d <- rj[2] - rj[1]; p01 * d + rj[1] }
    est <- pmin(rj[2], pmax(rj[1], to_original_scale(.clamp01(est))))
    lwr <- pmin(rj[2], pmax(rj[1], to_original_scale(.clamp01(lwr))))
    upr <- pmin(rj[2], pmax(rj[1], to_original_scale(.clamp01(upr))))
  }
  list(est = est, lwr = lwr, upr = upr)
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
#' order group, item, latent variable.
#' @noRd
#' @keywords internal
.item_data_write_grid <- function(new_data, results, ov_all, n_groups) {
  find_res <- .item_data_result_index(results)
  n <- nrow(new_data)
  new_cols <- list()
  for (g in seq_len(n_groups)) {
    for (j in ov_all) {
      res <- find_res(1L, g, j)
      if (is.null(res) || is.null(res$grid)) next
      for (gk in res$grid) {
        for (s in c("est", "lwr", "upr")) {
          cn <- paste0("e_", s, "_", j, "_", gk$k)
          if (is.null(new_cols[[cn]])) new_cols[[cn]] <- rep(NA_real_, n)
          new_cols[[cn]][gk$rows] <- gk[[s]]
        }
      }
    }
  }
  for (cn in names(new_cols)) new_data[[cn]] <- new_cols[[cn]]
  new_data
}
