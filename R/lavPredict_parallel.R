#' Fast & robust parallel wrapper for lavaan::lavPredict()
#'
#' Parallel, ordinal-aware, and mixed-safe implementation of `lavaan::lavPredict()`.
#'
#' ## Model-type behavior
#' - **Purely ordinal models:**
#'   Optionally reduces duplicated work via `dplyr::distinct()` on full rows.
#'   Prepends “all-categories” dummy rows per group to stabilize chunk predictions.
#'
#' - **Mixed models (ordinal + continuous):**
#'   No deduplication (predictions depend on continuous values).
#'   Additionally prepends “variance-insurance” dummy rows to ensure non-zero variance
#'   of all continuous variables within each group.
#'
#' ## Robust extreme-score handling
#' If `correct_extremes = TRUE`, only flagged rows are re-scored using a fallback method.
#' The flagging rule is controlled by `extreme_rule`:
#'
#' * `"auto"` (default): per-latent mixed metric — uses `"z_by_se"` where SE columns exist
#'   for that latent, otherwise robust `"mad"`. A row is flagged if **any** latent exceeds
#'   the threshold; the maximum across latents is used.
#' * `"z_by_se"`: flags rows where `abs(FS) / pmax(SE, eps) > extreme_k` for any latent.
#' * `"mad"`: robust Z: `abs(FS - median)/(1.4826 × MAD) > extreme_k`.
#' * `"abs"`: simple absolute threshold: `abs(FS) > extreme_k`.
#'
#' Whatever the rule, a row is also flagged when its ML score of any latent
#' variable is not finite (`NA`, `NaN`, `Inf` or `-Inf`). lavaan returns such
#' scores for response patterns in which every indicator of a factor is in its
#' lowest or highest category. Their `.fs_metric` is `Inf`. Rows with all
#' indicators missing are not re-scored.
#'
#' Flagged rows are re-scored with `lavaan::lavPredict(method = "EBM")`
#' (empirical Bayes modal estimates; `fallback_method`).
#'
#' If `flag_column = TRUE`, a logical column `.fs_corrected` marks corrected rows.
#' If `diagnostics = TRUE`, columns `.fs_rule` and `.fs_metric` are attached and an
#' attribute `fs_n_corrected` is added.  The internal `"mixed"` rule is always
#' reported as `"auto"` for user clarity.
#'
#' ## Parallel processing
#' Only models with ordinal indicators are scored in parallel (in row chunks,
#' one per worker); continuous-only models need a single `lavaan::lavPredict()`
#' call. The backend is chosen by `plan`:
#'
#' * `"auto"` (default): if you have set a parallel plan with
#'   [future::plan()] (for example `future::plan(future::multisession, workers = 4)`),
#'   it is used as is and lavDiag starts no workers of its own. Otherwise
#'   lavDiag uses `"multisession"` for the duration of the call and then
#'   restores the previous plan. lavDiag cannot tell an explicit
#'   `future::plan(future::sequential)` from the default sequential plan, so
#'   to run sequentially use `plan = "sequential"`. If `workers` is given,
#'   `"auto"` means `"multisession"` with that many workers.
#' * `"multisession"`, `"multicore"`: local workers, see `workers`.
#' * `"sequential"`: no parallel processing.
#'
#' The number of local workers never exceeds [parallelly::availableCores()],
#' which respects the CPU limits of the R session (`mc.cores`, `MC_CORES`,
#' job schedulers such as Slurm, cgroups). With one worker the model is scored
#' sequentially.
#'
#' @param fit lavaan model object.
#' @param workers Optional integer; number of local parallel workers. The
#'   default `NULL` uses `parallelly::availableCores(omit = 1)`, one less than
#'   the CPU cores available to the R session (at least 1). Larger values than
#'   [parallelly::availableCores()] are reduced to it with a warning. See
#'   *Parallel processing*.
#' @param plan One of `"auto"`, `"multisession"`, `"multicore"`, `"sequential"`.
#'   See *Parallel processing*.
#' @param chunk_size Optional integer; number of rows per chunk (default computed adaptively).
#' @param return_type `"list"` or `"data"`; determines multi-group return format.
#' @param progress Logical; show `furrr` progress bar.
#' @param se Logical; if `TRUE` and model is continuous-only, attach standard-error
#'   columns for factor scores.
#' @param prefix_se_fs Character; prefix for SE columns (default = `".se_"`).
#' @param distinct One of `"never"`, `"auto"`, `"always"`; controls use of `distinct()`
#'   to shrink duplicated rows.
#' @param distinct_threshold Numeric; when `distinct = "auto"`, apply `distinct()`
#'   only if `nrow(data) >= distinct_threshold` (default = 5e4). Ignored for mixed models.
#' @param method Character; estimation method passed to `lavaan::lavPredict()`
#'   (e.g., `"ml"`, `"regression"`, `"EBM"`).
#' @param transform Logical (default `FALSE`). If `TRUE` and factor scores are
#'   returned (no `type` other than `"lv"` in `...`), the final scores (after any
#'   extreme-score correction) are linearly transformed within each group so that
#'   their sample means and covariance matrix equal the model-implied latent means
#'   and covariances (`lavInspect(fit, "mean.lv")`, `lavInspect(fit, "cov.lv")`).
#'   This serves the same purpose as `transform = TRUE` in `lavaan::lavPredict()`,
#'   but lavDiag applies it after prediction (using Cholesky factors of both
#'   covariance matrices), also for ordinal models; `lavaan::lavPredict()` itself is
#'   always called with `transform = FALSE`. If a covariance matrix is not positive
#'   definite, the scores are left unchanged. SE columns are not transformed.
#' @param correct_extremes Logical; if `TRUE`, re-score only flagged rows via `fallback_method`:
#'   rows with extreme or non-finite ML scores (see Details).
#'   Applies only to models with ordinal indicators and `method = "ml"`.
#' @param extreme_rule One of `"auto"`, `"abs"`, `"z_by_se"`, `"mad"`.  See details above.
#' @param extreme_by One of `"auto"`, `"group"`, `"global"`.  If `"group"`, thresholds
#'   are computed within groups.
#' @param extreme_k Numeric; rule-dependent threshold (default = 4).
#' @param extreme_eps Small numeric to guard division by zero in z-scores (default = 1e-8).
#' @param fallback_method Character; method of `lavaan::lavPredict()` for
#'   re-scoring flagged rows. Only `"EBM"` (the default) is supported. `"EMB"`,
#'   the first element of the former default `c("EMB", "EBM")`, is not a lavaan
#'   method; it is accepted with a deprecation warning and replaced by `"EBM"`.
#' @param flag_column Logical; if `TRUE`, add column `.fs_corrected` marking corrected rows.
#' @param diagnostics Logical; if `TRUE`, attach diagnostic columns and attribute `fs_n_corrected`.
#' @param ... Additional arguments passed to `lavaan::lavPredict()`.
#'
#' @return
#' A tibble (single-group) or a list/tibble (multi-group, depending on `return_type`),
#' containing the observed indicators, predicted factor scores and optionally SEs
#' and diagnostics. Ordinal indicators keep the numeric codes of the data the
#' model was fitted to (e.g. 0, 1, 2 for items coded from 0), although lavaan
#' stores them as 1, ..., K; items whose categories have non-numeric labels
#' (e.g. an ordered factor with levels `"low"`, `"mid"`, `"high"`) are numbered
#' 1, ..., K. The values used are in `model_info(fit)$ov_ordinal_scores`.
#'
#' @examples
#' \donttest{
#' # Convert selected indicators to ordinal
#' ord_items <- paste0("x", 1:9)
#' HS_ord <- lavaan::HolzingerSwineford1939
#' for (v in ord_items) {
#'   q <- stats::quantile(HS_ord[[v]], probs = seq(0, 1, length.out = 6), na.rm = TRUE)
#'   q <- unique(q)  # guard against duplicate cut points
#'   HS_ord[[v]] <- as.ordered(cut(HS_ord[[v]], breaks = q, include.lowest = TRUE))
#' }
#'
#' HS.model <- '
#'   visual  =~ x1 + x2 + x3
#'   textual =~ x4 + x5 + x6
#'   speed   =~ x7 + x8 + x9
#' '
#'
#' # Fit ordinal CFA model
#' fit_ord <- lavaan::cfa(
#'   HS.model,
#'   data             = HS_ord,
#'   ordered          = ord_items,
#'   estimator        = "WLSMV",
#'   parameterization = "delta",
#'   meanstructure    = TRUE
#' )
#'
#' # Parallel prediction with automatic extreme-score handling
#' lavPredict_parallel(fit_ord, correct_extremes = TRUE)
#' }
#' @export
lavPredict_parallel <- function(fit,
                                transform          = FALSE,
                                method             = "ml",
                                correct_extremes   = TRUE,
                                extreme_rule       = c("auto","abs","z_by_se","mad"),
                                extreme_by         = c("auto","group","global"),
                                extreme_k          = 4,
                                extreme_eps        = 1e-8,
                                fallback_method    = "EBM",
                                flag_column        = FALSE,
                                diagnostics        = FALSE,
                                workers            = NULL,
                                plan               = c("auto","multisession","multicore","sequential"),
                                chunk_size         = NULL,
                                return_type        = c("list","data"),
                                progress           = FALSE,
                                se                 = FALSE,
                                prefix_se_fs       = ".se_",
                                distinct           = c("never","auto","always"),
                                distinct_threshold = 5e4,
                                ...
) {
  # lavaan has no method "EMB": the former default c("EMB", "EBM") always ended
  # up with "EBM" after a failed call
  if (is.character(fallback_method) && length(fallback_method) >= 1L &&
      identical(toupper(fallback_method[1L]), "EMB")) {
    warning("`fallback_method = \"EMB\"` is deprecated: lavaan has no method \"EMB\". ",
            "Using \"EBM\".", call. = FALSE)
    fallback_method <- "EBM"
  }
  fallback_method <- match.arg(fallback_method, "EBM")
  extreme_rule    <- match.arg(extreme_rule)
  extreme_by      <- match.arg(extreme_by)

  .assert_lavaan_fit(fit)
  plan        <- match.arg(plan)
  return_type <- match.arg(return_type)
  distinct    <- match.arg(distinct)

  info     <- model_info(fit)
  ov_all   <- info$observed_variables
  ov_ord   <- info$ov_ordinal
  ov_cont  <- info$ov_continuous
  is_mg    <- isTRUE(info$n_groups > 1L)
  gvar     <- info$group_var %||% ".group"
  has_ord  <- length(ov_ord)  > 0L
  has_cont <- length(ov_cont) > 0L

  if (!is_mg) {
    dat_original <- tibble::as_tibble(lavaan::lavInspect(fit, "data"))
  } else {
    dat_original <- lavaan::lavInspect(fit, "data") |>
      purrr::map(tibble::as_tibble) |>
      dplyr::bind_rows(.id = gvar)
  }

  ov_ord <- ov_ord[ov_ord %in% names(dat_original)]

  # Capture ... once and prevent duplicates of reserved arguments
  dots <- rlang::dots_list(...)
  if ("transform" %in% names(dots)) {
    warning("Argument 'transform' should be supplied via lavPredict_parallel(transform=...). Ignoring duplicate 'transform' in ...")
    dots$transform <- NULL
  }

  # For ordinal models, lavaan may ignore transform=TRUE (or it may have no effect
  # due to identification). If requested and we are returning LV scores, apply a
  # post-hoc moment-matching transform per group.
  type_arg <- if ("type" %in% names(dots)) as.character(dots$type) else "lv"

  # Category values of the ordinal items; lavaan's data hold the codes 1..K,
  # which are kept for all lavPredict() calls and replaced only in the output.
  # With type = "ov" or "yhat", the columns named after the items hold
  # lavaan's predictions instead of the data and are left as they are.
  ord_scores <- if (identical(tolower(type_arg), "lv")) .ordinal_scores(fit, info)[ov_ord] else list()

  .transform_scores <- function(fs_mat, mu_target, Sig_target) {
    fs_mat <- as.matrix(fs_mat)
    k <- ncol(fs_mat)
    if (!k) return(fs_mat)

    mu_s <- colMeans(fs_mat, na.rm = TRUE)
    C <- stats::cov(fs_mat, use = "pairwise.complete.obs")

    if (k == 1L) {
      sd_s <- sqrt(as.numeric(C))
      sd_t <- sqrt(as.numeric(Sig_target))
      if (!is.finite(sd_s) || sd_s <= 0 || !is.finite(sd_t) || sd_t <= 0) return(fs_mat)
      z <- (fs_mat - mu_s) / sd_s
      out <- z * sd_t + as.numeric(mu_target)
      colnames(out) <- colnames(fs_mat)
      return(out)
    }

    U <- tryCatch(chol(C), error = function(e) NULL)
    V <- tryCatch(chol(Sig_target), error = function(e) NULL)
    if (is.null(U) || is.null(V)) return(fs_mat)

    z <- sweep(fs_mat, 2, mu_s, "-") %*% solve(U)
    out <- z %*% V
    out <- sweep(out, 2, as.numeric(mu_target), "+")
    colnames(out) <- colnames(fs_mat)
    out
  }

  .maybe_transform_out <- function(out_tbl) {
    if (!isTRUE(transform) || !identical(type_arg, "lv")) return(out_tbl)

    lv_cols <- intersect(
      tryCatch(lavaan::lavNames(fit, type = "lv"), error = function(e) character()),
      names(out_tbl)
    )
    if (!length(lv_cols)) return(out_tbl)

    mu_lv  <- tryCatch(lavaan::lavInspect(fit, "mean.lv"), error = function(e) NULL)
    Sig_lv <- tryCatch(lavaan::lavInspect(fit, "cov.lv"),  error = function(e) NULL)
    if (is.null(mu_lv) || is.null(Sig_lv)) return(out_tbl)

    if (isTRUE(is_mg) && gvar %in% names(out_tbl) && is.list(mu_lv) && is.list(Sig_lv)) {
      out_tbl <- out_tbl |>
        dplyr::group_by(.data[[gvar]]) |>
        dplyr::group_modify(function(df_g, key) {
          gl  <- as.character(key[[gvar]][1])
          mu_t  <- mu_lv[[gl]]
          Sig_t <- Sig_lv[[gl]]
          if (is.null(mu_t) || is.null(Sig_t)) return(df_g)

          mu_t  <- mu_t[lv_cols]
          Sig_t <- as.matrix(Sig_t)[lv_cols, lv_cols, drop = FALSE]
          df_g[lv_cols] <- .transform_scores(df_g[lv_cols], mu_t, Sig_t)
          df_g
        }) |>
        dplyr::ungroup()
      return(out_tbl)
    }

    mu_t  <- if (is.list(mu_lv)) mu_lv[[1]] else mu_lv
    Sig_t <- if (is.list(Sig_lv)) Sig_lv[[1]] else Sig_lv
    mu_t  <- mu_t[lv_cols]
    Sig_t <- as.matrix(Sig_t)[lv_cols, lv_cols, drop = FALSE]
    out_tbl[lv_cols] <- .transform_scores(out_tbl[lv_cols], mu_t, Sig_t)
    out_tbl
  }

  # Only models with ordinal items are scored in parallel. The plan (and with it
  # the number of workers) is resolved once here; one worker means one
  # lavPredict() call in this process.
  n_workers <- 1L
  if (has_ord) {
    reset_plan <- .set_future_plan(plan = plan, workers = workers)
    on.exit(reset_plan(), add = TRUE)
    n_workers <- future::nbrOfWorkers()
  }

  if (!has_ord || n_workers <= 1L) {
    args_base <- list(
      object      = fit,
      newdata     = dat_original,
      append.data = TRUE,
      assemble    = TRUE,
      method      = method,
      transform   = FALSE
    )
    if (is_mg) args_base$drop.list.single.group <- FALSE
    args_base <- c(args_base, dots)
    base <- do.call(lavaan::lavPredict, args_base)
    out  <- tibble::as_tibble(base)
    if (has_ord) {
      # Same layout as the chunked path below (the usual path for these models):
      # observed data first, as plain vectors (lavPredict() returns them with a
      # dimensionless "lavaan.matrix" class, which breaks unique()), then the
      # factor scores.
      obs_cols <- intersect(names(dat_original), names(out))
      out[obs_cols] <- lapply(out[obs_cols], as.vector)
      out <- dplyr::relocate(out, dplyr::all_of(obs_cols))
    }



    if (isTRUE(se)) {
      lv_names <- tryCatch(lavaan::lavNames(fit, type = "lv"), error = function(e) character())
      se_attr  <- tryCatch(attr(base, "se"), error = function(e) NULL)
      if (is.null(se_attr)) {
        args_se <- list(object = fit, newdata = dat_original, append.data = FALSE, assemble = TRUE, se = TRUE,
                        transform   = FALSE)
        if (is_mg) args_se$drop.list.single.group <- FALSE
        args_se <- c(args_se, dots)
        base_se <- tryCatch(do.call(lavaan::lavPredict, args_se), error = function(e) NULL)
        se_attr <- if (!is.null(base_se)) attr(base_se, "se") else NULL
      }
      if (!is.null(se_attr)) {
        if (is.list(se_attr)) {
          if (isTRUE(is_mg) && gvar %in% names(out)) {
            lev <- intersect(names(se_attr), as.character(out[[gvar]]))
            lev <- levels(factor(out[[gvar]], levels = lev))
            mats <- lapply(lev, function(gl) {
              mm <- se_attr[[gl]]
              if (is.null(mm)) return(NULL)
              as.matrix(mm)
            })
            ok <- !vapply(mats, is.null, logical(1))
            lev <- lev[ok]
            mats <- mats[ok]
            se_mat <- do.call(rbind, mats)
            grp_fac <- factor(out[[gvar]], levels = lev)
            cnt <- as.integer(table(grp_fac)); G <- length(cnt)
            if (nrow(se_mat) == G) {
              idx_rep <- rep(seq_len(G), times = cnt)
              se_mat  <- se_mat[idx_rep, , drop = FALSE]
            }
          } else {
            se_mat <- do.call(rbind, lapply(se_attr, function(x) as.matrix(x)))
          }
        } else {
          se_mat <- as.matrix(se_attr)
        }
        lv_pred_cols <- intersect(lv_names, colnames(out))
        if (length(lv_pred_cols)) {
          if (!is.null(se_mat)) {
            if (is.null(colnames(se_mat))) {
              if (ncol(se_mat) == length(lv_pred_cols)) colnames(se_mat) <- lv_pred_cols
              else colnames(se_mat) <- lv_pred_cols[seq_len(ncol(se_mat))]
            }
            n_out <- nrow(out); n_se <- nrow(se_mat)
            if (!identical(n_se, n_out)) {
              if (isTRUE(is_mg) && gvar %in% names(out)) {
                lev2 <- intersect(names(se_attr), as.character(out[[gvar]]))
                lev2 <- levels(factor(out[[gvar]], levels = lev2))
                grp_fac2 <- factor(out[[gvar]], levels = lev2)
                cnt2 <- as.integer(table(grp_fac2)); G2 <- length(cnt2)
                if (n_se == G2) {
                  idx_rep2 <- rep(seq_len(G2), times = cnt2)
                  se_mat   <- se_mat[idx_rep2, , drop = FALSE]
                  n_se     <- nrow(se_mat)
                }
              }
              # if (!identical(n_se, n_out)) {
              #   warning("SE matrix has unexpected number of rows (", n_se, "; expected ", n_out, "); skipping SE attachment.")
              #  se_mat <- NULL
              #}
            }
            if (!is.null(se_mat)) {
              keep <- intersect(colnames(se_mat), lv_pred_cols)
              if (length(keep)) {
                se_df <- as.data.frame(se_mat[, keep, drop = FALSE])
                names(se_df) <- paste0(prefix_se_fs, names(se_df))
                out <- dplyr::bind_cols(out, se_df)
              }
            }
          }
        }
      } else if (has_ord) {
        warning("SE not available from lavaan for ordinal models (ignored).")
      }
    }

    out <- (function(out_in) {
      if (!isTRUE(correct_extremes) || !has_ord || !identical(tolower(method), "ml")) return(out_in)
      lv_cols <- intersect(tryCatch(lavaan::lavNames(fit, type = "lv"), error = function(e) character()), names(out_in))
      if (!length(lv_cols)) return(out_in)

      res_m <- .metric_extreme(out_in, lv_cols, extreme_rule, extreme_k, extreme_eps, prefix_se_fs, by = extreme_by, gvar = gvar, is_mg = is_mg)
      # also flags rows with non-finite ML scores (NA metric otherwise)
      res_f <- .flag_extremes(out_in, lv_cols, intersect(ov_all, names(out_in)), res_m$metric, extreme_k)
      flag  <- res_f$flag
      if (diagnostics) {
        out_in$.fs_rule   <- if (identical(res_m$rule, "mixed")) "auto" else res_m$rule
        out_in$.fs_metric <- res_f$metric
      }
      if (!any(flag)) {
        if (diagnostics) attr(out_in, "fs_n_corrected") <- 0L
        return(out_in)
      }

      sub_df <- dat_original[flag, , drop = FALSE]
      sub_df$.ix <- seq_len(nrow(sub_df))

      dummy_ord  <- .create_allcat_dummy(dat_original, ov_ord, group_var = if (is_mg) gvar else NULL)
      dummy_cont <- .create_continuous_variance_dummy(dat_original, ov_cont, group_var = if (is_mg) gvar else NULL)
      dummy <- dplyr::bind_rows(dummy_ord, dummy_cont) |> dplyr::distinct()
      missing_cols <- setdiff(names(sub_df), names(dummy));
      if (length(missing_cols)) dummy <- .add_missing_cols_typed(dummy, sub_df, missing_cols)
      dummy <- dummy[, names(sub_df), drop = FALSE]; dummy$.ix <- NA_integer_
      nd <- dplyr::bind_rows(dummy, sub_df)

      try_methods <- fallback_method
      pred_ok <- NULL; last_err <- NULL
      for (mth in try_methods) {
        args_f <- list(object = fit, newdata = nd, append.data = TRUE, assemble = TRUE, method = mth,
                       transform = FALSE)
        if (is_mg) args_f$drop.list.single.group <- FALSE
        args_f <- c(args_f, dots)
        pred_ok <- tryCatch(
          suppressWarnings(do.call(lavaan::lavPredict, args_f)),
          error = function(e) { last_err <<- e; NULL }
        )
        if (!is.null(pred_ok)) break
      }
      if (is.null(pred_ok)) {
        wmsg <- if (!is.null(last_err)) conditionMessage(last_err) else "unknown error"
        warning("Extreme-correction failed (", wmsg, "); keeping ML scores.")
        if (diagnostics) attr(out_in, "fs_n_corrected") <- 0L
        return(out_in)
      }
      pred_ok <- tibble::as_tibble(pred_ok)
      pred_ok$.ix <- nd$.ix
      pred_ok <- pred_ok[!is.na(pred_ok$.ix), , drop = FALSE]
      pred_ok <- pred_ok[order(pred_ok$.ix), , drop = FALSE]

      keep_lv <- intersect(lv_cols, names(pred_ok))
      if (length(keep_lv)) {
        if (isTRUE(flag_column)) {
          out_in$.fs_corrected <- FALSE
          out_in$.fs_corrected[flag] <- TRUE
        }
        out_in[flag, keep_lv] <- pred_ok[, keep_lv, drop = FALSE]
      }
      if (diagnostics) attr(out_in, "fs_n_corrected") <- sum(flag)
      out_in
    })(out)

    # Post-hoc transform on final LV scores (after any extreme-score correction), if requested
    out <- .maybe_transform_out(out)

    # Ordinal items: lavaan's codes 1..K back to the item's category values
    out <- .ordinal_codes_to_scores(out, ord_scores)

    if (!is_mg) return(out)
    if (return_type == "data") return(out)
    grp <- out[[gvar]]; out[[gvar]] <- NULL
    return(split(out, grp))
  }

  if (isTRUE(se)) {
    warning("`se=TRUE` is only supported for continuous-only models; ignoring for ordinal/mixed models.")
  }

  use_distinct <- switch(distinct,
                         "always" = TRUE,
                         "never"  = FALSE,
                         "auto"   = (nrow(dat_original) >= distinct_threshold))
  if (has_cont) use_distinct <- FALSE

  dat_driver <- if (use_distinct) dplyr::distinct(dat_original) else dat_original

  dat_driver$.ix <- seq_len(nrow(dat_driver))

  dummy_ord  <- .create_allcat_dummy(dat_original, ov_ord, group_var = if (is_mg) gvar else NULL)
  dummy_cont <- .create_continuous_variance_dummy(dat_original, ov_cont, group_var = if (is_mg) gvar else NULL)

  dummy <- dplyr::bind_rows(dummy_ord, dummy_cont) |> dplyr::distinct()

  missing_cols <- setdiff(names(dat_driver), names(dummy));
  if (length(missing_cols)) dummy <- .add_missing_cols_typed(dummy, dat_driver, missing_cols)
  dummy <- dummy[, names(dat_driver), drop = FALSE]
  dummy$.ix <- NA_integer_

  n_rows <- nrow(dat_driver)
  if (n_rows == 0L) return(.ordinal_codes_to_scores(dat_original, ord_scores))
  if (is.null(chunk_size)) {
    n_chunks   <- max(1L, min(n_workers, n_rows))
    chunk_size <- ceiling(n_rows / n_chunks)
  }
  idx <- split(seq_len(n_rows), ceiling(seq_along(seq_len(n_rows)) / chunk_size))
  chunked <- lapply(idx, function(ix) dat_driver[ix, , drop = FALSE])

  if (nrow(dummy) > 0L) {
    chunked <- lapply(chunked, function(x) dplyr::bind_rows(dummy, x))
  }

  fopts <- list(append.data = TRUE, assemble = TRUE, method = method,
                transform   = FALSE)
  if (is_mg) fopts$drop.list.single.group <- FALSE

  pred_fun <- function(df_chunk) {
    pred <- do.call(lavaan::lavPredict, c(list(object = fit, newdata = df_chunk), fopts, dots))
    pred <- tibble::as_tibble(pred)
    pred$.ix <- df_chunk$.ix
    pred
  }

  out_list <- base::suppressWarnings(
    furrr::future_map(
      chunked,
      pred_fun,
      .progress = progress,
      .options  = furrr::furrr_options(
        seed     = TRUE,
        packages = c("lavaan","stats","dplyr","tibble"),
        globals  = TRUE
      )
    )
  )

  drop_dummy <- function(df) df[!is.na(df$.ix), , drop = FALSE]
  out_list <- lapply(out_list, drop_dummy)

  out_all <- tibble::as_tibble(do.call(vctrs::vec_rbind, out_list))

  if (use_distinct) {
    key_cols <- setdiff(names(dat_driver), ".ix")
    if (!length(key_cols)) stop("lavPredict_parallel: no key columns.", call. = FALSE)

    group_id_driver <- vctrs::vec_group_id(dat_driver[, key_cols, drop = FALSE])
    group_id_orig   <- vctrs::vec_group_id(dat_original[, key_cols, drop = FALSE])

    map_tbl <- tibble::tibble(.key = group_id_driver, .ix = dat_driver$.ix)
    map_tbl <- dplyr::distinct(map_tbl)   # columns .key and .ix only

    idx <- match(group_id_orig, map_tbl$.key)
    if (anyNA(idx)) stop("lavPredict_parallel: cannot map original rows to driver uniques.", call. = FALSE)
    ix_match <- map_tbl$.ix[idx]

    ord_ix <- match(ix_match, out_all$.ix)
    if (anyNA(ord_ix)) stop("lavPredict_parallel: prediction rows missing for mapped indices.", call. = FALSE)

    pred_cols <- setdiff(names(out_all), names(dat_driver))
    pred_mat  <- out_all[ord_ix, pred_cols, drop = FALSE]

    out_joined <- dplyr::bind_cols(dat_original, pred_mat)
  } else {
    ord_ix <- order(out_all$.ix)
    out_all <- out_all[ord_ix, , drop = FALSE]

    if (nrow(out_all) != nrow(dat_driver)) {
      stop("lavPredict_parallel: row count mismatch after dropping dummy rows.", call. = FALSE)
    }
    if (!identical(out_all$.ix, dat_driver$.ix)) {
      m <- match(dat_driver$.ix, out_all$.ix)
      if (anyNA(m)) stop("lavPredict_parallel: cannot align predictions to driver rows.", call. = FALSE)
      out_all <- out_all[m, , drop = FALSE]
    }

    pred_cols <- setdiff(names(out_all), names(dat_driver))
    pred_mat  <- out_all[, pred_cols, drop = FALSE]

    same_shape <- identical(nrow(dat_driver), nrow(dat_original)) &&
      identical(setdiff(names(dat_driver), ".ix"), names(dat_original))
    if (same_shape) {
      out_joined <- dplyr::bind_cols(dat_original, pred_mat)
    } else {
      base <- dat_driver
      out_all2 <- dplyr::bind_cols(base, pred_mat)
      out_joined <- dplyr::bind_cols(dat_original, tibble::tibble(.ix = seq_len(nrow(dat_original)))) |>
        dplyr::left_join(out_all2[, c(".ix", names(pred_mat)), drop = FALSE], by = ".ix") |>
        dplyr::select(-tidyselect::all_of(".ix"))
    }
  }

  out_joined <- (function(out_in){
    if (!isTRUE(correct_extremes) || !has_ord || !identical(tolower(method), "ml")) return(out_in)
    lv_cols <- intersect(tryCatch(lavaan::lavNames(fit, type = "lv"), error = function(e) character()), names(out_in))
    if (!length(lv_cols)) return(out_in)

    res_m <- .metric_extreme(out_in, lv_cols, extreme_rule, extreme_k, extreme_eps, prefix_se_fs, by = extreme_by, gvar = gvar, is_mg = is_mg)
    # also flags rows with non-finite ML scores (NA metric otherwise)
    res_f <- .flag_extremes(out_in, lv_cols, intersect(ov_all, names(out_in)), res_m$metric, extreme_k)
    flag  <- res_f$flag
    if (diagnostics) {
      out_in$.fs_rule   <- if (identical(res_m$rule, "mixed")) "auto" else res_m$rule
      out_in$.fs_metric <- res_f$metric
    }
    if (!any(flag)) {
      if (diagnostics) attr(out_in, "fs_n_corrected") <- 0L
      return(out_in)
    }

    sub_df <- dat_original[flag, , drop = FALSE]
    sub_df$.ix <- seq_len(nrow(sub_df))

    dummy_ord  <- .create_allcat_dummy(dat_original, ov_ord, group_var = if (is_mg) gvar else NULL)
    dummy_cont <- .create_continuous_variance_dummy(dat_original, ov_cont, group_var = if (is_mg) gvar else NULL)
    dummy <- dplyr::bind_rows(dummy_ord, dummy_cont) |> dplyr::distinct()
    missing_cols <- setdiff(names(sub_df), names(dummy));
    if (length(missing_cols)) dummy <- .add_missing_cols_typed(dummy, sub_df, missing_cols)
    dummy <- dummy[, names(sub_df), drop = FALSE]; dummy$.ix <- NA_integer_
    nd <- dplyr::bind_rows(dummy, sub_df)

    try_methods <- fallback_method
    pred_ok <- NULL; last_err <- NULL
    for (mth in try_methods) {
      args_f <- list(object = fit, newdata = nd, append.data = TRUE, assemble = TRUE, method = mth,
                     transform   = FALSE)
      if (is_mg) args_f$drop.list.single.group <- FALSE
      args_f <- c(args_f, dots)
      pred_ok <- tryCatch(
        suppressWarnings(do.call(lavaan::lavPredict, args_f)),
        error = function(e) { last_err <<- e; NULL }
      )
      if (!is.null(pred_ok)) break
    }
    if (is.null(pred_ok)) {
      wmsg <- if (!is.null(last_err)) conditionMessage(last_err) else "unknown error"
      warning("Extreme-correction failed (", wmsg, "); keeping ML scores.")
      if (diagnostics) attr(out_in, "fs_n_corrected") <- 0L
      return(out_in)
    }
    pred_ok <- tibble::as_tibble(pred_ok)
    pred_ok$.ix <- nd$.ix
    pred_ok <- pred_ok[!is.na(pred_ok$.ix), , drop = FALSE]
    pred_ok <- pred_ok[order(pred_ok$.ix), , drop = FALSE]
    keep_lv <- intersect(lv_cols, names(pred_ok))
    if (length(keep_lv)) {
      if (isTRUE(flag_column)) {
        out_in$.fs_corrected <- FALSE
        out_in$.fs_corrected[flag] <- TRUE
      }
      out_in[flag, keep_lv] <- pred_ok[, keep_lv, drop = FALSE]
    }
    if (diagnostics) attr(out_in, "fs_n_corrected") <- sum(flag)
    out_in
  })(out_joined)

  # Post-hoc transform on final LV scores (after any extreme-score correction), if requested
  out_joined <- .maybe_transform_out(out_joined)

  # Ordinal items: lavaan's codes 1..K back to the item's category values
  out_joined <- .ordinal_codes_to_scores(out_joined, ord_scores)

  if (!is_mg) return(out_joined)
  if (return_type == "data") return(out_joined)
  grp <- out_joined[[gvar]]; out_joined[[gvar]] <- NULL
  split(out_joined, grp)
}
