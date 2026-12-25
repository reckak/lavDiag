# Internal helpers of factor_scores(): scoring through lavaan::lavPredict(),
# re-scoring of extreme scores, the optional transform, the output layout, and
# the conversion of factor-score tables for augment() and prepare().

# Shapes ---------------------------------------------------------------------

#' One element per group
#'
#' lavaan returns a bare object for single-group models and a list per group
#' otherwise (`lavInspect(fit, "data")`, `"case.idx"`, `lavPredict()`).
#' @noRd
#' @keywords internal
.fs_as_list <- function(x) {
  if (is.list(x) && !is.data.frame(x)) x else list(x)
}

#' Plain double matrix that keeps only its column names
#'
#' Drops lavaan's classes (`lavaan.matrix`) and every other attribute.
#' @noRd
#' @keywords internal
.fs_plain_matrix <- function(x) {
  x <- unclass(as.matrix(x))
  matrix(as.double(x), nrow = nrow(x), ncol = ncol(x),
         dimnames = list(NULL, colnames(x)))
}

#' Factor-score table without the class and metadata of factor_scores()
#'
#' Also drops the class and metadata of plausible_values().
#' @noRd
#' @keywords internal
.fs_plain <- function(x) {
  if (!is.data.frame(x)) return(x)
  attr(x, "lavdiag_fs_meta") <- NULL
  attr(x, "lavdiag_pv_meta") <- NULL
  class(x) <- setdiff(class(x), c("lavdiag_factor_scores", "lavdiag_plausible_values"))
  x
}

# Parallel scoring -----------------------------------------------------------

# With the default `workers = NULL`, factor scores are computed in parallel only
# for at least this many distinct response patterns; below it the start of the
# workers costs more than it saves. lavaan::lavPredict(parallel = "auto") uses
# the same threshold.
.fs_min_patterns <- 1000L

#' Workers for factor scoring inside functions that take `plan`
#'
#' `prepare()` and `item_data()` compute the factor scores without futures.
#' `plan = "sequential"` and `"none"` mean no workers at all.
#' @noRd
#' @keywords internal
.fs_workers <- function(plan, workers) {
  if (plan %in% c("sequential", "none")) 1L else workers
}

#' How to run lavaan::lavPredict(): sequentially, forked, or on a PSOCK cluster
#'
#' Only models with ordinal indicators are scored case by case; lavaan scores
#' continuous-only models in closed form. The number of workers comes from
#' `.n_local_workers()` and so never exceeds `parallelly::availableCores()`.
#'
#' @param workers `NULL` or a single number (argument of `factor_scores()`).
#' @param has_ord Does the model have ordinal indicators?
#' @param n_patterns Number of distinct response patterns in the data.
#' @return `list(mode = "no" | "multicore" | "snow", n = <integer>)`.
#' @noRd
#' @keywords internal
.fs_parallel <- function(workers, has_ord, n_patterns) {
  no <- list(mode = "no", n = 1L)
  if (!has_ord) return(no)
  explicit <- !is.null(workers)
  if (explicit && workers <= 1) return(no)
  if (!explicit && n_patterns < .fs_min_patterns) return(no)

  n <- min(.n_local_workers(workers), max(1L, as.integer(n_patterns)))
  if (n <= 1L) return(no)

  list(mode = if (parallelly::supportsMulticore()) "multicore" else "snow", n = n)
}

#' Start and stop the PSOCK cluster passed to lavaan::lavPredict(cl = )
#'
#' `n` comes from `.n_local_workers()`, so it never exceeds
#' `parallelly::availableCores()`. The cluster is the kind lavaan would start
#' itself (`parallel::makePSOCKcluster()`), but one for all groups, and the
#' caller stops it with `on.exit()`. Do not replace it by
#' `parallelly::makeClusterPSOCK(autoStop = TRUE)`: that finalizer calls
#' `stopCluster()` again when the cluster object is garbage collected, and by
#' then the connections it closes may belong to someone else, for example to
#' the `future` workers that `item_data()` starts next.
#' @noRd
#' @keywords internal
.fs_start_cluster <- function(n) {
  parallel::makePSOCKcluster(n)
}

#' @noRd
#' @keywords internal
.fs_stop_cluster <- function(cl) {
  parallel::stopCluster(cl)
}

# Scoring --------------------------------------------------------------------

#' Forward scoring calls so tests can substitute the predictor within lavDiag
#' @keywords internal
#' @noRd
.fs_predict <- function(...) lavaan::lavPredict(...)

#' Factor scores (and their SEs) from one lavaan::lavPredict() call
#'
#' @param fit lavaan object.
#' @param method `method` of `lavaan::lavPredict()`.
#' @param se Logical; request `se = "standard"`.
#' @param lv Names of the latent variables (columns to return).
#' @param n_rows Number of cases per group.
#' @param labels Group labels in model order (`NULL` for one group).
#' @param par Result of `.fs_parallel()`.
#' @param dots Further arguments for `lavaan::lavPredict()`.
#' @param newdata Optional data to score instead of the data of `fit`.
#'
#' @return `list(eta, se)`: lists with one plain double matrix per group
#'   (`n_rows[g]` x `length(lv)`); `se` is `NULL` unless `se = TRUE`.
#' @noRd
#' @keywords internal
.fs_lavaan_scores <- function(fit, method, se, lv, n_rows, labels = NULL,
                              par = list(mode = "no", n = 1L), dots = list(),
                              newdata = NULL) {
  args <- c(list(object = fit, type = "lv", method = method), dots)
  if (!is.null(newdata)) args$newdata <- newdata
  if (isTRUE(se)) args$se <- "standard"

  if (identical(par$mode, "multicore")) {
    args$parallel <- "multicore"
    args$ncpus    <- par$n
  } else if (identical(par$mode, "snow")) {
    cl <- .fs_start_cluster(par$n)
    on.exit(.fs_stop_cluster(cl), add = TRUE)
    args$parallel <- "snow"
    args$ncpus    <- par$n
    args$cl       <- cl
  } else {
    # Otherwise lavaan's default "auto" forks on Unix for 1000+ patterns
    args$parallel <- "no"
  }

  pred <- do.call(.fs_predict, args)
  .fs_split_pred(pred, lv = lv, n_rows = n_rows, labels = labels, se = isTRUE(se))
}

#' lavPredict() output as plain matrices per group, in model group order
#' @noRd
#' @keywords internal
.fs_split_pred <- function(pred, lv, n_rows, labels = NULL, se = FALSE) {
  eta_l <- .fs_as_list(pred)
  se_l  <- if (se) attr(pred, "se", exact = TRUE) else NULL
  if (!is.null(se_l)) se_l <- .fs_as_list(se_l)

  n_groups <- length(n_rows)
  if (length(eta_l) != n_groups) {
    rlang::abort(sprintf(
      "lavaan::lavPredict() returned factor scores for %d group(s), expected %d.",
      length(eta_l), n_groups
    ))
  }
  # lavaan names the groups; do not rely on their order
  by_label <- function(x) {
    if (!is.null(labels) && !is.null(names(x)) && all(labels %in% names(x))) x[labels] else x
  }
  eta_l <- by_label(eta_l)
  if (!is.null(se_l) && length(se_l) == n_groups) se_l <- by_label(se_l) else se_l <- NULL

  eta <- vector("list", n_groups)
  ses <- if (se) vector("list", n_groups) else NULL
  for (g in seq_len(n_groups)) {
    m <- .fs_plain_matrix(eta_l[[g]])
    miss <- setdiff(lv, colnames(m))
    if (length(miss)) {
      rlang::abort(paste0(
        "lavaan::lavPredict() returned no factor scores for latent variable(s): ",
        paste(miss, collapse = ", "), "."
      ))
    }
    if (nrow(m) != n_rows[g]) {
      rlang::abort(sprintf(
        "lavaan::lavPredict() returned %d row(s) of factor scores for group %d, expected %d.",
        nrow(m), g, n_rows[g]
      ))
    }
    eta[[g]] <- m[, lv, drop = FALSE]
    if (se) ses[[g]] <- .fs_se_matrix(se_l[[g]], lv = lv, n = n_rows[g], ref_cols = colnames(m))
  }
  list(eta = eta, se = ses)
}

#' Standard errors of one group as an n x length(lv) matrix
#'
#' lavaan returns one row per case, or a single row when the SEs are the same
#' for all cases (continuous indicators without missing values). `NA` where
#' lavaan gives no SE.
#' @noRd
#' @keywords internal
.fs_se_matrix <- function(s, lv, n, ref_cols = lv) {
  out <- matrix(NA_real_, n, length(lv), dimnames = list(NULL, lv))
  if (is.null(s)) return(out)
  s <- .fs_plain_matrix(s)
  if (is.null(colnames(s)) && ncol(s) == length(ref_cols)) colnames(s) <- ref_cols
  keep <- intersect(lv, colnames(s))
  if (!length(keep)) return(out)

  if (nrow(s) == n) {
    out[, keep] <- s[, keep, drop = FALSE]
  } else if (nrow(s) == 1L) {
    out[, keep] <- rep(s[1L, keep], each = n)
  } else {
    rlang::warn(sprintf(
      paste0("lavaan::lavPredict() returned %d row(s) of factor-score standard errors ",
             "for %d case(s); the standard errors are set to NA."),
      nrow(s), n
    ))
  }
  out
}

# Extreme scores -------------------------------------------------------------

#' Metric of how extreme each case's factor scores are
#'
#' The largest value over the latent variables of
#' * `"abs"`: `abs(score)`;
#' * `"z_by_se"`: `abs(score) / max(SE, eps)`;
#' * `"mad"`: `abs(score - median) / (1.4826 * MAD)` (the absolute deviation
#'   itself when the MAD is zero or not finite), median and MAD taken over the
#'   finite scores of the latent variable.
#' Non-finite results are `NA`.
#'
#' @param eta Matrix of factor scores (cases x latent variables).
#' @param se Matrix of their standard errors, or `NULL`.
#' @param rule `"abs"`, `"z_by_se"` or `"mad"`.
#' @param eps Lower bound of the SE in `"z_by_se"`.
#' @return Numeric vector, one value per case.
#' @noRd
#' @keywords internal
.fs_metric_core <- function(eta, se, rule, eps) {
  n <- nrow(eta)
  if (!ncol(eta) || !n) return(rep(NA_real_, n))

  per_latent <- lapply(seq_len(ncol(eta)), function(j) {
    x <- as.numeric(eta[, j])
    switch(
      rule,
      abs = abs(x),
      z_by_se = {
        se_j <- if (is.null(se)) rep(NA_real_, n) else as.numeric(se[, j])
        abs(x) / pmax(se_j, eps)
      },
      mad = {
        fin <- x[is.finite(x)]
        med <- stats::median(fin)
        mad <- stats::mad(fin, constant = 1.4826)
        if (!is.finite(mad) || mad <= 0) abs(x - med) else abs(x - med) / mad
      },
      rlang::abort(paste0("Unknown extreme-score rule: ", rule, "."))
    )
  })
  m <- do.call(pmax, c(per_latent, na.rm = TRUE))
  m[!is.finite(m)] <- NA_real_
  m
}

#' `.fs_metric_core()` over all cases or within groups
#'
#' The rule `"se"` compares each case's standard errors with the model-implied
#' standard deviations of the latent variables of its group (`lv_sd`), so it
#' needs no grouping of the cases.
#'
#' @param gid Group number of each case.
#' @param by_group Logical; compute the metric within groups.
#' @param lv_sd For `rule = "se"`: matrix of the same shape as `se` with the
#'   model-implied standard deviation of each latent variable in the case's
#'   group (`.fs_lv_sd()`).
#' @noRd
#' @keywords internal
.fs_metric <- function(eta, se, rule, eps, gid, by_group, lv_sd = NULL) {
  if (identical(rule, "se")) return(.fs_metric_se(se, lv_sd))
  if (!by_group) return(.fs_metric_core(eta, se, rule, eps))
  metric <- rep(NA_real_, nrow(eta))
  for (ix in split(seq_len(nrow(eta)), gid)) {
    metric[ix] <- .fs_metric_core(
      eta[ix, , drop = FALSE],
      if (is.null(se)) NULL else se[ix, , drop = FALSE],
      rule, eps
    )
  }
  metric
}

#' Cases to re-score with the fallback method
#'
#' A case is flagged when its extreme metric exceeds `k`, or when the score of
#' any latent variable is not finite (NA, NaN or +-Inf) although the case has
#' at least one observed indicator. lavaan's ML scores are NA or infinite for
#' response patterns with all indicators of a factor in an extreme category,
#' and `.fs_metric_core()` gives such cases an NA metric, so the threshold
#' alone never flags them. Their metric is set to `Inf`, which is what
#' `diagnostics = TRUE` reports in `.fs_metric`.
#'
#' @param eta Matrix of factor scores.
#' @param obs Data frame of the observed variables.
#' @param metric Extreme metric per case from `.fs_metric()`.
#' @param k Threshold (`extreme_k`).
#' @return list(flag = logical per case, metric = numeric per case).
#' @noRd
#' @keywords internal
.fs_flag_extremes <- function(eta, obs, metric, k) {
  observed <- if (ncol(obs)) {
    rowSums(!is.na(as.data.frame(obs))) > 0
  } else {
    rep(TRUE, nrow(eta))
  }
  nonfinite <- rowSums(!is.finite(eta)) > 0 & observed
  metric[nonfinite] <- Inf
  # an infinite metric (rule "se": infinite standard error) is flagged too
  list(flag = nonfinite | (!is.na(metric) & metric > k), metric = metric)
}

#' Metric of the rule "se": standard error relative to the latent SD
#'
#' For a response pattern with every indicator of a factor in its lowest or
#' highest category, the likelihood of that factor's score is monotone, so the
#' ML estimate does not exist: lavaan stops at a large value with a standard
#' error of tens to hundreds of latent standard deviations, or returns `NA`.
#' Any other pattern has a standard error below about three latent standard
#' deviations. The largest ratio `SE / SD` over the latent variables separates
#' the two kinds of cases without depending on the distribution of the scores.
#'
#' @param se Matrix of standard errors (cases x latent variables).
#' @param lv_sd Matrix of the same shape with the latent standard deviations.
#' @return Numeric vector, one value per case; `NA` when no standard error is
#'   available, `Inf` for an infinite standard error.
#' @noRd
#' @keywords internal
.fs_metric_se <- function(se, lv_sd) {
  n <- nrow(se)
  if (!n || !ncol(se)) return(rep(NA_real_, n))
  ratio <- se / lv_sd
  ratio[is.nan(ratio)] <- NA_real_
  m <- do.call(pmax, c(lapply(seq_len(ncol(ratio)), function(j) ratio[, j]), na.rm = TRUE))
  m[is.na(m)] <- NA_real_
  m
}

#' Model-implied standard deviations of the latent variables, one row per case
#'
#' @param fit lavaan object.
#' @param lv Names of the latent variables.
#' @param gid Group number of each case.
#' @return Matrix `length(gid)` x `length(lv)`; `NULL` when a variance is not
#'   finite and positive.
#' @noRd
#' @keywords internal
.fs_lv_sd <- function(fit, lv, gid) {
  cov_l <- .fs_as_list(lavaan::lavInspect(fit, "cov.lv"))
  sd_g <- lapply(cov_l, function(m) {
    v <- diag(unclass(as.matrix(m)))
    names(v) <- rownames(m)
    sqrt(v[lv])
  })
  ok <- vapply(sd_g, function(s) length(s) == length(lv) && all(is.finite(s) & s > 0), logical(1))
  if (!length(sd_g) || !all(ok) || max(gid) > length(sd_g)) return(NULL)
  sd_mat <- do.call(rbind, sd_g)[gid, , drop = FALSE]
  dimnames(sd_mat) <- list(NULL, lv)
  sd_mat
}

#' Flag extreme ML factor scores and re-score those cases
#'
#' The flagged cases are scored again with `fallback_method` through
#' `lavaan::lavPredict(newdata = )`. How lavaan reads ordinal items in `newdata`
#' depends on its version:
#' * lavaan 0.7-4 numbers the categories present in `newdata` (per group), so
#'   every category must occur there;
#' * later versions match the values to the category labels of the fitted data
#'   (yrosseel/lavaan issue 665), so the codes 1..K fail or, when the labels are
#'   the same numbers in another order, are taken for other categories.
#'
#' The ordinal items are therefore passed as ordered factors with the labels of
#' the fitted data (`.ordinal_codes_to_factors()`), which both read correctly.
#' For lavaan 0.7-4, and for the non-zero variances of continuous items that
#' lavaan needs, dummy rows with all categories and two distinct values per
#' continuous item are prepended per group and dropped afterwards.
#'
#' @param fit lavaan object.
#' @param info `model_info(fit)`.
#' @param obs Tibble of the observed variables as lavaan holds them (ordinal
#'   items as codes 1..K), all groups stacked.
#' @param eta,se Matrices of factor scores and their SEs (`se` may be `NULL`).
#' @param gid Group number of each case.
#' @param rule,by,k,eps Flagging rule (see `factor_scores()`).
#' @param fallback_method `method` of `lavaan::lavPredict()` for re-scoring.
#' @param dots Further arguments for `lavaan::lavPredict()`.
#' @param lv_sd Latent standard deviations per case, for `rule = "se"`
#'   (`.fs_lv_sd()`).
#'
#' @return `list(eta, se, flag, metric, n_corrected)`. When re-scoring fails,
#'   the ML scores are kept, a warning is raised and no case counts as
#'   corrected.
#' @noRd
#' @keywords internal
.fs_correct_extremes <- function(fit, info, obs, eta, se, gid,
                                 rule, by, k, eps, fallback_method, dots = list(),
                                 lv_sd = NULL) {
  n_groups <- max(1L, info$n_groups %||% 1L)
  is_mg    <- n_groups > 1L
  lv       <- colnames(eta)

  by_group <- if (identical(by, "auto")) is_mg else identical(by, "group")
  metric   <- .fs_metric(eta, se, rule, eps, gid = gid, by_group = by_group,
                         lv_sd = lv_sd)
  flagged  <- .fs_flag_extremes(
    eta, obs[intersect(info$observed_variables, names(obs))], metric, k
  )
  out <- list(eta = eta, se = se, flag = rep(FALSE, nrow(eta)),
              metric = flagged$metric, n_corrected = 0L)
  if (!any(flagged$flag)) return(out)

  # Data for lavaan: observed variables plus the group variable
  labels <- if (is_mg) info$group_labels else NULL
  gvar   <- if (is_mg) info$group_var else NULL
  dat    <- obs
  if (is_mg) dat[[gvar]] <- labels[gid]

  flag_idx <- which(flagged$flag)
  sub_df   <- dat[flag_idx, , drop = FALSE]
  dummy <- dplyr::bind_rows(
    .create_allcat_dummy(dat, info$ov_ordinal, group_var = gvar),
    .create_continuous_variance_dummy(dat, info$ov_continuous, group_var = gvar)
  ) |> dplyr::distinct()
  dummy <- dummy[, names(sub_df), drop = FALSE]
  nd    <- dplyr::bind_rows(dummy, sub_df)
  # Position of each newdata row among the flagged cases (NA for dummy rows)
  ix    <- c(rep(NA_integer_, nrow(dummy)), seq_len(nrow(sub_df)))
  nd_gid <- if (is_mg) match(as.character(nd[[gvar]]), labels) else rep(1L, nrow(nd))
  n_nd   <- tabulate(nd_gid, nbins = n_groups)
  # Codes 1..K to labelled factors, which every version of lavaan reads correctly
  nd     <- .ordinal_codes_to_factors(nd, .ordinal_levels(fit, info))

  rescored <- tryCatch(
    .fs_lavaan_scores(fit, method = fallback_method, se = !is.null(se), lv = lv,
                      n_rows = n_nd, labels = labels, dots = dots, newdata = nd),
    error = function(e) e
  )
  if (inherits(rescored, "error")) {
    rlang::warn(paste0(
      "Re-scoring of extreme factor scores with method \"", fallback_method,
      "\" failed (", conditionMessage(rescored), "); the ML scores are kept."
    ))
    return(out)
  }

  # lavaan keeps the order of the newdata rows within each group
  for (g in seq_len(n_groups)) {
    rows   <- which(nd_gid == g)
    target <- ix[rows]
    keep   <- !is.na(target)
    if (!any(keep)) next
    eta[flag_idx[target[keep]], ] <- rescored$eta[[g]][keep, , drop = FALSE]
    if (!is.null(se)) se[flag_idx[target[keep]], ] <- rescored$se[[g]][keep, , drop = FALSE]
  }

  list(eta = eta, se = se, flag = flagged$flag, metric = flagged$metric,
       n_corrected = length(flag_idx))
}

# Dummy rows for lavaan::lavPredict(newdata = ) --------------------------------

# One row per category of every ordinal item (per group), so that newdata
# holds all categories of the fitted data.
#' @noRd
#' @keywords internal
.create_allcat_dummy <- function(dat_original, ov_ord, group_var = NULL) {
  if (length(ov_ord) == 0L || nrow(dat_original) == 0L)
    return(dat_original[0, , drop = FALSE])

  ov_ord <- ov_ord[ov_ord %in% names(dat_original)]
  if (length(ov_ord) == 0L) return(dat_original[0, , drop = FALSE])

  build_rows_for_var <- function(df, var) {
    proto <- df[1, , drop = FALSE]
    x     <- df[[var]]
    cats  <- if (is.factor(x)) levels(x) else sort(unique(x))
    if (length(cats) == 0L) return(df[0, , drop = FALSE])

    rows <- lapply(cats, function(cat) {
      r <- proto
      r[[var]] <- .cast_like(cat, x)
      r
    })
    dplyr::bind_rows(rows)
  }

  if (is.null(group_var)) {
    parts <- lapply(ov_ord, function(v) build_rows_for_var(dat_original, v))
    dplyr::bind_rows(parts) |> dplyr::distinct()
  } else {
    dat_original |>
      dplyr::group_split(.data[[group_var]], .keep = TRUE) |>
      lapply(function(df_g) {
        parts_g <- lapply(ov_ord, function(v) build_rows_for_var(df_g, v))
        base_g  <- df_g |> dplyr::slice_head(n = 1)
        dplyr::bind_rows(base_g, parts_g) |> dplyr::distinct()
      }) |>
      dplyr::bind_rows() |> dplyr::distinct()
  }
}

# Two rows with distinct values of every continuous item (per group), so that
# no continuous item has zero variance in newdata.
#' @noRd
#' @keywords internal
.create_continuous_variance_dummy <- function(df, cont_vars, group_var = NULL) {
  if (!length(cont_vars) || nrow(df) == 0L) return(df[0, , drop = FALSE])

  build_for_group <- function(dg) {
    if (nrow(dg) == 0L) return(dg[0, , drop = FALSE])
    proto1 <- dg[1, , drop = FALSE]
    proto2 <- dg[min(2L, nrow(dg)), , drop = FALSE]
    any_assigned <- FALSE

    for (v in cont_vars) {
      if (!v %in% names(dg)) next
      x <- dg[[v]]
      ux <- unique(x[is.finite(suppressWarnings(as.numeric(x))) & !is.na(x)])
      if (length(ux) < 2L) next
      proto1[[v]] <- .cast_like(ux[1], x)
      proto2[[v]] <- .cast_like(ux[2], x)
      any_assigned <- TRUE
    }

    if (!any_assigned) return(dg[0, , drop = FALSE])
    dplyr::bind_rows(proto1, proto2) |> dplyr::distinct()
  }

  if (is.null(group_var)) build_for_group(df)
  else df |> dplyr::group_split(.data[[group_var]], .keep = TRUE) |> lapply(build_for_group) |> dplyr::bind_rows()
}

# Ordinal codes back to category labels and values --------------------------
# lavaan's data hold ordinal items as codes 1..K, and factor_scores() keeps
# these codes until its output is assembled. Only the copy that the re-scoring
# of extreme scores passes to lavaan as newdata is converted before.

# Replace the codes with ordered factors that carry the category labels of each
# item (`levels`, a named list from .ordinal_levels(), in category order).
# Missing values stay missing; an item without labels (NULL) keeps its codes.
#' @noRd
#' @keywords internal
.ordinal_codes_to_factors <- function(df, levels) {
  for (j in intersect(names(levels), names(df))) {
    lab <- levels[[j]]
    if (is.null(lab)) next
    x   <- as.vector(df[[j]])
    idx <- match(x, seq_along(lab))
    bad <- !is.na(x) & is.na(idx)
    if (any(bad)) {
      rlang::abort(paste0(
        "Ordinal indicator '", j, "' has values outside its category codes 1..",
        length(lab), " (e.g. ", x[bad][1L], ")."
      ))
    }
    df[[j]] <- factor(lab[idx], levels = lab, ordered = TRUE)
  }
  df
}

# Replace the codes in the output with the category values of each item
# (`scores`, a named list from .ordinal_categories(): e.g. 0, 1, 2 for items
# coded from 0). Missing values stay missing.
#' @noRd
#' @keywords internal
.ordinal_codes_to_scores <- function(df, scores) {
  for (j in intersect(names(scores), names(df))) {
    s <- scores[[j]]
    if (is.null(s)) next
    x <- as.vector(df[[j]])
    if (isTRUE(all.equal(s, seq_along(s)))) next   # values are the codes already
    idx <- match(x, seq_along(s))
    bad <- !is.na(x) & is.na(idx)
    if (any(bad)) {
      rlang::abort(paste0(
        "Ordinal indicator '", j, "' has values outside its category codes 1..",
        length(s), " (e.g. ", x[bad][1L], ")."
      ))
    }
    df[[j]] <- s[idx]
  }
  df
}

# Transform ------------------------------------------------------------------

#' Linear transform of factor scores to given means and covariances
#'
#' Whitens the scores with the Cholesky factor of their sample covariance
#' matrix and recolours them with the Cholesky factor of `Sig_target`, so that
#' the sample means and covariance matrix of the result equal `mu_target` and
#' `Sig_target`. Returned unchanged when a covariance matrix is not positive
#' definite.
#' @noRd
#' @keywords internal
.fs_transform_scores <- function(fs_mat, mu_target, Sig_target) {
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

#' Transform the scores of each group to the model-implied latent moments
#'
#' @param fit lavaan object.
#' @param eta Matrix of factor scores, all groups stacked.
#' @param gid Group number of each case.
#' @param labels Group labels in model order (`NULL` for one group).
#' @return `eta` with transformed scores.
#' @noRd
#' @keywords internal
.fs_transform <- function(fit, eta, gid, labels = NULL) {
  lv <- colnames(eta)
  moments <- tryCatch(
    list(mu  = lavaan::lavInspect(fit, "mean.lv"),
         sig = lavaan::lavInspect(fit, "cov.lv")),
    error = function(e) e
  )
  if (inherits(moments, "error")) {
    rlang::warn(paste0(
      "`transform = TRUE` was not applied: the model-implied latent means and ",
      "covariances could not be extracted (", conditionMessage(moments), ")."
    ))
    return(eta)
  }
  mu_l  <- .fs_as_list(moments$mu)
  sig_l <- .fs_as_list(moments$sig)

  for (g in sort(unique(gid))) {
    key <- if (!is.null(labels) && all(labels %in% names(mu_l)) &&
               all(labels %in% names(sig_l))) labels[g] else g
    mu_t  <- mu_l[[key]]
    sig_t <- sig_l[[key]]
    if (is.null(mu_t) || is.null(sig_t)) next
    rows <- which(gid == g)
    eta[rows, ] <- .fs_transform_scores(
      eta[rows, , drop = FALSE],
      mu_t[lv],
      as.matrix(sig_t)[lv, lv, drop = FALSE]
    )
  }
  eta
}

# Output ---------------------------------------------------------------------

#' Assemble the tibble returned by factor_scores()
#'
#' Column order and types do not depend on the model: `.rid`, `.gid`
#' (integer), `.group` (character), the factor scores, their SEs, the observed
#' variables (all double), then `.fs_corrected` (logical) and `.fs_metric`
#' (double).
#'
#' @param rid,gid,group Anchor columns.
#' @param eta Matrix of factor scores.
#' @param se Matrix of their SEs, or `NULL` to leave the SE columns out.
#' @param obs Data frame of the observed variables.
#' @param corrected,metric Per-case flag and metric, or `NULL` to leave the
#'   column out.
#' @param prefix_se Prefix of the SE columns.
#' @param meta List stored in the attribute `lavdiag_fs_meta`.
#' @noRd
#' @keywords internal
.fs_finalize <- function(rid, gid, group, eta, se, obs,
                         corrected = NULL, metric = NULL,
                         prefix_se = ".se_", meta = list()) {
  lv <- colnames(eta)
  cols <- c(
    list(as.integer(rid), as.integer(gid), as.character(group)),
    lapply(lv, function(nm) as.double(eta[, nm])),
    if (!is.null(se)) lapply(lv, function(nm) as.double(se[, nm])),
    lapply(names(obs), function(nm) as.double(as.vector(obs[[nm]]))),
    if (!is.null(corrected)) list(as.logical(corrected)),
    if (!is.null(metric)) list(as.double(metric))
  )
  names(cols) <- c(
    ".rid", ".gid", ".group", lv,
    if (!is.null(se)) paste0(prefix_se, lv),
    names(obs),
    if (!is.null(corrected)) ".fs_corrected",
    if (!is.null(metric)) ".fs_metric"
  )

  if (anyDuplicated(names(cols))) {
    dup <- unique(names(cols)[duplicated(names(cols))])
    rlang::abort(paste0(
      "Column names of the factor-score table are not unique: ",
      paste(dup, collapse = ", "), ". Choose another `prefix_se_fs`."
    ))
  }
  tibble::new_tibble(cols, nrow = length(cols[[1L]]),
                     lavdiag_fs_meta = meta, class = "lavdiag_factor_scores")
}

#' The note print.lavdiag_factor_scores() shows above the table
#'
#' @param meta The attribute `lavdiag_fs_meta`.
#' @return A character vector: one line when cases were re-scored, else empty.
#' @noRd
#' @keywords internal
.fs_note <- function(meta) {
  n <- meta$n_corrected
  if (is.null(n) || !is.finite(n) || n <= 0) return(character())
  note <- sprintf(
    "# %d of %d cases had extreme or non-finite %s factor scores and were re-scored with %s (rule \"%s\", k = %s).",
    as.integer(n), as.integer(meta$n_rows), toupper(meta$method),
    meta$fallback_method, meta$rule, format(meta$k)
  )
  if (isTRUE(n / meta$n_rows > .fs_extreme_share)) {
    note <- c(note, sprintf(
      "# The scores mix two methods (%s and %s); for item curves use plausible_values() or item_data(scores = \"pv\").",
      toupper(meta$method), meta$fallback_method
    ))
  }
  note
}

# Share of re-scored cases above which print() of factor_scores() adds a
# second line and item_data(scores = "ml") warns that the scores mix two
# methods. Short ordinal scales often exceed it: every case with all
# indicators of a factor in an extreme category is re-scored. The value was
# chosen from the calibration simulation dev/simulations/extreme_share.R
# (summary in "Re-scored cases and item curves" in dev/architecture.md).
.fs_extreme_share <- 0.05

# Input of augment() and prepare() -------------------------------------------

#' Abort when a table holds more than one draw of plausible values
#'
#' Detected by the column `.draw` of `plausible_values()`, not by the class,
#' so that tables whose class was dropped are caught too.
#' @noRd
#' @keywords internal
.fs_check_one_draw <- function(df) {
  if (!is.data.frame(df) || !".draw" %in% names(df)) return(invisible(NULL))
  n <- vctrs::vec_unique_count(df[[".draw"]])
  if (n > 1L) {
    rlang::abort(paste0(
      "`data` holds ", n, " draws of plausible values (column `.draw`), but one ",
      "value per case is needed. Filter one draw, e.g. `data[data$.draw == 1, ]`."
    ))
  }
  invisible(NULL)
}

#' Factor-score data as one table per group
#'
#' `augment()` and its branches accept `data` in three shapes: the tibble of
#' `factor_scores()` (anchor columns `.rid`, `.gid`, `.group`), a list with one
#' table per group (lavDiag <= 0.1.0), or a single table that holds the group
#' variable of the model. One draw of `plausible_values()` (anchor column
#' `.draw` in addition) is accepted like the output of `factor_scores()`; a
#' table with several draws is refused.
#'
#' @param data Factor-score data in one of these shapes.
#' @param info `model_info(fit)`.
#'
#' @return `list(tables, rid)`: `tables` has one data frame per group in model
#'   order, without the anchor columns, the group variable, and the class and
#'   metadata of `factor_scores()` or `plausible_values()`; `rid` has the
#'   `.rid` of each group, or `NULL` where `data` has none.
#' @noRd
#' @keywords internal
.fs_group_list <- function(data, info) {
  n_groups <- max(1L, info$n_groups %||% 1L)
  labels   <- info$group_labels %||% as.character(seq_len(n_groups))
  if (!length(labels)) labels <- as.character(seq_len(n_groups))
  anchors  <- c(".rid", ".gid", ".group", ".draw")

  if (is.data.frame(data)) {
    .fs_check_one_draw(data)
  } else if (is.list(data)) {
    for (df in data) .fs_check_one_draw(df)
  }

  one_table <- function(df, drop = character()) {
    df  <- .fs_plain(df)
    rid <- if (".rid" %in% names(df)) df[[".rid"]] else NULL
    list(table = df[, setdiff(names(df), c(anchors, drop)), drop = FALSE], rid = rid)
  }

  if (is.data.frame(data)) {
    gvar <- info$group_var
    gid <- if (".gid" %in% names(data)) {
      as.integer(data[[".gid"]])
    } else if (n_groups == 1L) {
      rep(1L, nrow(data))
    } else if (length(gvar) == 1L && gvar %in% names(data)) {
      match(as.character(data[[gvar]]), labels)
    } else if (".group" %in% names(data)) {
      match(as.character(data[[".group"]]), labels)
    } else {
      rlang::abort(paste0(
        "`data` has no group column for a model with ", n_groups, " groups. ",
        "Pass the output of factor_scores()."
      ))
    }
    if (anyNA(gid) || any(gid < 1L | gid > n_groups)) {
      rlang::abort("The group column of `data` has values that are not groups of the model.")
    }
    drop  <- if (n_groups > 1L && length(gvar) == 1L) gvar else character()
    parts <- lapply(seq_len(n_groups), function(g) {
      one_table(data[gid == g, , drop = FALSE], drop = drop)
    })
  } else if (is.list(data)) {
    if (length(data) != n_groups) {
      rlang::abort(sprintf(
        "`data` has %d group table(s), but the model has %d group(s).",
        length(data), n_groups
      ))
    }
    if (!is.null(names(data))) {
      m <- match(labels, names(data))
      if (anyNA(m)) {
        rlang::warn("Some group labels of the model are not names of `data`; keeping its order.")
      } else {
        data <- data[m]
      }
    }
    parts <- lapply(data, one_table)
  } else {
    rlang::abort("`data` must be the output of factor_scores(): a data frame or a list of data frames.")
  }

  empty <- vapply(parts, function(p) nrow(p$table) == 0L, logical(1))
  if (any(empty)) {
    rlang::abort(paste0(
      "`data` has no rows for group(s): ", paste(labels[empty], collapse = ", "), "."
    ))
  }
  list(
    tables = stats::setNames(lapply(parts, `[[`, "table"), labels),
    rid    = stats::setNames(lapply(parts, `[[`, "rid"), labels)
  )
}
