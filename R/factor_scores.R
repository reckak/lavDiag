#' Factor scores of a lavaan model as a tidy table
#'
#' Computes factor scores with [lavaan::lavPredict()] and returns them, with
#' the observed variables, in one tibble whose columns and column types are the
#' same for every model: continuous, ordinal or mixed indicators, one group or
#' several. For models with ordinal indicators it can also re-score cases with
#' extreme or non-finite maximum likelihood (ML) scores, and it can compute the
#' scores in parallel.
#'
#' @section Extreme-score handling:
#' In a model with ordinal indicators, a response pattern in which every
#' indicator of a factor is in its lowest category, or every one in its
#' highest, has no ML factor score: the likelihood keeps increasing towards
#' minus or plus infinity. lavaan then returns `NA`, or the value at which its
#' optimizer stopped, with a standard error of tens or hundreds of latent
#' standard deviations. In short scales many cases have such patterns (in a
#' three-factor model of nine three-category items of
#' `HolzingerSwineford1939`, 170 of 301).
#'
#' With `correct_extremes = TRUE`, `method = "ml"` and at least one ordinal
#' indicator, such cases are flagged and scored again with
#' `lavaan::lavPredict(method = fallback_method)`; `"EBM"` gives empirical
#' Bayes modal scores, which always exist. All other cases keep their ML
#' scores, so the table mixes two kinds of scores; to score every case with
#' one method, use `method = "EBM"`. A case is flagged when
#'
#' * the score of any latent variable is not finite (`NA`, `NaN`, `Inf` or
#'   `-Inf`) although the case has at least one observed indicator (its
#'   `.fs_metric` is `Inf`), or
#' * its metric exceeds `extreme_k`. The metric is the largest value over the
#'   latent variables of
#'     * `"se"`: `SE / SD`, the standard error of the score relative to the
#'       model-implied standard deviation of the latent variable in the case's
#'       group (`lavInspect(fit, "cov.lv")`);
#'     * `"mad"`: `abs(score - median) / (1.4826 * MAD)`, a robust z-score;
#'     * `"z_by_se"`: `abs(score) / max(SE, extreme_eps)`;
#'     * `"abs"`: `abs(score)`.
#'
#'   The standard errors are lavaan's, also when `se = FALSE`.
#'
#' `"auto"` (the default) is `"se"`. It flags the cases without an ML
#' estimate: their standard errors exceed ten latent standard deviations,
#' while those of other cases stay below about three, so the result does not
#' depend on the exact value of `extreme_k`. `"mad"` judges the scores
#' themselves and misses the cases whose optimizer stopped at an unremarkable
#' value. If lavaan returns no standard errors, or a latent variance is not
#' positive, `"se"` falls back to `"mad"` with a warning. Median and MAD of
#' `"mad"` are taken within groups or over all cases, see `extreme_by`.
#'
#' lavaan computes the standard errors of ML scores of ordinal models case by
#' case, which costs time: with 8000 distinct response patterns, scoring took
#' about half as long again as without them. `extreme_rule = "mad"` or
#' `"abs"` avoid that cost.
#'
#' The flagged cases do not depend on `se`. Standard errors of
#' re-scored cases come from the same `fallback_method` call as their scores.
#' Cases with all indicators missing are not re-scored. If the re-scoring
#' fails, the ML scores are kept and a warning is raised.
#'
#' The number of re-scored cases is stored in the attribute `lavdiag_fs_meta`
#' and printed above the table, with a second line when more than 5% of the
#' cases were re-scored; no message is given when the scores are computed.
#' Item curves fitted to such mixed scores can show misfit that is not in the
#' data, so [item_data()] warns above the same share; plausible values
#' ([plausible_values()], `item_data(scores = "pv")`) avoid the problem.
#'
#' @section Parallel processing:
#' Only models with ordinal indicators are scored case by case; lavaan computes
#' the scores of continuous-only models in closed form. For the former,
#' `factor_scores()` uses lavaan's own parallel scoring
#' (`lavaan::lavPredict(parallel = , ncpus = , cl = )`, lavaan >= 0.7), which
#' also scores each distinct response pattern only once:
#'
#' * `workers = NULL` (default): `parallelly::availableCores(omit = 1)`
#'   workers when the data hold at least 1000 distinct response patterns,
#'   otherwise no workers, because starting them would take longer than the
#'   scoring.
#' * `workers = 1`: no parallel processing.
#' * `workers = n`: `n` workers, at most [parallelly::availableCores()] (a
#'   larger value is reduced to it with a warning).
#'
#' [parallelly::availableCores()] respects the CPU limits of the R session
#' (`mc.cores`, `MC_CORES`, job schedulers such as Slurm, cgroups). Where
#' forking is supported ([parallelly::supportsMulticore()]: Linux and macOS
#' outside RStudio), the workers are forked processes; elsewhere
#' `factor_scores()` starts a local cluster for the duration of the call and
#' stops it afterwards. A plan set with `future::plan()` is not used. With an
#' older lavaan that cannot score in parallel, the scores are computed
#' sequentially.
#'
#' @param fit A fitted `lavaan` model object with at least one latent variable.
#'   Multilevel models are not supported.
#' @param method Character; `method` of [lavaan::lavPredict()], e.g. `"ml"`
#'   (the default; Bartlett scores for continuous indicators), `"EBM"` or
#'   `"regression"`.
#' @param se Logical; if `TRUE`, add the standard errors of the factor scores
#'   as columns `.se_<latent>` (see `prefix_se_fs`). These are lavaan's
#'   standard errors for the chosen `method`
#'   (`lavaan::lavPredict(se = "standard")`), which treat the model parameters
#'   as known. `NA` where lavaan returns none.
#' @param transform Logical (default `FALSE`). If `TRUE`, the final scores
#'   (after any extreme-score correction) are linearly transformed within each
#'   group so that their sample means and covariance matrix equal the
#'   model-implied latent means and covariances (`lavInspect(fit, "mean.lv")`,
#'   `lavInspect(fit, "cov.lv")`). This serves the same purpose as
#'   `transform = TRUE` in `lavaan::lavPredict()`, but lavDiag applies it after
#'   prediction, using Cholesky factors of both covariance matrices;
#'   `lavaan::lavPredict()` itself is called without `transform`. If a
#'   covariance matrix is not positive definite, the scores are left
#'   unchanged. Standard errors are not transformed.
#' @param correct_extremes Logical; if `TRUE` (default), re-score cases with
#'   extreme or non-finite ML scores. Applies only to models with ordinal
#'   indicators and `method = "ml"`. See *Extreme-score handling*.
#' @param extreme_rule One of `"auto"`, `"se"`, `"mad"`, `"z_by_se"`,
#'   `"abs"`; how extreme scores are detected. `"auto"` is `"se"`. See
#'   *Extreme-score handling*.
#' @param extreme_by One of `"auto"`, `"group"`, `"global"`; whether the metric
#'   of the rules `"mad"`, `"z_by_se"` and `"abs"` is computed within groups
#'   or over all cases. `"auto"` means `"group"` for multi-group models. The
#'   rule `"se"` always uses the latent standard deviations of the case's
#'   group.
#' @param extreme_k Single number; cases with a metric above it are flagged
#'   (default 4; for the rule `"se"`, four latent standard deviations).
#' @param extreme_eps Small positive number; lower bound of the standard error
#'   in the `"z_by_se"` rule (default `1e-8`).
#' @param fallback_method Character; `method` of `lavaan::lavPredict()` for
#'   re-scoring flagged cases. Only `"EBM"` (the default) is supported.
#' @param flag_column Logical; if `TRUE`, add the logical column
#'   `.fs_corrected`, `TRUE` for re-scored cases.
#' @param diagnostics Logical; if `TRUE`, add the column `.fs_metric` with the
#'   metric of each case (`NA` when no correction applies to the model).
#' @param workers `NULL` or a single number; number of parallel workers. See
#'   *Parallel processing*.
#' @param prefix_se_fs Character; prefix of the standard-error columns
#'   (default `".se_"`).
#' @param info Optional output of [model_info()] for `fit`, to avoid computing
#'   it again.
#' @param ... Further arguments passed to [lavaan::lavPredict()], for example
#'   `optim_method`. Arguments that `factor_scores()` sets itself (`newdata`,
#'   `type`, `se`, `parallel`, `ncpus`, `cl` and others) are not accepted.
#'   In `print()`: arguments passed on to the print method of tibbles, for
#'   example `n` for the number of rows shown.
#'
#' @return
#' A tibble of class `lavdiag_factor_scores` with one row per case used to fit
#' the model; the groups of a multi-group model follow one another in the
#' order of the model. The columns, in this order:
#'
#' * `.rid` (integer): row number of the case in the data the model was fitted
#'   to (`lavInspect(fit, "case.idx")`);
#' * `.gid` (integer) and `.group` (character): group number and label;
#'   `.group` is `NA` for single-group models;
#' * one column per latent variable with its factor scores (double);
#' * with `se = TRUE`, `.se_<latent>` (double) for every latent variable;
#' * the observed variables of the model (double). Ordinal indicators are on
#'   the numeric codes of the data the model was fitted to (e.g. 0, 1, 2 for
#'   items coded from 0), although lavaan stores them as 1, ..., K; items whose
#'   categories have non-numeric labels are numbered 1, ..., K. The values
#'   used are in `model_info(fit)$ov_ordinal_scores`;
#' * with `flag_column = TRUE`, `.fs_corrected` (logical);
#' * with `diagnostics = TRUE`, `.fs_metric` (double).
#'
#' The columns present depend only on the arguments, never on the type of the
#' model. The attribute `lavdiag_fs_meta`, read with
#' `attr(x, "lavdiag_fs_meta")`, is a list that describes the computation:
#' `method`, `fallback_method`, `rule` and `by` (the rule and grouping used to
#' detect extreme scores; `NA` when no correction applies, and `by` also for
#' the rule `"se"`), `k`, `n_rows`,
#' `n_corrected` (the number of re-scored cases) and `transform`. Printing the
#' result shows `n_corrected` above the table when it is not zero. The
#' metadata describe the computation of the whole table; they are kept, and
#' printed, unchanged when you filter its rows.
#'
#' Pass the result as `data` to [augment()], [prepare()] or [item_data()] to
#' reuse the scores.
#'
#' @seealso [lavaan::lavPredict()], [augment()]
#'
#' @examples
#' HS.model <- 'visual  =~ x1 + x2 + x3
#'              textual =~ x4 + x5 + x6
#'              speed   =~ x7 + x8 + x9'
#' fit <- lavaan::cfa(HS.model,
#'                    data = lavaan::HolzingerSwineford1939,
#'                    meanstructure = TRUE)
#' factor_scores(fit, se = TRUE)
#'
#' \donttest{
#' # Ordinal indicators: x1-x9 cut into five ordered categories
#' ord_items <- paste0("x", 1:9)
#' HS_ord <- lavaan::HolzingerSwineford1939
#' for (v in ord_items) {
#'   q <- stats::quantile(HS_ord[[v]], probs = seq(0, 1, length.out = 6), na.rm = TRUE)
#'   q <- unique(q)  # guard against duplicate cut points
#'   HS_ord[[v]] <- as.ordered(cut(HS_ord[[v]], breaks = q, include.lowest = TRUE))
#' }
#' fit_ord <- lavaan::cfa(HS.model, data = HS_ord, ordered = ord_items,
#'                        estimator = "WLSMV")
#'
#' # Cases with extreme or non-finite ML scores are re-scored (see the note
#' # printed above the table) and marked in .fs_corrected
#' fs <- factor_scores(fit_ord, flag_column = TRUE)
#' fs
#' attr(fs, "lavdiag_fs_meta")$n_corrected
#' }
#' @export
factor_scores <- function(fit,
                          method           = "ml",
                          se               = FALSE,
                          transform        = FALSE,
                          correct_extremes = TRUE,
                          extreme_rule     = c("auto", "se", "mad", "z_by_se", "abs"),
                          extreme_by       = c("auto", "group", "global"),
                          extreme_k        = 4,
                          extreme_eps      = 1e-8,
                          fallback_method  = "EBM",
                          flag_column      = FALSE,
                          diagnostics      = FALSE,
                          workers          = NULL,
                          prefix_se_fs     = ".se_",
                          info             = NULL,
                          ...) {
  # -- Arguments ---------------------------------------------------------------
  .assert_lavaan_fit(fit, require_latent = TRUE)
  extreme_rule    <- match.arg(extreme_rule)
  extreme_by      <- match.arg(extreme_by)
  fallback_method <- match.arg(fallback_method, "EBM")

  is_flag <- function(x) is.logical(x) && length(x) == 1L && !is.na(x)
  for (nm in c("se", "transform", "correct_extremes", "flag_column", "diagnostics")) {
    if (!is_flag(get(nm))) rlang::abort(paste0("`", nm, "` must be TRUE or FALSE."))
  }
  is_number <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  if (!is.character(method) || length(method) != 1L || is.na(method)) {
    rlang::abort("`method` must be a single character string.")
  }
  if (!is_number(extreme_k))   rlang::abort("`extreme_k` must be a single finite number.")
  if (!is_number(extreme_eps)) rlang::abort("`extreme_eps` must be a single finite number.")
  if (!is.character(prefix_se_fs) || length(prefix_se_fs) != 1L || is.na(prefix_se_fs)) {
    rlang::abort("`prefix_se_fs` must be a single character string.")
  }
  if (!is.null(workers) && !(is.numeric(workers) && length(workers) == 1L && !is.na(workers))) {
    rlang::abort("`workers` must be NULL or a single number.")
  }

  # Arguments for lavaan::lavPredict(); those set here are not accepted
  dots <- list(...)
  if (length(dots) && (is.null(names(dots)) || any(!nzchar(names(dots))))) {
    rlang::abort("Arguments in `...` must be named.")
  }
  reserved <- c("object", "newdata", "type", "method", "transform", "se", "acov",
                "label", "fsm", "mdist", "rel", "append.data", "append_data",
                "assemble", "level", "eta", "parallel", "ncpus", "cl",
                "drop.list.single.group", "drop_list_single_group")
  bad <- intersect(names(dots), reserved)
  if (length(bad)) {
    rlang::abort(paste0(
      "factor_scores() sets these arguments of lavaan::lavPredict() itself: ",
      paste(bad, collapse = ", "), ". For other kinds of predictions call ",
      "lavaan::lavPredict() directly."
    ))
  }

  # -- Model and data ----------------------------------------------------------
  if (is.null(info)) info <- model_info(fit)
  lv <- info$latent_variables
  if (!length(lv)) rlang::abort("No latent variables detected in `fit`.")
  has_ord <- length(info$ov_ordinal) > 0L

  dat_l    <- lapply(.fs_as_list(lavaan::lavInspect(fit, "data")), .fs_plain_matrix)
  rid_l    <- .fs_as_list(lavaan::lavInspect(fit, "case.idx"))
  n_groups <- length(dat_l)
  n_rows   <- vapply(dat_l, nrow, integer(1))
  is_mg    <- n_groups > 1L
  labels   <- if (is_mg) info$group_labels else NULL
  if (is_mg && (length(labels) != n_groups || length(info$group_var) != 1L)) {
    rlang::abort("The groups of the model could not be identified (group labels or group variable missing).")
  }
  if (length(rid_l) != n_groups || any(lengths(rid_l) != n_rows)) {
    rlang::abort("lavInspect(fit, \"case.idx\") does not match the data of the model.")
  }

  gid <- rep(seq_len(n_groups), times = n_rows)
  obs <- tibble::as_tibble(do.call(rbind, dat_l), .name_repair = "minimal")

  # -- Factor scores -----------------------------------------------------------
  rule_eff <- if (identical(extreme_rule, "auto")) "se" else extreme_rule
  do_correct <- isTRUE(correct_extremes) && has_ord && identical(tolower(method), "ml")
  # "se" and "z_by_se" need the standard errors even when they are not returned
  need_se <- isTRUE(se) || (do_correct && rule_eff %in% c("se", "z_by_se"))

  n_patterns <- if (has_ord) sum(vapply(dat_l, function(m) nrow(unique(m)), integer(1))) else 0L
  par <- .fs_parallel(workers, has_ord = has_ord, n_patterns = n_patterns)

  scored <- .fs_lavaan_scores(fit, method = method, se = need_se, lv = lv,
                              n_rows = n_rows, labels = labels, par = par, dots = dots)
  eta    <- do.call(rbind, scored$eta)
  se_mat <- if (need_se) do.call(rbind, scored$se) else NULL

  # -- Extreme scores ----------------------------------------------------------
  corrected   <- rep(FALSE, nrow(eta))
  metric      <- rep(NA_real_, nrow(eta))
  n_corrected <- 0L
  lv_sd       <- NULL
  if (do_correct && identical(rule_eff, "se")) {
    lv_sd <- .fs_lv_sd(fit, lv, gid)
    no_se <- is.null(se_mat) || all(is.na(se_mat[rowSums(!is.finite(eta)) == 0, , drop = FALSE]))
    if (is.null(lv_sd) || no_se) {
      rlang::warn(paste0(
        "The rule \"se\" for extreme factor scores needs ",
        if (no_se) "standard errors of the ML scores, which lavaan did not return"
        else "positive model-implied variances of the latent variables",
        "; the rule \"mad\" is used instead."
      ))
      rule_eff <- "mad"
      lv_sd    <- NULL
    }
  }
  if (do_correct) {
    fixed <- .fs_correct_extremes(
      fit, info = info, obs = obs, eta = eta, se = se_mat, gid = gid,
      rule = rule_eff, by = extreme_by, k = extreme_k, eps = extreme_eps,
      fallback_method = fallback_method, dots = dots, lv_sd = lv_sd
    )
    eta         <- fixed$eta
    se_mat      <- fixed$se
    corrected   <- fixed$flag
    metric      <- fixed$metric
    n_corrected <- fixed$n_corrected
  }

  # -- Transform (after the correction) ----------------------------------------
  if (isTRUE(transform)) eta <- .fs_transform(fit, eta, gid = gid, labels = labels)

  # -- Output ------------------------------------------------------------------
  # Ordinal items: lavaan's codes 1..K back to the item's category values
  obs <- .ordinal_codes_to_scores(obs, .ordinal_scores(fit, info)[info$ov_ordinal])

  by_eff <- if (identical(extreme_by, "auto")) (if (is_mg) "group" else "global") else extreme_by
  # the rule "se" uses the latent SD of each case's group, not a grouping of cases
  if (identical(rule_eff, "se")) by_eff <- NA_character_
  meta <- list(
    method          = method,
    fallback_method = if (do_correct) fallback_method else NA_character_,
    rule            = if (do_correct) rule_eff else NA_character_,
    by              = if (do_correct) by_eff else NA_character_,
    k               = if (do_correct) extreme_k else NA_real_,
    n_rows          = nrow(eta),
    n_corrected     = as.integer(n_corrected),
    transform       = isTRUE(transform)
  )

  .fs_finalize(
    rid       = unlist(rid_l, use.names = FALSE),
    gid       = gid,
    group     = if (is_mg) labels[gid] else rep(NA_character_, nrow(eta)),
    eta       = eta,
    se        = if (isTRUE(se)) se_mat else NULL,
    obs       = obs,
    corrected = if (isTRUE(flag_column)) corrected else NULL,
    metric    = if (isTRUE(diagnostics)) metric else NULL,
    prefix_se = prefix_se_fs,
    meta      = meta
  )
}
