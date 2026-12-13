#' Deprecated: factor scores of a lavaan model
#'
#' `lavPredict_parallel()` is deprecated; use [factor_scores()] instead. It now
#' calls `factor_scores()` and returns its result, so the output has the
#' columns of `factor_scores()`: `.rid`, `.gid`, `.group`, the factor scores,
#' their standard errors, the observed variables, and the columns requested
#' with `flag_column` and `diagnostics`.
#'
#' Differences from lavDiag 0.1.0:
#'
#' * The scores are computed by lavaan's own parallel scoring instead of row
#'   chunks under a `future` plan. `plan = "sequential"` still means no
#'   parallel processing; `"multisession"` and `"multicore"` have no effect
#'   (the backend is chosen as in [factor_scores()]). `chunk_size`, `progress`,
#'   `distinct` and `distinct_threshold` are ignored.
#' * The group of a case is in `.gid` and `.group` instead of a column named
#'   after the group variable.
#' * The rule used to detect extreme scores and the number of re-scored cases
#'   are in the attribute `lavdiag_fs_meta` instead of the column `.fs_rule`
#'   and the attribute `fs_n_corrected`.
#' * `type` other than `"lv"` in `...` is an error; call
#'   [lavaan::lavPredict()] for other kinds of predictions.
#'
#' @inheritParams factor_scores
#' @param extreme_rule One of `"auto"`, `"se"`, `"abs"`, `"z_by_se"`, `"mad"`; see
#'   [factor_scores()].
#' @param fallback_method Character; method of `lavaan::lavPredict()` for
#'   re-scoring flagged rows. Only `"EBM"` (the default) is supported. `"EMB"`,
#'   the first element of the former default `c("EMB", "EBM")`, is not a lavaan
#'   method; it is accepted with a deprecation warning and replaced by `"EBM"`.
#' @param plan One of `"auto"`, `"multisession"`, `"multicore"`,
#'   `"sequential"`. Only `"sequential"` has an effect: it computes the scores
#'   without parallel workers.
#' @param chunk_size,progress,distinct,distinct_threshold Ignored, with a
#'   warning when a value other than the default is supplied.
#' @param return_type `"list"` (default) or `"data"`; for multi-group models,
#'   return a list with one tibble per group, named by the group labels, or
#'   one tibble. Single-group models always give one tibble.
#'
#' @return For `return_type = "data"` and for single-group models, the tibble
#'   of [factor_scores()]. For multi-group models with `return_type = "list"`,
#'   a list of tibbles, one per group in the order of the model, with the
#'   attribute `lavdiag_fs_meta`.
#'
#' @examples
#' HS.model <- 'visual  =~ x1 + x2 + x3
#'              textual =~ x4 + x5 + x6
#'              speed   =~ x7 + x8 + x9'
#' fit <- lavaan::cfa(HS.model,
#'                    data = lavaan::HolzingerSwineford1939,
#'                    meanstructure = TRUE)
#' # Deprecated; the replacement is factor_scores(fit)
#' suppressWarnings(lavPredict_parallel(fit))
#' @export
lavPredict_parallel <- function(fit,
                                transform          = FALSE,
                                method             = "ml",
                                correct_extremes   = TRUE,
                                extreme_rule       = c("auto","se","abs","z_by_se","mad"),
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
  .Deprecated(
    new = "factor_scores", package = "lavDiag",
    msg = paste0(
      "lavPredict_parallel() is deprecated; use factor_scores() instead. ",
      "See help(\"lavPredict_parallel\") for the differences in the output."
    )
  )

  # lavaan has no method "EMB": the former default c("EMB", "EBM") always ended
  # up with "EBM" after a failed call
  if (is.character(fallback_method) && length(fallback_method) >= 1L &&
      identical(toupper(fallback_method[1L]), "EMB")) {
    warning("`fallback_method = \"EMB\"` is deprecated: lavaan has no method \"EMB\". ",
            "Using \"EBM\".", call. = FALSE)
    fallback_method <- "EBM"
  }
  extreme_rule <- match.arg(extreme_rule)
  extreme_by   <- match.arg(extreme_by)
  return_type  <- match.arg(return_type)
  distinct     <- match.arg(distinct)
  plan_given   <- !missing(plan)
  plan         <- match.arg(plan)

  # Arguments of the former chunked scoring
  ignored <- c(
    plan               = plan_given && plan %in% c("multisession", "multicore"),
    chunk_size         = !is.null(chunk_size),
    progress           = !isFALSE(progress),
    distinct           = !identical(distinct, "never"),
    distinct_threshold = !missing(distinct_threshold)
  )
  if (any(ignored)) {
    rlang::warn(paste0(
      "lavPredict_parallel() no longer uses: ",
      paste(names(ignored)[ignored], collapse = ", "),
      ". The factor scores are computed by factor_scores()."
    ))
  }

  dots <- list(...)
  if ("type" %in% names(dots)) {
    if (!identical(tolower(as.character(dots$type)), "lv")) {
      rlang::abort(paste0(
        "lavPredict_parallel() returns factor scores only (type = \"lv\"). ",
        "Call lavaan::lavPredict() for other kinds of predictions."
      ))
    }
    dots$type <- NULL
  }
  if ("transform" %in% names(dots)) {
    warning("Argument 'transform' should be supplied via lavPredict_parallel(transform=...). ",
            "Ignoring duplicate 'transform' in ...", call. = FALSE)
    dots$transform <- NULL
  }

  out <- do.call(factor_scores, c(
    list(
      fit              = fit,
      method           = method,
      se               = se,
      transform        = transform,
      correct_extremes = correct_extremes,
      extreme_rule     = extreme_rule,
      extreme_by       = extreme_by,
      extreme_k        = extreme_k,
      extreme_eps      = extreme_eps,
      fallback_method  = fallback_method,
      flag_column      = flag_column,
      diagnostics      = diagnostics,
      workers          = if (identical(plan, "sequential")) 1L else workers,
      prefix_se_fs     = prefix_se_fs
    ),
    dots
  ))

  if (identical(return_type, "data") || all(is.na(out$.group))) return(out)

  # Multi-group models: one plain tibble per group, in the order of the model
  meta   <- attr(out, "lavdiag_fs_meta", exact = TRUE)
  out    <- .fs_plain(out)
  groups <- unique(out$.group)
  res    <- lapply(groups, function(g) out[out$.group == g, , drop = FALSE])
  names(res) <- groups
  attr(res, "lavdiag_fs_meta") <- meta
  res
}
