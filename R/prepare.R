#' Prepare smooth latent grids + model-based item curves (continuous, ordinal, or mixed)
#'
#' @description
#' Unified, robust wrapper that constructs synthetic latent-score grids and
#' model-based item curves for fitted `lavaan`/`blavaan` models. It runs the
#' internal branch for each indicator type present in the model:
#' - **Continuous branch** (for continuous indicators) and
#' - **Ordinal branch** (for ordinal indicators).
#'
#' For mixed models both branches run and their outputs are joined on shared ID columns.
#' The function is designed to avoid manual handling of factor-score data or group
#' columns; that logic is delegated to sub-functions.
#'
#' @details
#' **Routing**
#' - Calls internal functions `.prepare_continuous()` and `.prepare_ordinal()` for continuous and ordinal items, respectively,
#'   each only if the model has indicators of that type (`info$ov_continuous`, `info$ov_ordinal`).
#' - Reuses `info` (from `model_info()`) and `data` (from `factor_scores()`) when provided, so each is computed at most once.
#'
#' **Merging**
#' - If only one branch applies, returns that result.
#' - If both apply, performs a `dplyr::full_join()` using shared keys among
#'   `c(".rid", ".gid", ".group", ".latent_var")` when available, otherwise on the
#'   intersection of column names.
#' - To prevent duplicated factor-score columns (e.g., `A.x`, `E.y`), the latent
#'   columns are kept from the **continuous** branch and dropped from the ordinal
#'   branch before the join.
#'
#' **Column semantics**
#' - Leading ID columns: `.rid`, `.gid`, `.group`, `.latent_var`.
#' - Latent columns follow directly after `.latent_var`.
#' - Continuous/ordinal model-based outputs use the common
#'   `m_est_*`, `m_lwr_*`, `m_upr_*` naming convention.
#' - For ordinal items, `m_est_*` is the expected item score on the numeric
#'   codes of the fitted data (e.g. 0, 1, 2), or 1, ..., K for non-numeric
#'   category labels, as in [augment()] (`model_info(fit)$ov_ordinal_scores`).
#'
#' @param fit A fitted `lavaan`/`blavaan` object.
#' @param data Optional factor-score table to reuse (either a single data frame
#'   or a per-group list) as returned by `factor_scores()`.
#'   If `NULL`, factor scores are obtained on demand by the sub-functions.
#' @param info Optional list from `model_info(fit)`. If `NULL`, it is computed once
#'   and forwarded to both branches.
#' @param plan Parallelization backend for the **ordinal** branch; one of
#'   `c("auto", "none", "multisession", "multicore", "sequential", "cluster")`.
#'   The continuous branch is fast and does not use futures. `"auto"` (default)
#'   uses a parallel plan you have set with [future::plan()] as is, and
#'   otherwise `"multisession"` with `workers` local workers. lavDiag cannot
#'   tell an explicit `future::plan(future::sequential)` from the default
#'   sequential plan; to run sequentially use `plan = "sequential"`.
#'   `"none"` keeps the current plan and computes the ordinal curves without futures.
#' @param workers Optional integer; number of local workers for `"auto"`,
#'   `"multisession"` and `"multicore"`. The default `NULL` uses
#'   `parallelly::availableCores(omit = 1)`; larger values than
#'   [parallelly::availableCores()] are reduced to it with a warning. If given
#'   with `plan = "auto"`, a `"multisession"` plan with that many workers is used.
#' @param cluster An existing cluster, for example from `parallel::makeCluster()`.
#'   Required for `plan = "cluster"` and ignored otherwise. Worker counts and
#'   host names are not accepted here.
#' @param ... Additional arguments passed unchanged to both sub-functions (e.g.,
#'   `level`, `vcov_type`, `length.out`, `other_latents`, `latent_var_as_factor`,
#'   `se`, `se_summary`, `grid_range`). `grid_range` fixes the range of the
#'   grid of some latent variables: a data frame with one row per group and
#'   latent variable and the columns `.gid` (group number, 1, 2, ... in the
#'   order of the groups in the model), `.latent_var` (name of the latent
#'   variable), `lower` and `upper` (finite numbers, `lower < upper`). The
#'   grid of such a latent variable runs from `lower` to `upper` in that
#'   group; the other latent variables, and all of them without `grid_range`
#'   (the default), span the range of their factor scores in `data`.
#'   [item_data()] uses it with plausible values (see there).
#'
#' @return A tibble. For mixed models, it is the full join of the two branches
#'   using shared ID columns (see **Merging**). For single-type models, it is the
#'   single applicable branch.
#'
#' @section Parallelization:
#' - The plan is set only for the duration of the call and the previous plan is
#'   restored afterwards. External clusters are respected only with
#'   `plan = "cluster"`. Local workers never exceed
#'   [parallelly::availableCores()], which respects `mc.cores`, `MC_CORES` and
#'   job schedulers.
#' - When `data` is `NULL` and the model has ordinal indicators, the factor
#'   scores are computed first by [factor_scores()] with this call's `workers`,
#'   without futures (`plan = "sequential"` and `"none"` mean no workers for
#'   this step).
#'
#' @section Errors and warnings:
#' - If a branch that applies to the model fails, `prepare()` stops with an
#'   error that names the branch and includes the original error.
#' - When continuous and ordinal outputs have no shared columns, a row bind is
#'   returned with a `.source` column and a warning is issued.
#'
#' @seealso
#' Internal helpers .prepare_continuous() and .prepare_ordinal() (not exported);
#' see also `model_info()` and `factor_scores()`.
#'
#' @examples
#' # --- Continuous example --------------------------------------------------
#' HS.model <- 'visual  =~ x1 + x2 + x3
#'              textual =~ x4 + x5 + x6
#'              speed   =~ x7 + x8 + x9'
#' fit <- lavaan::cfa(HS.model,
#'                    data = lavaan::HolzingerSwineford1939,
#'                    meanstructure = TRUE)
#' prepare(fit)
#'
#' \donttest{
#' # --- Ordinal example (discretize by quantiles; 5 ordered categories) -----
#' ord_items <- paste0("x", 1:9)
#' HS_ord <- lavaan::HolzingerSwineford1939
#' for (v in ord_items) {
#'   q <- stats::quantile(HS_ord[[v]], probs = seq(0, 1, length.out = 6), na.rm = TRUE)
#'   q <- unique(q)  # guard against duplicate cut points
#'   HS_ord[[v]] <- as.ordered(cut(HS_ord[[v]], breaks = q, include.lowest = TRUE))
#' }
#'
#' fit_ord <- lavaan::cfa(
#'   HS.model,
#'   data             = HS_ord,
#'   ordered          = ord_items,
#'   estimator        = "WLSMV",
#'   parameterization = "delta",
#'   meanstructure    = TRUE
#' )
#' prepare(fit_ord)
#'
#' # --- Mixed example (x1–x3 ordinal, others continuous) --------------------
#' mix_ord <- c("x1","x2","x3")
#' HS_mix  <- lavaan::HolzingerSwineford1939
#' for (v in mix_ord) {
#'   q <- stats::quantile(HS_mix[[v]], probs = seq(0, 1, length.out = 6), na.rm = TRUE)
#'   q <- unique(q)
#'   HS_mix[[v]] <- as.ordered(cut(HS_mix[[v]], breaks = q, include.lowest = TRUE))
#' }
#'
#' fit_mix <- lavaan::cfa(
#'   HS.model,
#'   data             = HS_mix,
#'   ordered          = mix_ord,
#'   estimator        = "WLSMV",
#'   parameterization = "delta",
#'   meanstructure    = TRUE
#' )
#' prepare(fit_mix)
#' }
#'
#' @family lavDiag-augmenters
#' @export

prepare <- function(fit,
                    data = NULL,
                    info = NULL,
                    plan = c("auto","none","multisession","multicore","sequential","cluster"),
                    workers = NULL,
                    cluster = NULL,
                    ...) {
  plan <- match.arg(plan)
  .validate_cluster(plan, cluster)

  # Model info
  if (is.null(info)) info <- model_info(fit)
  eta_cols <- info$latent_variables
  has_cont <- length(info$ov_continuous) > 0L
  has_ord  <- length(info$ov_ordinal)    > 0L
  if (!has_cont && !has_ord) {
    rlang::abort("The model has no observed indicators.")
  }

  # Factor scores, computed once for both branches; both then request them
  # without SEs. Only models with ordinal items are scored in parallel, by
  # lavaan and without futures (factor_scores()), so this runs before the plan
  # is set: the workers of the two steps never run at the same time.
  if (is.null(data) && has_ord) {
    data <- factor_scores(fit, se = FALSE, prefix_se_fs = ".se_", info = info,
                          workers = .fs_workers(plan, workers))
  }

  # Parallel plan: set once for the whole call; the ordinal branch runs under it.
  reset_plan <- .set_future_plan(plan = plan, workers = workers, cluster = cluster)
  on.exit(reset_plan(), add = TRUE)
  inner_plan <- .inner_plan()

  # Branches: run only those that apply to the model. An error in a branch
  # stops prepare() and keeps the original condition as its parent.
  prepare_env <- rlang::current_env()
  run_branch <- function(label, expr) {
    tryCatch(expr, error = function(e) {
      rlang::abort(
        sprintf("Computing the model-implied curves of the %s indicators failed.", label),
        parent = e,
        call   = prepare_env
      )
    })
  }

  p_cont <- if (has_cont) {
    run_branch("continuous", .prepare_continuous(fit, data = data, info = info, ...))
  }
  p_ord <- if (has_ord) {
    run_branch("ordinal", .prepare_ordinal(fit, data = data, info = info,
                                           plan = if (plan == "none") "none" else inner_plan,
                                           ...))
  }

  if (is.null(p_cont)) return(p_ord)
  if (is.null(p_ord))  return(p_cont)

  # Keep canonical factor-score columns (A, E, ...) only from the continuous branch
  if (length(eta_cols)) {
    p_ord <- dplyr::select(p_ord, -dplyr::any_of(eta_cols))
  }

  # Join
  id_candidates <- c(".rid", ".gid", ".group", ".latent_var")
  ids_cont <- intersect(id_candidates, colnames(p_cont))
  ids_ord  <- intersect(id_candidates, colnames(p_ord))
  by_ids   <- intersect(ids_cont, ids_ord)
  by <- if (length(by_ids)) by_ids else intersect(colnames(p_cont), colnames(p_ord))

  out <- if (!length(by)) {
    rlang::warn("Continuous and ordinal outputs have no shared columns - returning row bind.")
    dplyr::bind_rows(p_cont, p_ord, .id = ".source")
  } else {
    # With latent columns removed from p_ord, no A.x/E.y suffixes will be created
    dplyr::full_join(p_cont, p_ord, by = by)
  }

  id_front <- intersect(c(".rid", ".gid", ".group", ".latent_var"), colnames(out))
  if (length(id_front)) out <- dplyr::relocate(out, dplyr::all_of(id_front))
  out
}
