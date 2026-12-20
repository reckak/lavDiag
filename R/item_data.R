#' Compute Empirical and Model-Based Item Curves with Fit Diagnostics
#'
#' @description
#' High-level wrapper that combines model-based (from `augment()`) and empirical
#' (from GAM fits) item-level predictions for continuous and ordinal indicators.
#' For each item, smooth GAM curves are estimated as functions of the latent
#' variables on which the item loads, optionally in a multi-group setup.
#'
#' The function returns the augmented dataset containing model-based and
#' empirical predictions (`original_data`), a table of item-level fit metrics
#' (`metrics`) and model-based and empirical curves on latent grids
#' (`new_data`). Metadata used by [item_plot()] are stored in the attribute
#' `lavdiag_item_meta`, so they do not clutter the printed result.
#'
#' @details
#' Internally, the function:
#' \enumerate{
#'   \item Verifies that the input `lavaan`/`blavaan` model converged and
#'         contains latent variables.
#'   \item Extracts factor loadings and thresholds per group.
#'   \item Builds the latent grids with [prepare()] (unless `store_fits = FALSE`).
#'   \item Runs parallelized GAM fitting (`mgcv::gam`) for each item and group,
#'         using either Gaussian, Beta, or ordinal (`ocat`) families; binary
#'         items under `ocat` get a logistic (`binomial`) GAM. Each latent
#'         variable enters as a smooth `s()` with the default basis dimension
#'         of mgcv (`k = 10`); when its factor scores take fewer distinct
#'         values in a group (e.g. a factor with three binary items has at most
#'         8), `k` is reduced to that number, and with two or fewer distinct
#'         values the latent variable enters linearly, with a warning. If each
#'         such score belongs to a single response pattern, the score
#'         determines the item responses and the empirical curves are unstable.
#'   \item Produces empirical item curves and agreement metrics between
#'         model-based and empirical predictions (R², RMSE, MAE, and penalized variants).
#'   \item Optionally, predicts the empirical curves on the latent grids, with
#'         the same GAM fits.
#' }
#'
#' @param fit A fitted `lavaan` or `blavaan` model object. Must include latent variables.
#' @param data Optional output of [factor_scores()] for `fit` (observed
#'   indicators and factor scores), to reuse instead of computing it. The list
#'   of tibbles per group that `lavPredict_parallel()` returned for multi-group
#'   models in lavDiag 0.1.0 is also accepted. It is passed to
#'   [augment()]. Raw data are not accepted: the empirical curves need the
#'   factor scores. If `NULL` (the default), `item_data()` calls
#'   `factor_scores(fit)` with its own `workers`, with factor-score
#'   standard errors (`se = TRUE`) for continuous-only models.
#' @param info Optional output of \code{\link{model_info}}. If `NULL`, it will be computed automatically.
#' @param remove Optional character vector of indicator names to exclude from the analysis.
#'   Useful when you want to omit specific items from empirical curve estimation and metrics.
#' @param level Numeric; confidence level for prediction intervals (default = 0.95).
#' @param max_cat Single number >= 2 (default `10`), coerced to integer. Used only
#'   when `fam_cont` is `"ocat"` (or an `mgcv::ocat()` family), i.e. when continuous
#'   indicators are fitted as ordered categories: a continuous item with more than
#'   `max_cat` distinct observed values is fitted with a Gaussian GAM instead, with
#'   a warning. Stored in `max_cat` of the attribute `lavdiag_item_meta`.
#' @param fam_cont A `mgcv` family object for continuous indicators
#'   (default = `mgcv::betar(link = "logit")`), or `"ocat"` to fit them as ordered
#'   categories (see `max_cat` and, for items with two values, `fam_ord`).
#' @param fam_ord Accepts either the string `"ocat"` or any valid `mgcv` family object for ordinal indicators.
#'   In mixed models, the function automatically selects the appropriate branch for each indicator type.
#'   With `"ocat"`, an item with only two observed categories in a group is fitted
#'   with `binomial(link = "logit")` instead: [mgcv::ocat()] needs at least three
#'   categories, and with two categories its model is a logistic regression.
#' @param gam_args_cont A named list of arguments passed to GAM fitting for continuous items.
#' @param gam_args_ord A named list of arguments passed to GAM fitting for ordinal items.
#' @param plan Parallelization backend; one of `"auto"`, `"multisession"`, `"multicore"`,
#'   `"sequential"`, `"cluster"`, or `"none"`. See section *Parallelization*.
#' @param workers Optional integer; number of local parallel workers. The default
#'   `NULL` uses `parallelly::availableCores(omit = 1)`; larger values than
#'   [parallelly::availableCores()] are reduced to it with a warning.
#' @param cluster An existing cluster, for example from `parallel::makeCluster()`.
#'   Required for `plan = "cluster"` and ignored otherwise. Worker counts and
#'   host names are not accepted here.
#' @param progress Logical; whether to display a progress bar (default = `FALSE`).
#' @param verbose Logical; whether to print progress messages (default = `TRUE`).
#' @param store_fits Logical; whether to compute the empirical curves on the
#'   latent grids of [prepare()] as well (`new_data`; default `TRUE`). With
#'   `FALSE`, no grid is built and `new_data` is `NULL`. The fitted GAM objects
#'   themselves are not returned in either case.
#'
#' @return
#' A list of class `lavdiag_item_data` with three elements:
#' \describe{
#'   \item{`original_data`}{A `tibble` with one row per case: the output of [augment()]
#'     with model-based predictions and CIs (`m_est_yhat_*`, `m_lwr_yhat_*`,
#'     `m_upr_yhat_*`) and residuals, plus empirical GAM predictions and CIs
#'     (`e_est_yhat_*`, `e_lwr_yhat_*`, `e_upr_yhat_*`) for each item.}
#'   \item{`metrics`}{A `tibble` with one row per group and item (columns `.gid`,
#'     `.group`, `item`, `type`, `n_eff`) and the agreement between model-based and
#'     empirical predictions:
#'     \itemize{
#'       \item `r2`, `rmse`, `mae`: agreement between model and empirical fits.
#'       \item `r2_pen`, `rmse_pen`, `mae_pen`: penalized variants accounting for model complexity.
#'       \item `c_m`, `c_e`, `k_eff`: model complexity (number of loadings plus the
#'         intercept or the thresholds of the item), empirical complexity (effective
#'         degrees of freedom of the GAM) and their sum.
#'     }}
#'   \item{`new_data`}{A `tibble` with the latent grids from [prepare()]: model-based
#'     curves (`m_est_<item>_<latent>`, `m_lwr_*`, `m_upr_*`) and empirical curves
#'     (`e_est_<item>_<latent>`, `e_lwr_*`, `e_upr_*`). `NULL` when
#'     `store_fits = FALSE` or when [prepare()] fails (with a warning).}
#' }
#' The attribute `lavdiag_item_meta`, read with
#' `attr(x, "lavdiag_item_meta")`, holds a list of metadata for [item_plot()]
#' and other downstream code: items and their types, latent variables, groups,
#' loading patterns, item ranges, category values, `max_cat` and the column
#' prefixes used above. Printing the result shows the three elements without
#' this attribute.
#'
#' When [mgcv::gam()] stops with an error for an item, the empirical curve of
#' that item (in that group) cannot be estimated: `item_data()` gives a warning
#' with the item and mgcv's message, and the empirical predictions, their CIs
#' and the agreement metrics of the item are `NA`. This happens, for example,
#' when the factor scores separate the response categories of an ordinal item
#' (almost) perfectly, as for an item that dominates its factor; the GAM then
#' has no finite estimate (mgcv: "inner loop 1; can't correct step size").
#'
#' mgcv does not always stop in that situation. `item_data()` therefore also
#' warns about ordinal and binary items whose fitted GAM gives the observed
#' category a probability of 1 (within 1e-8) for more than half of the cases
#' (a rule of thumb). Their results are returned, but the empirical curve is
#' close to a step function, and its agreement with the model-based curve
#' says little about model fit, because the factor scores mostly reflect the
#' item itself.
#'
#' Ordinal items, their model-based and empirical predictions and the category
#' values in the metadata (`ord_value_map`) are on the numeric codes of the
#' data the model was fitted to (e.g. 0, 1, 2), or 1, ..., K for non-numeric
#' category labels, as in [augment()] (`model_info(fit)$ov_ordinal_scores`).
#'
#' @section Parallelization:
#' The factor scores of models with ordinal items are computed first, by
#' [factor_scores()] with this call's `workers`: lavaan scores them in parallel
#' without futures, and only for data with at least 1000 distinct response
#' patterns unless `workers` is given. `plan = "sequential"` and `"none"` mean
#' no workers for this step. The latent grids ([prepare()]) and the GAM fits
#' (`furrr::future_map()` over groups and items) then run under one plan, set
#' once per call and restored afterwards:
#' \itemize{
#'   \item `"auto"` (default): a parallel plan you have set with [future::plan()]
#'     is used as is. Otherwise `"multisession"` with `workers` local workers.
#'     lavDiag cannot tell an explicit `future::plan(future::sequential)` from
#'     the default sequential plan; to run sequentially use `plan = "sequential"`.
#'     If `workers` is given, `"auto"` means `"multisession"` with that many workers.
#'   \item `"multisession"`, `"multicore"`: local workers, at most
#'     [parallelly::availableCores()] (which respects `mc.cores`, `MC_CORES`
#'     and job schedulers); one worker means sequential processing.
#'   \item `"sequential"`: no parallel processing.
#'   \item `"cluster"`: the cluster given in `cluster`.
#'   \item `"none"`: keep the current plan, whatever it is.
#' }
#'
#' @section Agreement Metrics:
#' \itemize{
#'   \item \deqn{R^2 = \mathrm{cor}^2(m, e)}
#'   \item \deqn{\mathrm{RMSE} = \sqrt{\frac{1}{n}\sum_{i=1}^{n} (m_i - e_i)^2}}
#'   \item \deqn{\mathrm{MAE} = \frac{1}{n}\sum_{i=1}^{n} |m_i - e_i|}
#' }
#'
#' @seealso
#' \code{\link{augment}}, \code{\link{prepare}}, \code{\link{model_info}},
#' \code{\link[mgcv]{gam}}, \code{\link[furrr]{future_map}}
#'
#' @family lavDiag-augmenters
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
#' idata
#'
#' # Metadata used by item_plot()
#' str(attr(idata, "lavdiag_item_meta"), max.level = 1)
#' }
#' @export
item_data <- function(fit,
                      data     = NULL,
                      info     = NULL,
                      remove   = NULL,
                      level    = 0.95,
                      max_cat  = 10L,
                      fam_cont = mgcv::betar(link = "logit"),
                      fam_ord  = "ocat",
                      gam_args_cont = list(method = "REML"),
                      gam_args_ord  = list(method = "REML",
                                           select = TRUE),
                      plan     = c("auto","multisession","multicore",
                                   "sequential","cluster","none"),
                      workers  = NULL,
                      cluster  = NULL,
                      progress = FALSE,
                      verbose  = TRUE,
                      store_fits = TRUE) {

  # max_cat controls how many unique observed values we still consider feasible for ocat
  # (mainly relevant when continuous indicators are treated as ocat)
  if (!is.numeric(max_cat) || length(max_cat) != 1L || !is.finite(max_cat) || max_cat < 2) {
    stop("'max_cat' must be a single numeric value >= 2.")
  }
  max_cat <- as.integer(max_cat)


  plan <- match.arg(plan)
  .validate_cluster(plan, cluster)
  vmsg <- function(...) { if (isTRUE(verbose)) message(...) }

  is_ocat_ord  <- (is.character(fam_ord)  && identical(fam_ord,  "ocat")) ||
    (isTRUE(inherits(fam_ord,  "family")) && identical(fam_ord$family,  "ocat"))
  is_ocat_cont <- (is.character(fam_cont) && identical(fam_cont, "ocat")) ||
    (isTRUE(inherits(fam_cont, "family")) && identical(fam_cont$family, "ocat"))
  is_ocat_any <- is_ocat_ord || is_ocat_cont

  vmsg("Starting item_data()...")
  .assert_lavaan_fit(fit, require_converged = TRUE, require_latent = TRUE, forbid_multilevel = TRUE)
  if (is.null(info)) info <- model_info(fit)

  if (!requireNamespace("mgcv", quietly = TRUE)) {
    stop("Package 'mgcv' is required for empirical curves.")
  }
  if (isTRUE(inherits(fam_cont, "family")) && identical(fam_cont$family, "Beta regression")) {
    vmgcv <- utils::packageVersion("mgcv")
    if (vmgcv < "1.8.31") {
      stop("mgcv >= 1.8-31 is required for mgcv::betar(). Installed: ", as.character(vmgcv))
    }
  }

  ov_all   <- info$observed_variables
  ov_cont  <- info$ov_continuous
  ov_ord   <- info$ov_ordinal

  # Optionally remove selected indicators from analysis
  if (!is.null(remove)) {
    if (!is.character(remove)) stop("'remove' must be a character vector of indicator names.")
    remove <- unique(remove)
    ov_all  <- setdiff(ov_all,  remove)
    ov_cont <- setdiff(ov_cont, remove)
    ov_ord  <- setdiff(ov_ord,  remove)
  }
  lats     <- info$latent_variables
  n_groups <- info$n_groups %||% 1L
  gvar     <- info$group_var %||% ".group"

  vmsg("Computing model-based curves (augment)...")
  aug_data <- data
  if (is.null(aug_data)) {
    # Same call as inside augment(), with this call's `workers`. lavaan scores
    # in parallel without futures (factor_scores()), so this runs before the
    # plan is set: the workers of the two steps never run at the same time.
    aug_data <- factor_scores(
      fit,
      se           = length(info$ov_ordinal) == 0L,
      prefix_se_fs = ".se_",
      info         = info,
      workers      = .fs_workers(plan, workers)
    )
  }

  # Set the plan once for the rest of the call. The latent grids (prepare())
  # and the GAM fits run under it, so at most one pool of workers is started.
  reset_plan <- .set_future_plan(plan = plan, workers = workers, cluster = cluster)
  on.exit(reset_plan(), add = TRUE)
  inner_plan <- .inner_plan()
  out <- augment(
    fit            = fit,
    data           = aug_data,
    info           = info,
    yhat = TRUE, ci = TRUE, resid = TRUE,
    se_yhat        = FALSE, ystar = FALSE, pr = FALSE,
    se_fs          = TRUE,
    prefix_yhat    = "m_est_yhat_",
    prefix_ci      = c("m_lwr_yhat_", "m_upr_yhat_"),
    col_layout     = "by_type"
  )
  vmsg("...augment done.")

  vmsg("Extracting loadings/thresholds & preparing per-group maps...")
  PE_raw <- lavaan::parameterEstimates(fit, standardized = FALSE)

  PE_sel <- PE_raw[PE_raw$op == "=~" & PE_raw$rhs %in% ov_all, , drop = FALSE]
  keep_cols <- intersect(c("group","lhs","rhs","est"), names(PE_sel))
  PE_L <- PE_sel[, keep_cols, drop = FALSE]
  if (!"group" %in% names(PE_L)) PE_L$group <- rep_len(1L, nrow(PE_L))

  tol <- 1e-10
  if (nrow(PE_L) == 0L) {
    loads_by_item_overall <- stats::setNames(vector("list", length(ov_all)), ov_all)
  } else {
    loads_by_item_overall <- tapply(seq_len(nrow(PE_L)), PE_L$rhs, function(idx) {
      lhs <- PE_L$lhs[idx]; est <- PE_L$est[idx]
      unique(lhs[is.finite(est) & abs(est) > tol])
    })
    loads_by_item_overall <- loads_by_item_overall[ov_all]
  }

  PE_by_group <- split(PE_L, PE_L$group)
  loads_by_item_by_group <- lapply(PE_by_group, function(PEg) {
    if (!nrow(PEg)) return(stats::setNames(vector("list", length(ov_all)), ov_all))
    li <- tapply(seq_len(nrow(PEg)), PEg$rhs, function(idx) {
      lhs <- PEg$lhs[idx]; est <- PEg$est[idx]
      unique(lhs[is.finite(est) & abs(est) > tol])
    })
    li[ov_all[!ov_all %in% names(li)]] <- list(NULL)
    li[ov_all]
  })

  PE_thr <- PE_raw[PE_raw$op == "|" & PE_raw$lhs %in% ov_all, , drop = FALSE]
  if (!"group" %in% names(PE_thr)) PE_thr$group <- rep_len(1L, nrow(PE_thr))

  thr_counts_by_group <- lapply(split(PE_thr, PE_thr$group), function(PEg) {
    if (!nrow(PEg)) {
      return(list(
        all  = stats::setNames(integer(length(ov_all)), ov_all),
        free = stats::setNames(integer(length(ov_all)), ov_all)
      ))
    }
    tabs_all <- tapply(PEg$lhs, PEg$lhs, length)
    tabs_free <- tapply(seq_len(nrow(PEg)), PEg$lhs, function(idx) {
      f <- PEg$free[idx]; length(unique(f[f > 0]))
    })

    all_vec  <- stats::setNames(integer(length(ov_all)), ov_all)
    free_vec <- stats::setNames(integer(length(ov_all)), ov_all)
    all_vec[names(tabs_all)]   <- as.integer(tabs_all)
    free_vec[names(tabs_free)] <- as.integer(tabs_free)

    list(all = all_vec, free = free_vec)
  })

  set_equal <- function(a, b) {
    if (length(a) != length(b)) return(FALSE)
    all(sort(a) == sort(b))
  }
  vary_by_group <- any(vapply(ov_all, function(j) {
    overall <- loads_by_item_overall[[j]]
    if (is.null(overall)) return(TRUE)
    any(!vapply(loads_by_item_by_group, function(li) {
      set_equal(li[[j]] %||% character(0L), overall %||% character(0L))
    }, logical(1L)))
  }, logical(1L)))
  loads <- list(overall = loads_by_item_overall, by_group = loads_by_item_by_group,
                vary_by_group = vary_by_group)
  vmsg("...loadings/thresholds processed.")

  # Category values of the ordinal items (e.g. 0, 1, 2 for items coded from 0;
  # 1..K for non-numeric labels); the observed columns of `out` use them too.
  ord_scores <- .ordinal_scores(fit, info)

  rng_by_item <- lapply(ov_all, function(j) {
    if (j %in% ov_ord && !is.null(ord_scores[[j]])) return(range(ord_scores[[j]]))
    if (!is.null(data) && j %in% names(data)) {
      x <- data[[j]]
    } else if (j %in% names(out)) {
      x <- out[[j]]
    } else {
      x <- NULL
    }
    if (is.null(x)) return(c(0,1))
    if (is.factor(x)) c(1L, nlevels(x)) else range(as.numeric(x), na.rm = TRUE, finite = TRUE)
  })
  names(rng_by_item) <- ov_all

  ord_value_map <- lapply(ov_all, function(j) {
    if (j %in% ov_ord && !is.null(ord_scores[[j]])) return(ord_scores[[j]])
    x <- if (!is.null(data) && j %in% names(data)) data[[j]] else out[[j]]
    if (is.null(x)) return(NULL)
    if (is.factor(x) || is.ordered(x)) {
      levs <- levels(x)
      suppressWarnings({ lev_num <- as.numeric(levs) })
      if (all(is.finite(lev_num))) lev_num else seq_len(nlevels(x))
    } else if (j %in% ov_ord) {
      sort(unique(as.numeric(x)))
    } else if (is_ocat_cont && (j %in% ov_cont)) {
      ux <- sort(unique(as.numeric(x)))
      ux <- ux[is.finite(ux)]
      if (length(ux) >= 2L) ux else NULL
    } else {
      NULL
    }
  })
  names(ord_value_map) <- ov_all

  rows_by_g <- if (".gid" %in% names(out)) lapply(seq_len(n_groups), function(g) which(out$.gid == g)) else list(seq_len(nrow(out)))
  names(rows_by_g) <- as.character(seq_len(n_groups))

  eta_cols <- intersect(lats, names(out))
  if (!length(eta_cols)) stop("Factor scores missing in data; cannot build empirical curves.")

  # Factor scores with fewer distinct values than the default basis dimension of
  # s() get a smaller basis (.gam_formula()). This happens with few categorical
  # items, e.g. three binary items give at most 8 response patterns. If each
  # score belongs to one pattern, it determines the item responses, the
  # empirical P(y | score) is 0 or 1 and the GAM fit is unstable: warn once.
  used_lats <- intersect(eta_cols, unique(unlist(c(loads_by_item_overall, loads_by_item_by_group))))
  few_scores <- unlist(lapply(seq_len(n_groups), function(g) {
    rows_g <- rows_by_g[[as.character(g)]]
    n_u <- vapply(used_lats, function(lv) {
      x <- out[[lv]][rows_g]
      length(unique(x[is.finite(x)]))
    }, integer(1L))
    n_u <- n_u[n_u < 10L]
    if (!length(n_u)) return(character(0L))
    where <- if (n_groups > 1L) {
      sprintf(", group %s", info$group_labels[g] %||% g)
    } else {
      ""
    }
    sprintf("%s (%d%s)", names(n_u), n_u, where)
  }))
  if (length(few_scores)) {
    warning(sprintf(paste0(
      "item_data(): factor scores with fewer than 10 distinct values: %s. ",
      "Their GAM smooths use a basis dimension k equal to the number of distinct ",
      "values (a linear term with 2 or fewer). When each score belongs to a single ",
      "response pattern, the item responses are determined by the score and the ",
      "empirical curves are unstable and of limited use."),
      paste(few_scores, collapse = ", ")), call. = FALSE)
  }

  # Latent grids of prepare(), built before the GAMs: they need the factor
  # scores only (ranges and means), and the workers predict the empirical
  # curves on them, so that no fitted GAM has to travel back to this process.
  new_data <- NULL
  if (store_fits) {
    vmsg("Building new_data via prepare() using original_data as input...")
    new_data <- tryCatch(
      prepare(
        fit   = fit,
        info  = info,
        data  = out,
        level = level,
        plan  = inner_plan
      ),
      error = function(e) {
        warning(sprintf("prepare() failed inside item_data(): %s", conditionMessage(e)), call. = FALSE)
        NULL
      }
    )
    if (!is.null(new_data)) vmsg("...prepare() done.") else vmsg("...prepare() failed (see warning).")
    if (!is.null(new_data) && !all(c(".gid", ".latent_var") %in% names(new_data))) {
      warning("new_data lacks .gid or .latent_var; skipping empirical predictions for new_data.")
      grid_ok <- FALSE
    } else {
      grid_ok <- !is.null(new_data)
    }
  } else {
    grid_ok <- FALSE
  }

  vmsg(sprintf("Fitting empirical GAM curves (%d group%s)...", n_groups, ifelse(n_groups > 1, "s", "")))

  # One task per (draw, group, item): the group varies fastest, then the item.
  # Each task carries its own data (the item and its latent variables for the
  # cases of the group, and the grid rows of the group), not the whole table.
  tasks <- expand.grid(g = seq_len(n_groups), j = ov_all, d = 1L,
                       KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  task_list <- lapply(seq_len(nrow(tasks)), function(ii) {
    g <- tasks$g[[ii]]
    j <- tasks$j[[ii]]
    rows_g <- rows_by_g[[as.character(g)]]
    if (!length(rows_g) || !j %in% names(out)) return(NULL)
    rel_raw  <- .item_rel_lats(g, j, loads)
    rel_lats <- intersect(rel_raw %||% eta_cols, eta_cols)
    if (!length(rel_lats)) return(NULL)
    list(d = tasks$d[[ii]], g = g, j = j, rel_lats = rel_lats,
         df = out[rows_g, c(j, rel_lats), drop = FALSE],
         grid = if (grid_ok) .item_data_grid_rows(new_data, g, rel_raw))
  })

  spec <- list(
    level = level, max_cat = max_cat,
    fam_cont = fam_cont, fam_ord = fam_ord,
    is_ocat_any = is_ocat_any, is_ocat_cont = is_ocat_cont,
    ov_cont = ov_cont, ov_ord = ov_ord,
    rng_by_item = rng_by_item, ord_value_map = ord_value_map,
    gam_args_cont = gam_args_cont, gam_args_ord = gam_args_ord
  )
  task_results <- furrr::future_map(
    task_list,
    .item_data_fit,
    spec = spec,
    .options  = furrr::furrr_options(
      seed     = TRUE,
      packages = c("mgcv", "stats")
    ),
    .progress = progress
  )
  rm(task_list)

  failed <- Filter(function(res) !is.null(res$error), task_results)
  failed <- lapply(failed, function(res) {
    list(g = res$g, j = res$j, message = res$error,
         group = if (n_groups > 1L) as.character(info$group_labels[res$g] %||% res$g) else NULL)
  })
  if (length(failed)) warning(.gam_fit_warning(failed), call. = FALSE)

  # Fits that mgcv returned although the scores (almost) determine the item
  # responses (.gam_separation()): the results are kept, with a warning
  separated <- Filter(function(res) isTRUE(res$sep > .gam_separation_share), task_results)
  separated <- lapply(separated, function(res) {
    list(j = res$j, share = res$sep,
         group = if (n_groups > 1L) as.character(info$group_labels[res$g] %||% res$g) else NULL)
  })
  if (length(separated)) warning(.gam_separation_warning(separated), call. = FALSE)

  out <- .item_data_write_cases(out, task_results, rows_by = list(rows_by_g))
  vmsg("Empirical GAM curves done.")

  is_num <- vapply(out, is.numeric, logical(1L))
  keep_int <- names(out) %in% c(".rid", ".gid")
  to_double <- is_num & !keep_int
  for (nm in names(out)[to_double]) out[[nm]] <- as.double(out[[nm]])

  vmsg("Computing agreement metrics (r2, rmse, mae, penalized variants)...")
  metrics_tbl <- .item_data_metrics(
    out, task_results, rows_by = list(rows_by_g), ov_all = ov_all, ov_cont = ov_cont,
    n_groups = n_groups, gvar = gvar, info = info, loads = loads,
    thr_counts_by_group = thr_counts_by_group
  )
  vmsg("...metrics done.")

  if (!is.null(new_data) && store_fits) {
    vmsg("Scoring empirical predictions for new_data latent grids...")
    if (grid_ok) {
      new_data <- .item_data_write_grid(new_data, task_results, ov_all = ov_all,
                                        n_groups = n_groups)
    }
    # Items whose GAM could not be fitted keep their columns, filled with NA
    for (f in failed) {
      rel_lats <- .item_rel_lats(f$g, f$j, loads)
      for (k in intersect(rel_lats, unique(as.character(new_data$.latent_var)))) {
        for (cn in paste0(c("e_est_", "e_lwr_", "e_upr_"), f$j, "_", k)) {
          if (!cn %in% names(new_data)) new_data[[cn]] <- NA_real_
        }
      }
    }
    vmsg("...empirical predictions for new_data done.")
  }


  vmsg("Assembling final output list...")

  # Store metadata so downstream plotting functions don't need to guess column names
  # or rebuild item/latent mappings.
  meta <- list(
    .meta_version = 1L,
    items         = ov_all,
    ov_cont       = ov_cont,
    ov_ord        = ov_ord,
    latent        = lats,
    n_groups      = n_groups,
    group_var     = gvar,
    group_labels  = if (!is.null(metrics_tbl) && nrow(metrics_tbl)) {
      tmp <- unique(metrics_tbl[, c(".gid", ".group"), drop = FALSE])
      stats::setNames(as.character(tmp$.group), as.character(tmp$.gid))
    } else NULL,
    vary_by_group = isTRUE(vary_by_group),
    loads_overall = as.list(loads_by_item_overall),
    loads_by_group = as.list(loads_by_item_by_group),
    rng_by_item   = rng_by_item,
    ord_value_map = ord_value_map,
    max_cat       = max_cat,
    prefixes = list(
      original = list(
        model     = c(est = "m_est_yhat_", lwr = "m_lwr_yhat_", upr = "m_upr_yhat_"),
        empirical = c(est = "e_est_yhat_", lwr = "e_lwr_yhat_", upr = "e_upr_yhat_")
      ),
      new_data = list(
        model     = c(est = "m_est_", lwr = "m_lwr_", upr = "m_upr_"),
        empirical = c(est = "e_est_", lwr = "e_lwr_", upr = "e_upr_")
      )
    )
  )

  # The metadata go into an attribute, not an element, so that printing the
  # result (see print.lavdiag_item_data()) does not dump them to the console.
  res <- list(
    original_data = tibble::as_tibble(out),
    metrics       = metrics_tbl,
    new_data      = new_data
  )
  attr(res, "lavdiag_item_meta") <- meta
  class(res) <- c("lavdiag_item_data", "list")

  return(res)
}
