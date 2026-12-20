#' Prepare model-based item curves for ordinal indicators (fast version)
#'
#' Drop-in replacement for `prepare_ordinal()` focused on speed while preserving
#' output structure and column names (`m_est_*`, `m_lwr_*`, `m_upr_*`).
#'
#' Speed keys:
#' - Pre-index rows per (group, latent) only once.
#' - Measurement parameters and their delta-method covariances per item come
#'   from `.ordinal_params()` (ordinal_helpers.R), computed once.
#' - Align measurement pieces once per group.
#' - Scoped writes: compute in chunks and write to output in one pass.
#' - Optional parallelization over (group × item) via `future.apply` and your
#'   `.set_future_plan()` helper.
#'
#' @param fit lavaan object
#' @param info Optional `model_info(fit)` list
#' @param data Optional factor-score data (data.frame or list per group)
#' @param level CI level (default 0.95)
#' @param vcov_type Optional `lavaan::vcov()` type
#' @param length.out Grid length per latent (default 100)
#' @param other_latents Baseline for non-focal latents: "mean" (default) or "zero"
#' @param latent_var_as_factor Encode `.latent_var` as factor
#' @param se Compute delta-method SEs for expectations (default TRUE)
#' @param se_summary Summary for FS SEs across individuals: "median" or "mean"
#' @param plan Future plan: one of c("auto","none","multisession","multicore","sequential","cluster"),
#'   see `.set_future_plan()`. `"none"` keeps the current plan and computes without futures.
#' @param workers Optional number of local workers (default `parallelly::availableCores(omit = 1)`)
#' @param cluster Optional cluster (for plan = "cluster")
#' @param grid_range Optional data frame that fixes the range of the grid for
#'   some (group x latent) blocks: columns `.gid`, `.latent_var`, `lower`,
#'   `upper` (see `.check_grid_range()`). Other blocks, and all blocks when
#'   `NULL` (default), use the range of the factor scores in `data`.
#'
#' @return tibble like the original `prepare_ordinal()`
#' @noRd
#' @importFrom rlang .data
#' @keywords internal
.prepare_ordinal <- function(fit,
                             info                  = NULL,
                             data                  = NULL,
                             level                 = 0.95,
                             vcov_type             = NULL,
                             length.out            = 100L,
                             other_latents         = c("mean", "zero"),
                             latent_var_as_factor  = TRUE,
                             se                    = TRUE,
                             se_summary            = c("median","mean"),
                             plan                  = c("auto","none","multisession","multicore","sequential","cluster"),
                             workers               = NULL,
                             cluster               = NULL,
                             grid_range            = NULL) {

  # -- Assertions --------------------------------------------------------------
  .assert_lavaan_fit(
    fit,
    require_converged     = TRUE,
    require_latent        = TRUE,
    require_meanstructure = NA,
    require_measurement   = "lambda",
    forbid_multilevel     = TRUE
  )

  other_latents <- match.arg(other_latents)
  se_summary    <- match.arg(se_summary)
  plan          <- match.arg(plan)
  stopifnot(is.numeric(length.out), length(length.out) == 1L, is.finite(length.out))
  length.out <- as.integer(length.out)
  if (length.out < 2L) rlang::abort("`length.out` must be >= 2.")

  prefix_se  <- ".se_"
  compute_se <- isTRUE(se)

  # -- Model info --------------------------------------------------------------
  if (is.null(info)) info <- model_info(fit)
  ov_ord       <- info$ov_ordinal
  latent_names <- info$latent_variables
  n_groups     <- info$n_groups %||% 1L
  gvar         <- info$group_var %||% ".group"
  g_labels     <- info$group_labels %||% as.character(seq_len(n_groups))

  if (length(ov_ord) == 0L) rlang::abort("No ordinal indicators in the model.")
  if (length(latent_names) == 0L) rlang::abort("No latent variables detected.")
  grid_range <- .check_grid_range(grid_range, n_groups, latent_names)

  # -- Factor scores for ranges (and optional SE summaries) --------------------
  # Computed without futures (factor_scores()), before the plan is set
  fs_df <- if (is.null(data)) {
    factor_scores(fit, se = FALSE, prefix_se_fs = prefix_se, info = info,
                  workers = .fs_workers(plan, workers))
  } else data
  # Plain table: the class and metadata of factor_scores() are not needed here
  fs_df <- .fs_plain(fs_df)

  # -- Parallel plan -----------------------------------------------------------
  if (plan != "none") {
    reset_plan <- .set_future_plan(plan = plan, workers = workers, cluster = cluster)
    on.exit(reset_plan(), add = TRUE)
  }

  # Allow per-group list input
  if (is.list(fs_df) && !is.data.frame(fs_df)) {
    fs_list <- fs_df
    fs_df <- dplyr::bind_rows(lapply(seq_along(fs_list), function(i) {
      df_g <- tibble::as_tibble(fs_list[[i]])
      gid  <- if (length(names(fs_list))) match(names(fs_list)[i], g_labels) else i
      if (is.na(gid)) gid <- i
      if (!".gid"   %in% names(df_g)) df_g$.gid   <- gid
      if (!".group" %in% names(df_g)) df_g$.group <- g_labels[gid]
      df_g
    }))
  }

  # Ensure group column is present/known
  if (n_groups > 1L && !gvar %in% names(fs_df)) {
    if (".group" %in% names(fs_df)) gvar <- ".group" else
      rlang::abort(paste0("Expected group column '", gvar, "' not found in factor-score data."))
  }

  # Normalize .group/.gid bookkeeping
  if (n_groups > 1L) {
    fs_df$.group <- as.character(fs_df[[gvar]])
    fs_df$.gid   <- as.integer(stats::setNames(seq_along(g_labels), g_labels)[fs_df$.group])
  } else {
    fs_df$.group <- g_labels[1L]
    fs_df$.gid   <- 1L
  }

  # -- Helpers -----------------------------------------------------------------
  rng_or_fallback <- function(x) {
    x <- x[is.finite(x)]
    if (!length(x)) return(c(-3, 3))
    r <- range(x)
    if (!is.finite(r[1]) || !is.finite(r[2]) || r[1] == r[2]) c(-3, 3) else r
  }

  # Group means of latents if requested
  means_by_g <- NULL
  if (identical(other_latents, "mean")) {
    means_by_g <- fs_df |>
      dplyr::group_by(.data$.gid) |>
      dplyr::summarise(
        dplyr::across(dplyr::all_of(latent_names), ~mean(.x[is.finite(.x)]), .names = "{.col}"),
        .groups = "drop"
      )
  }

  # Optional group-wise summaries of FS SEs
  present_se <- intersect(paste0(prefix_se, latent_names), names(fs_df))
  se_summ <- NULL
  if (compute_se && length(present_se) > 0L) {
    fun <- if (se_summary == "median") stats::median else mean
    se_summ <- fs_df |>
      dplyr::group_by(.data$.gid) |>
      dplyr::summarise(
        dplyr::across(dplyr::all_of(present_se), ~fun(.x[is.finite(.x)]), .names = "{.col}"),
        .groups = "drop"
      )
  }

  # -- Build the synthetic grid ------------------------------------------------
  grid_list <- vector("list", n_groups * length(latent_names))
  idx <- 0L
  for (g in seq_len(n_groups)) {
    base_vec <- stats::setNames(numeric(length(latent_names)), latent_names)
    if (!is.null(means_by_g)) {
      mu_row <- means_by_g[means_by_g$.gid == g, , drop = FALSE]
      if (nrow(mu_row) == 1L) for (ln in latent_names) base_vec[[ln]] <- as.numeric(mu_row[[ln]])
    }
    fs_g <- fs_df[fs_df$.gid == g, latent_names, drop = FALSE]
    for (k in seq_along(latent_names)) {
      kname <- latent_names[k]
      r_gk  <- .grid_range_of(grid_range, g, kname, rng_or_fallback(fs_g[[kname]]))
      seq_k <- seq(from = r_gk[1], to = r_gk[2], length.out = length.out)
      mat   <- matrix(base_vec, nrow = length.out, ncol = length(base_vec), byrow = TRUE)
      colnames(mat) <- names(base_vec)
      mat[, kname]  <- seq_k

      tb <- tibble::tibble(
        .gid        = g,
        .group      = g_labels[g],
        .latent_var = if (isTRUE(latent_var_as_factor)) factor(kname, levels = latent_names) else kname,
        !!!as.data.frame(mat, stringsAsFactors = FALSE)
      )

      # attach per-group FS SE summaries as constants
      if (!is.null(se_summ)) {
        se_row <- se_summ[se_summ$.gid == g, , drop = FALSE]
        if (nrow(se_row) == 1L) {
          for (ln in latent_names) {
            nm <- paste0(prefix_se, ln)
            if (nm %in% names(se_row)) tb[[nm]] <- rep(as.numeric(se_row[[nm]]), length.out)
          }
        }
      }

      idx <- idx + 1L
      grid_list[[idx]] <- tb
    }
  }

  out <- dplyr::bind_rows(grid_list)
  out$.rid <- seq_len(nrow(out))

  # -- Column ordering ---------------------------------------------------------
  out <- out |>
    dplyr::relocate(".rid", .before = 1) |>
    dplyr::relocate(".gid", .after = ".rid") |>
    dplyr::relocate(".group", .after = ".gid") |>
    dplyr::relocate(".latent_var", .after = ".group") |>
    dplyr::relocate(dplyr::all_of(latent_names), .after = ".latent_var")

  if (!is.null(se_summ)) {
    se_cols <- paste0(prefix_se, latent_names)
    se_cols <- se_cols[se_cols %in% names(out)]
    if (length(se_cols)) {
      out <- dplyr::relocate(out, dplyr::all_of(se_cols),
                             .after = dplyr::all_of(latent_names[length(latent_names)]))
    }
  }

  # -- Row indices per (g, k) block -------------------------------------------
  if (is.factor(out$.latent_var)) {
    lv_levels <- levels(out$.latent_var)
    lv_int    <- as.integer(out$.latent_var)
    rows_idx <- lapply(seq_len(n_groups), function(g) {
      rg <- out$.gid == g
      stats::setNames(lapply(latent_names, function(kname) {
        k_int <- match(kname, lv_levels)
        which(rg & lv_int == k_int)
      }), latent_names)
    })
  } else {
    rows_idx <- lapply(seq_len(n_groups), function(g) {
      rg <- out$.gid == g
      stats::setNames(lapply(latent_names, function(kname) which(rg & out$.latent_var == kname)), latent_names)
    })
  }

  # -- vcov for delta-method ---------------------------------------------------
  if (compute_se) {
    V <- tryCatch({ if (is.null(vcov_type)) lavaan::vcov(fit) else lavaan::vcov(fit, type = vcov_type) }, error = function(e) NULL)
    if (is.null(V)) rlang::abort("vcov(fit) is not available; cannot compute delta-method CIs for ordinals.")
  } else {
    V <- NULL
  }

  zcrit <- if (compute_se) stats::qnorm(1 - (1 - level)/2) else NA_real_

  # -- Measurement parameters of the ordinal items (see ordinal_helpers.R) -----
  # Thresholds tau, intercepts nu, loadings and residual SD sqrt(theta_jj) of y*
  # per group and item (under both parameterizations), and with `V` the
  # covariance matrix of each item's parameters for the delta method.
  par_by_g <- .ordinal_params(fit, info = info, V = V)

  base_eta_by_g <- lapply(seq_len(n_groups), function(g) {
    base <- stats::setNames(rep(0, length(latent_names)), latent_names)
    if (identical(other_latents, "mean") && !is.null(means_by_g)) {
      mu_row <- means_by_g[means_by_g$.gid == g, , drop = FALSE]
      if (nrow(mu_row) == 1L) for (ln in latent_names) base[[ln]] <- as.numeric(mu_row[[ln]])
    }
    base
  })

  # -- Precompute non-zero loading sets per (g,k) ------------------------------
  nz_j_by_gk <- vector("list", n_groups)
  for (g in seq_len(n_groups)) {
    lam_g <- t(vapply(ov_ord, function(j) {
      p <- par_by_g[[g]][[j]]
      if (is.null(p)) rep(0, length(latent_names)) else unname(p$lambda)
    }, numeric(length(latent_names))))
    lam_g <- matrix(lam_g, nrow = length(ov_ord), ncol = length(latent_names))
    nz_j_by_k <- vector("list", length(latent_names))
    for (k in seq_along(latent_names)) {
      nz_j_by_k[[k]] <- which(is.finite(lam_g[, k]) & lam_g[, k] != 0)
    }
    nz_j_by_gk[[g]] <- nz_j_by_k
  }

  # -- Tasks & chunking --------------------------------------------------------
  tasks_gk <- expand.grid(g = seq_len(n_groups), k = seq_along(latent_names), KEEP.OUT.ATTRS = FALSE)
  idx_all  <- seq_len(nrow(tasks_gk))
  chunk_sz <- 32L
  splits   <- split(idx_all, (seq_along(idx_all) - 1L) %/% chunk_sz)

  compute_one_gk <- function(g, k) {
    k_name <- latent_names[k]
    rows_k <- rows_idx[[g]][[k_name]]
    if (!length(rows_k)) return(NULL)

    # Grid of latent values: the focal latent varies, the others stay at base
    eta_k    <- out[[k_name]][rows_k]
    base_eta <- base_eta_by_g[[g]]
    eta_mat  <- matrix(base_eta, nrow = length(rows_k), ncol = length(latent_names),
                       byrow = TRUE, dimnames = list(NULL, latent_names))
    eta_mat[, k_name] <- eta_k

    jj_vec <- nz_j_by_gk[[g]][[k]]
    if (!length(jj_vec)) return(NULL)

    out_chunks <- vector("list", length(jj_vec))

    for (idx_j in seq_along(jj_vec)) {
      jj <- jj_vec[idx_j]
      j  <- ov_ord[jj]

      par_j <- par_by_g[[g]][[j]]
      if (is.null(par_j)) { out_chunks[[idx_j]] <- NULL; next }
      # Category values: the item's numeric codes, else 1..m (as in augment())
      scores <- par_j$scores

      # E[Y | eta] on the grid and its delta-method SE (ordinal_helpers.R)
      pred_j <- .ordinal_predict(par_j, eta_mat, scores = scores, se = compute_se)
      mu_vec <- pred_j$mu
      se_mu  <- pred_j$se

      base  <- paste0(j, "_", k_name)
      nm_e  <- paste0("m_est_", base)
      nm_l  <- paste0("m_lwr_", base)
      nm_u  <- paste0("m_upr_", base)

      out_chunks[[idx_j]] <- list(
        rows = rows_k, nm_e = nm_e, nm_l = nm_l, nm_u = nm_u,
        est = mu_vec,
        lwr = if (compute_se) mu_vec - zcrit * se_mu else rep(NA_real_, length(rows_k)),
        upr = if (compute_se) mu_vec + zcrit * se_mu else rep(NA_real_, length(rows_k))
      )
    }

    out_chunks
  }

  # -- Execute tasks (sequential or future) ------------------------------------
  parts <- if (plan == "none") {
    lapply(splits, function(ix) lapply(ix, function(ii) compute_one_gk(tasks_gk$g[ii], tasks_gk$k[ii])))
  } else {
    if (!requireNamespace("future.apply", quietly = TRUE)) {
      rlang::abort("Parallel plan requested but 'future.apply' is not installed. Install it or set plan='none'.")
    }
    future.apply::future_lapply(splits, function(ix) lapply(ix, function(ii) compute_one_gk(tasks_gk$g[ii], tasks_gk$k[ii])))
  }
  parts <- unlist(parts, recursive = FALSE, use.names = FALSE)

  # -- Materialize outputs -----------------------------------------------------
  out2 <- out
  nm_e_all <- character(0); nm_l_all <- character(0); nm_u_all <- character(0)
  for (chunk in parts) {
    if (is.null(chunk)) next
    for (piece in chunk) {
      if (is.null(piece)) next
      nm_e_all <- c(nm_e_all, piece$nm_e)
      nm_l_all <- c(nm_l_all, piece$nm_l)
      nm_u_all <- c(nm_u_all, piece$nm_u)
    }
  }
  nm_e_all <- unique(nm_e_all); nm_l_all <- unique(nm_l_all); nm_u_all <- unique(nm_u_all)
  for (nm in nm_e_all) if (is.null(out2[[nm]])) out2[[nm]] <- rep(NA_real_, nrow(out2))
  for (nm in nm_l_all) if (is.null(out2[[nm]])) out2[[nm]] <- rep(NA_real_, nrow(out2))
  for (nm in nm_u_all) if (is.null(out2[[nm]])) out2[[nm]] <- rep(NA_real_, nrow(out2))

  use_vctrs <- requireNamespace("vctrs", quietly = TRUE)
  for (chunk in parts) {
    if (is.null(chunk)) next
    for (piece in chunk) {
      if (is.null(piece)) next
      if (use_vctrs) {
        out2[[piece$nm_e]] <- vctrs::vec_assign(out2[[piece$nm_e]], piece$rows, piece$est)
        out2[[piece$nm_l]] <- vctrs::vec_assign(out2[[piece$nm_l]], piece$rows, piece$lwr)
        out2[[piece$nm_u]] <- vctrs::vec_assign(out2[[piece$nm_u]], piece$rows, piece$upr)
      } else {
        out2[[piece$nm_e]][piece$rows] <- piece$est
        out2[[piece$nm_l]][piece$rows] <- piece$lwr
        out2[[piece$nm_u]][piece$rows] <- piece$upr
      }
    }
  }

  # numeric hygiene
  is_num   <- vapply(out2, is.numeric, logical(1L))
  keep_int <- names(out2) %in% c(".gid", ".rid")
  to_dbl   <- is_num & !keep_int
  for (nm in names(out2)[to_dbl]) out2[[nm]] <- as.double(out2[[nm]])

  tibble::as_tibble(out2)
}





