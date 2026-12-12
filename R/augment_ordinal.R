#' @noRd
#' @keywords internal
.augment_ordinal <- function(fit,
                             data            = NULL,
                             info            = NULL,
                             ystar           = TRUE,
                             yhat            = TRUE,
                             pr              = TRUE,
                             ci              = TRUE,
                             level           = 0.95,
                             resid           = TRUE,
                             se_yhat         = TRUE,
                             prefix_ystar    = ".ystar_",
                             prefix_yhat     = ".yhat_",
                             prefix_pr       = ".pr_",
                             prefix_ci       = c(".yhat_lwr_", ".yhat_upr_"),
                             prefix_resid    = ".resid_",
                             prefix_se_yhat  = ".se_yhat_",
                             sep             = "__",
                             vcov_type       = NULL) {

  # -- Assertions (fail fast) --------------------------------------------------
  .assert_lavaan_fit(
    fit,
    require_converged     = TRUE,
    require_latent        = TRUE,
    require_meanstructure = NA,
    require_measurement   = "lambda+nu",
    forbid_multilevel     = TRUE
  )

  if (!is.character(prefix_ci) || length(prefix_ci) != 2L || any(!nzchar(prefix_ci))) {
    stop("`prefix_ci` must be two non-empty strings, e.g., c('.yhat_lwr_', '.yhat_upr_').", call. = FALSE)
  }

  # -- Model info (optional injection) ----------------------------------------
  if (is.null(info)) info <- model_info(fit)
  ov_ord       <- info$ov_ordinal
  n_groups     <- info$n_groups %||% 1L
  group_labels <- info$group_labels %||% as.character(seq_len(n_groups))
  latent_names <- info$latent_variables

  # No ordinal indicators -> nothing to do
  if (length(ov_ord) == 0L) {
    stop("No ordinal indicators detected; nothing to augment.", call. = FALSE)
  }

  # -- lavPredict output (optional injection) ---------------------------------
  if (is.null(data)) data <- lavPredict_parallel(fit, return_type = "list")
  fs_list <- if (is.data.frame(data)) list(data) else data
  if (length(fs_list) != n_groups) {
    stop("Expected ", n_groups, " group table(s) from lavPredict, got ", length(fs_list), ".", call. = FALSE)
  }

  if (!is.null(names(fs_list))) {
    m <- match(group_labels, names(fs_list))
    if (anyNA(m)) {
      warning("Some `group_labels` not found in lavPredict output; keeping index order.")
    } else {
      fs_list <- fs_list[m]
    }
  } else {
    names(fs_list) <- group_labels
  }

  # -- case.idx for .rid (single call) ----------------------------------------
  case_idx <- tryCatch(lavaan::lavInspect(fit, "case.idx"), error = function(e) NULL)

  # -- Delta-method prerequisites (compute only if needed) ---------------------
  need_dm_glob <- isTRUE(yhat) && (isTRUE(se_yhat) || isTRUE(ci))

  # vcov_type semantics aligned with augment_continuous():
  # - NULL  -> use default vcov(fit)
  # - char  -> pass through to vcov(fit, type = <that>)
  V_full <- if (need_dm_glob) {
    tryCatch({
      if (is.null(vcov_type)) {
        lavaan::vcov(fit)
      } else {
        if (!is.character(vcov_type) || length(vcov_type) != 1L || !nzchar(vcov_type)) {
          stop("`vcov_type` must be NULL or a non-empty character scalar.", call. = FALSE)
        }
        lavaan::vcov(fit, type = vcov_type)
      }
    }, error = function(e) {
      stop("vcov(fit", if (is.character(vcov_type)) paste0(", type = '", vcov_type[1L], "'"),
           ") failed, so the delta-method SEs of E[Y] cannot be computed: ",
           conditionMessage(e), call. = FALSE)
    })
  } else NULL

  # if VCOV is unavailable because user set ci/se_yhat but vcov failed, we already stopped.
  zcrit <- if (isTRUE(ci)) stats::qnorm(1 - (1 - level)/2) else NA_real_

  # -- Measurement parameters of the ordinal items (see ordinal_helpers.R) -----
  # Thresholds, intercepts, loadings and residual SD of y* per group and item,
  # and (for the delta method) the covariance matrix of each item's parameters.
  # P(Y = c | eta) uses the residual SD sqrt(theta_jj) under both
  # parameterizations and the threshold parameters tau (not lavInspect(fit, "th")).
  par_list <- .ordinal_params(fit, info = info, V = V_full)

  # -- Helpers (lightweight) ---------------------------------------------------
  levels_for_item <- function(df, n_tau, j) {
    if (!is.null(df) && j %in% names(df)) {
      yo <- df[[j]]
      if (is.factor(yo)) return(levels(yo))
      lev <- sort(unique(yo)); return(as.character(lev))
    } else {
      if (!n_tau) return(character(0))
      as.character(seq_len(n_tau + 1L))
    }
  }
  needs_double_from_special <- function(x) inherits(x, "lvn.mtrx") || inherits(x, "lavaan.matrix")

  # -- Accumulators per group --------------------------------------------------
  out_groups <- vector("list", n_groups)

  # -- Main group loop ---------------------------------------------------------
  for (g in seq_len(n_groups)) {
    par_g <- par_list[[g]]

    # Factor scores (eta) matrix for this group (N x q)
    fs_g <- fs_list[[g]]
    lat_miss <- setdiff(latent_names, colnames(fs_g))
    if (length(lat_miss)) {
      stop("Factor scores for latent variable(s) ", paste(lat_miss, collapse = ", "),
           " are missing from `data`.", call. = FALSE)
    }
    eta_g <- as.matrix(fs_g[, latent_names, drop = FALSE])

    N <- nrow(eta_g); P <- length(ov_ord)

    # y* = nu + Lambda eta (N x p_ord); NA for items without thresholds
    ystar_g <- matrix(NA_real_, N, P, dimnames = list(NULL, ov_ord))
    for (jj in seq_len(P)) {
      par_j <- par_g[[ov_ord[jj]]]
      if (!is.null(par_j)) ystar_g[, jj] <- par_j$nu + drop(eta_g %*% par_j$lambda)
    }

    # Preallocate matrices (only if needed)
    ystar_mat <- if (isTRUE(ystar)) ystar_g else NULL

    yhat_mat  <- if (isTRUE(yhat)) {
      matrix(NA_real_, N, P, dimnames = list(NULL, paste0(prefix_yhat, ov_ord)))
    } else NULL

    se_mat    <- if (isTRUE(yhat) && isTRUE(se_yhat) && need_dm_glob) {
      matrix(NA_real_, N, P, dimnames = list(NULL, paste0(prefix_se_yhat, ov_ord)))
    } else NULL

    lwr_mat   <- if (isTRUE(yhat) && isTRUE(ci) && need_dm_glob) {
      matrix(NA_real_, N, P, dimnames = list(NULL, paste0(prefix_ci[[1L]], ov_ord)))
    } else NULL

    upr_mat   <- if (isTRUE(yhat) && isTRUE(ci) && need_dm_glob) {
      matrix(NA_real_, N, P, dimnames = list(NULL, paste0(prefix_ci[[2L]], ov_ord)))
    } else NULL

    resid_mat <- if (isTRUE(resid)) {
      matrix(NA_real_, N, P, dimnames = list(NULL, paste0(prefix_resid, ov_ord)))
    } else NULL

    pr_list   <- if (isTRUE(pr)) vector("list", P) else NULL

    # Per-item loop
    for (jj in seq_len(P)) {
      j     <- ov_ord[jj]
      par_j <- par_g[[j]]
      if (is.null(par_j)) next

      n_tau <- length(par_j$tau)
      lev   <- levels_for_item(fs_g, n_tau, j)
      if (!length(lev)) next
      if (length(lev) != (n_tau + 1L)) lev <- as.character(seq_len(n_tau + 1L))
      m <- length(lev)

      # Category scores for E[Y]: numeric category labels, else 1..m
      sc <- suppressWarnings(as.numeric(lev))
      if (any(is.na(sc))) sc <- seq_len(m)

      # Category probabilities, E[Y] and its delta-method SE (ordinal_helpers.R)
      do_se   <- need_dm_glob && isTRUE(yhat) && (isTRUE(se_yhat) || isTRUE(ci))
      pred_j  <- .ordinal_predict(par_j, eta_g, scores = sc, se = do_se)
      probs_j <- pred_j$probs
      yexp_j  <- pred_j$mu

      # Expected score and residuals
      if (isTRUE(yhat)) yhat_mat[, jj] <- yexp_j

      if (isTRUE(resid)) {
        yobs <- fs_g[[j]]
        if (is.null(yobs)) {
          yobs_num <- rep(NA_real_, N)
        } else if (is.factor(yobs)) {
          yobs_num <- match(as.character(yobs), lev)
        } else {
          idx_obs <- match(as.character(yobs), lev)
          if (any(is.na(idx_obs))) {
            idx2 <- match(suppressWarnings(as.numeric(yobs)), suppressWarnings(as.numeric(lev)))
            idx_obs[is.na(idx_obs)] <- idx2[is.na(idx_obs)]
          }
          yobs_num <- idx_obs
        }
        resid_mat[, jj] <- as.numeric(yobs_num) - yexp_j
      }

      # Delta-method SE/CI of E[Y] (only if needed)
      if (do_se) {
        se_vec <- pred_j$se
        if (!is.null(se_mat))  se_mat[, jj]  <- se_vec
        if (!is.null(lwr_mat)) lwr_mat[, jj] <- yhat_mat[, jj] - zcrit * se_vec
        if (!is.null(upr_mat)) upr_mat[, jj] <- yhat_mat[, jj] + zcrit * se_vec
      }

      # Store per-category probabilities for this item (column names once)
      if (isTRUE(pr)) {
        pr_colnames <- paste0(prefix_pr, make.names(lev, allow_ = TRUE), sep, j)
        colnames(probs_j) <- pr_colnames
        pr_list[[jj]] <- probs_j
      }
    } # end items loop

    # -- Build group output (single cbind) ------------------------------------
    # Base: .rid, .gid, .group + original fs table (observed vars + factor scores)
    rid_g <- tryCatch({ if (is.list(case_idx)) case_idx[[g]] else case_idx }, error = function(e) NULL)
    if (is.null(rid_g) || length(rid_g) != nrow(fs_g)) rid_g <- seq_len(nrow(fs_g))
    base_g <- cbind(.rid = rid_g, .gid = rep.int(g, nrow(fs_g)), .group = rep.int(group_labels[g], nrow(fs_g)), fs_g, stringsAsFactors = FALSE)

    parts_g <- list(base_g)
    if (!is.null(ystar_mat)) {
      colnames(ystar_mat) <- paste0(prefix_ystar, colnames(ystar_mat))
      parts_g[[length(parts_g) + 1L]] <- ystar_mat
    }
    if (!is.null(yhat_mat) || !is.null(lwr_mat) || !is.null(upr_mat) || !is.null(resid_mat)) {
      if (!is.null(yhat_mat))  parts_g[[length(parts_g) + 1L]] <- yhat_mat
      if (!is.null(lwr_mat))   parts_g[[length(parts_g) + 1L]] <- lwr_mat
      if (!is.null(upr_mat))   parts_g[[length(parts_g) + 1L]] <- upr_mat
      if (!is.null(resid_mat)) parts_g[[length(parts_g) + 1L]] <- resid_mat
      if (!is.null(se_mat))    parts_g[[length(parts_g) + 1L]] <- se_mat
    }
    if (isTRUE(pr)) {
      pr_bind <- pr_list[!vapply(pr_list, is.null, TRUE)]
      if (length(pr_bind)) {
        parts_g[[length(parts_g) + 1L]] <- do.call(cbind, pr_bind)
      }
    }

    out_groups[[g]] <- do.call(cbind, parts_g)
  } # end group loop

  # -- Final rbind and numeric casting ----------------------------------------
  out <- do.call(rbind, out_groups)

  # Coerce special lavaan classes to double; then ensure numeric -> double
  is_special <- vapply(out, needs_double_from_special, logical(1L))
  if (any(is_special)) {
    for (nm in names(out)[is_special]) out[[nm]] <- as.double(out[[nm]])
  }
  is_num <- vapply(out, is.numeric, logical(1L))
  keep_int <- names(out) %in% c(".rid", ".gid")
  to_double <- is_num & !keep_int
  if (any(to_double)) for (nm in names(out)[to_double]) out[[nm]] <- as.double(out[[nm]])

  # Return as data.frame (optionally tibble-like class if you want)
  class(out) <- c("tbl_df", "tbl", "data.frame")
  out
}
