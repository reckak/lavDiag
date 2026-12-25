# Measurement model of ordinal indicators, shared by .augment_ordinal() and
# .prepare_ordinal().
#
# lavaan's model for an ordinal indicator j in group g (LISREL representation):
#   y*_j = nu_j + lambda_j' eta + eps_j,  eps_j ~ N(0, theta_jj),
#   Y_j = c  iff  tau_{j,c-1} < y*_j <= tau_{j,c}   (tau_{j,0} = -Inf, tau_{j,m} = Inf).
# Hence, under both parameterizations,
#   P(Y_j = c | eta) = Phi((tau_{j,c} - nu_j - lambda_j' eta) / sqrt(theta_jj))
#                    - Phi((tau_{j,c-1} - nu_j - lambda_j' eta) / sqrt(theta_jj)),
# with tau, nu, lambda and theta taken from lavInspect(fit, "est"). The scale
# factors Delta rescale y* and the thresholds together and cancel from this
# probability. Note that lavInspect(fit, "th") is NOT tau: it returns the
# model-implied standardized marginal thresholds Delta_j (tau - nu - Lambda alpha).
#
# Under parameterization = "theta", theta_jj is a model parameter (fixed to 1 in
# the first group by default). Under "delta", it is not a parameter: lavaan sets
#   theta_jj = Delta_j^-2 - [Lambda (I - B)^-1 Psi (I - B)^-T Lambda']_jj
# (lavaan's lav_lisrel_residual_variances(); Muthen & Asparouhov, 2002, Mplus
# Web Note 4), so its delta-method gradient follows from the chain rule. With
# w = (I - B)^-T lambda_j and u = (I - B)^-1 Psi w = Var(eta) lambda_j:
#   d theta_jj / d lambda_jr = -2 u_r
#   d theta_jj / d Psi_rs    = -w_r w_s      (per matrix element)
#   d theta_jj / d B_rs      = -2 w_r u_s
#   d theta_jj / d Delta_j   = -2 Delta_j^-3
# The matrix elements are mapped to lavaan's free parameters (the rows and
# columns of vcov(fit)) through lavInspect(fit, "free"); elements that share a
# free parameter add up.

#' Category labels and scores of ordinal indicators
#'
#' lavaan stores an ordinal item as the integer codes 1..K of its ordered
#' categories (`lavInspect(fit, "data")`); the category labels survive only in
#' `lavaan::varTable(fit)` (`lnam`, joined by "|"; `nlev` = K). The labels are
#' the levels of the ordered factor, or the sorted distinct values of a numeric
#' item listed in `ordered =`. lavaan stops with an error when a category is
#' empty in a group, so all groups share the same K categories.
#'
#' @param fit A lavaan object.
#' @param ov_ord Character; the ordinal indicators.
#'
#' @return A list with two named lists, one element per item in `ov_ord`:
#'   `levels`, the category labels (character, in category order), and
#'   `scores`, the numeric category values used for observed values, E(Y) and
#'   residuals: the labels as numbers when all labels are numeric and strictly
#'   increasing, otherwise the codes 1..K. An element is `NULL` when lavaan
#'   holds no category information for the item (e.g. a fit to summary
#'   statistics).
#' @noRd
#' @keywords internal
.ordinal_categories <- function(fit, ov_ord) {
  levels <- stats::setNames(vector("list", length(ov_ord)), ov_ord)
  scores <- levels
  if (!length(ov_ord)) return(list(levels = levels, scores = scores))

  vt <- lavaan::varTable(fit)
  for (j in ov_ord) {
    row <- vt[vt$name == j, , drop = FALSE]
    if (nrow(row) != 1L) next
    n_cat <- suppressWarnings(as.integer(row$nlev))
    if (is.na(n_cat) || n_cat < 2L) next

    lab <- strsplit(as.character(row$lnam), "|", fixed = TRUE)[[1L]]
    if (length(lab) != n_cat) {
      # A label that itself contains "|" cannot be split back
      rlang::warn(paste0(
        "The category labels of ordinal indicator '", j, "' could not be read from ",
        "lavaan::varTable() (\"", row$lnam, "\", ", n_cat, " categories); ",
        "its categories are coded 1..", n_cat, "."
      ))
      lab <- as.character(seq_len(n_cat))
    }
    num <- suppressWarnings(as.numeric(lab))
    sc  <- if (all(is.finite(num)) && all(diff(num) > 0)) num else as.numeric(seq_len(n_cat))

    levels[[j]] <- lab
    scores[[j]] <- sc
  }
  list(levels = levels, scores = scores)
}

#' Category scores of ordinal indicators from `info`, or computed from `fit`
#'
#' `info` objects created by `model_info()` before the field
#' `ov_ordinal_scores` existed lack it; the scores are then read from `fit`.
#' @noRd
#' @keywords internal
.ordinal_scores <- function(fit, info) {
  info$ov_ordinal_scores %||% .ordinal_categories(fit, info$ov_ordinal)$scores
}

#' Category labels of ordinal indicators from `info`, or computed from `fit`
#'
#' Like `.ordinal_scores()`, for `info` objects without the field
#' `ov_ordinal_levels`.
#' @noRd
#' @keywords internal
.ordinal_levels <- function(fit, info) {
  info$ov_ordinal_levels %||% .ordinal_categories(fit, info$ov_ordinal)$levels
}

#' Measurement parameters of ordinal indicators and their delta-method covariance
#'
#' @param fit A lavaan object.
#' @param info Optional `model_info(fit)` list.
#' @param V Optional covariance matrix of the free parameters (`vcov(fit)`).
#'   When supplied, each item gets `Vloc`, the covariance matrix of its local
#'   parameter vector (thresholds, nu, loadings in `info$latent_variables`
#'   order, theta_jj), computed as `J V J'` with `J` the Jacobian of the local
#'   parameters with respect to the free parameters.
#'
#' @return A list with one element per group, each a named list with one
#'   element per ordinal item: `tau`, `nu`, `lambda` (named by latent
#'   variable), `theta`, `sigma` (`NA` when `theta <= 0`), `scores` (the
#'   category values of `.ordinal_categories()`, one per category) and, with
#'   `V`, `Vloc`.
#' @noRd
#' @keywords internal
.ordinal_params <- function(fit, info = NULL, V = NULL) {
  if (is.null(info)) info <- model_info(fit)
  ov_ord       <- info$ov_ordinal
  latent_names <- info$latent_variables
  n_groups     <- info$n_groups %||% 1L
  group_labels <- info$group_labels %||% as.character(seq_len(n_groups))
  param        <- lavaan::lavInspect(fit, "options")$parameterization
  cat_scores   <- .ordinal_scores(fit, info)

  est  <- lavaan::lavInspect(fit, "est")
  free <- lavaan::lavInspect(fit, "free")
  if (is.list(est) && "lambda" %in% names(est)) {
    est  <- list(est)
    free <- list(free)
  }
  if (length(est) != n_groups) {
    rlang::abort(paste0("Expected ", n_groups, " group(s) in lavInspect(fit, \"est\"), got ",
                        length(est), "."))
  }

  if (!is.null(V)) {
    npar     <- ncol(V)
    max_free <- max(unlist(lapply(free, function(f) unlist(lapply(f, as.vector)))), 0)
    if (max_free > npar) {
      rlang::abort(paste0("Free-parameter indices (up to ", max_free, ") exceed the dimension of ",
                          "vcov(fit) (", npar, "); cannot compute delta-method standard errors."))
    }
  }

  out <- vector("list", n_groups)
  names(out) <- group_labels

  for (g in seq_len(n_groups)) {
    e <- est[[g]]
    f <- free[[g]]
    lam_all <- unclass(e$lambda)
    ov_g    <- rownames(lam_all)
    lv_g    <- colnames(lam_all)

    # Ordinal items that enter a regression are represented by phantom latent
    # variables named after them; their residual variance sits in psi, not theta.
    phantom <- intersect(ov_ord, lv_g)
    if (length(phantom)) {
      rlang::abort(paste0(
        "Ordinal indicator(s) ", paste(phantom, collapse = ", "),
        " enter a regression; lavaan represents them by phantom latent variables, ",
        "which lavDiag does not support for ordinal indicators."
      ))
    }
    missing_lv <- setdiff(latent_names, lv_g)
    if (length(missing_lv)) {
      rlang::abort(paste0("Latent variable(s) ", paste(missing_lv, collapse = ", "),
                          " not found in lavInspect(fit, \"est\")$lambda."))
    }

    q     <- length(lv_g)
    IB    <- diag(q)
    if (!is.null(e$beta)) IB <- IB - unclass(e$beta)
    A     <- solve(IB)                                 # (I - B)^-1
    psi   <- unclass(e$psi)
    tau_m <- unclass(e$tau)
    th_rn <- rownames(tau_m)

    items_g <- vector("list", length(ov_ord))
    names(items_g) <- ov_ord

    for (j in ov_ord) {
      if (!j %in% ov_g) next

      # Thresholds (ordered t1, t2, ...)
      th_rows <- which(startsWith(th_rn, paste0(j, "|t")))
      th_ord  <- suppressWarnings(as.integer(sub("^.*\\|t(\\d+)$", "\\1", th_rn[th_rows])))
      th_rows <- th_rows[order(th_ord)]
      tau     <- as.numeric(tau_m[th_rows, 1L])
      if (!length(tau)) next

      nu    <- if (is.null(e$nu)) 0 else as.numeric(e$nu[j, 1L])
      lam_j <- stats::setNames(as.numeric(lam_all[j, ]), lv_g)   # keeps names with one latent
      lam   <- stats::setNames(as.numeric(lam_j[latent_names]), latent_names)
      theta <- as.numeric(e$theta[j, j])
      sigma <- if (is.finite(theta) && theta > 0) sqrt(theta) else NA_real_
      if (is.na(sigma)) {
        rlang::warn(paste0(
          "Ordinal indicator '", j, "'", if (n_groups > 1L) paste0(" in group '", group_labels[g], "'"),
          " has a non-positive residual variance of y* (theta = ", signif(theta, 4),
          "); its probabilities and predictions are set to NA."
        ))
      }

      # Category values for E(Y): the item's numeric codes (or 1..K), see
      # .ordinal_categories(); K - 1 thresholds give K categories.
      scores <- cat_scores[[j]]
      if (length(scores) != length(tau) + 1L) {
        if (!is.null(scores)) {
          rlang::warn(paste0(
            "Ordinal indicator '", j, "' has ", length(scores), " categories but ",
            length(tau), " thresholds; its categories are coded 1..", length(tau) + 1L, "."
          ))
        }
        scores <- as.numeric(seq_len(length(tau) + 1L))
      }

      item <- list(tau = tau, nu = nu, lambda = lam, theta = theta, sigma = sigma,
                   scores = scores)

      if (!is.null(V)) {
        m1 <- length(tau)
        k  <- m1 + 1L + length(latent_names) + 1L
        J  <- matrix(0, k, npar)
        add <- function(J, row, ids, vals) {
          vals <- rep_len(vals, length(ids))
          ok   <- which(ids > 0L)
          for (i in ok) J[row, ids[i]] <- J[row, ids[i]] + vals[i]
          J
        }
        # thresholds
        for (cc in seq_len(m1)) J <- add(J, cc, f$tau[th_rows[cc], 1L], 1)
        # intercept nu_j
        if (!is.null(f$nu)) J <- add(J, m1 + 1L, f$nu[j, 1L], 1)
        # loadings lambda_j (latent_names order)
        for (r in seq_along(latent_names)) {
          J <- add(J, m1 + 1L + r, f$lambda[j, latent_names[r]], 1)
        }
        # residual variance theta_jj
        row_th <- k
        if (identical(param, "theta")) {
          J <- add(J, row_th, f$theta[j, j], 1)
        } else {
          w <- drop(crossprod(A, lam_j))               # (I - B)^-T lambda_j
          u <- drop(A %*% psi %*% w)                   # Var(eta) lambda_j
          J <- add(J, row_th, as.vector(f$lambda[j, ]), -2 * u)
          J <- add(J, row_th, as.vector(f$psi), -as.vector(outer(w, w)))
          if (!is.null(e$beta)) {
            J <- add(J, row_th, as.vector(f$beta), -2 * as.vector(outer(w, u)))
          }
          if (!is.null(e$delta) && !is.null(f$delta)) {
            J <- add(J, row_th, f$delta[j, 1L], -2 / as.numeric(e$delta[j, 1L])^3)
          }
        }
        nz <- which(colSums(J != 0) > 0)
        if (length(nz)) {
          Jn   <- J[, nz, drop = FALSE]
          Vloc <- Jn %*% V[nz, nz, drop = FALSE] %*% t(Jn)
          Vloc <- (Vloc + t(Vloc)) / 2
        } else {
          Vloc <- matrix(0, k, k)
        }
        item$Vloc <- Vloc
      }

      items_g[[j]] <- item
    }
    out[[g]] <- items_g
  }
  out
}

#' Category probabilities, expected score and its delta-method SE for one item
#'
#' @param par One item element of `.ordinal_params()`.
#' @param eta Numeric matrix of latent values (rows = cases or grid points) with
#'   columns named by the latent variables in `names(par$lambda)`.
#' @param scores Numeric category scores used for the expected score E(Y).
#' @param se Logical; compute the delta-method SE (needs `par$Vloc`).
#'
#' @return A list with `ystar` (linear predictor nu + lambda' eta), `probs`
#'   (N x m), `mu` (E(Y | eta)) and `se` (`NA` when not requested).
#'   Factor scores or grid values are treated as fixed.
#' @noRd
#' @keywords internal
.ordinal_predict <- function(par, eta, scores, se = FALSE) {
  lv    <- names(par$lambda)
  eta   <- as.matrix(eta[, lv, drop = FALSE])
  N     <- nrow(eta)
  tau   <- par$tau
  m     <- length(tau) + 1L
  ystar <- par$nu + drop(eta %*% par$lambda)

  if (length(scores) != m) {
    rlang::abort(paste0("Expected ", m, " category scores, got ", length(scores), "."))
  }

  if (is.na(par$sigma)) {
    na_vec <- rep(NA_real_, N)
    return(list(ystar = ystar, probs = matrix(NA_real_, N, m), mu = na_vec, se = na_vec))
  }
  s <- par$sigma

  # z_c = (tau_c - y*) / sigma, c = 1..m-1
  Z <- outer(ystar, tau, function(y, t) (t - y) / s)
  Z <- matrix(Z, nrow = N)

  # Probabilities on the log scale for accuracy in the tails:
  # Phi(b) - Phi(a) = Phi(b) * (1 - exp(log Phi(a) - log Phi(b)))
  L     <- cbind(-Inf, stats::pnorm(Z, log.p = TRUE), 0)
  L2    <- L[, -1L, drop = FALSE]
  L1    <- L[, -ncol(L), drop = FALSE]
  probs <- exp(L2) * (-expm1(L1 - L2))
  mu    <- drop(probs %*% scores)

  se_vec <- rep(NA_real_, N)
  if (isTRUE(se) && !is.null(par$Vloc)) {
    # dmu/dz_c = (s_c - s_{c+1}) phi(z_c)
    D  <- sweep(stats::dnorm(Z), 2L, scores[-m] - scores[-1L], `*`)
    SD <- rowSums(D)
    G  <- cbind(
      D / s,                                  # d/d tau_c
      -SD / s,                                # d/d nu
      -eta * (SD / s),                        # d/d lambda_r
      rowSums(D * (-Z / (2 * par$theta)))     # d/d theta_jj
    )
    se_vec <- sqrt(pmax(rowSums((G %*% par$Vloc) * G), 0))
  }

  list(ystar = ystar, probs = probs, mu = mu, se = se_vec)
}
