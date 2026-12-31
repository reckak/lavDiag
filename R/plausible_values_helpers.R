# Internal helpers of plausible_values(): checks of the model, the
# measurement model of each group, the samplers and the output layout.
#
# Model of each group (lavaan's LISREL representation, see ordinal_helpers.R):
#   y* = nu + Lambda eta + eps,  eps ~ N(0, Theta),  eta ~ N(alpha, Phi),
# with alpha = lavInspect(fit, "mean.lv") and Phi = lavInspect(fit, "cov.lv"),
# the model-implied moments of the latent variables (they include latent
# regressions and higher-order factors). A continuous item is observed as
# y = y*; an ordinal item with thresholds tau as Y = c iff
# tau_{c-1} < y* <= tau_c (tau_0 = -Inf, tau_K = Inf).
#
# Given y*, eta has the normal posterior of a linear model with a normal prior
#   eta | y* ~ N(V (Phi^-1 alpha + Lambda' Q (y* - nu)), V),
#   V = (Phi^-1 + Lambda' Q Lambda)^-1,  Q = Theta^-1.
# Its mean and variance are those of the regression factor scores and their
# standard errors in lavaan::lavPredict(method = "regression", se = "standard").
#
# * Continuous indicators only: y* = y is observed, so the plausible values are
#   drawn from this posterior directly (.pv_exact()); a case with missing
#   values uses the rows and columns of its observed items.
# * With ordinal indicators: Gibbs sampler with data augmentation (Albert &
#   Chib, 1993, JASA 88, 669-679), which alternates between
#     y* | eta, y : truncated normal on the interval of the observed category
#                   (missing cells: untruncated; observed continuous cells are
#                   fixed at the observed value),
#     eta | y*    : the normal posterior above
#   (.pv_gibbs()).
# The model parameters are fixed at their estimates.

# Checks of the model ---------------------------------------------------------

#' Parameter matrices of every group, as a list
#' @noRd
#' @keywords internal
.pv_est_list <- function(fit) {
  est <- lavaan::lavInspect(fit, "est")
  if (is.list(est) && "lambda" %in% names(est)) list(est) else est
}

#' Reject models that plausible_values() does not support
#'
#' Multilevel models are rejected earlier by `.assert_lavaan_fit()`.
#'
#' @param fit lavaan object.
#' @param info `model_info(fit)`.
#' @param est `.pv_est_list(fit)`.
#' @param fun Name of the exported function for the messages; item_fit() and person_fit() use the
#'   checks as well.
#' @return Invisibly `NULL`; aborts for unsupported models.
#' @noRd
#' @keywords internal
.pv_check_model <- function(fit, info, est, fun = "plausible_values") {
  # Exogenous observed covariates are fixed predictors, not indicators with a
  # measurement model, and with conditional.x = TRUE the measurement model
  # holds conditionally on them.
  ov_x <- lavaan::lavNames(fit, "ov.x")
  cond_x <- isTRUE(lavaan::lavInspect(fit, "options")$conditional.x)
  if (length(ov_x) || cond_x) {
    rlang::abort(paste0(
      fun, "() does not support models with exogenous observed covariates",
      if (length(ov_x)) paste0(" (", paste(ov_x, collapse = ", "), ")"),
      if (cond_x) " or with `conditional.x = TRUE`",
      ". Fit the measurement model without them."
    ))
  }

  # Formative constructs: lavaan < 0.7 lists them as "lv.formative", lavaan
  # >= 0.7 as composites with weights in a matrix `wmat`; both come from `<~`.
  pt <- lavaan::parTable(fit)
  formative <- unique(c(lavaan::lavNames(fit, "lv.formative"), pt$lhs[pt$op == "<~"]))
  if (length(formative)) {
    rlang::abort(paste0(
      fun, "() does not support formative or composite latent variables ",
      "(defined with `<~`): ", paste(formative, collapse = ", "), "."
    ))
  }

  # lavaan represents an observed variable that enters a regression (as
  # outcome or predictor, e.g. `x1 ~ x4`) by a phantom latent variable of the
  # same name; its residual variance then sits in Psi, not in Theta.
  ov <- info$observed_variables
  phantom <- unique(unlist(lapply(est, function(e) intersect(ov, colnames(e$lambda)))))
  if (length(phantom)) {
    rlang::abort(paste0(
      fun, "() does not support observed variables that enter a regression ",
      "(lavaan represents them by phantom latent variables): ",
      paste(phantom, collapse = ", "), "."
    ))
  }
  invisible(NULL)
}

#' Abort unless a covariance matrix is positive definite
#'
#' @param m Symmetric matrix with dimnames.
#' @param what Description of the matrix for the message.
#' @param where `""` or `" in group '<label>'"`.
#' @param fun Name of the exported function for the messages.
#' @noRd
#' @keywords internal
.pv_check_pd <- function(m, what, where = "", fun = "plausible_values") {
  if (!all(is.finite(m))) {
    rlang::abort(paste0(what, where, " has non-finite elements; plausible values cannot be drawn."))
  }
  v <- diag(m)
  bad <- v <= 0
  if (any(bad)) {
    rlang::abort(paste0(
      what, where, " is not positive definite: zero or negative variance of ",
      paste0(rownames(m)[bad], " (", signif(v[bad], 4), ")", collapse = ", "),
      " (a Heywood case). ", fun, "() needs a proper model; fix it first."
    ))
  }
  ev <- eigen(m, symmetric = TRUE, only.values = TRUE)$values
  # relative tolerance: a numerically singular matrix (e.g. a correlation of
  # 1) has a smallest eigenvalue at rounding level
  if (min(ev) <= 1e-10 * max(ev)) {
    rlang::abort(paste0(
      what, where, " is not positive definite (smallest eigenvalue ", signif(min(ev), 4),
      "), e.g. because of a correlation of 1 or more in absolute value. ",
      fun, "() needs a proper model; fix it first."
    ))
  }
  invisible(NULL)
}

#' Thresholds of one ordinal item, ordered t1, t2, ...
#'
#' @param tau_m `lavInspect(fit, "est")$tau` of a group (rows `"<item>|t<k>"`).
#' @param j Item name.
#' @noRd
#' @keywords internal
.pv_thresholds <- function(tau_m, j) {
  rn   <- rownames(tau_m)
  rows <- which(startsWith(rn, paste0(j, "|t")))
  num  <- suppressWarnings(as.integer(sub("^.*\\|t(\\d+)$", "\\1", rn[rows])))
  as.numeric(tau_m[rows[order(num)], 1L])
}

#' Measurement model, latent moments and data of one group
#'
#' Items are matched to the rows of the parameter matrices by name.
#'
#' @param est `lavInspect(fit, "est")` of the group.
#' @param mean_lv,cov_lv `lavInspect(fit, "mean.lv")` and `"cov.lv"` of the group.
#' @param dat Plain data matrix of the group (`lavInspect(fit, "data")`):
#'   ordinal items as codes 1..K, `NA` for missing values.
#' @param ov_ord Names of the ordinal indicators.
#' @param lv Names of the latent variables.
#' @param where `""` or `" in group '<label>'"`, for messages.
#' @param fun Name of the exported function for the messages.
#' @return `list(L, nu, Theta, tau, ord, alpha, Phi)`: `L` (p x q), `nu` (p),
#'   `Theta` (p x p), `tau` (list of p threshold vectors, `NULL` for
#'   continuous items), `ord` (logical, p), `alpha` (q), `Phi` (q x q), in the
#'   order of the columns of `dat` and of `lv`.
#' @noRd
#' @keywords internal
.pv_group_params <- function(est, mean_lv, cov_lv, dat, ov_ord, lv, where = "",
                             fun = "plausible_values") {
  ov  <- colnames(dat)
  lam <- unclass(est$lambda)
  th  <- unclass(est$theta)
  miss_ov <- setdiff(ov, intersect(rownames(lam), rownames(th)))
  if (length(miss_ov)) {
    rlang::abort(paste0("Observed variable(s) ", paste(miss_ov, collapse = ", "),
                        " not found in lavInspect(fit, \"est\")", where, "."))
  }
  if (!setequal(colnames(lam), lv)) {
    rlang::abort(paste0("The latent variables of lavInspect(fit, \"est\")$lambda", where,
                        " (", paste(colnames(lam), collapse = ", "), ") do not match ",
                        "those of the model (", paste(lv, collapse = ", "), ")."))
  }
  L     <- lam[ov, lv, drop = FALSE]
  Theta <- th[ov, ov, drop = FALSE]
  ord   <- ov %in% ov_ord

  # Intercepts. Without a mean structure (continuous indicators only) lavaan
  # has no nu; lavaan::lavPredict() then uses the sample means of the
  # indicators, and so do we (with alpha = 0 from mean.lv).
  if (is.null(est$nu)) {
    if (any(ord)) {
      rlang::abort(paste0("lavInspect(fit, \"est\") has no intercepts (nu)", where,
                          " although the model has ordinal indicators."))
    }
    nu <- colMeans(dat, na.rm = TRUE)
  } else {
    nu_m <- unclass(est$nu)
    nu   <- stats::setNames(as.numeric(nu_m[, 1L]), rownames(nu_m))[ov]
  }
  if (anyNA(nu)) {
    rlang::abort(paste0("The intercepts (nu) of the indicators", where, " could not be determined."))
  }
  nu <- as.numeric(nu)

  # Thresholds and category codes of the ordinal items
  tau <- stats::setNames(vector("list", length(ov)), ov)
  for (j in ov[ord]) {
    tau_j <- .pv_thresholds(unclass(est$tau), j)
    if (!length(tau_j) || anyNA(tau_j) || is.unsorted(tau_j, strictly = TRUE)) {
      rlang::abort(paste0("The thresholds of ordinal indicator '", j, "'", where,
                          " are missing or not increasing in lavInspect(fit, \"est\")$tau."))
    }
    k   <- dat[, j]
    bad <- !is.na(k) & !(k %in% seq_len(length(tau_j) + 1L))
    if (any(bad)) {
      rlang::abort(paste0("Ordinal indicator '", j, "'", where, " has values outside its ",
                          "category codes 1..", length(tau_j) + 1L, " (e.g. ", k[bad][1L], ")."))
    }
    tau[[j]] <- tau_j
  }

  # Moments of the latent variables
  mean_lv <- unlist(mean_lv)
  cov_lv  <- unclass(cov_lv)
  if (!all(lv %in% names(mean_lv)) || !all(lv %in% rownames(cov_lv))) {
    rlang::abort(paste0("The model-implied means or covariances of the latent variables",
                        where, " do not contain all latent variables."))
  }
  alpha <- as.numeric(mean_lv[lv])
  Phi   <- cov_lv[lv, lv, drop = FALSE]

  .pv_check_pd(Theta, "The residual covariance matrix (Theta) of the indicators", where, fun)
  .pv_check_pd(Phi, "The model-implied covariance matrix of the latent variables (cov.lv)", where, fun)

  list(L = L, nu = nu, Theta = Theta, tau = tau, ord = ord, alpha = alpha, Phi = Phi)
}

# Samplers --------------------------------------------------------------------

#' Draws from truncated normal distributions
#'
#' Inverse-CDF method on the log scale: x ~ N(m, s^2) truncated to (lo, hi].
#' An interval in the upper tail (standardized lower bound above 0) uses the
#' upper-tail CDF, all others the lower-tail CDF, so that both bounds keep
#' their precision when they are far in the same tail; a plain difference of
#' `pnorm()` values loses all digits there (beyond about z = 8) and has no
#' solution beyond about z = 38. With la, lb the log CDF of the bounds in the
#' chosen tail, u ~ U(0, 1) is mapped to log(F(a) + u (F(b) - F(a))) =
#' la + log1p(u * expm1(lb - la)) and back with `qnorm(log.p = TRUE)`.
#' `lo = -Inf, hi = Inf` gives an untruncated normal draw.
#'
#' @param m,s,lo,hi Numeric vectors of the same length: means, standard
#'   deviations (positive), lower and upper bounds.
#' @return Numeric vector of draws, each inside its interval.
#' @noRd
#' @keywords internal
.pv_rtn <- function(m, s, lo, hi) {
  n <- length(m)
  a <- (lo - m) / s
  b <- (hi - m) / s
  u <- stats::runif(n)
  z <- numeric(n)
  up <- a > 0
  if (any(up)) {
    la <- stats::pnorm(a[up], lower.tail = FALSE, log.p = TRUE)
    lb <- stats::pnorm(b[up], lower.tail = FALSE, log.p = TRUE)   # lb <= la
    z[up] <- stats::qnorm(la + log1p(u[up] * expm1(lb - la)),
                          lower.tail = FALSE, log.p = TRUE)
  }
  lw <- !up
  if (any(lw)) {
    la <- stats::pnorm(a[lw], log.p = TRUE)
    lb <- stats::pnorm(b[lw], log.p = TRUE)                       # lb >= la
    z[lw] <- stats::qnorm(lb + log1p(u[lw] * expm1(la - lb)), log.p = TRUE)
  }
  # rounding can put a draw just outside its interval
  pmin(pmax(m + s * z, lo), hi)
}

#' Plausible values of a continuous-only group: exact posterior draws
#'
#' Draws from the normal posterior of eta given the observed items of each
#' case, one missing-data pattern at a time. Cases without any observed item
#' get `NA`.
#'
#' @param Y Data matrix (N x p), `NA` for missing values.
#' @param L,nu,Theta,alpha,Phi Model of the group (`.pv_group_params()`).
#' @param n_draws Number of draws per case.
#' @return Array N x q x n_draws.
#' @noRd
#' @keywords internal
.pv_exact <- function(Y, L, nu, Theta, alpha, Phi, n_draws) {
  N <- nrow(Y)
  q <- ncol(L)
  out <- array(NA_real_, c(N, q, n_draws))
  if (!N) return(out)

  Phi_i <- chol2inv(chol(Phi))
  pa    <- drop(Phi_i %*% alpha)
  obs   <- !is.na(Y)
  key   <- do.call(paste0, as.data.frame(1L * obs))
  for (k in unique(key)) {
    rows <- which(key == k)
    o    <- obs[rows[1L], ]
    if (!any(o)) next                       # all indicators missing
    n_k <- length(rows)
    Lo  <- L[o, , drop = FALSE]
    Qo  <- chol2inv(chol(Theta[o, o, drop = FALSE]))
    V   <- chol2inv(chol(Phi_i + crossprod(Lo, Qo %*% Lo)))
    cV  <- chol((V + t(V)) / 2)
    A   <- Qo %*% Lo %*% V                  # (y - nu) A: data part of the mean
    res <- Y[rows, o, drop = FALSE] - rep(nu[o], each = n_k)
    m   <- res %*% A + rep(drop(V %*% pa), each = n_k)
    z   <- matrix(stats::rnorm(n_k * q * n_draws), n_k * n_draws, q) %*% cV
    for (d in seq_len(n_draws)) {
      out[rows, , d] <- m + z[(d - 1L) * n_k + seq_len(n_k), , drop = FALSE]
    }
  }
  out
}

#' Plausible values of a group with ordinal indicators: Gibbs sampler
#'
#' Data augmentation (Albert & Chib, 1993): alternately draws the latent
#' responses y* given eta and the data, and eta given y*. One chain for all
#' cases of the group, started from eta drawn from its prior; `burnin`
#' iterations are discarded, then the state after every `thin` iterations is
#' kept until `n_draws` are kept.
#'
#' Step y* | eta, y. Observed ordinal cells: N(mu, Theta) restricted to the
#' interval of the observed category; missing cells: no restriction; observed
#' continuous cells stay at the observed value (mu = nu + Lambda eta).
#' * Diagonal Theta: the cells are conditionally independent and drawn in one
#'   vectorised call.
#' * Otherwise (residual covariances): item by item from the full
#'   conditional, normal with mean mu_j - Q_jj^-1 sum_{k != j} Q_jk (y*_k - mu_k)
#'   and variance Q_jj^-1, Q = Theta^-1, restricted as above.
#' With a diagonal Theta both give the same draws for the same random numbers.
#'
#' Step eta | y*: N(V (Phi^-1 alpha + Lambda' Q (y* - nu)), V).
#'
#' @param Y Data matrix (N x p): ordinal items as codes 1..K, `NA` for missing
#'   values. Every row has at least one observed value.
#' @param ord Logical (p): ordinal items.
#' @param L,nu,Theta,tau,alpha,Phi Model of the group (`.pv_group_params()`).
#' @param n_draws,burnin,thin Chain settings.
#' @param general `NULL` (decide by the structure of Theta), `TRUE` (item by
#'   item) or `FALSE` (vectorised; valid for diagonal Theta only).
#' @return Array N x q x n_draws.
#' @noRd
#' @keywords internal
.pv_gibbs <- function(Y, ord, L, nu, Theta, tau, alpha, Phi,
                      n_draws, burnin, thin, general = NULL) {
  N <- nrow(Y)
  p <- ncol(Y)
  q <- ncol(L)
  out <- array(NA_real_, c(N, q, n_draws))
  if (!N) return(out)

  Q     <- chol2inv(chol(Theta))
  Phi_i <- chol2inv(chol(Phi))
  V     <- chol2inv(chol(Phi_i + crossprod(L, Q %*% L)))
  cV    <- chol((V + t(V)) / 2)
  A     <- Q %*% L %*% V                    # (y* - nu) A: data part of the mean
  b     <- rep(drop(V %*% Phi_i %*% alpha), each = N)
  diag_theta <- all(Theta[row(Theta) != col(Theta)] == 0)
  if (is.null(general)) general <- !diag_theta
  if (!general && !diag_theta) {
    rlang::abort("The vectorised sampler of latent responses needs a diagonal Theta.")
  }

  # Interval of y* for each cell: the observed category of an ordinal item,
  # unbounded otherwise
  lo <- matrix(-Inf, N, p)
  hi <- matrix(Inf, N, p)
  for (j in which(ord)) {
    cut_j <- c(-Inf, tau[[j]], Inf)
    k  <- Y[, j]
    ok <- !is.na(k)
    lo[ok, j] <- cut_j[k[ok]]
    hi[ok, j] <- cut_j[k[ok] + 1L]
  }
  aug <- is.na(Y)                           # cells with a latent y*
  aug[, ord] <- TRUE

  NU  <- matrix(nu, N, p, byrow = TRUE)
  eta <- matrix(stats::rnorm(N * q), N, q) %*% chol(Phi) + rep(alpha, each = N)
  # Start of y*: the conditional mean moved into its interval (no random
  # numbers, so that both samplers below use the same ones)
  Ys  <- Y
  M   <- NU + tcrossprod(eta, L)
  Ys[aug] <- pmin(pmax(M[aug], lo[aug]), hi[aug])

  if (general) {
    items <- which(colSums(aug) > 0)
    rows  <- lapply(seq_len(p), function(j) which(aug[, j]))
    # items with a non-zero element of Q in column j
    nb    <- lapply(seq_len(p), function(j) setdiff(which(Q[, j] != 0), j))
    s_j   <- 1 / sqrt(diag(Q))
  } else {
    idx  <- which(aug)
    s_c  <- sqrt(diag(Theta))[col(Y)[idx]]
    lo_c <- lo[idx]
    hi_c <- hi[idx]
  }

  kept <- 0L
  for (it in seq_len(burnin + n_draws * thin)) {
    M <- NU + tcrossprod(eta, L)
    if (general) {
      for (j in items) {
        r  <- rows[[j]]
        k  <- nb[[j]]
        cm <- M[r, j] -
          drop((Ys[r, k, drop = FALSE] - M[r, k, drop = FALSE]) %*% Q[k, j]) / Q[j, j]
        Ys[r, j] <- .pv_rtn(cm, rep(s_j[j], length(r)), lo[r, j], hi[r, j])
      }
    } else {
      Ys[idx] <- .pv_rtn(M[idx], s_c, lo_c, hi_c)
    }
    eta <- (Ys - NU) %*% A + b + matrix(stats::rnorm(N * q), N, q) %*% cV
    if (it > burnin && (it - burnin) %% thin == 0L) {
      kept <- kept + 1L
      out[, , kept] <- eta
    }
  }
  out
}

#' Plausible values of one group
#'
#' Cases without any observed indicator get `NA`.
#'
#' @param Y Data matrix of the group (N x p).
#' @param par Result of `.pv_group_params()`.
#' @param n_draws,burnin,thin Chain settings (ignored by the exact sampler).
#' @param chain Logical; use the Gibbs sampler (models with ordinal items).
#' @return Array N x q x n_draws.
#' @noRd
#' @keywords internal
.pv_group_draws <- function(Y, par, n_draws, burnin, thin, chain) {
  if (!chain) {
    return(.pv_exact(Y, L = par$L, nu = par$nu, Theta = par$Theta,
                     alpha = par$alpha, Phi = par$Phi, n_draws = n_draws))
  }
  out  <- array(NA_real_, c(nrow(Y), ncol(par$L), n_draws))
  keep <- rowSums(!is.na(Y)) > 0
  if (any(keep)) {
    out[keep, , ] <- .pv_gibbs(
      Y[keep, , drop = FALSE], ord = par$ord, L = par$L, nu = par$nu,
      Theta = par$Theta, tau = par$tau, alpha = par$alpha, Phi = par$Phi,
      n_draws = n_draws, burnin = burnin, thin = thin
    )
  }
  out
}

# Output ------------------------------------------------------------------------

#' Assemble the tibble returned by plausible_values()
#'
#' Rows: all cases of draw 1 (groups in model order), then draw 2, ...
#' Columns: `.rid`, `.gid` (integer), `.group` (character), `.draw` (integer),
#' the latent variables and the observed variables (double).
#'
#' @param rid,gid,group Anchor columns, one element per case.
#' @param eta Matrix (N * n_draws) x q of plausible values, rows in output order.
#' @param obs Data frame of the observed variables, one row per case.
#' @param n_draws Number of draws.
#' @param meta List stored in the attribute `lavdiag_pv_meta`.
#' @noRd
#' @keywords internal
.pv_finalize <- function(rid, gid, group, eta, obs, n_draws, meta) {
  n  <- length(rid)
  lv <- colnames(eta)
  cols <- c(
    list(rep(as.integer(rid), times = n_draws),
         rep(as.integer(gid), times = n_draws),
         rep(as.character(group), times = n_draws),
         rep(seq_len(n_draws), each = n)),
    lapply(lv, function(nm) as.double(eta[, nm])),
    lapply(names(obs), function(nm) rep(as.double(as.vector(obs[[nm]])), times = n_draws))
  )
  names(cols) <- c(".rid", ".gid", ".group", ".draw", lv, names(obs))
  if (anyDuplicated(names(cols))) {
    dup <- unique(names(cols)[duplicated(names(cols))])
    rlang::abort(paste0("Column names of the plausible-value table are not unique: ",
                        paste(dup, collapse = ", "), "."))
  }
  tibble::new_tibble(cols, nrow = n * n_draws,
                     lavdiag_pv_meta = meta, class = "lavdiag_plausible_values")
}

#' The line print.lavdiag_plausible_values() shows above the table
#'
#' The numbers of draws and cases are counted in the table, so that they
#' describe a filtered table correctly; the sampler settings come from the
#' attribute `lavdiag_pv_meta`.
#'
#' @param x A `lavdiag_plausible_values` table.
#' @return A character vector with one line, or empty without the attribute.
#' @noRd
#' @keywords internal
.pv_note <- function(x) {
  meta <- attr(x, "lavdiag_pv_meta", exact = TRUE)
  if (is.null(meta)) return(character())
  n_draws <- if (".draw" %in% names(x)) vctrs::vec_unique_count(x[[".draw"]]) else meta$n_draws
  n_cases <- if (all(c(".gid", ".rid") %in% names(x))) {
    vctrs::vec_unique_count(x[c(".gid", ".rid")])
  } else {
    meta$n_rows
  }
  how <- if (is.na(meta$burnin)) {
    "exact draws"
  } else {
    sprintf("Gibbs sampler, burn-in %d, thinning %d", as.integer(meta$burnin), as.integer(meta$thin))
  }
  sprintf("# Plausible values: %d draw%s for each of %d case%s (%s).",
          as.integer(n_draws), if (n_draws == 1L) "" else "s",
          as.integer(n_cases), if (n_cases == 1L) "" else "s", how)
}
