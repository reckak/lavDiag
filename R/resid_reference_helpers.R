# Reference for the ordered absolute residual correlations of hopper_plot() ----
#
# Under the hypothesis that the model is correct, the residuals (sample minus
# model-implied moments) are asymptotically normal with mean zero and a known
# covariance matrix. .hopper_reference() draws residual vectors from that
# distribution, orders their absolute values within each group and compares the
# observed ordered curve with the simulated ones:
#
#   .hopper_reference()
#     +-- .resid_reference_supported()  whitelist of models; error otherwise
#     +-- resid_cor()                   observed residual correlations
#     +-- .resid_cor_acov()             their covariance matrix V = B B'
#     +-- .resid_acov_check()           standard errors against lavaan
#     +-- .resid_reference_curves()     ordered |B z|, z standard normal
#     +-- .global_envelope()            simultaneous limit and p-value
#
# Everything about the fit is read with exported lavaan functions.

# Constants --------------------------------------------------------------------

# Largest number of moments (rows of the Jacobian over all groups) for which
# .resid_acov_check() may call lavaan::lavResiduals() a second time. The cost of
# that call grows with the cube of the number of moments (about 0.4 s for 465
# moments, 4 s for 1035).
.resid_ref_max_moments <- 500L

# Largest relative difference between a standard error computed here and the one
# reported by lavaan (the observed agreement is about 1e-15).
.resid_ref_se_tol <- 1e-6

# A residual correlation with se * sqrt(n) below this value has no sampling
# variance: the model reproduces the sample correlation by construction. (The
# usual magnitude of se * sqrt(n) is 1; rounding leaves up to about 1e-7.)
.resid_ref_zero_se <- 1e-5

# Largest absolute value accepted for a residual correlation without sampling
# variance. It is zero up to the precision of the optimizer; lavaan treats
# residuals below the same limit as zero when it computes z-statistics.
.resid_ref_zero_cor <- 1e-4

# Smallest accepted reciprocal condition number of the (scaled) information
# matrix of the parameters. Its inverse loses about -log10(rcond) of the 16
# digits of double precision, so 1e-10 still leaves the 6 digits that
# .resid_ref_se_tol asks for.
.resid_ref_min_rcond <- 1e-10

# Access to lavaan -------------------------------------------------------------

#' lavaan::lavTech() with an informative error
#'
#' Not every item exists in every version of lavaan, and some cannot be computed
#' for some models. The message of lavaan is kept.
#' @param fit A fitted `lavaan` object.
#' @param what Single string; the item.
#' @return The value of `lavaan::lavTech(fit, what)`.
#' @keywords internal
#' @noRd
.resid_ref_tech <- function(fit, what) {
  tryCatch(
    lavaan::lavTech(fit, what),
    error = function(e) {
      rlang::abort(paste0(
        "The reference for the residual correlations needs `", what,
        "` from lavaan::lavTech(), which failed with: ", conditionMessage(e)
      ))
    }
  )
}

#' Weight or covariance matrix that lavaan may return as a diagonal
#' @param x Matrix, or a vector holding the diagonal of a diagonal matrix.
#' @return A plain square matrix.
#' @keywords internal
#' @noRd
.resid_ref_square <- function(x) {
  if (is.matrix(x)) return(matrix(as.numeric(x), nrow(x), ncol(x)))
  diag(as.numeric(x), nrow = length(x))
}

#' Inverse of a symmetric matrix with rows and columns of zeros
#'
#' lavaan sets the rows and columns of the moments of fixed exogenous covariates
#' (`fixed.x = TRUE`) to zero in the information matrix of the saturated model:
#' these moments have no sampling variance. Their rows and columns are zero in
#' the inverse as well. The rest is scaled to a unit diagonal before it is
#' inverted, so that the result does not depend on the units of the variables.
#' @param x Symmetric matrix.
#' @return Matrix of the same size.
#' @keywords internal
#' @noRd
.resid_ref_inverse <- function(x) {
  keep <- diag(x) != 0
  out  <- matrix(0, nrow(x), ncol(x))
  s    <- 1 / sqrt(abs(diag(x)[keep]))
  inv  <- tryCatch(
    solve(x[keep, keep, drop = FALSE] * tcrossprod(s)) * tcrossprod(s),
    error = function(e) {
      rlang::abort(paste0(
        "The information matrix of the saturated model cannot be inverted: ",
        conditionMessage(e)
      ))
    }
  )
  out[keep, keep] <- (inv + t(inv)) / 2
  out
}

#' Does lavaan base its default standard errors of the residuals on the data?
#'
#' `lavaan::lavResiduals(se = TRUE)` uses the asymptotic covariance matrix of the
#' sample moments that was estimated from the data (the `"data"` variant of
#' `.resid_cor_acov()`) for the least-squares estimators and for ML with robust
#' standard errors. For ML with `se = "standard"` or `"none"` it uses normal
#' theory at the sample moments, which no variant reproduces.
#' @param opt `lavaan::lavInspect(fit, "options")`.
#' @return `TRUE` or `FALSE`.
#' @keywords internal
#' @noRd
.resid_ref_data_default <- function(opt) {
  opt$estimator != "ML" || !(opt$se[1] %in% c("standard", "none"))
}

#' Parts of the residual covariance matrix that do not depend on Gamma
#'
#' For every group g with n_g of the N cases: the weight matrix W_g and the
#' Jacobian Delta_g of the moments with respect to the free parameters. Equality
#' constraints enter through K, a basis of the null space of their Jacobian (the
#' identity without constraints), which replaces Delta by Delta K and
#' (Delta' W Delta)^{-1} by K (K' Delta' W Delta K)^{-1} K'.
#'
#' W_g is the weight matrix of the fit function for the least-squares estimators
#' (only its diagonal for DWLS and ULS). For ML it is the information matrix of
#' the saturated model, evaluated at the fitted model. `information = "fit"` takes
#' the type used by the fit, `"observed"` for MLR and for `missing = "ml"`,
#' otherwise `"expected"`; these are the choices of `lavaan::lavResiduals()`.
#'
#' The function fails when K' Delta' W Delta K, scaled to a unit diagonal, is
#' singular or nearly so (`.resid_ref_min_rcond`).
#' @param fit A fitted `lavaan` object.
#' @param information `"fit"` or `"expected"`; no effect for the least-squares
#'   estimators.
#' @return List with `n_g` (cases per group), `W` (list of W_g), `DK` (list of
#'   Delta_g K), `WDK` (list of n_g / N * W_g Delta_g K), `inv` (inverse of
#'   K' Delta' W Delta K) and `df` (degrees of freedom of the model).
#' @keywords internal
#' @noRd
.resid_ref_parts <- function(fit, information = c("fit", "expected")) {
  information <- match.arg(information)
  opt <- lavaan::lavInspect(fit, "options")
  ls  <- opt$estimator %in% c("DWLS", "ULS", "WLS")
  if (information == "fit") information <- opt$information[1]
  W   <- .resid_ref_tech(fit, if (ls) "wls.v" else paste0("h1.information.", information))
  W <- lapply(unname(W), .resid_ref_square)
  if (opt$estimator %in% c("DWLS", "ULS")) {
    W <- lapply(W, function(w) diag(diag(w), nrow = nrow(w)))
  }

  n_g   <- as.numeric(unlist(.resid_ref_tech(fit, "nobs")))
  delta <- lapply(unname(.resid_ref_tech(fit, "delta")), .resid_ref_square)
  K     <- .resid_ref_tech(fit, "constraints.nullspace")
  if (is.null(K)) K <- diag(ncol(delta[[1]]))
  K <- .resid_ref_square(K)
  if (nrow(K) != ncol(delta[[1]]) ||
      !identical(vapply(W, nrow, 1L), vapply(delta, nrow, 1L))) {
    rlang::abort(paste0(
      "The matrices returned by lavaan::lavTech() for this model do not have ",
      "matching dimensions; no reference for the residual correlations is available."
    ))
  }

  DK  <- lapply(delta, function(d) d %*% K)
  WDK <- Map(function(w, d, n) n / sum(n_g) * (w %*% d), W, DK, n_g)
  M   <- Reduce(`+`, Map(crossprod, DK, WDK))

  # Scaled to a unit diagonal, so that neither the check nor the accuracy of the
  # inverse depends on the units of the variables
  rc <- 0
  if (all(is.finite(M)) && all(diag(M) > 0)) {
    s  <- 1 / sqrt(diag(M))
    A  <- M * tcrossprod(s)
    rc <- rcond(A)
  }
  if (!is.finite(rc) || rc < .resid_ref_min_rcond) {
    rlang::abort(paste0(
      "No reference for the residual correlations is available: the information ",
      "matrix of the free parameters is singular or nearly singular (reciprocal ",
      "condition number ", signif(rc, 2), "). The model is probably not identified."
    ))
  }

  # Moments of fixed exogenous covariates are not modelled and do not count as
  # degrees of freedom
  n_fixed <- 0L
  if (isTRUE(opt$fixed.x)) {
    x  <- lavaan::lavNames(fit, "ov.x")
    rn <- unlist(.resid_ref_tech(fit, "delta.rownames"), use.names = FALSE)
    ab <- strsplit(sub("~1$", "", rn), "~~", fixed = TRUE)
    n_fixed <- sum(vapply(ab, function(v) all(v %in% x), NA))
  }

  list(
    n_g = n_g,
    W   = W,
    DK  = DK,
    WDK = WDK,
    inv = solve(A) * tcrossprod(s),
    df  = sum(vapply(W, nrow, 1L)) - n_fixed - ncol(K)
  )
}

#' Group labels of the residual correlations
#'
#' The labels of [resid_cor()] for multiple groups, in the order of the fit;
#' `"1"` for a single group, where `resid_cor()` returns no `group` column.
#' @param fit A fitted `lavaan` object.
#' @return Character vector with one label per group.
#' @keywords internal
#' @noRd
.resid_ref_groups <- function(fit) {
  ng <- lavaan::lavInspect(fit, "ngroups")
  if (ng == 1L) return("1")
  labs <- lavaan::lavInspect(fit, "group.label")
  if (length(labs) != ng) labs <- as.character(seq_len(ng))
  as.character(labs)
}

#' Group of every row of a resid_cor() table
#' @param resid Tibble from [resid_cor()].
#' @return Character vector; `"1"` for single-group models.
#' @keywords internal
#' @noRd
.resid_ref_row_groups <- function(resid) {
  if ("group" %in% names(resid)) as.character(resid$group) else rep("1", nrow(resid))
}

#' Position of the pairs of `x` in `y`, matched by group and pair
#' @param x_group,x_pair,y_group,y_pair Character vectors.
#' @return Integer vector; `NA` for pairs that are not in `y`.
#' @keywords internal
#' @noRd
.resid_ref_match <- function(x_group, x_pair, y_group, y_pair) {
  groups <- unique(c(x_group, y_group))
  # the number of the group, up to the first ":", keeps the keys unique
  match(
    paste0(match(x_group, groups), ":", x_pair),
    paste0(match(y_group, groups), ":", y_pair)
  )
}

# Supported models --------------------------------------------------------------

#' Is a reference for the residual correlations available for this model?
#'
#' A whitelist: everything for which the standard errors of `.resid_cor_acov()`
#' were not verified against `lavaan::lavResiduals()` is rejected.
#'
#' Supported are the estimators ML (including MLM, MLMV and MLR, and FIML with
#' `missing = "ml"` or `"ml.x"`), DWLS (WLSMV), ULS (ULSMV) and WLS, with
#' continuous, ordinal and mixed indicators, one or more groups, the delta and
#' the theta parameterization, linear and nonlinear equality constraints,
#' `likelihood = "normal"` and `"wishart"`, fixed exogenous covariates
#' (`fixed.x = TRUE`) in models without categorical indicators, and, for
#' `gamma = "data"` only, sampling weights and clustered data.
#'
#' @param fit A fitted `lavaan` object.
#' @param gamma `"data"` or `"model"`, see `.resid_cor_acov()`.
#' @return Invisibly `TRUE`; an error for models that are not supported.
#' @keywords internal
#' @noRd
.resid_reference_supported <- function(fit, gamma = c("data", "model")) {
  gamma <- match.arg(gamma)
  .assert_lavaan_fit(fit)
  reject <- function(...) {
    rlang::abort(paste0("No reference for the residual correlations is available ", ...))
  }

  if (inherits(fit, "blavaan")) reject("for models fitted with blavaan.")

  opt         <- lavaan::lavInspect(fit, "options")
  est         <- opt$estimator
  missing     <- opt$missing
  categorical <- isTRUE(lavaan::lavInspect(fit, "categorical"))
  clustered   <- length(lavaan::lavInspect(fit, "cluster")) > 0L
  weighted    <- isTRUE(tryCatch(
    length(lavaan::lavInspect(fit, "sampling.weights")) > 0L,
    error = function(e) FALSE    # lavaan's way to say that there are none
  ))

  # -- Estimator and information -----------------------------------------------
  if (!(est %in% c("ML", "DWLS", "ULS", "WLS"))) {
    reject("for the estimator \"", est, "\". Supported are ML and its robust ",
           "variants, DWLS (WLSMV), ULS (ULSMV) and WLS.")
  }
  if (est == "ML" && !(opt$information[1] %in% c("expected", "observed"))) {
    reject("for the ", opt$information[1], " information matrix ",
           "(e.g. estimator = \"MLF\").")
  }
  # sam(): the estimates do not minimize one fit function for all parameters
  if (grepl("^(twostep|local)", opt$se[1])) reject("for models fitted with sam().")
  # With other standard errors, e.g. "bootstrap" or "two.stage",
  # lavaan::lavResiduals() has no standard errors for the residuals
  if (est == "ML" && !(opt$se[1] %in% c(
    "standard", "none", "robust.sem", "robust.sem.nt", "robust.huber.white",
    "robust.cluster", "robust.cluster.sem"
  ))) {
    reject("for se = \"", opt$se[1], "\"; refit the model with another `se` ",
           "(or `missing`) option.")
  }
  # The model variant is defined at the fitted model, and lavaan reports standard
  # errors to compare with only for the default, "structured"
  if (est == "ML" && !identical(opt$h1.information[1], "structured") &&
      (gamma == "model" || !.resid_ref_data_default(opt))) {
    reject("for h1.information = \"", opt$h1.information[1], "\".")
  }

  # -- Model -------------------------------------------------------------------
  if (isTRUE(opt$conditional.x)) {
    reject("for models fitted with conditional.x = TRUE.")
  }
  # The model reproduces the sample correlations of fixed covariates exactly, but
  # with categorical indicators lavaan reports non-zero standard errors for them
  if (categorical && isTRUE(opt$fixed.x) && length(lavaan::lavNames(fit, "ov.x")) > 0L) {
    reject("for models with categorical indicators and fixed exogenous covariates ",
           "(fixed.x = TRUE).")
  }
  if (isTRUE(opt$group.w.free)) reject("for models with free group weights.")
  if (!is.null(opt$correlation) && !identical(opt$correlation, FALSE)) {
    reject("for correlation structures (correlation = TRUE).")
  }
  pt <- lavaan::parTable(fit)
  if ("<~" %in% pt$op) reject("for models with composites (`<~`).")
  if (any(nzchar(pt$efa) & !is.na(pt$efa))) {
    reject("for exploratory factor models (efa(), ESEM).")
  }
  # Bounds include inequality constraints on a single parameter, which lavaan
  # stores as bounds
  if (any(pt$op %in% c("<", ">")) ||
      any(pt$free > 0L & (is.finite(pt$lower %||% NA) | is.finite(pt$upper %||% NA)))) {
    reject("for models with inequality constraints or bounds on parameters.")
  }

  # -- Data --------------------------------------------------------------------
  # Pairwise deletion with ML: lavaan reports only standard errors that ignore
  # the missing values, so the covariance matrix cannot be verified
  ok_missing <- if (est == "ML") c("listwise", "ml", "ml.x") else c("listwise", "pairwise")
  if (!(missing %in% ok_missing)) {
    reject("for missing = \"", missing, "\" with the estimator \"", est, "\".")
  }
  if (clustered && (weighted || est == "ML" && missing != "listwise")) {
    reject("for clustered data with ", if (weighted) "sampling weights." else "missing values.")
  }

  # -- Gamma -------------------------------------------------------------------
  if (gamma == "model") {
    if (categorical) {
      reject("under normal theory (reference = \"normal\") for models with ",
             "categorical indicators; use reference = \"robust\".")
    }
    if (est != "ML") {
      reject("under normal theory (reference = \"normal\") for the estimator \"",
             est, "\"; use reference = \"robust\".")
    }
    if (clustered || weighted) {
      reject("under normal theory (reference = \"normal\") for ",
             if (clustered) "clustered data" else "sampling weights",
             "; use reference = \"robust\".")
    }
  } else {
    y <- tryCatch(lavaan::lavTech(fit, "data"), error = function(e) NULL)
    if (!length(y) || !all(vapply(y, is.matrix, NA))) {
      reject("for reference = \"robust\": it needs the raw data, and the model ",
             "was fitted to summary statistics",
             if (est == "ML" && !categorical) {
               ". Only reference = \"normal\" is available."
             } else {
               "."
             })
    }
  }

  # -- Degrees of freedom and identification -----------------------------------
  if (.resid_ref_parts(fit, if (gamma == "model") "expected" else "fit")$df <= 0L) {
    reject("for models with zero degrees of freedom: they reproduce the sample ",
           "correlations exactly.")
  }
  invisible(TRUE)
}

# Covariance matrix of the residual correlations --------------------------------

#' Asymptotic covariance matrix of the Bentler residual correlations
#'
#' The residuals e = s - sigma(theta_hat) of a correct model have the asymptotic
#' covariance matrix
#'
#'   acov(e) = Q Gamma Q' / n,  Q = I - Delta (Delta' W Delta)^{-1} Delta' W,
#'
#' with s the sample moments, Gamma / n their asymptotic covariance matrix, Delta
#' the Jacobian of the model-implied moments and W the weight matrix
#' (Maydeu-Olivares & Shi, 2017, Eq. 6, p. 25). The Bentler residual correlation
#' of the variables a and b is e_ab / sqrt(s_aa s_bb); its covariance matrix is
#' that of e_ab with rows and columns divided by sqrt(s_aa s_bb) (Eq. 8 of the
#' same paper, p. 25, with the sample variances in place of the population
#' variances). With several groups, s stacks the moments of all groups, the
#' blocks of W and Gamma are n_g / N * W_g and Gamma_g / n_g, and equality
#' constraints enter as described at `.resid_ref_parts()`. Across-group
#' constraints make the residuals of different groups dependent, so there is one
#' joint matrix V for the pairs of all groups.
#'
#' Variants, all from `lavaan::lavTech()`:
#' * `"data"`: Gamma is `"gamma"`, estimated from the data (fourth-order moments
#'   for complete continuous data, the covariance matrix of thresholds and
#'   polychoric correlations for categorical data, a sandwich estimator for FIML);
#'   W is that of the fit.
#' * `"model"`: normal theory at the fitted model (ML only). W is the expected
#'   information matrix of the saturated model and Gamma its inverse, whatever
#'   type of information, standard errors or robust ML estimator the fit uses. V
#'   reduces to (W^{-1} - Delta (Delta' W Delta)^{-1} Delta') / n and is positive
#'   semidefinite.
#' * `"structured"`: the same with the information matrix used by the fit, which
#'   is what `lavaan::lavResiduals(h1_acov = "structured")` computes. It serves
#'   only as a comparison in `.resid_acov_check()`. It equals `"model"` for fits
#'   with the expected information. With the observed information, V can have
#'   negative eigenvalues, which `B` drops, and negative variances, for which `se`
#'   is zero.
#'
#' Why `"model"` does not use the observed information: its inverse is not
#' positive definite for some models that fit poorly, and in simulations with
#' correct models the reference became too wide
#' (`dev/simulations/hopper-reference/information_study.R`). The expected
#' information needs one more assumption if values are missing. It is the average
#' over the patterns of missing values of the information of the observed
#' variables, and it is consistent only if the values are missing completely at
#' random (Savalei & Rosseel, 2022, Eq. 8-11, p. 166, and Table 3, p. 168).
#'
#' Only the rows of Q that belong to pairs are formed, and Gamma is used one
#' group at a time.
#'
#' A residual correlation can have no sampling variance, e.g. that of a pair with
#' a free residual covariance under DWLS (`.resid_ref_zero_se`). Its standard
#' error and its row of `B` are set to exactly zero.
#'
#' The function does not check whether the model is supported; see
#' `.resid_reference_supported()` and `.resid_acov_check()`.
#'
#' @references
#' Maydeu-Olivares, A., & Shi, D. (2017). Effect sizes of model misfit in
#' structural equation models: Standardized residual covariances and residual
#' correlations. *Methodology*, 13(Supplement), 23-30.
#' \doi{10.1027/1614-2241/a000129}
#'
#' Savalei, V., & Rosseel, Y. (2022). Computational options for standard errors
#' and test statistics with incomplete normal and nonnormal data in SEM.
#' *Structural Equation Modeling*, 29(2), 163-181.
#' \doi{10.1080/10705511.2021.1877548}
#'
#' @param fit A fitted `lavaan` object.
#' @param gamma `"data"`, `"model"` or `"structured"`.
#' @return List with
#'   * `pairs`: tibble with one row per pair of variables and group, groups in
#'     the order of the fit; columns `group`, `v1`, `v2` and `pair` as in
#'     [resid_cor()] (`group` is `"1"` for a single group) and `scale`
#'     (1 / sqrt(s_aa s_bb));
#'   * `B`: matrix (pairs x rank) with B B' = V. V is singular; eigenvalues below
#'     1e-10 of the largest one are dropped;
#'   * `se`: standard errors, from the diagonal of V;
#'   * `rank`: integer, the number of columns of `B` (0 if no residual
#'     correlation has sampling variance);
#'   * `n`: total sample size;
#'   * `n_moments`: number of moments (rows of Delta) over all groups;
#'   * `gamma`: the variant.
#' @keywords internal
#' @noRd
.resid_cor_acov <- function(fit, gamma = c("data", "model", "structured")) {
  gamma  <- match.arg(gamma)
  parts  <- .resid_ref_parts(fit, if (gamma == "model") "expected" else "fit")
  n_g    <- parts$n_g
  ng     <- length(n_g)
  n      <- sum(n_g)
  labels <- .resid_ref_groups(fit)

  # Rows of the pairs among the moments of each group. lavaan labels the
  # (co)variances "a~~b"; lavInspect() names the sample variances.
  rn   <- .resid_ref_tech(fit, "delta.rownames")
  stat <- lavaan::lavInspect(fit, "sampstat")
  if (ng == 1L) stat <- list(stat)
  pairs_g <- lapply(seq_len(ng), function(g) {
    ab  <- strsplit(rn[[g]], "~~", fixed = TRUE)
    row <- which(vapply(ab, function(x) length(x) == 2L && x[1] != x[2], NA))
    a   <- vapply(ab[row], `[`, "", 1L)
    b   <- vapply(ab[row], `[`, "", 2L)
    s   <- diag(unclass(stat[[g]]$cov))
    if (length(row) != choose(length(s), 2) || !all(c(a, b) %in% names(s))) {
      rlang::abort(paste0(
        "The pairs of variables could not be identified among the moments that ",
        "lavaan::lavTech() reports for this model."
      ))
    }
    v1 <- pmin(a, b)
    v2 <- pmax(a, b)
    tibble::tibble(
      group = labels[g],
      v1    = v1,
      v2    = v2,
      pair  = paste0(v1, "-", v2),
      scale = unname(1 / sqrt(s[a] * s[b])),
      row   = row
    )
  })
  n_pairs <- vapply(pairs_g, nrow, 1L)
  g_pair  <- rep(seq_len(ng), n_pairs)
  pairs   <- dplyr::bind_rows(pairs_g)

  Gamma <- if (gamma == "data") {
    lapply(unname(.resid_ref_tech(fit, "gamma")), .resid_ref_square)
  } else {
    lapply(parts$W, .resid_ref_inverse)
  }
  if (!identical(vapply(Gamma, nrow, 1L), vapply(parts$W, nrow, 1L))) {
    rlang::abort(paste0(
      "The covariance matrix of the sample moments returned by lavaan::lavTech() ",
      "does not match the moments of the model."
    ))
  }

  # Pair rows of Delta K (K' Delta' W Delta K)^{-1}, then the pair rows of Q for
  # the moments of one group at a time
  P <- do.call(rbind, Map(function(d, p) d[p$row, , drop = FALSE], parts$DK, pairs_g)) %*%
    parts$inv
  V <- matrix(0, nrow(pairs), nrow(pairs))
  for (g in seq_len(ng)) {
    Q  <- -tcrossprod(P, parts$WDK[[g]])
    ij <- cbind(which(g_pair == g), pairs_g[[g]]$row)
    Q[ij] <- Q[ij] + 1
    V <- V + tcrossprod(Q %*% Gamma[[g]], Q) / n_g[g]
  }
  V <- V * tcrossprod(pairs$scale)
  V <- (V + t(V)) / 2
  if (!all(is.finite(V))) {
    rlang::abort("The covariance matrix of the residual correlations is not finite.")
  }

  zero <- abs(diag(V)) * n < .resid_ref_zero_se^2
  se   <- sqrt(pmax(diag(V), 0))
  se[zero] <- 0

  B <- matrix(0, nrow(pairs), 0L)
  if (!all(zero)) {
    ev   <- eigen(V[!zero, !zero, drop = FALSE], symmetric = TRUE)
    keep <- ev$values > 1e-10 * max(ev$values)
    B    <- matrix(0, nrow(pairs), sum(keep))
    B[!zero, ] <- ev$vectors[, keep, drop = FALSE] *
      rep(sqrt(ev$values[keep]), each = sum(!zero))
  }

  list(
    pairs     = pairs[c("group", "v1", "v2", "pair", "scale")],
    B         = B,
    se        = se,
    rank      = ncol(B),
    n         = n,
    n_moments = sum(lengths(rn)),
    gamma     = gamma
  )
}

#' Largest discrepancy between two sets of standard errors
#' @param ours,lav Standard errors of the same pairs; `lav` from lavaan.
#' @param n Total sample size.
#' @return List with `max` (largest relative difference), `i` (its position) and
#'   `ok`. Standard errors that are zero up to rounding in both sets agree; `NA`
#'   in `lav` (lavaan's result for a negative variance) counts as zero.
#' @keywords internal
#' @noRd
.resid_ref_compare <- function(ours, lav, n) {
  zero <- 10 * .resid_ref_zero_se / sqrt(n)
  d    <- abs(ours - lav) / lav
  d[is.na(lav)] <- Inf
  d[ours < zero & (is.na(lav) | lav < zero)] <- 0
  i <- which.max(d)
  list(max = d[i], i = i, ok = d[i] <= .resid_ref_se_tol)
}

#' Check the covariance matrix of the residual correlations against lavaan
#'
#' The computation relies on several internal quantities of lavaan, whose
#' definition may change. This guard compares the result with the standard errors
#' that lavaan reports for the same fit.
#'
#' 1. Structure (always): dimensions, finite values, the same pairs as in
#'    `resid`, no standard error below zero, residual correlations of zero where
#'    the standard error is zero, and a positive semidefinite V: a negative
#'    eigenvalue dropped from `B` shows up as a difference between B B' and the
#'    squared standard errors.
#' 2. Standard errors. The variants of `.resid_cor_acov()` differ only in Gamma
#'    and in the type of information in W, so the agreement of one of them with
#'    lavaan verifies Delta, the constraints, the group weights, the inverse, the
#'    scaling and the pairing for all. One of these must hold:
#'    a. the `"data"` variant agrees with `resid$se`, the default of
#'       `lavaan::lavResiduals()`;
#'    b. the `"structured"` variant agrees with
#'       `lavaan::lavResiduals(h1_acov = "structured")`. It is the `"model"`
#'       variant for fits with the expected information. For the others it is
#'       computed only for this comparison. Where it gives a negative variance,
#'       lavaan reports `NA`, which counts as agreement (`.resid_ref_compare()`).
#'
#'    For the fits of `.resid_ref_data_default()`, lavaan has no normal-theory
#'    standard errors and only (a) can hold. For the others, i.e. ML with standard
#'    errors that are not robust, (b) needs one more call of `lavResiduals()`. It
#'    is made only for models with at most `.resid_ref_max_moments` moments; for
#'    larger ones, step 1 is the whole check.
#'
#' @param acov Result of `.resid_cor_acov()`.
#' @param fit A fitted `lavaan` object.
#' @param resid Tibble from `resid_cor(fit, type = "cor.bentler")`.
#' @param gamma The variant requested, `"data"` or `"model"`.
#' @return Invisibly `TRUE`; an error if the check fails.
#' @keywords internal
#' @noRd
.resid_acov_check <- function(acov, fit, resid, gamma) {
  fail <- function(...) {
    rlang::abort(paste0(
      "The reference for the residual correlations failed an internal check: ", ...
    ))
  }

  # -- 1. Structure --------------------------------------------------------------
  pairs <- acov$pairs
  if (!identical(acov$gamma, gamma)) fail("it was computed for another variant.")
  if (!is.matrix(acov$B) || nrow(acov$B) != nrow(pairs) || ncol(acov$B) != acov$rank ||
      length(acov$se) != nrow(pairs)) {
    fail("the dimensions do not match.")
  }
  if (!all(is.finite(acov$B)) || !all(is.finite(acov$se)) || any(acov$se < 0)) {
    fail("the covariance matrix has invalid values.")
  }
  i <- .resid_ref_match(pairs$group, pairs$pair, .resid_ref_row_groups(resid), resid$pair)
  if (nrow(pairs) != nrow(resid) || anyNA(i) || anyDuplicated(i)) {
    fail("the pairs of variables do not match those of resid_cor().")
  }
  if (max(abs(rowSums(acov$B^2) - acov$se^2)) > .resid_ref_se_tol * max(acov$se^2)) {
    fail("the covariance matrix is not positive semidefinite.")
  }
  opt <- lavaan::lavInspect(fit, "options")
  bad <- which(acov$se == 0 & abs(resid$cor[i]) > .resid_ref_zero_cor)
  if (length(bad)) {
    # Example: full-information ML and uncorrelated factors with three indicators.
    # The expected information gives the residuals within a factor no variance, but
    # unlike with complete data they are not exactly zero.
    fail(
      sprintf(
        paste0("the residual correlation of %s is %.2g, but its asymptotic variance ",
               "is zero. The estimation may not have fully converged, or the normal ",
               "approximation does not hold for this model."),
        pairs$pair[bad[1]], resid$cor[i[bad[1]]]
      ),
      if (gamma == "model" && opt$missing %in% c("ml", "ml.x")) {
        " With missing values, use reference = \"robust\"."
      }
    )
  }

  # -- 2. Standard errors --------------------------------------------------------
  se_of <- function(variant) {
    # the same matrix for fits with the expected information
    if (variant == "structured" && opt$information[1] == "expected") variant <- "model"
    if (gamma == variant) return(acov$se)
    other <- .resid_cor_acov(fit, variant)
    if (!identical(other$pairs, pairs)) fail("the pairs of the variants differ.")
    other$se
  }
  data_default <- .resid_ref_data_default(opt)
  ours <- lav <- cmp <- NULL
  if ("se" %in% names(resid) && (gamma == "data" || data_default)) {
    ours <- se_of("data")
    lav  <- resid$se[i]
    cmp  <- .resid_ref_compare(ours, lav, acov$n)
    if (cmp$ok) return(invisible(TRUE))
  }
  if (!data_default) {
    if (acov$n_moments > .resid_ref_max_moments) return(invisible(TRUE))
    x <- tryCatch(
      lavaan::lavResiduals(fit, type = "cor.bentler", se = TRUE, zstat = FALSE,
                           summary = FALSE, h1_acov = "structured"),
      error = function(e) {
        fail("lavaan::lavResiduals(h1_acov = \"structured\") failed with: ",
             conditionMessage(e))
      }
    )
    groups <- .resid_ref_groups(fit)
    if (length(groups) == 1L) x <- list(x)
    lav <- numeric(nrow(pairs))
    for (g in seq_along(groups)) {
      k <- pairs$group == groups[g]
      lav[k] <- unclass(x[[g]]$cov.se)[cbind(pairs$v1[k], pairs$v2[k])]
    }
    ours <- se_of("structured")
    cmp  <- .resid_ref_compare(ours, lav, acov$n)
    if (cmp$ok) return(invisible(TRUE))
  }
  if (is.null(cmp)) fail("lavaan reports no standard errors for this model.")

  fail(sprintf(
    paste0(
      "the standard errors differ from those of lavaan::lavResiduals(), most for ",
      "%s%s (%.4g, lavaan: %.4g). This combination of model and lavaan version ",
      "(%s) is not supported. If the variances of the variables differ by orders ",
      "of magnitude, rescale the variables and refit the model."
    ),
    pairs$pair[cmp$i],
    if (length(unique(pairs$group)) > 1L) paste0(" in group ", pairs$group[cmp$i]) else "",
    ours[cmp$i], lav[cmp$i], as.character(utils::packageVersion("lavaan"))
  ))
}

# Simulated curves and envelope --------------------------------------------------

#' Curves of ordered absolute values of draws from N(0, B B')
#'
#' Draws vectors B z with z standard normal and keeps, within each group, the
#' largest absolute values in decreasing order. The vectors are generated
#' `chunk` at a time, because `n_draws` x pairs numbers may not fit into memory.
#' Uses the current state of the random number generator.
#'
#' @param B Matrix, pairs x rank.
#' @param pairs Data frame with the column `group`, one row per row of `B`.
#' @param n_draws Number of curves.
#' @param n_max Largest number of values to keep per group.
#' @param chunk Number of curves generated at a time.
#' @return List with `curves` (matrix, `n_draws` x d; the columns of a group are
#'   its min(`n_max`, pairs of the group) largest absolute values, and the groups
#'   follow each other in the order of `pairs`) and `index` (tibble with `group`
#'   and `rank` of the d columns).
#' @keywords internal
#' @noRd
.resid_reference_curves <- function(B, pairs, n_draws, n_max, chunk = 250L) {
  groups <- unique(pairs$group)
  cols   <- lapply(groups, function(g) which(pairs$group == g))
  k      <- pmin(n_max, lengths(cols))
  index  <- tibble::tibble(group = rep(groups, k), rank = sequence(k))

  curves <- matrix(0, n_draws, sum(k))
  tB     <- t(B)
  for (start in seq(1, n_draws, by = chunk)) {
    i <- seq(start, min(n_draws, start + chunk - 1))
    X <- abs(matrix(stats::rnorm(length(i) * nrow(tB)), length(i)) %*% tB)
    curves[i, ] <- do.call(cbind, Map(function(j, k) {
      A <- X[, j, drop = FALSE]
      # rows one after another, each in decreasing order
      A <- matrix(A[order(row(A), -A)], nrow = length(i), byrow = TRUE)
      A[, seq_len(k), drop = FALSE]
    }, cols, k))
  }
  list(curves = curves, index = index)
}

#' Number of curves that a global envelope may leave out
#'
#' The largest whole number not above alpha * s. The small constant absorbs the
#' rounding error of alpha = 1 - level: 1 - 0.9 is slightly less than 0.1, and
#' without it the test at level 0.9 with s = 1000 would reject at most 99 instead
#' of 100 of 1000 equally likely ranks.
#' @param level Coverage, between 0 and 1.
#' @param s Number of curves, including the observed one.
#' @return Whole number, at least 1; an error if alpha * s < 1.
#' @keywords internal
#' @noRd
.envelope_n_out <- function(level, s) {
  alpha <- 1 - level
  n_out <- floor(alpha * s + 1e-8)
  if (n_out < 1) {
    rlang::abort(sprintf(
      paste0("%d simulated curves are too few for `level = %s`: the envelope would ",
             "contain every curve. Increase `n_draws` to at least %.0f or lower `level`."),
      as.integer(s - 1), format(level), ceiling(1 / alpha - 1e-8) - 1
    ))
  }
  n_out
}

#' Global envelope test with the extreme rank length measure
#'
#' Compares an observed curve T_1 with n curves T_2, ..., T_s (s = n + 1)
#' simulated under the null hypothesis. All s curves are ordered from the most to
#' the least extreme by the extreme rank length (ERL) measure:
#'
#' 1. Pointwise ranks: r_ik is the rank of T_ik in column k (the smallest value
#'    has rank 1, ties get the average rank); R_ik = s + 1 - r_ik for
#'    `alternative = "greater"` and min(r_ik, s + 1 - r_ik) for `"two.sided"`
#'    (Myllymaki & Mrkvicka, 2024, Appendix A.1, p. 35).
#' 2. The ranks of each curve are sorted increasingly, and
#'    E_i = #\{i': R_i' < R_i\} / s, where < is the lexicographic order of the
#'    sorted rank vectors (Eq. 9, p. 36).
#' 3. The p-value is #\{i: E_i <= E_1\} / s (p. 36).
#' 4. With alpha = 1 - level, E_(alpha) is the largest of the E_i such that at
#'    most alpha s of the curves have E_i < E_(alpha) (Definition 2.1, point 1,
#'    p. 8). The envelope is the range of the curves with E_i >= E_(alpha)
#'    (Eq. 10, p. 36).
#'
#' If the null hypothesis is simple and there are no ties, the test is exact, and
#' the observed curve leaves the envelope at some point if and only if
#' p <= alpha ("intrinsic graphical interpretation", Definition 2.1). In floating
#' point arithmetic, compare `p_value * s` with `alpha * s` if alpha * s is a
#' whole number, see `.envelope_n_out()`.
#'
#' The cost is that of sorting: O(s d log(s d)).
#'
#' @references
#' Myllymaki, M., & Mrkvicka, T. (2024). GET: Global envelopes in R. *Journal of
#' Statistical Software*, 111(3), 1-40. \doi{10.18637/jss.v111.i03}
#'
#' @param obs Numeric vector of length d, the observed curve.
#' @param sim Numeric matrix, n x d, the simulated curves in rows.
#' @param level Coverage of the envelope.
#' @param alternative `"greater"` if only large values are extreme, `"two.sided"`
#'   if both small and large values are.
#' @return List with `p_value`, `lower` and `upper` (length d; `lower` is `-Inf`
#'   for `"greater"`) and `n_outside` (number of the s curves with
#'   E_i < E_(alpha)).
#' @keywords internal
#' @noRd
.global_envelope <- function(obs, sim, level = 0.95,
                             alternative = c("greater", "two.sided")) {
  alternative <- match.arg(alternative)
  if (!is.numeric(obs) || !is.matrix(sim) || !is.numeric(sim) ||
      !length(obs) || ncol(sim) != length(obs) || !nrow(sim)) {
    rlang::abort("`sim` must be a numeric matrix with one column per value of `obs`.")
  }
  curves <- rbind(unname(obs), unname(sim))
  if (!all(is.finite(curves))) rlang::abort("`obs` and `sim` must be finite.")
  s     <- nrow(curves)
  d     <- ncol(curves)
  n_out <- .envelope_n_out(level, s)

  # Pointwise ranks, doubled: average ranks are multiples of 1/2, and whole
  # numbers are compared exactly and sorted faster
  r <- vapply(seq_len(d), function(k) rank(curves[, k], ties.method = "average"), numeric(s))
  r <- if (alternative == "greater") s + 1 - r else pmin(r, s + 1 - r)
  r <- matrix(as.integer(round(2 * r)), s, d)

  # Ranks sorted within each curve, then the curves in lexicographic order
  r <- matrix(r[order(row(r), r, method = "radix")], s, d, byrow = TRUE)
  o <- do.call(order, c(lapply(seq_len(d), function(k) r[, k]), method = "radix"))
  r <- r[o, , drop = FALSE]

  # n_less[i] = s * E_i: number of curves strictly before curve i. Curves with
  # the same sorted ranks share the position of the first of them.
  new <- c(TRUE, rowSums(r[-1L, , drop = FALSE] != r[-s, , drop = FALSE]) > 0)
  n_less <- integer(s)
  n_less[o] <- which(new)[cumsum(new)] - 1L

  # n_less[i] is also the number of curves with E < E_i, so that E_(alpha) is the
  # largest E_i with n_less[i] <= alpha s
  crit   <- max(n_less[n_less <= n_out])
  inside <- curves[n_less >= crit, , drop = FALSE]

  list(
    p_value   = sum(n_less <= n_less[1L]) / s,
    lower     = if (alternative == "greater") rep(-Inf, d) else apply(inside, 2L, min),
    upper     = apply(inside, 2L, max),
    n_outside = s - nrow(inside)
  )
}

# Engine -------------------------------------------------------------------------

#' Reference for the largest absolute residual correlations
#'
#' Compares the `n_max` largest absolute Bentler residual correlations of each
#' group with their distribution under the hypothesis that the model is correct.
#' The vector of all residual correlations is drawn `n_draws` times from its
#' asymptotic normal distribution (`.resid_cor_acov()`), and its absolute values
#' are ordered within each group like the observed ones. For several groups, the
#' draws, the simultaneous limit and the p-value are joint over all groups.
#'
#' Residual correlations without sampling variance (see `.resid_cor_acov()`) are
#' zero up to the precision of the optimizer, while their simulated values are
#' exactly zero. Both `cor` and `abs_cor` are set to zero for them; otherwise a
#' value of 1e-8 would count as larger than all simulated ones.
#'
#' `simultaneous` is at least as large as `pointwise`, with one exception. If the
#' curves have only one dimension (`n_max = 1` in a single group, or a model with
#' one degree of freedom), both are order statistics of the same simulated values,
#' but the envelope also counts the observed curve. When alpha * (`n_draws` + 1)
#' is a whole number, e.g. for 999 but not for 5000 draws, `simultaneous` can then
#' be the next smaller simulated value.
#'
#' @param fit A fitted `lavaan` object.
#' @param n_max Number of residual correlations per group.
#' @param reference `"robust"`: covariance matrix of the sample moments estimated
#'   from the data; `"normal"`: normal theory at the fitted model (variants
#'   `"data"` and `"model"` of `.resid_cor_acov()`).
#' @param level Coverage of the pointwise and simultaneous limits.
#' @param n_draws Number of draws.
#' @param seed `NULL` to use the current state of the random number generator, or
#'   a single whole number for `withr::with_seed()`.
#' @return Tibble with one row per group and rank: `group` (`"1"` for a single
#'   group), `rank` (1 = largest), `pair`, `cor`, `abs_cor`, `median` (of the
#'   simulated values at this rank), `pointwise` (their `level` quantile, type 1),
#'   `simultaneous` (upper limit of the global envelope, see
#'   `.global_envelope()`) and `p_value` (of the global envelope test, the same
#'   in all rows).
#' @keywords internal
#' @noRd
.hopper_reference <- function(fit,
                              n_max     = 15,
                              reference = c("robust", "normal"),
                              level     = 0.95,
                              n_draws   = 5000,
                              seed      = NULL) {
  # -- Arguments ---------------------------------------------------------------
  reference <- match.arg(reference)
  is_whole <- function(x, min) {
    is.numeric(x) && length(x) == 1L && is.finite(x) && x == round(x) &&
      x >= min && x <= .Machine$integer.max
  }
  if (!is_whole(n_max, 1)) rlang::abort("`n_max` must be a single whole number of at least 1.")
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
      level <= 0 || level >= 1) {
    rlang::abort("`level` must be a single number between 0 and 1.")
  }
  if (!is_whole(n_draws, 1)) {
    rlang::abort("`n_draws` must be a single whole number of at least 1.")
  }
  if (!is.null(seed) && !(is.numeric(seed) && is_whole(abs(seed), 0))) {
    rlang::abort("`seed` must be NULL or a single whole number.")
  }
  .envelope_n_out(level, n_draws + 1)   # fail before the slow part
  gamma <- switch(reference, robust = "data", normal = "model")

  # -- Observed residuals and their covariance matrix ----------------------------
  .resid_reference_supported(fit, gamma)
  resid <- resid_cor(fit, type = "cor.bentler")
  acov  <- .resid_cor_acov(fit, gamma)
  if (acov$rank == 0L) {
    rlang::abort(paste0(
      "No reference for the residual correlations is available: under this model ",
      "the asymptotic variance of every residual correlation is zero."
    ))
  }
  .resid_acov_check(acov, fit, resid, gamma)

  # -- Observed curve ------------------------------------------------------------
  resid$group <- .resid_ref_row_groups(resid)
  j    <- .resid_ref_match(resid$group, resid$pair, acov$pairs$group, acov$pairs$pair)
  zero <- acov$se[j] == 0
  resid$cor[zero]     <- 0
  resid$abs_cor[zero] <- 0
  obs <- lapply(unique(acov$pairs$group), function(g) {
    x <- resid[resid$group == g, ]
    x <- x[order(-x$abs_cor), ]
    x[seq_len(min(n_max, nrow(x))), ]
  }) |>
    dplyr::bind_rows()

  # -- Simulated curves ------------------------------------------------------------
  draw <- function() .resid_reference_curves(acov$B, acov$pairs, n_draws, n_max)
  sim  <- if (is.null(seed)) draw() else withr::with_seed(seed, draw())
  env  <- .global_envelope(obs$abs_cor, sim$curves, level, "greater")

  tibble::tibble(
    group        = sim$index$group,
    rank         = sim$index$rank,
    pair         = obs$pair,
    cor          = obs$cor,
    abs_cor      = obs$abs_cor,
    median       = apply(sim$curves, 2L, stats::median),
    pointwise    = apply(sim$curves, 2L, stats::quantile, probs = level,
                         type = 1, names = FALSE),
    simultaneous = env$upper,
    p_value      = env$p_value
  )
}
