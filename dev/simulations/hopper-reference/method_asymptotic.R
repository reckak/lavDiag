# Asymptotic reference: null draws of the residual-correlation vector from the
# asymptotic distribution of the fitted residuals, without refitting.
#
# With s the vector of sample statistics, sigma(theta) its model-implied
# counterpart, Delta = d sigma / d theta', W the estimator's weight matrix and
# Gamma the asymptotic covariance matrix of sqrt(N) * s, the residuals
# e = s - sigma(theta_hat) of a correct model satisfy
#
#   sqrt(N) e -> N(0, Omega),  Omega = Q Gamma Q',  Q = I - Delta A^{-1} Delta' W,
#   A = Delta' W Delta
#
# (Ogasawara, 2001; Maydeu-Olivares, 2017, Psychometrika 82, 533-558). This is
# the matrix behind the standard errors of lavaan::lavResiduals()
# (lavaan:::lav_residuals_acov, z_type = "standardized"), which builds
# Q = I - Delta A0^{-1} Delta' W from lavTech(fit, "delta"), the expected h1
# information as W (its diagonal for DWLS/ULS) and the model information
# A0 = Delta' W Delta, and takes Gamma from the stored NACOV (robust
# estimators) or from the h1 information (plain ML).
#
# Bentler metric. Continuous data: element (i, j) of the residual covariance
# matrix is divided by sqrt(s_ii s_jj), with the observed (ML, divide-by-N)
# variances treated as fixed constants, exactly as lav_residuals_acov does
# (a diagonal Jacobian built from vech(tcrossprod(1 / sqrt(diag(S))))).
# Ordinal data: the residuals of the polychoric correlations are already on the
# correlation scale and lavaan applies no rescaling.
#
# Only exported lavaan functions are used (cfa(), lavInspect()); the
# unexported lav_residuals_acov serves as a reference in check_asymptotic.R.
#
#   reference_fun(obs)     robust Gamma: ADF (fourth-moment) NACOV of an MLM fit
#                          for continuous data; NACOV of thresholds and
#                          polychoric correlations of the WLSMV fit for ordinal
#                          data. W: normal-theory weight at Sigma(theta_hat)
#                          (continuous) or the DWLS diagonal weight (ordinal).
#   reference_fun_nt(obs)  continuous data only: normal-theory Gamma at the
#                          fitted model, Gamma_NT = W^{-1} (Browne, 1984), so
#                          that Omega = W^{-1} - Delta A^{-1} Delta'. This
#                          equals lavaan's lavResiduals(<ML fit>,
#                          h1_acov = "structured"); lavaan's default
#                          h1_acov = "unstructured" evaluates Gamma_NT at S
#                          instead (see check_asymptotic.R).

# Position of each PAIR_IDX pair in lavaan's vectorization of a symmetric 9 x 9
# matrix: column-wise lower triangle, with or without the diagonal, after an
# offset (thresholds come first for ordinal data).
.asy_pair_pos <- function(diagonal, offset = 0L) {
  M <- matrix(0L, 9L, 9L)
  lt <- lower.tri(M, diag = diagonal)
  M[lt] <- seq_len(sum(lt))
  M <- M + t(M)   # only off-diagonal positions are used below
  offset + M[PAIR_IDX]
}

# Full Omega (Gamma metric, i.e. acov of sqrt(N) e) and the Bentler-metric
# covariance matrix of the 36 pair residuals, Omega_pairs / N.
#   version "robust" or "nt"
.asy_omega <- function(obs, version = c("robust", "nt")) {
  version <- match.arg(version)
  ordinal <- obs$cell$type == "ordinal"
  if (ordinal && version == "nt") {
    stop("the normal-theory version applies to continuous data only", call. = FALSE)
  }
  fit <- suppressWarnings(
    if (ordinal) {
      lavaan::cfa(MODEL, data = obs$data, ordered = TRUE)
    } else {
      lavaan::cfa(MODEL, data = obs$data, meanstructure = FALSE,
                  estimator = if (version == "robust") "MLM" else "ML")
    }
  )
  if (!isTRUE(lavaan::lavInspect(fit, "converged"))) {
    stop("the full refit of the observed data did not converge", call. = FALSE)
  }
  if (!identical(lavaan::lavNames(fit, "ov"), VN)) {
    stop("unexpected order of observed variables", call. = FALSE)
  }
  Delta <- lavaan::lavInspect(fit, "delta")
  W     <- lavaan::lavInspect(fit, "wls.v")
  if (ordinal) W <- diag(diag(W))   # DWLS weight (lavaan stores it diagonal)
  A <- crossprod(Delta, W %*% Delta)
  Q <- diag(nrow(Delta)) - Delta %*% solve(A, crossprod(Delta, W))
  Gamma <- if (version == "robust") lavaan::lavInspect(fit, "gamma") else solve(W)
  Omega <- Q %*% Gamma %*% t(Q)
  Omega <- (Omega + t(Omega)) / 2

  N <- lavaan::lavInspect(fit, "nobs")
  if (ordinal) {
    pos <- .asy_pair_pos(diagonal = FALSE, offset = sum(lavaan::lavInspect(fit, "th.idx") != 0L))
    scale <- rep(1, P_PAIRS)
  } else {
    pos <- .asy_pair_pos(diagonal = TRUE)
    s <- diag(lavaan::lavInspect(fit, "sampstat")$cov)
    scale <- 1 / sqrt(s[PAIR_IDX[, 1]] * s[PAIR_IDX[, 2]])
  }
  n_mom <- if (ordinal) length(pos) + pos[1] - 1L else 9L * 10L / 2L
  if (nrow(Omega) != n_mom) stop("unexpected length of the moment vector", call. = FALSE)
  V <- Omega[pos, pos] * tcrossprod(scale) / N
  list(Omega = Omega, V = V, N = N, fit = fit, df = lavaan::fitMeasures(fit, "df"),
       Delta = Delta, W = W, Gamma = Gamma, pos = pos, scale = scale)
}

# n draws from N(0, V) through the symmetric square root of V; V has rank
# df < P_PAIRS, so tiny negative eigenvalues (rounding) are set to zero.
.asy_draw <- function(V, n) {
  ev <- eigen(V, symmetric = TRUE)
  tol <- max(ev$values) * 1e-10
  if (min(ev$values) < -sqrt(.Machine$double.eps) * max(ev$values)) {
    warning("covariance of the residuals has clearly negative eigenvalues", call. = FALSE)
  }
  root <- ev$vectors %*% (sqrt(pmax(ev$values, 0) * (ev$values > tol)) * t(ev$vectors))
  matrix(stats::rnorm(n * ncol(V)), n, ncol(V)) %*% root
}

reference_fun <- function(obs) {
  .asy_draw(.asy_omega(obs, "robust")$V, B_REF)
}

reference_fun_nt <- function(obs) {
  .asy_draw(.asy_omega(obs, "nt")$V, B_REF)
}
