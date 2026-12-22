# Extension of the hopper-plot reference study (common.R): skewed data, a
# 30-indicator model and an evaluation of the global rank envelope.
#
# Self-contained: nothing from common.R is needed at run time (the constants
# there are hard-coded for 9 indicators). The generators reproduce the data of
# the first study exactly for the 9-indicator normal / nonnormal / ordinal
# cells (same cell index, same seed, same sequence of random numbers), which
# check_extended.R verifies against the stored results of the first study.
#
# One replicate = one dataset, one lean fit, no refits. From that fit the
# covariance matrix V of the Bentler residual correlations of all pairs is
# built in up to three variants, and for every variant N_DRAWS residual vectors
# are drawn from N(0, V), turned into ordered absolute values and compared
# with the observed curve over the K_TOP largest values.
#
#   data        V = Q Gamma_data Q' / N, Gamma_data = lavTech(fit, "gamma")
#               (ADF fourth moments for continuous data, the NACOV of
#               thresholds and polychoric correlations for ordinal data)
#   model       V = Q W^{-1} Q' / N with W the structured expected h1
#               information, i.e. the normal-theory Gamma at the fitted model
#               (continuous cells only)
#   elliptical  eta_hat * V_model, eta_hat = Mardia's relative multivariate
#               kurtosis (Browne, 1984, BJMSP 37, eq. 4.4). The elliptical
#               Gamma is eta * Gamma_NT + (eta - 1) sigma sigma' (eq. 4.3);
#               for a model that is invariant under a constant scaling factor
#               sigma lies in the column space of Delta, Q sigma = 0, and the
#               second term drops out (cf. Browne, 1984, Proposition 5).
#               Continuous cells only; exploratory.
#
# Q = I - Delta (Delta' W Delta)^{-1} Delta' W (Maydeu-Olivares & Shi, 2017,
# Methodology 13, Eq. 6 and 8), exactly the logic of resid_cor_acov() in
# prototype_reference.R, written out for a single group without equality
# constraints and returning both Gamma variants from one Q.
#
# Global rank envelope: Myllymaki et al. (2017, JRSS B 79, 381-404), Section
# 4.3, eq. 15, and Myllymaki & Mrkvicka (2024, JSS 111(3)), Appendix A.1, for
# the one-sided case "greater". The envelope is built from the simulated curves
# only (as the package would draw it) and the observed curve is then compared
# with it; see global_envelope().

EXT_K_TOP   <- 15L     # ranks covered (default n_max of hopper_plot())
EXT_N_DRAWS <- 5000L   # simulated curves per replicate and variant
EXT_ALPHA   <- 0.05
EXT_N_CAT   <- 4L
EXT_MISSPEC_COV <- 0.10  # omitted residual covariance in the misspecified cells
EXT_R_CONT  <- 1000L   # replicates per continuous cell
EXT_R_ORD   <- 500L    # replicates per ordinal cell

# Scale mixture of the "skewdep" data: 20 % of the rows have 4x the variance.
EXT_MIX_P <- 0.2
EXT_MIX_W <- 4

if (!exists("STUDY_DIR")) {
  STUDY_DIR <- normalizePath(file.path("dev", "simulations", "hopper-reference"))
}
EXT_OUT <- file.path(STUDY_DIR, "results_extended")

# ---- design -------------------------------------------------------------------

# Data types
#   normal     multivariate normal
#   nonnormal  elliptical scale mixture of the first study (10 % of the rows
#              have 9x the variance; excess kurtosis 5.33)
#   skewed     independent standardized chi-square(2) sources (skewness 2,
#              excess kurtosis 6): eta = L z, y = Lambda eta + e. Factors and
#              unique factors are mutually independent, so this distribution
#              satisfies the conditions of asymptotic robustness and the
#              normal-theory covariance matrix of the residuals stays
#              asymptotically correct (checked numerically in check_extended.R).
#   skewdep    the skewed data multiplied row-wise by an independent random
#              scale (EXT_MIX_P, EXT_MIX_W), rescaled so that the covariance
#              matrix is unchanged: skewed, non-elliptical AND with dependent
#              factors and unique factors, so that normal theory fails. Added
#              to the requested design because "skewed" alone cannot separate
#              the reference variants.
#   ordinal    multivariate normal latent responses cut into 4 categories
#
# The cell index determines the seeds. The 9-indicator normal / nonnormal /
# ordinal cells keep the index (1..12) they have in common.R::cells(), so their
# datasets are those of the first study.
ext_cells <- function() {
  one <- function(p, types) {
    d <- rbind(
      expand.grid(N = c(200L, 500L, 1000L), type = types, misspec = FALSE,
                  stringsAsFactors = FALSE),
      data.frame(N = 500L, type = types, misspec = TRUE, stringsAsFactors = FALSE)
    )
    d$p <- p
    d
  }
  g <- rbind(one(9L, c("normal", "nonnormal", "ordinal")),   # idx 1..12 as in common.R
             one(9L, c("skewed", "skewdep")),                # idx 13..20
             one(30L, c("normal", "nonnormal", "ordinal")),  # idx 21..32
             one(30L, c("skewed", "skewdep")))               # idx 33..40
  g$idx <- seq_len(nrow(g))
  g$id  <- sprintf("p%02d_%s_%s_N%d", g$p, g$type, ifelse(g$misspec, "misspec", "null"), g$N)
  g$R   <- ifelse(g$type == "ordinal", EXT_R_ORD, EXT_R_CONT)
  rownames(g) <- NULL
  g
}

# Blocks of cells for the full run (one block per agent / R process), balanced
# on the smoke-run timings for 3 + 3 + 4 workers (about 290, 250 and 340 CPU
# minutes when ten workers run side by side); see extended_run.R.
ext_blocks <- function() {
  g <- ext_cells()
  easy <- g$p == 30L & g$type %in% c("normal", "nonnormal")
  n200 <- g$N == 200L & !g$misspec
  list(
    A = c(g$id[g$p == 9L], g$id[g$p == 30L & g$type == "ordinal"], g$id[easy & n200]),
    B = g$id[easy & !n200],
    C = g$id[g$p == 30L & g$type %in% c("skewed", "skewdep")]
  )
}

# ---- population ---------------------------------------------------------------

ext_vn <- function(p) paste0("y", seq_len(p))

# Three factors, p / 3 indicators each, loadings cycling 0.8, 0.7, 0.6.
ext_model <- function(p) {
  vn <- ext_vn(p)
  f  <- rep(1:3, each = p / 3L)
  paste(vapply(1:3, function(k) paste0("f", k, " =~ ", paste(vn[f == k], collapse = " + ")), ""),
        collapse = "\n")
}

# Indicators of the omitted residual covariance: two indicators of different
# factors (1 and 2), both with loading 0.6: y3 ~~ y6 for p = 9 (as in
# common.R) and y3 ~~ y12 for p = 30.
ext_misspec_pair <- function(p) if (p == 9L) c(3L, 6L) else c(3L, 12L)

ext_pop <- function(p, misspec = FALSE) {
  stopifnot(p %% 3L == 0L)
  lam <- rep(c(0.8, 0.7, 0.6), length.out = p)
  f   <- rep(1:3, each = p / 3L)
  L   <- matrix(0, p, 3L)
  L[cbind(seq_len(p), f)] <- lam
  Phi <- matrix(0.4, 3L, 3L)
  diag(Phi) <- 1
  Theta <- diag(1 - lam^2)
  if (misspec) {
    ij <- ext_misspec_pair(p)
    stopifnot(f[ij[1]] != f[ij[2]])
    Theta[ij[1], ij[2]] <- Theta[ij[2], ij[1]] <- EXT_MISSPEC_COV
  }
  Sigma <- L %*% Phi %*% t(L) + Theta
  dimnames(Sigma) <- list(ext_vn(p), ext_vn(p))
  list(Lambda = L, Phi = Phi, Theta = Theta, Sigma = Sigma)
}

# Thresholds: odd items symmetric, even items skewed (as in common.R).
ext_thresholds <- function(p) {
  lapply(seq_len(p), function(j) if (j %% 2L == 1L) c(-1, 0, 1) else c(-0.25, 0.5, 1.25))
}

ext_all_categories <- function(dat) {
  all(vapply(dat, function(x) length(unique(x)) == EXT_N_CAT, logical(1)))
}

# Matrix A with y = A z for the skewed data, z = (factor sources, unique
# sources) independent with unit variance; A A' = Sigma exactly.
ext_skew_coef <- function(pop) {
  cbind(pop$Lambda %*% t(chol(pop$Phi)), t(chol(pop$Theta)))
}

# Population skewness and excess kurtosis of the indicators.
#   skewed : y_j = sum_i a_ji z_i, skewness sum a^3 g1, excess kurtosis
#            sum a^4 g2 (unit variance), with g1 = 2, g2 = 6 for chi-square(2)
#   skewdep: y = sqrt(w / E w) x, w independent of x:
#            skewness E(w^1.5) / E(w)^1.5 * skew(x),
#            excess kurtosis E(w^2) / E(w)^2 * (3 + kurt(x)) - 3
ext_pop_moments <- function(p, type = c("skewed", "skewdep"), misspec = FALSE) {
  type <- match.arg(type)
  pop <- ext_pop(p, misspec)
  A <- ext_skew_coef(pop) / sqrt(diag(pop$Sigma))
  sk <- rowSums(A^3) * 2
  ku <- rowSums(A^4) * 6
  if (type == "skewdep") {
    m1 <- 1 - EXT_MIX_P + EXT_MIX_P * EXT_MIX_W
    m15 <- 1 - EXT_MIX_P + EXT_MIX_P * EXT_MIX_W^1.5
    m2 <- 1 - EXT_MIX_P + EXT_MIX_P * EXT_MIX_W^2
    sk <- m15 / m1^1.5 * sk
    ku <- m2 / m1^2 * (3 + ku) - 3
  }
  data.frame(item = ext_vn(p), skewness = sk, excess_kurtosis = ku)
}

# ---- data generation ----------------------------------------------------------

# The seed depends only on the cell index and the replicate, so every
# reference variant analyses the same dataset. For normal / nonnormal /
# ordinal data the code path is that of common.R::gen_data() with 9 replaced
# by p.
ext_gen_data <- function(cell, rep) {
  set.seed(100000L * cell$idx + rep)
  N <- cell$N
  p <- cell$p
  pop <- ext_pop(p, cell$misspec)
  vn <- ext_vn(p)
  if (cell$type %in% c("skewed", "skewdep")) {
    A <- ext_skew_coef(pop)
    Z <- (matrix(stats::rchisq(N * ncol(A), df = 2), N, ncol(A)) - 2) / 2
    Y <- Z %*% t(A)
    if (cell$type == "skewdep") {
      w <- ifelse(stats::runif(N) < EXT_MIX_P, EXT_MIX_W, 1)
      Y <- Y * sqrt(w / (1 - EXT_MIX_P + EXT_MIX_P * EXT_MIX_W))
    }
    dat <- as.data.frame(Y)
    names(dat) <- vn
    return(dat)
  }
  ch <- chol(pop$Sigma)
  repeat {
    Z <- matrix(stats::rnorm(N * p), N, p) %*% ch
    if (cell$type == "nonnormal") {
      w <- ifelse(stats::runif(N) < 0.1, 9, 1)
      Z <- Z * sqrt(w / 1.8)
    }
    dat <- as.data.frame(Z)
    names(dat) <- vn
    if (cell$type != "ordinal") return(dat)
    tau <- ext_thresholds(p)
    for (j in seq_len(p)) dat[[j]] <- findInterval(dat[[j]], tau[[j]]) + 1L
    if (ext_all_categories(dat)) return(dat)
  }
}

# ---- model fit ----------------------------------------------------------------

# Lean fit (no SEs, no test statistic). Continuous: ML on the complete raw
# data (the raw data are needed for Gamma). Ordinal: lavaan's default for
# ordered data (DWLS point estimates as in WLSMV, delta parameterization).
ext_fit <- function(dat, cell) {
  suppressWarnings(
    if (cell$type == "ordinal") {
      lavaan::cfa(ext_model(cell$p), data = dat, ordered = TRUE,
                  se = "none", test = "none", baseline = FALSE)
    } else {
      lavaan::cfa(ext_model(cell$p), data = dat, estimator = "ML",
                  se = "none", test = "none", baseline = FALSE)
    }
  )
}

# Mardia's relative multivariate kurtosis (Browne, 1984, eq. 4.4, with the
# divide-by-N covariance matrix W of eq. 3.2): mean of the squared squared
# Mahalanobis distances divided by p (p + 2); 1 for a normal distribution.
ext_eta_hat <- function(dat) {
  X <- as.matrix(dat)
  N <- nrow(X)
  p <- ncol(X)
  Xc <- sweep(X, 2L, colMeans(X))
  W <- crossprod(Xc) / N
  d2 <- rowSums((Xc %*% solve(W)) * Xc)
  mean(d2^2) / (p * (p + 2))
}

# Observed Bentler residual correlations and the covariance matrices of the
# residual correlations of all pairs (rows / columns in the order of `pairs`),
# from exported lavaan functions only. Single group, no equality constraints.
#   which: "data", "model" or both
# Returns list(r, V = list(data =, model =), pairs, N, qsigma), where qsigma
# is max |Q sigma_hat| relative to max |sigma_hat| (zero for a scale-invariant
# model; justifies the elliptical variant).
ext_resid_acov <- function(fit, which = c("data", "model")) {
  if (lavaan::lavInspect(fit, "ngroups") != 1L) stop("single-group fits only", call. = FALSE)
  opt <- lavaan::lavInspect(fit, "options")
  est <- opt$estimator
  N   <- lavaan::lavInspect(fit, "nobs")
  as_mat <- function(w) if (is.matrix(w)) w else diag(as.numeric(w), nrow = length(w))
  W <- if (est %in% c("DWLS", "ULS", "WLS")) lavaan::lavTech(fit, "wls.v")[[1]] else
    lavaan::lavTech(fit, paste0("h1.information.", opt$information[1]))[[1]]
  W <- as_mat(W)
  if (est %in% c("DWLS", "ULS")) W <- diag(diag(W), nrow = nrow(W))
  D <- lavaan::lavTech(fit, "delta")[[1]]
  WD <- W %*% D
  Q <- diag(nrow(D)) - D %*% solve(crossprod(D, WD), t(WD))

  ss <- lavaan::lavTech(fit, "sampstat")[[1]]$cov
  im <- lavaan::lavTech(fit, "implied")[[1]]$cov
  vn <- lavaan::lavNames(fit, "ov")
  dimnames(ss) <- dimnames(im) <- list(vn, vn)
  rn <- lavaan::lavTech(fit, "delta.rownames")[[1]]
  parts <- strsplit(rn, "~~", fixed = TRUE)
  is_pair <- vapply(parts, function(x) length(x) == 2L && x[1] != x[2], logical(1))
  v1 <- vapply(parts[is_pair], `[`, "", 1L)
  v2 <- vapply(parts[is_pair], `[`, "", 2L)
  row <- which(is_pair)
  if (length(row) != length(vn) * (length(vn) - 1L) / 2L) {
    stop("unexpected number of pair rows in delta.rownames", call. = FALSE)
  }
  sv <- diag(ss)
  scale <- 1 / sqrt(sv[v1] * sv[v2])
  r <- (ss - im)[cbind(v1, v2)] * scale

  # Q sigma_hat (covariance part of the moment vector only; continuous fits)
  qsigma <- NA_real_
  if (!est %in% c("DWLS", "ULS", "WLS") && all(lengths(parts) == 2L)) {
    a <- vapply(parts, `[`, "", 1L)
    b <- vapply(parts, `[`, "", 2L)
    sig <- im[cbind(a, b)]
    qsigma <- max(abs(Q %*% sig)) / max(abs(sig))
  }

  mk <- function(G) {
    O <- Q %*% G %*% t(Q)
    O <- O[row, row, drop = FALSE] * tcrossprod(scale) / N
    (O + t(O)) / 2
  }
  V <- list()
  if ("data" %in% which)  V$data  <- mk(as_mat(lavaan::lavTech(fit, "gamma")[[1]]))
  if ("model" %in% which) V$model <- mk(solve(W))
  list(r = unname(r), V = V, pairs = data.frame(v1 = v1, v2 = v2), N = N, qsigma = qsigma)
}

# ---- reference curves and envelopes -------------------------------------------

# Factor B (pairs x rank) with B B' = V; eigenvalues below 1e-10 of the
# largest are treated as zero (V is singular: its rank is at most the model
# degrees of freedom, and at most N - 1 for the ADF Gamma).
ext_root <- function(V) {
  ev <- eigen(V, symmetric = TRUE)
  keep <- ev$values > max(ev$values) * 1e-10
  list(B = ev$vectors[, keep, drop = FALSE] * rep(sqrt(ev$values[keep]), each = nrow(V)),
       rank = sum(keep), min_ratio = min(ev$values) / max(ev$values))
}

# n x K matrix: the K largest absolute values of every row, decreasing.
ext_top_abs <- function(X, K = EXT_K_TOP) {
  A <- abs(X)
  n <- nrow(A)
  o <- order(row(A), -A)
  matrix(A[o], nrow = n, byrow = TRUE)[, seq_len(K), drop = FALSE]
}

# Curves (K largest absolute values, decreasing) of the rows of Z B', Z a
# matrix of standard normal numbers of which the first ncol(B) columns are
# used. The product is formed `chunk` rows at a time: with 435 pairs the whole
# product does not fit into the CPU cache and is about three times slower when
# ten processes run side by side.
ext_curves <- function(Z, B, K = EXT_K_TOP, chunk = 250L) {
  n <- nrow(Z)
  tB <- t(B)
  cols <- seq_len(ncol(B))
  M <- matrix(0, n, K)
  for (s in seq(1L, n, by = chunk)) {
    i <- s:min(n, s + chunk - 1L)
    M[i, ] <- ext_top_abs(Z[i, cols, drop = FALSE] %*% tB, K)
  }
  M
}

# Curves of ordered absolute values of n draws from N(0, V). Z is an optional
# matrix of standard normal numbers with at least rank(V) columns (common
# random numbers across variants).
ext_ref_curves <- function(V, n = EXT_N_DRAWS, K = EXT_K_TOP, Z = NULL) {
  rt <- ext_root(V)
  if (is.null(Z)) Z <- matrix(stats::rnorm(n * rt$rank), n, rt$rank)
  M <- ext_curves(Z, rt$B, K)
  attr(M, "rank") <- rt$rank
  attr(M, "min_ratio") <- rt$min_ratio
  M
}

# 100 (1 - alpha) % global rank envelope of the rows of M (curves).
#   two-sided: pointwise rank of a value = min(rank from below, rank from
#     above); one-sided "greater": rank from above only (Myllymaki & Mrkvicka,
#     2024, Appendix A.1). The extreme rank (depth) of a curve is the minimum
#     of its pointwise ranks. Ties get the mid-rank as in GET.
#   Envelope index k (Myllymaki et al., 2017, eq. 15): the largest k such that
#     at most alpha * n curves have depth below k. The envelope is the k-th
#     smallest and the k-th largest value at every point (only the latter in
#     the one-sided case).
#   Conservative index k_cons: the largest k such that at most alpha * n curves
#     have depth below OR EQUAL to k. In eq. 15 the observed curve is one of
#     the s + 1 curves; here the envelope is built from the simulated curves
#     only, and a new curve is strictly outside the k-th envelope exactly when
#     its extreme rank among the n + 1 curves is at most k (not below k). So
#     the index of eq. 15 applied to the simulations alone is liberal by one
#     rank and k_cons is its conservative counterpart.
# Returns both sets of limits, the indices, `attained` = share of simulated
# curves with depth below k (at most alpha; also the share with depth <= k_cons)
# and `attained_next` = share with depth <= k, which approximates the chance
# that a NEW curve from the same distribution leaves the envelope of index k.
global_envelope <- function(M, alpha = EXT_ALPHA, type = c("two.sided", "greater")) {
  type <- match.arg(type)
  n <- nrow(M)
  r_lo <- apply(M, 2L, rank, ties.method = "average")
  r_hi <- n + 1 - r_lo
  pw <- if (type == "two.sided") pmin(r_lo, r_hi) else r_hi
  depth <- pw[, 1L]
  for (j in seq_len(ncol(M))[-1L]) depth <- pmin(depth, pw[, j])
  kmax <- if (type == "two.sided") (n + 1L) %/% 2L else n
  n_le <- cumsum(tabulate(ceiling(depth), nbins = kmax))   # n_le[k] = #{depth <= k}
  n_lt <- c(0L, n_le[-kmax])                               # n_lt[k] = #{depth <  k}
  k  <- max(which(n_lt <= alpha * n))
  kc <- max(0L, which(n_le <= alpha * n))
  srt <- apply(M, 2L, sort)
  lim <- function(kk) {
    if (kk < 1L) return(list(lower = rep(-Inf, ncol(M)), upper = rep(Inf, ncol(M))))
    list(lower = if (type == "two.sided") srt[kk, ] else rep(-Inf, ncol(M)),
         upper = srt[n + 1L - kk, ])
  }
  l <- lim(k)
  lc <- lim(kc)
  list(k = k, attained = n_lt[k] / n, lower = l$lower, upper = l$upper,
       attained_next = n_le[k] / n, k_cons = kc,
       lower_cons = lc$lower, upper_cons = lc$upper, depth = depth)
}

# Rank envelope test of Myllymaki et al. (2017, Section 4.2, eq. 10) with the
# observed curve o as one of the n + 1 curves: p-interval (p_minus, p_plus].
# Rejecting when p_plus <= alpha is the conservative test (eq. 12), equivalent
# to the observed curve being strictly outside the envelope of all n + 1
# curves (Theorem 1).
rank_envelope_test <- function(o, M, type = c("two.sided", "greater")) {
  type <- match.arg(type)
  n <- nrow(M)
  O <- matrix(o, n, ncol(M), byrow = TRUE)
  r_lo <- apply(M, 2L, rank, ties.method = "average")
  s_hi <- n + 1 - r_lo + (O > M)        # rank from above among the n + 1 curves
  s_lo <- r_lo + (O < M)                # rank from below among the n + 1 curves
  o_hi <- 1 + colSums(M > O)
  o_lo <- 1 + colSums(M < O)
  if (type == "two.sided") {
    pw <- pmin(s_lo, s_hi)
    d_o <- min(pmin(o_lo, o_hi))
  } else {
    pw <- s_hi
    d_o <- min(o_hi)
  }
  depth <- pw[, 1L]
  for (j in seq_len(ncol(M))[-1L]) depth <- pmin(depth, pw[, j])
  c(p_minus = sum(depth < d_o) / (n + 1), p_plus = (1 + sum(depth <= d_o)) / (n + 1))
}

EXT_VAL_NAMES <- c("rej_two", "rej_one", "rej_two_cons", "rej_one_cons",
                   "p_two_minus", "p_two_plus", "p_one_minus", "p_one_plus", "p_max",
                   "k_two", "k_one", "att_two", "att_one", "attnext_two", "attnext_one",
                   "rank_v", "min_eig_ratio",
                   paste0("med_", seq_len(EXT_K_TOP)),
                   paste0("pwlo_", seq_len(EXT_K_TOP)), paste0("pwhi_", seq_len(EXT_K_TOP)),
                   paste0("e2lo_", seq_len(EXT_K_TOP)), paste0("e2hi_", seq_len(EXT_K_TOP)),
                   paste0("e1hi_", seq_len(EXT_K_TOP)))

# Compare an observed curve o (K largest |r|, decreasing) with the reference
# curves M. `scale` multiplies the reference (elliptical variant: sqrt(eta)).
#   rej_two / rej_one  observed curve strictly outside the two-sided /
#                      one-sided 95 % global rank envelope of the simulated
#                      curves (index of eq. 15) at some rank
#   rej_*_cons         the same with the conservative index
#   p_*_minus / plus   p-interval of the rank envelope test with the observed
#                      curve among the n + 1 curves
#   p_max              Monte Carlo p-value of the largest |r|
#   pwlo / pwhi        pointwise 2.5 % and 97.5 % quantiles (type 7)
#   e2lo / e2hi / e1hi limits of the two-sided and of the one-sided envelope
#                      (index of eq. 15)
ext_evaluate <- function(o, M, scale = 1) {
  out <- stats::setNames(rep(NA_real_, length(EXT_VAL_NAMES)), EXT_VAL_NAMES)
  K <- ncol(M)
  e2 <- global_envelope(M, type = "two.sided")
  e1 <- global_envelope(M, type = "greater")
  os <- o / scale
  out[["rej_two"]] <- as.numeric(any(os > e2$upper | os < e2$lower))
  out[["rej_one"]] <- as.numeric(any(os > e1$upper))
  out[["rej_two_cons"]] <- as.numeric(any(os > e2$upper_cons | os < e2$lower_cons))
  out[["rej_one_cons"]] <- as.numeric(any(os > e1$upper_cons))
  out[c("p_two_minus", "p_two_plus")] <- rank_envelope_test(os, M, "two.sided")
  out[c("p_one_minus", "p_one_plus")] <- rank_envelope_test(os, M, "greater")
  out[["p_max"]]   <- (1 + sum(M[, 1L] >= os[1L])) / (nrow(M) + 1)
  out[["k_two"]] <- e2$k
  out[["k_one"]] <- e1$k
  out[["att_two"]] <- e2$attained
  out[["att_one"]] <- e1$attained
  out[["attnext_two"]] <- e2$attained_next
  out[["attnext_one"]] <- e1$attained_next
  out[["rank_v"]] <- attr(M, "rank")
  out[["min_eig_ratio"]] <- attr(M, "min_ratio")
  q <- apply(M, 2L, stats::quantile, probs = c(0.025, 0.5, 0.975), names = FALSE)
  k <- seq_len(K)
  out[paste0("med_", k)]  <- q[2L, ] * scale
  out[paste0("pwlo_", k)] <- q[1L, ] * scale
  out[paste0("pwhi_", k)] <- q[3L, ] * scale
  out[paste0("e2lo_", k)] <- e2$lower * scale
  out[paste0("e2hi_", k)] <- e2$upper * scale
  out[paste0("e1hi_", k)] <- e1$upper * scale
  out
}

# ---- one replicate ------------------------------------------------------------

ext_variants <- function(type) if (type == "ordinal") "data" else c("data", "model", "elliptical")

# status: 1 = ok, 0 = fit did not converge, 2 = error (message kept).
# Returns obs (K largest |r|), eta_hat, qsigma and one named vector per variant.
ext_one_rep <- function(cell, rep, n_draws = EXT_N_DRAWS) {
  out <- list(status = 2L, obs = NULL, eta = NA_real_, qsigma = NA_real_,
              val = list(), err = NA_character_, sec = NA_real_)
  t0 <- proc.time()[["elapsed"]]
  res <- tryCatch({
    dat <- ext_gen_data(cell, rep)
    fit <- ext_fit(dat, cell)
    if (!isTRUE(lavaan::lavInspect(fit, "converged"))) {
      out$status <- 0L
    } else {
      ordinal <- cell$type == "ordinal"
      a <- ext_resid_acov(fit, if (ordinal) "data" else c("data", "model"))
      o <- sort(abs(a$r), decreasing = TRUE)[seq_len(EXT_K_TOP)]
      # reference draws: their own seed; the same standard normal numbers are
      # used for all variants of a replicate
      set.seed(50000000L + 100000L * cell$idx + rep)
      Z <- matrix(stats::rnorm(n_draws * length(a$r)), n_draws, length(a$r))
      val <- list(data = ext_evaluate(o, ext_ref_curves(a$V$data, n_draws, Z = Z)))
      if (!ordinal) {
        Mm <- ext_ref_curves(a$V$model, n_draws, Z = Z)
        out$eta <- ext_eta_hat(dat)
        val$model <- ext_evaluate(o, Mm)
        val$elliptical <- ext_evaluate(o, Mm, scale = sqrt(out$eta))
      }
      out$obs <- o
      out$qsigma <- a$qsigma
      out$val <- val
      out$status <- 1L
    }
    out
  }, error = function(e) {
    out$status <- 2L
    out$val <- list()
    out$err <- conditionMessage(e)
    out
  })
  res$sec <- proc.time()[["elapsed"]] - t0
  res
}
