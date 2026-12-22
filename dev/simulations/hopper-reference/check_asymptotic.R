# Numerical checks of method_asymptotic.R. From the repository root:
#   Rscript dev/simulations/hopper-reference/check_asymptotic.R
#
# (a) SDs implied by Omega reproduce lavaan::lavResiduals(type = "cor.bentler",
#     se = TRUE) standard errors (robust vs MLM / ordinal default; normal theory
#     vs plain ML with h1_acov = "structured"; the default "unstructured" is
#     reported for comparison), and the whole matrix matches the unexported
#     lavaan:::lav_residuals_acov.
# (b) The empirical covariance of 20000 draws matches Omega_pairs / N.
# (c) rank(Omega) = model df.
# (d) Shape and pair order of the returned matrices.

STUDY_DIR <- normalizePath(file.path("dev", "simulations", "hopper-reference"))
source(file.path(STUDY_DIR, "common.R"))
source(file.path(STUDY_DIR, "method_asymptotic.R"))

g <- cells()
pick <- function(type, N = 500L) g[g$type == type & !g$misspec & g$N == N, , drop = FALSE]
mk_obs <- function(type, rep = 1L) {
  cell <- pick(type)
  fit_observed(gen_data(cell, rep), cell)
}
discrep <- function(a, b) {
  c(max_abs = max(abs(a - b)), max_rel = max(abs(a - b) / abs(b)))
}
fmt <- function(x) paste(names(x), formatC(x, format = "e", digits = 2), collapse = ", ")

# lavaan SE of the PAIR_IDX residuals from lavResiduals()
lav_se <- function(fit, ...) {
  lr <- lavaan::lavResiduals(fit, type = "cor.bentler", se = TRUE, ...)
  lr$cov.se[PAIR_IDX]
}
# lavaan's full residual ACOV (unexported, reference only) in the pair positions
lav_acov_pairs <- function(fit, pos, ...) {
  a <- lavaan:::lav_residuals_acov(fit, type = "cor.bentler", ...)[[1]]
  a[pos, pos]
}

set.seed(20261221)
obs_list <- list(normal = mk_obs("normal"), nonnormal = mk_obs("nonnormal"),
                 ordinal = mk_obs("ordinal"))
all_ok <- TRUE
chk <- function(ok, label) {
  cat(if (ok) "  PASS " else "  FAIL ", label, "\n", sep = "")
  if (!ok) all_ok <<- FALSE
}

cat("\n(a) agreement with lavaan standard errors (N = 500, replicate 1)\n")
for (tp in names(obs_list)) {
  obs <- obs_list[[tp]]
  versions <- if (tp == "ordinal") "robust" else c("robust", "nt")
  for (v in versions) {
    a <- .asy_omega(obs, v)
    sd_mine <- sqrt(diag(a$V))
    if (v == "robust") {
      se_lav <- lav_se(a$fit)
      V_lav  <- lav_acov_pairs(a$fit, a$pos)
      lab <- sprintf("%s / robust vs lavResiduals(%s)", tp,
                     if (tp == "ordinal") "ordinal default (WLSMV)" else "MLM")
    } else {
      se_lav <- lav_se(a$fit, h1_acov = "structured")
      V_lav  <- lav_acov_pairs(a$fit, a$pos, h1_acov = "structured")
      lab <- sprintf("%s / normal theory vs lavResiduals(ML, h1_acov = 'structured')", tp)
    }
    d_se <- discrep(sd_mine, se_lav)
    d_V  <- c(max_abs = max(abs(a$V - V_lav)))
    cat(sprintf("  %s\n     SE: %s\n     full pair ACOV vs lav_residuals_acov: %s\n",
                lab, fmt(d_se), fmt(d_V)))
    chk(d_se[["max_rel"]] < 1e-6 && d_V[["max_abs"]] < 1e-10, paste(tp, v, "matches lavaan"))
    if (v == "nt") {
      se_un <- lav_se(a$fit)   # lavaan default h1_acov = "unstructured"
      cat(sprintf("     (for comparison, ML default h1_acov = 'unstructured', Gamma_NT at S: %s)\n",
                  fmt(discrep(sd_mine, se_un))))
    }
  }
}

cat("\n(b) empirical covariance of 20000 draws vs Omega_pairs / N\n")
for (tp in names(obs_list)) {
  versions <- if (tp == "ordinal") "robust" else c("robust", "nt")
  for (v in versions) {
    a <- .asy_omega(obs_list[[tp]], v)
    X <- .asy_draw(a$V, 20000L)
    C <- stats::cov(X)
    off <- row(C) != col(C)
    rel_diag <- max(abs(diag(C) / diag(a$V) - 1))
    # off-diagonal: compare correlations (Monte Carlo SE about 1/sqrt(20000) = 0.007)
    Rm <- stats::cov2cor(C); Rt <- stats::cov2cor(a$V)
    d_cor <- max(abs(Rm[off] - Rt[off]))
    cat(sprintf("  %-9s %-6s max rel. diff. of variances = %.4f; max abs. diff. of correlations = %.4f; corr(target, empirical corr.) = %.5f\n",
                tp, v, rel_diag, d_cor, stats::cor(Rm[off], Rt[off])))
    chk(rel_diag < 0.05 && d_cor < 0.04, paste(tp, v, "draw covariance"))
  }
}

cat("\n(c) rank of Omega vs model df\n")
for (tp in names(obs_list)) {
  versions <- if (tp == "ordinal") "robust" else c("robust", "nt")
  for (v in versions) {
    a <- .asy_omega(obs_list[[tp]], v)
    ev  <- eigen(a$Omega, symmetric = TRUE, only.values = TRUE)$values
    evp <- eigen(a$V, symmetric = TRUE, only.values = TRUE)$values
    rk  <- sum(ev  > max(ev)  * 1e-10)
    rkp <- sum(evp > max(evp) * 1e-10)
    cat(sprintf("  %-9s %-6s dim(Omega) = %d, rank(Omega) = %d, df = %d; 36 x 36 pair block: rank %d; ratio of eigenvalue %d to %d = %.1e; min eigenvalue / max = %.1e\n",
                tp, v, nrow(a$Omega), rk, as.integer(a$df), rkp, rk + 1L, rk,
                ev[rk + 1L] / ev[rk], min(ev) / max(ev)))
    chk(rk == a$df, paste(tp, v, "rank = df"))
  }
}

cat("\n(d) shape and pair order\n")
pos_c <- .asy_pair_pos(TRUE)
pos_o <- .asy_pair_pos(FALSE, 27L)
# expected: lavaan vech (lower triangle, column-wise) of a matrix with entries 10 * i + j
M <- outer(1:9, 1:9, function(i, j) 10 * pmax(i, j) + pmin(i, j))
vech  <- M[lower.tri(M, diag = TRUE)]
vechs <- M[lower.tri(M)]
chk(identical(vech[pos_c], M[PAIR_IDX]), "continuous positions map vech to PAIR_IDX")
chk(identical(c(rep(NA, 27), vechs)[pos_o], M[PAIR_IDX]), "ordinal positions map (th, vechs) to PAIR_IDX")
# lavaan's own labels of the moment vector
for (tp in c("normal", "ordinal")) {
  a <- .asy_omega(obs_list[[tp]], "robust")
  lab <- rownames(a$Delta)
  expect <- paste0(VN[PAIR_IDX[, 1]], "~~", VN[PAIR_IDX[, 2]])
  cat(sprintf("  %s Delta row labels at the pair positions: %s ...\n", tp,
              paste(head(lab[a$pos], 4), collapse = " ")))
  if (!is.null(lab)) chk(identical(lab[a$pos], expect), paste(tp, "Delta row labels match PAIR_IDX"))
  # SE pattern: lavResiduals' cov.se matrix (rows/cols = VN) extracted by PAIR_IDX
  # equals the diagonal of V, which ties positions to variable pairs directly.
}
for (tp in names(obs_list)) {
  r1 <- reference_fun(obs_list[[tp]])
  chk(is.matrix(r1) && nrow(r1) == B_REF && ncol(r1) == P_PAIRS && all(is.finite(r1)),
      sprintf("%s reference_fun: %d x %d, finite", tp, nrow(r1), ncol(r1)))
  if (tp != "ordinal") {
    r2 <- reference_fun_nt(obs_list[[tp]])
    chk(is.matrix(r2) && nrow(r2) == B_REF && ncol(r2) == P_PAIRS && all(is.finite(r2)),
        sprintf("%s reference_fun_nt: %d x %d, finite", tp, nrow(r2), ncol(r2)))
  }
}
chk(inherits(try(reference_fun_nt(obs_list$ordinal), silent = TRUE), "try-error"),
    "reference_fun_nt refuses ordinal data")
# Point estimates of the extra fits equal those of the lean fit
for (tp in names(obs_list)) {
  a <- .asy_omega(obs_list[[tp]], "robust")
  d <- max(abs(lavaan::coef(a$fit) - lavaan::coef(obs_list[[tp]]$fit)))
  cat(sprintf("  %s: max |coef(full fit) - coef(lean fit)| = %.2e\n", tp, d))
  chk(d < 1e-5, paste(tp, "same point estimates"))
}

cat(if (all_ok) "\nALL CHECKS PASSED\n" else "\nSOME CHECKS FAILED\n")
