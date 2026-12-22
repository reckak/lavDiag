# Checks of method_bootstrap.R. From the repository root:
#   Rscript dev/simulations/hopper-reference/check_bootstrap.R
#
# (a) mean of the UNCENTRED bootstrap residuals is close to obs$r (so the
#     centred draws are centred near zero); remaining bias relative to the
#     bootstrap SD
# (b) bootstrap SD of each residual vs lavaan's analytic SE from
#     lavResiduals(type = "cor.bentler", se = TRUE) on a full fit of the same data
# (c) shape and pair order of the returned matrix; centring is r_star - r_obs
# (d) how often an ordinal resample loses a category at N = 200

STUDY_DIR <- normalizePath(file.path("dev", "simulations", "hopper-reference"))
source(file.path(STUDY_DIR, "common.R"))
source(file.path(STUDY_DIR, "method_bootstrap.R"))

B_CHECK <- 400L
g <- cells()
get_cell <- function(id) g[g$id == id, , drop = FALSE]

full_fit <- function(dat, cell, robust = FALSE) {
  suppressWarnings(
    if (cell$type == "ordinal") {
      lavaan::cfa(MODEL, data = dat, ordered = TRUE)
    } else {
      lavaan::cfa(MODEL, data = dat, estimator = if (robust) "MLM" else "ML")
    }
  )
}

analytic_se <- function(fit) {
  lr <- lavaan::lavResiduals(fit, type = "cor.bentler", se = TRUE,
                             zstat = FALSE, summary = FALSE)
  list(r = lr$cov[VN, VN][PAIR_IDX], se = lr$cov.se[VN, VN][PAIR_IDX])
}

check_cell <- function(id, rep = 1L, robust = FALSE) {
  cell <- get_cell(id)
  dat <- gen_data(cell, rep)
  obs <- fit_observed(dat, cell)
  stopifnot(obs$converged)
  set.seed(42L)
  t0 <- Sys.time()
  raw <- bootstrap_resid_raw(obs, B_CHECK)
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  ok <- stats::complete.cases(raw)
  rr <- raw[ok, , drop = FALSE]
  m  <- colMeans(rr)
  s  <- apply(rr, 2L, stats::sd)
  bias_sd <- (m - obs$r) / s
  an <- analytic_se(full_fit(dat, cell, robust))
  ratio <- s / an$se
  cat(sprintf("\n=== %s (rep %d)%s ===\n", id, rep, if (robust) " [analytic SE from MLM]" else ""))
  cat(sprintf("valid draws: %d / %d, %.1f s (%.3f s per draw)\n",
              sum(ok), B_CHECK, secs, secs / B_CHECK))
  cat(sprintf("pair order: max |obs$r - lavResiduals(full fit)| = %.2e\n",
              max(abs(obs$r - an$r))))
  cat("(a) bias of uncentred bootstrap mean relative to bootstrap SD, (mean(r*) - r_obs) / sd(r*):\n")
  cat(sprintf("    mean |.| = %.3f, median |.| = %.3f, max |.| = %.3f, mean signed = %+.3f\n",
              mean(abs(bias_sd)), stats::median(abs(bias_sd)), max(abs(bias_sd)), mean(bias_sd)))
  cat(sprintf("    Monte Carlo SE of each standardized mean at B = %d: %.3f\n",
              sum(ok), 1 / sqrt(sum(ok))))
  cat(sprintf("    max |mean(r*) - r_obs| = %.4f (raw), mean bootstrap SD = %.4f, mean |r_obs| = %.4f\n",
              max(abs(m - obs$r)), mean(s), mean(abs(obs$r))))
  cent <- sweep(rr, 2L, obs$r)
  cat(sprintf("    mean of centred draws over all pairs = %+.5f\n", mean(cent)))
  cat("(b) bootstrap SD / analytic SE (lavResiduals cor.bentler):\n")
  print(round(stats::quantile(ratio, c(0, 0.1, 0.25, 0.5, 0.75, 0.9, 1)), 3))
  invisible(list(obs = obs, raw = raw, ratio = ratio, bias_sd = bias_sd))
}

res_norm <- check_cell("normal_null_N500")
res_nn   <- check_cell("nonnormal_null_N500")
res_nn_r <- check_cell("nonnormal_null_N500", robust = TRUE)
res_ord  <- check_cell("ordinal_null_N500")
res_o200 <- check_cell("ordinal_null_N200")

# ---- (c) shape, pair order, centring -------------------------------------------
cat("\n=== (c) shape, pair order, centring ===\n")
for (id in c("normal_null_N200", "ordinal_null_N200")) {
  cell <- get_cell(id)
  obs <- fit_observed(gen_data(cell, 2L), cell)
  set.seed(7L); ref <- reference_fun(obs)
  set.seed(7L); raw <- bootstrap_resid_raw(obs, B_REF)
  okr <- stats::complete.cases(ref)
  cat(sprintf("%s: dim = %d x %d (expected %d x %d), is.matrix = %s, valid rows = %d\n",
              id, nrow(ref), ncol(ref), B_REF, P_PAIRS, is.matrix(ref), sum(okr)))
  cat(sprintf("    max |ref - (raw - r_obs)| = %.2e; NA rows identical: %s\n",
              max(abs(ref - sweep(raw, 2L, obs$r)), na.rm = TRUE),
              identical(okr, stats::complete.cases(raw))))
  cat(sprintf("    rows are all-NA or all-finite: %s\n",
              all(rowSums(is.na(ref)) %in% c(0L, P_PAIRS))))
  # pair order: column k must be pair (PAIR_IDX[k, 1], PAIR_IDX[k, 2]);
  # check against residuals of an independent refit built as a matrix
  f <- obs$fit
  Rm <- lavaan::lavResiduals(f, type = "cor.bentler", se = FALSE,
                             zstat = FALSE, summary = FALSE)$cov[VN, VN]
  cat(sprintf("    obs$r vs lavResiduals(obs$fit) in PAIR_IDX order: max diff = %.2e; first pairs: %s\n",
              max(abs(obs$r - Rm[PAIR_IDX])),
              paste(sprintf("%s-%s", VN[PAIR_IDX[1:4, 1]], VN[PAIR_IDX[1:4, 2]]), collapse = ", ")))
  ev <- evaluate_reference(obs$r, ref)
  cat(sprintf("    evaluate_reference: n_ok = %d, p_max = %.3f, p_sim_up = %.3f, p_sim_two = %.3f\n",
              ev[["n_ok"]], ev[["p_max"]], ev[["p_sim_up"]], ev[["p_sim_two"]]))
}

# ---- (d) category loss in ordinal resamples at N = 200 -------------------------
cat("\n=== (d) ordinal resamples losing a category, N = 200 ===\n")
cell <- get_cell("ordinal_null_N200")
n_ds <- 50L; n_bs <- 1000L
loss <- numeric(n_ds)
min_count <- numeric(n_ds)
set.seed(11L)
for (r in seq_len(n_ds)) {
  dat <- gen_data(cell, r)
  min_count[r] <- min(vapply(dat, function(x) min(table(x)), numeric(1)))
  X <- as.matrix(dat)
  lost <- 0L
  for (b in seq_len(n_bs)) {
    Xb <- X[sample.int(cell$N, cell$N, replace = TRUE), , drop = FALSE]
    if (!all(apply(Xb, 2L, function(x) length(unique(x)) == N_CAT))) lost <- lost + 1L
  }
  loss[r] <- lost / n_bs
}
cat(sprintf("over %d datasets x %d resamples: mean loss rate = %.4f, median = %.4f, max = %.4f\n",
            n_ds, n_bs, mean(loss), stats::median(loss), max(loss)))
cat(sprintf("smallest category count in the observed data: median = %g, min = %g\n",
            stats::median(min_count), min(min_count)))
cat(sprintf("expected valid draws out of B_REF = %d: %.1f (mean), %.1f (worst dataset)\n",
            B_REF, B_REF * (1 - mean(loss)), B_REF * (1 - max(loss))))
cat(sprintf("ordinal N = 200 check (rep 1): failed draws = %d / %d\n",
            sum(!stats::complete.cases(res_o200$raw)), B_CHECK))
