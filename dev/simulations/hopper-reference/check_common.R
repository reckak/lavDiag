# Checks of the common infrastructure. Run from the repository root:
#   Rscript dev/simulations/hopper-reference/check_common.R
STUDY_DIR <- normalizePath(file.path("dev", "simulations", "hopper-reference"))
source(file.path(STUDY_DIR, "common.R"))
g <- cells()
print(g)
cell_of <- function(id) g[g$id == id, , drop = FALSE]

cat("\n== 1. resid_vec() equals lavaan::lavResiduals(type = 'cor.bentler') ==\n")
for (id in c("normal_null_N500", "nonnormal_null_N500", "ordinal_null_N500")) {
  cell <- cell_of(id)
  obs <- fit_observed(gen_data(cell, 1L), cell)
  full <- if (cell$type == "ordinal") {
    lavaan::cfa(MODEL, data = obs$data, ordered = TRUE)
  } else {
    lavaan::cfa(MODEL, data = obs$data)
  }
  lr <- unclass(lavaan::lavResiduals(full, type = "cor.bentler")$cov)[PAIR_IDX]
  cat(sprintf("%-22s converged %s, max |diff| = %.2e\n", id, obs$converged, max(abs(lr - obs$r))))
}

cat("\n== 2. refit_resid() equals an independent fit of the new data ==\n")
for (id in c("normal_null_N500", "ordinal_null_N500")) {
  cell <- cell_of(id)
  obs  <- fit_observed(gen_data(cell, 1L), cell)
  new  <- fit_observed(gen_data(cell, 2L), cell)
  rr <- if (cell$type == "ordinal") refit_resid(obs, data = new$data) else refit_resid(obs, S = new$S)
  cat(sprintf("%-22s max |diff| = %.2e\n", id, max(abs(rr - new$r))))
}
cell <- cell_of("ordinal_null_N500")
obs <- fit_observed(gen_data(cell, 1L), cell)
bad <- obs$data
bad$y1[bad$y1 == 4L] <- 3L
cat("ordinal draw with a missing category -> all NA:", all(is.na(refit_resid(obs, data = bad))), "\n")

cat("\n== 3. data generation ==\n")
big <- cell_of("nonnormal_null_N1000"); big$N <- 200000L
Y <- as.matrix(gen_data(big, 1L))
cat("nonnormal: max |cov - Sigma| =", round(max(abs(stats::cov(Y) - pop_sigma())), 4),
    "; excess kurtosis y1 =", round(mean(scale(Y[, 1])^4) - 3, 2), "(theory 5.33)\n")
big <- cell_of("ordinal_null_N1000"); big$N <- 200000L
Yo <- gen_data(big, 1L)
cat("ordinal category proportions, y1 (symmetric) and y2 (skewed):\n")
print(round(rbind(y1 = prop.table(table(Yo$y1)), y2 = prop.table(table(Yo$y2))), 3))
d1 <- gen_data(cell_of("normal_null_N200"), 7L); d2 <- gen_data(cell_of("normal_null_N200"), 7L)
cat("gen_data reproducible:", identical(d1, d2), "\n")

cat("\n== 4. population residuals of the misspecified model ==\n")
Sm <- pop_sigma(TRUE)
fp <- lavaan::cfa(MODEL, sample.cov = Sm, sample.nobs = 1e6, se = "none", test = "none", baseline = FALSE)
rp <- resid_vec(fp)
ord <- order(-abs(rp))[1:5]
print(data.frame(pair = paste0(VN[PAIR_IDX[ord, 1]], "-", VN[PAIR_IDX[ord, 2]]), resid = round(rp[ord], 4)))

cat("\n== 5. evaluate_reference() under exact exchangeability ==\n")
set.seed(1)
ev <- t(replicate(4000, {
  M <- matrix(stats::rnorm((B_REF + 1) * P_PAIRS, sd = 0.04), B_REF + 1)
  evaluate_reference(M[1, ], M[-1, , drop = FALSE])
}))
obs_m <- ev[, paste0("obs_", 1:P_PAIRS)]
cat(sprintf("reject at 5 %%: p_max %.3f, p_sim_up %.3f, p_sim_two %.3f (nominal 0.050, MC SE 0.003)\n",
            mean(ev[, "p_max"] <= 0.05), mean(ev[, "p_sim_up"] <= 0.05), mean(ev[, "p_sim_two"] <= 0.05)))
cat(sprintf("pointwise: above q975 %.4f, below q025 %.4f (nominal 0.025 each)\n",
            mean(obs_m > ev[, paste0("q975_", 1:P_PAIRS)]), mean(obs_m < ev[, paste0("q025_", 1:P_PAIRS)])))

cat("\n== 6. timing of one replicate (oracle method, sequential) ==\n")
source(file.path(STUDY_DIR, "method_oracle.R"))
for (id in c("normal_null_N500", "ordinal_null_N500")) {
  tt <- system.time(x <- run_one_rep(cell_of(id), 1L, "reference_fun"))[["elapsed"]]
  cat(sprintf("%-22s status %d, valid draws %g, p_max %.3f, %.1f s\n", id, x$status,
              x$val[["n_ok"]], x$val[["p_max"]], tt))
}
