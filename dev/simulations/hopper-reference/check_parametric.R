# Checks of method_parametric.R. From the repository root:
#   Rscript dev/simulations/hopper-reference/check_parametric.R
STUDY_DIR <- normalizePath(file.path("dev", "simulations", "hopper-reference"))
source(file.path(STUDY_DIR, "common.R"))
source(file.path(STUDY_DIR, "method_parametric.R"))

g <- cells()
cell_of <- function(id) g[g$id == id, , drop = FALSE]
fmt <- function(x) paste(formatC(x, digits = 4, format = "f"), collapse = " ")
ok_all <- TRUE
report <- function(label, pass) {
  cat(sprintf("[%s] %s\n", if (pass) "PASS" else "FAIL", label))
  if (!pass) ok_all <<- FALSE
}

# ---- (a) Wishart draws versus raw normal data --------------------------------
cat("\n(a) Wishart versus raw normal rows (normal_null_N200, rep 1)\n")
cell <- cell_of("normal_null_N200")
obs <- fit_observed(gen_data(cell, 1L), cell)
Sg <- parametric_sigma(obs$fit)
report("implied covariance equals lavaan::fitted()$cov",
       isTRUE(all.equal(unclass(Sg), unclass(lavaan::fitted(obs$fit)$cov)[VN, VN],
                        check.attributes = FALSE, tolerance = 1e-10)))
M <- 400L
N <- obs$N
ch <- chol(Sg)
set.seed(1)
W <- stats::rWishart(M, N - 1, Sg)
rw <- t(vapply(seq_len(M), function(b) refit_resid(obs, S = W[, , b] / (N - 1)), numeric(P_PAIRS)))
set.seed(2)
rn <- t(vapply(seq_len(M), function(b) {
  Z <- matrix(stats::rnorm(N * 9), N, 9) %*% ch
  refit_resid(obs, S = stats::cov(Z))
}, numeric(P_PAIRS)))
cat("failed draws: Wishart", sum(!stats::complete.cases(rw)),
    ", raw", sum(!stats::complete.cases(rn)), "\n")
mw <- apply(abs(rw), 1, max)
mn <- apply(abs(rn), 1, max)
pr <- c(0.05, 0.25, 0.5, 0.75, 0.95)
cat("max |r|  Wishart: mean", fmt(mean(mw)), " sd", fmt(stats::sd(mw)), " q", fmt(stats::quantile(mw, pr)), "\n")
cat("max |r|  raw    : mean", fmt(mean(mn)), " sd", fmt(stats::sd(mn)), " q", fmt(stats::quantile(mn, pr)), "\n")
ks1 <- stats::ks.test(mw, mn)
cat("KS test max |r|: D =", fmt(ks1$statistic), " p =", fmt(ks1$p.value), "\n")
# 10th largest |r| as a second rank
k10w <- apply(abs(rw), 1, function(x) sort(x, decreasing = TRUE)[10])
k10n <- apply(abs(rn), 1, function(x) sort(x, decreasing = TRUE)[10])
ks2 <- stats::ks.test(k10w, k10n)
cat("10th largest |r|: mean Wishart", fmt(mean(k10w)), " raw", fmt(mean(k10n)),
    "; KS D =", fmt(ks2$statistic), " p =", fmt(ks2$p.value), "\n")
sdw <- apply(rw, 2, stats::sd)
sdn <- apply(rn, 2, stats::sd)
cat("per-pair SD of signed residuals: mean ratio Wishart/raw =", fmt(mean(sdw / sdn)),
    " range", fmt(range(sdw / sdn)), "\n")
report("KS p > 0.01 for max |r| and 10th largest |r|", ks1$p.value > 0.01 && ks2$p.value > 0.01)
# Wishart scaling: E[W / (N - 1)] = Sigma
report("mean of W / (N - 1) over draws close to Sigma (max abs diff < 0.02)",
       max(abs(apply(W, c(1, 2), mean) / (N - 1) - Sg)) < 0.02)
cat("max abs diff mean(W/(N-1)) - Sigma:", fmt(max(abs(apply(W, c(1, 2), mean) / (N - 1) - Sg))), "\n")

# ---- (b) ordinal generation ----------------------------------------------------
cat("\n(b) Ordinal generation (ordinal_null_N500, rep 1)\n")
cell <- cell_of("ordinal_null_N500")
dat <- gen_data(cell, 1L)
obs_o <- fit_observed(dat, cell)
Sg_o <- parametric_sigma(obs_o$fit)
tau <- parametric_thresholds(obs_o$fit)
cat("implied latent matrix diagonal:", fmt(diag(Sg_o)), "\n")
report("implied latent matrix has unit diagonal (delta)", max(abs(diag(Sg_o) - 1)) < 1e-10)
# thresholds in the right item order: compare with the sample thresholds
# (unconstrained thresholds reproduce them) and with the observed proportions
sth <- obs_o$fit@SampleStats@th[[1]]
sth_names <- obs_o$fit@SampleStats@th.names[[1]]
tau_vec <- unlist(tau)
tau_names <- unlist(lapply(VN, function(v) paste0(v, "|t", 1:3)))
report("threshold names in sample stats follow VN order",
       identical(as.character(sth_names), tau_names))
cat("max |estimated - sample threshold|:", fmt(max(abs(tau_vec - sth))), "\n")
report("estimated thresholds equal sample thresholds (unconstrained)", max(abs(tau_vec - sth)) < 1e-6)
obs_prop <- t(vapply(dat, function(x) tabulate(x, N_CAT) / length(x), numeric(N_CAT)))
imp_prop <- t(vapply(tau, function(t) diff(stats::pnorm(c(-Inf, t, Inf))), numeric(N_CAT)))
cat("max |implied - observed proportion|:", fmt(max(abs(imp_prop - obs_prop))), "\n")
report("implied marginal proportions equal observed ones", max(abs(imp_prop - obs_prop)) < 1e-6)
# a large generated dataset reproduces proportions and polychoric correlations
set.seed(3)
Nbig <- 100000L
big <- parametric_ordinal_data(Nbig, chol(Sg_o), tau)
gen_prop <- t(vapply(big, function(x) tabulate(x, N_CAT) / length(x), numeric(N_CAT)))
cat("item 2 proportions: observed", fmt(obs_prop[2, ]), "\n")
cat("                    generated", fmt(gen_prop[2, ]), "\n")
cat("max |generated - observed proportion| (N = 1e5):", fmt(max(abs(gen_prop - obs_prop))), "\n")
report("generated proportions match observed (max diff < 0.006)", max(abs(gen_prop - obs_prop)) < 0.006)
pc <- lavaan::lavCor(big, ordered = VN, output = "cor")[VN, VN]
cat("max |polychoric(generated) - implied latent correlation|:", fmt(max(abs(pc - Sg_o))), "\n")
report("polychoric correlations of generated data match implied (max diff < 0.015)",
       max(abs(pc - Sg_o)) < 0.015)
pc_gen_th <- lavaan::lavCor(big, ordered = VN, output = "th")
cat("max |thresholds of generated data - estimated thresholds|:",
    fmt(max(abs(pc_gen_th - tau_vec))), "\n")
# order sensitivity: if the thresholds were assigned to the wrong items, the
# skewed (even) and symmetric (odd) items would swap; show the even/odd pattern
cat("t1 of y1..y9:", fmt(vapply(tau, `[`, numeric(1), 1)), "\n")

# ---- (c) shape and pair order --------------------------------------------------
cat("\n(c) Shape and pair order\n")
set.seed(4)
ref_c <- reference_fun(obs)
set.seed(5)
ref_o <- reference_fun(obs_o)
cat("continuous: dim", dim(ref_c), " valid rows", sum(stats::complete.cases(ref_c)), "\n")
cat("ordinal   : dim", dim(ref_o), " valid rows", sum(stats::complete.cases(ref_o)), "\n")
report("dimensions B_REF x P_PAIRS",
       identical(dim(ref_c), c(B_REF, P_PAIRS)) && identical(dim(ref_o), c(B_REF, P_PAIRS)))
# reproduce the first continuous draw by hand with a full lavaan fit and
# lavResiduals(), and map it to PAIR_IDX
set.seed(4)
W1 <- stats::rWishart(B_REF, obs$N - 1, Sg)[, , 1] / (obs$N - 1)
dimnames(W1) <- list(VN, VN)
f1 <- lavaan::cfa(MODEL, sample.cov = W1, sample.nobs = obs$N)
R1 <- lavaan::lavResiduals(f1, type = "cor.bentler", summary = FALSE)$cov[VN, VN]
cat("max |first draw - lavResiduals(cor.bentler)[PAIR_IDX]|:", fmt(max(abs(ref_c[1, ] - R1[PAIR_IDX]))), "\n")
report("continuous draw matches lavResiduals in PAIR_IDX order", max(abs(ref_c[1, ] - R1[PAIR_IDX])) < 1e-5)
set.seed(5)
d1 <- parametric_ordinal_data(obs_o$N, chol(Sg_o), tau)
f1o <- lavaan::cfa(MODEL, data = d1, ordered = TRUE)
R1o <- lavaan::lavResiduals(f1o, type = "cor.bentler", summary = FALSE)$cov[VN, VN]
cat("max |first ordinal draw - lavResiduals(cor.bentler)[PAIR_IDX]|:",
    fmt(max(abs(ref_o[1, ] - R1o[PAIR_IDX]))), "\n")
report("ordinal draw matches lavResiduals in PAIR_IDX order", max(abs(ref_o[1, ] - R1o[PAIR_IDX])) < 1e-5)
cat("pair 1 =", paste(VN[PAIR_IDX[1, ]], collapse = "-"), "; pair 36 =",
    paste(VN[PAIR_IDX[36, ]], collapse = "-"), "\n")
# non-positive-definite implied matrix -> all-NA reference
bad <- obs
bad$fit@implied$cov[[1]][1, 2] <- bad$fit@implied$cov[[1]][2, 1] <- 5
ref_bad <- reference_fun(bad)
report("non-PD implied matrix gives an all-NA B_REF x P_PAIRS matrix",
       identical(dim(ref_bad), c(B_REF, P_PAIRS)) && all(is.na(ref_bad)))
# summary of the reference against the observed residuals
ev <- evaluate_reference(obs$r, ref_c)
cat("evaluate_reference (continuous): n_ok", ev[["n_ok"]], " p_max", fmt(ev[["p_max"]]),
    " p_sim_up", fmt(ev[["p_sim_up"]]), " p_sim_two", fmt(ev[["p_sim_two"]]), "\n")
ev <- evaluate_reference(obs_o$r, ref_o)
cat("evaluate_reference (ordinal)   : n_ok", ev[["n_ok"]], " p_max", fmt(ev[["p_max"]]),
    " p_sim_up", fmt(ev[["p_sim_up"]]), " p_sim_two", fmt(ev[["p_sim_two"]]), "\n")

cat("\n", if (ok_all) "ALL CHECKS PASSED" else "SOME CHECKS FAILED", "\n")
