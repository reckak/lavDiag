# Summarise the simulation results. From the repository root:
#   Rscript dev/simulations/hopper-reference/summarise.R [results_dir]
# Reads <results_dir>/<method>/<cell>.rds (default: results) and writes
# summary.csv and band.csv next to them.
args <- commandArgs(trailingOnly = TRUE)
STUDY_DIR <- normalizePath(file.path("dev", "simulations", "hopper-reference"))
source(file.path(STUDY_DIR, "common.R"))
res_dir <- file.path(STUDY_DIR, if (length(args)) args[[1]] else "results")

files <- list.files(res_dir, pattern = "\\.rds$", recursive = TRUE, full.names = TRUE)
runs <- lapply(files, readRDS)
col <- function(prefix, k) paste0(prefix, "_", k)
top <- seq_len(K_SIM)
all_k <- seq_len(P_PAIRS)
rate <- function(x) mean(x, na.rm = TRUE)

# ---- rejection rates and pointwise exceedance ---------------------------------
summ <- do.call(rbind, lapply(runs, function(x) {
  r <- x$res[x$status == 1L & !is.na(x$res[, "p_max"]), , drop = FALSE]
  o <- r[, col("obs", all_k), drop = FALSE]
  hi <- o > r[, col("q975", all_k), drop = FALSE]
  lo <- o < r[, col("q025", all_k), drop = FALSE]
  data.frame(
    cell = x$cell$id, type = x$cell$type, N = x$cell$N, misspec = x$cell$misspec,
    method = x$method, R = x$R, usable = nrow(r),
    obs_nonconv = sum(x$status == 0L), errors = sum(x$status == 2L),
    mean_draws = mean(r[, "n_ok"]),
    rej_max = rate(r[, "p_max"] <= 0.05),
    rej_sim_up = rate(r[, "p_sim_up"] <= 0.05),
    rej_sim_two = rate(r[, "p_sim_two"] <= 0.05),
    above_rank1 = rate(hi[, 1]), above_top = rate(hi[, top]), above_rest = rate(hi[, -top]),
    below_top = rate(lo[, top]), below_rest = rate(lo[, -top]),
    any_above_top = rate(rowSums(hi[, top, drop = FALSE]) > 0),
    minutes = x$elapsed_min,
    stringsAsFactors = FALSE
  )
}))
summ$mc_se <- sqrt(0.05 * 0.95 / summ$usable)
summ <- summ[order(summ$misspec, summ$type, summ$N, summ$method), ]
rownames(summ) <- NULL

# ---- true null distribution of the ordered |r| (same datasets for all methods) -
# Taken from the observed curves of one method per cell (they are identical
# across methods because the datasets are).
first <- runs[!duplicated(vapply(runs, function(x) x$cell$id, ""))]
truth <- lapply(first, function(x) {
  o <- x$res[x$status == 1L, col("obs", all_k), drop = FALSE]
  list(id = x$cell$id, type = x$cell$type, N = x$cell$N, misspec = x$cell$misspec,
       q50 = apply(o, 2, stats::median), q975 = apply(o, 2, stats::quantile, 0.975),
       crit_max = stats::quantile(o[, 1], 0.95, names = FALSE), max_obs = o[, 1])
})
names(truth) <- vapply(truth, function(t) t$id, "")

# Agreement between methods on the observed data (sanity check of the pairing).
chk <- tapply(seq_along(runs), vapply(runs, function(x) x$cell$id, ""), function(i) {
  ref <- runs[[i[1]]]$res[, col("obs", 1)]
  max(vapply(runs[i], function(x) {
    n <- min(length(ref), nrow(x$res))
    max(abs(x$res[seq_len(n), col("obs", 1)] - ref[seq_len(n)]), na.rm = TRUE)
  }, 0))
})

# ---- band location relative to the truth (null cells) -------------------------
ranks <- c(1L, 5L, 15L)
band <- do.call(rbind, lapply(runs, function(x) {
  if (x$cell$misspec) return(NULL)
  r <- x$res[x$status == 1L & !is.na(x$res[, "p_max"]), , drop = FALSE]
  t <- truth[[x$cell$id]]
  data.frame(
    cell = x$cell$id, type = x$cell$type, N = x$cell$N, method = x$method, rank = ranks,
    true_median = t$q50[ranks], ref_median = colMeans(r[, col("q50", ranks), drop = FALSE]),
    true_q975 = t$q975[ranks], ref_q975 = colMeans(r[, col("q975", ranks), drop = FALSE]),
    stringsAsFactors = FALSE
  )
}))
if (!is.null(band)) {
  band$ratio_median <- band$ref_median / band$true_median
  band$ratio_q975 <- band$ref_q975 / band$true_q975
  band <- band[order(band$type, band$N, band$rank, band$method), ]
  rownames(band) <- NULL
}

# ---- power against the ideal test ---------------------------------------------
# Ideal test: reject when the largest |r| exceeds the true 95 % null quantile of
# the largest |r| for the same data type and N (from the matching null cell).
ideal <- do.call(rbind, lapply(truth[vapply(truth, function(t) t$misspec, NA)], function(t) {
  null_id <- sub("_misspec_", "_null_", t$id)
  if (is.null(truth[[null_id]])) return(NULL)
  data.frame(cell = t$id, ideal_power_max = mean(t$max_obs > truth[[null_id]]$crit_max))
}))

# ---- output -------------------------------------------------------------------
options(width = 200)
fmt <- function(d) {
  num <- vapply(d, is.numeric, NA)
  d[num] <- lapply(d[num], function(v) round(v, 3))
  d
}
cat("\n== Rejection rates at the nominal 5 % level (misspec = FALSE: size, TRUE: power) ==\n")
print(fmt(summ[, c("cell", "method", "usable", "obs_nonconv", "errors", "mean_draws",
                   "rej_max", "rej_sim_up", "rej_sim_two", "mc_se", "minutes")]), row.names = FALSE)
cat("\n== Pointwise 95 % band: share of observed points outside (nominal 0.025 per side) ==\n")
print(fmt(summ[, c("cell", "method", "above_rank1", "above_top", "above_rest", "below_top",
                   "below_rest", "any_above_top")]), row.names = FALSE)
if (!is.null(band)) {
  cat("\n== Reference band versus the true null distribution (null cells; ratio 1 = exact) ==\n")
  print(fmt(band), row.names = FALSE)
}
if (!is.null(ideal)) {
  cat("\n== Power of the ideal max-|r| test (true null critical value) ==\n")
  print(fmt(ideal), row.names = FALSE)
}
cat("\n== Max difference in the observed largest |r| between methods, per cell (must be 0) ==\n")
print(round(chk, 12))

utils::write.csv(summ, file.path(res_dir, "summary.csv"), row.names = FALSE)
if (!is.null(band)) utils::write.csv(band, file.path(res_dir, "band.csv"), row.names = FALSE)
