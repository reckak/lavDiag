# Independent verification of the stored results of the extended study
# (extended_run.R): recompute one or two randomly chosen replicates per cell and
# compare them with the stored rows, compare cells 1..12 with the first study,
# and explain the rows where the pointwise 97.5 % limit exceeds the one-sided
# envelope. Run from the repository root; single process, about two minutes.
STUDY_DIR <- normalizePath(file.path("dev", "simulations", "hopper-reference"))
source(file.path(STUDY_DIR, "extended_common.R"))
g <- ext_cells()
set.seed(20261221)
worst <- 0
tab <- do.call(rbind, lapply(seq_len(nrow(g)), function(i) {
  f <- file.path(EXT_OUT, paste0(g$id[i], ".rds"))
  if (!file.exists(f)) return(data.frame(cell = g$id[i], file = FALSE, R = NA, reps = NA, max_diff = NA, status_same = NA))
  x <- readRDS(f)
  reps <- sort(sample.int(x$R, if (g$p[i] == 30L) 1L else 2L))
  d <- 0; st <- TRUE
  for (r in reps) {
    y <- ext_one_rep(g[i, ], r)
    st <- st && y$status == x$status[r]
    if (y$status == 1L) {
      d <- max(d, max(abs(y$obs - x$obs[r, ])))
      for (v in names(y$val)) d <- max(d, max(abs(y$val[[v]] - x$val[[v]][r, ])))
      if (!is.na(y$eta)) d <- max(d, abs(y$eta - x$eta[r]))
    }
  }
  data.frame(cell = g$id[i], file = TRUE, R = x$R, reps = paste(reps, collapse = ","), max_diff = d, status_same = st)
}))
print(tab, row.names = FALSE)
cat("all files present:", all(tab$file), "; all R as designed:", all(tab$R == g$R), "; max |recomputed - stored|:", max(tab$max_diff), "; status identical:", all(tab$status_same), "\n")

# first study: same observed largest |r| in the first replicates of cells 1..12
first_dir <- file.path(STUDY_DIR, "results", "asymptotic")
old <- new.env(); sys.source(file.path(STUDY_DIR, "common.R"), envir = old)
oc <- old$cells(); oc <- oc[order(oc$idx), ]
cmp <- do.call(rbind, lapply(1:12, function(i) {
  st <- readRDS(file.path(first_dir, paste0(oc$id[i], ".rds")))
  x <- readRDS(file.path(EXT_OUT, paste0(g$id[i], ".rds")))
  n <- min(st$R, x$R)
  a <- st$res[seq_len(n), paste0("obs_", 1:15)]; b <- x$obs[seq_len(n), ]
  data.frame(cell = g$id[i], n_compared = n, max_abs_diff_obs = max(abs(a - b), na.rm = TRUE),
             first_rej_max = mean(st$res[, "p_max"] <= 0.05, na.rm = TRUE),
             ext_rej_rank1_same_reps = mean(x$val$data[seq_len(n), "p_max"] <= 0.05),
             first_rej_sim_two = mean(st$res[, "p_sim_two"] <= 0.05, na.rm = TRUE),
             ext_rej_two_same_reps = mean(x$val$data[seq_len(n), "rej_two"]))
}))
num <- vapply(cmp, is.numeric, NA); cmp[num] <- lapply(cmp[num], signif, 3)
print(cmp, row.names = FALSE)

# Rows where the pointwise 97.5 % limit lies above the one-sided 95 % envelope:
# legitimate exactly when the envelope index k_one exceeds 0.025 * n_draws.
fs <- list.files(EXT_OUT, pattern = "\\.rds$", full.names = TRUE)
out <- do.call(rbind, lapply(fs, function(f) {
  x <- readRDS(f); k <- seq_len(x$k_top)
  do.call(rbind, lapply(names(x$val), function(v) {
    r <- x$val[[v]]
    pw <- r[, paste0("pwhi_", k)]; e1 <- r[, paste0("e1hi_", k)]; e2 <- r[, paste0("e2hi_", k)]
    viol1 <- rowSums(pw > e1 + 1e-12) > 0
    viol2 <- rowSums(pw > e2 + 1e-12) > 0
    big <- r[, "k_one"] > 0.025 * x$n_draws
    data.frame(cell = x$cell$id, variant = v, pw_gt_e1 = sum(viol1), k_one_gt_125 = sum(big),
               same_rows = all(viol1 <= big), viol_without_bigk = sum(viol1 & !big),
               pw_gt_e2 = sum(viol2), max_k_one = max(r[, "k_one"]), max_k_two = max(r[, "k_two"]),
               max_excess = if (any(viol1)) max((pw - e1)[viol1, ]) else 0,
               # one-sided envelope never below the pointwise 95 % quantile? (not stored; check med <= e1)
               med_gt_e1 = sum(rowSums(r[, paste0("med_", k)] > e1) > 0))
  }))
}))
print(out[out$pw_gt_e1 > 0 | out$k_one_gt_125 > 0 | out$pw_gt_e2 > 0 | out$med_gt_e1 > 0, ], row.names = FALSE)
cat("cells read:", length(fs), "; total rows with pw > e1:", sum(out$pw_gt_e1), "; of these without k_one > 125:", sum(out$viol_without_bigk),
    "; rows with pw > two-sided envelope:", sum(out$pw_gt_e2), "; rows with median > e1:", sum(out$med_gt_e1), "\n")
