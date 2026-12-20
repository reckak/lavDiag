# Calibration of .fs_extreme_share (R/factor_scores_helpers.R)
#
# Question: from which share of re-scored cases (cases without a finite ML
# factor score, re-scored with EBM by factor_scores()) do the empirical item
# curves of item_data(scores = "ml") show misfit that is not in the data?
#
# Design: correct one-factor models for ordinal items (the data follow the
# fitted model, so every misfit is spurious). N = 1000 cases, 3 to 12 items,
# 2, 3 or 5 equally likely categories (thresholds at the normal quantiles of
# 1/K, ..., (K-1)/K), standardized loadings 0.5 or 0.8, 20 replications per
# cell, WLSMV (lavaan's default for ordered items). For each data set,
# item_data() runs three times with plan = "sequential" and without grids
# (store_fits = FALSE):
#   ml   - default factor scores (ML, re-scored cases with EBM);
#   true - the true latent values in place of the scores;
#   pv   - plausible values (scores = "pv", n_draws = 2; two draws suffice
#          here because the measures are averaged over items and runs).
# Two measures of misfit, each averaged over the items of a data set:
#   rmse - RMSE between the model-implied and the empirical curve at the
#          cases (metrics$rmse), divided by K - 1 (share of the item's range);
#   out  - share of cases at which the model-implied curve lies outside the
#          95% band of the empirical curve, i.e. visible misfit in item_plot().
# With the true values and with plausible values both measures reflect GAM
# noise only. With ML scores the GAM noise is smaller (the score contains the
# item itself), so rmse_ml - rmse_true understates the spurious misfit; `out`
# compares each method with its own band.
#
# Run from the repository root:
#   Rscript dev/simulations/extreme_share.R
# Each run seeds itself, so the results do not depend on how the runs are
# distributed: SIM_WORKERS=6 Rscript dev/simulations/extreme_share.R runs
# them in 6 separate R processes (about 35 minutes; sequentially about 3
# hours). Writes dev/simulations/extreme_share.csv (one row per data set)
# and prints summaries by share of re-scored cases and by design cell.

load_lavdiag <- function() {
  if (file.exists("DESCRIPTION") && requireNamespace("pkgload", quietly = TRUE)) {
    pkgload::load_all(".", quiet = TRUE)
  } else {
    library(lavDiag)
  }
  invisible(NULL)
}
load_lavdiag()

n_cases   <- 1000L
n_rep     <- 20L
design    <- expand.grid(n_items = c(3L, 4L, 6L, 9L, 12L), n_cat = c(2L, 3L, 5L),
                         loading = c(0.5, 0.8), KEEP.OUT.ATTRS = FALSE)
base_seed <- 20261220L
out_csv   <- file.path("dev", "simulations", "extreme_share.csv")
n_workers <- as.integer(Sys.getenv("SIM_WORKERS", "1"))

one_run <- function(n_items, n_cat, loading, seed, n_cases) {
  set.seed(seed)
  eta   <- stats::rnorm(n_cases)
  thr   <- stats::qnorm(seq_len(n_cat - 1L) / n_cat)
  ystar <- outer(eta, rep(loading, n_items)) +
    matrix(stats::rnorm(n_cases * n_items, sd = sqrt(1 - loading^2)), n_cases)
  y <- apply(ystar, 2L, function(v) findInterval(v, thr))
  colnames(y) <- paste0("y", seq_len(n_items))
  dat <- as.data.frame(y)
  # Every category observed, and a converged fit without warnings
  if (any(vapply(dat, function(v) length(unique(v)), integer(1L)) < n_cat)) return(NULL)
  fit <- tryCatch(
    lavaan::cfa(paste("f =~", paste(colnames(y), collapse = " + ")), data = dat,
                ordered = colnames(y), std.lv = TRUE),
    error = function(e) NULL, warning = function(w) NULL
  )
  if (is.null(fit) || !lavaan::lavInspect(fit, "converged")) return(NULL)

  quiet_item_data <- function(...) {
    suppressWarnings(item_data(fit, ..., store_fits = FALSE, plan = "sequential",
                               progress = FALSE, verbose = FALSE))
  }
  measures <- function(res) {
    od <- res$original_data
    items <- res$metrics$item
    out <- vapply(items, function(j) {
      m  <- od[[paste0("m_est_yhat_", j)]]
      lo <- od[[paste0("e_lwr_yhat_", j)]]
      hi <- od[[paste0("e_upr_yhat_", j)]]
      mean(m < lo | m > hi, na.rm = TRUE)
    }, numeric(1L))
    rmse <- res$metrics$rmse / (n_cat - 1L)
    c(rmse = mean(rmse, na.rm = TRUE), out = mean(out, na.rm = TRUE),
      failed = sum(is.na(rmse)))
  }
  fs   <- factor_scores(fit, workers = 1L)
  meta <- attr(fs, "lavdiag_fs_meta")
  true_tbl <- tibble::as_tibble(.fs_plain(fs))
  true_tbl$f <- eta[true_tbl$.rid]

  ml  <- measures(quiet_item_data(data = fs))
  tru <- measures(quiet_item_data(data = true_tbl))
  pv  <- measures(quiet_item_data(scores = "pv", n_draws = 2L, seed = seed))
  data.frame(share_rescored = meta$n_corrected / meta$n_rows,
             rmse_ml = ml[["rmse"]], rmse_true = tru[["rmse"]], rmse_pv = pv[["rmse"]],
             out_ml = ml[["out"]], out_true = tru[["out"]], out_pv = pv[["out"]],
             failed_ml = ml[["failed"]], failed_true = tru[["failed"]],
             failed_pv = pv[["failed"]])
}

runs <- expand.grid(rep = seq_len(n_rep), cell = seq_len(nrow(design)), KEEP.OUT.ATTRS = FALSE)
runs$seed <- base_seed + 1000L * runs$cell + runs$rep
do_run <- function(k) {
  d <- design[runs$cell[k], ]
  res <- one_run(d$n_items, d$n_cat, d$loading, runs$seed[k], n_cases)
  if (is.null(res)) return(NULL)
  cbind(d, rep = runs$rep[k], seed = runs$seed[k], res)
}

t0 <- Sys.time()
if (n_workers > 1L) {
  cl <- parallel::makePSOCKcluster(n_workers)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterExport(cl, c("load_lavdiag", "design", "runs", "one_run", "n_cases"))
  parallel::clusterCall(cl, function(wd) { setwd(wd); load_lavdiag() }, getwd())
  rows <- parallel::parLapplyLB(cl, seq_len(nrow(runs)), do_run)
  parallel::stopCluster(cl)
  on.exit()
} else {
  rows <- lapply(seq_len(nrow(runs)), do_run)
}
sim <- do.call(rbind, rows)
rownames(sim) <- NULL
num <- vapply(sim, is.double, logical(1L)) & !names(sim) %in% "loading"
sim[num] <- lapply(sim[num], round, digits = 5)
utils::write.csv(sim, out_csv, row.names = FALSE)

# Summaries (in percent): misfit of ml and pv next to the true values
summarise <- function(d) {
  data.frame(n_runs = nrow(d),
             share = 100 * mean(d$share_rescored),
             rmse_true = 100 * mean(d$rmse_true), rmse_ml = 100 * mean(d$rmse_ml),
             rmse_pv = 100 * mean(d$rmse_pv),
             out_true = 100 * mean(d$out_true), out_ml = 100 * mean(d$out_ml),
             out_pv = 100 * mean(d$out_pv),
             failed = sum(d$failed_ml + d$failed_true + d$failed_pv))
}
sim$share_bin <- cut(sim$share_rescored, c(0, 0.01, 0.025, 0.05, 0.1, 0.2, 0.4, 1),
                     include.lowest = TRUE)
by_share <- do.call(rbind, lapply(split(sim, sim$share_bin, drop = TRUE), function(d) {
  cbind(share_bin = as.character(d$share_bin[1L]), summarise(d))
}))
by_cell <- do.call(rbind, lapply(split(sim, sim[c("loading", "n_cat", "n_items")], drop = TRUE),
                                 function(d) cbind(d[1L, c("n_items", "n_cat", "loading")], summarise(d))))
rownames(by_share) <- rownames(by_cell) <- NULL
cat(sprintf("%d runs (of %d) in %.1f min\n\nBy share of re-scored cases (percent):\n",
            nrow(sim), nrow(runs), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
print(by_share, digits = 3, row.names = FALSE)
cat("\nBy design cell (percent):\n")
print(by_cell, digits = 3, row.names = FALSE)
