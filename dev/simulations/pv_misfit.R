# Real misfit on plausible values (item_data(scores = "pv"))
#
# Question: plausible values are drawn under the fitted model. How large does
# the misfit of an item that does not follow the model look on them, compared
# with the true latent values and with the default factor scores?
#
# Design: one factor, ordinal items with 3 categories (thresholds at the
# normal quantiles of 1/3 and 2/3), N = 3000, 6 or 12 items, 3 replications
# per scale length, WLSMV (lavaan's default for ordered items). All items but
# the last follow the model: y* = 0.7 eta + e. The last item has a quadratic
# component: y* = 0.45 eta + 0.45 (eta^2 - 1) / sqrt(2) + e, with Var(y*) = 1
# in both cases. The one-factor model is fitted as if all items were linear.
# For each data set, item_data() runs with plan = "sequential" and without
# grids, on the default factor scores (ml), on the true latent values (true)
# and on 5 plausible values (pv).
#
# Measure (from item_data()$original_data only): cases are split into 20
# quantile bins of the latent column (the score, the true value or the
# plausible value of a draw); in each bin, mean observed item score minus
# mean model-implied item score (m_est_yhat_<item>); RMSE over the bins, in
# percent of the item's range (2). For plausible values the root of the mean
# squared deviation over the bins of all draws. Reported: the misfitting
# item, the mean over the other items, and their ratio.
#
# Run from the repository root (about 10 minutes):
#   Rscript dev/simulations/pv_misfit.R

if (file.exists("DESCRIPTION") && requireNamespace("pkgload", quietly = TRUE)) {
  pkgload::load_all(".", quiet = TRUE)
} else {
  library(lavDiag)
}

n_cases  <- 3000L
n_rep    <- 3L
n_bins   <- 20L
scales   <- c(6L, 12L)
seed0    <- 20261221L

bin_misfit <- function(od, item, latent = "f") {
  # Squared bin deviations, pooled over the draws (one draw for scores)
  draws <- if (".draw" %in% names(od)) split(od, od$.draw) else list(od)
  dev2 <- unlist(lapply(draws, function(d) {
    x   <- d[[latent]]
    br  <- unique(stats::quantile(x, seq(0, 1, length.out = n_bins + 1L), na.rm = TRUE))
    bin <- cut(x, br, include.lowest = TRUE)
    obs <- tapply(d[[item]], bin, mean)
    mod <- tapply(d[[paste0("m_est_yhat_", item)]], bin, mean)
    (obs - mod)^2
  }))
  100 * sqrt(mean(dev2, na.rm = TRUE)) / 2
}

one_run <- function(n_items, seed) {
  set.seed(seed)
  eta <- stats::rnorm(n_cases)
  thr <- stats::qnorm(c(1, 2) / 3)
  ystar <- sapply(seq_len(n_items), function(j) {
    if (j < n_items) {
      0.7 * eta + stats::rnorm(n_cases, sd = sqrt(1 - 0.7^2))
    } else {
      0.45 * eta + 0.45 * (eta^2 - 1) / sqrt(2) + stats::rnorm(n_cases, sd = sqrt(1 - 2 * 0.45^2))
    }
  })
  y <- apply(ystar, 2L, function(v) findInterval(v, thr))
  colnames(y) <- paste0("y", seq_len(n_items))
  fit <- lavaan::cfa(paste("f =~", paste(colnames(y), collapse = " + ")),
                     data = as.data.frame(y), ordered = colnames(y), std.lv = TRUE)
  run <- function(...) {
    suppressWarnings(item_data(fit, ..., store_fits = FALSE, plan = "sequential",
                               progress = FALSE, verbose = FALSE))
  }
  fs <- factor_scores(fit, workers = 1L)
  true_tbl <- tibble::as_tibble(.fs_plain(fs))
  true_tbl$f <- eta[true_tbl$.rid]
  res <- list(ml = run(data = fs), true = run(data = true_tbl),
              pv = run(scores = "pv", n_draws = 5L, seed = seed))
  do.call(rbind, lapply(names(res), function(m) {
    od <- res[[m]]$original_data
    mis <- vapply(colnames(y), function(j) bin_misfit(od, j), numeric(1L))
    data.frame(n_items = n_items, seed = seed, scores = m,
               misfit_item = mis[[n_items]], other_items = mean(mis[-n_items]))
  }))
}

t0 <- Sys.time()
sim <- do.call(rbind, lapply(scales, function(J) {
  do.call(rbind, lapply(seq_len(n_rep), function(r) one_run(J, seed0 + 100L * J + r)))
}))
summ <- stats::aggregate(cbind(misfit_item, other_items) ~ n_items + scores, data = sim, FUN = mean)
summ$ratio <- summ$misfit_item / summ$other_items
summ$scores <- factor(summ$scores, c("ml", "true", "pv"))
summ <- summ[order(summ$n_items, summ$scores), ]
cat(sprintf("%d data sets in %.1f min. Misfit = RMSE of binned mean(y) - mean(model), %% of range:\n\n",
            nrow(sim) / 3L, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
print(summ, digits = 3, row.names = FALSE)
cat("\nPer data set:\n")
print(sim, digits = 3, row.names = FALSE)
