# Checks of the code of the study (results in check.log, summary in README.md).
#   Rscript dev/simulations/item-fit-reference/check.R > dev/simulations/item-fit-reference/check.log
# About 5 minutes, sequential. It covers the cells 1 to 52, whose code paths the cells added later
# share; what is new with those is checked by check_limits.R.

source(file.path("dev", "simulations", "item-fit-reference", "common.R"))
fi_load()
cat("lavaan ", fi_lavaan()$version, " (", fi_lavaan()$source, ") - ", R.version.string, "\n", sep = "")
max_diff <- function(a, b) {
  stopifnot(identical(dim(a), dim(b)), identical(is.na(a), is.na(b)))
  max(abs(a - b), 0, na.rm = TRUE)
}
tab_diff <- function(a, b) {
  stopifnot(identical(names(a), names(b)))
  num <- names(a)[vapply(a, is.numeric, NA)]
  max_diff(as.matrix(as.data.frame(a)[num]), as.matrix(as.data.frame(b)[num]))
}
cells <- utils::head(fi_cells(), 52L)
cells$size <- c(quadratic = 0.3, ceiling = 0.8, crossload = 0.2)[cells$cond]   # any size will do
cell_of <- function(design, cond = "correct") cells[cells$design == design & cells$cond == cond, ]

cat("\n1. item_bin_stat() against values computed by hand\n")
# by = 1 1 2 3 3 3 4 5, n_bins = 4, N = 8: last ranks 2 2 3 6 6 6 7 8, bins 1 1 2 3 3 3 4 4
b <- item_bin_stat(resid = c(1, 3, -1, 0, 3, 3, 2, -4, NA), by = c(1, 1, 2, 3, 3, 3, 4, 5, 1),
                   n_bins = 4, var = c(1, 1, 4, 1, 1, 1, 2, 2, 1))
stopifnot(identical(b$bins$n, c(2L, 1L, 3L, 2L)), all.equal(b$bins$d, c(2, -1, 2, -1)),
          all.equal(b$rmsd, sqrt((2 * 4 + 1 * 1 + 3 * 4 + 2 * 1) / 8)),
          all.equal(b$q1, 4 * 4 / 2 + 1 / 4 + 4 * 9 / 3 + 4 / 4), b$n == 8, b$n_bins_used == 4)
# an empty bin: by = 1 1 1 2, n_bins = 4: bins 3 3 3 4
b <- item_bin_stat(c(1, 1, 1, 2), c(1, 1, 1, 2), n_bins = 4)
stopifnot(identical(b$bins$n, c(3L, 1L)), all.equal(b$rmsd, sqrt((3 + 4) / 4)), is.na(b$q1))
# window: N = 10, n_bins = 2: width 5, step 1, windows 1-5, ..., 6-10
r <- c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10)
b <- item_bin_stat(r, r, n_bins = 2, method = "window", var = rep(1, 10))
stopifnot(all.equal(b$bins$d, 3:8), all.equal(b$rmsd, sqrt(mean((3:8)^2))),
          all.equal(b$q1, 5 * sum((3:8)^2)))
# window with an extra last window: N = 50, n_bins = 5: width 10, step 2, no extra;
# N = 51: width 11, step 2, windows start at 1, 3, ..., 41 and cover 51
stopifnot(max(bin_windows(50, 5)$end) == 50, max(bin_windows(51, 5)$end) == 51,
          max(bin_windows(1000, 7)$end) == 1000, bin_auto(1000, 500) == 20, bin_auto(300, 9) == 6,
          bin_auto(300, 4) == 4, bin_auto(60, 60) == 2)
cat("   all equal\n")

cat("\n2. fi_bin_stats() (fast, used by the study) against item_bin_stat()\n")
set.seed(1)
v <- fi_stat_variants()
worst <- 0
for (N in c(300L, 317L, 1000L)) for (ties in c("none", "some", "many")) for (M in 1:4) {
  by <- matrix(switch(ties, none = rnorm(N * M), some = round(rnorm(N * M), 1),
                      many = sample(5, N * M, TRUE, prob = c(.6, .1, .1, .1, .1))), N)
  r  <- matrix(rnorm(N * M), N)
  w  <- matrix(rexp(N * M), N)
  fast <- fi_bin_stats(r, w, fi_order(by))
  slow <- t(vapply(seq_len(M), function(m) vapply(seq_len(nrow(v)), function(k) {
    nb <- if (v$n_bins[k] == "auto") "auto" else as.numeric(v$n_bins[k])
    item_bin_stat(r[, m], by[, m], nb, v$method[k], w[, m])[[v$stat[k]]]
  }, 0), numeric(nrow(v))))
  worst <- max(worst, abs(fast / slow - 1))
}
cat(sprintf("   largest relative difference, 36 settings x 16 variants: %.1e\n", worst))
stopifnot(worst < 1e-10)

cat("\n3. Object with fixed parameters against the original fit (observed data),\n")
cat("   fi_with_data() against that object (replicate data), and the shortcuts of the study\n")
cat("   (patterns scored once, stacked datasets, one augment() for all draws) against plain calls.\n")
cat("   Largest absolute differences of scores, plausible values, augment() and statistics:\n")
aug <- function(f, x) lavDiag::augment(f, data = x, ci = FALSE, se_yhat = FALSE, se_fs = FALSE)
one_check <- function(design) {
  cell <- cell_of(design)
  fac  <- fi_structure(cell$model)$factor
  set.seed(fi_seed(cell, 1L))
  d    <- fi_generate(cell)$data
  fit  <- fi_fit(d, cell)
  info <- lavDiag::model_info(fit)
  N    <- cell$N
  plain <- function(f) {
    i  <- lavDiag::model_info(f)
    fs <- lavDiag::factor_scores(f, workers = 1L)
    pv <- lavDiag::plausible_values(f, n_draws = FI_N_DRAWS, seed = 7)
    pa <- lapply(seq_len(FI_N_DRAWS), function(k) pv[pv$.draw == k, ])
    ca <- fi_case(f, i, fs)
    cp <- lapply(pa, function(x) fi_case(f, i, x))
    cp <- lapply(stats::setNames(nm = names(ca)), function(k) do.call(rbind, lapply(cp, `[[`, k)))
    list(fs = fs, pv = pv, aug = aug(f, fs), aug_pv = aug(f, pa[[2]]), case = ca, case_pv = cp,
         stats = fi_stats(ca, N, fac), stats_pv = fi_pool(fi_stats(cp, N, fac)))
  }
  cmp <- function(a, b) c(
    scores = tab_diff(a$fs, b$fs), pv = tab_diff(a$pv, b$pv),
    augment = max(tab_diff(a$aug, b$aug), tab_diff(a$aug_pv, b$aug_pv)),
    stats = max(max_diff(a$stats, b$stats), max_diff(a$stats_pv, b$stats_pv))
  )
  a <- cmp(plain(fit), plain(fi_fixed_object(fit, d)))

  # two replicates
  set.seed(11)
  y   <- fi_replicates(fi_params(fit), N, 2L)$y
  one <- lapply(1:2, function(r) y[(r - 1) * N + seq_len(N), ])
  fx  <- lapply(one, function(y) plain(fi_fixed_object(fit, as.data.frame(y))))
  b   <- pmax(cmp(plain(fi_with_data(fit, one[[1]])), fx[[1]]),
              cmp(plain(fi_with_data(fit, one[[2]])), fx[[2]]))
  # shortcuts
  ml <- fi_case_ml(fit, info, y)
  ml_plain <- lapply(stats::setNames(nm = names(ml)), function(k) rbind(fx[[1]]$case[[k]], fx[[2]]$case[[k]]))
  pv_s <- withr::with_seed(7, fi_case_pv(fit, info, one[[1]]))
  s <- c(scores = max_diff(ml$score, ml_plain$score), pv = max_diff(pv_s$score, fx[[1]]$case_pv$score),
         augment = max(max_diff(ml$pred, ml_plain$pred), max_diff(ml$var, ml_plain$var),
                       max_diff(ml$resid, ml_plain$resid), max_diff(pv_s$pred, fx[[1]]$case_pv$pred),
                       max_diff(pv_s$resid, fx[[1]]$case_pv$resid), max_diff(pv_s$var, fx[[1]]$case_pv$var)),
         stats = max_diff(fi_stats(ml, N, fac)[1, , , drop = FALSE], fx[[1]]$stats))
  data.frame(design = design, comparison = c("fixed object vs fit", "fi_with_data vs fixed object",
                                             "shortcuts vs fixed object"), rbind(a, b, s), row.names = NULL)
}
x <- do.call(rbind, lapply(c(grep("N300", unique(cells$design), value = TRUE), "one06_ord_N1000"), one_check))
print(x, digits = 3, row.names = FALSE)
stopifnot(max(x[-(1:2)]) < 1e-10)
# Control: would the comparison see a difference? One loading changed by 1e-6
cell <- cell_of("one06_ord_N300")
set.seed(fi_seed(cell, 1L))
d    <- fi_generate(cell)$data
fit  <- fi_fit(d, cell)
f2   <- fit
f2@ParTable$est[1] <- f2@ParTable$est[1] + 1e-6
f2   <- fi_fixed_object(f2, d)
cat(sprintf("   control, one loading changed by 1e-6: scores differ by up to %.1e, augment() by %.1e\n",
            tab_diff(lavDiag::factor_scores(fit), lavDiag::factor_scores(f2)), tab_diff(aug(fit, NULL), aug(f2, NULL))))

cat("\n4. Moments of data simulated from the fit (1e6 cases) against lavaan's model-implied ones\n")
for (design in c("three09_cont_N300", "three09_ord_N300")) {
  cell <- cell_of(design)
  set.seed(3)
  fit <- fi_fit(fi_generate(cell)$data, cell)
  par <- fi_params(fit)
  y   <- fi_simulate(par, 1e6)
  if (cell$type == "cont") {
    cat(sprintf("   %s: means %.4f, covariances %.4f\n", design,
                max(abs(colMeans(y) - lavaan::fitted(fit)$mean)), max(abs(stats::cov(y) - lavaan::fitted(fit)$cov))))
  } else {
    th <- lavaan::lavInspect(fit, "th")
    p  <- c(apply(y, 2, function(v) cumsum(tabulate(v, 3) / length(v))[1:2]))
    pc <- lavaan::lavCor(as.data.frame(y[1:1e5, ]), ordered = colnames(y))
    cat(sprintf("   %s: cumulative proportions %.4f, polychoric correlations (1e5 cases) %.4f\n", design,
                max(abs(p - stats::pnorm(th))), max(abs(pc - lavaan::fitted(fit)$cov))))
  }
}

cat("\n5. A replicate that lacks a category\n")
cell <- cell_of("one04_ord_N300")
set.seed(5)
fit  <- fi_fit(fi_generate(cell)$data, cell)
info <- lavDiag::model_info(fit)
y    <- fi_simulate(fi_params(fit), 300L)
y[y[, 2] == 3, 2] <- 2
say  <- function(what, expr) cat("   ", what, ": ", tryCatch(withCallingHandlers({
  expr
  "no error"
}, warning = function(w) {
  cat("    warning: ", strtrim(gsub("\\s+", " ", conditionMessage(w)), 180), "\n", sep = "")
  invokeRestart("muffleWarning")
}), error = function(e) paste("error:", strtrim(gsub("\\s+", " ", conditionMessage(e)), 180))), "\n", sep = "")
say("fi_fixed_object()", fi_fixed_object(fit, as.data.frame(y)))
say("fi_with_data() + factor_scores()", lavDiag::factor_scores(fi_with_data(fit, y), info = info, workers = 1L))
say("fi_with_data() + plausible_values()", lavDiag::plausible_values(fi_with_data(fit, y), info = info))
cat("   fi_scores_ord(), failed re-scoring noticed: data without the category",
    fi_scores_ord(fi_with_data(fit, y), info)$failed)
set.seed(5)
fit0 <- fi_fit(fi_generate(cell)$data - 1, cell)                                # codes 0, 1, 2
cat("; complete data coded 0, 1, 2:", fi_scores_ord(fit0, lavDiag::model_info(fit0))$failed)
x  <- fi_scores_ord(fit, info)
x0 <- testthat::with_mocked_bindings(
  fi_scores_ord(fit, info),
  .fs_predict = function(...) if (list(...)$method == "EBM") stop("provoked") else lavaan::lavPredict(...),
  .package = "lavDiag"
)
cat("\n   complete data coded 1, 2, 3:", x$failed, "with", sum(x$rescored), "cases re-scored; the same, failure provoked:",
    x0$failed, "with", sum(x0$rescored), "\n")
stopifnot(x$failed == 0, sum(x$rescored) > 0, x0$failed == 1, !any(x0$rescored))
par <- fi_params(fit)
par$tau[[2]][2] <- 3                                       # third category: about 0.1% of the cases
set.seed(6)
z <- fi_replicates(par, 300L, 50L)
cat(sprintf("   50 replicates of 300 cases with P(category) = %.5f: %d datasets drawn again, expected %.0f;\n",
            stats::pnorm(3, lower.tail = FALSE), z$redrawn, 50 * (1 / (1 - (1 - stats::pnorm(-3))^300) - 1)))
cat("   categories in every kept dataset:", all(vapply(1:50, function(r) fi_all_categories(z$y[(r - 1) * 300 + 1:300, ], par), NA)), "\n")

cat("\n6. Fixed reference: p-values of a whole dataset against a plain loop (ML scores, R = 19)\n")
for (id in c("one06_ord_N300_quadratic", "one06_cont_N300_quadratic")) {
  cell <- cells[cells$id == id, ]
  res  <- fi_one_dataset(cell, 1L, 19L, references = "fixed")
  set.seed(fi_seed(cell, 1L))
  d    <- fi_generate(cell)$data
  fit  <- fi_fit(d, cell)
  stat <- function(f) {
    a  <- lavDiag::augment(f, ci = FALSE, se_yhat = FALSE, se_fs = FALSE)
    vapply(1:6, function(j) item_bin_stat(a[[paste0(".resid_y", j)]], a[[paste0(".yhat_y", j)]], 10)$rmsd, 0)
  }
  obs <- stat(fit)
  set.seed(fi_seed(cell, 1L) + 1000000000L)
  y   <- fi_replicates(fi_params(fit), 300L, 19L)$y
  ref <- vapply(1:19, function(r) {
    stat(fi_fixed_object(fit, as.data.frame(y[(r - 1) * 300 + 1:300, ])))
  }, numeric(6))
  p <- (1 + rowSums(ref >= obs)) / 20
  k <- which(with(fi_variants(), by == "pred" & stat == "rmsd" & n_bins == "10" & method == "bins"))
  cat(sprintf("   %s: statistics differ by at most %.1e, p-values identical: %s\n", id,
              max(abs(obs - res$obs[, 1L, k])), identical(p, res$p$fixed[, 1L, k])))
  stopifnot(identical(p, res$p$fixed[, 1L, k]))
}
cat("\n7. Refit reference against plain calls: full fit of each replicate, package functions on that\n")
cat("   fit, one augment() per draw, item_bin_stat(), pooled by hand. All 32 variants, 3 replicates.\n")
cat("   Relative differences of the statistics; estimates of the fit without standard errors and\n")
cat("   tests, and with starting values from the observed fit, against the full fit (absolute):\n")
v <- fi_variants()
plain_refit <- function(fit, items, factor) {
  one <- function(scores) {
    a <- lavDiag::augment(fit, data = scores, ci = FALSE, se_yhat = FALSE, se_fs = FALSE)
    t(vapply(seq_along(items), function(j) {
      i  <- items[j]
      pr <- as.matrix(as.data.frame(a)[startsWith(names(a), ".pr_") & endsWith(names(a), paste0("__", i))])
      w  <- if (ncol(pr)) {
        drop(pr %*% (1:3)^2) - drop(pr %*% 1:3)^2
      } else {
        rep(lavaan::lavInspect(fit, "est")$theta[i, i], nrow(a))
      }
      vapply(seq_len(nrow(v)), function(k) {
        by <- if (v$by[k] == "pred") a[[paste0(".yhat_", i)]] else a[[paste0("f", factor[j])]]
        nb <- if (v$n_bins[k] == "auto") "auto" else as.numeric(v$n_bins[k])
        item_bin_stat(a[[paste0(".resid_", i)]], by, nb, v$method[k], w)[[v$stat[k]]]
      }, 0)
    }, numeric(nrow(v))))
  }
  pv    <- lavDiag::plausible_values(fit, n_draws = FI_N_DRAWS)
  draws <- lapply(seq_len(FI_N_DRAWS), function(d) one(pv[pv$.draw == d, ]))
  mean_sq <- Reduce(`+`, lapply(draws, function(x) x^2)) / FI_N_DRAWS
  pooled  <- Reduce(`+`, draws) / FI_N_DRAWS
  pooled[, v$stat == "rmsd"] <- sqrt(mean_sq[, v$stat == "rmsd"])
  list(ml = one(lavDiag::factor_scores(fit, workers = 1L)), pv = pooled, pv1 = draws[[1L]])
}
quiet_timer <- function(step, expr) expr
for (design in c("one06_cont_N300", "one06_ord_N300", "three09_cont_N300", "three09_ord_N300")) {
  cell <- cell_of(design)
  st   <- fi_structure(cell$model)
  # the first dataset without improper replicates, because the plain loop draws none again
  for (rep in 1:50) {
    set.seed(fi_seed(cell, rep))
    obs <- fi_try_fit(fi_generate(cell)$data, cell)
    if (obs$status != "ok") next
    par <- fi_params(obs$fit)
    ref <- list(fi_replicates(par, cell$N, 3L))
    set.seed(21)
    x <- fi_reference_refit(ref, par, lavDiag::model_info(obs$fit), cell, st$factor, quiet_timer)
    if (!sum(x$redrawn)) break
  }
  set.seed(21)
  worst <- est <- 0
  for (r in 1:3) {
    d    <- as.data.frame(ref[[1]]$y[(r - 1) * cell$N + seq_len(cell$N), ])
    full <- fi_fit(d, cell)
    args <- list(fi_syntax(cell$model), data = d, std.lv = TRUE, se = "none", test = "none", start = obs$fit)
    args <- c(args, if (cell$type == "ord") list(ordered = names(d)) else list(meanstructure = TRUE))
    e    <- function(f) lavaan::parTable(f)$est
    est  <- pmax(est, c(max(abs(e(full) - e(fi_fit(d, cell, lean = TRUE)))),
                        max(abs(e(full) - e(do.call(lavaan::cfa, args))))))
    p <- plain_refit(full, names(d), st$factor)
    for (k in names(p)) worst <- max(worst, abs(x$stats[[k]][r, , ] / p[[k]] - 1))
  }
  cat(sprintf("   %-18s statistics %.1e; estimates without SE %.1e, other starting values %.1e\n", design,
              worst, est[1], est[2]))
  stopifnot(worst < 1e-8, est[1] == 0)
}

cat("\n8. Refit reference: replicates that cannot be used, and references computed separately\n")
cell <- cell_of("three09_ord_N300", "crossload")
for (rep in 1:50) {
  set.seed(fi_seed(cell, rep))
  obs <- fi_try_fit(fi_generate(cell)$data, cell)
  if (obs$status == "ok") break
}
par <- fi_params(obs$fit)
ref <- list(fi_replicates(par, 300L, 12L))
bad <- vapply(1:12, function(r) fi_try_fit(as.data.frame(ref[[1]]$y[(r - 1) * 300 + 1:300, ]), cell)$status, "")
x   <- fi_reference_refit(ref, par, lavDiag::model_info(obs$fit), cell, fi_structure(cell$model)$factor, quiet_timer)
cat("   three09_ord_N300, omitted cross-loading 0.2, 12 replicates. Not usable at first:", sum(bad != "ok"),
    "\n   Drawn again:", paste(names(x$redrawn), x$redrawn, collapse = ", "), "\n")
stopifnot(sum(x$redrawn) >= sum(bad != "ok"), all(vapply(x$stats, function(s) !anyNA(s[, , v$stat == "rmsd"]), NA)))
for (design in c("one04_cont_N300", "one04_ord_N300")) {
  cell  <- cell_of(design)
  both  <- fi_one_dataset(cell, 1L, 19L)
  fixed <- fi_one_dataset(cell, 1L, 19L, references = "fixed")
  refit <- fi_one_dataset(cell, 1L, 19L, references = "refit")
  same  <- c(identical(fi_merge(fixed, refit)[c("p", "crit")], both[c("p", "crit")]),
             identical(fi_merge(refit, fixed)[c("p", "crit")], both[c("p", "crit")]))
  cat(sprintf("   %s: fixed + refit added later, or the reverse, identical to both at once: %s, %s\n",
              design, same[1], same[2]))
  stopifnot(same)
}
cat("\nAll checks passed.\n")
