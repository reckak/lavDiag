# Summary of the extended hopper-plot reference study. From the repository root:
#   Rscript dev/simulations/hopper-reference/extended_summarise.R [results_dir]
# Reads <results_dir>/<cell>.rds (default: results_extended), prints the
# tables and writes summary.csv (one row per cell and reference variant) and
# pooled.csv (true-model cells pooled over N) next to them.
#
# Columns of summary.csv
#   usable, nonconv, errors   replicates with status 1 / 0 / 2
#   rej_rank1                 Monte Carlo test of the largest |r| (p <= 0.05)
#   rej_two, rej_one          observed curve strictly outside the two-sided /
#                             one-sided ("greater") 95 % global rank envelope
#                             of the simulated curves, index of eq. 15 of
#                             Myllymaki et al. (2017)
#   rej_two_cons, rej_one_cons  the same with the conservative index (one rank
#                             further out; see global_envelope())
#   rej_two_pplus, rej_one_pplus  conservative rank envelope test with the
#                             observed curve among the n + 1 curves (p+ <= 0.05)
#   se_*                      Monte Carlo standard errors sqrt(p (1 - p) / usable)
#   above_pw_rank1, above_pw_top, below_pw_top  share of observed points above
#                             the pointwise 97.5 % limit (rank 1; ranks 1..15)
#                             and below the 2.5 % limit (nominal 0.025 each)
#   ratio_med_r*, ratio_q975_r*  true-model cells: mean reference median /
#                             median of the observed values, and mean pointwise
#                             97.5 % limit / 97.5 % quantile of the observed
#                             values, at ranks 1, 5, 15 (1 = exact; the truth
#                             comes from the replicates of the same cell)
#   ratio_env1_r*             mean upper limit of the one-sided envelope / the
#                             upper limit of the one-sided 95 % rank envelope
#                             built from the observed curves of the cell
#   ideal_rank1               misspecified cells: power of the largest |r|
#                             with the empirical 95 % quantile of the matching
#                             true-model cell as critical value
#   ideal_two, ideal_one      misspecified cells: power of the rank envelope
#                             test whose reference curves are the observed
#                             curves of the matching true-model cell, with
#                             extreme-rank-length ordering to break ties
#                             (Myllymaki et al., 2017, Section 6.1; Myllymaki &
#                             Mrkvicka, 2024, Appendix A.2), so that its level
#                             is 5 % up to 1 / (R + 1)

STUDY_DIR <- normalizePath(file.path("dev", "simulations", "hopper-reference"))
source(file.path(STUDY_DIR, "extended_common.R"))
args <- commandArgs(trailingOnly = TRUE)
res_dir <- file.path(STUDY_DIR, if (length(args)) args[[1]] else "results_extended")

files <- list.files(res_dir, pattern = "\\.rds$", full.names = TRUE)
if (!length(files)) stop("no results in ", res_dir, call. = FALSE)
runs <- lapply(files, readRDS)
names(runs) <- vapply(runs, function(x) x$cell$id, "")
g <- ext_cells()
runs <- runs[intersect(g$id, names(runs))]
K <- EXT_K_TOP
RANKS <- c(1L, 5L, 15L)
cn <- function(prefix, k = seq_len(K)) paste0(prefix, "_", k)
se <- function(p, n) sqrt(p * (1 - p) / n)

# ---- truth from the true-model cells ----------------------------------------------
truth <- lapply(runs, function(x) {
  o <- x$obs[x$status == 1L, , drop = FALSE]
  e1 <- global_envelope(o, EXT_ALPHA, "greater")
  list(q50 = apply(o, 2L, stats::median), q975 = apply(o, 2L, stats::quantile, 0.975, names = FALSE),
       crit_rank1 = stats::quantile(o[, 1L], 0.95, names = FALSE), env1 = e1$upper,
       env1_level = e1$attained, obs = o)
})

# Rank envelope test with extreme-rank-length ordering: p-value of every row
# of `obs` against the reference curves `ref` (one observed curve at a time
# among the nrow(ref) + 1 curves).
erl_pvalues <- function(obs, ref, type = c("two.sided", "greater")) {
  type <- match.arg(type)
  n <- nrow(ref)
  r_lo <- apply(ref, 2L, rank, ties.method = "average")
  vapply(seq_len(nrow(obs)), function(i) {
    O <- matrix(obs[i, ], n, ncol(ref), byrow = TRUE)
    s_hi <- n + 1 - r_lo + (O > ref)
    s_lo <- r_lo + (O < ref)
    o_hi <- 1 + colSums(ref > O)
    o_lo <- 1 + colSums(ref < O)
    P <- if (type == "two.sided") rbind(pmin(o_lo, o_hi), pmin(s_lo, s_hi)) else rbind(o_hi, s_hi)
    P <- matrix(P[order(row(P), P)], nrow = nrow(P), byrow = TRUE)   # sorted pointwise ranks, row 1 = observed
    ord <- do.call(order, as.data.frame(P))           # most extreme first
    # observed curve counted among the tied ones (conservative)
    pos <- which(ord == 1L)
    same <- rowSums(P != matrix(P[1L, ], nrow(P), ncol(P), byrow = TRUE)) == 0L
    (pos + sum(same[ord][-seq_len(pos)])) / (n + 1)
  }, numeric(1))
}

# ---- per cell and variant ------------------------------------------------------------
summ <- do.call(rbind, lapply(runs, function(x) {
  ok <- x$status == 1L
  o <- x$obs[ok, , drop = FALSE]
  null_id <- sub("_misspec_", "_null_", x$cell$id)
  ideal <- c(rank1 = NA_real_, two = NA_real_, one = NA_real_)
  if (x$cell$misspec && !is.null(truth[[null_id]])) {
    t0 <- truth[[null_id]]
    ideal[] <- c(mean(o[, 1L] > t0$crit_rank1),
                 mean(erl_pvalues(o, t0$obs, "two.sided") <= EXT_ALPHA),
                 mean(erl_pvalues(o, t0$obs, "greater") <= EXT_ALPHA))
  }
  do.call(rbind, lapply(names(x$val), function(v) {
    r <- x$val[[v]][ok, , drop = FALSE]
    n <- nrow(r)
    hi <- o > r[, cn("pwhi"), drop = FALSE]
    lo <- o < r[, cn("pwlo"), drop = FALSE]
    d <- data.frame(
      cell = x$cell$id, p = x$cell$p, type = x$cell$type, N = x$cell$N, misspec = x$cell$misspec,
      variant = v, R = x$R, usable = n, nonconv = sum(x$status == 0L), errors = sum(x$status == 2L),
      rej_rank1 = mean(r[, "p_max"] <= EXT_ALPHA),
      rej_two = mean(r[, "rej_two"]), rej_one = mean(r[, "rej_one"]),
      rej_two_cons = mean(r[, "rej_two_cons"]), rej_one_cons = mean(r[, "rej_one_cons"]),
      rej_two_pplus = mean(r[, "p_two_plus"] <= EXT_ALPHA),
      rej_one_pplus = mean(r[, "p_one_plus"] <= EXT_ALPHA),
      above_pw_rank1 = mean(hi[, 1L]), above_pw_top = mean(hi), below_pw_top = mean(lo),
      mean_k_two = mean(r[, "k_two"]), mean_k_one = mean(r[, "k_one"]),
      mean_att_two = mean(r[, "att_two"]), mean_attnext_two = mean(r[, "attnext_two"]),
      mean_att_one = mean(r[, "att_one"]), mean_attnext_one = mean(r[, "attnext_one"]),
      mean_rank_v = mean(r[, "rank_v"]), min_rank_v = min(r[, "rank_v"]),
      mean_eta = mean(x$eta[ok]),
      max_qsigma = if (all(is.na(x$qsigma[ok]))) NA_real_ else max(x$qsigma[ok], na.rm = TRUE),
      n_draws = x$n_draws, sec_per_rep = mean(x$sec), elapsed_min = x$elapsed_min, workers = x$workers,
      stringsAsFactors = FALSE)
    d$se_rank1 <- se(d$rej_rank1, n); d$se_two <- se(d$rej_two, n); d$se_one <- se(d$rej_one, n)
    for (k in RANKS) {
      d[[paste0("ratio_med_r", k)]] <- d[[paste0("ratio_q975_r", k)]] <- d[[paste0("ratio_env1_r", k)]] <- NA_real_
    }
    d$ideal_rank1 <- ideal[["rank1"]]; d$ideal_two <- ideal[["two"]]; d$ideal_one <- ideal[["one"]]
    if (!x$cell$misspec) {
      t <- truth[[x$cell$id]]
      for (k in RANKS) {
        d[[paste0("ratio_med_r", k)]]  <- mean(r[, cn("med", k)]) / t$q50[k]
        d[[paste0("ratio_q975_r", k)]] <- mean(r[, cn("pwhi", k)]) / t$q975[k]
        d[[paste0("ratio_env1_r", k)]] <- mean(r[, cn("e1hi", k)]) / t$env1[k]
      }
    }
    d
  }))
}))
rownames(summ) <- NULL
vo <- c(data = 1L, model = 2L, elliptical = 3L)
summ <- summ[order(summ$misspec, summ$p, match(summ$type, c("normal", "nonnormal", "skewed", "skewdep", "ordinal")),
                   summ$N, vo[summ$variant]), ]

# ---- pooled over N (true-model cells) --------------------------------------------------
rate_cols <- c("rej_rank1", "rej_two", "rej_one", "rej_two_cons", "rej_one_cons",
               "rej_two_pplus", "rej_one_pplus", "above_pw_rank1", "above_pw_top", "below_pw_top")
pool <- function(d, by) {
  sp <- split(d, d[by], drop = TRUE)
  out <- do.call(rbind, lapply(sp, function(s) {
    w <- s$usable
    cbind(s[1L, by, drop = FALSE], cells = nrow(s), usable = sum(w),
          as.data.frame(lapply(s[rate_cols], function(v) sum(v * w) / sum(w))),
          se_5pct = sqrt(0.05 * 0.95 / sum(w)))
  }))
  rownames(out) <- NULL
  out
}
nul <- summ[!summ$misspec, ]
pooled <- pool(nul, c("variant", "p", "type"))
pooled <- pooled[order(vo[pooled$variant], pooled$p,
                       match(pooled$type, c("normal", "nonnormal", "skewed", "skewdep", "ordinal"))), ]
pooled_all <- pool(nul[nul$variant == "data", ], c("variant", "p"))

# ---- output -----------------------------------------------------------------------------
options(width = 250)
fmt <- function(d, digits = 3) {
  num <- vapply(d, is.numeric, NA)
  d[num] <- lapply(d[num], function(v) round(v, digits))
  d
}
cat(sprintf("\nresults: %s; %d of %d cells; draws per replicate and variant: %s\n", res_dir, length(runs), nrow(g),
            paste(unique(summ$n_draws), collapse = ", ")))
miss <- setdiff(g$id, names(runs))
if (length(miss)) cat("MISSING CELLS:", paste(miss, collapse = ", "), "\n")

cat("\n== Replicates, failures, run time ==\n")
one <- summ[!duplicated(summ$cell), ]
print(fmt(one[, c("cell", "R", "usable", "nonconv", "errors", "sec_per_rep", "elapsed_min", "workers")], 2), row.names = FALSE)
cat("total elapsed minutes (sum over cells):", round(sum(one$elapsed_min), 1), "\n")
errs <- unlist(lapply(runs, function(x) if (length(x$errors)) paste(x$cell$id, x$errors, sep = ": ")))
cat("error messages:", if (length(errs)) paste0("\n  ", paste(errs, collapse = "\n  ")) else "none", "\n")

cat("\n== Size: rejection rates at the nominal 5 % level, true model ==\n")
print(fmt(nul[, c("cell", "variant", "usable", "rej_rank1", "se_rank1", "rej_two", "rej_one",
                  "rej_two_cons", "rej_one_cons", "rej_two_pplus", "rej_one_pplus")]), row.names = FALSE)

cat("\n== Size pooled over N = 200, 500, 1000 ==\n")
print(fmt(pooled), row.names = FALSE)
cat("\n== Size of the 'data' variant pooled over all true-model cells of a model size ==\n")
print(fmt(pooled_all, 4), row.names = FALSE)

cat("\n== Pointwise band, envelope index and attained level, rank of V, eta_hat (true model) ==\n")
print(fmt(nul[, c("cell", "variant", "above_pw_rank1", "above_pw_top", "below_pw_top", "mean_k_two", "mean_k_one",
                  "mean_att_two", "mean_attnext_two", "mean_att_one", "mean_attnext_one",
                  "mean_rank_v", "min_rank_v", "mean_eta")]), row.names = FALSE)

cat("\n== Reference band relative to the true null distribution (1 = exact) ==\n")
print(fmt(nul[, c("cell", "variant", paste0("ratio_med_r", RANKS), paste0("ratio_q975_r", RANKS),
                  paste0("ratio_env1_r", RANKS))]), row.names = FALSE)

cat("\n== Power: misspecified cells (one omitted residual covariance of 0.10, N = 500) ==\n")
mis <- summ[summ$misspec, ]
print(fmt(mis[, c("cell", "variant", "usable", "rej_rank1", "ideal_rank1", "rej_two", "rej_two_cons", "ideal_two",
                  "rej_one", "rej_one_cons", "ideal_one", "above_pw_rank1")]), row.names = FALSE)
lev <- vapply(truth[!g$misspec[match(names(truth), g$id)]], function(t) t$env1_level, 0)
cat("\nattained level of the one-sided envelope built from the observed true-model curves (ratio_env1 reference): range",
    paste(round(range(lev), 3), collapse = " to "), "\n")

utils::write.csv(summ, file.path(res_dir, "summary.csv"), row.names = FALSE)
utils::write.csv(pooled, file.path(res_dir, "pooled.csv"), row.names = FALSE)
cat("\nwritten:", file.path(res_dir, "summary.csv"), "and pooled.csv\n")
