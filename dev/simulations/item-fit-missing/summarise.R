# Summary of the merged cells (merge_chunks.R). Writes, next to them, summary.csv (one row per cell)
# and paired.csv (one row per base cell and kind of missingness). Needs base R only.
#
#   SIM_OUT=results_actions Rscript dev/simulations/item-fit-missing/summarise.R
#
# An item is rejected if `p_value` <= 0.05, after Holm's correction if `p_adjusted` < 0.05. The target
# is the last item; it is the misfitting one unless the model is correct. `*_se` are Monte Carlo
# standard errors over the datasets: a dataset is one observation, also for rates over its items. An item
# whose Q1 is not defined (NA) has no p-value and enters no rate.
#
# Columns of summary.csv after those that describe the cell:
#   n_sim           simulated datasets per call of item_fit()
#   lavaan          version
#   datasets        datasets requested
#   analysed        datasets analysed; all columns from `reject` on are over these
#   missing_category, fit_error, not_converged, improper_solution, item_fit_error
#                   datasets not analysed, by reason
#   reject          correct model: share of item tests that reject, over all items
#   holm_any        share of datasets with at least one item rejected after Holm's correction
#   power           misfitting item rejected
#   power_holm      misfitting item rejected after Holm's correction
#   others          the other items, when one item misfits: share of item tests that reject
#   rmsd_target, rmsd_others, q1_target, q1_others
#                   mean RMSD and Q1 (finite values) of the target and of the other items
#   q1_na, q1_inf   share of the observed values of Q1 that are NA, and that are infinite
#   redrawn_*       mean number of simulated datasets that item_fit() drew again, by reason
#   nonfinite_ref   mean number of simulated values of Q1 that are not finite
#   share_missing   mean share of the cells that are missing, over all items
#   cases_used      mean number of cases used by lavaan (cases without any observed item are dropped)
#   fit_warnings, item_fit_warnings   datasets with a warning of lavaan or of item_fit()
#   sec             mean seconds per dataset
#
# Columns of paired.csv after those that describe the base cell and the kind of missingness. The
# datasets are those analysed both with complete data (`none`) and with this kind of missingness:
#   measure         reject (correct model) or power (one item misfits), as in summary.csv
#   n               pairs of datasets that enter `diff`
#   rate_none, rate_missing, diff, diff_se
#                   the rates over these pairs, their difference (missing minus none) and its standard
#                   error, the SD of the differences within the pairs / sqrt(n)
#   target_both, target_none_only, target_missing_only, target_neither
#                   pairs in which the target item is rejected with both, only with complete, only with
#                   incomplete, and with neither data (without pairs in which it has no p-value)

source(file.path("dev", "simulations", "item-fit-missing", "common.R"))
options(width = 150)
out_dir <- fm_out_dir()
cells <- fm_cells()
cells <- cells[file.exists(file.path(out_dir, paste0(cells$id, ".rds"))), ]
if (!nrow(cells)) stop("No results in ", out_dir, ".", call. = FALSE)

rate <- function(x) {                                    # x: one value per dataset
  x <- x[!is.na(x)]
  n <- length(x)
  if (!n) return(c(NA_real_, NA_real_))
  c(mean(x), if (n > 1L) stats::sd(x) / sqrt(n) else NA_real_)
}
average <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
item_mean <- function(rejected) {                        # items x datasets; NA if no item has a value
  x <- colMeans(rejected, na.rm = TRUE)
  x[is.nan(x)] <- NA_real_
  x
}

read_cell <- function(id) {
  x  <- readRDS(file.path(out_dir, paste0(id, ".rds")))
  ok <- Filter(function(d) d$status == "ok", x$datasets)
  J  <- x$cell$J
  col <- function(k) matrix(vapply(ok, function(d) as.numeric(d$items[[k]]), numeric(J)), J)
  list(cell = x$cell, versions = x$versions, all = x$datasets, ok = ok, rep = vapply(ok, `[[`, 0L, "rep"),
       rmsd = col("rmsd"), q1 = col("q1"), reject = col("p_value") <= FM_ALPHA + 1e-9,
       holm = col("p_adjusted") < FM_ALPHA)
}
results <- lapply(stats::setNames(nm = cells$id), read_cell)

summarise_cell <- function(x) {
  ok      <- x$ok
  J       <- x$cell$J
  others  <- seq_len(J - 1L)                             # the target is item J
  correct <- x$cell$cond == "correct"
  none    <- c(NA_real_, NA_real_)
  rates <- list(
    reject     = if (correct) rate(item_mean(x$reject)) else none,
    holm_any   = rate(apply(x$holm, 2L, function(h) if (all(is.na(h))) NA else any(h, na.rm = TRUE))),
    power      = if (correct) none else rate(x$reject[J, ]),
    power_holm = if (correct) none else rate(x$holm[J, ]),
    others     = if (correct) none else rate(item_mean(x$reject[others, , drop = FALSE]))
  )
  rates <- unlist(lapply(names(rates), function(k) stats::setNames(rates[[k]], c(k, paste0(k, "_se")))))
  reason  <- vapply(x$all, `[[`, "", "reason")
  lost    <- vapply(FM_REASONS, function(r) sum(reason %in% r), 0L)
  names(lost) <- gsub(" ", "_", FM_REASONS)
  per     <- function(k) average(vapply(ok, function(d) as.numeric(d[[k]]), 0))
  redrawn <- if (length(ok)) Reduce(`+`, lapply(ok, `[[`, "redrawn")) / length(ok)
  redrawn <- vapply(FM_REASONS[1:4], function(r) if (is.null(redrawn)) NA_real_ else redrawn[[r]], 0)
  names(redrawn) <- paste0("redrawn_", gsub(" ", "_", FM_REASONS[1:4]))
  n_sim   <- unique(vapply(ok, `[[`, 0L, "n_sim"))
  if (length(n_sim) > 1L) stop(x$cell$id, ": datasets with different n_sim.", call. = FALSE)
  warned  <- function(k) sum(vapply(x$all, function(d) length(d[[k]]) > 0L, NA))
  out <- c(rates,
           rmsd_target = average(x$rmsd[J, ]), rmsd_others = average(x$rmsd[others, ]),
           q1_target = average(x$q1[J, ]), q1_others = average(x$q1[others, ]),
           q1_na = if (length(ok)) mean(is.na(x$q1)) else NA_real_,
           q1_inf = if (length(ok)) mean(is.infinite(x$q1)) else NA_real_,
           redrawn, nonfinite_ref = per("n_nonfinite"), share_missing = per("share_missing"),
           cases_used = per("cases_used"))
  data.frame(x$cell[c("id", "model", "J", "type", "N", "missing", "cond", "size")],
             n_sim = if (length(n_sim)) n_sim else NA_integer_, lavaan = x$versions$lavaan,
             datasets = length(x$all), analysed = length(ok), as.list(lost), as.list(round(out, 5)),
             fit_warnings = warned("fit_warnings"), item_fit_warnings = warned("warnings"),
             sec = round(per("sec"), 2), row.names = NULL)
}

compare <- function(x, none) {
  J   <- x$cell$J
  rep <- intersect(none$rep, x$rep)
  a   <- none$reject[, match(rep, none$rep), drop = FALSE]
  b   <- x$reject[, match(rep, x$rep), drop = FALSE]
  correct <- x$cell$cond == "correct"
  one <- function(r) if (correct) item_mean(r) else r[J, ]
  use <- !is.na(one(a)) & !is.na(one(b))
  d   <- rate((one(b) - one(a))[use])
  both <- !is.na(a[J, ]) & !is.na(b[J, ])
  t_a <- a[J, both]
  t_b <- b[J, both]
  data.frame(x$cell[c("base", "model", "J", "type", "N", "cond", "missing")],
             measure = if (correct) "reject" else "power", n = sum(use),
             rate_none = round(rate(one(a)[use])[1L], 5), rate_missing = round(rate(one(b)[use])[1L], 5),
             diff = round(d[1L], 5), diff_se = round(d[2L], 5),
             target_both = sum(t_a & t_b), target_none_only = sum(t_a & !t_b),
             target_missing_only = sum(!t_a & t_b), target_neither = sum(!t_a & !t_b), row.names = NULL)
}

out <- do.call(rbind, lapply(unname(results), summarise_cell))
utils::write.csv(out, file.path(out_dir, "summary.csv"), row.names = FALSE)

pairs <- lapply(unname(results), function(x) {
  none <- cells$id[cells$base == x$cell$base & cells$missing == "none"]
  if (x$cell$missing != "none" && length(none)) compare(x, results[[none]])
})
pairs <- do.call(rbind, pairs)
if (is.null(pairs)) {
  message("No base cell with both `none` and another kind of missingness: paired.csv is not written.")
  unlink(file.path(out_dir, "paired.csv"))
} else {
  utils::write.csv(pairs, file.path(out_dir, "paired.csv"), row.names = FALSE)
}

show <- c("id", "n_sim", "datasets", "analysed", "reject", "reject_se", "holm_any", "power", "power_se",
          "power_holm", "others", "q1_na", "share_missing", "sec")
print(out[show], row.names = FALSE, digits = 3)
if (!is.null(pairs)) {
  cat("\nDifferences from complete data, over the datasets analysed in both:\n")
  print(pairs[setdiff(names(pairs), c("model", "J", "type", "N", "cond"))], row.names = FALSE, digits = 3)
}
