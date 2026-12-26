# Summary of step 1. Reads the .rds files of run_study.R and writes, next to them,
# summary.csv (one row per cell, reference, kind of scores and variant of the statistic) and
# datasets.csv (one row per cell: datasets analysed, reasons for those that were not, how many
# hold each reference, replicates drawn again with the reasons, mean seconds per step). Both have
# a column with the version of lavaan.
#   Rscript dev/simulations/item-fit-reference/summarise.R          results/
#   SIM_MODE=smoke Rscript dev/simulations/item-fit-reference/summarise.R   results_smoke/
# SIM_OUT names another directory, as in run_study.R.
#
# Columns of datasets.csv about the re-scoring of extreme ML scores (ordinal items; NA for
# continuous ones): rescored_share, share of the observed cases; rescore_failed_obs, datasets in
# which it failed for the observed data; rescore_failed_fixed, the same for the fixed reference
# (its replicates are scored together); rescore_failed_refit, replicates of the refit reference in
# which it failed. The last three must be 0.
#
# Columns of summary.csv. Rates are at the level 0.05, `*_se` are Monte Carlo standard
# errors over the datasets (a dataset is one observation, also for rates over its items).
#   reference     fixed (parameters of the observed fit) or refit; NA for `true`, which has none
#   scores        ml, pv (5 draws pooled), pv1 (first draw only), true (exact null only)
#   by            "pred", "score", or "both" where the two give identical values in a cell
#   method, n_bins, stat   variant of the statistic
#   n             datasets analysed that hold the reference (for `true`: datasets analysed)
#   reject        correct model: rejection rate per item, pooled over the items
#   holm_any      rate of datasets with at least one item rejected after Holm's correction;
#                 NA if R is so small that Holm's correction cannot reject
#   power         rejection rate of the misfitting item
#   others        rate at which the other items are rejected when one item misfits
#   power_exact   power for the misfitting item with the exact null distribution: critical
#                 value = 95% quantile of the observed statistic of the same item over the
#                 datasets with the correct model of the same design. The standard error
#                 leaves out the error of that quantile. NA without these datasets. It does
#                 not depend on the reference and uses all datasets analysed.
#   others_exact  the same for the other items
#   nonfinite     share of the values of this statistic in the observed datasets that are not
#                 finite (q1 when Var(y | scores) is 0 for a whole bin); they enter no rate
#   nonfinite_ref the same in the replicates, over all statistics; there such a value counts
#                 as at least as large as the observed one

source(file.path("dev", "simulations", "item-fit-reference", "common.R"))
options(width = 150)
out_dir <- fi_out_dir()
cells <- fi_cells()
cells <- cells[file.exists(file.path(out_dir, paste0(cells$id, ".rds"))), ]
if (!nrow(cells)) stop("No results in ", out_dir, ".", call. = FALSE)
v <- fi_variants()

read_cell <- function(id) {
  x  <- readRDS(file.path(out_dir, paste0(id, ".rds")))
  st <- vapply(x$datasets, `[[`, "", "status")
  ok <- lapply(x$datasets[st == "ok"], fi_upgrade)
  if (!length(ok)) return(NULL)
  dims <- c(dim(ok[[1L]]$obs), length(ok))
  # p-values per reference; NA for the datasets that do not hold it
  none <- array(NA_real_, c(dims[1L], 3L, dims[3L]))
  p <- lapply(stats::setNames(nm = FI_REFS), function(ref) {
    array(unlist(lapply(ok, function(d) if (is.null(d$p[[ref]])) none else d$p[[ref]])),
          c(dims[1L], 3L, dims[3:4]))
  })
  held <- vapply(FI_REFS, function(ref) vapply(ok, function(d) !is.null(d$p[[ref]]), NA), logical(length(ok)))
  held <- matrix(held, length(ok), dimnames = list(NULL, FI_REFS))
  list(cell = x$cell, R = x$R, lavaan = fi_cell_lavaan(x)$version, ok = ok, held = held, p = p,
       obs = array(unlist(lapply(ok, `[[`, "obs")), dims))          # items, kinds, variants, datasets
}
rate <- function(x) {                                               # x: one value per dataset
  x <- x[!is.na(x)]
  n <- length(x)
  if (!n) return(c(NA_real_, NA_real_))
  c(mean(x), if (n > 1L) stats::sd(x) / sqrt(n) else NA_real_)
}
per_dataset <- function(rejected) colMeans(rejected, na.rm = TRUE)  # items x datasets

summarise_cell <- function(x, null) {
  target  <- fi_structure(x$cell$model)$target
  others  <- setdiff(seq_len(x$cell$J), target)
  correct <- x$cell$cond == "correct"
  holm_ok <- 1 / (x$R + 1) <= FI_ALPHA / x$cell$J + 1e-9
  same_by <- identical(x$obs[, , v$by == "pred", ], x$obs[, , v$by == "score", ]) &&
    all(vapply(x$p, function(p) identical(p[, , v$by == "pred", ], p[, , v$by == "score", ]), NA))
  use  <- if (same_by) which(v$by == "pred") else seq_len(nrow(v))
  refs <- FI_REFS[colSums(x$held) > 0L]
  rows <- expand.grid(k = use, m = 1:3, ref = refs, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  rows <- rbind(rows, data.frame(k = use, m = 4L, ref = NA))
  stats <- t(mapply(function(k, m, ref) {
    na  <- c(NA_real_, NA_real_)
    res <- list(reject = na, holm_any = na, power = na, others = na, power_exact = na, others_exact = na)
    if (m <= 3L) {
      p   <- x$p[[ref]][, m, k, x$held[, ref], drop = FALSE]
      p   <- matrix(p, x$cell$J)
      rej <- p <= FI_ALPHA + 1e-9
      if (correct) res$reject <- rate(per_dataset(rej))
      if (holm_ok) {
        res$holm_any <- rate(apply(p, 2L, function(q) any(stats::p.adjust(q, "holm") <= FI_ALPHA + 1e-9)))
      }
      if (!correct) {
        res$power  <- rate(rej[target, ])
        res$others <- rate(per_dataset(rej[others, , drop = FALSE]))
      }
    }
    if (!correct && !is.null(null)) {
      crit <- apply(matrix(null$obs[, m, k, ], x$cell$J), 1L, stats::quantile,
                    probs = 1 - FI_ALPHA, names = FALSE, na.rm = TRUE)
      rej  <- matrix(x$obs[, m, k, ], x$cell$J) > crit
      res$power_exact  <- rate(rej[target, ])
      res$others_exact <- rate(per_dataset(rej[others, , drop = FALSE]))
    }
    c(unlist(res), mean(!is.finite(x$obs[, m, k, ])))
  }, rows$k, rows$m, rows$ref))
  nm <- c("reject", "holm_any", "power", "others", "power_exact", "others_exact")
  colnames(stats) <- c(rbind(nm, paste0(nm, "_se")), "nonfinite")
  n <- ifelse(is.na(rows$ref), length(x$ok), colSums(x$held)[rows$ref])
  nonfinite_ref <- mapply(function(m, ref) {
    if (is.na(ref)) return(NA_real_)
    sum(vapply(x$ok[x$held[, ref]], function(d) d$n_nonfinite[[ref]][[m]], 0L)) /
      (sum(x$held[, ref]) * x$R * x$cell$J * nrow(v))
  }, rows$m, rows$ref)
  data.frame(x$cell[c("id", "model", "J", "type", "N", "cond", "size")], R = x$R, lavaan = x$lavaan,
             reference = rows$ref, scores = FI_KINDS[rows$m], v[rows$k, ], n = n, round(stats, 5),
             nonfinite_ref = nonfinite_ref, row.names = NULL) |>
    transform(by = if (same_by) "both" else by)
}
overview <- function(id) {
  x   <- readRDS(file.path(out_dir, paste0(id, ".rds")))
  st  <- vapply(x$datasets, `[[`, "", "status")
  ok  <- lapply(x$datasets[st == "ok"], fi_upgrade)
  bad <- table(sub("^(fit error):.*", "\\1", st[st != "ok"]))
  avg <- function(f) if (length(ok)) round(mean(vapply(ok, f, 0), na.rm = TRUE), 2) else NA
  # mean over the datasets that have the step, i.e. hold the reference
  sec <- function(steps) avg(function(d) if (all(steps %in% names(d$sec))) sum(d$sec[steps]) else NA_real_)
  held <- function(ref) sum(vapply(ok, function(d) ref %in% names(d$p), NA))
  lost <- Reduce(`+`, lapply(ok, `[[`, "refit_redrawn")[vapply(ok, function(d) !is.null(d$refit_redrawn), NA)])
  lost <- lost[lost > 0L]
  resc <- function(what, count) {
    d <- Filter(function(d) !is.null(d$rescored[[what]]), ok)
    if (length(d)) sum(vapply(d, function(d) d$rescored[[what]][[count]], 0)) else NA
  }
  n_resc <- sum(vapply(ok, function(d) !is.null(d$rescored$obs), NA)) * x$cell$N
  data.frame(id = id, lavaan = fi_cell_lavaan(x)$version, R = x$R, datasets = length(st), analysed = length(ok),
             not_analysed = paste(sprintf("%s: %d", names(bad), bad), collapse = "; "),
             with_warnings = sum(vapply(ok, function(d) length(d$warnings) > 0L, NA)),
             fixed = held("fixed"), refit = held("refit"),
             fixed_redrawn = sum(vapply(ok, function(d) d$n_redrawn, 0L)),
             refit_redrawn = paste(sprintf("%s: %d", names(lost), lost), collapse = "; "),
             rescored_share = round(resc("obs", "cases") / n_resc, 4),
             rescore_failed_obs = resc("obs", "failed"), rescore_failed_fixed = resc("fixed", "failed"),
             rescore_failed_refit = resc("refit", "failed"),
             sec_per_dataset = avg(function(d) d$sec[["total"]]),
             sec_ml_scores = sec("ml_scores"), sec_pv_draws = sec("pv_draws"),
             sec_refit_fit = sec("refit_fit"), sec_refit_ml_scores = sec("refit_ml_scores"),
             sec_refit_pv_draws = sec("refit_pv_draws"),
             patterns_scored = avg(function(d) if (is.null(d$n_patterns)) NA_real_ else as.numeric(d$n_patterns)))
}

out <- do.call(rbind, lapply(split(cells, cells$design), function(d) {
  null <- if ("correct" %in% d$cond) read_cell(d$id[d$cond == "correct"])
  do.call(rbind, lapply(d$id, function(id) {
    x <- read_cell(id)
    if (!is.null(x)) summarise_cell(x, null)
  }))
}))
out <- out[order(match(out$id, cells$id)), ]
utils::write.csv(out, file.path(out_dir, "summary.csv"), row.names = FALSE)
data <- do.call(rbind, lapply(cells$id, overview))
utils::write.csv(data, file.path(out_dir, "datasets.csv"), row.names = FALSE)

print(data, row.names = FALSE)
show <- out[out$n_bins == "10" & out$method == "bins" & out$by != "score",
            c("id", "reference", "scores", "stat", "n", "reject", "holm_any", "power", "others", "power_exact")]
cat("\n10 bins (all variants in summary.csv):\n")
print(show, row.names = FALSE, digits = 3)
