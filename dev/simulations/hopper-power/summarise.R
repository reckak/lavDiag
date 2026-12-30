# Summary tables of the study "largest residual or envelope" (README.md in this directory).
#
# Usage, from the repository root:
#   Rscript dev/simulations/hopper-power/summarise.R <results-dir>
# Without an argument the directory is dev/simulations/hopper-power/<SIM_OUT> (GitHub Actions). Merges
# every .rds file that run.R wrote to <results-dir> or its subdirectory chunks/ and writes there
#   runs.csv    one row per cell: replicates by status, missing ones, improper solutions, time
#   level.csv   correct models, one row per cell and test
#   power.csv   misspecified models, one row per cell and test
#   paired.csv  misspecified models: the envelope of 15 minus every other test on the same datasets
#   ranks.csv   where the envelope of 15 is exceeded: ranks above the limit
# Columns: `reject` is the rejection rate at the nominal level .05 and `reject_adj` the rate with the
# critical p-value from the correct model with the same data and sample size (its 5 % quantile), which
# compares the tests at the same actual level. Columns that end in _se are Monte Carlo standard errors.
# Two rows per cell are rules and not tests of the study:
#   either     `max` or `env15` rejects, each at the level .05 (no correction for two tests)
#   either_2   the same, each at the level .025 (Bonferroni)
# Replicates that did not converge or ended in an error are counted in runs.csv and left out of the
# other tables; a missing chi-square statistic leaves the replicate out of the rows of that test.

source("dev/simulations/hopper-power/common.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0L) args <- hp_out_dir()
files <- list.files(c(args[1], file.path(args[1], "chunks")), pattern = "[.]rds$", full.names = TRUE)
if (length(files) == 0L) stop("No .rds files in ", args[1], call. = FALSE)
parts <- lapply(files, readRDS)
cells <- hp_cells()
id <- vapply(parts, function(x) x$cell$cell, "")
stopifnot(all(id %in% cells$cell))

merged <- lapply(stats::setNames(nm = intersect(cells$cell, id)), function(i) {
  x <- parts[id == i]
  design <- cells[cells$cell == i, ]
  for (p in x) {
    if (!isTRUE(all.equal(design, p$cell, check.attributes = FALSE))) {
      stop("The files of ", i, " do not have the design of common.R.", call. = FALSE)
    }
  }
  for (name in c("draws", "R", "lavaan")) {
    if (length(unique(vapply(x, function(p) as.character(p[[name]]), ""))) > 1L) {
      stop("The files of ", i, " differ in `", name, "`.", call. = FALSE)
    }
  }
  r <- do.call(rbind, lapply(x, `[[`, "results"))
  if (anyDuplicated(r$rep)) stop("Replicates of ", i, " occur twice.", call. = FALSE)
  ok <- r[r$status == "ok", ]
  # The replicates must be different datasets
  if (anyDuplicated(ok$max_r)) stop("Replicates of ", i, " have identical residuals.", call. = FALSE)
  two <- pmin(ok$max, ok$env15)
  ok$either   <- two
  ok$either_2 <- pmin(1, 2 * two)
  list(cell = design, all = r, ok = ok, seconds = sum(vapply(x, `[[`, 0, "seconds")), R = x[[1]]$R,
       lavaan = x[[1]]$lavaan, draws = x[[1]]$draws, finished = max(vapply(x, `[[`, "", "finished")))
})
tests <- c(hp_methods, "either", "either_2")

# p-values of the simulated tests are multiples of 1 / (draws + 1); the small constant absorbs
# rounding errors in the comparison with .05
reject <- function(p, crit = hp_alpha) p <= crit + 1e-9
rate <- function(x, name) {
  m <- mean(x)
  stats::setNames(data.frame(m, sqrt(m * (1 - m) / length(x))), c(name, paste0(name, "_se")))
}
design_cols <- c("cell", "scenario", "size", "model", "dist", "estimator", "n")

rows <- function(x, f) {
  do.call(rbind, lapply(tests, function(test) {
    p <- x$ok[[test]]
    if (all(is.na(p))) return(NULL)
    use <- !is.na(p)
    cbind(x$cell[design_cols], test = test, reps = sum(use), f(p[use], test, use), row.names = NULL)
  }))
}

is_null <- vapply(merged, function(x) x$cell$scenario == "null", NA)

runs <- do.call(rbind, lapply(merged, function(x) {
  s <- x$all$status
  data.frame(cell = x$cell$cell, reps = length(s),
             missing = length(setdiff(seq_len(hp_reps(x$cell)), x$all$rep)), ok = sum(s == "ok"),
             not_converged = sum(s == "not converged"), errors = sum(s == "error"),
             improper = sum(x$ok$improper), with_message = sum(nzchar(x$all$message)),
             # envelope whose p-value and limit disagree; must be 0
             env_disagree = sum(reject(x$ok$env15) != (x$ok$n_above > 0)),
             chisq_missing = sum(is.na(x$ok$chisq)), n_pairs = paste(unique(x$ok$n_pairs), collapse = "/"),
             rank = paste(range(x$ok$rank), collapse = "-"), draws = x$draws,
             seconds_per_rep = round(x$seconds / length(s), 2), R = x$R, lavaan = x$lavaan,
             finished = x$finished)
}))

level <- do.call(rbind, lapply(merged[is_null], rows, f = function(p, test, use) rate(reject(p), "reject")))

power <- do.call(rbind, lapply(merged[!is_null], function(x) {
  null <- merged[[paste("null", x$cell$model, x$cell$dist, x$cell$n, sep = "_")]]
  rows(x, function(p, test, use) {
    crit <- if (is.null(null)) NA else
      stats::quantile(null$ok[[test]], hp_alpha, type = 1, names = FALSE, na.rm = TRUE)
    cbind(rate(reject(p), "reject"), rate(reject(p, crit), "reject_adj")[1])
  })
}))

paired <- do.call(rbind, lapply(merged[!is_null], function(x) {
  rows(x, function(p, test, use) {
    env <- reject(x$ok$env15[use])
    d <- env - reject(p)
    data.frame(diff = mean(d), diff_se = stats::sd(d) / sqrt(length(d)), only_env15 = sum(d > 0),
               only_other = sum(d < 0))
  })
}))
paired <- paired[!paired$test %in% c("env15", "either", "either_2"), ]

# Among the datasets in which env15 rejects: share with the largest residual above the limit of the
# envelope, share in which `max` rejects too, mean number of ranks above the limit
ranks <- do.call(rbind, lapply(merged, function(x) {
  r <- x$ok[reject(x$ok$env15), ]
  data.frame(x$cell[design_cols], reps = nrow(x$ok), env15 = nrow(r),
             rank1_above = mean(r$first_above == 1L), max_rejects = mean(reject(r$max)),
             mean_first_above = mean(r$first_above), mean_n_above = mean(r$n_above), row.names = NULL)
}))

options(width = 200, max.print = 1e5)
write_table <- function(tab, name) {
  if (is.null(tab)) return(invisible(NULL))
  num <- vapply(tab, is.double, NA)
  tab[num] <- lapply(tab[num], function(v) ifelse(is.nan(v), NA, signif(v, 4)))
  utils::write.csv(tab, file.path(args[1], name), row.names = FALSE)
}
write_table(runs, "runs.csv")
write_table(level, "level.csv")
write_table(power, "power.csv")
write_table(paired, "paired.csv")
write_table(ranks, "ranks.csv")

wide <- function(tab, value) {
  m <- tapply(tab[[value]], list(factor(tab$cell, unique(tab$cell)), factor(tab$test, tests)), mean)
  print(round(m, 3), na.print = "")
}
print(runs[c("cell", "reps", "missing", "ok", "not_converged", "errors", "improper", "with_message",
             "env_disagree", "chisq_missing", "rank", "seconds_per_rep")], row.names = FALSE)
if (!is.null(level)) wide(level, "reject")
if (!is.null(power)) {
  wide(power, "reject")
  cat("\nWith critical values from the correct model:\n")
  wide(power, "reject_adj")
}
