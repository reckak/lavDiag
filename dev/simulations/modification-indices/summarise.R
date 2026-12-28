# Summary tables of the study of modification_indices() (README.md in this directory).
#
# Usage, from the repository root:
#   Rscript dev/simulations/modification-indices/summarise.R <results-dir>
# Reads every .rds file that run.R wrote to <results-dir> and writes there
#   runs.csv    one row per cell: replicates by status, improper solutions, time, versions
#   level.csv   cells with a correct model, one row per cell and group
#   power.csv   cells with an omitted cross-loading, one row per cell
# Columns that end in _se are Monte Carlo standard errors. Replicates that did not converge or
# ended in an error are left out of level.csv and power.csv and counted in runs.csv.

alpha <- 0.05

# Mean over the replicates and its Monte Carlo standard error. The tests of one replicate depend
# on each other, so every measure is first computed per replicate.
mean_se <- function(x, name) {
  stats::setNames(data.frame(mean(x), stats::sd(x) / sqrt(length(x))), c(name, paste0(name, "_se")))
}

# Power of the test for a standardized misspecification `delta` (Saris et al., 2009, Eqs. 9-11),
# with the standard error of the EPC from the index that is given
power_at <- function(delta, index, epc, sepc) {
  se <- abs(epc) / sqrt(index) * abs(sepc / epc)
  stats::pchisq(stats::qchisq(1 - alpha, 1), 1, ncp = (delta / se)^2, lower.tail = FALSE)
}

summarise_run <- function(x) {
  s <- x$status
  data.frame(cell = x$cell$cell, reps = x$reps, ok = sum(s$status == "ok"),
             not_converged = sum(s$status == "not converged"), errors = sum(s$status == "error"),
             improper = sum(s$improper, na.rm = TRUE), with_message = sum(nzchar(s$message)),
             missing_p = sum(is.na(x$rows$p_value)), seconds = round(x$seconds),
             R = x$R, lavaan = x$lavaan, finished = x$finished)
}

summarise_level <- function(x) {
  rows <- x$rows
  if (is.null(rows$group)) rows$group <- "all"
  rows$p_unscaled <- stats::pchisq(rows$mi, 1, lower.tail = FALSE)
  one_group <- function(r) {
    per_rep <- function(f) vapply(split(r, r$rep), f, numeric(1))
    any_below <- function(p) as.numeric(any(p < alpha, na.rm = TRUE))
    cbind(
      data.frame(cell = x$cell$cell, group = r$group[1], reps = length(unique(r$rep)),
                 tests = mean(table(r$rep))),
      # share of the parameters with p < .05, uncorrected
      mean_se(per_rep(function(z) mean(z$p_value < alpha, na.rm = TRUE)), "per_test"),
      # share of the tables with at least one p < .05: uncorrected, Holm, BH
      mean_se(per_rep(function(z) any_below(z$p_value)), "fwer_none"),
      mean_se(per_rep(function(z) any_below(z$p_adjusted)), "fwer_holm"),
      mean_se(per_rep(function(z) any_below(stats::p.adjust(z$p_value, "BH"))), "any_bh"),
      # the same with the unscaled index; equal to the columns above for ML
      mean_se(per_rep(function(z) mean(z$p_unscaled < alpha, na.rm = TRUE)), "per_test_unscaled"),
      mean_se(per_rep(function(z) any_below(stats::p.adjust(z$p_unscaled, "holm"))),
              "fwer_holm_unscaled")
    )
  }
  do.call(rbind, lapply(split(rows, rows$group), one_group))
}

summarise_power <- function(x) {
  r <- x$rows[x$rows$lhs == "f1" & x$rows$op == "=~" & x$rows$rhs == "x5", ]
  index <- if (all(is.na(r$mi_scaled))) r$mi else r$mi_scaled
  at <- function(delta, index) power_at(delta, index, r$epc, r$sepc_all)
  # power_at() must be what the package computes
  stopifnot(isTRUE(all.equal(at(x$cell$cross, index), r$power, tolerance = 1e-8)))
  delta_mean <- mean(r$sepc_all)
  cbind(
    data.frame(cell = x$cell$cell, reps = nrow(r), cross_loading = x$cell$cross),
    mean_se(r$sepc_all, "sepc_all"),
    # rejection rate, uncorrected
    mean_se(as.numeric(r$p_value < alpha), "rejected"),
    # mean of the column `power`, with delta = the cross-loading of the population
    mean_se(r$power, "power"),
    # power with delta = the mean of sepc_all over the replicates (taken as known in the _se)
    mean_se(at(delta_mean, index), "power_at_mean_sepc"),
    # both from the unscaled index, as in lavaan::modindices(power = TRUE)
    mean_se(at(x$cell$cross, r$mi), "power_unscaled"),
    mean_se(at(delta_mean, r$mi), "power_unscaled_at_mean_sepc"),
    mean_se(as.numeric(stats::pchisq(r$mi, 1, lower.tail = FALSE) < alpha), "rejected_unscaled")
  )
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript summarise.R <results-dir>", call. = FALSE)
files <- list.files(args[1], pattern = "[.]rds$", full.names = TRUE)
if (length(files) == 0L) stop("No .rds files in ", args[1], call. = FALSE)
x <- lapply(files, readRDS)
# Files from before the renaming of four columns hold mi.scaled, sepc.lv, sepc.all and sepc.nox
x <- lapply(x, function(z) {
  names(z$rows) <- gsub(".", "_", names(z$rows), fixed = TRUE)
  z
})
study <- vapply(x, function(z) z$cell$study, character(1))

write_table <- function(parts, name) {
  if (length(parts) == 0L) return(invisible(NULL))
  tab <- do.call(rbind, parts)
  num <- vapply(tab, is.double, logical(1))
  tab[num] <- lapply(tab[num], signif, digits = 4)
  utils::write.csv(tab, file.path(args[1], name), row.names = FALSE)
  print(tab, row.names = FALSE)
}
options(width = 200)
write_table(lapply(x, summarise_run), "runs.csv")
write_table(lapply(x[study == "level"], summarise_level), "level.csv")
write_table(lapply(x[study == "power"], summarise_power), "power.csv")
