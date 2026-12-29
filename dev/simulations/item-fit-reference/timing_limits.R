# Time per dataset in the cells added for other response formats and two groups, to choose the size
# of the jobs on GitHub (README.md, "Timings" and "Running on GitHub Actions").
#   SIM_LAVAAN_LIB=<library with the fork> SIM_WORKERS=6 \
#     Rscript dev/simulations/item-fit-reference/timing_limits.R           (25 minutes)
# As in the study: refit reference, default R, no ML scores (as with SIM_ML=0). Datasets 1 and 2 of
# cells with the correct model, one dataset per process, SIM_WORKERS processes at a time, so that
# the times are those of a run with that many workers. Two designs that ran on GitHub before are
# included, to compare this machine with those of GitHub (chunks.csv there; with ML scores).
# SIM_CELLS, a regular expression, restricts the cells. Writes results_timing/timing_limits.csv, one
# row per dataset:
#   seconds            all steps; seconds_fit, seconds_pv: fits and plausible values of the replicates
#   no_category        replicates drawn again because a category was absent, before the refit
#   refit_redrawn      replicates drawn again in the refit reference, with the reasons
#   status             "ok" or the reason why the dataset was not analysed (then the rest is NA)
# The statistics are not looked at and not stored.

source(file.path("dev", "simulations", "item-fit-reference", "common.R"))
workers <- as.integer(Sys.getenv("SIM_WORKERS", "1"))
cells <- fi_cells()
known <- c("one12_ord_N300", "one12_ord_N1000")
cells <- cells[(cells$idx > 52L | cells$design %in% known) & cells$cond == "correct", ]
cells <- cells[cells$model != "one04" | cells$type %in% c("ord2s", "ord5s"), ]
cells <- cells[grepl(Sys.getenv("SIM_CELLS", "."), cells$id), ]
cells$R <- fi_default_R(fi_units(cells))
# The slowest first, so that the processes end at about the same time
cells <- cells[order(-cells$R * cells$J * cells$N), ]
jobs  <- expand.grid(rep = 1:2, cell = seq_len(nrow(cells)))

log <- tempfile("timing_limits_", fileext = ".log")
message("Progress: ", log)
cl  <- fi_cluster(workers)
res <- parallel::clusterApplyLB(cl, seq_len(nrow(jobs)), function(i, jobs, cells, log) {
  cell <- cells[jobs$cell[i], ]
  d    <- fi_one_dataset(cell, jobs$rep[i], cell$R, references = "refit", ml = FALSE)
  ok   <- d$status == "ok"
  lost <- d$refit_redrawn[d$refit_redrawn > 0L]
  sec  <- function(step) if (ok) round(d$sec[[step]], 1) else NA_real_
  out  <- data.frame(design = cell$design, R = cell$R, rep = d$rep, status = d$status,
                     seconds = sec("total"), seconds_fit = sec("refit_fit"), seconds_pv = sec("refit_pv_draws"),
                     no_category = if (ok) d$n_redrawn else NA_integer_,
                     refit_redrawn = paste(sprintf("%s: %d", names(lost), lost), collapse = "; "))
  cat(format(Sys.time(), "%H:%M:%S"), cell$design, d$rep, d$status, out$seconds, "\n", file = log, append = TRUE)
  out
}, jobs = jobs, cells = cells, log = log)
parallel::stopCluster(cl)

out <- do.call(rbind, res)
out <- out[order(match(out$design, unique(fi_cells()$design)), out$rep), ]
out$workers <- workers
out$lavaan  <- fi_lavaan()$version
file <- if (nzchar(Sys.getenv("SIM_CELLS"))) "timing_limits_part.csv" else "timing_limits.csv"
utils::write.csv(out, file.path(FI_DIR, "results_timing", file), row.names = FALSE)
print(out, row.names = FALSE)
