# Computes some datasets of one cell and writes them to one file; summarise.R reads the chunks.
#
#   SIM_CELL=C_one06_ord3v_N500 SIM_FROM=1 SIM_TO=100 SIM_WORKERS=4 \
#     Rscript dev/simulations/item-fit-confirm/run_chunk.R
#
# Settings, all from environment variables:
#   SIM_CELL         id of the cell, exactly as in fc_cells()
#   SIM_FROM, SIM_TO first and last dataset, both included, of every condition of the cell
#   SIM_WORKERS      worker processes (default 1); no more than parallelly::availableCores() are started
#   SIM_OUT          name of the results directory (default results; the study uses results_partA to results_partD)
#   SIM_ROOT         directory that holds it (default: the one of the study), for trials outside the repository
#   SIM_LAVAAN_REF   where lavaan was installed from; only recorded in the chunk
#
# Output: <SIM_OUT>/chunks/<cell>_<from>-<to>.rds, a list of `cell`, `versions` (fc_versions()), `platform`, `from`,
# `to` and `datasets` (results of fc_dataset()). The file is written once, at the end: a chunk that is stopped has to
# be computed again. A chunk that already exists with the same settings is left as it is. Seeds belong to datasets, so
# the results do not depend on how a cell is divided.

source(file.path("dev", "simulations", "item-fit-confirm", "common.R"))

workers <- fs_env_int("SIM_WORKERS", 1L)
from    <- fs_env_int("SIM_FROM")
to      <- fs_env_int("SIM_TO")
cells <- fc_cells()
cell  <- cells[cells$id == Sys.getenv("SIM_CELL"), ]
if (nrow(cell) != 1L) {
  stop("SIM_CELL is not the id of a cell: '", Sys.getenv("SIM_CELL"), "'. The ids are listed by ",
       "SIM_PLAN=table with chunk_plan.R.", call. = FALSE)
}
conds <- fc_conds(cell)
if (from > to || to > max(conds$n)) {
  stop("SIM_FROM and SIM_TO must satisfy SIM_FROM <= SIM_TO <= ", max(conds$n), ".", call. = FALSE)
}
tasks   <- expand.grid(cond = conds$cond, dataset = from:to, stringsAsFactors = FALSE)
package <- fc_needs_package(cell)

chunk <- list(cell = cell, versions = fc_versions(package),
              platform = list(R = R.version.string, os = paste(Sys.info()[c("sysname", "release")], collapse = " "),
                              lavaan_ref = Sys.getenv("SIM_LAVAAN_REF")),
              from = from, to = to)
chunk_dir <- file.path(fc_out_dir(), "chunks")
dir.create(chunk_dir, showWarnings = FALSE, recursive = TRUE)
label <- sprintf("%s_%04d-%04d", cell$id, from, to)
file  <- file.path(chunk_dir, paste0(label, ".rds"))

if (file.exists(file)) {
  if (!identical(readRDS(file)[c("cell", "versions")], chunk[c("cell", "versions")])) {
    stop(file, " was computed with other settings (cell, lavaan or code); move it away or use another directory ",
         "(SIM_OUT).", call. = FALSE)
  }
  message(label, ": already done with the same settings, nothing to do")
} else {
  t0 <- Sys.time()
  cl <- fc_cluster(min(workers, nrow(tasks)), package)
  chunk$datasets <- tryCatch(
    parallel::clusterApplyLB(cl, seq_len(nrow(tasks)), function(i, cell, tasks) {
      fc_dataset(cell, tasks$cond[i], tasks$dataset[i])
    }, cell = cell, tasks = tasks),
    finally = parallel::stopCluster(cl)
  )
  tmp <- paste0(file, ".tmp")
  saveRDS(chunk, tmp)
  if (!file.rename(tmp, file)) stop("Cannot rename ", tmp, ".", call. = FALSE)

  status <- vapply(chunk$datasets, `[[`, "", "status")
  message(sprintf("%s: lavaan %s, %d workers, %.2f s per dataset, %.1f min, %d of %d not analysed, %d of them errors",
                  label, chunk$versions$lavaan, length(cl), mean(vapply(chunk$datasets, `[[`, 0, "sec")),
                  as.numeric(difftime(Sys.time(), t0, units = "mins")), sum(status != "ok"), length(status),
                  sum(startsWith(status, "error: "))))
}
