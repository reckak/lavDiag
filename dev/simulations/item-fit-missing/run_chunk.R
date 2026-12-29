# Computes some datasets of one cell and writes them to one file; merge_chunks.R puts the chunks
# together.
#
#   SIM_CELL=one06_ord_N300_mcar15_correct SIM_FROM=1 SIM_TO=100 SIM_WORKERS=4 \
#     Rscript dev/simulations/item-fit-missing/run_chunk.R
#
# Settings, all from environment variables:
#   SIM_CELL         id of the cell, exactly as in fm_cells()
#   SIM_FROM, SIM_TO first and last dataset (`rep`), both included
#   SIM_WORKERS      worker processes (default 1); no more than parallelly::availableCores()
#                    are started
#   SIM_OUT          name of the results directory (default results)
#   SIM_LAVAAN_REF   where lavaan was installed from; only recorded in the chunk
#   SIM_N_SIM        only for check.R and trials: `n_sim` of item_fit(). Not set in the study, which
#                    uses the default of the function
#
# Output: <SIM_OUT>/chunks/<cell>_<from>-<to>.rds, a list of `cell`, `n_sim` ("default" or the value of
# SIM_N_SIM), `versions` (lavaan, lavDiag, MD5 sum of the code), `platform`, `from`, `to` and `datasets`
# (results of fm_one_dataset()). The file is written once, at the end: a chunk that is stopped has to be
# computed again. A chunk that already exists with the same settings is left as it is.
# Seeds belong to datasets, so the results do not depend on how a cell is divided.

source(file.path("dev", "simulations", "item-fit-missing", "common.R"))

workers <- fm_env_int("SIM_WORKERS", 1L)
from    <- fm_env_int("SIM_FROM")
to      <- fm_env_int("SIM_TO")
n_sim   <- if (nzchar(Sys.getenv("SIM_N_SIM"))) fm_env_int("SIM_N_SIM")
# fm_seeds() keeps 10000 seeds per cell
if (from > to || to > 9999L) stop("SIM_FROM and SIM_TO must satisfy SIM_FROM <= SIM_TO <= 9999.", call. = FALSE)
cells <- fm_cells()
cell  <- cells[cells$id == Sys.getenv("SIM_CELL"), ]
if (nrow(cell) != 1L) {
  stop("SIM_CELL is not the id of a cell: '", Sys.getenv("SIM_CELL"), "'. The ids are listed by ",
       "SIM_PLAN=table with chunk_plan.R.", call. = FALSE)
}

chunk <- list(
  cell = cell, n_sim = if (is.null(n_sim)) "default" else n_sim, versions = fm_versions(),
  platform = list(R = R.version.string, os = paste(Sys.info()[c("sysname", "release")], collapse = " "),
                  lavaan_ref = Sys.getenv("SIM_LAVAAN_REF")),
  from = from, to = to
)
chunk_dir <- file.path(fm_out_dir(), "chunks")
dir.create(chunk_dir, showWarnings = FALSE, recursive = TRUE)
label <- sprintf("%s_%04d-%04d", cell$id, from, to)
file  <- file.path(chunk_dir, paste0(label, ".rds"))

if (file.exists(file)) {
  settings <- function(x) list(size = x$cell$size, n_sim = x$n_sim, versions = x$versions)
  if (!identical(settings(readRDS(file)), settings(chunk))) {
    stop(file, " was computed with other settings (misfit size, SIM_N_SIM, lavaan or code); move it away ",
         "or use another directory (SIM_OUT).", call. = FALSE)
  }
  message(label, ": already done with the same settings, nothing to do")
} else {
  t0 <- Sys.time()
  cl <- fm_cluster(workers)
  chunk$datasets <- tryCatch(
    parallel::clusterApplyLB(cl, from:to, function(rep, cell, n_sim) fm_one_dataset(cell, rep, n_sim),
                             cell = cell, n_sim = n_sim),
    finally = parallel::stopCluster(cl)
  )
  tmp <- paste0(file, ".tmp")
  saveRDS(chunk, tmp)
  if (!file.rename(tmp, file)) stop("Cannot rename ", tmp, ".", call. = FALSE)

  ok <- vapply(chunk$datasets, `[[`, "", "status") == "ok"
  message(sprintf("%s: n_sim = %s, lavaan %s, lavDiag %s, %d workers, %.1f s per dataset, %.1f min, %d of %d not analysed",
                  label, chunk$n_sim, chunk$versions$lavaan, chunk$versions$lavDiag, length(cl),
                  mean(vapply(chunk$datasets[ok], `[[`, 0, "sec")),
                  as.numeric(difftime(Sys.time(), t0, units = "mins")), sum(!ok), length(ok)))
}
