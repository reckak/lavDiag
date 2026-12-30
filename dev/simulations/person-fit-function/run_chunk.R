# Computes some datasets of one cell and writes them to one file; summarise.R reads the chunks.
#
#   SIM_CELL=c10_complex_ord5 SIM_FROM=1 SIM_TO=100 SIM_WORKERS=4 \
#     Rscript dev/simulations/person-fit-function/run_chunk.R
#
# Settings, all from environment variables:
#   SIM_CELL         id of the cell, exactly as in fp_cells()
#   SIM_FROM, SIM_TO first and last dataset, both included
#   SIM_WORKERS      worker processes (default 1); no more than parallelly::availableCores() are started
#   SIM_OUT          name of the results directory (default results)
#   SIM_ROOT         directory that holds it (default: the one of the study), for trials outside the repository
#   SIM_LAVAAN_REF   where lavaan was installed from; only recorded in the chunk
#
# Output: <SIM_OUT>/chunks/<cell>_<from>-<to>.rds, a list of `cell`, `versions` (lavaan, mgcv, lavDiag, MD5 sum of the
# code), `platform`, `from`, `to` and `datasets` (results of fp_dataset()). The file is written once, at the end: a chunk
# that is stopped has to be computed again. A chunk that already exists with the same settings is left as it is.
# Seeds belong to datasets, so the results do not depend on how a cell is divided.

source(file.path("dev", "simulations", "person-fit-function", "common.R"))

workers <- fp_env_int("SIM_WORKERS", 1L)
from    <- fp_env_int("SIM_FROM")
to      <- fp_env_int("SIM_TO")
cells <- fp_cells()
cell  <- cells[cells$id == Sys.getenv("SIM_CELL"), ]
if (nrow(cell) != 1L) {
  stop("SIM_CELL is not the id of a cell: '", Sys.getenv("SIM_CELL"), "'. The ids are listed by ",
       "SIM_PLAN=table with chunk_plan.R.", call. = FALSE)
}
if (from > to || to > FP_DATASETS) {
  stop("SIM_FROM and SIM_TO must satisfy SIM_FROM <= SIM_TO <= ", FP_DATASETS, ".", call. = FALSE)
}

chunk <- list(cell = cell, versions = fp_versions(),
              platform = list(R = R.version.string, os = paste(Sys.info()[c("sysname", "release")], collapse = " "),
                              lavaan_ref = Sys.getenv("SIM_LAVAAN_REF")),
              from = from, to = to)
chunk_dir <- file.path(fp_out_dir(), "chunks")
dir.create(chunk_dir, showWarnings = FALSE, recursive = TRUE)
label <- sprintf("%s_%03d-%03d", cell$id, from, to)
file  <- file.path(chunk_dir, paste0(label, ".rds"))

if (file.exists(file)) {
  if (!identical(readRDS(file)[c("cell", "versions")], chunk[c("cell", "versions")])) {
    stop(file, " was computed with other settings (cell, lavaan, mgcv or code); move it away or use another ",
         "directory (SIM_OUT).", call. = FALSE)
  }
  message(label, ": already done with the same settings, nothing to do")
} else {
  t0 <- Sys.time()
  cl <- fp_cluster(min(workers, to - from + 1L))
  chunk$datasets <- tryCatch(
    parallel::clusterApplyLB(cl, from:to, function(dataset, cell) fp_dataset(cell, dataset), cell = cell),
    finally = parallel::stopCluster(cl)
  )
  tmp <- paste0(file, ".tmp")
  saveRDS(chunk, tmp)
  if (!file.rename(tmp, file)) stop("Cannot rename ", tmp, ".", call. = FALSE)

  ok <- vapply(chunk$datasets, `[[`, "", "status") == "ok"
  message(sprintf("%s: lavaan %s, mgcv %s, lavDiag %s, %d workers, %.1f s per dataset, %.1f min, %d of %d not analysed",
                  label, chunk$versions$lavaan, chunk$versions$mgcv, chunk$versions$lavDiag, length(cl),
                  mean(vapply(chunk$datasets, function(d) sum(d$sec), 0)),
                  as.numeric(difftime(Sys.time(), t0, units = "mins")), sum(!ok), length(ok)))
}
