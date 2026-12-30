# Computes some blocks of one cell and writes them to one file; summarise.R reads the chunks.
#
#   SIM_CELL=p1_one12_ord5 SIM_FROM=1 SIM_TO=20 SIM_WORKERS=6 Rscript dev/simulations/person-fit/run_chunk.R
#
# "Blocks" are the blocks of part 1 and the datasets of parts 2 to 4.
#
# Settings, all from environment variables:
#   SIM_CELL         id of the cell, exactly as in pf_cells()
#   SIM_FROM, SIM_TO first and last block, both included
#   SIM_WORKERS      worker processes (default 1); no more than parallelly::availableCores()
#                    are started
#   SIM_OUT          name of the results directory (default results)
#   SIM_LAVAAN_LIB   path of a library that holds another lavaan, for the main process and the workers
#   SIM_LAVAAN_REF   where lavaan was installed from; only recorded in the chunk
#   SIM_FEW          only for check.R and trials of part 1: persons per group and kind with the references `post`
#                    and `ctad`. Not set in the study, which uses the number in part1.R
#
# Output: <SIM_OUT>/chunks/<cell>_<from>-<to>.rds, a list of `cell`, `few`, `versions` (lavaan, mgcv, MD5 sum of the
# code), `platform`, `from`, `to` and `blocks` (results of pf_block(), pf_exact_cell() or pf_dataset()). The file is
# written once, at the end: a chunk that is stopped has to be computed again. A chunk that already exists with the same
# settings is left as it is. Seeds belong to blocks, so the results do not depend on how a cell is divided.

source(file.path("dev", "simulations", "person-fit", "common.R"))
for (f in PF_CODE[-1L]) source(f)

workers <- pf_env_int("SIM_WORKERS", 1L)
from    <- pf_env_int("SIM_FROM")
to      <- pf_env_int("SIM_TO")
cells <- pf_cells()
cell  <- cells[cells$id == Sys.getenv("SIM_CELL"), ]
if (nrow(cell) != 1L) {
  stop("SIM_CELL is not the id of a cell: '", Sys.getenv("SIM_CELL"), "'. The ids are listed by ",
       "SIM_PLAN=table with chunk_plan.R.", call. = FALSE)
}
if (from > to || to > cell$blocks) {
  stop("SIM_FROM and SIM_TO must satisfy SIM_FROM <= SIM_TO <= ", cell$blocks, " (blocks of ", cell$id, ").", call. = FALSE)
}

chunk <- list(
  cell = cell, few = PF_FEW, versions = pf_versions(),
  platform = list(R = R.version.string, os = paste(Sys.info()[c("sysname", "release")], collapse = " "),
                  lavaan_ref = Sys.getenv("SIM_LAVAAN_REF")),
  from = from, to = to
)
chunk_dir <- file.path(pf_out_dir(), "chunks")
dir.create(chunk_dir, showWarnings = FALSE, recursive = TRUE)
label <- sprintf("%s_%03d-%03d", cell$id, from, to)
file  <- file.path(chunk_dir, paste0(label, ".rds"))

if (file.exists(file)) {
  if (!identical(readRDS(file)[c("cell", "few", "versions")], chunk[c("cell", "few", "versions")])) {
    stop(file, " was computed with other settings (SIM_FEW, lavaan, mgcv or code); move it away ",
         "or use another directory (SIM_OUT).", call. = FALSE)
  }
  message(label, ": already done with the same settings, nothing to do")
} else {
  t0 <- Sys.time()
  cl <- pf_cluster(min(workers, to - from + 1L))
  chunk$blocks <- tryCatch(
    parallel::clusterApplyLB(cl, from:to, function(block, cell, few) {
      if (cell$part > 1L) return(pf_dataset(cell, block))
      if (cell$exact) pf_exact_cell(cell) else pf_block(cell, block, few)
    }, cell = cell, few = PF_FEW),
    finally = parallel::stopCluster(cl)
  )
  tmp <- paste0(file, ".tmp")
  saveRDS(chunk, tmp, compress = if (cell$part > 1L) "xz" else TRUE)       # the counts of parts 2 to 4: a third smaller
  if (!file.rename(tmp, file)) stop("Cannot rename ", tmp, ".", call. = FALSE)
  message(sprintf("%s: few = %d, lavaan %s, mgcv %s, %d workers, %.1f s per block, %.1f min", label, chunk$few,
                  chunk$versions$lavaan, chunk$versions$mgcv, length(cl),
                  mean(vapply(chunk$blocks, function(b) sum(b$sec), 0)), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
