# Computes some datasets of one cell, for machines with a time limit (README.md, "Running on
# GitHub Actions"). merge_chunks.R puts the chunks together.
#
#   SIM_CELL=one06_ord_N300_correct SIM_FROM=1 SIM_TO=100 SIM_WORKERS=4 \
#     Rscript dev/simulations/item-fit-reference/run_chunk.R
#
# Settings, all from environment variables:
#   SIM_CELL         id of the cell, exactly as in fi_cells()
#   SIM_FROM, SIM_TO first and last dataset (`rep`), both included
#   SIM_WORKERS      worker processes (default 1); no more than parallelly::availableCores()
#                    are started
#   SIM_LAVAAN_REF   where lavaan was installed from, e.g. github::reckak/lavaan@<commit>; only
#                    recorded in the chunk
#   SIM_R, SIM_REFERENCE, SIM_ML, SIM_LAVAAN_LIB, SIM_OUT, SIM_MODE   as in run_study.R
#
# Output: <SIM_OUT>/chunks/<cell>_<from>-<to>.rds, a list of `cell`, `R`, `lavaan`, `ml`, `from`,
# `to`, `references`, `platform` and `datasets` (results of fi_one_dataset()). The file is written once,
# at the end: a chunk that is stopped has to be computed again. A chunk that already exists with
# the same settings is left as it is.
# Seeds belong to datasets, so the results do not depend on how a cell is divided.

source(file.path("dev", "simulations", "item-fit-reference", "common.R"))

env_int <- function(name, default = NA) {
  x <- suppressWarnings(as.integer(Sys.getenv(name, as.character(default))))
  if (is.na(x) || x < 1L) stop(name, " must be a positive whole number.", call. = FALSE)
  x
}
workers <- env_int("SIM_WORKERS", 1L)
from    <- env_int("SIM_FROM")
to      <- env_int("SIM_TO")
# fi_seed() keeps 10000 seeds per cell
if (from > to || to > 9999L) stop("SIM_FROM and SIM_TO must satisfy SIM_FROM <= SIM_TO <= 9999.", call. = FALSE)
refs    <- trimws(strsplit(Sys.getenv("SIM_REFERENCE", paste(FI_REFS, collapse = ",")), ",")[[1L]])
if (!length(refs) || !all(refs %in% FI_REFS)) {
  stop("SIM_REFERENCE must be one or both of: ", paste(FI_REFS, collapse = ","), ".", call. = FALSE)
}
refs    <- intersect(FI_REFS, refs)
ml      <- fi_ml()

cells <- fi_cells()
cell  <- cells[cells$id == Sys.getenv("SIM_CELL"), ]
if (nrow(cell) != 1L) {
  stop("SIM_CELL is not the id of a cell: '", Sys.getenv("SIM_CELL"), "'. The ids are listed by ",
       "SIM_PLAN=table with chunk_plan.R.", call. = FALSE)
}
R   <- if (nzchar(Sys.getenv("SIM_R"))) env_int("SIM_R") else fi_default_R(fi_units(cell))
lav <- fi_lavaan()
platform <- list(R = R.version.string, os = paste(Sys.info()[c("sysname", "release")], collapse = " "),
                 lavaan_ref = Sys.getenv("SIM_LAVAAN_REF"))

chunk_dir <- file.path(fi_out_dir(), "chunks")
dir.create(chunk_dir, showWarnings = FALSE, recursive = TRUE)
label <- sprintf("%s_%04d-%04d", cell$id, from, to)
file  <- file.path(chunk_dir, paste0(label, ".rds"))

if (file.exists(file)) {
  settings <- function(x) {
    list(size = x$cell$size, R = x$R, lavaan = x$lavaan$version, lavaan_ref = x$platform$lavaan_ref,
         references = x$references, ml = fi_cell_ml(x))
  }
  now <- settings(list(cell = cell, R = R, lavaan = lav, platform = platform, references = refs, ml = ml))
  if (!identical(settings(readRDS(file)), now)) {
    stop(file, " was computed with other settings (misfit size, R, lavaan, references or ML scores); move it ",
         "away or use another directory (SIM_OUT).", call. = FALSE)
  }
  message(label, ": already done with the same settings, nothing to do")
} else {
  cores <- as.integer(parallelly::availableCores())
  if (workers > cores) {
    message("SIM_WORKERS = ", workers, ", but only ", cores, " cores are available: using ", cores, ".")
    workers <- cores
  }
  t0 <- Sys.time()
  cl <- fi_cluster(workers)
  datasets <- parallel::clusterApplyLB(cl, from:to, function(rep, cell, R, refs, ml) {
    fi_one_dataset(cell, rep, R, references = refs, ml = ml)
  }, cell = cell, R = R, refs = refs, ml = ml)
  parallel::stopCluster(cl)

  tmp <- paste0(file, ".tmp")
  saveRDS(list(cell = cell, R = R, lavaan = lav, ml = ml, from = from, to = to, references = refs,
               platform = platform, datasets = datasets), tmp)
  if (!file.rename(tmp, file)) stop("Cannot rename ", tmp, ".", call. = FALSE)

  ok <- vapply(datasets, `[[`, "", "status") == "ok"
  message(sprintf("%s: datasets %d-%d, R = %d%s, lavaan %s, %d workers, %.1f s per dataset, %.1f min, %d not analysed",
                  cell$id, from, to, R, if (ml) "" else ", no ML scores", lav$version, workers,
                  mean(vapply(datasets[ok], function(d) d$sec[["total"]], 0)),
                  as.numeric(difftime(Sys.time(), t0, units = "mins")), sum(!ok)))
}
