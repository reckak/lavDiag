# Divides the cells into chunks for run_chunk.R and prints them as the matrix of a GitHub Actions
# job (.github/workflows/item-fit-study.yaml): {"include":[{"cell":"...","from":1,"to":100},...]}
#
#   SIM_CELLS=_ord_ SIM_PLAN=table Rscript dev/simulations/item-fit-reference/chunk_plan.R
#
# Settings, all from environment variables:
#   SIM_CELLS            regular expression: only the cells whose id matches it
#   SIM_DATASETS         datasets per cell with the correct model (default 300)
#   SIM_DATASETS_MISFIT  datasets per cell with a misfitting item (default 150)
#   SIM_CHUNK            datasets per chunk (default 100)
#   SIM_PLAN=table       print a table to read instead of JSON
#   SIM_OUT              only checked, so that a wrong name is noticed before the jobs start
#
# Needs base R only: neither lavDiag nor lavaan is loaded.

source(file.path("dev", "simulations", "item-fit-reference", "common.R"))

MAX_JOBS <- 256L                            # GitHub's limit for the jobs of one matrix
env_int <- function(name, default) {
  x <- suppressWarnings(as.integer(Sys.getenv(name, as.character(default))))
  if (is.na(x) || x < 1L) stop(name, " must be a positive whole number.", call. = FALSE)
  x
}
n_true   <- env_int("SIM_DATASETS", 300L)
n_misfit <- env_int("SIM_DATASETS_MISFIT", 150L)
chunk    <- env_int("SIM_CHUNK", 100L)
if (max(n_true, n_misfit) > 9999L) stop("A cell can have at most 9999 datasets.", call. = FALSE)
invisible(fi_out_dir())

cells <- fi_cells()
cells <- cells[grepl(Sys.getenv("SIM_CELLS", "."), cells$id), ]
if (!nrow(cells)) stop("SIM_CELLS matches no cell.", call. = FALSE)
plan <- do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
  n    <- if (cells$cond[i] == "correct") n_true else n_misfit
  from <- seq(1L, n, by = chunk)
  data.frame(cell = cells$id[i], from = from, to = pmin(from + chunk - 1L, n))
}))
if (nrow(plan) > MAX_JOBS) {
  stop("The plan has ", nrow(plan), " jobs, GitHub allows ", MAX_JOBS, " per matrix. Use a larger ",
       "SIM_CHUNK or fewer cells (SIM_CELLS).", call. = FALSE)
}

if (identical(Sys.getenv("SIM_PLAN"), "table")) {
  print(plan, row.names = FALSE, right = FALSE)
  cat(nrow(plan), "jobs,", sum(plan$to - plan$from + 1L), "datasets,", nrow(cells), "cells\n")
} else {
  # The ids hold only letters, digits and "_", so nothing has to be escaped
  cat('{"include":[', paste(sprintf('{"cell":"%s","from":%d,"to":%d}', plan$cell, plan$from, plan$to),
                            collapse = ","), "]}\n", sep = "")
}
