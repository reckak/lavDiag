# Divides the cells into chunks for run_chunk.R and prints them as the matrix of a GitHub Actions
# job (.github/workflows/item-fit-study.yaml): {"include":[{"cell":"...","from":1,"to":500},...]}
#
#   SIM_CELLS=_ord_ SIM_PLAN=table Rscript dev/simulations/hopper-power/chunk_plan.R
#
# Settings, all from environment variables:
#   SIM_CELLS            regular expression: only the cells of hp_cells() whose name matches it
#   SIM_DATASETS         replicates per cell with the correct model (default 2000)
#   SIM_DATASETS_MISFIT  replicates per cell with a misspecified model (default 1000)
#   SIM_CHUNK            replicates per chunk (default 500)
#   SIM_PLAN=table       print a table to read instead of JSON
# Needs base R only.

source("dev/simulations/hopper-power/common.R")

max_jobs <- 256L # GitHub's limit for the jobs of one matrix
cells <- hp_cells()
cells <- cells[grepl(Sys.getenv("SIM_CELLS", "."), cells$cell), ]
if (!nrow(cells)) stop("SIM_CELLS matches no cell.", call. = FALSE)
n_null   <- hp_env_int("SIM_DATASETS", 2000L)
n_misfit <- hp_env_int("SIM_DATASETS_MISFIT", 1000L)
chunk    <- hp_env_int("SIM_CHUNK", 500L)
invisible(hp_out_dir())

plan <- do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
  n    <- if (cells$scenario[i] == "null") n_null else n_misfit
  from <- seq(1L, n, by = chunk)
  data.frame(cell = cells$cell[i], from = from, to = pmin(from + chunk - 1L, n))
}))
if (nrow(plan) > max_jobs) {
  stop("The plan has ", nrow(plan), " jobs, GitHub allows ", max_jobs, " per matrix. Use a larger ",
       "SIM_CHUNK or fewer cells (SIM_CELLS).", call. = FALSE)
}
if (identical(Sys.getenv("SIM_PLAN"), "table")) {
  print(plan, row.names = FALSE, right = FALSE)
  cat(nrow(plan), "jobs,", sum(plan$to - plan$from + 1L), "replicates,", nrow(cells), "cells\n")
} else {
  # The names hold only letters, digits and "_", so nothing has to be escaped
  cat('{"include":[', paste(sprintf('{"cell":"%s","from":%d,"to":%d}', plan$cell, plan$from, plan$to),
                            collapse = ","), "]}\n", sep = "")
}
