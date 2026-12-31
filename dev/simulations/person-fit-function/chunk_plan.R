# Divides the cells into chunks for run_chunk.R and prints them as the matrix of a GitHub Actions job
# (.github/workflows/item-fit-study.yaml): {"include":[{"cell":"...","from":1,"to":100},...]}
#
#   SIM_CELLS=mcar SIM_PLAN=table Rscript dev/simulations/person-fit-function/chunk_plan.R
#
# Settings, all from environment variables:
#   SIM_CELLS       regular expression: only the cells whose id matches it (default: all)
#   SIM_DATASETS    at most so many datasets per cell (default and largest number: 100); a trial with fewer needs
#                   the same setting in summarise.R
#   SIM_CHUNK       datasets per chunk (default 100, i.e. one job per cell)
#   SIM_PLAN=table  print a table to read instead of JSON
#   SIM_OUT         only checked, so that a wrong name is noticed before the jobs start
# SIM_DATASETS_MISFIT, which the workflow sets for other studies, is ignored.
#
# Needs base R only: neither lavDiag nor lavaan is loaded.

source(file.path("dev", "simulations", "person-fit-function", "common.R"))

n     <- min(FP_DATASETS, fp_env_int("SIM_DATASETS", FP_DATASETS))
chunk <- fp_env_int("SIM_CHUNK", 100L)
invisible(fp_out_dir())

cells <- fp_cells()
cells <- cells[grepl(Sys.getenv("SIM_CELLS", "."), cells$id), ]
if (!nrow(cells)) stop("SIM_CELLS matches no cell.", call. = FALSE)
from <- seq(1L, n, by = chunk)
plan <- data.frame(cell = rep(cells$id, each = length(from)), from = from, to = pmin(from + chunk - 1L, n))
if (nrow(plan) > 256L) {
  stop("The plan has ", nrow(plan), " jobs, GitHub allows 256 per matrix. Use a larger SIM_CHUNK or fewer ",
       "cells (SIM_CELLS).", call. = FALSE)
}

if (identical(Sys.getenv("SIM_PLAN"), "table")) {
  print(plan, row.names = FALSE, right = FALSE)
  cat(nrow(plan), "jobs,", sum(plan$to - plan$from + 1L), "datasets,", nrow(cells), "cells\n")
} else {
  # The ids hold only letters, digits and "_", so nothing has to be escaped
  cat('{"include":[', paste(sprintf('{"cell":"%s","from":%d,"to":%d}', plan$cell, plan$from, plan$to),
                            collapse = ","), "]}\n", sep = "")
}
