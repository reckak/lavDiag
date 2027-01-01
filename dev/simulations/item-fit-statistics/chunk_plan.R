# Divides the cells into chunks for run_chunk.R and prints them as the matrix of a GitHub Actions job
# (.github/workflows/item-fit-study.yaml): {"include":[{"cell":"...","from":1,"to":1000},...]}
#
#   SIM_CELLS=^p1_ SIM_PLAN=table Rscript dev/simulations/item-fit-statistics/chunk_plan.R
#
# Settings, all from environment variables:
#   SIM_CELLS       regular expression: only the cells whose id matches it. The cells must belong to one part, ^p1_ or
#                   ^p2_, because the parts need another SIM_CHUNK
#   SIM_DATASETS    at most so many datasets per cell and condition (default 1000, i.e. all); a trial with fewer needs
#                   the same setting in summarise.R
#   SIM_CHUNK       datasets per chunk (default 1000 for part 1 and 100 for part 2). In part 1 a chunk holds the
#                   datasets from..to of every condition that has them
#   SIM_PLAN=table  print a table to read instead of JSON
#   SIM_OUT         only checked, so that a wrong name is noticed before the jobs start
# SIM_DATASETS_MISFIT, which the workflow sets for other studies, is ignored.
#
# Needs base R only.

source(file.path("dev", "simulations", "item-fit-statistics", "common.R"))

limit <- fs_env_int("SIM_DATASETS", 1000L)
invisible(fs_out_dir())

cells <- fs_cells()
cells <- cells[grepl(Sys.getenv("SIM_CELLS", "."), cells$id), ]
if (!nrow(cells)) stop("SIM_CELLS matches no cell.", call. = FALSE)
if (length(unique(cells$part)) > 1L) {
  stop("SIM_CELLS matches cells of both parts. Run them separately: ^p1_ and ^p2_.", call. = FALSE)
}
chunk <- fs_env_int("SIM_CHUNK", if (cells$part[1L] == 1L) 1000L else 100L)

plan <- do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
  n    <- fs_conds(cells[i, ], limit)
  from <- seq(1L, max(n), by = chunk)
  to   <- pmin(from + chunk - 1L, max(n))
  data.frame(cell = cells$id[i], from = from, to = to,
             datasets = vapply(seq_along(from), function(k) sum(pmax(pmin(n, to[k]) - from[k] + 1L, 0L)), 0))
}))
if (nrow(plan) > 256L) {
  stop("The plan has ", nrow(plan), " jobs, GitHub allows 256 per matrix. Use a larger SIM_CHUNK or fewer ",
       "cells (SIM_CELLS).", call. = FALSE)
}

if (identical(Sys.getenv("SIM_PLAN"), "table")) {
  print(plan, row.names = FALSE, right = FALSE)
  cat(nrow(plan), "jobs,", sum(plan$datasets), "datasets,", nrow(cells), "cells\n")
} else {
  # The ids hold only letters, digits and "_", so nothing has to be escaped
  cat('{"include":[', paste(sprintf('{"cell":"%s","from":%d,"to":%d}', plan$cell, plan$from, plan$to),
                            collapse = ","), "]}\n", sep = "")
}
