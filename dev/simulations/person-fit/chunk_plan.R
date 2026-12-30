# Divides the cells into chunks for run_chunk.R and prints them as the matrix of a GitHub Actions
# job (.github/workflows/item-fit-study.yaml): {"include":[{"cell":"...","from":1,"to":20},...]}
#
#   SIM_CELLS=ord5 SIM_PLAN=table Rscript dev/simulations/person-fit/chunk_plan.R
#
# "Blocks" are the blocks of part 1 and the datasets of parts 2 to 4.
#
# Settings, all from environment variables:
#   SIM_CELLS       regular expression: only the cells whose id matches it (^p1_ for part 1, ^p[234]_ for the others)
#   SIM_DATASETS    at most so many blocks per cell (default 300, so that every cell gets its own number: in part 1 20
#                   or, for the exact cells, 1; in parts 2 to 4 300 or 100); a trial with fewer blocks needs the same
#                   setting in summarise.R
#   SIM_CHUNK       blocks per chunk (default 100); 300 makes one chunk of every cell
#   SIM_PLAN=table  print a table to read instead of JSON, also if GitHub does not allow so many jobs
#   SIM_OUT         only checked, so that a wrong name is noticed before the jobs start
# SIM_DATASETS_MISFIT, which the workflow sets for other studies, is ignored.
#
# Needs base R only.

source(file.path("dev", "simulations", "person-fit", "common.R"))

MAX_JOBS <- 256L                            # GitHub's limit for the jobs of one matrix
at_most  <- pf_env_int("SIM_DATASETS", 300L)
chunk    <- pf_env_int("SIM_CHUNK", 100L)
invisible(pf_out_dir())

cells <- pf_cells()
cells <- cells[grepl(Sys.getenv("SIM_CELLS", "."), cells$id), ]
if (!nrow(cells)) stop("SIM_CELLS matches no cell.", call. = FALSE)
plan <- do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
  n    <- min(cells$blocks[i], at_most)
  from <- seq(1L, n, by = chunk)
  data.frame(cell = cells$id[i], from = from, to = pmin(from + chunk - 1L, n))
}))
too_many <- if (nrow(plan) > MAX_JOBS) paste0("The plan has ", nrow(plan), " jobs, GitHub allows ", MAX_JOBS,
                                              " per matrix. Use a larger SIM_CHUNK or fewer cells (SIM_CELLS).")

if (identical(Sys.getenv("SIM_PLAN"), "table")) {
  print(plan, row.names = FALSE, right = FALSE)
  cat(nrow(plan), "jobs,", sum(plan$to - plan$from + 1L), "blocks,", nrow(cells), "cells\n")
  if (!is.null(too_many)) cat("NOTE:", too_many, "\n")
} else if (!is.null(too_many)) {
  stop(too_many, call. = FALSE)
} else {
  # The ids hold only letters, digits and "_", so nothing has to be escaped
  cat('{"include":[', paste(sprintf('{"cell":"%s","from":%d,"to":%d}', plan$cell, plan$from, plan$to),
                            collapse = ","), "]}\n", sep = "")
}
