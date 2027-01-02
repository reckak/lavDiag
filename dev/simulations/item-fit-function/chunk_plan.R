# Lists the jobs of the study for GitHub Actions (.github/workflows/item-fit-study.yaml):
# {"include":[{"cell":"...","from":1,"to":400},...]}. Needs base R only.
#
#   SIM_CELLS=^b_ SIM_PLAN=table Rscript dev/simulations/item-fit-function/chunk_plan.R
#
# Settings, all from environment variables:
#   SIM_CELLS       regular expression for the ids of the cells (default: all)
#   SIM_DATASETS    at most so many datasets per condition (default 1000, i.e. all)
#   SIM_CHUNK       datasets per job, of every condition of the cell, or `auto` (default): one job per cell, and several for the
#                   cells that would take more than about an hour
#   SIM_PLAN=table  print a table to read instead of JSON
#   SIM_OUT         only checked, so that a wrong name is noticed before the jobs start
# SIM_DATASETS_MISFIT, which the workflow sets for other studies, is ignored.

source(file.path("dev", "simulations", "item-fit-function", "common.R"))

# Datasets per job with `auto`. a_C_one12_ord2v_N500 has 23 conditions
IFF_CHUNK <- c(a_C_one12_ord2v_N500 = 50L, b_long2_N1000 = 250L, b_long2_N5000 = 100L)

invisible(iff_out_dir())
limit <- fs_env_int("SIM_DATASETS", 1000L)
chunk <- Sys.getenv("SIM_CHUNK", "auto")
cells <- iff_cells()
cells <- cells[grepl(Sys.getenv("SIM_CELLS", "."), cells$id), ]
if (!nrow(cells)) stop("SIM_CELLS matches no cell.", call. = FALSE)

plan <- do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
  n    <- min(cells$n[i], limit)
  size <- if (chunk != "auto") fs_env_int("SIM_CHUNK") else if (cells$id[i] %in% names(IFF_CHUNK)) IFF_CHUNK[[cells$id[i]]] else n
  from <- seq(1L, n, by = size)
  data.frame(cell = cells$id[i], from = from, to = pmin(from + size - 1L, n))
}))
if (nrow(plan) > 256L) {
  stop("The plan has ", nrow(plan), " jobs, GitHub allows 256 per matrix. Use SIM_CHUNK = auto, a larger number or fewer ",
       "cells (SIM_CELLS).", call. = FALSE)
}
if (identical(Sys.getenv("SIM_PLAN"), "table")) {
  print(plan, row.names = FALSE, right = FALSE)
  cat(nrow(plan), "jobs,", nrow(cells), "cells\n")
} else {
  # The ids hold only letters, digits and "_", so nothing has to be escaped
  cat('{"include":[', paste(sprintf('{"cell":"%s","from":%d,"to":%d}', plan$cell, plan$from, plan$to), collapse = ","),
      "]}\n", sep = "")
}
