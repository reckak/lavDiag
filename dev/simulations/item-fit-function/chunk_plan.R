# Lists the jobs of the study for GitHub Actions (.github/workflows/item-fit-study.yaml), one per cell:
# {"include":[{"cell":"...","from":1,"to":400},...]}. Needs base R only.
#
#   SIM_CELLS=^b_ SIM_PLAN=table Rscript dev/simulations/item-fit-function/chunk_plan.R
#
# SIM_CELLS: regular expression for the ids of the cells (default: all). SIM_DATASETS: at most so many datasets per condition.
# SIM_PLAN=table prints a table to read. SIM_CHUNK and SIM_DATASETS_MISFIT, which the workflow sets, are ignored.

source(file.path("dev", "simulations", "item-fit-function", "common.R"))

cells <- iff_cells()
cells <- cells[grepl(Sys.getenv("SIM_CELLS", "."), cells$id), ]
if (!nrow(cells)) stop("SIM_CELLS matches no cell.", call. = FALSE)
plan <- data.frame(cell = cells$id, from = 1L, to = pmin(cells$n, fs_env_int("SIM_DATASETS", 1000L)))
if (identical(Sys.getenv("SIM_PLAN"), "table")) {
  print(plan, row.names = FALSE, right = FALSE)
} else {
  cat('{"include":[', paste(sprintf('{"cell":"%s","from":%d,"to":%d}', plan$cell, plan$from, plan$to), collapse = ","),
      "]}\n", sep = "")
}
