# Observed and simulated curves of every dataset (README.md). From the repository root:
#   Rscript dev/simulations/item-fit-plot-band/run.R <cells> <datasets> <workers>
# <cells> is a regular expression for the names of the cells, e.g. _cont_ or _ord_N300_correct.
# Writes results/curves_<cell>.rds (not tracked).
args <- commandArgs(TRUE)
dir  <- "dev/simulations/item-fit-plot-band"
source("dev/simulations/item-fit-reference/common.R")
cells <- fi_cells()
ids   <- grep(args[1], paste0("one06_", c("cont", "cont", "ord", "ord"), "_N300_",
                              c("correct", "quadratic")), value = TRUE)
cl <- fi_cluster(as.integer(args[3]))      # the workers load the code of the working tree
invisible(parallel::clusterCall(cl, function(file) {
  e <- new.env(parent = asNamespace("lavDiag"))
  sys.source(file, envir = e)
  assign("band", e, envir = globalenv())
  NULL
}, file.path(dir, "curves.R")))
for (id in ids) {
  start <- Sys.time()
  cell  <- cells[cells$id == id, ]
  out <- parallel::parLapplyLB(cl, seq_len(as.integer(args[2])), function(r, cell) {
    set.seed(9e6 + 1000 * cell$idx + r)
    fit <- fi_try_fit(fi_generate(cell)$data, cell)
    if (fit$status == "ok") band$band_curves(fit$fit)
  }, cell = cell, chunk.size = 1)
  saveRDS(out, file.path(dir, "results", paste0("curves_", id, ".rds")))
  cat(id, length(out), "datasets,", round(difftime(Sys.time(), start, units = "secs")), "s\n")
}
parallel::stopCluster(cl)
