# Computes one chunk of a cell on GitHub Actions: divides it among SIM_WORKERS processes of run.R.
#
#   SIM_CELL=null_one10_ord_500 SIM_FROM=1 SIM_TO=8 SIM_WORKERS=2 SIM_OUT=results_x_smoke \
#     Rscript dev/simulations/hopper-power/run_chunk.R
#
# Output: dev/simulations/hopper-power/<SIM_OUT>/chunks/<cell>_<first replicate>.rds, one file per
# process. The results do not depend on the number of processes (seeds in common.R). Fails if one of the
# files is missing at the end or if more than 1 % of the replicates ended in an error. Fewer are printed
# here and counted in runs.csv.

source("dev/simulations/hopper-power/common.R")

cell    <- Sys.getenv("SIM_CELL")
from    <- hp_env_int("SIM_FROM", 1L)
to      <- hp_env_int("SIM_TO", 1L)
workers <- min(hp_env_int("SIM_WORKERS", 1L), parallelly::availableCores(), to - from + 1L)
dir     <- file.path(hp_out_dir(), "chunks")
dir.create(dir, recursive = TRUE, showWarnings = FALSE)
if (to < from || !cell %in% hp_cells()$cell) stop("Unknown cell or empty range.", call. = FALSE)

reps  <- split(from:to, sort(rep_len(seq_len(workers), to - from + 1L)))
first <- vapply(reps, min, 0L)
last  <- vapply(reps, max, 0L)
cl <- parallel::makeCluster(workers)
invisible(parallel::clusterMap(cl, function(first, last, cell, dir, rscript) {
  system2(rscript, c("dev/simulations/hopper-power/run.R", cell, first, last, dir),
          stdout = TRUE, stderr = TRUE)
}, first, last, MoreArgs = list(cell = cell, dir = dir, rscript = file.path(R.home("bin"), "Rscript"))) |>
  lapply(writeLines))
parallel::stopCluster(cl)

files <- file.path(dir, paste0(cell, "_", first, ".rds"))
if (!all(file.exists(files))) stop("Missing results: ", toString(files[!file.exists(files)]), call. = FALSE)
status <- unlist(lapply(files, function(f) readRDS(f)$results$status))
print(table(status))
if (any(status == "error")) {
  print(unique(unlist(lapply(files, function(f) with(readRDS(f)$results, message[status == "error"])))))
  if (mean(status == "error") > 0.01) stop("Too many errors.", call. = FALSE)
}
