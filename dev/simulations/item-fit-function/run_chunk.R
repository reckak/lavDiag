# Computes some datasets of one cell and writes them to one file; summarise.R reads the files.
#
#   SIM_CELL=b_steep2_N300 SIM_FROM=1 SIM_TO=20 SIM_WORKERS=4 Rscript dev/simulations/item-fit-function/run_chunk.R
#
# Settings, all from environment variables:
#   SIM_CELL          id of the cell, as in iff_cells()
#   SIM_FROM, SIM_TO  first and last dataset, both included, of every condition of the cell
#   SIM_WORKERS       worker processes (default 1); no more than parallelly::availableCores() are started
#   SIM_OUT, SIM_ROOT name of the results directory (default results), and the directory that holds it (default: that of the
#                     study), for trials outside the repository
#   SIM_LAVAAN_REF    where lavaan was installed from; only recorded
#
# Output: <SIM_OUT>/chunks/<cell>_<from>-<to>.rds, a list of `cell`, `versions`, `platform` and `datasets` (results of
# iff_dataset()). Seeds belong to datasets, so the results do not depend on how a cell is divided.

source(file.path("dev", "simulations", "item-fit-function", "common.R"))

cell <- iff_cell(Sys.getenv("SIM_CELL"))
from <- fs_env_int("SIM_FROM")
to   <- fs_env_int("SIM_TO")
if (from > to || to > cell$n) stop("SIM_FROM and SIM_TO must satisfy SIM_FROM <= SIM_TO <= ", cell$n, ".", call. = FALSE)
tasks <- expand.grid(cond = iff_conds(cell)$cond, dataset = from:to, stringsAsFactors = FALSE)
chunk_dir <- file.path(iff_out_dir(), "chunks")
dir.create(chunk_dir, showWarnings = FALSE, recursive = TRUE)

t0 <- Sys.time()
cl <- fc_cluster(min(fs_env_int("SIM_WORKERS", 1L), nrow(tasks)), package = TRUE)     # with lavDiag of the working tree
datasets <- tryCatch({
  parallel::clusterCall(cl, sys.source, file.path(IFF_DIR, "common.R"), envir = globalenv())
  parallel::clusterApplyLB(cl, seq_len(nrow(tasks)), function(i, cell, tasks) {
    iff_dataset(cell, tasks$cond[i], tasks$dataset[i])
  }, cell = cell, tasks = tasks)
}, finally = parallel::stopCluster(cl))

label <- sprintf("%s_%04d-%04d", cell$id, from, to)
saveRDS(list(cell = cell, versions = c(fc_versions(TRUE), study = fc_md5(file.path(IFF_DIR, "common.R"))),
             platform = list(R = R.version.string, os = paste(Sys.info()[c("sysname", "release")], collapse = " "),
                             lavaan_ref = Sys.getenv("SIM_LAVAAN_REF")),
             datasets = datasets), file.path(chunk_dir, paste0(label, ".rds")))
status <- vapply(datasets, `[[`, "", "status")
message(sprintf("%s: %d datasets, %.1f min", label, length(status), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
print(table(status))
if (!any(status == "ok")) stop("No dataset of this chunk could be analysed.", call. = FALSE)
