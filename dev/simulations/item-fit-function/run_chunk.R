# Computes the datasets SIM_FROM to SIM_TO of the cell SIM_CELL with SIM_WORKERS processes and writes them to
# <SIM_OUT>/chunks/<cell>_<from>-<to>.rds, in the directory of the study or in SIM_ROOT.
#
#   SIM_CELL=b_steep2_N300 SIM_FROM=1 SIM_TO=20 SIM_WORKERS=4 Rscript dev/simulations/item-fit-function/run_chunk.R

source(file.path("dev", "simulations", "item-fit-function", "common.R"))

cell  <- iff_cell(Sys.getenv("SIM_CELL"))
from  <- fs_env_int("SIM_FROM")
to    <- fs_env_int("SIM_TO")
tasks <- expand.grid(cond = iff_conds(cell)$cond, dataset = from:to, stringsAsFactors = FALSE)
t0    <- Sys.time()
cl    <- fc_cluster(min(fs_env_int("SIM_WORKERS", 1L), nrow(tasks)), package = TRUE)
datasets <- tryCatch({
  parallel::clusterCall(cl, sys.source, file.path(IFF_DIR, "common.R"), envir = globalenv())
  parallel::clusterApplyLB(cl, seq_len(nrow(tasks)), function(i, cell, tasks) {
    iff_dataset(cell, tasks$cond[i], tasks$dataset[i])
  }, cell = cell, tasks = tasks)
}, finally = parallel::stopCluster(cl))

dir.create(file.path(iff_out_dir(), "chunks"), showWarnings = FALSE, recursive = TRUE)
label <- sprintf("%s_%04d-%04d", cell$id, from, to)
saveRDS(list(cell = cell, versions = c(fc_versions(TRUE), study = fc_md5(file.path(IFF_DIR, "common.R"))),
             platform = list(R = R.version.string, os = paste(Sys.info()[c("sysname", "release")], collapse = " "),
                             lavaan_ref = Sys.getenv("SIM_LAVAAN_REF")),
             datasets = datasets), file.path(iff_out_dir(), "chunks", paste0(label, ".rds")))
status <- vapply(datasets, `[[`, "", "status")
message(sprintf("%s: %d datasets, %.1f min", label, length(status), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
print(table(status))
if (!any(status == "ok")) stop("No dataset of this cell could be analysed.", call. = FALSE)
