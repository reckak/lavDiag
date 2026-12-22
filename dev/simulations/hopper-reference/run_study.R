# Run one method over the whole design. From the repository root:
#   Rscript dev/simulations/hopper-reference/run_study.R <method> <workers> [fun_name] [R_limit]
#
#   method    name; the reference function is read from method_<method>.R
#   workers   number of parallel worker processes
#   fun_name  function in that file (default "reference_fun"); a different name
#             is stored as a separate method "<method>_<suffix>", where the
#             suffix is fun_name without the leading "reference_fun_"
#   R_limit   optional cap on replicates per cell; such smoke runs are written
#             to results_smoke/ instead of results/
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 2L)
method   <- args[[1]]
workers  <- as.integer(args[[2]])
fun_name <- if (length(args) >= 3L) args[[3]] else "reference_fun"
R_limit  <- if (length(args) >= 4L) as.integer(args[[4]]) else NULL

STUDY_DIR <- normalizePath(file.path("dev", "simulations", "hopper-reference"))
source(file.path(STUDY_DIR, "common.R"))

method_name <- if (identical(fun_name, "reference_fun")) {
  method
} else {
  paste0(method, "_", sub("^reference_fun_", "", fun_name))
}
run_method(
  method_name = method_name,
  method_file = file.path(STUDY_DIR, paste0("method_", method, ".R")),
  fun_name    = fun_name,
  workers     = workers,
  R_limit     = R_limit,
  out_dir     = file.path(STUDY_DIR, if (is.null(R_limit)) "results" else "results_smoke")
)
