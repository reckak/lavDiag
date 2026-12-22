# Normal-theory asymptotic reference (reference_fun_nt in method_asymptotic.R)
# over the continuous cells only; it does not apply to ordinal data.
# From the repository root:
#   Rscript dev/simulations/hopper-reference/run_asymptotic_nt.R [R_limit]
# With R_limit (smoke run) the results go to results_smoke/ instead of results/.
args <- commandArgs(trailingOnly = TRUE)
R_limit <- if (length(args) >= 1L) as.integer(args[[1]]) else NULL

STUDY_DIR <- normalizePath(file.path("dev", "simulations", "hopper-reference"))
source(file.path(STUDY_DIR, "common.R"))

g <- cells()
run_method(
  method_name = "asymptotic_nt",
  method_file = file.path(STUDY_DIR, "method_asymptotic.R"),
  fun_name    = "reference_fun_nt",
  workers     = 2L,
  cell_ids    = g$id[g$type != "ordinal"],
  R_limit     = R_limit,
  out_dir     = file.path(STUDY_DIR, if (is.null(R_limit)) "results" else "results_smoke")
)
