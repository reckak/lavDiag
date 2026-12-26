# Do the results depend on the version of lavaan? Compares the cell one06_ord_N300_correct
# computed with lavaan 0.7-4 (results_cran/) and with the fork (results/), on the same machine.
#   Rscript dev/simulations/item-fit-reference/compare_lavaan.R
# Needs the .rds files of both directories, which are not tracked; nothing is simulated.
# Writes results_cran/compare_lavaan.csv (columns: fi_differences() in common.R; `a` is lavaan
# 0.7-4, `b` the fork).

source(file.path("dev", "simulations", "item-fit-reference", "common.R"))
options(width = 180)
id   <- "one06_ord_N300_correct"
read <- function(dir) {
  x <- readRDS(file.path(FI_DIR, dir, paste0(id, ".rds")))
  x$datasets <- x$datasets[order(vapply(x$datasets, `[[`, 0L, "rep"))]
  x
}
a <- read("results_cran")
b <- read("results")
stopifnot(a$R == b$R, a$lavaan$version != b$lavaan$version)
out <- data.frame(cell = id, lavaan_a = a$lavaan$version, lavaan_b = b$lavaan$version,
                  fi_differences(a$datasets, b$datasets, FI_REFS))
utils::write.csv(out, file.path(FI_DIR, "results_cran", "compare_lavaan.csv"), row.names = FALSE)
print(out[-(1:3)], row.names = FALSE)
