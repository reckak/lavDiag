# Runner of the study "largest residual or envelope" (README.md in this directory; the code of the
# study is in common.R).
#
# Usage, from the repository root, one R process per task:
#   Rscript dev/simulations/hopper-power/run.R <cell> <first> <last> <results-dir>
# runs the replicates <first> to <last> of a cell of hp_cells(). Without arguments the script prints
# the tasks "<cell> <first> <last>" of the full study, one per line, slow ones first.
#
# The seeds depend on the cell and the replicate only, so the split into tasks does not change the
# results. Output: <results-dir>/<cell>_<first>.rds, a list with
#   cell     the row of hp_cells()
#   results  data frame, one row per replicate: rep, status ("ok", "not converged" or "error"),
#            improper (lavaan's check of the solution failed), the p-values of hp_methods, n_above and
#            first_above (ranks above the limit of env15), max_r (largest |r|), n_pairs, rank (of the
#            covariance matrix of the residuals), message
#   first, last, draws, seconds, R, lavaan, finished
# An existing file is not overwritten: the task is skipped with a message, so that a run that was
# stopped can be continued with the same command.

source("dev/simulations/hopper-power/common.R")

# Tasks of about three to five minutes; `cost` is a rough number of seconds per replicate
hp_tasks <- function() {
  cells <- hp_cells()
  tasks <- do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
    x <- cells[i, ]
    cost <- if (x$model == "three30") c(normal = 3, heavy = 4, ord = 6) else
      c(normal = 0.7, heavy = 0.9, ord = 1.3)
    cost <- cost[[x$dist]]
    size <- if (x$model == "three30") 50L else 250L
    first <- seq(1L, hp_reps(x), by = size)
    data.frame(cell = x$cell, first = first, last = first + size - 1L, cost = cost * size)
  }))
  tasks[order(-tasks$cost), c("cell", "first", "last")]
}

hp_run <- function(id, first, last, dir) {
  cell <- hp_cells()[hp_cells()$cell == id, ]
  if (nrow(cell) != 1L) stop("Unknown cell: ", id, call. = FALSE)
  if (is.na(first) || is.na(last) || first < 1L || last < first || last > 9999L) {
    stop("<first> and <last> must be whole numbers with 1 <= first <= last <= 9999.", call. = FALSE)
  }
  name <- paste0(id, "_", first, ".rds")
  file <- file.path(dir, name)
  if (file.exists(file)) {
    message(file, " exists, skipped. Delete it to run the task again.")
    return(invisible(NULL))
  }
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  sigma <- hp_population(cell$model, cell$scenario, cell$size)
  start <- proc.time()[["elapsed"]]
  results <- do.call(rbind, lapply(first:last, function(rep) hp_one_rep(cell, rep, sigma)))
  seconds <- proc.time()[["elapsed"]] - start

  # Written under another name first, which summarise.R does not read, so that a process that is
  # stopped leaves no incomplete result
  partial <- file.path(dir, paste0(".partial_", name))
  saveRDS(list(cell = cell, results = results, first = first, last = last, draws = hp_draws,
               seconds = seconds, R = R.version.string,
               lavaan = utils::packageDescription("lavaan")$Version,
               finished = format(Sys.time(), tz = "UTC", usetz = TRUE)), partial)
  if (!file.rename(partial, file)) stop("Could not write ", file, call. = FALSE)
  message(sprintf("%s %d-%d: %d of %d ok, %.0f s", id, first, last, sum(results$status == "ok"),
                  nrow(results), seconds))
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0L) {
  writeLines(do.call(paste, hp_tasks()))
} else if (length(args) != 4L) {
  stop("Usage: Rscript run.R <cell> <first> <last> <results-dir>", call. = FALSE)
} else {
  pkgload::load_all(".", quiet = TRUE)
  hp_run(args[1], suppressWarnings(as.integer(args[2])), suppressWarnings(as.integer(args[3])),
         args[4])
}
