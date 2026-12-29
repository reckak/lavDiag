# Runner of the study "reference band or Holm's correction for modification indices".
# Design, commands and results: README.md in this directory; the code of the study: common.R.
#
# Usage, from the repository root, one R process per task:
#   Rscript dev/simulations/modification-band/run.R <cell> <first> <last> <results-dir>
# runs the replicates <first> to <last> of a cell of mb_cells(). Without arguments the script
# prints the tasks "<cell> <first> <last>" of the full study, one per line, slow ones first.
#
# Each process loads the code of the working tree with pkgload::load_all(), not the installed
# lavDiag. The seeds depend on the cell and the replicate only, so the split into tasks does not
# change the results. Output: <results-dir>/<cell>_<first>.rds, a list with
#   cell, omitted   the row of mb_cells() and the omitted parameters with their sizes
#   status    data frame, one row per replicate: rep, seed, seed_draws, status ("ok", "not
#             converged", "mismatch" = the joint distribution does not reproduce the indices of
#             modification_indices(), or "error"), improper (lavaan's check of the solution
#             failed), message, and for "ok" n_par, rank (of R), max_z, share_p05
#   methods   data frame, one row per replicate and method, see mb_analyse()
#   first, last, draws, seconds, R, lavaan, finished
# An existing file is not overwritten: the task is skipped with a message, so that the full study
# can be continued with the same command.

source("dev/simulations/modification-band/common.R")

# Tasks of at most about five minutes. `cost` is a rough time per replicate, for the order only.
mb_tasks <- function() {
  cells <- mb_cells()
  parts <- lapply(seq_len(nrow(cells)), function(i) {
    x <- cells[i, ]
    large   <- x$model == "five20"
    ordinal <- x$dist == "ord"
    size <- if (large && ordinal) 100L else if (large) 250L else if (ordinal) 500L else 1000L
    cost <- if (large && ordinal) 1.5 else if (large) 0.5 else if (ordinal) 0.35 else 0.15
    first <- seq(1L, mb_reps(x), by = size)
    data.frame(cell = x$cell, first = first, last = first + size - 1L, cost = cost * size,
               per_rep = cost)
  })
  tasks <- do.call(rbind, parts)
  tasks[order(-tasks$per_rep, -tasks$cost), c("cell", "first", "last")]
}

mb_run <- function(id, first, last, dir) {
  cell <- mb_cells()[mb_cells()$cell == id, ]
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
  omitted <- mb_omitted_of(cell)
  sigma   <- mb_population(cell$model, omitted)$sigma

  start <- proc.time()[["elapsed"]]
  res <- lapply(first:last, function(rep) mb_one_rep(cell, rep, sigma))
  seconds <- proc.time()[["elapsed"]] - start
  status  <- do.call(rbind, lapply(res, `[[`, "status"))
  methods <- do.call(rbind, lapply(res, `[[`, "methods"))

  # Written under another name first (summarise.R does not read hidden files), so that a process
  # that is stopped leaves no incomplete result
  partial <- file.path(dir, paste0(".partial_", name))
  saveRDS(list(cell = cell, omitted = omitted, status = status, methods = methods, first = first,
               last = last, draws = mb_draws, seconds = seconds, R = R.version.string,
               lavaan = utils::packageDescription("lavaan")$Version,
               finished = format(Sys.time(), tz = "UTC", usetz = TRUE)), partial)
  if (!file.rename(partial, file)) stop("Could not write ", file, call. = FALSE)
  count <- function(s) sum(status$status == s)
  message(sprintf("%s %d-%d: %d ok, %d not converged, %d mismatches, %d errors, %.0f s", id, first,
                  last, count("ok"), count("not converged"), count("mismatch"), count("error"),
                  seconds))
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0L) {
  writeLines(do.call(paste, mb_tasks()))
} else if (length(args) != 4L) {
  stop("Usage: Rscript run.R <cell> <first> <last> <results-dir>", call. = FALSE)
} else {
  pkgload::load_all(".", quiet = TRUE)
  mb_run(args[1], suppressWarnings(as.integer(args[2])), suppressWarnings(as.integer(args[3])),
         args[4])
}
