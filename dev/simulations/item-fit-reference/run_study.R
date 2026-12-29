# Runner of step 1: level and power (design in common.R and README.md).
#
#   SIM_WORKERS=6 Rscript dev/simulations/item-fit-reference/run_study.R
#
# Settings, all from environment variables:
#   SIM_WORKERS          worker processes (default 1)
#   SIM_DATASETS         datasets per cell with the correct model (default 300)
#   SIM_DATASETS_MISFIT  datasets per cell with a misfitting item (default 150)
#   SIM_R                replicates of the reference (default: by the number of items, or of items
#                        times groups, fi_default_R(): 99, 119, 179, 239 for 4, 6, 9, 12)
#   SIM_BLOCK            largest number of datasets per worker between two saves (default 8)
#   SIM_CELLS            regular expression: only the cells whose id matches it
#   SIM_REFERENCE        references to compute: "fixed,refit" (default), "fixed" or "refit"
#   SIM_ML               1 (default) or 0: without ML scores, observed and in the references; the
#                        results for the other scores are the same
#   SIM_LAVAAN_LIB       path of a library with another lavaan (README.md, "Another lavaan");
#                        empty: the lavaan of the default library
#   SIM_MODE=smoke       write to results_smoke/ instead of results/
#   SIM_OUT              name of another directory for the results; it must start with
#                        `results`, and end with `_smoke` if git is to ignore it
#
# Every worker loads the code of the working tree (fi_load()); do not change R/ or common.R
# while a run is in progress. Output: one .rds per cell (not tracked in git) with a list of
# `cell`, `R`, `lavaan` (version, and whether it came from SIM_LAVAAN_LIB), `ml` (SIM_ML) and
# `datasets` (results of fi_one_dataset()), and progress.log. A run started again with the same settings
# continues with the datasets that are missing. A run with more datasets adds to the file; a run
# with another R, SIM_ML, other sizes of the misfit or another version of lavaan than a stored cell
# stops before it computes anything.
#
# Stopping a run: stop the main process (Ctrl+C) at any time. The file of a cell is written
# after every block of datasets, and only the block in progress is lost. The first block of a
# cell has one dataset per worker; its time sets the size of the next ones, so that a block
# takes at most about 10 minutes, or one dataset per worker if a dataset takes longer. Worker
# processes may run on until they finish their dataset; they save nothing.
# Seeds belong to datasets, so the results do not depend on blocks, workers or interruptions.
#
# Every stored dataset holds the references computed for it. A run computes only those of
# SIM_REFERENCE that are missing and adds them; references already stored stay as they are,
# also those that SIM_REFERENCE does not name. The observed dataset and its statistics are
# computed again for that, and the run stops if they differ from the stored ones.

source(file.path("dev", "simulations", "item-fit-reference", "common.R"))

env_int <- function(name, default) {
  x <- suppressWarnings(as.integer(Sys.getenv(name, as.character(default))))
  if (is.na(x) || x < 1L) stop(name, " must be a positive whole number.", call. = FALSE)
  x
}
workers   <- env_int("SIM_WORKERS", 1L)
n_true    <- env_int("SIM_DATASETS", 300L)
n_misfit  <- env_int("SIM_DATASETS_MISFIT", 150L)
max_block <- env_int("SIM_BLOCK", 8L)
block_min <- 10                             # longest block in minutes, see above
refs      <- trimws(strsplit(Sys.getenv("SIM_REFERENCE", paste(FI_REFS, collapse = ",")), ",")[[1L]])
if (!length(refs) || !all(refs %in% FI_REFS)) {
  stop("SIM_REFERENCE must be one or both of: ", paste(FI_REFS, collapse = ","), ".", call. = FALSE)
}
ml        <- fi_ml()
out_dir   <- fi_out_dir()
dir.create(out_dir, showWarnings = FALSE)
say <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", ...)
  cat(line, "\n", sep = "", file = file.path(out_dir, "progress.log"), append = TRUE)
  message(line)
}

cells <- fi_cells()
cells <- cells[grepl(Sys.getenv("SIM_CELLS", "."), cells$id), ]
if (!nrow(cells)) stop("SIM_CELLS matches no cell.", call. = FALSE)
cells$R <- if (nzchar(Sys.getenv("SIM_R"))) env_int("SIM_R", 99L) else fi_default_R(fi_units(cells))
cells$n <- ifelse(cells$cond == "correct", n_true, n_misfit)

lav <- fi_lavaan()

read_cell <- function(cell) {
  file <- file.path(out_dir, paste0(cell$id, ".rds"))
  if (!file.exists(file)) return(list(cell = cell, R = cell$R, lavaan = lav, ml = ml, datasets = list()))
  x <- readRDS(file)
  x$lavaan <- fi_cell_lavaan(x)
  x$ml     <- fi_cell_ml(x)
  if (x$R != cell$R || !identical(x$cell$size, cell$size)) {
    stop(file, " was computed with R = ", x$R, " and misfit size ", x$cell$size,
         "; move it away or use the same settings.", call. = FALSE)
  }
  if (x$lavaan$version != lav$version) {
    stop(file, " was computed with lavaan ", x$lavaan$version, " (", x$lavaan$source, "), this run uses ",
         lav$version, " (", lav$source, "). One cell must not mix versions: use the same lavaan ",
         "(SIM_LAVAAN_LIB), or another directory (SIM_OUT).", call. = FALSE)
  }
  if (x$ml != ml) {
    stop(file, " was computed with SIM_ML = ", as.integer(x$ml), ", this run has SIM_ML = ", as.integer(ml),
         ". Use the same setting, or another directory (SIM_OUT).", call. = FALSE)
  }
  x
}
for (i in seq_len(nrow(cells))) read_cell(cells[i, ])     # stop now, not after hours

cl <- fi_cluster(workers)
say(sprintf("START: %d cells, %d datasets, references %s%s, %d workers, lavaan %s (%s), %s", nrow(cells),
            sum(cells$n), paste(refs, collapse = " and "), if (ml) "" else ", no ML scores", workers,
            lav$version, lav$source, R.version.string))
for (i in seq_len(nrow(cells))) {
  cell <- cells[i, ]
  file <- file.path(out_dir, paste0(cell$id, ".rds"))
  x    <- read_cell(cell)
  x$datasets <- lapply(x$datasets, fi_upgrade)
  have <- vapply(x$datasets, `[[`, 0L, "rep")
  # References to compute per dataset; none for a dataset that cannot be analysed
  todo <- lapply(seq_len(cell$n), function(r) {
    d <- x$datasets[have == r]
    if (!length(d)) refs else if (d[[1L]]$status == "ok") setdiff(refs, names(d[[1L]]$p))
  })
  reps <- which(lengths(todo) > 0L)
  if (!length(reps)) {
    say(cell$id, ": already done, skipped")
    next
  }
  t0 <- Sys.time()
  sec  <- numeric()
  left <- reps
  while (length(left)) {
    # Datasets per worker in this block: 1 as long as no time is known
    size  <- if (length(sec)) max(1, min(max_block, floor(60 * block_min / mean(sec)))) else 1
    block <- utils::head(left, size * workers)
    left  <- utils::tail(left, -length(block))
    new <- parallel::clusterApplyLB(cl, block, function(rep, cell, R, todo, ml) {
      fi_one_dataset(cell, rep, R, references = todo[[rep]], ml = ml)
    }, cell = cell, R = cell$R, todo = todo, ml = ml)
    for (d in new) {
      if (d$status == "ok") sec <- c(sec, d$sec[["total"]])
      at <- match(d$rep, vapply(x$datasets, `[[`, 0L, "rep"))
      if (is.na(at)) x$datasets <- c(x$datasets, list(d)) else x$datasets[[at]] <- fi_merge(x$datasets[[at]], d)
    }
    tmp <- paste0(file, ".tmp")
    saveRDS(x, tmp)
    file.rename(tmp, file)
  }
  status <- vapply(x$datasets, `[[`, "", "status")
  say(sprintf("%s: R = %d, %d datasets computed (%.1f s each, %.1f min), %d stored (%d not analysed)",
              cell$id, cell$R, length(reps), mean(sec), as.numeric(difftime(Sys.time(), t0, units = "mins")),
              length(status), sum(status != "ok")))
  failed <- sum(vapply(x$datasets, function(d) sum(vapply(d$rescored, `[[`, 0, "failed")) > 0, NA))
  if (failed) say("  WARNING: the re-scoring of extreme scores failed in ", failed, " datasets (datasets.csv)")
}
parallel::stopCluster(cl)
say("ALL DONE")
