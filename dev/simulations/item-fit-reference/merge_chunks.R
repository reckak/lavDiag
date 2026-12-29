# Puts the chunks of run_chunk.R together: reads <SIM_OUT>/chunks/*.rds and writes one .rds per
# cell in the format of run_study.R, so that summarise.R works with the same SIM_OUT.
#
#   SIM_OUT=results_actions Rscript dev/simulations/item-fit-reference/merge_chunks.R
#
# Also written: chunks.csv (one row per chunk: datasets, those not analysed, mean seconds per
# dataset, lavaan, R and operating system) and one line per cell in progress.log.
#
# Nothing is written unless every cell passes the checks: all its chunks have the same R, size of
# the misfit, version of lavaan and references, all or none of them have ML scores (SIM_ML; chunks
# without a record have them), no dataset occurs twice, and none is missing
# between 1 and the largest one found. Datasets missing after the largest one cannot be noticed;
# compare the numbers in progress.log with the plan.
# A cell file that already exists and differs from the merged one is not overwritten, unless
# SIM_OVERWRITE=1.

source(file.path("dev", "simulations", "item-fit-reference", "common.R"))
out_dir <- fi_out_dir()
say <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", ...)
  cat(line, "\n", sep = "", file = file.path(out_dir, "progress.log"), append = TRUE)
  message(line)
}
# c(1, 2, 3, 7) as "1-3, 7"
ranges <- function(x) {
  runs <- split(x, cumsum(c(TRUE, diff(x) != 1L)))
  paste(vapply(runs, function(r) paste(unique(range(r)), collapse = "-"), ""), collapse = ", ")
}

chunk_dir <- file.path(out_dir, "chunks")
# Subdirectories too: `gh run download` makes one per artifact
files <- list.files(chunk_dir, pattern = "\\.rds$", recursive = TRUE)
if (!length(files)) stop("No chunks in ", chunk_dir, ".", call. = FALSE)
chunks <- lapply(file.path(chunk_dir, files), readRDS)
names(chunks) <- files
reps_of <- function(x) vapply(x$datasets, `[[`, 0L, "rep")
for (f in names(chunks)) {
  x <- chunks[[f]]
  if (!identical(sort(reps_of(x)), x$from:x$to)) {
    stop(f, " does not hold exactly the datasets ", x$from, "-", x$to, ".", call. = FALSE)
  }
}
id <- vapply(chunks, function(x) x$cell$id, "")

merge_cell <- function(cell_id) {
  x <- chunks[id == cell_id]
  same <- function(what, get) {
    value <- vapply(x, function(chunk) paste(get(chunk), collapse = ","), "")
    if (length(unique(value)) > 1L) {
      stop(cell_id, ": the chunks differ in ", what, ":\n",
           paste0("  ", names(value), ": ", value, collapse = "\n"), call. = FALSE)
    }
  }
  same("R", function(x) x$R)
  same("the size of the misfit", function(x) x$cell$size)
  same("the version of lavaan", function(x) x$lavaan$version)
  same("the references", function(x) x$references)
  same("having ML scores", fi_cell_ml)
  if (length(unique(vapply(x, function(x) x$platform$lavaan_ref, ""))) > 1L) {
    warning(cell_id, ": the chunks have the same version of lavaan but different values of ",
            "SIM_LAVAAN_REF, see chunks.csv.", call. = FALSE)
  }
  datasets <- unlist(lapply(unname(x), `[[`, "datasets"), recursive = FALSE)
  reps     <- vapply(datasets, `[[`, 0L, "rep")
  twice    <- sort(unique(reps[duplicated(reps)]))
  if (length(twice)) {
    holds <- vapply(x, function(chunk) any(twice %in% reps_of(chunk)), NA)
    stop(cell_id, ": datasets ", ranges(twice), " occur more than once, in ",
         paste(names(x)[holds], collapse = ", "), ". Remove the chunks that are not needed.", call. = FALSE)
  }
  missing <- setdiff(seq_len(max(reps)), reps)
  if (length(missing)) {
    stop(cell_id, ": datasets ", ranges(missing), " are missing (largest one found: ", max(reps),
         "). Compute them with run_chunk.R.", call. = FALSE)
  }
  # run_study.R stores the cell with these two columns
  cell   <- x[[1L]]$cell
  cell$R <- x[[1L]]$R
  cell$n <- max(reps)
  # `ml` as recorded in the chunks; older ones have no record, and their merged file has none
  c(list(cell = cell, R = x[[1L]]$R, lavaan = x[[1L]]$lavaan), x[[1L]][intersect("ml", names(x[[1L]]))],
    list(datasets = datasets[order(reps)]))
}

all_cells <- fi_cells()$id
if (!all(id %in% all_cells)) stop("Unknown cell: ", setdiff(id, all_cells)[1L], ".", call. = FALSE)
ids    <- intersect(all_cells, id)
merged <- lapply(stats::setNames(nm = ids), merge_cell)
target <- stats::setNames(file.path(out_dir, paste0(ids, ".rds")), ids)
done   <- vapply(ids, function(i) file.exists(target[[i]]) && identical(readRDS(target[[i]]), merged[[i]]), NA)
other  <- file.exists(target) & !done
if (any(other) && !identical(Sys.getenv("SIM_OVERWRITE"), "1")) {
  stop("These files exist and differ from the merged chunks:\n", paste0("  ", target[other], collapse = "\n"),
       "\nMove them away, use another directory (SIM_OUT), or set SIM_OVERWRITE=1 to replace them.",
       call. = FALSE)
}

status_of <- function(x) vapply(x$datasets, `[[`, "", "status")
seconds   <- function(x) {
  mean(vapply(x$datasets[status_of(x) == "ok"], function(d) d$sec[["total"]], 0))
}
table <- do.call(rbind, lapply(unname(chunks), function(x) {
  data.frame(cell = x$cell$id, from = x$from, to = x$to, datasets = length(x$datasets),
             not_analysed = sum(status_of(x) != "ok"), sec_per_dataset = round(seconds(x), 2),
             lavaan = x$lavaan$version, lavaan_ref = x$platform$lavaan_ref, R_version = x$platform$R,
             os = x$platform$os)
}))
table <- table[order(match(table$cell, all_cells), table$from), ]
utils::write.csv(table, file.path(out_dir, "chunks.csv"), row.names = FALSE)

for (i in ids) {
  x <- merged[[i]]
  if (done[[i]]) {
    say(i, ": already merged from the same chunks, skipped")
    next
  }
  tmp <- paste0(target[[i]], ".tmp")
  saveRDS(x, tmp)
  if (!file.rename(tmp, target[[i]])) stop("Cannot rename ", tmp, ".", call. = FALSE)
  say(sprintf("%s: R = %d%s, %d datasets merged from %d chunks (%.1f s each), lavaan %s, %d not analysed",
              i, x$R, if (fi_cell_ml(x)) "" else ", no ML scores", length(x$datasets), sum(id == i),
              seconds(x), x$lavaan$version,
              sum(status_of(x) != "ok")))
  failed <- sum(vapply(x$datasets, function(d) sum(vapply(d$rescored, `[[`, 0, "failed")) > 0, NA))
  if (failed) say("  WARNING: the re-scoring of extreme scores failed in ", failed, " datasets (datasets.csv)")
}
