# Puts the chunks of run_chunk.R together: reads <SIM_OUT>/chunks/*.rds and writes one .rds per
# cell for summarise.R.
#
#   SIM_OUT=results_actions Rscript dev/simulations/item-fit-missing/merge_chunks.R
#
# Also written: chunks.csv (one row per chunk: datasets, those not analysed, mean seconds per
# dataset, versions, MD5 sum of the code, operating system) and one line per cell in progress.log.
#
# Nothing is written unless every cell passes the checks: all its chunks have the same size of the
# misfit, SIM_N_SIM, version of lavaan and code (fm_versions()), no dataset occurs twice, and none is
# missing between 1 and the largest one found. Datasets missing after the largest one cannot be
# noticed; compare the numbers in progress.log with the plan.
# A cell file that already exists and differs from the merged one is not overwritten, unless
# SIM_OVERWRITE=1. Needs base R only.

source(file.path("dev", "simulations", "item-fit-missing", "common.R"))
out_dir <- fm_out_dir()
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
for (f in files) {
  x <- chunks[[f]]
  if (!identical(sort(reps_of(x)), x$from:x$to)) {
    stop(f, " does not hold exactly the datasets ", x$from, "-", x$to, ".", call. = FALSE)
  }
}
id <- vapply(chunks, function(x) x$cell$id, "")
all_cells <- fm_cells()$id
if (!all(id %in% all_cells)) stop("Unknown cell: ", setdiff(id, all_cells)[1L], ".", call. = FALSE)

merge_cell <- function(cell_id) {
  x <- chunks[id == cell_id]
  same <- function(what, get) {
    value <- vapply(x, function(chunk) as.character(get(chunk)), "")
    if (length(unique(value)) > 1L) {
      stop(cell_id, ": the chunks differ in ", what, ":\n",
           paste0("  ", names(value), ": ", value, collapse = "\n"), call. = FALSE)
    }
  }
  same("the size of the misfit", function(x) x$cell$size)
  same("SIM_N_SIM", function(x) x$n_sim)
  same("the version of lavaan", function(x) x$versions$lavaan)
  same("the code (MD5 sum)", function(x) x$versions$code)
  datasets <- unlist(lapply(unname(x), `[[`, "datasets"), recursive = FALSE)
  reps     <- vapply(datasets, `[[`, 0L, "rep")
  twice    <- sort(unique(reps[duplicated(reps)]))
  if (length(twice)) {
    holds <- vapply(x, function(chunk) any(twice %in% reps_of(chunk)), NA)
    stop(cell_id, ": datasets ", ranges(twice), " occur more than once, in ",
         paste(names(x)[holds], collapse = ", "), ". Remove the chunks that are not needed.", call. = FALSE)
  }
  absent <- setdiff(seq_len(max(reps)), reps)
  if (length(absent)) {
    stop(cell_id, ": datasets ", ranges(absent), " are missing (largest one found: ", max(reps),
         "). Compute them with run_chunk.R.", call. = FALSE)
  }
  c(x[[1L]][c("cell", "n_sim", "versions")], list(datasets = datasets[order(reps)]))
}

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

ok_of   <- function(x) vapply(x$datasets, `[[`, "", "status") == "ok"
seconds <- function(x) mean(vapply(x$datasets[ok_of(x)], `[[`, 0, "sec"))
table <- do.call(rbind, lapply(unname(chunks), function(x) {
  data.frame(cell = x$cell$id, from = x$from, to = x$to, datasets = length(x$datasets),
             not_analysed = sum(!ok_of(x)), sec_per_dataset = round(seconds(x), 2), n_sim = x$n_sim,
             lavaan = x$versions$lavaan, lavaan_ref = x$platform$lavaan_ref, lavDiag = x$versions$lavDiag,
             code = x$versions$code, R_version = x$platform$R, os = x$platform$os)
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
  say(sprintf("%s: n_sim = %s, %d datasets merged from %d chunks (%.1f s each), lavaan %s, lavDiag %s, %d not analysed",
              i, x$n_sim, length(x$datasets), sum(id == i), seconds(x), x$versions$lavaan,
              x$versions$lavDiag, sum(!ok_of(x))))
}
