# Divides the cells of one part into chunks for run_chunk.R and prints them as the matrix of a GitHub Actions job
# (.github/workflows/item-fit-study.yaml): {"include":[{"cell":"...","from":1,"to":1000},...]}
#
#   SIM_CELLS=^A_ SIM_PLAN=table Rscript dev/simulations/item-fit-confirm/chunk_plan.R
#
# Settings, all from environment variables:
#   SIM_CELLS       regular expression: only the cells whose id matches it. They must belong to one part, e.g. ^A_
#   SIM_DATASETS    at most so many datasets per condition (default 1000, i.e. all); a trial with fewer needs the same
#                   setting in summarise.R
#   SIM_CHUNK       datasets per chunk, or `auto` (default): as few jobs as possible that take at most about 45 minutes.
#                   A chunk holds the datasets from..to of every condition of its cell
#   SIM_PLAN=table  print a table to read instead of JSON; `minutes` is the expected time of a job
#   SIM_OUT         only checked, so that a wrong name is noticed before the jobs start
# SIM_DATASETS_MISFIT, which the workflow sets for other studies, is ignored.
#
# Needs base R only.

source(file.path("dev", "simulations", "item-fit-confirm", "common.R"))

# Seconds per dataset, measured on one computer with nine processes at a time, one to 20 datasets per number. `fast`:
# without the second fit in parts B to D; A200 and A1000: the same in part A, where `sim` needs 99 datasets of N cases;
# second*: what the second fit adds with N = 200, 1000 (part A) and 500 (part B, with three factors also item_fit())
FC_SECONDS <- utils::read.table(header = TRUE, text = "
    model  type fast A200 A1000 second200 second1000 second500
    one04  cont  1.0  1.5   4.9       9.0        9.9      10.2
    one04 ord2v  0.3  0.3   0.5      13.3       16.1        NA
    one04 ord3v  0.3  0.3   0.6      12.4       16.4      13.4
    one04 ord5v  0.3  0.3   0.5      13.2       18.6      14.7
    one06  cont  1.6  2.3   7.3      10.4       10.2      10.0
    one06 ord2v  0.4  0.4   0.6      15.4       19.2        NA
    one06 ord3v  0.4  0.5   0.7      15.0       20.8      17.2
    one06 ord5v  0.7  0.8   1.3      16.7       25.6      19.3
    one12  cont  3.6  3.8  14.1      12.4       12.5      11.0
    one12 ord2v  0.9  1.5   1.7      30.3       39.4        NA
    one12 ord3v  3.4  3.4   7.7      29.7       44.1      31.2
    one12 ord5v  6.0  5.7  19.0      35.2       48.1      34.1
  three12  cont  3.9  4.5  14.3      13.6       14.1      25.8
  three12 ord2v  0.7  0.8   1.3      29.2       37.7        NA
  three12 ord3v  0.8  0.9   1.3      26.9       42.1     141.8
  three12 ord5v  0.9  0.9   1.5      30.5       53.1     154.4
")
# Six cells of the earlier study took .49 to .93 (mean .67) of the seconds of this computer on GitHub, four processes
# at a time
FC_GITHUB    <- 0.8
FC_PROCESSES <- 4
FC_MINUTES   <- 45                                # longest job

# Expected minutes of a job for each of the datasets 1, ..., n of all `conds` conditions of a cell
fc_minutes <- function(cell, conds, n) {
  sec    <- FC_SECONDS[FC_SECONDS$model == cell$model & FC_SECONDS$type == cell$type, ]
  fast   <- sec[[if (cell$part == "A") paste0("A", cell$N) else "fast"]]
  second <- if (cell$part %in% c("A", "B")) sec[[paste0("second", cell$N)]] else 0
  conds * (fast + second * fc_refitted(cell, seq_len(n))) * FC_GITHUB / FC_PROCESSES / 60
}

limit <- fs_env_int("SIM_DATASETS", 1000L)
invisible(fc_out_dir())

cells <- fc_cells()
cells <- cells[grepl(Sys.getenv("SIM_CELLS", "."), cells$id), ]
if (!nrow(cells)) stop("SIM_CELLS matches no cell.", call. = FALSE)
if (length(unique(cells$part)) > 1L) {
  stop("SIM_CELLS matches cells of several parts. Run them separately: ^A_, ^B_, ^C_ and ^D_.", call. = FALSE)
}
chunk <- if (Sys.getenv("SIM_CHUNK", "auto") == "auto") NA else fs_env_int("SIM_CHUNK")

plan <- do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
  k    <- fc_conds(cells[i, ], limit)
  n    <- max(k$n)
  cost <- fc_minutes(cells[i, ], nrow(k), n)
  # Chunks of equal time: in part A those with the second fit hold fewer datasets than those without it
  job  <- if (is.na(chunk)) {
    jobs <- ceiling(sum(cost) / FC_MINUTES)
    pmin(floor((cumsum(cost) - cost / 2) / sum(cost) * jobs), jobs - 1)
  } else (seq_len(n) - 1L) %/% chunk
  from <- which(!duplicated(job))
  to   <- c(from[-1L] - 1L, n)
  data.frame(cell = cells$id[i], from = from, to = to, datasets = (to - from + 1L) * nrow(k),
             minutes = round(as.vector(rowsum(cost, job))))
}))
if (nrow(plan) > 256L) {
  stop("The plan has ", nrow(plan), " jobs, GitHub allows 256 per matrix. Use a larger SIM_CHUNK or fewer ",
       "cells (SIM_CELLS).", call. = FALSE)
}

if (identical(Sys.getenv("SIM_PLAN"), "table")) {
  print(plan, row.names = FALSE, right = FALSE)
  cat(nrow(plan), "jobs,", sum(plan$datasets), "datasets,", nrow(cells), "cells, about",
      round(sum(plan$minutes) / 60 * FC_PROCESSES), "processor hours\n")
} else {
  # The ids hold only letters, digits and "_", so nothing has to be escaped
  cat('{"include":[', paste(sprintf('{"cell":"%s","from":%d,"to":%d}', plan$cell, plan$from, plan$to),
                            collapse = ","), "]}\n", sep = "")
}
