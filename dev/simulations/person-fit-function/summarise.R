# Summary tables (README.md) from the chunks of run_chunk.R.
#
#   SIM_OUT=results Rscript dev/simulations/person-fit-function/summarise.R
#
# Reads all .rds files in <SIM_OUT>/chunks and its subdirectories. Stops if a dataset of a cell is missing or occurs
# twice, or if the chunks differ in the versions of lavaan, mgcv or lavDiag or in the code. Cells without any chunk are
# left out. With fewer datasets than planned, SIM_DATASETS has to be that of chunk_plan.R. Needs base R only.
#
# A person is flagged if `p_value` <= .05. Rates are flagged persons / tested persons over all datasets; `*_se` are Monte
# Carlo standard errors from the variation over the datasets, a dataset is one observation.
#
# Writes to <SIM_OUT>:
#   level.csv      cells without deviating persons, one row per cell and test: `rate`, by group of true factor values
#                  (trait_1 to trait_6, borders -2, -1, 0, 1, 2), with several factors by group of the squared distance of
#                  the factor values from their mean (distance_1 to _4, borders at the quantiles .5, .8, .95), of missing
#                  answers (missing_1 to _3: 0, 1 to 2, 3 or more) and by group of the model (group_1, group_2), each with
#                  its standard error; `rate_01`, p <= .01; `kept`, the rule of ../person-fit/: the overall rate is between
#                  .04 and .06 and those of the inner groups, trait_2 to trait_5 and, with several factors, distance_1 to
#                  distance_3, between .025 and .075; `near_limit`: the decision could be another one if a rate changed by
#                  two standard errors
#   power.csv      cells with deviating persons, one row per cell and test: `found` and `wrong`, the shares of the deviating
#                  and of the other persons that are flagged, also with p <= .01, by group of true factor values and by
#                  group of their squared distance
#   refit.csv      tests with fitting again: rounds, persons left out, share changed in the last round
#   comparison.csv cells with the data of ../person-fit/: the same rates there and here, and their difference
#   cells.csv      one row per cell: datasets, lost ones by reason, persons that could not be tested, versions, mean
#                  seconds, and per test the datasets with a warning and the first warning

source(file.path("dev", "simulations", "person-fit-function", "common.R"))
options(width = 180)
out_dir  <- fp_out_dir()
expected <- seq_len(min(FP_DATASETS, fp_env_int("SIM_DATASETS", FP_DATASETS)))
files <- list.files(file.path(out_dir, "chunks"), pattern = "\\.rds$", full.names = TRUE, recursive = TRUE)
if (!length(files)) stop("No chunks in ", out_dir, ".", call. = FALSE)
chunks   <- lapply(files, readRDS)
versions <- unique(lapply(chunks, `[[`, "versions"))
if (length(versions) > 1L) stop("The chunks were computed with different versions or code.", call. = FALSE)

cells <- fp_cells()
read_cell <- function(i) {
  mine <- Filter(function(x) x$cell$id == cells$id[i], chunks)
  if (!length(mine)) return(NULL)
  if (!all(vapply(mine, function(x) isTRUE(all.equal(x$cell, cells[i, ], check.attributes = FALSE)), NA))) {
    stop(cells$id[i], ": the cell was defined in another way when it was computed.", call. = FALSE)
  }
  all <- do.call(c, lapply(mine, `[[`, "datasets"))
  id  <- vapply(all, `[[`, 0L, "dataset")
  if (!identical(sort(id), expected)) {
    stop(cells$id[i], ": datasets are missing or occur twice (SIM_DATASETS = ", length(expected), ").", call. = FALSE)
  }
  all <- all[order(id)]
  ok  <- Filter(function(d) d$status == "ok", all)
  # slot x status (x test x flag) x datasets
  stack <- function(what) if (length(ok)) array(unlist(lapply(ok, `[[`, what)), c(dim(ok[[1L]][[what]]), length(ok)),
                                                c(dimnames(ok[[1L]][[what]]), list(NULL)))
  list(cell = cells[i, ], all = all, ok = ok, n = stack("n"), count = stack("count"))
}
results <- Filter(Negate(is.null), lapply(seq_len(nrow(cells)), read_cell))

# Ratio of two sums over the datasets and its standard error (linearized)
ratio <- function(count, n) {
  D <- length(n)
  if (!D || !sum(n)) return(c(NA_real_, NA_real_))
  r <- sum(count) / sum(n)
  c(r, if (D > 1L) stats::sd(count - r * n) / (mean(n) * sqrt(D)) else NA_real_)
}
rate <- function(x, slot, status, test, flag = "p05") ratio(x$count[slot, status, test, flag, ], x$n[slot, status, ])
with_se <- function(x, slots, status, test, names = slots) {
  r <- lapply(slots, function(s) rate(x, s, status, test))
  stats::setNames(unlist(r), c(rbind(names, paste0(names, "_se"))))
}
about <- c("model", "type", "N", "share", "kind", "missing")
each_test <- function(keep, fun) {
  rows <- lapply(Filter(function(x) length(x$ok) > 0L && keep(x), results), function(x) {
    do.call(rbind, lapply(fp_tests(x$cell), function(test) {
      data.frame(cell = x$cell$id, x$cell[about], test = test, datasets = length(x$ok), as.list(fun(x, test)),
                 row.names = NULL)
    }))
  })
  do.call(rbind, rows)
}

level <- each_test(function(x) x$cell$share == 0, function(x, test) {
  all    <- rate(x, "all", "follows", test)
  groups <- with_se(x, FP_SLOTS[-1L], "follows", test)
  slots  <- c(paste0("trait_", 2:5), if (!is.na(groups[["distance_1"]])) paste0("distance_", 1:3))
  inner  <- groups[slots]
  se     <- groups[paste0(slots, "_se")]
  # Distance of every rate from the closer limit, negative outside. A level that is not kept is near a limit only if all
  # rates outside are, as in ../person-fit/
  margin <- c(min(all[1L] - 0.04, 0.06 - all[1L]), pmin(inner - 0.025, 0.075 - inner))
  near   <- abs(margin) < 2 * c(all[2L], se)
  good   <- margin >= 0
  c(rate = all[1L], rate_se = all[2L], groups, rate_01 = rate(x, "all", "follows", test, "p01")[1L],
    kept = as.numeric(all(good)), near_limit = as.numeric(if (all(good)) any(near) else all(near[!good])))
})
if (!is.null(level)) level[c("kept", "near_limit")] <- lapply(level[c("kept", "near_limit")], as.logical)

traits    <- paste0("trait_", 1:6)
distances <- paste0("distance_", 1:4)
power <- each_test(function(x) x$cell$share > 0, function(x, test) {
  c(with_se(x, "all", "deviates", test, "found"), with_se(x, "all", "follows", test, "wrong"),
    found_01 = rate(x, "all", "deviates", test, "p01")[1L], wrong_01 = rate(x, "all", "follows", test, "p01")[1L],
    with_se(x, traits, "deviates", test, paste0("found_", traits)),
    with_se(x, traits, "follows", test, paste0("wrong_", traits)),
    with_se(x, distances, "deviates", test, paste0("found_", distances)),
    with_se(x, distances, "follows", test, paste0("wrong_", distances)),
    with_se(x, paste0("missing_", 1:3), "deviates", test, paste0("found_missing_", 1:3)),
    with_se(x, paste0("missing_", 1:3), "follows", test, paste0("wrong_missing_", 1:3)))
})

refit <- do.call(rbind, lapply(results, function(x) {
  r <- do.call(rbind, lapply(x$ok, `[[`, "refit"))
  if (is.null(r)) return(NULL)
  do.call(rbind, lapply(split(r, r$test), function(r) {
    data.frame(cell = x$cell$id, test = r$test[1L], datasets = nrow(r), rounds = mean(r$rounds), most_rounds = max(r$rounds),
               none = mean(r$rounds == 0), removed = mean(r$removed), changed = mean(r$changed),
               not_settled = mean(r$changed > 0.01 + 1e-12), row.names = NULL)
  }))
}))

# The rates of ../person-fit/ for the same data: distance over all items where answers are missing; fitting again
# without the persons with p <= .01 (`p01`)
stored <- function(file) {
  x <- utils::read.csv(file.path("dev", "simulations", "person-fit", "results_parts2to4", file))
  x[x$statistic == "overall", ]
}
old_level <- stored("level.csv")
old_power <- stored("power.csv")
comparison <- do.call(rbind, lapply(Filter(function(x) !is.na(x$cell$study) && length(x$ok), results), function(x) {
  do.call(rbind, lapply(fp_tests(x$cell), function(test) {
    pick <- function(old) {
      row <- old[old$cell == x$cell$study & old$version == (if (grepl("_refit$", test)) "p01" else "none") &
                   old$reference == c(conditional = "scaled", marginal = "pop", chisq = "chisq")[[sub("_refit$", "", test)]] &
                   old$distance == (if (x$cell$missing != "none" && x$cell$type != "cont") "all" else "answered"), ]
      if (nrow(row) != 1L) stop(x$cell$study, ", ", test, ": no unique row in the results of ../person-fit/.", call. = FALSE)
      row
    }
    one <- function(measure, now, old, old_se = NA_real_) {
      data.frame(cell = x$cell$id, study = x$cell$study, test = test, measure = measure, datasets = length(x$ok),
                 datasets_study = pick(old_level)$datasets, here = now[1L], here_se = now[2L], there = old, there_se = old_se,
                 difference = now[1L] - old, row.names = NULL)
    }
    was <- pick(old_level)
    out <- one("follows", rate(x, "all", "follows", test), was$rate, was$se)
    slots <- c(traits, if (!is.na(was$distance_1)) distances)
    out <- rbind(out, do.call(rbind, lapply(slots, function(s) one(paste0("follows_", s), rate(x, s, "follows", test), was[[s]]))))
    if (x$cell$share > 0) {
      was <- pick(old_power)
      out <- rbind(out, one("found", rate(x, "all", "deviates", test), was$power, was$se))
    }
    out
  }))
}))

overview <- do.call(rbind, lapply(results, function(x) {
  reason <- vapply(x$all, `[[`, "", "reason")
  lost   <- vapply(FP_REASONS, function(r) sum(reason %in% r), 0L)
  names(lost) <- gsub(" ", "_", FP_REASONS)
  seconds <- function(what) {
    s <- unlist(lapply(x$all, function(d) if (what %in% names(d$sec)) d$sec[[what]]))
    if (length(s)) mean(s) else NA_real_
  }
  sec <- vapply(c("data", "fit", names(FP_TESTS)), seconds, 0)
  names(sec) <- paste0("sec_", names(sec))
  w <- do.call(rbind, lapply(x$ok, `[[`, "warnings"))
  message <- unlist(lapply(x$all, `[[`, "message"))
  data.frame(cell = x$cell$id, study = x$cell$study, x$cell[about], tests = x$cell$tests, planned = length(x$all),
             analysed = length(x$ok), as.list(lost), first_message = message[!is.na(message)][1L],
             untested = sum(vapply(x$ok, `[[`, 0L, "untested")), as.list(sec),
             sec_total = mean(vapply(x$all, function(d) sum(d$sec), 0)), warned = if (is.null(w)) 0L else nrow(w),
             warnings = if (is.null(w)) NA_character_ else {
               paste(vapply(split(w, w$test), function(t) paste0(t$test[1L], " (", nrow(t), "): ", t$first[1L]), ""), collapse = " | ")
             }, as.list(unlist(versions[[1L]])), row.names = NULL)
}))

tables <- list(level = level, power = power, refit = refit, comparison = comparison, cells = overview)
for (name in names(tables)) {
  file <- file.path(out_dir, paste0(name, ".csv"))
  if (is.null(tables[[name]])) unlink(file) else utils::write.csv(tables[[name]], file, row.names = FALSE)
}

show <- function(title, x, columns = names(x)) if (!is.null(x)) {
  cat("\n", title, "\n", sep = "")
  print(x[columns], row.names = FALSE, digits = 3)
}
show("Persons who follow the model:", level, c("cell", "test", "datasets", "rate", "rate_se", traits, "rate_01", "kept", "near_limit"))
show("By squared distance of the factor values:", level[!is.na(level$distance_1), ], c("cell", "test", distances))
show("By missing answers and group:", level[rowSums(!is.na(level[c("missing_1", "group_1")])) > 0, ],
     c("cell", "test", paste0("missing_", 1:3), "group_1", "group_2"))
show("Cells with deviating persons:", power, c("cell", "test", "datasets", "found", "found_se", "wrong", "wrong_se", "found_01", "wrong_01"))
show("Fitting again:", refit)
show("Compared with ../person-fit/:", comparison[!grepl("trait_[16]|distance_4", comparison$measure), ],
     c("cell", "test", "measure", "here", "here_se", "there", "there_se", "difference"))
show("Cells:", overview, c("cell", "planned", "analysed", gsub(" ", "_", FP_REASONS), "sec_fit", "sec_total", "warned"))
