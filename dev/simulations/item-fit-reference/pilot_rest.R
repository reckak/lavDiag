# Pilot: is an item judged better against what the OTHER items predict (rest_stat.R) than against its
# curve at plausible values, which the item itself enters? (README.md, "Pilot: the item against the
# other items".) Power of the test with the exact null distribution; no reference is simulated.
#   SIM_LAVAAN_LIB=<library with the fork> SIM_WORKERS=10 \
#     Rscript dev/simulations/item-fit-reference/pilot_rest.R
#
# Cells 1 to 52 of fi_cells(), with the datasets of the study: same seeds, generator, fit and rules
# for datasets that are not analysed. Three kinds of statistics from every dataset:
#   rest  y - E[y | other items], cases ordered by that expectation (rest_stat.R)
#   pv    5 plausible values, pooled; true: the true latent values; both by fi_one_dataset(), with
#         the random numbers of the study (R = 0, no ML scores), cases ordered by the prediction
# Settings: SIM_WORKERS (default 1, at most 10), SIM_DATASETS (300) and SIM_DATASETS_MISFIT (150)
# per cell, SIM_CELLS (regular expression), and SIM_STORED, a directory that holds results/ and
# results_actions_*/ with the .rds files of the study: then `pv` and `true` of all datasets stored
# there are compared with those of this script. SIM_LAVAAN_LIB as in run_study.R.
#
# Writes results_pilot/rest/<cell>.rds after every cell (not tracked; a run started again computes
# only the datasets that are missing) and, if all cells are complete, results_pilot/pilot_rest.csv,
# one row per cell, kind, statistic (rmsd, q1) and number of bins (`auto`: bin_auto()):
#   datasets, analysed   datasets generated and analysed
#   power, others        rates at which the misfitting item and the other items exceed their critical
#                        value, the 95% quantile of the statistic of the same item over the datasets
#                        with the correct model (the rule of summarise.R). NA for the correct model,
#                        where the rate is 5% by construction. *_se: Monte Carlo standard errors
#                        over the datasets, without the error of the critical value
#   minus_pv             kind rest only: power minus that of pv, on the same datasets, without those
#                        in which one of the two is not a number (q1 of pv when Var(y | scores) is 0
#                        for a whole bin; three factors only); its standard error from the paired
#                        differences (minus_pv_se), and from 1000 bootstrap
#                        samples of the datasets with the misfit and of those with the correct model
#                        (minus_pv_se_boot), which includes the error of both critical values
# The comparison with the study and the tables by cell go to the standard output, tracked as
# results_pilot/pilot_rest.log. All 52 cells took 37 minutes with 10 workers.

source(file.path("dev", "simulations", "item-fit-reference", "common.R"))
options(width = 180)
env_int <- function(name, default) {
  x <- suppressWarnings(as.integer(Sys.getenv(name, as.character(default))))
  if (is.na(x) || x < 1L) stop(name, " must be a positive whole number.", call. = FALSE)
  x
}
workers <- env_int("SIM_WORKERS", 1L)
if (workers > 10L) stop("At most 10 workers.", call. = FALSE)
cells   <- utils::head(fi_cells(), 52L)
cells$n <- ifelse(cells$cond == "correct", env_int("SIM_DATASETS", 300L), env_int("SIM_DATASETS_MISFIT", 150L))
run     <- cells[grepl(Sys.getenv("SIM_CELLS", "."), cells$id), ]
raw_dir <- file.path(FI_DIR, "results_pilot", "rest")
dir.create(raw_dir, showWarnings = FALSE, recursive = TRUE)
file_of <- function(id) file.path(raw_dir, paste0(id, ".rds"))
lav     <- fi_lavaan()
load_cell <- function(id) {
  if (!file.exists(file_of(id))) return(list())
  x <- readRDS(file_of(id))
  if (x$lavaan != lav$version) stop(file_of(id), " was computed with lavaan ", x$lavaan, ".", call. = FALSE)
  x$datasets
}
have <- function(d) vapply(d, `[[`, 0L, "rep")

# Datasets --------------------------------------------------------------------------

one_dataset <- function(cell, rep) {
  t0 <- proc.time()[["elapsed"]]
  d  <- fi_one_dataset(cell, rep, 0L, ml = FALSE)
  if (d$status != "ok") return(list(rep = rep, status = d$status))
  t1 <- proc.time()[["elapsed"]]
  # The same fit again: fi_one_dataset() does not return it
  set.seed(fi_seed(cell, rep))
  fit  <- fi_try_fit(fi_generate(cell)$data, cell)$fit
  t2   <- proc.time()[["elapsed"]]
  rest <- rest_stats(fi_params(fit), fi_fit_data(fit))
  # J x 32 (fi_variants()) for pv and true, J x 16 (fi_stat_variants()) for rest
  list(rep = rep, status = "ok", rest = rest, pv = d$obs[, match("pv", FI_KINDS), ],
       true = d$obs[, match("true", FI_KINDS), ],
       sec = c(study = t1 - t0, rest = proc.time()[["elapsed"]] - t2))
}

todo <- lapply(stats::setNames(nm = run$id), function(id) {
  setdiff(seq_len(run$n[run$id == id]), have(load_cell(id)))
})
if (sum(lengths(todo))) {
  start <- Sys.time()
  cl <- fi_cluster(workers)
  parallel::clusterCall(cl, function(file) sys.source(file, envir = globalenv()), file.path(FI_DIR, "rest_stat.R"))
  parallel::clusterExport(cl, "one_dataset")
  for (i in which(lengths(todo) > 0L)) {
    t0   <- Sys.time()
    cell <- run[i, ]
    new  <- parallel::clusterApplyLB(cl, todo[[i]], function(rep, cell) one_dataset(cell, rep), cell = cell)
    all  <- c(load_cell(cell$id), new)
    saveRDS(list(cell = cell, lavaan = lav$version, datasets = all[order(have(all))]), file_of(cell$id))
    ok  <- Filter(function(d) d$status == "ok", new)
    sec <- function(k) mean(vapply(ok, function(d) d$sec[[k]], 0))
    message(sprintf("%s  %-28s %d datasets, %d not analysed, %.2f s each for pv and true, %.2f s for rest, %.1f min",
                    format(Sys.time(), "%H:%M:%S"), cell$id, length(new), length(new) - length(ok), sec("study"),
                    sec("rest"), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  parallel::stopCluster(cl)
  message(sprintf("%d datasets in %.1f minutes with %d workers, lavaan %s (%s)", sum(lengths(todo)),
                  as.numeric(difftime(Sys.time(), start, units = "mins")), workers, lav$version, lav$source))
}

# Comparison with the stored results of the study -----------------------------------

stored <- Sys.getenv("SIM_STORED")
if (nzchar(stored)) {
  files <- list.files(stored, "[.]rds$", recursive = TRUE)
  files <- files[grepl("^results(_actions_(one04|one12_n300|three09_n300|n1000|crossload))?/[a-z0-9]", files, ignore.case = TRUE) &
                   sub("[.]rds$", "", basename(files)) %in% run$id]
  out <- do.call(rbind, lapply(files, function(f) {
    x   <- readRDS(file.path(stored, f))
    new <- load_cell(x$cell$id)
    r   <- intersect(have(x$datasets), have(new))
    a   <- x$datasets[match(r, have(x$datasets))]
    b   <- new[match(r, have(new))]
    st  <- vapply(a, `[[`, "", "status") == vapply(b, `[[`, "", "status")
    ok  <- which(vapply(a, `[[`, "", "status") == "ok" & vapply(b, `[[`, "", "status") == "ok")
    # Largest relative difference; values that are not finite count as equal if both are
    rel <- function(k) max(0, unlist(lapply(ok, function(i) {
      s <- a[[i]]$obs[, match(k, FI_KINDS), ]
      n <- b[[i]][[k]]
      if (!identical(is.finite(s), is.finite(n))) return(Inf)
      abs(s / n - 1)[is.finite(s) & s != n]
    })))
    data.frame(file = f, lavaan = fi_cell_lavaan(x)$version, datasets = length(r), status_differs = sum(!st),
               pv = rel("pv"), true = rel("true"),
               identical = sum(vapply(ok, function(i) {
                 all(vapply(c("pv", "true"), function(k) {
                   identical(unname(a[[i]]$obs[, match(k, FI_KINDS), ]), unname(b[[i]][[k]]))
                 }, NA))
               }, NA)))
  }))
  cat("\nStatistics of pv and true against the stored results of the study: datasets in both, largest\n",
      "relative difference, datasets that are identical in every bit\n", sep = "")
  print(out, row.names = FALSE, digits = 2)
}

# Power -----------------------------------------------------------------------------

done <- vapply(cells$id, function(id) all(seq_len(cells$n[cells$id == id]) %in% have(load_cell(id))), NA)
if (!all(done)) {
  message(sum(!done), " of 52 cells are not complete: pilot_rest.csv is not written.")
  quit(save = "no")
}
v     <- fi_stat_variants()                         # the first 16 of fi_variants() are by = "pred"
stopifnot(identical(unname(as.list(fi_variants()[1:16, -1L])), unname(as.list(v))))
use   <- which(v$method == "bins")
kinds <- c("rest", "pv", "true")
# Array items x variants x kinds x datasets
values <- function(cell) {
  d  <- utils::head(load_cell(cell$id), cell$n)
  ok <- Filter(function(d) d$status == "ok", d)
  x  <- lapply(ok, function(d) vapply(kinds, function(k) d[[k]][, use], matrix(0, cell$J, length(use))))
  list(n = length(d), x = array(unlist(x), c(cell$J, length(use), length(kinds), length(ok))))
}
quant <- function(x) stats::quantile(x, 1 - FI_ALPHA, names = FALSE, na.rm = TRUE)
rate  <- function(x) {
  x <- x[!is.na(x)]
  c(mean(x), stats::sd(x) / sqrt(length(x)))
}
set.seed(FI_SEED)
B   <- 1000L
out <- do.call(rbind, lapply(unique(cells$design), function(design) {
  d    <- cells[cells$design == design, ]
  null <- values(d[d$cond == "correct", ])
  crit <- apply(null$x, 1:3, quant)
  target <- fi_structure(d$model[1L])$target
  do.call(rbind, lapply(seq_len(nrow(d)), function(i) {
    x <- if (d$cond[i] == "correct") null else values(d[i, ])
    g <- expand.grid(k = seq_along(use), m = seq_along(kinds))
    r <- data.frame(d[i, c("id", "design", "model", "type", "N", "cond", "size")], kind = kinds[g$m],
                    stat = v$stat[use[g$k]], n_bins = v$n_bins[use[g$k]], datasets = x$n,
                    analysed = dim(x$x)[4L], analysed_correct = dim(null$x)[4L], row.names = NULL)
    r[c("power", "power_se", "others", "others_se", "minus_pv", "minus_pv_se", "minus_pv_se_boot")] <- NA_real_
    if (d$cond[i] == "correct") return(r)
    over <- sweep(x$x, 1:3, crit, `>`)
    r[c("power", "power_se")]   <- t(mapply(function(k, m) rate(over[target, k, m, ]), g$k, g$m))
    r[c("others", "others_se")] <- t(mapply(function(k, m) {
      rate(colMeans(matrix(over[-target, k, m, ], d$J[i] - 1L), na.rm = TRUE))
    }, g$k, g$m))
    pv <- match("pv", kinds)
    for (k in seq_along(use)) {
      a <- g$k == k & g$m == match("rest", kinds)
      r[a, c("minus_pv", "minus_pv_se")] <- as.list(rate(over[target, k, 1L, ] - over[target, k, pv, ]))
      x1 <- x$x[target, k, c(1L, pv), ]
      x0 <- null$x[target, k, c(1L, pv), ]
      r$minus_pv_se_boot[a] <- stats::sd(replicate(B, {
        b1 <- sample.int(ncol(x1), replace = TRUE)
        b0 <- sample.int(ncol(x0), replace = TRUE)
        mean(x1[1L, b1] > quant(x0[1L, b0]), na.rm = TRUE) - mean(x1[2L, b1] > quant(x0[2L, b0]), na.rm = TRUE)
      }))
    }
    r
  }))
}))
out <- out[order(match(out$id, cells$id)), ]
num <- c("power", "power_se", "others", "others_se", "minus_pv", "minus_pv_se", "minus_pv_se_boot")
out[num] <- lapply(out[num], round, digits = 4)
out$lavaan <- lav$version
utils::write.csv(out, file.path(FI_DIR, "results_pilot", "pilot_rest.csv"), row.names = FALSE)

# Table of README.md
for (st in c("q1", "rmsd")) {
  w <- out[out$stat == st & out$n_bins == "10" & out$cond != "correct", ]
  k <- function(kind, col = "power") w[[col]][w$kind == kind]
  t <- data.frame(w[w$kind == "rest", c("design", "cond", "analysed")], rest = k("rest"), pv = k("pv"), true = k("true"),
                  minus_pv = k("rest", "minus_pv"), se = k("rest", "minus_pv_se"), se_boot = k("rest", "minus_pv_se_boot"),
                  others_rest = k("rest", "others"), others_pv = k("pv", "others"), others_true = k("true", "others"))
  cat("\n", st, ", 10 bins\n", sep = "")
  print(t, row.names = FALSE, digits = 2)
}
