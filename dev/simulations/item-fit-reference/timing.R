# Step 0: elapsed time of every step of the pipeline, one R process.
#   Rscript dev/simulations/item-fit-reference/timing.R          (about 15 minutes)
# Writes results_timing/timing.csv: one row per cell and step, with the median, the minimum
# and the maximum of `reps` repetitions (a new dataset in each; one for ref<R>_*), in
# seconds, and the version of lavaan. With SIM_LAVAAN_LIB (another lavaan, see README.md) it
# writes timing_fork.csv instead. SIM_CELLS, a regular expression, restricts the designs
# (e.g. _ord_N300). Steps:
#   generate, fit            the observed dataset and its fit
#   simulate                 one replicate from the fitted model
#   fixed_object             lavaan object with fixed parameters for a replicate
#   swap_data                the same by fi_with_data(), used by the study
#   ml_scores, pv_draws      factor_scores(); plausible_values() with 5 draws
#   augment_item_data        augment() as item_data() calls it (with confidence intervals)
#   ml_augment, pv_augment   augment() without intervals: scores; all 5 draws in one call
#   ml_stats, pv_stats       all 32 variants of the statistic, all items; 5 draws for pv
#   refit                    fitting the model to a replicate (for information only)
#   ref<R>_ml_scores, ...    the whole reference of <R> replicates as the study computes it
#                            (ordinal items: every distinct pattern scored once)
#   ref<R>_refit_fit, ...    the same for the refit reference; ref<R>_fixed_total and
#                            ref<R>_refit_total are the sums of the steps of each reference

source(file.path("dev", "simulations", "item-fit-reference", "common.R"))
fi_load()
reps  <- 3L
R_ref <- 20L

cells <- expand.grid(N = c(300L, 1000L), model = c("one04", "one06", "one12", "three09"),
                     type = c("cont", "ord"), KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
cells <- rbind(cells, data.frame(N = 4000L, model = "one20", type = "ord"))
cells$J     <- as.integer(sub("^[a-z]+", "", cells$model))
cells$cond  <- "correct"
cells$size  <- NA_real_
cells$idx   <- 3000L + seq_len(nrow(cells))
cells <- cells[grepl(Sys.getenv("SIM_CELLS", "."), paste0(cells$model, "_", cells$type, "_N", cells$N)), ]

sec <- function(expr) {
  t0 <- proc.time()[["elapsed"]]
  force(expr)
  proc.time()[["elapsed"]] - t0
}
one <- function(cell, rep, with_ref) {
  N   <- cell$N
  fac <- fi_structure(cell$model)$factor
  repeat {
    set.seed(fi_seed(cell, rep))
    t <- c(generate = sec(d <- fi_generate(cell)$data), fit = sec(fit <- fi_fit(d, cell)))
    if (suppressWarnings(lavaan::lavInspect(fit, "post.check"))) break
    rep <- rep + 100L                                  # improper solution: another dataset
  }
  par  <- fi_params(fit)
  info <- lavDiag::model_info(fit)
  t["simulate"] <- sec(y <- fi_replicates(par, N, 1L)$y)
  raw  <- as.data.frame(y)
  t["fixed_object"] <- sec(fi_fixed_object(fit, raw))
  t["swap_data"]    <- sec(for (i in 1:100) f <- fi_with_data(fit, y)) / 100
  t["ml_scores"]    <- sec(fs <- lavDiag::factor_scores(f, info = info, workers = 1L))
  t["pv_draws"]     <- sec(pv <- lavDiag::plausible_values(f, n_draws = FI_N_DRAWS, info = info))
  t["augment_item_data"] <- sec(lavDiag::augment(fit, data = fs, info = info, se_yhat = FALSE,
                                                 ystar = FALSE, pr = FALSE))
  pv$.draw <- NULL
  t["ml_augment"] <- sec(case_ml <- fi_case(fit, info, fs))
  t["pv_augment"] <- sec(case_pv <- fi_case(fit, info, pv))
  t["ml_stats"]   <- sec(fi_stats(case_ml, N, fac))
  t["pv_stats"]   <- sec(fi_stats(case_pv, N, fac))
  t["refit"]      <- sec(fi_fit(raw, cell))
  if (with_ref) {
    x <- fi_one_dataset(cell, rep, R_ref)
    if (x$status != "ok") stop("Dataset not analysed: ", x$status, call. = FALSE)
    steps <- c("ml_scores", "ml_augment", "pv_draws", "pv_augment", "stats")
    keep  <- c("simulate", steps, paste0("refit_", c("fit", steps)))
    t[paste0("ref", R_ref, "_", keep)] <- x$sec[keep]
    t[paste0("ref", R_ref, "_fixed_total")] <- sum(x$sec[c("simulate", steps)])
    t[paste0("ref", R_ref, "_refit_total")] <- sum(x$sec[c("simulate", paste0("refit_", c("fit", steps)))])
  }
  data.frame(cell[c("type", "model", "N")], step = names(t), seconds = unname(t), row.names = NULL)
}
invisible(lapply(unique(cells$type), function(ty) one(cells[cells$type == ty, ][1, ], 99L, TRUE)))   # warm-up

raw <- do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
  big <- cells$N[i] > 1000L
  do.call(rbind, lapply(seq_len(if (big) 1L else reps), function(r) {
    one(cells[i, ], r, with_ref = !big && r == 1L)
  }))
}))
key <- interaction(raw$step, raw$N, raw$model, raw$type, drop = TRUE)
out <- do.call(rbind, lapply(split(raw, factor(key, unique(key))), function(x) {
  data.frame(x[1L, c("type", "model", "N", "step")], reps = nrow(x),
             median = stats::median(x$seconds), min = min(x$seconds), max = max(x$seconds), row.names = NULL)
}))
num <- c("median", "min", "max")
out[num] <- lapply(out[num], round, digits = 4)
out$lavaan <- fi_lavaan()$version
file <- if (nzchar(Sys.getenv("SIM_LAVAAN_LIB"))) "timing_fork.csv" else "timing.csv"
if (nzchar(Sys.getenv("SIM_CELLS"))) file <- sub("[.]csv$", "_part.csv", file)     # never replaces a full one
dir.create(file.path(FI_DIR, "results_timing"), showWarnings = FALSE)
utils::write.csv(out, file.path(FI_DIR, "results_timing", file), row.names = FALSE)
out$cell <- paste(out$model, out$type, out$N, sep = "_")
print(stats::reshape(out[c("step", "cell", "median")], idvar = "step", timevar = "cell",
                     direction = "wide"), row.names = FALSE, digits = 3)
