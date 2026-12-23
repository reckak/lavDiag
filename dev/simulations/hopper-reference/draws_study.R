# How much do the limits and the p-value of resid_reference() and hopper_plot() vary between
# runs, and how long does a call take, for different numbers of draws? This is the
# measurement behind the default of `n_draws` and the "Practical notes" of
# ?resid_reference. The same question for resid_qq(): ../resid-qq-envelope/envelope_stability.R.
#
# Usage, from the repository root:
#   Rscript dev/simulations/hopper-reference/draws_study.R <workers> [n_seeds]
#
# Models, both with one group, three factors, estimator = "ML" and complete data:
#   example   the example of ?resid_reference: lavaan::HolzingerSwineford1939, nine
#             indicators, N = 301
#   p30       30 indicators, normal data, N = 500, correct model: replicate 1 of the cell
#             p30_normal_null_N500 of the extended study (extended_common.R)
# resid_reference() is called with its defaults (robust reference, 15 residuals, level
# 0.95) and the seeds 1, 2, ..., DRAWS_SEEDS for every number of draws. The data and the
# model stay the same, so all differences between the calls are Monte Carlo error. With the
# same seed, a larger number of draws continues the random numbers of a smaller one, so
# results for different numbers of draws are not independent.
#
# The repetitions run on the workers, the times are measured afterwards in the main process
# while the workers are idle. The script uses the INSTALLED lavDiag. With `n_seeds` below
# DRAWS_SEEDS the run is a smoke run and writes to results_draws_smoke/, otherwise to
# results_draws/. The times depend on the machine and on what else runs on it.
#
# Output
#   limits.csv, one row per model, n_draws and rank
#     mean_simultaneous, sd_simultaneous, rel_sd_simultaneous
#                        mean and standard deviation of the simultaneous limit over the
#                        seeds, and the second divided by the first
#     mean_pointwise, sd_pointwise, rel_sd_pointwise
#                        the same for the pointwise limit
#   summary.csv, one row per model and n_draws
#     rel_sd_mean, rel_sd_min, rel_sd_max
#                        mean and range of rel_sd_simultaneous over the 15 ranks
#     rel_sd_pointwise   mean of rel_sd_pointwise over the ranks
#     mean_p, sd_p       mean and standard deviation of the p-value over the seeds
#     sec_call           elapsed seconds of resid_reference(), median of five calls
#     sec_resid_cor      elapsed seconds of resid_cor() alone (standard errors of lavaan),
#                        median of five calls; the same call for every n_draws
#   draws.log            start and end of the run, versions

DRAWS_DIR     <- normalizePath(file.path("dev", "simulations", "hopper-reference"))
DRAWS_OUT     <- file.path(DRAWS_DIR, "results_draws")
DRAWS_N_DRAWS <- c(2000L, 5000L, 10000L, 20000L)
DRAWS_SEEDS   <- 200L

draws_fits <- function() {
  ext <- new.env()
  sys.source(file.path(DRAWS_DIR, "extended_common.R"), ext)
  cells <- ext$ext_cells()
  cell  <- cells[cells$id == "p30_normal_null_N500", ]
  stopifnot(nrow(cell) == 1L)
  list(
    example = lavaan::cfa("visual  =~ x1 + x2 + x3
                           textual =~ x4 + x5 + x6
                           speed   =~ x7 + x8 + x9",
                          data = lavaan::HolzingerSwineford1939),
    p30     = lavaan::cfa(ext$ext_model(30L), data = ext$ext_gen_data(cell, 1L))
  )
}

# Task of a worker. At top level and without other functions of this file, so that it
# carries no other objects along
draws_seed <- function(seed, fit, n_draws) {
  x <- lavDiag::resid_reference(fit, n_draws = n_draws, seed = seed)
  list(simultaneous = x$simultaneous, pointwise = x$pointwise, p = x$p_value[1])
}

draws_time <- function(f) {
  round(stats::median(vapply(1:5, function(seed) system.time(f(seed))[["elapsed"]], 0)), 2)
}

draws_run <- function(workers, n_seeds = DRAWS_SEEDS) {
  max_workers <- max(1L, parallelly::availableCores() - 1L)
  if (is.na(workers) || workers < 1L || workers > max_workers) {
    stop("<workers> must be between 1 and ", max_workers, " on this machine.", call. = FALSE)
  }
  if (is.na(n_seeds) || n_seeds < 2L) stop("[n_seeds] must be at least 2.", call. = FALSE)
  out_dir <- if (n_seeds < DRAWS_SEEDS) paste0(DRAWS_OUT, "_smoke") else DRAWS_OUT
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  say <- function(...) {
    line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", ...)
    cat(line, "\n", sep = "", file = file.path(out_dir, "draws.log"), append = TRUE)
    message(line)
  }
  say(sprintf("START: %d workers, %d seeds, %s, lavaan %s, lavDiag %s", workers, n_seeds,
              R.version.string, utils::packageVersion("lavaan"), utils::packageVersion("lavDiag")))
  plan <- future::plan(future::multisession, workers = workers)
  on.exit(future::plan(plan), add = TRUE)

  fits   <- draws_fits()
  limits <- list()
  totals <- list()
  for (model in names(fits)) {
    fit <- fits[[model]]
    sec_resid_cor <- draws_time(function(seed) lavDiag::resid_cor(fit))
    for (n in DRAWS_N_DRAWS) {
      res <- future.apply::future_lapply(seq_len(n_seeds), draws_seed, fit = fit, n_draws = n,
                                         future.seed = NULL, future.globals = FALSE)
      get_all <- function(what) do.call(rbind, lapply(res, `[[`, what))
      stat <- function(m) list(mean = colMeans(m), sd = apply(m, 2L, stats::sd))
      s <- stat(get_all("simultaneous"))
      q <- stat(get_all("pointwise"))
      p <- get_all("p")[, 1L]
      key <- paste(model, n)
      limits[[key]] <- data.frame(
        model = model, n_draws = n, rank = seq_along(s$mean),
        mean_simultaneous = round(s$mean, 5), sd_simultaneous = round(s$sd, 6),
        rel_sd_simultaneous = round(s$sd / s$mean, 5),
        mean_pointwise = round(q$mean, 5), sd_pointwise = round(q$sd, 6),
        rel_sd_pointwise = round(q$sd / q$mean, 5)
      )
      totals[[key]] <- data.frame(
        model = model, n_draws = n, n_seeds = n_seeds,
        rel_sd_mean = round(mean(s$sd / s$mean), 4), rel_sd_min = round(min(s$sd / s$mean), 4),
        rel_sd_max = round(max(s$sd / s$mean), 4), rel_sd_pointwise = round(mean(q$sd / q$mean), 4),
        mean_p = round(mean(p), 5), sd_p = round(stats::sd(p), 5),
        sec_call = draws_time(function(seed) {
          lavDiag::resid_reference(fit, n_draws = n, seed = seed)
        }),
        sec_resid_cor = sec_resid_cor
      )
      say(model, ", ", n, " draws: done")
    }
  }
  limits <- do.call(rbind, limits)
  totals <- do.call(rbind, totals)
  utils::write.csv(limits, file.path(out_dir, "limits.csv"), row.names = FALSE)
  utils::write.csv(totals, file.path(out_dir, "summary.csv"), row.names = FALSE)
  say("ALL DONE")
  op <- options(width = 200)
  on.exit(options(op), add = TRUE)
  print(totals, row.names = FALSE)
  invisible(totals)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  num  <- function(i) suppressWarnings(as.integer(args[i]))
  if (!length(args) %in% 1:2) {
    stop("Usage: draws_study.R <workers> [n_seeds]", call. = FALSE)
  }
  draws_run(num(1), if (length(args) == 2L) num(2) else DRAWS_SEEDS)
}
