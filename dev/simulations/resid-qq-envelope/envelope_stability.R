# How much do the limits and the p-value of resid_qq() vary between runs, and how long do
# they take, for different numbers of draws? This decides the default of `n_draws`.
#
# Usage, from the repository root:
#   Rscript dev/simulations/resid-qq-envelope/envelope_stability.R <workers> [n_seeds]
#
# Datasets of six cells of the main study with the correct model and N = 500:
#   replicate 1, with every variant that resid_qq() offers (`in_package` at qq_variants()
#     in envelope_common.R);
#   for the default variants also a borderline replicate (STAB_BORDERLINE), because the
#     error of the p-value matters most near .05.
# The part of the engine that depends on the fit (.resid_qq_prepare()) runs once per
# dataset and variant. The draws and the envelope (.resid_qq_envelope(), i.e. the statistic
# `ctail10`) are repeated with the seeds 1, 2, ..., STAB_SEEDS for every number of draws.
# All differences between the repetitions are therefore Monte Carlo error. With the same
# seed, a larger number of draws continues the random numbers of a smaller one, so results
# for different numbers of draws are not independent.
#
# The repetitions run on the workers, the times are measured afterwards in the main
# process while the workers are idle. The script uses the INSTALLED lavDiag. With
# `n_seeds` below STAB_SEEDS the run is a smoke run and writes to results_smoke/,
# otherwise to results/. An interrupted run continues with the first combination of cell,
# variant and replicate that has no result file. The times depend on the machine and on
# what else runs on it.
#
# Output (tables rewritten after every combination). The compared points are the lowest
# and the highest k of the m points, k = ceiling(0.10 m): 4 of 36 or 44 of 435 per tail
#   stability_limits.csv, one row per cell, variant, replicate, n_draws and position
#     position           min, max: outermost points; p05, p95: positions of
#                        qq_positions(); inner_low, inner_high: innermost points of the tails
#     k, z, expected     number of the position, observed z-statistic, N(0, 1) quantile
#     mean_lower, mean_upper, sd_lower, sd_upper
#                        mean and standard deviation of the limits over the seeds
#     half_width         (mean_upper - mean_lower) / 2
#     rel_sd             (sd_lower + sd_upper) / 2 / half_width
#   stability_tests.csv, one row per cell, variant, replicate and n_draws
#     mean_rel_sd, max_rel_sd
#                        mean and maximum of rel_sd over all compared points
#     mean_p, sd_p, min_p, max_p
#                        mean, standard deviation and range of the p-value over the seeds
#     sd_binomial        sqrt(mean_p (1 - mean_p) / n_draws): the standard deviation of the
#                        share of n_draws independent draws, for comparison with sd_p
#     rejected           share of the seeds with p <= 0.05
#     sec_envelope       elapsed seconds of draws plus envelope, median of three runs
#     sec_engine         elapsed seconds of a complete call of .resid_qq_reference(), median
#                        of three runs
#   stability_<cell>_<variant>_<replicate>.rds, both tables of one combination (not
#                        tracked in git)
#   stability.log        start, one line per combination, and the end

QQ_DIR <- normalizePath(file.path("dev", "simulations", "resid-qq-envelope"))
source(file.path(QQ_DIR, "envelope_common.R"))

STAB_CELLS   <- paste0(c("p09_normal", "p09_nonnormal", "p09_ordinal",
                         "p30_normal", "p30_nonnormal", "p30_ordinal"), "_null_N500")
STAB_N_DRAWS <- c(1000L, 2000L, 5000L, 10000L)
STAB_SEEDS   <- 200L

# For each default variant, the replicate of the main study whose stored p-value of
# `ctail10` is closest to .05 (`p`, one run with 5000 draws). With 30 heavy-tailed
# indicators and plain ML no replicate comes near .05.
STAB_BORDERLINE <- data.frame(
  cell      = rep(STAB_CELLS, c(2, 2, 1, 2, 2, 1)),
  variant   = c("A_robust", "B_hybrid", "A_robust", "B_hybrid", "robust",
                "A_robust", "B_hybrid", "A_robust", "B_hybrid", "robust"),
  replicate = c(163L, 705L, 347L, 166L, 373L, 126L, 142L, 269L, 87L, 216L),
  p         = c(.0484, .0504, .0496, .0502, .0504, .0474, .0468, .1708, .0400, .0496)
)

# Task of a worker: p-value and limits of the compared points for one seed and every number
# of draws. At top level and without other functions of this file, so that it carries no
# other objects along
stab_seed <- function(seed, prep, n_draws, level) {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  envelope <- get(".resid_qq_envelope", asNamespace("lavDiag"))
  lapply(n_draws, function(n) {
    x <- envelope(prep, level, n, seed)
    i <- !is.na(x$tail)
    list(p = x$p_value[1], lower = x$lower[i], upper = x$upper[i])
  })
}

stab_time <- function(f) {
  round(stats::median(vapply(1:3, function(seed) system.time(f(seed))[["elapsed"]], 0)), 2)
}

# Both tables for one fit and variant (row of qq_variants())
stab_one <- function(fit, v, n_seeds) {
  ns    <- asNamespace("lavDiag")
  prep  <- qq_prepare(fit, v)
  first <- get(".resid_qq_envelope", ns)(prep, QQ_LEVEL, 1000L, 1L)
  used  <- which(!is.na(first$tail))      # does not depend on the draws in these models
  m     <- nrow(first)
  pos   <- c(min = 1, qq_positions(m)["p05"], inner_low = max(which(first$tail == "lower")),
             inner_high = min(which(first$tail == "upper")), qq_positions(m)["p95"], max = m)
  res <- future.apply::future_lapply(seq_len(n_seeds), stab_seed, prep = prep,
                                     n_draws = STAB_N_DRAWS, level = QQ_LEVEL,
                                     future.seed = NULL, future.globals = FALSE)
  out <- lapply(seq_along(STAB_N_DRAWS), function(i) {
    n     <- STAB_N_DRAWS[i]
    get_i <- function(what) do.call(rbind, lapply(res, function(x) x[[i]][[what]]))
    lower <- get_i("lower")
    upper <- get_i("upper")
    p     <- get_i("p")[, 1L]
    stopifnot(ncol(lower) == length(used))
    half   <- (colMeans(upper) - colMeans(lower)) / 2
    sd_lo  <- apply(lower, 2L, stats::sd)
    sd_up  <- apply(upper, 2L, stats::sd)
    rel_sd <- (sd_lo + sd_up) / 2 / half
    j      <- match(pos, used)
    list(
      limits = data.frame(
        n_draws = n, position = names(pos), k = unname(pos), z = round(first$z[pos], 4),
        expected = round(first$expected[pos], 4), mean_lower = round(colMeans(lower)[j], 4),
        mean_upper = round(colMeans(upper)[j], 4), sd_lower = round(sd_lo[j], 5),
        sd_upper = round(sd_up[j], 5), half_width = round(half[j], 4), rel_sd = round(rel_sd[j], 4)
      ),
      tests = data.frame(
        n_draws = n, n_seeds = n_seeds, mean_rel_sd = round(mean(rel_sd), 4),
        max_rel_sd = round(max(rel_sd), 4), mean_p = round(mean(p), 5),
        sd_p = round(stats::sd(p), 5), min_p = round(min(p), 5), max_p = round(max(p), 5),
        sd_binomial = round(sqrt(mean(p) * (1 - mean(p)) / n), 5),
        rejected = mean(p <= 1 - QQ_LEVEL),
        sec_envelope = stab_time(function(seed) {
          get(".resid_qq_envelope", ns)(prep, QQ_LEVEL, n, seed)
        }),
        sec_engine = stab_time(function(seed) {
          get(".resid_qq_reference", ns)(fit, v$reference, QQ_LEVEL, n, seed, v$information)
        })
      )
    )
  })
  list(limits = do.call(rbind, lapply(out, `[[`, "limits")),
       tests  = do.call(rbind, lapply(out, `[[`, "tests")))
}

stab_run <- function(workers, n_seeds = STAB_SEEDS) {
  max_workers <- max(1L, parallelly::availableCores() - 1L)
  if (is.na(workers) || workers < 1L || workers > max_workers) {
    stop("<workers> must be between 1 and ", max_workers, " on this machine.", call. = FALSE)
  }
  if (is.na(n_seeds) || n_seeds < 2L) stop("[n_seeds] must be at least 2.", call. = FALSE)
  qq_check_installed()
  out_dir <- if (n_seeds < STAB_SEEDS) paste0(QQ_OUT, "_smoke") else QQ_OUT
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  say <- function(...) {
    line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", ...)
    cat(line, "\n", sep = "", file = file.path(out_dir, "stability.log"), append = TRUE)
    message(line)
  }
  g <- qq_cells()
  todo <- do.call(rbind, lapply(STAB_CELLS, function(id) {
    v <- qq_variants(g$type[g$id == id])
    b <- STAB_BORDERLINE[STAB_BORDERLINE$cell == id, ]
    data.frame(cell = id, rbind(
      data.frame(replicate = 1L, v[v$in_package, ]),
      data.frame(replicate = b$replicate, v[match(b$variant, v$variant), ])
    ))
  }))
  say(sprintf("START: %d combinations of cell, variant and replicate, %d workers, %d seeds",
              nrow(todo), workers, n_seeds))
  plan <- future::plan(future::multisession, workers = workers)
  on.exit(future::plan(plan), add = TRUE)
  all_res <- vector("list", nrow(todo))
  for (i in seq_len(nrow(todo))) {
    v    <- todo[i, ]
    file <- file.path(out_dir, sprintf("stability_%s_%s_%d.rds", v$cell, v$variant, v$replicate))
    x    <- if (file.exists(file)) readRDS(file)
    if (is.null(x) || x$tests$n_seeds[1] != n_seeds) {
      t0   <- Sys.time()
      cell <- g[g$id == v$cell, ]
      RNGkind("Mersenne-Twister", "Inversion", "Rejection")
      x    <- stab_one(qq_fit(QQ_EXT$ext_gen_data(cell, v$replicate), cell, v$fit), v, n_seeds)
      x    <- lapply(x, function(d) {
        data.frame(cell = v$cell, variant = v$variant, replicate = v$replicate, d)
      })
      saveRDS(x, file)
      say(sprintf("%s %s, replicate %d: %.1f min", v$cell, v$variant, v$replicate,
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    }
    all_res[[i]] <- x
    for (what in c("limits", "tests")) {
      utils::write.csv(do.call(rbind, lapply(all_res[seq_len(i)], `[[`, what)),
                       file.path(out_dir, paste0("stability_", what, ".csv")), row.names = FALSE)
    }
  }
  say("ALL DONE")
  op <- options(width = 200)
  on.exit(options(op), add = TRUE)
  print(do.call(rbind, lapply(all_res, `[[`, "tests")), row.names = FALSE)
  invisible(all_res)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  num  <- function(i) suppressWarnings(as.integer(args[i]))
  if (!length(args) %in% 1:2) {
    stop("Usage: envelope_stability.R <workers> [n_seeds]", call. = FALSE)
  }
  stab_run(num(1), if (length(args) == 2L) num(2) else STAB_SEEDS)
}
