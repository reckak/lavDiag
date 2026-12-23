# Runner of the study of the resid_qq() envelope: level under a correct model and
# power against one omitted residual covariance, for several candidate test statistics
# and for the test of hopper_plot() (design in envelope_common.R).
#
# Usage, from the repository root:
#   Rscript dev/simulations/resid-qq-envelope/envelope_run.R run <workers> [R_limit]
#   Rscript dev/simulations/resid-qq-envelope/envelope_run.R status
#
# The workers load the INSTALLED lavDiag, so install the current version first:
# devtools::install(upgrade = FALSE). An interrupted run continues with the first
# cell that has no complete result file; `run` and `status` stop if a result file was
# computed with another set of tests (qq_read()). A run with R_limit uses at most that
# many replicates per cell, writes to results_smoke/ and ends with the predicted time of
# the full run. Every run compares the stored values of `ctail10`, the test of resid_qq(),
# and `hopper15`, the test of hopper_plot(), in replicate 1 of every cell with direct calls
# of .resid_qq_reference() and .hopper_reference(), and stops with an error if they are not
# identical (details at qq_check_variant()).
#
# Output in results/: one .rds per cell (not tracked in git) and progress.log. A
# result file is a list with
#   rows      data frame, one row per replicate and variant; columns at QQ_VALUES in
#             envelope_common.R
#   tests     data frame, one row per replicate, variant and test; columns at
#             qq_evaluate() in envelope_common.R. No rows without an envelope
#   z         list with one matrix per variant: ordered observed z-statistics,
#             replicates in rows (NA without an envelope)
#   sec       elapsed seconds per replicate
#   cell, R, n_draws, level, workers, elapsed_min, lavaan, lavDiag, r_version, finished

QQ_DIR <- normalizePath(file.path("dev", "simulations", "resid-qq-envelope"))
source(file.path(QQ_DIR, "envelope_common.R"))

# Tasks of a worker. At top level, so that they carry no other objects along; the study
# code is read from its file once per batch of replicates.
qq_worker <- function(rep, cell, dir) {
  if (!exists("qq_one_rep", envir = globalenv())) {
    assign("QQ_DIR", dir, envir = globalenv())
    sys.source(file.path(dir, "envelope_common.R"), envir = globalenv())
  }
  get("qq_one_rep", envir = globalenv())(cell, rep)
}

# Comparison of replicate 1 in a result file with the engines of the package
qq_check_worker <- function(file, dir) {
  if (!exists("qq_check_engines", envir = globalenv())) {
    assign("QQ_DIR", dir, envir = globalenv())
    sys.source(file.path(dir, "envelope_common.R"), envir = globalenv())
  }
  x <- readRDS(file)
  first <- list(rows = x$rows[x$rows$rep == 1L, ], tests = x$tests[x$tests$rep == 1L, ],
                z = lapply(x$z, function(z) z[1L, ]))
  get("qq_check_engines", envir = globalenv())(x$cell, 1L, first)
}

qq_run <- function(workers, R_limit = NULL) {
  max_workers <- max(1L, parallelly::availableCores() - 1L)
  if (is.na(workers) || workers < 1L || workers > max_workers) {
    stop("<workers> must be between 1 and ", max_workers, " on this machine.", call. = FALSE)
  }
  if (!is.null(R_limit) && (is.na(R_limit) || R_limit < 1L)) {
    stop("[R_limit] must be a positive whole number.", call. = FALSE)
  }
  qq_check_installed()
  out_dir <- if (is.null(R_limit)) QQ_OUT else paste0(QQ_OUT, "_smoke")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  say <- function(...) {
    line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", ...)
    cat(line, "\n", sep = "", file = file.path(out_dir, "progress.log"), append = TRUE)
    message(line)
  }
  g <- qq_cells()
  g$R_run <- if (is.null(R_limit)) g$R else pmin(g$R, R_limit)
  files   <- file.path(out_dir, paste0(g$id, ".rds"))
  # before any computation, because it stops if a file holds other tests
  done    <- qq_done(files)
  say(sprintf("START: %d cells, %d workers, %d draws%s", nrow(g), workers, QQ_N_DRAWS,
              if (is.null(R_limit)) "" else sprintf(", at most %d replicates per cell", R_limit)))

  plan <- future::plan(future::multisession, workers = workers)
  on.exit(future::plan(plan), add = TRUE)
  for (k in seq_len(nrow(g))) {
    cell <- g[k, ]
    R    <- cell$R_run
    file <- files[k]
    if (done[k] == R) {
      say(cell$id, ": already done, skipped")
      next
    }
    t0 <- Sys.time()
    # Every replicate sets its own seeds. future.seed = TRUE would switch the workers
    # to another random number generator and thereby change the datasets.
    res <- future.apply::future_lapply(
      seq_len(R), qq_worker, cell = cell, dir = QQ_DIR,
      future.seed = NULL, future.globals = FALSE
    )
    elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    rows  <- do.call(rbind, lapply(res, `[[`, "rows"))
    tests <- do.call(rbind, lapply(res, `[[`, "tests"))
    m     <- choose(cell$p, 2)
    z     <- lapply(stats::setNames(nm = qq_variants(cell$type)$variant), function(v) {
      do.call(rbind, lapply(res, function(x) if (is.null(x$z[[v]])) rep(NA_real_, m) else x$z[[v]]))
    })
    sec   <- vapply(res, `[[`, 0, "sec")
    out   <- list(rows = rows, tests = tests, z = z, sec = sec, cell = cell, R = R,
                  n_draws = QQ_N_DRAWS, level = QQ_LEVEL, workers = workers, elapsed_min = elapsed,
                  lavaan = as.character(utils::packageVersion("lavaan")),
                  lavDiag = as.character(utils::packageVersion("lavDiag")),
                  r_version = R.version.string, finished = Sys.time())
    tmp <- paste0(file, ".tmp")
    saveRDS(out, tmp)
    file.rename(tmp, file)
    n <- function(s) sum(rows$status == s)
    say(sprintf(paste0("%s: R = %d; %d of %d envelopes (without: %d not converged, %d fit errors, ",
                       "%d engine errors); %d replicates with a negative variance; ",
                       "%.2f s per replicate, %.1f min"),
                cell$id, R, n("ok"), nrow(rows), n("nonconverged"), n("fit_error"), n("engine_error"),
                length(unique(rows$rep[rows$neg_var %in% 1])), mean(sec), elapsed))
  }
  check <- do.call(rbind, future.apply::future_lapply(
    files, qq_check_worker, dir = QQ_DIR, future.seed = NULL, future.globals = FALSE
  ))
  qq_check_report(check, say)
  say("ALL DONE")
  if (!is.null(R_limit)) qq_predict(out_dir)
  invisible(TRUE)
}

# Predicted time of the full run from the seconds per replicate of the runs in
# `out_dir`. The seconds were measured with the workers of that run; with more workers
# than physical cores every replicate takes longer, which the prediction ignores.
qq_predict <- function(out_dir) {
  g <- qq_cells()
  x <- lapply(file.path(out_dir, paste0(g$id, ".rds")), readRDS)
  g$sec     <- vapply(x, function(x) mean(x$sec), 0)
  g$cpu_min <- g$sec * g$R / 60
  b <- stats::aggregate(cbind(cells = 1, cpu_min) ~ block, g, sum)
  b$sec_per_rep <- stats::aggregate(sec ~ block, g, mean)$sec
  b <- rbind(b, data.frame(block = "all", cells = sum(b$cells), cpu_min = sum(b$cpu_min), sec_per_rep = NA))
  for (w in unique(c(x[[1]]$workers, 8L))) b[[paste0("min_", w, "_workers")]] <- b$cpu_min / w
  b[-1] <- round(b[-1], 1)
  cat("\nFull run, predicted from the seconds per replicate measured with", x[[1]]$workers, "workers:\n")
  print(b, row.names = FALSE)
  invisible(b)
}

qq_status <- function(out_dir = QQ_OUT) {
  g <- qq_cells()
  g$done <- qq_done(file.path(out_dir, paste0(g$id, ".rds")))
  print(g[c("idx", "id", "block", "R", "done")], row.names = FALSE)
  cat(sprintf("%d of %d cells complete\n", sum(g$done == g$R), nrow(g)))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  mode <- if (length(args)) args[1] else ""
  num  <- function(i) suppressWarnings(as.integer(args[i]))
  if (mode == "run" && length(args) %in% 2:3) {
    qq_run(num(2), if (length(args) == 3L) num(3))
  } else if (mode == "status") {
    qq_status()
  } else {
    stop("Usage: envelope_run.R run <workers> [R_limit] | status", call. = FALSE)
  }
}
