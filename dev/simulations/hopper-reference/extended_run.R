# Runner of the extended hopper-plot reference study (extended_common.R).
#
# Usage, from the repository root:
#   Rscript dev/simulations/hopper-reference/extended_run.R run   <what> <workers>
#   Rscript dev/simulations/hopper-reference/extended_run.R smoke <what> <workers> <R_limit>
#   Rscript dev/simulations/hopper-reference/extended_run.R status
#   Rscript dev/simulations/hopper-reference/extended_run.R report <what> [results_dir]
# <what> is a block name of ext_blocks() (A, B, ...), "all", or a comma-separated
# list of cell ids. "run" writes to results_extended/, "smoke" to
# results_extended_smoke/ with at most <R_limit> replicates per cell.
#
# One .rds per cell; finished cells are skipped, so an interrupted run can be
# restarted with the same command. Several processes may run different blocks
# at the same time (they share progress.log); the total number of workers of
# all running processes must not exceed 10. A process writes "BLOCK <what>
# DONE" when it has finished and "ALL DONE" when every cell of the design is
# present.

STUDY_DIR <- normalizePath(file.path("dev", "simulations", "hopper-reference"))
source(file.path(STUDY_DIR, "extended_common.R"))

ext_say <- function(log_file, ...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", ...)
  for (i in 1:20) {   # the log is shared between processes
    ok <- tryCatch({
      cat(line, "\n", sep = "", file = log_file, append = TRUE)
      TRUE
    }, error = function(e) FALSE, warning = function(w) FALSE)
    if (ok) break
    Sys.sleep(0.2)
  }
  message(line)
}

# Function sent to the workers. It must live at top level: a function defined
# inside ext_run() would carry that frame (including the results of the
# previous cell) to the workers with every single task, which makes the short
# 9-indicator tasks run almost serially. Its environment is the global one,
# which is not serialized; ext_one_rep() is found on the worker.
ext_worker <- function(rep, cell) ext_one_rep(cell, rep)

ext_resolve <- function(what) {
  g <- ext_cells()
  b <- ext_blocks()
  ids <- if (identical(what, "all")) g$id else if (what %in% names(b)) b[[what]] else
    strsplit(what, ",", fixed = TRUE)[[1]]
  bad <- setdiff(ids, g$id)
  if (length(bad)) stop("unknown cell id(s): ", paste(bad, collapse = ", "), call. = FALSE)
  g[match(ids, g$id), , drop = FALSE]
}

ext_run <- function(what, workers, R_limit = NULL,
                    out_dir = if (is.null(R_limit)) EXT_OUT else paste0(EXT_OUT, "_smoke")) {
  workers <- as.integer(workers)
  if (is.na(workers) || workers < 1L || workers > 10L) {
    stop("`workers` must be between 1 and 10", call. = FALSE)
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  log_file <- file.path(out_dir, "progress.log")
  g <- ext_resolve(what)
  ext_say(log_file, sprintf("START %s: %d cells, %d workers, %d draws%s", what, nrow(g), workers,
                            EXT_N_DRAWS, if (is.null(R_limit)) "" else sprintf(", R_limit = %d", R_limit)))

  cl <- parallel::makeCluster(workers)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterCall(cl, function(study_dir) {
    assign("STUDY_DIR", study_dir, envir = globalenv())
    sys.source(file.path(study_dir, "extended_common.R"), envir = globalenv())
    NULL
  }, STUDY_DIR)

  for (i in seq_len(nrow(g))) {
    cell <- g[i, , drop = FALSE]
    out_file <- file.path(out_dir, paste0(cell$id, ".rds"))
    if (file.exists(out_file)) {
      ext_say(log_file, cell$id, ": already done, skipped")
      next
    }
    R <- if (is.null(R_limit)) cell$R else min(cell$R, as.integer(R_limit))
    t0 <- Sys.time()
    res <- parallel::clusterApplyLB(cl, seq_len(R), ext_worker, cell = cell)
    status <- vapply(res, function(x) x$status, integer(1))
    na_obs <- rep(NA_real_, EXT_K_TOP)
    na_val <- stats::setNames(rep(NA_real_, length(EXT_VAL_NAMES)), EXT_VAL_NAMES)
    obs <- t(vapply(res, function(x) if (is.null(x$obs)) na_obs else x$obs, na_obs))
    val <- lapply(stats::setNames(nm = ext_variants(cell$type)), function(v) {
      t(vapply(res, function(x) if (is.null(x$val[[v]])) na_val else x$val[[v]], na_val))
    })
    elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    sec <- vapply(res, function(x) x$sec, numeric(1))
    out <- list(cell = cell, R = R, n_draws = EXT_N_DRAWS, k_top = EXT_K_TOP,
                status = status, obs = obs,
                eta = vapply(res, function(x) x$eta, numeric(1)),
                qsigma = vapply(res, function(x) x$qsigma, numeric(1)),
                val = val, sec = sec,
                errors = unique(stats::na.omit(vapply(res, function(x) x$err, character(1)))),
                elapsed_min = elapsed, workers = workers,
                lavaan = as.character(utils::packageVersion("lavaan")),
                r_version = R.version.string, finished = Sys.time())
    tmp <- paste0(out_file, ".tmp")
    saveRDS(out, tmp)
    file.rename(tmp, out_file)
    ext_say(log_file, sprintf("%s: R = %d, ok = %d, nonconverged = %d, errors = %d, %.2f s/rep, %.1f min",
                              cell$id, R, sum(status == 1L), sum(status == 0L), sum(status == 2L),
                              mean(sec), elapsed))
  }
  ext_say(log_file, sprintf("BLOCK %s DONE", what))
  if (all(file.exists(file.path(out_dir, paste0(ext_cells()$id, ".rds"))))) {
    ext_say(log_file, "ALL DONE")
  }
  invisible(TRUE)
}

ext_status <- function(out_dir = EXT_OUT) {
  g <- ext_cells()
  done <- file.exists(file.path(out_dir, paste0(g$id, ".rds")))
  b <- ext_blocks()
  g$block <- vapply(g$id, function(id) names(b)[vapply(b, function(x) id %in% x, NA)][1], "")
  g$done <- done
  print(g[, c("idx", "id", "block", "R", "done")], row.names = FALSE)
  cat(sprintf("%d of %d cells done\n", sum(done), nrow(g)))
}

# Integrity report of the result files of a block (or "all"): one row per cell
# and variant with counts, basic range checks and the main rejection rates.
#   na_rows   usable replicates with a missing value in any stored quantity
#   bad_range usable replicates with a p-value outside (0, 1], a rejection flag
#             other than 0 / 1, an observed curve that is not decreasing, or
#             envelope / pointwise limits that are not ordered
ext_report <- function(what = "all", out_dir = EXT_OUT) {
  g <- ext_resolve(what)
  rows <- lapply(seq_len(nrow(g)), function(i) {
    f <- file.path(out_dir, paste0(g$id[i], ".rds"))
    if (!file.exists(f)) {
      return(data.frame(cell = g$id[i], variant = NA, R = NA, R_design = g$R[i], ok = NA, nonconv = NA,
                        errors = NA, na_rows = NA, bad_range = NA, rej_rank1 = NA, rej_two = NA,
                        rej_one = NA, sec_per_rep = NA, elapsed_min = NA, file = "MISSING"))
    }
    x <- readRDS(f)
    ok <- x$status == 1L
    k <- seq_len(x$k_top)
    do.call(rbind, lapply(names(x$val), function(v) {
      r <- x$val[[v]][ok, , drop = FALSE]
      o <- x$obs[ok, , drop = FALSE]
      pcols <- c("p_two_minus", "p_two_plus", "p_one_minus", "p_one_plus", "p_max")
      fcols <- c("rej_two", "rej_one", "rej_two_cons", "rej_one_cons")
      bad <- rowSums(r[, pcols[c(2, 4, 5)], drop = FALSE] <= 0 | r[, pcols[c(2, 4, 5)], drop = FALSE] > 1) > 0 |
        rowSums(r[, pcols[c(1, 3)], drop = FALSE] < 0 | r[, pcols[c(1, 3)], drop = FALSE] >= 1) > 0 |
        rowSums(!(r[, fcols, drop = FALSE] == 0 | r[, fcols, drop = FALSE] == 1)) > 0 |
        rowSums(o[, -1L, drop = FALSE] > o[, -length(k), drop = FALSE]) > 0 |
        rowSums(r[, paste0("e2lo_", k), drop = FALSE] > r[, paste0("pwlo_", k), drop = FALSE] |
                  r[, paste0("pwlo_", k), drop = FALSE] > r[, paste0("med_", k), drop = FALSE] |
                  r[, paste0("med_", k), drop = FALSE] > r[, paste0("pwhi_", k), drop = FALSE] |
                  # The one-sided 95 % envelope may lie BELOW the pointwise 97.5 % limit:
                  # it does whenever its index k_one exceeds 0.025 * n_draws (strongly
                  # dependent ranks), so only median <= one-sided <= two-sided and
                  # pointwise <= two-sided are required.
                  r[, paste0("med_", k), drop = FALSE] > r[, paste0("e1hi_", k), drop = FALSE] |
                  r[, paste0("pwhi_", k), drop = FALSE] > r[, paste0("e2hi_", k), drop = FALSE] |
                  r[, paste0("e1hi_", k), drop = FALSE] > r[, paste0("e2hi_", k), drop = FALSE]) > 0
      data.frame(cell = x$cell$id, variant = v, R = x$R, R_design = g$R[i], ok = sum(ok),
                 nonconv = sum(x$status == 0L), errors = sum(x$status == 2L),
                 na_rows = sum(!stats::complete.cases(r)) + sum(!stats::complete.cases(o)),
                 bad_range = sum(bad, na.rm = TRUE),
                 rej_rank1 = round(mean(r[, "p_max"] <= EXT_ALPHA), 3),
                 rej_two = round(mean(r[, "rej_two"]), 3), rej_one = round(mean(r[, "rej_one"]), 3),
                 sec_per_rep = round(mean(x$sec), 2), elapsed_min = round(x$elapsed_min, 1), file = "ok")
    }))
  })
  out <- do.call(rbind, rows)
  op <- options(width = 220)
  on.exit(options(op))
  print(out, row.names = FALSE)
  errs <- unlist(lapply(g$id, function(id) {
    f <- file.path(out_dir, paste0(id, ".rds"))
    if (file.exists(f)) { e <- readRDS(f)$errors; if (length(e)) paste(id, e, sep = ": ") }
  }))
  cat("\ncells in block:", nrow(g), "; files present:", sum(file.exists(file.path(out_dir, paste0(g$id, ".rds")))),
      "; cells with R below the design:", sum(tapply(out$R < out$R_design, out$cell, any), na.rm = TRUE),
      "; nonconverged:", sum(out$nonconv[!duplicated(out$cell)], na.rm = TRUE),
      "; errors:", sum(out$errors[!duplicated(out$cell)], na.rm = TRUE),
      "; rows with NA:", sum(out$na_rows, na.rm = TRUE), "; rows out of range:", sum(out$bad_range, na.rm = TRUE), "\n")
  cat("error messages:", if (length(errs)) paste0("\n  ", paste(errs, collapse = "\n  ")) else "none", "\n")
  invisible(out)
}

if (sys.nframe() == 0L) {
  a <- commandArgs(trailingOnly = TRUE)
  mode <- if (length(a)) a[1] else "status"
  if (mode == "report") ext_report(if (length(a) > 1) a[2] else "all",
                                   if (length(a) > 2) file.path(STUDY_DIR, a[3]) else EXT_OUT)
  if (mode == "run") ext_run(a[2], a[3])
  if (mode == "smoke") ext_run(a[2], a[3], R_limit = as.integer(a[4]))
  if (mode == "status") ext_status(if (length(a) > 1) file.path(STUDY_DIR, a[2]) else EXT_OUT)
}
