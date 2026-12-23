# Plain ML fits with missing data or with standard errors from the observed information: do
# the references of resid_qq() and hopper_plot() hold their level?
#
# envelope_missing.R fits every dataset with estimator = "MLR". This script fits the same
# datasets with plain ML, i.e. estimator = "ML" and standard errors that are not robust.
# resid_qq() offered reference = "normal" for all of these fits when the first six cells were
# run, unlike for MLR, and the main study has them with complete data and the expected
# information only (`A_normal`). It now stops if values are missing or if the standard errors
# use the observed information (dev/decisions.md, entry 30).
#
# Design
#   datasets      those of envelope_missing.R with the correct model: normal data, N = 300, 9
#                 or 30 indicators; complete, MCAR and MAR. The seeds of the data and of the
#                 draws are the same (miss_data(), miss_seed()), so the replicates 1, 2, ...
#                 of both studies can be compared
#   fits          `default`   missing = "ml" for MCAR and MAR, which makes lavaan use the
#                             observed information, and listwise deletion for complete
#                             data, with the expected information
#                 `ml`        complete data with missing = "ml": the observed information,
#                             although no value is missing
#                 `observed`  complete data with information = "observed"
#                 The last two were added after the first six cells had been run. They use
#                 the datasets and the seeds of the complete cell with the default fit. The
#                 estimates of the three fits agree, but not the standard errors. The
#                 simulated curves of `ml` are other draws in spite of the same seed,
#                 because lavaan adds a mean structure to the model
#   variants      the rows of MISS_VARIANTS in envelope_missing.R
#                   robust   reference = "robust", information = "observed"
#                   hybrid   reference = "robust", information = "expected", the default
#                   normal   reference = "normal"
#   tests         `ctail10`, the statistic of resid_qq(), and `hopper15`, the test of
#                 hopper_plot() (QQ_TESTS in envelope_common.R), level 0.95, 2000 draws
#   replicates    1000 per cell with 9 indicators, 300 with 30
#
# Usage, from the repository root:
#   Rscript dev/simulations/resid-qq-envelope/envelope_missing_ml.R run <workers> [R_limit]
#   Rscript dev/simulations/resid-qq-envelope/envelope_missing_ml.R summary [smoke]
#
# The workers load the INSTALLED lavDiag; the script stops if its helper functions differ
# from those in R/. An interrupted run continues with the first cell that has no complete
# result file. A run with R_limit uses at most that many replicates per cell, writes to
# results_missing_ml_smoke/ and ends with the predicted time of the full run. Every run
# compares both tests in replicate 1 of every cell with .resid_qq_reference() and
# .hopper_reference() (qq_check_variant() in envelope_common.R), stops with an error if they
# are not identical, and writes the summary.
#
# Output in results_missing_ml/: one .rds per cell (not tracked in git), progress.log and
# summary.csv (columns: see ml_summary_rows()). A result file is a list with
#   rows    data frame, one row per replicate and variant; columns at ML_VALUES
#   tests   data frame, one row per replicate, variant and test: rep, variant, statistic,
#           p_value, n_out (number of points outside the envelope). No rows without an
#           envelope
#   z       matrix with the ordered observed z-statistics, replicates in rows (the same for
#           all variants; NA without an envelope for `robust`)
#   sec     elapsed seconds per replicate
#   cell, R, n_draws, level, workers, elapsed_min, lavaan, lavDiag, r_version, finished

QQ_DIR <- normalizePath(file.path("dev", "simulations", "resid-qq-envelope"))
if (!exists("miss_one_rep")) source(file.path(QQ_DIR, "envelope_missing.R"))

ML_OUT   <- file.path(QQ_DIR, "results_missing_ml")
ML_TESTS <- c("ctail10", "hopper15")

# MISS_VARIANTS for the fits of a cell. `in_package`: does resid_qq() offer the variant for
# these fits? It offers `normal` only in the complete cells fitted with listwise deletion and
# the expected information. In the other cells it stops, because values are missing or the
# standard errors use the observed information; qq_prepare() in envelope_common.R then
# prepares the variant
ml_variants <- function(cell) {
  v <- MISS_VARIANTS
  v$in_package <- v$variant != "normal" | cell$data == "complete" & cell$fit == "default"
  v
}

ml_cells <- function() {
  g     <- miss_cells()                      # keeps idx and pop, which determine the seeds
  g     <- g[g$truth == "null", ]
  g$R   <- ifelse(g$p == 9L, 1000L, 300L)
  g$fit <- "default"
  more  <- lapply(c("ml", "observed"), function(fit) {
    m     <- g[g$data == "complete", ]
    m$fit <- fit
    m$id  <- sprintf("p%02d_complete_%s_null", m$p, fit)
    m
  })
  g <- do.call(rbind, c(list(g), more))
  rownames(g) <- NULL
  g
}

# ---- one replicate --------------------------------------------------------------

ml_fit <- function(dat, cell) {
  lavaan::cfa(miss_model(cell$p), data = dat, estimator = "ML", baseline = FALSE,
              missing     = if (cell$data != "complete" || cell$fit == "ml") "ml" else "listwise",
              information = if (cell$fit == "observed") "observed" else "default")
}

# Columns stored per replicate and variant (`rows`):
#   rep, variant
#   status, message   as in envelope_common.R (QQ_VALUES)
#   missing           share of missing values among all values of the dataset
#   neg_var           any negative variance estimate
#   mcar_warning      1 if the package warned that values are assumed to be missing completely
#                     at random, else 0 (the warning is not part of `message`)
#   mean_z, sd_z, mean_sd_sim, hopper_abs_cor, hopper_limit
#                     as in envelope_common.R (QQ_VALUES)
ML_VALUES <- c("neg_var", "mcar_warning", "mean_z", "sd_z", "mean_sd_sim", "hopper_abs_cor",
               "hopper_limit")

ml_row <- function(rep, variant, status, message, missing, values = NULL) {
  v <- stats::setNames(rep(NA_real_, length(ML_VALUES)), ML_VALUES)
  stopifnot(names(values) %in% ML_VALUES)
  v[names(values)] <- values
  data.frame(rep = rep, variant = variant, status = status, message = message,
             missing = missing, as.list(v))
}

# One dataset, its fit, all variants and both tests: `rows`, `tests`, `z`, `sec`, see the
# header
ml_one_rep <- function(cell, rep) {
  t0       <- proc.time()[["elapsed"]]
  ns       <- asNamespace("lavDiag")
  dat      <- miss_data(cell, rep)
  missing  <- mean(is.na(dat))
  seed     <- miss_seed(cell, rep)
  offered  <- ml_variants(cell)
  variants <- offered$variant
  done     <- function(rows, tests = NULL, z = NULL) {
    list(rows = do.call(rbind, rows), tests = do.call(rbind, tests), z = z,
         sec = proc.time()[["elapsed"]] - t0)
  }
  no_fit <- function(status, message) {
    done(lapply(variants, function(i) ml_row(rep, i, status, message, missing)))
  }

  fit <- qq_catch(ml_fit(dat, cell))
  if (!is.na(fit$error)) return(no_fit("fit_error", fit$error))
  if (!isTRUE(lavaan::lavInspect(fit$value, "converged"))) return(no_fit("nonconverged", fit$warnings))
  est     <- lavaan::parameterEstimates(fit$value, se = FALSE)
  neg_var <- any(est$est[est$op == "~~" & est$lhs == est$rhs] < 0)
  cor     <- lavaan::lavResiduals(fit$value, type = "cor.bentler", se = FALSE, zstat = FALSE,
                                  summary = FALSE)$cov
  # as in resid_cor(); the two triangles differ by rounding errors
  cor <- cor[upper.tri(cor)]

  rows <- tests <- list()
  z    <- NULL
  for (j in seq_along(variants)) {
    i      <- variants[j]
    mcar   <- 0
    x <- qq_catch({
      prep <- qq_prepare(fit$value, offered[j, ], on_mcar = function(w) mcar <<- 1)
      list(envelope = get(".resid_qq_envelope", ns)(prep, QQ_LEVEL, MISS_N_DRAWS, seed),
           sim      = withr::with_seed(seed, get(".resid_qq_curves", ns)(prep, MISS_N_DRAWS)),
           hopper   = qq_hopper(cor, prep, MISS_N_DRAWS, seed))
    })
    of_fit <- c(neg_var = neg_var, mcar_warning = mcar)
    if (!is.na(x$error)) {
      rows[[i]] <- ml_row(rep, i, "engine_error", x$error, missing, of_fit)
      next
    }
    e <- x$value$envelope
    h <- x$value$hopper
    s <- x$value$sim
    w <- stats::na.omit(c(fit$warnings, x$warnings))
    rows[[i]] <- ml_row(
      rep, i, "ok", if (length(w)) paste(w, collapse = " | ") else NA_character_, missing,
      c(of_fit, mean_z = mean(e$z), sd_z = stats::sd(e$z),
        mean_sd_sim = mean(sqrt(rowSums((s - rowMeans(s))^2) / (ncol(s) - 1))),
        hopper_abs_cor = h$abs_cor, hopper_limit = h$limit)
    )
    tests[[i]] <- data.frame(
      rep = rep, variant = i, statistic = ML_TESTS, p_value = c(e$p_value[1L], h$p_value),
      n_out = c(sum(e$z < e$lower | e$z > e$upper, na.rm = TRUE), h$n_out)
    )
    if (i == "robust") z <- e$z
  }
  done(unname(rows), unname(tests), z)
}

# Does replicate 1 in a result file agree exactly with the engines of the package? One row
# per variant with an envelope, see qq_check_variant()
ml_check <- function(file) {
  x    <- readRDS(file)
  # the first six files were written before the cells had a column `fit`
  cell <- ml_cells()[ml_cells()$id == x$cell$id, ]
  v    <- ml_variants(cell)
  rows <- x$rows[x$rows$rep == 1L & x$rows$status == "ok", ]
  if (!nrow(rows)) return(NULL)
  fit  <- suppressWarnings(ml_fit(miss_data(cell, 1L), cell))
  do.call(rbind, lapply(seq_len(nrow(rows)), function(j) {
    i <- rows$variant[j]
    data.frame(cell = cell$id, qq_check_variant(
      fit, v[v$variant == i, ], miss_seed(cell, 1L), MISS_N_DRAWS,
      rows[j, ], x$tests[x$tests$rep == 1L & x$tests$variant == i, ], x$z[1L, ]
    ))
  }))
}

# ---- runner -------------------------------------------------------------------

# As miss_worker() and miss_lapply() in envelope_missing.R, for the functions of this file
ml_worker <- function(x, f, root, ...) {
  if (!exists("ml_one_rep", envir = globalenv())) {
    owd <- setwd(root)
    on.exit(setwd(owd))
    sys.source(file.path("dev", "simulations", "resid-qq-envelope", "envelope_missing_ml.R"),
               envir = globalenv())
  }
  get(f, envir = globalenv())(x, ...)
}
ml_rep_task <- function(rep, cell) ml_one_rep(cell, rep)

ml_lapply <- function(x, f, ...) {
  future.apply::future_lapply(x, ml_worker, f = f, root = getwd(), ...,
                              future.seed = NULL, future.globals = FALSE)
}

ml_run <- function(workers, R_limit = NULL) {
  max_workers <- max(1L, parallelly::availableCores() - 1L)
  if (is.na(workers) || workers < 1L || workers > max_workers) {
    stop("<workers> must be between 1 and ", max_workers, " on this machine.", call. = FALSE)
  }
  if (!is.null(R_limit) && (is.na(R_limit) || R_limit < 1L)) {
    stop("[R_limit] must be a positive whole number.", call. = FALSE)
  }
  qq_check_installed()
  out_dir <- if (is.null(R_limit)) ML_OUT else paste0(ML_OUT, "_smoke")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  say <- function(...) {
    line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", ...)
    cat(line, "\n", sep = "", file = file.path(out_dir, "progress.log"), append = TRUE)
    message(line)
  }
  g       <- ml_cells()
  g$R_run <- if (is.null(R_limit)) g$R else pmin(g$R, R_limit)
  files   <- file.path(out_dir, paste0(g$id, ".rds"))
  say(sprintf("START: %d cells, %d workers, %d draws%s", nrow(g), workers, MISS_N_DRAWS,
              if (is.null(R_limit)) "" else sprintf(", at most %d replicates per cell", R_limit)))

  plan <- future::plan(future::multisession, workers = workers)
  on.exit(future::plan(plan), add = TRUE)
  for (k in seq_len(nrow(g))) {
    cell <- g[k, ]
    R    <- cell$R_run
    if (file.exists(files[k]) && readRDS(files[k])$R == R) {
      say(cell$id, ": already done, skipped")
      next
    }
    t0      <- Sys.time()
    # Every replicate sets its own seeds
    res     <- ml_lapply(seq_len(R), "ml_rep_task", cell = cell)
    elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    rows    <- do.call(rbind, lapply(res, `[[`, "rows"))
    sec     <- vapply(res, `[[`, 0, "sec")
    m       <- choose(cell$p, 2)
    out <- list(
      rows  = rows,
      tests = do.call(rbind, lapply(res, `[[`, "tests")),
      z     = do.call(rbind, lapply(res, function(x) if (is.null(x$z)) rep(NA_real_, m) else x$z)),
      sec = sec, cell = cell, R = R, n_draws = MISS_N_DRAWS, level = QQ_LEVEL, workers = workers,
      elapsed_min = elapsed, lavaan = as.character(utils::packageVersion("lavaan")),
      lavDiag = as.character(utils::packageVersion("lavDiag")), r_version = R.version.string,
      finished = Sys.time()
    )
    tmp <- paste0(files[k], ".tmp")
    saveRDS(out, tmp)
    file.rename(tmp, files[k])
    n <- function(s) sum(rows$status == s)
    say(sprintf(paste0("%s: R = %d; %d of %d envelopes (without: %d not converged, %d fit errors, ",
                       "%d engine errors); %d replicates with a negative variance; %d MCAR ",
                       "warnings; %.1f %% missing; %.2f s per replicate, %.1f min"),
                cell$id, R, n("ok"), nrow(rows), n("nonconverged"), n("fit_error"), n("engine_error"),
                length(unique(rows$rep[rows$neg_var %in% 1])), sum(rows$mcar_warning, na.rm = TRUE),
                100 * mean(rows$missing), mean(sec), elapsed))
  }

  qq_check_report(do.call(rbind, ml_lapply(files, "ml_check")), say)
  say("ALL DONE")
  ml_summary(out_dir)
  if (!is.null(R_limit)) ml_predict(out_dir)
  invisible(TRUE)
}

# As miss_predict() in envelope_missing.R
ml_predict <- function(out_dir) {
  g <- ml_cells()
  g$sec_per_rep    <- vapply(file.path(out_dir, paste0(g$id, ".rds")), function(f) mean(readRDS(f)$sec), 0)
  g$min_10_workers <- g$sec_per_rep * g$R / 60 / 10
  cat("\nFull run with 10 workers, predicted from the seconds per replicate of this run:\n")
  print(data.frame(g[c("id", "R")], round(g[c("sec_per_rep", "min_10_workers")], 2)), row.names = FALSE)
  cat(sprintf("Total: %.0f min\n", sum(g$min_10_workers)))
}

# ---- summary ------------------------------------------------------------------

# summary.csv, one row per cell, variant and test. A replicate is "used" if the fit
# converged and the envelope could be computed; replicates with a negative variance
# estimate are used.
#   cell, p, data, N, variant, reference, information, statistic   see the header. `cell`
#                    distinguishes the three fits of the complete data: p.._complete_null,
#                    p.._complete_ml_null and p.._complete_observed_null
#  Depending on the test:
#   rej, se_rej, se_nominal, n_rej, used, rej_admissible
#                    as in miss_summary_rows() of envelope_missing.R
#  Not depending on the test:
#   R                replicates run
#   n_nonconverged, n_fit_error, n_engine_error
#                    replicates without an envelope, by reason
#   n_neg_var        replicates with a negative variance estimate
#   n_mcar_warning   replicates with the warning that values are assumed to be missing
#                    completely at random
#   missing          mean share of missing values among all values
#   mean_z, sd_z     mean and standard deviation of the observed z-statistics within a
#                    dataset, averaged over the replicates
#   mean_sd_sim      the same standard deviation under the reference. For a correct model it
#                    should agree with sd_z
#   hopper_abs_cor, hopper_limit
#                    largest absolute residual correlation and the simultaneous limit of
#                    `hopper15` for it, averaged over the replicates
#   sec              mean elapsed seconds per replicate (data, fit, all variants and tests)
ml_summary_rows <- function(x, v) {
  a <- x$rows[x$rows$variant == v$variant, ]
  u <- a[a$status == "ok", ]
  n <- nrow(u)
  common <- data.frame(
    R = x$R,
    n_nonconverged = sum(a$status == "nonconverged"),
    n_fit_error    = sum(a$status == "fit_error"),
    n_engine_error = sum(a$status == "engine_error"),
    n_neg_var      = sum(a$neg_var, na.rm = TRUE),
    n_mcar_warning = sum(a$mcar_warning > 0, na.rm = TRUE),
    missing        = round(mean(a$missing), 3),
    mean_z         = round(mean(u$mean_z), 4),
    sd_z           = round(mean(u$sd_z), 3),
    mean_sd_sim    = round(mean(u$mean_sd_sim), 3),
    hopper_abs_cor = round(mean(u$hopper_abs_cor), 4),
    hopper_limit   = round(mean(u$hopper_limit), 4),
    sec            = round(mean(x$sec), 2)
  )
  do.call(rbind, lapply(ML_TESTS, function(s) {
    t <- x$tests[x$tests$variant == v$variant & x$tests$statistic == s, ]
    stopifnot(length(t$rep) == n, t$rep == u$rep)
    rej <- t$p_value <= 1 - x$level
    if (any((t$n_out > 0) != rej)) {
      warning(x$cell$id, ", ", v$variant, ", ", s,
              ": p-value and envelope disagree in some replicates.", call. = FALSE)
    }
    data.frame(
      cell = x$cell$id, p = x$cell$p, data = x$cell$data, N = MISS_N,
      variant = v$variant, reference = v$reference, information = v$information, statistic = s,
      rej            = round(mean(rej), 4),
      se_rej         = round(sqrt(mean(rej) * (1 - mean(rej)) / n), 4),
      se_nominal     = round(sqrt(0.05 * 0.95 / n), 4),
      n_rej          = sum(rej),
      used           = n,
      rej_admissible = round(mean(rej[u$neg_var == 0]), 4),
      common
    )
  }))
}

ml_summary <- function(out_dir = ML_OUT) {
  g     <- ml_cells()
  files <- file.path(out_dir, paste0(g$id, ".rds"))
  found <- file.exists(files)
  if (!any(found)) stop("No results in ", basename(out_dir), ".", call. = FALSE)
  if (!all(found)) message("Cells without results: ", paste(g$id[!found], collapse = ", "))
  res <- lapply(files[found], readRDS)
  tab <- do.call(rbind, lapply(res, function(x) {
    do.call(rbind, lapply(seq_len(nrow(MISS_VARIANTS)), function(j) {
      ml_summary_rows(x, MISS_VARIANTS[j, ])
    }))
  }))
  utils::write.csv(tab, file.path(out_dir, "summary.csv"), row.names = FALSE)

  op <- options(width = 250)
  on.exit(options(op))
  print(tab[c("cell", "variant", "statistic", "rej", "se_rej", "used", "rej_admissible", "n_neg_var",
              "n_mcar_warning", "missing", "mean_z", "sd_z", "mean_sd_sim", "hopper_abs_cor",
              "hopper_limit", "sec")], row.names = FALSE)
  messages <- do.call(rbind, lapply(res, function(x) {
    r <- x$rows[!is.na(x$rows$message), ]
    if (nrow(r)) data.frame(cell = x$cell$id, r[c("variant", "status", "message")])
  }))
  if (!is.null(messages)) {
    messages$message <- substr(gsub("\\s+", " ", messages$message), 1L, 150L)
    messages <- stats::aggregate(list(count = rep(1L, nrow(messages))), messages, sum)
    cat("\nErrors and warnings of the fits and of the engine:\n")
    print(messages, row.names = FALSE, right = FALSE)
  }
  invisible(tab)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  mode <- if (length(args)) args[1] else ""
  num  <- function(i) suppressWarnings(as.integer(args[i]))
  if (mode == "run" && length(args) %in% 2:3) {
    ml_run(num(2), if (length(args) == 3L) num(3))
  } else if (mode == "summary" && (length(args) == 1L || identical(args[-1], "smoke"))) {
    ml_summary(if (length(args) == 2L) paste0(ML_OUT, "_smoke") else ML_OUT)
  } else {
    stop("Usage: envelope_missing_ml.R run <workers> [R_limit] | summary [smoke]", call. = FALSE)
  }
}
