# Missing data: should the robust reference use the expected information?
#
# For fits with missing = "ml" (full-information ML, FIML), lavaan uses the observed
# information matrix, and so did reference = "robust" when this study was designed. In the
# main study (README.md) this makes the covariance matrix V of the residual correlations
# and lavaan's standard errors too large in finite samples. The expected information avoids
# this, but with missing values it is consistent only if they are missing completely at
# random (MCAR), not if they are missing at random (MAR) (Savalei & Rosseel, 2022, Table 3,
# p. 168; full reference at .resid_cor_acov()). This study measures what the robust
# reference gains and loses with the expected information: the rejection rate of a
# correct model under MCAR and MAR, and the power. The decision that followed is entry 26
# of dev/decisions.md: the argument `information`, "expected" by default.
#
# Populations: normal data, N = 300, three factors with loadings 0.7 and factor
# correlations 0.3, residual variances 0.51
#   p = 9    three indicators per factor, the populations of
#            ../hopper-reference/information_study.R
#   p = 30   ten indicators per factor
#   truth    null     the fitted three-factor model is correct
#            misfit   it omits a residual covariance of 0.20 between the first indicators
#                     of f1 and f2 (p = 9: y1 and y5; p = 30: y1 and y11) and a
#                     cross-loading of 0.30 of the last indicator on f1
# Data; the model is always fitted with estimator = "MLR"
#   complete no missing values
#   MCAR     missing = "ml"; every unit below is missing with probability 0.20
#   MAR      missing = "ml"; every unit below is missing with probability
#            plogis(-1.4 + 1.5 y1); y1 is complete
#   Units: for p = 9 the single variables y4 to y9 (as in information_study.R), for
#   p = 30 the blocks y11-y15, y16-y20, y21-y25 and y26-y30, each missing as a whole
#   (at most 16 patterns of missing values, which keeps FIML fast). Units are missing
#   independently of each other, given y1.
# Variants, with the same fit and the same random numbers
#   robust   reference = "robust", information = "observed": Gamma from the data
#   hybrid   reference = "robust", information = "expected", the default of the package.
#            The divisors are in both cases the standard errors that lavaan displays
#   normal   reference = "normal": normal theory, expected information. hopper_plot()
#            offers it for these fits, resid_qq() does not (`B_normal` at qq_variants() in
#            envelope_common.R); the tests for the Q-Q plot use the preparation of
#            qq_prepare()
# Tests: exactly those of the main study, i.e. the candidates for the Q-Q plot, of which
# resid_qq() uses `ctail10`, and `hopper15` (QQ_TESTS in envelope_common.R), level 0.95,
# 2000 draws.
# Replicates: 2000 per cell for p = 9; for p = 30, 400 (null) and 200 (misfit).
#
# Random numbers: every replicate sets its seeds itself, so the results do not depend on
# the number of workers.
#   data     MISS_SEED_DATA  + 100000 * population + replicate, population = 1, ..., 4
#            (p x truth). The three data conditions of a population therefore start from
#            the same complete dataset, and MCAR and MAR use the same uniform numbers:
#            differences between the conditions are more precise than their rates
#   draws    MISS_SEED_DRAWS + 100000 * cell + replicate, cell = 1, ..., 12
#
# Usage, from the repository root:
#   Rscript dev/simulations/resid-qq-envelope/envelope_missing.R run <workers> [R_limit]
#   Rscript dev/simulations/resid-qq-envelope/envelope_missing.R summary [smoke]
#
# The workers load the INSTALLED lavDiag; the script stops if its helper functions differ
# from those in R/. An interrupted run continues with the first cell that has no complete
# result file; `run` and `summary` stop if a result file was computed with another set of
# tests (qq_read() in envelope_common.R). A run with R_limit uses at most that many
# replicates per cell, writes to results_missing_smoke/ and ends with the predicted time of
# the full run. Every run compares `ctail10` and `hopper15` in replicate 1 of every cell with
# .resid_qq_reference() and .hopper_reference() (qq_check_variant() in envelope_common.R),
# stops with an error if they are not identical, and writes the summary.
#
# Output in results_missing/: one .rds per cell (not tracked in git), progress.log and
# summary.csv (columns: see miss_summary()). A result file is a list with
#   rows      data frame, one row per replicate and variant; columns at QQ_VALUES in
#             envelope_common.R, and `missing`, the share of missing values among all
#             values of the dataset
#   tests     data frame, one row per replicate, variant and test; columns at
#             qq_evaluate() in envelope_common.R. No rows without an envelope
#   z         matrix with the ordered observed z-statistics, replicates in rows (the same
#             for all variants; NA without an envelope for `robust`)
#   sec       elapsed seconds per replicate
#   cell, R, n_draws, level, workers, elapsed_min, lavaan, lavDiag, r_version, finished

QQ_DIR <- normalizePath(file.path("dev", "simulations", "resid-qq-envelope"))
if (!exists("qq_evaluate")) source(file.path(QQ_DIR, "envelope_common.R"))

MISS_OUT        <- file.path(QQ_DIR, "results_missing")
MISS_N          <- 300L
MISS_N_DRAWS    <- 2000L
MISS_SEED_DATA  <- 81000000L
MISS_SEED_DRAWS <- 83000000L

# Columns: see qq_variants()
MISS_VARIANTS <- data.frame(
  variant     = c("robust", "hybrid", "normal"),
  reference   = c("robust", "robust", "normal"),
  information = c("observed", "expected", "expected"),
  in_package  = c(TRUE, TRUE, FALSE)
)

# ---- design -------------------------------------------------------------------

# POP_NULL and POP_MISFIT of ../hopper-reference/information_study.R
MISS_POP_NULL_P09 <- "f1 =~ .7*y1 + .7*y2 + .7*y3; f2 =~ .7*y4 + .7*y5 + .7*y6; f3 =~ .7*y7 + .7*y8 + .7*y9
             f1 ~~ .3*f2 + .3*f3; f2 ~~ .3*f3
             y1 ~~ .51*y1; y2 ~~ .51*y2; y3 ~~ .51*y3; y4 ~~ .51*y4; y5 ~~ .51*y5
             y6 ~~ .51*y6; y7 ~~ .51*y7; y8 ~~ .51*y8; y9 ~~ .51*y9"
MISS_POP_MISFIT_P09 <- paste(MISS_POP_NULL_P09, "; y1 ~~ .20*y5; f1 =~ .30*y9")

# Numbers of the indicators of the three factors
miss_indicators <- function(p) split(seq_len(p), rep(1:3, each = p / 3))

# Population model in lavaan syntax
miss_population <- function(p, truth) {
  if (p == 9L) return(if (truth == "null") MISS_POP_NULL_P09 else MISS_POP_MISFIT_P09)
  y <- miss_indicators(p)
  paste(c(
    vapply(1:3, function(j) paste0("f", j, " =~ ", paste0(".7*y", y[[j]], collapse = " + ")), ""),
    "f1 ~~ .3*f2 + .3*f3; f2 ~~ .3*f3",
    paste0("y", seq_len(p), " ~~ .51*y", seq_len(p)),
    if (truth == "misfit") "y1 ~~ .20*y11; f1 =~ .30*y30"
  ), collapse = "\n")
}

# The fitted model
miss_model <- function(p) {
  y <- miss_indicators(p)
  paste(vapply(1:3, function(j) paste0("f", j, " =~ ", paste0("y", y[[j]], collapse = " + ")), ""),
        collapse = "\n")
}

# Numbers of the variables that are missing together
miss_units <- function(p) if (p == 9L) as.list(4:9) else split(11:30, rep(1:4, each = 5))

miss_cells <- function() {
  g <- expand.grid(data = c("complete", "MCAR", "MAR"), truth = c("null", "misfit"), p = c(9L, 30L),
                   stringsAsFactors = FALSE)
  g$R   <- ifelse(g$p == 9L, 2000L, ifelse(g$truth == "null", 400L, 200L))
  g$idx <- seq_len(nrow(g))
  g$pop <- 2L * (g$p == 30L) + (g$truth == "misfit") + 1L
  g$id  <- sprintf("p%02d_%s_%s", g$p, g$data, g$truth)
  g
}

# ---- one replicate --------------------------------------------------------------

miss_data <- function(cell, rep) {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(MISS_SEED_DATA + 100000L * cell$pop + rep)
  d <- lavaan::simulateData(miss_population(cell$p, cell$truth), sample.nobs = MISS_N)
  if (cell$data != "complete") {
    prob <- if (cell$data == "MCAR") rep(0.20, MISS_N) else stats::plogis(-1.4 + 1.5 * d$y1)
    for (u in miss_units(cell$p)) d[stats::runif(MISS_N) < prob, paste0("y", u)] <- NA
  }
  d
}

miss_fit <- function(dat, cell) {
  lavaan::cfa(miss_model(cell$p), data = dat, estimator = "MLR", baseline = FALSE,
              missing = if (cell$data == "complete") "listwise" else "ml")
}

# Seed of the draws; the same for all variants of a replicate
miss_seed <- function(cell, rep) MISS_SEED_DRAWS + 100000L * cell$idx + rep

# One dataset, its fit, all variants and all tests: `rows`, `tests` (NULL without any
# envelope), `z` (NULL without an envelope for `robust`) and `sec`, see the header
miss_one_rep <- function(cell, rep) {
  t0      <- proc.time()[["elapsed"]]
  curves  <- get(".resid_qq_curves", asNamespace("lavDiag"))
  dat     <- miss_data(cell, rep)
  missing <- mean(is.na(dat))
  seed    <- miss_seed(cell, rep)
  done    <- function(rows, tests = NULL, z = NULL) {
    list(rows = data.frame(do.call(rbind, rows), missing = missing), tests = do.call(rbind, tests),
         z = z, sec = proc.time()[["elapsed"]] - t0)
  }
  no_fit <- function(status, message) {
    done(lapply(MISS_VARIANTS$variant, function(i) qq_row(rep, i, status, message)))
  }

  fit <- qq_catch(miss_fit(dat, cell))
  if (!is.na(fit$error)) return(no_fit("fit_error", fit$error))
  if (!isTRUE(lavaan::lavInspect(fit$value, "converged"))) return(no_fit("nonconverged", fit$warnings))
  est <- lavaan::parameterEstimates(fit$value, se = FALSE)
  cor <- lavaan::lavResiduals(fit$value, type = "cor.bentler", se = FALSE, zstat = FALSE,
                              summary = FALSE)$cov
  # as in resid_cor(); the two triangles differ by rounding errors
  cor <- cor[upper.tri(cor)]
  of_fit <- c(neg_var  = any(est$est[est$op == "~~" & est$lhs == est$rhs] < 0),
              mean_cor = mean(cor))

  rows <- tests <- list()
  z    <- NULL
  for (j in seq_len(nrow(MISS_VARIANTS))) {
    i <- MISS_VARIANTS$variant[j]
    x <- qq_catch({
      prep <- qq_prepare(fit$value, MISS_VARIANTS[j, ])
      sim  <- withr::with_seed(seed, curves(prep, MISS_N_DRAWS))
      qq_evaluate(prep, sim, qq_hopper(cor, prep, MISS_N_DRAWS, seed))
    })
    if (!is.na(x$error)) {
      rows[[i]] <- qq_row(rep, i, "engine_error", x$error, of_fit)
      next
    }
    w <- stats::na.omit(c(fit$warnings, x$warnings))
    rows[[i]]  <- qq_row(rep, i, "ok", if (length(w)) paste(w, collapse = " | ") else NA_character_,
                         c(of_fit, x$value$values))
    tests[[i]] <- data.frame(rep = rep, variant = i, x$value$tests)
    if (i == "robust") z <- prep$points$z
  }
  done(unname(rows), unname(tests), z)
}

# Does replicate 1 in a result file agree exactly with the engines of the package? One row
# per variant with an envelope, see qq_check_variant()
miss_check <- function(file) {
  x    <- readRDS(file)
  cell <- x$cell
  rows <- x$rows[x$rows$rep == 1L & x$rows$status == "ok", ]
  if (!nrow(rows)) return(NULL)
  fit  <- suppressWarnings(miss_fit(miss_data(cell, 1L), cell))
  do.call(rbind, lapply(seq_len(nrow(rows)), function(j) {
    i <- rows$variant[j]
    data.frame(cell = cell$id, qq_check_variant(
      fit, MISS_VARIANTS[MISS_VARIANTS$variant == i, ], miss_seed(cell, 1L), MISS_N_DRAWS,
      rows[j, ], x$tests[x$tests$rep == 1L & x$tests$variant == i, ], x$z[1L, ]
    ))
  }))
}

# ---- runner -------------------------------------------------------------------

# Task of a worker: calls `f`, a function of this file. At top level, so that it carries no
# other objects along; the study code is read from its files once per batch.
miss_worker <- function(x, f, root, ...) {
  if (!exists("miss_one_rep", envir = globalenv())) {
    owd <- setwd(root)
    on.exit(setwd(owd))
    sys.source(file.path("dev", "simulations", "resid-qq-envelope", "envelope_missing.R"),
               envir = globalenv())
  }
  get(f, envir = globalenv())(x, ...)
}
miss_rep_task <- function(rep, cell) miss_one_rep(cell, rep)

miss_lapply <- function(x, f, ...) {
  future.apply::future_lapply(x, miss_worker, f = f, root = getwd(), ...,
                              future.seed = NULL, future.globals = FALSE)
}

miss_run <- function(workers, R_limit = NULL) {
  max_workers <- max(1L, parallelly::availableCores() - 1L)
  if (is.na(workers) || workers < 1L || workers > max_workers) {
    stop("<workers> must be between 1 and ", max_workers, " on this machine.", call. = FALSE)
  }
  if (!is.null(R_limit) && (is.na(R_limit) || R_limit < 1L)) {
    stop("[R_limit] must be a positive whole number.", call. = FALSE)
  }
  qq_check_installed()
  out_dir <- if (is.null(R_limit)) MISS_OUT else paste0(MISS_OUT, "_smoke")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  say <- function(...) {
    line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", ...)
    cat(line, "\n", sep = "", file = file.path(out_dir, "progress.log"), append = TRUE)
    message(line)
  }
  g     <- miss_cells()
  g$R_run <- if (is.null(R_limit)) g$R else pmin(g$R, R_limit)
  files <- file.path(out_dir, paste0(g$id, ".rds"))
  # before any computation, because it stops if a file holds other tests
  done  <- qq_done(files)
  say(sprintf("START: %d cells, %d workers, %d draws%s", nrow(g), workers, MISS_N_DRAWS,
              if (is.null(R_limit)) "" else sprintf(", at most %d replicates per cell", R_limit)))

  plan <- future::plan(future::multisession, workers = workers)
  on.exit(future::plan(plan), add = TRUE)
  for (k in seq_len(nrow(g))) {
    cell <- g[k, ]
    R    <- cell$R_run
    if (done[k] == R) {
      say(cell$id, ": already done, skipped")
      next
    }
    t0      <- Sys.time()
    # Every replicate sets its own seeds, see the header
    res     <- miss_lapply(seq_len(R), "miss_rep_task", cell = cell)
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
                       "%d engine errors); %d replicates with a negative variance; ",
                       "%.1f %% missing; %.2f s per replicate, %.1f min"),
                cell$id, R, n("ok"), nrow(rows), n("nonconverged"), n("fit_error"), n("engine_error"),
                length(unique(rows$rep[rows$neg_var %in% 1])), 100 * mean(rows$missing), mean(sec),
                elapsed))
  }

  qq_check_report(do.call(rbind, miss_lapply(files, "miss_check")), say)
  say("ALL DONE")
  miss_summary(out_dir)
  if (!is.null(R_limit)) miss_predict(out_dir)
  invisible(TRUE)
}

# Predicted time of the full run from the seconds per replicate in `out_dir`, measured with
# the workers and the load of that run
miss_predict <- function(out_dir) {
  g <- miss_cells()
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
#   cell, p, data, truth, N, variant, statistic   see the header and QQ_TESTS
#  Depending on the test:
#   rej, se_rej      rejection rate at the nominal level 0.05 and its Monte Carlo standard
#                    error sqrt(rej (1 - rej) / used). All variants and tests of a cell use
#                    the same datasets, so differences between them are more precise
#   se_nominal       the standard error if the true rate were 0.05
#   n_rej, used      the counts behind rej
#   rej_admissible   rejection rate without the replicates with a negative variance
#   mean_n_out       mean number of points outside among the rejected replicates
#  Not depending on the test, the same in all rows of a cell and variant:
#   R                replicates run
#   n_nonconverged, n_fit_error, n_engine_error
#                    replicates without an envelope, by reason
#   n_neg_var        replicates with a negative variance estimate
#   missing          mean share of missing values among all values
#   mean_z, se_mean_z
#                    mean of the observed z-statistics over the pairs, averaged over the
#                    replicates, and the Monte Carlo standard error of this average
#   sd_mean_z, sd_mean_sim
#                    standard deviation over the replicates of the mean of the observed
#                    z-statistics, and the same quantity under the reference
#   sd_z, mean_sd_sim
#                    standard deviation of the z-statistics within a dataset (mean over the
#                    replicates), and the same quantity under the reference. For a correct
#                    model the two should agree
#   n_mean_cor, se_n_mean_cor
#                    N times the mean residual correlation and its Monte Carlo standard error
#   hopper_abs_cor, hopper_limit
#                    largest absolute residual correlation and the simultaneous limit of
#                    `hopper15` for it, averaged over the replicates
#   diag_leaves      share of replicates in which the diagonal of the Q-Q plot lies outside
#                    the envelope of `full` at some position
#   sec              mean elapsed seconds per replicate (data, fit, all variants and tests)
miss_summary_rows <- function(x, v) {
  a <- x$rows[x$rows$variant == v, ]
  u <- a[a$status == "ok", ]
  n <- nrow(u)
  N <- MISS_N
  common <- data.frame(
    R = x$R,
    n_nonconverged = sum(a$status == "nonconverged"),
    n_fit_error    = sum(a$status == "fit_error"),
    n_engine_error = sum(a$status == "engine_error"),
    n_neg_var      = sum(a$neg_var, na.rm = TRUE),
    missing        = round(mean(a$missing), 3),
    mean_z         = round(mean(u$mean_z), 4),
    se_mean_z      = round(stats::sd(u$mean_z) / sqrt(n), 4),
    sd_mean_z      = round(stats::sd(u$mean_z), 4),
    sd_mean_sim    = round(mean(u$sd_mean_sim), 4),
    sd_z           = round(mean(u$sd_z), 3),
    mean_sd_sim    = round(mean(u$mean_sd_sim), 3),
    n_mean_cor     = round(N * mean(u$mean_cor), 3),
    se_n_mean_cor  = round(N * stats::sd(u$mean_cor) / sqrt(n), 3),
    hopper_abs_cor = round(mean(u$hopper_abs_cor), 4),
    hopper_limit   = round(mean(u$hopper_limit), 4),
    diag_leaves    = round(mean(u$diag_inside == 0), 4),
    sec            = round(mean(x$sec), 2)
  )
  do.call(rbind, lapply(QQ_TESTS, function(s) {
    t <- x$tests[x$tests$variant == v & x$tests$statistic == s, ]
    stopifnot(length(t$rep) == n, t$rep == u$rep)
    rej <- t$p_value <= 1 - x$level
    if (any((t$n_out > 0) != rej)) {
      warning(x$cell$id, ", ", v, ", ", s, ": p-value and envelope disagree in some replicates.",
              call. = FALSE)
    }
    data.frame(
      cell = x$cell$id, p = x$cell$p, data = x$cell$data, truth = x$cell$truth, N = N,
      variant = v, statistic = s,
      rej            = round(mean(rej), 4),
      se_rej         = round(sqrt(mean(rej) * (1 - mean(rej)) / n), 4),
      se_nominal     = round(sqrt(0.05 * 0.95 / n), 4),
      n_rej          = sum(rej),
      used           = n,
      rej_admissible = round(mean(rej[u$neg_var == 0]), 4),
      mean_n_out     = if (any(rej)) round(mean(t$n_out[rej]), 1) else NA,
      common
    )
  }))
}

miss_summary <- function(out_dir = MISS_OUT) {
  g     <- miss_cells()
  files <- file.path(out_dir, paste0(g$id, ".rds"))
  found <- file.exists(files)
  if (!any(found)) stop("No results in ", basename(out_dir), ".", call. = FALSE)
  if (!all(found)) message("Cells without results: ", paste(g$id[!found], collapse = ", "))
  res <- qq_read(files[found])
  tab <- do.call(rbind, lapply(res, function(x) {
    do.call(rbind, lapply(MISS_VARIANTS$variant, function(v) miss_summary_rows(x, v)))
  }))
  utils::write.csv(tab, file.path(out_dir, "summary.csv"), row.names = FALSE)

  op <- options(width = 250)
  on.exit(options(op))
  first <- tab[tab$statistic == QQ_TESTS[1L], ]
  rates <- matrix(tab$rej, ncol = length(QQ_TESTS), byrow = TRUE, dimnames = list(NULL, QQ_TESTS))
  cat("Rejection rates by test:\n")
  print(data.frame(first[c("cell", "variant", "used", "se_nominal")], rates), row.names = FALSE)
  cat("\nValues that do not depend on the test:\n")
  print(first[c("cell", "variant", "R", "n_nonconverged", "n_fit_error", "n_engine_error", "n_neg_var",
                "missing", "mean_z", "se_mean_z", "sd_mean_z", "sd_mean_sim", "sd_z", "mean_sd_sim",
                "n_mean_cor", "se_n_mean_cor", "hopper_abs_cor", "hopper_limit", "diag_leaves", "sec")],
        row.names = FALSE)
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
    miss_run(num(2), if (length(args) == 3L) num(3))
  } else if (mode == "summary" && (length(args) == 1L || identical(args[-1], "smoke"))) {
    miss_summary(if (length(args) == 2L) paste0(MISS_OUT, "_smoke") else MISS_OUT)
  } else {
    stop("Usage: envelope_missing.R run <workers> [R_limit] | summary [smoke]", call. = FALSE)
  }
}
