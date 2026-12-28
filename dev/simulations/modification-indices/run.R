# Simulation study of modification_indices(): level of the p-values and accuracy of the power.
# Design, commands and results: README.md in this directory.
#
# Usage, from the repository root, one R process per cell:
#   Rscript dev/simulations/modification-indices/run.R <cell> <reps> <results-dir>
# <cell> is an id of mi_cells() below. Without arguments the script prints the ids.
#
# Each process loads the code of the working tree with pkgload::load_all(), not the installed
# lavDiag. Output: <results-dir>/<cell>.rds, a list with
#   cell      the row of mi_cells()
#   status    data frame, one row per replicate: rep, seed, status ("ok", "not converged" or
#             "error"), improper (lavaan's check of the solution failed), message (error
#             message or the warnings of the fit and of modification_indices())
#   rows      data frame, one row per replicate and parameter, for the replicates with status
#             "ok": rep and columns of modification_indices()
#   reps, seconds, R, lavaan, finished
# An existing file is not overwritten.

# `data` numbers the sets of data. The seed of a dataset depends on it and on the replicate, so
# that cells with the same number analyse the same data.
mi_cells <- function() {
  utils::read.table(header = TRUE, stringsAsFactors = FALSE, text = "
    cell            study dist   estimator    n groups missing cross data
    normal_ml_300   level normal ML         300      1     0.0  0.00    1
    normal_ml_2g    level normal ML         300      2     0.0  0.00    2
    t5_ml_300       level t5     ML         300      1     0.0  0.00    3
    t5_mlr_300      level t5     MLR        300      1     0.0  0.00    3
    t5_mlr_1000     level t5     MLR       1000      1     0.0  0.00    4
    t5_fiml_300     level t5     MLR        300      1     0.1  0.00    3
    ord_wlsmv_300   level ord    WLSMV      300      1     0.0  0.00    5
    ord_wlsmv_1000  level ord    WLSMV     1000      1     0.0  0.00    6
    pow_normal_ml   power normal ML         300      1     0.0  0.15    7
    pow_t5_mlr      power t5     MLR        300      1     0.0  0.15    8
    pow_ord_wlsmv   power ord    WLSMV      300      1     0.0  0.15    9
  ")
}

mi_model <- "f1 =~ x1 + x2 + x3 + x4\nf2 =~ x5 + x6 + x7 + x8"

# Population correlation matrix: loadings .7, factor correlation .4, and `cross`, the loading of
# x5 on f1. The residual variances make every item variance 1.
mi_sigma <- function(cross) {
  lambda <- cbind(f1 = rep(c(0.7, 0), each = 4), f2 = rep(c(0, 0.7), each = 4))
  lambda[5, "f1"] <- cross
  sigma <- lambda %*% matrix(c(1, 0.4, 0.4, 1), 2) %*% t(lambda)
  diag(sigma) <- 1
  sigma
}

# One dataset of a cell
mi_data <- function(cell, seed) {
  set.seed(seed)
  n <- cell$n * cell$groups
  y <- matrix(stats::rnorm(n * 8L), n, 8L) %*% chol(mi_sigma(cell$cross))
  # multivariate t with 5 df, rescaled from the variance 5 / 3 to 1
  if (cell$dist == "t5") y <- y * sqrt(3 / 5) * sqrt(5 / stats::rchisq(n, df = 5))
  if (cell$dist == "ord") y[] <- findInterval(y, c(-0.8, 0.3, 1.2)) + 1
  if (cell$missing > 0) y[stats::runif(length(y)) < cell$missing] <- NA
  d <- as.data.frame(y)
  names(d) <- paste0("x", 1:8)
  if (cell$groups > 1L) d$g <- rep(paste0("g", seq_len(cell$groups)), each = cell$n)
  d
}

mi_fit <- function(cell, d) {
  # `d` exists before the call. lavaan evaluates its arguments lazily and restores the state of
  # the random number generator, so that data generated in the call would be the same every time.
  force(d)
  args <- list(model = mi_model, data = d, estimator = cell$estimator)
  if (cell$dist == "ord") args$ordered <- paste0("x", 1:8)
  if (cell$groups > 1L) args$group <- "g"
  if (cell$missing > 0) args$missing <- "ml"
  do.call(lavaan::cfa, args)
}

mi_one_rep <- function(cell, rep) {
  seed <- 10000L * cell$data + rep
  messages <- character(0)
  status <- "ok"
  improper <- NA
  rows <- NULL
  d <- mi_data(cell, seed)
  tryCatch(
    withCallingHandlers(
      {
        fit <- mi_fit(cell, d)
        if (lavaan::lavInspect(fit, "converged")) {
          improper <- !lavaan::lavInspect(fit, "post.check")
          # `delta` for loadings is the omitted cross-loading; it matters in the power cells only
          rows <- modification_indices(fit, delta = c("=~" = 0.15, "~~" = 0.1))
          rows <- cbind(rep = rep, as.data.frame(rows))
        } else {
          status <- "not converged"
        }
      },
      warning = function(w) {
        messages <<- c(messages, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) {
      status <<- "error"
      messages <<- c(messages, conditionMessage(e))
    }
  )
  list(
    status = data.frame(rep = rep, seed = seed, status = status, improper = improper,
                        message = paste(unique(messages), collapse = " | ")),
    rows = rows
  )
}

mi_run <- function(id, reps, dir) {
  cell <- mi_cells()[mi_cells()$cell == id, ]
  if (nrow(cell) != 1L) stop("Unknown cell: ", id, call. = FALSE)
  if (is.na(reps) || reps < 2L || reps > 9999L) {
    stop("<reps> must be a whole number between 2 and 9999.", call. = FALSE)
  }
  file <- file.path(dir, paste0(id, ".rds"))
  if (file.exists(file)) stop(file, " exists. Delete it to run the cell again.", call. = FALSE)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)

  start <- proc.time()[["elapsed"]]
  res <- lapply(seq_len(reps), function(rep) mi_one_rep(cell, rep))
  seconds <- proc.time()[["elapsed"]] - start
  status <- do.call(rbind, lapply(res, `[[`, "status"))
  rows <- do.call(rbind, lapply(res, `[[`, "rows"))

  # The replicates must be different datasets
  mi_1 <- lapply(split(rows$mi, rows$rep), sort)
  if (length(mi_1) > 1L && anyDuplicated(mi_1)) {
    stop("Replicates of cell ", id, " have identical modification indices.", call. = FALSE)
  }

  saveRDS(list(cell = cell, status = status, rows = rows, reps = reps, seconds = seconds,
               R = R.version.string, lavaan = utils::packageDescription("lavaan")$Version,
               finished = format(Sys.time(), tz = "UTC", usetz = TRUE)), file)
  message(sprintf("%s: %d replicates, %d ok, %d not converged, %d errors, %.0f s", id, reps,
                  sum(status$status == "ok"), sum(status$status == "not converged"),
                  sum(status$status == "error"), seconds))
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0L) {
  writeLines(mi_cells()$cell)
} else if (length(args) != 3L) {
  stop("Usage: Rscript run.R <cell> <reps> <results-dir>", call. = FALSE)
} else {
  pkgload::load_all(".", quiet = TRUE)
  mi_run(args[1], suppressWarnings(as.integer(args[2])), args[3])
}
