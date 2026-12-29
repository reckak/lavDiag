# Design, missing cells and analysis of one dataset for the study of item_fit() with missing data
# (README.md). Sourced by all other scripts; run from the repository root. Sourcing it needs base R
# only; lavDiag and lavaan are needed where datasets are analysed (fm_load()).

FM_DIR <- file.path("dev", "simulations", "item-fit-missing")
FM_REFERENCE <- file.path("dev", "simulations", "item-fit-reference", "common.R")

# Population models, misfits and data generator of ../item-fit-reference/. Only the definitions named
# here are taken from its common.R, into an environment of their own; nothing else of that file is
# run, so that its settings (SIM_REFERENCE, SIM_ML, SIM_LAVAAN_LIB, SIM_MODE) have no effect here.
fm_import <- function() {
  use <- c("FI_CUMPROB", "FI_GROUP2", "FI_SIZES", "fi_is_ord", "fi_thresholds", "fi_n_cat", "fi_items",
           "fi_groups", "fi_gid", "fi_structure", "fi_syntax", "fi_generate")
  env   <- new.env(parent = globalenv())
  found <- character()
  for (e in as.list(parse(FM_REFERENCE, keep.source = FALSE))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-")) && is.name(e[[2L]]) &&
        as.character(e[[2L]]) %in% use) {
      eval(e, env)
      found <- c(found, as.character(e[[2L]]))
    }
  }
  if (!setequal(found, use) || anyDuplicated(found)) {
    stop(FM_REFERENCE, " does not define each of these once: ", paste(use, collapse = ", "), ".", call. = FALSE)
  }
  env
}
FI <- fm_import()

# Settings and versions ---------------------------------------------------------------

fm_env_int <- function(name, default = NA) {
  x <- suppressWarnings(as.integer(Sys.getenv(name, as.character(default))))
  if (is.na(x) || x < 1L) stop(name, " must be a positive whole number.", call. = FALSE)
  x
}

# Directory of the results: SIM_OUT (default "results") in the directory of the study, or in the
# directory SIM_ROOT, which check.R uses to write to a temporary one
fm_out_dir <- function() {
  out <- Sys.getenv("SIM_OUT", "results")
  if (!grepl("^results[A-Za-z0-9_]*$", out)) {
    stop("SIM_OUT must be the name of a directory that starts with `results`, without a path.", call. = FALSE)
  }
  file.path(Sys.getenv("SIM_ROOT", FM_DIR), out)
}

# What the results depend on: versions of lavaan and lavDiag, and the MD5 sum of the code (R/ of the
# package, this file and the one of the generator). Line endings do not matter.
fm_versions <- function() {
  files <- c(sort(list.files("R", pattern = "\\.R$", full.names = TRUE), method = "radix"),
             file.path(FM_DIR, "common.R"), FM_REFERENCE)
  tmp <- tempfile()
  on.exit(unlink(tmp))
  con <- file(tmp, "wb")
  for (f in files) writeLines(c(basename(f), readLines(f, warn = FALSE)), con, sep = "\n", useBytes = TRUE)
  close(con)
  list(lavaan = as.character(utils::packageVersion("lavaan")),
       lavDiag = unname(read.dcf("DESCRIPTION", "Version")[1L]), code = unname(tools::md5sum(tmp)))
}

# All processes, workers too, use the code of the working tree, not an installed lavDiag
fm_load <- function() {
  if (!requireNamespace("pkgload", quietly = TRUE)) stop("pkgload is needed.", call. = FALSE)
  pkgload::load_all(".", quiet = TRUE)
  invisible(fm_versions())
}

# Start `workers` processes that hold the package and the code of the study. They are the only
# parallel part: item_fit() runs with plan = "sequential".
fm_cluster <- function(workers) {
  cores <- as.integer(parallelly::availableCores())
  if (workers > cores) {
    message("SIM_WORKERS = ", workers, ", but only ", cores, " cores are available: using ", cores, ".")
    workers <- cores
  }
  cl <- parallel::makePSOCKcluster(workers)
  loaded <- tryCatch(parallel::clusterCall(cl, function(wd, file) {
    setwd(wd)
    sys.source(file, envir = globalenv())
    get("fm_load", envir = globalenv())()
  }, getwd(), file.path(FM_DIR, "common.R")), error = function(e) {
    parallel::stopCluster(cl)
    stop(e)
  })
  if (!all(vapply(loaded, identical, NA, fm_versions()))) {
    parallel::stopCluster(cl)
    stop("The workers loaded another lavaan or other code than the main process.", call. = FALSE)
  }
  cl
}

# Design ------------------------------------------------------------------------------

FM_ALPHA   <- 0.05
FM_KINDS   <- c("none", "mcar15", "mcar30", "mar")
FM_MAR     <- c(0.10, 0.25, 0.40)      # by the lowest, middle and highest third of item 1
FM_REASONS <- c("missing category", "fit error", "not converged", "improper solution", "item_fit error")

# One row per cell. A base cell is a cell without its kind of missingness. The seeds are computed from
# `base_idx` and the position in FM_KINDS: append base cells and kinds, never insert or reorder them.
fm_cells <- function() {
  g <- rbind(
    expand.grid(cond = c("correct", "quadratic", "ceiling"), N = c(300L, 1000L), type = c("cont", "ord"),
                model = "one06", KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE),
    expand.grid(cond = "correct", N = c(300L, 1000L), type = "ord", model = "one04",
                KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  )
  g$J        <- FI$fi_items(g$model)
  g$size     <- unname(FI$FI_SIZES[cbind(g$type, g$cond)])
  g$base     <- paste(g$model, g$type, paste0("N", g$N), g$cond, sep = "_")
  g$base_idx <- seq_len(nrow(g))
  k <- rep(seq_along(FM_KINDS), times = nrow(g))
  g <- g[rep(seq_len(nrow(g)), each = length(FM_KINDS)), ]
  g$missing <- FM_KINDS[k]
  g$id <- paste(g$model, g$type, paste0("N", g$N), g$missing, g$cond, sep = "_")
  rownames(g) <- NULL
  g[c("id", "base", "base_idx", "model", "J", "type", "N", "missing", "cond", "size")]
}

# Seeds of dataset `rep` (at most 9999): of the complete data (the same for all kinds of
# missingness), of the missing cells, and of item_fit(). The ranges do not overlap, nor do they with
# those of ../item-fit-reference/.
fm_seeds <- function(cell, rep) {
  own  <- 10000L * cell$base_idx + rep
  kind <- 10000000L * match(cell$missing, FM_KINDS)
  20261229L + c(data = 100000000L + own, missing = 200000000L + kind + own,
                item_fit = 300000000L + kind + own)
}

# Data --------------------------------------------------------------------------------

# Probability of every cell to be missing. mar: items 1 and 2 are always observed; the others depend
# on item 1, by its category (three equally likely ones) or by the thirds of its population
# distribution, N(0, 1).
fm_missing_prob <- function(data, cell) {
  p <- matrix(0, nrow(data), ncol(data))
  if (cell$missing == "mar") {
    y1    <- data[[1L]]
    third <- if (FI$fi_is_ord(cell$type)) y1 else findInterval(y1, stats::qnorm(c(1, 2) / 3)) + 1
    p[, -(1:2)] <- FM_MAR[third]
  } else {
    p[] <- c(none = 0, mcar15 = 0.15, mcar30 = 0.30)[[cell$missing]]
  }
  p
}

# Dataset `rep` of a cell: list(complete, data)
fm_data <- function(cell, rep) {
  seeds <- fm_seeds(cell, rep)
  set.seed(seeds[["data"]])
  complete <- FI$fi_generate(cell)$data
  data <- complete
  set.seed(seeds[["missing"]])
  data[matrix(stats::runif(nrow(data) * ncol(data)), nrow(data)) < fm_missing_prob(data, cell)] <- NA
  list(complete = complete, data = data)
}

# Analysis ----------------------------------------------------------------------------

# The model of ../item-fit-reference/ (fi_fit()), as a user with missing data would fit it: FIML for
# continuous items, pairwise deletion for ordinal ones; std.lv = TRUE as there. Standard errors and
# tests are computed, as by default.
fm_fit <- function(data, cell) {
  if (FI$fi_is_ord(cell$type)) {
    lavaan::cfa(FI$fi_syntax(cell$model), data = data, std.lv = TRUE, ordered = TRUE, missing = "pairwise")
  } else {
    lavaan::cfa(FI$fi_syntax(cell$model), data = data, std.lv = TRUE, missing = "ml")
  }
}

# Value of an expression, or its error as a condition, and the messages of its warnings
fm_catch <- function(expr) {
  warned <- character()
  value  <- tryCatch(
    withCallingHandlers(expr, warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    }),
    error = identity
  )
  list(value = value, warnings = warned)
}

#' Fit the model to a dataset and test its items with one call of item_fit()
#'
#' @param data Data frame of the items.
#' @param cell One row of fm_cells().
#' @param seed Seed of item_fit().
#' @param n_sim NULL for the default of item_fit(), as in the study; a small number for check.R.
#' @return List: `status` ("ok" or "not analysed"), `reason` (one of FM_REASONS, else NA), `message` (of
#'   the error, else NA), `share_missing` (of all cells), `cases_used` (by lavaan), `fit_warnings` and
#'   `warnings` (messages of lavaan and of item_fit()), and, if the status is "ok", `items` (the table of
#'   item_fit() without the columns of the groups), `n_sim`, `redrawn` and `n_nonfinite` (its metadata).
fm_analyse <- function(data, cell, seed, n_sim = NULL) {
  out <- list(status = "not analysed", reason = NA_character_, message = NA_character_,
              share_missing = mean(is.na(data)), cases_used = NA_integer_,
              fit_warnings = character(), warnings = character())
  lost <- function(reason, message = NA_character_) {
    out$reason  <- reason
    out$message <- message
    out
  }
  if (FI$fi_is_ord(cell$type)) {
    n_cat <- vapply(data, function(v) length(unique(v[!is.na(v)])), 1L)
    few   <- names(data)[n_cat < FI$fi_n_cat(cell$type)]
    if (length(few)) return(lost("missing category", paste("items:", paste(few, collapse = ", "))))
  }
  f <- fm_catch(fm_fit(data, cell))
  out$fit_warnings <- f$warnings
  if (inherits(f$value, "error")) return(lost("fit error", conditionMessage(f$value)))
  fit <- f$value
  out$cases_used <- sum(lavaan::lavInspect(fit, "nobs"))
  if (!lavaan::lavInspect(fit, "converged")) return(lost("not converged"))
  if (!suppressWarnings(lavaan::lavInspect(fit, "post.check"))) return(lost("improper solution"))

  res <- fm_catch(lavDiag::item_fit(fit, n_sim = n_sim, seed = seed, plan = "sequential", verbose = FALSE))
  out$warnings <- res$warnings
  if (inherits(res$value, "error")) return(lost("item_fit error", conditionMessage(res$value)))
  meta <- attr(res$value, "lavdiag_item_fit_meta")
  out$status <- "ok"
  c(out, list(items = as.data.frame(res$value)[c("item", "n", "n_bins", "rmsd", "q1", "p_value", "p_adjusted")],
              n_sim = meta$n_sim, redrawn = meta$redrawn, n_nonfinite = meta$n_nonfinite))
}

# Dataset `rep` of a cell: list(rep, <results of fm_analyse()>, sec)
fm_one_dataset <- function(cell, rep, n_sim = NULL) {
  t0  <- proc.time()[["elapsed"]]
  res <- fm_analyse(fm_data(cell, rep)$data, cell, seed = fm_seeds(cell, rep)[["item_fit"]], n_sim = n_sim)
  c(list(rep = rep), res, list(sec = proc.time()[["elapsed"]] - t0))
}
