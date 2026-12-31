# Cells, data and analysis of one dataset for the study of the finished person_fit() (README.md). Sourced by all
# other scripts; run from the repository root. Sourcing it needs base R only; lavDiag and lavaan are needed where
# datasets are analysed (fp_load()).

FP_DIR <- file.path("dev", "simulations", "person-fit-function")

# Models, persons and seeds of ../person-fit/, in an environment of their own. These files only define functions and
# constants (names with pf_ and PF_); they are not changed here.
FP_STUDY <- file.path("dev", "simulations", "person-fit", c("common.R", "part1.R", "parts2to4.R"))
PF <- new.env(parent = globalenv())
for (f in FP_STUDY) sys.source(f, envir = PF)

# Settings and versions ---------------------------------------------------------------

fp_env_int <- function(name, default = NA) {
  x <- suppressWarnings(as.integer(Sys.getenv(name, as.character(default))))
  if (is.na(x) || x < 1L) stop(name, " must be a positive whole number.", call. = FALSE)
  x
}

# Directory of the results: SIM_OUT (default "results") in the directory of the study, or in the directory SIM_ROOT,
# for trials outside the repository
fp_out_dir <- function() {
  out <- Sys.getenv("SIM_OUT", "results")
  if (!grepl("^results[A-Za-z0-9_]*$", out)) {
    stop("SIM_OUT must be the name of a directory that starts with `results`, without a path.", call. = FALSE)
  }
  file.path(Sys.getenv("SIM_ROOT", FP_DIR), out)
}

# What the results depend on: versions of lavaan, mgcv and lavDiag, and the MD5 sum of the code (R/ of the package, this
# file and those of the other study). Line endings do not matter.
fp_versions <- function() {
  files <- c(sort(list.files("R", pattern = "\\.R$", full.names = TRUE), method = "radix"),
             file.path(FP_DIR, "common.R"), FP_STUDY)
  tmp <- tempfile()
  on.exit(unlink(tmp))
  con <- file(tmp, "wb")
  for (f in files) writeLines(c(basename(f), readLines(f, warn = FALSE)), con, sep = "\n", useBytes = TRUE)
  close(con)
  list(lavaan = as.character(utils::packageVersion("lavaan")), mgcv = as.character(utils::packageVersion("mgcv")),
       lavDiag = unname(read.dcf("DESCRIPTION", "Version")[1L]), code = unname(tools::md5sum(tmp)))
}

# All processes, workers too, use the code of the working tree, not an installed lavDiag
fp_load <- function() {
  if (!requireNamespace("pkgload", quietly = TRUE)) stop("pkgload is needed.", call. = FALSE)
  pkgload::load_all(".", quiet = TRUE)
  invisible(fp_versions())
}

# Start `workers` processes that hold the package and the code of the study. They are the only parallel part:
# person_fit() runs with plan = "sequential".
fp_cluster <- function(workers) {
  cores <- as.integer(parallelly::availableCores())
  if (workers > cores) {
    message("SIM_WORKERS = ", workers, ", but only ", cores, " cores are available: using ", cores, ".")
    workers <- cores
  }
  cl <- parallel::makePSOCKcluster(workers)
  loaded <- tryCatch(parallel::clusterCall(cl, function(wd, file) {
    setwd(wd)
    sys.source(file, envir = globalenv())
    get("fp_load", envir = globalenv())()
  }, getwd(), file.path(FP_DIR, "common.R")), error = function(e) {
    parallel::stopCluster(cl)
    stop(e)
  })
  if (!all(vapply(loaded, identical, NA, fp_versions()))) {
    parallel::stopCluster(cl)
    stop("The workers loaded another lavaan, another mgcv or other code than the main process.", call. = FALSE)
  }
  cl
}

# Cells -------------------------------------------------------------------------------

FP_DATASETS <- 100L
FP_LEVEL    <- 0.05
FP_REASONS  <- c("missing category", "fit error", "not converged", "improper solution", "person_fit error")
# Tests of person_fit(): C, M, R of README.md, and chi-square without and with fitting again
FP_TESTS <- list(
  conditional       = list(reference = "conditional"),
  marginal          = list(reference = "marginal"),
  conditional_refit = list(reference = "conditional", refit = TRUE),
  chisq             = list(),
  chisq_refit       = list(refit = TRUE)
)

# One row per cell. `study`: cell of ../person-fit/ with the same data, or NA. `source`: the data come from pf_sample()
# of ../person-fit/ ("study": `model`, `type`, `share`, `kind` and `missing` mean the same as there) or from a model of
# fp_population() ("own"). `tests`: names of FP_TESTS. Seeds are computed from the position: append rows, never
# insert or reorder them.
fp_cells <- function() {
  row <- function(id, model, type, tests, source = "study", study = NA_character_, share = 0, missing = "none") {
    data.frame(id = id, study = study, source = source, model = model, type = type, N = 1000L, share = share,
               kind = if (share > 0) "random" else "none", missing = missing, violation = "none",
               tests = paste(tests, collapse = " "))
  }
  both  <- c("conditional", "marginal")
  again <- c("conditional", "conditional_refit")
  g <- rbind(
    row("c01_one12_ord5", "one12", "ord5", both, study = "p2_one12_ord5_N1000_none"),
    row("c02_three12_ord3", "three12", "ord3", both, study = "p2_three12_ord3_N1000_none"),
    row("c03_three12_mixed", "three12", "mixed", both, study = "p2_three12_mixed_N1000_none"),
    row("c04_three12_ord5_mcar30", "three12", "ord5", "conditional", study = "p3_three12_ord5_N1000_none_mcar30",
        missing = "mcar30"),
    row("c05_one12_ord5_random30", "one12", "ord5", again, study = "p2_one12_ord5_N1000_random30", share = 0.3),
    row("c06_three12_ord5_random10", "three12", "ord5", again, study = "p2_three12_ord5_N1000_random10", share = 0.1),
    row("c07_three12_cont_random30", "three12", "cont", c("chisq", "chisq_refit"),
        study = "p2_three12_cont_N1000_random30", share = 0.3),
    row("c08_one12_mixed_mcar15", "one12", "mixed", "conditional", missing = "mcar15"),
    row("c09_three12_mixed_mcar30", "three12", "mixed", "conditional", missing = "mcar30"),
    row("c10_complex_ord5", "complex", "ord5", both, "own"),
    row("c11_complex_ord3_mcar15", "complex", "ord3", "conditional", "own", missing = "mcar15"),
    row("c12_second_order_ord5", "second_order", "ord5", both, "own"),
    row("c13_bifactor_ord5", "bifactor", "ord5", both, "own"),
    row("c14_two_groups_ord5", "two_groups", "ord5", both, "own"),
    row("c15_five20_ord3", "five20", "ord3", both, "own"),
    row("c16_one12_ord10", "one12", "ord10", both, "own"),
    row("c17_one12_ord2_pairs", "one12_pairs", "ord2", both, "own"),
    row("c18_one12_ord5_random10_mcar15", "one12", "ord5", again, share = 0.1, missing = "mcar15"),
    row("c19_one12_ord2_similar", "one12_similar", "ord2", both, "own")
  )
  data.frame(idx = seq_len(nrow(g)), g)
}
fp_tests <- function(cell) strsplit(cell$tests, " ", fixed = TRUE)[[1L]]

# Seeds in the ranges of pf_seed() that ../person-fit/ does not use (its parts are 1 to 4, 10 and 11). The data of the
# cells with `source` = "study" have the seeds of that study: the same persons for the same model and N.
FP_STEPS <- c(persons = 1, missing = 2)
fp_data_seed <- function(cell, dataset, step) PF$pf_seed(list(part = 12L, idx = cell$idx), dataset, FP_STEPS[[step]])
fp_test_seed <- function(cell, dataset) PF$pf_seed(list(part = 13L, idx = cell$idx), dataset, 1)

# Models of the cells with `source` = "own" --------------------------------------------

#' Population parameters of a model
#'
#' Unless stated otherwise as in ../person-fit/: loadings evenly spaced from .5 to .8 within a factor, correlations of
#' .3, thresholds of three successive items shifted by -.5, 0 and .5, and variances of 1 of the factors and items.
#'
#' @return List with one element per group: `L` (items x factors that have items), `Theta`, `tau` (list of
#'   thresholds), `alpha`, `Phi`, and `trait`, the weights of the factors in the trait of the groups of factor values.
fp_population <- function(model, type) {
  cuts <- if (type == "ord10") seq(-1.6, 1.6, length.out = 9L) else
    stats::qnorm(utils::head(cumsum(PF$PF_PERCENT[[type]]), -1L) / 100)
  build <- function(L, Phi, shift = c(-0.5, 0, 0.5), errors = NULL, trait = rep(1, ncol(L))) {
    theta <- 1 - rowSums((L %*% Phi) * L)
    Theta <- diag(theta)
    for (e in errors) Theta[e[1L], e[2L]] <- Theta[e[2L], e[1L]] <- e[3L] * sqrt(prod(theta[e[1:2]]))
    stopifnot(theta > 0, eigen(Theta, symmetric = TRUE, only.values = TRUE)$values > 0)
    list(L = L, Theta = Theta, tau = lapply(rep_len(shift, nrow(L)), function(s) cuts + s), alpha = rep(0, ncol(L)),
         Phi = Phi, trait = trait)
  }
  loadings <- function(q, per) {
    L <- matrix(0, q * per, q)
    L[cbind(seq_len(q * per), rep(seq_len(q), each = per))] <- seq(0.5, 0.8, length.out = per)
    L
  }
  equal <- function(q) diag(q) * 0.7 + 0.3
  switch(model,
    # Items 1 and 5 also load on the next factor; correlated errors within a factor, between two, and across a
    # cross-loading
    complex = {
      L <- loadings(3L, 4L)
      L[1L, 2L] <- L[5L, 3L] <- 0.3
      list(build(L, equal(3L), errors = list(c(2, 3, 0.3), c(4, 9, -0.3), c(5, 10, 0.4))))
    },
    second_order = {
      Phi <- tcrossprod(c(0.8, 0.7, 0.6, 0.7))
      diag(Phi) <- 1
      list(build(loadings(4L, 3L), Phi))
    },
    # Trait: the general factor
    bifactor = {
      L <- cbind(seq(0.5, 0.75, length.out = 12L), matrix(0, 12L, 3L))
      L[cbind(1:12, rep(2:4, each = 4L))] <- rep(c(0.3, 0.4, 0.5, 0.35), 3L)
      list(build(L, diag(4L), trait = c(1, 0, 0, 0)))
    },
    # Items 3 and 8 have other loadings and thresholds in the second group; the errors have the same variances
    two_groups = {
      one <- build(loadings(1L, 12L), diag(1L))
      two <- one
      two$alpha <- 0.5
      two$Phi[]  <- 1.4
      two$L[c(3L, 8L), 1L] <- c(0.85, 0.4)
      two$tau[c(3L, 8L)]   <- lapply(two$tau[c(3L, 8L)], `+`, 0.4)
      list(one, two)
    },
    five20 = {
      Phi <- matrix(0.2, 5L, 5L)
      for (e in list(c(1, 2, 0.6), c(3, 4, -0.3), c(2, 5, 0.45))) Phi[e[1L], e[2L]] <- Phi[e[2L], e[1L]] <- e[3L]
      diag(Phi) <- 1
      list(build(loadings(5L, 4L), Phi))
    },
    one12         = list(build(loadings(1L, 12L), diag(1L))),
    one12_pairs   = list(build(loadings(1L, 12L), diag(1L), errors = list(c(1, 2, 0.6), c(7, 8, 0.6)))),
    one12_similar = list(build(loadings(1L, 12L), diag(1L), shift = c(-0.2, 0, 0.2))),
    stop("Unknown model: ", model, call. = FALSE)
  )
}

fp_syntax <- function(cell) {
  y <- function(...) paste0("y", c(...), collapse = " + ")
  factors <- function(q, per) {
    paste0("f", seq_len(q), " =~ ", vapply(seq_len(q), function(k) y(per * (k - 1L) + seq_len(per)), ""))
  }
  lines <- if (cell$source == "study") PF$pf_syntax(PF$pf_population(cell$model, cell$type)) else switch(cell$model,
    complex = c(paste0(factors(3L, 4L), c("", " + y1", " + y5")), "y2 ~~ y3", "y4 ~~ y9", "y5 ~~ y10"),
    second_order = c(factors(4L, 3L), "g =~ f1 + f2 + f3 + f4"),
    bifactor = c(paste("g =~", y(1:12)), factors(3L, 4L)),
    two_groups = , one12 = , one12_similar = factors(1L, 12L),
    five20 = factors(5L, 4L),
    one12_pairs = c(factors(1L, 12L), "y1 ~~ y2", "y7 ~~ y8")
  )
  paste(lines, collapse = "\n")
}

# Group of the squared distance of the factor values from their mean, as in ../person-fit/: 1 to 4, borders at the
# quantiles .5, .8 and .95 of its distribution; 0 for everybody with one factor. eta: deviations from the means.
fp_distance_group <- function(eta, Phi) {
  if (ncol(Phi) == 1L) return(rep(0L, nrow(eta)))
  findInterval(rowSums((eta %*% solve(Phi)) * eta), stats::qchisq(c(0.5, 0.8, 0.95), ncol(Phi))) + 1L
}

#' One dataset of a cell
#'
#' @return List: `y`, data frame of the answers (NA: missing; `group`: 1 or 2, only with two groups), `trait`, the group
#'   of factor values (1 to 6, borders -2, -1, 0, 1, 2; with two groups, standardized within the own one), `distance`,
#'   the group of their squared distance (fp_distance_group(); all factors with items), `away`, whether the person
#'   deviates from the model, `group` (1 for everybody with one group).
fp_sample <- function(cell, dataset) {
  if (cell$source == "study") {
    data  <- PF$pf_sample(cell, dataset)
    par   <- PF$pf_population(cell$model, cell$type)
    return(list(y = as.data.frame(data$y), trait = PF$pf_trait_group(data$eta, par),
                distance = fp_distance_group(data$eta, par$Phi), away = data$away, group = rep(1L, cell$N)))
  }
  par <- fp_population(cell$model, cell$type)
  n   <- cell$N / length(par)
  set.seed(fp_data_seed(cell, dataset, "persons"))
  parts <- lapply(par, function(p) {
    eta <- matrix(stats::rnorm(n * ncol(p$L)), n) %*% chol(p$Phi) + rep(p$alpha, each = n)
    y   <- eta %*% t(p$L) + matrix(stats::rnorm(n * nrow(p$L)), n) %*% chol(p$Theta)
    for (j in seq_along(p$tau)) y[, j] <- findInterval(y[, j], p$tau[[j]]) + 1
    trait <- drop(eta %*% p$trait) - sum(p$alpha * p$trait)
    list(y = y, trait = findInterval(trait / sqrt(drop(p$trait %*% p$Phi %*% p$trait)), PF$PF_BORDERS) + 1L,
         distance = fp_distance_group(eta - rep(p$alpha, each = n), p$Phi))
  })
  y <- do.call(rbind, lapply(parts, `[[`, "y"))
  colnames(y) <- paste0("y", seq_len(ncol(y)))
  if (cell$missing != "none") {
    set.seed(fp_data_seed(cell, dataset, "missing"))
    y[matrix(stats::runif(length(y)), nrow(y)) < c(mcar15 = 0.15, mcar30 = 0.3)[[cell$missing]]] <- NA
  }
  group <- rep(seq_along(par), each = n)
  y     <- as.data.frame(y)
  if (length(par) > 1L) y$group <- group
  list(y = y, trait = unlist(lapply(parts, `[[`, "trait")), distance = unlist(lapply(parts, `[[`, "distance")),
       away = rep(FALSE, cell$N), group = group)
}

# Analysis ----------------------------------------------------------------------------

# Value of an expression, or its error as a condition, and the messages of its warnings
fp_catch <- function(expr) {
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

# Fit of the model as by pf_fit() of ../person-fit/, list(fit), or why there is none, list(reason, message)
fp_fit <- function(y, cell) {
  lost    <- function(reason, message = NA_character_) list(reason = reason, message = message)
  items   <- grep("^y", names(y), value = TRUE)
  ordered <- switch(cell$type, cont = character(), mixed = items[seq_along(items) %% 2L == 0L], items)
  n_cat   <- if (cell$type == "mixed") 5L else if (cell$type == "cont") 0L else as.integer(gsub("\\D", "", cell$type))
  parts   <- if (is.null(y$group)) list(y) else split(y, y$group)
  absent  <- unlist(lapply(parts, function(x) {
    ordered[vapply(ordered, function(j) length(unique(stats::na.omit(x[[j]]))), 1L) < n_cat]
  }))
  if (length(absent)) return(lost("missing category", toString(absent)))
  set <- list(model = fp_syntax(cell), data = y, std.lv = TRUE, se = "none", test = "none",
              orthogonal = cell$model == "bifactor")
  set <- c(set, if (length(ordered)) list(ordered = ordered, estimator = "DWLS") else list(meanstructure = TRUE),
           if (anyNA(y)) list(missing = if (length(ordered)) "pairwise" else "ml"),
           if (length(parts) > 1L) list(group = "group"))
  fit <- suppressWarnings(tryCatch(do.call(lavaan::cfa, set), error = identity))
  if (inherits(fit, "error")) return(lost("fit error", conditionMessage(fit)))
  if (!lavaan::lavInspect(fit, "converged")) return(lost("not converged"))
  if (!isTRUE(suppressWarnings(lavaan::lavInspect(fit, "post.check")))) return(lost("improper solution"))
  list(fit = fit)
}

FP_SLOTS <- c("all", paste0("trait_", 1:6), paste0("distance_", 1:4), paste0("missing_", 1:3), paste0("group_", 1:2))

#' One dataset of a cell: draw, fit, test
#'
#' @param cell One row of fp_cells().
#' @param dataset Number of the dataset.
#' @return List: `dataset`, `status` ("ok" or "not analysed"), `reason` (one of FP_REASONS), `message`, `sec` (seconds for
#'   `data`, `fit` and every test). If it was analysed: `n` (persons, slot x status; `distance_1` to `_4`: only with
#'   several factors; `missing_1` to `_3`: 0, 1 to 2, 3 or more missing answers), `count` (flagged persons, slot x
#'   status x test x flag, `p05` or `p01`), `untested` (persons without a p-value), `refit` (one row per
#'   test with fitting again) and `warnings` (test, number, first one).
fp_dataset <- function(cell, dataset) {
  out <- list(dataset = as.integer(dataset), status = "not analysed", reason = NA_character_, message = NA_character_)
  sec <- c(data = system.time(data <- fp_sample(cell, dataset))[["elapsed"]])
  sec[["fit"]] <- system.time(fit <- fp_fit(data$y, cell))[["elapsed"]]
  if (is.null(fit$fit)) return(c(utils::modifyList(out, fit), list(sec = sec)))

  tests  <- fp_tests(cell)
  status <- c("follows", "deviates")
  answers <- data$y[grep("^y", names(data$y))]
  gaps    <- findInterval(rowSums(is.na(answers)), c(1, 3)) + 1L
  member  <- cbind(1, outer(data$trait, 1:6, "=="), outer(data$distance, 1:4, "=="),
                   outer(gaps, 1:3, "==") & cell$missing != "none",
                   outer(data$group, 1:2, "==") & max(data$group) > 1L)
  member  <- cbind(member * !data$away, member * data$away)
  shape   <- function(x, ...) array(as.integer(x), lengths(list(...)), list(...))
  count   <- array(0L, c(length(FP_SLOTS), 2L, length(tests), 2L),
                   list(slot = FP_SLOTS, status = status, test = tests, flag = c("p05", "p01")))
  refit   <- warned <- NULL
  untested <- 0L
  for (test in tests) {
    time <- system.time(res <- fp_catch(do.call(lavDiag::person_fit, c(
      list(fit$fit, seed = fp_test_seed(cell, dataset), plan = "sequential", verbose = FALSE), FP_TESTS[[test]]
    ))))
    sec[[test]] <- time[["elapsed"]]
    if (inherits(res$value, "error")) {
      out$reason  <- "person_fit error"
      out$message <- paste0(test, ": ", conditionMessage(res$value))
      return(c(out, list(sec = sec)))
    }
    if (!identical(res$value$.rid, seq_len(cell$N))) stop("person_fit() did not return all persons in order.", call. = FALSE)
    p <- res$value$p_value
    untested <- max(untested, sum(is.na(p)))
    count[, , test, "p05"] <- as.integer(crossprod(member, !is.na(p) & p <= FP_LEVEL))
    count[, , test, "p01"] <- as.integer(crossprod(member, !is.na(p) & p <= 0.01))
    rounds <- attr(res$value, "lavdiag_person_fit_meta")$rounds
    if (isTRUE(FP_TESTS[[test]]$refit)) {
      last  <- nrow(rounds)
      refit <- rbind(refit, data.frame(test = test, rounds = last, removed = sum(res$value$removed),
                                       changed = if (last) rounds$changed[last] else 0))
    }
    if (length(res$warnings)) {
      warned <- rbind(warned, data.frame(test = test, number = length(res$warnings), first = res$warnings[1L]))
    }
  }
  out$status <- "ok"
  c(out, list(sec = sec, n = shape(colSums(member), slot = FP_SLOTS, status = status), count = count, untested = untested,
              refit = refit, warnings = warned))
}
