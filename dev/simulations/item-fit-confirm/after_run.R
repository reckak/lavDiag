# Checks of the fast p-values that were planned after the results of the study were known (README.md). They decide
# nothing by themselves: the rules of the study do not use them. Writes one table per part.
#
#   SIM_WORKERS=4 Rscript dev/simulations/item-fit-confirm/after_run.R <holm|sums|refit|draws>
#
# Settings, all from environment variables:
#   SIM_WORKERS   worker processes of all parts but `holm` (default 4); no more than parallelly::availableCores() are
#                 started. A worker needs about 1 GB in `sums`
#   SIM_DATASETS  largest number of datasets per cell and condition, for trials (default: all those below)
#   SIM_ROOT      part `holm`: directory with results_partA/chunks, results_partB/chunks and results_partC/chunks, which
#                 are not tracked (default simulation-results/item-fit-confirm)
#   SIM_TABLES    directory of the tables (default: the one of this file)
#
# The parts `sums`, `refit` and `draws` compute datasets of the study again, with their seeds, so that the results do
# not depend on the workers. All tests are without the adjustment for the skewness of the factor. A test rejects if
# p <= .05, with the tolerance of the study; a missing p-value does not reject. `n`: datasets that were analysed. Good
# items follow the model, the bad one has the misfit. "After Holm": p-values corrected by stats::p.adjust() over all
# items of the model in a dataset, as item_fit() does with one group.
#
#   after_holm.csv   part `holm`, from the stored p-values: does `norm` keep the level after Holm's correction, for
#                    which very small p-values count? One row per cell, condition and statistic (max20 and chi_post with
#                    the reference `norm`):
#                    `good_any`   share of the datasets in which at least one good item is rejected after Holm
#                    `bad`        share of the datasets in which the bad item is rejected after Holm (empty in part A)
#                    `*_se`       their standard errors
#                    `good_01`    share of the good items with an uncorrected p <= .01
#                    `good_first` the same with p <= .05 / number of items, the first step of Holm's correction
#   after_sums.csv   part `sums`: is the far tail better if the p-value comes from the sums of 999 simulated datasets
#                    (`sim`, parameters fixed) instead of normal draws (`norm`)? One row per cell, condition and
#                    statistic, the rates for both references:
#                    `good_05`, `good_01`  share of the good items with an uncorrected p <= .05 and p <= .01
#                    `good_any`   as above
#                    `bad_05`, `bad_holm`  share of the datasets in which the bad item is rejected, uncorrected and
#                                 after Holm (empty without misfit)
#                    `r_p`        correlation of the two p-values over all items and datasets
#                    `sec_*`      mean seconds of the call of fq_test(), the same for both statistics. That of `norm`
#                                 is the call of the study, which also computes the adjusted tests
#   after_refit.csv  part `refit`: is `norm` too liberal if an item misfits, or the second fit of the study too strict?
#                    Condition quadratic_10_l8 of part B, one row per cell, statistic and kind of items. Share of the
#                    items with p <= .05 for three p-values:
#                    `norm`   the fast one
#                    `refit`  the second fit of the study: residuals as they are, 99 datasets fitted again
#                    `own`    the statistic of the fast one, which uses projected residuals, computed for the same 99
#                             datasets, each at its own estimates
#                    `r_norm_own`  correlation of `norm` and `own` over the items and datasets
#   after_draws.csv  part `draws`, planned after the results of the other three were known: as `sim` in part `sums`,
#                    with a reference that is fast enough for all of part B. `draws`: 1999 sums of the contributions of
#                    N cases, drawn with replacement from 20,000 simulated cases. `norm` simulates as many cases, so the
#                    two differ in the shape of the reference and not in the precision of the covariances. Needs the
#                    package Matrix, which comes with R. Six cells of part A and all cells and conditions of part B, one
#                    row per cell, condition and statistic; `draws_*` as the rates in after_sums.csv, `sec_draws`:
#                    mean seconds of the reference, including the simulation of the cases. `norm` is not computed
#                    again: the printed tables take its rates from after_holm.csv and results_partB/rates.csv of the
#                    study. They also have the difference between the two statistics in part B

source(file.path("dev", "simulations", "item-fit-confirm", "common.R"))
options(width = 180)

part  <- commandArgs(TRUE)
parts <- c("holm", "sums", "refit", "draws")
if (length(part) != 1L || !part %in% parts) {
  stop("Give one part: ", paste(parts, collapse = ", "), ".", call. = FALSE)
}
workers <- fs_env_int("SIM_WORKERS", 4L)
limit   <- fs_env_int("SIM_DATASETS", 1000L)
out_dir <- Sys.getenv("SIM_TABLES", FQ_DIR)
if (!dir.exists(out_dir)) stop("SIM_TABLES is not a directory: ", out_dir, ".", call. = FALSE)

AR_STATS <- c("max20", "chi_post")
AR_R     <- 999L                                  # datasets of `sim`
AR_DRAWS <- 1999L                                 # sums of `draws`

# Rates -------------------------------------------------------------------------------

# p: p-values, a matrix of datasets x items. FC_ALPHA has the tolerance of the study
ar_reject <- function(p, alpha = 0.05) !is.na(p) & p <= alpha + (FC_ALPHA - 0.05)

# Holm's correction within every dataset
ar_holm <- function(p) {
  for (i in seq_len(nrow(p))) p[i, ] <- stats::p.adjust(p[i, ], "holm")
  p
}

# Standard error of the mean of x
ar_se <- function(x) if (length(x) > 1L) stats::sd(x) / sqrt(length(x)) else NA_real_

# Rates of one test; bad: number of the item with misfit, integer() if there is none
ar_rates <- function(p, bad) {
  good    <- setdiff(seq_len(ncol(p)), bad)
  holm    <- ar_reject(ar_holm(p))
  any     <- rowSums(holm[, good, drop = FALSE]) > 0
  p_good  <- p[, good, drop = FALSE]
  has_bad <- length(bad) > 0L
  data.frame(good_05 = mean(ar_reject(p_good)), good_01 = mean(ar_reject(p_good, 0.01)),
             good_first = mean(ar_reject(p_good, 0.05 / ncol(p))), good_any = mean(any), good_any_se = ar_se(any),
             bad_05 = if (has_bad) mean(ar_reject(p[, bad])) else NA_real_,
             bad_holm = if (has_bad) mean(holm[, bad]) else NA_real_,
             bad_holm_se = if (has_bad) ar_se(holm[, bad]) else NA_real_)
}

ar_cor <- function(x, y) {
  x <- as.vector(x)
  y <- as.vector(y)
  if (length(x) > 1L && isTRUE(stats::sd(x) * stats::sd(y) > 0)) stats::cor(x, y) else NA_real_
}

# Share of the values that are at least as large as the first one, the observed value. As in fc_second_fit(), a value
# that is not finite counts as at least as large
ar_share <- function(t) {
  t[!is.finite(t)] <- NA
  mean(is.na(t) | is.na(t[1L]) | t >= t[1L])
}

# One dataset, in the workers ---------------------------------------------------------

# Data and fit of a dataset of the study, as in fc_dataset()
ar_fitted <- function(job) {
  cells <- fc_cells()
  cell  <- cells[cells$id == job$cell, ]
  k     <- fc_conditions(cell$part)
  k     <- k[k$cond == job$cond, ]
  set.seed(fc_seed(cell, k$index, job$dataset), "Mersenne-Twister", "Inversion", "Rejection")
  y <- fc_generate(cell, k)
  f <- fc_fit(y, cell)
  if (f$status != "ok") return(f["status"])
  list(status = "ok", cell = cell, y = y, raw = f$raw)
}

# ar_fitted() and the fast p-values. Everything that fc_dataset() does before is done here as well, in the same order,
# because fc_stats() and fq_test() use random numbers: the p-values are those of the study.
ar_dataset <- function(job) {
  d <- ar_fitted(job)
  if (d$status != "ok") return(d)
  obs  <- fc_stats(d$raw, d$y, d$cell$type)
  t0   <- proc.time()[["elapsed"]]
  norm <- fq_test(d$raw, d$y, ref = "norm", adjust = 0:1, draws = 10000L, n0 = 20000L)$items
  c(d, list(obs = obs, norm = norm[norm$adjust == 0, ], sec = proc.time()[["elapsed"]] - t0))
}

# Column `what` of the items of fq_test() without adjustment, as a matrix, items x AR_STATS
ar_wide <- function(items, what) {
  x <- fc_wide(items, what)[, paste(AR_STATS, what, "0", sep = "."), drop = FALSE]
  colnames(x) <- AR_STATS
  x
}

# Calls one(result of dataset(job)) for a dataset that can be analysed; an error becomes the status of the dataset
ar_try <- function(job, one, dataset = ar_dataset) {
  tryCatch({
    d <- dataset(job)
    if (d$status == "ok") c(d["status"], one(d)) else d
  }, error = function(e) list(status = paste("error:", conditionMessage(e))))
}

ar_sums <- function(job) ar_try(job, function(d) {
  t0  <- proc.time()[["elapsed"]]
  sim <- fq_test(d$raw, d$y, ref = "sim", adjust = 0, R = AR_R, n0 = 1L)$items
  list(norm = ar_wide(d$norm, "norm"), sim = ar_wide(sim, "sim"), sec_norm = d$sec,
       sec_sim = proc.time()[["elapsed"]] - t0)
})

# Only the reference `draws`: the rates of `norm` in the same datasets are in the tables of the study
ar_draws <- function(job) ar_try(job, dataset = ar_fitted, one = function(d) {
  t0 <- proc.time()[["elapsed"]]
  p  <- ar_wide(ar_draws_test(d$raw, d$y), "draws")
  list(draws = p, sec_draws = proc.time()[["elapsed"]] - t0)
})

# Reference `draws` for complete data: rows as the items of fq_test() with adjust = 0. As there, every factor is tested
# by itself, with its own items and the parameters of the full model
ar_draws_test <- function(raw, y, R = AR_DRAWS, n0 = 20000L) {
  own <- raw$lambda != 0
  do.call(rbind, lapply(seq_len(ncol(own)), function(f) {
    at  <- which(own[, f])
    sub <- list(ov = raw$ov[at], lv = raw$lv[f], lambda = raw$lambda[at, f, drop = FALSE], nu = raw$nu[at],
                theta = raw$theta[at, at], tau = raw$tau[at], alpha = 0, phi = matrix(1))
    one <- ar_draws_factor(sub, y[, at, drop = FALSE], R, n0)
    one$item <- unname(at)[one$item]
    one
  }))
}

# Projection, variances `v` and standard deviations `sd` as in fq_one_factor() for `norm`
ar_draws_factor <- function(raw, y, R, n0) {
  N   <- nrow(y)
  B   <- ncol(FS_S20)
  par <- fs_par(raw)
  sim <- fq_patterns(par, fi_simulate(raw, N * ceiling(n0 / N)))
  obs <- lapply(fq_contrib(par, y), colSums)
  d   <- fq_project(sim$d, sim$S, sim$n, obs$d, obs$S)
  sd  <- sqrt(colSums(d$sim^2 * sim$n) / sum(sim$n) * N)
  sums <- ar_draw_sums(d$sim, sim$id, N, R)
  do.call(rbind, lapply(seq_len(ncol(y)), function(j) {
    at <- (j - 1L) * B + seq_len(B)
    v  <- N * drop(crossprod(FS_S20, FS_PHI * fs_item(par, j, FS_X)$v))
    t0 <- fq_stats(matrix(d$obs[at], 1L), v, sd[at], N)
    data.frame(item = j, adjust = 0, stat = FQ_STATS, obs = drop(t0),
               draws = fq_p(fq_stats(sums[, at], v, sd[at], N), t0), row.names = NULL)
  }))
}

# R sums over N cases, drawn with replacement from the simulated cases: R x ncol(z), the same draws for all columns.
# z: contributions of the different patterns, id: pattern of every case. z is centred first: its mean over the cases is
# 0 in the model, but not exactly 0 in the simulated cases
ar_draw_sums <- function(z, id, N, R) {
  z <- z - rep(colSums(z * tabulate(id, nrow(z))) / length(id), each = nrow(z))
  drawn  <- id[sample.int(length(id), R * N, replace = TRUE)]
  counts <- Matrix::sparseMatrix(i = rep(seq_len(R), each = N), j = drawn, x = 1, dims = c(R, nrow(z)))
  as.matrix(counts %*% z)
}

ar_refit <- function(job) ar_try(job, function(d) {
  # Before anything else is drawn, so that these are the datasets of fc_second_fit() in the study
  sets <- lapply(seq_len(FC_R), function(r) ar_refitted(d$raw, d$cell))
  list(norm = ar_wide(d$norm, "norm"), own = ar_own(d, sets), refit = ar_second(d, sets))
})

# A dataset from the fitted model and its own fit; datasets that cannot be used are drawn again, as in fc_second_fit()
ar_refitted <- function(raw, cell) {
  for (attempt in 1:1000) {
    y <- fi_simulate(raw, cell$N)
    f <- fc_fit(y, cell)
    if (f$status == "ok") return(list(y = y, raw = f$raw, obs = fc_stats(f$raw, y, cell$type)))
  }
  stop("No usable dataset of the reference in 1000 attempts.", call. = FALSE)
}

# p-values of the projected statistics from the refitted datasets, items x AR_STATS. One draw: only `obs` is used
ar_own <- function(d, sets) {
  null <- lapply(sets, function(s) {
    ar_wide(fq_test(s$raw, s$y, ref = "norm", adjust = 0, draws = 1L, n0 = 20000L)$items, "obs")
  })
  apply(simplify2array(c(list(ar_wide(d$norm, "obs")), null)), 1:2, ar_share)
}

# p-values of the second fit of the study, for models with one factor: as in fc_second_fit(), items x AR_STATS
ar_second <- function(d, sets) {
  all <- c(list(d$obs), lapply(sets, `[[`, "obs"))
  l   <- t(vapply(all, function(s) s$l[1L, ], numeric(2L)))
  p   <- vapply(seq_len(d$cell$J), function(j) {
    x <- t(vapply(all, function(s) s$x[j, ], d$obs$x[1L, ]))
    c(max20 = ar_share(fs_max(x[, FS_RB], l)[, "max20"]), chi_post = ar_share(x[, "chi_post"]))
  }, c(max20 = 0, chi_post = 0))
  t(p)[, AR_STATS]
}

# Jobs and tables ---------------------------------------------------------------------

# Results of one(job) for every dataset of `design` (columns cell, cond, datasets): one list per row of `design`. Every
# job is one dataset. Rows with a large `cost` are computed first, so that no worker is left with a long job at the end.
ar_run <- function(design, one) {
  n    <- pmin(design$datasets, limit)
  jobs <- data.frame(row = rep(seq_len(nrow(design)), n), dataset = sequence(n))
  jobs <- cbind(jobs, design[jobs$row, c("cell", "cond", "cost")], row.names = NULL)
  jobs <- jobs[order(-jobs$cost), ]
  cl <- fc_cluster(min(workers, nrow(jobs)))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterExport(cl, ls(globalenv(), pattern = "^(ar|AR)_"), globalenv())
  res <- parallel::clusterApplyLB(cl, split(jobs, seq_len(nrow(jobs))), one)
  status <- vapply(res, `[[`, "", "status")
  if (any(status != "ok")) {
    message("Datasets that were not analysed:\n  ",
            paste(unique(paste(jobs$cell, jobs$cond, status, sep = ", ")[status != "ok"]), collapse = "\n  "))
  }
  lapply(seq_len(nrow(design)), function(i) res[jobs$row == i & status == "ok"])
}

# Datasets x items: p-values `ref` of one statistic in the results `ok`
ar_stack <- function(ok, ref, stat) do.call(rbind, lapply(ok, function(d) d[[ref]][, stat]))

# Number of the item with misfit in a condition of a cell
ar_bad <- function(cell, cond) {
  k <- fc_conditions(cell$part)
  fc_misfits(cell$type, k[k$cond == cond, ])$item
}

ar_write <- function(x, name) {
  num <- vapply(x, is.double, NA)
  x[num] <- lapply(x[num], round, 4L)
  con <- file(file.path(out_dir, name), "wb")     # the same line endings on all systems
  on.exit(close(con))
  utils::write.csv(x, con, row.names = FALSE, quote = FALSE, na = "")
}

# Part holm ---------------------------------------------------------------------------

# The chunks of a part, which must come from one version of the code and of lavaan
ar_chunks <- function(name) {
  root  <- Sys.getenv("SIM_ROOT", file.path("simulation-results", "item-fit-confirm"))
  files <- list.files(file.path(root, paste0("results_part", name), "chunks"), "\\.rds$", full.names = TRUE)
  if (!length(files)) {
    stop("No chunks of part ", name, " in ", root, ". They are not tracked; set SIM_ROOT to their directory ",
         "(simulation-results/item-fit-confirm of the main checkout).", call. = FALSE)
  }
  chunks   <- lapply(files, readRDS)
  versions <- unique(lapply(chunks, function(x) x$versions[c("lavaan", "code")]))
  if (length(versions) > 1L) stop("The chunks were computed with different versions or code.", call. = FALSE)
  if (!identical(versions[[1L]]$code, fc_md5(FC_FILES))) {
    message("Part ", name, ": the chunks were computed with another version of the code than the present one.")
  }
  chunks
}

# Rows of the table for one cell. Every planned dataset must be there exactly once
ar_holm_cell <- function(cell, chunks) {
  mine <- Filter(function(x) x$cell$id == cell$id, chunks)
  all  <- do.call(c, lapply(mine, `[[`, "datasets"))
  cond <- vapply(all, `[[`, "", "cond")
  nr   <- vapply(all, `[[`, 0L, "dataset")
  k    <- fc_conds(cell, limit)
  do.call(rbind, lapply(seq_len(nrow(k)), function(i) {
    use <- cond == k$cond[i] & nr <= k$n[i]
    if (!identical(sort(nr[use]), seq_len(k$n[i]))) {
      stop(cell$id, ", ", k$cond[i], ": datasets are missing or occur twice.", call. = FALSE)
    }
    ok <- Filter(function(d) d$status == "ok", all[use])
    if (!length(ok)) return(NULL)
    do.call(rbind, lapply(AR_STATS, function(stat) {
      p <- do.call(rbind, lapply(ok, function(d) d$p[, paste0(stat, ".norm.0")]))
      r <- ar_rates(p, ar_bad(cell, k$cond[i]))
      data.frame(cell[c("part", "model", "type", "N")], cond = k$cond[i], stat = stat, n = nrow(p),
                 r[c("good_any", "good_any_se")], bad = r$bad_holm, bad_se = r$bad_holm_se,
                 r[c("good_01", "good_first")], row.names = NULL)
    }))
  }))
}

ar_part_holm <- function() {
  do.call(rbind, lapply(c("A", "B", "C"), function(name) {
    chunks <- ar_chunks(name)
    cells  <- fc_cells()
    cells  <- cells[cells$part == name, ]
    do.call(rbind, lapply(seq_len(nrow(cells)), function(i) ar_holm_cell(cells[i, ], chunks)))
  }))
}

ar_print_holm <- function(tab) {
  rates <- c("good_any", "bad", "good_01", "good_first")
  # The value that good_first has if the p-values of the good items are uniform
  tab$first_level <- 0.05 / lengths(lapply(FC_MODELS, `[[`, "loading"))[tab$model]
  cat("\nMeans over cells and conditions (first_level: level that belongs to good_first):\n")
  print(stats::aggregate(tab[c(rates, "first_level")], tab[c("stat", "part")], mean), row.names = FALSE, digits = 3)
  cat("\nPart A, the cells with the largest good_any:\n")
  a <- tab[tab$part == "A", setdiff(names(tab), c("part", "cond", "bad", "bad_se"))]
  for (stat in AR_STATS) {
    x <- a[a$stat == stat, ]
    print(utils::head(x[order(-x$good_any), ], 8L), row.names = FALSE, digits = 3)
  }
}

# Part sums ---------------------------------------------------------------------------

ar_part_sums <- function() {
  design <- data.frame(
    cell = c("A_one12_ord2v_N200", "A_one12_ord3v_N200", "A_one12_ord2v_N1000", rep("B_one12_ord3v_N500", 2L)),
    cond = c("correct", "correct", "correct", "quadratic_10_l8", "scurve_10_l8"),
    datasets = c(1000L, 500L, 500L, 60L, 60L), cost = c(1, 3, 2, 4, 4)
  )
  res <- ar_run(design, ar_sums)
  do.call(rbind, lapply(which(lengths(res) > 0L), function(i) {
    cell <- fc_cells()[fc_cells()$id == design$cell[i], ]
    bad  <- ar_bad(cell, design$cond[i])
    sec  <- function(what) mean(vapply(res[[i]], `[[`, 0, what))
    do.call(rbind, lapply(AR_STATS, function(stat) {
      p     <- lapply(c(norm = "norm", sim = "sim"), function(ref) ar_stack(res[[i]], ref, stat))
      rates <- lapply(p, function(x) ar_rates(x, bad)[c("good_05", "good_01", "good_any", "bad_05", "bad_holm")])
      names(rates$norm) <- paste0("norm_", names(rates$norm))
      names(rates$sim)  <- paste0("sim_", names(rates$sim))
      data.frame(design[i, c("cell", "cond")], stat = stat, n = nrow(p$norm), rates$norm, rates$sim,
                 r_p = ar_cor(p$norm, p$sim), sec_norm = sec("sec_norm"), sec_sim = sec("sec_sim"), row.names = NULL)
    }))
  }))
}

# Part refit --------------------------------------------------------------------------

ar_part_refit <- function() {
  design <- data.frame(cell = c("B_one04_ord3v_N500", "B_one06_ord3v_N500", "B_one04_ord5v_N500"),
                       cond = "quadratic_10_l8", datasets = 60L, cost = c(1, 3, 2))
  res <- ar_run(design, ar_refit)
  do.call(rbind, lapply(which(lengths(res) > 0L), function(i) {
    cell  <- fc_cells()[fc_cells()$id == design$cell[i], ]
    bad   <- ar_bad(cell, design$cond[i])
    items <- list(bad = bad, good = setdiff(seq_len(cell$J), bad))
    do.call(rbind, lapply(AR_STATS, function(stat) do.call(rbind, lapply(names(items), function(kind) {
      p <- lapply(c(norm = "norm", own = "own", refit = "refit"), function(ref) {
        ar_stack(res[[i]], ref, stat)[, items[[kind]], drop = FALSE]
      })
      data.frame(cell = cell$id, stat = stat, items = kind, n = nrow(p$norm), lapply(p, function(x) mean(ar_reject(x))),
                 r_norm_own = ar_cor(p$norm, p$own), row.names = NULL)
    }))))
  }))
}

# Part draws --------------------------------------------------------------------------

# The table, with the attribute `lead`: for every condition of part B, the mean of chi_post minus max20 in the rejection
# of the bad item and the variance of this mean, paired within the datasets
ar_part_draws <- function() {
  a <- data.frame(cell = c("A_one12_ord2v_N200", "A_one12_ord3v_N200", "A_one12_ord2v_N1000", "A_one12_ord3v_N1000",
                           "A_one04_ord3v_N200", "A_one12_cont_N200"),
                  cond = "correct", datasets = rep(c(1000L, 500L), c(2L, 4L)))
  cells <- fc_cells()
  b <- do.call(rbind, lapply(which(cells$part == "B"), function(i) {
    k <- fc_conds(cells[i, ])
    data.frame(cell = cells$id[i], cond = k$cond, datasets = k$n)
  }))
  design <- rbind(a, b)
  # Continuous items have no equal patterns, and the more categories, the more patterns
  design$cost <- 10 * grepl("12", design$cell) + match(sub("^.*_(.*)_N.*$", "\\1", design$cell),
                                                       c("ord2v", "ord3v", "ord5v", "cont"))
  res <- ar_run(design, ar_draws)
  out <- lapply(which(lengths(res) > 0L), function(i) {
    bad <- ar_bad(cells[cells$id == design$cell[i], ], design$cond[i])
    p   <- lapply(stats::setNames(nm = AR_STATS), ar_stack, ok = res[[i]], ref = "draws")
    rows <- do.call(rbind, lapply(AR_STATS, function(stat) {
      rates <- ar_rates(p[[stat]], bad)[c("good_05", "good_01", "good_any", "bad_05", "bad_holm")]
      names(rates) <- paste0("draws_", names(rates))
      data.frame(design[i, c("cell", "cond")], stat = stat, n = nrow(p[[stat]]), rates,
                 sec_draws = mean(vapply(res[[i]], `[[`, 0, "sec_draws")), row.names = NULL)
    }))
    lead <- if (length(bad)) ar_reject(p$chi_post[, bad]) - ar_reject(p$max20[, bad])
    list(rows = rows, lead = if (length(bad)) c(mean(lead), ar_se(lead)^2))
  })
  structure(do.call(rbind, lapply(out, `[[`, "rows")), lead = do.call(rbind, lapply(out, `[[`, "lead")))
}

# Rates of `norm` for the rows of `tab`, from the tables of the study: good_any and bad_holm from after_holm.csv, bad_05
# from results_partB/rates.csv. NA, with a message, if a table is missing
ar_norm_rates <- function(tab) {
  cells <- fc_cells()
  key   <- function(d) paste(d$model, d$type, d$N, d$cond, d$stat)
  rows  <- data.frame(cells[match(tab$cell, cells$id), c("part", "model", "type", "N")], tab[c("cond", "stat")])
  out   <- data.frame(good_any = rep(NA_real_, nrow(tab)), bad_05 = NA_real_, bad_holm = NA_real_)
  read  <- function(name) {
    file <- file.path(FQ_DIR, name)
    if (file.exists(file)) return(utils::read.csv(file))
    message(name, " is missing: printed without its rates of `norm`.")
    NULL
  }
  holm <- read("after_holm.csv")
  if (!is.null(holm)) {
    at <- match(paste(rows$part, key(rows)), paste(holm$part, key(holm)))
    out$good_any <- holm$good_any[at]
    out$bad_holm <- holm$bad[at]
  }
  rates <- read(file.path("results_partB", "rates.csv"))
  if (!is.null(rates)) {
    rates <- rates[rates$ref == "norm" & rates$adjusted == "0", ]
    b <- rows$part == "B"
    out$bad_05[b] <- rates$bad[match(key(rows[b, ]), key(rates))]
  }
  out
}

ar_print_draws <- function(tab) {
  norm <- ar_norm_rates(tab)
  # Without columns that are empty because a table is missing
  show <- function(x) print(x[vapply(x, function(v) !all(is.na(v)), NA)], row.names = FALSE, digits = 3)
  a <- startsWith(tab$cell, "A_")
  cat("\nPart A; norm_good_any: normal draws, from after_holm.csv, which has 1000 datasets per cell\n")
  show(data.frame(tab[a, c("cell", "stat", "n", "draws_good_05", "draws_good_01", "draws_good_any")],
                  norm_good_any = norm$good_any[a], sec_draws = tab$sec_draws[a]))

  what  <- c("bad_05", "bad_holm", "good_any")
  b     <- tab[!a, ]
  draws <- stats::setNames(b[paste0("draws_", what)], what)
  both  <- rbind(data.frame(ref = "draws", b[c("cond", "stat")], draws),
                 data.frame(ref = "norm", b[c("cond", "stat")], norm[!a, what]))
  both  <- both[rowSums(!is.na(both[what])) > 0, ]
  cat("\nPart B, means over ", nrow(b) / length(AR_STATS), " conditions; norm: normal draws, from ",
      "results_partB/rates.csv (bad_05) and after_holm.csv\n", sep = "")
  show(do.call(rbind, lapply(split(both, both[c("ref", "stat")], drop = TRUE), function(x) {
    data.frame(x[1L, c("stat", "ref")], t(colMeans(x[what])))
  })))
  cat("\nPart B, bad_05 by kind of misfit\n")
  kinds <- both[!is.na(both$bad_05), ]
  print(round(tapply(kinds$bad_05, list(paste(kinds$stat, kinds$ref), sub("_.*$", "", kinds$cond)), mean), 3))
  lead <- attr(tab, "lead")
  diff <- function(x) mean(x[b$stat == "chi_post"]) - mean(x[b$stat == "max20"])
  cat("\nPart B, chi_post minus max20 in bad_05; standard error paired within the datasets\n")
  out <- data.frame(ref = c("draws", "norm"), difference = c(mean(lead[, 1L]), diff(norm$bad_05[!a])),
                    se = c(sqrt(sum(lead[, 2L])) / nrow(lead), NA))
  print(out[!is.na(out$difference), ], row.names = FALSE, digits = 3)
}

# Run ---------------------------------------------------------------------------------

t0  <- proc.time()[["elapsed"]]
tab <- switch(part, holm = ar_part_holm(), sums = ar_part_sums(), refit = ar_part_refit(),
              draws = ar_part_draws())
if (is.null(tab)) stop("No dataset could be analysed.", call. = FALSE)
ar_write(tab, paste0("after_", part, ".csv"))
switch(part, holm = ar_print_holm(tab), draws = ar_print_draws(tab), print(tab, row.names = FALSE, digits = 3))
message(sprintf("%s: %d rows, %.1f min", part, nrow(tab), (proc.time()[["elapsed"]] - t0) / 60))
