# Pilot of the fast p-values (quick.R) on datasets for which results with a second fit exist, and on data that
# ../item-fit-statistics/ did not have. Writes one table per part.
#
#   SIM_WORKERS=4 Rscript dev/simulations/item-fit-confirm/pilot.R <same|kinds|mar|three|skew>
#
# Settings, all from environment variables:
#   SIM_WORKERS   worker processes (default 4); no more than parallelly::availableCores() are started
#   SIM_DATASETS  largest number of datasets per row of the tables, for trials (default: those below)
#   SIM_ROOT      directory of the tables (default: the one of this file)
#   SIM_RAW       directory for the results of the single datasets (default: not stored). A run with the same jobs, the
#                 same quick.R and lavaan reads them instead of computing them again, so that tables can be changed;
#                 after a change of the data or the analysis in this file, delete them
#   SIM_STORED    part `same`: directory with the chunks of part 2 of ../item-fit-statistics/, which are not tracked
#
# Seeds belong to datasets, so the results do not depend on the workers. Every rate is the share of items with
# p <= .05, averaged over the datasets; its standard error (`*_se`) comes from the variation between datasets.
# `datasets` are those with a usable fit, `failed` the others. `adjusted` (kinds and skew): scores of the factor that
# are projected out, 0 none, 1 skewness, 2 skewness and kurtosis; "if": as 1 in the datasets in which the test of the
# skewness (factor_1df) has p <= .05, and as 0 in the others.
#
#   pilot_same.csv   datasets of part 2. `correct`: all items; otherwise the misfitting item. `refit`: stored p-values
#                    from 99 refitted datasets; `norm`, `sim`, `fixed`: references of fq_test(). r_p and same_decision
#                    compare the p-values of chi_post with `refit` and `norm` (r_p is empty if one of them is the same
#                    in all datasets); sec: seconds of fq_test() per dataset
#   pilot_kinds.csv  datasets of part 1, reference `norm`. bad, good: items with and without misfit; factor_1df,
#                    factor_2df: rates of the tests of the shape of the factor (equal for all rows of a condition)
#   pilot_mar.csv    ordinal items, correct model, the same datasets complete and with values missing at random
#   pilot_three.csv  three correlated factors with four items each
#   pilot_skew.csv   no misfit, but a skewed factor: chi-square distributions with skewness .5, 1 and 2, and a mixture
#                    of two normal distributions; columns as in pilot_kinds.csv

source(file.path("dev", "simulations", "item-fit-confirm", "quick.R"))

part  <- commandArgs(TRUE)
parts <- c("same", "kinds", "mar", "three", "skew")
if (length(part) != 1L || !part %in% parts) {
  stop("Give one part: ", paste(parts, collapse = ", "), ".", call. = FALSE)
}
workers <- fs_env_int("SIM_WORKERS", 4L)
limit   <- fs_env_int("SIM_DATASETS", 1000L)
out_dir <- Sys.getenv("SIM_ROOT", FQ_DIR)

# One dataset, in the workers ---------------------------------------------------------

pl_seed <- function(seed) set.seed(seed, "Mersenne-Twister", "Inversion", "Rejection")

# Test of a fitted model; `raw` is the parameters or, if the fit cannot be used, the reason
pl_test <- function(raw, y, ref = "norm", adjust = 0, ...) {
  if (is.character(raw)) return(list(status = raw))
  t0 <- proc.time()[["elapsed"]]
  c(list(status = "ok"), fq_test(raw, y, ref = ref, adjust = adjust, ...), list(sec = proc.time()[["elapsed"]] - t0))
}

# Datasets of ../item-fit-statistics/, with their seeds. `chi_post` is the value stored there, as a check
pl_study <- function(job) {
  cells <- fs_cells()
  cell  <- cells[cells$id == job$cell, ]
  pl_seed(fs_seed(cell, job$cond, job$dataset))
  data <- fs_generate(cell, job$cond)
  fit  <- fs_fit(data, cell)
  y    <- as.matrix(data)
  if (fit$status != "ok") return(list(status = fit$status))
  res <- pl_test(fit$raw, y, strsplit(job$ref, " ")[[1L]], seq(0, job$adjust))
  c(res, list(chi_post = fs_stats(fs_par(fit$raw), y, cell$type)$x[, "chi_post"]))
}

# Parameters of a model, or the reason why it cannot be used; the rules are those of fi_try_fit()
pl_fit <- function(y, syntax, type) {
  ord <- fi_is_ord(type)
  if (ord && any(apply(y, 2L, function(v) length(unique(v[!is.na(v)]))) < fi_n_cat(type))) return("missing category")
  args <- list(syntax, as.data.frame(y), std.lv = TRUE, se = "none", test = "none", baseline = FALSE, h1 = FALSE)
  args <- c(args, if (ord) list(ordered = TRUE, missing = "pairwise") else list(meanstructure = TRUE))
  fit  <- tryCatch(suppressWarnings(do.call(lavaan::cfa, args)),
                   error = function(e) paste("fit error:", conditionMessage(e)))
  if (is.character(fit)) return(fit)
  if (!lavaan::lavInspect(fit, "converged")) return("not converged")
  if (!suppressWarnings(lavaan::lavInspect(fit, "post.check"))) return("improper solution")
  fi_params(fit)
}

# Items 1 and 2 are complete; the others are missing with a probability that depends on the category of item 1
pl_mar <- function(job) {
  pl_seed(job$seed)
  y <- as.matrix(fs_generate(list(model = job$model, type = "ord", N = job$N, J = fi_items(job$model)), "correct"))
  if (job$missing == "mar") {
    for (j in 3:ncol(y)) y[stats::runif(nrow(y)) < c(0.10, 0.25, 0.40)[y[, 1L]], j] <- NA
  }
  pl_test(pl_fit(y, fi_syntax(job$model), "ord"), y, n0 = 30L * nrow(y))
}

# Three factors, correlations .5, four items each; `ceiling` is in the last item of the first factor
pl_three <- function(job) {
  pl_seed(job$seed)
  N   <- job$N
  l   <- rep(fi_structure("one04")$lambda, 3L)
  own <- rep(1:3, each = 4L)
  eta <- matrix(stats::rnorm(3L * N), N) %*% chol(0.5 + 0.5 * diag(3L))
  sys <- eta[, own] * rep(l, each = N)
  if (job$cond == "ceiling") sys[, 4L] <- l[4L] * pmin(eta[, 1L], fs_size(job$type, "ceiling"))
  y <- sys + matrix(stats::rnorm(12L * N), N) * rep(sqrt(1 - l^2), each = N)
  if (fi_is_ord(job$type)) y <- matrix(findInterval(y, fi_thresholds(job$type)) + 1, N)
  colnames(y) <- paste0("y", 1:12)
  syntax <- paste0("f", 1:3, " =~ ", tapply(colnames(y), own, paste, collapse = " + "), collapse = "\n")
  pl_test(pl_fit(y, syntax, job$type), y)
}

# All items follow the model, but the factor is skewed; loadings, errors and thresholds as in fs_generate()
pl_skew <- function(job) {
  pl_seed(job$seed)
  N <- job$N
  l <- fi_structure(job$model)$lambda
  x <- switch(job$shape, skew0.5 = fs_std_chisq(N, 32), skew1 = fs_std_chisq(N, 8), skew2 = fs_std_chisq(N, 2),
              mixture = fq_mixture(N))
  y <- outer(x, l) + matrix(stats::rnorm(N * length(l)), N) * rep(sqrt(1 - l^2), each = N)
  if (fi_is_ord(job$type)) y <- matrix(findInterval(y, fi_thresholds(job$type)) + 1, N)
  colnames(y) <- paste0("y", seq_along(l))
  pl_test(pl_fit(y, fi_syntax(job$model), job$type), y, adjust = 0:2)
}

# Jobs: one row per dataset, and the results in one table -----------------------------

# The datasets 1, 2, ... of every row of `design`; `datasets`: their number, one for all rows or one per row
pl_jobs <- function(design, datasets) {
  n    <- pmin(rep_len(datasets, nrow(design)), limit)
  jobs <- data.frame(design[rep(seq_len(nrow(design)), n), , drop = FALSE], dataset = sequence(n), row.names = NULL)
  if (nrow(jobs) != sum(n) || anyDuplicated(jobs)) stop("The jobs are not one per dataset.", call. = FALSE)
  jobs
}

# Results of one(job) for all jobs, in their order
pl_run <- function(jobs, one) {
  raw  <- Sys.getenv("SIM_RAW")
  file <- file.path(raw, paste0("pilot_", part, ".rds"))
  made <- list(jobs = jobs, code = fs_versions(), quick = unname(tools::md5sum(file.path(FQ_DIR, "quick.R"))))
  if (nzchar(raw) && file.exists(file)) {
    old <- readRDS(file)
    if (identical(old$made, made)) {
      message("Results of the single datasets read from ", file)
      return(old$res)
    }
  }
  res <- pl_compute(jobs, one)
  if (nzchar(raw)) saveRDS(list(made = made, res = res), file)
  res
}

pl_compute <- function(jobs, one) {
  cl <- fs_cluster(min(workers, nrow(jobs)))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl, sys.source, file.path(FQ_DIR, "quick.R"), envir = globalenv())
  parallel::clusterExport(cl, c("pl_seed", "pl_test", "pl_fit"))
  parallel::clusterApplyLB(cl, split(jobs, seq_len(nrow(jobs))), one)
}

# Rows of `items` of all usable datasets, with the number of the job; NA for a reference that was not asked for
pl_items <- function(res) {
  do.call(rbind, lapply(which(vapply(res, `[[`, "", "status") == "ok"), function(i) {
    items <- cbind(job = i, res[[i]]$items)
    items[setdiff(c("norm", "sim", "fixed"), names(items))] <- NA_real_
    items
  }))
}

# Rows of one condition for each statistic and adjustment: the columns of rates(items) and the rates of the two tests
# of the factor. Models with one factor; k: numbers of the jobs, items: rows of pl_items() of all jobs
pl_by_adjust <- function(items, res, k, rates) {
  p <- vapply(res[k], function(r) r$factor$p, numeric(2L))
  x <- items[items$job %in% k, ]
  by_test <- x[x$adjust == as.numeric(p[1L, match(x$job, k)] <= 0.05), ]
  do.call(rbind, lapply(c("chi_post", "max20"), function(stat) {
    do.call(rbind, lapply(c("0", "1", "2", "if"), function(a) {
      d <- if (a == "if") by_test else x[x$adjust == as.numeric(a), ]
      data.frame(stat = stat, adjusted = a, rates(d[d$stat == stat, ]), factor_1df = mean(p[1L, ] <= 0.05),
                 factor_2df = mean(p[2L, ] <= 0.05))
    }))
  }))
}

# Rate and standard error. p: p-values, job: their datasets
pl_rate <- function(p, job, name) {
  x <- if (length(p) && !anyNA(p)) tapply(p <= 0.05, job, mean) else NA_real_
  stats::setNames(data.frame(mean(x), stats::sd(x) / sqrt(length(x))), c(name, paste0(name, "_se")))
}

# One row of a table per row of `design`: its columns, the numbers of datasets and the columns of row(jobs)
pl_table <- function(design, jobs, res, row) {
  ok  <- vapply(res, `[[`, "", "status") == "ok"
  key <- function(d) do.call(paste, d[names(design)])
  do.call(rbind, lapply(seq_len(nrow(design)), function(i) {
    mine <- key(jobs) == key(design[i, , drop = FALSE])
    data.frame(design[i, , drop = FALSE], datasets = sum(mine & ok), failed = sum(mine & !ok), row(which(mine & ok)),
               row.names = NULL)
  }))
}

pl_write <- function(x, name) {
  num <- vapply(x, is.double, NA)
  x[num] <- lapply(x[num], round, 4L)
  con <- file(file.path(out_dir, name), "wb")     # the same line endings on all systems
  on.exit(close(con))
  utils::write.csv(x, con, row.names = FALSE, quote = FALSE, na = "")
}

# Parts -------------------------------------------------------------------------------

# Stored results of the datasets in `jobs`, from the chunks of part 2
pl_stored <- function(cells, jobs) {
  dir <- Sys.getenv("SIM_STORED", file.path("simulation-results", "item-fit-statistics", "results_part2", "chunks"))
  if (!dir.exists(dir)) {
    stop("The stored results of part 2 are not in ", dir, ". They are not tracked; set SIM_STORED to their directory ",
         "(simulation-results/item-fit-statistics/results_part2/chunks of the main checkout).", call. = FALSE)
  }
  sets <- lapply(stats::setNames(nm = cells), function(id) {
    files <- list.files(dir, paste0("^", id, "_[0-9]+-[0-9]+[.]rds$"), full.names = TRUE)
    unlist(lapply(files, function(f) readRDS(f)$datasets), recursive = FALSE)
  })
  lapply(seq_len(nrow(jobs)), function(i) {
    hit <- Filter(function(d) d$dataset == jobs$dataset[i], sets[[jobs$cell[i]]])
    if (length(hit) != 1L) {
      stop("No single stored result of ", jobs$cell[i], ", dataset ", jobs$dataset[i], ".", call. = FALSE)
    }
    hit[[1L]]
  })
}

pl_part_same <- function() {
  cells <- fs_cells()
  cells <- cells[cells$part == 2L & (cells$cond == "correct" & cells$N == 300L & cells$J < 12L |
                                       cells$cond %in% c("quadratic", "ceiling")), ]
  correct <- cells$cond == "correct"
  design  <- data.frame(cell = cells$id, cells[c("design", "cond", "J")],
                        ref = ifelse(correct, "norm sim fixed", "norm"), adjust = 0)
  jobs   <- pl_jobs(design, ifelse(correct, 150L, 30L))
  stored <- pl_stored(design$cell, jobs)
  res    <- pl_run(jobs, pl_study)

  ok <- vapply(res, `[[`, "", "status") == "ok"
  if (!identical(ok, vapply(stored, `[[`, "", "status") == "ok")) {
    stop("Other datasets than in the stored run could not be analysed.", call. = FALSE)
  }
  off <- max(vapply(which(ok), function(i) max(abs(res[[i]]$chi_post / stored[[i]]$x[, "chi_post"] - 1)), 0))
  message(sprintf("chi_post differs from the stored value by at most %.1e of it", off))
  if (off > 0.01) stop("These are not the datasets of the stored run.", call. = FALSE)

  items <- pl_items(res)
  items <- items[jobs$cond[items$job] == "correct" | items$item == jobs$J[items$job], ]
  chi   <- items[items$stat == "chi_post", ]
  max20 <- items[items$stat == "max20", ]
  chi$refit <- vapply(seq_len(nrow(chi)), function(i) stored[[chi$job[i]]]$p[[chi$item[i], "chi_post"]], 0)
  tab <- pl_table(design, jobs, res, function(k) {
    x <- chi[chi$job %in% k, ]
    m <- max20[max20$job %in% k, ]
    cbind(pl_rate(x$refit, x$job, "chi_refit"), pl_rate(x$norm, x$job, "chi_norm"), pl_rate(x$sim, x$job, "chi_sim"),
          pl_rate(x$fixed, x$job, "chi_fixed"), pl_rate(m$norm, m$job, "max20_norm"),
          pl_rate(m$sim, m$job, "max20_sim"),
          r_p = if (stats::sd(x$refit) * stats::sd(x$norm) > 0) stats::cor(x$refit, x$norm) else NA_real_,
          same_decision = mean((x$refit <= 0.05) == (x$norm <= 0.05)),
          sec = mean(vapply(res[k], `[[`, 0, "sec")))
  })
  tab[setdiff(names(tab), c("cell", "ref", "adjust"))]
}

pl_part_kinds <- function() {
  cells  <- fs_cells()
  cells  <- cells[cells$part == 1L & cells$type %in% c("cont", "ord", "ord5"), ]
  conds  <- list("300" = c("correct", "quadratic", "ceiling", "cubic", "wave", "twobad", "skewf1", "skewquad"),
                 "1000" = c("cubic", "wave", "skewf1", "skewquad"))
  design <- do.call(rbind, lapply(names(conds), function(N) {
    at <- expand.grid(cond = conds[[N]], i = which(cells$N == as.integer(N)), stringsAsFactors = FALSE)
    data.frame(cell = cells$id[at$i], cells[at$i, c("design", "N", "J")], cond = at$cond, ref = "norm", adjust = 2)
  }))
  jobs  <- pl_jobs(design, ifelse(design$N == 300L, 50L, 30L))
  res   <- pl_run(jobs, pl_study)
  items <- pl_items(res)
  items$bad <- mapply(function(job, item) item %in% fs_bad_items(jobs$cond[job], jobs$J[job]), items$job, items$item)
  tab <- pl_table(design, jobs, res, function(k) pl_by_adjust(items, res, k, function(d) {
    cbind(pl_rate(d$norm[d$bad], d$job[d$bad], "bad"), pl_rate(d$norm[!d$bad], d$job[!d$bad], "good"))
  }))
  tab[setdiff(names(tab), c("cell", "ref", "adjust"))]
}

# Rates of both statistics in the parts with their own data. bad: the item with misfit, which is left out of `good`;
# last: the last item, as an example of one with missing values
pl_part_mar <- function() {
  design <- expand.grid(missing = c("none", "mar"), N = 1000L, model = c("one04", "one06"),
                        stringsAsFactors = FALSE)[3:1]
  jobs   <- pl_jobs(design, 300L)
  # The same seed, hence the same data before values are deleted. Not used by another study of item fit
  jobs$seed <- 1300000000L + 1000000L * match(jobs$model, c("one04", "one06")) + jobs$dataset
  res   <- pl_run(jobs, pl_mar)
  items <- pl_items(res)
  pl_table(design, jobs, res, function(k) do.call(rbind, lapply(c("chi_post", "max20"), function(stat) {
    d    <- items[items$job %in% k & items$stat == stat, ]
    last <- d$item == max(d$item)
    data.frame(stat = stat, pl_rate(d$norm, d$job, "all"), pl_rate(d$norm[last], d$job[last], "last"))
  })))
}

pl_part_three <- function() {
  design <- expand.grid(cond = c("correct", "ceiling"), N = 300L, type = c("cont", "ord"),
                        stringsAsFactors = FALSE)[3:1]
  jobs   <- pl_jobs(design, ifelse(design$cond == "correct", 160L, 80L))
  jobs$seed <- 1310000000L + 1000000L * match(jobs$type, c("cont", "ord")) +
    10000L * match(jobs$cond, FS_CONDS) + jobs$dataset
  res   <- pl_run(jobs, pl_three)
  items <- pl_items(res)
  pl_table(design, jobs, res, function(k) do.call(rbind, lapply(c("chi_post", "max20"), function(stat) {
    d   <- items[items$job %in% k & items$stat == stat, ]
    bad <- jobs$cond[d$job] == "ceiling" & d$item == 4L
    data.frame(stat = stat, pl_rate(d$norm[bad], d$job[bad], "bad"), pl_rate(d$norm[!bad], d$job[!bad], "good"))
  })))
}

pl_part_skew <- function() {
  shapes <- c("skew0.5", "skew1", "skew2", "mixture")
  design <- expand.grid(type = c("cont", "ord5"), shape = shapes, N = 500L, model = "one06",
                        stringsAsFactors = FALSE)[4:1]
  jobs   <- pl_jobs(design, 60L)
  jobs$seed <- 1320000000L + 1000000L * match(jobs$type, c("cont", "ord5")) + 10000L * match(jobs$shape, shapes) +
    jobs$dataset
  res   <- pl_run(jobs, pl_skew)
  items <- pl_items(res)
  pl_table(design, jobs, res, function(k) {
    pl_by_adjust(items, res, k, function(d) pl_rate(d$norm, d$job, "good"))
  })
}

t0  <- proc.time()[["elapsed"]]
tab <- switch(part, same = pl_part_same(), kinds = pl_part_kinds(), mar = pl_part_mar(), three = pl_part_three(),
              skew = pl_part_skew())
pl_write(tab, paste0("pilot_", part, ".csv"))
message(sprintf("%s: %d rows, %.1f min with up to %d workers", part, nrow(tab), (proc.time()[["elapsed"]] - t0) / 60,
                workers))
