# Summary tables of one part of the study from the chunks of run_chunk.R; rules.R reads the tables of all parts.
#
#   SIM_OUT=results_partA Rscript dev/simulations/item-fit-confirm/summarise.R
#
# Reads all .rds files in <SIM_OUT>/chunks and its subdirectories, which must belong to one part. Stops if a dataset of
# a cell is missing or occurs twice, or if the chunks differ in the version of lavaan or in the code. Cells without any
# chunk are left out with a message. With fewer datasets than planned, SIM_DATASETS has to be that of chunk_plan.R.
# SIM_ROOT as in run_chunk.R. Needs base R only.
#
# A test is a statistic with a reference and an adjustment. It rejects an item if p <= .05. Writes to <SIM_OUT>:
#   rates.csv     one row per cell, condition and test:
#                 `factor`    distribution of the factors: normal, skew1 or mixture
#                 `ref`       norm, sim (fixed parameters, quick.R) or refit (the second fit with 99 datasets; `pv5`
#                             with three factors is item_fit())
#                 `adjusted`  for the skewness of the factor: 0 no, 1 yes, `if` only for the items of a factor whose
#                             test of the skewness has p <= .05 in this dataset
#                 `n`         datasets that were analysed and have this test
#                 `bad`, `good`  shares of the items with and without misfit that are rejected, means over the datasets
#                 `good_own`  as `good`, only the items of the factor of the item with misfit (three factors)
#                 `*_se`      standard errors from the variation between the datasets
#                 `skew_test` rate of the test of the skewness, mean over the factors
#   agree.csv     parts A and B: reference `norm` against the second fit in the datasets that have both, separately for
#                 items with and without misfit: correlation of the p-values, share of equal decisions, both rates
#   rmsd.csv      mean of the observed rmsd_post (`rmsd`, n datasets) and of its mean over the refitted datasets, i.e.
#                 its value under the model (`rmsd_ref`, n_ref datasets)
#   timing.csv    seconds per dataset (one process) by cell, their sum in hours, number of refitted datasets that were
#                 drawn again per dataset, versions
#   failures.csv  datasets that were not analysed, by cell, condition and reason

source(file.path("dev", "simulations", "item-fit-confirm", "common.R"))
options(width = 180)
out_dir <- fc_out_dir()
limit   <- fs_env_int("SIM_DATASETS", 1000L)
files   <- list.files(file.path(out_dir, "chunks"), pattern = "\\.rds$", full.names = TRUE, recursive = TRUE)
if (!length(files)) stop("No chunks in ", out_dir, ".", call. = FALSE)
chunks   <- lapply(files, readRDS)
versions <- lapply(chunks, `[[`, "versions")
package  <- unique(unlist(lapply(versions, `[[`, "lavDiag")))      # NA in chunks that do not use lavDiag
if (length(unique(lapply(versions, `[`, c("lavaan", "code")))) > 1L || sum(!is.na(package)) > 1L) {
  stop("The chunks were computed with different versions or code.", call. = FALSE)
}
if (!identical(versions[[1L]]$code, fc_md5(FC_FILES))) {
  message("The chunks were computed with another version of the code than the present one.")
}
part <- unique(vapply(chunks, function(x) x$cell$part, ""))
if (length(part) > 1L) stop("The chunks belong to more than one part. Use one directory per part.", call. = FALSE)

# Datasets of a cell: list(cell, conds, all), `all` ordered by condition and number
cells <- fc_cells()
cells <- cells[cells$part == part, ]
read_cell <- function(i) {
  mine <- Filter(function(x) x$cell$id == cells$id[i], chunks)
  if (!length(mine)) return(NULL)
  if (!all(vapply(mine, function(x) isTRUE(all.equal(x$cell, cells[i, ], check.attributes = FALSE)), NA))) {
    stop(cells$id[i], ": the cell was defined in another way when it was computed.", call. = FALSE)
  }
  k    <- fc_conds(cells[i, ], limit)
  all  <- do.call(c, lapply(mine, `[[`, "datasets"))
  key  <- vapply(all, function(d) paste(d$cond, d$dataset), "")
  want <- paste(rep(k$cond, k$n), sequence(k$n))
  if (anyDuplicated(key) || !setequal(key, want)) {
    stop(cells$id[i], ": datasets are missing or occur twice (SIM_DATASETS = ", limit, ").", call. = FALSE)
  }
  list(cell = cells[i, ], conds = k, all = all[match(want, key)], platform = mine[[1L]]$platform)
}
results <- lapply(seq_len(nrow(cells)), read_cell)
empty   <- vapply(results, is.null, NA)
if (any(empty)) message("No chunks of ", sum(empty), " cells: ", paste(cells$id[empty], collapse = ", "))
results <- results[!empty]
is_ok   <- function(d) d$status == "ok"

mean_se <- function(x) c(mean(x), if (length(x) > 1L) stats::sd(x) / sqrt(length(x)) else NA_real_)
# Datasets x items: element `what` (or the test `column` of p) of the datasets `ok`
by_item <- function(ok, what, column = NULL) {
  do.call(rbind, lapply(ok, function(d) if (is.null(column)) d[[what]] else d[[what]][, column]))
}
has_test <- function(ok, test) vapply(ok, function(d) test %in% colnames(d$p), NA)

# Calls one(cell, condition, analysed datasets, items with misfit) for every condition and puts the rows together
by_condition <- function(one) {
  do.call(rbind, lapply(results, function(x) do.call(rbind, lapply(seq_len(nrow(x$conds)), function(i) {
    k  <- x$conds[i, ]
    ok <- Filter(function(d) is_ok(d) && d$cond == k$cond, x$all)
    if (length(ok)) one(x$cell, k, ok, fc_misfits(x$cell$type, k)$item)
  }))))
}

rates_of <- function(cell, k, ok, bad) {
  factor <- FC_MODELS[[cell$model]]$factor
  good   <- setdiff(seq_along(factor), bad)
  own    <- if (max(factor) > 1L && length(bad)) good[factor[good] %in% factor[bad]] else integer()
  skewed <- by_item(ok, "skew") <= FC_ALPHA       # datasets x factors
  rate   <- function(p, items) {
    if (!length(items)) return(c(NA_real_, NA_real_))
    p <- p[, items, drop = FALSE]
    mean_se(rowMeans(!is.na(p) & p <= FC_ALPHA))  # a test without a result does not reject
  }
  row <- function(stat, ref, adjusted, p) {
    b <- rate(p, bad)
    g <- rate(p, good)
    o <- rate(p, own)
    data.frame(cell[c("model", "type", "N")], k[c("cond", "kind", "size", "loading", "factor")], stat = stat, ref = ref,
               adjusted = adjusted, n = nrow(p), bad = b[1L], bad_se = b[2L], good = g[1L], good_se = g[2L],
               good_own = o[1L], good_own_se = o[2L], skew_test = mean(skewed), row.names = NULL)
  }
  tests <- unique(unlist(lapply(ok, function(d) colnames(d$p))))
  out <- lapply(tests, function(test) {
    name <- strsplit(test, ".", fixed = TRUE)[[1L]]
    row(name[1L], name[2L], name[3L], by_item(ok[has_test(ok, test)], "p", test))
  })
  chosen <- lapply(FQ_STATS, function(s) {
    p <- by_item(ok, "p", paste0(s, ".norm.0"))
    a <- by_item(ok, "p", paste0(s, ".norm.1"))
    use <- skewed[, factor, drop = FALSE]
    p[use] <- a[use]
    row(s, "norm", "if", p)
  })
  do.call(rbind, c(out, chosen))
}

# The two kinds of items of a condition
kinds_of_items <- function(cell, bad) {
  Filter(length, list(bad = bad, good = setdiff(seq_len(cell$J), bad)))
}

agree_of <- function(cell, k, ok, bad) {
  items <- kinds_of_items(cell, bad)
  do.call(rbind, lapply(c("chi_post", "max20"), function(s) {
    both <- ok[has_test(ok, paste0(s, ".refit.0"))]
    if (!length(both)) return(NULL)
    do.call(rbind, lapply(names(items), function(i) {
      norm  <- as.vector(by_item(both, "p", paste0(s, ".norm.0"))[, items[[i]]])
      refit <- as.vector(by_item(both, "p", paste0(s, ".refit.0"))[, items[[i]]])
      vary  <- length(norm) > 1L && stats::sd(norm) * stats::sd(refit) > 0
      data.frame(cell[c("model", "type", "N")], k["cond"], stat = s, items = i, n = length(both),
                 r_p = if (vary) stats::cor(norm, refit) else NA_real_,
                 same_decision = mean((norm <= FC_ALPHA) == (refit <= FC_ALPHA)), rate_norm = mean(norm <= FC_ALPHA),
                 rate_refit = mean(refit <= FC_ALPHA), row.names = NULL)
    }))
  }))
}

rmsd_of <- function(cell, k, ok, bad) {
  items <- kinds_of_items(cell, bad)
  refit <- Filter(function(d) !is.null(d$rmsd_ref), ok)
  do.call(rbind, lapply(names(items), function(i) {
    data.frame(cell[c("model", "type", "N")], k["cond"], items = i, n = length(ok),
               rmsd = mean(by_item(ok, "rmsd")[, items[[i]]]), n_ref = length(refit),
               rmsd_ref = if (length(refit)) mean(by_item(refit, "rmsd_ref")[, items[[i]]]) else NA_real_,
               row.names = NULL)
  }))
}

undefined <- sum(unlist(lapply(results, function(x) lapply(x$all, function(d) sum(is.na(d$p))))))
if (undefined) message(undefined, " p-values are missing; they count as not rejected.")

timing <- do.call(rbind, lapply(results, function(x) {
  sec     <- vapply(x$all, `[[`, 0, "sec")
  redrawn <- unlist(lapply(x$all, `[[`, "redrawn"))
  data.frame(cell = x$cell$id, datasets = length(sec), sec_mean = mean(sec), sec_median = stats::median(sec),
             sec_max = max(sec), hours = sum(sec) / 3600, redrawn = if (length(redrawn)) mean(redrawn) else NA_real_,
             lavaan = versions[[1L]]$lavaan, R = x$platform$R, os = x$platform$os)
}))
failures <- do.call(rbind, lapply(results, function(x) {
  lost <- Filter(Negate(is_ok), x$all)
  if (!length(lost)) return(NULL)
  # The file has no quotes, and a message of lavaan may have commas and line breaks
  reason <- gsub("[,\"[:space:]]+", " ", vapply(lost, `[[`, "", "status"))
  tab <- as.data.frame(table(cond = vapply(lost, `[[`, "", "cond"), reason = reason), responseName = "datasets",
                       stringsAsFactors = FALSE)
  data.frame(cell = x$cell$id, tab[tab$datasets > 0, ], row.names = NULL)
}))
if (is.null(failures)) failures <- data.frame(cell = character(), cond = character(), reason = character(),
                                              datasets = integer())

tables <- list(rates = by_condition(rates_of), agree = by_condition(agree_of), rmsd = by_condition(rmsd_of),
               timing = timing, failures = failures)
for (name in names(tables)) {
  file <- file.path(out_dir, paste0(name, ".csv"))
  x    <- tables[[name]]
  if (is.null(x)) {
    unlink(file)
    next
  }
  num    <- vapply(x, is.double, NA)
  x[num] <- lapply(x[num], round, 4L)
  con <- file(file, "wb")                         # the same line endings on all systems
  utils::write.csv(x, con, row.names = FALSE, quote = FALSE, na = "")
  close(con)
}

# Printed tables ----------------------------------------------------------------------

cat("\n==== Part ", part, ": ", nrow(cells) - sum(empty), " of ", nrow(cells), " cells ====\n", sep = "")
if (is.null(tables$rates)) stop("No dataset could be analysed.", call. = FALSE)
x <- tables$rates
x$test <- factor(paste(x$stat, x$ref, x$adjusted), unique(paste(x$stat, x$ref, x$adjusted)))
what   <- ifelse(is.na(x$kind), x$factor, paste(x$kind, ifelse(x$factor == "normal", "", x$factor)))
for (rate in c("bad", "good")) {
  y <- x[!is.na(x[[rate]]), ]
  if (!nrow(y)) next
  cat("\nItems ", if (rate == "bad") "with misfit" else "that follow the model",
      ", share with p <= .05, means over cells\n", sep = "")
  print(round(tapply(y[[rate]], list(y$test, trimws(what[!is.na(x[[rate]])])), mean), 3))
}
cat("\nSeconds per dataset:\n")
print(timing[c("cell", "datasets", "sec_mean", "sec_median", "sec_max", "hours", "redrawn")], row.names = FALSE,
      digits = 2)
cat("\nDatasets not analysed:", if (nrow(failures)) "" else "none", "\n")
if (nrow(failures)) print(failures, row.names = FALSE, right = FALSE)
