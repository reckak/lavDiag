# Summarises the chunks in <SIM_OUT>/chunks (see run_chunk.R) as CSV files in <SIM_OUT>. Stops if datasets are missing or occur
# twice, or if the chunks differ in the code or in the version of lavaan. Cells without any chunk are left out. With fewer
# datasets than planned, SIM_DATASETS has to be that of chunk_plan.R. Needs base R only.
#
#   rates.csv  one row per cell, condition, variant (`joined`: bins joined or not; `reference`: sums of drawn cases or normal
#              draws), test, kind of item and, with two groups, `group` (empty: both groups together).
#              kind        "misfit" is the item that deviates, also in the group in which it follows the model; "follows" are
#                          all others
#              datasets    that were analysed, `tests`: items tested in all of them together
#              rate_05, rate_01  share of the tested items with p <= .05 and .01
#              any_holm    share of the datasets with at least one item with p_adjusted <= .05. item_fit() corrects within a
#                          group, so with two groups the rate of both together may be up to twice the level
#              se_*        standard errors from the variation over the datasets
#              n_bins      mean number of bins, `not_tested`: share of the items without a p-value
#   study.csv  part a: rates at .05 next to those of study 1 for the same data (../item-fit-confirm/results_part*/rates.csv).
#              There the reference was always normal draws, and no bins were joined
#   cells.csv  datasets that were analysed or not, with the reasons; share with a warning for a skewed latent variable;
#              median seconds of item_fit() with the two tests. Part d: only "sum", over both references

source(file.path("dev", "simulations", "item-fit-function", "common.R"))

out    <- iff_out_dir()
limit  <- fs_env_int("SIM_DATASETS", 1000L)
chunks <- lapply(list.files(file.path(out, "chunks"), "\\.rds$", full.names = TRUE), readRDS)
if (!length(chunks)) stop("No chunks in ", file.path(out, "chunks"), ".", call. = FALSE)
versions <- unique(lapply(chunks, `[[`, "versions"))
if (length(versions) > 1L) stop("The chunks were computed with different code or versions of lavaan.", call. = FALSE)

# One element per cell with its datasets from all chunks
chunk_cell <- vapply(chunks, function(ch) ch$cell$id, "")
cells <- lapply(intersect(iff_cells()$id, chunk_cell), function(id) {
  cell     <- iff_cell(id)
  conds    <- iff_conds(cell)
  datasets <- do.call(c, lapply(chunks[chunk_cell == id], `[[`, "datasets"))
  found    <- vapply(datasets, function(d) paste(d$cond, d$dataset), "")
  planned  <- outer(conds$cond, seq_len(min(cell$n, limit)), paste)
  if (anyDuplicated(found) || !setequal(found, planned)) {
    stop(id, ": datasets are missing or occur twice (SIM_DATASETS = ", limit, ").", call. = FALSE)
  }
  ok    <- Filter(function(d) d$status == "ok", datasets)
  items <- do.call(rbind, lapply(ok, function(d) {
    bad <- conds$bad[conds$cond == d$cond]
    data.frame(cell = id, cond = d$cond, dataset = d$dataset, d$items,
               kind = ifelse(!is.na(bad) & d$items$item == bad, "misfit", "follows"))
  }))
  list(id = id, status = vapply(datasets, `[[`, "", "status"), items = items)
})
items <- do.call(rbind, lapply(cells, `[[`, "items"))

# Rates -------------------------------------------------------------------------------

# Standard error of a mean of values that belong to datasets
se <- function(x, dataset) {
  m <- as.vector(tapply(x, dataset, mean))
  stats::sd(m) / sqrt(length(m))
}
rates <- function(d) {
  tested <- d[!is.na(d$p), ]
  # A dataset without a tested item has none that is flagged
  any_holm <- as.vector(tapply(d$p_adjusted <= 0.05, d$dataset, any, na.rm = TRUE))
  data.frame(datasets = length(any_holm), tests = nrow(tested), rate_05 = mean(tested$p <= 0.05),
             se_05 = se(tested$p <= 0.05, tested$dataset), rate_01 = mean(tested$p <= 0.01), any_holm = mean(any_holm),
             se_holm = se(any_holm, seq_along(any_holm)), n_bins = mean(tested$n_bins), not_tested = mean(is.na(d$p)))
}
# One row of rates for every combination of the columns `by`
rates_by <- function(d, by) {
  key <- do.call(paste, c(d[by], sep = "|"))
  do.call(rbind, lapply(split(d, factor(key, unique(key))), function(x) cbind(x[1L, by], rates(x))))
}
by     <- c("cell", "cond", "joined", "reference", "test", "kind")
result <- data.frame(rates_by(items, by), group = NA)
two    <- items$cell %in% items$cell[items$gid > 1L]
if (any(two)) {
  per_group <- rates_by(items[two, ], c(by, "gid"))
  names(per_group)[names(per_group) == "gid"] <- "group"
  result <- rbind(result, per_group[names(result)])
}
result <- result[order(match(result$cell, iff_cells()$id)), ]

write <- function(x, file) {
  num <- vapply(x, is.double, NA)
  x[num] <- lapply(x[num], signif, 4L)
  utils::write.csv(x, file.path(out, file), row.names = FALSE, na = "", eol = "\n")
}
write(result, "rates.csv")

# Study 1 -----------------------------------------------------------------------------

a <- result[startsWith(result$cell, "a_"), ]
if (nrow(a)) {
  # Its p-values from normal draws, without an adjustment for skewness
  study <- do.call(rbind, lapply(c("A", "C"), function(part) {
    x <- utils::read.csv(file.path(FQ_DIR, paste0("results_part", part), "rates.csv"))
    x <- x[x$stat %in% c("chi_post", "max20") & x$ref == "norm" & x$adjusted == 0, ]
    data.frame(cell = paste0("a_", part, "_", x$model, "_", x$type, "_N", x$N), cond = x$cond,
               test = c(chi_post = "sum", max20 = "max")[x$stat], n = x$n, misfit = x$bad, follows = x$good)
  }))
  m <- match(paste(a$cell, a$cond, a$test), paste(study$cell, study$cond, study$test))
  write(data.frame(a[c("cell", "cond", "test", "reference", "kind", "datasets")], datasets_study = study$n[m], rate = a$rate_05,
                   se = a$se_05, rate_study = ifelse(a$kind == "misfit", study$misfit[m], study$follows[m]),
                   n_bins = a$n_bins), "study.csv")
}

# Cells -------------------------------------------------------------------------------

write(do.call(rbind, lapply(cells, function(x) {
  lost <- table(x$status[x$status != "ok"])
  mine <- x$items[x$items$joined, ]
  # One row per call of item_fit()
  call <- mine[!duplicated(mine[c("cond", "dataset", "test", "reference")]), ]
  sec  <- function(test) stats::median(call$sec[call$test == test])
  data.frame(cell = x$id, datasets = length(x$status), ok = sum(x$status == "ok"),
             not_used = paste(lost, names(lost), collapse = "; "), skewed = mean(call$skewed), sec_sum = sec("sum"),
             sec_max = sec("max"))
})), "cells.csv")
message(length(cells), " cells, lavaan ", versions[[1L]]$lavaan)
