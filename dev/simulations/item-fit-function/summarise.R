# Summarises the chunks in <SIM_OUT>/chunks (see run_chunk.R) as CSV files in <SIM_OUT>. Needs base R only.
#
#   rates.csv  one row per cell, condition, variant (joined bins or not), test, kind of item and, with two groups, group:
#              share of the tested items with p <= .05 and .01, datasets with at least one item with p_adjusted <= .05, mean
#              number of bins, share of items that were not tested (NA). Standard errors by dataset
#   study.csv  part a: rates at .05 next to those of study 1 for the same data (../item-fit-confirm/results_part*/rates.csv)
#   cells.csv  datasets that were analysed or not, with the reasons; share with a warning for a skewed latent variable;
#              median seconds of the two tests

source(file.path("dev", "simulations", "item-fit-function", "common.R"))

out    <- iff_out_dir()
chunks <- lapply(list.files(file.path(out, "chunks"), "\\.rds$", full.names = TRUE), readRDS)
if (!length(chunks)) stop("No chunks in ", file.path(out, "chunks"), ".", call. = FALSE)
chunks <- chunks[order(vapply(chunks, function(ch) ch$cell$row, 1L))]
code   <- unique(lapply(chunks, `[[`, "versions"))
if (length(code) > 1L) stop("The chunks were computed with different code or versions of lavaan.", call. = FALSE)

items <- do.call(rbind, lapply(chunks, function(ch) {
  conds <- iff_conds(ch$cell)
  ok    <- Filter(function(d) d$status == "ok", ch$datasets)
  do.call(rbind, lapply(ok, function(d) {
    bad <- conds$bad[conds$cond == d$cond]
    data.frame(cell = ch$cell$id, cond = d$cond, dataset = d$dataset, d$items,
               kind = ifelse(!is.na(bad) & d$items$item == bad, "misfit", "follows"))
  }))
}))

# Mean by dataset and its standard error
by_dataset <- function(x, dataset, f = mean) {
  m <- as.vector(tapply(x, dataset, f))
  c(mean(m), stats::sd(m) / sqrt(length(m)))
}
rates <- function(d) {
  tested <- d[!is.na(d$p), ]
  r5     <- by_dataset(tested$p <= 0.05, tested$dataset)
  holm   <- by_dataset(tested$p_adjusted <= 0.05, tested$dataset, any)
  data.frame(datasets = length(unique(d$dataset)), tests = nrow(tested), rate_05 = mean(tested$p <= 0.05), se_05 = r5[2L],
             rate_01 = mean(tested$p <= 0.01), any_holm = holm[1L], se_holm = holm[2L], n_bins = mean(tested$n_bins),
             not_tested = mean(is.na(d$p)))
}
split_rates <- function(d, by) {
  key <- do.call(paste, c(d[by], sep = "|"))
  do.call(rbind, lapply(split(d, factor(key, unique(key))), function(x) cbind(x[1L, by], rates(x))))
}
by    <- c("cell", "cond", "joined", "test", "kind")
two   <- items$cell %in% unique(items$cell[items$gid > 1L])
table <- cbind(split_rates(items, by), group = NA)
if (any(two)) {
  g     <- split_rates(items[two, ], c(by, "gid"))
  table <- rbind(table, data.frame(g[setdiff(names(g), "gid")], group = g$gid))
}
table <- table[order(match(table$cell, iff_cells()$id)), ]
write <- function(x, file) {
  num <- vapply(x, is.double, NA)
  x[num] <- lapply(x[num], signif, 4L)
  utils::write.csv(x, file.path(out, file), row.names = FALSE, na = "", eol = "\n")
}
write(table, "rates.csv")

# Study 1: fast p-values without an adjustment for skewness
a <- table[startsWith(table$cell, "a_"), ]
if (nrow(a)) {
  old <- do.call(rbind, lapply(c("results_partA", "results_partC"), function(d) {
    x <- utils::read.csv(file.path(FQ_DIR, d, "rates.csv"))
    x <- x[x$stat %in% c("chi_post", "max20") & x$ref == "norm" & x$adjusted == 0, ]
    data.frame(cell = paste0("a_", if (d == "results_partA") "A_" else "C_", x$model, "_", x$type, "_N", x$N), cond = x$cond,
               test = c(chi_post = "sum", max20 = "max")[x$stat], n = x$n, misfit = x$bad, follows = x$good)
  }))
  m <- match(paste(a$cell, a$cond, a$test), paste(old$cell, old$cond, old$test))
  write(data.frame(a[c("cell", "cond", "test", "kind", "datasets")], datasets_study = old$n[m], rate = a$rate_05, se = a$se_05,
                   rate_study = ifelse(a$kind == "misfit", old$misfit[m], old$follows[m]), n_bins = a$n_bins), "study.csv")
}

write(do.call(rbind, lapply(chunks, function(ch) {
  status <- vapply(ch$datasets, `[[`, "", "status")
  reason <- table(factor(status[status != "ok"]))
  mine   <- items[items$cell == ch$cell$id & items$joined, ]
  one    <- mine[!duplicated(paste(mine$cond, mine$dataset, mine$test)), ]
  sec    <- tapply(one$sec, one$test, stats::median)
  data.frame(cell = ch$cell$id, datasets = length(status), ok = sum(status == "ok"),
             not_used = paste(reason, names(reason), collapse = "; "), skewed = mean(one$skewed),
             sec_sum = sec[["sum"]], sec_max = sec[["max"]])
})), "cells.csv")
message(length(chunks), " cells, lavaan ", code[[1L]]$lavaan)
