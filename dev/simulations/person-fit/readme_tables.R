# Tables of the section "Results of part 1" of README.md, from the tracked CSV files of summarise.R only. Replaces the
# text between the comments `readme_tables: NAME` and `end NAME` in README.md, and prints the numbers that its text
# quotes. A table without such comments is printed instead.
#
#   Rscript dev/simulations/person-fit/readme_tables.R
#
# Settings: SIM_OUT, the directory of the results (default results_part1). SIM_ROOT, the directory that holds it and
# README.md (default the directory of the study), so that a test can work on a copy. Needs base R only.
#
# "Designs" are the 26 cells with ordinal or mixed items; means are unweighted means over the designs.

source(file.path("dev", "simulations", "person-fit", "common.R"))
if (!nzchar(Sys.getenv("SIM_OUT"))) Sys.setenv(SIM_OUT = "results_part1")
dir   <- pf_out_dir()
read  <- function(name) utils::read.csv(file.path(dir, paste0(name, ".csv")))
level <- read("level")
power <- read("power")
corrected <- read("corrected")
rules     <- read("rules")
chunks    <- read("chunks")

cells   <- pf_cells()
cells   <- cells[cells$part == 1L, ]
designs <- cells[cells$type != "cont", ]
types   <- unique(designs$type)
REFS    <- c("chisq", "pop", "scaled", "post", "ctad")
MAIN    <- c("random", "half", "one_factor", "extreme", "agree_rev")       # the kinds with all references
chunks$blocks <- chunks$to - chunks$from + 1
for (x in list(level, power, chunks)) if (!setequal(x$cell, cells$id)) stop("Results of ", dir, " are not complete.", call. = FALSE)
if (!setequal(corrected$cell, designs$id) || nrow(corrected) != 6L * nrow(designs)) stop("corrected.csv is not complete.", call. = FALSE)
done <- tapply(chunks$blocks, factor(chunks$cell, cells$id), sum)
if (any(done != cells$blocks)) cat("NOTE: a trial,", sum(done != cells$blocks), "cells have fewer blocks than planned.\n")

# The overall tests, which all tables but `parts` are about
own     <- level[level$statistic == "overall", ]
own$near_limit <- own$near_limit %in% TRUE               # NA in a trial with one block
ordinal <- own[own$type != "cont", ]
found   <- power[power$statistic == "overall", ]
away    <- found[found$type != "cont", ]

# Format ------------------------------------------------------------------------------

# .054 instead of 0.054, with a sign for differences; empty if there is no number
num <- function(x, digits = 3L, sign = FALSE) {
  text <- sprintf(paste0(if (sign) "%+." else "%.", digits, "f"), round(x, digits) + 0)
  ifelse(is.na(x), "", sub("^([+-]?)0\\.", "\\1.", text))
}
in_brackets <- function(x, y, ...) paste0(num(x, ...), ifelse(is.na(x) | is.na(y), "", paste0(" (", num(y), ")")))
code  <- function(x) paste0("`", x, "`")
md <- function(x) {
  x[] <- lapply(x, as.character)                         # otherwise apply() pads whole numbers with spaces
  c(paste0("| ", paste(names(x), collapse = " | "), " |"), paste0("|", strrep("---|", ncol(x))),
    apply(x, 1L, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}
# Data frame of a column of names and the columns of a matrix of texts
framed <- function(first, name, cells) {
  out <- data.frame(first, cells, check.names = FALSE, row.names = NULL)
  names(out)[seq_along(name)] <- name
  out
}

# Look-up -----------------------------------------------------------------------------

# Value of `column` for every design (rows of `cell`) and reference; stops if a row is there twice
value <- function(d, column, cell, reference, kind = NULL) {
  key  <- function(...) paste(..., sep = "|")
  keys <- if (is.null(kind)) key(d$cell, d$reference) else key(d$cell, d$reference, d$kind)
  want <- if (is.null(kind)) key(cell, reference) else key(cell, reference, kind)
  stopifnot(!anyDuplicated(keys))
  d[[column]][match(want, keys)]
}
has <- function(kind, among = designs$id) among[among %in% found$cell[found$kind == kind]]    # designs with this kind
# Mean share found over the designs that have the kind; NA if the reference was not computed for the kind. The exact
# designs have `post` and `ctad` for all kinds, the simulated ones for some: a mean over the exact ones alone would not be
# comparable with those of the other references.
mean_found <- function(reference, kind, column = "power", among = designs$id) {
  id   <- has(kind, among)
  x    <- value(found, column, id, reference, kind)
  gone <- is.na(x)
  if (any(gone) && !identical(gone, !designs$exact[match(id, designs$id)])) {
    stop(reference, ", ", kind, ": missing in some designs.", call. = FALSE)
  }
  mean(x)
}
grid_of <- function(f, rows, columns) {
  out <- vapply(columns, function(k) vapply(rows, f, 0, k), numeric(length(rows)))
  matrix(out, length(rows), dimnames = list(rows, columns))
}
tables <- list()

# Level -------------------------------------------------------------------------------

size <- table(factor(designs$type, types))
kept <- ordinal[ordinal$reference %in% REFS, ]
count <- function(x, by) as.vector(tapply(x, factor(by, REFS), sum))
by_type <- vapply(types, function(t) count(kept$kept[kept$type == t], kept$reference[kept$type == t]), numeric(length(REFS)))
colnames(by_type) <- sprintf("%s (%d)", code(types), size)
deviation <- as.vector(tapply(kept$max_deviation, factor(kept$reference, REFS), mean))
tables$kept <- md(data.frame(Reference = code(REFS), by_type, "All (26)" = count(kept$kept, kept$reference),
                             "Near a limit" = count(kept$near_limit, kept$reference),
                             "Mean largest deviation" = num(deviation), check.names = FALSE))

text <- vapply(REFS, function(r) {
  x <- value(ordinal, "rate", designs$id, r)
  k <- value(ordinal, "kept", designs$id, r)
  paste0(ifelse(k, paste0("**", num(x), "**"), num(x)), ifelse(value(ordinal, "near_limit", designs$id, r), "?", ""))
}, character(nrow(designs)))
colnames(text) <- code(REFS)
tables$level <- md(framed(code(sub("^p1_", "", designs$id)), "Design", text))

GROUPS  <- c("below -2", "-2 to -1", "-1 to 0", "0 to 1", "1 to 2", "above 2")
columns <- c(paste0("trait_", 1:6), "distance_4")
rows    <- rbind(data.frame(type = "all", reference = "chisq"),
                 expand.grid(reference = REFS[-1L], type = types, stringsAsFactors = FALSE)[2:1])
rate_in <- t(mapply(function(type, reference) {
  x <- ordinal[ordinal$reference == reference & (type == "all" | ordinal$type == type), columns]
  colMeans(x, na.rm = TRUE)                              # distance_4: only the designs with several factors have it
}, rows$type, rows$reference))
rate_in <- matrix(num(rate_in), nrow(rows), dimnames = list(NULL, c(GROUPS, "Distance above 95%")))
tables$groups <- md(framed(data.frame(ifelse(rows$type == "all", "all", code(rows$type)), code(rows$reference)),
                           c("Items", "Reference"), rate_in))

# Power -------------------------------------------------------------------------------

kinds <- intersect(PF_KINDS, away$kind)
refs  <- c(REFS, "lz", "best_equal", "best")
share <- grid_of(function(kind, r) mean_found(r, kind), kinds, refs)
as_text <- function(x) {
  out <- matrix(num(x), nrow(x))
  colnames(out) <- code(colnames(x))
  out
}
tables$power <- md(framed(data.frame(code(kinds), lengths(lapply(kinds, has))), c("Answers", "Designs"), as_text(share)))

# At the same level. The exact cells treat `post` and `ctad` as if they had unlimited replicates, so one06 is left out.
longer <- designs$id[!designs$exact]
refs   <- c(REFS, "lz", "best_equal")
# best_equal has the same level by definition, so its power is taken as it is
column <- function(r) if (r == "best_equal") "power" else "power_same"
same   <- grid_of(function(kind, r) mean_found(r, kind, column(r), longer), MAIN, refs)
n      <- lengths(lapply(MAIN, has, among = longer))
total  <- colSums(same * n) / sum(n)                     # mean over all pairs of a kind and a design
tables$power_same <- md(framed(data.frame(c(code(MAIN), "mean"), c(n, sum(n))), c("Answers", "Designs"), as_text(rbind(same, total))))

models <- intersect(names(PF_MODELS), cells$model)
all_types <- c(types, "cont")
scales <- vapply(all_types, function(t) {
  id <- paste("p1", models, t, sep = "_")
  in_brackets(value(found, "power", id, if (t == "cont") "chisq" else "scaled", "random"),
              value(found, "power", id, "best_equal", "random"))
}, character(length(models)))
colnames(scales) <- code(all_types)
tables$scales <- md(framed(code(models), "Model", scales))

# One statistic per factor, and corrections over persons ------------------------------

rule <- function(k, reference, measure) {
  i <- match(paste(k, reference, measure), paste(rules$rule, rules$reference, rules$measure))
  if (anyNA(i)) stop("rules.csv has no value for ", toString(measure[is.na(i)]), ".", call. = FALSE)
  rules$value[i]
}
wide <- designs$id[designs$model %in% c("three12", "three24")]
rows <- expand.grid(kind = c("one_factor", "random", "half"), reference = REFS, stringsAsFactors = FALSE)
part <- vapply(c("overall", "parts_bh", "all_bh"), function(s) {
  d <- power[power$statistic == s, ]
  mapply(function(kind, r) mean(value(d, "power", wide, r, kind)), rows$kind, rows$reference)
}, numeric(nrow(rows)))
gain <- rule(3, rows$reference, paste0("gain_", rows$kind))
stopifnot(length(wide) == 9L, all(abs(part[, "all_bh"] - part[, "overall"] - gain) < 1e-9))
part <- data.frame(num(part[, 1L]), num(part[, 2L]), num(part[, 3L]),
                   in_brackets(gain, rule(3, rows$reference, paste0("gain_", rows$kind, "_se")), sign = TRUE))
names(part) <- c("Overall", "Parts (BH)", "Overall and parts (BH)", "Difference (SE)")
tables$parts <- md(framed(data.frame(code(rows$reference), code(rows$kind)), c("Reference", "Answers"), part))

rows    <- expand.grid(correction = c("none", "holm", "bh"), reference = c("pop", "scaled"), stringsAsFactors = FALSE)
names_4 <- data.frame(code(rows$reference), c(none = "none", holm = "Holm", bh = "Benjamini-Hochberg")[rows$correction])
four    <- function(measure) rule(4, rows$reference, paste0(rows$correction, "_", measure))
tables$corrected <- md(framed(names_4, c("Reference", "Correction"), data.frame(
  Found = num(four("found")), "Found, relative to none" = num(four("found_ratio")),
  "Wrong among the flagged, mean (highest)" = in_brackets(four("wrong_share"), four("wrong_share_max")),
  "Samples with a wrong flag" = num(four("any_wrong")), check.names = FALSE)))
by_type <- vapply(types, function(t) num(mapply(function(r, k) {
  mean(corrected$found[corrected$type == t & corrected$reference == r & corrected$correction == k])
}, rows$reference, rows$correction)), character(nrow(rows)))
colnames(by_type) <- code(types)
tables$corrected_type <- md(framed(names_4, c("Reference", "Correction"), by_type))

# Smoother, small distances, continuous items -----------------------------------------

basis <- c("scaled_k5", "scaled", "scaled_k20")
of    <- function(column, f) vapply(basis, function(r) f(ordinal[[column]][ordinal$reference == r]), 0)
tables$basis <- md(data.frame(Reference = code(basis), "Level kept (of 26)" = of("kept", sum),
                              "Mean largest deviation" = num(of("max_deviation", mean)),
                              "Found, `random`" = num(vapply(basis, mean_found, 0, kind = "random")),
                              "Found, `agree_rev`" = num(vapply(basis, mean_found, 0, kind = "agree_rev")), check.names = FALSE))

rows  <- c("moderate", "middle", "midpoint", "straight", "agree")
refs  <- c("chisq", "pop", "scaled")
small <- rbind(vapply(refs, function(r) mean(ordinal$low[ordinal$reference == r]), 0),
               grid_of(function(kind, r) mean_found(r, kind, "low"), rows, refs))
tables$small <- md(framed(data.frame(c("follow the model", code(rows)), c(nrow(designs), lengths(lapply(rows, has)))),
                          c("Persons", "Designs"), as_text(small)))

id   <- paste0("p1_", PF_MAIN, "_cont")
rows <- c("random", "half", "extreme", "agree_rev")
cont <- vapply(rows, function(kind) {
  in_brackets(value(found, "power", id, "chisq", kind), value(found, "power", id, "best_equal", kind))
}, character(length(id)))
colnames(cont) <- code(rows)
tables$cont <- md(framed(data.frame(code(PF_MAIN), num(value(own, "rate", id, "chisq"))), c("Model", "Follow the model"),
                         cbind(cont, "`random`, `lz`" = num(value(found, "power", id, "lz", "random")))))

# README.md ---------------------------------------------------------------------------

file <- file.path(dirname(dir), "README.md")
text <- if (file.exists(file)) readLines(file, encoding = "UTF-8") else character()
written <- character()
for (k in names(tables)) {
  from <- which(text == paste0("<!-- readme_tables: ", k, " -->"))
  to   <- which(text == paste0("<!-- end ", k, " -->"))
  if (!length(from) && !length(to)) {
    cat("\nTable `", k, "` has no place in README.md:\n\n", sep = "")
    writeLines(tables[[k]])
    next
  }
  if (length(from) != 1L || length(to) != 1L || to < from) stop("The comments of the table '", k, "' are not a pair.", call. = FALSE)
  text    <- c(text[seq_len(from)], "", tables[[k]], "", text[to:length(text)])
  written <- c(written, k)
}
if (length(written)) {
  con <- file(file, "wb")
  writeLines(text, con, useBytes = TRUE)
  close(con)
  cat("\nTables written to README.md:", toString(written), "\n")
}

# Numbers for the text ----------------------------------------------------------------

cat("\nComputing time\n")
seconds <- chunks$sec_per_block * chunks$blocks
per <- (tapply(seconds, factor(chunks$cell, cells$id), sum) / done)
cat(sprintf("   %.1f hours with one process, %d blocks; seconds per block: %s %.0f (slowest), %s %.0f (fastest)\n", sum(seconds) / 3600,
            sum(chunks$blocks), names(which.max(per)), max(per), names(which.min(per)), min(per)))
for (k in c("few", "lavaan", "lavaan_ref", "mgcv", "code", "R_version", "os")) cat("  ", k, ":", toString(unique(chunks[[k]])), "\n")

cat("\nWhy the level is not kept: the rates outside .04 to .06 (overall) or .025 to .075 (inner groups)\n")
inner  <- c(paste0("trait_", 2:5), paste0("distance_", 1:3))
labels <- c("overall", GROUPS[2:5], "distance below 50%", "distance 50 to 80%", "distance 80 to 95%")
for (r in REFS) {
  x <- kept[kept$reference == r & !kept$kept, ]
  cat("  ", r, "-", nrow(x), "designs\n")
  for (i in seq_len(nrow(x))) {
    rates   <- unlist(x[i, c("rate", inner)])
    outside <- which(rates < c(0.04, rep(0.025, 7L)) - 1e-9 | rates > c(0.06, rep(0.075, 7L)) + 1e-9)
    stopifnot(length(outside) > 0L)
    cat("      ", sub("^p1_", "", x$cell[i]), if (x$near_limit[i]) "(near a limit)", ": ",
        paste(labels[outside], num(rates[outside]), collapse = "; "), "\n", sep = "")
  }
}

cat("\nSmallest and largest overall rate over the designs\n")
for (r in REFS) {
  x <- kept[kept$reference == r, ]
  cat(sprintf("   %-7s %s (%s) to %s (%s)\n", r, num(min(x$rate)), x$cell[which.min(x$rate)], num(max(x$rate)), x$cell[which.max(x$rate)]))
}

cat("\nDifferences in the share found, by kind: as the p-values are (all designs), at the same level (without one06)\n")
for (pair in list(c("scaled", "pop"), c("ctad", "scaled"))) for (kind in kinds) {
  if (is.na(share[kind, pair[1L]])) next
  at_same <- mean_found(pair[1L], kind, "power_same", longer) - mean_found(pair[2L], kind, "power_same", longer)
  cat(sprintf("   %-6s minus %-6s %-15s %s   %s\n", pair[1L], pair[2L], kind, num(share[kind, pair[1L]] - share[kind, pair[2L]], sign = TRUE),
              num(at_same, sign = TRUE)))
}
