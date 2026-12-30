# Tables of the results of parts 2 to 4 in README.md, from the CSV files of summarise.R and seeds.R only. Replaces the
# text between the comments `readme_tables: NAME` and `end NAME` in README.md, and prints the numbers that its text
# quotes. A table without such comments is printed instead.
#
#   Rscript dev/simulations/person-fit/readme_tables_2to4.R
#
# Settings: SIM_OUT, the directory of the results (default results_parts2to4). SIM_ROOT, the directory that holds it,
# results_seeds/ and README.md (default the directory of the study), so that a test can work on a copy. Needs base R
# only.
#
# Means are unweighted means over cells. A cell without a value (no dataset analysed, nobody in the group, nobody
# flagged) is left out of a mean; how often this happened is printed. Unless a table says something else, it is about
# the statistic `overall` over the answered items, without fitting again.

source(file.path("dev", "simulations", "person-fit", "common.R"))
source(file.path(PF_DIR, "readme_functions.R"))
if (!nzchar(Sys.getenv("SIM_OUT"))) Sys.setenv(SIM_OUT = "results_parts2to4")
dir   <- pf_out_dir()
read  <- function(name) utils::read.csv(file.path(dir, paste0(name, ".csv")))
ran       <- read("cells")
level     <- read("level")
power     <- read("power")
corrected <- read("corrected")
refit     <- read("refit")
paired    <- read("paired")
rules     <- read("rules")
chunks    <- read("chunks")

REFS  <- c("chisq", "pop", "scaled", "post", "ctad")
BASE  <- c("one12", "three12")
KINDS <- c("random", "half", "one_factor", "midpoint", "reversed", "straight_rev", "extreme", "agree_rev")
cells <- pf_cells_2to4()
if (!setequal(ran$cell, cells$id)) stop("Results of ", dir, " are not complete.", call. = FALSE)
ran   <- ran[match(cells$id, ran$cell), ]
fewer <- sum(ran$planned != cells$blocks)
if (fewer) cat("NOTE: a trial,", fewer, "cells have fewer datasets than planned.\n")
none  <- ran$cell[ran$analysed == 0]
if (length(none)) cat("NOTE: no dataset could be analysed in", toString(none), "\n")

# Look-up -----------------------------------------------------------------------------

main  <- function(d) d[d$statistic == "overall" & d$distance == "answered" & d$version == "none", ]
own   <- main(level)                                     # persons who follow the model
found <- main(power)                                     # persons who deviate from it
ids   <- function(which) cells$id[which]
cont  <- cells$type == "cont"
ord35 <- cells$type %in% c("ord3", "ord5")

# Value of `column` for every cell and reference; stops if a row is there twice
value <- function(d, column, cell, reference) {
  key <- function(cell, reference) paste(cell, reference)
  stopifnot(!anyDuplicated(key(d$cell, d$reference)))
  d[[column]][match(key(cell, reference), key(d$cell, d$reference))]
}
left_out <- character()
avg <- function(x, what) {                               # what: name for the list of the values that are left out
  if (anyNA(x)) left_out <<- c(left_out, sprintf("%s: %d of %d cells", what, sum(is.na(x)), length(x)))
  if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
}
# Mean over the cells for each of the references
mean_by <- function(d, column, cell, references = REFS, what = column) {
  vapply(references, function(r) avg(value(d, column, cell, r), paste(what, r)), 0)
}
count_by <- function(d, column, cell, references = REFS) {
  vapply(references, function(r) sum(value(d, column, cell, r) %in% TRUE), 0L)
}
rule <- function(k, reference, measure) {
  i <- match(paste(k, reference, measure), paste(rules$rule, rules$reference, rules$measure))
  if (anyNA(i)) stop("rules.csv has no value for ", toString(measure[is.na(i)]), ".", call. = FALSE)
  rules$value[i]
}
as_in_rules <- function(x, k, reference, measure) {
  same <- all.equal(unname(as.numeric(x)), rule(k, reference, measure), tolerance = 1e-9)
  if (!isTRUE(same)) stop("Not as in rules.csv: rule ", k, ", ", toString(unique(measure)), ".", call. = FALSE)
}
# Several numbers in one cell of a table, "-" for one that does not exist; empty if there is none at all
joined <- function(..., sep = " / ") {
  x <- cbind(...)
  ifelse(rowSums(x != "") == 0, "", apply(ifelse(x == "", "-", x), 1L, paste, collapse = sep))
}
table_of <- function(...) data.frame(..., check.names = FALSE, row.names = NULL)
# Matrix with one column per element of x, named
columns_of <- function(x, f, names = code(x)) {
  out <- lapply(x, f)
  stats::setNames(as.data.frame(out, col.names = seq_along(x)), names)
}
tables <- list()

# Reference (rule 2) ------------------------------------------------------------------

level_ids <- ids(cells$block == "2a" & !cont)
power_ids <- ids(cells$block %in% c("2b", "2c", "2d") & !cont)
types     <- c("ord2", "ord3", "ord5", "ord5s", "mixed")
type_of   <- cells$type[match(level_ids, cells$id)]
stopifnot(length(level_ids) == 30L, length(power_ids) == 57L)
kept      <- count_by(own, "kept", level_ids)
near      <- count_by(own, "near_limit", level_ids)
deviation <- mean_by(own, "max_deviation", level_ids)
same      <- mean_by(found, "power_same", power_ids)
as_in_rules(kept, 2, REFS, "kept")
as_in_rules(near, 2, REFS, "near_limit")
as_in_rules(deviation, 2, REFS, "mean_deviation")
as_in_rules(same, 2, REFS, "power_same")

CHOSEN <- REFS[rule(2, REFS, "chosen") %in% 1]
if (length(CHOSEN)) {
  cat("Reference of rule 2:", CHOSEN, "\n")
} else {
  CHOSEN <- REFS[order(-kept, deviation)[1L]]
  cat("NOTE: rule 2 makes no proposal. The tables use the reference that keeps the level in most cells",
      "(if equal, with the smaller mean deviation):", CHOSEN, "\n")
}

tables$rule2 <- table_of(
  Reference = code(REFS),
  columns_of(types, function(t) count_by(own, "kept", level_ids[type_of == t]),
             sprintf("%s (%d)", code(types), table(factor(type_of, types)))),
  "All (30)" = kept, "Near a limit" = near, "Mean largest deviation" = num(deviation),
  "Found at the same level" = num(same), "Seconds per dataset" = num(rule(2, REFS, "seconds"), 1L)
)

GROUPS  <- c("below -2", "-2 to -1", "-1 to 0", "0 to 1", "1 to 2", "above 2")
COLUMNS <- c("rate", paste0("trait_", 1:6), "distance_4", "score_1", "score_6")
cont_ids <- ids(cells$block == "2a" & cont)
several  <- cells$id[vapply(PF_MODELS[cells$model], `[`, 0, 1L) > 1]
stopifnot(length(cont_ids) == 12L)
tables$groups2 <- table_of(
  Items = c("`cont`", rep("ordinal, mixed", 5L)), Reference = code(c("chisq", REFS)),
  columns_of(COLUMNS, function(k) {
    those <- function(id) if (k == "distance_4") intersect(id, several) else id
    num(c(mean_by(own, k, those(cont_ids), "chisq"), mean_by(own, k, those(level_ids))))
  }, c("Overall", GROUPS, "Distance above 95%", "Score below -2", "Score above 2"))
)

# Power -------------------------------------------------------------------------------

of_kind <- function(kind, which) ids(cells$block == "2b" & cells$N == 1000L & cells$kind == kind & which)
stopifnot(setequal(KINDS, cells$kind[cells$block == "2b"]))
both_rates <- function(id, r) in_brackets(mean_by(found, "power_same", id, r), mean_by(found, "power", id, r))
tables$kinds2 <- table_of(
  Answers = code(KINDS),
  "`cont`, `chisq`" = vapply(KINDS, function(k) both_rates(of_kind(k, cont), "chisq"), ""),
  columns_of(REFS, function(r) vapply(KINDS, function(k) both_rates(of_kind(k, ord35), r), ""))
)

# Cell of part 2 with 1000 persons, for shares in percent
cell_2 <- function(model, type, kind, share) {
  id <- paste0("p2_", model, "_", type, "_N1000_", kind, ifelse(kind == "none", "", share))
  stopifnot(id %in% cells$id)
  id
}
rows <- expand.grid(share = c(5, 10, 20, 30), kind = c("random", "half"), stringsAsFactors = FALSE)
rows <- rbind(data.frame(share = 0, kind = "none"), rows)
rows <- merge(rows, data.frame(model = BASE), sort = FALSE)
three <- function(type, r) {
  id  <- cell_2(rows$model, type, rows$kind, rows$share)
  out <- data.frame(num(value(own, "rate", id, r)), num(value(found, "power", id, r)),
                    num(value(found, "power_same", id, r)))
  names(out) <- paste0(code(type), ", ", code(r), ": ", c("wrongly flagged", "found", "found at the same level"))
  out
}
nobody <- function(kind) ifelse(kind == "none", "nobody", code(kind))
tables$shares <- table_of(Model = code(rows$model), Answers = nobody(rows$kind), Share = paste0(rows$share, "%"),
                          three("cont", "chisq"), three("ord5", CHOSEN))

rows  <- expand.grid(kind = c("one_factor", "random", "half"), type = c("cont", "ord3", "ord5"),
                     stringsAsFactors = FALSE)
id    <- cell_2("three12", rows$type, rows$kind, 10)
used  <- ifelse(rows$type == "cont", "chisq", CHOSEN)
STATS <- c("overall", "parts_bh", "parts_holm", "all_bh", "all_holm")
of_statistic <- function(d, s) d[d$statistic == s & d$distance == "answered" & d$version == "none", ]
tables$factors2 <- table_of(Items = code(rows$type), Reference = code(used), Answers = code(rows$kind),
                            columns_of(STATS, function(s) {
  in_brackets(value(of_statistic(power, s), "power", id, used), value(of_statistic(level, s), "rate", id, used))
}))

# Corrections over persons ------------------------------------------------------------

rows <- data.frame(items = c("cont", rep("other", 5L)), reference = c("chisq", REFS))
cont_away <- ids(cells$block %in% c("2b", "2c", "2d") & cont)
stopifnot(length(cont_away) == 34L)
with_correction <- function(column, correction) {
  d <- corrected[corrected$correction == correction & corrected$statistic == "overall" &
                   corrected$distance == "answered" & corrected$version == "none", ]
  what <- paste0(column, " (", correction, ")")
  c(mean_by(d, column, cont_away, "chisq", what), mean_by(d, column, power_ids, what = what))
}
holm <- with_correction("found", "holm")
as_in_rules(holm[1L] / with_correction("found", "none")[1L], 4, "chisq", "holm_found_ratio")
as_in_rules(with_correction("wrong_share", "bh")[1L], 4, "chisq", "bh_wrong_share")
tables$corrections2 <- table_of(
  Items = ifelse(rows$items == "cont", "`cont`", "ordinal, mixed"), Reference = code(rows$reference),
  "None: found" = num(with_correction("found", "none")),
  "None: wrong among the flagged" = num(with_correction("wrong_share", "none")),
  "Holm: found" = num(holm),
  "Holm: wrong among the flagged" = num(with_correction("wrong_share", "holm")),
  "Holm: datasets with a wrong flag" = num(with_correction("any_wrong", "holm")),
  "BH: found" = num(with_correction("found", "bh")),
  "BH: wrong among the flagged" = num(with_correction("wrong_share", "bh"))
)

# Fitting again -----------------------------------------------------------------------

rows <- data.frame(kind  = c("none", rep(c("random", "half"), each = 4L), "extreme", "agree_rev"),
                   share = c(0, rep(c(5, 10, 20, 30), 2L), 10, 10))
refit_table <- function(type, r) {
  of <- function(column, version, digits = 3L, sign = FALSE) {
    d <- refit[refit$version == version, ]
    x <- vapply(seq_len(nrow(rows)), function(i) {
      v <- value(d, column, cell_2(BASE, type, rows$kind[i], rows$share[i]), r)
      if (rows$kind[i] == "none" && startsWith(column, "found")) NA_real_ else avg(v, paste("refit", column, r))
    }, 0)
    num(x, digits, sign)
  }
  # "Before" is about the datasets in which all versions finished, so that it is the same for both
  three <- function(name, ...) {
    before <- of(paste0(name, "_before"), "p01", ...)
    stopifnot(identical(before, of(paste0(name, "_before"), "bh", ...)))
    joined(before, of(paste0(name, "_after"), "p01", ...), of(paste0(name, "_after"), "bh", ...))
  }
  table_of(Answers = nobody(rows$kind), Share = paste0(rows$share, "%"),
           "Wrongly flagged" = three("wrong"), "Found" = three("found"),
           "Bias of the loadings" = three("bias", sign = TRUE),
           "Refits" = joined(of("refits", "p01", 1L), of("refits", "bh", 1L)))
}
tables$refit_cont    <- refit_table("cont", "chisq")
ordinal_refit        <- if (CHOSEN == "chisq") "pop" else CHOSEN            # chisq is not a reference of these cells
if (CHOSEN == "chisq") cat("NOTE: the models with ordinal items were not fitted again with `chisq`; `pop` instead.\n")
tables$refit_ordinal <- refit_table("ord5", ordinal_refit)

# Missing answers ---------------------------------------------------------------------

rows   <- rbind(data.frame(distance = "answered", reference = "chisq", type = "cont"),
                expand.grid(distance = c("all", "answered"), reference = REFS, type = "ord5", stringsAsFactors = FALSE))
part_3 <- function(type, kind, mar) {
  ids(cells$part == 3L & cells$type == type & cells$kind == kind & (cells$missing == "mar") == mar)
}
per_row <- function(f) vapply(seq_len(nrow(rows)), function(i) {
  at <- function(d) d[d$statistic == "overall" & d$version == "none" & d$distance == rows$distance[i], ]
  f(at(level), at(power), rows$type[i], rows$reference[i])
}, 0)
stopifnot(length(part_3("ord5", "none", FALSE)) == 8L, length(part_3("ord5", "none", TRUE)) == 4L)
kept_3 <- per_row(function(l, p, type, r) count_by(l, "kept", part_3(type, "none", FALSE), r))
near_3 <- per_row(function(l, p, type, r) count_by(l, "near_limit", part_3(type, "none", FALSE), r))
dev_3  <- per_row(function(l, p, type, r) mean_by(l, "max_deviation", part_3(type, "none", FALSE), r))
named  <- paste(ifelse(rows$type == "cont", "continuous", "ordinal"), rows$distance, sep = "_")
as_in_rules(kept_3, 6, rows$reference, paste0(named, "_kept"))
as_in_rules(near_3, 6, rows$reference, paste0(named, "_near_limit"))
as_in_rules(dev_3, 6, rows$reference, paste0(named, "_mean_deviation"))
found_3 <- function(mar) {
  in_brackets(per_row(function(l, p, type, r) mean_by(p, "power_same", part_3(type, "random", mar), r)),
              per_row(function(l, p, type, r) mean_by(p, "power", part_3(type, "random", mar), r)))
}
tables$missing2 <- table_of(
  Items = code(rows$type), Reference = code(rows$reference), Distance = code(rows$distance),
  "MCAR: level kept (of 8)" = kept_3, "Near a limit" = near_3, "Mean largest deviation" = num(dev_3),
  columns_of(1:3, function(k) {
    num(per_row(function(l, p, type, r) mean_by(l, paste0("missing_", k), part_3(type, "none", FALSE), r)))
  }, c("0 missing", "1-2 missing", "3 or more missing")),
  "MAR: level kept (of 4)" = per_row(function(l, p, type, r) count_by(l, "kept", part_3(type, "none", TRUE), r)),
  "MCAR: found at the same level (as they are)" = found_3(FALSE),
  "MAR: found at the same level (as they are)" = found_3(TRUE)
)

# Wrong assumptions, and styles in all people -----------------------------------------

STYLES <- c("all_extreme", "all_agree_rev")
wrong  <- cells[cells$part == 4L & !cells$violation %in% STYLES, ]
wrong  <- wrong[order(match(wrong$violation, PF_VIOLATIONS), wrong$type, wrong$model), ]
stopifnot(nrow(wrong) == 16L)
tables$violations <- table_of(
  Violation = code(wrong$violation), Items = code(wrong$type), Model = code(wrong$model),
  columns_of(REFS, function(r) {
    x <- value(own, "rate", wrong$id, r)
    paste0(num(x), ifelse(is.na(x), "", ifelse(grepl("_as_cont$", wrong$violation) & x > 0.10, "!!",
                                               ifelse(x > 0.075, "!", ""))))
  })
)
rows <- cells[cells$part == 4L & cells$violation %in% STYLES, ]
rows <- rows[order(match(rows$violation, STYLES), rows$type, rows$model), ]
used <- ifelse(rows$type == "cont", "chisq", CHOSEN)
stopifnot(nrow(rows) == 8L)
tables$styles2 <- table_of(
  Style = code(rows$violation), Items = code(rows$type), Model = code(rows$model), Reference = code(used),
  columns_of(c("rate", paste0("style_", 1:5)), function(k) num(value(own, k, rows$id, used)),
             c("Overall", "below -1.5", "-1.5 to -.5", "-.5 to .5", ".5 to 1.5", "above 1.5"))
)

# Unusually small distances -----------------------------------------------------------

tables$small2 <- table_of(
  Items = c("`cont`", rep("ordinal, mixed", 5L)), Reference = code(c("chisq", REFS)),
  "Follow the model" = num(c(mean_by(own, "low", cont_ids, "chisq"), mean_by(own, "low", level_ids))),
  columns_of(KINDS, function(k) {
    num(c(mean_by(found, "low", of_kind(k, cont), "chisq"), mean_by(found, "low", of_kind(k, ord35))))
  })
)

# Number of simulated persons and seeds -----------------------------------------------

file <- file.path(dirname(dir), "results_seeds", "seeds.csv")
if (file.exists(file)) {
  seeds <- utils::read.csv(file)
  rows  <- unique(seeds[c("reference", "distance", "size")])
  rows  <- rows[order(match(rows$reference, REFS), rows$distance, rows$size), ]
  if (any(seeds$seeds != ifelse(seeds$reference %in% c("post", "ctad") | seeds$distance == "lavaan", 20L, 100L))) {
    cat("NOTE: seeds.csv is a trial with fewer seeds than planned.\n")
  }
  per_model <- function(model) {
    of <- function(column, group) {
      d <- seeds[seeds$cell == paste0("p2_", model, "_ord5_N1000_random10") & seeds$group == group, ]
      key <- function(x) paste(x$reference, x$distance, x$size)
      stopifnot(!anyDuplicated(key(d)), setequal(key(d), key(rows)))
      d[[column]][match(key(rows), key(d))]
    }
    more <- !is.na(of("more_persons", "all"))            # the tails only from the additional persons
    sd_p <- joined(num(ifelse(more, of("more_sd_p", "all"), of("sd_p", "all")), 4L),
                   num(of("more_sd_p", "lowest"), 4L), num(of("more_sd_p", "highest"), 4L))
    out  <- data.frame(ifelse(more, sd_p, sub(" .*", "", sd_p)),
                       joined(num(of("differ_none", "all"), 4L), num(of("differ_holm", "all"), 4L),
                              num(of("differ_bh", "all"), 4L)))
    stats::setNames(out, paste0(code(model), ": ", c("SD of p (all / lowest / highest scores)",
                                                     "other decision (none / Holm / BH)")))
  }
  tables$seeds <- table_of(Reference = code(rows$reference), Distance = rows$distance,
                           Size = format(rows$size, big.mark = ",", trim = TRUE, scientific = FALSE),
                           per_model("one12"), per_model("three12"))
} else {
  cat("NOTE: there is no results_seeds/seeds.csv, so that the table `seeds` is not written.\n")
}

# Datasets that were not analysed -----------------------------------------------------

REASONS <- c(missing_category = "Missing category", fit_error = "Fit error", not_converged = "Not converged",
             improper_solution = "Improper solution", analysis_error = "Analysis error")
stopifnot(all(rowSums(ran[names(REASONS)]) == ran$planned - ran$analysed))
lost    <- ran[ran$analysed < ran$planned, ]
reasons <- names(REASONS)[colSums(lost[names(REASONS)]) > 0]
if (!nrow(lost)) {
  tables$lost <- table_of(Cells = "none", Planned = sum(ran$planned), Analysed = sum(ran$analysed))
} else if (nrow(lost) <= 12L) {
  tables$lost <- table_of(Cell = code(lost$cell), Planned = lost$planned, Analysed = lost$analysed,
                          stats::setNames(lost[reasons], REASONS[reasons]))
} else {
  # All cells with this model, these items and this N, also those that lost nothing
  group <- function(x) paste(x$model, x$type, x$N)
  all_n <- ran[group(ran) %in% group(lost), ]
  all_n <- all_n[order(match(all_n$model, names(PF_MODELS)), match(all_n$type, c("cont", types)), all_n$N), ]
  parts <- split(all_n, factor(group(all_n), unique(group(all_n))))
  first <- do.call(rbind, lapply(parts, `[`, 1L, ))
  total <- function(column) vapply(parts, function(x) sum(x[[column]]), 0)
  tables$lost <- table_of(Model = code(first$model), Items = code(first$type), N = first$N,
                          Cells = vapply(parts, nrow, 0L), Planned = total("planned"), Analysed = total("analysed"),
                          columns_of(reasons, total, REASONS[reasons]))
}

write_tables(lapply(tables, md), file.path(dirname(dir), "README.md"))

# Numbers for the text ----------------------------------------------------------------

range_text <- function(x, digits = 3L) {
  if (all(is.na(x))) "-" else paste(num(min(x, na.rm = TRUE), digits), "to", num(max(x, na.rm = TRUE), digits))
}
if (length(left_out)) {
  cat("\nCells without a value, left out of the means:\n")
  cat(paste0("   ", unique(left_out), "\n"), sep = "")
}

cat("\nRates of persons who follow the model in 2a: overall; groups that count (factor values from -2 to 2, distance",
    "below the 95% quantile)\n")
inner <- c(paste0("trait_", 2:5), paste0("distance_", 1:3))
ranges_of <- function(name, id, r) {
  x <- own[own$cell %in% id & own$reference == r, ]
  cat(sprintf("   %-12s %s; %s\n", name, range_text(x$rate), range_text(unlist(x[inner]))))
}
ranges_of("cont, chisq", cont_ids, "chisq")
for (r in REFS) ranges_of(r, level_ids, r)

cat("\nStandard errors by N: rates of persons who follow the model; share found; share found at the same level\n")
for (n in c(300L, 1000L)) {
  cat(sprintf("   N = %-4d %s; %s; %s\n", n, range_text(own$se[own$N == n], 4L), range_text(found$se[found$N == n], 4L),
              range_text(found$se_same[found$N == n], 4L)))
}

# As printed in the tables; the numbers of a cell with several ones are taken one by one
cat("\nSmallest and largest value of every column of the tables\n")
for (k in names(tables)) {
  x     <- tables[[k]]
  first <- names(x) %in% c("Cell", "Cells", "Model", "Items", "N", "Violation", "Style", "Reference", "Distance",
                           "Size", "Answers", "Share")
  label <- do.call(paste, unname(x[first]))
  cat("  ", k, "\n")
  for (column in names(x)[!first]) {
    parts <- strsplit(gsub("[!)]", "", as.character(x[[column]])), " / | \\(")
    for (j in seq_len(max(lengths(parts)))) {
      text <- vapply(parts, `[`, "", j)
      v    <- suppressWarnings(as.numeric(text))         # "-" is no number
      if (all(is.na(v))) next
      at <- function(i) paste0(text[i], " (", label[i], ")")
      cat("      ", column, if (max(lengths(parts)) > 1L) paste0(" [", j, "]"), ": ", at(which.min(v)), " to ",
          at(which.max(v)), "\n", sep = "")
    }
  }
}

cat("\nCalls of mgcv and those with a warning\n")
for (p in c("overall", "parts", "refit")) {
  total <- colSums(ran[paste0("mgcv_", p, c("_calls", "_warned"))])
  cat(sprintf("   %-8s %d, %d\n", p, total[1L], total[2L]))
}

cat("\nGrids of the cells with ordinal or mixed items: datasets; share with the full grid of three factors, with more",
    "nodes than usual, with fewer than needed\n")
for (n in c(300L, 1000L)) {
  x <- ran[ran$N == n & ran$type != "cont", ]
  cat(sprintf("   N = %-4d %d; %s; %s; %s\n", n, sum(x$analysed), num(sum(x$full_grid) / sum(x$analysed), 4L),
              num(sum(x$more_nodes) / sum(x$analysed), 4L), num(sum(x$node_limit) / sum(x$analysed), 4L)))
}

cat("\nFitting again: mean number of refits, share that stopped after ten without having settled (means over the",
    "cells); datasets that failed\n")
for (r in c("chisq", "pop", "scaled")) for (v in c("p01", "bh")) {       # `post` and `ctad` have the rounds of `pop`
  x <- refit[refit$reference == r & refit$version == v, ]
  cat(sprintf("   %-6s %-3s %s, %s (highest %s); %d\n", r, v, num(mean(x$refits, na.rm = TRUE), 2L),
              num(mean(x$not_settled, na.rm = TRUE)), num(max(x$not_settled, na.rm = TRUE)), sum(x$failed)))
}

cat("\nOther references minus `", CHOSEN, "`, same persons, 57 cells: mean (smallest, largest cell)\n", sep = "")
pairs <- paired[paired$distance == "answered", ]
minus <- function(r, column) if (r == "scaled") rep(0, 57L) else value(pairs, column, power_ids, r)
for (r in setdiff(REFS, CHOSEN)) {
  text <- vapply(c("found", "found_same"), function(column) {
    x <- minus(r, column) - minus(CHOSEN, column)
    if (all(is.na(x))) return("-")
    at <- function(i) paste(num(x[i], sign = TRUE), sub("^p2_", "", power_ids[i]))
    sprintf("%s (%s, %s)", num(mean(x, na.rm = TRUE), sign = TRUE), at(which.min(x)), at(which.max(x)))
  }, "")
  cat(sprintf("   %-6s found %s; at the same level %s\n", r, text[1L], text[2L]))
}

cat("\nComputing time in hours with one process:")
hours <- chunks$sec_per_block * (chunks$to - chunks$from + 1) / 3600
hours <- tapply(hours, cells$part[match(chunks$cell, cells$id)], sum)
cat(sprintf(" part %s %.1f;", names(hours), hours), sprintf("all %.1f\n", sum(hours)))
for (k in c("few", "lavaan", "lavaan_ref", "mgcv", "code", "R_version", "os")) {
  cat("  ", k, ":", toString(unique(chunks[[k]])), "\n")
}
