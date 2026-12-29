# Tables of README.md for the cells of "Limits of validity" (other response formats, two groups)
# and for the two ordinal cells with an omitted cross-loading. Nothing is simulated.
#   Rscript dev/simulations/item-fit-reference/limits_tables.R
# Reads summary.csv, datasets.csv and chunks.csv of the results directories below and
#   - replaces the text between `<!-- limits_tables: NAME -->` and `<!-- end NAME -->` in README.md by
#     the table NAME. Cells of a directory that is not there yet appear as "-";
#   - writes variants_limits.csv: means over the cells of an item type and a number of items, for every
#     number of bins and both methods (refit reference; the types that are compared hold the same cells);
#   - writes crossload_exact.csv: the exact test for the omitted cross-loading. summary.csv has none for
#     the ordinal cells, because the correct model of these designs was computed in another run and is
#     stored in another directory. The critical values come from those datasets, by the rule of
#     summarise.R. This needs the .rds files, which are not tracked: they are looked for in the
#     directory of this script and then in SIM_STORED, as in check_limits.R. Without them the stored
#     crossload_exact.csv is used;
#   - writes critical_values.csv from the same kind of files (and leaves it as it is without them): for
#     the misfitting item in the cells with other response formats and with three categories, 5
#     plausible values, 10 bins: the critical value of the exact test and the medians, over the
#     datasets, of the critical value of the refit reference and of the observed statistic;
#   - prints the facts that the text of README.md states.

source(file.path("dev", "simulations", "item-fit-reference", "common.R"))
options(width = 180)
dirs <- c("results", "results_actions_one04", "results_actions_one12_n300", "results_actions_three09_n300",
          "results_actions_n1000", "results_actions_crossload", "results_actions_formats_short",
          "results_actions_formats_one12_n300", "results_actions_formats_one12_n1000",
          "results_actions_groups")
new  <- dirs[7:10]
read <- function(file, from = dirs) {
  from <- from[file.exists(file.path(FI_DIR, from, file))]
  x    <- lapply(from, function(d) data.frame(dir = d, utils::read.csv(file.path(FI_DIR, d, file))))
  cols <- unique(unlist(lapply(x, names)))
  do.call(rbind, lapply(x, function(d) {
    d[setdiff(cols, names(d))] <- NA
    d[cols]
  }))
}
cells <- fi_cells()
s     <- read("summary.csv")
s     <- s[s$by != "score" & (s$reference %in% "refit" | s$scores == "true"), ]
stopifnot(!anyDuplicated(s[c("id", "scores", "stat", "n_bins", "method")]))
added <- cells[cells$idx > 52L, ]
gone  <- setdiff(added$id, s$id)
cat("Cells of \"Limits of validity\" without results:", if (length(gone)) paste(length(gone), "of", nrow(added)) else "none", "\n")

# One value per cell; NA for cells without results
val <- function(id, scores, stat, col, n_bins = "10", method = "bins") {
  d <- s[s$scores == scores & s$stat == stat & s$n_bins == n_bins & s$method == method, ]
  d[[col]][match(id, d$id)]
}
num <- function(x, digits, drop0 = TRUE) {
  out <- formatC(x, format = "f", digits = digits)
  if (drop0) out <- sub("^(-?)0[.]", "\\1.", out)
  ifelse(is.na(x), "-", out)
}
pct  <- function(x, se = NULL) {
  out <- num(100 * x, 1, FALSE)
  if (is.null(se)) out else ifelse(is.na(x), "-", paste0(out, " (", num(100 * se, 1, FALSE), ")"))
}
prop <- function(x) num(x, 2)
int  <- function(x) ifelse(is.na(x), "-", as.character(x))
markdown <- function(d) {
  d[] <- lapply(d, function(x) trimws(as.character(x)))
  row <- function(x) paste0("| ", paste(x, collapse = " | "), " |")
  c(row(trimws(names(d))), row(rep("---", ncol(d))), apply(as.matrix(d), 1L, row))
}
tables <- list()

# Other response formats ------------------------------------------------------------

types <- c(ord2 = "2: 50/50", ord2s = "2: 80/20", ord = "3: equal", ord5 = "5: symmetric", ord5s = "5: skewed")
form  <- cells[cells$type %in% names(types) & cells$model %in% c("one04", "one06", "one12") & cells$cond != "crossload", ]
form  <- form[form$cond == "correct" | form$model != "one04", ]
form  <- form[order(form$J, form$N, match(form$cond, c("correct", "quadratic", "ceiling")), match(form$type, names(types))), ]

f <- form[form$cond == "correct", ]
tables$formats_level <- data.frame(
  Items = f$J, N = f$N, `Categories` = types[f$type], Datasets = int(val(f$id, "pv", "q1", "n")),
  `Q1` = pct(val(f$id, "pv", "q1", "reject"), val(f$id, "pv", "q1", "reject_se")),
  `Q1, Holm` = pct(val(f$id, "pv", "q1", "holm_any"), val(f$id, "pv", "q1", "holm_any_se")),
  `Q1, pv1` = pct(val(f$id, "pv1", "q1", "reject"), val(f$id, "pv1", "q1", "reject_se")),
  `RMSD` = pct(val(f$id, "pv", "rmsd", "reject"), val(f$id, "pv", "rmsd", "reject_se")),
  `RMSD, Holm` = pct(val(f$id, "pv", "rmsd", "holm_any"), val(f$id, "pv", "rmsd", "holm_any_se")),
  `RMSD, pv1` = pct(val(f$id, "pv1", "rmsd", "reject"), val(f$id, "pv1", "rmsd", "reject_se")),
  check.names = FALSE)

f <- form[form$cond != "correct", ]
tables$formats_power <- data.frame(
  Items = f$J, N = f$N, Misfit = f$cond, `Categories` = types[f$type], n = int(val(f$id, "pv", "q1", "n")),
  `Q1: pv` = prop(val(f$id, "pv", "q1", "power")), `pv1` = prop(val(f$id, "pv1", "q1", "power")),
  `exact pv` = prop(val(f$id, "pv", "q1", "power_exact")), `exact true` = prop(val(f$id, "true", "q1", "power_exact")),
  others = prop(val(f$id, "pv", "q1", "others")),
  `RMSD: pv` = prop(val(f$id, "pv", "rmsd", "power")), ` pv1` = prop(val(f$id, "pv1", "rmsd", "power")),
  ` exact pv` = prop(val(f$id, "pv", "rmsd", "power_exact")),
  ` exact true` = prop(val(f$id, "true", "rmsd", "power_exact")),
  ` others` = prop(val(f$id, "pv", "rmsd", "others")), check.names = FALSE)

# Means over the cells (N = 300 and 1000, quadratic and ceiling) of a type and number of items
v    <- fi_stat_variants()
grid <- merge(expand.grid(scores = c("pv", "pv1"), type = names(types), model = c("one06", "one12"),
                          stringsAsFactors = FALSE), v)
variants <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
  g <- grid[i, ]
  f <- form[form$type == g$type & form$model == g$model, ]
  if (!all(f$id %in% s$id)) return(NULL)
  get  <- function(col, cond) val(f$id[(f$cond == "correct") == cond], g$scores, g$stat, col, g$n_bins, g$method)
  data.frame(items = f$J[1L], type = g$type, g[c("scores", "stat", "method", "n_bins")], designs = sum(f$cond == "correct"),
             level = mean(get("reject", TRUE)), level_min = min(get("reject", TRUE)), level_max = max(get("reject", TRUE)),
             misfit_cells = sum(f$cond != "correct"), power = mean(get("power", FALSE)),
             power_exact = mean(get("power_exact", FALSE)), others = mean(get("others", FALSE)))
}))
# Only numbers of items for which every type is there
full <- names(which(tapply(variants$type, variants$items, function(x) length(unique(x))) == length(types)))
variants <- variants[variants$items %in% full, ]
variants <- variants[order(variants$items, match(variants$type, names(types)), variants$scores, variants$stat,
                           variants$method, match(variants$n_bins, FI_NBINS)), ]
m <- c("level", "level_min", "level_max", "power", "power_exact", "others")
variants[m] <- lapply(variants[m], round, digits = 4)
utils::write.csv(variants, file.path(FI_DIR, "variants_limits.csv"), row.names = FALSE)
b <- expand.grid(n_bins = FI_NBINS, stat = c("q1", "rmsd"), items = c(6L, 12L), stringsAsFactors = FALSE)
tables$formats_bins <- data.frame(Items = b$items, Statistic = ifelse(b$stat == "q1", "Q1", "RMSD"), Bins = b$n_bins,
  vapply(types, function(label) {
    type <- names(types)[types == label]
    x <- variants[variants$type == type & variants$scores == "pv" & variants$method == "bins", ]
    x <- x[match(paste(b$items, b$stat, b$n_bins), paste(x$items, x$stat, x$n_bins)), ]
    ifelse(is.na(x$level), "-", paste(pct(x$level), prop(x$power), prop(x$power_exact), sep = " / "))
  }, character(nrow(b))), check.names = FALSE)
names(tables$formats_bins)[-(1:3)] <- types

# Two groups ------------------------------------------------------------------------

g <- cells[cells$model == "one06" & cells$type %in% c("cont", "ord") & cells$N == 300L | cells$model == "one06g2", ]
g <- g[order(g$type, g$model, g$N, match(g$cond, c("correct", "quadratic", "ceiling"))), ]
g$groups <- fi_groups(g$model)
name <- function(g) paste0(g$design, ifelse(g$groups == 1L, " (one group)", ""))
f <- g[g$cond == "correct", ]
one <- function(stat) {
  x <- data.frame(pct(val(f$id, "pv", stat, "reject"), val(f$id, "pv", stat, "reject_se")),
                  pct(val(f$id, "pv", stat, "reject_g1"), val(f$id, "pv", stat, "reject_g1_se")),
                  pct(val(f$id, "pv", stat, "reject_g2"), val(f$id, "pv", stat, "reject_g2_se")),
                  pct(val(f$id, "pv", stat, "holm_any"), val(f$id, "pv", stat, "holm_any_se")))
  stats::setNames(x, paste0(if (stat == "q1") "Q1: " else "RMSD: ", c("all", "group 1", "group 2", "Holm")))
}
tables$groups_level <- data.frame(Design = name(f), `Cases per group` = f$N / f$groups, Units = fi_units(f),
                                  Datasets = int(val(f$id, "pv", "q1", "n")), one("q1"), one("rmsd"), check.names = FALSE)
f <- g[g$cond != "correct", ]
one <- function(stat) {
  x <- data.frame(prop(val(f$id, "pv", stat, "power")), prop(val(f$id, "pv", stat, "same_item_g2")),
                  prop(val(f$id, "pv", stat, "others")), prop(val(f$id, "pv", stat, "power_exact")),
                  prop(val(f$id, "pv", stat, "same_item_g2_exact")), prop(val(f$id, "true", stat, "power_exact")),
                  prop(val(f$id, "true", stat, "same_item_g2_exact")))
  stats::setNames(x, paste0(if (stat == "q1") "Q1: " else "RMSD: ",
                            c("group 1", "same item, group 2", "others", "exact, group 1", "exact, same item, group 2",
                              "exact true, group 1", "exact true, same item, group 2")))
}
for (stat in c("q1", "rmsd")) {
  tables[[paste0("groups_power_", stat)]] <- data.frame(Design = name(f), Misfit = f$cond, n = int(val(f$id, "pv", "q1", "n")),
                                                        one(stat), check.names = FALSE)
}

# Omitted cross-loading -------------------------------------------------------------

rds <- function(dir, id) {
  file <- file.path(c(FI_DIR, Sys.getenv("SIM_STORED", FI_DIR)), dir, paste0(id, ".rds"))
  file <- file[file.exists(file)]
  if (length(file)) readRDS(file[1L])
}
cross <- data.frame(design = c("three09_cont_N300", "three09_cont_N1000", "three09_ord_N300", "three09_ord_N1000"),
                    null = c("results", "results", "results_actions_three09_n300", "results_actions_n1000"),
                    dir = c("results", "results", "results_actions_crossload", "results_actions_crossload"))
cross$id <- paste0(cross$design, "_crossload")
exact <- lapply(seq_len(nrow(cross)), function(i) {
  x0 <- rds(cross$null[i], paste0(cross$design[i], "_correct"))
  x1 <- rds(cross$dir[i], cross$id[i])
  if (is.null(x0) || is.null(x1)) return(NULL)
  # Another version of lavaan, other parameters or other scores would make the comparison meaningless
  same <- c("model", "J", "type", "N")
  stopifnot(fi_cell_lavaan(x0)$version == fi_cell_lavaan(x1)$version, fi_cell_ml(x0) == fi_cell_ml(x1),
            identical(as.list(x0$cell[same]), as.list(x1$cell[same])))
  j   <- fi_structure(x1$cell$model)$target
  ok  <- function(x) Filter(function(d) d$status == "ok", x$datasets)
  obs <- function(x) vapply(ok(x), function(d) d$obs[j, , ], matrix(0, length(FI_KINDS), nrow(fi_variants())))
  a0  <- obs(x0)
  a1  <- obs(x1)
  w   <- which(fi_variants()$by == "pred")
  out <- merge(data.frame(k = w, fi_variants()[w, c("method", "n_bins", "stat")]), data.frame(m = seq_along(FI_KINDS)))
  p   <- t(mapply(function(m, k) {
    r <- a1[m, k, ] > stats::quantile(a0[m, k, ], 1 - FI_ALPHA, names = FALSE, na.rm = TRUE)
    r <- r[!is.na(r)]
    c(mean(r), stats::sd(r) / sqrt(length(r)), length(r))
  }, out$m, out$k))
  data.frame(id = cross$id[i], correct_from = cross$null[i], n_correct = dim(a0)[3L], n = dim(a1)[3L],
             scores = FI_KINDS[out$m], out[c("method", "n_bins", "stat")], power_exact = round(p[, 1L], 5),
             power_exact_se = round(p[, 2L], 5), n_used = p[, 3L])
})
file <- file.path(FI_DIR, "crossload_exact.csv")
if (!any(vapply(exact, is.null, NA))) {
  exact <- do.call(rbind, exact)
  utils::write.csv(exact, file, row.names = FALSE)
  # The rule against summarise.R, for the cells for which summary.csv has the exact test
  own  <- exact[startsWith(exact$id, "three09_cont"), ]
  ref  <- mapply(val, own$id, own$scores, own$stat, MoreArgs = list(col = "power_exact"), own$n_bins, own$method)
  cat("Exact test for the continuous cells equal to summary.csv:", sum(abs(own$power_exact - ref) < 1e-9), "of", nrow(own), "\n")
  stopifnot(abs(own$power_exact - ref) < 1e-9)
} else {
  cat(".rds files not found: exact test for the cross-loading taken from crossload_exact.csv\n")
  exact <- utils::read.csv(file)
}
# Critical values: exact test against the refit reference
crit <- do.call(rbind, lapply(which(form$cond != "correct"), function(i) {
  f    <- form[i, ]
  from <- s$dir[match(f$id, s$id)]
  if (is.na(from)) return(NULL)
  x1 <- rds(from, f$id)
  x0 <- rds(from, paste0(f$design, "_correct"))
  if (is.null(x0) || is.null(x1)) return(data.frame(id = f$id, found = FALSE))
  j  <- fi_structure(f$model)$target
  do.call(rbind, lapply(c("q1", "rmsd"), function(stat) {
    k   <- which(fi_variants()$by == "pred" & fi_variants()$stat == stat & fi_variants()$n_bins == "10" &
                   fi_variants()$method == "bins")
    get <- function(x, what) {
      vapply(Filter(function(d) d$status == "ok", x$datasets), function(d) {
        if (what == "obs") d$obs[j, 2L, k] else d$crit$refit[j, 2L, k]
      }, 0)
    }
    med <- function(x) stats::median(x, na.rm = TRUE)
    data.frame(id = f$id, found = TRUE, stat = stat,
               exact = stats::quantile(get(x0, "obs"), 1 - FI_ALPHA, names = FALSE, na.rm = TRUE),
               refit_correct = med(get(x0, "crit")), refit_misfit = med(get(x1, "crit")),
               observed_correct = med(get(x0, "obs")), observed_misfit = med(get(x1, "obs")))
  }))
}))
if (all(crit$found)) {
  crit[-(1:3)] <- lapply(crit[-(1:3)], signif, digits = 4)
  utils::write.csv(crit[-2L], file.path(FI_DIR, "critical_values.csv"), row.names = FALSE)
} else {
  cat(".rds files not found: critical_values.csv is left as it is\n")
}

both <- function(r, q) ifelse(is.na(r) & is.na(q), "-", paste(prop(r), prop(q), sep = " / "))
of   <- function(scores, stat) {
  d <- exact[exact$scores == scores & exact$stat == stat & exact$n_bins == "10" & exact$method == "bins", ]
  d$power_exact[match(cross$id, d$id)]
}
pw <- function(scores) both(val(cross$id, scores, "rmsd", "power"), val(cross$id, scores, "q1", "power"))
tables$crossload <- data.frame(Cell = cross$id, n = val(cross$id, "pv", "q1", "n"),
  `correct datasets` = exact$n_correct[match(cross$id, exact$id)], ml = pw("ml"), pv = pw("pv"), pv1 = pw("pv1"),
  `exact pv` = both(of("pv", "rmsd"), of("pv", "q1")), `exact true` = both(of("true", "rmsd"), of("true", "q1")),
  check.names = FALSE)

# Runs, times and problems ----------------------------------------------------------

d <- read("datasets.csv")
d <- merge(cells[c("idx", "id", "design", "model", "type", "N", "cond", "J")], d, by = "id")
d <- d[order(d$idx), ]
h <- read("chunks.csv")
count  <- function(x, what) {
  n <- regmatches(x, regexec(paste0(what, ": ([0-9]+)"), x))
  vapply(n, function(m) if (length(m)) as.integer(m[2L]) else 0L, 0L)
}
d$missing_category <- count(d$not_analysed, "missing category")
d$improper         <- count(d$not_analysed, "improper solution")
d$again_improper   <- count(d$refit_redrawn, "improper solution")
d$again_other      <- count(d$refit_redrawn, "missing category") + count(d$refit_redrawn, "fit error") +
  count(d$refit_redrawn, "not converged")
d$used <- d$analysed * d$R
here <- function(cells) paste(range(cells), collapse = " to ")
runs <- lapply(c("results_actions_crossload", new), function(k) {
  x <- d[d$dir == k, ]
  if (!nrow(x)) return(data.frame(Directory = paste0("`", k, "/`"), Cells = "-", `Datasets, correct / misfit` = "-",
                                  Jobs = "-", `Datasets per job` = "-", `Seconds per dataset` = "-", check.names = FALSE))
  y <- h[h$dir == k, ]
  n <- function(cond) paste(sort(unique(x$datasets[(x$cond == "correct") == cond])), collapse = ", ")
  data.frame(Directory = paste0("`", k, "/`"), Cells = nrow(x),
             `Datasets, correct / misfit` = paste(if (any(x$cond == "correct")) n(TRUE) else "none", "/", n(FALSE)),
             Jobs = nrow(y), `Datasets per job` = paste(sort(unique(y$datasets)), collapse = " or "),
             `Seconds per dataset` = paste(round(range(y$sec_per_dataset)), collapse = " to "), check.names = FALSE)
})
tables$runs <- do.call(rbind, runs)
sec <- h[h$dir %in% new, ]
sec$design <- sub("_(correct|quadratic|ceiling)$", "", sec$cell)
all_designs <- unique(added$design)
span <- function(design) {
  x <- sec$sec_per_dataset[sec$design == design]
  if (length(x)) paste(round(range(x)), collapse = " to ") else "-"
}
tables$seconds <- local({
  k <- unique(added[c("model", "type")])
  k <- k[order(match(k$model, c("one04", "one06", "one12", "one06g2")), match(k$type, c("cont", names(types)))), ]
  n <- function(small) vapply(seq_len(nrow(k)), function(i) {
    x <- added$design[added$model == k$model[i] & added$type == k$type[i] & (added$N < 1000L) == small]
    span(x[1L])
  }, "")
  data.frame(Cells = paste0("`", k$model, "_", k$type, "`"), `N = 300 (two groups: 600)` = n(TRUE), `N = 1000` = n(FALSE),
             check.names = FALSE)
})
nf <- function(id, col) {
  x <- s[s$id == id & s$scores == "pv" & s$stat == "q1", ]
  max(x[[col]])
}
p <- d[d$dir %in% c("results_actions_crossload", new), ]
p$nonfinite     <- vapply(p$id, nf, 0, col = "nonfinite")
p$nonfinite_ref <- vapply(p$id, nf, 0, col = "nonfinite_ref")
p <- p[p$datasets > p$analysed | p$fixed_redrawn > 0 | p$again_improper > 0 | p$again_other > 0 | p$nonfinite > 0 |
         p$nonfinite_ref > 0, ]
share <- function(x, used) {
  part <- 100 * x / (x + used)
  ifelse(x == 0, "0", paste0(x, " (", ifelse(part < 0.05, "<0.1", num(part, 1, FALSE)), "%)"))
}
tables$problems <- data.frame(Cell = paste0("`", p$id, "`"), Datasets = p$datasets,
  `Not analysed: category absent` = p$missing_category, `improper` = p$improper, `Replicates used` = p$used,
  `Drawn again: category absent` = share(p$fixed_redrawn, p$used), ` improper` = share(p$again_improper, p$used),
  `Q1 not finite, %` = num(100 * p$nonfinite, 2, FALSE), `in replicates, %` = num(100 * p$nonfinite_ref, 3, FALSE),
  check.names = FALSE)

# README.md -------------------------------------------------------------------------

file <- file.path(FI_DIR, "README.md")
raw  <- readChar(file, file.size(file), useBytes = TRUE)
Encoding(raw) <- "UTF-8"
crlf <- grepl("\r\n", raw, fixed = TRUE)
text <- strsplit(gsub("\r\n", "\n", raw, fixed = TRUE), "\n", fixed = TRUE)[[1L]]
for (k in names(tables)) {
  from <- which(text == paste0("<!-- limits_tables: ", k, " -->"))
  to   <- which(text == paste0("<!-- end ", k, " -->"))
  if (length(from) != 1L || length(to) != 1L || from > to) {
    message("README.md has no place for the table ", k)
    next
  }
  text <- c(text[seq_len(from)], markdown(tables[[k]]), text[to:length(text)])
}
out <- paste0(paste(text, collapse = if (crlf) "\r\n" else "\n"), if (crlf) "\r\n" else "\n")
if (!identical(enc2utf8(out), enc2utf8(raw))) writeBin(charToRaw(enc2utf8(out)), file)

# Facts for the text ----------------------------------------------------------------

for (k in names(tables)) {
  cat("\n", k, "\n", sep = "")
  cat(markdown(tables[[k]]), sep = "\n")
}
x <- s[s$dir %in% new & s$cond == "correct" & s$scores != "true", ]
x$z <- (x$reject - FI_ALPHA) / x$reject_se
cat("\nLevel over all numbers of bins and both methods, new cells: range, and rates more than two standard errors from 5%\n")
print(stats::aggregate(cbind(reject, above = z > 2, below = z < -2, all = 1) ~ scores + stat + method + model, x,
                       function(k) if (length(unique(k)) > 2L && max(k) < 1) paste(range(k), collapse = " to ") else sum(k)))
ten <- s[s$dir %in% new & s$n_bins == "10" & s$method == "bins" & s$scores == "pv", ]
cat("\nQ1 against RMSD, 5 plausible values, 10 bins, new misfit cells: Q1 higher, equal, lower\n")
w <- merge(ten[ten$stat == "q1" & ten$cond != "correct", c("id", "model", "type", "power")],
           ten[ten$stat == "rmsd" & ten$cond != "correct", c("id", "power")], by = "id")
print(table(w$model, sign(w$power.x - w$power.y)))
cat("\nThe same for the means over the cells of a type, all 8 forms (variants_limits.csv)\n")
w <- variants[variants$scores == "pv", ]
w <- merge(w[w$stat == "q1", ], w[w$stat == "rmsd", ], by = c("items", "type", "method", "n_bins"))
print(table(paste(w$items, w$type), sign(w$power.x - w$power.y)))
cat("\nOmitted cross-loading, largest rate over all forms, pv, pv1 and ml: refit reference; exact test\n")
x <- s[s$id %in% cross$id & s$scores != "true", ]
print(round(tapply(x$power, list(x$id, x$scores), max), 3))
x <- exact[exact$scores != "true", ]
print(round(tapply(x$power_exact, list(x$id, x$scores), max), 3))
cat("\nRange of `others` and of the level, 10 bins\n")
print(stats::aggregate(others ~ stat + model, ten, range))
print(stats::aggregate(reject ~ stat + model, ten, range))
