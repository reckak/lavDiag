# Tables of README.md, from the tracked CSV files only. Replaces the text between the comments
# `readme_tables: NAME` and `end NAME` in README.md and prints the ranges that its text quotes.
#   Rscript dev/simulations/item-fit-missing/readme_tables.R
# Needs base R only.

source(file.path("dev", "simulations", "item-fit-missing", "common.R"))
s <- utils::read.csv(file.path(FM_DIR, "results_actions", "summary.csv"))
q <- utils::read.csv(file.path(FM_DIR, "results_actions", "paired.csv"))
stopifnot(identical(s$id, fm_cells()$id), nrow(q) == 42L)
s$design <- paste(s$model, s$type, paste0("N", s$N), sep = "_")
q$design <- paste(q$model, q$type, paste0("N", q$N), sep = "_")
designs  <- unique(s$design)
misfits  <- c("quadratic", "ceiling")

# .054 instead of 0.054, with a sign for differences
num <- function(x, digits = 3L, sign = FALSE) {
  sub("0.", ".", sprintf(paste0(if (sign) "%+." else "%.", digits, "f"), x), fixed = TRUE)
}
with_se <- function(x, se, ...) ifelse(is.na(x), "", paste0(num(x, ...), " (", num(se), ")"))
md <- function(x) {
  c(paste0("| ", paste(names(x), collapse = " | "), " |"), paste0("|", strrep("---|", ncol(x))),
    apply(x, 1L, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}
code <- function(x) paste0("`", x, "`")
# One row per design (and misfit), one column per kind of missingness
wide <- function(d, cells, conds, kinds) {
  rows <- expand.grid(cond = conds, design = designs, stringsAsFactors = FALSE)
  rows <- rows[paste(rows$design, rows$cond) %in% paste(d$design, d$cond), ]
  out  <- data.frame(Design = code(rows$design))
  if (length(conds) > 1L || conds[1L] != "correct") out[["Item 6"]] <- rows$cond
  for (k in kinds) {
    i <- match(paste(rows$design, rows$cond, k), paste(d$design, d$cond, d$missing))
    stopifnot(!anyNA(i))
    out[[code(k)]] <- cells[i]
  }
  out
}
tables <- list()

# Complete data against the earlier study: Q1, 10 bins, 5 plausible values, refit reference
old <- do.call(rbind, lapply(c("results", "results_actions_one04"), function(d) {
  x <- utils::read.csv(file.path(dirname(FM_REFERENCE), d, "summary.csv"))
  x <- x[x$scores == "pv" & x$stat == "q1" & x$method == "bins" & x$n_bins == "10" & x$by != "score" &
           x$reference %in% "refit", ]
  x[c("id", "n", "reject", "reject_se", "power", "power_se")]
}))
none <- s[s$missing == "none", ]
i    <- match(paste(none$design, none$cond, sep = "_"), old$id)
stopifnot(!anyNA(i), !anyDuplicated(old$id))
correct <- none$cond == "correct"
pick    <- function(d, k) ifelse(correct, d[[paste0("reject", k)]], d[[paste0("power", k)]])
cmp <- data.frame(none[c("design", "cond")], old = pick(old[i, ], ""), old_se = pick(old[i, ], "_se"),
                  new = pick(none, ""), new_se = pick(none, "_se"))
cmp$diff    <- cmp$new - cmp$old
cmp$diff_se <- sqrt(cmp$old_se^2 + cmp$new_se^2)
tables$earlier <- md(data.frame(Design = code(cmp$design), Model = cmp$cond,
                                Rate = ifelse(correct, "level", "power"),
                                "Earlier study" = with_se(cmp$old, cmp$old_se), "This study" = with_se(cmp$new, cmp$new_se),
                                Difference = with_se(cmp$diff, cmp$diff_se, sign = TRUE), check.names = FALSE))

tables$level  <- md(wide(s, with_se(s$reject, s$reject_se), "correct", FM_KINDS))
tables$holm   <- md(wide(s, with_se(s$holm_any, s$holm_any_se), "correct", FM_KINDS))
six <- s$model == "one06"
tables$power  <- md(wide(s[six, ], with_se(s$power, s$power_se)[six], misfits, FM_KINDS))
tables$power_holm <- md(wide(s[six, ], with_se(s$power_holm, s$power_holm_se)[six], misfits, FM_KINDS))
diffs <- with_se(q$diff, q$diff_se, sign = TRUE)
tables$paired_level <- md(wide(q, diffs, "correct", FM_KINDS[-1L]))
six <- q$model == "one06"
tables$paired_power <- md(wide(q[six, ], diffs[six], misfits, FM_KINDS[-1L]))
tables$redrawn <- md(wide(s, sprintf("%.2f", s$redrawn_improper_solution), "correct", FM_KINDS))
tables$seconds <- md(wide(s, sprintf("%.0f", s$sec), "correct", FM_KINDS))

file <- file.path(FM_DIR, "README.md")
text <- readLines(file, encoding = "UTF-8")
for (k in names(tables)) {
  from <- which(text == paste0("<!-- readme_tables: ", k, " -->"))
  to   <- which(text == paste0("<!-- end ", k, " -->"))
  if (length(from) != 1L || length(to) != 1L || to < from) stop("No place for the table '", k, "'.", call. = FALSE)
  text <- c(text[seq_len(from)], "", tables[[k]], "", text[to:length(text)])
}
con <- file(file, "wb")
writeLines(text, con, useBytes = TRUE)
close(con)

range_of <- function(label, x) cat(sprintf("%-62s %s to %s (%d cells)\n", label, num(min(x)), num(max(x)), length(x)))
ok <- s$cond == "correct"
range_of("level, none and MCAR", s$reject[ok & s$missing != "mar"])
range_of("level, none", s$reject[ok & s$missing == "none"])
range_of("level, MCAR", s$reject[ok & startsWith(s$missing, "mcar")])
range_of("level, MAR, continuous", s$reject[ok & s$missing == "mar" & s$type == "cont"])
range_of("level, MAR, ordinal, N = 300", s$reject[ok & s$missing == "mar" & s$type == "ord" & s$N == 300])
range_of("level, MAR, ordinal, N = 1000", s$reject[ok & s$missing == "mar" & s$type == "ord" & s$N == 1000])
range_of("holm_any, all but MAR ordinal N = 1000",
         s$holm_any[ok & !(s$missing == "mar" & s$type == "ord" & s$N == 1000)])
range_of("paired difference of the level, all but MAR ordinal N = 1000",
         q$diff[q$cond == "correct" & !(q$missing == "mar" & q$type == "ord" & q$N == 1000)])
for (N in c(300, 1000)) for (type in c("cont", "ord")) for (k in FM_KINDS) {
  range_of(paste("power,", type, "N =", N, k), s$power[!ok & s$N == N & s$type == type & s$missing == k])
}
for (type in c("cont", "ord")) range_of(paste("others,", type), s$others[!ok & s$type == type])
cat("Q1 NA or infinite:", sum(s$q1_na + s$q1_inf), " simulated Q1 not finite:", sum(s$nonfinite_ref),
    " warnings of item_fit():", sum(s$item_fit_warnings), "\n")
cat("largest |difference| / SE from the earlier study:", max(abs(cmp$diff / cmp$diff_se)), "\n")
cat("redrawn for another reason than an improper solution:",
    sum(s$redrawn_missing_category + s$redrawn_fit_error + s$redrawn_not_converged), "\n")
cat("seconds per dataset:", range(s$sec), " hours with one process:", sum(s$sec * s$analysed) / 3600, "\n")
