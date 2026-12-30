# Summary tables (README.md) from the chunks of run_chunk.R, of part 1 or of parts 2 to 4, never both in one directory.
#
#   SIM_OUT=results Rscript dev/simulations/person-fit/summarise.R
#
# Reads all .rds files in <SIM_OUT>/chunks and its subdirectories. "Blocks" are the blocks of part 1 and the datasets of
# parts 2 to 4. Stops if a block of a cell is missing or occurs twice, or if the chunks differ in the versions of lavaan
# or mgcv, the code or `few`. Cells without any chunk are left out. With fewer blocks than planned, SIM_DATASETS has to
# be that of chunk_plan.R. Needs base R only.
#
# Writes to <SIM_OUT>, for all parts:
#   chunks.csv     one row per chunk: blocks, seconds per block, versions, operating system
#
# Part 1:
#   level.csv      persons who follow the model, one row per cell and test: share with p <= .05 (`rate`) and its standard
#                  error, by group of factor values (trait_1 to trait_6), of their squared distance (distance_1 to _4,
#                  several factors) and of the estimated score (score_1 to _6); share with p <= .01 and with an unusually
#                  small distance (`low`); largest deviation from .05; `kept`, the definition in README.md, "Rules for the
#                  decisions"; `near_limit`: the decision could be another one if the rates changed by two standard errors
#   power.csv      persons who do not, one row per cell, test and kind: share with p <= .05 (`power`), share at the
#                  cut-off at which .05 of the others are flagged (`power_same`), `low`, power by group of factor values
#   corrected.csv  corrections over the persons of a sample (rule 4)
#   rules.csv      what part 1 contributes to rules 1, 3 and 4; also printed
#
# The persons of the six groups of factor values are weighted by the shares of the groups in the population, divided by
# their number in the group. Rates are ratios of sums over the blocks; their standard errors come from the variation
# between the blocks, exact cells have none.
#
# Parts 2 to 4. A test is a reference, a statistic, a distance (`answered` or `all` items) and a version (`none`: the
# first fit, `p01` and `bh`: after fitting again). Rates are shares of all persons of the analysed datasets, of a version
# only of those in which it finished; their standard errors come from the variation between the datasets:
#   cells.csv      one row per cell: datasets planned, analysed and lost by reason, grids, persons without any item of a
#                  factor, calls of mgcv and those with a warning, errors of the loadings, seconds per dataset by step
#   level.csv      persons who follow the model, one row per cell and test: as in part 1, also by the number of missing
#                  answers (missing_1 to _3: 0, 1-2, 3 or more) and the strength of the style (style_1 to _5); `kept` also
#                  in the groups by missing answers
#   power.csv      persons who deviate, one row per cell and test; power_same: at the cut-off at which .05 of the others are
#                  flagged, found from the p-values of all datasets in steps of .001, standard error by the jackknife
#   corrected.csv  corrections over persons: share found, share of wrongly flagged among the flagged and among those who
#                  follow the model, share of datasets with a wrongly flagged person
#   refit.csv      fitting again: rates and errors of the loadings before and after, on the datasets in which all
#                  references and versions finished; refits, shares of datasets without a refit, with ten, and with
#                  ten without having settled
#   paired.csv     every other reference minus `scaled`, for the same persons
#   rules.csv      rules 2 and 4 to 8; also printed

source(file.path("dev", "simulations", "person-fit", "common.R"))
source(file.path(PF_DIR, "summary_functions.R"))
out_dir <- pf_out_dir()
options(width = 170)

# Chunks ------------------------------------------------------------------------------

files <- list.files(file.path(out_dir, "chunks"), pattern = "\\.rds$", recursive = TRUE)
if (!length(files)) stop("No chunks in ", file.path(out_dir, "chunks"), ".", call. = FALSE)
read_chunk <- function(f) readRDS(file.path(out_dir, "chunks", f))
# The datasets of parts 2 to 4 would take several GB together, so they are read again cell by cell
chunks <- lapply(stats::setNames(nm = files), function(f) {
  x <- read_chunk(f)
  if (x$cell$part > 1L) x$blocks <- lapply(x$blocks, `[`, c("block", "sec"))
  x
})
first  <- vapply(chunks, function(x) x$cell$part == 1L, NA)
if (any(first) && !all(first)) stop("Chunks of part 1 and of parts 2 to 4 are in one directory.", call. = FALSE)
cells  <- pf_cells()
cells  <- cells[(cells$part == 1L) == first[1L], ]
id     <- vapply(chunks, function(x) x$cell$id, "")
for (f in files) {
  x <- chunks[[f]]
  # Chunks from before parts 2 to 4 were added lack the columns that only these use
  if (!isTRUE(all.equal(x$cell, cells[match(x$cell$id, cells$id), names(x$cell)], check.attributes = FALSE))) {
    stop(f, " does not belong to a cell of pf_cells().", call. = FALSE)
  }
  if (!identical(vapply(x$blocks, `[[`, 0L, "block"), x$from:x$to)) {
    stop(f, " does not hold exactly the blocks ", x$from, "-", x$to, ".", call. = FALSE)
  }
}
same <- function(what, get) {
  value <- vapply(chunks, function(x) as.character(get(x)), "")
  if (length(unique(value)) > 1L) {
    stop("The chunks differ in ", what, ":\n", paste0("  ", files, ": ", value, collapse = "\n"), call. = FALSE)
  }
}
same("the version of lavaan", function(x) x$versions$lavaan)
same("the version of mgcv", function(x) x$versions$mgcv)
same("the code (MD5 sum)", function(x) x$versions$code)
same("SIM_FEW", function(x) x$few)

cells  <- cells[cells$id %in% id, ]
wanted <- pmin(cells$blocks, pf_env_int("SIM_DATASETS", 300L))
in_order <- function(x) x[order(vapply(x, `[[`, 0L, "block"))]
blocks <- lapply(stats::setNames(seq_along(cells$id), cells$id), function(i) {
  x      <- unlist(lapply(unname(chunks[id == cells$id[i]]), `[[`, "blocks"), recursive = FALSE)
  number <- vapply(x, `[[`, 0L, "block")
  if (anyDuplicated(number)) {
    stop(cells$id[i], ": blocks ", toString(sort(unique(number[duplicated(number)]))), " occur more than once.", call. = FALSE)
  }
  absent <- setdiff(seq_len(wanted[i]), number)
  if (length(absent)) stop(cells$id[i], ": blocks ", toString(absent), " are missing.", call. = FALSE)
  in_order(x)
})
write_table <- function(x, name) utils::write.csv(x, file.path(out_dir, name), row.names = FALSE)
write_table(do.call(rbind, lapply(chunks, function(x) {
  data.frame(cell = x$cell$id, from = x$from, to = x$to, few = x$few,
             sec_per_block = round(mean(vapply(x$blocks, function(b) sum(b$sec), 0)), 1), lavaan = x$versions$lavaan,
             lavaan_ref = x$platform$lavaan_ref, mgcv = x$versions$mgcv, code = x$versions$code,
             R_version = x$platform$R, os = x$platform$os)
})), "chunks.csv")

# Parts 2 to 4 ------------------------------------------------------------------------

if (!first[1L]) {
  tables <- lapply(seq_along(cells$id), function(i) {
    cell <- cells[i, ]
    all  <- in_order(unlist(lapply(files[id == cell$id], function(f) read_chunk(f)$blocks), recursive = FALSE))
    ok   <- all[vapply(all, `[[`, "", "status") == "ok"]
    out  <- list(cells = cell_table(cell, all, wanted[i]))
    if (!length(ok)) return(out)
    s <- stack_datasets(ok)
    c(out, list(level = level_table(cell, s), power = power_table(cell, s), corrected = corrected_table(cell, s),
                refit = refit_table(cell, s, ok), paired = paired_table(cell, s)))
  })
  names_of <- c("cells", "level", "power", "corrected", "refit", "paired")
  tables   <- lapply(stats::setNames(nm = names_of), function(name) {
    x <- do.call(rbind, lapply(tables, `[[`, name))
    if (!is.null(x)) rownames(x) <- NULL
    x
  })
  for (name in names_of) if (!is.null(tables[[name]])) write_table(tables[[name]], paste0(name, ".csv"))
  cat(nrow(cells), "of the 205 cells of parts 2 to 4;", sum(tables$cells$analysed), "of", sum(tables$cells$planned),
      "datasets analysed\n")
  part1 <- file.path(PF_DIR, "results_part1", "rules.csv")
  write_table(rules_2to4(tables, utils::read.csv(part1)), "rules.csv")
  quit(save = "no")
}

# Part 1: rates -----------------------------------------------------------------------

# Sums of one column of the tables `what` of all blocks as an array: ... x block; empty groups are 0
cube <- function(x, what, column, by) {
  tab <- do.call(rbind, lapply(x, function(b) cbind(b[[what]], block = b$block)))
  tab$test <- paste(tab$reference, tab$statistic)
  tab$slot <- if (what == "level") factor(paste(tab$by, tab$sub), c("all 1", paste("distance", 1:4), paste("score", 1:6)))
  tab$group <- factor(tab$group, seq_along(PF_SHARES))
  tab$test  <- factor(tab$test, unique(tab$test))
  if (what == "power") tab$kind <- factor(tab$kind, intersect(PF_KINDS, tab$kind))
  tapply(tab[[column]], tab[c(by, "block")], sum, default = 0)
}
test_columns <- function(cell, test) {
  part <- strsplit(test, " ")[[1L]]
  data.frame(cell = cell$id, model = cell$model, type = cell$type, reference = part[1L], statistic = part[2L])
}

level <- do.call(rbind, lapply(cells$id, function(i) {
  cell <- cells[cells$id == i, ]
  x <- lapply(c(n = "n", p05 = "p05", p01 = "p01", low = "low"), function(column) {
    cube(blocks[[i]], "level", column, c("test", "slot", "group"))
  })
  several <- PF_MODELS[[cell$model]][1L] > 1
  do.call(rbind, lapply(dimnames(x$n)$test, function(test) {
    at <- function(column, slot) matrix(x[[column]][test, slot, , ], length(PF_SHARES))    # groups x blocks
    weight  <- PF_SHARES / at("n", "all 1")
    overall <- function(column, slot) ratio(colSums(weight * at(column, slot)), colSums(weight * at("n", slot)))
    trait   <- vapply(seq_along(PF_SHARES), function(g) ratio(at("p05", "all 1")[g, ], at("n", "all 1")[g, ]), numeric(2L))
    distance <- vapply(paste("distance", 1:4), function(slot) {
      if (several) overall("p05", slot) else c(NA_real_, NA_real_)
    }, numeric(2L))
    score   <- vapply(paste("score", 1:6), function(slot) overall("p05", slot), numeric(2L))
    rate    <- overall("p05", "all 1")
    # The rates that decide: overall, the four groups between -2 and 2, the three below the 95% quantile of the distance
    decides <- cbind(rate, trait[, 2:5], if (several) distance[, 1:3])
    judged  <- judge_level(decides)
    data.frame(test_columns(cell, test), blocks = ncol(weight), rate = rate[1L], se = rate[2L],
               t(stats::setNames(c(trait[1L, ], distance[1L, ], score[1L, ]),
                                 c(number("trait", 6L), number("distance", 4L), number("score", 6L)))),
               rate_01 = overall("p01", "all 1")[1L], low = overall("low", "all 1")[1L],
               max_deviation = max(abs(c(trait[1L, ], distance[1L, ]) - 0.05), na.rm = TRUE), kept = judged$kept,
               near_limit = !cell$exact && judged$near)
  }))
}))
write_table(level, "level.csv")

power <- do.call(rbind, lapply(cells$id, function(i) {
  x <- lapply(c(n = "n", p05 = "p05", low = "low", same = "same"), function(column) {
    cube(blocks[[i]], "power", column, c("test", "kind", "group"))
  })
  grid <- expand.grid(kind = dimnames(x$n)$kind, test = dimnames(x$n)$test, stringsAsFactors = FALSE)
  do.call(rbind, Map(function(kind, test) {
    at <- function(column) matrix(x[[column]][test, kind, , ], length(PF_SHARES))          # groups x blocks
    n  <- at("n")
    if (sum(n) == 0) return(NULL)                        # `post` and `ctad` are computed for some kinds only
    all <- lapply(c(p05 = "p05", same = "same", low = "low"), function(column) ratio(colSums(at(column)), colSums(n)))
    data.frame(test_columns(cells[cells$id == i, ], test), kind = kind, blocks = ncol(n), power = all$p05[1L], se = all$p05[2L],
               power_same = all$same[1L], se_same = all$same[2L], low = all$low[1L],
               t(stats::setNames(rowSums(at("p05")) / rowSums(n), number("trait", 6L))))
  }, grid$kind, grid$test))
}))
power[number("trait", 6L)] <- lapply(power[number("trait", 6L)], function(x) ifelse(is.nan(x), NA, x))
rownames(power) <- NULL
write_table(power, "power.csv")

# Part 1: rules -----------------------------------------------------------------------

rules <- NULL
note  <- function(rule, reference, measure, value) {
  rules <<- rbind(rules, data.frame(rule = rule, reference = reference, measure = measure, value = as.numeric(value)))
}
ordinal <- cells$id[cells$type != "cont"]                # with the mixed ones
all_ordinal <- with(pf_cells(), id[part == 1L & type != "cont"])
cat(length(ordinal), "of the", length(all_ordinal), "ordinal and mixed cells\n")

if (length(ordinal)) {
  cat("\nRule 1. Cells in which the level is kept, mean of the largest deviations from .05\n")
  use <- level[level$cell %in% ordinal & level$statistic == "overall" &
                 level$reference %in% c("chisq", "pop", "scaled", "post", "ctad"), ]
  tab <- do.call(rbind, lapply(split(use, factor(use$reference, unique(use$reference))), function(x) {
    data.frame(reference = x$reference[1L], cells = nrow(x), kept = sum(x$kept), near_limit = sum(x$near_limit),
               mean_deviation = mean(x$max_deviation))
  }))
  print(tab, row.names = FALSE, digits = 3)
  for (i in seq_len(nrow(tab))) for (m in c("cells", "kept", "near_limit", "mean_deviation")) note(1, tab$reference[i], m, tab[[m]][i])
  ranked <- tab[tab$reference %in% c("scaled", "post", "ctad"), ]
  ranked <- ranked[order(-ranked$kept, ranked$mean_deviation), ]
  goes   <- c(TRUE, ranked$kept[2L] >= length(all_ordinal) / 2, FALSE)
  for (i in 1:3) note(1, ranked$reference[i], "goes_on", goes[i])
  cat("Goes on:", paste(ranked$reference[goes], collapse = ", "), "(besides chisq and pop)",
      if (length(ordinal) < length(all_ordinal)) "- preliminary, not all cells are there", "\n")
}

# all_bh minus overall, in the same blocks
wide <- cells$id[cells$model %in% c("three12", "three24") & cells$type != "cont"]
if (length(wide)) {
  cat("\nRule 3, part 1. Share found by the overall test and the parts together (Benjamini-Hochberg) minus that found by the\n",
      "overall test, mean of ", length(wide), " cells (planned: 9) and its standard error\n", sep = "")
  gain <- do.call(rbind, lapply(wide, function(i) {
    x <- lapply(c(n = "n", p05 = "p05"), function(column) {
      apply(cube(blocks[[i]], "power", column, c("test", "kind", "group")), c(1L, 2L, 4L), sum)
    })
    grid <- expand.grid(kind = c("one_factor", "random", "half"), reference = c("chisq", "pop", "scaled", "post", "ctad"),
                        stringsAsFactors = FALSE)
    both <- t(mapply(function(kind, reference) {
      overall <- paste(reference, "overall")
      ratio(x$p05[paste(reference, "all_bh"), kind, ] - x$p05[overall, kind, ], x$n[overall, kind, ])
    }, grid$kind, grid$reference))
    data.frame(grid, difference = both[, 1L], se = both[, 2L])
  }))
  tab <- stats::aggregate(cbind(difference, variance = se^2) ~ kind + reference, gain, sum, na.action = stats::na.pass)
  tab$difference <- tab$difference / length(wide)
  tab$se <- sqrt(tab$variance) / length(wide)
  tab <- tab[order(match(tab$reference, unique(gain$reference)), match(tab$kind, unique(gain$kind))),
             c("reference", "kind", "difference", "se")]
  print(tab, row.names = FALSE, digits = 3)
  for (i in seq_len(nrow(tab))) {
    note(3, tab$reference[i], paste0("gain_", tab$kind[i]), tab$difference[i])
    note(3, tab$reference[i], paste0("gain_", tab$kind[i], "_se"), tab$se[i])
  }
}

# Rule 4: samples of 1000 persons, 100 of them with random answers
SAMPLES <- 1000L
PERSONS <- 1000L
RANDOM  <- 100L

# p-values of all persons of a cell who follow the model (persons x groups of factor values) and of those who answer at
# random, against the reference persons of all blocks together. Only the values above the 90% quantile of their
# block are stored; all others get 1, which is right as long as their p-values are above .05.
pooled <- function(x, reference) {
  part  <- function(name) lapply(x, function(b) b$rule4[[reference]][[name]])
  n     <- colSums(do.call(rbind, lapply(x, function(b) b$rule4$n)))
  sim   <- sort(unlist(part("reference")))
  p_of  <- function(value) (1 + length(sim) - findInterval(value - 1e-9, sim, left.open = TRUE)) / (1 + n[["reference"]])
  if (p_of(max(unlist(part("limit")))) <= 0.05) stop("Values with p <= .05 have not been stored.", call. = FALSE)
  value <- unlist(part("level"))
  group <- factor(unlist(part("group")), seq_along(PF_SHARES))
  list(follow = vapply(split(p_of(value), group), function(p) c(p, rep(1, n[["group"]] - length(p))), numeric(n[["group"]])),
       random = c(p_of(unlist(part("random"))), rep(1, n[["random"]] - length(unlist(part("random"))))))
}
# Samples as a matrix PERSONS x SAMPLES, the persons with random answers first
draw_samples <- function(cell, x, reference) {
  n_random <- RANDOM * SAMPLES
  n_follow <- (PERSONS - RANDOM) * SAMPLES
  if (cell$exact) {
    tab    <- x[[1L]]$rule4[[reference]]
    random <- tab$p[sample.int(nrow(tab), n_random, TRUE, tab$random)]
    follow <- tab$p[sample.int(nrow(tab), n_follow, TRUE, tab$follow)]
  } else {
    p      <- pooled(x, reference)
    random <- p$random[sample.int(length(p$random), n_random, TRUE)]
    group  <- sample.int(length(PF_SHARES), n_follow, TRUE, PF_SHARES)
    follow <- p$follow[cbind(sample.int(nrow(p$follow), n_follow, TRUE), group)]
  }
  rbind(matrix(random, RANDOM), matrix(follow, PERSONS - RANDOM))
}
corrected <- do.call(rbind, lapply(ordinal, function(i) {
  cell <- cells[cells$id == i, ]
  do.call(rbind, lapply(c("pop", "scaled"), function(reference) {
    set.seed(20261230L + cell$idx)
    p <- draw_samples(cell, blocks[[i]], reference)
    do.call(rbind, lapply(c("none", "holm", "BH"), function(correction) {
      # p.adjust() with the p-values up to .05 only: a larger one cannot become significant, nor does it change the others
      found <- vapply(seq_len(SAMPLES), function(s) {
        small <- which(p[, s] <= 0.05)
        small <- small[stats::p.adjust(p[small, s], correction, n = PERSONS) <= 0.05]
        c(sum(small <= RANDOM), sum(small > RANDOM))
      }, numeric(2L))
      data.frame(cell = i, model = cell$model, type = cell$type, reference = reference, correction = tolower(correction),
                 found = sum(found[1L, ]) / (RANDOM * SAMPLES), wrong_share = if (sum(found)) sum(found[2L, ]) / sum(found) else NA,
                 any_wrong = mean(found[2L, ] > 0))
    }))
  }))
}))
if (!is.null(corrected)) {
  write_table(corrected, "corrected.csv")
  cat("\nRule 4, part 1. Samples of 1000 persons, 100 with random answers, means over the cells: share of them found, and\n",
      "this mean divided by that without a correction (found_ratio); share of wrongly flagged among the flagged (mean and\n",
      "highest cell); share of samples with a wrongly flagged person\n", sep = "")
  tab <- do.call(rbind, lapply(split(corrected, corrected[c("correction", "reference")])[c(3, 2, 1, 6, 5, 4)], function(x) {
    none <- corrected[corrected$reference == x$reference[1L] & corrected$correction == "none", ]
    data.frame(reference = x$reference[1L], correction = x$correction[1L], found = mean(x$found),
               found_ratio = mean(x$found) / mean(none$found),
               wrong_share = mean(x$wrong_share, na.rm = TRUE), wrong_share_max = max(x$wrong_share, na.rm = TRUE),
               any_wrong = mean(x$any_wrong))
  }))
  print(tab, row.names = FALSE, digits = 3)
  for (i in seq_len(nrow(tab))) for (m in names(tab)[-(1:2)]) {
    note(4, tab$reference[i], paste0(tab$correction[i], "_", m), tab[[m]][i])
  }
}
if (!is.null(rules)) write_table(rules, "rules.csv")

cat("\nLevel, overall tests, ordinal and mixed cells: rate, kept, close to a limit (?)\n")
show <- level[level$statistic == "overall" & level$cell %in% ordinal, ]
if (nrow(show)) {
  text <- paste0(sprintf("%.3f", show$rate), ifelse(show$kept, " kept", " -   "), ifelse(show$near_limit, "?", " "))
  print(noquote(tapply(text, list(factor(show$cell, unique(show$cell)), factor(show$reference, unique(show$reference))), identity)))
}
