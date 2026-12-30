# Functions of summarise.R: ratios and the definition of a kept level for all parts, the tables and rules of parts 2 to
# 4 (README.md, "Measures" and "Rules for the decisions"). Sourced after common.R; needs base R only.

# All parts ---------------------------------------------------------------------------

# Ratio of the sums of x and n over independent blocks or datasets and its standard error: linearized, the ratio changes
# by the sum of x - rate n divided by the sum of n
ratio <- function(x, n) {
  if (anyNA(x) || sum(n) == 0) return(c(NA_real_, NA_real_))
  rate <- sum(x) / sum(n)
  k    <- length(x)
  c(rate, if (k > 1L) sqrt(k / (k - 1) * sum((x - rate * n)^2)) / sum(n) else NA)
}

# Is the level kept? decides: rates (first row) and their standard errors, the overall rate first, then those of the
# groups that count; groups without persons (NA) do not. Value: `kept` and `near`, whether the decision could be another
# one if the rates changed by two standard errors
judge_level <- function(decides) {
  lower  <- c(0.04, rep(0.025, ncol(decides) - 1L))
  upper  <- c(0.06, rep(0.075, ncol(decides) - 1L))
  there  <- !is.na(decides[1L, ])
  inside <- (decides[1L, ] >= lower - 1e-9 & decides[1L, ] <= upper + 1e-9)[there]
  close  <- (pmin(abs(decides[1L, ] - lower), abs(decides[1L, ] - upper)) <= 2 * decides[2L, ])[there]
  # If the level is kept, one rate close to its limit makes this uncertain; if not, all rates outside have to be close
  list(kept = all(inside), near = if (all(inside)) any(close) else all(close[!inside]))
}
number <- function(name, n) paste0(name, "_", seq_len(n))

# Parts 2 to 4: tables of one cell ----------------------------------------------------

REFERENCES <- c("chisq", "pop", "scaled", "post", "ctad")
SLOTS      <- c(trait = 6L, distance = 4L, score = 6L, missing = 3L, style = 5L)
STEPS      <- c("data", "fit", "distance", "simulated", "scaled", "post", "ctad", "refit", "tables")

# The arrays `n`, `count`, `bins` and `corrected` of the analysed datasets x (pf_dataset()) with one more dimension, the
# dataset; NA where a dataset lacks a test, because the model could not be fitted again
stack_datasets <- function(x) {
  bind <- function(name, margin) {
    names  <- dimnames(x[[1L]][[name]])
    size   <- dim(x[[1L]][[name]])
    if (margin > 0L) {
      names[[margin]] <- unique(unlist(lapply(x, function(b) dimnames(b[[name]])[[margin]])))
      size[margin]    <- length(names[[margin]])
    }
    values <- vapply(x, function(b) {
      if (margin == 0L || identical(dimnames(b[[name]])[[margin]], names[[margin]])) return(as.vector(b[[name]]))
      at <- lapply(size, seq_len)
      at[[margin]] <- match(dimnames(b[[name]])[[margin]], names[[margin]])
      as.vector(do.call(`[<-`, c(list(array(NA_integer_, size)), at, list(value = b[[name]]))))
    }, integer(prod(size)))
    array(values, c(size, length(x)), c(unname(names), list(NULL)))
  }
  list(n = bind("n", 0L), count = bind("count", 3L), bins = bind("bins", 3L), corrected = bind("corrected", 1L))
}

# The first columns of all tables, and the parts of the name of a test
cell_columns <- function(cell) {
  data.frame(cell = cell$id, cell[c("part", "block", "model", "type", "N")], row.names = NULL)
}
test_columns_2to4 <- function(cell, test) {
  part <- strsplit(test, " ")[[1L]]
  data.frame(cell_columns(cell), reference = part[1L], statistic = part[2L], distance = part[3L], version = part[4L])
}
# Rates (first row) and standard errors of a test in the groups `slots` of the persons with this status; NA for a group
# that does not exist or is empty
group_rates <- function(s, status, test, slots, flag = "p05") {
  used <- !is.na(s$count["all 1", status, test, "p05", ])
  vapply(slots, function(slot) {
    if (!slot %in% dimnames(s$n)[[1L]]) return(c(NA_real_, NA_real_))
    ratio(s$count[slot, status, test, flag, used], s$n[slot, status, used])
  }, numeric(2L))
}
all_slots <- function(which = names(SLOTS)) unlist(lapply(which, function(w) paste(w, seq_len(SLOTS[[w]]))))

# Persons who follow the model
level_table <- function(cell, s) {
  several <- PF_MODELS[[cell$model]][1L] > 1
  do.call(rbind, lapply(dimnames(s$count)[[3L]], function(test) {
    used  <- !is.na(s$count["all 1", "follows", test, "p05", ])
    rate  <- group_rates(s, "follows", test, "all 1")
    group <- group_rates(s, "follows", test, all_slots())
    colnames(group) <- sub(" ", "_", all_slots())
    missing <- if (cell$part == 3L) number("missing", 3L)
    judged  <- judge_level(cbind(rate, group[, c(number("trait", 5L)[-1L],
                                                 if (several) number("distance", 3L),
                                                 missing)]))
    every   <- c(number("trait", 6L), number("distance", 4L), missing)
    data.frame(test_columns_2to4(cell, test), datasets = sum(used), persons = sum(s$n["all 1", "follows", used]),
               rate = rate[1L], se = rate[2L], t(group[1L, ]),
               rate_01 = group_rates(s, "follows", test, "all 1", "p01")[1L],
               low = group_rates(s, "follows", test, "all 1", "low")[1L],
               max_deviation = max(abs(group[1L, every] - 0.05), na.rm = TRUE),
               kept = judged$kept, near_limit = judged$near)
  }))
}

# Share of the deviating persons who are found with the cut-off at which exactly .05 of the others are flagged. follow,
# away: numbers of p-values in steps of .001 (rows) by dataset (columns); the cut-off is found from the sum over the
# datasets, and persons in its step count partly. Value: `value` and `left`, the values without one dataset each
found_same_level <- function(follow, away) {
  at_cut <- function(f, d) {                             # one column per sum of datasets
    target <- 0.05 * colSums(f)
    sum_f  <- apply(f, 2L, cumsum)
    sum_d  <- apply(d, 2L, cumsum)
    cut    <- cbind(colSums(sum_f < rep(target * (1 - 1e-12), each = nrow(f))) + 1L, seq_len(ncol(f)))
    share  <- (target - sum_f[cut] + f[cut]) / f[cut]
    (sum_d[cut] - (1 - share) * d[cut]) / colSums(d)
  }
  list(value = at_cut(as.matrix(rowSums(follow)), as.matrix(rowSums(away))),
       left = if (ncol(follow) > 1L) at_cut(rowSums(follow) - follow, rowSums(away) - away))
}
jackknife_se <- function(left) {
  k <- length(left)
  if (k > 1L) sqrt((k - 1) / k * sum((left - mean(left))^2)) else NA_real_
}
same_level_of <- function(s, test) {
  used <- !is.na(s$bins[1L, 1L, test, ])
  found_same_level(matrix(s$bins[, 1L, test, used], 1000L), matrix(s$bins[, 2L, test, used], 1000L))
}

# Persons who deviate from the model
power_table <- function(cell, s) {
  if (cell$share == 0) return(NULL)
  do.call(rbind, lapply(dimnames(s$count)[[3L]], function(test) {
    used  <- !is.na(s$count["all 1", "deviates", test, "p05", ])
    rate  <- group_rates(s, "deviates", test, "all 1")
    same  <- if (test %in% dimnames(s$bins)[[3L]]) same_level_of(s, test) else list(value = NA_real_, left = NA_real_)
    trait <- group_rates(s, "deviates", test, all_slots("trait"))[1L, ]
    names(trait) <- number("trait", 6L)
    data.frame(test_columns_2to4(cell, test), kind = cell$kind, share = cell$share, missing = cell$missing,
               datasets = sum(used), persons = sum(s$n["all 1", "deviates", used]),
               power = rate[1L], se = rate[2L],
               power_01 = group_rates(s, "deviates", test, "all 1", "p01")[1L],
               power_same = same$value, se_same = jackknife_se(same$left),
               low = group_rates(s, "deviates", test, "all 1", "low")[1L], t(trait))
  }))
}

# Corrections over persons
corrected_table <- function(cell, s) {
  grid <- expand.grid(correction = dimnames(s$corrected)[[2L]], test = dimnames(s$corrected)[[1L]],
                      stringsAsFactors = FALSE)
  do.call(rbind, Map(function(correction, test) {
    x     <- s$corrected[test, correction, , , drop = FALSE]
    used  <- !is.na(x[1L, 1L, 1L, ])
    found <- x[1L, 1L, "found", used]
    wrong <- x[1L, 1L, "wrong", used]
    share <- ratio(found, s$n["all 1", "deviates", used])
    data.frame(test_columns_2to4(cell, test), kind = cell$kind, share = cell$share, missing = cell$missing,
               correction = tolower(correction), datasets = sum(used), found = share[1L], se = share[2L],
               wrong_share = ratio(wrong, found + wrong)[1L], any_wrong = mean(wrong > 0),
               flagged_wrong = ratio(wrong, s$n["all 1", "follows", used])[1L])
  }, grid$correction, grid$test))
}

# Fitting again, on the datasets in which all references and versions finished. x: the analysed datasets. `post` and
# `ctad` have the rounds, estimates and failures of `pop`.
refit_table <- function(cell, s, x) {
  if (!cell$refit) return(NULL)
  rounds <- lapply(x, `[[`, "refit")
  used   <- vapply(rounds, function(r) all(is.na(r$reason)), NA)
  grid   <- expand.grid(version = c("p01", "bh"),
                        reference = if (cell$type == "cont") "chisq" else REFERENCES[-1L],
                        stringsAsFactors = FALSE)
  do.call(rbind, Map(function(version, reference) {
    own  <- if (reference %in% c("post", "ctad")) "pop" else reference
    row  <- do.call(rbind, lapply(rounds, function(r) r[r$version == version & r$reference == own, ]))
    ok   <- row[used, ]
    test <- paste(reference, "overall answered", c("none", version))
    out  <- data.frame(cell_columns(cell), kind = cell$kind, share = cell$share,
                       reference = reference, version = version,
                       datasets = sum(used), failed = sum(!is.na(row$reason)))
    if (!any(used)) return(cbind(out, stats::setNames(rep(list(NA_real_), length(REFIT_VALUES)), REFIT_VALUES)))
    change <- function(status) {
      count <- function(test) s$count["all 1", status, test, "p05", used]
      n     <- s$n["all 1", status, used]
      c(ratio(count(test[1L]), n)[1L], ratio(count(test[2L]), n)[1L], ratio(count(test[2L]) - count(test[1L]), n))
    }
    before <- vapply(x[used], `[[`, numeric(2L), "bias")
    values <- c(mean(ok$refits), mean(ok$refits == 0), mean(ok$refits == 10),
                mean(ok$refits == 10 & ok$changed > 0.01 + 1e-12), mean(ok$removed) / cell$N,
                change("follows"), change("deviates"),
                mean(before["mean", ]), mean(ok$bias), mean(before["rms", ]), mean(ok$rms))
    cbind(out, as.list(stats::setNames(values, REFIT_VALUES)))
  }, grid$version, grid$reference))
}
REFIT_VALUES <- c("refits", "none_removed", "ten_refits", "not_settled", "removed", "wrong_before", "wrong_after",
                  "wrong_change", "wrong_change_se", "found_before", "found_after", "found_change", "found_change_se",
                  "bias_before", "bias_after", "rms_before", "rms_after")

# Every other reference minus `scaled`, for the same persons
paired_table <- function(cell, s) {
  tests <- grep(" overall [a-z]+ none$", dimnames(s$count)[[3L]], value = TRUE)
  tests <- tests[!startsWith(tests, "scaled ")]
  if (cell$type == "cont") return(NULL)
  do.call(rbind, lapply(tests, function(test) {
    base <- sub("^[a-z]+", "scaled", test)
    difference <- function(status) {
      count <- function(test) s$count["all 1", status, test, "p05", ]
      ratio(count(test) - count(base), s$n["all 1", status, ])
    }
    wrong <- difference("follows")
    found <- difference("deviates")
    same  <- if (cell$share > 0) {
      a <- same_level_of(s, test)
      b <- same_level_of(s, base)
      c(a$value - b$value, jackknife_se(a$left - b$left))
    } else c(NA_real_, NA_real_)
    name <- strsplit(test, " ")[[1L]]
    data.frame(cell_columns(cell), kind = cell$kind, share = cell$share, missing = cell$missing,
               reference = name[1L], minus = "scaled", distance = name[3L],
               wrong = wrong[1L], wrong_se = wrong[2L],
               found = found[1L], found_se = found[2L],
               found_same = same[1L], found_same_se = same[2L])
  }))
}

# The cell itself. x: all datasets, also those that were not analysed
cell_table <- function(cell, x, planned = cell$blocks) {
  reasons <- c("missing category", "fit error", "not converged", "improper solution", "analysis error")
  why  <- vapply(x, `[[`, "", "reason")
  ok   <- x[vapply(x, `[[`, "", "status") == "ok"]
  if (!all(why[!is.na(why)] %in% reasons)) stop(cell$id, ": a reason that is not known.", call. = FALSE)
  lost <- stats::setNames(tabulate(factor(why, reasons), 5L), gsub(" ", "_", reasons))
  usual <- if (PF_MODELS[[cell$model]][1L] == 1) 41 else 21                 # nodes of pf_nodes()
  grid  <- function(test) sum(vapply(ok, function(b) test(b$grid), NA))
  mgcv  <- do.call(rbind, lapply(ok, `[[`, "mgcv"))
  mgcv  <- if (is.null(mgcv)) data.frame(purpose = "", calls = 0, warned = 0) else mgcv
  calls <- unlist(lapply(c(overall = "^overall", parts = "^parts", refit = "^refit"), function(p) {
    colSums(mgcv[grepl(p, mgcv$purpose), c("calls", "warned")])
  }))
  names(calls) <- paste0("mgcv_", gsub(".", "_", names(calls), fixed = TRUE))
  bias <- vapply(ok, `[[`, numeric(2L), "bias")
  sec  <- vapply(ok, function(b) b$sec[STEPS], numeric(length(STEPS)))
  mean_of <- function(v) if (length(v)) mean(v) else NA_real_
  design <- c("part", "block", "model", "type", "N", "share", "kind", "missing", "violation", "refit")
  empty  <- vapply(ok, function(b) as.numeric(b$empty), 0)
  steps  <- stats::setNames(vapply(seq_along(STEPS), function(i) mean_of(sec[i, ]), 0), paste0("sec_", STEPS))
  data.frame(cell = cell$id, cell[design], planned = planned, analysed = length(ok), as.list(lost),
             full_grid = grid(function(g) !g$common),
             more_nodes = grid(function(g) g$nodes > usual),
             node_limit = grid(function(g) g$nodes < g$needed),
             empty = if (length(ok)) sum(empty) / (length(ok) * cell$N) else NA,
             as.list(calls),
             bias = mean_of(bias[1L, ]),
             bias_se = if (length(ok) > 1L) stats::sd(bias[1L, ]) / sqrt(length(ok)) else NA,
             rms = mean_of(bias[2L, ]),
             as.list(steps),
             sec_total = mean_of(colSums(sec, na.rm = TRUE)), row.names = NULL)
}

# Parts 2 to 4: rules -----------------------------------------------------------------

# Rule 2. All arguments are named by reference: number of cells in which the level is kept, mean power at the same
# level, mean of the largest deviations, seconds per dataset. Value: the references left after every step, and `chosen`
# (NA: no proposal).
rule_2 <- function(kept, power, deviation, seconds, needed = 23) {
  out <- list(candidates = names(kept)[kept >= max(kept) - 2])
  if (max(kept) < needed) return(c(out, list(chosen = NA_character_)))
  left <- function(from, keep) from[!is.na(keep) & keep]
  p <- power[out$candidates]
  out$powerful <- left(out$candidates, p >= max(p, na.rm = TRUE) - 0.02 - 1e-9)
  d <- deviation[out$powerful]
  out$close <- left(out$powerful, d <= min(d) + 1e-9)
  out$chosen <- out$close[which.min(seconds[out$close])]
  if (!length(out$chosen)) out$chosen <- NA_character_   # no power yet, because the cells are missing
  out
}

# Rule 4: the first correction that passes for continuous and for ordinal items. holm: mean share found divided by that
# without a correction; bh: mean share of the wrongly flagged among the flagged; both c(continuous, ordinal). NA if a
# number is missing that decides.
rule_4 <- function(holm, bh) {
  passes <- c(holm = all(holm >= 0.5 - 1e-9), bh = all(bh <= 0.06 + 1e-9), none = TRUE)
  first  <- which(!passes %in% FALSE)[1L]                # the first one that passes or could pass
  if (is.na(passes[[first]])) NA_character_ else names(passes)[first]
}

# Rule 5: gain in the cells with 20 or 30% careless persons, share of wrongly flagged persons in all cells
rule_5 <- function(gain, wrong) mean(gain) >= 0.05 - 1e-9 && max(wrong) <= 0.075 + 1e-9

# Rule 6 for ordinal items. kept: number of the eight cells in which the level is kept, references x distances
# ("all": the distance of lavaan, "answered"); deviation: mean of the largest deviations, which decides between `post`
# and `ctad` if they are equal; reference: that of rule 2.
rule_6 <- function(kept, deviation, reference, needed = 6) {
  if (is.na(reference)) return(c(distance = NA_character_, reference = NA_character_))
  distance <- if (kept[reference, "answered"] >= kept[reference, "all"] + 2) "answered" else "all"
  if (kept[reference, distance] < needed) {
    slow <- c("post", "ctad")
    reference <- slow[order(-kept[slow, distance], deviation[slow, distance])[1L]]
  }
  c(distance = distance, reference = reference)
}

# The rules, printed and as a table. t: list of the tables cells, level, power, corrected and refit; part1: rules.csv of
# part 1 or NULL.
rules_2to4 <- function(t, part1) {
  planned <- pf_cells_2to4()
  rules   <- NULL
  note <- function(rule, reference, measure, value) {
    rules <<- rbind(rules, data.frame(rule = rule, reference = reference, measure = measure, value = as.numeric(value)))
  }
  note_all <- function(rule, tab, by = "reference") {
    for (i in seq_len(nrow(tab))) for (m in setdiff(names(tab), by)) note(rule, tab[[by]][i], m, tab[[m]][i])
  }
  show <- function(tab) print(tab, row.names = FALSE, digits = 3)
  # Title of a rule, with a warning if cells or datasets are missing
  title <- function(text, ids) {
    here <- t$cells[t$cells$cell %in% ids, ]
    full <- nrow(here) == length(ids) && all(here$planned == planned$blocks[match(here$cell, planned$id)])
    preliminary <- paste0("\n   PRELIMINARY: ", nrow(here), " of ", length(ids), " cells",
                          if (nrow(here)) ", partly with fewer datasets than planned")
    cat("\n", text, if (!full) preliminary, "\n", sep = "")
  }
  mean_by <- function(x, value, by = "reference", levels = REFERENCES) {
    vapply(levels, function(r) if (any(x[[by]] == r)) mean(value[x[[by]] == r]) else NA_real_, 0)
  }
  main <- function(x, ids) x[x$cell %in% ids & x$statistic == "overall" & x$version == "none", ]

  # Rule 2
  level_ids <- planned$id[planned$block == "2a" & planned$type != "cont"]
  power_ids <- planned$id[planned$block %in% c("2b", "2c", "2d") & planned$type != "cont"]
  title(sprintf("Rule 2. Reference for ordinal and mixed items: %d cells for the level, %d for the power",
                length(level_ids), length(power_ids)),
        c(level_ids, power_ids))
  a   <- main(t$level, level_ids)
  b   <- main(t$power, power_ids)
  sec <- t$cells[t$cells$cell %in% level_ids, ]
  # `pop` needs the simulated persons, `scaled` them and the two models
  seconds <- c(chisq = 0, pop = mean(sec$sec_simulated), scaled = mean(sec$sec_simulated + sec$sec_scaled),
               post = mean(sec$sec_post), ctad = mean(sec$sec_ctad))
  tab <- data.frame(reference = REFERENCES,
                    cells = as.vector(table(factor(a$reference, REFERENCES))),
                    kept = vapply(REFERENCES, function(r) sum(a$kept[a$reference == r]), 0),
                    near_limit = vapply(REFERENCES, function(r) sum(a$near_limit[a$reference == r], na.rm = TRUE), 0),
                    power_same = mean_by(b, b$power_same),
                    power = mean_by(b, b$power),
                    mean_deviation = mean_by(a, a$max_deviation),
                    seconds = seconds)
  show(tab)
  by_reference <- function(column) stats::setNames(tab[[column]], REFERENCES)
  two    <- rule_2(by_reference("kept"), by_reference("power_same"), by_reference("mean_deviation"),
                   by_reference("seconds"))
  chosen <- two$chosen
  cat("   Within two cells of the best one: ", toString(two$candidates), "\n", sep = "")
  if (!is.null(two$powerful)) {
    cat("   Within .02 of the most power among them: ", toString(two$powerful), "\n",
        "   Smallest mean deviation: ", toString(two$close), "\n", sep = "")
  }
  cat("   Reference:", if (is.na(chosen)) "NO PROPOSAL" else chosen,
      if (max(tab$kept) < 23) "(level kept in fewer than 23 cells)", "\n")
  note_all(2, tab)
  for (r in REFERENCES) note(2, r, "candidate", r %in% two$candidates)
  for (r in REFERENCES) note(2, r, "chosen", if (is.na(chosen)) NA else r == chosen)

  # Rule 4
  ids <- planned$id[planned$block %in% c("2b", "2c", "2d") & planned$type == "cont"]
  title(paste("Rule 4. Correction over persons, continuous items:", length(ids), "cells, ordinal items: part 1"), ids)
  x    <- main(t$corrected, ids)
  mean_c <- function(column, correction) {
    if (nrow(x)) mean(x[[column]][x$correction == correction], na.rm = TRUE) else NA
  }
  from <- function(reference, measure) {
    value <- part1$value[part1$rule == 4 & part1$reference == reference & part1$measure == measure]
    if (length(value) == 1L) value else NA_real_
  }
  tab <- data.frame(reference = REFERENCES,
                    holm_found_ratio = c(mean_c("found", "holm") / mean_c("found", "none"),
                                         vapply(REFERENCES[-1L], from, 0, "holm_found_ratio")),
                    bh_wrong_share = c(mean_c("wrong_share", "bh"),
                                       vapply(REFERENCES[-1L], from, 0, "bh_wrong_share")))
  tab$default <- vapply(seq_along(REFERENCES), function(i) {
    if (i == 1L) NA_character_ else rule_4(tab$holm_found_ratio[c(1L, i)], tab$bh_wrong_share[c(1L, i)])
  }, "")
  cat("   chisq: continuous items; the others: ordinal ones. Default if this is the reference of rule 2:\n")
  show(tab)
  without <- setdiff(REFERENCES[is.na(tab$holm_found_ratio)], "chisq")
  if (length(without)) cat("   Part 1 has no corrections for", toString(without), "\n")
  default <- if (is.na(chosen) || chosen == "chisq") NA else tab$default[tab$reference == chosen]
  cat("   Default:", if (is.na(default)) "UNDECIDED" else default, "\n")
  note_all(4, tab[1:3])
  for (d in c("holm", "bh", "none")) note(4, "chosen", paste0("default_", d), default == d)

  # Rule 5
  ids <- planned$id[planned$refit]
  title(paste("Rule 5. Fitting again:", length(ids), "cells"), ids)
  if (!is.null(t$refit)) {
    x    <- t$refit
    cont <- x$type == "cont"
    many <- x$share >= 0.2 - 1e-9
    careless <- x$kind %in% c("random", "half")
    styles   <- x$kind %in% c("extreme", "agree_rev")
    both <- expand.grid(version = c("p01", "bh"), reference = REFERENCES[-1L], stringsAsFactors = FALSE)
    tab  <- do.call(rbind, Map(function(v, r) {
      use  <- x$version == v & (cont | x$reference == r) & !is.na(x$wrong_after)
      size <- function(i, column) if (any(use & i)) mean(abs(x[[column]][use & i])) else NA_real_
      gain <- x$found_change[use & many]
      data.frame(reference = r, version = v, cells = sum(use), gain_cells = length(gain),
                 gain = if (length(gain)) mean(gain) else NA_real_,
                 highest_wrong = if (any(use)) max(x$wrong_after[use]) else NA_real_,
                 passes = length(gain) > 0L && rule_5(gain, x$wrong_after[use]),
                 not_settled = size(TRUE, "not_settled"),
                 careless_bias_before = size(careless, "bias_before"),
                 careless_bias_after = size(careless, "bias_after"),
                 style_bias_before = size(styles, "bias_before"),
                 style_bias_after = size(styles, "bias_after"))
    }, both$version, both$reference))
    cat("   Ordinal items: the reference, continuous ones: chisq. Gain in the 16 cells with 20 or 30% careless ",
        "persons;\n   mean absolute bias of the loadings:\n", sep = "")
    show(tab)
    for (i in seq_len(nrow(tab))) for (m in names(tab)[-(1:2)]) {
      note(5, tab$reference[i], paste0(tab$version[i], "_", m), tab[[m]][i])
    }
    offered <- if (!is.na(chosen)) tab$version[tab$reference == chosen & tab$passes]
    cat("   Offered:", if (is.na(chosen)) "UNDECIDED" else if (length(offered)) toString(offered) else "no", "\n")
  }

  # Rule 6
  ids <- planned$id[planned$part == 3L & planned$share == 0 & planned$missing != "mar"]
  title("Rule 6. Missing answers: eight cells per type of items", ids)
  a <- main(t$level, ids)
  a$group <- paste(ifelse(a$type == "cont", "continuous", "ordinal"), a$reference, a$distance)
  if (nrow(a)) {
    tab <- do.call(rbind, lapply(split(a, factor(a$group, unique(a$group))), function(x) {
      data.frame(items = sub(" .*", "", x$group[1L]), reference = x$reference[1L], distance = x$distance[1L],
                 cells = nrow(x), kept = sum(x$kept), near_limit = sum(x$near_limit, na.rm = TRUE),
                 mean_deviation = mean(x$max_deviation))
    }))
    show(tab)
    for (i in seq_len(nrow(tab))) for (m in names(tab)[-(1:3)]) {
      note(6, tab$reference[i], paste(tab$items[i], tab$distance[i], m, sep = "_"), tab[[m]][i])
    }
    o <- tab[tab$items == "ordinal", ]
    if (nrow(o)) {
      wide <- function(column) {
        tapply(o[[column]], list(factor(o$reference, REFERENCES), factor(o$distance, c("all", "answered"))), sum)
      }
      choice <- t(vapply(REFERENCES, function(r) rule_6(wide("kept"), wide("mean_deviation"), r), c("", "")))
      cat("   Ordinal items, choice if this is the reference of rule 2:\n")
      print(noquote(choice))
      six <- if (is.na(chosen)) c(NA, NA) else choice[chosen, ]
      cat("   Ordinal items:",
          if (is.na(chosen)) "UNDECIDED" else paste0("distance `", six[1L], "`, reference `", six[2L], "`"), "\n")
      for (d in c("all", "answered")) note(6, "chosen", paste0("ordinal_distance_", d), six[1L] == d)
      for (r in REFERENCES) note(6, r, "ordinal_chosen", six[2L] == r)
    }
    k <- tab$kept[tab$items == "continuous"]
    if (length(k)) {
      cat("   Continuous items:",
          if (k >= 6) "chisq" else "NO PROPOSAL (chisq keeps the level in fewer than six cells)", "\n")
    }
  }

  # Rules 7 and 8
  styles <- c("all_extreme", "all_agree_rev")
  ids <- planned$id[planned$part == 4L & !planned$violation %in% styles]
  title(paste("Rule 7. Wrong assumptions: share flagged; ! above .075 (help page), !! above .10 for ordinal items",
              "analysed as continuous"), ids)
  a <- main(t$level, ids)
  a$violation <- planned$violation[match(a$cell, planned$id)]
  if (nrow(a)) {
    mark <- ifelse(grepl("_as_cont$", a$violation) & a$rate > 0.10, "!!", ifelse(a$rate > 0.075, "!", ""))
    show_wide(a, paste0(sprintf("%.3f", a$rate), mark))
    for (i in seq_len(nrow(a))) note(7, a$reference[i], a$cell[i], a$rate[i])
    decides <- a$reference == ifelse(a$type == "cont", "chisq", chosen)
    listed  <- function(x) if (length(x)) toString(x) else "none"
    cat("   Warning on the help page: ", listed(a$cell[decides %in% TRUE & a$rate > 0.075]),
        "\n   Message or new question: ", listed(a$cell[decides %in% TRUE & mark == "!!"]),
        if (is.na(chosen)) "\n   Ordinal items: UNDECIDED", "\n", sep = "")
  }
  ids <- planned$id[planned$part == 4L & planned$violation %in% styles]
  title("Rule 8. Response styles in all people: share flagged, overall and by the strength of the style in SDs", ids)
  a <- main(t$level, ids)
  if (nrow(a)) {
    tab <- data.frame(a[c("cell", "reference")], overall = a$rate,
                      `below -1.5` = a$style_1, `-1.5 to -.5` = a$style_2, `-.5 to .5` = a$style_3,
                      `.5 to 1.5` = a$style_4, `above 1.5` = a$style_5, check.names = FALSE)
    show(tab)
    for (i in seq_len(nrow(a))) for (m in c("rate", number("style", 5L))) {
      note(8, a$reference[i], paste0(a$cell[i], "_", m), a[[m]][i])
    }
  }
  rules
}
# Cells x references
show_wide <- function(x, text) {
  cell      <- factor(x$cell, unique(x$cell))
  reference <- factor(x$reference, intersect(REFERENCES, x$reference))
  print(noquote(tapply(text, list(cell, reference), identity)), na.print = "")
}
