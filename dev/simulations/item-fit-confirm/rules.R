# The numbers of the rules 1 to 5 of README.md ("Rules, fixed before the run") and the decision that follows from them.
#
#   Rscript dev/simulations/item-fit-confirm/rules.R
#
# Reads rates.csv from results_partA to results_partD (SIM_ROOT: directory that holds them, default the one of the
# study), writes rules.csv there and prints a report. Missing parts do not stop it; the report says what is missing.
# The functions are sourced by check_study.R, which tries them on results with known answers. Needs base R only.
#
# rules.csv, one row per number: `rule`, the test (`stat`, `ref`, `adjusted`), `group` (all, or the cells it is from),
# `quantity`, `value`, `cell` (that of a largest value) and `verdict`.
#
# Where the README leaves something open, it is read as follows:
#   - Rule 1: a mean outside .04 to .06 puts a test out as well.
#   - Rule 2: the fast p-value is `norm`. It "fails only for 200 cases or only with 4 items" if it would pass rule 1
#     without the cells with N = 200, or without the models with 4 items per factor (one04 and three12), and if its
#     power is high enough.
#   - Rule 3: the other candidate only counts if it has not been put out itself.
#   - Rule 4: "every cell" with skewness 1 are those without misfit and those with a ceiling. The numbers of the cells
#     without misfit are reported as well. The adjustment exists for the fast p-value only.

source(file.path("dev", "simulations", "item-fit-confirm", "common.R"))

FC_CANDIDATES <- c("chi_post", "max20")
FC_ASK  <- "the maintainer decides"
FC_TINY <- 1e-9                                   # the rates of the tables are rounded, and so are the limits

fc_pick <- function(x, stat, ref, adjusted = "0") x[x$stat == stat & x$ref == ref & x$adjusted == adjusted, ]
fc_cell_name <- function(x) paste(x$model, x$type, paste0("N", x$N), ifelse(x$cond == "correct", "", x$cond))

# Rule 1 for one test. x: its rows of part A
fc_level <- function(x) {
  top <- which.max(x$good)
  m   <- mean(x$good)
  verdict <- if (!nrow(x)) NA_character_ else {
    if (x$good[top] > 0.10 + FC_TINY || abs(m - 0.05) > 0.01 + FC_TINY) "out" else
      if (x$good[top] > 0.075 + FC_TINY) "tolerated" else "keeps"
  }
  list(cells = nrow(x), mean = m, max = x$good[top], cell = trimws(fc_cell_name(x[top, ])),
       above_075 = sum(x$good > 0.075 + FC_TINY), above_10 = sum(x$good > 0.10 + FC_TINY), verdict = verdict)
}
fc_passes <- function(level) !is.na(level$verdict) && level$verdict != "out"

#' Rule 2 for one candidate
#' @return "norm", "refit" or FC_ASK, with the reason as attribute `why`.
fc_reference <- function(stat, A, B) {
  norm  <- fc_pick(A, stat, "norm")
  level <- fc_level(norm)
  loss  <- mean(fc_pick(B, stat, "refit")$bad) - mean(fc_pick(B, stat, "norm")$bad)
  say   <- function(x, ...) structure(x, why = paste0(...))
  if (loss > 0.02 + FC_TINY) {
    res <- say("refit", sprintf("norm finds %.3f less than the second fit", loss))
  } else if (fc_passes(level)) {
    return(say("norm", sprintf("norm %s, and its power is %.3f lower", level$verdict, loss)))
  } else {
    only <- c("200 cases"[fc_passes(fc_level(norm[norm$N != 200, ]))],
              "4 items"[fc_passes(fc_level(norm[!norm$model %in% c("one04", "three12"), ]))])
    if (length(only)) return(say(FC_ASK, "norm fails only with ", paste(only, collapse = " and only with ")))
    res <- say("refit", "norm fails rule 1")
  }
  # Not covered by the rules: the second fit is the reference but is out itself, while norm would pass rule 1
  if (!fc_passes(fc_level(fc_pick(A, stat, "refit"))) && fc_passes(level)) {
    return(say(FC_ASK, attr(res, "why"), ", but the second fit fails rule 1"))
  }
  res
}

#' Rule 3 (and 5) with given references of the candidates
#' @param refs Named vector, candidate = reference. @param accepted Names of candidates that pass rule 1 because the
#'   maintainer accepts them.
#' @return list(stat, ref, why); stat may be FC_ASK or "pv5", the present test.
fc_statistic <- function(refs, A, B, accepted = character()) {
  level <- lapply(FC_CANDIDATES, function(s) fc_level(fc_pick(A, s, refs[[s]])))
  names(level) <- FC_CANDIDATES
  pass  <- vapply(FC_CANDIDATES, function(s) fc_passes(level[[s]]) || s %in% accepted, NA)
  if (!any(pass)) return(list(stat = "pv5", ref = "refit", why = "no candidate passes rule 1 (rule 5)"))
  now  <- fc_pick(B, "pv5", "refit")
  less <- lapply(FC_CANDIDATES, function(s) {
    x <- fc_pick(B, s, refs[[s]])
    kinds <- unique(now$kind)
    kinds[vapply(kinds, function(k) mean(x$bad[x$kind == k]) < mean(now$bad[now$kind == k]) - FC_TINY, NA)]
  })
  names(less) <- FC_CANDIDATES
  inside <- FC_CANDIDATES[pass & !lengths(less)]
  if (!length(inside)) {
    return(list(stat = "pv5", ref = "refit", why = "every candidate that passes rule 1 finds less of one kind"))
  }
  power <- vapply(inside, function(s) mean(fc_pick(B, s, refs[[s]])$bad), 0)
  if (length(inside) == 1L) {
    return(list(stat = inside, ref = refs[[inside]], why = "the only candidate left"))
  }
  gap <- abs(diff(power))
  win <- if (gap < 0.02 - FC_TINY) "max20" else inside[which.max(power)]
  why <- sprintf("mean power %s%s", paste(inside, sprintf("%.3f", power), collapse = ", "),
                 if (gap < 0.02 - FC_TINY) ", less than .02 apart" else "")
  high <- vapply(level[inside], function(v) v$max > 0.075 + FC_TINY, NA)
  if (high[[win]] && !high[[setdiff(inside, win)]]) {
    why <- paste0(why, "; ", win, " would win, but only it is above .075 in a cell")
    return(list(stat = FC_ASK, ref = NA, why = why))
  }
  list(stat = win, ref = refs[[win]], why = why)
}

# Rule 4: numbers of one way of adjusting ("1" or "if") for one candidate
fc_adjustment <- function(stat, way, A, C, D) {
  x     <- fc_pick(D, stat, "norm", way)
  skew  <- x[x$factor == "skew1", ]
  top   <- which.max(skew$good)
  clean <- skew$good[skew$cond == "skew1"]
  level <- fc_level(fc_pick(A, stat, "norm", way))
  power <- mean(fc_pick(C, stat, "norm", way)$bad)
  cost  <- mean(fc_pick(C, stat, "norm")$bad) - power
  two   <- x[x$cond == "twobad", ]
  list(skew_mean = mean(skew$good), skew_max = skew$good[top], skew_cell = trimws(fc_cell_name(skew[top, ])),
       clean_mean = mean(clean), clean_max = max(clean), mix_mean = mean(x$good[x$factor == "mixture"]),
       level = level, power = power, cost = cost, two_bad = mean(two$bad), two_good = mean(two$good),
       passes = skew$good[top] <= 0.10 + FC_TINY && mean(skew$good) <= 0.075 + FC_TINY && fc_passes(level) &&
         cost <= 0.05 + FC_TINY)
}
# The decision of rule 4 for one candidate
fc_adjust <- function(ways) {
  ok <- Filter(function(w) ways[[w]]$passes, names(ways))
  if (!length(ok)) return("no adjustment, item_fit() only warns when the test of the skewness rejects")
  win <- ok[which.max(vapply(ok, function(w) ways[[w]]$power, 0))]
  if (win == "1") "always adjusted" else "adjusted if the test of the skewness rejects"
}

#' All rules
#'
#' @param rates Named list with the tables of the parts that exist, elements A, B, C and D.
#' @return List: `table`, the rows of rules.csv; `report`, lines of text; `decision`, the decision in words.
fc_rules <- function(rates) {
  rates  <- lapply(rates, function(x) transform(x, adjusted = as.character(adjusted)))
  has    <- function(...) all(c(...) %in% names(rates))
  rows   <- list()
  report <- character()
  say <- function(...) report <<- c(report, paste0(...))
  add <- function(rule, test, group, quantity, value, cell = "", verdict = "") {
    rows[[length(rows) + 1L]] <<- data.frame(rule = rule, stat = test[1L], ref = test[2L], adjusted = test[3L],
                                             group = group, quantity = quantity, value = value, cell = cell,
                                             verdict = verdict)
  }
  show <- function(x) say(utils::capture.output(print(x, row.names = FALSE)))
  f3   <- function(x) sprintf("%.3f", x)
  lack <- setdiff(names(FC_DATASETS), names(rates))
  if (length(lack)) say("Missing parts: ", paste(lack, collapse = ", "), ". Rules that need them are left out.")
  for (p in names(rates)) {
    cells <- fc_cells()
    k     <- sum(vapply(which(cells$part == p), function(i) nrow(fc_conds(cells[i, ])), 0L))
    n     <- nrow(unique(rates[[p]][c("model", "type", "N", "cond")]))
    if (n < k) say("Part ", p, " has only ", n, " of ", k, " cells.")
  }

  say("")
  say("Rule 1. Level (part A): largest cell at most .075 keeps, at most .10 tolerated; mean .04 to .06")
  if (has("A")) {
    tests <- unique(rates$A[c("stat", "ref", "adjusted")])
    show(do.call(rbind, lapply(seq_len(nrow(tests)), function(i) {
      test <- unlist(tests[i, ])
      v    <- fc_level(fc_pick(rates$A, test[[1L]], test[[2L]], test[[3L]]))
      add(1L, test, "part A", "mean", v$mean, "", v$verdict)
      add(1L, test, "part A", "largest", v$max, v$cell, v$verdict)
      add(1L, test, "part A", "cells_above_.075", v$above_075)
      add(1L, test, "part A", "cells_above_.10", v$above_10)
      data.frame(tests[i, ], cells = v$cells, mean = f3(v$mean), largest = f3(v$max), where = v$cell,
                 above_.075 = v$above_075, above_.10 = v$above_10, verdict = v$verdict)
    })))
  } else say("  missing: part A")

  say("")
  say("Rule 2. Reference: the fast p-value (norm) if it passes rule 1 and finds at most .02 less (part B)")
  refs <- NULL
  if (has("B")) {
    B <- rates$B
    show(do.call(rbind, lapply(FC_CANDIDATES, function(s) {
      do.call(rbind, lapply(list("all", "model", "type"), function(by) {
        g <- if (by == "all") rep("all", nrow(B)) else B[[by]]
        do.call(rbind, lapply(unique(g), function(v) {
          p <- vapply(c("norm", "refit"), function(r) mean(fc_pick(B[g == v, ], s, r)$bad), 0)
          for (r in names(p)) add(2L, c(s, r, "0"), v, "mean_power", p[[r]])
          data.frame(stat = s, cells = v, norm = f3(p[["norm"]]), refit = f3(p[["refit"]]),
                     lower_by = f3(p[["refit"]] - p[["norm"]]))
        }))
      }))
    })))
  }
  if (has("A", "B")) {
    refs <- lapply(stats::setNames(nm = FC_CANDIDATES), fc_reference, A = rates$A, B = rates$B)
    for (s in FC_CANDIDATES) {
      say("  ", s, ": ", refs[[s]], " (", attr(refs[[s]], "why"), ")")
      add(2L, c(s, "", "0"), "parts A and B", "reference", NA, "", as.character(refs[[s]]))
    }
  } else say("  missing: part ", paste(setdiff(c("A", "B"), names(rates)), collapse = " and "))

  say("")
  say("Rule 3. Statistic: higher mean power in part B; less than .02 apart: max20")
  # Where rule 2 leaves the reference to the maintainer, rule 3 is applied to both
  choices <- NULL
  if (!is.null(refs)) {
    options <- expand.grid(lapply(refs, function(r) if (r == FC_ASK) c("norm", "refit") else as.character(r)),
                           stringsAsFactors = FALSE)
    used <- rbind(data.frame(stat = "pv5", ref = "refit"),
                  do.call(rbind, lapply(FC_CANDIDATES, function(s) data.frame(stat = s, ref = unique(options[[s]])))))
    show(do.call(rbind, lapply(seq_len(nrow(used)), function(i) {
      x <- fc_pick(rates$B, used$stat[i], used$ref[i])
      p <- c(all = mean(x$bad), tapply(x$bad, factor(x$kind, names(FQ_KINDS)), mean))
      for (k in names(p)) add(3L, c(used$stat[i], used$ref[i], "0"), k, "mean_power", p[[k]])
      data.frame(used[i, ], as.list(stats::setNames(f3(p), names(p))))
    })))
    choices <- lapply(seq_len(nrow(options)), function(i) {
      accepted <- Filter(function(s) refs[[s]] == FC_ASK && options[[s]][i] == "norm", FC_CANDIDATES)
      res <- fc_statistic(unlist(options[i, ]), rates$A, rates$B, accepted)
      res$given <- if (nrow(options) == 1L) "" else {
        paste0("with ", paste(names(options), unlist(options[i, ]), collapse = ", "), ": ")
      }
      say("  ", res$given, res$stat, if (!is.na(res$ref)) paste0(" (", res$ref, ")"), " - ", res$why)
      add(3L, c(res$stat, res$ref, "0"), res$given, "choice", NA, "", res$stat)
      res
    })
  } else say("  needs rule 2")

  say("")
  say("Rule 4. Skewed factor: skewness 1 at most .10 in every cell and .075 on average (part D), rule 1 with a ",
      "normal factor (part A), and at most .05 less power (part C)")
  adjust <- NULL
  if (has("A", "C", "D")) {
    adjust <- list()
    show(do.call(rbind, lapply(FC_CANDIDATES, function(s) {
      ways <- lapply(c("1" = "1", "if" = "if"), function(w) fc_adjustment(s, w, rates$A, rates$C, rates$D))
      adjust[[s]] <<- fc_adjust(ways)
      none <- fc_adjustment(s, "0", rates$A, rates$C, rates$D)
      do.call(rbind, lapply(c("0", "1", "if"), function(w) {
        v    <- if (w == "0") none else ways[[w]]
        test <- c(s, "norm", w)
        verdict <- if (w == "0") "" else if (v$passes) "passes" else "fails"
        for (q in c("skew_mean", "clean_mean", "clean_max", "mix_mean", "power", "cost", "two_bad", "two_good")) {
          add(4L, test, if (q %in% c("power", "cost")) "part C" else "part D", q, v[[q]], "", verdict)
        }
        add(4L, test, "part D", "skew_max", v$skew_max, v$skew_cell, verdict)
        add(4L, test, "part A", "level", v$level$mean, "", v$level$verdict)
        data.frame(stat = s, adjusted = w, skew1_mean = f3(v$skew_mean), largest = f3(v$skew_max), where = v$skew_cell,
                   without_misfit = paste(f3(v$clean_mean), f3(v$clean_max)), mixture = f3(v$mix_mean),
                   normal = v$level$verdict, power = f3(v$power), cost = f3(v$cost),
                   two_bad = paste(f3(v$two_bad), f3(v$two_good)), verdict = verdict)
      }))
    })))
    say("  skew1_mean, largest: items that follow the model, cells with skewness 1, with and without an item with a ",
        "ceiling;")
    say("  without_misfit: mean and largest of the cells without it; two_bad: the two items with misfit, the others")
    for (s in FC_CANDIDATES) {
      say("  ", s, ": ", adjust[[s]])
      add(4L, c(s, "norm", ""), "", "choice", NA, "", adjust[[s]])
    }
  } else say("  missing: part ", paste(setdiff(c("A", "C", "D"), names(rates)), collapse = " and "))

  # Decision, for every choice that the maintainer has left
  say("")
  say("Decision")
  words <- if (is.null(choices)) "cannot be made: rules 2 and 3 need parts A and B" else {
    unique(vapply(choices, function(x) {
      paste0(x$given, if (x$stat == FC_ASK) paste0(FC_ASK, " (", x$why, ")") else if (x$stat == "pv5") {
        "the present test stays"
      } else {
        paste0(x$stat, " with ", if (x$ref == "norm") "the fast p-value" else "the second fit", "; ",
               if (x$ref != "norm") paste("rule 4 needs the fast p-value:", FC_ASK) else
                 if (is.null(adjust)) "rule 4 is open" else adjust[[x$stat]])
      })
    }, ""))
  }
  if (!is.null(refs) && any(vapply(refs, `==`, NA, FC_ASK))) {
    words <- c(paste0(FC_ASK, " about the reference of ",
                      paste(FC_CANDIDATES[vapply(refs, `==`, NA, FC_ASK)], collapse = " and ")), words)
  }
  for (w in words) say("  ", w)
  for (w in words) add(5L, c("", "", ""), "", "decision", NA, "", w)
  list(table = do.call(rbind, rows), report = report, decision = words)
}

# Not when the file is sourced
if (sys.nframe() == 0L) {
  options(width = 200)
  root  <- Sys.getenv("SIM_ROOT", FQ_DIR)
  files <- file.path(root, paste0("results_part", names(FC_DATASETS)), "rates.csv")
  names(files) <- names(FC_DATASETS)
  files <- files[file.exists(files)]
  if (!length(files)) stop("No results_partA to results_partD with rates.csv in ", root, ".", call. = FALSE)
  res <- fc_rules(lapply(files, utils::read.csv))
  cat(res$report, sep = "\n")
  tab <- res$table
  tab$value <- round(tab$value, 4L)
  tab[c("group", "verdict")] <- lapply(tab[c("group", "verdict")], gsub, pattern = ",", replacement = ";")
  con <- file(file.path(root, "rules.csv"), "wb")
  utils::write.csv(tab, con, row.names = FALSE, quote = FALSE, na = "")
  close(con)
}
