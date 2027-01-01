# Summary tables (README.md) from the chunks of run_chunk.R.
#
#   SIM_OUT=results Rscript dev/simulations/item-fit-statistics/summarise.R
#
# Reads all .rds files in <SIM_OUT>/chunks and its subdirectories. Stops if a dataset of a cell is missing or occurs
# twice, or if the chunks differ in the version of lavaan or in the code. Cells without any chunk are left out, and so
# are the tables of a part without chunks. With fewer datasets than planned, SIM_DATASETS has to be that of
# chunk_plan.R. Needs base R only.
#
# Writes to <SIM_OUT>:
#   p1_rates.csv   part 1, one row per design, condition and statistic:
#                  `n0`, `n`   datasets analysed with the correct model and with this condition
#                  `bad`, `good`  shares of the items with misfit and of the items that follow the model whose statistic
#                     is above the critical value, the 95% quantile of the statistic of the same item over the datasets
#                     with the correct model
#                  `first`  share of datasets in which the only item with misfit has the smallest p-value; k items with
#                     the same smallest value count 1 / k. p-value: (1 + number of datasets with the correct model with
#                     a value at least as large) / (n0 + 1)
#                  `*_se`   Monte Carlo standard errors from the variation between the datasets
#                  `sx2_chisq` is S-X2 with p <= .05 from the chi-square distribution, `sx2` with the critical value of
#                  this p-value. An item without degrees of freedom has the p-value 1. The condition `correct` has a
#                  row for `sx2_chisq` only, because the other rates are .05 by definition there.
#   p1_unplanned.csv  the same columns for statistics that were not planned before the run, `max20` and `max20_a`
#                  (fs_max()). They are in no other table and not in the numbers of the rules. `correct` is .05 by
#                  definition here as well. Part 2 cannot have them: its simulated datasets are not stored
#   p2_rates.csv   part 2, the same with p <= .05 from the reference of every dataset; `n0`: datasets of the reference,
#                  `redrawn`: mean number of them that were drawn again. `correct`: `good` is the level
#   p2_seeds.csv   part 2, Q1 with six sets of five draws, one row per cell and kind of items (`bad`, `good`):
#                  `disagree`  share of the pairs of sets of which only one has p <= .05
#                  `sd`     mean SD of the six p-values
#                  `range`  median over items and datasets of the difference between the largest and the smallest one
#   timing.csv     seconds per dataset (one process) by cell, their sum in hours, versions
#   failures.csv   datasets that were not analysed, by cell, condition and reason

source(file.path("dev", "simulations", "item-fit-statistics", "common.R"))
options(width = 180)
out_dir <- fs_out_dir()
limit   <- fs_env_int("SIM_DATASETS", 1000L)
files   <- list.files(file.path(out_dir, "chunks"), pattern = "\\.rds$", full.names = TRUE, recursive = TRUE)
if (!length(files)) stop("No chunks in ", out_dir, ".", call. = FALSE)
chunks   <- lapply(files, readRDS)
versions <- unique(lapply(chunks, `[[`, "versions"))
if (length(versions) > 1L) stop("The chunks were computed with different versions or code.", call. = FALSE)
if (!identical(versions[[1L]]$code, fs_code())) {
  message("The chunks were computed with another version of the code than the present one.")
}

# Datasets of a cell: list(cell, conds, all), `all` ordered by condition and number
cells <- fs_cells()
read_cell <- function(i) {
  mine <- Filter(function(x) x$cell$id == cells$id[i], chunks)
  if (!length(mine)) return(NULL)
  if (!all(vapply(mine, function(x) isTRUE(all.equal(x$cell, cells[i, ], check.attributes = FALSE)), NA))) {
    stop(cells$id[i], ": the cell was defined in another way when it was computed.", call. = FALSE)
  }
  n    <- fs_conds(cells[i, ], limit)
  all  <- do.call(c, lapply(mine, `[[`, "datasets"))
  key  <- vapply(all, function(d) paste(d$cond, d$dataset), "")
  want <- paste(rep(names(n), n), sequence(n))
  if (anyDuplicated(key) || !setequal(key, want)) {
    stop(cells$id[i], ": datasets are missing or occur twice (SIM_DATASETS = ", limit, ").", call. = FALSE)
  }
  list(cell = cells[i, ], conds = names(n), all = all[match(want, key)], platform = mine[[1L]]$platform)
}
results <- Filter(Negate(is.null), lapply(seq_len(nrow(cells)), read_cell))
part    <- function(k) Filter(function(x) x$cell$part == k, results)
is_ok   <- function(d) d$status == "ok"

mean_se <- function(x) c(mean(x), if (length(x) > 1L) stats::sd(x) / sqrt(length(x)) else NA_real_)

# One row of a table of rates. flag, p: datasets x items
rates <- function(cell, cond, stat, n0, flag, p) {
  bad  <- fs_bad_items(cond, cell$J)
  good <- setdiff(seq_len(cell$J), bad)
  none <- c(NA_real_, NA_real_)
  n    <- nrow(flag)
  b <- if (n && length(bad)) mean_se(rowMeans(flag[, bad, drop = FALSE])) else none
  g <- if (n) mean_se(rowMeans(flag[, good, drop = FALSE])) else none
  f <- if (n && length(bad) == 1L) {
    lowest <- p == do.call(pmin, as.data.frame(p))
    mean_se(lowest[, bad] / rowSums(lowest))
  } else none
  data.frame(design = cell$design, model = cell$model, type = cell$type, N = cell$N, cond = cond, stat = stat,
             n0 = n0, n = n, bad = b[1L], bad_se = b[2L], good = g[1L], good_se = g[2L], first = f[1L],
             first_se = f[2L])
}

# Part 1 ------------------------------------------------------------------------------

FS_BEST <- c(quadratic = "u2", ceiling = "d_ceiling", cubic = "u3", wave = "d_wave")

p1_design <- function(x) {
  ok   <- Filter(is_ok, x$all)
  cond <- vapply(ok, `[[`, "", "cond")
  null <- which(cond == "correct")
  J    <- x$cell$J
  ordinal <- fi_is_ord(x$cell$type)
  if (length(null) < 10L) {
    stop(x$cell$id, ": fewer than 10 analysed datasets with the correct model, too few for covariances.", call. = FALSE)
  }
  l    <- do.call(rbind, lapply(ok, `[[`, "l"))
  sx2  <- if (ordinal) t(vapply(ok, function(d) d$sx2[, "p"], numeric(J)))
  if (ordinal) sx2[is.na(sx2)] <- 1

  # Per item: values of all statistics, larger = worse fit; whether they are above the critical value; p-values
  item <- lapply(seq_len(J), function(j) {
    raw  <- t(vapply(ok, function(d) d$x[j, ], numeric(length(FS_RAW))))
    best <- vapply(FS_BEST, function(s) fs_square(raw[, s, drop = FALSE], null), numeric(length(ok)))
    colnames(best) <- paste0("best_", names(FS_BEST))
    t <- cbind(raw[, FS_DIRECT], fs_forms(raw[, FS_U], l, raw[, FS_RB], null), best, fs_max(raw[, FS_RB], l, null),
               if (ordinal) cbind(sx2 = -sx2[, j]))
    # A missing value counts against finding a misfit
    t0 <- t[null, , drop = FALSE]
    t0[!is.finite(t0)] <- Inf
    t[!is.finite(t)]   <- -Inf
    flag <- p <- t
    for (s in colnames(t)) {
      flag[, s] <- t[, s] > stats::quantile(t0[, s], 0.95, names = FALSE)
      p[, s]    <- (1 + length(null) - findInterval(t[, s], sort(t0[, s]), left.open = TRUE)) / (length(null) + 1)
    }
    list(flag = flag, p = p)
  })
  # Datasets x items; matrix() because vapply() returns a vector for one dataset
  get <- function(what, s, rows) matrix(vapply(item, function(i) i[[what]][rows, s], numeric(length(rows))), ncol = J)

  do.call(rbind, lapply(x$conds, function(k) {
    rows  <- which(cond == k)
    stats <- if (k != "correct") c(FS_STATS, if (k %in% FS_ONE_BAD) "best", if (ordinal) "sx2")
    stats <- c(stats, FS_UNPLANNED)
    out <- lapply(stats, function(s) {
      column <- if (s == "best") paste0("best_", k) else s
      rates(x$cell, k, s, length(null), get("flag", column, rows), get("p", column, rows))
    })
    if (ordinal) {
      p   <- sx2[rows, , drop = FALSE]
      out <- c(out, list(rates(x$cell, k, "sx2_chisq", length(null), p <= 0.05, p)))
    }
    do.call(rbind, out)
  }))
}

# Part 2 ------------------------------------------------------------------------------

stack <- function(ok, what) array(unlist(lapply(ok, `[[`, what)), c(dim(ok[[1L]][[what]]), length(ok)))
P_EPS <- 1e-9                                     # p-values are multiples of 1/100

p2_cell <- function(x) {
  ok <- Filter(is_ok, x$all)
  if (!length(ok)) return(NULL)
  p  <- stack(ok, "p")
  do.call(rbind, lapply(seq_along(FS_STATS), function(s) {
    q <- t(matrix(p[, s, ], x$cell$J))
    cbind(rates(x$cell, x$cell$cond, FS_STATS[s], FS_R, q <= 0.05 + P_EPS, q),
          redrawn = mean(vapply(ok, `[[`, 0L, "redrawn")))
  }))
}

p2_sets <- function(x) {
  ok <- Filter(is_ok, x$all)
  if (!length(ok)) return(NULL)
  p    <- stack(ok, "p_sets")
  S    <- dim(p)[2L]
  k    <- apply(p <= 0.05 + P_EPS, c(1L, 3L), sum)     # sets that reject, items x datasets
  sd   <- apply(p, c(1L, 3L), stats::sd)
  span <- apply(p, c(1L, 3L), function(v) max(v) - min(v))
  bad  <- fs_bad_items(x$cell$cond, x$cell$J)
  do.call(rbind, lapply(list(bad = bad, good = setdiff(seq_len(x$cell$J), bad)), function(items) {
    if (!length(items)) return(NULL)
    data.frame(design = x$cell$design, model = x$cell$model, type = x$cell$type, N = x$cell$N, cond = x$cell$cond,
               items = if (identical(items, bad)) "bad" else "good", n = length(ok),
               disagree = mean(k[items, ] * (S - k[items, ])) / choose(S, 2L), sd = mean(sd[items, ]),
               range = stats::median(span[items, ]))
  }))
}

# All cells ---------------------------------------------------------------------------

timing <- do.call(rbind, lapply(results, function(x) {
  sec <- vapply(x$all, `[[`, 0, "sec")
  data.frame(cell = x$cell$id, datasets = length(sec), sec_mean = mean(sec), sec_median = stats::median(sec),
             sec_max = max(sec), hours = sum(sec) / 3600, lavaan = versions[[1L]]$lavaan, R = x$platform$R,
             os = x$platform$os)
}))
failures <- do.call(rbind, lapply(results, function(x) {
  lost <- Filter(Negate(is_ok), x$all)
  if (!length(lost)) return(NULL)
  tab <- as.data.frame(table(cond = vapply(lost, `[[`, "", "cond"), reason = vapply(lost, `[[`, "", "status")),
                       responseName = "datasets", stringsAsFactors = FALSE)
  data.frame(cell = x$cell$id, tab[tab$datasets > 0, ], row.names = NULL)
}))
if (is.null(failures)) failures <- data.frame(cell = character(), cond = character(), reason = character(),
                                              datasets = integer())

bind   <- function(k, fun) do.call(rbind, lapply(part(k), fun))
p1     <- bind(1L, p1_design)
is_new <- p1$stat %in% FS_UNPLANNED
tables <- list(p1_rates = p1[!is_new, ], p1_unplanned = p1[is_new, ], p2_rates = bind(2L, p2_cell),
               p2_seeds = bind(2L, p2_sets), timing = timing, failures = failures)
for (name in names(tables)) {
  file <- file.path(out_dir, paste0(name, ".csv"))
  if (is.null(tables[[name]])) unlink(file) else utils::write.csv(tables[[name]], file, row.names = FALSE)
}

# Printed tables ----------------------------------------------------------------------

# Means of a rate over designs: one row per combination of `by`, one column per statistic
show <- function(title, x, value, by) {
  x <- x[!is.na(x[[value]]), ]
  if (!nrow(x)) return(invisible())
  key  <- do.call(paste, c(x[by], sep = "\r"))
  rows <- x[!duplicated(key), by, drop = FALSE]
  tab  <- tapply(x[[value]], list(factor(key, unique(key)), factor(x$stat, unique(x$stat))), mean)
  cat("\n", title, "\n", sep = "")
  print(cbind(rows, sprintf_matrix(tab)), row.names = FALSE, right = TRUE)
}
sprintf_matrix <- function(m) {
  m[] <- ifelse(is.na(m), "", sub("^(-?)0\\.", "\\1.", sprintf("%.3f", m)))
  as.data.frame(m)
}
# What the rules of README.md need: level (part 2), mean power for the only item with misfit, largest loss against pv5,
# rate of the items that follow the model with skewf1; with skewquad the rates of both kinds of items and the share of
# datasets in which the misfitting item has the smallest p-value
show_rules <- function(x, k) {
  one <- x[x$cond %in% FS_ONE_BAD, ]
  now <- one[one$stat == "pv5", ]
  cat("\nPart ", k, ", the numbers of the rules: level, mean power and largest loss of power against pv5 (one item ",
      "with misfit), items that follow the model with skewf1, all rates with skewquad\n", sep = "")
  tab <- vapply(FS_STATS, function(s) {
    r     <- x[x$stat == s, ]
    level <- r$good[r$cond == "correct"]
    mine  <- one[one$stat == s, ]
    loss  <- now$bad - mine$bad[match(paste(now$design, now$cond), paste(mine$design, mine$cond))]
    at    <- function(cond, column) if (any(r$cond == cond)) mean(r[[column]][r$cond == cond]) else NA
    c(level_mean = if (length(level)) mean(level) else NA, level_max = if (length(level)) max(level) else NA,
      power = if (nrow(mine)) mean(mine$bad) else NA, largest_loss = if (length(loss)) max(loss) else NA,
      skewf1_good = at("skewf1", "good"), skewquad_bad = at("skewquad", "bad"),
      skewquad_good = at("skewquad", "good"), skewquad_first = at("skewquad", "first"))
  }, numeric(8L))
  print(sprintf_matrix(t(tab)))
}
for (k in 1:2) {
  x <- tables[[paste0("p", k, "_rates")]]
  if (is.null(x)) next
  cat("\n==== Part ", k, " ====\n", sep = "")
  if (k == 2L) {
    show("Level: items of the correct model with p <= .05", x[x$cond == "correct", ], "good", c("model", "type", "N"))
  }
  show("Items with misfit found, means over the models", x, "bad", c("cond", "type", "N"))
  show("The only item with misfit has the smallest p-value, means over the designs", x, "first", c("cond", "type"))
  show("Items that follow the model, means over the models", x[k == 1L | x$cond != "correct", ], "good",
       c("cond", "type", "N"))
  show_rules(x, k)
}
if (!is.null(tables$p2_seeds)) {
  cat("\nQ1 with other random numbers (six sets of five draws):\n")
  print(tables$p2_seeds, row.names = FALSE, digits = 2)
}
cat("\nSeconds per dataset:\n")
print(timing[c("cell", "datasets", "sec_mean", "sec_median", "sec_max", "hours")], row.names = FALSE, digits = 2)
cat("\nDatasets not analysed:", if (nrow(failures)) "" else "none", "\n")
if (nrow(failures)) print(failures, row.names = FALSE, right = FALSE)
untested <- Filter(function(x) fi_is_ord(x$cell$type), part(1L))
if (length(untested)) {
  cat("\nShare of items without degrees of freedom for S-X2 (p-value set to 1), designs with any:\n")
  share <- vapply(untested, function(x) mean(is.na(unlist(lapply(Filter(is_ok, x$all), function(d) d$sx2[, "p"])))), 0)
  names(share) <- vapply(untested, function(x) x$cell$design, "")
  if (any(share > 0)) print(round(share[share > 0], 3)) else cat("none\n")
}
