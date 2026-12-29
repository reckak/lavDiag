# Tables of the section "Results" of README.md, from the tracked summary.csv files only.
#   Rscript dev/simulations/item-fit-reference/readme_tables.R
# Prints the tables by design (level) and by cell (power) and writes variants.csv: means over
# groups of cells for every variant of the statistic. Each group holds the same cells for all
# variants. Rows of summary.csv with by = "both" (prediction and score give the same result) or
# "pred" are used, so that every cell counts once; by = "score" is compared on the cells that
# have it.

source(file.path("dev", "simulations", "item-fit-reference", "common.R"))
options(width = 200)
dirs <- c("results", "results_actions_one04", "results_actions_one12_n300",
          "results_actions_three09_n300", "results_actions_n1000")
s <- lapply(dirs, function(d) utils::read.csv(file.path(FI_DIR, d, "summary.csv")))
cols <- unique(unlist(lapply(s, names)))    # directories with two-group cells have more columns
s <- do.call(rbind, lapply(s, function(d) {
  d[setdiff(cols, names(d))] <- NA
  d[cols]
}))
stopifnot(!anyDuplicated(s[c("id", "reference", "scores", "by", "stat", "n_bins", "method")]))
s$id     <- factor(s$id, fi_cells()$id)
s$design <- paste(s$model, s$type, paste0("N", s$N), sep = "_")
s$key    <- paste0(s$scores, ifelse(is.na(s$reference), "", paste0("_", s$reference)))
once     <- s[s$by != "score", ]

wide <- function(d, value, row = "id") {
  d  <- d[c(row, "n", "key", value)]
  d  <- d[!is.na(d[[value]]), ]
  w  <- stats::reshape(d, idvar = c(row, "n"), timevar = "key", direction = "wide")
  names(w) <- sub(paste0(value, "."), "", names(w), fixed = TRUE)
  w[order(w[[row]]), ]
}
show <- function(title, w) {
  cat("\n", title, "\n", sep = "")
  num <- vapply(w, is.numeric, NA)
  w[num] <- lapply(w[num], round, digits = 3)
  print(w, row.names = FALSE)
}
ten <- once[once$n_bins == "10" & once$method == "bins", ]
for (st in c("rmsd", "q1")) {
  d <- ten[ten$stat == st, ]
  show(paste("Level, 10 bins,", st), wide(d[d$cond == "correct" & d$scores != "true", ], "reject"))
  show(paste("Datasets with an item rejected after Holm's correction, correct model, 10 bins,", st),
       wide(d[d$cond == "correct" & d$scores != "true", ], "holm_any"))
  m <- d[d$cond != "correct", ]
  show(paste("Power for the misfitting item, 10 bins,", st), wide(m[m$scores != "true", ], "power"))
  show(paste("The same with the exact null distribution, 10 bins,", st),
       wide(unique(m[c("id", "n", "scores", "power_exact")]) |> transform(key = scores), "power_exact"))
  show(paste("Rate at which the other items are rejected, 10 bins,", st), wide(m[m$scores != "true", ], "others"))
}

# Means over groups of cells. Crossload cells are left out: no variant has power there
groups <- list(
  "continuous, all designs"          = once$type == "cont" & fi_groups(once$model) == 1L,
  "ordinal, 6 and 12 items"          = once$type == "ord" & once$model %in% c("one06", "one12"),
  "ordinal, 4 items or 3 per factor" = once$type == "ord" & once$model %in% c("one04", "three09")
)
variants <- do.call(rbind, lapply(names(groups), function(g) {
  d <- once[groups[[g]] & once$cond != "crossload" & once$scores != "true", ]
  v <- unique(d[c("reference", "scores", "stat", "method", "n_bins")])
  do.call(rbind, lapply(seq_len(nrow(v)), function(i) {
    x <- merge(d, v[i, ])
    # the fixed reference exists for one06 only among the ordinal designs
    if (length(unique(x$id)) < length(unique(d$id))) return(NULL)
    null <- x[x$cond == "correct", ]
    miss <- x[x$cond != "correct", ]
    data.frame(cells = g, v[i, ], designs = nrow(null), level = mean(null$reject), level_min = min(null$reject),
               level_max = max(null$reject), misfit_cells = nrow(miss), power = mean(miss$power),
               power_exact = mean(miss$power_exact), others = mean(miss$others), row.names = NULL)
  }))
}))
num <- c("level", "level_min", "level_max", "power", "power_exact", "others")
variants[num] <- lapply(variants[num], round, digits = 4)
variants <- variants[order(match(variants$cells, names(groups)), variants$reference, variants$scores,
                           variants$stat, variants$method, match(variants$n_bins, FI_NBINS)), ]
utils::write.csv(variants, file.path(FI_DIR, "variants.csv"), row.names = FALSE)
show("Variants, refit reference, 5 plausible values (all in variants.csv)",
     variants[variants$reference == "refit" & variants$scores == "pv", -(2:3)])

# Order by the prediction against order by the score of the factor, where they differ
two <- s[s$id %in% s$id[s$by == "score"] & s$by != "both" & s$scores != "true", ]
two$value <- ifelse(two$cond == "correct", two$reject, two$power)
w <- merge(two[two$by == "pred", ], two[two$by == "score", ],
           by = c("id", "reference", "scores", "stat", "n_bins", "method"))
cat("\nLargest difference of the rejection rate or power, by = pred against by = score, by scores:\n")
print(tapply(abs(w$value.x - w$value.y), list(droplevels(w$id), w$scores), max), digits = 3)
