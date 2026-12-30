# Joins the parts of run.R to datasets.csv and writes summary.csv. Run from the repository root.
dir   <- "dev/simulations/scaled-difference-test"
parts <- list.files(file.path(dir, "results"), "^part_.*[.]rds$", full.names = TRUE)
if (length(parts) > 0L) {
  x <- do.call(rbind, lapply(parts, readRDS))
  num <- c("raw", "sb", "s2000", "score")
  x[num] <- lapply(x[num], round, 5)
  write.csv(x, file.path(dir, "datasets.csv"), row.names = FALSE)
}
x <- read.csv(file.path(dir, "datasets.csv"))
out <- do.call(rbind, lapply(unique(x$tail), function(tail) {
  y  <- x[x$tail == tail & !is.na(x$sb), ]
  ok <- y[y$scaled, ]
  do.call(rbind, lapply(c("raw", "sb", "s2000", "score"), function(test) {
    v <- ok[[test]]
    data.frame(tail = tail, test = test, datasets = nrow(ok), no_scaled_test = nrow(y) - nrow(ok),
               rejected = mean(v > qchisq(.95, 1)), mean = mean(v), max = max(v),
               other_decision_than_score = mean((v > qchisq(.95, 1)) != (ok$score > qchisq(.95, 1))))
  }))
}))
num <- c("rejected", "mean", "max", "other_decision_than_score")
out[num] <- lapply(out[num], round, 3)
write.csv(out, file.path(dir, "summary.csv"), row.names = FALSE)
print(out, row.names = FALSE)
ok <- x[x$scaled %in% TRUE & x$tail == "t5", ]
cat("t5, rejected by sb only / by s2000 only:", sum(ok$sb > 3.8415 & ok$s2000 <= 3.8415), "/",
    sum(ok$sb <= 3.8415 & ok$s2000 > 3.8415), " sb above 20:", sum(ok$sb > 20), "\n")

# Second part: run_loadings.R
parts <- list.files(file.path(dir, "results"), "^loadings_.*[.]rds$", full.names = TRUE)
if (length(parts) > 0L) {
  x <- do.call(rbind, lapply(parts, readRDS))
  x$raw_p <- pchisq(x$raw, 12, lower.tail = FALSE)
  x[-1] <- lapply(x[-1], signif, 6)
  write.csv(x, file.path(dir, "datasets_loadings.csv"), row.names = FALSE)
}
x <- read.csv(file.path(dir, "datasets_loadings.csv"))
out <- do.call(rbind, lapply(unique(x$tail), function(tail) {
  y  <- x[x$tail == tail, ]
  ok <- y[y$sb_ok %in% 1, ]
  do.call(rbind, lapply(c("raw", "sb", "shift", "mean"), function(test) {
    data.frame(tail = tail, test = test, datasets = nrow(ok), failed = sum(is.na(y$raw)),
               no_scaled_test = sum(y$sb_ok %in% 0), rejected = round(mean(ok[[paste0(test, "_p")]] < .05), 3),
               mean = round(mean(ok[[test]]), 2), max = round(max(ok[[test]]), 1))
  }))
}))
write.csv(out, file.path(dir, "summary_loadings.csv"), row.names = FALSE)
print(out, row.names = FALSE)
