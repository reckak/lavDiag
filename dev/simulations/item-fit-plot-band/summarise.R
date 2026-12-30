# Decisions of Q1 and of three bands (README.md); writes summary.csv. From the repository root.
suppressMessages(pkgload::load_all(".", quiet = TRUE))
dir   <- "dev/simulations/item-fit-plot-band"
level <- 0.95

# Global studentized envelope: Myllymaki & Mrkvicka (2024), Eq. 13 and 14, p. 38
studentized <- function(o, C) {
  A <- rbind(o, C)
  m <- colMeans(A)
  s <- apply(A, 2, stats::sd)
  D <- apply(abs(sweep(A, 2, m)) / rep(s, each = nrow(A)), 1, max)
  u <- sort(D, decreasing = TRUE)[floor((1 - level) * nrow(A) + 1e-8) + 1]
  list(out = unname(D[1] > u), lower = m - u * s, upper = m + u * s)
}
# Mean step between neighbouring bins, relative to the mean height of the upper limit
uneven <- function(limit) mean(abs(diff(limit))) / mean(limit)

one <- function(z) {
  e <- .global_envelope(z$o, z$C, level, "two.sided")
  s <- studentized(z$o, z$C)
  p <- apply(z$C, 2, stats::quantile, c(1 - level, 1 + level) / 2, type = 6)
  c(q1 = (1 + sum(z$qs >= z$q)) / (length(z$qs) + 1) <= 1 - level,
    erl = any(z$o < e$lower | z$o > e$upper), studentized = s$out,
    pointwise = any(z$o < p[1, ] | z$o > p[2, ]),
    width_erl = mean(e$upper - e$lower), width_studentized = mean(s$upper - s$lower),
    width_pointwise = mean(p[2, ] - p[1, ]),
    uneven_erl = uneven(e$upper), uneven_studentized = uneven(s$upper))
}
rows <- lapply(paste0("one06_", c("cont", "cont", "ord", "ord"), "_N300_", c("correct", "quadratic")),
               function(id) {
  R <- Filter(Negate(is.null), readRDS(file.path(dir, "results", paste0("curves_", id, ".rds"))))
  # Correct model: all items; otherwise the item with the misfit, the last one
  items <- if (endsWith(id, "correct")) 1:6 else 6L
  x <- as.data.frame(do.call(rbind, lapply(R, function(r) t(vapply(r[items], one, numeric(9))))))
  bands <- c("erl", "studentized", "pointwise")
  data.frame(
    cell = id, datasets = length(R), item_tests = nrow(x), reject_q1 = mean(x$q1),
    band = bands, outside = colMeans(x[bands]),
    agree = vapply(bands, function(b) mean(x$q1 == x[[b]]), 0),
    q1_only = vapply(bands, function(b) sum(x$q1 & !x[[b]]), 0),
    band_only = vapply(bands, function(b) sum(!x$q1 & x[[b]]), 0),
    width = colMeans(x[paste0("width_", bands)]),
    uneven = c(colMeans(x[c("uneven_erl", "uneven_studentized")]), NA)
  )
})
out <- do.call(rbind, rows)
num <- vapply(out, is.numeric, NA)
out[num] <- lapply(out[num], round, 4)
utils::write.csv(out, file.path(dir, "summary.csv"), row.names = FALSE)
print(out, row.names = FALSE)
