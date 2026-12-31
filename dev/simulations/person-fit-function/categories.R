# Ordinal items analysed as continuous: shares of persons flagged by the chi-square test of person_fit(), by factor value,
# for 3 to 20 categories. The function warns if an item has at most 10 different values (README.md).
#
#   Rscript dev/simulations/person-fit-function/categories.R
#
# One factor with 6 or 12 items (loadings from .5 to .8), N = 100,000 persons per cell who follow the ordinal model. The
# continuous model is fitted to their covariance matrix, so that the errors of the estimates hardly matter. The same
# persons are used for all numbers of categories and shapes. The standard error of a rate of .05 is .0007 over all persons
# and .0014 to .0015 in the groups -2 to -1 and 1 to 2, .0046 below -2 and above 2.
#
# Shapes: evenly spaced thresholds from the first to the last one, shifted by -.5, 0 and .5 for three successive items
# except in the last shape. The share of the lowest category for an item without a shift is .07 (symmetric), .20
# (moderate) or .40 (strong). With three categories, the shape `symmetric` leaves 7% in each outer category and 87% in
# the middle one.
#
# Writes categories.csv: share with p <= .05 overall and by factor value. A few seconds.

pkgload::load_all(".", quiet = TRUE)
N      <- 100000L
SHAPES <- list(symmetric = c(-1.5, 1.5), moderate = c(-0.84, 1.6), strong = c(-0.25, 1.65), strong_no_shift = c(-0.25, 1.65))
GROUPS <- c("below_m2", "m2_to_m1", "m1_to_0", "0_to_1", "1_to_2", "above_2")

set.seed(3)
rows <- list()
for (p in c(12L, 6L)) {
  lambda <- seq(0.5, 0.8, length.out = p)
  eta    <- stats::rnorm(N)
  latent <- outer(eta, lambda) + matrix(stats::rnorm(N * p), N) * rep(sqrt(1 - lambda^2), each = N)
  items  <- paste0("y", seq_len(p))
  group  <- factor(findInterval(eta, -2:2) + 1L, 1:6, GROUPS)
  for (shape in names(SHAPES)) for (k in c(3L, 5L, 7L, 10L, 15L, 20L)) {
    cuts  <- seq(SHAPES[[shape]][1L], SHAPES[[shape]][2L], length.out = k - 1L)
    shift <- if (shape == "strong_no_shift") rep(0, p) else rep_len(c(-0.5, 0, 0.5), p)
    y <- vapply(seq_len(p), function(j) findInterval(latent[, j], cuts + shift[j]) + 1, numeric(N))
    colnames(y) <- items
    fit <- lavaan::cfa(paste("f =~", paste(items, collapse = " + ")), sample.cov = stats::cov(y), sample.nobs = N,
                       std.lv = TRUE, se = "none", test = "none")
    est <- lavaan::lavInspect(fit, "est")
    par <- list(L = unclass(est$lambda)[items, , drop = FALSE], nu = colMeans(y), Theta = unclass(est$theta)[items, items],
                tau = vector("list", p), ord = rep(FALSE, p), alpha = 0, Phi = matrix(1))
    flagged <- .person_fit_test(list(par), list(y), "chi-square")$p <= 0.05
    lowest  <- mean(latent[, 2L] < cuts[1L] + shift[2L])
    rows[[length(rows) + 1L]] <- data.frame(items = p, shape = shape, categories = k, lowest = round(lowest, 3),
                                            overall = mean(flagged), as.list(round(tapply(flagged, group, mean), 5)),
                                            check.names = FALSE)
  }
}
out <- do.call(rbind, rows)
utils::write.csv(out, file.path("dev", "simulations", "person-fit-function", "categories.csv"), row.names = FALSE)
print(out, digits = 2, row.names = FALSE)
