# Cells of the study in this directory and their population values (README.md, "Design"). All are exact except `factor_all`
# of the cells with five categories, for which persons are simulated from the true model. No dataset is simulated or fitted.
# Run from the root of the repository, takes about half a minute:
#   Rscript dev/simulations/score-precision-weights/design.R
# Writes cells.csv next to this file.

dir <- "dev/simulations/score-precision-weights"

# Communalities of the items by number of items and pattern
communalities <- list(
  low   = list(`4` = c(.2, .3, .4, .3), `6` = c(.2, .3, .4, .4, .3, .2)),
  equal = list(`4` = rep(.36, 4), `6` = rep(.36, 6)),
  # Loadings of ../item-fit-confirm/
  mid   = list(`4` = c(.7, .5, .8, .6)^2, `6` = c(.7, .5, .8, .6, .65, .55)^2),
  wide  = list(`4` = c(.2, .4, .6, .8), `6` = c(.2, .32, .44, .56, .68, .8))
)
communalities <- lapply(communalities, function(x) c(x, list(`12` = rep(x[["6"]], 2))))

# Thresholds of the items 1, 2, 3, ... of a factor, as in ../item-fit-confirm/: two equally frequent categories, or 10 / 20 / 40 / 20 /
# 10%, shifted by -.5, 0 and .5 for successive items
thresholds <- function(type, j) {
  base <- switch(type, ord2 = 0, ord5 = qnorm(c(.1, .3, .7, .9)))
  base + c(-.5, 0, .5)[(j - 1) %% 3 + 1]
}

# Values of the standard normal factor and their weights
grid <- seq(-6, 6, length.out = 241)
weight <- dnorm(grid) / sum(dnorm(grid))

# Probability of every pattern of answers (columns) at the values of the factor (rows), and the sums of the patterns
patterns <- function(loadings, type) {
  prob <- matrix(1, length(grid), 1)
  total <- 0
  for (j in seq_along(loadings)) {
    l <- loadings[j]
    z <- outer(grid, c(-Inf, thresholds(type, j), Inf), function(x, t) (t - l * x) / sqrt(1 - l^2))
    upper <- z[, -1] > 0 & z[, -ncol(z)] > 0
    p <- pnorm(z[, -1]) - pnorm(z[, -ncol(z)])
    p[upper] <- (pnorm(-z[, -ncol(z)]) - pnorm(-z[, -1]))[upper]
    k <- ncol(p)
    prob <- prob[, rep(seq_len(ncol(prob)), times = k)] * p[, rep(seq_len(k), each = ncol(prob))]
    total <- rep(total, times = k) + rep(seq_len(k), each = length(total))
  }
  list(prob = prob, total = total)
}

# Squared correlation with the factor of the best factor score and of the sum score
precision <- function(loadings, type) {
  if (type == "cont") {
    information <- sum(loadings^2 / (1 - loadings^2))
    return(c(factor = information / (information + 1),
             sum = sum(loadings)^2 / (sum(loadings)^2 + sum(1 - loadings^2))))
  }
  x <- patterns(loadings, type)
  joint <- x$prob * weight
  p <- colSums(joint)
  eap <- colSums(joint * grid) / p
  # The factor has the mean 0 and the variance 1
  r2 <- function(score) {
    score <- score - sum(p * score)
    sum(p * score * eap)^2 / sum(p * score^2)
  }
  c(factor = r2(eap), sum = r2(x$total))
}

# Squared correlation with the factor of the best score from the items of all three factors, which correlate .5
correlation <- matrix(.5, 3, 3) + diag(.5, 3)
precision_all <- function(loadings, type, persons = 100000, size = 41) {
  if (type == "cont") {
    lambda <- kronecker(diag(3), loadings)
    covariance <- lambda %*% correlation
    sigma <- covariance %*% t(lambda) + diag(rep(1 - loadings^2, 3))
    return((t(covariance) %*% solve(sigma, covariance))[1, 1])
  }
  x <- seq(-5, 5, length.out = size)
  points <- as.matrix(expand.grid(x, x, x))
  prior <- exp(-rowSums((points %*% solve(correlation)) * points) / 2)
  prior <- prior / sum(prior)
  likelihood <- function(j) {
    z <- outer(x, c(-Inf, thresholds(type, j), Inf), function(x, t) (t - loadings[j] * x) / sqrt(1 - loadings[j]^2))
    upper <- z[, -1] > 0 & z[, -ncol(z)] > 0
    p <- pnorm(z[, -1]) - pnorm(z[, -ncol(z)])
    p[upper] <- (pnorm(-z[, -ncol(z)]) - pnorm(-z[, -1]))[upper]
    p
  }
  items <- lapply(seq_along(loadings), likelihood)
  k <- ncol(items[[1]])
  patterns <- as.matrix(expand.grid(rep(list(seq_len(k)), length(loadings))))
  # Probability of the patterns of one factor (columns) at its values (rows)
  one <- Reduce(`*`, lapply(seq_along(loadings), function(j) items[[j]][, patterns[, j]]))
  if (type == "ord2") {
    w <- matrix(prior, size^2) %*% one
    w <- array(w, c(size, size, ncol(one)))
    total <- 0
    for (b in seq_len(ncol(one))) {
      joint <- w[, , b] %*% one
      p <- t(one) %*% joint
      total <- total + sum((t(one * x) %*% joint)^2 / p)
    }
    return(total)
  }
  # Persons: 1 - mean variance of their posterior distributions
  set.seed(1)
  eta <- matrix(rnorm(persons * 3), persons) %*% chol(correlation)
  answer <- matrix(0L, persons, 3)
  for (f in 1:3) for (j in seq_along(loadings)) {
    y <- loadings[j] * eta[, f] + rnorm(persons, sd = sqrt(1 - loadings[j]^2))
    answer[, f] <- answer[, f] + findInterval(y, thresholds(type, j)) * k^(j - 1)
  }
  answer <- answer + 1L
  variance <- 0
  for (b in unique(answer[, 3])) {
    i <- which(answer[, 3] == b)
    w <- matrix(matrix(prior, size^2) %*% one[, b], size)
    post <- one[, answer[i, 1], drop = FALSE] * (w %*% one[, answer[i, 2], drop = FALSE])
    p <- colSums(post)
    variance <- variance + sum(colSums(post * x^2) / p - (colSums(post * x) / p)^2)
  }
  1 - variance / persons
}

cells <- expand.grid(n = c(50, 100, 200, 500), pattern = names(communalities), type = c("cont", "ord2", "ord5"),
                     items = c(4, 6, 12), stringsAsFactors = FALSE)
# 5^12 patterns cannot be enumerated
cells <- cells[!(cells$items == 12 & cells$type == "ord5"), ]
models <- unique(cells[c("items", "type", "pattern")])
values <- t(mapply(function(items, type, pattern) {
  precision(sqrt(communalities[[pattern]][[as.character(items)]]), type)
}, models$items, models$type, models$pattern))
models <- cbind(models, round(values, 4), difference = round(values[, 1] - values[, 2], 4))
cells <- merge(models, cells)
cells <- cells[order(cells$items, cells$type, match(cells$pattern, names(communalities)), cells$n), ]
cells$factors <- 1
# Three factors with the same items each. The values of the scores from the items of one factor (`factor`, `sum`) are those of
# the model with one factor
three <- cells[cells$items == 4 & cells$pattern %in% c("low", "mid"), ]
three$factors <- 3
cells$factor_all <- NA
for (i in which(!duplicated(three[c("type", "pattern")]))) {
  same <- three$type == three$type[i] & three$pattern == three$pattern[i]
  three$factor_all[same] <- round(precision_all(sqrt(communalities[[three$pattern[i]]]$`4`), three$type[i]), 4)
}
cells <- rbind(cells, three)
cells$id <- sprintf("f%d_i%02d_%s_%s_N%d", cells$factors, cells$items, cells$type, cells$pattern, cells$n)
rownames(cells) <- NULL

# The best factor score is never worse than the sum, and with equal items the sum of continuous items is the best score
stopifnot(all(three$factor_all > three$factor), all(cells$difference >= 0), all(cells$difference[cells$type == "cont" & cells$pattern == "equal"] == 0))
write.csv(cells[c("id", "factors", "items", "type", "pattern", "n", "factor", "sum", "difference", "factor_all")], file.path(dir, "cells.csv"),
          row.names = FALSE)
cat(nrow(cells), "cells,", sum(cells$factors == 3), "of them with three factors\n")
print(models[order(models$items, models$type), ], row.names = FALSE)

print(unique(three[c("type", "pattern", "factor", "sum", "factor_all")]), row.names = FALSE)

# Smallest expected frequency of a category
cat(sprintf("Rarest category of ord5: %.1f%%, of ord2: %.1f%%\n", 100 * pnorm(qnorm(.1) - .5), 100 * pnorm(-.5)))
