# Pilot behind "Estimated weights" in dev/research_notes/score_precision.md: how far is the squared correlation of factor
# scores with the factor, computed from the estimates of one sample, from the value that the scores of this sample reach in
# the population, and which correction comes close? One factor, six continuous items, maximum likelihood, 500 samples.
# Not a simulation study: one model, few conditions, samples without an admissible solution are left out.
#
# Run from the root of the repository, one sample size at a time, each about a minute:
#   Rscript dev/research_notes/score_precision_estimated_weights.R 60

N <- as.integer(commandArgs(TRUE)[1])
stopifnot(!is.na(N), N >= 20)
set.seed(N)
p <- 6
samples <- 500
communalities <- list(low = rep(c(.2, .3, .4), 2), wide = c(.2, .32, .44, .56, .68, .8))
items <- paste0("y", 1:p)
model <- paste("f =~", paste(items, collapse = " + "))

# Squared correlation with the factor of the score with weights w, if the loadings are l and the residual variances t
r2 <- function(w, l, t) sum(w * l)^2 / (sum(w * l)^2 + sum(w^2 * t))
best <- function(l, t) l / t

# Budescu (1983), eq. 3, p. 973: subtract the bias of a sample squared multiple correlation
budescu <- function(h) max(0, h - (p - 2) / (N - p - 1) * (1 - h) - 2 * (N - 3) / ((N - p)^2 - 1) * (1 - h)^2)
# Browne (1975), p. 85 with eq. 3.3
browne <- function(h) {
  a <- max(0, h - p * (1 - h) / (N - p - 1))
  a2 <- max(0, a^2 - 2 * p * (1 - a)^2 / ((N - 1) * (N - p + 1)))
  ((N - p - 3) * a2 + a) / ((N - 2 * p - 2) * a + p)
}

for (k in names(communalities)) {
  l <- sqrt(communalities[[k]])
  t <- 1 - l^2
  out <- NULL
  for (s in seq_len(samples)) {
    y <- outer(rnorm(N), l) + matrix(rnorm(N * p), N) %*% diag(sqrt(t))
    S <- cov(y)
    dimnames(S) <- list(items, items)
    fit <- suppressWarnings(try(lavaan::cfa(model, sample.cov = S, sample.nobs = N, std.lv = TRUE, test = "none",
                                            baseline = FALSE, h1 = FALSE), silent = TRUE))
    if (inherits(fit, "try-error") || !lavaan::lavInspect(fit, "converged")) next
    est <- unname(lavaan::coef(fit))
    L <- est[1:p] * sign(sum(est[1:p]))
    T <- est[p + 1:p]
    if (any(T <= 0)) next
    # Loss of the weights in draws of the parameters around the estimates
    V <- eigen(unclass(lavaan::vcov(fit)), symmetric = TRUE)
    z <- matrix(rnorm(200 * 2 * p), 200) %*% (t(V$vectors) * sqrt(pmax(V$values, 0)))
    z[, 1:p] <- z[, 1:p] * sign(sum(est[1:p]))
    h <- r2(best(L, T), L, T)
    loss <- h - mean(apply(z, 1, function(d) r2(best(L + d[1:p], pmax(T + d[p + 1:p], .05)), L, T)))
    out <- rbind(out, c(reached = r2(best(L, T), l, t), apparent = h, budescu = budescu(h), browne = browne(h),
                        single = h - loss, double = h - 2 * loss, fixed = r2(best(l, t), L, T),
                        sum = r2(rep(1, p), L, T)))
  }
  m <- colMeans(out)
  h0 <- r2(best(l, t), l, t)
  s0 <- r2(rep(1, p), l, t)
  cat(sprintf("N = %d, %s communalities, %d of %d samples used\n", N, k, nrow(out), samples))
  cat(sprintf("  factor score: population %.3f | reached %.3f | apparent %.3f (largest standard error %.4f)\n", h0,
              m["reached"], m["apparent"], max(apply(out, 2, sd)) / sqrt(nrow(out))))
  cat(sprintf("  corrected: Budescu %.3f | Browne %.3f | loss subtracted once %.3f | twice %.3f\n", m["budescu"],
              m["browne"], m["single"], m["double"]))
  cat(sprintf("  sum score: population %.3f | apparent %.3f\n", s0, m["sum"]))
  # The weights are the best ones under the estimates, so that in second order
  # apparent - population = loss of the estimated weights + bias of the same fixed weights
  cat(sprintf("  apparent - population %+.4f = loss %.4f + bias of fixed weights %+.4f (sum %+.4f)\n", m["apparent"] - h0,
              h0 - m["reached"], m["fixed"] - h0, h0 - m["reached"] + m["fixed"] - h0))
}
