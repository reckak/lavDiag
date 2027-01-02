# Checks behind dev/research_notes/score_precision.md: published values computed again, and the relations between the
# definitions. Run from the root of the repository: Rscript dev/research_notes/score_precision_checks.R
# Every check stops with an error if it fails. Takes about 20 seconds. Check 10 loads the package.

q <- seq(-6, 6, length.out = 481)
w <- dnorm(q)
w <- w / sum(w)

# Category probabilities of a graded item at the values x, and their derivatives; `cdf` with loading-like slope a. The
# differences are taken in the tail where the probabilities are small, because 1 - 1 would give categories without probability.
graded <- function(x, a, b, cdf = pnorm, pdf = dnorm) {
  z <- outer(x, b, function(x, b) a * (x - b))
  k <- seq_len(length(b) + 1)
  between <- function(m) m[, k, drop = FALSE] - m[, k + 1, drop = FALSE]
  lower <- cbind(Inf, z, -Inf)[, k + 1, drop = FALSE] > 0
  p <- between(cbind(1, cdf(z), 0))
  p[lower] <- -between(cbind(0, cdf(-z), 1))[lower]
  list(p = p, d = between(cbind(0, a * pdf(z), 0)))
}
# The same for a standardized loading and thresholds (factor variance 1, delta parameterization)
probit_items <- function(x, lambda, tau) {
  lapply(lambda, function(l) graded(x, l / sqrt(1 - l^2), tau / l))
}
# Distribution of the sum score given the factor and its derivative: recursion of Thissen et al. (1995), eq. 16
sum_score <- function(items) {
  f <- matrix(1, nrow(items[[1]]$p), 1)
  g <- 0 * f
  for (it in items) {
    F <- G <- matrix(0, nrow(f), ncol(f) + ncol(it$p) - 1)
    for (k in seq_len(ncol(it$p))) {
      i <- seq_len(ncol(f)) + k - 1
      F[, i] <- F[, i] + f * it$p[, k]
      G[, i] <- G[, i] + g * it$p[, k] + f * it$d[, k]
    }
    f <- F
    g <- G
  }
  list(f = f, g = g)
}
# Expected sum, its slope and conditional variance; the three informations
precision <- function(items) {
  s <- function(m) drop(m %*% (seq_len(ncol(m)) - 1))
  s2 <- function(m) drop(m %*% (seq_len(ncol(m)) - 1)^2)
  add <- function(fun) Reduce(`+`, lapply(items, fun))
  D <- sum_score(items)
  slope <- add(function(i) s(i$d))
  var <- add(function(i) s2(i$p) - s(i$p)^2)
  data.frame(
    expected = add(function(i) s(i$p)), var = var,
    ratio = slope^2 / var,                                   # Lord (1980), eq. 5-13; Nicewander (2018), eq. 10
    fisher_sum = rowSums(D$g^2 / D$f),                       # Samejima (1969), eq. 6-28
    test = add(function(i) rowSums(i$d^2 / i$p))             # Samejima (1969), eq. 6-8
  )
}
marginal <- function(pr) {                                   # Wang et al. (2000), eqs. 8 and 10
  vt <- sum(w * pr$expected^2) - sum(w * pr$expected)^2
  vt / (vt + sum(w * pr$var))
}

# 1. Thissen et al. (1995), Table 3: EAP and posterior SD for each sum score (logistic items, no constant 1.7)
it <- Map(function(a, b) graded(q, a, b, plogis, dlogis), c(1.87, 2.66, 1.24),
          list(c(.65, 1.97, 3.14), c(.12, 1.57, 2.69), c(.08, 2.03, 4.30)))
L <- sum_score(it)$f * w
eap <- colSums(L * q) / colSums(L)
sd <- sqrt(colSums(L * q^2) / colSums(L) - eap^2)
stopifnot(abs(eap - c(-.88, -.18, .33, .74, 1.12, 1.48, 1.84, 2.21, 2.62, 2.99)) < .011,
          abs(sd - c(.70, .61, .57, .55, .54, .54, .54, .54, .56, .56)) < .014)
cat("1. Thissen et al., Table 3: reproduced\n")

# 2. Green & Yang (2009), eq. 21 against the average conditional variance, and two values of their Table 1
green <- function(lambda, tau) {
  cov_sum <- function(r) {                                   # eq. 14: sum of bivariate normal probabilities
    z <- seq(-9, 9, length.out = 4001)
    phi2 <- function(t, u) integrate(function(z) dnorm(z) * pnorm((u - r * z) / sqrt(1 - r^2)), -9, t, rel.tol = 1e-9)$value
    sum(outer(tau, tau, Vectorize(phi2))) - sum(pnorm(tau))^2
  }
  R <- tcrossprod(lambda)
  C <- length(tau)
  num <- apply(R, 1:2, cov_sum)
  v <- C^2 - sum((2 * seq_len(C) - 1) * pnorm(tau)) - (C - sum(pnorm(tau)))^2  # eq. 20
  sum(num) / (sum(num) - sum(diag(num)) + length(lambda) * v)
}
designs <- list(binary = list(rep(.8, 4), 0), uniform = list(rep(.8, 4), qnorm(1:4 / 5)),
                example = list(c(.8, .75, .7, .65, .6, .55), c(0, .6, 1.2, 1.8)))
rel <- sapply(designs, function(d) c(eq21 = green(d[[1]], d[[2]]), average = marginal(precision(probit_items(q, d[[1]], d[[2]])))))
print(round(rel, 4))
stopifnot(abs(rel["eq21", ] - rel["average", ]) < 1e-4, abs(rel["eq21", 1:2] - c(.760, .850)) < .0006)
cat("2. Green & Yang, eq. 21 = 1 - average conditional variance / variance; Table 1 reproduced\n")

# 3. slope^2 / variance <= Fisher information of the sum <= test information
x <- -2:3
pr <- precision(probit_items(x, designs$example[[1]], designs$example[[2]]))
print(round(cbind(factor = x, pr), 3))
set.seed(1)
for (i in 1:300) {
  z <- precision(probit_items(seq(-2, 2, .5), runif(6, .3, .9), sort(rnorm(4))))
  stopifnot(z$ratio <= z$fisher_sum * (1 + 1e-6), z$fisher_sum <= z$test * (1 + 1e-6))
}
cat("3. The order of the three informations holds in 300 random tests\n")

# 4. The mean of the conditional reliabilities I / (I + 1) is not the marginal reliability
pq <- precision(probit_items(q, designs$example[[1]], designs$example[[2]]))
cat(sprintf("4. Sum score: marginal %.3f, mean of I/(I+1) %.3f, mean of 1 - CSEM^2/variance %.3f\n", marginal(pq),
            sum(w * pq$ratio / (pq$ratio + 1)),
            { vx <- sum(w * pq$var) + sum(w * pq$expected^2) - sum(w * pq$expected)^2; sum(w * (1 - pq$var / vx)) }))

# 5. Unbiased score with error variance 1 / I, factor variance 1: squared correlation with the factor
set.seed(1)
eta <- rnorm(1e6)
for (I in c(.5, 1, 3, 10)) {
  r2 <- cor(eta, eta + rnorm(1e6, 0, 1 / sqrt(I)))^2
  cat(sprintf("5. I = %4.1f: squared correlation %.3f, I/(I+1) %.3f, (I-1)/I %.3f\n", I, r2, I / (I + 1), (I - 1) / I))
  stopifnot(abs(r2 - I / (I + 1)) < .005)
}

# 6. Continuous items: the SE of Bartlett scores in lavaan is 1 / sqrt(lambda' Theta^-1 lambda)
fit <- lavaan::cfa("f =~ x1 + x2 + x3 + x4", lavaan::HolzingerSwineford1939)
est <- lavaan::lavInspect(fit, "est")
info <- drop(t(est$lambda) %*% solve(est$theta) %*% est$lambda)
se <- unlist(attr(lavaan::lavPredict(fit, method = "Bartlett", se = "standard"), "se"))[1]
stopifnot(abs(se - 1 / sqrt(info)) < 1e-6)
cat(sprintf("6. Continuous items: SE of lavaan %.4f = 1 / sqrt(information) %.4f\n", se, 1 / sqrt(info)))

# 7. Liu & Pek (2026), Table 1: reliability of sum scores, Bartlett scores and regression scores (mean of three factors) by their eq. 13
Phi <- matrix(c(1, .3, .21, .3, 1, .7, .21, .7, 1), 3)
table1 <- sapply(list(low = rep(c(.2, .3, .4), 2), high = rep(c(.6, .7, .8), 2), wide = c(.2, .32, .44, .56, .68, .8)), function(h) {
  L <- kronecker(diag(3), sqrt(h))
  Theta <- diag(rep(1 - h, 3))
  true <- L %*% Phi %*% t(L)
  rel <- function(W) mean(diag(W %*% true %*% t(W)) / diag(W %*% (true + Theta) %*% t(W)))
  G <- t(L) %*% solve(Theta)
  c(sum = rel(t(1 * (L > 0))), bartlett = rel(solve(G %*% L, G)), regression = rel(solve(G %*% L + solve(Phi), G)))
})
stopifnot(abs(table1 - c(.72, .73, .77, .93, .94, .94, .85, .90, .91)) < .0051)
cat("7. Liu & Pek, Table 1: reproduced\n")

# 8. Ferrando & Lorenzo-Seva (2021), eqs. 5 and 6, p. 210: correlation of the sum of ordinal items with the factor. As printed,
# eq. 6 adds the correlations of the items with the factor; it needs their covariances
set.seed(8)
lambda <- c(.5, .6, .7, .8)
tau <- list(c(-1, 0, 1), c(0, .6, 1.2), c(-.5, .5, 1.5), c(-2, -1, 0))
eta <- rnorm(5e5)
x <- sapply(1:4, function(j) findInterval(lambda[j] * eta + rnorm(5e5, sd = sqrt(1 - lambda[j]^2)), tau[[j]]))
covariance <- sapply(1:4, function(j) lambda[j] * sum(dnorm(tau[[j]])))
printed <- sum(covariance / apply(x, 2, sd)) / sd(rowSums(x))
corrected <- sum(covariance) / sd(rowSums(x))
stopifnot(abs(corrected - cor(rowSums(x), eta)) < .005, abs(printed - corrected) > .05)
cat(sprintf("8. Ferrando & Lorenzo-Seva, eq. 6: simulated %.3f, with covariances %.3f, as printed %.3f\n",
            cor(rowSums(x), eta), corrected, printed))

# 9. Rhemtulla & Savalei (2025, p. 611): N = 250, loadings .05 to .40. Their mean correlations with the factor, .20 for
# factor scores and .47 for the sum, depend on samples in which the factor got the opposite sign
set.seed(9)
l <- c(.05, .15, .25, .35, .40)
res <- NULL
for (i in 1:60) {
  eta <- rnorm(250)
  y <- outer(eta, l) + sapply(l, function(a) rnorm(250, sd = sqrt(1 - a^2)))
  colnames(y) <- paste0("y", 1:5)
  fit <- suppressWarnings(try(lavaan::cfa("f =~ y1 + y2 + y3 + y4 + y5", as.data.frame(y), std.lv = TRUE, se = "none",
                                          test = "none", baseline = FALSE, h1 = FALSE,
                                          control = list(iter.max = 150)), silent = TRUE))
  if (inherits(fit, "try-error") || !lavaan::lavInspect(fit, "converged")) next
  est <- lavaan::lavInspect(fit, "est")
  if (any(diag(est$theta) <= 0)) next
  f <- drop(y %*% (est$lambda / diag(est$theta)))
  res <- rbind(res, c(f = cor(f, eta), aligned = cor(f, eta) * sign(cor(f, rowSums(y))), sum = cor(rowSums(y), eta)))
}
m <- colMeans(res)
stopifnot(m["f"] < m["aligned"] - .1, abs(m["aligned"] - m["sum"]) < .06)
cat(sprintf("9. Weak loadings, %d samples: factor scores %.2f, with the sign set right %.2f, sum %.2f\n", nrow(res), m["f"],
            m["aligned"], m["sum"]))

# 10. `r2_all_items` of score_precision(): squared correlation of EAP scores from all items with each factor, by the sum over
# all patterns and a grid of all factors, against the simulation in the package. Equal loadings `l` and thresholds `tau` for
# the items of a factor; a factor without thresholds has continuous items, whose sufficient statistic is cut into small steps
suppressMessages(devtools::load_all(quiet = TRUE))
compare <- function(name, R, l, n_items, tau) {
  n_f <- ncol(R)
  x <- seq(-6, 6, length.out = if (n_f == 2) 401 else 121)
  P <- lapply(seq_len(n_f), function(k) {
    if (is.null(tau[[k]])) {
      se <- sqrt((1 - l[k]^2) / (n_items * l[k]^2))
      return(outer(x, seq(-6 - 6 * se, 6 + 6 * se, by = se / 10), function(x, y) dnorm(y, x, se) * se / 10))
    }
    Reduce(function(P, it) do.call(cbind, lapply(seq_len(ncol(it$p)), function(c) P * it$p[, c])),
           probit_items(x, rep(l[k], n_items), tau[[k]]), matrix(1, length(x), 1))
  })
  eta <- as.matrix(expand.grid(rep(list(x), n_f)))
  W <- exp(-rowSums((eta %*% solve(R)) * eta) / 2)
  W <- W / sum(W)
  over_patterns <- function(A) {
    for (k in seq_len(n_f)) A <- t(crossprod(P[[k]], matrix(A, length(x))))
    as.vector(A)
  }
  prob  <- over_patterns(W)
  exact <- sapply(seq_len(n_f), function(k) sum(ifelse(prob > 0, over_patterns(W * eta[, k])^2 / prob, 0)))

  f     <- rep(seq_len(n_f), each = n_items)
  items <- paste0("y", seq_along(f))
  lv    <- paste0("f", seq_len(n_f))
  L     <- matrix(0, length(f), n_f, dimnames = list(items, lv))
  L[cbind(seq_along(f), f)] <- l[f]
  p <- list(L = L, Phi = `dimnames<-`(R, list(lv, lv)), nu = setNames(numeric(length(f)), items),
            Theta = `dimnames<-`(diag(1 - l[f]^2), list(items, items)),
            ord = setNames(!sapply(tau[f], is.null), items), tau = setNames(tau[f], items))
  own <- sapply(setNames(seq_len(n_f), lv), function(k) {
    .score_precision_factor_r2(.score_precision_site(p, items[f == k], l[f][f == k], 1))
  })
  all <- .score_precision_all_items(p, own)$r2
  stopifnot(abs(all - exact) < .003)
  cat(sprintf("10. %-42s own items %s, all items %s, largest error %.4f\n", name, paste(sprintf("%.3f", own), collapse = " "),
              paste(sprintf("%.3f", exact), collapse = " "), max(abs(all - exact))))
}
equal <- function(n_f, r) diag(1 - r, n_f) + r
five <- c(-1.5, -.5, .5, 1.5)
rare <- c(1.5, 2.3, 3)
compare("2 x 4 items, loading .7, r .5", equal(2, .5), c(.7, .7), 4, list(five, five))
compare("2 x 3 binary items, loading .95, r .8", equal(2, .8), c(.95, .95), 3, list(0, 0))
compare("2 x 4 items, rare categories, .95, r .9", equal(2, .9), c(.95, .95), 4, list(rare, rare))
compare("4 ordinal (rare) and 4 continuous, r .8", equal(2, .8), c(.8, .7), 4, list(rare, NULL))
compare("3 x 3 items, loading .7, r .5", equal(3, .5), rep(.7, 3), 3, list(five, five, five))
compare("3 x 3 items, rare categories, .8, r .9", equal(3, .9), rep(.8, 3), 3, rep(list(c(1.5, 2)), 3))
