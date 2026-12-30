# Checks of the code of the study in README.md. Usage, from the repository root:
#   Rscript dev/simulations/hopper-power/check.R
# Stops at the first check that fails; takes about a minute.

source("dev/simulations/hopper-power/common.R")
pkgload::load_all(".", quiet = TRUE)
say <- function(...) cat(sprintf(...), "\n")

# 1. Populations: positive definite correlation matrices, and the fitted model reproduces the
#    population without a misspecification and does not reproduce it with one
cells <- hp_cells()
stopifnot(!anyDuplicated(cells$cell), nrow(cells) == 57L)
design <- unique(cells[c("model", "scenario", "size")])
for (i in seq_len(nrow(design))) {
  x <- design[i, ]
  s <- hp_population(x$model, x$scenario, x$size)
  stopifnot(min(eigen(s, only.values = TRUE)$values) > 0, all(diag(s) == 1), isSymmetric(s))
  fit <- lavaan::cfa(hp_syntax(x$model), sample.cov = s, sample.nobs = 500, correlation = FALSE,
                     sample.cov.rescale = FALSE, baseline = FALSE)
  max_r <- max(abs(lavaan::lavResiduals(fit, type = "cor.bentler", se = FALSE, summary = FALSE)$cov))
  stopifnot(if (x$scenario == "null") max_r < 1e-5 else max_r > 0.01)
}
say("1. %d populations: ok", nrow(design))

# 2. Data: covariance matrix, kurtosis and categories
s <- hp_population("one10", "method", 0.25)
y <- hp_data(s, 4e5, "heavy", 1)
stopifnot(max(abs(stats::cov(y) - s)) < 0.02, abs(mean(y$x1^4) / mean(y$x1^2)^2 - 3 - 5.33) < 0.3)
y <- hp_data(s, 4e5, "ord", 1)
stopifnot(max(abs(prop.table(table(y$x2)) - diff(stats::pnorm(c(-Inf, -0.25, 0.5, 1.25, Inf))))) < 0.005)
say("2. Data: ok")

# 3. hp_erl() and the p-value of .global_envelope(); minp against a naive computation
set.seed(1)
for (i in 1:20) {
  M <- hp_top(abs(matrix(stats::rnorm(200 * 12), 200) %*% matrix(stats::rnorm(144), 12)), 8)
  n <- hp_erl(M)
  stopifnot(all.equal(sum(n <= n[1]) / 200, .global_envelope(M[1, ], M[-1, ])$p_value))
}
fit <- hp_fit("one10", "normal", "ML", hp_data(s, 300, "normal", 2))
acov <- .resid_cor_acov(fit, "data", "expected")
tab  <- resid_cor(fit)
r    <- tab$cor[match(acov$pairs$pair, tab$pair)]
set.seed(3)
p <- hp_tests(r, acov$se, acov$B, 199L)$p
set.seed(3)
A <- abs(rbind(r, tcrossprod(matrix(stats::rnorm(199 * ncol(acov$B)), 199), acov$B)))
C <- t(apply(A, 1, sort, decreasing = TRUE))[, 1:15]
p_of <- function(k) vapply(1:200, function(i) .global_envelope(C[i, 1:k], C[-i, 1:k, drop = FALSE])$p_value, 0)
p_min <- pmin(p_of(1), p_of(15))
z <- apply(A / rep(acov$se, each = 200), 1, max)
stopifnot(all.equal(unname(p), c(p_of(1)[1], p_of(5)[1], p_of(15)[1], mean(p_min <= p_min[1]),
                                 mean(rowSums(A^2) >= sum(r^2)), mean(z >= z[1]))))
say("3. Tests against naive computations: ok")

# 4. max, env5 and env15 are the tests of resid_reference(); holm is the filled points of hopper_plot()
for (cell in c("method_one10_normal_500", "method_one10_heavy_500", "single_three9_ord_500")) {
  x <- cells[cells$cell == cell, ]
  fit <- hp_fit(x$model, x$dist, x$estimator, hp_data(hp_population(x$model, x$scenario, x$size), x$n, x$dist, 4))
  a <- hp_analyse(fit, x$dist, 49999L, 5)$p
  b <- vapply(c(1, 5, 15), function(k) resid_reference(fit, n_max = k, n_draws = 49999, seed = 6)$p_value[1], 0)
  # standard deviation of the difference of two such p-values: at most .003 (binomial); an envelope
  # p-value varies two to five times as much
  stopifnot(abs(a[["max"]] - b[1]) < 0.012, max(abs(a[c("env5", "env15")] - b[2:3])) < 0.03)
  stopifnot((a[["holm"]] < 0.05) == any(hopper_plot(fit)$data$significant == "Yes"))
  say("4. %s: max %.3f / %.3f, env5 %.3f / %.3f, env15 %.3f / %.3f", cell, a[["max"]], b[1],
      a[["env5"]], b[2], a[["env15"]], b[3])
}

# 5. Exact level of the simulated tests if the observed residuals come from the reference itself
set.seed(7)
P <- t(replicate(2000, hp_tests(drop(acov$B %*% stats::rnorm(ncol(acov$B))), acov$se, acov$B, 199L)$p))
level <- colMeans(P <= 0.05 + 1e-9)
say("5. Level for residuals drawn from the reference (standard error .005): %s",
    paste(names(level), sprintf("%.3f", level), collapse = ", "))
stopifnot(abs(level - 0.05) < 0.02)

# 6. A replicate does not depend on the task it belongs to
x <- cells[cells$cell == "cross_three9_normal_500", ]
s <- hp_population(x$model, x$scenario, x$size)
a <- lapply(1:3, function(i) hp_one_rep(x, i, s))
stopifnot(identical(a[[3]], hp_one_rep(x, 3L, s)), length(unique(vapply(a, `[[`, 0, "max_r"))) == 3L)
say("6. Replicates: ok")
