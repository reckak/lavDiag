# Checks of the code in common.R; runs in less than a minute, writes nothing, stops at the first failure.
#
#   Rscript dev/simulations/item-fit-statistics/check.R
#
# Needs lavaan and starts up to 3 worker processes.

source(file.path("dev", "simulations", "item-fit-statistics", "common.R"))

check <- function(what, a, b, tolerance = 1e-8) {
  d <- max(abs(a - b))
  if (!is.finite(d) || d > tolerance) stop(what, ": largest difference ", format(d), call. = FALSE)
  cat(sprintf("ok  %-92s %.1e\n", what, d))
}
cells <- fs_cells()
cell_of <- function(id, N = NULL) {
  cell <- cells[cells$id == id, ]
  if (!is.null(N)) cell$N <- N
  cell
}

# Cells and seeds ---------------------------------------------------------------------

check("cells of part 1 and 2", table(cells$part), c(30, 102), 0)
seeds <- unlist(lapply(seq_len(nrow(cells)), function(i) {
  n <- fs_conds(cells[i, ])
  unlist(lapply(names(n), function(k) fs_seed(cells[i, ], k, seq_len(n[[k]]))))
}))
if (anyDuplicated(seeds) || anyNA(seeds) || max(seeds) >= 2^31) stop("The seeds are not unique.", call. = FALSE)
cat("ok ", length(seeds), "different seeds, the largest is", max(seeds), "\n")

# Data --------------------------------------------------------------------------------

f <- function(x) sin(4 * x) - 4 * exp(-8) * x
sd_wave <- sqrt(stats::integrate(function(x) f(x)^2 * stats::dnorm(x), -10, 10, subdivisions = 1000L)$value)
check("SD of the wave without its linear part", FS_WAVE_SD, sd_wave)
check("Hermite polynomials are orthonormal", crossprod(cbind(1, FS_X, FS_H) * sqrt(FS_PHI)), diag(5L), 1e-3)
set.seed(1)
big  <- cell_of("p1_one04_cont_N1000", 4e5)
l    <- fi_structure("one04")$lambda
a2   <- FI_SIZES["cont", "quadratic"] * l[4L]^2
last <- c(correct = 1, quadratic = 1, cubic = 1 + a2, wave = 1 + 4 * a2, twobad = 1, skewf1 = 1, skewf2 = 1, corerr = 1,
          t5err = 1, skewerr = 1, skewquad = NA)  # Var of the last item; for the wave plus its small linear part
# With the skewed factor (skewness 1, kurtosis 4.5) the linear and the quadratic part correlate
share <- FI_SIZES["cont", "quadratic"]
last[["skewquad"]] <- 1 + l[4L]^2 * (share * (3.5 / 2 - 1) + 2 * sqrt(share * (1 - share) / 2))
for (k in names(last)) {
  y <- as.matrix(fs_generate(big, k))
  check(paste("data,", k, "- variance of the last item, covariance of items 1 and 2"),
        c(stats::var(y[, 4L]), stats::cov(y)[1L, 2L]),
        c(last[[k]], l[1L] * l[2L] + if (k == "corerr") 0.3 * sqrt((1 - l[1L]^2) * (1 - l[2L]^2)) else 0), 0.02)
}

# Statistics against plain loops ------------------------------------------------------

# The definitions of README.md, one case and one node after the other
by_loops <- function(par, y, type) {
  N <- nrow(y)
  J <- ncol(y)
  Q <- length(FS_X)
  prob <- function(j, x) {
    a <- c(-Inf, (par$tau[[j]] - par$lambda[j] * x) / sqrt(par$theta[j]), Inf)
    diff(stats::pnorm(a))
  }
  log_p <- function(j, y, x) {
    if (is.null(par$tau)) return(stats::dnorm(y, par$nu[j] + par$lambda[j] * x, sqrt(par$theta[j]), log = TRUE))
    log(prob(j, x)[y])
  }
  mean_var <- function(j, x) {
    if (is.null(par$tau)) return(c(par$nu[j] + par$lambda[j] * x, par$theta[j]))
    p <- prob(j, x)
    m <- sum(seq_along(p) * p)
    c(m, sum((seq_along(p) - m)^2 * p))
  }
  # Derivative of the log-probability with respect to a shift of the latent response, as a difference quotient
  g <- function(j, y, x) {
    shifted <- function(d) {
      if (is.null(par$tau)) stats::dnorm(y - d, par$nu[j] + par$lambda[j] * x, sqrt(par$theta[j]), log = TRUE) else {
        a <- c(-Inf, (par$tau[[j]] - d - par$lambda[j] * x) / sqrt(par$theta[j]), Inf)
        log(stats::pnorm(a[y + 1L]) - stats::pnorm(a[y]))
      }
    }
    (shifted(1e-4) - shifted(-1e-4)) / 2e-4
  }
  h <- list(function(x) (x^2 - 1) / sqrt(2), function(x) (x^3 - 3 * x) / sqrt(6),
            function(x) (x^4 - 6 * x^2 + 3) / sqrt(24), function(x) min(x, fs_size(type, "ceiling")),
            function(x) sin(4 * x))
  w <- matrix(0, N, Q)
  for (i in seq_len(N)) {
    for (q in seq_len(Q)) {
      lp <- stats::dnorm(FS_X[q], log = TRUE)
      for (j in seq_len(J)) lp <- lp + log_p(j, y[i, j], FS_X[q])
      w[i, q] <- exp(lp)
    }
    w[i, ] <- w[i, ] / sum(w[i, ])
  }
  # Share of a node in bin b of B, by its position in the interval
  share <- function(q, b, B) {
    lo <- max(FS_X[q] - 0.05, stats::qnorm((b - 1) / B))
    hi <- min(FS_X[q] + 0.05, stats::qnorm(b / B))
    max(hi - lo, 0) / 0.1
  }
  out <- NULL
  for (j in seq_len(J)) {
    D <- M <- V <- numeric(Q)
    u <- numeric(5L)
    for (q in seq_len(Q)) {
      mv <- mean_var(j, FS_X[q])
      for (i in seq_len(N)) {
        M[q] <- M[q] + w[i, q]
        D[q] <- D[q] + w[i, q] * (y[i, j] - mv[1L])
        # Below this weight the probability itself, not only the difference quotient, has few digits
        if (w[i, q] > 1e-12) {
          for (k in 1:5) u[k] <- u[k] + w[i, q] * h[[k]](FS_X[q]) * g(j, y[i, j], FS_X[q]) / sqrt(N)
        }
      }
      V[q] <- M[q] * mv[2L]
    }
    chi <- 0
    for (b in 1:10) {
      s   <- vapply(seq_len(Q), share, 0, b = b, B = 10)
      chi <- chi + sum(D * s)^2 / sum(V * s)
    }
    cvm <- 0
    for (q in seq_len(Q)) cvm <- cvm + FS_PHI[q] * (sum(D[seq_len(q)]) / sqrt(N))^2
    r <- vapply(1:20, function(b) {
      s <- vapply(seq_len(Q), share, 0, b = b, B = 20)
      sum(D * s) / sum(M * s)
    }, 0)
    out <- rbind(out, c(chi, sqrt(sum(FS_PHI * (D / M)^2)), cvm, u, r))
  }
  list(x = out, l = vapply(2:3, function(k) sum(vapply(FS_X, h[[k]], 0) * colSums(w)), 0) / sqrt(N))
}
for (type in c("cont", "ord5s")) {
  set.seed(2)
  cell <- cell_of(paste0("p1_one04_", type, "_N300"), 120L)
  y    <- as.matrix(fs_generate(cell, "quadratic"))
  # Rough parameters near the true ones: a fit is not needed, and 120 cases may lack a category
  s   <- fi_structure("one04")
  par <- list(nu = c(0, 0.1, -0.1, 0), lambda = s$lambda, theta = 1 - s$lambda^2,
              tau = if (type != "cont") rep(list(fi_thresholds(type)), 4L))
  slow <- by_loops(par, y, type)
  fast <- fs_stats(par, y, type)
  k <- setdiff(FS_RAW, c("pv5", "pv30"))
  check(paste0(type, ": chi_post, rmsd_post, cvm_post, u, d and r are those of plain loops"), fast$x[, k], slow$x, 1e-5)
  check(paste0(type, ": l3 and l4"), fast$l, slow$l, 1e-8)
}

# Derivative of the log-probability ---------------------------------------------------

par <- list(lambda = 0.7, theta = 0.4, tau = list(c(-0.8, 0.1, 1.3)))
x   <- seq(-3, 3, by = 0.5)
moved <- function(d) log(fs_item(list(lambda = par$lambda, theta = par$theta, tau = list(par$tau[[1L]] - d)), 1L, x)$p)
check("g is the derivative of log p, ordinal", fs_item(par, 1L, x)$g, (moved(1e-5) - moved(-1e-5)) / 2e-5, 1e-6)
item  <- fs_item(par, 1L, x)
short <- fs_item(par, 1L, x, full = FALSE)
check("short form of mean and variance of an ordinal item", c(item$mu, item$v), c(short$mu, short$v))

# Fitted models -----------------------------------------------------------------------

cell <- cell_of("p1_one06_cont_N1000")
set.seed(3)
data <- fs_generate(cell, "quadratic")
fit  <- fi_try_fit(data, cell, lean = TRUE)$fit
par  <- fs_par(fi_params(fit))
y    <- as.matrix(data)
w    <- fs_posterior(par, y, NULL)
check("posterior means are the regression factor scores of lavaan", drop(crossprod(w, FS_X)),
      drop(lavaan::lavPredict(fit, method = "regression")), 1e-6)   # the nodes end at 6
D <- w %*% y - rowSums(w) * vapply(1:6, function(j) fs_item(par, j, FS_X)$mu, FS_X)
check("score of a linear shift is 0 at the ML estimates, per case", colSums(D * FS_X) / par$theta / cell$N, numeric(6L),
      1e-4)

# Draws: the mean and variance of many draws are those of the posterior
draws <- do.call(cbind, lapply(1:100, function(i) fs_draw(w)))
m     <- drop(crossprod(w, FS_X))
v     <- drop(crossprod(w, FS_X^2)) - m^2 + 0.1^2 / 12
check("draws: standardized means have mean 0", mean((rowMeans(draws) - m) / sqrt(v / 3000)), 0, 0.15)
check("draws: variances", mean(apply(draws, 1L, stats::var) / v), 1, 0.01)

# All items have the same order of cases, that of eta; Q1 against its definition in binned_stat.R
cell <- cell_of("p1_one06_ord5_N300")
data <- fs_generate(cell, "wave")
raw  <- fs_fit(data, cell)$raw
par  <- fs_par(raw)
y    <- as.matrix(data)
eta  <- fs_draw(fs_posterior(par, y, lapply(1:6, function(j) fs_item(par, j, FS_X))))
q1   <- vapply(1:3, function(d) vapply(1:6, function(j) {
  item <- fs_item(par, j, eta[, d])
  item_bin_stat(y[, j] - item$mu, item$mu, 10, "bins", item$v)$q1
}, 0), numeric(6L))
check("Q1 is that of item_bin_stat() with the cases ordered by E(y | eta)", fs_q1(par, y, eta)[, 1:3], q1)

# S-X2: expected counts by adding up all response patterns. The groups of scores are written out per number of
# categories: with 4 items of 3 categories the scores 1 and 2 are one group, and so are 6 and 7
sx2_patterns <- function(par, y, groups) {
  K    <- length(par$tau[[1L]]) + 1L
  x    <- (-50:50) / 10
  all  <- as.matrix(expand.grid(rep(list(seq_len(K)), ncol(y))))
  p    <- lapply(seq_len(ncol(y)), function(j) fs_item(par, j, x)$p)
  prob <- apply(all, 1L, function(v) {
    sum(stats::dnorm(x) * Reduce(`*`, lapply(seq_along(v), function(j) p[[j]][, v[j]])))
  })
  t(vapply(seq_len(ncol(y)), function(j) {
    tables <- lapply(groups, function(scores) {
      o <- e <- numeric(K)
      for (s in scores) {
        in_s <- rowSums(all - 1) == s
        own  <- vapply(seq_len(K), function(k) sum(prob[in_s & all[, j] == k]), 0) / sum(prob[in_s])
        rows <- rowSums(y - 1) == s
        o <- o + tabulate(y[rows, j], K)
        e <- e + sum(rows) * own
      }
      if (K == 2L) list(o = o, e = e) else fs_pool(o, e)
    })
    e <- unlist(lapply(tables, `[[`, "e"))
    if (K == 2L && any(e < 1)) stop("Scores would have to be merged in this dataset.", call. = FALSE)
    c(sum((unlist(lapply(tables, `[[`, "o")) - e)^2 / e), length(e) - length(tables) - K)
  }, numeric(2L)))
}
for (type in c("ord", "ord5", "ord2s")) {
  cell <- cell_of(paste0("p1_one04_", type, "_N1000"))
  data <- fs_generate(cell, "correct")
  par  <- fs_par(fs_fit(data, cell)$raw)
  groups <- switch(type, ord = list(1:2, 3, 4, 5, 6:7), ord5 = c(list(1:4), as.list(5:11), list(12:15)),
                   ord2s = list(1, 2, 3))
  check(paste0("S-X2 and its df from all response patterns, ", type), fs_sx2(par, as.matrix(data))[, c("stat", "df")],
        sx2_patterns(par, as.matrix(data), groups))
}
# By hand: the first row takes the second one, the last one takes the two before it, the fourth is large enough
merged <- fs_merge_scores(cbind(1:7, 0), cbind(c(5, 5, 5, 5, 0.5, 0.4, 0.2), c(0.4, 0.8, 3, 4, 5, 5, 5)))
check("scores with small expected counts are merged, two categories", unlist(merged),
      c(3, 3, 4, 18, 0, 0, 0, 0, 10, 5, 5, 1.1, 1.2, 3, 4, 15))
check("categories with small expected counts are merged",
      unlist(fs_pool(c(1, 2, 3, 4), c(0.2, 0.7, 5, 1.5))), c(6, 4, 5.9, 1.5))

# Quadratic forms and adjustment ------------------------------------------------------

set.seed(4)
l <- matrix(stats::rnorm(200), 100)
u <- matrix(stats::rnorm(300), 100) + l %*% matrix(1:6 / 5, 2L)
r <- matrix(stats::rnorm(2000), 100) + l[, 1L]
s <- fs_forms(u, l, r)
check("S234 is a Mahalanobis distance", s[, "S234"], stats::mahalanobis(u, colMeans(u), stats::cov(u)))
h <- stats::hatvalues(stats::lm(u[, 1L] ~ l))
e <- stats::residuals(stats::lm(u[, 1:2] ~ l))
check("S23a uses the residuals of a regression on l3 and l4", s[, "S23a"],
      stats::mahalanobis(e, 0, stats::cov(e)) / (1 - h))
e <- stats::residuals(stats::lm(r ~ l)) + rep(colMeans(r), each = 100)
check("rmsd_a", s[, "rmsd_a"], sqrt(rowMeans(e^2) / (1 - h)))

# A row outside the regression: prediction error of lm()
fit <- stats::lm(y ~ x, data.frame(y = u[-1L, 1L], x = l[-1L, 1L]))
new <- stats::predict(fit, data.frame(x = l[1L, 1L]), se.fit = TRUE)
check("S2a of a dataset outside the reference", fs_forms(u, l, r, 2:100)[1L, "S2a"],
      (u[1L, 1L] - new$fit)^2 / (stats::var(stats::residuals(fit)) * (1 + (new$se.fit / new$residual.scale)^2)))

# Leaving every dataset out: e' W^-1 e / (1 + x' (X'X)^-1 x), e = prediction error of a regression on the others,
# W = their residual sums of squares and products. With s = statistic / (n - 1), this is s / (1 - s), hence the same
# ranking. The first dataset has a far l, as the observed one if the factor is skewed.
l[1L, ] <- l[1L, ] + 8
s <- fs_forms(u, l, r)
left_out <- function(u, l) {
  vapply(seq_len(nrow(u)), function(i) {
    X <- cbind(1, l)[-i, , drop = FALSE]
    x <- c(1, l[i, ])
    B <- solve(crossprod(X), crossprod(X, u[-i, , drop = FALSE]))
    W <- crossprod(u[-i, , drop = FALSE] - X %*% B)
    e <- u[i, ] - drop(x %*% B)
    drop(e %*% solve(W, e)) / (1 + drop(x %*% solve(crossprod(X), x)))
  }, 0)
}
for (k in c("S2a", "S23a")) {
  q <- if (k == "S2a") left_out(u[, 1L, drop = FALSE], l[, 1L, drop = FALSE]) else left_out(u[, 1:2], l)
  check(paste(k, "with a far l: ranking of the datasets as when each is left out"), rank(s[, k]), rank(q), 0)
  check(paste(k, "with a far l: values"), s[, k] / 99 / (1 - s[, k] / 99), q)
}

# Largest standardized deviation: plain loops, rows 1 to 90 as reference, and one interval that does not vary
largest <- function(r, l, null) {
  t(vapply(seq_len(nrow(r)), function(i) {
    plain <- adjusted <- 0
    x0 <- cbind(1, l[null, ])
    h  <- drop(c(1, l[i, ]) %*% solve(crossprod(x0), c(1, l[i, ])))
    for (b in seq_len(ncol(r))) {
      r0 <- r[null, b]
      if (stats::sd(r0) == 0) next
      plain <- max(plain, abs(r[i, b] - mean(r0)) / stats::sd(r0))
      reg <- stats::lm.fit(x0, r0)
      e   <- r[i, b] - sum(c(1, l[i, ]) * reg$coefficients)
      adjusted <- max(adjusted, abs(e) / stats::sd(reg$residuals) / sqrt(if (i %in% null) 1 - h else 1 + h))
    }
    c(plain, adjusted)
  }, numeric(2L)))
}
flat <- r
flat[, 7L] <- 0.1
check("max20 and max20_a are those of plain loops", fs_max(flat, l, 1:90), largest(flat, l, 1:90))
# Row i as the only one outside the reference; l is still far in the first dataset
left <- t(vapply(1:100, function(i) fs_max(r, l, setdiff(1:100, i))[i, ], numeric(2L)))
for (k in FS_UNPLANNED) {
  check(paste(k, "with a far l: ranking of the datasets as when each is left out"), rank(fs_max(r, l)[, k]),
        rank(left[, k]), 0)
}

# Workers -----------------------------------------------------------------------------

cell  <- cell_of("p1_one04_ord_N300")
strip <- function(x) lapply(x, function(d) d[names(d) != "sec"])
run   <- function(workers) {
  cl <- fs_cluster(workers)
  on.exit(parallel::stopCluster(cl))
  strip(parallel::clusterApplyLB(cl, 1:6, function(i, cell) fs_dataset(cell, "skewf1", i), cell = cell))
}
one <- run(1L)
if (!identical(one, run(3L)) || !identical(one[[5L]], strip(list(fs_dataset(cell, "skewf1", 5L)))[[1L]])) {
  stop("The results depend on the workers.", call. = FALSE)
}
if (!all(vapply(one, `[[`, "", "status") == "ok")) stop("A dataset was not analysed.", call. = FALSE)
cat("ok  the same results with 1 and 3 workers and in this process\n")
