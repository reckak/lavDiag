# Checks of the code in quick.R and sizes.R; runs in less than a minute, writes nothing, stops at the first failure.
#
#   Rscript dev/simulations/item-fit-confirm/check.R
#
# Needs lavaan, one process.

source(file.path("dev", "simulations", "item-fit-confirm", "sizes.R"))     # sources quick.R

check <- function(what, a, b, tolerance = 1e-8) {
  d <- max(abs(a - b))
  if (!is.finite(d) || d > tolerance) stop(what, ": largest difference ", format(d), call. = FALSE)
  cat(sprintf("ok  %-100s %.1e\n", what, d))
}
cells   <- fs_cells()
cell_of <- function(design) cells[cells$part == 1L & cells$design == design, ]

# Rough parameters near the true ones, in the form of fi_params(); different for every item
raw_of <- function(type, J = 4L) {
  l <- seq(0.5, 0.8, length.out = J)
  ov <- paste0("y", seq_len(J))
  list(ov = ov, lv = "f1", lambda = matrix(l, J, 1L, dimnames = list(ov, "f1")),
       nu = (seq_len(J) - 2) / 10 * (type == "cont"),
       theta = diag(1.1 - l^2), tau = if (type != "cont") lapply(seq_len(J), function(j) fi_thresholds(type) + j / 20),
       alpha = 0, phi = matrix(1))
}
with_gaps <- function(y, share = 0.3) {
  y[stats::runif(length(y)) < share] <- NA
  y
}

# Log-likelihood of every case, item by item and node by node, and contributions in plain loops -----------------

log_p <- function(par, j, y, x) {
  if (is.null(par$tau)) return(stats::dnorm(y, par$nu[j] + par$lambda[j] * x, sqrt(par$theta[j]), log = TRUE))
  a <- c(-Inf, (par$tau[[j]] - par$lambda[j] * x) / sqrt(par$theta[j]), Inf)
  log(stats::pnorm(a[y + 1L]) - stats::pnorm(a[y]))
}
joint <- function(par, y, prior = FS_PHI) {       # cases x nodes
  t(apply(y, 1L, function(v) vapply(seq_along(FS_X), function(q) {
    log_q <- 0
    for (j in which(!is.na(v))) log_q <- log_q + log_p(par, j, v[[j]], FS_X[q])
    prior[q] * exp(log_q)
  }, 0)))
}
log_lik <- function(par, y, prior = FS_PHI) log(rowSums(joint(par, y, prior)))

derivative <- function(f, h = 1e-5) (f(h) - f(-h)) / (2 * h)
scores_numeric <- function(par, y) {
  out  <- NULL
  move <- function(what, j, k = 1L) derivative(function(h) {
    if (what == "tau") par$tau[[j]][k] <- par$tau[[j]][k] + h else par[[what]][j] <- par[[what]][j] + h
    log_lik(par, y)
  })
  for (j in seq_len(ncol(y))) {
    out <- cbind(out, if (is.null(par$tau)) cbind(move("nu", j), move("lambda", j), move("theta", j)) else {
      cbind(vapply(seq_along(par$tau[[j]]), function(k) move("tau", j, k), numeric(nrow(y))), move("lambda", j))
    })
  }
  out
}
contrib_loops <- function(par, y) {
  w <- joint(par, y)
  w <- w / rowSums(w)
  d <- matrix(0, nrow(y), ncol(y) * 20L)
  for (i in seq_len(nrow(y))) for (j in which(!is.na(y[i, ]))) for (q in seq_along(FS_X)) for (b in 1:20) {
    mu <- if (is.null(par$tau)) par$nu[j] + par$lambda[j] * FS_X[q] else {
      K <- length(par$tau[[j]]) + 1L
      sum(seq_len(K) * exp(vapply(seq_len(K), function(k) log_p(par, j, k, FS_X[q]), 0)))
    }
    lo <- max(FS_X[q] - 0.05, stats::qnorm((b - 1) / 20))
    hi <- min(FS_X[q] + 0.05, stats::qnorm(b / 20))
    at <- (j - 1L) * 20L + b
    d[i, at] <- d[i, at] + w[i, q] * max(hi - lo, 0) / 0.1 * (y[[i, j]] - mu)
  }
  d
}

set.seed(1)
for (type in c("cont", "ord5s")) {
  raw <- raw_of(type)
  par <- fs_par(raw)
  for (gaps in c(FALSE, TRUE)) {
    y <- fi_simulate(raw, 12L)
    if (gaps) y <- with_gaps(y)
    what <- paste0(type, if (gaps) ", missing values: " else ", complete: ")
    z <- fq_contrib(par, y)
    check(paste0(what, "scores are derivatives of the log-likelihood"), z$S, scores_numeric(par, y), 1e-6)
    shape <- vapply(2:3, function(k) {
      derivative(function(h) log_lik(par, y, FS_PHI * (1 + h * FS_H[, k])))
    }, numeric(12L))
    check(paste0(what, "l3 and l4 are derivatives for the shape of the factor"), z$l, shape, 1e-6)
    check(paste0(what, "residuals in the bins are those of plain loops"), z$d[1:4, ], contrib_loops(par, y[1:4, ]),
          1e-6)
  }
}

# Missing values and equal patterns ---------------------------------------------------

without <- function(raw, j) {
  raw[c("ov", "nu", "tau")] <- lapply(raw[c("ov", "nu", "tau")], `[`, -j)
  raw$lambda <- raw$lambda[-j, , drop = FALSE]
  raw$theta  <- raw$theta[-j, -j]
  raw
}
for (type in c("cont", "ord")) {
  raw   <- raw_of(type)
  par   <- fs_par(raw)
  items <- lapply(1:4, function(j) fs_item(par, j, FS_X))
  y     <- fi_simulate(raw, 500L)
  check(paste0(type, ": without missing values, the posterior is that of fs_posterior()"),
        fq_posterior(par, y, items), fs_posterior(par, y, items))
  # An item that nobody answered: as if the model did not have it
  y[, 2L] <- NA
  z     <- fq_contrib(par, y)
  other <- fq_contrib(fs_par(without(raw, 2L)), y[, -2L])
  own   <- rep(1:4, each = 20L) == 2L
  par_2 <- rep(1:4, each = 3L) == 2L
  check(paste0(type, ": an item without answers counts nowhere"),
        cbind(z$d[, !own], z$S[, !par_2], z$l, z$d[, own], z$S[, par_2]),
        cbind(other$d, other$S, other$l, matrix(0, 500L, 23L)))
}
raw <- raw_of("ord5")
par <- fs_par(raw)
y   <- with_gaps(fi_simulate(raw, 2000L), 0.1)
one <- fq_patterns(par, y)
all <- fq_contrib(par, y)
check(paste("ord5, missing values:", length(one$n), "patterns of 2000 cases, computed once"),
      do.call(cbind, lapply(one[c("d", "S", "l")], function(z) z[one$id, ])), do.call(cbind, all))
single <- do.call(rbind, lapply(1:50, function(i) do.call(cbind, fq_contrib(par, y[i, , drop = FALSE]))))
check("ord5, missing values: every case on its own", do.call(cbind, all)[1:50, ], single)

# Projection and statistics -----------------------------------------------------------

p <- fq_project(one$d, one$S, one$n, colSums(all$d), colSums(all$S))
b <- stats::lm.fit(all$S, all$d)
check("the projection is a regression without intercept over all cases", p$sim[one$id, ], b$residuals)
check("with the same cases as observed and simulated data, both have the same sums", p$obs, colSums(b$residuals), 1e-7)

z  <- matrix(stats::rnorm(60), 3L)
v  <- stats::runif(20)
sd <- stats::runif(20)
slow <- t(apply(z, 1L, function(z) {
  chi <- cvm <- 0
  for (b in 1:10) chi <- chi + (z[2 * b - 1] + z[2 * b])^2 / (v[2 * b - 1] + v[2 * b])
  for (b in 1:20) cvm <- cvm + sum(z[1:b])^2 / 20 / 50
  c(chi, max(abs(z) / sd), cvm)
}))
check("statistics are those of plain loops", fq_stats(z, v, sd, 50), slow)
check("p-values count the reference values that are at least as large", fq_p(cbind(1:9, 9:1), c(3, 10)), c(0.8, 0.1))

# Against fs_stats() ------------------------------------------------------------------

# The chi_post of fs_stats() divides the same squared sums of residuals by variances with the posterior mass M_q instead
# of N phi_q. So the two statistics differ, but with its variances ours must give its value: for ML fits with the
# projected sums, because the sums of the scores are 0, and for WLSMV fits with the sums before the projection.
for (type in c("cont", "ord")) {
  cell <- cell_of(paste0("one06_", type, "_N1000"))
  set.seed(2)
  data <- fs_generate(cell, "quadratic")
  raw  <- fs_fit(data, cell)$raw
  par  <- fs_par(raw)
  y    <- as.matrix(data)
  obs  <- lapply(fq_contrib(par, y), colSums)
  sim  <- fq_patterns(par, fi_simulate(raw, 10000L))
  D    <- fq_project(sim$d, sim$S, sim$n, obs$d, obs$S)$obs
  items <- lapply(1:6, function(j) fs_item(par, j, FS_X))
  mass  <- rowSums(fs_posterior(par, y, items))
  chi   <- function(D, mass) vapply(1:6, function(j) {
    fq_stats(matrix(D[(j - 1L) * 20L + 1:20], 1L), drop(crossprod(FS_S20, mass * items[[j]]$v)), rep(1, 20L), 1000)[1L]
  }, 0)
  theirs <- fs_stats(par, y, type)$x[, "chi_post"]
  check(paste0(type, ": chi_post is that of fs_stats() with its variances, before the projection"),
        chi(obs$d, mass), theirs)
  set.seed(3)
  ours <- fq_test(raw, y, ref = "norm", adjust = 0, n0 = 1000L)$items
  if (type == "cont") {
    check("cont: the sums of the scores are 0 at the ML estimates, per case", obs$S / 1000, 0, 1e-4)
    check("cont: the projection leaves the observed sums as they are, in standard errors",
          (D - obs$d) / sqrt(1000 * colMeans(sim$d^2)), 0, 1e-4)
    check("cont: chi_post is that of fs_stats() with its variances, after the projection", chi(D, mass) / theirs, 1,
          1e-4)
    check("cont: fq_test() reports the value with the variances of the model",
          ours$obs[ours$stat == "chi_post"] / chi(D, 1000 * FS_PHI), 1, 1e-4)
  }
}

# The purpose of the projection: with many cases, the residuals at the estimates are those at the true parameters
cell <- cell_of("one04_cont_N1000")
cell$N <- 50000L
set.seed(4)
data <- fs_generate(cell, "correct")
l    <- fi_structure("one04")$lambda
true <- list(nu = numeric(4L), lambda = l, theta = 1 - l^2, tau = NULL)
at   <- lapply(list(true = true, estimate = fs_par(fs_fit(data, cell)$raw)), function(par) {
  obs <- lapply(fq_contrib(par, as.matrix(data)), colSums)
  sim <- fq_contrib(par, as.matrix(fs_generate(cell, "correct")))
  n   <- rep(1, cell$N)
  sd  <- sqrt(cell$N * colMeans(sim$d^2))
  list(before = obs$d / sd, after = fq_project(sim$d, sim$S, n, obs$d, obs$S)$obs / sd)
})
change <- lapply(c(before = "before", after = "after"), function(k) max(abs(at$true[[k]] - at$estimate[[k]])))
if (change$before < 0.5) stop("The estimates are too close to the true parameters for this check.", call. = FALSE)
check(sprintf("true parameters or estimates: residuals differ by up to %.2f standard errors, projected ones less",
              change$before), change$after, 0, 0.1)

# Several factors ---------------------------------------------------------------------

# Items 1, 3, 5, 7 belong to factor 1 and the others to factor 2; factor 1 is computed first, hence with the same
# random numbers as the model with this factor only
for (type in c("cont", "ord")) {
  raw  <- raw_of(type)
  both <- list(ov = paste0("y", 1:8), lv = c("f1", "f2"), lambda = matrix(0, 8L, 2L), nu = rep(raw$nu, each = 2L),
               theta = diag(rep(diag(raw$theta), each = 2L)), tau = if (type != "cont") rep(raw$tau, each = 2L),
               alpha = c(0, 0), phi = matrix(c(1, 0.5, 0.5, 1), 2L))
  both$lambda[cbind(1:8, rep(1:2, 4L))] <- rep(raw$lambda, each = 2L)
  set.seed(5)
  y <- with_gaps(fi_simulate(both, 300L), 0.1)
  run <- function(raw, y) {
    set.seed(6)
    fq_test(raw, y, R = 19L, draws = 200L, n0 = 2000L)
  }
  two <- run(both, y)
  one <- run(raw, y[, c(1L, 3L, 5L, 7L)])
  mine <- two$items[two$items$item %% 2L == 1L, ]
  check(paste0(type, ": a factor of a larger model gives the same as a model with this factor only"),
        c(as.matrix(mine[c("obs", "norm", "sim")]), two$factor$p[1:2], (mine$item + 1) / 2),
        c(as.matrix(one$items[c("obs", "norm", "sim")]), one$factor$p, one$items$item), 0)
}

# Moments of the mixture for a skewed factor: E d^3 = m^3 + 3 m s^2 and E d^4 = m^4 + 6 m^2 s^2 + 3 s^4 in a component
# with the distance m from the mean of the mixture and the SD s
with(FQ_MIX, {
  avg <- function(z) sum(share * z)
  m <- mean - avg(mean)
  v <- avg(m^2 + sd^2)
  check("mixture: mean, SD, skewness and kurtosis",
        c(avg(mean), sqrt(v), avg(m^3 + 3 * m * sd^2) / v^1.5, avg(m^4 + 6 * m^2 * sd^2 + 3 * sd^4) / v^2),
        c(-0.0012, 0.9987, 1.567, 6.531), 6e-4)
})

# Sizes of misfits --------------------------------------------------------------------

# Continuous items, closed forms: the polynomials and the wave without its linear part are orthogonal to 1 and x
a     <- c(0.1, 0.4)
slope <- 4 * exp(-8)                              # regression of sin(4x) on x
wave  <- a * FS_WAVE_SD / sqrt((0.6 + a * slope)^2 + (a * FS_WAVE_SD)^2 + 1 - 0.6^2)
size_of <- function(kind) vapply(a, function(a) fq_size(fq_curve(kind, a, 0.6), 0.6), 0)
check("size, continuous: quadratic and S-shaped curves", c(size_of("quadratic"), size_of("scurve")),
      rep(a / sqrt(1 + a^2), 2L), 1e-5)
check("size, continuous: wave", size_of("wave"), wave, 1e-5)

# Ordinal items: a fit to a large sample with the known factor, glm() for two categories, otherwise optim()
size_sample <- function(f, l, tau, N) {
  K  <- length(tau) + 1L
  x  <- stats::rnorm(N)
  s  <- sqrt(1 - l^2)
  y  <- findInterval(f(x) + s * stats::rnorm(N), tau) + 1
  Ey <- function(z, tau) 1 + rowSums(stats::pnorm(outer(z, tau, `-`)))
  if (K == 2L) {
    # Far cases have fitted probabilities of almost 0 or 1, of which glm() warns
    b <- stats::coef(suppressWarnings(stats::glm(y - 1 ~ x, family = stats::binomial("probit"))))
    near <- Ey(b[[2L]] * x, -b[[1L]])
  } else {
    nll <- function(q) {
      cut <- c(-Inf, cumsum(c(q[2L], exp(q[-(1:2)]))), Inf)
      -mean(log(pmax(stats::pnorm(cut[y + 1L] - q[1L] * x) - stats::pnorm(cut[y] - q[1L] * x), 1e-20)))
    }
    q <- stats::optim(c(l / s, tau[1L] / s, log(diff(tau) / s)), nll, method = "BFGS")$par
    near <- Ey(q[1L] * x, cumsum(c(q[2L], exp(q[-(1:2)]))))
  }
  sqrt(mean((Ey(f(x) / s, tau / s) - near)^2) / stats::var(y))
}
set.seed(7)
for (type in c("ord2s", "ord", "ord5")) for (kind in c("quadratic", "ceiling", "wave")) {
  e   <- fq_earlier(kind, type)
  tau <- fi_thresholds(type)
  check(paste0("size, ", type, ", ", kind, ": against a fit to a large sample with the known factor"),
        fq_size(e$f, e$l, tau), size_sample(e$f, e$l, tau, 1e5), 0.005)
}
tau <- fi_thresholds("ord") + 0.5
a   <- fq_amplitude("ceiling", 0.1, 0.5, tau)
check("the amplitude gives the wanted size", fq_size(fq_curve("ceiling", a, 0.5), 0.5, tau), 0.1, 1e-6)
if (!is.na(fq_amplitude("ceiling", 0.5, 0.5))) stop("A ceiling cannot have the size .5.", call. = FALSE)

# The curves of ../item-fit-statistics/: with the same random numbers, the last item is that of its generator
for (type in c("cont", "ord5s")) for (kind in c("quadratic", "ceiling", "cubic", "wave")) {
  cell <- cell_of(paste0("one04_", type, "_N300"))
  set.seed(8)
  y <- fs_generate(cell, kind)$y4
  set.seed(8)
  x <- stats::rnorm(300L)
  e <- fq_earlier(kind, type)
  mine <- e$f(x) + sqrt(1 - e$l^2) * matrix(stats::rnorm(1200L), 300L)[, 4L]
  if (type != "cont") mine <- findInterval(mine, fi_thresholds(type)) + 1
  check(paste0("curve of the earlier study, ", type, ", ", kind, ": the data of fs_generate()"), mine, y)
}
