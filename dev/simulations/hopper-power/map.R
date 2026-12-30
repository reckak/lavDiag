# Asymptotic power map of the study in README.md: normal data, no datasets and no refitting.
#
# Usage, from the repository root, one R process per model and scenario (no arguments: prints the
# list of tasks "<model> <scenario>"; "merge": writes <results-dir>/map.csv from the parts):
#   Rscript dev/simulations/hopper-power/map.R <model> <scenario> <results-dir>
#   Rscript dev/simulations/hopper-power/map.R merge <results-dir>
#
# The misspecified model is fitted to the population covariance matrix. This gives the residual
# correlations mu of the population and their normal-theory covariance matrix V for N = 500 at the
# fitted model. Observed residuals are drawn from N(mu, V) and the reference from N(0, V), i.e. the
# misspecification changes the mean and not the covariance matrix, as under a local alternative.
# The power of a test is the share of 5000 observed vectors above the 95 % limit of the reference
# (9999 vectors). `holm` uses the limit qnorm(1 - .05 / (2 m)) for the largest |z|, `chisq` the
# noncentral chi-square distribution with N * (twice the minimum of lavaan's `fmin`).
#
# Columns: max_r, srmr, rmsea describe the population (max_r and srmr: residual correlations of the
# pairs); n_eff = (sum mu^2)^2 / sum mu^4, the effective number of pairs that share the misfit;
# env3 to env30 are envelopes of the 3 to 30 largest residuals, `max` that of the largest.

source("dev/simulations/hopper-power/common.R")

map_n <- 500L
map_sizes <- list(
  one10 = list(single = c(.05, .06, .07, .08, .10, .12), factor = c(.96, .94, .92, .90, .88),
               method = c(.15, .20, .225, .25, .30, .35)),
  three9 = list(single = c(.06, .08, .10, .12, .15), cross = c(.08, .10, .12, .15, .20),
                method = c(.20, .25, .27, .30, .35)),
  three30 = list(single = c(.08, .10, .13, .15, .18), cross = c(.06, .08, .09, .10, .12),
                 factor = c(.95, .90, .85, .80, .75), method = c(.20, .23, .26, .30, .35))
)
map_k <- c(3L, 5L, 10L, 15L, 30L)

map_one <- function(model, scenario, size, draws = 9999L, reps = 5000L) {
  sigma <- hp_population(model, scenario, size)
  fit <- lavaan::cfa(hp_syntax(model), sample.cov = sigma, sample.nobs = map_n,
                     sample.cov.rescale = FALSE, correlation = FALSE, baseline = FALSE)
  acov <- .resid_cor_acov(fit, "model")
  tab  <- resid_cor(fit)
  mu   <- tab$cor[match(acov$pairs$pair, tab$pair)]
  m    <- length(mu)
  gen  <- function(n) tcrossprod(matrix(stats::rnorm(n * ncol(acov$B)), n), acov$B)
  R0 <- abs(gen(draws))
  R1 <- abs(gen(reps) + rep(mu, each = reps))
  k  <- max(map_k)
  C0 <- hp_top(R0, k)
  C1 <- hp_top(R1, k)
  # number of curves of the reference that are more extreme than the limit allows
  limit <- function(x) sort(x, decreasing = TRUE)[hp_alpha * (draws + 1)]
  power <- function(x1, x0) mean(x1 >= limit(x0))
  above <- function(kk) {
    u <- .global_envelope(C0[1, seq_len(kk)], C0[-1, seq_len(kk), drop = FALSE])$upper
    rowSums(C1[, seq_len(kk), drop = FALSE] > rep(u, each = reps)) > 0
  }
  env <- vapply(map_k, function(kk) mean(above(kk)), 0)
  # calibrated smaller p-value of `max` and `env15`: the limits of both tests are lowered to the
  # level at which one of the two rejects 5 % of the reference
  n_max <- rank(-C0[, 1], ties.method = "min")
  n_env <- hp_erl(C0[, 1:15]) + 1
  crit  <- sort(pmin(n_max, n_env))[hp_alpha * draws]
  u15   <- apply(C0[n_env > crit, 1:15], 2L, max)
  u1    <- sort(C0[, 1], decreasing = TRUE)[crit]
  minp  <- mean(C1[, 1] >= u1 | rowSums(C1[, 1:15] > rep(u15, each = reps)) > 0)
  z0  <- do.call(pmax, lapply(seq_len(m), function(j) R0[, j] / acov$se[j]))
  z1  <- do.call(pmax, lapply(seq_len(m), function(j) R1[, j] / acov$se[j]))
  fm  <- lavaan::fitMeasures(fit, c("fmin", "df"))
  ncp <- 2 * map_n * fm[["fmin"]]
  data.frame(
    model = model, scenario = scenario, size = size, in_study = size == hp_sizes[[model]][[scenario]],
    max_r = max(abs(mu)), srmr = sqrt(mean(mu^2)), rmsea = sqrt(ncp / map_n / fm[["df"]]),
    n_eff = sum(mu^2)^2 / sum(mu^4), max = power(C1[, 1], C0[, 1]),
    as.list(stats::setNames(env, paste0("env", map_k))), minp = minp,
    srmr_test = power(rowSums(R1^2), rowSums(R0^2)), maxz = power(z1, z0),
    holm = mean(z1 > stats::qnorm(1 - hp_alpha / (2 * m))),
    chisq = stats::pchisq(stats::qchisq(1 - hp_alpha, fm[["df"]]), fm[["df"]], ncp, lower.tail = FALSE)
  )
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0L) {
  for (m in names(map_sizes)) writeLines(paste(m, names(map_sizes[[m]])))
} else if (args[1] == "merge") {
  files <- list.files(args[2], "^map_part_.*[.]csv$", full.names = TRUE)
  tab <- do.call(rbind, lapply(files, utils::read.csv))
  tab <- tab[order(match(tab$model, names(map_sizes)), match(tab$scenario, c("single", "cross", "factor", "method"))), ]
  num <- vapply(tab, is.double, NA)
  tab[num] <- lapply(tab[num], signif, 4)
  utils::write.csv(tab, file.path(args[2], "map.csv"), row.names = FALSE)
  unlink(files)
  options(width = 220)
  print(tab, row.names = FALSE, digits = 3)
} else {
  pkgload::load_all(".", quiet = TRUE)
  dir.create(args[3], showWarnings = FALSE, recursive = TRUE)
  set.seed(3000000L + 100L * match(args[1], names(map_sizes)) + match(args[2], c("single", "cross", "factor", "method")))
  tab <- do.call(rbind, lapply(map_sizes[[args[1]]][[args[2]]], function(s) map_one(args[1], args[2], s)))
  utils::write.csv(tab, file.path(args[3], sprintf("map_part_%s_%s.csv", args[1], args[2])), row.names = FALSE)
}
