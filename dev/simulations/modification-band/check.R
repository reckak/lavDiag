# Checks of the code of the study "reference band or Holm's correction for modification indices"
# (README.md in this directory). Takes about a minute.
#
# Usage, from the repository root:
#   Rscript dev/simulations/modification-band/check.R
# Prints one line per check and ends with an error if one of them fails. The seeds are above 3e6
# and therefore not among those of the study or of pilot.R.

source("dev/simulations/modification-band/common.R")
pkgload::load_all(".", quiet = TRUE)
failed <- 0L
check <- function(ok, text, ...) {
  ok <- isTRUE(ok)
  if (!ok) failed <<- failed + 1L
  cat(if (ok) "ok    " else "FAILED", sprintf(text, ...), "\n")
}
cells <- mb_cells()
estimators <- c(normal = "ML", t5 = "MLR", ord = "WLSMV")
models <- c("one6", "three9", "chain9", "five20")

# 1. Populations ---------------------------------------------------------------------------
pops <- lapply(seq_len(nrow(cells)), function(i) {
  mb_population(cells$model[i], mb_omitted_of(cells[i, ]))
})
smallest <- function(name) {
  min(vapply(pops, function(p) min(eigen(p[[name]], symmetric = TRUE)$values), 0))
}
check(smallest("sigma") > 0 && smallest("theta") > 0 && smallest("phi") > 0,
      paste0("all 48 populations are positive definite; smallest eigenvalue %.3f (items), ",
             "%.3f (residuals), %.3f (factors)"),
      smallest("sigma"), smallest("theta"), smallest("phi"))
check(max(vapply(pops, function(p) max(abs(diag(p$sigma) - 1)), 0)) < 1e-12,
      "all item variances are 1")
fit_population <- function(model, omitted) {
  lavaan::sem(mb_syntax(model), sample.cov = mb_population(model, omitted)$sigma,
              sample.nobs = 300, sample.cov.rescale = FALSE, correlation = FALSE)
}
for (model in models) {
  sigma <- mb_population(model)$sigma
  implied <- unclass(lavaan::fitted(fit_population(model, NULL))$cov)[rownames(sigma), rownames(sigma)]
  chisq <- vapply(c("one", "several"), function(s) {
    lavaan::fitMeasures(fit_population(model, mb_omitted[[s]][[model]]), "chisq")[[1]]
  }, 0)
  check(max(abs(implied - sigma)) < 1e-5 && all(chisq > 1),
        paste0("%s: the correct model reproduces the population (max. difference %.0e); chi-square ",
               "of the misspecified ones at N = 300: %.1f (one), %.1f (several)"),
        model, max(abs(implied - sigma)), chisq[1], chisq[2])
}

# 2. z^2 against lavaan::modindices() --------------------------------------------------------
joints <- list()
for (model in models) for (dist in names(estimators)) {
  d <- mb_data(mb_population(model, mb_omitted$one[[model]])$sigma, 300, dist, 3000001L)
  fit <- mb_fit(model, dist, estimators[[dist]], d)
  j  <- mb_joint(fit)
  mi <- lavaan::modindices(fit)
  o  <- match(paste(mi$lhs, mi$op, mi$rhs), j$par)
  index <- if (is.null(mi$mi.scaled)) mi$mi else mi$mi.scaled
  test <- lavaan::lavInspect(fit, "test")
  differ <- max(abs(j$z[o]^2 - index) / pmax(index, 1e-3))
  p <- mb_chisq_p(fit, estimators[[dist]])
  p_lavaan <- lavaan::fitMeasures(fit, if (dist == "normal") "pvalue" else "pvalue.scaled")[[1]]
  rank <- ncol(mb_root(j$R))
  check(setequal(paste(mi$lhs, mi$op, mi$rhs), j$par) && length(o) == nrow(mi) && differ < 1e-6 &&
          rank == test[[1]]$df && j$robust == (dist != "normal") && abs(p - p_lavaan) < 1e-12,
        "%s, %s: %d indices, largest relative difference of z^2 %.0e, rank of R %d = df",
        model, estimators[[dist]], nrow(mi), differ, rank)
  tab <- modification_indices(fit)
  joints[[paste(model, dist)]] <- mb_match(j, tab)
}

# 3. R against the correlations of z over datasets --------------------------------------------
# One factor, N = 1000. With the true correlation rho, sqrt(n - 3) (atanh(r) - atanh(rho)) is
# approximately N(0, 1), so the root mean square over the pairs should be about 1 and is larger
# if R is wrong. `reps` can be raised for a sharper check.
reps <- 250L
for (dist in c("normal", "t5")) {
  sigma <- mb_population("one6")$sigma
  runs <- lapply(seq_len(reps), function(i) {
    mb_joint(mb_fit("one6", dist, estimators[[dist]], mb_data(sigma, 1000, dist, 3100000L + i)))
  })
  Z <- t(vapply(runs, `[[`, numeric(15), "z"))
  R <- Reduce(`+`, lapply(runs, `[[`, "R")) / reps
  low <- lower.tri(R)
  e <- (atanh(stats::cor(Z)[low]) - atanh(R[low])) * sqrt(reps - 3)
  rms <- sqrt(mean(e^2))
  check(rms < 1.35 && stats::cor(stats::cor(Z)[low], R[low]) > 0.95 && abs(stats::sd(Z) - 1) < 0.05,
        paste0("R of one6, %s, against %d datasets: root mean square of the standardized ",
               "differences %.2f (expected about 1), largest %.2f, correlation of the two sets %.3f; ",
               "sd of z %.3f"),
        estimators[[dist]], reps, rms, max(abs(e)), stats::cor(stats::cor(Z)[low], R[low]),
        stats::sd(Z))
}

# 4. Tests of the maximum, curves and bands ----------------------------------------------------
# The definitions of the README, computed one parameter at a time
naive <- function(z, A) {
  z <- abs(z)
  p <- function(value, set) (1 + sum(apply(A[, set, drop = FALSE], 1, max) >= value)) / (nrow(A) + 1)
  o <- order(-z)
  first <- vapply(seq_along(o), function(l) p(z[o[l]], o[l:length(o)]), 0)
  step <- single <- numeric(length(z))
  for (i in seq_along(o)) step[o[i]] <- max(first[1:i])
  for (j in seq_along(z)) single[j] <- p(z[j], seq_along(z))
  list(single = single, step = step)
}
differ <- c(single = 0, step = 0, curves = 0)
above_single <- above_holm <- -Inf
disagree <- 0L
for (name in names(joints)) {
  x <- joints[[name]]
  B <- mb_root(x$R)
  set.seed(3200001L)
  A <- mb_abs_draws(B, mb_draws)
  p <- mb_maxt(x$z, A)
  if (ncol(A) < 100) { # the naive version is slow
    shuffled <- sample(length(x$z)) # it does its own ordering
    q <- naive(x$z[shuffled], A[, shuffled])
    differ["single"] <- max(differ["single"], abs(q$single - p$single[shuffled]))
    differ["step"]   <- max(differ["step"], abs(q$step - p$step[shuffled]))
  }
  above_single <- max(above_single, p$step - p$single)
  holm <- x$tab$p_adjusted
  above_holm <- max(above_holm, (p$step - holm) / sqrt(pmax(holm * (1 - holm), 1e-3) / mb_draws))
  # the same seed gives the curves of the package
  set.seed(3200001L)
  k <- min(15L, ncol(A))
  package <- .resid_reference_curves(B, data.frame(group = rep("1", nrow(B))), mb_draws, k,
                                     chunk = mb_draws)$curves
  differ["curves"] <- max(differ["curves"], abs(package - mb_curves(A, k)))
  set.seed(3200001L)
  res <- mb_analyse(x, 0.5, mb_omitted$one[[sub(" .*", "", name)]], mb_draws)$methods
  bands <- res[res$method %in% c("band15", "band5"), ]
  disagree <- disagree + sum(bands$reject != (bands$n_flagged > 0))
}
check(max(differ[c("single", "step")]) == 0,
      "maxt1 and maxt equal the naive computation (9 fits with 15 to 59 indices)")
check(differ[["curves"]] < 1e-12, "ordered draws equal .resid_reference_curves(), largest difference %.0e",
      differ[["curves"]])
check(above_single <= 0, "maxt <= maxt1 for all indices of 12 fits")
check(above_holm < 4, "maxt <= Holm up to Monte Carlo error: largest excess %.2f standard errors",
      above_holm)
check(disagree == 0L, "the bands have a point above the limit exactly when p <= .05 (24 bands)")
if (requireNamespace("mvtnorm", quietly = TRUE)) {
  # independent numerical integration of P(max |Z_k| >= c)
  x <- joints[["one6 normal"]]
  set.seed(3200002L)
  A <- mb_abs_draws(mb_root(x$R), 1e5L)
  limits <- c(2.3, 2.6, 3)
  exact <- vapply(limits, function(q) {
    1 - mvtnorm::pmvnorm(rep(-q, 15), rep(q, 15), corr = x$R,
                         algorithm = mvtnorm::GenzBretz(maxpts = 2e5, abseps = 1e-4))[1]
  }, 0)
  drawn <- vapply(limits, function(q) mean(apply(A, 1, max) >= q), 0)
  check(max(abs(drawn - exact)) < 4e-3, "P(max |Z| >= 2.3, 2.6, 3) of one6: %s drawn, %s from mvtnorm",
        paste(sprintf("%.4f", drawn), collapse = ", "), paste(sprintf("%.4f", exact), collapse = ", "))
}

# 5. One task or two ---------------------------------------------------------------------------
rscript <- file.path(R.home("bin"), "Rscript")
dirs <- file.path(tempfile("mb_check_"), c("one", "two"))
run <- function(first, last, dir) {
  system2(rscript, c("dev/simulations/modification-band/run.R", "several_chain9_ord_300", first, last,
                     shQuote(dir)), stdout = FALSE, stderr = FALSE)
}
codes <- c(run(1, 6, dirs[1]), run(1, 2, dirs[2]), run(3, 6, dirs[2]))
read <- function(dir, element) {
  files <- file.path(dir, paste0("several_chain9_ord_300_", c(1, 3), ".rds"))
  do.call(rbind, lapply(files[file.exists(files)], function(f) readRDS(f)[[element]]))
}
check(all(codes == 0) && identical(read(dirs[1], "status"), read(dirs[2], "status")) &&
        identical(read(dirs[1], "methods"), read(dirs[2], "methods")) &&
        nrow(read(dirs[1], "status")) == 6L,
      "6 replicates of several_chain9_ord_300 are identical in one task and in two")
unlink(dirname(dirs[1]), recursive = TRUE)

if (failed > 0L) stop(failed, " checks failed.", call. = FALSE)
