# Which information matrix should the normal-theory reference use?
#
# lavaan bases the standard errors of a fit on the observed information matrix for
# estimator = "MLR" and for missing = "ml", otherwise on the expected one. This
# study compares definitions of the reference for the ordered absolute residual
# correlations (hopper_plot(), resid_reference()) when the fit uses the OBSERVED
# information, with normal data. The covariance matrix of the residuals is
#
#   V = Q Gamma Q' / n,  Q = I - Delta (Delta' W Delta)^{-1} Delta' W
#
# (Maydeu-Olivares & Shi, 2017, Eq. 6), rescaled to residual correlations. W and
# Gamma for the four definitions, with the information matrices of the saturated
# model evaluated at the fitted model:
#
#   observed  W = observed information, Gamma = its inverse
#   hybrid    W = observed information, Gamma = inverse of the expected one
#   expected  W = expected information, Gamma = its inverse. This is
#             reference = "normal" in the package
#   robust    W = observed information, Gamma from the data. This is
#             reference = "robust" in the package
#
# Design: three correlated factors with three indicators each (loadings 0.7,
# factor correlations 0.3, df = 24), multivariate normal data, N = 300, 2000
# replicates per cell; one-sided envelope test of the 15 largest residuals, level
# 0.95, 2000 draws, the same random numbers for the four definitions.
#
#   data    complete_MLR  complete data, estimator = "MLR"
#           FIML_MCAR     missing = "ml"; y4-y9 missing with probability 0.20
#           FIML_MAR      missing = "ml"; y4-y9 missing with probability
#                         plogis(-1.4 + 1.5 y1), y1 complete
#   truth   null          the fitted model is correct
#           misfit        one omitted residual covariance of 0.20 (y1, y5) and one
#                         omitted cross-loading of 0.30 (y9 on f1)
#
# Usage, from the repository root:
#   Rscript dev/simulations/hopper-reference/information_study.R run <workers> [R_limit]
#   Rscript dev/simulations/hopper-reference/information_study.R summary
#
# About 30 minutes with 5 workers. The simulated curves and the envelope are those
# of the package: the workers load the INSTALLED lavDiag, so install the current
# version first (devtools::install()). An interrupted run continues with the first
# cell that has no result file. A run with R_limit is a smoke run and writes to
# results_information_smoke/.
#
# Output in results_information/: one .rds per cell with one row per replicate (not
# tracked in git), progress.log and summary.csv (columns: see info_summary()).

INFO_DIR <- normalizePath(file.path("dev", "simulations", "hopper-reference"))
INFO_OUT <- file.path(INFO_DIR, "results_information")
INFO_R    <- 2000L
INFO_N    <- 300L
INFO_SEED <- 20261222L      # cell k uses future.seed = INFO_SEED + k
VARIANTS  <- c("observed", "hybrid", "expected", "robust")

POP_NULL <- "f1 =~ .7*y1 + .7*y2 + .7*y3; f2 =~ .7*y4 + .7*y5 + .7*y6; f3 =~ .7*y7 + .7*y8 + .7*y9
             f1 ~~ .3*f2 + .3*f3; f2 ~~ .3*f3
             y1 ~~ .51*y1; y2 ~~ .51*y2; y3 ~~ .51*y3; y4 ~~ .51*y4; y5 ~~ .51*y5
             y6 ~~ .51*y6; y7 ~~ .51*y7; y8 ~~ .51*y8; y9 ~~ .51*y9"
POP_MISFIT <- paste(POP_NULL, "; y1 ~~ .20*y5; f1 =~ .30*y9")
INFO_MODEL <- "f1 =~ y1 + y2 + y3; f2 =~ y4 + y5 + y6; f3 =~ y7 + y8 + y9"

info_cells <- function() {
  g <- expand.grid(data = c("complete_MLR", "FIML_MCAR", "FIML_MAR"),
                   truth = c("null", "misfit"), stringsAsFactors = FALSE)
  g$id <- paste(g$data, g$truth, sep = "_")
  g
}

# One replicate: p-value, limit at rank 1 and smallest eigenvalue for the four
# definitions. `status`: 1 = used, 0 = no converged solution, 2 = negative residual
# or factor variance (not used).
info_one_rep <- function(data, truth) {
  suppressMessages(library(lavaan))     # simulateData() and cfa() find their helpers
  ns     <- asNamespace("lavDiag")
  curves <- get(".resid_reference_curves", ns)
  envel  <- get(".global_envelope", ns)
  inv    <- get(".resid_ref_inverse", ns)
  na_row <- function(status) {
    x <- stats::setNames(rep(NA_real_, 14L), c("status", paste0("p_", VARIANTS),
      paste0("up1_", VARIANTS), paste0("minev_", VARIANTS), "chisq"))
    x["status"] <- status
    x
  }

  d <- simulateData(if (truth == "null") POP_NULL else POP_MISFIT, sample.nobs = INFO_N)
  if (data == "FIML_MCAR") {
    for (v in paste0("y", 4:9)) d[[v]][stats::runif(INFO_N) < 0.20] <- NA
  }
  if (data == "FIML_MAR") {
    for (v in paste0("y", 4:9)) d[[v]][stats::runif(INFO_N) < stats::plogis(-1.4 + 1.5 * d$y1)] <- NA
  }
  fit <- tryCatch(suppressWarnings(
    if (data == "complete_MLR") cfa(INFO_MODEL, d, estimator = "MLR") else
      cfa(INFO_MODEL, d, missing = "ml")
  ), error = function(e) NULL)
  if (is.null(fit) || !lavInspect(fit, "converged")) return(na_row(0))
  est <- parameterEstimates(fit)
  if (any(est$est[est$op == "~~" & est$lhs == est$rhs] < 0)) return(na_row(2))

  W_obs <- unclass(lavTech(fit, "h1.information.observed")[[1]])
  W_exp <- unclass(lavTech(fit, "h1.information.expected")[[1]])
  G_dat <- unclass(lavTech(fit, "gamma")[[1]])
  D     <- lavTech(fit, "delta")[[1]]
  ab    <- strsplit(lavTech(fit, "delta.rownames")[[1]], "~~", fixed = TRUE)
  r     <- which(vapply(ab, function(x) length(x) == 2L && x[1] != x[2], NA))
  a     <- vapply(ab[r], `[`, "", 1L)
  b     <- vapply(ab[r], `[`, "", 2L)
  s     <- diag(unclass(lavInspect(fit, "sampstat")$cov))
  scale <- 1 / sqrt(s[a] * s[b])
  n     <- lavInspect(fit, "nobs")
  V <- function(W, G) {
    Q <- diag(nrow(D)) - D %*% solve(crossprod(D, W %*% D), crossprod(D, W))
    V <- (Q %*% G %*% t(Q) / n)[r, r] * tcrossprod(scale)
    (V + t(V)) / 2
  }
  rc  <- lavResiduals(fit, type = "cor.bentler", se = FALSE, summary = FALSE)$cov
  obs <- sort(abs(unclass(rc)[cbind(a, b)]), decreasing = TRUE)[1:15]

  seed <- sample.int(.Machine$integer.max, 1L)
  out <- vapply(
    list(V(W_obs, inv(W_obs)), V(W_obs, inv(W_exp)), V(W_exp, inv(W_exp)), V(W_obs, G_dat)),
    function(V) {
      ev   <- eigen(V, symmetric = TRUE)
      keep <- ev$values > 1e-10 * max(ev$values)
      B    <- ev$vectors[, keep, drop = FALSE] * rep(sqrt(ev$values[keep]), each = nrow(V))
      sim  <- withr::with_seed(seed, curves(B, data.frame(group = rep("1", nrow(V))), 2000L, 15L))
      env  <- envel(obs, sim$curves, 0.95, "greater")
      c(env$p_value, env$upper[1], min(ev$values) / max(ev$values))
    }, numeric(3))
  stats::setNames(c(1, out[1, ], out[2, ], out[3, ], fitMeasures(fit, "chisq")), names(na_row(1)))
}

info_run <- function(workers, R_limit = NULL) {
  max_workers <- max(1L, parallelly::availableCores() - 1L)
  if (is.na(workers) || workers < 1L || workers > max_workers) {
    stop("<workers> must be between 1 and ", max_workers, " on this machine.", call. = FALSE)
  }
  if (!requireNamespace("lavDiag", quietly = TRUE) ||
      !all(vapply(c(".resid_reference_curves", ".global_envelope", ".resid_ref_inverse"),
                  exists, NA, envir = asNamespace("lavDiag"), inherits = FALSE))) {
    stop("Install the current lavDiag first: devtools::install().", call. = FALSE)
  }
  out_dir <- if (is.null(R_limit)) INFO_OUT else paste0(INFO_OUT, "_smoke")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  say <- function(...) {
    line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", ...)
    cat(line, "\n", sep = "", file = file.path(out_dir, "progress.log"), append = TRUE)
    message(line)
  }
  R    <- if (is.null(R_limit)) INFO_R else min(INFO_R, R_limit)
  plan <- future::plan(future::multisession, workers = workers)
  on.exit(future::plan(plan), add = TRUE)
  g <- info_cells()
  for (k in seq_len(nrow(g))) {
    file <- file.path(out_dir, paste0(g$id[k], ".rds"))
    if (file.exists(file)) next
    t0 <- Sys.time()
    x <- future.apply::future_lapply(
      seq_len(R), function(i, data, truth) info_one_rep(data, truth),
      data = g$data[k], truth = g$truth[k], future.seed = INFO_SEED + k,
      future.globals = c("info_one_rep", "INFO_N", "POP_NULL", "POP_MISFIT", "INFO_MODEL", "VARIANTS")
    )
    x <- do.call(rbind, x)
    saveRDS(list(cell = g[k, ], R = R, res = x, seed = INFO_SEED + k,
                 lavaan = as.character(utils::packageVersion("lavaan"))), file)
    say(sprintf("%s: R = %d, used = %d, not converged = %d, negative variance = %d, %.1f min",
                g$id[k], R, sum(x[, "status"] == 1), sum(x[, "status"] == 0),
                sum(x[, "status"] == 2), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  say("ALL DONE")
  info_summary(out_dir)
}

# Columns of summary.csv: R = replicates, used = replicates with an admissible
# solution (the rates refer to them); rej_<definition> = rejection rate at the
# nominal level 0.05; se_rej_0.05 = Monte Carlo standard error of a rate of 0.05;
# observed_indefinite = share of replicates in which V of the definition
# "observed" has a negative eigenvalue; rej_observed_strict = its rejection rate if
# these replicates count as not rejected; up1_<definition> = mean simultaneous limit
# of the largest residual; mean_chisq = mean chi-square statistic (df = 24).
info_summary <- function(out_dir = INFO_OUT) {
  g <- info_cells()
  files <- file.path(out_dir, paste0(g$id, ".rds"))
  if (!all(file.exists(files))) stop("No complete run in ", basename(out_dir), ".", call. = FALSE)
  tab <- do.call(rbind, lapply(files, function(f) {
    z   <- readRDS(f)
    x   <- z$res[z$res[, "status"] == 1, , drop = FALSE]
    rej <- x[, paste0("p_", VARIANTS), drop = FALSE] <= 0.05
    indefinite <- x[, "minev_observed"] < -1e-8
    data.frame(
      data = z$cell$data, truth = z$cell$truth, N = INFO_N, R = z$R, used = nrow(x),
      as.list(round(stats::setNames(colMeans(rej), paste0("rej_", VARIANTS)), 4)),
      se_rej_0.05 = round(sqrt(0.05 * 0.95 / nrow(x)), 4),
      observed_indefinite = round(mean(indefinite), 4),
      rej_observed_strict = round(mean(rej[, 1] & !indefinite), 4),
      as.list(round(colMeans(x[, paste0("up1_", VARIANTS), drop = FALSE]), 4)),
      mean_chisq = round(mean(x[, "chisq"]), 1)
    )
  }))
  utils::write.csv(tab, file.path(out_dir, "summary.csv"), row.names = FALSE)
  options(width = 200)
  print(tab, row.names = FALSE)
  invisible(tab)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  mode <- if (length(args)) args[1] else ""
  if (mode == "run" && length(args) >= 2L) {
    info_run(suppressWarnings(as.integer(args[2])),
             if (length(args) > 2L) as.integer(args[3]) else NULL)
  } else if (mode == "summary") {
    info_summary()
  } else {
    stop("Usage: information_study.R run <workers> [R_limit] | summary", call. = FALSE)
  }
}
