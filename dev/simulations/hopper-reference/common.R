# Common infrastructure for the hopper-plot reference simulation study.
#
# Question: if the ordered absolute residual correlations of a fitted model are
# compared with a simulated reference distribution, does the comparison hold its
# nominal level when the model is true, and how much power does it have?
#
# Three candidate reference methods are compared (one file each):
#   method_parametric.R  parametric simulation from the fitted model + refit
#   method_bootstrap.R   centred nonparametric bootstrap (resample rows + refit)
#   method_asymptotic.R  draws from the asymptotic distribution of the residuals
#
# Everything that must be identical across methods lives here: the design,
# the data generation (seeded per cell and replicate, so every method analyses
# the same datasets), the lean model fit, the residual definition, the
# evaluation of a reference against the observed residuals, and the runner.
#
# A method file defines a function
#     reference_fun(obs) -> numeric matrix, B_REF rows x P_PAIRS columns
# of SIGNED null draws of the residual-correlation vector, in the pair order of
# PAIR_IDX. A failed draw is a row of NA. `obs` is described at fit_observed().

VN       <- paste0("y", 1:9)
MODEL    <- "
  f1 =~ y1 + y2 + y3
  f2 =~ y4 + y5 + y6
  f3 =~ y7 + y8 + y9
"
PAIR_IDX <- which(upper.tri(matrix(0, 9, 9)), arr.ind = TRUE)  # fixed pair order
P_PAIRS  <- nrow(PAIR_IDX)                                     # 36
B_REF    <- 79L   # reference draws per dataset; (B_REF + 1) * 0.025 = 2 exactly
K_SIM    <- 15L   # ranks covered by the simultaneous test (default n_max)
N_CAT    <- 4L
MISSPEC_COV <- 0.10  # omitted residual covariance y3 ~~ y6 in the misspecified cells

# ---- design -----------------------------------------------------------------

cells <- function() {
  g <- rbind(
    expand.grid(N = c(200L, 500L, 1000L),
                type = c("normal", "nonnormal", "ordinal"),
                misspec = FALSE, stringsAsFactors = FALSE),
    data.frame(N = 500L, type = c("normal", "nonnormal", "ordinal"),
               misspec = TRUE, stringsAsFactors = FALSE)
  )
  g$idx <- seq_len(nrow(g))
  g$id  <- sprintf("%s_%s_N%d", g$type, ifelse(g$misspec, "misspec", "null"), g$N)
  g$R   <- ifelse(g$type == "ordinal", 300L, 500L)
  # run order: cheap continuous cells first, ordinal cells last
  g[order(g$type == "ordinal", g$idx), ]
}

# Population covariance (unit variances) of the continuous / latent responses.
pop_sigma <- function(misspec = FALSE) {
  lam <- rep(c(0.8, 0.7, 0.6), 3)
  L <- matrix(0, 9, 3)
  L[cbind(1:9, rep(1:3, each = 3))] <- lam
  Phi <- matrix(0.4, 3, 3)
  diag(Phi) <- 1
  Theta <- diag(1 - lam^2)
  if (misspec) Theta[3, 6] <- Theta[6, 3] <- MISSPEC_COV
  S <- L %*% Phi %*% t(L) + Theta
  dimnames(S) <- list(VN, VN)
  S
}

# Thresholds: odd items symmetric, even items skewed.
pop_thresholds <- function() {
  lapply(seq_along(VN), function(j) if (j %% 2 == 1) c(-1, 0, 1) else c(-0.25, 0.5, 1.25))
}

all_categories <- function(dat) {
  all(vapply(dat, function(x) length(unique(x)) == N_CAT, logical(1)))
}

# ---- data generation ----------------------------------------------------------

# Identical for every method: the seed depends only on the cell and replicate.
#   normal    : multivariate normal
#   nonnormal : elliptical scale mixture of normals (10 % of rows have 9x the
#               variance; rescaled so the covariance is unchanged); marginal
#               excess kurtosis 3 * (9 / 1.8^2 - 1) = 5.33, all moments finite
#   ordinal   : multivariate normal latent responses cut at pop_thresholds()
gen_data <- function(cell, rep) {
  set.seed(100000L * cell$idx + rep)
  N  <- cell$N
  ch <- chol(pop_sigma(cell$misspec))
  repeat {
    Z <- matrix(stats::rnorm(N * 9), N, 9) %*% ch
    if (cell$type == "nonnormal") {
      w <- ifelse(stats::runif(N) < 0.1, 9, 1)
      Z <- Z * sqrt(w / 1.8)
    }
    dat <- as.data.frame(Z)
    names(dat) <- VN
    if (cell$type != "ordinal") return(dat)
    tau <- pop_thresholds()
    for (j in seq_along(VN)) dat[[j]] <- findInterval(dat[[j]], tau[[j]]) + 1L
    if (all_categories(dat)) return(dat)
  }
}

# ---- model fit and residuals --------------------------------------------------

# Bentler-type residual correlations (observed minus implied, both rescaled by
# the observed variances), i.e. lavaan::lavResiduals(type = "cor.bentler").
# For ordinal items the "covariances" are polychoric correlations.
resid_vec <- function(fit) {
  S  <- fit@SampleStats@cov[[1]]
  Sg <- fit@implied$cov[[1]]
  d  <- 1 / sqrt(diag(S))
  ((S - Sg) * tcrossprod(d))[PAIR_IDX]
}

is_converged <- function(fit) isTRUE(fit@optim$converged)

# Lean fit of the observed data (no SEs, no test statistic). Continuous: ML on
# the sample covariance matrix. Ordinal: lavaan's default for ordered data
# (DWLS point estimates as in WLSMV, delta parameterization).
#
# Returns `obs`, the object handed to reference_fun():
#   cell       one-row data frame of the design cell (N, type, misspec, idx, id)
#   N          sample size
#   data       the raw data frame (continuous doubles or integer categories 1..4)
#   S          sample covariance matrix stats::cov(data) (continuous cells only)
#   fit        the lean lavaan fit
#   r          signed residual correlations, length P_PAIRS, order PAIR_IDX
#   converged  logical
fit_observed <- function(dat, cell) {
  S <- NULL
  fit <- suppressWarnings(
    if (cell$type == "ordinal") {
      lavaan::cfa(MODEL, data = dat, ordered = TRUE,
                  se = "none", test = "none", baseline = FALSE)
    } else {
      S <- stats::cov(dat)
      lavaan::cfa(MODEL, sample.cov = S, sample.nobs = cell$N,
                  se = "none", test = "none", baseline = FALSE)
    }
  )
  list(cell = cell, N = cell$N, data = dat, S = S, fit = fit,
       r = resid_vec(fit), converged = is_converged(fit))
}

# Refit the model to new data, starting from the observed-data estimates, and
# return the signed residual vector. Continuous cells take a covariance matrix
# `S` (any positive scaling gives the same residual correlations), ordinal
# cells take a data frame `data` of integer categories. A draw that fails
# (error, non-convergence, or an ordinal item with a missing category) is
# returned as NA so that the caller can count it.
refit_resid <- function(obs, S = NULL, data = NULL) {
  na <- rep(NA_real_, P_PAIRS)
  f0 <- obs$fit
  ordinal <- obs$cell$type == "ordinal"
  if (ordinal && !all_categories(data)) return(na)
  f <- tryCatch(suppressWarnings(
    if (ordinal) {
      lavaan::lavaan(slotOptions = f0@Options, slotParTable = f0@ParTable,
                     slotModel = f0@Model, data = data)
    } else {
      dimnames(S) <- list(VN, VN)
      lavaan::lavaan(slotOptions = f0@Options, slotParTable = f0@ParTable,
                     slotModel = f0@Model, sample.cov = S, sample.nobs = obs$N)
    }
  ), error = function(e) NULL)
  if (is.null(f) || !is_converged(f)) return(na)
  resid_vec(f)
}

# ---- evaluation of one reference ---------------------------------------------

EVAL_NAMES <- c("n_ok", "p_max", "p_sim_up", "p_sim_two",
                paste0("obs_", seq_len(P_PAIRS)),
                paste0("q025_", seq_len(P_PAIRS)),
                paste0("q50_", seq_len(P_PAIRS)),
                paste0("q975_", seq_len(P_PAIRS)))

# obs_r: signed observed residuals; ref: matrix of signed null draws (rows).
# Both are turned into ordered absolute values (largest first), as in the plot.
#   p_max      Monte Carlo p-value of the largest |r| (upper tail)
#   p_sim_up   simultaneous test over the top K_SIM ranks, upper tail:
#              studentized maximum deviation, D = max_k (T_k - m_k) / s_k, with
#              m_k and s_k taken over the pooled curves (observed + reference),
#              cf. the studentized envelope test of Myllymaki et al. (2017,
#              JRSS B 79, 381-404)
#   p_sim_two  the same with |T_k - m_k| (two-sided)
#   obs_k      k-th largest observed |r|
#   q025_k, q50_k, q975_k  pointwise reference quantiles of the k-th largest |r|
#              (type 6, so with B_REF = 79 the 2nd smallest / 2nd largest draw:
#              each tail has probability exactly 2/80 under exchangeability)
evaluate_reference <- function(obs_r, ref) {
  out <- stats::setNames(rep(NA_real_, length(EVAL_NAMES)), EVAL_NAMES)
  ok <- stats::complete.cases(ref)
  n_ok <- sum(ok)
  out[["n_ok"]] <- n_ok
  o <- sort(abs(obs_r), decreasing = TRUE)
  out[paste0("obs_", seq_len(P_PAIRS))] <- o
  if (n_ok < 40L) return(out)
  A <- abs(ref[ok, , drop = FALSE])
  A <- t(apply(A, 1L, sort, decreasing = TRUE))
  out[["p_max"]] <- (1 + sum(A[, 1L] >= o[1L])) / (n_ok + 1)
  C <- rbind(o, A)[, seq_len(K_SIM), drop = FALSE]
  Z <- sweep(sweep(C, 2L, colMeans(C)), 2L, apply(C, 2L, stats::sd), "/")
  d_up  <- apply(Z, 1L, max)
  d_two <- apply(abs(Z), 1L, max)
  out[["p_sim_up"]]  <- mean(d_up  >= d_up[1L])
  out[["p_sim_two"]] <- mean(d_two >= d_two[1L])
  q <- apply(A, 2L, stats::quantile, probs = c(0.025, 0.5, 0.975), type = 6, names = FALSE)
  out[paste0("q025_", seq_len(P_PAIRS))] <- q[1L, ]
  out[paste0("q50_",  seq_len(P_PAIRS))] <- q[2L, ]
  out[paste0("q975_", seq_len(P_PAIRS))] <- q[3L, ]
  out
}

# ---- runner -------------------------------------------------------------------

# One replicate of one cell. status: 1 = ok, 0 = observed fit did not converge,
# 2 = error (message kept).
run_one_rep <- function(cell, rep, fun_name) {
  tryCatch({
    dat <- gen_data(cell, rep)
    obs <- fit_observed(dat, cell)
    if (!obs$converged) {
      return(list(status = 0L, val = NULL, err = NA_character_))
    }
    set.seed(5000000L + 100000L * cell$idx + rep)
    ref <- get(fun_name, mode = "function")(obs)
    stopifnot(is.matrix(ref), ncol(ref) == P_PAIRS, nrow(ref) == B_REF)
    list(status = 1L, val = evaluate_reference(obs$r, ref), err = NA_character_)
  }, error = function(e) list(status = 2L, val = NULL, err = conditionMessage(e)))
}

# Run a method over the design. One .rds per cell in <out_dir>/<method_name>/;
# finished cells are skipped, so an interrupted run can be restarted.
#   method_file  file defining the reference function (sourced on every worker)
#   fun_name     name of that function
#   workers      number of PSOCK workers
#   cell_ids     optional subset of cells()$id
#   R_limit      optional cap on replicates per cell (smoke tests)
run_method <- function(method_name, method_file, fun_name = "reference_fun",
                       workers = 2L, cell_ids = NULL, R_limit = NULL,
                       out_dir = file.path(STUDY_DIR, "results")) {
  dir.create(file.path(out_dir, method_name), recursive = TRUE, showWarnings = FALSE)
  log_file <- file.path(out_dir, method_name, "progress.log")
  say <- function(...) {
    line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", ...)
    cat(line, "\n", sep = "", file = log_file, append = TRUE)
    message(line)
  }
  g <- cells()
  if (!is.null(cell_ids)) g <- g[g$id %in% cell_ids, , drop = FALSE]

  cl <- parallel::makeCluster(workers)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterCall(cl, function(study_dir, method) {
    assign("STUDY_DIR", study_dir, envir = globalenv())
    source(file.path(study_dir, "common.R"), local = FALSE)
    source(method, local = FALSE)
    NULL
  }, STUDY_DIR, normalizePath(method_file))

  for (i in seq_len(nrow(g))) {
    cell <- g[i, , drop = FALSE]
    out_file <- file.path(out_dir, method_name, paste0(cell$id, ".rds"))
    if (file.exists(out_file)) {
      say(cell$id, ": already done, skipped")
      next
    }
    R <- if (is.null(R_limit)) cell$R else min(cell$R, R_limit)
    t0 <- Sys.time()
    res <- parallel::clusterApplyLB(cl, seq_len(R), function(rep, cell, fun_name) {
      run_one_rep(cell, rep, fun_name)
    }, cell = cell, fun_name = fun_name)
    status <- vapply(res, function(x) x$status, integer(1))
    val <- t(vapply(res, function(x) {
      if (is.null(x$val)) stats::setNames(rep(NA_real_, length(EVAL_NAMES)), EVAL_NAMES) else x$val
    }, numeric(length(EVAL_NAMES))))
    elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    saveRDS(list(method = method_name, cell = cell, R = R, B = B_REF,
                 status = status, res = val,
                 errors = unique(stats::na.omit(vapply(res, function(x) x$err, character(1)))),
                 elapsed_min = elapsed, workers = workers,
                 lavaan = as.character(utils::packageVersion("lavaan")),
                 finished = Sys.time()),
            out_file)
    say(sprintf("%s: R = %d, ok = %d, obs. nonconverged = %d, errors = %d, mean valid draws = %.1f, %.1f min",
                cell$id, R, sum(status == 1L), sum(status == 0L), sum(status == 2L),
                mean(val[, "n_ok"], na.rm = TRUE), elapsed))
  }
  say("ALL DONE")
  invisible(TRUE)
}

# Directory of this study; set by the caller before sourcing if it differs.
if (!exists("STUDY_DIR")) {
  STUDY_DIR <- normalizePath(file.path("dev", "simulations", "hopper-reference"))
}
