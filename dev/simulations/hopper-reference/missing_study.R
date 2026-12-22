# Asymptotic reference for the hopper plot with missing data (FIML).
#
# Extension of the main study (common.R): continuous indicators with missing
# values, model estimated by full-information ML (missing = "ml", MLR). Two
# asymptotic references are computed from the same fit:
#   robust  acov of the saturated (h1) statistics from lavTech(fit, "gamma"),
#           which for a FIML fit is lavaan's missing-data robust ACOV
#   nt      normal-theory ACOV, the inverse of the observed h1 information
# In both, W is the observed h1 information (the information type of the fit)
# and  acov(e) = Q acov(s) Q',  Q = I - Delta (Delta' W Delta)^{-1} Delta' W
# (Ogasawara, 2001; Maydeu-Olivares, 2017, Psychometrika 82, 533-558).
#
# The complete data are those of the main study (same seeds); values are then
# deleted:
#   mcar  every variable independently, 15 %
#   mar   y1-y3 complete; y4-y6 missing with probability plogis(-1.7 + y1),
#         y7-y9 with probability plogis(-1.7 + y2) (about 18 % each)
#
# Usage, from the repository root:
#   Rscript dev/simulations/hopper-reference/missing_study.R check
#   Rscript dev/simulations/hopper-reference/missing_study.R run <workers> [R_limit]
#   Rscript dev/simulations/hopper-reference/missing_study.R summary

STUDY_DIR <- normalizePath(file.path("dev", "simulations", "hopper-reference"))
source(file.path(STUDY_DIR, "common.R"))

MISS_OUT <- file.path(STUDY_DIR, "results_missing")
MISS_R   <- 500L

miss_cells <- function() {
  base <- cells()
  base <- base[base$type != "ordinal", ]
  g <- merge(base, data.frame(mech = c("mcar", "mar"), stringsAsFactors = FALSE))
  g$midx <- g$idx + ifelse(g$mech == "mar", 20L, 0L)
  g$mid  <- paste0(g$id, "_", g$mech)
  g$R    <- MISS_R
  g[order(g$mech, g$idx), ]
}

gen_missing <- function(cell, rep) {
  dat <- gen_data(cell, rep)             # identical to the main study
  set.seed(9000000L + 100000L * cell$midx + rep)
  N <- nrow(dat)
  if (cell$mech == "mcar") {
    for (v in VN) dat[stats::runif(N) < 0.15, v] <- NA
  } else {
    p1 <- stats::plogis(-1.7 + dat$y1)
    p2 <- stats::plogis(-1.7 + dat$y2)
    for (v in VN[4:6]) dat[stats::runif(N) < p1, v] <- NA
    for (v in VN[7:9]) dat[stats::runif(N) < p2, v] <- NA
  }
  dat
}

# Observed Bentler residual correlations and the two residual covariance
# matrices (pairs in PAIR_IDX order), from exported lavaan functions only.
miss_fit <- function(dat) {
  fit <- suppressWarnings(lavaan::cfa(MODEL, data = dat, missing = "ml", estimator = "MLR"))
  if (!isTRUE(lavaan::lavInspect(fit, "converged"))) return(NULL)
  N <- lavaan::lavInspect(fit, "nobs")
  S <- lavaan::lavInspect(fit, "sampstat")$cov      # EM estimate of the h1 covariance
  Sg <- lavaan::lavInspect(fit, "implied")$cov
  S <- unclass(S)[VN, VN]; Sg <- unclass(Sg)[VN, VN]
  d <- 1 / sqrt(diag(S))
  r <- ((S - Sg) * tcrossprod(d))[PAIR_IDX]

  D <- lavaan::lavTech(fit, "delta")[[1]]
  W <- lavaan::lavTech(fit, "h1.information.observed")[[1]]
  Q <- diag(nrow(D)) - D %*% solve(crossprod(D, W %*% D), crossprod(D, W))
  rn <- lavaan::lavTech(fit, "delta.rownames")[[1]]
  pos <- match(paste0(VN[PAIR_IDX[, 1]], "~~", VN[PAIR_IDX[, 2]]), rn)
  if (anyNA(pos)) stop("pair rows not found in delta.rownames", call. = FALSE)
  scale <- d[PAIR_IDX[, 1]] * d[PAIR_IDX[, 2]]
  V <- function(G) {
    O <- Q %*% G %*% t(Q)
    O <- (O + t(O)) / 2
    O[pos, pos] * tcrossprod(scale) / N
  }
  list(fit = fit, r = r, V_robust = V(lavaan::lavTech(fit, "gamma")[[1]]), V_nt = V(solve(W)))
}

miss_draw <- function(V, n) {
  ev <- eigen(V, symmetric = TRUE)
  tol <- max(ev$values) * 1e-10
  root <- ev$vectors %*% (sqrt(pmax(ev$values, 0) * (ev$values > tol)) * t(ev$vectors))
  matrix(stats::rnorm(n * ncol(V)), n, ncol(V)) %*% root
}

miss_one_rep <- function(cell, rep) {
  tryCatch({
    m <- miss_fit(gen_missing(cell, rep))
    if (is.null(m)) return(list(status = 0L, robust = NULL, nt = NULL, err = NA_character_))
    set.seed(5000000L + 100000L * cell$midx + rep)
    list(status = 1L,
         robust = evaluate_reference(m$r, miss_draw(m$V_robust, B_REF)),
         nt     = evaluate_reference(m$r, miss_draw(m$V_nt, B_REF)),
         err = NA_character_)
  }, error = function(e) list(status = 2L, robust = NULL, nt = NULL, err = conditionMessage(e)))
}

miss_run <- function(workers = 2L, R_limit = NULL) {
  out_dir <- if (is.null(R_limit)) MISS_OUT else paste0(MISS_OUT, "_smoke")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  log_file <- file.path(out_dir, "progress.log")
  say <- function(...) {
    line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", ...)
    cat(line, "\n", sep = "", file = log_file, append = TRUE)
    message(line)
  }
  g <- miss_cells()
  cl <- parallel::makeCluster(workers)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterCall(cl, function(script) {
    sys.source(script, envir = globalenv())
    NULL
  }, file.path(STUDY_DIR, "missing_study.R"))
  na_row <- stats::setNames(rep(NA_real_, length(EVAL_NAMES)), EVAL_NAMES)
  for (i in seq_len(nrow(g))) {
    cell <- g[i, , drop = FALSE]
    out_file <- file.path(out_dir, paste0(cell$mid, ".rds"))
    if (file.exists(out_file)) next
    R <- if (is.null(R_limit)) cell$R else min(cell$R, R_limit)
    t0 <- Sys.time()
    res <- parallel::clusterApplyLB(cl, seq_len(R), function(rep, cell) miss_one_rep(cell, rep), cell = cell)
    status <- vapply(res, function(x) x$status, integer(1))
    pick <- function(what) t(vapply(res, function(x) if (is.null(x[[what]])) na_row else x[[what]],
                                    numeric(length(EVAL_NAMES))))
    saveRDS(list(cell = cell, R = R, status = status, robust = pick("robust"), nt = pick("nt"),
                 errors = unique(stats::na.omit(vapply(res, function(x) x$err, character(1)))),
                 lavaan = as.character(utils::packageVersion("lavaan"))), out_file)
    say(sprintf("%s: R = %d, ok = %d, nonconverged = %d, errors = %d, %.1f min", cell$mid, R,
                sum(status == 1L), sum(status == 0L), sum(status == 2L),
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  say("ALL DONE")
}

miss_check <- function() {
  cell <- miss_cells()[1, ]
  cell <- miss_cells()[miss_cells()$mid == "nonnormal_null_N500_mar", ]
  dat <- gen_missing(cell, 1L)
  cat("share missing per variable:", round(colMeans(is.na(dat)), 3), "\n")
  cat("complete rows:", mean(stats::complete.cases(dat)), "\n")
  t0 <- proc.time()[["elapsed"]]
  m <- miss_fit(dat)
  cat("fit + matrices:", round(proc.time()[["elapsed"]] - t0, 2), "s\n")
  lr <- lavaan::lavResiduals(m$fit, type = "cor.bentler", se = TRUE)
  cat("residuals vs lavResiduals, max |diff|:",
      max(abs(m$r - unclass(lr$cov)[VN, VN][PAIR_IDX])), "\n")
  cat("robust SEs vs lavResiduals (MLR), max |diff|:",
      max(abs(sqrt(diag(m$V_robust)) - unclass(lr$cov.se)[VN, VN][PAIR_IDX])), "\n")
  f_ml <- suppressWarnings(lavaan::cfa(MODEL, data = dat, missing = "ml"))
  for (h in c("structured", "unstructured")) {
    se <- unclass(lavaan::lavResiduals(f_ml, type = "cor.bentler", se = TRUE, h1_acov = h)$cov.se)
    cat(sprintf("NT SEs vs lavResiduals (ML, h1_acov = %s), max |diff|: %.2e\n", h,
                max(abs(sqrt(diag(m$V_nt)) - se[VN, VN][PAIR_IDX]))))
  }
  cat("rank of V_robust:", qr(m$V_robust)$rank, "; df:", lavaan::fitMeasures(m$fit, "df"), "\n")
  X <- miss_draw(m$V_robust, 20000L)
  cat("draws: max |empirical - V| / max |V|:", max(abs(stats::cov(X) - m$V_robust)) / max(abs(m$V_robust)), "\n")
  cat("ratio robust SE / NT SE (median):", stats::median(sqrt(diag(m$V_robust) / diag(m$V_nt))), "\n")
}

miss_summary <- function(dir = MISS_OUT) {
  files <- list.files(dir, pattern = "\\.rds$", full.names = TRUE)
  L <- lapply(files, readRDS)
  top <- paste0("obs_", seq_len(K_SIM)); up <- paste0("q975_", seq_len(K_SIM)); lo <- paste0("q025_", seq_len(K_SIM))
  rows <- do.call(rbind, lapply(L, function(x) do.call(rbind, lapply(c("robust", "nt"), function(mth) {
    v <- x[[mth]][x$status == 1L, , drop = FALSE]
    data.frame(cell = x$cell$mid, type = x$cell$type, N = x$cell$N, mech = x$cell$mech,
               misspec = x$cell$misspec, method = mth, usable = nrow(v),
               nonconv = sum(x$status == 0L), errors = sum(x$status == 2L),
               rej_max = mean(v[, "p_max"] <= 0.05), rej_sim_up = mean(v[, "p_sim_up"] <= 0.05),
               rej_sim_two = mean(v[, "p_sim_two"] <= 0.05),
               above_top = mean(v[, top] > v[, up]), below_top = mean(v[, top] < v[, lo]),
               ratio_med_rank1 = mean(v[, "q50_1"]) / stats::median(v[, "obs_1"]),
               ratio_q975_rank1 = mean(v[, "q975_1"]) / stats::quantile(v[, "obs_1"], 0.975, names = FALSE))
  }))))
  rows$ratio_med_rank1[rows$misspec] <- NA; rows$ratio_q975_rank1[rows$misspec] <- NA
  # ideal power: true null critical value of the largest |r| from the matching null cell
  rows$ideal_power <- NA_real_
  for (x in L) if (x$cell$misspec) {
    nul <- Filter(function(y) !y$cell$misspec && y$cell$type == x$cell$type &&
                    y$cell$N == x$cell$N && y$cell$mech == x$cell$mech, L)[[1]]
    crit <- stats::quantile(nul$robust[nul$status == 1L, "obs_1"], 0.95, names = FALSE)
    rows$ideal_power[rows$cell == x$cell$mid] <- mean(x$robust[x$status == 1L, "obs_1"] > crit)
  }
  rows <- rows[order(rows$misspec, rows$mech, rows$type, rows$N, rows$method), ]
  utils::write.csv(rows, file.path(dir, "summary.csv"), row.names = FALSE)
  num <- vapply(rows, is.numeric, logical(1))
  rows[num] <- lapply(rows[num], round, 3)
  print(rows[, setdiff(names(rows), c("type", "N", "mech", "misspec"))], row.names = FALSE)
}

if (sys.nframe() == 0L) {
  a <- commandArgs(trailingOnly = TRUE)
  mode <- if (length(a)) a[1] else "check"
  if (mode == "check") miss_check()
  if (mode == "run") miss_run(as.integer(a[2]), if (length(a) > 2) as.integer(a[3]) else NULL)
  if (mode == "summary") miss_summary(if (length(a) > 1) a[2] else MISS_OUT)
}
