# Checks of the extended hopper-plot reference study (extended_common.R).
#
# Usage, from the repository root:
#   Rscript dev/simulations/hopper-reference/check_extended.R [sections] [workers]
# sections: comma-separated subset of design,acov,envelope,generators,smoke
#   (default: all); workers: PSOCK workers for the envelope calibration
#   (default 10, at most 10).
#
#   design      cell indices, agreement of the 9-indicator datasets and observed
#               curves with the first study (common.R, results/asymptotic)
#   acov        V against lavaan::lavResiduals() standard errors and against
#               resid_cor_acov() of prototype_reference.R
#   envelope    envelope code against a naive implementation; size of all
#               envelope decisions when the "observed" curve is a draw from the
#               reference distribution
#   generators  covariance, skewness, kurtosis, category proportions, seeds,
#               asymptotic robustness of the "skewed" data
#   smoke       timing table of a smoke run (results_extended_smoke/), made by
#               extended_run.R smoke all <workers> <R_limit>

STUDY_DIR <- normalizePath(file.path("dev", "simulations", "hopper-reference"))
source(file.path(STUDY_DIR, "extended_common.R"))
suppressMessages(library(lavaan))

args <- commandArgs(trailingOnly = TRUE)
SECTIONS <- if (length(args)) strsplit(args[1], ",", fixed = TRUE)[[1]] else
  c("design", "acov", "envelope", "generators", "smoke")
WORKERS <- if (length(args) > 1) as.integer(args[2]) else 10L
stopifnot(WORKERS >= 1L, WORKERS <= 10L)
options(width = 160)
hdr <- function(x) cat("\n==== ", x, " ====\n", sep = "")
cell_of <- function(id) { g <- ext_cells(); g[g$id == id, , drop = FALSE] }

# ---- design ---------------------------------------------------------------------
if ("design" %in% SECTIONS) {
  hdr("design")
  g <- ext_cells()
  cat("cells:", nrow(g), " unique ids:", length(unique(g$id)), " unique idx:", length(unique(g$idx)), "\n")
  print(table(type = g$type, p = g$p, misspec = g$misspec))
  old <- new.env()
  sys.source(file.path(STUDY_DIR, "common.R"), envir = old)
  oc <- old$cells()
  oc <- oc[order(oc$idx), ]
  same <- all(g$idx[1:12] == oc$idx, g$N[1:12] == oc$N, g$type[1:12] == oc$type,
              g$misspec[1:12] == oc$misspec, g$p[1:12] == 9L)
  cat("cells 1..12 identical to common.R::cells():", same, "\n")
  # identical datasets
  ident <- vapply(1:12, function(i) {
    all(vapply(c(1L, 7L, 300L), function(r) {
      identical(unname(as.matrix(ext_gen_data(g[i, ], r))),
                unname(as.matrix(old$gen_data(oc[i, ], r))))
    }, NA))
  }, NA)
  cat("datasets of cells 1..12 identical to common.R::gen_data() (reps 1, 7, 300):", all(ident), "\n")
  cat("population matrices: max |Sigma - common.R pop_sigma| (null, misspec):",
      max(abs(ext_pop(9L)$Sigma - old$pop_sigma())),
      max(abs(ext_pop(9L, TRUE)$Sigma - old$pop_sigma(TRUE))), "\n")
  # observed curves against the stored results of the first study
  first_dir <- file.path(STUDY_DIR, "results", "asymptotic")
  if (dir.exists(first_dir)) {
    d <- vapply(1:12, function(i) {
      f <- file.path(first_dir, paste0(oc$id[i], ".rds"))
      if (!file.exists(f)) return(NA_real_)
      st <- readRDS(f)
      max(vapply(1:5, function(r) {
        x <- ext_one_rep(g[i, ], r, n_draws = 200L)
        max(abs(x$obs - st$res[r, paste0("obs_", seq_len(EXT_K_TOP))]))
      }, 0))
    }, 0)
    cat("max |15 largest observed |r| - first study| over reps 1..5, per cell 1..12:\n")
    print(signif(stats::setNames(d, g$id[1:12]), 2))
  } else cat("results/asymptotic not found: observed curves not compared with the first study\n")
  cat("misspecified pair, p = 9:", ext_vn(9)[ext_misspec_pair(9L)], "; p = 30:", ext_vn(30)[ext_misspec_pair(30L)],
      "; residual correlation:", EXT_MISSPEC_COV / (1 - 0.6^2), "\n")
}

# ---- acov -----------------------------------------------------------------------
if ("acov" %in% SECTIONS) {
  hdr("acov: V against lavaan::lavResiduals(type = 'cor.bentler', se = TRUE)")
  proto <- new.env()
  sys.source(file.path(STUDY_DIR, "prototype_reference.R"), envir = proto)
  se_of <- function(lr, pairs) unclass(lr$cov.se)[cbind(pairs$v1, pairs$v2)]
  r_of  <- function(lr, pairs) unclass(lr$cov)[cbind(pairs$v1, pairs$v2)]
  rows <- list()
  for (id in c("p09_normal_null_N500", "p09_skewdep_null_N500", "p30_normal_null_N500",
               "p30_skewdep_null_N200", "p30_nonnormal_misspec_N500",
               "p09_ordinal_null_N500", "p30_ordinal_null_N200", "p30_ordinal_null_N1000")) {
    cell <- cell_of(id)
    dat <- ext_gen_data(cell, 1L)
    fit <- ext_fit(dat, cell)                 # the lean fit used in the study
    ordinal <- cell$type == "ordinal"
    a <- ext_resid_acov(fit, if (ordinal) "data" else c("data", "model"))
    mod <- ext_model(cell$p)
    if (ordinal) {
      full <- suppressWarnings(cfa(mod, data = dat, ordered = TRUE))
      lr <- lavResiduals(full, type = "cor.bentler", se = TRUE)
      pr <- proto$resid_cor_acov(full, "data")
      rows[[length(rows) + 1L]] <- data.frame(
        cell = id, variant = "data", lavaan = "WLSMV fit",
        max_abs_se_diff = max(abs(sqrt(diag(a$V$data)) - se_of(lr, a$pairs))),
        max_abs_r_diff = max(abs(a$r - r_of(lr, a$pairs))),
        max_abs_V_diff_prototype = max(abs(a$V$data - pr$V)), rank_V = ext_root(a$V$data)$rank)
    } else {
      f_ml  <- cfa(mod, data = dat)
      f_mlm <- cfa(mod, data = dat, estimator = "MLM")
      lr_m <- lavResiduals(f_ml, type = "cor.bentler", se = TRUE, h1_acov = "structured")
      lr_d <- lavResiduals(f_mlm, type = "cor.bentler", se = TRUE)
      pr_m <- proto$resid_cor_acov(f_ml, "model")
      pr_d <- proto$resid_cor_acov(f_ml, "data")
      rows[[length(rows) + 1L]] <- data.frame(
        cell = id, variant = "model", lavaan = "ML fit, h1_acov = structured",
        max_abs_se_diff = max(abs(sqrt(diag(a$V$model)) - se_of(lr_m, a$pairs))),
        max_abs_r_diff = max(abs(a$r - r_of(lr_m, a$pairs))),
        max_abs_V_diff_prototype = max(abs(a$V$model - pr_m$V)), rank_V = ext_root(a$V$model)$rank)
      rows[[length(rows) + 1L]] <- data.frame(
        cell = id, variant = "data", lavaan = "MLM fit",
        max_abs_se_diff = max(abs(sqrt(diag(a$V$data)) - se_of(lr_d, a$pairs))),
        max_abs_r_diff = max(abs(a$r - r_of(lr_d, a$pairs))),
        max_abs_V_diff_prototype = max(abs(a$V$data - pr_d$V)), rank_V = ext_root(a$V$data)$rank)
      cat(sprintf("%-28s df = %d, max |Q sigma_hat| / max |sigma_hat| = %.1e (0 => elliptical V = eta * model V), eta_hat = %.3f\n",
                  id, as.integer(fitMeasures(f_ml, "df")), a$qsigma, ext_eta_hat(dat)))
    }
  }
  out <- do.call(rbind, rows)
  out[4:6] <- lapply(out[4:6], signif, 3)
  print(out, row.names = FALSE)
  cat("(lean fit of the study versus full lavaan fits; pair order taken from delta.rownames)\n")

  # draws reproduce V
  cell <- cell_of("p30_normal_null_N200")
  a <- ext_resid_acov(ext_fit(ext_gen_data(cell, 1L), cell), "data")
  rt <- ext_root(a$V$data)
  cat("p30 N200 data variant: rank of V =", rt$rank, "(N - 1 = 199, df = 402); max |B B' - V| / max |V| =",
      signif(max(abs(tcrossprod(rt$B) - a$V$data)) / max(abs(a$V$data)), 3), "\n")
  set.seed(1)
  Z <- matrix(rnorm(20000 * rt$rank), 20000)
  X <- Z %*% t(rt$B)
  cat("  20000 draws: max |cov(draws) - V| / max |V| =", signif(max(abs(cov(X) - a$V$data)) / max(abs(a$V$data)), 3), "\n")
  M1 <- ext_top_abs(X[1:50, ])
  M2 <- t(apply(abs(X[1:50, ]), 1L, sort, decreasing = TRUE))[, seq_len(EXT_K_TOP)]
  cat("  ext_top_abs() equals a row-wise sort:", isTRUE(all.equal(M1, M2, tolerance = 0)), "\n")
  M3 <- ext_curves(Z[1:1000, ], rt$B)
  M4 <- t(apply(abs(X[1:1000, ]), 1L, sort, decreasing = TRUE))[, seq_len(EXT_K_TOP)]
  cat("  ext_curves() (chunked product) equals the unchunked product, max |diff|:", max(abs(M3 - M4)), "\n")
}

# ---- envelope -------------------------------------------------------------------
if ("envelope" %in% SECTIONS) {
  hdr("envelope: code against a naive implementation")
  naive <- function(M, alpha, two) {
    n <- nrow(M); K <- ncol(M)
    depth <- numeric(n)
    for (i in seq_len(n)) {
      d <- Inf
      for (j in seq_len(K)) {
        hi <- 1 + sum(M[, j] > M[i, j])
        lo <- 1 + sum(M[, j] < M[i, j])
        d <- min(d, if (two) min(lo, hi) else hi)
      }
      depth[i] <- d
    }
    k <- 1L
    while (sum(depth < k + 1L) <= alpha * n) k <- k + 1L
    list(k = k, depth = depth,
         upper = apply(M, 2L, function(x) sort(x, decreasing = TRUE)[k]),
         lower = if (two) apply(M, 2L, function(x) sort(x)[k]) else rep(-Inf, K))
  }
  set.seed(11)
  ok <- TRUE
  for (trial in 1:20) {
    n <- sample(c(199L, 400L, 1000L), 1L)
    L <- matrix(rnorm(64), 8)
    M <- ext_top_abs(matrix(rnorm(n * 8), n) %*% L, K = 6L)
    for (two in c(TRUE, FALSE)) {
      e <- global_envelope(M, 0.05, if (two) "two.sided" else "greater")
      nv <- naive(M, 0.05, two)
      ok <- ok && e$k == nv$k && isTRUE(all.equal(e$depth, nv$depth)) &&
        isTRUE(all.equal(e$upper, nv$upper)) && isTRUE(all.equal(e$lower, nv$lower)) &&
        e$attained <= 0.05 && e$attained_next > 0.05 && e$k_cons == e$k - 1L
      # p-interval of the pooled test against a naive computation
      o <- M[1L, ]; S <- M[-1L, , drop = FALSE]
      pv <- rank_envelope_test(o, S, if (two) "two.sided" else "greater")
      d <- naive(M, 0.05, two)$depth
      ok <- ok && isTRUE(all.equal(unname(pv), c(sum(d < d[1L]), sum(d <= d[1L])) / n))
      # Theorem 1 of Myllymaki et al. (2017): strictly outside the envelope of
      # all n curves (index of eq. 15) <=> p_plus <= alpha
      outside <- any(o > e$upper | o < e$lower)
      ok <- ok && (outside == (pv[["p_plus"]] <= 0.05))
    }
  }
  cat("20 random cases, two-sided and one-sided: k, depths, limits, p-interval and Theorem 1 agree:", ok, "\n")
  cat("GET package installed:", requireNamespace("GET", quietly = TRUE),
      if (!requireNamespace("GET", quietly = TRUE)) "(not compared with GET::central_region())" else "", "\n")
  if (requireNamespace("GET", quietly = TRUE)) {
    set.seed(12)
    M <- ext_top_abs(matrix(rnorm(2000 * 8), 2000), K = 6L)
    cs <- GET::create_curve_set(list(r = 1:6, obs = t(M)))
    cr <- GET::central_region(cs, type = "rank", coverage = 0.95)
    e <- global_envelope(M, 0.05, "two.sided")
    cat("  max |upper - GET|, |lower - GET| (eq. 15 index):", max(abs(cr$hi - e$upper)), max(abs(cr$lo - e$lower)),
        "; conservative index:", max(abs(cr$hi - e$upper_cons)), max(abs(cr$lo - e$lower_cons)), "\n")
  }

  hdr("envelope: size when the observed curve is a draw from N(0, V)")
  calib <- function(id, variant, R, workers) {
    cell <- cell_of(id)
    a <- ext_resid_acov(ext_fit(ext_gen_data(cell, 1L), cell), variant)
    B <- ext_root(a$V[[variant]])$B
    cl <- parallel::makeCluster(workers)
    on.exit(parallel::stopCluster(cl))
    parallel::clusterCall(cl, function(study_dir) {
      assign("STUDY_DIR", study_dir, envir = globalenv())
      sys.source(file.path(study_dir, "extended_common.R"), envir = globalenv())
      NULL
    }, STUDY_DIR)
    res <- parallel::parLapply(cl, seq_len(R), function(r, B, idx) {
      set.seed(70000000L + 100000L * idx + r)
      Z <- matrix(stats::rnorm((EXT_N_DRAWS + 1L) * ncol(B)), EXT_N_DRAWS + 1L)
      M <- ext_curves(Z, B)
      S <- M[-1L, , drop = FALSE]
      attr(S, "rank") <- ncol(B)
      attr(S, "min_ratio") <- NA_real_
      ext_evaluate(M[1L, ], S)
    }, B = B, idx = cell$idx)
    v <- do.call(rbind, res)
    rate <- c(rank1_pmax = mean(v[, "p_max"] <= 0.05),
              two_eq15 = mean(v[, "rej_two"]), two_cons = mean(v[, "rej_two_cons"]),
              two_p_plus = mean(v[, "p_two_plus"] <= 0.05), two_p_minus = mean(v[, "p_two_minus"] <= 0.05),
              one_eq15 = mean(v[, "rej_one"]), one_cons = mean(v[, "rej_one_cons"]),
              one_p_plus = mean(v[, "p_one_plus"] <= 0.05), one_p_minus = mean(v[, "p_one_minus"] <= 0.05))
    data.frame(V_from = id, variant = variant, pairs = nrow(B), rank_V = ncol(B), reps = R,
               n_draws = EXT_N_DRAWS, t(rate),
               mean_k_two = mean(v[, "k_two"]), mean_k_one = mean(v[, "k_one"]),
               mean_att_two = mean(v[, "att_two"]), mean_attnext_two = mean(v[, "attnext_two"]),
               mean_att_one = mean(v[, "att_one"]), mean_attnext_one = mean(v[, "attnext_one"]))
  }
  t0 <- proc.time()[["elapsed"]]
  cal <- rbind(calib("p09_normal_null_N500", "data", 4000L, WORKERS),
               calib("p30_normal_null_N500", "data", 4000L, WORKERS),
               calib("p30_normal_null_N200", "data", 4000L, WORKERS))
  cat(sprintf("calibration: %.1f min, Monte Carlo SE of a 5 %% rate with 4000 repetitions = %.4f\n",
              (proc.time()[["elapsed"]] - t0) / 60, sqrt(0.05 * 0.95 / 4000)))
  num <- vapply(cal, is.numeric, NA)
  cal[num] <- lapply(cal[num], round, 4)
  print(t(cal), quote = FALSE)
  cat("eq15 = envelope of the simulated curves, index of eq. 15; cons = conservative index;\n",
      "p_plus / p_minus = pooled Monte Carlo test (observed curve among the n + 1 curves).\n", sep = "")
  utils::write.csv(cal, file.path(STUDY_DIR, "check_extended_envelope.csv"), row.names = FALSE)
}

# ---- generators -----------------------------------------------------------------
if ("generators" %in% SECTIONS) {
  hdr("generators: covariance, skewness, kurtosis (one sample of N = 200000 per type and size)")
  skew <- function(x) mean((x - mean(x))^3) / stats::sd(x)^3
  kurt <- function(x) mean((x - mean(x))^4) / stats::var(x)^2 - 3
  rows <- list()
  for (p in c(9L, 30L)) for (type in c("normal", "nonnormal", "skewed", "skewdep")) for (ms in c(FALSE, TRUE)) {
    cell <- data.frame(N = 200000L, type = type, misspec = ms, p = p, idx = 900L + length(rows))
    X <- as.matrix(ext_gen_data(cell, 1L))
    S <- stats::cov(X)
    Sig <- ext_pop(p, ms)$Sigma
    sk <- apply(X, 2L, skew); ku <- apply(X, 2L, kurt)
    th <- if (type %in% c("skewed", "skewdep")) ext_pop_moments(p, type, ms) else
      data.frame(skewness = 0, excess_kurtosis = if (type == "normal") 0 else 3 * (9 / 1.8^2 - 1))
    rows[[length(rows) + 1L]] <- data.frame(
      p = p, type = type, misspec = ms, max_abs_cov_diff = max(abs(S - Sig)),
      skew_emp = sprintf("%.2f to %.2f", min(sk), max(sk)),
      skew_pop = sprintf("%.2f to %.2f", min(th$skewness), max(th$skewness)),
      exkurt_emp = sprintf("%.2f to %.2f", min(ku), max(ku)),
      exkurt_pop = sprintf("%.2f to %.2f", min(th$excess_kurtosis), max(th$excess_kurtosis)),
      eta_hat = ext_eta_hat(X))
  }
  out <- do.call(rbind, rows)
  out$max_abs_cov_diff <- round(out$max_abs_cov_diff, 4)
  out$eta_hat <- round(out$eta_hat, 3)
  print(out, row.names = FALSE)
  cat("exact population covariance of the skewed sources: max |A A' - Sigma| =",
      max(abs(tcrossprod(ext_skew_coef(ext_pop(30L, TRUE))) - ext_pop(30L, TRUE)$Sigma)), "\n")
  cat("population skewness / excess kurtosis by loading (p = 30, true model):\n")
  m1 <- ext_pop_moments(30L, "skewed"); m2 <- ext_pop_moments(30L, "skewdep")
  print(data.frame(loading = c(0.8, 0.7, 0.6),
                   skewed_skew = round(m1$skewness[1:3], 3), skewed_exkurt = round(m1$excess_kurtosis[1:3], 3),
                   skewdep_skew = round(m2$skewness[1:3], 3), skewdep_exkurt = round(m2$excess_kurtosis[1:3], 3)),
        row.names = FALSE)

  hdr("generators: asymptotic robustness (ratio of data-based to normal-theory SEs, N = 100000, p = 9)")
  for (type in c("normal", "nonnormal", "skewed", "skewdep")) {
    cell <- data.frame(N = 100000L, type = type, misspec = FALSE, p = 9L, idx = 950L)
    a <- ext_resid_acov(ext_fit(ext_gen_data(cell, 1L), cell))
    q <- sqrt(diag(a$V$data) / diag(a$V$model))
    cat(sprintf("%-10s SE(data) / SE(model): min %.3f, median %.3f, max %.3f\n", type, min(q), stats::median(q), max(q)))
  }
  cat("(a ratio of 1 means that the normal-theory reference is asymptotically valid for that distribution)\n")

  hdr("generators: ordinal category proportions, p = 30 (N = 200000)")
  cell <- data.frame(N = 200000L, type = "ordinal", misspec = FALSE, p = 30L, idx = 960L)
  O <- ext_gen_data(cell, 1L)
  emp <- t(vapply(O, function(x) tabulate(x, EXT_N_CAT) / length(x), numeric(EXT_N_CAT)))
  pop <- t(vapply(ext_thresholds(30L), function(tau) diff(c(0, stats::pnorm(tau), 1)), numeric(EXT_N_CAT)))
  cat("population proportions, odd items: ", round(pop[1, ], 4), "; even items:", round(pop[2, ], 4), "\n")
  cat("max |empirical - population| over 30 items x 4 categories:", round(max(abs(emp - pop)), 4), "\n")
  cat("thresholds alternate over the 30 items:", all(vapply(seq_len(30), function(j)
    identical(ext_thresholds(30L)[[j]], if (j %% 2 == 1) c(-1, 0, 1) else c(-0.25, 0.5, 1.25)), NA)), "\n")
  cell <- cell_of("p30_ordinal_null_N200")
  mn <- vapply(1:200, function(r) min(vapply(ext_gen_data(cell, r), function(x) min(tabulate(x, EXT_N_CAT)), 0)), 0)
  cat("p30 ordinal N = 200: smallest category count over 200 datasets: min", min(mn), ", median", stats::median(mn), "\n")

  hdr("generators: reproducibility of seeds")
  g <- ext_cells()
  rep_ok <- vapply(seq_len(nrow(g)), function(i) {
    identical(ext_gen_data(g[i, ], 3L), ext_gen_data(g[i, ], 3L)) &&
      !identical(ext_gen_data(g[i, ], 3L), ext_gen_data(g[i, ], 4L))
  }, NA)
  cat("every cell: same data for the same replicate, different data for another replicate:", all(rep_ok), "\n")
  d <- vapply(c("p09_skewed_null_N200", "p30_ordinal_null_N200"), function(id) {
    cell <- cell_of(id)
    x <- ext_one_rep(cell, 2L); y <- ext_one_rep(cell, 2L)
    identical(x$obs, y$obs) && identical(x$val, y$val)
  }, NA)
  cat("ext_one_rep() gives identical results when repeated:", all(d), "\n")
  seeds <- c(outer(100000L * g$idx, c(1L, 1000L), `+`), 50000000L + outer(100000L * g$idx, c(1L, 1000L), `+`))
  cat("data seeds and reference seeds do not collide:", !anyDuplicated(seeds), "\n")
}

# ---- smoke ----------------------------------------------------------------------
if ("smoke" %in% SECTIONS) {
  hdr("smoke run (results_extended_smoke)")
  dir <- paste0(EXT_OUT, "_smoke")
  files <- list.files(dir, pattern = "\\.rds$", full.names = TRUE)
  if (!length(files)) {
    cat("no smoke results found; run: Rscript dev/simulations/hopper-reference/extended_run.R smoke all 10 10\n")
  } else {
    g <- ext_cells(); b <- ext_blocks()
    tab <- do.call(rbind, lapply(files, function(f) {
      x <- readRDS(f)
      data.frame(id = x$cell$id, R = x$R, ok = sum(x$status == 1L), nonconv = sum(x$status == 0L),
                 errors = sum(x$status == 2L), sec_per_rep = mean(x$sec), workers = x$workers,
                 full_R = g$R[g$id == x$cell$id])
    }))
    tab$cpu_min_full <- tab$sec_per_rep * tab$full_R / 60
    tab$block <- vapply(tab$id, function(id) names(b)[vapply(b, function(x) id %in% x, NA)][1], "")
    tab <- tab[match(g$id, tab$id, nomatch = 0L), ]
    tab$sec_per_rep <- round(tab$sec_per_rep, 2); tab$cpu_min_full <- round(tab$cpu_min_full, 1)
    print(tab, row.names = FALSE)
    cat("missing cells:", setdiff(g$id, tab$id), "\n")
    cat("CPU minutes of the full run per block (sec/rep measured with", unique(tab$workers), "workers):\n")
    print(round(tapply(tab$cpu_min_full, tab$block, sum), 1))
    cat("total CPU minutes:", round(sum(tab$cpu_min_full), 1), "\n")
  }
}
