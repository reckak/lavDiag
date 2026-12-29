# Checks of what the study has in addition to check.R: the item types ord2, ord2s, ord5, ord5s, two
# groups, and runs without ML scores (SIM_ML=0). Results in check_limits.log and, with SIM_LAVAAN_LIB
# (README.md, "Another lavaan"), check_limits_fork.log.
#   Rscript dev/simulations/item-fit-reference/check_limits.R > \
#     dev/simulations/item-fit-reference/check_limits.log
# Sequential, 6 to 8 minutes. Section 4 needs the .rds files of the earlier runs, which are not
# tracked: SIM_STORED is the directory that holds results/ and results_cran/ (default: the one of
# this script). Without them the section is left out, and the log says so.

source(file.path("dev", "simulations", "item-fit-reference", "common.R"))
fi_load()
cat("lavaan ", fi_lavaan()$version, " (", fi_lavaan()$source, ") - ", R.version.string, "\n", sep = "")
cells   <- fi_cells()
v       <- fi_variants()
cell_of <- function(design, cond = "correct") cells[cells$design == design & cells$cond == cond, ]
fit_of  <- function(cell, rep = 1L) {
  set.seed(fi_seed(cell, rep))
  gen <- fi_generate(cell)
  f   <- fi_try_fit(gen$data, cell)
  stopifnot(f$status == "ok")
  list(fit = f$fit, gen = gen, info = lavDiag::model_info(f$fit), factor = fi_structure(cell$model)$factor)
}
max_diff <- function(a, b) {
  stopifnot(identical(dim(a), dim(b)), identical(is.na(a), is.na(b)))
  max(abs(a - b), 0, na.rm = TRUE)
}
max_rel <- function(a, b) {
  stopifnot(length(a) == length(b), is.finite(a), is.finite(b))
  max(abs(as.vector(a) / as.vector(b) - 1))
}
as_groups <- function(x, G) if (G == 1L) list(x) else x           # lavInspect() of one group is no list
formats <- c("ord2", "ord2s", "ord5", "ord5s")
two     <- c("one06g2_cont_N600", "one06g2_ord_N600")

cat("\n1. Cells, generated data, and data simulated from a fit\n")
# The cells of the first runs as the code of that time made them: `idx` enters the seeds
old <- expand.grid(cond = c("correct", "quadratic", "ceiling", "crossload"), N = c(300L, 1000L),
                   type = c("cont", "ord"), model = c("one04", "one06", "one12", "three09"),
                   KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
old <- old[old$cond != "crossload" | old$model == "three09", ]
old <- data.frame(idx = seq_len(nrow(old)), id = paste0(old$model, "_", old$type, "_N", old$N, "_", old$cond),
                  design = paste0(old$model, "_", old$type, "_N", old$N), model = old$model,
                  J = c(one04 = 4L, one06 = 6L, one12 = 12L, three09 = 9L)[old$model], type = old$type,
                  N = old$N, cond = old$cond, size = unname(FI_SIZES[cbind(old$type, old$cond)]), row.names = NULL)
cat("   cells 1 to 52 as before:", identical(old, cells[1:52, ]), "- cells in all:", nrow(cells),
    "- ids unique:", !anyDuplicated(cells$id), "\n")
stopifnot(identical(old, cells[1:52, ]), nrow(cells) == 120L, !anyDuplicated(cells$id))
cat("   R by the number of units:", paste(names(table(fi_default_R(fi_units(cells)))), collapse = ", "),
    "- two groups:", unique(fi_default_R(fi_units(cells[fi_groups(cells$model) == 2L, ]))), "\n")

cat("   Generated data, 1e6 cases per group: largest difference of cumulative category proportions\n")
cat("   (continuous: means, variances) from the intended ones, by group; latent mean and SD:\n")
for (design in c(paste0("one06_", formats, "_N300"), two)) {
  cell <- cell_of(design)
  G    <- fi_groups(cell$model)
  l    <- fi_structure(cell$model)$lambda
  cell$N <- 1e6 * G
  set.seed(2)
  gen  <- fi_generate(cell)
  gid  <- fi_gid(cell)
  for (g in seq_len(G)) {
    y  <- as.matrix(gen$data[gid == g, ])
    m  <- if (g == 1L) c(0, 1) else FI_GROUP2
    mu <- l * m[1L]
    s2 <- l^2 * m[2L]^2 + 1 - l^2
    d  <- if (fi_is_ord(cell$type)) {
      K <- fi_n_cat(cell$type)
      p <- vapply(1:6, function(j) stats::pnorm((fi_thresholds(cell$type) - mu[j]) / sqrt(s2[j])), numeric(K - 1L))
      e <- vapply(1:6, function(j) cumsum(tabulate(y[, j], K) / 1e6)[-K], numeric(K - 1L))
      max(abs(p - e))
    } else {
      max(abs(colMeans(y) - mu), abs(apply(y, 2L, stats::var) - s2))
    }
    cat(sprintf("   %-17s group %d: %.4f; latent %.3f, %.3f%s\n", sub("_N.*", "", design), g, d,
                mean(gen$eta[gid == g, ]), stats::sd(gen$eta[gid == g, ]),
                if (fi_is_ord(cell$type)) {
                  paste0("; categories of y1: ", paste(round(100 * tabulate(y[, 1L]) / 1e6, 1), collapse = "/"), " %")
                } else ""))
    stopifnot(d < 0.005, abs(mean(gen$eta[gid == g, ]) - m[1L]) < 0.005)
  }
}
same <- vapply(c("quadratic", "ceiling"), function(cond) {
  x   <- lapply(c("correct", cond), function(k) {
    cell <- cell_of("one06g2_cont_N600", k)
    set.seed(1)
    as.matrix(fi_generate(cell)$data)
  })
  differ <- x[[1L]] != x[[2L]]
  !any(differ[301:600, ]) && !any(differ[, -6L]) && any(differ[1:300, 6L])
}, NA)
cat("   Two groups, same random numbers: a misfit changes only the target item in group 1:", all(same), "\n")
stopifnot(same)

cat("   Data simulated from a fit, 1e6 cases per group, against the model-implied values of lavaan by\n")
cat("   group: cumulative proportions and polychoric correlations (2e5 cases), or means and covariances;\n")
cat("   last column: the proportions or means of group 2 compared with those of group 1 (control)\n")
moments <- function(y, implied) {
  if (is.null(implied$th)) {
    return(c(max(abs(colMeans(y) - implied$mean)), max(abs(stats::cov(y) - implied$cov))))
  }
  K <- length(implied$th) / ncol(y) + 1
  p <- c(apply(y, 2L, function(x) cumsum(tabulate(x, K) / length(x))[-K]))
  r <- lavaan::lavCor(as.data.frame(y[1:2e5, ]), ordered = colnames(y))
  c(max(abs(p - stats::pnorm(implied$th))), max(abs(r - implied$cov)))
}
for (design in c(paste0("one06_", formats, "_N1000"), "one06g2_cont_N1000", "one06g2_ord_N1000")) {
  cell <- cell_of(design)
  G    <- fi_groups(cell$model)
  x    <- fit_of(cell)
  set.seed(3)
  y    <- fi_simulate(fi_params(x$fit), 1e6 * G)
  imp  <- as_groups(lavaan::lavInspect(x$fit, "implied"), G)
  for (g in seq_len(G)) {
    y_g <- y[(g - 1) * 1e6 + 1:1e6, ]
    d   <- moments(y_g, imp[[g]])
    cat(sprintf("   %-17s group %d: %.4f, %.4f%s\n", sub("_N.*", "", design), g, d[1L], d[2L],
                if (g == 2L) sprintf("; %.4f", moments(y_g, imp[[1L]])[1L]) else ""))
    stopifnot(d[1L] < 0.006, d[2L] < 0.02)
  }
}
cat("   Free parameters of the two-group models in group 2 that group 1 does not have, with estimates\n")
cat("   (N = 1000), and those that are equal in both groups:\n")
for (design in c("one06g2_cont_N1000", "one06g2_ord_N1000")) {
  fit  <- fit_of(cell_of(design))$fit
  pt   <- lavaan::parTable(fit)
  name <- paste0(pt$lhs, pt$op, pt$rhs)
  g2   <- pt$group == 2 & pt$free > 0
  only <- g2 & !name %in% name[pt$group == 1 & pt$free > 0]
  eq   <- g2 & pt$plabel %in% pt$rhs[pt$op == "=="]
  cat("   ", design, ": ", paste0(name[only], " = ", round(pt$est[only], 2), collapse = ", "), "\n      equal: ",
      paste(tapply(name[eq], pt$op[eq], length), names(tapply(name[eq], pt$op[eq], length)), collapse = ", "),
      "; free and not equal: ", paste(name[g2 & !eq & !only], collapse = ", "), "\n", sep = "")
}

cat("\n2. Two groups without equality constraints against one-group analyses of the data of each group\n")
cat("   The scores are not random: true latent values, and ML scores of each model. All 32 variants.\n")
cat("   The models are estimated separately, so estimates agree only up to the optimizer. Largest\n")
cat("   absolute difference of the estimates, largest relative difference of the statistics; and the\n")
cat("   same statistics when the one-group analysis gets the estimates of the two-group model:\n")
for (type in c("cont", "ord")) {
  cell <- cell_of(paste0("one06g2_", type, "_N600"))
  set.seed(fi_seed(cell, 1L))
  gen  <- fi_generate(cell)
  gid  <- fi_gid(cell)
  args <- list(fi_syntax(cell$model), std.lv = TRUE, meanstructure = TRUE)
  if (type == "ord") args <- c(args, list(ordered = names(gen$data)))
  both <- do.call(lavaan::cfa, c(args, list(data = cbind(gen$data, group = gid), group = "group")))
  info <- lavDiag::model_info(both)
  y    <- fi_fit_data(both)
  true <- cbind(as.data.frame(gen$eta), gen$data)
  fac  <- rep(1L, 6L)
  a <- list(true = fi_stats(fi_case(both, info, cbind(true, .gid = gid)), 600L, fac, 2L),
            ml   = fi_stats(fi_case_ml(both, info, y), 600L, fac, 2L))
  for (g in 1:2) {
    i   <- which(gid == g)
    one <- do.call(lavaan::cfa, c(args, list(data = gen$data[i, ])))
    pt  <- lavaan::parTable(both)
    est <- pt$est[pt$group == g]
    d   <- max(abs(est - lavaan::parTable(one)$est))
    # The one-group object with the estimates of the two-group model
    fixed <- one
    fixed@ParTable$est <- est
    fixed <- fi_fixed_object(fixed, gen$data[i, ])
    res <- lapply(list(own = one, same = fixed), function(f) {
      info1 <- lavDiag::model_info(f)
      b <- list(true = fi_stats(fi_case(f, info1, true[i, ]), 300L, fac),
                ml   = fi_stats(fi_case_ml(f, info1, fi_fit_data(f)), 300L, fac))
      vapply(names(b), function(k) max_rel(a[[k]][, (g - 1L) * 6L + 1:6, ], b[[k]]), 0)
    })
    cat(sprintf("   %-4s group %d: estimates %.1e; true %.1e, ml %.1e; same estimates: true %.1e, ml %.1e\n",
                type, g, d, res$own[["true"]], res$own[["ml"]], res$same[["true"]], res$same[["ml"]]))
    stopifnot(d < 1e-3, res$same[["true"]] < 1e-10)
  }
}

cat("\n3. Without ML scores (SIM_ML=0) against the same with them, both references, R = 19\n")
cat("   While the run without them goes on, factor_scores() is replaced by an error.\n")
for (id in c("one06_cont_N300_correct", "one06_ord_N300_correct", "one06_ord5s_N300_quadratic",
             "one06g2_cont_N600_quadratic", "one06g2_ord_N600_correct")) {
  cell <- cells[cells$id == id, ]
  a <- fi_one_dataset(cell, 1L, 19L)
  b <- testthat::with_mocked_bindings(
    fi_one_dataset(cell, 1L, 19L, ml = FALSE),
    factor_scores = function(...) stop("ML scores computed"), .package = "lavDiag"
  )
  same <- c(obs = identical(a$obs[, -1L, ], b$obs[, -1L, ]),
            p = identical(lapply(a$p, function(p) p[, -1L, ]), lapply(b$p, function(p) p[, -1L, ])),
            crit = identical(lapply(a$crit, function(p) p[, -1L, ]), lapply(b$crit, function(p) p[, -1L, ])),
            counts = identical(a[c("n_redrawn", "refit_redrawn", "warnings")],
                               b[c("n_redrawn", "refit_redrawn", "warnings")]) &&
              identical(lapply(a$n_nonfinite, `[`, -1L), lapply(b$n_nonfinite, `[`, -1L)))
  none <- all(is.na(b$obs[, 1L, ])) && all(is.na(unlist(lapply(b[c("p", "crit")], lapply, function(p) p[, 1L, ])))) &&
    is.null(b$rescored) && !any(grepl("ml", names(b$sec))) && !anyNA(b$p$refit[, -1L, ])
  cat(sprintf("   %-28s pv, pv1 and true identical (%s): %s; nothing stored for ml: %s\n", id,
              paste(names(same), collapse = ", "), paste(same, collapse = ", "), none))
  stopifnot(same, none)
}

cat("\n4. Dataset 1 of cells computed earlier, both references, R as stored\n")
stored <- Sys.getenv("SIM_STORED", FI_DIR)
for (f in c("results/one04_cont_N300_correct", "results/three09_cont_N300_quadratic",
            "results/one06_ord_N300_correct", "results_cran/one06_ord_N300_correct")) {
  file <- file.path(stored, paste0(f, ".rds"))
  if (!file.exists(file)) {
    cat("   ", f, ": not checked, no .rds file\n", sep = "")
    next
  }
  x   <- readRDS(file)
  lav <- fi_cell_lavaan(x)$version
  if (lav != fi_lavaan()$version) {
    cat("   ", f, ": not checked here, computed with lavaan ", lav, "\n", sep = "")
    next
  }
  d    <- fi_upgrade(Filter(function(d) d$rep == 1L, x$datasets)[[1L]])
  cell <- cells[cells$id == x$cell$id, ]
  stopifnot(fi_default_R(fi_units(cell)) == x$R, identical(cell$size, x$cell$size))
  new  <- fi_one_dataset(cell, 1L, x$R, references = names(d$p))
  what <- c("status", "obs", "p", "crit", "n_nonfinite", "n_redrawn", "refit_redrawn", "rescored", "n_patterns")
  what <- what[what %in% names(d)]
  same <- vapply(what, function(k) identical(d[[k]], new[[k]]), NA)
  cat("   ", f, ", R = ", x$R, ", references ", paste(names(d$p), collapse = " and "), ": identical ",
      paste0(what, " ", same, collapse = ", "), "\n", sep = "")
  stopifnot(same)
}

cat("\n5. Two groups: fi_with_data() against an object made through the interface of lavaan (replicate\n")
cat("   data), and the order of the cases when two replicates are stacked (observed value = prediction +\n")
cat("   residual; prediction from the score and the parameters of the case's group). Absolute differences:\n")
num <- function(a) as.matrix(as.data.frame(a)[vapply(a, is.numeric, NA)])
for (design in two) {
  cell <- cell_of(design)
  x    <- fit_of(cell)
  gid  <- fi_gid(cell)
  set.seed(11)
  y    <- fi_replicates(fi_params(x$fit), 600L, 2L)$y
  y1   <- y[1:600, ]
  # lavaan reads the groups from the data, here in an order in which they alternate
  mix  <- c(rbind(1:300, 301:600))
  fx   <- fi_fixed_object(x$fit, cbind(as.data.frame(y1), group = gid))
  fm   <- fi_fixed_object(x$fit, cbind(as.data.frame(y1), group = gid)[mix, ])
  fw   <- fi_with_data(x$fit, y1, gid)
  out  <- lapply(list(fw, fx, fm), function(f) {
    fs <- lavDiag::factor_scores(f, workers = 1L)
    pv <- lavDiag::plausible_values(f, n_draws = 2L, seed = 7)
    a  <- lavDiag::augment(f, data = pv[pv$.draw == 2L, ], ci = FALSE, se_yhat = FALSE, se_fs = FALSE)
    lapply(list(scores = fs, pv = pv, augment = a), function(z) num(z[names(z) != ".rid"]))
  })
  d <- vapply(names(out[[1L]]), function(k) {
    max(max_diff(out[[1L]][[k]], out[[2L]][[k]]), max_diff(out[[1L]][[k]], out[[3L]][[k]]))
  }, 0)
  # Predictions by hand
  est  <- lavaan::lavInspect(x$fit, "est")
  hand <- function(score, gid) {
    t(vapply(seq_along(gid), function(i) {
      e  <- est[[gid[i]]]
      mu <- drop(e$nu + e$lambda * score[i])
      if (is.null(e$tau)) return(c(mu, diag(e$theta)))
      s  <- sqrt(diag(e$theta))
      p1 <- stats::pnorm((e$tau[c(TRUE, FALSE)] - mu) / s)
      p2 <- stats::pnorm((e$tau[c(FALSE, TRUE)] - mu) / s) - p1
      m  <- p1 + 2 * p2 + 3 * (1 - p1 - p2)
      c(m, p1 + 4 * p2 + 9 * (1 - p1 - p2) - m^2)
    }, numeric(12L)))
  }
  g2 <- rep(gid, 2L)
  s  <- vapply(list(ml = fi_case_ml(x$fit, x$info, y), pv = fi_case_pv(x$fit, x$info, y)), function(case) {
    draws <- nrow(case$pred) / nrow(y)
    y_all <- unname(y[rep(seq_len(nrow(y)), draws), ])
    max(abs(case$pred + case$resid - y_all),
        abs(hand(case$score[, 1L], rep(g2, draws)) - cbind(case$pred, case$var)))
  }, 0)
  cat(sprintf("   %-17s fi_with_data(): scores %.1e, plausible values %.1e, augment() %.1e; stacked: ml %.1e, pv %.1e\n",
              design, d[["scores"]], d[["pv"]], d[["augment"]], s[["ml"]], s[["pv"]]))
  stopifnot(d < 1e-10, s < 1e-10)
}

cat("\n6. Refit reference and observed statistics against plain calls: lavaan::cfa(), plausible_values(),\n")
cat("   factor_scores() and one augment() per draw, item_bin_stat() for each item and group, pooled by\n")
cat("   hand. All 32 variants, 3 replicates. Relative differences:\n")
plain <- function(data, cell) {
  K    <- if (fi_is_ord(cell$type)) fi_n_cat(cell$type) else NA
  G    <- fi_groups(cell$model)
  args <- list(fi_syntax(cell$model), data = data, std.lv = TRUE)
  args <- c(args, if (is.na(K)) list(meanstructure = TRUE) else list(ordered = names(data)))
  if (G == 2L) {
    args$data$g <- rep(c("a", "b"), each = nrow(data) / 2)
    args <- c(args, list(group = "g", group.equal = c("loadings", "intercepts", if (!is.na(K)) "thresholds")))
  }
  fit  <- do.call(lavaan::cfa, args)
  one  <- function(scores) {
    a <- as.data.frame(lavDiag::augment(fit, data = scores, ci = FALSE, se_yhat = FALSE, se_fs = FALSE))
    do.call(rbind, lapply(seq_len(G), function(g) {
      a_g <- a[a$.gid == g, ]
      t(vapply(names(data), function(j) {
        w <- if (is.na(K)) {
          rep(as_groups(lavaan::lavInspect(fit, "est"), G)[[g]]$theta[j, j], nrow(a_g))
        } else {
          pr <- as.matrix(a_g[paste0(".pr_X", seq_len(K), "__", j)])
          drop(pr %*% seq_len(K)^2) - drop(pr %*% seq_len(K))^2
        }
        vapply(seq_len(nrow(v)), function(k) {
          by <- if (v$by[k] == "pred") a_g[[paste0(".yhat_", j)]] else a_g$f1
          nb <- if (v$n_bins[k] == "auto") "auto" else as.numeric(v$n_bins[k])
          item_bin_stat(a_g[[paste0(".resid_", j)]], by, nb, v$method[k], w)[[v$stat[k]]]
        }, 0)
      }, numeric(nrow(v))))
    }))
  }
  pv     <- lavDiag::plausible_values(fit, n_draws = FI_N_DRAWS)
  draws  <- lapply(seq_len(FI_N_DRAWS), function(d) one(pv[pv$.draw == d, ]))
  rmsd   <- v$stat == "rmsd"
  pooled <- Reduce(`+`, draws) / FI_N_DRAWS
  pooled[, rmsd] <- sqrt(Reduce(`+`, lapply(draws, function(x) x^2)) / FI_N_DRAWS)[, rmsd]
  list(ml = one(lavDiag::factor_scores(fit, workers = 1L)), pv = pooled, pv1 = draws[[1L]])
}
for (design in c(paste0("one06_", formats, "_N300"), two)) {
  cell <- cell_of(design)
  # the first dataset without unusable replicates, because the plain loop draws none again
  for (rep in 1:50) {
    set.seed(fi_seed(cell, rep))
    d <- fi_generate(cell)$data
    f <- fi_try_fit(d, cell)
    if (f$status != "ok") next
    par <- fi_params(f$fit)
    ref <- list(fi_replicates(par, cell$N, 3L))
    set.seed(21)
    x <- fi_reference_refit(ref, par, lavDiag::model_info(f$fit), cell, rep(1L, 6L), function(step, expr) expr)
    if (!sum(x$redrawn)) break
  }
  stopifnot(sum(x$redrawn) == 0)
  # Relative difference; a value that is not finite must be so in both
  rel <- function(a, b) {
    stopifnot(identical(is.finite(a), unname(is.finite(b))))
    ok <- is.finite(a)
    max(abs(a[ok] / b[ok] - 1))
  }
  set.seed(21)
  worst <- c(ml = 0, pv = 0, pv1 = 0)
  for (r in 1:3) {
    p <- plain(as.data.frame(ref[[1L]]$y[(r - 1) * cell$N + seq_len(cell$N), ]), cell)
    for (k in names(p)) worst[k] <- max(worst[k], rel(x$stats[[k]][r, , ], p[[k]]))
  }
  # Observed statistics as fi_one_dataset() stores them
  o <- fi_one_dataset(cell, rep, 0L)$obs
  set.seed(fi_seed(cell, rep) + 500000000L)
  p <- plain(d, cell)
  observed <- max(vapply(names(p), function(k) rel(o[, match(k, FI_KINDS), ], p[[k]]), 0))
  cat(sprintf("   %-17s replicates: ml %.1e, pv %.1e, pv1 %.1e; observed: %.1e (%d units)\n", design,
              worst[["ml"]], worst[["pv"]], worst[["pv1"]], observed, nrow(o)))
  stopifnot(worst < 1e-8, observed < 1e-8, nrow(o) == fi_units(cell))
}

cat("\n7. Two groups, a category that is absent in one group only\n")
cell <- cell_of("one06g2_ord_N600")
x    <- fit_of(cell)
y    <- fi_simulate(fi_params(x$fit), 600L)
full <- fi_all_categories(y, fi_params(x$fit))
y[301:600, 2L] <- pmin(y[301:600, 2L], 2)
cat("   before:", full, "- noticed in the replicate:", !fi_all_categories(y, fi_params(x$fit)),
    "- status of the dataset:", fi_try_fit(as.data.frame(y), cell)$status, "\n")
stopifnot(full, !fi_all_categories(y, fi_params(x$fit)),
          fi_try_fit(as.data.frame(y), cell)$status == "missing category")
cat("\nAll checks passed.\n")
