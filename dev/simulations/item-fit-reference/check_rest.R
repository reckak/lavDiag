# Checks of rest_stat.R (results in check_rest.log, summary in README.md, "Pilot: the item against
# the other items").
#   SIM_LAVAAN_LIB=<library with the fork> Rscript dev/simulations/item-fit-reference/check_rest.R > \
#     dev/simulations/item-fit-reference/check_rest.log
# Sequential, 8 minutes.

source(file.path("dev", "simulations", "item-fit-reference", "common.R"))
source(file.path(FI_DIR, "rest_stat.R"))
fi_load()
cat("lavaan ", fi_lavaan()$version, " (", fi_lavaan()$source, ") - ", R.version.string, "\n", sep = "")
cells  <- fi_cells()
fit_of <- function(design) {
  cell <- cells[cells$design == design & cells$cond == "correct", ]
  for (rep in 1:50) {
    set.seed(fi_seed(cell, rep))
    f <- fi_try_fit(fi_generate(cell)$data, cell)
    if (f$status == "ok") return(list(par = fi_params(f$fit), y = fi_fit_data(f$fit), rep = rep))
  }
}
key <- function(y) do.call(paste, as.data.frame(y))

cat("\n1. Conditional mean m and variance v of an item given the other items, against brute force\n")
cat("   Ordinal: cases simulated from a fitted model, grouped by the responses to the other items.\n")
cat("   Largest difference, and the differences of the means in standard errors:\n")
brute <- function(design, n_block, blocks, items, top) {
  par <- fit_of(design)$par
  J   <- length(par$ov)
  set.seed(4)
  # Sums of y^0, y^1, y^2 per item and pattern of the others, over blocks of cases
  sums <- NULL
  for (b in seq_len(blocks)) {
    y <- fi_simulate(par, n_block)
    code <- drop((y - 1) %*% 3^(seq_len(J) - 1))
    s <- lapply(items, function(j) {
      other <- code - (y[, j] - 1) * 3^(j - 1) + 1                     # code with item j in category 1
      vapply(1:3, function(c) tabulate(other[y[, j] == c], 3^J), numeric(3^J))
    })
    sums <- if (is.null(sums)) s else Map(`+`, sums, s)
  }
  out <- do.call(rbind, lapply(seq_along(items), function(i) {
    j   <- items[i]
    n   <- rowSums(sums[[i]])
    use <- utils::head(order(-n), min(top, sum(n > 0)))
    pat <- vapply(seq_len(J), function(k) ((use - 1) %/% 3^(k - 1)) %% 3 + 1, numeric(length(use)))
    x   <- rest_moments(par, matrix(pat, ncol = J))
    p   <- sums[[i]][use, ] / n[use]
    mu  <- drop(p %*% 1:3)
    data.frame(item = j, n = n[use], m = x$m[, j], v = x$v[, j], mean = mu, var = drop(p %*% (1:3)^2) - mu^2)
  }))
  z <- (out$mean - out$m) / sqrt(out$v / out$n)
  cat(sprintf(paste0("   %s, %.0fe6 cases, %d items x %d patterns (%d to %d cases each): mean %.4f, variance %.4f;",
                     " z: SD %.2f, largest %.2f\n"), design, n_block * blocks / 1e6, length(items), nrow(out) / length(items),
              min(out$n), max(out$n), max(abs(out$mean - out$m)), max(abs(out$var - out$v)), stats::sd(z), max(abs(z))))
  stopifnot(max(abs(z)) < 4.5)
}
brute("one04_ord_N1000", 2e6, 5L, 1:4, 27L)
brute("three09_ord_N1000", 2e6, 10L, c(1L, 3L, 8L), 8L)
cat("   Continuous: regression of the item on the other items, 1e6 simulated cases. Largest difference\n")
cat("   of the fitted values from m (in 1000 cases) and of the residual variance from v:\n")
for (design in c("one04_cont_N300", "three09_cont_N300")) {
  par <- fit_of(design)$par
  set.seed(5)
  y   <- fi_simulate(par, 1e6)
  x   <- rest_moments(par, y)
  d   <- vapply(seq_len(ncol(y)), function(j) {
    f <- stats::lm.fit(cbind(1, y[, -j]), y[, j])
    c(max(abs(f$fitted.values - x$m[, j])[1:1000]), abs(mean(f$residuals^2) - x$v[1L, j]))
  }, numeric(2L))
  cat(sprintf("   %s: %.4f, %.4f\n", design, max(d[1L, ]), max(d[2L, ])))
  stopifnot(d < 0.02)
}

cat("\n2. Correct model with the true parameters, 1e6 cases: mean residual overall and in 10 bins, in\n")
cat("   standard errors, largest over the items. Control: the residual y - E[y | score], with the mean\n")
cat("   of p(eta | other items) as the score, i.e. a score without the item plugged into the curve:\n")
true_par <- function(model, type) {
  s  <- fi_structure(model)
  J  <- length(s$factor)
  ov <- paste0("y", seq_len(J))
  lv <- paste0("f", seq_len(ncol(s$phi)))
  L  <- matrix(0, J, length(lv), dimnames = list(ov, lv))
  L[cbind(seq_len(J), s$factor)] <- s$lambda
  list(ov = ov, lv = lv, lambda = L, nu = rep(0, J), theta = diag(1 - s$lambda^2),
       tau = if (fi_is_ord(type)) rep(list(fi_thresholds(type)), J), alpha = rep(0, length(lv)), phi = s$phi)
}
z_bins <- function(r, v, by) {
  b <- item_bin_stat(r, by, 10, var = v)
  c(overall = abs(sum(r)) / sqrt(sum(v)), bins = max(abs(b$bins$z)), d = max(abs(b$bins$d)))
}
for (model in c("one04", "one12", "three09")) for (type in c("cont", "ord")) {
  n   <- if (model == "one12" && type == "ord") 1e5 else 1e6
  par <- true_par(model, type)
  set.seed(6)
  y   <- fi_simulate(par, n)
  # Blocks of cases: the patterns of 12 items do not fit into memory at once
  blocks <- split(seq_len(n), ceiling(seq_len(n) / 1e4))
  if (type == "cont" || model != "one12") blocks <- list(seq_len(n))
  x   <- lapply(blocks, function(i) rest_moments(par, y[i, , drop = FALSE]))
  x   <- lapply(stats::setNames(nm = c("m", "v")), function(k) do.call(rbind, lapply(x, `[[`, k)))
  z   <- vapply(seq_len(ncol(y)), function(j) z_bins(y[, j] - x$m[, j], x$v[, j], x$m[, j]), numeric(3L))
  control <- ""
  if (model == "one04" && type == "ord") {
    # E[eta | other items] of item 4 by the same grid; the curve at that score
    g    <- rest_grid(par)
    pr   <- function(j, eta) {
      cum <- outer(eta, par$tau[[j]], function(e, t) stats::pnorm((t - par$lambda[j, 1L] * e) / sqrt(par$theta[j, j])))
      cbind(cum, 1) - cbind(0, cum)
    }
    like <- exp(g$logw)
    pats <- unique(y[, 1:3])
    eap  <- apply(pats, 1L, function(p) {
      w <- like
      for (k in 1:3) w <- w * pr(k, g$eta[, 1L])[, p[k]]
      sum(w * g$eta[, 1L]) / sum(w)
    })
    p4   <- pr(4L, eap)
    f    <- drop(p4 %*% 1:3)
    i    <- match(key(y[, 1:3]), key(pats))
    zc   <- z_bins(y[, 4L] - f[i], (drop(p4 %*% (1:3)^2) - f^2)[i], f[i])
    control <- sprintf("; control, item 4: %.0f, largest mean residual in a bin %.3f", zc[["bins"]], zc[["d"]])
  }
  cat(sprintf("   %-7s %-4s %.0e cases: overall %.2f, bins %.2f; largest mean residual in a bin %.4f%s\n", model, type,
              n, max(z["overall", ]), max(z["bins", ]), max(z["d", ]), control))
  stopifnot(z["overall", ] < 4.5, z["bins", ] < 4.5)
}

cat("\n3. rest_stats() against item_bin_stat() on y - m, v and m; one dataset, all items, 16 variants\n")
v <- fi_stat_variants()
for (design in c("one04_ord_N300", "one12_ord_N300", "three09_ord_N300", "one06_cont_N300")) {
  f <- fit_of(design)
  x <- rest_moments(f$par, f$y)
  s <- rest_stats(f$par, f$y)
  p <- t(vapply(seq_len(ncol(f$y)), function(j) vapply(seq_len(nrow(v)), function(k) {
    nb <- if (v$n_bins[k] == "auto") "auto" else as.numeric(v$n_bins[k])
    item_bin_stat(f$y[, j] - x$m[, j], x$m[, j], nb, v$method[k], x$v[, j])[[v$stat[k]]]
  }, 0), numeric(nrow(v))))
  # Cases with the same responses to the other items must be tied exactly
  ties <- all(vapply(seq_len(ncol(f$y)), function(j) length(unique(x$m[, j])) <= nrow(unique(f$y[, -j])), NA))
  cat(sprintf("   %-17s largest relative difference %.1e; equal patterns have equal m: %s\n", design,
              max(abs(s / p - 1)), ties))
  stopifnot(max(abs(s / p - 1)) < 1e-10, ties)
}

cat("\n4. Nodes of the grid: largest absolute difference of m and v and largest relative difference of the\n")
cat("   statistics in 5 and 10 bins from a finer grid (three factors: 41 nodes, |z| <= 6; one factor: 401\n")
cat("   nodes, |z| <= 8); seconds for one dataset\n")
bins <- which(v$method == "bins" & v$n_bins %in% c("5", "10"))
nodes_check <- function(design, fine, tries) {
  f  <- fit_of(design)
  x0 <- rest_moments(f$par, f$y, nodes = fine[1L], limit = fine[2L])
  s0 <- rest_stats(f$par, f$y, nodes = fine[1L], limit = fine[2L])
  for (g in tries) {
    t0 <- proc.time()[["elapsed"]]
    s  <- rest_stats(f$par, f$y, nodes = g[1L], limit = g[2L])
    t1 <- proc.time()[["elapsed"]] - t0
    x  <- rest_moments(f$par, f$y, nodes = g[1L], limit = g[2L])
    used <- identical(unname(g), unname(REST_NODES[[if (length(f$par$lv) == 1L) "one" else "more"]]))
    cat(sprintf("   %-18s %3.0f nodes, |z| <= %.0f: m %.1e, v %.1e, statistics %.1e; %.1f s%s\n", design, g[1L], g[2L],
                max(abs(x$m - x0$m)), max(abs(x$v - x0$v)), max(abs(s[, bins] / s0[, bins] - 1)), t1,
                if (used) " (used)" else ""))
  }
}
nodes_check("one12_ord_N1000", c(401, 8), list(c(31, 6), c(61, 6), c(121, 6)))
nodes_check("three09_ord_N300", c(41, 6), list(c(11, 5), c(15, 5), c(21, 5), c(25, 5), c(25, 6)))
nodes_check("three09_ord_N1000", c(41, 6), list(c(15, 5), c(21, 5), c(25, 5)))
cat("\nAll checks passed.\n")
