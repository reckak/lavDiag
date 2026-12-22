# Prototype of the asymptotic reference band for hopper_plot().
# Not package code: a sketch for the design proposal. Run from the repository
# root:  Rscript dev/simulations/hopper-reference/prototype_reference.R
#
# Residuals e = s - sigma(theta_hat) of a correct model satisfy
#   acov(e) = Q acov(s) Q',  Q = I - Delta A0^{-1} Delta' W
# (Ogasawara, 2001; Maydeu-Olivares, 2017, Psychometrika 82, 533-558), the
# matrix behind the standard errors of lavaan::lavResiduals(). Everything is
# taken from exported lavaan functions (lavTech()).

suppressMessages(library(lavaan))

.bdiag <- function(l) {
  n <- sum(vapply(l, nrow, 1L)); M <- matrix(0, n, n); o <- 0L
  for (x in l) { i <- o + seq_len(nrow(x)); M[i, i] <- x; o <- o + nrow(x) }
  M
}
.as_mat <- function(w) if (is.matrix(w)) w else diag(as.numeric(w), nrow = length(w))

# Covariance matrix of the Bentler residual correlations of all variable pairs
# (all groups stacked) and the index of the pairs.
#   gamma = "data":  acov(s) from the data (ADF fourth moments for continuous
#                    indicators, the NACOV of thresholds/polychorics otherwise)
#   gamma = "model": normal-theory acov(s) at the fitted model (continuous only)
resid_cor_acov <- function(fit, gamma = c("data", "model")) {
  gamma <- match.arg(gamma)
  ng  <- lavInspect(fit, "ngroups")
  n_g <- unlist(lavTech(fit, "nobs")); N <- sum(n_g)
  opt <- lavInspect(fit, "options")
  est <- opt$estimator
  # Weight matrix W: for least-squares estimators the weight of the fit
  # function; for ML the h1 information of the type the fit is set to
  # ("observed" for MLR and for missing = "ml", otherwise "expected"), as in
  # lavaan's lav_residuals_acov().
  W <- if (est %in% c("DWLS", "ULS", "WLS")) lavTech(fit, "wls.v") else
    lavTech(fit, paste0("h1.information.", opt$information[1]))
  W <- lapply(W, .as_mat)
  if (est %in% c("DWLS", "ULS")) W <- lapply(W, function(w) diag(diag(w), nrow = nrow(w)))
  G <- if (gamma == "data") lapply(lavTech(fit, "gamma"), .as_mat) else lapply(W, solve)
  D <- do.call(rbind, lavTech(fit, "delta"))
  W_all <- .bdiag(lapply(seq_len(ng), function(g) n_g[g] / N * W[[g]]))
  # (Delta' W Delta)^{-1} from the same W; with equality constraints it is
  # K (K' Delta' W Delta K)^{-1} K', K being a basis of the null space of the
  # constraint Jacobian.
  K <- lavTech(fit, "constraints.nullspace")
  if (!is.matrix(K) || nrow(K) != ncol(D)) K <- diag(ncol(D))
  A0_inv <- K %*% solve(crossprod(K, crossprod(D, W_all %*% D) %*% K), t(K))
  Q <- diag(nrow(D)) - D %*% A0_inv %*% t(D) %*% W_all
  acov <- Q %*% .bdiag(lapply(seq_len(ng), function(g) G[[g]] / n_g[g])) %*% t(Q)

  # rows of the off-diagonal (co)variances, rescaled to the Bentler metric
  rn <- lavTech(fit, "delta.rownames"); ss <- lavTech(fit, "sampstat")
  gl <- lavInspect(fit, "group.label"); if (length(gl) == 0L) gl <- "1"
  off <- 0L; idx <- list()
  for (g in seq_len(ng)) {
    vn <- colnames(lavResiduals(fit, drop_list_single_group = FALSE)[[g]]$cov)
    sv <- stats::setNames(diag(ss[[g]]$cov), vn)
    parts <- strsplit(rn[[g]], "~~", fixed = TRUE)
    is_pair <- vapply(parts, function(p) length(p) == 2L && p[1] != p[2], logical(1))
    v1 <- vapply(parts[is_pair], `[`, "", 1L); v2 <- vapply(parts[is_pair], `[`, "", 2L)
    idx[[g]] <- data.frame(group = gl[g], v1 = pmin(v1, v2), v2 = pmax(v1, v2),
                           row = off + which(is_pair), scale = 1 / sqrt(sv[v1] * sv[v2]))
    off <- off + length(rn[[g]])
  }
  idx <- do.call(rbind, idx)
  V <- acov[idx$row, idx$row, drop = FALSE] * tcrossprod(idx$scale)
  list(V = (V + t(V)) / 2, pairs = idx[, c("group", "v1", "v2")])
}

# Reference for the ordered absolute residual correlations: median, pointwise
# band and simultaneous band (global rank envelope; Myllymaki et al., 2017,
# JRSS B 79, 381-404) over the n_max largest values of each group.
hopper_reference <- function(fit, n_max = 15, level = 0.95, n_draws = 10000,
                             gamma = "data") {
  a <- resid_cor_acov(fit, gamma)
  ev <- eigen(a$V, symmetric = TRUE)
  root <- ev$vectors %*% (sqrt(pmax(ev$values, 0)) * t(ev$vectors))
  Z <- matrix(stats::rnorm(n_draws * ncol(a$V)), n_draws) %*% root
  groups <- unique(a$pairs$group)
  S <- lapply(groups, function(g) {
    Zg <- abs(Z[, a$pairs$group == g, drop = FALSE])
    k <- min(n_max, ncol(Zg))
    t(apply(Zg, 1L, sort, decreasing = TRUE))[, seq_len(k), drop = FALSE]
  })
  M <- do.call(cbind, S)                       # draws x (groups * ranks)
  lo_rank <- apply(M, 2L, rank, ties.method = "min")
  hi_rank <- n_draws + 1L - apply(M, 2L, rank, ties.method = "max")
  depth <- apply(pmin(lo_rank, hi_rank), 1L, min)
  kk <- max(1L, as.integer(stats::quantile(depth, 1 - level, type = 1)))
  srt <- apply(M, 2L, sort)
  data.frame(
    group = rep(groups, vapply(S, ncol, 1L)),
    rank = unlist(lapply(S, function(s) seq_len(ncol(s)))),
    median = apply(M, 2L, stats::median),
    pw_lower = apply(M, 2L, stats::quantile, (1 - level) / 2),
    pw_upper = apply(M, 2L, stats::quantile, 1 - (1 - level) / 2),
    sim_lower = srt[kk, ], sim_upper = srt[n_draws + 1L - kk, ]
  )
}

if (sys.nframe() == 0L) {
  suppressMessages(library(ggplot2))
  HS <- " visual =~ x1 + x2 + x3; textual =~ x4 + x5 + x6; speed =~ x7 + x8 + x9 "
  fit <- cfa(HS, data = HolzingerSwineford1939)

  # check against lavaan: the normal-theory version reproduces the standard
  # errors of lavResiduals(h1_acov = "structured")
  a <- resid_cor_acov(fit, "model")
  se <- lavResiduals(fit, se = TRUE, h1_acov = "structured")$cov.se
  cat("max |SE - lavResiduals SE|:",
      max(abs(sqrt(diag(a$V)) - se[cbind(a$pairs$v1, a$pairs$v2)])), "\n")

  set.seed(1)
  t0 <- proc.time()[["elapsed"]]
  ref <- hopper_reference(fit, n_max = 15)
  cat("reference computed in", round(proc.time()[["elapsed"]] - t0, 2), "s\n")
  print(ref, digits = 3)

  r <- lavResiduals(fit, type = "cor.bentler")$cov
  obs <- data.frame(v1 = rownames(r)[row(r)[upper.tri(r)]], v2 = colnames(r)[col(r)[upper.tri(r)]],
                    cor = r[upper.tri(r)])
  obs <- obs[order(-abs(obs$cor)), ][1:15, ]
  obs$rank <- 1:15; obs$pair <- factor(paste0(obs$v1, "-", obs$v2), levels = paste0(obs$v1, "-", obs$v2))
  obs$sign <- ifelse(obs$cor < 0, "Negative", "Positive")
  d <- merge(obs, ref, by = "rank")
  p <- ggplot(d, aes(x = pair, y = abs(cor), group = 1)) +
    geom_ribbon(aes(ymin = sim_lower, ymax = sim_upper), fill = "grey60", alpha = 0.25) +
    geom_ribbon(aes(ymin = pw_lower, ymax = pw_upper), fill = "grey40", alpha = 0.30) +
    geom_line(aes(y = median), linetype = "dashed", colour = "grey30") +
    geom_line() + geom_point(aes(colour = sign), size = 4) +
    labs(x = "Variable pair", y = "Absolute residual correlation", colour = "Sign",
         title = "Prototype: hopper plot with an asymptotic reference",
         subtitle = "Dashed: reference median; dark band: pointwise 95 %; light band: simultaneous 95 %") +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
  ggsave("dev/simulations/hopper-reference/prototype_reference.png", p, width = 8, height = 5, dpi = 120)
}
