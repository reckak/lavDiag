# Cells, data, statistics and analysis of one dataset for the comparison of statistics of item fit (README.md, which
# has the formulas). Sourced by all other scripts; run from the repository root. Sourcing it needs base R only; lavaan
# is needed where datasets are analysed. lavDiag is not used.

FS_DIR <- file.path("dev", "simulations", "item-fit-statistics")

# Generator, fit, parameters, simulation from a fit and binned statistic of ../item-fit-reference/ (names with fi_ and
# FI_). The file sources binned_stat.R itself and only defines functions and constants.
source(file.path("dev", "simulations", "item-fit-reference", "common.R"))
FS_FILES <- c(file.path(FI_DIR, c("binned_stat.R", "common.R")), file.path(FS_DIR, "common.R"))

# Settings and versions ---------------------------------------------------------------

fs_env_int <- function(name, default = NA) {
  x <- suppressWarnings(as.integer(Sys.getenv(name, as.character(default))))
  if (is.na(x) || x < 1L) stop(name, " must be a positive whole number.", call. = FALSE)
  x
}

# Directory of the results: SIM_OUT (default "results") in the directory of the study, or in the directory SIM_ROOT,
# for trials outside the repository
fs_out_dir <- function() {
  out <- Sys.getenv("SIM_OUT", "results")
  if (!grepl("^results[A-Za-z0-9_]*$", out)) {
    stop("SIM_OUT must be the name of a directory that starts with `results`, without a path.", call. = FALSE)
  }
  file.path(Sys.getenv("SIM_ROOT", FS_DIR), out)
}

# What the results depend on: the version of lavaan and the MD5 sum of the code. Line endings do not matter.
fs_versions <- function() list(lavaan = as.character(utils::packageVersion("lavaan")), code = fs_code())
fs_code <- function() {
  tmp <- tempfile()
  on.exit(unlink(tmp))
  con <- file(tmp, "wb")
  for (f in FS_FILES) writeLines(c(f, readLines(f, warn = FALSE)), con, sep = "\n", useBytes = TRUE)
  close(con)
  unname(tools::md5sum(tmp))
}

# Start `workers` processes that hold lavaan and the code of the study
fs_cluster <- function(workers) {
  cores <- as.integer(parallelly::availableCores())
  if (workers > cores) {
    message("SIM_WORKERS = ", workers, ", but only ", cores, " cores are available: using ", cores, ".")
    workers <- cores
  }
  cl <- parallel::makePSOCKcluster(workers)
  loaded <- tryCatch(parallel::clusterCall(cl, function(wd, file) {
    setwd(wd)
    sys.source(file, envir = globalenv())
    loadNamespace("lavaan")
    get("fs_versions", envir = globalenv())()
  }, getwd(), file.path(FS_DIR, "common.R")), error = function(e) {
    parallel::stopCluster(cl)
    stop(e)
  })
  if (!all(vapply(loaded, identical, NA, fs_versions()))) {
    parallel::stopCluster(cl)
    stop("The workers loaded another lavaan or other code than the main process.", call. = FALSE)
  }
  cl
}

# Cells -------------------------------------------------------------------------------

FS_R <- 99L                                       # datasets of the reference in part 2
# Conditions; the position enters the seeds: append, never insert or reorder
FS_CONDS <- c("correct", "quadratic", "ceiling", "cubic", "wave", "twobad", "skewf1", "skewf2", "corerr", "t5err",
              "skewerr", "skewquad")
FS_CONT_ONLY <- c("t5err", "skewerr")
FS_ONE_BAD   <- c("quadratic", "ceiling", "cubic", "wave")     # one misfitting item, everything else as in the model

# One row per cell. `design_idx` and `cond_idx` enter the seeds, so the order of the designs must not change. A cell of
# part 1 holds all conditions of its design (`cond` = "all"), one of part 2 a single one.
fs_cells <- function() {
  d <- expand.grid(N = c(300L, 1000L), type = c("cont", "ord", "ord2s", "ord5", "ord5s"),
                   model = c("one04", "one06", "one12"), KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  d <- data.frame(design_idx = seq_len(nrow(d)), design = paste(d$model, d$type, paste0("N", d$N), sep = "_"),
                  d[c("model", "type", "N")], J = fi_items(d$model))
  part2 <- do.call(rbind, lapply(c("correct", "quadratic", "ceiling", "skewf1", "skewquad"), function(cond) {
    data.frame(part = 2L, d[cond == "correct" | d$type %in% c("cont", "ord", "ord5"), ], cond = cond)
  }))
  g <- rbind(data.frame(part = 1L, d, cond = "all"), part2)
  g$id <- paste0("p", g$part, "_", g$design, ifelse(g$part == 1L, "", paste0("_", g$cond)))
  rownames(g) <- NULL
  g[c("id", "part", "design_idx", "design", "model", "type", "N", "J", "cond")]
}

# Conditions of a cell and the number of datasets of each: at most `limit` (SIM_DATASETS)
fs_conds <- function(cell, limit = 1000L) {
  conds <- if (cell$part == 2L) cell$cond else if (cell$type == "cont") FS_CONDS else setdiff(FS_CONDS, FS_CONT_ONLY)
  most  <- if (cell$part == 1L) c(1000L, 300L) else c(200L, 100L)
  stats::setNames(pmin(ifelse(conds == "correct", most[1L], most[2L]), limit), conds)
}

# Items that do not follow the model
fs_bad_items <- function(cond, J) {
  if (cond %in% c(FS_ONE_BAD, "skewquad")) J else if (cond == "twobad") c(J - 1L, J) else integer()
}

# Different for every part, design, condition and dataset (up to 1000); at most 1,230,121,000. Other studies of item
# fit use no seeds in this range.
fs_seed <- function(cell, cond, dataset) {
  1000000000L + 100000000L * cell$part + 1000000L * cell$design_idx + 10000L * match(cond, FS_CONDS) +
    as.integer(dataset)
}

# Data --------------------------------------------------------------------------------

fs_size <- function(type, cond) FI_SIZES[[if (fi_is_ord(type)) "ord" else "cont", cond]]

#' One dataset of a condition
#'
#' `correct`, `quadratic` and `ceiling` come from fi_generate(). The others are y = sys + e with the same loadings and
#' thresholds and errors with variance 1 - lambda^2. In `cubic` and `wave` the nonlinear part is added to
#' lambda * x, so that Var(y) is larger than 1.
#'
#' @return Data frame of the items y1, ..., yJ.
fs_generate <- function(cell, cond) {
  if (cond %in% c("correct", "quadratic", "ceiling")) {
    return(fi_generate(list(model = cell$model, type = cell$type, N = cell$N, J = cell$J, cond = cond,
                            size = fs_size(cell$type, cond)))$data)
  }
  N <- cell$N
  J <- cell$J
  l <- fi_structure(cell$model)$lambda
  share <- fs_size(cell$type, "quadratic")
  a     <- sqrt(share) * l[J]
  x <- switch(cond, skewf1 = , skewquad = fs_std_chisq(N, 8), skewf2 = fs_std_chisq(N, 2), stats::rnorm(N))
  e <- matrix(switch(cond, t5err = stats::rt(N * J, 5) / sqrt(5 / 3), skewerr = fs_std_chisq(N * J, 8),
                     stats::rnorm(N * J)), N)
  if (cond == "corerr") e[, 2L] <- 0.3 * e[, 1L] + sqrt(1 - 0.3^2) * e[, 2L]
  sys <- outer(x, l)
  if (cond == "cubic")  sys[, J] <- l[J] * x + a * (x^3 - 3 * x) / sqrt(6)
  if (cond == "wave")   sys[, J] <- l[J] * x + 2 * a / FS_WAVE_SD * sin(4 * x)
  if (cond %in% c("twobad", "skewquad")) for (j in fs_bad_items(cond, J)) {
    sys[, j] <- l[j] * (sqrt(1 - share) * x + sqrt(share) * (x^2 - 1) / sqrt(2))
  }
  y <- sys + e * rep(sqrt(1 - l^2), each = N)
  if (fi_is_ord(cell$type)) y <- matrix(findInterval(y, fi_thresholds(cell$type)) + 1, N)
  colnames(y) <- paste0("y", seq_len(J))
  as.data.frame(y)
}
fs_std_chisq <- function(n, df) (stats::rchisq(n, df) - df) / sqrt(2 * df)
# SD of the part of sin(4x) that is orthogonal to 1 and x, x ~ N(0, 1): E sin(4x) = 0, Var sin(4x) = (1 - exp(-32)) / 2
# and E x sin(4x) = 4 exp(-8)
FS_WAVE_SD <- sqrt((1 - exp(-32)) / 2 - (4 * exp(-8))^2)

# Statistics --------------------------------------------------------------------------

FS_DRAWS <- 30L                                   # draws per case; pv5 uses the first five
FS_X   <- (-60:60) / 10
FS_PHI <- stats::dnorm(FS_X) / sum(stats::dnorm(FS_X))

# Share of the interval of every node that lies in each of B equiprobable bins of N(0, 1), nodes x bins
fs_shares <- function(B) {
  edge <- stats::qnorm(seq(0, 1, length.out = B + 1L))
  # Share of the interval below every edge: 0 for the first edge (-Inf) and 1 for the last (Inf), so that the outer
  # nodes belong wholly to the outer bins
  below <- vapply(edge, function(e) pmin(pmax((e - (FS_X - 0.05)) / 0.1, 0), 1), FS_X)
  below[, -1L] - below[, -(B + 1L)]
}
FS_S10 <- fs_shares(10L)
FS_S20 <- fs_shares(20L)

# Orthonormal Hermite polynomials 2 to 4
fs_hermite <- function(x) cbind((x^2 - 1) / sqrt(2), (x^3 - 3 * x) / sqrt(6), (x^4 - 6 * x^2 + 3) / sqrt(24))
FS_H <- fs_hermite(FS_X)

# Parameters of the one-factor model as vectors (tau: list), from fi_params(). The factor is turned so that most
# loadings are positive: the odd scores (u3, l3) of different fits would otherwise not be comparable.
fs_par <- function(par) {
  lambda <- par$lambda[, 1L]
  list(nu = unname(par$nu), lambda = unname(if (sum(lambda) < 0) -lambda else lambda), theta = unname(diag(par$theta)),
       tau = unname(par$tau))
}

#' Item j at the values `x` of the factor
#'
#' @param full FALSE: only mean and variance, which need fewer steps.
#' @return List: `mu`, `v`; for an ordinal item with `full` = TRUE also `p`, the probabilities, and `g`, the derivatives
#'   of their logarithms with respect to a shift of the latent response (both length(x) x categories).
fs_item <- function(par, j, x, full = TRUE) {
  l  <- par$lambda[j]
  sd <- sqrt(par$theta[j])
  if (is.null(par$tau)) return(list(mu = par$nu[j] + l * x, v = rep(par$theta[j], length(x))))
  tau <- par$tau[[j]]
  K   <- length(tau) + 1L
  if (!full) {
    # E y = K - sum_c P(y <= c), E (K - y)^2 = sum_c (2 (K - c) - 1) P(y <= c), sums over c < K
    m <- s <- numeric(length(x))
    for (k in seq_along(tau)) {
      below <- stats::pnorm((tau[k] - l * x) / sd)
      m <- m + below
      s <- s + (2 * (K - k) - 1) * below
    }
    return(list(mu = K - m, v = s - m^2))
  }
  a  <- cbind(-Inf, outer(-l * x, tau, `+`) / sd, Inf)
  lo <- a[, -(K + 1L), drop = FALSE]
  hi <- a[, -1L, drop = FALSE]
  # In the upper half as a difference of upper tails, which keeps the precision of small probabilities
  p  <- ifelse(lo > 0, stats::pnorm(-lo) - stats::pnorm(-hi), stats::pnorm(hi) - stats::pnorm(lo))
  g  <- (stats::dnorm(lo) - stats::dnorm(hi)) / (sd * p)
  g[p <= 0] <- 0                                  # the posterior weight of these nodes is 0 as well
  mu <- drop(p %*% seq_len(K))
  list(mu = mu, v = rowSums(p * outer(-mu, seq_len(K), `+`)^2), p = p, g = g)
}

# Posterior weights of the cases on the nodes, nodes x cases, every column with sum 1.
# items: list of fs_item() at the nodes (ordinal items only)
fs_posterior <- function(par, y, items) {
  if (is.null(par$tau)) {
    # Terms of the normal density that depend on the node only through x and x^2
    a  <- drop((y - rep(par$nu, each = nrow(y))) %*% (par$lambda / par$theta))
    lw <- outer(FS_X, a) - FS_X^2 / 2 * (1 + sum(par$lambda^2 / par$theta))
  } else {
    lw <- matrix(-FS_X^2 / 2, length(FS_X), nrow(y))
    for (j in seq_along(items)) lw <- lw + log(pmax(items[[j]]$p, 0))[, y[, j], drop = FALSE]
  }
  # Relative to the value near the largest one, so that no case has weights of 0 only
  top <- lw[cbind(max.col(t(lw), "first"), seq_len(ncol(lw)))]
  w   <- exp(lw - rep(top, each = nrow(lw)))
  w / rep(colSums(w), each = nrow(w))
}

# FS_DRAWS draws per case from the posterior, cases x draws: the inverse of the cumulative weights gives the node, the
# value is uniform within its interval. The weights of all cases are cumulated in one vector, in which case i takes
# the values from i - 1 to i.
fs_draw <- function(w) {
  Q    <- nrow(w)
  N    <- ncol(w)
  case <- rep(seq_len(N) - 1L, FS_DRAWS)
  at   <- findInterval(case + stats::runif(N * FS_DRAWS), cumsum(w), left.open = TRUE) + 1L - case * Q
  at   <- pmin(pmax(at, 1L), Q)                   # rounding of the sums could reach the next case
  matrix(FS_X[at] + stats::runif(N * FS_DRAWS, -0.05, 0.05), N)
}

FS_Q1 <- which(with(fi_stat_variants(), stat == "q1" & n_bins == "10" & method == "bins"))

# Q1 with 10 equal bins for every item and draw, items x draws
fs_q1 <- function(par, y, eta) {
  # E(y | eta) is monotone in eta, so all items order the cases in the same way
  ord <- fi_order(eta)
  t(vapply(seq_len(ncol(y)), function(j) {
    item <- fs_item(par, j, eta, full = FALSE)
    fi_bin_stats(matrix(y[, j] - item$mu, nrow(eta)), matrix(item$v, nrow(eta)), ord)[, FS_Q1]
  }, numeric(ncol(eta))))
}

#' Statistics of all items for one dataset
#'
#' @param par Result of fs_par(). @param y Matrix of the data, ordinal items as 1, ..., K. @param type Item type.
#' @return List: `x`, items x statistics (columns FS_RAW); `l`, scores for skewness and kurtosis of the factor; `sets`,
#'   items x 6, the means of Q1 over the draws 1-5, 6-10, ..., 26-30.
fs_stats <- function(par, y, type) {
  N     <- nrow(y)
  J     <- ncol(y)
  items <- lapply(seq_len(J), function(j) fs_item(par, j, FS_X))
  pick  <- function(what) vapply(items, `[[`, FS_X, what)
  w     <- fs_posterior(par, y, items)
  M     <- rowSums(w)
  # D and G, nodes x items: weighted sums over the cases of the residuals and of the scores for a shift
  if (is.null(par$tau)) {
    D <- w %*% y - M * pick("mu")
    G <- D / rep(par$theta, each = length(FS_X))
  } else {
    K   <- ncol(items[[1L]]$p)
    own <- matrix(0, N, J * K)                    # indicators of the categories of item 1, item 2, ...
    own[cbind(rep(seq_len(N), J), as.vector(y) + rep((seq_len(J) - 1L) * K, each = N))] <- 1
    n_c <- w %*% own
    sum_c <- function(x) vapply(seq_len(J), function(j) rowSums(n_c[, (j - 1L) * K + seq_len(K)] * x(j)), FS_X)
    D <- sum_c(function(j) rep(seq_len(K), each = length(FS_X))) - M * pick("mu")
    G <- sum_c(function(j) items[[j]]$g)
  }
  ratio <- D / M
  ratio[M == 0, ] <- 0                            # nodes so far away that all weights are numerically 0
  score <- cbind(FS_H, pmin(FS_X, fs_size(type, "ceiling")), sin(4 * FS_X))
  q1    <- fs_q1(par, y, fs_draw(w))
  x <- cbind(rowMeans(q1[, 1:5]), rowMeans(q1),
             colSums(crossprod(FS_S10, D)^2 / crossprod(FS_S10, M * pick("v"))),
             sqrt(colSums(FS_PHI * ratio^2)),
             colSums(FS_PHI * apply(D, 2L, cumsum)^2) / N,
             crossprod(G, score) / sqrt(N),
             t(crossprod(FS_S20, D) / drop(crossprod(FS_S20, M))))
  dimnames(x) <- list(NULL, FS_RAW)
  list(x = x, l = drop(crossprod(FS_H[, 2:3], M)) / sqrt(N),
       sets = vapply(seq_len(FS_DRAWS / 5L), function(s) rowMeans(q1[, 5L * (s - 1L) + 1:5]), numeric(J)))
}
FS_U   <- c("u2", "u3", "u4")
FS_RB  <- paste0("r", 1:20)
FS_RAW <- c("pv5", "pv30", "chi_post", "rmsd_post", "cvm_post", FS_U, "d_ceiling", "d_wave", FS_RB)

#' Quadratic forms and adjusted statistics of one item
#'
#' The regression on l3 and l4 includes the rows that are judged. A row with far values of l, such as the observed
#' dataset if the factor is skewed, pulls the regression towards itself, and its residual is too small. The adjusted
#' statistics are therefore corrected for the leverage h of the row: residuals have variances proportional to 1 - h in
#' the rows of the regression and to 1 + h in others. For the rows in `null`, this ranks S2a and S23a as if every
#' dataset were judged by a regression on the others with its prediction error (check.R). All rows are still treated
#' alike, so they stay exchangeable when the model is correct. S2, S23 and S234 need no factor: their h is 1 / n for
#' every row.
#'
#' @param u,l,r Matrices with one row per dataset: scores u2 to u4, scores l3 and l4 of the factor, 20 mean residuals.
#' @param null Rows from which means, covariances and regressions are computed; rows with missing values are left out.
#' @return Matrix, datasets x FS_FORMS.
fs_forms <- function(u, l, r, null = seq_len(nrow(u))) {
  null <- null[is.finite(rowSums(cbind(u, l, r)[null, , drop = FALSE]))]
  l3 <- l[, 1L, drop = FALSE]
  cbind(S2 = fs_square(u[, 1L, drop = FALSE], null), S23 = fs_square(u[, 1:2], null), S234 = fs_square(u, null),
        S2a = fs_square(fs_adjust(u[, 1L, drop = FALSE], l3, null), null) / fs_spread(l3, null),
        S23a = fs_square(fs_adjust(u[, 1:2], l, null), null) / fs_spread(l, null),
        rmsd_a = sqrt(rowMeans(fs_adjust(r, l, null)^2) / fs_spread(l, null)))
}
FS_FORMS <- c("S2", "S23", "S234", "S2a", "S23a", "rmsd_a")

# z minus its means over the rows `null`
fs_center <- function(z, null) z - rep(colMeans(z[null, , drop = FALSE]), each = nrow(z))

# z minus the part that l explains, by a linear regression over the rows `null`; the mean of z stays
fs_adjust <- function(z, l, null) {
  b <- solve(stats::cov(l[null, , drop = FALSE]), stats::cov(l[null, , drop = FALSE], z[null, , drop = FALSE]))
  z - fs_center(l, null) %*% b
}

# Variance of the residual of every row, relative to that of the errors: with the leverage h it is 1 - h in the rows
# `null`, from which the regression comes, and 1 + h in the others
fs_spread <- function(l, null) {
  d <- fs_center(l, null)
  h <- 1 / length(null) + rowSums((d %*% solve(crossprod(d[null, , drop = FALSE]))) * d)
  ifelse(seq_len(nrow(l)) %in% null, 1 - h, 1 + h)
}

#' Largest standardized deviation of the curve of one item
#'
#' Not planned before the run: added afterwards, from the stored mean residuals r1 to r20 (part 1 only).
#'
#' `max20` is the maximum over the intervals b of |r_b - m_b| / s_b, with the mean m_b and the SD s_b of r_b over the
#' rows `null`. `max20 <= c` therefore means that the whole curve r_1, ..., r_20 lies within m_b -/+ c s_b. With c = the
#' critical value, this is a simultaneous band, and a plot of the curve with this band always agrees with the test.
#'
#' `max20_a` is the same for the residuals of a regression of r_b on l3 and l4, corrected for leverage as in
#' fs_forms(). Its band is that of m_b + the part explained by l, with the half-width c s_b sqrt(1 - h) for the rows
#' `null` and c s_b sqrt(1 + h) for the others, s_b = SD of the residuals over the rows `null`.
#'
#' For the rows `null`, both rank the datasets as if each were left out of mean, SD and regression (check.R): this
#' changes all |r_b - m_b| / s_b by the same increasing function.
#'
#' @param r,l,null As in fs_forms(). An interval in which r_b does not vary over the rows `null` is left out.
#' @return Matrix, datasets x FS_UNPLANNED, larger = worse fit.
fs_max <- function(r, l, null = seq_len(nrow(r))) {
  null <- null[is.finite(rowSums(cbind(l, r)[null, , drop = FALSE]))]
  sds  <- function(z) apply(z[null, , drop = FALSE], 2L, stats::sd)
  r    <- r[, sds(r) > 0, drop = FALSE]
  largest <- function(z) {
    z <- abs(fs_center(z, null)) / rep(sds(z), each = nrow(z))
    do.call(pmax, lapply(seq_len(ncol(z)), function(b) z[, b]))
  }
  cbind(max20 = largest(r), max20_a = largest(fs_adjust(r, l, null)) / sqrt(fs_spread(l, null)))
}
FS_UNPLANNED <- c("max20", "max20_a")

# (z - m)' C^-1 (z - m) for every row of z, with mean and covariance of the rows `null`
fs_square <- function(z, null) {
  z <- z - rep(colMeans(z[null, , drop = FALSE]), each = nrow(z))
  z <- z / rep(sqrt(colMeans(z[null, , drop = FALSE]^2)), each = nrow(z))     # for the condition of C only
  rowSums((z %*% solve(stats::cov(z[null, , drop = FALSE]))) * z)
}

# Candidates that are compared: from the raw numbers of a dataset, and with a reference set
FS_DIRECT <- c("pv5", "pv30", "chi_post", "rmsd_post", "cvm_post")
FS_STATS  <- c(FS_DIRECT, FS_FORMS)

#' S-X2 of all items
#'
#' Observed and expected counts of the categories by sum score, without the lowest and the highest score.
#' Two categories: Orlando & Thissen (2000, Eq. 13, p. 54), neighbouring scores are merged (p. 56).
#' More categories: Kang & Chen (2008, Eq. 5 and 6, p. 394), scores below Z = K - 1 join the group of score Z and
#' those above top - Z that of top - Z, then neighbouring categories within a group are merged (p. 396).
#' Scores without persons are left out.
#'
#' @return Matrix, items x (stat, df, p); p is NA if no degree of freedom is left.
fs_sx2 <- function(par, y) {
  x <- (-50:50) / 10
  w <- stats::dnorm(x) / sum(stats::dnorm(x))
  J <- ncol(y)
  p <- lapply(seq_len(J), function(j) fs_item(par, j, x)$p)
  K <- ncol(p[[1L]])
  Z <- K - 1L
  top    <- J * Z
  inner  <- seq_len(top - 1L)
  score  <- factor(rowSums(y - 1), inner)         # NA for the lowest and the highest score
  counts <- tabulate(score, top - 1L)
  group  <- if (top - Z < Z + 1L) rep(1L, top - 1L) else pmin(pmax(inner, Z), top - Z)
  # Lord-Wingersky recursion: probabilities of the sum scores (columns 0, 1, ...) at every node, with one more item
  add <- function(S, p) {
    out <- matrix(0, nrow(S), ncol(S) + Z)
    for (k in seq_len(K)) out[, k - 1L + seq_len(ncol(S))] <- out[, k - 1L + seq_len(ncol(S))] + S * p[, k]
    out
  }
  t(vapply(seq_len(J), function(j) {
    rest  <- Reduce(add, p[-j], matrix(1, length(x), 1L))
    joint <- matrix(0, top + 1L, K)               # P(sum score s, category k)
    for (k in seq_len(K)) joint[k - 1L + seq_len(ncol(rest)), k] <- colSums(w * p[[j]][, k] * rest)
    joint <- joint[inner + 1L, , drop = FALSE]
    e <- joint / rowSums(joint) * counts
    o <- unclass(table(score, factor(y[, j], seq_len(K))))
    if (K == 2L) {
      cells <- fs_merge_scores(o[counts > 0, , drop = FALSE], e[counts > 0, , drop = FALSE])
      df    <- nrow(cells$e)
    } else {
      o <- rowsum(o, group)
      e <- rowsum(e, group)
      parts <- lapply(which(rowSums(o) > 0), function(g) fs_pool(o[g, ], e[g, ]))
      cells <- list(o = unlist(lapply(parts, `[[`, "o")), e = unlist(lapply(parts, `[[`, "e")))
      df    <- length(cells$e) - length(parts)
    }
    stat <- sum((cells$o - cells$e)^2 / cells$e)
    df   <- df - K                                # loading and K - 1 thresholds
    c(stat = stat, df = df, p = if (df > 0) stats::pchisq(stat, df, lower.tail = FALSE) else NA_real_)
  }, numeric(3L)))
}

# Merges rows (scores) of the tables until both expected counts of every row are at least 1: from the lowest score
# upwards and from the highest downwards. The row closest to an end comes first; one in the lower half (or in the
# middle) is added to the next higher score, one in the upper half to the next lower one.
fs_merge_scores <- function(o, e, least = 1) {
  while (nrow(e) > 1L && min(e) < least) {
    n   <- nrow(e)
    low <- which(pmin(e[, 1L], e[, 2L]) < least)
    i   <- low[which.min(pmin(low - 1L, n - low))]
    a   <- if (i - 1L <= n - i) i else i - 1L     # rows a and a + 1 become one
    o[a, ] <- o[a, ] + o[a + 1L, ]
    e[a, ] <- e[a, ] + e[a + 1L, ]
    o <- o[-(a + 1L), , drop = FALSE]
    e <- e[-(a + 1L), , drop = FALSE]
  }
  list(o = o, e = e)
}

# Merges the category with the smallest expected count with the neighbour that has the smaller one, until all are
# at least 1 or one category is left. Kang & Chen (2008) do not say which categories are merged first; this is our
# choice.
fs_pool <- function(o, e, least = 1) {
  while (length(e) > 1L && min(e) < least) {
    i    <- which.min(e)
    near <- intersect(i + c(-1L, 1L), seq_along(e))
    a    <- min(i, near[which.min(e[near])])
    o[a] <- o[a] + o[a + 1L]
    e[a] <- e[a] + e[a + 1L]
    o <- o[-(a + 1L)]
    e <- e[-(a + 1L)]
  }
  list(o = o, e = e)
}

# One dataset -------------------------------------------------------------------------

# The model fitted to `data`: list(status, raw), raw: parameters as fi_params() returns them
fs_fit <- function(data, cell) {
  f <- fi_try_fit(data, cell, lean = TRUE)
  if (f$status == "ok") list(status = "ok", raw = fi_params(f$fit)) else list(status = f$status)
}

# p-values from the reference of item_fit(): FS_R datasets from the fitted model, each fitted again
fs_reference <- function(raw, obs, cell) {
  sets <- vector("list", FS_R)
  redrawn <- 0L
  for (r in seq_len(FS_R)) {
    for (attempt in 1:1000) {
      y <- fi_simulate(raw, cell$N)
      f <- fs_fit(as.data.frame(y), cell)
      if (f$status == "ok") break
      redrawn <- redrawn + 1L
    }
    if (f$status != "ok") stop("No usable dataset of the reference in 1000 attempts.", call. = FALSE)
    sets[[r]] <- fs_stats(fs_par(f$raw), y, cell$type)
  }
  all <- c(list(obs), sets)                       # the observed dataset is the first of the 100
  l   <- do.call(rbind, lapply(all, `[[`, "l"))
  # Share of the values that are at least as large as the first one; a value that is not finite counts as such
  p_first <- function(t) {
    t[!is.finite(t)] <- NA
    first <- rep(t[1L, ], each = nrow(t))
    colSums(is.na(t) | is.na(first) | t >= first) / nrow(t)
  }
  p  <- matrix(NA_real_, cell$J, length(FS_STATS), dimnames = list(NULL, FS_STATS))
  ps <- matrix(NA_real_, cell$J, ncol(obs$sets))
  for (j in seq_len(cell$J)) {
    x <- t(vapply(all, function(s) s$x[j, ], numeric(length(FS_RAW))))
    p[j, ]  <- p_first(cbind(x[, FS_DIRECT], fs_forms(x[, FS_U], l, x[, FS_RB])))
    ps[j, ] <- vapply(obs$sets[j, ], function(t) p_first(cbind(c(t, x[-1L, "pv5"]))), 0)
  }
  list(p = p, p_sets = ps, redrawn = redrawn)
}

#' One dataset: draw, fit, statistics and, in part 2, p-values from the reference
#'
#' @param cell One row of fs_cells(). @param cond Condition. @param dataset Number of the dataset.
#' @return List: `cond`, `dataset`, `status` ("ok", a status of fi_try_fit() or "error: <message>") and `sec`. If "ok":
#'   `x`, `l`, `sets` (fs_stats()) and `sx2` (fs_sx2(), ordinal items only) of the observed dataset, rounded to five
#'   digits; in part 2 also `p` (items x FS_STATS), `p_sets` (items x 6) and `redrawn`, the number of datasets of the
#'   reference that could not be used and were drawn again.
fs_dataset <- function(cell, cond, dataset) {
  t0 <- proc.time()[["elapsed"]]
  # The kinds of generators are named, so that no setting of the session matters
  set.seed(fs_seed(cell, cond, dataset), "Mersenne-Twister", "Inversion", "Rejection")
  res <- tryCatch({
    data <- fs_generate(cell, cond)
    f    <- fs_fit(data, cell)
    if (f$status != "ok") f["status"] else {
      y    <- as.matrix(data)
      par  <- fs_par(f$raw)
      obs  <- fs_stats(par, y, cell$type)
      keep <- obs
      if (!is.null(par$tau)) keep$sx2 <- fs_sx2(par, y)
      c(list(status = "ok"), lapply(keep, signif, 5L), if (cell$part == 2L) fs_reference(f$raw, obs, cell))
    }
  }, error = function(e) list(status = paste("error:", conditionMessage(e))))
  c(list(cond = cond, dataset = as.integer(dataset)), res, list(sec = proc.time()[["elapsed"]] - t0))
}
