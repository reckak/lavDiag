# p-values of item fit without a second fit of the model ("fast p-values", names with fq_). Sourced by check.R and
# pilot.R; run from the repository root. Sourcing it needs base R only; lavDiag is not used.
#
# The reference of item_fit() refits the model to every simulated dataset, because residuals at estimated parameters
# vary less than residuals at the true ones. Robins, van der Vaart & Ventura (2000, Sec. 4.1, p. 1150, Eq. 8) avoid the
# second fit: a residual minus its projection on the scores of the parameters does not depend on the error of the
# estimates in large samples, so that datasets can be simulated with the parameters fixed.
#
# The scores are posterior expectations of the scores of the complete data, in which the factor is known (Louis, 1982;
# Glas, 1999). Nodes, bins, posterior and statistics are those of ../item-fit-statistics/README.md. A model with
# several factors is treated as one model per factor, each with its own items and the parameters of the full model.

source(file.path("dev", "simulations", "item-fit-statistics", "common.R"))

FQ_DIR   <- file.path("dev", "simulations", "item-fit-confirm")
FQ_STATS <- c("chi_post", "max20", "cvm20")

# Contributions of the cases ----------------------------------------------------------

# fs_posterior() for data with missing values: the posterior given the observed items. Nodes x cases.
fq_posterior <- function(par, y, items) {
  seen <- !is.na(y)
  if (is.null(par$tau)) {
    z  <- y - rep(par$nu, each = nrow(y))
    z[!seen] <- 0
    lw <- outer(FS_X, drop(z %*% (par$lambda / par$theta))) -
      outer(FS_X^2 / 2, 1 + drop(seen %*% (par$lambda^2 / par$theta)))
  } else {
    lw <- matrix(-FS_X^2 / 2, length(FS_X), nrow(y))
    for (j in seq_along(items)) {
      i <- which(seen[, j])
      lw[, i] <- lw[, i] + log(pmax(items[[j]]$p, 0))[, y[i, j], drop = FALSE]
    }
  }
  w <- exp(lw - rep(apply(lw, 2L, max), each = nrow(lw)))
  w / rep(colSums(w), each = nrow(w))
}

# Scores of every case for the parameters of item j, 0 where the item is missing. Continuous: intercept, loading and
# residual variance. Ordinal: thresholds and loading, with the residual variance fixed.
fq_scores <- function(par, j, y, item, w) {
  l <- par$lambda[j]
  v <- par$theta[j]
  if (is.null(par$tau)) {
    r  <- y - par$nu[j]
    m1 <- drop(crossprod(w, FS_X))
    m2 <- drop(crossprod(w, FS_X^2))
    S  <- cbind((r - l * m1) / v, (r * m1 - l * m2) / v, ((r^2 - 2 * r * l * m1 + l^2 * m2) / v - 1) / (2 * v))
    S[is.na(y), ] <- 0
    return(S)
  }
  K    <- ncol(item$p)
  # Derivative of P(y <= k | x) with respect to threshold k, k = 0, ..., K, nodes x (K + 1)
  dens <- stats::dnorm(cbind(-Inf, outer(-l * FS_X, par$tau[[j]], `+`) / sqrt(v), Inf)) / sqrt(v)
  S    <- matrix(0, length(y), K)
  for (k in seq_len(K)) {
    at_x <- matrix(0, length(FS_X), K)            # d log P(y = k | x), the loading in the last column
    if (k < K)  at_x[, k]      <- dens[, k + 1L] / item$p[, k]
    if (k > 1L) at_x[, k - 1L] <- -dens[, k] / item$p[, k]
    at_x[, K] <- FS_X * item$g[, k]
    # The posterior weight of these nodes is 0 as well. Below 1e-300 the quotients can be infinite
    at_x[item$p[, k] < 1e-300, ] <- 0
    i <- which(y == k)
    S[i, ] <- crossprod(w[, i, drop = FALSE], at_x)
  }
  S
}

#' Contributions of every case at the parameters `par`
#'
#' @param par Result of fs_par(). @param y Matrix of the data, NA = missing.
#' @return List of matrices with one row per case: `d`, residuals of item 1 in 20 bins, of item 2, ...; `S`, scores of
#'   all parameters; `l`, scores l3 and l4 for the skewness and the kurtosis of the factor.
fq_contrib <- function(par, y) {
  items <- lapply(seq_len(ncol(y)), function(j) fs_item(par, j, FS_X))
  w <- fq_posterior(par, y, items)
  m <- crossprod(w, FS_S20)
  d <- lapply(seq_along(items), function(j) {
    d <- y[, j] * m - crossprod(w, FS_S20 * items[[j]]$mu)
    d[is.na(y[, j]), ] <- 0
    d
  })
  S <- lapply(seq_along(items), function(j) fq_scores(par, j, y[, j], items[[j]], w))
  list(d = do.call(cbind, d), S = do.call(cbind, S), l = crossprod(w, FS_H[, 2:3]))
}

# fq_contrib() of the different rows of y, with `id`, the row that belongs to every case, and `n`, the cases per row.
# Ordinal items have few different response patterns; rows of continuous items all differ.
fq_patterns <- function(par, y) {
  id <- seq_len(nrow(y))
  if (!is.null(par$tau)) {
    id <- rep(1L, nrow(y))
    for (j in seq_len(ncol(y))) {
      key <- id * (length(par$tau[[j]]) + 2) + ifelse(is.na(y[, j]), 0, y[, j])
      id  <- match(key, unique(key))              # small again after every item, so that no key is too large
    }
  }
  c(fq_contrib(par, y[!duplicated(id), , drop = FALSE]), list(id = id, n = tabulate(id)))
}

# Projection --------------------------------------------------------------------------

# z minus its projection on x. The coefficients come from the simulated cases, rows of `z` and `x` that count `n`
# times; `z_obs` and `x_obs` are the sums over the observed cases. For estimates other than ML the sums of the scores
# are not 0, and the projection moves the observed residuals to what they would be near the ML estimates.
fq_project <- function(z, x, n, z_obs, x_obs) {
  b <- solve(crossprod(x, x * n), crossprod(x, z * n))
  list(sim = z - x %*% b, obs = z_obs - drop(x_obs %*% b))
}

# Test of the shape of the factor: l3 (df 1), l3 and l4 (df 2)
fq_factor_test <- function(sim, obs, N) {
  l <- fq_project(sim$l, sim$S, sim$n, obs$l, obs$S)
  V <- crossprod(l$sim, l$sim * sim$n) / sum(sim$n) * N
  chisq <- c(l$obs[1L]^2 / V[1L, 1L], drop(l$obs %*% solve(V, l$obs)))
  data.frame(df = 1:2, chisq = chisq, p = stats::pchisq(chisq, 1:2, lower.tail = FALSE))
}

# Statistics --------------------------------------------------------------------------

# Statistics of one item for every row of z, sums of the residuals in the 20 bins.
# v: their variances given the factor; sd: standard deviations in the reference; N: cases
# An item that is fitted almost without residual variance has bins in which its answer is certain. Their sums are 0 or
# rounding errors, so chi_post and max20 leave out bins with less than 1e-8 of the largest SD.
fq_stats <- function(z, v, sd, N) {
  odd <- seq(1L, 19L, 2L)
  v10 <- v[odd] + v[odd + 1L]
  in10 <- odd[v10 > 1e-16 * max(v10)]
  in20 <- which(sd > 1e-8 * max(sd))
  cbind(chi_post = drop((z[, in10, drop = FALSE] + z[, in10 + 1L, drop = FALSE])^2 %*% (1 / (v[in10] + v[in10 + 1L]))),
        max20 = do.call(pmax, lapply(in20, function(b) abs(z[, b]) / sd[b])),
        cvm20 = rowMeans((z %*% upper.tri(diag(20L), diag = TRUE))^2) / N)
}

fq_p <- function(ref, obs) (1 + colSums(ref >= rep(obs, each = nrow(ref)))) / (1 + nrow(ref))

# Tests -------------------------------------------------------------------------------

#' Fit of all items, with p-values that need no second fit
#'
#' References, all with the parameters fixed at the estimates:
#'   norm   `draws` values of N(0, N Sigma), Sigma = covariance of the projected contributions of simulated cases
#'   sim    sums of the projected contributions over N simulated cases, `R` times
#'   fixed  as `sim`, but without the projection: rejects too rarely, for comparison (only with adjust = 0)
#' Uses the random numbers of the session: call set.seed() before.
#'
#' @param raw Parameters from fi_params(), factors with mean 0 and variance 1, every item with one factor.
#' @param y Matrix of the data, columns as in `raw`, ordinal items as 1, ..., K, NA = missing.
#' @param adjust Scores of the factor that are projected out as well: 0 none, 1 skewness, 2 skewness and kurtosis.
#' @param n0 Smallest number of simulated cases. It is rounded up to whole datasets with the missing cells of `y`,
#'   and to R datasets for `sim` and `fixed`.
#' @return List: `items`, one row per item, `adjust` and `stat` with the observed value `obs` and a p-value per
#'   reference; `factor`, the tests of the shape of every factor.
fq_test <- function(raw, y, ref = c("norm", "sim", "fixed"), adjust = 0:2, R = 99L, draws = 2000L, n0 = 10000L) {
  ref <- match.arg(ref, several.ok = TRUE)
  own <- raw$lambda != 0
  if (any(rowSums(own) != 1) || any(colSums(own) < 3)) {
    stop("Every item must load on one factor, and every factor needs at least three items.", call. = FALSE)
  }
  if (any(abs(c(raw$alpha, diag(raw$phi) - 1)) > 1e-8) || any(raw$theta[upper.tri(raw$theta)] != 0)) {
    stop("Factors must have mean 0 and variance 1, and residuals must not correlate.", call. = FALSE)
  }
  res <- lapply(seq_len(ncol(own)), function(f) {
    at  <- which(own[, f])
    sub <- list(ov = raw$ov[at], lv = raw$lv[f], lambda = raw$lambda[at, f, drop = FALSE], nu = raw$nu[at],
                theta = raw$theta[at, at], tau = raw$tau[at], alpha = 0, phi = matrix(1))
    one <- fq_one_factor(sub, y[, at, drop = FALSE], ref, adjust, R, draws, n0)
    one$items$item <- unname(at)[one$items$item]
    list(items = one$items, factor = cbind(factor = f, one$factor))
  })
  items <- do.call(rbind, lapply(res, `[[`, "items"))
  items <- items[order(items$item), ]
  rownames(items) <- NULL
  list(items = items, factor = do.call(rbind, lapply(res, `[[`, "factor")))
}

fq_one_factor <- function(raw, y, ref, adjust, R, draws, n0) {
  N      <- nrow(y)
  B      <- ncol(FS_S20)
  par    <- fs_par(raw)
  sets   <- any(c("sim", "fixed") %in% ref)
  copies <- max(ceiling(n0 / N), if (sets) R)
  y_sim  <- fi_simulate(raw, N * copies)
  y_sim[is.na(y)[rep(seq_len(N), copies), ]] <- NA
  sim <- fq_patterns(par, y_sim)
  obs <- lapply(fq_contrib(par, y), colSums)
  # The same normal draws for all items and adjustments
  e <- if ("norm" %in% ref) matrix(stats::rnorm(draws * B), draws)
  # Sums over the cases of each of the first R simulated datasets
  use <- seq_len(R * N)
  by_set <- function(z) rowsum(z[sim$id[use], ], rep(seq_len(R), each = N))

  out <- list()
  for (a in adjust) {
    k <- seq_len(a)
    d <- fq_project(sim$d, cbind(sim$S, sim$l[, k, drop = FALSE]), sim$n, obs$d, c(obs$S, obs$l[k]))
    for (j in seq_len(ncol(y))) {
      at <- (j - 1L) * B + seq_len(B)
      v  <- sum(!is.na(y[, j])) * drop(crossprod(FS_S20, FS_PHI * fs_item(par, j, FS_X)$v))
      # The mean of the contributions is 0 in the model and not estimated
      cov_sum <- function(z) crossprod(z, z * sim$n) / sum(sim$n) * N
      z     <- d$sim[, at]
      Sigma <- cov_sum(z)
      sd    <- sqrt(diag(Sigma))
      t0    <- fq_stats(matrix(d$obs[at], 1L), v, sd, N)
      p     <- data.frame(norm = NA_real_, sim = NA_real_, fixed = NA_real_)[rep(1L, length(FQ_STATS)), ]
      if (!is.null(e)) {
        eig    <- eigen(Sigma, symmetric = TRUE)
        p$norm <- fq_p(fq_stats(e %*% (sqrt(pmax(eig$values, 0)) * t(eig$vectors)), v, sd, N), t0)
      }
      if ("sim" %in% ref) p$sim <- fq_p(fq_stats(by_set(z), v, sd, N), t0)
      if ("fixed" %in% ref && a == 0) {
        z  <- sim$d[, at]
        sd <- sqrt(diag(cov_sum(z)))
        p$fixed <- fq_p(fq_stats(by_set(z), v, sd, N), fq_stats(matrix(obs$d[at], 1L), v, sd, N))
      }
      out[[length(out) + 1L]] <- data.frame(item = j, adjust = a, stat = FQ_STATS, obs = drop(t0), p[ref])
    }
  }
  items <- do.call(rbind, out)
  rownames(items) <- NULL
  list(items = items, factor = fq_factor_test(sim, obs, N))
}

# Skewed factor -----------------------------------------------------------------------

# Mixture of two normal distributions of Woods & Thissen (2006, p. 288), standardized with its own mean and SD
FQ_MIX <- list(share = c(0.897, 0.103), mean = c(-0.253, 2.192), sd = c(0.609, 1.045))
fq_mixture <- function(n) {
  k <- 1L + (stats::runif(n) < FQ_MIX$share[2L])
  m <- sum(FQ_MIX$share * FQ_MIX$mean)
  s <- sqrt(sum(FQ_MIX$share * (FQ_MIX$sd^2 + FQ_MIX$mean^2)) - m^2)
  (stats::rnorm(n, FQ_MIX$mean[k], FQ_MIX$sd[k]) - m) / s
}
