# Common code of the study "largest residual or envelope: power of the tests behind hopper_plot()"
# (README.md in this directory): cells, populations, data, tests.
# Sourced by map.R, run.R, summarise.R and check.R from the repository root. The code of the
# package comes from the working tree (pkgload::load_all()), not from the installed lavDiag.

hp_alpha <- 0.05
hp_draws <- 1999L # alpha * (draws + 1) = 100 is a whole number
hp_k     <- 15L   # default n_max of hopper_plot() and resid_reference()

# Tests, all of the hypothesis that the model is correct; definitions at hp_tests()
hp_methods <- c("max", "env5", "env15", "minp", "srmr", "maxz", "holm", "chisq", "chisq_sb")

# Design ----------------------------------------------------------------------------------

# Models: number of factors and of items per factor
hp_models <- list(one10 = c(1L, 10L), three9 = c(3L, 3L), three30 = c(3L, 10L))

# Sizes of the misspecifications, chosen with map.R (README, "Design"). Units: `single` residual
# covariance, `cross` standardized cross-loadings, `factor` correlation of the two factors that the
# model merges, `method` standardized loadings on the method factor.
hp_sizes <- list(
  one10   = c(single = 0.08, factor = 0.92, method = 0.25),
  three9  = c(single = 0.10, cross = 0.12, method = 0.27),
  three30 = c(single = 0.13, cross = 0.09, factor = 0.85, method = 0.26)
)

# One row per cell. `data` numbers the cells for the seeds.
hp_cells <- function() {
  dists <- c("normal", "heavy", "ord")
  null <- expand.grid(model = names(hp_models), dist = dists, n = c(200L, 500L, 1000L),
                      scenario = "null", size = NA_real_, stringsAsFactors = FALSE)
  power <- do.call(rbind, lapply(names(hp_sizes), function(m) {
    s <- hp_sizes[[m]]
    x <- expand.grid(model = m, dist = dists, n = 500L, scenario = names(s),
                     stringsAsFactors = FALSE)
    x$size <- unname(s[x$scenario])
    x
  }))
  x <- rbind(null, power)
  x$estimator <- unname(c(normal = "ML", heavy = "MLR", ord = "WLSMV")[x$dist])
  x$cell <- paste(x$scenario, x$model, x$dist, x$n, sep = "_")
  x$data <- seq_len(nrow(x))
  x[c("cell", "scenario", "size", "model", "dist", "estimator", "n", "data")]
}

# Replicates of the full study
hp_reps <- function(cell) if (cell$scenario == "null") 2000L else 1000L

# Settings of the scripts for GitHub Actions from environment variables
hp_env_int <- function(name, default) {
  x <- suppressWarnings(as.numeric(Sys.getenv(name, default)))
  if (is.na(x) || x < 1 || x > 9999 || x != round(x)) {
    stop(name, " must be a whole number from 1 to 9999.", call. = FALSE)
  }
  as.integer(x)
}

hp_out_dir <- function() {
  out <- Sys.getenv("SIM_OUT", "results_actions")
  if (!grepl("^results[A-Za-z0-9_]*$", out)) {
    stop("SIM_OUT must start with \"results\" and hold only letters, digits and _.", call. = FALSE)
  }
  file.path("dev", "simulations", "hopper-power", out)
}

hp_items <- function(model) paste0("x", seq_len(prod(hp_models[[model]])))

# The fitted model: independent clusters, the same for all scenarios
hp_syntax <- function(model) {
  q <- hp_models[[model]][1]
  k <- hp_models[[model]][2]
  items <- split(hp_items(model), rep(seq_len(q), each = k))
  paste0("f", seq_len(q), " =~ ", vapply(items, paste, "", collapse = " + "), collapse = "\n")
}

# Population correlation matrix of the items. Loadings .8, .7, .6 in turn and factor correlations
# .4, as in the study in ../hopper-reference/; residual variances such that all variances are 1.
#   single  one residual covariance: x3 and x6 (one10, three9), x3 and x12 (three30). In the models
#           with three factors these are two items of different factors, as in ../hopper-reference/.
#   cross   three (three9) or six (three30) items load on a second factor too
#   factor  items x8-x10 (one10) or x6-x10 (three30) measure a factor of their own, with the
#           correlation `size` to the factor that the model gives them
#   method  the reverse-worded items share a method factor that is uncorrelated with the others:
#           x6-x10 (one10), the third item of each factor (three9), every second item (three30, five
#           of the ten items of each factor)
hp_population <- function(model, scenario = "null", size = NA_real_) {
  q <- hp_models[[model]][1]
  k <- hp_models[[model]][2]
  p <- q * k
  f <- rep(seq_len(q), each = k)
  lambda <- matrix(0, p, q)
  lambda[cbind(seq_len(p), f)] <- rep(c(0.8, 0.7, 0.6), length.out = p)
  phi <- matrix(0.4, q, q)
  diag(phi) <- 1
  if (scenario == "cross") {
    items <- if (k == 3L) c(2, 5, 8) else c(2, 6, 12, 16, 22, 26)
    on    <- if (k == 3L) c(2, 3, 1) else c(2, 3, 3, 1, 1, 2)
    lambda[cbind(items, on)] <- size
  }
  sigma <- lambda %*% phi %*% t(lambda)
  if (scenario == "single") {
    j <- if (model == "three30") c(3, 12) else c(3, 6)
    sigma[j[1], j[2]] <- sigma[j[2], j[1]] <- sigma[j[1], j[2]] + size
  }
  if (scenario == "factor") {
    own  <- if (model == "one10") 8:10 else 6:10
    rest <- setdiff(which(f == 1L), own)
    sigma[own, rest] <- sigma[own, rest] * size
    sigma[rest, own] <- sigma[rest, own] * size
  }
  if (scenario == "method") {
    reversed <- switch(model, one10 = 6:10, three9 = c(3, 6, 9), three30 = seq(2, 30, by = 2))
    m <- numeric(p)
    m[reversed] <- size
    sigma <- sigma + tcrossprod(m)
  }
  if (any(diag(sigma) >= 1)) stop("A residual variance is not positive.")
  diag(sigma) <- 1
  dimnames(sigma) <- list(hp_items(model), hp_items(model))
  sigma
}

# Data, as in ../hopper-reference/extended_common.R
#   normal  multivariate normal
#   heavy   10 % of the rows have nine times the variance (excess kurtosis 5.33), rescaled to the
#           same covariance matrix
#   ord     the normal variables cut into four categories, odd items symmetric, even items skewed
hp_data <- function(sigma, n, dist, seed) {
  set.seed(seed)
  p <- ncol(sigma)
  y <- matrix(stats::rnorm(n * p), n) %*% chol(sigma)
  if (dist == "heavy") y <- y * sqrt(ifelse(stats::runif(n) < 0.1, 9, 1) / 1.8)
  if (dist == "ord") {
    for (j in seq_len(p)) {
      y[, j] <- findInterval(y[, j], if (j %% 2 == 1) c(-1, 0, 1) else c(-0.25, 0.5, 1.25)) + 1
    }
  }
  colnames(y) <- colnames(sigma)
  as.data.frame(y)
}

hp_fit <- function(model, dist, estimator, d) {
  # lavaan evaluates its arguments lazily and restores the state of the random number generator:
  # data created in the call would be the same every time
  force(d)
  # The baseline model serves fit indices only, which the study does not use
  args <- list(model = hp_syntax(model), data = d, estimator = estimator, baseline = FALSE)
  if (dist == "ord") args$ordered <- names(d)
  do.call(lavaan::cfa, args)
}

# Tests -----------------------------------------------------------------------------------

# The k largest values of every row of A in decreasing order
hp_top <- function(A, k) {
  A <- matrix(A[order(row(A), -A)], nrow(A), byrow = TRUE)
  A[, seq_len(k), drop = FALSE]
}

# For every curve (row) the number of curves that are more extreme by the extreme rank length
# measure, one-sided: s * E_i in the notation of .global_envelope(), which returns the p-value of
# the first curve only. check.R compares the two.
hp_erl <- function(curves) {
  s <- nrow(curves)
  d <- ncol(curves)
  r <- vapply(seq_len(d), function(k) s + 1 - rank(curves[, k]), numeric(s))
  r <- matrix(r[order(row(r), r)], s, d, byrow = TRUE)
  o <- do.call(order, lapply(seq_len(d), function(k) r[, k]))
  r <- r[o, , drop = FALSE]
  new <- c(TRUE, rowSums(r[-1L, , drop = FALSE] != r[-s, , drop = FALSE]) > 0)
  n <- integer(s)
  n[o] <- which(new)[cumsum(new)] - 1L
  n
}

# p-values that are multiples of 1 / (draws + 1), compared as whole numbers
hp_reject <- function(p, draws) round(p * (draws + 1)) <= round(hp_alpha * (draws + 1))

# Simulated tests for the residual correlations `r` with standard errors `se` and the matrix `B`,
# B B' = covariance matrix of r for a correct model. All use the same draws.
#   max    the largest |r|: resid_reference(n_max = 1)
#   env5, env15   global envelope of the 5 or 15 largest |r|: resid_reference(n_max = 5 or 15)
#   minp   the smaller of the p-values of `max` and `env15`, calibrated: every simulated curve gets
#          the same two p-values, and p is the share of curves whose smaller one is not larger
#   srmr   the sum of the squared residual correlations, a test of SRMR = 0
#   maxz   the largest |r / se|
# Returns the p-values and, for env15, the number of ranks above the simultaneous limit and the
# first of them (NA if none).
hp_tests <- function(r, se, B, draws) {
  zero <- se == 0
  r[zero] <- 0
  X <- tcrossprod(matrix(stats::rnorm(draws * ncol(B)), draws), B)
  # observed values in the first row
  A <- abs(rbind(r, X, deparse.level = 0))
  s <- draws + 1
  k <- min(hp_k, length(r))
  curves <- hp_top(A, k)
  share <- function(x) sum(x >= x[1]) / s
  env <- .global_envelope(curves[1, ], curves[-1, , drop = FALSE], 1 - hp_alpha, "greater")
  n_max <- rank(-curves[, 1], ties.method = "min")
  n_env <- hp_erl(curves) + 1
  n_min <- pmin(n_max, n_env)
  z <- A[, !zero, drop = FALSE] / rep(se[!zero], each = s)
  above <- which(curves[1, ] > env$upper)
  list(
    p = c(
      max   = share(curves[, 1]),
      env5  = .global_envelope(curves[1, 1:5], curves[-1, 1:5], 1 - hp_alpha, "greater")$p_value,
      env15 = env$p_value,
      minp  = sum(n_min <= n_min[1]) / s,
      srmr  = share(rowSums(A^2)),
      maxz  = share(do.call(pmax, lapply(seq_len(ncol(z)), function(j) z[, j])))
    ),
    n_above = length(above),
    first_above = if (length(above)) above[1] else NA_integer_
  )
}

# All tests for one fit. In addition to hp_tests():
#   holm      the smallest `p_adjusted` of resid_cor(), i.e. at least one filled point in
#             hopper_plot(); from the z-statistics of lavaan
#   chisq     the test of the model that lavaan reports for the estimator: standard (ML),
#             Yuan-Bentler (MLR), scaled and shifted (WLSMV)
#   chisq_sb  Satorra-Bentler, for MLR only
hp_analyse <- function(fit, dist, draws, seed) {
  tab  <- resid_cor(fit)
  acov <- .resid_cor_acov(fit, "data", "expected")
  j    <- match(acov$pairs$pair, tab$pair)
  stopifnot(!anyNA(j))
  set.seed(seed)
  x <- hp_tests(tab$cor[j], acov$se, acov$B, draws)
  test <- c(normal = "standard", heavy = "yuan.bentler.mplus", ord = "scaled.shifted")[[dist]]
  p <- c(x$p,
         holm     = min(tab$p_adjusted),
         chisq    = lavaan::lavInspect(fit, "test")[[test]]$pvalue,
         chisq_sb = if (dist == "heavy") {
           # a list with the standard test and this one
           lavaan::lavTest(fit, test = "satorra.bentler")[["satorra.bentler"]]$pvalue
         } else {
           NA
         })
  list(p = p[hp_methods], n_above = x$n_above, first_above = x$first_above,
       max_r = tab$abs_cor[1], n_pairs = nrow(tab), rank = acov$rank)
}

# One replicate: data, fit, all tests. Seeds: 10000 * number of the cell + replicate for the data,
# 1e6 more for the draws.
hp_one_rep <- function(cell, rep, sigma, draws = hp_draws) {
  seed <- 10000L * cell$data + rep
  messages <- character(0)
  status <- "ok"
  improper <- NA
  out <- NULL
  d <- hp_data(sigma, cell$n, cell$dist, seed)
  tryCatch(
    withCallingHandlers(
      {
        fit <- hp_fit(cell$model, cell$dist, cell$estimator, d)
        if (lavaan::lavInspect(fit, "converged")) {
          improper <- !lavaan::lavInspect(fit, "post.check")
          out <- hp_analyse(fit, cell$dist, draws, 1000000L + seed)
        } else {
          status <- "not converged"
        }
      },
      warning = function(w) {
        messages <<- c(messages, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) {
      status <<- "error"
      messages <<- c(messages, conditionMessage(e))
    }
  )
  if (is.null(out)) {
    out <- list(p = stats::setNames(rep(NA_real_, length(hp_methods)), hp_methods),
                n_above = NA, first_above = NA, max_r = NA, n_pairs = NA, rank = NA)
  }
  data.frame(rep = rep, status = status, improper = improper, as.list(out$p),
             out[c("n_above", "first_above", "max_r", "n_pairs", "rank")],
             message = paste(unique(messages), collapse = " | "))
}
