# Common code of the study "reference band or Holm's correction for modification indices"
# (README.md in this directory): cells, populations, data, joint distribution, methods.
# Sourced by run.R, pilot.R and check.R from the repository root.
#
# mb_joint() uses internal functions of lavaan 0.7-4 (lav_pt_full(), lav_pt_set_cache(),
# lav_object_extended(), lav_test_meat()). That is acceptable in a study only: code of the
# package would have to use exported functions.

mb_alpha   <- 0.05
mb_draws   <- 1999L # alpha * (draws + 1) = 100 is a whole number
mb_methods <- c("holm", "maxt1", "maxt", "band15", "band5", "chisq")

# Design ----------------------------------------------------------------------------------

# Loadings of the omitted parameters are standardized loadings, those of `f3 ~ f1` a
# standardized path, those of `~~` residual covariances (= correlations, because the item
# variances are 1). Chosen with pilot.R.
mb_omitted <- list(
  one = list(
    one6   = c("x1 ~~ x2" = 0.10),
    three9 = c("f1 =~ x4" = 0.22),
    chain9 = c("f3 ~ f1"  = 0.28),
    five20 = c("f1 =~ x5" = 0.20)
  ),
  several = list(
    one6   = c("x1 ~~ x2" = 0.07, "x3 ~~ x4" = 0.07),
    three9 = c("f1 =~ x4" = 0.15, "x2 ~~ x5" = 0.10, "x3 ~~ x9" = 0.10),
    chain9 = c("f3 ~ f1"  = 0.20, "x2 ~~ x5" = 0.09, "x3 ~~ x9" = 0.09),
    five20 = c("f1 =~ x5" = 0.15, "x2 ~~ x10" = 0.10, "x7 ~~ x15" = 0.10, "x12 ~~ x18" = 0.10)
  )
)

# One row per cell. `data` numbers the sets of data; the seeds depend on it and on the replicate.
mb_cells <- function() {
  models <- c("one6", "three9", "chain9", "five20")
  dists  <- c("normal", "t5", "ord")
  design <- rbind(
    expand.grid(model = models, dist = dists, n = c(300L, 1000L), scenario = "null",
                stringsAsFactors = FALSE),
    expand.grid(model = models, dist = dists, n = 300L, scenario = c("one", "several"),
                stringsAsFactors = FALSE)
  )
  design$estimator <- c(normal = "ML", t5 = "MLR", ord = "WLSMV")[design$dist]
  design$cell <- paste(design$scenario, design$model, design$dist, design$n, sep = "_")
  design$data <- seq_len(nrow(design))
  design[c("cell", "scenario", "model", "dist", "estimator", "n", "data")]
}

# Replicates of the full study
mb_reps <- function(cell) if (cell$scenario == "null") 2000L else 1000L

mb_measurement <- function(n_factors, n_items) {
  items <- split(paste0("x", seq_len(n_factors * n_items)), rep(seq_len(n_factors), each = n_items))
  paste0("f", seq_len(n_factors), " =~ ", vapply(items, paste, "", collapse = " + "), collapse = "\n")
}

mb_syntax <- function(model) {
  switch(model,
    one6   = mb_measurement(1, 6),
    three9 = mb_measurement(3, 3),
    chain9 = paste(mb_measurement(3, 3), "f2 ~ f1", "f3 ~ f2", sep = "\n"),
    five20 = mb_measurement(5, 4),
    stop("Unknown model: ", model, call. = FALSE)
  )
}

# Population of a model with the omitted parameters `omitted`: list with sigma (covariance
# matrix of the items), theta (of the residuals) and phi (of the factors). All loadings are .7
# and all factor and item variances 1; an omitted cross-loading or residual covariance is
# compensated in the residual variances, an omitted path in the disturbance variance.
mb_population <- function(model, omitted = NULL) {
  q <- c(one6 = 1L, three9 = 3L, chain9 = 3L, five20 = 5L)[[model]]
  k <- c(one6 = 6L, three9 = 3L, chain9 = 3L, five20 = 4L)[[model]]
  items   <- paste0("x", seq_len(q * k))
  factors <- paste0("f", seq_len(q))
  lambda <- matrix(0, q * k, q, dimnames = list(items, factors))
  lambda[cbind(seq_len(q * k), rep(seq_len(q), each = k))] <- 0.7
  r <- c(one6 = 0, three9 = 0.4, chain9 = NA, five20 = 0.3)[[model]]
  phi <- matrix(r, q, q, dimnames = list(factors, factors))
  diag(phi) <- 1
  covariances <- matrix(0, q * k, q * k, dimnames = list(items, items))
  path <- 0
  for (p in names(omitted)) {
    s <- strsplit(p, " ", fixed = TRUE)[[1]]
    if (s[2] == "=~") lambda[s[3], s[1]] <- omitted[[p]]
    if (s[2] == "~~") covariances[s[1], s[3]] <- covariances[s[3], s[1]] <- omitted[[p]]
    if (s[2] == "~") path <- omitted[[p]] # f3 ~ f1 of chain9
  }
  if (model == "chain9") {
    phi["f1", "f2"] <- phi["f2", "f1"] <- 0.5
    phi["f2", "f3"] <- phi["f3", "f2"] <- 0.5 + path * 0.5
    phi["f1", "f3"] <- phi["f3", "f1"] <- 0.5 * 0.5 + path
  }
  common <- lambda %*% phi %*% t(lambda)
  theta  <- covariances
  diag(theta) <- 1 - diag(common)
  list(sigma = common + theta, theta = theta, phi = phi)
}

mb_omitted_of <- function(cell) {
  if (cell$scenario == "null") NULL else mb_omitted[[cell$scenario]][[cell$model]]
}

mb_data <- function(sigma, n, dist, seed) {
  set.seed(seed)
  y <- matrix(stats::rnorm(n * ncol(sigma)), n) %*% chol(sigma)
  # multivariate t with 5 df, rescaled from the variance 5 / 3 to 1
  if (dist == "t5") y <- y * sqrt(3 / 5) * sqrt(5 / stats::rchisq(n, df = 5))
  if (dist == "ord") y[] <- findInterval(y, c(-0.8, 0.3, 1.2)) + 1
  colnames(y) <- colnames(sigma)
  as.data.frame(y)
}

mb_fit <- function(model, dist, estimator, d) {
  # `d` exists before the call. lavaan evaluates its arguments lazily and restores the state of
  # the random number generator, so that data generated in the call would be the same every time.
  force(d)
  # The baseline model serves the fit indices only, which the study does not use
  args <- list(model = mb_syntax(model), data = d, estimator = estimator, baseline = FALSE)
  if (dist == "ord") args$ordered <- names(d)
  do.call(lavaan::sem, args)
}

# Joint distribution of the indices -----------------------------------------------------------

# Signed roots z of the modification indices and their asymptotic correlation matrix R under a
# correct model. In the model with all fixed parameters added, let s be the score, I the expected
# information, 1 the added and 2 the free parameters, and C = [-I22^-1 I21; I]. Then
# z_j = sqrt(n) s_j / sqrt(V_jj) with V = C' M C, and z is asymptotically N(0, R), R = cov2cor(V).
# M is lavaan's "meat" of a robust fit and I for the others. z_j^2 is `mi.scaled` or `mi` of
# lavaan::modindices(), whose source (lavaan 0.7-4) this follows.
mb_joint <- function(fit) {
  ns <- asNamespace("lavaan")
  full <- ns$lav_pt_full(partable = ns$lav_pt_set_cache(fit@ParTable, fit@pta), free = TRUE,
                         start = TRUE, strict_exo = FALSE)
  full$free <- rep(1L, nrow(full))
  full$user <- rep(10L, nrow(full))
  ext <- ns$lav_object_extended(fit, add = full, all_free = TRUE)
  pt  <- ext@ParTable
  info  <- lavaan::lavTech(ext, "information.expected")
  score <- -as.numeric(lavaan::lavTech(ext, "gradient.logl"))
  n <- lavaan::lavInspect(fit, "ntotal")
  model <- pt$free[pt$free > 0 & pt$user != 10]
  extra <- pt$free[pt$free > 0 & pt$user == 10]
  C <- matrix(0, nrow(info), length(extra))
  C[model, ] <- -lavaan::lavTech(fit, "inverted.information.expected") %*% info[model, extra]
  C[cbind(extra, seq_along(extra))] <- 1
  # as in modindices(): parameters without information, given the free ones, have no index
  tol <- .Machine$double.eps^(1 / 3)
  v_info <- colSums(C * (info %*% C))
  meat <- ns$lav_test_meat(ext)
  robust <- !is.null(meat)
  V <- if (robust) crossprod(C, meat %*% C) else crossprod(C, info %*% C)
  keep <- v_info >= tol & diag(V) >= tol
  V <- (V + t(V))[keep, keep, drop = FALSE] / 2
  row <- match(extra[keep], pt$free)
  list(
    par = paste(pt$lhs[row], pt$op[row], pt$rhs[row]),
    z   = sqrt(n) * score[extra[keep]] / sqrt(diag(V)),
    R   = stats::cov2cor(V),
    robust = robust
  )
}

# Brings z and R into the order of the rows of modification_indices() (largest index first) and
# compares them with it. Returns the list with the additional elements `tab` and `problem`: "" or
# a description of the difference.
mb_match <- function(joint, tab) {
  joint$tab <- tab
  joint$problem <- ""
  index <- if (all(is.na(tab$mi_scaled))) tab$mi else tab$mi_scaled
  par <- paste(tab$lhs, tab$op, tab$rhs)
  if (anyDuplicated(par) || anyDuplicated(joint$par) || !setequal(par, joint$par)) {
    joint$problem <- "the sets of parameters differ"
    return(joint)
  }
  o <- match(par, joint$par)
  joint$par <- par
  joint$z   <- joint$z[o]
  joint$R   <- joint$R[o, o, drop = FALSE]
  # NA in the tested index also counts as a difference
  bad <- !(abs(joint$z^2 - index) <= 1e-6 * index + 1e-8)
  if (anyNA(bad) || any(bad)) {
    joint$problem <- sprintf("z^2 differs from the index for %d parameters", sum(is.na(bad) | bad))
  }
  joint
}

# Matrix `draws` x parameters of |Z|, Z ~ N(0, R). R is singular (its rank is at most the
# degrees of freedom), so the draws come from its eigenvectors. Duplicated indices (correlation 1
# or -1) get equal draws up to rounding error.
mb_root <- function(R) {
  e <- eigen(R, symmetric = TRUE)
  k <- e$values > 1e-8 * e$values[1]
  B <- e$vectors[, k, drop = FALSE] %*% diag(sqrt(e$values[k]), sum(k))
  B / sqrt(rowSums(B^2))
}

mb_abs_draws <- function(B, draws) {
  abs(tcrossprod(matrix(stats::rnorm(draws * ncol(B)), draws), B))
}

# Methods ---------------------------------------------------------------------------------

# Monte Carlo p-values of the max-|z| tests. `z` is in the order of decreasing |z|, the columns
# of `A` (draws of |Z|) in the same order.
#   single  p_j = P(max_k |Z_k| >= |z_j|) (Hothorn, Bretz & Westfall, 2008, Sec. 3.2, p. 5 of
#           the technical report)
#   step    p_i = max over l <= i of P(max_(k >= l) |Z_k| >= |z_l|), the step-down version. That
#           such extensions improve single-step procedures: ibid., pp. 5-6.
mb_maxt <- function(z, A) {
  z <- abs(z)
  m <- length(z)
  count <- numeric(m)
  top <- rep(-Inf, nrow(A))
  for (l in m:1) { # maxima over the columns l..m
    top <- pmax(top, A[, l])
    count[l] <- sum(top >= z[l])
  }
  top <- sort(top) # now the maxima over all columns
  single <- nrow(A) - findInterval(z, top, left.open = TRUE)
  s <- nrow(A) + 1
  list(single = (1 + single) / s, step = cummax((1 + count) / s))
}

# The k largest values of every row of A in decreasing order: what .resid_reference_curves() of
# the package returns, which does not give access to the draws of the single parameters.
mb_curves <- function(A, k) {
  A <- matrix(A[order(row(A), -A)], nrow(A), byrow = TRUE)
  A[, seq_len(k), drop = FALSE]
}

# Whole-number comparison: p-values are multiples of 1 / (draws + 1)
mb_reject <- function(p, draws) round(p * (draws + 1)) <= round(mb_alpha * (draws + 1))

# All methods for one dataset. `x` is the result of mb_match(). Returns a list with `methods`,
# one row per method, and `extra`, one row with quantities of the replicate.
#   reject        global decision
#   p             global p-value
#   n_flagged     number of flagged parameters
#   n_other       flagged parameters that are not among the omitted ones
#   n_equivalent  those of n_other whose index is a duplicate of that of an omitted parameter
#   detect_1..4   whether each omitted parameter is flagged, in the order of mb_omitted
mb_analyse <- function(x, chisq_p, omitted, draws) {
  z <- abs(x$z)
  m <- length(z)
  B <- mb_root(x$R)
  A <- mb_abs_draws(B, draws)
  p <- mb_maxt(z, A)
  curves <- mb_curves(A, min(15L, m))
  band <- function(k) {
    k <- min(k, m)
    env <- .global_envelope(z[seq_len(k)], curves[, seq_len(k), drop = FALSE],
                            level = 1 - mb_alpha, alternative = "greater")
    list(p = env$p_value, reject = mb_reject(env$p_value, draws),
         flagged = c(z[seq_len(k)] > env$upper, rep(FALSE, m - k)))
  }
  maxt <- function(p) {
    list(p = min(p), reject = any(mb_reject(p, draws)), flagged = mb_reject(p, draws))
  }
  holm <- x$tab$p_adjusted
  res <- list(
    # `<` as in modification_plot()
    holm   = list(p = min(holm), reject = any(holm < mb_alpha), flagged = holm < mb_alpha),
    maxt1  = maxt(p$single),
    maxt   = maxt(p$step),
    band15 = band(15L),
    band5  = band(5L),
    chisq  = list(p = chisq_p, reject = chisq_p < mb_alpha, flagged = NULL)
  )

  target <- match(names(omitted), x$par)
  if (anyNA(target)) stop("An omitted parameter has no modification index.")
  other <- !seq_len(m) %in% target
  equivalent <- other & apply(abs(x$R[, target, drop = FALSE]) > 1 - 1e-6, 1L, any)
  rows <- lapply(mb_methods, function(method) {
    r <- res[[method]]
    f <- r$flagged
    none <- is.null(f) # the chi-square test flags no parameter
    detect <- rep(NA, 4L)
    if (!none) detect[seq_along(target)] <- f[target]
    data.frame(method = method, reject = r$reject, p = r$p,
               n_flagged = if (none) NA else sum(f), n_other = if (none) NA else sum(f & other),
               n_equivalent = if (none) NA else sum(f & equivalent),
               detect_1 = detect[1], detect_2 = detect[2], detect_3 = detect[3],
               detect_4 = detect[4])
  })
  list(
    methods = do.call(rbind, rows),
    extra = data.frame(n_par = m, rank = ncol(B), max_z = z[1],
                       share_p05 = mean(x$tab$p_value < mb_alpha))
  )
}

# p-value of the model chi-square test: `pvalue` of fitMeasures() for ML, `pvalue.scaled` for MLR
# (Yuan-Bentler) and WLSMV (scaled and shifted). lavaan also stores a residual-based test of Browne.
mb_chisq_p <- function(fit, estimator) {
  name <- c(ML = "standard", MLR = "yuan.bentler.mplus", WLSMV = "scaled.shifted")[[estimator]]
  lavaan::lavInspect(fit, "test")[[name]]$pvalue
}

# One replicate: data, fit, all methods. The seeds of the data are below 1e6, those of the draws
# between 1e6 and 2e6, those of pilot.R and check.R above 2e6.
mb_one_rep <- function(cell, rep, sigma, draws = mb_draws) {
  seed <- 10000L * cell$data + rep
  seed_draws <- 1000000L + seed
  messages <- character(0)
  status <- "ok"
  improper <- NA
  out <- NULL
  d <- mb_data(sigma, cell$n, cell$dist, seed)
  tryCatch(
    withCallingHandlers(
      {
        fit <- mb_fit(cell$model, cell$dist, cell$estimator, d)
        if (lavaan::lavInspect(fit, "converged")) {
          improper <- !lavaan::lavInspect(fit, "post.check")
          x <- mb_match(mb_joint(fit), modification_indices(fit))
          if (nzchar(x$problem)) {
            status <- "mismatch"
            messages <- c(messages, x$problem)
          } else {
            set.seed(seed_draws)
            out <- mb_analyse(x, mb_chisq_p(fit, cell$estimator), mb_omitted_of(cell), draws)
          }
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
      out <<- NULL
      messages <<- c(messages, conditionMessage(e))
    }
  )
  extra <- if (is.null(out)) {
    data.frame(n_par = NA, rank = NA, max_z = NA, share_p05 = NA)
  } else {
    out$extra
  }
  list(
    status = cbind(data.frame(rep = rep, seed = seed, seed_draws = seed_draws, status = status,
                              improper = improper,
                              message = paste(unique(messages), collapse = " | ")), extra),
    methods = if (!is.null(out)) cbind(rep = rep, out$methods)
  )
}
