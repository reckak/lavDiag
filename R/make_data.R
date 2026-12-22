#' @description
#' Internal generator for small mixed-type datasets (ordinal + continuous)
#' used in examples and unit tests. Not exported.
#' @keywords internal
#' @noRd
.make_data <- function(
    n        = 120,
    rho      = 0.30,
    load_o   = c(.30, .40, .50),
    load_c   = c(.30, .40, .50),
    n_cat    = 2,
    thr      = 0,
    groups   = FALSE,
    g_diff   = c(F1 = 0.0, F2 = 0.0),
    seed     = 2025
) {
  stopifnot(length(load_o) == 3L, length(load_c) == 3L)
  if (length(thr) != (n_cat - 1L)) stop("thr must have length n_cat - 1")

  set.seed(seed)

  # latens ~ N(0,1) with rho correlation
  Sig <- matrix(c(1, rho, rho, 1), 2, 2)
  L   <- chol(Sig)
  Z   <- matrix(stats::rnorm(n * 2L), n, 2L)
  Eta <- Z %*% L
  colnames(Eta) <- c("F1", "F2")

  # Optional 2-group design
  if (isTRUE(groups)) {
    g <- rep(1:2, length.out = n)
    Eta[g == 2, "F1"] <- Eta[g == 2, "F1"] + g_diff["F1"]
    Eta[g == 2, "F2"] <- Eta[g == 2, "F2"] + g_diff["F2"]
  } else {
    g <- NULL
  }

  # Ordinal indcators (F1): y* -> cut -> integer 1..n_cat
  make_ord <- function(lambda, eta, thr) {
    eps_sd <- sqrt(max(1 - lambda^2, 1e-6))
    ystar  <- lambda * eta + stats::rnorm(length(eta), sd = eps_sd)
    as.integer(cut(ystar, breaks = c(-Inf, thr, Inf), labels = FALSE))
  }
  o1 <- make_ord(load_o[1], Eta[, "F1"], thr)
  o2 <- make_ord(load_o[2], Eta[, "F1"], thr)
  o3 <- make_ord(load_o[3], Eta[, "F1"], thr)

  # Continous indicators (F2)
  make_cont <- function(lambda, eta) {
    eps_sd <- sqrt(max(1 - lambda^2, 1e-6))
    as.numeric(lambda * eta + stats::rnorm(length(eta), sd = eps_sd))
  }
  c1 <- make_cont(load_c[1], Eta[, "F2"])
  c2 <- make_cont(load_c[2], Eta[, "F2"])
  c3 <- make_cont(load_c[3], Eta[, "F2"])

  df <- data.frame(o1, o2, o3, c1, c2, c3)
  if (!is.null(g)) df$group <- factor(g)
  df
}

# Common model strings ---------------------------------------------------------
# The items are listed from the strongest to the weakest loading (o3/c3 = .50,
# o2/c2 = .40, o1/c1 = .30), so the marker item that fixes the scale of each
# factor is the strongest one. With the weakest item as the marker, lavaan
# 0.7.4 warned in small samples that the marker is a poor item (corrected
# item-total correlation below its option `bad.marker.crit` = 0.1).
.model_mixed <- '
  F1 =~ o3 + o2 + o1    # ordinal block
  F2 =~ c3 + c2 + c1    # continuous block
'

.model_cont <- '
  F2 =~ c3 + c2 + c1
'

.model_ord <- '
  F1 =~ o3 + o2 + o1
'

# Fit builders ----------------------------------------------------------------
.fit_mixed <- function(n = 1000, estimator = "WLSMV", parameterization = "delta",
                       n_cat = 2, thr = 0) {
  d  <- .make_data(n = n, n_cat = n_cat, thr = thr)   # mixed: o* ordinal, c* continuous
  ord <- c("o1","o2","o3")
  lavaan::cfa(
    .model_mixed,
    data             = d,
    ordered          = ord,
    estimator        = estimator,
    parameterization = parameterization
  )
}

.fit_mixed_mg <- function(n = 2000, estimator = "WLSMV", parameterization = "delta") {
  d  <- .make_data(n = n, n_cat = 2, groups = TRUE, g_diff = c(F1 = 0.2, F2 = -0.1))
  ord <- c("o1","o2","o3")
  lavaan::cfa(
    .model_mixed,
    data             = d,
    group            = "group",
    ordered          = ord,
    estimator        = estimator,
    parameterization = parameterization,
    meanstructure    = TRUE
  )
}

.fit_cont <- function(n = 120) {
  d <- .make_data(n = n, n_cat = 2)
  d <- d[, c("c1","c2","c3")]  # keep only continuous block
  lavaan::cfa(
    .model_cont,
    data          = d,
    meanstructure = TRUE
  )
}

.fit_ord <- function(n = 120, estimator = "WLSMV", parameterization = "delta") {
  d <- .make_data(n = n, n_cat = 2)
  lavaan::cfa(
    .model_ord,
    data             = d[, c("o1","o2","o3")],
    ordered          = c("o1","o2","o3"),
    estimator        = estimator,
    parameterization = parameterization,
    meanstructure    = TRUE
  )
}

# Binary indicators -------------------------------------------------------------
# One factor with six binary items b1-b6 (y* = lambda * eta + e cut at 0, as in
# psych::sim.congeneric(cuts = 0)), coded 0/1. Six items give 2^6 response
# patterns, i.e. enough distinct factor scores for the default GAM basis of
# item_data() (k = 10). With groups = TRUE, rows alternate between groups 1, 2.
.make_bin_data <- function(n = 500, load = seq(0.4, 0.9, by = 0.1),
                           groups = FALSE, seed = 2025) {
  set.seed(seed)
  eta <- stats::rnorm(n)
  d <- as.data.frame(lapply(load, function(l) {
    as.integer(l * eta + stats::rnorm(n, sd = sqrt(1 - l^2)) > 0)
  }))
  names(d) <- paste0("b", seq_along(load))
  if (isTRUE(groups)) d$group <- factor(rep(1:2, length.out = n))
  d
}

#' Mixed indicators of one factor for testing logistic and continuous GAMs
#'
#' The continuous items keep the factor scores from separating the binary
#' responses, even with just three binary items.
#' @keywords internal
#' @noRd
.fit_binary_mixed <- function() {
  set.seed(2025)
  eta <- stats::rnorm(300)
  d <- as.data.frame(lapply(seq(0.3, 0.8, by = 0.1), function(lambda) {
    lambda * eta + stats::rnorm(length(eta), sd = sqrt(1 - lambda^2))
  }))
  names(d) <- c("o1", "o2", "o3", "c1", "c2", "c3")
  ord <- c("o1", "o2", "o3")
  d[ord] <- lapply(d[ord], function(x) 1L + (x > 0))
  lavaan::cfa("F1 =~ c3 + c2 + c1 + o3 + o2 + o1", data = d, ordered = ord)
}

.model_bin <- '
  F =~ b1 + b2 + b3 + b4 + b5 + b6
'

# ordered = TRUE: WLSMV with ordinal items; FALSE: the 0/1 items as continuous.
.fit_bin <- function(n = 500, ordered = TRUE, groups = FALSE) {
  d <- .make_bin_data(n = n, groups = groups)
  lavaan::cfa(
    .model_bin,
    data          = d,
    ordered       = if (isTRUE(ordered)) paste0("b", 1:6) else NULL,
    group         = if (isTRUE(groups)) "group" else NULL,
    meanstructure = TRUE
  )
}

# Residual covariance between ordinal items ------------------------------------
# One factor with four ordinal items r1-r4 (y* = lambda * eta + e cut at
# `thr`, coded 1..3), whose residuals e1, e2 have the correlation `rho`
# (tests of plausible_values() with a non-diagonal Theta).
.make_rescov_data <- function(n = 1000, load = c(0.6, 0.6, 0.7, 0.7), rho = 0.5,
                              thr = c(-0.5, 0.5), seed = 2025) {
  set.seed(seed)
  eta <- stats::rnorm(n)
  th  <- 1 - load^2
  e   <- matrix(stats::rnorm(n * 4L), n, 4L) %*% diag(sqrt(th))
  e[, 2] <- rho * sqrt(th[2] / th[1]) * e[, 1] + sqrt(th[2] * (1 - rho^2)) * stats::rnorm(n)
  ystar <- outer(eta, load) + e
  d <- as.data.frame(apply(ystar, 2L, function(x) as.integer(cut(x, c(-Inf, thr, Inf)))))
  names(d) <- paste0("r", 1:4)
  d
}

.fit_rescov <- function(n = 1000, parameterization = "delta") {
  lavaan::cfa(
    "F =~ r1 + r2 + r3 + r4\n r1 ~~ r2",
    data             = .make_rescov_data(n = n),
    ordered          = paste0("r", 1:4),
    estimator        = "WLSMV",
    parameterization = parameterization
  )
}

# Residual covariance between an ordinal and a continuous item -----------------
# One factor with five items: y1 ordinal (three categories), y2 binary, y3-y5
# continuous with non-zero intercepts and different scales. The residuals of
# y1* and y3 have the correlation `rho`, and every item has `n_miss` missing
# values (tests of plausible_values() with a non-diagonal Theta across item
# types and missing data).
.make_mixed_rescov_data <- function(n = 600, load = c(0.7, 0.6, 0.8, 0.7, 0.6), rho = 0.5,
                                    n_miss = 60, seed = 2025) {
  set.seed(seed)
  eta <- stats::rnorm(n)
  th  <- 1 - load^2
  e   <- matrix(stats::rnorm(n * 5L), n, 5L) %*% diag(sqrt(th))
  e[, 3] <- rho * sqrt(th[3] / th[1]) * e[, 1] + sqrt(th[3] * (1 - rho^2)) * stats::rnorm(n)
  ystar <- outer(eta, load) + e
  d <- data.frame(
    y1 = as.integer(cut(ystar[, 1], c(-Inf, -0.5, 0.5, Inf))),
    y2 = as.integer(ystar[, 2] > 0),
    y3 = 2 + ystar[, 3],
    y4 = -1 + 1.5 * ystar[, 4],
    y5 = 3 + 0.5 * ystar[, 5]
  )
  for (v in names(d)) d[[v]][sample.int(n, n_miss)] <- NA
  d
}

.fit_mixed_rescov <- function(n = 600) {
  lavaan::cfa(
    "f =~ y1 + y2 + y3 + y4 + y5\n y1 ~~ y3",
    data      = .make_mixed_rescov_data(n = n),
    ordered   = c("y1", "y2"),
    estimator = "WLSMV",
    missing   = "pairwise"
  )
}

# Real data for value tests of the ordinal branch -----------------------------
# Holzinger & Swineford (1939) data shipped with lavaan, with the items in
# `ordinal` (default x1-x9) cut at their tertiles into three ordered categories
# coded first, first + 1, first + 2 (default 1, 2, 3; first = 0 gives 0, 1, 2).
# Items not in `ordinal` keep their continuous values.
.hs_ord <- function(first = 1L, ordinal = paste0("x", 1:9)) {
  d <- lavaan::HolzingerSwineford1939
  for (v in ordinal) {
    br <- unique(stats::quantile(d[[v]], probs = c(0, 1/3, 2/3, 1)))
    d[[v]] <- as.integer(cut(d[[v]], breaks = br, include.lowest = TRUE)) + as.integer(first) - 1L
  }
  d
}

.model_hs_ord <- '
  visual  =~ x1 + x2 + x3
  textual =~ x4 + x5 + x6
  speed   =~ x7 + x8 + x9
'

# WLSMV fit of `model` to .hs_ord(first, ordinal); the items of `ordinal` in the
# model are ordinal (all x1-x9 by default), the others continuous. first = 0L
# gives items coded 0, 1, 2 (lavaan stores them as 1, 2, 3).
.fit_hs_ord <- function(model = .model_hs_ord, parameterization = "delta",
                        group = NULL, group.equal = "", std.lv = FALSE,
                        first = 1L, ordinal = paste0("x", 1:9)) {
  d   <- .hs_ord(first = first, ordinal = ordinal)
  ov  <- lavaan::lavNames(lavaan::lavaanify(model), "ov")
  ord <- intersect(ordinal, ov)
  lavaan::cfa(
    model,
    data             = d,
    ordered          = ord,
    estimator        = "WLSMV",
    parameterization = parameterization,
    group            = group,
    group.equal      = group.equal,
    std.lv           = std.lv
  )
}

# Real data for value tests of continuous models with df > 0 -------------------
# Holzinger & Swineford (1939) data shipped with lavaan. With n_miss > 0, each of
# x1-x9 has n_miss missing values, drawn completely at random.
.hs_cont <- function(n_miss = 0, seed = 2025) {
  d <- lavaan::HolzingerSwineford1939
  if (n_miss > 0) {
    withr::with_seed(seed, {
      for (v in paste0("x", 1:9)) d[[v]][sample.int(nrow(d), n_miss)] <- NA
    })
  }
  d
}

# Fit of `model` to .hs_cont(n_miss) with all items continuous. The default, the
# three-factor model for x1-x9, has 24 degrees of freedom (.fit_cont() has none)
# and does not fit well. FIML: missing = "ml", n_miss = 30. Further arguments are
# passed on to lavaan::cfa().
.fit_hs_cont <- function(model = .model_hs_ord, estimator = "ML",
                         group = NULL, group.equal = "",
                         missing = "listwise", n_miss = 0, ...) {
  lavaan::cfa(
    model,
    data        = .hs_cont(n_miss = n_miss),
    estimator   = estimator,
    group       = group,
    group.equal = group.equal,
    missing     = missing,
    ...
  )
}
