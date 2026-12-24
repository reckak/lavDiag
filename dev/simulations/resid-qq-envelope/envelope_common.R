# Study of the envelope of resid_qq(): design, data, fits and one replicate.
# Sourced by all scripts of this study and by the workers of the runners; see README.md.
# Sourcing only defines objects.
#
# The simulated curves and the envelope are those of the INSTALLED lavDiag: the parts of
# .resid_qq_reference() in R/resid_qq_helpers.R. The candidate test statistics for the
# envelope are defined here (QQ_STATISTICS); resid_qq() uses `ctail10`. The test of
# hopper_plot() is evaluated next to them. The data come from the generators of the
# extended hopper plot study (../hopper-reference/extended_common.R) with the same cell
# index and replicate numbers, so that both studies analyse the same datasets.

if (!exists("QQ_DIR")) {
  QQ_DIR <- normalizePath(file.path("dev", "simulations", "resid-qq-envelope"))
}
QQ_OUT <- file.path(QQ_DIR, "results")

QQ_LEVEL   <- 0.95
QQ_N_DRAWS <- 5000L
QQ_SEED    <- 70000000L   # seed of the draws: QQ_SEED + 100000 * cell index + replicate

# Replicates per cell
QQ_R_P09_CONT <- 1000L
QQ_R_P09_ORD  <- 500L
QQ_R_P30_CONT <- 300L
QQ_R_P30_ORD  <- 400L

# The generators, in an environment of their own
QQ_EXT <- new.env(parent = globalenv())
QQ_EXT$STUDY_DIR <- file.path(dirname(QQ_DIR), "hopper-reference")
sys.source(file.path(QQ_EXT$STUDY_DIR, "extended_common.R"), envir = QQ_EXT)

# ---- design -------------------------------------------------------------------

# 24 cells: 9 or 30 indicators; normal, heavy-tailed ("nonnormal") or ordinal data;
# the correct model at N = 200, 500 and 1000, and a model that omits a residual
# covariance of 0.10 at N = 500. `block` groups cells with similar run times.
qq_cells <- function() {
  g <- QQ_EXT$ext_cells()
  g <- g[g$p %in% c(9L, 30L) & g$type %in% c("normal", "nonnormal", "ordinal"), ]
  ordinal <- g$type == "ordinal"
  g$R <- ifelse(g$p == 9L, ifelse(ordinal, QQ_R_P09_ORD, QQ_R_P09_CONT),
                ifelse(ordinal, QQ_R_P30_ORD, QQ_R_P30_CONT))
  g$block <- sprintf("p%02d_%s", g$p, ifelse(ordinal, "ordinal", "continuous"))
  rownames(g) <- NULL
  g
}

# Variants: combinations of a fit and a reference.
#   fit          A: ML with its default standard errors, for which lavaan assumes normal
#                data; B: MLR; ordinal: WLSMV
#   reference, information
#                the arguments of resid_qq() with these names. `information` has no
#                effect for WLSMV
#   in_package   does resid_qq() offer the variant? The defaults for `information` are
#                A_robust, B_hybrid and robust
# `B_normal` is not in the package: resid_qq() stops for reference = "normal" if the
# z-statistics use standard errors from the data. The study keeps it as the evidence for
# that rule (dev/decisions.md, entry 28).
qq_variants <- function(type) {
  if (type == "ordinal") {
    data.frame(variant = "robust", fit = "ordinal", reference = "robust",
               information = "expected", in_package = TRUE)
  } else {
    data.frame(variant     = c("A_robust", "A_normal", "B_robust", "B_normal", "B_hybrid"),
               fit         = c("A", "A", "B", "B", "B"),
               reference   = c("robust", "normal", "robust", "normal", "robust"),
               information = c("expected", "expected", "observed", "expected", "expected"),
               in_package  = c(TRUE, TRUE, TRUE, FALSE, TRUE))
  }
}

# Input of the simulated curves for a fit and one variant (a row of qq_variants() or
# MISS_VARIANTS): .resid_qq_prepare() of the installed package.
#
# That function rejects the variants with `in_package = FALSE`: the normal-theory reference
# for MLR and, for plain ML, with missing values or standard errors from the observed
# information. They are prepared here as reference = "normal" is for the other plain ML
# fits: the displayed points are those of the fit, the factor B and the divisors `se` belong
# to the normal-theory reference.
#
# The warning that values are assumed to be missing completely at random is not passed on:
# it would appear in `message` of every replicate with missing values. `on_mcar` is called
# with it, e.g. to count these warnings.
qq_prepare <- function(fit, v, on_mcar = function(w) NULL) {
  ns      <- asNamespace("lavDiag")
  prepare <- get(".resid_qq_prepare", ns)
  withCallingHandlers({
    if (v$in_package) {
      prepare(fit, v$reference, v$information)
    } else {
      stopifnot(v$reference == "normal", v$information == "expected")
      prep <- prepare(fit, "robust")
      acov <- get(".resid_ref_observed", ns)(fit, "normal", "expected")$acov
      # all pairs displayed, none without sampling variance: the rows of B need no change
      stopifnot(nrow(acov$B) == nrow(prep$B), acov$se > 0, rowSums(prep$B^2) > 0)
      prep$B  <- acov$B
      prep$se <- acov$se
      prep
    }
  }, lavdiag_mcar_warning = function(w) {
    on_mcar(w)
    invokeRestart("muffleWarning")
  })
}

# Positions of the ordered z-statistics at which values are stored: the points whose
# plotting position (k - 0.5) / m is nearest to 5, 25 and 50 % (the lower one of two
# equally near points), their mirror images, the smallest and the largest one.
qq_positions <- function(m) {
  k <- pmax(floor(c(p05 = 0.05, p25 = 0.25, p50 = 0.50) * m + 0.5), 1)
  c(min = 1, k, p75 = m + 1 - k[["p25"]], p95 = m + 1 - k[["p05"]], max = m)
}
QQ_POS <- names(qq_positions(36))

# ---- test statistics ------------------------------------------------------------

# Candidates for the statistic that the Q-Q envelope compares. All of them use the same
# observed and simulated curves of ordered z-statistics; each one takes some of the
# positions and may transform the values:
#   share, count  only the lowest and the highest k of the m points of a group, with
#                 k = ceiling(share * m) or k = min(count, floor(m / 2)); all points if
#                 both are NA
#   centred       every curve minus its mean over all m points of the group, before the
#                 positions are selected
#   outward       values of the lower tail multiplied by -1 and a one-sided test, so that
#                 only points further out than expected count
# resid_qq() uses `ctail10` (.resid_qq_envelope() in the package; dev/decisions.md, entry
# 27). The last five, tails of the centred curves, were added after the first full run
# (see "Tests" in README.md).
QQ_STATISTICS <- data.frame(
  statistic = c("full", "centred", "tail05", "tail10", "k10", "k20", "out10", "outk10",
                "ctail05", "ctail10", "ctail25", "ck10", "cout10"),
  share     = c(NA, NA, 0.05, 0.10, NA, NA, 0.10, NA,
                0.05, 0.10, 0.25, NA, 0.10),
  count     = c(NA, NA, NA, NA, 10, 20, NA, 10,
                NA, NA, NA, 10, NA),
  centred   = c(FALSE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE,
                TRUE, TRUE, TRUE, TRUE, TRUE),
  outward   = c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, TRUE,
                FALSE, FALSE, FALSE, FALSE, TRUE)
)

# All tests of a variant: the candidates above and `hopper15`, the test of hopper_plot()
# with its default n_max, i.e. the one-sided envelope test of the 15 largest absolute
# residual correlations (qq_hopper()). It uses the residual correlations themselves, not
# the z-statistics, and therefore no divisors.
QQ_HOPPER_N <- 15L
QQ_TESTS    <- c(QQ_STATISTICS$statistic, "hopper15")

# Statistics whose limits are stored at the positions of qq_positions()
QQ_LIMITS_OF <- c("full", "tail10", "k10")

# Positions of a statistic (one row of QQ_STATISTICS): list with `columns`, the columns
# of the curves in increasing order, and `lower`, TRUE for those in the lower tail of
# their group. `group` is the group of every column; the points of a group are ordered.
qq_columns <- function(s, group) {
  parts <- lapply(unique(group), function(g) {
    j <- which(group == g)
    m <- length(j)
    stopifnot(m >= 2L)
    if (is.na(s$share) && is.na(s$count)) return(list(columns = j, lower = rep(FALSE, m)))
    # round(): 0.1 * m must not exceed a whole number by a rounding error
    k <- if (is.na(s$count)) ceiling(round(s$share * m, 8)) else min(s$count, floor(m / 2))
    list(columns = j[c(seq_len(k), seq(m - k + 1L, m))], lower = rep(c(TRUE, FALSE), each = k))
  })
  list(columns = unlist(lapply(parts, `[[`, "columns")), lower = unlist(lapply(parts, `[[`, "lower")))
}

# Values of a statistic for a matrix with one curve per row
qq_transform <- function(curves, s, group, at = qq_columns(s, group)) {
  if (s$centred) {
    for (g in unique(group)) {
      j <- which(group == g)
      curves[, j] <- curves[, j] - rowMeans(curves[, j, drop = FALSE])
    }
  }
  x <- curves[, at$columns, drop = FALSE]
  if (s$outward) x[, at$lower] <- -x[, at$lower]
  x
}

# Global envelope test of one statistic. `obs`: observed curve, `sim`: matrix of simulated
# curves, both ordered within groups. Returns `p_value`, `outside` (for all points; FALSE
# for those that the statistic does not use) and `lower` and `upper` (for all points, on
# the scale of the statistic; NA for those that it does not use).
qq_test <- function(name, obs, sim, group, level = QQ_LEVEL) {
  s   <- QQ_STATISTICS[QQ_STATISTICS$statistic == name, ]
  at  <- qq_columns(s, group)
  x   <- qq_transform(matrix(obs, 1L), s, group, at)[1L, ]
  env <- get(".global_envelope", asNamespace("lavDiag"))(
    x, qq_transform(sim, s, group, at), level, if (s$outward) "greater" else "two.sided"
  )
  outside <- rep(FALSE, length(obs))
  lower   <- upper <- rep(NA_real_, length(obs))
  outside[at$columns] <- x < env$lower | x > env$upper
  lower[at$columns]   <- env$lower
  upper[at$columns]   <- env$upper
  list(p_value = env$p_value, outside = outside, lower = lower, upper = upper)
}

# Test of hopper_plot() with the covariance matrix of a variant, for a single group. `cor`:
# residual correlations of all pairs, `prep`: result of qq_prepare(). The draws are
# those of .hopper_reference() with the same seed. Returns `p_value`, `n_out` (number of
# the 15 positions outside), and the observed value and the simultaneous limit at rank 1.
qq_hopper <- function(cor, prep, n_draws, seed, level = QQ_LEVEL) {
  # all pairs displayed, none without sampling variance (.hopper_reference() sets those to 0)
  stopifnot(length(prep$rows) == 1L, nrow(prep$B) == length(cor), rowSums(prep$B^2) > 0)
  ns  <- asNamespace("lavDiag")
  obs <- sort(abs(cor), decreasing = TRUE)[seq_len(QQ_HOPPER_N)]
  sim <- withr::with_seed(seed, get(".resid_reference_curves", ns)(
    prep$B, data.frame(group = rep("1", nrow(prep$B))), n_draws, QQ_HOPPER_N
  ))$curves
  env <- get(".global_envelope", ns)(obs, sim, level, "greater")
  list(p_value = env$p_value, n_out = sum(obs > env$upper), abs_cor = obs[1L], limit = env$upper[1L])
}

# ---- fits ---------------------------------------------------------------------

qq_fit <- function(dat, cell, fit) {
  model <- QQ_EXT$ext_model(cell$p)
  switch(
    fit,
    A       = lavaan::cfa(model, data = dat, estimator = "ML", baseline = FALSE),
    B       = lavaan::cfa(model, data = dat, estimator = "MLR", baseline = FALSE),
    ordinal = lavaan::cfa(model, data = dat, ordered = TRUE, baseline = FALSE)
  )
}

# Value, error message and warnings of an expression. `error` is NA without an error,
# `warnings` is NA without a warning.
qq_catch <- function(expr) {
  w <- character()
  error <- NA_character_
  value <- withCallingHandlers(
    tryCatch(expr, error = function(e) {
      error <<- conditionMessage(e)
      NULL
    }),
    warning = function(cond) {
      w <<- c(w, conditionMessage(cond))
      invokeRestart("muffleWarning")
    }
  )
  list(value = value, error = error,
       warnings = if (length(w)) paste(unique(w), collapse = " | ") else NA_character_)
}

# ---- one replicate --------------------------------------------------------------

# Columns stored per replicate and variant (`rows`):
#   rep, variant
#   status       "ok"; "fit_error"; "nonconverged"; "engine_error" (no envelope).
#                Everything below is NA unless the status is "ok", except neg_var and
#                mean_cor, which are also known for "engine_error"
#   message      error message, or the warnings of the fit and of the engine
#   neg_var      any negative variance estimate (such replicates stay "ok")
#   mean_cor     mean of the residual correlations over all pairs
#   mean_z, sd_z mean and standard deviation of the observed z-statistics
#   sd_mean_sim  standard deviation over the simulated curves of the mean of a curve: what
#                the reference expects for the variation of mean_z between datasets
#   mean_sd_sim  mean over the simulated curves of the standard deviation within a curve:
#                what the reference expects for sd_z
#   hopper_abs_cor, hopper_limit
#                largest absolute residual correlation and the simultaneous limit of
#                `hopper15` at this rank
#   diag_inside  lower <= expected <= upper of the statistic `full` at every point: the
#                diagonal of the plot lies inside the envelope
#   <v>_<pos>    v = z, expected, median at the positions of qq_positions()
#   <s>_lower_<pos>, <s>_upper_<pos>
#                limits of the statistics s in QQ_LIMITS_OF at these positions; NA where
#                the statistic does not use the position
QQ_VALUES <- c("neg_var", "mean_cor", "mean_z", "sd_z", "sd_mean_sim", "mean_sd_sim",
               "hopper_abs_cor", "hopper_limit", "diag_inside",
               paste(rep(c("z", "expected", "median",
                           paste(rep(QQ_LIMITS_OF, each = 2), c("lower", "upper"), sep = "_")),
                         each = length(QQ_POS)),
                     QQ_POS, sep = "_"))

qq_row <- function(rep, variant, status, message = NA_character_, values = NULL) {
  stopifnot(names(values) %in% QQ_VALUES)
  v <- stats::setNames(rep(NA_real_, length(QQ_VALUES)), QQ_VALUES)
  v[names(values)] <- values
  data.frame(rep = rep, variant = variant, status = status, message = message, as.list(v))
}

# Everything that is stored for one envelope. `prep` is a result of qq_prepare()
# for a single group, `sim` one of .resid_qq_curves(), `hopper` one of qq_hopper(). Returns
# `values` (columns of `rows` from mean_z on) and `tests` with one row per test (QQ_TESTS):
#   p_value      of the global envelope test
#   n_out        number of points outside the envelope
#   out_lower_tail, out_centre, out_upper_tail
#                any point outside among the lowest 10 %, the central 80 % and the highest
#                10 % of all positions (plotting position (k - 0.5) / m); NA for `hopper15`
qq_evaluate <- function(prep, sim, hopper) {
  p   <- prep$points
  m   <- nrow(p)
  pp  <- (seq_len(m) - 0.5) / m
  k   <- qq_positions(m)
  at  <- function(x, what) stats::setNames(x[k], paste(what, names(k), sep = "_"))
  res <- lapply(stats::setNames(nm = QQ_STATISTICS$statistic), qq_test,
                obs = p$z, sim = sim, group = p$group)
  limits <- lapply(QQ_LIMITS_OF, function(s) {
    c(at(res[[s]]$lower, paste0(s, "_lower")), at(res[[s]]$upper, paste0(s, "_upper")))
  })
  mean_sim <- rowMeans(sim)
  sd_sim   <- sqrt(rowSums((sim - mean_sim)^2) / (m - 1))
  median   <- stats::setNames(apply(sim[, k], 2L, stats::median), paste("median", names(k), sep = "_"))
  list(
    values = c(
      mean_z      = mean(p$z),
      sd_z        = stats::sd(p$z),
      sd_mean_sim = stats::sd(mean_sim),
      mean_sd_sim = mean(sd_sim),
      hopper_abs_cor = hopper$abs_cor,
      hopper_limit   = hopper$limit,
      diag_inside = all(res$full$lower <= p$expected & p$expected <= res$full$upper),
      at(p$z, "z"), at(p$expected, "expected"), median, unlist(limits)
    ),
    tests = data.frame(
      statistic      = QQ_TESTS,
      p_value        = c(vapply(res, function(x) x$p_value, 0), hopper$p_value),
      n_out          = c(vapply(res, function(x) sum(x$outside), 0L), hopper$n_out),
      out_lower_tail = c(vapply(res, function(x) any(x$outside[pp <= 0.1]), NA), NA),
      out_centre     = c(vapply(res, function(x) any(x$outside[pp > 0.1 & pp < 0.9]), NA), NA),
      out_upper_tail = c(vapply(res, function(x) any(x$outside[pp >= 0.9]), NA), NA),
      row.names      = NULL
    )
  )
}

# Seed of the draws; the same for all variants of a replicate
qq_seed <- function(cell, rep) QQ_SEED + 100000L * cell$idx + rep

# One dataset, its fits, all variants and all tests. Returns `rows` (one row per
# variant), `tests` (one row per variant and test, only for variants with an
# envelope), `z` (list with the ordered z-statistics per variant, NULL without an
# envelope) and `sec` (elapsed seconds).
qq_one_rep <- function(cell, rep, n_draws = QQ_N_DRAWS) {
  t0 <- proc.time()[["elapsed"]]
  # The datasets are those of the hopper study only with R's default generators
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  curves   <- get(".resid_qq_curves", asNamespace("lavDiag"))
  variants <- qq_variants(cell$type)
  dat      <- QQ_EXT$ext_gen_data(cell, rep)
  seed     <- qq_seed(cell, rep)

  rows <- tests <- z <- list()
  for (f in unique(variants$fit)) {
    v   <- variants[variants$fit == f, ]
    fit <- qq_catch(qq_fit(dat, cell, f))
    if (!is.na(fit$error)) {
      rows[v$variant] <- lapply(v$variant, function(i) qq_row(rep, i, "fit_error", fit$error))
      next
    }
    if (!isTRUE(lavaan::lavInspect(fit$value, "converged"))) {
      rows[v$variant] <- lapply(v$variant, function(i) qq_row(rep, i, "nonconverged", fit$warnings))
      next
    }
    est <- lavaan::parameterEstimates(fit$value, se = FALSE)
    cor <- lavaan::lavResiduals(fit$value, type = "cor.bentler", se = FALSE, zstat = FALSE,
                                summary = FALSE)$cov
    # as in resid_cor(); the two triangles differ by rounding errors
    cor <- cor[upper.tri(cor)]
    of_fit <- c(neg_var  = any(est$est[est$op == "~~" & est$lhs == est$rhs] < 0),
                mean_cor = mean(cor))
    for (j in seq_len(nrow(v))) {
      i <- v$variant[j]
      x <- qq_catch({
        prep <- qq_prepare(fit$value, v[j, ])
        sim  <- withr::with_seed(seed, curves(prep, n_draws))
        qq_evaluate(prep, sim, qq_hopper(cor, prep, n_draws, seed))
      })
      if (!is.na(x$error)) {
        rows[[i]] <- qq_row(rep, i, "engine_error", x$error, of_fit)
      } else {
        w <- stats::na.omit(c(fit$warnings, x$warnings))
        rows[[i]]  <- qq_row(rep, i, "ok", if (length(w)) paste(w, collapse = " | ") else NA_character_,
                             c(of_fit, x$value$values))
        tests[[i]] <- data.frame(rep = rep, variant = i, x$value$tests)
        z[[i]]     <- prep$points$z
      }
    }
  }
  list(rows = do.call(rbind, unname(rows)), tests = do.call(rbind, unname(tests)), z = z,
       sec = proc.time()[["elapsed"]] - t0)
}

# Does the stored result of one variant agree exactly with the engines of the installed
# package? `v`: row of the variant, `seed` and `n_draws`: of the draws, `row`: its row of
# `rows`, `tests`: its rows of `tests`, `z`: its observed curve. Returns a data frame with
#   ctail10    the p-value of `ctail10`, the number of points outside and the observed
#              curve are identical to those of .resid_qq_reference(). For a variant that
#              this function rejects (`in_package = FALSE`), to those of
#              .resid_qq_envelope() with qq_prepare()
#   hopper15   the p-value of `hopper15`, the observed value and the limit at rank 1 are
#              identical to those of .hopper_reference(), which offers every variant
qq_check_variant <- function(fit, v, seed, n_draws, row, tests, z) {
  ns   <- asNamespace("lavDiag")
  args <- list(level = QQ_LEVEL, n_draws = n_draws, seed = seed)
  test <- function(s) tests[tests$statistic == s, ]
  e <- suppressWarnings(if (v$in_package) {
    do.call(get(".resid_qq_reference", ns),
            c(list(fit, reference = v$reference, information = v$information), args))
  } else {
    do.call(get(".resid_qq_envelope", ns), c(list(qq_prepare(fit, v)), args))
  })
  h <- suppressWarnings(do.call(
    get(".hopper_reference", ns),
    c(list(fit, n_max = QQ_HOPPER_N, reference = v$reference, information = v$information), args)
  ))
  data.frame(
    variant  = v$variant,
    ctail10  = identical(test("ctail10")$p_value, e$p_value[1]) &&
      test("ctail10")$n_out == sum(e$z < e$lower | e$z > e$upper, na.rm = TRUE) &&
      identical(z, e$z),
    hopper15 = identical(test("hopper15")$p_value, h$p_value[1]) &&
      identical(row$hopper_abs_cor, h$abs_cor[1]) && identical(row$hopper_limit, h$simultaneous[1])
  )
}

# qq_check_variant() for all variants with an envelope of one replicate. `x`: result of
# qq_one_rep()
qq_check_engines <- function(cell, rep, x = qq_one_rep(cell, rep)) {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  dat <- QQ_EXT$ext_gen_data(cell, rep)
  v   <- qq_variants(cell$type)
  v   <- v[v$variant %in% x$rows$variant[x$rows$status == "ok"], ]
  do.call(rbind, lapply(seq_len(nrow(v)), function(j) {
    i   <- v$variant[j]
    fit <- suppressWarnings(qq_fit(dat, cell, v$fit[j]))
    data.frame(cell = cell$id, rep = rep, qq_check_variant(
      fit, v[j, ], qq_seed(cell, rep), QQ_N_DRAWS, x$rows[x$rows$variant == i, ],
      x$tests[x$tests$variant == i, ], x$z[[i]]
    ))
  }))
}

# Stops unless every value of qq_check_variant() is TRUE. `check`: its rows for replicate
# 1 of all cells, `say`: function that writes to the log
qq_check_report <- function(check, say) {
  bad <- !(check$ctail10 & check$hopper15)
  if (any(bad)) {
    say("CHECK FAILED: `ctail10` or `hopper15` differ from the engines of the package")
    print(check[bad, ], row.names = FALSE)
    stop("`ctail10` or `hopper15` differ from the engines of the package.", call. = FALSE)
  }
  say(sprintf(paste0("CHECK: replicate 1 of %d cells is identical to the engines of the package ",
                     "(`ctail10` and `hopper15`: %d envelopes each)"),
              length(unique(check$cell)), nrow(check)))
}

# ---- result files ---------------------------------------------------------------

# Contents of result files of envelope_run.R or envelope_missing.R, as a list. Stops if a
# file holds another set of tests than QQ_TESTS, i.e. was computed before QQ_STATISTICS
# changed: a runner would skip or replace such a file, a summary would mix the sets. A file
# in which no replicate has an envelope holds no tests and is accepted.
qq_read <- function(files) {
  res   <- lapply(files, readRDS)
  stale <- !vapply(res, function(x) is.null(x$tests) || setequal(x$tests$statistic, QQ_TESTS), NA)
  if (any(stale)) {
    stop("Result files with another set of tests than QQ_TESTS in envelope_common.R:\n",
         paste0("  ", basename(dirname(files[stale])), "/", basename(files[stale]), collapse = "\n"),
         "\nMove them away and run these cells again.", call. = FALSE)
  }
  res
}

# Number of replicates in every result file, 0 without a file. Stops as qq_read() does
qq_done <- function(files) {
  done  <- integer(length(files))
  found <- file.exists(files)
  done[found] <- vapply(qq_read(files[found]), function(x) as.integer(x$R), 0L)
  done
}

# ---- installed package ----------------------------------------------------------

# The workers use the installed lavDiag. Stop if it has no envelope for resid_qq() or
# if the functions of the two helper files differ from those in R/ of this checkout.
qq_check_installed <- function() {
  advice <- "Install the current version first: devtools::install(upgrade = FALSE)."
  if (!requireNamespace("lavDiag", quietly = TRUE)) {
    stop("lavDiag is not installed. ", advice, call. = FALSE)
  }
  ns <- asNamespace("lavDiag")
  if (!exists(".resid_qq_reference", envir = ns, inherits = FALSE)) {
    stop("The installed lavDiag has no .resid_qq_reference(). ", advice, call. = FALSE)
  }
  code <- function(x) deparse(if (is.function(x)) utils::removeSource(x) else x)
  for (file in c("resid_qq_helpers.R", "resid_reference_helpers.R")) {
    src <- new.env(parent = ns)
    sys.source(file.path(QQ_DIR, "..", "..", "..", "R", file), envir = src, keep.source = FALSE)
    for (f in ls(src, all.names = TRUE)) {
      if (!exists(f, envir = ns, inherits = FALSE) ||
          !identical(code(get(f, src)), code(get(f, ns)))) {
        stop("`", f, "` of the installed lavDiag differs from R/", file, ". ", advice, call. = FALSE)
      }
    }
  }
  invisible(TRUE)
}
