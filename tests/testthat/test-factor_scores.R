# factor_scores(): one lavaan::lavPredict() call, the same columns and column
# types for every kind of model, optional re-scoring of extreme ML scores.

.m2   <- "visual =~ x1 + x2 + x3\n textual =~ x4 + x5 + x6"
.ord3 <- c("x1", "x2", "x3")

# Continuous, ordinal and mixed indicators, one and two groups (fitted once)
.fs_cache <- new.env()
fs_fits <- function() {
  if (is.null(.fs_cache$fits)) {
    hs <- lavaan::HolzingerSwineford1939
    .fs_cache$fits <- list(
      cont     = lavaan::cfa(.m2, hs, meanstructure = TRUE),
      cont_mg  = lavaan::cfa(.m2, hs, group = "school", meanstructure = TRUE),
      ord      = .fit_hs_ord(.m2),
      ord_mg   = .fit_hs_ord(.m2, group = "school"),
      mixed    = .fit_hs_ord(.m2, ordinal = .ord3),
      mixed_mg = .fit_hs_ord(.m2, ordinal = .ord3, group = "school")
    )
  }
  .fs_cache$fits
}

# Scoring takes most of the time of this file, so what several tests need is computed
# once: the default scores, the scores with all optional columns, the rule "mad", and the
# references, which are lavaan's own scores and standard errors.
fs_once <- function(key, expr) {
  if (is.null(.fs_cache[[key]])) .fs_cache[[key]] <- expr
  .fs_cache[[key]]
}
fs_default <- function(nm) fs_once(paste("default", nm), factor_scores(fs_fits()[[nm]]))
fs_full <- function(nm) {
  fs_once(paste("full", nm),
          factor_scores(fs_fits()[[nm]], se = TRUE, flag_column = TRUE, diagnostics = TRUE))
}
fs_mad <- function(nm) {
  fs_once(paste("mad", nm),
          factor_scores(fs_fits()[[nm]], extreme_rule = "mad", flag_column = TRUE, diagnostics = TRUE))
}
fs_lavaan <- function(nm, method = "ml") {
  fs_once(paste("lavaan", nm, method),
          lavaan::lavPredict(fs_fits()[[nm]], method = method, se = "standard"))
}

# Plain data frame without the class and metadata of factor_scores()
plain_df <- function(x) as.data.frame(.fs_plain(x))

# lavaan's per-group output stacked into one plain matrix
lav_stack <- function(x) {
  do.call(rbind, lapply(.fs_as_list(x), function(m) unclass(as.matrix(m))))
}

# lavaan's standard errors, one row per case (lavaan returns a single row per
# group when they are the same for all cases)
lav_se <- function(pred) {
  n <- vapply(.fs_as_list(pred), NROW, integer(1))
  s <- attr(pred, "se")
  do.call(rbind, lapply(seq_along(s), function(g) {
    m <- unclass(as.matrix(s[[g]]))
    if (nrow(m) == 1L) m[rep(1L, n[g]), , drop = FALSE] else m
  }))
}

test_that("factor_scores() returns the same columns and types for every model", {
  skip_on_cran()
  fits <- fs_fits()
  for (nm in names(fits)) {
    fit <- fits[[nm]]
    lv  <- lavaan::lavNames(fit, "lv")
    ov  <- colnames(.fs_as_list(lavaan::lavInspect(fit, "data"))[[1L]])
    n   <- sum(lavaan::lavInspect(fit, "nobs"))
    mg  <- grepl("_mg$", nm)

    # Default arguments: anchors, scores, observed variables
    if (nm %in% c("cont", "cont_mg", "mixed_mg")) {
      expect_identical(names(fs_default(nm)), c(".rid", ".gid", ".group", lv, ov), info = nm)
    }

    # All optional columns
    all_cols <- fs_full(nm)
    expect_identical(class(all_cols), c("lavdiag_factor_scores", "tbl_df", "tbl", "data.frame"),
                     info = nm)
    expect_equal(nrow(all_cols), n, info = nm)
    expect_identical(
      names(all_cols),
      c(".rid", ".gid", ".group", lv, paste0(".se_", lv), ov, ".fs_corrected", ".fs_metric"),
      info = nm
    )
    types <- vapply(all_cols, typeof, character(1))
    expect_identical(unname(types[c(".rid", ".gid", ".group", ".fs_corrected", ".fs_metric")]),
                     c("integer", "integer", "character", "logical", "double"), info = nm)
    expect_true(all(types[c(lv, paste0(".se_", lv), ov)] == "double"), info = nm)
    # plain vectors: no lavaan.matrix class, no dim, no names
    expect_true(all(vapply(all_cols, function(x) is.null(attributes(x)), logical(1))), info = nm)

    # Anchors
    expect_identical(all_cols$.rid, as.integer(unlist(lavaan::lavInspect(fit, "case.idx"))), info = nm)
    if (mg) {
      gl <- lavaan::lavInspect(fit, "group.label")
      expect_identical(unique(all_cols$.group), gl, info = nm)
      expect_identical(all_cols$.gid, match(all_cols$.group, gl), info = nm)
    } else {
      expect_true(all(is.na(all_cols$.group)), info = nm)
      expect_true(all(all_cols$.gid == 1L), info = nm)
    }
  }
})

test_that("factor_scores() returns lavaan's scores, standard errors and data", {
  skip_on_cran()
  fits <- fs_fits()
  for (nm in names(fits)) {
    fit  <- fits[[nm]]
    lv   <- lavaan::lavNames(fit, "lv")
    ref  <- fs_lavaan(nm)
    out  <- fs_full(nm)
    # the re-scored cases have a test of their own below
    keep <- which(!out$.fs_corrected)
    expect_gt(length(keep), 100L)

    expect_equal(unname(as.matrix(out[keep, lv])), unname(lav_stack(ref)[keep, lv, drop = FALSE]),
                 tolerance = 1e-10, info = nm)
    expect_equal(unname(as.matrix(out[keep, paste0(".se_", lv)])),
                 unname(lav_se(ref)[keep, lv, drop = FALSE]), tolerance = 1e-10, info = nm)
    dat <- lav_stack(lavaan::lavInspect(fit, "data"))
    expect_equal(unname(as.matrix(out[colnames(dat)])), unname(dat), info = nm)
  }
})

test_that("standard errors belong to the method that gave the scores", {
  # lavPredict_parallel() of lavDiag 0.1.0 returned ML (Bartlett) scores of
  # continuous-only models together with the standard errors of regression
  # (EBM) scores, because its second lavPredict() call for the standard errors
  # did not pass `method`.
  fit <- lavaan::cfa(.m2, lavaan::HolzingerSwineford1939, meanstructure = TRUE)
  lv  <- lavaan::lavNames(fit, "lv")
  se_ml  <- drop(attr(lavaan::lavPredict(fit, method = "ml",  se = "standard"), "se")[[1L]])
  se_ebm <- drop(attr(lavaan::lavPredict(fit, method = "EBM", se = "standard"), "se")[[1L]])
  expect_true(all(abs(se_ml - se_ebm) > 0.01))

  out_ml <- factor_scores(fit, se = TRUE)
  expect_equal(unlist(out_ml[1L, paste0(".se_", lv)], use.names = FALSE), unname(se_ml[lv]),
               tolerance = 1e-10)
  out_ebm <- factor_scores(fit, se = TRUE, method = "EBM")
  expect_equal(unlist(out_ebm[1L, paste0(".se_", lv)], use.names = FALSE), unname(se_ebm[lv]),
               tolerance = 1e-10)

  # augment() and prepare() report the same standard errors
  aug <- augment(fit)
  expect_equal(aug$.se_visual, out_ml$.se_visual, tolerance = 1e-12)
  grid <- prepare(fit, length.out = 5)
  expect_equal(unique(grid$.se_visual), unname(se_ml[["visual"]]), tolerance = 1e-10)
})

test_that("factor_scores() keeps lavaan's cases with missing data", {
  d <- lavaan::HolzingerSwineford1939
  d$x1[c(2, 5)] <- NA
  d$x5[7] <- NA
  d[9, paste0("x", 1:6)] <- NA

  # Listwise deletion: .rid points to the rows of the original data
  fit_lw <- lavaan::cfa(.m2, d, meanstructure = TRUE)
  out_lw <- factor_scores(fit_lw)
  expect_equal(nrow(out_lw), nrow(d) - 4L)
  expect_false(any(c(2L, 5L, 7L, 9L) %in% out_lw$.rid))
  expect_equal(out_lw$x2, d$x2[out_lw$.rid])

  # FIML: incomplete cases are scored and have their own standard errors
  fit_ml <- suppressWarnings(lavaan::cfa(.m2, d, missing = "ml", meanstructure = TRUE))
  ref    <- suppressWarnings(lavaan::lavPredict(fit_ml, method = "ml", se = "standard"))
  out_ml <- suppressWarnings(factor_scores(fit_ml, se = TRUE))
  expect_equal(nrow(out_ml), nrow(lavaan::lavInspect(fit_ml, "data")))
  expect_equal(out_ml$visual, as.numeric(unclass(ref)[, "visual"]), tolerance = 1e-10)
  expect_equal(out_ml$.se_visual, as.numeric(attr(ref, "se")[[1L]][, "visual"]), tolerance = 1e-10)
  expect_true(is.na(out_ml$x1[out_ml$.rid == 2L]))
  expect_gt(length(unique(out_ml$.se_visual[!is.na(out_ml$.se_visual)])), 1L)
})

test_that("correct_extremes re-scores cases whose ML scores are not finite", {
  skip_on_cran()
  # lavaan's ML scores are NA for response patterns with every indicator of a
  # factor in an extreme category. Their extreme metric is NA, so a threshold
  # alone would skip exactly the cases the correction is meant for.
  fit <- fs_fits()$ord
  lv  <- lavaan::lavNames(fit, "lv")
  ml  <- lav_stack(fs_lavaan("ord"))
  ebm <- fs_lavaan("ord", "EBM")
  bad <- which(rowSums(!is.finite(ml)) > 0)
  expect_gt(length(bad), 0L)

  out <- fs_full("ord")
  expect_true(all(is.finite(as.matrix(out[lv]))))
  expect_true(all(out$.fs_corrected[bad]))
  expect_true(all(is.infinite(out$.fs_metric[bad])))
  # re-scored cases carry lavaan's EBM scores and the EBM standard errors;
  # all other cases keep the ML scores
  fix <- which(out$.fs_corrected)
  expect_equal(unname(as.matrix(out[fix, lv])), unname(unclass(ebm)[fix, lv, drop = FALSE]),
               tolerance = 1e-8)
  expect_equal(unname(as.matrix(out[fix, paste0(".se_", lv)])),
               unname(attr(ebm, "se")[[1L]][fix, lv, drop = FALSE]), tolerance = 1e-8)
  expect_equal(unname(as.matrix(out[-fix, lv])), unname(ml[-fix, lv, drop = FALSE]),
               tolerance = 1e-10)

  # without the correction the ML scores are kept as they are
  raw <- factor_scores(fit, correct_extremes = FALSE, flag_column = TRUE, diagnostics = TRUE)
  expect_equal(unname(as.matrix(raw[lv])), unname(ml[, lv]), tolerance = 1e-10)
  expect_false(any(raw$.fs_corrected))
  expect_true(all(is.na(raw$.fs_metric)))

  # Two groups: lavaan returns the re-scored cases per group
  ml_mg  <- lav_stack(fs_lavaan("ord_mg"))
  ebm_mg <- lav_stack(fs_lavaan("ord_mg", "EBM"))
  out_mg <- fs_full("ord_mg")
  fix_mg <- which(out_mg$.fs_corrected)
  expect_true(all(which(rowSums(!is.finite(ml_mg)) > 0) %in% fix_mg))
  expect_true(all(c(1L, 2L) %in% out_mg$.gid[fix_mg]))
  expect_equal(unname(as.matrix(out_mg[fix_mg, lv])), unname(ebm_mg[fix_mg, lv, drop = FALSE]),
               tolerance = 1e-8)
  expect_equal(unname(as.matrix(out_mg[-fix_mg, lv])), unname(ml_mg[-fix_mg, lv, drop = FALSE]),
               tolerance = 1e-10)
})

test_that("the extreme-score rules flag the documented cases", {
  skip_on_cran()
  fit <- fs_fits()$ord
  lv  <- lavaan::lavNames(fit, "lv")
  ref <- fs_lavaan("ord")
  ml  <- unclass(ref)[, lv]
  se  <- attr(ref, "se")[[1L]][, lv]
  nonfinite <- rowSums(!is.finite(ml)) > 0
  row_max <- function(m) {
    x <- suppressWarnings(apply(m, 1L, max, na.rm = TRUE))
    x[!is.finite(x)] <- NA_real_
    x
  }

  # "mad": |score - median| / (1.4826 * MAD), the largest over the latent variables
  z_mad <- apply(ml, 2L, function(x) abs(x - stats::median(x, na.rm = TRUE)) / stats::mad(x, na.rm = TRUE))
  out_mad <- fs_mad("ord")
  expect_equal(out_mad$.fs_metric[!nonfinite], row_max(z_mad)[!nonfinite], tolerance = 1e-10)
  expect_identical(out_mad$.fs_corrected, nonfinite | (!is.na(row_max(z_mad)) & row_max(z_mad) > 4))

  # "se": SE / model-implied SD of the latent variable, the largest over the
  # latent variables; "auto" is "se"
  sd_lv  <- sqrt(diag(lavaan::lavInspect(fit, "cov.lv")))[lv]
  z_sd   <- suppressWarnings(apply(sweep(se, 2L, sd_lv, "/"), 1L, max, na.rm = TRUE))
  z_sd[!is.finite(z_sd)] <- NA_real_
  out_sd <- factor_scores(fit, extreme_rule = "se", se = TRUE, flag_column = TRUE,
                          diagnostics = TRUE)
  expect_equal(out_sd$.fs_metric[!nonfinite], z_sd[!nonfinite], tolerance = 1e-10)
  expect_identical(out_sd$.fs_corrected, nonfinite | (!is.na(z_sd) & z_sd > 4))
  out_auto <- fs_full("ord")
  expect_equal(out_auto, out_sd)
  expect_identical(attr(out_auto, "lavdiag_fs_meta")$rule, "se")
  expect_true(is.na(attr(out_auto, "lavdiag_fs_meta")$by))

  # "abs"
  out_abs <- factor_scores(fit, extreme_rule = "abs", extreme_k = 2, flag_column = TRUE,
                           diagnostics = TRUE)
  expect_identical(out_abs$.fs_corrected, nonfinite | (!is.na(row_max(abs(ml))) & row_max(abs(ml)) > 2))

  # "z_by_se" uses lavaan's standard errors of the ML scores, whether or not
  # they are returned
  z_se <- row_max(abs(ml) / pmax(se, 1e-8))
  out_z <- factor_scores(fit, extreme_rule = "z_by_se", extreme_k = 1.5, flag_column = TRUE,
                         diagnostics = TRUE)
  expect_gt(sum(out_z$.fs_corrected & !nonfinite), 0L)
  expect_identical(out_z$.fs_corrected, nonfinite | (!is.na(z_se) & z_se > 1.5))
  expect_false(any(grepl("^\\.se_", names(out_z))))
  out_z_se <- factor_scores(fit, extreme_rule = "z_by_se", extreme_k = 1.5, flag_column = TRUE,
                            diagnostics = TRUE, se = TRUE)
  expect_equal(plain_df(out_z_se)[names(out_z)], plain_df(out_z))
})

test_that("the default rule re-scores exactly the cases without an ML estimate", {
  skip_on_cran()
  # With every indicator of a factor in its lowest or highest category, the
  # likelihood of the factor score is monotone and the ML estimate does not
  # exist; lavaan stops at an arbitrary value with a huge standard error. The
  # former default "mad" judged the scores themselves and missed many of these
  # cases (110 of 170 found here), which kept the arbitrary values.
  all_extreme <- function(dat, sets) {
    Reduce(`|`, lapply(sets, function(it) {
      x <- dat[, it, drop = FALSE]
      rowSums(x == 1) == length(it) | rowSums(x == 3) == length(it)
    }))
  }
  sets <- list(c("x1", "x2", "x3"), c("x4", "x5", "x6"), c("x7", "x8", "x9"))

  fit <- .fit_hs_ord()
  ext <- all_extreme(lavaan::lavInspect(fit, "data"), sets)
  expect_equal(sum(ext), 170L)
  out <- factor_scores(fit, flag_column = TRUE, diagnostics = TRUE)
  expect_identical(out$.fs_corrected, ext)
  # a gap of an order of magnitude between the two kinds of cases
  expect_lt(max(out$.fs_metric[!ext]), 2)
  expect_gt(min(out$.fs_metric[ext]), 10)
  mad <- factor_scores(fit, extreme_rule = "mad", flag_column = TRUE)
  expect_equal(sum(mad$.fs_corrected), 110L)
  expect_false(any(mad$.fs_corrected & !ext))

  # Two groups: the SD of each group's latent variables
  fit_mg <- fs_fits()$ord_mg
  lv     <- lavaan::lavNames(fit_mg, "lv")
  ref    <- fs_lavaan("ord_mg")
  se_mg  <- do.call(rbind, lapply(attr(ref, "se"), function(m) unclass(m)[, lv]))
  sd_mg  <- do.call(rbind, lapply(seq_along(ref), function(g) {
    s <- sqrt(diag(lavaan::lavInspect(fit_mg, "cov.lv")[[g]]))[lv]
    matrix(s, nrow(ref[[g]]), length(lv), byrow = TRUE)
  }))
  z_mg <- suppressWarnings(apply(se_mg / sd_mg, 1L, max, na.rm = TRUE))
  out_mg <- fs_full("ord_mg")
  fin <- is.finite(z_mg) & rowSums(!is.finite(lav_stack(ref))) == 0
  expect_equal(out_mg$.fs_metric[fin], z_mg[fin], tolerance = 1e-10)
  dat_mg <- do.call(rbind, lavaan::lavInspect(fit_mg, "data"))
  expect_identical(out_mg$.fs_corrected, all_extreme(dat_mg, sets[1:2]))
})

test_that("the rule \"se\" falls back to \"mad\" with a warning", {
  skip_on_cran()
  fit <- fs_fits()$ord
  mad <- fs_mad("ord")

  # No positive latent variances
  local_mocked_bindings(.fs_lv_sd = function(...) NULL)
  expect_warning(out <- factor_scores(fit, flag_column = TRUE, diagnostics = TRUE),
                 "variances.*\"mad\" is used")
  expect_equal(out, mad)
})

test_that("the rule \"se\" falls back to \"mad\" when lavaan returns no standard errors", {
  skip_on_cran()
  fit  <- fs_fits()$ord
  mad  <- fs_mad("ord")
  real <- lavaan::lavPredict
  local_mocked_bindings(
    .fs_predict = function(object, ...) {
      out <- real(object, ...)
      attr(out, "se") <- NULL   # as lavaan < 0.7 for ordinal indicators
      out
    }
  )
  expect_warning(out <- factor_scores(fit, flag_column = TRUE, diagnostics = TRUE),
                 "standard errors of the ML scores.*\"mad\" is used")
  expect_equal(plain_df(out), plain_df(mad))
  expect_identical(attr(out, "lavdiag_fs_meta")$rule, "mad")
})

test_that("the scores do not depend on `se`", {
  skip_on_cran()
  # lavaan >= 0.7 returns standard errors of ordinal models. With the rule of
  # lavDiag 0.1.0 ("z_by_se" whenever standard errors were present), se = TRUE
  # would have re-scored other cases than se = FALSE.
  for (nm in c("ord", "mixed_mg")) {
    a <- factor_scores(fs_fits()[[nm]], flag_column = TRUE, diagnostics = TRUE)
    b <- fs_full(nm)
    expect_equal(plain_df(b)[names(a)], plain_df(a))
    expect_identical(attr(a, "lavdiag_fs_meta"), attr(b, "lavdiag_fs_meta"))
  }
})

test_that("extreme_by computes the metric within groups or over all cases", {
  skip_on_cran()
  fit <- fs_fits()$ord_mg
  ml  <- lav_stack(fs_lavaan("ord_mg"))
  gid <- rep(1:2, times = lavaan::lavInspect(fit, "nobs"))
  z   <- function(x) abs(x - stats::median(x, na.rm = TRUE)) / stats::mad(x, na.rm = TRUE)
  rmax <- function(m) suppressWarnings(apply(m, 1L, max, na.rm = TRUE))
  fin <- rowSums(!is.finite(ml)) == 0

  out_gl <- factor_scores(fit, extreme_rule = "mad", extreme_by = "global", diagnostics = TRUE)
  expect_equal(out_gl$.fs_metric[fin], rmax(apply(ml, 2L, z))[fin], tolerance = 1e-10)
  expect_identical(attr(out_gl, "lavdiag_fs_meta")$by, "global")

  # "auto" = within groups
  out_gr <- fs_mad("ord_mg")
  by_g <- ml
  for (g in 1:2) by_g[gid == g, ] <- apply(ml[gid == g, , drop = FALSE], 2L, z)
  expect_equal(out_gr$.fs_metric[fin], rmax(by_g)[fin], tolerance = 1e-10)
  expect_identical(attr(out_gr, "lavdiag_fs_meta")$by, "group")
})

test_that("the extreme-score correction calls lavaan with method EBM only", {
  skip_on_cran()
  fit <- .fit_hs_ord(.m2)
  expect_identical(eval(formals(factor_scores)$fallback_method), "EBM")
  expect_error(factor_scores(fit, fallback_method = "EMB"), "EBM")

  called <- character()
  real   <- lavaan::lavPredict
  local_mocked_bindings(
    .fs_predict = function(object, ..., method = "EBM") {
      called <<- c(called, method)
      real(object, ..., method = method)
    }
  )
  out <- factor_scores(fit, extreme_rule = "abs", extreme_k = 0.5, flag_column = TRUE)
  expect_gt(sum(out$.fs_corrected), 0L)
  expect_identical(called, c("ml", "EBM"))   # one scoring call, one re-scoring call
})

test_that("a failed re-scoring keeps the ML scores and warns with lavaan's message", {
  skip_on_cran()
  fit  <- .fit_hs_ord(.m2)
  real <- lavaan::lavPredict
  local_mocked_bindings(
    .fs_predict = function(object, ..., newdata = NULL) {
      if (!is.null(newdata)) stop("no scores today")
      real(object, ...)
    }
  )
  expect_warning(out <- factor_scores(fit, flag_column = TRUE, diagnostics = TRUE),
                 "no scores today")
  ml <- unclass(real(fit, method = "ml"))
  expect_equal(unname(as.matrix(out[c("visual", "textual")])), unname(ml), tolerance = 1e-10)
  expect_false(any(out$.fs_corrected))
  expect_identical(attr(out, "lavdiag_fs_meta")$n_corrected, 0L)
})

# Re-scoring and the coding of the ordinal items ------------------------------

# lavaan holds the ordinal items as codes 1..K, and the flagged cases are scored
# again through lavPredict(newdata = ). How lavaan reads ordinal items there
# depends on its version: 0.7-4 numbers the categories it finds in newdata,
# later versions look each value up among the category labels of the fitted data
# (yrosseel/lavaan issue 665). Codes passed to the latter stop with an error
# (labels 0, 1, 2), or are taken for other categories without any message (an
# ordered factor with the levels 3, 2, 1). The references below are lavaan's
# scores of the model's own data (no newdata), so they hold for every version.

.ord6 <- paste0("x", 1:6)

# Replace the codes 1, 2, 3 of `items` by labels[code]; `labels` is a vector or
# a factor (then the items become factors with its levels).
relabel <- function(d, labels, items = .ord6) {
  d[items] <- lapply(d[items], function(x) labels[x])
  d
}
fit_ord6 <- function(d, ...) {
  lavaan::cfa(.m2, d, ordered = .ord6, estimator = "WLSMV", ...)
}
rev3 <- factor(1:3, levels = 3:1, ordered = TRUE)   # reverse-keyed item

# Cases without an ML estimate: all observed indicators of a factor are ordinal
# and in the category at the same end of the factor (the last one, or the first
# one for a negative loading). One logical per case, groups stacked.
no_ml_estimate <- function(fit) {
  est <- lavaan::lavInspect(fit, "est")
  if ("lambda" %in% names(est)) est <- list(est)
  vt  <- lavaan::varTable(fit)
  unlist(Map(function(dat, e) {
    ends <- lapply(colnames(e$lambda), function(f) {
      lam <- e$lambda[e$lambda[, f] != 0, f]
      end <- vapply(names(lam), function(j) {
        k <- vt$nlev[vt$name == j]   # 0 for a continuous item
        x <- dat[, j]
        # +1 / -1: at the upper / lower end of the factor, 0: in between
        if (k == 0) 0 * x else sign(lam[[j]]) * ((x == k) - (x == 1))
      }, numeric(nrow(dat)))
      rowSums(end != 1, na.rm = TRUE) == 0 | rowSums(end != -1, na.rm = TRUE) == 0
    })
    Reduce(`|`, ends)
  }, .fs_as_list(lavaan::lavInspect(fit, "data")), est), use.names = FALSE)
}

# `out` is factor_scores(fit, se = TRUE, flag_column = TRUE): the cases without
# an ML estimate carry lavaan's EBM scores and standard errors, all others the
# ML scores.
expect_rescored <- function(out, fit, info = NULL) {
  lv  <- lavaan::lavNames(fit, "lv")
  ml  <- lav_stack(lavaan::lavPredict(fit, method = "ml"))
  ebm <- lavaan::lavPredict(fit, method = "EBM", se = "standard")
  fix <- which(out$.fs_corrected)
  expect_gt(attr(out, "lavdiag_fs_meta")$n_corrected, 0L)
  expect_identical(attr(out, "lavdiag_fs_meta")$n_corrected, length(fix), info = info)
  expect_identical(out$.fs_corrected, no_ml_estimate(fit), info = info)
  expect_equal(unname(as.matrix(out[fix, lv])), unname(lav_stack(ebm)[fix, lv, drop = FALSE]),
               tolerance = 1e-8, info = info)
  expect_equal(unname(as.matrix(out[fix, paste0(".se_", lv)])),
               unname(lav_se(ebm)[fix, lv, drop = FALSE]), tolerance = 1e-8, info = info)
  expect_equal(unname(as.matrix(out[-fix, lv])), unname(ml[-fix, lv, drop = FALSE]),
               tolerance = 1e-10, info = info)
}

# factor_scores() of `fit` together with the newdata of its re-scoring call
rescoring_newdata <- function(fit) {
  nd   <- NULL
  real <- lavaan::lavPredict
  local_mocked_bindings(
    .fs_predict = function(object, ..., newdata = NULL) {
      if (is.null(newdata)) return(real(object, ...))
      nd <<- newdata
      real(object, ..., newdata = newdata)
    }
  )
  out <- factor_scores(fit, se = TRUE, flag_column = TRUE)
  list(out = out, newdata = nd)
}

# The ordinal columns of `newdata` are factors with the category labels of the
# fitted data. The dummy rows hold every category; the rows after them are the
# re-scored cases with their observed categories.
expect_labelled_newdata <- function(res, fit) {
  vt  <- lavaan::varTable(fit)
  dat <- lavaan::lavInspect(fit, "data")
  fix <- which(res$out$.fs_corrected)
  expect_gt(length(fix), 0L)
  last <- nrow(res$newdata) - rev(seq_along(fix)) + 1L
  for (j in lavaan::lavNames(fit, "ov.ord")) {
    x <- res$newdata[[j]]
    expect_true(is.ordered(x), info = j)
    expect_identical(levels(x), strsplit(vt$lnam[vt$name == j], "|", fixed = TRUE)[[1L]], info = j)
    expect_setequal(as.integer(x)[-last], seq_len(vt$nlev[vt$name == j]))
    expect_equal(as.integer(x)[last], unname(dat[fix, j]), info = j)
  }
}

test_that("the re-scoring call gets the ordinal items with the labels of the fitted data", {
  model <- "visual =~ x1 + x2 + x3"
  fit0  <- .fit_hs_ord(model, first = 0L)
  res0  <- rescoring_newdata(fit0)
  expect_labelled_newdata(res0, fit0)
  expect_rescored(res0$out, fit0)

  d <- relabel(.hs_ord(), rev3, items = "x2")
  fit_rev <- lavaan::cfa(model, d, ordered = .ord3, estimator = "WLSMV")
  expect_identical(lavaan::varTable(fit_rev)$lnam, c("1|2|3", "3|2|1", "1|2|3"))
  expect_labelled_newdata(rescoring_newdata(fit_rev), fit_rev)
})

test_that("continuous items stay numeric in the re-scoring call of a mixed model", {
  skip_on_cran()
  fit <- .fit_hs_ord(.m2, ordinal = .ord3, first = 0L)
  res <- rescoring_newdata(fit)
  expect_labelled_newdata(res, fit)
  cont <- c("x4", "x5", "x6")
  fix  <- which(res$out$.fs_corrected)
  expect_true(all(vapply(res$newdata[cont], is.double, logical(1))))
  expect_equal(as.matrix(utils::tail(res$newdata[cont], length(fix))),
               unclass(lavaan::lavInspect(fit, "data"))[fix, cont], ignore_attr = TRUE)
  expect_rescored(res$out, fit)
})

test_that("re-scored cases get lavaan's EBM scores however the ordinal items are coded", {
  skip_on_cran()
  d <- .hs_ord()[c(TRUE, FALSE), ]   # every second case is enough here
  cols <- c("visual", "textual", ".se_visual", ".se_textual", ".fs_corrected")
  score <- function(fit) factor_scores(fit, se = TRUE, flag_column = TRUE)

  fit_123 <- fit_ord6(d)
  expect_no_warning(out_123 <- score(fit_123))
  expect_rescored(out_123, fit_123, info = "1, 2, 3")

  # Other labels of the same ordered categories: also the same scores
  words <- c("low", "mid", "high")
  same_order <- list(
    "0, 1, 2"        = 0:2,
    "-1, 0.5, 7"     = c(-1, 0.5, 7),
    "low, mid, high" = factor(words, levels = words, ordered = TRUE)
  )
  for (nm in names(same_order)) {
    fit <- fit_ord6(relabel(d, same_order[[nm]]))
    expect_no_warning(out <- score(fit))
    expect_rescored(out, fit, info = nm)
    expect_equal(plain_df(out)[cols], plain_df(out_123)[cols], tolerance = 1e-8, info = nm)
  }

  # Items with two and three categories, coded from 0 or from 1
  d_2_3 <- d |>
    relabel(0:2, items = c("x1", "x6")) |>
    relabel(c(0, 1, 1), items = "x2") |>
    relabel(c(1, 1, 2), items = "x5")
  other <- list(
    "2 and 3 categories"  = d_2_3,
    # Labels that are the codes in another order: a wrong match raises no error
    "some items reversed" = relabel(d, rev3, items = c("x2", "x4", "x5")),
    "all items reversed"  = relabel(d, rev3)
  )
  for (nm in names(other)) {
    fit <- fit_ord6(other[[nm]])
    expect_no_warning(out <- score(fit))
    expect_rescored(out, fit, info = nm)
  }
})

test_that("re-scoring works when the category labels cannot be read back", {
  # A label with "|" cannot be told from the separator in varTable(fit)$lnam
  skip_on_cran()
  d   <- .hs_ord()[c(TRUE, FALSE), ]
  lab <- c("a|b", "c", "d")
  fit <- fit_ord6(relabel(d, factor(lab, levels = lab, ordered = TRUE)))
  msg <- capture_warnings(out <- factor_scores(fit, se = TRUE, flag_column = TRUE))
  # one warning per item from model_info(), none about the re-scoring
  expect_length(msg, 6L)
  expect_match(msg, "category labels .* could not be read", all = TRUE)
  expect_rescored(out, fit)

  out_123 <- factor_scores(fit_ord6(d), se = TRUE, flag_column = TRUE)
  cols <- c("visual", "textual", ".se_visual", ".se_textual", ".fs_corrected")
  expect_equal(plain_df(out)[cols], plain_df(out_123)[cols], tolerance = 1e-8)
})

test_that("re-scoring of two groups does not depend on the coding of the items", {
  skip_on_cran()
  fits <- list(
    "0, 1, 2"  = .fit_hs_ord(.m2, group = "school", first = 0L),
    "reversed" = fit_ord6(relabel(.hs_ord(), rev3, items = c("x2", "x4", "x5")), group = "school")
  )
  for (nm in names(fits)) {
    expect_no_warning(out <- factor_scores(fits[[nm]], se = TRUE, flag_column = TRUE))
    expect_setequal(out$.gid[out$.fs_corrected], 1:2)
    expect_rescored(out, fits[[nm]], info = nm)
  }
})

test_that("cases with missing ordinal items coded 0, 1, 2 are re-scored", {
  skip_on_cran()
  d <- .hs_ord(first = 0L)
  withr::with_seed(2025, {
    for (v in .ord6) d[[v]][sample.int(nrow(d), 20L)] <- NA
  })
  fit <- fit_ord6(d, missing = "pairwise")
  expect_no_warning(out <- factor_scores(fit, se = TRUE, flag_column = TRUE))
  expect_gt(sum(out$.fs_corrected & !stats::complete.cases(plain_df(out)[.ord6])), 0L)
  expect_rescored(out, fit)
})

test_that("ordinal codes become ordered factors with the given labels", {
  df  <- tibble::tibble(a = c(1, 3, NA, 2), b = c(2, 1, 1, 2), y = c(0.5, 1, 2, 3))
  out <- .ordinal_codes_to_factors(df, list(a = c("3", "2", "1"), b = NULL, z = c("0", "1")))
  expect_s3_class(out, "tbl_df")
  expect_identical(out$a, factor(c("3", "1", NA, "2"), levels = c("3", "2", "1"), ordered = TRUE))
  expect_identical(as.integer(out$a), c(1L, 3L, NA, 2L))
  # no labels, or not an ordinal item: unchanged
  expect_identical(out[c("b", "y")], df[c("b", "y")])

  expect_error(.ordinal_codes_to_factors(df, list(a = c("0", "1"))),
               "'a' has values outside its category codes 1..2 \\(e.g. 3\\)")

  # The labels come from `info`, or from `fit` when `info` has no such field
  fit  <- .fit_hs_ord("visual =~ x1 + x2 + x3", first = 0L)
  info <- model_info(fit)
  expect_identical(.ordinal_levels(fit, info), stats::setNames(rep(list(c("0", "1", "2")), 3L), .ord3))
  info$ov_ordinal_levels <- NULL
  expect_identical(.ordinal_levels(fit, info), model_info(fit)$ov_ordinal_levels)
})

test_that("the re-scored values are those of lavaan 0.7-4", {
  skip_on_cran()
  # Computed with lavaan 0.7-4: the number of re-scored cases and the scores of
  # the first two and the last of them. The other tests compare two results of
  # the installed lavaan.
  out <- factor_scores(.fit_hs_ord(.m2, first = 0L), flag_column = TRUE)
  fix <- which(out$.fs_corrected)
  expect_length(fix, 142L)
  sel <- out[fix[c(1L, 2L, 142L)], ]
  expect_identical(sel$.rid, c(2L, 3L, 301L))
  expect_equal(sel$visual,  c(-0.276280, -0.787010, 0.016147), tolerance = 1e-4)
  expect_equal(sel$textual, c(-0.824711, -0.926866, 0.917888), tolerance = 1e-4)
})

test_that("metadata describe the computation and print() notes re-scored cases", {
  skip_on_cran()
  fit  <- fs_fits()$ord
  out  <- fs_full("ord")
  meta <- attr(out, "lavdiag_fs_meta")
  expect_identical(names(meta), c("method", "fallback_method", "rule", "by", "k", "n_rows",
                                  "n_corrected", "transform"))
  expect_identical(meta$n_corrected, sum(out$.fs_corrected))
  expect_gt(meta$n_corrected, 0L)
  expect_identical(meta[c("method", "fallback_method", "rule", "by")],
                   list(method = "ml", fallback_method = "EBM", rule = "se", by = NA_character_))
  expect_equal(meta$k, 4)
  expect_identical(meta$n_rows, nrow(out))

  # The note is above the tibble. Here 142 of 301 cases are re-scored, more
  # than .fs_extreme_share, so a second line says that the scores mix two
  # methods and points to plausible values.
  expect_identical(.fs_extreme_share, 0.05)
  expect_gt(meta$n_corrected / meta$n_rows, .fs_extreme_share)
  printed <- capture.output(print(out, n = 3))
  expect_match(printed[1L], sprintf("^# %d of %d cases .* re-scored with EBM \\(rule \"se\", k = 4\\)\\.$",
                                    meta$n_corrected, nrow(out)))
  expect_identical(printed[2L], paste0(
    "# The scores mix two methods (ML and EBM); for item curves use plausible_values() ",
    "or item_data(scores = \"pv\")."))
  expect_match(printed[3L], "A tibble")
  expect_identical(print(out, n = 1) |> capture.output() |> length(),
                   length(capture.output(print(tibble::as_tibble(.fs_plain(out)), n = 1))) + 2L)

  # One line at or below the share
  out_few <- out
  attr(out_few, "lavdiag_fs_meta")$n_corrected <- 15L
  printed_few <- capture.output(print(out_few, n = 3))
  expect_match(printed_few[1L], "re-scored with EBM")
  expect_match(printed_few[2L], "A tibble")
  expect_length(.fs_note(utils::modifyList(meta, list(n_corrected = 15L, n_rows = 300L))), 1L)
  expect_length(.fs_note(utils::modifyList(meta, list(n_corrected = 16L, n_rows = 300L))), 2L)

  # No correction, no note: continuous model, or correct_extremes = FALSE
  cont <- fs_default("cont")
  expect_identical(attr(cont, "lavdiag_fs_meta")$n_corrected, 0L)
  expect_true(is.na(attr(cont, "lavdiag_fs_meta")$rule))
  expect_false(any(grepl("re-scored", capture.output(print(cont, n = 3)))))
  expect_match(capture.output(print(cont, n = 3))[1L], "A tibble")
  raw <- factor_scores(fit, correct_extremes = FALSE)
  expect_false(any(grepl("re-scored", capture.output(print(raw, n = 3)))))
})

test_that("transform = TRUE gives scores with the model-implied moments", {
  skip_on_cran()
  fits <- fs_fits()[c("cont_mg", "ord_mg")]
  for (nm in names(fits)) {
    fit <- fits[[nm]]
    lv  <- lavaan::lavNames(fit, "lv")
    raw <- fs_default(nm)
    out <- factor_scores(fit, transform = TRUE)
    # rows keep their place (lavDiag 0.1.0 sorted the groups by label here)
    expect_identical(out$.rid, raw$.rid, info = nm)
    expect_identical(out$.group, raw$.group, info = nm)
    mu  <- lavaan::lavInspect(fit, "mean.lv")
    sig <- lavaan::lavInspect(fit, "cov.lv")
    for (g in unique(out$.group)) {
      m <- as.matrix(out[out$.group == g, lv])
      expect_equal(unname(colMeans(m)), unname(as.numeric(mu[[g]][lv])), tolerance = 1e-8,
                   info = paste(nm, g))
      expect_equal(unname(stats::cov(m)), unname(unclass(sig[[g]])[lv, lv]), tolerance = 1e-8,
                   info = paste(nm, g))
    }
    expect_true(attr(out, "lavdiag_fs_meta")$transform, info = nm)
  }
})

test_that("factor_scores() checks its arguments", {
  fit <- fs_fits()$cont
  expect_error(factor_scores(list()), "lavaan")
  expect_error(factor_scores(fit, se = "yes"), "`se` must be TRUE or FALSE")
  expect_error(factor_scores(fit, extreme_k = c(1, 2)), "extreme_k")
  expect_error(factor_scores(fit, workers = "2"), "workers")
  expect_error(factor_scores(fit, extreme_rule = "other"), "should be one of")
  # arguments of lavaan::lavPredict() that factor_scores() sets itself
  expect_error(factor_scores(fit, type = "ov"), "sets these arguments")
  expect_error(factor_scores(fit, newdata = data.frame()), "newdata")
  expect_error(factor_scores(fit, parallel = "snow"), "parallel")
  expect_error(factor_scores(fit, "regression", TRUE, FALSE, TRUE, "auto", "auto", 4, 1e-8,
                             "EBM", FALSE, FALSE, NULL, ".se_", NULL, "bfgs"),
               "must be named")
  # other arguments are passed on
  ord <- .fit_hs_ord("visual =~ x1 + x2 + x3")
  expect_equal(factor_scores(ord, optim_method = "nlminb", correct_extremes = FALSE)$visual,
               as.numeric(lavaan::lavPredict(ord, method = "ml", optim_method = "nlminb")),
               tolerance = 1e-10)
  # the SE prefix must not produce duplicated column names
  expect_error(factor_scores(fs_fits()$cont, se = TRUE, prefix_se_fs = ""), "not unique")
})

# Parallel scoring -----------------------------------------------------------

test_that("the number of workers respects the available cores (issue #16)", {
  local_cran_cores()   # 32 cores in the machine, 2 available to the R process
  # default: availableCores(omit = 1) = 1 worker, so no parallel scoring
  expect_identical(.fs_parallel(NULL, has_ord = TRUE, n_patterns = 5000L)$mode, "no")
  # explicit: capped at the available cores, with a warning
  expect_warning(par <- .fs_parallel(64, has_ord = TRUE, n_patterns = 5000L),
                 "CPU cores are available")
  expect_identical(par$n, 2L)
  expect_true(par$mode %in% c("snow", "multicore"))
  expect_identical(.fs_parallel(2, has_ord = TRUE, n_patterns = 5000L)$n, 2L)
  # never more workers than response patterns
  expect_identical(.fs_parallel(2, has_ord = TRUE, n_patterns = 1L)$mode, "no")
})

test_that("small data, one worker and continuous models start no workers", {
  local_mocked_bindings(
    .n_local_workers  = function(...) stop("local workers requested"),
    .fs_start_cluster = function(...) stop("cluster started")
  )
  # default workers: parallel only from .fs_min_patterns response patterns on
  expect_identical(.fs_min_patterns, 1000L)
  expect_identical(.fs_parallel(NULL, has_ord = TRUE, n_patterns = 999L)$mode, "no")
  expect_error(.fs_parallel(NULL, has_ord = TRUE, n_patterns = 1000L), "local workers requested")
  expect_identical(.fs_parallel(1, has_ord = TRUE, n_patterns = 1e6)$mode, "no")
  expect_identical(.fs_parallel(8, has_ord = FALSE, n_patterns = 1e6)$mode, "no")

  fit <- .fit_hs_ord("visual =~ x1 + x2 + x3")   # 301 cases
  expect_no_error(factor_scores(fit))
  expect_no_error(factor_scores(fit, workers = 1))
  expect_no_error(factor_scores(fs_fits()$cont, workers = 4))
})

test_that("lavaan gets the parallel arguments factor_scores() decided on", {
  fit    <- .fit_hs_ord("visual =~ x1 + x2 + x3")
  seen   <- list()
  real   <- lavaan::lavPredict
  # Record the arguments, then score sequentially (no workers in this test)
  local_mocked_bindings(
    .fs_predict = function(object, ...) {
      args <- list(...)
      seen[[length(seen) + 1L]] <<- args[intersect(c("parallel", "ncpus"), names(args))]
      args$parallel <- "no"
      args$ncpus    <- NULL
      do.call(real, c(list(object), args))
    }
  )

  # sequential: "no", so that lavaan's default "auto" cannot fork
  factor_scores(fit, workers = 1, correct_extremes = FALSE)
  expect_identical(seen[[1L]], list(parallel = "no"))

  # forked workers: the number of workers is always passed
  seen <- list()
  local_mocked_bindings(.fs_parallel = function(...) list(mode = "multicore", n = 2L))
  out <- factor_scores(fit, workers = 2, correct_extremes = FALSE)
  expect_identical(seen[[1L]], list(parallel = "multicore", ncpus = 2L))
  expect_equal(out$visual, as.numeric(real(fit, method = "ml")), tolerance = 1e-10)
})

test_that("parallel scoring equals sequential scoring and lavaan", {
  skip_on_cran()  # starts two background R processes
  local_cran_cores()

  # The cluster started for the call is stopped afterwards
  started    <- NULL
  real_start <- .fs_start_cluster
  local_mocked_bindings(.fs_start_cluster = function(n) {
    started <<- real_start(n)
    started
  })

  fits <- fs_fits()[c("ord", "mixed_mg")]
  for (nm in names(fits)) {
    fit <- fits[[nm]]
    par <- factor_scores(fit, workers = 2, se = TRUE, flag_column = TRUE)
    seq <- factor_scores(fit, workers = 1, se = TRUE, flag_column = TRUE)
    expect_equal(par, seq, tolerance = 1e-10, info = nm)
  }
  if (!parallelly::supportsMulticore()) {
    expect_s3_class(started, "cluster")
    expect_length(started, 2L)
    expect_error(parallel::clusterEvalQ(started, 1L))   # connections are closed
  }

  # Data sorted by x1, so that every block of 50 rows lacks a category of x1.
  # lavaan::lavPredict(newdata = ) refuses such blocks; factor_scores() scores
  # the data of the model in one call and needs no dummy rows for it.
  d <- .hs_ord()
  d <- d[order(d$school, d$x1), ]
  fit_s <- lavaan::cfa("visual =~ x1 + x2 + x3", data = d, ordered = .ord3, group = "school")
  expect_error(lavaan::lavPredict(fit_s, newdata = d[1:50, c("school", .ord3)]),
               "number of categories|single group")
  out_s <- factor_scores(fit_s, workers = 2, correct_extremes = FALSE)
  expect_equal(out_s$visual, as.numeric(unlist(lavaan::lavPredict(fit_s, method = "ml"))),
               tolerance = 1e-10)
  expect_equal(as.matrix(out_s[.ord3]), as.matrix(d[out_s$.rid, .ord3]), ignore_attr = TRUE)
})

test_that("the cluster of factor_scores() does not close later connections", {
  # A cluster made with autoStop = TRUE is stopped a second time by its
  # finalizer when it is garbage collected. factor_scores() has stopped it by
  # then, and the connections the finalizer closes are those opened since: the
  # workers that item_data() starts for its GAM fits failed with "invalid
  # connection".
  skip_on_cran()  # starts background R processes
  local_cran_cores()
  # the cluster path, also where workers would be forked
  local_mocked_bindings(.fs_parallel = function(...) list(mode = "snow", n = 2L))
  fit <- .fit_hs_ord("visual =~ x1 + x2 + x3")
  out <- factor_scores(fit, workers = 2, correct_extremes = FALSE)
  expect_equal(out$visual, as.numeric(lavaan::lavPredict(fit, method = "ml")), tolerance = 1e-10)

  later <- parallelly::makeClusterPSOCK(2L, autoStop = FALSE)
  withr::defer(parallel::stopCluster(later))
  invisible(gc())
  expect_identical(parallel::clusterEvalQ(later, 1L), list(1L, 1L))
})

# Reuse by augment() and prepare() --------------------------------------------

test_that("augment() and prepare() take the output of factor_scores()", {
  skip_on_cran()
  # a continuous model, and one with both kinds of items and two groups
  for (nm in c("cont", "mixed_mg")) {
    fit <- fs_fits()[[nm]]
    fs  <- if (nm == "cont") factor_scores(fit, se = TRUE) else fs_default(nm)
    aug  <- augment(fit)
    expect_equal(augment(fit, data = fs), aug, info = nm)
    # a plain tibble, as before
    expect_identical(class(aug), c("tbl_df", "tbl", "data.frame"), info = nm)
    expect_null(attr(aug, "lavdiag_fs_meta"), info = nm)
    expect_identical(names(aug)[1:3], c(".rid", ".gid", ".group"), info = nm)
    expect_identical(aug$.rid, fs$.rid, info = nm)

    grid <- prepare(fit, length.out = 5, plan = "sequential")
    expect_equal(prepare(fit, data = fs, length.out = 5, plan = "sequential"), grid, info = nm)
    expect_false(inherits(grid, "lavdiag_factor_scores"), info = nm)
  }
})

test_that("augment() still takes the factor-score tables of lavDiag 0.1.0", {
  skip_on_cran()
  fit <- .fit_hs_ord(.m2, ordinal = .ord3, group = "school")
  fs  <- factor_scores(fit)
  aug <- augment(fit, data = fs)
  plain <- .fs_plain(fs)
  cols  <- setdiff(names(plain), c(".rid", ".gid", ".group"))

  # a list of tables per group, named by the group labels, in any order
  per_group <- lapply(split(plain[cols], plain$.group), tibble::as_tibble)
  expect_identical(names(per_group), sort(unique(fs$.group)))
  expect_equal(augment(fit, data = per_group), aug)

  # one table with the group variable of the model
  one <- plain[cols]
  one$school <- plain$.group
  expect_equal(augment(fit, data = one), aug)

  expect_error(augment(fit, data = per_group[1]), "group table")
  expect_error(augment(fit, data = plain[cols]), "no group column")
  expect_error(augment(fit, data = fs[fs$.gid == 1L, ]), "no rows for group")
})
