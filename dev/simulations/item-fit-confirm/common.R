# Cells, data and analysis of one dataset for the confirming study of item fit (README.md, which has the design and the
# rules). Sourced by all scripts of the study; run from the repository root. Sourcing it needs base R only; lavaan is
# needed where datasets are analysed, and lavDiag only for the present test with three factors (part B).

source(file.path("dev", "simulations", "item-fit-confirm", "sizes.R"))    # and with it quick.R and the earlier study

FC_FILES <- c(FS_FILES, file.path(FQ_DIR, c("quick.R", "sizes.R", "sizes.csv", "common.R")))
FS_DRAWS <- 5L                                    # fs_stats(): `pv5` needs no more draws per case

# Settings and versions ---------------------------------------------------------------

# Directory of the results, as fs_out_dir(): SIM_OUT in the directory of the study or in SIM_ROOT
fc_out_dir <- function() file.path(Sys.getenv("SIM_ROOT", FQ_DIR), basename(fs_out_dir()))

# MD5 sum of files. Line endings and the directory do not matter
fc_md5 <- function(files) {
  tmp <- tempfile()
  on.exit(unlink(tmp))
  con <- file(tmp, "wb")
  for (f in files) writeLines(c(basename(f), readLines(f, warn = FALSE)), con, sep = "\n", useBytes = TRUE)
  close(con)
  unname(tools::md5sum(tmp))
}

# What the results depend on. `package`: lavDiag is used, whose code is that of the working tree
fc_versions <- function(package = FALSE) {
  list(lavaan = as.character(utils::packageVersion("lavaan")), code = fc_md5(FC_FILES),
       lavDiag = if (package) fc_md5(sort(list.files("R", "\\.R$", full.names = TRUE), method = "radix")) else NA)
}

# Loads lavaan and, if needed, lavDiag from the working tree
fc_load <- function(package = FALSE) {
  if (package) pkgload::load_all(".", quiet = TRUE)
  loadNamespace("lavaan")
  fc_versions(package)
}

# Start `workers` processes that hold lavaan, the code of the study and, if needed, lavDiag
fc_cluster <- function(workers, package = FALSE) {
  cores <- as.integer(parallelly::availableCores())
  if (workers > cores) {
    message("SIM_WORKERS = ", workers, ", but only ", cores, " cores are available: using ", cores, ".")
    workers <- cores
  }
  cl <- parallel::makePSOCKcluster(workers)
  loaded <- tryCatch(parallel::clusterCall(cl, function(wd, file, package) {
    setwd(wd)
    sys.source(file, envir = globalenv())
    get("fc_load", envir = globalenv())(package)
  }, getwd(), file.path(FQ_DIR, "common.R"), package), error = function(e) {
    parallel::stopCluster(cl)
    stop(e)
  })
  if (!all(vapply(loaded, identical, NA, fc_versions(package)))) {
    parallel::stopCluster(cl)
    stop("The workers loaded another lavaan or other code than the main process.", call. = FALSE)
  }
  cl
}

# Cells -------------------------------------------------------------------------------

FC_R       <- 99L                                 # datasets of the second fit and of `sim`
FC_REFIT_A <- 300L                                # datasets with the second fit in part A
FC_PHI     <- 0.5                                 # correlation of the factors
FC_ALPHA   <- 0.05 + 1e-9                         # p-values of the second fit are multiples of 1 / 100

FC_MODELS <- list(
  one04   = list(loading = c(0.7, 0.5, 0.8, 0.6), factor = rep(1L, 4L)),
  one06   = list(loading = c(0.7, 0.5, 0.8, 0.6, 0.65, 0.55), factor = rep(1L, 6L)),
  one12   = list(loading = rep(c(0.7, 0.5, 0.8, 0.6), 3L), factor = rep(1L, 12L)),
  three12 = list(loading = rep(c(0.7, 0.5, 0.8, 0.6), 3L), factor = rep(1:3, each = 4L))
)
# Types, and the type of ../item-fit-reference/ that has their thresholds before the shift
FC_TYPES <- c(cont = "cont", ord2v = "ord2", ord3v = "ord", ord5v = "ord5")
FC_SHIFT <- c(-0.5, 0, 0.5)                       # of the thresholds of items 1, 2, 3, 4, 5, ...
FC_BAD   <- c("0.5" = 2L, "0.8" = 3L)             # item with misfit, by its loading

# Thresholds of item j, NULL for a continuous one
fc_tau <- function(type, j) {
  if (type != "cont") fi_thresholds(FC_TYPES[[type]]) + FC_SHIFT[(j - 1L) %% 3L + 1L]
}

# One row per group of conditions, which is the unit of a job. `group`, the number within the part, enters the seeds:
# append, never insert or reorder.
fc_cells <- function() {
  some <- c("cont", "ord3v", "ord5v")
  one_part <- function(part, type, N) {
    g <- expand.grid(N = N, type = type, model = names(FC_MODELS), KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    data.frame(part = part, group = seq_len(nrow(g)), g[3:1])
  }
  g <- rbind(one_part("A", names(FC_TYPES), c(200L, 1000L)), one_part("B", some, 500L),
             one_part("C", names(FC_TYPES), c(200L, 500L, 1000L)), one_part("D", some, c(200L, 500L, 1000L)))
  data.frame(id = paste0(g$part, "_", g$model, "_", g$type, "_N", g$N), g,
             J = lengths(lapply(FC_MODELS, `[[`, "loading"))[g$model], row.names = NULL)
}

# All conditions of a part. `index` enters the seeds: append, never insert or reorder. Conditions whose size a type of
# items cannot reach keep their number; fc_conds() leaves them out.
fc_conditions <- function(part) {
  kinds <- function(size) {
    g <- expand.grid(loading = c(0.5, 0.8), size = size, kind = names(FQ_KINDS), KEEP.OUT.ATTRS = FALSE,
                     stringsAsFactors = FALSE)
    data.frame(cond = sprintf("%s_%02.0f_l%.0f", g$kind, 100 * g$size, 10 * g$loading), g[3:1], factor = "normal")
  }
  k <- switch(part,
    A = data.frame(cond = "correct", kind = NA_character_, size = NA_real_, loading = NA_real_, factor = "normal"),
    B = kinds(0.10),
    C = kinds(c(0.05, 0.10, 0.15)),
    D = data.frame(cond = c("skew1", "skew1_ceiling", "mix", "mix_ceiling", "twobad"),
                   kind = c(NA, "ceiling", NA, "ceiling", "quadratic"), size = c(NA, 0.10, NA, 0.10, 0.10),
                   loading = c(NA, 0.8, NA, 0.8, NA), factor = c("skew1", "skew1", "mixture", "mixture", "normal"))
  )
  data.frame(index = seq_len(nrow(k)), k)
}
# Datasets per condition. Part D has 500 because rule 4 depends on the largest of its 72 cells: with 200, the standard
# error of a rate of .08 is about .01 with 4 items, and one of the cells could easily be above .10 by chance.
FC_DATASETS <- c(A = 1000L, B = 60L, C = 100L, D = 500L)

# Conditions of a cell with their numbers of datasets, at most `limit` (SIM_DATASETS)
fc_conds <- function(cell, limit = 1000L) {
  k <- fc_conditions(cell$part)
  k <- k[vapply(seq_len(nrow(k)), function(i) !anyNA(fc_misfits(cell$type, k[i, ])$amplitude), NA), ]
  rownames(k) <- NULL
  k$n <- min(FC_DATASETS[[cell$part]], limit)
  k
}

# Items with misfit of a condition (one row of fc_conditions()) and the amplitudes of their curves. `twobad` has no
# loading, because the items with both loadings misfit.
FC_SIZES <- utils::read.csv(file.path(FQ_DIR, "sizes.csv"))
FC_SIZES <- FC_SIZES[FC_SIZES$part == "planned", ]
fc_misfits <- function(type, k) {
  if (is.na(k$kind)) return(data.frame(item = integer(), loading = numeric(), amplitude = numeric()))
  item    <- if (is.na(k$loading)) FC_BAD else FC_BAD[as.character(k$loading)]
  loading <- as.numeric(names(item))
  shift   <- if (type == "cont") rep(0, length(item)) else FC_SHIFT[item]
  a <- vapply(seq_along(item), function(i) {
    s <- FC_SIZES
    a <- s$amplitude[s$kind == k$kind & s$type == FC_TYPES[[type]] & abs(s$shift - shift[i]) < 1e-9 &
                       abs(s$loading - loading[i]) < 1e-9 & abs(s$size - k$size) < 1e-9]
    if (length(a) != 1L) stop("sizes.csv has no single row for ", type, ", ", k$cond, ".", call. = FALSE)
    a
  }, 0)
  data.frame(item = unname(item), loading = loading, amplitude = a)
}

# Different for every part, group, condition and dataset (up to 1000), 1,401,010,001 to 1,736,050,500. Other studies
# of item fit use no seeds in this range, nor in that of FC_SEED_ITEM_FIT.
fc_seed <- function(cell, index, dataset) {
  1400000000L + 100000000L * (match(cell$part, names(FC_DATASETS)) - 1L) + 1000000L * cell$group + 10000L * index +
    as.integer(dataset)
}

# Added to the seed of a dataset for item_fit(). With the same seed its plausible values would come from the random
# numbers from which the factors were drawn, and it would reject almost every item.
FC_SEED_ITEM_FIT <- 400000000L

# Whether a dataset gets the second fit
fc_refitted <- function(cell, dataset) cell$part == "B" | cell$part == "A" & dataset <= FC_REFIT_A

# The present test with three factors is item_fit() of lavDiag, in part B only
fc_needs_package <- function(cell) cell$part == "B" && cell$model == "three12"

# Data --------------------------------------------------------------------------------

# Skewed factors x = F^-1(pnorm(z)), z ~ N(0, 1), with mean 0 and variance 1: chi-square with 8 df (the distribution of
# fs_std_chisq(n, 8), skewness 1) and the mixture of fq_mixture() (1.57). The upper half uses upper tails, which keeps
# the precision.
fc_skew1 <- function(z) {
  up <- z > 0
  x  <- z
  x[up]  <- stats::qchisq(stats::pnorm(z[up], lower.tail = FALSE), 8, lower.tail = FALSE)
  x[!up] <- stats::qchisq(stats::pnorm(z[!up]), 8)
  (x - 8) / 4
}
# No closed form: x as a function of z by interpolation between values of x whose z is known
fc_mixture <- local({
  m <- sum(FQ_MIX$share * FQ_MIX$mean)
  s <- sqrt(sum(FQ_MIX$share * (FQ_MIX$sd^2 + FQ_MIX$mean^2)) - m^2)
  x <- seq(-6, 11, by = 0.01)                     # z from -9.4 to 8.2
  p <- function(lower) drop(vapply(1:2, function(k) {
    stats::pnorm(x, FQ_MIX$mean[k], FQ_MIX$sd[k], lower.tail = lower)
  }, x) %*% FQ_MIX$share)
  z <- ifelse(p(TRUE) < 0.5, stats::qnorm(p(TRUE)), stats::qnorm(p(FALSE), lower.tail = FALSE))
  stats::splinefun(z, (x - m) / s, method = "monoH.FC")
})
FC_FACTORS <- list(normal = identity, skew1 = fc_skew1, mixture = fc_mixture)

# Correlation of two normal variables z with which the transformed ones correlate .5. With the coefficients c_k of the
# normalized Hermite polynomials of z in x(z), x(z_1) and x(z_2) have the covariance sum_k c_k^2 rho^k.
fc_rho <- function(f) {
  z <- (-800:800) / 100
  w <- stats::dnorm(z) / sum(stats::dnorm(z))
  h <- cbind(1, z)
  for (k in 2:25) h <- cbind(h, (z * h[, k] - sqrt(k - 1) * h[, k - 1L]) / sqrt(k))
  c2 <- drop(crossprod(h, w * f(z)))[-1L]^2
  stats::uniroot(function(r) sum(c2 * r^seq_along(c2)) - FC_PHI, c(0, 1), tol = 1e-12)$root
}
FC_RHO <- vapply(FC_FACTORS, fc_rho, 0)

#' One dataset
#'
#' @param cell One row of fc_cells(). @param k One row of fc_conditions().
#' @return Matrix of the items y1, ..., yJ, ordinal ones as 1, ..., K.
fc_generate <- function(cell, k) {
  N   <- cell$N
  m   <- FC_MODELS[[cell$model]]
  J   <- length(m$loading)
  F   <- max(m$factor)
  rho <- FC_RHO[[k$factor]]
  z   <- matrix(stats::rnorm(N * F), N) %*% chol(matrix(rho, F, F) + diag(1 - rho, F))
  x   <- matrix(FC_FACTORS[[k$factor]](as.vector(z)), N)
  sys <- x[, m$factor, drop = FALSE] * rep(m$loading, each = N)
  bad <- fc_misfits(cell$type, k)
  for (i in seq_len(nrow(bad))) {
    j <- bad$item[i]
    sys[, j] <- fq_curve(k$kind, bad$amplitude[i], bad$loading[i])(x[, m$factor[j]])
  }
  y <- sys + matrix(stats::rnorm(N * J), N) * rep(sqrt(1 - m$loading^2), each = N)
  if (cell$type != "cont") for (j in seq_len(J)) y[, j] <- findInterval(y[, j], fc_tau(cell$type, j)) + 1
  dimnames(y) <- list(NULL, paste0("y", seq_len(J)))
  y
}

# Fit ---------------------------------------------------------------------------------

fc_syntax <- function(model) {
  f <- FC_MODELS[[model]]$factor
  paste0("f", unique(f), " =~ ", tapply(paste0("y", seq_along(f)), f, paste, collapse = " + "), collapse = "\n")
}

# The model of the cell fitted by lavaan. lean = TRUE leaves out what the estimates do not need
fc_cfa <- function(y, cell, lean = TRUE) {
  args <- list(fc_syntax(cell$model), data = as.data.frame(y), std.lv = TRUE)
  args <- c(args, if (cell$type == "cont") list(meanstructure = TRUE) else list(ordered = colnames(y)),
            if (lean) list(se = "none", test = "none", baseline = FALSE, h1 = FALSE))
  do.call(lavaan::cfa, args)
}

# list(status, raw): parameters as fi_params() returns them, or the reason why the dataset is not used. The rules are
# those of fi_try_fit(), which does not know the models of this study.
fc_fit <- function(y, cell) {
  if (cell$type != "cont") {
    K <- length(fc_tau(cell$type, 1L)) + 1L
    if (any(apply(y, 2L, function(v) length(unique(v))) < K)) return(list(status = "missing category"))
  }
  fit <- tryCatch(suppressWarnings(fc_cfa(y, cell)), error = function(e) conditionMessage(e))
  if (is.character(fit)) return(list(status = paste("fit error:", fit)))
  if (!lavaan::lavInspect(fit, "converged")) return(list(status = "not converged"))
  if (!suppressWarnings(lavaan::lavInspect(fit, "post.check"))) return(list(status = "improper solution"))
  list(status = "ok", raw = fi_params(fit))
}

# Statistics and tests ----------------------------------------------------------------

FC_DIRECT <- c("pv5", "chi_post", "cvm_post", "rmsd_post")
FC_REFIT  <- c(FC_DIRECT, "max20")                # statistics with the reference of the second fit

# fs_stats() of every factor with its own items and the parameters of the full model, as in fq_test().
# List: x, items x (FC_DIRECT, FS_RB); l, factors x 2, scores for the shape of the factors
fc_stats <- function(raw, y, type) {
  own <- raw$lambda != 0
  x <- matrix(NA_real_, nrow(own), length(FC_DIRECT) + length(FS_RB), dimnames = list(NULL, c(FC_DIRECT, FS_RB)))
  l <- matrix(NA_real_, ncol(own), 2L)
  for (f in seq_len(ncol(own))) {
    at  <- which(own[, f])
    par <- fs_par(list(lambda = raw$lambda[at, f, drop = FALSE], nu = raw$nu[at], theta = raw$theta[at, at],
                       tau = raw$tau[at]))
    s <- fs_stats(par, y[, at, drop = FALSE], FC_TYPES[[type]])
    x[at, ] <- s$x[, colnames(x)]
    l[f, ]  <- s$l
  }
  list(x = x, l = l)
}

#' p-values of the second fit
#'
#' FC_R datasets from the fitted model, each fitted again; those that cannot be used are drawn again. The p-value is
#' the share of the FC_R + 1 values, the observed one included, that are at least as large as the observed one. `max20`
#' is standardized with the mean and the SD of every bin over all FC_R + 1 datasets (fs_max()).
#'
#' @return List: `p`, items x FC_REFIT; `rmsd`, mean of rmsd_post over the FC_R datasets; `redrawn`.
fc_second_fit <- function(raw, obs, cell) {
  sets    <- vector("list", FC_R)
  redrawn <- 0L
  for (r in seq_len(FC_R)) {
    for (attempt in 1:1000) {
      y <- fi_simulate(raw, cell$N)
      f <- fc_fit(y, cell)
      if (f$status == "ok") break
      redrawn <- redrawn + 1L
    }
    if (f$status != "ok") stop("No usable dataset of the reference in 1000 attempts.", call. = FALSE)
    sets[[r]] <- fc_stats(f$raw, y, cell$type)
  }
  all    <- c(list(obs), sets)
  factor <- FC_MODELS[[cell$model]]$factor
  p <- t(vapply(seq_len(cell$J), function(j) {
    x <- t(vapply(all, function(s) s$x[j, ], obs$x[1L, ]))
    l <- t(vapply(all, function(s) s$l[factor[j], ], numeric(2L)))
    t <- cbind(x[, FC_DIRECT], max20 = fs_max(x[, FS_RB], l)[, "max20"])
    # A value that is not finite counts as at least as large, as in fs_reference()
    t[!is.finite(t)] <- NA
    first <- rep(t[1L, ], each = nrow(t))
    colMeans(is.na(t) | is.na(first) | t >= first)
  }, numeric(length(FC_REFIT))))
  colnames(p) <- FC_REFIT
  list(p = p, rmsd = rowMeans(vapply(sets, function(s) s$x[, "rmsd_post"], numeric(cell$J))), redrawn = redrawn)
}

# p-values of item_fit() of the working tree, applied to an ordinary fit as a user would do it
fc_item_fit <- function(y, cell, seed) {
  if (!"lavDiag" %in% loadedNamespaces() || !pkgload::is_dev_package("lavDiag")) {
    stop("lavDiag of the working tree is not loaded.", call. = FALSE)
  }
  fit <- suppressWarnings(fc_cfa(y, cell, lean = FALSE))
  res <- lavDiag::item_fit(fit, n_sim = FC_R, seed = seed, plan = "sequential", verbose = FALSE)
  res$p_value[match(colnames(y), res$item)]
}

# One dataset -------------------------------------------------------------------------

# p-values of fq_test() as a matrix, items x tests, with names such as chi_post.norm.0
fc_wide <- function(items, ref) {
  test <- paste(items$stat, ref, items$adjust, sep = ".")
  test <- factor(test, unique(test))
  p <- matrix(NA_real_, max(items$item), nlevels(test), dimnames = list(NULL, levels(test)))
  p[cbind(items$item, as.integer(test))] <- items[[ref]]
  p
}

#' One dataset: draw, fit, statistics and p-values
#'
#' The second fit comes last, so that the other p-values do not depend on whether it is made.
#'
#' @param cell One row of fc_cells(). @param cond Name of the condition. @param dataset Number of the dataset.
#' @return List: `cond`, `dataset`, `status` ("ok", a status of fc_fit() or "error: <message>") and `sec`. If "ok":
#'   `p`, p-values, items x tests, columns <stat>.<ref>.<adjusted>; `skew`, p-value of the test of the skewness of every
#'   factor; `rmsd`, observed rmsd_post; with the second fit also `rmsd_ref`, its mean under the model, and `redrawn`.
#'   Numbers are rounded to five digits.
fc_dataset <- function(cell, cond, dataset, refit = fc_refitted(cell, dataset)) {
  t0   <- proc.time()[["elapsed"]]
  k    <- fc_conditions(cell$part)
  k    <- k[k$cond == cond, ]
  seed <- fc_seed(cell, k$index, dataset)
  # The kinds of generators are named, so that no setting of the session matters
  set.seed(seed, "Mersenne-Twister", "Inversion", "Rejection")
  res <- tryCatch({
    y <- fc_generate(cell, k)
    f <- fc_fit(y, cell)
    if (f$status != "ok") f["status"] else {
      obs  <- fc_stats(f$raw, y, cell$type)
      norm <- fq_test(f$raw, y, ref = "norm", adjust = 0:1, draws = 10000L, n0 = 20000L)
      p    <- fc_wide(norm$items, "norm")
      if (cell$part == "A") {
        p <- cbind(p, fc_wide(fq_test(f$raw, y, ref = "sim", adjust = 0, R = FC_R, n0 = 1L)$items, "sim"))
      }
      out <- list(status = "ok", skew = norm$factor$p[norm$factor$df == 1L], rmsd = obs$x[, "rmsd_post"])
      if (refit) {
        second <- fc_second_fit(f$raw, obs, cell)
        # With several factors the present test is that of item_fit(), not Q1 per factor
        if (cell$model == "three12") second$p <- second$p[, FC_REFIT != "pv5"]
        if (fc_needs_package(cell)) second$p <- cbind(second$p, pv5 = fc_item_fit(y, cell, seed + FC_SEED_ITEM_FIT))
        colnames(second$p) <- paste0(colnames(second$p), ".refit.0")
        p   <- cbind(p, second$p)
        out <- c(out, list(rmsd_ref = second$rmsd, redrawn = second$redrawn))
      }
      c(out["status"], lapply(c(list(p = p), out[-1L]), signif, 5L))
    }
  }, error = function(e) list(status = paste("error:", conditionMessage(e))))
  c(list(cond = cond, dataset = as.integer(dataset)), res, list(sec = proc.time()[["elapsed"]] - t0))
}
