# Design, data generators and pipeline of the item-fit reference study (README.md).
# Sourced by all other scripts except binned_stat.R; run from the repository root.

FI_DIR <- file.path("dev", "simulations", "item-fit-reference")
source(file.path(FI_DIR, "binned_stat.R"))

# The lavaan in use: list(version, source). With the environment variable SIM_LAVAAN_LIB, the
# path of a library that holds another lavaan, this library is put first on the library path;
# call this before lavaan is loaded.
fi_lavaan <- function() {
  lib  <- Sys.getenv("SIM_LAVAAN_LIB")
  norm <- function(x) tolower(normalizePath(x, winslash = "/", mustWork = FALSE))
  if (nzchar(lib)) {
    if (!file.exists(file.path(lib, "lavaan", "DESCRIPTION"))) {
      stop("SIM_LAVAAN_LIB is not a library that holds lavaan.", call. = FALSE)
    }
    if (norm(.libPaths()[1L]) != norm(lib)) .libPaths(c(lib, .libPaths()))
  }
  path <- if (isNamespaceLoaded("lavaan")) getNamespaceInfo("lavaan", "path") else find.package("lavaan")
  if (nzchar(lib) && norm(dirname(path)) != norm(lib)) {
    stop("lavaan was loaded from another library than SIM_LAVAAN_LIB.", call. = FALSE)
  }
  list(version = as.character(utils::packageVersion("lavaan", lib.loc = dirname(path))),
       source = if (nzchar(lib)) "SIM_LAVAAN_LIB" else "default library")
}

# All processes, workers too, use the code of the working tree, not the installed
# lavDiag: other sessions may reinstall the package while the study runs. Returns fi_lavaan().
fi_load <- function() {
  if (!requireNamespace("pkgload", quietly = TRUE)) stop("pkgload is needed.", call. = FALSE)
  fi_lavaan()
  pkgload::load_all(".", quiet = TRUE)
  loadNamespace("lavaan")
  invisible(fi_lavaan())
}

# Start `workers` processes that hold the package and the study code
fi_cluster <- function(workers) {
  if (is.na(workers) || workers < 1L || workers > parallelly::availableCores()) {
    stop("The number of workers must be between 1 and ", parallelly::availableCores(), ".",
         call. = FALSE)
  }
  lib <- Sys.getenv("SIM_LAVAAN_LIB")
  if (nzchar(lib)) lib <- normalizePath(lib, winslash = "/", mustWork = TRUE)
  cl  <- parallel::makePSOCKcluster(workers)
  loaded <- parallel::clusterCall(cl, function(wd, file, lib) {
    setwd(wd)
    Sys.setenv(SIM_LAVAAN_LIB = lib)
    sys.source(file, envir = globalenv())
    get("fi_load", envir = globalenv())()
  }, getwd(), file.path(FI_DIR, "common.R"), lib)
  if (!all(vapply(loaded, identical, NA, fi_lavaan()))) {
    parallel::stopCluster(cl)
    stop("The workers loaded another lavaan than the main process.", call. = FALSE)
  }
  cl
}

# Design ----------------------------------------------------------------------------

FI_ALPHA   <- 0.05
FI_N_DRAWS <- 5L         # plausible values per case
FI_BATCH   <- 10000L     # rows of replicate data handled by one call of the package
FI_SEED    <- 20261224L
FI_KINDS   <- c("ml", "pv", "pv1", "true")  # pv1: first draw only; true: observed only
FI_REFS    <- c("fixed", "refit")           # parameters of the replicates (README.md)

# Item types: `cont`, and the ordinal ones with the cumulative probabilities of their
# categories (without the last, 1) for a standard normal y*
FI_CUMPROB <- list(
  ord   = c(1, 2) / 3,                       # three equally likely categories
  ord2  = 0.5,                               # 50/50 %
  ord2s = 0.8,                               # 80/20 %
  ord5  = c(0.10, 0.30, 0.70, 0.90),         # 10/20/40/20/10 %
  ord5s = c(0.40, 0.70, 0.85, 0.95)          # 40/30/15/10/5 %
)
fi_is_ord     <- function(type) type %in% names(FI_CUMPROB)
fi_thresholds <- function(type) stats::qnorm(FI_CUMPROB[[type]])
fi_n_cat      <- function(type) length(FI_CUMPROB[[type]]) + 1L

# Latent variable of the second group in the models with two groups; N(0, 1) in the first
FI_GROUP2 <- c(mean = 0.5, sd = 1.2)

# Sizes of the misfits, chosen in pilot.R (README.md, "Pilot"):
#   quadratic  share of the item's systematic variance that is quadratic
#   ceiling    point of the latent variable above which the item stays flat
#   crossload  loading on the second factor
# One size per kind and item type: a misfit that continuous items show with power 0.8 is
# almost invisible in items with three categories. All ordinal types have the sizes of `ord`.
FI_SIZES <- rbind(
  cont = c(correct = NA, quadratic = 0.02, ceiling = 1.25, crossload = 0.15),
  ord  = c(correct = NA, quadratic = 0.15, ceiling = 0.50, crossload = 0.15)
)

# Names of the models: <one|three><items>, followed by g<groups> if there is more than one group.
# `J` in fi_cells() is the number of items; the unit of analysis is an item in a group
fi_items  <- function(model) as.integer(sub("^[a-z]+([0-9]+).*$", "\\1", model))
fi_groups <- function(model) {
  g <- sub("^[a-z]+[0-9]+g?", "", model)
  ifelse(nzchar(g), as.integer(g), 1L)
}
fi_units  <- function(cells) cells$J * fi_groups(cells$model)
# Item and group of every unit, in the order of all results: the items of group 1, then group 2
fi_unit_table <- function(model) {
  expand.grid(item = seq_len(fi_items(model)), group = seq_len(fi_groups(model)),
              KEEP.OUT.ATTRS = FALSE)
}

# One row per cell. `idx` enters the seeds: append rows, never insert or reorder them.
fi_cells <- function() {
  g <- expand.grid(cond = c("correct", "quadratic", "ceiling", "crossload"),
                   N = c(300L, 1000L), type = c("cont", "ord"),
                   model = c("one04", "one06", "one12", "three09"),
                   KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  g <- g[g$cond != "crossload" | g$model == "three09", ]
  # Limits of validity (README.md): other response formats, two groups
  formats <- expand.grid(cond = c("correct", "quadratic", "ceiling"), N = c(300L, 1000L),
                         type = c("ord2", "ord2s", "ord5", "ord5s"), model = c("one04", "one06", "one12"),
                         KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  formats <- formats[formats$cond == "correct" | formats$model != "one04", ]
  groups  <- expand.grid(cond = c("correct", "quadratic", "ceiling"), N = c(600L, 1000L),
                         type = c("cont", "ord"), model = "one06g2",
                         KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  g <- rbind(g, formats, groups)
  g$J    <- fi_items(g$model)
  g$size <- unname(FI_SIZES[cbind(ifelse(fi_is_ord(g$type), "ord", "cont"), g$cond)])
  g$design <- paste(g$model, g$type, paste0("N", g$N), sep = "_")
  g$id   <- paste(g$design, g$cond, sep = "_")
  g$idx  <- seq_len(nrow(g))
  rownames(g) <- NULL
  g[c("idx", "id", "design", "model", "J", "type", "N", "cond", "size")]
}

# Factor of each item and standardized loadings (0.5 to 0.8, evenly spaced over the
# items of a factor)
fi_structure <- function(model) {
  if (model == "three09") {
    list(factor = rep(1:3, each = 3L), lambda = rep(seq(0.5, 0.8, length.out = 3L), 3L),
         phi = 0.3 + 0.7 * diag(3), target = 3L)
  } else {
    J <- fi_items(model)
    list(factor = rep(1L, J), lambda = seq(0.5, 0.8, length.out = J), phi = diag(1), target = J)
  }
}

fi_syntax <- function(model) {
  s <- fi_structure(model)
  items <- split(paste0("y", seq_along(s$factor)), s$factor)
  paste(sprintf("f%s =~ %s", names(items), vapply(items, paste, "", collapse = " + ")),
        collapse = "\n")
}

fi_seed <- function(cell, rep) FI_SEED + 10000L * cell$idx + rep

# Group of every case. The groups are of equal size, and every dataset, observed or replicate,
# holds the cases of group 1 first
fi_gid <- function(cell) {
  G <- fi_groups(cell$model)
  rep(seq_len(G), each = cell$N / G)
}

# Data ------------------------------------------------------------------------------

# One dataset: list(data, eta). Every item has the model y* = lambda eta + e with
# Var(y*) = 1. The target item (last of the first factor) may deviate from it:
#   quadratic: y* = a eta + b (eta^2 - 1) / sqrt(2) + e, a^2 + b^2 = lambda^2,
#              b^2 = size * lambda^2 (the form used in ../pv_misfit.R, there size = 0.5)
#   ceiling:   y* = lambda min(eta, size) + e, Var(e) = 1 - lambda^2
#   crossload: y* = lambda eta_1 + size eta_2 + e, with Var(y*) = 1
# With two groups, loadings, residual variances and thresholds are the same in both, the latent
# variable has the mean and SD of FI_GROUP2 in group 2, and only group 1 has the misfit.
fi_generate <- function(cell) {
  s   <- fi_structure(cell$model)
  N   <- cell$N
  J   <- cell$J
  gid <- fi_gid(cell)
  i   <- which(gid == 1L)                     # cases with the misfit; all if there is one group
  eta <- matrix(stats::rnorm(N * ncol(s$phi)), N) %*% chol(s$phi)
  eta[gid == 2L, ] <- FI_GROUP2[["mean"]] + FI_GROUP2[["sd"]] * eta[gid == 2L, ]
  sys <- eta[, s$factor, drop = FALSE] * rep(s$lambda, each = N)
  sde <- sqrt(1 - s$lambda^2)
  j   <- s$target
  l   <- s$lambda[j]
  x   <- eta[i, 1L]
  if (cell$cond == "quadratic") {
    sys[i, j] <- l * (sqrt(1 - cell$size) * x + sqrt(cell$size) * (x^2 - 1) / sqrt(2))
  } else if (cell$cond == "ceiling") {
    sys[i, j] <- l * pmin(x, cell$size)
  } else if (cell$cond == "crossload") {
    sys[i, j] <- l * x + cell$size * eta[i, 2L]
    sde[j]    <- sqrt(1 - l^2 - cell$size^2 - 2 * l * cell$size * s$phi[1L, 2L])
  }
  y <- sys + matrix(stats::rnorm(N * J), N) * rep(sde, each = N)
  # Categories 1, 2, ..., not 0, 1, ...: newer versions of lavaan match the values of ordinal
  # items in lavPredict(newdata = ) by label, and lavDiag passes the codes 1..K when it scores
  # extreme cases again (README.md, "Another lavaan")
  if (fi_is_ord(cell$type)) y <- matrix(findInterval(y, fi_thresholds(cell$type)) + 1, N)
  colnames(y) <- paste0("y", seq_len(J))
  colnames(eta) <- paste0("f", seq_len(ncol(eta)))
  list(data = as.data.frame(y), eta = eta)
}

# The model fitted to every dataset: linear, without the cross-loading. `lean = TRUE` leaves
# out standard errors, tests and the baseline model; the estimates are the same (check.R).
# Two groups: loadings and intercepts, for ordinal items also thresholds, are equal, so that the
# mean and variance of the latent variable are free in group 2 (std.lv fixes them in group 1),
# as are the scale factors of ordinal items. Without "intercepts" lavaan would free the intercepts
# of the ordinal items in group 2 and fix the latent mean at 0 there.
fi_fit <- function(data, cell, lean = FALSE) {
  ord  <- fi_is_ord(cell$type)
  args <- list(fi_syntax(cell$model), data = data, std.lv = TRUE)
  args <- c(args, if (ord) list(ordered = names(data)) else list(meanstructure = TRUE))
  if (fi_groups(cell$model) > 1L) {
    args$data <- cbind(data, group = fi_gid(cell))
    equal <- c("loadings", "intercepts", if (ord) "thresholds")
    args  <- c(args, list(group = "group", group.equal = equal))
  }
  if (lean) args <- c(args, list(se = "none", test = "none", baseline = FALSE, h1 = FALSE))
  do.call(lavaan::cfa, args)
}

# Rules for a dataset, observed or replicate: the fit, or the reason why it is not used.
# `warned` holds the warnings of lavaan. Every group needs all categories: lavaan stops otherwise.
FI_REASONS <- c("missing category", "fit error", "not converged", "improper solution")
fi_try_fit <- function(data, cell, lean = FALSE) {
  out <- function(status, fit = NULL, warned = character()) {
    list(status = status, fit = fit, warned = warned)
  }
  if (fi_is_ord(cell$type)) {
    n_cat <- vapply(split(data, fi_gid(cell)), function(d) {
      min(vapply(d, function(v) length(unique(v)), 1L))
    }, 1L)
    if (any(n_cat < fi_n_cat(cell$type))) return(out("missing category"))
  }
  warned <- character()
  fit <- tryCatch(
    withCallingHandlers(fi_fit(data, cell, lean), warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    }),
    error = function(e) conditionMessage(e)
  )
  if (is.character(fit)) return(out(paste("fit error:", fit)))
  if (!lavaan::lavInspect(fit, "converged")) return(out("not converged"))
  # e.g. a Heywood case, for which plausible values cannot be drawn
  if (!suppressWarnings(lavaan::lavInspect(fit, "post.check"))) return(out("improper solution"))
  out("ok", fit, warned)
}

# Reference with fixed parameters ---------------------------------------------------

# Parameters of a fit in the form needed to simulate from it. With several groups:
# list(groups = one such list per group). lavaan gives theta, the residual variances of y* on the
# scale of tau, nu and lambda, with the scale factors `~*~` already in it, so that they are not
# needed separately (check_limits.R, section 1).
fi_params <- function(fit) {
  ov  <- lavaan::lavNames(fit, "ov")
  lv  <- lavaan::lavNames(fit, "lv")
  one <- function(est, mean_lv, cov_lv) {
    tau <- if (!is.null(est$tau)) lapply(stats::setNames(nm = ov), function(j) {
      est$tau[paste0(j, "|t", seq_len(sum(startsWith(rownames(est$tau), paste0(j, "|t"))))), 1L]
    })
    list(ov = ov, lv = lv, lambda = unclass(est$lambda)[ov, lv, drop = FALSE],
         nu = est$nu[ov, 1L], theta = unclass(est$theta)[ov, ov, drop = FALSE], tau = tau,
         alpha = as.numeric(mean_lv[lv]), phi = unclass(cov_lv)[lv, lv, drop = FALSE])
  }
  x <- lapply(c("est", "mean.lv", "cov.lv"), function(what) lavaan::lavInspect(fit, what))
  if (lavaan::lavInspect(fit, "ngroups") == 1L) return(one(x[[1L]], x[[2L]], x[[3L]]))
  list(groups = unname(Map(one, x[[1L]], x[[2L]], x[[3L]])))
}

# N cases from the fitted model: ordinal items as lavaan's codes 1..K. With several groups, N is
# the total, and the groups follow each other as in fi_gid().
fi_simulate <- function(par, N) {
  if (!is.null(par$groups)) {
    return(do.call(rbind, lapply(par$groups, fi_simulate, N = N / length(par$groups))))
  }
  J   <- length(par$ov)
  eta <- matrix(stats::rnorm(N * length(par$lv)), N) %*% chol(par$phi) + rep(par$alpha, each = N)
  y   <- tcrossprod(eta, par$lambda) + rep(par$nu, each = N) +
    matrix(stats::rnorm(N * J), N) %*% chol(par$theta)
  for (j in seq_along(par$tau)) y[, j] <- findInterval(y[, j], par$tau[[j]], left.open = TRUE) + 1
  dimnames(y) <- list(NULL, par$ov)
  y
}

# Does every ordinal item have all its categories? lavaan cannot score data in which one
# is absent (check.R), and an observed dataset without it would be another model. With several
# groups: in every group.
fi_all_categories <- function(y, par) {
  if (!is.null(par$groups)) {
    rows <- matrix(seq_len(nrow(y)), ncol = length(par$groups))
    return(all(vapply(seq_along(par$groups), function(g) {
      fi_all_categories(y[rows[, g], , drop = FALSE], par$groups[[g]])
    }, NA)))
  }
  all(vapply(seq_along(par$tau), function(j) {
    length(unique(y[, j])) == length(par$tau[[j]]) + 1L
  }, NA))
}

# R datasets of N cases, stacked. A dataset that lacks a category is drawn again; the
# number of such datasets is returned.
fi_replicates <- function(par, N, R) {
  redrawn <- 0L
  y <- lapply(seq_len(R), function(r) {
    for (attempt in 1:1000) {
      y <- fi_simulate(par, N)
      if (fi_all_categories(y, par)) return(y)
      redrawn <<- redrawn + 1L
    }
    stop("No replicate with all categories in 1000 attempts.", call. = FALSE)
  })
  list(y = do.call(rbind, y), redrawn = redrawn)
}

# The fit with other data and everything else (estimates, categories, options) unchanged.
# The functions of the package read the data of a fit from these slots only. This gives
# the same scores and predictions as fi_fixed_object(), without computing sample
# statistics (check.R), and any number of cases may be stacked in `y`: with fixed
# parameters the cases do not influence each other. `gid`: group of every row of `y`. The package
# then returns the cases of group 1 first; fi_ungroup() gives the way back to the rows of `y`.
fi_with_data <- function(fit, y, gid = rep(1L, nrow(y))) {
  for (g in seq_along(fit@Data@X)) {
    i <- which(gid == g)
    fit@Data@X[[g]]        <- if (length(i) == nrow(y)) y else y[i, , drop = FALSE]
    fit@Data@nobs[[g]]     <- length(i)
    fit@Data@norig[[g]]    <- length(i)
    fit@Data@case.idx[[g]] <- i
  }
  fit
}
fi_ungroup <- function(gid) order(order(gid))         # order() keeps equal values in their order

# Group of every row of stacked datasets, each with the group sizes of the model of `info`
fi_row_groups <- function(info, n) rep(rep(seq_along(info$n_obs), info$n_obs), length.out = n)

# The data of a fit as one matrix, group 1 first
fi_fit_data <- function(fit) {
  y <- lavaan::lavInspect(fit, "data")
  if (is.list(y)) do.call(rbind, unname(lapply(y, unclass))) else unclass(y)
}

# The same through the interface of lavaan: a model without free parameters, fixed at the
# estimates of `fit`, for `data`. Used to verify fi_with_data(). ULS for ordinal items
# avoids the weight matrix, which scores and predictions do not use. With several groups, `data`
# has the groups in the column "group", and the equality constraints of `fit`, which the estimates
# fulfil, are left out of the parameter table.
fi_fixed_object <- function(fit, data) {
  pt <- lavaan::parTable(fit)
  G  <- lavaan::lavInspect(fit, "ngroups")
  if (G > 1L) pt <- pt[pt$op != "==", ]
  pt$free   <- 0L
  pt$ustart <- pt$start <- pt$est
  pt$se     <- NULL
  ord  <- lavaan::lavNames(fit, "ov.ord")
  args <- list(model = pt, data = data, se = "none", test = "none", baseline = FALSE,
               h1 = FALSE, meanstructure = TRUE, optim.force.converged = TRUE)
  if (length(ord)) args <- c(args, list(ordered = ord, estimator = "ULS"))
  if (G > 1L) args <- c(args, list(group = "group"))
  do.call(lavaan::lavaan, args)
}

# Case-level quantities -------------------------------------------------------------

# Predictions, residuals and Var(y | scores) from augment(), as N x J matrices, and the
# scores as an N x q matrix. Rows in the order of `scores`, which holds the group of every case in
# `.gid` if there are several groups; augment() returns them group by group.
fi_case <- function(fit, info, scores) {
  a  <- lavDiag::augment(fit, data = scores, info = info, ci = FALSE, se_yhat = FALSE,
                         se_fs = FALSE, ystar = FALSE, pr = TRUE)
  multi <- info$n_groups > 1L
  if (multi) a <- a[fi_ungroup(scores$.gid), ]
  ov <- info$observed_variables
  m  <- function(nm) as.matrix(as.data.frame(a)[nm])
  pred <- m(paste0(".yhat_", ov))
  if (length(info$ov_ordinal)) {
    v <- vapply(ov, function(j) {
      sc <- info$ov_ordinal_scores[[j]]
      pr <- m(paste0(".pr_", make.names(as.character(sc)), "__", j))
      mu <- drop(pr %*% sc)
      rowSums(pr * (rep(sc, each = length(mu)) - mu)^2)    # never negative
    }, numeric(nrow(a)))
  } else if (multi) {
    v <- vapply(lavaan::lavInspect(fit, "est"), function(e) diag(e$theta)[ov], numeric(length(ov)))
    v <- t(v)[scores$.gid, , drop = FALSE]
  } else {
    v <- matrix(diag(lavaan::lavInspect(fit, "est")$theta)[ov], nrow(a), length(ov), byrow = TRUE)
  }
  list(pred = unname(pred), resid = unname(m(paste0(".resid_", ov))), var = unname(v),
       score = unname(m(info$latent_variables)))
}

fi_rows <- function(case, i) lapply(case, function(x) x[i, , drop = FALSE])

# ML scores (with the EBM fallback) and their case-level quantities. With ordinal items
# both depend on the response pattern (and group) only, so every distinct one is scored once.
# The rows with all items in category 1, ..., K are added because the re-scoring needs all
# categories in its data. With ordinal items, the attribute "rescored" holds the number of cases
# whose extreme score was replaced, and whether the re-scoring failed (0 or 1).
fi_case_ml <- function(fit, info, y, timer = function(step, expr) expr) {
  gid   <- fi_row_groups(info, nrow(y))
  index <- seq_len(nrow(y))
  ord   <- length(info$ov_ordinal) > 0L
  if (ord) {
    K   <- max(lengths(info$ov_ordinal_scores))
    G   <- info$n_groups
    all <- rbind(matrix(seq_len(K), K * G, ncol(y), dimnames = list(NULL, colnames(y))), y)
    gid <- c(rep(seq_len(G), each = K), gid)
    key <- drop((all - 1) %*% K^(seq_len(ncol(y)) - 1)) + (gid - 1) * K^ncol(y)
    use <- which(!duplicated(key))
    index <- match(key[-seq_len(K * G)], key[use])
    y   <- all[use, , drop = FALSE]
    gid <- gid[use]
  }
  if (info$n_groups > 1L) index <- fi_ungroup(gid)[index]    # rows of the scores, group by group
  fs <- timer("ml_scores", if (ord) {
    fi_scores_ord(fi_with_data(fit, y, gid), info)
  } else {
    lavDiag::factor_scores(fi_with_data(fit, y, gid), info = info, workers = 1L)
  })
  case <- timer("ml_augment", fi_case(fit, info, if (ord) fs$scores else fs))
  if (ord || info$n_groups > 1L) case <- fi_rows(case, index)
  if (ord) {
    attr(case, "rescored") <- c(cases = sum(fs$rescored[index]), failed = fs$failed)
  }
  attr(case, "n_scored") <- nrow(y)
  case
}

# factor_scores() for ordinal items, with a record of the re-scoring of extreme scores. When
# that fails, or cannot use its rule, the function gives a warning and goes on with other
# scores; the study must notice it: list(scores, rescored (per row), failed (0 or 1)).
fi_scores_ord <- function(fit, info) {
  failed <- 0
  fs <- withCallingHandlers(
    lavDiag::factor_scores(fit, info = info, workers = 1L, flag_column = TRUE),
    warning = function(w) {
      if (grepl("extreme factor scores", conditionMessage(w), fixed = TRUE)) {
        failed <<- 1
        invokeRestart("muffleWarning")
      }
    }
  )
  rescored <- fs[[".fs_corrected"]]
  fs[[".fs_corrected"]] <- NULL
  list(scores = fs, rescored = rescored, failed = failed)
}

# Plausible values: all cases of draw 1, then draw 2, ... One call of augment() for all
# draws instead of one per draw, with the same result (check.R).
fi_case_pv <- function(fit, info, y, timer = function(step, expr) expr) {
  gid <- fi_row_groups(info, nrow(y))
  pv  <- timer("pv_draws", lavDiag::plausible_values(fi_with_data(fit, y, gid), n_draws = FI_N_DRAWS,
                                                     info = info))
  pv[[".draw"]] <- NULL
  if (info$n_groups > 1L) {                  # within a draw, back to the rows of `y`
    pv <- pv[rep((seq_len(FI_N_DRAWS) - 1L) * nrow(y), each = nrow(y)) + fi_ungroup(gid), ]
  }
  timer("pv_augment", fi_case(fit, info, pv))
}

# Statistics ------------------------------------------------------------------------

fi_variants <- function() {
  v <- fi_stat_variants()
  rbind(cbind(by = "pred", v), cbind(by = "score", v))
}

# Array M x J x 32 (fi_variants()) for case-level quantities of M datasets (or draws) of
# N cases. In the models of this study every item loads on one factor, so its prediction
# is a monotone function of its score, and both order the cases in the same way unless
# rounding creates or breaks ties; then the statistics are computed twice.
# With several groups, the statistics are computed within each group, from its N / groups cases,
# and the second dimension holds the units of fi_unit_table().
fi_stats <- function(case, N, item_factor, groups = 1L) {
  if (groups > 1L) {
    n    <- N / groups
    J    <- ncol(case$pred)
    rows <- matrix(seq_len(nrow(case$pred)), N)          # one column per dataset
    out  <- array(NA_real_, c(ncol(rows), J * groups, nrow(fi_variants())))
    for (g in seq_len(groups)) {
      i <- as.vector(rows[(g - 1L) * n + seq_len(n), ])
      out[, (g - 1L) * J + seq_len(J), ] <- fi_stats(fi_rows(case, i), n, item_factor)
    }
    return(out)
  }
  M   <- nrow(case$pred) / N
  J   <- ncol(case$pred)
  col <- function(x, j) matrix(x[, j], N, M)
  n_v <- nrow(fi_stat_variants())
  out <- array(NA_real_, c(M, J, 2L * n_v))
  ord <- lapply(seq_len(ncol(case$score)), function(k) fi_order(col(case$score, k)))
  for (j in seq_len(J)) {
    o    <- ord[[item_factor[j]]]
    r    <- col(case$resid, j)
    v    <- col(case$var, j)
    pred <- col(case$pred, j)
    s    <- fi_bin_stats(r, v, o)
    out[, j, n_v + seq_len(n_v)] <- s
    out[, j, seq_len(n_v)] <- if (fi_same_order(o, pred)) s else fi_bin_stats(r, v, fi_order(pred))
  }
  out
}

# Statistics of FI_N_DRAWS draws (rows: datasets of draw 1, then draw 2, ...) pooled over
# the draws: root of the mean squared rmsd, mean of q1
fi_pool <- function(s) {
  M  <- dim(s)[1L] / FI_N_DRAWS
  is_rmsd <- fi_variants()$stat == "rmsd"
  s[, , is_rmsd] <- s[, , is_rmsd]^2
  out <- array(0, c(M, dim(s)[-1L]))
  for (d in seq_len(FI_N_DRAWS)) out <- out + s[(d - 1L) * M + seq_len(M), , , drop = FALSE]
  out <- out / FI_N_DRAWS
  out[, , is_rmsd] <- sqrt(out[, , is_rmsd])
  out
}

# Statistics of the kinds ml, pv, pv1 for stacked datasets: list of arrays M x units x 32.
# `ml = FALSE` leaves the ML scores out (NA). Attribute "rescored": that of fi_case_ml().
fi_stats_all <- function(fit, info, y, N, item_factor, ml = TRUE,
                         timer = function(step, expr) expr) {
  c_pv <- fi_case_pv(fit, info, y, timer)
  s_pv <- timer("stats", fi_stats(c_pv, N, item_factor, info$n_groups))
  c_ml <- NULL
  s_ml <- if (ml) {
    c_ml <- fi_case_ml(fit, info, y, timer)
    timer("stats", fi_stats(c_ml, N, item_factor, info$n_groups))
  } else {
    array(NA_real_, c(nrow(y) / N, dim(s_pv)[-1L]))
  }
  structure(list(ml = s_ml, pv = fi_pool(s_pv), pv1 = s_pv[seq_len(nrow(y) / N), , , drop = FALSE]),
            rescored = attr(c_ml, "rescored"))
}

# One dataset -----------------------------------------------------------------------

# R of a cell: the smallest value of at least 99 at which Holm's correction can reject,
# i.e. at which the smallest possible p-value 1 / (R + 1) is at most alpha / units
fi_default_R <- function(units) pmax(99L, as.integer(ceiling(units / FI_ALPHA)) - 1L)

# Adds up the elapsed seconds per step
fi_timer <- function() {
  sec <- numeric()
  list(run = function(step, expr) {
    t0 <- proc.time()[["elapsed"]]
    force(expr)
    sec[step] <<- (if (step %in% names(sec)) sec[[step]] else 0) + proc.time()[["elapsed"]] - t0
    expr
  }, get = function() sec)
}

# The two references. Each returns `stats`, a list of arrays R x units x 32 for ml (NULL if
# `ml = FALSE`), pv and pv1, and its counts. `ref` holds the replicate datasets, in batches, as
# fi_replicates() returns them; both references use the same ones.

# fixed: the parameters of the observed fit. ML scores of all batches together, because they
# share response patterns.
fi_reference_fixed <- function(ref, fit, info, N, item_factor, timer, ml = TRUE) {
  R    <- sum(vapply(ref, function(b) nrow(b$y), 0L)) / N
  c_ml <- if (ml) fi_case_ml(fit, info, do.call(rbind, lapply(ref, `[[`, "y")), timer)
  s_ml <- if (ml) timer("stats", fi_stats(c_ml, N, item_factor, info$n_groups))
  s_pv <- lapply(ref, function(b) {
    case <- fi_case_pv(fit, info, b$y, timer)
    s    <- timer("stats", fi_stats(case, N, item_factor, info$n_groups))
    list(pv = fi_pool(s), pv1 = s[seq_len(nrow(b$y) / N), , , drop = FALSE])
  })
  bind <- function(k) {
    x <- lapply(s_pv, function(s) matrix(s[[k]], dim(s[[k]])[1L]))
    array(do.call(rbind, x), c(R, dim(s_pv[[1L]][[k]])[-1L]))
  }
  list(stats = list(ml = s_ml, pv = bind("pv"), pv1 = bind("pv1")), n_patterns = attr(c_ml, "n_scored"),
       rescored = attr(c_ml, "rescored"))
}

# refit: the model is fitted to every replicate, which then has its own scores, plausible
# values and predictions. A replicate that would not be analysed as an observed dataset
# (fi_try_fit()) is replaced by a new one from the same observed fit and counted.
fi_reference_refit <- function(ref, par, info, cell, item_factor, timer, ml = TRUE) {
  N <- cell$N
  y <- do.call(rbind, lapply(ref, `[[`, "y"))
  R <- nrow(y) / N
  redrawn <- stats::setNames(integer(length(FI_REASONS)), FI_REASONS)
  out <- list()
  rescored <- NULL                                      # sums over the replicates
  for (r in seq_len(R)) {
    y_r <- y[(r - 1L) * N + seq_len(N), , drop = FALSE]
    for (attempt in 1:1000) {
      f <- timer("fit", fi_try_fit(as.data.frame(y_r), cell, lean = TRUE))
      if (f$status == "ok") break
      reason <- sub("^(fit error):.*", "\\1", f$status)
      redrawn[reason] <- redrawn[reason] + 1L
      y_r <- fi_simulate(par, N)
    }
    if (f$status != "ok") stop("No usable replicate in 1000 attempts.", call. = FALSE)
    # `info` holds names and categories only, which are those of the observed fit
    s <- fi_stats_all(f$fit, info, y_r, N, item_factor, ml = ml, timer = timer)
    if (r == 1L) out <- lapply(s, function(x) array(NA_real_, c(R, dim(x)[-1L])))
    for (k in names(s)) out[[k]][r, , ] <- s[[k]][1L, , ]
    if (fi_is_ord(cell$type) && ml) {
      rescored <- if (r == 1L) attr(s, "rescored") else rescored + attr(s, "rescored")
    }
  }
  if (!ml) out["ml"] <- list(NULL)
  list(stats = out, redrawn = redrawn, rescored = rescored)
}

# p-values and critical values (units x 3 x 32) from the statistics of a reference; NA for scores
# that were not computed (NULL in `refs`)
fi_compare <- function(refs, obs) {
  R <- dim(refs$pv)[1L]
  p <- crit <- array(NA_real_, c(dim(obs)[1L], 3L, dim(obs)[3L]))
  k <- floor(FI_ALPHA * (R + 1) + 1e-9)                 # rejected if fewer than k are >= obs
  for (m in 1:3) {
    x <- refs[[m]]
    if (is.null(x)) next
    o <- rep(obs[, m, ], each = R)
    # A replicate without a value counts as at least as large (conservative)
    p[, m, ]    <- (1 + colSums(is.na(x) | x >= o)) / (R + 1)
    crit[, m, ] <- if (k < 1) Inf else apply(x, 2:3, function(v) sort(v, decreasing = TRUE)[k])
  }
  list(p = p, crit = crit, n_nonfinite = vapply(refs, function(x) {
    if (is.null(x)) NA_integer_ else sum(!is.finite(x))
  }, 0L))
}

#' Fit, observed statistics and p-values of one dataset
#'
#' @param cell One row of fi_cells().
#' @param rep Number of the dataset.
#' @param R Replicates of the reference; 0 for the observed statistics only.
#' @param references Which of FI_REFS to compute. Each has its own random numbers, so that
#'   its result does not depend on whether the other one is computed.
#' @param ml FALSE leaves the ML scores out, of the references too: their values are NA. The other
#'   results are the same, because ML scores use no random numbers (check_limits.R, section 3).
#' @return list(rep, status, obs, p, crit, n_nonfinite, sec, ...). `obs`: units x 4 x 32
#'   (fi_unit_table(), i.e. the items if there is one group; FI_KINDS; fi_variants()); `p`, `crit`
#'   and `n_nonfinite`: lists with one element per reference, `p` and `crit` units x 3 x 32
#'   (without "true"); `crit` is the largest value of the statistic that is not rejected at 0.05.
#'   With ordinal items and ML scores, `rescored` is a list with one element for the observed data
#'   (`obs`) and per reference: the number of re-scored cases, and how often the re-scoring failed
#'   (datasets, or replicates for refit). `status` is "ok" or the reason why the dataset was not
#'   analysed; then the other elements are missing.
fi_one_dataset <- function(cell, rep, R, references = FI_REFS, ml = TRUE) {
  references <- match.arg(references, FI_REFS, several.ok = TRUE)
  t0    <- proc.time()[["elapsed"]]
  timer <- fi_timer()
  seed  <- fi_seed(cell, rep)
  set.seed(seed)
  gen <- timer$run("generate", fi_generate(cell))
  f   <- timer$run("fit", fi_try_fit(gen$data, cell))
  if (f$status != "ok") return(list(rep = rep, status = f$status))
  fit  <- f$fit
  info <- lavDiag::model_info(fit)
  fac  <- fi_structure(cell$model)$factor
  N    <- cell$N
  y0   <- fi_fit_data(fit)
  G    <- fi_groups(cell$model)

  # Every stage has its own seed: observed statistics, replicate datasets together with the
  # fixed reference, refit reference
  set.seed(seed + 500000000L)
  s0 <- fi_stats_all(fit, info, y0, N, fac, ml = ml)
  true <- cbind(as.data.frame(gen$eta), gen$data)
  if (G > 1L) true$.gid <- fi_gid(cell)
  s0$true <- fi_stats(fi_case(fit, info, true), N, fac, G)
  obs <- vapply(s0[FI_KINDS], function(s) s[1L, , ], matrix(0, fi_units(cell), nrow(fi_variants())))
  out <- list(rep = rep, status = "ok", obs = aperm(obs, c(1L, 3L, 2L)), warnings = f$warned)
  # Not for continuous items: nothing is re-scored there, and their stored results have no such element
  if (fi_is_ord(cell$type) && ml) out$rescored <- list(obs = attr(s0, "rescored"))
  if (R > 0L) {
    set.seed(seed + 1000000000L)
    par  <- fi_params(fit)
    size <- max(1L, FI_BATCH %/% N)
    n_b  <- diff(unique(c(seq(0L, R, by = size), R)))
    ref  <- timer$run("simulate", lapply(n_b, function(b) fi_replicates(par, N, b)))
    out$n_redrawn <- sum(vapply(ref, `[[`, 0L, "redrawn"))
    res <- list()
    if ("fixed" %in% references) {
      x <- fi_reference_fixed(ref, fit, info, N, fac, timer$run, ml = ml)
      res$fixed <- fi_compare(x$stats, out$obs)
      out$n_patterns <- x$n_patterns
      if (fi_is_ord(cell$type) && ml) out$rescored$fixed <- x$rescored
    }
    if ("refit" %in% references) {
      set.seed(seed + 1500000000L)
      x <- fi_reference_refit(ref, par, info, cell, fac,
                              function(step, expr) timer$run(paste0("refit_", step), expr), ml = ml)
      res$refit <- fi_compare(x$stats, out$obs)
      out$refit_redrawn <- x$redrawn
      if (fi_is_ord(cell$type) && ml) out$rescored$refit <- x$rescored
    }
    for (k in c("p", "crit", "n_nonfinite")) out[[k]] <- lapply(res, `[[`, k)
  }
  out$sec <- c(timer$get(), total = proc.time()[["elapsed"]] - t0)
  out
}

# Directory of the results of run_study.R and summarise.R: SIM_OUT, or results_smoke with
# SIM_MODE=smoke, or results
fi_out_dir <- function() {
  out <- Sys.getenv("SIM_OUT", if (identical(Sys.getenv("SIM_MODE"), "smoke")) "results_smoke" else "results")
  if (!grepl("^results[A-Za-z0-9_]*$", out) || out %in% c("results_pilot", "results_timing")) {
    stop("SIM_OUT must be the name of a directory that starts with `results`, without a path.",
         call. = FALSE)
  }
  file.path(FI_DIR, out)
}

# lavaan of a stored cell. Cells without this entry were computed before it existed, all of them
# with lavaan 0.7-4 of the default library.
fi_cell_lavaan <- function(x) {
  if (is.null(x$lavaan)) list(version = "0.7.4", source = "default library") else x$lavaan
}

# Are ML scores computed? Setting SIM_ML of run_study.R and run_chunk.R: 1 (default) or 0
fi_ml <- function() {
  x <- Sys.getenv("SIM_ML")
  if (!x %in% c("", "0", "1")) stop("SIM_ML must be 1 (with ML scores) or 0 (without).", call. = FALSE)
  x != "0"
}
# The same for a stored cell or chunk. Those without this entry were computed before the setting
# existed, all of them with ML scores.
fi_cell_ml <- function(x) if (is.null(x$ml)) TRUE else x$ml

# Results stored before the refit reference existed hold one array each for `p` and `crit`
fi_upgrade <- function(d) {
  if (d$status == "ok" && !is.list(d$p)) {
    for (k in c("p", "crit", "n_nonfinite")) d[[k]] <- list(fixed = d[[k]])
  }
  d
}

# Adds the references of `new` to a stored result of the same dataset. The observed
# statistics are computed again with them; they must be identical.
fi_merge <- function(old, new) {
  if (!identical(old[c("rep", "status", "obs")], new[c("rep", "status", "obs")])) {
    stop("Dataset ", old$rep, ": the observed statistics differ from the stored ones, so the ",
         "references cannot be combined. Was the code or lavaan changed?", call. = FALSE)
  }
  for (k in c("p", "crit", "n_nonfinite")) {
    x <- c(old[[k]], new[[k]])
    old[[k]] <- x[intersect(FI_REFS, names(x))]
  }
  old$rescored <- c(old$rescored, new$rescored[setdiff(names(new$rescored), names(old$rescored))])
  for (k in setdiff(names(new), names(old))) old[[k]] <- new[[k]]
  add <- setdiff(names(new$sec), names(old$sec))
  total <- old$sec[["total"]] + new$sec[["total"]]
  old$sec <- c(old$sec, new$sec[add])
  old$sec[["total"]] <- total
  old
}

# Comparisons -----------------------------------------------------------------------

# Differences between two computations `a` and `b` of the same datasets (lists of results of
# fi_one_dataset() in the same order), one row per kind of scores, method, statistic and
# reference (NA for `true`, which has none), over all items, numbers of bins and both `by`:
# largest absolute and relative difference of the observed statistics; p-values compared,
# those that differ and by how much; decisions at 0.05 that differ, and both rejection rates.
fi_differences <- function(a, b, references) {
  v    <- fi_variants()
  used <- function(d) d$status == "ok"
  key  <- function(x) lapply(x, `[`, c("rep", "status"))
  if (!identical(key(a), key(b))) stop("Not the same datasets, or another status.", call. = FALSE)
  a <- Filter(used, a)
  b <- Filter(used, b)
  g <- expand.grid(reference = references, stat = unique(v$stat), method = unique(v$method),
                   scores = FI_KINDS, stringsAsFactors = FALSE)
  g$reference[g$scores == "true"] <- NA
  g <- unique(g)[c("scores", "method", "stat", "reference")]
  most <- function(x) if (any(is.finite(x))) max(x[is.finite(x)]) else 0
  rows <- lapply(seq_len(nrow(g)), function(i) {
    m <- match(g$scores[i], FI_KINDS)
    k <- which(v$method == g$method[i] & v$stat == g$stat[i])
    get <- function(x, f) unlist(lapply(x, function(d) f(d)[, m, k]))
    x <- get(a, function(d) d$obs)
    y <- get(b, function(d) d$obs)
    out <- data.frame(g[i, ], datasets = length(a), obs_max_abs = most(abs(x - y)),
                      obs_max_rel = most(abs(x - y) / abs(y)), p_compared = NA, p_differ = NA,
                      p_max_diff = NA, decisions_differ = NA, reject_a = NA, reject_b = NA)
    if (g$scores[i] != "true") {
      p <- get(a, function(d) d$p[[g$reference[i]]])
      q <- get(b, function(d) d$p[[g$reference[i]]])
      rej <- function(p) p <= FI_ALPHA + 1e-9
      out[8:13] <- list(length(p), sum(abs(p - q) > 1e-9), max(abs(p - q)), sum(rej(p) != rej(q)),
                        mean(rej(p)), mean(rej(q)))
    }
    out
  })
  out <- do.call(rbind, rows)
  num <- c("obs_max_abs", "obs_max_rel", "p_max_diff", "reject_a", "reject_b")
  out[num] <- lapply(out[num], signif, digits = 4)
  rownames(out) <- NULL
  out
}
