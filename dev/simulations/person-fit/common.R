# Models, persons, the distance and its references for the study of person fit (README.md). Sourced by all
# other scripts; run from the repository root. Sourcing it needs base R only: lavaan and mgcv are loaded by the
# functions that need them. What only part 1 needs is in part1.R, what only parts 2 to 4 need in parts2to4.R.

PF_DIR  <- file.path("dev", "simulations", "person-fit")
PF_CODE <- file.path(PF_DIR, c("common.R", "part1.R", "parts2to4.R"))       # the code that the results depend on

# Settings and versions ---------------------------------------------------------------

pf_env_int <- function(name, default = NA) {
  x <- suppressWarnings(as.integer(Sys.getenv(name, as.character(default))))
  if (is.na(x) || x < 1L) stop(name, " must be a positive whole number.", call. = FALSE)
  x
}

# Directory of the results: SIM_OUT (default "results") in the directory of the study, or in the
# directory SIM_ROOT, which check.R uses to write to a temporary one
pf_out_dir <- function() {
  out <- Sys.getenv("SIM_OUT", "results")
  if (!grepl("^results[A-Za-z0-9_]*$", out)) {
    stop("SIM_OUT must be the name of a directory that starts with `results`, without a path.", call. = FALSE)
  }
  file.path(Sys.getenv("SIM_ROOT", PF_DIR), out)
}

# What the results depend on: versions of lavaan and mgcv, and the MD5 sum of the code, in which line endings do
# not matter. With SIM_LAVAAN_LIB, the path of a library that holds another lavaan, this library is put first on the
# library path, so call this before lavaan is loaded.
pf_versions <- function() {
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
  tmp <- tempfile()
  on.exit(unlink(tmp))
  con <- file(tmp, "wb")
  for (f in PF_CODE) writeLines(c(basename(f), readLines(f, warn = FALSE)), con, sep = "\n", useBytes = TRUE)
  close(con)
  list(lavaan = as.character(utils::packageVersion("lavaan", lib.loc = dirname(path))),
       mgcv = as.character(utils::packageVersion("mgcv")), code = unname(tools::md5sum(tmp)))
}

# Start `workers` processes that hold the code of the study and the lavaan of the main process
pf_cluster <- function(workers) {
  cores <- as.integer(parallelly::availableCores())
  if (workers > cores) {
    message("SIM_WORKERS = ", workers, ", but only ", cores, " cores are available: using ", cores, ".")
    workers <- cores
  }
  lib <- Sys.getenv("SIM_LAVAAN_LIB")
  if (nzchar(lib)) lib <- normalizePath(lib, winslash = "/", mustWork = TRUE)
  cl <- parallel::makePSOCKcluster(workers)
  loaded <- tryCatch(parallel::clusterCall(cl, function(wd, files, lib) {
    setwd(wd)
    Sys.setenv(SIM_LAVAAN_LIB = lib)
    for (f in files) sys.source(f, envir = globalenv())
    get("pf_versions", envir = globalenv())()
  }, getwd(), PF_CODE, lib), error = function(e) {
    parallel::stopCluster(cl)
    stop(e)
  })
  if (!all(vapply(loaded, identical, NA, pf_versions()))) {
    parallel::stopCluster(cl)
    stop("The workers found another lavaan, another mgcv or other code than the main process.", call. = FALSE)
  }
  cl
}

# Cells and seeds ---------------------------------------------------------------------

# Factors, items per factor, lowest and highest loading; w: weak loadings
PF_MODELS <- list(one06 = c(1, 6, 0.5, 0.8), one12 = c(1, 12, 0.5, 0.8), one24 = c(1, 24, 0.5, 0.8),
                  three12 = c(3, 4, 0.5, 0.8), three24 = c(3, 8, 0.5, 0.8),
                  one12w = c(1, 12, 0.3, 0.6), three12w = c(3, 4, 0.3, 0.6), five20 = c(5, 4, 0.5, 0.8))
PF_MAIN <- c("one06", "one12", "one24", "three12", "three24")
PF_PERCENT <- list(ord2 = c(50, 50), ord3 = c(1, 1, 1) * 100 / 3, ord5 = c(10, 20, 40, 20, 10),
                   ord5s = c(40, 30, 15, 10, 5))

# One row per cell. `blocks`: how many independent blocks (part 1) or datasets (parts 2 to 4) make up the cell; exact
# cells have one. The seeds are computed from `part` and `idx`, the position within the part: append rows, never insert
# or reorder them. Parts 2 to 4 only (else NA): `block` of README.md; N persons, of whom `share` deviate as in `kind`
# ("none": nobody); kind of `missing` answers; `violation` of the assumptions; `refit`: the model is fitted again.
pf_cells <- function() rbind(pf_cells_1(), pf_cells_2to4())

pf_cells_1 <- function() {
  cross <- function(model, type) {
    expand.grid(type = type, model = model, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  }
  g <- rbind(cross(PF_MAIN, names(PF_PERCENT)), cross(c("one12", "three12"), "mixed"),
             cross(c("one12w", "three12w"), "ord5"), cross("five20", c("ord3", "ord5")), cross(PF_MAIN, "cont"))
  exact <- g$model == "one06" & g$type != "cont"
  data.frame(id = paste("p1", g$model, g$type, sep = "_"), part = 1L, idx = seq_len(nrow(g)), model = g$model,
             type = g$type, exact = exact, blocks = ifelse(exact, 1L, 20L), block = NA_character_, N = NA_integer_,
             share = NA_real_, kind = NA_character_, missing = NA_character_, violation = NA_character_, refit = FALSE)
}

PF_MISSING    <- c("mcar15", "mcar30", "mar")
# `ord5_as_cont`: the answers are ord5, the model is fitted to them as if they were continuous
PF_VIOLATIONS <- c("t5", "skew_errors", "skew_factors", "wrong_model", "ord5_as_cont", "ord5s_as_cont", "all_extreme",
                   "all_agree_rev")

pf_cells_2to4 <- function() {
  base <- c("one12", "three12")
  weak <- c("one12w", "three12w")
  both <- c("cont", "ord5")
  more <- c("cont", "ord3", "ord5")
  rest <- c("ord2", "ord5s", "mixed")
  cross <- function(block, model, type, N = 1000L, share = 0.1, kind = "random", missing = "none", violation = "none") {
    if (all(share == 0)) kind <- "none"
    expand.grid(block = block, model = model, type = type, N = N, share = share, kind = kind, missing = missing,
                violation = violation, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  }
  size <- c(300L, 1000L)
  g <- rbind(
    cross("2a", PF_MAIN, both, size, 0), cross("2a", c("one06", base), "ord3", size, 0),
    cross("2a", base, rest, size, 0), cross("2a", weak, both, share = 0),
    cross("2b", base, more, kind = c("random", "half", "midpoint", "reversed", "straight_rev", "extreme", "agree_rev")),
    cross("2b", "three12", more, kind = "one_factor"), cross("2b", base, more, 300L),
    cross("2c", base, both, share = c(0.05, 0.2, 0.3), kind = c("random", "half")),
    cross("2d", c(setdiff(PF_MAIN, base), weak), both), cross("2d", base, rest),
    cross("3", base, both, size, 0, missing = PF_MISSING), cross("3", base, both, size, missing = PF_MISSING),
    cross("4", base, "cont", share = 0, violation = PF_VIOLATIONS),
    cross("4", base, "ord5", share = 0, violation = c("skew_factors", "wrong_model", "all_extreme", "all_agree_rev"))
  )
  part <- as.integer(substr(g$block, 1L, 1L))
  who  <- ifelse(g$kind == "none", "none", paste0(g$kind, round(100 * g$share)))
  id   <- paste0("p", part, "_", g$model, "_", g$type,
                 ifelse(part == 4L, paste0("_", g$violation), paste0("_N", g$N, "_", who)),
                 ifelse(part == 3L, paste0("_", g$missing), ""))
  refit <- part == 2L & g$block != "2d" & g$N == 1000L & g$model %in% base & g$type %in% both &
    g$kind %in% c("none", "random", "half", "extreme", "agree_rev")
  data.frame(id = id, part = part, idx = stats::ave(part, part, FUN = seq_along), model = g$model, type = g$type,
             exact = FALSE, blocks = ifelse(g$N == 300L, 300L, 100L),
             g[c("block", "N", "share", "kind", "missing", "violation")], refit = refit)
}

# Seed of one step of a block (part 1) or dataset: the numbers of the part (at most 20), cell (999), block (999) and
# step (99) one after the other, so that no two steps share a seed. Results depend neither on the
# division into chunks nor on the number of processes, and a step can change without changing the others.
pf_seed <- function(cell, block, step) {
  stopifnot(cell$idx <= 999L, block <= 999L, step <= 99L)
  as.integer(cell$part * 1e8 + cell$idx * 1e5 + block * 100 + step)
}

# Seed of a step of the data of parts 2 to 4. It depends on the model, N and the dataset only, so that cells with other
# items, deviating persons or missing answers start from the same persons. Part 10 of pf_seed() is not a part of
# the study. Append models to PF_MODELS, never insert or reorder them.
pf_data_seed <- function(cell, dataset, step) {
  stopifnot(cell$N %in% c(300L, 1000L))
  pf_seed(list(part = 10L, idx = 2L * match(cell$model, names(PF_MODELS)) - (cell$N == 300L)), dataset, step)
}

# Models and data ---------------------------------------------------------------------

# Population parameters: evenly spaced loadings within a factor, factor correlations of .3, thresholds of
# three successive items shifted by -.5, 0 and .5. `tau` is NULL for continuous items; `cuts` holds the thresholds
# of all items, for continuous ones those of ord5, by which the answers of careless persons are defined.
pf_population <- function(model, type) {
  size <- PF_MODELS[[model]]
  q    <- size[1L]
  p    <- q * size[2L]
  cont  <- switch(type, cont = rep(TRUE, p), mixed = rep(c(TRUE, FALSE), length.out = p), rep(FALSE, p))
  cuts  <- stats::qnorm(utils::head(cumsum(PF_PERCENT[[if (type %in% c("cont", "mixed")) "ord5" else type]]), -1) / 100)
  shift <- rep(c(-0.5, 0, 0.5), length.out = p)
  lambda <- rep(seq(size[3L], size[4L], length.out = size[2L]), q)
  list(lambda = lambda, theta = 1 - lambda^2, nu = rep(0, p), factor = rep(seq_len(q), each = size[2L]),
       tau = lapply(seq_len(p), function(j) if (!cont[j]) cuts + shift[j]), Phi = diag(q) * 0.7 + 0.3,
       cuts = lapply(shift, `+`, cuts))
}

# Latent responses of persons with the factor values eta (persons x factors), and the answers that belong to them
pf_latent <- function(eta, par) {
  n <- nrow(eta)
  z <- vapply(seq_along(par$lambda), function(j) {
    par$nu[j] + par$lambda[j] * eta[, par$factor[j]] + stats::rnorm(n, 0, sqrt(par$theta[j]))
  }, numeric(n))
  matrix(z, n, dimnames = list(NULL, paste0("y", seq_along(par$lambda))))
}
pf_categories <- function(z, par) {
  for (j in which(lengths(par$tau) > 0L)) z[, j] <- findInterval(z[, j], par$tau[[j]]) + 1
  z
}
pf_answers <- function(eta, par) pf_categories(pf_latent(eta, par), par)
pf_traits <- function(n, par) matrix(stats::rnorm(n * ncol(par$Phi)), n) %*% chol(par$Phi)

# Groups of factor values: by the mean of the factors, standardized with its SD in the population
PF_BORDERS <- c(-2, -1, 0, 1, 2)
PF_SHARES  <- diff(stats::pnorm(c(-Inf, PF_BORDERS, Inf)))
pf_mean_trait  <- function(eta, par) rowMeans(eta) / sqrt(mean(par$Phi))
pf_trait_group <- function(eta, par) findInterval(pf_mean_trait(eta, par), PF_BORDERS) + 1L

pf_syntax <- function(par) {
  items <- split(paste0("y", seq_along(par$factor)), par$factor)
  paste0("f", names(items), " =~ ", vapply(items, paste, "", collapse = " + "), collapse = "\n")
}

# Estimates as in the study: no standard errors, no tests; DWLS gives the estimates of WLSMV. With `weights`,
# the share of every row in a population, they are the estimates for this population.
pf_fit <- function(y, par, weights = NULL, ...) {
  ordered <- colnames(y)[!vapply(par$tau, is.null, NA)]
  set <- list(model = pf_syntax(par), data = as.data.frame(y), std.lv = TRUE, se = "none", test = "none", ...)
  if (!is.null(weights)) {
    set$data$w <- weights / mean(weights)
    set$sampling.weights <- "w"
  }
  set <- c(set, if (length(ordered)) list(ordered = ordered, estimator = "DWLS") else list(meanstructure = TRUE))
  suppressWarnings(do.call(lavaan::cfa, set))
}

# The estimates of a fit in the form of pf_population()
pf_estimates <- function(fit, par) {
  est  <- lavaan::lavInspect(fit, "est")
  item <- paste0("y", seq_along(par$lambda))
  par$lambda <- unname(est$lambda[cbind(item, paste0("f", par$factor))])
  par$theta  <- unname(diag(est$theta)[item])
  par$nu     <- if (is.null(est$nu)) 0 * par$lambda else unname(est$nu[item, 1L])
  of <- sub("\\|.*", "", rownames(est$tau))
  par$tau <- lapply(seq_along(item), function(j) if (!is.null(par$tau[[j]])) unname(est$tau[of == item[j], 1L]))
  par$Phi <- unclass(est$psi)
  par
}

# Persons who do not follow the model --------------------------------------------------

# Response styles: the thresholds of a person are stretched around their mean by a factor (Emons, 2008, Eq. 5) and
# lowered by `shift`, in SDs of the latent response, so that higher categories are chosen more often
pf_style <- function(par, stretch = 1, shift = 0) {
  par$tau <- Map(function(tau, by) mean(tau) + stretch * (tau - mean(tau)) - by, par$tau, rep_len(shift, length(par$tau)))
  par
}

# The kinds of README.md, "Models, items and persons"; agree_rev_half has a shift of .5. The seeds of part 1 are
# computed from the position: append kinds, never insert or reorder them.
PF_KINDS <- c("random", "half", "one_factor", "midpoint", "middle", "reversed", "straight", "straight_rev", "yes",
              "yes_rev", "alternate", "extreme", "moderate", "agree", "agree_rev", "agree_rev_half")

# The kinds that make sense with this number of categories and factors
pf_kinds <- function(par) {
  k <- length(par$cuts[[1L]]) + 1L
  setdiff(PF_KINDS, c(if (k < 3L) c("midpoint", "extreme", "moderate"),
                      if (k < 5L) c("middle", "yes", "yes_rev", "alternate"), if (ncol(par$Phi) == 1L) "one_factor"))
}

# How the persons of one kind answer, by item:
#   prob    probabilities of the categories if they do not depend on the factors, else NA (items x categories)
#   cuts    thresholds that decide the category
#   shift   added to the latent response
#   flip    the category c becomes K + 1 - c
#   constant  one category for all items, every one equally likely
#   redraw  a continuous item gets a new value from its normal distribution within the category; the items that the
#           kind leaves alone keep their value, and `shift` moves it
pf_kind <- function(kind, par) {
  stopifnot(kind %in% pf_kinds(par))
  p    <- length(par$lambda)
  k    <- length(par$cuts[[1L]]) + 1L
  even <- seq_len(p) %% 2L == 0L                         # every second item
  prob <- matrix(NA_real_, p, k)
  fill <- function(items, x) {
    prob[items, ] <<- rep(x, each = sum(items))
    prob
  }
  yes <- c(0.05, 0.05, 0.1, 0.4, 0.4)                    # yes, middle, alternate: Arias et al. (2024, Table 2, p. 3246)
  up  <- c(0.05, 0.05, 0.2, 0.35, 0.35)
  all <- rep(TRUE, p)
  prob <- switch(kind,
    random = fill(all, rep(1 / k, k)), half = fill(even, rep(1 / k, k)), one_factor = fill(par$factor == 1L, rep(1 / k, k)),
    midpoint = fill(all, if (k == 3L) c(0.25, 0.5, 0.25) else c(0.05, 0.25, 0.4, 0.25, 0.05)),
    middle = fill(all, c(0.025, 0.075, 0.8, 0.075, 0.025)), yes = fill(all, yes),
    yes_rev = {
      fill(!even, yes)
      fill(even, rev(yes))
    },
    alternate = {
      fill(!even, up)
      fill(even, rev(up))
    }, prob)
  style <- kind %in% c("extreme", "moderate")
  out <- list(prob = prob, cuts = par$cuts, shift = rep(0, p), flip = even & kind %in% c("reversed", "straight_rev"),
              constant = kind %in% c("straight", "straight_rev"))
  if (style) out$cuts <- pf_style(list(tau = par$cuts), exp(if (kind == "extreme") -0.8 else 0.8))$tau
  turn <- ifelse(even, -1, 1)
  out$shift  <- switch(kind, agree = rep(1, p), agree_rev = turn, agree_rev_half = 0.5 * turn, out$shift)
  out$redraw <- !is.na(prob[, 1L]) | out$flip | out$constant | style
  out
}

# Value of a continuous item within the category `cat` of its thresholds `cuts`, from its normal distribution;
# u: uniform random numbers
pf_within <- function(cat, u, cuts) {
  below <- stats::pnorm(c(-Inf, cuts, Inf))
  stats::qnorm(below[cat] + u * (below[cat + 1] - below[cat]))
}

# Answers of the persons with the latent responses z (pf_latent()) if they depart from the model in this way
pf_depart <- function(z, kind, par) {
  how <- pf_kind(kind, par)
  n   <- nrow(z)
  k   <- ncol(how$prob)
  same   <- if (how$constant) sample.int(k, n, replace = TRUE)
  chosen <- matrix(stats::runif(length(z)), n)           # decides the category, if it does not depend on z
  within <- matrix(stats::runif(length(z)), n)           # decides the value within the category
  for (j in seq_len(ncol(z))) {
    x   <- z[, j] + how$shift[j]
    cat <- if (how$constant) same else if (is.na(how$prob[j, 1L])) findInterval(x, how$cuts[[j]]) + 1 else {
      findInterval(chosen[, j], cumsum(how$prob[j, -k])) + 1
    }
    if (how$flip[j]) cat <- k + 1 - cat
    z[, j] <- if (!is.null(par$tau[[j]])) cat else if (!how$redraw[j]) x else pf_within(cat, within[, j], par$cuts[[j]])
  }
  z
}

# The distance ------------------------------------------------------------------------

# Probability of the categories (columns) at the factor values eta (rows), from the tail that is more exact
pf_category_prob <- function(cuts, lambda, theta, eta) {
  b  <- outer(-lambda * eta, c(-Inf, cuts, Inf), "+") / sqrt(theta)
  lo <- b[, -ncol(b), drop = FALSE]
  up <- b[, -1L, drop = FALSE]
  P  <- ifelse(lo > 0, stats::pnorm(lo, lower.tail = FALSE) - stats::pnorm(up, lower.tail = FALSE),
               stats::pnorm(up) - stats::pnorm(lo))
  pmax(P, 1e-100)
}

# Distinct rows of y: `keep`, their first positions, and `back`, the distinct row of every row. The key of a row is a
# number whose digits are the categories, 0 for a missing answer; before it exceeds 2^53 (whole numbers are exact up
# to there), it is replaced by the number of the pattern so far. Rows with continuous items are taken as distinct.
pf_patterns <- function(y, cont) {
  if (any(cont)) return(list(keep = seq_len(nrow(y)), back = seq_len(nrow(y))))
  key  <- numeric(nrow(y))
  size <- 1
  for (j in seq_len(ncol(y))) {
    code <- y[, j]
    code[is.na(code)] <- 0
    base <- max(code) + 1
    if (size * base > 2^53) {
      key  <- match(key, unique(key)) - 1
      size <- nrow(y)
    }
    key  <- key * base + code
    size <- size * base
  }
  keep <- which(!duplicated(key))
  list(keep = keep, back = match(key, key[keep]))
}

# fun(<distinct rows of y>) in batches, which limits the memory. fun returns a list of matrices with one row per row
# of its argument; the value holds the same matrices with one row per row of y.
pf_by_pattern <- function(y, cont, batch, fun) {
  at  <- pf_patterns(y, cont)
  i   <- seq_along(at$keep)
  out <- lapply(split(at$keep, (i - 1L) %/% batch), function(rows) fun(y[rows, , drop = FALSE]))
  out <- do.call(Map, c(list(f = rbind), unname(out)))
  c(lapply(out, function(x) x[at$back, , drop = FALSE]), n_patterns = length(i))
}

# Sum over the items j of tables[[j]][, code[, j]]: rows of the tables x persons. Items are first combined to one
# with at most 256 categories, so that only a few additions of large matrices are left.
pf_lookup <- function(code, tables) {
  total <- 0
  j <- 1L
  while (j <= length(tables)) {
    tab <- tables[[j]]
    at  <- code[, j]
    while (j < length(tables) && ncol(tab) * ncol(tables[[j + 1L]]) <= 256L) {
      j <- j + 1L
      k <- ncol(tab)
      m <- ncol(tables[[j]])
      at  <- at + k * (code[, j] - 1)
      tab <- tab[, rep(seq_len(k), m), drop = FALSE] + tables[[j]][, rep(seq_len(m), each = k), drop = FALSE]
    }
    total <- total + tab[, at, drop = FALSE]
    j <- j + 1L
  }
  total
}

# Continuous items x (persons x items) of one factor. Their log density is a quadratic function of the factor,
#   -sum(log(2 pi theta)) / 2 - (square - 2 eta cross + eta^2 info) / 2,
# summed over the answered items; missing_info: the information of the others, n_missing: their number.
pf_quadratic <- function(x, lambda, theta, grid) {
  there <- !is.na(x)
  x[!there] <- 0
  sum_of <- function(m, by) drop(m %*% by)
  out <- list(square = sum_of(x^2, 1 / theta), cross = sum_of(x, lambda / theta), info = sum_of(there, lambda^2 / theta),
              missing_info = sum_of(!there, lambda^2 / theta), n_missing = rowSums(!there))
  out$loglik <- outer(grid, out$cross) - outer(grid^2 / 2, out$info) -
    rep(out$square / 2 + sum_of(there, log(2 * pi * theta) / 2), each = length(grid))
  out
}

# Loadings of the factors on one common factor that gives their correlations, so that they are independent given this
# common factor g: eta_s = a_s g + sqrt(1 - a_s^2) u_s. With equal correlations rho, a_s = sqrt(rho); for three
# factors a_1 = sqrt(rho_12 rho_13 / rho_23) and so on (Spearman's triads). If there is no such factor (estimated
# correlations with a negative product, or a loading of 1 or more), an error or, with or_null = TRUE, NULL.
pf_common <- function(Phi, or_null = FALSE) {
  q <- ncol(Phi)
  r <- Phi[lower.tri(Phi)]
  a <- if (prod(r) >= 0) if (max(r) - min(r) < 1e-9) rep(sqrt(r[1L]), q) else if (q == 3L) sqrt(prod(r)) / r[3:1]
  if (is.null(a) || anyNA(a) || max(abs(a)) >= 1 || max(abs(tcrossprod(a) + diag(1 - a^2) - Phi)) > 1e-9) {
    if (or_null) return(NULL)
    stop("The correlations of the factors do not come from one common factor.", call. = FALSE)
  }
  a
}
# Density of every factor (rows) given the common factor (columns), one matrix per factor
pf_links <- function(Phi, grid) {
  lapply(pf_common(Phi), function(a) outer(grid, grid, function(eta, g) stats::dnorm(eta, a * g, sqrt(1 - a^2))))
}

# Integrate over the factors. loglik: one matrix per factor (grid x persons), log likelihood of the answers to its
# items. `common`: with the common factor of pf_common(), for three factors otherwise with a grid of all of them.
# Value: logp (log marginal likelihood) and for every factor lik (likelihood divided by its maximum) and
# posterior (not normalized).
pf_integrate <- function(loglik, Phi, grid, common) {
  q     <- length(loglik)
  nodes <- length(grid)
  step  <- grid[2L] - grid[1L]
  prior <- stats::dnorm(grid)
  top   <- lapply(loglik, function(l) l[cbind(max.col(t(l), "first"), seq_len(ncol(l)))])
  lik   <- Map(function(l, m) exp(l - rep(m, each = nodes)), loglik, top)
  if (q == 1L) {
    posterior <- list(lik[[1L]] * prior)
    total <- colSums(posterior[[1L]]) * step
  } else if (common) {
    link  <- pf_links(Phi, grid)
    given <- Map(crossprod, link, lik)                   # likelihood of the answers to a factor given g
    posterior <- lapply(seq_len(q), function(s) lik[[s]] * (link[[s]] %*% (prior * Reduce(`*`, given[-s]))))
    total <- colSums(posterior[[1L]]) * step^(q + 1)
  } else {
    stopifnot(q == 3L)
    eta   <- as.matrix(expand.grid(grid, grid, grid))
    prior <- array(exp(-0.5 * rowSums((eta %*% solve(Phi)) * eta)), rep(nodes, 3L))
    posterior <- lapply(1:3, function(s) {               # integrate the two other factors out
      o <- setdiff(1:3, s)
      w <- matrix(aperm(prior, c(s, o)), nodes^2, nodes) %*% lik[[o[2L]]]
      w <- w * lik[[o[1L]]][rep(seq_len(nodes), each = nodes), , drop = FALSE]
      sums <- matrix(0, nodes, ncol(w))
      for (i in seq_len(nodes)) sums <- sums + w[(i - 1L) * nodes + seq_len(nodes), , drop = FALSE]
      sums * lik[[s]]
    })
    total <- colSums(posterior[[1L]]) * step^3 / sqrt((2 * pi)^3 * det(Phi))
  }
  list(logp = log(total) + Reduce(`+`, top), lik = lik, posterior = posterior)
}

pf_nodes <- function(par) if (ncol(par$Phi) == 1L) 41L else 21L
pf_grid  <- function(nodes) seq(-5, 5, length.out = nodes)

# How to integrate with estimated parameters, as arguments of pf_distance(): with the common factor if there is one,
# otherwise over the grid of all three factors, and with as many nodes as the estimates need.
#
# With the step h, the sum over a grid instead of the integral of a normal density with the covariance matrix V has a
# relative error of about 2 exp(-2 pi^2 n'Vn / h^2) for the whole-numbered vector n (not 0) with the smallest n'Vn
# (Poisson's summation formula). V is the covariance matrix of the variables of the grid given the answers. All
# items are taken as continuous, because ordinal ones have less information. A step of at most PF_STEP sqrt(n'Vn) keeps
# this error below 2e-4; the models of the study with their population parameters then need no more nodes than
# pf_nodes(). `needed`: the number of nodes by this rule. Beyond PF_MOST (one or a common factor, all factors)
# time and memory set a limit, and `nodes` is smaller than `needed`.
PF_STEP <- 1.45
PF_MOST <- c(line = 401L, cube = 61L)
pf_integration <- function(par) {
  q     <- ncol(par$Phi)
  info  <- vapply(seq_len(q), function(s) sum((par$lambda^2 / par$theta)[par$factor == s]), 0)
  needs <- function(precision) {
    n  <- as.matrix(expand.grid(rep(list(-1:1), ncol(precision))))
    n  <- n[rowSums(n != 0) > 0, , drop = FALSE]
    sd <- sqrt(min(rowSums((n %*% solve(precision)) * n)))
    max(pf_nodes(par), ceiling(10 / (PF_STEP * sd)) + 1)
  }
  a <- if (q > 1L) pf_common(par$Phi, or_null = q == 3L)
  if (q == 1L) {
    needed <- needs(as.matrix(1 + info))
  } else if (!is.null(a)) {                              # the common factor and the factors
    by     <- 1 / (1 - a^2)
    needed <- needs(rbind(c(1 + sum(a^2 * by), -a * by), cbind(-a * by, diag(by + info))))
  }
  common <- q == 1L || !is.null(a)
  if (q == 3L) {
    cube <- needs(solve(par$Phi) + diag(info))
    # A loading close to 1 makes the common factor the slower way: 6 nodes^2 products per person against 3 nodes^3
    if (!common || (2 * needed^2 > cube^3 && cube <= PF_MOST[["cube"]])) {
      common <- FALSE
      needed <- cube
    }
  }
  nodes <- min(needed, PF_MOST[[if (common) "line" else "cube"]])
  size  <- if (common) nodes else nodes^2                # numbers per person in the largest matrix
  list(nodes = as.integer(nodes), common = common, batch = as.integer(max(100, min(10000, 5e6 %/% size))),
       needed = needed)
}

# Expected squared residual distance of the answers of a person, without Monte Carlo.
#
# lavaan averages the squared distance z'Qz of the latent responses z over the region of the response
# pattern (Mansolf & Reise, 2018, Eq. 9) by Monte Carlo. If the errors are uncorrelated and every item
# loads on one factor, Q has one block per factor (Ferrando, 2009, Eq. 5), and the latent responses are
# independent given the factors. With their conditional means m_j and variances v_j, the block of a factor is
#   sum((v + m^2) / theta) - (sum(v lambda^2 / theta^2) + sum(lambda m / theta)^2) / sum(lambda^2 / theta),
# which is averaged over a grid of factor values with the posterior weights given all answers. All sums but the
# square are sums over the items, so that they can be looked up by category (pf_lookup()).
#
# missing = "observed": distance over the answered items. "all": distance over all items, missing answers
# averaged out given the factors, which is what lavaan returns for ordinal items.
# common: use the common factor of pf_common() instead of a grid over all factors; much faster.
# Value: d2 (n), parts (n x factors), scores (posterior means, n x factors), logp (log of the marginal likelihood of
# the answers), number of distinct patterns; with lik = TRUE also what pf_draw() needs, `lik` (one matrix
# n x grid per factor).
pf_distance <- function(y, par, nodes = pf_nodes(par), missing = c("observed", "all"), common = ncol(par$Phi) > 3L,
                        batch = 10000L, lik = FALSE) {
  missing <- match.arg(missing)
  y    <- unname(as.matrix(y))
  q    <- ncol(par$Phi)
  grid <- pf_grid(nodes)
  cont <- vapply(par$tau, is.null, NA)
  info <- par$lambda^2 / par$theta
  gaps <- anyNA(y)
  # Per ordinal item, for every factor value (rows) and category (columns): log probability, (v + m^2) / theta,
  # lambda m / theta and v lambda^2 / theta^2; m and v are the moments of a truncated normal. The last column is for
  # a missing answer. Without missing answers sum(lambda^2 / theta) is the same for all persons, so that the last term
  # can be subtracted from the second one here, which saves a look-up.
  tables <- lapply(seq_along(par$tau), function(j) if (!cont[j]) {
    lambda <- par$lambda[j]
    theta  <- par$theta[j]
    cuts <- par$tau[[j]] - par$nu[j]
    b  <- outer(-lambda * grid, c(-Inf, cuts, Inf), "+") / sqrt(theta)
    lo <- b[, -ncol(b), drop = FALSE]
    up <- b[, -1L, drop = FALSE]
    P  <- pf_category_prob(cuts, lambda, theta, grid)
    h  <- (stats::dnorm(lo) - stats::dnorm(up)) / P
    xf <- function(x) ifelse(is.finite(x), x * stats::dnorm(x), 0)
    m  <- lambda * grid + sqrt(theta) * h
    v  <- theta * pmax(1 + (xf(lo) - xf(up)) / P - h^2, 0)
    tab <- list(loglik = log(P), square = (v + m^2) / theta, cross = lambda * m / theta, extra = v * lambda^2 / theta^2)
    if (gaps) {
      all <- missing == "all"
      return(Map(cbind, tab, list(0, all * (1 + info[j] * grid^2), all * info[j] * grid, all * info[j])))
    }
    tab$square <- tab$square - tab$extra / sum(info[par$factor == par$factor[j]])
    tab[-4L]
  })

  out <- pf_by_pattern(y, cont, batch, function(y) {
    n <- nrow(y)
    blocks <- lapply(seq_len(q), function(s) {
      items <- which(par$factor == s & !cont)
      code  <- y[, items, drop = FALSE]
      total <- if (missing == "all" || !gaps) rep(sum(info[items]), n) else drop((!is.na(code)) %*% info[items])
      if (gaps) code[is.na(code)] <- (lengths(par$tau)[items] + 2)[col(code)[is.na(code)]]
      sums  <- function(what) if (length(items)) pf_lookup(code, lapply(tables[items], `[[`, what)) else matrix(0, nodes, n)
      loglik <- sums("loglik")
      square <- sums("square")
      cross  <- sums("cross")
      extra  <- if (gaps) sums("extra") else 0
      items <- which(par$factor == s & cont)             # continuous items: m is known, v = 0
      if (length(items)) {
        z <- pf_quadratic(y[, items, drop = FALSE] - rep(par$nu[items], each = n), par$lambda[items], par$theta[items], grid)
        loglik <- loglik + z$loglik
        square <- square + rep(z$square, each = nodes)
        cross  <- cross + rep(z$cross, each = nodes)
        total  <- total + z$info
        if (gaps && missing == "all") {
          square <- square + rep(z$n_missing, each = nodes) + outer(grid^2, z$missing_info)
          cross  <- cross + outer(grid, z$missing_info)
          extra  <- extra + rep(z$missing_info, each = nodes)
          total  <- total + z$missing_info
        }
      }
      d <- square - (extra + cross^2) / rep(total, each = nodes)
      d[, total == 0] <- 0                               # no answer to any item of the factor
      list(d = d, loglik = loglik)
    })
    at     <- pf_integrate(lapply(blocks, `[[`, "loglik"), par$Phi, grid, common)
    weight <- lapply(at$posterior, colSums)
    parts  <- mapply(function(w, block, sum) colSums(w * block$d) / sum, at$posterior, blocks, weight)
    scores <- mapply(function(w, sum) drop(grid %*% w) / sum, at$posterior, weight)
    c(list(parts = matrix(parts, n), scores = matrix(scores, n), logp = as.matrix(at$logp)),
      if (lik) stats::setNames(lapply(at$lik, t), paste0("lik", seq_len(q))))
  })
  c(list(d2 = rowSums(out$parts), parts = out$parts, scores = out$scores, logp = drop(out$logp), n_patterns = out$n_patterns),
    if (lik) list(lik = unname(out[paste0("lik", seq_len(q))])))
}

pf_lavaan <- function(fit, seed, ...) {
  set.seed(seed)
  d <- lavaan::lavPredict(fit, type = "resid", method = "ML", mdist = TRUE, ...)
  as.numeric(attr(d, "mdist")[[1L]])
}

# References --------------------------------------------------------------------------

# p-values against simulated values: share of `sim` that is at least as large (or, with lower = TRUE, at most as
# large) as `own`; differences below 1e-9 count as equal
pf_p <- function(own, sim, lower = FALSE) {
  sim <- sort(sim)
  as_extreme <- if (lower) findInterval(own + 1e-9, sim) else length(sim) - findInterval(own - 1e-9, sim, left.open = TRUE)
  (1 + as_extreme) / (1 + length(sim))
}

# The reference `scaled`: transform the distances so that chi-square would become standard normal (Wilson and
# Hilferty), and standardize them by their mean and variance among simulated persons with the same scores.
# Value: the standardized distances of the simulated persons and of the persons to be tested. Both are predicted in
# one call: predict() rounds the scores to a grid that depends on all rows, and persons with the same answers have
# to get the same value. With missing answers: df and df_sim, the degrees of freedom of every person, and linear and
# linear_sim, matrices whose columns enter the two models as linear terms.
pf_scaled <- function(d2_sim, scores_sim, d2, scores, df, k = 10L, df_sim = df, linear_sim = NULL, linear = NULL) {
  u    <- function(x, df) ((x / df)^(1 / 3) - (1 - 2 / (9 * df))) / sqrt(2 / (9 * df))
  name <- function(x, linear) {
    x <- stats::setNames(as.data.frame(x), paste0("s", seq_len(ncol(x))))
    if (is.null(linear)) x else cbind(x, stats::setNames(as.data.frame(linear), paste0("m", seq_len(ncol(linear)))))
  }
  rhs  <- paste(c(paste0("s(s", seq_len(ncol(scores)), ", k = ", k, ")"),
                  if (!is.null(linear)) paste0("m", seq_len(ncol(linear)))), collapse = " + ")
  sim  <- name(scores_sim, linear_sim)
  at   <- rbind(sim, name(scores, linear))
  sim$u     <- u(d2_sim, df_sim)
  mean_fit  <- mgcv::bam(stats::as.formula(paste("u ~", rhs)), data = sim, discrete = TRUE)
  sim$sq    <- stats::residuals(mean_fit)^2 + 1e-8
  var_fit   <- mgcv::bam(stats::as.formula(paste("sq ~", rhs)), data = sim, family = stats::Gamma("log"), discrete = TRUE)
  z <- as.numeric((c(sim$u, u(d2, df)) - stats::predict(mean_fit, at)) /
                    sqrt(stats::predict(var_fit, at, type = "response")))
  list(sim = z[seq_along(d2_sim)], own = z[-seq_along(d2_sim)])
}

# The reference `post`: R draws of the factor values of the persons `rows` from their posterior on the grid, given
# own = pf_distance(lik = TRUE). Several factors are drawn jointly: the common factor g first, then the factors, which
# are independent given g. Without a common factor (common = FALSE, three factors): the first factor, the second given
# the first, and the third given both. Value: R successive rows per person, one column per factor.
pf_draw <- function(own, rows, R, par, common = TRUE) {
  nodes  <- ncol(own$lik[[1L]])
  grid   <- pf_grid(nodes)
  lik    <- lapply(own$lik, function(l) t(l[rows, , drop = FALSE]))
  person <- rep(seq_along(rows), each = R)
  # One node for every element of `column`, with the probabilities in this column of `weights`
  pick <- function(weights, column) {
    below <- apply(weights, 2L, cumsum)
    below <- below / rep(below[nodes, ], each = nodes)
    u  <- stats::runif(length(column))
    at <- rep(1L, length(column))
    for (i in seq_len(nodes - 1L)) at <- at + (u > below[i, column])
    at
  }
  if (length(lik) == 1L) return(matrix(grid[pick(lik[[1L]] * stats::dnorm(grid), person)]))
  if (!common) {
    eta    <- as.matrix(expand.grid(grid, grid, grid))
    prior  <- matrix(exp(-0.5 * rowSums((eta %*% solve(par$Phi)) * eta)), nodes^2)     # factors 1 and 2 x factor 3
    two    <- array(prior %*% lik[[3L]], c(nodes, nodes, length(rows))) * rep(lik[[2L]], each = nodes)
    two    <- aperm(two, c(2L, 1L, 3L))                  # factor 2 x factor 1 x persons, the items of factor 1 left out
    first  <- pick(lik[[1L]] * colSums(two), person)
    second <- pick(matrix(two, nodes), (person - 1L) * nodes + first)
    weight <- t(prior[(second - 1L) * nodes + first, , drop = FALSE]) * lik[[3L]][, person, drop = FALSE]
    return(cbind(grid[first], grid[second], grid[pick(weight, seq_along(person))]))
  }
  link <- pf_links(par$Phi, grid)
  g    <- pick(stats::dnorm(grid) * Reduce(`*`, Map(crossprod, link, lik)), person)
  each <- rep(seq_along(rows), each = nodes)             # one column for every person and value of g
  mapply(function(l, w) {
    grid[pick(l[, each, drop = FALSE] * w[, rep(seq_len(nodes), length(rows)), drop = FALSE], (person - 1L) * nodes + g)]
  }, lik, link)
}

# Information of the items about their factor at the factor values eta (persons x factors): sum over the items of
# lambda^2 / theta * sum((difference of the normal densities at the thresholds)^2 / P), the expected information of the
# probit model for ordinal answers (sum(P'^2 / P)); lambda^2 / theta for a continuous item. Every item loads on one
# factor, so that the information matrix of a person is diagonal. there: persons x items, whether the item is answered
# (default: all are); only the answered items count.
pf_information <- function(eta, par, there = NULL) {
  info <- 0 * eta
  for (j in seq_along(par$lambda)) {
    s <- par$factor[j]
    share <- if (is.null(par$tau[[j]])) 1 else {
      cuts <- par$tau[[j]] - par$nu[j]
      f <- stats::dnorm(outer(-par$lambda[j] * eta[, s], c(-Inf, cuts, Inf), "+") / sqrt(par$theta[j]))
      rowSums((f[, -1L, drop = FALSE] - f[, -ncol(f), drop = FALSE])^2 /
                pf_category_prob(cuts, par$lambda[j], par$theta[j], eta[, s]))
    }
    if (!is.null(there)) share <- share * there[, j]
    info[, s] <- info[, s] + par$lambda[j]^2 / par$theta[j] * share
  }
  info
}

# The reference `ctad` (README.md, "References"; de la Torre & Deng, 2008, Eqs. 5-6 and step 4, p. 163, for one factor):
# with the information J and the covariance matrix Phi of the factors, the shrinkage of the scores s is undone,
# s* = (I + J(s)^-1 Phi^-1) s, and factor values are drawn from N(s*, (Phi^-1 + J(s*))^-1).
# Value: R successive rows per person.
pf_draw_ctad <- function(scores, R, par, there = NULL) {
  inverse <- solve(par$Phi)
  star    <- scores + scores %*% inverse / pf_information(scores, par, there)
  info    <- pf_information(star, par, there)
  q       <- ncol(scores)
  z       <- matrix(stats::rnorm(nrow(scores) * R * q), q)
  draws   <- lapply(seq_len(nrow(scores)), function(i) {   # U'U = precision, so U^-1 z has its inverse as covariance
    star[i, ] + backsolve(chol(inverse + diag(info[i, ], q)), z[, (i - 1L) * R + seq_len(R), drop = FALSE])
  })
  t(do.call(cbind, draws))
}

# Exact rates for six items -----------------------------------------------------------

# Probability of every answer pattern (rows of y) at every factor value
pf_pattern <- function(y, par, eta) {
  Reduce(`*`, lapply(seq_len(ncol(y)), function(j) {
    z <- outer(c(-Inf, par$tau[[j]], Inf), par$lambda[j] * eta, "-") / sqrt(par$theta[j])
    apply(stats::pnorm(z), 2L, diff)[y[, j], ]
  }))
}

# For every pattern the sum of `mass` over the patterns with at least this value; one column per factor value
pf_at_least <- function(value, mass) {
  mass <- as.matrix(mass)[order(-value), , drop = FALSE]
  apply(mass, 2L, cumsum)[findInterval(-value, sort(-value)), , drop = FALSE]
}

# All answer patterns of one factor with six items: their probabilities if the parameters `par` hold, and their
# p-values with every reference (without `near`, `post` and `ctad` if replicates = FALSE); `low`: the same for
# unusually small distances. `scaled` has 10 basis functions; with `k`, more versions are added (scaled_k5 for k = 5).
pf_exact <- function(par, replicates = TRUE, k = integer()) {
  y   <- as.matrix(expand.grid(rep(list(seq_len(length(par$tau[[1L]]) + 1L)), 6L)))
  colnames(y) <- paste0("y", 1:6)
  own <- pf_distance(y, par, nodes = 81L)
  d   <- round(own$d2, 9)                                # equal distances are ties
  s   <- own$scores[, 1L]
  eta     <- seq(-5.975, 5.975, by = 0.05)               # no value on the border of two groups
  prior   <- stats::dnorm(eta) / sum(stats::dnorm(eta))
  pattern <- pf_pattern(y, par, eta)                     # patterns x factor values
  mass    <- drop(pattern %*% prior)                     # share of the pattern in the population
  # scaled: the two models are fitted to 20000 persons, a systematic sample of the patterns sorted by score
  sorted <- order(s, d)
  drawn  <- sorted[findInterval((seq_len(20000L) - 0.5) / 20000, cumsum(mass[sorted])) + 1L]
  z <- lapply(c(scaled = 10L, stats::setNames(k, sprintf("scaled_k%d", k))), function(k) {
    round(pf_scaled(d[drawn], own$scores[drawn, , drop = FALSE], d, own$scores, 5, k = min(k, length(unique(s))))$own, 9)
  })
  p   <- c(list(chisq = stats::pchisq(d, 5, lower.tail = FALSE), pop = drop(pf_at_least(d, mass))),
           lapply(z, function(z) drop(pf_at_least(z, mass))))
  low <- list(chisq = stats::pchisq(d, 5), pop = drop(pf_at_least(-d, mass)), scaled = drop(pf_at_least(-z$scaled, mass)))
  tail <- NULL
  if (replicates) {
    tail  <- pf_at_least(d, pattern)                     # P(distance at least as large | factor value)
    small <- pf_at_least(-d, pattern)
    # near: the 2.5% of the population with the most similar scores (few patterns only: slow)
    if (nrow(y) < 1000L) p$near <- vapply(seq_along(d), function(i) {
      apart <- round(abs(s - s[i]), 9)
      close <- apart <= apart[order(apart)][which(cumsum(mass[order(apart)]) >= 0.025)[1L]]
      sum(mass[close & d >= d[i]]) / sum(mass[close])
    }, 0)
    posterior <- sweep(pattern, 2L, prior, "*") / mass
    p$post    <- rowSums(tail * posterior)
    low$post  <- rowSums(small * posterior)
    # ctad: the normal distribution of pf_draw_ctad() on the grid
    star   <- s * (1 + 1 / drop(pf_information(as.matrix(s), par)))
    sd     <- 1 / sqrt(1 + drop(pf_information(as.matrix(star), par)))
    around <- stats::dnorm(outer(star, eta, "-") / sd)
    p$ctad   <- rowSums(tail * around) / rowSums(around)
    low$ctad <- rowSums(small * around) / rowSums(around)
  }
  list(y = y, eta = eta, prior = prior, pattern = pattern, mass = mass, tail = tail, scores = s, low = low,
       p = p[intersect(c("chisq", "pop", "near", names(z), "post", "ctad"), names(p))])
}

# The largest values are flagged until exactly `level` of the weight is reached, so that the value on the border is
# flagged with a certain share only. pf_border() finds this value and share, pf_flag() applies them.
pf_border <- function(value, weight = rep(1, length(value)), level = 0.05) {
  sorted <- order(-value)
  at     <- value[sorted][which(cumsum(weight[sorted]) >= level * sum(weight) * (1 - 1e-12))[1L]]
  c(at = at, share = (level * sum(weight) - sum(weight[value > at])) / sum(weight[value == at]))
}
pf_flag <- function(value, border) (value > border[["at"]]) + border[["share"]] * (value == border[["at"]])

# 20 groups of the factor score, equally large as far as equal scores allow. `score`: one row per person or pattern
# with this weight. Value: the borders between the groups.
pf_score_borders <- function(score, weight = rep(1, length(score))) {
  score <- round(score, 9)
  value <- sort(unique(score))
  mass  <- as.numeric(rowsum(weight, score)) / sum(weight)
  group <- floor(20 * (cumsum(mass) - mass / 2))
  last  <- which(diff(group) > 0)
  (value[last] + value[last + 1L]) / 2
}

# The best possible test at .05: it flags the answers that are much more frequent among the persons to be found than
# among persons who follow the model. `ratio`, `score`, `weight`: log ratio of the two likelihoods, factor score and
# weight of persons or patterns that follow the model; own_ratio, own_score: those of the persons to be found. Value:
# share with which each of the latter is flagged. With `equal`, the rate is .05 in each of 20 groups of the
# factor score, so that the test cannot use an unusual score.
pf_best_flags <- function(ratio, score, own_ratio, own_score, weight = rep(1, length(ratio)), equal = FALSE) {
  ratio     <- round(ratio, 9)                           # equal ratios are ties
  own_ratio <- round(own_ratio, 9)
  borders   <- if (equal) pf_score_borders(score, weight)
  group     <- findInterval(score, borders)
  own_group <- findInterval(own_score, borders)
  out <- numeric(length(own_ratio))
  for (g in unique(own_group)) {
    i <- group == g
    out[own_group == g] <- pf_flag(own_ratio[own_group == g], pf_border(ratio[i], weight[i]))
  }
  out
}

# Share of persons found by the best possible test for the patterns of pf_exact(); `mass`: share of the patterns
# among the persons to be found
pf_best <- function(x, mass, equal = FALSE) {
  ratio <- log(mass / x$mass)
  sum(mass * pf_best_flags(ratio, x$scores, ratio, x$scores, x$mass, equal))
}
