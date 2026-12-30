# Parts 2 to 4 of the study of person fit (README.md): estimated parameters, missing answers, wrong assumptions.
# pf_sample() draws a dataset, pf_dataset() analyses it. Sourced after common.R and part1.R.

PF_LARGEST <- 0.3                                        # largest share of deviating persons in a cell
PF_ALL     <- 10L                                        # all p-values are stored of the first datasets of a cell
PF_ROUNDS  <- 10L                                        # the model is fitted again at most so many times
PF_CHANGE  <- 0.01                                       # ... until at most this share of the persons changes
PF_DATA_STEPS     <- c(persons = 1, missing = 2, style = 3, kinds = 20)               # steps of pf_data_seed()
PF_ANALYSIS_STEPS <- c(reference = 1, patterns = 2, post = 3, ctad = 4)               # steps of pf_seed()
PF_REASONS <- c("missing category", "fit error", "not converged", "improper solution", "analysis error")
PF_CORRECTIONS <- c("none", "holm", "BH")

# Data --------------------------------------------------------------------------------

# The wrong model: residual correlations of this size in three pairs of items (one factor), or a cross-loading of item 1
# on factor 2 and residual correlations in two pairs (three factors). All items keep a variance of 1.
pf_wrong_model <- function(par, size) {
  p <- length(par$lambda)
  q <- ncol(par$Phi)
  loadings <- matrix(0, p, q)
  loadings[cbind(seq_len(p), par$factor)] <- par$lambda
  if (q == 3L) loadings[1L, 2L] <- size
  theta <- diag(1 - diag(loadings %*% par$Phi %*% t(loadings)))
  for (pair in if (q == 3L) list(5:6, 9:10) else list(1:2, 5:6, 9:10)) {
    theta[pair[1L], pair[2L]] <- theta[pair[2L], pair[1L]] <- size * sqrt(prod(diag(theta)[pair]))
  }
  list(loadings = loadings, theta = theta)
}

# Probability of every answer (persons x items) to be missing. mar: items 1 and 2 are always answered, the others are
# missing depending on the category of item 1 (continuous: the interval between the thresholds of ord5)
pf_missing_prob <- function(y, missing, par) {
  if (missing != "mar") return(matrix(c(none = 0, mcar15 = 0.15, mcar30 = 0.3)[[missing]], nrow(y), ncol(y)))
  first <- if (is.null(par$tau[[1L]])) findInterval(y[, 1L], par$cuts[[1L]]) + 1 else y[, 1L]
  prob  <- matrix(c(0.1, 0.1, 0.25, 0.4, 0.4)[first], nrow(y), ncol(y))
  prob[, 1:2] <- 0
  prob
}

#' One dataset of a cell of parts 2 to 4
#'
#' All cells with the same model and N start from the same normal factor values and errors. The violations
#' transform them, so that they too are the same persons.
#'
#' @return List: `y`, the answers (NA: missing); `eta`, the true factor values; `away`, whether the person deviates from
#'   the model; `style`, in the cells in which everybody has a response style, its strength in SDs.
pf_sample <- function(cell, dataset) {
  par <- pf_population(cell$model, cell$type)
  # The answers are those of an ordinal scale also if the model is fitted as if they were continuous
  answers <- pf_population(cell$model, if (grepl("_as_cont$", cell$violation)) sub("_as_cont$", "", cell$violation) else
    cell$type)
  n    <- cell$N
  p    <- length(par$lambda)
  draw <- function(step) set.seed(pf_data_seed(cell, dataset, step))
  each <- function(x) rep(x, each = n)                   # one value per item for all persons
  draw(PF_DATA_STEPS[["persons"]])
  eta   <- pf_traits(n, par)
  z     <- pf_latent(eta, par)
  style <- NULL

  if (cell$violation %in% c("t5", "skew_errors", "skew_factors", "wrong_model")) {
    error  <- (z - each(par$lambda) * eta[, par$factor]) / each(sqrt(par$theta))
    # By the quantiles: a normal value becomes the value of the other distribution with the same probability below it
    skewed <- function(x) (stats::qchisq(stats::pnorm(x), 4) - 4) / sqrt(8)
    error  <- switch(cell$violation, t5 = stats::qt(stats::pnorm(error), 5) * sqrt(3 / 5),
                     skew_errors = skewed(error), error)
    if (cell$violation == "skew_factors") eta <- skewed(eta)
    if (cell$violation == "wrong_model") {
      wrong <- pf_wrong_model(par, 0.3)
      z[]   <- eta %*% t(wrong$loadings) + error %*% chol(wrong$theta)
    } else {
      z[]   <- each(par$lambda) * eta[, par$factor] + each(sqrt(par$theta)) * error
    }
  }
  if (cell$violation %in% c("all_extreme", "all_agree_rev")) {
    draw(PF_DATA_STEPS[["style"]])
    style <- stats::rnorm(n)
  }
  if (cell$violation == "all_agree_rev") z <- z + 0.2 * style * each(rep_len(c(1, -1), p))
  y <- pf_categories(z, answers)
  if (cell$violation == "all_extreme") {
    # Instead of the thresholds, which would be pulled towards their mean m by exp(-.4 style), the latent responses are
    # stretched around m by exp(.4 style): the categories are the same
    m      <- each(vapply(par$cuts, mean, 0))
    z      <- m + (z - m) * exp(0.4 * style)
    y      <- pf_categories(z, par)
    within <- matrix(stats::runif(n * p), n)
    for (j in which(lengths(par$tau) == 0L)) {
      y[, j] <- pf_within(findInterval(z[, j], par$cuts[[j]]) + 1, within[, j], par$cuts[[j]])
    }
  }

  away <- seq_len(n) <= round(cell$share * n)
  if (any(away)) {                                       # drawn for the largest share: a smaller one is a part of it
    draw(PF_DATA_STEPS[["kinds"]] + match(cell$kind, PF_KINDS))
    y[away, ] <- pf_depart(z[seq_len(round(PF_LARGEST * n)), ], cell$kind, par)[which(away), ]
  }
  if (cell$missing != "none") {
    draw(PF_DATA_STEPS[["missing"]])
    y[matrix(stats::runif(n * p), n) < pf_missing_prob(y, cell$missing, par)] <- NA
  }
  list(y = y, eta = eta, away = away, style = style)
}

# Fit ---------------------------------------------------------------------------------

# Estimates of the model in the form of pf_population(), or why there are none: list(est) or list(reason, message)
pf_checked_fit <- function(y, par) {
  lost <- function(reason, message = NA_character_) list(reason = reason, message = message)
  cont <- vapply(par$tau, is.null, NA)
  seen <- vapply(which(!cont), function(j) length(unique(y[!is.na(y[, j]), j])) == length(par$tau[[j]]) + 1L, NA)
  if (!all(seen)) return(lost("missing category", toString(colnames(y)[!cont][!seen])))
  fit <- tryCatch(if (!anyNA(y)) pf_fit(y, par) else pf_fit(y, par, missing = if (all(cont)) "ml" else "pairwise"),
                  error = identity)
  if (inherits(fit, "error")) return(lost("fit error", conditionMessage(fit)))
  if (!lavaan::lavInspect(fit, "converged")) return(lost("not converged"))
  est   <- pf_estimates(fit, par)
  least <- c(theta = min(est$theta), Phi = min(eigen(est$Phi, symmetric = TRUE, only.values = TRUE)$values))
  if (anyNA(least) || any(least <= c(0, 1e-10))) {
    return(lost("improper solution", sprintf("smallest residual variance %.3f, smallest eigenvalue of the factors %.3f",
                                             least[1L], least[2L])))
  }
  list(est = est)
}

# p-values of all persons -------------------------------------------------------------

# Number of answered items of every factor (persons x factors)
pf_answered <- function(y, par) (!is.na(y)) %*% outer(par$factor, seq_len(ncol(par$Phi)), "==")

# SD of the mean of a person's factor scores if the model holds. Continuous items only: the covariance matrix of the
# posterior means is Phi - (Phi^-1 + D)^-1, where D holds the information of the answered items about every factor.
pf_score_sd <- function(y, est) {
  q     <- ncol(est$Phi)
  info  <- (!is.na(y)) %*% (outer(est$factor, seq_len(q), "==") * est$lambda^2 / est$theta)
  key   <- do.call(paste, as.data.frame(info))
  value <- vapply(which(!duplicated(key)), function(i) {
    sum(est$Phi - solve(solve(est$Phi) + diag(info[i, ], q))) / q^2
  }, 0)
  sqrt(mean(value[match(key, unique(key))]))
}

#' Test all persons, given the estimates of the model
#'
#' @param y Answers.
#' @param est Estimates, as from pf_estimates().
#' @param seeds Named by the steps of PF_ANALYSIS_STEPS; not needed for `chisq` alone.
#' @param references Some of `chisq`, `pop`, `scaled`, `post`, `ctad`.
#' @param parts Several factors and complete answers: also the tests of pf_statistics() with one distance per factor?
#' @param n_sim,replicates Numbers of simulated persons (`pop`, `scaled`) and of replicates per person (`post`, `ctad`).
#' @return List: `p` and `low` (share of distances that are at most as small; NA for the tests with parts), persons x
#'   tests, named "<reference> <statistic> <distance>", where the distance is "answered" or, for ordinal items with
#'   missing answers, also "all" (over all items, as lavaan); `scores` and `score_sd`, the SD of their mean if the model
#'   holds (without simulated persons for continuous items only, else NA); `how`, the grid; `mgcv`, one row per call of
#'   pf_scaled(): purpose and first warning (NA: none); `sec`, seconds by step.
pf_test <- function(y, est, seeds, references, parts = FALSE, n_sim = PF_REFERENCE, replicates = PF_REPLICATES) {
  n    <- nrow(y)
  q    <- ncol(est$Phi)
  cont <- all(vapply(est$tau, is.null, NA))
  gaps <- anyNA(y)
  stopifnot(!parts || (q > 1L && !gaps))
  how     <- pf_integration(est)
  missing <- c(answered = "observed", if (gaps && !cont) c(all = "all"))
  sec  <- numeric()
  last <- proc.time()[["elapsed"]]
  lap  <- function(step) {
    now <- proc.time()[["elapsed"]]
    sec[[step]] <<- now - last
    last <<- now
  }
  items <- tabulate(est$factor, q)
  distances <- function(y) {
    answered <- pf_answered(y, est)
    lapply(missing, function(m) {
      d <- do.call(pf_distance, c(list(y, est, missing = m), how[c("nodes", "common", "batch")]))
      d$d <- if (parts) cbind(d$d2, d$parts) else as.matrix(d$d2)
      # Items minus factors; for the distance over the answered items only these and the factors that they belong to
      d$df   <- if (m == "all") rep(sum(items) - q, nrow(y)) else rowSums(answered) - rowSums(answered > 0)
      d$gone <- rep(items, each = nrow(y)) - answered    # missing answers per factor
      d
    })
  }
  P <- Low <- matrix(0, n, 0L)
  add <- function(reference, distance, p, low) {
    # Without a degree of freedom the distance is 0 whatever the answers are
    none <- own[[distance]]$df == 0
    p[none, ] <- 1
    low[none] <- 1
    p <- pf_statistics(reference, p[, 1L], p[, -1L, drop = FALSE])
    colnames(p) <- paste(colnames(p), distance)
    P   <<- cbind(P, p)
    Low <<- cbind(Low, cbind(low, matrix(NA_real_, n, ncol(p) - 1L)))
  }
  by_column <- function(x, fun) matrix(vapply(seq_len(ncol(x)), fun, numeric(n)), n)

  own <- distances(y)
  lap("distance")
  part_df <- items - 1
  if ("chisq" %in% references) for (d in names(own)) {
    df <- cbind(own[[d]]$df, if (parts) matrix(part_df, n, q, byrow = TRUE))
    add("chisq", d, stats::pchisq(own[[d]]$d, df, lower.tail = FALSE), stats::pchisq(own[[d]]$d2, df[, 1L]))
  }

  mgcv     <- NULL
  score_sd <- if (cont) pf_score_sd(y, est) else NA_real_
  if (any(c("pop", "scaled") %in% references)) {
    set.seed(seeds[["reference"]])
    sim_y <- pf_answers(pf_traits(n_sim, est), est)
    if (gaps) {
      set.seed(seeds[["patterns"]])
      sim_y[is.na(y)[sample.int(n, n_sim, replace = TRUE), ]] <- NA
    }
    sim <- distances(sim_y)
    score_sd <- stats::sd(rowMeans(sim[[1L]]$scores))
    lap("simulated")
    if ("pop" %in% references) for (d in names(own)) {
      add("pop", d, by_column(own[[d]]$d, function(i) pf_p(own[[d]]$d[, i], sim[[d]]$d[, i])),
          pf_p(own[[d]]$d2, sim[[d]]$d2, lower = TRUE))
    }
    if ("scaled" %in% references) for (d in names(own)) {
      a <- own[[d]]
      b <- sim[[d]]
      use   <- which(a$df > 0)
      used  <- which(b$df > 0)
      vary  <- if (gaps) which(apply(b$gone[used, , drop = FALSE], 2L, function(x) min(x) < max(x)))
      lines <- function(x, rows) if (length(vary)) x$gone[rows, vary, drop = FALSE]
      z <- lapply(seq_len(ncol(a$d)), function(i) {
        warned <- NA_character_
        z <- withCallingHandlers(
          pf_scaled(b$d[used, i], b$scores[used, , drop = FALSE], a$d[use, i], a$scores[use, , drop = FALSE],
                    df = if (i > 1L) part_df[i - 1L] else a$df[use],
                    df_sim = if (i > 1L) part_df[i - 1L] else b$df[used],
                    linear_sim = lines(b, used), linear = lines(a, use)),
          warning = function(w) {
            if (is.na(warned)) warned <<- conditionMessage(w)
            invokeRestart("muffleWarning")
          })
        mgcv <<- rbind(mgcv, data.frame(purpose = if (i > 1L) "parts" else paste("overall", d), warning = warned))
        z
      })
      fill <- function(p) replace(rep(1, n), use, p)
      add("scaled", d, by_column(a$d, function(i) fill(pf_p(z[[i]]$own, z[[i]]$sim))),
          fill(pf_p(z[[1L]]$own, z[[1L]]$sim, lower = TRUE)))
      if (d == names(own)[length(own)]) lap("scaled")
    }
  }
  slow <- intersect(c("post", "ctad"), references)
  if (length(slow)) {
    again <- pf_replicated(y, est, seeds[slow], replicates, unname(missing), how)
    for (reference in slow) {
      x <- again[[reference]]
      for (i in seq_along(own)) {
        add(reference, names(own)[i], cbind(x$overall[, i], if (parts) x$parts), x$low[, i])
      }
      sec[[reference]] <- x$sec
    }
  }
  colnames(Low) <- colnames(P)
  list(p = P, low = Low, scores = own[[1L]]$scores, score_sd = score_sd, how = how, mgcv = mgcv, sec = sec)
}

# Fitting again -----------------------------------------------------------------------

# Mean and root mean square of the errors of the loadings
pf_bias <- function(est, par) c(mean = mean(est$lambda - par$lambda), rms = sqrt(mean((est$lambda - par$lambda)^2)))

# Fit the model again without the flagged persons, test all persons again, and so on (README.md, "Part 2").
# start: p-values of the first analysis (one reference); flagged(p): who is removed; test(est): list(p, ...).
# Value: `est` and `tested` of the last round, `refits`, `removed` (number of persons without whom the last model was
# fitted), `changed` (share of persons in the last round); without the first two if nobody is removed at first (refits =
# 0) or if the model cannot be fitted again (`reason` and `message`, else NA).
pf_refit <- function(y, par, start, flagged, test) {
  out <- list(refits = 0L, removed = 0L, changed = 0, reason = NA_character_, message = NA_character_)
  removed <- flagged(start)
  if (!any(removed)) return(out)
  repeat {
    out$refits  <- out$refits + 1L
    out$removed <- sum(removed)
    fit <- pf_checked_fit(y[!removed, , drop = FALSE], par)
    if (is.null(fit$est)) return(utils::modifyList(out, fit))
    tested <- tryCatch(test(fit$est), error = identity)
    if (inherits(tested, "error")) {
      return(utils::modifyList(out, list(reason = "analysis error", message = conditionMessage(tested))))
    }
    now         <- flagged(tested$p[, 1L])
    out$changed <- mean(now != removed)
    if (out$changed <= PF_CHANGE + 1e-12 || out$refits == PF_ROUNDS) {
      return(c(out, list(est = fit$est, tested = tested)))
    }
    removed <- now
  }
}

PF_VERSIONS <- list(p01 = function(p) p <= 0.01, bh = function(p) stats::p.adjust(p, "BH") <= 0.05)

# Both versions of fitting again for all references. first: value of pf_test() for the whole sample with the estimates
# est; `chisq` (continuous items), `pop` and `scaled` have rounds of their own, `post` and `ctad` get the estimates of
# the last round of `pop`. All rounds have the seeds of the first analysis. Value: `p`, `low` as in pf_test(), with the
# version added to the names of the tests (none for a version that failed); `refit`, one row per version and reference
# with rounds of its own; `mgcv`.
pf_refit_all <- function(y, par, est, first, seeds, n_sim, replicates) {
  cont <- all(vapply(par$tau, is.null, NA))
  P <- Low <- matrix(0, nrow(y), 0L)
  rows <- mgcv <- NULL
  keep <- function(tested, reference, version) {         # tested: value of pf_test(), or `first` without a refit
    name <- paste(reference, "overall answered")
    for (what in c("p", "low")) {
      x <- tested[[what]][, name, drop = FALSE]
      colnames(x) <- paste(name, version)
      if (what == "p") P <<- cbind(P, x) else Low <<- cbind(Low, x)
    }
  }
  for (version in names(PF_VERSIONS)) for (reference in if (cont) "chisq" else c("pop", "scaled")) {
    test <- function(est, references) {
      tested <- pf_test(y, est, seeds, references, n_sim = n_sim, replicates = replicates)
      mgcv <<- rbind(mgcv, tested$mgcv)
      tested
    }
    last <- pf_refit(y, par, first$p[, paste(reference, "overall answered")], PF_VERSIONS[[version]],
                     function(est) test(est, reference))
    slow <- NULL
    if (is.na(last$reason)) {
      if (last$refits == 0L) last[c("est", "tested")] <- list(est, first)
      keep(last$tested, reference, version)
      if (reference == "pop") {
        slow <- if (last$refits == 0L) first else test(last$est, c("post", "ctad"))
        for (r in c("post", "ctad")) keep(slow, r, version)
      }
    }
    bias <- if (is.na(last$reason)) pf_bias(last$est, par) else c(mean = NA, rms = NA)
    how  <- if (is.na(last$reason)) last$tested$how else list(nodes = NA, common = NA, needed = NA)
    rows <- rbind(rows, data.frame(version = version, reference = reference,
                                   last[c("refits", "removed", "changed", "reason", "message")],
                                   bias = bias[["mean"]], rms = bias[["rms"]], how[c("nodes", "common", "needed")]))
  }
  if (!is.null(mgcv)) mgcv$purpose <- "refit"
  list(p = P, low = Low, refit = rows, mgcv = mgcv)
}

# Tables ------------------------------------------------------------------------------

#' Counts of persons
#'
#' @param p,low Persons x tests.
#' @param away Whether the person deviates from the model.
#' @param groups Named list of whole numbers per person; `size`: how many groups there are.
#' @return List: `n` (group x status), `count` (group x status x test x flag; flags `p05`, `p01` and `low`), `bins`
#'   (p-values in steps of .001 x status x test), `corrected` (test x correction x `found`, `wrong`: flagged deviating
#'   and other persons). `bins` and `corrected` for the statistic `overall` only.
pf_counts <- function(p, low, away, groups, size) {
  status <- c("follows", "deviates")
  slots  <- unlist(Map(function(name, k) paste(name, seq_len(k)), names(groups), size[names(groups)]),
                   use.names = FALSE)
  member <- do.call(cbind, Map(pf_member, groups, size[names(groups)]))
  member <- cbind(member * !away, member * away)
  whole  <- function(x, names) array(as.integer(round(x)), if (is.null(dim(x))) lengths(names) else dim(x), names)
  flags  <- pf_flags(p, low)
  count  <- vapply(flags, function(f) crossprod(member, f), matrix(0, ncol(member), ncol(p)))
  dim(count) <- c(length(slots), 2L, ncol(p), length(flags))
  overall <- grep(" overall ", colnames(p), fixed = TRUE, value = TRUE)
  # A p-value close to 0 belongs to the first step; tabulate() would drop a 0
  bins <- vapply(overall, function(t) vapply(c(FALSE, TRUE), function(a) {
    tabulate(pmax(ceiling(p[away == a, t] * 1000 - 1e-9), 1), 1000L)
  }, numeric(1000L)), matrix(0, 1000L, 2L))
  corrected <- vapply(PF_CORRECTIONS, function(correction) t(vapply(overall, function(t) {
    flagged <- stats::p.adjust(p[, t], correction) <= 0.05
    c(found = sum(flagged & away), wrong = sum(flagged & !away))
  }, numeric(2L))), matrix(0, length(overall), 2L))
  list(n = whole(colSums(member), list(group = slots, status = status)),
       count = whole(count, list(group = slots, status = status, test = colnames(p), flag = names(flags))),
       bins = whole(bins, list(NULL, status = status, test = overall)),
       corrected = whole(aperm(corrected, c(1L, 3L, 2L)),
                         list(test = overall, correction = PF_CORRECTIONS, persons = c("found", "wrong"))))
}

# Datasets ----------------------------------------------------------------------------

#' One dataset of a cell of parts 2 to 4
#'
#' @param cell One row of pf_cells().
#' @param dataset Number of the dataset.
#' @param n_sim,replicates Simulated persons of `pop` and `scaled`, replicates per person of `post` and `ctad`.
#' @param data,est For check.R: another dataset; estimates in the form of pf_population() that replace those of the fit.
#' @return List: `block`, number of the dataset; `status` ("ok" or "not analysed"), `reason` (one of PF_REASONS),
#'   `message`. If it was analysed: `n`, `count`, `bins`, `corrected` (pf_counts(); tests are named "<reference>
#'   <statistic> <distance> <version of fitting again, or none>"); `empty`, number of persons without any item of a
#'   factor; `bias` (pf_bias(); NA if the items have another scale than in the population); `grid` (`nodes`, `needed`,
#'   `common`); `refit` (pf_refit_all()); `mgcv`, calls of pf_scaled() by purpose, with the number of those with a
#'   warning and the first one; for the first PF_ALL datasets `est` and `p` (p-values of all persons in millionths).
#'   Always: `sec`, seconds by step.
pf_dataset <- function(cell, dataset, n_sim = PF_REFERENCE, replicates = PF_REPLICATES, data = NULL, est = NULL) {
  started <- proc.time()[["elapsed"]]
  since   <- function() {
    now <- proc.time()[["elapsed"]]
    out <- now - started
    started <<- now
    out
  }
  if (is.null(data)) data <- pf_sample(cell, dataset)
  par <- pf_population(cell$model, cell$type)
  sec <- c(data = since())
  fit <- if (is.null(est)) pf_checked_fit(data$y, par) else list(est = est)
  sec[["fit"]] <- since()
  out <- list(block = as.integer(dataset), status = "not analysed", reason = NA_character_, message = NA_character_)
  if (is.null(fit$est)) return(c(utils::modifyList(out, fit), list(sec = sec)))
  result <- tryCatch(pf_analyse(cell, dataset, data, par, fit$est, n_sim, replicates), error = identity)
  if (inherits(result, "error")) {
    out$reason  <- "analysis error"
    out$message <- conditionMessage(result)
    return(c(out, list(sec = c(sec, analysis = since()))))
  }
  out$status <- "ok"
  sec <- c(sec, result$sec, tables = since() - sum(result$sec))
  c(out, result[names(result) != "sec"], list(sec = sec))
}

pf_analyse <- function(cell, dataset, data, par, est, n_sim, replicates) {
  y <- data$y
  q <- ncol(par$Phi)
  seeds <- vapply(PF_ANALYSIS_STEPS, function(step) pf_seed(cell, dataset, step), 0L)
  first <- pf_test(y, est, seeds, if (cell$type == "cont") "chisq" else c("chisq", "pop", "scaled", "post", "ctad"),
                   parts = cell$part == 2L && q > 1L, n_sim, replicates)
  sec   <- first$sec
  again <- NULL
  if (cell$refit) {
    started <- proc.time()[["elapsed"]]
    again   <- pf_refit_all(y, par, est, first, seeds, n_sim, replicates)
    sec[["refit"]] <- proc.time()[["elapsed"]] - started
  }
  p   <- first$p
  low <- first$low
  colnames(p) <- colnames(low) <- paste(colnames(p), "none")
  p   <- cbind(p, again$p)
  low <- cbind(low, again$low)

  eta     <- data$eta
  by_size <- c(all = 1L, trait = 6L, distance = 4L, score = 6L, missing = 3L, style = 5L)
  groups  <- list(
    all = rep(1L, nrow(y)), trait = pf_trait_group(eta, par),
    distance = if (q > 1L) findInterval(rowSums((eta %*% solve(par$Phi)) * eta),
                                        stats::qchisq(c(0.5, 0.8, 0.95), q)) + 1L,
    score = findInterval(rowMeans(first$scores) / first$score_sd, PF_BORDERS) + 1L,
    missing = if (cell$missing != "none") findInterval(rowSums(is.na(y)), c(1, 3)) + 1L,
    style = if (!is.null(data$style)) findInterval(data$style, c(-1.5, -0.5, 0.5, 1.5)) + 1L
  )
  mgcv <- rbind(first$mgcv, again$mgcv)
  if (!is.null(mgcv)) mgcv <- do.call(rbind, lapply(unname(split(mgcv, mgcv$purpose)), function(x) {
    data.frame(purpose = x$purpose[1L], calls = nrow(x), warned = sum(!is.na(x$warning)),
               message = x$warning[order(is.na(x$warning))[1L]])
  }))
  c(pf_counts(p, low, data$away, groups[lengths(groups) > 0L], by_size),
    list(empty = sum(rowSums(pf_answered(y, par) == 0) > 0),
         bias = if (grepl("_as_cont$", cell$violation)) c(mean = NA, rms = NA) else pf_bias(est, par),
         grid = first$how[c("nodes", "needed", "common")], refit = again$refit, mgcv = mgcv),
    if (dataset <= PF_ALL) list(est = est[c("lambda", "theta", "nu", "tau", "Phi")],
                                p = array(as.integer(round(1e6 * p)), dim(p), list(NULL, colnames(p)))),
    list(sec = sec))
}
