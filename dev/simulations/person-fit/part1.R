# Part 1 of the study of person fit (README.md): known parameters. pf_block() computes one block of a cell by
# simulation, pf_exact_cell() the same tables without simulation for six ordinal items. Sourced after common.R.

PF_REFERENCE  <- 20000L                                  # simulated persons of `pop` and `scaled` in a block
PF_PERSONS    <- 1000L                                   # persons per group of factor values and per kind in a block
PF_REPLICATES <- 500L                                    # replicates per person of `post` and `ctad`
# `few`: how many of the 1000 persons get `post` and `ctad`, the slow references. In the study all of them, so that all
# references judge the same persons with the same precision. The environment variable is for check.R and trials; every
# chunk records the number.
PF_FEW        <- pf_env_int("SIM_FEW", 1000L)
PF_TOGETHER   <- 100L                                    # persons whose replicates are in memory at the same time; part
                                                         # of the results, because it orders the random numbers
PF_FEW_KINDS  <- c("random", "half", "one_factor", "extreme", "agree_rev")            # kinds with `post` and `ctad`
PF_STEPS      <- c(reference = 1, level = 2, base = 3, post = 4, ctad = 5, kinds = 20)     # steps of pf_seed()

# Persons and answers -----------------------------------------------------------------

# Factor values of n persons in each group of the standardized mean m of the factor values. They are drawn from
# N(0, Phi), then all factors of a person are shifted by the same amount, so that m becomes a draw from N(0, 1)
# truncated to the group. With equal correlations the deviations from the mean are independent of the mean, so that
# the persons of a group have the distribution of the population within the group.
pf_level_traits <- function(n, par) {
  group  <- rep(seq_along(PF_SHARES), each = n)
  eta    <- pf_traits(length(group), par)
  below  <- stats::pnorm(c(-Inf, PF_BORDERS, Inf))
  target <- stats::qnorm(below[group] + stats::runif(length(group)) * PF_SHARES[group])
  eta + (target - pf_mean_trait(eta, par)) * sqrt(mean(par$Phi))
}

# Probabilities of the categories (columns) given the factor values eta (rows) if a person departs from the model as in
# `how` = pf_kind(), one matrix per item; not for the kinds with one category for all items
pf_kind_tables <- function(how, par, eta) {
  k <- ncol(how$prob)
  lapply(seq_along(par$lambda), function(j) {
    P <- if (!is.na(how$prob[j, 1L])) matrix(how$prob[j, ], length(eta), k, byrow = TRUE) else {
      pf_category_prob(how$cuts[[j]] - how$shift[j], par$lambda[j], par$theta[j], eta)
    }
    if (how$flip[j]) P[, k:1] else P
  })
}

# Log likelihood of the answers of persons of this kind, integrated over the factors. It follows from pf_depart():
#   - an item whose category the kind decides: probability of the category given the factor; for a continuous item
#     times the normal density of the value divided by the normal probability of its category;
#   - a continuous item that is shifted or left alone: normal density of the value without the shift;
#   - one category for all items: 1 / K if the answers have this form, else 0.
pf_kind_loglik <- function(y, kind, par) {
  how    <- pf_kind(kind, par)
  k      <- ncol(how$prob)
  grid   <- pf_grid(pf_nodes(par))
  cont   <- vapply(par$tau, is.null, NA)
  tables <- if (!how$constant) lapply(pf_kind_tables(how, par, grid), log)
  out <- pf_by_pattern(y, cont, 10000L, function(y) {
    n     <- nrow(y)
    extra <- numeric(n)
    for (j in which(cont & how$redraw)) {
      code   <- findInterval(y[, j], par$cuts[[j]]) + 1
      extra  <- extra + stats::dnorm(y[, j], log = TRUE) - log(diff(stats::pnorm(c(-Inf, par$cuts[[j]], Inf))))[code]
      y[, j] <- code
    }
    if (how$constant) {
      y[, how$flip] <- k + 1 - y[, how$flip]
      return(list(l = as.matrix(extra + log(rowSums(y == y[, 1L]) == ncol(y)) - log(k))))
    }
    loglik <- lapply(seq_len(ncol(par$Phi)), function(s) {
      items <- which(par$factor == s & (!cont | how$redraw))
      l     <- if (length(items)) pf_lookup(y[, items, drop = FALSE], tables[items]) else matrix(0, length(grid), n)
      items <- which(par$factor == s & cont & !how$redraw)
      if (length(items)) {
        x <- y[, items, drop = FALSE] - rep(how$shift[items], each = n)
        l <- l + pf_quadratic(x, par$lambda[items], par$theta[items], grid)$loglik
      }
      l
    })
    list(l = as.matrix(extra + pf_integrate(loglik, par$Phi, grid, common = TRUE)$logp))
  })
  drop(out$l)
}

# Benchmark l_z: log likelihood of the answers at the scores of the person, standardized by its expectation and
# variance at these scores (Sinharay, 2016a, Eqs. 16, 20, 21 and 24, pp. 995-996). Every item is taken at the score of
# its own factor, and the expectations and variances are summed over all items (Drasgow et al., 1991, Eq. 12, p. 174).
# Continuous item: the log density is -log(2 pi theta) / 2 - e^2 / 2 with a standard normal e, so that its expectation
# is -log(2 pi theta) / 2 - 1/2 and its variance 1/2. Small values are unusual.
pf_lz <- function(y, scores, par) {
  above <- variance <- 0
  for (j in seq_len(ncol(y))) {
    eta <- scores[, par$factor[j]]
    if (is.null(par$tau[[j]])) {
      e2 <- (y[, j] - par$lambda[j] * eta)^2 / par$theta[j]
      above    <- above + (1 - e2) / 2
      variance <- variance + 1 / 2
    } else {
      P <- pf_category_prob(par$tau[[j]], par$lambda[j], par$theta[j], eta)
      expected <- rowSums(P * log(P))
      above    <- above + log(P[cbind(seq_along(eta), y[, j])]) - expected
      variance <- variance + rowSums(P * log(P)^2) - expected^2
    }
  }
  above / sqrt(variance)
}

# p-values ----------------------------------------------------------------------------

# One column per test, named "<reference> <statistic>": the overall test and, for several factors, the smallest p-value
# of the parts and that of the parts and the overall test together, corrected for their number m within the person.
# With the ordered p-values p_(i), this is min(p_(i) m / i) for Benjamini-Hochberg and m p_(1) for Holm.
pf_statistics <- function(reference, overall, parts) {
  smallest <- function(p) {
    m <- ncol(p)
    p <- matrix(p[order(row(p), p)], ncol = m, byrow = TRUE)
    cbind(do.call(pmin, lapply(seq_len(m), function(i) p[, i] * m / i)), pmin(1, m * p[, 1L]))
  }
  out <- cbind(overall, if (ncol(parts) > 1L) cbind(smallest(parts), smallest(cbind(overall, parts))))
  colnames(out) <- paste(reference, c("overall", "parts_bh", "parts_holm", "all_bh", "all_holm")[seq_len(ncol(out))])
  out
}

# p-values of the references `post` and `ctad` for the persons with the answers y. `seeds`: named by reference; R:
# replicates per person; missing: one or both distances of pf_distance(), for the same replicates, which get the
# missing items of the person; how: nodes, common and batch of pf_distance(). `ctad` is not defined for persons without
# information about one of the factors; they get the p-values of `post`, which has to be the first reference then.
# Value: per reference `overall` and `low` (small distances), one column per distance, and `parts` of the first
# distance; `sec`: seconds.
pf_replicated <- function(y, par, seeds, R = PF_REPLICATES, missing = "observed",
                          how = list(nodes = pf_nodes(par), common = TRUE)) {
  distances <- function(y, lik = FALSE) lapply(missing, function(m) {
    do.call(pf_distance, c(list(y, par, missing = m, lik = lik && m == missing[1L]), how[names(how) != "needed"]))
  })
  at_least <- function(sim, own) (1 + colSums(matrix(sim, R) >= rep(own - 1e-9, each = R))) / (1 + R)
  own   <- distances(y, lik = TRUE)
  there <- if (anyNA(y)) !is.na(y)
  undefined <- rowSums(pf_information(own[[1L]]$scores, par, there) == 0) > 0
  out <- list()
  for (reference in names(seeds)) {
    started <- proc.time()[["elapsed"]]
    set.seed(seeds[[reference]])
    rows <- if (reference == "post") seq_len(nrow(y)) else which(!undefined)
    p <- lapply(split(rows, (seq_along(rows) - 1L) %/% PF_TOGETHER), function(i) {
      eta <- if (reference == "post") pf_draw(own[[1L]], i, R, par, how$common) else {
        pf_draw_ctad(own[[1L]]$scores[i, , drop = FALSE], R, par, there[i, , drop = FALSE])
      }
      sim <- pf_answers(eta, par)
      if (!is.null(there)) sim[!there[rep(i, each = R), ]] <- NA
      sim <- distances(sim)
      over <- function(p_of) matrix(unlist(Map(p_of, sim, own)), length(i))            # persons x distances
      list(overall = over(function(sim, own) at_least(sim$d2, own$d2[i])),
           low = over(function(sim, own) at_least(-sim$d2, -own$d2[i])),
           parts = matrix(at_least(sim[[1L]]$parts, own[[1L]]$parts[i, ]), length(i)))
    })
    p <- do.call(Map, c(list(f = rbind), unname(p)))
    if (length(rows) < nrow(y)) p <- Map(function(all, some) {
      all[rows, ] <- some
      all
    }, out$post[names(p)], p)
    out[[reference]] <- c(p, sec = proc.time()[["elapsed"]] - started)
  }
  out
}

# Tables ------------------------------------------------------------------------------

# Sums of the flags by group and test. weight: units x groups; units are persons, or answer patterns weighted by their
# share of the population. groups: data frame that names the columns of `weight`. flags: list of matrices units x tests
# (0 to 1, NA if a test was not computed) for the columns of the table. Value: one row per test and group that is not
# empty, with `n` and the sums.
pf_tabulate <- function(weight, groups, flags) {
  add <- function(x) {
    none <- colSums(!is.na(x)) == 0
    x[is.na(x)] <- 0
    x <- crossprod(weight, x)
    x[, none] <- NA
    as.vector(x)
  }
  tests <- do.call(rbind, strsplit(colnames(flags[[1L]]), " "))
  row   <- rep(seq_len(nrow(tests)), each = ncol(weight))
  out   <- data.frame(reference = tests[row, 1L], statistic = tests[row, 2L],
                      groups[rep(seq_len(ncol(weight)), nrow(tests)), , drop = FALSE],
                      n = as.vector(crossprod(weight, !is.na(flags[[1L]]))), lapply(flags, add))
  out <- out[out$n > 0, ]
  rownames(out) <- NULL
  out
}

# Units x levels of the group: 1 if the unit belongs to it
pf_member <- function(group, levels) outer(group, seq_len(levels), "==") + 0

# Table `level`: by the six groups of factor values (columns of `weight`) and, within them, by nothing, by the squared
# distance of the factor values (four groups; several factors only) and by the estimated score (six groups)
pf_level_table <- function(weight, distance, score, flags) {
  by <- list(all = rep(1L, nrow(weight)), distance = distance, score = score)
  do.call(rbind, lapply(names(by)[lengths(by) > 0L], function(name) {
    size  <- c(all = 1L, distance = 4L, score = 6L)[[name]]
    cells <- expand.grid(group = seq_len(ncol(weight)), sub = seq_len(size), KEEP.OUT.ATTRS = FALSE)
    both  <- weight[, cells$group, drop = FALSE] * pf_member(by[[name]], size)[, cells$sub, drop = FALSE]
    pf_tabulate(both, cbind(by = name, cells), flags)
  }))
}

pf_flags <- function(p, low) list(p05 = p <= 0.05, p01 = p <= 0.01, low = low <= 0.05)

# Share with which each p-value in own_p is flagged at the cut-off at which exactly .05 of the persons with the
# p-values p and the weights `weight` are flagged; one column per test
pf_same_level <- function(p, weight, own_p) {
  out <- vapply(seq_len(ncol(p)), function(t) {
    use <- !is.na(p[, t])
    pf_flag(-round(own_p[, t], 12), pf_border(-round(p[use, t], 12), weight[use]))
  }, numeric(nrow(own_p)))
  matrix(out, nrow(own_p), dimnames = dimnames(own_p))
}

# Simulated cells ---------------------------------------------------------------------

#' One block of a cell of part 1
#'
#' @param cell One row of pf_cells().
#' @param block Number of the block.
#' @param few How many persons per group and kind get `post` and `ctad`.
#' @return List: `block`; `level` and `power`, counts of persons and of flagged persons by test and group (`p05`,
#'   `p01`: p at most .05, .01; `low`: unusually small distance; `same`: flagged at the cut-off at which .05 of the
#'   persons who follow the model are flagged); `rule4` (ordinal and mixed items), per reference the `limit` that 10%
#'   of the reference persons reach, the values from there on of the `reference` persons, of the `level` persons with their
#'   `group` and of the `random` persons, and the numbers `n` of all persons; `sec`, seconds by step.
pf_block <- function(cell, block, few = PF_FEW) {
  par  <- pf_population(cell$model, cell$type)
  q    <- ncol(par$Phi)
  p    <- length(par$lambda)
  cont <- cell$type == "cont"
  seed <- function(step) pf_seed(cell, block, step)
  sec  <- numeric()
  last <- proc.time()[["elapsed"]]
  lap  <- function(step) {
    now <- proc.time()[["elapsed"]]
    sec[[step]] <<- now - last
    last <<- now
  }

  set.seed(seed(PF_STEPS[["reference"]]))
  sim_y <- pf_answers(pf_traits(PF_REFERENCE, par), par)
  set.seed(seed(PF_STEPS[["level"]]))
  eta <- pf_level_traits(PF_PERSONS, par)
  y   <- pf_answers(eta, par)
  # The same persons for every kind: their latent responses if they followed the model
  kinds <- pf_kinds(par)
  set.seed(seed(PF_STEPS[["base"]]))
  base_eta <- pf_traits(PF_PERSONS, par)
  base     <- pf_latent(base_eta, par)
  y <- rbind(y, do.call(rbind, lapply(kinds, function(kind) {
    set.seed(seed(PF_STEPS[["kinds"]] + match(kind, PF_KINDS)))
    pf_depart(base, kind, par)
  })))
  # Who: the group of the level persons, or the kind of the others, and the number within it
  groups <- length(PF_SHARES)
  level  <- seq_len(groups * PF_PERSONS)
  who    <- rep(c(seq_len(groups), kinds), each = PF_PERSONS)
  number <- rep(seq_len(PF_PERSONS), groups + length(kinds))
  lap("data")

  sim <- pf_distance(sim_y, par, common = TRUE)
  own <- pf_distance(y, par, common = TRUE)
  lap("distance")

  df      <- c(p - q, tabulate(par$factor) - 1)          # of the overall distance and of the parts
  sim_d   <- cbind(sim$d2, sim$parts)
  own_d   <- cbind(own$d2, own$parts)
  columns <- seq_len(if (q > 1L) q + 1L else 1L)         # one factor: the part is the overall distance
  add <- function(reference, p, low) {
    P   <<- cbind(P, pf_statistics(reference, p[, 1L], p[, -1L, drop = FALSE]))
    low <- cbind(low, matrix(NA, nrow(p), ncol(P) - ncol(Low) - 1L))
    Low <<- cbind(Low, low)
  }
  P <- Low <- matrix(0, nrow(y), 0L)
  add("chisq", vapply(columns, function(i) stats::pchisq(own_d[, i], df[i], lower.tail = FALSE), numeric(nrow(y))),
      stats::pchisq(own$d2, df[1L]))
  if (!cont) {
    add("pop", vapply(columns, function(i) pf_p(own_d[, i], sim_d[, i]), numeric(nrow(y))), pf_p(own$d2, sim$d2, lower = TRUE))
    lap("pop")
    z <- lapply(columns, function(i) pf_scaled(sim_d[, i], sim$scores, own_d[, i], own$scores, df[i]))
    add("scaled", vapply(z, function(z) pf_p(z$own, z$sim), numeric(nrow(y))), pf_p(z[[1L]]$own, z[[1L]]$sim, lower = TRUE))
    lap("scaled")
    for (k in c(5L, 20L)) {
      zk <- pf_scaled(sim$d2, sim$scores, own$d2, own$scores, df[1L], k = k)
      add(sprintf("scaled_k%d", k), as.matrix(pf_p(zk$own, zk$sim)), rep(NA, nrow(y)))
    }
    lap("scaled_k")
    some  <- which(number <= few & (seq_along(who) %in% level | who %in% PF_FEW_KINDS))
    again <- pf_replicated(y[some, , drop = FALSE], par, c(post = seed(PF_STEPS[["post"]]), ctad = seed(PF_STEPS[["ctad"]])))
    fill  <- function(x) {
      out <- matrix(NA_real_, nrow(y), NCOL(x))
      out[some, ] <- x
      out
    }
    for (reference in names(again)) {
      x <- again[[reference]]
      add(reference, fill(if (q > 1L) cbind(x$overall, x$parts) else x$overall), fill(x$low))
      sec[[reference]] <- x$sec
    }
    last <- proc.time()[["elapsed"]]
  }
  add("lz", as.matrix(pf_p(pf_lz(y, own$scores, par), pf_lz(sim_y, sim$scores, par), lower = TRUE)), rep(NA, nrow(y)))
  lap("lz")

  sim_score <- rowMeans(sim$scores)
  own_score <- rowMeans(own$scores)
  best <- matrix(NA_real_, nrow(y), 2L, dimnames = list(NULL, c("best overall", "best_equal overall")))
  for (kind in kinds) {
    i <- who == kind
    sim_ratio <- pf_kind_loglik(sim_y, kind, par) - sim$logp
    own_ratio <- pf_kind_loglik(y[i, , drop = FALSE], kind, par) - own$logp[i]
    best[i, ] <- vapply(c(FALSE, TRUE), function(equal) {
      pf_best_flags(sim_ratio, sim_score, own_ratio, own_score[i], equal = equal)
    }, numeric(sum(i)))
  }
  lap("best")

  flags    <- pf_flags(P, Low)
  pick     <- function(x, i) lapply(x, function(m) m[i, , drop = FALSE])
  member   <- pf_member(as.integer(who[level]), groups)
  distance <- if (q > 1L) {
    findInterval(rowSums((eta %*% solve(par$Phi)) * eta), stats::qchisq(c(0.5, 0.8, 0.95), q)) + 1L
  }
  score <- findInterval(own_score[level] / stats::sd(sim_score), PF_BORDERS) + 1L
  # Power: one column of weights for every kind and group of factor values
  cells <- expand.grid(group = seq_len(groups), kind = kinds, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)[2:1]
  away  <- -level
  in_cell  <- outer(who[away], cells$kind, "==") * outer(rep(pf_trait_group(base_eta, par), length(kinds)), cells$group, "==")
  same     <- pf_same_level(P[level, , drop = FALSE], PF_SHARES[as.integer(who[level])], P[away, , drop = FALSE])
  as_table <- function(x) list(p05 = x, p01 = NA * x, low = NA * x, same = NA * x)
  out <- list(block = block, level = pf_level_table(member, distance, score, pick(flags, level)),
              power = rbind(pf_tabulate(in_cell, cells, c(pick(flags, away), list(same = same))),
                            pf_tabulate(in_cell, cells, as_table(best[away, , drop = FALSE]))))
  if (!cont) {
    upper <- function(sim, own) {
      limit  <- sort(sim, decreasing = TRUE)[ceiling(length(sim) / 10)]
      beyond <- own >= limit - 1e-9
      list(limit = limit, reference = sim[sim >= limit - 1e-9], level = own[level][beyond[level]],
           group = as.integer(who[level][beyond[level]]), random = own[beyond & who == "random"])
    }
    out$rule4 <- list(pop = upper(sim$d2, own$d2), scaled = upper(z[[1L]]$sim, z[[1L]]$own),
                      n = c(reference = PF_REFERENCE, group = PF_PERSONS, random = PF_PERSONS))
  }
  lap("tables")
  c(out, list(sec = sec))
}

# Exact cells -------------------------------------------------------------------------

# The tables of pf_block() for six ordinal items, as sums over all answer patterns (pf_exact()): shares of the
# population instead of numbers of persons. rule4: the patterns with their exact p-values and their shares among the
# persons who follow the model (`follow`) and among those who answer at random (`random`).
# `post` and `ctad` as with unlimited replicates. Their power at the same level (`same`) is therefore not comparable with
# that of pf_block(): there, persons with the same answers get different p-values from their 500 replicates, which
# blurs the order of the answer patterns around the cut-off.
# flag(p, level, reference): chance that a pattern with this p-value is flagged; check.R uses it for p-values that are
# estimated from a limited number of simulated persons.
pf_exact_cell <- function(cell, flag = function(p, level, reference) p <= level) {
  started <- proc.time()[["elapsed"]]
  par <- pf_population(cell$model, cell$type)
  x   <- pf_exact(par, k = c(5L, 20L))
  x$p$lz <- drop(pf_at_least(-round(pf_lz(x$y, as.matrix(x$scores), par), 9), x$mass))
  tests  <- setdiff(names(x$p), "near")
  P   <- do.call(cbind, x$p[tests])
  Low <- vapply(tests, function(t) if (is.null(x$low[[t]])) rep(NA_real_, nrow(P)) else x$low[[t]], numeric(nrow(P)))
  colnames(P) <- colnames(Low) <- paste(tests, "overall")
  every  <- function(p, level) {
    out <- vapply(seq_along(tests), function(t) flag(p[, t], level, tests[t]) + 0, numeric(nrow(p)))
    matrix(out, nrow(p), dimnames = dimnames(p))
  }
  flags  <- list(p05 = every(P, 0.05), p01 = every(P, 0.01), low = every(Low, 0.05))
  groups <- length(PF_SHARES)
  # Sums over the factor values of a group, weighted by the population
  within <- pf_member(findInterval(x$eta, PF_BORDERS) + 1L, groups) * x$prior
  weight <- x$pattern %*% within
  center <- sum(x$mass * x$scores)
  score  <- findInterval(x$scores / sqrt(sum(x$mass * (x$scores - center)^2)), PF_BORDERS) + 1L
  same   <- pf_same_level(P, x$mass, P)
  masses <- list()
  power  <- lapply(pf_kinds(par), function(kind) {
    how <- pf_kind(kind, par)
    if (how$constant) {
      z <- x$y
      z[, how$flip] <- ncol(how$prob) + 1 - z[, how$flip]
      pattern <- matrix((rowSums(z == z[, 1L]) == 6) / ncol(how$prob), nrow(z), length(x$eta))
    } else {
      tables  <- pf_kind_tables(how, par, x$eta)
      pattern <- Reduce(`*`, lapply(1:6, function(j) t(tables[[j]])[x$y[, j], ]))
    }
    weight <- pattern %*% within
    masses[[kind]] <<- mass <- rowSums(weight)
    ratio <- log(mass / x$mass)
    best  <- vapply(c(FALSE, TRUE), function(equal) pf_best_flags(ratio, x$scores, ratio, x$scores, x$mass, equal), mass)
    colnames(best) <- c("best overall", "best_equal overall")
    cells <- data.frame(kind = kind, group = seq_len(groups))
    rbind(pf_tabulate(weight, cells, c(flags, list(same = same))),
          pf_tabulate(weight, cells, list(p05 = best, p01 = NA * best, low = NA * best, same = NA * best)))
  })
  rule4 <- lapply(x$p[c("pop", "scaled")], function(p) data.frame(p = p, follow = x$mass, random = masses$random))
  list(block = 1L, level = pf_level_table(weight, NULL, score, flags), power = do.call(rbind, power), rule4 = rule4,
       sec = c(exact = proc.time()[["elapsed"]] - started))
}
