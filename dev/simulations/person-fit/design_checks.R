# What the design of the study rests on (README.md): how lavaan computes the distance, how long the
# steps take, how wrong the wrong model is, how many cells there are, and which references are worth a
# simulation. This is not the study: no rejection rate is estimated from simulated data. Sections 7 to 9
# compute exact rates, 7 and 9 as sums over all answer patterns of six items.
#   Rscript dev/simulations/person-fit/design_checks.R > dev/simulations/person-fit/design_checks.log
# About 3 minutes. One section only, so that several can run at the same time:
#   Rscript dev/simulations/person-fit/design_checks.R <section 1 to 9> [<model, section 5; items, sections 7 and 9>]
# design_checks.log is put together from such runs, four to six at the same time, so its times are those
# to expect with several worker processes.

suppressPackageStartupMessages(library(lavaan))
args  <- commandArgs(TRUE)
wants <- function(section) !length(args) || args[1L] == section
rms   <- function(x) sqrt(mean(x^2))
timed <- function(expr) system.time(expr)[["elapsed"]]
options(width = 120)

source("dev/simulations/person-fit/common.R")

cat(if (!length(args) || args[1L] == "1") {
  paste0("lavaan ", utils::packageVersion("lavaan"), " - ", R.version.string, "\n")
})

if (wants("1")) {
  cat("\n1. Distance for ordinal and mixed items: lavaan against pf_distance(), N = 300, estimated parameters\n")
  for (case in list(c("one06", "ord3"), c("one12", "ord5"), c("three12", "ord5"), c("one12", "mixed"))) {
    par <- pf_population(case[1L], case[2L])
    set.seed(1)
    y   <- pf_answers(pf_traits(300L, par), par)
    fit <- pf_fit(y, par)
    est <- pf_estimates(fit, par)
    d   <- pf_distance(y, est)
    a   <- pf_lavaan(fit, 1)
    b   <- pf_lavaan(fit, 2)
    fine <- pf_distance(y, est, nodes = if (length(unique(est$factor)) == 1L) 81L else 31L)$d2
    cat(sprintf(paste0("   %-7s %-5s distinct patterns %3d | mean %5.2f (items - factors = %d), SD %.2f | RMS difference: ",
                       "lavaan - exact %.3f, two seeds of lavaan / sqrt(2) %.3f | largest between seeds %.2f | ",
                       "finer grid %.0e\n"),
                case[1L], case[2L], d$n_patterns, mean(d$d2), ncol(y) - ncol(est$Phi), stats::sd(d$d2), rms(a - d$d2),
                rms(a - b) / sqrt(2), max(abs(a - b)), max(abs(fine - d$d2))))
  }
  # With 20 times as many draws the difference has to shrink by sqrt(20) = 4.5
  par <- pf_population("three12", "ord5")
  set.seed(1)
  y   <- pf_answers(pf_traits(300L, par), par)
  fit <- pf_fit(y, par)
  some <- rbind(y[1:40, ], matrix(1:5, 5L, 12L, dimnames = list(NULL, colnames(y))))     # every category occurs
  d <- pf_distance(some, pf_estimates(fit, par))$d2[1:40]
  for (draws in c(2000L, 40000L)) {
    cat(sprintf("   three12 ord5, 40 persons, %5d draws: RMS difference lavaan - exact %.4f\n", draws,
                rms(pf_lavaan(fit, 1, newdata = as.data.frame(some), mdist_draws = draws)[1:40] - d)))
  }
  few <- try(pf_lavaan(fit, 1, newdata = as.data.frame(y[y[, 1L] != 5, ])), silent = TRUE)
  cat("   `newdata` in which nobody chose category 5 of y1:",
      if (inherits(few, "try-error")) gsub("\\s+", " ", conditionMessage(attr(few, "condition"))) else "no error", "\n")
}

if (wants("2")) {
  cat("\n2. Ordinal items with missing answers: which distance does lavaan return? three12 ord5, N = 400\n")
  par <- pf_population("three12", "ord5")
  set.seed(2)
  y <- pf_answers(pf_traits(400L, par), par)
  y[matrix(stats::runif(length(y)) < 0.2, nrow(y))] <- NA
  y[1:3, 1:4] <- NA                                      # three persons without any item of factor 1
  y[1:3, 5:12] <- c(2, 3, 4)
  fit <- pf_fit(y, par, missing = "pairwise")
  est <- pf_estimates(fit, par)
  a   <- pf_lavaan(fit, 1)
  all <- pf_distance(y, est, missing = "all")
  obs <- pf_distance(y, est, missing = "observed")
  cat(sprintf("   RMS difference: lavaan - all items %.3f, lavaan - answered items %.2f, two seeds of lavaan / sqrt(2) %.3f\n",
              rms(a - all$d2), rms(a - obs$d2), rms(a - pf_lavaan(fit, 2)) / sqrt(2)))
  cat("   persons 1 to 3, no item of factor 1: lavaan", round(a[1:3], 2), "| answered items", round(obs$d2[1:3], 2), "\n")

  mix <- pf_population("one12", "mixed")
  set.seed(2)
  z <- pf_answers(pf_traits(300L, mix), mix)
  z[matrix(stats::runif(length(z)) < 0.2, nrow(z))] <- NA
  fit <- pf_fit(z, mix, missing = "pairwise")
  est <- pf_estimates(fit, mix)
  a   <- pf_lavaan(fit, 1)
  cat(sprintf("   one12 mixed, N = 300: RMS difference: lavaan - all items %.3f, lavaan - answered items %.2f\n",
              rms(a - pf_distance(z, est, missing = "all")$d2), rms(a - pf_distance(z, est, missing = "observed")$d2)))

  cat("   Given which items are missing, 4000 persons, population parameters (mean / SD):\n")
  set.seed(3)
  y <- pf_answers(pf_traits(4000L, par), par)
  for (gone in list(4, c(4, 8, 12), c(1, 2), c(3, 4), 2:4, 1:4)) {
    z <- y
    z[, gone] <- NA
    all <- pf_distance(z, par, missing = "all")$d2
    obs <- pf_distance(z, par, missing = "observed")$d2
    df  <- 12L - length(gone) - length(unique(par$factor[-gone]))
    cat(sprintf("   without items %-7s all items %.2f / %.2f, answered items %.2f / %.2f (chi-square %d / %.2f), rank correlation %.3f\n",
                paste(gone, collapse = ","), mean(all), stats::sd(all), mean(obs), stats::sd(obs), df, sqrt(2 * df),
                stats::cor(all, obs, method = "spearman")))
  }
}

if (wants("3")) {
  cat("\n3. How wrong is the wrong model? Fitted to the population covariance matrix, continuous items\n")
  # agree > 0: size is 0, but everybody has the style `agree_rev` to some degree, normal with this SD. This adds a
  # factor with loadings of agree and -agree by turns, which the model leaves out.
  for (model in c("one12", "three12")) for (size in c(0.2, 0.3, -0.2, -0.3)) {
    agree <- max(-size, 0)
    size  <- max(size, 0)
    par <- pf_population(model, "cont")
    q <- ncol(par$Phi)
    L <- matrix(0, 12L, q)
    L[cbind(1:12, par$factor)] <- par$lambda
    if (q == 3L) L[1L, 2L] <- size                       # omitted cross-loading of item 1 on factor 2
    common <- L %*% par$Phi %*% t(L)
    theta  <- diag(1 - diag(common))
    for (pair in if (q == 3L) list(5:6, 9:10) else list(1:2, 5:6, 9:10)) {
      theta[pair[1L], pair[2L]] <- theta[pair[2L], pair[1L]] <- size * sqrt(prod(diag(theta)[pair]))
    }
    S <- common + theta + agree^2 * tcrossprod(rep(c(1, -1), 6L))
    dimnames(S) <- rep(list(paste0("y", 1:12)), 2L)
    fit <- suppressMessages(lavaan::cfa(pf_syntax(par), sample.cov = S, sample.nobs = 1e6, std.lv = TRUE,
                                        sample.cov.rescale = FALSE, correlation = FALSE))
    x <- lavaan::fitMeasures(fit, c("chisq", "df", "cfi"))
    r <- lavaan::lavResiduals(fit)$cov
    cat(sprintf("   %-7s %s: RMSEA %.3f, CFI %.3f, largest residual correlation %.2f\n", model,
                if (agree > 0) sprintf("agreement, SD %.1f", agree) else sprintf("size %.1f", size),
                sqrt(x[["chisq"]] / 1e6 / x[["df"]]), x[["cfi"]], max(abs(r[lower.tri(r)]))))
  }
  cat("   Percentages of the categories with thresholds shifted by -.5 / 0 / .5:\n")
  for (type in names(PF_PERCENT)) {
    cuts <- stats::qnorm(utils::head(cumsum(PF_PERCENT[[type]]), -1) / 100)
    cat(sprintf("   %-6s", type), paste(vapply(c(-0.5, 0, 0.5), function(s) {
      paste(round(100 * diff(c(0, stats::pnorm(cuts + s), 1))), collapse = " ")
    }, ""), collapse = "  /  "), "\n")
  }
}

if (wants("4")) {
  cat("\n4. Time of the distance per distinct pattern: lavaan (2000 draws, 300 persons), exact (10000 persons)\n")
  for (model in PF_MAIN) {
    par <- pf_population(model, "ord5")
    set.seed(4)
    y <- pf_answers(pf_traits(300L, par), par)
    fit <- pf_fit(y, par)
    slow <- timed(pf_lavaan(fit, 1)) / nrow(unique(y))
    big  <- pf_answers(pf_traits(10000L, par), par)
    n    <- 0
    fast <- timed(for (i in 1:3) n <- n + pf_distance(big, par)$n_patterns) / n
    cat(sprintf("   %-7s ord5: lavaan %.1f ms, exact %.3f ms\n", model, 1e3 * slow, 1e3 * fast))
  }
}

if (wants("5")) {
  cat("\n5. Seconds per dataset, ord5, by step. Times only: the p-values are not looked at\n")
  invisible(loadNamespace("mgcv"))                       # so that loading it is not part of the times
  for (model in if (length(args) > 1L) args[2L] else PF_MAIN) for (N in c(300L, 1000L)) {
    par <- pf_population(model, "ord5")
    q   <- ncol(par$Phi)
    df  <- length(par$lambda) - q
    set.seed(5)
    y <- pf_answers(pf_traits(N, par), par)
    s <- c(fit = timed(fit <- pf_fit(y, par)))
    est <- pf_estimates(fit, par)
    s["distances"] <- timed(own <- pf_distance(y, est))
    s["simulated"] <- timed(ref <- pf_distance(pf_answers(pf_traits(20000L, est), est), est))
    s["scaled"] <- timed({
      z <- pf_scaled(ref$d2, ref$scores, own$d2, own$scores, df)
      1 - findInterval(z$own, sort(z$sim)) / length(z$sim)
    })
    few <- 60L                                           # persons; the time is proportional to their number
    s["replicates"] <- N / few * timed({
      eta <- own$scores[rep(seq_len(few), each = 500L), , drop = FALSE] + stats::rnorm(few * 500L * q, 0, 0.3)
      pf_distance(pf_answers(eta, est), est)
    })
    cat(sprintf("   %-7s N = %4d: %s\n", model, N, paste(names(s), sprintf("%.2f", s), collapse = ", ")))
  }
}

if (wants("6")) {
  cat("\n6. Cells of parts 2 to 4 and computing time with one process\n")
  base   <- c("one12", "three12")
  weak   <- c("one12w", "three12w")
  kinds  <- c("random", "half", "midpoint", "reversed", "straight_rev", "extreme", "agree_rev")
  cell   <- function(model, type, N = 1000, share = 0.1, kind = "random", miss = "none") {
    expand.grid(model = model, type = type, N = N, share = share, kind = if (all(share == 0)) "" else kind, miss = miss,
                stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
  }
  violations <- function(type, kind) transform(cell(base, type, kind = kind), share = 0)
  blocks <- list(
    "2a level"      = rbind(cell(PF_MAIN, c("cont", "ord5"), c(300, 1000), 0),
                            cell(c("one06", base), "ord3", c(300, 1000), 0),
                            cell(base, c("ord2", "ord5s", "mixed"), c(300, 1000), 0),
                            cell(weak, c("cont", "ord5"), 1000, 0)),
    "2b kinds"      = rbind(cell(base, c("cont", "ord3", "ord5"), kind = kinds),
                            cell("three12", c("cont", "ord3", "ord5"), kind = "one_factor"),
                            cell(base, c("cont", "ord3", "ord5"), N = 300)),
    "2c shares"     = cell(base, c("cont", "ord5"), share = c(0.05, 0.2, 0.3), kind = c("random", "half")),
    "2d scales"     = rbind(cell(c(setdiff(PF_MAIN, base), weak), c("cont", "ord5")),
                            cell(base, c("ord2", "ord5s", "mixed"))),
    "3 missing"     = rbind(cell(base, c("cont", "ord5"), c(300, 1000), 0, miss = c("mcar15", "mcar30", "mar")),
                            cell(base, c("cont", "ord5"), c(300, 1000), miss = c("mcar15", "mcar30", "mar"))),
    "4 assumptions" = rbind(violations("cont", c("t5", "skewed errors", "skewed factors", "wrong model", "ord5 as cont",
                                                 "ord5s as cont", "all extreme", "all agree_rev")),
                            violations("ord5", c("skewed factors", "wrong model", "all extreme", "all agree_rev"))))
  cells <- do.call(rbind, Map(function(name, x) cbind(block = name, x), names(blocks), blocks))
  stopifnot(!anyDuplicated(cells[-1L]))
  cells$datasets <- ifelse(cells$N == 300, 300, 100)

  # Seconds per dataset, from section 5 (rounded up): fit, distances, 20000 simulated persons, scaled; and 500
  # replicates of every person. Continuous items: 0.15, with missing values (FIML) 0.9.
  shared <- cbind(`300` = c(0.7, 2.5, 4.5, 3, 4.5), `1000` = c(0.7, 2, 3.5, 2.5, 3.2))
  repl   <- cbind(`300` = c(2, 11, 23, 12, 16), `1000` = c(4.5, 40, 46, 34, 38))
  rownames(shared) <- rownames(repl) <- PF_MAIN
  at  <- cbind(sub("w$", "", cells$model), as.character(cells$N))
  ord <- cells$type != "cont"
  refit <- cells$block %in% c("2a level", "2b kinds", "2c shares") & cells$N == 1000 & cells$model %in% base &
    cells$type %in% c("cont", "ord5") & cells$kind %in% c("", "random", "half", "extreme", "agree_rev")
  # refit: 5 rounds; pattern: 500 replicates of every person with the missing items of the person;
  # replicates: once, and in the cells with a refit twice more, for the last rounds of its two versions
  hours <- data.frame(
    h_main       = ifelse(ord, shared[at], ifelse(cells$miss == "none", 0.15, 0.9)),
    h_refit      = ifelse(refit, ifelse(ord, 5 * shared[at], 0.8), 0),
    h_pattern    = ifelse(ord & cells$miss != "none", repl[at], 0),
    h_replicates = ifelse(ord & cells$miss == "none", repl[at] * (1 + 2 * refit), 0)) * cells$datasets / 3600
  per <- function(x) tapply(x, cells$block, sum)
  tab <- data.frame(cells = per(rep(1, nrow(cells))), not_cont = per(+ord), refitted = per(+refit),
                    datasets = per(cells$datasets), lapply(hours, function(h) round(per(h), 1)))
  print(tab)
  cat(sprintf("   together %d cells, %d datasets, %.1f million persons; hours %.0f without, %.0f with one reference with replicates\n",
              nrow(cells), sum(cells$datasets), sum(cells$datasets * cells$N) / 1e6, sum(hours[1:2]), sum(hours)))

  # Part 1: two references with 500 replicates of every person: 2000 persons in each of six groups of factor
  # values and of the kinds random, half, extreme and agree_rev (several factors: also one_factor). The rest
  # takes minutes. five20 is taken as 1.3 times three24. Six items: exact; continuous items: no replicates.
  part1   <- c(rep(setdiff(PF_MAIN, "one06"), each = 4L), base, weak, "five20", "five20")
  persons <- 2 * (6 + ifelse(grepl("^one", part1), 4, 5))                            # in 1000
  sec     <- c(repl[, "1000"], five20 = 1.3 * repl[["three24", "1000"]])[sub("w$", "", part1)]
  cat(sprintf("   part 1: %d simulated designs, %.0f hours\n", length(part1), sum(2 * persons * sec) / 3600))
}

if (wants("7")) {
  cat("\n7. Six items, known parameters: exact share flagged at .05, a sum over all answer patterns.\n",
      "  Columns: by group of factor values; min and max at single values from -2 to 2; share found of the persons with\n",
      "  random answers, at .05 and at the limit of Holm's correction for 1000 persons (.00005)\n", sep = "")
  for (type in if (length(args) > 1L) args[2L] else names(PF_PERCENT)) {
    x <- pf_exact(pf_population("one06", type))
    # flagged: patterns x factor values. By group of factor values, at single values, and for random answers, where
    # all patterns are equally likely
    inner  <- which(abs(x$eta) <= 2)
    groups <- cut(x$eta, c(-Inf, -2, -1, 0, 1, 2, Inf))
    show   <- function(flagged) {
      by <- colSums(x$pattern * flagged)
      c(sum(by * x$prior), tapply(by * x$prior, groups, sum) / tapply(x$prior, groups, sum), range(by[inner]))
    }
    rows <- rbind(do.call(rbind, lapply(x$p, function(p) {
      c(show(matrix(p <= 0.05, nrow(x$y), length(x$eta))), mean(p <= 0.05), mean(p <= 0.05 / 1000))
    })), true = c(show(x$tail <= 0.05), NA, NA))
    colnames(rows) <- c("overall", "< -2", "-2..-1", "-1..0", "0..1", "1..2", "> 2", "min", "max", "random", "Holm")
    random <- rep(1 / nrow(x$y), nrow(x$y))
    cat(sprintf(paste0("\n   %s, %d patterns; the best possible test finds %.3f of the persons with random answers, ",
                       "with the same rate at all factor scores %.3f\n"),
                type, nrow(x$y), pf_best(x, random), pf_best(x, random, equal = TRUE)))
    print(round(rows, 3), na.print = "")
  }
}

if (wants("8")) {
  cat("\n8. Fitting again without the flagged persons if nobody is careless: continuous items, large samples\n")
  # The distance depends on the residuals from the Bartlett scores only, which are independent of these scores.
  # Removing the persons beyond the critical value c multiplies the covariance of the residuals by
  # a = P(chi2[df + 2] < c) / P(chi2[df] < c). The model still holds: the errors become smaller by a, and the
  # covariance of the factors grows by (1 - a) (Lambda' Theta^-1 Lambda)^-1, which the free factor parameters
  # absorb. All distances grow by 1 / a, so that more persons are flagged in the next round.
  for (df in c(9, 11)) for (level in c(0.05, 0.01)) {
    cut <- stats::qchisq(level, df, lower.tail = FALSE)
    a <- 1
    removed <- level
    rates <- numeric()
    repeat {
      a   <- stats::pchisq(a * cut, df + 2) / stats::pchisq(a * cut, df)
      new <- stats::pchisq(a * cut, df, lower.tail = FALSE)
      rates <- c(rates, stats::pchisq(a * stats::qchisq(0.95, df), df, lower.tail = FALSE))
      if (length(rates) == 50L) break
      if (new - removed <= 0.01 && !exists("stopped")) stopped <- length(rates)
      removed <- new
    }
    cat(sprintf("   %d degrees of freedom, removed at p <= %.2f: flagged at .05 after round %d (at most 1%% change) %.3f, in the limit %.3f\n",
                df, level, stopped, rates[stopped], rates[50L]))
    rm(stopped)
  }
}

if (wants("9")) {
  cat("\n9. Response styles, and careless persons who prefer some categories. Every second item is worded negatively and\n",
      "   recoded in the rows with `rev`\n", sep = "")
  part <- if (length(args) > 1L) args[2L] else c("sizes", "cont", "ord2", "ord3", "ord5", "ord5s")
  turn <- c(1, -1)                                       # shift of the items by turns, after recoding

  if ("sizes" %in% part) {
    # Plieninger (2017, pp. 46-47), 50 Big Five items with 5 categories, logit scale: variance 1.02 of the extreme style,
    # whose weights are 1 0 0 0 1; .14 of agreement with the weights 0 0 0 1 1, so that it moves only the threshold
    # between the categories 3 and 4; .59, .54, 1.20, .65, .89 of the traits
    end <- 0.2                                           # both end categories of ord5
    at  <- vapply(c(-1, 1), function(sd) stats::plogis(stats::qlogis(end) + sd * sqrt(1.02)), 0)
    cat(sprintf(paste0("   Extreme style of variance 1.02: persons 1 SD below / above the mean choose the end categories ",
                       "in %.3f / %.3f of the answers,\n   as if their thresholds were stretched by exp(%.2f) / exp(%.2f)\n"),
                at[1L], at[2L], log(stats::qnorm(at[1L] / 2) / stats::qnorm(end / 2)),
                log(stats::qnorm(at[2L] / 2) / stats::qnorm(end / 2))))
    # In relation to the trait, whose SD moves a threshold by the loading; a shift of all thresholds that changes the
    # expected answer equally is smaller by the share of this threshold in the sum of the densities
    one  <- sqrt(0.14 / mean(c(0.59, 0.54, 1.20, 0.65, 0.89))) * mean(pf_population("one06", "cont")$lambda)
    dens <- stats::dnorm(pf_population("one06", "ord5")$tau[[2L]])
    cat(sprintf(paste0("   Agreement of variance .14 moves the threshold between the categories 3 and 4 of our items with an SD of ",
                       "%.2f;\n   all thresholds would have to move with an SD of %.2f to change the mean answer as much\n"),
                one, one * dens[3L] / sum(dens)))
  }

  if ("cont" %in% part) {
    cat("   Continuous items, known parameters: the distance has a noncentral chi-square distribution. Share flagged by\n",
        "  chi-square if the answers are shifted by c SDs; `all`: everybody, c normal with this SD\n", sep = "")
    print(round(t(vapply(PF_MAIN, function(model) {
      par <- pf_population(model, "cont")
      p   <- length(par$lambda)
      df  <- p - ncol(par$Phi)
      power <- function(shift) {
        ncp <- sum(vapply(split(seq_len(p), par$factor), function(k) {
          sum(shift[k]^2 / par$theta[k]) -
            sum(par$lambda[k] * shift[k] / par$theta[k])^2 / sum(par$lambda[k]^2 / par$theta[k])
        }, 0))
        stats::pchisq(stats::qchisq(0.95, df), df, ncp, lower.tail = FALSE)
      }
      all <- function(sd) stats::integrate(function(v) {
        stats::dnorm(v) * vapply(v, function(x) power(sd * x * rep_len(turn, p)), 0)
      }, -6, 6)$value
      c(`agree, c = 1` = power(rep(1, p)), `agree_rev, c = .5` = power(0.5 * rep_len(turn, p)),
        `agree_rev, c = 1` = power(rep_len(turn, p)), `all agree_rev, SD .2` = all(0.2), `SD .3` = all(0.3))
    }, numeric(5L))), 3))
  }

  for (type in intersect(names(PF_PERCENT), part)) {
    par <- pf_population("one06", type)
    x   <- pf_exact(par)
    who <- list(extreme = pf_style(par, exp(-0.8)), moderate = pf_style(par, exp(0.8)),
                `agree, c = 1` = pf_style(par, shift = 1), `agree_rev, c = .5` = pf_style(par, shift = 0.5 * turn),
                `agree_rev, c = 1` = pf_style(par, shift = turn),
                `desirable, c = 1` = pf_style(par, shift = c(1, 0)))          # every second item only
    if (type == "ord2") who <- who[-(1:2)]               # one threshold cannot be stretched
    who <- lapply(who, function(style) drop(pf_pattern(x$y, style, x$eta) %*% x$prior))
    # Careless persons: the probabilities of the categories depend neither on the item nor on the factor
    free <- function(odd, even = odd) Reduce(`*`, lapply(1:6, function(j) (if (j %% 2) odd else even)[x$y[, j]]))
    same <- function(y) (rowSums(y == y[, 1L]) == 6) / length(unique(y[, 1L]))
    who  <- c(list(random = rep(1 / nrow(x$y), nrow(x$y))), who, list(
      straight = same(x$y),
      straight_rev = same(x$y %*% diag(rep_len(turn, 6L)) + rep(c(0, max(x$y) + 1), 3L)[col(x$y)])))
    if (type != "ord2") {
      who$midpoint <- free(if (max(x$y) == 3) c(0.25, 0.5, 0.25) else c(0.05, 0.25, 0.4, 0.25, 0.05))
    }
    if (max(x$y) == 5) {                                 # Arias et al. (2024, Table 2, p. 3246)
      yes <- c(0.05, 0.05, 0.1, 0.4, 0.4)
      who <- c(who, list(middle = free(c(0.025, 0.075, 0.8, 0.075, 0.025)), yes = free(yes),
                         `yes, no 1 or 2` = free(yes * c(0, 0, 1, 1, 1) / 0.9), yes_rev = free(yes, rev(yes)),
                         alternate = free(c(0.05, 0.05, 0.2, 0.35, 0.35), c(0.35, 0.35, 0.2, 0.05, 0.05))))
    }
    rows <- t(vapply(who, function(mass) {
      stopifnot(abs(sum(mass) - 1) < 1e-6)
      c(vapply(x$p[c("chisq", "pop", "scaled", "post", "ctad")], function(p) sum(mass[p <= 0.05]), 0),
        best = pf_best(x, mass), equal = pf_best(x, mass, equal = TRUE), `p >= .95` = sum(mass[x$low$scaled <= 0.05]),
        score = sum(mass * x$scores))
    }, numeric(9L)))
    cat(sprintf("\n   %s, known parameters: share flagged; best possible test, also with the same rate at all factor scores;\n", type),
        "  share with p >= .95 (scaled); mean factor score\n", sep = "")
    print(round(rows, 3))

    # Everybody has the style to some degree, normal with this SD. The model without a style is fitted to this population.
    eta   <- seq(-5.95, 5.95, by = 0.1)
    prior <- stats::dnorm(eta) / sum(stats::dnorm(eta))
    u     <- seq(-2.8, 2.8, by = 0.4)                    # strength of the style in SDs
    share <- stats::dnorm(u) / sum(stats::dnorm(u))
    all   <- list(`extreme or moderate, SD .4` = function(v) pf_style(par, exp(-0.4 * v)),
                  `agree_rev, SD .2` = function(v) pf_style(par, shift = 0.2 * v * turn),
                  `agree_rev, SD .3` = function(v) pf_style(par, shift = 0.3 * v * turn),
                  `agree, SD .3` = function(v) pf_style(par, shift = 0.3 * v))
    if (type == "ord2") all <- all[-1L]
    rows <- t(vapply(all, function(style) {
      by_u <- vapply(u, function(v) drop(pf_pattern(x$y, style(v), eta) %*% prior), numeric(nrow(x$y)))
      fit  <- pf_fit(x$y, par, weights = drop(by_u %*% share))
      est  <- pf_estimates(fit, par)
      off  <- lavaan::lavInspect(fit, "sampstat")$cov - lavaan::fitted(fit)$cov
      p    <- pf_exact(est, replicates = FALSE)$p
      rate <- lapply(p, function(p) colSums(by_u * (p <= 0.05)))              # by strength
      mid  <- function(keep) sum(rate$scaled[keep] * share[keep]) / sum(share[keep])
      c(vapply(rate, function(r) sum(r * share), 0), `< -1.5` = mid(u < -1.5), `-.5 to .5` = mid(abs(u) < 0.5),
        `> 1.5` = mid(u > 1.5), `loadings from` = min(est$lambda), to = max(est$lambda), `max resid` = max(abs(off)))
    }, numeric(9L)))
    cat("   Everybody has the style to some degree, model fitted to this population: share flagged; scaled by strength (in SDs);\n",
        "  lowest and highest loading; largest residual correlation\n", sep = "")
    print(round(rows, 3))
  }
}
