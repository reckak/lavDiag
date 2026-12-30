# Checks of the code of part 1 (output in check.log, list in README.md, "Order of work"). Stops at the first check that
# fails.
#   Rscript dev/simulations/person-fit/check.R <section 1 to 6> [<items, section 2>]
# Without arguments all sections run one after another. check.log is put together from single sections, several of which
# can run at the same time (each at most 3 processes, about 2 minutes). Results of the scripts are written to a
# temporary directory. With SIM_LAVAAN_LIB, a library that holds another lavaan, sections 1 and 4 show what changes;
# check_fork.log holds them for the maintainer's fork.

source(file.path("dev", "simulations", "person-fit", "common.R"))
source(file.path("dev", "simulations", "person-fit", "part1.R"))
versions <- pf_versions()
args  <- commandArgs(TRUE)
wants <- function(section) !length(args) || args[1L] == section
rms   <- function(x) sqrt(mean(x^2))
show  <- function(x, digits = 3) paste(sprintf(paste0("%.", digits, "f"), x), collapse = " ")
check <- function(ok, ...) {
  cat("   ", if (isTRUE(ok)) "PASS" else "FAIL", "  ", ..., "\n", sep = "")
  if (!isTRUE(ok)) stop("Check failed: ", ..., call. = FALSE)
}
info    <- function(...) cat("    INFO  ", ..., "\n", sep = "")
cells   <- pf_cells()
cell_of <- function(id) cells[cells$id == id, ]
no_time <- function(blocks) lapply(blocks, function(b) b[names(b) != "sec"])

root <- tempfile("person_fit_")
dir.create(root)
# A script of the study in a process of its own: list(status, output)
run <- function(script, ..., expect_error = FALSE) {
  set <- c(SIM_ROOT = root, ...)
  old <- Sys.getenv(names(set), NA)
  do.call(Sys.setenv, as.list(set))
  on.exit({
    Sys.unsetenv(names(set))
    if (any(!is.na(old))) do.call(Sys.setenv, as.list(old[!is.na(old)]))
  })
  out <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), file.path(PF_DIR, script), stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  status <- if (is.null(status)) 0L else status
  if (!expect_error && status != 0L) stop(script, " failed:\n", paste(out, collapse = "\n"), call. = FALSE)
  invisible(list(status = status, output = paste(out, collapse = " ")))
}
chunk_file <- function(out, id, from, to) file.path(root, out, "chunks", sprintf("%s_%03d-%03d.rds", id, from, to))

cat(if (!length(args) || args[1L] == "1") {
  paste0("lavaan ", versions$lavaan, if (nzchar(Sys.getenv("SIM_LAVAAN_LIB"))) " (SIM_LAVAAN_LIB)", ", mgcv ", versions$mgcv,
         " - ", R.version.string, "\n")
})

if (wants("1")) {
  cat("\n1. The distance\n")
  # A fit whose factor correlations are equal, so that they come from one common factor also with five factors
  fit_equal <- function(y, par, ...) {
    q <- ncol(par$Phi)
    pairs <- if (q > 1L) utils::combn(q, 2L)
    ordered <- colnames(y)[!vapply(par$tau, is.null, NA)]
    model <- paste(c(pf_syntax(par), if (q > 1L) sprintf("f%d ~~ r*f%d", pairs[1L, ], pairs[2L, ])), collapse = "\n")
    set <- list(model = model, data = as.data.frame(y), std.lv = TRUE, se = "none", test = "none", ...)
    suppressWarnings(do.call(lavaan::cfa, c(set, if (length(ordered)) list(ordered = ordered, estimator = "DWLS") else
      list(meanstructure = TRUE))))
  }
  holes <- function(y, share) {
    y[matrix(stats::runif(length(y)) < share, nrow(y))] <- NA
    y[rowSums(!is.na(y)) > 0, ]
  }
  cat("   Ordinal and mixed items, N = 300: RMS difference of lavaan (Monte Carlo) and pf_distance(), and the Monte Carlo\n",
      "   error of lavaan (difference of two seeds / sqrt(2)); first estimates and p-values (chi-square)\n", sep = "")
  for (case in list(c("one12", "ord5", 0), c("three12", "ord5", 0), c("five20", "ord3", 0), c("one12", "mixed", 0),
                    c("three12", "mixed", 0), c("one12", "ord5", 0.2), c("three12", "ord5", 0.2), c("five20", "ord3", 0.2),
                    c("three12", "mixed", 0.2))) {
    par <- pf_population(case[1L], case[2L])
    set.seed(1)
    y <- pf_answers(pf_traits(300L, par), par)
    gaps <- as.numeric(case[3L]) > 0
    if (gaps) y <- holes(y, as.numeric(case[3L]))
    fit <- if (gaps) fit_equal(y, par, missing = "pairwise") else fit_equal(y, par)
    est <- pf_estimates(fit, par)
    d   <- pf_distance(y, est, missing = "all")
    a   <- pf_lavaan(fit, 1)
    noise <- rms(a - pf_lavaan(fit, 2)) / sqrt(2)
    check(rms(a - d$d2) < 1.25 * noise && abs(mean(a - d$d2)) < 3 * noise / sqrt(nrow(y)) + 1e-9,
          sprintf("%-7s %-5s %-8s difference %.4f, error of lavaan %.4f, mean difference %7.4f, SD of the distances %.2f",
                  case[1L], case[2L], if (gaps) "missing" else "complete", rms(a - d$d2), noise, mean(a - d$d2), stats::sd(d$d2)))
    info("loadings ", show(est$lambda[1:4], 6), " | p ", show(stats::pchisq(d$d2[1:4], ncol(y) - ncol(est$Phi), lower.tail = FALSE), 6))
  }

  cat("   Continuous items, N = 300: against lavaan and against r'(Theta^-1 - Theta^-1 L (L' Theta^-1 L)^-1 L' Theta^-1) r\n")
  for (model in c("one12", "three12", "five20")) for (share in c(0, 0.2)) {
    par <- pf_population(model, "cont")
    set.seed(2)
    y   <- pf_answers(pf_traits(300L, par), par)
    if (share > 0) y <- holes(y, share)
    fit <- if (share > 0) fit_equal(y, par, missing = "ml") else fit_equal(y, par)
    est <- pf_estimates(fit, par)
    d   <- pf_distance(y, est)
    q   <- ncol(est$Phi)
    L   <- matrix(0, ncol(y), q)
    L[cbind(seq_len(ncol(y)), est$factor)] <- est$lambda
    formula <- apply(y, 1L, function(x) {
      o <- which(!is.na(x))
      l <- L[o, colSums(abs(L[o, , drop = FALSE])) > 0, drop = FALSE]
      W <- diag(1 / est$theta[o], length(o))
      r <- x[o] - est$nu[o]
      drop(t(r) %*% (W - W %*% l %*% solve(t(l) %*% W %*% l) %*% t(l) %*% W) %*% r)
    })
    # lavaan returns 0 for a person without any item of a factor (README.md, "Missing answers")
    full <- rowSums(vapply(seq_len(q), function(s) rowSums(!is.na(y[, est$factor == s])) > 0, logical(nrow(y)))) == q
    off  <- abs(pf_lavaan(fit, 1) - d$d2)[full]
    check(max(off) < 1e-6 && max(abs(formula - d$d2)) < 1e-8,
          sprintf("%-7s %-8s largest difference: lavaan %.1e (%d persons), formula %.1e (%d persons)", model,
                  if (share > 0) "missing" else "complete", max(off), sum(full), max(abs(formula - d$d2)), nrow(y)))
    info("loadings ", show(est$lambda[1:4], 6), " | p ",
         show(stats::pchisq(d$d2[1:4], rowSums(!is.na(y[1:4, ])) - q, lower.tail = FALSE), 6))
  }

  cat("   Batches; common factor against the grid of all three factors; finer grids. 3000 persons\n")
  for (case in list(c("one12", "ord2"), c("one24", "ord5"), c("three12", "ord3"), c("three24", "ord5"), c("three12", "mixed"),
                    c("five20", "ord5"))) {
    par <- pf_population(case[1L], case[2L])
    set.seed(3)
    y <- pf_answers(pf_traits(3000L, par), par)
    z <- y
    z[matrix(stats::runif(length(z)) < 0.1, nrow(z))] <- NA
    same <- vapply(list(y, z), function(y) {
      identical(pf_distance(y, par, common = TRUE, batch = 100L), pf_distance(y, par, common = TRUE, batch = 1e6L))
    }, NA)
    a    <- pf_distance(y, par, common = TRUE)
    fine <- pf_distance(y, par, common = TRUE, nodes = 81L)
    gap  <- function(x, y) c(rms(x$d2 - y$d2), max(abs(x$d2 - y$d2)), rms(x$scores - y$scores), max(abs(x$logp - y$logp)))
    text <- "RMS and largest difference of the distance %.0e %.0e, RMS of the scores %.0e, largest of the log likelihood %.0e"
    check(all(same), case[1L], " ", case[2L], ": identical in batches of 100 and in one, complete and missing; ", a$n_patterns, " patterns")
    g <- gap(a, fine)
    check(g[1L] < 1e-3 && g[2L] < 0.02, "  81 nodes: ", do.call(sprintf, c(text, as.list(g))))
    if (ncol(par$Phi) == 3L) {
      par$Phi[1L, 2L] <- par$Phi[2L, 1L] <- 0.45         # unequal correlations as in a fitted model
      for (unequal in c(FALSE, TRUE)) {
        if (!unequal) b <- pf_population(case[1L], case[2L]) else b <- par
        g <- gap(pf_distance(y, b, common = TRUE), pf_distance(y, b, common = FALSE))
        check(g[1L] < 1e-3 && g[2L] < 0.02, "  three-dimensional grid", if (unequal) ", correlations .45 .3 .3", ": ",
              do.call(sprintf, c(text, as.list(g))))
      }
    }
  }
  # With one factor and continuous items the marginal likelihood is known: a multivariate normal density
  par <- pf_population("three12", "cont")
  set.seed(3)
  y <- pf_answers(pf_traits(500L, par), par)
  L <- matrix(0, 12L, 3L)
  L[cbind(1:12, par$factor)] <- par$lambda
  S <- L %*% par$Phi %*% t(L) + diag(par$theta)
  exact <- -(12 * log(2 * pi) + as.numeric(determinant(S)$modulus) + rowSums((y %*% solve(S)) * y)) / 2
  score <- y %*% t(par$Phi %*% t(L) %*% solve(S))
  a <- pf_distance(y, par, common = TRUE)
  check(max(abs(a$logp - exact)) < 0.01 && max(abs(a$scores - score)) < 0.01, "three12 cont: log likelihood and scores against the ",
        sprintf(paste0("normal density and the regression scores, largest difference %.0e and ",
                       "%.0e"),
                max(abs(a$logp - exact)), max(abs(a$scores - score))))
}

if (wants("2")) {
  cat("\n2. Part 1 for six items: simulated blocks against exact rates, exact rates against design_checks.log\n")
  log <- readLines(file.path(PF_DIR, "design_checks.log"))
  BLOCKS <- 30L
  for (type in if (length(args) > 1L) args[2L] else names(PF_PERCENT)) {
    cell  <- cell_of(paste0("p1_one06_", type))
    exact <- pf_exact_cell(cell)

    # Section 7 of the log: overall, six groups, then random; section 9: kinds by reference, best, equal, p >= .95
    numbers <- function(from, to, rows) {
      part <- log[seq(grep(from, log, fixed = TRUE)[1L], length(log))]
      part <- part[seq_len(c(grep(to, part), length(part) + 1L, length(part) + 1L)[2L] - 1L)]
      sapply(rows, function(r) {
        line <- part[startsWith(part, paste0(r, " "))][1L]
        suppressWarnings(as.numeric(strsplit(trimws(substring(line, nchar(r) + 1L)), " +")[[1L]]))
      })
    }
    l    <- exact$level[exact$level$by == "all", ]
    seven <- numbers(paste0("   ", type, ", "), "patterns;|^8\\.", c("chisq", "pop", "scaled", "post", "ctad"))
    ours  <- sapply(colnames(seven), function(r) with(l[l$reference == r, ], c(sum(p05), p05 / n)))
    check(max(abs(ours - seven[1:7, ])) < 0.00051, type, ": ", length(ours), " rates of section 7 (overall and by group), largest difference ",
          sprintf("%.5f", max(abs(ours - seven[1:7, ]))))
    names9 <- c(random = "random", extreme = "extreme", moderate = "moderate", agree = "agree, c = 1", agree_rev_half = "agree_rev, c = .5",
                agree_rev = "agree_rev, c = 1", straight = "straight", straight_rev = "straight_rev", midpoint = "midpoint",
                middle = "middle", yes = "yes", yes_rev = "yes_rev", alternate = "alternate")
    names9 <- names9[names(names9) %in% exact$power$kind]
    nine   <- numbers(paste0("   ", type, ", known parameters"), "known parameters", names9)
    total  <- stats::aggregate(cbind(p05, low) ~ reference + kind, exact$power, sum, na.action = stats::na.pass)
    ours   <- sapply(names(names9), function(k) {
      x <- total[total$kind == k, ]
      c(x$p05[match(c("chisq", "pop", "scaled", "post", "ctad", "best", "best_equal"), x$reference)], x$low[x$reference == "scaled"])
    })
    check(max(abs(ours - nine[1:8, ])) < 0.00051, type, ": ", length(ours), " rates of section 9 (", ncol(ours),
          " kinds), largest difference ", sprintf("%.5f", max(abs(ours - nine[1:8, ]))))

    # With R simulated persons the p-value (1 + B) / (1 + R) of a pattern with the exact p-value p is random, B ~
    # Bin(R, p). The rates expected in the simulation are the sums with the chance that it is at most the level.
    R <- c(pop = PF_REFERENCE, scaled = PF_REFERENCE, scaled_k5 = PF_REFERENCE, scaled_k20 = PF_REFERENCE, lz = PF_REFERENCE,
           post = PF_REPLICATES, ctad = PF_REPLICATES)
    expected <- pf_exact_cell(cell, function(p, level, reference) {
      if (reference == "chisq") return(p <= level)
      stats::pbinom(floor(level * (1 + R[[reference]]) + 1e-9) - 1, R[[reference]], pmin(p, 1))
    })
    # 100 persons with `post` and `ctad` per group and kind instead of the 1000 of the study, to save time. The expected
    # rates at .05 are the same; `same` is compared below with a calculation that has 100 persons and 500 replicates, too
    cl <- pf_cluster(3L)
    blocks <- parallel::clusterApplyLB(cl, seq_len(BLOCKS), function(b, cell) pf_block(cell, b, 100L), cell = cell)
    parallel::stopCluster(cl)
    compare <- function(what, by) {
      x <- do.call(rbind, lapply(blocks, function(b) cbind(b[[what]], block = b$block)))
      key  <- function(d) do.call(paste, d[c("reference", by)])
      e    <- expected[[what]]
      out  <- NULL
      for (column in intersect(c("p05", "p01", "low", "same"), names(e))) for (k in unique(key(x))) {
        s <- x[key(x) == k, ]
        t <- e[match(k, key(e)), ]
        if (is.na(s[[column]][1L])) next
        n    <- sum(s$n)
        rate <- sum(s[[column]]) / n
        full <- rowsum(cbind(s[[column]], s$n), s$block)
        se   <- sqrt(BLOCKS / (BLOCKS - 1) * sum((full[, 1L] - rate * full[, 2L])^2)) / n
        out <- rbind(out, data.frame(what, column, key = k, reference = s$reference[1L], n, rate,
                                     exact = if (is.na(t$n)) 0 else t[[column]] / t$n, se))
      }
      out
    }
    all <- rbind(compare("level", c("by", "group", "sub")), compare("power", c("kind", "group")))
    # `scaled`: the exact cell fits the two models once, to a systematic sample, each block to its own random sample, and
    # a single pattern can change sides at .05 from one fit to the next. `same`: the cut-off is estimated from the
    # persons of a block, and with `post` and `ctad` persons with the same answers get different p-values from their 500
    # replicates, while the exact cell assumes unlimited replicates; `best_equal`: the 20 groups of scores are formed
    # from its reference persons. All of this can make a rate of a coarse distribution differ from the exact one by
    # more than its standard error, so only the size of these differences is judged, and with two categories (64
    # patterns) it is only shown.
    firm <- all$column != "same" & !startsWith(all$reference, "scaled") & all$reference != "best_equal"
    # z needs a rate that varies between the blocks: at least 10 flagged and 10 other persons expected
    some <- with(all, n * pmin(exact, 1 - exact) >= 10 & se > 1e-9)
    off  <- abs(all$rate - all$exact) * all$n
    check(all(off[!some & firm] < 30), type, ": ", sum(!some), " rates that are the same in all blocks or with fewer than 10 persons expected on one side, largest difference of `chisq`, `pop`, `post`, `ctad`, `lz` and `best` ",
          sprintf("%.1f persons; of the others %.1f (%s, a rate of %.3f instead of %.3f)", max(off[!some & firm]), max(off[!some & !firm]),
                  with(all[!some & !firm, ][which.max(off[!some & !firm]), ], paste(what, column, key)),
                  all$rate[!some & !firm][which.max(off[!some & !firm])], all$exact[!some & !firm][which.max(off[!some & !firm])]))
    all   <- all[some, ]
    firm  <- firm[some]
    all$z <- (all$rate - all$exact) / all$se
    all$what <- paste(all$what, all$column)
    line <- function(x, name) {
      cat(sprintf(paste0("          %-5s %-22s %4d rates, z: mean %5.2f, SD %.2f, beyond 2: %.3f, beyond 3: %.3f, largest ",
                         "%.2f; differences: mean %7.4f, RMS %.4f, RMS of the standard errors %.4f\n"),
                  type, name, nrow(x), mean(x$z), stats::sd(x$z), mean(abs(x$z) > 2), mean(abs(x$z) > 3), max(abs(x$z)), mean(x$rate - x$exact),
                  rms(x$rate - x$exact), rms(x$se)))
    }
    for (x in split(all, all$what)) line(x, x$what[1L])
    for (x in split(all, list(all$column == "same", all$reference), drop = TRUE)) line(x, paste0(x$reference[1L], if (x$column[1L] == "same") " (same)"))
    print(all[order(-abs(all$z))[1:4], c("what", "key", "n", "rate", "exact", "se", "z")], row.names = FALSE, digits = 3)
    # The limit of 4.5: with 30 blocks, z follows roughly a t distribution with 29 degrees of freedom. Among the 2702
    # rates of the four types of items together, .27 values beyond 4.5 would be expected by chance if they were
    # independent, so the limit does not hide a known error. The largest values, 4.49 (ord3) and 4.43 (ord5s), are
    # close to it.
    check(abs(mean(all$z[firm])) < 0.3 && stats::sd(all$z[firm]) < 1.3 && max(abs(all$z[firm])) < 4.5,
          sprintf("%s: %d rates of `chisq`, `pop`, `post`, `ctad`, `lz` and `best`: mean of z %.2f, SD %.2f, largest %.2f", type, sum(firm), mean(all$z[firm]),
                  stats::sd(all$z[firm]), max(abs(all$z[firm]))))
    d    <- (all$rate - all$exact)[!firm]
    text <- sprintf("%s: %d rates of `scaled`, `best_equal` or `same`: mean difference %.4f, RMS %.4f, RMS of the standard errors %.4f, largest %.3f",
                    type, length(d), mean(d), rms(d), rms(all$se[!firm]), max(abs(d)))
    if (type == "ord2") info(text) else check(rms(d) < 1.5 * rms(all$se[!firm]) && abs(mean(d)) < 0.005, text)

    # `same` for random answers, with cut-offs from as many persons as in a block: 200 blocks in which only the answer
    # patterns are drawn, in code of its own
    par <- pf_population("one06", type)
    x   <- pf_exact(par)
    own <- lapply(1:6, function(g) {
      i <- findInterval(x$eta, PF_BORDERS) == g - 1
      drop(x$pattern[, i] %*% x$prior[i])
    })
    direct <- function(reference) {
      p <- x$p[[reference]]
      n <- if (reference %in% c("post", "ctad")) 100L else 1000L
      p_value <- function(i, seen) switch(reference, chisq = p[i], pop = seen[i], (1 + stats::rbinom(length(i), 500, pmin(p[i], 1))) / 501)
      replicate(200L, {
        # pop: 20000 patterns are the reference; the exact p-value has the order of the distances
        seen <- if (reference == "pop") {
          count <- drop(stats::rmultinom(1L, 20000L, x$mass))
          ranks <- order(p)
          (1 + cumsum(count[ranks])[findInterval(p, p[ranks])]) / 20001
        }
        follow <- unlist(lapply(1:6, function(g) p_value(sample.int(length(p), n, TRUE, own[[g]]), seen)))
        weight <- rep(PF_SHARES / n, each = n)
        random <- p_value(sample.int(length(p), n, TRUE), seen)
        value  <- sort(unique(follow))
        upto   <- cumsum(vapply(split(weight, factor(follow, value)), sum, 0))
        i      <- which(upto >= 0.05)[1L]
        before <- if (i > 1L) upto[i - 1L] else 0
        mean(random < value[i]) + mean(random == value[i]) * (0.05 - before) / (upto[i] - before)
      })
    }
    set.seed(31)
    for (reference in c("chisq", "pop", "post", "ctad")) {
      by_block <- vapply(blocks, function(b) with(b$power[b$power$kind == "random" & b$power$reference == reference, ], sum(same) / sum(n)), 0)
      d <- direct(reference)
      z <- (mean(by_block) - mean(d)) / sqrt(stats::var(by_block) / BLOCKS + stats::var(d) / 200)
      e <- with(exact$power[exact$power$kind == "random" & exact$power$reference == reference, ], sum(same))
      check(abs(z) < 4, sprintf(paste0("%s: `random` at the same level, %-5s: blocks %.4f (SD %.4f), direct %.4f (SD %.4f), ",
                                       "z %.2f; exact cut-off %.4f"),
                                type, reference, mean(by_block), stats::sd(by_block), mean(d), stats::sd(d), z, e))
    }
  }
}

if (wants("3")) {
  cat("\n3. Persons\n")
  n    <- 200000L
  even <- function(p) seq_len(p) %% 2 == 0
  z_of <- function(share, p, n) ifelse(p * (1 - p) > 0, (share - p) / sqrt(p * (1 - p) / n), ifelse(abs(share - p) < 1e-12, 0, Inf))
  cat("   Shares of the categories by kind and item against the definitions in README.md,", n, "persons\n")
  for (case in list(c("one12", "ord2"), c("one12", "ord3"), c("three12", "ord5s"), c("three12", "mixed"), c("three12", "cont"))) {
    par  <- pf_population(case[1L], case[2L])
    p    <- length(par$lambda)
    k    <- length(par$cuts[[1L]]) + 1L
    cont <- vapply(par$tau, is.null, NA)
    set.seed(5)
    base  <- pf_latent(pf_traits(n, par), par)
    model <- base
    for (j in which(!cont)) model[, j] <- findInterval(base[, j], par$tau[[j]]) + 1
    # Marginally, every latent response is standard normal
    normal <- function(cuts) diff(stats::pnorm(c(-Inf, cuts, Inf)))
    share  <- function(kind, j) {
      own <- par$cuts[[j]]
      odd <- !even(p)[j]
      switch(kind,
        random = rep(1 / k, k), straight = rep(1 / k, k), straight_rev = rep(1 / k, k),
        half = if (odd) normal(own) else rep(1 / k, k), one_factor = if (j <= 4) rep(1 / k, k) else normal(own),
        midpoint = if (k == 3) c(25, 50, 25) / 100 else c(5, 25, 40, 25, 5) / 100, middle = c(2.5, 7.5, 80, 7.5, 2.5) / 100,
        reversed = if (odd) normal(own) else rev(normal(own)), yes = c(5, 5, 10, 40, 40) / 100,
        yes_rev = if (odd) c(5, 5, 10, 40, 40) / 100 else c(40, 40, 10, 5, 5) / 100,
        alternate = if (odd) c(5, 5, 20, 35, 35) / 100 else c(35, 35, 20, 5, 5) / 100,
        extreme = normal(mean(own) + exp(-0.8) * (own - mean(own))), moderate = normal(mean(own) + exp(0.8) * (own - mean(own))),
        agree = normal(own - 1), agree_rev = normal(own + if (odd) -1 else 1), agree_rev_half = normal(own + if (odd) -0.5 else 0.5))
    }
    z <- inside <- NULL
    for (kind in pf_kinds(par)) {
      set.seed(6)
      y <- pf_depart(base, kind, par)
      for (j in seq_len(p)) {
        cat_of <- if (cont[j]) findInterval(y[, j], par$cuts[[j]]) + 1 else y[, j]
        z <- c(z, z_of(tabulate(cat_of, k) / n, share(kind, j), n))
      }
      # Which items are left alone, and what happens to the value of a continuous one
      alone <- switch(kind, half = , reversed = !even(p), one_factor = seq_len(p) > 4, rep(FALSE, p))
      stopifnot(identical(y[, alone], model[, alone]))
      by <- switch(kind, agree = rep(1, p), agree_rev = ifelse(even(p), -1, 1), agree_rev_half = ifelse(even(p), -0.5, 0.5))
      if (!is.null(by) && any(cont)) stopifnot(all.equal(y[, cont], base[, cont] + rep(by[cont], each = n)))
      if (kind %in% c("straight", "straight_rev")) {
        w <- vapply(seq_len(p), function(j) if (cont[j]) findInterval(y[, j], par$cuts[[j]]) + 1 else y[, j], numeric(n))
        if (kind == "straight_rev") w[, even(p)] <- k + 1 - w[, even(p)]
        stopifnot(all(w == w[, 1L]))
      }
      # A redrawn value is uniform within its category on the scale of the normal distribution function, whatever the
      # latent response was: mean 1/2, variance 1/12, no correlation with it
      if (is.null(by)) for (j in which(cont & !alone)) {
        edge <- stats::pnorm(c(-Inf, par$cuts[[j]], Inf))
        at   <- findInterval(y[, j], par$cuts[[j]]) + 1
        u    <- (stats::pnorm(y[, j]) - edge[at]) / (edge[at + 1] - edge[at])
        inside <- c(inside, (mean(u) - 0.5) * sqrt(12 * n), (stats::var(u) - 1 / 12) / sqrt(1 / 180 / n), stats::cor(u, base[, j]) * sqrt(n))
      }
    }
    # The z are correlated (the same persons for all kinds, one category for all items), so their SD is only shown
    check(max(abs(z)) < 4.5, sprintf("%-7s %-5s %d kinds, %d shares: SD of z %.2f, largest %.2f", case[1L], case[2L],
                                                          length(pf_kinds(par)), length(z), stats::sd(z), max(abs(z))),
          "; items left alone keep their answers, constant answers are constant")
    if (any(cont)) check(max(abs(inside)) < 4.5,
                         sprintf(paste0("%-7s %-5s redrawn values within their category (mean, variance, correlation with ",
                                        "the latent response): %d z, SD %.2f, largest %.2f"),
                                 case[1L], case[2L], length(inside), stats::sd(inside), max(abs(inside))),
                         "; shifted values are shifted exactly")
  }

  cat("   Likelihood of the kinds with continuous items against formulas and one-dimensional integrals, 20 persons\n")
  par <- pf_population("three12", "cont")
  set.seed(7)
  z <- pf_latent(pf_traits(20L, par), par)
  L <- matrix(0, 12L, 3L)
  L[cbind(1:12, par$factor)] <- par$lambda
  S <- L %*% par$Phi %*% t(L) + diag(par$theta)
  normal <- function(x, S) -(ncol(x) * log(2 * pi) + as.numeric(determinant(S)$modulus) + rowSums((x %*% solve(S)) * x)) / 2
  free   <- function(y, items, prob) rowSums(vapply(items, function(j) {     # prob: categories, for odd and even items
    at <- findInterval(y[, j], par$cuts[[j]]) + 1
    log((if (j %% 2) prob[[1L]] else prob[[2L]])[at]) + stats::dnorm(y[, j], log = TRUE) -
      log(diff(stats::pnorm(c(-Inf, par$cuts[[j]], Inf))))[at]
  }, numeric(nrow(y))))
  fifth <- list(rep(0.2, 5), rep(0.2, 5))
  yes   <- c(5, 5, 10, 40, 40) / 100
  odd   <- seq(1, 11, 2)
  exact <- list(random = function(y) free(y, 1:12, fifth), yes_rev = function(y) free(y, 1:12, list(yes, rev(yes))),
                half = function(y) free(y, odd + 1, fifth) + normal(y[, odd], S[odd, odd]),
                one_factor = function(y) free(y, 1:4, fifth) + normal(y[, 5:12], S[5:12, 5:12]),
                agree = function(y) normal(y - 1, S), agree_rev = function(y) normal(y - rep(rep(c(1, -1), 6L), each = nrow(y)), S),
                straight = function(y) free(y, 1:12, list(rep(1, 5), rep(1, 5))) - log(5))
  off <- vapply(names(exact), function(kind) {
    set.seed(8)
    y <- pf_depart(z, kind, par)
    max(abs(pf_kind_loglik(y, kind, par) - exact[[kind]](y)))
  }, 0)
  check(max(off) < 0.01, "three12 cont, ", toString(names(off)), sprintf(": largest difference of the log likelihood %.0e", max(off)))
  par <- pf_population("one12", "mixed")
  z   <- pf_latent(pf_traits(20L, par), par)
  off <- vapply(c("extreme", "moderate", "reversed", "agree_rev"), function(kind) {
    set.seed(9)
    y <- pf_depart(z, kind, par)
    direct <- apply(y, 1L, function(y) {
      cond <- function(j, cuts, eta) diff(stats::pnorm((c(-Inf, cuts, Inf) - par$lambda[j] * eta) / sqrt(par$theta[j])))
      item <- function(j, eta) {
        own   <- par$cuts[[j]]
        is_z  <- is.null(par$tau[[j]])
        at    <- if (is_z) findInterval(y[j], own) + 1 else y[j]
        value <- if (is_z) stats::dnorm(y[j]) / diff(stats::pnorm(c(-Inf, own, Inf)))[at] else 1
        plain <- if (is_z) stats::dnorm(y[j], par$lambda[j] * eta, sqrt(par$theta[j])) else cond(j, own, eta)[at]
        by    <- if (j %% 2) 1 else -1
        switch(kind, reversed = if (j %% 2) plain else cond(j, own, eta)[6 - at] * value,
               agree_rev = if (is_z) stats::dnorm(y[j] - by, par$lambda[j] * eta, sqrt(par$theta[j])) else cond(j, own - by, eta)[at],
               cond(j, mean(own) + exp(if (kind == "extreme") -0.8 else 0.8) * (own - mean(own)), eta)[at] * value)
      }
      f <- function(eta) vapply(eta, function(e) stats::dnorm(e) * prod(vapply(1:12, item, 0, eta = e)), 0)
      top <- max(f(seq(-4, 4, 0.1)))
      log(stats::integrate(function(x) f(x) / top, -6, 6, rel.tol = 1e-8, subdivisions = 500L)$value) + log(top)
    })
    max(abs(pf_kind_loglik(y, kind, par) - direct))
  }, 0)
  check(max(off) < 0.01, "one12 mixed, ", toString(names(off)), sprintf(": largest difference of the log likelihood %.0e", max(off)))

  cat("   Persons who follow the model: groups of factor values and the population they are put together to\n")
  for (model in c("one12", "three12", "five20")) {
    par <- pf_population(model, "cont")
    q   <- ncol(par$Phi)
    set.seed(10)
    eta    <- pf_level_traits(50000L, par)
    group  <- rep(1:6, each = 50000L)
    weight <- PF_SHARES[group] / 50000
    m <- rowMeans(eta) / sqrt(sum(par$Phi) / q^2)
    a <- c(-Inf, PF_BORDERS)
    b <- c(PF_BORDERS, Inf)
    x_dnorm <- function(x) ifelse(is.finite(x), x * stats::dnorm(x), 0)
    mu  <- (stats::dnorm(a) - stats::dnorm(b)) / PF_SHARES          # moments of the truncated normal distribution
    var <- 1 + (x_dnorm(a) - x_dnorm(b)) / PF_SHARES - mu^2
    off <- c(max(abs(tapply(m, group, mean) - mu)), max(abs(tapply(m, group, stats::var) - var)))
    check(identical(pf_trait_group(eta, par), group) && max(off) < 0.01,
          sprintf(paste0("%-7s mean and variance of the standardized mean in the six groups, largest difference %.4f and ",
                         "%.4f"),
                  model, off[1L], off[2L]))
    S <- crossprod(eta * sqrt(weight))
    apart <- if (q > 1L) max(vapply(1:6, function(g) {              # deviations from the mean: the same in every group
      max(abs(stats::cov(eta[group == g, ] - rowMeans(eta[group == g, ])) - 0.7 * (diag(q) - 1 / q)))
    }, 0)) else 0
    z  <- pf_latent(eta, par)
    L  <- matrix(0, ncol(z), q)
    L[cbind(seq_len(ncol(z)), par$factor)] <- par$lambda
    C  <- crossprod(z * sqrt(weight))
    y5 <- vapply(seq_len(ncol(z)), function(j) {
      as.vector(rowsum(weight, findInterval(z[, j], par$cuts[[j]]))) - diff(stats::pnorm(c(-Inf, par$cuts[[j]], Inf)))
    }, numeric(5L))
    off <- c(max(abs(colSums(eta * weight))), max(abs(S - par$Phi)), apart, max(abs(C - L %*% par$Phi %*% t(L) - diag(par$theta))), max(abs(y5)))
    check(max(off) < 0.02, sprintf(paste0("%-7s weighted: means %.4f, covariances %.4f, deviations from the mean by group ",
                                          "%.4f; items: correlations %.4f, shares of the categories (ord5) %.4f"),
                                   model, off[1L], off[2L], off[3L], off[4L], off[5L]))
  }
}

if (wants("4")) {
  cat("\n4. `post`, `ctad` and `scaled` with estimated parameters, ord5, N = 300\n")
  pkgload::load_all(".", quiet = TRUE)
  DRAWS <- 200L
  for (model in c("one12", "three12")) {
    par <- pf_population(model, "ord5")
    q   <- ncol(par$Phi)
    set.seed(4)
    y   <- pf_answers(pf_traits(300L, par), par)
    fit <- pf_fit(y, par)
    est <- pf_estimates(fit, par)
    own <- pf_distance(y, est, common = TRUE, lik = TRUE)
    info(model, ": loadings ", show(est$lambda[1:4], 6), " | p (chi-square) ", show(stats::pchisq(own$d2[1:4], 12 - q, lower.tail = FALSE), 6))

    # Draws as arrays draws x persons x factors
    pv   <- plausible_values(fit, n_draws = DRAWS, seed = 1L)
    pv   <- aperm(array(as.matrix(pv[paste0("f", seq_len(q))]), c(300L, DRAWS, q)), c(2L, 1L, 3L))
    set.seed(11)
    grid <- array(pf_draw(own, 1:300, DRAWS, est), c(DRAWS, 300L, q))
    mean_of <- function(x) apply(x, 2:3, mean)
    sd_of   <- function(x) apply(x, 2:3, stats::sd)
    z  <- function(x) (mean_of(x) - own$scores) / sd_of(x) * sqrt(DRAWS)
    check(abs(mean(z(pv))) < 0.25 && stats::sd(z(pv)) < 1.25 && stats::sd(z(grid)) < 1.15,
          sprintf(paste0("%-7s posterior means: plausible_values() - pf_distance() in standard errors: mean %.2f, SD %.2f; ",
                         "pf_draw(): %.2f, %.2f"),
                  model, mean(z(pv)), stats::sd(z(pv)), mean(z(grid)), stats::sd(z(grid))))
    s <- c(sqrt(colMeans(sd_of(pv)^2)), sqrt(colMeans(sd_of(grid)^2)))
    check(max(abs(s[seq_len(q)] / s[q + seq_len(q)] - 1)) < 0.03,
          sprintf(paste0("%-7s posterior SDs by factor (root mean square): plausible_values() %s, pf_draw() ",
                         "%s"),
                  model, show(s[seq_len(q)]), show(s[-seq_len(q)])))
    if (q > 1L) {
      within <- function(x) {                            # mean within-person correlation of the draws
        r <- apply(x, 2L, function(d) stats::cor(d)[lower.tri(diag(q))])
        list(mean = rowMeans(r), se = apply(r, 1L, stats::sd) / sqrt(300))
      }
      a <- within(pv)
      b <- within(grid)
      check(all(abs(a$mean - b$mean) < 4 * sqrt(a$se^2 + b$se^2)), model, " correlations between the factors given the answers: plausible_values() ",
            show(a$mean), ", pf_draw() ", show(b$mean), ", standard errors about ", show(max(a$se)))
    }
    # p-values: replicates at the plausible values against the function of part 1
    set.seed(12)
    again <- pf_distance(pf_answers(matrix(pv, ncol = q), est), est, common = TRUE)$d2
    p_pv  <- (1 + colSums(matrix(again, DRAWS) >= rep(own$d2 - 1e-9, each = DRAWS))) / (1 + DRAWS)
    ours  <- pf_replicated(y, est, c(post = 13, ctad = 14))
    p     <- ours$post$overall
    noise <- sqrt(mean(p * (1 - p)) * (1 / DRAWS + 1 / PF_REPLICATES))
    check(rms(p_pv - p) < 1.2 * noise && abs(mean(p_pv - p)) < 4 * noise / sqrt(300) + 1 / DRAWS,
          sprintf(paste0("%-7s p-values of `post`: RMS difference %.4f, expected from the number of replicates %.4f, mean ",
                         "difference %.4f; share <= .05: %.3f and %.3f"),
                  model, rms(p_pv - p), noise, mean(p_pv - p), mean(p_pv <= 0.05), mean(p <= 0.05)))
    info(model, ": p of `post` ", show(p[1:4], 6), " | `ctad` ", show(ours$ctad$overall[1:4], 6))

    # ctad: the information as the sum of P'^2 / P with numerical derivatives; mean and covariance of the draws
    inform <- function(eta) vapply(seq_len(q), function(s) {
      sum(vapply(which(est$factor == s), function(j) {
        P <- function(e) diff(stats::pnorm((c(-Inf, est$tau[[j]], Inf) - est$lambda[j] * e) / sqrt(est$theta[j])))
        sum((P(eta[s] + 1e-4) - P(eta[s] - 1e-4))^2 / 4e-8 / P(eta[s]))
      }, 0))
    }, 0)
    set.seed(15)
    draws <- pf_draw_ctad(own$scores[1:6, , drop = FALSE], 20000L, est)
    off <- vapply(1:6, function(i) {
      s     <- own$scores[i, ]
      star  <- drop((diag(q) + solve(diag(inform(s), q)) %*% solve(est$Phi)) %*% s)
      V     <- solve(solve(est$Phi) + diag(inform(star), q))
      mine  <- draws[(i - 1L) * 20000L + 1:20000, , drop = FALSE]
      c(max(abs(colMeans(mine) - star) / sqrt(diag(V) / 20000)), max(abs(stats::cov(mine) / V - 1)[abs(V) > 0.05]))
    }, numeric(2L))
    check(max(off[1L, ]) < 4 && max(off[2L, ]) < 0.06,
          sprintf(paste0("%-7s draws of `ctad`, 6 persons: means within %.1f standard errors of the formula, covariances ",
                         "within %.1f%%"),
                  model, max(off[1L, ]), 100 * max(off[2L, ])))

    # scaled with the default scores of lavaan, which are the modes of the posterior (EBM). lavaan 0.7-4 is slow,
    # so fewer simulated persons than in the study. With SIM_LAVAAN_LIB all of them: the maintainer's fork is fast
    # with optim_method = "newton", its default.
    size <- if (nzchar(Sys.getenv("SIM_LAVAAN_LIB"))) PF_REFERENCE else if (q == 1L) 10000L else 4000L
    set.seed(16)
    sim_y <- pf_answers(pf_traits(size, est), est)
    sim   <- pf_distance(sim_y, est, common = TRUE)
    mode <- function(y) unclass(lavaan::lavPredict(fit, newdata = as.data.frame(y), method = "EBM"))
    seconds <- system.time(sim_mode <- mode(sim_y))[["elapsed"]]
    a <- pf_scaled(sim$d2, sim$scores, own$d2, own$scores, 12 - q)
    b <- pf_scaled(sim$d2, matrix(sim_mode, size), own$d2, matrix(mode(y), 300L), 12 - q)
    p <- cbind(pf_p(a$own, a$sim), pf_p(b$own, b$sim))
    q_all <- cbind(pf_p(a$sim, a$sim), pf_p(b$sim, b$sim))           # the simulated persons, for a more exact share
    check(rms(p[, 1L] - p[, 2L]) < 0.01 && mean((q_all[, 1L] <= 0.05) != (q_all[, 2L] <= 0.05)) < 0.005,
          sprintf(paste0("%-7s `scaled` with EBM scores (%d simulated persons, %.0f s) instead of posterior means: RMS ",
                         "difference of p %.4f, largest %.4f; other decision for %d of 300 persons and %.4f of the ",
                         "simulated ones"),
                  model, size, seconds, rms(p[, 1L] - p[, 2L]), max(abs(p[, 1L] - p[, 2L])), sum((p[, 1L] <= 0.05) != (p[, 2L] <= 0.05)),
                  mean((q_all[, 1L] <= 0.05) != (q_all[, 2L] <= 0.05))))
    info(model, ": p of `scaled` ", show(p[1:4, 1L], 6), " | with EBM scores ", show(p[1:4, 2L], 6))
  }
}

if (wants("5")) {
  cat("\n5. Cells, seeds, chunks and processes\n")
  check(nrow(cells) == 31L && !anyDuplicated(cells$id) && sum(cells$exact) == 4L && sum(cells$type != "cont") == 26L &&
          identical(unique(cells$blocks[!cells$exact]), 20L) && all(cells$blocks[cells$exact] == 1L),
        "31 cells with different ids, 4 exact ones, 26 with ordinal or mixed items, 20 blocks")
  steps <- c(PF_STEPS[names(PF_STEPS) != "kinds"], PF_STEPS[["kinds"]] + seq_along(PF_KINDS))
  seeds <- unlist(lapply(seq_len(nrow(cells)), function(i) lapply(1:20, function(b) pf_seed(cells[i, ], b, steps))))
  check(!anyDuplicated(seeds) && !anyNA(seeds), length(seeds), " different seeds of ", length(steps), " steps")
  plan <- run("chunk_plan.R", SIM_PLAN = "table")$output
  json <- run("chunk_plan.R", SIM_CELLS = "one12_", SIM_CHUNK = 8, SIM_DATASETS = 20, SIM_DATASETS_MISFIT = 3)$output
  check(grepl("31 jobs, 544 blocks, 31 cells", plan) && startsWith(json, '{"include":[{"cell":"p1_one12_ord2","from":1,"to":8},') &&
          grepl('{"cell":"p1_one12_ord2","from":17,"to":20}', json, fixed = TRUE), "chunk_plan.R: 31 jobs, 544 blocks; chunks of 8 blocks")

  id   <- "p1_three12_ord3"
  few  <- 3L
  chunk <- function(out, from, to, workers, ...) {
    run("run_chunk.R", SIM_OUT = out, SIM_CELL = id, SIM_FROM = from, SIM_TO = to, SIM_WORKERS = workers, SIM_FEW = few, ...)
    readRDS(chunk_file(out, id, from, to))$blocks
  }
  a <- chunk("results_a", 1L, 3L, 1L)
  # The same blocks in two chunks, with two processes and another library that holds the same lavaan
  lib <- file.path(root, "lib")
  dir.create(lib)
  invisible(file.copy(find.package("lavaan"), lib, recursive = TRUE))
  b <- c(chunk("results_b", 1L, 2L, 2L), chunk("results_b", 3L, 3L, 2L, SIM_LAVAAN_LIB = lib))
  check(identical(no_time(a), no_time(b)), "blocks 1 to 3: one chunk with 1 process and two chunks with 2 processes, one of them with SIM_LAVAAN_LIB")
  wrong <- run("run_chunk.R", SIM_OUT = "results_c", SIM_CELL = id, SIM_FROM = 1, SIM_TO = 1, SIM_LAVAAN_LIB = root, expect_error = TRUE)
  check(wrong$status != 0L && grepl("SIM_LAVAAN_LIB is not a library", wrong$output), "a wrong SIM_LAVAAN_LIB is refused")
  wrong <- run("run_chunk.R", SIM_OUT = "results_c", SIM_CELL = id, SIM_FROM = 1, SIM_TO = 21, expect_error = TRUE)
  check(wrong$status != 0L && grepl("SIM_FROM <= SIM_TO <= 20", wrong$output), "blocks that the cell does not have are refused")

  batches <- formals(pf_distance)$batch
  formals(pf_distance)$batch <- 777L
  one <- pf_block(cell_of(id), 2L, few)
  formals(pf_distance)$batch <- batches
  check(identical(no_time(list(one)), no_time(a[2L])), "block 2 in this process with batches of 777 patterns")
  more  <- pf_block(cell_of(id), 2L, 7L)
  apart <- function(x, slow) lapply(x[c("level", "power")], function(t) {
    t <- t[(t$reference %in% c("post", "ctad")) == slow, ]
    rownames(t) <- NULL
    t
  })
  check(identical(apart(one, FALSE), apart(more, FALSE)) && identical(one$rule4, more$rule4) && !identical(apart(one, TRUE), apart(more, TRUE)),
        "7 instead of 3 persons per group change `post` and `ctad` only")
  again <- run("run_chunk.R", SIM_OUT = "results_a", SIM_CELL = id, SIM_FROM = 1, SIM_TO = 3, SIM_FEW = few)
  other <- run("run_chunk.R", SIM_OUT = "results_a", SIM_CELL = id, SIM_FROM = 1, SIM_TO = 3, SIM_FEW = few + 1L, expect_error = TRUE)
  check(grepl("already done", again$output) && other$status != 0L && grepl("other settings", other$output),
        "a chunk that exists is not computed again, and not with other settings")

  refuse <- function(change, pattern, label, blocks = 3) {
    file <- chunk_file("results_b", id, 1L, 2L)
    keep <- readRDS(file)
    change(file, keep)
    r <- run("summarise.R", SIM_OUT = "results_b", SIM_DATASETS = blocks, expect_error = TRUE)
    saveRDS(keep, file)
    unlink(chunk_file("results_b", id, 2L, 3L))
    check(r$status != 0L && grepl(pattern, r$output) && !file.exists(file.path(root, "results_b", "level.csv")), "summarise.R refuses ", label)
  }
  edit <- function(f, x, ...) saveRDS(utils::modifyList(x, list(...)), f)
  refuse(function(f, x) unlink(f), "blocks 1, 2 are missing", "a missing chunk")
  refuse(function(f, x) NULL, "blocks 4, 5, .* are missing", "a cell without its last blocks", blocks = 300)
  refuse(function(f, x) {
    x$blocks[[1L]]$block <- 3L
    x$blocks <- x$blocks[2:1]
    x$from <- 2L
    x$to   <- 3L
    saveRDS(x, chunk_file("results_b", id, 2L, 3L))
  }, "blocks 2, 3 occur more than once", "blocks that occur twice")
  refuse(function(f, x) {
    x$blocks <- rev(x$blocks)
    saveRDS(x, f)
  }, "does not hold exactly the blocks", "a chunk with other blocks than it says")
  refuse(function(f, x) edit(f, x, versions = list(lavaan = "0.0")), "differ in the version of lavaan", "another version of lavaan")
  refuse(function(f, x) edit(f, x, versions = list(mgcv = "0.0")), "differ in the version of mgcv", "another version of mgcv")
  refuse(function(f, x) edit(f, x, versions = list(code = "0")), "differ in the code", "other code")
  refuse(function(f, x) edit(f, x, few = 4L), "differ in SIM_FEW", "another number of persons with `post` and `ctad`")
  run("summarise.R", SIM_OUT = "results_a", SIM_DATASETS = 3)
  run("summarise.R", SIM_OUT = "results_b", SIM_DATASETS = 3)
  same <- vapply(c("level.csv", "power.csv", "corrected.csv", "rules.csv"), function(f) {
    identical(readLines(file.path(root, "results_a", f)), readLines(file.path(root, "results_b", f)))
  }, NA)
  check(all(same), "the tables of both divisions into chunks are the same")
}

if (wants("6")) {
  cat("\n6. summarise.R against a calculation by hand from invented blocks\n")
  set.seed(21)
  SIZE <- 400L                                           # reference persons and persons per group in a block
  REFS <- c("chisq", "pop", "scaled", "post", "ctad")
  shares <- stats::pnorm(c(-2, -1, 0, 1, 2, Inf)) - stats::pnorm(c(-Inf, -2, -1, 0, 1, 2))
  invent <- function(cell) {
    q     <- PF_MODELS[[cell$model]][1L]
    kinds <- c("random", "half", if (q > 1) "one_factor")
    tests <- expand.grid(reference = REFS, statistic = c("overall", if (q > 1) "all_bh"), stringsAsFactors = FALSE)
    # A rate for every test and group, so that some cells keep the level and others do not
    base <- matrix(pmax(stats::rnorm(nrow(tests) * 6L, 0.05, c(0.001, 0.02)[1L + (seq_len(nrow(tests)) %% 5 != 3)]), 0.002), nrow(tests))
    if (stats::runif(1L) < 0.4) base <- base + stats::runif(1L, -0.03, 0.03)
    base  <- pmin(pmax(base, 0.002), 0.5)
    truth <- NULL                                        # complete values for rule 4
    out <- lapply(seq_len(cell$blocks), function(b) {
      wobble <- stats::rnorm(1L, 0, 0.004)
      count  <- function(n, p) stats::rbinom(length(n), n, pmin(pmax(p + wobble, 0), 1))
      level <- do.call(rbind, lapply(c("all", if (q > 1) "distance", "score"), function(by) {
        size <- c(all = 1L, distance = 4L, score = 6L)[[by]]
        g <- expand.grid(test = seq_len(nrow(tests)), group = 1:6, sub = seq_len(size))
        n <- if (by == "all") rep(SIZE, nrow(g)) else rep(as.vector(t(stats::rmultinom(6L, SIZE, seq_len(size)))), each = nrow(tests))
        p <- base[cbind(g$test, g$group)] * (if (by == "distance") c(1, 1.05, 0.95, 2)[g$sub] else 1)
        x <- data.frame(tests[g$test, ], by = by, group = g$group, sub = g$sub, n = n, p05 = count(n, p), p01 = count(n, p / 5),
                        low = if (cell$type == "cont") NA else count(n, p))
        x[x$n > 0, ]
      }))
      g <- expand.grid(test = seq_len(nrow(tests)), group = 1:6, kind = kinds, stringsAsFactors = FALSE)
      n <- as.vector(stats::rmultinom(1L, SIZE, shares))[g$group]
      p <- 0.3 + g$group / 20 + 0.05 * (tests$statistic[g$test] == "all_bh") * (g$kind == "one_factor")
      power <- data.frame(tests[g$test, ], kind = g$kind, group = g$group, n = n, p05 = count(n, p), p01 = count(n, p / 3), low = NA,
                          same = count(n, p) + 0.25)
      power <- power[power$n > 0, ]
      rule4 <- if (cell$type != "cont") lapply(c(pop = "pop", scaled = "scaled"), function(r) {
        full <- list(reference = round(stats::rchisq(SIZE * 5L, 5), 1),
                     level = round(stats::rchisq(SIZE * 6L, 5) * rep(seq(0.8, 1.2, length.out = 6), each = SIZE), 1),
                     random = round(stats::rchisq(SIZE, 5) * 2.5, 1))
        truth[[r]] <<- c(truth[[r]], list(full))
        limit <- min(sort(full$reference, decreasing = TRUE)[seq_len(SIZE / 2)])
        list(limit = limit, reference = full$reference[full$reference >= limit], level = full$level[full$level >= limit],
             group = rep(1:6, each = SIZE)[full$level >= limit], random = full$random[full$random >= limit])
      })
      if (!is.null(rule4)) rule4$n <- c(reference = SIZE * 5L, group = SIZE, random = SIZE)
      if (cell$exact) {
        w <- shares / SIZE                               # shares of the population instead of numbers of persons
        for (column in c("n", "p05", "p01", "low")) level[[column]] <- level[[column]] * w[level$group]
        follow <- stats::rexp(200L)
        rule4  <- lapply(c(pop = 1, scaled = 1), function(i) {
          data.frame(p = stats::runif(200L)^2, follow = follow / sum(follow), random = rep(1 / 200, 200L))
        })
        truth <<- rule4
      }
      list(block = b, level = level, power = power, rule4 = rule4, sec = c(a = 1, b = 2))
    })
    list(blocks = out, truth = truth)
  }
  dir.create(file.path(root, "results_i", "chunks", "sub"), recursive = TRUE)
  invented <- lapply(stats::setNames(nm = cells$id), function(i) {
    cell <- cell_of(i)
    x    <- invent(cell)
    for (part in unname(split(seq_len(cell$blocks), (seq_len(cell$blocks) - 1L) %/% 12L))) {
      saveRDS(list(cell = cell, few = 5L, versions = list(lavaan = "0", mgcv = "0", code = "x"),
                   platform = list(R = "R", os = "os", lavaan_ref = ""),
                   from = part[1L], to = part[length(part)], blocks = x$blocks[part]),
              file.path(dirname(chunk_file("results_i", i, 1L, 1L)), if (part[1L] > 1L) "sub" else ".", sprintf("%s_%d.rds", i, part[1L])))
    }
    x
  })
  shown <- run("summarise.R", SIM_OUT = "results_i")$output
  read  <- function(f) utils::read.csv(file.path(root, "results_i", f))
  tables <- lapply(c(level = "level.csv", power = "power.csv", corrected = "corrected.csv", rules = "rules.csv",
                     chunks = "chunks.csv"), read)
  close_to <- function(x, y) all(is.na(x) == is.na(y)) && all(abs(x - y) < 1e-8, na.rm = TRUE)

  # Weighted rate of some rows of the blocks, with loops: the persons of group g count shares[g] / (their number)
  weighted <- function(blocks, column, keep) {
    top <- bottom <- numeric(length(blocks))
    for (b in seq_along(blocks)) {
      x <- blocks[[b]]$level
      for (i in which(keep(x))) {
        total  <- x$n[x$reference == x$reference[i] & x$statistic == x$statistic[i] & x$by == "all" & x$group == x$group[i]]
        top[b]    <- top[b] + shares[x$group[i]] / total * x[[column]][i]
        bottom[b] <- bottom[b] + shares[x$group[i]] / total * x$n[i]
      }
    }
    rate  <- sum(top) / sum(bottom)
    B     <- length(blocks)
    c(rate, if (B > 1) sqrt(sum((top - rate * bottom)^2) * B / (B - 1)) / sum(bottom) else NA)
  }
  some <- c("p1_one06_ord3", "p1_one12_ord2", "p1_three12_ord5", "p1_five20_ord3", "p1_three12_cont", "p1_one12_cont")
  hand <- list()                                         # kept and largest deviation, for rule 1
  compare_level <- function(i, reference, statistic) {
    x   <- invented[[i]]$blocks
    row <- tables$level[tables$level$cell == i & tables$level$reference == reference & tables$level$statistic == statistic, ]
    is  <- function(by, group = 1:6, sub = 1:6) function(d) {
      d$reference == reference & d$statistic == statistic & d$by == by & d$group %in% group & d$sub %in% sub
    }
    several  <- grepl("three|five", i)
    all      <- weighted(x, "p05", is("all"))
    trait    <- sapply(1:6, function(g) weighted(x, "p05", is("all", group = g)))
    distance <- sapply(1:4, function(s) if (several) weighted(x, "p05", is("distance", sub = s)) else c(NA, NA))
    score    <- sapply(1:6, function(s) weighted(x, "p05", is("score", sub = s)))
    deviation <- max(abs(c(trait[1, ], if (several) distance[1, ]) - 0.05))
    # kept: .04 to .06 overall, .025 to .075 in the inner groups
    rates <- rbind(c(all, 0.04, 0.06), cbind(t(trait[, 2:5]), 0.025, 0.075), if (several) cbind(t(distance[, 1:3]), 0.025, 0.075))
    ok    <- rates[, 1] - rates[, 3] > -1e-9 & rates[, 1] - rates[, 4] < 1e-9     # 10 of 400 persons are exactly .025
    can   <- function(by) rates[, 1] + by * 2 * rates[, 2]
    edge  <- (can(-1) <= rates[, 3] & can(1) >= rates[, 3]) | (can(-1) <= rates[, 4] & can(1) >= rates[, 4])
    kept  <- all(ok)
    near  <- if (anyNA(rates)) FALSE else if (kept) any(edge) else all(edge[!ok])
    list(kept = kept, near = near, deviation = deviation,
         same = nrow(row) == 1L && close_to(unlist(row[c("rate", "se")]), all) && close_to(unlist(row[paste0("trait_", 1:6)]), trait[1, ]) &&
           close_to(unlist(row[paste0("distance_", 1:4)]), as.numeric(distance[1, ])) && close_to(unlist(row[paste0("score_", 1:6)]), score[1, ]) &&
           close_to(c(row$rate_01, row$low), c(weighted(x, "p01", is("all"))[1], if (grepl("cont", i)) NA else weighted(x, "low", is("all"))[1])) &&
           close_to(row$max_deviation, deviation) && row$kept == kept && row$near_limit == near)
  }
  for (i in some) {
    several <- grepl("three|five", i)
    x <- lapply(REFS, function(r) lapply(c("overall", if (several) "all_bh"), function(s) compare_level(i, r, s)))
    x <- unlist(x, recursive = FALSE)
    check(all(vapply(x, `[[`, NA, "same")), sprintf("%-16s level.csv: %d tests, kept %d, near_limit %d", i, length(x),
                                                    sum(vapply(x, `[[`, NA, "kept")), sum(vapply(x, `[[`, NA, "near"))))
    p <- tables$power[tables$power$cell == i, ]
    agree <- vapply(seq_len(nrow(p)), function(r) {
      d <- lapply(invented[[i]]$blocks, function(b) {
        b$power[b$power$reference == p$reference[r] & b$power$statistic == p$statistic[r] & b$power$kind == p$kind[r], ]
      })
      total <- function(column) vapply(d, function(d) sum(d[[column]]), 0)
      n   <- total("n")
      B   <- length(d)
      se  <- function(x) if (B > 1) sqrt(B / (B - 1) * sum((x - sum(x) / sum(n) * n)^2)) / sum(n) else NA
      all <- do.call(rbind, d)
      by  <- vapply(1:6, function(g) if (any(all$group == g)) sum(all$p05[all$group == g]) / sum(all$n[all$group == g]) else NA_real_, 0)
      close_to(c(p$power[r], p$se[r], p$power_same[r], p$se_same[r]),
               c(sum(all$p05) / sum(n), se(total("p05")), sum(all$same) / sum(n), se(total("same")))) &&
        close_to(unlist(p[r, paste0("trait_", 1:6)]), by)
    }, NA)
    check(all(agree), sprintf("%-16s power.csv: %d tests and kinds", i, nrow(p)))
  }
  # The linearized standard error against the jackknife, which leaves out one block at a time
  x    <- invented$p1_three12_ord5$blocks
  keep <- function(d) d$reference == "pop" & d$statistic == "overall" & d$by == "distance" & d$sub == 4
  left <- vapply(seq_along(x), function(b) weighted(x[-b], "p05", keep)[1L], 0)
  jack <- sqrt(19 / 20 * sum((left - mean(left))^2))
  check(abs(weighted(x, "p05", keep)[2L] / jack - 1) < 0.02, sprintf(paste0("standard error of a rate in a group of unequal ",
                                                                            "size %.5f, jackknife %.5f"),
                                                                     weighted(x, "p05", keep)[2L], jack))

  ordinal <- cells$id[cells$type != "cont"]
  one <- sapply(REFS, function(r) {
    h <- lapply(ordinal, compare_level, reference = r, statistic = "overall")
    c(kept = sum(vapply(h, `[[`, NA, "kept")), deviation = mean(vapply(h, `[[`, 0, "deviation")))
  })
  rule <- function(k, r, m) with(tables$rules, value[rule == k & reference == r & measure == m])
  best <- c("scaled", "post", "ctad")
  best <- best[order(-one["kept", best], one["deviation", best])]
  goes <- vapply(best, function(r) rule(1, r, "goes_on"), 0) == 1
  check(all(vapply(REFS, function(r) close_to(c(rule(1, r, "kept"), rule(1, r, "mean_deviation")), one[, r]) && rule(1, r, "cells") == 26, NA)) &&
          identical(unname(goes), c(TRUE, one[["kept", best[2L]]] >= 13, FALSE)),
        "rule 1: level kept in ", paste(REFS, one["kept", ], collapse = ", "), " of 26 cells; goes on: ", toString(best[goes]))

  wide <- cells$id[grepl("three12_|three24_", cells$id) & cells$type != "cont"]
  gain <- vapply(wide, function(i) {
    d <- vapply(invented[[i]]$blocks, function(b) {
      x <- b$power[b$power$reference == "scaled" & b$power$kind == "one_factor", ]
      c(sum(x$p05[x$statistic == "all_bh"]) - sum(x$p05[x$statistic == "overall"]), sum(x$n[x$statistic == "overall"]))
    }, numeric(2L))
    c(sum(d[1L, ]) / sum(d[2L, ]), stats::sd(d[1L, ]) / SIZE / sqrt(20))
  }, numeric(2L))
  check(length(wide) == 9L && close_to(c(rule(3, "scaled", "gain_one_factor"), rule(3, "scaled", "gain_one_factor_se")),
                                       c(mean(gain[1L, ]), sqrt(sum(gain[2L, ]^2)) / 9)),
        sprintf("rule 3: 9 cells, mean gain %.4f, standard error %.4f", mean(gain[1L, ]), sqrt(sum(gain[2L, ]^2)) / 9))

  # Rule 4 from the complete values, without any shortcut, with other random numbers: equal within the Monte Carlo error
  for (i in c("p1_three12_ord5", "p1_one06_ord3")) for (r in c("pop", "scaled")) {
    truth <- invented[[i]]$truth[[r]]
    if (is.data.frame(truth)) {
      follow <- function(n) truth$p[sample(nrow(truth), n, TRUE, truth$follow)]
      random <- function(n) truth$p[sample(nrow(truth), n, TRUE)]
    } else {
      sim   <- unlist(lapply(truth, `[[`, "reference"))
      p_of  <- function(v) vapply(v, function(v) (1 + sum(sim >= v - 1e-9)) / (1 + length(sim)), 0)
      p_lev <- matrix(p_of(unlist(lapply(truth, `[[`, "level"))), 6L * SIZE)            # persons of a block x blocks
      p_ran <- p_of(unlist(lapply(truth, `[[`, "random")))
      follow <- function(n) p_lev[cbind((sample(6L, n, TRUE, shares) - 1L) * SIZE + sample(SIZE, n, TRUE), sample(20L, n, TRUE))]
      random <- function(n) sample(p_ran, n, TRUE)
    }
    x <- replicate(1000L, {
      p <- c(random(100L), follow(900L))
      unlist(lapply(c("none", "holm", "BH"), function(m) {
        hit <- stats::p.adjust(p, m) <= 0.05
        c(sum(hit[1:100]), sum(hit[101:1000]))
      }))
    })
    z <- vapply(1:3, function(m) {
      row  <- tables$corrected[tables$corrected$cell == i & tables$corrected$reference == r, ][m, ]
      hit  <- x[2L * m - 1L, ]
      miss <- x[2L * m, ]
      wrong <- if (sum(hit)) sum(miss) / sum(hit + miss) else NA
      se   <- c(stats::sd(hit) / 100, stats::sd(miss - wrong * (hit + miss)) / mean(hit + miss), stats::sd(miss > 0)) / sqrt(1000) * sqrt(2)
      d    <- c(row$found - mean(hit) / 100, row$wrong_share - wrong, row$any_wrong - mean(miss > 0))
      max(abs(ifelse(d == 0, 0, d / pmax(se, 1e-4))), na.rm = TRUE)
    }, 0)
    check(max(z) < 4.5, sprintf(paste0("rule 4, %-15s %-6s found, share of wrong flags, any wrong flag; without correction, ",
                                       "Holm, Benjamini-Hochberg: largest difference %.1f standard errors (found %s)"),
                                i, r, max(z), show(c(mean(x[1L, ]), mean(x[3L, ]), mean(x[5L, ])) / 100)))
  }
  shares_found <- function(r, m) with(tables$corrected, vapply(ordinal, function(i) found[cell == i & reference == r & correction == m], 0))
  ratio <- sapply(c("pop", "scaled"), function(r) sapply(c("none", "holm", "bh"), function(m) sum(shares_found(r, m)) / sum(shares_found(r, "none"))))
  given <- sapply(c("pop", "scaled"), function(r) sapply(c("none", "holm", "bh"), function(m) rule(4, r, paste0(m, "_found_ratio"))))
  check(close_to(given, ratio), "rule 4: mean share found divided by that without a correction, 26 cells; Holm ", show(ratio["holm", ]),
        ", Benjamini-Hochberg ", show(ratio["bh", ]), " (`pop`, `scaled`)")
  check(nrow(tables$chunks) == 4L + 2L * 27L && all(tables$chunks$sec_per_block == 3), "chunks.csv: ", nrow(tables$chunks), " chunks, those of a subdirectory too")
}

unlink(root, recursive = TRUE)
cat("\nAll checks", if (length(args)) paste("of section", paste(args, collapse = " ")), "passed.\n")
