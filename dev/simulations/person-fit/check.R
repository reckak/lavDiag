# Checks of the code (output in check.log, list in README.md, "Order of work"): sections 1 to 6 are about part 1, 7 to 14
# about parts 2 to 4. Stops at the first check that fails.
#   Rscript dev/simulations/person-fit/check.R <section 1 to 14> [<items, section 2>]
# Without arguments all sections run one after another. check.log is put together from single sections, several of which
# can run at the same time (each at most 3 processes, about 2 minutes). Results of the scripts are written to a
# temporary directory. With SIM_LAVAAN_LIB, a library that holds another lavaan, sections 1 and 4 show what changes;
# check_fork.log holds them for the maintainer's fork.

source(file.path("dev", "simulations", "person-fit", "common.R"))
for (f in PF_CODE[-1L]) source(f)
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
all_cells <- pf_cells()
cells     <- all_cells[all_cells$part == 1L, ]           # sections 1 to 6 are about part 1
cell_of   <- function(id) all_cells[all_cells$id == id, ]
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
  plan <- run("chunk_plan.R", SIM_PLAN = "table", SIM_CELLS = "^p1_")$output
  json <- run("chunk_plan.R", SIM_CELLS = "^p1_one12_", SIM_CHUNK = 8, SIM_DATASETS = 20, SIM_DATASETS_MISFIT = 3)$output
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

if (wants("7")) {
  cat("\n7. Cells and seeds of parts 2 to 4; part 1 is unchanged\n")
  log <- readLines(file.path(PF_DIR, "design_checks.log"))
  log <- log[seq(grep("^6\\. Cells", log), length(log))][3:8]
  new <- all_cells[all_cells$part > 1L, ]
  tab <- do.call(rbind, lapply(split(new, new$block), function(x) {
    c(nrow(x), sum(x$type != "cont"), sum(x$refit), sum(x$blocks))
  }))
  blocks  <- "^2a level|^2b kinds|^2c shares|^2d scales|^3 missing|^4 assumptions"
  planned <- t(vapply(strsplit(sub(blocks, "", log), " +"), function(x) as.numeric(x[2:5]), numeric(4L)))
  check(identical(rownames(tab), sub(" .*", "", log)) && all(tab == planned) && nrow(new) == 205L,
        "205 cells; by block (", toString(rownames(tab)), "): cells ", toString(tab[, 1L]),
        "; ordinal or mixed ", toString(tab[, 2L]), "; fitted again ", toString(tab[, 3L]),
        "; datasets ", toString(tab[, 4L]), ", as in design_checks.log")
  design <- new[setdiff(names(new), c("id", "idx"))]
  check(!anyDuplicated(all_cells$id) && !any(grepl("[^A-Za-z0-9_]", all_cells$id)) && !anyDuplicated(design) &&
          sum(new$refit) == 44L && sum(new$block == "2a" & new$type != "cont") == 30L,
        "different ids of letters, digits and _, different designs; 44 cells with refits, 30 ordinal or mixed ones ",
        "in 2a")
  examples <- c("p2_one12_ord5_N1000_random10", "p2_one12_ord5_N300_none", "p3_three12_cont_N300_random10_mcar15",
                "p3_one12_ord5_N1000_none_mar", "p4_one12_cont_t5")
  check(all(examples %in% new$id), "ids such as ", toString(examples))

  tracked <- lapply(c(level = "level", power = "power"), function(f) {
    utils::read.csv(file.path(PF_DIR, "results_part1", paste0(f, ".csv")))
  })
  check(identical(cells$id, unique(tracked$level$cell)) && identical(all_cells$id[1:31], cells$id) &&
        identical(cells$idx, 1:31),
        "part 1: the 31 cells and their numbers are those of results_part1/level.csv")
  steps <- c(1:5, 20L + seq_along(PF_KINDS))
  one   <- unlist(lapply(1:31, function(i) lapply(1:20, function(b) 1e8 + i * 1e5 + b * 100 + steps)))
  same  <- unlist(lapply(1:31, function(i) lapply(1:20, function(b) {
    pf_seed(cells[i, ], b, c(PF_STEPS[1:5], 20 + seq_along(PF_KINDS)))
  })))
  two   <- unlist(lapply(seq_len(nrow(new)), function(i) lapply(seq_len(new$blocks[i]), function(b) {
    pf_seed(new[i, ], b, PF_ANALYSIS_STEPS)
  })))
  data  <- unique(new[c("model", "N", "blocks")])
  three <- unlist(lapply(seq_len(nrow(data)), function(i) lapply(seq_len(data$blocks[i]), function(b) {
    pf_data_seed(data[i, ], b, c(PF_DATA_STEPS[1:3], PF_DATA_STEPS[["kinds"]] + seq_along(PF_KINDS)))
  })))
  check(all(one == same) && !anyDuplicated(c(one, two, three)) && !anyNA(c(two, three)),
        "seeds of part 1 as before; ", length(two), " seeds of analyses and ", length(three),
        " of data, all different, also from part 1")

  exact <- pf_exact_cell(cell_of("p1_one06_ord3"))
  l  <- exact$level[exact$level$by == "all", ]
  t1 <- tracked$level[tracked$level$cell == "p1_one06_ord3", ]
  part <- diff(stats::pnorm(c(-Inf, -2:2, Inf)))         # weights of the groups in summarise.R
  a  <- vapply(t1$reference, function(r) {
    x <- l[l$reference == r, ]
    c(sum(part * x$p05 / x$n), x$p05 / x$n, sum(part * x$p01 / x$n))
  }, numeric(8L))
  p  <- tracked$power[tracked$power$cell == "p1_one06_ord3", ]
  b  <- mapply(function(r, k) {
    x <- exact$power[exact$power$reference == r & exact$power$kind == k, ]
    c(sum(x$p05), sum(x$same))
  }, p$reference, p$kind)
  off <- c(max(abs(a - t(t1[c("rate", paste0("trait_", 1:6), "rate_01")]))),
           max(abs(b - t(p[c("power", "power_same")])), na.rm = TRUE))
  check(max(off) < 1e-9 && identical(is.na(unname(b[2L, ])), is.na(p$power_same)),
        sprintf(paste0("pf_exact_cell() for p1_one06_ord3 against results_part1/: %d rates of level.csv, largest ",
                       "difference %.0e; %d of power.csv, %.0e"),
                length(a), off[1L], length(b), off[2L]))
  plan <- run("chunk_plan.R", SIM_PLAN = "table", SIM_CELLS = "^p[234]_", SIM_CHUNK = 300)$output
  check(grepl("205 jobs, 30300 blocks, 205 cells", plan), "chunk_plan.R: 205 jobs with SIM_CHUNK = 300")
  wrong <- run("chunk_plan.R", expect_error = TRUE)
  check(wrong$status != 0L && grepl("334 jobs, GitHub allows 256", wrong$output),
        "chunk_plan.R refuses more jobs than GitHub allows")
}

if (wants("8")) {
  cat("\n8. Data of parts 2 to 4\n")
  sample_of <- function(id, dataset = 1L) pf_sample(cell_of(id), dataset)
  for (model in c("one12", "three12")) {
    get  <- function(rest, dataset = 1L) sample_of(paste0("p2_", model, "_", rest), dataset)
    cont <- get("cont_N1000_none")
    types <- c("ord2", "ord3", "ord5", "ord5s", "mixed")
    ok <- vapply(types, function(type) {
      x   <- get(paste0(type, "_N1000_none"))
      tau <- pf_population(model, type)$tau
      z   <- vapply(1:12, function(j) {
        if (is.null(tau[[j]])) cont$y[, j] else rowSums(outer(cont$y[, j], tau[[j]], ">=")) + 1
      }, numeric(1000L))
      identical(x$eta, cont$eta) && all(x$y == z) && !any(x$away)
    }, NA)
    check(all(ok), model, ": the same factor values and latent responses for cont, ", toString(types))
    none <- get("ord5_N1000_none")
    kinds <- c("random", "half", "midpoint", "reversed", "straight_rev", "extreme", "agree_rev",
               if (model == "three12") "one_factor")
    ok <- vapply(kinds, function(kind) {
      x <- get(sprintf("ord5_N1000_%s10", kind))
      identical(x$eta, none$eta) && identical(which(x$away), 1:100) &&
        identical(x$y[-(1:100), ], none$y[-(1:100), ]) && any(x$y[1:100, ] != none$y[1:100, ])
    }, NA)
    check(all(ok), model, " ord5: 10% deviating persons are the first 100, all others as without them (",
          toString(kinds), ")")
    ok <- vapply(c("random", "half"), function(kind) vapply(c("cont", "ord5"), function(type) {
      x <- lapply(c(5, 10, 20, 30), function(s) get(sprintf("%s_N1000_%s%d", type, kind, s)))
      all(vapply(x, function(d) identical(d$y[d$away, ], x[[4L]]$y[which(d$away), ]), NA)) &&
        identical(vapply(x, function(d) sum(d$away), 0L), c(50L, 100L, 200L, 300L))
    }, NA), logical(2L))
    check(all(ok), model,
          ": 50, 100, 200 and 300 persons with `random` or `half`; those of a smaller share are part of the larger one")
    a <- get("cont_N1000_random30")$y[1:300, ]
    b <- get("ord5_N1000_random30")$y[1:300, ]
    cuts <- pf_population(model, "ord5")$tau
    check(all(vapply(1:12, function(j) all(findInterval(a[, j], cuts[[j]]) + 1 == b[, j]), NA)),
          model, ": random answers to continuous items lie in the intervals of the categories chosen with ord5")
  }

  over <- function(names, fun) lapply(stats::setNames(nm = names), fun)
  gone_of <- function(model, type, who, missing) lapply(1:20, function(d) {
    x    <- sample_of(sprintf("p3_%s_%s_N1000_%s_%s", model, type, who, missing), d)
    full <- sample_of(sprintf("p2_%s_%s_N1000_%s", model, type, who), d)
    stopifnot(identical(x$eta, full$eta), identical(x$y[!is.na(x$y)], full$y[!is.na(x$y)]))
    first <- full$y[, 1L]
    if (type == "cont") first <- findInterval(first, pf_population(model, "cont")$cuts[[1L]]) + 1
    list(na = is.na(x$y), first = first)
  })
  gone <- over(c("one12", "three12"), function(model) over(c("cont", "ord5"), function(type) {
    over(c("none", "random10"), function(who) over(PF_MISSING, function(missing) gone_of(model, type, who, missing)))
  }))
  each <- unlist(unlist(gone, recursive = FALSE), recursive = FALSE)       # one element per model, type and who
  na_of <- function(x, missing) do.call(rbind, lapply(x[[missing]], `[[`, "na"))
  check(all(vapply(each, function(x) all(na_of(x, "mcar30") | !na_of(x, "mcar15")), NA)) &&
          all(vapply(c("one12", "three12"), function(m) all(vapply(c("mcar15", "mcar30"), function(k) {
            a <- na_of(gone[[m]]$cont$none, k)
            identical(a, na_of(gone[[m]]$ord5$none, k)) && identical(a, na_of(gone[[m]]$ord5$random10, k))
          }, NA)), NA)),
        "complete data as in part 2, 20 datasets of 8 cells; what is missing with mcar15 is missing with mcar30; ",
        "mcar does not depend on items or persons")
  z <- unlist(lapply(each, function(x) c((mean(na_of(x, "mcar15")) - 0.15) / sqrt(0.15 * 0.85 / 240000),
                                         (mean(na_of(x, "mcar30")) - 0.3) / sqrt(0.3 * 0.7 / 240000))))
  share <- vapply(c("mcar15", "mcar30"), function(k) mean(na_of(each[[1L]], k)), 0)
  check(max(abs(z)) < 4, "mcar15 and mcar30: shares ", show(share, 4),
        sprintf(", largest z of %d %.2f", length(z), max(abs(z))))
  mar <- lapply(each, function(x) {
    na    <- na_of(x, "mar")
    first <- unlist(lapply(x$mar, `[[`, "first"))
    list(never = !any(na[, 1:2]), share = tapply(rowMeans(na[, -(1:2)]), first, mean), n = tabulate(first, 5L) * 10)
  })
  prob <- c(0.1, 0.1, 0.25, 0.4, 0.4)
  z    <- unlist(lapply(mar, function(x) (x$share - prob) / sqrt(prob * (1 - prob) / x$n)))
  check(all(vapply(mar, `[[`, NA, "never")) && max(abs(z)) < 4,
        "mar: items 1 and 2 are always answered; share of missing answers by the answer to item 1 ",
        show(mar[[3L]]$share), sprintf(" (%s), largest z of %d %.2f", names(mar)[3L], length(z), max(abs(z))))

  cat("   Violations, 100 datasets with 1000 persons\n")
  pooled <- function(id) {
    x <- lapply(1:100, function(d) sample_of(id, d))
    list(y = do.call(rbind, lapply(x, `[[`, "y")), eta = do.call(rbind, lapply(x, `[[`, "eta")),
         style = unlist(lapply(x, `[[`, "style")))
  }
  ks <- function(x, cdf) {                               # Kolmogorov's distance times sqrt(n); P(> 1.95) = .001
    u <- sort(cdf(x))
    max(abs(u - (seq_along(u) - 0.5) / length(u))) * sqrt(length(u))
  }
  t5   <- function(x) stats::pt(x / sqrt(3 / 5), 5)
  chi4 <- function(x) stats::pchisq(4 + sqrt(8) * x, 4)
  moments <- function(x) sprintf("mean %.3f, variance %.3f, skewness %.2f", mean(x), stats::var(x),
                                 mean((x - mean(x))^3) / stats::sd(x)^3)
  for (model in c("one12", "three12")) {
    par <- pf_population(model, "cont")
    n   <- 100000L
    p2  <- pooled(paste0("p2_", model, "_cont_N1000_none"))
    id  <- function(type, violation) paste("p4", model, type, violation, sep = "_")
    errors <- function(x) (x$y - x$eta[, par$factor] * rep(par$lambda, each = n)) / rep(sqrt(par$theta), each = n)
    for (v in c("t5", "skew_errors")) {
      x <- pooled(id("cont", v))
      e <- errors(x)
      k <- vapply(1:12, function(j) ks(e[, j], if (v == "t5") t5 else chi4), 0)
      r <- stats::cor(cbind(e, x$eta))
      check(identical(x$eta, p2$eta) && max(k) < 2.3 && max(abs(r[1:12, ] - diag(1, 12L, ncol(r)))) < 0.02 &&
              all(vapply(1:12, function(j) !is.unsorted(e[order(errors(p2)[, j]), j]), NA)),
            sprintf(paste0("%-7s %-12s item 1: %s; distance from the distribution times sqrt(n) at most %.2f, ",
                           "correlations at most %.3f; the order of the normal errors is kept"),
                    model, v, moments(e[, 1L]), max(k), max(abs(r[1:12, ] - diag(1, 12L, ncol(r))))))
    }
    x <- pooled(id("cont", "skew_factors"))
    o <- pooled(id("ord5", "skew_factors"))
    k <- apply(x$eta, 2L, ks, cdf = chi4)
    check(max(k) < 2.3 && max(abs(errors(x) - errors(p2))) < 1e-9 && identical(x$eta, o$eta) &&
            all(o$y == vapply(1:12, function(j) findInterval(x$y[, j], par$cuts[[j]]) + 1, numeric(n))),
          sprintf(paste0("%-7s skew_factors: %s; distance times sqrt(n) at most %.2f; errors as in part 2, ord5 ",
                         "from the same latent responses"),
                  model, moments(x$eta[, 1L]), max(k)),
          if (ncol(x$eta) > 1L) paste("; correlations", show(stats::cor(x$eta)[lower.tri(diag(3L))])))
    log <- readLines(file.path(PF_DIR, "design_checks.log"))
    for (v in c("wrong_model", "all_agree_rev")) {
      x    <- pooled(id("cont", v))
      o    <- pooled(id("ord5", v))
      line <- grep(paste0("^   ", format(model, width = 7L),
                          if (v == "wrong_model") " size 0.3" else " agreement, SD 0.2"), log, value = TRUE)
      goal <- as.numeric(regmatches(line, gregexpr("[0-9]\\.[0-9]{3}", line))[[1L]])
      fit  <- lavaan::cfa(pf_syntax(par), data = as.data.frame(x$y), std.lv = TRUE)
      f    <- lavaan::fitMeasures(fit, c("rmsea", "cfi"))
      check(max(abs(f - goal)) < 0.004 && identical(x$eta, p2$eta) &&
              max(abs(diag(stats::cov(x$y)) - (if (v == "wrong_model") 1 else 1.04))) < 0.02 &&
              all(o$y == vapply(1:12, function(j) findInterval(x$y[, j], par$cuts[[j]]) + 1, numeric(n))),
            sprintf(paste0("%-7s %-13s RMSEA %.3f, CFI %.3f; in design_checks.log %.3f, %.3f; ord5 from the same ",
                           "latent responses"), model, v, f[1L], f[2L], goal[1L], goal[2L]))
      if (v == "all_agree_rev") {
        shift <- (x$y - p2$y) / rep(rep(c(0.2, -0.2), 6L), each = n)
        check(max(abs(shift - x$style)) < 1e-9 && ks(x$style, stats::pnorm) < 1.95 &&
                max(abs(stats::cor(x$style, cbind(x$eta, p2$y)))) < 0.015,
              sprintf(paste0("%-7s all_agree_rev: the values are those of part 2, shifted by .2 times the style, up ",
                             "and down in turn; style: mean %.3f, SD %.3f"),
                      model, mean(x$style), stats::sd(x$style)))
      }
    }
    x <- pooled(id("cont", "all_extreme"))
    o <- pooled(id("ord5", "all_extreme"))
    cats <- vapply(1:12, function(j) findInterval(x$y[, j], par$cuts[[j]]) + 1, numeric(n))
    # Expected categories with the thresholds of the person, given the style only
    z <- vapply(1:12, function(j) {
      m <- mean(par$cuts[[j]])
      P <- stats::pnorm(cbind(-Inf, m + outer(exp(-0.4 * o$style), par$cuts[[j]] - m), Inf))
      P <- P[, -1L] - P[, -6L]
      vapply(1:5, function(c) {
        off <- (o$y[, j] == c) - P[, c]
        var <- P[, c] * (1 - P[, c])
        c(sum(off) / sqrt(sum(var)), sum(off * o$style) / sqrt(sum(var * o$style^2)))
      }, numeric(2L))
    }, matrix(0, 2L, 5L))
    inside <- vapply(1:12, function(j) {                 # uniform within the category, whatever the style
      edge <- stats::pnorm(c(-Inf, par$cuts[[j]], Inf))
      u <- (stats::pnorm(x$y[, j]) - edge[cats[, j]]) / (edge[cats[, j] + 1] - edge[cats[, j]])
      c(ks(u, identity), stats::cor(u, x$style) * sqrt(n))
    }, numeric(2L))
    ends <- tapply(rowMeans(o$y == 1 | o$y == 5), findInterval(o$style, c(-1.5, 1.5)), mean)
    check(all(cats == o$y) && identical(x$style, o$style) && max(abs(z)) < 4 && max(inside[1L, ]) < 2.3 &&
            max(abs(inside[2L, ])) < 4,
          sprintf(paste0("%-7s all_extreme: shares of the categories, also in proportion to the style, largest z ",
                         "%.2f; end categories %s of the answers below -1.5, between and above 1.5 SD; same ",
                         "categories with cont, values within them %.2f, %.2f"),
                  model, max(abs(z)), show(ends), max(inside[1L, ]), max(abs(inside[2L, ]))))
    y <- sample_of(id("cont", "ord5s_as_cont"))$y
    check(identical(y, sample_of(paste0("p2_", model, "_ord5s_N1000_none"))$y) &&
            identical(sample_of(id("cont", "ord5_as_cont"))$y, sample_of(paste0("p2_", model, "_ord5_N1000_none"))$y),
          model, "   ord5_as_cont, ord5s_as_cont: the answers of part 2")
  }
}

if (wants("9")) {
  cat("\n9. One dataset with missing answers against a plain calculation person by person\n")
  # Code of its own: moments of the latent response within a category by numerical integration, a grid of all factors,
  # the quadratic form of Mansolf & Reise (2018, Eq. 9) with matrices. One table per item: grid x (category, moment)
  plain_tables <- function(est, line) lapply(seq_along(est$lambda), function(j) {
    sd <- sqrt(est$theta[j])
    vapply(line, function(e) {
      mu <- est$nu[j] + est$lambda[j] * e
      edge <- c(-Inf, est$tau[[j]], Inf)
      vapply(seq_len(length(edge) - 1L), function(c) {
        a <- max((edge[c] - mu) / sd, -9)
        b <- min((edge[c + 1] - mu) / sd, 9)
        if (a >= b) return(c(0, 0, 0))
        top <- stats::dnorm(min(max(0, a), b))
        f <- function(k) stats::integrate(function(x) x^k * stats::dnorm(x) / top, a, b, rel.tol = 1e-9)$value
        p <- f(0)
        m <- f(1) / p
        c(p * top, mu - est$nu[j] + sd * m, sd^2 * (f(2) / p - m^2))
      }, numeric(3L))
    }, matrix(0, 3L, length(est$tau[[j]]) + 1L))       # moment x category x grid
  })
  plain_setup <- function(est) {
    q     <- ncol(est$Phi)
    line  <- if (q == 1L) seq(-5, 5, 0.1) else seq(-4.5, 4.5, 0.45)
    nodes <- as.matrix(expand.grid(rep(list(line), q)))
    list(est = est, q = q, nodes = nodes, prior = exp(-rowSums((nodes %*% solve(est$Phi)) * nodes) / 2),
         at = vapply(seq_len(q), function(s) match(nodes[, s], line), integer(nrow(nodes))),
         tables = plain_tables(est, line))
  }
  # Distances of one person over all and over the answered items, scores and weights of the grid
  plain_person <- function(y, s) {
    est <- s$est
    p   <- length(y)
    w   <- s$prior
    M   <- V <- matrix(0, nrow(s$nodes), p)
    for (j in seq_len(p)) {
      f <- est$factor[j]
      if (is.na(y[j])) {
        M[, j] <- est$lambda[j] * s$nodes[, f]
        V[, j] <- est$theta[j]
      } else {
        x <- s$tables[[j]][, y[j], ][, s$at[, f]]
        w <- w * x[1L, ]
        M[, j] <- x[2L, ]
        V[, j] <- x[3L, ]
      }
    }
    w <- w / sum(w)
    L <- matrix(0, p, s$q)
    L[cbind(seq_len(p), est$factor)] <- est$lambda
    d <- function(items) {
      if (!length(items)) return(0)
      l <- L[items, , drop = FALSE]
      l <- l[, colSums(l^2) > 0, drop = FALSE]
      W <- diag(1 / est$theta[items], length(items))
      Q <- W - W %*% l %*% solve(t(l) %*% W %*% l) %*% t(l) %*% W
      m <- M[, items, drop = FALSE]
      sum(w * (rowSums((m %*% Q) * m) + drop(V[, items, drop = FALSE] %*% diag(Q))))
    }
    list(d = c(all = d(seq_len(p)), answered = d(which(!is.na(y)))), scores = colSums(w * s$nodes), w = w)
  }
  plain_answers <- function(eta, est) {
    z <- sapply(seq_along(est$lambda), function(j) est$nu[j] + est$lambda[j] * eta[, est$factor[j]] +
                stats::rnorm(nrow(eta), 0, sqrt(est$theta[j])))
    sapply(seq_along(est$lambda), function(j) rowSums(outer(z[, j], est$tau[[j]], ">=")) + 1)
  }
  # p-values of one person with replicates of the person: columns post, ctad, rows all, answered
  plain_replicates <- function(i, y, s, R) {
    set.seed(1000 + i)
    est  <- s$est
    own  <- plain_person(y[i, ], s)
    here <- !is.na(y[i, ])
    P_of <- function(j, e) {
      diff(stats::pnorm((c(-Inf, est$tau[[j]], Inf) - est$nu[j] - est$lambda[j] * e) / sqrt(est$theta[j])))
    }
    J <- function(eta) {                                 # information of the answered items
      items <- vapply(which(here), function(j) {
        e <- eta[est$factor[j]]
        P <- P_of(j, e)                                  # a category that nobody chooses there has no information
        sum(((P_of(j, e + 1e-4) - P_of(j, e - 1e-4))^2 / 4e-8 / P)[P > 1e-12])
      }, 0)
      diag(vapply(seq_len(s$q), function(f) sum(items[est$factor[here] == f]), 0), s$q)
    }
    p <- function(eta) {
      z <- plain_answers(eta, est)
      z[, !here] <- NA
      d <- apply(z, 1L, function(x) plain_person(x, s)$d)
      (1 + rowSums(d >= own$d - 1e-9)) / (1 + R)
    }
    post <- p(s$nodes[sample.int(nrow(s$nodes), R, TRUE, own$w), , drop = FALSE])
    if (any(vapply(seq_len(s$q), function(f) !any(here & est$factor == f), NA))) return(cbind(post = post, ctad = NA))
    star <- drop((diag(s$q) + solve(J(own$scores)) %*% solve(est$Phi)) %*% own$scores)
    root <- t(chol(solve(solve(est$Phi) + J(star))))
    cbind(post = post, ctad = p(t(star + root %*% matrix(stats::rnorm(s$q * R), s$q))))
  }

  cl <- pf_cluster(3L)
  parallel::clusterExport(cl, c("plain_person", "plain_answers", "plain_replicates"))
  for (case in list(list("p3_three12_ord5_N300_random10_mcar30", 1L), list("p3_one12_ord5_N300_none_mar", 2L))) {
    cell <- cell_of(case[[1L]])
    ds   <- case[[2L]]
    par  <- pf_population(cell$model, cell$type)
    q    <- ncol(par$Phi)
    data <- pf_sample(cell, ds)
    fit  <- suppressWarnings(lavaan::cfa(pf_syntax(par), as.data.frame(data$y), std.lv = TRUE, ordered = TRUE,
                                         estimator = "WLSMV", missing = "pairwise"))
    est  <- pf_checked_fit(data$y, par)$est
    check(max(abs(lavaan::lavInspect(fit, "est")$lambda[cbind(1:12, par$factor)] - est$lambda)) < 1e-6,
          cell$id, ": estimates as with the default WLSMV of lavaan")

    # All 300 persons: chi-square and the distance of lavaan
    full <- pf_test(data$y, est, references = "chisq")$p[, "chisq overall all"]
    lav  <- vapply(1:2, function(seed) stats::pchisq(pf_lavaan(fit, seed), 12 - q, lower.tail = FALSE), numeric(300L))
    noise <- rms(lav[, 1L] - lav[, 2L]) / sqrt(2)
    check(rms(lav[, 1L] - full) < 1.25 * noise,
          sprintf(paste0("   p of `chisq`, all items, against lavPredict(mdist = TRUE): RMS difference %.4f, error ",
                         "of lavaan %.4f"), rms(lav[, 1L] - full), noise))

    # 36 persons, among them those without any item of a factor (up to 12), one with a single answer and one with none
    there <- vapply(seq_len(q), function(s) rowSums(!is.na(data$y[, par$factor == s, drop = FALSE])), numeric(300L))
    empty <- which(rowSums(there == 0) > 0)
    rows  <- c(utils::head(empty, 12L), utils::head(setdiff(1:300, empty), 34L - min(12L, length(empty))))
    y     <- data$y[c(rows, 1L, 2L), ]
    y[35L, -5L] <- NA
    y[36L, ]    <- NA
    n_sim <- 2000L
    REP   <- 200L
    few   <- list(y = y, eta = data$eta[c(rows, 1L, 2L), , drop = FALSE], away = data$away[c(rows, 1L, 2L)],
                  style = NULL)
    x     <- pf_dataset(cell, ds, n_sim, 2000L, data = few, est = est)
    ours  <- x$p / 1e6
    setup <- plain_setup(est)
    seed  <- function(step) cell$part * 1e8 + cell$idx * 1e5 + ds * 100 + step
    set.seed(seed(1))
    sim <- plain_answers(matrix(stats::rnorm(n_sim * q), n_sim) %*% chol(est$Phi), est)
    set.seed(seed(2))
    who <- sample.int(36L, n_sim, TRUE)
    for (i in seq_len(n_sim)) sim[i, is.na(y[who[i], ])] <- NA
    each  <- parallel::clusterApply(cl, parallel::splitIndices(n_sim + 36L, 3L), function(i, y, setup) {
      lapply(i, function(i) plain_person(y[i, ], setup)[c("d", "scores")])
    }, y = rbind(sim, y), setup = setup)
    each  <- unlist(each, recursive = FALSE)
    d     <- t(vapply(each, `[[`, numeric(2L), "d"))
    score <- matrix(vapply(each, `[[`, numeric(q), "scores"), ncol = q, byrow = TRUE)
    both  <- rbind(sim, y)
    count <- do.call(cbind, lapply(seq_len(q), function(s) rowSums(is.na(both[, par$factor == s, drop = FALSE]))))
    df    <- cbind(all = 12 - q, answered = 12 - rowSums(count) - (q - rowSums(count == 12 / q)))
    is_sim <- seq_len(nrow(both)) <= n_sim
    # The two grids differ, so that single p-values may differ by some ranks
    for (distance in c("all", "answered")) {
      own <- d[!is_sim, distance]
      f   <- df[, distance]
      p   <- ifelse(f == 0, 1, stats::pchisq(d[, distance], f, lower.tail = FALSE))[!is_sim]
      a   <- max(abs(p - ours[, paste("chisq overall", distance, "none")]))
      p   <- vapply(own, function(o) (1 + sum(d[is_sim, distance] >= o - 1e-9)) / (1 + n_sim), 0)
      p[f[!is_sim] == 0] <- 1
      b   <- max(abs(p - ours[, paste("pop overall", distance, "none")]))
      frame <- data.frame(u = ((d[, distance] / f)^(1 / 3) - 1 + 2 / 9 / f) / sqrt(2 / 9 / f))
      for (s in seq_len(q)) frame[[paste0("s", s)]] <- score[, s]
      for (s in seq_len(q)) frame[[paste0("m", s)]] <- count[, s]
      use   <- f > 0
      terms <- paste(c(sprintf("s(s%d, k = 10)", seq_len(q)), sprintf("m%d", seq_len(q))), collapse = " + ")
      part  <- frame[use & is_sim, ]
      mean_model <- mgcv::bam(stats::as.formula(paste("u ~", terms)), data = part, discrete = TRUE)
      part$sq <- (part$u - stats::fitted(mean_model))^2 + 1e-8
      var_model <- mgcv::bam(stats::as.formula(paste("sq ~", terms)), data = part, family = stats::Gamma("log"),
                             discrete = TRUE)
      z <- rep(NA_real_, nrow(both))
      z[use] <- (frame$u[use] - stats::predict(mean_model, frame[use, ])) /
        exp(stats::predict(var_model, frame[use, ]) / 2)
      p <- vapply(which(!is_sim), function(i) {
        if (use[i]) (1 + sum(z[is_sim & use] >= z[i] - 1e-9)) / (1 + sum(is_sim & use)) else 1
      }, 0)
      e <- max(abs(p - ours[, paste("scaled overall", distance, "none")]))
      check(a < 1e-3 && b < 0.0021 && e < 0.0041,
            sprintf(paste0("   distance over %-8s items, 36 persons, %d simulated ones: largest difference of p for ",
                           "`chisq` %.1e, `pop` %.4f, `scaled` %.4f (a rank is %.4f); %d persons and %d simulated ",
                           "ones without a degree of freedom"),
                    distance, n_sim, a, b, e, 1 / (1 + n_sim), sum(!use & !is_sim), sum(!use & is_sim)))
    }
    check(x$empty == sum(rowSums(count[!is_sim, , drop = FALSE] == 12 / q) > 0) && all(is.finite(ours)),
          "   ", x$empty, " persons without any item of a factor; no p-value is missing")

    some <- c(1:16, 35L, 36L)                            # with replicates of their own, so only up to simulation error
    rep_p <- parallel::clusterApplyLB(cl, some, plain_replicates, y = y, s = setup, R = REP)
    for (reference in c("post", "ctad")) for (distance in c("all", "answered")) {
      p  <- vapply(rep_p, function(m) m[distance, reference], 0)
      o  <- ours[some, paste(reference, "overall", distance, "none")]
      if (reference == "ctad") {
        undefined <- is.na(p)
        stopifnot(all(o[undefined] == ours[some[undefined], paste("post overall", distance, "none")]))
        p <- p[!undefined]
        o <- o[!undefined]
      }
      m  <- (o * 2000 + p * REP) / (2000 + REP)
      z  <- (p - o) / sqrt(pmax(m * (1 - m), 1e-4) * (1 / REP + 1 / 2000))
      check(max(abs(z)) < 4 && rms(z) < 1.5,
            sprintf(paste0("   `%s`, distance over %-8s items: %d persons, %d plain replicates: z of the difference ",
                           "of p: mean %.2f, root mean square %.2f, largest %.2f"),
                    reference, distance, length(z), REP, mean(z), rms(z), max(abs(z))),
            if (reference == "ctad") sprintf("; %d persons get `post`", sum(undefined)))
    }

    # The tables from the stored p-values
    follow <- !few$away
    group  <- list(`trait 3` = pf_mean_trait(few$eta, par) >= -1 & pf_mean_trait(few$eta, par) < 0,
                   `missing 2` = rowSums(is.na(y)) %in% 1:2, `missing 3` = rowSums(is.na(y)) > 2)
    ok <- vapply(names(group), function(g) {
      a <- which(group[[g]] & follow)
      b <- which(group[[g]] & !follow)
      all(x$n[g, ] == c(length(a), length(b)),
          x$count[g, "follows", , "p05"] == colSums(ours[a, , drop = FALSE] <= 0.05),
          x$count[g, "deviates", , "p01"] == colSums(ours[b, , drop = FALSE] <= 0.01))
    }, NA)
    bins <- vapply(dimnames(x$bins)$test, function(t) {
      upto <- c(0.02, 0.05, 0.5, 1)
      all(cumsum(x$bins[, "follows", t])[1000 * upto] == colSums(outer(ours[follow, t], upto, "<=")))
    }, NA)
    bh <- vapply(dimnames(x$corrected)$test, function(t) {
      p <- ours[, t]
      k <- max(c(0, which(sort(p) <= 0.05 * seq_along(p) / length(p))))
      flagged <- if (k > 0) p <= sort(p)[k] else p < 0
      all(x$corrected[t, "BH", ] == c(sum(flagged & !follow), sum(flagged & follow)),
          x$corrected[t, "none", ] == c(sum(p <= 0.05 & !follow), sum(p <= 0.05 & follow)))
    }, NA)
    check(all(ok) && all(bins) && all(bh) && sum(x$bins) == 36 * ncol(ours),
          "   counts by group, steps of .001 and corrections agree with the p-values of the persons")
  }
  parallel::stopCluster(cl)

  for (id in c("p3_three12_cont_N300_none_mcar30", "p3_one12_cont_N300_random10_mar")) {
    cell <- cell_of(id)
    par  <- pf_population(cell$model, cell$type)
    q    <- ncol(par$Phi)
    x    <- pf_dataset(cell, 3L)
    y    <- pf_sample(cell, 3L)$y
    fit  <- suppressWarnings(lavaan::cfa(pf_syntax(par), as.data.frame(y), std.lv = TRUE, meanstructure = TRUE,
                                         missing = "ml"))
    d    <- pf_lavaan(fit, 1)
    est  <- lavaan::lavInspect(fit, "est")
    empty <- NULL
    p <- vapply(seq_len(nrow(y)), function(i) {
      o <- which(!is.na(y[i, ]))
      l <- est$lambda[o, , drop = FALSE]
      l <- l[, colSums(l^2) > 0, drop = FALSE]
      if (ncol(l) < q) {                                 # lavaan returns 0
        empty <<- c(empty, i)
        W <- diag(1 / diag(est$theta)[o], length(o))
        r <- y[i, o] - est$nu[o, ]
        d[i] <- drop(t(r) %*% (W - W %*% l %*% solve(t(l) %*% W %*% l) %*% t(l) %*% W) %*% r)
      }
      if (length(o) == ncol(l)) 1 else stats::pchisq(d[i], length(o) - ncol(l), lower.tail = FALSE)
    }, 0)
    check(identical(dimnames(x$p)[[2L]], "chisq overall answered none") && max(abs(p - x$p / 1e6)) < 2e-5 &&
            x$empty == length(empty),
          sprintf(paste0("%s: p against lavPredict() with the answered items, largest difference %.1e; %d persons ",
                         "without any item of a factor by formula"), id, max(abs(p - x$p / 1e6)), length(empty)))
  }
}

if (wants("10")) {
  cat("\n10. With the population parameters instead of the estimates: the level of part 1\n")
  cell <- cell_of("p2_three12_ord3_N1000_none")
  SETS <- 24L
  cl <- pf_cluster(3L)
  x  <- parallel::clusterApplyLB(cl, seq_len(SETS), function(d, cell) {
    pf_dataset(cell, d, est = pf_population(cell$model, cell$type))
  }, cell = cell)
  parallel::stopCluster(cl)
  level <- utils::read.csv(file.path(PF_DIR, "results_part1", "level.csv"))
  level <- level[level$cell == "p1_three12_ord3" & level$reference %in% c("chisq", "pop", "scaled", "post", "ctad"), ]
  stopifnot(all(vapply(x, `[[`, "", "status") == "ok"), nrow(level) == 25L)
  z_of <- function(slot, flag, column) vapply(seq_len(nrow(level)), function(i) {
    test <- paste(level$reference[i], level$statistic[i], "answered none")
    k <- vapply(x, function(b) b$count[slot, "follows", test, flag], 0L)
    n <- vapply(x, function(b) b$n[slot, "follows"], 0L)
    rate <- sum(k) / sum(n)
    # At least the error of independent persons: with few flagged persons the variation between datasets is uncertain
    se <- sqrt(max(SETS / (SETS - 1) * sum((k - rate * n)^2) / sum(n)^2, max(rate, level[[column]][i]) / sum(n)))
    # In part 1 a group of factor values had 20000 persons, so that a rate of .05 has a standard error of .0015
    c(rate, level[[column]][i],
      (rate - level[[column]][i]) / sqrt(se^2 + (if (slot == "all 1") level$se[i] else 0.0015)^2))
  }, numeric(3L))
  a <- z_of("all 1", "p05", "rate")
  text <- level$statistic == "overall"
  check(max(abs(a[3L, ])) < 4, "three12 ord3, ", SETS, " datasets with 1000 persons, 25 tests: share with p <= .05, ",
        paste0("`", level$reference[text], "` ", sprintf("%.3f", a[1L, text]), collapse = "; "))
  for (i in which(text)) {
    info(sprintf("%-6s %.4f, part 1 %.4f, z %.2f", level$reference[i], a[1L, i], a[2L, i], a[3L, i]))
  }
  info(sprintf("all 25: z mean %.2f, SD %.2f, largest %.2f", mean(a[3L, ]), stats::sd(a[3L, ]), max(abs(a[3L, ]))))
  slots <- c(paste("trait", 1:6), paste("distance", 1:4), paste("score", 1:6))
  b <- cbind(z_of("all 1", "p01", "rate_01"),
             do.call(cbind, lapply(slots, function(slot) z_of(slot, "p05", sub(" ", "_", slot)))))
  check(max(abs(b[3L, ])) < 4.5,
        sprintf("%d rates at .01 and by group of factor values, distance and score: z mean %.2f, SD %.2f, largest %.2f",
                ncol(b), mean(b[3L, ]), stats::sd(b[3L, ]), max(abs(b[3L, ]))))
  low <- vapply(level$reference[text], function(r) {
    k <- vapply(x, function(b) b$count["all 1", "follows", paste(r, "overall answered none"), "low"], 0L)
    c(sum(k) / (SETS * 1000), level$low[text & level$reference == r])
  }, numeric(2L))
  check(max(abs(low[1L, ] - low[2L, ])) < 4 * sqrt(0.05 * 0.95 / (SETS * 1000)) + 1e-9,
        "unusually small distances: ", show(low[1L, ]), ", part 1 ", show(low[2L, ]))

  for (id in c("p2_three12_cont_N1000_none", "p3_three12_cont_N1000_none_mcar30")) {
    est <- pf_population("three12", "cont")
    est$Phi[1L, 2L] <- est$Phi[2L, 1L] <- 0.5
    y   <- pf_sample(cell_of(id), 1L)$y
    set.seed(41)
    sim <- pf_answers(pf_traits(200000L, est), est)
    sim[is.na(y)[rep_len(seq_len(nrow(y)), 200000L), ]] <- NA
    s   <- stats::sd(rowMeans(pf_distance(sim, est, common = TRUE)$scores))
    check(abs(pf_score_sd(y, est) / s - 1) < 0.006,
          sprintf("%s: SD of the mean score by formula %.4f, 200000 simulated persons %.4f",
                  id, pf_score_sd(y, est), s))
  }
}

if (wants("11")) {
  cat("\n11. Grids chosen from the estimates against finer ones: root mean square and largest differences, 1000 ",
      "simulated persons\n", sep = "")
  # Fitted models whose estimates need the full grid or more nodes, found in a trial of 100 datasets of each cell
  found <- list(list("p2_three12_ord2_N300_none", 24L), list("p2_three12_ord2_N300_none", 34L),
                list("p2_three12_ord2_N300_none", 21L), list("p2_three12_ord3_N300_random10", 7L),
                list("p2_three12_ord5_N300_random10", 83L), list("p2_three24_ord5_N300_none", 1L),
                list("p3_three12_ord5_N300_random10_mcar30", 83L), list("p3_three12_ord5_N300_random10_mcar30", 96L))
  for (case in found) {
    cell <- cell_of(case[[1L]])
    par  <- pf_population(cell$model, cell$type)
    est  <- pf_checked_fit(pf_sample(cell, case[[2L]])$y, par)$est
    how  <- pf_integration(est)
    set.seed(51)
    y    <- pf_answers(pf_traits(1000L, est), est)
    if (cell$part == 3L) y[matrix(stats::runif(length(y)), nrow(y)) < 0.3] <- NA
    dist <- function(nodes, common, missing) pf_distance(y, est, nodes = nodes, common = common, missing = missing,
                                                         batch = 200L)
    for (missing in if (anyNA(y)) c("observed", "all") else "observed") {
      a    <- dist(how$nodes, how$common, missing)
      base <- dist(pf_nodes(est), how$common, missing)
      more <- if (how$common) 3L * how$nodes else min(61L, 2L * how$nodes + 1L)
      fine <- dist(more, how$common, missing)
      gap  <- function(x) c(rms(x$d2 - fine$d2), max(abs(x$d2 - fine$d2)), rms(x$scores - fine$scores))
      check(max(gap(a)[c(1L, 3L)]) < 1e-3 && how$nodes == how$needed,
            sprintf(paste0("%s, dataset %d%s: %s, %d nodes: distance %.0e (%.0e), scores %.0e; with %d nodes %.0e ",
                           "(%.0e), %.0e"),
                    cell$id, case[[2L]], if (missing == "all") ", all items" else "",
                    if (how$common) "common factor" else "full grid", how$nodes,
                    gap(a)[1L], gap(a)[2L], gap(a)[3L], pf_nodes(est), gap(base)[1L], gap(base)[2L], gap(base)[3L]))
    }
  }
  one <- pf_population("one12", "ord5")                  # one factor and a small residual variance
  one$lambda[12L] <- sqrt(0.99)
  one$theta[12L]  <- 0.01
  how <- pf_integration(one)
  set.seed(52)
  y <- pf_answers(pf_traits(1000L, one), one)
  a <- pf_distance(y, one, nodes = how$nodes)
  b <- pf_distance(y, one, nodes = 1001L, batch = 500L)
  check(how$nodes > 41L && rms(a$d2 - b$d2) < 1e-3 && rms(a$scores - b$scores) < 1e-3,
        sprintf("one12 ord5 with a residual variance of .01: %d nodes: distance %.0e, scores %.0e",
                how$nodes, rms(a$d2 - b$d2), rms(a$scores - b$scores)))

  cat("   pf_draw(): the grid of all three factors against the common factor, and against the posterior distribution\n")
  posterior <- function(y, est, line = seq(-5, 5, 0.25)) {        # mean and covariances of one person, plain
    g <- as.matrix(expand.grid(line, line, line))
    w <- -rowSums((g %*% solve(est$Phi)) * g) / 2
    for (j in which(!is.na(y))) {
      e <- c(-Inf, est$tau[[j]], Inf)
      m <- est$nu[j] + est$lambda[j] * g[, est$factor[j]]
      below <- function(k) stats::pnorm((e[k] - m) / sqrt(est$theta[j]))
      w <- w + log(pmax(below(y[j] + 1) - below(y[j]), 1e-300))
    }
    w <- exp(w - max(w))
    stats::cov.wt(g, w / sum(w), method = "ML")[c("center", "cov")]
  }
  none <- cell_of(found[[1L]][[1L]])                     # correlations without a common factor
  none <- pf_checked_fit(pf_sample(none, found[[1L]][[2L]])$y, pf_population(none$model, none$type))$est
  stopifnot(is.null(pf_common(none$Phi, or_null = TRUE)))
  equal <- pf_population("three12", "ord5")
  equal$Phi[1L, 2L] <- equal$Phi[2L, 1L] <- 0.5
  R <- 20000L
  for (name in c("equal", "none")) {
    est <- list(equal = equal, none = none)[[name]]
    set.seed(53)
    y <- pf_answers(pf_traits(40L, est), est)
    y[1:4, 1:4]  <- NA                                   # no item of factor 1
    y[5:10, 9:11] <- NA
    exact <- lapply(1:10, function(i) posterior(y[i, ], est))
    for (common in if (name == "equal") c(TRUE, FALSE) else FALSE) {
      own <- pf_distance(y, est, common = common, lik = TRUE)
      set.seed(54)
      draws <- pf_draw(own, 1:10, R, est, common)
      off <- vapply(1:10, function(i) {
        x <- draws[(i - 1L) * R + seq_len(R), ]
        V <- exact[[i]]$cov
        se <- sqrt((outer(diag(V), diag(V)) + V^2) / R)
        c(max(abs(colMeans(x) - exact[[i]]$center) / sqrt(diag(V) / R)), max(abs(stats::cov(x) - V) / se))
      }, numeric(2L))
      check(max(off) < 4.5,
            sprintf(paste0("%s, %s: 10 persons, %d draws: means within %.1f and covariances within %.1f standard ",
                           "errors of the posterior"),
                    paste("correlations", show(est$Phi[lower.tri(est$Phi)], 2)),
                    if (common) "common factor" else "full grid", R, max(off[1L, ]), max(off[2L, ])))
    }
    if (name == "equal") {
      p <- lapply(c(TRUE, FALSE), function(common) {
        pf_replicated(y, est, c(post = 55L, ctad = 56L), R = 4000L, missing = c("observed", "all"),
                      how = list(nodes = 21L, common = common))
      })
      a <- p[[1L]]$post$overall
      z <- (a - p[[2L]]$post$overall) / sqrt(pmax(a * (1 - a), 1e-4) * 2 / 4000)
      apart <- max(abs(p[[1L]]$ctad$overall[-(1:4), ] - p[[2L]]$ctad$overall[-(1:4), ]))
      check(max(abs(z)) < 4 && apart < 0.002,
            sprintf(paste0("p-values of `post` with both, 40 persons, 4000 replicates: z of the difference SD %.2f, ",
                           "largest %.2f; `ctad`, whose draws are the same: largest difference %.4f"),
                    stats::sd(z), max(abs(z)), apart))
    }
  }
}

if (wants("12")) {
  cat("\n12. Fitting again against a plain loop\n")
  # Continuous items: with lavaan only
  for (case in list(list("p2_one12_cont_N1000_random20", 1L), list("p2_three12_cont_N1000_half30", 2L),
                    list("p2_one12_cont_N1000_none", 3L))) {
    cell <- cell_of(case[[1L]])
    par  <- pf_population(cell$model, "cont")
    x    <- pf_dataset(cell, case[[2L]])
    y    <- as.data.frame(pf_sample(cell, case[[2L]])$y)
    p_of <- function(keep) {
      fit <- lavaan::cfa(pf_syntax(par), y[keep, ], std.lv = TRUE, meanstructure = TRUE)
      d   <- attr(lavaan::lavPredict(fit, newdata = y, type = "resid", method = "ML", mdist = TRUE), "mdist")[[1L]]
      list(p = stats::pchisq(as.numeric(d), 12 - ncol(par$Phi), lower.tail = FALSE),
           bias = lavaan::lavInspect(fit, "est")$lambda[cbind(1:12, par$factor)] - par$lambda)
    }
    for (version in c("p01", "bh")) {
      out <- function(p) if (version == "p01") p <= 0.01 else {
        k <- which(sort(p) <= 0.05 * seq_along(p) / length(p))
        if (length(k)) p <= sort(p)[max(k)] else rep(FALSE, length(p))
      }
      now     <- p_of(rep(TRUE, 1000L))
      gone    <- out(now$p)
      rounds  <- 0L
      changed <- 0
      removed <- 0L
      while (any(gone) && rounds < 10L) {
        now     <- p_of(!gone)
        rounds  <- rounds + 1L
        removed <- sum(gone)
        changed <- sum(out(now$p) != gone) / 1000
        if (changed <= 0.01) break
        gone <- out(now$p)
      }
      r <- x$refit[x$refit$version == version, ]
      ours <- x$p[, paste("chisq overall answered", version)] / 1e6
      check(r$refits == rounds && r$removed == removed && abs(r$changed - changed) < 1e-12 &&
              max(abs(ours - now$p)) < 2e-5 && abs(r$bias - mean(now$bias)) < 1e-5 &&
              abs(r$rms - rms(now$bias)) < 1e-5,
            sprintf(paste0("%s, dataset %d, %-3s: %d refits, %d persons removed, changed %.3f; p-values and errors ",
                           "of the loadings as with lavaan"),
                    cell$id, case[[2L]], version, rounds, removed, changed))
    }
  }

  # Ordinal items: the steps written out, with functions checked in other sections
  cell <- cell_of("p2_three12_ord5_N1000_random20")
  par  <- pf_population(cell$model, "ord5")
  x    <- pf_dataset(cell, 1L, 3000L, 50L)
  y    <- pf_sample(cell, 1L)$y
  seed <- function(step) as.integer(2e8 + cell$idx * 1e5 + 100 + step)
  round_of <- function(keep) {
    est <- pf_estimates(pf_fit(y[keep, ], par), par)
    how <- pf_integration(est)[c("nodes", "common")]
    set.seed(seed(1))
    sim <- pf_distance(pf_answers(pf_traits(3000L, est), est), est, nodes = how$nodes, common = how$common)
    own <- pf_distance(y, est, nodes = how$nodes, common = how$common)
    z   <- suppressWarnings(pf_scaled(sim$d2, sim$scores, own$d2, own$scores, 9))
    list(est = est, how = how, pop = pf_p(own$d2, sim$d2), scaled = pf_p(z$own, z$sim))
  }
  first <- round_of(rep(TRUE, 1000L))
  for (version in c("p01", "bh")) for (reference in c("pop", "scaled")) {
    out  <- function(p) if (version == "p01") p <= 0.01 else stats::p.adjust(p, "fdr") <= 0.05
    now  <- first
    gone <- out(now[[reference]])
    n    <- 0L
    repeat {
      now <- round_of(!gone)
      n   <- n + 1L
      new <- out(now[[reference]])
      if (mean(new != gone) <= 0.01 || n == 10L) break
      gone <- new
    }
    r  <- x$refit[x$refit$version == version & x$refit$reference == reference, ]
    same <- function(k, p) max(abs(x$p[, paste(k, "overall answered", version)] / 1e6 - p)) < 1e-6
    ok   <- r$refits == n && r$removed == sum(gone) && same(reference, now[[reference]])
    if (reference == "pop") {
      slow <- pf_replicated(y, now$est, c(post = seed(3), ctad = seed(4)), 50L, how = now$how)
      ok   <- ok && same("post", slow$post$overall) && same("ctad", slow$ctad$overall)
    }
    check(ok, sprintf("%s, dataset 1, %-3s %-6s %d refits, %d persons removed; same p-values%s",
                      cell$id, version, reference, n, sum(gone),
                      if (reference == "pop") ", also of `post` and `ctad` with the last estimates" else ""))
  }

  # A dataset whose model cannot be fitted again: only two persons chose category 5 of item 1, and they are removed
  cell <- cell_of("p2_one12_ord5_N1000_random10")
  data <- pf_sample(cell, 1L)
  data$y[data$y[, 1L] == 5, 1L] <- 4
  data$y[1:2, ] <- rep(c(5, 1), each = 2L)
  x <- pf_dataset(cell, 1L, 2000L, 50L, data = data)
  check(x$status == "ok" && all(x$refit$reason == "missing category") && all(x$refit$message == "y1") &&
          all(is.na(x$refit$rms)) && !any(grepl("p01|bh", colnames(x$p))) && ncol(x$p) == 5L &&
          all(x$refit$refits == 1L),
        "a category that only removed persons chose: ", nrow(x$refit), " versions failed (", x$refit$reason[1L], ": ",
        x$refit$message[1L], "), the first analysis is kept")
  data$y[1:2, 1L] <- 4
  x <- pf_dataset(cell, 1L, 2000L, 50L, data = data)
  check(x$status == "not analysed" && x$reason == "missing category" && x$message == "y1" && is.null(x$count),
        "a category that nobody chose: ", x$status, ", ", x$reason)
  cell <- cell_of("p2_one12_cont_N1000_none")
  data <- pf_sample(cell, 1L)
  data$y[, 1L] <- rowMeans(data$y[, -1L])                # correlates higher with the items than the factor does
  x <- pf_dataset(cell, 1L, data = data)
  check(x$status == "not analysed" && x$reason == "not converged", "an item that is the mean of the others: ", x$reason)
  x <- pf_dataset(cell_of("p2_three12_ord2_N300_none"), 50L)
  check(x$status == "not analysed" && x$reason == "improper solution",
        "p2_three12_ord2_N300_none, dataset 50: ", x$reason, ", ", x$message)
  y    <- pf_sample(cell, 1L)$y
  par  <- pf_population("one12", "cont")
  turn <- 0L                                             # flags that never settle
  swap <- pf_refit(y, par, rep(c(0, 1), c(50, 950)), function(p) p <= 0.01, function(est) {
    turn <<- turn + 1L
    list(p = as.matrix(rep(if (turn %% 2) c(1, 0, 1) else c(0, 1, 1), c(50, 50, 900))))
  })
  check(swap$refits == 10L && swap$changed == 0.1 && turn == 10L,
        "flags that change in every round: stopped after 10 refits")
  none <- pf_refit(y, par, rep(0.5, 1000L), PF_VERSIONS$bh, function(est) stop("not to be called"))
  fail <- pf_refit(y, par, rep(c(0, 1), c(50, 950)), PF_VERSIONS$bh, function(est) stop("wrong"))
  check(none$refits == 0L && is.na(none$reason) && fail$reason == "analysis error" && fail$message == "wrong",
        "nobody flagged: no refit; an error in a later round is recorded")
}

if (wants("13")) {
  cat("\n13. Parts 2 to 4: chunks, processes and batches\n")
  bins_complete <- function(x) all(apply(x$bins, 3L, colSums) == x$n["all 1", ])
  for (id in c("p3_three12_ord5_N300_random10_mcar15", "p2_three12_cont_N1000_agree_rev10")) {
    chunk <- function(out, from, to, workers, id) {
      run("run_chunk.R", SIM_OUT = out, SIM_CELL = id, SIM_FROM = from, SIM_TO = to, SIM_WORKERS = workers)
      readRDS(chunk_file(out, id, from, to))
    }
    a <- chunk("results_a", 9L, 11L, 1L, id)
    b <- list(chunk("results_b", 9L, 10L, 2L, id), chunk("results_b", 11L, 11L, 2L, id))
    check(identical(no_time(a$blocks), no_time(c(b[[1L]]$blocks, b[[2L]]$blocks))) &&
            all(vapply(a$blocks, `[[`, "", "status") == "ok"),
          id, ": datasets 9 to 11 in one chunk with 1 process and in two chunks with 2")
    check(all(vapply(a$blocks, bins_complete, NA)),
          "   the steps of .001 hold every person, for every test and status")
    check(identical(vapply(a$blocks, function(x) is.null(x$p), NA), c(FALSE, FALSE, TRUE)),
          "   p-values of all persons are stored up to dataset 10")
    whole <- pf_integration
    pf_integration <- function(par) utils::modifyList(whole(par), list(batch = 777L))
    one <- pf_dataset(cell_of(id), 10L)
    pf_integration <- whole
    check(identical(no_time(list(one)), no_time(a$blocks[2L])),
          "   dataset 10 in this process with batches of 777 patterns")
    again <- run("run_chunk.R", SIM_OUT = "results_a", SIM_CELL = id, SIM_FROM = 9, SIM_TO = 11)
    check(grepl("already done", again$output), "   a chunk that exists is not computed again")
  }
  # Long scales with continuous items give p-values far below 1e-12 (here with the population parameters)
  cell <- cell_of("p2_one24_cont_N1000_random10")
  par  <- pf_population("one24", "cont")
  x    <- lapply(1:3, function(d) pf_dataset(cell, d, est = par))
  data <- pf_sample(cell, 1L)
  p    <- pf_test(data$y, par, references = "chisq")$p[, 1L]
  first_step <- c(sum(p[!data$away] <= 0.001), sum(p[data$away] <= 0.001))
  check(min(p) < 1e-12 && all(vapply(x, bins_complete, NA)) && all(x[[1L]]$bins[1L, , 1L] == first_step),
        cell$id, sprintf(": steps of .001 with p-values down to %.0e: every person is counted, for every status",
                         min(p)))
  wrong <- run("run_chunk.R", SIM_OUT = "results_c", SIM_CELL = "p2_one12_ord5_N1000_none", SIM_FROM = 1, SIM_TO = 101,
               expect_error = TRUE)
  check(wrong$status != 0L && grepl("SIM_FROM <= SIM_TO <= 100", wrong$output),
        "datasets that the cell does not have are refused")
}

if (wants("14")) {
  cat("\n14. summarise.R for parts 2 to 4 against a calculation by hand from invented persons\n")
  functions <- new.env()
  sys.source(file.path(PF_DIR, "summary_functions.R"), functions)
  new   <- all_cells[all_cells$part > 1L, ]
  SETS  <- 5L                                            # datasets per cell
  SIZE  <- 200L                                          # persons per dataset, instead of 300 or 1000
  save_chunk <- function(out, cell, from, blocks, few = 5L) {
    file <- chunk_file(out, cell$id, from, from + length(blocks) - 1L)
    dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
    saveRDS(list(cell = cell, few = few, versions = list(lavaan = "0", mgcv = "0", code = "x"),
                 platform = list(R = "R", os = "os", lavaan_ref = ""),
                 from = from, to = from + length(blocks) - 1L, blocks = blocks),
            file)
  }

  # Persons with invented p-values, and the counts that pf_dataset() would store for them. The rates depend on the cell
  # and the test, so that some cells keep the level and others do not
  set.seed(61)
  invent <- function(cell) {
    q     <- PF_MODELS[[cell$model]][1L]
    refs  <- if (cell$type == "cont") "chisq" else c("chisq", "pop", "scaled", "post", "ctad")
    tests <- expand.grid(reference = refs, statistic = c("overall", if (cell$part == 2L && q > 1L) "all_bh"),
                         distance = c("answered", if (cell$part == 3L && cell$type != "cont") "all"),
                         version = "none", stringsAsFactors = FALSE)
    if (cell$refit) {
      again <- expand.grid(reference = if (cell$type == "cont") refs else refs[-1L], statistic = "overall",
                           distance = "answered", version = c("p01", "bh"), stringsAsFactors = FALSE)
      tests <- rbind(tests, again)
    }
    power <- stats::runif(nrow(tests), 1, 6)             # p = u^power for deviating persons
    level <- stats::runif(nrow(tests), 0.85, 1.15)
    away  <- seq_len(SIZE) <= round(cell$share * SIZE)
    lapply(seq_len(SETS), function(d) {
      sec <- c(data = d, fit = 0.5)
      if (stats::runif(1L) < 0.08 || (cell$id == "p4_one12_cont_t5")) {
        return(list(block = d, status = "not analysed", reason = sample(PF_REASONS, 1L), message = "m", sec = sec))
      }
      shared <- stats::runif(SIZE)                       # the tests of a person are related
      u   <- vapply(seq_len(nrow(tests)), function(t) ifelse(stats::runif(SIZE) < 0.7, shared, stats::runif(SIZE)),
                    shared)
      p   <- u^rep(level * stats::runif(1L, 0.9, 1.1), each = SIZE)
      p[away, ] <- p[away, ]^rep(power, each = sum(away))
      p   <- ceiling(p * 501) / 501                      # ties, as with 500 replicates
      if (cell$type == "cont") p <- p * stats::runif(length(p), 0.5, 1)^3
      low <- matrix(stats::runif(length(p)), SIZE)
      low[, tests$statistic != "overall"] <- NA
      colnames(p) <- colnames(low) <- do.call(paste, tests)
      refit <- NULL
      if (cell$refit) {
        refit <- expand.grid(reference = if (cell$type == "cont") "chisq" else c("pop", "scaled"),
                             version = c("p01", "bh"), stringsAsFactors = FALSE)
        k <- nrow(refit)
        refit <- cbind(refit, refits = sample(c(0L, 1:4, 10L), k, TRUE), removed = sample(0:60, k, TRUE),
                       changed = sample(c(0, 0.004, 0.02), k, TRUE),
                       reason = ifelse(stats::runif(k) < 0.08, "not converged", NA), message = NA,
                       bias = stats::rnorm(k, -0.02, 0.01), rms = stats::runif(k, 0, 0.1), nodes = 41L,
                       common = TRUE, needed = 41)
        for (i in which(!is.na(refit$reason))) {
          lost <- if (refit$reference[i] == "pop") c("pop", "post", "ctad") else refit$reference[i]
          gone <- tests$version == refit$version[i] & tests$reference %in% lost
          p    <- p[, !colnames(p) %in% do.call(paste, tests[gone, ]), drop = FALSE]
          low  <- low[, colnames(p), drop = FALSE]
        }
      }
      pick   <- function(k) sample.int(k, SIZE, TRUE)
      groups <- list(all = rep(1L, SIZE), trait = if (cell$violation == "skew_factors") 1L + pick(5L) else pick(6L),
                     distance = if (q > 1L) pick(4L), score = pick(6L), missing = if (cell$part == 3L) pick(3L),
                     style = if (startsWith(cell$violation, "all_")) pick(5L))
      groups <- groups[lengths(groups) > 0L]
      mgcv <- if (cell$type != "cont") data.frame(purpose = c("overall answered", "parts", "refit"), calls = 1:3,
                                                  warned = c(0L, sample(0:2, 2L, TRUE)), message = NA)
      nodes <- sample(c(if (q > 1L) 21L else 41L, 60L), 1L, prob = c(0.7, 0.3))
      if (cell$type != "cont") {
        sec <- c(sec, distance = 0.1, simulated = 1, scaled = stats::runif(1L), post = 5, ctad = 4)
      }
      if (cell$refit) sec <- c(sec, refit = 20)
      c(list(block = d, status = "ok", reason = NA_character_, message = NA_character_),
        pf_counts(p, low, away, groups, c(all = 1L, trait = 6L, distance = 4L, score = 6L, missing = 3L, style = 5L)),
        list(empty = sample(0:3, 1L),
             bias = c(mean = stats::rnorm(1L, 0, 0.02), rms = stats::runif(1L, 0, 0.1)),
             grid = list(nodes = nodes, needed = sample(c(nodes, 500), 1L),
                         common = q == 1L || stats::runif(1L) < 0.8),
             refit = refit, mgcv = mgcv, sec = c(sec, tables = 0.2),
             raw = list(p = p, low = low, away = away, groups = groups)))
    })
  }
  truth <- lapply(stats::setNames(seq_len(nrow(new)), new$id), function(i) invent(new[i, ]))
  for (i in seq_len(nrow(new))) {
    save_chunk("results_n", new[i, ], 1L, lapply(truth[[i]], function(x) x[names(x) != "raw"]))
  }
  text   <- run("summarise.R", SIM_OUT = "results_n", SIM_DATASETS = SETS)$output
  files  <- c("cells", "level", "power", "corrected", "refit", "paired", "rules")
  tables <- lapply(stats::setNames(nm = files), function(f) {
    utils::read.csv(file.path(root, "results_n", paste0(f, ".csv")))
  })
  done <- lapply(truth, function(x) x[vapply(x, `[[`, "", "status") == "ok"])
  gap  <- function(a, b) {                               # largest difference; Inf if only one value is missing
    a <- as.numeric(unlist(a))
    b <- as.numeric(unlist(b))
    if (length(a) != length(b) || any(is.na(a) != is.na(b))) Inf else max(0, abs(a - b), na.rm = TRUE)
  }
  # Mean of a value of the persons (NA: person does not count) over all datasets, and its standard error from the sums
  # of the deviations by dataset. x: one vector per dataset
  by_hand <- function(x) {
    all <- unlist(x)
    m   <- mean(all, na.rm = TRUE)
    if (is.nan(m)) return(c(NA, NA))
    k   <- length(x)
    off <- vapply(x, function(v) sum(v - m, na.rm = TRUE), 0)
    c(m, if (k > 1L) sqrt(k / (k - 1) * sum(off^2)) / sum(!is.na(all)) else NA)
  }
  test_of <- function(r) paste(r$reference, r$statistic, r$distance, r$version)
  with_test <- function(id, test) Filter(function(x) test %in% colnames(x$raw$p), done[[id]])
  only <- function(v, keep) ifelse(keep, v, NA)

  c1 <- tables$cells
  off <- vapply(seq_len(nrow(new)), function(i) {
    x <- truth[[i]]
    y <- done[[i]]
    r <- c1[i, ]
    m <- function(f) if (length(y)) mean(vapply(y, f, 0)) else NA
    total <- function(x, f) sum(vapply(x, f, NA))
    calls <- function(purpose, column) sum(vapply(y, function(b) sum(b$mgcv[b$mgcv$purpose == purpose, column]), 0))
    bias  <- vapply(y, function(b) b$bias[[1L]], 0)
    expected <- c(
      planned = SETS, analysed = length(y), missing_category = total(x, function(b) b$reason %in% "missing category"),
      improper_solution = total(x, function(b) b$reason %in% "improper solution"),
      full_grid = total(y, function(b) !b$grid$common),
      node_limit = total(y, function(b) b$grid$nodes != b$grid$needed),
      more_nodes = total(y, function(b) b$grid$nodes == 60), empty = m(function(b) b$empty) / new$N[i],
      mgcv_parts_calls = calls("parts", "calls"), mgcv_parts_warned = calls("parts", "warned"),
      mgcv_overall_calls = calls("overall answered", "calls"), mgcv_refit_warned = calls("refit", "warned"),
      bias = m(function(b) b$bias[[1L]]), bias_se = if (length(y) > 1L) stats::sd(bias) / sqrt(length(y)) else NA,
      rms = m(function(b) b$bias[[2L]]), sec_post = if (new$type[i] == "cont") NA else m(function(b) b$sec[["post"]]),
      sec_total = m(function(b) sum(b$sec))
    )
    gap(r[names(expected)], expected)
  }, 0)
  check(identical(c1$cell, new$id) && max(off) < 1e-9 && identical(as.character(c1$block), new$block) &&
        sum(c1$analysed) < 205L * SETS && any(c1$analysed == 0),
        sprintf("cells.csv: 205 cells, %d of %d datasets analysed, one cell without any; largest difference %.0e",
                sum(c1$analysed), 205L * SETS, max(off)))

  l   <- tables$level
  off <- vapply(seq_len(nrow(l)), function(i) {
    r  <- l[i, ]
    t  <- test_of(r)
    x  <- with_test(r$cell, t)
    ok <- lapply(x, function(b) !b$raw$away)
    flag  <- function(limit) Map(function(b, ok) only(b$raw$p[, t] <= limit, ok), x, ok)
    group <- function(name, g) by_hand(Map(function(b, f) {
      only(f, if (is.null(b$raw$groups[[name]])) FALSE else b$raw$groups[[name]] == g)
    }, x, flag(0.05)))
    all   <- by_hand(flag(0.05))
    part3 <- startsWith(r$cell, "p3")
    several <- startsWith(r$model, "three")
    g <- list(trait = 1:6, distance = 1:4, score = 1:6, missing = 1:3, style = 1:5)
    g <- Map(function(name, k) vapply(k, function(j) group(name, j), numeric(2L)), names(g), g)
    limits <- cbind(g$trait[, 2:5], if (several) g$distance[, 1:3], if (part3) g$missing)
    limits <- limits[, !is.na(limits[1L, ]), drop = FALSE]
    good   <- c(all[1L] >= 0.04 && all[1L] <= 0.06, limits[1L, ] >= 0.025 & limits[1L, ] <= 0.075)
    near   <- c(min(abs(all[1L] - c(0.04, 0.06))) <= 2 * all[2L],
                pmin(abs(limits[1L, ] - 0.025), abs(limits[1L, ] - 0.075)) <= 2 * limits[2L, ])
    low    <- function(b, ok) only(b$raw$low[, t] <= 0.05, ok)
    far    <- c(g$trait[1L, ], g$distance[1L, ], if (part3) g$missing[1L, ])
    max(gap(r[c("datasets", "persons", "rate", "se", "rate_01", "max_deviation")],
            c(length(x), sum(unlist(ok)), all, by_hand(flag(0.01))[1L], max(abs(far - 0.05), na.rm = TRUE))),
        gap(r$low, if (r$statistic == "overall") by_hand(Map(low, x, ok))[1L] else NA),
        gap(r[paste0(rep(names(g), lengths(list(1:6, 1:4, 1:6, 1:3, 1:5))), "_", c(1:6, 1:4, 1:6, 1:3, 1:5))],
            lapply(g, function(m) m[1L, ])),
        r$kept != all(good), length(x) > 1L && r$near_limit != (if (all(good)) any(near) else all(near[!good])))
  }, 0)
  tests_of <- function(x) length(unique(unlist(lapply(x, function(b) colnames(b$raw$p)))))
  check(max(off) < 1e-9 && nrow(l) == sum(vapply(done, tests_of, 0L)) && any(l$kept) && any(!l$kept) &&
          any(is.na(l$trait_1)),
        sprintf(paste0("level.csv: %d rows, rates by group, standard errors, largest deviation, kept (%d) and near ",
                       "a limit (%d); largest difference %.0e"),
                nrow(l), sum(l$kept), sum(l$near_limit, na.rm = TRUE), max(off)))

  # Share found with the cut-off at which .05 of the others are flagged, person by person
  same_by_hand <- function(x, t) {
    step   <- function(p) ceiling(round(p * 1000, 6))
    follow <- unlist(lapply(x, function(b) step(b$raw$p[!b$raw$away, t])))
    found  <- unlist(lapply(x, function(b) step(b$raw$p[b$raw$away, t])))
    cut <- 1
    while (sum(follow <= cut) < 0.05 * length(follow)) cut <- cut + 1
    part <- (0.05 * length(follow) - sum(follow < cut)) / sum(follow == cut)
    mean((found < cut) + part * (found == cut))
  }
  slow_jackknife <- function(x, f) {
    k <- length(x)
    if (k < 2L) return(NA)
    left <- vapply(seq_len(k), function(i) f(x[-i]), 0)
    sqrt((k - 1) / k * sum((left - mean(left))^2))
  }
  w   <- tables$power
  off <- vapply(seq_len(nrow(w)), function(i) {
    r <- w[i, ]
    t <- test_of(r)
    x <- with_test(r$cell, t)
    v <- function(limit, g = 1:6) by_hand(lapply(x, function(b) {
      only(b$raw$p[, t] <= limit, b$raw$away & b$raw$groups$trait %in% g)
    }))
    overall <- r$statistic == "overall"
    gap(r[c("datasets", "power", "se", "power_01", paste0("trait_", 1:6), "power_same", "se_same")],
        c(length(x), v(0.05), v(0.01)[1L], vapply(1:6, function(g) v(0.05, g)[1L], 0),
          if (overall) same_by_hand(x, t) else NA,
          if (overall) slow_jackknife(x, function(x) same_by_hand(x, t)) else NA))
  }, 0)
  check(max(off) < 1e-9 && setequal(w$cell, new$id[new$share > 0 & c1$analysed > 0]),
        sprintf(paste0("power.csv: %d rows, also at the same level with the jackknife that leaves out one dataset ",
                       "at a time; largest difference %.0e"), nrow(w), max(off)))

  k   <- tables$corrected
  adjusted <- function(p, correction) {
    n <- length(p)
    o <- order(p)
    switch(correction, none = p <= 0.05,
           holm = seq_len(n) %in% o[cumsum(p[o] > 0.05 / (n + 1 - seq_len(n))) == 0],
           bh = seq_len(n) %in% o[seq_len(max(0, which(p[o] <= 0.05 * seq_len(n) / n)))])
  }
  off <- vapply(seq_len(nrow(k)), function(i) {
    r <- k[i, ]
    t <- test_of(r)
    x <- with_test(r$cell, t)
    f <- lapply(x, function(b) adjusted(b$raw$p[, t], r$correction))
    away  <- lapply(x, function(b) b$raw$away)
    wrong <- Map(function(f, a) f & !a, f, away)
    gap(r[c("found", "se", "flagged_wrong", "any_wrong", "wrong_share")],
        c(by_hand(Map(only, f, away)), by_hand(Map(function(f, a) only(f, !a), f, away))[1L],
          mean(vapply(wrong, any, NA)),
          if (any(unlist(f))) sum(unlist(wrong)) / sum(unlist(f)) else NA))
  }, 0)
  check(max(off) < 1e-9 && nrow(k) == 3L * sum(l$statistic == "overall"),
        sprintf("corrected.csv: %d rows, largest difference %.0e", nrow(k), max(off)))

  g   <- tables$refit
  off <- vapply(seq_len(nrow(g)), function(i) {
    r    <- g[i, ]
    own  <- if (r$reference %in% c("post", "ctad")) "pop" else r$reference
    rows <- lapply(done[[r$cell]], function(b) b$refit[b$refit$version == r$version & b$refit$reference == own, ])
    fine <- vapply(done[[r$cell]], function(b) !any(b$refit$reason %in% PF_REASONS), NA)
    x    <- done[[r$cell]][fine]
    v    <- do.call(rbind, rows[fine])
    p_of <- function(b, version) b$raw$p[, paste(r$reference, "overall answered", version)] <= 0.05
    change <- function(who) {
      before <- lapply(x, function(b) only(p_of(b, "none"), b$raw$away == who))
      after  <- lapply(x, function(b) only(p_of(b, r$version), b$raw$away == who))
      c(by_hand(before)[1L], by_hand(after)[1L], by_hand(Map(`-`, after, before)))
    }
    if (!length(x)) return(if (r$datasets == 0L && is.na(r$wrong_after)) 0 else Inf)
    expected <- c(length(x), sum(vapply(rows, function(v) !is.na(v$reason), NA)), mean(v$refits), mean(v$refits == 0),
                  mean(v$refits == 10), mean(v$refits == 10 & v$changed == 0.02), mean(v$removed) / 1000, change(FALSE),
                  change(TRUE), mean(vapply(x, function(b) b$bias[[1L]], 0)), mean(v$bias),
                  mean(vapply(x, function(b) b$bias[[2L]], 0)), mean(v$rms))
    gap(r[c("datasets", "failed", "refits", "none_removed", "ten_refits", "not_settled", "removed", "wrong_before",
            "wrong_after", "wrong_change", "wrong_change_se", "found_before", "found_after", "found_change",
            "found_change_se", "bias_before", "bias_after", "rms_before", "rms_after")], expected)
  }, 0)
  check(max(off) < 1e-9 && length(unique(g$cell)) == 44L && nrow(g) == 2L * (22L + 4L * 22L) && sum(g$failed) > 0,
        sprintf(paste0("refit.csv: 44 cells, %d rows, %d failures; compared on the datasets that all versions ",
                       "finished; largest difference %.0e"), nrow(g), sum(g$failed), max(off)))

  d   <- tables$paired
  off <- vapply(seq_len(nrow(d)), function(i) {
    r <- d[i, ]
    a <- paste(r$reference, "overall", r$distance, "none")
    b <- paste("scaled overall", r$distance, "none")
    x <- done[[r$cell]]
    v <- function(who) by_hand(lapply(x, function(z) {
      only((z$raw$p[, a] <= 0.05) - (z$raw$p[, b] <= 0.05), z$raw$away == who)
    }))
    f <- function(x) same_by_hand(x, a) - same_by_hand(x, b)
    any_away <- any(x[[1L]]$raw$away)
    gap(r[c("wrong", "wrong_se", "found", "found_se", "found_same", "found_same_se")],
        c(v(FALSE), v(TRUE), if (any_away) f(x) else NA, if (any_away) slow_jackknife(x, f) else NA))
  }, 0)
  check(max(off) < 1e-9 && setequal(d$cell, new$id[new$type != "cont" & c1$analysed > 0]) && all(d$minus == "scaled"),
        sprintf("paired.csv: %d rows, largest difference %.0e", nrow(d), max(off)))

  # Rules: the numbers from the tables that have just been checked
  rule <- function(number, reference, measure) {
    z <- tables$rules
    z <- z$value[z$rule == number & z$reference == reference & z$measure == measure]
    if (length(z) == 1L) z else stop("rules.csv: ", number, " ", reference, " ", measure, call. = FALSE)
  }
  REFS <- c("chisq", "pop", "scaled", "post", "ctad")
  main <- function(x) x[x$statistic == "overall" & x$version == "none", ]
  a <- main(l)[main(l)$block == "2a" & main(l)$type != "cont", ]
  b <- main(w)[main(w)$block %in% c("2b", "2c", "2d") & main(w)$type != "cont", ]
  mean_in <- function(x, column) vapply(REFS, function(r) mean(x[[column]][x$reference == r]), 0)
  each <- function(measure) vapply(REFS, function(r) rule(2, r, measure), 0)
  sec  <- (c1$sec_simulated + c1$sec_scaled)[c1$block == "2a" & c1$type != "cont"]
  off  <- c(gap(each("kept"), vapply(REFS, function(r) sum(a$kept[a$reference == r]), 0)),
            gap(each("power_same"), mean_in(b, "power_same")),
            gap(each("mean_deviation"), mean_in(a, "max_deviation")),
            gap(rule(2, "scaled", "seconds"), mean(sec)))
  check(max(off) < 1e-9 && length(unique(b$cell)) == 57L && length(unique(a$cell)) == 30L,
        "rule 2: 30 cells for the level (kept in ", toString(each("kept")),
        "), 57 for the power; means as from the tables")
  e <- main(k)[main(k)$block %in% c("2b", "2c", "2d") & main(k)$type == "cont", ]
  one <- utils::read.csv(file.path(PF_DIR, "results_part1", "rules.csv"))
  off <- c(gap(rule(4, "chisq", "holm_found_ratio"),
               mean(e$found[e$correction == "holm"]) / mean(e$found[e$correction == "none"])),
           gap(rule(4, "chisq", "bh_wrong_share"), mean(e$wrong_share[e$correction == "bh"], na.rm = TRUE)),
           gap(rule(4, "scaled", "bh_wrong_share"),
               one$value[one$rule == 4 & one$reference == "scaled" & one$measure == "bh_wrong_share"]))
  check(max(off) < 1e-9 && length(unique(e$cell)) == 34L && is.na(rule(4, "post", "bh_wrong_share")),
        "rule 4: 34 continuous cells, ordinal items from part 1, none there for `post`")
  off <- unlist(lapply(REFS[-1L], function(r) lapply(c("p01", "bh"), function(v) {
    x    <- g[g$version == v & (g$reference == r | g$reference == "chisq") & !is.na(g$wrong_after), ]
    kind <- function(kinds, column) mean(abs(x[[column]][x$kind %in% kinds]))
    gain <- mean(x$found_change[x$share %in% c(0.2, 0.3)])
    expected <- c(gain = gain, highest_wrong = max(x$wrong_after), passes = gain >= 0.05 & max(x$wrong_after) <= 0.075,
                  cells = nrow(x), careless_bias_after = kind(c("random", "half"), "bias_after"),
                  style_bias_before = kind(c("extreme", "agree_rev"), "bias_before"))
    gap(vapply(names(expected), function(m) rule(5, r, paste0(v, "_", m)), 0), expected)
  })))
  check(max(off) < 1e-9,
        "rule 5: gain, highest rate, decision and errors of the loadings for four references and two versions")
  h <- main(l)[main(l)$part == 3 & main(l)$cell %in% new$id[new$share == 0 & new$missing %in% c("mcar15", "mcar30")], ]
  off <- unlist(lapply(REFS, function(r) lapply(c("all", "answered"), function(z) {
    gap(rule(6, r, paste("ordinal", z, "kept", sep = "_")),
        sum(h$kept[h$type == "ord5" & h$reference == r & h$distance == z]))
  })))
  check(max(off, gap(rule(6, "chisq", "continuous_answered_kept"), sum(h$kept[h$type == "cont"]))) < 1e-9 &&
          length(unique(h$cell)) == 16L,
        "rule 6: 8 continuous and 8 ordinal cells")
  h <- main(l)[main(l)$part == 4, ]
  h$style <- grepl("_all_", h$cell)
  z <- tables$rules
  one_style <- h$style_5[h$reference == "scaled" & h$cell == "p4_one12_ord5_all_extreme"]
  check(gap(z$value[z$rule == 7], h$rate[!h$style]) < 1e-9 && sum(z$rule == 8) == 6L * sum(h$style) &&
          gap(rule(8, "scaled", "p4_one12_ord5_all_extreme_style_5"), one_style) < 1e-9,
        "rules 7 and 8: rates of ", length(unique(h$cell[!h$style])), " cells with other violations and ",
        length(unique(h$cell[h$style])), " with styles")
  check(grepl("PRELIMINARY: 87 of 87 cells, partly with fewer datasets than planned", gsub(" +", " ", text)),
        "a trial with fewer datasets is marked as preliminary")

  # Two tables of README.md from the persons, compared as printed: up to half a unit of the last digit
  marks <- function(k) c(paste0("<!-- readme_tables: ", k, " -->"), "old", paste0("<!-- end ", k, " -->"))
  names_2 <- c("rule2", "groups2", "kinds2", "shares", "factors2", "corrections2", "refit_cont", "refit_ordinal",
               "missing2", "violations", "styles2", "small2", "lost")
  writeLines(c("before", unlist(lapply(names_2, marks)), "after"), file.path(root, "README.md"))
  said    <- run("readme_tables_2to4.R", SIM_OUT = "results_n")$output
  readme  <- readLines(file.path(root, "README.md"))
  printed <- function(k) {                               # list of rows, each a list of the numbers in a column
    lines <- readme[seq(which(readme == marks(k)[1L]) + 4L, which(readme == marks(k)[3L]) - 2L)]
    lapply(strsplit(lines, " *[|] *"), function(x) {
      lapply(regmatches(x[-1L], gregexpr("[-+]?[0-9]*[.][0-9]+", x[-1L])), as.numeric)
    })
  }
  mean_cells <- function(ids, f) mean(vapply(ids, f, 0), na.rm = TRUE)
  kinds <- c("random", "half", "one_factor", "midpoint", "reversed", "straight_rev", "extreme", "agree_rev")
  off   <- unlist(Map(function(row, kind) {
    id <- new$id[new$part == 2L & new$N == 1000L & new$kind == kind & new$share == 0.1 &
                   new$model %in% c("one12", "three12")]
    column <- function(type, r) {
      id <- id[grepl(paste0("_(", type, ")_"), id)]
      t  <- paste(r, "overall answered none")
      c(mean_cells(id, function(i) if (length(done[[i]])) same_by_hand(done[[i]], t) else NA),
        mean_cells(id, function(i) if (length(done[[i]])) mean(unlist(lapply(done[[i]], function(b) {
          b$raw$p[b$raw$away, t] <= 0.05
        }))) else NA))
    }
    expected <- c(list(column("cont", "chisq")), lapply(REFS, function(r) column("ord3|ord5", r)))
    Map(gap, row[-1L], expected)
  }, printed("kinds2"), kinds))
  check(length(off) == 48L && max(off) < 0.0005 + 1e-9,
        "readme_tables_2to4.R: `kinds2` from the persons, 8 kinds, 96 numbers as printed")

  best <- vapply(REFS, function(r) sum(a$kept[a$reference == r]), 0)
  best <- names(sort(-best + vapply(REFS, function(r) mean(a$max_deviation[a$reference == r]), 0) / 1000))[1L]
  if (any(vapply(REFS, function(r) rule(2, r, "chosen") %in% 1, NA))) stop("The invented rates allow a proposal.")
  used <- if (best == "chisq") "pop" else best           # ordinal models are not fitted again with `chisq`
  rows <- c("none", paste0("random", c(5, 10, 20, 30)), paste0("half", c(5, 10, 20, 30)), "extreme10", "agree_rev10")
  off  <- unlist(lapply(list(c("refit_cont", "cont", "chisq"), c("refit_ordinal", "ord5", used)), function(z) {
    own <- if (z[3L] %in% c("post", "ctad")) "pop" else z[3L]
    Map(function(row, who) {
      id <- paste0("p2_", c("one12", "three12"), "_", z[2L], "_N1000_", who)
      x  <- lapply(id, function(i) Filter(function(b) all(is.na(b$refit$reason)), done[[i]]))
      over <- function(f) mean(vapply(x[lengths(x) > 0L], function(x) f(x), 0))
      share <- function(away) vapply(c("none", "p01", "bh"), function(v) over(function(x) {
        mean(unlist(lapply(x, function(b) b$raw$p[b$raw$away == away, paste(z[3L], "overall answered", v)] <= 0.05)))
      }), 0)
      again <- function(column) vapply(c("p01", "bh"), function(v) over(function(x) mean(vapply(x, function(b) {
        b$refit[[column]][b$refit$version == v & b$refit$reference == own]
      }, 0))), 0)
      before <- over(function(x) mean(vapply(x, function(b) b$bias[["mean"]], 0)))
      c(gap(row[[3L]], share(FALSE)), if (who == "none") length(row[[4L]]) else gap(row[[4L]], share(TRUE)),
        gap(row[[5L]], c(before, again("bias"))), gap(row[[6L]], again("refits")) / 100)
    }, printed(z[1L]), rows)
  }))
  check(length(off) == 88L && max(off) < 0.0005 + 1e-9 && grepl(paste("deviation\\):", best), said),
        "   `refit_cont` and `refit_ordinal`, 11 rows each; without a proposal of rule 2 the reference that keeps the ",
        "level in most cells is used")
  check(readme[1L] == "before" && readme[length(readme)] == "after" && !any(readme == "old") &&
          all(unlist(lapply(names_2, marks)) %in% c(readme, "old")) && grepl("NOTE: a trial, 205 cells", said) &&
          grepl("no dataset could be analysed in p4_one12_cont_t5", said) && !grepl("has no place", said),
        "   the text around the tables stays; a trial and a cell without any dataset are noted")

  cat("   The decisions, with numbers for every outcome\n")
  f <- function(name) get(name, functions)
  named <- function(...) stats::setNames(c(...), REFS)
  decide <- function(kept, power, deviation, seconds = c(0, 1, 2, 9, 8)) {
    f("rule_2")(named(kept), named(power), named(deviation), named(seconds))$chosen
  }
  level <- c(0, 12, 26, 28, 27)                          # candidates: scaled, post, ctad
  close <- c(0.9, 0.9, 0.59, 0.60, 0.585)                # their power is within .02
  check(is.na(decide(c(0, 22, 21, 22, 20), close, 1:5)) &&
          decide(c(0, 23, 10, 10, 10), c(0.9, 0.1, 0.9, 0.9, 0.9), 1:5) == "pop",
        "rule 2: no proposal if the best reference keeps the level in 22 cells, one with 23")
  check(decide(c(0, 12, 26, 28, 25), c(0.9, 0.9, 0.50, 0.60, 0.9), c(0, 0, 3, 4, 0)) == "post" &&
          decide(c(0, 12, 26, 28, 25), c(0.9, 0.9, 0.58, 0.60, 0.9), c(0, 0, 3, 4, 0)) == "scaled",
        "   three cells behind the best one is too far; .10 less power is too little, .02 less is enough")
  check(decide(level, close, c(0, 0, 0.02, 0.03, 0.01)) == "ctad" &&
          decide(level, close, c(0, 0, 0.02, 0.02, 0.02)) == "scaled" &&
          decide(level, close, c(0, 0, 0.03, 0.02, 0.02)) == "ctad",
        "   then the smallest deviation, and if it is equal the fastest one, among all three or two of them")
  r4 <- f("rule_4")
  check(r4(c(0.5, 0.6), c(1, 1)) == "holm" && r4(c(0.5, 0.49), c(0.06, 0.05)) == "bh" &&
          r4(c(0.4, 0.6), c(0.05, 0.061)) == "none" && r4(c(0.4, NA), c(0.07, NA)) == "none" &&
          is.na(r4(c(0.6, NA), c(0.05, NA))) && is.na(r4(c(0.4, NA), c(0.05, NA))),
        "rule 4: Holm, Benjamini-Hochberg, none; undecided only if a missing number decides")
  r5 <- f("rule_5")
  check(r5(c(0.04, 0.06), c(0.05, 0.075)) && !r5(c(0.04, 0.059), 0.05) && !r5(0.2, c(0.05, 0.0751)),
        "rule 5: passes, too little gain, too many wrongly flagged in one cell")
  r6 <- function(all, answered, deviation = c(1, 1, 1, 2, 1), reference = "scaled") {
    m <- function(x, y) matrix(c(x, y), 5L, dimnames = list(REFS, c("all", "answered")))
    unname(f("rule_6")(m(all, answered), m(deviation, deviation), reference))
  }
  is <- function(choice, ...) identical(choice, c(...))
  check(is(r6(c(0, 0, 6, 8, 8), c(0, 0, 7, 8, 8)), "all", "scaled") &&
          is(r6(c(0, 0, 4, 8, 8), c(0, 0, 6, 1, 1)), "answered", "scaled"),
        "rule 6: the distance of lavaan unless the other one keeps the level in two cells more")
  check(is(r6(c(0, 0, 5, 8, 7), c(0, 0, 6, 1, 1)), "all", "post") &&
          is(r6(c(0, 0, 3, 8, 4), c(0, 0, 5, 1, 2)), "answered", "ctad") &&
          is(r6(c(0, 0, 5, 7, 7), c(0, 0, 5, 1, 1)), "all", "ctad") &&
          all(is.na(r6(rep(0, 5), rep(0, 5), reference = NA))),
        "   below six cells the better one of `post` and `ctad`, if equal the one with the smaller deviation")

  # The whole chain with a winner: `scaled` keeps the level in 24 cells of 2a and in seven of part 3, the others nowhere
  won   <- tables[c("cells", "level", "power", "corrected", "refit")]
  is_2a <- won$level$block == "2a" & won$level$type != "cont" & won$level$statistic == "overall" &
    won$level$version == "none"
  is_3  <- won$level$cell %in% new$id[new$part == 3L & new$type != "cont" & new$share == 0 & new$missing != "mar"]
  won$level$kept <- FALSE
  won$level$kept[which(is_2a & won$level$reference == "scaled")[1:24]] <- TRUE
  won$level$kept[which(is_3 & won$level$reference == "scaled" & won$level$distance == "all")[1:7]] <- TRUE
  won$level$rate[won$level$cell == "p4_one12_ord5_wrong_model"] <- 0.08
  won$level$rate[won$level$cell == "p4_one12_cont_ord5_as_cont"] <- 0.11
  won$refit$found_change <- 0.06
  won$refit$wrong_after[won$refit$version == "bh"] <- 0.07
  won$refit$wrong_after[which(won$refit$version == "p01" & won$refit$reference == "scaled")[3L]] <- 0.08
  text <- utils::capture.output(z <- f("rules_2to4")(won, one))
  z    <- z[!is.na(z$value) & z$value == 1 & grepl("chosen|default", paste(z$reference, z$measure)), ]
  said <- function(...) all(vapply(c(...), function(x) any(grepl(x, text, fixed = TRUE)), NA))
  chain <- c("2 scaled chosen", "4 chosen default_none", "6 chosen ordinal_distance_all", "6 scaled ordinal_chosen")
  check(identical(paste(z$rule, z$reference, z$measure), chain) && !said("Offered: p01") &&
          said("Reference: scaled", "Default: none", "Offered: bh", "distance `all`, reference `scaled`") &&
          any(grepl("Warning on the help page: .*p4_one12_ord5_wrong_model", text)) &&
          any(grepl("new question: .*p4_one12_cont_ord5_as_cont", text)),
        "the whole chain if `scaled` wins: no correction, version bh offered, distance of lavaan with `scaled`, ",
        "warnings of rule 7")

  cat("   Real datasets with few simulated persons\n")
  ids <- c("p2_three12_ord5_N1000_random20", "p2_one12_cont_N1000_extreme10", "p3_one12_ord5_N300_random10_mar",
           "p4_one12_ord5_all_extreme")
  for (id in ids) {
    x <- lapply(1:3, function(d) pf_dataset(cell_of(id), d, 500L, 20L))
    save_chunk("results_r", cell_of(id), 1L, x)
    save_chunk("results_s", cell_of(id), 1L, x[1L])
    save_chunk("results_s", cell_of(id), 2L, x[2:3])
  }
  first  <- run("summarise.R", SIM_OUT = "results_r", SIM_DATASETS = 3)$output
  second <- run("summarise.R", SIM_OUT = "results_s", SIM_DATASETS = 3)$output
  same <- vapply(c("cells", "level", "power", "corrected", "refit", "paired", "rules"), function(f) {
    identical(readLines(file.path(root, "results_r", paste0(f, ".csv"))),
              readLines(file.path(root, "results_s", paste0(f, ".csv"))))
  }, NA)
  check(all(same) && identical(first, second) && grepl("4 of the 205 cells", first) && grepl("PRELIMINARY", first),
        "4 cells with 3 datasets: the same tables from one and from two chunks per cell")
  wrong <- run("summarise.R", SIM_OUT = "results_r", SIM_DATASETS = 4, expect_error = TRUE)
  check(wrong$status != 0L && grepl("blocks 4 are missing", wrong$output), "a missing dataset is refused")
  save_chunk("results_r", cell_of("p1_one06_ord2"), 1L, list(list(block = 1L, sec = c(a = 1))))
  wrong <- run("summarise.R", SIM_OUT = "results_r", SIM_DATASETS = 3, expect_error = TRUE)
  check(wrong$status != 0L && grepl("in one directory", wrong$output),
        "chunks of part 1 and of parts 2 to 4 in one directory are refused")
}

unlink(root, recursive = TRUE)
cat("\nAll checks", if (length(args)) paste("of section", paste(args, collapse = " ")), "passed.\n")
