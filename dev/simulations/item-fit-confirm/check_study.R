# Checks of the code of the study: common.R, chunk_plan.R, run_chunk.R, summarise.R and rules.R. Runs one to two
# minutes, writes only to a temporary directory, stops at the first failure. check.R has the checks of quick.R and
# sizes.R.
#
#   Rscript dev/simulations/item-fit-confirm/check_study.R
#
# Needs lavaan and pkgload and starts up to 2 worker processes.

source(file.path("dev", "simulations", "item-fit-confirm", "rules.R"))    # sources common.R

check <- function(what, a, b, tolerance = 1e-8) {
  if (length(a) != length(b) && length(b) != 1L) stop(what, ": different lengths.", call. = FALSE)
  d <- max(abs(a - b))
  if (!is.finite(d) || d > tolerance) stop(what, ": largest difference ", format(d), call. = FALSE)
  cat(sprintf("ok  %-100s %.1e\n", what, d))
}
same <- function(what, a, b) {
  if (!identical(a, b)) stop(what, ": not the same.", call. = FALSE)
  cat("ok  ", what, "\n", sep = "")
}
cells   <- fc_cells()
cell_of <- function(id, N = NULL) {
  cell <- cells[cells$id == id, ]
  if (!is.null(N)) cell$N <- N
  cell
}
cond_of <- function(part, cond) {
  k <- fc_conditions(part)
  k[k$cond == cond, ]
}

# Cells, conditions, seeds ------------------------------------------------------------

conds <- lapply(seq_len(nrow(cells)), function(i) fc_conds(cells[i, ]))
count <- function(f) as.vector(tapply(vapply(conds, f, 0), cells$part, sum))
check("groups of the parts A to D", as.vector(table(cells$part)), c(32, 12, 48, 36), 0)
check("cells of the parts", count(nrow), c(32, 96, 1128, 180), 0)
check("datasets of the parts", count(function(k) sum(k$n)), c(32000, 5760, 112800, 90000), 0)
out <- setdiff(fc_conditions("C")$cond, conds[[which(cells$id == "C_one04_ord3v_N200")]]$cond)
same("the only size that three categories cannot reach", out, "ceiling_15_l5")
seeds <- unlist(lapply(seq_len(nrow(cells)), function(i) {
  unlist(lapply(seq_len(nrow(conds[[i]])), function(k) {
    fc_seed(cells[i, ], conds[[i]]$index[k], seq_len(conds[[i]]$n[k]))
  }))
}))
mine <- c(seeds, seeds + FC_SEED_ITEM_FIT)
if (anyNA(mine) || anyDuplicated(mine) || max(mine) >= 2^31) stop("The seeds are not unique.", call. = FALSE)
# The largest seeds of ../item-fit-statistics/ and of pilot.R
if (min(mine) <= 1400000000L) stop("The seeds are in the range of another study.", call. = FALSE)
cat("ok ", length(seeds), "different seeds from", min(seeds), "to", max(seeds), "and as many for item_fit()\n")

# Plan --------------------------------------------------------------------------------

rscript <- file.path(R.home("bin"), "Rscript")
# Runs a script of the study with settings; returns its output
run <- function(script, ...) {
  set <- c(...)
  old <- Sys.getenv(names(set), NA, names = TRUE)
  do.call(Sys.setenv, as.list(set))
  on.exit({
    Sys.unsetenv(names(old)[is.na(old)])
    if (any(!is.na(old))) do.call(Sys.setenv, as.list(old[!is.na(old)]))
  })
  log <- tempfile()
  res <- suppressWarnings(system2(rscript, shQuote(file.path(FQ_DIR, script)), stdout = TRUE, stderr = log))
  if (!is.null(attr(res, "status"))) stop(script, " failed: ", paste(readLines(log), collapse = "\n"), call. = FALSE)
  res
}
for (part in names(FC_DATASETS)) for (chunk in c("auto", "37")) {
  if (chunk == "37" && part %in% c("A", "D")) chunk <- "170"              # at most 256 jobs
  # system2() splits long lines
  json <- paste(run("chunk_plan.R", SIM_CELLS = paste0("^", part, "_"), SIM_CHUNK = chunk), collapse = "")
  rows <- regmatches(json, gregexpr('"cell":"[^"]+","from":[0-9]+,"to":[0-9]+', json))[[1L]]
  plan <- utils::read.csv(text = gsub('"(cell|from|to)":', "", rows), header = FALSE,
                          col.names = c("cell", "from", "to"))
  done <- unlist(lapply(seq_len(nrow(plan)), function(i) paste(plan$cell[i], plan$from[i]:plan$to[i])))
  of   <- cells$id[cells$part == part]
  want <- paste(rep(of, each = FC_DATASETS[[part]]), seq_len(FC_DATASETS[[part]]))
  if (anyDuplicated(done) || !setequal(done, want) || nrow(plan) > 256L) stop("Wrong plan.", call. = FALSE)
  cat("ok  plan of part ", part, ", SIM_CHUNK = ", chunk, ": every dataset once, ", nrow(plan), " jobs\n", sep = "")
}

# Data --------------------------------------------------------------------------------

# Factors: moments by integration over z, and the correlation by integration over two normal variables
z <- (-900:900) / 100
w <- stats::dnorm(z) / 100
for (f in c("skew1", "mixture")) {
  x <- FC_FACTORS[[f]](z)
  skew <- if (f == "skew1") 1 else 1.567
  check(paste0(f, ": mean, variance and skewness"), c(sum(w * x), sum(w * x^2), sum(w * x^3)), c(0, 1, skew), 5e-4)
  g <- expand.grid(a = z[seq(1, 1801, 10)], b = z[seq(1, 1801, 10)])
  product <- FC_FACTORS[[f]](g$a) * FC_FACTORS[[f]](FC_RHO[[f]] * g$a + sqrt(1 - FC_RHO[[f]]^2) * g$b)
  check(paste0(f, ": two factors correlate .5"), sum(product * stats::dnorm(g$a) * stats::dnorm(g$b)) / 100, 0.5, 1e-5)
}
x <- seq(-2, 6, by = 0.5)                         # the distribution of fq_mixture(), from its density
m <- sum(FQ_MIX$share * FQ_MIX$mean)
s <- sqrt(sum(FQ_MIX$share * (FQ_MIX$sd^2 + FQ_MIX$mean^2)) - m^2)
p <- FQ_MIX$share[1L] * stats::pnorm(m + s * x, FQ_MIX$mean[1L], FQ_MIX$sd[1L]) +
  FQ_MIX$share[2L] * stats::pnorm(m + s * x, FQ_MIX$mean[2L], FQ_MIX$sd[2L])
check("mixture: quantiles", FC_FACTORS$mixture(stats::qnorm(p)), x, 1e-6)

big <- 2e5
for (model in c("one06", "three12")) {
  cell <- cell_of(paste0("D_", model, "_cont_N200"), big)
  l    <- c(0.7, 0.5, 0.8, 0.6, if (model == "one06") c(0.65, 0.55) else rep(c(0.7, 0.5, 0.8, 0.6), 2L))
  own <- if (model == "one06") rep(1, 6L) else rep(1:3, each = 4L)
  S   <- outer(l, l) * ifelse(outer(own, own, `==`), 1, 0.5)
  diag(S) <- 1
  for (k in c("correct", "skew1", "mix")) {
    set.seed(1)
    y <- fc_generate(cell, if (k == "correct") cond_of("A", k) else cond_of("D", k))
    check(paste0(model, ", ", k, ": covariances of the items, large sample"), stats::cov(y), S, 0.02)
    skew <- c(correct = 0, skew1 = 1, mix = 1.567)[[k]]
    check(paste0(model, ", ", k, ": third moments of the items"), colMeans(y^3), l^3 * skew, 0.06)
  }
}
for (type in c("ord2v", "ord3v", "ord5v")) {
  cum <- switch(type, ord2v = 0.5, ord3v = c(1, 2) / 3, ord5v = c(0.1, 0.3, 0.7, 0.9))
  set.seed(2)
  y <- fc_generate(cell_of(paste0("C_one12_", type, "_N200"), big), cond_of("A", "correct"))
  want <- vapply(1:12, function(j) stats::pnorm(stats::qnorm(cum) + c(-0.5, 0, 0.5)[(j - 1) %% 3 + 1]), cum)
  got  <- vapply(1:12, function(j) colMeans(outer(y[, j], seq_along(cum), `<=`)), cum)
  check(paste0(type, ": cumulative proportions of the categories, large sample"), got, want, 0.005)
}

# Curves of the misfits: all sizes, and the items that fc_generate() makes of them, with the same random numbers
off <- unlist(lapply(names(FC_TYPES), function(type) {
  k <- fc_conditions("C")
  vapply(seq_len(nrow(k)), function(i) {
    a <- fc_misfits(type, k[i, ])
    if (is.na(a$amplitude)) return(0)
    fq_size(fq_curve(k$kind[i], a$amplitude, a$loading), a$loading, fc_tau(type, a$item)) - k$size[i]
  }, 0)
}))
check("sizes of the misfits of all conditions and types", off, 0, 2e-4)
for (type in c("cont", "ord5v")) for (cond in c("ceiling_10_l5", "wave_10_l8", "twobad")) {
  cell <- cell_of(paste0("B_three12_", type, "_N500"), big)
  k    <- cond_of(if (cond == "twobad") "D" else "B", cond)
  set.seed(3)
  y <- fc_generate(cell, k)
  set.seed(3)
  z <- matrix(stats::rnorm(big * 3), big)
  x <- z[, 1L]                                    # the first factor; chol() leaves it as it is
  e <- matrix(stats::rnorm(big * 12), big)
  items <- switch(cond, ceiling_10_l5 = 2L, wave_10_l8 = 3L, twobad = 2:3)
  for (j in items) {
    l <- c(0.7, 0.5, 0.8)[j]
    shift <- if (type == "cont") 0 else c(-0.5, 0, 0.5)[j]
    a <- fq_amplitude(if (cond == "twobad") "quadratic" else sub("_.*", "", cond), 0.10, l,
                      if (type != "cont") stats::qnorm(c(0.1, 0.3, 0.7, 0.9)) + shift)
    sys  <- switch(cond, ceiling_10_l5 = l * pmin(x, a), wave_10_l8 = l * x + a * sin(4 * x),
                   twobad = l * x + a * (x^2 - 1) / sqrt(2))
    mine <- sys + sqrt(1 - l^2) * e[, j]
    if (type == "cont") {
      check(paste0(type, ", ", cond, ": item ", j, " has the curve"), y[, j], mine, 2e-3)
      off <- stats::residuals(stats::lm(sys ~ x))
      check("  its size in this sample, by lm()", sqrt(mean(off^2) / stats::var(y[, j])), 0.10, 0.003)
    } else {
      mine <- findInterval(mine, stats::qnorm(c(0.1, 0.3, 0.7, 0.9)) + shift) + 1
      # The amplitudes of sizes.csv are rounded to four digits
      check(paste0(type, ", ", cond, ": share of other answers than with the curve, item ", j), mean(y[, j] != mine), 0,
            1e-4)
    }
  }
}

# Fit ---------------------------------------------------------------------------------

numbers <- function(raw) unlist(raw[c("lambda", "nu", "theta", "tau", "phi", "alpha")])
set.seed(4)
for (id in c("A_one04_cont_N200", "A_one06_ord3v_N1000")) {
  cell <- cell_of(id)
  y    <- fc_generate(cell, cond_of("A", "correct"))
  old  <- fi_try_fit(as.data.frame(y), list(model = cell$model, type = FC_TYPES[[cell$type]], N = cell$N), lean = TRUE)
  check(paste0(id, ": the fit is that of fi_try_fit()"), numbers(fc_fit(y, cell)$raw), numbers(fi_params(old$fit)), 0)
}
syntax <- "f1 =~ y1 + y2 + y3 + y4
           f2 =~ y5 + y6 + y7 + y8
           f3 =~ y9 + y10 + y11 + y12"
for (type in c("cont", "ord3v")) {
  cell <- cell_of(paste0("B_three12_", type, "_N500"))
  y    <- fc_generate(cell, cond_of("A", "correct"))
  fit  <- if (type == "cont") lavaan::cfa(syntax, as.data.frame(y), std.lv = TRUE, meanstructure = TRUE) else
    lavaan::cfa(syntax, as.data.frame(y), std.lv = TRUE, ordered = TRUE)
  check(paste0("three12, ", type, ": the fit is that of a plain call of lavaan"), numbers(fc_fit(y, cell)$raw),
        numbers(fi_params(fit)), 0)
}
y[y[, 2L] == 3, 2L] <- 2
same("a dataset without one of the categories is not used", fc_fit(y, cell)$status, "missing category")

# Second fit against its definition ---------------------------------------------------

# Statistics of the items of one factor from probabilities and sums that are written out. The draws for pv5 come from
# fs_draw(), so that the same random numbers are used.
by_definition <- function(y, lambda, nu, theta, tau) {
  X <- (-60:60) / 10
  phi <- stats::dnorm(X) / sum(stats::dnorm(X))
  J <- ncol(y)
  prob <- function(j, x) {
    a <- cbind(-Inf, sapply(tau[[j]], function(t) (t - lambda[j] * x) / sqrt(theta[j])), Inf)
    # Differences of the nearer tails, so that the probabilities of almost impossible answers are precise
    t(apply(a, 1L, function(r) ifelse(r[-1L] + r[-length(r)] > 0, -diff(stats::pnorm(-r)), diff(stats::pnorm(r)))))
  }
  mv <- function(j, x) {
    if (is.null(tau)) return(list(m = nu[j] + lambda[j] * x, v = rep(theta[j], length(x))))
    p <- prob(j, x)
    m <- drop(p %*% seq_len(ncol(p)))
    list(m = m, v = rowSums(p * outer(-m, seq_len(ncol(p)), `+`)^2))
  }
  on_nodes <- if (!is.null(tau)) lapply(seq_len(J), prob, x = X)
  w <- t(sapply(seq_len(nrow(y)), function(i) {
    p <- phi
    for (j in seq_len(J)) {
      p <- p * if (is.null(tau)) stats::dnorm(y[i, j], nu[j] + lambda[j] * X, sqrt(theta[j])) else
        on_nodes[[j]][, y[i, j]]
    }
    p / sum(p)
  }))
  share <- function(B) sapply(seq_len(B), function(b) {
    pmax(pmin(X + 0.05, stats::qnorm(b / B)) - pmax(X - 0.05, stats::qnorm((b - 1) / B)), 0) / 0.1
  })
  eta <- fs_draw(t(w))
  t(sapply(seq_len(J), function(j) {
    at <- mv(j, X)
    D  <- sapply(seq_along(X), function(q) sum(w[, q] * (y[, j] - at$m[q])))
    M  <- colSums(w)
    q1 <- mean(sapply(1:5, function(d) {
      z <- mv(j, eta[, d])
      item_bin_stat(y[, j] - z$m, z$m, 10, "bins", z$v)$q1
    }))
    c(pv5 = q1, chi_post = sum(colSums(D * share(10))^2 / colSums(M * at$v * share(10))),
      cvm_post = sum(phi * (cumsum(D) / sqrt(nrow(y)))^2), rmsd_post = sqrt(sum(phi * (D / M)^2)),
      colSums(D * share(20)) / colSums(M * share(20)))
  }))
}
FC_R <- 19L                                       # fewer datasets than in the study, to save time
for (id in c("A_one04_ord3v_N200", "A_three12_cont_N200")) {
  cell   <- cell_of(id)
  model  <- if (cell$model == "one04") "f1 =~ y1 + y2 + y3 + y4" else syntax
  set.seed(5)
  y   <- fc_generate(cell, cond_of("A", "correct"))
  raw <- fc_fit(y, cell)$raw
  all_items <- function(y) {
    # lavaan() leaves the random numbers as they were when it was called. Data that are drawn only within the call
    # would therefore be the same every time.
    force(y)
    f <- if (cell$type == "cont") lavaan::cfa(model, as.data.frame(y), std.lv = TRUE, meanstructure = TRUE) else
      lavaan::cfa(model, as.data.frame(y), std.lv = TRUE, ordered = TRUE)
    if (!lavaan::lavInspect(f, "post.check")) return(NULL)
    est <- lavaan::lavInspect(f, "est")
    do.call(rbind, lapply(seq_len(ncol(est$lambda)), function(k) {
      at  <- which(est$lambda[, k] != 0)
      l   <- est$lambda[at, k]
      tau <- if (cell$type != "cont") split(est$tau[, 1L], rep(1:4, each = 2L))[at]
      by_definition(y[, at], if (sum(l) < 0) -l else l, est$nu[at, 1L], diag(est$theta)[at], tau)
    }))
  }
  # With this seed some datasets are drawn again, and in none of the others an item has almost no residual variance:
  # Q1 and chi_post of fs_stats() are then rounding errors divided by almost 0
  set.seed(10)
  obs  <- fc_stats(raw, y, cell$type)
  fast <- fc_second_fit(raw, obs, cell)
  set.seed(10)
  sets <- list(suppressWarnings(all_items(y)))
  check(paste0(id, ": observed statistics are those of their definition"), obs$x / sets[[1L]], 1, 1e-4)
  lost <- 0L
  while (length(sets) < FC_R + 1L) {
    one <- suppressWarnings(all_items(fi_simulate(raw, cell$N)))
    if (is.null(one)) lost <- lost + 1L else sets[[length(sets) + 1L]] <- one
  }
  slow <- t(sapply(seq_len(cell$J), function(j) {
    v <- t(sapply(sets, function(s) s[j, ]))
    r <- v[, 5:24]
    v <- cbind(v[, 1:4], apply(r, 1L, function(x) max(abs(x - colMeans(r)) / apply(r, 2L, stats::sd))))
    sapply(1:5, function(s) sum(v[, s] >= v[1L, s]) / nrow(v))
  }))
  check(paste0(id, ": p-values of the second fit are those of a plain loop"), fast$p, slow, 1e-12)
  check(paste0(id, ": mean RMSD of the refitted datasets, and datasets drawn again"), c(fast$rmsd, fast$redrawn),
        c(rowMeans(sapply(sets[-1L], function(s) s[, 4L])), lost), 1e-4)
}

# One dataset -------------------------------------------------------------------------

same("pv5 is the mean over five draws", FS_DRAWS, 5L)
cell <- cell_of("A_one04_ord3v_N200")
with <- fc_dataset(cell, "correct", 1L, refit = TRUE)
less <- fc_dataset(cell, "correct", 1L, refit = FALSE)
if (with$status != "ok" || less$status != "ok") stop("The dataset was not analysed.", call. = FALSE)
same("the other p-values do not depend on the second fit", with$p[, colnames(less$p)], less$p)
same("tests of part A", colnames(with$p), c(outer(FQ_STATS, 0:1, paste, sep = ".norm."), paste0(FQ_STATS, ".sim.0"),
                                              paste0(FC_REFIT, ".refit.0")))

# An item that is fitted almost without residual variance, with answers that are certain in most bins
raw <- list(ov = paste0("y", 1:4), lv = "f1", lambda = matrix(c(0.6, 0.5, 0.995, 0.6)), nu = numeric(4L),
            theta = diag(1 - c(0.6, 0.5, 0.995, 0.6)^2), tau = rep(list(c(0.2, 0.9)), 4L), alpha = 0, phi = matrix(1))
set.seed(7)
p <- fq_test(raw, fi_simulate(raw, 200L), ref = c("norm", "sim"), adjust = 0:1, draws = 2000L)$items
if (anyNA(p[c("norm", "sim")])) stop("The p-values of such an item are missing.", call. = FALSE)
p <- p[p$item == 3L, ]
check("item almost without residual variance: p-values of norm and sim (99 datasets)", p$norm, p$sim, 0.1)

invisible(fc_load(package = TRUE))
cell <- cell_of("B_three12_cont_N500")
k    <- cond_of("B", "wave_10_l8")
res  <- fc_dataset(cell, k$cond, 1L)
if (res$status != "ok") stop(res$status, call. = FALSE)
set.seed(fc_seed(cell, k$index, 1L), "Mersenne-Twister", "Inversion", "Rejection")
y   <- as.data.frame(fc_generate(cell, k))
fit <- lavaan::cfa(syntax, y, std.lv = TRUE, meanstructure = TRUE)
direct <- lavDiag::item_fit(fit, n_sim = 19, seed = fc_seed(cell, k$index, 1L) + 400000000, plan = "sequential",
                            verbose = FALSE)
check("three12: pv5 is the p-value of item_fit()", res$p[, "pv5.refit.0"], direct$p_value, 1e-12)

# Workers and chunks ------------------------------------------------------------------

root <- tempfile("study")
strip <- function(files) {
  all <- do.call(c, lapply(files, function(f) readRDS(f)$datasets))
  key <- vapply(all, function(d) paste(d$cond, d$dataset), "")
  lapply(all[order(key)], function(d) d[names(d) != "sec"])
}
chunk_files <- function(out) list.files(file.path(root, out, "chunks"), full.names = TRUE)
compute <- function(out, from, to, workers) {
  invisible(run("run_chunk.R", SIM_ROOT = root, SIM_OUT = out, SIM_CELL = "D_one04_ord3v_N200", SIM_FROM = from,
                SIM_TO = to, SIM_WORKERS = workers))
}
compute("results_one", 1, 3, 1)
compute("results_two", 1, 1, 2)
compute("results_two", 2, 3, 2)
same("the same results with one and two workers and with another division into chunks",
     strip(chunk_files("results_one")), strip(chunk_files("results_two")))

# Summary of made-up results ----------------------------------------------------------

# Part B, three factors, four datasets per condition; the third one failed. Item 3 misfits with a loading of .8.
cell  <- cell_of("B_three12_cont_N500")
tests <- colnames(res$p)
made  <- function(cond, dataset) {
  if (dataset == 3L) return(list(cond = cond, dataset = 3L, status = "error: a, \"b\"\nc", sec = 1))
  p <- matrix(0.5, 12L, length(tests), dimnames = list(NULL, tests))
  p[3L, "max20.norm.0"]   <- c(0.05, 0.20, NA, 0.01)[dataset]         # rejects in 2 of 3
  p[3L, "max20.refit.0"]  <- c(0.05, 0.04, NA, 0.01)[dataset]         # in all
  p[4L, "max20.norm.0"]   <- c(0.01, 0.50, NA, 0.50)[dataset]         # same factor: 1 of 3 other items, 1 dataset
  p[5L, "max20.norm.0"]   <- c(0.01, 0.01, NA, 0.50)[dataset]         # other factor
  p[3L, "max20.norm.1"]   <- 0.9
  p[5L, "max20.norm.1"]   <- 0.9
  # The test of the skewness rejects for factor 1 in dataset 1 and for factor 2 in dataset 2
  skew <- list(c(0.05, 0.5, 0.5), c(0.5, 0.01, 0.5), NULL, c(0.5, 0.5, 0.5))[[dataset]]
  list(cond = cond, dataset = dataset, status = "ok", p = p, skew = skew, rmsd = (1:12) / 100,
       rmsd_ref = rep(0.02, 12L), redrawn = dataset, sec = 1)
}
save_made <- function(out, datasets) {
  dir.create(file.path(root, out, "chunks"), recursive = TRUE)
  tasks <- expand.grid(cond = fc_conds(cell)$cond, dataset = datasets, stringsAsFactors = FALSE)
  saveRDS(list(cell = cell, versions = fc_versions(TRUE), platform = list(R = "R", os = "os"), from = 1L, to = 4L,
               datasets = Map(made, tasks$cond, tasks$dataset)), file.path(root, out, "chunks", "made.rds"))
}
save_made("results_partB", 1:4)
invisible(run("summarise.R", SIM_ROOT = root, SIM_OUT = "results_partB", SIM_DATASETS = 4))
read <- function(name) utils::read.csv(file.path(root, "results_partB", paste0(name, ".csv")))
r <- read("rates")
r <- r[r$cond == "wave_10_l8" & r$stat == "max20", ]
r <- r[match(c("norm 0", "norm 1", "norm if", "refit 0"), paste(r$ref, r$adjusted)), ]
check("summarise.R: datasets", r$n, 3, 0)
check("summarise.R: rate of the item with misfit", r$bad, c(2 / 3, 0, 1 / 3, 1), 1e-4)
check("summarise.R: its standard error", r$bad_se, c(1 / 3, 0, 1 / 3, 0), 1e-4)
check("summarise.R: rate of the other items", r$good, c(3, 0, 1, 0) / 33, 1e-4)
check("summarise.R: rate of the other items of the factor", r$good_own, c(1, 0, 0, 0) / 9, 1e-4)
check("summarise.R: test of the skewness", r$skew_test, 2 / 9, 1e-4)
a <- read("agree")
a <- a[a$cond == "wave_10_l8" & a$stat == "max20" & a$items == "bad", ]
check("summarise.R: agreement with the second fit", c(a$r_p, a$same_decision, a$rate_norm, a$rate_refit),
      c(stats::cor(c(0.05, 0.20, 0.01), c(0.05, 0.04, 0.01)), 2 / 3, 2 / 3, 1), 1e-4)
m <- read("rmsd")
m <- m[m$cond == "wave_10_l8", ]
check("summarise.R: RMSD", c(m$rmsd, m$rmsd_ref), c(0.03, 0.75 / 11, 0.02, 0.02), 1e-4)
f <- read("failures")
check("summarise.R: datasets that failed, and datasets drawn again", c(f$datasets, read("timing")$redrawn),
      c(rep(1, 8L), 7 / 3), 1e-4)
save_made("results_lack", c(1, 2, 4))
lack <- tryCatch(run("summarise.R", SIM_ROOT = root, SIM_OUT = "results_lack", SIM_DATASETS = 4),
                 error = function(e) conditionMessage(e))
if (!any(grepl("missing or occur twice", lack))) stop("summarise.R does not notice a missing dataset.", call. = FALSE)
cat("ok  summarise.R: stops if a dataset is missing\n")

# Rules with made-up rates ------------------------------------------------------------

# All tests in all cells: items that follow the model .05, and the power of every statistic and reference
tests <- rbind(expand.grid(stat = FQ_STATS, ref = "norm", adjusted = c("0", "1", "if"), stringsAsFactors = FALSE),
               data.frame(stat = FC_REFIT, ref = "refit", adjusted = "0"))
power <- c(pv5 = 0.30, chi_post = 0.50, max20 = 0.49, cvm20 = 0.50, cvm_post = 0.50, rmsd_post = 0.50)
base  <- lapply(stats::setNames(nm = names(FC_DATASETS)), function(part) {
  do.call(rbind, lapply(which(cells$part == part), function(i) {
    k <- conds[[i]]
    g <- expand.grid(t = seq_len(nrow(tests)), k = seq_len(nrow(k)))
    x <- data.frame(cells[i, c("model", "type", "N")], k[g$k, c("cond", "kind", "size", "loading", "factor")],
                    tests[g$t, ], good = 0.05, row.names = NULL)
    x$bad <- ifelse(is.na(x$kind), NA, power[x$stat])
    x[!(x$stat == "pv5" & x$model == "three12" & part == "A") & (part %in% c("A", "B") | x$ref == "norm"), ]
  }))
})
# Changes `column` of the rows of a part for which `where` is TRUE, and gives the decision
decide <- function(...) {
  x <- base
  for (change in list(...)) {
    rows <- eval(change$where, x[[change$part]])
    x[[change$part]][[change$column]][which(rows)] <- change$value
  }
  fc_rules(x)
}
set_to <- function(part, column, value, where) {
  list(part = part, column = column, value = value, where = substitute(where))
}
expect <- function(what, got, pattern) {
  if (!any(grepl(pattern, got$decision))) stop(what, ": ", paste(got$decision, collapse = " | "), call. = FALSE)
  cat("ok  rules.R: ", what, " -> ", paste(got$decision, collapse = " | "), "\n", sep = "")
}
verdict_of <- function(res, stat, ref) {
  t <- res$table
  t$verdict[t$rule == 1L & t$stat == stat & t$ref == ref & t$adjusted == "0" & t$quantity == "largest"]
}
one_cell <- quote(model == "one12" & type == "cont" & N == 1000)
expect("less than .02 apart", decide(), "^max20 with the fast p-value; always adjusted$")
expect("chi_post finds .02 more", decide(set_to("B", "bad", 0.48, stat == "max20")), "^chi_post with the fast p-value")
res <- decide(set_to("A", "good", 0.075, stat == "max20" & eval(one_cell)))
same("rules.R: .075 in a cell keeps", verdict_of(res, "max20", "norm"), "keeps")
res <- decide(set_to("A", "good", 0.0751, stat == "max20" & ref == "norm" & eval(one_cell)))
same("rules.R: .0751 in a cell is tolerated", verdict_of(res, "max20", "norm"), "tolerated")
expect("only the winner is above .075", res, "^the maintainer decides \\(mean power")
expect("both are above .075", decide(set_to("A", "good", 0.09, ref == "norm" & eval(one_cell))), "^max20 with the fast")
res <- decide(set_to("A", "good", 0.1001, stat == "max20" & eval(one_cell)))
same("rules.R: .1001 in a cell is out", verdict_of(res, "max20", "norm"), "out")
expect("max20 is out with both references", res, "^chi_post with the fast p-value")
res <- decide(set_to("A", "good", 0.035, stat == "max20"))
same("rules.R: a mean of .035 is out", verdict_of(res, "max20", "norm"), "out")
expect("the fast p-value of max20 is out with 12 items and N = 1000",
       decide(set_to("A", "good", 0.12, stat == "max20" & ref == "norm" & eval(one_cell))),
       "^max20 with the second fit; rule 4 needs the fast p-value: the maintainer decides")
res <- decide(set_to("A", "good", 0.12, stat == "max20" & ref == "norm" & N == 200 & type == "cont"))
expect("the fast p-value of max20 fails only for 200 cases", res,
       "^the maintainer decides about the reference of max20$")
if (length(res$decision) != 3L) stop("Both choices should be shown.", call. = FALSE)
expect("it fails only with 4 items",
       decide(set_to("A", "good", 0.12, stat == "max20" & ref == "norm" & model == "one04" & type == "cont")),
       "^the maintainer decides about the reference of max20$")
expect("the fast p-values find .03 less", decide(set_to("B", "bad", 0.46, ref == "norm")), "^max20 with the second fit")
expect("max20 finds less waves than the present test",
       decide(set_to("B", "bad", 0.29, stat == "max20" & kind == "wave")), "^chi_post with the fast")
expect("no candidate passes rule 1",
       decide(set_to("A", "good", 0.12, stat %in% c("chi_post", "max20") & eval(one_cell))), "^the present test stays$")
always <- set_to("D", "good", 0.11, adjusted == "1" & factor == "skew1" & type == "cont" & N == 1000 & model == "one04")
expect("always adjusted fails with skewness 1 in a cell", decide(always),
       "adjusted if the test of the skewness rejects$")
costs <- set_to("C", "bad", 0.43, adjusted == "if")
expect("adjusting after the test costs .06 of power", decide(costs), "; always adjusted$")
expect("both ways fail", decide(always, costs), "no adjustment, item_fit\\(\\) only warns")
expect("adjusting after the test finds more", decide(set_to("C", "bad", 0.495, adjusted == "if")),
       "adjusted if the test")
expect("both ways fail on average", decide(set_to("D", "good", 0.08, factor == "skew1")), "no adjustment")
res <- fc_rules(base[c("A", "D")])
expect("parts B and C are missing", res, "^cannot be made")
if (!any(grepl("Missing parts: B, C", res$report))) stop("The missing parts are not named.", call. = FALSE)
res <- fc_rules(base[c("A", "B")])
expect("parts C and D are missing", res, "rule 4 is open$")

# rules.R as a script, with part B only
invisible(run("rules.R", SIM_ROOT = root))
t <- utils::read.csv(file.path(root, "rules.csv"))
# In half of the conditions the misfit is in item 2, which never rejects in the made-up results
check("rules.R: power of the two references in rules.csv",
      t$value[t$rule == 2L & t$stat == "max20" & t$group == "all"], c(1 / 3, 1 / 2), 1e-4)
unlink(root, recursive = TRUE)
