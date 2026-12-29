# Checks of the code of the study (output in check.log, list in README.md). Stops at the first check
# that fails.
#   Rscript dev/simulations/item-fit-missing/check.R > dev/simulations/item-fit-missing/check.log
# About 4 minutes. At most 3 processes run at a time. All results are written to a temporary directory.

source(file.path("dev", "simulations", "item-fit-missing", "common.R"))
v <- fm_load()
cat("lavaan ", v$lavaan, " - lavDiag ", v$lavDiag, " - ", R.version.string, "\n", sep = "")
started <- Sys.time()
check <- function(ok, ...) {
  cat("   ", if (isTRUE(ok)) "PASS" else "FAIL", "  ", ..., "\n", sep = "")
  if (!isTRUE(ok)) stop("Check failed: ", ..., call. = FALSE)
}
cells   <- fm_cells()
cell_of <- function(id) cells[cells$id == id, ]
no_time <- function(datasets) lapply(datasets, function(d) d[names(d) != "sec"])

root <- tempfile("item_fit_missing_")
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
  out <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), file.path(FM_DIR, script),
                                  stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  status <- if (is.null(status)) 0L else status
  if (!expect_error && status != 0L) stop(script, " failed:\n", paste(out, collapse = "\n"), call. = FALSE)
  invisible(list(status = status, output = paste(out, collapse = " ")))
}

cat("\n1. Shares of missing cells, 200000 cases\n")
check(nrow(cells) == 56L && !anyDuplicated(cells$id) && identical(as.vector(table(cells$cond == "correct")), c(32L, 24L)),
      "56 cells with different ids, 24 with the correct model")
all_seeds <- unlist(lapply(seq_len(nrow(cells)), function(i) fm_seeds(cells[i, ], 1L)[c("missing", "item_fit")]))
check(!anyDuplicated(all_seeds) && length(unique(vapply(seq_len(nrow(cells)), function(i) {
  fm_seeds(cells[i, ], 1L)[["data"]]
}, 0L))) == 14L, "one seed of the complete data per base cell, own seeds of missingness and item_fit() per cell")
for (type in c("cont", "ord")) for (kind in FM_KINDS) {
  cell   <- cell_of(paste("one06", type, "N300", kind, "correct", sep = "_"))
  cell$N <- 200000L
  d      <- fm_data(cell, 1L)
  share  <- colMeans(is.na(d$data))
  label  <- sprintf("%-4s %-6s", type, kind)
  if (kind != "mar") {
    p <- c(none = 0, mcar15 = 0.15, mcar30 = 0.30)[[kind]]
    check(if (p == 0) all(share == 0) else all(abs(share - p) < 0.005),
          label, " by item: ", paste(sprintf("%.3f", share), collapse = " "))
  } else {
    y1    <- d$complete$y1
    third <- if (type == "ord") y1 else cut(y1, c(-Inf, stats::qnorm(c(1, 2) / 3), Inf), labels = FALSE)
    by    <- apply(is.na(d$data)[, 3:6], 2L, function(m) tapply(m, third, mean))
    check(all(share[1:2] == 0) && all(abs(share[3:6] - 0.25) < 0.005),
          label, " by item: ", paste(sprintf("%.3f", share), collapse = " "))
    check(max(abs(by - c(0.10, 0.25, 0.40))) < 0.01 && max(abs(prop.table(table(third)) - 1 / 3)) < 0.005,
          label, " items 3-6 by third of item 1: ", paste(sprintf("%.3f", rowMeans(by)), collapse = " "))
    # Independent given item 1: the correlation of two indicators of missingness within a third
    r <- vapply(1:3, function(k) max(abs(stats::cor(is.na(d$data)[third == k, 3:6])[upper.tri(diag(4))])), 0)
    check(max(r) < 0.02, label, " largest correlation of the indicators within a third: ", sprintf("%.3f", max(r)))
  }
}

cat("\n2. The kinds of missingness delete cells from the same complete data\n")
for (base in unique(cells$base)) {
  same <- vapply(1:3, function(rep) {
    d <- lapply(which(cells$base == base), function(i) fm_data(cells[i, ], rep))
    all(vapply(d, function(x) {
      seen <- !is.na(x$data)
      identical(x$complete, d[[1L]]$complete) && identical(x$data[seen], x$complete[seen])
    }, NA)) && identical(d[[1L]]$data, d[[1L]]$complete) &&
      !anyDuplicated(lapply(d, function(x) which(is.na(x$data))))
  }, NA)
  check(all(same), base, ", datasets 1-3")
}

cat("\n3. Reproducibility (n_sim = 19)\n")
cell <- cell_of("one06_ord_N300_mar_correct")
one  <- fm_one_dataset(cell, 2L, n_sim = 19L)
check(one$status == "ok" && identical(no_time(list(one)), no_time(list(fm_one_dataset(cell, 2L, n_sim = 19L)))),
      cell$id, ", dataset 2 computed twice")
chunk <- function(out, id, from, to, workers) {
  run("run_chunk.R", SIM_OUT = out, SIM_CELL = id, SIM_FROM = from, SIM_TO = to, SIM_WORKERS = workers,
      SIM_N_SIM = 19)
  x <- readRDS(file.path(root, out, "chunks", sprintf("%s_%04d-%04d.rds", id, from, to)))
  if (nzchar(Sys.getenv("SIM_N_SIM"))) stop("Environment variables were not reset.", call. = FALSE)
  x$datasets
}
a <- chunk("results_a", cell$id, 1L, 4L, 1L)
b <- c(chunk("results_b", cell$id, 1L, 2L, 2L), chunk("results_b", cell$id, 3L, 4L, 2L))
check(identical(no_time(a), no_time(b)), "one chunk with 1 worker and two chunks with 2 workers, 4 datasets")
check(identical(no_time(a[2L]), no_time(list(one))), "the chunk and the main process, dataset 2")

cat("\n4. The stored table against a direct call of item_fit()\n")
for (type in c("cont", "ord")) {
  cell  <- cell_of(paste0("one06_", type, "_N300_mcar15_quadratic"))
  # The default n_sim for continuous items, which are fast
  n_sim <- if (type == "ord") 19L
  d     <- fm_one_dataset(cell, 1L, n_sim = n_sim)
  data  <- fm_data(cell, 1L)$data
  model <- "f1 =~ y1 + y2 + y3 + y4 + y5 + y6"
  fit   <- if (type == "cont") {
    lavaan::cfa(model, data, std.lv = TRUE, missing = "ml")
  } else {
    lavaan::cfa(model, data, std.lv = TRUE, ordered = TRUE, missing = "pairwise")
  }
  args <- list(fit, seed = fm_seeds(cell, 1L)[["item_fit"]], plan = "sequential", verbose = FALSE)
  if (type == "ord") args$n_sim <- n_sim
  x    <- do.call(item_fit, args)
  meta <- attr(x, "lavdiag_item_fit_meta")
  tab  <- as.data.frame(x)[setdiff(names(x), c(".gid", ".group"))]
  check(identical(d$items, tab) && identical(d[c("n_sim", "redrawn", "n_nonfinite")], meta[c("n_sim", "redrawn", "n_nonfinite")]) &&
          identical(d$items$n, unname(colSums(!is.na(data))) |> as.integer()) && d$share_missing == mean(is.na(data)) &&
          d$cases_used == sum(rowSums(!is.na(data)) > 0),
        cell$id, ", n_sim = ", d$n_sim, if (type == "cont") " (default)",
        ": table, metadata, cases per item, share of missing cells, cases used")
  if (type == "cont") check(d$n_sim == 120L && meta$n_draws == 5L && meta$n_bins == 10L && meta$p_adjust == "holm",
                            "defaults of item_fit(): 120 datasets for 6 items, 5 draws, 10 bins, Holm")
}

cat("\n5. Complete data: the fit with `missing` against the fit without it\n")
for (id in c("one06_cont_N300_none_correct", "one06_cont_N1000_none_ceiling", "one06_ord_N300_none_correct",
             "one04_ord_N1000_none_correct")) {
  cell <- cell_of(id)
  data <- fm_data(cell, 1L)$data
  args <- list(FI$fi_syntax(cell$model), data = data, std.lv = TRUE)
  args <- c(args, if (cell$type == "ord") list(ordered = TRUE) else list(meanstructure = TRUE))
  x <- lavaan::coef(fm_fit(data, cell))
  y <- lavaan::coef(do.call(lavaan::cfa, args))
  check(identical(names(x), names(y)) && max(abs(x - y)) < 1e-6, id,
        sprintf(": largest difference of %d estimates %.1e", length(x), max(abs(x - y))))
}

cat("\n6. Datasets that cannot be analysed are recorded with the reason\n")
lost <- function(d, reason) {
  check(d$status == "not analysed" && d$reason == reason && is.null(d$items), reason, ": ",
        if (is.na(d$message)) "(no message)" else substr(gsub("\\s+", " ", d$message), 1L, 90L))
}
cell <- cell_of("one06_ord_N300_mcar15_correct")
data <- fm_data(cell, 1L)$data
bad  <- data
bad$y6[bad$y6 %in% 3] <- NA                               # the highest category is never observed
lost(fm_analyse(bad, cell, 1L), "missing category")
cont <- cell_of("one06_cont_N300_mcar15_correct")
bad  <- fm_data(cont, 1L)$data
bad$y6 <- 1
invisible(utils::capture.output(d <- fm_analyse(bad, cont, 1L)))   # lavaan prints a table of the items
lost(d, "fit error")
# Four items with r12 = r13 = .8, r23 = .4: the loading of item 1 on one factor would exceed 1
S <- matrix(c(1, .8, .8, .5, .8, 1, .4, .3, .8, .4, 1, .3, .5, .3, .3, 1), 4)
set.seed(1)
z <- scale(matrix(stats::rnorm(1200), 300), scale = FALSE)
heywood <- as.data.frame(2 * z %*% solve(chol(crossprod(z) / 300)) %*% chol(S))
names(heywood) <- paste0("y", 1:4)
cont4 <- cont
cont4$model <- "one04"
cont4$J     <- 4L
d <- fm_analyse(heywood, cont4, 1L)
lost(d, "improper solution")
check(length(d$fit_warnings) > 0L, "the warning of lavaan is kept: ", substr(gsub("\\s+", " ", d$fit_warnings[1L]), 1L, 90L))
lost(fm_analyse(fm_data(cont, 1L)$data, cont, 1L, n_sim = 0), "item_fit error")

cat("\n7. merge_chunks.R and summarise.R against a computation by hand\n")
# A tiny real run: two base cells, complete data and mcar30
tiny <- c("one06_cont_N300_none_correct", "one06_cont_N300_mcar30_correct", "one06_cont_N300_none_quadratic",
          "one06_cont_N300_mcar30_quadratic")
for (id in tiny) chunk("results_tiny", id, 1L, 6L, 2L)
# Invented results in the same format, with what is rare in real ones: datasets not analysed, items
# without Q1, warnings, a cell without any dataset analysed. Two chunks per cell
template <- readRDS(file.path(root, "results_tiny", "chunks", paste0(tiny[1L], "_0001-0006.rds")))
invent <- function(id, n = 40L, p_lost = 0.2) {
  cell <- cell_of(id)
  datasets <- lapply(seq_len(n), function(rep) {
    d     <- template$datasets[[1L]]
    d$rep <- rep
    d$sec <- stats::runif(1L)
    d$share_missing <- stats::runif(1L)
    if (stats::runif(1L) < 0.3) d$warnings <- "Q1 is not defined"
    if (stats::runif(1L) < p_lost) {
      d$status <- "not analysed"
      d$reason <- sample(FM_REASONS, 1L)
      d$message <- "invented"
      return(d[c("rep", "status", "reason", "message", "share_missing", "cases_used", "fit_warnings", "warnings", "sec")])
    }
    J <- cell$J
    p <- ifelse(stats::runif(J) < 0.1, NA, sample(c(1, 2, 5, 30, 90) / 100, J, TRUE))
    d$items <- data.frame(item = paste0("y", seq_len(J)), n = 300L, n_bins = 10L, rmsd = stats::runif(J),
                          q1 = ifelse(is.na(p), NA, stats::rexp(J)), p_value = p, p_adjusted = stats::p.adjust(p, "holm"))
    d$redrawn[] <- stats::rpois(4L, 1)
    d
  })
  for (part in split(seq_len(n), rep(1:2, length.out = n) |> sort())) {
    x <- template
    x$cell     <- cell
    x$from     <- min(part)
    x$to       <- max(part)
    x$datasets <- datasets[part]
    saveRDS(x, file.path(root, "results_invented", "chunks", sprintf("%s_%04d-%04d.rds", id, x$from, x$to)))
  }
}
dir.create(file.path(root, "results_invented", "chunks"), recursive = TRUE)
set.seed(7)
invented <- cells$id[cells$base %in% c("one04_ord_N1000_correct", "one06_ord_N300_ceiling", "one06_ord_N300_quadratic")]
for (id in invented) invent(id, p_lost = if (id == "one06_ord_N300_mar_quadratic") 1 else 0.2)

# Rates computed dataset by dataset with loops, from the chunks
by_hand <- function(out, id) {
  f <- list.files(file.path(root, out, "chunks"), paste0("^", id, "_[0-9]{4}-"), full.names = TRUE)
  d <- do.call(c, lapply(f, function(f) readRDS(f)$datasets))
  J <- cell_of(id)$J
  row <- function(x) {
    p <- x$items$p_value
    h <- x$items$p_adjusted
    share <- function(p) {
      p <- p[!is.na(p)]
      if (length(p)) sum(p < 0.0500001) / length(p) else NA
    }
    data.frame(rep = x$rep, all = share(p), others = share(p[-J]), target = share(p[J]),
               holm = if (all(is.na(h))) NA else as.numeric(min(h, na.rm = TRUE) < 0.05),
               holm_target = as.numeric(h[J] < 0.05), q1 = mean(is.na(x$items$q1)), share_missing = x$share_missing,
               improper = x$redrawn[["improper solution"]])
  }
  ok <- do.call(rbind, lapply(d, function(x) if (x$status == "ok") row(x)))
  list(ok = ok, n = length(d), reasons = unlist(lapply(d, function(x) if (x$status != "ok") x$reason)))
}
se    <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) < 2L) NA_real_ else sqrt(sum((x - mean(x))^2) / (length(x) - 1) / length(x))
}
avg   <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
close <- function(x, y) all(is.na(x) == is.na(y)) && all(abs(x - y) < 1e-5, na.rm = TRUE)
for (out in c("results_tiny", "results_invented")) {
  run("merge_chunks.R", SIM_OUT = out)
  run("summarise.R", SIM_OUT = out)
  s   <- utils::read.csv(file.path(root, out, "summary.csv"))
  q   <- utils::read.csv(file.path(root, out, "paired.csv"))
  ids <- if (out == "results_tiny") tiny else invented
  agree <- vapply(ids, function(id) {
    h <- by_hand(out, id)
    r <- s[s$id == id, ]
    o <- h$ok
    counts <- r$datasets == h$n && r$analysed == h$n - length(h$reasons) &&
      all(vapply(FM_REASONS, function(k) r[[gsub(" ", "_", k)]] == sum(h$reasons == k), NA))
    if (is.null(o)) return(counts && r$analysed == 0 && is.na(r$power) && is.na(r$holm_any))
    correct <- cell_of(id)$cond == "correct"
    counts && close(c(r$holm_any, r$holm_any_se, r$q1_na, r$share_missing, r$redrawn_improper_solution),
                    c(avg(o$holm), se(o$holm), mean(o$q1), mean(o$share_missing), mean(o$improper))) &&
      if (correct) {
        close(c(r$reject, r$reject_se), c(avg(o$all), se(o$all))) && is.na(r$power) && is.na(r$others)
      } else {
        close(c(r$power, r$power_se, r$others, r$others_se, r$power_holm, r$power_holm_se),
              c(avg(o$target), se(o$target), avg(o$others), se(o$others), avg(o$holm_target), se(o$holm_target))) &&
          is.na(r$reject)
      }
  }, NA)
  check(nrow(s) == length(ids) && all(agree), out, ": summary.csv, ", nrow(s), " cells")
  agree <- vapply(seq_len(nrow(q)), function(i) {
    r <- q[i, ]
    m <- cells$id[cells$base == r$base & cells$missing == r$missing]
    a <- by_hand(out, cells$id[cells$base == r$base & cells$missing == "none"])$ok
    b <- by_hand(out, m)$ok
    if (is.null(b)) return(r$n == 0 && is.na(r$diff) && r$target_neither == 0)
    ab <- merge(a, b, by = "rep")
    k  <- if (r$cond == "correct") "all" else "target"
    x  <- ab[[paste0(k, ".x")]]
    y  <- ab[[paste0(k, ".y")]]
    both <- !is.na(x) & !is.na(y)
    count <- table(factor(ab$target.x, 0:1), factor(ab$target.y, 0:1))
    r$measure == (if (r$cond == "correct") "reject" else "power") && r$n == sum(both) &&
      close(c(r$rate_none, r$rate_missing, r$diff, r$diff_se),
            c(mean(x[both]), mean(y[both]), mean(y[both]) - mean(x[both]), se(y - x))) &&
      identical(as.integer(c(r$target_neither, r$target_missing_only, r$target_none_only, r$target_both)),
                as.integer(c(count[1, 1], count[1, 2], count[2, 1], count[2, 2])))
  }, NA)
  check(nrow(q) == sum(!grepl("_none_", ids)) && all(agree), out, ": paired.csv, ", nrow(q), " rows")
}

cat("\n8. merge_chunks.R refuses incomplete or mixed cells\n")
refuse <- function(change, pattern, label) {
  dir  <- file.path(root, "results_b", "chunks")
  file <- file.path(dir, paste0("one06_ord_N300_mar_correct_0001-0002.rds"))
  keep <- readRDS(file)
  change(file, keep)
  r <- run("merge_chunks.R", SIM_OUT = "results_b", expect_error = TRUE)
  saveRDS(keep, file)
  check(r$status != 0L && grepl(pattern, r$output) && !file.exists(file.path(root, "results_b", "chunks.csv")), label)
}
refuse(function(f, x) unlink(f), "datasets 1-2 are missing", "a chunk is missing")
refuse(function(f, x) {
  x$versions$lavaan <- "0.0"
  saveRDS(x, f)
}, "differ in the version of lavaan", "another version of lavaan")
refuse(function(f, x) {
  x$versions$code <- "0"
  saveRDS(x, f)
}, "differ in the code", "other code")
run("merge_chunks.R", SIM_OUT = "results_a")
run("merge_chunks.R", SIM_OUT = "results_b")
m <- lapply(c("results_a", "results_b"), function(out) readRDS(file.path(root, out, "one06_ord_N300_mar_correct.rds")))
check(identical(no_time(m[[1L]]$datasets), no_time(m[[2L]]$datasets)), "one chunk and two chunks merge to the same cell")

cat("\n9. Estimates of the correct model with 200000 cases (information, no limit for ordinal items)\n")
# Does the estimator recover the population under this kind of missingness?
for (type in c("cont", "ord")) for (kind in c("none", "mcar30", "mar")) {
  cell   <- cell_of(paste("one06", type, "N300", kind, "correct", sep = "_"))
  cell$N <- 200000L
  e      <- lavaan::lavInspect(fm_fit(fm_data(cell, 1L)$data, cell), "est")
  bias_l <- max(abs(e$lambda[, 1L] - FI$fi_structure("one06")$lambda))
  where  <- if (type == "ord") e$tau[, 1L] - FI$fi_thresholds("ord") else e$nu[, 1L]
  text   <- sprintf("%-4s %-6s largest error: loadings %.3f, %s %.3f", type, kind, bias_l,
                    if (type == "ord") "thresholds" else "intercepts", max(abs(where)))
  if (type == "ord" && kind == "mar") cat("    INFO  ", text, "\n", sep = "") else check(max(bias_l, abs(where)) < 0.02, text)
}

unlink(root, recursive = TRUE)
cat(sprintf("\nAll checks passed (%.1f minutes).\n", as.numeric(difftime(Sys.time(), started, units = "mins"))))
