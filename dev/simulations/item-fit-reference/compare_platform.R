# Do the results depend on the machine? Recomputes a few datasets that were computed on GitHub
# (Linux), on this machine, and compares them. Use the same lavaan as there (chunks.csv):
#   SIM_LAVAAN_LIB=<library with the fork> SIM_WORKERS=2 \
#     Rscript dev/simulations/item-fit-reference/compare_platform.R           (about 10 minutes)
# Needs the .rds files of the two directories below, which are not tracked. Writes
#   compare_platform.csv        one row per dataset, scores, method and statistic (columns:
#                               fi_differences() in common.R; `a` is GitHub, `b` this machine)
#   compare_platform_ties.csv   the ML scores and the first plausible value of the same datasets,
#                               by factor: distinct values, and neighbouring values that differ by
#                               less than 1e-10 (equal up to rounding, but not equal), how many
#                               of these pairs have the same responses to the items of the factor,
#                               the smallest and the largest of these differences, and the largest
#                               relative change of the observed statistics in bins and in windows
#                               when scores and predictions are rounded to 10 decimals, which
#                               turns such pairs into ties

source(file.path("dev", "simulations", "item-fit-reference", "common.R"))
options(width = 180)
sets <- data.frame(
  dir = c(rep("results_actions_three09_n300", 3L), "results_actions_n1000"),
  id  = c(rep("three09_ord_N300_correct", 3L), "one12_ord_N1000_correct"),
  rep = c(1L, 2L, 57L, 1L)
)
stored <- lapply(seq_len(nrow(sets)), function(i) {
  x <- readRDS(file.path(FI_DIR, sets$dir[i], paste0(sets$id[i], ".rds")))
  c(x[c("cell", "R", "lavaan")],
    dataset = list(Filter(function(d) d$rep == sets$rep[i], x$datasets)[[1L]]))
})
lav  <- fi_load()
same <- vapply(stored, function(x) x$lavaan$version == lav$version, NA)
if (!all(same)) {
  stop("The stored datasets were computed with lavaan ", stored[[which(!same)[1L]]]$lavaan$version,
       ", this is ", lav$version, " (SIM_LAVAAN_LIB).", call. = FALSE)
}

near_ties <- function(case, y, item_factor, scores) {
  v     <- fi_variants()
  stats <- function(case) fi_stats(case, nrow(y), item_factor)[1L, , ]
  round10 <- function(case) {
    case[c("score", "pred")] <- lapply(case[c("score", "pred")], round, digits = 10L)
    case
  }
  a <- stats(case)
  b <- stats(round10(case))
  do.call(rbind, lapply(seq_len(ncol(case$score)), function(f) {
    o    <- order(case$score[, f])
    gap  <- diff(case$score[o, f])
    near <- which(gap > 0 & gap < 1e-10)
    own  <- y[o, item_factor == f, drop = FALSE]
    same <- rowSums(own[near, , drop = FALSE] != own[near + 1L, , drop = FALSE]) == 0
    change <- function(m) {
      k <- v$method == m
      signif(max(abs(b - a)[item_factor == f, k] / abs(a)[item_factor == f, k]), 3)
    }
    data.frame(scores = scores, factor = f, cases = nrow(y), distinct = sum(gap > 0) + 1L,
               near_ties = length(near), same_responses = sum(same),
               min_gap = if (length(near)) signif(min(gap[near]), 3) else NA,
               max_gap = if (length(near)) signif(max(gap[near]), 3) else NA,
               change_bins = change("bins"), change_window = change("window"))
  }))
}
cl  <- fi_cluster(as.integer(Sys.getenv("SIM_WORKERS", "1")))
parallel::clusterExport(cl, "near_ties")
res <- parallel::clusterApplyLB(cl, lapply(stored, function(x) list(cell = x$cell, rep = x$dataset$rep, R = x$R)),
                                function(x) {
  # The observed scores first; fi_one_dataset() sets its own seeds
  set.seed(fi_seed(x$cell, x$rep))
  fit  <- fi_try_fit(fi_generate(x$cell)$data, x$cell)$fit
  info <- lavDiag::model_info(fit)
  y    <- unclass(lavaan::lavInspect(fit, "data"))
  set.seed(fi_seed(x$cell, x$rep) + 500000000L)
  fac  <- fi_structure(x$cell$model)$factor
  pv1  <- lapply(fi_case_pv(fit, info, y), function(m) m[seq_len(nrow(y)), , drop = FALSE])
  list(ties = rbind(near_ties(fi_case_ml(fit, info, y), y, fac, "ml"), near_ties(pv1, y, fac, "pv1")),
       dataset = fi_one_dataset(x$cell, x$rep, x$R, references = "refit"))
})
parallel::stopCluster(cl)

os  <- paste(Sys.info()[c("sysname", "release")], collapse = " ")
out <- do.call(rbind, lapply(seq_along(res), function(i) {
  data.frame(cell = sets$id[i], rep = sets$rep[i], lavaan = lav$version, os_b = os,
             fi_differences(list(stored[[i]]$dataset), list(res[[i]]$dataset), "refit"))
}))
ties <- do.call(rbind, lapply(seq_along(res), function(i) {
  data.frame(cell = sets$id[i], rep = sets$rep[i], res[[i]]$ties)
}))
utils::write.csv(out, file.path(FI_DIR, "compare_platform.csv"), row.names = FALSE)
utils::write.csv(ties, file.path(FI_DIR, "compare_platform_ties.csv"), row.names = FALSE)
print(out[-(3:4)], row.names = FALSE)
print(ties, row.names = FALSE)
