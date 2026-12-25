# Re-scoring of extreme factor scores under different codings of the categories.
#
# factor_scores() re-scores the cases without a finite ML estimate with EBM through
# lavaan::lavPredict(newdata = ). This script runs factor_scores() on 21 data sets that
# differ in how the categories of the ordinal items are stored, and compares the re-scored
# cases with lavaan's EBM scores for the data of the model (no newdata, so that reference
# does not depend on how lavaan reads newdata). See README.md in this directory.
#
# Usage, from the repository root:
#   [R_LIBS=<library>] Rscript dev/simulations/newdata-labels/recoding.R <source> <out.csv> \
#     [out.rds]
#     <library>  optional library with another lavaan, put first on the library path
#     <source>   source of lavDiag to load with devtools::load_all()
#     <out.csv>  one row per data set
#     [out.rds]  optional: the whole output of factor_scores() of every data set, to compare
#                two runs with identical() (not tracked)
# No parallel workers are started (workers = 1).
args     <- commandArgs(trailingOnly = TRUE)
source   <- args[[1]]
out_file <- args[[2]]
suppressMessages(devtools::load_all(source, quiet = TRUE))
cat("R:", R.version.string, "\n")
cat("lavaan:", as.character(utils::packageVersion("lavaan")), "\n")
cat("lavDiag source:", as.character(read.dcf(file.path(source, "DESCRIPTION"), "Version")), "\n")

# Data ------------------------------------------------------------------------
# One or more factors with `n_items` ordinal items each (standardized loading 0.7),
# categories coded 1..K; `thr` is a list of threshold vectors, recycled over the items;
# the items in `cont` stay continuous. Factors correlate 0.4.
sim <- function(n = 300, n_items = 6, n_fac = 1, thr = list(c(-0.6, 0.6)), seed = 1,
                cont = integer()) {
  set.seed(seed)
  p   <- n_items * n_fac
  thr <- rep_len(thr, p)
  eta <- matrix(stats::rnorm(n * n_fac), n, n_fac)
  if (n_fac > 1) eta <- eta %*% chol(0.4 + 0.6 * diag(n_fac))
  d <- lapply(seq_len(p), function(j) {
    f  <- (j - 1) %/% n_items + 1
    ys <- 0.7 * eta[, f] + stats::rnorm(n, sd = sqrt(1 - 0.49))
    if (j %in% cont) ys else as.integer(cut(ys, c(-Inf, thr[[j]], Inf), labels = FALSE))
  })
  names(d) <- paste0("y", seq_len(p))
  as.data.frame(d)
}
model <- function(n_items = 6, n_fac = 1) {
  paste(vapply(seq_len(n_fac), function(f) {
    paste0("f", f, " =~ ", paste0("y", (f - 1) * n_items + seq_len(n_items), collapse = " + "))
  }, ""), collapse = "\n")
}
recode <- function(d, f) { d[] <- lapply(d, f); d }
ord3   <- function(x, lab, lev = lab) factor(lab[x], levels = lev, ordered = TRUE)

base1 <- sim()                                   # six items, three categories, 1..3
mixk  <- sim(thr = list(0, c(-0.6, 0.6), c(-1, 0, 1), 0, c(-0.6, 0.6), c(-1, 0, 1)), seed = 2)
base3 <- sim(n_fac = 3, n_items = 4, seed = 3)   # three factors, four items each

cases <- list(
  # the same data, stored in different ways
  c1    = list(d = base1),
  c0    = list(d = recode(base1, function(x) x - 1L)),
  c2    = list(d = recode(base1, function(x) x + 1L)),
  nc    = list(d = recode(base1, function(x) c(1, 3, 7)[x])),
  neg   = list(d = recode(base1, function(x) x - 2L)),
  dec   = list(d = recode(base1, function(x) c(0.5, 1, 1.5)[x])),
  fac   = list(d = recode(base1, function(x) ord3(x, c("low", "mid", "high")))),
  pipe  = list(d = recode(base1, function(x) ord3(x, c("a|b", "c", "d")))),
  # ordered factors with the labels 3, 2, 1: the first category has the label "3".
  # rev: items 2, 4 and 6 reverse-keyed; perm: all items, categories in the order of c1
  rev   = list(d = { d <- base1; for (j in c(2, 4, 6)) d[[j]] <- factor(d[[j]], levels = 3:1, ordered = TRUE); d }),
  perm  = list(d = recode(base1, function(x) factor(4L - x, levels = 3:1, ordered = TRUE))),
  # items with two, three and four categories; coded from 1, from 0, or both
  mixk1 = list(d = mixk),
  mixk0 = list(d = recode(mixk, function(x) x - 1L)),
  mixkm = list(d = { d <- mixk; for (j in c(1, 3, 5)) d[[j]] <- d[[j]] - 1L; d }),
  # three factors
  f3c1  = list(d = base3, m = model(4, 3)),
  f3c0  = list(d = recode(base3, function(x) x - 1L), m = model(4, 3))
)
# two groups
mg1   <- sim(n = 600, seed = 4)
mg0   <- recode(mg1, function(x) x - 1L)
mg1$g <- mg0$g <- rep(c("a", "b"), length.out = 600)
cases$mg1 <- list(d = mg1, group = "g")
cases$mg0 <- list(d = mg0, group = "g")
# three ordinal items of one factor, three continuous items of another
mx1 <- sim(n_items = 3, n_fac = 2, seed = 5, cont = 4:6)
mx0 <- mx1; mx0[1:3] <- lapply(mx0[1:3], function(x) x - 1L)
cases$mixed1 <- list(d = mx1, ordered = paste0("y", 1:3), m = model(3, 2))
cases$mixed0 <- list(d = mx0, ordered = paste0("y", 1:3), m = model(3, 2))
# missing values (15 per item), pairwise deletion
ms1 <- sim(seed = 6)
set.seed(66)
for (j in 1:6) ms1[sample(300, 15), j] <- NA
cases$miss1 <- list(d = ms1, missing = "pairwise")
cases$miss0 <- list(d = recode(ms1, function(x) x - 1L), missing = "pairwise")

# One data set ------------------------------------------------------------------
stack <- function(x) {
  do.call(rbind, lapply(if (is.list(x)) x else list(x), function(m) unclass(as.matrix(m))))
}
run <- function(cs) {
  ov <- setdiff(names(cs$d), cs[["group"]])
  a  <- list(model = if (is.null(cs[["m"]])) model() else cs[["m"]], data = cs$d,
             ordered = if (is.null(cs[["ordered"]])) ov else cs[["ordered"]], std.lv = TRUE)
  if (!is.null(cs[["group"]]))   a$group   <- cs[["group"]]
  if (!is.null(cs[["missing"]])) a$missing <- cs[["missing"]]
  fit <- do.call(lavaan::cfa, a)
  lv  <- lavaan::lavNames(fit, "lv")
  vt  <- lavaan::varTable(fit)

  w <- character()
  out <- withCallingHandlers(
    factor_scores(fit, se = TRUE, flag_column = TRUE, workers = 1),
    warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") }
  )
  # lavaan's EBM scores for the data of the model
  ebm     <- lavaan::lavPredict(fit, method = "EBM", se = "standard")
  ebm_eta <- stack(ebm)[, lv, drop = FALSE]
  ebm_se  <- stack(attr(ebm, "se"))[, lv, drop = FALSE]
  fix     <- which(out$.fs_corrected)
  dmax <- function(cols, ref) {
    if (!length(fix)) return(NA_real_)
    max(abs(as.matrix(out[fix, cols]) - ref[fix, , drop = FALSE]))
  }
  num <- as.matrix(out[c(lv, paste0(".se_", lv))])
  w   <- w[!grepl("could not be read from lavaan::varTable", w)]   # labels with "|"
  row <- data.frame(
    labels         = paste(unique(vt$lnam[vt$type == "ordered"]), collapse = " ; "),
    n              = nrow(out),
    n_rescored     = attr(out, "lavdiag_fs_meta")$n_corrected,
    max_diff_score = dmax(lv, ebm_eta),
    max_diff_se    = dmax(paste0(".se_", lv), ebm_se),
    # sum of the absolute finite scores and standard errors of all cases
    digest         = format(sum(abs(num[is.finite(num)])), digits = 15),
    warning        = gsub("\\s+", " ", paste(w, collapse = " || ")),
    stringsAsFactors = FALSE
  )
  list(row = row, out = as.data.frame(.fs_plain(out)))
}

all <- lapply(cases, run)
res <- do.call(rbind, lapply(names(all), function(nm) cbind(dataset = nm, all[[nm]]$row)))
print(res[c("dataset", "labels", "n_rescored", "max_diff_score", "max_diff_se", "digest")],
      row.names = FALSE)
cat("\nData sets with a warning:", sum(nzchar(res$warning)), "\n")
utils::write.csv(res, out_file, row.names = FALSE)
if (length(args) >= 3L) saveRDS(lapply(all, `[[`, "out"), args[[3]])
