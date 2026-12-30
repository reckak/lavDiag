# Scaled chi-square difference tests and the scaled score test for one released loading.
# Usage, from the repository root: Rscript dev/simulations/scaled-difference-test/run.R <process> [replications]
# Process k uses the seed 1000 + k and writes results/part_<k>.rds. Design: see README.md.
suppressMessages(library(lavaan))
args <- commandArgs(TRUE)
k    <- as.integer(args[1])
reps <- if (length(args) > 1L) as.integer(args[2]) else 110L
dir  <- "dev/simulations/scaled-difference-test/results"
dir.create(dir, showWarnings = FALSE)
set.seed(1000 + k)

model <- "visual =~ x1+x2+x3\ntextual =~ x4+x5+x6\nspeed =~ x7+x8+x9"
n <- 300
loadings <- matrix(0, 9, 3)
loadings[cbind(1:9, rep(1:3, each = 3))] <- .7
phi <- matrix(.3, 3, 3)
diag(phi) <- 1
sigma <- loadings %*% phi %*% t(loadings)
diag(sigma) <- 1
root <- chol(sigma)

one <- function(d) {
  fit <- function(x) cfa(x, d, group = "g", group.equal = c("loadings", "intercepts"), estimator = "MLR")
  equal    <- fit(model)
  released <- fit(sub("x3", "c(q,p,p)*x3", model))
  stopifnot(lavInspect(equal, "converged"), lavInspect(released, "converged"))
  sb    <- lavTestLRT(equal, released)                          # satorra.bentler.2001, lavaan's default
  s2000 <- lavTestLRT(equal, released, method = "satorra.2000")

  # Score test of the same release. lavaan ties the groups to the first one, which is the released
  # one here, so the same model is written with the equalities to the second group.
  pt <- as.data.frame(parTable(equal))
  x3 <- pt$plabel[pt$lhs == "visual" & pt$op == "=~" & pt$rhs == "x3"]
  eq <- which(pt$op == "==" & pt$lhs %in% x3 & pt$rhs %in% x3)
  pt$lhs[eq] <- x3[2]
  pt$rhs[eq] <- x3[c(1, 3)]
  same <- lavaan(slot_par_table = as.list(pt), slot_options = lavInspect(equal, "options"),
                 slot_sample_stats = equal@SampleStats, slot_data = equal@Data, slot_cache = equal@Cache,
                 sloth1 = equal@h1)
  con <- as.data.frame(parTable(same))
  con <- con[con$op == "==", ]
  score <- lavTestScore(same, release = which(con$lhs == x3[2] & con$rhs == x3[1]), univariate = FALSE)$test

  data.frame(
    raw = equal@test[[1]]$stat - released@test[[1]]$stat,
    sb = sb[["Chisq diff"]][2], s2000 = s2000[["Chisq diff"]][2],
    score = score$X2[score$test == "score.scaled"],
    # FALSE: the scaling factor was negative and lavaan returned the unscaled test
    scaled = isTRUE(attr(sb, "scaled"))
  )
}

out <- NULL
for (r in seq_len(reps)) for (tail in c("normal", "t5")) {
  z <- matrix(rnorm(n * 9), n) %*% root
  if (tail == "t5") z <- z * sqrt(3 / rchisq(n, 5))
  d <- as.data.frame(z)
  names(d) <- paste0("x", 1:9)
  d$g <- rep(c("a", "b", "c"), n / 3)
  res <- tryCatch(suppressWarnings(one(d)), error = function(e) {
    data.frame(raw = NA, sb = NA, s2000 = NA, score = NA, scaled = NA)
  })
  out <- rbind(out, cbind(tail = tail, res))
}
saveRDS(out, file.path(dir, paste0("part_", k, ".rds")))
