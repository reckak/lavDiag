# Second part: equal against free loadings in three groups (12 degrees of freedom), same data as run.R.
# Usage, from the repository root:
#   Rscript dev/simulations/scaled-difference-test/run_loadings.R <process> [replications]
# Process k uses the seed 2000 + k and writes results/loadings_<k>.rds.
suppressMessages(library(lavaan))
args <- commandArgs(TRUE)
k    <- as.integer(args[1])
reps <- if (length(args) > 1L) as.integer(args[2]) else 75L
dir  <- "dev/simulations/scaled-difference-test/results"
dir.create(dir, showWarnings = FALSE)
set.seed(2000 + k)

model <- "visual =~ x1+x2+x3\ntextual =~ x4+x5+x6\nspeed =~ x7+x8+x9"
n <- 300
loadings <- matrix(0, 9, 3)
loadings[cbind(1:9, rep(1:3, each = 3))] <- .7
phi <- matrix(.3, 3, 3)
diag(phi) <- 1
sigma <- loadings %*% phi %*% t(loadings)
diag(sigma) <- 1
root <- chol(sigma)

# statistic, p-value, and whether lavaan returned a scaled test
test <- function(equal, free, ...) {
  x <- lavTestLRT(equal, free, ...)
  c(x[["Chisq diff"]][2], x[["Pr(>Chisq)"]][2], isTRUE(attr(x, "scaled")))
}
one <- function(d) {
  equal <- cfa(model, d, group = "g", group.equal = "loadings", estimator = "MLR")
  free  <- cfa(model, d, group = "g", estimator = "MLR")
  stopifnot(lavInspect(equal, "converged"), lavInspect(free, "converged"))
  c(test(equal, free), test(equal, free, method = "satorra.2000"),
    test(equal, free, method = "satorra.2000", scaled.shifted = FALSE),
    equal@test[[1]]$stat - free@test[[1]]$stat)
}

out <- NULL
for (r in seq_len(reps)) for (tail in c("normal", "t5")) {
  z <- matrix(rnorm(n * 9), n) %*% root
  if (tail == "t5") z <- z * sqrt(3 / rchisq(n, 5))
  d <- as.data.frame(z)
  names(d) <- paste0("x", 1:9)
  d$g <- rep(c("a", "b", "c"), n / 3)
  res <- tryCatch(suppressWarnings(one(d)), error = function(e) rep(NA_real_, 10))
  out <- rbind(out, data.frame(tail, t(res)))
}
names(out) <- c("tail", "sb", "sb_p", "sb_ok", "shift", "shift_p", "shift_ok", "mean", "mean_p", "mean_ok",
                "raw")
saveRDS(out, file.path(dir, paste0("loadings_", k, ".rds")))
