# Pilot: size of each kind of misfit (README.md, "Pilot"). Power of the test with the exact
# null distribution at N = 1000, for candidate sizes; no reference is simulated.
#   SIM_WORKERS=2 Rscript dev/simulations/item-fit-reference/pilot.R <part>
# Parts (10 to 15 minutes each with 2 workers): one06; one06_ord, larger misfits for ordinal
# items, added because the sizes of the first part had almost no power there; three09_cont;
# three09_ord, without ML scores, which take 12 seconds per dataset in this model.
# Writes results_pilot/pilot_<part>.csv (rows: type, condition, size, scores, statistic).
# Part `improper` (2 minutes, one process): share of proper solutions of the three-factor
# model at N = 300 by size of the omitted cross-loading, pilot_improper.csv.
# The datasets have their own seeds, so none of them is part of the study.

source(file.path("dev", "simulations", "item-fit-reference", "common.R"))
part  <- commandArgs(trailingOnly = TRUE)[1L]
dir.create(file.path(FI_DIR, "results_pilot"), showWarnings = FALSE)

if (identical(part, "improper")) {
  fi_load()
  out <- expand.grid(size = c(0, 0.1, 0.15, 0.2), type = c("cont", "ord"), stringsAsFactors = FALSE)
  out$n <- 150L
  out$proper <- vapply(seq_len(nrow(out)), function(i) {
    cell <- data.frame(model = "three09", J = 9L, type = out$type[i], N = 300L, cond = "crossload",
                       size = out$size[i])
    mean(vapply(seq_len(out$n[i]), function(r) {
      set.seed(7000000L + r)
      fit <- suppressWarnings(fi_fit(fi_generate(cell)$data, cell))
      lavaan::lavInspect(fit, "converged") && suppressWarnings(lavaan::lavInspect(fit, "post.check"))
    }, NA))
  }, 0)
  utils::write.csv(out, file.path(FI_DIR, "results_pilot", "pilot_improper.csv"), row.names = FALSE)
  print(out, row.names = FALSE)
  quit(save = "no")
}

model <- sub("_.*$", "", part)
sizes <- switch(part,
  one06   = list(quadratic = c(0.01, 0.02, 0.03), ceiling = c(0.75, 1.0, 1.25)),
  one06_ord = list(quadratic = c(0.05, 0.10, 0.15), ceiling = c(0, 0.25, 0.5)),
  three09_cont = , three09_ord = list(crossload = c(0.1, 0.15, 0.2)),
  stop("Usage: pilot.R one06|one06_ord|three09_cont|three09_ord|improper", call. = FALSE)
)
n_null   <- 200L
n_misfit <- 100L

g <- do.call(rbind, lapply(names(sizes), function(k) data.frame(cond = k, size = sizes[[k]])))
g <- rbind(data.frame(cond = "correct", size = NA), g)
g <- merge(g, data.frame(type = if (part == model) c("cont", "ord") else sub("^.*_", "", part)), sort = FALSE)
g$model <- model
g$J     <- fi_cells()$J[match(model, fi_cells()$model)]
g$N     <- 1000L
g$idx   <- 1000L * match(part, c("one06", "three09_cont", "one06_ord", "three09_ord")) + seq_len(nrow(g))   # seeds only
jobs <- do.call(rbind, lapply(seq_len(nrow(g)), function(i) {
  data.frame(cell = i, rep = seq_len(if (g$cond[i] == "correct") n_null else n_misfit))
}))

t0 <- Sys.time()
cl <- fi_cluster(as.integer(Sys.getenv("SIM_WORKERS", "1")))
parallel::clusterExport(cl, c("g", "jobs", "part"))
res <- parallel::parLapplyLB(cl, seq_len(nrow(jobs)), function(i) {
  fi_one_dataset(g[jobs$cell[i], ], jobs$rep[i], 0L, ml = part != "three09_ord")
}, chunk.size = 10L)
parallel::stopCluster(cl)

v    <- fi_variants()
use  <- which(v$by == "pred" & v$n_bins == "10")
item <- fi_structure(model)$target
# Values of the target item: datasets x kinds x variants
values <- function(i) {
  ok <- Filter(function(x) x$status == "ok", res[jobs$cell == i])
  aperm(vapply(ok, function(x) x$obs[item, , use], matrix(0, length(FI_KINDS), length(use))), c(3, 1, 2))
}
out <- do.call(rbind, lapply(which(g$cond != "correct"), function(i) {
  x0 <- values(which(g$cond == "correct" & g$type == g$type[i]))
  x1 <- values(i)
  do.call(rbind, lapply(seq_along(FI_KINDS), function(m) {
    data.frame(g[i, c("type", "cond", "size")], scores = FI_KINDS[m], v[use, c("method", "stat")],
               n_null = dim(x0)[1], n = dim(x1)[1], n_generated = sum(jobs$cell == i),
               power = vapply(seq_along(use), function(k) {
                 mean(x1[, m, k] > stats::quantile(x0[, m, k], 1 - FI_ALPHA, names = FALSE, na.rm = TRUE),
                      na.rm = TRUE)
               }, 0), row.names = NULL)
  }))
}))
utils::write.csv(out, file.path(FI_DIR, "results_pilot", paste0("pilot_", part, ".csv")), row.names = FALSE)
cat(sprintf("%d datasets in %.1f min; not analysed: %d\n", nrow(jobs),
            as.numeric(difftime(Sys.time(), t0, units = "mins")),
            sum(vapply(res, `[[`, "", "status") != "ok")))
wide <- stats::reshape(out[out$method == "bins", c("type", "cond", "size", "scores", "stat", "power")],
                       idvar = c("type", "cond", "size", "stat"), timevar = "scores", direction = "wide")
print(wide, row.names = FALSE)
