# How much do the p-values depend on the simulated persons or replicates? (README.md, "Number of simulated persons and
# seeds".) Dataset 1 of two cells of part 2 with its estimates, tested again and again with other random numbers.
#
#   SIM_WORKERS=6 Rscript dev/simulations/person-fit/seeds.R
#
# Combinations: `pop` and `scaled` with 2000 to 100,000 simulated persons (100 seeds each), and with 2000 persons and
# the distance of lavaan, which adds its own Monte Carlo error (20 seeds); `post` and `ctad` with 500 and 2000
# replicates (20 seeds each).
#
# Of the 1000 persons of a dataset only a few have a p-value near .05 and a score in the tails. Therefore `pop` and
# `scaled` with the exact distance also test 20,000 additional persons, drawn once per cell from the model with its
# estimates. They are the same ones for all sizes and seeds and are tested in one call with those of the dataset.
#
# Settings, all from environment variables:
#   SIM_WORKERS      worker processes (default 1)
#   SIM_SEEDS        for trials: at most so many seeds per combination (default 100, all of them)
#   SIM_OUT          name of the results directory (default results_seeds)
#   SIM_LAVAAN_LIB   as in run_chunk.R
#
# Writes <SIM_OUT>/seeds.csv and prints it. One row per cell, reference, distance (`exact` or `lavaan`), size (simulated
# persons or replicates) and group of persons by the mean of their factor scores (all, lowest 2.5%, middle 95%, highest
# 2.5%):
#   persons       in the group
#   near          those among them whose mean p-value over the seeds lies between .02 and .10
#   sd_p          standard deviation of the p-values over the seeds, root mean square over the persons `near`
#   differ_none, differ_holm, differ_bh   probability that two seeds decide differently about a person at .05, without a
#                 correction over the 1000 persons and with one. If a person is flagged with the share f of the k seeds,
#                 it is 2 f (1 - f) k / (k - 1) for two different seeds; mean over the persons
#   more_persons, more_near, more_sd_p, more_differ_none   the same for the additional persons, grouped by the scores
#                 among themselves; NA for the distance of lavaan and for `post` and `ctad`, which do not test them
#   sec           seconds per seed, with the additional persons; `scaled` includes the simulated persons, which `pop`
#                 needs as well
#   mgcv_warned   share of the seeds with a warning of mgcv (`scaled`)

source(file.path("dev", "simulations", "person-fit", "common.R"))
for (f in PF_CODE[-1L]) source(f)
if (!nzchar(Sys.getenv("SIM_OUT"))) Sys.setenv(SIM_OUT = "results_seeds")
out_dir <- pf_out_dir()
workers <- pf_env_int("SIM_WORKERS", 1L)
at_most <- pf_env_int("SIM_SEEDS", 100L)
if (at_most < 2L) stop("SIM_SEEDS must be at least 2.", call. = FALSE)
options(width = 200)

# The position of a row enters the seeds: append rows, never insert or reorder them. Part 11 of pf_seed() is not a part
# of the study; its row 99 is the seed of the additional persons.
combinations <- rbind(
  data.frame(task = "simulated", size = c(2000L, 5000L, 10000L, 20000L, 100000L), seeds = 100L),
  data.frame(task = "lavaan", size = 2000L, seeds = 20L),
  data.frame(task = "replicates", size = c(500L, 2000L), seeds = 20L)
)
MORE  <- 20000L
ids   <- c("p2_one12_ord5_N1000_random10", "p2_three12_ord5_N1000_random10")
STEPS <- c(reference = 1, lavaan = 2, post = 3, ctad = 4)

cells   <- pf_cells()
started <- lapply(seq_along(ids), function(i) {
  cell <- cells[cells$id == ids[i], ]
  par  <- pf_population(cell$model, cell$type)
  y    <- pf_sample(cell, 1L)$y
  fit  <- pf_fit(y, par)
  est  <- pf_checked_fit(y, par)$est
  how  <- pf_integration(est)[c("nodes", "common", "batch")]
  set.seed(pf_seed(list(part = 11L, idx = 100L * i + 99L), 1L, 1L))
  more <- pf_answers(pf_traits(MORE, est), est)
  mean_score <- function(y) rowMeans(do.call(pf_distance, c(list(y, est), how))$scores)
  list(y = y, fit = fit, est = est, how = how, score = mean_score(y), more = more, more_score = mean_score(more))
})

# p-values of all persons with one seed: list of p (persons x references; the additional persons follow those of the
# dataset), sec and warned
one_seed <- function(task, x, seed) {
  now   <- function() proc.time()[["elapsed"]]
  y     <- x$y
  begin <- now()
  if (task$task == "replicates") {
    again <- pf_replicated(y, x$est, seed[c("post", "ctad")], task$size, how = x$how)
    return(list(p = cbind(post = again$post$overall[, 1L], ctad = again$ctad$overall[, 1L]),
                sec = c(post = again$post$sec, ctad = again$ctad$sec), warned = FALSE))
  }
  if (task$task == "simulated") {
    tested <- pf_test(rbind(y, x$more), x$est, seed, c("pop", "scaled"), n_sim = task$size)
    p <- tested$p[, paste(c("pop", "scaled"), "overall answered")]
    colnames(p) <- c("pop", "scaled")
    return(list(p = p, sec = c(pop = sum(tested$sec[c("distance", "simulated")]), scaled = sum(tested$sec)),
                warned = any(!is.na(tested$mgcv$warning))))
  }
  # The distance of lavaan for the observed and the simulated persons in one call; the scores are the exact ones
  set.seed(seed[["reference"]])
  both <- rbind(y, pf_answers(pf_traits(task$size, x$est), x$est))
  own  <- seq_len(nrow(y))
  d    <- pf_lavaan(x$fit, seed[["lavaan"]], newdata = as.data.frame(both))
  pop  <- pf_p(d[own], d[-own])
  sec  <- c(pop = now() - begin)
  scores <- do.call(pf_distance, c(list(both, x$est), x$how))$scores
  warned <- FALSE
  z <- withCallingHandlers(
    pf_scaled(d[-own], scores[-own, , drop = FALSE], d[own], scores[own, , drop = FALSE], ncol(y) - ncol(scores)),
    warning = function(w) {
      warned <<- TRUE
      invokeRestart("muffleWarning")
    })
  list(p = cbind(pop = pop, scaled = pf_p(z$own, z$sim)), sec = c(sec, scaled = now() - begin), warned = warned)
}

tasks <- expand.grid(row = seq_len(nrow(combinations)), cell = seq_along(ids))
tasks <- do.call(rbind, Map(function(row, cell) {
  data.frame(cell = cell, row = row, combinations[row, c("task", "size")],
             seed = seq_len(min(at_most, combinations$seeds[row])), row.names = NULL)
}, tasks$row, tasks$cell))
# The slowest tasks first, so that no process waits long at the end
tasks <- tasks[order(match(tasks$task, c("replicates", "lavaan", "simulated")), -tasks$size), ]
t0 <- Sys.time()
cl <- pf_cluster(min(workers, nrow(tasks)))
results <- tryCatch(
  parallel::clusterApplyLB(cl, split(tasks, seq_len(nrow(tasks))), function(task, started, one_seed, STEPS) {
    seed <- vapply(STEPS, function(step) pf_seed(list(part = 11L, idx = 100L * task$cell + task$row), task$seed, step),
                   0L)
    one_seed(task, started[[task$cell]], seed)
  }, started = started, one_seed = one_seed, STEPS = STEPS),
  finally = parallel::stopCluster(cl)
)

differ <- function(flagged) {                            # persons x seeds
  f <- rowMeans(flagged)
  k <- ncol(flagged)
  2 * f * (1 - f) * k / (k - 1)
}
# Persons by their scores: the 2.5% with the lowest and the highest ones and those between
groups_of <- function(score) {
  tail  <- round(0.025 * length(score))
  place <- rank(score, ties.method = "first")
  list(all = place > 0, lowest = place <= tail, middle = place > tail & place <= length(score) - tail,
       highest = place > length(score) - tail)
}
# Spread of the p-values p (persons x seeds) by group: persons, near and sd_p
spread <- function(p, groups) {
  near <- rowMeans(p) >= 0.02 & rowMeans(p) <= 0.10
  var  <- apply(p, 1L, stats::var)
  do.call(rbind, lapply(groups, function(who) {
    data.frame(persons = sum(who), near = sum(who & near),
               sd_p = if (any(who & near)) sqrt(mean(var[who & near])) else NA_real_)
  }))
}
# Probability of different decisions by group, with a correction over the persons in p
differ_by <- function(p, groups, correction) {
  changes <- differ(apply(p, 2L, stats::p.adjust, method = correction) <= 0.05)
  vapply(groups, function(who) mean(changes[who]), 0)
}
table <- do.call(rbind, lapply(unname(split(seq_len(nrow(tasks)), tasks[c("row", "cell")])), function(i) {
  task   <- tasks[i[1L], ]
  x      <- started[[task$cell]]
  own    <- seq_along(x$score)
  groups <- groups_of(x$score)
  do.call(rbind, lapply(colnames(results[[i[1L]]]$p), function(reference) {
    all_p <- do.call(cbind, lapply(results[i], function(r) r$p[, reference]))
    p     <- all_p[own, , drop = FALSE]
    more  <- data.frame(more_persons = NA_integer_, more_near = NA_integer_, more_sd_p = NA_real_,
                        more_differ_none = NA_real_)
    if (task$task == "simulated") {
      more_p      <- all_p[-own, , drop = FALSE]
      more_groups <- groups_of(x$more_score)
      more <- spread(more_p, more_groups)
      names(more) <- paste0("more_", names(more))
      more$more_differ_none <- differ_by(more_p, more_groups, "none")
    }
    data.frame(cell = ids[task$cell], reference = reference,
               distance = if (task$task == "lavaan") "lavaan" else "exact",
               size = task$size, seeds = length(i), group = names(groups), spread(p, groups),
               differ_none = differ_by(p, groups, "none"), differ_holm = differ_by(p, groups, "holm"),
               differ_bh = differ_by(p, groups, "BH"), more,
               sec = mean(vapply(results[i], function(r) r$sec[[reference]], 0)),
               mgcv_warned = if (reference == "scaled") mean(vapply(results[i], `[[`, NA, "warned")) else NA,
               row.names = NULL)
  }))
}))
table <- table[order(match(table$cell, ids), match(table$reference, c("pop", "scaled", "post", "ctad")), table$distance,
                     table$size), ]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
utils::write.csv(table, file.path(out_dir, "seeds.csv"), row.names = FALSE)
cat(sprintf("lavaan %s, mgcv %s, %d tasks, %.1f min\n\n", pf_versions()$lavaan, pf_versions()$mgcv, nrow(tasks),
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
print(table, row.names = FALSE, digits = 3)
