# Pilot of the study in README.md: sizes of the omitted parameters.
#
# Usage, from the repository root, one R process per model:
#   Rscript dev/simulations/modification-band/pilot.R <model> <reps> <results-dir>
# Rejection rate of Holm's correction (at least one p_adjusted < .05) for candidate sizes, with
# normal data, ML and N = 300. The sizes in mb_omitted (common.R) are those with a rate of about
# .4 to .6. Output: <results-dir>/pilot_<model>.csv, one row per candidate. The seeds are above
# 2e6 and therefore not among those of the study.

source("dev/simulations/modification-band/common.R")

# Candidates: `size` for loadings and paths (for `~~` if there is no other parameter),
# `covariance` for the residual covariances of the scenario "several"
candidates <- utils::read.table(header = TRUE, stringsAsFactors = FALSE, text = "
  model  scenario size covariance
  one6   one      0.08 NA
  one6   one      0.09 NA
  one6   one      0.10 NA
  one6   several  0.06 0.06
  one6   several  0.07 0.07
  one6   several  0.08 0.08
  three9 one      0.18 NA
  three9 one      0.20 NA
  three9 one      0.22 NA
  three9 several  0.15 0.09
  three9 several  0.15 0.10
  three9 several  0.15 0.11
  chain9 one      0.25 NA
  chain9 one      0.30 NA
  chain9 one      0.35 NA
  chain9 several  0.20 0.09
  chain9 several  0.20 0.10
  chain9 several  0.20 0.11
  five20 one      0.18 NA
  five20 one      0.20 NA
  five20 several  0.15 0.09
  five20 several  0.15 0.10
  five20 several  0.15 0.11
  chain9 one      0.28 NA
")

pilot_one <- function(i, reps) {
  x <- candidates[i, ]
  omitted <- mb_omitted[[x$scenario]][[x$model]] # names only, the sizes come from the table
  omitted[] <- ifelse(grepl("~~", names(omitted)) & !is.na(x$covariance), x$covariance, x$size)
  sigma <- mb_population(x$model, omitted)$sigma
  res <- vapply(seq_len(reps), function(rep) {
    d <- mb_data(sigma, 300L, "normal", 2000000L + 10000L * i + rep)
    tab <- modification_indices(mb_fit(x$model, "normal", "ML", d))
    flagged <- tab$p_adjusted < mb_alpha
    c(any(flagged), flagged[match(names(omitted), paste(tab$lhs, tab$op, tab$rhs))],
      rep(NA, 4L - length(omitted)))
  }, numeric(5))
  rate <- rowMeans(res)
  data.frame(model = x$model, scenario = x$scenario,
             sizes = paste(names(omitted), omitted, collapse = "; "), reps = reps,
             reject = rate[1], reject_se = round(sqrt(rate[1] * (1 - rate[1]) / reps), 4),
             detect_1 = rate[2], detect_2 = rate[3], detect_3 = rate[4], detect_4 = rate[5])
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L || !args[1] %in% candidates$model) {
  stop("Usage: Rscript pilot.R <model> <reps> <results-dir>", call. = FALSE)
}
pkgload::load_all(".", quiet = TRUE)
dir.create(args[3], showWarnings = FALSE, recursive = TRUE)
tab <- do.call(rbind, lapply(which(candidates$model == args[1]), pilot_one,
                             reps = as.integer(args[2])))
utils::write.csv(tab, file.path(args[3], paste0("pilot_", args[1], ".csv")), row.names = FALSE)
print(tab)
