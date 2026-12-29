# Summary tables of the study "reference band or Holm's correction for modification indices"
# (README.md in this directory).
#
# Usage, from the repository root:
#   Rscript dev/simulations/modification-band/summarise.R <results-dir>
# Merges every .rds file that run.R wrote to <results-dir> and writes there
#   runs.csv    one row per cell: replicates by status, missing ones, improper solutions, time
#   level.csv   cells with a correct model, one row per cell and method
#   power.csv   cells with omitted parameters, one row per cell and method
#   paired.csv  every method minus Holm on the same datasets, one row per cell and method
# Stops if a replicate occurs twice or if the files of a cell differ in the design or in the
# versions of R and lavaan. Columns that end in _se are Monte Carlo standard errors. Only
# replicates with the status "ok" enter level.csv, power.csv and paired.csv. If lavaan has no scaled
# chi-square statistic, the replicate is left out of the rows of `chisq` only (their `reps` is then
# smaller) and counted in the column `chisq_missing` of runs.csv.

source("dev/simulations/modification-band/common.R")

mean_se <- function(x, name) {
  x <- as.numeric(x)
  se <- if (length(x) > 1L) stats::sd(x) / sqrt(length(x)) else NA_real_
  stats::setNames(data.frame(mean(x), se), c(name, paste0(name, "_se")))
}

detect_cols <- paste0("detect_", 1:4)

# Files of one cell, merged
merge_cell <- function(parts) {
  id <- parts[[1]]$cell$cell
  same <- function(name) all(vapply(parts, function(p) identical(p[[name]], parts[[1]][[name]]), NA))
  for (name in c("cell", "omitted", "draws", "R", "lavaan")) {
    if (!same(name)) stop("The files of ", id, " differ in `", name, "`.", call. = FALSE)
  }
  design <- mb_cells()[mb_cells()$cell == id, ]
  if (nrow(design) != 1L || !isTRUE(all.equal(design, parts[[1]]$cell, check.attributes = FALSE)) ||
      !identical(mb_omitted_of(design), parts[[1]]$omitted)) {
    stop("The files of ", id, " do not have the design of common.R.", call. = FALSE)
  }
  status <- do.call(rbind, lapply(parts, `[[`, "status"))
  twice <- unique(status$rep[duplicated(status$rep)])
  if (length(twice) > 0L) {
    stop(id, ": ", length(twice), " replicates occur in more than one file, e.g. ", twice[1],
         call. = FALSE)
  }
  ok <- status[status$status == "ok", ]
  # The replicates must be different datasets
  if (anyDuplicated(ok$max_z)) stop("Replicates of ", id, " have identical indices.", call. = FALSE)
  methods <- do.call(rbind, lapply(parts, `[[`, "methods"))
  if (!is.null(methods)) {
    # share of the omitted parameters that are flagged; NaN (none omitted) and NA (chisq) as NA
    methods$detect <- rowMeans(methods[detect_cols], na.rm = TRUE)
    methods$detect[is.nan(methods$detect)] <- NA
  }
  list(cell = parts[[1]]$cell, status = status, ok = ok, methods = methods,
       n_omitted = length(parts[[1]]$omitted), omitted = parts[[1]]$omitted,
       seconds = sum(vapply(parts, `[[`, 0, "seconds")), files = length(parts),
       R = parts[[1]]$R, lavaan = parts[[1]]$lavaan,
       finished = max(vapply(parts, `[[`, "", "finished")))
}

# Consecutive numbers as ranges, e.g. "5-2000"
ranges <- function(i) {
  if (length(i) == 0L) return("")
  g <- split(i, cumsum(c(TRUE, diff(i) != 1L)))
  r <- vapply(g, function(x) if (length(x) == 1L) paste(x) else paste0(x[1], "-", x[length(x)]), "")
  paste(r, collapse = ", ")
}

summarise_run <- function(x) {
  s <- x$status
  absent <- setdiff(seq_len(mb_reps(x$cell)), s$rep)
  if (length(absent) > 0L) message(x$cell$cell, ": missing replicates ", ranges(absent))
  bands <- x$methods[x$methods$method %in% c("band15", "band5"), ]
  data.frame(cell = x$cell$cell, reps = nrow(s), missing = length(absent),
             ok = sum(s$status == "ok"), not_converged = sum(s$status == "not converged"),
             mismatch = sum(s$status == "mismatch"), errors = sum(s$status == "error"),
             improper = sum(s$improper, na.rm = TRUE), with_message = sum(nzchar(s$message)),
             # bands whose p-value and points disagree; must be 0
             band_disagree = if (is.null(bands)) 0L else sum(bands$reject != (bands$n_flagged > 0)),
             # no scaled chi-square statistic (negative scaling factor)
             chisq_missing = sum(is.na(x$methods$p[x$methods$method == "chisq"])),
             n_par = paste(unique(x$ok$n_par), collapse = "/"),
             rank = paste(unique(x$ok$rank), collapse = "/"),
             files = x$files, seconds = round(x$seconds), R = x$R, lavaan = x$lavaan,
             finished = x$finished)
}

design_cols <- function(x, method, reps) {
  data.frame(x$cell[c("cell", "model", "dist", "estimator", "n")], method = method, reps = reps,
             row.names = NULL)
}

# One row per method with the columns of f(rows of the method)
by_method <- function(x, methods, f) {
  do.call(rbind, lapply(methods, function(method) {
    r <- x$methods[x$methods$method == method & !is.na(x$methods$reject), ]
    cbind(design_cols(x, method, nrow(r)), f(r))
  }))
}

summarise_level <- function(x) {
  # share of all indices with an uncorrected p < .05, the same for all methods: check of z
  uncorrected <- mean_se(x$ok$share_p05, "share_p05")
  by_method(x, mb_methods, function(r) {
    cbind(mean_se(r$reject, "reject"), mean_se(r$n_flagged, "n_flagged"), uncorrected)
  })
}

summarise_power <- function(x) {
  by_method(x, mb_methods, function(r) {
    d <- as.matrix(r[detect_cols])
    each <- do.call(cbind, lapply(detect_cols, function(k) mean_se(r[[k]], k)))
    cbind(
      omitted = paste(names(x$omitted), x$omitted, collapse = "; "),
      mean_se(r$reject, "reject"),
      # mean over the omitted parameters, and at least one of them
      mean_se(r$detect, "detect"),
      mean_se(ifelse(is.na(r$detect), NA, rowSums(d, na.rm = TRUE) > 0), "detect_any"),
      mean_se(r$n_flagged, "n_flagged"), mean_se(r$n_other, "n_other"),
      mean_se(r$n_equivalent, "n_equivalent"), each
    )
  })
}

summarise_paired <- function(x) {
  holm <- x$methods[x$methods$method == "holm", ]
  by_method(x, setdiff(mb_methods, "holm"), function(r) {
    holm <- holm[match(r$rep, holm$rep), ]
    stopifnot(!anyNA(holm$rep))
    d <- r$detect - holm$detect
    cbind(
      mean_se(r$reject - holm$reject, "diff_reject"),
      reject_only_method = sum(r$reject & !holm$reject),
      reject_only_holm   = sum(!r$reject & holm$reject),
      mean_se(d, "diff_detect"),
      detect_more_method = sum(d > 0), detect_more_holm = sum(d < 0)
    )
  })
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript summarise.R <results-dir>", call. = FALSE)
files <- list.files(args[1], pattern = "[.]rds$", full.names = TRUE)
if (length(files) == 0L) stop("No .rds files in ", args[1], call. = FALSE)
parts <- lapply(files, readRDS)
parts <- parts[order(vapply(parts, `[[`, 0L, "first"))]
id    <- vapply(parts, function(p) p$cell$cell, "")
cells <- mb_cells()$cell
unknown <- setdiff(id, cells)
if (length(unknown) > 0L) stop("Unknown cells: ", paste(unknown, collapse = ", "), call. = FALSE)
if (any(!cells %in% id)) message("Cells without results: ", paste(setdiff(cells, id), collapse = ", "))
x <- lapply(intersect(cells, id), function(i) merge_cell(parts[id == i]))
usable <- vapply(x, function(z) !is.null(z$methods), NA)
null   <- vapply(x, function(z) z$cell$scenario == "null", NA)

write_table <- function(parts, name) {
  if (length(parts) == 0L) return(invisible(NULL))
  tab <- do.call(rbind, parts)
  num <- vapply(tab, is.double, NA)
  # NaN (mean of nothing) as NA
  tab[num] <- lapply(tab[num], function(v) ifelse(is.nan(v), NA, signif(v, 4)))
  utils::write.csv(tab, file.path(args[1], name), row.names = FALSE)
  print(tab, row.names = FALSE)
}
options(width = 250, max.print = 1e5)
write_table(lapply(x, summarise_run), "runs.csv")
write_table(lapply(x[usable & null], summarise_level), "level.csv")
write_table(lapply(x[usable & !null], summarise_power), "power.csv")
write_table(lapply(x[usable], summarise_paired), "paired.csv")
