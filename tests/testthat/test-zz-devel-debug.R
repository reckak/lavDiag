# TEMPORARY diagnostic for a worker crash on R-devel in
# lavPredict_parallel(distinct = "always"); to be removed before merging.
test_that("DEBUG: distinct chunks of lavPredict_parallel() on R-devel", {
  skip_if_not(grepl("devel|unstable", R.version$status, ignore.case = TRUE))
  fit <- .fit_hs_ord("visual =~ x1 + x2 + x3")
  dat <- tibble::as_tibble(lavaan::lavInspect(fit, "data"))
  drv <- dplyr::distinct(dat)
  drv$.ix <- seq_len(nrow(drv))
  dummy <- .create_allcat_dummy(dat, c("x1", "x2", "x3"))
  dummy$.ix <- NA_integer_
  cs <- ceiling(nrow(drv) / 2)
  idx <- split(seq_len(nrow(drv)), ceiling(seq_len(nrow(drv)) / cs))
  chunks <- lapply(idx, function(ix) dplyr::bind_rows(dummy, drv[ix, , drop = FALSE]))
  score <- function(nd) {
    lavaan::lavPredict(fit, newdata = nd, append.data = TRUE, assemble = TRUE,
                       method = "ml", transform = FALSE)
  }
  msg <- character()
  for (k in seq_along(chunks)) {
    cat("\nDEBUG in-process chunk", k, "\n")
    print(as.data.frame(chunks[[k]]))
    r <- tryCatch({ p <- score(chunks[[k]]); paste("OK", nrow(p)) },
                  error = function(e) paste("ERROR", conditionMessage(e)))
    cat("DEBUG in-process chunk", k, ":", r, "\n")
    msg <- c(msg, paste0("in-process ", k, ": ", r))
  }
  old <- future::plan(future::multisession, workers = 2)
  on.exit(future::plan(old), add = TRUE)
  for (k in seq_along(chunks)) {
    nd <- chunks[[k]]
    r <- tryCatch({
      p <- future::value(future::future(score(nd), seed = TRUE,
                                        packages = c("lavaan", "tibble")))
      paste("OK", nrow(p))
    }, error = function(e) paste("ERROR", class(e)[1], conditionMessage(e)))
    cat("DEBUG worker chunk", k, ":", r, "\n")
    msg <- c(msg, paste0("worker ", k, ": ", r))
  }
  r <- tryCatch({
    out <- lavPredict_parallel(fit, return_type = "data", workers = 2,
                               distinct = "always", correct_extremes = FALSE)
    paste("OK", nrow(out))
  }, error = function(e) paste("ERROR", class(e)[1], conditionMessage(e)))
  msg <- c(msg, paste0("lavPredict_parallel: ", r))
  fail(paste(c("DEBUG results:", msg), collapse = "\n"))
})
