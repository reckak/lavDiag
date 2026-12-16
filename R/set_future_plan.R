#' Require an existing cluster before scoring or changing the plan
#'
#' A count or a vector of hosts would let future start local workers outside
#' the limit enforced by .n_local_workers().
#' @keywords internal
#' @noRd
.validate_cluster <- function(plan, cluster) {
  if (plan == "cluster" &&
      !(inherits(cluster, "cluster") && is.list(cluster) && length(cluster) > 0L)) {
    rlang::abort("For plan = 'cluster', please provide a 'cluster' object created in advance.")
  }
  invisible(NULL)
}

#' Safely set and restore a future::plan()
#'
#' Internal helper that sets up a \code{future} plan for the duration of a call
#' and returns a function that restores the previous plan.
#'
#' Local workers are never more than \code{parallelly::availableCores()}, which
#' honours \code{mc.cores}/\code{MC_CORES}, \code{_R_CHECK_LIMIT_CORES_}, job
#' schedulers and cgroups (CRAN policy; never \code{parallel::detectCores()}).
#'
#' @param plan Character scalar, one of \code{c("auto","multisession","multicore",
#'   "sequential","cluster","none")}.
#'   \itemize{
#'     \item \code{"auto"}: if \code{workers} is \code{NULL} and the current plan
#'       (set by the user with \code{future::plan()}) is not sequential, keep it.
#'       Otherwise use \code{"multisession"}. An explicit
#'       \code{future::plan(future::sequential)} cannot be told apart from the
#'       default plan; callers run sequentially only with \code{plan = "sequential"}.
#'     \item \code{"multisession"}, \code{"multicore"}: local workers, see
#'       \code{workers}. One worker means a sequential plan.
#'     \item \code{"none"}: do not change the current plan.
#'   }
#' @param workers Number of local workers for \code{"multisession"} and
#'   \code{"multicore"} (and \code{"auto"} when it falls back to
#'   \code{"multisession"}). \code{NULL} means
#'   \code{parallelly::availableCores(omit = 1)}; see \code{.n_local_workers()}.
#' @param cluster Existing cluster object, used only if
#'   \code{plan = "cluster"}.
#'
#' @return A function with no arguments. Calling it restores the previous plan
#'   (a no-op when the plan was not changed). The function is usually invoked
#'   via \code{on.exit()}.
#'
#' @keywords internal
#' @noRd
.set_future_plan <- function(plan = c("auto","multisession","multicore","sequential","cluster","none"),
                             workers = NULL,
                             cluster = NULL) {
  plan <- match.arg(plan)
  keep_plan <- function() invisible(NULL)

  if (plan == "none") return(keep_plan)

  if (plan == "auto") {
    # Respect a parallel plan the user set with future::plan(); start no workers.
    if (is.null(workers) && !.is_sequential_plan()) return(keep_plan)
    plan <- "multisession"
  }

  # future::plan(<new>) returns the previous plan stack invisibly
  old <- switch(
    plan,
    multisession = ,
    multicore = {
      n <- .n_local_workers(workers)
      if (n <= 1L) {
        future::plan(future::sequential)
      } else if (plan == "multisession") {
        future::plan(future::multisession, workers = n)
      } else {
        # multicore (forking) is not available on Windows and in RStudio;
        # future then falls back to sequential processing.
        future::plan(future::multicore, workers = n)
      }
    },
    sequential = future::plan(future::sequential),
    cluster = {
      .validate_cluster(plan, cluster)
      future::plan(future::cluster, workers = cluster)
    }
  )

  function() future::plan(old)
}

#' Is the current future plan sequential?
#'
#' @return Logical scalar.
#' @keywords internal
#' @noRd
.is_sequential_plan <- function() {
  inherits(future::plan(), "sequential")
}

#' Plan for nested lavDiag calls that should run under the current plan
#'
#' After a function has set its plan with \code{.set_future_plan()}, the
#' lavDiag functions it calls (e.g. \code{prepare()}) should reuse
#' that plan instead of starting their own workers: \code{"auto"} keeps a
#' parallel plan, \code{"sequential"} keeps a sequential one.
#'
#' @return \code{"sequential"} or \code{"auto"}.
#' @keywords internal
#' @noRd
.inner_plan <- function() {
  if (.is_sequential_plan()) "sequential" else "auto"
}

#' Number of local workers lavDiag may start
#'
#' The default is \code{parallelly::availableCores(omit = 1)}: one less than the
#' CPU cores available to this R process, at least 1. A requested number above
#' \code{parallelly::availableCores()} is reduced to it with a warning.
#'
#' @param workers \code{NULL} or a single number. \code{NULL}, \code{NA} and
#'   non-finite values mean the default; values below 1 mean 1.
#'
#' @return Integer scalar >= 1.
#' @keywords internal
#' @noRd
.n_local_workers <- function(workers = NULL) {
  use_default <- is.null(workers) ||
    (length(workers) == 1L && (is.na(workers) || (is.numeric(workers) && is.infinite(workers))))
  if (use_default) {
    return(max(1L, as.integer(parallelly::availableCores(omit = 1L))))
  }
  if (!is.numeric(workers) || length(workers) != 1L) {
    rlang::abort("`workers` must be NULL or a single number.")
  }
  avail <- as.integer(parallelly::availableCores())
  if (workers > avail) {
    rlang::warn(sprintf(
      paste0("Requested %s workers, but only %d CPU cores are available to this ",
             "R process (parallelly::availableCores()); using %d."),
      format(workers), avail, avail
    ))
    return(avail)
  }
  max(1L, as.integer(workers))
}
