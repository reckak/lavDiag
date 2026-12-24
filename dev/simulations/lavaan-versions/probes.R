# Direct probes of lavaan: what lavDiag reads from it, by version of lavaan.
#
# Usage, from the repository root:
#   R_LIBS=<library> Rscript --vanilla dev/simulations/lavaan-versions/probes.R \
#     > dev/simulations/lavaan-versions/results/probes_<version>.log
#     <library>  library with the lavaan under test and with the lavDiag under test
#                (only its fixtures and model strings are used)
suppressMessages({ library(lavaan); library(lavDiag) })
cat("lavaan", as.character(utils::packageVersion("lavaan")), "\n")

one_line <- function(x) gsub("\\s+", " ", x)
# value of `expr`, or its error; warnings are collected
probe <- function(expr) {
  w <- character()
  r <- withCallingHandlers(
    tryCatch(force(expr), error = function(e) e),
    warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") }
  )
  list(value = r, error = inherits(r, "error"), warnings = unique(one_line(w)))
}

hs_model <- "visual =~ x1 + x2 + x3\ntextual =~ x4 + x5 + x6\nspeed =~ x7 + x8 + x9"
hs  <- lavaan::HolzingerSwineford1939
fit <- cfa(hs_model, data = hs)

# 1. Name of the argument of lavResiduals() -------------------------------------
cat("\n1. lavResiduals(): argument for the structured h1 covariance matrix\n")
se <- list()
for (nm in c("h1.acov", "h1_acov")) {
  a <- list(fit, type = "cor.bentler", se = TRUE, zstat = FALSE, summary = FALSE)
  a[[nm]] <- "structured"
  p <- probe(do.call(lavResiduals, a))
  if (p$error) {
    cat(sprintf("  %-8s ERROR: %s\n", nm, one_line(conditionMessage(p$value))))
  } else {
    se[[nm]] <- unclass(p$value$cov.se)
    cat(sprintf("  %-8s ok, se of x1-x2 = %.10f%s\n", nm, se[[nm]][2, 1],
                if (length(p$warnings)) paste("; warning:", p$warnings[1]) else ""))
  }
}
if (length(se) == 2L) cat("  largest difference between the two names:", max(abs(se[[1]] - se[[2]])), "\n")
d <- lavResiduals(fit, type = "cor.bentler", se = TRUE, zstat = FALSE, summary = FALSE)
cat(sprintf("  default  se of x1-x2 = %.10f\n", unclass(d$cov.se)[2, 1]))

# 2. Items of lavTech() ---------------------------------------------------------
cat("\n2. lavTech(): items that the references read\n")
for (it in c("wls.v", "h1.information.expected", "h1.information.observed", "nobs", "delta",
             "delta.rownames", "coverage", "data", "gamma", "constraints.nullspace")) {
  p <- probe(lavTech(fit, it))
  cat(sprintf("  %-26s %s\n", it, if (p$error) paste("ERROR:", one_line(conditionMessage(p$value))) else "ok"))
}
fit_eq <- cfa("visual =~ x1 + a*x2 + a*x3\ntextual =~ x4 + x5 + x6\nspeed =~ x7 + x8 + x9", data = hs)
k_tech <- probe(lavTech(fit_eq, "constraints.nullspace"))$value
k_slot <- fit_eq@Model@eq.constraints.K
cat("  model with one equality constraint: lavTech() gives",
    if (inherits(k_tech, "error")) "an error" else paste(dim(k_tech), collapse = " x "),
    "| internal slot Model@eq.constraints.K is", paste(dim(k_slot), collapse = " x "), "\n")
if (!inherits(k_tech, "error")) {
  proj <- function(k) k %*% solve(crossprod(k), t(k))
  cat("  the two span the same space:", isTRUE(all.equal(proj(k_tech), proj(k_slot))), "\n")
}

# 3. Factor scores of ordinal indicators ---------------------------------------
cat("\n3. lavPredict() for a model with ordinal indicators\n")
ho <- hs
for (v in paste0("x", 1:6)) ho[[v]] <- as.integer(cut(ho[[v]], 3))
fit_ord <- cfa(hs_model, data = ho, ordered = paste0("x", 1:6))
p <- probe(lavPredict(fit_ord, method = "ml", se = "standard"))
cat("  method = \"ml\", se = \"standard\":",
    if (p$error) paste("ERROR:", one_line(conditionMessage(p$value)))
    else paste("standard errors", if (is.null(attr(p$value, "se"))) "NOT returned" else "returned"),
    if (length(p$warnings)) paste("| warning:", p$warnings[1]) else "", "\n")
p <- probe(lavPredict(fit_ord, method = "EAP"))
cat("  method = \"EAP\":", if (p$error) paste("ERROR:", one_line(conditionMessage(p$value))) else "ok", "\n")
cat("  arguments parallel, ncpus, cl:",
    all(c("parallel", "ncpus", "cl") %in% names(formals(lavPredict))), "\n")

# 4. Residuals of a model with ordinal and continuous indicators -----------------
cat("\n4. lavResiduals(se = TRUE) for ordinal and continuous indicators together (.fit_mixed())\n")
fit_mixed <- lavDiag:::.fit_mixed()
p <- probe(lavResiduals(fit_mixed, type = "cor.bentler", se = TRUE, summary = FALSE))
cat("  ", if (p$error) paste("ERROR:", one_line(conditionMessage(p$value)))
    else paste("standard errors", if (is.null(p$value$cov.se)) "NOT returned" else "returned"), "\n")

# 5. The data of the test "small residuals are not divided ..." ------------------
cat("\n5. Three-factor model for x1-x9 divided by 100 (test-resid_qq_helpers.R)\n")
d100 <- lavDiag:::.hs_cont()
d100[paste0("x", 1:9)] <- d100[paste0("x", 1:9)] / 100
p <- probe(cfa(lavDiag:::.model_hs_ord, d100))
cat("  converged:", lavInspect(p$value, "converged"), "| iterations:", lavInspect(p$value, "iterations"),
    "| warnings of cfa():", if (length(p$warnings)) substr(p$warnings[1], 1, 130) else "none", "\n")
p <- probe(resid_cor(p$value))
cat("  resid_cor():", if (p$error) paste("ERROR:", one_line(conditionMessage(p$value))) else "ok", "\n")

# 6. Estimates of lavaan itself --------------------------------------------------
cat("\n6. Estimates of lavaan for two fixtures (free parameters, 6 decimals)\n")
show <- function(label, f) {
  pe <- parameterEstimates(f)
  pe <- pe[pe$se > 0 & !is.na(pe$se), ]
  cat("  ", label, "\n", sep = "")
  cat("    est:", sprintf("%.6f", pe$est), "\n")
  cat("    se: ", sprintf("%.6f", pe$se), "\n")
}
show(".fit_mixed() (ordinal and continuous, WLSMV)", fit_mixed)
show("HS three-factor model (continuous, ML)", fit)
