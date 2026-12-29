#!/usr/bin/env Rscript
# germinaFlow Fase F cross-engine validation ------------------------------
# Usage:
#   Rscript cross_validation_faseF.R [--pkg /path/to/germinaFlow] \
#       [--out report.md]
# Without --pkg the installed germinaFlow is used; with --pkg the
# source tree is loaded with pkgload::load_all() (development copy).
# Checks (validation only; none of these engines becomes a runtime
# dependency beyond the declared Suggests):
#   1. drcte::drmte() called directly vs GF_tte() on the same
#      saturated cell model and the same adapter data: coefficients
#      and logLik must agree (orchestration contract).
#   2. germinationmetrics index parity per experimental unit where
#      definitions coincide, with divergences documented where they
#      do not (Timson scaling, CV percent vs proportion, Coolbear vs
#      Farooq t50, CUGerm vs t90-t10 uniformity).
#   3. icenReg (interval-censored regression, validation only): if
#      absent this is recorded as MISSING with the planned comparison
#      specified -- never silently treated as a pass. icenReg has no
#      never-germinating (cure) fraction, so the honest comparison is
#      against the no-cure submodel (GF_tte_diag() AFT / GF_tte() with
#      d at its boundary), and a divergence on d is expected by
#      construction, not a defect.
# Exit code 0 unless a check that ran FAILED.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) return(sub(paste0("^--", name, "="), "", hit[1L]))
  hit <- which(args == paste0("--", name))
  if (length(hit) && hit[1L] < length(args)) return(args[hit[1L] + 1L])
  default
}
pkg <- opt("pkg"); out_file <- opt("out")
if (!is.null(pkg)) {
  pkgload::load_all(pkg, quiet = TRUE)
} else {
  suppressPackageStartupMessages(library(germinaFlow))
}

lines <- character()
emit <- function(...) {
  txt <- paste0(...)
  lines <<- c(lines, txt)
  cat(txt, "\n", sep = "")
}
failed <- FALSE
ver <- function(p) {
  if (!requireNamespace(p, quietly = TRUE)) return("ABSENT")
  as.character(utils::packageVersion(p))
}
loadable <- function(p) {
  tryCatch({ loadNamespace(p); TRUE }, error = function(e) FALSE)
}

emit("# germinaFlow Fase F cross-engine validation")
emit("")
emit("- Date (UTC): ", format(Sys.time(), "%Y-%m-%d %H:%M", tz = "UTC"))
emit("- R: ", R.version.string)
emit("- germinaFlow: ", as.character(utils::packageVersion("germinaFlow")),
     if (!is.null(pkg)) " (source tree via load_all)" else " (installed)")
emit("- drcte: ", ver("drcte"), " | drcSeedGerm: ", ver("drcSeedGerm"),
     " | survival: ", ver("survival"))
emit("- germinationmetrics: ", ver("germinationmetrics"),
     " (loadable: ", loadable("germinationmetrics"), ")")
emit("- icenReg: ", ver("icenReg"), " (validation only, not a Suggests)")
emit("- future: ", ver("future"), " | mirai: ", ver("mirai"),
     " (neither required: base `parallel` backend, Fase F)")
emit("")

## Simulated assay with known truth (same design as the test suite).
set.seed(1)
df <- do.call(rbind, lapply(c(A = 0.6, B = 0.9), function(d)
  do.call(rbind, lapply(1:6, function(u) {
    g <- rbinom(1, 50, d)
    tt <- ceiling(rlnorm(g, log(4), 0.35))
    data.frame(unit = u, time = 1:10,
               count = tabulate(tt[tt <= 10], nbins = 10), n_seeds = 50)
  }))))
df$treatment <- rep(c("A", "B"), each = 60)
df$unit_id <- paste(df$treatment, df$unit, sep = "-")
x <- GF_data(df[, c("unit_id", "treatment", "time", "count", "n_seeds")],
             design = ~ treatment)

emit("## 1. drcte::drmte() direct vs GF_tte()")
emit("")
if (!loadable("drcte")) {
  emit("MISSING: drcte not loadable; check not run.")
} else {
  fit <- GF_tte(x, params_by = c("b", "d", "e"), B = 0, seed = 1)
  dat <- fit$adapter_data
  pm <- data.frame(b = dat$cell, d = dat$cell, e = dat$cell)
  fct <- drcte::loglogistic()
  direct <- suppressWarnings(suppressMessages(
    drcte::drmte(count ~ t_start + t_end, curveid = cell,
                 pmodels = pm, fct = fct, data = dat,
                 lowerl = c(0, 0, 0), upperl = c(NA, 1, NA))))
  dcoef <- max(abs(unname(coef(direct)) - unname(fit$coef)))
  dll <- abs(as.numeric(logLik(direct)) - as.numeric(logLik(fit$fit)))
  emit("- Model: saturated b/d/e by cell, log-logistic, d <= 1, ",
       "partial interval counts (adapter data, ",
       nrow(dat), " rows).")
  emit("- max |coef difference|: ", format(dcoef, digits = 3))
  emit("- |logLik difference|: ", format(dll, digits = 3))
  ok <- dcoef < 1e-8 && dll < 1e-8
  emit("- Verdict: ", if (ok) "PASS (identical engine fit)"
       else "FAIL")
  if (!ok) failed <- TRUE
}
emit("")

emit("## 2. germinationmetrics parity (per experimental unit)")
emit("")
if (!loadable("germinationmetrics")) {
  emit("MISSING: germinationmetrics not loadable in this environment ",
       "(installed version ", ver("germinationmetrics"),
       "); parity check not run. On this VM it additionally needs ",
       "the system GSL library (libgsl.so.28) on the loader path.")
} else {
  gm <- function(nm) getExportedValue("germinationmetrics", nm)
  idx <- GF_indices(x, B = 0)
  units <- split(df, df$unit_id)
  ## germinationmetrics functions take one unit's partial counts.
  parity <- list(
    grp = function(n, t, D) gm("GermPercent")(germ.counts = n,
                                              total.seeds = D,
                                              partial = TRUE),
    gsi = function(n, t, D) gm("GermSpeed")(n, t, partial = TRUE),
    mgt = function(n, t, D) gm("MeanGermTime")(n, t, partial = TRUE),
    mgr = function(n, t, D) gm("MeanGermRate")(n, t, partial = TRUE),
    var_time = function(n, t, D) gm("VarGermTime")(n, t,
                                                   partial = TRUE),
    cvg = function(n, t, D) gm("CVG")(n, t, partial = TRUE),
    synchrony = function(n, t, D) gm("GermSynchrony")(n, t,
                                                      partial = TRUE),
    uncertainty = function(n, t, D) gm("GermUncertainty")(n, t,
                                                          partial = TRUE),
    t50 = function(n, t, D) gm("t50")(n, t, partial = TRUE,
                                      method = "farooq"))
  emit("| GF index | germinationmetrics | max abs diff over ",
       length(units), " units |")
  emit("|---|---|---|")
  for (nm in names(parity)) {
    diffs <- vapply(names(units), function(u) {
      z <- units[[u]][order(units[[u]]$time), ]
      gf <- idx$by_unit[[nm]][idx$by_unit$unit_id == u]
      other <- parity[[nm]](z$count, z$time, z$n_seeds[1L])
      if (is.na(gf) && is.na(other)) 0 else abs(gf - other)
    }, numeric(1))
    emit("| ", nm, " | ", switch(nm, grp = "GermPercent",
         gsi = "GermSpeed", mgt = "MeanGermTime", mgr = "MeanGermRate",
         var_time = "VarGermTime", cvg = "CVG",
         synchrony = "GermSynchrony", uncertainty = "GermUncertainty",
         t50 = "t50(method = \"farooq\")"),
         " | ", format(max(diffs), digits = 3), " |")
    if (max(diffs) > 1e-8) failed <- TRUE
  }
  emit("")
  emit("Documented divergences (definition differences, not errors):")
  emit("")
  emit("- **Timson**: `TimsonsIndex` sums cumulative germination % ",
       "over inspections; GF `timson` divides that sum by the last ",
       "inspection time (ratio = t_last). Compare after rescaling.")
  emit("- **CV of germination time**: `CVGermTime` is a proportion; ",
       "GF `cv_time` is a percent (x100).")
  emit("- **t50**: GF `t50` (final-germinated basis, linear ",
       "interpolation) equals `t50(method = \"farooq\")`; ",
       "`method = \"coolbear\"` is a different interpolation and ",
       "differs. GF `t50_of_denominator` (denominator basis) has no ",
       "direct germinationmetrics counterpart.")
  emit("- **Uniformity**: `CUGerm` (coefficient of uniformity of ",
       "germination) is not GF `uniformity` = t90 - t10 on the ",
       "declared basis; do not compare them as the same estimand.")
  emit("- **GermIndex / GermValue**: no GF equivalent (composite ",
       "indices deliberately not reproduced).")
  emit("- germinationmetrics returns point indices per unit with no ",
       "declared design; GF adds between-unit uncertainty. Parity ",
       "above is at the per-unit point-value level only.")
}
emit("")

emit("## 3. icenReg (validation only)")
emit("")
if (!loadable("icenReg")) {
  emit("MISSING: icenReg is not installed/loadable here (version: ",
       ver("icenReg"), "), so no icenReg comparison was run and ",
       "none is claimed. Planned comparison when available: ",
       "interval-censored log-logistic regression ",
       "(`icenReg::ic_par`, Surv(t_start, t_end, type = \"interval2\") ",
       "~ cell, count-weighted) against the GF no-cure submodel ",
       "(GF_tte_diag() AFT), because icenReg has no ",
       "never-germinating fraction: agreement is expected on the ",
       "event-time distribution conditional on germinating, while ",
       "GF_tte()'s d has no icenReg counterpart and must not be ",
       "compared as if it did. icenReg stays out of Suggests until ",
       "that comparison has actually been executed and a minimum ",
       "tested version exists.")
} else {
  emit("icenReg ", ver("icenReg"), " is loadable; the automated ",
       "comparison branch is intentionally not claimed until it has ",
       "been executed and reviewed (see specification in the ",
       "script header). Recorded as MANUAL, not PASS.")
}
emit("")
emit("## Minimum tested Suggests versions (this run)")
emit("")
emit("- drcte >= ", ver("drcte"), ", drcSeedGerm >= ",
     ver("drcSeedGerm"), ", germinationmetrics >= ",
     ver("germinationmetrics"),
     " (declared in DESCRIPTION; older versions untested).")
emit("- icenReg: no minimum declared (absent, untested).")
emit("")
emit("Overall: ", if (failed) "FAIL" else "PASS (with MISSING/MANUAL ",
     "items above where stated)")

if (!is.null(out_file)) writeLines(lines, out_file)
quit(status = if (failed) 1L else 0L)
