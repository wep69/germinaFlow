#!/usr/bin/env Rscript
# germinaFlow Fase F benchmark: serial vs 2/4 workers -------------------
# Usage:
#   Rscript benchmark_faseF.R [--pkg /path/to/germinaFlow] \
#       [--out benchmark.csv] [--md benchmark.md]
# Workloads (fixed seeds; equivalence checked with identical()):
#   A. GF_bootstrap() on a GF_tte() fit, B = 199 (engine refits --
#      the expensive, parallel-worthy case).
#   B. GF_power(method = "sandwich"), NREP = 100, one scenario.
#   C. GF_bootstrap() on GF_indices(), B = 999 (cheap replicates --
#      fork overhead may dominate; reported honestly either way).
# One timed run per configuration (no cherry-picked repeats); the
# machine, core count and backend are recorded. Speedup < 1 is a
# legitimate result for cheap replicates or a loaded/shared machine.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) return(sub(paste0("^--", name, "="), "", hit[1L]))
  hit <- which(args == paste0("--", name))
  if (length(hit) && hit[1L] < length(args)) return(args[hit[1L] + 1L])
  default
}
pkg <- opt("pkg"); out_csv <- opt("out"); out_md <- opt("md")
if (!is.null(pkg)) {
  pkgload::load_all(pkg, quiet = TRUE)
} else {
  suppressPackageStartupMessages(library(germinaFlow))
}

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
fit <- GF_tte(x, B = 0, seed = 1)
idx <- GF_indices(x, B = 99, seed = 1)

timed <- function(expr) {
  t0 <- Sys.time()
  value <- force(expr)
  list(value = value,
       secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}
strip <- function(t)
  t[, setdiff(names(t), c("elapsed_secs", "secs_per_rep")), drop = FALSE]

rows <- list()
record <- function(workload, workers, secs, identical_to_serial,
                   backend) {
  rows[[length(rows) + 1L]] <<- data.frame(
    workload = workload, workers = workers, backend = backend,
    secs = round(secs, 3), identical_to_serial = identical_to_serial,
    stringsAsFactors = FALSE)
}

## A. TTE bootstrap refits
a1 <- timed(GF_bootstrap(fit, B = 199, seed = 42,
                         estimands = c("d", "e")))
record("GF_bootstrap TTE B=199", 1L, a1$secs, TRUE,
       a1$value$parallel$backend)
for (w in c(2L, 4L)) {
  aw <- timed(GF_bootstrap(fit, B = 199, seed = 42,
                           estimands = c("d", "e"),
                           parallel = TRUE, workers = w))
  record("GF_bootstrap TTE B=199", w, aw$secs,
         identical(a1$value$replicates, aw$value$replicates) &&
           identical(a1$value$summary, aw$value$summary),
         aw$value$parallel$backend)
}

## B. Power sandwich
pow_args <- list(d = 0.6, e = 4, b = 3, delta_d = 0.15,
                 units_per_cell = 6, seeds_per_unit = 50,
                 duration = 10, sd_logit_d = 0.5,
                 method = "sandwich", NREP = 100, seed = 7)
b1 <- timed(suppressWarnings(do.call(GF_power, pow_args)))
record("GF_power sandwich NREP=100", 1L, b1$secs, TRUE,
       b1$value$parallel$backend)
for (w in c(2L, 4L)) {
  bw <- timed(suppressWarnings(do.call(
    GF_power, c(pow_args, parallel = TRUE, workers = w))))
  record("GF_power sandwich NREP=100", w, bw$secs,
         identical(strip(b1$value$table), strip(bw$value$table)),
         bw$value$parallel$backend)
}

## C. Cheap indices bootstrap (overhead honesty check)
c1 <- timed(GF_bootstrap(idx, B = 999, seed = 42,
                         estimands = c("grp", "mgt")))
record("GF_bootstrap indices B=999", 1L, c1$secs, TRUE,
       c1$value$parallel$backend)
for (w in c(2L, 4L)) {
  cw <- timed(GF_bootstrap(idx, B = 999, seed = 42,
                           estimands = c("grp", "mgt"),
                           parallel = TRUE, workers = w))
  record("GF_bootstrap indices B=999", w, cw$secs,
         identical(c1$value$replicates, cw$value$replicates),
         cw$value$parallel$backend)
}

## D. Forced PSOCK (the Windows path) equivalence, only when the
## installed germinaFlow is this same version (PSOCK workers load
## the installed copy; under load_all() with an older installed
## copy this is skipped and recorded, not faked).
psock_note <- "PSOCK forced check: SKIPPED (installed germinaFlow version differs from this session)"
installed_ver <- tryCatch(
  as.character(utils::packageVersion("germinaFlow",
                                     lib.loc = .libPaths())),
  error = function(e) NA_character_)
## packageVersion() under load_all reports the source version, so
## compare against the installed DESCRIPTION directly.
desc_file <- file.path(find.package("germinaFlow"), "DESCRIPTION")
installed_ver <- if (file.exists(desc_file))
  unname(read.dcf(desc_file)[1L, "Version"]) else NA_character_
if (identical(installed_ver,
              as.character(getNamespaceVersion("germinaFlow")))) {
  prep <- germinaFlow:::.gf_boot_prep_tte(fit, c("d", "e"))
  make_draw_one <- function(prep) function(i) prep$draw("units", NULL)
  draw_one <- make_draw_one(prep)
  seeds_d <- { set.seed(42); germinaFlow:::.gf_replicate_seeds(20L) }
  ser_d <- germinaFlow:::.gf_map_replicates(
    seeds_d, draw_one, germinaFlow:::.gf_parallel_spec(FALSE, NULL))
  ps_d <- germinaFlow:::.gf_map_replicates(
    seeds_d, draw_one,
    germinaFlow:::.gf_parallel_spec(TRUE, 2L, backend = "PSOCK"))
  psock_note <- sprintf(
    "PSOCK forced check (2 workers, TTE draw closure, B = 20): identical to serial = %s",
    identical(ser_d, ps_d))
  if (!identical(ser_d, ps_d))
    stop("PSOCK equivalence failure.")
}
cat(psock_note, "\n")

tab <- do.call(rbind, rows)
tab$speedup_vs_serial <- NA_real_
for (wl in unique(tab$workload)) {
  base <- tab$secs[tab$workload == wl & tab$workers == 1L]
  tab$speedup_vs_serial[tab$workload == wl] <-
    round(base / tab$secs[tab$workload == wl], 2)
}
print(tab, row.names = FALSE)
if (!all(tab$identical_to_serial))
  stop("Equivalence failure: parallel result differs from serial.")

md <- c(
  "# germinaFlow Fase F benchmark (serial vs workers)",
  "",
  paste0("- Date (UTC): ",
         format(Sys.time(), "%Y-%m-%d %H:%M", tz = "UTC")),
  paste0("- R: ", R.version.string, " | germinaFlow: ",
         as.character(utils::packageVersion("germinaFlow"))),
  paste0("- Machine: ", Sys.info()[["sysname"]], " ",
         Sys.info()[["release"]], "; detectCores(logical = FALSE) = ",
         parallel::detectCores(logical = FALSE),
         ", detectCores(logical = TRUE) = ",
         parallel::detectCores(logical = TRUE),
         " (shared/loaded machine: absolute speedups are indicative, ",
         "not a hardware claim)"),
  paste0("- Load average at end of run (/proc/loadavg): ",
         if (file.exists("/proc/loadavg"))
           readLines("/proc/loadavg", warn = FALSE)[1L] else "n/a"),
  paste0("- ", psock_note),
  "- One timed run per configuration, fixed seeds; equivalence by ",
  "  identical() against the serial run (power table excluding ",
  "  elapsed-time columns).",
  "",
  "| workload | workers | backend | secs | speedup vs serial | identical |",
  "|---|---:|---|---:|---:|---|",
  apply(tab, 1L, function(r) sprintf(
    "| %s | %s | %s | %s | %s | %s |", r[["workload"]], r[["workers"]],
    r[["backend"]], r[["secs"]], r[["speedup_vs_serial"]],
    r[["identical_to_serial"]])))
cat(paste(md, collapse = "\n"), "\n")
if (!is.null(out_csv)) utils::write.csv(tab, out_csv, row.names = FALSE)
if (!is.null(out_md)) writeLines(md, out_md)
