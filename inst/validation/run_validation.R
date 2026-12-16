#!/usr/bin/env Rscript
# germinaFlow validation executor (Phase 7C) --------------------------------
#
# Usage (from a shell):
#   Rscript run_validation.R --profile static|smoke|full \
#       [--pkg /path/to/pkg] [--workdir /path/to/work] \
#       [--logdir /path/to/logs]
#
# Profiles:
#   static - structural/documentary integrity only; no package install,
#            no vignette rendering. Fast.
#   smoke  - static + install of an independent copy into a fresh library,
#            the GF_report_bundle() test file, and numeric spot-checks
#            against frozen known-truth values (simulated assay, seed 11:
#            A d = 0.60 / median 4, B d = 0.90 / median 7; grp A 61.25 /
#            B 83.25; GF_tte d A 0.6153 / B 0.8923, e A 4.049 / B 7.049;
#            bootstrap B.used 49) and GF_report_bundle() end to end.
#            If the install fails, the numeric checks still run via
#            pkgload::load_all() on the copy and are recorded as
#            smoke-r-loadall - evidence for the numbers, explicitly NOT
#            a substitute for the install.
#   full   - smoke + R CMD build, R CMD check --as-cran, the full
#            testthat suite, and the manual PDF.
#
# The expected package version is read from DESCRIPTION itself (single
# source of truth), never hard-coded, so a version bump cannot stale
# this executor.
#
# Environment notes (this VM): LC_ALL=C.utf8 (en_US.UTF-8 does not
# exist here); TMPDIR must point at a writable directory with room
# (~/workspace/tmp/Rtmp). Pandoc for the vignettes lives in
# ~/workspace/tools/ on this VM; the full profile records its absence
# as MISSING instead of failing the package for it.
#
# Every run works on an INDEPENDENT COPY of the package directory
# (never the working copy itself) and, when it installs anything,
# into a FRESH temporary library. Each step writes its own log file
# under --logdir.
#
# Outcome vocabulary (one per check, recorded in the summary):
#   PASS    - the check ran and met its criterion.
#   FAIL    - the check ran and did not meet its criterion (a real
#             defect or a known pending item; see the detail column).
#   MISSING - a required dependency (R package or external program) is
#             absent, so the check could not run. Not a package
#             defect by itself; the missing item is named.
#   MANUAL  - the check cannot be automated in this environment (e.g.
#             it needs Windows, visual inspection, or a human
#             decision). The summary names what a human must do.
#   ERROR   - the executor itself failed (bad path, I/O error); not a
#             package verdict.
#
# Exit code: 0 when no check is FAIL or ERROR; 1 otherwise. MISSING
# and MANUAL do not fail the run, but they are listed in the summary
# so a release decision cannot mistake them for passes.
#
# Modelled on the EcoOrd validation executor (Phase 6C/7E).

# ---------------------------------------------------------------- utilities --
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) return(sub(paste0("^--", name, "="), "", hit[1L]))
  hit <- which(args == paste0("--", name))
  if (length(hit) && hit[1L] < length(args)) return(args[hit[1L] + 1L])
  default
}

profile <- opt("profile", "static")
if (!profile %in% c("static", "smoke", "full")) {
  cat("Unknown --profile:", profile, " (use static|smoke|full)\n")
  quit(status = 2)
}
pkg.dir <- opt("pkg", NULL)
if (is.null(pkg.dir)) {
  # default: the package directory that contains this script
  # (inst/validation/run_validation.R -> package root)
  ca <- commandArgs(trailingOnly = FALSE)
  ff <- grep("^--file=", ca, value = TRUE)
  script.dir <- if (length(ff)) dirname(normalizePath(sub("^--file=", "", ff[1L])))
                else getwd()
  pkg.dir <- normalizePath(file.path(script.dir, "..", ".."), mustWork = FALSE)
}
pkg.dir <- normalizePath(pkg.dir, mustWork = TRUE)
workdir <- opt("workdir", file.path(tempdir(), paste0("gf-validation-", profile)))
logdir <- opt("logdir", file.path(getwd(), "logs"))
dir.create(workdir, showWarnings = FALSE, recursive = TRUE)
dir.create(logdir, showWarnings = FALSE, recursive = TRUE)
## Absolute paths: full-profile commands cd into subdirectories, so
## relative --workdir/--logdir would break (found in Phase 7).
workdir <- normalizePath(workdir, mustWork = TRUE)
logdir <- normalizePath(logdir, mustWork = TRUE)
if (!nzchar(Sys.getenv("TMPDIR")))
  Sys.setenv(TMPDIR = file.path(path.expand("~"), "workspace", "tmp", "Rtmp"))
dir.create(Sys.getenv("TMPDIR"), showWarnings = FALSE, recursive = TRUE)

stamp <- format(Sys.time(), "%Y%m%d-%H%M%S", tz = "UTC")
run.tag <- paste0(profile, "-", stamp)
results <- list()
logf <- function(name) file.path(logdir, paste0(run.tag, "-", name, ".log"))
note <- function(id, status, detail = "") {
  results[[id]] <<- list(id = id, status = status, detail = detail)
  cat(sprintf("[%s] %s: %s\n", status, id, detail))
}
run_cmd <- function(cmd, log) {
  system(paste0(cmd, " > ", shQuote(log), " 2>&1"))
}
rscript <- normalizePath(file.path(R.home("bin"), "Rscript"), mustWork = FALSE)
if (!file.exists(rscript)) rscript <- "Rscript"
r_bin <- normalizePath(file.path(R.home("bin"), "R"), mustWork = FALSE)
if (!file.exists(r_bin)) r_bin <- "R"

cat("germinaFlow validation executor\n")
cat("profile :", profile, "\n")
cat("package :", pkg.dir, "\n")
cat("workdir :", workdir, "\n")
cat("logdir  :", logdir, "\n")
cat("R       :", R.version.string, "\n")
cat("run tag :", run.tag, "\n\n")

# ------------------------------------------------------------- static checks --
static_checks <- function(pkg) {
  desc <- file.path(pkg, "DESCRIPTION")
  if (!file.exists(desc)) {
    note("static-description", "ERROR", "DESCRIPTION not found.")
    return(invisible(NULL))
  }
  dcf <- read.dcf(desc)
  ver <- dcf[1L, "Version"]
  ver.ok <- !is.na(ver) &&
    grepl("^[0-9]+[.][0-9]+[.][0-9]+([.][0-9]+)?$", unname(ver))
  note("static-version", if (ver.ok) "PASS" else "FAIL",
       paste("DESCRIPTION Version =", ver,
             "(expected: version declared in DESCRIPTION)"))

  rfiles <- sort(list.files(file.path(pkg, "R"), pattern = "[.]R$",
                            full.names = TRUE))
  parse.err <- NULL
  for (f in rfiles) {
    ok <- tryCatch({ parse(f); TRUE }, error = function(e) e)
    if (inherits(ok, "error")) {
      parse.err <- paste(basename(f), conditionMessage(ok)); break
    }
  }
  note("static-parse", if (is.null(parse.err)) "PASS" else "FAIL",
       if (is.null(parse.err)) paste(length(rfiles), "R files parse.")
       else paste("parse error:", parse.err))

  collate <- if ("Collate" %in% colnames(dcf)) dcf[1L, "Collate"]
             else NA_character_
  if (is.na(collate)) {
    note("static-collate", "PASS",
         "No Collate field in DESCRIPTION; R uses file order.")
  } else {
    collate.files <- gsub("'", "", trimws(strsplit(collate, "\n")[[1L]]))
    missing.collate <- setdiff(basename(rfiles), collate.files)
    note("static-collate",
         if (!length(missing.collate)) "PASS" else "FAIL",
         if (!length(missing.collate)) "Every R file is listed in Collate."
         else paste("R files missing from Collate:",
                    paste(missing.collate, collapse = ", ")))
  }

  # Every @export in roxygen must be registered in NAMESPACE (export()
  # or S3method()), and every export() must have a man/*.Rd (by alias).
  ns.path <- file.path(pkg, "NAMESPACE")
  ns.txt <- if (file.exists(ns.path)) readLines(ns.path, warn = FALSE)
            else character()
  ns.exports <- sub("^export\\(([^)]+)\\).*$", "\\1",
                    grep("^export\\(", ns.txt, value = TRUE))
  s3.lines <- grep("^S3method\\(", ns.txt, value = TRUE)
  s3.names <- vapply(s3.lines, function(l) {
    m <- regmatches(l, regexec("^S3method\\(([^,]+),\\s*([^)]+)\\)", l))[[1L]]
    if (length(m) >= 3L) paste0(trimws(m[2L]), ".", trimws(m[3L])) else ""
  }, character(1L))
  registered <- unique(c(ns.exports, s3.names[nzchar(s3.names)]))
  get_roxygen_exports <- function(files) {
    out <- character()
    for (f in files) {
      x <- readLines(f, warn = FALSE)
      for (i in seq_along(x)) {
        if (grepl("^#' @export", x[i])) {
          j <- i + 1L
          while (j <= length(x) && grepl("^#'", x[j])) j <- j + 1L
          if (j <= length(x)) {
            m <- regmatches(x[j],
                            regexec("^([A-Za-z0-9_.]+)\\s*(<-|=)\\s*function",
                                    x[j]))[[1L]]
            if (length(m) >= 2L) out <- c(out, m[2L])
          }
        }
      }
    }
    unique(out)
  }
  rox.exports <- get_roxygen_exports(rfiles)
  missing.ns <- setdiff(rox.exports, registered)
  note("static-namespace-exports",
       if (!length(missing.ns)) "PASS" else "FAIL",
       if (!length(missing.ns))
         paste(length(ns.exports),
               "exports in NAMESPACE cover all roxygen @export tags.")
       else paste("roxygen @export without NAMESPACE registration:",
                  paste(missing.ns, collapse = ", ")))
  rd.files <- list.files(file.path(pkg, "man"), pattern = "[.]Rd$",
                         full.names = TRUE)
  rd.aliases <- unlist(lapply(rd.files, function(f) {
    x <- readLines(f, warn = FALSE)
    sub("^\\\\alias\\{([^}]*)\\}.*$", "\\1",
        grep("^\\\\alias\\{", x, value = TRUE))
  }))
  missing.rd <- setdiff(ns.exports, rd.aliases)
  note("static-man-pages",
       if (!length(missing.rd)) "PASS" else "FAIL",
       if (!length(missing.rd))
         paste(length(rd.files), "man pages cover all", length(ns.exports),
               "exports (by alias).")
       else paste("exports without a man page (alias):",
                  paste(missing.rd, collapse = ", ")))

  # No ACCOUNT placeholder anywhere in the package sources (excluding
  # this executor and the criteria files, which mention it themselves).
  src.files <- list.files(pkg, pattern = "[.](R|Rd|md|Rmd|csv)$",
                          recursive = TRUE, full.names = TRUE)
  src.files <- src.files[!grepl(
    "inst/validation/(run_validation[.]R|criteria[.](csv|md))$", src.files)]
  hits <- character()
  for (f in src.files) {
    x <- tryCatch(readLines(f, warn = FALSE), error = function(e) character())
    if (any(grepl("github.com/ACCOUNT", x, fixed = TRUE))) hits <- c(hits, f)
  }
  note("static-no-account-placeholder",
       if (!length(hits)) "PASS" else "FAIL",
       if (!length(hits)) "No github.com/ACCOUNT placeholder in the package."
       else paste("ACCOUNT placeholder in:",
                  paste(basename(hits), collapse = ", ")))

  lic <- file.exists(file.path(pkg, "LICENSE"))
  rb <- file.path(pkg, ".Rbuildignore")
  rb.txt <- if (file.exists(rb)) readLines(rb, warn = FALSE) else character()
  lic.excluded <- any(grepl("LICENSE", rb.txt, fixed = TRUE))
  note("static-license",
       if (lic && lic.excluded) "PASS" else "FAIL",
       paste0("LICENSE present: ", lic,
              "; excluded from tarball via .Rbuildignore: ", lic.excluded, "."))

  # Documentation artefacts of Phase 7 (parallel subphases): counts are
  # recorded; a shortfall is a FAIL naming the pending subphase, never
  # a silent pass.
  vig.dir <- file.path(pkg, "vignettes")
  vig <- if (dir.exists(vig.dir)) list.files(vig.dir, pattern = "[.]Rmd$")
         else character()
  note("static-vignettes",
       if (length(vig) >= 12L) "PASS" else "FAIL",
       paste(length(vig), "vignettes found (expected 12, v00-v11).",
             if (length(vig) < 12L) "Pending vignettes subphase." else ""))
  svg <- list.files(file.path(pkg, "inst", "infographics"),
                    pattern = "[.]svg$", recursive = TRUE)
  note("static-infographics",
       if (length(svg) >= 24L) "PASS" else "FAIL",
       paste(length(svg), "SVG infographics found (expected 24 with atlas).",
             if (length(svg) < 24L) "Pending infographics subphase." else ""))
  cs <- list.files(file.path(pkg, "inst", "cheatsheets"),
                   pattern = "^cheatsheet-.*[.]md$")
  cookbook <- file.exists(file.path(pkg, "inst", "cookbook", "cookbook.md"))
  note("static-cheatsheets",
       if (length(cs) >= 8L && cookbook) "PASS" else "FAIL",
       paste(length(cs), "cheatsheets and Cookbook present:", cookbook,
             "(expected 8 cheatsheets + Cookbook).",
             if (length(cs) < 8L || !cookbook)
               "Pending cheatsheets/cookbook subphase." else ""))
  refs <- list.files(file.path(pkg, "inst", "references"))
  note("static-references",
       if (length(refs) >= 1L) "PASS" else "FAIL",
       paste(length(refs), "reference-companion artefacts in inst/references/.",
             if (!length(refs)) "Pending references subphase." else ""))
  val <- c("run_validation.R", "criteria.md", "criteria.csv",
           "windows-11-validation-guide.md",
           "windows-11-validation-guide.pdf")
  val.have <- file.exists(file.path(pkg, "inst", "validation", val))
  note("static-validation-kit",
       if (all(val.have)) "PASS" else "FAIL",
       paste("inst/validation artefacts present:",
             paste(val[val.have], collapse = ", "),
             if (!all(val.have))
               paste0("; missing: ", paste(val[!val.have], collapse = ", "))
             else ""))

  tfiles <- sort(list.files(file.path(pkg, "tests", "testthat"),
                            pattern = "^test-.*[.]R$", full.names = TRUE))
  terr <- NULL
  for (f in tfiles) {
    ok <- tryCatch({ parse(f); TRUE }, error = function(e) e)
    if (inherits(ok, "error")) {
      terr <- paste(basename(f), conditionMessage(ok)); break
    }
  }
  note("static-test-parse", if (is.null(terr)) "PASS" else "FAIL",
       if (is.null(terr)) paste(length(tfiles), "test files parse.")
       else paste("parse error:", terr))

  # Every .Rd page carries examples (three-example rule); the package
  # overview page is exempt.
  rd.noex <- character()
  for (f in rd.files) {
    if (grepl("-package[.]Rd$", f)) next
    x <- readLines(f, warn = FALSE)
    if (!any(grepl("^\\\\examples\\{", x))) rd.noex <- c(rd.noex, basename(f))
  }
  note("static-examples",
       if (!length(rd.noex)) "PASS" else "FAIL",
       if (!length(rd.noex))
         paste(length(rd.files), "man pages all carry \\examples.")
       else paste("man pages without \\examples:",
                  paste(rd.noex, collapse = ", ")))

  news <- file.path(pkg, "NEWS.md")
  news.txt <- if (file.exists(news))
    paste(readLines(news, warn = FALSE), collapse = "\n") else ""
  note("static-news",
       if (grepl(unname(ver), news.txt, fixed = TRUE)) "PASS" else "FAIL",
       paste("NEWS.md mentions version", ver, ":",
             grepl(unname(ver), news.txt, fixed = TRUE),
             "(consolidation owns the version bump and its NEWS entry)"))
}

copy_pkg <- function(pkg, dest) {
  if (dir.exists(dest)) unlink(dest, recursive = TRUE)
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  entries <- list.files(pkg, all.files = TRUE, no.. = TRUE,
                        full.names = FALSE)
  entries <- setdiff(entries, c("germinaFlow.Rcheck"))
  ok <- file.copy(file.path(pkg, entries), dest, recursive = TRUE)
  if (!all(ok)) stop("copy failed for: ", paste(entries[!ok], collapse = ", "))
  normalizePath(dest)
}

# Numeric spot-checks + GF_report_bundle() end to end, run inside a
# package namespace (installed package or load_all fallback). Frozen
# values: Phase 7C log 218 (seed 11 simulation; truth A d = 0.60,
# median 4; B d = 0.90, median 7).
smoke_r_script <- function() {
  c(
    "library(germinaFlow)",
    "set.seed(11)",
    "df <- do.call(rbind, lapply(list(A = c(0.60, 4), B = c(0.90, 7)),",
    "  function(p) do.call(rbind, lapply(1:8, function(u) {",
    "    g <- rbinom(1, 50, p[1]); tt <- ceiling(rlnorm(g, log(p[2]), 0.35))",
    "    data.frame(unit = u, time = 1:12,",
    "               count = tabulate(tt[tt <= 12], nbins = 12), n_seeds = 50)",
    "  }))))",
    "df$treatment <- rep(c('A', 'B'), each = 8 * 12)",
    "df$unit_id <- paste(df$treatment, df$unit, sep = '-')",
    "gf <- GF_data(df[, c('unit_id', 'treatment', 'time', 'count', 'n_seeds')],",
    "              design = ~ treatment)",
    "idx <- GF_indices(gf, B = 99, seed = 1)",
    "tab <- GF_table(idx, estimands = 'grp')",
    "cat('grp A:', tab$estimate[tab$cell == 'A'], ' B:', tab$estimate[tab$cell == 'B'], '\\n')",
    "stopifnot(abs(tab$estimate[tab$cell == 'A'] - 61.25) < 0.01)",
    "stopifnot(abs(tab$estimate[tab$cell == 'B'] - 83.25) < 0.01)",
    "fit <- GF_tte(gf, B = 49, seed = 1)",
    "tt <- GF_table(fit)",
    "dA <- tt$estimate[tt$cell == 'A' & tt$estimand == 'd']",
    "dB <- tt$estimate[tt$cell == 'B' & tt$estimand == 'd']",
    "eA <- tt$estimate[tt$cell == 'A' & tt$estimand == 'e']",
    "eB <- tt$estimate[tt$cell == 'B' & tt$estimand == 'e']",
    "cat('tte d A:', dA, ' B:', dB, ' e A:', eA, ' B:', eB, '\\n')",
    "stopifnot(abs(dA - 0.6153) < 0.001, abs(dB - 0.8923) < 0.001)",
    "stopifnot(abs(eA - 4.049) < 0.001, abs(eB - 7.049) < 0.001)",
    "stopifnot(fit$boot$B.used == 49L)",
    "cmp <- GF_compare(fit)",
    "f <- GF_report_bundle(data = gf, preflight = GF_preflight(gf),",
    "                      indices = idx, tte = fit, compare = cmp,",
    "                      file = file.path(tempdir(), 'gf-smoke-report.html'),",
    "                      overwrite = TRUE)",
    "stopifnot(file.exists(f), length(attr(f, 'failures')) == 0L)",
    "html <- paste(readLines(f, warn = FALSE), collapse = '\\n')",
    "stopifnot(grepl('data:image/png;base64,', html, fixed = TRUE))",
    "stopifnot(grepl('Declared experimental design', html, fixed = TRUE))",
    "stopifnot(grepl('p_adjusted', html, fixed = TRUE))",
    "stopifnot(!grepl('src=\"http', html, fixed = TRUE))",
    "stopifnot(grepl('Raw data are not included', html, fixed = TRUE))",
    "cat('SMOKE-R-OK\\n')"
  )
}

smoke_checks <- function(pkg.copy, workdir, tag) {
  lib.dir <- file.path(workdir, "lib")
  dir.create(lib.dir, showWarnings = FALSE, recursive = TRUE)
  inst.log <- logf("smoke-install")
  ec <- run_cmd(paste(shQuote(r_bin), "CMD INSTALL",
                      paste0("--library=", shQuote(lib.dir)),
                      shQuote(pkg.copy)), inst.log)
  installed <- ec == 0L
  note("smoke-install", if (installed) "PASS" else "FAIL",
       if (installed) "R CMD INSTALL of the independent copy succeeded."
       else paste("R CMD INSTALL exit", ec, "- see", basename(inst.log)))
  r.log <- logf("smoke-r")
  script <- file.path(workdir, "smoke-r.R")
  writeLines(smoke_r_script(), script)
  env <- paste0("R_LIBS=", shQuote(paste(c(lib.dir, .libPaths()),
                                         collapse = .Platform$path.sep)),
                " TMPDIR=", shQuote(Sys.getenv("TMPDIR")),
                " LC_ALL=C.utf8")
  if (installed) {
    ec <- run_cmd(paste(env, shQuote(rscript), shQuote(script)), r.log)
    txt <- paste(readLines(r.log, warn = FALSE), collapse = "\n")
    ok <- ec == 0L && grepl("SMOKE-R-OK", txt, fixed = TRUE)
    note("smoke-r", if (ok) "PASS" else "FAIL",
         if (ok) paste("Frozen known-truth values reproduced (grp 61.25/83.25;",
                       "tte d 0.6153/0.8923, e 4.049/7.049; B.used 49) and",
                       "GF_report_bundle() end to end on the installed copy.")
         else paste("smoke R script exit", ec, "- see", basename(r.log)))
  } else {
    fb.log <- logf("smoke-r-loadall")
    fb.script <- file.path(workdir, "smoke-r-loadall.R")
    writeLines(c(paste0("pkgload::load_all(", shQuote(pkg.copy),
                        ", quiet = TRUE)"),
                 smoke_r_script()[-1L]), fb.script)
    ec <- run_cmd(paste(env, shQuote(rscript), shQuote(fb.script)), fb.log)
    txt <- paste(readLines(fb.log, warn = FALSE), collapse = "\n")
    ok <- ec == 0L && grepl("SMOKE-R-OK", txt, fixed = TRUE)
    note("smoke-r-loadall", if (ok) "PASS" else "FAIL",
         paste("Install failed, so the numeric checks ran via",
               "pkgload::load_all() on the copy:",
               if (ok) "numbers reproduced - evidence only, NOT a substitute for the install."
               else paste("also failed (exit", ec, ") - see", basename(fb.log))))
  }
  tt.log <- logf("smoke-testthat")
  tt.script <- file.path(workdir, "smoke-testthat.R")
  writeLines(c(
    if (installed) paste0(".libPaths(c(", shQuote(lib.dir), ", .libPaths()))")
    else paste0("pkgload::load_all(", shQuote(pkg.copy), ", quiet = TRUE)"),
    "library(germinaFlow)",
    "library(testthat)",
    paste0("res <- as.data.frame(testthat::test_file(",
           shQuote(file.path(pkg.copy, "tests", "testthat",
                             "test-GF_report_bundle.R")),
           ", reporter = 'silent'))"),
    "cat(sprintf('REPORT-BUNDLE-TESTS passed: %d failed: %d warnings: %d skipped: %d\\n',",
    "            sum(res$passed), sum(res$failed), sum(res$warning), sum(res$skipped)))",
    "if (any(res$failed > 0)) quit(status = 1)"
  ), tt.script)
  ec <- run_cmd(paste(env, shQuote(rscript), shQuote(tt.script)), tt.log)
  txt <- paste(readLines(tt.log, warn = FALSE), collapse = "\n")
  m <- regmatches(txt, regexec(
    "REPORT-BUNDLE-TESTS passed: ([0-9]+) failed: ([0-9]+) warnings: ([0-9]+) skipped: ([0-9]+)",
    txt))[[1L]]
  if (length(m) == 5L) {
    note("smoke-testthat", if (m[3L] == "0") "PASS" else "FAIL",
         paste0("test-GF_report_bundle.R on the copy: ", m[2L],
                " expectations passed, ", m[3L], " failed, ", m[4L],
                " warnings, ", m[5L], " skipped."))
  } else {
    note("smoke-testthat", "FAIL",
         paste("could not parse the testthat summary (exit", ec,
               ") - see", basename(tt.log)))
  }
}

# ------------------------------------------------------------------ summary --
write_summary <- function() {
  statuses <- vapply(results, function(r) r$status, character(1L))
  n.pass <- sum(statuses == "PASS"); n.fail <- sum(statuses == "FAIL")
  n.miss <- sum(statuses == "MISSING"); n.man <- sum(statuses == "MANUAL")
  n.err <- sum(statuses == "ERROR")
  sm <- file.path(logdir, paste0(run.tag, "-summary.md"))
  lines <- c(
    paste0("# germinaFlow validation - ", profile, " (", run.tag, ")"), "",
    paste0("- Package: ", pkg.dir),
    paste0("- R: ", R.version.string),
    paste0("- Generated (UTC): ",
           format(Sys.time(), "%Y-%m-%d %H:%M:%S", tz = "UTC")),
    paste0("- Result: ", n.pass, " PASS / ", n.fail, " FAIL / ", n.miss,
           " MISSING / ", n.man, " MANUAL / ", n.err, " ERROR"), "",
    "| Check | Status | Detail |", "|---|---|---|"
  )
  for (r in results) {
    lines <- c(lines, paste0("| ", r$id, " | ", r$status, " | ",
                             gsub("|", "/", r$detail, fixed = TRUE), " |"))
  }
  lines <- c(lines, "",
             paste0("Recommendation: ",
                    if (n.fail > 0L || n.err > 0L)
                      "NO-GO - resolve the FAIL/ERROR items above."
                    else if (n.miss > 0L || n.man > 0L)
                      "CONDITIONAL GO - MISSING/MANUAL items are recorded, not passed."
                    else "GO."))
  writeLines(lines, sm)
  cat("\nSummary:", sm, "\n")
  cat(sprintf("Result: %d PASS / %d FAIL / %d MISSING / %d MANUAL / %d ERROR\n",
              n.pass, n.fail, n.miss, n.man, n.err))
  invisible(list(n.fail = n.fail, n.err = n.err, summary = sm))
}

# ---------------------------------------------------------------------- main --
static_checks(pkg.dir)

copy.ok <- FALSE
pkg.copy <- NULL
if (profile %in% c("smoke", "full")) {
  pkg.copy <- tryCatch(copy_pkg(pkg.dir, file.path(workdir, "pkg-copy")),
                       error = function(e) e)
  copy.ok <- !inherits(pkg.copy, "error")
  if (!copy.ok) {
    note("copy-pkg", "ERROR", conditionMessage(pkg.copy))
  } else {
    smoke_checks(pkg.copy, workdir, run.tag)
  }
}

if (profile == "full" && isTRUE(copy.ok)) {
  lib.dir <- file.path(workdir, "lib")
  env <- paste0("R_LIBS=", shQuote(paste(c(lib.dir, .libPaths()),
                                         collapse = .Platform$path.sep)),
                " TMPDIR=", shQuote(Sys.getenv("TMPDIR")), " LC_ALL=C.utf8")
  tt.log <- logf("full-testthat")
  tt.script <- file.path(workdir, "full-testthat.R")
  writeLines(c(
    paste0(".libPaths(c(", shQuote(lib.dir), ", .libPaths()))"),
    "library(germinaFlow)",
    "library(testthat)",
    paste0("res <- as.data.frame(testthat::test_dir(",
           shQuote(file.path(pkg.copy, "tests", "testthat")),
           ", reporter = 'silent'))"),
    "cat(sprintf('TESTTHAT files: %d passed: %d failed: %d warnings: %d skipped: %d\\n', nrow(res), sum(res$passed), sum(res$failed), sum(res$warning), sum(res$skipped)))",
    "if (any(res$failed > 0)) quit(status = 1)"
  ), tt.script)
  ec <- run_cmd(paste(env, shQuote(rscript), shQuote(tt.script)), tt.log)
  txt <- paste(readLines(tt.log, warn = FALSE), collapse = "\n")
  m <- regmatches(txt, regexec(
    "TESTTHAT files: ([0-9]+) passed: ([0-9]+) failed: ([0-9]+) warnings: ([0-9]+) skipped: ([0-9]+)",
    txt))[[1L]]
  if (length(m) == 6L) {
    note("full-testthat", if (m[4L] == "0") "PASS" else "FAIL",
         paste0(m[2L], " test files, ", m[3L], " expectations passed, ",
                m[4L], " failed, ", m[5L], " warnings, ", m[6L], " skipped."))
  } else {
    note("full-testthat", "FAIL",
         paste("could not parse the testthat summary (exit", ec,
               ") - see", basename(tt.log)))
  }

  build.log <- logf("full-build")
  build.dir <- file.path(workdir, "build")
  dir.create(build.dir, showWarnings = FALSE, recursive = TRUE)
  ec <- run_cmd(paste("cd", shQuote(build.dir), "&&", env, shQuote(r_bin),
                      "CMD build", shQuote(pkg.copy)), build.log)
  tarball <- normalizePath(list.files(build.dir, pattern = "[.]tar[.]gz$",
                                      full.names = TRUE), mustWork = FALSE)
  if (ec == 0L && length(tarball) == 1L) {
    sha <- system2("sha256sum", shQuote(tarball), stdout = TRUE)
    note("full-build", "PASS",
         paste("R CMD build succeeded:", basename(tarball),
               "- SHA-256:", strsplit(sha, " ")[[1L]][1L]))
  } else {
    note("full-build", "FAIL",
         paste("R CMD build exit", ec, "- see", basename(build.log),
               "(vignette building needs pandoc; on this VM it lives in",
               "~/workspace/tools/ and must be on PATH)"))
  }

  if (ec == 0L && length(tarball) == 1L) {
    check.log <- logf("full-check")
    check.dir <- file.path(workdir, "check")
    dir.create(check.dir, showWarnings = FALSE, recursive = TRUE)
    ## Without pdflatex the manual step errors for environmental
    ## reasons only (Phase 7 finding); skip it and record MISSING.
    has.pdflatex <- nzchar(Sys.which("pdflatex"))
    check.args <- if (has.pdflatex) "CMD check --as-cran"
                  else "CMD check --as-cran --no-manual"
    ec2 <- run_cmd(paste("cd", shQuote(check.dir), "&&", env, shQuote(r_bin),
                         check.args, shQuote(tarball)), check.log)
    txt <- paste(readLines(check.log, warn = FALSE), collapse = "\n")
    status.line <- regmatches(txt, regexec("Status: [^\n]*", txt))[[1L]]
    get_count <- function(pat) {
      mm <- regmatches(txt, regexec(pat, txt))[[1L]]
      if (length(mm) >= 2L) mm[2L] else "0"
    }
    if (length(status.line) == 1L) {
      st <- paste0(get_count("([0-9]+) ERROR"), " ERROR / ",
                   get_count("([0-9]+) WARNING"), " WARNING / ",
                   get_count("([0-9]+) NOTE"), " NOTE")
      note("full-check",
           if (get_count("([0-9]+) ERROR") == "0" &&
               get_count("([0-9]+) WARNING") == "0") "PASS" else "FAIL",
           paste("R CMD check --as-cran status:", st,
                 "(expected 0 ERROR / 0 WARNING; NOTEs only the known ones:",
                 "new submission + repository URL, README/NEWS without",
                 "pandoc, slow examples). Check exit code:", ec2))
      note("full-check-manual",
           if (grepl("checking PDF version of manual ... OK", txt, fixed = TRUE)) "PASS"
           else "MISSING",
           if (grepl("checking PDF version of manual ... OK", txt, fixed = TRUE))
             "Manual PDF built OK in the check."
           else paste("Manual PDF not built (no TeX/pandoc in this",
                      "environment) - see full-check log; recorded as",
                      "MISSING, not as a package pass."))
    } else {
      note("full-check", "FAIL",
           paste("could not parse the check Status line (exit", ec2,
                 ") - see", basename(check.log)))
      note("full-check-manual", "FAIL", "Check log unparsable.")
    }
    sha <- system2("sha256sum", shQuote(tarball), stdout = TRUE)
    note("full-tarball-sha", "PASS",
         paste("Tarball:", basename(tarball), "SHA-256:",
               strsplit(sha, " ")[[1L]][1L]))
  } else {
    note("full-check", "FAIL", "Skipped: no tarball was built.")
    note("full-check-manual", "MISSING",
         "Skipped: no tarball was built (see full-build).")
    note("full-tarball-sha", "FAIL", "Skipped: no tarball was built.")
  }

  note("full-windows", "MANUAL",
       paste("R CMD check on Windows 11 must be run by a human following",
             "inst/validation/windows-11-validation-guide.md; record the",
             "evidence with the release logs."))
}

if (profile == "full" && !isTRUE(copy.ok)) {
  note("full-testthat", "ERROR", "Skipped: the independent package copy could not be made.")
  note("full-build", "ERROR", "Skipped: the independent package copy could not be made.")
  note("full-check", "ERROR", "Skipped: the independent package copy could not be made.")
  note("full-check-manual", "ERROR", "Skipped: the independent package copy could not be made.")
  note("full-tarball-sha", "ERROR", "Skipped: the independent package copy could not be made.")
  note("full-windows", "MANUAL",
       "R CMD check on Windows 11 must be run by a human following inst/validation/windows-11-validation-guide.md.")
}

res <- write_summary()
quit(status = if (res$n.fail > 0L || res$n.err > 0L) 1L else 0L)
