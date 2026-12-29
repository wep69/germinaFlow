## Self-contained HTML report bundle for a germination assay (Phase 7) -------
##
## GF_report_bundle() collects, in one HTML file, everything needed to
## read, check and reproduce an analysis: the declared experimental
## design, the pre-flight diagnostic, and for every analysis object
## supplied its method summary (the object's own print output), the
## consolidated GF_table() with its notes, and the GF_plot() figure
## embedded as a base64 PNG data URI with the alt text generated from
## the data drawn. It closes gap L8 of the Phase 1 diagnosis
## (fragmented presentation, no consolidated auditable report),
## building on GF_table()/GF_plot()/GF_plot_alt_text() of Phase 6.
##
## The HTML is self-contained: figures are embedded as base64 PNG data
## URIs (encoded by a small dependency-free encoder in this file, so
## no extra package is needed) and the stylesheet is inline. No
## external file is required to read the report, and no external URL
## is referenced.
##
## Raw data are NEVER exported by default. They are embedded only when
## the caller explicitly opts in with include.raw = TRUE *and*
## supplies the data frame in raw.data; the report records that
## choice and the dimensions. In particular the unit-level counts
## stored inside a germinaFlow_data object are not dumped into the
## report: the design section reports structure (cells, units,
## inspections, denominator), not the counts themselves.
##
## Computational failures are recorded, never fatal: a failed table or
## figure leaves a note in the report instead of aborting it. Only an
## invalid analysis object, an invalid output path, a missing
## raw.data under an explicit opt-in, or a refused overwrite stops
## the function with an error.
##
## Modelled on EO_report_bundle() of EcoOrd (Phase 6) and, through it,
## SK_report_bundle() of ScottKnottX (Phase 6F).

#' @keywords internal
#' @noRd
gf_report_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

## Dependency-free base64 encoder for raw vectors (RFC 4648, standard
## alphabet with "=" padding). Checked against the known vectors
## charToRaw("Man") -> "TWFu" and charToRaw("Ma") -> "TWE=" in the
## test suite (test-GF_report_bundle.R).
#' @keywords internal
#' @noRd
gf_report_b64 <- function(raw) {
  if (!length(raw)) return("")
  b64 <- strsplit("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/",
                  "", fixed = TRUE)[[1L]]
  x <- as.integer(raw)
  n <- length(x)
  pad <- (3L - n %% 3L) %% 3L
  if (pad) x <- c(x, rep(0L, pad))
  m <- matrix(x, nrow = 3L)
  v <- m[1L, ] * 65536 + m[2L, ] * 256 + m[3L, ]
  idx <- rbind(v %/% 262144, (v %/% 4096) %% 64, (v %/% 64) %% 64, v %% 64) + 1L
  out <- paste0(b64[as.vector(idx)], collapse = "")
  if (pad) {
    substr(out, nchar(out) - pad + 1L, nchar(out)) <-
      paste(rep("=", pad), collapse = "")
  }
  out
}

#' @keywords internal
#' @noRd
gf_report_fmt_num <- function(x, digits = 4L) {
  vapply(x, function(v) {
    if (is.na(v)) return("NA")
    if (!is.finite(v)) return(if (v > 0) "Inf" else "-Inf")
    formatC(v, format = "g", digits = digits)
  }, character(1L))
}

## A data frame as an HTML table. Numeric columns are formatted with
## gf_report_fmt_num(); every cell is HTML-escaped. Rows are capped so
## a large table cannot blow up the report.
#' @keywords internal
#' @noRd
gf_report_table_html <- function(df, caption = NULL, max_rows = 200L) {
  if (is.null(df) || !is.data.frame(df) || !nrow(df)) return("<p>No rows.</p>")
  truncated <- nrow(df) > max_rows
  if (truncated) df <- utils::head(df, max_rows)
  fmt <- function(col) {
    if (is.numeric(col)) gf_report_fmt_num(col)
    else gf_report_escape(as.character(col))
  }
  cells <- lapply(df, fmt)
  head <- paste0("<th>", gf_report_escape(names(df)), "</th>", collapse = "")
  rows <- vapply(seq_len(nrow(df)), function(i) {
    paste0("<tr>", paste0("<td>", vapply(cells, function(cc) cc[i],
                                         character(1L)), "</td>", collapse = ""),
           "</tr>")
  }, character(1L))
  cap <- if (!is.null(caption) && nzchar(caption))
    paste0("<caption>", gf_report_escape(caption), "</caption>") else ""
  out <- paste0("<table>", cap, "<thead><tr>", head, "</tr></thead><tbody>",
                paste(rows, collapse = "\n"), "</tbody></table>")
  if (truncated) {
    out <- paste0(out, "<p>Table truncated to the first ", max_rows, " rows.</p>")
  }
  out
}

## A ggplot as an embedded base64 PNG data URI (or an error string).
## The alt text comes from GF_plot_alt_text(), i.e. from the data
## actually drawn; a figure without package alt text gets a generic
## label, never invented numbers.
#' @keywords internal
#' @noRd
gf_report_plot_png <- function(plot, width = 7, height = 5, dpi = 150) {
  if (!inherits(plot, "ggplot")) return(list(uri = NULL, alt = NULL,
                                             error = "Not a ggplot object."))
  f <- tempfile(fileext = ".png")
  on.exit(unlink(f), add = TRUE)
  ok <- tryCatch({
    ggplot2::ggsave(filename = f, plot = plot, width = width, height = height,
                    units = "in", dpi = dpi)
    TRUE
  }, error = function(e) conditionMessage(e))
  if (!isTRUE(ok)) return(list(uri = NULL, alt = NULL, error = as.character(ok)))
  raw <- readBin(f, "raw", file.info(f)$size)
  alt <- tryCatch(GF_plot_alt_text(plot), error = function(e) NULL)
  list(uri = paste0("data:image/png;base64,", gf_report_b64(raw)),
       alt = if (is.character(alt) && length(alt) == 1L) alt else NULL,
       error = NULL)
}

#' @keywords internal
#' @noRd
gf_report_pre_html <- function(x) {
  txt <- paste(utils::capture.output(x), collapse = "\n")
  paste0("<pre>", gf_report_escape(txt), "</pre>")
}

## The germinaFlow classes the bundle accepts, in report order.
#' @keywords internal
#' @noRd
gf_report_classes <- function() {
  c("germinaFlow_data", "germinaFlow_preflight", "germinaFlow_indices",
    "germinaFlow_curve", "germinaFlow_tte", "germinaFlow_tte_diag",
    "germinaFlow_compare", "germinaFlow_bootstrap",
    "germinaFlow_hydrothermal", "germinaFlow_vigor", "germinaFlow_power")
}

## Human label for an analysis section, from the class alone.
#' @keywords internal
#' @noRd
gf_report_class_label <- function(cls) {
  switch(cls,
    germinaFlow_data = "Declared data and design (GF_data)",
    germinaFlow_preflight = "Pre-flight diagnostic (GF_preflight)",
    germinaFlow_indices = "Classical indices (GF_indices)",
    germinaFlow_curve = "Descriptive Hill curve (GF_curve)",
    germinaFlow_tte = "Time-to-event model (GF_tte)",
    germinaFlow_tte_diag = "Time-to-event diagnostic (GF_tte_diag)",
    germinaFlow_compare = "Pairwise contrasts (GF_compare)",
    germinaFlow_bootstrap = "Bootstrap intervals (GF_bootstrap)",
    germinaFlow_hydrothermal = "Hydrothermal-time model (GF_hydrothermal)",
    germinaFlow_vigor = "Seedling vigor (GF_vigor)",
    germinaFlow_power = "Power planning (GF_power)",
    cls)
}

## Safe field access for analysis objects: returns the field only when
## `o` is a list (every germinaFlow object is) carrying a field of
## exactly that name, and NULL otherwise. This matters because fields
## such as $source are a list in some classes (GF_compare) and an
## atomic character in others (GF_bootstrap, where it names the source
## analysis, e.g. "indices"): `o$source$seed` then errors with
## "$ operator is invalid for atomic vectors", and the arguments of a
## helper are evaluated before the helper can guard them. Exact
## [[ ]] matching also avoids `$` partial matching.
#' @keywords internal
#' @noRd
gf_report_field <- function(o, nm) {
  if (is.list(o) && nm %in% names(o)) o[[nm]] else NULL
}

## Design rows extracted from a germinaFlow_data object or from any
## analysis object carrying $design (and, when available, the data
## object itself in $data). Only fields that exist are reported;
## nothing is invented, and no unit-level counts are included.
#' @keywords internal
#' @noRd
gf_report_design_rows <- function(objects) {
  data_obj <- NULL
  design <- NULL
  for (o in objects) {
    if (inherits(o, "germinaFlow_data")) { data_obj <- o; break }
  }
  if (is.null(data_obj)) {
    for (o in objects) {
      d <- gf_report_field(o, "data")
      if (inherits(d, "germinaFlow_data")) { data_obj <- d; break }
    }
  }
  if (!is.null(data_obj)) design <- gf_report_field(data_obj, "design")
  if (is.null(design)) {
    for (o in objects) {
      d <- gf_report_field(o, "design")
      if (!is.null(d)) { design <- d; break }
    }
  }
  if (is.null(design)) return(NULL)
  rows <- list()
  add <- function(label, value) {
    if (!is.null(value) && length(value) >= 1L &&
        !all(is.na(value)) && any(nzchar(as.character(value)))) {
      rows <<- c(rows, list(c(label, paste(as.character(value),
                                           collapse = ", "))))
    }
  }
  add("Design type", gf_report_field(design, "type"))
  design_formula <- gf_report_field(design, "formula")
  if (!is.null(design_formula)) {
    add("Design formula",
        paste(deparse(design_formula), collapse = " "))
  }
  add("Treatment factor(s)", gf_report_field(design, "treatment"))
  add("Block factor", gf_report_field(design, "block"))
  add("Experimental unit (column)", gf_report_field(design, "unit"))
  design_cells <- gf_report_field(design, "cells")
  if (is.data.frame(design_cells)) {
    add("Design cells", nrow(design_cells))
    add("Cell labels", gf_report_field(design_cells, "cell"))
  }
  if (!is.null(data_obj)) {
    units <- gf_report_field(data_obj, "units")
    if (is.data.frame(units)) add("Experimental units", nrow(units))
    add("Denominator", gf_report_field(data_obj, "denominator"))
    add("Input counts", gf_report_field(data_obj, "counts_input"))
    inspection_times <- gf_report_field(gf_report_field(data_obj, "meta"),
                                        "inspection_times")
    if (!is.null(inspection_times)) {
      add("Inspections", length(inspection_times))
      add("Last inspection time", max(inspection_times))
    }
    n_seeds <- gf_report_field(units, "n_seeds")
    if (!is.null(n_seeds)) {
      add("Seeds per unit (range)",
          paste0(min(n_seeds), "-", max(n_seeds)))
    }
  }
  if (!length(rows)) return(NULL)
  data.frame(
    item = vapply(rows, function(r) r[1L], character(1L)),
    value = vapply(rows, function(r) r[2L], character(1L)),
    stringsAsFactors = FALSE
  )
}

## Reproducibility rows for one analysis object: seed, bootstrap
## replication and confidence level, wherever the object records
## them (top level, $boot, or $source). Missing fields are omitted.
## All access goes through gf_report_field(): $boot/$source are not
## lists in every class (a germinaFlow_bootstrap object carries
## $source as the character name of the source analysis), and direct
## o$source$seed would abort the whole bundle for such objects.
#' @keywords internal
#' @noRd
gf_report_repro_rows <- function(o) {
  pick <- function(...) {
    for (v in list(...)) {
      if (!is.null(v) && is.atomic(v) && length(v) == 1L &&
          !is.na(v)) return(v)
    }
    NULL
  }
  boot <- gf_report_field(o, "boot")
  source <- gf_report_field(o, "source")
  seed <- pick(gf_report_field(o, "seed"), gf_report_field(boot, "seed"),
               gf_report_field(source, "seed"))
  b_used <- pick(gf_report_field(o, "B.used"),
                 gf_report_field(boot, "B.used"),
                 gf_report_field(source, "B.used"))
  b_req <- pick(gf_report_field(o, "B"), gf_report_field(boot, "B"),
                gf_report_field(source, "B"))
  b_failed <- pick(gf_report_field(o, "B.failed"),
                   gf_report_field(boot, "B.failed"),
                   gf_report_field(source, "B.failed"))
  conf <- pick(gf_report_field(o, "conf.level"),
               gf_report_field(boot, "conf.level"),
               gf_report_field(source, "conf.level"))
  rows <- list()
  add <- function(label, value) {
    if (!is.null(value)) {
      rows <<- c(rows, list(c(label, as.character(value))))
    }
  }
  summary_df <- gf_report_field(o, "summary")
  summary_b_used <- gf_report_field(summary_df, "B.used")
  if (is.null(b_used) && is.data.frame(summary_df) &&
      !is.null(summary_b_used) && any(!is.na(summary_b_used))) {
    bu <- summary_b_used[!is.na(summary_b_used)]
    b_used <- if (min(bu) == max(bu)) min(bu)
              else paste0(min(bu), "-", max(bu), " (per row)")
  }
  add("Seed", seed)
  add("Bootstrap B (requested)", b_req)
  add("Bootstrap B.used", b_used)
  add("Bootstrap B.failed", b_failed)
  add("Confidence level", conf)
  if (!length(rows)) return(NULL)
  data.frame(
    item = vapply(rows, function(r) r[1L], character(1L)),
    value = vapply(rows, function(r) r[2L], character(1L)),
    stringsAsFactors = FALSE
  )
}

#' Self-contained HTML report bundle for a germination assay
#'
#' @description
#' `GF_report_bundle()` writes a single self-contained HTML file with
#' everything needed to read, check and reproduce a germination,
#' emergence or vigor analysis: the declared experimental design
#' (design type, treatment and block factors, experimental unit,
#' cells, denominator), the pre-flight diagnostic, and for every
#' analysis object supplied its method summary (the object's own
#' print output), the consolidated [GF_table()] with its notes, and
#' the [GF_plot()] figure embedded as a PNG data URI with the alt
#' text generated from the data drawn ([GF_plot_alt_text()]). It
#' closes the fragmented-presentation gap (L8) of the package
#' diagnosis: one auditable file instead of scattered tables,
#' figures and console output.
#'
#' The HTML is self-contained: figures are embedded as base64 PNG
#' data URIs and the stylesheet is inline. No external file is
#' required to read the report and no external URL is referenced.
#'
#' @details
#' **What to pass.** Any combination of germinaFlow objects, named or
#' unnamed, in `...`: `germinaFlow_data` ([GF_data()]),
#' `germinaFlow_preflight` ([GF_preflight()]),
#' `germinaFlow_indices` ([GF_indices()]), `germinaFlow_curve`
#' ([GF_curve()]), `germinaFlow_tte` ([GF_tte()]),
#' `germinaFlow_tte_diag` ([GF_tte_diag()]), `germinaFlow_compare`
#' ([GF_compare()]), `germinaFlow_bootstrap` ([GF_bootstrap()]),
#' `germinaFlow_hydrothermal` ([GF_hydrothermal()]),
#' `germinaFlow_vigor` ([GF_vigor()]) and `germinaFlow_power`
#' ([GF_power()]). A typical bundle is
#' `GF_report_bundle(data, preflight, indices, tte, compare)`. Names
#' given in `...` label the sections; unnamed objects are labelled
#' by class. The design section is read from the data object when
#' supplied, otherwise from the design carried by the first analysis
#' object that has one. `data` and `preflight` are convenience
#' arguments equivalent to passing those objects in `...`.
#'
#' **Numbers are copied, never recomputed.** Tables come from
#' [GF_table()] on the supplied objects, figures from [GF_plot()] on
#' the same objects, and method summaries from the objects' own
#' print methods, so the report cannot disagree with the analysis.
#' Tests and intervals appear exactly as the objects carry them
#' (contrast `p_value`/`p_adjusted` in the compare table, interval
#' method and flags in every table).
#'
#' **Raw data are never exported by default.** The unit-level counts
#' stored inside a `germinaFlow_data` object are not dumped into the
#' report; the design section reports structure only. Raw data are
#' embedded only when the caller explicitly opts in with
#' `include.raw = TRUE` *and* supplies the data frame in `raw.data`;
#' `include.raw = TRUE` without `raw.data` is an error. The report
#' records whether raw data were included, and with how many rows
#' and columns.
#'
#' **Computational failures are recorded, never fatal.** A failed
#' table or figure leaves a note in the "Computational failures"
#' section instead of aborting the report. Only an invalid analysis
#' object, an invalid output path, a missing `raw.data` under an
#' explicit opt-in, or a refused overwrite stops the function with
#' an error.
#'
#' **Known limitations are stated in the report.** Grouping letters
#' are computed by [GF_compare()] through the public
#' \code{ScottKnottX::SK_estimands()} entry point (published
#' development version 0.4.0.9001) when available, with declared
#' direction (time estimands: letter \code{"a"} = fastest; others:
#' \code{"a"} = largest), and are omitted with the reason recorded --
#' never faked -- when it is not; the interval defaults of
#' [GF_indices()] and [GF_tte()] are reported as the objects record
#' them.
#'
#' The user's random-number state is preserved: `.Random.seed` is
#' saved on entry and restored on exit (the bundle itself draws no
#' random numbers; figure rendering may).
#'
#' @param ... GerminaFlow analysis objects to include (see Details),
#'   named or unnamed.
#' @param data Optional `germinaFlow_data` object from [GF_data()]
#'   (equivalent to passing it in `...`).
#' @param preflight Optional `germinaFlow_preflight` object from
#'   [GF_preflight()] (equivalent to passing it in `...`).
#' @param file Output file path. When `NULL` (default), the file
#'   `germinaFlow-report-bundle.html` is created in `dir`.
#' @param dir Directory used when `file` is `NULL` (default
#'   `tempdir()`).
#' @param title Report title (default: "germinaFlow report bundle").
#' @param figures Logical: embed the [GF_plot()] figure of each
#'   analysis (default `TRUE`). `FALSE` writes a tables-only report
#'   and records the choice.
#' @param include.raw Logical: embed the raw data (default `FALSE`).
#'   Requires `raw.data`.
#' @param raw.data Data frame with the raw data to embed when
#'   `include.raw = TRUE`.
#' @param overwrite Logical: allow overwriting an existing output
#'   file (default `FALSE`).
#' @param width,height Figure width and height in inches (default
#'   7 x 5).
#' @param dpi Figure resolution in dots per inch (default 150).
#'
#' @return Invisibly, the path of the HTML file written, of class
#'   `"germinaFlow_report_bundle"`, with attributes `file`,
#'   `package.version`, `n.analyses`, `classes`, `failures` and
#'   `generated` (UTC timestamp). The file itself is the deliverable.
#'
#' @seealso [GF_table()] for the consolidated tables embedded here,
#'   [GF_plot()] and [GF_plot_alt_text()] for the figures and their
#'   alt text, [GF_save_plot()] for saving single figures with a
#'   `.alt.txt` sidecar.
#'
#' @examples
#' ## ---- Example 1 (ecological / dormancy): data + pre-flight +
#' ## indices in one bundle; the dormant control keeps low
#' ## germinability and its undefined indices stay flagged.
#' set.seed(20261214)
#' eco <- do.call(rbind, lapply(
#'   c(control = 0.25, scarified = 0.80, GA = 0.65), function(d)
#'   do.call(rbind, lapply(1:6, function(u) {
#'     g <- rbinom(1, 25, d)
#'     tt <- ceiling(rlnorm(g, log(5), 0.4))
#'     data.frame(unit = u, time = 1:14,
#'                count = tabulate(tt[tt <= 14], nbins = 14), n_seeds = 25)
#'   }))))
#' eco$treatment <- rep(c("control", "scarified", "GA"), each = 6 * 14)
#' eco$unit_id <- paste(eco$treatment, eco$unit, sep = "-")
#' gf_eco <- GF_data(eco[, c("unit_id", "treatment", "time", "count",
#'                           "n_seeds")], design = ~ treatment)
#' f <- GF_report_bundle(
#'   data = gf_eco,
#'   preflight = GF_preflight(gf_eco),
#'   indices = GF_indices(gf_eco, B = 99, seed = 1),
#'   file = file.path(tempdir(), "gf-report-eco.html"),
#'   overwrite = TRUE)
#' file.exists(f)
#'
#' ## ---- Example 2 (agronomic): primed vs untreated seed lot;
#' ## time-to-event fit and pairwise contrasts, with the overwrite
#' ## protection shown. Needs the drcte engine (Suggests), so it is
#' ## guarded; examples 1 and 3 run without any Suggests engine.
#' if (requireNamespace("drcte", quietly = TRUE)) {
#' set.seed(7)
#' agro <- do.call(rbind, lapply(
#'   list(untreated = c(0.85, 4.5), primed = c(0.93, 3)), function(p)
#'   do.call(rbind, lapply(1:8, function(u) {
#'     g <- rbinom(1, 50, p[1])
#'     tt <- ceiling(rlnorm(g, log(p[2]), 0.35))
#'     data.frame(unit = u, time = 1:10,
#'                count = tabulate(tt[tt <= 10], nbins = 10), n_seeds = 50)
#'   }))))
#' agro$treatment <- rep(c("untreated", "primed"), each = 8 * 10)
#' agro$unit_id <- paste(agro$treatment, agro$unit, sep = "-")
#' gf_agro <- GF_data(agro[, c("unit_id", "treatment", "time", "count",
#'                             "n_seeds")], design = ~ treatment)
#' fit_agro <- GF_tte(gf_agro, B = 29, seed = 1)
#' f <- GF_report_bundle(
#'   data = gf_agro, tte = fit_agro,
#'   compare = GF_compare(fit_agro),
#'   file = file.path(tempdir(), "gf-report-agro.html"),
#'   overwrite = TRUE)
#' file.exists(f)
#' try(GF_report_bundle(data = gf_agro, file = f))
#' }
#'
#' ## ---- Example 3 (diagnostic, known truth): power planning for a
#' ## null effect (rejection rate near alpha) bundled without
#' ## figures; raw data stay out unless explicitly requested.
#' pow_diag <- GF_power(d = 0.7, e = 5, b = 3, delta_d = 0,
#'                      estimand = "d", units_per_cell = 6,
#'                      seeds_per_unit = 50, duration = c(7, 14),
#'                      sd_logit_d = 0.5, method = "unit_t",
#'                      NREP = 100, seed = 3)
#' f <- GF_report_bundle(power = pow_diag, figures = FALSE,
#'                       file = file.path(tempdir(), "gf-report-diag.html"),
#'                       overwrite = TRUE)
#' file.exists(f)
#'
#' @export
GF_report_bundle <- function(..., data = NULL, preflight = NULL,
                             file = NULL, dir = NULL, title = NULL,
                             figures = TRUE,
                             include.raw = FALSE, raw.data = NULL,
                             overwrite = FALSE,
                             width = 7, height = 5, dpi = 150) {
  allowed <- gf_report_classes()
  if (!is.null(data) && !inherits(data, "germinaFlow_data")) {
    stop("`data` must be a \"germinaFlow_data\" object from `GF_data()`.",
         call. = FALSE)
  }
  if (!is.null(preflight) &&
      !inherits(preflight, "germinaFlow_preflight")) {
    stop("`preflight` must be a \"germinaFlow_preflight\" object from ",
         "`GF_preflight()`.", call. = FALSE)
  }
  dots <- list(...)
  dot_labels <- names(dots)
  if (is.null(dot_labels)) dot_labels <- rep("", length(dots))
  ## Report order: declared data, pre-flight, then the analyses in
  ## the order supplied.
  objects <- c(if (!is.null(data)) list(data),
               if (!is.null(preflight)) list(preflight), dots)
  labels <- c(if (!is.null(data)) "data",
              if (!is.null(preflight)) "preflight", dot_labels)
  if (!length(objects)) {
    stop("`GF_report_bundle()` needs at least one germinaFlow object ",
         "(in `...`, `data` or `preflight`).", call. = FALSE)
  }
  for (i in seq_along(objects)) {
    if (!inherits(objects[[i]], allowed)) {
      stop("`GF_report_bundle()` accepts germinaFlow objects of class ",
           paste0('"', allowed, '"', collapse = ", "), "; argument ",
           i, " has class ",
           paste(class(objects[[i]]), collapse = ", "), ".",
           call. = FALSE)
    }
    class_label <- gf_report_class_label(class(objects[[i]])[1L])
    labels[i] <- if (nzchar(labels[i])) {
      paste0(labels[i], " - ", class_label)
    } else class_label
  }
  ## Duplicate labels (e.g. two tte fits) get a numeric suffix so
  ## sections stay distinguishable.
  if (anyDuplicated(labels)) {
    seen <- new.env(parent = emptyenv())
    labels <- vapply(labels, function(l) {
      n <- if (exists(l, envir = seen, inherits = FALSE)) {
        get(l, envir = seen) + 1L
      } else 1L
      assign(l, n, envir = seen)
      if (n == 1L) l else paste0(l, " #", n)
    }, character(1L))
  }
  if (isTRUE(include.raw) && is.null(raw.data)) {
    stop("`include.raw = TRUE` requires `raw.data` (a data frame).",
         call. = FALSE)
  }
  if (!is.null(raw.data) && !is.data.frame(raw.data)) {
    stop("`raw.data` must be a data frame.", call. = FALSE)
  }
  if (is.null(title)) title <- "germinaFlow report bundle"
  if (is.null(file)) {
    if (is.null(dir)) dir <- tempdir()
    file <- file.path(dir, "germinaFlow-report-bundle.html")
  }
  file <- normalizePath(file, mustWork = FALSE)
  if (file.exists(file) && !isTRUE(overwrite)) {
    stop("Output file already exists: ", file,
         ". Pass `overwrite = TRUE` to replace it.", call. = FALSE)
  }
  parent <- dirname(file)
  if (!dir.exists(parent)) {
    stop("Output directory does not exist: ", parent, ".", call. = FALSE)
  }

  ## Preserve the user's RNG state.
  had_seed <- exists(".Random.seed", envir = .GlobalEnv)
  old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv)) rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)

  failures <- character()
  note <- function(step, e) {
    failures <<- c(failures, paste0(step, ": ", conditionMessage(e)))
  }
  pkg_version <- as.character(utils::packageVersion("germinaFlow"))
  generated <- format(Sys.time(), "%Y-%m-%d %H:%M:%S", tz = "UTC")
  classes <- unname(vapply(objects, function(o) class(o)[1L], character(1L)))

  sec <- list()
  sec$head <- paste0(
    "<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n",
    "<title>", gf_report_escape(title), "</title>\n",
    "<style>body{font-family:sans-serif;max-width:900px;margin:2em auto;",
    "padding:0 1em;color:#222}h1{font-size:1.6em}h2{font-size:1.25em;",
    "border-bottom:1px solid #ccc;padding-bottom:.2em}h3{font-size:1.1em}",
    "table{border-collapse:collapse;margin:.5em 0}th,td{border:1px solid ",
    "#ccc;padding:.25em .5em;text-align:left}th{background:#eee}",
    "caption{font-weight:bold;text-align:left}img{max-width:100%}",
    "pre{background:#f6f6f6;padding:.5em;overflow:auto}",
    "details{margin:.5em 0}</style>\n</head>\n<body>\n",
    "<h1>", gf_report_escape(title), "</h1>\n"
  )

  ## -- metadata -----------------------------------------------------------
  meta <- data.frame(
    item = c("Package", "Package version", "R version",
             "Generated (UTC)", "Analyses included", "Figures embedded",
             "Raw data included"),
    value = c("germinaFlow", pkg_version, R.version.string, generated,
              paste0(length(objects), " (",
                     paste(classes, collapse = ", "), ")"),
              if (isTRUE(figures)) "yes" else "no (figures = FALSE)",
              if (isTRUE(include.raw)) "yes (explicit opt-in)" else "no (default)"),
    stringsAsFactors = FALSE
  )
  sec$meta <- paste0("<h2>Metadata</h2>\n", gf_report_table_html(meta))

  ## -- declared design ------------------------------------------------------
  ## Recorded, never fatal, like the table/figure sections below.
  design_rows <- tryCatch(gf_report_design_rows(objects),
                          error = function(e) e)
  if (inherits(design_rows, "error")) {
    note("declared design", design_rows)
    design_rows <- NULL
  }
  sec$design <- paste0(
    "<h2>Declared experimental design</h2>\n",
    if (!is.null(design_rows)) gf_report_table_html(design_rows)
    else paste0("<p>No declared design could be read from the supplied ",
                "objects (pass the `GF_data()` object to record it).</p>\n"),
    "<p>Uncertainty in every analysis below is quantified between ",
    "experimental units, never between seeds within a unit.</p>\n"
  )

  ## -- one section per analysis object ---------------------------------------
  analysis_secs <- character()
  for (i in seq_along(objects)) {
    o <- objects[[i]]
    cls <- classes[i]
    html <- paste0("<h2>", gf_report_escape(labels[i]), "</h2>\n",
                   "<p>Object class: <code>", gf_report_escape(cls),
                   "</code>.</p>\n")

    ## Method summary: the object's own print output, verbatim.
    printed <- tryCatch(gf_report_pre_html(o), error = function(e) e)
    if (inherits(printed, "error")) {
      note(paste0("print(", cls, ")"), printed)
      html <- paste0(html, "<h3>Method summary</h3>\n",
                     "<p>Print summary failed; see Computational failures.</p>\n")
    } else {
      html <- paste0(html, "<h3>Method summary</h3>\n", printed, "\n")
    }

    ## Recorded, never fatal, like the table/figure sections below:
    ## a malformed reproducibility record must not abort the bundle
    ## (this is what broke bundles carrying a GF_bootstrap() object).
    repro <- tryCatch(gf_report_repro_rows(o), error = function(e) e)
    if (inherits(repro, "error")) {
      note(paste0("reproducibility(", cls, ")"), repro)
      html <- paste0(html, "<h3>Reproducibility of this analysis</h3>\n",
                     "<p>Reproducibility record failed; see ",
                     "Computational failures.</p>\n")
    } else if (!is.null(repro)) {
      html <- paste0(html, "<h3>Reproducibility of this analysis</h3>\n",
                     gf_report_table_html(repro))
    }

    ## Consolidated table (tests and intervals ride along in it).
    tab <- tryCatch(GF_table(o), error = function(e) e)
    if (inherits(tab, "error")) {
      note(paste0("GF_table(", cls, ")"), tab)
      html <- paste0(html, "<h3>Consolidated table</h3>\n",
                     "<p>GF_table() failed; see Computational failures.</p>\n")
    } else {
      html <- paste0(html, "<h3>Consolidated table</h3>\n",
                     gf_report_table_html(
                       tab, caption = "GF_table(): estimates, intervals, interval method, units and flags"))
      notes <- attr(tab, "notes")
      if (length(notes)) {
        html <- paste0(html, "<p>Table notes:</p>\n<ul><li>",
                       paste(gf_report_escape(notes),
                             collapse = "</li>\n<li>"),
                       "</li></ul>\n")
      }
      defs <- attr(tab, "column_definitions")
      if (length(defs)) {
        def_df <- data.frame(column = names(defs),
                             definition = unname(defs),
                             stringsAsFactors = FALSE)
        html <- paste0(html,
                       "<details><summary>Column definitions</summary>",
                       gf_report_table_html(def_df), "</details>\n")
      }
    }

    ## Figure with alt text.
    if (isTRUE(figures)) {
      plot.png <- tryCatch({
        p <- GF_plot(o)
        gf_report_plot_png(p, width = width, height = height, dpi = dpi)
      }, error = function(e) e)
      if (inherits(plot.png, "error")) {
        note(paste0("GF_plot(", cls, ")"), plot.png)
        plot.png <- list(uri = NULL, alt = NULL,
                         error = conditionMessage(plot.png))
      }
      html <- paste0(html, "<h3>Figure</h3>\n")
      if (!is.null(plot.png$uri)) {
        html <- paste0(html, "<img src=\"", plot.png$uri, "\" alt=\"",
                       gf_report_escape(if (!is.null(plot.png$alt)) plot.png$alt
                                        else gf_report_class_label(cls)),
                       "\">\n")
        if (!is.null(plot.png$alt)) {
          html <- paste0(html, "<p>Alt text: ",
                         gf_report_escape(plot.png$alt), "</p>\n")
        }
      } else {
        html <- paste0(html, "<p>Figure failed: ",
                       gf_report_escape(plot.png$error), "</p>\n")
      }
    }
    analysis_secs <- c(analysis_secs, html)
  }
  sec$analyses <- paste(analysis_secs, collapse = "\n")

  ## -- known limitations -------------------------------------------------------
  sec$limitations <- paste0(
    "<h2>Known limitations</h2>\n<ul>\n",
    "<li>Grouping letters, when requested in a GF_compare() object, ",
    "are computed via ScottKnottX::SK_estimands() (published dev ",
    "0.4.0.9001) with declared direction (time estimands: 'a' = ",
    "fastest; others: 'a' = largest); when ScottKnottX is absent or ",
    "too old they are omitted with the reason recorded, never faked. ",
    "Pairwise contrasts with adjusted p-values remain the reported ",
    "comparison; letters never replace the intervals.</li>\n",
    "<li>Interval methods are reported exactly as each object ",
    "records them (see the ci_method column).</li>\n",
    "<li>When labels overlap in a dense figure, the consolidated ",
    "table and the alt text are authoritative.</li>\n</ul>\n"
  )

  ## -- raw data ------------------------------------------------------------------
  if (isTRUE(include.raw)) {
    raw_csv <- paste(utils::capture.output(
      utils::write.csv(raw.data, row.names = FALSE)), collapse = "\n")
    sec$raw <- paste0(
      "<h2>Raw data</h2>\n",
      "<p>Raw data were included at the caller's explicit request ",
      "(`include.raw = TRUE`): ", nrow(raw.data), " rows x ",
      ncol(raw.data), " columns.</p>\n",
      "<details><summary>Raw data (CSV)</summary><pre>",
      gf_report_escape(raw_csv), "</pre></details>\n"
    )
  } else {
    sec$raw <- paste0(
      "<h2>Raw data</h2>\n",
      "<p>Raw data are not included in this report (default). ",
      "Re-run with `include.raw = TRUE` and `raw.data` to embed them.</p>\n"
    )
  }

  ## -- failures ---------------------------------------------------------------------
  if (length(failures)) {
    sec$failures <- paste0(
      "<h2>Computational failures</h2>\n<ul><li>",
      paste(gf_report_escape(failures), collapse = "</li>\n<li>"),
      "</li></ul>\n"
    )
  } else {
    sec$failures <- paste0("<h2>Computational failures</h2>\n<p>None.</p>\n")
  }

  ## -- reproducibility ----------------------------------------------------------------
  sec$session <- paste0("<h2>Reproducibility</h2>\n",
                        gf_report_pre_html(utils::sessionInfo()))

  html <- paste0(
    sec$head, sec$meta, sec$design, sec$analyses, sec$limitations,
    sec$raw, sec$failures, sec$session,
    "\n</body>\n</html>\n"
  )
  writeLines(html, con = file, useBytes = TRUE)

  out <- file
  class(out) <- "germinaFlow_report_bundle"
  attr(out, "file") <- file
  attr(out, "package.version") <- pkg_version
  attr(out, "n.analyses") <- length(objects)
  attr(out, "classes") <- classes
  attr(out, "failures") <- failures
  attr(out, "generated") <- generated
  invisible(out)
}
