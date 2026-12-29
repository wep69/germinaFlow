## Consolidated interpretation tables (Phase 6) ---------------------------
## GF_table() is the accessible textual version of every GF_plot()
## figure, in the EO_table()/SK_table() pattern: one row per
## cell/estimand (or contrast / parameter / scenario), with the
## estimate, its interval, how the interval was made, the number of
## experimental units behind it and explicit flags. Numbers are copied
## from the fitted objects, never recomputed with a different method,
## so a figure and its table cannot disagree.

#' Consolidated interpretation table for a germinaFlow object
#'
#' `GF_table()` returns the interpretation table behind the figures of
#' [GF_plot()]: one row per design cell and estimand (or per contrast,
#' parameter or planning scenario, depending on the object), with the
#' estimate, confidence interval, interval method, replication and
#' flags copied from the object. It is the accessible textual version
#' of the corresponding figure: when labels overlap in a dense figure,
#' this table (and the alt text from [GF_plot_alt_text()]) is
#' authoritative.
#'
#' @details
#' **Common columns** (present for every object, in this order):
#' \describe{
#'   \item{`source`}{Class of the object the row came from, without the
#'     `germinaFlow_` prefix (e.g. `"tte"`, `"indices"`).}
#'   \item{`cell`}{Design cell (treatment combination), contrast label,
#'     environment or scenario the row refers to. For hydrothermal
#'     parameters, which are assay-level, this is `"(assay)"`.}
#'   \item{`estimand`}{What is estimated: an index name (`"grp"`,
#'     `"t50"`, ...), a model estimand (`"d"`, `"e"`, `"b"`, `"T10"`,
#'     `"P(14)"`, ...), a physiological parameter (`"Tb"`, `"Psib50"`,
#'     ...), a contrast's primary type, or `"power"`.}
#'   \item{`estimate`}{Point estimate on the natural scale (proportion,
#'     time, index units, ratio, ...). `NA` when undefined, never a
#'     disguised zero; the reason is in `flag`.}
#'   \item{`ci_lower`, `ci_upper`}{Interval limits on the same natural
#'     scale, at `conf.level`. `NA` when the object carries no
#'     interval for that row (e.g. `GF_curve(B = 0)`, a diagnostic
#'     summary, or too few successful bootstrap refits).}
#'   \item{`conf.level`}{Nominal confidence level of the interval
#'     (`NA` when there is no interval). For `GF_power()` this is the
#'     level of the Monte Carlo interval for power.}
#'   \item{`ci_method`}{How the interval was made, in words: e.g.
#'     `"bootstrap percentile (units within cell)"`,
#'     `"t-inflated bootstrap SD"`, `"between-unit t"`,
#'     `"Monte Carlo (Clopper-Pearson)"`, or `"none"` when there is no
#'     interval. Uncertainty is always between experimental units,
#'     never between seeds within a unit.}
#'   \item{`n_units`}{Number of experimental units behind the row
#'     (units in the cell, units in the assay, or units per cell in a
#'     power scenario).}
#'   \item{`flag`}{Empty when nothing needs attention; otherwise a
#'     semicolon-separated list of warnings that change the reading:
#'     `d` not identified (no final plateau), a parameter on a declared
#'     bound, an undefined index with its reason, a degenerate
#'     zero-width interval, excluded contrasts, fit failures counted
#'     as non-rejections, and similar.}
#' }
#' Object-specific columns follow the common ones (for example
#' `n_defined` and `sd` for indices, `p_value`/`p_adjusted` for
#' contrasts, `unit`/`meaning`/`at_bound` for hydrothermal parameters,
#' `seeds_per_unit`/`duration`/`n_failed` for power scenarios). Their
#' meaning is the meaning in the source object; see the help page of
#' the function that produced it.
#'
#' Methods exist for every object the package produces:
#' `germinaFlow_data`, `germinaFlow_preflight`,
#' `germinaFlow_indices`, `germinaFlow_curve`, `germinaFlow_tte`,
#' `germinaFlow_tte_diag`, `germinaFlow_compare`,
#' `germinaFlow_bootstrap`, `germinaFlow_hydrothermal`,
#' `germinaFlow_vigor` and `germinaFlow_power`. For
#' `germinaFlow_compare`, `what = "contrasts"` (default) tables the
#' pairwise contrasts and `what = "estimands"` the per-cell estimands
#' from the same bootstrap distribution; excluded contrasts (the `d`
#' identifiability guard) are listed in the `notes` attribute and,
#' with `what = "contrasts"`, also as rows with `estimate = NA` and
#' the exclusion reason in `flag`, so nothing disappears silently.
#' For `germinaFlow_vigor`, `what = "summary"` (default) tables the
#' per-cell vigor indices, `what = "joint"` the joint
#' capacity/speed/uniformity/vigor table and
#' `what = "correlations"` the between-unit trait correlations (both
#' need the germination objects to have been supplied to
#' [GF_vigor()]). For `germinaFlow_hydrothermal`,
#' `what = "parameters"` (default) tables the physiological
#' parameters and `what = "environment"` the observed versus model
#' final germination per psi/temperature combination.
#'
#' The returned data frame carries attributes `source_class`,
#' `notes` (caveats copied from the object: descriptive-only curve,
#' no-cure diagnostic, non-inferential bootstrap context, grouping
#' letters status, power failure rule, ...) and `column_definitions`
#' (a named character vector defining every column present).
#'
#' Grouping letters are not added to the table itself: they are
#' computed by [GF_compare()] through the public
#' \code{ScottKnottX::SK_estimands()} entry point (published
#' development version 0.4.0.9001, declared direction -- time
#' estimands: letter \code{"a"} = fastest; others: \code{"a"} =
#' largest) and reported in the compare object; the letters status is
#' carried in `notes`, and letters are never faked when ScottKnottX is
#' absent or too old.
#'
#' @param x A germinaFlow object (see Details).
#' @param what Which table to return for objects that carry more than
#'   one (see Details); ignored otherwise.
#' @param estimands Optional character vector restricting the rows to
#'   these estimands/indices/parameters. Unknown names are an error
#'   listing what is available.
#' @param engine Rendering engine: `\"data.frame\"` (default,
#'   canonical table, unchanged), `\"tinytable\"` (primary editorial
#'   engine; booktabs LaTeX/HTML/Typst), `\"flextable\"` (Word) or
#'   `\"gt\"`. Engines are optional Suggests; without the package
#'   installed the canonical data frame is returned with an actionable
#'   warning (graceful degradation). Numbers are copied from the
#'   canonical table, never recomputed.
#' @param style Editorial style: `\"journal\"` (default; Q1 =
#'   target-journal quartile: booktabs rules, estimate [CI] in one
#'   column, footnotes declaring interval method, replication and
#'   flags, plus an interpretation note) or `\"plain\"`.
#' @param digits Decimal digits for rendered estimates/intervals.
#' @param caption Optional table caption/title.
#' @param ... Ignored (for S3 consistency).
#'
#' @return For `engine = \"data.frame\"`, a data frame with the common
#'   columns described above plus object-specific columns, and
#'   attributes `source_class`, `notes` and `column_definitions`.
#'   For other engines, the rendered table object with the canonical
#'   specification in attribute `gf_spec`.
#'
#' @seealso [GF_plot()] for the figures this table is the textual
#'   version of; [GF_plot_alt_text()] and [GF_save_plot()].
#'
#' @examples
#' ## ---- Example 1 (ecological / dormancy): indices table; the
#' ## dormant control has low germinability and undefined times in
#' ## some units, flagged rather than hidden.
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
#' tab_eco <- GF_table(GF_indices(gf_eco, B = 99, seed = 1),
#'                     estimands = c("grp", "t50", "synchrony"))
#' tab_eco[, c("cell", "estimand", "estimate", "ci_lower", "ci_upper",
#'             "n_units", "n_defined", "flag")]
#'
#' ## ---- Example 2 (agronomic): lots x treatment in blocks; the
#' ## pre-flight table shows censoring per cell before any model.
#' set.seed(7)
#' agro <- do.call(rbind, lapply(1:5, function(b)
#'   do.call(rbind, lapply(c("lotA", "lotB"), function(lot)
#'     do.call(rbind, lapply(c("untreated", "primed"), function(tr) {
#'       d <- if (lot == "lotA") 0.92 else 0.78
#'       if (tr == "primed") d <- min(0.99, d + 0.05)
#'       g <- rbinom(1, 50, d)
#'       tt <- ceiling(rlnorm(g, log(if (tr == "primed") 3 else 4.5), 0.35))
#'       data.frame(unit_id = paste(b, lot, tr, sep = "-"), block = b,
#'                  lot = lot, treatment = tr, time = 1:10,
#'                  count = tabulate(tt[tt <= 10], nbins = 10),
#'                  n_seeds = 50)
#'     }))))))
#' gf_agro <- GF_data(agro, design = ~ block + lot * treatment)
#' GF_table(GF_preflight(gf_agro))
#'
#' ## ---- Example 3 (diagnostic, known truth): A: d = 0.60, median
#' ## 4 d; B: d = 0.90, median 7 d. The descriptive curve table is
#' ## labelled descriptive-only; compare GF_tte() for inference.
#' set.seed(99)
#' diag <- do.call(rbind, lapply(list(A = c(0.60, 4), B = c(0.90, 7)),
#'   function(p) do.call(rbind, lapply(1:8, function(u) {
#'     g <- rbinom(1, 50, p[1])
#'     tt <- ceiling(rlnorm(g, log(p[2]), 0.35))
#'     data.frame(unit = u, time = 1:12,
#'                count = tabulate(tt[tt <= 12], nbins = 12), n_seeds = 50)
#'   }))))
#' diag$treatment <- rep(c("A", "B"), each = 8 * 12)
#' diag$unit_id <- paste(diag$treatment, diag$unit, sep = "-")
#' gf_diag <- GF_data(diag[, c("unit_id", "treatment", "time", "count",
#'                             "n_seeds")], design = ~ treatment)
#' suppressWarnings(GF_table(GF_curve(gf_diag, B = 99, seed = 1)))
#'
#' @export
GF_table <- function(x, what = NULL, estimands = NULL,
                     engine = c("data.frame", "tinytable",
                                "flextable", "gt"),
                     style = c("journal", "plain"), digits = 3L,
                     caption = NULL, ...) {
  engine <- match.arg(engine); style <- match.arg(style)
  mname <- paste0("GF_table.", class(x)[1L])
  m <- if (exists(mname, envir = asNamespace("germinaFlow"),
                  inherits = FALSE))
    get(mname, envir = asNamespace("germinaFlow")) else GF_table.default
  df <- m(x, what = what, estimands = estimands, ...)
  .gf_render_table(df, engine, style, digits, caption)
}

#' @exportS3Method GF_table default
GF_table.default <- function(x, what = NULL, estimands = NULL, ...) {
  stop("`GF_table()` has no method for objects of class ",
       paste0("'", class(x), "'", collapse = ", "),
       ". Supported: germinaFlow_data, germinaFlow_preflight, ",
       "germinaFlow_indices, germinaFlow_curve, germinaFlow_tte, ",
       "germinaFlow_tte_diag, germinaFlow_compare, ",
       "germinaFlow_bootstrap, germinaFlow_hydrothermal, ",
       "germinaFlow_vigor, germinaFlow_power.", call. = FALSE)
}

## ---- shared helpers ---------------------------------------------------

.gf_table_defs <- function() {
  c(source = "object class without the germinaFlow_ prefix",
    cell = "design cell / contrast / environment / scenario of the row",
    estimand = "quantity estimated (index, model estimand, parameter, contrast type or power)",
    estimate = "point estimate on the natural scale; NA when undefined (reason in flag)",
    ci_lower = "lower interval limit on the natural scale at conf.level",
    ci_upper = "upper interval limit on the natural scale at conf.level",
    conf.level = "nominal confidence level of the interval (NA: no interval)",
    ci_method = "how the interval was made; uncertainty is between experimental units",
    n_units = "experimental units behind the row",
    flag = "warnings that change the reading of the row (empty: none)")
}

.gf_table_finish <- function(df, source_class, notes = character(),
                             extra_defs = character()) {
  core <- c("source", "cell", "estimand", "estimate", "ci_lower",
            "ci_upper", "conf.level", "ci_method", "n_units", "flag")
  stopifnot(all(core %in% names(df)))
  df <- df[, c(core, setdiff(names(df), core)), drop = FALSE]
  rownames(df) <- NULL
  defs <- .gf_table_defs()
  defs <- c(defs, extra_defs[setdiff(names(extra_defs), names(defs))])
  attr(df, "source_class") <- source_class
  attr(df, "notes") <- notes
  attr(df, "column_definitions") <-
    defs[intersect(names(defs), names(df))]
  df
}

.gf_table_filter <- function(df, estimands) {
  if (is.null(estimands)) return(df)
  avail <- unique(df$estimand)
  bad <- setdiff(estimands, avail)
  if (length(bad))
    stop("Unknown estimand(s) ", paste0("'", bad, "'", collapse = ", "),
         " for this table. Available: ",
         paste0("'", avail, "'", collapse = ", "), ".", call. = FALSE)
  df[df$estimand %in% estimands, , drop = FALSE]
}

.gf_flag_join <- function(...) {
  parts <- c(...)
  parts <- parts[!is.na(parts) & nzchar(parts)]
  if (!length(parts)) "" else paste(parts, collapse = "; ")
}

.gf_ci_label <- function(method, context = NULL) {
  base <- switch(method,
    bootstrap = "bootstrap percentile",
    percentile = "bootstrap percentile",
    t = "t-inflated bootstrap SD",
    normal = "normal approximation on bootstrap SD",
    bca = "bootstrap BCa",
    none = "none",
    method)
  if (!is.null(context) && nzchar(context) && base != "none")
    base <- paste0(base, " (", context, ")")
  base
}

## ---- data -------------------------------------------------------------

#' @exportS3Method GF_table germinaFlow_data
GF_table.germinaFlow_data <- function(x, what = NULL, estimands = NULL,
                                      ...) {
  units <- x$units
  rows <- do.call(rbind, lapply(split(units, units$cell), function(z) {
    frac <- z$n_germinated / z$denominator_n
    cens <- z$n_censored / z$denominator_n
    mk <- function(estimand, estimate, flag = "")
      data.frame(source = "data", cell = z$cell[1L],
                 estimand = estimand, estimate = estimate,
                 ci_lower = NA_real_, ci_upper = NA_real_,
                 conf.level = NA_real_, ci_method = "none",
                 n_units = nrow(z), flag = flag,
                 denominator_n = sum(z$denominator_n),
                 n_germinated = sum(z$n_germinated),
                 n_censored = sum(z$n_censored),
                 stringsAsFactors = FALSE)
    rbind(
      mk("final_proportion_mean", mean(frac),
         if (all(z$n_germinated == 0))
           "no germination in any unit of this cell" else ""),
      mk("final_proportion_sd_between_units",
         if (nrow(z) >= 2L) stats::sd(frac) else NA_real_,
         if (nrow(z) < 2L) "single unit: between-unit SD undefined" else ""),
      mk("censored_proportion_mean", mean(cens),
         if (mean(cens) > 0.2)
           "high censoring: final proportion confounds capacity with speed"
         else ""))
  }))
  .gf_table_finish(
    .gf_table_filter(rows, estimands), "germinaFlow_data",
    notes = c(sprintf("Declared design: %s; denominator: %s (seeds %s).",
                      x$design$type, x$denominator,
                      if (x$denominator == "sown") "sown" else "viable"),
              "Descriptive cell summary of the declared data; for intervals use GF_indices() or GF_tte()."),
    extra_defs = c(
      denominator_n = "total declared denominator (seeds) in the cell",
      n_germinated = "total germinated seeds in the cell",
      n_censored = "total right-censored seeds (never germinated by t_end) in the cell"))
}

## ---- preflight --------------------------------------------------------

#' @exportS3Method GF_table germinaFlow_preflight
GF_table.germinaFlow_preflight <- function(x, what = NULL,
                                           estimands = NULL, ...) {
  bc <- x$by_cell
  rows <- do.call(rbind, lapply(seq_len(nrow(bc)), function(i) {
    z <- bc[i, ]
    bu <- x$by_unit[x$by_unit$cell == z$cell, , drop = FALSE]
    mk <- function(estimand, estimate, flag = "")
      data.frame(source = "preflight", cell = z$cell,
                 estimand = estimand, estimate = estimate,
                 ci_lower = NA_real_, ci_upper = NA_real_,
                 conf.level = NA_real_, ci_method = "none",
                 n_units = z$n_units, flag = flag,
                 stringsAsFactors = FALSE)
    rbind(
      mk("mean_final_frac", z$mean_final_frac,
         .gf_flag_join(
           if (all(bu$none_ever)) "no germination in any unit of this cell",
           if (any(bu$none_ever) && !all(bu$none_ever))
             sprintf("%d unit(s) never germinated", sum(bu$none_ever)),
           if (any(bu$complete_at_first))
             sprintf("%d unit(s) complete at first inspection: speed not identifiable there",
                     sum(bu$complete_at_first)))),
      mk("mean_censored_frac", z$mean_censored_frac,
         if (z$mean_censored_frac > 0.2)
           "high censoring: d confounded with speed" else ""),
      mk("plateau_share", mean(bu$plateau),
         if (mean(bu$plateau) < 0.8)
           "no final plateau in most units: d not identified" else ""))
  }))
  notes <- c(
    sprintf("Recommendation: %s -- %s", x$recommendation$model,
            x$recommendation$reason),
    if (nrow(x$flags))
      paste0("Flag [", x$flags$severity, "/", x$flags$scope, "] ",
             x$flags$flag, ": ", x$flags$detail))
  .gf_table_finish(.gf_table_filter(rows, estimands),
                   "germinaFlow_preflight", notes = notes)
}

## ---- indices ----------------------------------------------------------

#' @exportS3Method GF_table germinaFlow_indices
GF_table.germinaFlow_indices <- function(x, what = NULL,
                                         estimands = NULL, ...) {
  s <- x$summary
  ci_method <- switch(x$method,
    bootstrap = "bootstrap percentile (units within cell)",
    t = "between-unit t",
    none = "none")
  flag <- vapply(seq_len(nrow(s)), function(i) {
    z <- s[i, ]
    reasons <- x$undefined$reason[x$undefined$index == z$index &
      x$undefined$unit_id %in%
        x$by_unit$unit_id[x$by_unit$cell == z$cell]]
    .gf_flag_join(
      if (is.na(z$mean))
        paste0("undefined in every unit",
               if (length(reasons))
                 paste0(" (", paste(unique(reasons), collapse = "; "), ")")),
      if (!is.na(z$mean) && z$n_defined < z$n_units)
        sprintf("defined in %d of %d units (%s)", z$n_defined, z$n_units,
                paste(unique(reasons), collapse = "; ")),
      if (is.finite(z$ci_lower) && is.finite(z$ci_upper) &&
          z$ci_lower == z$ci_upper)
        "degenerate zero-width interval: every defined unit has the same value; not precision",
      if (x$method == "bootstrap" && z$n_units < 5L)
        "fewer than 5 units: percentile bootstrap interval is fragile")
  }, character(1))
  df <- data.frame(
    source = "indices", cell = s$cell, estimand = s$index,
    estimate = s$mean, ci_lower = s$ci_lower, ci_upper = s$ci_upper,
    conf.level = ifelse(is.finite(s$ci_lower), s$conf.level, NA_real_),
    ci_method = ifelse(is.finite(s$ci_lower), ci_method, "none"),
    n_units = s$n_units, flag = flag,
    label = x$definitions$label[match(s$index, x$definitions$index)],
    sd = s$sd, n_defined = s$n_defined, B.used = s$B.used,
    B.failed = s$B.failed, stringsAsFactors = FALSE)
  .gf_table_finish(
    .gf_table_filter(df, estimands), "germinaFlow_indices",
    notes = c(sprintf("Denominator: %s; T-quantile basis: %s; intervals: %s.",
                      x$denominator, x$quantile_basis, ci_method),
              "Estimate is the mean over experimental units of the per-unit index; undefined per-unit indices are NA with reasons in $undefined, never zeros."),
    extra_defs = c(label = "index label and unit (see $definitions)",
                   sd = "between-unit SD of the per-unit index",
                   n_defined = "units in which the index is defined",
                   B.used = "successful bootstrap resamples",
                   B.failed = "failed/undefined bootstrap resamples"))
}

## ---- curve ------------------------------------------------------------

#' @exportS3Method GF_table germinaFlow_curve
GF_table.germinaFlow_curve <- function(x, what = NULL, estimands = NULL,
                                       ...) {
  e <- x$estimands
  pars <- c("c", "d", "b", "e", "P_end")
  rows <- do.call(rbind, lapply(seq_len(nrow(e)), function(i) {
    z <- e[i, ]
    do.call(rbind, lapply(pars, function(p) {
      lo <- if (paste0(p, "_lower") %in% names(z))
        z[[paste0(p, "_lower")]] else NA_real_
      hi <- if (paste0(p, "_upper") %in% names(z))
        z[[paste0(p, "_upper")]] else NA_real_
      data.frame(
        source = "curve", cell = as.character(z$cell), estimand = p,
        estimate = z[[p]], ci_lower = lo, ci_upper = hi,
        conf.level = if (is.finite(lo)) x$boot$conf.level else NA_real_,
        ci_method = if (is.finite(lo))
          "bootstrap percentile (units within cell, descriptive)"
        else "none",
        n_units = z$n_units,
        flag = .gf_flag_join(
          "descriptive Hill fit only: d is not an identified germinable fraction",
          if (!isTRUE(z$converged))
            paste0("not converged: ", z$reason),
          if (isTRUE(z$converged) && !is.na(z$reason) && nzchar(z$reason)) z$reason),
        rss = z$rss, converged = z$converged,
        stringsAsFactors = FALSE)
    }))
  }))
  .gf_table_finish(
    .gf_table_filter(rows, estimands), "germinaFlow_curve",
    notes = c(x$caveat,
              sprintf("Bootstrap B = %d, B.failed = %d.", x$boot$B,
                      x$boot$B.failed)),
    extra_defs = c(rss = "residual sum of squares on cell-mean cumulative proportions",
                   converged = "whether the least-squares fit converged"))
}

## ---- tte --------------------------------------------------------------

#' @exportS3Method GF_table germinaFlow_tte
GF_table.germinaFlow_tte <- function(x, what = NULL, estimands = NULL,
                                     ...) {
  e <- x$estimands
  cell <- if ("cell" %in% names(e)) as.character(e$cell)
          else paste0("profile ", e$profile)
  n_units <- vapply(cell, function(cc)
    sum(x$data$units$cell == cc), integer(1))
  if (!("cell" %in% names(e))) n_units[] <- nrow(x$data$units)
  ci_m <- if (is.null(x$ci_method)) "percentile" else x$ci_method
  ci_method <- sprintf("bootstrap %s (%s, B.used = %d)",
                       if (ci_m == "t") "t-inflated SD" else "percentile",
                       x$boot$context, x$boot$B.used)
  g_end <- if ("model_G_at_end" %in% names(e)) e$model_G_at_end
           else rep(NA_real_, nrow(e))
  remaining <- if ("model_remaining" %in% names(e)) e$model_remaining
               else rep(NA_real_, nrow(e))
  extrapolated <- if ("extrapolated" %in% names(e)) e$extrapolated
                  else rep(NA, nrow(e))
  flag <- vapply(seq_len(nrow(e)), function(i) {
    z <- e[i, ]
    .gf_flag_join(
      if (identical(z$estimand, "d") && isFALSE(z$identified) &&
          is.finite(g_end[i]) && g_end[i] >= 0.85)
        sprintf("d borderline identified (model G(t_end) = %.3f in [0.85, 0.90): near the threshold, crossing it by noise selects underestimates of d; read d next to P(t_end)", g_end[i])
      else if (identical(z$estimand, "d") && isFALSE(z$identified))
        "d not identified (model G(t_end) < 0.90: no final plateau); report P(t_end) -- germination by the last day, not capacity -- instead",
      if (isTRUE(extrapolated[i]))
        sprintf("%s extrapolated beyond the expressed fraction (model G(t_end) = %.3f)", z$estimand, g_end[i]),
      if (!is.finite(z$ci_lower))
        "no interval (bootstrap not run or fewer than 20 successful refits)")
  }, character(1))
  df <- data.frame(
    source = "tte", cell = cell, estimand = e$estimand,
    estimate = e$estimate, ci_lower = e$ci_lower, ci_upper = e$ci_upper,
    conf.level = ifelse(is.finite(e$ci_lower), x$conf.level, NA_real_),
    ci_method = ifelse(is.finite(e$ci_lower), ci_method, "none"),
    n_units = n_units, flag = flag,
    se_boot = e$se_boot, se_sandwich = e$se_sandwich,
    identified = e$identified,
    model_G_at_end = g_end, model_remaining = remaining,
    extrapolated = extrapolated,
    B.used = x$boot$B.used, B.failed = x$boot$B.failed,
    stringsAsFactors = FALSE)
  .gf_table_finish(
    .gf_table_filter(df, estimands), "germinaFlow_tte",
    notes = c(sprintf("Interval-censored %s time-to-event model with never-germinating fraction; denominator: %s; last inspection t = %g.",
                      x$dist, x$denominator, x$last_time),
              "d = germinable fraction (capacity), e = model median of the germinable fraction, b = uniformity/slope; T10/T25/T50/T75/T90 are quantiles of the germinable fraction (declared basis, quartiles included), P(t) is the absolute germinated proportion by t -- P(t_end) is germination by the last day, not capacity, and is not comparable across assays with different durations.",
              "The G(t_end) >= 0.90 guard is a population filter computed from the fitted model, not a per-assay certificate: near the threshold, approval correlates with underestimating d, and a misspecified tail can produce a false plateau it cannot detect (cross-check GF_tte_diag()).",
              sprintf("Bootstrap B = %d, B.used = %d, B.failed = %d (shown even when zero).", x$boot$B, x$boot$B.used, x$boot$B.failed),
              x$sandwich_note, x$warnings),
    extra_defs = c(se_boot = "bootstrap SD of the estimand",
                   se_sandwich = "cluster-robust sandwich SE (saturated cell model only; NA otherwise)",
                   identified = "for d: whether model G(t_end) >= 0.90 identifies it (NA for other estimands)",
                   model_G_at_end = "model fraction of the germinable population expressed by t_end, G(t_end) = P(t_end)/d",
                   model_remaining = "model still-to-germinate remainder d - P(t_end)",
                   extrapolated = "quantile beyond the expressed fraction (e.g. T90 when G(t_end) < 0.90, T50/e when < 0.50)",
                   B.used = "successful bootstrap refits",
                   B.failed = "failed/non-finite bootstrap refits (shown even when zero)"))
}

## ---- tte_diag ---------------------------------------------------------

#' @exportS3Method GF_table germinaFlow_tte_diag
GF_table.germinaFlow_tte_diag <- function(x, what = NULL,
                                          estimands = NULL, ...) {
  s <- x$summary
  pars <- c("final_frac", "turnbull_F_end", "turnbull_median",
            "aft_median", "aft_scale", "aft_P_end")
  rows <- do.call(rbind, lapply(seq_len(nrow(s)), function(i) {
    z <- s[i, ]
    do.call(rbind, lapply(pars, function(p)
      data.frame(source = "tte_diag", cell = as.character(z$cell),
                 estimand = p, estimate = z[[p]],
                 ci_lower = NA_real_, ci_upper = NA_real_,
                 conf.level = NA_real_, ci_method = "none",
                 n_units = z$n_units,
                 flag = .gf_flag_join(
                   "diagnostic only: no-cure AFT cannot estimate d; Turnbull pools units within cell",
                   if (!is.finite(z[[p]]))
                     "undefined for this cell (fit failed or median not reached)"),
                 stringsAsFactors = FALSE)))
  }))
  .gf_table_finish(.gf_table_filter(rows, estimands),
                   "germinaFlow_tte_diag", notes = x$caveat)
}

## ---- compare ----------------------------------------------------------

#' @exportS3Method GF_table germinaFlow_compare
GF_table.germinaFlow_compare <- function(x, what = NULL,
                                         estimands = NULL, ...) {
  what <- if (is.null(what)) "contrasts" else
    match.arg(what, c("contrasts", "estimands"))
  notes <- c(
    sprintf("Family: %d contrast(s) = %d pair(s) x %d estimand(s); adjustment: %s (%s).",
            x$family$n_contrasts, x$family$n_pairs,
            length(x$family$estimands), x$family$adjust,
            x$family$family_scope),
    paste0("Uncertainty source: ", x$source$description),
    paste0("Grouping letters: ", x$letters_status$summary,
           if (nzchar(x$letters_status$detail))
             paste0(" -- ", x$letters_status$detail)),
    x$warnings,
    if (nrow(x$excluded))
      paste0("Excluded contrast: ", x$excluded$estimand, " ",
             x$excluded$comparator, " vs ", x$excluded$reference,
             " -- ", x$excluded$reason))
  if (what == "estimands") {
    e <- x$estimands
    df <- data.frame(
      source = "compare", cell = e$label, estimand = e$estimand,
      estimate = e$estimate, ci_lower = e$ci_lower,
      ci_upper = e$ci_upper,
      conf.level = ifelse(is.finite(e$ci_lower), x$family$conf.level,
                          NA_real_),
      ci_method = ifelse(is.finite(e$ci_lower),
                         sprintf("bootstrap (%s, %s)", e$context, e$source),
                         "none"),
      n_units = NA_integer_,
      flag = ifelse(e$estimand == "d" & !is.na(e$d_identified) &
                      !e$d_identified,
                    "d not identified in this cell (no final plateau)", ""),
      scale = e$scale, B.used = e$B.used,
      B.failed = if ("B.failed" %in% names(e)) e$B.failed
                 else x$source$B.failed,
      stringsAsFactors = FALSE)
    return(.gf_table_finish(
      .gf_table_filter(df, estimands), "germinaFlow_compare",
      notes = notes,
      extra_defs = c(scale = "inference scale of the estimand (logit/log/identity)",
                     B.used = "bootstrap replicates behind the interval",
                     B.failed = "failed/non-finite bootstrap replicates (shown even when zero)")))
  }
  z <- x$contrasts
  flag <- vapply(seq_len(nrow(z)), function(i) {
    r <- z[i, ]
    .gf_flag_join(
      if (isFALSE(r$d_identified_reference) ||
          isFALSE(r$d_identified_comparator))
        "d not identified in at least one cell of this contrast",
      if (is.finite(r$primary_ci_lower) &&
          r$primary_ci_lower == r$primary_ci_upper)
        "degenerate zero-width interval; not precision",
      if (r$n_clipped > 0)
        sprintf("%d bootstrap replicate(s) hit the half-seed guard on the inference scale",
                r$n_clipped))
  }, character(1))
  df <- data.frame(
    source = "compare", cell = z$contrast, estimand = z$estimand,
    estimate = z$primary, ci_lower = z$primary_ci_lower,
    ci_upper = z$primary_ci_upper, conf.level = z$ci_level,
    ci_method = z$ci_type, n_units = NA_integer_, flag = flag,
    primary_type = z$primary_type,
    reference = z$reference, comparator = z$comparator,
    estimate_reference = z$estimate_reference,
    estimate_comparator = z$estimate_comparator,
    difference = z$difference,
    difference_ci_lower = z$difference_ci_lower,
    difference_ci_upper = z$difference_ci_upper,
    scale = z$scale, p_value = z$p_value, p_adjusted = z$p_adjusted,
    adjust = z$adjust, family_size = z$family_size,
    B.used = z$B.used,
    B.failed = if ("B.failed" %in% names(z)) z$B.failed
               else x$source$B.failed,
    stringsAsFactors = FALSE)
  if (nrow(x$excluded)) {
    ex <- data.frame(
      source = "compare",
      cell = paste(x$excluded$comparator, "vs", x$excluded$reference),
      estimand = x$excluded$estimand, estimate = NA_real_,
      ci_lower = NA_real_, ci_upper = NA_real_, conf.level = NA_real_,
      ci_method = "none", n_units = NA_integer_,
      flag = paste0("excluded by the identifiability guard: ",
                    x$excluded$reason),
      primary_type = NA_character_, reference = x$excluded$reference,
      comparator = x$excluded$comparator,
      estimate_reference = NA_real_, estimate_comparator = NA_real_,
      difference = NA_real_, difference_ci_lower = NA_real_,
      difference_ci_upper = NA_real_, scale = NA_character_,
      p_value = NA_real_, p_adjusted = NA_real_,
      adjust = x$family$adjust, family_size = NA_integer_,
      B.used = NA_integer_, B.failed = NA_integer_,
      stringsAsFactors = FALSE)
    df <- rbind(df, ex)
  }
  .gf_table_finish(
    .gf_table_filter(df, estimands), "germinaFlow_compare",
    notes = notes,
    extra_defs = c(
      primary_type = "odds_ratio (logit scale), ratio (log scale) or difference (identity); reference line 1 for ratios, 0 for differences",
      reference = "reference cell of the contrast",
      comparator = "comparator cell (contrast reads comparator vs reference)",
      estimate_reference = "estimand estimate in the reference cell",
      estimate_comparator = "estimand estimate in the comparator cell",
      difference = "natural-scale difference comparator - reference",
      difference_ci_lower = "lower limit for the natural-scale difference",
      difference_ci_upper = "upper limit for the natural-scale difference",
      scale = "inference scale (logit/log/identity)",
      p_value = "bootstrap two-sided p-value (never exactly 0)",
      p_adjusted = "p-value adjusted over the declared family",
      adjust = "multiplicity adjustment method",
      family_size = "number of contrasts in the adjustment family",
      B.used = "bootstrap replicates behind the contrast",
      B.failed = "failed/non-finite bootstrap replicates (shown even when zero; NA for excluded contrasts)"))
}

## ---- bootstrap --------------------------------------------------------

#' @exportS3Method GF_table germinaFlow_bootstrap
GF_table.germinaFlow_bootstrap <- function(x, what = NULL,
                                           estimands = NULL, ...) {
  s <- x$summary
  ident_col <- if ("identified" %in% names(s)) s$identified
               else rep(NA, nrow(s))
  g_col <- if ("model_G_at_end" %in% names(s)) s$model_G_at_end
           else rep(NA_real_, nrow(s))
  rem_col <- if ("model_remaining" %in% names(s)) s$model_remaining
             else rep(NA_real_, nrow(s))
  ext_col <- if ("extrapolated" %in% names(s)) s$extrapolated
             else rep(NA, nrow(s))
  df <- data.frame(
    source = "bootstrap", cell = s$label, estimand = s$estimand,
    estimate = s$estimate, ci_lower = s$ci_lower, ci_upper = s$ci_upper,
    conf.level = ifelse(is.finite(s$ci_lower), x$conf.level, NA_real_),
    ci_method = ifelse(is.finite(s$ci_lower),
                       .gf_ci_label(x$method, x$context), "none"),
    n_units = NA_integer_,
    flag = vapply(seq_len(nrow(s)), function(i) .gf_flag_join(
      if (!x$inferential)
        "NOT inferential: diagnostic/null distribution only",
      if (identical(s$estimand[i], "d") && isFALSE(ident_col[i]))
        "d not identified (model G(t_end) < 0.90); report P(t_end) -- germination by the last day, not capacity -- instead",
      if (isTRUE(ext_col[i]))
        sprintf("%s extrapolated beyond the expressed fraction (model G(t_end) = %.3f)", s$estimand[i], g_col[i])),
      character(1)),
    scale = s$scale, se_boot = s$se_boot, bias_boot = s$bias_boot,
    identified = ident_col, model_G_at_end = g_col,
    model_remaining = rem_col, extrapolated = ext_col,
    B.used = s$B.used, B.failed = s$B.failed,
    stringsAsFactors = FALSE)
  .gf_table_finish(
    .gf_table_filter(df, estimands), "germinaFlow_bootstrap",
    notes = c(sprintf("Context: %s; resampling unit: %s.",
                      x$context, x$context_definition$resampling_unit),
              paste0("Measures: ", x$context_definition$measures),
              paste0("Does not measure: ",
                     x$context_definition$does_not_measure),
              sprintf("B = %d, B.used = %d, B.failed = %d, seed = %s.",
                      x$B, x$B.used, x$B.failed,
                      if (is.null(x$seed)) "NULL" else x$seed),
              x$warnings),
    extra_defs = c(scale = "inference scale (logit/log/identity)",
                   se_boot = "bootstrap SD on the natural scale",
                   bias_boot = "bootstrap bias (mean of replicates - estimate)",
                   identified = "for d from a GF_tte() source: whether model G(t_end) >= 0.90 identifies it",
                   model_G_at_end = "model G(t_end) of the source GF_tte() profile (NA for indices/vigor)",
                   model_remaining = "model d - P(t_end) of the source profile",
                   extrapolated = "quantile beyond the expressed fraction",
                   B.used = "successful bootstrap replicates",
                   B.failed = "failed bootstrap replicates"))
}

## ---- hydrothermal -----------------------------------------------------

#' @exportS3Method GF_table germinaFlow_hydrothermal
GF_table.germinaFlow_hydrothermal <- function(x, what = NULL,
                                              estimands = NULL, ...) {
  what <- if (is.null(what)) "parameters" else
    match.arg(what, c("parameters", "environment"))
  notes <- c(
    sprintf("Model: %s (engine drcSeedGerm::%s via drcte::drmte, partial interval counts); denominator: %s.",
            x$model, x$engine, x$denominator),
    sprintf("Intervals: %s bootstrap resampling %s (B.used = %d, B.failed = %d).",
            x$ci_method, x$boot$context, x$boot$B.used, x$boot$B.failed),
    "Psib in shifted-exponential models is the threshold where plateau and median rate reach zero, not Psib50; derived Psib50/Tc50 carry their own intervals.",
    x$warnings)
  if (what == "environment") {
    env <- x$environment
    cell <- ifelse(is.na(env$psi), sprintf("T=%g", env$temp),
            ifelse(is.na(env$temp), sprintf("psi=%g", env$psi),
                   sprintf("psi=%g, T=%g", env$psi, env$temp)))
    mk <- function(estimand, estimate, flag)
      data.frame(source = "hydrothermal", cell = cell,
                 estimand = estimand, estimate = estimate,
                 ci_lower = NA_real_, ci_upper = NA_real_,
                 conf.level = NA_real_, ci_method = "none",
                 n_units = env$n_units, flag = flag,
                 psi = env$psi, temp = env$temp,
                 observed_t50 = env$observed_t50,
                 stringsAsFactors = FALSE)
    df <- rbind(
      mk("observed_final", env$observed_final,
         ifelse(env$observed_final == 0,
                "no germination observed in this environment", "")),
      mk("model_final", env$model_final,
         ifelse(abs(env$residual) > 0.1,
                sprintf("large final-germination residual (%+.3f)",
                        env$residual), "")))
    return(.gf_table_finish(
      .gf_table_filter(df, estimands), "germinaFlow_hydrothermal",
      notes = notes,
      extra_defs = c(psi = "water potential of the environment (declared psi unit)",
                     temp = "temperature of the environment (declared temp unit)",
                     observed_t50 = "observed interpolated median time in this environment")))
  }
  p <- x$parameters
  df <- data.frame(
    source = "hydrothermal", cell = "(assay)", estimand = p$parameter,
    estimate = p$estimate, ci_lower = p$ci_lower, ci_upper = p$ci_upper,
    conf.level = ifelse(is.finite(p$ci_lower), x$conf.level, NA_real_),
    ci_method = ifelse(is.finite(p$ci_lower),
                       .gf_ci_label(x$ci_method, x$boot$context), "none"),
    n_units = x$diagnostics$n_units,
    flag = vapply(seq_len(nrow(p)), function(i) .gf_flag_join(
      if (isTRUE(p$at_bound[i]))
        "parameter on a declared bound: not identified at the bound",
      if (!isTRUE(p$identified[i]) && !isTRUE(p$at_bound[i]))
        "not identified (outside declared bounds)",
      if (isTRUE(p$derived[i])) "derived estimand (own bootstrap interval)",
      if (!is.finite(p$ci_lower[i])) "no interval in the object (bootstrap not run or too few successful refits)"),
      character(1)),
    label = p$label, unit = p$unit, meaning = p$meaning,
    scale = p$scale, derived = p$derived, at_bound = p$at_bound,
    identified = p$identified, se_boot = p$se_boot, B.used = p$B.used,
    stringsAsFactors = FALSE)
  .gf_table_finish(
    .gf_table_filter(df, estimands), "germinaFlow_hydrothermal",
    notes = notes,
    extra_defs = c(label = "parameter label", unit = "declared unit",
                   meaning = "physiological meaning of the parameter",
                   scale = "inference scale used for the interval",
                   derived = "derived from fitted parameters (e.g. Psib50, Tc50)",
                   at_bound = "estimate on a declared physiological bound",
                   identified = "identified (not on/outside a bound)",
                   se_boot = "bootstrap SD", B.used = "successful bootstrap refits"))
}

## ---- vigor ------------------------------------------------------------

#' @exportS3Method GF_table germinaFlow_vigor
GF_table.germinaFlow_vigor <- function(x, what = NULL, estimands = NULL,
                                       ...) {
  what <- if (is.null(what)) "summary" else
    match.arg(what, c("summary", "joint", "correlations"))
  notes <- c(
    sprintf("Seedling lengths in %s aggregated to the experimental unit (seedlings are not replicates); intervals: %s bootstrap (%s).",
            x$length_unit, x$ci_method, x$context),
    x$warnings)
  if (what == "correlations") {
    if (is.null(x$correlations))
      stop("This vigor object has no trait correlations: supply the ",
           "germination `data` object to GF_vigor() so capacity, speed ",
           "and vigor can be joined per unit.", call. = FALSE)
    z <- x$correlations
    df <- data.frame(
      source = "vigor",
      cell = paste0(z$trait_1, " x ", z$trait_2, " (", z$scope, ")"),
      estimand = "correlation", estimate = z$correlation,
      ci_lower = z$ci_lower, ci_upper = z$ci_upper,
      conf.level = ifelse(is.finite(z$ci_lower), 0.95, NA_real_),
      ci_method = ifelse(is.finite(z$ci_lower),
                         "Fisher z, between experimental units", "none"),
      n_units = z$n_units,
      flag = ifelse(is.finite(z$correlation), "",
                    "undefined (too few units or zero variance)"),
      trait_1 = z$trait_1, trait_2 = z$trait_2, scope = z$scope,
      stringsAsFactors = FALSE)
    return(.gf_table_finish(
      .gf_table_filter(df, estimands), "germinaFlow_vigor",
      notes = notes,
      extra_defs = c(trait_1 = "first trait", trait_2 = "second trait",
                     scope = "pooled across cells or cell-centred")))
  }
  if (what == "joint") {
    if (is.null(x$joint))
      stop("This vigor object has no joint table: supply the ",
           "germination `data` object (and optionally `tte`/`indices`) ",
           "to GF_vigor().", call. = FALSE)
    j <- x$joint
    pairs <- list(
      c("capacity_d", "capacity_d_ci_lower", "capacity_d_ci_upper"),
      c("speed_e_T50", NA, NA), c("uniformity_b", NA, NA),
      c("P_t_end", NA, NA),
      c("germinability_pct", "germinability_ci_lower",
        "germinability_ci_upper"),
      c("mean_germ_time", NA, NA), c("maguire_gsi", NA, NA),
      c("synchrony", NA, NA),
      c("mean_total", "mean_total_ci_lower", "mean_total_ci_upper"),
      c("growth_index", "growth_index_ci_lower", "growth_index_ci_upper"),
      c("uniformity_1", "uniformity_1_ci_lower", "uniformity_1_ci_upper"),
      c("vigor_index", "vigor_index_ci_lower", "vigor_index_ci_upper"))
    rows <- do.call(rbind, lapply(pairs, function(pr) {
      if (!pr[1L] %in% names(j)) return(NULL)
      lo <- if (!is.na(pr[2L]) && pr[2L] %in% names(j)) j[[pr[2L]]]
            else rep(NA_real_, nrow(j))
      hi <- if (!is.na(pr[3L]) && pr[3L] %in% names(j)) j[[pr[3L]]]
            else rep(NA_real_, nrow(j))
      data.frame(source = "vigor", cell = j$cell, estimand = pr[1L],
                 estimate = j[[pr[1L]]], ci_lower = lo, ci_upper = hi,
                 conf.level = ifelse(
                   is.finite(lo) & pr[1L] %in% c("mean_total",
                     "growth_index", "uniformity_1", "vigor_index"),
                   x$conf.level, NA_real_),
                 ci_method = ifelse(!is.finite(lo),
                   "none (point estimate joined from germination object)",
                   ifelse(pr[1L] %in% c("mean_total", "growth_index",
                                        "uniformity_1", "vigor_index"),
                     sprintf("%s bootstrap (%s)", x$ci_method,
                             x$context),
                     "joined from the germination object (see its GF_table())")),
                 n_units = j$n_units,
                 flag = ifelse(j$n_units_vigor < j$n_units,
                   sprintf("vigor measured in %d of %d units",
                           j$n_units_vigor, j$n_units), ""),
                 n_units_vigor = j$n_units_vigor,
                 stringsAsFactors = FALSE)
    }))
    return(.gf_table_finish(
      .gf_table_filter(rows, estimands), "germinaFlow_vigor",
      notes = notes,
      extra_defs = c(n_units_vigor = "units with measured seedlings")))
  }
  s <- x$summary
  flag <- vapply(seq_len(nrow(s)), function(i) {
    z <- s[i, ]
    reasons <- x$undefined$reason[x$undefined$index == z$index &
      x$undefined$unit_id %in%
        x$by_unit$unit_id[x$by_unit$cell == z$cell]]
    .gf_flag_join(
      if (is.na(z$mean))
        paste0("undefined in every unit",
               if (length(reasons))
                 paste0(" (", paste(unique(reasons), collapse = "; "), ")")),
      if (!is.na(z$mean) && z$n_defined < z$n_units)
        sprintf("defined in %d of %d units", z$n_defined, z$n_units),
      if (is.finite(z$ci_lower) && z$ci_lower == z$ci_upper)
        "degenerate zero-width interval: every defined unit has the same value; not precision")
  }, character(1))
  df <- data.frame(
    source = "vigor", cell = s$cell, estimand = s$index,
    estimate = s$mean, ci_lower = s$ci_lower, ci_upper = s$ci_upper,
    conf.level = ifelse(is.finite(s$ci_lower), s$conf.level, NA_real_),
    ci_method = ifelse(is.finite(s$ci_lower),
                       sprintf("%s bootstrap (%s)", s$ci_method, s$context),
                       "none"),
    n_units = s$n_units, flag = flag,
    label = x$definitions$label[match(s$index, x$definitions$index)],
    unit = x$definitions$unit[match(s$index, x$definitions$index)],
    sd = s$sd, n_defined = s$n_defined, B.used = s$B.used,
    B.failed = s$B.failed, stringsAsFactors = FALSE)
  .gf_table_finish(
    .gf_table_filter(df, estimands), "germinaFlow_vigor", notes = notes,
    extra_defs = c(label = "vigor index label (see $definitions)",
                   unit = "unit of the index",
                   sd = "between-unit SD", n_defined = "units with defined index",
                   B.used = "successful bootstrap resamples",
                   B.failed = "failed bootstrap resamples"))
}

## ---- power ------------------------------------------------------------

#' @exportS3Method GF_table germinaFlow_power
GF_table.germinaFlow_power <- function(x, what = NULL, estimands = NULL,
                                       ...) {
  z <- x$table
  rec <- x$recommendation
  is_rec <- !is.na(rec$units_per_cell) &
    z$units_per_cell == rec$units_per_cell &
    z$seeds_per_unit == rec$seeds_per_unit &
    z$duration == rec$duration
  df <- data.frame(
    source = "power",
    cell = sprintf("%d units x %d seeds, t_end = %g",
                   z$units_per_cell, z$seeds_per_unit, z$duration),
    estimand = if (x$decision$criterion == "power") "power"
               else "precision_success_rate",
    estimate = z$power, ci_lower = z$mc_lower, ci_upper = z$mc_upper,
    conf.level = x$decision$conf.level,
    ci_method = "Monte Carlo (Clopper-Pearson)",
    n_units = z$units_per_cell,
    flag = vapply(seq_len(nrow(z)), function(i) .gf_flag_join(
      if (z$n_failed[i] > 0)
        sprintf("%d/%d replicates failed and count as non-rejections (declared rule); conditional power %.3f",
                z$n_failed[i], z$NREP[i], z$power_conditional[i]),
      if (is_rec[i]) "recommended scenario (smallest reaching the target)"),
      character(1)),
    seeds_per_unit = z$seeds_per_unit, duration = z$duration,
    n_inspections = z$n_inspections, NREP = z$NREP,
    n_success = z$n_success, n_failed = z$n_failed,
    n_retries = if ("n_retries" %in% names(z)) z$n_retries
                else NA_integer_,
    n_reject = z$n_reject, power_conditional = z$power_conditional,
    mean_estimate = z$mean_estimate, mean_halfwidth = z$mean_halfwidth,
    recommended = is_rec, stringsAsFactors = FALSE)
  .gf_table_finish(
    .gf_table_filter(df, estimands), "germinaFlow_power",
    notes = c(
      sprintf("Decision: %s on estimand %s at alpha = %g; criterion: %s (target %.2f).",
              x$decision$method, x$decision$estimand, x$decision$alpha,
              x$decision$criterion, x$decision$target_power),
      x$decision$failure_rule,
      paste0("Recommendation: ", rec$note),
      sprintf("Truth source: %s; seed = %s; total engine fits implied: %d.",
              x$truth$source,
              if (is.null(x$seed)) "NULL" else x$seed,
              x$cost$total_fits_implied),
      x$warnings),
    extra_defs = c(
      seeds_per_unit = "seeds per experimental unit in the scenario",
      duration = "assay duration (last inspection time) in the scenario",
      n_inspections = "inspection times up to duration",
      NREP = "simulated replicates per scenario",
      n_success = "replicates with a successful fit/decision",
      n_failed = "failed replicates (counted as non-rejections)",
      n_retries = "multi-start retry attempts in inner time-to-event refits",
      n_reject = "replicates rejecting / meeting the criterion",
      power_conditional = "power among successful replicates only",
      mean_estimate = "mean contrast estimate over successful replicates",
      mean_halfwidth = "mean interval half-width over successful replicates",
      recommended = "smallest scenario reaching the target"))
}

## ---- editorial (journal) rendering: canonical spec + engines ------
## Numbers are copied from the canonical data frame, never recomputed.
## style="journal" targets Q1 (target-journal quartile) manuscripts:
## booktabs rules, estimate [CI] in one column, footnotes declaring
## interval method, replication, flags and interpretation.

.gf_fmt_num <- function(z, digits) {
  ifelse(is.finite(z), formatC(z, format = "f", digits = digits),
         NA_character_)
}

.gf_table_spec <- function(df, style = "journal", digits = 3L,
                           caption = NULL) {
  stopifnot(is.data.frame(df))
  est <- .gf_fmt_num(df$estimate, digits)
  lo <- .gf_fmt_num(df$ci_lower, digits)
  hi <- .gf_fmt_num(df$ci_upper, digits)
  ci <- ifelse(is.na(lo) | is.na(hi), est,
               sprintf("%s [%s, %s]", est, lo, hi))
  ci[is.na(est)] <- NA_character_
  out <- data.frame(Cell = df$cell, Estimand = df$estimand,
                    `Estimate [CI]` = ci, n = df$n_units,
                    Flag = ifelse(is.na(df$flag), "", df$flag),
                    check.names = FALSE, stringsAsFactors = FALSE)
  methods <- unique(df$ci_method[!is.na(df$ci_method) &
                                   df$ci_method != "none"])
  notes <- attr(df, "notes")
  foot <- c(
    if (length(methods)) paste0("Interval: ",
                                 paste(methods, collapse = "; "), "."),
    "n = experimental units (never seeds within a unit).",
    "NA = undefined estimand; reason in Flag, never a disguised zero.",
    notes)
  interp <- paste0(
    "Read each row as the cell estimate with its between-unit ",
    "uncertainty; flagged rows (identifiability, undefined, ",
    "excluded) must not be compared as if unflagged. ",
    "t25/T50/t75 rows give capacity-speed timing on their declared ",
    "basis (see notes).")
  structure(list(data = out, caption = caption, footnotes = foot,
                 interpretation = interp, style = style,
                 canonical = df),
            class = "germinaFlow_table_spec")
}

.gf_render_table <- function(df, engine, style, digits, caption) {
  spec <- .gf_table_spec(df, style, digits, caption)
  if (engine == "data.frame") return(df)
  pkg <- engine
  if (!requireNamespace(pkg, quietly = TRUE)) {
    warning("Package '", pkg, "' is not installed; returning the ",
            "canonical data.frame. Install it with ",
            "install.packages('", pkg, "') for engine = \"", pkg,
            "\".", call. = FALSE)
    return(df)
  }
  d <- spec$data
  d[is.na(d)] <- ""
  foot <- paste(c(spec$footnotes, spec$interpretation),
                collapse = " ")
  if (engine == "tinytable") {
    tt <- tinytable::tt(d, caption = caption, notes = foot)
    tt <- tinytable::style_tt(tt, i = 0, bold = TRUE)
    ## booktabs rules: top, header, bottom
    tt <- tinytable::style_tt(tt, i = 0, line = "t", line_width = 0.08)
    tt <- tinytable::style_tt(tt, i = 0, line = "b", line_width = 0.05)
    tt <- tinytable::style_tt(tt, i = nrow(d), line = "b",
                              line_width = 0.08)
    attr(tt, "gf_spec") <- spec
    return(tt)
  }
  if (engine == "flextable") {
    ft <- flextable::flextable(d)
    ft <- flextable::theme_booktabs(ft)
    ft <- flextable::bold(ft, part = "header")
    if (!is.null(caption))
      ft <- flextable::set_caption(ft, caption)
    ft <- flextable::add_footer_lines(ft, foot)
    attr(ft, "gf_spec") <- spec
    return(ft)
  }
  if (engine == "gt") {
    g <- gt::gt(d)
    if (!is.null(caption)) g <- gt::tab_header(g, title = caption)
    g <- gt::tab_footnote(g, footnote = foot)
    g <- gt::tab_options(g, table.border.top.style = "solid",
                         table.border.bottom.style = "solid",
                         column_labels.border.bottom.style = "solid")
    attr(g, "gf_spec") <- spec
    return(g)
  }
  df
}
