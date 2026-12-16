#' Pre-flight diagnostic of a germination assay
#'
#' Diagnoses, before any model is fitted, whether a germination assay can
#' answer the questions usually asked of it: how much germinated, how
#' much is right-censored, whether a final plateau identifies the
#' never-germinating fraction, whether units sit at the 0\%/100\%
#' boundaries that break identifiability, whether design cells have
#' enough experimental units for bootstrap or cluster-robust (sandwich)
#' uncertainty, whether inspection intervals are irregular, and whether
#' the assay duration is confounded with censoring. The result carries
#' structured flags (not only text) so analyses and tests can react to
#' them programmatically, plus a recorded model recommendation.
#'
#' @details
#' \strong{Plateau (operational definition).} A unit has a final plateau
#' when its last \code{plateau_k} inspections (default 2) recorded no new
#' germinations. The assay-level plateau flag requires at least 80\% of
#' units plateaued \emph{and} no new germinations in any unit at the
#' last inspection. Without a plateau, the germinable fraction \eqn{d}
#' and germination speed are confounded: a low final percentage may mean
#' few germinable seeds or simply an assay that ended too early, and
#' classical indices alone cannot separate the two.
#'
#' \strong{Replication warnings.} A design cell with fewer than 2 units
#' cannot be bootstrapped at all; fewer than 5 units makes percentile
#' bootstrap intervals fragile; and the cluster-robust sandwich variance
#' used by time-to-event engines is known to be anticonservative with
#' few clusters (the usual 4 replicates per treatment included), so
#' cells below 10 units are flagged for sandwich use. These are
#' warnings with recorded reasons, not prohibitions.
#'
#' \strong{Recommendation.} If unit-level water-potential and/or
#' temperature covariates (columns named \code{psi},
#' \code{water_potential}, \code{temp} or \code{temperature}) vary
#' across units, hydrothermal-time modelling is recommended. Otherwise,
#' if the plateau is absent or mean censoring exceeds 20\%, a
#' time-to-event model with interval censoring and a
#' never-germinating fraction is recommended over indices alone. If the
#' plateau is present and censoring is low, classical indices with
#' between-unit intervals ([GF_indices()]) are defensible as the primary
#' summary. The recommendation and its reason are stored in the object.
#'
#' @param x A \code{germinaFlow_data} object from [GF_data()].
#' @param plateau_k Number of final inspections with zero new
#'   germinations required for a unit to count as plateaued.
#'
#' @return An object of class \code{germinaFlow_preflight}: a list with
#'   \code{by_unit} (per-unit diagnostics), \code{by_cell} (units per
#'   design cell), \code{flags} (data frame with \code{flag},
#'   \code{severity}, \code{scope}, \code{detail}), \code{summary}
#'   (named list of assay-level quantities and logical flags) and
#'   \code{recommendation} (list with \code{model} and \code{reason}).
#'
#' @references
#' Onofri, A., Gresta, F. & Tei, F. (2010). A new method for the analysis
#' of germination and emergence data of weed species. \emph{Weed
#' Research} 50(3): 187--198. \doi{10.1111/j.1365-3180.2010.00776.x}
#'
#' McNair, J. N., Sunkara, A. & Frobish, D. (2012). How to analyse seed
#' germination data using statistical time-to-event analysis.
#' \emph{Seed Science Research} 22(2): 77--95.
#' \doi{10.1017/S0960258511000547}
#'
#' @examples
#' ## ---- Example 1 (ecological / dormancy): high never-germinating
#' ## fraction in the control; check plateau and censoring.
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
#' pf_eco <- GF_preflight(gf_eco)
#' pf_eco
#' pf_eco$flags
#'
#' ## ---- Example 2 (agronomic): lots x treatment factorial in blocks;
#' ## replication per cell is what limits bootstrap/sandwich uncertainty.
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
#' pf_agro <- GF_preflight(GF_data(agro, design = ~ block + lot * treatment))
#' pf_agro
#' pf_agro$by_cell
#'
#' ## ---- Example 3 (diagnostic, known truth): assay stopped too early.
#' ## Truth: d = 0.90, median 7 d in both treatments, but inspections end
#' ## at day 6 -- no plateau, heavy censoring, d confounded with speed.
#' set.seed(11)
#' short <- do.call(rbind, lapply(c("A", "B"), function(tr)
#'   do.call(rbind, lapply(1:6, function(u) {
#'     g <- rbinom(1, 50, 0.90)
#'     tt <- ceiling(rlnorm(g, log(7), 0.35))
#'     data.frame(unit_id = paste(tr, u, sep = "-"), treatment = tr,
#'                time = 1:6, count = tabulate(tt[tt <= 6], nbins = 6),
#'                n_seeds = 50)
#'   }))))
#' pf_short <- GF_preflight(GF_data(short, design = ~ treatment))
#' pf_short
#' pf_short$recommendation
#'
#' @export
GF_preflight <- function(x, plateau_k = 2L) {
  .gf_assert_data(x, "GF_preflight")
  if (length(plateau_k) != 1L || is.na(plateau_k) || plateau_k < 1)
    stop("`plateau_k` must be a single positive integer.", call. = FALSE)
  units <- x$units; intervals <- x$intervals
  treatment <- x$design$treatment

  finite <- intervals[is.finite(intervals$t_end), , drop = FALSE]
  by_unit <- do.call(rbind, lapply(split(finite, finite$unit_id), function(z) {
    z <- z[order(z$t_end), , drop = FALSE]
    u <- units[units$unit_id == z$unit_id[1L], , drop = FALSE]
    k <- min(as.integer(plateau_k), nrow(z))
    trailing_zero <- 0L
    for (v in rev(z$count)) {
      if (v == 0) trailing_zero <- trailing_zero + 1L else break
    }
    gaps <- diff(c(0, z$t_end))
    data.frame(
      unit_id = z$unit_id[1L], cell = u$cell,
      n_inspections = nrow(z), last_time = max(z$t_end),
      final_frac = u$n_germinated / u$denominator_n,
      censored_frac = u$n_censored / u$denominator_n,
      removed_frac = u$n_removed / u$denominator_n,
      first_frac = z$count[1L] / u$denominator_n,
      zero_at_first = z$count[1L] == 0,
      complete_at_first = z$count[1L] >= u$denominator_n,
      none_ever = u$n_germinated == 0,
      complete_final = u$n_censored == 0 && u$n_removed == 0,
      trailing_zero_inspections = trailing_zero,
      plateau = trailing_zero >= k && nrow(z) >= plateau_k,
      irregular_gaps = length(unique(round(gaps, 10))) > 1L,
      stringsAsFactors = FALSE)
  }))
  rownames(by_unit) <- NULL
  by_unit <- by_unit[match(units$unit_id, by_unit$unit_id), , drop = FALSE]

  by_cell <- do.call(rbind, lapply(split(units, units$cell), function(z) {
    row <- z[1L, treatment, drop = FALSE]
    row$cell <- z$cell[1L]
    row$n_units <- nrow(z)
    row$mean_final_frac <- mean(z$n_germinated / z$denominator_n)
    row$mean_censored_frac <- mean(z$n_censored / z$denominator_n)
    row
  }))
  rownames(by_cell) <- NULL

  times_by_unit <- split(finite$t_end, finite$unit_id)
  same_schedule <- length(unique(lapply(times_by_unit,
                                        function(v) paste(v, collapse = ",")))) == 1L
  last_time <- max(finite$t_end)
  events_at_last <- sum(finite$count[finite$t_end == last_time])
  plateau_share <- mean(by_unit$plateau)
  assay_plateau <- plateau_share >= 0.8 && events_at_last == 0
  mean_censored <- mean(by_unit$censored_frac)
  min_cell_n <- min(by_cell$n_units)

  flags <- list()
  add_flag <- function(flag, severity, scope, detail)
    flags[[length(flags) + 1L]] <<- data.frame(
      flag = flag, severity = severity, scope = scope, detail = detail,
      stringsAsFactors = FALSE)

  if (!assay_plateau)
    add_flag("no_final_plateau", "warning", "assay",
             sprintf(paste0("Only %.0f%% of units have zero new germinations ",
                            "in the last %d inspection(s) and %d seed(s) ",
                            "germinated at the last inspection (t = %g): the ",
                            "germinable fraction d is confounded with speed."),
                     100 * plateau_share, plateau_k, events_at_last, last_time))
  if (any(by_unit$complete_at_first))
    add_flag("complete_at_first_inspection", "warning", "unit",
             sprintf("%d unit(s) reached 100%% of the denominator already at the first inspection: speed parameters are not identifiable within those units.",
                     sum(by_unit$complete_at_first)))
  if (any(by_unit$zero_at_first))
    add_flag("zero_at_first_inspection", "info", "unit",
             sprintf("%d unit(s) had 0%% germination at the first inspection.",
                     sum(by_unit$zero_at_first)))
  if (any(by_unit$none_ever))
    add_flag("no_germination_ever", "warning", "unit",
             sprintf("%d unit(s) never germinated: time-based indices are undefined (NA) for them.",
                     sum(by_unit$none_ever)))
  if (min_cell_n < 2L)
    add_flag("cell_below_2_units", "error", "cell",
             sprintf("Smallest design cell has %d unit(s): between-unit bootstrap is impossible there.", min_cell_n))
  if (min_cell_n < 5L)
    add_flag("few_units_bootstrap", "warning", "cell",
             sprintf("Smallest design cell has %d unit(s) (< 5): percentile bootstrap intervals will be fragile; report them with that caveat.", min_cell_n))
  if (min_cell_n < 10L)
    add_flag("few_units_sandwich", "info", "cell",
             sprintf("Smallest design cell has %d unit(s) (< 10): cluster-robust sandwich standard errors are anticonservative with so few clusters; prefer unit bootstrap.", min_cell_n))
  if (!same_schedule || any(by_unit$irregular_gaps))
    add_flag("irregular_inspection_intervals", "info", "assay",
             "Inspection intervals are irregular (unequal gaps and/or different schedules across units); interval-censored models handle this, index formulas use actual times.")
  if (mean_censored > 0.2)
    add_flag("high_censoring", "warning", "assay",
             sprintf("Mean right-censored fraction is %.1f%% of the denominator at t = %g.", 100 * mean_censored, last_time))
  if (any(by_unit$removed_frac > 0))
    add_flag("removals_present", "info", "assay",
             sprintf("%d seed(s) were removed during the assay; they leave the risk set at removal (see ?GF_data).", sum(units$n_removed)))
  for (f in treatment)
    if (nlevels(units[[f]]) < 2L)
      add_flag("single_level_treatment", "warning", "design",
               sprintf("Treatment factor `%s` has a single level; no treatment comparison is possible.", f))

  flags_df <- if (length(flags)) do.call(rbind, flags) else
    data.frame(flag = character(), severity = character(),
               scope = character(), detail = character(),
               stringsAsFactors = FALSE)
  rownames(flags_df) <- NULL

  hydro_cols <- intersect(c("psi", "water_potential", "temp", "temperature"),
                          names(units))
  hydro_vary <- any(vapply(hydro_cols, function(cc)
    is.numeric(units[[cc]]) && length(unique(units[[cc]])) > 1L, logical(1)))
  recommendation <- if (hydro_vary) {
    list(model = "hydrothermal_time",
         reason = sprintf("Unit-level covariate(s) %s vary across units: a hydro/thermal/hydrothermal-time model uses that structure; indices alone would discard it.",
                          paste(hydro_cols, collapse = ", ")))
  } else if (!assay_plateau || mean_censored > 0.2) {
    list(model = "time_to_event",
         reason = sprintf("Plateau %s and mean censoring %.1f%%: final percentage confounds the germinable fraction with speed; use an interval-censored time-to-event model with a never-germinating fraction (later phase), with indices as description only.",
                          if (assay_plateau) "present" else "absent",
                          100 * mean_censored))
  } else {
    list(model = "indices",
         reason = sprintf("Final plateau present and mean censoring low (%.1f%%): classical indices with between-unit intervals (GF_indices()) are defensible as the primary summary.",
                          100 * mean_censored))
  }

  structure(
    list(by_unit = by_unit, by_cell = by_cell, flags = flags_df,
         summary = list(
           n_units = nrow(units), n_cells = nrow(by_cell),
           min_units_per_cell = min_cell_n,
           last_time = last_time,
           mean_final_frac = mean(by_unit$final_frac),
           mean_censored_frac = mean_censored,
           plateau_share = plateau_share,
           assay_plateau = assay_plateau,
           events_at_last_inspection = events_at_last,
           same_schedule = same_schedule,
           any_irregular_gaps = any(by_unit$irregular_gaps),
           n_complete_at_first = sum(by_unit$complete_at_first),
           n_zero_at_first = sum(by_unit$zero_at_first),
           n_none_ever = sum(by_unit$none_ever),
           denominator = x$denominator, plateau_k = plateau_k),
         recommendation = recommendation, design = x$design),
    class = "germinaFlow_preflight")
}

#' @export
print.germinaFlow_preflight <- function(x, ...) {
  s <- x$summary
  cat("germinaFlow pre-flight\n")
  cat(sprintf("  %d units in %d cell(s) (min %d/cell); last inspection t = %g; denominator: %s\n",
              s$n_units, s$n_cells, s$min_units_per_cell, s$last_time,
              s$denominator))
  cat(sprintf("  mean final germinated %.1f%%; mean right-censored %.1f%%; plateau: %s (%.0f%% of units)\n",
              100 * s$mean_final_frac, 100 * s$mean_censored_frac,
              if (s$assay_plateau) "yes" else "NO", 100 * s$plateau_share))
  if (nrow(x$flags)) {
    cat("  flags:\n")
    for (i in seq_len(nrow(x$flags)))
      cat(sprintf("    [%s] %s (%s): %s\n", x$flags$severity[i],
                  x$flags$flag[i], x$flags$scope[i], x$flags$detail[i]))
  } else cat("  flags: none\n")
  cat("  recommendation:", x$recommendation$model, "--",
      x$recommendation$reason, "\n")
  invisible(x)
}
