#' Publication figures for germinaFlow objects
#'
#' `GF_plot()` returns an editable \pkg{ggplot2} object (add layers,
#' themes or scales with `+`) for every object the package produces.
#' The `plot()` methods for germinaFlow classes delegate to
#' `GF_plot()`, so `plot(fit)` and `GF_plot(fit)` draw the same
#' figure; `GF_plot()` is the documented entry point because it also
#' carries the figure-type choices.
#'
#' @details
#' **What each figure shows** (axes, bands and legends are also stated
#' in the figure caption and alt text):
#' \describe{
#'   \item{`germinaFlow_data`, `type = "cumulative"` (default)}{
#'     Cumulative germinated proportion (y, 0-1, of the declared
#'     denominator) against inspection time (x). Thin lines are
#'     individual experimental units; the thick line and points are
#'     the cell mean at each inspection; the shaded band is the
#'     between-unit t interval for the cell mean at that time
#'     (pointwise, clipped to [0, 1]) -- uncertainty between units,
#'     never between seeds. Colour, linetype and point shape all encode
#'     the design cell (Okabe-Ito palette).}
#'   \item{`germinaFlow_data`, `type = "partial"`}{Mean partial
#'     proportion germinating in each inspection interval (bars, with
#'     between-unit t interval whiskers) and the per-unit partial
#'     proportions (small points). This is the distribution in time,
#'     where synchrony and uncertainty are visible; partial proportions
#'     sum to the final cumulative proportion.}
#'   \item{`germinaFlow_preflight`}{Final germinated proportion of
#'     each unit (points) by cell, with the cell mean and between-unit
#'     t interval. Units at 0 or 1 are identifiability warnings, not
#'     precision; the caption states the recorded recommendation.}
#'   \item{`germinaFlow_indices`, `type = "index"` (default)}{
#'     Forest plot of one classical index (`index`, default `"grp"`)
#'     or of several (`estimands`, one facet each, free x scale):
#'     cell mean with its between-unit interval from the object.
#'     `type = "curves"` draws the cumulative curves of the underlying
#'     data object.}
#'   \item{`germinaFlow_curve`}{Fitted descriptive Hill curves (lines)
#'     with observed cell-mean cumulative proportions (points). The
#'     caption repeats the descriptive-only caveat: this asymptote is
#'     not an identified germinable fraction.}
#'   \item{`germinaFlow_tte`, `type = "curves"` (default)}{
#'     Model cumulative curve \eqn{F(t) = d \cdot G(t; e, b)} per cell
#'     (thick line; it plateaus at `d`, not at 1), observed per-unit
#'     cumulative proportions (thin lines), cell-mean observed points,
#'     and -- when the fit stored at least 20 successful bootstrap
#'     refits -- a pointwise percentile band from those refits
#'     (resampling experimental units or whole blocks, as recorded in
#'     the fit). Cells where `d` is not identified are named in the
#'     caption. `type = "estimands"` is a forest plot of
#'     `d`/`e`/`b`/`T50`/`P(t_end)` (or `estimands`) per cell.}
#'   \item{`germinaFlow_tte_diag`}{Turnbull NPMLE step curve per cell
#'     (solid, model-free, units pooled within cell) and the no-cure
#'     AFT curve (dashed, tends to 1). Diagnostic only.}
#'   \item{`germinaFlow_compare`, `type = "primary"` (default)}{
#'     Forest plot of the primary contrasts: odds ratios (logit
#'     estimands) and ratios (log estimands) on a log scale with the
#'     reference line at 1, differences (identity estimands) on a
#'     linear scale with the reference line at 0; one facet per
#'     estimand, adjusted p-values annotated. `type = "difference"`
#'     plots the natural-scale differences (reference 0) and
#'     `type = "estimands"` the per-cell estimands from the same
#'     bootstrap distribution. Excluded contrasts are named in the
#'     caption and tabled by [GF_table()].}
#'   \item{`germinaFlow_bootstrap`}{Forest plot of the bootstrap
#'     estimands per cell/profile, faceted by estimand. Non-inferential
#'     contexts (`seeds`, `permutation`) are labelled as such in the
#'     caption and alt text.}
#'   \item{`germinaFlow_hydrothermal`, `type = "response"` (default)}{
#'     Observed final germinated proportion per environment (points,
#'     mean over units) and model final proportion (line) against
#'     water potential psi (colour/shape: temperature) or, for
#'     thermal models, against temperature. `type = "parameters"` is
#'     a forest plot of the physiological parameters with their
#'     bootstrap intervals, one facet per parameter (free x scale);
#'     parameters on a declared bound are marked and are not
#'     identified physiological estimates.}
#'   \item{`germinaFlow_vigor`, `type = "index"` (default)}{
#'     Forest plot of one vigor index (`index`, default
#'     `"vigor_index"`) or several (`estimands`, faceted).
#'     `type = "joint"` scatters cell vigor against germinability (or
#'     capacity `d`) with interval crossbars, when the joint table
#'     exists; `type = "correlations"` forests the between-unit trait
#'     correlations with reference line 0.}
#'   \item{`germinaFlow_power`}{Power (y, 0-1) against the planning
#'     dimension chosen by `x_var` (`"units_per_cell"` default,
#'     `"seeds_per_unit"` or `"duration"`), one line per combination
#'     of the other dimensions, with the Monte Carlo interval as a
#'     ribbon and the target power as a dashed line. The recommended
#'     scenario is ringed when it lies on the plotted grid.}
#' }
#'
#' **Palette, theme, size.** Series use the Okabe-Ito colourblind-safe
#' palette, redundantly encoded by linetype/shape; more than eight
#' series warn and use evenly spaced hues. The consolidated theme
#' fixes sizes in points, so a 7 x 5 in figure is identical at 300 dpi,
#' 600 dpi and in PDF/SVG; save with [GF_save_plot()].
#'
#' **Accessibility.** Every figure carries alt text generated from the
#' data drawn (in `plot$labels$alt` and the `gf_alt_text` attribute;
#' retrieve with [GF_plot_alt_text()]) and the data behind the figure
#' in the `gf_plot_data` attribute, which agrees with [GF_table()].
#' When labels overlap in a dense figure, the table and alt text are
#' authoritative.
#'
#' @param x A germinaFlow object (see Details).
#' @param type Figure type; choices depend on the object (see
#'   Details). `NULL` uses the default for the class.
#' @param index Single index to plot for indices/vigor objects.
#' @param estimands Optional character vector of estimands/indices/
#'   parameters to plot (faceted where applicable).
#' @param conf.level Level for bands/intervals computed by the plot
#'   itself (between-unit t bands); intervals stored in the object
#'   keep their own level.
#' @param show_units Draw per-unit lines/points where applicable.
#' @param x_var Planning dimension on the x axis for power objects.
#' @param base_size Base font size in points.
#' @param ... Ignored (for S3 consistency); for `plot()` methods,
#'   passed to `GF_plot()`.
#'
#' @return A \pkg{ggplot2} object with alt text and `gf_plot_data`
#'   attributes.
#'
#' @seealso [GF_table()] (textual version of every figure),
#'   [GF_plot_alt_text()], [GF_save_plot()].
#'
#' @examples
#' ## ---- Example 1 (ecological / dormancy): cumulative curves per
#' ## unit with between-unit band, then the germinability forest.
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
#' p_curves <- GF_plot(gf_eco)
#' p_curves
#' GF_plot(GF_indices(gf_eco, B = 99, seed = 1), index = "grp")
#'
#' ## ---- Example 2 (agronomic): lots x treatment in blocks; partial
#' ## counts show where in time each cell germinates.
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
#' GF_plot(gf_agro, type = "partial")
#' GF_plot(GF_preflight(gf_agro))
#'
#' ## ---- Example 3 (diagnostic, known truth): power curve for a
#' ## declared effect; units, not seeds, buy power under heterogeneity.
#' pow_diag <- GF_power(d = 0.6, e = 4, b = 2.857, delta_d = 0.3,
#'                      units_per_cell = c(4, 6, 8, 12),
#'                      seeds_per_unit = c(25, 50), duration = 12,
#'                      sd_logit_d = 0.4, method = "unit_t",
#'                      NREP = 50, seed = 1)  # small for the example; increase for reporting
#' GF_plot(pow_diag)
#'
#' @export
GF_plot <- function(x, type = NULL, index = NULL, estimands = NULL,
                    conf.level = 0.95, show_units = TRUE, x_var = NULL,
                    base_size = 11, color = NULL, ...) {
  UseMethod("GF_plot")
}

#' @export
GF_plot.default <- function(x, type = NULL, index = NULL,
                            estimands = NULL, conf.level = 0.95,
                            show_units = TRUE, x_var = NULL,
                            base_size = 11, color = NULL, ...) {
  stop("`GF_plot()` has no method for objects of class ",
       paste0("'", class(x), "'", collapse = ", "),
       ". Supported: germinaFlow_data, germinaFlow_preflight, ",
       "germinaFlow_indices, germinaFlow_curve, germinaFlow_tte, ",
       "germinaFlow_tte_diag, germinaFlow_compare, ",
       "germinaFlow_bootstrap, germinaFlow_hydrothermal, ",
       "germinaFlow_vigor, germinaFlow_power.", call. = FALSE)
}

.gf_plot_type <- function(type, choices, default) {
  if (is.null(type)) return(default)
  match.arg(type, choices)
}

.gf_check_conf <- function(conf.level) {
  if (length(conf.level) != 1L || !is.finite(conf.level) ||
      conf.level <= 0 || conf.level >= 1)
    stop("`conf.level` must be a single number in (0, 1).", call. = FALSE)
  conf.level
}

## ---- data ---------------------------------------------------------------

#' @export
GF_plot.germinaFlow_data <- function(x, type = NULL, index = NULL,
                                     estimands = NULL, conf.level = 0.95,
                                     show_units = TRUE, x_var = NULL,
                                     base_size = 11, color = NULL, ...) {
  type <- .gf_plot_type(type, c("cumulative", "partial"), "cumulative")
  conf.level <- .gf_check_conf(conf.level)
  uc <- .gf_unit_curves(x)
  cells <- levels(uc$cell)
  pal <- gf_palette(length(cells), color = color)
  denom_label <- if (x$denominator == "sown") "seeds sown" else "viable seeds"
  if (type == "cumulative") {
    band <- .gf_cell_band(uc, "cumulative", conf.level)
    p <- ggplot2::ggplot() + .gf_curve_layers(uc, band, show_units, color = color) +
      ggplot2::coord_cartesian(ylim = c(0, 1)) +
      ggplot2::labs(
        x = "Inspection time", y = "Cumulative germinated proportion",
        title = "Cumulative germination by design cell",
        subtitle = sprintf("Denominator: %s; %d experimental units in %d cell(s)",
                           denom_label, nrow(x$units), length(cells)),
        caption = sprintf(
          "Thin lines: individual units. Thick line/points: cell mean. Band: pointwise between-unit t interval (%.0f%%) for the cell mean, clipped to [0, 1]; never between seeds.",
          100 * conf.level)) +
      gf_theme_publication(base_size)
    final <- band[band$time == max(band$time), , drop = FALSE]
    alt <- sprintf(
      paste0("Line chart of cumulative germinated proportion (y, 0 to 1, ",
             "of %s) against inspection time (x, 0 to %s) for %d design ",
             "cell(s): %s. Thin lines are individual experimental units; ",
             "the thick line is the cell mean and the shaded band its ",
             "pointwise %.0f%% between-unit t interval. Final cell-mean ",
             "proportions: %s. Full values in GF_table()."),
      denom_label, .gf_num(max(band$time)), length(cells),
      paste(cells, collapse = ", "), 100 * conf.level,
      paste(sprintf("%s %s (n = %d units)", final$cell,
                    .gf_ci_text(final$mean, final$ci_lower,
                                final$ci_upper), final$n_units),
            collapse = "; "))
    return(.gf_finish_plot(p, alt, list(units = uc, band = band), color = color))
  }
  ## partial
  band <- .gf_cell_band(uc, "partial", conf.level)
  band$cell <- factor(band$cell, levels = cells)
  dodge <- ggplot2::position_dodge(width = 0.8)
  p <- ggplot2::ggplot(band, ggplot2::aes(x = time, y = mean, fill = cell)) +
    ggplot2::geom_col(position = dodge, width = 0.75, alpha = 0.75,
                      colour = "grey25", linewidth = 0.3)
  if (show_units)
    p <- p + ggplot2::geom_point(
      data = uc,
      ggplot2::aes(x = time, y = partial, colour = cell, shape = cell),
      position = ggplot2::position_jitterdodge(jitter.width = 0.18,
                                               dodge.width = 0.8),
      size = 1.4, alpha = 0.65, inherit.aes = FALSE)
  p <- p +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = ci_lower, ymax = ci_upper),
      position = dodge, width = 0.25, linewidth = 0.6, na.rm = TRUE) +
    ggplot2::scale_fill_manual(values = pal, name = "Design cell") +
    ggplot2::scale_colour_manual(values = pal, name = "Design cell") +
    ggplot2::scale_shape_manual(values = gf_shapes(length(cells)),
                                name = "Design cell") +
    ggplot2::guides(
      colour = "none", shape = "none",
      fill = ggplot2::guide_legend(ncol = .gf_legend_ncol(cells))) +
    ggplot2::labs(
      x = "Inspection time (interval end)",
      y = "Partial germinated proportion in interval",
      title = "Partial germination counts by design cell",
      subtitle = sprintf("Denominator: %s; bars sum to the final cumulative proportion",
                         denom_label),
      caption = sprintf(
        "Bars: cell-mean partial proportion; whiskers: between-unit t interval (%.0f%%), clipped at 0. Points: individual units.",
        100 * conf.level)) +
    gf_theme_publication(base_size)
  peak <- do.call(rbind, lapply(split(band, band$cell), function(z)
    z[which.max(z$mean), , drop = FALSE]))
  alt <- sprintf(
    paste0("Bar chart of partial germinated proportion per inspection ",
           "interval (y) against inspection time (x) for %d design ",
           "cell(s): %s. Bars are cell means with %.0f%% between-unit t ",
           "interval whiskers; points are individual units. Peak mean ",
           "partial proportion: %s. Full values in GF_table()."),
    length(cells), paste(cells, collapse = ", "), 100 * conf.level,
    paste(sprintf("%s %s at t = %s", peak$cell, .gf_num(peak$mean),
                  .gf_num(peak$time)), collapse = "; "))
  .gf_finish_plot(p, alt, list(units = uc, band = band), color = color)
}

## ---- preflight ----------------------------------------------------------

#' @export
GF_plot.germinaFlow_preflight <- function(x, type = NULL, index = NULL,
                                          estimands = NULL,
                                          conf.level = 0.95,
                                          show_units = TRUE, x_var = NULL,
                                          base_size = 11, color = NULL, ...) {
  conf.level <- .gf_check_conf(conf.level)
  bu <- x$by_unit
  cells <- x$design$cells$cell
  bu$cell <- factor(bu$cell, levels = cells)
  summ <- do.call(rbind, lapply(split(bu, bu$cell), function(z) {
    n <- nrow(z); m <- mean(z$final_frac)
    half <- if (n >= 2L)
      stats::qt(1 - (1 - conf.level) / 2, n - 1L) *
        stats::sd(z$final_frac) / sqrt(n) else NA_real_
    data.frame(cell = z$cell[1L], mean = m,
               ci_lower = pmax(0, m - half), ci_upper = pmin(1, m + half),
               n_units = n, plateau_share = mean(z$plateau),
               stringsAsFactors = FALSE)
  }))
  pal <- gf_palette(length(cells), color = color)
  p <- ggplot2::ggplot(summ, ggplot2::aes(x = cell, y = mean,
                                          colour = cell, shape = cell))
  if (show_units)
    p <- p + ggplot2::geom_point(
      data = bu,
      ggplot2::aes(x = cell, y = final_frac, colour = cell,
                   shape = cell),
      position = ggplot2::position_jitter(width = 0.14, height = 0,
                                          seed = 1),
      size = 2, alpha = 0.65, inherit.aes = FALSE)
  p <- p +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = ci_lower, ymax = ci_upper),
      width = 0.22, linewidth = 0.8, na.rm = TRUE) +
    ggplot2::geom_point(size = 3.4) +
    ggplot2::scale_colour_manual(values = pal, name = "Design cell") +
    ggplot2::scale_shape_manual(values = gf_shapes(length(cells)),
                                name = "Design cell") +
    ggplot2::guides(colour = "none", shape = "none") +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(
      x = "Design cell", y = "Final germinated proportion",
      title = "Pre-flight: final germination by design cell",
      subtitle = sprintf("Last inspection t = %g; recommendation: %s",
                         x$summary$last_time, x$recommendation$model),
      caption = sprintf(
        "Small points: individual units. Large point/whiskers: cell mean with between-unit t interval (%.0f%%). Units at 0 or 1 flag identifiability; see GF_table() flags.",
        100 * conf.level)) +
    gf_theme_publication(base_size)
  p <- .gf_maybe_rotate(p, cells)
  alt <- sprintf(
    paste0("Dot plot of final germinated proportion (y, 0 to 1) by ",
           "design cell (x: %s). Small points are individual units; ",
           "the large point is the cell mean with a %.0f%% between-unit ",
           "t interval: %s. Plateau share per cell: %s. Recorded ",
           "recommendation: %s. Flags and full values in GF_table()."),
    paste(cells, collapse = ", "), 100 * conf.level,
    paste(sprintf("%s %s (n = %d)", summ$cell,
                  .gf_ci_text(summ$mean, summ$ci_lower, summ$ci_upper),
                  summ$n_units), collapse = "; "),
    paste(sprintf("%s %s", summ$cell, .gf_num(summ$plateau_share)),
          collapse = "; "),
    x$recommendation$model)
  .gf_finish_plot(p, alt, list(units = bu, summary = summ), color = color)
}

## ---- indices ------------------------------------------------------------

#' @export
GF_plot.germinaFlow_indices <- function(x, type = NULL, index = NULL,
                                        estimands = NULL,
                                        conf.level = 0.95,
                                        show_units = TRUE, x_var = NULL,
                                        base_size = 11, color = NULL, ...) {
  type <- .gf_plot_type(type, c("index", "curves"), "index")
  if (type == "curves") {
    p <- GF_plot(x$data, type = "cumulative", conf.level = conf.level,
                 show_units = show_units, base_size = base_size, color = color)
    return(p)
  }
  tab <- GF_table(x, estimands = if (!is.null(estimands)) estimands
                  else if (!is.null(index)) index else "grp")
  multi <- length(unique(tab$estimand)) > 1L
  df <- data.frame(label = tab$cell, estimate = tab$estimate,
                   ci_lower = tab$ci_lower, ci_upper = tab$ci_upper,
                   series = tab$cell, stringsAsFactors = FALSE)
  if (multi) df$facet <- paste0(tab$estimand, " -- ", tab$label)
  lab <- if (multi) "Cell mean (between-unit interval; free scale per facet)"
         else sprintf("%s -- cell mean (between-unit %.0f%% interval)",
                      tab$label[1L], 100 * x$conf.level)
  p <- .gf_forest(
    df, xlab = lab,
    title = if (multi) "Classical germination indices by design cell"
            else sprintf("Germination index: %s", tab$estimand[1L]),
    subtitle = sprintf("Intervals: %s; denominator: %s",
                       .gf_first_ci_label(tab$ci_method), x$denominator),
    caption = "Points: mean over experimental units. Whiskers: between-unit interval from GF_indices(); undefined indices are NA in GF_table(), never zeros.",
    base_size = base_size, color = color)
  alt <- sprintf(
    paste0("Forest plot of %s by design cell. Points are cell means ",
           "over experimental units with between-unit %.0f%% intervals ",
           "(%s). Values: %s. Full table in GF_table()."),
    if (multi) paste(unique(tab$estimand), collapse = ", ")
    else sprintf("%s (%s)", tab$estimand[1L], tab$label[1L]),
    100 * x$conf.level, .gf_first_ci_label(tab$ci_method),
    paste(sprintf("%s/%s %s (n = %d, defined %d)", tab$cell,
                  tab$estimand,
                  .gf_ci_text(tab$estimate, tab$ci_lower, tab$ci_upper),
                  tab$n_units, tab$n_defined), collapse = "; "))
  .gf_finish_plot(p, alt, list(table = tab), color = color)
}

## ---- curve --------------------------------------------------------------

#' @export
GF_plot.germinaFlow_curve <- function(x, type = NULL, index = NULL,
                                      estimands = NULL, conf.level = 0.95,
                                      show_units = TRUE, x_var = NULL,
                                      base_size = 11, color = NULL, ...) {
  e <- x$estimands
  cells <- as.character(e$cell)
  grid_t <- seq(min(x$curves$t) / 2, x$last_time, length.out = 120)
  fitted <- do.call(rbind, lapply(seq_len(nrow(e)), function(i) {
    z <- e[i, ]
    data.frame(cell = cells[i], time = grid_t,
               fitted = if (isTRUE(z$converged))
                 .gf_hill(grid_t, c(c = z$c, d = z$d, b = z$b, e = z$e))
                 else NA_real_,
               stringsAsFactors = FALSE)
  }))
  fitted$cell <- factor(fitted$cell, levels = cells)
  obs <- x$curves
  obs$cell <- factor(obs$cell, levels = cells)
  pal <- gf_palette(length(cells), color = color)
  p <- ggplot2::ggplot() +
    ggplot2::geom_line(
      data = fitted,
      ggplot2::aes(x = time, y = fitted, colour = cell, linetype = cell),
      linewidth = 1.05, na.rm = TRUE) +
    ggplot2::geom_point(
      data = obs,
      ggplot2::aes(x = t, y = observed, colour = cell, shape = cell),
      size = 2.1) +
    ggplot2::scale_colour_manual(values = pal, name = "Design cell") +
    ggplot2::scale_linetype_manual(values = gf_linetypes(length(cells)),
                                   name = "Design cell") +
    ggplot2::scale_shape_manual(values = gf_shapes(length(cells)),
                                name = "Design cell") +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(
      x = "Inspection time",
      y = "Cumulative germinated proportion (cell mean)",
      title = "Descriptive Hill curves (least squares, not inference)",
      subtitle = sprintf("Denominator: %s; points are observed cell means",
                         x$denominator),
      caption = "Descriptive only: least squares on cumulative proportions ignores interval censoring; the asymptote d is not an identified germinable fraction. Use GF_tte() for inference.") +
    gf_theme_publication(base_size)
  alt <- sprintf(
    paste0("Line chart of descriptive four-parameter Hill curves ",
           "(lines) and observed cell-mean cumulative germinated ",
           "proportions (points, y 0 to 1) against inspection time ",
           "(x) for cell(s) %s. Fitted asymptote d and midpoint e: %s. ",
           "Descriptive only: d is not an identified germinable ",
           "fraction; see GF_tte() for inference. Full values in ",
           "GF_table()."),
    paste(cells, collapse = ", "),
    paste(sprintf("%s d = %s, e = %s%s", cells, .gf_num(e$d),
                  .gf_num(e$e),
                  ifelse(e$converged, "", " (not converged)")),
          collapse = "; "))
  .gf_finish_plot(p, alt, list(fitted = fitted, observed = obs,
                               estimands = e), color = color)
}

