## Publication graphics (Phase 6) ----------------------------------------
## GF_plot() returns editable ggplot2 objects for every germinaFlow
## object, in the EcoOrd Phase 5 pattern: Okabe-Ito colourblind-safe
## palette (colour is always redundantly encoded by linetype, shape or
## direct labels), a consolidated theme whose sizes are fixed in points
## so the figure is identical at 300 dpi, 600 dpi and in PDF/SVG, alt
## text generated from the data drawn (labels$alt + gf_alt_text
## attribute, written to a .alt.txt sidecar by GF_save_plot()), and the
## data behind the figure in the gf_plot_data attribute so it can be
## checked against GF_table(). Uncertainty bands are always between
## experimental units, never between seeds within a unit.

## Palette and theme ------------------------------------------------------

#' Okabe-Ito colourblind-safe palette
#'
#' The eight colours of Okabe & Ito (2008, *Color Universal Design*),
#' most distinguishable first and black last, as in EcoOrd. More than
#' eight series fall back to evenly spaced hues with a warning instead
#' of silently reusing a colour.
#'
#' @return Character vector of eight hexadecimal colours.
#' @keywords internal
#' @noRd
gf_okabe_ito <- function() {
  c("#0072B2", "#E69F00", "#009E73", "#D55E00",
    "#CC79A7", "#56B4E9", "#F0E442", "#000000")
}

#' @keywords internal
#' @noRd
gf_palette <- function(n) {
  n <- as.integer(n)
  pal <- gf_okabe_ito()
  if (n <= length(pal)) return(pal[seq_len(n)])
  warning("More than ", length(pal), " series: the Okabe-Ito palette ",
          "has only ", length(pal), " colours, so evenly spaced hues ",
          "are used instead; series may be harder to tell apart. ",
          "Consider faceting or splitting the figure.", call. = FALSE)
  grDevices::hcl(h = seq(15, 375, length.out = n + 1L)[seq_len(n)],
                 c = 100, l = 65)
}

#' @keywords internal
#' @noRd
gf_shapes <- function(n) {
  rep(c(16L, 17L, 15L, 18L, 3L, 4L, 8L, 7L), length.out = n)
}

#' @keywords internal
#' @noRd
gf_linetypes <- function(n) {
  rep(c("solid", "dashed", "dotted", "dotdash", "longdash",
        "twodash", "solid", "dashed"), length.out = n)
}

#' Consolidated publication theme
#'
#' Base `ggplot2::theme_bw()`, grid lines on the y axis only, bold axis
#' and strip titles, panel border 0.6 pt, ticks 0.5 pt, legend at the
#' bottom (cell labels in germination assays are often long), plot
#' margins 7/9/7/7 pt so labels are not clipped. Sizes are fixed in
#' points at `base_size = 11` (figure 7 x 5 in), so the figure is
#' identical at 300 dpi, 600 dpi and in PDF/SVG vector output.
#' Recommended widths follow the usual journal columns: 3.5 in
#' (89 mm, single column) or 7 in (178 mm, double column).
#'
#' @param base_size Base font size in points.
#' @return A ggplot2 theme object.
#' @keywords internal
#' @noRd
gf_theme_publication <- function(base_size = 11) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      axis.title = ggplot2::element_text(face = "bold"),
      strip.text = ggplot2::element_text(face = "bold"),
      panel.border = ggplot2::element_rect(linewidth = 0.6),
      axis.ticks = ggplot2::element_line(linewidth = 0.5),
      legend.position = "bottom",
      legend.key.height = ggplot2::unit(0.9, "lines"),
      plot.margin = ggplot2::margin(7, 9, 7, 7, "pt"),
      plot.title.position = "plot",
      plot.caption.position = "plot",
      plot.caption = ggplot2::element_text(hjust = 0, size = base_size - 2)
    )
}

## Small helpers ----------------------------------------------------------

#' @keywords internal
#' @noRd
.gf_num <- function(x, digits = 3L) {
  vapply(x, function(z)
    if (!is.finite(z)) "NA"
    else format(signif(z, digits), trim = TRUE, scientific = FALSE),
    character(1), USE.NAMES = FALSE)
}

#' First informative interval-method label (skip "none" rows)
#' @keywords internal
#' @noRd
.gf_first_ci_label <- function(methods) {
  m <- unique(methods[methods != "none"])
  if (length(m)) m[1L] else "none"
}

#' Legend columns so long labels wrap instead of clipping
#' @keywords internal
#' @noRd
.gf_legend_ncol <- function(labels) {
  if (any(nchar(labels) > 24L)) 2L
  else if (length(labels) > 8L) 5L
  else if (length(labels) > 4L) 3L
  else length(labels)
}

#' @keywords internal
#' @noRd
.gf_ci_text <- function(est, lo, hi) {
  vapply(seq_along(est), function(i)
    if (is.finite(lo[i]) && is.finite(hi[i]))
      sprintf("%s [%s, %s]", .gf_num(est[i]), .gf_num(lo[i]),
              .gf_num(hi[i]))
    else .gf_num(est[i]), character(1))
}

#' Wrap long labels for axes/legends without changing their identity
#' @keywords internal
#' @noRd
.gf_wrap <- function(labels, width = 28L) {
  vapply(labels, function(z)
    paste(strwrap(z, width = width), collapse = "\n"), character(1),
    USE.NAMES = FALSE)
}

#' Attach alt text and the data behind the figure
#' @keywords internal
#' @noRd
.gf_finish_plot <- function(p, alt, data_list) {
  ## Wrap long text so captions/subtitles never clip at 7 in width.
  wrap1 <- function(z, w)
    if (is.null(z) || !nzchar(z)) z
    else paste(strwrap(z, width = w), collapse = "\n")
  p$labels$caption <- wrap1(p$labels$caption, 98L)
  p$labels$subtitle <- wrap1(p$labels$subtitle, 94L)
  p$labels$title <- wrap1(p$labels$title, 72L)
  p$labels$x <- wrap1(p$labels$x, 84L)
  p <- p + ggplot2::labs(alt = alt)
  attr(p, "gf_alt_text") <- alt
  attr(p, "gf_plot_data") <- data_list
  p
}

#' Per-unit cumulative and partial proportions from a data object
#' @keywords internal
#' @noRd
.gf_unit_curves <- function(x) {
  finite <- x$intervals[is.finite(x$intervals$t_end), , drop = FALSE]
  cell_of <- stats::setNames(x$units$cell, x$units$unit_id)
  denom_of <- stats::setNames(x$units$denominator_n, x$units$unit_id)
  out <- do.call(rbind, lapply(split(finite, finite$unit_id),
    function(z) {
      z <- z[order(z$t_end), , drop = FALSE]
      denom <- denom_of[[z$unit_id[1L]]]
      data.frame(unit_id = z$unit_id, cell = cell_of[[z$unit_id[1L]]],
                 time = z$t_end, partial = z$count / denom,
                 cumulative = cumsum(z$count) / denom,
                 stringsAsFactors = FALSE)
    }))
  rownames(out) <- NULL
  out$cell <- factor(out$cell, levels = x$design$cells$cell)
  out
}

#' Cell mean with between-unit t band at each inspection time
#'
#' The band is mean +/- t(conf.level, n - 1) * SD(units) / sqrt(n),
#' clipped to [0, 1] for proportions. It quantifies uncertainty
#' between experimental units at that time; it is not a simultaneous
#' band and never uses seeds as replicates. With one unit the band is
#' `NA` (not drawn).
#' @keywords internal
#' @noRd
.gf_cell_band <- function(unit_curves, value = "cumulative",
                          conf.level = 0.95, clip01 = TRUE) {
  key <- interaction(unit_curves$cell, unit_curves$time, drop = TRUE)
  out <- do.call(rbind, lapply(split(unit_curves, key), function(z) {
    v <- z[[value]]
    n <- length(v)
    m <- mean(v)
    half <- if (n >= 2L)
      stats::qt(1 - (1 - conf.level) / 2, df = n - 1L) *
        stats::sd(v) / sqrt(n) else NA_real_
    lo <- m - half; hi <- m + half
    if (clip01) { lo <- pmax(0, lo); hi <- pmin(1, hi) }
    data.frame(cell = z$cell[1L], time = z$time[1L], mean = m,
               ci_lower = lo, ci_upper = hi, n_units = n,
               stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  out[order(out$cell, out$time), , drop = FALSE]
}

#' Shared cumulative-curve figure (data / indices / tte observed part)
#' @keywords internal
#' @noRd
.gf_curve_layers <- function(unit_curves, band, show_units = TRUE) {
  cells <- levels(unit_curves$cell)
  pal <- gf_palette(length(cells))
  layers <- list(
    ggplot2::geom_ribbon(
      data = band,
      ggplot2::aes(x = time, ymin = ci_lower, ymax = ci_upper,
                   fill = cell),
      alpha = 0.16, colour = NA, na.rm = TRUE))
  if (show_units)
    layers <- c(layers, list(ggplot2::geom_line(
      data = unit_curves,
      ggplot2::aes(x = time, y = cumulative, colour = cell,
                   group = unit_id),
      alpha = 0.28, linewidth = 0.4)))
  layers <- c(layers, list(
    ggplot2::geom_line(
      data = band,
      ggplot2::aes(x = time, y = mean, colour = cell,
                   linetype = cell),
      linewidth = 1.05),
    ggplot2::geom_point(
      data = band,
      ggplot2::aes(x = time, y = mean, colour = cell, shape = cell),
      size = 2.1),
    ggplot2::scale_colour_manual(values = pal, name = "Design cell"),
    ggplot2::scale_fill_manual(values = pal, name = "Design cell"),
    ggplot2::scale_linetype_manual(values = gf_linetypes(length(cells)),
                                   name = "Design cell"),
    ggplot2::scale_shape_manual(values = gf_shapes(length(cells)),
                                name = "Design cell"),
    ggplot2::guides(
      fill = "none",
      colour = ggplot2::guide_legend(
        ncol = .gf_legend_ncol(cells),
        override.aes = list(linewidth = 1.05, alpha = 1)),
      linetype = ggplot2::guide_legend(ncol = .gf_legend_ncol(cells)),
      shape = ggplot2::guide_legend(ncol = .gf_legend_ncol(cells)))))
  layers
}

#' Generic forest figure: estimate + interval per row, optional facets
#'
#' `df` needs columns label, estimate, ci_lower, ci_upper and
#' optionally facet, series (colour/shape), ref (reference line per
#' facet) and note (annotation text drawn right of the interval).
#' @keywords internal
#' @noRd
.gf_forest <- function(df, xlab, title, subtitle = NULL, caption = NULL,
                       log_x = FALSE, xlim = NULL, base_size = 11,
                       colour_name = NULL, free_y = FALSE) {
  all_labels <- .gf_wrap(as.character(df$label), 34L)
  na_rows <- df[!is.finite(df$estimate), , drop = FALSE]
  df <- df[is.finite(df$estimate), , drop = FALSE]
  if (!nrow(df))
    stop("Nothing finite to plot: every estimate is NA. ",
         "See GF_table() for the reasons.", call. = FALSE)
  df$label_wrapped <- .gf_wrap(as.character(df$label), 34L)
  df$label_wrapped <- factor(df$label_wrapped,
                             levels = rev(unique(all_labels)))
  if ("facet" %in% names(df))
    df$facet <- factor(df$facet, levels = unique(df$facet))
  if (is.null(df$series)) df$series <- "estimate"
  df$series <- factor(df$series, levels = unique(df$series))
  pal <- gf_palette(nlevels(df$series))
  p <- ggplot2::ggplot(df, ggplot2::aes(x = estimate, y = label_wrapped,
                                        colour = series, shape = series))
  if ("ref" %in% names(df) && any(is.finite(df$ref))) {
    ref_df <- unique(df[, intersect(c("facet", "ref"), names(df)),
                        drop = FALSE])
    ref_df <- ref_df[is.finite(ref_df$ref), , drop = FALSE]
    p <- p + ggplot2::geom_vline(
      data = ref_df, ggplot2::aes(xintercept = ref),
      linetype = "dashed", colour = "grey35", linewidth = 0.6)
  }
  p <- p +
    ggplot2::geom_errorbar(
      ggplot2::aes(xmin = ci_lower, xmax = ci_upper),
      orientation = "y", width = 0.22, linewidth = 0.7, na.rm = TRUE) +
    ggplot2::geom_point(size = 2.6, na.rm = TRUE) +
    ggplot2::scale_colour_manual(values = pal, name = colour_name) +
    ggplot2::scale_shape_manual(values = gf_shapes(nlevels(df$series)),
                                name = colour_name) +
    ggplot2::labs(x = xlab, y = NULL, title = title,
                  subtitle = subtitle, caption = caption) +
    gf_theme_publication(base_size)
  if (nlevels(df$series) == 1L ||
      setequal(as.character(df$series), as.character(df$label)))
    ## Series already named by the row labels: legend would duplicate
    ## (and clip with long cell names).
    p <- p + ggplot2::guides(colour = "none", shape = "none")
  else
    p <- p + ggplot2::guides(
      colour = ggplot2::guide_legend(
        ncol = .gf_legend_ncol(levels(df$series))),
      shape = ggplot2::guide_legend(
        ncol = .gf_legend_ncol(levels(df$series))))
  if (nrow(na_rows)) {
    ## Undefined estimates stay visible as a labelled row, never
    ## silently dropped (e.g. t50 of a cell without germination).
    na_rows$label_wrapped <- factor(
      .gf_wrap(as.character(na_rows$label), 34L),
      levels = levels(df$label_wrapped))
    x0 <- if (log_x) min(df$estimate, na.rm = TRUE)
          else min(c(df$ci_lower, df$estimate), na.rm = TRUE)
    p <- p + ggplot2::geom_text(
      data = na_rows,
      ggplot2::aes(x = x0, y = label_wrapped,
                   label = "undefined (see GF_table())"),
      hjust = 0, size = 3, colour = "grey35", fontface = "italic",
      inherit.aes = FALSE)
  }
  if (length(unique(df$label)) > 14L)
    p <- p + ggplot2::theme(
      axis.text.y = ggplot2::element_text(size = 8))
  if ("facet" %in% names(df) && length(unique(df$facet)) > 1L) {
    p <- p + ggplot2::facet_wrap(
      ~ facet, scales = if (free_y) "free" else "free_x",
      labeller = ggplot2::label_wrap_gen(width = 30))
  }
  if (log_x && !("note" %in% names(df) && any(nzchar(df$note))))
    p <- p + ggplot2::scale_x_log10()
  if (!is.null(xlim))
    p <- p + ggplot2::coord_cartesian(xlim = xlim)
  if ("note" %in% names(df) && any(nzchar(df$note))) {
    nd <- df[nzchar(df$note), , drop = FALSE]
    nd$note_x <- ifelse(is.finite(nd$ci_upper), nd$ci_upper, nd$estimate)
    p <- p + ggplot2::geom_text(
      data = nd,
      ggplot2::aes(x = note_x, y = label_wrapped, label = note),
      hjust = -0.12, size = 3, colour = "grey20", inherit.aes = FALSE)
    p <- p + if (log_x)
      ggplot2::scale_x_log10(
        expand = ggplot2::expansion(mult = c(0.04, 0.55)))
    else
      ggplot2::scale_x_continuous(
        expand = ggplot2::expansion(mult = c(0.04, 0.42)))
  }
  p
}

#' Rotate x labels when cells are many or long (applied last)
#' @keywords internal
#' @noRd
.gf_maybe_rotate <- function(p, labels) {
  if (length(labels) > 6L || any(nchar(labels) > 14L))
    p <- p + ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 40, hjust = 1))
  p
}

## GF_plot generic ---------------------------------------------------------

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
                    base_size = 11, ...) {
  UseMethod("GF_plot")
}

#' @export
GF_plot.default <- function(x, type = NULL, index = NULL,
                            estimands = NULL, conf.level = 0.95,
                            show_units = TRUE, x_var = NULL,
                            base_size = 11, ...) {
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
                                     base_size = 11, ...) {
  type <- .gf_plot_type(type, c("cumulative", "partial"), "cumulative")
  conf.level <- .gf_check_conf(conf.level)
  uc <- .gf_unit_curves(x)
  cells <- levels(uc$cell)
  pal <- gf_palette(length(cells))
  denom_label <- if (x$denominator == "sown") "seeds sown" else "viable seeds"
  if (type == "cumulative") {
    band <- .gf_cell_band(uc, "cumulative", conf.level)
    p <- ggplot2::ggplot() + .gf_curve_layers(uc, band, show_units) +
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
    return(.gf_finish_plot(p, alt, list(units = uc, band = band)))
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
  .gf_finish_plot(p, alt, list(units = uc, band = band))
}

## ---- preflight ----------------------------------------------------------

#' @export
GF_plot.germinaFlow_preflight <- function(x, type = NULL, index = NULL,
                                          estimands = NULL,
                                          conf.level = 0.95,
                                          show_units = TRUE, x_var = NULL,
                                          base_size = 11, ...) {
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
  pal <- gf_palette(length(cells))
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
  .gf_finish_plot(p, alt, list(units = bu, summary = summ))
}

## ---- indices ------------------------------------------------------------

#' @export
GF_plot.germinaFlow_indices <- function(x, type = NULL, index = NULL,
                                        estimands = NULL,
                                        conf.level = 0.95,
                                        show_units = TRUE, x_var = NULL,
                                        base_size = 11, ...) {
  type <- .gf_plot_type(type, c("index", "curves"), "index")
  if (type == "curves") {
    p <- GF_plot(x$data, type = "cumulative", conf.level = conf.level,
                 show_units = show_units, base_size = base_size)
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
    base_size = base_size)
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
  .gf_finish_plot(p, alt, list(table = tab))
}

## ---- curve --------------------------------------------------------------

#' @export
GF_plot.germinaFlow_curve <- function(x, type = NULL, index = NULL,
                                      estimands = NULL, conf.level = 0.95,
                                      show_units = TRUE, x_var = NULL,
                                      base_size = 11, ...) {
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
  pal <- gf_palette(length(cells))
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
                               estimands = e))
}

## ---- tte ----------------------------------------------------------------

#' @export
GF_plot.germinaFlow_tte <- function(x, type = NULL, index = NULL,
                                    estimands = NULL, conf.level = 0.95,
                                    show_units = TRUE, x_var = NULL,
                                    base_size = 11, ...) {
  type <- .gf_plot_type(type, c("curves", "estimands"), "curves")
  if (type == "estimands") {
    est <- if (!is.null(estimands)) estimands
           else intersect(c("d", "e", "b", "T50",
                            paste0("P(", format(x$last_time, trim = TRUE),
                                   ")")),
                          unique(x$estimands$estimand))
    tab <- GF_table(x, estimands = est)
    df <- data.frame(label = tab$cell, estimate = tab$estimate,
                     ci_lower = tab$ci_lower, ci_upper = tab$ci_upper,
                     series = tab$cell, facet = tab$estimand,
                     stringsAsFactors = FALSE)
    p <- .gf_forest(
      df, xlab = "Estimate (bootstrap interval; free scale per facet)",
      title = sprintf("Time-to-event estimands (%s model)", x$dist),
      subtitle = "d = germinable fraction, e = model median, b = uniformity",
      caption = "Points/whiskers: estimate and bootstrap interval from GF_tte() (resampling experimental units or whole blocks). d not identified where flagged in GF_table().",
      base_size = base_size)
    alt <- sprintf(
      paste0("Forest plot of time-to-event estimands (%s) per design ",
             "cell, one facet per estimand. Values: %s. Full ",
             "table in GF_table()."),
      paste(unique(tab$estimand), collapse = ", "),
      paste(sprintf("%s/%s %s%s", tab$cell, tab$estimand,
                    .gf_ci_text(tab$estimate, tab$ci_lower,
                                tab$ci_upper),
                    ifelse(nzchar(tab$flag), " (flagged)", "")),
            collapse = "; "))
    return(.gf_finish_plot(p, alt, list(table = tab)))
  }
  ## curves
  conf.level <- .gf_check_conf(conf.level)
  params <- x$params
  cells <- if ("cell" %in% names(params)) as.character(params$cell)
           else paste0("profile ", seq_len(nrow(params)))
  grid_t <- exp(seq(log(max(min(x$data$meta$inspection_times) / 4, 0.01)),
                    log(x$last_time), length.out = 140))
  model <- do.call(rbind, lapply(seq_len(nrow(params)), function(i)
    data.frame(cell = cells[i], time = grid_t,
               fitted = .gf_tte_cdf(grid_t, params$d[i], params$e[i],
                                    params$b[i], x$dist),
               stringsAsFactors = FALSE)))
  ## bootstrap band from stored refit coefficients
  band <- NULL
  if (!is.null(x$boot$coefs) && x$boot$B.used >= 20L) {
    coefs <- x$boot$coefs[stats::complete.cases(x$boot$coefs), ,
                          drop = FALSE]
    alpha <- (1 - conf.level) / 2
    band <- do.call(rbind, lapply(seq_len(nrow(params)), function(i) {
      reps <- vapply(seq_len(nrow(coefs)), function(r) {
        par <- .gf_tte_params(coefs[r, ], x$profile_mats, x$segments)
        .gf_tte_cdf(grid_t, par[i, "d"], par[i, "e"], par[i, "b"],
                    x$dist)
      }, numeric(length(grid_t)))
      data.frame(cell = cells[i], time = grid_t,
                 ci_lower = apply(reps, 1L, stats::quantile,
                                  probs = alpha, names = FALSE),
                 ci_upper = apply(reps, 1L, stats::quantile,
                                  probs = 1 - alpha, names = FALSE),
                 stringsAsFactors = FALSE)
    }))
  }
  uc <- .gf_unit_curves(x$data)
  obs_band <- .gf_cell_band(uc, "cumulative", conf.level)
  model$cell <- factor(model$cell, levels = cells)
  if (!is.null(band)) band$cell <- factor(band$cell, levels = cells)
  pal <- gf_palette(length(cells))
  p <- ggplot2::ggplot()
  if (!is.null(band))
    p <- p + ggplot2::geom_ribbon(
      data = band,
      ggplot2::aes(x = time, ymin = ci_lower, ymax = ci_upper,
                   fill = cell),
      alpha = 0.16, colour = NA)
  if (show_units)
    p <- p + ggplot2::geom_line(
      data = uc,
      ggplot2::aes(x = time, y = cumulative, colour = cell,
                   group = unit_id),
      alpha = 0.28, linewidth = 0.4)
  p <- p +
    ggplot2::geom_point(
      data = obs_band,
      ggplot2::aes(x = time, y = mean, colour = cell, shape = cell),
      size = 2.1) +
    ggplot2::geom_line(
      data = model,
      ggplot2::aes(x = time, y = fitted, colour = cell, linetype = cell),
      linewidth = 1.1) +
    ggplot2::scale_colour_manual(values = pal, name = "Design cell") +
    ggplot2::scale_fill_manual(values = pal, name = "Design cell") +
    ggplot2::scale_linetype_manual(values = gf_linetypes(length(cells)),
                                   name = "Design cell") +
    ggplot2::scale_shape_manual(values = gf_shapes(length(cells)),
                                name = "Design cell") +
    ggplot2::guides(
      fill = "none",
      colour = ggplot2::guide_legend(
        ncol = .gf_legend_ncol(cells),
        override.aes = list(linewidth = 1.1, alpha = 1)),
      linetype = ggplot2::guide_legend(ncol = .gf_legend_ncol(cells)),
      shape = ggplot2::guide_legend(ncol = .gf_legend_ncol(cells))) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(
      x = "Inspection time",
      y = "Cumulative germinated proportion F(t)",
      title = sprintf("Time-to-event model curves (%s)", x$dist),
      subtitle = sprintf("Curves plateau at d (germinable fraction), not at 1; denominator: %s",
                         x$denominator),
      caption = paste0(
        "Thick line: model F(t). Points: observed cell means. ",
        "Thin lines: individual units. ",
        if (!is.null(band))
          sprintf("Band: pointwise %.0f%% percentile band from %d bootstrap refits (%s). ",
                  100 * conf.level, x$boot$B.used, x$boot$context)
        else "No bootstrap band (fewer than 20 stored refits). ",
        {
          not_id <- x$identifiability$cell[!x$identifiability$d_identified]
          if (length(not_id))
            sprintf("d not identified in: %s (report P(t_end)).",
                    paste(not_id, collapse = ", "))
          else ""
        })) +
    gf_theme_publication(base_size)
  tab_d <- GF_table(x, estimands = "d")
  alt <- sprintf(
    paste0("Line chart of model cumulative germinated proportion ",
           "F(t) (y, 0 to 1) against inspection time (x, to t = %s) ",
           "for cell(s) %s, %s time-to-event model with ",
           "never-germinating fraction. Thick lines are model curves ",
           "plateauing at d; points are observed cell means; thin ",
           "lines are individual units%s. Germinable fraction d: %s. ",
           "Full values and identifiability flags in GF_table()."),
    .gf_num(x$last_time), paste(cells, collapse = ", "), x$dist,
    if (!is.null(band))
      sprintf("; shaded band is the pointwise %.0f%% bootstrap percentile band (%d refits, %s)",
              100 * conf.level, x$boot$B.used, x$boot$context)
    else "; no bootstrap band is drawn",
    paste(sprintf("%s %s%s", tab_d$cell,
                  .gf_ci_text(tab_d$estimate, tab_d$ci_lower,
                              tab_d$ci_upper),
                  ifelse(nzchar(tab_d$flag), " (d not identified)", "")),
          collapse = "; "))
  .gf_finish_plot(p, alt, list(model = model, band = band, units = uc,
                               observed = obs_band))
}

## ---- tte_diag -----------------------------------------------------------

#' @export
GF_plot.germinaFlow_tte_diag <- function(x, type = NULL, index = NULL,
                                         estimands = NULL,
                                         conf.level = 0.95,
                                         show_units = TRUE, x_var = NULL,
                                         base_size = 11, ...) {
  tb <- x$turnbull
  cells <- x$design$cells$cell
  tb$cell <- factor(tb$cell, levels = cells)
  grid_t <- exp(seq(log(max(min(tb$time) / 4, 0.01)), log(x$last_time),
                    length.out = 140))
  s <- x$summary
  aft <- do.call(rbind, lapply(seq_len(nrow(s)), function(i)
    data.frame(cell = as.character(s$cell[i]), time = grid_t,
               fitted = if (is.finite(s$aft_median[i]))
                 .gf_aft_cdf(grid_t, log(s$aft_median[i]),
                             s$aft_scale[i], x$dist) else NA_real_,
               stringsAsFactors = FALSE)))
  aft$cell <- factor(aft$cell, levels = cells)
  pal <- gf_palette(length(cells))
  p <- ggplot2::ggplot() +
    ggplot2::geom_step(
      data = tb,
      ggplot2::aes(x = time, y = F_turnbull, colour = cell),
      linewidth = 1.05) +
    ggplot2::geom_line(
      data = aft,
      ggplot2::aes(x = time, y = fitted, colour = cell),
      linetype = "dashed", linewidth = 0.8, na.rm = TRUE) +
    ggplot2::scale_colour_manual(values = pal, name = "Design cell") +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(
      x = "Inspection time", y = "Cumulative germinated proportion",
      title = "Diagnostic: Turnbull NPMLE and no-cure AFT",
      subtitle = sprintf("AFT distribution: %s (dashed, tends to 1)", x$dist),
      caption = "Solid step: Turnbull NPMLE (model-free, units pooled within cell). Dashed: no-cure AFT, which cannot estimate d. Diagnostic only; see GF_tte().") +
    gf_theme_publication(base_size)
  alt <- sprintf(
    paste0("Step chart of cumulative germinated proportion (y, 0 to 1) ",
           "against inspection time (x) for cell(s) %s. Solid steps ",
           "are the Turnbull NPMLE; dashed lines are the no-cure %s ",
           "AFT curves tending to 1. Turnbull F at t_end: %s. ",
           "Diagnostic only; full values in GF_table()."),
    paste(cells, collapse = ", "), x$dist,
    paste(sprintf("%s %s", s$cell, .gf_num(s$turnbull_F_end)),
          collapse = "; "))
  .gf_finish_plot(p, alt, list(turnbull = tb, aft = aft))
}

## ---- compare ------------------------------------------------------------

#' @export
GF_plot.germinaFlow_compare <- function(x, type = NULL, index = NULL,
                                        estimands = NULL, conf.level = 0.95,
                                        show_units = TRUE, x_var = NULL,
                                        base_size = 11, ...) {
  type <- .gf_plot_type(type, c("primary", "difference", "estimands"),
                        "primary")
  if (type == "estimands") {
    tab <- GF_table(x, what = "estimands", estimands = estimands)
    df <- data.frame(label = tab$cell, estimate = tab$estimate,
                     ci_lower = tab$ci_lower, ci_upper = tab$ci_upper,
                     series = tab$cell, facet = tab$estimand,
                     stringsAsFactors = FALSE)
    p <- .gf_forest(
      df, xlab = "Estimate (bootstrap interval; free scale per facet)",
      title = "Per-cell estimands (same bootstrap distribution)",
      caption = "Points/whiskers: estimate and interval from the declared bootstrap distribution; see GF_table() for flags.",
      base_size = base_size)
    alt <- sprintf(
      paste0("Forest plot of per-cell estimands (%s), one facet per ",
             "estimand. Values: %s. Full table in GF_table()."),
      paste(unique(tab$estimand), collapse = ", "),
      paste(sprintf("%s/%s %s", tab$cell, tab$estimand,
                    .gf_ci_text(tab$estimate, tab$ci_lower,
                                tab$ci_upper)), collapse = "; "))
    return(.gf_finish_plot(p, alt, list(table = tab)))
  }
  z <- x$contrasts
  if (!is.null(estimands)) {
    bad <- setdiff(estimands, unique(z$estimand))
    if (length(bad))
      stop("Unknown estimand(s) ", paste0("'", bad, "'", collapse = ", "),
           ". Available: ",
           paste0("'", unique(z$estimand), "'", collapse = ", "), ".",
           call. = FALSE)
    z <- z[z$estimand %in% estimands, , drop = FALSE]
  }
  if (type == "primary") {
    est <- z$primary; lo <- z$primary_ci_lower; hi <- z$primary_ci_upper
    ref <- ifelse(z$primary_type == "difference", 0, 1)
    log_x <- all(z$primary_type != "difference") &&
      all(est > 0) && all(lo > 0, na.rm = TRUE)
    xlab <- if (log_x)
      "Primary contrast (odds ratio / ratio, log scale; reference = 1)"
    else "Primary contrast (reference: 1 for ratios, 0 for differences)"
    facet <- paste0(z$estimand, " (", z$primary_type, ")")
  } else {
    est <- z$difference; lo <- z$difference_ci_lower
    hi <- z$difference_ci_upper; ref <- rep(0, nrow(z)); log_x <- FALSE
    xlab <- "Natural-scale difference, comparator - reference (reference = 0)"
    facet <- z$estimand
  }
  df <- data.frame(label = z$contrast, estimate = est, ci_lower = lo,
                   ci_upper = hi, series = z$estimand, facet = facet,
                   ref = ref,
                   note = ifelse(is.finite(z$p_adjusted),
                     sprintf("p_adj = %s", .gf_num(z$p_adjusted)), ""),
                   stringsAsFactors = FALSE)
  excluded_note <- if (nrow(x$excluded))
    sprintf(" Excluded by the d identifiability guard: %s.",
            paste(sprintf("%s %s vs %s", x$excluded$estimand,
                          x$excluded$comparator, x$excluded$reference),
                  collapse = "; ")) else ""
  p <- .gf_forest(
    df, xlab = xlab,
    title = if (type == "primary") "Pairwise contrasts (primary scale)"
            else "Pairwise contrasts (natural-scale difference)",
    subtitle = sprintf("Family: %d contrast(s); adjustment: %s (%s)",
                       x$family$n_contrasts, x$family$adjust,
                       x$family$family_scope),
    caption = paste0(
      "Points/whiskers: contrast estimate and interval from one declared bootstrap distribution; dashed line is the no-effect reference. p_adj annotated.", excluded_note),
    log_x = log_x, base_size = base_size, colour_name = "Estimand")
  alt <- sprintf(
    paste0("Forest plot of %s pairwise contrasts (%s), one facet per ",
           "estimand, dashed reference line at %s. Values: %s.%s ",
           "Grouping letters are not shown (awaiting a ScottKnottX ",
           "estimands entry point). Full table in GF_table()."),
    type, paste(unique(z$estimand), collapse = ", "),
    if (type == "primary" && log_x) "1 (log scale)"
    else if (type == "difference") "0" else "1 for ratios, 0 for differences",
    paste(sprintf("%s/%s %s, p_adj = %s", z$contrast, z$estimand,
                  .gf_ci_text(est, lo, hi), .gf_num(z$p_adjusted)),
          collapse = "; "),
    excluded_note)
  .gf_finish_plot(p, alt, list(contrasts = z, plotted = df))
}

## ---- bootstrap ----------------------------------------------------------

#' @export
GF_plot.germinaFlow_bootstrap <- function(x, type = NULL, index = NULL,
                                          estimands = NULL,
                                          conf.level = 0.95,
                                          show_units = TRUE, x_var = NULL,
                                          base_size = 11, ...) {
  tab <- GF_table(x, estimands = estimands)
  df <- data.frame(label = tab$cell, estimate = tab$estimate,
                   ci_lower = tab$ci_lower, ci_upper = tab$ci_upper,
                   series = tab$cell, facet = tab$estimand,
                   stringsAsFactors = FALSE)
  p <- .gf_forest(
    df, xlab = "Estimate (bootstrap interval; free scale per facet)",
    title = sprintf("Bootstrap estimands (context: %s)", x$context),
    subtitle = sprintf("Method: %s; B.used = %d, B.failed = %d",
                       x$method, x$B.used, x$B.failed),
    caption = paste0(
      "Resampling unit: ", x$context_definition$resampling_unit, ". ",
      if (!x$inferential)
        "NOT inferential: diagnostic/null distribution only. "
      else "",
      "See GF_table() for what this context measures and does not measure."),
    base_size = base_size)
  alt <- sprintf(
    paste0("Forest plot of bootstrap estimands (%s) per cell/profile, ",
           "context %s, method %s%s. Values: %s. Full table in ",
           "GF_table()."),
    paste(unique(tab$estimand), collapse = ", "), x$context, x$method,
    if (!x$inferential) " (NOT inferential: diagnostic/null only)" else "",
    paste(sprintf("%s/%s %s", tab$cell, tab$estimand,
                  .gf_ci_text(tab$estimate, tab$ci_lower,
                              tab$ci_upper)), collapse = "; "))
  .gf_finish_plot(p, alt, list(table = tab))
}

## ---- hydrothermal -------------------------------------------------------

#' @export
GF_plot.germinaFlow_hydrothermal <- function(x, type = NULL, index = NULL,
                                             estimands = NULL,
                                             conf.level = 0.95,
                                             show_units = TRUE,
                                             x_var = NULL,
                                             base_size = 11, ...) {
  type <- .gf_plot_type(type, c("response", "parameters"), "response")
  if (type == "parameters") {
    tab <- GF_table(x, what = "parameters", estimands = estimands)
    df <- data.frame(
      label = tab$unit,
      estimate = tab$estimate, ci_lower = tab$ci_lower,
      ci_upper = tab$ci_upper,
      series = ifelse(tab$at_bound, "on bound (not identified)",
                      "identified"),
      facet = tab$estimand, stringsAsFactors = FALSE)
    p <- .gf_forest(
      df, xlab = "Parameter estimate (bootstrap interval; free scale per facet)",
      title = sprintf("Hydrothermal-time parameters (%s)", x$model),
      subtitle = sprintf("Engine: drcSeedGerm::%s via drcte::drmte", x$engine),
      caption = "Points/whiskers: estimate and bootstrap interval (resampling experimental units or whole blocks). Parameters on a declared bound are marked and are not identified physiological estimates.",
      base_size = base_size, colour_name = "Identification",
      free_y = TRUE)
    alt <- sprintf(
      paste0("Forest plot of %s model parameters (%s), one facet per ",
             "parameter. Values: %s. Full table with meanings and ",
             "flags in GF_table()."),
      x$model, paste(tab$estimand, collapse = ", "),
      paste(sprintf("%s %s %s%s", tab$estimand,
                    .gf_ci_text(tab$estimate, tab$ci_lower,
                                tab$ci_upper), tab$unit,
                    ifelse(tab$at_bound, " (on bound, not identified)",
                           "")), collapse = "; "))
    return(.gf_finish_plot(p, alt, list(table = tab)))
  }
  env <- x$environment
  has_psi <- !all(is.na(env$psi))
  has_temp <- !all(is.na(env$temp))
  env$x <- if (has_psi) env$psi else env$temp
  env$series <- if (has_psi && has_temp)
    factor(sprintf("T = %g", env$temp),
           levels = sprintf("T = %g", sort(unique(env$temp))))
  else factor("(assay)")
  series_levels <- levels(env$series)
  pal <- gf_palette(length(series_levels))
  xlab <- if (has_psi)
    sprintf("Water potential psi (%s)", x$units_declared$psi)
  else sprintf("Temperature (%s)", x$units_declared$temp)
  p <- ggplot2::ggplot(env, ggplot2::aes(x = x, colour = series,
                                         shape = series,
                                         linetype = series)) +
    ggplot2::geom_line(ggplot2::aes(y = model_final), linewidth = 1.05,
                       na.rm = TRUE) +
    ggplot2::geom_point(ggplot2::aes(y = observed_final), size = 2.6,
                        na.rm = TRUE) +
    ggplot2::scale_colour_manual(values = pal,
                                 name = if (has_psi && has_temp)
                                   "Temperature" else NULL) +
    ggplot2::scale_shape_manual(values = gf_shapes(length(series_levels)),
                                name = if (has_psi && has_temp)
                                  "Temperature" else NULL) +
    ggplot2::scale_linetype_manual(
      values = gf_linetypes(length(series_levels)),
      name = if (has_psi && has_temp) "Temperature" else NULL) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(
      x = xlab, y = "Final germinated proportion",
      title = sprintf("Hydrothermal response (%s model)", x$model),
      subtitle = sprintf("Points: observed mean over units; line: model at t_end (denominator: %s)",
                         x$denominator),
      caption = "Observed final proportion is the mean over experimental units in each environment; the line is the fitted model final proportion. Parameter intervals are in GF_table().") +
    gf_theme_publication(base_size)
  if (length(series_levels) == 1L)
    p <- p + ggplot2::guides(colour = "none", shape = "none",
                             linetype = "none")
  alt <- sprintf(
    paste0("Line and point chart of final germinated proportion ",
           "(y, 0 to 1) against %s (x) for the %s model%s. Points are ",
           "observed means over experimental units; lines are model ",
           "final proportions. Observed/model pairs: %s. Full table ",
           "in GF_table(what = \"environment\")."),
    if (has_psi) "water potential psi" else "temperature", x$model,
    if (has_psi && has_temp)
      sprintf(", one series per temperature (%s)",
              paste(series_levels, collapse = ", ")) else "",
    paste(sprintf("%s = %g: observed %s, model %s (n = %d units)",
                  if (has_psi) "psi" else "T", env$x,
                  .gf_num(env$observed_final),
                  .gf_num(env$model_final), env$n_units),
          collapse = "; "))
  .gf_finish_plot(p, alt, list(environment = env))
}

## ---- vigor --------------------------------------------------------------

#' @export
GF_plot.germinaFlow_vigor <- function(x, type = NULL, index = NULL,
                                      estimands = NULL, conf.level = 0.95,
                                      show_units = TRUE, x_var = NULL,
                                      base_size = 11, ...) {
  type <- .gf_plot_type(type, c("index", "joint", "correlations"),
                        "index")
  if (type == "correlations") {
    tab <- GF_table(x, what = "correlations")
    df <- data.frame(label = paste0(tab$trait_1, " x ", tab$trait_2),
                     estimate = tab$estimate, ci_lower = tab$ci_lower,
                     ci_upper = tab$ci_upper, series = tab$scope,
                     facet = tab$scope, ref = 0,
                     stringsAsFactors = FALSE)
    p <- .gf_forest(
      df, xlab = "Pearson correlation between experimental units (reference = 0)",
      title = "Between-unit trait correlations",
      caption = "Points/whiskers: correlation and Fisher-z interval over experimental units (seedlings are not replicates).",
      xlim = c(-1, 1), base_size = base_size, colour_name = "Scope")
    alt <- sprintf(
      paste0("Forest plot of between-unit Pearson trait correlations ",
             "(x, -1 to 1, reference line at 0), pooled and ",
             "cell-centred. Values: %s. Full table in ",
             "GF_table(what = \"correlations\")."),
      paste(sprintf("%s %s (n = %d units)", tab$cell,
                    .gf_ci_text(tab$estimate, tab$ci_lower,
                                tab$ci_upper), tab$n_units),
            collapse = "; "))
    return(.gf_finish_plot(p, alt, list(table = tab)))
  }
  if (type == "joint") {
    if (is.null(x$joint))
      stop("This vigor object has no joint table: supply the ",
           "germination `data` object (and optionally `tte`/`indices`) ",
           "to GF_vigor(), or use type = \"index\".", call. = FALSE)
    j <- x$joint
    xcol <- if ("capacity_d" %in% names(j)) "capacity_d"
            else "germinability_pct"
    xlab <- if (xcol == "capacity_d")
      "Capacity d (germinable fraction, GF_tte)"
    else "Germinability (%)"
    j$cell <- factor(j$cell, levels = unique(j$cell))
    j$xval <- j[[xcol]]
    lo <- paste0(xcol, "_ci_lower"); hi <- paste0(xcol, "_ci_upper")
    j$xlo <- if (lo %in% names(j)) j[[lo]] else NA_real_
    j$xhi <- if (hi %in% names(j)) j[[hi]] else NA_real_
    pal <- gf_palette(nlevels(j$cell))
    p <- ggplot2::ggplot(
      j, ggplot2::aes(x = xval, y = vigor_index,
                      colour = cell, shape = cell))
    xr <- diff(range(c(j$xval, j$xlo, j$xhi), na.rm = TRUE))
    yr <- diff(range(c(j$vigor_index, j$vigor_index_ci_lower,
                       j$vigor_index_ci_upper), na.rm = TRUE))
    if (!is.finite(xr) || xr == 0) xr <- 1
    if (!is.finite(yr) || yr == 0) yr <- 1
    if (any(is.finite(j$xlo)))
      p <- p + ggplot2::geom_errorbar(
        ggplot2::aes(xmin = xlo, xmax = xhi),
        orientation = "y", width = 0.025 * yr, na.rm = TRUE)
    p <- p +
      ggplot2::geom_errorbar(
        ggplot2::aes(ymin = vigor_index_ci_lower,
                     ymax = vigor_index_ci_upper),
        width = 0.025 * xr, na.rm = TRUE) +
      ggplot2::scale_x_continuous(
        expand = ggplot2::expansion(mult = 0.14)) +
      ggplot2::scale_y_continuous(
        expand = ggplot2::expansion(mult = c(0.08, 0.14))) +
      ggplot2::guides(
        colour = ggplot2::guide_legend(
          ncol = .gf_legend_ncol(levels(j$cell))),
        shape = ggplot2::guide_legend(
          ncol = .gf_legend_ncol(levels(j$cell)))) +
      ggplot2::geom_point(size = 3, na.rm = TRUE) +
      ggplot2::geom_text(
        ggplot2::aes(label = cell), vjust = -0.9, size = 3.2,
        check_overlap = TRUE, show.legend = FALSE) +
      ggplot2::scale_colour_manual(values = pal, name = "Design cell") +
      ggplot2::scale_shape_manual(values = gf_shapes(nlevels(j$cell)),
                                  name = "Design cell") +
      ggplot2::labs(
        x = xlab, y = "Vigor index (cell mean)",
        title = "Joint germination capacity and seedling vigor",
        caption = "Points are design cells; crossbars are between-unit intervals. Labels may be hidden where cells overlap; GF_table(what = \"joint\") is authoritative.") +
      gf_theme_publication(base_size)
    alt <- sprintf(
      paste0("Scatter plot of cell-mean vigor index (y) against %s ",
             "(x), one labelled point per design cell with between-unit ",
             "interval crossbars. Values: %s. Full table in ",
             "GF_table(what = \"joint\")."),
      xlab,
      paste(sprintf("%s: %s = %s, vigor = %s", j$cell, xcol,
                    .gf_num(j[[xcol]]), .gf_num(j$vigor_index)),
            collapse = "; "))
    return(.gf_finish_plot(p, alt, list(joint = j)))
  }
  tab <- GF_table(x, estimands = if (!is.null(estimands)) estimands
                  else if (!is.null(index)) index else "vigor_index")
  multi <- length(unique(tab$estimand)) > 1L
  df <- data.frame(label = tab$cell, estimate = tab$estimate,
                   ci_lower = tab$ci_lower, ci_upper = tab$ci_upper,
                   series = tab$cell, stringsAsFactors = FALSE)
  if (multi) df$facet <- paste0(tab$estimand, " -- ", tab$label)
  p <- .gf_forest(
    df,
    xlab = if (multi) "Cell mean (between-unit interval; free scale per facet)"
           else sprintf("%s (%s) -- cell mean (between-unit interval)",
                        tab$label[1L], tab$unit[1L]),
    title = if (multi) "Seedling vigor indices by design cell"
            else sprintf("Vigor index: %s", tab$estimand[1L]),
    subtitle = sprintf("Lengths in %s, aggregated to the experimental unit",
                       x$length_unit),
    caption = "Points: mean over experimental units (seedlings are not replicates). Whiskers: between-unit bootstrap interval; undefined indices are NA in GF_table().",
    base_size = base_size)
  alt <- sprintf(
    paste0("Forest plot of %s by design cell. Points are cell means ",
           "over experimental units with between-unit intervals. ",
           "Values: %s. Full table in GF_table()."),
    if (multi) paste(unique(tab$estimand), collapse = ", ")
    else sprintf("%s (%s)", tab$estimand[1L], tab$label[1L]),
    paste(sprintf("%s/%s %s (n = %d, defined %d)", tab$cell,
                  tab$estimand,
                  .gf_ci_text(tab$estimate, tab$ci_lower, tab$ci_upper),
                  tab$n_units, tab$n_defined), collapse = "; "))
  .gf_finish_plot(p, alt, list(table = tab))
}

## ---- power --------------------------------------------------------------

#' @export
GF_plot.germinaFlow_power <- function(x, type = NULL, index = NULL,
                                      estimands = NULL, conf.level = 0.95,
                                      show_units = TRUE, x_var = NULL,
                                      base_size = 11, ...) {
  x_var <- if (is.null(x_var)) "units_per_cell" else
    match.arg(x_var, c("units_per_cell", "seeds_per_unit", "duration"))
  z <- x$table
  others <- setdiff(c("units_per_cell", "seeds_per_unit", "duration"),
                    x_var)
  z$x <- z[[x_var]]
  z$series <- apply(z[, others, drop = FALSE], 1L, function(r)
    paste(sprintf("%s = %s", others, format(r, trim = TRUE)),
          collapse = ", "))
  z$series <- factor(z$series, levels = unique(z$series))
  tab <- GF_table(x)
  z$recommended <- tab$recommended
  pal <- gf_palette(nlevels(z$series))
  xlab <- switch(x_var,
    units_per_cell = "Experimental units per cell",
    seeds_per_unit = "Seeds per experimental unit",
    duration = "Assay duration (last inspection time)")
  ylab <- if (x$decision$criterion == "power") "Power"
          else "Precision success rate"
  p <- ggplot2::ggplot(z, ggplot2::aes(x = x, y = power, colour = series,
                                       shape = series, linetype = series)) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = mc_lower, ymax = mc_upper, fill = series),
      alpha = 0.15, colour = NA) +
    ggplot2::geom_hline(yintercept = x$decision$target_power,
                        linetype = "dashed", colour = "grey35",
                        linewidth = 0.6) +
    ggplot2::geom_line(linewidth = 1.05) +
    ggplot2::geom_point(size = 2.6) +
    ggplot2::scale_colour_manual(values = pal, name = "Scenario") +
    ggplot2::scale_fill_manual(values = pal, name = "Scenario") +
    ggplot2::scale_shape_manual(values = gf_shapes(nlevels(z$series)),
                                name = "Scenario") +
    ggplot2::scale_linetype_manual(
      values = gf_linetypes(nlevels(z$series)), name = "Scenario") +
    ggplot2::guides(
      fill = "none",
      colour = ggplot2::guide_legend(
        ncol = .gf_legend_ncol(levels(z$series)),
        override.aes = list(alpha = 1)),
      shape = ggplot2::guide_legend(
        ncol = .gf_legend_ncol(levels(z$series))),
      linetype = ggplot2::guide_legend(
        ncol = .gf_legend_ncol(levels(z$series)))) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(
      x = xlab, y = ylab,
      title = sprintf("%s by %s", ylab, xlab),
      subtitle = sprintf("Decision: %s on %s; NREP = %d per scenario",
                         x$decision$method, x$decision$estimand,
                         x$cost$NREP),
      caption = sprintf(
        "Ribbon: Monte Carlo interval (Clopper-Pearson, %.0f%%). Dashed line: target %.2f. Failed replicates count as non-rejections.%s",
        100 * x$decision$conf.level, x$decision$target_power,
        if (any(z$recommended))
          " Ringed point: recommended scenario." else "")) +
    gf_theme_publication(base_size)
  if (any(z$recommended))
    p <- p + ggplot2::geom_point(
      data = z[z$recommended, , drop = FALSE],
      ggplot2::aes(x = x, y = power), shape = 21, size = 5.5,
      stroke = 1.1, colour = "black", fill = NA, inherit.aes = FALSE)
  alt <- sprintf(
    paste0("Line chart of %s (y, 0 to 1) against %s (x), one series ",
           "per scenario combination (%s), with Monte Carlo interval ",
           "ribbons and a dashed target line at %.2f. Values: %s. ",
           "Recommendation: %s Full table in GF_table()."),
    tolower(ylab), tolower(xlab),
    paste(levels(z$series), collapse = "; "),
    x$decision$target_power,
    paste(sprintf("%s, %s = %g: %s", z$series, x_var, z$x,
                  .gf_ci_text(z$power, z$mc_lower, z$mc_upper)),
          collapse = "; "),
    x$recommendation$note)
  .gf_finish_plot(p, alt, list(table = z))
}

## Alt text and saving ------------------------------------------------------

#' Retrieve the alt text of a germinaFlow plot
#'
#' Returns the alternative text generated by [GF_plot()] from the data
#' the figure draws. The text is stored in the ggplot labels
#' (`labs(alt = ...)`) and as the `gf_alt_text` attribute, so it
#' survives adding layers or themes with `+`; [GF_save_plot()] writes
#' it to a sidecar `.alt.txt` file next to the figure. Passing a
#' germinaFlow object instead of a plot first draws the default
#' `GF_plot()` figure for it (extra arguments are passed on), so the
#' alt text always describes an actual figure.
#'
#' @param plot A ggplot object returned by [GF_plot()] (or a
#'   germinaFlow object, or a list of plots).
#' @param ... Passed to [GF_plot()] when `plot` is a germinaFlow
#'   object.
#' @return A single character string, a list of strings for a list of
#'   plots, or `NULL` when the plot carries no alt text (e.g. a plot
#'   not made by `GF_plot()`).
#'
#' @examples
#' ## ---- Example 1 (ecological / dormancy): alt text of the
#' ## cumulative-curve figure, generated from the data drawn.
#' set.seed(20261214)
#' eco <- do.call(rbind, lapply(
#'   c(control = 0.25, scarified = 0.80), function(d)
#'   do.call(rbind, lapply(1:6, function(u) {
#'     g <- rbinom(1, 25, d)
#'     tt <- ceiling(rlnorm(g, log(5), 0.4))
#'     data.frame(unit = u, time = 1:14,
#'                count = tabulate(tt[tt <= 14], nbins = 14), n_seeds = 25)
#'   }))))
#' eco$treatment <- rep(c("control", "scarified"), each = 6 * 14)
#' eco$unit_id <- paste(eco$treatment, eco$unit, sep = "-")
#' gf_eco <- GF_data(eco[, c("unit_id", "treatment", "time", "count",
#'                           "n_seeds")], design = ~ treatment)
#' GF_plot_alt_text(GF_plot(gf_eco))
#'
#' ## ---- Example 2 (agronomic): alt text survives adding a title,
#' ## and can be requested straight from the object.
#' idx_eco <- GF_indices(gf_eco, B = 99, seed = 1)
#' p <- GF_plot(idx_eco, index = "grp") +
#'   ggplot2::ggtitle("Seed lots: germinability")
#' GF_plot_alt_text(p)
#' GF_plot_alt_text(idx_eco, index = "t50")
#'
#' ## ---- Example 3 (diagnostic, known truth): a plot not made by
#' ## GF_plot() carries no alt text.
#' p_plain <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3),
#'                            ggplot2::aes(x, y)) + ggplot2::geom_point()
#' GF_plot_alt_text(p_plain)
#'
#' @export
GF_plot_alt_text <- function(plot, ...) {
  if (inherits(plot, "ggplot")) {
    alt <- plot$labels$alt
    if (is.null(alt) || !length(alt) || !nzchar(alt))
      alt <- attr(plot, "gf_alt_text")
    if (is.null(alt) || !length(alt) || !nzchar(alt)) return(NULL)
    return(alt)
  }
  if (is.list(plot) && !inherits(plot, "germinaFlow_data") &&
      length(plot) && all(vapply(plot, inherits, logical(1), "ggplot")))
    return(lapply(plot, GF_plot_alt_text))
  if (inherits(plot, c("germinaFlow_data", "germinaFlow_preflight",
                       "germinaFlow_indices", "germinaFlow_curve",
                       "germinaFlow_tte", "germinaFlow_tte_diag",
                       "germinaFlow_compare", "germinaFlow_bootstrap",
                       "germinaFlow_hydrothermal", "germinaFlow_vigor",
                       "germinaFlow_power")))
    return(GF_plot_alt_text(GF_plot(plot, ...)))
  stop("`plot` must be a ggplot object returned by GF_plot() or a ",
       "germinaFlow object.", call. = FALSE)
}

#' Save a germinaFlow plot for publication
#'
#' PDF and SVG are written as vector graphics (the `dpi` argument is
#' ignored for them). Raster formats (PNG, TIFF, JPEG) default to 600
#' dpi; use `dpi = 300` when the journal asks for 300. The requested
#' resolution is written into the file metadata where the device
#' supports it (PNG `pHYs` chunk, TIFF resolution tags), so a 7 x 5 in
#' figure at 600 dpi is stored as 4200 x 3000 px. JPEG files written
#' by the R jpeg device carry no dpi metadata (only the pixel
#' dimensions are exact), so prefer PNG or TIFF when the journal
#' checks dpi from the file. Recommended sizes follow the usual
#' journal columns: 3.5 in (89 mm, single column) or 7 in (178 mm,
#' double column) wide.
#'
#' When the plot was made by [GF_plot()] it carries alt text (see
#' [GF_plot_alt_text()]); with `alt.text = TRUE` (the default) that
#' text is written to a sidecar file next to the figure with the same
#' base name and the suffix `.alt.txt` (e.g. `figure.png` ->
#' `figure.alt.txt`), for submission alongside the figure or for
#' screen-reader use. Vector formats do not embed alt text in the
#' file itself; the sidecar is the accessible copy. If the plot
#' carries no alt text, a warning is issued and no sidecar is written.
#'
#' @param plot A ggplot object returned by [GF_plot()].
#' @param filename Output filename; the extension selects the format
#'   (`.png`, `.pdf`, `.svg`, `.tiff`, `.jpg`, ...).
#' @param width,height Dimensions.
#' @param units Units used by `ggplot2::ggsave()`.
#' @param dpi Raster resolution (300 or 600 for journals).
#' @param alt.text Write the plot alt text to a sidecar `.alt.txt`
#'   file when the plot carries one.
#' @param ... Additional arguments passed to `ggplot2::ggsave()`.
#' @return The filename, invisibly.
#'
#' @examples
#' ## ---- Example 1 (ecological / dormancy): save the cumulative
#' ## curves as PNG at 300 dpi, with the .alt.txt sidecar.
#' set.seed(20261214)
#' eco <- do.call(rbind, lapply(
#'   c(control = 0.25, scarified = 0.80), function(d)
#'   do.call(rbind, lapply(1:6, function(u) {
#'     g <- rbinom(1, 25, d)
#'     tt <- ceiling(rlnorm(g, log(5), 0.4))
#'     data.frame(unit = u, time = 1:14,
#'                count = tabulate(tt[tt <= 14], nbins = 14), n_seeds = 25)
#'   }))))
#' eco$treatment <- rep(c("control", "scarified"), each = 6 * 14)
#' eco$unit_id <- paste(eco$treatment, eco$unit, sep = "-")
#' gf_eco <- GF_data(eco[, c("unit_id", "treatment", "time", "count",
#'                           "n_seeds")], design = ~ treatment)
#' f <- file.path(tempdir(), "eco-curves.png")
#' GF_save_plot(GF_plot(gf_eco), f, dpi = 300)
#' file.exists(f)
#' file.exists(sub("\\.png$", ".alt.txt", f))
#'
#' ## ---- Example 2 (agronomic): save an index forest as PDF
#' ## (vector; dpi is ignored) with the sidecar.
#' idx_eco <- GF_indices(gf_eco, B = 99, seed = 1)
#' f_pdf <- file.path(tempdir(), "eco-grp.pdf")
#' GF_save_plot(GF_plot(idx_eco, index = "grp"), f_pdf)
#' file.exists(f_pdf)
#' file.exists(sub("\\.pdf$", ".alt.txt", f_pdf))
#'
#' ## ---- Example 3 (diagnostic, known truth): `alt.text = FALSE`
#' ## writes no sidecar, and SVG is vector like PDF.
#' f_svg <- file.path(tempdir(), "eco-grp.svg")
#' GF_save_plot(GF_plot(idx_eco, index = "t50"), f_svg,
#'              alt.text = FALSE)
#' file.exists(f_svg)
#' file.exists(sub("\\.svg$", ".alt.txt", f_svg))
#'
#' @export
GF_save_plot <- function(plot, filename, width = 7, height = 5,
                         units = "in", dpi = 600, alt.text = TRUE, ...) {
  if (!inherits(plot, "ggplot"))
    stop("`plot` must be a ggplot object returned by GF_plot().",
         call. = FALSE)
  if (!is.character(filename) || length(filename) != 1L ||
      !nzchar(filename))
    stop("`filename` must be a single output filename.", call. = FALSE)
  ggplot2::ggsave(filename = filename, plot = plot, width = width,
                  height = height, units = units, dpi = dpi, ...)
  if (isTRUE(alt.text)) {
    alt <- GF_plot_alt_text(plot)
    if (is.character(alt) && length(alt) == 1L && nzchar(alt)) {
      alt_file <- paste0(tools::file_path_sans_ext(filename), ".alt.txt")
      writeLines(alt, con = alt_file)
    } else {
      warning("This plot carries no GF_plot() alt text, so no .alt.txt ",
              "sidecar was written.", call. = FALSE)
    }
  }
  invisible(filename)
}

## plot() methods delegate to GF_plot() -------------------------------------
## Decision (documented in ?GF_plot): one figure implementation, two
## entry points. plot(x) is the familiar S3 route; GF_plot(x, type=)
## exposes the figure-type choices.

#' @rdname GF_plot
#' @export
plot.germinaFlow_data <- function(x, ...) GF_plot(x, ...)

#' @rdname GF_plot
#' @export
plot.germinaFlow_preflight <- function(x, ...) GF_plot(x, ...)

#' @rdname GF_plot
#' @export
plot.germinaFlow_indices <- function(x, index = "grp", ...)
  GF_plot(x, index = index, ...)

#' @rdname GF_plot
#' @export
plot.germinaFlow_curve <- function(x, ...) GF_plot(x, ...)

#' @rdname GF_plot
#' @export
plot.germinaFlow_tte <- function(x, ...) GF_plot(x, ...)

#' @rdname GF_plot
#' @export
plot.germinaFlow_tte_diag <- function(x, ...) GF_plot(x, ...)

#' @rdname GF_plot
#' @export
plot.germinaFlow_compare <- function(x, ...) GF_plot(x, ...)

#' @rdname GF_plot
#' @export
plot.germinaFlow_bootstrap <- function(x, ...) GF_plot(x, ...)

#' @rdname GF_plot
#' @export
plot.germinaFlow_hydrothermal <- function(x, ...) GF_plot(x, ...)

#' @rdname GF_plot
#' @export
plot.germinaFlow_vigor <- function(x, ...) GF_plot(x, ...)

#' @rdname GF_plot
#' @export
plot.germinaFlow_power <- function(x, ...) GF_plot(x, ...)
