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
#' @param color Colour choice: `NULL` (Okabe-Ito default), a single
#'   colour name/hex (single series only), a vector of colours (never
#'   recycled), or a palette name (`"viridis"`, `"magma"`, `"plasma"`,
#'   `"inferno"`, `"cividis"`, `"brewer_dark2"`, `"brewer_set2"`,
#'   `"brewer_paired"`, `"brewer_blues"`, `"brewer_reds"`, `"grey"`).
#'   The choice is recorded in the `gf_plot_info` attribute and
#'   declared in the alt text; colour is never the only encoding.
#' @param base_size Base font size in points.
#' @return A ggplot2 theme object.
#' @keywords internal
#' @noRd
gf_theme_publication <- function(base_size = 11) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_line(colour = "#E5E5E5", linewidth = 0.35),
      panel.grid.major.x = ggplot2::element_blank(),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.title = ggplot2::element_text(face = "bold", hjust = 0),
      plot.subtitle = ggplot2::element_text(colour = "#333333"),
      strip.background = ggplot2::element_rect(fill = "#EDF3F8", colour = NA),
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
.gf_finish_plot <- function(p, alt, data_list, color = NULL) {
  spec <- gf_color_spec(color)
  alt <- paste0(alt, " Colour: ", spec$label, ".")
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
  attr(p, "gf_plot_info") <- list(color = spec, alt_text = alt)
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
.gf_curve_layers <- function(unit_curves, band, show_units = TRUE, color = NULL) {
  cells <- levels(unit_curves$cell)
  pal <- gf_palette(length(cells), color = color)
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
                       colour_name = NULL, free_y = FALSE, color = NULL) {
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
  pal <- gf_palette(nlevels(df$series), color = color)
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

