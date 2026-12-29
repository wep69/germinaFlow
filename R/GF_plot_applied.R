## ---- hydrothermal -------------------------------------------------------

#' @export
GF_plot.germinaFlow_hydrothermal <- function(x, type = NULL, index = NULL,
                                             estimands = NULL,
                                             conf.level = 0.95,
                                             show_units = TRUE,
                                             x_var = NULL,
                                             base_size = 11, color = NULL, ...) {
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
    return(.gf_finish_plot(p, alt, list(table = tab), color = color))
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
  pal <- gf_palette(length(series_levels), color = color)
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
  .gf_finish_plot(p, alt, list(environment = env), color = color)
}

## ---- vigor --------------------------------------------------------------

#' @export
GF_plot.germinaFlow_vigor <- function(x, type = NULL, index = NULL,
                                      estimands = NULL, conf.level = 0.95,
                                      show_units = TRUE, x_var = NULL,
                                      base_size = 11, color = NULL, ...) {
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
    return(.gf_finish_plot(p, alt, list(table = tab), color = color))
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
    pal <- gf_palette(nlevels(j$cell), color = color)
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
    return(.gf_finish_plot(p, alt, list(joint = j), color = color))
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
    base_size = base_size, color = color)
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
  .gf_finish_plot(p, alt, list(table = tab), color = color)
}

## ---- power --------------------------------------------------------------

#' @export
GF_plot.germinaFlow_power <- function(x, type = NULL, index = NULL,
                                      estimands = NULL, conf.level = 0.95,
                                      show_units = TRUE, x_var = NULL,
                                      base_size = 11, color = NULL, ...) {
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
  pal <- gf_palette(nlevels(z$series), color = color)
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
  .gf_finish_plot(p, alt, list(table = z), color = color)
}

