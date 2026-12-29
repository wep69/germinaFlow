## ---- tte ----------------------------------------------------------------

#' @export
GF_plot.germinaFlow_tte <- function(x, type = NULL, index = NULL,
                                    estimands = NULL, conf.level = 0.95,
                                    show_units = TRUE, x_var = NULL,
                                    base_size = 11, color = NULL, ...) {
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
      base_size = base_size, color = color)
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
    return(.gf_finish_plot(p, alt, list(table = tab), color = color))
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
  pal <- gf_palette(length(cells), color = color)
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
                               observed = obs_band), color = color)
}

## ---- tte_diag -----------------------------------------------------------

#' @export
GF_plot.germinaFlow_tte_diag <- function(x, type = NULL, index = NULL,
                                         estimands = NULL,
                                         conf.level = 0.95,
                                         show_units = TRUE, x_var = NULL,
                                         base_size = 11, color = NULL, ...) {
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
  pal <- gf_palette(length(cells), color = color)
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
  .gf_finish_plot(p, alt, list(turnbull = tb, aft = aft), color = color)
}

## ---- compare ------------------------------------------------------------

#' @export
GF_plot.germinaFlow_compare <- function(x, type = NULL, index = NULL,
                                        estimands = NULL, conf.level = 0.95,
                                        show_units = TRUE, x_var = NULL,
                                        base_size = 11, color = NULL, ...) {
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
      base_size = base_size, color = color)
    alt <- sprintf(
      paste0("Forest plot of per-cell estimands (%s), one facet per ",
             "estimand. Values: %s. Full table in GF_table()."),
      paste(unique(tab$estimand), collapse = ", "),
      paste(sprintf("%s/%s %s", tab$cell, tab$estimand,
                    .gf_ci_text(tab$estimate, tab$ci_lower,
                                tab$ci_upper)), collapse = "; "))
    return(.gf_finish_plot(p, alt, list(table = tab), color = color))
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
           "Grouping letters are not drawn on this contrast plot; ",
           "when requested they are computed via ",
           "ScottKnottX::SK_estimands() and reported in the compare ",
           "object. Full table in GF_table()."),
    type, paste(unique(z$estimand), collapse = ", "),
    if (type == "primary" && log_x) "1 (log scale)"
    else if (type == "difference") "0" else "1 for ratios, 0 for differences",
    paste(sprintf("%s/%s %s, p_adj = %s", z$contrast, z$estimand,
                  .gf_ci_text(est, lo, hi), .gf_num(z$p_adjusted)),
          collapse = "; "),
    excluded_note)
  .gf_finish_plot(p, alt, list(contrasts = z, plotted = df), color = color)
}

## ---- bootstrap ----------------------------------------------------------

#' @export
GF_plot.germinaFlow_bootstrap <- function(x, type = NULL, index = NULL,
                                          estimands = NULL,
                                          conf.level = 0.95,
                                          show_units = TRUE, x_var = NULL,
                                          base_size = 11, color = NULL, ...) {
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
    base_size = base_size, color = color)
  alt <- sprintf(
    paste0("Forest plot of bootstrap estimands (%s) per cell/profile, ",
           "context %s, method %s%s. Values: %s. Full table in ",
           "GF_table()."),
    paste(unique(tab$estimand), collapse = ", "), x$context, x$method,
    if (!x$inferential) " (NOT inferential: diagnostic/null only)" else "",
    paste(sprintf("%s/%s %s", tab$cell, tab$estimand,
                  .gf_ci_text(tab$estimate, tab$ci_lower,
                              tab$ci_upper)), collapse = "; "))
  .gf_finish_plot(p, alt, list(table = tab), color = color)
}

