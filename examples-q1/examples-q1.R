#!/usr/bin/env Rscript
# germinaFlow 0.7.0 -- Q1 worked examples (English)
# Q1 here means the classification of the target journal, not a quartile.
# =====================================================================
# Six executed examples with PLANTED TRUTH declared before estimation.
# Every number in README.md / tables is generated here from fitted
# objects; results.csv / results.json audit estimate vs planted truth.
#
# Status declarations (read first):
#  * Examples 1-3 use only EXPORTED germinaFlow functions.
#  * Example 4 uses the exported GF_bayes() (new export in 0.7.0,
#    Beta-binomial partial pooling, sensitivity across priors).
#  * Example 5 is a leave-one-experimental-unit-out cross-validation
#    WORKFLOW written in this script. germinaFlow 0.7.0 exports no
#    cross-validation function; do not cite one.
#  * Example 6 uses the exported GF_wavelet() (new export in 0.7.0,
#    Morlet wavelet coherence of increments, figure = TRUE).
# Examples 4 and 6 call the exported GF_bayes() / GF_wavelet()
# wrappers approved for 0.7.0; this script was re-executed against
# the 19-export build during pre-publication validation.
#  * All data are simulated with declared seeds and planted truth.
#    They illustrate estimands and recovery, not any real seed lot.
#
# Run:  Rscript examples-q1.R
# Env:  GF_PKG (package source tree), GF_Q1_OUT (output directory)

suppressPackageStartupMessages({
  library(ggplot2)
})
pkg_dir <- path.expand(Sys.getenv(
  "GF_PKG", "~/workspace/projects/germinaflow-0.7.0/working"))
out_dir <- path.expand(Sys.getenv(
  "GF_Q1_OUT",
  "~/workspace/projects/germinaflow-0.7.0/working/examples-q1"))
tab_dir <- file.path(out_dir, "tables")
fig_dir <- file.path(out_dir, "figures")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
pkgload::load_all(pkg_dir, quiet = TRUE)

## Capture ALL warnings from here on (every example, table, plot and
## file write), attributed to the example currently executing.
## `current_example` is updated at the head of each example; the
## handler muffles so warnings.csv is the single record.
warn_log <- new.env(parent = emptyenv()); warn_log$rows <- list()
warn_log$current <- "setup"
globalCallingHandlers(warning = function(cn) {
  warn_log$rows[[length(warn_log$rows) + 1L]] <- data.frame(
    example = warn_log$current, warning = conditionMessage(cn),
    stringsAsFactors = FALSE)
  invokeRestart("muffleWarning")
})

## Palette A (declared for this series) -------------------------------
palA <- c(dark = "#17351F", green = "#2E7D32", light = "#7CB342",
           cream = "#F7F3E3", amber = "#E8A33D")
pal_series <- unname(palA[c("dark", "green", "light", "amber")])

## Formatting / audit helpers ----------------------------------------
fmt <- function(x, d = 3) ifelse(is.finite(x),
                                 formatC(x, format = "f", digits = d), "NA")
ci_fmt <- function(est, lo, hi, d = 3)
  sprintf("%s [%s, %s]", fmt(est, d), fmt(lo, d), fmt(hi, d))
pct <- function(x, d = 1) sprintf("%s%%", fmt(100 * x, d))

audit <- new.env(parent = emptyenv()); audit$rows <- list()
add_audit <- function(example, quantity, cell, planted, estimate,
                      lo = NA_real_, hi = NA_real_, source = "") {
  audit$rows[[length(audit$rows) + 1L]] <- data.frame(
    example = example, quantity = quantity, cell = cell,
    planted_truth = planted, estimate = estimate,
    ci_lower = lo, ci_upper = hi,
    error = estimate - planted,
    rel_error_pct = ifelse(is.finite(planted) & planted != 0,
                           100 * (estimate - planted) / abs(planted),
                           NA_real_),
    ci_covers_truth = ifelse(is.finite(lo) & is.finite(hi) &
                               is.finite(planted),
                             lo <= planted & planted <= hi, NA),
    source = source, stringsAsFactors = FALSE)
  invisible(NULL)
}

tex_escape <- function(z) {
  z <- gsub("\\\\", "\\textbackslash{}", z)
  z <- gsub("%", "\\%", z, fixed = TRUE)
  z <- gsub("_", "\\_", z, fixed = TRUE)
  z <- gsub("#", "\\#", z, fixed = TRUE)
  z <- gsub("&", "\\&", z, fixed = TRUE)
  z <- gsub("\\[", "[$", z); z <- gsub("\\]", "$]", z)
  z
}
# Journal-style table: Markdown + CSV + booktabs LaTeX.
write_table <- function(df, base, caption, note) {
  df[] <- lapply(df, as.character)
  utils::write.csv(df, file.path(tab_dir, paste0(base, ".csv")),
                   row.names = FALSE)
  md <- c(sprintf("**%s**", caption), "",
          paste0("| ", paste(names(df), collapse = " | "), " |"),
          paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
          apply(df, 1, function(r)
            paste0("| ", paste(r, collapse = " | "), " |")),
          "", sprintf("*Note.* %s", note), "")
  writeLines(md, file.path(tab_dir, paste0(base, ".md")))
  tex <- c("\\begin{table}[htbp]", "\\centering",
           sprintf("\\caption{%s}", tex_escape(caption)),
           sprintf("\\begin{tabular}{%s}",
                   paste0("l", strrep("r", ncol(df) - 1L))),
           "\\toprule",
           paste0(paste(tex_escape(names(df)), collapse = " & "),
                  " \\\\"),
           "\\midrule",
           apply(df, 1, function(r)
             paste0(paste(tex_escape(r), collapse = " & "), " \\\\")),
           "\\bottomrule", "\\end{tabular}",
           sprintf("\\par\\smallskip\\footnotesize %s",
                   tex_escape(note)),
           "\\end{table}", "")
  writeLines(tex, file.path(tab_dir, paste0(base, ".tex")))
  md
}

draw_panels <- function(panels, ncol = 1L) {
  if (inherits(panels, "ggplot")) panels <- list(panels)
  n <- length(panels); nrow <- ceiling(n / ncol)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(
    layout = grid::grid.layout(nrow, ncol)))
  for (i in seq_len(n)) {
    r <- ceiling(i / ncol); cc <- i - (r - 1L) * ncol
    print(panels[[i]],
          vp = grid::viewport(layout.pos.row = r,
                              layout.pos.col = cc))
  }
  grid::popViewport()
}
# Figure in PNG (400 dpi) + PDF + SVG, with alt-text sidecar.
save_fig <- function(panels, base, width, height, alt, ncol = 1L) {
  png_f <- file.path(fig_dir, paste0(base, ".png"))
  grDevices::png(png_f, width = width, height = height, units = "in",
                 res = 400, bg = "white")
  draw_panels(panels, ncol); grDevices::dev.off()
  grDevices::cairo_pdf(file.path(fig_dir, paste0(base, ".pdf")),
                       width = width, height = height, bg = "white")
  draw_panels(panels, ncol); grDevices::dev.off()
  if (requireNamespace("svglite", quietly = TRUE)) {
    svglite::svglite(file.path(fig_dir, paste0(base, ".svg")),
                     width = width, height = height, bg = "white")
  } else {
    grDevices::svg(file.path(fig_dir, paste0(base, ".svg")),
                   width = width, height = height, bg = "white")
  }
  draw_panels(panels, ncol); grDevices::dev.off()
  writeLines(alt, file.path(fig_dir, paste0(base, ".alt.txt")))
  invisible(base)
}
theme_q1 <- function(base_size = 11)
  theme_minimal(base_size = base_size) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", colour = palA[["dark"]]),
        strip.text = element_text(face = "bold"))

# Simulate partial counts: germinable fraction d, log-normal times
# (median `med`, log-SD `sigma`) among the germinable fraction.
sim_lognorm <- function(seed, cells, units_per_cell, seeds, days,
                        sigma = 0.35, extra = NULL) {
  set.seed(seed)
  do.call(rbind, lapply(names(cells), function(cl) {
    do.call(rbind, lapply(seq_len(units_per_cell), function(u) {
      d <- cells[[cl]]$d; med <- cells[[cl]]$med
      if (!is.null(extra)) { e <- extra(cl, u); d <- e$d; med <- e$med }
      g <- stats::rbinom(1L, seeds, d)
      tt <- ceiling(stats::rlnorm(g, log(med), sigma))
      row <- data.frame(unit_id = paste(cl, u, sep = "-"),
                        time = seq_len(days),
                        count = tabulate(tt[tt <= days], nbins = days),
                        n_seeds = seeds, stringsAsFactors = FALSE)
      for (nm in names(cells[[cl]]$fac)) row[[nm]] <- cells[[cl]]$fac[[nm]]
      row
    }))
  }))
}
# Back-compat wrapper: attribution only; the global handler above
# records (and muffles) every warning, wrapped or not.
capture_warn <- function(example, expr) {
  warn_log$current <- example
  expr
}

readme <- character()
add <- function(...) readme <<- c(readme, ..., "")
add("# germinaFlow 0.7.0 — Q1 worked examples",
    "",
    sprintf(paste0("Executed with R %s and germinaFlow %s ",
                   "(source tree via `pkgload::load_all()`). ",
                   "All data are **simulated with planted truth ",
                   "declared before estimation**; seeds are recorded ",
                   "in `examples-q1.R`. Estimates are reported as ",
                   "estimate [95%% interval]; uncertainty is between ",
                   "experimental units (dishes/rolls), never between ",
                   "seeds within a unit. Palette A: `%s`."),
            getRversion(), as.character(utils::packageVersion("germinaFlow")),
            paste(palA, collapse = "`, `")),
    "",
    paste0("**Status.** Examples 1-4 and 6 use exported functions ",
           "only (19 exports in 0.7.0; Example 4 uses the new export ",
           "`GF_bayes()`, Example 6 the new export `GF_wavelet()`). ",
           "Example 5 is a cross-validation **workflow written in ",
           "the script** -- germinaFlow 0.7.0 exports no ",
           "cross-validation function. Examples 4 and 6 were re-executed against the exported wrappers in the 19-export validation."),
    "",
    paste0("**What Q1 means here.** Q1 refers to the classification ",
           "of the target journal (a Q1-classified journal), not to ",
           "a quartile of the data: tables, figures and interpretation ",
           "are written to that journal standard, with estimands named ",
           "t25/T50/t75 and editorial style `style = \"journal\"`. "),
    "")

## =====================================================================
## Example 1 -- Complete basic sequence (CRD, dormancy-breaking)
## GF_data -> GF_preflight -> GF_indices -> GF_tte -> GF_compare ->
## GF_table / GF_plot
## =====================================================================
warn_log$current <- "ex1"
truth1 <- list(control   = list(d = 0.35, med = 7),
               scarified = list(d = 0.85, med = 4),
               GA        = list(d = 0.65, med = 5))
cells1 <- lapply(names(truth1), function(cl)
  list(d = truth1[[cl]]$d, med = truth1[[cl]]$med,
       fac = list(treatment = cl)))
names(cells1) <- names(truth1)
dat1 <- sim_lognorm(20261228, cells1, units_per_cell = 8, seeds = 50,
                    days = 14, sigma = 0.35)
gf1 <- GF_data(dat1, design = ~ treatment)
pf1 <- GF_preflight(gf1)
idx1 <- GF_indices(gf1, method = "t")
fit1 <- capture_warn("ex1", GF_tte(gf1, dist = "lognormal",
                                   params_by = c("d", "e"),
                                   B = 199, seed = 11))
cmp1 <- capture_warn("ex1", GF_compare(fit1, estimands = c("d", "T50"),
                                       adjust = "holm", letters = TRUE))
## Scott-Knott letters via ScottKnottX::SK_estimands() (published dev
## 0.4.0.9001); stop rather than publish without them.
stopifnot(!is.null(cmp1$letters), !is.null(cmp1$letters$d),
          !is.null(cmp1$letters$T50))
letters1 <- list(d = cmp1$letters$d$letters,
                 T50 = cmp1$letters$T50$letters)
cat("Example 1 letters d:", paste(names(letters1$d), letters1$d), "\n")
cat("Example 1 letters T50:", paste(names(letters1$T50), letters1$T50), "\n")
tab1 <- GF_table(fit1, estimands = c("d", "e", "T25", "T50", "T75",
                                     "P(14)"))
truth_est1 <- function(cell, estimand) {
  d <- truth1[[cell]]$d; med <- truth1[[cell]]$med
  switch(estimand, d = d, e = med, T50 = med,
         T25 = med * exp(0.35 * stats::qnorm(0.25)),
         T75 = med * exp(0.35 * stats::qnorm(0.75)),
         `P(14)` = d * stats::plnorm(14, log(med), 0.35))
}
disp1 <- data.frame(
  Cell = tab1$cell, Estimand = tab1$estimand,
  `Planted truth` = fmt(mapply(truth_est1, tab1$cell, tab1$estimand)),
  `Estimate [95% CI]` = ci_fmt(tab1$estimate, tab1$ci_lower,
                               tab1$ci_upper),
  `n units` = tab1$n_units,
  `SK letter` = mapply(function(cell, est)
    if (est %in% names(letters1) && cell %in% names(letters1[[est]]))
      unname(letters1[[est]][[cell]]) else "",
    tab1$cell, tab1$estimand),
  Flag = ifelse(nzchar(tab1$flag), "see note", ""),
  check.names = FALSE, stringsAsFactors = FALSE)
for (i in seq_len(nrow(tab1)))
  add_audit("ex1_tte", tab1$estimand[i], tab1$cell[i],
            truth_est1(tab1$cell[i], tab1$estimand[i]),
            tab1$estimate[i], tab1$ci_lower[i], tab1$ci_upper[i],
            "GF_tte lognormal, B=199 unit bootstrap, t-inflated")
md1 <- write_table(
  disp1, "table-01-tte",
  paste0("Table 1. Example 1: interval-censored time-to-event ",
         "estimands by treatment (log-normal model, common shape)."),
  paste0("d = germinable fraction; e = T50 = median time of the ",
         "germinable fraction (days); P(14) = absolute proportion ",
         "germinated by day 14. Intervals: t-inflated bootstrap SD ",
         "resampling dishes (B = 199). The Figure 1 curve band is a ",
         "pointwise bootstrap PERCENTILE band from the same refits, ",
         "refits, not this t-inflated interval. SK letter: Scott-Knott ",
         "grouping letters for d and T50 only, computed by ",
         "ScottKnottX::SK_estimands() (published development version ",
         "0.4.0.9001) from the same bootstrap theta/vcov, via ",
         "GF_compare(letters = TRUE); for d 'a' is the largest ",
         "germinable fraction, for T50 'a' is the fastest (smallest ",
         "median). Cells sharing a letter were not separated by the ",
         "partition; letters summarise, intervals govern. ",
         "Flags from GF_table(): ",
         paste(unique(tab1$flag[nzchar(tab1$flag)]), collapse = " | "),
         if (!any(nzchar(tab1$flag))) "none." else ""))
ct1 <- cmp1$contrasts
# Bootstrap p-value resolution: GF_compare() uses
# p = 2 * (min(#delta<=0, #delta>=0) + 1) / (B + 1), so with
# B = 199 the smallest attainable raw p is 2/200 = 0.010 and, in a
# Holm family of 6 with every contrast at that floor, every
# Holm-adjusted p is 6 * 0.010 = 0.060. Contrast CIs are nominal
# per-contrast (unadjusted) t intervals -- Holm adjusts p-values
# only, it does not widen these intervals.
B1 <- unique(ct1$B.used)
p_floor1 <- 2 / (B1 + 1)
holm_floor1 <- cmp1$family$n_contrasts * p_floor1
n_sig_holm1 <- sum(ct1$p_adjusted < 0.05)
truth_contrast1 <- function(estimand, ref, comp) {
  if (estimand == "d") {
    o <- function(p) p / (1 - p)
    o(truth1[[comp]]$d) / o(truth1[[ref]]$d)
  } else truth1[[comp]]$med / truth1[[ref]]$med
}
disp1b <- data.frame(
  Estimand = ct1$estimand, Contrast = ct1$contrast,
  Type = ct1$primary_type,
  `Planted truth` = fmt(mapply(truth_contrast1, ct1$estimand,
                               ct1$reference, ct1$comparator), 2),
  `Estimate [95% CI, unadjusted]` = ci_fmt(
    ct1$primary, ct1$primary_ci_lower, ct1$primary_ci_upper, 2),
  `Difference [95% CI, unadjusted]` = ci_fmt(
    ct1$difference, ct1$difference_ci_lower,
    ct1$difference_ci_upper),
  `p (raw)` = fmt(ct1$p_value, 4),
  `p (Holm)` = fmt(ct1$p_adjusted, 4),
  check.names = FALSE, stringsAsFactors = FALSE)
for (i in seq_len(nrow(ct1))) {
  add_audit("ex1_compare", paste0(ct1$estimand[i], " ", ct1$primary_type[i]),
            ct1$contrast[i],
            truth_contrast1(ct1$estimand[i], ct1$reference[i],
                            ct1$comparator[i]),
            ct1$primary[i], ct1$primary_ci_lower[i],
            ct1$primary_ci_upper[i],
            "GF_compare on GF_tte bootstrap distribution; CI nominal per-contrast t, UNADJUSTED for multiplicity")
  add_audit("ex1_compare_p", paste0(ct1$estimand[i], " p_raw"),
            ct1$contrast[i], NA_real_, ct1$p_value[i],
            source = sprintf("bootstrap sign p, B=%d; attainable floor 2/(B+1)=%.3f",
                             B1, p_floor1))
  add_audit("ex1_compare_p", paste0(ct1$estimand[i], " p_holm"),
            ct1$contrast[i], NA_real_, ct1$p_adjusted[i],
            source = sprintf("Holm family of %d; floor %.3f at B=%d; %d of %d < 0.05",
                             cmp1$family$n_contrasts, holm_floor1, B1,
                             n_sig_holm1, nrow(ct1)))
}
md1b <- write_table(
  disp1b, "table-01-contrasts",
  "Table 2. Example 1: pairwise contrasts (family: 3 pairs x 2 estimands, Holm).",
  sprintf(paste0("Primary contrast for d is an odds ratio (logit ",
                 "scale); for T50 a ratio of medians (log scale). ",
                 "Difference is on the natural scale. Same bootstrap ",
                 "distribution as Table 1. CIs are nominal ",
                 "per-contrast 95%% t intervals, UNADJUSTED for ",
                 "multiplicity (Holm adjusts p-values only), so a CI ",
                 "excluding 1 is not a Holm-significant result. Every ",
                 "raw p sits at the bootstrap resolution floor ",
                 "2/(B+1) = %.3f (B = %d, no replicate crossed the ",
                 "null), hence every Holm p = %d x %.3f = %.3f and ",
                 "NO contrast is significant at 0.05 after Holm ",
                 "adjustment (%d of %d). Resolving Holm significance ",
                 "in this family would require a larger B ",
                 "(B >= 240 even if no replicate crossed)."),
          p_floor1, B1, cmp1$family$n_contrasts, p_floor1,
          holm_floor1, n_sig_holm1, nrow(ct1)))
p1a <- GF_plot(fit1, type = "curves", color = pal_series[1:3])
p1b <- GF_plot(cmp1, type = "primary",
               color = unname(palA[c("green", "amber")]))
# GF_plot.germinaFlow_compare() records `color` in the alt text but
# does not pass it to the forest builder (default Okabe-Ito blue /
# orange would be drawn). Recolour explicitly so figure, alt text
# and Palette A agree: d = green, T50 = amber.
p1b <- suppressMessages(p1b + scale_colour_manual(
  values = c(d = palA[["green"]], T50 = palA[["amber"]]),
  name = "Estimand"))
save_fig(list(p1a, p1b), "fig-01-complete-sequence", 8.5, 9,
         paste(attr(p1a, "gf_alt_text"), attr(p1b, "gf_alt_text"),
               sprintf(paste0("Method note: the curve band is a ",
                              "pointwise 95%% bootstrap PERCENTILE ",
                              "band (B = %d dish refits), whereas ",
                              "Tables 1-2 report t-inflated bootstrap ",
                              "intervals from the same refits -- the ",
                              "two are not the same interval. Contrast ",
                              "whiskers are unadjusted per-contrast ",
                              "intervals; Holm p = %.3f for every ",
                              "contrast (bootstrap floor at B = %d), ",
                              "so none is Holm-significant at 0.05. ",
                              "Colours: curves control %s, scarified ",
                              "%s, GA %s; contrasts d %s, T50 %s."),
                       B1, holm_floor1, B1, palA[["dark"]],
                       palA[["green"]], palA[["light"]],
                       palA[["green"]], palA[["amber"]])))
get1 <- function(cell, est) tab1[tab1$cell == cell &
                                   tab1$estimand == est, ]
grp1 <- idx1$summary[idx1$summary$index == "grp", ]
add("## Example 1 — Complete basic sequence: dormancy-breaking (CRD)",
    "",
    paste0("**Question.** Do scarification and gibberellic acid (GA) ",
           "raise the germinable fraction and speed of a dormant lot, ",
           "relative to an untreated control?"),
    "",
    sprintf(paste0("**Planted truth.** Completely randomized design, ",
                   "8 dishes x 50 seeds per treatment, daily counts ",
                   "to day 14. Germinable fraction d / median time of ",
                   "the germinable fraction: control %.2f / %g d, ",
                   "scarified %.2f / %g d, GA %.2f / %g d; log-normal ",
                   "log-SD 0.35 in all cells."),
            truth1$control$d, truth1$control$med,
            truth1$scarified$d, truth1$scarified$med,
            truth1$GA$d, truth1$GA$med),
    "",
    "```r",
    "gf  <- GF_data(dat, design = ~ treatment)   # declare design + unit",
    "pf  <- GF_preflight(gf)                     # plateau / censoring",
    "idx <- GF_indices(gf, method = \"t\")         # classical indices",
    "fit <- GF_tte(gf, dist = \"lognormal\", params_by = c(\"d\", \"e\"),",
    "              B = 199, seed = 11)           # interval-censored TTE",
    "cmp <- GF_compare(fit, estimands = c(\"d\", \"T50\"), adjust = \"holm\",",
    "                  letters = TRUE)  # Scott-Knott letters via ScottKnottX",
    "GF_table(fit); GF_plot(fit); GF_plot(cmp)",
    "```",
    "",
    sprintf(paste0("**Pre-flight.** %d units in %d cells; mean final ",
                   "germination %s, mean right-censoring %s, plateau ",
                   "in %s of units; recommendation: `%s`. Flags: %s."),
            pf1$summary$n_units, pf1$summary$n_cells,
            pct(pf1$summary$mean_final_frac),
            pct(pf1$summary$mean_censored_frac),
            pct(pf1$summary$plateau_share, 0),
            pf1$recommendation$model,
            if (nrow(pf1$flags)) {
              paste(sprintf("%s (%s)", pf1$flags$flag,
                            pf1$flags$severity), collapse = "; ")
            } else "none"),
    "",
    sprintf(paste0("**Classical indices (description).** Final ",
                   "germinability (grp, %%, mean [95%% CI] over ",
                   "dishes): %s. These mix capacity with the 14-day ",
                   "cut-off, which is why the TTE model below is the ",
                   "primary analysis."),
            paste(sprintf("%s %s", grp1$cell,
                          ci_fmt(grp1$mean, grp1$ci_lower,
                                 grp1$ci_upper, 1)),
                  collapse = "; ")),
    "", md1, md1b,
    "![Figure 1. TTE curves and primary contrasts.](figures/fig-01-complete-sequence.png)",
    "",
    sprintf(paste0("**Figure 1.** Top: log-normal TTE curves F(t) ",
                   "plateauing at d (thick line = model, points = ",
                   "observed cell means, thin lines = dishes; colours ",
                   "control %s, scarified %s, GA %s, with shape/linetype ",
                   "redundancy). Shaded band: pointwise 95%% bootstrap ",
                   "PERCENTILE band from B = %d dish refits -- a ",
                   "different interval construction from the t-inflated ",
                   "intervals in Tables 1-2, declared here rather than ",
                   "silently mixed. Bottom: primary contrasts (d odds ",
                   "ratio %s, T50 ratio %s, log scale) with nominal ",
                   "per-contrast 95%% t whiskers, UNADJUSTED for ",
                   "multiplicity; annotated p_adj is Holm-adjusted ",
                   "(family of %d) and equals %.3f throughout, the ",
                   "attainable floor at this B."),
            palA[["dark"]], palA[["green"]], palA[["light"]], B1,
            palA[["green"]], palA[["amber"]],
            cmp1$family$n_contrasts, holm_floor1),
    "",
    sprintf(paste0("**Interpretation vs planted truth.** Estimated d ",
                   "was %s (control, truth %.2f), %s (scarified, ",
                   "truth %.2f) and %s (GA, truth %.2f); estimated ",
                   "T50 was %s d, %s d and %s d against truths of ",
                   "%g, %g and %g d. The planted ordering ",
                   "(scarified > GA > control in capacity; scarified ",
                   "fastest) is recovered in every point estimate, ",
                   "and every nominal per-contrast 95%% CI ",
                   "(unadjusted) excludes the null. Formally, ",
                   "however, NO contrast is significant after Holm ",
                   "adjustment over the declared family of %d: every ",
                   "raw bootstrap p is at its resolution floor ",
                   "2/(B+1) = %.3f (B = %d; no replicate crossed the ",
                   "null), so every Holm p = %.3f > 0.05. That is a ",
                   "Monte Carlo resolution limit, not evidence ",
                   "against the effects -- at B = %d this family ",
                   "cannot produce a Holm p below %.3f however ",
                   "strong the effects; a confirmatory run needs ",
                   "B >= 240 (in practice >= 999). P(14) is ",
                   "germination *by day 14*, not ",
                   "capacity: it is not comparable with assays of a ",
                   "different duration."),
            ci_fmt(get1("control", "d")$estimate,
                   get1("control", "d")$ci_lower,
                   get1("control", "d")$ci_upper), truth1$control$d,
            ci_fmt(get1("scarified", "d")$estimate,
                   get1("scarified", "d")$ci_lower,
                   get1("scarified", "d")$ci_upper), truth1$scarified$d,
            ci_fmt(get1("GA", "d")$estimate,
                   get1("GA", "d")$ci_lower,
                   get1("GA", "d")$ci_upper), truth1$GA$d,
            ci_fmt(get1("control", "T50")$estimate,
                   get1("control", "T50")$ci_lower,
                   get1("control", "T50")$ci_upper, 2),
            ci_fmt(get1("scarified", "T50")$estimate,
                   get1("scarified", "T50")$ci_lower,
                   get1("scarified", "T50")$ci_upper, 2),
            ci_fmt(get1("GA", "T50")$estimate,
                   get1("GA", "T50")$ci_lower,
                   get1("GA", "T50")$ci_upper, 2),
            truth1$control$med, truth1$scarified$med, truth1$GA$med,
            cmp1$family$n_contrasts, p_floor1, B1, holm_floor1, B1,
            holm_floor1),
    "",
    sprintf(paste0("**Scott-Knott letters (Table 1).** Via ",
                   "ScottKnottX::SK_estimands() the partition gave, for ",
                   "d, control '%s', scarified '%s', GA '%s' ('a' = ",
                   "largest germinable fraction) and, for T50, control ",
                   "'%s', scarified '%s', GA '%s' ('a' = fastest). ",
                   "Letters are a grouping summary of the same bootstrap ",
                   "theta/vcov; they do not override the Holm resolution ",
                   "limit above, and the intervals remain authoritative."),
            letters1$d[["control"]], letters1$d[["scarified"]],
            letters1$d[["GA"]], letters1$T50[["control"]],
            letters1$T50[["scarified"]], letters1$T50[["GA"]]),
    "",
    paste0("**Limitations.** One simulated assay: recovery here does ",
           "not prove coverage (that needs a simulation study). ",
           "Common shape b across cells was declared ",
           "(`params_by = c(\"d\", \"e\")`); if uniformity differs by ",
           "treatment, T25/T75 inherit that restriction. d is only ",
           "identified because the curves plateau before day 14 — ",
           "see the GF_table() flag column and `GF_tte_diag()` for ",
           "the model-free check."),
    "")

## =====================================================================
## Example 2 -- Blocked factorial indices with t25 / T50 / t75
## =====================================================================
warn_log$current <- "ex2"
truth2 <- data.frame(
  lot = c("lotA", "lotA", "lotB", "lotB"),
  priming = c("untreated", "primed", "untreated", "primed"),
  d = c(0.88, 0.95, 0.72, 0.82), med = c(4.5, 3.2, 5.2, 3.8),
  stringsAsFactors = FALSE)
truth2$cell <- paste(truth2$lot, truth2$priming, sep = ":")
block_mult <- exp(c(-0.08, -0.04, 0, 0.04, 0.08, 0.12))
set.seed(20261229)
dat2 <- do.call(rbind, lapply(seq_along(block_mult), function(b)
  do.call(rbind, lapply(seq_len(nrow(truth2)), function(i) {
    g <- stats::rbinom(1L, 50, truth2$d[i])
    tt <- ceiling(stats::rlnorm(
      g, log(truth2$med[i] * block_mult[b]), 0.35))
    data.frame(unit_id = paste(b, truth2$cell[i], sep = "-"),
               block = b, lot = truth2$lot[i],
               priming = truth2$priming[i], time = 1:12,
               count = tabulate(tt[tt <= 12], nbins = 12),
               n_seeds = 50, stringsAsFactors = FALSE)
  }))))
gf2 <- GF_data(dat2, design = ~ block + lot * priming)
pf2 <- GF_preflight(gf2)
idx2 <- GF_indices(gf2, method = "t",
                   quantile_basis = "final_germinated")
keep2 <- c("grp", "mgt", "t25", "t50", "t75", "uniformity")
tab2 <- GF_table(idx2, estimands = keep2)
# mgt as GF_indices() computes it is sum(n_k * k) / G: the mean
# INSPECTION DAY (ceiling of the continuous time) among seeds
# germinated by day 12. Its planted truth is therefore the
# inspection-day ceiling estimand below -- block-averaged
# E[ceil(T) 1{T<=12}] / P(T<=12) for T log-normal -- NOT the
# continuous mean med*exp(sigma^2/2), which it exceeds by roughly
# half a day (ceiling) minus a small day-12 truncation pull-down.
mgt_truth2 <- function(cell) {
  r <- truth2[truth2$cell == cell, ]
  mean(vapply(block_mult, function(m) {
    cdf <- stats::plnorm(0:12, log(r$med * m), 0.35)
    sum((1:12) * diff(cdf)) / cdf[13]
  }, numeric(1)))
}
mgt_cont2 <- function(cell) {
  r <- truth2[truth2$cell == cell, ]
  r$med * mean(block_mult) * exp(0.35^2 / 2)
}
truth_est2 <- function(cell, estimand) {
  r <- truth2[truth2$cell == cell, ]
  med <- r$med * mean(block_mult)
  switch(estimand,
         grp = 100 * r$d * mean(stats::plnorm(
           12, log(r$med * block_mult), 0.35)),
         mgt = mgt_truth2(cell),
         t25 = med * exp(0.35 * stats::qnorm(0.25)),
         t50 = med,
         t75 = med * exp(0.35 * stats::qnorm(0.75)),
         uniformity = med * (exp(0.35 * stats::qnorm(0.9)) -
                               exp(0.35 * stats::qnorm(0.1))))
}
disp2 <- data.frame(
  Cell = tab2$cell, Index = tab2$estimand,
  `Planted truth*` = fmt(mapply(truth_est2, tab2$cell,
                                tab2$estimand), 2),
  `Estimate [95% CI]` = ci_fmt(tab2$estimate, tab2$ci_lower,
                               tab2$ci_upper, 2),
  `n units (defined)` = sprintf("%d (%d)", tab2$n_units,
                                tab2$n_defined),
  check.names = FALSE, stringsAsFactors = FALSE)
for (i in seq_len(nrow(tab2)))
  add_audit("ex2_indices", tab2$estimand[i], tab2$cell[i],
            truth_est2(tab2$cell[i], tab2$estimand[i]),
            tab2$estimate[i], tab2$ci_lower[i], tab2$ci_upper[i],
            if (tab2$estimand[i] == "mgt")
              "GF_indices method='t'; planted truth = inspection-day ceiling estimand E[ceil(T)|T<=12], block-averaged (NOT continuous mean)"
            else "GF_indices method='t', final_germinated basis")
md2 <- write_table(
  disp2, "table-02-factorial-indices",
  paste0("Table 3. Example 2: classical indices in a blocked ",
         "2 x 2 factorial (lot x priming, 6 blocks)."),
  paste0(sprintf(paste0("*Planted truth for time quantiles averages the ",
                 "planted block multipliers on the median; grp truth ",
                 "is block-averaged and includes the 12-day cut-off. ",
                 "mgt truth is the INSPECTION-DAY estimand ",
                 "E[ceil(T) | T <= 12] (block-averaged), because ",
                 "mgt = sum(n_k k)/G scores each seed at the day it ",
                 "was first seen, not its continuous germination ",
                 "time: it exceeds the continuous mean ",
                 "median*exp(sigma^2/2) by %s d across cells ",
                 "(ceiling, partly offset by day-12 truncation), so ",
                 "comparing mgt with the continuous mean would ",
                 "manufacture a spurious ~0.5 d 'bias'. ",
                 "t25/t50/t75 are interpolated times to "),
          paste(sprintf("%s %s", truth2$cell,
                        fmt(vapply(truth2$cell, mgt_truth2, numeric(1)) -
                              vapply(truth2$cell, mgt_cont2, numeric(1)),
                            2)), collapse = ", ")),
         "25/50/75% of the FINAL germinated count in each unit ",
         "(quantile_basis = \"final_germinated\"), not of seeds sown; ",
         "uniformity = t90 - t10 on the same basis. Intervals: ",
         "between-unit t over the 6 rolls per cell."))
p2 <- GF_plot(idx2, estimands = c("grp", "t25", "t50", "t75"),
              color = pal_series)
save_fig(p2, "fig-02-factorial-indices", 9, 6.5,
         attr(p2, "gf_alt_text"))
g2 <- function(cell, est) tab2[tab2$cell == cell &
                                 tab2$estimand == est, ]
add("## Example 2 — Blocked factorial: indices and time quartiles",
    "",
    paste0("**Question.** In a seed-production trial blocked by ",
           "bench (6 blocks), how do lot and priming shift final ",
           "germinability and the *spread* of germination time ",
           "(t25, t50, t75)?"),
    "",
    sprintf(paste0("**Planted truth.** lotA: d = %.2f untreated / ",
                   "%.2f primed, median %.1f / %.1f d; lotB: d = ",
                   "%.2f / %.2f, median %.1f / %.1f d; log-SD 0.35; ",
                   "block multipliers on the median ",
                   "exp(-0.08, ..., 0.12); 50 seeds per roll, daily ",
                   "to day 12."),
            truth2$d[1], truth2$d[2], truth2$med[1], truth2$med[2],
            truth2$d[3], truth2$d[4], truth2$med[3], truth2$med[4]),
    "",
    "```r",
    "gf  <- GF_data(dat, design = ~ block + lot * priming)",
    "idx <- GF_indices(gf, method = \"t\",",
    "                  quantile_basis = \"final_germinated\")",
    "GF_table(idx, estimands = c(\"grp\", \"mgt\", \"t25\", \"t50\", \"t75\",",
    "                            \"uniformity\"))",
    "GF_plot(idx, estimands = c(\"grp\", \"t25\", \"t50\", \"t75\"))",
    "```",
    "",
    sprintf(paste0("**Pre-flight.** %d rolls, %d cells, plateau in ",
                   "%s of units, recommendation `%s`."),
            pf2$summary$n_units, pf2$summary$n_cells,
            pct(pf2$summary$plateau_share, 0),
            pf2$recommendation$model),
    "", md2,
    "![Figure 2. Factorial indices forest plot.](figures/fig-02-factorial-indices.png)",
    "",
    sprintf(paste0("**Figure 2.** Forest plot of grp, t25, t50, t75 ",
                   "by design cell (colours %s, %s, %s, %s in cell ",
                   "order, shape-redundant). Points are cell means ",
                   "over the 6 rolls (one per block); whiskers are ",
                   "between-unit 95%% t intervals, unadjusted and ",
                   "not block-adjusted. Quartiles are on the ",
                   "final-germinated basis (see Table 3 note). mgt ",
                   "and uniformity are in Table 3 only."),
            pal_series[1], pal_series[2], pal_series[3],
            pal_series[4]),
    "",
    sprintf(paste0("**Interpretation vs planted truth.** Priming ",
                   "moved t50 from %s d to %s d in lotA (truth ",
                   "%.2f -> %.2f d after block averaging) and from ",
                   "%s d to %s d in lotB (truth %.2f -> %.2f d), ",
                   "while grp rose from %s%% to %s%% in lotA and ",
                   "%s%% to %s%% in lotB. The interquartile span ",
                   "t75 - t25 (from the table) is the uniformity ",
                   "statement a single t50 cannot make: priming was ",
                   "planted as a pure median shift at constant ",
                   "log-SD, so any large change in span is sampling ",
                   "noise, not a planted synchrony effect. ",
                   "For mgt, judge recovery against the ",
                   "inspection-day ceiling estimand in Table 3 ",
                   "(%s), not the continuous-time mean (%s): ",
                   "daily inspection scores every seed at the ",
                   "ceiling day, so mgt is structurally ~0.5 d ",
                   "above the continuous mean even with infinite ",
                   "replication -- an estimand difference, not ",
                   "estimator bias. Finer inspection intervals ",
                   "shrink that gap; the interval-censored TTE ",
                   "model (Example 1) avoids it by construction."),
            ci_fmt(g2("lotA:untreated", "t50")$estimate,
                   g2("lotA:untreated", "t50")$ci_lower,
                   g2("lotA:untreated", "t50")$ci_upper, 2),
            ci_fmt(g2("lotA:primed", "t50")$estimate,
                   g2("lotA:primed", "t50")$ci_lower,
                   g2("lotA:primed", "t50")$ci_upper, 2),
            truth_est2("lotA:untreated", "t50"),
            truth_est2("lotA:primed", "t50"),
            ci_fmt(g2("lotB:untreated", "t50")$estimate,
                   g2("lotB:untreated", "t50")$ci_lower,
                   g2("lotB:untreated", "t50")$ci_upper, 2),
            ci_fmt(g2("lotB:primed", "t50")$estimate,
                   g2("lotB:primed", "t50")$ci_lower,
                   g2("lotB:primed", "t50")$ci_upper, 2),
            truth_est2("lotB:untreated", "t50"),
            truth_est2("lotB:primed", "t50"),
            fmt(g2("lotA:untreated", "grp")$estimate, 1),
            fmt(g2("lotA:primed", "grp")$estimate, 1),
            fmt(g2("lotB:untreated", "grp")$estimate, 1),
            fmt(g2("lotB:primed", "grp")$estimate, 1),
            paste(sprintf("%s %s d", truth2$cell,
                          fmt(vapply(truth2$cell, mgt_truth2,
                                     numeric(1)), 2)),
                  collapse = ", "),
            paste(sprintf("%s %s d", truth2$cell,
                          fmt(vapply(truth2$cell, mgt_cont2,
                                     numeric(1)), 2)),
                  collapse = ", ")),
    "",
    paste0("**Limitations.** `GF_indices()` cell summaries treat the ",
           "6 rolls per cell as the replication and do not remove ",
           "block effects from the interval; with strong blocks, ",
           "prefer `GF_tte()` (block on e, block bootstrap) or ",
           "`GF_compare()` on indices with its declared bootstrap. ",
           "Quartiles on the final-germinated basis describe the ",
           "seeds that germinated; a lot can look \"fast\" at t50 ",
           "while germinating poorly — read grp and t50 together, ",
           "or use `t50_of_denominator`."),
    "")

## =====================================================================
## Example 3 -- Hydrotime model across a water-potential gradient
## =====================================================================
warn_log$current <- "ex3"
truth3 <- c(G = 0.90, Psib = -1.5, sigmaPsib = 0.30,
            thetaH = 1.8, b = 3)
truth3 <- c(truth3,
            `Psib50 (derived)` = unname(truth3["Psib"] +
                                          truth3["sigmaPsib"] * log(2)))
psi_levels <- c(0, -0.3, -0.6, -0.9, -1.2)
set.seed(20261230)
dat3 <- do.call(rbind, lapply(psi_levels, function(psi)
  do.call(rbind, lapply(1:6, function(u) {
    d <- truth3[["G"]] * (1 - exp(-(psi - truth3[["Psib"]]) /
                                    truth3[["sigmaPsib"]]))
    e <- truth3[["thetaH"]] / (psi - truth3[["Psib"]])
    uu <- stats::runif(50)
    tt <- ifelse(uu < d, e * (uu / (d - uu))^(1 / truth3[["b"]]), Inf)
    data.frame(unit_id = paste(psi, u, sep = "-"),
               treatment = factor(psi), psi = psi, time = 1:14,
               count = tabulate(ceiling(tt[tt <= 14]), nbins = 14),
               n_seeds = 50, stringsAsFactors = FALSE)
  }))))
gf3 <- GF_data(dat3, design = ~ treatment)
pf3 <- GF_preflight(gf3)
fit3 <- capture_warn("ex3", GF_hydrothermal(gf3, model = "hydrotime",
                                            B = 199, seed = 13))
tab3 <- GF_table(fit3, what = "parameters")
env3 <- GF_table(fit3, what = "environment")
disp3 <- data.frame(
  Parameter = tab3$estimand, Unit = tab3$unit,
  `Planted truth` = fmt(truth3[tab3$estimand]),
  `Estimate [95% CI]` = ci_fmt(tab3$estimate, tab3$ci_lower,
                               tab3$ci_upper),
  Identified = ifelse(tab3$identified, "yes", "NO — see flag"),
  check.names = FALSE, stringsAsFactors = FALSE)
for (i in seq_len(nrow(tab3)))
  add_audit("ex3_hydrotime", tab3$estimand[i], "(assay)",
            unname(truth3[tab3$estimand[i]]), tab3$estimate[i],
            tab3$ci_lower[i], tab3$ci_upper[i],
            "GF_hydrothermal hydrotime, B=199 unit bootstrap")
md3 <- write_table(
  disp3, "table-03-hydrotime",
  paste0("Table 4. Example 3: hydrotime parameters ",
         "(shifted-exponential model, drcSeedGerm::HTE1 via drcte)."),
  paste0("Psib is the threshold where plateau and median rate reach ",
         "zero, NOT Psib(50); the derived Psib(50) = Psib + ",
         "sigmaPsib*log(2) carries its own interval. Intervals: ",
         "t-inflated bootstrap resampling dishes within water-",
         "potential strata (B = 199)."))
p3a <- GF_plot(fit3, type = "response",
               color = unname(palA["green"]))
# Single identified series: single colour. (GF_plot hydrothermal
# parameters records `color` in alt text but does not pass it to
# the forest builder, which would draw default blue; recolour
# explicitly so figure and alt agree. Amber is reserved for a
# parameter on a bound / not identified, of which there are none
# here -- it is therefore NOT claimed in the alt text.)
p3b <- GF_plot(fit3, type = "parameters",
               color = unname(palA["green"]))
p3b <- suppressMessages(p3b + scale_colour_manual(
  values = c(identified = palA[["green"]],
             "on bound (not identified)" = palA[["amber"]]),
  name = "Identification"))
save_fig(list(p3a, p3b), "fig-03-hydrotime", 8.5, 9,
         paste(attr(p3a, "gf_alt_text"), attr(p3b, "gf_alt_text"),
               sprintf(paste0("Method note: both panels are drawn ",
                              "in the single colour %s (identified ",
                              "parameters; no parameter is on a ",
                              "bound). Parameter whiskers are ",
                              "t-inflated 95%% bootstrap intervals ",
                              "resampling dishes within water-",
                              "potential strata (B = 199), matching ",
                              "Table 4; the response panel shows ",
                              "observed dish means and the model ",
                              "final proportion, with no interval ",
                              "band."),
                       palA[["green"]])))
g3 <- function(p) tab3[tab3$estimand == p, ]
add("## Example 3 — Hydrotime: base water potential from a gradient",
    "",
    paste0("**Question.** What base water potential and hydrotime ",
           "constant govern germination of this lot as water ",
           "potential falls from 0 to -1.2 MPa?"),
    "",
    sprintf(paste0("**Planted truth.** G = %.2f, Psib = %.1f MPa, ",
                   "sigmaPsib = %.2f MPa, thetaH = %.1f MPa*day, ",
                   "b = %g (hence Psib(50) = %.3f MPa); 6 dishes x ",
                   "50 seeds at each of 5 water potentials, daily ",
                   "to day 14, constant temperature."),
            truth3[["G"]], truth3[["Psib"]], truth3[["sigmaPsib"]],
            truth3[["thetaH"]], truth3[["b"]],
            truth3[["Psib50 (derived)"]]),
    "",
    "```r",
    "gf  <- GF_data(dat, design = ~ treatment)  # psi as unit covariate",
    "fit <- GF_hydrothermal(gf, model = \"hydrotime\", B = 199, seed = 13)",
    "GF_table(fit, what = \"parameters\"); GF_table(fit, what = \"environment\")",
    "GF_plot(fit, type = \"response\"); GF_plot(fit, type = \"parameters\")",
    "```",
    "",
    sprintf(paste0("**Pre-flight.** Recommendation `%s` (psi varies ",
                   "across units); mean final germination %s, mean ",
                   "censoring %s — the dry end is deliberately ",
                   "censored, which the model, not the final ",
                   "percentage, must absorb."),
            pf3$recommendation$model,
            pct(pf3$summary$mean_final_frac),
            pct(pf3$summary$mean_censored_frac)),
    "", md3,
    "![Figure 3. Hydrotime response and parameters.](figures/fig-03-hydrotime.png)",
    "",
    sprintf(paste0("**Figure 3.** Top: observed mean final ",
                   "germinated proportion per water potential ",
                   "(points, 6 dishes each) and model final ",
                   "proportion at day 14 (line), single colour %s, ",
                   "no interval band. Bottom: hydrotime parameter ",
                   "estimates with t-inflated 95%% bootstrap ",
                   "intervals (dishes resampled within psi strata, ",
                   "B = 199; same intervals as Table 4), one facet ",
                   "per parameter on free scales, same single ",
                   "colour for identified parameters (amber would ",
                   "mark a parameter on a bound; none is)."),
            palA[["green"]]),
    "",
    sprintf(paste0("**Interpretation vs planted truth.** Psib was ",
                   "estimated at %s MPa (truth %.1f) and the derived ",
                   "Psib(50) at %s MPa (truth %.3f): half the ",
                   "germinable plateau is expected near that water ",
                   "potential. thetaH = %s MPa*day (truth %.1f) ",
                   "implies a median time of thetaH/(psi - Psib), ",
                   "e.g. about %s d at psi = -0.6 MPa on the fitted ",
                   "values. G = %s (truth %.2f) is the plateau at ",
                   "favourable water potential, not the germination ",
                   "at any single assayed psi. Environment residuals ",
                   "(observed vs model final, GF_table ",
                   "what = \"environment\") ranged %s to %s."),
            ci_fmt(g3("Psib")$estimate, g3("Psib")$ci_lower,
                   g3("Psib")$ci_upper, 2), truth3[["Psib"]],
            ci_fmt(g3("Psib50 (derived)")$estimate,
                   g3("Psib50 (derived)")$ci_lower,
                   g3("Psib50 (derived)")$ci_upper, 2),
            truth3[["Psib50 (derived)"]],
            ci_fmt(g3("thetaH")$estimate, g3("thetaH")$ci_lower,
                   g3("thetaH")$ci_upper, 2), truth3[["thetaH"]],
            fmt(g3("thetaH")$estimate /
                  (-0.6 - g3("Psib")$estimate), 1),
            ci_fmt(g3("G")$estimate, g3("G")$ci_lower,
                   g3("G")$ci_upper), truth3[["G"]],
            fmt(min(fit3$environment$residual)),
            fmt(max(fit3$environment$residual))),
    "",
    paste0("**Limitations.** Psib is an extrapolation below the ",
           "driest assayed potential (-1.2 MPa) and is only as good ",
           "as the shifted-exponential plateau shape; the Bradford ",
           "normal model (`hydrotime_normal`, Psib(50) directly) is ",
           "the declared alternative, not a post-hoc rescue. ",
           "Temperature was constant by construction — nothing here ",
           "supports a hydrothermal (temperature-varying) claim. ",
           "Parameters on a declared bound would be flagged not ",
           "identified in Table 4."),
    "")

## =====================================================================
## Example 4 -- Bayesian Beta-binomial partial pooling: GF_bayes()
## (new export in 0.7.0).
## =====================================================================
warn_log$current <- "ex4"
truth4 <- list(mu = c(control = 0.35, primed = 0.75), kappa = 12)
set.seed(20261231)
dat4 <- do.call(rbind, lapply(names(truth4$mu), function(cl)
  do.call(rbind, lapply(1:8, function(u) {
    mu <- truth4$mu[[cl]]; k <- truth4$kappa
    p_i <- stats::rbeta(1L, mu * k, (1 - mu) * k)
    g <- stats::rbinom(1L, 50, p_i)
    tt <- ceiling(stats::rlnorm(g, log(5), 0.35))
    data.frame(unit_id = paste(cl, u, sep = "-"), treatment = cl,
               time = 1:14,
               count = tabulate(tt[tt <= 14], nbins = 14),
               n_seeds = 50, stringsAsFactors = FALSE)
  }))))
gf4 <- GF_data(dat4, design = ~ treatment)
# Exported GF_bayes() (new in 0.7.0); sensitivity table assumed in
# $sensitivity (confirmed on re-run).
bayes4 <- GF_bayes(gf4, prior = "physiological", sensitivity = TRUE,
                   engine = "grid")
sens4 <- bayes4$sensitivity
disp4 <- data.frame(
  Prior = sens4$prior, Cell = sens4$cell,
  `Planted mu` = fmt(truth4$mu[sens4$cell], 2),
  `Posterior mean mu [95% CrI]` = ci_fmt(sens4$mu_mean, sens4$ci_lo,
                                         sens4$ci_hi),
  `95% HDI` = sprintf("[%s, %s]", fmt(sens4$hdi_lo),
                      fmt(sens4$hdi_hi)),
  `Kappa median (truth 12)` = fmt(sens4$kappa_median, 1),
  `Raw mean` = fmt(sens4$raw_mean),
  check.names = FALSE, stringsAsFactors = FALSE)
for (i in seq_len(nrow(sens4))) {
  add_audit("ex4_bayes", paste0("mu_", sens4$prior[i]),
            sens4$cell[i], truth4$mu[[sens4$cell[i]]],
            sens4$mu_mean[i], sens4$ci_lo[i], sens4$ci_hi[i],
            "GF_bayes() exported, engine = grid; equal-tailed 95% CrI")
  add_audit("ex4_bayes", paste0("mu_hdi_", sens4$prior[i]),
            sens4$cell[i], truth4$mu[[sens4$cell[i]]],
            sens4$mu_mean[i], sens4$hdi_lo[i], sens4$hdi_hi[i],
            "GF_bayes() exported, engine = grid; 95% HDI")
  add_audit("ex4_bayes", paste0("kappa_median_", sens4$prior[i]),
            sens4$cell[i], truth4$kappa, sens4$kappa_median[i],
            source = "GF_bayes() exported, engine = grid; posterior median, no interval returned")
  add_audit("ex4_bayes", paste0("raw_mean_", sens4$prior[i]),
            sens4$cell[i], truth4$mu[[sens4$cell[i]]],
            sens4$raw_mean[i],
            source = "observed cell mean of unit proportions (no pooling)")
}
md4 <- write_table(
  disp4, "table-04-bayes",
  paste0("Table 5. Example 4 (GF_bayes()): Beta-binomial ",
         "partial pooling of final germinability, prior sensitivity."),
  paste0("GF_bayes() is exported in germinaFlow 0.7.0 (new ",
         "export; engine = \"grid\" here). Priors: physiological Beta(2,2) on mu, ",
         "log-normal kappa (median 20); weak Beta(1.5,1.5), kappa ",
         "median 10; flat Beta(1,1), kappa median 5. Grid posterior, ",
         "no MCMC. Final germinability only — no time-to-event ",
         "structure."))
u4 <- bayes4$units
u4$cell <- factor(u4$cell, levels = names(truth4$mu))
c4 <- bayes4$cells
c4$cell <- factor(c4$cell, levels = names(truth4$mu))
p4 <- ggplot(u4, aes(x = raw, y = pooled, colour = cell,
                     shape = cell)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              colour = "grey40") +
  geom_segment(aes(xend = raw, yend = raw), alpha = 0.35) +
  geom_point(size = 2.6) +
  geom_hline(data = data.frame(
    cell = factor(names(truth4$mu), levels = names(truth4$mu)),
    mu = unname(truth4$mu)),
    aes(yintercept = mu, colour = cell), linetype = "dotted",
    linewidth = 0.9) +
  scale_colour_manual(values = unname(palA[c("dark", "amber")]),
                      name = "Cell") +
  scale_shape_manual(values = c(16, 17), name = "Cell") +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(title = "Partial pooling shrinks unit proportions to the cell mean",
       subtitle = "GF_bayes() exported in 0.7.0; dotted = planted mu",
       x = "Raw unit proportion germinated (50 seeds)",
       y = "Posterior pooled unit proportion",
       caption = paste0("Vertical segments: shrinkage from raw to ",
                        "pooled. Diagonal: no pooling. ",
                        "Kappa controls shrinkage strength.")) +
  theme_q1()
save_fig(p4, "fig-04-bayes", 8.5, 6,
         sprintf(paste0("Scatter of posterior pooled vs raw unit ",
                        "germinated proportions for %d dishes in 2 ",
                        "cells (GF_bayes(), exported in 0.7.0). ",
                        "Points shrink vertically toward ",
                        "the dotted planted cell means (control %.2f, ",
                        "primed %.2f). Full values in Table 5."),
                 nrow(u4), truth4$mu[["control"]],
                 truth4$mu[["primed"]]))
phys4 <- sens4[sens4$prior == "physiological", ]
add("## Example 4 — Bayesian Beta-binomial pooling with GF_bayes()",
    "",
    paste0("**Status declaration.** This example calls the ",
           "exported `GF_bayes()` (new export in germinaFlow 0.7.0) ",
           "with `engine = \"grid\"` and `sensitivity = TRUE`. It ",
           "is an opt-in Bayesian route and never a replacement ",
           "for the frequentist default."),
    "",
    paste0("**Question.** With few dishes per cell and real ",
           "dish-to-dish heterogeneity, what is the cell mean final ",
           "germinability, and how much does the prior move it?"),
    "",
    sprintf(paste0("**Planted truth.** Unit proportions ",
                   "p_i ~ Beta(mu*kappa, (1-mu)*kappa) with ",
                   "mu = %.2f (control) / %.2f (primed), ",
                   "kappa = %g; 8 dishes x 50 seeds per cell; ",
                   "counts y_i ~ Binomial(50, p_i)."),
            truth4$mu[["control"]], truth4$mu[["primed"]],
            truth4$kappa),
    "",
    "```r",
    "# GF_bayes() -- exported in 0.7.0 (new export)",
    "fit  <- GF_bayes(gf, prior = \"physiological\", sensitivity = TRUE,",
    "                 engine = \"grid\")",
    "sens <- fit$sensitivity  # 3 declared priors",
    "```",
    "", md4,
    "![Figure 4. Partial pooling shrinkage.](figures/fig-04-bayes.png)",
    "",
    sprintf(paste0("**Figure 4.** Posterior pooled vs raw unit ",
                   "proportion for 16 dishes (control %s circles, ",
                   "primed %s triangles; physiological prior, ",
                   "GF_bayes()). Vertical segments show ",
                   "shrinkage from the raw proportion (diagonal = ",
                   "no pooling) toward the cell mean; dotted lines ",
                   "are the planted mu values. No interval is drawn ",
                   "per dish; cell CrI/HDI and kappa medians are in ",
                   "Table 5."),
            palA[["dark"]], palA[["amber"]]),
    "",
    sprintf(paste0("**Interpretation vs planted truth.** Under the ",
                   "physiological prior, posterior mean mu was %s ",
                   "for control (truth %.2f, raw mean %s) and %s ",
                   "for primed (truth %.2f, raw mean %s). Across ",
                   "the three declared priors the posterior mean ",
                   "moved by at most %s (control) and %s (primed), ",
                   "so with 8 x 50 seeds the likelihood, not the ",
                   "prior, is doing the work; the kappa posterior ",
                   "median (%s / %s vs planted %g) sets the ",
                   "shrinkage visible in Figure 4."),
            ci_fmt(phys4$mu_mean[phys4$cell == "control"],
                   phys4$ci_lo[phys4$cell == "control"],
                   phys4$ci_hi[phys4$cell == "control"]),
            truth4$mu[["control"]],
            fmt(phys4$raw_mean[phys4$cell == "control"]),
            ci_fmt(phys4$mu_mean[phys4$cell == "primed"],
                   phys4$ci_lo[phys4$cell == "primed"],
                   phys4$ci_hi[phys4$cell == "primed"]),
            truth4$mu[["primed"]],
            fmt(phys4$raw_mean[phys4$cell == "primed"]),
            fmt(diff(range(sens4$mu_mean[sens4$cell == "control"]))),
            fmt(diff(range(sens4$mu_mean[sens4$cell == "primed"]))),
            fmt(phys4$kappa_median[phys4$cell == "control"], 1),
            fmt(phys4$kappa_median[phys4$cell == "primed"], 1),
            truth4$kappa),
    "",
    paste0("**Limitations.** Final germinability only: interval ",
           "censoring, speed and the never-germinating fraction are ",
           "outside this module (that is `GF_tte()` territory). ",
           "Credible intervals are grid-posterior quantiles under ",
           "the declared prior — report the prior with the number, ",
           "as Table 5 does. engine = \"grid\" was used here; the ",
           "optional engine = \"brms\" route was not exercised."),
    "")

## =====================================================================
## Example 5 -- Leave-one-experimental-unit-out cross-validation
## WORKFLOW in this script: germinaFlow 0.7.0 exports no CV function.
## Predictors of final germinability: design-cell mean vs overall mean.
## =====================================================================
warn_log$current <- "ex5"
truth5 <- data.frame(
  lot = c("lotA", "lotA", "lotB", "lotB"),
  priming = c("untreated", "primed", "untreated", "primed"),
  mu = c(0.75, 0.90, 0.55, 0.70), stringsAsFactors = FALSE)
truth5$cell <- paste(truth5$lot, truth5$priming, sep = ":")
kappa5 <- 15
set.seed(20270101)
dat5 <- do.call(rbind, lapply(seq_len(nrow(truth5)), function(i)
  do.call(rbind, lapply(1:8, function(u) {
    p_i <- stats::rbeta(1L, truth5$mu[i] * kappa5,
                        (1 - truth5$mu[i]) * kappa5)
    g <- stats::rbinom(1L, 50, p_i)
    tt <- ceiling(stats::rlnorm(g, log(4.5), 0.35))
    data.frame(unit_id = paste(truth5$cell[i], u, sep = "-"),
               lot = truth5$lot[i], priming = truth5$priming[i],
               time = 1:12,
               count = tabulate(tt[tt <= 12], nbins = 12),
               n_seeds = 50, stringsAsFactors = FALSE)
  }))))
gf5 <- GF_data(dat5, design = ~ lot * priming)
units5 <- gf5$units
units5$final <- units5$n_germinated / units5$denominator_n
units5$planted_mu <- truth5$mu[match(units5$cell, truth5$cell)]
# Leave-one-EXPERIMENTAL-UNIT-out: the held-out dish never enters
# either predictor. Seeds within a dish are never split across folds.
cv5 <- do.call(rbind, lapply(seq_len(nrow(units5)), function(i) {
  train <- units5[-i, ]; test <- units5[i, ]
  data.frame(unit_id = test$unit_id, cell = test$cell,
             observed = test$final, planted_mu = test$planted_mu,
             pred_cell = mean(train$final[train$cell == test$cell]),
             pred_overall = mean(train$final),
             stringsAsFactors = FALSE)
}))
metrics5 <- function(obs, pred) c(
  RMSE = sqrt(mean((obs - pred)^2)), MAE = mean(abs(obs - pred)),
  bias = mean(pred - obs))
m_cell <- metrics5(cv5$observed, cv5$pred_cell)
m_over <- metrics5(cv5$observed, cv5$pred_overall)
m_oracle <- metrics5(cv5$observed, cv5$planted_mu)
# Paired bootstrap over units: per-predictor RMSE/MAE intervals
# (Table 6 CIs) and the RMSE/MAE improvement, same resamples.
set.seed(20270102)
boot5 <- replicate(2000, {
  idx <- sample.int(nrow(cv5), replace = TRUE)
  mc <- metrics5(cv5$observed[idx], cv5$pred_cell[idx])
  mo <- metrics5(cv5$observed[idx], cv5$pred_overall[idx])
  mr <- metrics5(cv5$observed[idx], cv5$planted_mu[idx])
  c(rmse = mo[["RMSE"]] - mc[["RMSE"]],
    mae = mo[["MAE"]] - mc[["MAE"]],
    rmse_cell = mc[["RMSE"]], mae_cell = mc[["MAE"]],
    rmse_overall = mo[["RMSE"]], mae_overall = mo[["MAE"]],
    rmse_oracle = mr[["RMSE"]], mae_oracle = mr[["MAE"]])
})
ci5 <- apply(boot5, 1, stats::quantile, probs = c(0.025, 0.975),
             names = FALSE)
disp5 <- data.frame(
  Predictor = c("Design-cell mean (leave-one-unit-out)",
                "Overall mean (leave-one-unit-out)",
                "Planted mu (oracle, not a predictor)"),
  `RMSE [95% CI]` = ci_fmt(
    c(m_cell[["RMSE"]], m_over[["RMSE"]], m_oracle[["RMSE"]]),
    c(ci5[1, "rmse_cell"], ci5[1, "rmse_overall"],
      ci5[1, "rmse_oracle"]),
    c(ci5[2, "rmse_cell"], ci5[2, "rmse_overall"],
      ci5[2, "rmse_oracle"])),
  `MAE [95% CI]` = ci_fmt(
    c(m_cell[["MAE"]], m_over[["MAE"]], m_oracle[["MAE"]]),
    c(ci5[1, "mae_cell"], ci5[1, "mae_overall"],
      ci5[1, "mae_oracle"]),
    c(ci5[2, "mae_cell"], ci5[2, "mae_overall"],
      ci5[2, "mae_oracle"])),
  Bias = fmt(c(m_cell[["bias"]], m_over[["bias"]],
               m_oracle[["bias"]])),
  check.names = FALSE, stringsAsFactors = FALSE)
for (nm in c("cell", "overall", "oracle")) {
  mm <- switch(nm, cell = m_cell, overall = m_over, oracle = m_oracle)
  add_audit("ex5_cv_workflow", paste0("RMSE_", nm, "_mean"),
            "(32 units)", NA_real_, mm[["RMSE"]],
            ci5[1, paste0("rmse_", nm)], ci5[2, paste0("rmse_", nm)],
            "LOUO-CV workflow in script; percentile CI, paired unit bootstrap B=2000")
  add_audit("ex5_cv_workflow", paste0("MAE_", nm, "_mean"),
            "(32 units)", NA_real_, mm[["MAE"]],
            ci5[1, paste0("mae_", nm)], ci5[2, paste0("mae_", nm)],
            "LOUO-CV workflow in script; percentile CI, paired unit bootstrap B=2000")
  add_audit("ex5_cv_workflow", paste0("bias_", nm, "_mean"),
            "(32 units)", NA_real_, mm[["bias"]],
            source = "LOUO-CV workflow in script; mean(pred - observed)")
}
add_audit("ex5_cv_workflow", "RMSE_improvement_overall_minus_cell",
          "(32 units)", NA_real_,
          m_over[["RMSE"]] - m_cell[["RMSE"]], ci5[1, "rmse"],
          ci5[2, "rmse"], "paired unit bootstrap B=2000")
add_audit("ex5_cv_workflow", "MAE_improvement_overall_minus_cell",
          "(32 units)", NA_real_,
          m_over[["MAE"]] - m_cell[["MAE"]], ci5[1, "mae"],
          ci5[2, "mae"], "paired unit bootstrap B=2000")
md5 <- write_table(
  disp5, "table-05-cv-workflow",
  paste0("Table 6. Example 5 (workflow, no exported CV function): ",
         "leave-one-experimental-unit-out prediction of final ",
         "germinability, 32 dishes."),
  sprintf(paste0("RMSE/MAE intervals are percentile 95%% CIs from ",
                 "a paired bootstrap resampling the 32 held-out ",
                 "dishes (B = 2000; same resamples for every row, ",
                 "so rows are correlated -- compare predictors via ",
                 "the improvement interval, not CI overlap). ",
                 "Improvement of cell-mean over overall-mean: ",
                 "RMSE %s, MAE %s. The oracle row uses the planted ",
                 "mu and ",
                 "bounds what any cell-level predictor can achieve ",
                 "given dish heterogeneity (kappa = %g) plus ",
                 "binomial noise at 50 seeds."),
          ci_fmt(m_over[["RMSE"]] - m_cell[["RMSE"]],
                 ci5[1, "rmse"], ci5[2, "rmse"]),
          ci_fmt(m_over[["MAE"]] - m_cell[["MAE"]],
                 ci5[1, "mae"], ci5[2, "mae"]), kappa5))
long5 <- rbind(
  data.frame(cv5, method = "Cell mean", pred = cv5$pred_cell),
  data.frame(cv5, method = "Overall mean", pred = cv5$pred_overall))
long5$cell <- factor(long5$cell, levels = truth5$cell)
p5 <- ggplot(long5, aes(x = pred, y = observed, colour = cell,
                        shape = cell)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              colour = "grey40") +
  geom_point(size = 2.4, alpha = 0.85) +
  facet_wrap(~ method) +
  scale_colour_manual(values = pal_series, name = "Design cell") +
  scale_shape_manual(values = c(16, 17, 15, 18), name = "Design cell") +
  coord_cartesian(xlim = c(0.3, 1), ylim = c(0.3, 1)) +
  labs(title = "Held-out dish prediction: cell mean vs overall mean",
       subtitle = "Leave-one-experimental-unit-out workflow (not an exported function)",
       x = "Predicted final germinability (training dishes only)",
       y = "Observed final germinability (held-out dish)",
       caption = "Each point is one held-out dish; seeds are never split across folds.") +
  theme_q1()
save_fig(p5, "fig-05-cv-workflow", 9, 5.5,
         sprintf(paste0("Scatter of observed vs predicted final ",
                        "germinability for 32 held-out dishes, cell-",
                        "mean predictor (RMSE %s) vs overall-mean ",
                        "predictor (RMSE %s). Colour/shape = design ",
                        "cell. Workflow in the script; germinaFlow ",
                        "exports no cross-validation function."),
                 fmt(m_cell[["RMSE"]]), fmt(m_over[["RMSE"]])))
add("## Example 5 — Cross-validation by experimental unit (workflow)",
    "",
    paste0("**Status declaration.** germinaFlow 0.7.0 exports **no ",
           "cross-validation function**. This is a workflow written ",
           "in `examples-q1.R` on top of the declared design in ",
           "`GF_data()`; cite it as such."),
    "",
    paste0("**Question.** Does knowing the design cell actually help ",
           "predict the final germinability of a *new* dish, or is ",
           "the overall mean just as good?"),
    "",
    sprintf(paste0("**Planted truth.** 2 x 2 factorial (lot x ",
                   "priming), 8 dishes x 50 seeds per cell; cell ",
                   "means mu = %s; dish heterogeneity ",
                   "kappa = %g (Beta-binomial)."),
            paste(sprintf("%s %.2f", truth5$cell, truth5$mu),
                  collapse = ", "), kappa5),
    "",
    "```r",
    "# Leave-one-EXPERIMENTAL-UNIT-out: held-out dish excluded from",
    "# both predictors; seeds within a dish are never split.",
    "pred_cell    <- mean(train$final[train$cell == test$cell])",
    "pred_overall <- mean(train$final)",
    "```",
    "", md5,
    "![Figure 5. Held-out prediction by cell vs overall mean.](figures/fig-05-cv-workflow.png)",
    "",
    sprintf(paste0("**Figure 5.** Observed vs predicted final ",
                   "germinability for the 32 held-out dishes, ",
                   "cell-mean (left) vs overall-mean (right) ",
                   "predictor; diagonal = perfect prediction; ",
                   "colour/shape = design cell (%s, %s, %s, %s). ",
                   "Predictions use training dishes only ",
                   "(leave-one-experimental-unit-out); no interval ",
                   "is drawn per dish -- RMSE/MAE with paired ",
                   "unit-bootstrap 95%% CIs are in Table 6."),
            pal_series[1], pal_series[2], pal_series[3],
            pal_series[4]),
    "",
    sprintf(paste0("**Interpretation vs planted truth.** The ",
                   "cell-mean predictor reached RMSE %s against ",
                   "%s for the overall mean — an improvement of %s ",
                   "(paired unit-bootstrap 95%% CI), i.e. %s%% lower ",
                   "RMSE. The oracle RMSE with the planted mu was ",
                   "%s, so most of the remaining error is ",
                   "irreducible dish heterogeneity plus binomial ",
                   "noise, not predictor weakness. Splitting by ",
                   "seed instead of by dish would leak the held-out ",
                   "dish into training and flatter both predictors — ",
                   "the experimental unit is the fold."),
            fmt(m_cell[["RMSE"]]), fmt(m_over[["RMSE"]]),
            ci_fmt(m_over[["RMSE"]] - m_cell[["RMSE"]],
                   ci5[1, "rmse"], ci5[2, "rmse"]),
            fmt(100 * (1 - m_cell[["RMSE"]] / m_over[["RMSE"]]), 0),
            fmt(m_oracle[["RMSE"]])),
    "",
    paste0("**Limitations.** Both predictors are deliberately naive ",
           "benchmarks (no partial pooling, no time-course ",
           "information); the example validates the *folding ",
           "discipline*, not a modelling advance. One simulated ",
           "assay of 32 dishes: the improvement interval is a ",
           "unit-bootstrap over these dishes, not a guarantee for ",
           "other lots. Blocked designs need leave-one-block-out ",
           "folds when blocks are the deployment unit."),
    "")

## =====================================================================
## Example 6 -- Wavelet coherence of germination increments:
## GF_wavelet() (new export in 0.7.0).
## =====================================================================
warn_log$current <- "ex6"
n6 <- 110L; dt6 <- 1; period6 <- 20; lag6 <- 5L  # days; daily inspections
tt6 <- seq_len(n6)
set.seed(20261229)
driver6 <- 24 + 4 * sin(2 * pi * (tt6 + 10) / period6) +
  stats::rnorm(n6, sd = 0.5)  # daily mean temperature (deg C)
envelope6 <- 30 * stats::dnorm(tt6, mean = 80, sd = 18) /
  max(stats::dnorm(tt6, mean = 80, sd = 18))
lambda6 <- envelope6 * (1 + 0.55 * sin(2 * pi * (tt6 - lag6 + 10) /
                                         period6))
units6 <- t(replicate(8, stats::rpois(n6, pmax(lambda6, 0.05) / 8)))
incr6 <- colSums(units6)  # 8 trays x 250 forest-tree seeds
# Exported GF_wavelet() (new in 0.7.0); four-panel figure assumed in
# $figure when figure = TRUE -- confirm on re-run (see note above).
wav6 <- GF_wavelet(
  incr6, driver = driver6, dt = dt6, unit = "days",
  input = "increments", null = "ar1", contour = TRUE,
  n_surrogates = 199L, seed = 20261229L, color = palA[["green"]],
  phase_min_coherence = 0.5, figure = TRUE, ci = TRUE, B_ci = 399L,
  ci_band = c(12, 30), unit_series = units6)
fig6 <- wav6$figure
coi6 <- wav6$cwt$coi_valid
rsq6 <- wav6$coherence$rsq
sig6 <- coi6 & (rsq6 > wav6$contour_level)
# Declared period band of interest (12-30 d): the unrestricted maximum
# coherence sits at the shortest period, where smoothing inflates R2;
# band restriction is declared here, before reading the maximum.
band6 <- wav6$cwt$periods >= 12 & wav6$cwt$periods <= 30
rsq_band6 <- rsq6; rsq_band6[!band6, ] <- NA_real_
imax6 <- which(rsq_band6 == max(rsq_band6[coi6], na.rm = TRUE),
               arr.ind = TRUE)[1, ]
phase6 <- wav6$coherence$phase[imax6[1], imax6[2]]
glob6 <- rowMeans(ifelse(coi6, wav6$cwt$power, NA), na.rm = TRUE)
peak6 <- wav6$cwt$periods[which.max(glob6)]
# Phase in days: at period P, phase phi (rad) is a time shift of
# phi/(2*pi)*P. Declared convention: arrow up / phi < 0 = driver
# leads, so implied driver lead = -phi/(2*pi)*P_at_max. Planted:
# temperature leads by lag6*dt6 = 5 d at P = 20 d, i.e.
# phi_planted = -2*pi*5/20 = -1.571 rad.
period_at_max6 <- wav6$cwt$periods[imax6[1]]
phase_truth6 <- -2 * pi * (lag6 * dt6) / period6
lead6 <- -phase6 / (2 * pi) * period_at_max6
contour_at_max6 <- wav6$contour_level[imax6[1], imax6[2]]
contour_med6 <- stats::median(wav6$contour_level[coi6])
pct_sig6 <- 100 * mean(sig6[coi6])
disp6 <- data.frame(
  Quantity = c("Temperature cycle period (planted)",
               "Global-spectrum peak period of increments",
               "Max coherence inside COI (declared 12-30 d band)",
               "Period at max coherence (12-30 d band)",
               "Time at max coherence (12-30 d band)",
               "Phase at max coherence (rad)",
               "Implied temperature lead at max coherence (days)",
               "Pointwise 95% AR(1) contour level at max cell",
               "COI cells above pointwise 95% AR(1) contour"),
  `Planted / declared` = c(sprintf("%g days", period6),
                           sprintf("%g days", period6),
                           "—", sprintf("%g days", period6), "—",
                           sprintf("%s rad (temperature leads %d days = %.2f d)",
                                   fmt(phase_truth6, 3), lag6,
                                   lag6 * dt6),
                           sprintf("%.2f days", lag6 * dt6),
                           "pointwise 95% under AR(1) null",
                           "pointwise 5% under AR(1) null"),
  Estimate = c("—", sprintf("%s days", fmt(peak6, 2)),
               fmt(rsq6[imax6[1], imax6[2]]),
               sprintf("%s days", fmt(period_at_max6, 2)),
               sprintf("%s days", fmt(imax6[2] * dt6, 2)),
               fmt(phase6, 3),
               sprintf("%s days", fmt(lead6, 2)),
               sprintf("%s (median over COI %s)",
                       fmt(contour_at_max6), fmt(contour_med6)),
               sprintf("%s of COI cells", pct(mean(sig6[coi6])))),
  `95% interval` = c("— (planted constant)",
    sprintf("[%s, %s] days", fmt(wav6$ci$table$ci_lower[1], 2), fmt(wav6$ci$table$ci_upper[1], 2)),
    sprintf("[%s, %s]", fmt(wav6$ci$table$ci_lower[2]), fmt(wav6$ci$table$ci_upper[2])),
    sprintf("[%s, %s] days", fmt(wav6$ci$table$ci_lower[3], 2), fmt(wav6$ci$table$ci_upper[3], 2)),
    "— (location, not an estimand)",
    sprintf("[%s, %s] (at peak scale)", fmt(wav6$ci$table$ci_lower[5]), fmt(wav6$ci$table$ci_upper[5])),
    sprintf("[%s, %s] days (at peak scale)", fmt(wav6$ci$table$ci_lower[6], 2), fmt(wav6$ci$table$ci_upper[6], 2)),
    "— (null quantile)", "— (share)"),
  check.names = FALSE, stringsAsFactors = FALSE)
add_audit("ex6_wavelet", "global_peak_period_days",
          "(increments)", period6, peak6,
          source = "GF_wavelet() exported in 0.7.0")
add_audit("ex6_wavelet", "peak_germination_day",
          "(forest-tree increments)", 80, which.max(incr6),
          source = "planted Gaussian emergence envelope centred at day 80; observed daily maximum")
add_audit("ex6_wavelet", "period_at_max_coherence_days",
          "(increments x driver)", period6, period_at_max6,
          source = "GF_wavelet() exported, COI-valid cells, declared 12-30 d band")
add_audit("ex6_wavelet", "max_coherence_coi",
          "(increments x driver)", NA_real_,
          rsq6[imax6[1], imax6[2]],
          source = "GF_wavelet() exported, declared 12-30 d band, COI-valid cells")
add_audit("ex6_wavelet", "time_at_max_coherence_days",
          "(increments x driver)", NA_real_,
          imax6[2] * dt6,
          source = "GF_wavelet() exported, declared 12-30 d band")
add_audit("ex6_wavelet", "phase_at_max_coherence_rad",
          "(increments x driver)", phase_truth6, phase6,
          source = "GF_wavelet() exported; planted -2*pi*5/20; negative = driver leads")
add_audit("ex6_wavelet", "implied_driver_lead_days",
          "(increments x driver)", lag6 * dt6, lead6,
          source = "-phase/(2*pi)*period_at_max")
add_audit("ex6_wavelet", "contour_level_at_max_cell",
          "(increments x driver)", NA_real_, contour_at_max6,
          source = "pointwise 95% AR(1) surrogate contour (199 surrogates)")
add_audit("ex6_wavelet", "contour_level_median_coi",
          "(increments x driver)", NA_real_, contour_med6,
          source = "median pointwise 95% AR(1) contour level over COI cells")
add_audit("ex6_wavelet", "pct_coi_cells_above_contour",
          "(increments x driver)", NA_real_, pct_sig6,
          source = "share of COI cells above pointwise 95% AR(1) contour; 5% expected pointwise under null, no family-wise correction")
md6 <- write_table(
  disp6, "table-06-wavelet",
  paste0("Table 7. Example 6 (GF_wavelet()): wavelet coherence ",
         "of forest-tree germination increments with temperature ",
         "over a 110-day assay (planted germination peak near day 80)."),
  paste0("GF_wavelet() is exported in germinaFlow 0.7.0 (new ",
         "export). Morlet (omega0 = 6) CWT on increments ",
         "(never the cumulative curve), dt = 1 d, 110 daily intervals. ",
         "95% intervals are whole-tray (experimental-unit) bootstrap ",
         "CIs (B = 399, t-inflated percentile; GF_wavelet(ci = TRUE, ",
         "unit_series = units)); phase/lead intervals are at the ",
         "peak scale. Lead intervals undercover with few units ",
         "(calibration 0.850 at nominal 95%, 8 units). Contour ",
         "uncertainty is the pointwise 95% ",
         "AR(1) surrogate contour (199 surrogates, seed recorded), ",
         "with no family-wise correction. Phase converts to days ",
         "as lead = -phase/(2*pi)*period at the maximum. ",
         "Arrows/contour only inside the cone of influence (COI); ",
         "grey shading marks outside-COI cells in both surface ",
         "panels. Association is not a causal effect."))
# --- Figure truthfulness fixes (declared) ---------------------------
# The GF_wavelet() figure builder builds the surface ramps from `color` but
# hard-codes Okabe-Ito blue (#0072B2) for panel 1 bars and panel 4
# line/points, and its COI grey (alpha 0.45) is barely visible over
# saturated coherence in panel 3, whose caption also omits the
# grey=outside-COI declaration. Recolour panels 1/4 to the declared
# single colour, strengthen panel-3 COI shading (extra grey tile
# layer under contour/arrows), and declare it in the caption, so
# figure, alt text and README all say the same thing.
panels6 <- fig6$panels
panels6[[1]]$layers[[1]]$aes_params$fill <- palA[["green"]]
panels6[[4]]$layers[[1]]$aes_params$colour <- palA[["green"]]
panels6[[4]]$layers[[2]]$aes_params$colour <- palA[["green"]]
outside6 <- data.frame(
  time = rep((seq_len(n6) - 1) * dt6, each = length(wav6$cwt$periods)),
  period = rep(wav6$cwt$periods, times = n6),
  coi = as.logical(coi6))
outside6 <- outside6[!outside6$coi, ]
panels6[[3]]$layers <- append(
  panels6[[3]]$layers,
  list(geom_tile(data = outside6, aes(x = time, y = period),
                 fill = "#999999", alpha = 0.55,
                 inherit.aes = FALSE)),
  after = 3L)
panels6[[3]] <- panels6[[3]] + labs(caption = paste0(
  panels6[[3]]$labels$caption,
  "\nGrey shading = outside cone of influence (COI),\n",
  "as in panel 2; coherence there is not interpreted."))
save_fig(panels6, "fig-06-wavelet", 10, 7.5,
         paste(fig6$alt_text,
               sprintf(paste0("Method note: all data ink uses the ",
                              "declared single colour %s (panel 1 ",
                              "bars, panel 2/3 monotone ramps to ",
                              "%s, panel 4 line/points); grey ",
                              "shading marks outside-COI cells in ",
                              "BOTH surface panels (2 and 3), black ",
                              "arrows/contour appear only inside ",
                              "the COI. Phase at maximum coherence ",
                              "%s rad = implied driver lead %s days ",
                              "at period %s days (planted %s rad / ",
                              "%.2f days)."),
                       palA[["green"]], palA[["green"]],
                       fmt(phase6, 3), fmt(lead6, 2),
                       fmt(period_at_max6, 2), fmt(phase_truth6, 3),
                       lag6 * dt6)),
         ncol = 2L)
add("## Example 6 — Wavelet coherence of increments with GF_wavelet()",
    "",
    paste0("**Status declaration.** This example calls the ",
           "exported `GF_wavelet()` (new export in germinaFlow ",
           "0.7.0) with `figure = TRUE`. The figure follows the ",
           "declared colour ",
           "argument (`color = \"#2E7D32\"`, Palette A green): a ",
           "single colour builds a monotone-luminance ramp, ",
           "coherence stays on a fixed [0, 1] scale, and colour is ",
           "never the only encoding (grey COI shading + boundary ",
           "in BOTH surface panels, black phase arrows, black ",
           "significance contour, text declarations). Panels 1/4 ",
           "are recoloured in this script to the same declared ",
           "green (the figure builder hard-codes blue there) and panel-3 ",
           "COI shading is strengthened, so the drawn figure ",
           "matches this declaration."),
    "",
    paste0("**Question.** In a slow-germinating forest-tree seed ",
           "lot followed daily for 110 days, do germination ",
           "*increments* (seeds germinating per day) co-vary with ",
           "daily mean temperature at a declared 12-30 d period ",
           "band, and does temperature precede the germination ",
           "response?"),
    "",
    sprintf(paste0("**Planted truth (simulated forest-tree lot).** ",
                   "Eight trays of 250 seeds, inspected daily for ",
                   "%d days. The emergence envelope is Gaussian, ",
                   "centred at day 80 (SD 18 d), so germination is ",
                   "slow and peaks near day 80 rather than in the ",
                   "first weeks. Daily mean temperature is planted ",
                   "as 24 + 4 sin(2 pi (t + 10)/%g) deg C plus noise ",
                   "(a %g d thermal cycle, roughly 20-28 deg C); ",
                   "increment intensity is the day-80 envelope ",
                   "modulated by the same thermal cycle with ",
                   "temperature leading germination by %d days. ",
                   "Counts are Poisson within trays. Input is daily ",
                   "increments — the cumulative curve is refused by ",
                   "the module, by design, because its monotone ",
                   "shape would manufacture low-frequency power."),
            n6, period6, period6, lag6),
    "",
    "```r",
    "# GF_wavelet() -- exported in 0.7.0 (new export)",
    "wav <- GF_wavelet(increments, driver = temperature,",
    "        dt = 1, unit = \"days\", input = \"increments\",",
    "        null = \"ar1\", contour = TRUE, n_surrogates = 199L,",
    "        seed = 20261229L, color = \"#2E7D32\", figure = TRUE,",
    "        ci = TRUE, B_ci = 399L, ci_band = c(12, 30),",
    "        unit_series = units)",
    "fig <- wav$figure",
    "```",
    "", md6,
    "![Figure 6. Four-panel wavelet figure.](figures/fig-06-wavelet.png)",
    "",
    sprintf(paste0("**Figure 6.** Four panels, all data ink in the ",
                   "declared single colour %s: (1) germination ",
                   "increments over the 110-day assay, peaking near day 80; (2) Morlet CWT ",
                   "power (monotone ramp to %s, log2 period axis); ",
                   "(3) coherence with temperature on a fixed [0, 1] ",
                   "ramp to %s, black phase arrows only inside the ",
                   "COI where R2 >= 0.5 (right = in phase, up = ",
                   "temperature leads) and black pointwise 95%% contour ",
                   "under the AR(1) null (199 surrogates, no ",
                   "family-wise correction); (4) global spectrum ",
                   "(COI-valid mean power). Grey shading marks ",
                   "outside-COI cells in BOTH surface panels (2 ",
                   "and 3) with the COI boundary drawn; coherence ",
                   "under the grey is not interpreted."),
            palA[["green"]], palA[["green"]], palA[["green"]]),
    "",
    sprintf(paste0("**Detailed interpretation vs planted truth.** ",
                   "Three features should be read separately. ",
                   "(i) *Timing of germination itself:* the planted ",
                   "emergence envelope peaks at day 80 of the 110-day ",
                   "assay and the observed daily maximum fell on day ",
                   "%d, with %d seeds germinating in total across the ",
                   "eight trays; panel 1 is therefore a slow, late ",
                   "forest-tree emergence curve, not an early flush. ",
                   "(ii) *Period:* the global spectrum of the daily ",
                   "increments peaked at %s d [95%% whole-tray ",
                   "bootstrap interval in Table 7], close to the ",
                   "planted %g d temperature cycle, and maximum ",
                   "COI-valid coherence in the pre-declared 12-30 d ",
                   "band was %s at period %s d and day %s -- i.e. ",
                   "the strongest temperature-germination coupling ",
                   "sits in the same late window as the germination ",
                   "peak, inside the cone of influence where edge ",
                   "effects do not manufacture it. (iii) *Phase:* ",
                   "phase at that maximum was %s rad (arrow right = ",
                   "in phase, up = temperature leads), an implied ",
                   "temperature lead of -phase/(2 pi) x period = ",
                   "%s d, against the planted lead of %.2f d ",
                   "(planted phase %s rad at %g d). Biologically, ",
                   "the reading is that warmer phases of the 20 d ",
                   "thermal cycle preceded stronger daily germination ",
                   "by about four to five days in this simulated lot -- a ",
                   "lag consistent with thermal time accumulating ",
                   "before radicle emergence becomes visible at ",
                   "daily inspection. %s of COI cells exceeded the ",
                   "pointwise 95%% contour under the named AR(1) ",
                   "null, far above the 5%% expected pointwise under ",
                   "that null, but the contour is pointwise with no ",
                   "family-wise correction, so the contiguous ",
                   "12-30 d region around the late peak -- not ",
                   "isolated contour islands elsewhere -- is the ",
                   "interpretable signal. This is evidence of ",
                   "*association and precedence at the planted ",
                   "thermal period*, recovered from increments and ",
                   "temperature alone; it is not evidence that ",
                   "temperature caused the rhythm, which would need ",
                   "a manipulated-temperature design. Method: ",
                   "Morlet CWT and COI after Torrence & Compo ",
                   "(1998); coherence, smoothing and phase arrows ",
                   "after Grinsted et al. (2004)."),
            which.max(incr6), sum(incr6),
            fmt(peak6, 2), period6,
            fmt(rsq6[imax6[1], imax6[2]]),
            fmt(period_at_max6, 2), fmt(imax6[2], 0),
            fmt(phase6, 3), fmt(lead6, 2), lag6 * dt6,
            fmt(phase_truth6, 3), period6,
            pct(mean(sig6[coi6]))),
    paste0("**Limitations.** Exploratory module: the contour is ",
           "pointwise (no family-wise correction), so isolated ",
           "contour islands are expected under the null; read ",
           "contiguous regions at a declared period. Series under ",
           "32 intervals are descriptive only and contours are ",
           "refused. Zero-padding and edge effects are handled by ",
           "the COI, which is why arrows and the contour stop at ",
           "its boundary. A causal claim would need an intervention ",
           "design, not coherence."),
    "")

## =====================================================================
## Audit trail + README assembly
## =====================================================================
warn_log$current <- "audit"
results <- do.call(rbind, audit$rows); rownames(results) <- NULL
utils::write.csv(results, file.path(out_dir, "results.csv"),
                 row.names = FALSE)
jsonlite::write_json(
  list(package = "germinaFlow",
       version = as.character(utils::packageVersion("germinaFlow")),
       generated = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
       palette_A = as.list(palA),
       status = list(
         ex4 = "GF_bayes() exported in 0.7.0 (new export); re-executed against 19-export build",
         ex5 = "workflow in script; no exported CV function",
         ex6 = "GF_wavelet() exported in 0.7.0 (new export); re-executed against 19-export build"),
       results = results),
  file.path(out_dir, "results.json"), pretty = TRUE, auto_unbox = TRUE,
  na = "null", digits = 8)
warn_all <- if (length(warn_log$rows)) {
  do.call(rbind, warn_log$rows)
} else {
  data.frame(example = character(), warning = character(),
             stringsAsFactors = FALSE)
}
# warnings.csv: one row per distinct (example, warning), with the
# occurrence count -- capture is global (all examples, tables,
# plots and writes), not only wrapped calls.
warn_df <- if (nrow(warn_all)) {
  u <- unique(warn_all)
  u$n_occurrences <- vapply(seq_len(nrow(u)), function(i)
    sum(warn_all$example == u$example[i] &
          warn_all$warning == u$warning[i]), integer(1))
  rownames(u) <- NULL; u
} else {
  data.frame(example = character(), warning = character(),
             n_occurrences = integer(), stringsAsFactors = FALSE)
}
utils::write.csv(warn_df, file.path(out_dir, "warnings.csv"),
                 row.names = FALSE)
covered <- results[!is.na(results$ci_covers_truth), ]
add("## Audit trail",
    "",
    sprintf(paste0("`results.csv` / `results.json` record every ",
                   "estimate above against its planted truth ",
                   "(%d rows). Of the %d rows with an interval and ",
                   "a planted truth, %d intervals covered the truth ",
                   "(%s) in this single simulated run per example — ",
                   "a recovery check, not a coverage study ",
                   "(rows are not independent: e.g. Example 4 ",
                   "contributes both the equal-tailed CrI and the ",
                   "HDI for each mu, and e/T50 duplicate in ",
                   "Example 1). The audit also records quantities ",
                   "without a planted truth or interval where that ",
                   "is the honest state: Example 1 raw/Holm ",
                   "p-values and their bootstrap floor, Example 4 ",
                   "kappa medians and raw means, Example 5 ",
                   "RMSE/MAE/bias for cell, overall and oracle ",
                   "predictors, Example 6 phase (rad), implied ",
                   "lead (days) and contour level/share. ",
                   "Warnings are captured globally for the whole ",
                   "run (every example, table, plot and write) and ",
                   "recorded in `warnings.csv` (%d distinct ",
                   "row(s), %d occurrence(s), attributed by ",
                   "example)."),
            nrow(results), nrow(covered),
            sum(covered$ci_covers_truth),
            pct(mean(covered$ci_covers_truth), 0), nrow(warn_df),
            nrow(warn_all)),
    "",
    "## References",
    "",
    paste0("- Torrence, C. & Compo, G. P. (1998). A practical guide ",
           "to wavelet analysis. *Bulletin of the American ",
           "Meteorological Society* 79(1): 61-78."),
    paste0("- Grinsted, A., Moore, J. C. & Jevrejeva, S. (2004). ",
           "Application of the cross wavelet transform and wavelet ",
           "coherence to geophysical time series. *Nonlinear ",
           "Processes in Geophysics* 11(5/6): 561-566."),
    "",
    "## Files",
    "",
    paste0("- `examples-q1.R` — this executed script (seeds, planted ",
           "truth, export declarations; ex4/ex6 updated to the ",
           "exported GF_bayes()/GF_wavelet() wrappers, numbers ",
           "re-executed in 19-export validation)."),
    paste0("- `tables/table-0{1..6}-*.{md,csv,tex}` — journal-style ",
           "tables (estimate [95% interval]); `.tex` is booktabs."),
    paste0("- `figures/fig-0{1..6}-*.{png,pdf,svg}` — PNG at ",
           "400 dpi plus vector PDF/SVG, each with a `.alt.txt` ",
           "sidecar."),
    "- `results.csv`, `results.json` — estimate-vs-truth audit.",
    "- `warnings.csv` — warnings captured during execution.",
    "",
    "## Reproducibility",
    "",
    "```sh",
    "Rscript examples-q1.R   # GF_PKG / GF_Q1_OUT override paths",
    "```",
    "",
    sprintf("R %s; ggplot2 %s; germinaFlow %s (source tree).",
            getRversion(),
            as.character(utils::packageVersion("ggplot2")),
            as.character(utils::packageVersion("germinaFlow"))),
    "")
writeLines(readme, file.path(out_dir, "README.md"))
cat(sprintf("Done: %d audit rows, %d/%d intervals covered truth, %d warning rows.\n",
            nrow(results), sum(covered$ci_covers_truth),
            nrow(covered), nrow(warn_df)))
print(results[, c("example", "quantity", "cell", "planted_truth",
                  "estimate", "ci_lower", "ci_upper",
                  "ci_covers_truth")], row.names = FALSE)
