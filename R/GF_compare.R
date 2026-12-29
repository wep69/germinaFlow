#' Compare design cells on declared estimands, with family and letters status
#'
#' Pairwise contrasts between design cells (or covariate profiles) on
#' the estimands of a [GF_tte()] fit, of [GF_indices()] or of
#' [GF_vigor()] (seedling vigor indices per cell; log scale for
#' positive lengths/growth, identity for uniformity/vigor indices,
#' which can be negative), using one
#' declared bootstrap distribution as the single source of uncertainty.
#' The family of comparisons (which pairs, how many, which estimands)
#' is declared in the object, multiplicity adjustment is applied and
#' recorded, and grouping letters are computed -- never faked -- through
#' the public estimands-plus-covariance entry point
#' \code{ScottKnottX::SK_estimands(theta, vcov, labels, scale,
#' direction)} (published development version 0.4.0.9001), checked at
#' runtime. If \pkg{ScottKnottX} is absent or too old to export
#' \code{SK_estimands()}, \code{GF_compare()} returns the estimands,
#' contrasts and intervals, records exactly what is missing for letters,
#' and keeps \code{theta}/\code{vcov}/\code{labels}/\code{scale} per
#' estimand in \code{$letters_input}. Scott-Knott partitioning is never
#' reimplemented inside \pkg{germinaFlow}.
#'
#' @details
#' \strong{Estimands and scales.} Time-to-event: \code{d}, \code{e}
#' (model T50), \code{b}, \code{T10}/\code{T25}/\code{T50}/
#' \code{T75}/\code{T90} of the germinable fraction (the declared
#' basis, quartiles included) and \code{P(t)} at the fitted times.
#' Classical indices include the quartiles \code{t25}/\code{t75} on
#' their declared basis.
#' Indices: the classical indices per cell. Contrasts are computed on
#' the declared inference scale -- \strong{logit} for \eqn{d},
#' \eqn{P(t)}, germinability and synchrony, \strong{log} for
#' \eqn{e}/T50/quantiles/\eqn{b} and positive indices, identity for
#' the uncertainty index -- because those are the scales on which
#' grouping letters will be formed and on which bootstrap distributions
#' are closest to symmetric. The primary contrast is therefore an
#' \strong{odds ratio} (logit estimands) or a \strong{ratio} (log
#' estimands); the natural-scale \strong{difference} is reported
#' alongside, both with intervals from the same bootstrap
#' distribution: by default \code{ci_method = "t"} (contrast
#' \eqn{\pm t_{df}} \eqn{\times} bootstrap SD on the inference scale,
#' \eqn{df} from the resampling entities), because percentile
#' intervals undercover badly at 4 units per cell in the Phase 4
#' coverage simulation; \code{ci_method = "percentile"} gives
#' percentile intervals on the transformed scale, back-transformed.
#' A half-seed guard clips proportions away from 0 and 1 before the
#' logit (guard \eqn{= 0.5 /} total denominator seeds in the cell);
#' how often clipping touched the point estimate or the replicates is
#' recorded per contrast, because letters on \eqn{d \to 1} are
#' unstable and \eqn{P(t_{end})} is then the better estimand.
#'
#' \strong{Source of uncertainty (never mixed).} For [GF_tte()], the
#' bootstrap distribution stored in the fit is used by default; pass
#' \code{boot} (a [GF_bootstrap()] object, inferential contexts only)
#' to use that distribution instead, or \code{B} to draw a fresh
#' unit/block bootstrap. For [GF_indices()]/[GF_vigor()], which store no
#' replicates, a unit/block bootstrap is drawn (\code{B}, \code{seed})
#' unless \code{boot} is supplied. Sandwich/model covariances are
#' never mixed with bootstrap contrasts. The source, context, \code{B},
#' \code{B.used} and \code{B.failed} are recorded in the object and in
#' every contrast and per-cell estimand row (\code{B.failed} is shown
#' even when it is zero).
#'
#' If the bootstrap contrast distribution is degenerate (zero SD,
#' for example because every unit in both cells has the same vigor
#' index), the interval has zero width and the bootstrap p-value is
#' not a reliable measure of evidence; this is warned about and
#' recorded in \code{$warnings}.
#'
#' \strong{Family and multiplicity.} \code{pairs = "all"} (default)
#' declares every pair of cells/profiles; \code{pairs} can also be a
#' list of length-2 character vectors \code{c(reference, comparator)}
#' (contrast = comparator \eqn{-} reference on the inference scale) or
#' \code{"reference"} (every cell against the first). The family is
#' all contrasts in the call (estimands \eqn{\times} pairs) unless
#' \code{family_scope = "per_estimand"}. Two-sided bootstrap p-values
#' (\eqn{2 \min(P(\Delta \le 0), P(\Delta \ge 0))} with a
#' \eqn{(k+1)/(B+1)} correction so p is never reported as exactly 0)
#' are adjusted by \code{adjust}: \code{"holm"} (default; family-wise
#' error control, valid under arbitrary dependence between contrasts,
#' which bootstrap contrasts from one distribution certainly have),
#' \code{"bonferroni"} (also widens intervals to simultaneous
#' \eqn{1 - \alpha/m} percentile intervals), \code{"BH"} (false
#' discovery rate) or \code{"none"} (declared, not hidden). With Holm
#' or BH the intervals remain nominal per-contrast intervals and are
#' labelled as such -- adjusted p-values and nominal intervals answer
#' different questions and both are shown.
#'
#' \strong{Identifiability guard for d.} A cell/profile whose \eqn{d} is
#' flagged not identified by [GF_tte()] (model G(t_end) < 0.90,
#' computed per reported profile, custom profiles included) does not
#' enter contrasts on \code{d} by default: those contrasts are
#' excluded, listed in \code{$excluded} with the reason, and a warning
#' points to \eqn{P(t_{end})} as the identified alternative.
#' \code{allow_unidentified_d = TRUE} includes them, flagged, with the
#' warning retained. Letters input for \code{d} likewise excludes
#' not-identified cells by default.
#'
#' \strong{Letters.} \code{letters = TRUE} asks for Scott-Knott
#' grouping letters. At runtime the installed \pkg{ScottKnottX}
#' namespace is inspected for the public \code{SK_estimands} entry point
#' (published development version 0.4.0.9001) accepting
#' \code{theta + vcov + labels + scale + direction}. When present it is
#' called per estimand (via \code{Suggests}, graceful degradation on
#' failure) with declared direction: for time estimands (\code{e},
#' \code{mgt}, \code{t25}/\code{T50}/\code{t75} and the other time
#' quantiles) letter \code{"a"} goes to the fastest (smallest) value
#' (\code{direction = "increasing"}); for capacity and other estimands
#' \code{"a"} goes to the largest (\code{direction = "decreasing"}).
#' If \pkg{ScottKnottX} is absent or an older version without
#' \code{SK_estimands()} is installed, no letters are invented:
#' \code{$letters} is \code{NULL}, \code{$letters_status} records what
#' was checked and what is missing, and \code{$letters_input} carries
#' \code{theta} (estimands on the inference scale), \code{vcov}
#' (bootstrap covariance on that scale, same source as the contrasts),
#' \code{labels} and \code{scale} per estimand. Letters never replace
#' the intervals.
#'
#' @param x A \code{germinaFlow_tte}, \code{germinaFlow_indices}
#'   or \code{germinaFlow_vigor} object.
#' @param estimands Estimands to compare (default: all of the object).
#' @param pairs \code{"all"} (default), \code{"reference"}, or a list
#'   of \code{c(reference, comparator)} label pairs.
#' @param adjust Multiplicity adjustment: \code{"holm"} (default),
#'   \code{"bonferroni"}, \code{"BH"} or \code{"none"}.
#' @param family_scope \code{"all"} (default: one family over all
#'   estimands \eqn{\times} pairs) or \code{"per_estimand"}.
#' @param conf.level Confidence level.
#' @param boot Optional \code{germinaFlow_bootstrap} object supplying
#'   the replicate distribution (inferential contexts only).
#' @param B,seed Bootstrap size/seed when a fresh bootstrap must be
#'   drawn (indices objects, or time-to-event fits stored without
#'   replicates). For [GF_tte()] with stored replicates, \code{B} is
#'   ignored unless \code{boot} is absent and \code{B} is given, in
#'   which case a fresh bootstrap of that size replaces the stored one
#'   and the replacement is recorded.
#' @param ci_method Interval method for contrasts: \code{"t"}
#'   (default, t-inflated bootstrap SD) or \code{"percentile"}.
#' @param letters Ask for Scott-Knott grouping letters (default
#'   \code{FALSE}); see Details for the runtime check and graceful
#'   degradation.
#' @param allow_unidentified_d Include contrasts on \code{d} involving
#'   cells where \eqn{d} is not identified (default \code{FALSE}:
#'   excluded and recorded).
#'
#' @return An object of class \code{germinaFlow_compare}: list with
#'   \code{contrasts} (one row per estimand \eqn{\times} pair:
#'   estimates, scale, primary ratio/odds-ratio with interval,
#'   natural-scale difference with interval, bootstrap p-value,
#'   adjusted p-value, family size, source/context/\code{B.used},
#'   identifiability and clipping flags), \code{estimands} (per-cell
#'   estimands with intervals from the same distribution),
#'   \code{family} (declared pairs, estimands, size, adjustment,
#'   scope), \code{excluded} (contrasts removed by the
#'   identifiability guard, with reasons), \code{letters},
#'   \code{letters_status}, \code{letters_input} (per estimand:
#'   \code{theta}, \code{vcov}, \code{labels}, \code{scale},
#'   \code{source}), \code{source} (uncertainty source record) and
#'   \code{warnings}.
#'
#' @references
#' Holm, S. (1979). A simple sequentially rejective multiple test
#' procedure. \emph{Scandinavian Journal of Statistics} 6(2): 65--70.
#'
#' Onofri, A., Mesgaran, M. B. & Ritz, C. (2022). A unified framework
#' for the analysis of germination, emergence, and other time-to-event
#' data in weed science. \emph{Weed Science} 70(3): 259--271.
#' \doi{10.1017/wsc.2022.8}
#'
#' @examplesIf requireNamespace("drcte", quietly = TRUE)
#' ## ---- Example 1 (ecological / dormancy): compare germinable
#' ## fraction and speed between dormancy-breaking treatments.
#' ## Small B for speed; increase for reporting.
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
#' fit_eco <- GF_tte(gf_eco, B = 49, seed = 42)
#' cmp_eco <- GF_compare(fit_eco, estimands = c("d", "e"))
#' cmp_eco
#'
#' ## ---- Example 2 (agronomic): lots x treatment factorial in blocks,
#' ## comparing classical indices; whole-block bootstrap is drawn here.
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
#' idx_agro <- GF_indices(GF_data(agro, design = ~ block + lot * treatment),
#'                        B = 99, seed = 1)
#' cmp_agro <- GF_compare(idx_agro, estimands = c("grp", "mgt"),
#'                        B = 499, seed = 2)
#' cmp_agro$contrasts
#'
#' ## ---- Example 3 (diagnostic, known truth): A d = 0.60/median 4 vs
#' ## B d = 0.90/median 7; ask for letters and see the recorded status
#' ## (letters via ScottKnottX::SK_estimands() when installed; otherwise
#' ## the recorded status says exactly what is missing).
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
#' fit_diag <- GF_tte(gf_diag, B = 49, seed = 3)
#' cmp_diag <- GF_compare(fit_diag, estimands = c("d", "T50"),
#'                        letters = TRUE)
#' cmp_diag$letters_status
#' cmp_diag$letters_input$d$theta
#'
#' @export
GF_compare <- function(x, estimands = NULL, pairs = "all",
                       adjust = c("holm", "bonferroni", "BH", "none"),
                       family_scope = c("all", "per_estimand"),
                       conf.level = 0.95, boot = NULL, B = NULL,
                       seed = NULL, ci_method = c("t", "percentile"),
                       letters = FALSE,
                       allow_unidentified_d = FALSE) {
  adjust <- match.arg(adjust); family_scope <- match.arg(family_scope)
  ci_method <- match.arg(ci_method)
  if (!inherits(x, c("germinaFlow_tte", "germinaFlow_indices",
                     "germinaFlow_vigor")))
    stop("`x` must be a germinaFlow_tte object from GF_tte(), a ",
         "germinaFlow_indices object from GF_indices() or a ",
         "germinaFlow_vigor object from GF_vigor().", call. = FALSE)
  if (conf.level <= 0 || conf.level >= 1)
    stop("`conf.level` must be in (0, 1).", call. = FALSE)
  is_tte <- inherits(x, "germinaFlow_tte")
  source_kind <- if (is_tte) "tte"
                 else if (inherits(x, "germinaFlow_vigor")) "vigor"
                 else "indices"
  warns <- character()

  ## ---- estimand matrix, labels, guards, identifiability -------------
  if (is_tte) {
    full <- .gf_tte_estimand_matrix(x)
    labels <- rownames(full)
    ## Per-profile guard (Fase B): custom profiles have no `cell`
    ## column to match against $identifiability, so read the flag
    ## from the profile record / estimand table in profile order.
    ident_prof <- .gf_tte_identifiability_profiles(x)
    d_identified <- if (!is.null(ident_prof) &&
                        nrow(ident_prof) == length(labels))
      stats::setNames(ident_prof$d_identified, labels)
    else stats::setNames(
      x$identifiability$d_identified[match(
        labels, x$identifiability$cell)], labels)
    units <- x$data$units
    denom_cell <- vapply(labels, function(lb)
      sum(units$denominator_n[units$cell == lb]), numeric(1))
  } else if (source_kind == "vigor") {
    prep0 <- .gf_boot_prep_vigor(x, NULL)
    full <- prep0$estimate; labels <- prep0$labels
    d_identified <- stats::setNames(rep(NA, length(labels)), labels)
    denom_cell <- vapply(labels, function(lb)
      sum(x$by_unit$cell == lb), numeric(1))
  } else {
    prep0 <- .gf_boot_prep_indices(x, NULL)
    full <- prep0$estimate; labels <- prep0$labels
    d_identified <- stats::setNames(rep(NA, length(labels)), labels)
    denom_cell <- vapply(labels, function(lb)
      sum(x$by_unit$denominator_n[x$by_unit$cell == lb]), numeric(1))
  }
  if (is.null(estimands)) estimands <- colnames(full)
  bad <- setdiff(estimands, colnames(full))
  if (length(bad))
    stop("Estimand(s) not available: ", paste(bad, collapse = ", "),
         ". Available: ", paste(colnames(full), collapse = ", "),
         if (is_tte) " (P(t) only at the fitted `times`; refit GF_tte() with the wanted times)." else ".",
         call. = FALSE)
  if (length(labels) < 2L)
    stop("Comparison family is empty: only one cell/profile (",
         labels, "); at least two are needed for a contrast.",
         call. = FALSE)
  estimate <- full[, estimands, drop = FALSE]
  guards <- matrix(0.5 / pmax(denom_cell, 1), length(labels),
                   length(estimands), dimnames = list(labels, estimands))
  guards[!is.finite(guards)] <- 1e-3

  ## ---- pairs ----------------------------------------------------------
  pair_list <- .gf_compare_pairs(pairs, labels)
  if (!length(pair_list))
    stop("Comparison family is empty: `pairs` declares no pair.",
         call. = FALSE)

  ## ---- bootstrap distribution (single declared source) ----------------
  boot_rec <- .gf_compare_boot(x, boot, B, seed, estimands, labels,
                               source_kind)
  reps <- boot_rec$replicates   # B x (labels x estimands), estimand-major
  warns <- c(warns, boot_rec$warnings)
  ## Centralised few-blocks warning: a fresh bootstrap already issued
  ## and recorded it; stored/supplied distributions get it here.
  if (identical(boot_rec$context, "blocks") &&
      !isTRUE(boot_rec$fresh)) {
    units_fb <- if (!is.null(x$data)) x$data$units else x$by_unit
    w_fb <- .gf_few_blocks_warning(
      .gf_n_blocks(units_fb, x$design$block))
    if (!is.null(w_fb)) warns <- c(warns, w_fb)
  }
  df_t <- .gf_boot_df(x, boot_rec$context)

  ## ---- contrasts --------------------------------------------------------
  alpha <- 1 - conf.level
  n_family_planned <- length(estimands) * length(pair_list)
  ci_level <- if (adjust == "bonferroni")
    1 - alpha / max(n_family_planned, 1L) else conf.level
  ci_alpha <- 1 - ci_level
  rows <- list(); excluded <- list()
  for (ei in seq_along(estimands)) {
    nm <- estimands[ei]
    scale <- .gf_estimand_scale(nm, source_kind)
    for (pr in pair_list) {
      ref <- pr[1]; comp <- pr[2]
      ri <- match(ref, labels); ci <- match(comp, labels)
      if (is_tte && nm == "d" && !allow_unidentified_d &&
          (isFALSE(d_identified[[ref]]) || isFALSE(d_identified[[comp]]))) {
        excluded[[length(excluded) + 1L]] <- data.frame(
          estimand = nm, reference = ref, comparator = comp,
          reason = sprintf(
            "d not identified in cell(s) %s (model G(t_end) < 0.90); compare P(t_end = %g) instead or set allow_unidentified_d = TRUE",
            paste(c(ref, comp)[c(isFALSE(d_identified[[ref]]),
                                 isFALSE(d_identified[[comp]]))],
                  collapse = ", "), x$last_time),
          stringsAsFactors = FALSE)
        next
      }
      col_r <- (ei - 1L) * length(labels) + ri
      col_c <- (ei - 1L) * length(labels) + ci
      v_r <- reps[, col_r]; v_c <- reps[, col_c]
      ok <- is.finite(v_r) & is.finite(v_c)
      v_r <- v_r[ok]; v_c <- v_c[ok]
      est_r <- estimate[ri, ei]; est_c <- estimate[ci, ei]
      z_r <- .gf_transform(v_r, nm, source_kind, guards[ri, ei])
      z_c <- .gf_transform(v_c, nm, source_kind, guards[ci, ei])
      delta <- z_c - z_r
      delta_hat <- .gf_transform(est_c, nm, source_kind, guards[ci, ei]) -
        .gf_transform(est_r, nm, source_kind, guards[ri, ei])
      diff_reps <- v_c - v_r
      if (length(delta) < 20L || !is.finite(est_r) || !is.finite(est_c)) {
        rows[[length(rows) + 1L]] <- data.frame(
          estimand = nm, reference = ref, comparator = comp,
          contrast = paste(comp, "vs", ref),
          estimate_reference = est_r, estimate_comparator = est_c,
          scale = scale,
          primary_type = switch(scale, logit = "odds_ratio",
                                log = "ratio", identity = "difference"),
          primary = NA_real_, primary_ci_lower = NA_real_,
          primary_ci_upper = NA_real_, difference = est_c - est_r,
          difference_ci_lower = NA_real_, difference_ci_upper = NA_real_,
          ci_level = ci_level,
          ci_type = "not estimable (estimand undefined or too few replicates)",
          df = df_t,
          p_value = NA_real_, p_adjusted = NA_real_, adjust = adjust,
          family_scope = family_scope, family_size = NA_integer_,
          B.used = length(delta),
          B.failed = nrow(reps) - length(delta),
          source = boot_rec$source,
          context = boot_rec$context,
          d_identified_reference = if (nm == "d") d_identified[[ref]] else NA,
          d_identified_comparator = if (nm == "d") d_identified[[comp]] else NA,
          n_clipped = 0L, guard_reference = guards[ri, ei],
          guard_comparator = guards[ci, ei], stringsAsFactors = FALSE)
        next
      }
      if (is.finite(sd(delta)) && sd(delta) == 0)
        warns <- c(warns, sprintf(
          "Degenerate bootstrap contrast for %s (%s vs %s): bootstrap SD is zero, so the interval has zero width and the bootstrap p-value is not a reliable measure of evidence. This happens when the resampled experimental units give the same estimand in every replicate (for example identical unit-level vigor indices within both cells).",
          nm, comp, ref))
      if (ci_method == "t") {
        crit <- if (is.finite(df_t)) qt(1 - ci_alpha / 2, df_t)
                else qnorm(1 - ci_alpha / 2)
        qs <- delta_hat + c(-1, 1) * crit * sd(delta)
        qd <- (est_c - est_r) + c(-1, 1) * crit * sd(diff_reps)
      } else {
        qs <- quantile(delta, probs = c(ci_alpha / 2, 1 - ci_alpha / 2),
                       names = FALSE, type = 7)
        qd <- quantile(diff_reps, probs = c(ci_alpha / 2, 1 - ci_alpha / 2),
                       names = FALSE, type = 7)
      }
      primary <- switch(scale, logit = exp(delta_hat), log = exp(delta_hat),
                        identity = delta_hat)
      primary_lo <- switch(scale, logit = exp(qs[1]), log = exp(qs[1]),
                           identity = qs[1])
      primary_hi <- switch(scale, logit = exp(qs[2]), log = exp(qs[2]),
                           identity = qs[2])
      p_raw <- min(1, 2 * (min(sum(delta <= 0), sum(delta >= 0)) + 1) /
                     (length(delta) + 1))
      rows[[length(rows) + 1L]] <- data.frame(
        estimand = nm, reference = ref, comparator = comp,
        contrast = paste(comp, "vs", ref),
        estimate_reference = est_r, estimate_comparator = est_c,
        scale = scale,
        primary_type = switch(scale, logit = "odds_ratio",
                              log = "ratio", identity = "difference"),
        primary = primary, primary_ci_lower = primary_lo,
        primary_ci_upper = primary_hi,
        difference = est_c - est_r, difference_ci_lower = qd[1],
        difference_ci_upper = qd[2],
        ci_level = ci_level,
        ci_type = paste0(if (adjust == "bonferroni")
                           "simultaneous (Bonferroni) " else
                           "nominal per-contrast ",
                         if (ci_method == "t")
                           sprintf("t interval (df = %s)",
                                   format(df_t)) else "percentile"),
        df = df_t,
        p_value = p_raw, p_adjusted = NA_real_,
        adjust = adjust, family_scope = family_scope,
        family_size = NA_integer_,
        B.used = length(delta),
        B.failed = nrow(reps) - length(delta),
        source = boot_rec$source, context = boot_rec$context,
        d_identified_reference = if (nm == "d") d_identified[[ref]] else NA,
        d_identified_comparator = if (nm == "d") d_identified[[comp]] else NA,
        n_clipped = .gf_n_clipped(v_r, nm, source_kind, guards[ri, ei]) +
          .gf_n_clipped(v_c, nm, source_kind, guards[ci, ei]),
        guard_reference = guards[ri, ei], guard_comparator = guards[ci, ei],
        stringsAsFactors = FALSE)
    }
  }
  if (!length(rows))
    stop("Comparison family is empty after the identifiability guard: ",
         "every declared contrast was excluded (see the d guard in ",
         "?GF_compare). Compare P(t_end) or set ",
         "allow_unidentified_d = TRUE.", call. = FALSE)
  contrasts <- do.call(rbind, rows); rownames(contrasts) <- NULL
  excluded_df <- if (length(excluded)) {
    e <- do.call(rbind, excluded); rownames(e) <- NULL; e
  } else data.frame(estimand = character(), reference = character(),
                    comparator = character(), reason = character(),
                    stringsAsFactors = FALSE)
  if (nrow(excluded_df))
    warns <- c(warns, sprintf(
      "%d contrast(s) on d excluded by the identifiability guard (d not identified, model G(t_end) < 0.90); compare P(t_end) instead. See $excluded.",
      nrow(excluded_df)))
  if (is_tte && allow_unidentified_d && "d" %in% estimands &&
      any(!d_identified[labels], na.rm = TRUE))
    warns <- c(warns, paste0(
      "Contrasts on d include cell(s) where d is not identified ",
      "(allow_unidentified_d = TRUE); interpret as capacity/speed ",
      "confounded and prefer P(t_end)."))

  ## ---- multiplicity ------------------------------------------------------
  adjust_p <- function(p) {
    out <- rep(NA_real_, length(p)); ok <- is.finite(p)
    if (any(ok)) out[ok] <- if (adjust == "none") p[ok] else
      stats::p.adjust(p[ok], method = if (adjust == "BH") "BH" else adjust,
                      n = length(p))
    out
  }
  if (family_scope == "all") {
    contrasts$family_size <- nrow(contrasts)
    contrasts$p_adjusted <- adjust_p(contrasts$p_value)
  } else {
    for (nm in unique(contrasts$estimand)) {
      idx <- contrasts$estimand == nm
      contrasts$family_size[idx] <- sum(idx)
      contrasts$p_adjusted[idx] <- adjust_p(contrasts$p_value[idx])
    }
  }

  ## ---- per-cell estimands from the same distribution ---------------------
  est_rows <- list()
  for (ei in seq_along(estimands)) {
    nm <- estimands[ei]
    for (pi in seq_along(labels)) {
      v <- reps[, (ei - 1L) * length(labels) + pi]
      v <- v[is.finite(v)]
      z <- .gf_transform(v, nm, source_kind, guards[pi, ei])
      qs <- if (length(z) < 20L) c(NA_real_, NA_real_)
        else if (ci_method == "t") {
          crit <- if (is.finite(df_t)) qt(1 - alpha / 2, df_t)
                  else qnorm(1 - alpha / 2)
          .gf_transform(estimate[pi, ei], nm, source_kind,
                        guards[pi, ei]) + c(-1, 1) * crit * sd(z)
        } else quantile(z, probs = c(alpha / 2, 1 - alpha / 2),
                        names = FALSE, type = 7)
      est_rows[[length(est_rows) + 1L]] <- data.frame(
        label = labels[pi], estimand = nm,
        estimate = estimate[pi, ei],
        ci_lower = .gf_inverse_transform(qs[1], nm, source_kind),
        ci_upper = .gf_inverse_transform(qs[2], nm, source_kind),
        scale = .gf_estimand_scale(nm, source_kind),
        B.used = length(v), B.failed = nrow(reps) - length(v),
        source = boot_rec$source,
        context = boot_rec$context,
        d_identified = if (nm == "d") d_identified[[labels[pi]]] else NA,
        stringsAsFactors = FALSE)
    }
  }
  estimands_df <- do.call(rbind, est_rows); rownames(estimands_df) <- NULL

  ## ---- letters input + runtime check --------------------------------------
  letters_input <- .gf_letters_input(estimate, reps, labels, estimands,
                                     guards, source_kind, d_identified,
                                     allow_unidentified_d, boot_rec)
  letters_res <- .gf_letters_attempt(letters, letters_input)
  warns <- c(warns, letters_res$warnings)

  for (w in warns) warning(w, call. = FALSE)
  structure(
    list(contrasts = contrasts, estimands = estimands_df,
         family = list(pairs = pair_list, estimands = estimands,
                       n_pairs = length(pair_list),
                       n_contrasts = nrow(contrasts),
                       n_excluded = nrow(excluded_df),
                       adjust = adjust, family_scope = family_scope,
                       conf.level = conf.level, ci_level = ci_level),
         excluded = excluded_df,
         letters = letters_res$letters,
         letters_status = letters_res$status,
         letters_input = letters_input,
         source = boot_rec$record, warnings = warns, call = match.call()),
    class = "germinaFlow_compare")
}

#' @export
print.germinaFlow_compare <- function(x, ...) {
  cat("germinaFlow comparison (family:", x$family$n_contrasts,
      "contrast(s),", x$family$n_pairs, "pair(s) x",
      length(x$family$estimands), "estimand(s); adjust:",
      x$family$adjust, "/", x$family$family_scope, ")\n")
  cat("  uncertainty source:", x$source$description, "\n")
  show <- x$contrasts[, c("estimand", "contrast", "primary_type",
                          "primary", "primary_ci_lower",
                          "primary_ci_upper", "difference",
                          "p_value", "p_adjusted")]
  print(show, row.names = FALSE)
  if (x$family$n_excluded)
    cat(" ", x$family$n_excluded,
        "contrast(s) excluded by the d identifiability guard (see $excluded)\n")
  cat("  letters:", x$letters_status$summary, "\n")
  if (length(x$warnings)) {
    cat("  warnings:\n")
    for (w in x$warnings) cat("    -", w, "\n")
  }
  invisible(x)
}

## ---- internal -------------------------------------------------------------

.gf_compare_pairs <- function(pairs, labels) {
  if (is.character(pairs) && length(pairs) == 1L) {
    if (pairs == "all") {
      cb <- utils::combn(labels, 2L, simplify = FALSE)
      return(lapply(cb, function(p) c(p[1], p[2])))
    }
    if (pairs == "reference")
      return(lapply(labels[-1], function(lb) c(labels[1], lb)))
    stop("`pairs` must be \"all\", \"reference\", or a list of ",
         "c(reference, comparator) pairs.", call. = FALSE)
  }
  if (is.list(pairs)) {
    for (p in pairs) {
      if (!is.character(p) || length(p) != 2L)
        stop("Each element of `pairs` must be c(reference, comparator).",
             call. = FALSE)
      bad <- setdiff(p, labels)
      if (length(bad))
        stop("Pair label(s) not in this object: ",
             paste(bad, collapse = ", "), ". Labels: ",
             paste(labels, collapse = ", "), ".", call. = FALSE)
      if (p[1] == p[2])
        stop("A pair cannot compare a cell with itself: ", p[1], ".",
             call. = FALSE)
    }
    return(pairs)
  }
  stop("`pairs` must be \"all\", \"reference\", or a list of pairs.",
       call. = FALSE)
}

.gf_compare_boot <- function(x, boot, B, seed, estimands, labels,
                             source_kind) {
  warns <- character()
  if (!is.null(boot)) {
    if (!inherits(boot, "germinaFlow_bootstrap"))
      stop("`boot` must be a germinaFlow_bootstrap object from ",
           "GF_bootstrap().", call. = FALSE)
    if (!isTRUE(boot$inferential))
      stop("`boot` context \"", boot$context, "\" is not inferential ",
           "(diagnostic/null distribution) and cannot supply contrast ",
           "intervals; use context \"units\", \"blocks\", \"strata\" or ",
           "\"parametric\".", call. = FALSE)
    if (!identical(boot$labels, labels))
      stop("`boot` labels (", paste(boot$labels, collapse = ", "),
           ") do not match this object's labels (",
           paste(labels, collapse = ", "), ").", call. = FALSE)
    bad <- setdiff(estimands, boot$estimands)
    if (length(bad))
      stop("`boot` does not contain estimand(s): ",
           paste(bad, collapse = ", "), ".", call. = FALSE)
    cols <- unlist(lapply(match(estimands, boot$estimands), function(ei)
      (ei - 1L) * length(labels) + seq_along(labels)))
    reps <- boot$replicates[, cols, drop = FALSE]
    return(list(replicates = reps, fresh = FALSE,
                source = paste0("GF_bootstrap context=", boot$context),
                context = boot$context, warnings = warns,
                record = list(
                  description = sprintf(
                    "GF_bootstrap() object, context %s, B = %d, B.used = %d, B.failed = %d, seed = %s",
                    boot$context, boot$B, boot$B.used, boot$B.failed,
                    if (is.null(boot$seed)) "NULL" else boot$seed),
                  context = boot$context, B = boot$B,
                  B.used = boot$B.used, B.failed = boot$B.failed,
                  seed = boot$seed)))
  }
  if (source_kind == "tte" && is.null(B) &&
      !is.null(x$boot$estimands) && x$boot$B.used >= 20L) {
    all_names <- colnames(.gf_tte_estimand_matrix(x))
    cols <- unlist(lapply(match(estimands, all_names), function(ei)
      (ei - 1L) * length(labels) + seq_along(labels)))
    reps <- x$boot$estimands[, cols, drop = FALSE]
    return(list(replicates = reps, fresh = FALSE,
                source = paste0("GF_tte stored bootstrap, context=",
                                x$boot$context),
                context = x$boot$context, warnings = warns,
                record = list(
                  description = sprintf(
                    "bootstrap stored in GF_tte() fit, context %s, B = %d, B.used = %d, B.failed = %d, seed = %s",
                    x$boot$context, x$boot$B, x$boot$B.used,
                    x$boot$B.failed,
                    if (is.null(x$boot$seed)) "NULL" else x$boot$seed),
                  context = x$boot$context, B = x$boot$B,
                  B.used = x$boot$B.used, B.failed = x$boot$B.failed,
                  seed = x$boot$seed)))
  }
  ## fresh bootstrap
  B_use <- if (is.null(B)) 999L else B
  if (source_kind == "tte" && !is.null(x$boot$estimands) &&
      x$boot$B.used >= 20L)
    warns <- c(warns, sprintf(
      "B = %d given: drawing a fresh bootstrap instead of using the %d replicates stored in the GF_tte() fit (replacement recorded in $source).",
      B_use, x$boot$B.used))
  if (source_kind == "tte" && (is.null(x$boot$estimands) ||
                               x$boot$B.used < 20L))
    warns <- c(warns, paste0(
      "GF_tte() fit stores no usable bootstrap replicates; drawing a ",
      "fresh unit/block bootstrap for the contrasts."))
  ## GF_bootstrap() records its warnings in the object and they are
  ## re-issued once, below, as part of this object's warnings --
  ## muffle the inner emission so each warning is heard once.
  fresh <- suppressWarnings(
    GF_bootstrap(x, context = "auto", B = B_use, seed = seed,
                 estimands = estimands))
  list(replicates = fresh$replicates, fresh = TRUE,
       source = paste0("GF_bootstrap drawn by GF_compare, context=",
                       fresh$context),
       context = fresh$context, warnings = c(warns, fresh$warnings),
       record = list(
         description = sprintf(
           "fresh GF_bootstrap() drawn by GF_compare(), context %s, B = %d, B.used = %d, B.failed = %d, seed = %s",
           fresh$context, fresh$B, fresh$B.used, fresh$B.failed,
           if (is.null(fresh$seed)) "NULL" else fresh$seed),
         context = fresh$context, B = fresh$B, B.used = fresh$B.used,
         B.failed = fresh$B.failed, seed = fresh$seed))
}

.gf_letters_input <- function(estimate, reps, labels, estimands, guards,
                              source_kind, d_identified,
                              allow_unidentified_d, boot_rec) {
  out <- list()
  for (ei in seq_along(estimands)) {
    nm <- estimands[ei]
    keep <- rep(TRUE, length(labels))
    if (nm == "d" && !allow_unidentified_d)
      keep <- !vapply(labels, function(lb) isFALSE(d_identified[[lb]]),
                      logical(1))
    idx <- which(keep)
    theta <- vapply(idx, function(pi)
      .gf_transform(estimate[pi, ei], nm, source_kind, guards[pi, ei]),
      numeric(1))
    names(theta) <- labels[idx]
    z <- matrix(NA_real_, nrow(reps), length(idx))
    for (j in seq_along(idx)) {
      pi <- idx[j]
      z[, j] <- .gf_transform(reps[, (ei - 1L) * length(labels) + pi],
                              nm, source_kind, guards[pi, ei])
    }
    vcov_mat <- if (length(idx)) {
      m <- stats::cov(z, use = "pairwise.complete.obs")
      dimnames(m) <- list(labels[idx], labels[idx]); m
    } else matrix(numeric(), 0L, 0L)
    out[[nm]] <- list(theta = theta, vcov = vcov_mat,
                      labels = labels[idx],
                      scale = .gf_estimand_scale(nm, source_kind),
                      source = boot_rec$source,
                      excluded_labels = labels[!keep])
  }
  out
}

.gf_letters_attempt <- function(letters, letters_input) {
  installed <- requireNamespace("ScottKnottX", quietly = TRUE)
  version <- if (installed)
    as.character(utils::packageVersion("ScottKnottX")) else NA_character_
  exports <- if (installed) getNamespaceExports("ScottKnottX")
             else character()
  has_entry <- "SK_estimands" %in% exports
  status <- list(
    requested = isTRUE(letters),
    scottknottx_installed = installed,
    scottknottx_version = version,
    sk_estimands_exported = has_entry,
    summary = "", detail = "")
  if (!isTRUE(letters)) {
    status$summary <- paste0(
      "not requested; theta/vcov/labels/scale per estimand are in ",
      "$letters_input")
    status$detail <- paste0(
      "ScottKnottX ", if (installed) version else "not installed",
      "; SK_estimands exported: ", has_entry, ".")
    return(list(letters = NULL, status = status, warnings = character()))
  }
  if (!installed || !has_entry) {
    status$summary <- paste0(
      "not available: ScottKnottX ",
      if (installed) paste0(version, " does not export SK_estimands()")
      else "is not installed",
      "; estimands + intervals returned, theta/vcov ready in $letters_input")
    status$detail <- paste0(
      "Grouping letters use the public estimands-plus-covariance entry ",
      "point ScottKnottX::SK_estimands(theta, vcov, labels, scale, ",
      "direction), published in ScottKnottX development version ",
      "0.4.0.9001. It is not available in the installed ScottKnottX ",
      "(checked at runtime: ",
      if (installed) paste0("version ", version, ", exports: ",
                            paste(sort(exports), collapse = ", "))
      else "package absent",
      "), and germinaFlow does not reimplement Scott-Knott. Install ",
      "ScottKnottX >= 0.4.0.9001 for letters; until then report the ",
      "estimands, contrasts and intervals; ",
      "$letters_input carries theta/vcov/labels/scale per estimand ",
      "from the same bootstrap distribution as the contrasts.")
    return(list(letters = NULL, status = status,
                warnings = paste0("letters = TRUE but ", status$summary, ".")))
  }
  ## Entry point exists: use it via Suggests, degrade gracefully.
  fn <- getExportedValue("ScottKnottX", "SK_estimands")
  res <- list(); warns <- character()
  for (nm in names(letters_input)) {
    li <- letters_input[[nm]]
    ## Time estimands: smaller is faster, so letter "a" must go to the
    ## smallest theta (direction = "increasing"); capacity/speed indices
    ## keep "a" on the largest. Older ScottKnottX without `direction`
    ## is called without it (letters then order decreasing theta).
    time_like <- nm %in% c("e", "mgt", "t10", "t25", "t50", "t75", "t90",
                           "t50_of_denominator", "T10", "T25", "T50",
                           "T75", "T90")
    args <- list(theta = li$theta, vcov = li$vcov, labels = li$labels,
                 scale = li$scale)
    if ("direction" %in% names(formals(fn)))
      args$direction <- if (time_like) "increasing" else "decreasing"
    res[[nm]] <- tryCatch(
      do.call(fn, args),
      error = function(e) {
        warns <<- c(warns, sprintf(
          "SK_estimands() failed for estimand %s (%s); letters omitted for it.",
          nm, conditionMessage(e)))
        NULL
      })
  }
  status$summary <- sprintf("computed via ScottKnottX %s SK_estimands()",
                            version)
  status$detail <- paste0(
    "Letters per estimand in $letters via SK_estimands() with declared ",
    "direction (time estimands: 'a' = fastest; others: 'a' = largest); ",
    "intervals remain authoritative.")
  list(letters = res, status = status, warnings = warns)
}
