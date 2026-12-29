#' Time-to-event model for germination with a never-germinating fraction
#'
#' Fits an interval-censored time-to-event model with a
#' never-germinating ("cure") fraction, orchestrating the validated
#' engine \code{drcte::drmte()} (Onofri, Mesgaran & Ritz 2022) through a
#' single internal adapter. The declared experimental design is carried
#' through: estimands are reported per design cell (or per declared
#' covariate profile), uncertainty is quantified by bootstrap resampling
#' of experimental units (whole blocks in a blocked design), and the
#' identifiability of the germinable fraction is checked against the
#' pre-flight plateau diagnostic before any point estimate of \eqn{d}
#' is presented.
#'
#' @details
#' \strong{Model.} For inspection interval \eqn{(t_i, t_{i+1}]} the
#' likelihood contribution is \eqn{F(t_{i+1}) - F(t_i)} and for seeds
#' not germinated by the end \eqn{1 - F(t_{end})}, with
#' \eqn{F(t) = d \, G(t; b, e)}: \eqn{d} is the germinable fraction
#' (relative to the declared denominator, see [GF_data()]; \eqn{1-d}
#' never germinates), \eqn{e} is the median germination time of the
#' germinable fraction (the model T50; for the Weibull, whose \eqn{e}
#' is a scale with \eqn{F(e) = 0.632 d}, T50 is computed as
#' \eqn{e (\log 2)^{1/b}}), and \eqn{b > 0} is a slope/uniformity
#' parameter (larger = more synchronous). Distributions:
#' \code{"loglogistic"} (default, \eqn{G = 1/(1+\exp(-b(\log t-\log e)))}),
#' \code{"lognormal"} (\eqn{G = \Phi(b(\log t-\log e))}) and
#' \code{"weibull"} (\eqn{G = 1-\exp(-\exp(b(\log t-\log e)))}, via
#' \pkg{drc}'s \code{W2.3}, a dependency of \pkg{drcte}).
#' \eqn{d} is bounded above by \code{upper_d} (default 1) and
#' \eqn{b, d, e \ge 0} in cell models.
#'
#' \strong{Which parameters vary.} \code{params_by} declares which of
#' \code{"b"}, \code{"d"}, \code{"e"} vary by design cell; the default
#' \code{c("d", "e")} (capacity and speed by cell, common uniformity)
#' is a declared, testable choice: \code{select = "lrt"} instead fits
#' the nested candidates (full, \code{d+e}, \code{d}, \code{e}, none)
#' and selects the smallest not rejected against the full model by a
#' likelihood-ratio test at level \code{alpha}, recording the table.
#' For factorial/block/dose structure beyond cells,
#' \code{param_formulas} gives a named list of one-sided formulas for
#' \code{b}/\code{d}/\code{e} over unit-level variables (treatment
#' factors, block, \code{cell}, numeric covariates such as dose).
#' Verified by spike against known truth: the linear predictor acts on
#' the \strong{identity scale} for all three parameters (no logit/log
#' link), so a predicted \eqn{d} outside \eqn{[0,1]} or \eqn{e \le 0}
#' at an extrapolated profile is flagged, not hidden. Estimands are
#' then reported for \code{profiles} (default: the design cells, or
#' the unique covariate combinations when formulas use covariates).
#'
#' \strong{Blocks.} \code{block_effect = "auto"} (default) puts block
#' as a fixed additive effect on \eqn{e} when the design has enough
#' units (\code{n_units >= n_cells + n_blocks + 2}), and otherwise
#' stratifies the bootstrap by block; the decision is recorded.
#' \code{"fixed_e"}/\code{"fixed_d_e"} force fixed block effects
#' (estimands averaged over block levels), \code{"stratify"} keeps
#' block out of the model but resamples whole blocks, \code{"none"}
#' ignores block. Note a verified \pkg{drcte} trap: a \code{pmodels}
#' formula with more columns than \code{curveid} levels is silently
#' replaced by the saturated \code{curveid} model; the adapter avoids
#' it (formula models use \code{curveid = unit_id}) and checks the
#' number of coefficients against the declared model.
#'
#' \strong{Uncertainty.} Primary: t-inflated bootstrap resampling
#' \emph{experimental units} -- within design cell in a CRD, whole
#' blocks in a blocked design (preserving the pairing; override with
#' \code{bootstrap_context}; fewer than 8 blocks issues the
#' centralised few-blocks warning, recorded in \code{$warnings}).
#' \code{ci_method = "t"} is the default (t-inflated bootstrap SD);
#' \code{ci_method = "percentile"} remains available as a documented
#' opt-in, deprecated as a default because it undercovers at small
#' replication (see NEWS). The t-inflated interval gives the
#' t-inflated bootstrap-SD interval (estimate \eqn{\pm t_{df}}
#' \eqn{\times} bootstrap SD on the inference scale -- logit for
#' \eqn{d}/\eqn{P(t)}, log for \eqn{e}/\eqn{b}/quantiles -- with
#' \eqn{df} from the resampling entities, as in [GF_bootstrap()]).
#' The percentile default was deprecated and switched to \code{"t"}
#' after the coverage simulation in the NEWS.
#' \code{B}, \code{seed}, \code{B.used} and
#' \code{B.failed} are recorded; the caller's RNG state is restored.
#' A bootstrap refit whose first attempt (started at the fitted
#' coefficients) fails or gives non-finite coefficients/estimands is
#' retried from the engine default start and from deterministic
#' perturbed starts; among the viable retries the highest
#' log-likelihood is kept, and the attempts are counted in
#' \code{$boot$retry_count}/\code{$boot$retry_resamples}. Retries
#' only trigger on failure/non-finiteness: a successful first refit
#' is not compared against other starts, so this is failure
#' recovery, not a global-optimum search.
#' Cluster-robust sandwich standard errors from the engine are
#' reported \emph{only} for the saturated cell model (all of b, d, e
#' by cell), the one case verified clean: with restricted
#' \code{pmodels} the engine's \code{summary(units =)} is known to
#' return absurd standard errors or fail, so requesting
#' \code{sandwich = "yes"} there warns and returns \code{NA} instead
#' of wrong numbers. With few units per cell both are fragile; the
#' pre-flight flags say so.
#'
#' \strong{Identifiability of d.} Per cell, \eqn{d} is flagged
#' identified when the fitted model predicts that at least 90\% of the
#' germinable fraction has expressed itself by the end of the assay
#' (\eqn{G(t_{end}) = P(t_{end})/d \ge 0.90}, recorded as
#' \code{model_G_at_end} in \code{$identifiability}, together with the
#' observed plateau share, tail-event fractions and the predicted
#' still-to-germinate remainder). This criterion was calibrated by the
#' Phase 4 coverage simulation (2,092 cell-replicates with known
#' truth): the earlier observed-plateau rule (at least 80\% of units
#' with no events in the last two inspections and none at the last)
#' identified only 15.8\% of cells and did not discriminate estimation
#' error (mean \eqn{|\hat d - d|} 0.025 identified vs 0.027 flagged),
#' while \eqn{G(t_{end}) \ge 0.90} identified 90.9\% with mean error
#' 0.024 vs 0.051 in flagged cells and
#' \eqn{P(|\hat d - d| > 0.05)} of 0.11 vs 0.45. The observed-plateau
#' rule is retained in the table as \code{d_identified_old} and in
#' [GF_preflight()] as a descriptive diagnostic (it is never used as
#' a silent fallback: \code{G(t_{end})} is computed per reported
#' profile from the fitted \eqn{(b, e)}, including custom
#' \code{param_formulas} profiles without a \code{cell} column, and
#' is \code{NA} -- flagged as such -- only when it cannot be
#' computed). The continuous \code{model_G_at_end} and
#' \code{model_remaining} (= \eqn{d - P(t_{end})}) are reported per
#' profile in \code{$identifiability_profiles}, in the estimand
#' table and in [GF_table()], with a declared borderline zone
#' \eqn{0.85 \le G(t_{end}) < 0.90}. Quantile estimands beyond the
#' expressed fraction are flagged \code{extrapolated} (\code{T90}
#' when \eqn{G(t_{end}) < 0.90}, \code{T75} below 0.75,
#' \code{T50}/\eqn{e} below 0.50, and analogously \code{T25}/
#' \code{T10}).
#'
#' Read the guard for what it is: a \strong{population filter}, not a
#' per-assay certificate. It is computed from the fitted model
#' itself (\eqn{G(t_{end})} depends only on \eqn{(b, e)}), so it
#' cannot detect a false plateau from a misspecified tail; when
#' \eqn{d} is the headline estimand, cross-check with
#' [GF_tte_diag()] (Turnbull) and/or sensitivity across
#' distributions. Near the threshold, crossing it by noise selects
#' underestimates of \eqn{d} (in the Fase B identifiability
#' simulation, cells approved at true \eqn{G = 0.85} were biased low
#' and erred more than the flagged ones), so a just-identified
#' \eqn{d} should be read next to \eqn{P(t_{end})}, never alone.
#' When \eqn{d} is not identified a warning is issued, the estimand
#' table marks \code{d} accordingly, and \eqn{P(t_{end})} is the
#' estimand to report: it is identified and precise even in a short
#' assay, but it is \strong{germination by day \eqn{t_{end}}}, not
#' capacity -- it mixes capacity with speed by construction, depends
#' on the assay duration (not comparable across assays with
#' different \eqn{t_{end}}), and its percentile interval also
#' undercovers with few units (prefer the t-inflated interval for it
#' too). For planning duration, the time to express 90\% of the
#' germinable fraction is \eqn{t_{90} = e \, 9^{1/b}} for the
#' log-logistic (analogues in the other distributions): with
#' \eqn{b \approx 1.5} that is more than \eqn{4\times} the T50, so
#' declare target duration in multiples of \eqn{e} given the
#' expected \eqn{b}, not in absolute days. Bootstrap intervals are
#' never cosmetically truncated.
#'
#' \strong{Removals.} \code{removals} declares what removed seeds mean
#' (spike-validated by simulation): \code{"censor"} (default,
#' non-informative removal) right-censors them at the removal
#' inspection; \code{"nongerminated"} counts known-dead removals as
#' never germinating (relative to seeds sown); \code{"exclude"} drops
#' them. No choice is right for both meanings, so it is declared and
#' recorded.
#'
#' \strong{Estimands} per profile: \code{d}, \code{e}, \code{b},
#' \code{T10}/\code{T25}/\code{T50}/\code{T75}/\code{T90}
#' (quantiles of the germinable fraction -- that fraction is the
#' declared basis, quartiles \code{T25}/\code{T75} included -- so
#' T50 is the model median above, not the engine's
#' absolute quantile, which is undefined when the probability exceeds
#' \eqn{d}), and \code{P(t)} at \code{times} (default: the last
#' inspection), the absolute probability of having germinated by
#' \eqn{t}. The engine fit, coefficients, model and sandwich
#' covariance matrices and bootstrap replicates are stored for later
#' comparison functions.
#'
#' @param x A \code{germinaFlow_data} object from [GF_data()].
#' @param dist Event-time distribution: \code{"loglogistic"} (default),
#'   \code{"lognormal"} or \code{"weibull"}.
#' @param params_by Parameters varying by design cell: subset of
#'   \code{c("b", "d", "e")} (default \code{c("d", "e")}).
#' @param select \code{"none"} (default, use \code{params_by}) or
#'   \code{"lrt"} (likelihood-ratio selection among nested candidates;
#'   cell models without fixed block effects only).
#' @param alpha Level for \code{select = "lrt"}.
#' @param param_formulas Optional named list of one-sided formulas for
#'   \code{b}, \code{d} and/or \code{e} over unit-level variables.
#' @param profiles Optional data frame of covariate profiles for
#'   estimands.
#' @param block_effect Block handling: \code{"auto"} (default),
#'   \code{"fixed_e"}, \code{"fixed_d_e"}, \code{"stratify"} or
#'   \code{"none"}.
#' @param removals Meaning of removed seeds: \code{"censor"} (default),
#'   \code{"nongerminated"} or \code{"exclude"}.
#' @param times Times for absolute \eqn{P(t)} estimands (default: last
#'   inspection).
#' @param B Bootstrap resamples (default 499; \code{0} suppresses).
#' @param seed Optional bootstrap seed; recorded, RNG state restored.
#' @param conf.level Confidence level for bootstrap intervals.
#' @param bootstrap_context \code{"auto"} (default: whole blocks when
#'   blocked, units within cell otherwise), \code{"units"} or
#'   \code{"blocks"}.
#' @param sandwich \code{"auto"} (default: sandwich SEs only in the
#'   verified-clean saturated cell model), \code{"yes"} or \code{"no"}.
#' @param upper_d Upper bound for \eqn{d} in cell models (default 1).
#' @param ci_method Bootstrap interval method: \code{"t"} (default,
#'   t-inflated bootstrap SD) or \code{"percentile"} (documented
#'   opt-in; deprecated as default, undercovers at small replication,
#'   on the inference scale as in [GF_bootstrap()]).
#'
#' @return An object of class \code{germinaFlow_tte}: list with
#'   \code{estimands} (long table with estimate, bootstrap interval,
#'   bootstrap and sandwich SEs, identifiability flag),
#'   \code{params} (b/d/e per profile), \code{coef},
#'   \code{vcov_model}, \code{vcov_sandwich} (or \code{NULL} with
#'   \code{sandwich_note}), \code{boot} (B/seed/context/B.used/
#'   B.failed and replicate coefficients and estimands), \code{fit}
#'   (engine object), \code{data}, \code{adapter_data},
#'   \code{preflight}, \code{identifiability} (per design cell),
#'   \code{identifiability_profiles} (per reported profile:
#'   \code{model_G_at_end}, \code{model_remaining},
#'   \code{d_identified}, \code{borderline}), \code{ci_method},
#'   \code{lrt} (or
#'   \code{NULL}), declared choices and \code{warnings}. The
#'   estimand table also carries \code{model_G_at_end}/
#'   \code{model_remaining}/\code{extrapolated}/\code{ci_method}
#'   columns, and \code{$boot} the multi-start
#'   \code{retry_count}/\code{retry_resamples}.
#'
#' @references
#' Onofri, A., Mesgaran, M. B. & Ritz, C. (2022). A unified framework
#' for the analysis of germination, emergence, and other time-to-event
#' data in weed science. \emph{Weed Science} 70(3): 259--271.
#' \doi{10.1017/wsc.2022.8}
#'
#' Onofri, A., Gresta, F. & Tei, F. (2010). A new method for the
#' analysis of germination and emergence data of weed species.
#' \emph{Weed Research} 50(3): 187--198.
#' \doi{10.1111/j.1365-3180.2010.00776.x}
#'
#' McNair, J. N., Sunkara, A. & Frobish, D. (2012). How to analyse seed
#' germination data using statistical time-to-event analysis.
#' \emph{Seed Science Research} 22(2): 77--95.
#' \doi{10.1017/S0960258511000547}
#'
#' @examplesIf requireNamespace("drcte", quietly = TRUE)
#' ## ---- Example 1 (ecological / dormancy): native species, high
#' ## never-germinating fraction in the control (d ~ 0.25) vs
#' ## scarified (0.80) and GA (0.65); CRD, 6 dishes x 25, 14 days.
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
#' fit_eco <- GF_tte(gf_eco, B = 29, seed = 42)
#' fit_eco
#'
#' ## ---- Example 2 (agronomic): seed lots x seed treatment, factorial
#' ## in randomized complete blocks (5 blocks, 50 seeds/roll, 10 days).
#' ## Block enters as fixed effect on e (auto); bootstrap resamples
#' ## whole blocks. Small B here for speed; increase for reporting.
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
#' fit_agro <- GF_tte(gf_agro, B = 29, seed = 1)
#' fit_agro
#'
#' ## ---- Example 3 (diagnostic, known truth): A: d = 0.60, median
#' ## 4 d; B: d = 0.90, median 7 d (log-normal sigma 0.35, i.e.
#' ## b = 1/0.35 ~ 2.86 on the lognormal scale; 8 dishes x 50, 12 d).
#' ## The lognormal fit should recover d, e and b near the truth, and
#' ## the LRT should keep d and e varying by treatment.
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
#' fit_diag <- GF_tte(gf_diag, dist = "lognormal", select = "lrt",
#'                    B = 29, seed = 3)
#' fit_diag
#' fit_diag$lrt
#'
#' @export
GF_tte <- function(x, dist = c("loglogistic", "lognormal", "weibull"),
                   params_by = c("d", "e"),
                   select = c("none", "lrt"), alpha = 0.05,
                   param_formulas = NULL, profiles = NULL,
                   block_effect = c("auto", "fixed_e", "fixed_d_e",
                                    "stratify", "none"),
                   removals = c("censor", "nongerminated", "exclude"),
                   times = NULL, B = 499L, seed = NULL,
                   conf.level = 0.95,
                   bootstrap_context = c("auto", "units", "blocks"),
                   sandwich = c("auto", "yes", "no"),
                   upper_d = 1,
                   ci_method = c("t", "percentile")) {
  .gf_assert_data(x, "GF_tte")
  dist <- match.arg(dist); select <- match.arg(select)
  block_effect <- match.arg(block_effect)
  removals <- match.arg(removals)
  bootstrap_context <- match.arg(bootstrap_context)
  sandwich <- match.arg(sandwich)
  ci_method <- match.arg(ci_method)
  .gf_require_engine("drcte", "GF_tte")
  if (conf.level <= 0 || conf.level >= 1)
    stop("`conf.level` must be in (0, 1).", call. = FALSE)
  if (length(B) != 1L || is.na(B) || B < 0)
    stop("`B` must be a single non-negative integer (0 suppresses the bootstrap).",
         call. = FALSE)
  B <- as.integer(B)
  params_by <- unique(params_by)
  if (!all(params_by %in% c("b", "d", "e")))
    stop("`params_by` must be a subset of c(\"b\", \"d\", \"e\").", call. = FALSE)

  units <- x$units; treatment <- x$design$treatment
  block_col <- x$design$block
  cells <- x$design$cells$cell
  units$cell <- factor(units$cell, levels = cells)
  if (!is.null(block_col))
    units[[block_col]] <- factor(units[[block_col]])
  n_blocks <- if (is.null(block_col)) 0L else nlevels(units[[block_col]])
  last_time <- max(x$meta$inspection_times)
  if (is.null(times)) times <- last_time
  if (!is.numeric(times) || anyNA(times) || any(times <= 0))
    stop("`times` must be positive numbers.", call. = FALSE)
  times <- sort(unique(times))

  warns <- character()
  ## ---- resolve block effect ------------------------------------------
  if (is.null(block_col) && block_effect %in% c("fixed_e", "fixed_d_e"))
    stop("block_effect = \"", block_effect, "\" but the design has no block.",
         call. = FALSE)
  block_resolved <- if (is.null(block_col)) "none" else if (
    block_effect == "auto") {
    if (nrow(units) >= length(cells) + n_blocks + 2L) "fixed_e"
    else "stratify"
  } else block_effect
  if (!is.null(param_formulas) &&
      block_resolved %in% c("fixed_e", "fixed_d_e")) {
    if (block_effect %in% c("fixed_e", "fixed_d_e"))
      stop("With `param_formulas`, encode block in the formulas yourself ",
           "(block_effect fixed_* would double-count it).", call. = FALSE)
    block_resolved <- "stratify"
  }
  fixed_block_params <- switch(block_resolved,
                               fixed_e = "e", fixed_d_e = c("d", "e"),
                               character())

  ## ---- parameter formulas --------------------------------------------
  formulas <- list(
    b = if ("b" %in% params_by) ~0 + cell else ~1,
    d = if ("d" %in% params_by) ~0 + cell else ~1,
    e = if ("e" %in% params_by) ~0 + cell else ~1)
  for (p in fixed_block_params) {
    base <- if (p %in% params_by) "0 + cell" else "1"
    formulas[[p]] <- stats::as.formula(paste("~", base, "+", block_col))
  }
  custom <- !is.null(param_formulas)
  if (custom) {
    if (!is.list(param_formulas) ||
        !all(names(param_formulas) %in% c("b", "d", "e")) ||
        !all(vapply(param_formulas, inherits, logical(1), "formula")))
      stop("`param_formulas` must be a named list of one-sided formulas ",
           "for b, d and/or e.", call. = FALSE)
    if (select == "lrt")
      stop("select = \"lrt\" is for cell models; with `param_formulas` ",
           "the parameter structure is already declared.", call. = FALSE)
    for (nm in names(param_formulas)) formulas[[nm]] <- param_formulas[[nm]]
  }
  pure_cell <- !custom && !length(fixed_block_params)

  ## ---- profiles --------------------------------------------------------
  profiles_df <- .gf_tte_profiles(profiles, x, units, formulas, cells)
  profile_rows <- .gf_tte_profile_rows(profiles_df, units, block_col,
                                       fixed_block_params, cells, treatment)
  design_mats <- .gf_tte_design_mats(formulas, units, profile_rows)
  segments <- .gf_tte_segments(design_mats$widths)

  estimand_names <- c("d", "e", "b", "T10", "T25", "T50", "T75", "T90",
                      paste0("P(", format(times, trim = TRUE), ")"))
  estimands_from_coef <- function(cf)
    .gf_tte_estimands(cf, design_mats$profile, segments, dist, times,
                      estimand_names)

  ## ---- fit (with optional LRT selection) ------------------------------
  adapter_dat <- .gf_tte_adapter_data(x, units, units$unit_id, removals)
  lrt <- NULL
  fit_res <- NULL
  if (select == "lrt") {
    if (!pure_cell)
      stop("select = \"lrt\" needs a cell model without fixed block ",
           "effects; use block_effect = \"stratify\"/\"none\" or declare ",
           "params_by.", call. = FALSE)
    candidates <- list(full = c("b", "d", "e"), d_e = c("d", "e"),
                       d = "d", e = "e", none = character())
    fits <- lapply(candidates, function(pb)
      .gf_tte_fit_cell(x, units, adapter_dat, dist, pb, upper_d, removals))
    ll <- vapply(fits, function(f) as.numeric(logLik(f$fit)), numeric(1))
    np <- vapply(fits, function(f) length(coef(f$fit)), integer(1))
    lr <- 2 * (ll[1] - ll); dfree <- np[1] - np
    pval <- ifelse(dfree > 0, pchisq(lr, dfree, lower.tail = FALSE), NA_real_)
    lrt <- data.frame(model = names(candidates),
                      params_by = vapply(candidates, function(pb)
                        if (length(pb)) paste(pb, collapse = "+") else "none",
                        character(1)),
                      npar = np, logLik = ll, LR_vs_full = lr,
                      df = dfree, p_value = pval, row.names = NULL)
    ok <- which(dfree == 0 | (!is.na(pval) & pval > alpha))
    chosen <- ok[which.min(np[ok])]
    lrt$selected <- seq_len(nrow(lrt)) == chosen
    params_by <- candidates[[chosen]]
    formulas <- list(
      b = if ("b" %in% params_by) ~0 + cell else ~1,
      d = if ("d" %in% params_by) ~0 + cell else ~1,
      e = if ("e" %in% params_by) ~0 + cell else ~1)
    design_mats <- .gf_tte_design_mats(formulas, units, profile_rows)
    segments <- .gf_tte_segments(design_mats$widths)
    fit_res <- fits[[chosen]]
  } else {
    fit_res <- .gf_drmte_adapter(adapter_dat, formulas, dist,
                                 pure_cell = pure_cell, cells = cells,
                                 upper_d = upper_d)
  }
  fit <- fit_res$fit
  cf <- coef(fit)
  if (length(fit_res$warnings))
    warns <- c(warns, paste0("engine warning: ", fit_res$warnings))
  est_mat <- estimands_from_coef(cf)
  params_mat <- .gf_tte_params(cf, design_mats$profile, segments)
  bad_profile <- which(params_mat[, "d"] < 0 | params_mat[, "d"] > 1 |
                         params_mat[, "e"] <= 0 | params_mat[, "b"] <= 0)
  if (length(bad_profile))
    warns <- c(warns, sprintf(
      "Predicted parameter(s) outside the valid range at profile(s) %s (identity-scale predictor; check extrapolation).",
      paste(bad_profile, collapse = ", ")))

  ## ---- identifiability -------------------------------------------------
  pf <- GF_preflight(x)
  ident <- .gf_tte_identifiability(x, pf, cells)
  ## Model-based tail metrics per reported PROFILE, computed from the
  ## fitted (b, e) of that profile -- always available, including
  ## custom param_formulas profiles without a `cell` column (Fase B:
  ## no silent fallback to the old observed-plateau rule; that rule
  ## survives only as d_identified_old, a descriptive diagnostic).
  ## G(t_end) depends only on (b, e): P(t_end) = d * G(t_end).
  g_end <- .gf_tte_cdf(last_time, rep(1, nrow(params_mat)),
                       params_mat[, "e"], params_mat[, "b"], dist)
  g_end[!is.finite(params_mat[, "e"]) | !is.finite(params_mat[, "b"]) |
          params_mat[, "e"] <= 0 | params_mat[, "b"] <= 0] <- NA_real_
  p_end_prof <- params_mat[, "d"] * g_end
  ident_profiles <- data.frame(
    profile = seq_len(nrow(profiles_df)),
    label = if ("cell" %in% names(profiles_df))
              as.character(profiles_df$cell)
            else apply(profiles_df, 1L, function(r)
              paste(r, collapse = ":")),
    d = params_mat[, "d"], e = params_mat[, "e"],
    b = params_mat[, "b"], P_t_end = p_end_prof,
    model_G_at_end = g_end,
    model_remaining = params_mat[, "d"] - p_end_prof,
    d_identified = ifelse(is.finite(g_end), g_end >= 0.90, NA),
    borderline = is.finite(g_end) & g_end >= 0.85 & g_end < 0.90,
    stringsAsFactors = FALSE)
  ident$model_G_at_end <- NA_real_
  ident$model_remaining <- NA_real_
  if ("cell" %in% names(profiles_df)) {
    j <- match(ident$cell, as.character(profiles_df$cell))
    ok_j <- !is.na(j)
    ident$model_G_at_end[ok_j] <- g_end[j[ok_j]]
    ident$model_remaining[ok_j] <-
      ident_profiles$model_remaining[j[ok_j]]
  }
  ident$d_identified_old <- ident$d_identified
  ident$d_identified <- ifelse(is.finite(ident$model_G_at_end),
                               ident$model_G_at_end >= 0.90, NA)
  not_id <- ident_profiles$label[is.finite(ident_profiles$model_G_at_end) &
                                   !ident_profiles$d_identified]
  if (length(not_id))
    warns <- c(warns, sprintf(
      paste0("d is not identified in profile(s) %s (model G(t_end) < 0.90: ",
             "the point estimate of d confounds capacity with speed; ",
             "report P(t_end = %g) -- germination by day %g, not ",
             "capacity -- instead and/or extend the assay."),
      paste(not_id, collapse = ", "), last_time, last_time))
  if (any(ident_profiles$borderline))
    warns <- c(warns, sprintf(
      paste0("d is borderline identified in profile(s) %s ",
             "(0.85 <= model G(t_end) < 0.90): near the threshold, ",
             "crossing it by noise selects underestimates of d; read ",
             "d next to P(t_end = %g), not alone."),
      paste(ident_profiles$label[ident_profiles$borderline],
            collapse = ", "), last_time))
  if (any(!is.finite(ident_profiles$model_G_at_end)))
    warns <- c(warns, sprintf(
      paste0("model G(t_end) could not be computed for profile(s) %s ",
             "(non-finite or non-positive b/e); d identifiability is ",
             "NA there, not assumed."),
      paste(ident_profiles$label[!is.finite(
        ident_profiles$model_G_at_end)], collapse = ", ")))
  if (sum(units$n_removed) > 0)
    warns <- c(warns, sprintf(
      "%d seed(s) removed during the assay, treated as \"%s\" (declared removals rule).",
      sum(units$n_removed), removals))

  ## ---- bootstrap ---------------------------------------------------------
  context <- if (bootstrap_context != "auto") bootstrap_context else
    if (!is.null(block_col) && block_resolved != "none") "blocks" else "units"
  if (context == "blocks" && is.null(block_col))
    stop("bootstrap_context = \"blocks\" but the design has no block.",
         call. = FALSE)
  if (B > 0L && context == "blocks") {
    w_fb <- .gf_few_blocks_warning(n_blocks)
    if (!is.null(w_fb)) warns <- c(warns, w_fb)
  }
  boot <- list(B = B, seed = seed, context = context, conf.level = conf.level,
               B.used = 0L, B.failed = 0L, coefs = NULL, estimands = NULL,
               ci_method = ci_method, retry_count = 0L,
               retry_resamples = 0L)
  if (B > 0L) {
    if (!is.null(seed)) {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        old_seed <- get(".Random.seed", envir = .GlobalEnv)
        on.exit(assign(".Random.seed", old_seed, envir = .GlobalEnv),
                add = TRUE)
      } else on.exit(rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
      set.seed(seed)
    }
    boot_coefs <- matrix(NA_real_, B, length(cf),
                         dimnames = list(NULL, names(cf)))
    boot_est <- matrix(NA_real_, B, length(est_mat))
    for (i in seq_len(B)) {
      ids <- .gf_tte_resample(units, context, block_col)
      dat_i <- .gf_tte_adapter_data(x, units, ids, removals)
      ## Multi-start retry (Fase B): failure OR non-finite
      ## coefficients/estimands triggers the engine-default and
      ## perturbed starts; highest logLik among viable retries wins.
      out_i <- .gf_tte_refit(
        dat_i, formulas, dist, pure_cell = pure_cell, cells = cells,
        upper_d = upper_d, start = cf,
        validate = function(cf_i) {
          if (length(cf_i) != length(cf)) return(NULL)
          est_i <- estimands_from_coef(cf_i)
          if (any(!is.finite(est_i))) NULL else est_i
        })
      if (out_i$retries > 0L) {
        boot$retry_count <- boot$retry_count + out_i$retries
        boot$retry_resamples <- boot$retry_resamples + 1L
      }
      if (!out_i$ok) next
      boot_coefs[i, ] <- out_i$coef
      boot_est[i, ] <- as.vector(out_i$value)
    }
    ok <- stats::complete.cases(boot_est)
    boot$B.used <- sum(ok); boot$B.failed <- B - sum(ok)
    boot$coefs <- boot_coefs; boot$estimands <- boot_est
    if (boot$B.failed > 0)
      warns <- c(warns, sprintf(
        "%d of %d bootstrap refits failed or gave non-finite estimands (B.failed recorded).",
        boot$B.failed, B))
    if (boot$retry_count > 0L)
      warns <- c(warns, sprintf(
        "%d multi-start retry attempt(s) in %d bootstrap resample(s) whose first refit failed or gave non-finite estimands (boot$retry_count recorded; among viable retries the highest logLik was kept).",
        boot$retry_count, boot$retry_resamples))
    if (boot$B.used < 20L)
      warns <- c(warns, sprintf(
        "Only %d successful bootstrap refits: %s intervals are unreliable.",
        boot$B.used, ci_method))
  }

  ## ---- sandwich (saturated cell model only) ------------------------------
  saturated <- pure_cell && all(c("b", "d", "e") %in% params_by)
  vcov_sandwich <- NULL; se_sandwich <- NULL
  sandwich_note <- if (sandwich == "no") "not requested" else if (!saturated)
    paste0("not available: cluster-robust sandwich from the engine is ",
           "verified clean only for the saturated cell model (b, d, e ",
           "by cell); with restricted pmodels it returns absurd SEs or ",
           "fails, so bootstrap SEs are reported instead")
  else "cluster-robust sandwich by experimental unit (saturated cell model)"
  if (sandwich != "no" && saturated) {
    sm <- tryCatch(suppressWarnings(summary(fit, units = adapter_dat$unit_id)),
                   error = function(e) NULL)
    if (!is.null(sm) && is.matrix(sm$varMat) &&
        all(is.finite(diag(sm$varMat))) && all(diag(sm$varMat) > 0)) {
      vcov_sandwich <- sm$varMat
      dimnames(vcov_sandwich) <- list(names(cf), names(cf))
      se_sandwich <- .gf_tte_delta_se(cf, vcov_sandwich, estimands_from_coef)
    } else {
      sandwich_note <- paste0("sandwich extraction failed or gave ",
                              "non-positive variances; discarded, ",
                              "bootstrap SEs reported instead")
      warns <- c(warns, sandwich_note)
    }
  } else if (sandwich == "yes" && !saturated) {
    warns <- c(warns, paste0("sandwich = \"yes\" requested but ", sandwich_note))
  }
  vcov_model <- tryCatch(vcov(fit), error = function(e) NULL)
  if (!is.null(vcov_model))
    dimnames(vcov_model) <- list(names(cf), names(cf))

  ## ---- estimand table ------------------------------------------------------
  alpha2 <- (1 - conf.level) / 2
  ## df for the t-inflated interval: resampling entities - 1, as in
  ## GF_bootstrap() (blocks - 1, else smallest cell size - 1).
  ci_df <- if (context == "blocks") n_blocks - 1L
           else min(table(units$cell)) - 1L
  rows <- list()
  for (pi in seq_len(nrow(profiles_df))) {
    denom_pi <- if ("cell" %in% names(profiles_df))
      sum(units$denominator_n[units$cell ==
                                as.character(profiles_df$cell[pi])])
    else sum(units$denominator_n)
    guard_pi <- if (is.finite(denom_pi) && denom_pi > 0)
      0.5 / denom_pi else 1e-4
    for (ei in seq_along(estimand_names)) {
      col <- (ei - 1L) * nrow(profiles_df) + pi
      lo <- hi <- se_b <- NA_real_
      if (B > 0L && boot$B.used >= 20L) {
        v <- boot$estimands[stats::complete.cases(boot$estimands), col]
        se_b <- sd(v)
        if (ci_method == "t") {
          nm <- estimand_names[ei]
          z <- .gf_transform(v, nm, "tte", guard_pi)
          z0 <- .gf_transform(est_mat[pi, ei], nm, "tte", guard_pi)
          crit <- if (is.finite(ci_df) && ci_df >= 1L)
                    qt(1 - alpha2, ci_df) else qnorm(1 - alpha2)
          qs <- .gf_inverse_transform(z0 + c(-1, 1) * crit * sd(z),
                                      nm, "tte")
          lo <- qs[1]; hi <- qs[2]
        } else {
          qs <- quantile(v, probs = c(alpha2, 1 - alpha2), names = FALSE,
                         type = 7)
          lo <- qs[1]; hi <- qs[2]
        }
      }
      row <- profiles_df[pi, , drop = FALSE]
      row$profile <- pi
      row$estimand <- estimand_names[ei]
      row$estimate <- est_mat[pi, ei]
      row$ci_lower <- lo; row$ci_upper <- hi
      row$se_boot <- se_b
      row$se_sandwich <- if (!is.null(se_sandwich)) se_sandwich[pi, ei]
                         else NA_real_
      row$identified <- if (estimand_names[ei] == "d")
        ident_profiles$d_identified[pi] else NA
      row$model_G_at_end <- ident_profiles$model_G_at_end[pi]
      row$model_remaining <- ident_profiles$model_remaining[pi]
      row$extrapolated <- .gf_extrapolated_flag(
        estimand_names[ei], ident_profiles$model_G_at_end[pi], last_time)
      row$ci_method <- ci_method
      rows[[length(rows) + 1L]] <- row
    }
  }
  estimands <- do.call(rbind, rows); rownames(estimands) <- NULL
  params_df <- cbind(profiles_df, as.data.frame(params_mat))
  rownames(params_df) <- NULL

  for (w in warns) warning(w, call. = FALSE)
  structure(
    list(estimands = estimands, params = params_df, profiles = profiles_df,
         coef = cf, vcov_model = vcov_model, vcov_sandwich = vcov_sandwich,
         sandwich_note = sandwich_note, boot = boot, fit = fit,
         data = x, adapter_data = adapter_dat, dist = dist,
         params_by = params_by, param_formulas = formulas,
         custom_formulas = custom, block_effect = block_resolved,
         removals = removals, times = times, last_time = last_time,
         preflight = pf, identifiability = ident,
         identifiability_profiles = ident_profiles,
         ci_method = ci_method, ci_df = ci_df, lrt = lrt,
         denominator = x$denominator, design = x$design,
         profile_mats = design_mats$profile, segments = segments,
         estimand_names = estimand_names,
         conf.level = conf.level, warnings = warns, call = match.call()),
    class = "germinaFlow_tte")
}

#' @export
print.germinaFlow_tte <- function(x, ...) {
  cat("germinaFlow time-to-event fit (", x$dist,
      "; denominator: ", x$denominator,
      "; block: ", x$block_effect,
      "; removals: ", x$removals, ")\n", sep = "")
  cat("  parameters by cell:", if (length(x$params_by))
        paste(x$params_by, collapse = "+") else "none (common)",
      if (x$custom_formulas) " (custom param_formulas)" else "", "\n")
  if (!is.null(x$lrt))
    cat("  selected by LRT against the full model (see $lrt)\n")
  show <- x$estimands[x$estimands$estimand %in%
                        c("d", "e", "b", "T50",
                          paste0("P(", format(x$last_time, trim = TRUE), ")")),
                      , drop = FALSE]
  cols <- intersect(c("cell", "profile", "estimand", "estimate",
                      "ci_lower", "ci_upper", "se_boot", "se_sandwich",
                      "identified", "model_G_at_end", "extrapolated"),
                    names(show))
  print(show[, cols, drop = FALSE], row.names = FALSE)
  cat(sprintf("  bootstrap: context %s, B = %d, B.used = %d, B.failed = %d, seed = %s; intervals: %s\n",
              x$boot$context, x$boot$B, x$boot$B.used, x$boot$B.failed,
              if (is.null(x$boot$seed)) "NULL" else x$boot$seed,
              if (is.null(x$ci_method)) "percentile" else x$ci_method))
  if (!is.null(x$boot$retry_count) && x$boot$retry_count > 0L)
    cat(sprintf("  multi-start retries: %d attempt(s) in %d resample(s)\n",
                x$boot$retry_count, x$boot$retry_resamples))
  cat("  sandwich:", x$sandwich_note, "\n")
  if (length(x$warnings)) {
    cat("  warnings:\n")
    for (w in x$warnings) cat("    -", w, "\n")
  }
  cat("  Full estimands (T10/T25/T75/T90, P(t)) in $estimands; engine fit in $fit.\n")
  invisible(x)
}

## ---- internal: engine adapter (single drmte call site) ------------------

.gf_require_engine <- function(pkg, fn) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop(fn, "() needs the suggested package '", pkg, "', which is not ",
         "installed. Install it with install.packages(\"", pkg, "\"); ",
         "GF_data(), GF_preflight(), GF_indices(), GF_curve() and ",
         "GF_tte_diag() work without it.", call. = FALSE)
  invisible(TRUE)
}

.gf_drmte_adapter <- function(dat, formulas, dist, pure_cell, cells,
                              upper_d = 1, start = NULL) {
  drmte <- getExportedValue("drcte", "drmte")
  fct <- switch(dist,
                loglogistic = getExportedValue("drcte", "loglogistic")(),
                lognormal = getExportedValue("drcte", "lognormal")(),
                weibull = getExportedValue("drc", "W2.3")())
  expected <- sum(vapply(formulas, function(f)
    ncol(.gf_model_matrix(f, dat)), integer(1)))
  warns <- character()
  ## NOTE: drmte() inspects substitute(fct); passing the fct object via
  ## do.call() breaks it, so build a call with symbols and eval it.
  ## (drmte, fct, dat, start, pm, upperl are locals of this frame;
  ## drmte() resolves pmodels in the calling frame.)
  if (pure_cell) {
    pm <- data.frame(
      b = if ("cell" %in% all.vars(formulas$b)) dat$cell else 1,
      d = if ("cell" %in% all.vars(formulas$d)) dat$cell else 1,
      e = if ("cell" %in% all.vars(formulas$e)) dat$cell else 1)
    upperl <- if (is.finite(upper_d)) c(NA, upper_d, NA) else NULL
    call_expr <- quote(drmte(count ~ t_start + t_end, curveid = cell,
                             pmodels = pm, fct = fct, data = dat,
                             lowerl = c(0, 0, 0), upperl = upperl,
                             start = start))
    if (is.null(start)) call_expr$start <- NULL
    if (!is.finite(upper_d)) call_expr$upperl <- NULL
  } else {
    ## curveid = unit_id: avoids the silent pmodels replacement when
    ## a pmodel has more columns than curveid levels (spike log 22).
    pm <- unname(formulas[c("b", "d", "e")])
    call_expr <- quote(drmte(count ~ t_start + t_end, curveid = unit_id,
                             pmodels = pm, fct = fct, data = dat,
                             start = start))
    if (is.null(start)) call_expr$start <- NULL
  }
  fit <- tryCatch(withCallingHandlers(
    utils::capture.output(
      utils::capture.output(fit_eval <- eval(call_expr), type = "message"),
      type = "output"),
    warning = function(w) {
      msg <- conditionMessage(w)
      ## benign optimizer note whenever bounds are active; not a
      ## model warning (verified in spike log 22, section 5)
      if (!grepl("uses 'factr'", msg, fixed = TRUE))
        warns <<- c(warns, msg)
      invokeRestart("muffleWarning")
    }),
    error = function(e) stop(
      "Time-to-event engine failed to fit the declared model: ",
      conditionMessage(e), ". Check the pre-flight plateau/",
      "identifiability flags, try a simpler params_by (e.g. common b) ",
      "or another dist.", call. = FALSE))
  fit <- fit_eval
  if (length(coef(fit)) != expected)
    stop("Engine returned ", length(coef(fit)), " coefficients but the ",
         "declared model has ", expected, ": refusing a silently ",
         "substituted model (see ?GF_tte, block section).", call. = FALSE)
  list(fit = fit, warnings = unique(warns))
}

.gf_tte_fit_cell <- function(x, units, adapter_dat, dist, params_by,
                             upper_d, removals) {
  formulas <- list(
    b = if ("b" %in% params_by) ~0 + cell else ~1,
    d = if ("d" %in% params_by) ~0 + cell else ~1,
    e = if ("e" %in% params_by) ~0 + cell else ~1)
  .gf_drmte_adapter(adapter_dat, formulas, dist, pure_cell = TRUE,
                    cells = levels(units$cell), upper_d = upper_d)
}

## Interval table for a (possibly resampled, duplicated) set of units,
## with unit covariates merged and removals expanded by declared rule.
.gf_tte_adapter_data <- function(x, units, unit_ids, removals) {
  intervals <- x$intervals
  by_unit <- split(seq_len(nrow(intervals)),
                   factor(intervals$unit_id, levels = units$unit_id))
  unit_row <- match(unit_ids, units$unit_id)
  pieces <- lapply(seq_along(unit_ids), function(i) {
    z <- intervals[by_unit[[unit_row[i]]], , drop = FALSE]
    z <- z[order(z$t_end), , drop = FALSE]
    out <- data.frame(unit_id = paste0("u", i), t_start = z$t_start,
                      t_end = z$t_end, count = z$count,
                      stringsAsFactors = FALSE)
    if (removals == "censor") {
      rem <- z[is.finite(z$t_end) & z$removed > 0, , drop = FALSE]
      if (nrow(rem))
        out <- rbind(out, data.frame(
          unit_id = paste0("u", i), t_start = rem$t_end, t_end = Inf,
          count = rem$removed, stringsAsFactors = FALSE))
    } else if (removals == "nongerminated") {
      out$count[!is.finite(out$t_end)] <-
        out$count[!is.finite(out$t_end)] + sum(z$removed)
    }
    out$.unit_row <- unit_row[i]
    out
  })
  dat <- do.call(rbind, pieces); rownames(dat) <- NULL
  cov_cols <- setdiff(names(units), c("unit_id", "n_seeds", "n_viable",
                                      "denominator_n", "n_germinated",
                                      "n_removed", "n_censored"))
  for (cc in cov_cols) dat[[cc]] <- units[[cc]][dat$.unit_row]
  dat$.unit_row <- NULL
  dat
}

.gf_tte_resample <- function(units, context, block_col) {
  if (context == "blocks") {
    blocks <- levels(units[[block_col]])
    drawn <- sample(blocks, length(blocks), replace = TRUE)
    unlist(lapply(drawn, function(bl)
      units$unit_id[units[[block_col]] == bl]), use.names = FALSE)
  } else {
    unlist(lapply(split(units$unit_id, units$cell), function(ids)
      sample(ids, length(ids), replace = TRUE)), use.names = FALSE)
  }
}

## ---- internal: profiles / design matrices / estimands -------------------

.gf_tte_profiles <- function(profiles, x, units, formulas, cells) {
  if (!is.null(profiles)) {
    if (!is.data.frame(profiles) || !nrow(profiles))
      stop("`profiles` must be a non-empty data frame.", call. = FALSE)
    return(profiles)
  }
  vars <- unique(unlist(lapply(formulas, all.vars)))
  extra <- setdiff(vars, c(x$design$treatment, "cell", x$design$block))
  if (!length(extra)) return(x$design$cells)
  keep <- intersect(vars, names(units))
  prof <- unique(units[, keep, drop = FALSE])
  if (nrow(prof) > 60L)
    stop("Parameter formulas imply ", nrow(prof), " covariate profiles; ",
         "declare the profiles of interest with `profiles=`.", call. = FALSE)
  rownames(prof) <- NULL
  prof
}

.gf_tte_profile_rows <- function(profiles_df, units, block_col,
                                 fixed_block_params, cells, treatment) {
  rows <- profiles_df
  if (!"cell" %in% names(rows) && all(treatment %in% names(rows)))
    rows$cell <- if (length(treatment) == 1L)
      as.character(rows[[treatment]]) else
      apply(rows[, treatment, drop = FALSE], 1L, paste, collapse = ":")
  if ("cell" %in% names(rows))
    rows$cell <- factor(as.character(rows$cell), levels = cells)
  for (f in treatment)
    if (f %in% names(rows))
      rows[[f]] <- factor(as.character(rows[[f]]),
                          levels = levels(units[[f]]))
  ## expand over blocks when block is a fixed effect not in the profile
  expand_block <- length(fixed_block_params) && !is.null(block_col) &&
    !block_col %in% names(profiles_df)
  lapply(seq_len(nrow(rows)), function(i) {
    r <- rows[i, , drop = FALSE]
    if (expand_block) {
      r <- r[rep(1L, nlevels(units[[block_col]])), , drop = FALSE]
      r[[block_col]] <- factor(levels(units[[block_col]]),
                               levels = levels(units[[block_col]]))
    } else if (!is.null(block_col) && block_col %in% names(r)) {
      r[[block_col]] <- factor(as.character(r[[block_col]]),
                               levels = levels(units[[block_col]]))
    }
    rownames(r) <- NULL
    r
  })
}

.gf_tte_design_mats <- function(formulas, units, profile_rows) {
  widths <- vapply(formulas, function(f)
    ncol(.gf_model_matrix(f, units)), integer(1))
  profile <- lapply(formulas, function(f) {
    do.call(rbind, lapply(profile_rows, function(r) {
      for (v in all.vars(f))
        if (v %in% names(r) && v %in% names(units) && is.factor(units[[v]]))
          r[[v]] <- factor(as.character(r[[v]]),
                            levels = levels(units[[v]]))
      mm <- .gf_model_matrix(f, r)
      matrix(colMeans(mm), nrow = 1L, dimnames = list(NULL, colnames(mm)))
    }))
  })
  list(widths = widths, profile = profile)
}

## model.matrix() refuses single-level factors; a one-cell assay is
## legitimate here (~0 + cell is then a single column of ones).
.gf_model_matrix <- function(f, data) {
  d <- data
  for (v in all.vars(f))
    if (v %in% names(d) && is.factor(d[[v]]) && nlevels(d[[v]]) < 2L)
      d[[v]] <- rep(1, nrow(d))
  stats::model.matrix(f, data = d)
}

.gf_tte_segments <- function(widths) {
  ends <- cumsum(widths); starts <- ends - widths + 1L
  Map(function(s, e) seq.int(s, e), starts, ends)
}

.gf_tte_params <- function(cf, profile_mats, segments) {
  out <- vapply(c("b", "d", "e"), function(p)
    as.vector(profile_mats[[p]] %*% cf[segments[[p]]]),
    numeric(nrow(profile_mats$b)))
  if (is.null(dim(out))) out <- matrix(out, nrow = 1L)
  colnames(out) <- c("b", "d", "e")
  out[, c("d", "e", "b"), drop = FALSE]
}

.gf_tte_cdf <- function(t, d, e, b, dist) {
  z <- b * (log(t) - log(e))
  g <- switch(dist, loglogistic = plogis(z), lognormal = pnorm(z),
              weibull = 1 - exp(-exp(z)))
  d * g
}

.gf_tte_quantile <- function(q, e, b, dist) {
  switch(dist,
         loglogistic = e * (q / (1 - q))^(1 / b),
         lognormal = e * exp(qnorm(q) / b),
         weibull = e * (-log(1 - q))^(1 / b))
}

.gf_tte_estimands <- function(cf, profile_mats, segments, dist, times,
                              estimand_names) {
  par <- .gf_tte_params(cf, profile_mats, segments)
  d <- par[, "d"]; e <- par[, "e"]; b <- par[, "b"]
  valid <- is.finite(d) & is.finite(e) & is.finite(b) & e > 0 & b > 0
  est <- matrix(NA_real_, nrow(par), length(estimand_names),
                dimnames = list(NULL, estimand_names))
  est[, "d"] <- d; est[, "e"] <- e; est[, "b"] <- b
  if (any(valid)) {
    ## Name-based column assignment (Fase B): adding T25/T75 must not
    ## shift the P(t) columns -- no positional offset is used.
    for (q in c(0.1, 0.25, 0.5, 0.75, 0.9)) {
      nm <- paste0("T", q * 100)
      if (nm %in% estimand_names)
        est[valid, nm] <- .gf_tte_quantile(q, e[valid], b[valid], dist)
    }
    for (j in seq_along(times)) {
      nm <- paste0("P(", format(times[j], trim = TRUE), ")")
      if (nm %in% estimand_names)
        est[valid, nm] <- .gf_tte_cdf(times[j], d[valid], e[valid],
                                      b[valid], dist)
    }
  }
  est
}

.gf_tte_delta_se <- function(cf, vcov_mat, estimands_from_coef) {
  base <- estimands_from_coef(cf)
  grad <- matrix(0, length(base), length(cf))
  for (j in seq_along(cf)) {
    h <- 1e-6 * max(1, abs(cf[j]))
    up <- cf; up[j] <- up[j] + h
    dn <- cf; dn[j] <- dn[j] - h
    grad[, j] <- as.vector(estimands_from_coef(up) -
                             estimands_from_coef(dn)) / (2 * h)
  }
  se <- sqrt(pmax(diag(grad %*% vcov_mat %*% t(grad)), 0))
  matrix(se, nrow = nrow(base), dimnames = dimnames(base))
}

.gf_tte_identifiability <- function(x, pf, cells) {
  by_unit <- pf$by_unit
  finite <- x$intervals[is.finite(x$intervals$t_end), , drop = FALSE]
  last_time <- max(finite$t_end)
  do.call(rbind, lapply(cells, function(cell) {
    u <- by_unit[by_unit$cell == cell, , drop = FALSE]
    ids <- x$units$unit_id[x$units$cell == cell]
    events_last <- sum(finite$count[finite$unit_id %in% ids &
                                      finite$t_end == last_time])
    times_sorted <- sort(unique(finite$t_end))
    last2 <- tail(times_sorted, 2L)
    events_last2 <- sum(finite$count[finite$unit_id %in% ids &
                                       finite$t_end %in% last2])
    denom <- sum(x$units$denominator_n[x$units$cell == cell])
    share <- mean(u$plateau)
    data.frame(cell = cell, n_units = nrow(u),
               plateau_share = share, events_at_last = events_last,
               events_last2 = events_last2, denominator = denom,
               tail_frac_last = events_last / denom,
               tail_frac_last2 = events_last2 / denom,
               mean_final_frac = mean(u$final_frac),
               mean_censored_frac = mean(u$censored_frac),
               d_identified = share >= 0.8 && events_last == 0,
               stringsAsFactors = FALSE)
  }))
}

## ---- internal: extrapolation flag / identifiability accessor -----------

## Is a quantile estimand beyond the fraction of the germinable
## population expressed by t_end? T90 needs G(t_end) >= 0.90, T75
## >= 0.75, T50/e >= 0.50, T25 >= 0.25, T10 >= 0.10. d is governed by
## the identifiability guard itself (NA here), b/P(t) within the
## assay are not extrapolations of this kind (P(t) past t_end is).
.gf_extrapolated_flag <- function(estimand, g_end, last_time = NA_real_) {
  if (length(g_end) != 1L || !is.finite(g_end)) return(NA)
  need <- switch(estimand, T10 = 0.10, T25 = 0.25, T50 = 0.50,
                 e = 0.50, T75 = 0.75, T90 = 0.90, NA_real_)
  if (is.finite(need)) return(g_end < need)
  if (grepl("^P\\(", estimand)) {
    tt <- suppressWarnings(as.numeric(sub("^P\\((.*)\\)$", "\\1",
                                          estimand)))
    if (is.finite(tt) && is.finite(last_time)) return(tt > last_time)
    return(FALSE)
  }
  NA
}

## Per-profile identifiability record of a GF_tte() fit, rebuilt from
## the estimand table for objects fitted before Fase B stored it.
.gf_tte_identifiability_profiles <- function(x) {
  if (!is.null(x$identifiability_profiles))
    return(x$identifiability_profiles)
  est <- x$estimands
  profs <- sort(unique(est$profile))
  do.call(rbind, lapply(profs, function(pi) {
    z <- est[est$profile == pi, , drop = FALSE]
    g <- if ("model_G_at_end" %in% names(z)) z$model_G_at_end[1L]
         else NA_real_
    data.frame(profile = pi,
               label = if ("cell" %in% names(z))
                         as.character(z$cell[1L])
                       else paste0("profile ", pi),
               d = z$estimate[z$estimand == "d"][1L],
               e = z$estimate[z$estimand == "e"][1L],
               b = z$estimate[z$estimand == "b"][1L],
               P_t_end = NA_real_, model_G_at_end = g,
               model_remaining = if ("model_remaining" %in% names(z))
                                   z$model_remaining[1L] else NA_real_,
               d_identified = if ("identified" %in% names(z))
                                z$identified[z$estimand == "d"][1L]
                              else NA,
               borderline = is.finite(g) & g >= 0.85 & g < 0.90,
               stringsAsFactors = FALSE)
  }))
}

## ---- internal: multi-start retry for time-to-event refits (Fase B) -----
## First attempt: start = fitted coefficients. If it errors or the
## validator rejects it (wrong length, non-finite coefficients or
## non-finite estimands), retry from the engine default start and
## from deterministic perturbed starts; among viable retries keep
## the highest logLik (first viable if logLik is unavailable).
## `validate(cf)` returns the value to keep, or NULL to reject.
## Returns list(ok, coef, value, retries, logLik); retries counts
## attempts after the first, successful or not.

.gf_tte_perturbed_starts <- function(cf) {
  if (is.null(cf) || !length(cf) || any(!is.finite(cf))) return(list())
  alt <- rep(c(1.25, 0.8), length.out = length(cf))
  list(cf * 0.75, cf * 1.33, cf * alt, cf / alt)
}

.gf_tte_refit <- function(dat, formulas, dist, pure_cell, cells,
                          upper_d = 1, start = NULL,
                          validate = function(cf) cf) {
  attempt <- function(st) {
    res <- tryCatch(.gf_drmte_adapter(dat, formulas, dist,
                                      pure_cell = pure_cell,
                                      cells = cells, upper_d = upper_d,
                                      start = st),
                    error = function(e) NULL)
    if (is.null(res)) return(NULL)
    cf <- coef(res$fit)
    if (!length(cf) || any(!is.finite(cf))) return(NULL)
    value <- tryCatch(validate(cf), error = function(e) NULL)
    if (is.null(value)) return(NULL)
    ll <- suppressWarnings(tryCatch(as.numeric(logLik(res$fit)),
                                    error = function(e) NA_real_))
    list(coef = cf, value = value,
         logLik = if (length(ll) && is.finite(ll)) ll else NA_real_)
  }
  first <- attempt(start)
  if (!is.null(first))
    return(list(ok = TRUE, coef = first$coef, value = first$value,
                retries = 0L, logLik = first$logLik))
  starts <- c(list(NULL), .gf_tte_perturbed_starts(start))
  cands <- list()
  for (st in starts) {
    cand <- attempt(st)
    if (!is.null(cand)) cands[[length(cands) + 1L]] <- cand
  }
  retries <- length(starts)
  if (!length(cands))
    return(list(ok = FALSE, coef = NULL, value = NULL,
                retries = as.integer(retries), logLik = NA_real_))
  lls <- vapply(cands, function(z) z$logLik, numeric(1))
  pick <- if (all(is.na(lls))) 1L else which.max(ifelse(is.na(lls),
                                                        -Inf, lls))
  list(ok = TRUE, coef = cands[[pick]]$coef,
       value = cands[[pick]]$value, retries = as.integer(retries),
       logLik = cands[[pick]]$logLik)
}
