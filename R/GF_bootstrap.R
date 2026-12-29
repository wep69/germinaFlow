#' Bootstrap in declared resampling contexts
#'
#' Resampling-based uncertainty for a fitted time-to-event model
#' ([GF_tte()]), for classical indices ([GF_indices()]) or for
#' seedling vigor indices ([GF_vigor()]), with the
#' resampling context declared and recorded. The context is the whole
#' point: resampling the wrong entity (seeds instead of experimental
#' units) understates uncertainty by pseudoreplication, so each context
#' states its resampling unit, what it measures and what it does not
#' measure, in the documentation and in the returned object
#' (\code{$context_definition}).
#'
#' @details
#' \strong{Contexts.}
#' \describe{
#'   \item{\code{"units"} (default for a CRD)}{Resamples experimental
#'     units with replacement \emph{within each design cell}, refitting
#'     the model (or recomputing cell index means) each time. Measures
#'     between-unit uncertainty, the primary inferential uncertainty of
#'     this package. Does not measure within-unit (seed-to-seed)
#'     variation separately, nor model misspecification.}
#'   \item{\code{"blocks"} (default for a blocked design)}{Resamples
#'     \emph{whole blocks} with replacement, keeping every cell of a
#'     drawn block together, so the block pairing is preserved.
#'     Measures between-block uncertainty. With few blocks (the usual
#'     4--5) intervals are fragile; the number of blocks is reported,
#'     and resampling fewer than 8 blocks issues a runtime warning
#'     that is also recorded in \code{$warnings} (the same centralised
#'     warning fires on every \code{"auto"} path that resolves to
#'     whole-block resampling: here, [GF_tte()], [GF_compare()],
#'     [GF_hydrothermal()] and [GF_vigor()]).
#'     Does not measure within-block unit variation separately.}
#'   \item{\code{"strata"}}{Resamples units within
#'     cell \eqn{\times} stratum, where \code{strata} names a declared
#'     unit-level column (e.g. chamber, shelf, seed lot batch). Strata
#'     are never mixed: each resample keeps the declared number of units
#'     per cell and stratum. Measures between-unit uncertainty
#'     conditional on the stratification. Does not measure
#'     between-stratum variation (strata are treated as fixed).}
#'   \item{\code{"seeds"} -- DIAGNOSTIC ONLY}{Resamples seeds
#'     \emph{within} each unit (multinomial reallocation of the unit's
#'     denominator over its observed inspection intervals, censored row
#'     included), keeping units fixed. This measures only within-unit
#'     binomial noise and \strong{ignores between-unit variation}: it is
#'     pseudoreplication if used for inference and is provided solely
#'     as a diagnostic contrast showing how much narrower (wrong)
#'     intervals become. The object is flagged
#'     \code{inferential = FALSE} and [GF_compare()] refuses it.}
#'   \item{\code{"parametric"}}{Simulates new assays from the fitted
#'     time-to-event model (same units, denominators and inspection
#'     schedule; per-unit parameters from the declared parameter
#'     formulas) and refits. Measures sampling uncertainty \emph{under
#'     the fitted model}, including its tail extrapolation for \eqn{d}.
#'     Does not measure between-unit heterogeneity beyond the model or
#'     model misspecification. Requires a [GF_tte()] fit; classical
#'     indices have no fitted model to simulate from.}
#'   \item{\code{"permutation"}}{Permutes design-cell labels among
#'     units (within block in a blocked design, preserving cell sizes)
#'     and refits/recomputes, giving the distribution of the estimands
#'     under the joint null hypothesis of no cell differences. This is
#'     a \emph{null distribution for testing}, not a confidence
#'     interval: summary intervals are \code{NA} by design. Requires a
#'     cell model (no custom \code{param_formulas}).}
#' }
#'
#' \strong{Interval methods.} \code{method = "t"} (default):
#' estimate \eqn{\pm t_{1-\alpha/2,\,df}} \eqn{\times} bootstrap SD on
#' the inference scale, with \eqn{df} from the resampling entities
#' (units per cell \eqn{- 1}, or blocks \eqn{- 1}; recorded as
#' \code{df} in the summary). This small-sample inflation is the
#' default because the Phase 4 coverage simulation showed percentile
#' unit-bootstrap intervals covering only about 0.78--0.83 at the
#' field-standard 4 units per cell, while the t-inflated interval
#' covered close to nominal; see the validation report.
#' \code{"percentile"} (as in [GF_tte()] and [GF_indices()]),
#' \code{"normal"} (estimate \eqn{\pm z} \eqn{\times} bootstrap SD)
#' and \code{"bca"}
#' (bias-corrected and accelerated; acceleration by delete-one
#' jackknife over the resampling entity, units or blocks). All three
#' are computed on the declared inference scale -- logit for \eqn{d},
#' \eqn{P(t)}, germinability and synchrony (with a half-seed guard
#' against \eqn{d \to 0} or \eqn{d \to 1}, recorded in the summary),
#' log for \eqn{e}/T50/quantiles/\eqn{b} and positive indices,
#' identity for the uncertainty index -- and back-transformed, so
#' intervals respect parameter bounds. BCa is available for the
#' \code{"units"} and \code{"blocks"} contexts; for other contexts it
#' errors rather than silently substituting another method. Coverage
#' of these intervals at the replication levels of the field (4 units
#' per cell included) is measured by simulation in the package
#' validation report; with few units no method manufactures information
#' that is not there, and the summary records \code{B.used}/
#' \code{B.failed} so failed refits are never hidden.
#'
#' @param x A \code{germinaFlow_tte} object from [GF_tte()], a
#'   \code{germinaFlow_indices} object from [GF_indices()] or a
#'   \code{germinaFlow_vigor} object from [GF_vigor()] (units,
#'   blocks, strata and permutation contexts; seeds/parametric are
#'   not available for vigor).
#' @param context Resampling context: \code{"auto"} (default; whole
#'   blocks in a blocked design, units within cell otherwise),
#'   \code{"units"}, \code{"blocks"}, \code{"strata"},
#'   \code{"seeds"} (diagnostic only), \code{"parametric"} or
#'   \code{"permutation"}.
#' @param B Number of resamples (default 499).
#' @param seed Optional seed; recorded, caller's RNG state restored.
#' @param conf.level Confidence level for intervals.
#' @param method Interval method: \code{"t"} (default, t-inflated
#'   bootstrap SD; see Details), \code{"percentile"},
#'   \code{"normal"} or \code{"bca"}.
#' @param strata Name of a unit-level column declaring strata; required
#'   for \code{context = "strata"}.
#' @param parallel,workers Optional parallel resampling (Fase F):
#'   `parallel = FALSE` (default) runs serially and needs no backend.
#'   `parallel = TRUE` maps resamples over `workers` base-R
#'   `parallel` workers (forked `mclapply` on Unix-alikes, a PSOCK
#'   cluster on Windows; `workers = NULL` uses physical cores minus
#'   one). Per-resample seeds are pre-generated in the master process
#'   and each resample starts from its own seed in both modes, so
#'   serial and parallel runs with the same `seed` give `identical()`
#'   replicates and summaries; the backend/workers actually used and
#'   the per-resample seeds are recorded (`$parallel`,
#'   `$replicate_seeds`). The BCa jackknife is mapped the same way.
#'   On Windows the workers load the installed `germinaFlow`, which
#'   must be the same version as this session (checked; a
#'   `load_all()` development copy is refused with an error).
#' @param estimands Optional subset of estimands (time-to-event:
#'   \code{"d"}, \code{"e"}, \code{"b"}, \code{"T10"}, \code{"T25"},
#'   \code{"T50"}, \code{"T75"}, \code{"T90"} (quantiles of the
#'   germinable fraction, quartiles included), \code{"P(t)"} at the
#'   fitted times; indices: index names, quartiles \code{"t25"}/
#'   \code{"t75"} included). Default: all estimands of the object.
#'
#' @return An object of class \code{germinaFlow_bootstrap}: list with
#'   \code{summary} (one row per profile/cell \eqn{\times} estimand:
#'   estimate, interval, bootstrap SE and bias, scale, guard/clipping
#'   record, \code{B.used}/\code{B.failed}), \code{replicates}
#'   (\eqn{B \times} profile-estimand matrix, estimand-major columns
#'   named \code{"label|estimand"}), \code{labels},
#'   \code{estimands}, \code{context}, \code{context_definition}
#'   (resampling unit, what it measures, what it does not measure),
#'   \code{inferential} (\code{FALSE} for \code{"seeds"} and
#'   \code{"permutation"}), \code{method}, \code{B}, \code{seed},
#'   \code{B.used}, \code{B.failed}, \code{source} (character naming
#'   the source analysis: \code{"tte"}, \code{"indices"} or
#'   \code{"vigor"}), \code{design} (the declared design carried from
#'   the input object, so the bootstrap object is self-describing in
#'   reports), \code{source_type} (the same source-analysis name as
#'   \code{source}, under an unambiguous field name),
#'   \code{inference_scope} (character stating what the resampling
#'   supports inference about -- between units, between blocks,
#'   conditional on stratum, model-based, or explicitly
#'   non-inferential for \code{"seeds"}/\code{"permutation"}),
#'   \code{retry_count}/\code{retry_resamples} (multi-start retry
#'   attempts / resamples that needed them when refitting a
#'   time-to-event model; 0 for indices/vigor),
#'   \code{identifiability} (for a [GF_tte()] source: the per-profile
#'   identifiability record of the fit -- \code{model_G_at_end},
#'   \code{model_remaining}, \code{d_identified} -- carried through
#'   so intervals published from this object keep the guard; also
#'   merged into \code{summary} as \code{identified}/
#'   \code{model_G_at_end}/\code{model_remaining}/
#'   \code{extrapolated} columns) and
#'   \code{parallel} (execution record: backend actually used and
#'   workers), \code{replicate_seeds} (the pre-generated
#'   per-resample seeds; replay resample \code{i} with
#'   \code{set.seed(replicate_seeds[i])}) and
#'   \code{warnings}. The replicates can be passed to
#'   [GF_compare()] via its \code{boot} argument so contrasts use
#'   exactly this distribution.
#'
#' @references
#' Efron, B. & Tibshirani, R. J. (1993). \emph{An Introduction to the
#' Bootstrap}. Chapman & Hall.
#'
#' Onofri, A., Mesgaran, M. B. & Ritz, C. (2022). A unified framework
#' for the analysis of germination, emergence, and other time-to-event
#' data in weed science. \emph{Weed Science} 70(3): 259--271.
#' \doi{10.1017/wsc.2022.8}
#'
#' @examples
#' ## ---- Example 1 (ecological / dormancy): indices of a dormancy
#' ## assay, bootstrap resampling units within treatment (the primary
#' ## inferential context). Small B for speed; increase for reporting.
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
#' idx_eco <- GF_indices(gf_eco, B = 99, seed = 42)
#' boot_eco <- GF_bootstrap(idx_eco, context = "units", B = 199,
#'                          seed = 1, estimands = c("grp", "mgt"))
#' boot_eco
#'
#' ## ---- Example 2 (agronomic): lots x treatment in blocks; whole
#' ## blocks are resampled so the block pairing is preserved.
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
#' boot_agro <- GF_bootstrap(idx_agro, context = "blocks", B = 199,
#'                           seed = 2, estimands = "grp")
#' boot_agro$context_definition
#'
#' ## ---- Example 3 (diagnostic, known truth): A d = 0.60/median 4 vs
#' ## B d = 0.90/median 7, with real between-dish heterogeneity
#' ## (logit-d SD 0.6). The seeds context is shown ONLY as a
#' ## diagnostic: its intervals ignore that heterogeneity and are too
#' ## narrow -- compare its SE with the units context.
#' set.seed(99)
#' diag <- do.call(rbind, lapply(list(A = c(0.60, 4), B = c(0.90, 7)),
#'   function(p) do.call(rbind, lapply(1:8, function(u) {
#'     g <- rbinom(1, 50, plogis(qlogis(p[1]) + rnorm(1, 0, 0.6)))
#'     tt <- ceiling(rlnorm(g, log(p[2]), 0.35))
#'     data.frame(unit = u, time = 1:12,
#'                count = tabulate(tt[tt <= 12], nbins = 12), n_seeds = 50)
#'   }))))
#' diag$treatment <- rep(c("A", "B"), each = 8 * 12)
#' diag$unit_id <- paste(diag$treatment, diag$unit, sep = "-")
#' idx_diag <- GF_indices(
#'   GF_data(diag[, c("unit_id", "treatment", "time", "count", "n_seeds")],
#'           design = ~ treatment), B = 99, seed = 3)
#' GF_bootstrap(idx_diag, context = "units", B = 199, seed = 4,
#'              estimands = "grp")$summary
#' suppressWarnings(
#'   GF_bootstrap(idx_diag, context = "seeds", B = 199, seed = 4,
#'                estimands = "grp"))$summary
#'
#' @export
GF_bootstrap <- function(x,
                         context = c("auto", "units", "blocks", "strata",
                                     "seeds", "parametric", "permutation"),
                         B = 499L, seed = NULL, conf.level = 0.95,
                         method = c("t", "percentile", "normal", "bca"),
                         strata = NULL, estimands = NULL,
                         parallel = FALSE, workers = NULL) {
  context <- match.arg(context); method <- match.arg(method)
  par_spec <- .gf_parallel_spec(parallel, workers)
  if (!inherits(x, c("germinaFlow_tte", "germinaFlow_indices",
                     "germinaFlow_vigor")))
    stop("`x` must be a germinaFlow_tte object from GF_tte(), a ",
         "germinaFlow_indices object from GF_indices() or a ",
         "germinaFlow_vigor object from GF_vigor().", call. = FALSE)
  if (length(B) != 1L || is.na(B) || B < 20)
    stop("`B` must be a single integer >= 20.", call. = FALSE)
  B <- as.integer(B)
  if (conf.level <= 0 || conf.level >= 1)
    stop("`conf.level` must be in (0, 1).", call. = FALSE)
  if (context == "strata" && (is.null(strata) || length(strata) != 1L))
    stop("context = \"strata\" needs `strata`, the name of a declared ",
         "unit-level column.", call. = FALSE)
  if (method == "bca" && context %in% c("strata", "seeds", "parametric",
                                        "permutation"))
    stop("method = \"bca\" is implemented for contexts \"units\" and ",
         "\"blocks\" (delete-one jackknife over the resampling entity); ",
         "use \"percentile\" or \"normal\" for context \"", context, "\".",
         call. = FALSE)
  if (context == "permutation" && method == "bca")
    stop("context = \"permutation\" gives a null distribution, not an ",
         "interval; BCa does not apply (intervals are NA).",
         call. = FALSE)

  is_tte <- inherits(x, "germinaFlow_tte")
  is_vigor <- inherits(x, "germinaFlow_vigor")
  design <- x$design
  if (context == "auto")
    context <- if (!is.null(design$block)) "blocks" else "units"
  if (context == "blocks" && is.null(design$block))
    stop("context = \"blocks\" but the declared design has no block.",
         call. = FALSE)
  if (context == "parametric" && !is_tte)
    stop("context = \"parametric\" simulates from a fitted model and ",
         "needs a GF_tte() fit; classical indices and vigor indices ",
         "have no fitted model to simulate from.", call. = FALSE)
  if (context == "seeds" && is_vigor)
    stop("context = \"seeds\" is not available for GF_vigor(): ",
         "seedlings within a unit are measured individuals, and ",
         "resampling them would be pseudoreplication. Use context ",
         "\"units\" or \"blocks\".", call. = FALSE)
  if (context == "permutation" && is_tte && isTRUE(x$custom_formulas))
    stop("context = \"permutation\" permutes design-cell labels and ",
         "needs a cell model; this fit used custom param_formulas.",
         call. = FALSE)

  warns <- character()
  if (context == "blocks") {
    units_fb <- if (!is.null(x$data)) x$data$units else x$by_unit
    w_fb <- .gf_few_blocks_warning(
      .gf_n_blocks(units_fb, design$block))
    if (!is.null(w_fb)) warns <- c(warns, w_fb)
  }
  if (context == "seeds")
    warns <- c(warns, paste0(
      "context = \"seeds\" is a DIAGNOSTIC ONLY: resampling seeds within ",
      "units ignores between-unit variation (pseudoreplication) and its ",
      "intervals must not be used for inference."))
  if (context == "permutation")
    warns <- c(warns, paste0(
      "context = \"permutation\" is a null distribution for testing, ",
      "not a confidence interval; summary intervals are NA."))

  if (context == "strata") {
    unit_cols <- if (is_vigor) names(x$by_unit)
                 else if (!is.null(x$data)) names(x$data$units)
                 else names(x$by_unit)
    if (!strata %in% unit_cols)
      stop("Strata column `", strata, "` not found in the unit table ",
           "(columns: ", paste(unit_cols, collapse = ", "), ").",
           call. = FALSE)
  }
  prep <- if (is_tte) .gf_boot_prep_tte(x, estimands)
          else if (is_vigor) .gf_boot_prep_vigor(x, estimands)
          else .gf_boot_prep_indices(x, estimands)
  labels <- prep$labels; est_names <- prep$estimands
  estimate <- prep$estimate            # profiles x estimands
  n_prof <- length(labels); n_est <- length(est_names)

  ## Fase F: per-resample seeds pre-generated in the master (seeded
  ## and guarded when `seed` is given; drawn from the caller's RNG
  ## and recorded when it is not). Every resample -- serial or on a
  ## worker -- starts with set.seed(replicate_seeds[i]), so the two
  ## modes are identical() for the same `seed`. Retry counting is
  ## returned per resample because worker processes cannot mutate
  ## the master's retry environment.
  restore_rng <- .gf_seed_guard(seed)
  on.exit(restore_rng(), add = TRUE)
  replicate_seeds <- .gf_replicate_seeds(B)
  draw_one <- function(i) {
    rc0 <- if (!is.null(prep$retry_env)) prep$retry_env$count else 0L
    rr0 <- if (!is.null(prep$retry_env)) prep$retry_env$resamples else 0L
    v <- tryCatch(prep$draw(context, strata), error = function(e) NULL)
    list(v = v,
         retry_count = if (!is.null(prep$retry_env))
                         prep$retry_env$count - rc0 else 0L,
         retry_resamples = if (!is.null(prep$retry_env))
                             prep$retry_env$resamples - rr0 else 0L)
  }
  mapped <- .gf_map_replicates(replicate_seeds, draw_one, par_spec)
  reps <- matrix(NA_real_, B, n_prof * n_est)
  retry_count <- 0L; retry_resamples <- 0L
  for (i in seq_len(B)) {
    val <- mapped[[i]]$value
    if (is.null(val)) next
    retry_count <- retry_count + val$retry_count
    retry_resamples <- retry_resamples + val$retry_resamples
    v <- val$v
    if (!is.null(v) && length(v) == n_prof * n_est) reps[i, ] <- v
  }
  colnames(reps) <- as.vector(outer(labels, est_names,
                                    function(a, b) paste(a, b, sep = "|")))
  ## a resample counts as used if at least one estimand is finite;
  ## per-estimand B.used/B.failed are in the summary (indices can be
  ## undefined in a resample without the whole resample failing).
  row_ok <- apply(reps, 1L, function(r) any(is.finite(r)))
  B.used <- sum(row_ok); B.failed <- B - B.used
  if (B.failed > 0)
    warns <- c(warns, sprintf(
      "%d of %d resamples failed completely (B.failed recorded); per-estimand counts are in $summary.",
      B.failed, B))
  if (B.used < 20L)
    warns <- c(warns, sprintf(
      "Only %d successful resamples: intervals are unreliable.", B.used))

  jack <- NULL
  if (method == "bca") {
    ## Delete-one jackknife mapped like the resamples (deterministic
    ## refits; per-group seeds keep any RNG use inside a refit
    ## identical between serial and parallel). Retry attempts during
    ## the jackknife are counted too, as before Fase F.
    jack_seeds <- .gf_replicate_seeds(prep$n_jack(context))
    jack_one <- function(i) {
      rc0 <- if (!is.null(prep$retry_env)) prep$retry_env$count else 0L
      rr0 <- if (!is.null(prep$retry_env)) prep$retry_env$resamples else 0L
      v <- tryCatch(prep$jackknife_one(context, i),
                    error = function(e) NULL)
      list(v = v,
           retry_count = if (!is.null(prep$retry_env))
                           prep$retry_env$count - rc0 else 0L,
           retry_resamples = if (!is.null(prep$retry_env))
                               prep$retry_env$resamples - rr0 else 0L)
    }
    jack_mapped <- .gf_map_replicates(jack_seeds, jack_one, par_spec)
    jack_rows <- list()
    for (i in seq_along(jack_mapped)) {
      val <- jack_mapped[[i]]$value
      if (is.null(val)) next
      retry_count <- retry_count + val$retry_count
      retry_resamples <- retry_resamples + val$retry_resamples
      if (!is.null(val$v) && length(val$v) == n_prof * n_est)
        jack_rows[[length(jack_rows) + 1L]] <- val$v
    }
    jack <- if (length(jack_rows) >= 3L) do.call(rbind, jack_rows)
            else NULL
    if (is.null(jack))
      stop("BCa jackknife failed for this object/context; use ",
           "method = \"percentile\" or \"normal\".", call. = FALSE)
  }
  if (retry_count > 0L)
    warns <- c(warns, sprintf(
      "%d multi-start retry attempt(s) in %d resample(s) whose first time-to-event refit failed or gave non-finite estimands (retry_count recorded; among viable retries the highest logLik was kept).",
      retry_count, retry_resamples))
  df_t <- .gf_boot_df(x, context)
  scales <- vapply(est_names, function(nm)
    .gf_estimand_scale(nm, prep$source), character(1))
  guards <- prep$guards                # profiles x estimands (logit eps)
  summary_df <- .gf_boot_summary(estimate, reps, labels, est_names,
                                 scales, guards, method, conf.level,
                                 jack, context, prep$source, df_t)
  ## Additive (Fase B): carry the GF_tte() identifiability guard into
  ## the summary (NA columns for indices/vigor sources).
  ident_prof <- prep$identifiability
  summary_df$identified <- NA
  summary_df$model_G_at_end <- NA_real_
  summary_df$model_remaining <- NA_real_
  summary_df$extrapolated <- NA
  if (!is.null(ident_prof)) {
    pi_row <- match(summary_df$label, labels)
    summary_df$model_G_at_end <-
      ident_prof$model_G_at_end[pi_row]
    summary_df$model_remaining <-
      ident_prof$model_remaining[pi_row]
    is_d <- summary_df$estimand == "d"
    summary_df$identified[is_d] <-
      ident_prof$d_identified[pi_row[is_d]]
    summary_df$extrapolated <- vapply(seq_len(nrow(summary_df)),
      function(i) .gf_extrapolated_flag(summary_df$estimand[i],
                                        summary_df$model_G_at_end[i],
                                        x$last_time),
      logical(1))
  }
  for (w in warns) warning(w, call. = FALSE)
  structure(
    list(summary = summary_df, replicates = reps, labels = labels,
         estimands = est_names, estimate = estimate, scales = scales,
         context = context,
         context_definition = .gf_context_definition(context),
         inferential = !(context %in% c("seeds", "permutation")),
         method = method, df = df_t, B = B, seed = seed, B.used = B.used,
         B.failed = B.failed, conf.level = conf.level,
         source = prep$source, strata = strata, warnings = warns,
         ## Additive fields (Fase A): the declared design and an
         ## explicit source/inference record, so a bootstrap object
         ## alone carries its design into GF_report_bundle() and
         ## $source (kept, character, for compatibility) is no
         ## longer the only source record. No existing field changes.
         design = design, source_type = prep$source,
         inference_scope = .gf_inference_scope(context),
         parallel = par_spec, replicate_seeds = replicate_seeds,
         retry_count = as.integer(retry_count),
         retry_resamples = as.integer(retry_resamples),
         identifiability = ident_prof,
         call = match.call()),
    class = "germinaFlow_bootstrap")
}

#' @export
print.germinaFlow_bootstrap <- function(x, ...) {
  cat("germinaFlow bootstrap (context:", x$context,
      "; method:", x$method, "; source:", x$source, ")\n")
  cat("  resampling unit:", x$context_definition$resampling_unit, "\n")
  cat("  measures:", x$context_definition$measures, "\n")
  cat("  does not measure:", x$context_definition$does_not_measure, "\n")
  if (!x$inferential)
    cat("  ** NOT inferential (diagnostic/null distribution) **\n")
  print(x$summary[, c("label", "estimand", "estimate", "ci_lower",
                      "ci_upper", "se_boot", "B.used", "B.failed")],
        row.names = FALSE)
  if (!is.null(x$parallel))
    cat(sprintf("  execution: %s (workers = %d)\n",
                x$parallel$backend, x$parallel$workers))
  cat(sprintf("  B = %d, B.used = %d, B.failed = %d, seed = %s\n",
              x$B, x$B.used, x$B.failed,
              if (is.null(x$seed)) "NULL" else x$seed))
  if (!is.null(x$retry_count) && x$retry_count > 0L)
    cat(sprintf("  multi-start retries: %d attempt(s) in %d resample(s)\n",
                x$retry_count, x$retry_resamples))
  if (length(x$warnings)) {
    cat("  warnings:\n")
    for (w in x$warnings) cat("    -", w, "\n")
  }
  invisible(x)
}

## ---- internal: scales / transforms -------------------------------------

.gf_estimand_scale <- function(nm, source) {
  if (source == "tte") {
    if (nm == "d" || grepl("^P\\(", nm)) "logit" else "log"
  } else if (source == "vigor") {
    ## uniformity/vigor indices can be negative: identity scale.
    ## Positive lengths/growth/CV/ratio: log scale.
    if (nm %in% c("uniformity_1", "uniformity_2", "vigor_index"))
      "identity" else "log"
  } else {
    if (nm %in% c("grp", "synchrony")) "logit"
    else if (nm == "uncertainty") "identity"
    else "log"
  }
}

## Transform to inference scale. `guard` is the logit clipping eps on the
## proportion scale (half-seed guard); grp is in percent.
.gf_transform <- function(v, nm, source, guard = 1e-4) {
  scale <- .gf_estimand_scale(nm, source)
  if (scale == "logit") {
    p <- if (source == "indices" && nm == "grp") v / 100 else v
    p <- pmin(pmax(p, guard), 1 - guard)
    log(p / (1 - p))
  } else if (scale == "log") {
    log(pmax(v, 1e-4))
  } else v
}

.gf_inverse_transform <- function(z, nm, source) {
  scale <- .gf_estimand_scale(nm, source)
  if (scale == "logit") {
    p <- plogis(z)
    if (source == "indices" && nm == "grp") 100 * p else p
  } else if (scale == "log") exp(z) else z
}

.gf_n_clipped <- function(v, nm, source, guard = 1e-4) {
  scale <- .gf_estimand_scale(nm, source)
  v <- v[is.finite(v)]
  if (scale == "logit") {
    p <- if (source == "indices" && nm == "grp") v / 100 else v
    sum(p <= guard | p >= 1 - guard)
  } else if (scale == "log") sum(v <= 1e-4) else 0L
}

## One-line statement of what a resampling context supports inference
## about, recorded as $inference_scope on the bootstrap object. The
## non-inferential contexts say so in the string itself, so the scope
## cannot be misread when the object travels without its print output.
.gf_inference_scope <- function(context) {
  switch(context,
    units = "inferential: between experimental units within design cell",
    blocks = "inferential: between whole blocks",
    strata = paste0("inferential: between experimental units ",
                    "conditional on the declared stratum"),
    seeds = paste0("diagnostic only: within-unit seed variation ",
                   "(not inferential)"),
    parametric = paste0("inferential under the fitted model: ",
                        "simulated assays"),
    permutation = paste0("null distribution for testing ",
                         "(not a confidence interval)"),
    context)
}

.gf_context_definition <- function(context) {
  switch(context,
    units = list(
      resampling_unit = "experimental unit, within design cell",
      measures = "between-unit uncertainty (primary inferential uncertainty)",
      does_not_measure = "within-unit seed variation separately; model misspecification"),
    blocks = list(
      resampling_unit = "whole block (all cells of the block together)",
      measures = "between-block uncertainty, preserving block pairing",
      does_not_measure = "within-block unit variation separately; fragile with few blocks"),
    strata = list(
      resampling_unit = "experimental unit, within cell x declared stratum (strata never mixed)",
      measures = "between-unit uncertainty conditional on the stratification",
      does_not_measure = "between-stratum variation (strata treated as fixed)"),
    seeds = list(
      resampling_unit = "seed within unit (DIAGNOSTIC ONLY)",
      measures = "within-unit binomial noise only",
      does_not_measure = "between-unit variation -- pseudoreplication if used for inference"),
    parametric = list(
      resampling_unit = "simulated assay from the fitted model (same units/schedule)",
      measures = "sampling uncertainty under the fitted model, including tail extrapolation for d",
      does_not_measure = "between-unit heterogeneity beyond the model; model misspecification"),
    permutation = list(
      resampling_unit = "design-cell label permuted among units (within block if blocked)",
      measures = "null distribution under no cell differences (for testing)",
      does_not_measure = "confidence intervals -- it is not an interval method"))
}

## ---- internal: interval summary -----------------------------------------

.gf_boot_summary <- function(estimate, reps, labels, est_names, scales,
                             guards, method, conf.level, jack, context,
                             source, df_t = Inf) {
  n_prof <- length(labels); alpha <- 1 - conf.level
  rows <- list()
  for (ei in seq_along(est_names)) {
    nm <- est_names[ei]
    for (pi in seq_len(n_prof)) {
      col <- (ei - 1L) * n_prof + pi
      v <- reps[, col]; v <- v[is.finite(v)]
      est <- estimate[pi, ei]
      guard <- guards[pi, ei]
      src <- source
      lo <- hi <- se <- bias <- NA_real_
      if (length(v) >= 20L && is.finite(est)) {
        z <- .gf_transform(v, nm, src, guard)
        z0 <- .gf_transform(est, nm, src, guard)
        se <- sd(v); bias <- mean(v) - est
        if (context != "permutation") {
          probs <- c(alpha / 2, 1 - alpha / 2)
          if (method == "percentile") {
            qs <- quantile(z, probs = probs, names = FALSE, type = 7)
          } else if (method == "normal") {
            qs <- z0 + c(-1, 1) * qnorm(1 - alpha / 2) * sd(z)
          } else if (method == "t") {
            crit <- if (is.finite(df_t)) qt(1 - alpha / 2, df_t)
                    else qnorm(1 - alpha / 2)
            qs <- z0 + c(-1, 1) * crit * sd(z)
          } else if (method == "bca") {
            jk <- jack[, col]; jk <- jk[is.finite(jk)]
            zj <- .gf_transform(jk, nm, src, guard)
            z0b <- qnorm(mean(z < z0))
            acc <- if (length(zj) >= 3L) {
              m <- mean(zj)
              sum((m - zj)^3) / (6 * (sum((m - zj)^2))^1.5)
            } else 0
            if (!is.finite(z0b)) z0b <- 0
            if (!is.finite(acc)) acc <- 0
            a1 <- pnorm(z0b + (z0b + qnorm(alpha / 2)) /
                          (1 - acc * (z0b + qnorm(alpha / 2))))
            a2 <- pnorm(z0b + (z0b + qnorm(1 - alpha / 2)) /
                          (1 - acc * (z0b + qnorm(1 - alpha / 2))))
            qs <- quantile(z, probs = pmin(pmax(c(a1, a2), 0), 1),
                           names = FALSE, type = 7)
          }
          lo <- .gf_inverse_transform(qs[1], nm, src)
          hi <- .gf_inverse_transform(qs[2], nm, src)
        }
      }
      rows[[length(rows) + 1L]] <- data.frame(
        label = labels[pi], estimand = nm, estimate = est,
        ci_lower = lo, ci_upper = hi, se_boot = se, bias_boot = bias,
        scale = scales[ei], guard = guard,
        n_clipped = .gf_n_clipped(v, nm, src, guard),
        B.used = length(v), B.failed = nrow(reps) - length(v),
        method = method, df = df_t, context = context,
        note = if (context == "permutation")
                 "null distribution; no interval"
               else if (context == "seeds")
                 "diagnostic only; ignores between-unit variation"
               else "",
        stringsAsFactors = FALSE)
    }
  }
  out <- do.call(rbind, rows); rownames(out) <- NULL
  out
}

## ---- internal: tte preparation ------------------------------------------

.gf_tte_labels <- function(x) {
  prof <- x$profiles
  if ("cell" %in% names(prof)) as.character(prof$cell)
  else apply(prof, 1L, function(r) paste(r, collapse = ":"))
}

.gf_tte_estimand_matrix <- function(x) {
  est <- x$estimands
  labels <- .gf_tte_labels(x)
  est_names <- unique(est$estimand)
  m <- matrix(NA_real_, length(labels), length(est_names),
              dimnames = list(labels, est_names))
  for (i in seq_len(nrow(est)))
    m[est$profile[i], est$estimand[i]] <- est$estimate[i]
  m
}

.gf_boot_prep_tte <- function(x, estimands) {
  .gf_require_engine("drcte", "GF_bootstrap")
  full <- .gf_tte_estimand_matrix(x)
  all_names <- colnames(full)
  if (is.null(estimands)) estimands <- all_names
  bad <- setdiff(estimands, all_names)
  if (length(bad))
    stop("Estimand(s) not in this GF_tte() fit: ",
         paste(bad, collapse = ", "), ". Available: ",
         paste(all_names, collapse = ", "),
         " (P(t) only at the fitted `times`).", call. = FALSE)
  labels <- rownames(full)
  estimate <- full[, estimands, drop = FALSE]
  units <- x$data$units
  units$cell <- factor(units$cell, levels = x$design$cells$cell)
  block_col <- x$design$block
  if (!is.null(block_col)) units[[block_col]] <- factor(units[[block_col]])
  profile_mats <- x$profile_mats; segments <- x$segments
  if (is.null(profile_mats) || is.null(segments)) {
    ## object from before profile matrices were stored: rebuild
    fixed <- switch(x$block_effect, fixed_e = "e",
                    fixed_d_e = c("d", "e"), character())
    rows <- .gf_tte_profile_rows(x$profiles, units, block_col, fixed,
                                 x$design$cells$cell, x$design$treatment)
    dm <- .gf_tte_design_mats(x$param_formulas, units, rows)
    profile_mats <- dm$profile; segments <- .gf_tte_segments(dm$widths)
  }
  est_names_all <- all_names
  keep_cols <- unlist(lapply(match(estimands, est_names_all), function(ei)
    (ei - 1L) * length(labels) + seq_along(labels)))
  retry_env <- new.env(parent = emptyenv())
  retry_env$count <- 0L; retry_env$resamples <- 0L
  refit <- function(adapter_dat) {
    out <- .gf_tte_refit(
      adapter_dat, x$param_formulas, x$dist,
      pure_cell = !isTRUE(x$custom_formulas) &&
        !length(switch(x$block_effect, fixed_e = "e",
                       fixed_d_e = "de", character())),
      cells = x$design$cells$cell, start = x$coef,
      validate = function(cf) {
        if (length(cf) != length(x$coef)) return(NULL)
        est <- .gf_tte_estimands(cf, profile_mats, segments, x$dist,
                                 x$times, est_names_all)
        v <- as.vector(est)[keep_cols]
        if (any(!is.finite(v))) NULL else v
      })
    if (out$retries > 0L) {
      retry_env$count <- retry_env$count + out$retries
      retry_env$resamples <- retry_env$resamples + 1L
    }
    if (!out$ok) return(NULL)
    out$value
  }
  draw <- function(context, strata) {
    if (context %in% c("units", "blocks")) {
      ids <- .gf_tte_resample(units, context, block_col)
      return(refit(.gf_tte_adapter_data(x$data, units, ids, x$removals)))
    }
    if (context == "strata") {
      if (!strata %in% names(units))
        stop("Strata column `", strata, "` not found in the unit table.",
             call. = FALSE)
      ids <- .gf_resample_strata(units, strata)
      return(refit(.gf_tte_adapter_data(x$data, units, ids, x$removals)))
    }
    if (context == "seeds") {
      if (sum(units$n_removed) > 0)
        stop("context = \"seeds\" is not defined with removals present; ",
             "use \"units\"/\"blocks\".", call. = FALSE)
      return(refit(.gf_tte_counts_replace(x, units, "seeds")))
    }
    if (context == "parametric") {
      if (sum(units$n_removed) > 0)
        stop("context = \"parametric\" is not defined with removals ",
             "present; use \"units\"/\"blocks\".", call. = FALSE)
      return(refit(.gf_tte_counts_replace(x, units, "parametric",
                                         profile_mats, segments)))
    }
    if (context == "permutation") {
      units_p <- .gf_permute_units(units, x$design$treatment, block_col)
      return(refit(.gf_tte_adapter_data(x$data, units_p,
                                        units_p$unit_id, x$removals)))
    }
    stop("Unknown context.", call. = FALSE)
  }
  jack_groups <- function(context)
    if (context == "blocks") split(units$unit_id, units[[block_col]])
    else as.list(units$unit_id)
  n_jack <- function(context) length(jack_groups(context))
  jackknife_one <- function(context, i) {
    drop_ids <- jack_groups(context)[[i]]
    keep <- setdiff(units$unit_id, drop_ids)
    refit(.gf_tte_adapter_data(x$data, units, keep, x$removals))
  }
  guards <- matrix(1e-4, length(labels), length(estimands),
                   dimnames = list(labels, estimands))
  for (pi in seq_along(labels)) {
    denom <- sum(units$denominator_n[units$cell == labels[pi]])
    if (!is.finite(denom) || denom <= 0)
      denom <- stats::median(units$denominator_n) * 4
    guards[pi, ] <- 0.5 / denom
  }
  list(labels = labels, estimands = estimands, estimate = estimate,
       guards = guards, draw = draw, n_jack = n_jack,
       jackknife_one = jackknife_one,
       source = "tte", retry_env = retry_env,
       identifiability = .gf_tte_identifiability_profiles(x))
}

## Replace interval counts in a copy of the adapter data (seeds /
## parametric contexts). Adapter rows are grouped u1..un in unit order.
.gf_tte_counts_replace <- function(x, units, mode,
                                   profile_mats = NULL, segments = NULL) {
  dat <- x$adapter_data
  intervals <- x$data$intervals
  if (mode == "parametric") {
    pars <- .gf_tte_unit_params(x, units)
  }
  for (i in seq_len(nrow(units))) {
    u <- units$unit_id[i]
    z <- intervals[intervals$unit_id == u, , drop = FALSE]
    z <- z[order(z$t_end), , drop = FALSE]
    denom <- units$denominator_n[i]
    counts <- if (mode == "seeds") {
      p <- z$count / sum(z$count)
      as.vector(stats::rmultinom(1L, denom, p))
    } else {
      d <- pars[i, "d"]; e <- pars[i, "e"]; b <- pars[i, "b"]
      g <- stats::rbinom(1L, denom, min(max(d, 0), 1))
      u01 <- stats::runif(g)
      tt <- switch(x$dist,
        loglogistic = e * (u01 / (1 - u01))^(1 / b),
        lognormal = exp(log(e) + qnorm(u01) / b),
        weibull = e * (-log(1 - u01))^(1 / b))
      finite_t <- z$t_end[is.finite(z$t_end)]
      binned <- tabulate(findInterval(tt, finite_t, left.open = TRUE) + 1L,
                         nbins = length(finite_t) + 1L)
      binned[length(binned)] <- binned[length(binned)] + (denom - g)
      binned
    }
    rows <- which(dat$unit_id == paste0("u", i))
    if (length(rows) != length(counts))
      stop("Internal adapter mismatch in ", mode, " context.",
           call. = FALSE)
    dat$count[rows] <- counts
  }
  dat
}

.gf_tte_unit_params <- function(x, units) {
  widths <- vapply(x$param_formulas, function(f)
    ncol(.gf_model_matrix(f, units)), integer(1))
  segments <- .gf_tte_segments(widths)
  out <- vapply(c("b", "d", "e"), function(p) {
    mm <- .gf_model_matrix(x$param_formulas[[p]], units)
    as.vector(mm %*% x$coef[segments[[p]]])
  }, numeric(nrow(units)))
  colnames(out) <- c("b", "d", "e")
  out[, c("d", "e", "b"), drop = FALSE]
}

.gf_resample_strata <- function(units, strata) {
  key <- interaction(units$cell, units[[strata]], drop = TRUE)
  unlist(lapply(split(units$unit_id, key), function(ids)
    sample(ids, length(ids), replace = TRUE)), use.names = FALSE)
}

.gf_permute_units <- function(units, treatment, block_col) {
  out <- units
  cols <- c(treatment, "cell")
  permute_within <- function(idx) {
    if (length(idx) < 2L) return(idx)
    idx[sample.int(length(idx))]
  }
  if (is.null(block_col)) {
    src <- permute_within(seq_len(nrow(units)))
    out[, cols] <- units[src, cols]
  } else {
    for (bl in levels(units[[block_col]])) {
      idx <- which(units[[block_col]] == bl)
      out[idx, cols] <- units[permute_within(idx), cols]
    }
  }
  out
}

## ---- internal: indices preparation ---------------------------------------

.gf_boot_prep_indices <- function(x, estimands) {
  by_unit <- x$by_unit
  all_names <- x$definitions$index
  if (is.null(estimands)) estimands <- all_names
  bad <- setdiff(estimands, all_names)
  if (length(bad))
    stop("Index/indices not in this GF_indices() object: ",
         paste(bad, collapse = ", "), ". Available: ",
         paste(all_names, collapse = ", "), ".", call. = FALSE)
  labels <- unique(by_unit$cell)
  ## keep design-cell order
  labels <- intersect(x$design$cells$cell, labels)
  estimate <- matrix(NA_real_, length(labels), length(estimands),
                     dimnames = list(labels, estimands))
  for (pi in seq_along(labels)) for (ei in seq_along(estimands)) {
    v <- by_unit[[estimands[ei]]][by_unit$cell == labels[pi]]
    v <- v[!is.na(v)]
    estimate[pi, ei] <- if (length(v)) mean(v) else NA_real_
  }
  block_col <- x$design$block
  cell_means <- function(df, cell_col = "cell") {
    v <- numeric(length(labels) * length(estimands))
    for (ei in seq_along(estimands)) for (pi in seq_along(labels)) {
      z <- df[[estimands[ei]]][df[[cell_col]] == labels[pi]]
      z <- z[!is.na(z)]
      v[(ei - 1L) * length(labels) + pi] <-
        if (length(z)) mean(z) else NA_real_
    }
    v
  }
  draw <- function(context, strata) {
    if (context == "units") {
      idx <- unlist(lapply(split(seq_len(nrow(by_unit)), by_unit$cell),
                           function(ii) sample(ii, length(ii),
                                               replace = TRUE)),
                    use.names = FALSE)
      return(cell_means(by_unit[idx, , drop = FALSE]))
    }
    if (context == "blocks") {
      blocks <- unique(by_unit[[block_col]])
      drawn <- sample(blocks, length(blocks), replace = TRUE)
      idx <- unlist(lapply(drawn, function(bl)
        which(by_unit[[block_col]] == bl)), use.names = FALSE)
      return(cell_means(by_unit[idx, , drop = FALSE]))
    }
    if (context == "strata") {
      units <- if (!is.null(x$data)) x$data$units else by_unit
      if (!strata %in% names(units))
        stop("Strata column `", strata, "` not found in the unit table.",
             call. = FALSE)
      key_df <- data.frame(unit_id = units$unit_id, cell = units$cell,
                           stratum = units[[strata]],
                           stringsAsFactors = FALSE)
      key_df <- key_df[match(by_unit$unit_id, key_df$unit_id), ]
      key <- interaction(key_df$cell, key_df$stratum, drop = TRUE)
      idx <- unlist(lapply(split(seq_len(nrow(by_unit)), key),
                           function(ii) sample(ii, length(ii),
                                               replace = TRUE)),
                    use.names = FALSE)
      return(cell_means(by_unit[idx, , drop = FALSE]))
    }
    if (context == "seeds") {
      if (is.null(x$data))
        stop("context = \"seeds\" needs the raw intervals; this ",
             "GF_indices() object predates storing them -- recompute ",
             "GF_indices().", call. = FALSE)
      return(.gf_indices_seeds_draw(x, estimands, labels))
    }
    if (context == "permutation") {
      df <- by_unit
      if (is.null(block_col)) {
        df$cell <- sample(df$cell)
      } else {
        for (bl in unique(df[[block_col]])) {
          idx <- which(df[[block_col]] == bl)
          df$cell[idx] <- sample(df$cell[idx])
        }
      }
      return(cell_means(df))
    }
    stop("Unknown context.", call. = FALSE)
  }
  jack_groups <- function(context)
    if (context == "blocks")
      split(seq_len(nrow(by_unit)), by_unit[[block_col]])
    else as.list(seq_len(nrow(by_unit)))
  n_jack <- function(context) length(jack_groups(context))
  jackknife_one <- function(context, i)
    cell_means(by_unit[-jack_groups(context)[[i]], , drop = FALSE])
  guards <- matrix(1e-3, length(labels), length(estimands),
                   dimnames = list(labels, estimands))
  for (pi in seq_along(labels)) {
    denom <- sum(by_unit$denominator_n[by_unit$cell == labels[pi]])
    if (is.finite(denom) && denom > 0) guards[pi, ] <- 0.5 / denom
  }
  list(labels = labels, estimands = estimands, estimate = estimate,
       guards = guards, draw = draw, n_jack = n_jack,
       jackknife_one = jackknife_one, source = "indices")
}

.gf_indices_seeds_draw <- function(x, estimands, labels) {
  data <- x$data; units <- data$units; intervals <- data$intervals
  rows <- lapply(units$unit_id, function(u) {
    z <- intervals[intervals$unit_id == u, , drop = FALSE]
    z <- z[order(z$t_end), , drop = FALSE]
    denom <- units$denominator_n[units$unit_id == u]
    counts <- as.vector(stats::rmultinom(1L, denom, z$count / sum(z$count)))
    finite <- is.finite(z$t_end)
    vals <- .gf_unit_indices(z$t_end[finite], counts[finite], denom,
                             x$quantile_basis)$values
    data.frame(cell = units$cell[units$unit_id == u],
               as.list(vals[estimands]), stringsAsFactors = FALSE,
               check.names = FALSE)
  })
  df <- do.call(rbind, rows)
  v <- numeric(length(labels) * length(estimands))
  for (ei in seq_along(estimands)) for (pi in seq_along(labels)) {
    z <- df[[estimands[ei]]][df$cell == labels[pi]]
    z <- z[!is.na(z)]
    v[(ei - 1L) * length(labels) + pi] <- if (length(z)) mean(z) else NA_real_
  }
  v
}

## ---- internal: vigor preparation -----------------------------------------
## Cell means of per-unit vigor indices; resampling entities are units
## (within cell), whole blocks, cell x stratum, or permuted cell labels.
## Seedlings within a unit are never resampled (pseudoreplication).

.gf_boot_prep_vigor <- function(x, estimands) {
  by_unit <- x$by_unit
  all_names <- x$definitions$index
  if (is.null(estimands)) estimands <- all_names
  bad <- setdiff(estimands, all_names)
  if (length(bad))
    stop("Vigor index/indices not in this GF_vigor() object: ",
         paste(bad, collapse = ", "), ". Available: ",
         paste(all_names, collapse = ", "), ".", call. = FALSE)
  labels <- intersect(x$design$cells$cell, unique(by_unit$cell))
  estimate <- matrix(NA_real_, length(labels), length(estimands),
                     dimnames = list(labels, estimands))
  for (pi in seq_along(labels)) for (ei in seq_along(estimands)) {
    v <- by_unit[[estimands[ei]]][by_unit$cell == labels[pi]]
    v <- v[!is.na(v)]
    estimate[pi, ei] <- if (length(v)) mean(v) else NA_real_
  }
  block_col <- x$design$block
  cell_means <- function(df, cell_col = "cell") {
    v <- numeric(length(labels) * length(estimands))
    for (ei in seq_along(estimands)) for (pi in seq_along(labels)) {
      z <- df[[estimands[ei]]][df[[cell_col]] == labels[pi]]
      z <- z[!is.na(z)]
      v[(ei - 1L) * length(labels) + pi] <-
        if (length(z)) mean(z) else NA_real_
    }
    v
  }
  draw <- function(context, strata) {
    if (context == "units") {
      idx <- unlist(lapply(split(seq_len(nrow(by_unit)),
                                 factor(by_unit$cell,
                                        levels = labels)),
                           function(ii) sample(ii, length(ii),
                                               replace = TRUE)),
                    use.names = FALSE)
      return(cell_means(by_unit[idx, , drop = FALSE]))
    }
    if (context == "blocks") {
      blocks <- unique(by_unit[[block_col]])
      drawn <- sample(blocks, length(blocks), replace = TRUE)
      idx <- unlist(lapply(drawn, function(bl)
        which(by_unit[[block_col]] == bl)), use.names = FALSE)
      return(cell_means(by_unit[idx, , drop = FALSE]))
    }
    if (context == "strata") {
      if (!strata %in% names(by_unit))
        stop("Strata column `", strata, "` not found in the vigor ",
             "unit table.", call. = FALSE)
      key <- interaction(by_unit$cell, by_unit[[strata]], drop = TRUE)
      idx <- unlist(lapply(split(seq_len(nrow(by_unit)), key),
                           function(ii) sample(ii, length(ii),
                                               replace = TRUE)),
                    use.names = FALSE)
      return(cell_means(by_unit[idx, , drop = FALSE]))
    }
    if (context == "permutation") {
      df <- by_unit
      if (is.null(block_col)) {
        df$cell <- sample(df$cell)
      } else {
        for (bl in unique(df[[block_col]])) {
          idx <- which(df[[block_col]] == bl)
          df$cell[idx] <- sample(df$cell[idx])
        }
      }
      return(cell_means(df))
    }
    stop("Context \"", context, "\" is not available for ",
         "GF_vigor() objects; use \"units\", \"blocks\", ",
         "\"strata\" or \"permutation\".", call. = FALSE)
  }
  jack_groups <- function(context)
    if (context == "blocks")
      split(seq_len(nrow(by_unit)), by_unit[[block_col]])
    else as.list(seq_len(nrow(by_unit)))
  n_jack <- function(context) length(jack_groups(context))
  jackknife_one <- function(context, i)
    cell_means(by_unit[-jack_groups(context)[[i]], , drop = FALSE])
  guards <- matrix(1e-3, length(labels), length(estimands),
                   dimnames = list(labels, estimands))
  list(labels = labels, estimands = estimands, estimate = estimate,
       guards = guards, draw = draw, n_jack = n_jack,
       jackknife_one = jackknife_one, source = "vigor")
}

.gf_boot_df <- function(x, context) {
  if (context == "parametric") return(Inf)
  units <- if (!is.null(x$data)) x$data$units else x$by_unit
  if (context == "blocks" && !is.null(x$design$block))
    return(length(unique(units[[x$design$block]])) - 1L)
  min(table(units$cell)) - 1L
}

## ---- internal: few-blocks warning (centralised, Fase B) -----------------
## Whole-block resampling with fewer than 8 blocks rests on very few
## resampling entities; every path that resolves to context "blocks"
## (explicit or via "auto": GF_bootstrap(), GF_tte(), GF_compare(),
## GF_hydrothermal(), GF_vigor()) issues this same warning and records
## it in the object's $warnings. Returns NULL when not applicable.

.gf_n_blocks <- function(units, block_col) {
  if (is.null(block_col) || is.null(units) ||
      !block_col %in% names(units)) return(NA_integer_)
  length(unique(units[[block_col]]))
}

.gf_few_blocks_warning <- function(n_blocks) {
  if (length(n_blocks) != 1L || is.na(n_blocks) || n_blocks >= 8L)
    return(NULL)
  sprintf(paste0(
    "Only %d block(s) (< 8): whole-block bootstrap intervals rest on ",
    "very few resampling entities (t df = %d) and are fragile; ",
    "interpret with that caveat and prefer more blocks in future ",
    "assays. The resampling context is unchanged (blocks are still ",
    "resampled whole, preserving the pairing)."),
    n_blocks, max(n_blocks - 1L, 0L))
}
