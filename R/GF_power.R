#' Power and sample size for germination assays, by simulation
#'
#' Simulation-based power / precision planning for a two-cell
#' germination assay (reference vs comparator): how many experimental
#' units per cell, seeds per unit and how long an assay are needed to
#' detect a declared effect on the germinable fraction \eqn{d}, the
#' median germination time \eqn{e} (T50) or the absolute probability
#' \eqn{P(t)} of germinating by a declared time -- or to estimate the
#' contrast with a declared precision. The simulation uses known
#' truth (log-logistic event times with a never-germinating fraction
#' and between-unit heterogeneity, interval censoring on the declared
#' inspection grid), reusing the Phase 4 coverage-simulation design.
#'
#' @details
#' \strong{Truth.} Reference cell: germinable fraction \code{d},
#' median \code{e}, shape \code{b}. Comparator: \eqn{d + }
#' \code{delta_d} and/or \eqn{e \times} \code{ratio_e} (declare at
#' least one effect, or a null effect for type-I-error checks).
#' Between-unit heterogeneity: unit germinable fractions vary on the
#' logit scale with SD \code{sd_logit_d} and unit medians on the log
#' scale with SD \code{sd_log_e}; seeds within a unit are then
#' exchangeable given the unit -- the unit, not the seed, is the
#' replicate, and adding seeds cannot substitute for units when
#' heterogeneity is present. Truth can also start from a [GF_tte()]
#' fit (\code{fit}): the first two cells/profiles supply \code{d},
#' \code{e}, \code{b}, and \code{sd_logit_d} is estimated by moments
#' from the unit final proportions (between-unit variance on the
#' logit scale minus mean binomial sampling variance, truncated at
#' zero; recorded in the object). \code{sd_log_e} is not estimated
#' from the fit and must be declared if wanted.
#'
#' \strong{Decision rule} (\code{method}):
#' \describe{
#'   \item{\code{"sandwich"} (default)}{Fit the saturated
#'     interval-censored model (\eqn{b}, \eqn{d}, \eqn{e} by cell,
#'     orchestrating \code{drcte::drmte()} through the same adapter
#'     as [GF_tte()]) and test the contrast on the inference scale
#'     (logit for \eqn{d}/\eqn{P(t)}, log for \eqn{e}) with a
#'     cluster-robust sandwich SE by experimental unit and a
#'     \eqn{t} critical value with \eqn{2 \times} units-per-cell
#'     \eqn{- 2} degrees of freedom. One fit per replicate.}
#'   \item{\code{"bootstrap"}}{Same fit, but the interval is the
#'     t-inflated unit-bootstrap interval of [GF_compare()] with
#'     \code{B} inner resamples per replicate; reject when it
#'     excludes zero. Much more expensive (\code{B} refits per
#'     replicate) -- the cost is recorded per scenario.}
#'   \item{\code{"unit_t"}}{Welch two-sample t test between units on
#'     the per-unit final germinated proportion (for \eqn{d}/\eqn{P(t)}
#'     estimands; note this tests \eqn{P(t_{end})}, not the model
#'     \eqn{d}) or on log mean germination time (for \eqn{e}).
#'     Works without \pkg{drcte}; a planning approximation, not the
#'     primary analysis.}
#' }
#' With \code{criterion = "precision"} the success event is instead
#' that the interval half-width on the natural scale is at most
#' \code{target_halfwidth} (sandwich/bootstrap methods).
#'
#' \strong{Failures and Monte Carlo error.} Fit/bootstrap failures
#' are counted per scenario (\code{n_failed}) and are \emph{not}
#' hidden: the headline \code{power} is rejections / \code{NREP}
#' with failed replicates counted as non-rejections (the
#' planning-relevant, conservative rule, declared in the object),
#' and \code{power_conditional} (rejections / successful replicates)
#' is reported alongside. Every power estimate carries a
#' Clopper--Pearson Monte Carlo interval. Elapsed time and seconds
#' per replicate are recorded per scenario, with the total number of
#' model fits the grid implies, so the computational cost is known
#' before scaling up.
#'
#' @param d,e,b Reference-cell truth: germinable fraction, median
#'   germination time of the germinable fraction, log-logistic shape.
#'   Ignored (with a recorded note) when \code{fit} is supplied
#'   unless explicitly given.
#' @param fit Optional \code{germinaFlow_tte} object; truth starts
#'   from its first two cells/profiles (reference = first,
#'   comparator = second, before applying the declared effect -- set
#'   \code{delta_d = 0}/\code{ratio_e = 1} to plan around the fitted
#'   difference itself via \code{use_fitted_difference = TRUE}).
#' @param delta_d Additive effect on the germinable fraction
#'   (comparator \eqn{d + } \code{delta_d}, must stay in (0, 1)).
#' @param ratio_e Multiplicative effect on the median
#'   (comparator \eqn{e \times} \code{ratio_e}).
#' @param use_fitted_difference With \code{fit}, plan for the fitted
#'   difference between the first two cells instead of a declared
#'   effect.
#' @param estimand Contrast tested: \code{"d"}, \code{"e"} or
#'   \code{"P(t)"} (default: \code{"d"} if \code{delta_d} is given,
#'   else \code{"e"}).
#' @param t_eval Time for the \code{"P(t)"} estimand.
#' @param units_per_cell,seeds_per_unit,duration Scenario grid:
#'   experimental units per cell, seeds per unit, and assay duration
#'   (last inspection; inspections are \code{inspection_times} scaled
#'   to end at \code{duration}, or daily when
#'   \code{inspection_times} is \code{NULL}). The full factorial grid
#'   is simulated.
#' @param inspection_times Optional inspection grid for the longest
#'   duration; shorter durations truncate it.
#' @param sd_logit_d,sd_log_e Between-unit heterogeneity SDs (logit
#'   \eqn{d}, log \eqn{e}).
#' @param alpha Two-sided significance level.
#' @param conf.level Interval level for the precision criterion.
#' @param criterion \code{"power"} (default) or \code{"precision"}.
#' @param target_power Power the recommendation must reach.
#' @param target_halfwidth Half-width target for
#'   \code{criterion = "precision"} (natural scale of the contrast:
#'   proportion for \eqn{d}/\eqn{P(t)}, ratio units are not used --
#'   for \eqn{e} the half-width is on the log-ratio scale).
#' @param method Decision rule; see Details.
#' @param NREP Simulation replicates per scenario.
#' @param B Inner bootstrap replicates for
#'   \code{method = "bootstrap"}.
#' @param seed Simulation seed (recorded; caller's RNG restored).
#' @param parallel,workers Optional parallel replicates (Fase F):
#'   `parallel = FALSE` (default) runs serially and needs no backend.
#'   `parallel = TRUE` maps the `NREP` replicates of each scenario
#'   over `workers` base-R `parallel` workers (forked `mclapply` on
#'   Unix-alikes, a PSOCK cluster on Windows; `workers = NULL` uses
#'   physical cores minus one). Per-replicate seeds are pre-generated
#'   in the master process (one per scenario x replicate) and each
#'   replicate -- simulation plus decision rule, including the inner
#'   bootstrap of `method = "bootstrap"`, which stays serial inside
#'   the replicate -- starts from its own seed in both modes, so
#'   serial and parallel runs with the same `seed` give `identical()`
#'   power tables except the elapsed-time columns. The backend/
#'   workers actually used and the per-replicate seeds are recorded
#'   (`$parallel`, `$replicate_seeds`). On Windows the workers load
#'   the installed `germinaFlow`, which must be the same version as
#'   this session (checked).
#'
#' @return An object of class \code{germinaFlow_power}: list with
#'   \code{table} (one row per scenario: grid values, \code{NREP},
#'   \code{n_success}, \code{n_failed}, \code{n_reject},
#'   \code{power} with Monte Carlo interval,
#'   \code{power_conditional}, mean estimate/half-width, elapsed
#'   seconds and seconds per replicate), \code{recommendation}
#'   (smallest scenario reaching \code{target_power} -- ordered by
#'   units, then seeds, then duration -- or \code{NA} with a note),
#'   \code{truth} (declared/fitted truth and effects),
#'   \code{decision} (method, estimand, scale, alpha, failure rule),
#'   \code{cost} (total fits implied and elapsed), \code{parallel}
#'   (execution record: backend actually used and workers),
#'   \code{replicate_seeds} (pre-generated per scenario x replicate
#'   seeds), \code{warnings} and \code{call}.
#'
#' @references
#' Onofri, A., Mesgaran, M. B. & Ritz, C. (2022). A unified framework
#' for the analysis of germination, emergence, and other
#' time-to-event data in weed science. \emph{Weed Science} 70(3):
#' 259--271. \doi{10.1017/wsc.2022.8}
#'
#' @examplesIf requireNamespace("drcte", quietly = TRUE)
#' ## ---- Example 1 (ecological / dormancy): how many dishes to
#' ## detect delta_d = 0.15 when dormancy keeps d low and dishes
#' ## heterogeneous? Small NREP for speed; increase for planning.
#' pow_eco <- GF_power(d = 0.45, e = 6, b = 2.5, delta_d = 0.15,
#'                     units_per_cell = c(4, 8), seeds_per_unit = 25,
#'                     duration = 14, sd_logit_d = 0.5,
#'                     NREP = 40, seed = 1)
#' pow_eco
#'
#' ## ---- Example 2 (agronomic): seed-lot comparison, faster
#' ## germination (ratio_e = 0.75) as the effect, unit-level t
#' ## planning approximation over a wider grid (no engine fits).
#' pow_agro <- GF_power(d = 0.9, e = 4.5, b = 3.5, ratio_e = 0.75,
#'                      estimand = "e",
#'                      units_per_cell = c(4, 6, 8),
#'                      seeds_per_unit = c(25, 50), duration = 10,
#'                      sd_logit_d = 0.4, sd_log_e = 0.15,
#'                      method = "unit_t", NREP = 200, seed = 2)
#' pow_agro$table[, c("units_per_cell", "seeds_per_unit", "power",
#'                    "mc_lower", "mc_upper", "n_failed")]
#' pow_agro$recommendation
#'
#' ## ---- Example 3 (diagnostic, known truth): null effect -- the
#' ## rejection rate should be near alpha = 0.05, and a short assay
#' ## confounds d with speed (compare duration 7 vs 14).
#' pow_diag <- GF_power(d = 0.7, e = 5, b = 3, delta_d = 0,
#'                      estimand = "d",
#'                      units_per_cell = 6, seeds_per_unit = 50,
#'                      duration = c(7, 14), sd_logit_d = 0.5,
#'                      NREP = 40, seed = 3)
#' pow_diag$table[, c("duration", "power", "mc_lower", "mc_upper",
#'                    "mean_estimate", "n_failed")]
#'
#' @export
GF_power <- function(d = NULL, e = NULL, b = NULL, fit = NULL,
                     delta_d = NULL, ratio_e = NULL,
                     use_fitted_difference = FALSE,
                     estimand = NULL, t_eval = NULL,
                     units_per_cell = c(4L, 6L, 8L),
                     seeds_per_unit = 50L, duration = 14,
                     inspection_times = NULL,
                     sd_logit_d = 0, sd_log_e = 0,
                     alpha = 0.05, conf.level = 0.95,
                     criterion = c("power", "precision"),
                     target_power = 0.8, target_halfwidth = NULL,
                     method = c("sandwich", "bootstrap", "unit_t"),
                     NREP = 200L, B = 99L, seed = NULL,
                     parallel = FALSE, workers = NULL) {
  criterion <- match.arg(criterion); method <- match.arg(method)
  par_spec <- .gf_parallel_spec(parallel, workers)
  call <- match.call()
  warns <- character()
  if (method != "unit_t" &&
      !requireNamespace("drcte", quietly = TRUE))
    stop("GF_power(method = \"", method, "\") needs the suggested ",
         "package 'drcte', which is not installed. Install it with ",
         "install.packages(\"drcte\"), or use method = \"unit_t\" ",
         "(unit-level planning approximation, no engine).",
         call. = FALSE)
  if (alpha <= 0 || alpha >= 1)
    stop("`alpha` must be in (0, 1).", call. = FALSE)
  if (conf.level <= 0 || conf.level >= 1)
    stop("`conf.level` must be in (0, 1).", call. = FALSE)
  if (length(NREP) != 1L || is.na(NREP) || NREP < 10)
    stop("`NREP` must be a single integer >= 10.", call. = FALSE)
  NREP <- as.integer(NREP)
  if (method == "bootstrap" && (length(B) != 1L || is.na(B) || B < 20))
    stop("`B` must be a single integer >= 20 for the inner ",
         "bootstrap.", call. = FALSE)
  B <- as.integer(B)
  if (any(units_per_cell < 2) || any(units_per_cell !=
                                     round(units_per_cell)))
    stop("`units_per_cell` must be integers >= 2 (the experimental ",
         "unit is the replicate).", call. = FALSE)
  if (any(seeds_per_unit < 5) || any(seeds_per_unit !=
                                     round(seeds_per_unit)))
    stop("`seeds_per_unit` must be integers >= 5.", call. = FALSE)
  if (any(duration <= 0) || any(!is.finite(duration)))
    stop("`duration` must be positive.", call. = FALSE)
  if (sd_logit_d < 0 || sd_log_e < 0)
    stop("Heterogeneity SDs must be >= 0.", call. = FALSE)
  if (criterion == "precision") {
    if (is.null(target_halfwidth) || target_halfwidth <= 0)
      stop("criterion = \"precision\" needs a positive ",
           "`target_halfwidth`.", call. = FALSE)
    if (method == "unit_t")
      stop("criterion = \"precision\" needs method = \"sandwich\" or ",
           "\"bootstrap\" (an interval for the model contrast).",
           call. = FALSE)
  }

  ## ---- truth -------------------------------------------------------------
  truth_source <- "declared"
  fitted_diff <- NULL
  if (!is.null(fit)) {
    if (!inherits(fit, "germinaFlow_tte"))
      stop("`fit` must be a germinaFlow_tte object from GF_tte().",
           call. = FALSE)
    labels <- .gf_tte_labels(fit)
    if (length(labels) < 2L)
      stop("`fit` has only one cell/profile; GF_power() plans a ",
           "two-cell comparison.", call. = FALSE)
    mat <- .gf_tte_estimand_matrix(fit)
    if (is.null(d)) d <- mat[1L, "d"]
    if (is.null(e)) e <- mat[1L, "e"]
    if (is.null(b)) b <- mat[1L, "b"]
    fitted_diff <- list(d_ref = mat[1L, "d"], d_comp = mat[2L, "d"],
                        e_ref = mat[1L, "e"], e_comp = mat[2L, "e"],
                        labels = labels[1:2])
    truth_source <- sprintf(
      "GF_tte() fit, reference cell %s (comparator %s)",
      labels[1L], labels[2L])
    if (missing(sd_logit_d) || sd_logit_d == 0) {
      units <- fit$data$units
      p <- units$n_germinated / units$denominator_n
      p_clip <- pmin(pmax(p, 0.5 / units$denominator_n),
                     1 - 0.5 / units$denominator_n)
      z <- log(p_clip / (1 - p_clip))
      binom_var <- mean(1 / (units$denominator_n * p_clip *
                             (1 - p_clip)))
      ## remove cell means before pooling
      zc <- z - ave(z, units$cell, FUN = mean)
      var_between <- max(stats::var(zc) - binom_var, 0)
      sd_logit_d <- sqrt(var_between)
      warns <- c(warns, sprintf(
        "sd_logit_d estimated by moments from the fitted assay's unit final proportions: %.3f (between-unit logit variance minus mean binomial sampling variance, truncated at 0). Declare sd_logit_d to override.",
        sd_logit_d))
    }
  }
  if (is.null(d) || is.null(e) || is.null(b))
    stop("Declare the reference truth with `d`, `e` and `b`, or ",
         "supply a GF_tte() `fit`.", call. = FALSE)
  if (d <= 0 || d >= 1 || e <= 0 || b <= 0)
    stop("Truth must satisfy 0 < d < 1, e > 0, b > 0.",
         call. = FALSE)
  if (use_fitted_difference) {
    if (is.null(fitted_diff))
      stop("use_fitted_difference = TRUE needs a GF_tte() `fit`.",
           call. = FALSE)
    delta_d <- fitted_diff$d_comp - fitted_diff$d_ref
    ratio_e <- fitted_diff$e_comp / fitted_diff$e_ref
    d <- fitted_diff$d_ref; e <- fitted_diff$e_ref
  }
  delta_supplied <- !is.null(delta_d)
  if (is.null(delta_d) && is.null(ratio_e))
    stop("Declare an effect: `delta_d` and/or `ratio_e` (0 / 1 ",
         "for a null/type-I check), or use_fitted_difference = ",
         "TRUE with a fit.", call. = FALSE)
  if (is.null(delta_d)) delta_d <- 0
  if (is.null(ratio_e)) ratio_e <- 1
  d_comp <- d + delta_d; e_comp <- e * ratio_e
  if (d_comp <= 0 || d_comp >= 1)
    stop("Comparator d = ", d, " + delta_d ", delta_d, " = ",
         d_comp, " is outside (0, 1).", call. = FALSE)
  if (ratio_e <= 0)
    stop("`ratio_e` must be positive.", call. = FALSE)
  if (is.null(estimand))
    estimand <- if (delta_supplied || delta_d != 0) "d" else "e"
  if (!estimand %in% c("d", "e", "P(t)"))
    stop("`estimand` must be \"d\", \"e\" or \"P(t)\".", call. = FALSE)
  if (estimand == "P(t)" && (is.null(t_eval) || t_eval <= 0))
    stop("estimand = \"P(t)\" needs a positive `t_eval`.",
         call. = FALSE)
  if (delta_d == 0 && ratio_e == 1)
    warns <- c(warns, paste0(
      "Null effect declared (delta_d = 0, ratio_e = 1): the ",
      "rejection rate estimates the type-I error, not power."))
  if (sd_logit_d == 0 && sd_log_e == 0)
    warns <- c(warns, paste0(
      "No between-unit heterogeneity declared (sd_logit_d = ",
      "sd_log_e = 0): power will be optimistic for real assays, ",
      "where dishes/rolls differ. Declare heterogeneity from a ",
      "pilot assay or a GF_tte() fit."))

  grid <- expand.grid(units_per_cell = as.integer(units_per_cell),
                      seeds_per_unit = as.integer(seeds_per_unit),
                      duration = duration)
  grid <- grid[order(grid$units_per_cell, grid$seeds_per_unit,
                     grid$duration), , drop = FALSE]
  rownames(grid) <- NULL
  fits_per_rep <- switch(method, sandwich = 1L,
                         bootstrap = 1L + B, unit_t = 0L)
  total_fits <- nrow(grid) * NREP * fits_per_rep
  if (total_fits > 20000L)
    warns <- c(warns, sprintf(
      "This grid implies %d engine fits (%d scenarios x NREP %d x %d fits/replicate); expect a long run. Reduce the grid/NREP/B or use method = \"unit_t\" for screening.",
      total_fits, nrow(grid), NREP, fits_per_rep))

  restore <- .gf_seed_guard(seed)
  on.exit(restore(), add = TRUE)
  ## Fase F: one pre-generated seed per scenario x replicate, drawn
  ## in the master before any replicate runs; each replicate starts
  ## with set.seed() of its own seed in both modes, so serial and
  ## parallel tables are identical() apart from elapsed times.
  replicate_seeds <- matrix(.gf_replicate_seeds(nrow(grid) * NREP),
                            nrow = nrow(grid), ncol = NREP)
  t_start_all <- Sys.time()
  rows <- list()
  for (gi in seq_len(nrow(grid))) {
    nu <- grid$units_per_cell[gi]; ns <- grid$seeds_per_unit[gi]
    dur <- grid$duration[gi]
    times <- if (is.null(inspection_times)) seq_len(floor(dur))
             else inspection_times[inspection_times <= dur]
    if (!length(times) || max(times) < dur)
      times <- sort(unique(c(times, dur)))
    t0 <- Sys.time()
    n_reject <- 0L; n_success <- 0L; n_failed <- 0L; n_retries <- 0L
    ests <- numeric(); halfwidths <- numeric()
    decide_one <- function(rep) {
      sim <- .gf_power_simulate(nu, ns, times, d, d_comp, e, e_comp,
                                b, sd_logit_d, sd_log_e)
      tryCatch(
        .gf_power_decide(sim, method, estimand, t_eval, alpha,
                         conf.level, criterion, target_halfwidth, B),
        error = function(e) NULL)
    }
    mapped <- .gf_map_replicates(replicate_seeds[gi, ], decide_one,
                                 par_spec)
    for (rep in seq_len(NREP)) {
      res <- mapped[[rep]]$value
      if (!is.null(res) && !is.null(res$retries))
        n_retries <- n_retries + res$retries
      if (is.null(res) || !isTRUE(res$success)) {
        n_failed <- n_failed + 1L
        next
      }
      n_success <- n_success + 1L
      if (isTRUE(res$reject)) n_reject <- n_reject + 1L
      ests <- c(ests, res$estimate)
      halfwidths <- c(halfwidths, res$halfwidth)
    }
    elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    power <- n_reject / NREP
    mc <- .gf_clopper_pearson(n_reject, NREP, conf.level)
    rows[[gi]] <- data.frame(
      units_per_cell = nu, seeds_per_unit = ns, duration = dur,
      n_inspections = length(times), NREP = NREP,
      n_success = n_success, n_failed = n_failed,
      n_retries = n_retries,
      n_reject = n_reject, power = power,
      mc_lower = mc[1L], mc_upper = mc[2L],
      power_conditional = if (n_success) n_reject / n_success
                          else NA_real_,
      mean_estimate = if (length(ests)) mean(ests) else NA_real_,
      mean_halfwidth = if (length(halfwidths))
        mean(halfwidths, na.rm = TRUE) else NA_real_,
      elapsed_secs = elapsed,
      secs_per_rep = elapsed / NREP,
      stringsAsFactors = FALSE)
  }
  table <- do.call(rbind, rows); rownames(table) <- NULL
  total_elapsed <- as.numeric(difftime(Sys.time(), t_start_all,
                                       units = "secs"))
  if (any(table$n_failed > 0))
    warns <- c(warns, sprintf(
      "Fit/decision failures in %d scenario(s) (max %d of %d replicates); headline power counts failures as non-rejections (declared rule), power_conditional excludes them.",
      sum(table$n_failed > 0), max(table$n_failed), NREP))

  target <- if (criterion == "power") target_power else target_power
  hit <- which(table$power >= target)
  recommendation <- if (length(hit)) {
    r <- table[hit[1L], ]
    list(units_per_cell = r$units_per_cell,
         seeds_per_unit = r$seeds_per_unit, duration = r$duration,
         power = r$power, mc_lower = r$mc_lower,
         mc_upper = r$mc_upper,
         note = sprintf(
           "Smallest scenario (ordered by units, then seeds, then duration) reaching %s >= %.2f; Monte Carlo interval [%.3f, %.3f] -- confirm with larger NREP before committing resources.",
           if (criterion == "power") "power" else "precision success rate",
           target, r$mc_lower, r$mc_upper))
  } else list(units_per_cell = NA_integer_,
              seeds_per_unit = NA_integer_, duration = NA_real_,
              power = NA_real_, mc_lower = NA_real_,
              mc_upper = NA_real_,
              note = sprintf(
                "No scenario in the grid reaches %s >= %.2f; extend units_per_cell (units, not seeds, when heterogeneity is present), duration, or reconsider the effect size.",
                if (criterion == "power") "power" else "precision success rate",
                target))

  for (w in warns) warning(w, call. = FALSE)
  structure(
    list(table = table, recommendation = recommendation,
         truth = list(source = truth_source, d_ref = d,
                      d_comp = d_comp, e_ref = e, e_comp = e_comp,
                      b = b, delta_d = delta_d, ratio_e = ratio_e,
                      sd_logit_d = sd_logit_d,
                      sd_log_e = sd_log_e,
                      fitted_difference = fitted_diff),
         decision = list(
           method = method, estimand = estimand, t_eval = t_eval,
           scale = if (estimand == "e") "log" else "logit",
           alpha = alpha, conf.level = conf.level,
           criterion = criterion, target_power = target_power,
           target_halfwidth = target_halfwidth,
           B = if (method == "bootstrap") B else 0L,
           failure_rule = paste0(
             "headline power = rejections / NREP with failed ",
             "replicates counted as non-rejections; ",
             "power_conditional = rejections / successful ",
             "replicates")),
         cost = list(scenarios = nrow(grid), NREP = NREP,
                     fits_per_replicate = fits_per_rep,
                     total_fits_implied = total_fits,
                     elapsed_secs = total_elapsed),
         seed = seed, parallel = par_spec,
         replicate_seeds = replicate_seeds,
         warnings = warns, call = call),
    class = "germinaFlow_power")
}

#' @export
print.germinaFlow_power <- function(x, ...) {
  cat("germinaFlow power simulation (estimand: ",
      x$decision$estimand, "; method: ", x$decision$method,
      "; criterion: ", x$decision$criterion,
      "; alpha = ", x$decision$alpha, ")\n", sep = "")
  cat(sprintf(
    "  truth: d %.3f -> %.3f, e %.3g -> %.3g, b %.3g; heterogeneity sd_logit_d = %.3f, sd_log_e = %.3f (%s)\n",
    x$truth$d_ref, x$truth$d_comp, x$truth$e_ref, x$truth$e_comp,
    x$truth$b, x$truth$sd_logit_d, x$truth$sd_log_e,
    x$truth$source))
  print(x$table[, c("units_per_cell", "seeds_per_unit", "duration",
                    "power", "mc_lower", "mc_upper", "n_failed",
                    "secs_per_rep")], row.names = FALSE)
  cat("  recommendation:", x$recommendation$note, "\n")
  if (!is.null(x$parallel))
    cat(sprintf("  execution: %s (workers = %d)\n",
                x$parallel$backend, x$parallel$workers))
  cat(sprintf("  cost: %d scenarios x NREP %d, %d fits implied, %.1f s elapsed; seed = %s\n",
              x$cost$scenarios, x$cost$NREP,
              x$cost$total_fits_implied, x$cost$elapsed_secs,
              if (is.null(x$seed)) "NULL" else x$seed))
  if (length(x$warnings)) {
    cat("  warnings:\n")
    for (w in x$warnings) cat("    -", w, "\n")
  }
  invisible(x)
}

## ---- internal -------------------------------------------------------------

.gf_clopper_pearson <- function(k, n, conf.level) {
  a <- 1 - conf.level
  lo <- if (k == 0) 0 else stats::qbeta(a / 2, k, n - k + 1)
  hi <- if (k == n) 1 else stats::qbeta(1 - a / 2, k + 1, n - k)
  c(lo, hi)
}

## Simulate one two-cell assay in adapter format + per-unit summaries.
.gf_power_simulate <- function(nu, ns, times, d_ref, d_comp, e_ref,
                               e_comp, b, sd_logit_d, sd_log_e) {
  dur <- max(times)
  pieces <- list(); unit_rows <- list(); k <- 0L
  for (cell in c("A", "B")) {
    d_cell <- if (cell == "A") d_ref else d_comp
    e_cell <- if (cell == "A") e_ref else e_comp
    for (u in seq_len(nu)) {
      k <- k + 1L
      d_u <- plogis(qlogis(d_cell) + stats::rnorm(1L, 0, sd_logit_d))
      e_u <- e_cell * exp(stats::rnorm(1L, 0, sd_log_e))
      g <- stats::rbinom(1L, ns, d_u)
      uu <- stats::runif(g)
      tt <- e_u * (uu / (1 - uu))^(1 / b)
      cnt <- tabulate(findInterval(tt[tt <= dur], c(0, times)),
                      nbins = length(times))
      pieces[[k]] <- data.frame(
        unit_id = paste0("u", k), cell = factor(cell,
                                                levels = c("A", "B")),
        count = c(cnt, ns - sum(cnt)),
        t_start = c(0, times), t_end = c(times, Inf),
        stringsAsFactors = FALSE)
      unit_rows[[k]] <- data.frame(
        cell = cell, final_prop = sum(cnt) / ns,
        mgt = if (sum(cnt) > 0) sum(cnt * times) / sum(cnt)
              else NA_real_,
        stringsAsFactors = FALSE)
    }
  }
  list(dat = do.call(rbind, pieces),
       units = do.call(rbind, unit_rows), nu = nu, times = times)
}

.gf_power_contrast <- function(cf, estimand, t_eval) {
  ## cf order from the saturated adapter: b:A b:B d:A d:B e:A e:B
  b <- cf[1:2]; d <- cf[3:4]; e <- cf[5:6]
  val <- switch(estimand,
    d = log(d / (1 - d)),
    e = log(e),
    `P(t)` = {
      p <- d * plogis(b * (log(t_eval) - log(e)))
      log(p / (1 - p))
    })
  list(delta = unname(val[2L] - val[1L]),
       natural = switch(estimand,
         d = unname(d[2L] - d[1L]),
         e = unname(e[2L] / e[1L]),
         `P(t)` = unname(
           (d * plogis(b * (log(t_eval) - log(e))))[2L] -
           (d * plogis(b * (log(t_eval) - log(e))))[1L])))
}

.gf_power_decide <- function(sim, method, estimand, t_eval, alpha,
                             conf.level, criterion,
                             target_halfwidth, B) {
  if (method == "unit_t") {
    y <- if (estimand == "e") log(sim$units$mgt)
         else sim$units$final_prop
    y_a <- y[sim$units$cell == "A"]; y_b <- y[sim$units$cell == "B"]
    y_a <- y_a[is.finite(y_a)]; y_b <- y_b[is.finite(y_b)]
    if (length(y_a) < 2L || length(y_b) < 2L ||
        (sd(y_a) == 0 && sd(y_b) == 0))
      return(list(success = FALSE))
    tt <- stats::t.test(y_b, y_a)
    return(list(success = TRUE, reject = tt$p.value < alpha,
                estimate = unname(mean(y_b) - mean(y_a)),
                halfwidth = unname((tt$conf.int[2L] -
                                    tt$conf.int[1L]) / 2)))
  }
  formulas <- list(b = ~0 + cell, d = ~0 + cell, e = ~0 + cell)
  fit_res <- .gf_drmte_adapter(sim$dat, formulas, "loglogistic",
                               pure_cell = TRUE, cells = c("A", "B"),
                               upper_d = 1)
  cf <- coef(fit_res$fit)
  if (length(cf) != 6L || any(!is.finite(cf)))
    return(list(success = FALSE))
  con <- .gf_power_contrast(cf, estimand, t_eval)
  df_t <- 2L * sim$nu - 2L
  if (method == "sandwich") {
    sm <- tryCatch(suppressWarnings(
      summary(fit_res$fit, units = sim$dat$unit_id)),
      error = function(e) NULL)
    if (is.null(sm) || !is.matrix(sm$varMat) ||
        any(!is.finite(diag(sm$varMat))) ||
        any(diag(sm$varMat) <= 0))
      return(list(success = FALSE))
    grad <- numeric(6L)
    for (j in 1:6) {
      h <- 1e-6 * max(1, abs(cf[j]))
      up <- cf; up[j] <- up[j] + h
      dn <- cf; dn[j] <- dn[j] - h
      grad[j] <- (.gf_power_contrast(up, estimand, t_eval)$delta -
                  .gf_power_contrast(dn, estimand, t_eval)$delta) /
        (2 * h)
    }
    se <- sqrt(max(as.numeric(t(grad) %*% sm$varMat %*% grad), 0))
    if (!is.finite(se) || se <= 0) return(list(success = FALSE))
    crit <- qt(1 - alpha / 2, df_t)
    half <- crit * se
    reject <- if (criterion == "precision") {
      ## natural-scale half-width: delta method on the natural
      ## contrast for d/P(t); log-ratio half-width for e.
      if (estimand == "e") half <= target_halfwidth
      else {
        grad_n <- numeric(6L)
        for (j in 1:6) {
          h <- 1e-6 * max(1, abs(cf[j]))
          up <- cf; up[j] <- up[j] + h
          dn <- cf; dn[j] <- dn[j] - h
          grad_n[j] <-
            (.gf_power_contrast(up, estimand, t_eval)$natural -
             .gf_power_contrast(dn, estimand, t_eval)$natural) /
            (2 * h)
        }
        se_n <- sqrt(max(as.numeric(t(grad_n) %*% sm$varMat %*%
                                    grad_n), 0))
        qt(1 - (1 - conf.level) / 2, df_t) * se_n <=
          target_halfwidth
      }
    } else abs(con$delta) / se > crit
    return(list(success = TRUE, reject = reject,
                estimate = con$natural, halfwidth = half))
  }
  ## bootstrap method: inner unit resampling within cell; refits use
  ## the same multi-start retry as GF_tte() (Fase B), counted here.
  deltas <- numeric(); naturals <- numeric(); retries <- 0L
  unit_ids <- unique(sim$dat$unit_id)
  cell_of <- sim$dat$cell[match(unit_ids, sim$dat$unit_id)]
  for (i in seq_len(B)) {
    drawn <- unlist(lapply(split(unit_ids, cell_of), function(ii)
      sample(ii, length(ii), replace = TRUE)), use.names = FALSE)
    dat_i <- do.call(rbind, lapply(seq_along(drawn), function(j) {
      z <- sim$dat[sim$dat$unit_id == drawn[j], , drop = FALSE]
      z$unit_id <- paste0("u", j); z
    }))
    out_i <- .gf_tte_refit(
      dat_i, formulas, "loglogistic", pure_cell = TRUE,
      cells = c("A", "B"), upper_d = 1, start = cf,
      validate = function(cf_i) {
        if (length(cf_i) != 6L) return(NULL)
        con_i <- .gf_power_contrast(cf_i, estimand, t_eval)
        if (!is.finite(con_i$delta) || !is.finite(con_i$natural))
          return(NULL)
        con_i
      })
    retries <- retries + out_i$retries
    if (!out_i$ok) next
    deltas <- c(deltas, out_i$value$delta)
    naturals <- c(naturals, out_i$value$natural)
  }
  if (length(deltas) < 20L)
    return(list(success = FALSE, retries = retries))
  crit <- qt(1 - alpha / 2, df_t)
  half <- crit * sd(deltas)
  reject <- if (criterion == "precision") {
    half_n <- if (estimand == "e") half
              else qt(1 - (1 - conf.level) / 2, df_t) * sd(naturals)
    half_n <= target_halfwidth
  } else abs(con$delta) > half
  list(success = TRUE, reject = reject, estimate = con$natural,
       halfwidth = half, retries = retries)
}
