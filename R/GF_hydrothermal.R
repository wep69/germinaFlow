#' Hydrotime, thermal-time and hydrothermal-time models with declared design
#'
#' Fits one-step hydro/thermal/hydrothermal-time-to-event models
#' (Bradford 2002; Onofri et al. 2018) by orchestrating the validated
#' \pkg{drcSeedGerm} model functions through \code{drcte::drmte()} with
#' partial counts per inspection interval -- never \code{drc::drm()} on
#' cumulative proportions, which would ignore interval censoring. The
#' germinaFlow layer adds what the engines do not provide (Phase 1 gap
#' L6): data-derived starting values with a recorded derivation,
#' declared physiological bounds, documented alternative starts when a
#' fit fails (failures are recorded, never hidden), identifiability
#' guards, and bootstrap confidence intervals resampling experimental
#' units (whole blocks when the declared design is blocked), so seeds
#' within a unit are never treated as inferential replicates.
#'
#' @details
#' \strong{Models} (\code{model} argument; engine function in
#' parentheses). All are fitted to the partial interval counts of a
#' [GF_data()] object, with temperature and/or water potential as
#' unit-level columns (constant within unit, retained by [GF_data()]
#' in \code{x$units}):
#' \describe{
#'   \item{\code{"hydrotime"}}{\code{drcSeedGerm::HTE1()}: truncated
#'     log-logistic germination time; maximum germinable fraction
#'     \eqn{d(\Psi) = G[1 - \exp(-(\Psi - \Psi_b)/\sigma_{\Psi_b})]}
#'     (shifted exponential) and median rate
#'     \eqn{GR_{50} = (\Psi - \Psi_b)/\theta_H}. Parameters
#'     \code{G}, \code{Psib}, \code{sigmaPsib}, \code{thetaH},
#'     \code{b}.}
#'   \item{\code{"hydrotime_normal"}}{\code{drcSeedGerm::HTnorm()}:
#'     Bradford's normal distribution of base water potential,
#'     \eqn{P(t) = \Phi((\Psi - \theta_H/t - \Psi_{b(50)}) /
#'     \sigma_{\Psi_b})}. Parameters \code{ThetaH}, \code{Psib50},
#'     \code{sigmaPsib}. No separate germinable-fraction parameter:
#'     the plateau at \eqn{\Psi} is
#'     \eqn{\Phi((\Psi - \Psi_{b(50)})/\sigma_{\Psi_b})}.}
#'   \item{\code{"thermal"}}{\code{drcSeedGerm::TTERF()}: truncated
#'     log-logistic time; \eqn{d(T) = G[1 - \exp(-(T_c - T) /
#'     \sigma_{T_c})]} and Rowse--Finch-Savage median rate (linear in
#'     \eqn{T - T_b} up to \eqn{T_d}, then declining to zero at
#'     \eqn{T_c}). Parameters \code{G}, \code{Tc}, \code{sigmaTc},
#'     \code{Td}, \code{Tb}, \code{ThetaT}, \code{b}.}
#'   \item{\code{"hydrothermal"}}{\code{drcSeedGerm::HTTEM()}:
#'     hydrothermal extension of \code{"hydrotime"} with base water
#'     potential shifting with temperature,
#'     \eqn{GR_{50} = (T - T_b)[\Psi - \Psi_b - k_t(T - T_b)] /
#'     \theta_{HT}}. Parameters \code{G}, \code{Psib}, \code{kt},
#'     \code{Tb}, \code{sigmaPsib}, \code{ThetaHT}, \code{b}.}
#'   \item{\code{"hydrothermal_normal"}}{\code{drcSeedGerm::HTTnorm.M()}:
#'     Bradford hydrothermal-time model, normal \eqn{\Psi_b}
#'     distribution shifting with temperature above \eqn{T_b}.
#'     Parameters \code{thetaHT}, \code{Tb}, \code{Psib50},
#'     \code{Kt}, \code{sigmaPsib}.}
#'   \item{\code{"hydrothermal_normal_bs"}}{\code{drcSeedGerm::HTTnorm.BS()}:
#'     as above, but \eqn{\Psi_b} shifts only above the optimum
#'     \eqn{T_o}. Parameters add \code{To}.}
#'   \item{\code{"hydrothermal_loglogistic"}}{\code{drcSeedGerm::HTTLL.M()}:
#'     log-logistic \eqn{\Psi_b} distribution (Mesgaran et al.).
#'     Parameters \code{thetaHT}, \code{Tb}, \code{Psib50},
#'     \code{Kt}, \code{delta}, \code{sigmaPsib}; \code{delta} is a
#'     shift making \eqn{\Psi + \delta} positive and \code{sigmaPsib}
#'     is on the log scale -- do not compare it numerically with the
#'     normal-model \code{sigmaPsib} in MPa.}
#' }
#' Other \pkg{drcSeedGerm} variants are deliberately not offered in
#' this version: \code{HTE2}/\code{HTE3} (polynomial median-rate
#' submodels), the other \eqn{\Psi_b} distributions
#' (\code{HTL}/\code{HTLL}/\code{HTex}/\code{HTG}/\code{HTW1}/
#' \code{HTW2}), \code{TTEM}/\code{TTERFc} and \code{HTTLL.BS}. In
#' Phase 5 spikes \code{TTEM} fitted the \code{barley} dataset with a
#' degenerate \eqn{G = 12.5} and \code{HTTLL.BS} degenerated on a
#' \code{hordeum} subset (validation logs), so offering them without
#' further work would risk presenting non-identified physiological
#' parameters as estimates.
#'
#' \strong{Parameter meanings -- do not confuse parameterisations.}
#' In the shifted-exponential models (\code{"hydrotime"},
#' \code{"hydrothermal"}) \code{Psib} is the threshold water
#' potential at which both the plateau and the median rate reach
#' zero; it is \emph{not} \eqn{\Psi_{b(50)}}. The derived
#' \eqn{\Psi_{b(50)} = \Psi_b + \sigma_{\Psi_b} \log 2} (water
#' potential at which the plateau is \eqn{G/2}, at \eqn{T = T_b} for
#' the hydrothermal model) is reported as a derived estimand with its
#' own bootstrap interval. In the normal/log-logistic models
#' \code{Psib50} is the median base water potential at \eqn{T_b}
#' directly. Likewise \code{Tc} in \code{"thermal"} is the ceiling
#' temperature at which the plateau reaches zero, and the derived
#' \eqn{T_{c(50)} = T_c - \sigma_{T_c} \log 2} is reported.
#' \code{G} is the maximum germinable fraction of the declared
#' denominator; \code{b} is the log-logistic shape (uniformity;
#' larger = more synchronous); \code{thetaH}/\code{ThetaH} is the
#' hydrotime constant (MPa x time unit), \code{ThetaT} the
#' thermal-time constant (degree x time unit) and
#' \code{thetaHT}/\code{ThetaHT} the hydrothermal-time constant
#' (MPa x degree x time unit); \code{Tb} is the base temperature;
#' \code{kt}/\code{Kt} is the shift of base water potential per
#' degree above \eqn{T_b} (MPa/degree, sign as fitted);
#' \code{sigmaPsib} is the between-seed SD of base water potential
#' (MPa, except the log-scale case noted above).
#'
#' \strong{Starting values and bounds (gap L6).} The
#' \pkg{drcSeedGerm} hydrothermal models have no usable self-starter
#' (\code{HTTEM}'s returns constants; \code{HTTnorm.*}/
#' \code{HTTLL.M} have none), so germinaFlow derives starts from the
#' data: plateau proportions and interpolated median times per
#' environment combination give \eqn{G}, a median-rate regression on
#' \eqn{\Psi} (or on \eqn{T} over the sub-optimal range) gives
#' \eqn{\Psi_b}/\eqn{\theta_H} (or \eqn{T_b}/\eqn{\Theta_T}), plateau
#' quantiles give the \eqn{\sigma} starts, and a pooled
#' logit-versus-log-time slope gives \code{b}. Every start and its
#' derivation are recorded in \code{$starts}. Physiological bounds
#' are declared (default bounds are recorded in \code{$bounds} and
#' can be overridden per parameter) and passed to the engine. If the
#' derived start fails or lands outside the bounds, documented
#' alternative starts (hydro/thermal-time constant halved/doubled,
#' threshold shifted, generic values) are tried in order; every
#' attempt, success or failure, is recorded in
#' \code{$starts$attempts}. A user-supplied \code{start} is tried
#' first, then the derived and alternative starts.
#'
#' \strong{Uncertainty.} Bootstrap resampling experimental units
#' within environment strata (design cell x \eqn{\Psi} x \eqn{T}, so
#' the environmental design is preserved), or whole blocks when the
#' declared design has a block (\code{bootstrap_context = "auto"}).
#' Intervals are t-inflated bootstrap-SD intervals on the inference
#' scale (logit for \code{G}, log for positive scale constants,
#' identity for thresholds/temperatures) by default, consistent with
#' [GF_compare()]/[GF_bootstrap()] and the Phase 4 coverage
#' simulation in which percentile intervals undercovered with few
#' units; \code{ci_method = "percentile"} is available and declared.
#' \code{B}/\code{seed}/\code{B.used}/\code{B.failed} are recorded;
#' failed refits are counted, never silently dropped from the record.
#'
#' \strong{Identifiability guards.} Errors are raised for missing,
#' non-numeric or \code{NA} temperature/water-potential columns, too
#' few distinct \eqn{\Psi}/\eqn{T} levels for the requested model,
#' perfectly confounded \eqn{\Psi} and \eqn{T}, and no/insufficient
#' germination events. Warnings (recorded in \code{$warnings}) flag
#' narrow environmental ranges, the other environmental factor
#' varying under a one-factor model, parameters on a bound or outside
#' the declared bounds, thresholds extrapolated far beyond the
#' observed range, and high bootstrap failure rates. A parameter
#' flagged \code{identified = FALSE} in \code{$parameters} must not
#' be reported as a physiological estimate without that flag.
#'
#' @param x A \code{germinaFlow_data} object from [GF_data()], with
#'   temperature and/or water potential as unit-level columns (extra
#'   columns constant within unit are retained in \code{x$units}).
#'   Declare the environmental combinations as design cells (e.g.
#'   \code{design = ~ psi_cell} or a factorial) if bootstrap
#'   resampling should also respect them; resampling strata always
#'   include the \eqn{\Psi}/\eqn{T} combination.
#' @param model Model variant; see Details.
#' @param temp,psi Names of the unit-level temperature (degrees
#'   Celsius) and water-potential (MPa) columns in \code{x$units}.
#' @param B Bootstrap replicates (0 suppresses the bootstrap; small
#'   \code{B} is for examples/checks -- increase for reporting).
#' @param seed Bootstrap seed (recorded; the caller's RNG state is
#'   restored).
#' @param conf.level Confidence level.
#' @param ci_method \code{"t"} (default, t-inflated) or
#'   \code{"percentile"}.
#' @param bootstrap_context \code{"auto"} (whole blocks if the design
#'   is blocked, else units within environment strata),
#'   \code{"units"} or \code{"blocks"}.
#' @param start Optional named numeric vector of starting values
#'   (names = engine parameter names), tried before the derived
#'   starts.
#' @param bounds Optional list with named numeric vectors
#'   \code{lower} and/or \code{upper} overriding the default
#'   physiological bounds per parameter.
#' @param multi_start Try every candidate start (user, derived,
#'   alternatives, generic) and keep the in-bounds fit with the best
#'   log-likelihood (default \code{TRUE}). Bounded optimisation of
#'   these models can land in local optima from a single start --
#'   observed for \code{HTnorm} on \code{rape} in Phase 5
#'   validation, where one start gave logLik -1802 against -1467
#'   from another -- so multi-start is the safe default; set
#'   \code{FALSE} for the first in-bounds fit when fits are
#'   expensive and the risk is accepted (recorded in the object).
#' @param removals Rule for removed seeds, as in [GF_tte()].
#' @param time_unit,psi_unit,temp_unit Declared units, recorded and
#'   used in parameter labels (the hydro/thermal-time constants
#'   inherit the time unit).
#'
#' @return An object of class \code{germinaFlow_hydrothermal}: list
#'   with \code{parameters} (one row per parameter plus derived
#'   estimands: label, unit, meaning, estimate, bootstrap interval,
#'   inference scale, \code{identified} and \code{at_bound} flags),
#'   \code{coef}, \code{vcov_model}, \code{fit} (engine fit),
#'   \code{model}/\code{engine}, \code{data} (the [GF_data()] object),
#'   \code{environment} (observed vs model final proportion per
#'   \eqn{\Psi}/\eqn{T} combination), \code{starts} (derived starts
#'   with derivations, every attempt, and the start used),
#'   \code{bounds}, \code{boot} (\code{B}, \code{seed},
#'   \code{B.used}, \code{B.failed}, context, replicate matrix),
#'   \code{diagnostics} (log-likelihood, AIC, counts, mean absolute
#'   final-proportion residual), \code{warnings} and \code{call}.
#'
#' @references
#' Bradford, K. J. (2002). Applications of hydrothermal time to
#' quantifying and modeling seed germination and dormancy.
#' \emph{Weed Science} 50(2): 248--260.
#' \doi{10.1614/0043-1745(2002)050[0248:AOHTTQ]2.0.CO;2}
#'
#' Alvarado, V. & Bradford, K. J. (2002). A hydrothermal time model
#' explains the cardinal temperatures for seed germination.
#' \emph{Plant, Cell & Environment} 25(8): 1061--1069.
#' \doi{10.1046/j.1365-3040.2002.00894.x}
#'
#' Onofri, A., Benincasa, P., Mesgaran, M. B. & Ritz, C. (2018).
#' Hydrothermal-time-to-event models for seed germination.
#' \emph{European Journal of Agronomy} 101: 129--139.
#' \doi{10.1016/j.eja.2018.08.011}
#'
#' @examplesIf requireNamespace("drcte", quietly = TRUE) && requireNamespace("drcSeedGerm", quietly = TRUE)
#' ## ---- Example 1 (ecological / dormancy): native species with a
#' ## water-potential gradient at constant temperature; hydrotime
#' ## model. Truth: G = 0.85, Psib = -1.4 MPa, sigmaPsib = 0.3 MPa,
#' ## thetaH = 1.5 MPa*day, b = 3. Very small B = 9 for speed;
#' ## use B >= 199 for reporting.
#' set.seed(20261215)
#' eco <- do.call(rbind, lapply(c(0, -0.4, -0.8, -1.2), function(psi)
#'   do.call(rbind, lapply(1:4, function(u) {
#'     d <- 0.85 * (1 - exp(-(psi + 1.4) / 0.3))
#'     e <- 1.5 / (psi + 1.4)
#'     uu <- runif(25)
#'     tt <- ifelse(uu < d, e * (uu / (d - uu))^(1 / 3), Inf)
#'     data.frame(unit_id = paste(psi, u, sep = "-"),
#'                treatment = factor(psi), psi = psi, time = 1:14,
#'                count = tabulate(ceiling(tt[tt <= 14]), nbins = 14),
#'                n_seeds = 25)
#'   }))))
#' gf_eco <- GF_data(eco, design = ~ treatment)
#' fit_eco <- GF_hydrothermal(gf_eco, model = "hydrotime",
#'                            B = 9, seed = 1)
#' fit_eco
#'
#' ## ---- Example 2 (agronomic): seed lot assayed over temperature x
#' ## water potential; hydrothermal-time model. Truth: G = 0.95,
#' ## Psib = -1.6, kt = 0.03, Tb = 5, sigmaPsib = 0.3,
#' ## ThetaHT = 25 MPa*degC*day, b = 3.5. Very small B = 9.
#' set.seed(7)
#' agro <- do.call(rbind, lapply(c(15, 20, 25), function(temp)
#'   do.call(rbind, lapply(c(0, -0.4, -0.8, -1.2), function(psi)
#'     do.call(rbind, lapply(1:3, function(u) {
#'       d <- 0.95 * (1 - exp(-(psi + 1.6 - 0.03 * (temp - 5)) / 0.3))
#'       d <- max(d, 0)
#'       gr <- max(psi + 1.6 - 0.03 * (temp - 5), 0) * (temp - 5) / 25
#'       e <- if (gr > 0) 1 / gr else Inf
#'       uu <- runif(50)
#'       tt <- ifelse(uu < d, e * (uu / (d - uu))^(1 / 3.5), Inf)
#'       data.frame(unit_id = paste(temp, psi, u, sep = "-"),
#'                  treatment = factor(paste(temp, psi)),
#'                  temp = temp, psi = psi, time = 1:14,
#'                  count = tabulate(ceiling(tt[tt <= 14]), nbins = 14),
#'                  n_seeds = 50)
#'     }))))))
#' gf_agro <- GF_data(agro, design = ~ treatment)
#' fit_agro <- GF_hydrothermal(gf_agro, model = "hydrothermal",
#'                             B = 9, seed = 2)
#' fit_agro$parameters[, c("parameter", "estimate", "ci_lower",
#'                         "ci_upper", "identified")]
#'
#' ## ---- Example 3 (diagnostic, known truth): thermal-time model
#' ## recovering cardinal temperatures. Truth: G = 0.95, Tc = 38,
#' ## sigmaTc = 4, Td = 30, Tb = 5, ThetaT = 60 degC*day, b = 4.
#' set.seed(99)
#' diag <- do.call(rbind, lapply(c(10, 15, 20, 25, 30, 35),
#'   function(temp) do.call(rbind, lapply(1:4, function(u) {
#'     d <- max(0.95 * (1 - exp(-(38 - temp) / 4)), 0)
#'     gr <- if (temp <= 5 || temp >= 38) 0 else if (temp <= 30)
#'       (temp - 5) / 60 else (temp - 5) / 60 * (1 - (temp - 30) / 8)
#'     e <- if (gr > 0) 1 / gr else Inf
#'     uu <- runif(50)
#'     tt <- ifelse(uu < d, e * (uu / (d - uu))^(1 / 4), Inf)
#'     data.frame(unit_id = paste(temp, u, sep = "-"),
#'                treatment = factor(temp), temp = temp, time = 1:14,
#'                count = tabulate(ceiling(tt[tt <= 14]), nbins = 14),
#'                n_seeds = 50)
#'   }))))
#' gf_diag <- GF_data(diag, design = ~ treatment)
#' fit_diag <- GF_hydrothermal(gf_diag, model = "thermal",
#'                             B = 9, seed = 3)
#' fit_diag$parameters[, c("parameter", "estimate", "ci_lower",
#'                         "ci_upper")]
#' fit_diag$starts$derived
#'
#' @export
GF_hydrothermal <- function(x,
                            model = c("hydrotime", "hydrotime_normal",
                                      "thermal", "hydrothermal",
                                      "hydrothermal_normal",
                                      "hydrothermal_normal_bs",
                                      "hydrothermal_loglogistic"),
                            temp = "temp", psi = "psi",
                            B = 199L, seed = NULL, conf.level = 0.95,
                            ci_method = c("t", "percentile"),
                            bootstrap_context = c("auto", "units",
                                                  "blocks"),
                            start = NULL, bounds = NULL,
                            multi_start = TRUE,
                            removals = c("censor", "nongerminated",
                                         "exclude"),
                            time_unit = "days", psi_unit = "MPa",
                            temp_unit = "degC") {
  .gf_assert_data(x, "GF_hydrothermal")
  model <- match.arg(model); ci_method <- match.arg(ci_method)
  bootstrap_context <- match.arg(bootstrap_context)
  removals <- match.arg(removals)
  for (pkg in c("drcte", "drcSeedGerm"))
    if (!requireNamespace(pkg, quietly = TRUE))
      stop("GF_hydrothermal() needs the suggested package '", pkg,
           "', which is not installed. Install it with ",
           "install.packages(\"", pkg, "\"); GF_data(), ",
           "GF_preflight(), GF_indices(), GF_curve(), GF_vigor() and ",
           "GF_tte_diag() work without it.", call. = FALSE)
  if (conf.level <= 0 || conf.level >= 1)
    stop("`conf.level` must be in (0, 1).", call. = FALSE)
  if (length(B) != 1L || is.na(B) || B < 0)
    stop("`B` must be a single non-negative integer (0 suppresses ",
         "the bootstrap).", call. = FALSE)
  B <- as.integer(B)
  reg <- .gf_ht_registry()[[model]]
  units <- x$units
  warns <- character()

  ## ---- environmental columns ------------------------------------------
  need_psi <- "psi" %in% reg$covs; need_temp <- "temp" %in% reg$covs
  get_env <- function(col, what, needed) {
    if (!col %in% names(units)) {
      if (needed)
        stop("Model \"", model, "\" needs the ", what, " column `",
             col, "` as a unit-level column in the GF_data() object ",
             "(columns: ", paste(names(units), collapse = ", "),
             "). Add it to the input data (constant within unit) or ",
             "declare its name with `", what, " =`.", call. = FALSE)
      return(NULL)
    }
    v <- units[[col]]
    if (!is.numeric(v))
      stop("The ", what, " column `", col, "` must be numeric ",
           "(found ", class(v)[1L], "); declare temperature in ",
           "degrees Celsius and water potential in MPa as numbers, ",
           "not factor levels.", call. = FALSE)
    if (anyNA(v) || any(!is.finite(v)))
      stop("The ", what, " column `", col, "` contains NA or ",
           "non-finite values for unit(s) ",
           paste(units$unit_id[!is.finite(v)], collapse = ", "),
           "; every experimental unit needs a declared ", what, ".",
           call. = FALSE)
    as.numeric(v)
  }
  psi_v <- get_env(psi, "psi", need_psi)
  temp_v <- get_env(temp, "temp", need_temp)
  if (!need_psi && !is.null(psi_v) && length(unique(psi_v)) > 1L)
    warns <- c(warns, sprintf(
      "Model \"%s\" assumes constant water potential but `%s` varies over %d levels (%.2f to %.2f); the fit ignores psi -- use a hydrothermal model if psi was varied deliberately.",
      model, psi, length(unique(psi_v)), min(psi_v), max(psi_v)))
  if (!need_temp && !is.null(temp_v) && length(unique(temp_v)) > 1L)
    warns <- c(warns, sprintf(
      "Model \"%s\" assumes constant temperature but `%s` varies over %d levels (%.1f to %.1f); the fit ignores temperature -- use a hydrothermal model if temperature was varied deliberately.",
      model, temp, length(unique(temp_v)), min(temp_v), max(temp_v)))

  psi_levels <- if (need_psi) sort(unique(psi_v)) else numeric()
  temp_levels <- if (need_temp) sort(unique(temp_v)) else numeric()
  if (need_psi && length(psi_levels) < 3L)
    stop("Model \"", model, "\" needs at least 3 distinct water-",
         "potential levels to identify the base-water-potential ",
         "distribution (found ", length(psi_levels), ": ",
         paste(psi_levels, collapse = ", "), ").", call. = FALSE)
  if (need_temp && model == "thermal" && length(temp_levels) < 4L)
    stop("Model \"thermal\" needs at least 4 distinct temperature ",
         "levels to identify Tb/Td/Tc (found ",
         length(temp_levels), ": ",
         paste(temp_levels, collapse = ", "), ").", call. = FALSE)
  if (need_temp && model != "thermal" && length(temp_levels) < 3L)
    stop("Model \"", model, "\" needs at least 3 distinct ",
         "temperature levels to identify Tb and the temperature ",
         "shift (found ", length(temp_levels), ": ",
         paste(temp_levels, collapse = ", "), ").", call. = FALSE)
  if (need_psi && diff(range(psi_levels)) < 0.3)
    warns <- c(warns, sprintf(
      "Water-potential range is narrow (%.2f MPa); Psib/sigmaPsib will be weakly identified.",
      diff(range(psi_levels))))
  if (need_temp && diff(range(temp_levels)) < 10)
    warns <- c(warns, sprintf(
      "Temperature range is narrow (%.1f degrees); Tb/Tc will be weakly identified.",
      diff(range(temp_levels))))
  if (need_psi && need_temp) {
    combos <- unique(data.frame(psi = psi_v, temp = temp_v))
    if (nrow(combos) < 9L)
      stop("Model \"", model, "\" needs at least 9 distinct ",
           "temperature x water-potential combinations (found ",
           nrow(combos), "); the hydrothermal parameters are not ",
           "identified from fewer.", call. = FALSE)
    if (stats::cor(psi_v, temp_v) > 0.999 ||
        stats::cor(psi_v, temp_v) < -0.999)
      stop("Temperature and water potential are (nearly) perfectly ",
           "confounded in this design (correlation ",
           sprintf("%.3f", stats::cor(psi_v, temp_v)),
           "); hydrothermal parameters cannot be separated. Cross ",
           "the two factors.", call. = FALSE)
    if (nrow(combos) < length(psi_levels) * length(temp_levels))
      warns <- c(warns, sprintf(
        "Temperature x psi design is not fully crossed (%d of %d combinations present); parameters rely more on the model form.",
        nrow(combos), length(psi_levels) * length(temp_levels)))
  }

  ## ---- events / identifiability of the assay itself -------------------
  total_events <- sum(units$n_germinated)
  if (total_events == 0)
    stop("No germination events in any unit; hydrothermal ",
         "parameters are not identified. Check the assay and the ",
         "declared denominator.", call. = FALSE)
  if (total_events < 20)
    stop("Only ", total_events, " germination events in total; ",
         "too few to identify ", length(reg$params),
         " physiological parameters.", call. = FALSE)
  env_key <- interaction(
    if (need_psi) psi_v else 1, if (need_temp) temp_v else 1,
    drop = TRUE)
  env_final <- tapply(seq_len(nrow(units)), env_key, function(ii)
    sum(units$n_germinated[ii]) / sum(units$denominator_n[ii]))
  if (max(env_final) < 0.05)
    stop("Maximum final germination over environment combinations ",
         "is ", sprintf("%.3f", max(env_final)),
         "; too low to identify the model. Check dormancy/",
         "viability and assay duration first (GF_preflight()).",
         call. = FALSE)
  n_env_germ <- sum(env_final > 0)
  if (n_env_germ < 3L)
    stop("Germination occurred in only ", n_env_germ,
         " environment combination(s); at least 3 with events are ",
         "needed to identify the environmental response.",
         call. = FALSE)
  if (need_psi && all(env_final > 0.95))
    warns <- c(warns, paste0(
      "Final germination exceeds 95% in every environment ",
      "combination; the base-water-potential distribution is ",
      "extrapolated below the observed psi range and Psib/",
      "sigmaPsib are weakly identified. Extend the psi gradient ",
      "downwards."))
  if (sum(units$n_removed) > 0)
    warns <- c(warns, sprintf(
      "%d seed(s) removed during the assay, treated as \"%s\" (declared removals rule).",
      sum(units$n_removed), removals))

  ## ---- bounds and starts ----------------------------------------------
  last_time <- max(x$meta$inspection_times)
  bnd <- .gf_ht_bounds(reg$params, psi_levels, temp_levels, last_time)
  if (!is.null(bounds)) {
    if (!is.list(bounds) ||
        !all(names(bounds) %in% c("lower", "upper")))
      stop("`bounds` must be a list with named numeric vectors ",
           "`lower` and/or `upper`.", call. = FALSE)
    for (side in c("lower", "upper")) {
      v <- bounds[[side]]
      if (is.null(v)) next
      bad <- setdiff(names(v), reg$params)
      if (length(bad) || is.null(names(v)) || !is.numeric(v))
        stop("`bounds$", side, "` must be a named numeric vector ",
             "with names among: ", paste(reg$params, collapse = ", "),
             ".", call. = FALSE)
      bnd[[side]][names(v)] <- v
    }
    if (any(bnd$lower >= bnd$upper))
      stop("Declared bounds have lower >= upper for parameter(s): ",
           paste(reg$params[bnd$lower >= bnd$upper], collapse = ", "),
           ".", call. = FALSE)
  }
  derived <- .gf_ht_starts(x, units, psi_v, temp_v, model, reg)
  clip_start <- function(s) pmin(pmax(s, bnd$lower + 1e-6 *
    pmax(1, abs(bnd$lower))), bnd$upper - 1e-6 * pmax(1, abs(bnd$upper)))
  starts <- list()
  if (!is.null(start)) {
    if (!is.numeric(start) || is.null(names(start)) ||
        !setequal(names(start), reg$params) ||
        any(!is.finite(start)))
      stop("`start` must be a finite named numeric vector with ",
           "exactly the parameters: ",
           paste(reg$params, collapse = ", "), ".", call. = FALSE)
    start <- start[reg$params]
    if (any(start < bnd$lower | start > bnd$upper))
      stop("User `start` is outside the declared bounds for ",
           "parameter(s): ",
           paste(reg$params[start < bnd$lower | start > bnd$upper],
                 collapse = ", "),
           "; widen `bounds` or change `start`.", call. = FALSE)
    starts$user <- start
  }
  starts$derived <- clip_start(derived$values[reg$params])
  alt <- .gf_ht_alt_starts(starts$derived, reg$params, psi_levels,
                           temp_levels)
  ## generic second: it is the most different candidate and the one
  ## that escaped the HTnorm local optimum in validation
  alt <- alt[c("generic", setdiff(names(alt), "generic"))]
  for (nm in names(alt)) starts[[nm]] <- clip_start(alt[[nm]])

  ## ---- adapter data ----------------------------------------------------
  make_dat <- function(ids) {
    dat <- .gf_tte_adapter_data(x, units, ids, removals)
    if (need_psi) dat$Psi <- units[[psi]][match(ids, units$unit_id)][
      match(dat$unit_id, paste0("u", seq_along(ids)))]
    if (need_temp) dat$Temp <- units[[temp]][match(ids, units$unit_id)][
      match(dat$unit_id, paste0("u", seq_along(ids)))]
    dat
  }
  dat <- make_dat(units$unit_id)

  attempts <- list(); fit <- NULL; used_start <- NULL
  best <- NULL
  for (nm in names(starts)) {
    res <- tryCatch(.gf_ht_adapter(dat, reg, starts[[nm]],
                                   bnd$lower, bnd$upper),
                    error = function(e) e)
    if (inherits(res, "error")) {
      attempts[[length(attempts) + 1L]] <- data.frame(
        attempt = nm, success = FALSE, logLik = NA_real_,
        in_bounds = FALSE, message = conditionMessage(res),
        stringsAsFactors = FALSE)
      next
    }
    cf <- coef(res$fit)
    names(cf) <- reg$params
    inb <- all(cf >= bnd$lower - 1e-8 & cf <= bnd$upper + 1e-8) &&
      all(is.finite(cf))
    ll <- as.numeric(logLik(res$fit))
    attempts[[length(attempts) + 1L]] <- data.frame(
      attempt = nm, success = TRUE, logLik = ll, in_bounds = inb,
      message = paste(res$warnings, collapse = "; "),
      stringsAsFactors = FALSE)
    cand <- list(fit = res$fit, coef = cf, warnings = res$warnings,
                 start_name = nm, logLik = ll, in_bounds = inb)
    if (is.null(best) || (is.finite(ll) && ll > best$logLik))
      best <- cand
    if (inb && is.finite(ll) &&
        (is.null(fit) || ll > fit$logLik)) {
      fit <- cand; used_start <- nm
    }
    if (!multi_start && inb && is.finite(ll)) break
  }
  attempts_df <- do.call(rbind, attempts); rownames(attempts_df) <- NULL
  if (is.null(fit) && !is.null(best)) {
    fit <- best; used_start <- best$start_name
    warns <- c(warns, paste0(
      "No start gave parameters inside the declared bounds; ",
      "returning the best-logLik fit (start \"", used_start,
      "\") with out-of-bounds parameters flagged not identified. ",
      "See $starts$attempts."))
  }
  if (is.null(fit))
    stop("Hydrothermal engine failed from every start (",
         paste(sprintf("%s: %s", attempts_df$attempt,
                       attempts_df$message), collapse = " | "),
         "). Check the environmental ranges, assay duration ",
         "(GF_preflight()) and declared bounds.", call. = FALSE)
  if (used_start != names(starts)[1L])
    warns <- c(warns, sprintf(
      "Best in-bounds fit came from start \"%s\", not the first start (\"%s\"); all attempts are recorded in $starts$attempts.",
      used_start, names(starts)[1L]))
  ok_ll <- attempts_df$logLik[attempts_df$success &
                              attempts_df$in_bounds]
  if (length(ok_ll) > 1L && diff(range(ok_ll)) > 1)
    warns <- c(warns, sprintf(
      "Candidate starts reached different optima (in-bounds logLik range %.2f to %.2f); kept the best. Local optima are a real risk in these bounded models -- see $starts$attempts.",
      min(ok_ll), max(ok_ll)))
  cf <- fit$coef
  if (length(fit$warnings))
    warns <- c(warns, paste0("engine warning: ", fit$warnings))
  vcov_model <- tryCatch(vcov(fit$fit), error = function(e) NULL)
  if (!is.null(vcov_model))
    dimnames(vcov_model) <- list(reg$params, reg$params)

  ## ---- bootstrap --------------------------------------------------------
  block_col <- x$design$block
  context <- if (bootstrap_context != "auto") bootstrap_context else
    if (!is.null(block_col)) "blocks" else "units"
  if (context == "blocks" && is.null(block_col))
    stop("bootstrap_context = \"blocks\" but the declared design ",
         "has no block.", call. = FALSE)
  strata <- interaction(units$cell,
                        if (need_psi) psi_v else 1,
                        if (need_temp) temp_v else 1, drop = TRUE)
  n_strata <- nlevels(strata)
  if (context == "units" && any(table(strata) < 2L))
    warns <- c(warns, sprintf(
      "%d environment stratum/strata have a single experimental unit; those strata contribute no between-unit variation to the bootstrap. Replicate units within environment combinations.",
      sum(table(strata) < 2L)))
  if (B > 0L && context == "blocks") {
    w_fb <- .gf_few_blocks_warning(.gf_n_blocks(units, block_col))
    if (!is.null(w_fb)) warns <- c(warns, w_fb)
  }
  boot <- list(B = B, seed = seed, context = context,
               conf.level = conf.level, B.used = 0L, B.failed = 0L,
               reps = NULL, df = NA_real_)
  derived_names <- .gf_ht_derived_names(model)
  if (B > 0L) {
    restore <- .gf_seed_guard(seed)
    on.exit(restore(), add = TRUE)
    reps <- matrix(NA_real_, B, length(reg$params),
                   dimnames = list(NULL, reg$params))
    for (i in seq_len(B)) {
      ids <- if (context == "blocks") {
        blocks <- levels(units[[block_col]])
        drawn <- sample(blocks, length(blocks), replace = TRUE)
        unlist(lapply(drawn, function(bl)
          units$unit_id[units[[block_col]] == bl]),
          use.names = FALSE)
      } else {
        unlist(lapply(split(units$unit_id, strata), function(ii)
          sample(ii, length(ii), replace = TRUE)), use.names = FALSE)
      }
      dat_i <- make_dat(ids)
      res_i <- NULL
      for (st in list(cf, starts[[used_start]], starts$derived,
                      starts$generic)) {
        res_i <- tryCatch(.gf_ht_adapter(dat_i, reg, st,
                                         bnd$lower, bnd$upper),
                          error = function(e) NULL)
        if (!is.null(res_i)) break
      }
      if (is.null(res_i)) next
      cf_i <- coef(res_i$fit); names(cf_i) <- reg$params
      if (all(is.finite(cf_i))) reps[i, ] <- cf_i
    }
    ok <- stats::complete.cases(reps)
    boot$B.used <- sum(ok); boot$B.failed <- B - sum(ok)
    boot$reps <- reps
    boot$df <- if (context == "blocks")
      length(levels(units[[block_col]])) - 1L else
      max(2L, nrow(units) - n_strata)
    if (boot$B.failed > 0)
      warns <- c(warns, sprintf(
        "%d of %d bootstrap refits failed (B.failed recorded); intervals use the %d successful refits.",
        boot$B.failed, B, boot$B.used))
    if (boot$B.used < 20L)
      warns <- c(warns, sprintf(
        "Only %d successful bootstrap refits: intervals are unreliable; increase B and check identifiability.",
        boot$B.used))
    if (B > 0 && boot$B.failed / B > 0.2)
      warns <- c(warns, sprintf(
        "Bootstrap failure rate is %.0f%% (> 20%%): the model is weakly identified for this design/environment range.",
        100 * boot$B.failed / B))
  }

  ## ---- parameter table ---------------------------------------------------
  meta <- .gf_ht_param_meta(reg$params, time_unit, psi_unit, temp_unit)
  est_all <- cf
  reps_all <- boot$reps
  if (length(derived_names)) {
    dv <- .gf_ht_derived_values(model, cf)
    est_all <- c(est_all, dv)
    if (!is.null(reps_all)) {
      dreps <- matrix(NA_real_, nrow(reps_all), length(dv),
                      dimnames = list(NULL, names(dv)))
      for (i in seq_len(nrow(reps_all)))
        if (all(is.finite(reps_all[i, ])))
          dreps[i, ] <- .gf_ht_derived_values(model, reps_all[i, ])
      reps_all <- cbind(reps_all, dreps)
    }
    meta <- rbind(meta, .gf_ht_param_meta(names(dv), time_unit,
                                          psi_unit, temp_unit))
  }
  alpha <- 1 - conf.level
  rows <- lapply(seq_along(est_all), function(j) {
    nm <- names(est_all)[j]; est <- est_all[j]
    scale <- meta$scale[j]
    lo <- hi <- se <- NA_real_; b_used <- 0L
    if (!is.null(reps_all)) {
      v <- reps_all[, nm]; v <- v[is.finite(v)]; b_used <- length(v)
      if (b_used >= 10L) {
        se <- sd(v)
        z <- .gf_ht_transform(v, scale)
        z0 <- .gf_ht_transform(est, scale)
        qs <- if (ci_method == "t") {
          crit <- if (is.finite(boot$df)) qt(1 - alpha / 2, boot$df)
                  else qnorm(1 - alpha / 2)
          z0 + c(-1, 1) * crit * sd(z)
        } else quantile(z, c(alpha / 2, 1 - alpha / 2),
                        names = FALSE, type = 7)
        lo <- .gf_ht_inverse(qs[1L], scale)
        hi <- .gf_ht_inverse(qs[2L], scale)
      }
    }
    at_bound <- nm %in% reg$params &&
      (abs(est - bnd$lower[[nm]]) <= 1e-4 * max(1, abs(est)) ||
       abs(est - bnd$upper[[nm]]) <= 1e-4 * max(1, abs(est)))
    out_bounds <- nm %in% reg$params &&
      (est < bnd$lower[[nm]] - 1e-8 || est > bnd$upper[[nm]] + 1e-8)
    ## identification is about the parameter (bound/bounds), not
    ## about bootstrap size; small B is flagged separately as
    ## interval unreliability in $warnings.
    identified <- !at_bound && !out_bounds
    data.frame(parameter = nm, label = meta$label[j],
               unit = meta$unit[j], meaning = meta$meaning[j],
               estimate = est, ci_lower = lo, ci_upper = hi,
               se_boot = se, scale = scale,
               derived = !nm %in% reg$params,
               at_bound = at_bound, identified = identified,
               B.used = b_used, stringsAsFactors = FALSE)
  })
  parameters <- do.call(rbind, rows); rownames(parameters) <- NULL
  flagged <- parameters$parameter[parameters$at_bound]
  if (length(flagged))
    warns <- c(warns, sprintf(
      "Parameter(s) on a declared bound (%s): not identified at the bound; do not report as physiological estimates without this flag. Widen bounds only with physiological justification.",
      paste(flagged, collapse = ", ")))
  if ("Tb" %in% reg$params && need_temp &&
      cf[["Tb"]] < min(temp_levels) - 10)
    warns <- c(warns, sprintf(
      "Tb estimate (%.1f) is more than 10 degrees below the lowest assay temperature (%.1f): extrapolated, weakly identified.",
      cf[["Tb"]], min(temp_levels)))
  psib_nm <- intersect(c("Psib", "Psib50"), reg$params)
  if (length(psib_nm) && need_psi &&
      cf[[psib_nm]] < min(psi_levels) - 1)
    warns <- c(warns, sprintf(
      "%s estimate (%.2f MPa) is more than 1 MPa below the lowest assay water potential (%.2f MPa): extrapolated, weakly identified.",
      psib_nm, cf[[psib_nm]], min(psi_levels)))

  ## ---- environment diagnostics -------------------------------------------
  env_df <- .gf_ht_environment(x, units, psi_v, temp_v, need_psi,
                               need_temp, model, reg, cf, last_time)
  ll <- as.numeric(logLik(fit$fit))
  diagnostics <- list(
    logLik = ll, AIC = 2 * length(cf) - 2 * ll,
    n_units = nrow(units), n_seeds = sum(units$denominator_n),
    n_events = total_events,
    mean_abs_final_residual = mean(abs(env_df$observed_final -
                                       env_df$model_final),
                                   na.rm = TRUE),
    ci_method = ci_method, df = boot$df)

  for (w in warns) warning(w, call. = FALSE)
  structure(
    list(parameters = parameters, coef = cf,
         vcov_model = vcov_model, fit = fit$fit,
         model = model, engine = reg$engine,
         engine_text = reg$text, data = x, design = x$design,
         denominator = x$denominator,
         temp_col = if (need_temp) temp else NULL,
         psi_col = if (need_psi) psi else NULL,
         psi_levels = psi_levels, temp_levels = temp_levels,
         environment = env_df,
         starts = list(derived = derived$table, values = starts,
                       attempts = attempts_df, used = used_start,
                       multi_start = multi_start),
         bounds = bnd, boot = boot, diagnostics = diagnostics,
         conf.level = conf.level, ci_method = ci_method,
         removals = removals,
         units_declared = list(time = time_unit, psi = psi_unit,
                               temp = temp_unit),
         warnings = warns, call = match.call()),
    class = "germinaFlow_hydrothermal")
}

#' @export
print.germinaFlow_hydrothermal <- function(x, ...) {
  cat("germinaFlow hydrothermal-time fit (model: ", x$model,
      "; engine: drcSeedGerm::", x$engine,
      "() via drcte::drmte; denominator: ", x$denominator, ")\n",
      sep = "")
  show <- x$parameters[, c("parameter", "estimate", "ci_lower",
                           "ci_upper", "unit", "identified")]
  print(show, row.names = FALSE)
  cat(sprintf(
    "  bootstrap: context %s, B = %d, B.used = %d, B.failed = %d, seed = %s; intervals: %s\n",
    x$boot$context, x$boot$B, x$boot$B.used, x$boot$B.failed,
    if (is.null(x$boot$seed)) "NULL" else x$boot$seed, x$ci_method))
  cat(sprintf("  logLik = %.2f, AIC = %.2f; start used: %s (attempts in $starts$attempts)\n",
              x$diagnostics$logLik, x$diagnostics$AIC,
              x$starts$used))
  if (length(x$warnings)) {
    cat("  warnings:\n")
    for (w in x$warnings) cat("    -", w, "\n")
  }
  cat("  Parameter meanings/units in $parameters; observed vs model",
      "final proportions in $environment.\n")
  invisible(x)
}

## ---- internal: registry / metadata -------------------------------------

.gf_ht_registry <- function() list(
  hydrotime = list(engine = "HTE1", covs = "psi",
    params = c("G", "Psib", "sigmaPsib", "thetaH", "b"),
    text = "Hydro-time model with shifted exponential for Pmax and linear model for GR50"),
  hydrotime_normal = list(engine = "HTnorm", covs = "psi",
    params = c("ThetaH", "Psib50", "sigmaPsib"),
    text = "Hydrotime model with normal distribution of Psib (Bradford)"),
  thermal = list(engine = "TTERF", covs = "temp",
    params = c("G", "Tc", "sigmaTc", "Td", "Tb", "ThetaT", "b"),
    text = "Thermal-time model with shifted exponential for Pmax and Rowse-Finch-Savage model for GR50"),
  hydrothermal = list(engine = "HTTEM", covs = c("psi", "temp"),
    params = c("G", "Psib", "kt", "Tb", "sigmaPsib", "ThetaHT", "b"),
    text = "Hydro-thermal-time model (Mesgaran et al.)"),
  hydrothermal_normal = list(engine = "HTTnorm.M",
    covs = c("psi", "temp"),
    params = c("thetaHT", "Tb", "Psib50", "Kt", "sigmaPsib"),
    text = "Hydrothermal-time model with normal distribution of Psib (Bradford)"),
  hydrothermal_normal_bs = list(engine = "HTTnorm.BS",
    covs = c("psi", "temp"),
    params = c("thetaHT", "Tb", "To", "Psib50", "Kt", "sigmaPsib"),
    text = "Hydrothermal-time model with normal distribution of Psib, shift above To (Bradford)"),
  hydrothermal_loglogistic = list(engine = "HTTLL.M",
    covs = c("psi", "temp"),
    params = c("thetaHT", "Tb", "Psib50", "Kt", "delta", "sigmaPsib"),
    text = "Hydrothermal-time model with log-logistic distribution of Psib (Mesgaran et al.)")
)

.gf_ht_param_meta <- function(params, time_unit, psi_unit, temp_unit) {
  info <- list(
    G = c("G (maximum germinable fraction)", "proportion", "logit",
          "Plateau germinable fraction of the declared denominator at favourable environment"),
    Psib = c("Psib (threshold base water potential)", psi_unit,
             "identity",
             "Water potential at which plateau and median rate reach zero (shifted-exponential location; NOT Psib50)"),
    Psib50 = c("Psib(50) (median base water potential)", psi_unit,
               "identity",
               "Median base water potential of the seed population (at Tb in hydrothermal models)"),
    `Psib50 (derived)` = c("Psib(50) derived = Psib + sigmaPsib*log(2)",
               psi_unit, "identity",
               "Water potential at which the plateau is G/2 (at Tb in the hydrothermal model)"),
    sigmaPsib = c("sigmaPsib (SD of base water potential)",
                  psi_unit, "log",
                  "Between-seed SD of base water potential (log scale in the log-logistic model)"),
    thetaH = c("theta_H (hydrotime constant)",
               paste0(psi_unit, "*", time_unit), "log",
               "Hydrotime constant: (Psi - Psib) x median time"),
    ThetaH = c("theta_H (hydrotime constant)",
               paste0(psi_unit, "*", time_unit), "log",
               "Hydrotime constant of the Bradford normal model"),
    ThetaT = c("theta_T (thermal-time constant)",
               paste0(temp_unit, "*", time_unit), "log",
               "Thermal-time constant: (T - Tb) x median time in the sub-optimal range"),
    ThetaHT = c("theta_HT (hydrothermal-time constant)",
                paste0(psi_unit, "*", temp_unit, "*", time_unit),
                "log",
                "Hydrothermal-time constant: (Psi - Psib - kt(T-Tb))(T-Tb) x median time"),
    thetaHT = c("theta_HT (hydrothermal-time constant)",
                paste0(psi_unit, "*", temp_unit, "*", time_unit),
                "log",
                "Hydrothermal-time constant of the Bradford/Mesgaran threshold model"),
    Tb = c("Tb (base temperature)", temp_unit, "identity",
           "Temperature below which germination rate is zero"),
    Tc = c("Tc (ceiling temperature)", temp_unit, "identity",
           "Temperature at which the plateau reaches zero (shifted-exponential location)"),
    `Tc50 (derived)` = c("Tc(50) derived = Tc - sigmaTc*log(2)",
               temp_unit, "identity",
               "Temperature at which the plateau is G/2"),
    sigmaTc = c("sigmaTc (SD of ceiling temperature)", temp_unit,
                "log", "Between-seed SD of ceiling temperature"),
    Td = c("Td (onset of supra-optimal decline)", temp_unit,
           "identity",
           "Temperature above which the median rate declines (Rowse-Finch-Savage)"),
    To = c("To (optimum temperature)", temp_unit, "identity",
           "Temperature above which Psib shifts with temperature"),
    kt = c("kt (Psib shift per degree)", paste0(psi_unit, "/",
           temp_unit), "identity",
           "Shift of base water potential per degree above Tb"),
    Kt = c("Kt (Psib shift per degree)", paste0(psi_unit, "/",
           temp_unit), "identity",
           "Shift of median base water potential per degree above Tb (or above To)"),
    delta = c("delta (log-logistic shift)", psi_unit, "log",
              "Shift making Psi + delta positive in the log-logistic Psib distribution"),
    b = c("b (log-logistic shape)", "dimensionless", "log",
          "Shape/uniformity of germination time; larger = more synchronous"))
  do.call(rbind, lapply(params, function(p) {
    v <- info[[p]]
    if (is.null(v)) v <- c(p, "", "identity", "")
    data.frame(parameter = p, label = v[1L], unit = v[2L],
               scale = v[3L], meaning = v[4L],
               stringsAsFactors = FALSE)
  }))
}

.gf_ht_transform <- function(v, scale) {
  switch(scale,
    logit = { p <- pmin(pmax(v, 1e-6), 1 - 1e-6); log(p / (1 - p)) },
    log = log(pmax(v, 1e-12)),
    v)
}
.gf_ht_inverse <- function(z, scale) {
  switch(scale, logit = plogis(z), log = exp(z), z)
}

.gf_ht_derived_names <- function(model) {
  switch(model,
    hydrotime = , hydrothermal = "Psib50 (derived)",
    thermal = "Tc50 (derived)",
    character())
}
.gf_ht_derived_values <- function(model, cf) {
  if (model %in% c("hydrotime", "hydrothermal"))
    c(`Psib50 (derived)` = unname(cf[["Psib"]] +
                                  cf[["sigmaPsib"]] * log(2)))
  else if (model == "thermal")
    c(`Tc50 (derived)` = unname(cf[["Tc"]] -
                                cf[["sigmaTc"]] * log(2)))
  else numeric()
}

## ---- internal: bounds ----------------------------------------------------

.gf_ht_bounds <- function(params, psi_levels, temp_levels, last_time) {
  psi_lo <- if (length(psi_levels)) min(psi_levels) - 3 else -5
  psi_hi <- if (length(psi_levels)) max(psi_levels) + 1 else 1
  t_lo <- if (length(temp_levels)) min(temp_levels) - 20 else -20
  t_hi <- if (length(temp_levels)) max(temp_levels) + 25 else 60
  lower <- upper <- stats::setNames(rep(NA_real_, length(params)),
                                    params)
  for (p in params) {
    b <- switch(p,
      G = c(0.01, 1),
      Psib = , Psib50 = c(psi_lo, psi_hi),
      sigmaPsib = c(0.005, 3),
      thetaH = , ThetaH = c(1e-6, 1e5 * max(1, last_time)),
      ThetaT = c(1e-6, 1e5 * max(1, last_time)),
      ThetaHT = , thetaHT = c(1e-6, 1e7 * max(1, last_time)),
      Tb = c(t_lo, t_hi),
      Tc = c(if (length(temp_levels)) min(temp_levels) else 0, t_hi),
      Td = , To = c(t_lo, t_hi),
      sigmaTc = c(0.05, 30),
      kt = , Kt = c(-0.3, 0.5),
      delta = c(0.001, 20),
      b = c(0.05, 30),
      c(-Inf, Inf))
    lower[p] <- b[1L]; upper[p] <- b[2L]
  }
  list(lower = lower, upper = upper)
}

## ---- internal: data-derived starts ---------------------------------------

## Plateau proportion and interpolated median time per group of units.
.gf_ht_env_summary <- function(x, units, group) {
  finite <- x$intervals[is.finite(x$intervals$t_end), , drop = FALSE]
  do.call(rbind, lapply(split(seq_len(nrow(units)), group),
    function(ii) {
      ids <- units$unit_id[ii]
      denom <- sum(units$denominator_n[ii])
      z <- finite[finite$unit_id %in% ids, , drop = FALSE]
      agg <- tapply(z$count, z$t_end, sum)
      tt <- as.numeric(names(agg)); cum <- cumsum(agg) / denom
      final <- sum(units$n_germinated[ii]) / denom
      t50 <- if (final > 0.02)
        .gf_interp_time(tt, cum, final / 2) else NA_real_
      data.frame(final = final, t50 = t50,
                 gr50 = if (is.finite(t50) && t50 > 0) 1 / t50
                        else NA_real_,
                 n_units = length(ii), stringsAsFactors = FALSE)
    }))
}

.gf_ht_starts <- function(x, units, psi_v, temp_v, model, reg) {
  notes <- list()
  note <- function(p, v, how)
    notes[[p]] <<- data.frame(parameter = p, start = v,
                              derivation = how,
                              stringsAsFactors = FALSE)
  clip <- function(v, lo, hi) min(max(v, lo), hi)
  ## b from pooled logit slope
  finite <- x$intervals[is.finite(x$intervals$t_end), , drop = FALSE]
  env_group <- interaction(
    if (!is.null(psi_v)) psi_v else 1,
    if (!is.null(temp_v)) temp_v else 1, drop = TRUE)
  slopes <- c()
  for (ii in split(seq_len(nrow(units)), env_group)) {
    ids <- units$unit_id[ii]
    denom <- sum(units$denominator_n[ii])
    z <- finite[finite$unit_id %in% ids, , drop = FALSE]
    agg <- tapply(z$count, z$t_end, sum)
    tt <- as.numeric(names(agg)); cum <- cumsum(agg) / denom
    final <- max(cum)
    if (final < 0.1) next
    rel <- cum / final
    keep <- rel > 0.05 & rel < 0.95
    if (sum(keep) >= 2L) {
      fit <- tryCatch(stats::lm(log(rel[keep] / (1 - rel[keep])) ~
                                log(tt[keep])),
                      error = function(e) NULL)
      if (!is.null(fit) && is.finite(coef(fit)[2L]))
        slopes <- c(slopes, coef(fit)[2L])
    }
  }
  b0 <- if (length(slopes)) clip(stats::median(slopes), 0.5, 8) else 3
  b_how <- if (length(slopes))
    "median pooled logit(cumulative/plateau) vs log(time) slope over environment combinations"
  else "generic fallback (no environment combination with an estimable slope)"

  ## marginal psi summary
  psi_start <- NULL
  if (!is.null(psi_v)) {
    s <- .gf_ht_env_summary(x, units, factor(psi_v))
    s$psi <- as.numeric(rownames(s))
    G0 <- clip(max(s$final) * 1.02, 0.05, 0.99)
    ok <- is.finite(s$gr50) & s$final > 0.05
    psib0 <- min(s$psi) - 0.3; theta_h0 <- NA_real_
    how_psib <- "fallback: lowest psi - 0.3 MPa"
    how_theta <- "fallback from median time at the wettest level"
    if (sum(ok) >= 2L) {
      fit <- tryCatch(stats::lm(gr50 ~ psi, data = s[ok, ]),
                      error = function(e) NULL)
      if (!is.null(fit) && coef(fit)[2L] > 0) {
        psib0 <- clip(-coef(fit)[1L] / coef(fit)[2L],
                      min(s$psi) - 1.5, max(s$psi))
        theta_h0 <- 1 / coef(fit)[2L]
        how_psib <- "x-intercept of median-rate (1/t50) regression on psi"
        how_theta <- "reciprocal slope of median-rate regression on psi"
      }
    }
    if (!is.finite(theta_h0) || theta_h0 <= 0) {
      wet <- s[which.max(s$psi), ]
      theta_h0 <- max(wet$psi - psib0, 0.1) *
        if (is.finite(wet$t50)) wet$t50 else max(x$meta$inspection_times)
    }
    ## sigma from plateau quantiles
    sigma0 <- 0.25; how_sigma <- "generic fallback 0.25 MPa"
    o <- order(s$psi)
    if (max(s$final) > 0.2) {
      q_at <- function(q) {
        target <- q * G0
        if (target > max(s$final)) return(NA_real_)
        oo <- order(s$final)
        stats::approx(s$final[oo], s$psi[oo], xout = target,
                      ties = "ordered")$y
      }
      p25 <- q_at(0.25); p75 <- q_at(0.75)
      if (is.finite(p25) && is.finite(p75) && p75 > p25) {
        sigma0 <- clip((p75 - p25) / 1.349, 0.03, 1)
        how_sigma <- "(psi at 75% of plateau - psi at 25%) / 1.349 from marginal plateau proportions"
      }
    }
    psi_start <- list(G = G0, psib = psib0, theta_h = theta_h0,
                      sigma = sigma0, how_psib = how_psib,
                      how_theta = how_theta, how_sigma = how_sigma,
                      summary = s)
  }
  ## marginal temperature summary
  temp_start <- NULL
  if (!is.null(temp_v)) {
    s <- .gf_ht_env_summary(x, units, factor(temp_v))
    s$temp <- as.numeric(rownames(s))
    G0 <- clip(max(s$final) * 1.02, 0.05, 0.99)
    ok <- is.finite(s$gr50) & s$final > 0.05
    tb0 <- min(s$temp) - 5; theta_t0 <- NA_real_
    how_tb <- "fallback: lowest temperature - 5 degrees"
    how_theta_t <- "fallback from median time at the fastest level"
    td0 <- if (any(ok)) s$temp[ok][which.max(s$gr50[ok])]
           else stats::median(s$temp)
    if (sum(ok) >= 2L) {
      sub <- s[ok & s$temp <= td0, ]
      if (nrow(sub) < 2L) sub <- s[ok, ]
      fit <- tryCatch(stats::lm(gr50 ~ temp, data = sub),
                      error = function(e) NULL)
      if (!is.null(fit) && coef(fit)[2L] > 0) {
        tb0 <- clip(-coef(fit)[1L] / coef(fit)[2L],
                    min(s$temp) - 15, min(s$temp) + 2)
        theta_t0 <- 1 / coef(fit)[2L]
        how_tb <- "x-intercept of median-rate regression on temperature over the sub-optimal range"
        how_theta_t <- "reciprocal slope of that regression"
      }
    }
    if (!is.finite(theta_t0) || theta_t0 <= 0) {
      fast <- s[which.max(ifelse(is.finite(s$gr50), s$gr50, -1)), ]
      theta_t0 <- max(fast$temp - tb0, 1) *
        if (is.finite(fast$t50)) fast$t50
        else max(x$meta$inspection_times)
    }
    ## Tc / sigmaTc from the descending plateau
    tc0 <- max(s$temp) + 5
    how_tc <- "fallback: highest temperature + 5 degrees"
    hi <- s[s$temp >= td0, ]; hi <- hi[order(hi$temp), ]
    if (nrow(hi) >= 2L && min(hi$final) < G0 / 2 &&
        max(hi$final) > G0 / 2) {
      oo <- order(hi$final)
      tc0 <- stats::approx(hi$final[oo], hi$temp[oo], xout = G0 / 2,
                           ties = "ordered")$y
      if (is.finite(tc0)) {
        tc0 <- tc0 + 2
        how_tc <- "temperature at half plateau (descending side) + 2 degrees"
      } else tc0 <- max(s$temp) + 5
    }
    tc0 <- max(tc0, td0 + 1)
    sigma_tc0 <- 4; how_sigma_tc <- "generic fallback 4 degrees"
    if (nrow(hi) >= 2L && min(hi$final) < 0.75 * G0 &&
        max(hi$final) > 0.75 * G0) {
      oo <- order(hi$final)
      t75 <- stats::approx(hi$final[oo], hi$temp[oo],
                           xout = 0.75 * G0, ties = "ordered")$y
      if (is.finite(t75) && tc0 > t75) {
        sigma_tc0 <- clip((tc0 - t75) / log(4), 0.5, 15)
        how_sigma_tc <- "(Tc start - temperature at 75% plateau) / log(4)"
      }
    }
    temp_start <- list(G = G0, tb = tb0, td = td0, tc = tc0,
                       theta_t = theta_t0, sigma_tc = sigma_tc0,
                       how_tb = how_tb, how_theta_t = how_theta_t,
                       how_tc = how_tc, how_sigma_tc = how_sigma_tc,
                       summary = s)
  }

  values <- stats::setNames(rep(NA_real_, length(reg$params)),
                            reg$params)
  mean_temp <- if (!is.null(temp_v)) mean(temp_v) else NA_real_
  for (p in reg$params) {
    v <- switch(p,
      G = max(if (!is.null(psi_start)) psi_start$G else 0,
              if (!is.null(temp_start)) temp_start$G else 0),
      Psib = psi_start$psib -
        if (model == "hydrothermal")
          0.03 * (mean_temp - temp_start$tb) else 0,
      Psib50 = psi_start$psib + psi_start$sigma * log(2) -
        if (model != "hydrotime_normal")
          0.03 * (mean_temp - temp_start$tb) else 0,
      sigmaPsib = psi_start$sigma,
      thetaH = , ThetaH = psi_start$theta_h,
      ThetaT = temp_start$theta_t,
      ThetaHT = , thetaHT = psi_start$theta_h *
        max(mean_temp - temp_start$tb, 1),
      Tb = temp_start$tb,
      Tc = temp_start$tc,
      Td = , To = temp_start$td,
      sigmaTc = temp_start$sigma_tc,
      kt = , Kt = 0.03,
      delta = clip(-(min(psi_v) - 0.05), 0.1, 5),
      b = b0)
    values[p] <- v
    how <- switch(p,
      G = "maximum marginal plateau proportion x 1.02, clipped to [0.05, 0.99]",
      Psib = paste0(psi_start$how_psib,
        if (model == "hydrothermal")
          "; shifted to Tb with kt start 0.03 MPa/degree" else ""),
      Psib50 = paste0("Psib start + sigma start x log(2)",
        if (model != "hydrotime_normal")
          ", shifted to Tb with Kt start 0.03 MPa/degree" else ""),
      sigmaPsib = psi_start$how_sigma,
      thetaH = , ThetaH = psi_start$how_theta,
      ThetaT = temp_start$how_theta_t,
      ThetaHT = , thetaHT =
        "theta_H start x (mean temperature - Tb start)",
      Tb = temp_start$how_tb,
      Tc = temp_start$how_tc,
      Td = "temperature with the fastest marginal median rate",
      To = "temperature with the fastest marginal median rate",
      sigmaTc = temp_start$how_sigma_tc,
      kt = , Kt = "declared generic start 0.03 MPa/degree (no data-derived shift attempted)",
      delta = "-(lowest psi - 0.05), as in the engine self-starter for log-logistic hydrotime",
      b = b_how)
    note(p, v, how)
  }
  list(values = values,
       table = do.call(rbind, notes[reg$params]))
}

.gf_ht_alt_starts <- function(derived, params, psi_levels,
                              temp_levels) {
  theta_nm <- intersect(c("thetaH", "ThetaH", "ThetaT", "ThetaHT",
                          "thetaHT"), params)
  shift_nm <- intersect(c("Psib", "Psib50"), params)
  out <- list()
  if (length(theta_nm)) {
    a <- derived; a[theta_nm] <- a[theta_nm] * 0.5
    out$derived_theta_half <- a
    a <- derived; a[theta_nm] <- a[theta_nm] * 2
    out$derived_theta_double <- a
  }
  if (length(shift_nm)) {
    a <- derived
    sig <- if ("sigmaPsib" %in% params) derived[["sigmaPsib"]] else 0.25
    a[shift_nm] <- a[shift_nm] - sig
    out$derived_threshold_shifted <- a
  } else if ("Tb" %in% params) {
    a <- derived; a["Tb"] <- a["Tb"] - 3
    out$derived_tb_shifted <- a
  }
  generic <- derived
  for (p in params) {
    generic[p] <- switch(p,
      G = 0.9,
      Psib = , Psib50 = if (length(psi_levels))
        min(psi_levels) - 0.5 else -1.5,
      sigmaPsib = 0.25,
      thetaH = , ThetaH = 1,
      ThetaT = 50,
      ThetaHT = , thetaHT = 20,
      Tb = if (length(temp_levels)) min(temp_levels) - 5 else 0,
      Tc = if (length(temp_levels)) max(temp_levels) + 5 else 40,
      Td = , To = if (length(temp_levels))
        stats::median(temp_levels) else 25,
      sigmaTc = 4,
      kt = , Kt = 0.02,
      delta = if (length(psi_levels))
        max(-(min(psi_levels) - 0.05), 0.1) else 1,
      b = 3,
      derived[p])
  }
  out$generic <- generic
  out
}

## ---- internal: single engine adapter -------------------------------------
## The only drmte() call site for hydrothermal models: partial interval
## counts, drcSeedGerm fct, declared starts and bounds.
.gf_ht_adapter <- function(dat, reg, start, lower, upper) {
  drmte <- getExportedValue("drcte", "drmte")
  fct <- getExportedValue("drcSeedGerm", reg$engine)()
  start <- unname(start[reg$params])
  lowerl <- unname(lower[reg$params])
  upperl <- unname(upper[reg$params])
  form <- if (identical(reg$covs, "psi"))
    count ~ t_start + t_end + Psi
  else if (identical(reg$covs, "temp"))
    count ~ t_start + t_end + Temp
  else count ~ t_start + t_end + Psi + Temp
  warns <- character()
  call_expr <- quote(drmte(form, data = dat, fct = fct, start = start,
                           lowerl = lowerl, upperl = upperl))
  fit <- tryCatch(withCallingHandlers(
    utils::capture.output(
      utils::capture.output(fit_eval <- eval(call_expr),
                            type = "message"),
      type = "output"),
    warning = function(w) {
      msg <- conditionMessage(w)
      if (!grepl("uses 'factr'", msg, fixed = TRUE))
        warns <<- c(warns, msg)
      invokeRestart("muffleWarning")
    }),
    error = function(e) stop(conditionMessage(e), call. = FALSE))
  fit <- fit_eval
  if (length(coef(fit)) != length(reg$params))
    stop("Engine returned ", length(coef(fit)),
         " coefficients but model ", reg$engine, " has ",
         length(reg$params), " parameters.", call. = FALSE)
  list(fit = fit, warnings = unique(warns))
}

## ---- internal: environment diagnostics -----------------------------------

.gf_ht_environment <- function(x, units, psi_v, temp_v, need_psi,
                               need_temp, model, reg, cf, last_time) {
  group <- interaction(if (need_psi) psi_v else 1,
                       if (need_temp) temp_v else 1, drop = TRUE)
  s <- .gf_ht_env_summary(x, units, group)
  combos <- unique(data.frame(
    psi = if (need_psi) psi_v else NA_real_,
    temp = if (need_temp) temp_v else NA_real_))
  combos <- combos[order(combos$temp, combos$psi), , drop = FALSE]
  key_s <- rownames(s)
  key_c <- interaction(if (need_psi) combos$psi else 1,
                       if (need_temp) combos$temp else 1, drop = TRUE)
  s <- s[match(as.character(key_c), key_s), , drop = FALSE]
  fun <- getExportedValue("drcSeedGerm", paste0(reg$engine, ".fun"))
  args <- list(time = last_time)
  if (need_psi) args$Psi <- combos$psi
  if (need_temp) args$Temp <- combos$temp
  for (p in reg$params) args[[p]] <- unname(cf[[p]])
  model_final <- tryCatch(
    as.numeric(do.call(fun, args)),
    error = function(e) rep(NA_real_, nrow(combos)))
  data.frame(psi = combos$psi, temp = combos$temp,
             n_units = s$n_units, observed_final = s$final,
             model_final = model_final,
             residual = s$final - model_final,
             observed_t50 = s$t50, stringsAsFactors = FALSE)
}

## Save/restore RNG state around a seeded computation.
.gf_seed_guard <- function(seed) {
  if (is.null(seed)) return(function() invisible(NULL))
  if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    old <- get(".Random.seed", envir = .GlobalEnv)
    set.seed(seed)
    function() assign(".Random.seed", old, envir = .GlobalEnv)
  } else {
    set.seed(seed)
    function() if (exists(".Random.seed", envir = .GlobalEnv,
                          inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }
}
