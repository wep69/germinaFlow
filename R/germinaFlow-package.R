#' germinaFlow: Germination Assays with Declared Experimental Design
#'
#' Design-aware analysis of seed germination, emergence and vigor assays.
#' The experimental design (completely randomized, randomized complete
#' block, or factorial), the experimental unit (dish, tray, roll or plot)
#' and the germination denominator (seeds sown or viable seeds) are
#' declared once in [GF_data()] and carried through every analysis, so that
#' uncertainty is quantified between experimental units and never between
#' seeds within a unit (which would be pseudoreplication).
#'
#' The current version provides the canonical interval-censored data structure
#' ([GF_data()]), a pre-flight diagnostic of censoring, plateau,
#' identifiability and replication ([GF_preflight()]), the classical
#' germination indices per experimental unit with between-unit confidence
#' intervals by bootstrap resampling of units within design cells
#' ([GF_indices()]), an interval-censored time-to-event model with a
#' never-germinating fraction orchestrating \pkg{drcte} ([GF_tte()],
#' optional \code{Suggests} with graceful degradation), a descriptive
#' Hill curve with an explicit censoring caveat ([GF_curve()]), and an
#' independent Turnbull/no-cure-AFT diagnostic via \pkg{survival}
#' ([GF_tte_diag()]), design-cell contrasts on declared estimands with
#' a declared family and multiplicity adjustment ([GF_compare()]), and
#' bootstrap in declared resampling contexts ([GF_bootstrap()]).
#' [GF_hydrothermal()] fits hydrotime, thermal-time and
#' hydrothermal-time models orchestrating \pkg{drcSeedGerm} through
#' \code{drcte::drmte()} with data-derived starts, declared bounds
#' and unit/block bootstrap intervals; [GF_vigor()] aggregates
#' seedling lengths to the experimental unit (Sako/Castan indices)
#' and joins germination and vigor per cell; [GF_power()] plans
#' replication, seeds per unit and assay duration by simulation.
#' [GF_table()] is the consolidated interpretation table per
#' cell/estimand and the accessible textual version of every figure;
#' [GF_plot()] returns editable \pkg{ggplot2} figures (cumulative and
#' partial curves with between-unit bands, model curves with bootstrap
#' bands, estimand/contrast forests, hydrothermal response, vigor and
#' power curves) in the Okabe-Ito palette with alt text
#' ([GF_plot_alt_text()], [GF_save_plot()]).
#' [GF_viability()] fits the Ellis--Roberts viability equation with
#' the Mead & Gray respondent fraction \eqn{c_V} (species constants
#' user-supplied, never invented; dormancy/extrapolation warnings
#' recorded and signalled). [GF_bayes()] is an opt-in Bayesian
#' Beta-binomial partial pooling of final germinability by design
#' cell (deterministic grid engine, declared priors with sensitivity
#' table; never replaces the frequentist default). [GF_wavelet()] is
#' an exploratory Morlet wavelet/coherence analysis of germination
#' increments only (cumulative input refused, COI always shown,
#' significance contour only under a named null, four-panel figure
#' with alt text).
#' [GF_report_bundle()] collects any combination of these objects --
#' declared design, pre-flight, method summaries, consolidated
#' tables, figures with alt text, reproducibility records and
#' session info -- into one self-contained HTML report (figures
#' embedded, no external files, no raw data by default), recording
#' computational failures instead of aborting.
#' Grouping letters are computed through the public
#' estimands-plus-covariance entry point
#' \code{ScottKnottX::SK_estimands()} (published development version
#' 0.4.0.9001; checked at runtime by [GF_compare()], declared
#' direction, never reimplemented here, omitted with the reason
#' recorded when ScottKnottX is absent or too old).
#'
#' @section Not GerminaR, not germinationmetrics:
#' \pkg{germinaFlow} is a different package from \pkg{GerminaR}
#' (Lozano-Isla et al. 2019, \doi{10.1111/1440-1703.1275}) and from
#' \pkg{germinationmetrics}. Those packages (and \pkg{SeedCalc}) compute
#' classical indices per replicate; \pkg{germinaFlow} adds the declared
#' experimental design, the experimental unit as a first-class entity,
#' between-unit confidence intervals for the indices, and a
#' censoring/identifiability pre-flight. The \code{GF_} prefix avoids any
#' collision with \pkg{GerminaR}'s \code{ger_} functions, so the packages
#' can be loaded together for numerical cross-checks.
#'
#' @references
#' Ranal, M. A. & Santana, D. G. de (2006). How and why to measure the
#' germination process? \emph{Revista Brasileira de Botanica} 29(1): 1--11.
#' \doi{10.1590/S0100-84042006000100002}
#'
#' Maguire, J. D. (1962). Speed of germination -- aid in selection and
#' evaluation for seedling emergence and vigor. \emph{Crop Science} 2(2):
#' 176--177. \doi{10.2135/cropsci1962.0011183X000200020033x}
#'
#' Onofri, A., Mesgaran, M. B. & Ritz, C. (2022). A unified framework for
#' the analysis of germination, emergence, and other time-to-event data in
#' weed science. \emph{Weed Science} 70(3): 259--271.
#' \doi{10.1017/wsc.2022.8}
#'
#' @keywords internal
#' @importFrom ggplot2 aes geom_errorbar geom_point ggplot labs theme_minimal
#' @importFrom graphics plot
#' @importFrom methods is
#' @importFrom stats ave coef cov logLik p.adjust pchisq plogis pnorm qlogis qnorm quantile qt sd vcov
#' @importFrom survival Surv
#' @importFrom utils combn globalVariables tail
"_PACKAGE"

utils::globalVariables(c(
  "cell", "mean", "ci_lower", "ci_upper", "prop", "time", "count",
  "t_start", "t_end", "unit_orig",
  ## GF_plot() aesthetics (Phase 6)
  "cumulative", "partial", "unit_id", "estimate", "label_wrapped",
  "series", "facet", "ref", "note", "note_x", "observed", "fitted",
  "t", "F_turnbull", "final_frac", "x", "model_final",
  "observed_final", "vigor_index", "vigor_index_ci_lower",
  "vigor_index_ci_upper", "xval", "xlo", "xhi", "power", "mc_lower",
  "mc_upper"))
