# germinaFlow 0.6.0

Phase 7 (documentation and release). Minor version bump: one new
public function, `GF_report_bundle()`, plus the full documentation
set; no breaking change and no change to the defaults of the
Phase 2-6 functions. In particular the percentile defaults of
`GF_tte()` and `GF_indices()` are unchanged (their measured
undercoverage and the t-inflated alternative are documented, not
silently switched), and grouping letters still await a public
`SK_estimands()` entry point in ScottKnottX -- neither pending
decision was taken in this phase.

* `GF_report_bundle()`: self-contained HTML report for any
  combination of package objects -- declared design, one section per
  analysis (`GF_table()` with notes and column definitions, figure
  with alt text, seeds/`B`/`B.used` reproducibility), declared
  limitations, `sessionInfo()`; no raw data by default (opt-in only),
  overwrite protection, numbers copied from the objects, never
  recomputed. Closes the Phase 1 gap L8.
* Twelve detailed vignettes (v00-v11): integrative overview,
  classical indices and their limits, censoring and time-to-event,
  capacity x speed x uniformity (`d`, `e`, `b`), design and the
  experimental unit, comparison and letters, hydro/thermal/
  hydrothermal time, vigor and lot decisions, bootstrap contexts
  and power, an ecological dormancy case, an agronomic lots x
  treatment case, and the state of the art against `GerminaR`,
  `SeedCalc`, `germinationmetrics` and `drcte`. Each with simulated
  data of declared truth, step-by-step interpretation, common
  mistakes and a reporting checklist.
* 24 SVG infographics with a 24-page atlas PDF and an HTML index
  (`inst/infographics/`); quantitative panels use only frozen
  numbers from the phase validation reports, with the source cited,
  and schematic panels are marked as schematic.
* Eight thematic cheatsheets (`inst/cheatsheets/`), a cookbook of
  28 executed topics with recorded evidence (`inst/cookbook/`), and
  a reference companion with verified DOIs (`inst/references/`).
* Validation executor with static/smoke/full profiles and 20
  release criteria, plus a Windows 11 validation guide
  (`inst/validation/`).
* README completed for publication: `remotes` installation (quick,
  with vignettes, and with all dependencies including `Suggests`),
  self-contained executed examples, and an infographics section.

# germinaFlow 0.5.0

Phase 6 (graphics and tables), closing the Phase 1 gap L8
(fragmented presentation without accessibility). Minor version bump:
new public API (`GF_table()`, `GF_plot()`, `GF_plot_alt_text()`,
`GF_save_plot()`), no breaking change to the Phase 2-5 functions and
no change to their defaults (in particular the percentile defaults of
`GF_tte()` and `GF_indices()` are unchanged, and grouping letters
still await a public `SK_estimands()` entry point in ScottKnottX --
neither pending decision was taken in this phase). The one visible
change to existing behaviour is `plot()` for indices objects, which
now delegates to `GF_plot()` (same default index, `"grp"`, now a
forest plot with the consolidated theme and alt text).

* `GF_table()`: consolidated interpretation table per
  cell/estimand for every object the package produces (data,
  preflight, indices, descriptive curve, time-to-event, diagnostic,
  comparisons, bootstrap, hydrothermal, vigor, power), in one long
  format with common columns (`source`, `cell`, `estimand`,
  `estimate`, `ci_lower`, `ci_upper`, `conf.level`, `ci_method`,
  `n_units`, `flag`) plus object-specific columns. Numbers are copied
  from the fitted objects, never recomputed with a different method.
  Flags make the reading explicit: `d` not identified (no final
  plateau), parameters on a declared bound, undefined indices with
  reasons, degenerate zero-width intervals, excluded contrasts
  (tabled as `NA` rows with the exclusion reason, never silently
  dropped), power fit failures counted as non-rejections, and
  non-inferential bootstrap contexts. Attributes carry the source
  class, caveat notes copied from the object, and a definition of
  every column. It is the accessible textual version of every
  `GF_plot()` figure.
* `GF_plot()`: editable `ggplot2` figures for every object --
  cumulative germination curves per cell with per-unit lines and a
  pointwise between-unit t band (never a per-seed band), partial-count
  panels, pre-flight final-proportion dots, index/vigor forests,
  descriptive Hill curves with the descriptive-only caveat,
  time-to-event model curves plateauing at `d` with observed units
  and a pointwise bootstrap percentile band from the stored refits,
  Turnbull/AFT diagnostic curves, contrast forests on the correct
  scale (log scale with reference 1 for odds ratios/ratios, linear
  with reference 0 for differences, adjusted p-values annotated),
  bootstrap estimand forests, hydrothermal response (observed versus
  model final germination against psi/temperature) and parameter
  forests with bound flags, joint capacity-vigor scatter and
  between-unit correlation forests, and power curves over units/seeds/
  duration with Monte Carlo ribbons, target line and the recommended
  scenario ringed. Okabe-Ito colourblind-safe palette, redundantly
  encoded by linetype/shape; more than eight series warn and use
  evenly spaced hues. Consolidated theme with sizes fixed in points,
  identical at 300 dpi, 600 dpi and in PDF/SVG. Every figure carries
  alt text generated from the data drawn and the data behind the
  figure (`gf_plot_data` attribute), which agrees with `GF_table()`.
  `plot()` methods for all germinaFlow classes delegate to
  `GF_plot()`.
* `GF_plot_alt_text()` retrieves the alt text (it survives `+`, and
  can be requested straight from a germinaFlow object);
  `GF_save_plot()` saves PNG/TIFF/JPEG at 300/600 dpi or PDF/SVG
  vector and writes the `.alt.txt` sidecar next to the figure.
* Visual audit: a representative set of figures (every `GF_plot()`
  variant, ecological/agronomic/diagnostic cases and edge cases --
  cell without germination, many cells, long labels) was rendered at
  300 dpi, inspected one by one, corrected and re-inspected; the
  record, including honest remaining limitations (label overlap in
  dense figures, where `GF_table()` and the alt text are
  authoritative), is in the Phase 6 working papers.

# germinaFlow 0.4.0

Phase 5 (hydrothermal time, vigor and power). Minor version bump:
new public API (`GF_hydrothermal()`, `GF_vigor()`, `GF_power()`),
and `GF_compare()`/`GF_bootstrap()` extended to vigor objects; no
breaking change to the Phase 2-4 functions and no change to their
defaults (in particular the percentile defaults of `GF_tte()` and
`GF_indices()` are unchanged -- migrating them to the t-inflated
interval remains a pending decision, as recorded in Phase 4).

* `GF_hydrothermal()`: hydrotime (`HTE1`, `HTnorm`), thermal-time
  (`TTERF`) and hydrothermal-time (`HTTEM`, `HTTnorm.M`,
  `HTTnorm.BS`, `HTTLL.M`) models orchestrating `drcSeedGerm`
  through `drcte::drmte()` with partial interval counts (never
  `drm()` on cumulative proportions), both engines staying in
  Suggests with actionable errors when absent. Temperature and water
  potential are unit-level columns declared in `GF_data()`. The
  Phase 1 gap L6 is addressed directly: starting values are derived
  from the data (plateau proportions, interpolated median times,
  median-rate regressions, pooled logit slope) with the derivation
  recorded per parameter, physiological bounds are declared and
  recorded, alternative starts are tried in a documented order when
  a fit fails or lands out of bounds (every attempt recorded;
  multi-start selection by log-likelihood is the default because
  bounded optimisation was observed to land in a local optimum for
  `HTnorm` on `rape`, logLik -1802 vs -1467 from another start), and
  confidence intervals come from bootstrap resampling of
  experimental units within environment strata (whole blocks in
  blocked designs), t-inflated by default as in Phase 4.
  Parameterisations are not confused: `Psib` in the
  shifted-exponential models is the threshold at which plateau and
  rate reach zero, with derived `Psib50 = Psib + sigmaPsib*log(2)`
  reported with its own interval; `Tc` likewise with derived
  `Tc50`. Identifiability guards error on missing/non-numeric/NA
  environmental columns, too few psi/T levels, confounded psi and T
  and insufficient events, and flag parameters on a bound as not
  identified. Variants that degenerated in Phase 5 spikes (`TTEM`
  with G = 12.5 on `barley`, `HTTLL.BS` on a `hordeum` subset) and
  the remaining distribution variants are deliberately not offered
  in this version, with the reason documented.
* `GF_vigor()`: seedling shoot/root/total lengths aggregated to the
  experimental unit (seedlings are measured individuals, never
  replicates), with Sako/Castan growth, uniformity (both variants)
  and vigor indices in the exact form `SeedCalc` implements them
  (cross-checked numerically to machine precision), between-unit
  bootstrap intervals per design cell, and `NA` with recorded
  reason for units without seedlings. With the germination objects
  supplied, a joint capacity x speed x uniformity x vigor table per
  cell/lot and trait correlations estimated between units (pooled
  and cell-centred, with n units and Fisher-z intervals) close the
  Phase 1 gap L7. `GF_compare()` now accepts vigor objects (log
  scale for positive lengths/growth, identity for uniformity/vigor
  indices) and `GF_bootstrap()` gains units/blocks/strata/
  permutation contexts for vigor; seeds/parametric contexts are
  refused for vigor with a clear error. Degenerate bootstrap
  intervals/contrasts (zero width because every unit in a cell has
  the same index value) are warned about and recorded, never
  presented as precision.
* `GF_power()`: power and sample-size planning by simulation with
  known truth (log-logistic event times, never-germinating fraction,
  between-unit heterogeneity on logit d / log e, interval censoring
  on the declared inspection grid) over units per cell, seeds per
  unit and assay duration, for effects on d (`delta_d`), e
  (`ratio_e`) or P(t), starting from declared parameters or a
  `GF_tte()` fit. Decision rules: cluster-robust sandwich Wald test
  on the saturated interval-censored model (default), t-inflated
  unit-bootstrap interval, or a unit-level Welch t planning
  approximation that needs no engine; a precision criterion
  (interval half-width target) is also available. Fit failures are
  counted per scenario, headline power counts them as
  non-rejections (declared rule) with conditional power alongside,
  every power estimate carries a Clopper-Pearson Monte Carlo
  interval, and cost (fits implied, seconds per replicate) is
  recorded. The recommendation is the smallest scenario reaching
  the target power, or an explicit none-in-grid note.

# germinaFlow 0.3.0

Phase 4 (comparison and uncertainty). Minor version bump: new public
API (`GF_compare()`, `GF_bootstrap()`), no breaking change to the
Phase 2-3 functions (`GF_indices()` objects now also store the data
object, and `GF_tte()` objects store profile design matrices, both
additive).

* `GF_compare()`: pairwise contrasts between design cells/profiles on
  declared estimands of a `GF_tte()` fit or of `GF_indices()`, on the
  declared inference scales (logit for d and P(t) with a recorded
  half-seed guard against d -> 0/1, log for e/T50/quantiles/b and
  positive indices, identity for the uncertainty index). Primary
  contrast is an odds ratio (logit) or ratio (log), with the
  natural-scale difference alongside, both with percentile intervals
  from one declared bootstrap distribution (stored `GF_tte()`
  bootstrap by default, a supplied `GF_bootstrap()` object, or a fresh
  unit/block bootstrap; sources are never mixed and are recorded per
  contrast). The comparison family (pairs x estimands) is declared in
  the object; bootstrap p-values (never exactly 0) are Holm-adjusted
  by default over the whole family (Bonferroni with simultaneous
  intervals, BH and none also available and declared). Cells where d
  is not identified are excluded from d contrasts by default, listed
  in `$excluded`, with P(t_end) as the identified alternative.
* Grouping letters: `GF_compare(letters = TRUE)` checks the installed
  ScottKnottX at runtime for a public `SK_estimands(theta, vcov,
  labels, scale)` entry point. It does not exist in the installed
  ScottKnottX, so no letters are invented: the status, the missing
  piece and the pending decision are recorded in `$letters_status`,
  and `$letters_input` carries theta/vcov/labels/scale per estimand
  from the same bootstrap distribution, ready for that entry point.
  Scott-Knott is never reimplemented inside germinaFlow.
* `GF_bootstrap()`: bootstrap in declared contexts -- units within
  cell, whole blocks, declared strata (never mixed), seeds within
  unit (diagnostic only, flagged non-inferential and refused by
  `GF_compare()`), parametric simulation from the fitted `GF_tte()`
  model, and permutation of cell labels as a null distribution (not
  an interval). Each context records its resampling unit, what it
  measures and what it does not measure. Percentile (default), normal
  and BCa (units/blocks, delete-one jackknife) intervals on the
  inference scale; B/seed/B.used/B.failed recorded.
* Coverage simulation (known-truth log-logistic, unit heterogeneity,
  B = 99; DIC with 4/6/8/12 units per cell at 50 seeds, 4 units at 25
  seeds, factorial RCBD with 4/8 blocks, a 7-day short assay and an
  extreme d = 0.98/0.15 assay; NREP = 200 for the main 4- and 8-unit
  DIC scenarios, 50-100 for secondary scenarios, declared with Monte
  Carlo intervals for every coverage number): percentile
  unit-bootstrap intervals undercover at field replication (pooled
  main DIC coverage 0.828 for d, 0.835 for e, 0.836 for b, 0.825 for
  P(t_end); 0.77-0.83 at 4 units per cell), while the t-inflated
  bootstrap-SD interval that `GF_bootstrap()`/`GF_compare()` use by
  default covers 0.951/0.929/0.933/0.938 pooled and 0.949 pooled at
  4 units per cell. RCBD block bootstrap remains below nominal even
  with the t inflation (0.906 with 4 blocks, 0.874 with 8, pooled
  estimands) and is reported as such. No bootstrap refit failed in
  DIC scenarios; factorial RCBD refits failed at mean B.failed 0.94
  (4 blocks) and 0.06 (8 blocks) of 99, with 2 of 50 initial fits
  failing in the 8-block scenario -- all recorded, never hidden.
* Plateau criterion calibrated by the same simulation (2,092
  cell-replicates): `d` is now flagged identified when the fitted
  model predicts at least 90% of the germinable fraction expressed by
  t_end (G(t_end) >= 0.90), replacing the Phase 3 observed-plateau
  rule (>= 80% of units event-free in the last two inspections and
  none at the last), which identified only 15.8% of cells without
  discriminating estimation error (mean |d_hat - d| 0.025 identified
  vs 0.027 flagged). The calibrated rule identifies 90.9% with mean
  error 0.024 vs 0.051 in flagged cells and P(|error| > 0.05) 0.11
  vs 0.45. The old rule is retained as `d_identified_old` in the
  identifiability table and as the descriptive pre-flight plateau.

# germinaFlow 0.2.0

Phase 3 (time-to-event). Minor version bump: new public API
(`GF_tte()`, `GF_curve()`, `GF_tte_diag()`), no breaking change to
the Phase 2 functions.

* `GF_tte()`: interval-censored time-to-event model with a
  never-germinating fraction, orchestrating `drcte::drmte()` through a
  single internal adapter (`drcte` stays in Suggests, with an
  actionable error when absent). Log-logistic (default), log-normal
  and Weibull distributions; which of b/d/e vary by design cell is
  declared (`params_by`, default d+e) or selected by likelihood-ratio
  test among nested candidates; factorial/block/dose structure via
  per-parameter formulas (identity-scale predictor, spike-verified).
  Estimands per cell/profile: d, e, b, T10/T50/T90 of the germinable
  fraction and absolute P(t), with percentile bootstrap intervals
  resampling experimental units (whole blocks in blocked designs;
  B/seed/B.used/B.failed recorded). Cluster-robust sandwich SEs only
  for the saturated cell model, the one case verified clean in the
  engine -- with restricted `pmodels` the engine's `summary(units =)`
  returns absurd SEs or fails, so the package returns `NA` with an
  explicit note instead. d is bounded by 1 by default and flagged
  not identified (with a warning and P(t_end) as the alternative
  estimand) when the cell has no final plateau. Removed seeds follow
  a declared rule (`removals = "censor"` default, `"nongerminated"`,
  `"exclude"`), validated by simulation with known truth.
* `GF_curve()`: descriptive four-parameter Hill curve by least
  squares on cell-mean cumulative proportions, with an explicit
  warning and recorded caveat that least squares on cumulative totals
  ignores interval censoring; optional between-unit bootstrap.
* `GF_tte_diag()`: independent diagnostic via `survival` -- Turnbull
  NPMLE per cell and a no-cure AFT model, documenting that the AFT
  cannot estimate d and inflates its median when a cure fraction
  exists. Works without `drcte`.
* Numerical regression against `drmte()` direct and against the
  `drcSeedGerm` datasets (rape, hordeum, phalaris, barley) in
  testthat, within declared tolerances; known-truth recovery of
  d/e/b under daily interval censoring.

# germinaFlow 0.1.0

First release (Phase 2: data structure and classical indices).

* `GF_data()`: canonical design-aware data structure — unit table, long
  unit × interval table of partial counts with the obligatory final
  `t_end = Inf` right-censored row, and the design specification (CRD, RCBD
  or factorial; treatment/block/unit roles) stored as an object. Partial or
  declared cumulative input counts (cumulative converted with a monotonicity
  check), declared denominator (seeds sown or viable seeds), optional
  removals during the assay, and clear validation errors.
* `GF_preflight()`: structured pre-flight diagnostic — final germinated and
  censored fractions, final plateau, 0%/100% at the first inspection,
  replication per design cell, irregular inspection intervals, assay
  duration versus censoring, and a recorded model recommendation.
* `GF_indices()`: classical germination indices per experimental unit
  (germinability, Maguire, Timson, mean time and rate, variance/CV of time,
  Kotowski CVG, interpolated T10/T50/T90 with declared basis, uniformity,
  synchrony, uncertainty) with design-cell summaries and between-unit
  confidence intervals by bootstrap resampling of units (or t intervals).
  Undefined indices are `NA` with a recorded reason.
* Numerical cross-checks against SeedCalc, germinationmetrics and GerminaR
  are recorded in the project validation report; definitional divergences
  (T50 basis, time-variance denominator, Timson and CVG variants) are
  documented rather than hidden.
