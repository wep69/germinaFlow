# germinaFlow

Design-aware analysis of seed germination, emergence and vigor assays in R.

The experimental design (completely randomized, randomized complete block, or
factorial), the experimental unit (dish, tray, roll or plot) and the
germination denominator (seeds sown or viable seeds) are declared once and
carried through every analysis, so uncertainty is quantified **between
experimental units** — never between seeds within a unit, which would be
pseudoreplication.

## What version 0.6.0 provides

- `GF_data()` — canonical data structure: a unit table (one row per
  experimental unit, with design factors, block, seeds sown, viable seeds and
  the declared denominator), a long unit × interval table of partial counts
  including the obligatory final `t_end = Inf` row carrying the seeds that did
  not germinate (right censoring made auditable), and the design specification
  stored as an object. Partial or cumulative input counts are accepted
  (declared); cumulative counts are converted with a monotonicity check.
- `GF_preflight()` — pre-flight diagnostic before any model: final germinated
  and censored fractions, final plateau, units at 0% or 100% at the first
  inspection (identifiability), units per design cell (bootstrap and sandwich
  replication warnings), irregular inspection intervals, assay duration versus
  censoring, and a recorded model recommendation (indices only /
  time-to-event / hydrothermal time). Flags are structured data, not just text.
- `GF_indices()` — classical indices per experimental unit (germinability,
  Maguire speed index, Timson index, mean germination time and rate, variance
  and CV of germination time, Kotowski velocity coefficient, interpolated
  T10/T50/T90 with a declared basis, uniformity, synchrony Z and uncertainty
  U in bits), summarised by design cell with mean, between-unit SD, number of
  contributing units and a confidence interval obtained by bootstrap
  resampling of **units** within the cell (or a between-unit t interval).
  Undefined indices are `NA` with a recorded reason, never disguised zeros.

- `GF_tte()` — interval-censored time-to-event model with a
  never-germinating fraction, orchestrating the validated
  [drcte](https://CRAN.R-project.org/package=drcte) engine (optional
  `Suggests`, graceful degradation when absent). Log-logistic,
  log-normal or Weibull event times; germinable fraction `d`, model
  median `e` (T50), uniformity `b`, T10/T90 and absolute `P(t)` per
  design cell or covariate profile, with bootstrap intervals resampling
  experimental units (whole blocks in blocked designs). Which
  parameters vary by cell is declared or selected by likelihood-ratio
  test; block enters as a fixed effect or bootstrap stratification;
  `d` is flagged not identified (with `P(t_end)` as the alternative
  estimand) when a cell has no final plateau.
- `GF_curve()` — descriptive four-parameter Hill curve by least squares
  on cumulative proportions, with an explicit warning that this ignores
  interval censoring. For comparability with the older literature, not
  for inference.
- `GF_tte_diag()` — independent diagnostic via
  [survival](https://CRAN.R-project.org/package=survival): Turnbull
  NPMLE per cell and a no-cure AFT model (which cannot estimate `d`
  and inflates its median when a cure fraction exists). Works without
  drcte.

- `GF_compare()` — pairwise contrasts between design cells on declared
  estimands (from `GF_tte()` or `GF_indices()`), computed on the
  inference scale (logit for `d` and `P(t)`, log for `e`/T50/quantiles/`b`
  and positive indices) so the primary contrast is an odds ratio or a
  ratio, with the natural-scale difference alongside. One declared
  bootstrap distribution is the single source of uncertainty (never
  mixed with sandwich/model covariances); the comparison family
  (pairs × estimands) is declared in the object and p-values are
  Holm-adjusted by default. Cells where `d` is not identified (no final
  plateau) are excluded from `d` contrasts by default, with `P(t_end)`
  as the identified alternative.
- `GF_bootstrap()` — bootstrap in declared resampling contexts: units
  within cell, whole blocks, declared strata (never mixed), seeds
  within unit (**diagnostic only** — pseudoreplication if used for
  inference, and `GF_compare()` refuses it), parametric simulation from
  the fitted model, and permutation as a null distribution for testing
  (not an interval). t-inflated bootstrap-SD intervals by default (percentile intervals
  undercover at 4 units/cell in the coverage simulation; percentile,
  normal and BCa also available) on the inference scale; `B`/`seed`/`B.used`/`B.failed` always recorded.

**Grouping letters:** not yet available, and not faked. Letters need a
public estimands-plus-covariance entry point in ScottKnottX (proposed
`SK_estimands(theta, vcov, labels, scale)`); `GF_compare(letters = TRUE)`
checks the installed ScottKnottX at runtime, records exactly what is
missing, and returns `theta`/`vcov`/`labels`/`scale` per estimand ready
for that entry point. Scott-Knott partitioning is never reimplemented
inside germinaFlow.

- `GF_hydrothermal()` — hydrotime, thermal-time and
  hydrothermal-time models (Bradford 2002; Onofri et al. 2018)
  orchestrating [drcSeedGerm](https://CRAN.R-project.org/package=drcSeedGerm)
  through `drcte::drmte()` with partial interval counts, data-derived
  starting values with recorded derivations, declared physiological
  bounds, documented alternative starts (failures recorded, never
  hidden) and bootstrap intervals resampling experimental units
  (whole blocks when blocked) for Tb, Tc, psi_b(50), sigma_psi_b and
  the hydro/thermal/hydrothermal-time constants. Threshold and
  median parameterisations are distinguished, with derived
  psi_b(50)/Tc(50) estimands.
- `GF_vigor()` — seedling shoot/root lengths aggregated to the
  experimental unit (seedlings are not replicates): Sako/Castan
  growth, uniformity and vigor indices with between-unit intervals,
  `NA` with reason for units without seedlings, a joint
  capacity x speed x uniformity x vigor table per cell/lot, and
  trait correlations estimated between units. `GF_compare()` and
  `GF_bootstrap()` also accept vigor objects.
- `GF_power()` — power/sample-size planning by simulation with known
  truth over units per cell, seeds per unit and assay duration, for
  effects on d, e/T50 or P(t), with declared decision rule
  (cluster-robust sandwich, unit bootstrap, or unit-level t),
  Monte Carlo intervals, recorded fit failures and computational
  cost, and a smallest-scenario recommendation.

- `GF_table()` / `GF_plot()` — consolidated interpretation table per
  cell/estimand (estimates, intervals, interval method, units, flags:
  `d` not identified, parameters on a bound, undefined indices,
  excluded contrasts) as the accessible textual version of every
  figure, and editable ggplot2 figures for every object: cumulative
  and partial curves with per-unit lines and between-unit bands (never
  per-seed bands), model curves plateauing at `d` with bootstrap
  bands, estimand/contrast forests with the correct reference line
  (1 for odds ratios/ratios on a log scale, 0 for differences),
  hydrothermal response against psi/temperature, vigor and power
  curves. Okabe-Ito colourblind-safe palette with redundant
  linetype/shape encoding, theme identical at 300/600 dpi and in
  PDF/SVG, alt text generated from the data drawn
  (`GF_plot_alt_text()`, `GF_save_plot()` with `.alt.txt` sidecar).
  `plot()` methods delegate to `GF_plot()`.

- `GF_report_bundle()` — one self-contained HTML report for any
  combination of the objects above: declared design, interpretation
  tables, figures with alt text, intervals, pre-flight and
  `sessionInfo()`, with no raw data by default and overwrite
  protection. Numbers are copied from the objects, never recomputed.

The core (data, pre-flight, indices, curve, diagnostic, vigor,
tables and figures,
comparison of indices/vigor, bootstrap) needs no suggested engine;
`GF_tte()`, `GF_hydrothermal()` and the model-based `GF_power()`
rules use `drcte`/`drcSeedGerm` as optional `Suggests`.

## Not GerminaR, not germinationmetrics

`germinaFlow` is a different package from
[GerminaR](https://CRAN.R-project.org/package=GerminaR) (Lozano-Isla et al.
2019, doi:10.1111/1440-1703.1275) and from
[germinationmetrics](https://CRAN.R-project.org/package=germinationmetrics).
Those packages (and SeedCalc) compute classical indices per replicate;
`germinaFlow` adds the declared experimental design, the experimental unit as
a first-class entity, between-unit confidence intervals for the indices, a
censoring/identifiability pre-flight, and design-aware
time-to-event modelling on top of the established engines. The `GF_` prefix
avoids any collision with GerminaR's `ger_` functions, so the packages can be
loaded together for numerical cross-checks.

## Installation

`germinaFlow` is not yet on CRAN. Install from GitHub with
[remotes](https://CRAN.R-project.org/package=remotes)
(`install.packages("remotes")` first if needed).

Quick install, without building the vignettes:

```r
remotes::install_github("wep69/germinaFlow")
```

Full install, building the twelve vignettes:

```r
remotes::install_github("wep69/germinaFlow", build_vignettes = TRUE)
```

Optional: also install every dependency, including the suggested
engines (`drcte`, `drcSeedGerm`) needed by `GF_tte()` and
`GF_hydrothermal()`, updating already-installed packages:

```r
remotes::install_github("wep69/germinaFlow", build_vignettes = TRUE,
                        dependencies = TRUE, upgrade = "always")
```

Use `upgrade = "ask"` instead for the conservative variant that asks
before updating each package. With
[pak](https://CRAN.R-project.org/package=pak) the equivalent is
`pak::pak("wep69/germinaFlow")`. From a local source tarball:
`install.packages("germinaFlow_0.6.0.tar.gz", repos = NULL, type = "source")`.

## Documentation and infographics

Twelve detailed vignettes (`vignette(package = "germinaFlow")` after a
full install) cover the workflow end to end, each with simulated data
of declared truth, step-by-step interpretation, common mistakes and a
reporting checklist. The package also ships, under `inst/`:

- **Infographics**: 24 SVG panels with a single-file atlas,
  [`inst/infographics/atlas-infograficos.pdf`](inst/infographics/atlas-infograficos.pdf),
  plus an HTML index and a catalog. Quantitative panels use only
  numbers frozen from the validation reports, with the source cited;
  schematic panels are marked as schematic.
- **Dense English infographics**: 16 image panels in a seed palette
  covering the exported `GF_` functions, with a 17-page atlas,
  [`inst/infographics/image-en/atlas-infographics-image-en.pdf`](inst/infographics/image-en/atlas-infographics-image-en.pdf),
  and alt texts in `inst/infographics/image-en/alt-texts.md`. Numbers
  in these panels are schematic/illustrative.
- **Cheatsheets**: eight thematic one-page sheets in
  `inst/cheatsheets/`.
- **Cookbook**: 28 practical topics with executed evidence in
  `inst/cookbook/`.
- **References**: a companion with verified DOIs in
  `inst/references/`.
- **Validation**: a static/smoke/full validation executor, release
  criteria and a Windows 11 validation guide in `inst/validation/`.

## Quick start

```r
library(germinaFlow)
set.seed(1)
## Simulated dormancy-breaking assay: 3 treatments x 6 dishes x 25 seeds,
## daily inspections for 14 days (partial counts).
sim <- do.call(rbind, lapply(c(control = 0.25, scarified = 0.80, GA = 0.65),
  function(d) do.call(rbind, lapply(1:6, function(u) {
    g <- rbinom(1, 25, d)
    tt <- ceiling(rlnorm(g, log(5), 0.4))
    data.frame(unit_id = paste0("u", u), time = 1:14,
               count = tabulate(tt[tt <= 14], nbins = 14), n_seeds = 25)
  }))))
sim$treatment <- rep(c("control", "scarified", "GA"), each = 6 * 14)
sim$unit_id <- paste(sim$treatment, sim$unit_id, sep = "-")

gf <- GF_data(sim, design = ~ treatment)
GF_preflight(gf)
GF_indices(gf, B = 499, seed = 42)
fit <- GF_tte(gf, B = 499, seed = 42)  # needs the suggested drcte package
GF_compare(fit, estimands = c("d", "e"))
GF_table(fit)
GF_plot(fit)
GF_save_plot(GF_plot(fit), "tte-curves.png", dpi = 300)  # + .alt.txt
GF_report_bundle(fit, file = "report.html")  # self-contained, no raw data
```

## Example: indices and comparison without the suggested engines

```r
library(germinaFlow)
set.seed(7)
## Simulated seed-lot assay: 2 lots x 5 rolls x 50 seeds, 10 days.
sim2 <- do.call(rbind, lapply(c(lotA = 0.85, lotB = 0.60), function(d)
  do.call(rbind, lapply(1:5, function(u) {
    g <- rbinom(1, 50, d)
    tt <- ceiling(rlnorm(g, log(4), 0.35))
    data.frame(unit_id = paste0("u", u), time = 1:10,
               count = tabulate(tt[tt <= 10], nbins = 10), n_seeds = 50)
  }))))
sim2$lot <- rep(c("lotA", "lotB"), each = 5 * 10)
sim2$unit_id <- paste(sim2$lot, sim2$unit_id, sep = "-")

gf2 <- GF_data(sim2, design = ~ lot)
idx <- GF_indices(gf2, B = 499, seed = 1)
GF_table(idx, estimands = c("grp", "mgt"))
GF_compare(idx, estimands = "grp")
GF_plot(idx)
```

## References

- Ranal, M. A. & Santana, D. G. de (2006). How and why to measure the
  germination process? *Revista Brasileira de Botânica* 29(1): 1–11.
  doi:10.1590/S0100-84042006000100002
- Maguire, J. D. (1962). Speed of germination — aid in selection and
  evaluation for seedling emergence and vigor. *Crop Science* 2(2): 176–177.
  doi:10.2135/cropsci1962.0011183X000200020033x
- Onofri, A., Mesgaran, M. B. & Ritz, C. (2022). A unified framework for the
  analysis of germination, emergence, and other time-to-event data in weed
  science. *Weed Science* 70(3): 259–271. doi:10.1017/wsc.2022.8

## License

GPL (>= 2).
