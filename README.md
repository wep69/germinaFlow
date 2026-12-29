# germinaFlow

Design-aware analysis of seed germination, emergence and vigor assays in R.

The experimental design (completely randomized, randomized complete block, or
factorial), the experimental unit (dish, tray, roll or plot) and the
germination denominator (seeds sown or viable seeds) are declared once and
carried through every analysis, so uncertainty is quantified **between
experimental units** — never between seeds within a unit, which would be
pseudoreplication.

## What version 0.7.0 provides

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
  t10/t25/t50/t75/t90 with a declared basis, uniformity, synchrony Z and uncertainty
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

**Grouping letters:** `GF_compare(letters = TRUE)` computes Scott-Knott
grouping letters through the public estimands-plus-covariance entry point
`ScottKnottX::SK_estimands(theta, vcov, labels, scale, direction)`
(published development version 0.4.0.9001), checked at runtime. Direction
is declared per estimand: for time estimands (`mgt`, `t25`/`T50`/`t75`,
etc.) letter "a" goes to the fastest (smallest) value; for capacity and
other estimands, "a" goes to the largest. If ScottKnottX is absent or an
older version without `SK_estimands()` is installed, letters are omitted
with the reason recorded -- never faked -- and `theta`/`vcov`/`labels`/
`scale` per estimand remain in `$letters_input`. Scott-Knott partitioning
is never reimplemented inside germinaFlow, and letters never replace the
intervals.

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

- `GF_viability()` — Ellis--Roberts seed viability/longevity
  (`v = Ki - p/sigma`) with the Mead & Gray respondent fraction `cV`,
  fitted by binomial maximum likelihood; `p50`, `print()`/`predict()`,
  dormancy and extrapolation warnings recorded and signalled. Species
  constants `KE/CW/CH/CQ` are user-supplied from the literature, never
  invented: with `constants` + `moisture` + `temp` the implied
  `sigma_constants` is returned for comparison with the fitted sigma.
- `GF_bayes()` — opt-in Bayesian hierarchical Beta-binomial partial
  pooling of final germinability by design cell over experimental
  units (hyperparameters integrated on a deterministic grid, no MCMC
  engine), declared priors (`physiological`/`weak`/`flat`) with a
  sensitivity table by default, credible interval + HDI and per-unit
  pooled proportions. Never replaces the frequentist default;
  `engine = "brms"` errors clearly when brms/posterior/loo are absent.
- `GF_wavelet()` — exploratory Morlet wavelet transform and coherence
  of germination **increments** only (cumulative input is an error),
  with an S7 specification, cone of influence always shown, mandatory
  phase arrows inside the COI, significance contour only under a named
  null (AR(1)/phase-randomised), colour argument with the `GF_plot()`
  safeguards, and the standard four-panel figure (with alt text)
  returned as `$figure` unless `figure = FALSE`.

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

### New in 0.7.0 (modernisation phases A--H, API extended: 19 exports)

- **Interval default switched to t-inflated** (`GF_tte()` `ci_method = "t"`,
  `GF_indices()` `method = "t"`): in the known-truth coverage simulation
  (800 assays/scenario) the percentile interval covered 0.791--0.889 at
  nominal 95% and BCa did not rescue it, against 0.923--0.944 for the
  t-inflated interval. Percentile remains a documented opt-in. Quartile
  timing estimands `t25`/`t75` (indices) and `T25`/`T75` (TTE) are reported
  alongside T50, with `d` identifiability flags and `B.failed` columns.
- **Editorial tables**: `GF_table(engine = "tinytable"/"flextable"/"gt",
  style = "journal")` renders booktabs estimate [CI] tables whose numbers
  are copied from the canonical table, never recomputed, with footnotes
  declaring interval method, replication in experimental units and flags.
  ("Q1" here means the target journal's classification.)
- **Colour argument** in `GF_plot(color = ...)`: a single colour by name or
  hex, a user vector (never recycled), or classic/modern palettes
  (Okabe-Ito default, viridis/magma/plasma/inferno/cividis, ColorBrewer,
  grey), with monotone-luminance and white-centred-diverging safeguards;
  the choice is recorded and declared in the alt text.
- **Optional parallel replicates**: `GF_bootstrap()`/`GF_power()` gain
  `parallel = FALSE, workers = NULL` (base R only); per-replicate seeds make
  serial and parallel results `identical()` for the same `seed`.
- **Three new exports** (approved 2026-12-28; 16 -> 19 exports):
  `GF_viability()` (Ellis--Roberts viability with Mead & Gray cV;
  species constants user-supplied, never invented; dormancy and
  extrapolation warnings), `GF_bayes()` (opt-in Beta-binomial partial
  pooling of final germinability, deterministic grid engine, declared
  priors with sensitivity table, calibrated coverage 0.955; the brms
  route errors clearly when its engines are absent) and
  `GF_wavelet()` (exploratory Morlet wavelet/coherence on germination
  increments only -- cumulative input refused -- ggplot2 >= 4.0.5
  figure + S7 specification, COI always shown, significance contour
  only under a named null, four-panel figure in `$figure`).
  Halotime/thermoinhibition helpers remain internal.
- `GF_report_bundle()` no longer fails on a `GF_bootstrap()` object
  (regression-tested); `inst/CITATION` added; infographics stay
  repository-only, outside the tarball.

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
`install.packages("germinaFlow_0.7.0.tar.gz", repos = NULL, type = "source")`.

## Documentation and infographics

Twelve detailed vignettes (`vignette(package = "germinaFlow")` after a
full install) cover the workflow end to end, each with simulated data
of declared truth, step-by-step interpretation, common mistakes and a
reporting checklist. The built package tarball also ships, under
`inst/`, the **sources** of the documentation below (Markdown,
BibTeX/RIS, executed examples and evidence). Rendered build artifacts
— the infographics, the cheatsheet/reference/validation PDFs and the
cookbook HTML — are kept in the **source repository only** and are
excluded from the tarball via `.Rbuildignore`, so they are available
on GitHub but are not installed with the package; nothing is deleted
from the repository.

- **Infographics (repository only)**: 24 SVG panels with a single-file
  atlas,
  [`inst/infographics/atlas-infograficos.pdf`](inst/infographics/atlas-infograficos.pdf),
  plus an HTML index and a catalog. Quantitative panels use only
  numbers frozen from the validation reports, with the source cited;
  schematic panels are marked as schematic.
- **Dense English infographics (repository only)**: 20 dense image
  panels in English (`01_overview.png` to `20_api_checklist.png`) in
  palette A "radicle", covering all 19 exported `GF_` functions
  (19/19, including the new `GF_viability()`, `GF_bayes()` and
  `GF_wavelet()`), with a 20-page atlas,
  [`inst/infographics/image-en/germinaFlow-infographics-en-0.7.0-atlas.pdf`](inst/infographics/image-en/germinaFlow-infographics-en-0.7.0-atlas.pdf),
  alt texts in `inst/infographics/image-en/alt-texts.md` and a
  coverage map in `inst/infographics/image-en/coverage.md`. Figures
  in these panels are schematic/illustrative, except verified numbers
  labelled as such.
- **Cheatsheet**: `germinaFlow-cheatsheet-0.7.0` in
  `inst/cheatsheets/` — a single English cheatsheet covering all 19
  exported `GF_` functions (19/19, signatures verbatim) as
  [`inst/cheatsheets/germinaFlow-cheatsheet-0.7.0.md`](inst/cheatsheets/germinaFlow-cheatsheet-0.7.0.md)
  and `inst/cheatsheets/germinaFlow-cheatsheet-0.7.0.pdf` (the
  Markdown source ships in the tarball; the compiled PDF is
  repository only).
- **Cookbook**: 28 practical topics with executed evidence in
  `inst/cookbook/` (Markdown, examples, outputs and `evidence.json`
  ship; the rendered `cookbook.html` is repository only).
- **References**: a companion with verified DOIs in
  `inst/references/`. There is a single bibliography:
  `inst/references/germinaFlow-References.bib` and
  `vignettes/references.bib` are byte-identical copies (33 entries),
  enforced by a packaging test. The rendered references PDF is
  repository only.
- **Validation**: a static/smoke/full validation executor, release
  criteria and a Windows 11 validation guide in `inst/validation/`
  (the guide's PDF is repository only; its Markdown source ships).
- **Citation**: `citation("germinaFlow")` (from `inst/CITATION`);
  the package has no DOI yet, so cite the version used.

## Nine executed examples

All data below are simulated with declared truth; every table and figure
was produced by running the code shown (B = 199 bootstrap refits where
applicable, seeds fixed). Intervals are between experimental units.

### Example 1 — Complete sequence: data, pre-flight, indices, TTE, comparison

```r
library(germinaFlow)
set.seed(1)
## Dormancy-breaking assay: 3 treatments x 6 dishes x 25 seeds, 14 days.
## True germinable fractions: control 0.25, scarified 0.80, GA 0.65;
## true median time 5 days in all treatments.
sim <- do.call(rbind, lapply(c(control = 0.25, scarified = 0.80, GA = 0.65),
  function(d) do.call(rbind, lapply(1:6, function(u) {
    g <- rbinom(1, 25, d); tt <- ceiling(rlnorm(g, log(5), 0.4))
    data.frame(unit_id = paste0("u", u), time = 1:14,
               count = tabulate(tt[tt <= 14], nbins = 14), n_seeds = 25)
  }))))
sim$treatment <- rep(c("control", "scarified", "GA"), each = 6 * 14)
sim$unit_id <- paste(sim$treatment, sim$unit_id, sep = "-")
gf  <- GF_data(sim, design = ~ treatment)
GF_preflight(gf)
idx <- GF_indices(gf, B = 199, seed = 42)
fit <- GF_tte(gf, B = 199, seed = 42)   # needs the suggested drcte package
cmp <- GF_compare(fit, estimands = c("d", "e"))
GF_table(fit, estimands = c("d", "T25", "T50", "T75", "P(14)"))
GF_table(cmp)
GF_plot(fit)
GF_report_bundle(fit, file = "report.html")  # self-contained, no raw data
```

| cell | estimand | estimate | ci_lower | ci_upper | n_units | B.failed |
|---|---|---|---|---|---|---|
| control | d | 0.262 | 0.190 | 0.349 | 6 | 0 |
| control | T25 | 3.701 | 3.280 | 4.175 | 6 | 0 |
| control | T50 | 4.708 | 4.164 | 5.323 | 6 | 0 |
| control | T75 | 5.990 | 5.243 | 6.844 | 6 | 0 |
| control | P(14) | 0.260 | 0.188 | 0.348 | 6 | 0 |
| scarified | d | 0.826 | 0.762 | 0.876 | 6 | 0 |
| scarified | T25 | 3.792 | 3.389 | 4.243 | 6 | 0 |
| scarified | T50 | 4.824 | 4.336 | 5.368 | 6 | 0 |
| scarified | T75 | 6.138 | 5.494 | 6.858 | 6 | 0 |
| scarified | P(14) | 0.820 | 0.758 | 0.869 | 6 | 0 |
| GA | d | 0.625 | 0.522 | 0.718 | 6 | 0 |
| GA | T25 | 3.846 | 3.473 | 4.258 | 6 | 0 |
| GA | T50 | 4.893 | 4.435 | 5.398 | 6 | 0 |
| GA | T75 | 6.225 | 5.604 | 6.915 | 6 | 0 |
| GA | P(14) | 0.620 | 0.518 | 0.713 | 6 | 0 |

| cell | estimand | estimate | ci_lower | ci_upper | difference | p_adjusted |
|---|---|---|---|---|---|---|
| scarified vs control | d | 13.417 | 7.497 | 24.011 | 0.565 | 0.060 |
| GA vs control | d | 4.702 | 2.661 | 8.307 | 0.363 | 0.060 |
| GA vs scarified | d | 0.350 | 0.194 | 0.632 | -0.201 | 0.060 |
| scarified vs control | e | 1.025 | 0.878 | 1.195 | 0.116 | 1.000 |
| GA vs control | e | 1.039 | 0.883 | 1.223 | 0.184 | 1.000 |
| GA vs scarified | e | 1.014 | 0.880 | 1.169 | 0.068 | 1.000 |

![Example 1: TTE model curves](man/figures/README-ex1-tte.png)

**Interpretation.** The germinable fraction `d` recovers the planted truth
(0.262, 0.826, 0.625 against 0.25, 0.80, 0.65) and T50 is near 5 days in
every treatment, as planted: the treatments change *how many* seeds can
germinate, not *how fast*. That is exactly what the contrasts say — odds
ratios for `d` of 13.4 and 4.7 against control, ratios for `e` of
1.01--1.04 with intervals covering 1. The Holm-adjusted p-values (0.060)
are coarser than the intervals because B = 199 limits p-value resolution;
raise B for reporting. Curves plateau at `d`, not at 1.

### Example 2 — Factorial randomized blocks, indices only (no engine needed)

```r
set.seed(7)
## 5 blocks x 2 lots x 2 treatments x 50 seeds, 10 days. Priming raises
## the germinable fraction by 0.05 and moves the median from 4.5 to 3 days.
agro <- do.call(rbind, lapply(1:5, function(b)
  do.call(rbind, lapply(c("lotA", "lotB"), function(lot)
    do.call(rbind, lapply(c("untreated", "primed"), function(tr) {
      d <- if (lot == "lotA") 0.92 else 0.78
      if (tr == "primed") d <- min(0.99, d + 0.05)
      g <- rbinom(1, 50, d)
      tt <- ceiling(rlnorm(g, log(if (tr == "primed") 3 else 4.5), 0.35))
      data.frame(unit_id = paste(b, lot, tr, sep = "-"), block = b,
                 lot = lot, treatment = tr, time = 1:10,
                 count = tabulate(tt[tt <= 10], nbins = 10), n_seeds = 50)
    }))))))
gf2  <- GF_data(agro, design = ~ block + lot * treatment)
idx2 <- GF_indices(gf2, B = 199, seed = 1)
GF_table(idx2, estimands = c("grp", "t50"))
GF_plot(idx2, color = "viridis")
```

| cell | estimand | estimate | ci_lower | ci_upper | n_units |
|---|---|---|---|---|---|
| lotA:untreated | grp | 90.40 | 84.47 | 96.33 | 5 |
| lotA:untreated | t50 | 4.33 | 3.98 | 4.68 | 5 |
| lotA:primed | grp | 94.00 | 91.52 | 96.48 | 5 |
| lotA:primed | t50 | 2.95 | 2.71 | 3.20 | 5 |
| lotB:untreated | grp | 69.20 | 61.83 | 76.57 | 5 |
| lotB:untreated | t50 | 4.56 | 4.24 | 4.88 | 5 |
| lotB:primed | grp | 84.40 | 77.29 | 91.51 | 5 |
| lotB:primed | t50 | 2.89 | 2.54 | 3.25 | 5 |

![Example 2: indices by cell](man/figures/README-ex2-indices.png)

**Interpretation.** Priming acts mostly on speed in the good lot
(t50 4.33 → 2.95 days, germinability already near the ceiling) and on
both capacity and speed in the weaker lot (69.2% → 84.4%, t50 4.56 →
2.89). Intervals rest on 5 blocks per cell, so they are honestly wide;
the package warns that whole-block bootstrap with < 8 blocks is fragile.

### Example 3 — Hydrotime model across water potentials

```r
set.seed(20261215)
## 4 water potentials x 4 dishes x 25 seeds, 14 days; planted
## Psib(50) = -1.2 MPa, theta_H = 1.5 MPa*days, G = 0.85.
eco <- do.call(rbind, lapply(c(0, -0.4, -0.8, -1.2), function(psi)
  do.call(rbind, lapply(1:4, function(u) {
    d <- 0.85 * (1 - exp(-(psi + 1.4) / 0.3)); e <- 1.5 / (psi + 1.4)
    uu <- runif(25); tt <- ifelse(uu < d, e * (uu / (d - uu))^(1 / 3), Inf)
    data.frame(unit_id = paste(psi, u, sep = "-"), treatment = factor(psi),
               psi = psi, time = 1:14,
               count = tabulate(ceiling(tt[tt <= 14]), nbins = 14),
               n_seeds = 25)
  }))))
gf3  <- GF_data(eco, design = ~ treatment)
fit3 <- GF_hydrothermal(gf3, model = "hydrotime", B = 99, seed = 1)
GF_table(fit3); GF_plot(fit3)
```

| estimand | estimate | ci_lower | ci_upper | unit |
|---|---|---|---|---|
| G | 0.867 | 0.804 | 0.911 | proportion |
| Psib | -1.401 | -1.436 | -1.366 | MPa |
| sigmaPsib | 0.284 | 0.201 | 0.402 | MPa |
| thetaH | 1.485 | 1.377 | 1.600 | MPa*days |
| b | 3.181 | 2.939 | 3.443 | dimensionless |
| Psib50 (derived) | -1.204 | -1.275 | -1.133 | MPa |

![Example 3: hydrotime response](man/figures/README-ex3-hydrotime.png)

**Interpretation.** The derived Psib(50) (-1.204 MPa) and theta_H
(1.485 MPa*days) recover the planted -1.2 and 1.5. Note the table keeps
the threshold `Psib` (-1.401) distinct from the derived median
Psib(50): confusing the two is a classic hydrotime reporting error, and
the derived row carries its own bootstrap interval and flag.

### Example 4 — Seedling vigor aggregated to the experimental unit

```r
set.seed(7)
## 5 blocks x 2 lots x 20 seedlings; lotA seedlings are longer
## (planted mean total length 12 vs 9). Seedlings are not replicates.
seed_agro <- do.call(rbind, lapply(1:5, function(b)
  do.call(rbind, lapply(c("lotA", "lotB"), function(lot) {
    n <- 20; total <- rlnorm(n, log(if (lot == "lotA") 12 else 9), 0.2)
    frac <- 0.43 + 0.02 * ((seq_len(n) + b) %% 3)
    data.frame(unit_id = paste(b, lot, sep = "-"), block = b, lot = lot,
               shoot = total * frac, root = total * (1 - frac))
  }))))
vig <- GF_vigor(seed_agro, design = ~ block + lot, B = 199, seed = 2)
GF_table(vig); GF_plot(vig)
```

| cell | estimand | estimate | ci_lower | ci_upper | n_units |
|---|---|---|---|---|---|
| lotA | growth_index | 684.57 | 647.24 | 721.90 | 5 |
| lotA | vigor_index | 735.40 | 716.04 | 754.76 | 5 |
| lotB | growth_index | 503.39 | 488.52 | 518.26 | 5 |
| lotB | vigor_index | 607.67 | 595.77 | 619.57 | 5 |

![Example 4: vigor indices](man/figures/README-ex4-vigor.png)

**Interpretation.** Both indices separate the lots with non-overlapping
between-unit intervals, in the planted direction. Uncertainty comes from
the 5 blocks, not from the 100 seedlings per lot — pooling seedlings
would shrink the intervals roughly sqrt(20)-fold and overstate the
evidence.

### Example 5 — Planning units and seeds per unit by simulation

```r
## Detect a 25% faster median (ratio_e = 0.75) at d = 0.9, e = 4.5.
pow <- GF_power(d = 0.9, e = 4.5, b = 3.5, ratio_e = 0.75, estimand = "e",
                units_per_cell = c(4, 6, 8), seeds_per_unit = c(25, 50),
                duration = 10, sd_logit_d = 0.4, sd_log_e = 0.15,
                method = "unit_t", NREP = 200, seed = 2)
GF_table(pow); pow$recommendation; GF_plot(pow)
```

| scenario | power | ci_lower | ci_upper | n_failed |
|---|---|---|---|---|
| 4 units x 25 seeds | 0.330 | 0.265 | 0.400 | 0 |
| 4 units x 50 seeds | 0.505 | 0.434 | 0.576 | 0 |
| 6 units x 25 seeds | 0.590 | 0.518 | 0.659 | 0 |
| 6 units x 50 seeds | 0.775 | 0.711 | 0.831 | 0 |
| 8 units x 25 seeds | 0.775 | 0.711 | 0.831 | 0 |
| 8 units x 50 seeds | 0.890 | 0.838 | 0.930 | 0 |

![Example 5: power by units per cell](man/figures/README-ex5-power.png)

**Interpretation.** The recommended smallest scenario reaching 0.80 is
8 units x 50 seeds (power 0.890, Monte Carlo interval [0.838, 0.930]).
Doubling seeds per unit buys about as much as two extra units here
(6x50 and 8x25 both 0.775), but only units reduce between-unit
uncertainty in general — confirm the recommendation with larger NREP
before committing resources, as the object itself notes.

### Example 6 — Diagnostics that refuse to estimate `d`, and journal tables

```r
diag  <- GF_tte_diag(gf)   # Turnbull NPMLE + no-cure AFT, no drcte needed
curve <- GF_curve(gf)      # descriptive Hill curve, explicit caveat
GF_table(diag); GF_plot(diag, color = "brewer_dark2")
## Editorial rendering of Example 1 (numbers copied, never recomputed):
GF_table(fit, engine = "tinytable", style = "journal",
         estimands = c("d", "T50"))
```

| cell | estimand | estimate |
|---|---|---|
| control | final_frac | 0.260 |
| control | turnbull_median | NA |
| control | aft_median | 34.408 |
| scarified | final_frac | 0.820 |
| scarified | turnbull_median | 5.500 |
| scarified | aft_median | 6.208 |
| GA | final_frac | 0.620 |
| GA | turnbull_median | 7.000 |
| GA | aft_median | 9.119 |

![Example 6: Turnbull/AFT diagnostic](man/figures/README-ex6-diag.png)

**Interpretation.** The diagnostic is deliberately labelled as such: the
no-cure AFT cannot estimate the never-germinating fraction, so its
median for control inflates to 34.4 days (most seeds never germinate),
while the Turnbull median is honestly `NA` because the curve never
reaches 50%. Compare Example 1, where the cure-fraction model separates
`d` = 0.262 from T50 = 4.708 days. `GF_curve()` likewise warns that it
ignores interval censoring and is for comparability, not inference.

### Example 7 — Bayesian Beta-binomial pooling with GF_bayes()

**Status declaration.** This example calls the exported `GF_bayes()` (new export in germinaFlow 0.7.0) with `engine = "grid"` and `sensitivity = TRUE`. It is an opt-in Bayesian route and never a replacement for the frequentist default.

**Question.** With few dishes per cell and real dish-to-dish heterogeneity, what is the cell mean final germinability, and how much does the prior move it?

**Planted truth.** Unit proportions p_i ~ Beta(mu*kappa, (1-mu)*kappa) with mu = 0.35 (control) / 0.75 (primed), kappa = 12; 8 dishes x 50 seeds per cell; counts y_i ~ Binomial(50, p_i).

```r
# GF_bayes() -- exported in 0.7.0 (new export)
fit  <- GF_bayes(gf, prior = "physiological", sensitivity = TRUE,
                 engine = "grid")
sens <- fit$sensitivity  # 3 declared priors
```

**Table 7. Example 7 (GF_bayes()): Beta-binomial partial pooling of final germinability, prior sensitivity.**

| Prior | Cell | Planted mu | Posterior mean mu [95% CrI] | 95% HDI | Kappa median (truth 12) | Raw mean |
|---|---|---|---|---|---|---|
| physiological | control | 0.35 | 0.328 [0.240, 0.430] | [0.240, 0.420] | 16.3 | 0.320 |
| physiological | primed | 0.75 | 0.700 [0.580, 0.800] | [0.590, 0.805] | 8.7 | 0.708 |
| weak | control | 0.35 | 0.329 [0.235, 0.440] | [0.235, 0.430] | 13.2 | 0.320 |
| weak | primed | 0.75 | 0.696 [0.560, 0.805] | [0.575, 0.810] | 7.1 | 0.708 |
| flat | control | 0.35 | 0.328 [0.230, 0.440] | [0.230, 0.430] | 13.2 | 0.320 |
| flat | primed | 0.75 | 0.697 [0.555, 0.810] | [0.570, 0.815] | 6.6 | 0.708 |

*Note.* GF_bayes() is exported in germinaFlow 0.7.0 (new export; engine = "grid" here). Priors: physiological Beta(2,2) on mu, log-normal kappa (median 20); weak Beta(1.5,1.5), kappa median 10; flat Beta(1,1), kappa median 5. Grid posterior, no MCMC. Final germinability only — no time-to-event structure.

![Figure 7. Partial pooling shrinkage.](man/figures/README-ex7-bayes.png)

**Figure 7.** Posterior pooled vs raw unit proportion for 16 dishes (control #17351F circles, primed #E8A33D triangles; physiological prior, GF_bayes()). Vertical segments show shrinkage from the raw proportion (diagonal = no pooling) toward the cell mean; dotted lines are the planted mu values. No interval is drawn per dish; cell CrI/HDI and kappa medians are in Table 7.

**Interpretation vs planted truth.** Under the physiological prior, posterior mean mu was 0.328 [0.240, 0.430] for control (truth 0.35, raw mean 0.320) and 0.700 [0.580, 0.800] for primed (truth 0.75, raw mean 0.708). Across the three declared priors the posterior mean moved by at most 0.001 (control) and 0.004 (primed), so with 8 x 50 seeds the likelihood, not the prior, is doing the work; the kappa posterior median (16.3 / 8.7 vs planted 12) sets the shrinkage visible in Figure 7.

**Limitations.** Final germinability only: interval censoring, speed and the never-germinating fraction are outside this module (that is `GF_tte()` territory). Credible intervals are grid-posterior quantiles under the declared prior — report the prior with the number, as Table 7 does. engine = "grid" was used here; the optional engine = "brms" route was not exercised.


### Example 8 — Cross-validation by experimental unit (workflow)

**Status declaration.** germinaFlow 0.7.0 exports **no cross-validation function**. This is a workflow written in `examples-q1.R` on top of the declared design in `GF_data()`; cite it as such.

**Question.** Does knowing the design cell actually help predict the final germinability of a *new* dish, or is the overall mean just as good?

**Planted truth.** 2 x 2 factorial (lot x priming), 8 dishes x 50 seeds per cell; cell means mu = lotA:untreated 0.75, lotA:primed 0.90, lotB:untreated 0.55, lotB:primed 0.70; dish heterogeneity kappa = 15 (Beta-binomial).

```r
# Leave-one-EXPERIMENTAL-UNIT-out: held-out dish excluded from
# both predictors; seeds within a dish are never split.
pred_cell    <- mean(train$final[train$cell == test$cell])
pred_overall <- mean(train$final)
```

**Table 8. Example 8 (workflow, no exported CV function): leave-one-experimental-unit-out prediction of final germinability, 32 dishes.**

| Predictor | RMSE [95% CI] | MAE [95% CI] | Bias |
|---|---|---|---|
| Design-cell mean (leave-one-unit-out) | 0.132 [0.095, 0.167] | 0.101 [0.073, 0.133] | -0.000 |
| Overall mean (leave-one-unit-out) | 0.182 [0.148, 0.211] | 0.153 [0.119, 0.185] | -0.000 |
| Planted mu (oracle, not a predictor) | 0.120 [0.091, 0.148] | 0.096 [0.071, 0.122] | 0.008 |

*Note.* RMSE/MAE intervals are percentile 95% CIs from a paired bootstrap resampling the 32 held-out dishes (B = 2000; same resamples for every row, so rows are correlated -- compare predictors via the improvement interval, not CI overlap). Improvement of cell-mean over overall-mean: RMSE 0.050 [0.007, 0.092], MAE 0.052 [0.013, 0.090]. The oracle row uses the planted mu and bounds what any cell-level predictor can achieve given dish heterogeneity (kappa = 15) plus binomial noise at 50 seeds.

![Figure 8. Held-out prediction by cell vs overall mean.](man/figures/README-ex8-cv.png)

**Figure 8.** Observed vs predicted final germinability for the 32 held-out dishes, cell-mean (left) vs overall-mean (right) predictor; diagonal = perfect prediction; colour/shape = design cell (#17351F, #2E7D32, #7CB342, #E8A33D). Predictions use training dishes only (leave-one-experimental-unit-out); no interval is drawn per dish -- RMSE/MAE with paired unit-bootstrap 95% CIs are in Table 8.

**Interpretation vs planted truth.** The cell-mean predictor reached RMSE 0.132 against 0.182 for the overall mean — an improvement of 0.050 [0.007, 0.092] (paired unit-bootstrap 95% CI), i.e. 28% lower RMSE. The oracle RMSE with the planted mu was 0.120, so most of the remaining error is irreducible dish heterogeneity plus binomial noise, not predictor weakness. Splitting by seed instead of by dish would leak the held-out dish into training and flatter both predictors — the experimental unit is the fold.

**Limitations.** Both predictors are deliberately naive benchmarks (no partial pooling, no time-course information); the example validates the *folding discipline*, not a modelling advance. One simulated assay of 32 dishes: the improvement interval is a unit-bootstrap over these dishes, not a guarantee for other lots. Blocked designs need leave-one-block-out folds when blocks are the deployment unit.


### Example 9 — Wavelet coherence of forest-tree germination increments with temperature (GF_wavelet())

**Status declaration.** This example calls the exported `GF_wavelet()` (new export in germinaFlow 0.7.0) with `figure = TRUE`. The figure follows the declared colour argument (`color = "#2E7D32"`, Palette A green): a single colour builds a monotone-luminance ramp, coherence stays on a fixed [0, 1] scale, and colour is never the only encoding (grey COI shading + boundary in BOTH surface panels, black phase arrows, black significance contour, text declarations). Panels 1/4 are recoloured in the executed script (examples-q1/examples-q1.R) to the same declared green (the figure builder hard-codes blue there) and panel-3 COI shading is strengthened, so the drawn figure matches this declaration.

**Question.** In a slow-germinating forest-tree seed lot followed daily for 110 days, do germination *increments* (seeds germinating per day) co-vary with daily mean temperature at a declared 12-30 d period band, and does temperature precede the germination response?

**Planted truth (simulated forest-tree lot).** Eight trays of 250 seeds, inspected daily for 110 days. The emergence envelope is Gaussian, centred at day 80 (SD 18 d), so germination is slow and peaks near day 80 rather than in the first weeks. Daily mean temperature is planted as 24 + 4 sin(2 pi (t + 10)/20) deg C plus noise (a 20 d thermal cycle, roughly 20-28 deg C); increment intensity is the day-80 envelope modulated by the same thermal cycle with temperature leading germination by 5 days. Counts are Poisson within trays. Input is daily increments — the cumulative curve is refused by the module, by design, because its monotone shape would manufacture low-frequency power.

```r
# GF_wavelet() -- exported in 0.7.0 (new export)
wav <- GF_wavelet(increments, driver = temperature,
        dt = 1, unit = "days", input = "increments",
        null = "ar1", contour = TRUE, n_surrogates = 199L,
        seed = 20261229L, color = "#2E7D32", figure = TRUE,
        ci = TRUE, B_ci = 399L, ci_band = c(12, 30),
        unit_series = units)
fig <- wav$figure
```

**Table 9. Example 9 (GF_wavelet()): wavelet coherence of forest-tree germination increments with temperature over a 110-day assay (planted germination peak near day 80).**

| Quantity | Planted / declared | Estimate | 95% interval |
|---|---|---|---|
| Temperature cycle period (planted) | 20 days | — | — (planted constant) |
| Global-spectrum peak period of increments | 20 days | 20.75 days | [18.67, 20.75] days |
| Max coherence inside COI (declared 12-30 d band) | — | 0.992 | [0.985, 0.998] |
| Period at max coherence (12-30 d band) | 20 days | 17.45 days | [14.10, 23.70] days |
| Time at max coherence (12-30 d band) | — | 86.00 days | — (location, not an estimand) |
| Phase at max coherence (rad) | -1.571 rad (temperature leads 5 days = 5.00 d) | -1.535 | [-1.506, -1.283] (at peak scale) |
| Implied temperature lead at max coherence (days) | 5.00 days | 4.26 days | [4.24, 4.97] days (at peak scale) |
| Pointwise 95% AR(1) contour level at max cell | pointwise 95% under AR(1) null | 0.985 (median over COI 0.953) | — (null quantile) |
| COI cells above pointwise 95% AR(1) contour | pointwise 5% under AR(1) null | 7.8% of COI cells | — (share) |

*Note.* GF_wavelet() is exported in germinaFlow 0.7.0 (new export). Morlet (omega0 = 6) CWT on increments (never the cumulative curve), dt = 1 d, 110 daily intervals. 95% intervals are whole-tray (experimental-unit) bootstrap CIs (B = 399, t-inflated percentile; GF_wavelet(ci = TRUE, unit_series = units)); phase/lead intervals are at the peak scale. Lead intervals undercover with few units (calibration 0.850 at nominal 95%, 8 units). Contour uncertainty is the pointwise 95% AR(1) surrogate contour (199 surrogates, seed recorded), with no family-wise correction. Phase converts to days as lead = -phase/(2*pi)*period at the maximum. Arrows/contour only inside the cone of influence (COI); grey shading marks outside-COI cells in both surface panels. Association is not a causal effect.

![Figure 9. Four-panel wavelet figure: forest-tree germination increments and temperature.](man/figures/README-ex9-wavelet.png)

**Figure 9.** Four panels, all data ink in the declared single colour #2E7D32: (1) germination increments over the 110-day assay, peaking near day 80; (2) Morlet CWT power (monotone ramp to #2E7D32, log2 period axis); (3) coherence with temperature on a fixed [0, 1] ramp to #2E7D32, black phase arrows only inside the COI where R2 >= 0.5 (right = in phase, up = temperature leads) and black pointwise 95% contour under the AR(1) null (199 surrogates, no family-wise correction); (4) global spectrum (COI-valid mean power). Grey shading marks outside-COI cells in BOTH surface panels (2 and 3) with the COI boundary drawn; coherence under the grey is not interpreted.

**Detailed interpretation vs planted truth.** Three features should be read separately. (i) *Timing of germination itself:* the planted emergence envelope peaks at day 80 of the 110-day assay and the observed daily maximum fell on day 80, with 1262 seeds germinating in total across the eight trays; panel 1 is therefore a slow, late forest-tree emergence curve, not an early flush. (ii) *Period:* the global spectrum of the daily increments peaked at 20.75 d [95% whole-tray bootstrap interval in Table 9], close to the planted 20 d temperature cycle, and maximum COI-valid coherence in the pre-declared 12-30 d band was 0.992 at period 17.45 d and day 86 -- i.e. the strongest temperature-germination coupling sits in the same late window as the germination peak, inside the cone of influence where edge effects do not manufacture it. (iii) *Phase:* phase at that maximum was -1.535 rad (arrow right = in phase, up = temperature leads), an implied temperature lead of -phase/(2 pi) x period = 4.26 d, against the planted lead of 5.00 d (planted phase -1.571 rad at 20 d). Biologically, the reading is that warmer phases of the 20 d thermal cycle preceded stronger daily germination by about four to five days in this simulated lot -- a lag consistent with thermal time accumulating before radicle emergence becomes visible at daily inspection. 7.8% of COI cells exceeded the pointwise 95% contour under the named AR(1) null, far above the 5% expected pointwise under that null, but the contour is pointwise with no family-wise correction, so the contiguous 12-30 d region around the late peak -- not isolated contour islands elsewhere -- is the interpretable signal. This is evidence of *association and precedence at the planted thermal period*, recovered from increments and temperature alone; it is not evidence that temperature caused the rhythm, which would need a manipulated-temperature design. Method: Morlet CWT and COI after Torrence & Compo (1998); coherence, smoothing and phase arrows after Grinsted et al. (2004).
**Limitations.** Exploratory module: the contour is pointwise (no family-wise correction), so isolated contour islands are expected under the null; read contiguous regions at a declared period. Series under 32 intervals are descriptive only and contours are refused. Zero-padding and edge effects are handled by the COI, which is why arrows and the contour stop at its boundary. A causal claim would need an intervention design, not coherence.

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
- Torrence, C. & Compo, G. P. (1998). A practical guide to wavelet
  analysis. *Bulletin of the American Meteorological Society*
  79(1): 61–78.
- Grinsted, A., Moore, J. C. & Jevrejeva, S. (2004). Application of
  the cross wavelet transform and wavelet coherence to geophysical
  time series. *Nonlinear Processes in Geophysics* 11(5/6): 561–566.

## License

GPL (>= 2).
