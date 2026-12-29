# germinaFlow 0.7.0.9001 (development)

* `GF_wavelet(ci = TRUE)` adds bootstrap confidence intervals (`$ci`) for peak period, max coherence in a declared band, and coherence/phase/lead at the peak scale: circular moving-block bootstrap (increments + driver jointly) for a single series, or whole experimental-unit bootstrap (t-inflated percentile) when `unit_series` is supplied. Calibration (60 planted assays, 8 units, period 4 d, lead 0.75 d; `inst/validation/wavelet-ci-calibration.R`): peak-period coverage 1.000, lead coverage 0.850 (B = 399; 0.867 at B = 99) at nominal 95% -- lead intervals undercover with few units and are declared as such. Default `ci = FALSE` preserves 0.7.0 behaviour.

# germinaFlow 0.7.0

Modernisation release consolidating phases A--H (development versions
0.6.0.9001--0.6.0.9008, detailed below). The 16 previously exported
`GF_` functions are preserved (additive arguments only, except the
approved interval-default switch), and three new exports approved by
Walter on 2026-12-28 join the public API -- `GF_viability()`,
`GF_bayes()` and `GF_wavelet()` -- for 19 exports in total. Nothing
was submitted to CRAN; Windows 11 validation remains pending (guide
in `inst/validation/`).

* **Stabilisation (A).** `GF_report_bundle()` no longer fails fatally
  on a `GF_bootstrap()` object (regression-tested, including legacy
  objects); `package_version` is read from the installed package;
  `inst/CITATION` added (no DOI claimed); infographics restored in the
  repository and excluded from the tarball; single synchronised
  bibliography; `ggplot2 (>= 3.4.0)` declared.
* **Coverage (B) and default switch (C).** Known-truth simulation
  (800 assays/scenario, CRD/RCB/factorial, 4 and 8 entities):
  percentile coverage 0.791--0.889 and BCa 0.785--0.891 at nominal
  95%, against 0.923--0.944 for the t-inflated interval. As approved,
  `GF_tte()` now defaults to `ci_method = "t"` and `GF_indices()` to
  `method = "t"`; percentile is a documented opt-in, deprecated as a
  default. Quartile estimands `t25`/`t75` and `T25`/`T75`, `B.failed`
  columns, multi-start refit retry, `d` identifiability guard with
  extrapolation flags, and a runtime warning for < 8 blocks.
* **Editorial tables (C).** `GF_table()` gains
  `engine = c("data.frame", "tinytable", "flextable", "gt")`,
  `style = "journal"` (Q1 = target-journal classification), `digits`
  and `caption`; numbers are copied from the canonical table, never
  recomputed, with booktabs estimate [CI] rendering and footnotes
  declaring method, replication and flags. Engines are Suggests with
  graceful degradation.
* **Figures/architecture (D).** `GF_plot()` gains `color = NULL`:
  single colour by name/hex, user vectors (never recycled) or
  classic/modern palettes (Okabe-Ito default, viridis family,
  ColorBrewer, grey), with monotone-luminance and
  white-centred-diverging safeguards, recorded in `gf_plot_info` and
  declared in alt text. Theme revalidated under ggplot2 4.0.5;
  internal validators for the 12 S3 classes; `GF_plot.R` split by
  family. S7 migration of the classes remains a separate gate.
* **Physiology/longevity (E).** New export `GF_viability()`:
  Ellis--Roberts viability with Mead & Gray cV (species constants
  KE/CW/CH/CQ user-supplied, never invented; `sigma_constants` from
  constants + moisture + temperature), class
  `germinaFlow_viability` with `print()`/`predict()`, dormancy and
  extrapolation warnings recorded and signalled. Halotime and
  thermoinhibition helpers remain internal.
* **Parallel replicates and cross-validation (F).**
  `GF_bootstrap()`/`GF_power()` gain `parallel = FALSE, workers = NULL`
  (base R only); per-replicate seeds make serial and parallel results
  `identical()` for the same `seed` (seed stream therefore differs
  from <= 0.6.0.9005). Cross-engine checks: `drcte` direct vs
  `GF_tte()` max difference 0; `germinationmetrics` parity where
  definitions coincide, divergences documented; `icenReg` absent, no
  comparison claimed. Minimum tested Suggests versions declared.
* **Bayesian opt-in (G).** New export `GF_bayes()`: hierarchical
  Beta-binomial partial pooling of final germinability over
  experimental units, hyperparameters integrated on a deterministic
  grid (`engine = "grid"`), declared priors with a sensitivity table
  by default; planted-truth coverage 0.955 (95% interval) and 0.945
  (HDI). `engine = "brms"` errors clearly naming the absent
  brms/posterior/loo engines. The Bayesian route never replaces the
  frequentist default; interval-censored cure-fraction modelling
  remains frontier.
* **Exploratory wavelet (H).** New export `GF_wavelet()`: Morlet
  CWT/coherence on germination increments only (cumulative input is
  an error), in the agriWaveInfer graphics pattern: ggplot2 >= 4.0.5
  checked at runtime for this module's figure, S7 specification
  (Suggests), four-panel figure returned as `$figure` (or
  `figure = FALSE`), COI always shown, mandatory phase arrows inside
  the COI, significance contour only under a named null, colour
  argument with the Phase D safeguards, alt text and 600 dpi save.
* **Grouping letters.** `GF_compare(letters = TRUE)` now computes
  Scott-Knott grouping letters via the public
  `ScottKnottX::SK_estimands()` entry point (published development
  version 0.4.0.9001), checked at runtime, with declared direction:
  letter "a" is the fastest for time estimands and the largest for
  capacity/other estimands. Absent or older ScottKnottX degrades
  gracefully with the reason recorded; letters are never faked and
  never replace the intervals.
* **README** rewritten with six executed usage examples (complete
  sequence first), each with an interpretive table, figure and
  interpretation of the numbers; simulated data with declared truth.

# germinaFlow 0.6.0.9008

Phase H (exploratory wavelet; development version, not published).
No new exports: a public `GF_wavelet_*` API remains its own approval
gate, like `GF_viability()` and `GF_bayes()`.

* **Internal wavelet module on germination increments only**
  (`R/GF_wavelet.R`): Morlet (omega0 = 6) CWT by FFT convolution in
  base R (Torrence & Compo 1998), coherence with a driver by
  time-and-scale smoothing (Grinsted et al. 2004). Cumulative curves
  are an error asking for increments; series under 32 intervals are
  descriptive only and significance contours are refused there.
* **Graphics in the agriWaveInfer pattern** (Walter, 2026-12-28):
  ggplot2 >= 4.0.5 checked at runtime for this module, an S7
  specification object (S7 in Suggests) carrying dt/dj/null/seed/
  thresholds/colour, and the standard four-panel figure (increments;
  CWT power; coherence with mandatory phase arrows inside the COI
  where R2 >= 0.5; global spectrum), period on a log2 axis limited
  to [2*dt, n*dt/3], COI always shaded with boundary, provenance and
  phase convention declared, alt text and 600 dpi save with
  `.alt.txt` sidecar.
* **Colour argument**: single colour by name/hex or classic/modern
  palettes, under the Phase D safeguards (no silent recycling,
  monotone luminance, coherence fixed to [0, 1], colour never the
  only encoding, choice recorded and declared in alt text). Default:
  magma power + blue coherence ramp.
* **Significance contour only under a named null** (AR(1) or
  phase-randomised surrogates, pointwise 95%, multiplicity declared);
  without a named null it is refused. Association is never reported
  as a causal effect. Planted-truth check: 24 h cycle recovered
  (peak 24.68 h), coherence > 0.99 near 24 h inside the COI, phase
  -45 degrees for a planted 3 h driver lead.

# germinaFlow 0.6.0.9007

Fase G (Bayesian opt-in, frontier; development version, not
published). No new exports: `GF_bayes()` remains its own approval
gate, and the Bayesian route never replaces the frequentist default.

* **Internal hierarchical Beta-binomial partial pooling** of final
  germinability by design cell over experimental units (block/lot
  level): unit proportions ~ Beta(mu*kappa, (1-mu)*kappa), counts
  binomial, hyperparameters integrated on a deterministic grid --
  exact up to grid resolution, no MCMC engine required, fully
  reproducible. Declared physiological priors (mu ~ Beta(2,2),
  kappa log-normal median 20) with weak/flat sensitivity reported.
* **Calibration (planted truth, mu = 0.7, kappa = 15, 6 units of
  50, 200 replicates):** 95% credible-interval coverage 0.955,
  HDI coverage 0.945; pooled unit estimates beat raw proportions
  in MSE (0.00337 vs 0.00406). Guardrails: priors declared,
  sensitivity shown, shrinkage toward the cell mean only.
* **brms/Stan route** errors clearly naming missing engines
  (brms/posterior/loo absent in the validation environment);
  interval-censored cure-fraction modelling, R-hat/ESS/loo/PPC and
  posterior contrasts remain frontier items until engines and
  Windows toolchain validation exist.

# germinaFlow 0.6.0.9006

Fase F (parallel replicates + cross-engine validation; development
version, not published). API additive: `GF_bootstrap()` and
`GF_power()` gain `parallel = FALSE, workers = NULL`; no new exports.

* **Optional parallel replicates, base R only.** `parallel = TRUE`
  maps bootstrap resamples (including the BCa jackknife) and power
  replicates over `workers` base-`parallel` workers -- forked
  `mclapply` on Unix-alikes, a PSOCK cluster on Windows
  (`workers = NULL` uses physical cores minus one). No
  `future`/`mirai` dependency is added (mirai is not installed in
  the validation environment; future is present but not required),
  and the serial default needs no backend at all. `workers > 1`
  without `parallel = TRUE` is an error, never silently serial.
  The inner bootstrap of `GF_power(method = "bootstrap")` stays
  serial inside each replicate. On Windows, PSOCK workers load the
  installed germinaFlow and its version is checked against the
  session (a `load_all()` development copy is refused loudly).
* **Per-replicate seeds, identical serial/parallel results.**
  Replicate seeds are pre-generated in the master process and each
  replicate starts from its own seed in both modes, so serial and
  parallel runs with the same `seed` are `identical()` in replicates
  and summaries (power tables except elapsed-time columns). The
  execution record (`$parallel`: backend/workers actually used) and
  `$replicate_seeds` are stored on both objects. **Seed-stream
  change:** because seeds are now drawn per replicate instead of
  streaming from one RNG sequence, a given `seed` yields different
  (equally valid) replicates than in <= 0.6.0.9005.
* **Cross-engine validation** (`inst/validation/
  cross_validation_faseF.R`, report `cross-validation-faseF.md`):
  `drcte::drmte()` called directly vs `GF_tte()` on the same
  saturated model -- max coefficient and logLik differences 0.
  `germinationmetrics` 0.1.10 per-unit parity where definitions
  coincide (grp/gsi/mgt/mgr/var_time/cvg/synchrony/uncertainty/
  Farooq t50; max abs diff <= 7.1e-15 over 12 units), with
  divergences documented where they do not (Timson divided by
  t_last here, CV percent vs proportion, Coolbear vs Farooq t50,
  CUGerm vs t90-t10 uniformity). `icenReg` is **absent** in the
  validation environment: no icenReg comparison was run or is
  claimed; the planned no-cure-submodel comparison is specified in
  the report and icenReg stays out of `Suggests` until executed.
* **Minimum tested Suggests versions** declared in DESCRIPTION:
  `drcte (>= 1.0.65)`, `drcSeedGerm (>= 1.0.1)`,
  `germinationmetrics (>= 0.1.10)` (validation only). `parallel`
  joins `Imports` (base R).
* **Benchmark** (`inst/validation/benchmark_faseF.R`, results
  `benchmark-faseF.md`/`.csv`): serial vs 2/4 workers with
  `identical()` equivalence on every workload; speedups are
  machine/load dependent and reported as measured, including the
  cheap-replicate case where fork overhead dominates.

# germinaFlow 0.6.0.9005

Fase E (physiology/longevity; development version, not published).
No new exports: `GF_viability()` remains a separate approval gate.

* Internal Ellis-Roberts viability fit (v = Ki - p/sigma) with
  Mead & Gray control-viability cV, p50 extrapolation flag and
  dormancy-confounding warning; sigma from user-supplied species
  constants (KE/CW/CH/CQ), never invented.
* Internal halotime fit (Bakhshandeh et al. 2020, normal base salt
  concentration) by interval-censored binomial MLE; the installed
  drcSeedGerm has no Halo engine, so this is not exposed through
  GF_hydrothermal() yet.
* Thermoinhibition (Alvarado & Bradford 2002) remains the
  hydrothermal_normal_bs shift above To, with an explicit implied
  ceiling helper for diagnostics. Single-Tb limitation declared.

# germinaFlow 0.6.0.9004

Fase D (figures/architecture; development version, not published).
API additive: `GF_plot()` gains `color = NULL`.

* **Colour choice.** Single colour by name/hex (single series or
  continuous ramp only; error with multiple categories), user colour
  vectors and classic/modern palettes (Okabe-Ito default, viridis,
  magma, plasma, inferno, cividis, ColorBrewer dark2/set2/paired/
  blues/reds, grey). Colours are never recycled; continuous ramps
  require monotone luminance; diverging scales keep a white centre
  (zero) and reject a single colour. The choice is recorded in the
  `gf_plot_info` attribute and declared in the alt text; colour is
  never the only encoding (linetype/shape/labels remain).
* **Theme** revalidated under ggplot2 4.0.5 in the agriWaveInfer
  pattern (theme_minimal, white background, #E5E5E5 major grid,
  bold title/axes, legend at bottom, left caption carrying the
  scientific declarations), sizes in points stable at 300/600 dpi
  and in PDF/SVG. Export remains `GF_save_plot()` (600 dpi default,
  `.alt.txt` sidecar).
* **Architecture.** `GF_plot.R` split by family (theme, curves,
  TTE, applied, save); internal validators with documented
  contracts for the 12 S3 classes (report_bundle asymmetry kept);
  S7 remains a separate gate, no migration.

# germinaFlow 0.6.0.9003

Fase C (editorial tables; development version, not published).
API additive except the approved default switch below. "Q1" means
the target-journal quartile (revista-alvo), not a quartile estimand.

* **Default interval switched: percentile -> t-inflated.** As
  approved after the Fase B coverage simulation (percentile
  0.791--0.889 vs t-inflated 0.923--0.944 at nominal 95%),
  `GF_tte()` now defaults to `ci_method = "t"` and `GF_indices()`
  to `method = "t"` (between-unit t). Percentile remains a
  documented opt-in (`ci_method = "percentile"` /
  `method = "bootstrap"`), deprecated as a default. Other
  functions already defaulted to `"t"`.
* **Editorial tables.** `GF_table()` gains
  `engine = c("data.frame", "tinytable", "flextable", "gt")`
  (default unchanged), `style = "journal"`, `digits` and
  `caption`. A canonical internal specification copies numbers
  from the data-frame table (never recomputed), renders
  estimate [CI] in one column with booktabs rules, and adds
  footnotes declaring interval method, replication (experimental
  units), flags/notes and an interpretation note covering
  t25/T50/t75 timing rows. `tinytable` is the primary engine
  (LaTeX/HTML/Typst), `flextable` serves Word, `gt` is secondary;
  all are Suggests with graceful degradation to the canonical
  data frame plus an actionable warning when absent.

# germinaFlow 0.6.0.9002

Fase B (statistical hardening; development version, not published).
API preserved: every change is additive (new argument with the
current behaviour as default, new estimands/indices, new columns
and object fields). No default was switched -- in particular the
percentile interval default of `GF_tte()` is unchanged (see the
deprecation announcement below; switching it is a maintainer
decision at a later gate) and grouping letters still await a
public `SK_estimands()` entry point in ScottKnottX.

* **Deprecation announced: percentile bootstrap interval default.**
  A coverage simulation with known truth (CRD and randomized
  complete blocks, 4 and 8 resampling entities, estimands `grp`
  and `t50`, 800 assays per scenario) measured nominal-95%
  coverage of 0.791--0.889 for the percentile interval and
  0.785--0.891 for BCa -- both undercover, BCa does not rescue the
  percentile interval at these replication levels -- against
  0.923--0.944 for the t-inflated bootstrap-SD interval
  (`method = "t"` in `GF_bootstrap()`/`GF_compare()`, already the
  default there). The percentile default of `GF_tte()` is
  therefore on a deprecation cycle: this version adds
  `ci_method = c("percentile", "t")` to `GF_tte()` (default
  `"percentile"`, unchanged, no runtime deprecation warning yet)
  so the t-inflated interval is available in place; a later
  version may switch the default after a maintainer decision at
  the release gate. Until then, report t-inflated intervals
  (`GF_tte(..., ci_method = "t")` or `GF_bootstrap(fit,
  method = "t")`). The same undercoverage applies to `P(t_end)`;
  it is not exempt.
* **Few-blocks runtime warning.** Resampling whole blocks with
  fewer than 8 blocks now issues one centralised warning, recorded
  in `$warnings`, on every path that resolves to block resampling:
  `GF_bootstrap(context = "blocks")` and the `"auto"` paths of
  `GF_bootstrap()`, `GF_tte()`, `GF_compare()`,
  `GF_hydrothermal()` and `GF_vigor()`. The resampling context is
  unchanged; the warning states the fragility (t df = blocks - 1).
* **`B.failed` always in the tables.** `GF_table()` for a
  `GF_tte()` fit and for `GF_compare()` (both
  `what = "contrasts"` and `what = "estimands"`) now carry
  `B.used`/`B.failed` columns even when `B.failed` is zero
  (excluded contrasts show `NA`); `GF_compare()` contrast and
  estimand rows record `B.failed` as well.
* **Quartiles.** `GF_indices()` adds `t25`/`t75` on the declared
  `quantile_basis` (definitions included; undefined with a reason
  when the basis total is not reached), and `GF_tte()` adds
  `T25`/`T75` as quantiles of the germinable fraction, the declared
  basis of `T10`/`T50`/`T90`. They flow through `GF_bootstrap()`,
  `GF_compare()` and `GF_table()` like the other quantiles.
* **Multi-start retry of time-to-event refits.** In the `GF_tte()`
  bootstrap, in `GF_bootstrap()` refits of a `GF_tte()` fit and in
  the inner bootstrap of `GF_power()`, a refit whose first attempt
  fails **or gives non-finite coefficients/estimands** is retried
  from the engine default start and from deterministic perturbed
  starts; among viable retries the highest log-likelihood is kept.
  Attempts are counted (`boot$retry_count`/`boot$retry_resamples`,
  `retry_count`/`retry_resamples` on the bootstrap object,
  `n_retries` per `GF_power()` scenario). A successful first
  refit is not compared against other starts: this is failure
  recovery, not a global-optimum search.
* **Identifiability guard, propagated honestly.** `model_G_at_end`
  is now computed per reported profile from the fitted `(b, e)`,
  including custom `param_formulas` profiles without a `cell`
  column; the old observed-plateau rule no longer acts as a silent
  fallback (it remains `d_identified_old`, descriptive only), and
  an uncomputable `G(t_end)` is `NA` with a warning, never assumed
  identified. The continuous `model_G_at_end`/`model_remaining`,
  a declared borderline zone (0.85 <= G(t_end) < 0.90) and
  per-estimand `extrapolated` flags (T90 when G(t_end) < 0.90,
  T75 below 0.75, T50/`e` below 0.50, T25/T10 analogously) are
  recorded in `$identifiability_profiles`, in the estimand table,
  in `GF_table()`, and propagated through `GF_bootstrap()` (object
  field and summary columns), so intervals published from a
  bootstrap object keep the guard. `GF_compare()` applies the `d`
  guard per profile, custom profiles included. Documentation now
  states what the 0.90 guard is -- a population filter computed
  from the fitted model, not a per-assay certificate: near the
  threshold, crossing it by noise selects underestimates of `d`,
  and a misspecified tail can produce a false plateau the guard
  cannot detect (cross-check `GF_tte_diag()`) -- and what
  `P(t_end)` is: germination by the last day, not capacity,
  mixing capacity with speed and not comparable across assay
  durations. Duration planning is documented in multiples of `e`
  given `b` (`t90 = e * 9^(1/b)` for the log-logistic).

# germinaFlow 0.6.0.9001

Fase A (packaging and documentation hygiene; development version).
No change to `R/` code, to the public API, or to any default of the
0.6.0 functions -- in particular the percentile defaults and the
pending grouping-letters decision are untouched. "Q1" in the project
roadmap means the target-journal quartile (revista-alvo) for the
package article, not a function, estimand or release gate in this
version.

* Infographics restored to the source repository
  (`inst/infographics/`: 24 SVG panels, 16 dense English image
  panels, both atlases, HTML index, catalog and generation scripts;
  51 files) and declared **repository only**: `.Rbuildignore`
  excludes the whole directory from the built tarball, and
  `DESCRIPTION`/`README.md` now say so explicitly instead of
  implying the panels are installed with the package.
* `inst/` build-artifact audit: rendered artifacts are excluded
  from the tarball without deleting any source -- cheatsheet PDFs
  and their LaTeX build files, `inst/cookbook/cookbook.html`,
  `inst/references/germinaFlow-References.pdf` and the Windows 11
  validation-guide PDF stay in the repository; the Markdown/BibTeX/
  RIS/R/CSV/JSON sources, cookbook examples/outputs/evidence and
  the validation executor still ship.
* Single bibliography: `vignettes/references.bib` and
  `inst/references/germinaFlow-References.bib` are now
  byte-identical copies of one 33-entry bibliography (the 24
  vignette entries, including the 5 software manuals, plus the 9
  companion-only entries: Turnbull 1976, Efron & Tibshirani 1993,
  Holm 1979, Benjamini & Hochberg 1995, Scott & Knott 1974,
  Clopper & Pearson 1934, Okabe & Ito 2008, ISTA 2026, RAS 2025).
  Vignette keys are canonical; the companion `.md`/`.ris` keys were
  renamed to match. 21 DOIs verified against Crossref on
  2026-12-14; entries without a located DOI still carry none.
* `inst/CITATION` added, so `citation("germinaFlow")` works; the
  package has no DOI yet and the citation asks for the version
  used. No DOI was invented.
* `DESCRIPTION`: minimum `ggplot2 (>= 3.4.0)` declared in
  `Imports`, matching the `linewidth` aesthetic already used by
  `GF_plot()` (renamed from `size` in ggplot2 3.4.0); no code
  change was needed.
* New packaging test
  (`tests/testthat/test-packaging-faseA.R`): bibliography copies in
  sync with unique keys and no duplicated DOI, `CITATION` parses
  and matches `DESCRIPTION`, and (in the source tree)
  `.Rbuildignore` covers the repository-only artifacts above while
  their sources remain present. Source-tree checks skip cleanly
  when run from the built tarball, where those files are absent by
  design.
* Roadmap recorded, not implemented in this phase: the quartile
  estimands `t25`/`t75` (indices) and `T25`/`T75` (time-to-event)
  are future work -- `t50`/`T50` already exist (interpolated index
  and model median `e`) and are not part of that item -- and a
  wavelet module is planned for Fase H on top of the new `ggplot2`
  graphics layer with S7 classes, awaiting its specification --
  neither is promised for 0.6.0.9001 and no API was sketched here.
  (The quartiles were implemented in Fase B, 0.6.0.9002.)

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
