# germinaFlow 0.7.0 — Cheatsheet (English)

**Germination Assays with Declared Experimental Design** · 19 exported `GF_` functions · R >= 4.1.0 · GPL (>= 2) · GitHub, not CRAN

## Purpose

Design-aware analysis of seed germination, emergence and vigor assays in R. The experimental design (completely randomized, randomized complete block, or factorial), the experimental unit (dish, tray, roll or plot) and the germination denominator (seeds sown or viable seeds) are declared once in GF_data() and carried through every analysis, so uncertainty is quantified between experimental units — never between seeds within a unit, which would be pseudoreplication. germinaFlow is not GerminaR and not germinationmetrics; it complements those index calculators with declared design and between-unit uncertainty. New exports in 0.7.0: GF_viability() (Ellis-Roberts seed viability/longevity), GF_bayes() (Bayesian Beta-binomial partial pooling of final germinability) and GF_wavelet() (exploratory Morlet wavelet coherence of germination increments). The core needs no suggested engine; GF_tte(), GF_hydrothermal() and the model-based GF_power() rules use drcte/drcSeedGerm as optional Suggests with graceful degradation.

## Install

Not on CRAN — install from GitHub:  remotes::install_github("wep69/germinaFlow")   (full install with the 12 vignettes: add build_vignettes = TRUE; all suggested engines: dependencies = TRUE).  Equivalent: pak::pak("wep69/germinaFlow").  Requires R >= 4.1.0; licence GPL (>= 2).

## Workflow

```r
GF_data()  ->  GF_preflight()  ->  GF_indices() / GF_tte() (+ GF_curve(), GF_tte_diag())  ->  GF_hydrothermal() / GF_vigor()  ->  GF_compare() / GF_bootstrap()  ->  GF_power() (planning)  ->  GF_table() + GF_plot() / GF_save_plot() / GF_plot_alt_text()  ->  GF_report_bundle()
GF_viability()  |  GF_bayes()  |  GF_wavelet()   (new exports in 0.7.0)
```

## Defaults in 0.7.0 — t-inflated intervals

Interval default switched to t-inflated in 0.7.0: GF_tte(ci_method = "t"), GF_indices(method = "t"), GF_bootstrap(method = "t"), GF_compare/GF_hydrothermal/GF_vigor(ci_method = "t"). In the known-truth coverage simulation (800 assays/scenario; CRD/RCB/factorial; 4 and 8 entities) percentile intervals covered 0.791-0.889 and BCa 0.785-0.891 at nominal 95%, against 0.923-0.944 for the t-inflated interval. Percentile remains a documented opt-in, deprecated as a default. Always set seed for reproducibility; B, B.used and B.failed are recorded in every bootstrap object.

## Colour argument

GF_plot(color = ...): NULL = Okabe-Ito colourblind-safe default; a single colour by name/hex (single series only); a user vector of colours (never recycled — too few colours is an error); or a palette name: okabe_ito, viridis, magma, plasma, inferno, cividis, brewer_dark2, brewer_set2, brewer_paired, brewer_blues, brewer_reds, grey. Safeguards: monotone luminance for sequential ramps, white-centred diverging ramps, colour never the only encoding (redundant linetype/shape). The choice is recorded in the gf_plot_info attribute and declared in the alt text. Note: GF_wavelet(color = ...) is narrower — a single colour (name/hex) or a palette name only, under the same safeguards.

## The 19 exports (signatures verbatim; the 16 established exports from `man/*.Rd`, GF_viability()/GF_bayes()/GF_wavelet() as approved for 0.7.0)

### `GF_data()` — Declare a germination assay: canonical data structure and design

```r
GF_data(data, design, unit = "unit_id", time = "time", count = "count", seeds = "n_seeds", viable = NULL, denominator = c("sown", "viable"), counts = c("partial", "cumulative"), block = "block", removed = NULL)
```

Declare the assay once: design (CRD ~ treatment, RCBD ~ block + treatment, factorial), experimental unit (dish/tray/roll/plot) and denominator (seeds sown or viable). Builds the canonical interval-censored structure: partial counts per inspection interval plus the obligatory final t_end = Inf row for seeds that never germinated (right censoring made auditable). Cumulative input is converted with a monotonicity check.

*Key note:* Everything downstream inherits this declaration; uncertainty is between units, never between seeds within a unit.

### `GF_preflight()` — Pre-flight diagnostic of a germination assay

```r
GF_preflight(x, plateau_k = 2L)
```

Pre-flight diagnostic before any model: final germinated/censored fractions, final plateau (plateau_k), units at 0%/100% at first inspection (identifiability), units per design cell, irregular intervals, and a recorded model recommendation (indices only / time-to-event / hydrothermal). Flags are structured data, not just text.

*Key note:* Run it first: no plateau => d is not identified; use P(t_end) instead.

### `GF_indices()` — Classical germination indices with between-unit uncertainty

```r
GF_indices(x, method = c("t", "bootstrap", "none"), B = 999L, seed = NULL, conf.level = 0.95, quantile_basis = c("final_germinated", "denominator"))
```

Classical indices per experimental unit — germinability, Maguire speed, Timson, mean germination time/rate, variance & CV of germination time, Kotowski velocity, interpolated t10/t25/t50/t75/t90 (declared quantile_basis), uniformity, synchrony Z, uncertainty U (bits) — summarised by design cell with between-unit intervals. Undefined indices are NA with a recorded reason, never disguised zeros.

*Key note:* 0.7.0 default method = "t" (t-inflated); "bootstrap"/"none" remain available.

### `GF_curve()` — Descriptive four-parameter Hill curve (least squares, with caveat)

```r
GF_curve(x, B = 0L, seed = NULL, conf.level = 0.95)
```

Descriptive four-parameter Hill curve by least squares on cumulative proportions, for comparability with the older literature. B = 0 by default (no bootstrap).

*Key note:* Explicit caveat: ignores interval censoring — descriptive, not for inference.

### `GF_tte()` — Time-to-event model for germination with a never-germinating fraction

```r
GF_tte(x, dist = c("loglogistic", "lognormal", "weibull"), params_by = c("d", "e"), select = c("none", "lrt"), alpha = 0.05, param_formulas = NULL, profiles = NULL, block_effect = c("auto", "fixed_e", "fixed_d_e", "stratify", "none"), removals = c("censor", "nongerminated", "exclude"), times = NULL, B = 499L, seed = NULL, conf.level = 0.95, bootstrap_context = c("auto", "units", "blocks"), sandwich = c("auto", "yes", "no"), upper_d = 1, ci_method = c("t", "percentile"))
```

Interval-censored time-to-event model with a never-germinating fraction: germinable fraction d, model median e (T50), uniformity b, T10/T25/T75/T90 and absolute P(t) per design cell/profile, orchestrating the validated drcte engine (optional Suggests, graceful degradation). Log-logistic/log-normal/Weibull; params_by declared or chosen by LRT (select = "lrt"); block as fixed effect/stratification; between-unit (whole-block) bootstrap intervals; d flagged not identified without a final plateau, with extrapolation flags and B.failed recorded.

*Key note:* 0.7.0 default ci_method = "t" (t-inflated); percentile is a documented opt-in.

### `GF_tte_diag()` — Independent diagnostic: Turnbull NPMLE and no-cure AFT via survival

```r
GF_tte_diag(x, dist = c("lognormal", "loglogistic", "weibull"), times = NULL, removals = c("censor", "nongerminated", "exclude"))
```

Independent diagnostic via survival: Turnbull NPMLE per cell plus a no-cure AFT model. Works without drcte.

*Key note:* No-cure AFT cannot estimate d and inflates its median when a cure fraction exists — diagnostic only.

### `GF_hydrothermal()` — Hydrotime, thermal-time and hydrothermal-time models with declared design

```r
GF_hydrothermal(x, model = c("hydrotime", "hydrotime_normal", "thermal", "hydrothermal", "hydrothermal_normal", "hydrothermal_normal_bs", "hydrothermal_loglogistic"), temp = "temp", psi = "psi", B = 199L, seed = NULL, conf.level = 0.95, ci_method = c("t", "percentile"), bootstrap_context = c("auto", "units", "blocks"), start = NULL, bounds = NULL, multi_start = TRUE, removals = c("censor", "nongerminated", "exclude"), time_unit = "days", psi_unit = "MPa", temp_unit = "degC")
```

Hydrotime, thermal-time and hydrothermal-time models (Bradford 2002; Onofri et al. 2018) orchestrating drcSeedGerm through drcte::drmte() with partial interval counts, data-derived starting values (derivations recorded), declared physiological bounds, multi-start with failures recorded, and unit/block bootstrap intervals for Tb, Tc, psi_b(50), sigma_psi_b and the time constants. Units declared via time_unit/psi_unit/temp_unit.

*Key note:* Needs the suggested drcte + drcSeedGerm engines.

### `GF_vigor()` — Seedling vigor connected to the germination assay, by experimental unit

```r
GF_vigor(seedlings, data = NULL, tte = NULL, indices = NULL, design = NULL, unit = "unit_id", seedling = NULL, shoot = "shoot", root = "root", total = NULL, wr = 0.9, wg = 0.7, uniformity = c("unif_1", "unif_2"), B = 499L, seed = NULL, conf.level = 0.95, ci_method = c("t", "percentile"), length_unit = "cm")
```

Seedling shoot/root lengths aggregated to the experimental unit (seedlings are not replicates): Sako/Castan growth, uniformity and vigor indices (weights wr/wg) with between-unit intervals, NA-with-reason for units without seedlings, a joint capacity x speed x uniformity x vigor table per cell/lot, and trait correlations estimated between units.

*Key note:* GF_compare()/GF_bootstrap() also accept vigor objects.

### `GF_compare()` — Compare design cells on declared estimands, with family and letters status

```r
GF_compare(x, estimands = NULL, pairs = "all", adjust = c("holm", "bonferroni", "BH", "none"), family_scope = c("all", "per_estimand"), conf.level = 0.95, boot = NULL, B = NULL, seed = NULL, ci_method = c("t", "percentile"), letters = FALSE, allow_unidentified_d = FALSE)
```

Pairwise contrasts between design cells on declared estimands (from GF_tte(), GF_indices() or GF_vigor()), on the inference scale (logit for d and P(t); log for e/T50/quantiles/b and positive indices), so the primary contrast is an odds ratio or ratio, with the natural-scale difference alongside. One declared bootstrap distribution is the single source of uncertainty; the family (pairs x estimands, family_scope) is declared and p-values are Holm-adjusted by default. Cells with unidentified d are excluded from d contrasts unless allow_unidentified_d = TRUE.

*Key note:* letters = TRUE checks ScottKnottX at runtime and, when SK_estimands() is available (published dev 0.4.0.9001), computes grouping letters from theta/vcov/labels/scale with declared direction (in time estimands, "a" = fastest); otherwise letters are omitted with the reason declared — never faked.

### `GF_bootstrap()` — Bootstrap in declared resampling contexts

```r
GF_bootstrap(x, context = c("auto", "units", "blocks", "strata", "seeds", "parametric", "permutation"), B = 499L, seed = NULL, conf.level = 0.95, method = c("t", "percentile", "normal", "bca"), strata = NULL, estimands = NULL, parallel = FALSE, workers = NULL)
```

Bootstrap in declared resampling contexts: units within cell, whole blocks, declared strata (never mixed), seeds within unit, parametric simulation from the fitted model, and permutation (a null distribution for testing, not an interval). Intervals on the inference scale; B/seed/B.used/B.failed always recorded. Optional parallel = TRUE (base R only; per-replicate seeds, so serial and parallel are identical() for the same seed).

*Key note:* context = "seeds" is diagnostic only — pseudoreplication if used for inference; GF_compare() refuses it. Default method = "t" (t-inflated).

### `GF_power()` — Power and sample size for germination assays, by simulation

```r
GF_power(d = NULL, e = NULL, b = NULL, fit = NULL, delta_d = NULL, ratio_e = NULL, use_fitted_difference = FALSE, estimand = NULL, t_eval = NULL, units_per_cell = c(4L, 6L, 8L), seeds_per_unit = 50L, duration = 14, inspection_times = NULL, sd_logit_d = 0, sd_log_e = 0, alpha = 0.05, conf.level = 0.95, criterion = c("power", "precision"), target_power = 0.8, target_halfwidth = NULL, method = c("sandwich", "bootstrap", "unit_t"), NREP = 200L, B = 99L, seed = NULL, parallel = FALSE, workers = NULL)
```

Power/sample-size planning by simulation with known truth over units_per_cell, seeds_per_unit and duration, for effects on d, e/T50 or P(t) (delta_d/ratio_e or a fitted model via fit/use_fitted_difference), with a declared decision rule (method: sandwich, bootstrap or unit_t), Monte Carlo intervals, recorded fit failures and cost, and a smallest-scenario recommendation. criterion = "power" (target_power) or "precision" (target_halfwidth). Optional parallel replicates.

*Key note:* Model-based rules need the suggested drcte engine.

### `GF_table()` — Consolidated interpretation table for a germinaFlow object

```r
GF_table(x, what = NULL, estimands = NULL, engine = c("data.frame", "tinytable", "flextable", "gt"), style = c("journal", "plain"), digits = 3L, caption = NULL, ...)
```

Consolidated interpretation table per cell/estimand — estimates, intervals, interval method, number of units and flags (d not identified, parameter on a bound, undefined indices, excluded contrasts) — the accessible textual version of every figure. engine = "data.frame" (canonical) or "tinytable"/"flextable"/"gt" (Suggests, graceful degradation); style = "journal" renders booktabs estimate [CI] with footnotes declaring method, replication and flags ("Q1" = target-journal classification).

*Key note:* Numbers are copied from the canonical table, never recomputed.

### `GF_plot()` — Publication figures for germinaFlow objects

```r
GF_plot(x, type = NULL, index = NULL, estimands = NULL, conf.level = 0.95, show_units = TRUE, x_var = NULL, base_size = 11, color = NULL, ...)
```

Editable ggplot2 figure for every germinaFlow object (plot() methods delegate to it): cumulative/partial curves with per-unit lines and between-unit bands (never per-seed bands), model curves plateauing at d with bootstrap bands, estimand/contrast forests with the correct reference line (1 for odds ratios/ratios on log scale, 0 for differences), hydrothermal response, vigor and power curves. Redundant linetype/shape encoding; alt text generated from the data drawn.

*Key note:* color = NULL is the Okabe-Ito colourblind-safe default — see Colour argument box.

### `GF_plot_alt_text()` — Retrieve the alt text of a germinaFlow plot

```r
GF_plot_alt_text(plot, ...)
```

Retrieve the alt text generated from the data actually drawn in a GF_plot() figure (axes, bands, legends, colour choice).

*Key note:* Use it as the figure's text alternative in manuscripts and HTML.

### `GF_save_plot()` — Save a germinaFlow plot for publication

```r
GF_save_plot(plot, filename, width = 7, height = 5, units = "in", dpi = 600, alt.text = TRUE, ...)
```

Save a germinaFlow plot for publication (default 7 x 5 in at 600 dpi; theme identical at 300/600 dpi and in PDF/SVG), writing a .alt.txt sidecar next to the figure when alt.text = TRUE.

*Key note:* Extra arguments pass to ggplot2::ggsave() via ....

### `GF_report_bundle()` — Self-contained HTML report bundle for a germination assay

```r
GF_report_bundle(..., data = NULL, preflight = NULL, file = NULL, dir = NULL, title = NULL, figures = TRUE, include.raw = FALSE, raw.data = NULL, overwrite = FALSE, width = 7, height = 5, dpi = 150)
```

One self-contained HTML report for any combination of germinaFlow objects: declared design, interpretation tables, figures with alt text, intervals, pre-flight and sessionInfo(). No raw data by default (include.raw = FALSE), overwrite protection, numbers copied from the objects, never recomputed.

*Key note:* 0.7.0 fix: no longer fails fatally on a GF_bootstrap() object.

### `GF_viability()` — Ellis-Roberts seed viability and longevity, with Mead & Gray cV (new export in 0.7.0)

```r
GF_viability(p, viable, n, cV = NULL, constants = NULL, moisture = NULL, temp = NULL)
```

Ellis-Roberts probit viability model: viability declines with storage period p (viable of n seeds at each period), with the Mead & Gray respondent fraction cV (observed viability = cV x Phi(v), cV in (0, 1]; non-respondent seeds stay in the denominator). Species constants (KE, CW, CH, CQ) are user-supplied via constants, with moisture/temp for the sigma equation log10 sigma = KE - CW log10(m) - CH t - CQ t^2 — constants come from the literature, never invented. Dormancy can confound viability: ungerminated viable seeds depress observed viability, so confirm with a tetrazolium/viability test before reading Ki/cV as longevity; extrapolation beyond storage is a model claim, not observation.

*Key note:* Halotime and thermoinhibition helpers remain internal, not exported, and are not exposed through GF_hydrothermal().

### `GF_bayes()` — Bayesian Beta-binomial partial pooling of final germinability (new export in 0.7.0)

```r
GF_bayes(x, prior = c("physiological", "weak", "flat"), conf.level = 0.95, sensitivity = TRUE, engine = c("grid", "brms"))
```

Hierarchical Beta-binomial partial pooling of final germinability over experimental units within each design cell: unit proportions shrink toward the cell mean, with posterior mean/median, equal-tailed credible interval and HDI per cell, and pooled-versus-raw unit proportions. Priors are declared (physiological Beta(2,2) on mu, log-normal kappa median 20; weak Beta(1.5,1.5), kappa median 10; flat Beta(1,1), kappa median 5) and sensitivity = TRUE reports all three. engine = "grid" (default) is deterministic-grid integration — reproducible, no MCMC engine required; engine = "brms" is the optional brms route. Calibrated coverage 0.955 (HDI 0.945) in the planted-truth simulation. Missing engines error clearly, never silently.

*Key note:* Opt-in only: it never replaces the frequentist default, and it covers final germinability only — not interval censoring/TTE (that is GF_tte()).

### `GF_wavelet()` — Exploratory Morlet wavelet coherence of germination increments (new export in 0.7.0)

```r
GF_wavelet(increments, driver = NULL, dt = 1, unit = "intervals", input = c("increments", "cumulative"), null = c("none", "ar1", "phase_randomized"), contour = FALSE, n_surrogates = 199L, seed = 20261228L, color = NULL, phase_min_coherence = 0.5, max_arrows = 400L, figure = TRUE, ci = FALSE, B_ci = 199L, ci_level = 0.95, ci_band = NULL, block_length = NULL, unit_series = NULL)
```

Exploratory Morlet (omega0 = 6) continuous wavelet transform and coherence on germination increments only — input = "cumulative" is an error (supply diff(cumulative) instead); the analysis never runs on the cumulative curve itself. Series must be numeric, finite, non-constant, at least 16 intervals (fewer than 32 intervals is descriptive/exploratory only and significance contours are refused); a driver must match in length. The cone of influence is always shown (grey shading outside, boundary drawn); phase arrows (right = in phase, up = driver leads) and the significance contour appear only inside the COI, arrows only where coherence R2 >= phase_min_coherence (default 0.5, at most max_arrows). The contour is pointwise 95% under a named null (null = "ar1" or "phase_randomized", n_surrogates and seed recorded) with no family-wise correction, and is refused without a driver or named null. color is a single colour (name/hex) or a palette name, under the GF_plot() colour safeguards (NULL = magma power + blue coherence ramp; no silent recycling; coherence on a fixed [0, 1] scale; colour never the only encoding). figure = TRUE returns the four-panel figure (increments, CWT power, coherence, global spectrum) with alt text and recorded provenance. ci = TRUE adds bootstrap CIs ($ci) for peak period, max coherence (ci_band) and phase/lead at the peak scale — moving-block (single series) or whole-unit bootstrap via unit_series (t-inflated; lead undercovers with few units, declared in NEWS). Needs ggplot2 >= 4.0.5 (checked at runtime for this module) and the S7 specification (Suggests) — no silent fallback if S7 is missing.

*Key note:* Association/precedence is never a causal effect; read contiguous contour regions at a declared period, not isolated pointwise islands.

## Limitations

Limitations, declared: grouping letters use ScottKnottX::SK_estimands() when available (published dev 0.4.0.9001) and are omitted with a declared reason otherwise — never faked; Scott-Knott partitioning is never reimplemented inside germinaFlow. Letters are a summary: intervals govern. GF_curve() ignores interval censoring (descriptive only); GF_tte_diag()'s no-cure AFT cannot estimate d. When a cell has no final plateau, d is not identified — report P(t_end). Few units per cell (or < 8 blocks) trigger runtime warnings: intervals are honest but wide, and percentile intervals undercover there. Nothing was submitted to CRAN; Windows 11 validation remains pending (guide in inst/validation/). The package has no DOI yet — cite the version used (citation("germinaFlow")). Halotime/thermoinhibition helpers remain internal, not exported; S7 migration of the S3 classes remains a separate gate. Infographics are repository-only and are not in the built tarball.

---

germinaFlow 0.7.0 cheatsheet (English) — signatures verbatim; 19 exports (GF_viability/GF_bayes/GF_wavelet new in 0.7.0). https://github.com/wep69/germinaFlow
