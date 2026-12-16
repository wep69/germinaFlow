---
title: "germinaFlow cheatsheet 06 --- Vigor and assay planning (power)"
subtitle: "germinaFlow 0.5.0 (2026-12-14) --- `GF_vigor()`, `GF_power()`"
date: "2026-12-14"
geometry: margin=1.4cm
colorlinks: true
header-includes: |
  \newcommand{\cheatsheetid}{06 --- vigor-power}
---

## Vigor at the unit level (Sako et al. 2001; Castan et al. 2018)

Seedlings are subsamples; the experimental unit is the replicate.

```r
vig <- GF_vigor(seedlings,
  design = ~ block + lot, B = 499, seed = 1)
vig <- GF_vigor(seedlings, data = gf, indices = idx,
                B = 499, seed = 1)
vig$summary; vig$joint
GF_table(vig, what = "correlations")
```

* Shoot/root lengths aggregated per unit: growth, uniformity
  (`uniformity = "unif_1"/"unif_2"`) and vigor indices with
  weights `wr = 0.9`, `wg = 0.7` (declared, changeable) and
  declared `length_unit`.
* A unit with no seedlings is `NA` with reason, never zero vigor.
* Joint table: capacity, speed, uniformity and vigor per cell;
  trait correlations estimated **between units**, with the
  interval method labelled by origin (vigor vs germination object).

## Planning by simulation with known truth

```r
pow <- GF_power(d = 0.9, e = 4.5, b = 3.5,
                ratio_e = 0.75,
                estimand = "e", units_per_cell = c(4, 6, 8),
                seeds_per_unit = c(25, 50), duration = 10,
                sd_logit_d = 0.4, sd_log_e = 0.15,
                method = "unit_t", NREP = 200, seed = 2)
pow$table; pow$recommendation
```

* Declare the effect (`delta_d` or `ratio_e`, or a fitted object
  via `fit=`), the decision rule (`criterion = "power"` with
  `target_power`, or `"precision"` with `target_halfwidth`),
  heterogeneity (`sd_logit_d`, `sd_log_e`) and `alpha`.
* Grid over `units_per_cell` x `seeds_per_unit` x `duration`;
  Monte Carlo (Clopper-Pearson) intervals and **fit failures**
  (`n_failed`) are reported, not discarded silently.
* `method`: `"sandwich"` (engine fits), `"bootstrap"`,
  `"unit_t"` (planning approximation, no engine fits).
* Lessons the simulation teaches: units beat seeds per unit once
  dishes are heterogeneous; a short assay destroys information
  about `d` (cookbook topic 25, null-effect check near `alpha`).
  Small `NREP` in examples is for speed --- the Monte Carlo
  interval shows the coarseness; increase for real planning.
