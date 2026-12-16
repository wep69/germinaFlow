---
title: "germinaFlow cheatsheet 05 --- Hydro / thermal / hydrothermal time"
subtitle: "germinaFlow 0.5.0 (2026-12-14) --- `GF_hydrothermal()`"
date: "2026-12-14"
geometry: margin=1.4cm
colorlinks: true
header-includes: |
  \newcommand{\cheatsheetid}{05 --- hydrothermal}
---

## Models (Bradford 2002; Onofri et al. 2018)

One-step hydrothermal-time-to-event models orchestrating
`drcSeedGerm` through `drcte::drmte()`, with partial interval
counts --- not two-step rate regressions.

```r
fit <- GF_hydrothermal(gf, model = "hydrotime",
                       B = 199, seed = 1)
fit <- GF_hydrothermal(gf, model = "thermal",
                       B = 199, seed = 1)
fit <- GF_hydrothermal(gf,
  model = "hydrothermal", B = 199, seed = 1)
fit$parameters
```

`model` also: `"hydrotime_normal"`, `"hydrothermal_normal"`,
`"hydrothermal_normal_bs"`, `"hydrothermal_loglogistic"`.
Environment columns are arguments (`temp = "temp"`, `psi = "psi"`)
with declared units (`temp_unit`, `psi_unit`, `time_unit`).

## Parameters you report

Base water potential `Psib`, hydrotime constant `thetaH`,
base temperature `Tb`, hydrothermal constant `ThetaHT`,
spread of `Psib` in the population, germinable fraction ---
each with unit, meaning and a unit/block bootstrap interval
(`bootstrap_context = "auto"/"units"/"blocks"`,
`ci_method = "t"` default; percentile labelled, sheet 04).

## Starting values, bounds, identification

* Data-derived starting values + `multi_start = TRUE` by default;
  `start=` overrides, `bounds=` declares physiological bounds.
* A parameter **on a bound** is flagged (`at_bound`), and weakly
  identified parameters are flagged (`identified = FALSE`) ---
  never presented as precise. Known weak spot: the
  `hydrothermal_normal_bs` variant can be weakly identified;
  no confirmatory coverage simulation for the `Tb` x `Theta`
  pair exists yet (declared limitation).
* Frozen setups: cookbook topic 20 (hydrotime, truth
  `Psib = -1.4` MPa, `thetaH = 1.5` MPa day) and topic 21
  (hydrothermal, 15/20/25 degC x 0 to -1.2 MPa), executed with
  small `B = 19` for speed --- use `B >= 199` for reporting.

## Design advice

Cross temperature x water potential with replicated **units** per
environment (the bootstrap needs units, not just seeds); include
environments near the expected `Psib`/`Tb` or those parameters
are extrapolations, and keep the assay long enough for a plateau
at the mildest environment (sheet 01).
