---
title: "germinaFlow cheatsheet 02 --- Classical germination indices"
subtitle: "germinaFlow 0.5.0 (2026-12-14) --- `GF_indices()`"
date: "2026-12-14"
geometry: margin=1.4cm
colorlinks: true
header-includes: |
  \newcommand{\cheatsheetid}{02 --- indices}
---

## What it computes

Per experimental unit, then summarized per design cell with
between-unit intervals (Ranal & Santana 2006; Maguire 1962;
Timson 1965; Labouriau 1983):

* `grp` germinability (%), `gsi` Maguire speed index,
  `timson` Timson index;
* `mgt` mean germination time, `mgr` mean rate, `var_time`,
  `sd_time`, `cv_time`, `cvg` Kotowski velocity coefficient;
* `t10/t25/t50/t75/t90` interpolated quantiles (declared basis), `uniformity`,
  `synchrony` (Primack 1980 via Ranal & Santana), `uncertainty`
  (Labouriau & Valadares 1976, bits).

```r
idx <- GF_indices(gf, B = 999, seed = 1)
idx$summary
idx$by_unit
idx$undefined # NA indices with their recorded reasons
```

## Intervals

* `method = "bootstrap"` (default): resample **units** within
  design cells (whole blocks in blocked designs). `B = 999`
  default; small `B` in examples is for speed only.
* `method = "t"`: between-unit t interval. `method = "none"`:
  point summaries only, labelled as such.
* Percentile bootstrap intervals **undercover** at small numbers
  of units (measured in Phase 4); where a percentile interval is
  offered it is labelled, and the `t`-inflated interval is the
  default in `GF_bootstrap()`/`GF_compare()`.

## Undefined is NA with a reason

A unit (or cell) with no germination has no mean germination
time. The value is `NA`, `n_defined` counts how many units
defined it, and `$undefined` records why. Never replace with 0:
a zero MGT would claim instant germination (cookbook topic 08).

## T50 of what? Declare the basis

```r
GF_indices(gf, quantile_basis = "final_germinated")
GF_indices(gf, quantile_basis = "denominator")
```

Relative to the final germinated count, T50 always exists when
anything germinated; relative to the denominator it may not
(germinability < 50%) and then is `NA` with reason. The basis is
recorded in the object (`idx$quantile_basis`) and differs from
the model median `e` of sheet 03 --- do not mix the three T50s
(interpolated-final, interpolated-denominator, model) in one
table without naming them.

## Description vs inference

Indices describe; they do not separate capacity from speed under
censoring. When the pre-flight (sheet 01) recommends
`time_to_event`, report indices as description and infer with
`GF_tte()` + `GF_compare()` (sheets 03--04).
