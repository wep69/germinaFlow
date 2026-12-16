---
title: "germinaFlow cheatsheet 01 --- Data declaration and pre-flight"
subtitle: "germinaFlow 0.5.0 (2026-12-14) --- `GF_data()`, `GF_preflight()`"
date: "2026-12-14"
geometry: margin=1.4cm
colorlinks: true
header-includes: |
  \newcommand{\cheatsheetid}{01 --- data-preflight}
---

## The one declaration everything carries

`GF_data()` declares, once: the **design** (CRD, randomized blocks,
factorial), the **experimental unit** (dish, tray, roll, plot) and
the **denominator** (seeds sown or viable seeds). Every later
function carries that declaration, so uncertainty is quantified
**between units, never between seeds within a unit**.

```r
library(germinaFlow)
gf <- GF_data(dat, design = ~ treatment)
gf <- GF_data(dat, design = ~ block + lot * trt)
gf <- GF_data(dat, design = ~ treatment,
              counts = "cumulative")
gf <- GF_data(dat, design = ~ treatment,
              viable = "n_viable",
              denominator = "viable")
```

## Canonical structure

* Input rows: one per unit x inspection time, **partial** counts
  (new germinations in the interval) unless `counts = "cumulative"`
  is declared --- conversion is checked, never guessed.
* The canonical `gf$intervals` adds the final row at `t_end = Inf`:
  the right-censored seeds that never germinated. They are data,
  not missing values.
* Column names are arguments (`unit`, `time`, `count`, `seeds`,
  `block`, `removed`), with defaults `unit_id/time/count/n_seeds`.

## Pre-flight before any model

```r
GF_preflight(gf)            # plateau_k = 2 by default
```

Reports per cell: units, final germinated fraction, right-censored
fraction, plateau reached or not, and flags with severity
(info/warning) plus a recommendation. Frozen example (cookbook
topic 05, simulated A/B, 6 dishes x 25 seeds, 14 days): mean final
germinated 67.7%, right-censored 32.3%, plateau yes (92% of units),
recommendation `time_to_event` --- final percentage confounds the
germinable fraction with speed.

## Reading the flags

* **No plateau / assay too short** --- the germinable fraction `d`
  is not identifiable; capacity and speed are confounded
  (cookbook topic 06). Extend the assay or report `d` as
  unidentified.
* **High censoring** --- many seeds never germinated: dormancy or
  death is part of the answer; a cure-fraction model (sheet 03),
  not a final-percentage ANOVA.
* **Few units per cell** --- sandwich SEs are anticonservative;
  prefer unit bootstrap (sheet 04).
* **Zero germination in a cell** --- indices there are `NA` with a
  reason (sheet 02), never zeros.

## Definitions are not compliance

ISTA Rules ch. 5 / RAS ch. 4 define the technological event
(normal seedling, counts, tolerances). germinaFlow distinguishes
that from the botanical event (radicle protrusion) as declared by
the user, computes and quantifies uncertainty, and does **not**
issue official reports or promise conformity. See
`inst/references/` for the companion bibliography.
