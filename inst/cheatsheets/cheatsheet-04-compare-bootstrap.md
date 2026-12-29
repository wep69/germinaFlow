---
title: "germinaFlow cheatsheet 04 --- Contrasts and bootstrap contexts"
subtitle: "germinaFlow 0.5.0 (2026-12-14) --- `GF_compare()`, `GF_bootstrap()`"
date: "2026-12-14"
geometry: margin=1.4cm
colorlinks: true
header-includes: |
  \newcommand{\cheatsheetid}{04 --- compare-bootstrap}
---

## Contrasts on declared estimands

```r
cmp <- GF_compare(fit, estimands = c("d", "e"))
cmp <- GF_compare(idx, estimands = c("grp", "mgt"),
                  B = 499, seed = 2)
cmp$contrasts
```

* Correct scale per estimand: odds ratio for `d` (reference 1),
  ratio for `e`/times (reference 1), difference where natural
  (reference 0). The type is a column, not a guess.
* Multiplicity: `adjust = "holm"` (default), `"bonferroni"`,
  `"BH"`, `"none"`; family declared by `family_scope = "all"` or
  `"per_estimand"`. Raw and adjusted p both reported.
* `pairs = "all"` or a declared subset; excluded contrasts appear
  as `NA` rows **with the reason** (e.g. unidentified `d`).

## Letters via ScottKnottX::SK_estimands()

`letters = TRUE` computes Scott-Knott grouping letters
(Scott & Knott 1974) through the public estimands-plus-covariance
entry point `ScottKnottX::SK_estimands(theta, vcov, labels, scale,
direction)` (published dev 0.4.0.9001), checked at runtime.
Direction is declared: time estimands (`mgt`, `t25`/`T50`/`t75`)
give "a" to the fastest; capacity/other estimands give "a" to the
largest. If ScottKnottX is absent or too old, `$letters` is `NULL`,
`$letters_status` records exactly what is missing, and
`$letters_input` carries the ready `theta`/`vcov` per estimand
(cookbook topic 16). No letters are invented, and letters never
replace the intervals.

## Bootstrap contexts --- resample the right thing

```r
GF_bootstrap(idx, context = "units",
             B = 999, seed = 1)
GF_bootstrap(idx, context = "blocks",
             B = 999, seed = 1)
```

* `"units"` / `"blocks"` / `"strata"`: inferential contexts ---
  units within cells, whole blocks (pairing preserved), strata.
* `"seeds"` / `"permutation"` / `"parametric"`: **diagnostic or
  model-based only**; seeds/permutation ignore between-unit
  heterogeneity and are flagged non-inferential in table and plot
  (cookbook topic 19).
* Interval `method = "t"` (default, t-inflated): chosen after
  simulation showed **percentile undercoverage** at small unit
  counts. `"percentile"`, `"normal"`, `"bca"` available, labelled.
* Honest limitation: blocked (DBC) and factorial coverage stayed
  below nominal even with the t interval in simulation
  (**0.906 / 0.874** against 0.95) --- treat blocked intervals as
  approximate and say so.
* Always report `B.used`/`B.failed` and the seed; both are in the
  object and in `GF_table()`.
