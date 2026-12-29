---
title: "germinaFlow cheatsheet 08 --- The complete workflow"
subtitle: "germinaFlow 0.5.0 (2026-12-14) --- all 15 `GF_*` functions"
date: "2026-12-14"
geometry: margin=1.4cm
colorlinks: true
header-includes: |
  \newcommand{\cheatsheetid}{08 --- workflow}
---

## The pipeline, in order

```r
library(germinaFlow)
gf   <- GF_data(dat,
          design = ~ block + lot * treatment)
GF_preflight(gf)
idx  <- GF_indices(gf, B = 999, seed = 1)
fit  <- GF_tte(gf, B = 499, seed = 1)
GF_tte_diag(gf)
cmp  <- GF_compare(fit, estimands = c("d", "e"))
boot <- GF_bootstrap(idx, context = "blocks",
             B = 999, seed = 1)
GF_table(cmp); GF_plot(cmp)
GF_save_plot(GF_plot(fit), "tte.png", dpi = 600)
```

Environment-gradient assays replace `GF_tte()` with
`GF_hydrothermal()` (sheet 05); seedling lengths join through
`GF_vigor()` (sheet 06); the *next* assay is planned with
`GF_power()` (sheet 06). `GF_curve()` is descriptive only
(sheet 03).

## Decision rules that keep you honest

1. **Declare once** (design, unit, denominator, counts form) and
   let it travel --- sheet 01.
2. **Pre-flight first**: no plateau => `d` unidentified; high
   censoring => cure-fraction model, not final-% ANOVA.
3. **Indices describe, TTE infers**; name which T50 you report.
4. **Resample units or whole blocks**, never seeds, for inference;
   percentile intervals undercover at small unit counts (t-inflated
   default); blocked/factorial coverage 0.906/0.874 vs 0.95 in
   simulation --- approximate, and say so.
5. **Letters via `ScottKnottX::SK_estimands()`** (published dev
   0.4.0.9001, declared direction: "a" = fastest for time
   estimands, largest otherwise); always report contrasts with
   adjusted p-values and intervals alongside.
6. **Every figure ships with its table and alt text**
   (`GF_table()`, `.alt.txt` sidecar).

## Reproducibility checklist

Record: package version, design declaration, denominator,
`B`/`B.used`/`B.failed`, seed, interval method, adjustment and
family scope, distribution and `params_by`, bounds for
hydrothermal fits, and the pre-flight recommendation. All of
these are stored in the objects and printed by `GF_table()` ---
copy them into the methods section instead of paraphrasing.

## Where things live

`inst/cheatsheets/` (these sheets, .md + .pdf),
`inst/cookbook/` (28 executed topics, `evidence.json`),
`inst/references/` (reference companion, 21 verified DOIs,
7 references without a located DOI). Every number on these
sheets is an executed value from the cookbook or the phase
reports; no value was invented.
