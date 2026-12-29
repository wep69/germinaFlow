---
title: "germinaFlow cheatsheet 03 --- Time-to-event with a never-germinating fraction"
subtitle: "germinaFlow 0.5.0 (2026-12-14) --- `GF_tte()`, `GF_curve()`, `GF_tte_diag()`"
date: "2026-12-14"
geometry: margin=1.4cm
colorlinks: true
header-includes: |
  \newcommand{\cheatsheetid}{03 --- tte}
---

## The model

Interval-censored time-to-event with a cure fraction
(Onofri et al. 2010, 2022; Farewell 1982), orchestrating the
validated `drcte` engine (Suggests; graceful degradation if
absent). For the log-logistic form

$$F(t) = d\,/\,(1 + \exp\{-b[\log t - \log e]\})$$

* `d` --- germinable fraction (capacity; dormancy/death is `1-d`);
* `e` --- median germination time **of the germinable fraction**
  (model T50, distinct from interpolated T50, sheet 02);
* `b` --- slope at inflection (uniformity/synchrony).
  Derived: T10/T25/T50/T75/T90 (quantiles of the germinable fraction), `P(t)` germinated by time `t` (`P(t_end)` is germination by the last day, not capacity).

```r
fit <- GF_tte(gf, B = 499, seed = 1)
fit <- GF_tte(gf, dist = "lognormal",
              params_by = c("d", "e", "b"))
fit <- GF_tte(gf, select = "lrt")
GF_table(fit)   # estimands, intervals, method, flags
```

## Frozen example (cookbook topic 11, executed)

Truth A: `d = 0.60`, median 4; B: `d = 0.85`, median 6
(8 dishes x 50 seeds, 14 days, `B = 99`). Fitted: A `d` 0.594
[0.571, 0.617], `e` 3.96 [3.78, 4.07]; B `d` 0.862 [0.831, 0.894],
`e` 6.14 [5.95, 6.30]. Intervals cover the truth; `b` shared by
design (`params_by = c("d", "e")` default).

## Identifiability and blocks

* No plateau (sheet 01) => `d` flagged **unidentified**; contrasts
  on it are guarded (`allow_unidentified_d` in `GF_compare()`).
* `block_effect`: `"auto"` (default), `"fixed_e"`, `"fixed_d_e"`,
  `"stratify"`, `"none"` --- declared, recorded, never silent.
* `removals`: `"censor"` (default), `"nongerminated"`, `"exclude"`
  for seeds removed during the assay.
* Sandwich SEs only where verified clean (saturated cell model);
  otherwise bootstrap SEs, with the reason printed.

## Descriptive curve and independent diagnostic

* `GF_curve(gf)` --- four-parameter Hill curve on cumulative
  germination (El-Kassaby et al. 2008). **Descriptive only**: it
  ignores interval censoring; the caveat travels with the object
  and plot caption.
* `GF_tte_diag(gf)` --- Turnbull nonparametric estimate
  (Turnbull 1976) + no-cure AFT via `survival`: an independent
  route to check the cure-fraction fit, especially when the
  plateau is doubtful.
