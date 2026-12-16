---
title: "germinaFlow cheatsheet 07 --- Graphics, tables and accessibility"
subtitle: "germinaFlow 0.5.0 (2026-12-14) --- `GF_plot()`, `GF_table()`, `GF_plot_alt_text()`, `GF_save_plot()`"
date: "2026-12-14"
geometry: margin=1.4cm
colorlinks: true
header-includes: |
  \newcommand{\cheatsheetid}{07 --- plots-tables}
---

## One table behind every figure

```r
GF_table(x)
GF_table(cmp, what = "contrasts")
GF_table(vig, what = "joint")
GF_table(fit, estimands = c("d", "e"))
```

Unified long format per cell/estimand: `source, cell, estimand,
estimate, ci_lower, ci_upper, conf.level, ci_method, n_units,
flag`, plus source-specific columns. Numbers are **copied from
the objects**, never recomputed by another method; attributes
`notes` and `column_definitions` document every column. Flags
name unidentified `d`, parameters on bounds, undefined indices,
degenerate intervals, non-inferential bootstrap contexts and
excluded contrasts. This table is the accessible textual version
of every figure --- when a figure is dense, the table is
authoritative.

## Figures are editable ggplot2 objects

```r
p <- GF_plot(gf)
p <- GF_plot(idx)
p <- GF_plot(fit)
p <- GF_plot(cmp)
p <- GF_plot(hydro)
p <- GF_plot(vig); p <- GF_plot(pow)
p + ggplot2::labs(title = "My title")
```

* Bands are **between units**, clipped to [0, 1] where relevant;
  contrast forests use log axis + reference **1** for ratios/OR
  and reference **0** for differences, faceted by estimand.
* Okabe-Ito colourblind-safe palette with colour + line-type +
  shape redundancy; > 8 series generates spaced hues **with a
  warning**, never silent colour reuse.
* Undefined estimands appear as an annotated row
  ("undefined (see GF_table())"), never omitted.

## Alt text and saving

```r
GF_plot_alt_text(p)
GF_save_plot(p, "fig1.png", dpi = 600)
GF_save_plot(p, "fig1.pdf")
```

Alt text carries values per cell/estimand, axis/band/reference
meaning and relevant flags; a plain ggplot returns `NULL` ---
no invented text. `GF_save_plot()` warns if the figure has no
package alt text. Dense cases (> 8 cells, many contrasts or
correlations) need a taller figure or an estimand filter; no
label is dropped silently.
