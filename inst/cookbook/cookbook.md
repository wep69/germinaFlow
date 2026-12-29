# germinaFlow Example Cookbook

Practical topics for germinaFlow 0.5.0. Every example is
self-contained (simulated data, fixed seed, small `B`/`NREP`
for speed — increase them for reporting), was **executed** in
R 4.6.2 against the installed 0.5.0 tarball, and its captured
output is shown below (trimmed to 40 lines; full output in
`output/`, code in `ex/`, evidence in `evidence.json`).
No value was invented: every output block is the captured
output of the code above it.

Declared limitations that appear in the topics: grouping
letters awaited a public `SK_estimands()` in ScottKnottX when
this cookbook was executed against 0.5.0 (topic 16; since
germinaFlow 0.7.0 / ScottKnottX dev 0.4.0.9001 they are computed
via `ScottKnottX::SK_estimands()` with declared direction); percentile intervals undercover at small numbers
of units, hence the `t`-inflated default (topic 17); blocked
and factorial coverage stayed below nominal in simulation
(0.906 / 0.874 against 0.95, topic 18).

## 01. Declare a completely randomized assay (partial counts)

`GF_data()` declares the design, the experimental unit and the denominator once; every later function carries that declaration. Counts are partial (new germinations per inspection interval) by default, and the canonical structure adds the final right-censored row at `Inf` for seeds that never germinated.

Code: `ex/01-crd-data.R` — executed: **pass** (3.44 s, exit 0).

```r
library(germinaFlow)
sim <- function(seed = 1, d = c(A = 0.60, B = 0.85), med = c(A = 4, B = 6),
                units = 6, seeds = 25, days = 14) {
  set.seed(seed)
  do.call(rbind, lapply(names(d), function(tr)
    do.call(rbind, lapply(1:units, function(u) {
      g <- rbinom(1, seeds, d[[tr]])
      tt <- ceiling(rlnorm(g, log(med[[tr]]), 0.35))
      data.frame(unit_id = paste(tr, u, sep = "-"), treatment = tr,
                 time = 1:days,
                 count = tabulate(tt[tt <= days], nbins = days),
                 n_seeds = seeds)
    }))))
}
gf <- GF_data(sim(), design = ~ treatment)
gf
head(gf$intervals[gf$intervals$t_end == Inf, ])
```

Captured output:

```
germinaFlow data (declared design)
  design:      CRD (completely randomized design)
  treatment:   treatment
  units:       12 experimental units in 2 design cell(s)
  inspections: 14 time(s), last at 14
  denominator: sown (seeds sown); input counts: partial
  germinated:  203 of 300 (67.7%); removed: 0; right-censored (t_end = Inf): 97
   unit_id t_start t_end count removed treatment
15     A-1      14   Inf     8       0         A
30     A-2      14   Inf    11       0         A
45     A-3      14   Inf    11       0         A
60     A-4      14   Inf    13       0         A
75     A-5      14   Inf    10       0         A
90     A-6      14   Inf    13       0         A
```

## 02. Cumulative counts are converted, never silently reinterpreted

Many bench sheets record cumulative germination. Declare `counts = "cumulative"` and the package converts to partial interval counts, checking monotonicity instead of guessing.

Code: `ex/02-cumulative.R` — executed: **pass** (5.22 s, exit 0).

```r
library(germinaFlow)
sim <- function(seed = 1, d = c(A = 0.60, B = 0.85), med = c(A = 4, B = 6),
                units = 6, seeds = 25, days = 14) {
  set.seed(seed)
  do.call(rbind, lapply(names(d), function(tr)
    do.call(rbind, lapply(1:units, function(u) {
      g <- rbinom(1, seeds, d[[tr]])
      tt <- ceiling(rlnorm(g, log(med[[tr]]), 0.35))
      data.frame(unit_id = paste(tr, u, sep = "-"), treatment = tr,
                 time = 1:days,
                 count = tabulate(tt[tt <= days], nbins = days),
                 n_seeds = seeds)
    }))))
}
dat <- sim()
dat$count <- ave(dat$count, dat$unit_id, FUN = cumsum)
gf <- GF_data(dat, design = ~ treatment, counts = "cumulative")
gf
GF_indices(gf, B = 99, seed = 1)$summary[, c("cell", "index", "mean")]
```

Captured output:

```
germinaFlow data (declared design)
  design:      CRD (completely randomized design)
  treatment:   treatment
  units:       12 experimental units in 2 design cell(s)
  inspections: 14 time(s), last at 14
  denominator: sown (seeds sown); input counts: cumulative
  germinated:  203 of 300 (67.7%); removed: 0; right-censored (t_end = Inf): 97
   cell              index       mean
1     A                grp 56.0000000
2     A                gsi  3.2261905
3     A             timson 41.1428571
4     A                mgt  4.7251867
5     A                mgr  0.2118582
6     A           var_time  2.0137766
7     A            sd_time  1.3754872
8     A            cv_time 29.0135406
9     A                cvg 21.1858223
10    A                t10  2.5958333
11    A                t50  4.0412698
12    A                t90  6.1075397
13    A         uniformity  3.5117063
14    A t50_of_denominator  5.4672619
15    A          synchrony  0.2018840
16    A        uncertainty  2.1624655
17    B                grp 79.3333333
18    B                gsi  3.2909590
19    B             timson 47.9047619
20    B                mgt  6.5230222
21    B                mgr  0.1543626
22    B           var_time  3.9381434
23    B            sd_time  1.9292211
24    B            cv_time 29.3884185
25    B                cvg 15.4362647
26    B                t10  3.9830556
27    B                t50  5.5943732
28    B                t90  9.0583333
29    B         uniformity  5.0752778
30    B t50_of_denominator  6.4186966
31    B          synchrony  0.1919533
32    B        uncertainty  2.4239267
```

## 03. Viable-seed denominator (tetrazolium-adjusted)

When viability is assessed (e.g. tetrazolium), declare the viable count and `denominator = "viable"` so germinability is relative to viable seeds, not seeds sown. The choice is recorded in the object and in every table.

Code: `ex/03-viable.R` — executed: **pass** (3.36 s, exit 0).

```r
library(germinaFlow)
sim <- function(seed = 1, d = c(A = 0.60, B = 0.85), med = c(A = 4, B = 6),
                units = 6, seeds = 25, days = 14) {
  set.seed(seed)
  do.call(rbind, lapply(names(d), function(tr)
    do.call(rbind, lapply(1:units, function(u) {
      g <- rbinom(1, seeds, d[[tr]])
      tt <- ceiling(rlnorm(g, log(med[[tr]]), 0.35))
      data.frame(unit_id = paste(tr, u, sep = "-"), treatment = tr,
                 time = 1:days,
                 count = tabulate(tt[tt <= days], nbins = days),
                 n_seeds = seeds)
    }))))
}
dat <- sim()
dat$n_viable <- 23
gf <- GF_data(dat, design = ~ treatment, viable = "n_viable",
              denominator = "viable")
GF_indices(gf, B = 99, seed = 1)$summary[
  GF_indices(gf, B = 99, seed = 1)$summary$index == "grp", ]
```

Captured output:

```
   treatment cell index     mean       sd n_units n_defined ci_lower ci_upper
1          A    A   grp 60.86957  8.24942       6         6 53.94928 66.34058
17         B    B   grp 86.23188 10.07220       6         6 78.98551 92.75362
   conf.level    method  B B.used B.failed seed
1        0.95 bootstrap 99     99        0    1
17       0.95 bootstrap 99     99        0    1
```

## 04. Randomized blocks and factorial designs

Blocks and factorial structure go in the design formula (`~ block + lot * treatment`). The block is part of the design, so bootstrap contexts and comparisons respect the pairing instead of treating rolls as independent.

Code: `ex/04-rcb-factorial.R` — executed: **pass** (3.29 s, exit 0).

```r
library(germinaFlow)
set.seed(7)
agro <- do.call(rbind, lapply(1:5, function(b)
  do.call(rbind, lapply(c("lotA", "lotB"), function(lot)
    do.call(rbind, lapply(c("untreated", "primed"), function(tr) {
      d <- if (lot == "lotA") 0.92 else 0.78
      if (tr == "primed") d <- min(0.99, d + 0.05)
      g <- rbinom(1, 50, d)
      tt <- ceiling(rlnorm(g, log(if (tr == "primed") 3 else 4.5), 0.35))
      data.frame(unit_id = paste(b, lot, tr, sep = "-"), block = b,
                 lot = lot, treatment = tr, time = 1:10,
                 count = tabulate(tt[tt <= 10], nbins = 10), n_seeds = 50)
    }))))))
gf <- GF_data(agro, design = ~ block + lot * treatment)
gf
GF_preflight(gf)
```

Captured output:

```
germinaFlow data (declared design)
  design:      factorial RCBD (factorial in randomized complete blocks)
  treatment:   lot x treatment
  block:       block
  units:       20 experimental units in 4 design cell(s)
  inspections: 10 time(s), last at 10
  denominator: sown (seeds sown); input counts: partial
  germinated:  845 of 1000 (84.5%); removed: 0; right-censored (t_end = Inf): 155
germinaFlow pre-flight
  20 units in 4 cell(s) (min 5/cell); last inspection t = 10; denominator: sown
  mean final germinated 84.5%; mean right-censored 15.5%; plateau: NO (55% of units)
  flags:
    [warning] no_final_plateau (assay): Only 55% of units have zero new germinations in the last 2 inspection(s) and 5 seed(s) germinated at the last inspection (t = 10): the germinable fraction d is confounded with speed.
    [info] zero_at_first_inspection (unit): 20 unit(s) had 0% germination at the first inspection.
    [info] few_units_sandwich (cell): Smallest design cell has 5 unit(s) (< 10): cluster-robust sandwich standard errors are anticonservative with so few clusters; prefer unit bootstrap.
  recommendation: time_to_event -- Plateau absent and mean censoring 15.5%: final percentage confounds the germinable fraction with speed; use an interval-censored time-to-event model with a never-germinating fraction (later phase), with indices as description only. 
```

## 05. Pre-flight: censoring, plateau and replication before modelling

`GF_preflight()` reports, per design cell, the final germinated fraction, whether a plateau was reached, and whether the never-germinating fraction is identifiable — before any model is fitted.

Code: `ex/05-preflight.R` — executed: **pass** (2.44 s, exit 0).

```r
library(germinaFlow)
sim <- function(seed = 1, d = c(A = 0.60, B = 0.85), med = c(A = 4, B = 6),
                units = 6, seeds = 25, days = 14) {
  set.seed(seed)
  do.call(rbind, lapply(names(d), function(tr)
    do.call(rbind, lapply(1:units, function(u) {
      g <- rbinom(1, seeds, d[[tr]])
      tt <- ceiling(rlnorm(g, log(med[[tr]]), 0.35))
      data.frame(unit_id = paste(tr, u, sep = "-"), treatment = tr,
                 time = 1:days,
                 count = tabulate(tt[tt <= days], nbins = days),
                 n_seeds = seeds)
    }))))
}
gf <- GF_data(sim(), design = ~ treatment)
GF_preflight(gf)
```

Captured output:

```
germinaFlow pre-flight
  12 units in 2 cell(s) (min 6/cell); last inspection t = 14; denominator: sown
  mean final germinated 67.7%; mean right-censored 32.3%; plateau: yes (92% of units)
  flags:
    [info] zero_at_first_inspection (unit): 12 unit(s) had 0% germination at the first inspection.
    [info] few_units_sandwich (cell): Smallest design cell has 6 unit(s) (< 10): cluster-robust sandwich standard errors are anticonservative with so few clusters; prefer unit bootstrap.
    [warning] high_censoring (assay): Mean right-censored fraction is 32.3% of the denominator at t = 14.
  recommendation: time_to_event -- Plateau present and mean censoring 32.3%: final percentage confounds the germinable fraction with speed; use an interval-censored time-to-event model with a never-germinating fraction (later phase), with indices as description only. 
```

## 06. A short assay cannot identify the germinable fraction

Ending the assay while germination is still rising confounds capacity (`d`) with speed. The pre-flight says so explicitly; treat `d` from such an assay as unidentified, not as a precise estimate.

Code: `ex/06-preflight-short.R` — executed: **pass** (3.37 s, exit 0).

```r
library(germinaFlow)
sim <- function(seed = 1, d = c(A = 0.60, B = 0.85), med = c(A = 4, B = 6),
                units = 6, seeds = 25, days = 14) {
  set.seed(seed)
  do.call(rbind, lapply(names(d), function(tr)
    do.call(rbind, lapply(1:units, function(u) {
      g <- rbinom(1, seeds, d[[tr]])
      tt <- ceiling(rlnorm(g, log(med[[tr]]), 0.35))
      data.frame(unit_id = paste(tr, u, sep = "-"), treatment = tr,
                 time = 1:days,
                 count = tabulate(tt[tt <= days], nbins = days),
                 n_seeds = seeds)
    }))))
}
gf <- GF_data(sim(days = 4), design = ~ treatment)
GF_preflight(gf)
```

Captured output:

```
germinaFlow pre-flight
  12 units in 2 cell(s) (min 6/cell); last inspection t = 4; denominator: sown
  mean final germinated 17.7%; mean right-censored 82.3%; plateau: NO (8% of units)
  flags:
    [warning] no_final_plateau (assay): Only 8% of units have zero new germinations in the last 2 inspection(s) and 37 seed(s) germinated at the last inspection (t = 4): the germinable fraction d is confounded with speed.
    [info] zero_at_first_inspection (unit): 12 unit(s) had 0% germination at the first inspection.
    [warning] no_germination_ever (unit): 1 unit(s) never germinated: time-based indices are undefined (NA) for them.
    [info] few_units_sandwich (cell): Smallest design cell has 6 unit(s) (< 10): cluster-robust sandwich standard errors are anticonservative with so few clusters; prefer unit bootstrap.
    [warning] high_censoring (assay): Mean right-censored fraction is 82.3% of the denominator at t = 4.
  recommendation: time_to_event -- Plateau absent and mean censoring 82.3%: final percentage confounds the germinable fraction with speed; use an interval-censored time-to-event model with a never-germinating fraction (later phase), with indices as description only. 
```

## 07. Classical indices with between-unit intervals

`GF_indices()` computes the classical indices (germinability, Maguire speed, Timson, mean germination time/rate, T10/T50/T90, uniformity, synchrony, uncertainty) per experimental unit, with confidence intervals from resampling units — never seeds within a unit. Small `B` here for speed; use `B >= 999` for reporting.

Code: `ex/07-indices.R` — executed: **pass** (4.97 s, exit 0).

```r
library(germinaFlow)
sim <- function(seed = 1, d = c(A = 0.60, B = 0.85), med = c(A = 4, B = 6),
                units = 6, seeds = 25, days = 14) {
  set.seed(seed)
  do.call(rbind, lapply(names(d), function(tr)
    do.call(rbind, lapply(1:units, function(u) {
      g <- rbinom(1, seeds, d[[tr]])
      tt <- ceiling(rlnorm(g, log(med[[tr]]), 0.35))
      data.frame(unit_id = paste(tr, u, sep = "-"), treatment = tr,
                 time = 1:days,
                 count = tabulate(tt[tt <= days], nbins = days),
                 n_seeds = seeds)
    }))))
}
gf <- GF_data(sim(), design = ~ treatment)
idx <- GF_indices(gf, B = 199, seed = 1)
idx$summary[idx$summary$index %in% c("grp", "mgt", "t50"),
            c("cell", "index", "mean", "ci_lower", "ci_upper", "method")]
```

Captured output:

```
   cell index      mean  ci_lower  ci_upper    method
1     A   grp 56.000000 50.000000 61.333333 bootstrap
4     A   mgt  4.725187  4.600753  4.869363 bootstrap
11    A   t50  4.041270  3.815278  4.233651 bootstrap
17    B   grp 79.333333 72.633333 85.333333 bootstrap
20    B   mgt  6.523022  6.118856  6.935438 bootstrap
27    B   t50  5.594373  5.142286  6.073565 bootstrap
```

## 08. Undefined indices are NA with a reason, never disguised zeros

A cell with no germination has no mean germination time. The package reports `NA` with a recorded reason instead of a zero that would poison downstream means.

Code: `ex/08-indices-undefined.R` — executed: **pass** (5.45 s, exit 0).

```r
library(germinaFlow)
sim <- function(seed = 1, d = c(A = 0.60, B = 0.85), med = c(A = 4, B = 6),
                units = 6, seeds = 25, days = 14) {
  set.seed(seed)
  do.call(rbind, lapply(names(d), function(tr)
    do.call(rbind, lapply(1:units, function(u) {
      g <- rbinom(1, seeds, d[[tr]])
      tt <- ceiling(rlnorm(g, log(med[[tr]]), 0.35))
      data.frame(unit_id = paste(tr, u, sep = "-"), treatment = tr,
                 time = 1:days,
                 count = tabulate(tt[tt <= days], nbins = days),
                 n_seeds = seeds)
    }))))
}
gf <- GF_data(sim(d = c(A = 0.60, B = 0.0)), design = ~ treatment)
idx <- GF_indices(gf, B = 99, seed = 1)
idx$summary[idx$summary$cell == "B",
            c("cell", "index", "mean", "n_defined")]
idx$undefined
```

Captured output:

```
   cell              index mean n_defined
17    B                grp    0         6
18    B                gsi    0         6
19    B             timson    0         6
20    B                mgt   NA         0
21    B                mgr   NA         0
22    B           var_time   NA         0
23    B            sd_time   NA         0
24    B            cv_time   NA         0
25    B                cvg   NA         0
26    B                t10   NA         0
27    B                t50   NA         0
28    B                t90   NA         0
29    B         uniformity   NA         0
30    B t50_of_denominator   NA         0
31    B          synchrony   NA         0
32    B        uncertainty   NA         0
   unit_id              index                                           reason
1      A-4 t50_of_denominator final germinability below 50% of the denominator
2      A-6 t50_of_denominator final germinability below 50% of the denominator
3      B-1                mgt                      no germination in this unit
4      B-1                mgr                      no germination in this unit
5      B-1           var_time                      no germination in this unit
6      B-1            sd_time                      no germination in this unit
7      B-1            cv_time                      no germination in this unit
8      B-1                cvg                      no germination in this unit
9      B-1                t10                      no germination in this unit
10     B-1                t50                      no germination in this unit
11     B-1                t90                      no germination in this unit
12     B-1         uniformity                      no germination in this unit
13     B-1 t50_of_denominator                      no germination in this unit
14     B-1          synchrony                      no germination in this unit
15     B-1        uncertainty                      no germination in this unit
16     B-2                mgt                      no germination in this unit
17     B-2                mgr                      no germination in this unit
18     B-2           var_time                      no germination in this unit
19     B-2            sd_time                      no germination in this unit
20     B-2            cv_time                      no germination in this unit
21     B-2                cvg                      no germination in this unit
22     B-2                t10                      no germination in this unit
[... 58 more lines in output/08-indices-undefined.out.txt]
```

## 09. T50 of what? Declaring the quantile basis

Interpolated T10/T50/T90 can be relative to the final germinated count or to the denominator. The basis changes the number when germinability is below 100%, so it is an explicit argument, recorded in the output.

Code: `ex/09-quantile-basis.R` — executed: **pass** (5.19 s, exit 0).

```r
library(germinaFlow)
sim <- function(seed = 1, d = c(A = 0.60, B = 0.85), med = c(A = 4, B = 6),
                units = 6, seeds = 25, days = 14) {
  set.seed(seed)
  do.call(rbind, lapply(names(d), function(tr)
    do.call(rbind, lapply(1:units, function(u) {
      g <- rbinom(1, seeds, d[[tr]])
      tt <- ceiling(rlnorm(g, log(med[[tr]]), 0.35))
      data.frame(unit_id = paste(tr, u, sep = "-"), treatment = tr,
                 time = 1:days,
                 count = tabulate(tt[tt <= days], nbins = days),
                 n_seeds = seeds)
    }))))
}
gf <- GF_data(sim(), design = ~ treatment)
a <- GF_indices(gf, B = 99, seed = 1,
                quantile_basis = "final_germinated")$summary
b <- GF_indices(gf, B = 99, seed = 1,
                quantile_basis = "denominator")$summary
rbind(final = a[a$index == "t50", c("cell", "mean")],
      denom = b[b$index == "t50", c("cell", "mean")])
```

Captured output:

```
         cell     mean
final.11    A 4.041270
final.27    B 5.594373
denom.11    A 5.467262
denom.27    B 6.418697
```

## 10. The descriptive Hill curve — and its censoring caveat

`GF_curve()` fits the four-parameter Hill curve to cumulative germination as a descriptive summary. It ignores interval censoring and the never-germinating fraction as a mixture component; the caveat travels with the object and its plot caption. For inference use `GF_tte()`.

Code: `ex/10-curve-hill.R` — executed: **pass** (3.14 s, exit 0).

```r
library(germinaFlow)
sim <- function(seed = 1, d = c(A = 0.60, B = 0.85), med = c(A = 4, B = 6),
                units = 6, seeds = 25, days = 14) {
  set.seed(seed)
  do.call(rbind, lapply(names(d), function(tr)
    do.call(rbind, lapply(1:units, function(u) {
      g <- rbinom(1, seeds, d[[tr]])
      tt <- ceiling(rlnorm(g, log(med[[tr]]), 0.35))
      data.frame(unit_id = paste(tr, u, sep = "-"), treatment = tr,
                 time = 1:days,
                 count = tabulate(tt[tt <= days], nbins = days),
                 n_seeds = seeds)
    }))))
}
gf <- GF_data(sim(), design = ~ treatment)
GF_curve(gf)
```

Captured output:

```
germinaFlow descriptive Hill curve (least squares on cumulative  proportions)
 cell c         d        b        e     P_end          rss converged d_lower
    A 0 0.5627481 5.323004 4.015415 0.5620194 0.0001289823      TRUE      NA
    B 0 0.7922917 5.266796 5.661153 0.7856207 0.0050901342      TRUE      NA
 d_upper e_lower e_upper
      NA      NA      NA
      NA      NA      NA
  CAVEAT: GF_curve() is descriptive only: least squares on cumulative totals ignores interval censoring and the never-germinating fraction, cumulative points are not independent, and the asymptote d is not an identified germinable fraction. Use GF_tte() for inference. 

[stderr]
Warning message:
GF_curve() is descriptive only: least squares on cumulative totals ignores interval censoring and the never-germinating fraction, cumulative points are not independent, and the asymptote d is not an identified germinable fraction. Use GF_tte() for inference. 
```

## 11. Time-to-event model with a never-germinating fraction

`GF_tte()` fits an interval-censored time-to-event model (log-logistic by default) with germinable fraction `d`, median `e` of the germinable fraction and slope `b`, orchestrating the validated `drcte` engine. Intervals come from resampling experimental units. Truth here: A `d = 0.60`, median 4; B `d = 0.85`, median 6.

Code: `ex/11-tte-basic.R` — executed: **pass** (16.99 s, exit 0).

```r
library(germinaFlow)
sim <- function(seed = 1, d = c(A = 0.60, B = 0.85), med = c(A = 4, B = 6),
                units = 6, seeds = 25, days = 14) {
  set.seed(seed)
  do.call(rbind, lapply(names(d), function(tr)
    do.call(rbind, lapply(1:units, function(u) {
      g <- rbinom(1, seeds, d[[tr]])
      tt <- ceiling(rlnorm(g, log(med[[tr]]), 0.35))
      data.frame(unit_id = paste(tr, u, sep = "-"), treatment = tr,
                 time = 1:days,
                 count = tabulate(tt[tt <= days], nbins = days),
                 n_seeds = seeds)
    }))))
}
gf <- GF_data(sim(units = 8, seeds = 50), design = ~ treatment)
fit <- GF_tte(gf, B = 99, seed = 1)
fit
GF_table(fit)[, c("cell", "estimand", "estimate", "ci_lower",
                  "ci_upper", "ci_method")]
```

Captured output:

```
germinaFlow time-to-event fit (loglogistic; denominator: sown; block: none; removals: censor)
  parameters by cell: d+e  
 cell profile estimand  estimate  ci_lower  ci_upper    se_boot se_sandwich
    A       1        d 0.5936797 0.5712419 0.6173755 0.01257073          NA
    A       1        e 3.9554483 3.7818269 4.0722730 0.07902195          NA
    A       1        b 4.9201725 4.6313727 5.2780532 0.17136312          NA
    A       1      T50 3.9554483 3.7818269 4.0722730 0.07902195          NA
    A       1    P(14) 0.5924998 0.5699904 0.6163750 0.01267404          NA
    B       2        d 0.8621402 0.8312639 0.8937483 0.01664131          NA
    B       2        e 6.1361878 5.9537647 6.2977275 0.09375923          NA
    B       2        b 4.9201725 4.6313727 5.2780532 0.17136312          NA
    B       2      T50 6.1361878 5.9537647 6.2977275 0.09375923          NA
    B       2    P(14) 0.8474986 0.8175014 0.8813730 0.01649363          NA
 identified
       TRUE
         NA
         NA
         NA
         NA
       TRUE
         NA
         NA
         NA
         NA
  bootstrap: context units, B = 99, B.used = 99, B.failed = 0, seed = 1
  sandwich: not available: cluster-robust sandwich from the engine is verified clean only for the saturated cell model (b, d, e by cell); with restricted pmodels it returns absurd SEs or fails, so bootstrap SEs are reported instead 
  Full estimands (T10/T90, P(t)) in $estimands; engine fit in $fit.
   cell estimand  estimate  ci_lower  ci_upper
1     A        d 0.5936797 0.5712419 0.6173755
2     A        e 3.9554483 3.7818269 4.0722730
3     A        b 4.9201725 4.6313727 5.2780532
4     A      T10 2.5307590 2.3744353 2.6416792
5     A      T50 3.9554483 3.7818269 4.0722730
6     A      T90 6.1821657 5.9251332 6.4534205
7     A    P(14) 0.5924998 0.5699904 0.6163750
8     B        d 0.8621402 0.8312639 0.8937483
9     B        e 6.1361878 5.9537647 6.2977275
10    B        b 4.9201725 4.6313727 5.2780532
11    B      T10 3.9260309 3.7443394 4.1513953
12    B      T50 6.1361878 5.9537647 6.2977275
[... 17 more lines in output/11-tte-basic.out.txt]
```

## 12. Choosing the distribution and which parameters vary by cell

`dist` selects log-logistic, log-normal or Weibull; `params_by` declares which parameters get a separate value per design cell; `select = "lrt"` compares nested parameter structures by likelihood-ratio tests.

Code: `ex/12-tte-dist.R` — executed: **pass** (9.99 s, exit 0).

```r
library(germinaFlow)
sim <- function(seed = 1, d = c(A = 0.60, B = 0.85), med = c(A = 4, B = 6),
                units = 6, seeds = 25, days = 14) {
  set.seed(seed)
  do.call(rbind, lapply(names(d), function(tr)
    do.call(rbind, lapply(1:units, function(u) {
      g <- rbinom(1, seeds, d[[tr]])
      tt <- ceiling(rlnorm(g, log(med[[tr]]), 0.35))
      data.frame(unit_id = paste(tr, u, sep = "-"), treatment = tr,
                 time = 1:days,
                 count = tabulate(tt[tt <= days], nbins = days),
                 n_seeds = seeds)
    }))))
}
gf <- GF_data(sim(units = 8, seeds = 50), design = ~ treatment)
fit <- GF_tte(gf, dist = "lognormal", params_by = c("d", "e", "b"),
              B = 49, seed = 2)
GF_table(fit)[, c("cell", "estimand", "estimate", "ci_lower",
                  "ci_upper")]
```

Captured output:

```
   cell estimand  estimate  ci_lower  ci_upper
1     A        d 0.5925374 0.5711031 0.6170094
2     A        e 3.9964983 3.8962523 4.1325060
3     A        b 3.0404560 2.7827415 3.2732053
4     A      T10 2.6219511 2.4664449 2.7791516
5     A      T50 3.9964983 3.8962523 4.1325060
6     A      T90 6.0916460 5.8951403 6.3948304
7     A    P(14) 0.5924965 0.5710088 0.6169955
8     B        d 0.8568093 0.8296161 0.8856369
9     B        e 6.1197680 5.9551845 6.2612590
10    B        b 2.7730848 2.5381879 3.0857623
11    B      T10 3.8550534 3.6160859 4.1194411
12    B      T50 6.1197680 5.9551845 6.2612590
13    B      T90 9.7149266 9.4532421 9.9569954
14    B    P(14) 0.8474943 0.8204984 0.8764971
```

## 13. Independent diagnostic: Turnbull and no-cure AFT

`GF_tte_diag()` checks the cure-fraction model against a nonparametric Turnbull estimate and a no-cure AFT fit via `survival` — an independent route to the same data, useful when the plateau is doubtful.

Code: `ex/13-tte-diag.R` — executed: **pass** (2.42 s, exit 0).

```r
library(germinaFlow)
sim <- function(seed = 1, d = c(A = 0.60, B = 0.85), med = c(A = 4, B = 6),
                units = 6, seeds = 25, days = 14) {
  set.seed(seed)
  do.call(rbind, lapply(names(d), function(tr)
    do.call(rbind, lapply(1:units, function(u) {
      g <- rbinom(1, seeds, d[[tr]])
      tt <- ceiling(rlnorm(g, log(med[[tr]]), 0.35))
      data.frame(unit_id = paste(tr, u, sep = "-"), treatment = tr,
                 time = 1:days,
                 count = tabulate(tt[tt <= days], nbins = days),
                 n_seeds = seeds)
    }))))
}
gf <- GF_data(sim(units = 8, seeds = 50), design = ~ treatment)
GF_tte_diag(gf)
```

Captured output:

```
germinaFlow time-to-event diagnostic (Turnbull NPMLE + no-cure AFT, lognormal )
 cell n_units final_frac turnbull_F_end turnbull_median aft_median aft_scale
    A       8     0.5925         0.5925             5.5   8.823645 1.0603322
    B       8     0.8475         0.8475             6.5   7.131176 0.5122115
 aft_P_end
 0.6683481
 0.9060803
  CAVEAT: AFT has no never-germinating fraction: its curve tends to 1, so with a real cure fraction it inflates median/scale and cannot estimate d. Turnbull is model-free but pools units within cell. Diagnostic only; see GF_tte() for inference. 
```

## 14. Contrasts on d and e: odds ratios and median ratios

`GF_compare()` forms pairwise contrasts on declared estimands with the correct scale: odds ratio (reference 1) for `d`, ratio (reference 1) for `e`, difference (reference 0) where that is the natural scale. Multiplicity adjustment is declared (`adjust`, `family_scope`).

Code: `ex/14-compare-tte.R` — executed: **pass** (19.72 s, exit 0).

```r
library(germinaFlow)
sim <- function(seed = 1, d = c(A = 0.60, B = 0.85), med = c(A = 4, B = 6),
                units = 6, seeds = 25, days = 14) {
  set.seed(seed)
  do.call(rbind, lapply(names(d), function(tr)
    do.call(rbind, lapply(1:units, function(u) {
      g <- rbinom(1, seeds, d[[tr]])
      tt <- ceiling(rlnorm(g, log(med[[tr]]), 0.35))
      data.frame(unit_id = paste(tr, u, sep = "-"), treatment = tr,
                 time = 1:days,
                 count = tabulate(tt[tt <= days], nbins = days),
                 n_seeds = seeds)
    }))))
}
gf <- GF_data(sim(units = 8, seeds = 50), design = ~ treatment)
fit <- GF_tte(gf, B = 99, seed = 1)
GF_compare(fit, estimands = c("d", "e"))$contrasts
```

Captured output:

```
  estimand reference comparator contrast estimate_reference estimate_comparator
1        d         A          B   B vs A          0.5936797           0.8621402
2        e         A          B   B vs A          3.9554483           6.1361878
  scale primary_type  primary primary_ci_lower primary_ci_upper difference
1 logit   odds_ratio 4.280128         2.911120         6.292935  0.2684605
2   log        ratio 1.551325         1.463028         1.644952  2.1807395
  difference_ci_lower difference_ci_upper ci_level
1           0.2148047           0.3221164     0.95
2           1.8966481           2.4648309     0.95
                                   ci_type df p_value p_adjusted adjust
1 nominal per-contrast t interval (df = 7)  7    0.02       0.04   holm
2 nominal per-contrast t interval (df = 7)  7    0.02       0.04   holm
  family_scope family_size B.used                                 source
1          all           2     99 GF_tte stored bootstrap, context=units
2          all           2     99 GF_tte stored bootstrap, context=units
  context d_identified_reference d_identified_comparator n_clipped
1   units                   TRUE                    TRUE         0
2   units                     NA                      NA         0
  guard_reference guard_comparator
1         0.00125          0.00125
2         0.00125          0.00125
```

## 15. Comparing classical indices in a blocked factorial

The same contrast machinery works on `GF_indices()` objects; with blocks in the design the bootstrap resamples whole blocks, preserving the pairing.

Code: `ex/15-compare-indices.R` — executed: **pass** (3.94 s, exit 0).

```r
library(germinaFlow)
set.seed(7)
agro <- do.call(rbind, lapply(1:5, function(b)
  do.call(rbind, lapply(c("lotA", "lotB"), function(lot)
    do.call(rbind, lapply(c("untreated", "primed"), function(tr) {
      d <- if (lot == "lotA") 0.92 else 0.78
      if (tr == "primed") d <- min(0.99, d + 0.05)
      g <- rbinom(1, 50, d)
      tt <- ceiling(rlnorm(g, log(if (tr == "primed") 3 else 4.5), 0.35))
      data.frame(unit_id = paste(b, lot, tr, sep = "-"), block = b,
                 lot = lot, treatment = tr, time = 1:10,
                 count = tabulate(tt[tt <= 10], nbins = 10), n_seeds = 50)
    }))))))
idx <- GF_indices(GF_data(agro, design = ~ block + lot * treatment),
                  B = 99, seed = 1)
cmp <- GF_compare(idx, estimands = c("grp", "mgt"), B = 199, seed = 2,
                  adjust = "holm", family_scope = "per_estimand")
head(cmp$contrasts, 8)
```

Captured output:

```
  estimand      reference     comparator                         contrast
1      grp lotA:untreated    lotA:primed    lotA:primed vs lotA:untreated
2      grp lotA:untreated lotB:untreated lotB:untreated vs lotA:untreated
3      grp lotA:untreated    lotB:primed    lotB:primed vs lotA:untreated
4      grp    lotA:primed lotB:untreated    lotB:untreated vs lotA:primed
5      grp    lotA:primed    lotB:primed       lotB:primed vs lotA:primed
6      grp lotB:untreated    lotB:primed    lotB:primed vs lotB:untreated
7      mgt lotA:untreated    lotA:primed    lotA:primed vs lotA:untreated
8      mgt lotA:untreated lotB:untreated lotB:untreated vs lotA:untreated
  estimate_reference estimate_comparator scale primary_type   primary
1           90.40000           94.000000 logit   odds_ratio 1.6637168
2           90.40000           69.200000 logit   odds_ratio 0.2385933
3           90.40000           84.400000 logit   odds_ratio 0.5745405
4           94.00000           69.200000 logit   odds_ratio 0.1434098
5           94.00000           84.400000 logit   odds_ratio 0.3453355
6           69.20000           84.400000 logit   odds_ratio 2.4080332
7            5.05422            3.666809   log        ratio 0.7254945
8            5.05422            5.293111   log        ratio 1.0472656
  primary_ci_lower primary_ci_upper  difference difference_ci_lower
1       0.66419107        4.1674057   3.6000000          -3.3066526
2       0.12598668        0.4518473 -21.2000000         -29.0337522
3       0.24632028        1.3401121  -6.0000000         -15.0658121
4       0.08864361        0.2320118 -24.8000000         -31.1317411
5       0.22109690        0.5393862  -9.6000000         -15.0997537
6       1.86883172        3.1028069  15.2000000          12.5767878
7       0.66463251        0.7919299  -1.3874111          -1.7762967
8       1.01843067        1.0769170   0.2388909           0.1001896
  difference_ci_upper ci_level                                  ci_type df
1          10.5066526     0.95 nominal per-contrast t interval (df = 4)  4
2         -13.3662478     0.95 nominal per-contrast t interval (df = 4)  4
3           3.0658121     0.95 nominal per-contrast t interval (df = 4)  4
4         -18.4682589     0.95 nominal per-contrast t interval (df = 4)  4
5          -4.1002463     0.95 nominal per-contrast t interval (df = 4)  4
6          17.8232122     0.95 nominal per-contrast t interval (df = 4)  4
7          -0.9985254     0.95 nominal per-contrast t interval (df = 4)  4
8           0.3775921     0.95 nominal per-contrast t interval (df = 4)  4
  p_value p_adjusted adjust family_scope family_size B.used
1    0.17       0.22   holm per_estimand           6    199
2    0.01       0.06   holm per_estimand           6    199
3    0.11       0.22   holm per_estimand           6    199
[... 32 more lines in output/15-compare-indices.out.txt]
```

## 16. Grouping letters: prepared, not faked (historical output)

`letters = TRUE` asks for Scott-Knott grouping letters. When this
cookbook was executed against germinaFlow 0.5.0 / ScottKnottX 0.3.0,
the public estimands-plus-covariance entry point (`SK_estimands()`)
did not exist yet, so the package recorded the status and the ready
`theta`/`vcov` input instead of inventing letters -- that captured
output is preserved below. Since germinaFlow 0.7.0 with ScottKnottX
dev 0.4.0.9001 (published), `SK_estimands()` exists and letters are
computed with declared direction ("a" = fastest for time estimands,
largest otherwise), degrading gracefully when ScottKnottX is absent
or too old.

Code: `ex/16-letters-status.R` — executed: **pass** (10.22 s, exit 0).

```r
library(germinaFlow)
sim <- function(seed = 1, d = c(A = 0.60, B = 0.85), med = c(A = 4, B = 6),
                units = 6, seeds = 25, days = 14) {
  set.seed(seed)
  do.call(rbind, lapply(names(d), function(tr)
    do.call(rbind, lapply(1:units, function(u) {
      g <- rbinom(1, seeds, d[[tr]])
      tt <- ceiling(rlnorm(g, log(med[[tr]]), 0.35))
      data.frame(unit_id = paste(tr, u, sep = "-"), treatment = tr,
                 time = 1:days,
                 count = tabulate(tt[tt <= days], nbins = days),
                 n_seeds = seeds)
    }))))
}
gf <- GF_data(sim(units = 8, seeds = 50), design = ~ treatment)
fit <- GF_tte(gf, B = 49, seed = 1)
cmp <- GF_compare(fit, estimands = "d", letters = TRUE)
cmp$letters
cmp$letters_status
cmp$letters_input$d$theta
```

Captured output:

```
NULL
$requested
[1] TRUE

$scottknottx_installed
[1] TRUE

$scottknottx_version
[1] "0.3.0"

$sk_estimands_exported
[1] FALSE

$summary
[1] "not available: ScottKnottX 0.3.0 does not export SK_estimands(); estimands + intervals returned, theta/vcov ready in $letters_input"

$detail
[1] "Grouping letters need a public estimands-plus-covariance entry point in ScottKnottX, proposed as SK_estimands(theta, vcov, labels, scale) wrapping its internal generalized partition engine. That entry point does not exist in the installed ScottKnottX (checked at runtime: version 0.3.0, exports: boxplot.SK, plot.SK, print.SK, SK, SK_bootstrap_ci, SK_diagnostics, SK_interaction, SK_plot, SK_plot_alt_text, SK_preflight, SK_save_plot, SK_sensitivity, SK_table, summary.SK, theme_sk_publication, xtable, xtable.SK), and germinaFlow does not reimplement Scott-Knott. Pending decision: add SK_estimands() to ScottKnottX in its own phase. Until then report the estimands, contrasts and intervals; $letters_input carries theta/vcov/labels/scale per estimand from the same bootstrap distribution as the contrasts."

        A         B 
0.3791981 1.8331809 

[stderr]
Warning message:
letters = TRUE but not available: ScottKnottX 0.3.0 does not export SK_estimands(); estimands + intervals returned, theta/vcov ready in $letters_input. 
```

## 17. Bootstrap on the right unit

`GF_bootstrap()` resamples experimental units within design cells — the primary inferential context. The default `t`-inflated interval was chosen after simulation showed percentile intervals undercover at small numbers of units; `method = "percentile"` remains available and is labelled as such.

Code: `ex/17-bootstrap-units.R` — executed: **pass** (3.2 s, exit 0).

```r
library(germinaFlow)
sim <- function(seed = 1, d = c(A = 0.60, B = 0.85), med = c(A = 4, B = 6),
                units = 6, seeds = 25, days = 14) {
  set.seed(seed)
  do.call(rbind, lapply(names(d), function(tr)
    do.call(rbind, lapply(1:units, function(u) {
      g <- rbinom(1, seeds, d[[tr]])
      tt <- ceiling(rlnorm(g, log(med[[tr]]), 0.35))
      data.frame(unit_id = paste(tr, u, sep = "-"), treatment = tr,
                 time = 1:days,
                 count = tabulate(tt[tt <= days], nbins = days),
                 n_seeds = seeds)
    }))))
}
gf <- GF_data(sim(), design = ~ treatment)
idx <- GF_indices(gf, B = 99, seed = 1)
GF_bootstrap(idx, context = "units", B = 199, seed = 1,
             estimands = c("grp", "mgt"))
```

Captured output:

```
germinaFlow bootstrap (context: units ; method: t ; source: indices )
  resampling unit: experimental unit, within design cell 
  measures: between-unit uncertainty (primary inferential uncertainty) 
  does not measure: within-unit seed variation separately; model misspecification 
 label estimand  estimate  ci_lower  ci_upper    se_boot B.used B.failed
     A      grp 56.000000 48.365091 63.361198 2.92575062    199        0
     B      grp 79.333333 69.098224 86.824814 3.38921735    199        0
     A      mgt  4.725187  4.563401  4.892708 0.06413491    199        0
     B      mgt  6.523022  5.941452  7.161519 0.23723133    199        0
  B = 199, B.used = 199, B.failed = 0, seed = 1
```

## 18. Whole-block bootstrap in blocked designs

With blocks, resampling units independently would break the pairing. `context = "blocks"` resamples whole blocks. Honest limitation: in simulation, blocked (DBC) and factorial coverage stayed below nominal even with the `t` interval (0.906 and 0.874 against 0.95), so treat blocked intervals as approximate.

Code: `ex/18-bootstrap-blocks.R` — executed: **pass** (3.77 s, exit 0).

```r
library(germinaFlow)
set.seed(7)
agro <- do.call(rbind, lapply(1:5, function(b)
  do.call(rbind, lapply(c("lotA", "lotB"), function(lot)
    do.call(rbind, lapply(c("untreated", "primed"), function(tr) {
      d <- if (lot == "lotA") 0.92 else 0.78
      if (tr == "primed") d <- min(0.99, d + 0.05)
      g <- rbinom(1, 50, d)
      tt <- ceiling(rlnorm(g, log(if (tr == "primed") 3 else 4.5), 0.35))
      data.frame(unit_id = paste(b, lot, tr, sep = "-"), block = b,
                 lot = lot, treatment = tr, time = 1:10,
                 count = tabulate(tt[tt <= 10], nbins = 10), n_seeds = 50)
    }))))))
idx <- GF_indices(GF_data(agro, design = ~ block + lot * treatment),
                  B = 99, seed = 1)
boot <- GF_bootstrap(idx, context = "blocks", B = 199, seed = 2,
                     estimands = "grp")
boot$context_definition
boot
```

Captured output:

```
$resampling_unit
[1] "whole block (all cells of the block together)"

$measures
[1] "between-block uncertainty, preserving block pairing"

$does_not_measure
[1] "within-block unit variation separately; fragile with few blocks"

germinaFlow bootstrap (context: blocks ; method: t ; source: indices )
  resampling unit: whole block (all cells of the block together) 
  measures: between-block uncertainty, preserving block pairing 
  does not measure: within-block unit variation separately; fragile with few blocks 
          label estimand estimate ci_lower ci_upper   se_boot B.used B.failed
 lotA:untreated      grp     90.4 83.94525 94.43178 1.8679432    199        0
    lotA:primed      grp     94.0 91.10718 95.99318 0.8405731    199        0
 lotB:untreated      grp     69.2 62.72289 75.00025 2.2196725    199        0
    lotB:primed      grp     84.4 76.97125 89.75142 2.2520998    199        0
  B = 199, B.used = 199, B.failed = 0, seed = 2
```

## 19. The seeds context is a diagnostic, not inference

`context = "seeds"` (and `"permutation"`) exist only as diagnostics: they ignore between-unit heterogeneity and give intervals that are too narrow when dishes differ. The object and its table/plot flag the context as non-inferential.

Code: `ex/19-bootstrap-seeds.R` — executed: **pass** (5.41 s, exit 0).

```r
library(germinaFlow)
sim <- function(seed = 1, d = c(A = 0.60, B = 0.85), med = c(A = 4, B = 6),
                units = 6, seeds = 25, days = 14) {
  set.seed(seed)
  do.call(rbind, lapply(names(d), function(tr)
    do.call(rbind, lapply(1:units, function(u) {
      g <- rbinom(1, seeds, d[[tr]])
      tt <- ceiling(rlnorm(g, log(med[[tr]]), 0.35))
      data.frame(unit_id = paste(tr, u, sep = "-"), treatment = tr,
                 time = 1:days,
                 count = tabulate(tt[tt <= days], nbins = days),
                 n_seeds = seeds)
    }))))
}
gf <- GF_data(sim(), design = ~ treatment)
idx <- GF_indices(gf, B = 99, seed = 1)
suppressWarnings(
  GF_bootstrap(idx, context = "seeds", B = 199, seed = 1,
               estimands = "grp"))
```

Captured output:

```
germinaFlow bootstrap (context: seeds ; method: t ; source: indices )
  resampling unit: seed within unit (DIAGNOSTIC ONLY) 
  measures: within-unit binomial noise only 
  does not measure: between-unit variation -- pseudoreplication if used for inference 
  ** NOT inferential (diagnostic/null distribution) **
 label estimand estimate ci_lower ci_upper  se_boot B.used B.failed
     A      grp 56.00000 45.18004 66.27835 4.129851    199        0
     B      grp 79.33333 70.28996 86.16579 3.067085    199        0
  B = 199, B.used = 199, B.failed = 0, seed = 1
  warnings:
    - context = "seeds" is a DIAGNOSTIC ONLY: resampling seeds within units ignores between-unit variation (pseudoreplication) and its intervals must not be used for inference. 
```

## 20. Hydrotime model over a water-potential gradient

`GF_hydrothermal(model = "hydrotime")` fits the Bradford hydrotime model (orchestrating `drcSeedGerm` via `drcte::drmte()`) with partial interval counts and unit bootstrap intervals for the physiological parameters. Truth here: germinable fraction 0.85, base water potential -1.4 MPa, hydrotime constant 1.5 MPa·day. Small `B` for speed; use `B >= 199` for reporting.

Code: `ex/20-hydrotime.R` — executed: **pass** (13.83 s, exit 0).

```r
library(germinaFlow)
set.seed(20261215)
eco <- do.call(rbind, lapply(c(0, -0.4, -0.8, -1.2), function(psi)
  do.call(rbind, lapply(1:4, function(u) {
    d <- 0.85 * (1 - exp(-(psi + 1.4) / 0.3))
    e <- 1.5 / (psi + 1.4)
    uu <- runif(25)
    tt <- ifelse(uu < d, e * (uu / (d - uu))^(1 / 3), Inf)
    data.frame(unit_id = paste(psi, u, sep = "-"),
               treatment = factor(psi), psi = psi, time = 1:14,
               count = tabulate(ceiling(tt[tt <= 14]), nbins = 14),
               n_seeds = 25)
  }))))
gf <- GF_data(eco, design = ~ treatment)
fit <- GF_hydrothermal(gf, model = "hydrotime", B = 19, seed = 1)
fit$parameters[, c("parameter", "estimate", "ci_lower", "ci_upper",
                   "identified")]
```

Captured output:

```
         parameter   estimate   ci_lower   ci_upper identified
1                G  0.8667037  0.7933659  0.9167441       TRUE
2             Psib -1.4008500 -1.4321395 -1.3695605       TRUE
3        sigmaPsib  0.2842907  0.1920278  0.4208827       TRUE
4           thetaH  1.4847494  1.4021338  1.5722329       TRUE
5                b  3.1811297  2.9362358  3.4464488       TRUE
6 Psib50 (derived) -1.2037947 -1.2822682 -1.1253212       TRUE

[stderr]
Warning messages:
1: Best in-bounds fit came from start "derived_threshold_shifted", not the first start ("derived"); all attempts are recorded in $starts$attempts. 
2: engine warning: NaNs produced 
3: Only 19 successful bootstrap refits: intervals are unreliable; increase B and check identifiability. 
```

## 21. Hydrothermal time over temperature x water potential

The hydrothermal-time model adds temperature (base temperature `Tb`, thermal constant) to the hydrotime structure. Parameters on a declared bound or weakly identified are flagged, not hidden — the normal-BS variant in particular is known to be weakly identified in some designs.

Code: `ex/21-hydrothermal.R` — executed: **pass** (80.02 s, exit 0).

```r
library(germinaFlow)
set.seed(7)
agro <- do.call(rbind, lapply(c(15, 20, 25), function(temp)
  do.call(rbind, lapply(c(0, -0.4, -0.8, -1.2), function(psi)
    do.call(rbind, lapply(1:3, function(u) {
      d <- 0.95 * (1 - exp(-(psi + 1.6 - 0.03 * (temp - 5)) / 0.3))
      d <- max(d, 0)
      gr <- max(psi + 1.6 - 0.03 * (temp - 5), 0) * (temp - 5) / 25
      e <- if (gr > 0) 1 / gr else Inf
      uu <- runif(50)
      tt <- ifelse(uu < d, e * (uu / (d - uu))^(1 / 3.5), Inf)
      data.frame(unit_id = paste(temp, psi, u, sep = "-"),
                 treatment = factor(paste(temp, psi)),
                 temp = temp, psi = psi, time = 1:14,
                 count = tabulate(ceiling(tt[tt <= 14]), nbins = 14),
                 n_seeds = 50)
    }))))))
gf <- GF_data(agro, design = ~ treatment)
fit <- GF_hydrothermal(gf, model = "hydrothermal", B = 19, seed = 2)
fit$parameters[, c("parameter", "estimate", "ci_lower", "ci_upper",
                   "identified")]
```

Captured output:

```
         parameter    estimate    ci_lower    ci_upper identified
1                G  0.95295112  0.88678280  0.98126522       TRUE
2             Psib -1.58385731 -1.61828733 -1.54942729       TRUE
3               kt  0.03150013  0.02846072  0.03453954       TRUE
4               Tb  6.25817198  4.74135295  7.77499102       TRUE
5        sigmaPsib  0.29490494  0.25066424  0.34695385       TRUE
6          ThetaHT 22.77704450 19.50024056 26.60447981       TRUE
7                b  3.66148667  3.43905517  3.89830462       TRUE
8 Psib50 (derived) -1.37944478 -1.42076199 -1.33812757       TRUE

[stderr]
Warning messages:
1: Best in-bounds fit came from start "derived_theta_half", not the first start ("derived"); all attempts are recorded in $starts$attempts. 
2: Only 19 successful bootstrap refits: intervals are unreliable; increase B and check identifiability. 
```

## 22. Seedling vigor aggregated to the experimental unit

`GF_vigor()` aggregates seedling shoot/root lengths to the unit (Sako/Castan growth, uniformity and vigor indices) with between-unit uncertainty. Seedlings are subsamples; the unit remains the replicate.

Code: `ex/22-vigor.R` — executed: **pass** (7.1 s, exit 0).

```r
library(germinaFlow)
set.seed(7)
seed_agro <- do.call(rbind, lapply(1:5, function(b)
  do.call(rbind, lapply(c("lotA", "lotB"), function(lot) {
    n <- 20
    total <- rlnorm(n, log(if (lot == "lotA") 12 else 9), 0.2)
    frac <- 0.43 + 0.02 * ((seq_len(n) + b) %% 3)
    data.frame(unit_id = paste(b, lot, sep = "-"), block = b,
               lot = lot, shoot = total * frac,
               root = total * (1 - frac))
  }))))
vig <- GF_vigor(seed_agro, design = ~ block + lot, B = 199, seed = 2)
vig$summary[vig$summary$index %in% c("growth_index", "vigor_index"), ]
```

Captured output:

```
    lot cell        index     mean       sd n_units n_defined ci_lower ci_upper
8  lotA lotA growth_index 684.5669 33.49533       5         5 647.2378 721.8959
11 lotA lotA  vigor_index 735.3971 17.09588       5         5 716.0381 754.7562
19 lotB lotB growth_index 503.3895 13.20695       5         5 488.5158 518.2631
22 lotB lotB  vigor_index 607.6695 10.46359       5         5 595.7655 619.5735
   conf.level ci_method context   B B.used B.failed seed
8        0.95         t  blocks 199    199        0    2
11       0.95         t  blocks 199    199        0    2
19       0.95         t  blocks 199    199        0    2
22       0.95         t  blocks 199    199        0    2
```

## 23. Capacity, speed and vigor side by side, correlations between units

Joining a germination object to `GF_vigor()` gives the joint table per design cell and trait correlations estimated between units — the level at which the design replicates.

Code: `ex/23-vigor-joint.R` — executed: **pass** (6.1 s, exit 0).

```r
library(germinaFlow)
sim <- function(seed = 1, d = c(A = 0.60, B = 0.85), med = c(A = 4, B = 6),
                units = 6, seeds = 25, days = 14) {
  set.seed(seed)
  do.call(rbind, lapply(names(d), function(tr)
    do.call(rbind, lapply(1:units, function(u) {
      g <- rbinom(1, seeds, d[[tr]])
      tt <- ceiling(rlnorm(g, log(med[[tr]]), 0.35))
      data.frame(unit_id = paste(tr, u, sep = "-"), treatment = tr,
                 time = 1:days,
                 count = tabulate(tt[tt <= days], nbins = days),
                 n_seeds = seeds)
    }))))
}
dat <- sim()
gf <- GF_data(dat, design = ~ treatment)
set.seed(3)
units <- unique(dat$unit_id)
seedlings <- do.call(rbind, lapply(units, function(u) {
  n <- sum(dat$count[dat$unit_id == u])
  if (n == 0) return(NULL)
  total <- rlnorm(n, log(if (startsWith(u, "A")) 8 else 11), 0.25)
  data.frame(unit_id = u, shoot = total * 0.4, root = total * 0.6)
}))
vig <- GF_vigor(seedlings, data = gf,
                indices = GF_indices(gf, B = 99, seed = 1),
                B = 199, seed = 1)
vig$joint
GF_table(vig, what = "correlations")
```

Captured output:

```
  cell n_units n_units_vigor germinability_pct germinability_ci_lower
1    A       6             6          56.00000               49.63333
2    B       6             6          79.33333               72.66667
  germinability_ci_upper mean_germ_time maguire_gsi synchrony mean_total
1               61.03333       4.725187    3.226190 0.2018840   8.266261
2               85.33333       6.523022    3.290959 0.1919533  11.466420
  mean_total_ci_lower mean_total_ci_upper growth_index growth_index_ci_lower
1            7.458777            9.073745     479.4431              432.6091
2           10.454686           12.478154     665.0524              606.3718
  growth_index_ci_upper uniformity_1 uniformity_1_ci_lower
1              526.2772     835.3574              814.6795
2              723.7329     792.3291              747.0164
  uniformity_1_ci_upper vigor_index vigor_index_ci_lower vigor_index_ci_upper
1              856.0353    586.2174             548.3781             624.0568
2              837.6418    703.2354             661.7093             744.7615
   source                                              cell    estimand
1   vigor                mean_total x growth_index (pooled) correlation
2   vigor          mean_total x growth_index (cell_centred) correlation
3   vigor                mean_total x uniformity_1 (pooled) correlation
4   vigor          mean_total x uniformity_1 (cell_centred) correlation
5   vigor                 mean_total x vigor_index (pooled) correlation
6   vigor           mean_total x vigor_index (cell_centred) correlation
7   vigor           mean_total x germinability_pct (pooled) correlation
8   vigor     mean_total x germinability_pct (cell_centred) correlation
9   vigor              mean_total x mean_germ_time (pooled) correlation
10  vigor        mean_total x mean_germ_time (cell_centred) correlation
11  vigor                 mean_total x maguire_gsi (pooled) correlation
12  vigor           mean_total x maguire_gsi (cell_centred) correlation
13  vigor                   mean_total x synchrony (pooled) correlation
14  vigor             mean_total x synchrony (cell_centred) correlation
15  vigor              growth_index x uniformity_1 (pooled) correlation
16  vigor        growth_index x uniformity_1 (cell_centred) correlation
17  vigor               growth_index x vigor_index (pooled) correlation
18  vigor         growth_index x vigor_index (cell_centred) correlation
19  vigor         growth_index x germinability_pct (pooled) correlation
20  vigor   growth_index x germinability_pct (cell_centred) correlation
21  vigor            growth_index x mean_germ_time (pooled) correlation
22  vigor      growth_index x mean_germ_time (cell_centred) correlation
23  vigor               growth_index x maguire_gsi (pooled) correlation
24  vigor         growth_index x maguire_gsi (cell_centred) correlation
[... 203 more lines in output/23-vigor-joint.out.txt]
```

## 24. Planning: how many units per cell?

`GF_power()` plans by simulation with known truth and a declared decision rule, reporting Monte Carlo intervals and fit failures. Here the unit-level `t` planning approximation (no engine fits) over units x seeds; increase `NREP` for real planning.

Code: `ex/24-power-units.R` — executed: **pass** (34.99 s, exit 0).

```r
library(germinaFlow)
pow <- GF_power(d = 0.9, e = 4.5, b = 3.5, ratio_e = 0.75,
                estimand = "e", units_per_cell = c(4, 6, 8),
                seeds_per_unit = c(25, 50), duration = 10,
                sd_logit_d = 0.4, sd_log_e = 0.15,
                method = "unit_t", NREP = 200, seed = 2)
pow$table[, c("units_per_cell", "seeds_per_unit", "power",
              "mc_lower", "mc_upper", "n_failed")]
pow$recommendation
```

Captured output:

```
  units_per_cell seeds_per_unit power  mc_lower  mc_upper n_failed
1              4             25 0.415 0.3459337 0.4866247        0
2              4             50 0.470 0.3992329 0.5416695        0
3              6             25 0.685 0.6157223 0.7486947        0
4              6             50 0.765 0.7000381 0.8219293        0
5              8             25 0.800 0.7377736 0.8531055        0
6              8             50 0.870 0.8153477 0.9132916        0
$units_per_cell
[1] 8

$seeds_per_unit
[1] 25

$duration
[1] 10

$power
[1] 0.8

$mc_lower
[1] 0.7377736

$mc_upper
[1] 0.8531055

$note
[1] "Smallest scenario (ordered by units, then seeds, then duration) reaching power >= 0.80; Monte Carlo interval [0.738, 0.853] -- confirm with larger NREP before committing resources."
```

## 25. Planning duration: a short assay confounds d with speed

Under a null effect the rejection rate should stay near `alpha`; shortening the assay mainly destroys information about `d`. Small `NREP` here for speed — the Monte Carlo interval shows how coarse that is.

Code: `ex/25-power-duration.R` — executed: **pass** (39.13 s, exit 0).

```r
library(germinaFlow)
pow <- GF_power(d = 0.7, e = 5, b = 3, delta_d = 0, estimand = "d",
                units_per_cell = 6, seeds_per_unit = 50,
                duration = c(7, 14), sd_logit_d = 0.5,
                NREP = 40, seed = 3)
pow$table[, c("duration", "power", "mc_lower", "mc_upper",
              "mean_estimate", "n_failed")]
```

Captured output:

```
  duration power   mc_lower  mc_upper mean_estimate n_failed
1        7 0.000 0.00000000 0.0880973   0.008969779        1
2       14 0.075 0.01574218 0.2038647   0.011403976        0

[stderr]
Warning messages:
1: In log(d/(1 - d)) : NaNs produced
2: Null effect declared (delta_d = 0, ratio_e = 1): the rejection rate estimates the type-I error, not power. 
3: Fit/decision failures in 1 scenario(s) (max 1 of 40 replicates); headline power counts failures as non-rejections (declared rule), power_conditional excludes them. 
```

## 26. Cumulative curves with between-unit bands and alt text

`GF_plot()` returns an editable `ggplot2` object: thin lines per unit, thick cell mean and a pointwise band between units (never between seeds), in the Okabe-Ito colourblind-safe palette with line-type/shape redundancy. Every figure carries alt text generated from the data drawn.

Code: `ex/26-plot-curves.R` — executed: **pass** (7.2 s, exit 0).

```r
library(germinaFlow)
sim <- function(seed = 1, d = c(A = 0.60, B = 0.85), med = c(A = 4, B = 6),
                units = 6, seeds = 25, days = 14) {
  set.seed(seed)
  do.call(rbind, lapply(names(d), function(tr)
    do.call(rbind, lapply(1:units, function(u) {
      g <- rbinom(1, seeds, d[[tr]])
      tt <- ceiling(rlnorm(g, log(med[[tr]]), 0.35))
      data.frame(unit_id = paste(tr, u, sep = "-"), treatment = tr,
                 time = 1:days,
                 count = tabulate(tt[tt <= days], nbins = days),
                 n_seeds = seeds)
    }))))
}
gf <- GF_data(sim(), design = ~ treatment)
p <- GF_plot(gf)
class(p)
cat(GF_plot_alt_text(p), "\n")
```

Captured output:

```
[1] "ggplot2::ggplot" "ggplot"          "ggplot2::gg"     "S7_object"      
[5] "gg"             
Line chart of cumulative germinated proportion (y, 0 to 1, of seeds sown) against inspection time (x, 0 to 14) for 2 design cell(s): A, B. Thin lines are individual experimental units; the thick line is the cell mean and the shaded band its pointwise 95% between-unit t interval. Final cell-mean proportions: A 0.56 [0.48, 0.64] (n = 6 units); B 0.793 [0.696, 0.891] (n = 6 units). Full values in GF_table(). 
```

## 27. Contrast forest with the correct reference line

Odds/ratio contrasts are drawn on a log axis with reference 1; differences with reference 0. Mixing scales is handled per facet, and excluded contrasts are named in the caption instead of vanishing.

Code: `ex/27-plot-forest.R` — executed: **pass** (35.67 s, exit 0).

```r
library(germinaFlow)
sim <- function(seed = 1, d = c(A = 0.60, B = 0.85), med = c(A = 4, B = 6),
                units = 6, seeds = 25, days = 14) {
  set.seed(seed)
  do.call(rbind, lapply(names(d), function(tr)
    do.call(rbind, lapply(1:units, function(u) {
      g <- rbinom(1, seeds, d[[tr]])
      tt <- ceiling(rlnorm(g, log(med[[tr]]), 0.35))
      data.frame(unit_id = paste(tr, u, sep = "-"), treatment = tr,
                 time = 1:days,
                 count = tabulate(tt[tt <= days], nbins = days),
                 n_seeds = seeds)
    }))))
}
gf <- GF_data(sim(units = 8, seeds = 50), design = ~ treatment)
fit <- GF_tte(gf, B = 99, seed = 1)
cmp <- GF_compare(fit, estimands = c("d", "e"))
p <- GF_plot(cmp)
class(p)
cat(substr(GF_plot_alt_text(p), 1, 400), "\n")
```

Captured output:

```
[1] "ggplot2::ggplot" "ggplot"          "ggplot2::gg"     "S7_object"      
[5] "gg"             
Forest plot of primary pairwise contrasts (d, e), one facet per estimand, dashed reference line at 1 (log scale). Values: B vs A/d 4.28 [2.91, 6.29], p_adj = 0.04; B vs A/e 1.55 [1.46, 1.64], p_adj = 0.04. Grouping letters are not shown (awaiting a ScottKnottX estimands entry point). Full table in GF_table(). 
```

## 28. The consolidated table and saving a figure with its alt-text sidecar

`GF_table()` is the accessible textual version of every figure: estimates, intervals, interval method, number of units and flags, copied from the objects — never recomputed by another method. `GF_save_plot()` writes the figure plus a `.alt.txt` sidecar.

Code: `ex/28-table-save.R` — executed: **pass** (10.09 s, exit 0).

```r
library(germinaFlow)
sim <- function(seed = 1, d = c(A = 0.60, B = 0.85), med = c(A = 4, B = 6),
                units = 6, seeds = 25, days = 14) {
  set.seed(seed)
  do.call(rbind, lapply(names(d), function(tr)
    do.call(rbind, lapply(1:units, function(u) {
      g <- rbinom(1, seeds, d[[tr]])
      tt <- ceiling(rlnorm(g, log(med[[tr]]), 0.35))
      data.frame(unit_id = paste(tr, u, sep = "-"), treatment = tr,
                 time = 1:days,
                 count = tabulate(tt[tt <= days], nbins = days),
                 n_seeds = seeds)
    }))))
}
gf <- GF_data(sim(), design = ~ treatment)
idx <- GF_indices(gf, B = 199, seed = 1)
head(GF_table(idx, estimands = c("grp", "mgt")), 6)
f <- file.path(tempdir(), "indices.png")
GF_save_plot(GF_plot(idx), f, dpi = 150)
file.exists(f); file.exists(sub("\\.png$", ".alt.txt", f))
```

Captured output:

```
   source cell estimand  estimate  ci_lower  ci_upper conf.level
1 indices    A      grp 56.000000 50.000000 61.333333       0.95
2 indices    A      mgt  4.725187  4.600753  4.869363       0.95
3 indices    B      grp 79.333333 72.633333 85.333333       0.95
4 indices    B      mgt  6.523022  6.118856  6.935438       0.95
                                 ci_method n_units flag
1 bootstrap percentile (units within cell)       6     
2 bootstrap percentile (units within cell)       6     
3 bootstrap percentile (units within cell)       6     
4 bootstrap percentile (units within cell)       6     
                        label        sd n_defined B.used B.failed
1           Germinability (%) 7.5894664         6    199        0
2 Mean germination time (TMG) 0.1694585         6    199        0
3           Germinability (%) 9.2664269         6    199        0
4 Mean germination time (TMG) 0.5925228         6    199        0
[1] TRUE
[1] TRUE
```
