# germinaFlow 0.7.0 — Q1 worked examples

Executed with R 4.6.2 and germinaFlow 0.7.0.9001 (source tree via `pkgload::load_all()`). All data are **simulated with planted truth declared before estimation**; seeds are recorded in `examples-q1.R`. Estimates are reported as estimate [95% interval]; uncertainty is between experimental units (dishes/rolls), never between seeds within a unit. Palette A: `#17351F`, `#2E7D32`, `#7CB342`, `#F7F3E3`, `#E8A33D`.

**Status.** Examples 1-4 and 6 use exported functions only (19 exports in 0.7.0; Example 4 uses the new export `GF_bayes()`, Example 6 the new export `GF_wavelet()`). Example 5 is a cross-validation **workflow written in the script** -- germinaFlow 0.7.0 exports no cross-validation function. Examples 4 and 6 were re-executed against the exported wrappers in the 19-export validation.

**What Q1 means here.** Q1 refers to the classification of the target journal (a Q1-classified journal), not to a quartile of the data: tables, figures and interpretation are written to that journal standard, with estimands named t25/T50/t75 and editorial style `style = "journal"`. 


## Example 1 — Complete basic sequence: dormancy-breaking (CRD)

**Question.** Do scarification and gibberellic acid (GA) raise the germinable fraction and speed of a dormant lot, relative to an untreated control?

**Planted truth.** Completely randomized design, 8 dishes x 50 seeds per treatment, daily counts to day 14. Germinable fraction d / median time of the germinable fraction: control 0.35 / 7 d, scarified 0.85 / 4 d, GA 0.65 / 5 d; log-normal log-SD 0.35 in all cells.

```r
gf  <- GF_data(dat, design = ~ treatment)   # declare design + unit
pf  <- GF_preflight(gf)                     # plateau / censoring
idx <- GF_indices(gf, method = "t")         # classical indices
fit <- GF_tte(gf, dist = "lognormal", params_by = c("d", "e"),
              B = 199, seed = 11)           # interval-censored TTE
cmp <- GF_compare(fit, estimands = c("d", "T50"), adjust = "holm",
                  letters = TRUE)  # Scott-Knott letters via ScottKnottX
GF_table(fit); GF_plot(fit); GF_plot(cmp)
```

**Pre-flight.** 24 units in 3 cells; mean final germination 60.8%, mean right-censoring 39.2%, plateau in 79% of units; recommendation: `time_to_event`. Flags: no_final_plateau (warning); zero_at_first_inspection (info); few_units_sandwich (info); high_censoring (warning).

**Classical indices (description).** Final germinability (grp, %, mean [95% CI] over dishes): control 34.5 [29.1, 39.9]; scarified 84.2 [79.8, 88.7]; GA 63.5 [58.8, 68.2]. These mix capacity with the 14-day cut-off, which is why the TTE model below is the primary analysis.

**Table 1. Example 1: interval-censored time-to-event estimands by treatment (log-normal model, common shape).**

| Cell | Estimand | Planted truth | Estimate [95% CI] | n units | SK letter | Flag |
|---|---|---|---|---|---|---|
| control | d | 0.350 | 0.351 [0.302, 0.403] | 8 | c |  |
| control | e | 7.000 | 6.902 [6.394, 7.450] | 8 |  |  |
| control | T25 | 5.528 | 5.510 [5.087, 5.968] | 8 |  |  |
| control | T50 | 7.000 | 6.902 [6.394, 7.450] | 8 | c |  |
| control | T75 | 8.864 | 8.646 [8.013, 9.329] | 8 |  |  |
| control | P(14) | 0.342 | 0.345 [0.296, 0.398] | 8 |  |  |
| scarified | d | 0.850 | 0.843 [0.795, 0.881] | 8 | a |  |
| scarified | e | 4.000 | 3.873 [3.728, 4.023] | 8 |  |  |
| scarified | T25 | 3.159 | 3.092 [2.992, 3.194] | 8 |  |  |
| scarified | T50 | 4.000 | 3.873 [3.728, 4.023] | 8 | a |  |
| scarified | T75 | 5.065 | 4.851 [4.624, 5.090] | 8 |  |  |
| scarified | P(14) | 0.850 | 0.842 [0.795, 0.881] | 8 |  |  |
| GA | d | 0.650 | 0.635 [0.594, 0.675] | 8 | b |  |
| GA | e | 5.000 | 4.695 [4.421, 4.987] | 8 |  |  |
| GA | T25 | 3.949 | 3.748 [3.529, 3.981] | 8 |  |  |
| GA | T50 | 5.000 | 4.695 [4.421, 4.987] | 8 | b |  |
| GA | T75 | 6.331 | 5.882 [5.516, 6.272] | 8 |  |  |
| GA | P(14) | 0.649 | 0.635 [0.594, 0.675] | 8 |  |  |

*Note.* d = germinable fraction; e = T50 = median time of the germinable fraction (days); P(14) = absolute proportion germinated by day 14. Intervals: t-inflated bootstrap SD resampling dishes (B = 199). The Figure 1 curve band is a pointwise bootstrap PERCENTILE band from the same refits, refits, not this t-inflated interval. SK letter: Scott-Knott grouping letters for d and T50 only, computed by ScottKnottX::SK_estimands() (published development version 0.4.0.9001) from the same bootstrap theta/vcov, via GF_compare(letters = TRUE); for d 'a' is the largest germinable fraction, for T50 'a' is the fastest (smallest median). Cells sharing a letter were not separated by the partition; letters summarise, intervals govern. Flags from GF_table(): none.

**Table 2. Example 1: pairwise contrasts (family: 3 pairs x 2 estimands, Holm).**

| Estimand | Contrast | Type | Planted truth | Estimate [95% CI, unadjusted] | Difference [95% CI, unadjusted] | p (raw) | p (Holm) |
|---|---|---|---|---|---|---|---|
| d | scarified vs control | odds_ratio | 10.52 | 9.89 [6.63, 14.77] | 0.492 [0.424, 0.560] | 0.0100 | 0.0600 |
| d | GA vs control | odds_ratio | 3.45 | 3.22 [2.39, 4.34] | 0.284 [0.216, 0.353] | 0.0100 | 0.0600 |
| d | GA vs scarified | odds_ratio | 0.33 | 0.33 [0.23, 0.45] | -0.207 [-0.259, -0.156] | 0.0100 | 0.0600 |
| T50 | scarified vs control | ratio | 0.57 | 0.56 [0.51, 0.61] | -3.029 [-3.590, -2.469] | 0.0100 | 0.0600 |
| T50 | GA vs control | ratio | 0.71 | 0.68 [0.61, 0.75] | -2.207 [-2.832, -1.582] | 0.0100 | 0.0600 |
| T50 | GA vs scarified | ratio | 1.25 | 1.21 [1.13, 1.30] | 0.823 [0.500, 1.145] | 0.0100 | 0.0600 |

*Note.* Primary contrast for d is an odds ratio (logit scale); for T50 a ratio of medians (log scale). Difference is on the natural scale. Same bootstrap distribution as Table 1. CIs are nominal per-contrast 95% t intervals, UNADJUSTED for multiplicity (Holm adjusts p-values only), so a CI excluding 1 is not a Holm-significant result. Every raw p sits at the bootstrap resolution floor 2/(B+1) = 0.010 (B = 199, no replicate crossed the null), hence every Holm p = 6 x 0.010 = 0.060 and NO contrast is significant at 0.05 after Holm adjustment (0 of 6). Resolving Holm significance in this family would require a larger B (B >= 240 even if no replicate crossed).

![Figure 1. TTE curves and primary contrasts.](figures/fig-01-complete-sequence.png)

**Figure 1.** Top: log-normal TTE curves F(t) plateauing at d (thick line = model, points = observed cell means, thin lines = dishes; colours control #17351F, scarified #2E7D32, GA #7CB342, with shape/linetype redundancy). Shaded band: pointwise 95% bootstrap PERCENTILE band from B = 199 dish refits -- a different interval construction from the t-inflated intervals in Tables 1-2, declared here rather than silently mixed. Bottom: primary contrasts (d odds ratio #2E7D32, T50 ratio #E8A33D, log scale) with nominal per-contrast 95% t whiskers, UNADJUSTED for multiplicity; annotated p_adj is Holm-adjusted (family of 6) and equals 0.060 throughout, the attainable floor at this B.

**Interpretation vs planted truth.** Estimated d was 0.351 [0.302, 0.403] (control, truth 0.35), 0.843 [0.795, 0.881] (scarified, truth 0.85) and 0.635 [0.594, 0.675] (GA, truth 0.65); estimated T50 was 6.90 [6.39, 7.45] d, 3.87 [3.73, 4.02] d and 4.70 [4.42, 4.99] d against truths of 7, 4 and 5 d. The planted ordering (scarified > GA > control in capacity; scarified fastest) is recovered in every point estimate, and every nominal per-contrast 95% CI (unadjusted) excludes the null. Formally, however, NO contrast is significant after Holm adjustment over the declared family of 6: every raw bootstrap p is at its resolution floor 2/(B+1) = 0.010 (B = 199; no replicate crossed the null), so every Holm p = 0.060 > 0.05. That is a Monte Carlo resolution limit, not evidence against the effects -- at B = 199 this family cannot produce a Holm p below 0.060 however strong the effects; a confirmatory run needs B >= 240 (in practice >= 999). P(14) is germination *by day 14*, not capacity: it is not comparable with assays of a different duration.

**Scott-Knott letters (Table 1).** Via ScottKnottX::SK_estimands() the partition gave, for d, control 'c', scarified 'a', GA 'b' ('a' = largest germinable fraction) and, for T50, control 'c', scarified 'a', GA 'b' ('a' = fastest). Letters are a grouping summary of the same bootstrap theta/vcov; they do not override the Holm resolution limit above, and the intervals remain authoritative.

**Limitations.** One simulated assay: recovery here does not prove coverage (that needs a simulation study). Common shape b across cells was declared (`params_by = c("d", "e")`); if uniformity differs by treatment, T25/T75 inherit that restriction. d is only identified because the curves plateau before day 14 — see the GF_table() flag column and `GF_tte_diag()` for the model-free check.


## Example 2 — Blocked factorial: indices and time quartiles

**Question.** In a seed-production trial blocked by bench (6 blocks), how do lot and priming shift final germinability and the *spread* of germination time (t25, t50, t75)?

**Planted truth.** lotA: d = 0.88 untreated / 0.95 primed, median 4.5 / 3.2 d; lotB: d = 0.72 / 0.82, median 5.2 / 3.8 d; log-SD 0.35; block multipliers on the median exp(-0.08, ..., 0.12); 50 seeds per roll, daily to day 12.

```r
gf  <- GF_data(dat, design = ~ block + lot * priming)
idx <- GF_indices(gf, method = "t",
                  quantile_basis = "final_germinated")
GF_table(idx, estimands = c("grp", "mgt", "t25", "t50", "t75",
                            "uniformity"))
GF_plot(idx, estimands = c("grp", "t25", "t50", "t75"))
```

**Pre-flight.** 24 rolls, 4 cells, plateau in 75% of units, recommendation `time_to_event`.

**Table 3. Example 2: classical indices in a blocked 2 x 2 factorial (lot x priming, 6 blocks).**

| Cell | Index | Planted truth* | Estimate [95% CI] | n units (defined) |
|---|---|---|---|---|
| lotA:untreated | grp | 87.69 | 86.00 [80.06, 91.94] | 6 (6) |
| lotA:untreated | mgt | 5.36 | 5.42 [4.93, 5.92] | 6 (6) |
| lotA:untreated | t25 | 3.63 | 3.45 [3.26, 3.64] | 6 (6) |
| lotA:untreated | t50 | 4.60 | 4.59 [4.14, 5.03] | 6 (6) |
| lotA:untreated | t75 | 5.83 | 6.04 [5.20, 6.89] | 6 (6) |
| lotA:untreated | uniformity | 4.27 | 5.01 [3.78, 6.24] | 6 (6) |
| lotA:primed | grp | 94.99 | 94.67 [92.12, 97.21] | 6 (6) |
| lotA:primed | mgt | 3.98 | 4.07 [3.84, 4.31] | 6 (6) |
| lotA:primed | t25 | 2.58 | 2.70 [2.51, 2.89] | 6 (6) |
| lotA:primed | t50 | 3.27 | 3.42 [3.23, 3.60] | 6 (6) |
| lotA:primed | t75 | 4.14 | 4.20 [3.91, 4.50] | 6 (6) |
| lotA:primed | uniformity | 3.03 | 3.14 [2.72, 3.55] | 6 (6) |
| lotB:untreated | grp | 71.21 | 71.33 [65.60, 77.07] | 6 (6) |
| lotB:untreated | mgt | 6.07 | 5.94 [5.42, 6.47] | 6 (6) |
| lotB:untreated | t25 | 4.20 | 4.14 [3.85, 4.42] | 6 (6) |
| lotB:untreated | t50 | 5.32 | 5.18 [4.70, 5.67] | 6 (6) |
| lotB:untreated | t75 | 6.73 | 6.50 [5.66, 7.35] | 6 (6) |
| lotB:untreated | uniformity | 4.93 | 4.92 [3.78, 6.06] | 6 (6) |
| lotB:primed | grp | 81.94 | 82.67 [77.09, 88.25] | 6 (6) |
| lotB:primed | mgt | 4.62 | 4.35 [4.12, 4.58] | 6 (6) |
| lotB:primed | t25 | 3.07 | 2.91 [2.60, 3.21] | 6 (6) |
| lotB:primed | t50 | 3.89 | 3.62 [3.34, 3.90] | 6 (6) |
| lotB:primed | t75 | 4.92 | 4.56 [4.29, 4.83] | 6 (6) |
| lotB:primed | uniformity | 3.60 | 3.29 [2.97, 3.62] | 6 (6) |

*Note.* *Planted truth for time quantiles averages the planted block multipliers on the median; grp truth is block-averaged and includes the 12-day cut-off. mgt truth is the INSPECTION-DAY estimand E[ceil(T) | T <= 12] (block-averaged), because mgt = sum(n_k k)/G scores each seed at the day it was first seen, not its continuous germination time: it exceeds the continuous mean median*exp(sigma^2/2) by lotA:untreated 0.47, lotA:primed 0.50, lotB:untreated 0.41, lotB:primed 0.49 d across cells (ceiling, partly offset by day-12 truncation), so comparing mgt with the continuous mean would manufacture a spurious ~0.5 d 'bias'. t25/t50/t75 are interpolated times to 25/50/75% of the FINAL germinated count in each unit (quantile_basis = "final_germinated"), not of seeds sown; uniformity = t90 - t10 on the same basis. Intervals: between-unit t over the 6 rolls per cell.

![Figure 2. Factorial indices forest plot.](figures/fig-02-factorial-indices.png)

**Figure 2.** Forest plot of grp, t25, t50, t75 by design cell (colours #17351F, #2E7D32, #7CB342, #E8A33D in cell order, shape-redundant). Points are cell means over the 6 rolls (one per block); whiskers are between-unit 95% t intervals, unadjusted and not block-adjusted. Quartiles are on the final-germinated basis (see Table 3 note). mgt and uniformity are in Table 3 only.

**Interpretation vs planted truth.** Priming moved t50 from 4.59 [4.14, 5.03] d to 3.42 [3.23, 3.60] d in lotA (truth 4.60 -> 3.27 d after block averaging) and from 5.18 [4.70, 5.67] d to 3.62 [3.34, 3.90] d in lotB (truth 5.32 -> 3.89 d), while grp rose from 86.0% to 94.7% in lotA and 71.3% to 82.7% in lotB. The interquartile span t75 - t25 (from the table) is the uniformity statement a single t50 cannot make: priming was planted as a pure median shift at constant log-SD, so any large change in span is sampling noise, not a planted synchrony effect. For mgt, judge recovery against the inspection-day ceiling estimand in Table 3 (lotA:untreated 5.36 d, lotA:primed 3.98 d, lotB:untreated 6.07 d, lotB:primed 4.62 d), not the continuous-time mean (lotA:untreated 4.89 d, lotA:primed 3.48 d, lotB:untreated 5.65 d, lotB:primed 4.13 d): daily inspection scores every seed at the ceiling day, so mgt is structurally ~0.5 d above the continuous mean even with infinite replication -- an estimand difference, not estimator bias. Finer inspection intervals shrink that gap; the interval-censored TTE model (Example 1) avoids it by construction.

**Limitations.** `GF_indices()` cell summaries treat the 6 rolls per cell as the replication and do not remove block effects from the interval; with strong blocks, prefer `GF_tte()` (block on e, block bootstrap) or `GF_compare()` on indices with its declared bootstrap. Quartiles on the final-germinated basis describe the seeds that germinated; a lot can look "fast" at t50 while germinating poorly — read grp and t50 together, or use `t50_of_denominator`.


## Example 3 — Hydrotime: base water potential from a gradient

**Question.** What base water potential and hydrotime constant govern germination of this lot as water potential falls from 0 to -1.2 MPa?

**Planted truth.** G = 0.90, Psib = -1.5 MPa, sigmaPsib = 0.30 MPa, thetaH = 1.8 MPa*day, b = 3 (hence Psib(50) = -1.292 MPa); 6 dishes x 50 seeds at each of 5 water potentials, daily to day 14, constant temperature.

```r
gf  <- GF_data(dat, design = ~ treatment)  # psi as unit covariate
fit <- GF_hydrothermal(gf, model = "hydrotime", B = 199, seed = 13)
GF_table(fit, what = "parameters"); GF_table(fit, what = "environment")
GF_plot(fit, type = "response"); GF_plot(fit, type = "parameters")
```

**Pre-flight.** Recommendation `hydrothermal_time` (psi varies across units); mean final germination 80.0%, mean censoring 20.0% — the dry end is deliberately censored, which the model, not the final percentage, must absorb.

**Table 4. Example 3: hydrotime parameters (shifted-exponential model, drcSeedGerm::HTE1 via drcte).**

| Parameter | Unit | Planted truth | Estimate [95% CI] | Identified |
|---|---|---|---|---|
| G | proportion | 0.900 | 0.895 [0.871, 0.915] | yes |
| Psib | MPa | -1.500 | -1.509 [-1.539, -1.480] | yes |
| sigmaPsib | MPa | 0.300 | 0.269 [0.222, 0.325] | yes |
| thetaH | MPa*days | 1.800 | 1.821 [1.728, 1.919] | yes |
| b | dimensionless | 3.000 | 3.049 [2.846, 3.267] | yes |
| Psib50 (derived) | MPa | -1.292 | -1.323 [-1.344, -1.302] | yes |

*Note.* Psib is the threshold where plateau and median rate reach zero, NOT Psib(50); the derived Psib(50) = Psib + sigmaPsib*log(2) carries its own interval. Intervals: t-inflated bootstrap resampling dishes within water-potential strata (B = 199).

![Figure 3. Hydrotime response and parameters.](figures/fig-03-hydrotime.png)

**Figure 3.** Top: observed mean final germinated proportion per water potential (points, 6 dishes each) and model final proportion at day 14 (line), single colour #2E7D32, no interval band. Bottom: hydrotime parameter estimates with t-inflated 95% bootstrap intervals (dishes resampled within psi strata, B = 199; same intervals as Table 4), one facet per parameter on free scales, same single colour for identified parameters (amber would mark a parameter on a bound; none is).

**Interpretation vs planted truth.** Psib was estimated at -1.51 [-1.54, -1.48] MPa (truth -1.5) and the derived Psib(50) at -1.32 [-1.34, -1.30] MPa (truth -1.292): half the germinable plateau is expected near that water potential. thetaH = 1.82 [1.73, 1.92] MPa*day (truth 1.8) implies a median time of thetaH/(psi - Psib), e.g. about 2.0 d at psi = -0.6 MPa on the fitted values. G = 0.895 [0.871, 0.915] (truth 0.90) is the plateau at favourable water potential, not the germination at any single assayed psi. Environment residuals (observed vs model final, GF_table what = "environment") ranged -0.018 to 0.021.

**Limitations.** Psib is an extrapolation below the driest assayed potential (-1.2 MPa) and is only as good as the shifted-exponential plateau shape; the Bradford normal model (`hydrotime_normal`, Psib(50) directly) is the declared alternative, not a post-hoc rescue. Temperature was constant by construction — nothing here supports a hydrothermal (temperature-varying) claim. Parameters on a declared bound would be flagged not identified in Table 4.


## Example 4 — Bayesian Beta-binomial pooling with GF_bayes()

**Status declaration.** This example calls the exported `GF_bayes()` (new export in germinaFlow 0.7.0) with `engine = "grid"` and `sensitivity = TRUE`. It is an opt-in Bayesian route and never a replacement for the frequentist default.

**Question.** With few dishes per cell and real dish-to-dish heterogeneity, what is the cell mean final germinability, and how much does the prior move it?

**Planted truth.** Unit proportions p_i ~ Beta(mu*kappa, (1-mu)*kappa) with mu = 0.35 (control) / 0.75 (primed), kappa = 12; 8 dishes x 50 seeds per cell; counts y_i ~ Binomial(50, p_i).

```r
# GF_bayes() -- exported in 0.7.0 (new export)
fit  <- GF_bayes(gf, prior = "physiological", sensitivity = TRUE,
                 engine = "grid")
sens <- fit$sensitivity  # 3 declared priors
```

**Table 5. Example 4 (GF_bayes()): Beta-binomial partial pooling of final germinability, prior sensitivity.**

| Prior | Cell | Planted mu | Posterior mean mu [95% CrI] | 95% HDI | Kappa median (truth 12) | Raw mean |
|---|---|---|---|---|---|---|
| physiological | control | 0.35 | 0.328 [0.240, 0.430] | [0.240, 0.420] | 16.3 | 0.320 |
| physiological | primed | 0.75 | 0.700 [0.580, 0.800] | [0.590, 0.805] | 8.7 | 0.708 |
| weak | control | 0.35 | 0.329 [0.235, 0.440] | [0.235, 0.430] | 13.2 | 0.320 |
| weak | primed | 0.75 | 0.696 [0.560, 0.805] | [0.575, 0.810] | 7.1 | 0.708 |
| flat | control | 0.35 | 0.328 [0.230, 0.440] | [0.230, 0.430] | 13.2 | 0.320 |
| flat | primed | 0.75 | 0.697 [0.555, 0.810] | [0.570, 0.815] | 6.6 | 0.708 |

*Note.* GF_bayes() is exported in germinaFlow 0.7.0 (new export; engine = "grid" here). Priors: physiological Beta(2,2) on mu, log-normal kappa (median 20); weak Beta(1.5,1.5), kappa median 10; flat Beta(1,1), kappa median 5. Grid posterior, no MCMC. Final germinability only — no time-to-event structure.

![Figure 4. Partial pooling shrinkage.](figures/fig-04-bayes.png)

**Figure 4.** Posterior pooled vs raw unit proportion for 16 dishes (control #17351F circles, primed #E8A33D triangles; physiological prior, GF_bayes()). Vertical segments show shrinkage from the raw proportion (diagonal = no pooling) toward the cell mean; dotted lines are the planted mu values. No interval is drawn per dish; cell CrI/HDI and kappa medians are in Table 5.

**Interpretation vs planted truth.** Under the physiological prior, posterior mean mu was 0.328 [0.240, 0.430] for control (truth 0.35, raw mean 0.320) and 0.700 [0.580, 0.800] for primed (truth 0.75, raw mean 0.708). Across the three declared priors the posterior mean moved by at most 0.001 (control) and 0.004 (primed), so with 8 x 50 seeds the likelihood, not the prior, is doing the work; the kappa posterior median (16.3 / 8.7 vs planted 12) sets the shrinkage visible in Figure 4.

**Limitations.** Final germinability only: interval censoring, speed and the never-germinating fraction are outside this module (that is `GF_tte()` territory). Credible intervals are grid-posterior quantiles under the declared prior — report the prior with the number, as Table 5 does. engine = "grid" was used here; the optional engine = "brms" route was not exercised.


## Example 5 — Cross-validation by experimental unit (workflow)

**Status declaration.** germinaFlow 0.7.0 exports **no cross-validation function**. This is a workflow written in `examples-q1.R` on top of the declared design in `GF_data()`; cite it as such.

**Question.** Does knowing the design cell actually help predict the final germinability of a *new* dish, or is the overall mean just as good?

**Planted truth.** 2 x 2 factorial (lot x priming), 8 dishes x 50 seeds per cell; cell means mu = lotA:untreated 0.75, lotA:primed 0.90, lotB:untreated 0.55, lotB:primed 0.70; dish heterogeneity kappa = 15 (Beta-binomial).

```r
# Leave-one-EXPERIMENTAL-UNIT-out: held-out dish excluded from
# both predictors; seeds within a dish are never split.
pred_cell    <- mean(train$final[train$cell == test$cell])
pred_overall <- mean(train$final)
```

**Table 6. Example 5 (workflow, no exported CV function): leave-one-experimental-unit-out prediction of final germinability, 32 dishes.**

| Predictor | RMSE [95% CI] | MAE [95% CI] | Bias |
|---|---|---|---|
| Design-cell mean (leave-one-unit-out) | 0.132 [0.095, 0.167] | 0.101 [0.073, 0.133] | -0.000 |
| Overall mean (leave-one-unit-out) | 0.182 [0.148, 0.211] | 0.153 [0.119, 0.185] | -0.000 |
| Planted mu (oracle, not a predictor) | 0.120 [0.091, 0.148] | 0.096 [0.071, 0.122] | 0.008 |

*Note.* RMSE/MAE intervals are percentile 95% CIs from a paired bootstrap resampling the 32 held-out dishes (B = 2000; same resamples for every row, so rows are correlated -- compare predictors via the improvement interval, not CI overlap). Improvement of cell-mean over overall-mean: RMSE 0.050 [0.007, 0.092], MAE 0.052 [0.013, 0.090]. The oracle row uses the planted mu and bounds what any cell-level predictor can achieve given dish heterogeneity (kappa = 15) plus binomial noise at 50 seeds.

![Figure 5. Held-out prediction by cell vs overall mean.](figures/fig-05-cv-workflow.png)

**Figure 5.** Observed vs predicted final germinability for the 32 held-out dishes, cell-mean (left) vs overall-mean (right) predictor; diagonal = perfect prediction; colour/shape = design cell (#17351F, #2E7D32, #7CB342, #E8A33D). Predictions use training dishes only (leave-one-experimental-unit-out); no interval is drawn per dish -- RMSE/MAE with paired unit-bootstrap 95% CIs are in Table 6.

**Interpretation vs planted truth.** The cell-mean predictor reached RMSE 0.132 against 0.182 for the overall mean — an improvement of 0.050 [0.007, 0.092] (paired unit-bootstrap 95% CI), i.e. 28% lower RMSE. The oracle RMSE with the planted mu was 0.120, so most of the remaining error is irreducible dish heterogeneity plus binomial noise, not predictor weakness. Splitting by seed instead of by dish would leak the held-out dish into training and flatter both predictors — the experimental unit is the fold.

**Limitations.** Both predictors are deliberately naive benchmarks (no partial pooling, no time-course information); the example validates the *folding discipline*, not a modelling advance. One simulated assay of 32 dishes: the improvement interval is a unit-bootstrap over these dishes, not a guarantee for other lots. Blocked designs need leave-one-block-out folds when blocks are the deployment unit.


## Example 6 — Wavelet coherence of increments with GF_wavelet()

**Status declaration.** This example calls the exported `GF_wavelet()` (new export in germinaFlow 0.7.0) with `figure = TRUE`. The figure follows the declared colour argument (`color = "#2E7D32"`, Palette A green): a single colour builds a monotone-luminance ramp, coherence stays on a fixed [0, 1] scale, and colour is never the only encoding (grey COI shading + boundary in BOTH surface panels, black phase arrows, black significance contour, text declarations). Panels 1/4 are recoloured in this script to the same declared green (the figure builder hard-codes blue there) and panel-3 COI shading is strengthened, so the drawn figure matches this declaration.

**Question.** In a slow-germinating forest-tree seed lot followed daily for 110 days, do germination *increments* (seeds germinating per day) co-vary with daily mean temperature at a declared 12-30 d period band, and does temperature precede the germination response?

**Planted truth (simulated forest-tree lot).** Eight trays of 250 seeds, inspected daily for 110 days. The emergence envelope is Gaussian, centred at day 80 (SD 18 d), so germination is slow and peaks near day 80 rather than in the first weeks. Daily mean temperature is planted as 24 + 4 sin(2 pi (t + 10)/20) deg C plus noise (a 20 d thermal cycle, roughly 20-28 deg C); increment intensity is the day-80 envelope modulated by the same thermal cycle with temperature leading germination by 5 days. Counts are Poisson within trays. Input is daily increments — the cumulative curve is refused by the module, by design, because its monotone shape would manufacture low-frequency power.

```r
# GF_wavelet() -- exported in 0.7.0 (new export)
wav <- GF_wavelet(increments, driver = temperature,
        dt = 1, unit = "days", input = "increments",
        null = "ar1", contour = TRUE, n_surrogates = 199L,
        seed = 20261229L, color = "#2E7D32", figure = TRUE,
        ci = TRUE, B_ci = 399L, ci_band = c(12, 30),
        unit_series = units)
fig <- wav$figure
```

**Table 7. Example 6 (GF_wavelet()): wavelet coherence of forest-tree germination increments with temperature over a 110-day assay (planted germination peak near day 80).**

| Quantity | Planted / declared | Estimate | 95% interval |
|---|---|---|---|
| Temperature cycle period (planted) | 20 days | — | — (planted constant) |
| Global-spectrum peak period of increments | 20 days | 20.75 days | [18.67, 20.75] days |
| Max coherence inside COI (declared 12-30 d band) | — | 0.992 | [0.985, 0.998] |
| Period at max coherence (12-30 d band) | 20 days | 17.45 days | [14.10, 23.70] days |
| Time at max coherence (12-30 d band) | — | 86.00 days | — (location, not an estimand) |
| Phase at max coherence (rad) | -1.571 rad (temperature leads 5 days = 5.00 d) | -1.535 | [-1.506, -1.283] (at peak scale) |
| Implied temperature lead at max coherence (days) | 5.00 days | 4.26 days | [4.24, 4.97] days (at peak scale) |
| Pointwise 95% AR(1) contour level at max cell | pointwise 95% under AR(1) null | 0.985 (median over COI 0.953) | — (null quantile) |
| COI cells above pointwise 95% AR(1) contour | pointwise 5% under AR(1) null | 7.8% of COI cells | — (share) |

*Note.* GF_wavelet() is exported in germinaFlow 0.7.0 (new export). Morlet (omega0 = 6) CWT on increments (never the cumulative curve), dt = 1 d, 110 daily intervals. 95% intervals are whole-tray (experimental-unit) bootstrap CIs (B = 399, t-inflated percentile; GF_wavelet(ci = TRUE, unit_series = units)); phase/lead intervals are at the peak scale. Lead intervals undercover with few units (calibration 0.850 at nominal 95%, 8 units). Contour uncertainty is the pointwise 95% AR(1) surrogate contour (199 surrogates, seed recorded), with no family-wise correction. Phase converts to days as lead = -phase/(2*pi)*period at the maximum. Arrows/contour only inside the cone of influence (COI); grey shading marks outside-COI cells in both surface panels. Association is not a causal effect.

![Figure 6. Four-panel wavelet figure.](figures/fig-06-wavelet.png)

**Figure 6.** Four panels, all data ink in the declared single colour #2E7D32: (1) germination increments over the 110-day assay, peaking near day 80; (2) Morlet CWT power (monotone ramp to #2E7D32, log2 period axis); (3) coherence with temperature on a fixed [0, 1] ramp to #2E7D32, black phase arrows only inside the COI where R2 >= 0.5 (right = in phase, up = temperature leads) and black pointwise 95% contour under the AR(1) null (199 surrogates, no family-wise correction); (4) global spectrum (COI-valid mean power). Grey shading marks outside-COI cells in BOTH surface panels (2 and 3) with the COI boundary drawn; coherence under the grey is not interpreted.

**Detailed interpretation vs planted truth.** Three features should be read separately. (i) *Timing of germination itself:* the planted emergence envelope peaks at day 80 of the 110-day assay and the observed daily maximum fell on day 80, with 1262 seeds germinating in total across the eight trays; panel 1 is therefore a slow, late forest-tree emergence curve, not an early flush. (ii) *Period:* the global spectrum of the daily increments peaked at 20.75 d [95% whole-tray bootstrap interval in Table 7], close to the planted 20 d temperature cycle, and maximum COI-valid coherence in the pre-declared 12-30 d band was 0.992 at period 17.45 d and day 86 -- i.e. the strongest temperature-germination coupling sits in the same late window as the germination peak, inside the cone of influence where edge effects do not manufacture it. (iii) *Phase:* phase at that maximum was -1.535 rad (arrow right = in phase, up = temperature leads), an implied temperature lead of -phase/(2 pi) x period = 4.26 d, against the planted lead of 5.00 d (planted phase -1.571 rad at 20 d). Biologically, the reading is that warmer phases of the 20 d thermal cycle preceded stronger daily germination by about four to five days in this simulated lot -- a lag consistent with thermal time accumulating before radicle emergence becomes visible at daily inspection. 7.8% of COI cells exceeded the pointwise 95% contour under the named AR(1) null, far above the 5% expected pointwise under that null, but the contour is pointwise with no family-wise correction, so the contiguous 12-30 d region around the late peak -- not isolated contour islands elsewhere -- is the interpretable signal. This is evidence of *association and precedence at the planted thermal period*, recovered from increments and temperature alone; it is not evidence that temperature caused the rhythm, which would need a manipulated-temperature design. Method: Morlet CWT and COI after Torrence & Compo (1998); coherence, smoothing and phase arrows after Grinsted et al. (2004).
**Limitations.** Exploratory module: the contour is pointwise (no family-wise correction), so isolated contour islands are expected under the null; read contiguous regions at a declared period. Series under 32 intervals are descriptive only and contours are refused. Zero-padding and edge effects are handled by the COI, which is why arrows and the contour stop at its boundary. A causal claim would need an intervention design, not coherence.


## Audit trail

`results.csv` / `results.json` record every estimate above against its planted truth (111 rows). Of the 66 rows with an interval and a planted truth, 60 intervals covered the truth (91%) in this single simulated run per example — a recovery check, not a coverage study (rows are not independent: e.g. Example 4 contributes both the equal-tailed CrI and the HDI for each mu, and e/T50 duplicate in Example 1). The audit also records quantities without a planted truth or interval where that is the honest state: Example 1 raw/Holm p-values and their bootstrap floor, Example 4 kappa medians and raw means, Example 5 RMSE/MAE/bias for cell, overall and oracle predictors, Example 6 phase (rad), implied lead (days) and contour level/share. Warnings are captured globally for the whole run (every example, table, plot and write) and recorded in `warnings.csv` (2 distinct row(s), 2 occurrence(s), attributed by example).

## References

- Torrence, C. & Compo, G. P. (1998). A practical guide to wavelet analysis. *Bulletin of the American Meteorological Society* 79(1): 61-78.
- Grinsted, A., Moore, J. C. & Jevrejeva, S. (2004). Application of the cross wavelet transform and wavelet coherence to geophysical time series. *Nonlinear Processes in Geophysics* 11(5/6): 561-566.

## Files

- `examples-q1.R` — this executed script (seeds, planted truth, export declarations; ex4/ex6 updated to the exported GF_bayes()/GF_wavelet() wrappers, numbers re-executed in 19-export validation).
- `tables/table-0{1..6}-*.{md,csv,tex}` — journal-style tables (estimate [95% interval]); `.tex` is booktabs.
- `figures/fig-0{1..6}-*.{png,pdf,svg}` — PNG at 400 dpi plus vector PDF/SVG, each with a `.alt.txt` sidecar.
- `results.csv`, `results.json` — estimate-vs-truth audit.
- `warnings.csv` — warnings captured during execution.

## Reproducibility

```sh
Rscript examples-q1.R   # GF_PKG / GF_Q1_OUT override paths
```

R 4.6.2; ggplot2 4.0.5; germinaFlow 0.7.0.9001 (source tree).


