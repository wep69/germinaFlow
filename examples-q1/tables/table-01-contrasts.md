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

